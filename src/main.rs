use chrono::prelude::*;
use clap::Parser;
use flate2::read::MultiGzDecoder;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::error::Error;
use std::fs::{self, File, OpenOptions};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use noodles::core::region::Region;
use noodles::csi;

/// Prints a line and writes it to the log file
macro_rules! say {
    ($log:expr, $($message:tt)*) => {{
        println!($($message)*);
        writeln!($log, $($message)*)?;
    }};
}

/// Command-line arguments
#[derive(Parser)]
#[command(
    name = "pathogenic",
    about = "Identify pathogenic variants from a VCF using official ClinVar plus 1000 Genomes frequencies (GRCh37 or GRCh38)"
)]
struct Args {
    /// Genome build: must be "GRCh37" (hg19) or "GRCh38" (hg38)
    #[arg(short, long)]
    build: String,

    /// Path to the input VCF (can be uncompressed or gzipped)
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,
    
    /// Include variants of uncertain significance (VUS)
    #[arg(short = 'v', long, visible_alias = "vus")]
    include_vus: bool,
    
    /// Include benign variants
    #[arg(short = 'n', long, visible_alias = "benign")]
    include_benign: bool,
    
    /// Generate markdown report (enabled by default, use --markdown-report=false to disable)
    #[arg(long, visible_alias = "md-report", default_value_t = true, action = clap::ArgAction::Set)]
    markdown_report: bool,
}

fn progress_bar(total: u64, count: &str) -> ProgressBar {
    let template = format!("{{spinner:.green}} [{{elapsed_precise}}] [{{bar:40.cyan/blue}}] {count} ({{eta}})");
    ProgressBar::new(total).with_style(ProgressStyle::default_bar().template(&template).unwrap().progress_chars("=>-"))
}

/// Download `url` to `out_path`, in parallel if the server supports HTTP range requests.
/// The file gets its name only when it is complete, so an interrupted download is not used later.
fn download_file(url: &str, out_path: &Path, log_file: &mut File) -> Result<(), Box<dyn Error>> {
    use reqwest::{header, StatusCode};

    say!(log_file, "  -> Starting download from {url}");
    let part_path = out_path.with_extension("part");

    let client = reqwest::blocking::Client::new();
    let head = client.head(url).send()?.error_for_status()?;
    let head_value = |name: header::HeaderName| head.headers().get(name).and_then(|value| value.to_str().ok());
    let total_size = head_value(header::CONTENT_LENGTH).and_then(|size| size.parse::<u64>().ok()).unwrap_or(0);
    let pb = progress_bar(total_size, "{bytes}/{total_bytes}");

    if total_size == 0 || head_value(header::ACCEPT_RANGES) != Some("bytes") {
        say!(log_file, "  -> Server does not support parallel downloads; falling back to single-threaded download.");
        let response = client.get(url).send()?.error_for_status()?;
        std::io::copy(&mut pb.wrap_read(response), &mut File::create(&part_path)?)?;
    } else {
        // At most one chunk per byte, so that every range is non-empty.
        let num_chunks = (rayon::current_num_threads() as u64).min(total_size);
        let chunk_size = total_size / num_chunks;
        File::create(&part_path)?;
        (0..num_chunks).into_par_iter().try_for_each(|index| -> Result<(), String> {
            let start = index * chunk_size;
            let end = if index == num_chunks - 1 { total_size - 1 } else { start + chunk_size - 1 };
            let failed = |reason: String| format!("download of {url} failed: chunk {index} (bytes {start}-{end}): {reason}");
            let response = client
                .get(url)
                .header(header::RANGE, format!("bytes={start}-{end}"))
                .send()
                .and_then(|response| response.error_for_status())
                .map_err(|e| failed(e.to_string()))?;
            if response.status() != StatusCode::PARTIAL_CONTENT {
                return Err(failed(format!("server answered {} instead of 206 Partial Content", response.status())));
            }
            let write = |mut file: File| {
                file.seek(SeekFrom::Start(start))?;
                std::io::copy(&mut pb.wrap_read(response), &mut file)
            };
            let received =
                OpenOptions::new().write(true).open(&part_path).and_then(write).map_err(|e| failed(e.to_string()))?;
            let expected = end - start + 1;
            if received != expected {
                return Err(failed(format!("received {received} of {expected} bytes")));
            }
            Ok(())
        })?;
    }
    pb.finish();
    fs::rename(&part_path, out_path)?;
    Ok(())
}

/// The entries of a semicolon-delimited INFO field; a flag has an empty value
fn parse_info_field(info: &str) -> HashMap<&str, &str> {
    info.split(';')
        .filter(|entry| !entry.is_empty())
        .map(|entry| entry.split_once('=').unwrap_or((entry, "")))
        .collect()
}

/// Convert ClinVar review status to a star rating
///
/// The VCF writes the status with underscores (`criteria_provided,_single_submitter`).
fn review_status_to_stars(status: Option<&str>) -> u8 {
    match status.unwrap_or_default().replace('_', " ").as_str() {
        "practice guideline" => 4,
        "reviewed by expert panel" => 3,
        "criteria provided, multiple submitters, no conflicts" => 2,
        "criteria provided, single submitter"
        | "criteria provided, conflicting classifications"
        | "criteria provided, conflicting interpretations" => 1,
        _ => 0,
    }
}

/// ClinVar's name for a chromosome: no "chr" prefix, "MT" for the mitochondrion,
/// and letters for the numbers that PLINK gives the sex chromosomes.
fn normalize_chromosome(chrom: &str) -> String {
    let name = match chrom.get(..3) {
        Some(prefix) if prefix.eq_ignore_ascii_case("chr") => &chrom[3..],
        _ => chrom,
    };
    let canonical = match name.to_ascii_uppercase().as_str() {
        "M" | "MT" | "26" => "MT",
        "X" | "23" | "XY" | "25" => "X",
        "Y" | "24" => "Y",
        _ => name,
    };
    canonical.to_string()
}

/// Whether an allele is written in bases, and not as `<DEL>`, `*` or `.`
fn is_bases(allele: &str) -> bool {
    !allele.is_empty() && allele.bytes().all(|b| b.is_ascii_alphabetic())
}

/// One change to the reference: chromosome, position, removed bases, added bases
type VariantKey = (String, u32, String, String);

/// The change that one REF/ALT pair makes, without the bases that they share
/// (first those at the end, then those at the start).
///
/// The files write one insertion or deletion in different ways: ClinVar has the
/// base before it (`ATCT -> A`), Ensembl's 1000 Genomes file has the whole
/// repeat that it is in (`TCTT -> T`, one position later), and a record with
/// several ALT alleles has a REF that covers them all. All of these give the
/// same key. Alleles that are not bases, such as `<DEL>`, are kept as they are.
fn variant_key(chr: &str, pos: u32, ref_allele: &str, alt_allele: &str) -> VariantKey {
    if !is_bases(ref_allele) || !is_bases(alt_allele) {
        return (chr.to_string(), pos, ref_allele.to_ascii_uppercase(), alt_allele.to_string());
    }
    let (r, a) = (ref_allele.to_ascii_uppercase(), alt_allele.to_ascii_uppercase());
    let suffix = r.bytes().rev().zip(a.bytes().rev()).take_while(|(x, y)| x == y).count();
    let (r, a) = (&r[..r.len() - suffix], &a[..a.len() - suffix]);
    let prefix = r.bytes().zip(a.bytes()).take_while(|(x, y)| x == y).count();
    (chr.to_string(), pos + prefix as u32, r[prefix..].to_string(), a[prefix..].to_string())
}

/// Whether an insertion or deletion could move left by at least one base, which is
/// so when the shorter allele is the end of the longer one (`A -> AA`, `C -> CAC`).
/// How far it can move depends on bases that the record does not show, so its key
/// may not be the one of ClinVar's record, which is always as far left as possible.
fn is_not_left_aligned(ref_allele: &str, alt_allele: &str) -> bool {
    let (r, a) = (ref_allele.to_ascii_uppercase(), alt_allele.to_ascii_uppercase());
    is_bases(&r) && is_bases(&a) && r.len() != a.len() && (r.ends_with(&a) || a.ends_with(&r))
}

/// The changes of single letters that make up a change of several, such as `CA -> TG`. Empty for
/// every other change.
fn single_letters(key: &VariantKey) -> Vec<VariantKey> {
    let (chr, pos, removed, added) = key;
    if removed.len() != added.len() || removed.len() < 2 || !is_bases(removed) || !is_bases(added) {
        return Vec::new();
    }
    (*pos..)
        .zip(removed.chars().zip(added.chars()))
        .filter(|(_, (r, a))| r != a)
        .map(|(pos, (r, a))| (chr.clone(), pos, r.to_string(), a.to_string()))
        .collect()
}

/// ClinVar's ALT where the reference genome itself has the variant
const REFERENCE_ALLELE: &str = ".";

/// A specialized type for records from the ClinVar VCF
#[derive(Debug, Clone)]
struct ClinVarRecord {
    chr: String,
    pos: u32,
    ref_allele: String,
    alt_allele: String,
    clnsig: String,
    /// Every gene symbol ClinVar gives for the variant, separated by `|`. The
    /// order does not say which gene the classification is about.
    genes: Option<String>,
    allele_id: Option<i32>,
    clnrevstat: Option<String>,
    clndn: Option<String>,
    af_esp: Option<f64>,
    af_exac: Option<f64>,
    af_tgp: Option<f64>,
    classification: Classification,
}

impl ClinVarRecord {
    fn key(&self) -> VariantKey {
        variant_key(&self.chr, self.pos, &self.ref_allele, &self.alt_allele)
    }

    fn dna_change(&self) -> String {
        if self.alt_allele == REFERENCE_ALLELE {
            format!("{}, as in the reference genome", self.ref_allele)
        } else {
            format!("{} -> {}", self.ref_allele, self.alt_allele)
        }
    }
}

/// The germline classification terms present in one CLNSIG value
///
/// CLNSIG joins terms with `/` (the classifications of one record, e.g.
/// `Pathogenic/Likely_pathogenic`) and `|` (further assertions such as
/// `risk_factor`), and a `,_` suffix such as `,_low_penetrance` qualifies the
/// term it follows. Matching whole terms, not substrings, is what lets each
/// spelling below be stated once.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct ClinSigTerms {
    pathogenic: bool,
    likely_pathogenic: bool,
    uncertain: bool,
    conflicting: bool,
    likely_benign: bool,
    benign: bool,
    risk_or_drug: bool,
}

impl ClinSigTerms {
    fn parse(clnsig: &str) -> ClinSigTerms {
        let mut terms = ClinSigTerms::default();
        for term in clnsig.split(['/', '|']) {
            match term.split(",_").next().unwrap_or(term) {
                "Pathogenic" => terms.pathogenic = true,
                "Likely_pathogenic" => terms.likely_pathogenic = true,
                // VUS-high, VUS-mid and VUS-low are ClinVar's sub-levels of uncertain significance.
                "Uncertain_significance" | "VUS-high" | "VUS-mid" | "VUS-low" => terms.uncertain = true,
                // ClinVar renamed this term in 2024; files from before and after the rename are in use.
                "Conflicting_classifications_of_pathogenicity"
                | "Conflicting_interpretations_of_pathogenicity" => terms.conflicting = true,
                "Likely_benign" => terms.likely_benign = true,
                "Benign" => terms.benign = true,
                "risk_factor" | "Established_risk_allele" | "Likely_risk_allele" | "association" | "protective"
                | "drug_response" => terms.risk_or_drug = true,
                _ => {}
            }
        }
        terms
    }

    /// ClinVar's aggregate rule: classifications from more than one of the
    /// pathogenic (P/LP), uncertain (VUS) and benign (B/LB) tiers conflict, so
    /// such a record is Conflicting, never Pathogenic or Benign.
    fn classify(self) -> Classification {
        let pathogenic_tier = self.pathogenic || self.likely_pathogenic;
        let benign_tier = self.benign || self.likely_benign;
        let tiers = [pathogenic_tier, self.uncertain, benign_tier]
            .into_iter()
            .filter(|&present| present)
            .count();
        if self.conflicting || tiers > 1 {
            Classification::Conflicting
        } else if self.pathogenic {
            Classification::Pathogenic
        } else if self.likely_pathogenic {
            Classification::LikelyPathogenic
        } else if self.uncertain {
            Classification::Uncertain
        } else if self.benign {
            Classification::Benign
        } else if self.likely_benign {
            Classification::LikelyBenign
        } else if self.risk_or_drug {
            Classification::RiskOrDrug
        } else {
            Classification::Other
        }
    }
}

/// The report class of one ClinVar record
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Classification {
    /// A Pathogenic term, alone or with Likely_pathogenic
    Pathogenic,
    /// Likely_pathogenic terms only
    LikelyPathogenic,
    Uncertain,
    /// ClinVar's conflicting term, or terms from more than one tier
    Conflicting,
    /// A Benign term, alone or with Likely_benign
    Benign,
    /// Likely_benign terms only
    LikelyBenign,
    /// An effect on a risk or a drug response, and none of the terms above
    RiskOrDrug,
    /// Only terms that are not reported (not_provided, Affects, ...)
    Other,
}

impl Classification {
    /// The CSV "Significance Category" value and the statistics file key
    fn category(self) -> &'static str {
        match self {
            Classification::Pathogenic | Classification::LikelyPathogenic => "pathogenic",
            Classification::Uncertain => "vus",
            Classification::Conflicting => "conflicting",
            Classification::Benign | Classification::LikelyBenign => "benign",
            Classification::RiskOrDrug => "risk_or_drug_response",
            Classification::Other => "other",
        }
    }

    /// Whether the command-line flags ask for records of this class
    fn is_included(self, include_vus: bool, include_benign: bool) -> bool {
        match self {
            Classification::Pathogenic | Classification::LikelyPathogenic | Classification::RiskOrDrug => true,
            Classification::Uncertain | Classification::Conflicting => include_vus,
            Classification::Benign | Classification::LikelyBenign => include_benign,
            Classification::Other => false,
        }
    }
}

/// Parse a line of the ClinVar VCF, unless its class was not asked for
fn parse_clinvar_line(line: &str, include_vus: bool, include_benign: bool) -> Option<ClinVarRecord> {
    let mut fields = line.split('\t');
    let chr = normalize_chromosome(fields.next()?);
    let pos = fields.next()?.parse::<u32>().ok()?;
    let _ = fields.next(); // ID
    let ref_allele = fields.next()?;
    let alt_allele = fields.next()?;
    let _ = fields.next(); // QUAL
    let _ = fields.next(); // FILTER
    let info_map = parse_info_field(fields.next()?);

    // Filter variants based on clinical significance and command-line flags
    let clnsig = info_map.get("CLNSIG")?;
    let terms = ClinSigTerms::parse(clnsig);
    let mut classification = terms.classify();
    if !classification.is_included(include_vus, include_benign) {
        if !terms.risk_or_drug {
            return None;
        }
        // Such as "Benign|drug_response" without --include-benign
        classification = Classification::RiskOrDrug;
    }
    // ClinVar also has changes without an ALT allele that it could not write as one, such as
    // repeat expansions. They must not make everyone's reference sequence pathogenic.
    if alt_allele == REFERENCE_ALLELE && (classification != Classification::RiskOrDrug || ref_allele.len() > 1) {
        return None;
    }

    let genes = info_map.get("GENEINFO").map(|genes| {
        genes.split('|').map(|gene| gene.split(':').next().unwrap_or(gene)).collect::<Vec<_>>().join("|")
    });
    let frequency = |key: &str| info_map.get(key).and_then(|s| s.parse::<f64>().ok());

    Some(ClinVarRecord {
        chr,
        pos,
        ref_allele: ref_allele.to_string(),
        alt_allele: alt_allele.to_string(),
        clnsig: clnsig.to_string(),
        genes,
        allele_id: info_map.get("ALLELEID").and_then(|a| a.parse::<i32>().ok()),
        clnrevstat: info_map.get("CLNREVSTAT").map(|s| s.to_string()),
        clndn: info_map.get("CLNDN").map(|s| s.to_string()),
        af_esp: frequency("AF_ESP"),
        af_exac: frequency("AF_EXAC"),
        af_tgp: frequency("AF_TGP"),
        classification,
    })
}

/// Opens a text file for reading, decompressing it if its content is gzipped
fn open_text(path: &Path) -> std::io::Result<Box<dyn BufRead>> {
    let mut reader = BufReader::new(File::open(path)?);
    let gzipped = reader.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    let text: Box<dyn BufRead> =
        if gzipped { Box::new(BufReader::new(MultiGzDecoder::new(reader))) } else { Box::new(reader) };
    Ok(text)
}

/// The empty block that ends every BGZF file (the blocked gzip of `bgzip`)
const BGZF_END: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

/// Whether a BGZF file ends as it should. One that was cut off between two
/// blocks still decompresses without an error, and just holds fewer records.
fn has_bgzf_end(path: &Path) -> std::io::Result<bool> {
    let mut file = File::open(path)?;
    if file.metadata()?.len() < BGZF_END.len() as u64 {
        return Ok(false);
    }
    file.seek(SeekFrom::End(-(BGZF_END.len() as i64)))?;
    let mut end = [0u8; BGZF_END.len()];
    file.read_exact(&mut end)?;
    Ok(end == BGZF_END)
}

fn is_bgzf(path: &Path) -> std::io::Result<bool> {
    let mut start = Vec::new();
    File::open(path)?.take(14).read_to_end(&mut start)?;
    Ok(start.starts_with(&BGZF_END[..4]) && start.ends_with(b"BC"))
}

/// What the ClinVar VCF says about the input
struct ClinVarMatches {
    release: String,
    /// The records of the requested classes for alleles that the sample carries
    records: HashMap<VariantKey, ClinVarRecord>,
    /// The records for changes of several letters, with those letters, if the sample has all of the
    /// letters. They are not always on the same copy, and the input can have the change in another way.
    split: Vec<(Vec<VariantKey>, ClinVarRecord)>,
    /// ClinVar's reference base at the input's positions
    reference_bases: HashMap<(String, u32), u8>,
}

/// Read the ClinVar VCF and keep only what the input has too, by the fingerprints in `seen`
fn match_clinvar(
    path: &Path,
    seen: &HashSet<u64>,
    include_vus: bool,
    include_benign: bool,
    log_file: &mut File,
) -> Result<ClinVarMatches, Box<dyn Error>> {
    say!(log_file, "[STEP] Matching input variants to the ClinVar VCF: {}", path.display());
    let mut found = ClinVarMatches {
        release: "unknown".to_string(),
        records: HashMap::new(),
        split: Vec::new(),
        reference_bases: HashMap::new(),
    };
    let mut total = 0;
    for line in open_text(path)?.lines() {
        let line = line?;
        if let Some(date) = line.strip_prefix("##fileDate=") {
            found.release = date.trim().to_string();
        }
        let mut fields = line.split('\t');
        let (Some(chr), Some(Ok(pos)), Some(_id), Some(ref_allele), Some(alt_allele)) =
            (fields.next(), fields.next().map(str::parse::<u32>), fields.next(), fields.next(), fields.next())
        else {
            continue;
        };
        total += 1;
        let position = (normalize_chromosome(chr), pos);
        let key = variant_key(&position.0, pos, ref_allele, alt_allele);
        let (is_seen, letters) = (seen.contains(&fingerprint(&key)), single_letters(&key));
        let has_letters = !letters.is_empty() && letters.iter().all(|letter| seen.contains(&fingerprint(letter)));
        if is_seen || has_letters {
            if let Some(record) = parse_clinvar_line(&line, include_vus, include_benign) {
                if has_letters {
                    found.split.push((letters, record.clone()));
                }
                if is_seen {
                    found.records.insert(key, record);
                }
            }
        }
        if seen.contains(&fingerprint(&position)) {
            found.reference_bases.extend(ref_allele.bytes().next().map(|base| (position, base)));
        }
    }

    say!(
        log_file,
        "  -> ClinVar release {}: {total} records, {} of the requested classes for alleles of the sample",
        found.release,
        found.records.len()
    );
    Ok(found)
}

/// A specialized type for user input variants
#[derive(Debug)]
struct InputVariant {
    chr: String,
    pos: u32,
    /// The first base of REF as written in the record
    ref_base: u8,
    /// The alleles in the genotype, with the VCF allele indices that it refers to them with.
    /// A single reference base (index 0) is one too: ClinVar has variants that the reference genome has.
    /// Two alleles can share a letter: with `GC -> AC,AA` and 1/2, both copies have `G -> A`.
    carried: BTreeMap<VariantKey, Vec<usize>>,
    /// The letters of changes of several letters, except those that are in `carried`
    letters: BTreeMap<VariantKey, Vec<usize>>,
    /// The sample carries an insertion or deletion that ClinVar may have further to the left
    not_left_aligned: bool,
    genotype: String,
    /// The PS value: phased calls are only phased with those that have the same one
    phase_set: Option<String>,
    /// The filters that this call failed, from FILTER and the sample's FT
    failed_filters: Option<String>,
}

impl InputVariant {
    /// Whether the sample has a call here: a GT with at least one allele that is not "."
    fn is_called(&self) -> bool {
        parse_gt(&self.genotype).iter().any(Option::is_some)
    }
}

/// The allele indices of a GT call such as "0/1", "1|1", "1/2" or a haploid "1",
/// with `None` for a missing allele ("."). Phased and unphased calls parse alike:
/// which alleles a call holds does not depend on its phase. VCF 4.4 allows a
/// phase mark before the first allele too ("|0|1").
fn parse_gt(genotype: &str) -> Vec<Option<usize>> {
    let genotype = genotype.strip_prefix(['/', '|']).unwrap_or(genotype);
    genotype.split(['/', '|']).map(|allele| allele.parse::<usize>().ok()).collect()
}

/// Attempt to parse a single user line from VCF
fn parse_input_line(line: &str) -> Option<InputVariant> {
    let cols: Vec<&str> = line.split('\t').collect();
    if line.starts_with('#') || cols.len() < 5 {
        return None;
    }
    let chr = normalize_chromosome(cols[0]);
    let pos = cols[1].parse::<u32>().ok()?;
    let ref_allele = cols[3];
    let alts: Vec<&str> = cols[4].split(',').collect();

    // A value of the first sample (column 10), which FORMAT (column 9) names.
    let sample_value = |key: &str| {
        let index = cols.get(8)?.split(':').position(|k| k == key)?;
        cols.get(9)?.split(':').nth(index)
    };
    // A record without a FORMAT GT or without a sample has no call, which is
    // recorded as "." and says nothing about which alleles the sample carries.
    let genotype = sample_value("GT").unwrap_or(".").to_string();
    let failed_filters: Vec<&str> = [cols.get(6).copied(), sample_value("FT")]
        .into_iter()
        .flatten()
        .filter(|filter| !matches!(*filter, "" | "." | "PASS"))
        .collect();

    let first_index = if ref_allele.len() == 1 { 0 } else { 1 };
    let mut indices: Vec<usize> = parse_gt(&genotype).into_iter().flatten().filter(|&index| index >= first_index).collect();
    indices.sort_unstable();
    indices.dedup();
    let not_left_aligned = indices
        .iter()
        .filter_map(|&index| alts.get(index.checked_sub(1)?))
        .any(|alt| is_not_left_aligned(ref_allele, alt));
    let mut carried: BTreeMap<VariantKey, Vec<usize>> = BTreeMap::new();
    let mut parts = Vec::new();
    for index in indices {
        let allele = if index == 0 { Some(&REFERENCE_ALLELE) } else { alts.get(index - 1) };
        let Some(key) = allele.map(|allele| variant_key(&chr, pos, ref_allele, allele)) else { continue };
        parts.extend(single_letters(&key).into_iter().map(|letter| (index, letter)));
        carried.entry(key).or_default().push(index);
    }
    let mut letters: BTreeMap<VariantKey, Vec<usize>> = BTreeMap::new();
    for (index, letter) in parts {
        match carried.get_mut(&letter) {
            Some(indices) => indices.push(index),
            None => letters.entry(letter).or_default().push(index),
        }
    }

    Some(InputVariant {
        chr,
        pos,
        ref_base: ref_allele.bytes().next()?.to_ascii_uppercase(),
        carried,
        letters,
        not_left_aligned,
        phase_set: sample_value("PS").filter(|set| !matches!(*set, "" | ".")).map(str::to_string),
        genotype,
        failed_filters: (!failed_filters.is_empty()).then(|| failed_filters.join(";")),
    })
}

/// The call that has one letter of a longer change
#[derive(Debug, Clone)]
struct LetterCall {
    /// The input line that the call is from
    line: usize,
    genotype: String,
    allele_indices: Vec<usize>,
    phase_set: Option<String>,
    failed_filters: Option<String>,
    /// The changes of several letters that the letter is part of, if the record does not have it alone
    longer: Vec<VariantKey>,
}

impl LetterCall {
    /// For each copy of the chromosome, whether it has the letter
    fn copies(&self) -> Vec<bool> {
        let has_letter = |allele: Option<usize>| allele.is_some_and(|index| self.allele_indices.contains(&index));
        parse_gt(&self.genotype).into_iter().map(has_letter).collect()
    }

    fn is_on_every_copy(&self) -> bool {
        !self.copies().contains(&false)
    }

    /// Whether both calls have the copies in the same order: in one record, where each allele in the
    /// genotype is one copy, or phased with the same PS.
    fn has_same_order(&self, other: &LetterCall) -> bool {
        let is_phased = |call: &LetterCall| !call.genotype.contains('/');
        self.line == other.line
            || (is_phased(self)
                && is_phased(other)
                && self.phase_set == other.phase_set
                && self.copies().len() == other.copies().len())
    }
}

/// Whether one copy of the chromosome has all of the letters, `None` if the calls do not say, and if so
/// a call for each letter that shows it. A letter has several calls where records of the input overlap.
fn share_a_copy<'a>(letters: &[&'a [LetterCall]]) -> (Option<bool>, Vec<&'a LetterCall>) {
    let on_every_copy = |calls: &'a [LetterCall]| calls.iter().find(|call| call.is_on_every_copy());
    let open = letters.iter().copied().filter(|&calls| on_every_copy(calls).is_none());
    let open: Vec<&LetterCall> = open.flat_map(|calls| calls.iter()).collect();
    let Some(first) = open.first() else {
        return (Some(true), letters.iter().filter_map(|&calls| on_every_copy(calls)).collect());
    };
    for call in &open {
        for copy in 0..call.copies().len() {
            let on_this_copy = |calls: &'a [LetterCall]| {
                let is_here = |other: &&LetterCall| call.has_same_order(other) && other.copies()[copy];
                on_every_copy(calls).or_else(|| calls.iter().find(is_here))
            };
            let found = letters.iter().map(|&calls| on_this_copy(calls)).collect::<Option<Vec<_>>>();
            if let Some(calls) = found {
                return (Some(true), calls);
            }
        }
    }
    let is_known = open.iter().all(|call| first.has_same_order(call) && !call.genotype.contains('.'));
    (is_known.then_some(false), Vec::new())
}

/// Chromosome lengths in GRCh37 and GRCh38. No chromosome has the same length in both.
const CHROMOSOME_LENGTHS: [(&str, u32, u32); 24] = [
    ("1", 249250621, 248956422),
    ("2", 243199373, 242193529),
    ("3", 198022430, 198295559),
    ("4", 191154276, 190214555),
    ("5", 180915260, 181538259),
    ("6", 171115067, 170805979),
    ("7", 159138663, 159345973),
    ("8", 146364022, 145138636),
    ("9", 141213431, 138394717),
    ("10", 135534747, 133797422),
    ("11", 135006516, 135086622),
    ("12", 133851895, 133275309),
    ("13", 115169878, 114364328),
    ("14", 107349540, 107043718),
    ("15", 102531392, 101991189),
    ("16", 90354753, 90338345),
    ("17", 81195210, 83257441),
    ("18", 78077248, 80373285),
    ("19", 59128983, 58617616),
    ("20", 63025520, 64444167),
    ("21", 48129895, 46709983),
    ("22", 51304566, 50818468),
    ("X", 155270560, 156040895),
    ("Y", 59373566, 57227415),
];

/// Length of UCSC hg19's chrM. It is another sequence than the one GRCh37,
/// GRCh38 and ClinVar use (16,569 bases), with other positions.
const HG19_CHRM_LENGTH: u32 = 16571;

/// The chromosome and length in the text after `##contig=<`
fn parse_contig(attributes: &str) -> Option<(String, u32)> {
    let value = |key: &str| attributes.trim_end().trim_end_matches('>').split(',').find_map(|a| a.strip_prefix(key));
    Some((normalize_chromosome(value("ID=")?), value("length=")?.parse().ok()?))
}

/// The chromosome lengths in the header of the VCF at `path`
fn read_contigs(path: &Path) -> std::io::Result<Vec<(String, u32)>> {
    let mut contigs = Vec::new();
    for line in open_text(path)?.lines() {
        let line = line?;
        if !line.starts_with('#') {
            break;
        }
        contigs.extend(line.strip_prefix("##contig=<").and_then(parse_contig));
    }
    Ok(contigs)
}

/// Fails if the chromosome lengths in the input's header show another build than `build`
///
/// A shorter length shows nothing: PLINK writes the last position of its data
/// (plus one) where the length belongs.
fn check_contigs(contigs: &[(String, u32)], build: &str) -> Result<(), String> {
    for (name, length) in contigs {
        let Some(&(_, grch37, grch38)) = CHROMOSOME_LENGTHS.iter().find(|entry| entry.0 == name.as_str()) else {
            continue;
        };
        let (expected, other, other_build) =
            if build == "GRCH37" { (grch37, grch38, "GRCh38") } else { (grch38, grch37, "GRCh37") };
        let found = if *length == other {
            format!("its length in {other_build}")
        } else if *length > expected + 1 {
            format!("more than the {expected} it has in that build")
        } else {
            continue;
        };
        return Err(format!(
            "Wrong genome build: --build is {build}, but the input's header gives chromosome {name} {length} bases, which is {found}. Positions from another build match the wrong ClinVar records."
        ));
    }
    Ok(())
}

/// What the first reading of the input VCF finds
#[derive(Default)]
struct InputSummary {
    records: usize,
    uncalled: usize,
    /// The input uses hg19's chrM, whose positions differ from the sequence that ClinVar uses
    skips_mt: bool,
    /// Fingerprints of the positions and of the alleles that the sample carries. In full, those
    /// of a whole genome would take gigabytes.
    seen: HashSet<u64>,
}

/// A number that stands for a position or a variant. Two of them can have the same number, so
/// it can only tell what is worth a closer look.
fn fingerprint(value: &impl Hash) -> u64 {
    let mut hasher = DefaultHasher::new();
    value.hash(&mut hasher);
    hasher.finish()
}

/// Read the user input VCF (can be gzipped or uncompressed) and check that it can be evaluated
///
/// Fails when nothing in it can be evaluated, because an empty report would
/// read as a negative result. Problems that affect part of it go to `warnings`.
fn check_input_vcf(
    path: &Path,
    build: &str,
    warnings: &mut Vec<String>,
    log_file: &mut File,
) -> Result<InputSummary, Box<dyn Error>> {
    say!(log_file, "[STEP] Checking user input VCF: {}", path.display());
    if is_bgzf(path)? && !has_bgzf_end(path)? {
        warnings.push("The input file has no end-of-file block, so it may be cut off and lack variants.".to_string());
    }

    let mut contigs = Vec::new();
    let mut samples: Vec<String> = Vec::new();
    let mut input = InputSummary::default();
    let (mut invalid, mut skipped_mt, mut partial, mut not_left_aligned) = (0, 0, 0, 0);
    let mut first_chromosome = None;
    let mut has_known_chromosome = false;
    for line in open_text(path)?.lines() {
        let line = line?;
        if let Some(attributes) = line.strip_prefix("##contig=<") {
            contigs.extend(parse_contig(attributes));
            input.skips_mt = contigs.iter().any(|(name, length)| name == "MT" && *length == HG19_CHRM_LENGTH);
        } else if line.starts_with("#CHROM") {
            samples = line.split('\t').skip(9).map(str::to_string).collect();
        } else if !line.starts_with('#') && !line.trim().is_empty() {
            let Some(variant) = parse_input_line(&line) else {
                invalid += 1;
                continue;
            };
            if input.skips_mt && variant.chr == "MT" {
                skipped_mt += 1;
                continue;
            }
            input.records += 1;
            not_left_aligned += usize::from(variant.not_left_aligned);
            if variant.is_called() {
                has_known_chromosome |= get_chromosome_order(&variant.chr) < OTHER_CHROMOSOME;
                partial += usize::from(parse_gt(&variant.genotype).contains(&None));
            } else {
                input.uncalled += 1;
            }
            input.seen.extend(variant.carried.keys().chain(variant.letters.keys()).map(fingerprint));
            first_chromosome.get_or_insert_with(|| variant.chr.clone());
            input.seen.insert(fingerprint(&(variant.chr, variant.pos)));
        }
    }
    check_contigs(&contigs, build)?;
    say!(log_file, "  -> Read {} records.", input.records);
    let Some(first_chromosome) = first_chromosome else {
        let reason = if skipped_mt > 0 {
            "It has only records on hg19's chrM, whose positions differ from the sequence that ClinVar uses."
        } else {
            "Is it a VCF file?"
        };
        return Err(format!("No variant records could be read from {}. {reason}", path.display()).into());
    };
    if input.uncalled == input.records {
        return Err(format!(
            "None of the {} records in {} has a genotype call, so they do not say which variants the sample carries. The input needs a sample column with GT values.",
            input.records,
            path.display()
        )
        .into());
    }
    if !has_known_chromosome {
        return Err(format!(
            "No record with a genotype call is on a chromosome named 1-22, X, Y or MT (with or without \"chr\"); the first is on {first_chromosome:?}."
        )
        .into());
    }

    if samples.len() > 1 {
        warnings.push(format!("The input file has {} samples. Only the first, {}, is reported.", samples.len(), samples[0]));
    }
    if invalid > 0 {
        warnings.push(format!("{invalid} input lines are not valid VCF records and were skipped."));
    }
    if skipped_mt > 0 {
        warnings.push(format!(
            "{skipped_mt} mitochondrial records were skipped: the input uses hg19's chrM, whose positions differ from the sequence that ClinVar uses."
        ));
    }
    if input.uncalled > 0 {
        warnings.push(format!(
            "{} of {} input records have no genotype call and are not evaluated.",
            input.uncalled, input.records
        ));
    }
    if partial > 0 {
        warnings.push(format!("{partial} records have a partial genotype call such as 0/. or 1/.; the missing copy could not be evaluated."));
    }
    if not_left_aligned > 0 {
        warnings.push(format!(
            "{not_left_aligned} records have an insertion or deletion that is not left-aligned. ClinVar's record of it may be missed. `bcftools norm -f reference.fa -m -any` writes all of them as ClinVar does."
        ));
    }
    Ok(input)
}

/// The annotation columns: their names in the ClinVar summary TSV and in the CSV report
const ANNOTATION_COLUMNS: [(&str, &str); 10] = [
    ("MolecularConsequence", "Molecular Consequence"),
    ("FunctionalConsequence", "Functional Consequence"),
    ("ModeOfInheritance", "Mode of Inheritance"),
    ("PreferredValues", "Preferred Values"),
    ("Citations", "Citations"),
    ("Comments", "Comments"),
    ("FamilyData", "Family Data"),
    ("RecordStatus", "Record Status"),
    ("Description", "Description"),
    ("DateLastEvaluated", "Date Last Evaluated"),
];

/// Values of `ANNOTATION_COLUMNS`, empty where ClinVar has none
type Annotation = [String; ANNOTATION_COLUMNS.len()];

/// Parse the ClinVar pathogenic summary TSV for deeper annotation of the `wanted` variants
///
/// The table has one row for each variant and condition. A variant's rows are
/// merged: each column lists its distinct values, separated by "; ". Two columns
/// are lists already, separated by ";".
fn parse_clinvar_tsv(
    tsv_path: &Path,
    build: &str,
    wanted: &HashSet<VariantKey>,
    log_file: &mut File,
) -> Result<HashMap<VariantKey, Annotation>, Box<dyn Error>> {
    say!(log_file, "[STEP] Parsing ClinVar summary TSV: {}", tsv_path.display());

    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(xz2::read::XzDecoder::new(File::open(tsv_path)?));
    let headers = reader.headers()?.clone();
    let column = |name: &str| {
        headers
            .iter()
            .position(|header| header == name)
            .ok_or_else(|| format!("{} has no column {name}", tsv_path.display()))
    };
    let assembly = if build == "GRCH37" { "GRCh37" } else { "GRCh38" };
    let chr_column = column(&format!("{assembly}_Chromosome"))?;
    let pos_column = column(&format!("{assembly}_PositionVCF"))?;
    let ref_column = column(&format!("{assembly}_ReferenceAlleleVCF"))?;
    let alt_column = column(&format!("{assembly}_AlternateAlleleVCF"))?;
    let mut annotation_columns = Vec::new();
    for (name, _) in ANNOTATION_COLUMNS {
        annotation_columns.push((column(name)?, matches!(name, "ModeOfInheritance" | "Citations")));
    }

    let mut row_count = 0;
    let mut map: HashMap<VariantKey, Annotation> = HashMap::new();
    for row in reader.records() {
        let row = row?;
        row_count += 1;
        // Rows without a position in this build have no key to be found by.
        let Ok(pos) = row[pos_column].parse::<u32>() else { continue };
        let key = variant_key(&normalize_chromosome(&row[chr_column]), pos, &row[ref_column], &row[alt_column]);
        if !wanted.contains(&key) {
            continue;
        }
        for (merged, &(index, is_list)) in map.entry(key).or_default().iter_mut().zip(&annotation_columns) {
            if is_list {
                row[index].split(';').for_each(|value| add_distinct(merged, value.trim()));
            } else {
                add_distinct(merged, &row[index]);
            }
        }
    }

    say!(log_file, "  -> Parsed {row_count} rows from summary TSV, which has {} of the matched variants.", map.len());
    Ok(map)
}

/// Appends `value` to the "; "-separated list `merged`, unless it is empty or listed already
fn add_distinct(merged: &mut String, value: &str) {
    if value.is_empty() || format!("; {merged}; ").contains(&format!("; {value}; ")) {
        return;
    }
    if !merged.is_empty() {
        merged.push_str("; ");
    }
    merged.push_str(value);
}

/// The 1000 Genomes populations: their INFO keys and names
const POPULATIONS: [(&str, &str); 5] =
    [("AFR", "African"), ("AMR", "American"), ("EAS", "East Asian"), ("EUR", "European"), ("SAS", "South Asian")];

/// Allele frequencies in the order of `POPULATIONS`. `None` means that 1000
/// Genomes has no value, which is not a frequency of zero.
type PopulationFrequencies = [Option<f64>; POPULATIONS.len()];

/// Look up the `wanted` variants in the indexed 1000 Genomes VCF
fn load_population_frequencies(
    vcf_path: &Path,
    index_path: &Path,
    wanted: &HashSet<VariantKey>,
    warnings: &mut Vec<String>,
    log_file: &mut File,
) -> Result<HashMap<VariantKey, PopulationFrequencies>, Box<dyn Error>> {
    say!(log_file, "[STEP] Querying 1000 Genomes frequency VCF: {}", vcf_path.display());
    let index = csi::io::Reader::new(File::open(index_path)?)
        .read_index()
        .map_err(|e| format!("Failed to read {}: {e}", index_path.display()))?;
    // This reader gives whole lines. The VCF reader of noodles stops at an empty INFO entry
    // (";;"), which some common pathogenic variants have in this file, such as HFE C282Y.
    let mut reader = csi::io::IndexedReader::new(File::open(vcf_path)?, index);

    let positions: HashSet<(&str, u32)> = wanted.iter().map(|(chr, pos, _, _)| (chr.as_str(), *pos)).collect();
    let pb = progress_bar(positions.len() as u64, "{pos}/{len}");

    let mut frequencies: HashMap<VariantKey, PopulationFrequencies> = HashMap::new();
    let mut unreadable = 0;
    for (chr, pos) in &positions {
        pb.inc(1);
        // A record can start before the change it describes, by the bases that REF and ALT share.
        let region_str = format!("{chr}:{}-{pos}", pos.saturating_sub(50).max(1));
        let region: Region = region_str.parse()?;
        let records = match reader.query(&region) {
            Ok(records) => records,
            Err(e) => {
                // The file has no mitochondrial records, for one
                writeln!(log_file, "  -> No 1000 Genomes data for {region_str}: {e}")?;
                continue;
            }
        };
        for record in records {
            let record = match record {
                Ok(record) => record,
                Err(e) => {
                    writeln!(log_file, "  -> Error reading 1000 Genomes data for {region_str}: {e}")?;
                    unreadable += 1;
                    break;
                }
            };
            let line: &str = record.as_ref();
            let cols: Vec<&str> = line.split('\t').collect();
            let (Some(Ok(record_pos)), Some(info)) = (cols.get(1).map(|pos| pos.parse::<u32>()), cols.get(7)) else {
                continue;
            };
            for (alt_index, alt) in cols[4].split(',').enumerate() {
                let key = variant_key(&normalize_chromosome(cols[0]), record_pos, cols[3], alt);
                if !wanted.contains(&key) {
                    continue;
                }
                let info = parse_info_field(info);
                // Ensembl lists alleles that 1000 Genomes did not see with a frequency of 0. If
                // two records have the same variant, the observed frequency is the larger one.
                let known = frequencies.entry(key).or_default();
                for (value, (code, _)) in known.iter_mut().zip(POPULATIONS) {
                    let found = info.get(code).and_then(|list| list.split(',').nth(alt_index)?.parse::<f64>().ok());
                    if found > *value {
                        *value = found;
                    }
                }
            }
        }
    }
    pb.finish_and_clear();

    if unreadable > 0 {
        warnings.push(format!(
            "The 1000 Genomes file could not be read at {unreadable} positions, so frequencies are missing. To download it again, delete {}.",
            vcf_path.display()
        ));
    }
    say!(log_file, "  -> Found frequencies for {} of {} variants", frequencies.len(), wanted.len());
    Ok(frequencies)
}

/// Our final output record combining user input, ClinVar VCF, ClinVar TSV, and 1000G frequencies.
#[derive(Debug)]
struct FinalRecord {
    clinvar: ClinVarRecord,
    annotation: Annotation,
    genotype: String,
    /// VCF allele indices of the variant in the input record, which `genotype` refers to
    allele_indices: Vec<usize>,
    failed_filters: Option<String>,
    frequencies: PopulationFrequencies,
}

impl FinalRecord {
    fn zygosity(&self) -> Zygosity {
        Zygosity::of(&self.genotype, &self.allele_indices, &self.clinvar.chr)
    }

    /// The annotation in the TSV column `name`
    fn note(&self, name: &str) -> &str {
        let index = ANNOTATION_COLUMNS.iter().position(|(column, _)| *column == name);
        index.map_or("", |i| self.annotation[i].as_str())
    }
}

const OTHER_CHROMOSOME: usize = 100;

/// Get the numeric order for sorting chromosomes
fn get_chromosome_order(chr: &str) -> usize {
    match chr {
        "X" => 23,
        "Y" => 24,
        "MT" => 25,
        _ => chr.parse().unwrap_or(OTHER_CHROMOSOME), // Any other chromosome types will be sorted last
    }
}

/// Zygosity of one allele in a sample's GT call
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Zygosity {
    Homozygous,
    /// Every copy in a diploid call on X, which callers also write for a single X
    HomozygousX,
    Heterozygous,
    Hemizygous,
    Homoplasmic,
    Heteroplasmic,
    Unknown,
}

impl Zygosity {
    /// Count the copies of `allele_indices` (the VCF allele indices) in the
    /// call against the call's ploidy. A call with a missing allele ("1/.")
    /// cannot say whether the other copy carries the variant, so it is Unknown.
    /// Many callers write diploid calls on Y and the mitochondrion, which do not
    /// come in two copies.
    fn of(genotype: &str, allele_indices: &[usize], chr: &str) -> Zygosity {
        let alleles = parse_gt(genotype);
        let copies = alleles.iter().flatten().filter(|index| allele_indices.contains(index)).count();
        if copies == 0 || alleles.contains(&None) {
            return Zygosity::Unknown;
        }
        match (chr, copies == alleles.len()) {
            ("MT", true) => Zygosity::Homoplasmic,
            ("MT", false) => Zygosity::Heteroplasmic,
            ("Y", true) => Zygosity::Hemizygous,
            ("Y", false) => Zygosity::Unknown,
            (_, true) if alleles.len() == 1 => Zygosity::Hemizygous,
            ("X", true) => Zygosity::HomozygousX,
            (_, true) => Zygosity::Homozygous,
            (_, false) => Zygosity::Heterozygous,
        }
    }

    fn label(self) -> &'static str {
        match self {
            Zygosity::Homozygous | Zygosity::HomozygousX => "Homozygous",
            Zygosity::Heterozygous => "Heterozygous",
            Zygosity::Hemizygous => "Hemizygous",
            Zygosity::Homoplasmic => "Homoplasmic",
            Zygosity::Heteroplasmic => "Heteroplasmic",
            Zygosity::Unknown => "Unknown",
        }
    }

    fn description(self) -> &'static str {
        match self {
            Zygosity::Homozygous => "Homozygous (both copies of the gene have this variant)",
            Zygosity::HomozygousX => "Homozygous (every copy of the gene has this variant: both copies in a person with two X chromosomes, the only copy in a person with one)",
            Zygosity::Heterozygous => "Heterozygous (one copy of the gene has this variant)",
            Zygosity::Hemizygous => "Hemizygous (the only copy of the gene has this variant)",
            Zygosity::Homoplasmic => "Homoplasmic (the variant was called in all of the mitochondrial DNA)",
            Zygosity::Heteroplasmic => "Heteroplasmic (the variant was called in part of the mitochondrial DNA)",
            Zygosity::Unknown => "Unknown (the call does not say how many copies have this variant)",
        }
    }
}

/// Downloads `url` to `path`, unless a complete copy is there. Returns whether it downloaded.
fn ensure_file(url: &str, path: &Path, log_file: &mut File) -> Result<bool, Box<dyn Error>> {
    if !path.exists() {
        say!(log_file, "  -> Missing {}, downloading...", path.display());
    } else if path.extension().is_some_and(|ext| ext == "gz") && !has_bgzf_end(path)? {
        say!(log_file, "  -> {} is incomplete, downloading it again...", path.display());
    } else {
        say!(log_file, "  -> Found local {}", path.display());
        return Ok(false);
    }
    download_file(url, path, log_file)?;
    Ok(true)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut log_file = OpenOptions::new()
        .create(true)
        .append(true)
        .open("pathogenic.log")?;

    say!(log_file, "=== Pathogenic Variant Finder ===");
    let now: DateTime<Utc> = Utc::now();
    say!(log_file, "[LOG] Timestamp: {}", now.to_rfc3339());

    let args = Args::parse();
    let build = args.build.to_uppercase();
    let input_path = &args.input;

    say!(log_file, "[LOG] Genome Build: {build}");
    say!(log_file, "[LOG] Input File: {}", input_path.display());
    say!(log_file, "[LOG] Include VUS: {}", args.include_vus);
    say!(log_file, "[LOG] Include Benign: {}", args.include_benign);

    if build != "GRCH37" && build != "GRCH38" {
        return Err("Genome build must be 'GRCh37' or 'GRCh38'".into());
    }
    if !input_path.exists() {
        return Err(format!("Input VCF not found: {}", input_path.display()).into());
    }

    // The input comes first: a problem with it should not wait for the downloads.
    let mut warnings = Vec::new();
    let input = check_input_vcf(input_path, &build, &mut warnings, &mut log_file)?;

    let reports_dir = Path::new("reports");
    fs::create_dir_all(reports_dir)?;
    let clinvar_dir = Path::new("clinvar_data");
    fs::create_dir_all(clinvar_dir)?;

    say!(log_file, "[STEP] Ensuring necessary files exist locally...");
    let (clinvar_url, onekg_url) = if build == "GRCH37" {
        (
            "https://ftp.ncbi.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz",
            // The file without a release in its path has had GRCh38 positions since release 111.
            "https://ftp.ensembl.org/pub/grch37/release-110/variation/vcf/homo_sapiens/1000GENOMES-phase_3.vcf.gz",
        )
    } else {
        (
            "https://ftp.ncbi.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
            "https://ftp.ensembl.org/pub/current_variation/vcf/homo_sapiens/1000GENOMES-phase_3.vcf.gz",
        )
    };
    let tsv_url = "https://raw.githubusercontent.com/SauersML/pathogenic/main/clinvar_summary_pathogenic.tsv.xz";
    let clinvar_vcf_path = clinvar_dir.join(format!("clinvar_{build}.vcf.gz"));
    let onekg_file_path = clinvar_dir.join(format!("1000GENOMES-phase_3_{build}.vcf.gz"));
    let onekg_index_path = clinvar_dir.join(format!("1000GENOMES-phase_3_{build}_vcf.gz.csi"));
    let tsv_path = clinvar_dir.join("clinvar_summary_pathogenic.tsv.xz");

    ensure_file(clinvar_url, &clinvar_vcf_path, &mut log_file)?;
    ensure_file(tsv_url, &tsv_path, &mut log_file)?;
    let has_build = |path: &Path| read_contigs(path).is_ok_and(|contigs| check_contigs(&contigs, &build).is_ok());
    if onekg_file_path.exists() && !has_build(&onekg_file_path) {
        say!(log_file, "  -> {} does not have {build} positions, replacing it...", onekg_file_path.display());
        fs::remove_file(&onekg_file_path)?;
    }
    if ensure_file(onekg_url, &onekg_file_path, &mut log_file)? && onekg_index_path.exists() {
        // An index only fits the file it was made for.
        fs::remove_file(&onekg_index_path)?;
    }
    ensure_file(&format!("{onekg_url}.csi"), &onekg_index_path, &mut log_file)?;
    if !has_build(&onekg_file_path) {
        return Err(format!("{onekg_url} does not have {build} positions, so its frequencies are of other variants.").into());
    }

    let clinvar =
        match_clinvar(&clinvar_vcf_path, &input.seen, args.include_vus, args.include_benign, &mut log_file)?;
    if let Ok(date) = NaiveDate::parse_from_str(&clinvar.release, "%Y-%m-%d") {
        let age = (now.date_naive() - date).num_days();
        if age > 90 {
            warnings.push(format!(
                "The local ClinVar release is {age} days old, and classifications change. To download the current one, delete {} and run again.",
                clinvar_vcf_path.display()
            ));
        }
    }

    let mut final_records = Vec::new();
    let (mut same_base, mut other_base) = (0, 0);
    let split_letters: HashSet<&VariantKey> = clinvar.split.iter().flat_map(|(letters, _)| letters).collect();
    let mut letter_calls: HashMap<VariantKey, Vec<LetterCall>> = HashMap::new();
    let (mut reported, mut found_as_letters) = (HashSet::new(), Vec::new());
    let describe = |record: &ClinVarRecord| {
        format!("{}:{} {} ({})", record.chr, record.pos, record.dna_change(), record.clnsig)
    };
    // ClinVar's changes that the sample has as part of longer ones, and those longer ones
    let mut parts: BTreeMap<(usize, VariantKey), (String, BTreeSet<VariantKey>)> = BTreeMap::new();
    let mut add_part = |record: &ClinVarRecord, longer: Vec<VariantKey>| {
        if !longer.is_empty() {
            let place = (get_chromosome_order(&record.chr), record.key());
            parts.entry(place).or_insert_with(|| (describe(record), BTreeSet::new())).1.extend(longer);
        }
    };
    for (line_number, line) in open_text(input_path)?.lines().enumerate() {
        let Some(variant) = parse_input_line(&line?) else { continue };
        if input.skips_mt && variant.chr == "MT" {
            continue;
        }
        let whole = variant.carried.iter().map(|(key, indices)| (key, true, indices));
        let letters = variant.letters.iter().map(|(key, indices)| (key, false, indices));
        for (key, is_alone, allele_indices) in whole.chain(letters) {
            // One allele can have a letter alone, and another one the same letter in a longer change.
            let has_letter = |alleles: &[usize]| alleles.iter().any(|index| allele_indices.contains(index));
            let changes = variant.carried.iter().filter(|(change, _)| *change != key && !single_letters(change).is_empty());
            let longer: Vec<VariantKey> =
                changes.filter(|(_, alleles)| has_letter(alleles)).map(|(change, _)| change.clone()).collect();
            if let Some(record) = clinvar.records.get(key) {
                add_part(record, longer.clone());
                let found = FinalRecord {
                    clinvar: record.clone(),
                    annotation: Annotation::default(),
                    genotype: variant.genotype.clone(),
                    allele_indices: allele_indices.clone(),
                    failed_filters: variant.failed_filters.clone(),
                    frequencies: PopulationFrequencies::default(),
                };
                if is_alone {
                    reported.insert(key.clone());
                    final_records.push(found);
                } else {
                    found_as_letters.push((key.clone(), found));
                }
            }
            if split_letters.contains(key) {
                let call = LetterCall {
                    line: line_number,
                    genotype: variant.genotype.clone(),
                    allele_indices: allele_indices.clone(),
                    phase_set: variant.phase_set.clone(),
                    failed_filters: variant.failed_filters.clone(),
                    longer: if is_alone { Vec::new() } else { longer },
                };
                letter_calls.entry(key.clone()).or_default().push(call);
            }
        }
        match clinvar.reference_bases.get(&(variant.chr, variant.pos)) {
            Some(base) if *base == variant.ref_base => same_base += 1,
            Some(b'A' | b'C' | b'G' | b'T') if variant.ref_base != b'N' => other_base += 1,
            _ => {}
        }
    }
    // A letter with a record of its own is in the report with that one.
    for (key, found) in found_as_letters {
        if reported.insert(key) {
            final_records.push(found);
        }
    }
    let mut undecided = Vec::new();
    for (letters, record) in &clinvar.split {
        let calls: Option<Vec<&[LetterCall]>> =
            letters.iter().map(|letter| letter_calls.get(letter).map(Vec::as_slice)).collect();
        let Some(calls) = calls else { continue };
        let key = record.key();
        if reported.contains(&key) {
            // The input has this change as one record, and can have it in a longer one as well.
            let has_all = |change: &&VariantKey| {
                let others = single_letters(change);
                **change != key && letters.iter().all(|letter| others.contains(letter))
            };
            add_part(record, calls.into_iter().flatten().flat_map(|call| &call.longer).filter(has_all).cloned().collect());
            continue;
        }
        let (is_shared, calls) = share_a_copy(&calls);
        match is_shared {
            Some(true) => {
                let has_more = |change: &&VariantKey| single_letters(change).iter().any(|letter| !letters.contains(letter));
                add_part(record, calls.iter().flat_map(|call| &call.longer).filter(has_more).cloned().collect());
                let call = calls.iter().find(|call| !call.is_on_every_copy()).unwrap_or(&calls[0]);
                let filters: BTreeSet<&str> =
                    calls.iter().filter_map(|call| call.failed_filters.as_deref()).flat_map(|f| f.split(';')).collect();
                final_records.push(FinalRecord {
                    clinvar: record.clone(),
                    annotation: Annotation::default(),
                    genotype: call.genotype.clone(),
                    allele_indices: call.allele_indices.clone(),
                    failed_filters: (!filters.is_empty()).then(|| filters.into_iter().collect::<Vec<_>>().join(";")),
                    frequencies: PopulationFrequencies::default(),
                });
            }
            Some(false) => {}
            None => undecided.push(describe(record)),
        }
    }
    if !parts.is_empty() {
        let describe_part = |(change, longer): &(String, BTreeSet<VariantKey>)| {
            let longer: Vec<String> = longer.iter().map(|(_, _, r, a)| format!("{r} -> {a}")).collect();
            format!("{change} in {}", longer.join(" and "))
        };
        warnings.push(format!(
            "The sample has {} of ClinVar's changes as part of a longer change. ClinVar describes each of them alone, and the effect of the longer change can be another one: {}.",
            parts.len(),
            parts.values().map(describe_part).collect::<Vec<_>>().join(", ")
        ));
    }
    if !undecided.is_empty() {
        warnings.push(format!(
            "The sample may carry {} changes of several letters that ClinVar has as one variant. The input has the letters in several records and does not say whether they are on the same copy of the chromosome, so these are not in the report: {}.",
            undecided.len(),
            undecided.join(", ")
        ));
    }
    say!(log_file, "  -> Matched {} variants in ClinVar", final_records.len());
    say!(log_file, "  -> Reference bases agree at {same_base} of {} positions shared with ClinVar", same_base + other_base);
    if other_base >= 5 && other_base * 4 > same_base {
        return Err(format!(
            "At {other_base} of {} positions shared with ClinVar, the input's reference base is not the one in {build}. The input is probably from another genome build, or its alleles are not on the forward strand.",
            same_base + other_base
        )
        .into());
    }

    let wanted: HashSet<VariantKey> = final_records.iter().map(|r| r.clinvar.key()).collect();
    let annotations = parse_clinvar_tsv(&tsv_path, &build, &wanted, &mut log_file)?;
    let frequencies =
        load_population_frequencies(&onekg_file_path, &onekg_index_path, &wanted, &mut warnings, &mut log_file)?;
    for record in &mut final_records {
        let key = record.clinvar.key();
        record.annotation = annotations.get(&key).cloned().unwrap_or_default();
        record.frequencies = frequencies.get(&key).copied().unwrap_or_default();
    }

    // Sort final records by chromosome, then by position
    final_records.sort_by_key(|r| (get_chromosome_order(&r.clinvar.chr), r.clinvar.pos));

    let failed_calls = final_records.iter().filter(|r| r.failed_filters.is_some()).count();
    if failed_calls > 0 {
        warnings.push(format!(
            "{failed_calls} of the reported variants failed the input file's own quality filters and may be false calls. They are marked in the report."
        ));
    }
    for warning in &warnings {
        say!(log_file, "[WARN] {warning}");
    }

    // Name the outputs by the input file, the analysis type and the time
    let input_filename = input_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("input")
        .replace(".vcf", "") // Remove any additional .vcf if present in the stem
        .replace(".gz", ""); // Remove any additional .gz if present in the stem
    let analysis_type = match (args.include_vus, args.include_benign) {
        (false, false) => "standard",
        (true, false) => "vus",
        (false, true) => "benign",
        (true, true) => "vus_benign",
    };
    let base_name = format!("{input_filename}_{analysis_type}_{}", now.format("%Y%m%d_%H%M%S"));

    let mut command = vec!["pathogenic".to_string()];
    command.extend(std::env::args().skip(1));
    let report = Report {
        records: &final_records,
        args: &args,
        build: &build,
        clinvar_date: &clinvar.release,
        warnings: &warnings,
        total_variants: input.records,
        uncalled_records: input.uncalled,
        command_run: command.join(" "),
        time: now,
    };

    let csv_path = reports_dir.join(format!("{base_name}.csv"));
    write_csv_report(&report, &csv_path)?;
    say!(log_file, "Done. Wrote {} variants to {}", final_records.len(), csv_path.display());

    let stats_path = reports_dir.join(format!("{base_name}_stats.txt"));
    write_statistics(&report, &stats_path)?;
    say!(log_file, "Done. Wrote statistics to {}", stats_path.display());

    if args.markdown_report {
        let markdown_path = reports_dir.join(format!("{base_name}_report.md"));
        generate_markdown_report(&report, &markdown_path)?;
        say!(log_file, "Done. Wrote markdown report to {}", markdown_path.display());
    }

    Ok(())
}

/// One analysis, as the three output files describe it
struct Report<'a> {
    records: &'a [FinalRecord],
    args: &'a Args,
    build: &'a str,
    clinvar_date: &'a str,
    /// What the reader has to know about the input or the data before relying on the results
    warnings: &'a [String],
    total_variants: usize,
    uncalled_records: usize,
    command_run: String,
    time: DateTime<Utc>,
}

impl Report<'_> {
    fn unique_genes(&self) -> usize {
        let genes: BTreeSet<&str> =
            self.records.iter().filter_map(|r| r.clinvar.genes.as_deref()).flat_map(|genes| genes.split('|')).collect();
        genes.len()
    }

    fn of_class(&self, classification: Classification) -> Vec<&FinalRecord> {
        self.records.iter().filter(|r| r.clinvar.classification == classification).collect()
    }
}

/// Write every reported variant as one CSV row
fn write_csv_report(report: &Report, out_path: &Path) -> Result<(), Box<dyn Error>> {
    let mut wtr = csv::Writer::from_path(out_path)?;
    let mut header = vec![
        "Chromosome",
        "Position",
        "Reference Allele",
        "Alternate Allele",
        "Clinical Significance",
        "Is Alt Pathogenic",
        "Significance Category",
        "Gene",
        "ClinVar Allele ID",
        "CLNDN",
        "Genotype",
        "Review Stars",
        "AF_ESP",
        "AF_EXAC",
        "AF_TGP",
    ];
    header.extend(ANNOTATION_COLUMNS.map(|(_, name)| name));
    header.extend(["AF_AFR", "AF_AMR", "AF_EAS", "AF_EUR", "AF_SAS", "Zygosity", "Failed Filters"]);
    wtr.write_record(&header)?;

    let number = |value: Option<f64>| value.map(|v| v.to_string()).unwrap_or_default();
    for record in report.records {
        let clinvar = &record.clinvar;
        let mut row = vec![
            clinvar.chr.clone(),
            clinvar.pos.to_string(),
            clinvar.ref_allele.clone(),
            clinvar.alt_allele.clone(),
            clinvar.clnsig.clone(),
            (clinvar.classification.category() == "pathogenic").to_string(),
            clinvar.classification.category().to_string(),
            clinvar.genes.clone().unwrap_or_default(),
            clinvar.allele_id.map(|id| id.to_string()).unwrap_or_default(),
            clinvar.clndn.clone().unwrap_or_default(),
            record.genotype.clone(),
            review_status_to_stars(clinvar.clnrevstat.as_deref()).to_string(),
            number(clinvar.af_esp),
            number(clinvar.af_exac),
            number(clinvar.af_tgp),
        ];
        row.extend(record.annotation.iter().cloned());
        row.extend(record.frequencies.map(number));
        row.push(record.zygosity().label().to_string());
        row.push(record.failed_filters.clone().unwrap_or_default());
        wtr.write_record(&row)?;
    }
    wtr.flush()?;
    Ok(())
}

/// Write the statistics file
fn write_statistics(report: &Report, out_path: &Path) -> Result<(), Box<dyn Error>> {
    let mut category_counts: BTreeMap<&str, usize> = BTreeMap::new();
    let mut af_ranges: BTreeMap<String, usize> = BTreeMap::new();
    let mut pop_coverage: BTreeMap<&str, usize> = BTreeMap::new();
    for record in report.records {
        *category_counts.entry(record.clinvar.classification.category()).or_default() += 1;
        for ((population, _), frequency) in POPULATIONS.iter().zip(record.frequencies) {
            let Some(frequency) = frequency else { continue };
            let range = match frequency {
                f if f < 0.001 => "< 0.1%",
                f if f < 0.01 => "0.1% - 1%",
                f if f < 0.05 => "1% - 5%",
                f if f < 0.10 => "5% - 10%",
                _ => "> 10%",
            };
            *af_ranges.entry(format!("{population}_{range}")).or_default() += 1;
            *pop_coverage.entry(*population).or_default() += 1;
        }
    }

    let mut stats_file = File::create(out_path)?;
    writeln!(stats_file, "=== Pathogenic Variant Finder: Analysis Report ===")?;
    writeln!(stats_file, "Date/Time: {}", report.time.to_rfc3339())?;
    writeln!(stats_file, "\n=== Analysis Settings ===")?;
    writeln!(stats_file, "Input File: {}", report.args.input.display())?;
    writeln!(stats_file, "Genome Build: {}", report.build)?;
    writeln!(stats_file, "ClinVar Release: {}", report.clinvar_date)?;
    writeln!(stats_file, "Include VUS: {}", report.args.include_vus)?;
    writeln!(stats_file, "Include Benign: {}", report.args.include_benign)?;
    writeln!(stats_file, "Command Used: {}", report.command_run)?;

    writeln!(stats_file, "\n=== Warnings ===")?;
    for warning in report.warnings {
        writeln!(stats_file, "{warning}")?;
    }

    writeln!(stats_file, "\n=== Analysis Results ===")?;
    writeln!(stats_file, "Total Variants Processed: {}", report.total_variants)?;
    writeln!(stats_file, "Records Without a Genotype Call (not evaluated): {}", report.uncalled_records)?;
    writeln!(stats_file, "Total Variants Reported: {}", report.records.len())?;
    writeln!(stats_file, "Unique Genes: {}", report.unique_genes())?;

    writeln!(stats_file, "\n=== Variant Classifications ===")?;
    for (category, count) in &category_counts {
        writeln!(stats_file, "{category}: {count}")?;
    }

    writeln!(stats_file, "\n=== Allele Frequency Distribution ===")?;
    for (range, count) in &af_ranges {
        writeln!(stats_file, "{range}: {count}")?;
    }

    writeln!(stats_file, "\n=== Population Coverage ===")?;
    for (population, count) in &pop_coverage {
        let percentage = *count as f64 / report.records.len() as f64 * 100.0;
        writeln!(stats_file, "{population}: {count} variants ({percentage:.1}%)")?;
    }
    Ok(())
}

/// The variant sections of the markdown report: classification, anchor and title
const SECTIONS: [(Classification, &str, &str); 7] = [
    (Classification::Pathogenic, "pathogenic-variants", "Pathogenic Variants"),
    (Classification::LikelyPathogenic, "likely-pathogenic-variants", "Likely Pathogenic Variants"),
    (Classification::RiskOrDrug, "risk-factors-and-drug-response", RISK_OR_DRUG_TITLE),
    (Classification::Uncertain, "uncertain-significance-variants", "Variants of Uncertain Significance"),
    (Classification::Conflicting, "conflicting-variants", "Variants with Conflicting Interpretations"),
    (Classification::Benign, "benign-variants", "Benign Variants"),
    (Classification::LikelyBenign, "likely-benign-variants", "Likely Benign Variants"),
];

const RISK_OR_DRUG_TITLE: &str = "Risk Factors and Drug Response";

/// What ClinVar's classes in that section mean
const RISK_OR_DRUG_CLASSES: &str = "\
- **Drug response:** the variant affects how a person responds to a drug.
- **Risk factor**, **likely risk allele** and **established risk allele:** the variant raises the risk of a condition, but does not cause it by itself.
- **Association:** studies that compared many people linked the variant to a condition or trait.
- **Protective:** the variant lowers the risk of a condition.

Variants that ClinVar also classifies as pathogenic or likely pathogenic are in those sections instead.
";

/// Generate markdown report of found variants with dynamic sections based on analysis settings
fn generate_markdown_report(report: &Report, out_path: &Path) -> Result<(), Box<dyn Error>> {
    let mut md_file = File::create(out_path)?;
    let args = report.args;

    // Only the classes that have variants get a section
    let sections: Vec<(&str, &str, Vec<&FinalRecord>)> = SECTIONS
        .iter()
        .map(|&(class, id, title)| (id, title, report.of_class(class)))
        .filter(|(_, _, records)| !records.is_empty())
        .collect();

    writeln!(md_file, "# Genetic Variant Report")?;
    writeln!(md_file)?;
    writeln!(md_file, "**Date / Time Generated:** {}", report.time.format("%B %d, %Y @ %H:%M:%S UTC"))?;

    // What was looked for, whether or not anything was found
    let mut variant_types = vec!["Pathogenic", "Likely Pathogenic", RISK_OR_DRUG_TITLE];
    if args.include_vus {
        variant_types.extend(["Uncertain Significance", "Conflicting Interpretations"]);
    }
    if args.include_benign {
        variant_types.extend(["Benign", "Likely Benign"]);
    }
    writeln!(md_file)?;
    writeln!(md_file, "**Variant Types Analyzed:** {}", variant_types.join(", "))?;
    writeln!(md_file)?;

    writeln!(md_file, "### Analysis Settings:")?;
    writeln!(md_file, "- **Input File:** `{}`", args.input.display())?;
    writeln!(md_file, "- **Genome Build:** `{}`", report.build)?;
    writeln!(md_file, "- **ClinVar Release:** `{}`", report.clinvar_date)?;
    writeln!(md_file, "- **Include VUS:** `{}`", args.include_vus)?;
    writeln!(md_file, "- **Include Benign:** `{}`", args.include_benign)?;
    writeln!(md_file)?;

    writeln!(md_file, "**Command Used:**")?;
    writeln!(md_file, "```bash")?;
    writeln!(md_file, "{}", report.command_run)?;
    writeln!(md_file, "```")?;

    if !report.warnings.is_empty() {
        writeln!(md_file)?;
        writeln!(md_file, "### Warnings")?;
        writeln!(md_file)?;
        for warning in report.warnings {
            writeln!(md_file, "- {warning}")?;
        }
    }

    writeln!(md_file)?;
    writeln!(md_file, "---")?;
    writeln!(md_file)?;
    writeln!(md_file, "## Table of Contents")?;
    writeln!(md_file)?;
    let mut contents = vec![("disclaimer", "Disclaimer"), ("summary", "Summary")];
    contents.extend(sections.iter().map(|&(id, title, _)| (id, title)));
    contents.push(("understanding-this-report", "Understanding This Report"));
    for (i, (id, title)) in contents.iter().enumerate() {
        writeln!(md_file, "{}. [{title}](#{id})", i + 1)?;
    }
    writeln!(md_file)?;
    writeln!(md_file, "---")?;

    write!(md_file, "{DISCLAIMER}")?;
    write_summary_section(&mut md_file, report)?;
    for (id, title, records) in &sections {
        write_variant_section(&mut md_file, id, title, records)?;
    }
    write!(md_file, "{UNDERSTANDING}")?;
    Ok(())
}

/// The disclaimer section of the markdown report
const DISCLAIMER: &str = r#"<a id="disclaimer"></a>
# Disclaimer

> **Important:** This report is provided for educational purposes only. Results generated or reported by the Pathogenic Variant Finder should not be used for medical diagnosis or to inform clinical decisions without proper validation by qualified healthcare professionals. The developers make no warranties, express or implied, regarding the accuracy, completeness, or reliability of the information provided by this tool. Users should be aware that variant classifications and pathogenicity assessments may change over time as new evidence emerges. Always consult with certified genetic counselors, clinical geneticists, or other appropriate healthcare providers for the interpretation of genetic variants in a medical context.

---
"#;

/// Write the summary section
fn write_summary_section(md_file: &mut File, report: &Report) -> Result<(), Box<dyn Error>> {
    writeln!(md_file, "<a id=\"summary\"></a>")?;
    writeln!(md_file, "## Summary")?;
    writeln!(md_file)?;
    writeln!(md_file, "This report contains genetic variants found in your genome that match clinical databases. The variants are categorized by clinical significance:")?;
    writeln!(md_file)?;

    writeln!(md_file, "**Total Number of Genetic Variants Processed:** {}", report.total_variants)?;
    writeln!(md_file)?;
    writeln!(md_file, "**Records Without a Genotype Call (not evaluated):** {}", report.uncalled_records)?;
    writeln!(md_file)?;
    writeln!(md_file, "**Number of Unique Genes with Identified Variants:** {}", report.unique_genes())?;
    writeln!(md_file)?;

    writeln!(md_file, "| Category | Count |")?;
    writeln!(md_file, "|---------|-------|")?;
    let (vus, benign) = (report.args.include_vus, report.args.include_benign);
    for (label, class) in [
        ("Pathogenic", Classification::Pathogenic),
        ("Likely Pathogenic", Classification::LikelyPathogenic),
        ("Risk Factor or Drug Response", Classification::RiskOrDrug),
        ("Conflicting", Classification::Conflicting),
        ("Uncertain Significance", Classification::Uncertain),
        ("Likely Benign", Classification::LikelyBenign),
        ("Benign", Classification::Benign),
    ] {
        if class.is_included(vus, benign) {
            writeln!(md_file, "| {label} | {} |", report.of_class(class).len())?;
        } else {
            writeln!(md_file, "| {label} | Not Analyzed |")?;
        }
    }
    writeln!(md_file, "| **Total Variants Reported** | **{}** |", report.records.len())?;
    writeln!(md_file)?;
    writeln!(md_file, "> **A variant that is not listed here has not been ruled out.** Only the calls in the input file were compared, and only with ClinVar records of exactly the same change. Positions that the input file leaves out, large deletions and duplications, and repeat expansions are not detected. Where the reference genome itself has the variant, as GRCh37 has factor V Leiden, only risk factors and drug responses are reported, and only if the input file has a call there: a file that lists just the differences from the reference leaves the position out when both copies have the variant. Records with none of the classes in this table, such as ClinVar's \"other\" and \"not provided\", are not reported.")?;
    writeln!(md_file)?;
    writeln!(md_file, "---")?;

    Ok(())
}

/// ClinVar VCF text for reading: `|` separates its values and `_` stands for a space
fn readable(text: &str) -> String {
    text.replace('|', ", ").replace('_', " ")
}

/// A frequency as a percentage. A variant without data is not a variant with frequency zero.
fn format_frequency(frequency: Option<f64>) -> String {
    frequency.map_or("N/A".to_string(), |f| format!("{:.2}%", f * 100.0))
}

fn gene_names(record: &FinalRecord) -> String {
    record.clinvar.genes.as_deref().unwrap_or("Unknown").replace('|', ", ")
}

/// Write one variant section: a table of its variants, then the details of each
fn write_variant_section(
    md_file: &mut File,
    section_id: &str,
    section_title: &str,
    records: &[&FinalRecord],
) -> Result<(), Box<dyn Error>> {
    writeln!(md_file, "<a id=\"{section_id}\"></a>")?;
    writeln!(md_file, "## {section_title}")?;
    writeln!(md_file)?;
    if section_title == RISK_OR_DRUG_TITLE {
        writeln!(md_file, "{RISK_OR_DRUG_CLASSES}")?;
    }

    writeln!(md_file, "### Summary Table")?;
    writeln!(md_file)?;
    writeln!(md_file, "| Gene | Variant Location | DNA Change | Condition | Genotype, Zygosity | Clinical Significance | African Population Frequency | American Population Frequency | East Asian Population Frequency | European Population Frequency | South Asian Population Frequency |")?;
    writeln!(md_file, "|:-----|:-------|:----------|:----------|:---------|:---------|:---------------------|:---------------------|:---------------------|:---------------------|:---------------------|")?;
    for (i, record) in records.iter().enumerate() {
        let clinvar = &record.clinvar;
        // An unescaped "|" of a phased genotype would end the table cell.
        let genotype = record.genotype.replace('|', "\\|");
        let failed = if record.failed_filters.is_some() { " (failed quality filters)" } else { "" };
        writeln!(
            md_file,
            "| [{}](#variant-{section_id}-{}) | Chr {}:{} | {} | {} | {genotype}, {}{failed} | {} | {} |",
            gene_names(record),
            i + 1,
            clinvar.chr,
            clinvar.pos,
            clinvar.dna_change(),
            clinvar.clndn.as_deref().map_or("Not specified".to_string(), readable),
            record.zygosity().label(),
            readable(&clinvar.clnsig),
            record.frequencies.map(format_frequency).join(" | "),
        )?;
    }

    writeln!(md_file)?;
    writeln!(md_file, "### Detailed Descriptions")?;
    writeln!(md_file)?;
    for (i, record) in records.iter().enumerate() {
        writeln!(md_file, "<a id=\"variant-{section_id}-{}\"></a>", i + 1)?;
        writeln!(md_file, "### {}. {} ", i + 1, gene_names(record))?;
        writeln!(md_file)?;
        write_variant_details(md_file, record)?;
        writeln!(md_file)?;
        writeln!(md_file, "---")?;
        writeln!(md_file)?;
    }

    Ok(())
}

/// Write details for a single variant
fn write_variant_details(md_file: &mut File, record: &FinalRecord) -> Result<(), Box<dyn Error>> {
    let clinvar = &record.clinvar;
    writeln!(md_file, "<details open>")?;
    writeln!(md_file, "<summary><strong>Variant Details</strong></summary>")?;
    writeln!(md_file)?;

    let condition = clinvar.clndn.as_deref().map_or("Not specified".to_string(), readable);
    writeln!(md_file, "**Associated Condition:** {condition}")?;
    writeln!(md_file)?;
    writeln!(md_file, "**Location:** Chromosome {}, Position {}", clinvar.chr, clinvar.pos)?;
    writeln!(md_file)?;
    if clinvar.alt_allele == REFERENCE_ALLELE {
        writeln!(md_file, "**DNA Change:** Your DNA has `{}`. The reference genome has this variant too.", clinvar.ref_allele)?;
    } else {
        writeln!(
            md_file,
            "**DNA Change:** Your DNA has `{}` where the reference genome has `{}`",
            clinvar.alt_allele, clinvar.ref_allele
        )?;
    }
    writeln!(md_file)?;
    writeln!(md_file, "**Genotype / Zygosity:** {}, {}", record.genotype, record.zygosity().description())?;
    writeln!(md_file)?;
    if let Some(filters) = &record.failed_filters {
        writeln!(md_file, "**Call Quality:** This call failed the input file's own quality filters (`{filters}`), so your DNA may not have this variant.")?;
        writeln!(md_file)?;
    }
    writeln!(md_file, "**Clinical Significance of Variant:** {}", readable(&clinvar.clnsig))?;
    writeln!(md_file)?;

    let molecular_effect = record.note("MolecularConsequence");
    if !molecular_effect.is_empty() {
        writeln!(md_file, "**Molecular Effects:**")?;
        writeln!(md_file, "- Type: {}", molecular_effect.replace('_', " "))?;
        writeln!(md_file)?;
    }

    if record.frequencies.iter().any(Option::is_some) {
        writeln!(md_file, "**Population Frequencies:** (How common this variant is in different populations)")?;
        writeln!(md_file, "| Population | Frequency |")?;
        writeln!(md_file, "|:-----------|:----------|")?;
        for ((_, population), frequency) in POPULATIONS.iter().zip(record.frequencies) {
            if frequency.is_some() {
                writeln!(md_file, "| {population} | {} |", format_frequency(frequency))?;
            }
        }
        writeln!(md_file)?;
    }

    let review_status = clinvar.clnrevstat.as_deref().map_or("not given".to_string(), readable);
    let stars = review_status_to_stars(clinvar.clnrevstat.as_deref());
    writeln!(md_file, "> **Review Status:** {review_status} ({stars} of 4 stars)")?;
    writeln!(md_file)?;

    // The TSV is a snapshot that can be older than the ClinVar VCF. Its own
    // classification is left out, because it could contradict the current one.
    let last_evaluated = record.note("DateLastEvaluated").split("; ").max().unwrap_or_default();
    for (label, text) in [
        ("Mode of Inheritance", record.note("ModeOfInheritance")),
        ("Preferred Values", record.note("PreferredValues")),
        ("Research Citations", record.note("Citations")),
        ("Date Last Evaluated (in the annotation snapshot)", last_evaluated),
    ] {
        if !text.is_empty() {
            writeln!(md_file, "> **{label}:** {text}")?;
            writeln!(md_file)?;
        }
    }

    writeln!(md_file, "</details>")?;

    Ok(())
}

/// The section that explains the terms of the markdown report
const UNDERSTANDING: &str = r#"<a id="understanding-this-report"></a>
## Understanding This Report

**Clinical Significance Categories:**

- **Pathogenic variants** are genetic changes that have strong evidence for causing disease or health conditions.

- **Likely Pathogenic variants** have good but not definitive evidence suggesting they cause disease.

- **Conflicting Interpretations** are variants where different labs or researchers have come to different conclusions about their significance.

- **Variants of Uncertain Significance (VUS)** are genetic changes where there is currently not enough evidence to determine if they are potentially harmful or harmless.

- **Likely Benign variants** have good evidence suggesting they do not cause disease.

- **Benign variants** are genetic changes that are known to be harmless based on strong evidence.

**Important Note:** Having a pathogenic or likely pathogenic variant doesn't necessarily mean you will develop the condition, as other factors like environment, lifestyle, and additional genetic factors also play important roles.

**Other Terms:**

- **Genotype / Zygosity:**

  - **1/1, Homozygous** means the variant is present on both copies of the gene.

  - **0/1, Heterozygous** means the variant is present on only one copy of the gene.

  - **1, Hemizygous** means the variant is present on the only copy of the gene, as on the X or Y chromosome of a person who has one of each. Some input files write this as 1/1.

  - **Homoplasmic** and **Heteroplasmic** mean that a mitochondrial variant was called in all or in part of the mitochondrial DNA.

- **Population Frequencies** show how common the variant is in different populations. Rare variants (low percentage) may be more significant than common ones.

- **Review Stars** indicate the level of review in ClinVar, with more stars representing more thorough evaluation.
"#;

#[cfg(test)]
mod tests {
    use super::*;

    fn clinvar_line(clnsig: &str) -> String {
        format!("1\t1000\t1\tA\tG\t.\t.\tALLELEID=1;CLNSIG={clnsig};GENEINFO=GENE1:1")
    }

    #[test]
    fn conflicting_is_read_under_both_clinvar_spellings() {
        for spelling in [
            "Conflicting_classifications_of_pathogenicity",
            "Conflicting_interpretations_of_pathogenicity",
        ] {
            let record = parse_clinvar_line(&clinvar_line(spelling), true, false)
                .unwrap_or_else(|| panic!("{spelling} dropped under --include-vus"));
            assert_eq!(record.classification.category(), "conflicting", "{spelling}");
            assert!(parse_clinvar_line(&clinvar_line(spelling), false, false).is_none(), "{spelling}");
        }
    }

    #[test]
    fn vus_sub_levels_are_uncertain_significance() {
        for clnsig in ["Uncertain_significance", "VUS-high", "VUS-mid", "VUS-low", "Uncertain_significance/VUS-high"] {
            let record = parse_clinvar_line(&clinvar_line(clnsig), true, false)
                .unwrap_or_else(|| panic!("{clnsig} dropped under --include-vus"));
            assert_eq!(record.classification.category(), "vus", "{clnsig}");
        }
    }

    #[test]
    fn clnsig_terms_are_whole_terms_with_modifiers_stripped() {
        let terms = ClinSigTerms::parse("Pathogenic/Likely_pathogenic,_low_penetrance|risk_factor");
        assert!(terms.pathogenic && terms.likely_pathogenic);
        assert!(!terms.benign && !terms.likely_benign && !terms.uncertain && !terms.conflicting);
        assert_eq!(ClinSigTerms::parse("not_provided|other"), ClinSigTerms::default());
        assert_eq!(ClinSigTerms::parse("Uncertain_risk_allele"), ClinSigTerms::default());
    }

    #[test]
    fn terms_from_more_than_one_tier_are_conflicting_and_reported_only_as_conflicting() {
        for clnsig in [
            "Pathogenic/Benign",
            "Likely_pathogenic|Likely_benign",
            "Pathogenic/Uncertain_significance",
            "Uncertain_significance/Likely_benign",
            "Conflicting_classifications_of_pathogenicity|risk_factor",
        ] {
            assert_eq!(ClinSigTerms::parse(clnsig).classify(), Classification::Conflicting, "{clnsig}");
            let without_vus = parse_clinvar_line(&clinvar_line(clnsig), false, true).map(|record| record.classification);
            assert_eq!(without_vus, clnsig.ends_with("risk_factor").then_some(Classification::RiskOrDrug), "{clnsig}");
            let record = parse_clinvar_line(&clinvar_line(clnsig), true, false)
                .unwrap_or_else(|| panic!("{clnsig} dropped under --include-vus"));
            assert_eq!(record.classification.category(), "conflicting", "{clnsig}");
        }
    }

    #[test]
    fn non_tier_terms_leave_the_tier_alone() {
        let cases = [
            ("Pathogenic|risk_factor", Classification::Pathogenic),
            ("Pathogenic/Likely_pathogenic/Pathogenic,_low_penetrance|other", Classification::Pathogenic),
            ("Likely_pathogenic/Likely_risk_allele", Classification::LikelyPathogenic),
            ("Uncertain_significance/Uncertain_risk_allele", Classification::Uncertain),
            ("Benign/Likely_benign|drug_response", Classification::Benign),
            ("Likely_benign|association", Classification::LikelyBenign),
            ("drug_response", Classification::RiskOrDrug),
            ("not_provided", Classification::Other),
        ];
        for (clnsig, expected) in cases {
            assert_eq!(ClinSigTerms::parse(clnsig).classify(), expected, "{clnsig}");
        }
        assert!(parse_clinvar_line(&clinvar_line("not_provided"), true, true).is_none());
    }

    #[test]
    fn risk_and_drug_terms_are_reported_apart_from_pathogenic() {
        let class = |clnsig: &str, vus: bool, benign: bool| {
            parse_clinvar_line(&clinvar_line(clnsig), vus, benign).map(|record| record.classification)
        };
        for clnsig in ["drug_response", "risk_factor", "association", "protective", "Likely_risk_allele", "association|other"] {
            assert_eq!(class(clnsig, false, false), Some(Classification::RiskOrDrug), "{clnsig}");
        }
        assert_eq!(Classification::RiskOrDrug.category(), "risk_or_drug_response");
        assert_eq!(class("Pathogenic|drug_response", false, false), Some(Classification::Pathogenic));
        // A class that was not asked for does not hide the drug response.
        assert_eq!(class("Benign|drug_response", false, false), Some(Classification::RiskOrDrug));
        assert_eq!(class("Benign|drug_response", false, true), Some(Classification::Benign));
        for clnsig in ["association_not_found", "Uncertain_risk_allele", "other"] {
            assert_eq!(class(clnsig, true, true), None, "{clnsig}");
        }
    }

    #[test]
    fn a_variant_of_the_reference_genome_is_only_a_risk_or_drug_response() {
        let record = |r: &str, clnsig: &str| parse_clinvar_line(&format!("1\t1000\t1\t{r}\t.\t.\t.\tCLNSIG={clnsig}"), true, true);
        assert_eq!(record("T", "drug_response").unwrap().key(), variant_key("1", 1000, "t", REFERENCE_ALLELE));
        assert!(record("T", "Pathogenic").is_none());
        assert!(record("GGCGGC", "drug_response").is_none());
    }

    fn final_record(pos: u32, gene: &str, classification: Classification) -> FinalRecord {
        FinalRecord {
            clinvar: ClinVarRecord {
                chr: "1".to_string(),
                pos,
                ref_allele: "A".to_string(),
                alt_allele: "G".to_string(),
                clnsig: "Pathogenic".to_string(),
                genes: Some(gene.to_string()),
                allele_id: None,
                clnrevstat: Some("criteria_provided,_single_submitter".to_string()),
                clndn: None,
                af_esp: None,
                af_exac: None,
                af_tgp: None,
                classification,
            },
            annotation: Annotation::default(),
            genotype: "0/1".to_string(),
            allele_indices: vec![1],
            failed_filters: None,
            frequencies: PopulationFrequencies::default(),
        }
    }

    /// Writes a markdown report for `records` and returns its text.
    fn markdown_report(records: &[FinalRecord], tag: &str) -> String {
        let path = std::env::temp_dir().join(format!("pathogenic-test-{}-{tag}.md", std::process::id()));
        let args = Args {
            build: "GRCh38".to_string(),
            input: PathBuf::from("input.vcf"),
            include_vus: true,
            include_benign: true,
            markdown_report: true,
        };
        let report = Report {
            records,
            args: &args,
            build: "GRCH38",
            clinvar_date: "2026-01-01",
            warnings: &[],
            total_variants: 99,
            uncalled_records: 3,
            command_run: "pathogenic".to_string(),
            time: Utc::now(),
        };
        generate_markdown_report(&report, &path).unwrap();
        let text = fs::read_to_string(&path).unwrap();
        fs::remove_file(&path).unwrap();
        text
    }

    #[test]
    fn summary_table_counts_the_records_each_section_lists() {
        let classes = [
            (Classification::Pathogenic, 2),
            (Classification::LikelyPathogenic, 3),
            (Classification::Uncertain, 1),
            (Classification::Conflicting, 4),
            (Classification::Benign, 2),
            (Classification::LikelyBenign, 5),
            (Classification::RiskOrDrug, 1),
        ];
        let mut records = Vec::new();
        for (class, n) in classes {
            for _ in 0..n {
                let pos = 1000 + records.len() as u32;
                records.push(final_record(pos, &format!("GENE{pos}"), class));
            }
        }
        let text = markdown_report(&records, "summary");
        for row in [
            "| Pathogenic | 2 |",
            "| Likely Pathogenic | 3 |",
            "| Uncertain Significance | 1 |",
            "| Conflicting | 4 |",
            "| Benign | 2 |",
            "| Likely Benign | 5 |",
            "| Risk Factor or Drug Response | 1 |",
            "| **Total Variants Reported** | **18** |",
        ] {
            assert!(text.lines().any(|line| line == row), "missing summary row {row:?}");
        }
        // Each section lists its records once in its table and once in its details.
        let anchors: Vec<&str> = text.lines().filter_map(|line| line.strip_prefix("<a id=\"variant-")).collect();
        assert_eq!(anchors.len(), records.len());
        // A table row links to its own variant, so no two sections may share an anchor.
        assert_eq!(anchors.iter().collect::<HashSet<_>>().len(), anchors.len(), "{anchors:?}");
        assert!(text.contains("| [GENE1002](#variant-likely-pathogenic-variants-1) |"), "{text}");
        assert!(text.contains("<a id=\"variant-likely-pathogenic-variants-1\"></a>\n### 1. GENE1002"), "{text}");
    }

    #[test]
    fn zygosity_counts_allele_copies_whatever_the_phase() {
        use Zygosity::*;
        let cases = [
            ("1", "0/1", 1, Heterozygous),
            ("1", "0|1", 1, Heterozygous),
            ("1", "1|0", 1, Heterozygous),
            ("1", "1/1", 1, Homozygous),
            ("1", "1|1", 1, Homozygous),
            ("1", "|1|1", 1, Homozygous),
            ("1", "1/2", 1, Heterozygous),
            ("1", "1|2", 2, Heterozygous),
            ("1", "2/2", 2, Homozygous),
            ("1", "1", 1, Hemizygous),
            ("1", "1/.", 1, Unknown),
            ("1", "0/1", 2, Unknown),
            // Callers write diploid calls where there is one copy, or where there can be.
            ("X", "0/1", 1, Heterozygous),
            ("X", "1/1", 1, HomozygousX),
            ("X", "1", 1, Hemizygous),
            ("Y", "1/1", 1, Hemizygous),
            ("Y", "0/1", 1, Unknown),
            ("MT", "1/1", 1, Homoplasmic),
            ("MT", "1", 1, Homoplasmic),
            ("MT", "0/1", 1, Heteroplasmic),
        ];
        for (chr, genotype, allele_index, expected) in cases {
            assert_eq!(Zygosity::of(genotype, &[allele_index], chr), expected, "{chr} {genotype} allele {allele_index}");
        }
        assert_eq!(Zygosity::of("1/2", &[1, 2], "1"), Homozygous);
    }

    #[test]
    fn phased_and_multiallelic_calls_mark_the_alleles_they_hold() {
        let allele = |index: usize, alt: &str| (variant_key("1", 100, "A", alt), vec![index]);
        let carried = |genotype: &str| {
            parse_input_line(&format!("1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT\t{genotype}")).unwrap().carried
        };
        assert_eq!(carried("0|2"), BTreeMap::from([allele(0, REFERENCE_ALLELE), allele(2, "T")]));
        assert_eq!(carried("2/1"), BTreeMap::from([allele(1, "G"), allele(2, "T")]));
        assert_eq!(carried("1/1"), BTreeMap::from([allele(1, "G")]));
        // An index without an ALT allele is a malformed call, not a variant.
        assert!(carried("3/3").is_empty());
    }

    #[test]
    fn markdown_reports_phased_calls_with_their_zygosity() {
        let mut het = final_record(1000, "GENEA", Classification::Pathogenic);
        het.genotype = "0|1".to_string();
        het.frequencies[0] = Some(0.25);
        let mut hom = final_record(2000, "GENEB", Classification::Pathogenic);
        hom.genotype = "1|1".to_string();
        let text = markdown_report(&[het, hom], "zygosity");
        // The "|" is escaped: a bare one ends the cell and moves every later value,
        // the frequencies too, one column to the right.
        assert!(text.contains("| 0\\|1, Heterozygous | Pathogenic | 25.00% | N/A |"), "{text}");
        assert!(text.contains("| 1\\|1, Homozygous | Pathogenic | N/A |"), "{text}");
        assert!(!text.contains("Unknown |"), "{text}");
    }

    #[test]
    fn a_record_without_a_genotype_call_carries_no_allele() {
        for line in [
            "1\t100\t.\tA\tG\t.\tPASS\t.",
            "1\t100\t.\tA\tG\t.\tPASS\t.\tDP\t12",
            "1\t100\t.\tA\tG\t.\tPASS\t.\tGT",
            "1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP\t./.:3",
        ] {
            let variant = parse_input_line(line).unwrap();
            assert!(!variant.is_called(), "{line}");
            assert!(variant.carried.is_empty(), "{line}");
        }
        let hom_ref = parse_input_line("1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0").unwrap();
        assert!(hom_ref.is_called());
        assert_eq!(hom_ref.carried, BTreeMap::from([(variant_key("1", 100, "A", REFERENCE_ALLELE), vec![0])]));
    }

    #[test]
    fn markdown_reports_how_many_records_had_no_call() {
        let text = markdown_report(&[final_record(1000, "GENEA", Classification::Pathogenic)], "uncalled");
        assert!(text.contains("**Records Without a Genotype Call (not evaluated):** 3"), "{text}");
    }

    #[test]
    fn review_stars_are_read_as_the_clinvar_vcf_writes_them() {
        let cases = [
            ("practice_guideline", 4),
            ("reviewed_by_expert_panel", 3),
            ("criteria_provided,_multiple_submitters,_no_conflicts", 2),
            ("criteria_provided,_single_submitter", 1),
            ("criteria_provided,_conflicting_classifications", 1),
            ("no_assertion_criteria_provided", 0),
            ("no_classification_provided", 0),
        ];
        for (status, stars) in cases {
            assert_eq!(review_status_to_stars(Some(status)), stars, "{status}");
        }
        assert_eq!(review_status_to_stars(None), 0);
    }

    #[test]
    fn every_gene_of_a_clinvar_record_is_kept() {
        let line = "1\t1000\t1\tA\tG\t.\t.\tCLNSIG=Pathogenic;GENEINFO=GENE1:1|GENE2:2";
        assert_eq!(parse_clinvar_line(line, false, false).unwrap().genes.as_deref(), Some("GENE1|GENE2"));
    }

    #[test]
    fn every_way_to_write_a_change_gives_one_key() {
        let cases = [
            ((100, "A", "G"), (100, "A", "G")),
            ((100, "a", "g"), (100, "A", "G")),
            ((99, "TAG", "TGG"), (100, "A", "G")),
            ((100, "AT", "GC"), (100, "AT", "GC")),
            // A deletion after the base before it, and with the repeat it is in
            ((100, "ATCT", "A"), (101, "TCT", "")),
            ((101, "TCTT", "T"), (101, "TCT", "")),
            // An insertion alone, padded by another ALT allele, and with its repeat
            ((100, "C", "CT"), (101, "", "T")),
            ((100, "CTT", "CTTT"), (101, "", "T")),
            ((101, "TT", "TTT"), (101, "", "T")),
            ((100, "A", "<DEL>"), (100, "A", "<DEL>")),
            ((100, "A", "*"), (100, "A", "*")),
        ];
        for ((pos, r, a), (key_pos, removed, added)) in cases {
            let expected = ("1".to_string(), key_pos, removed.to_string(), added.to_string());
            assert_eq!(variant_key("1", pos, r, a), expected, "{pos} {r} -> {a}");
        }
    }

    #[test]
    fn a_change_that_can_move_left_is_noticed() {
        for (r, a, expected) in [
            ("A", "AA", true),
            ("aa", "A", true),
            ("C", "CAC", true),
            ("TCTT", "T", true),
            ("C", "CA", false),
            ("CTT", "CTTT", false),
            ("ATCT", "A", false),
            ("A", "G", false),
            ("AT", "GT", false),
            ("A", "<DEL>", false),
            ("A", "*", false),
        ] {
            assert_eq!(is_not_left_aligned(r, a), expected, "{r} -> {a}");
        }
        // Only alleles in the genotype count, and the reference allele is no change.
        for (genotype, expected) in [("0/2", true), ("2/2", true), ("0/1", false), ("0/0", false), ("./.", false)] {
            let line = format!("1\t100\t.\tC\tT,CAC\t.\tPASS\t.\tGT\t{genotype}");
            assert_eq!(parse_input_line(&line).unwrap().not_left_aligned, expected, "{genotype}");
        }
    }

    #[test]
    fn a_change_of_several_letters_is_taken_apart() {
        let letters = |r: &str, a: &str| {
            let letters = single_letters(&variant_key("1", 100, r, a));
            letters.into_iter().map(|(_, pos, r, a)| format!("{pos}{r}>{a}")).collect::<Vec<_>>().join(" ")
        };
        assert_eq!(letters("CA", "TG"), "100C>T 101A>G");
        assert_eq!(letters("CGC", "TGT"), "100C>T 102C>T");
        assert_eq!(letters("ACA", "ATG"), "101C>T 102A>G");
        for (r, a) in [("A", "G"), ("AC", "AT"), ("CA", "C"), ("C", "CA"), ("CA", "TGG"), ("CA", "."), ("CAAAA", "<DEL>")] {
            assert_eq!(letters(r, a), "", "{r} -> {a}");
        }
    }

    #[test]
    fn an_input_change_of_several_letters_is_also_read_letter_by_letter() {
        let read = |alts: &str, genotype: &str| {
            let line = format!("1\t100\t.\tCA\t{alts}\t.\tPASS\t.\tGT\t{genotype}");
            let variant = parse_input_line(&line).unwrap();
            [variant.carried, variant.letters].map(|changes| {
                let text = changes.into_iter().map(|((_, pos, r, a), indices)| format!("{pos}{r}>{a} {indices:?}"));
                text.collect::<Vec<_>>().join(", ")
            })
        };
        assert_eq!(read("TG", "0/1"), ["100CA>TG [1]", "100C>T [1], 101A>G [1]"]);
        // Both alleles have the first letter, and one of them has only that.
        assert_eq!(read("TG,TA", "1/2"), ["100C>T [2, 1], 100CA>TG [1]", "101A>G [1]"]);
        // Both alleles have the first letter, next to another one.
        assert_eq!(read("TG,TC", "1/2"), ["100CA>TC [2], 100CA>TG [1]", "100C>T [1, 2], 101A>C [2], 101A>G [1]"]);
        assert_eq!(read("TG", "0/0"), ["", ""]);
        assert_eq!(read("C", "0/1"), ["101A> [1]", ""]);
    }

    /// The input has `CA -> TG` on one copy, and `A -> G` in a record of its own as well.
    #[test]
    fn each_call_of_a_letter_can_show_the_letters_together() {
        let call = |line: usize, genotype: &str| LetterCall {
            line,
            genotype: genotype.to_string(),
            allele_indices: vec![1],
            phase_set: None,
            failed_filters: None,
            longer: Vec::new(),
        };
        for (letters, expected) in [
            (vec![vec![call(1, "0/1")], vec![call(1, "0/1"), call(2, "0/1")]], Some(true)),
            (vec![vec![call(2, "0/1")], vec![call(1, "0/1"), call(2, "0/1")]], Some(true)),
            (vec![vec![call(3, "1|0")], vec![call(1, "0|1"), call(2, "1|1")]], Some(true)),
            (vec![vec![call(3, "1|0")], vec![call(1, "0|1"), call(2, "1|0")]], Some(true)),
            (vec![vec![call(3, "0/1")], vec![call(1, "0/1"), call(2, "0/1")]], None),
            (vec![vec![call(3, "1|0")], vec![call(1, "0|1")]], Some(false)),
            (vec![vec![call(3, "1|0")], vec![call(1, "0|1"), call(2, "0|1")]], Some(false)),
            (vec![vec![call(3, "1|0")], vec![call(1, "0|1"), call(2, "0/1")]], None),
            // `TGG` on one copy and `TGC` on the other, letter by letter: the second copy has all three.
            (
                vec![
                    vec![call(1, "1|0"), call(2, "0|1")],
                    vec![call(3, "1|0"), call(4, "0|1")],
                    vec![call(5, "0|1")],
                ],
                Some(true),
            ),
        ] {
            let calls: Vec<&[LetterCall]> = letters.iter().map(Vec::as_slice).collect();
            let (is_shared, chosen) = share_a_copy(&calls);
            assert_eq!(is_shared, expected, "{letters:?}");
            assert_eq!(chosen.len(), if expected == Some(true) { letters.len() } else { 0 }, "{letters:?}");
        }
    }

    /// Letters that have one call each
    fn one_each(calls: &[LetterCall]) -> Vec<&[LetterCall]> {
        calls.iter().map(std::slice::from_ref).collect()
    }

    #[test]
    fn letters_from_one_record_need_no_phase() {
        let call = |line: usize, genotype: &str, allele_indices: &[usize]| LetterCall {
            line,
            genotype: genotype.to_string(),
            allele_indices: allele_indices.to_vec(),
            phase_set: None,
            failed_filters: None,
            longer: Vec::new(),
        };
        for (calls, expected) in [
            (vec![call(1, "0/1", &[1]), call(1, "0/1", &[1])], Some(true)),
            (vec![call(1, "./1", &[1]), call(1, "./1", &[1])], Some(true)),
            (vec![call(1, "1/2", &[1]), call(1, "1/2", &[2])], Some(false)),
            (vec![call(1, "1/2", &[1, 2]), call(1, "1/2", &[2])], Some(true)),
            (vec![call(1, "0/1", &[1]), call(1, "0/1", &[1]), call(2, "1/1", &[1])], Some(true)),
            (vec![call(1, "0/1", &[1]), call(1, "0/1", &[1]), call(2, "0/1", &[1])], None),
            (vec![call(1, "0/1", &[1]), call(2, "0|1", &[1])], None),
            (vec![call(1, "0|1", &[1]), call(1, "0|1", &[1]), call(2, "0|1", &[1])], Some(true)),
            (vec![call(1, "0|1", &[1]), call(1, "0|1", &[1]), call(2, "1|0", &[1])], Some(false)),
        ] {
            assert_eq!(share_a_copy(&one_each(&calls)).0, expected, "{calls:?}");
        }
    }

    #[test]
    fn phase_decides_whether_letters_share_a_copy() {
        // Each letter as its genotype, with `:` and the phase set if it has one. The allele is 1.
        for (letters, expected) in [
            (&["1/1", "1/1"][..], Some(true)),
            (&["1/1", "0/1"], Some(true)),
            (&["1", "1"], Some(true)),
            (&["1/1", "1/."], Some(true)),
            (&["0|1", "0|1"], Some(true)),
            (&["0|1", "1|1", "0|1"], Some(true)),
            (&["0|1:7", "0|1:7"], Some(true)),
            (&["1|.", "1|0"], Some(true)),
            (&["0|1", "1|0"], Some(false)),
            (&["1|2", "2|1"], Some(false)),
            (&["1|.", ".|1"], None),
            (&["0/1", "0/1"], None),
            (&["0|1", "0/1"], None),
            (&["0|1:7", "0|1:9"], None),
            (&["0|1:7", "0|1"], None),
            (&["1/1", "0/1", "0/1"], None),
        ] {
            let calls: Vec<LetterCall> = letters
                .iter()
                .enumerate()
                .map(|(line, letter)| {
                    let (genotype, set) = letter.split_once(':').map_or((*letter, None), |(gt, set)| (gt, Some(set)));
                    LetterCall {
                        line,
                        genotype: genotype.to_string(),
                        allele_indices: vec![1],
                        phase_set: set.map(str::to_string),
                        failed_filters: None,
                        longer: Vec::new(),
                    }
                })
                .collect();
            assert_eq!(share_a_copy(&one_each(&calls)).0, expected, "{letters:?}");
        }
    }

    #[test]
    fn chromosome_names_are_those_of_clinvar() {
        for (name, expected) in [
            ("chr1", "1"),
            ("CHR1", "1"),
            ("22", "22"),
            ("chrX", "X"),
            ("23", "X"),
            ("chrM", "MT"),
            ("M", "MT"),
            ("chrUn_KI270742v1", "Un_KI270742v1"),
        ] {
            assert_eq!(normalize_chromosome(name), expected, "{name}");
        }
    }

    #[test]
    fn contig_lengths_tell_the_builds_apart() {
        let hg19 = vec![parse_contig("ID=chr1,length=249250621>").unwrap()];
        let hg38 = vec![parse_contig("ID=chrUn_1,length=5>").unwrap(), parse_contig("ID=1,assembly=b38,length=248956422>").unwrap()];
        assert!(check_contigs(&hg19, "GRCH37").is_ok());
        assert!(check_contigs(&hg38, "GRCH38").is_ok());
        assert!(check_contigs(&hg19, "GRCH38").unwrap_err().contains("its length in GRCh37"));
        assert!(check_contigs(&hg38, "GRCH37").unwrap_err().contains("its length in GRCh38"));
        // CHM13's chromosome 9, and a length that PLINK derived from the last variant
        assert!(check_contigs(&[("9".to_string(), 150617247)], "GRCH38").unwrap_err().contains("more than the 138394717"));
        assert!(check_contigs(&[("1".to_string(), 248900001)], "GRCH38").is_ok());
        assert!(parse_contig("ID=chr1>").is_none());
    }

    #[test]
    fn rows_of_one_variant_are_merged_without_repeats() {
        let mut merged = String::new();
        for value in ["Autosomal dominant", "", "Autosomal recessive", "Autosomal dominant", "Autosomal"] {
            add_distinct(&mut merged, value);
        }
        assert_eq!(merged, "Autosomal dominant; Autosomal recessive; Autosomal");
    }

    /// Serves `body` from 127.0.0.1 over HTTP/1.1 with range support. The range
    /// ending at the last byte is answered with `last_range_status` instead of
    /// 206, and with one byte short when `short_last_range` is set.
    fn serve(body: Vec<u8>, last_range_status: u16, short_last_range: bool) -> String {
        use std::net::TcpListener;
        use std::sync::Arc;

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let body = Arc::new(body);
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let mut stream = stream.unwrap();
                let body = Arc::clone(&body);
                std::thread::spawn(move || {
                    let mut reader = BufReader::new(stream.try_clone().unwrap());
                    let mut request_line = String::new();
                    reader.read_line(&mut request_line).unwrap();
                    let mut range = None;
                    loop {
                        let mut header = String::new();
                        reader.read_line(&mut header).unwrap();
                        let header = header.trim_end().to_ascii_lowercase();
                        if header.is_empty() {
                            break;
                        }
                        if let Some(value) = header.strip_prefix("range: bytes=") {
                            let (start, end) = value.split_once('-').unwrap();
                            range = Some((start.parse::<usize>().unwrap(), end.parse::<usize>().unwrap()));
                        }
                    }
                    let last = body.len() - 1;
                    let response = if request_line.starts_with("HEAD") {
                        format!(
                            "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nAccept-Ranges: bytes\r\nConnection: close\r\n\r\n",
                            body.len()
                        )
                        .into_bytes()
                    } else {
                        let (start, end) = range.expect("a ranged GET");
                        if end == last && last_range_status != 206 {
                            format!(
                                "HTTP/1.1 {last_range_status} Failed\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
                            )
                            .into_bytes()
                        } else {
                            let stop = if end == last && short_last_range { end } else { end + 1 };
                            let chunk = &body[start..stop];
                            let mut response = format!(
                                "HTTP/1.1 206 Partial Content\r\nContent-Length: {}\r\nContent-Range: bytes {start}-{end}/{}\r\nConnection: close\r\n\r\n",
                                chunk.len(),
                                body.len()
                            )
                            .into_bytes();
                            response.extend_from_slice(chunk);
                            response
                        }
                    };
                    stream.write_all(&response).unwrap();
                });
            }
        });
        format!("http://{addr}/file")
    }

    fn download_body() -> Vec<u8> {
        (0..10_007u32).map(|i| (i % 251) as u8).collect()
    }

    /// Downloads `url` into a fresh temporary file; returns the result and the file's bytes, if written.
    fn download(url: &str, tag: &str) -> (Result<(), Box<dyn Error>>, Option<Vec<u8>>) {
        let dir = std::env::temp_dir().join(format!("pathogenic-dl-{}-{tag}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let out = dir.join("file");
        let mut log = File::create(dir.join("download.log")).unwrap();
        let result = download_file(url, &out, &mut log);
        let written = fs::read(&out).ok();
        // Close the log first: on a network filesystem an open file keeps its directory non-empty.
        drop(log);
        fs::remove_dir_all(&dir).unwrap();
        (result, written)
    }

    #[test]
    fn a_parallel_download_reassembles_its_chunks_in_order() {
        let body = download_body();
        let (result, written) = download(&serve(body.clone(), 206, false), "complete");
        result.unwrap();
        assert_eq!(written.as_deref(), Some(body.as_slice()));
    }

    #[test]
    fn a_failed_chunk_fails_the_download_by_name() {
        let (result, written) = download(&serve(download_body(), 500, false), "failed");
        let message = result.expect_err("a failed chunk must fail the download").to_string();
        assert!(message.contains("chunk") && message.contains("-10006):"), "{message}");
        assert!(written.is_none(), "a failed download wrote the file");
    }

    #[test]
    fn a_short_chunk_fails_the_download_by_name() {
        let (result, written) = download(&serve(download_body(), 206, true), "short");
        let message = result.expect_err("a short chunk must fail the download").to_string();
        assert!(message.contains("-10006): received"), "{message}");
        assert!(written.is_none(), "a failed download wrote the file");
    }
}
