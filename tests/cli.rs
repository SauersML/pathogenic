//! Runs the program on synthetic data. `clinvar_data/` is filled beforehand, so
//! nothing is downloaded.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// The empty block that ends every BGZF file
const BGZF_END: &[u8] = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\x1b\0\x03\0\0\0\0\0\0\0\0\0";

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)
}

/// Runs `pathogenic --build GRCh38` on `input` in a fresh directory
fn run(test: &str, input: &str, flags: &[&str]) -> (PathBuf, Output) {
    run_build("GRCh38", "1000genomes.vcf.gz", test, input, flags)
}

/// Runs the program with the same ClinVar data and the 1000 Genomes `fixture` under the names they have for `build`
fn run_build(build: &str, onekg: &str, test: &str, input: &str, flags: &[&str]) -> (PathBuf, Output) {
    let cached = build.to_uppercase();
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(test);
    let _ = fs::remove_dir_all(&dir);
    let data = dir.join("clinvar_data");
    fs::create_dir_all(&data).unwrap();

    let clinvar = File::create(data.join(format!("clinvar_{cached}.vcf.gz"))).unwrap();
    let mut gz = flate2::write::GzEncoder::new(clinvar, flate2::Compression::default());
    gz.write_all(&fs::read(fixture("clinvar.vcf")).unwrap()).unwrap();
    gz.finish().unwrap().write_all(BGZF_END).unwrap();

    let summary = File::create(data.join("clinvar_summary_pathogenic.tsv.xz")).unwrap();
    let mut xz = xz2::write::XzEncoder::new(summary, 1);
    xz.write_all(&fs::read(fixture("summary.tsv")).unwrap()).unwrap();
    xz.finish().unwrap();

    fs::copy(fixture(onekg), data.join(format!("1000GENOMES-phase_3_{cached}.vcf.gz"))).unwrap();
    fs::copy(fixture(&format!("{onekg}.csi")), data.join(format!("1000GENOMES-phase_3_{cached}_vcf.gz.csi"))).unwrap();
    fs::write(dir.join("sample.vcf"), input).unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_pathogenic"))
        .current_dir(&dir)
        .env("HTTPS_PROXY", "http://127.0.0.1:9") // a download would fail, not reach a server
        .args(["--build", build, "--input", "sample.vcf"])
        .args(flags)
        .output()
        .unwrap();
    (dir, output)
}

/// The text of the one report whose name ends with `suffix`
fn report(dir: &Path, suffix: &str) -> String {
    let paths: Vec<PathBuf> = fs::read_dir(dir.join("reports"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.to_str().unwrap().ends_with(suffix))
        .collect();
    assert_eq!(paths.len(), 1, "{suffix}: {paths:?}");
    fs::read_to_string(&paths[0]).unwrap()
}

/// The CSV report's rows, each as column name -> value
fn csv_rows(dir: &Path) -> Vec<HashMap<String, String>> {
    let text = report(dir, ".csv");
    let rows = csv::Reader::from_reader(text.as_bytes()).deserialize().map(|row| row.unwrap()).collect();
    rows
}

/// The values of `columns` in every row
fn values<'a>(rows: &'a [HashMap<String, String>], columns: &[&str]) -> Vec<Vec<&'a str>> {
    rows.iter().map(|row| columns.iter().map(|column| row[*column].as_str()).collect()).collect()
}

/// Asserts that the run failed with `message` and left no report to be read as a negative result
fn assert_refused((dir, output): (PathBuf, Output), message: &str) {
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "the run succeeded");
    assert!(stderr.contains(message), "{stderr}");
    let reports = fs::read_dir(dir.join("reports")).map_or(0, |entries| entries.count());
    assert_eq!(reports, 0, "a refused input left a report");
}

fn sample() -> String {
    fs::read_to_string(fixture("sample.vcf")).unwrap()
}

#[test]
fn reports_the_carried_pathogenic_variants() {
    let (dir, output) = run("pathogenic_only", &sample(), &[]);
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));

    // Not reported: 1:3000 is conflicting, 1:4000 is called 0/0 and 1:5000 has no call.
    let rows = csv_rows(&dir);
    assert_eq!(
        values(&rows, &["Chromosome", "Position", "Reference Allele", "Alternate Allele", "Gene", "Genotype", "Zygosity", "Review Stars", "Failed Filters"]),
        [
            ["1", "1000", "A", "G", "GENE1", "0|1", "Heterozygous", "1", ""],
            // Written CTT -> CTTT in the input, next to another ALT allele
            ["1", "2000", "C", "CT", "GENE2A|GENE2B", "1/2", "Heterozygous", "2", ""],
            ["1", "5500", "C", "T", "GENE6", "1/.", "Unknown", "0", ""],
            ["2", "8000", "A", "C", "GENE7", "0/1", "Heterozygous", "1", "LowQual"],
            ["X", "6000", "G", "T", "GENE8", "1/1", "Homozygous", "3", ""],
            ["MT", "7000", "A", "G", "GENE9", "0/1", "Heteroplasmic", "4", ""],
        ]
    );
    // A population without data is empty, and one with a frequency of zero is 0.
    assert_eq!(
        values(&rows, &["AF_AFR", "AF_AMR", "AF_EAS", "AF_EUR", "AF_SAS", "AF_EXAC"]),
        [
            ["0.3", "0", "0.0008", "0.05", "0.25", "0.00007"],
            ["0.125", "0", "0", "0", "0", ""],
            ["", "", "", "", "", ""],
            ["", "", "", "", "", ""],
            ["", "", "", "", "", ""],
            ["", "", "", "", "", ""],
        ]
    );
    // One variant's annotation rows, one per condition, are merged.
    assert_eq!(rows[0]["Mode of Inheritance"], "Autosomal recessive inheritance; Autosomal dominant inheritance");
    assert_eq!(rows[0]["Comments"], "A \"quoted\" comment");
    assert_eq!(rows[1]["Mode of Inheritance"], "");

    let markdown = report(&dir, "_report.md");
    for expected in [
        "- **ClinVar Release:** `2020-01-01`",
        "- The input file has 2 samples. Only the first, FIRST, is reported.",
        "- 1 of 9 input records have no genotype call and are not evaluated.",
        "- 1 records have a partial genotype call",
        "- 1 of the reported variants failed the input file's own quality filters",
        "- The local ClinVar release is ",
        "| Pathogenic | 4 |",
        "| Likely Pathogenic | 2 |",
        "| Risk Factor or Drug Response | 0 |",
        "| Conflicting | Not Analyzed |",
        "| [GENE1](#variant-pathogenic-variants-1) | Chr 1:1000 | A -> G | Condition one, Condition two | 0\\|1, Heterozygous | Pathogenic, risk factor | 30.00% | 0.00% | 0.08% | 5.00% | 25.00% |",
        "| [GENE2A, GENE2B](#variant-likely-pathogenic-variants-1) |",
        "0/1, Heterozygous (failed quality filters) |",
        "This call failed the input file's own quality filters (`LowQual`)",
        "> **Review Status:** criteria provided, multiple submitters, no conflicts (2 of 4 stars)",
        "> **Mode of Inheritance:** Autosomal recessive inheritance; Autosomal dominant inheritance",
        "> **Preferred Values:** NM_000001.1(GENE1):c.1A>G (p.Met1Val)",
        "> **Research Citations:** 101; 102; 103",
        "> **Date Last Evaluated (in the annotation snapshot):** 2021-05-01",
        "A variant that is not listed here has not been ruled out.",
    ] {
        assert!(markdown.contains(expected), "missing {expected:?} in\n{markdown}");
    }
    assert!(!markdown.contains("## Risk Factors and Drug Response"), "{markdown}");

    let statistics = report(&dir, "_stats.txt");
    for expected in ["pathogenic: 6", "Unique Genes: 7", "AFR_> 10%: 2", "AFR: 2 variants (33.3%)"] {
        assert!(statistics.contains(expected), "missing {expected:?} in\n{statistics}");
    }
}

/// ClinVar has the insertion in this repeat as `C -> CT` at 2000. Written at the repeat's
/// other end it is not found, and the report has to say that this can happen.
#[test]
fn an_insertion_that_is_not_left_aligned_gives_a_warning() {
    let input = sample().replace("2000\t.\tCTT\tC,CTTT", "2003\t.\tT\tG,TT");
    let (dir, output) = run("not_left_aligned", &input, &[]);
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert!(csv_rows(&dir).iter().all(|row| row["Position"] != "2000"));
    let warning = "- 1 records have an insertion or deletion that is not left-aligned.";
    assert!(report(&dir, "_report.md").contains(warning));

    let (dir, _) = run("left_aligned", &sample(), &[]);
    assert!(!report(&dir, "_report.md").contains("not left-aligned"));
}

/// ClinVar has `CA -> TG` at 3500 as one variant, and the input has a record for each letter.
#[test]
fn neighbouring_letters_on_one_copy_are_reported_as_clinvars_change() {
    for (name, first, second, expected) in [
        ("both", "1/1", "1/1", Some(["1/1", "Homozygous", "LowQual"])),
        ("one_on_both", "1/1", "0/1", Some(["0/1", "Heterozygous", "LowQual"])),
        ("in_phase", "1|0", "1|0", Some(["1|0", "Heterozygous", "LowQual"])),
        ("apart", "1|0", "0|1", None),
        ("undecided", "0/1", "0/1", None),
        ("one_letter", "0/1", "0/0", None),
        ("one_letter_left_out", "1/1", "", None),
    ] {
        let mut input = sample() + &format!("chr1\t3500\t.\tC\tT\t.\tPASS\t.\tGT\t{first}\t./.\n");
        if !second.is_empty() {
            input += &format!("chr1\t3501\t.\tA\tG\t.\tLowQual\t.\tGT\t{second}\t./.\n");
        }
        let (dir, output) = run(&format!("letters_{name}"), &input, &[]);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        let mut rows = csv_rows(&dir);
        rows.retain(|row| row["Position"] == "3500");
        assert_eq!(values(&rows, &["Genotype", "Zygosity", "Failed Filters"]), Vec::from_iter(expected), "{name}");
        assert!(rows.iter().all(|row| row["Reference Allele"] == "CA" && row["Alternate Allele"] == "TG"));

        let markdown = report(&dir, "_report.md");
        assert_eq!(markdown.contains("The sample may carry 1 changes of several letters"), name == "undecided", "{name}");
        assert_eq!(markdown.contains("1:3500 CA -> TG (Pathogenic)"), name == "undecided", "{name}");
    }
}

/// ClinVar has `A -> G` at 1000 and `CA -> TG` at 3500, and the input has both in longer changes.
#[test]
fn an_input_change_of_several_letters_is_compared_letter_by_letter() {
    let input = sample().replace("chr1\t1000\t.\tA\tG\t", "chr1\t999\t.\tCA\tTG\t")
        + "chr1\t3500\t.\tCAG\tTGC\t.\tPASS\t.\tGT\t0/1\t./.\n";
    let (dir, output) = run("one_record", &input, &[]);
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let mut rows = csv_rows(&dir);
    rows.retain(|row| ["999", "1000", "3500"].contains(&row["Position"].as_str()));
    assert_eq!(
        values(&rows, &["Position", "Reference Allele", "Alternate Allele", "Genotype", "Zygosity"]),
        [["1000", "A", "G", "0|1", "Heterozygous"], ["3500", "CA", "TG", "0/1", "Heterozygous"]]
    );
    assert!(!report(&dir, "_report.md").contains("changes of several letters"));

    // Two alleles of one record have the letter, or it has a record of its own too.
    for (name, records, expected) in [
        ("both_alleles", "chr1\t999\t.\tCA\tTG,CG\t.\tPASS\t.\tGT\t1/2\t./.\n", ["1/2", "Homozygous"]),
        (
            "own_record",
            "chr1\t999\t.\tCA\tTG\t.\tPASS\t.\tGT\t0/1\t./.\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t./.\n",
            ["1/1", "Homozygous"],
        ),
    ] {
        let kept: String = sample().split_inclusive('\n').filter(|line| !line.starts_with("chr1\t1000\t")).collect();
        let (dir, output) = run(name, &(kept + records), &[]);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        let mut rows = csv_rows(&dir);
        rows.retain(|row| row["Position"] == "1000");
        assert_eq!(values(&rows, &["Genotype", "Zygosity"]), [expected], "{name}");
    }
}

/// Records of the first sample, given as `POS REF ALT GT`
fn records(calls: &[&str]) -> String {
    let record = |call: &&str| {
        let fields: Vec<&str> = call.split(' ').collect();
        format!("chr1\t{}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\t./.\n", fields[0], fields[1], fields[2], fields[3])
    };
    calls.iter().map(record).collect()
}

/// ClinVar has `G -> A` at 3701. In the codon TGG it makes the stop codon TGA, but with `GG -> CA`
/// the codon is TCA, which is no stop.
#[test]
fn a_variant_inside_a_longer_change_is_named_in_a_warning() {
    let (mut found, mut wanted) = (Vec::new(), Vec::new());
    for (name, calls, position, expected) in [
        ("letter", &["3700 GG CA 0/1"][..], "3701", Some("1:3701 G -> A (Pathogenic) in GG -> CA.")),
        ("letters", &["3500 CAG TGC 0/1"], "3500", Some("1:3500 CA -> TG (Pathogenic) in CAG -> TGC.")),
        ("also_alone", &["3700 GG CA 0/1", "3701 G A 1/1"], "3701", Some("1:3701 G -> A (Pathogenic) in GG -> CA.")),
        // One copy has the letter alone, and the genotype counts both.
        ("one_alone", &["3700 GG CA,GA 1/2"], "3701", Some("1:3701 G -> A (Pathogenic) in GG -> CA.")),
        // Each copy has the letter in another longer change.
        (
            "two_longer",
            &["3700 GG CA 0|1", "3700 GG TA 1|0"],
            "3701",
            Some("1:3701 G -> A (Pathogenic) in GG -> CA and GG -> TA."),
        ),
        // The same for a change of several letters, in one record or two
        ("letters_too", &["3500 CAG TGG,TGC 1/2"], "3500", Some("1:3500 CA -> TG (Pathogenic) in CAG -> TGC.")),
        ("two_records", &["3500 CA TG 0|1", "3500 CAG TGC 1|0"], "3500", Some("1:3500 CA -> TG (Pathogenic) in CAG -> TGC.")),
        ("only_alone", &["3700 GG GA,GC 1/2"], "3701", None),
        // ClinVar has the longer change, and the other copy has one letter of it.
        ("whole", &["3500 CA TG,TA 1/2"], "3500", None),
        ("alone", &["3701 G A 0/1"], "3701", None),
    ] {
        let (dir, output) = run(&format!("inside_{name}"), &(sample() + &records(calls)), &[]);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        assert_eq!(csv_rows(&dir).iter().filter(|row| row["Position"] == position).count(), 1, "{name}");
        let markdown = report(&dir, "_report.md");
        let warning = markdown.lines().find(|line| line.contains("as part of a longer change"));
        let warning = warning.and_then(|line| line.split_once("The sample has "));
        found.push((name, warning.map(|(_, text)| text.to_string())));
        let text = "1 of ClinVar's changes as part of a longer change. ClinVar describes each of them alone, and the effect of the longer change can be another one:";
        wanted.push((name, expected.map(|names| format!("{text} {names}"))));
    }
    assert_eq!(found, wanted);
}

/// ClinVar has `CAG -> TGC` at 3600, and one copy of the sample has all three letters. The input has
/// two records for a letter, one for each copy.
#[test]
fn letters_with_two_records_each_are_put_together_on_their_copy() {
    let mut found = Vec::new();
    for (name, calls) in [
        // The copies are TGG and TGC.
        ("letters", &["3600 C T 1|0", "3600 C T 0|1", "3601 A G 1|0", "3601 A G 0|1", "3602 G C 0|1"][..]),
        // The copies are TGC and TGG.
        ("overlap", &["3600 CA TG 0|1", "3600 C T 1|0", "3601 AG GC 1|0"]),
    ] {
        let (dir, output) = run(&format!("two_records_{name}"), &(sample() + &records(calls)), &[]);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        let mut rows = csv_rows(&dir);
        rows.retain(|row| row["Position"] == "3600");
        let columns = ["Reference Allele", "Alternate Allele", "Genotype", "Zygosity"];
        found.push(format!("{name}: {}", values(&rows, &columns).concat().join(" ")));
    }
    assert_eq!(found, ["letters: CAG TGC 0|1 Heterozygous", "overlap: CAG TGC 1|0 Heterozygous"]);
}

#[test]
fn flags_add_the_other_classes() {
    let (dir, output) = run("all_classes", &sample(), &["--vus", "--benign", "--markdown-report=false"]);
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let rows = csv_rows(&dir);
    let added: Vec<_> = values(&rows, &["Position", "Alternate Allele", "Significance Category", "Is Alt Pathogenic"])
        .into_iter()
        .filter(|row| row[2] != "pathogenic")
        .collect();
    assert_eq!(added, [["2000", "C", "benign", "false"], ["3000", "A", "conflicting", "false"]]);
    assert_eq!(fs::read_dir(dir.join("reports")).unwrap().count(), 2, "--markdown-report=false wrote a report");
}

#[test]
fn an_input_from_another_build_is_refused() {
    let hg19 = sample().replace("length=248956422", "length=249250621");
    assert_refused(run("build_in_header", &hg19, &[]), "Wrong genome build");

    // Without contig lines the reference bases show it.
    let mut shifted = String::from("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFIRST\n");
    for (pos, r, a) in [(1000, "C", "G"), (2000, "T", "A"), (4000, "G", "C"), (5000, "C", "T"), (5500, "A", "T"), (3000, "G", "A")] {
        shifted += &format!("1\t{pos}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t0/1\n");
    }
    assert_refused(run("build_in_bases", &shifted, &["--vus"]), "At 5 of 6 positions shared with ClinVar");
}

/// GRCh38 has the usual base at factor V Leiden. In GRCh37 the reference genome itself has the variant,
/// so the REF allele of the input is the one to report.
#[test]
fn risk_factors_and_drug_responses_have_their_own_section() {
    let leiden = |build: &str, test: &str, record: &str| {
        let onekg = if build == "GRCh37" { "1000genomes_GRCh37.vcf.gz" } else { "1000genomes.vcf.gz" };
        let input = format!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFIRST\n\
             1\t7500\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n1\t{record}\n"
        );
        let (dir, output) = run_build(build, onekg, test, &input, &[]);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        let columns = ["Position", "Alternate Allele", "Clinical Significance", "Is Alt Pathogenic", "Significance Category", "Gene", "Zygosity", "Review Stars"];
        let rows: Vec<Vec<String>> =
            csv_rows(&dir).iter().map(|row| columns.iter().map(|column| row[*column].clone()).collect()).collect();
        assert_eq!(rows[0], ["7500", "A", "drug_response", "false", "risk_or_drug_response", "GENE10", "Homozygous", "1"]);
        let markdown = report(&dir, "_report.md");
        assert!(markdown.contains("| Pathogenic | 0 |\n| Likely Pathogenic | 0 |"), "{markdown}");
        assert!(markdown.contains("\n## Risk Factors and Drug Response\n\n- **Drug response:** "), "{markdown}");
        assert!(!markdown.contains("## Pathogenic Variants"), "{markdown}");
        (rows, markdown)
    };

    let (rows, markdown) = leiden("GRCh38", "leiden_38", "169549811\t.\tC\tT\t.\tPASS\t.\tGT\t0/1");
    assert_eq!(rows[1..], [["169549811", "T", "drug_response", "false", "risk_or_drug_response", "F5", "Heterozygous", "3"]]);
    assert!(markdown.contains(
        "| [F5](#variant-risk-factors-and-drug-response-2) | Chr 1:169549811 | C -> T | Thrombophilia due to factor V Leiden | 0/1, Heterozygous | drug response |"
    ), "{markdown}");
    assert!(markdown.contains("> **Review Status:** reviewed by expert panel (3 of 4 stars)"), "{markdown}");

    let (rows, markdown) = leiden("GRCh37", "leiden_37", "169519049\t.\tT\tC\t.\tPASS\t.\tGT\t0/1");
    assert_eq!(rows[1..], [["169519049", ".", "drug_response", "false", "risk_or_drug_response", "F5", "Heterozygous", "3"]]);
    assert!(markdown.contains("| Chr 1:169519049 | T, as in the reference genome |"), "{markdown}");
    assert!(markdown.contains("Your DNA has `T`. The reference genome has this variant too."), "{markdown}");

    // Two copies of the usual base
    let (rows, _) = leiden("GRCh37", "no_leiden_37", "169519049\t.\tT\tC\t.\tPASS\t.\tGT\t1/1");
    assert_eq!(rows.len(), 1);
}

/// Ensembl's GRCh37 folder has a file with GRCh38 positions, which earlier versions downloaded
#[test]
fn cached_frequencies_of_another_build_are_not_used() {
    let hg19 = sample().replace("length=248956422", "length=249250621");
    let (dir, output) = run_build("GRCh37", "1000genomes.vcf.gz", "frequencies_build", &hg19, &[]);
    assert!(!output.status.success(), "it did not try to download the right file");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("1000GENOMES-phase_3_GRCH37.vcf.gz does not have GRCH37 positions"), "{stdout}");
    assert!(!dir.join("clinvar_data/1000GENOMES-phase_3_GRCH37.vcf.gz").exists());
}

#[test]
fn an_input_that_cannot_be_evaluated_is_refused() {
    let sites_only = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1000\t.\tA\tG\t.\tPASS\t.\n";
    assert_refused(run("no_genotypes", sites_only, &[]), "None of the 1 records in sample.vcf has a genotype call");

    let raw_array_data = "# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t1000\tAG\n";
    assert_refused(run("not_a_vcf", raw_array_data, &[]), "Is it a VCF file?");

    let accessions = sample().replace("chr", "NC_");
    assert_refused(run("other_names", &accessions, &[]), "No record with a genotype call is on a chromosome named");
}
