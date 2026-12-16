# Pathogenic Variant Finder

This tool lists the variants in a VCF file that ClinVar classifies as pathogenic, as a risk factor or as relevant to a drug, with their population frequencies from the 1000 Genomes Project. It reads GRCh37 (hg19) and GRCh38 (hg38) files.

## Installation

With [Rust](https://rustup.rs) installed, this puts the program `pathogenic` into `~/.cargo/bin`:

```bash
cargo install --locked --git https://github.com/SauersML/pathogenic
```

On Linux the build needs the OpenSSL headers: `sudo apt-get install pkg-config libssl-dev` on Debian and Ubuntu.

## Usage

```bash
# Basic usage (pathogenic variants only)
pathogenic -b GRCh38 -i your_variants.vcf

# Include Variants of Uncertain Significance (VUS)
pathogenic -b GRCh38 -i your_variants.vcf -v

# Include benign variants
pathogenic -b GRCh38 -i your_variants.vcf -n

# Include both VUS and benign variants
pathogenic -b GRCh38 -i your_variants.vcf -v -n

# Disable markdown report generation
pathogenic -b GRCh38 -i your_variants.vcf --markdown-report=false
```

### Command-line Arguments

- `--build`, `-b`: Genome build, must be either "GRCh37" (hg19) or "GRCh38" (hg38)
- `--input`, `-i`: Path to the input VCF file (can be uncompressed or gzipped)
- `--include-vus`, `-v`, `--vus`: Include variants of uncertain significance and variants with conflicting classifications in the output
- `--include-benign`, `-n`, `--benign`: Include benign variants in the output
- `--markdown-report`, `--md-report`: Generate markdown report (enabled by default, use `--markdown-report=false` to disable)

### How a ClinVar record is classified

The tool reads the terms of the record's `CLNSIG` field (separated by `/` and `|`; a suffix such as `,_low_penetrance` qualifies the term before it) and places each classification term in one of three tiers:

- **pathogenic**: `Pathogenic`, `Likely_pathogenic`
- **uncertain**: `Uncertain_significance` and its sub-levels `VUS-high`, `VUS-mid`, `VUS-low`
- **benign**: `Benign`, `Likely_benign`

A record is **conflicting** when ClinVar says so (`Conflicting_classifications_of_pathogenicity`, formerly `Conflicting_interpretations_of_pathogenicity`) or when its terms come from more than one tier, for example both a pathogenic and a benign term. That is ClinVar's own rule for its aggregate classification. A conflicting record is never counted as pathogenic or benign; it is reported with `--include-vus` in its own category.

Terms outside the three tiers do not change a record's tier. Those about a risk or a drug response are `drug_response`, `risk_factor`, `association`, `protective`, `Likely_risk_allele` and `Established_risk_allele`. A record that has one of them, and is not in a tier that is reported, is listed under **risk factors and drug response**, apart from the pathogenic variants. That includes factor V Leiden, which ClinVar classifies as `drug_response`. Records with only other terms (`not_provided`, `other`, `Affects`, `Uncertain_risk_allele`, ...) are not reported.

## Output

The tool generates the following output files in the `reports/` directory:

### 1. CSV Report File

The CSV report contains detailed information about all identified variants with the following columns:

- Chromosome, Position, Reference Allele, Alternate Allele
- Clinical Significance
- Is Alt Pathogenic
- Significance Category (pathogenic, risk_or_drug_response, benign, vus, conflicting)
- Gene (every gene that ClinVar lists for the variant, separated by `|`)
- ClinVar Allele ID
- Clinical Disease Name (CLNDN)
- Genotype
- Review Stars (0-4 star rating system)
- Allele frequencies:
  - ESP, ExAC, and 1000 Genomes Project (TGP)
  - Population-specific frequencies (AFR, AMR, EAS, EUR, SAS)
- Detailed annotations:
  - Molecular and Functional Consequences
  - Mode of Inheritance
  - Preferred Values
  - Citations
  - Comments and Family Data
  - Record Status
  - Description
  - Date Last Evaluated
- Zygosity
- Failed Filters: the input file's own quality filters that the call failed (`FILTER` and the sample's `FT`)

The detailed annotations come from a snapshot of ClinVar in this repository, which has a row for each condition of a variant. A field lists the distinct values of all rows, separated by `; `. The snapshot can be older than the ClinVar VCF, which decides the classification. An empty frequency means that there are no data, not that the frequency is zero.

Depending on available data, many of these fields may not be available.

### 2. Statistics Text File

A companion statistics file summarizing the analysis settings and results:

- Analysis settings (input file, genome build, variant types included)
- Command used to run the analysis
- Total variants processed and reported
- Number of unique genes
- Counts of each variant classification type
- Distribution of allele frequencies across populations

### 3. Markdown Report File

A comprehensive, human-readable markdown report that includes:

- Analysis settings and command used
- Summary statistics with variant counts by category
- Table of contents linking to different sections
- Detailed variant information organized by clinical significance
- Tables of the variants, sorted by position
- Detailed information about each variant including:
  - Location, DNA change, and genotype
  - Clinical significance and disease associations
  - Population frequencies
  - Mode of inheritance and other annotations
- Understanding section with explanations of terms

### Output File Naming

Output files follow this naming convention:
```
[input_filename]_[analysis_type]_[timestamp].csv
[input_filename]_[analysis_type]_[timestamp]_stats.txt
[input_filename]_[analysis_type]_[timestamp]_report.md
```

Where `analysis_type` is `standard`, or names what the flags added: `vus`, `benign` or `vus_benign`.

## How It Works

### Which variants are compared, and how

Only alleles in the genotype (GT) of the first sample count. A record with no call (no GT field, no sample column, or a missing call such as `./.`) is not evaluated: nothing says the sample carries its alleles. The number of such records is printed and written to the statistics file and the markdown summary.

Variants are compared by the bases that they remove and add, not by how a file writes them, so `CTT -> CTTT` next to another allele in one record matches `C -> CT`. Insertions and deletions in repeats must be left-aligned in the input, which most variant callers do. `bcftools norm -f reference.fa -m -any` does it for any file, also where an insertion shares its record with another allele and cannot be moved on its own. The reports warn when the sample has insertions or deletions that are not left-aligned.

A change of several neighbouring letters, such as `CA -> TG`, can be one record or one for each letter, in ClinVar and in the input. If the input has one record, the tool also looks up each letter by itself. In a longer change, the effect of some of its letters can differ from what ClinVar says about them alone, so a warning names them, also if the other copy of the chromosome has them alone. There is no such warning if the input has the neighbouring changes in records of their own. If ClinVar has one record and the input several, the tool reports ClinVar's record if one copy of the chromosome certainly has all the letters: at most one of them is not on every copy, or their genotypes are phased (`0|1`, with the same `PS`) and share a copy. If the input does not say, a warning names ClinVar's record instead. The genotype in the report is that of a letter that is not on every copy, if there is one.

### Checks on the input

An empty report reads like good news, so the tool stops with an error when the input cannot support one:

- the chromosome lengths in the header, or the reference bases at positions that ClinVar has too, are not those of `--build`
- no record has a genotype call
- no chromosome has a name the tool knows (1-22, X, Y, MT, with or without `chr`)
- the file has no VCF records

Other problems are printed and listed under "Warnings" in the reports: records without a call or with a partial one, more than one sample (only the first is read), variants that failed the input's own filters, insertions or deletions that are not left-aligned, hg19's `chrM` (another sequence than the one ClinVar uses, so it is skipped), a file that seems cut off, and a local ClinVar release older than 90 days.

### Reference data

The tool downloads the ClinVar VCF of the chosen build, a ClinVar summary table for the detailed annotations, and the 1000 Genomes frequencies from Ensembl. For GRCh37 these come from release 110, because the GRCh37 file of later releases has GRCh38 positions.

Downloads are kept in `clinvar_data/` and used again. ClinVar changes every week: to get the current release, delete `clinvar_data/clinvar_GRCH38.vcf.gz` (or `clinvar_GRCH37.vcf.gz`) and run the tool again. The reports name the release they used.

### What is not detected

A variant that is missing from the report has not been ruled out. The tool does not see positions that the input file leaves out, large deletions and duplications, or repeat expansions.

An insertion or deletion next to a changed letter, such as `CAG -> TG`, is found only if ClinVar and the input both have it as one record or both as two. There is no warning otherwise.

At some positions the reference genome itself has the variant. GRCh37 has factor V Leiden, for example, and ClinVar then gives `.` as the alternate allele. The tool reports such single bases if they are risk factors or drug responses and the input file has a call there. A file that lists only the differences from the reference leaves the position out when both copies have the variant, so the report cannot show it. Pathogenic records of this kind are not reported: some are changes that ClinVar could not write as an alternate allele, such as repeat expansions, and would match everyone.

## Logging

The tool maintains a log file (`pathogenic.log`) that captures all processing steps and can be useful for troubleshooting.

## Limits

Do not use this for clinical purposes.
- I might have written a bug in the code.
- Your input file might be wrong.
- Your input file may be right, but different somehow than the files I tested on.
- I did not test this extensively. The automated tests (`cargo test`) use small synthetic files.
- You might have done something wrong. For example, you entered the wrong genome build.
- The data in the database might be wrong about pathogenicity of some variant.
- You don't know how to interpret the results.
- You don't know how to interpret mode of inheritance.
- You don't know how to assess evidence for or confidence in pathogenicity.
- Your input file is imputed or has spurious genotype calls.
- Many other reasons not listed here.

What can you use this for?
- Finding potentially pathogenic variants to follow up on via other means.

## Disclaimer
This software is provided for educational purposes only. Results generated by the Pathogenic Variant Finder should not be used for medical diagnosis or to inform clinical decisions without proper validation by qualified healthcare professionals. The developers make no warranties, express or implied, regarding the accuracy, completeness, or reliability of the information provided by this tool. Users should be aware that variant classifications and pathogenicity assessments may change over time as new evidence emerges. Always consult with certified genetic counselors, clinical geneticists, or other appropriate healthcare providers for the interpretation of genetic variants in a medical context.
