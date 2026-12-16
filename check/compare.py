"""Compare the reports of `pathogenic` with `bcftools norm` and the ClinVar VCF.

    python3 -I check/compare.py GRCh38 target/release/pathogenic WORK_FOLDER

Every input goes two ways. The program under test reads it as it is. bcftools splits and
left-aligns it, and the same for ClinVar, and equal lines are the expected report. The inputs:

- benchmark genomes of the Genome in a Bottle consortium, with every class of ClinVar record
- the sites of 1000 Genomes in Ensembl's notation, every ALT carried by the sample
- ClinVar's own reported records, those at one position joined into records with several ALTs
- ClinVar's changes of several neighbouring letters, with a record for each letter: on one copy,
  on different copies, with nothing said about it, and with a letter missing. Also with two of the
  letters, or all of them, in one record
"""

import collections
import csv
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request

BUILD, PROGRAM, WORK = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
CHROMOSOMES = [*map(str, range(1, 23)), "X", "Y", "MT"]
FASTA = "https://storage.googleapis.com/hail-common/references/" + {
    "GRCh37": "human_g1k_v37.fasta.gz",
    "GRCh38": "Homo_sapiens_assembly38.fasta.gz",
}[BUILD]
GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
GENOMES = {
    name: f"{GIAB}{folder}/NISTv4.2.1/{BUILD}/{name}_{BUILD}_1_22_v4.2.1_benchmark.vcf.gz"
    for name, folder in {
        "HG001": "NA12878_HG001",
        "HG002": "AshkenazimTrio/HG002_NA24385_son",
        "HG005": "ChineseTrio/HG005_NA24631_son",
    }.items()
}
CLINVAR = f"{WORK}/clinvar_data/clinvar_{BUILD.upper()}.vcf.gz"
CATALOGUE = f"{WORK}/clinvar_data/1000GENOMES-phase_3_{BUILD.upper()}.vcf.gz"
REFERENCE = f"{WORK}/reference.fa"
DEFAULT = {"pathogenic", "risk_or_drug_response"}
EVERY = DEFAULT | {"vus", "conflicting", "benign"}


def say(*parts):
    print(*parts, flush=True)


def download(url, path):
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as response, open(path, "wb") as file:
                shutil.copyfileobj(response, file, 1 << 20)
                expected = response.headers.get("Content-Length")
            if expected and os.path.getsize(path) != int(expected):
                raise OSError(f"{os.path.getsize(path)} of {expected} bytes")
            return
        except OSError as error:
            say("  download failed:", url, error)
            time.sleep(20 * (attempt + 1))
    sys.exit(f"cannot download {url}")


def reference_lines():
    with urllib.request.urlopen(FASTA, timeout=120) as packed, gzip.open(packed, "rt") as text:
        yield from text


def write_reference():
    """The chromosomes of the reference, under ClinVar's names for them."""
    missing, keep = set(CHROMOSOMES), False
    with open(REFERENCE, "w") as file:
        for line in reference_lines():
            if line[0] == ">":
                if not missing:
                    break
                name = line[1:].split()[0].removeprefix("chr")
                name = "MT" if name == "M" else name
                keep = name in missing
                missing.discard(name)
                line = f">{name}\n"
            if keep:
                file.write(line)
    if missing:
        sys.exit(f"the reference has no {missing}")
    subprocess.run(["samtools", "faidx", REFERENCE], check=True)


def pipeline(*commands):
    """The lines that a chain of programs prints. Any failure stops the run."""
    log = open(f"{WORK}/pipeline.log", "w+")
    processes, source = [], None
    for command in commands:
        process = subprocess.Popen(command, stdin=source, stdout=subprocess.PIPE, stderr=log, text=True)
        if source:
            source.close()  # or a program would wait for ever when the next one in the chain has died
        processes.append(process)
        source = process.stdout
    yield from source
    codes = [process.wait() for process in processes]
    log.seek(0)
    messages = log.read()
    if any(codes):
        sys.exit(f"{commands} ended with {codes}: {messages[-3000:]}")
    if mismatches := messages.count("REF_MISMATCH"):
        say(f"  {mismatches} records whose REF is not the reference's")


def category(clnsig):
    """The class of a CLNSIG value and whether it names a risk or a drug response, by the README's rules."""
    terms = {re.sub(r",_.*", "", term) for term in re.split(r"[/|]", clnsig)}
    tiers = {
        "pathogenic": {"Pathogenic", "Likely_pathogenic"},
        "vus": {"Uncertain_significance", "VUS-high", "VUS-mid", "VUS-low"},
        "benign": {"Benign", "Likely_benign"},
    }
    found = [name for name, names in tiers.items() if terms & names]
    risk = bool(terms & {"drug_response", "risk_factor", "association", "protective", "Likely_risk_allele", "Established_risk_allele"})
    if len(found) > 1 or any(term.startswith("Conflicting_") for term in terms):
        return "conflicting", risk
    return (found[0] if found else "other"), risk


def reported_as(clnsig, wanted):
    name, risk = category(clnsig)
    if name in wanted:
        return name
    return "risk_or_drug_response" if risk else None


def read_clinvar():
    """ClinVar after bcftools norm: (chromosome, position, REF, ALT) -> [(allele ID, CLNSIG)]"""
    records, as_reference = collections.defaultdict(list), {}
    given, unusual, moved = [], 0, 0
    path, bases = f"{WORK}/clinvar_bases.vcf", re.compile("[ACGT]+").fullmatch
    with gzip.open(CLINVAR, "rt") as lines, open(path, "w") as file:
        file.write("##fileformat=VCFv4.2\n" + contigs() + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for line in lines:
            if line[0] == "#":
                continue
            chromosome, position, _, ref, alt, _, _, info = line.rstrip("\n").split("\t")
            if chromosome not in CHROMOSOMES:
                continue
            info = dict(entry.partition("=")[::2] for entry in info.split(";"))
            allele, clnsig = info["ALLELEID"], sys.intern(info.get("CLNSIG", "."))
            if alt == ".":
                as_reference[allele] = chromosome, int(position), ref, clnsig
            elif bases(ref) and bases(alt):
                file.write(f"{chromosome}\t{position}\t{len(given)}\t{ref}\t{alt}\t.\t.\t.\n")
                given.append((allele, clnsig))
            else:
                unusual += 1
    for line in pipeline(
        ["bcftools", "norm", "-f", REFERENCE, "-c", "w", "--old-rec-tag", "OLD", path],
        ["bcftools", "query", "-u", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%ID\t%INFO/OLD\n"],
    ):
        chromosome, position, ref, alt, number, old = line.rstrip("\n").split("\t")
        moved += old != "."
        records[sys.intern(chromosome), int(position), ref, alt].append(given[int(number)])
    if sum(map(len, records.values())) != len(given):
        sys.exit("bcftools norm lost ClinVar records")
    doubled = sum(len(entries) > 1 for entries in records.values())
    say(f"ClinVar: {len(given)} records, {moved} changed by left-aligning, {doubled} variants with more than one record;",
        f"left out: {len(as_reference)} without an ALT, {unusual} with other letters than ACGT")
    return records, as_reference


def read_sample(path):
    """The alleles that the first sample carries, after bcftools norm: variant -> (GT, record before) of
    its last record, and for changes that keep the length variant -> (GT, PS, record before) of each"""
    names = f"{WORK}/names.txt"
    with open(names, "w") as file:
        file.writelines(f"chr{name} {name}\n" for name in CHROMOSOMES)
        file.write("chrM MT\n")
    carried, same_length = {}, {}
    lines = pipeline(
        ["bcftools", "annotate", "--rename-chrs", names, path],
        ["bcftools", "norm", "-f", REFERENCE, "-c", "w", "-m", "-any", "--old-rec-tag", "OLD"],
        ["bcftools", "query", "-u", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/OLD[\t%GT\t%PS]\n"],
    )
    for line in lines:
        chromosome, position, ref, alt, old, genotype, phase_set = line.rstrip("\n").split("\t")[:7]
        if "1" in re.split(r"[/|]", genotype):
            variant = chromosome, int(position), ref, alt
            carried[variant] = genotype, old
            if len(ref) == len(alt):
                same_length[variant] = (*same_length.get(variant, ()), (genotype, phase_set, old))
    return carried, same_length


def single_letters(variant):
    """The single-letter changes in a change of several letters"""
    chromosome, position, ref, alt = variant
    return [(chromosome, position + i, r, a) for i, (r, a) in enumerate(zip(ref, alt)) if r != a]


def letters_of(same_length):
    """The single letters of the input's changes: letter -> its calls, first those of records of its own.
    A call is (GT, PS, the record before bcftools norm, the longer changes that have the letter there)."""
    letters, together = collections.defaultdict(dict), 0
    for variant in sorted(same_length, key=lambda variant: len(variant[2]) > 1):
        parts = tuple(single_letters(variant))
        for number, (genotype, phase_set, old) in enumerate(same_length[variant]):
            record = record_before(old) if old != "." else (variant, number)
            together += len(parts) > 1
            for letter in parts:
                shown, longer = genotype, [parts] if len(parts) > 1 else []
                if record in letters[letter]:
                    # Two ALTs of one record have this letter, so the copies of both count.
                    before, _, _, longer_before = letters[letter][record]
                    pairs = zip(re.split(r"[/|]", before), re.split(r"[/|]", genotype))
                    shown = ("|" if "|" in genotype else "/").join("1" if "1" in pair else min(pair) for pair in pairs)
                    longer = longer_before + longer if longer_before and longer else []
                letters[letter][record] = shown, phase_set, record, longer
    say(f"  changes of several letters in one record of the input: {together}")
    return {letter: list(calls.values()) for letter, calls in letters.items()}


def record_before(old):
    """The input record in bcftools' CHROM|POS|REF|ALTS|INDEX. A made-up sample has a record with more
    than two ALTs several times, with two of them in each genotype (1/2, 3/4)."""
    *record, index = old.split("|") if old.count("|") > 3 else (*old.split("|"), 1)
    return *record, (int(index) - 1) // 2


def whole_change(letters):
    """For the calls of each letter of a change: its genotype if one copy has all the letters, "" if none
    has, None if the calls do not say; and the calls that show it."""
    fixed = {}
    for number, calls in enumerate(letters):
        for call in calls:
            if set(re.split(r"[/|]", call[0])) == {"1"}:
                fixed.setdefault(number, call)
    if len(fixed) == len(letters):
        return fixed[0][0], list(fixed.values())
    # Which letters each copy has. The copies of two calls are the same ones in the same order if the
    # calls are from one record, or phased in one phase set.
    copies, members, others, is_complete = collections.defaultdict(dict), collections.Counter(), 0, True
    for number, calls in enumerate(letters):
        for call in calls if number not in fixed else ():
            genotype, phase_set, record, _ = call
            alleles = re.split(r"[/|]", genotype)
            orders = [record] if "/" in genotype else [record, ("phased", phase_set, len(alleles))]
            for order in orders:
                members[order] += 1
                for copy, allele in enumerate(alleles):
                    if allele == "1":
                        copies[order, copy].setdefault(number, call)
            others += 1
            is_complete &= "." not in alleles
    for found in copies.values():
        if len(found) + len(fixed) == len(letters):
            return found[min(found)][0], [*found.values(), *fixed.values()]
    return "" if is_complete and others in members.values() else None, []


def neighbours(carried, same_length, clinvar, wanted):
    """Neighbouring letters that ClinVar and the input have in different records, which bcftools norm
    does not put together or take apart: variant -> what whole_change says, letter -> GT, and how many
    of ClinVar's changes the sample has as part of a longer one"""
    def classes(variant):
        return {name for _, clnsig in clinvar.get(variant, ()) if (name := reported_as(clnsig, wanted))}

    letters = letters_of(same_length)
    answers = {variant: whole_change([letters[letter] for letter in single_letters(variant)])
              for variant in clinvar if len(variant[2]) == len(variant[3]) > 1 and variant not in carried
              and classes(variant) and all(letter in letters for letter in single_letters(variant))}
    joined = {variant: genotype for variant, (genotype, _) in answers.items()}
    changes = {variant: set(found) for variant in same_length if len(found := single_letters(variant)) > 1}
    inside = collections.defaultdict(list)  # letter -> the changes of several letters that have it
    for found in changes.values():
        for letter in found:
            inside[letter].append(found)
    parts = sum(bool(classes(letter)) for letter in inside)
    parts += sum(any(own < longer for letter in own for longer in inside[letter]) for variant, own in changes.items() if classes(variant))
    for variant, (_, calls) in answers.items():
        own = set(single_letters(variant))
        parts += any(not set(longer) <= own for call in calls for longer in call[3])
    split = [letter for letter in letters if letter not in carried and classes(letter)]
    for title, found in (
        ("on one copy", [variant for variant, genotype in joined.items() if genotype]),
        ("on different copies", [variant for variant, genotype in joined.items() if genotype == ""]),
        ("undecided", [variant for variant, genotype in joined.items() if genotype is None]),
        ("one change in the input, several in ClinVar", split),
    ):
        counts = collections.Counter(name for variant in found for name in classes(variant))
        say(f"  neighbouring letters, {title}: {len(found)}", dict(counts))
        for variant in sorted(found, key=lambda variant: "pathogenic" not in classes(variant))[:4]:
            say("    ", *variant, classes(variant), "GT:PS", *[":".join(letters[letter][0][:2]) for letter in single_letters(variant)])
    return joined, {letter: calls[0][0] for letter, calls in letters.items()}, parts


def run_program(path, flags):
    reports = f"{WORK}/reports"
    shutil.rmtree(reports, ignore_errors=True)
    started = time.time()
    with open(f"{WORK}/program.log", "w+") as log:
        process = subprocess.Popen([PROGRAM, "-b", BUILD, "-i", path, *flags], cwd=WORK, stdout=log, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(process.pid, 0)
        log.seek(0)
        text = log.read()
    if status:
        sys.exit(f"pathogenic failed on {path}: {text[-3000:]}")
    say(f"  pathogenic {' '.join(flags)}: {time.time() - started:.0f} s, at most {usage.ru_maxrss / 1e6:.2f} GB of memory")
    for line in text.splitlines():
        if "[WARN]" in line:
            say("   ", line[:400])
    undecided = re.search(r"\[WARN\] The sample may carry (\d+) changes of several letters", text)
    parts = re.search(r"\[WARN\] The sample has (\d+) of ClinVar's changes as part of a longer change", text)
    (report,) = glob.glob(f"{reports}/*.csv")
    with open(report, newline="") as file:
        return list(csv.DictReader(file)), *(int(found[1]) if found else 0 for found in (undecided, parts))


def kind(ref, alt):
    if len(ref) == len(alt):
        return "single letter" if len(ref) == 1 else "several letters"
    return "deletion" if len(ref) > len(alt) else "insertion"


def can_move_left(old):
    """Whether the input wrote this change so that the program warns about it. `old` is bcftools'
    CHROM|POS|REF|ALTS|INDEX of a record that it split or moved, or "." for one it left alone."""
    if old == ".":
        return False
    _, _, ref, alts, *index = old.split("|")
    alt = alts.split(",")[int(index[0]) - 1 if index else 0]
    return len(ref) != len(alt) and (ref.endswith(alt) or alt.endswith(ref))


def differences(rows, expected):
    """What the program left out, what it added, and where class or copies differ."""
    rows = [row for row in rows if row["Alternate Allele"] != "."]
    reported = {row["ClinVar Allele ID"]: row for row in rows}
    missed = [allele for allele in expected if allele not in reported]
    invented = [allele for allele in reported if allele not in expected]
    other_class, other_copies = [], []
    for allele in reported.keys() & expected.keys():
        row, (variant, name, genotype, _) = reported[allele], expected[allele]
        if row["Significance Category"] != name:
            other_class.append(allele)
        copies = re.split(r"[/|]", genotype)
        if variant[0] not in ("X", "Y", "MT") and "." not in copies and len(copies) == 2:
            if row["Zygosity"] != ("Homozygous" if copies == ["1", "1"] else "Heterozygous"):
                other_copies.append(allele)
    return missed, invented, other_class, other_copies, len(rows) - len(reported)


def show(path, alleles, where):
    """Print some of the differing variants with the input's lines around them."""
    chosen = {allele: where[allele] for allele in alleles[:12] if where.get(allele)}
    near = collections.defaultdict(list)
    for allele, (chromosome, position, *_) in chosen.items():
        near[chromosome].append((position, allele))
    lines = collections.defaultdict(list)
    with (gzip.open if path.endswith("gz") else open)(path, "rt") as file:
        for line in file:
            if line[0] == "#":
                continue
            fields = line.split("\t", 5)
            for position, allele in near.get(fields[0].removeprefix("chr"), ()):
                if abs(int(fields[1]) - position) <= 60:
                    lines[allele].append(" ".join(f[:40] for f in (fields[1], *fields[3:5], line.rstrip().rsplit("\t", 1)[1].split(":")[0])))
    for allele, variant in chosen.items():
        say("     allele", allele, *[str(part)[:60] for part in variant], "| input:", "; ".join(lines[allele][:6]))


def compare(name, path, flags, wanted, clinvar, as_reference):
    say(f"=== {BUILD} {name}")
    carried, same_length = read_sample(path)
    rows, named, named_parts = run_program(path, flags)
    joined, letters, parts = neighbours(carried, same_length, clinvar, wanted)
    expected, doubled = {}, 0
    for variant in carried.keys() & clinvar.keys():
        entries = [(allele, reported_as(clnsig, wanted)) for allele, clnsig in clinvar[variant]]
        entries = [entry for entry in entries if entry[1]]
        doubled += len(entries) > 1
        for allele, shown_as in entries:
            expected[allele] = variant, shown_as, letters.get(variant, carried[variant][0]), carried[variant][1]
    for variant, genotype in {**{letter: letters[letter] for letter in letters.keys() - carried.keys()}, **joined}.items():
        if genotype:
            for allele, clnsig in clinvar.get(variant, ()):
                if shown_as := reported_as(clnsig, wanted):
                    expected[allele] = variant, shown_as, genotype, "."
    if not expected or not rows:
        sys.exit("nothing was compared")

    count = collections.Counter(kind(*variant[2:]) for variant, *_ in expected.values())
    several = sum("," in old.split("|")[3] for *_, old in expected.values() if old != ".")
    say(f"  sample: {len(carried)} variants; expected in the report: {len(expected)}", dict(count),
        f"from records with several ALTs: {several}; variants that ClinVar has twice: {doubled}")
    missed, invented, other_class, other_copies, repeated = differences(rows, expected)
    say(f"  RESULT {BUILD} {name}: expected {len(expected)}, reported {len(rows)}, missed {len(missed)}, invented {len(invented)},",
        f"other class {len(other_class)}, other number of copies {len(other_copies)}, reported twice {repeated},",
        f"undecided neighbours {sum(genotype is None for genotype in joined.values())}, in the warning {named},",
        f"in a longer change {parts}, in the warning {named_parts}")

    where = {allele: (*variant, shown_as, genotype, old) for allele, (variant, shown_as, genotype, old) in expected.items()}
    if missed:
        silent = [allele for allele in missed if not can_move_left(where[allele][-1])]
        say("   missed:", dict(collections.Counter(kind(*where[allele][2:4]) for allele in missed)),
            f"of these without a warning: {len(silent)}")
        show(path, silent, where)
        show(path, missed, where)
    if invented:
        found = {row["ClinVar Allele ID"]: (row["Chromosome"], int(row["Position"]), row["Reference Allele"], row["Alternate Allele"],
                                            row["Significance Category"], row["Genotype"]) for row in rows}
        say("   invented:", dict(collections.Counter(kind(*found[allele][2:4]) for allele in invented)))
        show(path, invented, found)
    for title, alleles in (("other class", other_class), ("other number of copies", other_copies)):
        if alleles:
            say(f"   {title}:")
            show(path, alleles, where)

    as_in_reference = [row for row in rows if row["Alternate Allele"] == "."]
    wrong = [row for row in as_in_reference if row["ClinVar Allele ID"] not in as_reference or "0" not in re.split(r"[/|]", row["Genotype"])]
    say(f"  variants of the reference genome itself: {len(as_in_reference)} reported, {len(wrong)} of them wrongly")

    # The comparison has to notice one variant that is gone and one that is new.
    gone = next(row for row in rows if row["Alternate Allele"] != ".")["ClinVar Allele ID"]
    changed = [row for row in rows if row["ClinVar Allele ID"] != gone] + [{**rows[0], "Alternate Allele": "A", "ClinVar Allele ID": "none"}]
    now_missed, now_invented, *_ = differences(changed, expected)
    if set(now_missed) != set(missed) | ({gone} & expected.keys()) or set(now_invented) != (set(invented) - {gone}) | {"none"}:
        sys.exit("the comparison does not notice a wrong report")
    return {**joined, **{variant: genotype for variant, (genotype, _) in carried.items()}}


def contigs():
    with open(REFERENCE + ".fai") as file:
        lengths = dict(line.split("\t")[:2] for line in file)
    return "".join(f"##contig=<ID={name},length={lengths[name]}>\n" for name in CHROMOSOMES)


def genotypes(alts):
    """GT values that together carry every ALT, two in each."""
    for first in range(1, alts + 1, 2):
        yield f"{first}/{first + 1}" if first < alts else f"0/{first}"


def write_sample(path, records):
    with open(path, "w") as file:
        file.write("##fileformat=VCFv4.2\n" + contigs())
        file.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        file.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        written = 0
        for chromosome, position, ref, alts in records:
            for genotype in genotypes(alts.count(",") + 1):
                file.write(f"{chromosome}\t{position}\t.\t{ref}\t{alts}\t.\tPASS\t.\tGT\t{genotype}\n")
                written += 1
    say(f"wrote {written} records to {os.path.basename(path)}")


def catalogue_records(clinvar, wanted, chromosomes):
    """The 1000 Genomes records close to a ClinVar variant of the wanted classes."""
    close = set()
    for (chromosome, position, *_), entries in clinvar.items():
        if chromosome in chromosomes and any(reported_as(clnsig, wanted) for _, clnsig in entries):
            close.update((chromosome, (position + shift) >> 6) for shift in (-64, 0, 64))
    bases = re.compile("[ACGT]+").fullmatch
    with gzip.open(CATALOGUE, "rt") as file:
        for line in file:
            if line[0] == "#":
                continue
            chromosome, position, _, ref, alts, _ = line.split("\t", 5)
            if (chromosome, int(position) >> 6) in close and bases(ref) and all(map(bases, alts.split(","))):
                yield chromosome, position, ref, alts


def joined_clinvar_records(clinvar):
    """ClinVar's reported variants, those at one position in one record."""
    path = f"{WORK}/reported.vcf"
    with open(path, "w") as file:
        file.write("##fileformat=VCFv4.2\n" + contigs() + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        order = {name: index for index, name in enumerate(CHROMOSOMES)}
        chosen = (variant for variant, entries in clinvar.items() if any(reported_as(clnsig, DEFAULT) for _, clnsig in entries))
        for chromosome, position, ref, alt in sorted(chosen, key=lambda variant: (order[variant[0]], *variant[1:])):
            if re.fullmatch("[ACGT]+", ref) and re.fullmatch("[ACGT]+", alt):
                file.write(f"{chromosome}\t{position}\t.\t{ref}\t{alt}\t.\t.\t.\n")
    for line in pipeline(["bcftools", "norm", "-m", "+any", path], ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n"]):
        yield line.rstrip("\n").split("\t")


# How the letters of a change are written: how many of them the first record has, GT:PS of the first
# record, GT:PS of the others, each of which can have several records, and whether one copy then has the
# change: True, False, or None if the calls do not say.
APART = {
    "on one copy": (1, "0|1:.", "0|1:.", True),
    "all but one letter on both copies": (1, "0/1:.", "1/1:.", True),
    "on different copies": (1, "0|1:.", "1|0:.", False),
    "unphased": (1, "0/1:.", "0/1:.", None),
    "in different phase sets": (1, "0|1:1", "0|1:2", None),
    "one letter missing": (1, None, "1/1:.", False),
    "all in one record": (None, "0/1:.", None, True),
    "two in one record, the others on the same copy": (2, "0|1:.", "0|1:.", True),
    "two in one record, the others on both copies": (2, "0/1:.", "1/1:.", True),
    "two in one record, the others on the other copy": (2, "0|1:.", "1|0:.", False),
    "two in one record, the others unphased": (2, "0/1:.", "0/1:.", None),
    "all on one copy, all but one on the other too": (1, "0|1:.", "1|0:. 0|1:.", True),
}


def write_apart(path, clinvar, wanted, together, first, others):
    """A sample with ClinVar's changes, `together` of the letters in the first record and one in each
    other. Returns those changes."""
    order = {name: index for index, name in enumerate(CHROMOSOMES)}
    bases = re.compile("[ACGT]+").fullmatch
    chosen, end = [], ("", 0)
    for variant in sorted((v for v in clinvar if len(v[2]) == len(v[3]) > 1), key=lambda v: (order[v[0]], *v[1:])):
        chromosome, position, ref, alt = variant
        if len(single_letters(variant)) <= (together or 1):
            continue
        is_free = chromosome != end[0] or position > end[1] + 1
        if is_free and bases(ref) and bases(alt) and any(reported_as(clnsig, wanted) for _, clnsig in clinvar[variant]):
            chosen.append(variant)
            end = chromosome, position + len(ref) - 1
    with open(path, "w") as file:
        file.write("##fileformat=VCFv4.2\n" + contigs())
        file.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        file.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
        file.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for variant in chosen:
            letters = single_letters(variant)
            head = letters[:together]
            start, end = head[0][1] - variant[1], head[-1][1] - variant[1] + 1
            records = [(*head[0][:2], variant[2][start:end], variant[3][start:end]), *letters[len(head):]]
            for number, (chromosome, position, ref, alt) in enumerate(records):
                for call in ((others if number else first) or "").split():
                    file.write(f"{chromosome}\t{position}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:PS\t{call}\n")
    return chosen


def main():
    os.makedirs(WORK, exist_ok=True)
    say(subprocess.run(["bcftools", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0])
    write_reference()
    genome_paths = {}
    for name, url in GENOMES.items():
        genome_paths[name] = f"{WORK}/{name}.vcf.gz"
        download(url, genome_paths[name])
    say("the first run, which downloads the reference data:")
    run_program(genome_paths["HG001"], [])
    say("the same run again:")
    run_program(genome_paths["HG001"], [])

    clinvar, as_reference = read_clinvar()
    for name, path in genome_paths.items():
        compare(name, path, ["-v", "-n"], EVERY, clinvar, as_reference)
    for name, records, flags, wanted in (
        ("ClinVar's own records, joined", joined_clinvar_records(clinvar), [], DEFAULT),
        ("1000 Genomes sites", catalogue_records(clinvar, DEFAULT, set(CHROMOSOMES)), [], DEFAULT),
        ("1000 Genomes sites, every class", catalogue_records(clinvar, EVERY, {"13", "17", "X"}), ["-v", "-n"], EVERY),
    ):
        path = f"{WORK}/made.vcf"
        write_sample(path, records)
        compare(name, path, flags, wanted, clinvar, as_reference)
    for name, (together, first, others, is_carried) in APART.items():
        path = f"{WORK}/made.vcf"
        chosen = write_apart(path, clinvar, EVERY, together, first, others)
        genotypes = compare(f"ClinVar's changes of several letters, {name}", path, ["-v", "-n"], EVERY, clinvar, as_reference)
        found = collections.Counter(None if genotypes.get(variant, "") is None else bool(genotypes.get(variant)) for variant in chosen)
        pathogenic = sum(any(reported_as(clnsig, DEFAULT) == "pathogenic" for _, clnsig in clinvar[variant]) for variant in chosen)
        say(f"  {len(chosen)} changes taken apart, {pathogenic} of them pathogenic; one copy has them:", dict(found))
        if not chosen or set(found) != {is_carried}:
            sys.exit("the expected report is not what this sample was made to have")


if __name__ == "__main__":
    main()
