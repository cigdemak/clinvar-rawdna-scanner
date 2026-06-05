#!/usr/bin/env python3
"""
Match an AncestryDNA raw genotype file against ClinVar variant_summary data.

This is an exploratory raw-data scan, not a medical or diagnostic test. It
reports ClinVar records whose rsIDs are present in the raw file and whose
clinical significance contains risk-oriented terms such as Pathogenic, Likely
pathogenic, Established risk allele, Likely risk allele, or Risk factor.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


DEFAULT_INPUT = Path("AncestryDNA.txt")
DEFAULT_CLINVAR = Path("clinvar_variant_summary.txt.gz")
DEFAULT_REPORT = Path("clinvar_risk_report.md")
DEFAULT_CSV = Path("clinvar_risk_matches.csv")
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"

BASES = {"A", "C", "G", "T"}
RISK_PATTERNS = (
    re.compile(r"\bpathogenic\b", re.IGNORECASE),
    re.compile(r"\blikely pathogenic\b", re.IGNORECASE),
    re.compile(r"\bpathogenic/likely pathogenic\b", re.IGNORECASE),
    re.compile(r"\bestablished risk allele\b", re.IGNORECASE),
    re.compile(r"\blikely risk allele\b", re.IGNORECASE),
    re.compile(r"\brisk factor\b", re.IGNORECASE),
)
NON_ACTIONABLE_EXACT = {
    "",
    "-",
    "association",
    "benign",
    "benign/likely benign",
    "likely benign",
    "no known pathogenicity",
    "not provided",
    "other",
    "uncertain significance",
}


@dataclass(frozen=True)
class Genotype:
    chrom: str
    position: str
    allele1: str
    allele2: str

    @property
    def formatted(self) -> str:
        return f"chr{self.chrom}:{self.position} {self.allele1}/{self.allele2}"


@dataclass(frozen=True)
class Match:
    rsid: str
    gene: str
    variation_id: str
    clinical_significance: str
    significance_category: str
    review_status: str
    origin_simple: str
    phenotype_list: str
    raw_genotype: str
    match_status: str
    inferred_variant_alleles: str
    allele_inference_note: str
    variant_name: str
    variant_type: str
    clinvar_assembly: str
    clinvar_chromosome: str
    clinvar_start: str
    clinvar_reference_vcf: str
    clinvar_alternate_vcf: str
    clinvar_url: str


def clean(value: str | None) -> str:
    return (value or "").strip()


def row_value(row: dict[str, str], *names: str) -> str:
    for name in names:
        value = row.get(name)
        if value:
            return clean(value)
    return ""


def normalize_allele(value: str) -> str:
    return clean(value).upper()


def normalize_chromosome(value: str) -> str:
    chrom = clean(value).upper().removeprefix("CHR")
    return {
        "23": "X",
        "24": "Y",
        "25": "MT",
        "26": "MT",
        "M": "MT",
        "MITO": "MT",
        "MITOCHONDRIAL": "MT",
    }.get(chrom, chrom)


def load_ancestry(path: Path) -> tuple[dict[str, Genotype], int]:
    genotypes: dict[str, Genotype] = {}
    record_count = 0
    with path.open(newline="") as handle:
        reader = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t")
        header = next(reader)
        if header != ["rsid", "chromosome", "position", "allele1", "allele2"]:
            raise ValueError(f"Unexpected AncestryDNA header: {header!r}")
        for rsid, chrom, pos, allele1, allele2 in reader:
            record_count += 1
            genotypes[rsid] = Genotype(
                chrom=chrom,
                position=pos,
                allele1=normalize_allele(allele1),
                allele2=normalize_allele(allele2),
            )
    return genotypes, record_count


def is_risk_significance(clinical_significance: str) -> bool:
    sig = clean(clinical_significance)
    if sig.lower() in NON_ACTIONABLE_EXACT:
        return False
    return any(pattern.search(sig) for pattern in RISK_PATTERNS)


def significance_category(clinical_significance: str) -> str:
    sig = clinical_significance.lower()
    if "risk factor" in sig or "risk allele" in sig:
        return "risk factor/risk allele"
    if "pathogenic" in sig:
        return "pathogenic/likely pathogenic"
    return "other risk-oriented significance"


def is_somatic_only(row: dict[str, str]) -> bool:
    origin_simple = row_value(row, "OriginSimple").lower()
    if not origin_simple:
        return False
    has_somatic = "somatic" in origin_simple
    has_germline_or_unknown = "germline" in origin_simple or "unknown" in origin_simple
    return has_somatic and not has_germline_or_unknown


def positions_agree(row: dict[str, str], genotype: Genotype) -> bool:
    raw_chrom = normalize_chromosome(genotype.chrom)
    clinvar_chrom = normalize_chromosome(row_value(row, "Chromosome"))
    if raw_chrom and clinvar_chrom and raw_chrom != clinvar_chrom:
        return False

    raw_pos = clean(genotype.position)
    clinvar_positions = {
        pos for pos in (row_value(row, "Start"), row_value(row, "PositionVCF")) if pos
    }
    return not clinvar_positions or raw_pos in clinvar_positions


def infer_variant_alleles(row: dict[str, str]) -> tuple[set[str], str]:
    variant_type = row_value(row, "Type").lower()
    ref = normalize_allele(row_value(row, "ReferenceAlleleVCF", "ReferenceAllele"))
    alt = normalize_allele(row_value(row, "AlternateAlleleVCF", "AlternateAllele"))

    alt_parts = [part for part in re.split(r"[,;/]", alt) if part]
    if alt_parts and all(part in BASES for part in alt_parts):
        if ref in BASES and len(alt_parts) == 1 and alt_parts[0] == ref:
            return set(), "ClinVar VCF reference and alternate alleles are identical; allele not interpretable"
        return set(alt_parts), "single-base alternate allele from ClinVar VCF"

    if "deletion" in variant_type or alt in {"-", "DEL"} or (ref and alt and len(ref) > len(alt)):
        return set(), "indel/deletion not interpreted from raw array I/D encoding"

    insertion_terms = ("insertion", "duplication", "tandem duplication")
    if any(term in variant_type for term in insertion_terms) or alt in {"INS", "+"} or (
        ref and alt and len(alt) > len(ref)
    ):
        return set(), "indel/insertion/duplication not interpreted from raw array I/D encoding"

    return set(), "could not infer a comparable raw-data allele from ClinVar"


def genotype_match_status(genotype: Genotype, variant_alleles: set[str]) -> str:
    if not variant_alleles:
        return "cannot infer allele"
    observed = {genotype.allele1, genotype.allele2}
    if genotype.allele1 == "0" or genotype.allele2 == "0":
        return "raw genotype contains no-call"
    if observed & variant_alleles:
        return "ClinVar variant allele observed in raw file"
    return "ClinVar variant allele not observed in raw file"


def parse_clinvar(path: Path, genotypes: dict[str, Genotype]) -> tuple[list[Match], Counter[str], int]:
    matches: list[Match] = []
    counters: Counter[str] = Counter()
    rows_read = 0
    seen: set[tuple[str, str, str, str]] = set()

    with gzip.open(path, "rt", newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows_read += 1
            counters["clinvar_rows"] += 1

            assembly = row_value(row, "Assembly")
            if assembly != "GRCh37":
                counters["skipped_non_grch37"] += 1
                continue

            rs_number = row_value(row, "RS#", "RS# (dbSNP)")
            if not rs_number or rs_number == "-":
                counters["skipped_no_rsid"] += 1
                continue
            rsid = rs_number if rs_number.startswith("rs") else f"rs{rs_number}"

            genotype = genotypes.get(rsid)
            if genotype is None:
                counters["skipped_rsid_not_in_raw_file"] += 1
                continue
            if not positions_agree(row, genotype):
                counters["skipped_position_mismatch"] += 1
                continue
            if is_somatic_only(row):
                counters["skipped_somatic_only"] += 1
                continue

            clinical_significance = row_value(row, "ClinicalSignificance")
            if not is_risk_significance(clinical_significance):
                counters["skipped_non_risk_significance"] += 1
                continue

            variation_id = row_value(row, "VariationID")
            phenotype_list = row_value(row, "PhenotypeList")
            key = (rsid, variation_id, clinical_significance, phenotype_list)
            if key in seen:
                counters["skipped_duplicate"] += 1
                continue
            seen.add(key)

            variant_alleles, inference_note = infer_variant_alleles(row)
            match_status = genotype_match_status(genotype, variant_alleles)
            counters[match_status] += 1

            matches.append(
                Match(
                    rsid=rsid,
                    gene=row_value(row, "GeneSymbol"),
                    variation_id=variation_id,
                    clinical_significance=clinical_significance,
                    significance_category=significance_category(clinical_significance),
                    review_status=row_value(row, "ReviewStatus"),
                    origin_simple=row_value(row, "OriginSimple"),
                    phenotype_list=phenotype_list,
                    raw_genotype=genotype.formatted,
                    match_status=match_status,
                    inferred_variant_alleles="/".join(sorted(variant_alleles)) if variant_alleles else "",
                    allele_inference_note=inference_note,
                    variant_name=row_value(row, "Name"),
                    variant_type=row_value(row, "Type"),
                    clinvar_assembly=assembly,
                    clinvar_chromosome=row_value(row, "Chromosome"),
                    clinvar_start=row_value(row, "Start"),
                    clinvar_reference_vcf=row_value(row, "ReferenceAlleleVCF"),
                    clinvar_alternate_vcf=row_value(row, "AlternateAlleleVCF"),
                    clinvar_url=f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{variation_id}/"
                    if variation_id
                    else "",
                )
            )

    matches.sort(
        key=lambda item: (
            item.match_status != "ClinVar variant allele observed in raw file",
            item.rsid,
            item.gene,
            item.variation_id,
        )
    )
    return matches, counters, rows_read


def write_csv(matches: list[Match], path: Path) -> None:
    fields = [field for field in Match.__dataclass_fields__]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for match in matches:
            writer.writerow({field: getattr(match, field) for field in fields})


def compact_text(value: str, limit: int = 120) -> str:
    value = value.replace("|", "/").replace("\n", " ").strip()
    if len(value) <= limit:
        return value
    return value[: limit - 3].rstrip() + "..."


def markdown_table(matches: list[Match], max_rows: int) -> list[str]:
    rows = [
        "| rsID | Gene | Category | ClinVar significance | Raw genotype | Match status | Phenotype | ClinVar |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for match in matches[:max_rows]:
        rows.append(
            f"| {match.rsid} | {match.gene or '-'} | {match.significance_category} | "
            f"{compact_text(match.clinical_significance, 80)} | "
            f"{match.raw_genotype} | {match.match_status} | {compact_text(match.phenotype_list)} | "
            f"[{match.variation_id}]({match.clinvar_url}) |"
        )
    if len(matches) > max_rows:
        rows.append(f"| ... | ... | ... | ... | ... | ... | {len(matches) - max_rows} more rows in CSV | ... |")
    return rows


def write_report(
    matches: list[Match],
    counters: Counter[str],
    ancestry_record_count: int,
    unique_rsid_count: int,
    clinvar_path: Path,
    csv_path: Path,
    report_path: Path,
    max_rows: int,
) -> None:
    observed = [m for m in matches if m.match_status == "ClinVar variant allele observed in raw file"]
    not_observed = [m for m in matches if m.match_status == "ClinVar variant allele not observed in raw file"]
    ambiguous = [m for m in matches if m.match_status not in {
        "ClinVar variant allele observed in raw file",
        "ClinVar variant allele not observed in raw file",
    }]
    observed_pathogenic = [m for m in observed if m.significance_category == "pathogenic/likely pathogenic"]
    observed_risk_factor = [m for m in observed if m.significance_category == "risk factor/risk allele"]
    observed_by_category = Counter(m.significance_category for m in observed)

    lines = [
        "# ClinVar Raw-Data Disease-Risk Scan",
        "",
        "This is an exploratory match between `AncestryDNA.txt` and ClinVar `variant_summary.txt.gz`. "
        "It is not a diagnosis and should not be used for medical decisions without clinical confirmation.",
        "",
        "## Inputs",
        "",
        f"- Ancestry raw records parsed: {ancestry_record_count:,}",
        f"- Unique raw rsIDs parsed: {unique_rsid_count:,}",
        f"- ClinVar file: `{clinvar_path}`",
        f"- Detailed CSV: `{csv_path}`",
        "",
        "## Summary",
        "",
        f"- ClinVar rows parsed: {counters['clinvar_rows']:,}",
        f"- Risk-significance ClinVar records with rsIDs present in the raw file: {len(matches):,}",
        f"- Single-base ClinVar variant allele observed in raw file: {len(observed):,}",
        f"- ClinVar variant allele not observed in raw file: {len(not_observed):,}",
        f"- Raw/ClinVar allele could not be compared, usually due to indels or no-call: {len(ambiguous):,}",
        f"- Observed pathogenic/likely pathogenic SNV records: {observed_by_category['pathogenic/likely pathogenic']:,}",
        f"- Observed risk-factor/risk-allele SNV records: {observed_by_category['risk factor/risk allele']:,}",
        "",
    ]

    if observed_pathogenic:
        lines.extend(
            [
                "## Pathogenic-Like SNV Alleles Observed",
                "",
                "These are the highest-priority raw-data leads because ClinVar labels them Pathogenic or Likely pathogenic. "
                "They are still not confirmed medical findings; direct-to-consumer raw data can produce false positives, especially for rare pathogenic variants.",
                "",
                *markdown_table(observed_pathogenic, max_rows),
                "",
            ]
        )
    else:
        lines.extend(
            [
                "## Pathogenic-Like SNV Alleles Observed",
                "",
                "No Pathogenic/Likely pathogenic single-base ClinVar variant alleles were observed using this rsID/allele matching method.",
                "",
            ]
        )

    if observed_risk_factor:
        lines.extend(
            [
                "## Risk-Factor / Risk-Allele SNVs Observed",
                "",
                "These are generally weaker or context-dependent associations, not diagnostic Mendelian findings.",
                "",
                *markdown_table(observed_risk_factor, max_rows),
                "",
            ]
        )
    else:
        lines.extend(
            [
                "## Risk-Factor / Risk-Allele SNVs Observed",
                "",
                "No ClinVar risk-factor or risk-allele single-base variants were observed using this matching method.",
                "",
            ]
        )

    lines.extend(
        [
            "## ClinVar Risk Records Present But Not Observed",
            "",
            "These ClinVar records had rsIDs present in the raw file, but the raw genotype did not contain the inferred ClinVar variant allele.",
            "",
            *markdown_table(not_observed, max_rows),
            "",
        ]
    )

    if ambiguous:
        lines.extend(
            [
                "## Ambiguous Matches",
                "",
                "These records matched by rsID, but the raw allele and ClinVar allele could not be compared cleanly.",
                "",
                *markdown_table(ambiguous, max_rows),
                "",
            ]
        )

    lines.extend(
        [
            "## Filters Used",
            "",
            "- ClinVar assembly: `GRCh37`, because the AncestryDNA file says it uses build 37.1 coordinates.",
            "- Raw-file chromosome and position must agree with the ClinVar GRCh37 row.",
            "- Pure somatic ClinVar records were excluded because an Ancestry raw file reflects inherited DNA.",
            "- Clinical significance terms included: `Pathogenic`, `Likely pathogenic`, `Established risk allele`, `Likely risk allele`, and `Risk factor`.",
            "- Exact non-actionable labels such as `Benign`, `Likely benign`, `Uncertain significance`, and `Not provided` were excluded.",
            "- Broad `I`/`D` raw-array indel calls were not counted as observed ClinVar pathogenic alleles.",
            "",
            "## Limitations",
            "",
            "- Direct-to-consumer raw genotype files are not clinical-grade sequencing.",
            "- This script only checks variants with rsIDs present in the Ancestry file; many clinically important variants are absent from SNP arrays.",
            "- Indel matching uses Ancestry's `I`/`D` symbols when possible, but array indel encodings are not reliable enough for medical conclusions.",
            "- ClinVar entries can be updated, disputed, or condition-specific. Review status matters.",
            "- A negative result here does not mean low disease risk.",
            "",
            "## Sources",
            "",
            f"- [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), data URL: `{CLINVAR_URL}`",
            "- [dbSNP](https://www.ncbi.nlm.nih.gov/snp/) for rsID and allele mapping context",
            "- [MedlinePlus Genetics: direct-to-consumer genetic test results](https://medlineplus.gov/genetics/understanding/dtcgenetictesting/dtcresults/)",
            "",
        ]
    )
    report_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Match AncestryDNA raw data against ClinVar risk-significance rsIDs.")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="AncestryDNA raw text file")
    parser.add_argument("--clinvar", type=Path, default=DEFAULT_CLINVAR, help="ClinVar variant_summary.txt.gz")
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT, help="Markdown report output")
    parser.add_argument("--csv", type=Path, default=DEFAULT_CSV, help="Detailed CSV output")
    parser.add_argument("--max-report-rows", type=int, default=100, help="Maximum rows per report table")
    args = parser.parse_args()

    if not args.input.exists():
        raise SystemExit(f"Missing input file: {args.input}")
    if not args.clinvar.exists():
        raise SystemExit(
            f"Missing ClinVar file: {args.clinvar}\n"
            f"Download it with:\n  curl -L -o {args.clinvar} {CLINVAR_URL}"
        )

    genotypes, ancestry_record_count = load_ancestry(args.input)
    matches, counters, _ = parse_clinvar(args.clinvar, genotypes)
    write_csv(matches, args.csv)
    write_report(
        matches=matches,
        counters=counters,
        ancestry_record_count=ancestry_record_count,
        unique_rsid_count=len(genotypes),
        clinvar_path=args.clinvar,
        csv_path=args.csv,
        report_path=args.report,
        max_rows=args.max_report_rows,
    )
    observed_count = counters["ClinVar variant allele observed in raw file"]
    print(f"Wrote {args.report}")
    print(f"Wrote {args.csv}")
    print(f"Risk-significance ClinVar records matched by rsID: {len(matches):,}")
    print(f"ClinVar variant alleles observed in raw file: {observed_count:,}")


if __name__ == "__main__":
    main()
