#!/usr/bin/env python3
"""
Scan a raw genotype file against a small hand-curated variant list.

This is useful for a first-pass or teaching workflow where the user wants to
add variants manually by rsID and allele. It is not a medical or diagnostic
test, and raw genotype data should be clinically confirmed before any medical
action.
"""

from __future__ import annotations

import argparse
import csv
import re
from dataclasses import dataclass
from pathlib import Path


DEFAULT_INPUT = Path("AncestryDNA.txt")
DEFAULT_OUTPUT = Path("manual_variant_report.md")
TEMPLATE_FIELDS = ["rsid", "gene", "variant", "context", "risk_alleles", "source", "url", "note"]


@dataclass(frozen=True)
class Marker:
    rsid: str
    gene: str
    variant: str
    context: str
    risk_alleles: frozenset[str]
    source: str
    url: str = ""
    note: str = ""


@dataclass(frozen=True)
class Genotype:
    chrom: str
    position: str
    allele1: str
    allele2: str

    @property
    def formatted(self) -> str:
        return f"chr{self.chrom}:{self.position} {self.allele1}/{self.allele2}"


# Starter examples only. Edit this tuple or pass --markers with a CSV file.
DEFAULT_MARKERS: tuple[Marker, ...] = (
    Marker(
        rsid="rs386833395",
        gene="BRCA1",
        variant="c.68_69delAG / 185delAG",
        context="Hereditary breast, ovarian, pancreatic, and related cancers",
        risk_alleles=frozenset({"D", "-"}),
        source="ClinVar Variation ID 17662",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/17662/",
        note="Deletion calls from raw arrays require clinical confirmation.",
    ),
    Marker(
        rsid="rs80357906",
        gene="BRCA1",
        variant="c.5266dupC / 5382insC",
        context="Hereditary breast, ovarian, pancreatic, and related cancers",
        risk_alleles=frozenset({"I", "+"}),
        source="ClinVar Variation ID 17677",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/17677/",
        note="Insertion/duplication calls from raw arrays require clinical confirmation.",
    ),
    Marker(
        rsid="rs80359550",
        gene="BRCA2",
        variant="c.5946delT / 6174delT",
        context="Hereditary breast, ovarian, pancreatic, prostate, and related cancers",
        risk_alleles=frozenset({"D", "-"}),
        source="ClinVar Variation ID 9325",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/9325/",
        note="Deletion calls from raw arrays require clinical confirmation.",
    ),
    Marker(
        rsid="rs555607708",
        gene="CHEK2",
        variant="c.1100delC",
        context="Moderate-risk hereditary breast cancer marker",
        risk_alleles=frozenset({"D", "-"}),
        source="ClinVar Variation ID 128042",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/128042/",
        note="Deletion calls from raw arrays require clinical confirmation.",
    ),
    Marker(
        rsid="rs17879961",
        gene="CHEK2",
        variant="p.Ile157Thr / I157T",
        context="Low-to-moderate cancer susceptibility marker reported in several populations",
        risk_alleles=frozenset({"G"}),
        source="ClinVar Variation ID 5591",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/5591/",
        note="Interpretation is ancestry- and context-dependent.",
    ),
    Marker(
        rsid="rs34612342",
        gene="MUTYH",
        variant="p.Tyr179Cys / Y179C",
        context="MUTYH-associated polyposis and colorectal cancer risk when biallelic",
        risk_alleles=frozenset({"C"}),
        source="ClinVar Variation ID 5293",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/5293/",
        note="Monoallelic risk is smaller and context-dependent.",
    ),
    Marker(
        rsid="rs36053993",
        gene="MUTYH",
        variant="p.Gly396Asp / G396D",
        context="MUTYH-associated polyposis and colorectal cancer risk when biallelic",
        risk_alleles=frozenset({"T"}),
        source="ClinVar Variation ID 5294",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/5294/",
        note="Monoallelic risk is smaller and context-dependent.",
    ),
    Marker(
        rsid="rs1801155",
        gene="APC",
        variant="p.Ile1307Lys / I1307K",
        context="Moderately increased colorectal cancer risk, especially with Ashkenazi Jewish ancestry",
        risk_alleles=frozenset({"A"}),
        source="ClinVar Variation ID 822",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/822/",
        note="Risk is population- and family-history-dependent.",
    ),
    Marker(
        rsid="rs138213197",
        gene="HOXB13",
        variant="p.Gly84Glu / G84E",
        context="Increased hereditary prostate cancer susceptibility",
        risk_alleles=frozenset({"T"}),
        source="ClinVar Variation ID 128031",
        url="https://www.ncbi.nlm.nih.gov/clinvar/variation/128031/",
        note="Strongest evidence is in men of European ancestry.",
    ),
)


def clean(value: str | None) -> str:
    return (value or "").strip()


def normalize_allele(value: str) -> str:
    return clean(value).upper()


def parse_alleles(value: str) -> frozenset[str]:
    alleles = {normalize_allele(part) for part in re.split(r"[,;/\s]+", value) if part.strip()}
    return frozenset(alleles)


def load_genotypes(path: Path) -> tuple[dict[str, Genotype], int]:
    genotypes: dict[str, Genotype] = {}
    record_count = 0
    with path.open(newline="") as handle:
        reader = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t")
        header = next(reader)
        if header != ["rsid", "chromosome", "position", "allele1", "allele2"]:
            raise ValueError(f"Unexpected raw genotype header: {header!r}")
        for rsid, chrom, pos, allele1, allele2 in reader:
            record_count += 1
            genotypes[rsid] = Genotype(
                chrom=chrom,
                position=pos,
                allele1=normalize_allele(allele1),
                allele2=normalize_allele(allele2),
            )
    return genotypes, record_count


def load_markers(path: Path | None) -> list[Marker]:
    if path is None:
        return list(DEFAULT_MARKERS)

    markers: list[Marker] = []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = [field for field in TEMPLATE_FIELDS[:5] if field not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"Marker CSV is missing required column(s): {', '.join(missing)}")
        for row_number, row in enumerate(reader, start=2):
            rsid = clean(row.get("rsid"))
            risk_alleles = parse_alleles(row.get("risk_alleles", ""))
            if not rsid:
                raise ValueError(f"Marker CSV row {row_number} has a blank rsid")
            if not risk_alleles:
                raise ValueError(f"Marker CSV row {row_number} has no risk_alleles")
            markers.append(
                Marker(
                    rsid=rsid,
                    gene=clean(row.get("gene")),
                    variant=clean(row.get("variant")),
                    context=clean(row.get("context")),
                    risk_alleles=risk_alleles,
                    source=clean(row.get("source")),
                    url=clean(row.get("url")),
                    note=clean(row.get("note")),
                )
            )
    return markers


def write_marker_template(path: Path) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=TEMPLATE_FIELDS)
        writer.writeheader()
        writer.writerow(
            {
                "rsid": "rs123456",
                "gene": "GENE",
                "variant": "variant name",
                "context": "condition or trait",
                "risk_alleles": "A",
                "source": "source name or citation",
                "url": "https://example.org",
                "note": "optional interpretation note",
            }
        )


def risk_status(marker: Marker, genotype: Genotype | None) -> tuple[str, int]:
    if genotype is None:
        return "not reported by raw file", 0
    observed = [genotype.allele1, genotype.allele2]
    if "0" in observed:
        return "raw genotype contains no-call", 0
    risk_count = sum(allele in marker.risk_alleles for allele in observed)
    if risk_count == 0:
        return "listed risk allele not detected", 0
    if risk_count == 1:
        return "one listed risk allele detected; confirm clinically", 1
    return "two listed risk alleles detected; confirm clinically", 2


def md_cell(value: str) -> str:
    return clean(value).replace("|", "/")


def marker_link(marker: Marker) -> str:
    label = marker.rsid
    if marker.url:
        return f"[{label}]({marker.url})"
    return label


def build_report(markers: list[Marker], genotypes: dict[str, Genotype], record_count: int) -> str:
    present = 0
    risk_hits = 0
    rows: list[str] = []

    for marker in markers:
        genotype = genotypes.get(marker.rsid)
        if genotype is not None:
            present += 1
        status, risk_count = risk_status(marker, genotype)
        if risk_count:
            risk_hits += 1
        raw = genotype.formatted if genotype else "not reported"
        rows.append(
            f"| {marker_link(marker)} | {md_cell(marker.gene or '-')} | "
            f"{md_cell(marker.variant or '-')} | {md_cell(marker.context or '-')} | "
            f"{'/'.join(sorted(marker.risk_alleles))} | {md_cell(raw)} | "
            f"{md_cell(status)} | {md_cell(marker.source)} | {md_cell(marker.note)} |"
        )

    lines = [
        "# Manual Variant Scan",
        "",
        "This is an exploratory raw-data lookup against a small hand-curated marker list. "
        "It is not a medical, diagnostic, or comprehensive genetic test.",
        "",
        "## Summary",
        "",
        f"- Raw genotype records parsed: {record_count:,}",
        f"- Unique rsIDs parsed: {len(genotypes):,}",
        f"- Manual markers checked: {len(markers):,}",
        f"- Manual markers present in raw file: {present:,}",
        f"- Manual markers with listed risk allele detected: {risk_hits:,}",
        "",
        "## Results",
        "",
        "| rsID | Gene | Variant | Context | Listed risk allele(s) | Raw genotype | Interpretation | Source | Note |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        *rows,
        "",
        "## Important Limitations",
        "",
        "- A negative result here does not mean low disease risk.",
        "- A positive raw-data match is not a confirmed clinical finding.",
        "- Direct-to-consumer raw genotype files can contain false positives and usually miss many clinically important variants.",
        "- `I`/`D` insertion/deletion encodings from raw arrays require special caution.",
        "- Confirm any medically important result with a clinical laboratory and qualified clinician or genetic counselor.",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Scan raw DNA data against a small hand-curated variant list.")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Raw genotype file")
    parser.add_argument("--markers", type=Path, help="Optional CSV marker list")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Markdown report output")
    parser.add_argument("--write-marker-template", type=Path, help="Write an editable marker CSV template and exit")
    args = parser.parse_args()

    if args.write_marker_template:
        write_marker_template(args.write_marker_template)
        print(f"Wrote {args.write_marker_template}")
        return

    if not args.input.exists():
        raise SystemExit(f"Missing input file: {args.input}")

    markers = load_markers(args.markers)
    genotypes, record_count = load_genotypes(args.input)
    args.output.write_text(build_report(markers, genotypes, record_count), encoding="utf-8")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
