# ClinVar Raw DNA Scanner

Small Python tools for exploratory lookup of raw genotype files against either a hand-curated variant list or NCBI ClinVar.

This is not a medical or diagnostic test. Raw genotype files can contain false positives, and important variants may be absent from the file. Confirm any medically important finding through a clinical laboratory and a qualified clinician or genetic counselor.

## Requirements

- Python 3.10 or newer
- No third-party Python packages
- A tab-delimited raw genotype file with columns:

```text
rsid	chromosome	position	allele1	allele2
```

## Manual Variant Scan

Use this when you want to check a small list of variants by hand.

Run the built-in starter marker list:

```bash
python3 manual_variant_scan.py --input /path/to/raw_genotypes.txt
```

Create an editable marker CSV:

```bash
python3 manual_variant_scan.py --write-marker-template my_markers.csv
```

Marker CSV columns:

```text
rsid,gene,variant,context,risk_alleles,source,url,note
```

Run with your marker CSV:

```bash
python3 manual_variant_scan.py \
  --input /path/to/raw_genotypes.txt \
  --markers my_markers.csv \
  --output manual_variant_report.md
```

## ClinVar Scan

Download ClinVar's public variant summary:

```bash
curl -L -o clinvar_variant_summary.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
```

Run the ClinVar scan:

```bash
python3 scan_clinvar_risk.py \
  --input /path/to/raw_genotypes.txt \
  --clinvar clinvar_variant_summary.txt.gz
```

Create a readable HTML view:

```bash
python3 make_clinvar_html.py
```

Open `clinvar_risk_report.html` in a browser.

## Interpretation

- `pathogenic/likely pathogenic`: highest-priority raw-data leads; confirm clinically.
- `risk factor/risk allele`: usually weaker or context-dependent associations.
- `other risk-oriented significance`: fallback category for ClinVar risk labels.

The ClinVar scanner uses GRCh37 rows, requires position agreement, excludes pure somatic records, and does not count broad raw-array `I`/`D` indels as positive allele matches.

## Privacy

Keep genotype files and generated reports private. The `.gitignore` excludes common raw-data, ClinVar download, and output filenames.

## References

- NCBI ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/
- NCI Genetic Testing for Inherited Cancer Risk: https://www.cancer.gov/about-cancer/causes-prevention/genetics/genetic-testing-fact-sheet
- MedlinePlus Genetic Testing: https://medlineplus.gov/genetics/understanding/testing/
