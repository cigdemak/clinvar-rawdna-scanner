# ClinVar Raw DNA Scanner

Exploratory scripts for matching a raw genotype file against NCBI ClinVar `variant_summary.txt.gz`.

This project is intended for personal exploration and triage only. It is not a medical, diagnostic, or clinical genetic test. Raw genotype files can contain false positives and usually miss many clinically important variants.

## Included Scripts

- `manual_variant_scan.py` scans a small hand-curated marker list. Users can edit the built-in starter marker list or pass their own CSV.
- `scan_clinvar_risk.py` parses an AncestryDNA-style raw genotype file and ClinVar `variant_summary.txt.gz`, then writes:
  - `clinvar_risk_report.md`
  - `clinvar_risk_matches.csv`
- `make_clinvar_html.py` converts the generated CSV/Markdown outputs into:
  - `clinvar_risk_report.html`

No raw DNA data, ClinVar download, reports, CSV files, or HTML outputs should be committed to git.

## Requirements

- Python 3.10 or newer
- No third-party Python packages
- `curl` or another tool for downloading ClinVar

## Input Format

The scanner expects an AncestryDNA-style tab-delimited file with this header:

```text
rsid	chromosome	position	allele1	allele2
```

The file should use GRCh37/build 37 coordinates. AncestryDNA raw exports commonly do.

## Download ClinVar

Download ClinVar's public tab-delimited variant summary:

```bash
curl -L -o clinvar_variant_summary.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
```

The file is large. It is intentionally ignored by git.

## Run The Scan

Place your raw genotype file in the working directory, or pass its path with `--input`.

Default filenames:

```bash
python3 scan_clinvar_risk.py
```

Explicit filenames:

```bash
python3 scan_clinvar_risk.py \
  --input /path/to/AncestryDNA.txt \
  --clinvar clinvar_variant_summary.txt.gz \
  --report clinvar_risk_report.md \
  --csv clinvar_risk_matches.csv
```

Generate the readable HTML page:

```bash
python3 make_clinvar_html.py
```

Then open `clinvar_risk_report.html` in a browser.

## Run A Manual Marker Scan

Use this for a smaller preliminary analysis where variants are added by hand.

Run the built-in starter marker list:

```bash
python3 manual_variant_scan.py --input /path/to/AncestryDNA.txt
```

Write a CSV template that you can edit:

```bash
python3 manual_variant_scan.py --write-marker-template my_markers.csv
```

The marker CSV columns are:

```text
rsid,gene,variant,context,risk_alleles,source,url,note
```

For multiple risk alleles, separate them with `/`, `,`, `;`, or spaces:

```text
rs123456,GENE,p.Example,Example disease,A/G,ClinVar or paper URL,https://example.org,confirm clinically
```

Run with your edited marker CSV:

```bash
python3 manual_variant_scan.py \
  --input /path/to/AncestryDNA.txt \
  --markers my_markers.csv \
  --output manual_variant_report.md
```

## What The Scanner Filters For

The scanner:

- Uses ClinVar rows on `GRCh37`
- Requires rsID presence in the raw genotype file
- Requires chromosome and position agreement
- Excludes pure somatic ClinVar records
- Includes risk-oriented ClinVar significance terms such as:
  - `Pathogenic`
  - `Likely pathogenic`
  - `Pathogenic/Likely pathogenic`
  - `Established risk allele`
  - `Likely risk allele`
  - `Risk factor`
- Excludes broad raw-array `I`/`D` indel calls as positive allele matches

## How To Interpret Categories

`pathogenic/likely pathogenic`

Highest-priority raw-data leads. These require clinical confirmation before any medical interpretation or action.

`risk factor/risk allele`

Usually weaker, context-dependent associations. These are not diagnostic findings.

`other risk-oriented significance`

Fallback category for risk-oriented ClinVar labels that do not fit the first two categories.

## Privacy

Do not commit:

- Raw genotype files
- ClinVar download files
- CSV outputs
- Markdown reports
- HTML reports

The `.gitignore` blocks common names for those files, but still check `git status` before pushing.

## Medical Disclaimer

Do not make medical decisions from these scripts or from raw DNA data. If a potentially important variant appears, confirm it through a clinical genetic test ordered by a qualified clinician or genetic counselor.

Useful references:

- NCBI ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/
- NCI Genetic Testing for Inherited Cancer Risk: https://www.cancer.gov/about-cancer/causes-prevention/genetics/genetic-testing-fact-sheet
- MedlinePlus Genetic Testing: https://medlineplus.gov/genetics/understanding/testing/
