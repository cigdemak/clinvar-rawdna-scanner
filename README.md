# ClinVar Raw DNA Scanner

Exploratory scripts for matching a direct-to-consumer raw genotype file against NCBI ClinVar `variant_summary.txt.gz`.

This project is intended for personal exploration and triage only. It is not a medical, diagnostic, or clinical genetic test. Raw direct-to-consumer genotype files can contain false positives and usually miss many clinically important variants.

## Included Scripts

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

Do not make medical decisions from these scripts or from direct-to-consumer raw DNA data. If a potentially important variant appears, confirm it through a clinical genetic test ordered by a qualified clinician or genetic counselor.

Useful references:

- NCBI ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/
- NCI Genetic Testing for Inherited Cancer Risk: https://www.cancer.gov/about-cancer/causes-prevention/genetics/genetic-testing-fact-sheet
- MedlinePlus Genetic Testing: https://medlineplus.gov/genetics/understanding/testing/
