#!/usr/bin/env python3
"""Create a readable static HTML view of the ClinVar raw-data scan."""

from __future__ import annotations

import csv
import html
import re
from collections import Counter
from datetime import datetime
from pathlib import Path


CSV_PATH = Path("clinvar_risk_matches.csv")
MD_PATH = Path("clinvar_risk_report.md")
HTML_PATH = Path("clinvar_risk_report.html")

OBSERVED = "ClinVar variant allele observed in raw file"
PATHOGENIC = "pathogenic/likely pathogenic"
RISK_FACTOR = "risk factor/risk allele"
CANCER_TERMS = re.compile(
    r"cancer|carcinoma|neoplasm|tumou?r|melanoma|leukemia|lymphoma|sarcoma|"
    r"breast|ovarian|colorectal|colon|prostate|pancreatic|paraganglioma|"
    r"pheochromocytoma|neurofibromatosis",
    re.IGNORECASE,
)


def escape(value: str | None) -> str:
    return html.escape(value or "", quote=True)


def compact(value: str, limit: int = 160) -> str:
    value = (value or "").replace("|", "; ").strip()
    if len(value) <= limit:
        return value
    return value[: limit - 3].rstrip() + "..."


def load_rows() -> list[dict[str, str]]:
    with CSV_PATH.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def parse_summary() -> dict[str, str]:
    summary: dict[str, str] = {}
    if not MD_PATH.exists():
        return summary
    in_summary = False
    for line in MD_PATH.read_text(encoding="utf-8").splitlines():
        if line == "## Summary":
            in_summary = True
            continue
        if in_summary and line.startswith("## "):
            break
        if in_summary and line.startswith("- "):
            label, _, value = line[2:].partition(":")
            summary[label.strip()] = value.strip()
    return summary


def badge_class(row: dict[str, str]) -> str:
    if row["significance_category"] == PATHOGENIC:
        return "badge high"
    if row["significance_category"] == RISK_FACTOR:
        return "badge moderate"
    return "badge neutral"


def row_search_text(row: dict[str, str]) -> str:
    fields = [
        "rsid",
        "gene",
        "clinical_significance",
        "review_status",
        "origin_simple",
        "phenotype_list",
        "raw_genotype",
        "variant_name",
    ]
    return " ".join(row.get(field, "") for field in fields).lower()


def table_rows(rows: list[dict[str, str]]) -> str:
    parts = []
    for row in rows:
        category = row["significance_category"]
        data_cancer = "yes" if CANCER_TERMS.search(row.get("phenotype_list", "")) else "no"
        parts.append(
            "<tr "
            f"data-category=\"{escape(category)}\" "
            f"data-cancer=\"{data_cancer}\" "
            f"data-search=\"{escape(row_search_text(row))}\">"
            f"<td><a href=\"{escape(row['clinvar_url'])}\">{escape(row['rsid'])}</a></td>"
            f"<td>{escape(row['gene'] or '-')}</td>"
            f"<td><span class=\"{badge_class(row)}\">{escape(category)}</span></td>"
            f"<td>{escape(row['clinical_significance'])}</td>"
            f"<td><code>{escape(row['raw_genotype'])}</code></td>"
            f"<td>{escape(row['review_status'])}</td>"
            f"<td>{escape(compact(row['phenotype_list'], 220))}</td>"
            f"<td class=\"mono\">{escape(row['inferred_variant_alleles'])}</td>"
            "</tr>"
        )
    return "\n".join(parts)


def high_priority_list(rows: list[dict[str, str]]) -> str:
    items = []
    for row in rows:
        items.append(
            "<li>"
            f"<a href=\"{escape(row['clinvar_url'])}\">{escape(row['rsid'])}</a> "
            f"<strong>{escape(row['gene'] or '-')}</strong> "
            f"<span>{escape(row['clinical_significance'])}</span>"
            f"<small>{escape(compact(row['phenotype_list'], 180))}</small>"
            "</li>"
        )
    return "\n".join(items)


def card(label: str, value: str, note: str = "") -> str:
    note_html = f"<span>{escape(note)}</span>" if note else ""
    return f"<div class=\"metric\"><strong>{escape(value)}</strong><p>{escape(label)}</p>{note_html}</div>"


def build_html() -> str:
    rows = load_rows()
    summary = parse_summary()
    observed = [row for row in rows if row["match_status"] == OBSERVED]
    observed_pathogenic = [row for row in observed if row["significance_category"] == PATHOGENIC]
    observed_risk = [row for row in observed if row["significance_category"] == RISK_FACTOR]
    cancer_observed = [row for row in observed if CANCER_TERMS.search(row.get("phenotype_list", ""))]
    category_counts = Counter(row["significance_category"] for row in observed)
    generated_at = datetime.now().strftime("%Y-%m-%d %H:%M")

    metrics = "\n".join(
        [
            card("ClinVar rows parsed", summary.get("ClinVar rows parsed", "8,982,609")),
            card("Risk records matched by rsID", summary.get("Risk-significance ClinVar records with rsIDs present in the raw file", f"{len(rows):,}")),
            card("Observed single-base matches", f"{len(observed):,}", "raw allele matched ClinVar alternate allele"),
            card("Pathogenic-like observed", f"{len(observed_pathogenic):,}", "confirmation candidates"),
            card("Risk-factor observed", f"{len(observed_risk):,}", "usually weaker associations"),
            card("Cancer-related observed", f"{len(cancer_observed):,}", "keyword-filtered phenotype text"),
        ]
    )

    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>ClinVar Raw-Data Disease-Risk Scan</title>
  <style>
    :root {{
      --bg: #f6f7f9;
      --text: #17202a;
      --muted: #5f6b7a;
      --line: #d9dee7;
      --panel: #ffffff;
      --ink: #0f172a;
      --blue: #1f5f99;
      --red: #a33131;
      --amber: #8a5c00;
      --green: #2f6b4f;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      background: var(--bg);
      color: var(--text);
      font: 14px/1.5 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
    }}
    header {{
      background: #ffffff;
      border-bottom: 1px solid var(--line);
    }}
    .wrap {{
      width: min(1180px, calc(100% - 32px));
      margin: 0 auto;
    }}
    header .wrap {{
      padding: 28px 0 22px;
    }}
    h1 {{
      margin: 0 0 8px;
      font-size: clamp(26px, 4vw, 42px);
      line-height: 1.05;
      letter-spacing: 0;
    }}
    h2 {{
      margin: 32px 0 12px;
      font-size: 20px;
      letter-spacing: 0;
    }}
    p {{
      margin: 0 0 12px;
      color: var(--muted);
      max-width: 920px;
    }}
    a {{
      color: var(--blue);
      text-decoration: none;
    }}
    a:hover {{
      text-decoration: underline;
    }}
    main {{
      padding: 24px 0 48px;
    }}
    .notice {{
      background: #fff7e6;
      border: 1px solid #e4c26c;
      color: #4f3800;
      padding: 12px 14px;
      border-radius: 8px;
      margin: 0 0 18px;
    }}
    .metrics {{
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 12px;
      margin: 18px 0 26px;
    }}
    .metric {{
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: 8px;
      padding: 14px;
      min-height: 108px;
    }}
    .metric strong {{
      display: block;
      font-size: 26px;
      line-height: 1.1;
      color: var(--ink);
    }}
    .metric p {{
      margin: 8px 0 2px;
      color: var(--text);
      font-weight: 650;
    }}
    .metric span {{
      display: block;
      color: var(--muted);
      font-size: 12px;
    }}
    .toolbar {{
      display: flex;
      flex-wrap: wrap;
      gap: 10px;
      align-items: center;
      margin: 12px 0;
    }}
    .toolbar input,
    .toolbar select {{
      height: 38px;
      border: 1px solid var(--line);
      border-radius: 6px;
      background: #fff;
      color: var(--text);
      padding: 0 10px;
      font: inherit;
    }}
    .toolbar input {{
      flex: 1 1 280px;
      min-width: 0;
    }}
    .toolbar select {{
      flex: 0 1 230px;
    }}
    .table-wrap {{
      overflow-x: auto;
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: 8px;
    }}
    table {{
      width: 100%;
      border-collapse: collapse;
      min-width: 1060px;
    }}
    th, td {{
      text-align: left;
      vertical-align: top;
      padding: 10px 11px;
      border-bottom: 1px solid var(--line);
    }}
    th {{
      position: sticky;
      top: 0;
      background: #edf1f5;
      color: #263241;
      font-size: 12px;
      text-transform: uppercase;
      letter-spacing: 0.02em;
      z-index: 1;
    }}
    tr:last-child td {{
      border-bottom: 0;
    }}
    code, .mono {{
      font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
      font-size: 12px;
    }}
    .badge {{
      display: inline-block;
      border-radius: 999px;
      padding: 3px 8px;
      font-size: 12px;
      font-weight: 700;
      white-space: nowrap;
    }}
    .badge.high {{
      background: #fde8e8;
      color: var(--red);
      border: 1px solid #f0b4b4;
    }}
    .badge.moderate {{
      background: #fff0cc;
      color: var(--amber);
      border: 1px solid #e8c56a;
    }}
    .badge.neutral {{
      background: #e7f1ec;
      color: var(--green);
      border: 1px solid #b8d5c7;
    }}
    .priority {{
      display: grid;
      grid-template-columns: repeat(2, minmax(0, 1fr));
      gap: 10px;
      padding: 0;
      margin: 12px 0 0;
      list-style: none;
    }}
    .priority li {{
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: 8px;
      padding: 12px;
      min-width: 0;
    }}
    .priority strong,
    .priority span,
    .priority small {{
      display: block;
      margin-top: 3px;
    }}
    .priority small {{
      color: var(--muted);
    }}
    .links {{
      display: flex;
      flex-wrap: wrap;
      gap: 10px;
      margin-top: 12px;
    }}
    .button {{
      display: inline-flex;
      align-items: center;
      height: 36px;
      padding: 0 12px;
      border: 1px solid var(--line);
      border-radius: 6px;
      background: #fff;
      color: var(--text);
      font-weight: 650;
    }}
    .foot {{
      margin-top: 28px;
      padding-top: 18px;
      border-top: 1px solid var(--line);
      color: var(--muted);
      font-size: 13px;
    }}
    @media (max-width: 820px) {{
      .metrics, .priority {{
        grid-template-columns: 1fr;
      }}
      h1 {{
        font-size: 28px;
      }}
    }}
  </style>
</head>
<body>
  <header>
    <div class="wrap">
      <h1>ClinVar Raw-Data Disease-Risk Scan</h1>
      <p>Readable HTML view generated from <code>clinvar_risk_matches.csv</code>. Generated {escape(generated_at)}.</p>
      <div class="links">
        <a class="button" href="clinvar_risk_matches.csv">Open CSV</a>
        <a class="button" href="clinvar_risk_report.md">Open Markdown Report</a>
        <a class="button" href="scan_clinvar_risk.py">Open Scanner Script</a>
      </div>
    </div>
  </header>
  <main>
    <div class="wrap">
      <div class="notice">
        This is not a diagnosis. Treat pathogenic-like raw-data matches as clinical-confirmation candidates only. Direct-to-consumer raw DNA files can contain false positives and do not cover all medically relevant variants.
      </div>

      <section class="metrics" aria-label="Summary metrics">
        {metrics}
      </section>

      <section>
        <h2>Highest-Priority Raw Matches</h2>
        <p>These {len(observed_pathogenic)} entries matched a single-base ClinVar allele labeled Pathogenic or Likely pathogenic. They are listed separately from weaker risk-factor associations.</p>
        <ul class="priority">
          {high_priority_list(observed_pathogenic)}
        </ul>
      </section>

      <section>
        <h2>Observed Variant Alleles</h2>
        <p>Showing all {len(observed)} observed single-base matches. Use search for a gene, rsID, phenotype, review status, or raw genotype. Category counts: pathogenic-like {category_counts[PATHOGENIC]}, risk-factor/risk-allele {category_counts[RISK_FACTOR]}.</p>
        <div class="toolbar">
          <input id="search" type="search" placeholder="Search observed matches">
          <select id="category">
            <option value="all">All categories</option>
            <option value="{PATHOGENIC}">Pathogenic / likely pathogenic</option>
            <option value="{RISK_FACTOR}">Risk factor / risk allele</option>
          </select>
          <select id="cancer">
            <option value="all">All phenotypes</option>
            <option value="yes">Cancer-related text only</option>
            <option value="no">Non-cancer text only</option>
          </select>
        </div>
        <p id="count" aria-live="polite"></p>
        <div class="table-wrap">
          <table>
            <thead>
              <tr>
                <th>rsID</th>
                <th>Gene</th>
                <th>Category</th>
                <th>ClinVar significance</th>
                <th>Raw genotype</th>
                <th>Review status</th>
                <th>Phenotype</th>
                <th>Allele</th>
              </tr>
            </thead>
            <tbody id="rows">
              {table_rows(observed)}
            </tbody>
          </table>
        </div>
      </section>

      <section class="foot">
        <h2>How To Read This</h2>
        <p>The HTML focuses on observed single-base matches because those are the rows a human can triage first. The full CSV includes all {len(rows):,} ClinVar risk-significance rows that matched an rsID in the Ancestry file, including not-observed and ambiguous rows.</p>
        <p>Filters used by the scanner: GRCh37 ClinVar rows, position agreement with the raw file, no pure somatic records, and no broad raw-array I/D indel positives.</p>
      </section>
    </div>
  </main>
  <script>
    const search = document.getElementById('search');
    const category = document.getElementById('category');
    const cancer = document.getElementById('cancer');
    const count = document.getElementById('count');
    const rows = Array.from(document.querySelectorAll('#rows tr'));

    function applyFilters() {{
      const query = search.value.trim().toLowerCase();
      const wantedCategory = category.value;
      const wantedCancer = cancer.value;
      let visible = 0;

      for (const row of rows) {{
        const categoryOk = wantedCategory === 'all' || row.dataset.category === wantedCategory;
        const cancerOk = wantedCancer === 'all' || row.dataset.cancer === wantedCancer;
        const searchOk = !query || row.dataset.search.includes(query);
        const show = categoryOk && cancerOk && searchOk;
        row.style.display = show ? '' : 'none';
        if (show) visible += 1;
      }}
      count.textContent = `${{visible}} of ${{rows.length}} observed matches shown`;
    }}

    search.addEventListener('input', applyFilters);
    category.addEventListener('change', applyFilters);
    cancer.addEventListener('change', applyFilters);
    applyFilters();
  </script>
</body>
</html>
"""


def main() -> None:
    if not CSV_PATH.exists():
        raise SystemExit(f"Missing {CSV_PATH}; run scan_clinvar_risk.py first")
    HTML_PATH.write_text(build_html(), encoding="utf-8")
    print(f"Wrote {HTML_PATH}")


if __name__ == "__main__":
    main()
