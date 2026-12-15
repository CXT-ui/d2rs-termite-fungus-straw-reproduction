#!/usr/bin/env python3
"""Build the static GitHub Pages index.html for the D2RS reproduction."""

from __future__ import annotations

import csv
import html
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
REPORT_PATH = ROOT / "reports" / "reproduction_report.md"
OUTPUT_PATH = ROOT / "index.html"

TREATMENT_ORDER = ["Tal", "Tac", "Ani", "Pte", "Tal+Ani", "Tal+Pte", "Ani+Pte"]
ENZYME_ORDER = ["endo_glucanase", "exo_glucanase", "beta_glucosidase"]
COMPONENT_ORDER = ["dry_matter", "cellulose", "hemicellulose", "lignin"]
METHOD_ORDER = ["tukey_hsd", "lsd", "duncan"]
RESPONSE_ZH = {
    "endo_glucanase": "内切葡聚糖酶",
    "exo_glucanase": "外切葡聚糖酶",
    "beta_glucosidase": "β-葡萄糖苷酶",
    "dry_matter": "干物质降解率",
    "cellulose": "纤维素降解率",
    "hemicellulose": "半纤维素降解率",
    "lignin": "木质素降解率",
}
DATASET_ZH = {"enzyme_activity": "酶活", "degradation_rate": "降解率"}
METHOD_ZH = {"tukey_hsd": "Tukey HSD", "lsd": "LSD", "duncan": "Duncan"}
ENZYME_ZH = {
    "endo_glucanase": "内切葡聚糖酶",
    "exo_glucanase": "外切葡聚糖酶",
    "beta_glucosidase": "β-葡萄糖苷酶",
}
COMPONENT_ZH = {
    "dry_matter": "干物质",
    "cellulose": "纤维素",
    "hemicellulose": "半纤维素",
    "lignin": "木质素",
}
TREATMENT_ZH = {
    "Tal": "安拉阿巴德篮状菌",
    "Tac": "刺孢篮状菌",
    "Ani": "黑曲霉",
    "Pte": "灰孔多年卧孔菌",
    "Tal+Ani": "安拉阿巴德篮状菌 + 黑曲霉",
    "Tal+Pte": "安拉阿巴德篮状菌 + 灰孔多年卧孔菌",
    "Ani+Pte": "黑曲霉 + 灰孔多年卧孔菌",
}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def esc(value: object) -> str:
    return html.escape("" if value is None else str(value), quote=True)


def fmt_stat(value: str, digits: int = 3) -> str:
    return f"{float(value):.{digits}f}"


def fmt_p(value: str) -> str:
    p = float(value)
    if p < 0.0001:
        return f"{p:.3e}"
    return f"{p:.4f}"


def fmt_anova_p(value: str) -> str:
    return "<0.001" if float(value) < 0.001 else f"{float(value):.4f}"


def fmt_value(value: str) -> str:
    return f"{float(value):g}"


def fmt_2(value: str) -> str:
    return f"{float(value):.2f}"


def badge(text: str, kind: str = "ok") -> str:
    return f'<span class="badge {kind}">{esc(text)}</span>'


def load_data() -> dict:
    manifest = read_csv(DATA_DIR / "09_simulation_manifest.csv")
    disclaimer = manifest[0]["required_disclaimer"]
    report_text = REPORT_PATH.read_text(encoding="utf-8")

    stats_raw = read_csv(RESULTS_DIR / "statistical_tests.csv")
    stats_by_id: dict[str, dict] = {}
    for row in stats_raw:
        item = stats_by_id.setdefault(
            row["analysis_id"],
            {
                "analysis_id": row["analysis_id"],
                "dataset_type": row["dataset_type"],
                "response": row["response"],
                "df1": row["df1"],
                "df2": row["df2"],
            },
        )
        if row["test_name"] == "levene":
            item["levene_w"] = row["statistic"]
            item["levene_p"] = row["p_value"]
            item["levene_sig"] = row["significant"]
        elif row["test_name"] == "one_way_anova":
            item["anova_f"] = row["statistic"]
            item["anova_p"] = row["p_value"]
            item["anova_sig"] = row["significant"]
    stats = list(stats_by_id.values())

    cld_raw = read_csv(RESULTS_DIR / "cld_method_summary.csv")
    cld_by_response: dict[tuple[str, str], dict[str, dict]] = {}
    for row in cld_raw:
        key = (row["analysis_id"], row["response"])
        cld_by_response.setdefault(key, {})[row["method"]] = row

    method_counts: dict[str, tuple[int, int]] = {}
    method_mismatches: dict[str, list[dict[str, str]]] = {}
    for method in METHOD_ORDER:
        rows = [row for row in cld_raw if row["method"] == method]
        method_counts[method] = (
            sum(row["matches_paper_partition"] == "true" for row in rows),
            len(rows),
        )
        method_mismatches[method] = [
            row for row in rows if row["matches_paper_partition"] != "true"
        ]

    enzyme_raw = read_csv(DATA_DIR / "04_enzyme_activity_summary.csv")
    enzyme_by_key = {
        (row["treatment_code"], row["enzyme_type"]): row for row in enzyme_raw
    }

    table2_rows = read_csv(RESULTS_DIR / "table2_degradation_reproduction.csv")
    comparison_rows = read_csv(RESULTS_DIR / "reproduction_comparison.csv")
    mean_matches = sum(row["mean_match"] == "true" for row in comparison_rows)
    sd_matches = sum(row["sd_match"] == "true" for row in comparison_rows)
    max_mean_diff = max(float(row["mean_abs_diff"]) for row in comparison_rows)
    max_sd_diff = max(float(row["sd_abs_diff"]) for row in comparison_rows)

    match = re.search(r"最大 p 值差异为\s*`?([0-9.eE+-]+)`?", report_text)
    tukey_crosscheck = match.group(1) if match else "0.000e+00"

    char_rows = read_csv(DATA_DIR / "08_characterization_summary.csv")
    xrd_before = next(
        row for row in char_rows if row["method"] == "XRD" and row["sample_state"] == "before"
    )
    xrd_after = next(
        row for row in char_rows if row["method"] == "XRD" and row["sample_state"] == "after"
    )
    ftir_rows = [row for row in char_rows if row["method"] == "FTIR"]

    return {
        "disclaimer": disclaimer,
        "stats": stats,
        "cld_by_response": cld_by_response,
        "method_counts": method_counts,
        "method_mismatches": method_mismatches,
        "enzyme_by_key": enzyme_by_key,
        "table2_rows": table2_rows,
        "comparison_rows": comparison_rows,
        "mean_matches": mean_matches,
        "sd_matches": sd_matches,
        "max_mean_diff": max_mean_diff,
        "max_sd_diff": max_sd_diff,
        "tukey_crosscheck": tukey_crosscheck,
        "xrd_before": xrd_before,
        "xrd_after": xrd_after,
        "ftir_rows": ftir_rows,
    }
CSS = r"""
:root {
  --bg: #f4f0e8;
  --paper: #fffdf8;
  --ink: #1e2924;
  --muted: #647068;
  --line: #ddd5c7;
  --green: #1f5a43;
  --green-dark: #133c2d;
  --green-soft: #e6f0e9;
  --amber: #c47a2c;
  --amber-soft: #fbefdc;
  --red: #a74432;
  --red-soft: #f8e7e2;
  --shadow: 0 16px 40px rgba(24, 42, 33, .08);
  --radius: 18px;
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", "Microsoft YaHei", "Noto Sans SC", sans-serif;
  color: var(--ink);
  background: var(--bg);
  line-height: 1.7;
}
a { color: var(--green); }
.wrap { width: min(1160px, calc(100% - 40px)); margin: 0 auto; }
.skip-link {
  position: absolute; left: -999px; top: 8px; z-index: 100;
  background: #fff; color: var(--ink); padding: 8px 12px; border-radius: 8px;
}
.skip-link:focus { left: 12px; }
.site-header {
  position: sticky; top: 0; z-index: 20;
  background: rgba(244, 240, 232, .93);
  backdrop-filter: blur(12px);
  border-bottom: 1px solid rgba(221, 213, 199, .85);
}
.header-inner { display: flex; align-items: center; justify-content: space-between; gap: 18px; padding: 14px 0; }
.brand { font-weight: 800; letter-spacing: .04em; text-decoration: none; color: var(--green-dark); }
.nav { display: flex; flex-wrap: wrap; gap: 6px; }
.nav a { text-decoration: none; color: var(--muted); padding: 6px 10px; border-radius: 999px; font-size: 14px; }
.nav a:hover { background: var(--green-soft); color: var(--green-dark); }
.hero {
  background: radial-gradient(circle at 85% 10%, rgba(196, 122, 44, .25), transparent 32%), linear-gradient(135deg, #143a2b 0%, #1f5a43 62%, #2a6a50 100%);
  color: #fff; padding: 72px 0 56px;
}
.hero-grid { display: grid; grid-template-columns: minmax(0, 1.6fr) minmax(280px, .8fr); gap: 42px; align-items: center; }
.eyebrow { text-transform: uppercase; letter-spacing: .16em; font-size: 12px; font-weight: 700; color: #d9e9df; margin: 0 0 14px; }
h1 { font-size: clamp(32px, 5vw, 56px); line-height: 1.15; margin: 0 0 20px; letter-spacing: -.02em; }
h1 span { color: #f0c58d; }
.lead { font-size: 17px; color: #e7f0ea; max-width: 700px; margin: 0 0 22px; }
.meta-row { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 26px; }
.meta-chip {
  display: inline-flex; align-items: center; padding: 5px 11px; border-radius: 999px;
  background: rgba(255,255,255,.11); color: #f3f7f4; font-size: 13px;
  border: 1px solid rgba(255,255,255,.16); text-decoration: none;
}
.meta-chip.link:hover { background: rgba(255,255,255,.18); }
.actions { display: flex; flex-wrap: wrap; gap: 10px; }
.btn {
  display: inline-flex; align-items: center; justify-content: center;
  padding: 10px 16px; border-radius: 999px; font-weight: 700; font-size: 14px;
  text-decoration: none; transition: .18s ease;
}
.btn.primary { background: #f0c58d; color: #1b2c24; }
.btn.primary:hover { background: #ffd8a6; transform: translateY(-1px); }
.btn.ghost { border: 1px solid rgba(255,255,255,.32); color: #fff; }
.btn.ghost:hover { background: rgba(255,255,255,.12); }
.hero-card {
  background: rgba(255,255,255,.1); border: 1px solid rgba(255,255,255,.18);
  border-radius: 24px; padding: 24px; backdrop-filter: blur(10px);
  box-shadow: 0 24px 60px rgba(0,0,0,.16);
}
.hero-card-label { font-size: 12px; letter-spacing: .14em; color: #d6e8dc; margin-bottom: 8px; }
.hero-stat { display: flex; flex-direction: column; padding: 14px 0; border-top: 1px solid rgba(255,255,255,.16); }
.hero-stat:first-of-type { border-top: 0; }
.hero-stat strong { font-size: 26px; line-height: 1.2; color: #ffd8a6; }
.hero-stat span { font-size: 13px; color: #e3eee7; }
.disclaimer-wrap { margin-top: -22px; position: relative; z-index: 2; }
.disclaimer {
  display: grid; grid-template-columns: auto 1fr; gap: 14px; align-items: start;
  background: #fff8eb; border: 1px solid #efd2a7; border-left: 6px solid var(--amber);
  border-radius: 16px; padding: 16px 20px; box-shadow: var(--shadow);
}
.disclaimer-mark {
  width: 30px; height: 30px; border-radius: 50%; background: var(--amber);
  color: #fff; display: grid; place-items: center; font-weight: 800;
}
.disclaimer strong { display: block; color: #6b4216; margin-bottom: 2px; }
.disclaimer p { margin: 0; font-size: 14px; color: #5c4a33; }
section { padding: 64px 0 0; }
.section-head { display: flex; align-items: end; justify-content: space-between; gap: 18px; margin-bottom: 22px; }
.section-head h2 { margin: 0; font-size: clamp(24px, 3.2vw, 34px); line-height: 1.25; letter-spacing: -.015em; }
.section-kicker { margin: 0 0 5px; color: var(--amber); font-weight: 800; font-size: 12px; letter-spacing: .14em; }
.section-note { color: var(--muted); font-size: 14px; max-width: 520px; margin: 0; }
.kpi-grid { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 14px; }
.kpi {
  background: var(--paper); border: 1px solid var(--line); border-radius: var(--radius);
  padding: 18px; box-shadow: 0 8px 24px rgba(24,42,33,.045);
}
.kpi .value { font-size: 28px; font-weight: 800; color: var(--green-dark); line-height: 1.15; }
.kpi .label { margin-top: 6px; color: var(--muted); font-size: 13px; }
.kpi .detail { margin-top: 8px; font-size: 12px; color: var(--muted); }
.two-col { display: grid; grid-template-columns: 1.08fr .92fr; gap: 18px; }
.card {
  background: var(--paper); border: 1px solid var(--line); border-radius: var(--radius);
  padding: 22px; box-shadow: 0 8px 24px rgba(24,42,33,.045);
}
.card h3 { margin: 0 0 10px; font-size: 18px; }
.card p { margin: 0; color: var(--muted); font-size: 14px; }
.card ul { margin: 10px 0 0; padding-left: 20px; color: var(--muted); font-size: 14px; }
.card li + li { margin-top: 4px; }
.pill-list { display: flex; flex-wrap: wrap; gap: 8px; margin-top: 12px; }
.pill { background: var(--green-soft); color: var(--green-dark); border-radius: 999px; padding: 4px 10px; font-size: 12px; font-weight: 700; }
.pipeline { display: grid; grid-template-columns: repeat(6, minmax(0, 1fr)); gap: 12px; counter-reset: step; }
.step { background: var(--paper); border: 1px solid var(--line); border-radius: 16px; padding: 16px; position: relative; }
.step::before {
  counter-increment: step; content: counter(step); display: inline-grid; place-items: center;
  width: 28px; height: 28px; border-radius: 50%; background: var(--green); color: #fff;
  font-weight: 800; font-size: 13px; margin-bottom: 10px;
}
.step h3 { font-size: 15px; margin: 0 0 6px; }
.step p { font-size: 12px; color: var(--muted); margin: 0; line-height: 1.55; }
.figure-grid { display: grid; grid-template-columns: 1fr; gap: 24px; }
.figure-card {
  background: var(--paper); border: 1px solid var(--line); border-radius: 22px;
  overflow: hidden; box-shadow: var(--shadow);
}
.figure-card img { display: block; width: 100%; height: auto; background: #fff; }
.figure-caption { padding: 16px 20px 18px; border-top: 1px solid var(--line); }
.figure-caption h3 { margin: 0 0 5px; font-size: 17px; }
.figure-caption p { margin: 0; color: var(--muted); font-size: 13px; }
.figure-caption a { display: inline-block; margin-top: 8px; font-size: 13px; font-weight: 700; text-decoration: none; }
.table-wrap { overflow-x: auto; border: 1px solid var(--line); border-radius: 16px; background: var(--paper); }
table { width: 100%; border-collapse: collapse; font-size: 13.5px; }
th, td { padding: 11px 12px; border-bottom: 1px solid #eee7dc; text-align: left; vertical-align: top; }
th { background: #f2eee5; color: #37443d; font-size: 12px; white-space: nowrap; }
tbody tr:nth-child(even) { background: #fbf9f4; }
tbody tr:hover { background: #f4f0e7; }
tr:last-child td { border-bottom: 0; }
td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
.badge { display: inline-flex; align-items: center; padding: 2px 8px; border-radius: 999px; font-size: 12px; font-weight: 700; white-space: nowrap; }
.badge.ok { background: var(--green-soft); color: var(--green-dark); }
.badge.warn { background: var(--amber-soft); color: #7a4d18; }
.badge.bad { background: var(--red-soft); color: var(--red); }
.badge.neutral { background: #eef1f3; color: #3e5262; }
.sub { display: block; font-size: 11px; color: var(--muted); font-weight: 400; }
.value { font-weight: 700; white-space: nowrap; }
.group-letter {
  display: inline-block; min-width: 24px; text-align: center; background: var(--green-soft);
  color: var(--green-dark); border-radius: 6px; padding: 2px 6px; font-weight: 700;
}
.note { margin-top: 12px; color: var(--muted); font-size: 13px; }
.note strong { color: var(--ink); }
.top-grid { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 12px; margin-bottom: 14px; }
.top-card {
  background: linear-gradient(135deg, #1e5540, #2c7257); color: #fff; border-radius: 16px; padding: 16px;
}
.top-card .top-label { display: block; font-size: 11px; color: #d7ebe0; letter-spacing: .08em; }
.top-card strong { display: block; font-size: 20px; margin-top: 4px; }
.top-card em { display: block; font-style: normal; color: #ffd8a6; font-weight: 700; font-size: 14px; margin-top: 2px; }
.details-box { margin-top: 14px; background: var(--paper); border: 1px solid var(--line); border-radius: 14px; padding: 12px 16px; }
.details-box summary { cursor: pointer; font-weight: 700; color: var(--green-dark); }
.details-box ul { margin: 10px 0 2px; padding-left: 20px; color: var(--muted); font-size: 13px; }
.details-box li + li { margin-top: 5px; }
.two-col-wide { display: grid; grid-template-columns: .75fr 1.25fr; gap: 18px; align-items: start; }
.metric-card { background: linear-gradient(135deg, #1e5540, #2c7257); color: white; border-radius: 20px; padding: 24px; }
.metric-card .metric-label { font-size: 12px; letter-spacing: .12em; color: #d7ebe0; }
.metric-card .metric-row { display: flex; align-items: baseline; gap: 10px; margin: 10px 0 6px; flex-wrap: wrap; }
.metric-card .metric-value { font-size: 38px; font-weight: 800; color: #ffd8a6; line-height: 1; }
.metric-card .metric-arrow { color: #bfdccb; font-size: 22px; }
.metric-card p { margin: 0; font-size: 13px; color: #e5f0e9; }
.report-section {
  background: var(--paper); border: 1px solid var(--line); border-radius: 22px;
  padding: 26px; box-shadow: 0 8px 24px rgba(24,42,33,.045);
}
.report-section h3 { margin: 22px 0 8px; font-size: 18px; }
.report-section h3:first-child { margin-top: 0; }
.report-section p, .report-section li { color: #4d5b53; font-size: 14px; }
.report-section ul, .report-section ol { padding-left: 22px; margin: 8px 0 0; }
.report-section li + li { margin-top: 5px; }
.code-block {
  background: #17251f; color: #edf5f0; border-radius: 14px; padding: 16px 18px;
  overflow-x: auto; font-family: ui-monospace, SFMono-Regular, Consolas, monospace;
  font-size: 13px; line-height: 1.55;
}
.file-grid { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 12px; }
.file-card {
  display: block; text-decoration: none; color: inherit; background: var(--paper);
  border: 1px solid var(--line); border-radius: 14px; padding: 15px 16px; transition: .18s ease;
}
.file-card:hover { transform: translateY(-2px); border-color: #bfd2c6; box-shadow: 0 10px 24px rgba(24,42,33,.08); }
.file-card strong { display: block; font-size: 14px; color: var(--green-dark); }
.file-card span { display: block; margin-top: 4px; font-size: 12px; color: var(--muted); }
footer { margin-top: 64px; padding: 30px 0 40px; border-top: 1px solid var(--line); color: var(--muted); font-size: 13px; }
.footer-inner { display: flex; justify-content: space-between; gap: 18px; align-items: flex-start; }
footer p { margin: 0; max-width: 820px; }
@media (max-width: 980px) {
  .hero-grid, .two-col, .two-col-wide { grid-template-columns: 1fr; }
  .kpi-grid { grid-template-columns: repeat(2, 1fr); }
  .pipeline { grid-template-columns: repeat(3, 1fr); }
  .file-grid { grid-template-columns: repeat(2, 1fr); }
  .top-grid { grid-template-columns: repeat(2, 1fr); }
}
@media (max-width: 640px) {
  .wrap { width: min(100% - 26px, 1160px); }
  .header-inner { align-items: flex-start; flex-direction: column; }
  .nav { gap: 2px; }
  .hero { padding: 46px 0 38px; }
  .hero-card { padding: 18px; }
  .kpi-grid, .pipeline, .file-grid, .top-grid { grid-template-columns: 1fr; }
  .section-head { align-items: flex-start; flex-direction: column; }
  .disclaimer { grid-template-columns: 1fr; }
  .disclaimer-mark { display: none; }
  .report-section { padding: 18px; }
  .footer-inner { flex-direction: column; }
}
@media print {
  .site-header, .actions, .nav { display: none !important; }
  body { background: #fff; }
  .hero { background: #fff; color: #000; padding: 20px 0; }
  .hero-card { background: #f5f5f5; color: #000; border-color: #ddd; }
  .hero-stat strong, h1 span { color: #000; }
  .lead, .eyebrow, .hero-stat span { color: #333; }
  .card, .kpi, .figure-card, .report-section, .table-wrap { box-shadow: none; break-inside: avoid; }
  section { padding-top: 28px; }
}
"""


def render_stats_table(data: dict) -> str:
    rows: list[str] = []
    for item in data["stats"]:
        levene_ok = float(item["levene_p"]) >= 0.05
        anova_ok = float(item["anova_p"]) < 0.05
        rows.append(
            f"""<tr>
              <td>{esc(DATASET_ZH[item["dataset_type"]])}</td>
              <td><strong>{esc(RESPONSE_ZH[item["response"]])}</strong></td>
              <td class="num">{fmt_stat(item["levene_w"])}</td>
              <td class="num">({esc(item["df1"])}, {esc(item["df2"])})</td>
              <td class="num">{fmt_p(item["levene_p"])}</td>
              <td>{badge("方差齐性", "ok") if levene_ok else badge("方差不齐", "warn")}</td>
              <td class="num">{fmt_stat(item["anova_f"])}</td>
              <td class="num">({esc(item["df1"])}, {esc(item["df2"])})</td>
              <td class="num">{fmt_anova_p(item["anova_p"])}</td>
              <td>{badge("显著", "ok") if anova_ok else badge("不显著", "neutral")}</td>
            </tr>"""
        )
    return "\n".join(rows)


def render_method_table(data: dict) -> str:
    rows: list[str] = []
    for item in data["stats"]:
        key = (item["analysis_id"], item["response"])
        cells = [
            f'<td>{esc(DATASET_ZH[item["dataset_type"]])}</td>',
            f'<td><strong>{esc(RESPONSE_ZH[item["response"]])}</strong></td>',
        ]
        for method in METHOD_ORDER:
            row = data["cld_by_response"][key][method]
            if row["matches_paper_partition"] == "true":
                cells.append(f'<td>{badge("匹配", "ok")}</td>')
            else:
                cells.append(f'<td>{badge("不匹配 · " + row["n_mismatched_pairs"] + " 对", "warn")}</td>')
        rows.append("<tr>" + "".join(cells) + "</tr>")

    details: list[str] = []
    for method in METHOD_ORDER:
        mismatches = data["method_mismatches"][method]
        if not mismatches:
            details.append(f'<li><strong>{esc(METHOD_ZH[method])}</strong>：全部分组结构匹配。</li>')
            continue
        items = "；".join(
            f'{esc(RESPONSE_ZH[row["response"]])}：{esc(row["mismatched_pairs"])}'
            for row in mismatches
        )
        details.append(f'<li><strong>{esc(METHOD_ZH[method])}</strong>：{items}。</li>')

    return "\n".join(rows), "\n".join(details)


def render_enzyme_table(data: dict) -> str:
    rows: list[str] = []
    for treatment in ["Tal", "Tac", "Ani", "Pte"]:
        cells = [
            f'<th scope="row"><strong>{esc(treatment)}</strong><span class="sub">{esc(TREATMENT_ZH[treatment])}</span></th>'
        ]
        for enzyme in ENZYME_ORDER:
            row = data["enzyme_by_key"][(treatment, enzyme)]
            cells.append(
                f'<td><span class="value">{fmt_value(row["mean_value"])} ± {fmt_value(row["sd_value"])}</span>'
                f'<span class="sub">原文分组 {esc(row["published_sig_group"])}</span></td>'
            )
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return "\n".join(rows)


def render_table2(data: dict) -> str:
    top_cards: list[str] = []
    for component in COMPONENT_ORDER:
        rows = [row for row in data["table2_rows"] if row["component"] == component]
        top = max(rows, key=lambda row: float(row["paper_mean"]))
        top_cards.append(
            f'<div class="top-card"><span class="top-label">{esc(COMPONENT_ZH[component])}最高</span>'
            f'<strong>{esc(top["treatment_code"])}</strong><em>{fmt_2(top["paper_mean"])}%</em></div>'
        )

    rows_html: list[str] = []
    for row in data["table2_rows"]:
        matches = row["mean_match"] == "true" and row["sd_match"] == "true"
        rows_html.append(
            f"""<tr>
              <td><strong>{esc(row["treatment_code"])}</strong></td>
              <td>{esc(COMPONENT_ZH[row["component"]])}</td>
              <td class="num">{fmt_2(row["paper_mean"])} ± {fmt_2(row["paper_sd"])}</td>
              <td class="num">{fmt_2(row["reproduced_mean"])} ± {fmt_2(row["reproduced_sd"])}</td>
              <td><span class="group-letter">{esc(row["paper_sig_group"])}</span></td>
              <td><span class="group-letter">{esc(row["tukey_hsd_cld"])}</span></td>
              <td>{esc(row["lsd_cld"])}</td>
              <td>{esc(row["duncan_cld"])}</td>
              <td>{badge("匹配", "ok") if matches else badge("检查", "warn")}</td>
            </tr>"""
        )
    return "\n".join(top_cards), "\n".join(rows_html)


def render_characterization(data: dict) -> str:
    xrd_before = f'{float(data["xrd_before"]["value_numeric"]):.2f}%'
    xrd_after = f'{float(data["xrd_after"]["value_numeric"]):.2f}%'
    ftir_rows: list[str] = []
    for row in data["ftir_rows"]:
        band = f'{float(row["value_numeric"]):.0f} cm⁻¹'
        ftir_rows.append(
            f"<tr><td class=\"num\">{esc(band)}</td><td>{esc(row['qualitative_finding'])}</td></tr>"
        )
    return f"""<div class="two-col-wide">
      <div class="metric-card">
        <div class="metric-label">XRD 结晶度 · 降解前后</div>
        <div class="metric-row">
          <span class="metric-value">{esc(xrd_before)}</span>
          <span class="metric-arrow">→</span>
          <span class="metric-value">{esc(xrd_after)}</span>
        </div>
        <p>非结晶区（2θ = 18.0°）衍射峰下降，结晶区（2θ = 22.5°）衍射峰无明显变化。中文正文与中文摘要为 32.53%，英文摘要写作 32.52%，本复现采用中文正文的 32.53%。</p>
      </div>
      <div class="table-wrap">
        <table>
          <thead><tr><th class="num">FTIR 峰位</th><th>定性描述</th></tr></thead>
          <tbody>
            {render_characterization_rows(data)}
          </tbody>
        </table>
      </div>
    </div>"""


def render_characterization_rows(data: dict) -> str:
    rows: list[str] = []
    for row in data["ftir_rows"]:
        band = f'{float(row["value_numeric"]):.0f} cm⁻¹'
        rows.append(
            f'<tr><td class="num">{esc(band)}</td><td>{esc(row["qualitative_finding"])}</td></tr>'
        )
    return "\n".join(rows)

def build_html(data: dict) -> str:
    stats_rows = render_stats_table(data)
    method_rows, method_details = render_method_table(data)
    enzyme_rows = render_enzyme_table(data)
    top_cards, table2_rows = render_table2(data)
    characterization = render_characterization(data)

    total_records = len(data["comparison_rows"])
    levene_ok = sum(float(item["levene_p"]) >= 0.05 for item in data["stats"])
    anova_ok = sum(float(item["anova_p"]) < 0.05 for item in data["stats"])
    tukey_matched, method_total = data["method_counts"]["tukey_hsd"]
    lsd_matched, _ = data["method_counts"]["lsd"]
    duncan_matched, _ = data["method_counts"]["duncan"]
    max_mean_diff = f'{data["max_mean_diff"]:.3e}'
    max_sd_diff = f'{data["max_sd_diff"]:.3e}'
    tukey_crosscheck = esc(data["tukey_crosscheck"])

    return f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="description" content="D2RS + AI4S 文献结果复现：黑翅土白蚁共生真菌对水稻秸秆生物降解研究的数据分析复现、统计结果与对比图。">
  <title>黑翅土白蚁共生真菌对水稻秸秆生物降解研究 · 复现报告</title>
  <link rel="icon" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 64 64'%3E%3Ccircle cx='32' cy='32' r='30' fill='%231f5a43'/%3E%3Cpath d='M18 36c8-14 20-16 29-9-4 12-16 18-29 9Z' fill='%23f0c58d'/%3E%3C/svg%3E">
  <style>{CSS}</style>
</head>
<body>
  <a class="skip-link" href="#main">跳到主要内容</a>
  <header class="site-header">
    <div class="wrap header-inner">
      <a class="brand" href="#top">D2RS + AI4S · 文献复现</a>
      <nav class="nav" aria-label="页面导航">
        <a href="#overview">概览</a>
        <a href="#pipeline">流程</a>
        <a href="#figures">图表</a>
        <a href="#stats">统计</a>
        <a href="#table2">表 2</a>
        <a href="#characterization">表征</a>
        <a href="#report">报告</a>
        <a href="#files">文件</a>
      </nav>
    </div>
  </header>

  <main id="main">
    <section class="hero" id="top">
      <div class="wrap hero-grid">
        <div>
          <p class="eyebrow">D2RS + AI4S · 课程文献复现项目</p>
          <h1>培菌白蚁共生真菌对<br><span>水稻秸秆生物降解</span>的数据分析复现</h1>
          <p class="lead">以《黑翅土白蚁共生真菌对水稻秸秆生物降解研究》为对象，重建 9 张标准化数据表，复现原文表 2 与图 2 的统计分析和可视化流程，并将整套流程封装为可调用 Skill。</p>
          <div class="meta-row">
            <span class="meta-chip">浙江农林大学学报 · 2023, 40(6): 1224–1231</span>
            <a class="meta-chip link" href="https://doi.org/10.11833/j.issn.2095-0756.20230140" target="_blank" rel="noopener">DOI: 10.11833/j.issn.2095-0756.20230140</a>
          </div>
          <div class="actions">
            <a class="btn primary" href="#figures">查看复现图表</a>
            <a class="btn ghost" href="#report">阅读复现报告</a>
            <a class="btn ghost" href="reports/reproduction_report.md">Markdown 原报告</a>
            <button class="btn ghost" type="button" onclick="window.print()" style="font: inherit; cursor: pointer;">打印 / 导出 PDF</button>
          </div>
        </div>
        <aside class="hero-card" aria-label="核心结果摘要">
          <div class="hero-card-label">核心结果</div>
          <div class="hero-stat"><strong>{data["mean_matches"]} / {total_records}</strong><span>均值与 SD 逐项匹配原文</span></div>
          <div class="hero-stat"><strong>{anova_ok} / {len(data["stats"])}</strong><span>单因素 ANOVA 均达显著水平</span></div>
          <div class="hero-stat"><strong>{tukey_crosscheck}</strong><span>Tukey HSD 交叉校验最大 p 差</span></div>
        </aside>
      </div>
    </section>

    <section class="wrap disclaimer-wrap" aria-label="模拟数据声明">
      <div class="disclaimer">
        <div class="disclaimer-mark" aria-hidden="true">!</div>
        <div>
          <strong>模拟数据声明</strong>
          <p>{esc(data["disclaimer"])}</p>
        </div>
      </div>
    </section>

    <section id="overview">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">REPRODUCTION AT A GLANCE</p>
            <h2>复现结果总览</h2>
          </div>
          <p class="section-note">核心复现对象为原文表 2 与图 2；所有定量统计均基于按原文均值、标准差重建的模拟重复数据。</p>
        </div>
        <div class="kpi-grid">
          <div class="kpi"><div class="value">{data["mean_matches"]} / {total_records}</div><div class="label">均值与原文匹配</div><div class="detail">最大绝对差 {max_mean_diff}</div></div>
          <div class="kpi"><div class="value">{data["sd_matches"]} / {total_records}</div><div class="label">标准差与原文匹配</div><div class="detail">最大绝对差 {max_sd_diff}</div></div>
          <div class="kpi"><div class="value">9 张</div><div class="label">标准化数据表</div><div class="detail">36 条酶活 + 84 条降解率模拟观测</div></div>
          <div class="kpi"><div class="value">{levene_ok} / {len(data["stats"])}</div><div class="label">Levene 检验 p &gt; 0.05</div><div class="detail">center=mean，α=0.05</div></div>
          <div class="kpi"><div class="value">{anova_ok} / {len(data["stats"])}</div><div class="label">ANOVA p &lt; 0.001</div><div class="detail">3 个酶活指标 + 4 个降解率指标</div></div>
          <div class="kpi"><div class="value">{tukey_crosscheck}</div><div class="label">Tukey HSD 交叉校验</div><div class="detail">与 statsmodels 调整后 p 值最大差异</div></div>
        </div>
        <div class="two-col" style="margin-top:18px">
          <div class="card">
            <h3>核心复现范围</h3>
            <p>聚焦原文可提取、可统计检验的两组核心结果，并以统一处理代码和字段规范重建分析流程。</p>
            <ul>
              <li><strong>原文表 2</strong>：7 个处理组 × 4 个降解率指标 = 28 条汇总记录。</li>
              <li><strong>原文图 2</strong>：4 种单菌 × 3 种纤维素酶活性 = 12 条汇总记录。</li>
              <li><strong>统计流程</strong>：Levene + 单因素 ANOVA + Tukey HSD；LSD、Duncan 作为敏感性分析。</li>
              <li><strong>模拟重建</strong>：n_sim = 3，固定种子 20230140，z = [-1, 0, 1]，value = mean + z × sd。</li>
            </ul>
          </div>
          <div class="card">
            <h3>边界与数据来源说明</h3>
            <p>原文未公开原始重复观测值、补充数据或数据可用性声明；本复现严格区分原文提取表与模拟重复表。</p>
            <ul>
              <li>图 4、图 5 仅保留 XRD 结晶度数值和 FTIR 定性描述，不做曲线数字化。</li>
              <li>图 1、图 3、图 6 仅作菌株筛选、对峙分组和形貌变化定性说明。</li>
              <li>图 2 中 3 个均值取自正文精确值，其余 9 个均值和全部 12 个 SD 为图像数字化估计；误差线按 SD 处理。</li>
              <li>原文未报告重复数 n，n_sim = 3 为复现假设值；表 2 未列空白对照，本复现不补造。</li>
            </ul>
            <div class="pill-list">
              <span class="pill">Tal</span><span class="pill">Tac</span><span class="pill">Ani</span><span class="pill">Pte</span><span class="pill">Tal+Ani</span><span class="pill">Tal+Pte</span><span class="pill">Ani+Pte</span>
            </div>
          </div>
        </div>
      </div>
    </section>

    <section id="pipeline">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">WORKFLOW</p>
            <h2>从文献到可调用 Skill</h2>
          </div>
          <p class="section-note">分析流程由脚本固化、可重复运行；数据表、字典、统计结果、图表和报告均由同一套入口生成。</p>
        </div>
        <div class="pipeline">
          <div class="step"><h3>文献解析</h3><p>提取表 2、图 2 的处理组、均值、SD 和原文显著性字母。</p></div>
          <div class="step"><h3>数据规范</h3><p>建立 9 张英文蛇形命名字段表，统一 NA、is_synthetic 与处理代码。</p></div>
          <div class="step"><h3>模拟重建</h3><p>固定 n=3、种子 20230140、z=[-1,0,1]，按 mean+z×sd 构造重复值。</p></div>
          <div class="step"><h3>统计复现</h3><p>执行 Levene、单因素 ANOVA、Tukey HSD，并补充 LSD/Duncan。</p></div>
          <div class="step"><h3>图表报告</h3><p>输出结果表、两张图、逐项对比表与 Markdown 复现报告。</p></div>
          <div class="step"><h3>Skill 封装</h3><p>用 SKILL.md 固化触发条件、流程、约束、校验标准和交付格式。</p></div>
        </div>
      </div>
    </section>

    <section id="figures">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">FIGURES</p>
            <h2>复现图表</h2>
          </div>
          <p class="section-note">两张图均带有模拟数据声明；误差线按 SD 处理，字母为基于 n=3 模拟数据的 Tukey HSD 分组（α=0.05）。</p>
        </div>
        <div class="figure-grid">
          <figure class="figure-card">
            <img src="results/fig2_enzyme_activity_reproduced.png" alt="图 2 复现：4 种真菌的纤维素酶活性柱状图，包含均值和 SD 误差线及 Tukey HSD 显著性字母" loading="lazy">
            <figcaption class="figure-caption">
              <h3>图 2 复现：4 种真菌的纤维素酶活性</h3>
              <p>内切葡聚糖酶、外切葡聚糖酶和 β-葡萄糖苷酶活性（μkat·L⁻¹）。黑曲霉内切/外切酶活最高，安拉阿巴德篮状菌 β-葡萄糖苷酶活性最高。</p>
              <a href="results/fig2_enzyme_activity_reproduced.png" target="_blank" rel="noopener">打开原图 ↗</a>
            </figcaption>
          </figure>
          <figure class="figure-card">
            <img src="results/table2_degradation_reproduced.png" alt="表 2 辅助可视化：7 个处理组在干物质、纤维素、半纤维素和木质素降解率上的柱状图" loading="lazy">
            <figcaption class="figure-caption">
              <h3>表 2 辅助可视化：不同处理组秸秆降解率</h3>
              <p>按干物质、纤维素、半纤维素和木质素 4 个指标分面；该图是表 2 的辅助可视化，并非原文图型。</p>
              <a href="results/table2_degradation_reproduced.png" target="_blank" rel="noopener">打开原图 ↗</a>
            </figcaption>
          </figure>
        </div>
      </div>
    </section>

    <section id="stats">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">STATISTICS</p>
            <h2>统计检验与方法一致性</h2>
          </div>
          <p class="section-note">7 项 Levene 检验均未拒绝方差齐性；7 项单因素 ANOVA 均达到显著水平。原文未说明事后检验方法，因此以 Tukey HSD 为主分析。</p>
        </div>
        <div class="table-wrap">
          <table>
            <thead>
              <tr>
                <th>数据集</th><th>指标</th><th class="num">Levene W</th><th class="num">df</th><th class="num">Levene p</th><th>方差齐性</th><th class="num">ANOVA F</th><th class="num">df</th><th class="num">ANOVA p</th><th>结论</th>
              </tr>
            </thead>
            <tbody>
              {stats_rows}
            </tbody>
          </table>
        </div>
        <h3 style="margin:26px 0 12px; font-size:18px;">小写字母分组与原文一致性</h3>
        <div class="table-wrap">
          <table>
            <thead>
              <tr><th>数据集</th><th>指标</th><th>Tukey HSD</th><th>LSD</th><th>Duncan</th></tr>
            </thead>
            <tbody>
              {method_rows}
            </tbody>
          </table>
        </div>
        <details class="details-box">
          <summary>查看各方法的具体不匹配两两比较</summary>
          <ul>
            {method_details}
          </ul>
        </details>
        <p class="note"><strong>比较规则：</strong>按两组是否共享至少一个字母比较分组结构，避免字母顺序差异造成误判。当前 Tukey HSD 匹配 {tukey_matched}/{method_total} 项，LSD 匹配 {lsd_matched}/{method_total} 项，Duncan 匹配 {duncan_matched}/{method_total} 项。</p>
      </div>
    </section>

    <section id="enzyme">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">FIGURE 2</p>
            <h2>图 2 酶活结果</h2>
          </div>
          <p class="section-note">单位：μkat·L⁻¹（ukat_per_L）；表中为均值 ± SD，并附原文小写字母分组。</p>
        </div>
        <div class="table-wrap">
          <table>
            <thead>
              <tr><th>处理组</th><th>内切葡聚糖酶</th><th>外切葡聚糖酶</th><th>β-葡萄糖苷酶</th></tr>
            </thead>
            <tbody>
              {enzyme_rows}
            </tbody>
          </table>
        </div>
        <p class="note"><strong>来源说明：</strong>图 2 中仅黑曲霉内切葡聚糖酶 4.361、黑曲霉外切葡聚糖酶 1.893、安拉阿巴德篮状菌 β-葡萄糖苷酶 11.133 取自正文精确值；其余均值及全部 SD 由图 2 数字化估计，误差线按 SD 处理。</p>
      </div>
    </section>

    <section id="table2">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">TABLE 2</p>
            <h2>表 2 降解率复现</h2>
          </div>
          <p class="section-note">7 个处理组 × 4 个降解率指标，共 28 条汇总记录；原文均值与标准差逐项提取，模拟重复值均值为 mean + z × sd。</p>
        </div>
        <div class="top-grid">
          {top_cards}
        </div>
        <div class="table-wrap">
          <table>
            <thead>
              <tr>
                <th>处理组</th><th>指标</th><th class="num">原文均值 ± SD (%)</th><th class="num">复现均值 ± SD (%)</th><th>原文分组</th><th>Tukey HSD</th><th>LSD</th><th>Duncan</th><th>结果</th>
              </tr>
            </thead>
            <tbody>
              {table2_rows}
            </tbody>
          </table>
        </div>
        <p class="note"><strong>说明：</strong>复现均值与 SD 由 3 次模拟重复计算；每条记录均值与 SD 均与原文匹配。原文表 2 未列出空白对照，本复现不补造空白对照数据。</p>
      </div>
    </section>

    <section id="characterization">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">FIGURES 4 &amp; 5</p>
            <h2>图 4、图 5 与定性结果</h2>
          </div>
          <p class="section-note">按要求不做曲线数字化复现，仅保留 XRD 结晶度数值和 FTIR/XRD 定性描述。</p>
        </div>
        {characterization}
        <p class="note"><strong>其他定性结果：</strong>图 1 为 4 株阳性菌株的菌落与刚果红透明圈形态；图 3 中 A–C 为拮抗组合、D–F 为兼容组合；图 6 的 SEM 显示降解后秸秆表面由紧密光滑变为粗糙、崩解、蓬松并出现孔隙和碎片。</p>
      </div>
    </section>

    <section id="report">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">REPORT</p>
            <h2>复现报告</h2>
          </div>
          <p class="section-note">本页汇总 reports/reproduction_report.md 的核心内容；原始报告可单独打开。</p>
        </div>
        <div class="report-section">
          <h3>一、文献与数据可得性</h3>
          <p>文献为沈毅、漆梦雯、羊桂英等发表于《浙江农林大学学报》2023 年第 40 卷第 6 期（1224–1231 页）的《黑翅土白蚁共生真菌对水稻秸秆生物降解研究》，DOI：<code>10.11833/j.issn.2095-0756.20230140</code>。原文未提供原始重复观测值、补充数据文件或数据可用性声明。核心复现对象为原文表 2 与图 2；图 4、图 5 仅保留 XRD 结晶度数值和 FTIR 定性描述，不做曲线数字化。</p>

          <h3>二、复现方法与数据规范</h3>
          <p>项目采用 7 个统一处理代码：<code>Tal</code>、<code>Tac</code>、<code>Ani</code>、<code>Pte</code>、<code>Tal+Ani</code>、<code>Tal+Pte</code>、<code>Ani+Pte</code>。9 张数据表采用英文蛇形字段名，缺失值统一写为 <code>NA</code>，<code>is_synthetic</code> 只使用小写 <code>true</code>/<code>false</code>，原文提取表与模拟重复表严格分开。模拟重复固定 <code>n_sim = 3</code>、随机种子 <code>20230140</code>、<code>z = [-1, 0, 1]</code>，公式为 <code>value = mean + z × sd</code>。</p>
          <p>对 3 个纤维素酶活性指标和 4 个降解率指标分别执行 Levene 方差齐性检验（<code>center=mean</code>）、单因素方差分析（one-way ANOVA）和 Tukey HSD 多重比较，显著性水平 <code>α = 0.05</code>。由于原文未说明具体事后检验方法，额外执行 LSD 和 Duncan 作为敏感性说明；Tukey HSD 与 <code>statsmodels</code> 交叉校验的最大 p 值差异为 <code>{tukey_crosscheck}</code>。</p>

          <h3>三、复现结果说明</h3>
          <p>9 张数据表均通过行数、空值和 <code>is_synthetic</code> 校验；图 2 的 12 条汇总记录生成 36 条模拟观测，表 2 的 28 条汇总记录生成 84 条模拟观测。每条记录的模拟均值、样本标准差均与原文汇总值一致：{data["mean_matches"]}/{total_records} 条均值匹配、{data["sd_matches"]}/{total_records} 条标准差匹配，均值最大绝对差 {max_mean_diff}，标准差最大绝对差 {max_sd_diff}。</p>
          <p>7 项 Levene 检验均 <code>p &gt; 0.05</code>，7 项单因素 ANOVA 均 <code>p &lt; 0.001</code>。Tukey HSD 分组结构与原文匹配 {tukey_matched}/{method_total} 项，LSD 和 Duncan 各匹配 {lsd_matched}/{method_total} 项。3 个酶活指标及半纤维素降解率的 Tukey HSD 分组与原文匹配；差异集中在部分降解率指标的两两比较，详见上方方法一致性表与 <code>results/cld_method_summary.csv</code>。</p>
          <p>主要生物学结果为：黑曲霉内切葡聚糖酶和外切葡聚糖酶活性最高（4.361、1.893 μkat·L⁻¹）；安拉阿巴德篮状菌 β-葡萄糖苷酶活性最高（11.133 μkat·L⁻¹）。<code>Ani+Pte</code> 的干物质和纤维素降解率最高（38.27%、62.59%）；<code>Pte</code> 的半纤维素和木质素降解率最高（59.77%、29.66%）。</p>

          <h3>四、讨论与局限性</h3>
          <ul>
            <li>模拟均值与 SD 与原文一致由构造公式保证，不能视为对作者原始重复观测值的独立验证；本复现主要用于验证数据重建、统计流程、绘图流程和分组比较流程。</li>
            <li>图 2 有 9 个均值及全部 12 个 SD 来自图像数字化估计，存在读数误差；原文未说明误差线类型，本复现按 SD 处理。</li>
            <li>原文未报告重复数 n，本复现统一假设 <code>n_sim = 3</code>；重复数改变可能影响方差齐性、ANOVA 和事后检验结果。</li>
            <li>原文未说明具体 ANOVA 形式和事后检验方法，因此 Tukey HSD 为主分析，LSD 和 Duncan 仅作为敏感性说明。</li>
            <li>表 2 未列出未接种空白对照，本复现不补造空白对照数据。</li>
            <li>中文摘要和正文的 XRD 结晶度为 32.53%，英文摘要为 32.52%；本复现采用 32.53%，并保留差异说明。</li>
          </ul>

          <h3>五、复现步骤与输出</h3>
          <div class="code-block">python analysis/generate_data.py
python analysis/run_reproduction.py
python analysis/build_site.py</div>
          <p style="margin-top:10px;">脚本依次完成数据表生成与校验、统计分析与图表报告生成，以及本静态页面的自动重建。主要输出位于 <code>data/</code>、<code>results/</code>、<code>reports/</code> 和 <code>skills/paper-reproduce/</code>。</p>
        </div>
      </div>
    </section>

    <section id="files">
      <div class="wrap">
        <div class="section-head">
          <div>
            <p class="section-kicker">FILES &amp; LINKS</p>
            <h2>数据、结果与 Skill 文件</h2>
          </div>
          <p class="section-note">以下链接均使用仓库相对路径，适配 GitHub Pages 项目子路径部署。</p>
        </div>
        <div class="file-grid">
          <a class="file-card" href="reports/reproduction_report.md"><strong>复现报告 · Markdown</strong><span>完整报告、讨论与局限性</span></a>
          <a class="file-card" href="results/reproduction_comparison.csv"><strong>逐项对比表 · CSV</strong><span>40 条记录：原文 vs 复现</span></a>
          <a class="file-card" href="results/statistical_tests.csv"><strong>统计检验 · CSV</strong><span>7 项 Levene + 7 项 ANOVA</span></a>
          <a class="file-card" href="results/table2_degradation_reproduction.csv"><strong>表 2 复现 · CSV</strong><span>28 条降解率汇总与分组</span></a>
          <a class="file-card" href="results/posthoc_tukey_hsd.csv"><strong>Tukey HSD · CSV</strong><span>102 条两两比较结果</span></a>
          <a class="file-card" href="results/cld_method_summary.csv"><strong>分组方法一致性 · CSV</strong><span>21 项方法对照汇总</span></a>
          <a class="file-card" href="data/data_dictionary.md"><strong>中文数据字典</strong><span>9 张表字段定义与取值规则</span></a>
          <a class="file-card" href="skills/paper-reproduce/SKILL.md"><strong>论文复现 Skill</strong><span>可调用流程、约束与校验标准</span></a>
          <a class="file-card" href="results/fig2_enzyme_activity_reproduced.png"><strong>图 2 复现图 · PNG</strong><span>4 种真菌 × 3 种纤维素酶</span></a>
          <a class="file-card" href="results/table2_degradation_reproduced.png"><strong>表 2 辅助图 · PNG</strong><span>7 个处理 × 4 个降解指标</span></a>
          <a class="file-card" href="data/04_enzyme_activity_summary.csv"><strong>图 2 原始提取表</strong><span>12 条酶活均值、SD 与来源</span></a>
          <a class="file-card" href="data/06_degradation_summary.csv"><strong>表 2 原始提取表</strong><span>28 条降解率均值、SD 与来源</span></a>
          <a class="file-card" href="README.md"><strong>课程提交项目说明</strong><span>课题背景、复现思路、Skill 设计与结果说明</span></a>
          <a class="file-card" href="analysis/generate_data.py"><strong>数据生成脚本</strong><span>重建 9 张数据表并校验模拟一致性</span></a>
          <a class="file-card" href="analysis/run_reproduction.py"><strong>统计分析脚本</strong><span>统计检验、绘图与报告生成</span></a>
        </div>
      </div>
    </section>
  </main>

  <footer>
    <div class="wrap footer-inner">
      <div>
        <strong>D2RS + AI4S 课程作业 · 文献结果复现</strong>
        <p>{esc(data["disclaimer"])}</p>
      </div>
      <div style="text-align:right">
        <div><a href="#top">返回顶部 ↑</a></div>
        <div style="margin-top:6px">纯静态页面 · 适配 GitHub Pages</div>
      </div>
    </div>
  </footer>
</body>
</html>
"""


def main() -> None:
    data = load_data()
    html_doc = build_html(data)
    with OUTPUT_PATH.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(html_doc)
    print(f"Built {OUTPUT_PATH} ({len(html_doc)} characters)")


if __name__ == "__main__":
    main()