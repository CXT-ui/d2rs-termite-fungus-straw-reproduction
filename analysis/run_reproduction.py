#!/usr/bin/env python3
"""Run the D2RS reproduction analysis, figures, and Markdown report."""
from __future__ import annotations

from itertools import combinations
from pathlib import Path
import textwrap

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from statistical_utils import (
    ALPHA,
    NA,
    compact_letter_display,
    compare_cld_partitions,
    levene_test,
    one_way_anova,
    pairwise_duncan,
    pairwise_lsd,
    pairwise_tukey_hsd,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"
REPORTS_DIR = ROOT / "reports"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
REPORTS_DIR.mkdir(parents=True, exist_ok=True)

ENZYME_ORDER = ["endo_glucanase", "exo_glucanase", "beta_glucosidase"]
ENZYME_LABELS = {
    "endo_glucanase": "内切葡聚糖酶",
    "exo_glucanase": "外切葡聚糖酶",
    "beta_glucosidase": "β-葡萄糖苷酶",
}
COMPONENT_ORDER = ["dry_matter", "cellulose", "hemicellulose", "lignin"]
COMPONENT_LABELS = {
    "dry_matter": "干物质",
    "cellulose": "纤维素",
    "hemicellulose": "半纤维素",
    "lignin": "木质素",
}
TREATMENT_ORDER_ENZYME = ["Tal", "Tac", "Ani", "Pte"]
TREATMENT_ORDER_DEG = ["Tal", "Tac", "Ani", "Pte", "Tal+Ani", "Tal+Pte", "Ani+Pte"]
SPECIES_LABELS = {
    "Tal": "安拉阿巴德\n篮状菌",
    "Tac": "刺孢篮状\n菌",
    "Ani": "黑曲霉",
    "Pte": "灰孔多年\n卧孔菌",
}
SPECIES_LABELS_SHORT = {
    "Tal": "安拉阿巴德篮状菌",
    "Tac": "刺孢篮状菌",
    "Ani": "黑曲霉",
    "Pte": "灰孔多年卧孔菌",
}

POSTHOC_COLUMNS = [
    "comparison_id", "analysis_id", "dataset_type", "response", "method",
    "group_1", "group_2", "mean_1", "mean_2", "mean_diff", "se", "statistic",
    "p_value", "p_adjusted", "critical_value", "alpha", "alpha_effective",
    "significant", "is_synthetic", "notes",
]
TEST_COLUMNS = [
    "analysis_id", "dataset_type", "response", "test_name", "statistic",
    "df1", "df2", "p_value", "alpha", "significant", "is_synthetic", "notes",
]
CLD_COLUMNS = [
    "cld_id", "analysis_id", "dataset_type", "response", "method",
    "treatment_code", "mean_value", "cld", "published_sig_group",
    "is_synthetic", "notes",
]
CLD_SUMMARY_COLUMNS = [
    "summary_id", "analysis_id", "dataset_type", "response", "method",
    "cld_map", "paper_cld_map", "matches_paper_partition",
    "n_mismatched_pairs", "mismatched_pairs", "is_synthetic", "notes",
]
COMPARISON_COLUMNS = [
    "comparison_id", "dataset_type", "record_id", "treatment_code", "response",
    "paper_mean", "paper_sd", "reproduced_mean", "reproduced_sd",
    "mean_abs_diff", "sd_abs_diff", "mean_match", "sd_match",
    "paper_sig_group", "tukey_hsd_cld", "lsd_cld", "duncan_cld",
    "is_synthetic", "notes",
]
DESCRIPTIVE_COLUMNS = [
    "dataset_type", "response", "treatment_code", "n", "mean_value", "sd_value",
    "se", "ci95_low", "ci95_high", "is_synthetic", "notes",
]


def read_table(filename: str) -> pd.DataFrame:
    return pd.read_csv(DATA_DIR / filename, dtype=str, keep_default_na=False)


def load_tables() -> dict[str, pd.DataFrame]:
    filenames = [
        "01_strain_metadata.csv", "02_treatment_metadata.csv",
        "03_antagonism_results.csv", "04_enzyme_activity_summary.csv",
        "05_enzyme_replicates_synthetic.csv", "06_degradation_summary.csv",
        "07_degradation_replicates_synthetic.csv",
        "08_characterization_summary.csv", "09_simulation_manifest.csv",
    ]
    return {name: read_table(name) for name in filenames}


def bool_text(value: bool) -> str:
    return "true" if bool(value) else "false"
def validate_inputs(tables: dict[str, pd.DataFrame]) -> None:
    expected_rows = {
        "01_strain_metadata.csv": 4, "02_treatment_metadata.csv": 7,
        "03_antagonism_results.csv": 6, "04_enzyme_activity_summary.csv": 12,
        "05_enzyme_replicates_synthetic.csv": 36, "06_degradation_summary.csv": 28,
        "07_degradation_replicates_synthetic.csv": 84,
        "08_characterization_summary.csv": 8, "09_simulation_manifest.csv": 1,
    }
    for filename, expected in expected_rows.items():
        df = tables[filename]
        if len(df) != expected:
            raise ValueError(f"{filename}: expected {expected} rows, got {len(df)}")
        if (df.astype(str) == "").any().any():
            raise ValueError(f"{filename}: empty value found; use NA")
        if "is_synthetic" in df.columns:
            if not set(df["is_synthetic"]).issubset({"true", "false"}):
                raise ValueError(f"{filename}: invalid is_synthetic values")
    if set(tables["02_treatment_metadata.csv"]["treatment_code"]) != set(TREATMENT_ORDER_DEG):
        raise ValueError("Unexpected treatment codes")

    for summary_name, rep_name, id_col, value_col in [
        ("04_enzyme_activity_summary.csv", "05_enzyme_replicates_synthetic.csv", "enzyme_record_id", "activity_value"),
        ("06_degradation_summary.csv", "07_degradation_replicates_synthetic.csv", "degradation_record_id", "degradation_value"),
    ]:
        summary = tables[summary_name].copy()
        reps = tables[rep_name].copy()
        reps[value_col] = reps[value_col].astype(float)
        grouped = reps.groupby(id_col)[value_col].agg(["mean", "std"]).reset_index()
        joined = summary[[id_col, "mean_value", "sd_value"]].merge(grouped, on=id_col, how="left")
        if joined["mean"].isna().any() or joined["std"].isna().any():
            raise ValueError(f"Missing synthetic replicates for {id_col}")
        if (joined["mean"] - joined["mean_value"].astype(float)).abs().max() > 1e-5:
            raise ValueError(f"Mean mismatch for {id_col}")
        if (joined["std"] - joined["sd_value"].astype(float)).abs().max() > 1e-5:
            raise ValueError(f"SD mismatch for {id_col}")

    manifest = tables["09_simulation_manifest.csv"].iloc[0]
    if manifest["simulation_seed"] != "20230140" or manifest["n_sim"] != "3":
        raise ValueError("Unexpected simulation manifest values")


def build_descriptive_stats(
    reps: pd.DataFrame,
    dataset_type: str,
    response_order: list[str],
    response_col: str,
    value_col: str,
    group_order: list[str],
) -> pd.DataFrame:
    rows = []
    for response in response_order:
        subset = reps[reps[response_col] == response]
        for group in group_order:
            values = subset[subset["treatment_code"] == group][value_col].astype(float).to_numpy()
            n = len(values)
            mean_v = float(values.mean())
            sd_v = float(values.std(ddof=1))
            se_v = sd_v / np.sqrt(n)
            ci_half = float(stats.t.ppf(1 - ALPHA / 2, n - 1) * se_v)
            rows.append([
                dataset_type, response, group, n, mean_v, sd_v, se_v,
                mean_v - ci_half, mean_v + ci_half, "true",
                f"由模拟重复值计算；95% CI 基于 t 分布（df={n - 1}）",
            ])
    return pd.DataFrame(rows, columns=DESCRIPTIVE_COLUMNS)


def annotate_pairwise(
    raw: pd.DataFrame,
    prefix: str,
    analysis_id: str,
    dataset_type: str,
    response: str,
    method: str,
) -> pd.DataFrame:
    out = raw.copy()
    out.insert(0, "analysis_id", analysis_id)
    out.insert(0, "dataset_type", dataset_type)
    out.insert(0, "response", response)
    out.insert(0, "method", method)
    out.insert(0, "comparison_id", [f"{prefix}_{i + 1:03d}" for i in range(len(out))])
    out["is_synthetic"] = "true"
    return out[POSTHOC_COLUMNS]


def cross_check_tukey(groups: dict[str, np.ndarray], tukey_df: pd.DataFrame, alpha: float = ALPHA) -> float:
    labels = []
    values = []
    for group, arr in groups.items():
        labels.extend([group] * len(arr))
        values.extend(arr.tolist())
    sm = pairwise_tukeyhsd(endog=np.asarray(values, dtype=float), groups=np.asarray(labels), alpha=alpha)
    unique = [str(x) for x in sm.groupsunique]
    sm_map = {}
    for (g1, g2), p_adj in zip(combinations(unique, 2), sm.pvalues):
        sm_map[frozenset((g1, g2))] = float(p_adj)
    max_diff = 0.0
    for _, row in tukey_df.iterrows():
        key = frozenset((row["group_1"], row["group_2"]))
        diff = abs(float(row["p_adjusted"]) - sm_map[key])
        max_diff = max(max_diff, diff)
    if max_diff > 1e-6:
        raise ValueError(f"Tukey HSD cross-check failed: max p difference={max_diff}")
    return max_diff

def run_analysis(tables: dict[str, pd.DataFrame]):
    datasets = [
        {
            "dataset_type": "enzyme_activity",
            "summary": tables["04_enzyme_activity_summary.csv"],
            "reps": tables["05_enzyme_replicates_synthetic.csv"],
            "response_order": ENZYME_ORDER,
            "response_col": "enzyme_type",
            "value_col": "activity_value",
            "group_order": TREATMENT_ORDER_ENZYME,
            "prefix": "ENZ",
            "record_id_col": "enzyme_record_id",
        },
        {
            "dataset_type": "degradation_rate",
            "summary": tables["06_degradation_summary.csv"],
            "reps": tables["07_degradation_replicates_synthetic.csv"],
            "response_order": COMPONENT_ORDER,
            "response_col": "component",
            "value_col": "degradation_value",
            "group_order": TREATMENT_ORDER_DEG,
            "prefix": "DEG",
            "record_id_col": "degradation_record_id",
        },
    ]
    descriptive_frames = []
    test_rows = []
    posthoc_rows = {"tukey_hsd": [], "lsd": [], "duncan": []}
    cld_rows = []
    cld_summary_rows = []
    max_tukey_crosscheck_diff = 0.0
    method_specs = [
        ("tukey_hsd", pairwise_tukey_hsd),
        ("lsd", pairwise_lsd),
        ("duncan", pairwise_duncan),
    ]

    for ds in datasets:
        dataset_type = ds["dataset_type"]
        summary = ds["summary"].copy()
        reps = ds["reps"].copy()
        response_order = ds["response_order"]
        response_col = ds["response_col"]
        value_col = ds["value_col"]
        group_order = ds["group_order"]
        prefix = ds["prefix"]
        reps[value_col] = reps[value_col].astype(float)

        descriptive_frames.append(build_descriptive_stats(
            reps, dataset_type, response_order, response_col, value_col, group_order,
        ))

        for response_idx, response in enumerate(response_order, start=1):
            analysis_id = f"{prefix}_{response_idx:02d}"
            subset = reps[reps[response_col] == response]
            groups = {
                group: subset[subset["treatment_code"] == group][value_col].to_numpy()
                for group in group_order
            }
            means = {group: float(groups[group].mean()) for group in group_order}
            paper_subset = summary[summary[response_col] == response]
            paper_map = dict(zip(paper_subset["treatment_code"], paper_subset["published_sig_group"]))

            levene = levene_test(groups, ALPHA)
            anova = one_way_anova(groups, ALPHA)
            for result in (levene, anova):
                test_rows.append([
                    analysis_id, dataset_type, response, result["test_name"],
                    result["statistic"], result["df1"], result["df2"],
                    result["p_value"], result["alpha"], bool_text(result["significant"]),
                    "true", result["notes"],
                ])

            for method, func in method_specs:
                raw = func(groups, ALPHA)
                if method == "tukey_hsd":
                    max_tukey_crosscheck_diff = max(
                        max_tukey_crosscheck_diff,
                        cross_check_tukey(groups, raw, ALPHA),
                    )
                annotated = annotate_pairwise(
                    raw, f"{analysis_id}_{method}", analysis_id,
                    dataset_type, response, method,
                )
                posthoc_rows[method].append(annotated)
                cld_map, _ = compact_letter_display(group_order, means, raw)
                for group in group_order:
                    cld_rows.append([
                        f"{analysis_id}_{method}_{group}", analysis_id,
                        dataset_type, response, method, group, means[group],
                        cld_map[group], paper_map[group], "true",
                        "由模拟重复数据计算；published_sig_group 为原文对照",
                    ])
                matches, mismatches = compare_cld_partitions(group_order, paper_map, cld_map)
                cld_summary_rows.append([
                    f"{analysis_id}_{method}", analysis_id, dataset_type, response,
                    method,
                    "; ".join(f"{g}:{cld_map[g]}" for g in group_order),
                    "; ".join(f"{g}:{paper_map[g]}" for g in group_order),
                    bool_text(matches), len(mismatches),
                    "; ".join(f"{a} vs {b}" for a, b in mismatches) if mismatches else NA,
                    "true",
                    "按组间是否共享字母比较分组结构，避免字母顺序差异",
                ])

    descriptive = pd.concat(descriptive_frames, ignore_index=True)[DESCRIPTIVE_COLUMNS]
    tests = pd.DataFrame(test_rows, columns=TEST_COLUMNS)
    posthoc = {
        method: pd.concat(frames, ignore_index=True)[POSTHOC_COLUMNS]
        for method, frames in posthoc_rows.items()
    }
    cld_reproduction = pd.DataFrame(cld_rows, columns=CLD_COLUMNS)
    cld_summary = pd.DataFrame(cld_summary_rows, columns=CLD_SUMMARY_COLUMNS)
    return {
        "descriptive": descriptive,
        "tests": tests,
        "posthoc": posthoc,
        "cld_reproduction": cld_reproduction,
        "cld_summary": cld_summary,
        "max_tukey_crosscheck_diff": max_tukey_crosscheck_diff,
    }

def build_reproduction_comparison(
    tables: dict[str, pd.DataFrame],
    cld_reproduction: pd.DataFrame,
) -> pd.DataFrame:
    cld_lookup = {
        (row["dataset_type"], row["response"], row["method"], row["treatment_code"]): row["cld"]
        for _, row in cld_reproduction.iterrows()
    }
    specs = [
        (
            "enzyme_activity", "04_enzyme_activity_summary.csv",
            "05_enzyme_replicates_synthetic.csv", "enzyme_record_id",
            "activity_value", "enzyme_type",
        ),
        (
            "degradation_rate", "06_degradation_summary.csv",
            "07_degradation_replicates_synthetic.csv", "degradation_record_id",
            "degradation_value", "component",
        ),
    ]
    rows = []
    for dataset_type, summary_name, rep_name, id_col, value_col, response_col in specs:
        summary = tables[summary_name].copy()
        reps = tables[rep_name].copy()
        reps[value_col] = reps[value_col].astype(float)
        grouped = reps.groupby(id_col)[value_col].agg(["mean", "std"]).reset_index()
        grouped = grouped.rename(columns={"mean": "reproduced_mean", "std": "reproduced_sd"})
        merged = summary.merge(grouped, on=id_col, how="left")
        for idx, row in merged.iterrows():
            record_id = row[id_col]
            treatment_code = row["treatment_code"]
            response = row[response_col]
            paper_mean = float(row["mean_value"])
            paper_sd = float(row["sd_value"])
            repro_mean = float(row["reproduced_mean"])
            repro_sd = float(row["reproduced_sd"])
            mean_diff = abs(repro_mean - paper_mean)
            sd_diff = abs(repro_sd - paper_sd)
            rows.append([
                f"CMP{len(rows) + 1:03d}", dataset_type, record_id,
                treatment_code, response, paper_mean, paper_sd,
                repro_mean, repro_sd, mean_diff, sd_diff,
                bool_text(mean_diff <= 1e-5), bool_text(sd_diff <= 1e-5),
                row["published_sig_group"],
                cld_lookup[(dataset_type, response, "tukey_hsd", treatment_code)],
                cld_lookup[(dataset_type, response, "lsd", treatment_code)],
                cld_lookup[(dataset_type, response, "duncan", treatment_code)],
                "true",
                "reproduced_mean/sd 由模拟重复值计算；paper_mean/sd 为原文值",
            ])
    comparison = pd.DataFrame(rows, columns=COMPARISON_COLUMNS)
    comparison["_treatment_order"] = comparison["treatment_code"].map(
        {code: i for i, code in enumerate(TREATMENT_ORDER_DEG)}
    )
    comparison["_response_order"] = np.where(
        comparison["dataset_type"] == "enzyme_activity",
        comparison["response"].map({name: i for i, name in enumerate(ENZYME_ORDER)}),
        comparison["response"].map({name: i for i, name in enumerate(COMPONENT_ORDER)}),
    )
    comparison = comparison.sort_values(["_treatment_order", "_response_order"]).drop(
        columns=["_treatment_order", "_response_order"]
    )
    return comparison.reset_index(drop=True)


def build_table2_reproduction(comparison: pd.DataFrame) -> pd.DataFrame:
    deg = comparison[comparison["dataset_type"] == "degradation_rate"].copy()
    deg["_treatment_order"] = deg["treatment_code"].map(
        {code: i for i, code in enumerate(TREATMENT_ORDER_DEG)}
    )
    deg["_component_order"] = deg["response"].map(
        {name: i for i, name in enumerate(COMPONENT_ORDER)}
    )
    deg = deg.sort_values(["_treatment_order", "_component_order"])
    out = deg[[
        "treatment_code", "response", "paper_mean", "paper_sd", "paper_sig_group",
        "reproduced_mean", "reproduced_sd", "tukey_hsd_cld", "lsd_cld",
        "duncan_cld", "mean_match", "sd_match",
    ]].copy()
    out = out.rename(columns={"response": "component"})
    return out.reset_index(drop=True)

def configure_matplotlib() -> None:
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False


def plot_fig2(
    enzyme_summary: pd.DataFrame,
    cld_reproduction: pd.DataFrame,
    disclaimer: str,
    output_path: Path,
) -> None:
    configure_matplotlib()
    fig, ax = plt.subplots(figsize=(10.5, 8.0))
    colors = ["#1a1a1a", "#4d4d4d", "#9e9e9e"]
    width = 0.25
    offsets = [-width, 0.0, width]
    cld_lookup = {
        (row["response"], row["treatment_code"]): row["cld"]
        for _, row in cld_reproduction[
            (cld_reproduction["dataset_type"] == "enzyme_activity")
            & (cld_reproduction["method"] == "tukey_hsd")
        ].iterrows()
    }
    x = np.arange(len(TREATMENT_ORDER_ENZYME))
    for enzyme_idx, enzyme_type in enumerate(ENZYME_ORDER):
        means = []
        sds = []
        for treatment in TREATMENT_ORDER_ENZYME:
            row = enzyme_summary[
                (enzyme_summary["enzyme_type"] == enzyme_type)
                & (enzyme_summary["treatment_code"] == treatment)
            ].iloc[0]
            means.append(float(row["mean_value"]))
            sds.append(float(row["sd_value"]))
        means = np.asarray(means, dtype=float)
        sds = np.asarray(sds, dtype=float)
        positions = x + offsets[enzyme_idx]
        ax.bar(
            positions, means, width=width, color=colors[enzyme_idx],
            edgecolor="black", linewidth=0.8, label=ENZYME_LABELS[enzyme_type],
            yerr=[np.zeros_like(sds), sds],
            error_kw={"ecolor": "black", "elinewidth": 1.0, "capsize": 3, "capthick": 1.0},
        )
        for i, treatment in enumerate(TREATMENT_ORDER_ENZYME):
            letter = cld_lookup[(enzyme_type, treatment)]
            y_pos = means[i] + sds[i] + 0.18
            ax.text(positions[i], y_pos, letter, ha="center", va="bottom", fontsize=11)

    ax.set_xlim(-0.6, len(TREATMENT_ORDER_ENZYME) - 0.4)
    ax.set_ylim(0, 12)
    ax.set_yticks(np.arange(0, 13, 2))
    ax.set_xticks(x)
    ax.set_xticklabels([SPECIES_LABELS[t] for t in TREATMENT_ORDER_ENZYME], fontsize=11)
    ax.set_xlabel("真菌", fontsize=12)
    ax.set_ylabel(r"酶活性/(μkat·L$^{-1}$)", fontsize=12)
    ax.tick_params(axis="y", labelsize=11)
    ax.legend(frameon=False, fontsize=11, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_title("图 2 复现：4 种真菌的纤维素酶活性（Tukey HSD，模拟数据）", fontsize=13, pad=12)
    fig.text(
        0.5, 0.105,
        "误差线为 SD（按图 2 误差线数字化估计，原文未注明类型）；字母为基于 n=3 模拟数据的 Tukey HSD 分组（α = 0.05）。",
        ha="center", va="center", fontsize=8.5,
    )
    fig.text(
        0.5, 0.025, textwrap.fill(disclaimer, width=68),
        ha="center", va="bottom", fontsize=7.5,
    )
    plt.subplots_adjust(left=0.11, right=0.97, top=0.90, bottom=0.22)
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)

def plot_table2_summary(
    degradation_summary: pd.DataFrame,
    cld_reproduction: pd.DataFrame,
    disclaimer: str,
    output_path: Path,
) -> None:
    configure_matplotlib()
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.0))
    axes = axes.flatten()
    cld_lookup = {
        (row["response"], row["treatment_code"]): row["cld"]
        for _, row in cld_reproduction[
            (cld_reproduction["dataset_type"] == "degradation_rate")
            & (cld_reproduction["method"] == "tukey_hsd")
        ].iterrows()
    }
    x = np.arange(len(TREATMENT_ORDER_DEG))
    for ax, component in zip(axes, COMPONENT_ORDER):
        means = []
        sds = []
        for treatment in TREATMENT_ORDER_DEG:
            row = degradation_summary[
                (degradation_summary["component"] == component)
                & (degradation_summary["treatment_code"] == treatment)
            ].iloc[0]
            means.append(float(row["mean_value"]))
            sds.append(float(row["sd_value"]))
        means = np.asarray(means, dtype=float)
        sds = np.asarray(sds, dtype=float)
        ax.bar(
            x, means, width=0.68, color="#8c8c8c", edgecolor="black", linewidth=0.8,
            yerr=sds, capsize=3,
            error_kw={"ecolor": "black", "elinewidth": 1.0, "capthick": 1.0},
        )
        for i, treatment in enumerate(TREATMENT_ORDER_DEG):
            letter = cld_lookup[(component, treatment)]
            ax.text(x[i], means[i] + sds[i] + 1.2, letter, ha="center", va="bottom", fontsize=10)
        ax.set_title(COMPONENT_LABELS[component], fontsize=12)
        ax.set_ylim(0, 78)
        ax.set_xticks(x)
        ax.set_xticklabels(TREATMENT_ORDER_DEG, rotation=30, ha="right", fontsize=8.5)
        ax.set_ylabel("降解率/%", fontsize=10)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.suptitle("表 2 复现可视化：不同处理组水稻秸秆降解率（Tukey HSD，模拟数据）", fontsize=14, y=0.97)
    fig.text(
        0.5, 0.075,
        "注：该图为表 2 的辅助可视化，并非原文图型；误差线为 SD；字母为基于 n=3 模拟数据的 Tukey HSD 分组（α = 0.05）。",
        ha="center", va="center", fontsize=8.5,
    )
    fig.text(
        0.5, 0.015, textwrap.fill(disclaimer, width=86),
        ha="center", va="bottom", fontsize=7.5,
    )
    plt.subplots_adjust(left=0.08, right=0.97, top=0.90, bottom=0.20, hspace=0.36, wspace=0.20)
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)

def fmt_p(p_value: float) -> str:
    if pd.isna(p_value):
        return NA
    p = float(p_value)
    if p < 0.001:
        return "<0.001"
    return f"{p:.4f}"


def fmt_num(value: float, digits: int = 3) -> str:
    text = f"{float(value):.{digits}f}".rstrip("0").rstrip(".")
    return text if text else "0"


def fmt_mean_sd(mean_value: float, sd_value: float, digits: int = 3) -> str:
    return f"{fmt_num(mean_value, digits)} ± {fmt_num(sd_value, digits)}"


def md_table(headers: list[str], rows: list[list[str]]) -> list[str]:
    lines = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(str(x) for x in row) + " |")
    return lines


def write_report(
    tables: dict[str, pd.DataFrame],
    results: dict,
    comparison: pd.DataFrame,
    table2_reproduction: pd.DataFrame,
    disclaimer: str,
    fig2_path: Path,
    table2_fig_path: Path,
    report_path: Path,
) -> None:
    tests = results["tests"]
    cld_summary = results["cld_summary"]
    lines: list[str] = []
    lines.extend([
        "# D2RS 文献复现报告：黑翅土白蚁共生真菌对水稻秸秆生物降解研究",
        "",
        "## 一、文献与复现范围",
        "",
        "- **文献**：沈毅，漆梦雯，羊桂英，等. 黑翅土白蚁共生真菌对水稻秸秆生物降解研究[J]. 浙江农林大学学报，2023，40(6)：1224–1231.",
        "- **DOI**：`10.11833/j.issn.2095-0756.20230140`",
        "- **数据可得性**：期刊页面未提供原始重复观测值、补充数据文件或数据可用性声明。",
        "- **核心复现对象**：原文表 2（7 个处理组 × 4 个降解率指标）与图 2（4 种真菌 × 3 种纤维素酶活性）。",
        "- **扩展复现对象**：图 4、图 5 仅保留 XRD 结晶度数值和 FTIR/XRD 定性描述，不做光谱曲线数字化；图 1、图 3、图 6 仅作定性和分组依据说明。",
        "- **原文表述差异**：中文摘要和正文的 XRD 结晶度为 32.53%，英文摘要为 32.52%；本复现采用中文正文的 32.53%。",
        "",
        "> **模拟数据声明**：",
        ">",
        f"> {disclaimer}",
        "",
        "## 二、数据表与模拟重建",
        "",
        "- 菌株信息：`01_strain_metadata.csv`，4 行，对应原文表 1。",
        "- 处理组信息：`02_treatment_metadata.csv`，7 行，统一使用 `Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`。",
        "- 对峙结果：`03_antagonism_results.csv`，6 行，对应图 3。",
        "- 图 2 原始提取表：`04_enzyme_activity_summary.csv`，12 行；其中 3 个均值取自正文精确值（黑曲霉内切葡聚糖酶 4.361、外切葡聚糖酶 1.893，安拉阿巴德篮状菌 β-葡萄糖苷酶 11.133），其余 9 个均值和全部 12 个 SD 由图 2 数字化估计，误差线按 SD 处理。",
        "- 图 2 模拟重复表：`05_enzyme_replicates_synthetic.csv`，12 × 3 = 36 行。",
        "- 表 2 原始提取表：`06_degradation_summary.csv`，28 行，均值和 SD 均逐项取自原文表 2。",
        "- 表 2 模拟重复表：`07_degradation_replicates_synthetic.csv`，28 × 3 = 84 行。",
        "- 理化表征表：`08_characterization_summary.csv`，8 行，仅包含 XRD 结晶度数值和 FTIR 定性描述。",
        "- 模拟参数表：`09_simulation_manifest.csv`，固定 `n_sim = 3`、`simulation_seed = 20230140`、`z = [-1, 0, 1]`，公式为 `value = mean + z × sd`。",
        "",
        "模拟重复值由 `replicate_id = 1/2/3` 分别对应 `simulation_z = -1/0/1` 生成，因此每个处理组×指标的模拟均值与样本标准差精确等于原文汇总值。运行校验显示重建均值与 SD 均通过一致性检查；Tukey HSD 与 statsmodels 交叉校验的最大 p 值差异为 "
        f"`{results['max_tukey_crosscheck_diff']:.3e}`。",
        "",
        "详细字段与取值见 `data/data_dictionary.md` 和 `data/data_dictionary.csv`。",
        "",
        "## 三、统计方法",
        "",
        "- 对 3 个纤维素酶活性指标和 4 个降解率指标分别执行 Levene 方差齐性检验（`center=mean`）。",
        "- 随后执行单因素方差分析（one-way ANOVA），显著性水平 `α = 0.05`。",
        "- 主事后检验采用 Tukey HSD；由于原文未说明具体事后检验方法，额外补充 LSD 和 Duncan 作为敏感性说明。",
        "- 小写字母分组由各组两两比较结果生成；比较不同方法与原文分组是否一致时，按“组间是否共享至少一个字母”比较分组结构，以避免字母排序差异造成误判。",
        "",
        "## 四、统计检验结果",
        "",
        "下表列出 Levene 检验和单因素方差分析结果。所有检验均基于 `n = 3` 的模拟重复数据。",
        "",
    ])
    test_rows = []
    for analysis_id in tests["analysis_id"].drop_duplicates():
        sub = tests[tests["analysis_id"] == analysis_id]
        le = sub[sub["test_name"] == "levene"].iloc[0]
        an = sub[sub["test_name"] == "one_way_anova"].iloc[0]
        dataset_label = "酶活" if le["dataset_type"] == "enzyme_activity" else "降解率"
        response_label = ENZYME_LABELS.get(le["response"], COMPONENT_LABELS.get(le["response"], le["response"]))
        homogeneity = "齐性" if le["significant"] == "false" else "不齐"
        test_rows.append([
            dataset_label, response_label, fmt_num(le["statistic"]), f"({le['df1']}, {le['df2']})",
            fmt_p(float(le["p_value"])), homogeneity, fmt_num(an["statistic"]),
            f"({an['df1']}, {an['df2']})", fmt_p(float(an["p_value"])),
            "显著" if an["significant"] == "true" else "不显著",
        ])
    lines.extend(md_table(
        ["数据集", "指标", "Levene W", "df", "Levene p", "方差齐性", "ANOVA F", "df", "ANOVA p", "ANOVA 结论"],
        test_rows,
    ))
    lines.append("")

    lines.extend([
        "### 方法一致性概览",
        "",
        "下表比较 Tukey HSD、LSD、Duncan 三种方法与原文小写字母分组结构是否一致。",
        "",
    ])
    cld_rows = []
    for (dataset_type, response), sub in cld_summary.groupby(["dataset_type", "response"], sort=False):
        dataset_label = "酶活" if dataset_type == "enzyme_activity" else "降解率"
        response_label = ENZYME_LABELS.get(response, COMPONENT_LABELS.get(response, response))
        row = [dataset_label, response_label]
        for method in ["tukey_hsd", "lsd", "duncan"]:
            m = sub[sub["method"] == method].iloc[0]
            ok = "匹配" if m["matches_paper_partition"] == "true" else "不匹配"
            row.append(f"{ok}（{m['n_mismatched_pairs']}）")
        cld_rows.append(row)
    lines.extend(md_table(["数据集", "指标", "Tukey HSD", "LSD", "Duncan"], cld_rows))
    lines.append("")
    mismatches = cld_summary[cld_summary["matches_paper_partition"] == "false"]
    if len(mismatches) > 0:
        lines.extend([
            "存在分组结构不一致的检验如下：",
            "",
        ])
        mismatch_rows = []
        for _, m in mismatches.iterrows():
            dataset_label = "酶活" if m["dataset_type"] == "enzyme_activity" else "降解率"
            response_label = ENZYME_LABELS.get(m["response"], COMPONENT_LABELS.get(m["response"], m["response"]))
            mismatch_rows.append([
                dataset_label, response_label, m["method"], m["n_mismatched_pairs"],
                m["mismatched_pairs"],
            ])
        lines.extend(md_table(["数据集", "指标", "方法", "不匹配对数", "不匹配组对"], mismatch_rows))
    else:
        lines.append("三种事后检验方法的分组结构均与原文一致。")
    lines.extend([
        "",
        "## 五、图 2 复现结果",
        "",
        "图 2 共 12 条处理组×酶活记录。原文正文明确给出 3 个最大值，其余均值和 SD 由图 2 柱高及误差线估算。下表对比原文与复现的均值、SD 和分组字母。",
        "",
    ])
    enzyme_cmp = comparison[comparison["dataset_type"] == "enzyme_activity"]
    enzyme_rows = []
    for _, row in enzyme_cmp.iterrows():
        enzyme_rows.append([
            SPECIES_LABELS_SHORT.get(row["treatment_code"], row["treatment_code"]),
            ENZYME_LABELS[row["response"]],
            fmt_mean_sd(row["paper_mean"], row["paper_sd"]),
            fmt_mean_sd(row["reproduced_mean"], row["reproduced_sd"]),
            row["paper_sig_group"], row["tukey_hsd_cld"], row["lsd_cld"], row["duncan_cld"],
        ])
    lines.extend(md_table(
        ["真菌", "酶", "原文均值 ± SD", "复现均值 ± SD", "原文字母", "Tukey", "LSD", "Duncan"],
        enzyme_rows,
    ))
    lines.extend([
        "",
        f"![图 2 复现](../results/{fig2_path.name})",
        "",
        f"图 2 复现（模拟数据；Tukey HSD 字母）。{disclaimer}",
        "",
        "## 六、表 2 复现结果",
        "",
        "表 2 的 28 条均值、SD 和原文小写字母均逐项提取；模拟重复值重建后，汇总均值与 SD 与原文完全一致（由构造方式保证）。",
        "",
    ])
    table2_rows = []
    for _, row in table2_reproduction.iterrows():
        table2_rows.append([
            row["treatment_code"], COMPONENT_LABELS[row["component"]],
            fmt_mean_sd(row["paper_mean"], row["paper_sd"]),
            fmt_mean_sd(row["reproduced_mean"], row["reproduced_sd"]),
            row["paper_sig_group"], row["tukey_hsd_cld"], row["lsd_cld"], row["duncan_cld"],
        ])
    lines.extend(md_table(
        ["处理组", "指标", "原文均值 ± SD", "复现均值 ± SD", "原文字母", "Tukey", "LSD", "Duncan"],
        table2_rows,
    ))
    lines.extend([
        "",
        f"![表 2 复现可视化](../results/{table2_fig_path.name})",
        "",
        f"表 2 复现可视化（模拟数据；Tukey HSD 字母；辅助图，并非原文图型）。{disclaimer}",
        "",
    ])

    lines.extend([
        "## 七、图 4、图 5 与定性结果",
        "",
        "按要求，图 4 和图 5 不做曲线数字化复现，仅保留 XRD 结晶度数值和 FTIR/XRD 定性描述。",
        "",
    ])
    char = tables["08_characterization_summary.csv"]
    char_rows = []
    for _, row in char.iterrows():
        value_text = NA
        if row["value_numeric"] != NA:
            value_text = fmt_num(float(row["value_numeric"]))
            if row["unit"] == "percent":
                value_text = f"{value_text}%"
            elif row["unit"] == "cm^-1":
                value_text = f"{value_text} cm⁻¹"
        char_rows.append([
            row["method"], row["sample_state"], row["metric"], value_text,
            row["qualitative_finding"], row["notes"],
        ])
    lines.extend(md_table(["方法", "状态", "指标", "数值", "定性描述", "备注"], char_rows))
    lines.extend([
        "",
        "- 图 1：4 株阳性菌株的菌落与刚果红透明圈形态；仅作为菌株编号和筛选依据。",
        "- 图 3：3 个拮抗组合（A–C）与 3 个兼容组合（D–F）；兼容组合进入表 2 降解试验。",
        "- 图 6：SEM 显示降解后秸秆表面由紧密光滑变为粗糙、崩解、蓬松并出现孔隙和碎片；不构造定量数据。",
        "",
        "## 八、讨论与局限性",
        "",
        "- 复现均值和 SD 与原文一致是由模拟构造公式 `value = mean + z × sd` 保证的，因此不能视为对原始重复观测值的独立验证；本复现主要用于验证统计流程、绘图流程和分组比较流程。",
        "- 图 2 有 9 个均值及全部 12 个 SD 来自图像数字化估计，存在读数误差；原文未说明误差线是 SD 还是 SE，本复现按 SD 处理。",
        "- 原文未报告重复数 `n`，本复现统一假设 `n_sim = 3`；重复数改变可能影响方差齐性、ANOVA 和事后检验结果。",
        "- 原文仅说明使用 SPSS 29 进行方差齐性检验与显著性分析，未明确具体 ANOVA 形式和事后检验方法；因此 Tukey HSD 为主分析，LSD 和 Duncan 仅作为敏感性说明。",
        "- 表 2 未列出未接种空白对照；本复现不补造空白对照数据。",
        "- 中文摘要和正文的 XRD 结晶度为 32.53%，英文摘要为 32.52%；本报告采用 32.53%，并保留差异说明。",
        "- 所有使用模拟数据的图和本报告均带有规定的模拟数据声明。",
        "",
        "## 九、复现步骤与输出文件",
        "",
        "在项目根目录依次运行：",
        "",
        "```powershell",
        "python analysis/generate_data.py",
        "python analysis/run_reproduction.py",
        "```",
        "",
        "主要输出文件：",
        "",
        "- `data/01_strain_metadata.csv` ～ `data/09_simulation_manifest.csv`：9 个数据表。",
        "- `data/data_dictionary.md`、`data/data_dictionary.csv`：中文数据字典。",
        "- `results/descriptive_statistics.csv`：描述性统计。",
        "- `results/statistical_tests.csv`：Levene 检验和单因素方差分析结果。",
        "- `results/posthoc_tukey_hsd.csv`、`results/posthoc_lsd_sensitivity.csv`、`results/posthoc_duncan_sensitivity.csv`：事后比较结果。",
        "- `results/cld_reproduction.csv`、`results/cld_method_summary.csv`：小写字母分组及方法一致性对照。",
        "- `results/reproduction_comparison.csv`：原文值与复现值的逐项比较。",
        "- `results/table2_degradation_reproduction.csv`：表 2 复现表。",
        "- `results/fig2_enzyme_activity_reproduced.png`：图 2 复现柱状图。",
        "- `results/table2_degradation_reproduced.png`：表 2 辅助可视化图。",
        "",
        "> **模拟数据声明**：",
        ">",
        f"> {disclaimer}",
        "",
    ])
    report_path.write_text("\n".join(lines), encoding="utf-8")

def main() -> None:
    tables = load_tables()
    validate_inputs(tables)
    disclaimer = tables["09_simulation_manifest.csv"].iloc[0]["required_disclaimer"]
    results = run_analysis(tables)
    comparison = build_reproduction_comparison(tables, results["cld_reproduction"])
    table2_reproduction = build_table2_reproduction(comparison)

    results["descriptive"].to_csv(RESULTS_DIR / "descriptive_statistics.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    results["tests"].to_csv(RESULTS_DIR / "statistical_tests.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    results["posthoc"]["tukey_hsd"].to_csv(RESULTS_DIR / "posthoc_tukey_hsd.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    results["posthoc"]["lsd"].to_csv(RESULTS_DIR / "posthoc_lsd_sensitivity.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    results["posthoc"]["duncan"].to_csv(RESULTS_DIR / "posthoc_duncan_sensitivity.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    results["cld_reproduction"].to_csv(RESULTS_DIR / "cld_reproduction.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    results["cld_summary"].to_csv(RESULTS_DIR / "cld_method_summary.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    comparison.to_csv(RESULTS_DIR / "reproduction_comparison.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    table2_reproduction.to_csv(RESULTS_DIR / "table2_degradation_reproduction.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")

    fig2_path = RESULTS_DIR / "fig2_enzyme_activity_reproduced.png"
    table2_fig_path = RESULTS_DIR / "table2_degradation_reproduced.png"
    plot_fig2(tables["04_enzyme_activity_summary.csv"], results["cld_reproduction"], disclaimer, fig2_path)
    plot_table2_summary(tables["06_degradation_summary.csv"], results["cld_reproduction"], disclaimer, table2_fig_path)

    report_path = REPORTS_DIR / "reproduction_report.md"
    write_report(tables, results, comparison, table2_reproduction, disclaimer, fig2_path, table2_fig_path, report_path)

    print("Reproduction analysis completed.")
    print(f"Figures: {fig2_path.name}, {table2_fig_path.name}")
    print(f"Report: {report_path}")
    print(f"Tukey HSD cross-check max p difference: {results['max_tukey_crosscheck_diff']:.3e}")


if __name__ == "__main__":
    main()
