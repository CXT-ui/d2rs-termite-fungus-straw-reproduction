#!/usr/bin/env python3
"""Statistical utilities for the D2RS reproduction pipeline."""
from __future__ import annotations

from itertools import combinations
import string
import numpy as np
import pandas as pd
from scipy import stats

ALPHA = 0.05
NA = "NA"


def _clean_groups(groups: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    cleaned: dict[str, np.ndarray] = {}
    for label, values in groups.items():
        arr = np.asarray(values, dtype=float)
        if arr.ndim != 1 or arr.size < 2:
            raise ValueError(f"Group {label} must contain at least two observations")
        if np.isnan(arr).any():
            raise ValueError(f"Group {label} contains missing values")
        cleaned[str(label)] = arr
    if len(cleaned) < 2:
        raise ValueError("At least two groups are required")
    return cleaned


def levene_test(groups: dict[str, np.ndarray], alpha: float = ALPHA) -> dict:
    g = _clean_groups(groups)
    arrays = list(g.values())
    k = len(arrays)
    n_total = sum(len(a) for a in arrays)
    statistic, p_value = stats.levene(*arrays, center="mean")
    return {
        "test_name": "levene",
        "statistic": float(statistic),
        "df1": k - 1,
        "df2": n_total - k,
        "p_value": float(p_value),
        "alpha": alpha,
        "significant": bool(p_value < alpha),
        "notes": f"Levene 方差齐性检验；center=mean；k={k}，N={n_total}",
    }


def one_way_anova(groups: dict[str, np.ndarray], alpha: float = ALPHA) -> dict:
    g = _clean_groups(groups)
    arrays = list(g.values())
    k = len(arrays)
    n_total = sum(len(a) for a in arrays)
    grand_mean = float(np.concatenate(arrays).mean())
    ss_between = float(sum(len(a) * (a.mean() - grand_mean) ** 2 for a in arrays))
    ss_within = float(sum(((a - a.mean()) ** 2).sum() for a in arrays))
    df_between = k - 1
    df_within = n_total - k
    ms_between = ss_between / df_between
    ms_within = ss_within / df_within
    f_stat = ms_between / ms_within
    p_value = float(stats.f.sf(f_stat, df_between, df_within))
    total_ss = ss_between + ss_within
    eta_squared = ss_between / total_ss if total_ss > 0 else np.nan
    return {
        "test_name": "one_way_anova",
        "statistic": float(f_stat),
        "df1": df_between,
        "df2": df_within,
        "p_value": p_value,
        "alpha": alpha,
        "significant": bool(p_value < alpha),
        "mse": float(ms_within),
        "ss_between": ss_between,
        "ss_within": ss_within,
        "eta_squared": float(eta_squared),
        "notes": f"单因素方差分析；k={k}，N={n_total}；等重复 n={n_total // k}",
    }
PAIRWISE_COLUMNS = [
    "group_1", "group_2", "mean_1", "mean_2", "mean_diff", "se", "statistic",
    "p_value", "p_adjusted", "critical_value", "alpha", "alpha_effective",
    "significant", "notes",
]


def pairwise_tukey_hsd(groups: dict[str, np.ndarray], alpha: float = ALPHA) -> pd.DataFrame:
    g = _clean_groups(groups)
    labels = list(g.keys())
    anova = one_way_anova(g, alpha=alpha)
    mse = anova["mse"]
    df_within = anova["df2"]
    k = len(labels)
    q_crit = float(stats.studentized_range.ppf(1 - alpha, k, df_within))
    rows = []
    for i, j in combinations(range(k), 2):
        g1, g2 = labels[i], labels[j]
        x1, x2 = g[g1], g[g2]
        n1, n2 = len(x1), len(x2)
        mean1, mean2 = float(x1.mean()), float(x2.mean())
        diff = mean1 - mean2
        se = float(np.sqrt(mse / 2 * (1 / n1 + 1 / n2)))
        q_stat = abs(diff) / se if se > 0 else np.nan
        p_adj = float(stats.studentized_range.sf(q_stat, k, df_within)) if se > 0 else 1.0
        critical_value = q_crit * se
        rows.append([
            g1, g2, mean1, mean2, diff, se, float(q_stat), np.nan, p_adj,
            float(critical_value), alpha, alpha, bool(p_adj < alpha),
            f"Tukey HSD；studentized_range；k={k}，df={df_within}",
        ])
    return pd.DataFrame(rows, columns=PAIRWISE_COLUMNS)


def pairwise_lsd(groups: dict[str, np.ndarray], alpha: float = ALPHA) -> pd.DataFrame:
    g = _clean_groups(groups)
    labels = list(g.keys())
    anova = one_way_anova(g, alpha=alpha)
    mse = anova["mse"]
    df_within = anova["df2"]
    k = len(labels)
    t_crit = float(stats.t.ppf(1 - alpha / 2, df_within))
    rows = []
    for i, j in combinations(range(k), 2):
        g1, g2 = labels[i], labels[j]
        x1, x2 = g[g1], g[g2]
        n1, n2 = len(x1), len(x2)
        mean1, mean2 = float(x1.mean()), float(x2.mean())
        diff = mean1 - mean2
        se = float(np.sqrt(mse * (1 / n1 + 1 / n2)))
        t_stat = abs(diff) / se if se > 0 else np.nan
        p_value = float(2 * stats.t.sf(t_stat, df_within)) if se > 0 else 1.0
        critical_value = t_crit * se
        rows.append([
            g1, g2, mean1, mean2, diff, se, float(t_stat), p_value, np.nan,
            float(critical_value), alpha, alpha, bool(p_value < alpha),
            f"LSD 敏感性分析；无多重比较校正；df={df_within}",
        ])
    return pd.DataFrame(rows, columns=PAIRWISE_COLUMNS)

def pairwise_duncan(groups: dict[str, np.ndarray], alpha: float = ALPHA) -> pd.DataFrame:
    g = _clean_groups(groups)
    labels = list(g.keys())
    means = {lab: float(g[lab].mean()) for lab in labels}
    ordered = sorted(labels, key=lambda lab: (-means[lab], labels.index(lab)))
    rank = {lab: idx + 1 for idx, lab in enumerate(ordered)}
    anova = one_way_anova(g, alpha=alpha)
    mse = anova["mse"]
    df_within = anova["df2"]
    k = len(labels)
    rows = []
    for i, j in combinations(range(k), 2):
        g1, g2 = labels[i], labels[j]
        x1, x2 = g[g1], g[g2]
        n1, n2 = len(x1), len(x2)
        mean1, mean2 = float(x1.mean()), float(x2.mean())
        diff = mean1 - mean2
        span = abs(rank[g1] - rank[g2]) + 1
        alpha_effective = 1 - (1 - alpha) ** (span - 1)
        se = float(np.sqrt(mse / 2 * (1 / n1 + 1 / n2)))
        q_stat = abs(diff) / se if se > 0 else np.nan
        q_crit = float(stats.studentized_range.ppf(1 - alpha_effective, span, df_within))
        critical_value = q_crit * se
        p_value = float(stats.studentized_range.sf(q_stat, span, df_within)) if se > 0 else 1.0
        significant = bool(p_value < alpha_effective)
        rows.append([
            g1, g2, mean1, mean2, diff, se, float(q_stat), p_value, np.nan,
            float(critical_value), alpha, float(alpha_effective), significant,
            f"Duncan 敏感性分析；span={span}；alpha_effective={alpha_effective:.6f}；df={df_within}",
        ])
    return pd.DataFrame(rows, columns=PAIRWISE_COLUMNS)


def compact_letter_display(
    group_order: list[str],
    means: dict[str, float],
    pairwise_df: pd.DataFrame,
) -> tuple[dict[str, str], list[tuple[str, ...]]]:
    significant_pairs = set()
    for _, row in pairwise_df.iterrows():
        if bool(row["significant"]):
            significant_pairs.add(frozenset((row["group_1"], row["group_2"])))
    k = len(group_order)
    cliques: list[tuple[str, ...]] = []
    for size in range(k, 0, -1):
        for subset in combinations(group_order, size):
            subset_set = set(subset)
            if any(subset_set < set(existing) for existing in cliques):
                continue
            if all(frozenset((a, b)) not in significant_pairs for a, b in combinations(subset, 2)):
                cliques.append(subset)
    cliques.sort(key=lambda c: (-max(means[x] for x in c), -len(c), tuple(group_order.index(x) for x in c)))
    letters = string.ascii_lowercase
    if len(cliques) > len(letters):
        raise ValueError("Too many compact-letter groups for lowercase letters")
    assignments = {g: [] for g in group_order}
    for idx, clique in enumerate(cliques):
        letter = letters[idx]
        for group in clique:
            assignments[group].append(letter)
    mapping = {g: "".join(sorted(values)) for g, values in assignments.items()}
    return mapping, cliques


def compare_cld_partitions(
    group_order: list[str],
    reference: dict[str, str],
    candidate: dict[str, str],
) -> tuple[bool, list[tuple[str, str]]]:
    mismatches = []
    for g1, g2 in combinations(group_order, 2):
        share_ref = bool(set(reference[g1]) & set(reference[g2]))
        share_cand = bool(set(candidate[g1]) & set(candidate[g2]))
        if share_ref != share_cand:
            mismatches.append((g1, g2))
    return len(mismatches) == 0, mismatches
