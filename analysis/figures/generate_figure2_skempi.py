#!/usr/bin/env python3
"""
Reproduces Figure 2 (SKEMPI v2 validation, panels A-D) from the manuscript.

Reads the published evaluation parquets in ../skempi_validation/ and writes
Figure2_SKEMPIv2.svg, printing the key numbers (ROC-AUCs, ablation table) that
appear in the manuscript's Results section so they can be checked directly
against the text.

Usage:
    python generate_figure2_skempi.py [--skempi-dir DIR] [--out DIR]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.metrics import roc_curve, auc, roc_auc_score, average_precision_score

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_SKEMPI_DIR = SCRIPT_DIR.parent / "skempi_validation"

sns.set_theme(context="talk", style="whitegrid")
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["axes.titleweight"] = "bold"


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(-0.12, 1.08, label, transform=ax.transAxes,
            fontsize=16, fontweight="bold", va="top", ha="left")


def safe_auc(y: np.ndarray, score: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    if np.unique(y).size < 2:
        return float("nan")
    return float(roc_auc_score(y, np.asarray(score).astype(float)))


def safe_ap(y: np.ndarray, score: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    if np.unique(y).size < 2:
        return float("nan")
    return float(average_precision_score(y, np.asarray(score).astype(float)))


def compute_clean_labels(df: pd.DataFrame) -> pd.DataFrame:
    """y_clean = 1 for ddG >= 2.0, 0 for |ddG| <= 0.5; drop the intermediate band."""
    out = df.copy()
    ddg = out["ddG_kcal"].astype(float)
    is_pos = ddg >= 2.0
    is_neg = ddg.abs() <= 0.5
    keep = is_pos | is_neg
    out = out.loc[keep].copy()
    out["y_clean"] = is_pos.loc[keep].astype(int).values
    return out


def get_bridge_score(df: pd.DataFrame) -> pd.Series:
    return df["indirect_inner_nis"].fillna(0).astype(float) + df["indirect_outer_nis"].fillna(0).astype(float)


def make_figure2(skempi_dir: Path, outdir: Path) -> None:
    parquet = skempi_dir / "skempi_v2_horipy_eval.parquet"
    indirect_parquet = skempi_dir / "skempi_v2_horipy_eval_indirect.parquet"

    df = pd.read_parquet(parquet)
    valid = df.loc[df.get("join_status", "ok") == "ok"].copy()
    valid["score_total"] = valid["res_sum_nis"].fillna(0).astype(float)
    y_full = (valid["hotspot_label"].astype(int) == 1).astype(int).values
    score_full = valid["score_total"].values

    cls = compute_clean_labels(valid)
    cls["Class"] = cls["y_clean"].map({1: "Hotspot", 0: "Non-Hotspot"})

    # Panel C: early enrichment over the full ranking
    indices = np.argsort(score_full)[::-1]
    y_sorted = y_full[indices]
    total_pos = y_full.sum()
    n_all = len(y_full)
    fractions = np.array([0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.00])
    enrichments = []
    for f in fractions:
        top_k = max(1, int(n_all * f))
        precision = y_sorted[:top_k].sum() / top_k
        base_rate = total_pos / n_all
        enrichments.append(precision / base_rate if base_rate > 0 else np.nan)
    enrichments = np.array(enrichments)

    # Panel B: full-dataset ROC
    fpr, tpr, _ = roc_curve(y_full, score_full)
    roc_auc_val = auc(fpr, tpr)
    print(f"Full Dataset (N={n_all}): ROC-AUC = {roc_auc_val:.3f}")
    print(f"Top-1% enrichment: {enrichments[0]:.2f}x")

    # Panel D: Direct/Bridge ablation
    i_df = pd.read_parquet(indirect_parquet)
    i_valid = i_df.loc[i_df.get("join_status", "ok") == "ok"].copy()
    i_valid["direct_score"] = i_valid["direct_nis"].fillna(0).astype(float)
    i_valid["bridge_score"] = get_bridge_score(i_valid)
    i_valid["combined_score"] = i_valid["direct_score"] + i_valid["bridge_score"]
    i_clean = compute_clean_labels(i_valid)

    y_clean = i_clean["y_clean"].astype(int).values
    auc_clean_direct = safe_auc(y_clean, i_clean["direct_score"].values)
    auc_clean_bridge = safe_auc(y_clean, i_clean["bridge_score"].values)
    auc_clean_comb = safe_auc(y_clean, i_clean["combined_score"].values)

    i_d0 = i_clean.loc[i_clean["direct_score"] == 0].copy()
    y_d0 = i_d0["y_clean"].astype(int).values
    auc_d0_direct = safe_auc(y_d0, i_d0["direct_score"].values)
    auc_d0_bridge = safe_auc(y_d0, i_d0["bridge_score"].values)
    auc_d0_comb = safe_auc(y_d0, i_d0["combined_score"].values)

    print(f"Clean Benchmark (N={len(i_clean)}): Direct-only={auc_clean_direct:.3f}, "
          f"Bridge-only={auc_clean_bridge:.3f}, Direct+Bridge={auc_clean_comb:.3f}")
    print(f"Direct=0 subset (N={len(i_d0)}): Direct-only={auc_d0_direct:.3f}, "
          f"Bridge-only={auc_d0_bridge:.3f}, Direct+Bridge={auc_d0_comb:.3f}")

    ablation = pd.DataFrame([
        ("Clean benchmark", "Direct-only", auc_clean_direct),
        ("Clean benchmark", "Bridge-only", auc_clean_bridge),
        ("Clean benchmark", "Direct+Bridge", auc_clean_comb),
        ("Direct=0 subset", "Direct-only", auc_d0_direct),
        ("Direct=0 subset", "Bridge-only", auc_d0_bridge),
        ("Direct=0 subset", "Direct+Bridge", auc_d0_comb),
    ], columns=["Subset", "Model", "ROC_AUC"])

    # ---- Plot ----
    fig = plt.figure(figsize=(14, 10), constrained_layout=True)
    gs = fig.add_gridspec(2, 2)

    axA = fig.add_subplot(gs[0, 0])
    sns.violinplot(data=cls, x="Class", y="score_total", inner="quartile", cut=0, ax=axA)
    axA.set_title("NIS Distribution (Clean Benchmark)")
    axA.set_xlabel("")
    axA.set_ylabel("Sum NIS Score")
    add_panel_label(axA, "A")

    axB = fig.add_subplot(gs[0, 1])
    axB.plot(fpr, tpr, lw=2, label=f"Full dataset AUC = {roc_auc_val:.3f}")
    axB.plot([0, 1], [0, 1], ls="--", lw=1.5, label="Random")
    axB.set_title("Hotspot Classification ROC (SKEMPI v2)", pad=12)
    axB.set_xlabel("False Positive Rate")
    axB.set_ylabel("True Positive Rate")
    axB.legend(loc="lower right", frameon=True)
    add_panel_label(axB, "B")

    axC = fig.add_subplot(gs[1, 0])
    axC.plot(fractions * 100.0, enrichments, marker="o", lw=2)
    axC.set_title("Early Enrichment (SKEMPI v2)")
    axC.set_xlabel("Top % of Predictions")
    axC.set_ylabel("Enrichment Factor (over random)")
    axC.annotate(f"{enrichments[0]:.2f}x at 1%", xy=(fractions[0] * 100.0, enrichments[0]),
                 xytext=(fractions[0] * 100.0 + 8, enrichments[0]),
                 arrowprops=dict(arrowstyle="->", lw=1.2), fontsize=12)
    add_panel_label(axC, "C")

    axD = fig.add_subplot(gs[1, 1])
    sns.barplot(data=ablation, x="Subset", y="ROC_AUC", hue="Model", ax=axD)
    axD.set_ylim(0.0, 1.0)
    axD.set_title("Bridge Adds Signal When Direct=0 (Ablation)")
    axD.set_xlabel("")
    axD.set_ylabel("ROC-AUC")
    for container in axD.containers:
        axD.bar_label(container, fmt="%.2f", padding=3, fontsize=10)
    sns.move_legend(axD, "lower center", bbox_to_anchor=(0.5, 0), ncol=3,
                     title=None, frameon=True, fontsize="small")
    add_panel_label(axD, "D")

    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / "Figure2_SKEMPIv2.svg"
    fig.savefig(outpath, format="svg", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {outpath}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skempi-dir", type=Path, default=DEFAULT_SKEMPI_DIR,
                         help="Directory containing skempi_v2_horipy_eval(.parquet|_indirect.parquet)")
    parser.add_argument("--out", type=Path, default=SCRIPT_DIR,
                         help="Output directory for the SVG")
    args = parser.parse_args()
    make_figure2(args.skempi_dir, args.out)


if __name__ == "__main__":
    main()
