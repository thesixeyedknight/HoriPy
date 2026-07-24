#!/usr/bin/env python3
"""
Reproduces Figure 3 (Titan HR native-vs-decoy discrimination, panels A-D) from
the manuscript.

Reads the published CSVs in ../titan_hr/titan_hr_run/ and writes
Figure3_TitanHR.svg, printing the Mann-Whitney p-values and ROC-AUCs that
appear in the manuscript's Results section so they can be checked directly
against the text.

Usage:
    python generate_figure3_titan.py [--titan-dir DIR] [--out DIR]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_TITAN_DIR = SCRIPT_DIR.parent / "titan_hr" / "titan_hr_run"

sns.set_theme(context="talk", style="whitegrid")
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["axes.titleweight"] = "bold"

MAX_VALID_ENERGY = 50.0
PHYS_COL = "phys_per_res_residue"


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(-0.12, 1.08, label, transform=ax.transAxes,
            fontsize=16, fontweight="bold", va="top", ha="left")


def safe_auc(y: np.ndarray, score: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    if np.unique(y).size < 2:
        return float("nan")
    return float(roc_auc_score(y, np.asarray(score).astype(float)))


def make_figure3(titan_dir: Path, outdir: Path) -> None:
    df_phys = pd.read_csv(titan_dir / "titan_deep_features.csv")
    df_kbp = pd.read_csv(titan_dir / "kbp_violation_analysis.csv")

    merged = pd.merge(df_phys, df_kbp, on=["protein_base_id", "decoy_index"],
                       how="inner", suffixes=("", "_kbpdup"))
    merged = merged.loc[:, ~merged.columns.str.endswith("_kbpdup")].copy()

    if "is_native" not in merged.columns and "is_native_x" in merged.columns:
        merged["is_native"] = merged["is_native_x"]

    merged["rmsd"] = merged["rmsd"].astype(float) / 100.0
    merged["Type"] = merged["is_native"].map({1: "Native", 0: "Decoy"})
    merged = merged.loc[merged[PHYS_COL].astype(float) <= MAX_VALID_ENERGY].copy()

    def mw_p(metric: str) -> str:
        nat = merged.loc[merged["is_native"] == 1, metric].dropna().astype(float)
        dec = merged.loc[merged["is_native"] == 0, metric].dropna().astype(float)
        _, p = mannwhitneyu(nat, dec, alternative="two-sided")
        return "p < 1e-100" if p < 1e-100 else f"p = {p:.2e}"

    y = merged["is_native"].astype(int).values
    auc_phys = safe_auc(y, -merged[PHYS_COL].astype(float).values)
    auc_v3 = safe_auc(y, -merged["viol_frac_3.0"].astype(float).values)
    auc_vn = safe_auc(y, merged["viol_frac_neg1.5"].astype(float).values)
    corr, _ = spearmanr(merged[PHYS_COL].astype(float), merged["rmsd"].astype(float), nan_policy="omit")

    print(f"N = {len(merged)} (native = {(y == 1).sum()}, decoy = {(y == 0).sum()})")
    print(f"Phys energy/residue: {mw_p(PHYS_COL)}; ROC-AUC = {auc_phys:.3f}")
    print(f"KBP severe violations (U > 3.0): {mw_p('viol_frac_3.0')}; ROC-AUC = {auc_v3:.3f}")
    print(f"KBP sub-optimal counts (U > -1.5): {mw_p('viol_frac_neg1.5')}; ROC-AUC = {auc_vn:.3f}")
    print(f"Phys energy/residue vs RMSD: Spearman rho = {corr:.2f}")

    my_pal = {"Native": "orange", "Decoy": "grey"}
    fig = plt.figure(figsize=(14, 11))
    gs = fig.add_gridspec(2, 2)
    plt.subplots_adjust(wspace=0.3, hspace=0.35, left=0.1, right=0.95, top=0.92, bottom=0.08)

    axA = fig.add_subplot(gs[0, 0])
    sns.violinplot(data=merged, x="Type", y=PHYS_COL, hue="Type", inner="quartile", cut=0, ax=axA,
                   palette=my_pal, legend=False)
    axA.set_title(f"Physicochemical Energy/Residue\n({mw_p(PHYS_COL)}; ROC-AUC={auc_phys:.3f})")
    axA.set_xlabel("")
    axA.set_ylabel("Phys Energy / Residue")
    add_panel_label(axA, "A")

    axB = fig.add_subplot(gs[0, 1])
    sns.violinplot(data=merged, x="Type", y="viol_frac_3.0", hue="Type", inner="quartile", cut=0, ax=axB,
                   palette=my_pal, legend=False)
    axB.set_title(f"KBP Severe Violations (U > 3.0)\n({mw_p('viol_frac_3.0')}; ROC-AUC={auc_v3:.3f})")
    axB.set_xlabel("")
    axB.set_ylabel("Fraction of Interactions")
    add_panel_label(axB, "B")

    axC = fig.add_subplot(gs[1, 0])
    sns.violinplot(data=merged, x="Type", y="viol_frac_neg1.5", hue="Type", inner="quartile", cut=0, ax=axC,
                   palette=my_pal, legend=False)
    axC.set_title(f"KBP Sub-optimal Counts (U > -1.5)\n({mw_p('viol_frac_neg1.5')}; ROC-AUC={auc_vn:.3f})")
    axC.set_xlabel("")
    axC.set_ylabel("Fraction of Interactions")
    add_panel_label(axC, "C")

    axD = fig.add_subplot(gs[1, 1])
    dec = merged.loc[merged["is_native"] == 0]
    nat = merged.loc[merged["is_native"] == 1]
    axD.scatter(dec["rmsd"].astype(float), dec[PHYS_COL].astype(float),
                s=18, alpha=0.35, linewidths=0, label="Decoy")
    axD.scatter(nat["rmsd"].astype(float), nat[PHYS_COL].astype(float),
                s=220, marker="*", edgecolor="black", linewidths=0.8, label="Native", zorder=5)
    axD.set_title(f"Phys Energy/Residue vs RMSD\nSpearman rho = {corr:.2f}")
    axD.set_xlabel(r"RMSD ($\AA$)")
    axD.set_ylabel("Phys Energy / Residue")
    axD.legend(loc="best", frameon=True)
    add_panel_label(axD, "D")

    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / "Figure3_TitanHR.svg"
    fig.savefig(outpath, format="svg")
    plt.close(fig)
    print(f"Wrote: {outpath}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--titan-dir", type=Path, default=DEFAULT_TITAN_DIR,
                         help="Directory containing titan_deep_features.csv and kbp_violation_analysis.csv")
    parser.add_argument("--out", type=Path, default=SCRIPT_DIR,
                         help="Output directory for the SVG")
    args = parser.parse_args()
    make_figure3(args.titan_dir, args.out)


if __name__ == "__main__":
    main()
