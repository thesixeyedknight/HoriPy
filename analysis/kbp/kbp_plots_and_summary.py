#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
kbp_plots_and_summary.py (v2 - Improved)

Summarize and visualize KBP outputs from:
  - kbp_results.json      (required)
  - kbp_validation.json   (required)
  - cv_results.json       (optional but recommended)

Outputs (into --outdir):
  - Per-family/dimension energy curves with observed vs. reference overlays (PNGs)
  - Pseudocount sensitivity plots (PNGs)
  - CV fold box/violin plots (PNGs) + per-fold summary CSV
  - Shuffle control plots + win-rate summaries (PNGs/CSVs)
  - Invariance and symmetry quick charts
  - Attractive-bins tables (CSV) and a compact Markdown report

Usage:
  python3 kbp_plots_and_summary.py \
	--kbp kbp_results.json \
	--validation kbp_validation.json \
	--cv cv_results.json \
	--outdir ./kbp_analysis
"""

import argparse
import json
import os
import textwrap
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # Use non-interactive backend for server safety
import matplotlib.pyplot as plt
import seaborn as sns

# =====================================================================
# Style & Configuration
# =====================================================================
# Centralize plot styling for consistency and easy changes.
SNS_STYLE = {"context": "talk", "style": "whitegrid", "palette": "deep"}
sns.set(**SNS_STYLE)

FIG_DPI = 300
ATTRACTIVE_COLOR = sns.color_palette()[0] # Matplotlib 'C0'
OBS_COLOR = sns.color_palette()[1]       # Matplotlib 'C1'
REF_COLOR = sns.color_palette()[2]       # Matplotlib 'C2'

# =====================================================================
# Helpers
# =====================================================================

FAMILIES_SCHEMA = {
	'hbond': ['distance', 'angle'],
	'pi_pi': ['distance', 'angle'],
	'cation_pi': ['distance'],
	'disulfide': ['chi_ss', 'chi1_cys1', 'chi1_cys2'],
	'salt_bridge': ['distance'],
	'vdw': ['rred'],
}

def bin_key_for(family: str, dim: str) -> str:
	if 'chi' in dim: return 'chi_edges'
	if dim == 'rred': return 'rred_edges'
	return f"{dim}_edges"

def safe_get(dic, *path, default=None):
	cur = dic
	for p in path:
		if cur is None or not isinstance(cur, dict) or p not in cur:
			return default
		cur = cur[p]
	return cur

def ensure_dir(path: str):
	os.makedirs(path, exist_ok=True)

def bin_centers(edges: np.ndarray) -> np.ndarray:
	return 0.5 * (edges[:-1] + edges[1:])

def to_df(records, columns):
	if not records:
		return pd.DataFrame(columns=columns)
	return pd.DataFrame.from_records(records, columns=columns)

def savefig(fig, path):
	"""Saves a figure with a tight layout and consistent DPI."""
	# Use a padding value in tight_layout to prevent titles from touching edges.
	#fig.tight_layout(pad=1.5)
	fig.savefig(path, dpi=FIG_DPI, bbox_inches='tight')
	plt.close(fig)

def md_heading(level, text):
	return f"\n{'#'*level} {text}\n"

# =====================================================================
# Load inputs
# =====================================================================

def load_json(path):
	if not path or not os.path.exists(path):
		print(f"Warning: File not found, skipping: {path}")
		return {}
	with open(path, "r") as f:
		return json.load(f)

# =====================================================================
# Build summaries & plots
# =====================================================================

def summarize_attractive_bins(kbp, outdir):
	"""
	Generate energy curve plots with observed/reference overlays and summarize attractive bins.
	IMPROVEMENTS:
	- Wrapped titles for readability.
	- Improved legend handling on twin-axis plots.
	- Added subplots_adjust to prevent labels being cut off on horizontal bar charts.
	- MOVED LEGEND outside the plot area and INCREASED FIGURE SIZE for clarity.
	"""
	meta_binning = safe_get(kbp, "meta", "binning", default={})
	fams = safe_get(kbp, "families", default={})
	if not fams or not meta_binning:
		return pd.DataFrame(), []

	rows, plot_paths = [], []

	for family, dims in FAMILIES_SCHEMA.items():
		famdata = fams.get(family, {})
		for dim in dims:
			U = np.array(safe_get(famdata, "U_kT", dim, default=[]), dtype=float)
			if U.size == 0: continue

			bkey = bin_key_for(family, dim)
			edges = np.array(safe_get(kbp, "meta", "binning", family, bkey, default=[]), dtype=float)
			if edges.size != (U.size + 1): continue
			centers = bin_centers(edges)

			# --- Data prep (no changes here) ---
			obs_counts = np.array(safe_get(famdata, "observed", f"{dim}_counts", default=[]), dtype=float)
			N_obs = float(safe_get(famdata, "N_obs", dim, default=np.nansum(obs_counts)))
			ref_counts = None
			if dim == "angle":
				masses = np.array(safe_get(famdata, "reference", "angle_reference_masses", default=[]), dtype=float)
				if masses.size > 0: ref_counts = masses * N_obs
			elif family == "disulfide":
				if U.size > 0: ref_counts = np.ones(U.size) * (N_obs / U.size)
			else:
				alt_ref = np.array(safe_get(famdata, "reference", f"{dim}_counts", default=[]), dtype=float)
				if alt_ref.size == U.size: ref_counts = alt_ref

			# --- Attractive bins summary (no changes here) ---
			attractive_mask = np.isfinite(U) & (U < 0)
			pct_attractive = 100.0 * float(np.sum(attractive_mask)) / float(U.size) if U.size > 0 else 0
			valid_indices = np.where(np.isfinite(U))[0]
			topN = []
			if valid_indices.size > 0:
				idx_sorted = valid_indices[np.argsort(U[valid_indices])]
				for i in idx_sorted[:10]:
					topN.append({"bin_left": edges[i], "bin_right": edges[i+1], "U_kT": float(U[i])})

			rows.append({
				"family": family, "dim": dim, "n_bins": int(U.size), "pct_attractive": pct_attractive,
				"U_min": float(np.nanmin(U)), "U_max": float(np.nanmax(U)), "N_obs": int(N_obs)
			})

			# --- Plot 1: Energy curve with distributions ---
			
			# CHANGE 1: Increased figsize from (10, 6) to (12, 7) for a larger plot
			fig, ax1 = plt.subplots(figsize=(12, 7)) 
			title = f"Potential of Mean Force (U_kT) and Distributions\nFamily: {family}, Dimension: {dim}"
			ax1.set_title(title, wrap=True, fontsize='x-large', pad=20)

			ax1.plot(centers, U, lw=2.5, color=ATTRACTIVE_COLOR, label="U_kT (Potential)")
			ax1.fill_between(centers, U, where=attractive_mask, color=ATTRACTIVE_COLOR, alpha=0.2, label="Attractive Region (U < 0)")
			ax1.set_xlabel(f"{dim} (bin center)")
			ax1.set_ylabel("Potential (U_kT)", color=ATTRACTIVE_COLOR)
			ax1.tick_params(axis='y', labelcolor=ATTRACTIVE_COLOR)
			ax1.axhline(0, color='k', linestyle='--', linewidth=1, alpha=0.5)

			ax2 = ax1.twinx()
			if obs_counts.size == U.size and np.sum(obs_counts) > 0:
				ax2.step(centers, obs_counts / np.sum(obs_counts), where="mid", color=OBS_COLOR, alpha=0.8, label="Observed PDF")
			if ref_counts is not None and ref_counts.size == U.size and np.sum(ref_counts) > 0:
				ax2.step(centers, ref_counts / np.sum(ref_counts), where="mid", color=REF_COLOR, linestyle="--", alpha=0.8, label="Reference PDF")
			
			ax2.set_ylabel("Probability Density", color=OBS_COLOR)
			ax2.tick_params(axis='y', labelcolor=OBS_COLOR)
			ax2.grid(False)

			# CHANGE 2: Move the combined legend outside the plot area
			lines, labels = ax1.get_legend_handles_labels()
			lines2, labels2 = ax2.get_legend_handles_labels()
			fig.legend(lines + lines2, labels + labels2, loc='center left', bbox_to_anchor=(1, 0.5), fontsize='small')
			
			# CHANGE 3: Adjust the subplot to make space for the legend on the right
			#plt.subplots_adjust(right=0.82) 
			
			out_path = os.path.join(outdir, f"energy_{family}_{dim}.png")
			savefig(fig, out_path)
			plot_paths.append(out_path)

			# --- Plot 2: Top attractive bins (no changes here) ---
			if topN:
				tdf = pd.DataFrame(topN)
				tdf['bin_label'] = [f"[{l:.2g}, {r:.2g})" for l, r in zip(tdf["bin_left"], tdf["bin_right"])]
				fig2, ax = plt.subplots(figsize=(8, max(4, 0.5 * len(tdf))))
				sns.barplot(data=tdf, x="U_kT", y="bin_label", ax=ax, color=ATTRACTIVE_COLOR, orient='h')
				ax.set_title(f"Top {len(tdf)} Attractive Bins\n{family} / {dim}")
				ax.set_xlabel("U_kT (more negative is more attractive)")
				ax.set_ylabel("Bin Range")
				plt.subplots_adjust(left=0.25) 
				out_path2 = os.path.join(outdir, f"top_bins_{family}_{dim}.png")
				savefig(fig2, out_path2)
				plot_paths.append(out_path2)

	df = pd.DataFrame(rows).sort_values(["family", "dim"])
	df.to_csv(os.path.join(outdir, "attractive_bins_summary.csv"), index=False)
	return df, plot_paths

def plot_pseudocount_sensitivity(validation, outdir):
	"""
	Plots pseudocount sensitivity data.
	IMPROVEMENTS:
	- Dynamically sized heatmap.
	- Rotated labels on bar chart have their margin adjusted to prevent clipping.
	"""
	sens = validation.get("pseudocount_sensitivity", {})
	if not sens: return pd.DataFrame(), []

	records = [{"pc": float(pc), "family": fam, "dim": dim, **d}
			   for pc, fams in sens.items()
			   for fam, dims in fams.items()
			   for dim, d in dims.items()]
	df = to_df(records, ["pc", "family", "dim", "spearman_order", "rms", "sign_flips"])
	if df.empty: return df, []
	
	df["famdim"] = df["family"] + ":" + df["dim"]
	paths = []

	# Heatmap of Spearman correlation
	pivot = df.pivot(index="famdim", columns="pc", values="spearman_order")
	fig, ax = plt.subplots(figsize=(10, max(4, 0.5 * len(pivot))))
	sns.heatmap(pivot, annot=True, fmt=".3f", vmin=0.9, vmax=1.0, ax=ax, cmap="viridis_r")
	ax.set_title("Pseudocount Sensitivity: Spearman Correlation (Order Stability)")
	ax.set_xlabel("Pseudocount Value")
	ax.set_ylabel("Interaction Family & Dimension")
	paths.append(os.path.join(outdir, "pseudocount_spearman_heatmap.png")); savefig(fig, paths[-1])

	# Line plot of RMS difference
	fig, ax = plt.subplots(figsize=(12, 7))
	sns.lineplot(data=df, x="pc", y="rms", hue="famdim", marker="o", ax=ax)
	ax.set_title("Pseudocount Sensitivity: RMS Difference vs. Base Potential")
	ax.set_xlabel("Pseudocount Value")
	ax.set_ylabel("RMSD (U_kT)")
	ax.legend(title="Family:Dim", bbox_to_anchor=(1.05, 1), loc='upper left')
	paths.append(os.path.join(outdir, "pseudocount_rms_lines.png")); savefig(fig, paths[-1])

	# Bar plot of sign flips
	fig, ax = plt.subplots(figsize=(10, 7))
	tmp = df.groupby("famdim", as_index=False)["sign_flips"].sum()
	sns.barplot(data=tmp, x="famdim", y="sign_flips", ax=ax)
	ax.set_title("Pseudocount Sensitivity: Total Sign Flips (Should be Zero)")
	ax.set_xlabel("Interaction Family & Dimension")
	ax.set_ylabel("Total Sign Flips")
	ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
	# CRITICAL: Adjust bottom margin for rotated labels
	plt.subplots_adjust(bottom=0.25)
	paths.append(os.path.join(outdir, "pseudocount_signflips.png")); savefig(fig, paths[-1])

	df.to_csv(os.path.join(outdir, "pseudocount_sensitivity.csv"), index=False)
	return df, paths

def plot_cv(cv, outdir):
	"""
	Plots cross-validation results.
	IMPROVEMENTS:
	- Clearer, wrapped titles.
	- Combined violin and box plots for better distribution visualization.
	"""
	if not safe_get(cv, "folds"): return pd.DataFrame(), []

	rows = [{"fold": f.get("held_out"), "pdb_id": s.get("pdb_id"), "family": fam, "dim": dim, "mean_U_obs": mu}
			for f in cv.get("folds", [])
			for s in f.get("scores", [])
			for fam, dims in s.get("means", {}).items()
			for dim, mu in dims.items()]
	df = to_df(rows, ["fold", "pdb_id", "family", "dim", "mean_U_obs"])
	if df.empty: return df, []
	
	paths = []

	# Summary CSV
	summ = df.groupby(["fold", "family", "dim"])["mean_U_obs"].agg(["median", "mean", "std", "count"])
	summ.to_csv(os.path.join(outdir, "cv_summary_by_fold.csv"))

	# Plots
	for (fam, dim), sub_df in df.groupby(["family", "dim"]):
		if sub_df.empty: continue
		fig, ax = plt.subplots(figsize=(10, 6))
		
		# Overlay violin and box plots for rich summary
		sns.violinplot(data=sub_df, x="fold", y="mean_U_obs", inner=None, color=".8", ax=ax)
		sns.boxplot(data=sub_df, x="fold", y="mean_U_obs", whis=[5,95], width=0.3, boxprops={'zorder': 2}, ax=ax, showfliers=False)
		
		ax.axhline(0.0, color="k", lw=1.5, ls="--", alpha=0.7)
		title = f"Cross-Validation: Held-out Mean Observed Energy\nFamily: {fam}, Dimension: {dim}"
		ax.set_title(title, wrap=True)
		ax.set_xlabel("Held-out Fold Index")
		ax.set_ylabel("Mean Observed Energy ⟨U⟩_obs (kT)")
		
		paths.append(os.path.join(outdir, f"cv_{fam}_{dim}.png")); savefig(fig, paths[-1])

	return df, paths

def plot_shuffles(validation, outdir):
	"""
	Plots shuffle control results.
	IMPROVEMENTS:
	- Boxplot with rotated labels has margin adjusted.
	- Scatter plot has improved limits and legend placement.
	"""
	items = validation.get("shuffle_controls", [])
	if not items: return pd.DataFrame(), [], {}

	records = []
	for it in items:
		native, shuffs = it.get("native", {}), it.get("shuffles", [])
		if not native or not shuffs: continue
		
		all_keys = set(native.keys()) | {k for s in shuffs for k in s.keys()}
		for key in sorted(all_keys):
			nat_val = native.get(key)
			sh_vals = [s.get(key) for s in shuffs if s.get(key) is not None]
			if nat_val is None or not sh_vals: continue
			
			records.append({"pdb_id": it.get("pdb_id"), "famdim": key, "native": nat_val, "shuffle_mean": np.mean(sh_vals)})

	df = to_df(records, ["pdb_id", "famdim", "native", "shuffle_mean"])
	if df.empty: return df, [], {}

	df["delta"] = df["native"] - df["shuffle_mean"]
	df["family"] = df["famdim"].str.split(":", n=1, expand=True)[0]

	win_rate = (df["delta"] < 0).mean()
	per_family_win_rate = df.groupby("family")["delta"].apply(lambda x: (x < 0).mean()).to_dict()

	df.to_csv(os.path.join(outdir, "shuffle_scores.csv"), index=False)
	
	paths = []
	
	# Histogram of deltas
	fig, ax = plt.subplots(figsize=(9, 5))
	sns.histplot(df["delta"], bins=60, kde=True, ax=ax)
	ax.axvline(0.0, color="k", lw=1.5, ls="--")
	ax.set_title(f"Shuffle Control: Native vs. Shuffled Score Delta\nOverall Win Rate: {win_rate:.1%} (left of zero is better)")
	ax.set_xlabel("Delta (Native Score − Mean Shuffled Score) [U_kT]")
	paths.append(os.path.join(outdir, "shuffle_delta_hist_overall.png")); savefig(fig, paths[-1])

	# Box plot by family
	fig, ax = plt.subplots(figsize=(10, 7))
	sns.boxplot(data=df, x="family", y="delta", showfliers=False, ax=ax)
	ax.axhline(0.0, color="k", lw=1.5, ls="--")
	ax.set_title("Shuffle Control: Score Delta by Family")
	ax.set_xlabel("Interaction Family")
	ax.set_ylabel("Delta (Native − Shuffled) [U_kT]")
	ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
	plt.subplots_adjust(bottom=0.2) # Adjust margin for labels
	paths.append(os.path.join(outdir, "shuffle_delta_by_family.png")); savefig(fig, paths[-1])

	# Paired scatter plot
	sample = df.sample(n=min(len(df), 2000), random_state=42)
	fig, ax = plt.subplots(figsize=(8, 8))
	sns.scatterplot(data=sample, x="shuffle_mean", y="native", hue="family", s=20, alpha=0.7, ax=ax, edgecolor='w', linewidth=0.5)
	lim_min = min(sample["native"].min(), sample["shuffle_mean"].min())
	lim_max = max(sample["native"].max(), sample["shuffle_mean"].max())
	ax.plot([lim_min, lim_max], [lim_min, lim_max], "k--", lw=1.5, label="y=x")
	ax.set_xlim(lim_min, lim_max); ax.set_ylim(lim_min, lim_max)
	ax.set_title("Native vs. Mean Shuffled Scores (Sampled)")
	ax.set_xlabel("Mean Shuffled Score [U_kT]")
	ax.set_ylabel("Native Score [U_kT]")
	ax.legend(title="Family")
	paths.append(os.path.join(outdir, "shuffle_native_vs_shuffmean.png")); savefig(fig, paths[-1])

	summary = {"overall_win_rate": win_rate, "per_family_win_rate": per_family_win_rate, "n_points": len(df)}
	return df, paths, summary

def small_summaries(validation, outdir):
	"""Generate small bar charts for invariance and symmetry checks."""
	paths = []
	# Invariance bar chart
	inv = validation.get("invariance", {})
	if inv:
		fig, ax = plt.subplots(figsize=(6, 4))
		val = float(inv.get("sum_abs_diffs", 0.0))
		sns.barplot(x=["Sum of Absolute Differences"], y=[val], ax=ax)
		ax.set_title("Rigid-Body Invariance Check")
		ax.set_ylabel("Count Difference")
		outp = os.path.join(outdir, "invariance_bar.png"); savefig(fig, outp); paths.append(outp)
	
	# Symmetry mismatch rate
	sym = validation.get("symmetry", {})
	if sym:
		checked = int(sym.get("checked", 0))
		mismatches = int(sym.get("mismatches", 0))
		rate = (mismatches / checked) if checked > 0 else 0
		fig, ax = plt.subplots(figsize=(6, 4))
		sns.barplot(x=["Mismatch Rate"], y=[rate*100], ax=ax)
		ax.set_ylim(0, max(1, rate * 120)) # Ensure bar is visible but scale is reasonable
		ax.set_title(f"Symmetry Check Mismatch Rate ({rate:.3%})")
		ax.set_ylabel("Mismatch Rate (%)")
		outp = os.path.join(outdir, "symmetry_rate.png"); savefig(fig, outp); paths.append(outp)
		
	return paths

# =====================================================================
# Markdown report
# =====================================================================

def write_report(outdir, kbp, validation, cv_summary, attr_df, sens_df, shuffle_summary):
	# This function is mostly about text generation and remains largely unchanged.
	# The original implementation was well-structured.
	lines = [md_heading(1, "KBP Analysis Report"), f"Generated: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n"]
	meta = safe_get(kbp, "meta", default={})
	lines.append(md_heading(2, "Versions & Metadata"))
	lines.append("| Key | Value |\n|---|---|\n")
	lines.append(f"| KBP Builder Version | {meta.get('version', 'N/A')} |\n")
	lines.append(f"| Structures Used | {meta.get('n_structures_used', 'N/A')} |\n")
	
	kl = validation.get("kl_checks", {})
	if kl:
		lines.append(md_heading(2, "KL Divergence Sign Checks"))
		lines.append("| Family | Dimension | ⟨U⟩_obs (Expected ≤ 0) | ⟨U⟩_ref (Expected ≥ 0) |\n|---|---|---:|---:|\n")
		for fam, dims in sorted(kl.items()):
			for dim, d in sorted(dims.items()):
				lines.append(f"| {fam} | {dim} | **{d.get('mean_U_obs', np.nan):.4f}** | **{d.get('mean_U_ref', np.nan):.4f}** |\n")

	if not attr_df.empty:
		lines.append(md_heading(2, "Energy Profile Summary"))
		lines.append(attr_df[["family", "dim", "n_bins", "pct_attractive", "U_min", "U_max", "N_obs"]].to_markdown(index=False))

	if shuffle_summary:
		lines.append(md_heading(2, "Shuffle Control Summary"))
		lines.append(f"- **Overall Win Rate (Native < Shuffled): {shuffle_summary.get('overall_win_rate', np.nan):.2%}** ({shuffle_summary.get('n_points', 0)} data points)\n")
		pf = shuffle_summary.get("per_family_win_rate", {})
		if pf:
			lines.append("| Family | Win Rate |\n|---|---:|\n")
			for k, v in sorted(pf.items()): lines.append(f"| {k} | {v:.2%} |\n")

	if not cv_summary.empty:
		lines.append(md_heading(2, "Cross-Validation Summary"))
		median_scores = cv_summary.groupby(["family", "dim"])['mean_U_obs'].median()
		lines.append("- Median held-out scores (`⟨U⟩_obs`) across all folds. All should be negative.\n")
		lines.append("| Family | Dimension | Median ⟨U⟩_obs |\n|---|---|---:|\n")
		for (fam, dim), val in median_scores.sort_values().items():
			lines.append(f"| {fam} | {dim} | **{val:.4f}** |\n")

	if not sens_df.empty:
		lines.append(md_heading(2, "Pseudocount Sensitivity Summary"))
		min_spearman = sens_df.groupby("famdim")["spearman_order"].min().min()
		max_flips = sens_df["sign_flips"].max()
		lines.append(f"- Minimum Spearman correlation across all tests: **{min_spearman:.4f}** (robustness of bin ranking)\n")
		lines.append(f"- Maximum sign flips across all tests: **{int(max_flips)}** (robustness of attractive/repulsive character)\n")

	inv, sym = validation.get("invariance", {}), validation.get("symmetry", {})
	if inv or sym: lines.append(md_heading(2, "Consistency Checks"))
	if inv: lines.append(f"- **Rigid-Body Invariance:** Sum of absolute differences in counts = **{inv.get('sum_abs_diffs', 0)}**\n")
	if sym: lines.append(f"- **Symmetry Mismatches:** {sym.get('mismatches', 0):,} / {sym.get('checked', 0):,} = **{sym.get('mismatch_rate', np.nan):.4%}**\n")

	with open(os.path.join(outdir, "kbp_report.md"), "w") as f: f.write("".join(lines))


# =====================================================================
# Main
# =====================================================================

def main():
	parser = argparse.ArgumentParser(description="Visualize and summarize KBP results.", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("--kbp", required=True, help="Path to kbp_results.json")
	parser.add_argument("--validation", required=True, help="Path to kbp_validation.json")
	parser.add_argument("--cv", help="Path to cv_results.json (optional)")
	parser.add_argument("--outdir", required=True, help="Output directory for plots and summaries")
	args = parser.parse_args()

	ensure_dir(args.outdir)

	print("Loading data...")
	kbp = load_json(args.kbp)
	validation = load_json(args.validation)
	cv = load_json(args.cv)

	print("Generating energy curves and bin summaries...")
	attr_df, p1 = summarize_attractive_bins(kbp, args.outdir)
	
	print("Analyzing pseudocount sensitivity...")
	sens_df, p2 = plot_pseudocount_sensitivity(validation, args.outdir)
	
	print("Analyzing cross-validation results...")
	cv_df, p3 = plot_cv(cv, args.outdir)
	
	print("Analyzing shuffle control results...")
	sh_df, p4, sh_summary = plot_shuffles(validation, args.outdir)
	
	print("Generating minor validation plots...")
	p5 = small_summaries(validation, args.outdir)
	
	print("Writing master report...")
	write_report(args.outdir, kbp, validation, cv_df, attr_df, sens_df, sh_summary)
	
	all_paths = sorted(p1 + p2 + p3 + p4 + p5)
	pd.Series(all_paths).to_csv(os.path.join(args.outdir, "generated_files_index.txt"), index=False, header=False)
	
	print(f"\n✅ Done. Analysis complete. All outputs are in: {os.path.abspath(args.outdir)}")
	print(f"Generated {len(all_paths)} plot files and a markdown summary.")

if __name__ == "__main__":
	main()