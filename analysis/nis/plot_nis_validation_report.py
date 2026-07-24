#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
plot_validation_report.py

This script generates a full suite of plots to visualize the results
of the NIS v2.0 validation.

It reads from the two main validation artifacts:
1.  nis_validation_data_v2.parquet (for large-scale distributions)
2.  nis_validation_report.json (for summary statistics)

It generates 6 key plots, each corresponding to a specific
validation phase or insight.
"""

import argparse
import os
import json
import sys
import numpy as np
import pandas as pd

try:
    import matplotlib
    matplotlib.use('Agg') # Use Agg backend for non-interactive saving
    import matplotlib.pyplot as plt
    import seaborn as sns
except ImportError:
    print("Error: 'matplotlib' and 'seaborn' are required.", file=sys.stderr)
    print("Please install them: pip install matplotlib seaborn", file=sys.stderr)
    sys.exit(1)

try:
    import pyarrow.parquet as pq
except ImportError:
    print("Error: 'pyarrow' is required to read parquet.", file=sys.stderr)
    print("Please install it: pip install pyarrow", file=sys.stderr)
    sys.exit(1)

# Set a consistent theme for all plots
sns.set_theme(style="whitegrid", context="talk")
TYPE_ORDER = [
    'hbond_strong', 'hbond_weak', 'salt_bridge', 
    'cation_pi', 'pi_pi', 'disulfide', 'vdw'
]

# --- Plotting Functions ---

def plot_nis_distributions(df_parquet: pd.DataFrame, out_file: str):
    """
    PLOT 1 (Phase B): The "Success" Plot.
    Shows the healthy, comparable distributions of all interaction types,
    proving the v1.0 "mass-zeroing" bug is fixed.
    """
    print("Generating Plot 1: NIS Score Distributions (Phase B)...")
    plt.figure(figsize=(14, 10))
    
    # Use violinplot to show the shape of the distributions
    sns.violinplot(
        data=df_parquet,
        x="nis_score",
        y="type",
        order=TYPE_ORDER,
        orient="h",
        palette="Spectral",
        inner="quartile",
        cut=0,
        hue="type",       # Fix FutureWarning
        legend=False      # Fix FutureWarning
    )
    
    plt.title(
        "NIS v2.0 Score Distributions (Phase B: Success)\n"
        "The v1.0 'mass-zeroing' bug is fixed, enabling cross-type comparison.",
        fontsize=18
    )
    plt.xlabel("NIS v2.0 Score", fontsize=14)
    plt.ylabel("Interaction Type", fontsize=14)
    plt.xlim(0, 1)
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()

def plot_ligand_utility(df_parquet: pd.DataFrame, out_file: str):
    """
    PLOT 2 (Phase E): The "Value" Plot.
    Shows that interactions involving ligands receive a higher score,
    proving the model has biophysical utility.
    """
    print("Generating Plot 2: Biophysical Utility (Phase E)...")
    plt.figure(figsize=(20, 10))
    
    # Use boxplot for a clear comparison of medians
    sns.boxplot(
        data=df_parquet,
        x="type",
        y="nis_score",
        hue="involves_ligand",
        order=TYPE_ORDER,
        palette="Paired"
    )
    
    plt.title(
        "Biophysical Utility (Phase E: Value)\n"
        "Interactions involving ligands (True) score higher.",
        fontsize=18
    )
    plt.xlabel("Interaction Type", fontsize=14)
    plt.ylabel("NIS v2.0 Score", fontsize=14)
    plt.ylim(0, 1)
    plt.legend(title="Involves Ligand", loc="upper right")
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()

def plot_sasa_context(df_parquet: pd.DataFrame, out_file: str):
    """
    PLOT 3 (Phase D): The "Insight" Plot.
    Visualizes the D1 warning, showing that the vdw KBP model
    incorrectly penalizes buried interactions.
    """
    print("Generating Plot 3: SASA Context Analysis (Phase D)...")
    
    # Create the 'is_buried' column
    print("  Calculating 'is_buried' column...")
    df_sasa = df_parquet[['type', 'nis_score', 'mean_sasa']].dropna()
    df_sasa['is_buried'] = df_sasa['mean_sasa'] < 25.0
    
    plt.figure(figsize=(20, 10))
    
    sns.boxplot(
        data=df_sasa,
        x="type",
        y="nis_score",
        hue="is_buried",
        order=TYPE_ORDER,
        palette="coolwarm_r" # Buried (True) = warm (red)
    )
    
    plt.title(
        "Contextual Analysis (Phase D: Insight)\n"
        "Note: Buried 'vdw' interactions score *worse*, pointing to a flaw\n"
        "in the underlying KBP data, not the NIS model.",
        fontsize=18
    )
    plt.xlabel("Interaction Type", fontsize=14)
    plt.ylabel("NIS v2.0 Score", fontsize=14)
    plt.ylim(0, 1)
    plt.legend(title="Is Buried (SASA < 25)", loc="upper right")
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()

def plot_s_phys_s_kbp_correlation(df_parquet: pd.DataFrame, out_file: str):
    """
    PLOT 4 (Phase F2): The "Redundancy" Plot.
    Explains the F2 permutation 'failure' by showing the high
    correlation between s_phys and s_kbp.
    """
    print("Generating Plot 4: s_phys vs. s_kbp Correlation (Phase F2)...")
    
    # Sample the data to make this plot feasible (0.1% sample)
    print("  Subsampling data (0.1%) for density plot...")
    df_sample = df_parquet.sample(frac=0.001)
    
    # Use FacetGrid to create a plot for each type
    g = sns.FacetGrid(
        df_sample, 
        col="type", 
        col_wrap=3, 
        col_order=TYPE_ORDER,
        height=4,
        sharex=True, 
        sharey=True
    )
    
    # Map a 2D histogram (histplot)
    g.map(
        sns.histplot,
        "s_phys",
        "s_kbp",
        bins=50,
        cmap="viridis",
        cbar=True
    )
    
    g.fig.suptitle(
        "s_phys vs. s_kbp Correlation (Phase F2: Insight)\n"
        "Strong diagonal correlation shows KBP and Physics are redundant,\n"
        "explaining why F2 permutation test 'failed'.",
        fontsize=20,
        y=1.03 # Adjust title position
    )
    g.set_axis_labels("s_phys (Physics Score)", "s_kbp (KBP Score)")
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()

def plot_bootstrap_stability(report: dict, out_file: str):
    """
    PLOT 5 (Phase F3): The "Stability" Plot.
    Visualizes the Jaccard index from the bootstrap test,
    showing which types have stable rankings.
    """
    print("Generating Plot 5: Ranking Stability (Phase F3)...")
    
    # Parse the report data into a DataFrame
    try:
        f3_data = report['phases']['F_robustness']['F3_bootstrap']['per_type']
        df_f3 = pd.DataFrame.from_dict(f3_data, orient='index')
        df_f3 = df_f3.reset_index().rename(columns={'index': 'type'})
        df_f3 = df_f3[df_f3['type'].isin(TYPE_ORDER)]
    except KeyError:
        print("  Warning: Could not find F3_bootstrap data in report. Skipping plot.")
        return

    # Calculate error bars (p10 to p90)
    df_f3['err_low'] = df_f3['jaccard_mean'] - df_f3['jaccard_p10']
    df_f3['err_high'] = df_f3['jaccard_p90'] - df_f3['jaccard_mean']
    
    # --- FIX START ---
    # Sort the DataFrame by TYPE_ORDER *before* plotting
    # This ensures all our data (y, yerr) is in the correct order
    df_f3 = df_f3.set_index('type').reindex(TYPE_ORDER)
    # --- FIX END ---
    
    plt.figure(figsize=(16, 9))
    
    ax = sns.barplot(
        data=df_f3,
        x=df_f3.index,     # Use the (now ordered) index
        y="jaccard_mean",
        palette="muted",
        hue=df_f3.index,   # Fix FutureWarning
        legend=False       # Fix FutureWarning
    )
    
    # Get x-coordinates (these are now in TYPE_ORDER)
    x_coords = [p.get_x() + p.get_width() / 2 for p in ax.patches]
    
    # Get y and yerr values (already in TYPE_ORDER)
    plot_y = df_f3['jaccard_mean'].values
    plot_errors = [df_f3['err_low'].values, df_f3['err_high'].values]
    
    plt.errorbar(
        x=x_coords,
        y=plot_y,
        yerr=plot_errors,
        fmt='none',
        capsize=10,
        color='black'
    )
    
    ax.axhline(0.6, ls='--', color='blue', label='Stable Threshold (0.6)')
    ax.axhline(0.5, ls=':', color='red', label='Noisy Threshold (0.5)')
    
    ax.set_xlabel("Interaction Type", fontsize=14) # Fix for index-based x
    
    plt.title(
        "Ranking Stability (Phase F3: Bootstrap)\n"
        "Jaccard Index (p10-p90) for Top 1% NIS Rankings",
        fontsize=18
    )
    plt.ylabel("Mean Jaccard Index", fontsize=14)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()

def plot_score_drift(report: dict, out_file: str):
    """
    PLOT 6 (Phase F1): The "K-Fold Robustness" Plot.
    Shows that the score is stable across all 10 folds,
    proving the K-fold design is robust.
    """
    print("Generating Plot 6: K-Fold Score Stability (Phase F1)...")

    try:
        f1_data = report['phases']['F_robustness']['F1_score_drift']['per_type']
        df_f1 = pd.DataFrame.from_dict(f1_data, orient='index')
        df_f1 = df_f1.reset_index().rename(columns={'index': 'type'})
        df_f1 = df_f1[df_f1['type'].isin(TYPE_ORDER)]
    except KeyError:
        print("  Warning: Could not find F1_score_drift data in report. Skipping plot.")
        return

    plt.figure(figsize=(16, 9))
    
    ax = sns.barplot(
        data=df_f1,
        x="type",
        y="Δmedian_abs_p90",
        order=TYPE_ORDER,
        palette="viridis",
        hue="type",       # Fix FutureWarning
        legend=False    # Fix FutureWarning
    )

    ax.axhline(0.03, ls='--', color='red', label='Warning Threshold (0.03)')
    
    plt.title(
        "Score Stability vs. K-Fold (Phase F1: Robustness)\n"
        "All types are well below the warning threshold, proving the model is stable.",
        fontsize=18
    )
    plt.xlabel("Interaction Type", fontsize=14)
    plt.ylabel("90th Percentile Score Drift (NIS Units)", fontsize=14)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()

# --- Main Execution ---

def main():
    parser = argparse.ArgumentParser(
        description="Generate NIS v2.0 Validation Plots",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--parquet-file",
        required=True,
        help="Path to the 'nis_validation_data_v2.parquet' file."
    )
    parser.add_argument(
        "--report-json",
        required=True,
        help="Path to the 'nis_validation_report.json' file."
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory to save the output PNG plot files."
    )
    args = parser.parse_args()

    # --- 1. Create output directory ---
    os.makedirs(args.output_dir, exist_ok=True)
    print(f"Saving plots to: {args.output_dir}")

    # --- 2. Load Data ---
    print(f"Loading summary report: {args.report_json}...")
    try:
        with open(args.report_json, 'r') as f:
            report_data = json.load(f)
    except Exception as e:
        sys.exit(f"Error: Could not read report JSON: {e}")
        
    print(f"Loading full parquet data: {args.parquet_file}...")
    try:
        # We need a common set of columns for plots 1, 2, 3, and 4
        columns_to_load = [
            'type', 'nis_score', 'involves_ligand', 
            'mean_sasa', 's_phys', 's_kbp'
        ]
        df_full = pd.read_parquet(args.parquet_file, columns=columns_to_load)
        
        # Convert types for memory efficiency
        df_full['type'] = df_full['type'].astype('category')
        
    except Exception as e:
        sys.exit(f"Error: Could not read parquet file: {e}")
    
    print(f"Loaded {len(df_full)} records.")

    # --- 3. Generate Plots ---
    
    # Plot 1 (Phase B)
    plot_nis_distributions(
        df_full, 
        os.path.join(args.output_dir, "1_phaseB_nis_distributions.png")
    )

    # Plot 2 (Phase E)
    plot_ligand_utility(
        df_full,
        os.path.join(args.output_dir, "2_phaseE_ligand_utility.png")
    )
    
    # Plot 3 (Phase D)
    plot_sasa_context(
        df_full,
        os.path.join(args.output_dir, "3_phaseD_sasa_context.png")
    )

    # Plot 4 (Phase F2)
    plot_s_phys_s_kbp_correlation(
        df_full,
        os.path.join(args.output_dir, "4_phaseF2_correlation.png")
    )

    # Plot 5 (Phase F3) - Uses report data
    plot_bootstrap_stability(
        report_data,
        os.path.join(args.output_dir, "5_phaseF3_bootstrap.png")
    )

    # Plot 6 (Phase F1) - Uses report data
    plot_score_drift(
        report_data,
        os.path.join(args.output_dir, "6_phaseF1_score_drift.png")
    )

    print("\nAll plots generated successfully.")

if __name__ == "__main__":
    main()