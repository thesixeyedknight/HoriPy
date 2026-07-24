import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
import os

# ================= CONFIGURATION =================
# All paths relative to this script's own directory (analysis/titan_hr/).
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# INPUTS
PHYSICS_CSV = os.path.join(SCRIPT_DIR, "titan_hr_run", "titan_deep_features.csv")
KBP_CSV = os.path.join(SCRIPT_DIR, "titan_hr_run", "kbp_violation_analysis.csv")

# OUTPUTS
OUTPUT_DIR = os.path.join(SCRIPT_DIR, "titan_hr_run", "final_analysis_output")
STATS_REPORT_FILE = os.path.join(OUTPUT_DIR, "statistical_report.txt")
os.makedirs(OUTPUT_DIR, exist_ok=True)

# *** CLASH FILTER ***
# Any structure with Mean Residue Energy > 50.0 kcal/mol is considered a steric clash (garbage)
MAX_VALID_ENERGY = 50.0 

# METRICS
METRICS = {
    'phys_per_res_residue': {'label': 'Phys Energy/Res (Residue Sum)', 'direction': 'min'},
    'sasa_ratio':        {'label': 'Hydrophobic Exposure Ratio',  'direction': 'min'},
    'specificity_ratio': {'label': 'Specificity (Polar/VdW)',     'direction': 'max'},
    'hbond_angle_mean':  {'label': 'Mean H-Bond Angle',           'direction': 'max'},
    'viol_frac_5.0':     {'label': 'KBP Violations (> 5.0)',      'direction': 'min'},
    'viol_frac_3.0':     {'label': 'KBP Violations (> 3.0)',      'direction': 'min'},
    'viol_frac_0.0':     {'label': 'KBP Violations (> 0.0)',      'direction': 'min'},
    'viol_frac_neg1.5':  {'label': 'KBP > -1.5 (Sub-optimal)',    'direction': 'min'},
    'viol_frac_neg2.0':  {'label': 'KBP > -2.0 (Sub-optimal)',    'direction': 'min'},
}
# =================================================

def calculate_auc(y_true, y_score, direction):
    if direction == 'min':
        return roc_auc_score(y_true, -y_score)
    return roc_auc_score(y_true, y_score)

def interpret_effect_size(auc):
    # Handle inverted AUC (if < 0.5, it means the metric predicts the opposite of expectation)
    # But usually we just report magnitude
    if auc < 0.5: 
        # For reporting, we might flag this, but for now standard interpretation
        pass
    if auc < 0.6: return "Negligible"
    if auc < 0.7: return "Small"
    if auc < 0.8: return "Medium"
    if auc < 0.9: return "Large"
    return "Very Large"

def main():
    print("--- Starting Comprehensive Analysis v4 (With Clash Filtering) ---")
    
    try:
        df_phys = pd.read_csv(PHYSICS_CSV)
        df_kbp = pd.read_csv(KBP_CSV)
        
        print(f"Loaded Physics V3: {len(df_phys)} rows")
        
        # --- CLASH FILTERING ---
        e_col = 'phys_per_res_residue'
        initial_count = len(df_phys)
        
        # Identify clashes
        clashes = df_phys[df_phys[e_col] > MAX_VALID_ENERGY]
        
        # Filter DataFrame
        df_phys = df_phys[df_phys[e_col] <= MAX_VALID_ENERGY]
        
        dropped_count = initial_count - len(df_phys)
        print(f"\n[FILTER APPLIED] Removed {dropped_count} structures with Energy > {MAX_VALID_ENERGY}")
        print(f"Remaining Valid Structures: {len(df_phys)}")
        # -----------------------

        merged_df = pd.merge(
            df_phys, 
            df_kbp, 
            on=['protein_base_id', 'decoy_index'],
            how='inner',
            suffixes=('', '_kbp_dup')
        )
        merged_df = merged_df.loc[:, ~merged_df.columns.str.endswith('_kbp_dup')]
        
        if 'is_native' not in merged_df.columns and 'is_native_x' in merged_df.columns:
             merged_df['is_native'] = merged_df['is_native_x']
             
        # CRITICAL FIX: RMSD in CSV is scaled by 100.0
        merged_df['rmsd'] = merged_df['rmsd'] / 100.0

        print(f"Merged Dataset: {len(merged_df)} rows")
        
    except Exception as e:
        print(f"CRITICAL ERROR: Could not load or merge CSVs. {e}")
        return

    valid_metrics = [m for m in METRICS.keys() if m in merged_df.columns]
    merged_df = merged_df.dropna(subset=valid_metrics + ['rmsd'])
    merged_df['Type'] = merged_df['is_native'].map({1: 'Native', 0: 'Decoy'})
    
    with open(STATS_REPORT_FILE, 'w') as f:
        header = f"{'Metric':<30} | {'MW-U p-val':<10} | {'AUC':<6} | {'Effect':<10} | {'Spearman (vs RMSD)':<20}\n"
        separator = "-" * 95 + "\n"
        
        print(header.strip())
        f.write("TITAN HR ANALYSIS REPORT V4 (Outliers Filtered)\n")
        f.write(f"Filter: Removed structures with Phys Energy > {MAX_VALID_ENERGY}\n")
        f.write("===============================================\n\n")
        f.write(header)
        f.write(separator)

        for metric in valid_metrics:
            meta = METRICS[metric]
            
            native_vals = merged_df[merged_df['is_native'] == 1][metric]
            decoy_vals = merged_df[merged_df['is_native'] == 0][metric]
            
            try:
                stat, p_val = mannwhitneyu(native_vals, decoy_vals, alternative='two-sided')
            except ValueError: p_val = 1.0 
                
            try:
                auc = calculate_auc(merged_df['is_native'], merged_df[metric], meta['direction'])
                effect = interpret_effect_size(auc)
            except:
                auc = 0.5; effect = "Error"
                
            corr, corr_p = spearmanr(merged_df[metric], merged_df['rmsd'])
            
            row_str = f"{meta['label']:<30} | {p_val:.1e}   | {auc:.2f}   | {effect:<10} | {corr:.3f} (p={corr_p:.1e})\n"
            print(row_str.strip())
            f.write(row_str)
            
            # --- Visualizations ---
            safe_metric_name = metric.replace('.', 'p').replace('-', 'neg')

            # Plot A: Violin
            plt.figure(figsize=(8, 6))
            sns.violinplot(
                data=merged_df, 
                x='Type', 
                y=metric, 
                hue='Type',
                legend=False,
                palette="muted", 
                inner="quartile"
            )
            plt.title(f"Distribution: {meta['label']}")
            plt.ylabel(meta['label'])
            plt.autoscale(enable=True, axis='y') 
            plt.tight_layout()
            plt.savefig(f"{OUTPUT_DIR}/violin_{safe_metric_name}.png")
            plt.close()
            
            # Plot B: Scatter
            plt.figure(figsize=(8, 6))
            sns.scatterplot(
                data=merged_df[merged_df['is_native']==0], 
                x='rmsd', y=metric, alpha=0.4, color='gray', label='Decoy', s=20, linewidth=0
            )
            sns.scatterplot(
                data=merged_df[merged_df['is_native']==1], 
                x='rmsd', y=metric, color='red', marker='*', s=200, label='Native', edgecolor='black', zorder=10
            )
            plt.title(f"{meta['label']} vs RMSD\nCorrelation: {corr:.2f}")
            plt.xlabel(r"RMSD ($\AA$)")
            plt.ylabel(meta['label'])
            plt.autoscale(enable=True)
            plt.legend()
            plt.tight_layout()
            plt.savefig(f"{OUTPUT_DIR}/scatter_{safe_metric_name}.png")
            plt.close()

    print(f"\nAnalysis complete. Report saved to: {STATS_REPORT_FILE}")

if __name__ == "__main__":
    main()