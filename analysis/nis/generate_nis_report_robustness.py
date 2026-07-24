#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
generate_nis_report_robustness.py (v2.0 - CDF Model)

This is the "Robustness Reporter" (Phase F) for the HoriPy NIS v2.0
validation plan.

It loads the existing 'nis_validation_report.json' and appends
a new "F_robustness" section to it.

It performs three new analyses:
- F1: Cross-Fold Drift (Pack Drift & Score Drift)
- F2: Permutation Sanity Check
- F3: Ranking Stability (Bootstrap)

This script requires 'pandas', 'pyarrow', 'scipy', and 'numpy'.

Run example:
python scripts/generate_nis_report_robustness.py \
    --infile validation_data_v2.parquet \
    --cdf-pack-file hori/data/nis_cdf_packs_k10.json.gz \
    --outfile nis_validation_report.json \
    --bootstrap-B 100 \
    --sample-frac 0.1 \
    --progress
"""

import argparse
import json
import sys
import numpy as np
import pandas as pd
import gzip
import time
from itertools import combinations

try:
    import pyarrow.parquet as pq
    from scipy.stats import spearmanr
    from tqdm import tqdm
except ImportError:
    print("Error: 'pyarrow', 'scipy', and 'tqdm' are required.", file=sys.stderr)
    print("Please install them: pip install pyarrow scipy tqdm", file=sys.stderr)
    sys.exit(1)

# --- Type Hint Imports ---
from typing import Dict, Any, List, Set, Tuple

# --- Helper Functions ---

# Re-use the JSON encoder from the main report script
class NpEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, pd.Timestamp):
            return obj.isoformat()
        if pd.isna(obj):
            return None
        return super(NpEncoder, self).default(obj)

def warn(message: str, report_obj: dict = None, phase: str = "F_robustness"):
    """Prints a non-fatal warning and adds to report."""
    key = "warnings"
    print(f"Warning: {message}", file=sys.stderr)
    if report_obj and phase:
        if key not in report_obj['phases'][phase]:
            report_obj['phases'][phase][key] = []
        if message not in report_obj['phases'][phase][key]:
            report_obj['phases'][phase][key].append(message)

def get_p_indices(p_grid: np.ndarray) -> (int, int):
    """Finds the indices closest to p=0.25 and p=0.75."""
    p25_idx = int(np.argmin(np.abs(p_grid - 0.25)))
    p75_idx = int(np.argmin(np.abs(p_grid - 0.75)))
    return p25_idx, p75_idx

def jaccard_index(set1: set, set2: set) -> float:
    """Calculates the Jaccard Index between two sets."""
    intersection = len(set1.intersection(set2))
    union = len(set1) + len(set2) - intersection
    if union == 0:
        return 1.0 if intersection == 0 else 0.0
    return intersection / union

# --- Phase F Functions ---

def run_f1_pack_drift(cdf_data: Dict[str, Any], p_grid: np.ndarray, report: Dict[str, Any]):
    """
    Calculates F1 - Pack Drift (Wasserstein-1 and IQR drift).
    """
    print("  Running F1 - Pack Drift...")
    f1_report = {"physics": {}, "kbp": {}}
    p25_idx, p75_idx = get_p_indices(p_grid)
    
    # Get all component quantile curves { (domain, type, comp) : [q_fold_0, ..., q_fold_9] }
    component_curves = {}
    
    for fold_id_str, pack in cdf_data['cdf_packs'].items():
        for domain in ["physics", "kbp"]:
            for itype, components in pack.get(domain, {}).items():
                if domain == "physics":
                    comp = "phys" # 'physics' domain has no sub-component
                    if not components.get('valid', False): continue
                    q = np.array(components['q'], dtype=np.float32)
                    key = (domain, itype, comp)
                    if key not in component_curves: component_curves[key] = []
                    component_curves[key].append(q)
                else:
                    for comp, data in components.items():
                        if not data.get('valid', False): continue
                        q = np.array(data['q'], dtype=np.float32)
                        key = (domain, itype, comp)
                        if key not in component_curves: component_curves[key] = []
                        component_curves[key].append(q)

    # Calculate pairwise distances for each component
    for (domain, itype, comp), q_list in component_curves.items():
        if len(q_list) < cdf_data['k_folds']:
             warn(f"F1: Component {itype}/{comp} was not valid in all {cdf_data['k_folds']} folds.", report)
        
        w1_distances = []
        iqr_drifts = []
        
        iqrs = [q[p75_idx] - q[p25_idx] for q in q_list]
        
        for (q_f, q_g), (iqr_f, iqr_g) in zip(combinations(q_list, 2), combinations(iqrs, 2)):
            # W1 ≈ mean absolute error (since p_grid is uniform)
            w1 = np.mean(np.abs(q_f - q_g))
            w1_distances.append(w1)
            
            iqr_drift = np.abs(iqr_f - iqr_g)
            iqr_drifts.append(iqr_drift)
            
        if not w1_distances:
            continue # Not enough data

        global_iqr = np.mean(iqrs)
        iqr_drift_p90_pct = (np.quantile(iqr_drifts, 0.9) / global_iqr * 100) if global_iqr > 1e-6 else 0.0
        
        stats = {
            "W1_mean": np.mean(w1_distances),
            "W1_p90": np.quantile(w1_distances, 0.9),
            "W1_max": np.max(w1_distances),
            "IQR_drift_mean": np.mean(iqr_drifts),
            "IQR_drift_p90": np.quantile(iqr_drifts, 0.9),
            "IQR_drift_p90_pct_of_global": iqr_drift_p90_pct
        }
        
        # Add warnings based on thresholds
        if stats['W1_p90'] > 1.0: # 1.0 kJ/mol or 1.0 kT
            warn(f"F1: High Pack Drift for {itype}/{comp}. W1_p90 = {stats['W1_p90']:.2f}", report)
        if iqr_drift_p90_pct > 10.0:
            warn(f"F1: High IQR Drift for {itype}/{comp}. IQR_drift_p90_pct = {iqr_drift_p90_pct:.1f}%", report)

        # Store in report
        if domain == "physics":
            f1_report["physics"][itype] = stats
        else:
            if itype not in f1_report["kbp"]: f1_report["kbp"][itype] = {}
            f1_report["kbp"][itype][comp] = stats
            
    return f1_report

def run_f1_score_drift(df: pd.DataFrame, report: Dict[str, Any]):
    """
    Calculates F1 - Score Drift (applied NIS scores from parquet).
    """
    print("  Running F1 - Score Drift...")
    f1_report = {"per_type": {}}
    
    # Get global stats per type
    global_grp = df.groupby("type")['nis_score']
    global_median = global_grp.median().rename("global_median")
    global_iqr = (global_grp.quantile(0.75) - global_grp.quantile(0.25)).rename("global_iqr")

    # Get per-fold stats
    fold_grp = df.groupby(["type", "fold_id"])['nis_score']
    fold_median = fold_grp.median().rename("fold_median")
    fold_iqr = (fold_grp.quantile(0.75) - fold_grp.quantile(0.25)).rename("fold_iqr")

    # Combine
    stats_df = pd.concat([fold_median, fold_iqr], axis=1)
    stats_df = stats_df.join(global_median, on="type").join(global_iqr, on="type")
    
    # Calculate drifts
    stats_df['Δmedian_abs'] = (stats_df['fold_median'] - stats_df['global_median']).abs()
    stats_df['IQR_shift_abs'] = (stats_df['fold_iqr'] - stats_df['global_iqr']).abs()
    
    # Summarize per type
    summary = stats_df.groupby('type').agg(
        Δmedian_abs_mean=('Δmedian_abs', 'mean'),
        Δmedian_abs_p90=('Δmedian_abs', lambda x: x.quantile(0.9)),
        IQR_shift_mean=('IQR_shift_abs', 'mean')
    )
    
    for itype, row in summary.iterrows():
        f1_report["per_type"][itype] = row.to_dict()
        if row['Δmedian_abs_p90'] > 0.03:
            warn(f"F1: High Score Drift for {itype}. Δmedian_abs_p90 = {row['Δmedian_abs_p90']:.3f} (> 0.03)", report)
        if row['IQR_shift_mean'] > 0.05:
            warn(f"F1: High IQR Shift for {itype}. IQR_shift_mean = {row['IQR_shift_mean']:.3f} (> 0.05)", report)
            
    return f1_report

def run_f2_permutation(df: pd.DataFrame, report: Dict[str, Any], sample_frac: float, seed: int):
    """
    Calculates F2 - Permutation Sanity Check (Mode 1: Shuffle s_kbp).
    """
    print(f"  Running F2 - Permutation (sample_frac={sample_frac}, seed={seed})...")
    f2_report = {
        "seed": seed,
        "sample_frac": sample_frac,
        "per_type": {}
    }
    rng = np.random.default_rng(seed)
    
    # We need the original enrichment from Phase E
    try:
        orig_e1 = report['phases']['E_utility']['E1_median_nis_by_ligand']
        orig_ligand_median = orig_e1.get(True, 0.5)
        orig_nonligand_median = orig_e1.get(False, 0.5)
        orig_ligand_gap = orig_ligand_median - orig_nonligand_median
    except KeyError:
        warn("F2: Could not find original Phase E ligand data. Enrichment check will be skipped.", report)
        orig_ligand_gap = 1.0 # Set to 1.0 to avoid division by zero

    # Take a sample to speed things up
    if sample_frac < 1.0:
        sample_df = df.sample(frac=sample_frac, random_state=seed)
    else:
        sample_df = df
        
    sample_df = sample_df.copy() # Avoid SettingWithCopyWarning

    all_types = sample_df['type'].unique()
    
    for itype in all_types:
        idx = sample_df['type'] == itype
        if idx.sum() < 100:
            continue # Not enough data to permute

        # Get original arrays
        s_phys = sample_df.loc[idx, "s_phys"].to_numpy()
        s_kbp = sample_df.loc[idx, "s_kbp"].to_numpy()
        alpha = sample_df.loc[idx, "alpha_used"].to_numpy()
        
        # Permute s_kbp
        s_kbp_perm = rng.permutation(s_kbp)
        
        # Recalculate NIS
        with np.errstate(invalid='ignore'): # Handle 0^0
            nis_perm = np.power(s_phys, alpha) * np.power(s_kbp_perm, 1.0 - alpha)
            nis_perm = np.nan_to_num(nis_perm, nan=0.0) # 0^0 results in NaN, set to 0.0
            
        sample_df.loc[idx, 'nis_perm'] = nis_perm
        
        # 1. Correlation Collapse
        nis_orig = sample_df.loc[idx, "nis_score"].to_numpy()
        rho, _ = spearmanr(nis_orig, nis_perm)
        
        # 2. Enrichment Collapse
        perm_ligand_median = sample_df.loc[idx & (sample_df['involves_ligand'] == True), 'nis_perm'].median()
        perm_nonligand_median = sample_df.loc[idx & (sample_df['involves_ligand'] == False), 'nis_perm'].median()
        perm_ligand_gap = perm_ligand_median - perm_nonligand_median
        
        if pd.isna(perm_ligand_gap): perm_ligand_gap = 0
        
        enrichment_drop_pct = 0.0
        if orig_ligand_gap > 1e-6: # Avoid division by zero
            enrichment_drop_pct = (1.0 - (perm_ligand_gap / orig_ligand_gap)) * 100.0
        elif perm_ligand_gap < 0:
            enrichment_drop_pct = 200.0 # Original was zero, new is negative
        
        f2_report["per_type"][itype] = {
            "spearman_rho_nis_perm_vs_orig": rho,
            "orig_ligand_gap": orig_ligand_gap,
            "perm_ligand_gap": perm_ligand_gap,
            "ligand_enrichment_drop_pct": enrichment_drop_pct
        }
        
        # Add warnings
        if rho > 0.2:
            warn(f"F2: Permutation failed for {itype}. Correlation did not collapse: rho={rho:.3f} (> 0.2)", report)
        if enrichment_drop_pct < 50.0:
            warn(f"F2: Permutation failed for {itype}. Ligand enrichment did not collapse: drop={enrichment_drop_pct:.1f}% (< 50%)", report)

    return f2_report

def run_f3_bootstrap(df: pd.DataFrame, report: Dict[str, Any], b: int, topk_pct: float, seed: int):
    """
    Calculates F3 - Ranking Stability (Bootstrap PDBs).
    """
    print(f"  Running F3 - Bootstrap (B={b}, topk={topk_pct}%, seed={seed})...")
    f3_report = {
        "bootstrap_B": b,
        "topk_percent": topk_pct,
        "seed": seed,
        "per_type": {}
    }
    rng = np.random.default_rng(seed)

    # We need 'interaction_key' and 'pdb_id' to be non-categorical for this
    try:
        df['interaction_key'] = df['interaction_key'].astype('object')
        df['pdb_id'] = df['pdb_id'].astype('object')
    except Exception:
        pass # May already be object
        
    all_types = df['type'].unique()
    unique_pdb_ids = df['pdb_id'].unique()
    n_pdbs = len(unique_pdb_ids)
    
    # 1. Get the "ground truth" top-k sets
    print("    F3: Identifying ground-truth top-k sets...")
    full_topk_sets: Dict[str, Set[Tuple[str, str]]] = {}
    for itype in all_types:
        type_df = df[df['type'] == itype]
        if type_df.empty:
            continue
        k = max(1, int(len(type_df) * (topk_pct / 100.0)))
        top_k_df = type_df.nlargest(k, 'nis_score')
        # Use (pdb_id, interaction_key) as the unique identifier
        full_topk_sets[itype] = set(zip(top_k_df['pdb_id'], top_k_df['interaction_key']))
        
    if not full_topk_sets:
        warn("F3: Could not generate any ground-truth topk sets. Skipping.", report)
        return f3_report

    # 2. Pre-index the DataFrame by PDB ID for fast sampling
    print("    F3: Indexing DataFrame by PDB ID...")
    df_by_pdb = df.set_index('pdb_id')
    
    # 3. Run B bootstraps
    jaccard_results: Dict[str, List[float]] = {itype: [] for itype in all_types}
    
    for i in tqdm(range(b), desc="    F3: Bootstrapping", file=sys.stdout):
        # Sample PDB IDs with replacement
        sample_pdb_ids = rng.choice(unique_pdb_ids, size=n_pdbs, replace=True)
        
        # Build the bootstrap DataFrame
        # Using .loc[list] is much faster than iterrows or predicate
        try:
            df_b = df_by_pdb.loc[sample_pdb_ids].reset_index()
        except KeyError:
            warn(f"F3: Bootstrap {i} failed due to KeyError (likely empty PDB sample). Skipping.", report)
            continue
            
        if df_b.empty:
            continue

        # 3. Find top-k in the bootstrap sample
        for itype in all_types:
            if itype not in full_topk_sets:
                continue # No ground truth for this type
                
            type_df_b = df_b[df_b['type'] == itype]
            if type_df_b.empty:
                jaccard_results[itype].append(0.0) # No overlap if boot set is empty
                continue

            k_b = max(1, int(len(type_df_b) * (topk_pct / 100.0)))
            top_k_df_b = type_df_b.nlargest(k_b, 'nis_score')
            boot_topk_set = set(zip(top_k_df_b['pdb_id'], top_k_df_b['interaction_key']))
            
            # 4. Calculate Jaccard
            j = jaccard_index(full_topk_sets[itype], boot_topk_set)
            jaccard_results[itype].append(j)

    # 5. Summarize and save
    print("    F3: Summarizing bootstrap results...")
    for itype, j_scores in jaccard_results.items():
        if not j_scores:
            continue
            
        stats = {
            "jaccard_mean": np.mean(j_scores),
            "jaccard_p10": np.quantile(j_scores, 0.1),
            "jaccard_p90": np.quantile(j_scores, 0.9),
            "jaccard_min": np.min(j_scores),
            "jaccard_max": np.max(j_scores)
        }
        f3_report["per_type"][itype] = stats
        
        if stats['jaccard_mean'] < 0.6:
            warn(f"F3: Ranking stability is low for {itype}. Jaccard mean = {stats['jaccard_mean']:.3f} (< 0.6)", report)
        if stats['jaccard_p10'] < 0.5:
            warn(f"F3: Ranking stability is poor for {itype}. Jaccard p10 = {stats['jaccard_p10']:.3f} (< 0.5)", report)
            
    return f3_report


# --- Main Execution ---

def main():
    parser = argparse.ArgumentParser(
        description="NIS v2.0 Robustness Reporter (Phase F)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--infile", 
        required=True, 
        help="Input 'validation_data_v2.parquet' file."
    )
    parser.add_argument(
        "--cdf-pack-file",
        required=True,
        help="Path to the 'nis_cdf_packs_k10.json.gz' file."
    )
    parser.add_argument(
        "--outfile", 
        required=True, 
        help="*Existing* JSON report file to load and append to."
    )
    parser.add_argument(
        "--bootstrap-B",
        type=int,
        default=100,
        help="Number of bootstrap iterations for F3."
    )
    parser.add_argument(
        "--sample-frac",
        type=float,
        default=0.1,
        help="Fraction of data to use for F2 Permutation (e.g., 0.1 for 10%%)."
    )
    parser.add_argument(
        "--topk-percent",
        type=float,
        default=1.0,
        help="Top-K percentage to use for F3 Bootstrap (e.g., 1.0 for top 1%%)."
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for F2 and F3."
    )
    parser.add_argument(
        "--progress", 
        action="store_true", 
        help="Show progress bars (suppresses some F3 output to stdout)."
    )
    args = parser.parse_args()
    
    # --- 1. Load Existing Report ---
    print(f"Loading existing report from: {args.outfile}")
    try:
        with open(args.outfile, 'r') as f:
            report = json.load(f)
    except FileNotFoundError:
        sys.exit(f"Error: Output file not found. Phase F must *append* to an existing report. File not found: {args.outfile}")
    except json.JSONDecodeError:
        sys.exit(f"Error: Could not parse existing report. Is it valid JSON? File: {args.outfile}")

    # --- 2. Load CDF Pack ---
    print(f"Loading CDF pack from: {args.cdf_pack_file}")
    try:
        with gzip.open(args.cdf_pack_file, 'rt', encoding='utf-8') as f:
            cdf_data = json.load(f)
        p_grid = np.array(cdf_data['p_grid'], dtype=np.float32)
    except Exception as e:
        sys.exit(f"Error loading CDF pack file: {e}")

    # Initialize Phase F
    report['phases']['F_robustness'] = {
        "meta": {
            "bootstrap_B": args.bootstrap_B,
            "sample_frac": args.sample_frac,
            "topk_percent": args.topk_percent,
            "seed": args.seed
        },
        "warnings": []
    }
    
    start_time = time.time()
    
    # --- 3. Run F1 - Pack Drift ---
    # This test is cheap, it only uses the CDF pack
    f1_pack_report = run_f1_pack_drift(cdf_data, p_grid, report)
    report['phases']['F_robustness']['F1_pack_drift'] = f1_pack_report

    # --- 4. Load Parquet Data ---
    print(f"Loading aggregated data from: {args.infile}")
    try:
        # Load all columns needed for F1, F2, and F3
        columns = [
            'type', 'fold_id', 'nis_score', 's_phys', 's_kbp', 
            'alpha_used', 'involves_ligand', 'pdb_id', 'interaction_key'
        ]
        df = pd.read_parquet(args.infile, columns=columns)
        # Convert types for performance
        df['type'] = df['type'].astype('category')
        df['fold_id'] = df['fold_id'].astype('int8')
        df['involves_ligand'] = df['involves_ligand'].astype('bool')
        
    except Exception as e:
        sys.exit(f"Error: Could not read Parquet file: {e}")
    
    print(f"Loaded {len(df)} records for Phase F analysis.")
    
    # --- 5. Run F1 - Score Drift ---
    f1_score_report = run_f1_score_drift(df, report)
    report['phases']['F_robustness']['F1_score_drift'] = f1_score_report
    
    # --- 6. Run F2 - Permutation ---
    f2_report = run_f2_permutation(df, report, args.sample_frac, args.seed)
    report['phases']['F_robustness']['F2_permutation'] = f2_report
    
    # --- 7. Run F3 - Bootstrap ---
    f3_report = run_f3_bootstrap(df, report, args.bootstrap_B, args.topk_percent, args.seed)
    report['phases']['F_robustness']['F3_bootstrap'] = f3_report

    # --- 8. Save Final Report ---
    print(f"\nPhase F analysis complete. Saving updated report to: {args.outfile}")
    try:
        with open(args.outfile, 'w') as f:
            json.dump(report, f, indent=2, cls=NpEncoder)
    except Exception as e:
        sys.exit(f"Error writing final JSON report: {e}")

    end_time = time.time()
    print(f"Total time for Phase F: {end_time - start_time:.2f} seconds")
    print("Done.")

if __name__ == "__main__":
    main()