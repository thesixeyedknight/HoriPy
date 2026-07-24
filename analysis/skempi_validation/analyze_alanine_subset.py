
import os
import sys
import argparse
import pandas as pd
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

def get_classification_set(df, hotspot_thresh=2.0, neg_band=0.5):
    df = df[df['join_status'] == 'ok'].copy()
    
    df['is_hotspot'] = (df['ddG_kcal'] >= hotspot_thresh).astype(int)
    df['is_clean_neg'] = (df['ddG_kcal'].abs() <= neg_band).astype(int)
    
    # Filter: Hotspots U Clean Negatives
    cls = df[(df['is_hotspot'] == 1) | (df['is_clean_neg'] == 1)].copy()
    
    return cls

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--infile", default="skempi_v2_horipy_eval_indirect.parquet")
    args = parser.parse_args()
    
    print(f"Loading {args.infile}...")
    df = pd.read_parquet(args.infile)
    
    print(f"Total Rows: {len(df)}")
    
    # Filter for Alanine Scanning
    # mut_to == 'A'
    ala_df = df[df["mut_to"] == 'A'].copy()
    print(f"Alanine Scanning Rows (X->A): {len(ala_df)}")
    
    if len(ala_df) == 0:
        print("No Alanine mutations found.")
        return

    # Define Scores
    # Direct NIS
    if 'direct_nis' in ala_df.columns:
        s_direct = ala_df['direct_nis']
        s_composite = ala_df['direct_nis'] + ala_df['indirect_outer_nis']
    else:
        # Fallback if using direct file without indirect columns
        s_direct = ala_df['res_sum_nis']
        s_composite = None # Cannot calculate

    ala_df['score_direct'] = s_direct
    if s_composite is not None:
        ala_df['score_composite'] = s_composite
    
    # Get CLEAN Classification Set
    cls = get_classification_set(ala_df)
    print(f"\nEvaluation Set (Hotspots U Clean Negatives): {len(cls)} rows")
    print(f" - Hotspots: {cls['is_hotspot'].sum()}")
    print(f" - Clean Negs: {cls['is_clean_neg'].sum()}")
    
    y = cls['is_hotspot']
    
    # Calculate Metrics
    print("\n--- Performance (Alanine Scanning Only) ---")
    print(f"{'Model':<15} | {'ROC-AUC':<8} | {'PR-AUC':<8}")
    print("-" * 35)
    
    models = [("Direct", "score_direct")]
    if s_composite is not None:
        models.append(("Composite", "score_composite"))
        
    for name, score_col in models:
        s = cls[score_col].fillna(0)
        roc = roc_auc_score(y, s)
        pr = average_precision_score(y, s)
        print(f"{name:<15} | {roc:.4f}   | {pr:.4f}")

    # Check Buried/Exposed counts in this subset if Indirect available
    if 'direct_nis' in cls.columns:
        hotspots = cls[cls['is_hotspot'] == 1]
        buried = len(hotspots[hotspots['direct_nis'] == 0])
        exposed = len(hotspots[hotspots['direct_nis'] > 0])
    print(f"\nHotspot Types (in Alanine Subset - Clean):")
    print(f" - Buried (Zero Direct): {buried} ({buried/len(hotspots):.1%})")
    print(f" - Exposed (Has Direct): {exposed} ({exposed/len(hotspots):.1%})")

    # --- FULL DATASET ANALYSIS (Including Grey Zone) ---
    print("\n\n=== FULL DATASET ANALYSIS (Including Grey Zone) ===")
    
    # Use all rows with valid labels (hotspot_label is defined for all with ddG)
    # hotspot_label: 1 if >= 2.0 kcal/mol, else 0
    # Note: In the full dataset, "0" includes both clean negatives AND grey zone.
    # The user wants to see metrics when we try to classify EVERYTHING.
    
    full_cls = ala_df.copy()
    full_cls['hotspot_label'] = (full_cls['ddG_kcal'] >= 2.0).astype(int)
    
    y_full = full_cls['hotspot_label']
    print(f"Full Set Rows: {len(full_cls)}")
    print(f" - Hotspots (>=2.0): {y_full.sum()}")
    print(f" - Negatives (<2.0): {(y_full==0).sum()}")

    print("\n--- Performance (Alanine Scanning - Full Dataset) ---")
    print(f"{'Model':<15} | {'ROC-AUC':<8} | {'PR-AUC':<8}")
    print("-" * 35)

    for name, score_col in models:
        s = full_cls[score_col].fillna(0)
        roc = roc_auc_score(y_full, s)
        pr = average_precision_score(y_full, s)
        print(f"{name:<15} | {roc:.4f}   | {pr:.4f}")


if __name__ == "__main__":
    main()
