
import os
import sys
import pandas as pd
import numpy as np
from scipy.stats import pearsonr, spearmanr
import matplotlib.pyplot as plt
import seaborn as sns

def analyze_subset(df, name):
    # Ensure no NaNs in score or ddG
    valid = df.dropna(subset=['ddG_kcal', 'direct_nis']).copy()
    
    score = valid['direct_nis']
        
    ddg = valid['ddG_kcal']
    
    # Correlation
    p_r, p_p = pearsonr(score, ddg)
    s_r, s_p = spearmanr(score, ddg)
    
    print(f"--- {name} (n={len(valid)}) ---")
    print(f"Pearson:  r={p_r:.4f} (p={p_p:.2e})")
    print(f"Spearman: r={s_r:.4f} (p={s_p:.2e})")
    return valid, score

def main():
    INFILE = "skempi_v2_horipy_eval_indirect.parquet"
    if not os.path.exists(INFILE):
        INFILE = "skempi_v2_horipy_eval.parquet"
        
    print(f"Loading {INFILE}...")
    df = pd.read_parquet(INFILE)
    df = df[df['join_status'] == 'ok']
    
    # 1. Full Dataset (All Mutations)
    analyze_subset(df, "Full Dataset (All)")
    
    # 2. Alanine Scanning (X->A)
    ala = df[df['mut_to'] == 'A']
    analyze_subset(ala, "Alanine Scanning (X->A)")

if __name__ == "__main__":
    main()
