
import pandas as pd
import numpy as np
import os

def enrichment_at_k(y_true, y_score, k=0.05):
    n = len(y_true)
    top_k_count = int(n * k)
    if top_k_count == 0: top_k_count = 1
    
    # Sort by score descending
    indices = np.argsort(y_score)[::-1]
    y_sorted = y_true[indices]
    
    # Precision at k
    pos_in_top = y_sorted[:top_k_count].sum()
    precision = pos_in_top / top_k_count
    
    # Random baseline (prevalence)
    prevalence = y_true.sum() / n
    
    enrichment = precision / prevalence
    return enrichment, precision, prevalence

def main():
    # Use the file used for the figures
    path = "skempi_v2_horipy_eval.parquet"
    print(f"Loading {path}...")
    df = pd.read_parquet(path)
    
    valid = df[df["join_status"] == "ok"].copy()
    valid["hotspot"] = (valid["hotspot_label"] == 1).astype(int)
    
    y = valid["hotspot"].values
    score = valid["res_sum_nis"].fillna(0).values
    
    print(f"Total N: {len(y)}")
    print(f"Total Hotspots: {y.sum()}")
    print(f"Baseline Prevalence: {y.sum()/len(y):.2%}")
    
    print("\n--- Enrichment Stats (Full Dataset) ---")
    for k in [0.01, 0.05, 0.10, 0.20]:
        ef, prec, base = enrichment_at_k(y, score, k)
        print(f"Top {k*100:g}%: EF = {ef:.2f}x (Precision = {prec:.1%}, Random = {base:.1%})")

if __name__ == "__main__":
    main()
