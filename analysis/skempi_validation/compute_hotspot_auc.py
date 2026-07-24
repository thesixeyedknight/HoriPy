
import pandas as pd
import numpy as np
from sklearn.metrics import roc_auc_score

def main():
    p = "skempi_v2_horipy_eval.parquet"
    print(f"Loading {p}...")
    df = pd.read_parquet(p)
    
    print(f"Total rows: {len(df)}")
    
    valid = df[df["join_status"] == "ok"].copy()
    print(f"Valid OK rows: {len(valid)}")
    
    valid["hotspot"] = (valid["hotspot_label"] == 1).astype(int)
    
    y = valid["hotspot"].values
    score = valid["res_sum_nis"].fillna(0).values
    
    # Calculate ROC on ALL valid rows (not just the classification set of hotspots U clean_negs)
    # The script `generate_all_figures_svg.py` uses:
    # y = valid["hotspot"].values
    # score = valid["res_sum_nis"].fillna(0).values
    # roc_curve(y, score)
    # Note: It does NOT filter for `clean_neg` for the ROC curve!
    
    auc_val = roc_auc_score(y, score)
    print(f"ROC AUC (All Valid Rows): {auc_val:.4f}")
    
    # Check if there's a difference if we filter for clean_negs
    valid["clean_neg"] = (valid["clean_neg_label"] == 1).astype(int)
    cls = valid[(valid["hotspot"] == 1) | (valid["clean_neg"] == 1)].copy()
    
    y_cls = cls["hotspot"].values
    score_cls = cls["res_sum_nis"].fillna(0).values
    
    auc_cls = roc_auc_score(y_cls, score_cls)
    print(f"ROC AUC (Hotspot U CleanNeg subset): {auc_cls:.4f}")
    
    # Debug Counts
    print(f"Hotspots: {sum(y)}")
    print(f"Total in ROC calculation: {len(y)}")

if __name__ == "__main__":
    main()
