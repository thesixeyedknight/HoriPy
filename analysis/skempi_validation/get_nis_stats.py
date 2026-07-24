
import pandas as pd
import numpy as np

def main():
    path = "skempi_v2_horipy_eval.parquet"
    print(f"Loading {path}...")
    df = pd.read_parquet(path)
    
    valid = df[df["join_status"] == "ok"].copy()
    valid["hotspot"] = (valid["hotspot_label"] == 1).astype(int)
    valid["clean_neg"] = (valid["clean_neg_label"] == 1).astype(int)
    
    # Filter for Clean sets only for the distribution stats (as per Fig 1/4 logic usually)
    # Fig 1 actually used 'cls' which was hotspots U clean_negs
    
    # Hotspots
    hotspots = valid[valid["hotspot"] == 1]
    # Non-Hotspots (Clean Negatives)
    non_hotspots = valid[valid["clean_neg"] == 1]
    
    med_h = hotspots["res_sum_nis"].median()
    med_n = non_hotspots["res_sum_nis"].median()
    
    mean_h = hotspots["res_sum_nis"].mean()
    mean_n = non_hotspots["res_sum_nis"].mean()
    
    print(f"Hotspots (n={len(hotspots)}): Median = {med_h:.2f}, Mean = {mean_h:.2f}")
    print(f"Clean Negatives (n={len(non_hotspots)}): Median = {med_n:.2f}, Mean = {mean_n:.2f}")
    
    # Mann-Whitney U for "consistently higher" p-value?
    from scipy.stats import mannwhitneyu
    u, p = mannwhitneyu(hotspots["res_sum_nis"].dropna(), non_hotspots["res_sum_nis"].dropna(), alternative='greater')
    print(f"Mann-Whitney U p-value (Hotspots > Negatives): {p:.2e}")

if __name__ == "__main__":
    main()
