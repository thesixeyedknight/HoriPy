
import pandas as pd
import argparse
import sys
import os

def main():
    parser = argparse.ArgumentParser(description="Analyze SKEMPI locations for hotspots.")
    parser.add_argument("--parquet", default="skempi_v2_horipy_eval_indirect.parquet", help="Parquet file with NIS scores")
    parser.add_argument("--csv", default="skempi_v2.csv", help="Original SKEMPI v2 CSV")
    parser.add_argument("--outfile", default="hotspot_locations.csv", help="Output summary CSV")
    args = parser.parse_args()

    print(f"Loading parquet: {args.parquet}...")
    try:
        df_p = pd.read_parquet(args.parquet)
    except Exception as e:
        print(f"Error reading parquet: {e}")
        sys.exit(1)

    print(f"Loading CSV: {args.csv}...")
    try:
        # SKEMPI CSV is semicolon delimited
        df_c = pd.read_csv(args.csv, sep=';')
        # Fix headers: remove leading '#' and whitespace
        df_c.columns = [c.lstrip('#').strip() for c in df_c.columns]
    except Exception as e:
        print(f"Error reading CSV: {e}")
        sys.exit(1)

    # Prepare for merging
    # Keys in Parquet: _pdb_raw, _mut_raw
    # Keys in CSV: Pdb, Mutation(s)_PDB
    
    # Check if keys exist
    if "_pdb_raw" not in df_p.columns or "_mut_raw" not in df_p.columns:
        print("Error: Parquet file missing join keys (_pdb_raw, _mut_raw).")
        sys.exit(1)
        
    required_csv_cols = ["Pdb", "Mutation(s)_PDB", "iMutation_Location(s)"]
    for c in required_csv_cols:
        if c not in df_c.columns:
            print(f"Error: CSV missing column '{c}'. Available: {df_c.columns}")
            sys.exit(1)

    # Rename CSV columns for easier join
    df_c = df_c.rename(columns={
        "Pdb": "_pdb_raw",
        "Mutation(s)_PDB": "_mut_raw"
    })

    # Select only needed columns from CSV to avoid duplicates/conflicts
    df_c_subset = df_c[["_pdb_raw", "_mut_raw", "iMutation_Location(s)"]].drop_duplicates()

    # Merge
    print("Merging datasets...")
    # Using inner join to ensure we only look at rows we have evaluated
    df_merged = pd.merge(df_p, df_c_subset, on=["_pdb_raw", "_mut_raw"], how="inner")
    
    print(f"Merged rows: {len(df_merged)} (Parquet rows: {len(df_p)})")

    # Filter for Hotspots
    hotspots = df_merged[df_merged["hotspot_label"] == 1].copy()
    
    # Classify
    hotspots["classification"] = hotspots["direct_nis"].apply(lambda x: "Buried (NIS=0)" if x == 0 else "Exposed (NIS>0)")
    
    # Analyze Locations
    # Clean location strings (sometimes they might have multiple locations? Usually one for single mutation)
    # The user manual says: COR, RIM, SUP, SUR, INT.
    
    print("\n--- Location Analysis ---")
    
    # Crosstab
    ct = pd.crosstab(hotspots["iMutation_Location(s)"], hotspots["classification"])
    
    print(ct)
    
    # Normalize by column (percentage)
    ct_norm = pd.crosstab(hotspots["iMutation_Location(s)"], hotspots["classification"], normalize='columns') * 100
    print("\n--- Percentage Distribution ---")
    print(ct_norm.round(1))
    
    # Save
    ct.to_csv(args.outfile)
    print(f"\nSaved location counts to {args.outfile}")
    
    # Specific check for Buried
    buried_total = len(hotspots[hotspots["classification"] == "Buried (NIS=0)"])
    if buried_total > 0:
        print(f"\nTotal Buried Hotspots: {buried_total}")

if __name__ == "__main__":
    main()
