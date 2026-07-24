import pandas as pd
import numpy as np
import argparse
import sys

def main():
    parser = argparse.ArgumentParser(description="Aggregate and classify SKEMPI hotspots.")
    parser.add_argument("--infile", default="skempi_v2_horipy_eval_indirect.parquet", help="Input parquet file")
    parser.add_argument("--outfile", default="aggregated_hotspots.csv", help="Output CSV file")
    args = parser.parse_args()

    print(f"Reading {args.infile}...")
    try:
        df = pd.read_parquet(args.infile)
    except FileNotFoundError:
        print(f"Error: File {args.infile} not found.")
        sys.exit(1)

    # Filter for valid joins and hotspots
    # Note: 'hotspot_label' is 1 for hotspots
    initial_count = len(df)
    
    # Check if required columns exist
    required_cols = ["join_status", "hotspot_label", "direct_nis", "mut_sasa"]
    for col in required_cols:
        if col not in df.columns:
            print(f"Error: Column '{col}' missing from input file.")
            print(f"Available columns: {df.columns.tolist()}")
            sys.exit(1)

    # Filter
    valid_hotspots = df[
        (df["join_status"] == "ok") & 
        (df["hotspot_label"] == 1)
    ].copy()
    
    print(f"Total rows: {initial_count}")
    print(f"Valid hotspots found: {len(valid_hotspots)}")

    if len(valid_hotspots) == 0:
        print("No valid hotspots found. Exiting.")
        sys.exit(0)

    # Classify Buried vs Exposed
    # Buried: direct_nis == 0
    # Exposed: direct_nis > 0
    valid_hotspots["classification"] = np.where(
        valid_hotspots["direct_nis"] == 0, 
        "Buried", 
        "Exposed"
    )

    # Calculate Statistics
    stats = valid_hotspots.groupby("classification")["mut_sasa"].agg(["count", "mean", "std", "min", "max"])
    
    print("\n--- Hotspot Statistics ---")
    print(stats)
    print("--------------------------")
    
    buried_sasa = stats.loc["Buried", "mean"] if "Buried" in stats.index else 0.0
    exposed_sasa = stats.loc["Exposed", "mean"] if "Exposed" in stats.index else 0.0
    
    print(f"\nAverage SASA for Buried Hotspots: {buried_sasa:.4f}")
    print(f"Average SASA for Exposed Hotspots: {exposed_sasa:.4f}")

    # Save to CSV
    cols_to_save = [
        "pdb_id", "mut_chain", "mut_resnum", "mut_from", "mut_to", 
        "ddG_kcal", "direct_nis", "bridge_count", "mut_sasa", "classification"
    ]
    # Add other columns if they exist and are relevant
    output_df = valid_hotspots[cols_to_save].copy()
    
    print(f"\nSaving classified hotspots to {args.outfile}...")
    output_df.to_csv(args.outfile, index=False)
    print("Done.")

if __name__ == "__main__":
    main()
