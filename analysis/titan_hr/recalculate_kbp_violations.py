import os
import pickle
import pandas as pd
import numpy as np
import sys
from tqdm import tqdm

# ================= CONFIGURATION =================
# All paths relative to this script's own directory (analysis/titan_hr/).
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
MANIFEST_PATH = os.path.join(SCRIPT_DIR, "titanHR_dataset", "titan_subset_manifest.tsv")
RESULTS_DIR = os.path.join(SCRIPT_DIR, "titan_hr_run", "horipy_results_pickle")

OUTPUT_CSV = os.path.join(SCRIPT_DIR, "titan_hr_run", "kbp_violation_analysis.csv")

# UPDATED THRESHOLDS as requested
# "Violation" means Energy > T. 
# If T is negative (-2.0), we are counting everything worse than -2.0.
THRESHOLDS = [5.0, 3.0, 2.0, 1.5, 0.0, -1.5, -2.0] 
# =================================================

def process_pickle(pickle_path):
    try:
        with open(pickle_path, 'rb') as f:
            data = pickle.load(f)

        if 'atomic_interactions' not in data:
            return None
            
        kbp_values = []
        for key, interaction in data['atomic_interactions'].items():
            kbp = interaction.get('kbp_energy')
            if kbp is not None:
                kbp_values.append(kbp)
        
        if not kbp_values:
            return None

        arr = np.array(kbp_values)
        total_interactions = len(arr)
        
        stats = {'total_int': total_interactions}
        
        # Calculate fraction for each threshold
        for t in THRESHOLDS:
            # We treat 'violation' as Energy > Threshold
            violation_count = np.sum(arr > t)
            
            # Column name example: viol_frac_neg1.5 or viol_frac_3.0
            t_str = str(t).replace('-', 'neg') 
            stats[f'viol_frac_{t_str}'] = violation_count / total_interactions if total_interactions > 0 else 0
            
        return stats

    except Exception:
        return None

def main():
    print(f"Loading manifest from {MANIFEST_PATH}...")
    manifest = pd.read_csv(MANIFEST_PATH, sep='\t')
    
    results = []
    
    print(f"Scanning for KBP violations with thresholds: {THRESHOLDS}")
    
    for idx, row in tqdm(manifest.iterrows(), total=len(manifest)):
        pdb_id = row['protein_id']
        is_native = row['is_native']
        decoy_idx = row['decoy_index']
        
        if is_native:
            file_basename = f"{pdb_id}_native"
        else:
            file_basename = f"{pdb_id}_decoy_{int(decoy_idx):04d}"
            
        pickle_path = os.path.join(RESULTS_DIR, f"{file_basename}_analysis.pkl")
        
        if not os.path.exists(pickle_path):
            continue
            
        stats = process_pickle(pickle_path)
        
        if stats:
            stats.update({
                'protein_base_id': pdb_id,
                'is_native': is_native,
                'decoy_index': decoy_idx,
                'type': 'Native' if is_native else 'Decoy'
            })
            results.append(stats)

    df = pd.DataFrame(results)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"Saved extended violation data to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()