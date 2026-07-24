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
# Directory of HORI-EN analysis output pickles, one per native/decoy structure
# (generate these by running the HORI-EN pipeline over the downloaded decoy set).
RESULTS_DIR = os.path.join(SCRIPT_DIR, "titan_hr_run", "horipy_results_pickle")

OUTPUT_CSV = os.path.join(SCRIPT_DIR, "titan_hr_run", "titan_deep_features.csv")
# =================================================

def process_pickle(pdb_id, pickle_path):
    try:
        with open(pickle_path, 'rb') as f:
            data = pickle.load(f)

        # --- 1. RESIDUE COUNT ---
        if 'residues' in data:
            n_res = len(data['residues'])
        else:
            return None, "NO_RESIDUE_DATA"

        if n_res == 0:
            return None, "ZERO_RESIDUES"

        # --- 2. SASA METRICS ---
        total_sasa_apolar = 0.0
        total_sasa_polar = 0.0
        
        for res_key, res_data in data['residues'].items():
            total_sasa_apolar += res_data.get('sasa_apolar', 0.0)
            total_sasa_polar += res_data.get('sasa_polar', 0.0)
        
        total_sasa = total_sasa_apolar + total_sasa_polar
        sasa_ratio = (total_sasa_apolar / total_sasa) if total_sasa > 0 else 0

        # --- 3. INTERACTION SPECIFICITY ---
        counts = {'vdw': 0, 'hbond': 0, 'salt_bridge': 0, 'aromatic': 0}
        hbond_angles = []
        
        # --- 4. ENERGY METHOD A: Atomic Sum (Old Way) ---
        phys_sum_atomic = 0.0
        
        if 'atomic_interactions' in data:
            for key, interaction in data['atomic_interactions'].items():
                itype = interaction.get('type', '')
                if 'vdw' in itype: counts['vdw'] += 1
                elif 'hbond' in itype: 
                    counts['hbond'] += 1
                    geom = interaction.get('geom_metrics', {})
                    if geom and 'dha_angle' in geom:
                        angle = geom['dha_angle']
                        if angle > 90: hbond_angles.append(angle)
                elif 'salt_bridge' in itype: counts['salt_bridge'] += 1
                elif 'pi' in itype or 'stack' in itype: counts['aromatic'] += 1
                
                # Sum Atomic Energy
                e = interaction.get('energy')
                if e is not None: phys_sum_atomic += e

        # --- 5. ENERGY METHOD B: Residue Interaction Sum (New Way) ---
        phys_sum_residue = 0.0
        res_int_count = 0
        
        if 'residue_interactions' in data:
            for key, res_int in data['residue_interactions'].items():
                # Extract 'total_energy' which is likely the aggregated physics score
                e_res = res_int.get('total_energy')
                if e_res is not None:
                    phys_sum_residue += e_res
                    res_int_count += 1
        
        # Stats
        angle_mean = np.mean(hbond_angles) if hbond_angles else np.nan
        
        return {
            'n_res': n_res,
            'phys_per_res_atomic': phys_sum_atomic / n_res,  # OLD METHOD
            'phys_per_res_residue': phys_sum_residue / n_res, # NEW METHOD
            'sasa_ratio': sasa_ratio,
            'cnt_vdw': counts['vdw'],
            'cnt_sb': counts['salt_bridge'],
            'cnt_hb': counts['hbond'],
            'hbond_angle_mean': angle_mean,
            'specificity_ratio': (counts['hbond'] + counts['salt_bridge']) / counts['vdw'] if counts['vdw'] > 0 else 0
        }, None

    except Exception as e:
        return None, str(e)

def main():
    print(f"Loading manifest from {MANIFEST_PATH}...")
    manifest = pd.read_csv(MANIFEST_PATH, sep='\t')
    
    results = []
    errors = 0
    
    print(f"Starting deep extraction V3 on {len(manifest)} structures...")
    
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
            errors += 1
            continue
            
        feats, err = process_pickle(file_basename, pickle_path)
        
        if feats:
            feats.update({
                'protein_base_id': pdb_id,
                'is_native': is_native,
                'rmsd': row['rmsd_ca'],
                'decoy_index': decoy_idx # ENSURE THIS IS PRESENT
            })
            results.append(feats)
        else:
            errors += 1

    df = pd.DataFrame(results)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"Extraction complete. Saved {len(df)} rows to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()