#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
build_production_cdf.py

This script builds the FINAL, PRODUCTION empirical CDF (eCDF)
quantile library for the HoriPy NIS v2.0 scoring system.

It performs a "Map-Reduce" process on 100% of the data:
1.  MAP: Iterates through all HoriPy pickle files in parallel.
    -   Extracts the raw physics energy for each interaction.
    -   Re-computes the raw, per-component KBP (U_kT) scores.
    -   Emits a list of all (type, component, value) records.
2.  REDUCE: Aggregates all records from all workers.
    -   It computes the quantiles (p=0.001 to 0.999) for each (type, component)
        pair found in the *entire* dataset.
    -   It stores these quantile tables in a single, gzipped JSON file.

This script requires 'pandas', 'numpy', 'tqdm', and the 'hori' module.
It also assumes it is run from a git repository to embed the version.

Run example:
python scripts/build_production_cdf.py \
    --input-dir /path/to/pickles \
    --kbp-file hori/data/kbp_results.npz \
    --outfile hori/data/nis_cdf_pack_v2_production.json.gz \
    --nprocs 16 \
    --progress
"""

import argparse
import json
import os
import sys
import hashlib
import gzip
import pickle
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from multiprocessing import Pool
from glob import glob
from pathlib import Path
import time

try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterator, **kwargs):
        return iterator

# --- Add HoriPy to Python Path ---
# This script lives at hori_project/analysis/nis/, so the package root
# (hori_project/, containing the `hori` package) is two levels up.
HORI_PATH = str(Path(__file__).resolve().parent.parent.parent)
if HORI_PATH not in sys.path:
    sys.path.insert(0, HORI_PATH)
try:
    from hori.kbp_tools import KBPManager
except ImportError:
    print(f"Error: Could not import HoriPy. Make sure it's in the Python path.", file=sys.stderr)
    print(f"Attempted to add '{HORI_PATH}' to path.", file=sys.stderr)
    sys.exit(1)

# --- NIS v2.0 Constants ---

# Probability grid (p) (Rec: 401 points)
P_GRID_POINTS = 401

# Minimum sample count to be considered a 'valid' CDF (Req 6)
MIN_SAMPLE_COUNT = 500

# KBP Schema: Maps HoriPy 'type' to its KBP components
# and the 'geom_metrics' key to find the raw value. (Rec)
KBP_SCHEMA = {
    'hbond_strong': {
        'distance': 'd_a_dist',
        'angle': 'dha_angle'
    },
    'hbond_weak': {
        'distance': 'd_a_dist',
        'angle': 'dha_angle'
    },
    'pi_pi': {
        'distance': 'centroid_dist',
        'angle': 'plane_angle'
    },
    'cation_pi': {
        'distance': 'cation_centroid_dist'
    },
    'disulfide': {
        'chi_ss': 'dihedral_chi_ss',
        'chi1_cys1': 'dihedral_chi1_cys1',
        'chi1_cys2': 'dihedral_chi1_cys2'
    },
    'salt_bridge': {
        'distance': 'distance'
    },
    'vdw': {
        'rred': 'rred'
    }
}

# --- Helper Functions (Req 2) ---

def get_file_hash(filepath: str) -> str:
    """Calculates the SHA256 hash of a file."""
    sha256 = hashlib.sha256()
    try:
        with open(filepath, 'rb') as f:
            while chunk := f.read(8192):
                sha256.update(chunk)
        return sha256.hexdigest()
    except Exception as e:
        print(f"Warning: Could not hash file {filepath}: {e}", file=sys.stderr)
        return "hash_failed"

def get_git_sha() -> str:
    """Gets the current git commit hash."""
    try:
        return subprocess.check_output(
            ['git', 'rev-parse', '--short', 'HEAD'],
            stderr=subprocess.DEVNULL
        ).decode('utf-8').strip()
    except Exception:
        return "unknown_git_version"

# --- Multiprocessing "Map" Stage ---

# Global KBP Manager for worker processes
KBP_MANAGER = None

def init_worker_kbp(kbp_file_path):
    """Initializer for Pool workers: loads KBPManager once per process."""
    global KBP_MANAGER
    try:
        KBP_MANAGER = KBPManager(kbp_file_path)
    except Exception as e:
        print(f"Worker PID {os.getpid()} failed to load KBPManager: {e}", file=sys.stderr)
        KBP_MANAGER = None

def process_file_chunk(file_paths: list[str]) -> list[tuple]:
    """
    The main worker "Map" function.
    Processes a list of pickle files and returns raw component records.
    (Spec 2.1 - Modified for production)
    """
    global KBP_MANAGER
    if KBP_MANAGER is None:
        # This worker failed to initialize, return no data
        return []

    records = []
    
    for file_path in file_paths:
        try:
            with open(file_path, 'rb') as f:
                data = pickle.load(f)
        except Exception:
            continue # Skip corrupted files

        meta = data.get('meta', {})
        atomic_interactions = data.get('atomic_interactions', {})
        
        for interaction in atomic_interactions.values():
            try:
                itype = interaction.get('type')
                raw_energy = interaction.get('energy')
                geom_metrics = interaction.get('geom_metrics')
                
                if itype is None or raw_energy is None or geom_metrics is None:
                    continue

                # 1. Emit the physics record
                records.append((itype, 'phys', raw_energy))

                # 2. Emit KBP component records
                if itype in KBP_SCHEMA:
                    # Normalize 'hbond_strong'/'weak' to just 'hbond' for KBP lookup
                    kbp_lookup_type = 'hbond' if itype.startswith('hbond') else itype
                    
                    for component, metric_key in KBP_SCHEMA[itype].items():
                        value = geom_metrics.get(metric_key)
                        
                        if value is not None:
                            # Re-calculate the raw U_kT score
                            U_kT = KBP_MANAGER.get_potential(kbp_lookup_type, component, value)
                            
                            if U_kT is not None:
                                # Emit the KBP record
                                records.append((itype, component, U_kT))
            except Exception:
                continue # Skip a single bad interaction

    return records

# --- Main "Reduce" Stage ---

def main():
    parser = argparse.ArgumentParser(
        description="Build HoriPy NIS v2.0 PRODUCTION CDF Pack",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--input-dir", 
        required=True, 
        help="Directory of HoriPy pickle files (v1.0+ with 'nis' dict)."
    )
    parser.add_argument(
        "--kbp-file",
        required=True,
        help="Path to the 'kbp_results.npz' file used by HoriPy."
    )
    parser.add_argument(
        "--outfile", 
        required=True, 
        help="Output path for the gzipped *production* CDF pack (e.g., 'nis_cdf_pack_v2_production.json.gz')."
    )
    parser.add_argument(
        "--nprocs", 
        type=int, 
        default=os.cpu_count(), 
        help="Number of parallel processes to use."
    )
    parser.add_argument(
        "--progress", 
        action="store_true", 
        help="Show progress bars."
    )
    args = parser.parse_args()

    # --- 1. Provenance & PDB ID Extraction ---
    print(f"Starting NIS v2.0 PRODUCTION CDF Builder (p_points={P_GRID_POINTS})")
    start_time = time.time()
    
    # Get file list
    file_paths = sorted(glob(os.path.join(args.input_dir, '*.pkl')))
    if not file_paths:
        sys.exit(f"Error: No .pkl files found in {args.input_dir}")
    print(f"Found {len(file_paths)} total pickle files.")

    # Calculate Provenance Hashes
    print("Calculating provenance hashes...")
    kbp_npz_hash = get_file_hash(args.kbp_file)
    code_version = get_git_sha()
    print(f"  KBP NPZ Hash: {kbp_npz_hash[:10]}...")
    print(f"  Code Version: {code_version}")

    # Get all PDB IDs for the provenance hash
    print("Extracting PDB IDs for provenance hash...")
    all_pdb_ids = set()
    simple_iterator = tqdm(file_paths, desc="Scanning PDBs") if args.progress else file_paths
    for f_path in simple_iterator:
        try:
            # Re-use the same PDB ID logic from the K-fold script
            pdb_id = f_path.split('_')[0]
            if pdb_id is None:
                pdb_id = Path(f_path).stem.split('-')[0]
            all_pdb_ids.add(pdb_id)
        except Exception:
            continue # Skip unreadable files
    
    sorted_pdb_ids = sorted(list(all_pdb_ids))
    print(f"Found {len(sorted_pdb_ids)} unique PDB IDs for training.")

    # --- 2. "Map" Stage - Parallel Data Extraction ---
    print(f"Starting 'Map' stage with {args.nprocs} processes...")
    
    # Split file list into chunks
    chunk_size = (len(file_paths) + args.nprocs - 1) // args.nprocs
    file_chunks = [file_paths[i:i + chunk_size] for i in range(0, len(file_paths), chunk_size)]
    
    all_records = []
    with Pool(processes=args.nprocs, initializer=init_worker_kbp, initargs=(args.kbp_file,)) as pool:
        
        # Prepare starmap arguments (no fold map needed)
        pool_args = [(chunk,) for chunk in file_chunks]
        
        if args.progress:
            results_iterable = tqdm(
                pool.starmap(process_file_chunk, pool_args), 
                total=len(pool_args),
                desc="Mapping"
            )
        else:
            results_iterable = pool.starmap(process_file_chunk, pool_args)
            
        for record_list in results_iterable:
            all_records.extend(record_list)

    if not all_records:
        sys.exit("Error: No interaction records were extracted. Check pickle files.")

    print(f"Map stage complete. Extracted {len(all_records)} total component records.")

    # --- 3. "Reduce" Stage - Build FINAL CDF Pack ---
    print("Starting 'Reduce' stage: Aggregating and building final CDF...")
    
    # Create the master DataFrame (note: no 'fold_id' column)
    df = pd.DataFrame(all_records, columns=['type', 'component', 'value'])
    df['value'] = pd.to_numeric(df['value'], errors='coerce')
    df = df.dropna()
    print(f"Aggregated {len(df)} valid records into DataFrame.")

    # Define probability grid
    p_grid = np.linspace(0.001, 0.999, P_GRID_POINTS, dtype=np.float32)

    # Calculate build hash (based on all PDBs and grid params)
    build_hash_str = json.dumps(sorted_pdb_ids, separators=(',',':')) + \
                 json.dumps(p_grid.tolist(), separators=(',',':'))
    cdf_build_hash = hashlib.sha256(build_hash_str.encode('utf-8')).hexdigest()

    # Final output structure
    output_data = {
        "nis_mode": "cdf_v2_production",
        "p_grid": p_grid.tolist(),
        "kbp_schema": KBP_SCHEMA,
        "provenance": {
            "kbp_npz_hash": kbp_npz_hash,
            "code_version": code_version,
            "cdf_build_hash": cdf_build_hash,
            "source_pdb_count": len(sorted_pdb_ids)
        },
        "cdf_pack": {
            "physics": {},
            "kbp": {}
        } # The single, final pack
    }

    # Use the full DataFrame as the training set
    train_df = df
    cdf_pack = output_data["cdf_pack"]
    
    # Group by type (e.g., 'hbond_strong') and component (e.g., 'phys', 'distance')
    iterator = tqdm(train_df.groupby(['type', 'component']), desc="Reducing (Components)") if args.progress else train_df.groupby(['type', 'component'])
    
    for (itype, component), group in iterator:
        
        n = len(group['value'])
        is_valid = n >= MIN_SAMPLE_COUNT  # (Req 6)
        
        # Calculate quantiles
        q_values = group['value'].quantile(p_grid, interpolation='linear').astype(np.float32)
        
        component_data = {
            "n": n,
            "valid": is_valid,
            "q": q_values.tolist()
        }
        
        # Slot into the correct place
        if component == 'phys':
            cdf_pack["physics"][itype] = component_data
        else:
            if itype not in cdf_pack["kbp"]:
                cdf_pack["kbp"][itype] = {}
            cdf_pack["kbp"][itype][component] = component_data

    # --- 4. Save Final Gzipped JSON (Req 7) ---
    print(f"Reduce stage complete. Saving production CDF pack to: {args.outfile}")
    try:
        # Use gzip.open for writing gzipped JSON
        with gzip.open(args.outfile, 'wt', encoding='utf-8') as f:
            json.dump(output_data, f)
    except Exception as e:
        sys.exit(f"Error writing gzipped JSON file: {e}")

    end_time = time.time()
    print(f"\nSuccessfully built and saved the production CDF pack.")
    print(f"Total time: {end_time - start_time:.2f} seconds")
    print("Production build complete.")

if __name__ == "__main__":
    main()