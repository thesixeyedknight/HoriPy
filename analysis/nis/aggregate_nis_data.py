#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
aggregate_nis_data.py (v2.0 - CDF Model)

This is the "Aggregator" script for the HoriPy NIS v2.0 validation plan.

It iterates through a directory of HoriPy output pickle files (which must
contain NIS v2.0 'HoriNIS' objects) in parallel. Each worker processes
a chunk of files, extracts the new v2.0 fields, builds a local DataFrame,
and saves it as a temporary Parquet file.

The main process then stitches these temporary Parquet files into a
single, large Parquet file.

This script requires 'pandas' and 'pyarrow'.
Install them with: pip install pandas pyarrow

Run example:
python scripts/aggregate_nis_data.py \
    --input-dir /path/to/pickles_with_nis_v2 \
    --outfile validation_data_v2.parquet \
    --nprocs 16 \
    --progress
"""

import argparse
import pickle
import os
import sys
import shutil
from glob import glob
from multiprocessing import Pool
import time

# Try to import required packages
try:
    import pandas as pd
except ImportError:
    print("Error: 'pandas' is required. Please install it: pip install pandas", file=sys.stderr)
    sys.exit(1)

try:
    import pyarrow as pa
    import pyarrow.parquet as pq
except ImportError:
    print("Error: 'pyarrow' is required for this script. Please install it: pip install pyarrow", file=sys.stderr)
    sys.exit(1)

try:
    from tqdm import tqdm
except ImportError:
    print("Warning: 'tqdm' not found. Progress bars will be disabled.", file=sys.stderr)
    def tqdm(iterator, **kwargs):
        return iterator

# --- Constants ---

CANONICAL_AA = {
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 
    'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 
    'TYR', 'VAL'
}

TEMP_DIR_NAME = "_hori_agg_temp_chunks_v2"
EXPECTED_NIS_MODE = "cdf_v1" # We are now checking 'nis_mode'

def process_file_chunk(
    file_paths: list[str], 
    worker_id: int,
    temp_dir: str
) -> (str, int, int):
    """
    Processes a CHUNK of HoriPy pickle files, builds a local DataFrame,
    and saves it to a temporary Parquet file.
    
    Returns:
        - Path to the saved chunk (or None)
        - Count of successfully processed records
        - Count of skipped records (due to errors or missing NIS)
    """
    records = []
    skipped_count = 0
    
    for file_path in file_paths:
        try:
            with open(file_path, 'rb') as f:
                data = pickle.load(f)
        except Exception as e:
            print(f"Warning (W{worker_id}): Could not load pickle file {file_path}: {e}", file=sys.stderr)
            skipped_count += 1
            continue

        # --- Extract top-level data ---
        meta = data.get('meta', {})
        atoms = data.get('atoms', {})
        residues = data.get('residues', {})
        atomic_interactions = data.get('atomic_interactions', {})

        if not all([meta, atoms, residues, atomic_interactions]):
            print(f"Warning (W{worker_id}): Skipping {file_path}, missing core data.", file=sys.stderr)
            skipped_count += 1
            continue

        pdb_id = meta.get('pdb_id', meta.get('fn', os.path.basename(file_path)))

        # --- Build fast lookup maps ---
        atom_to_residue_key = {}
        residue_key_to_sasa = {}
        
        try:
            for res_key_str, res_data in residues.items():
                res_sasa = res_data.get('sasa_total')
                residue_key_to_sasa[res_key_str] = res_sasa
                for aid in res_data.get('aids', []):
                    atom_to_residue_key[str(aid)] = res_key_str
        except Exception as e:
            print(f"Warning (W{worker_id}): Failed to build lookup maps for {pdb_id}: {e}", file=sys.stderr)
            skipped_count += 1
            continue # Skip this file
                
        # --- Process all interactions ---
        for key_str, interaction in atomic_interactions.items():
            try:
                # This is the main change. 'nis' is now a dict *from* the dataclass
                nis_data = interaction.get('nis')

                if nis_data is None:
                    # This interaction was skipped by the scorer (e.g., KBPManager=None)
                    skipped_count += 1
                    continue
                
                # --- v2.0 Validation ---
                nis_mode = nis_data.get('nis_mode')
                if nis_mode != EXPECTED_NIS_MODE:
                    print(f"Warning (W{worker_id}): Interaction {key_str} in {pdb_id} has wrong nis_mode '{nis_mode}'. Expected '{EXPECTED_NIS_MODE}'. Skipping.", file=sys.stderr)
                    skipped_count += 1
                    continue

                a1_id = interaction.get('a1')
                a2_id = interaction.get('a2')
                
                if a1_id is None or a2_id is None:
                    skipped_count += 1
                    continue
                
                # --- Use .get() for safer atom lookup ---
                atom1 = atoms.get(a1_id) 
                atom2 = atoms.get(a2_id)

                if atom1 is None or atom2 is None:
                    print(f"Warning (W{worker_id}): Interaction {key_str} in {pdb_id} has stale atom ID. a1={a1_id}, a2={a2_id}. Skipping.", file=sys.stderr)
                    skipped_count += 1
                    continue
                
                a1_id_str, a2_id_str = str(a1_id), str(a2_id)
                res_key1 = atom_to_residue_key.get(a1_id_str)
                res_key2 = atom_to_residue_key.get(a2_id_str)

                if res_key1 is None or res_key2 is None:
                    print(f"Warning (W{worker_id}): Interaction {key_str} in {pdb_id} has atom not in residue map. a1={a1_id_str}, a2={a2_id_str}. Skipping.", file=sys.stderr)
                    skipped_count += 1
                    continue
                
                sasa1 = residue_key_to_sasa.get(res_key1)
                sasa2 = residue_key_to_sasa.get(res_key2)
                mean_sasa = None
                if sasa1 is not None and sasa2 is not None:
                    mean_sasa = (sasa1 + sasa2) / 2.0
                
                resn1 = atom1.get('resn', 'UNK').upper()
                resn2 = atom2.get('resn', 'UNK').upper()

                # --- Build the v2.0 flat record ---
                # All new fields from the HoriNIS dataclass are added here
                record = {
                    'pdb_id': pdb_id,
                    'interaction_key': key_str,
                    'type': interaction.get('type'),
                    'raw_energy': interaction.get('energy'),
                    'raw_kbp': interaction.get('kbp_energy'), # We still capture this
                    'mean_sasa': mean_sasa,
                    'is_inter_chain': atom1.get('chain') != atom2.get('chain'),
                    'involves_ligand': (resn1 not in CANONICAL_AA) or (resn2 not in CANONICAL_AA),
                    
                    # --- New v2.0 Fields ---
                    'nis_mode': nis_mode,
                    'nis_score': nis_data.get('nis_score'),
                    's_phys': nis_data.get('s_phys'),
                    's_kbp': nis_data.get('s_kbp'),
                    'fold_id': nis_data.get('fold_id'),
                    'alpha_used': nis_data.get('alpha_used'),
                    'kbp_components_used': nis_data.get('kbp_components_used'),
                    'cdf_hash': nis_data.get('cdf_hash'),
                    'kbp_npz_hash': nis_data.get('kbp_npz_hash')
                }
                records.append(record)
                
            except Exception as e:
                # Suppress error for a single bad interaction
                print(f"CRITICAL (W{worker_id}): Unhandled exception on interaction {key_str} in {pdb_id}: {e}", file=sys.stderr)
                skipped_count += 1
                continue
    
    if not records:
        print(f"Warning (W{worker_id}): No valid v2.0 records found in chunk.", file=sys.stderr)
        return None, 0, skipped_count

    # --- Convert local list to DataFrame and save chunk ---
    try:
        df = pd.DataFrame(records)
        # Define column types for efficiency
        df = df.astype({
            'pdb_id': 'category',
            'interaction_key': 'category',
            'type': 'category',
            'raw_energy': 'float32',
            'raw_kbp': 'float32',
            'mean_sasa': 'float32',
            'is_inter_chain': 'bool',
            'involves_ligand': 'bool',
            'nis_mode': 'category',
            'nis_score': 'float32',
            's_phys': 'float32',
            's_kbp': 'float32',
            'fold_id': 'int8',
            'alpha_used': 'float32',
            'kbp_components_used': 'int8',
            'cdf_hash': 'category',
            'kbp_npz_hash': 'category',
        })
        
        chunk_path = os.path.join(temp_dir, f"chunk_{worker_id}.parquet")
        df.to_parquet(
            chunk_path, 
            index=False, 
            engine='pyarrow',
            compression='snappy'
        )
        return chunk_path, len(records), skipped_count
    except Exception as e:
        print(f"Error (W{worker_id}): Failed to write chunk: {e}", file=sys.stderr)
        return None, 0, skipped_count


def main():
    """Main execution function."""
    parser = argparse.ArgumentParser(
        description="NIS v2.0 Data Aggregator (CDF Model)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--input-dir", 
        required=True, 
        help="Directory of HoriPy pickle files (must contain NIS v2.0 scores)."
    )
    parser.add_argument(
        "--outfile", 
        required=True, 
        help="Output file path (e.g., 'validation_data_v2.parquet')."
    )
    # --anchors-file is REMOVED
    parser.add_argument(
        "--nprocs", 
        type=int, 
        default=os.cpu_count(), 
        help="Number of parallel processes to use."
    )
    parser.add_argument(
        "--progress", 
        action="store_true", 
        help="Show a progress bar."
    )
    args = parser.parse_args()

    start_time = time.time()

    # --- 1. Find files and create temp dir ---
    print(f"Finding pickle files in: {args.input_dir}")
    file_paths = sorted(glob(os.path.join(args.input_dir, '*.pkl')))
    if not file_paths:
        sys.exit(f"Error: No .pkl files found in {args.input_dir}")
    print(f"Found {len(file_paths)} pickle files to process.")
    
    # Create a temporary directory for chunks
    temp_dir = os.path.abspath(TEMP_DIR_NAME)
    if os.path.exists(temp_dir):
        print(f"Warning: Stale temp dir found. Removing: {temp_dir}")
        shutil.rmtree(temp_dir)
    os.makedirs(temp_dir, exist_ok=True)
    print(f"Created temporary directory: {temp_dir}")

    # --- 2. Process files in parallel ---
    print(f"Starting parallel aggregation with {args.nprocs} processes...")
    
    chunk_size = (len(file_paths) + args.nprocs - 1) // args.nprocs
    file_chunks = [
        file_paths[i:i + chunk_size] for i in range(0, len(file_paths), chunk_size)
    ]
    
    pool_args = [
        (chunk, i, temp_dir) 
        for i, chunk in enumerate(file_chunks)
    ]
    
    chunk_paths = []
    total_records = 0
    total_skipped = 0
    
    with Pool(processes=args.nprocs) as pool:
        if args.progress:
            results_iterable = tqdm(
                pool.starmap(process_file_chunk, pool_args), 
                total=len(pool_args),
                desc="Processing Chunks"
            )
        else:
            results_iterable = pool.starmap(process_file_chunk, pool_args)
            
        for (chunk_path, records_count, skipped_count) in results_iterable:
            if chunk_path:
                chunk_paths.append(chunk_path)
                total_records += records_count
            total_skipped += skipped_count

    if not chunk_paths:
        shutil.rmtree(temp_dir)
        sys.exit(f"Error: No interactions were processed (Skipped {total_skipped}). Check pickle files and NIS v2.0 mode.")

    print(f"\nSuccessfully aggregated {len(chunk_paths)} data chunks.")
    print(f"Found {total_records} valid v2.0 interactions.")
    if total_skipped > 0:
        print(f"Skipped {total_skipped} records (check warnings above).")

    # --- 3. Stitch Parquet files ---
    print(f"Stitching {len(chunk_paths)} chunks into final file: {args.outfile}")
    
    try:
        schema = pq.read_schema(chunk_paths[0])
        
        with pq.ParquetWriter(args.outfile, schema, compression='snappy') as writer:
            iterator = tqdm(chunk_paths, desc="Stitching") if args.progress else chunk_paths
            
            for chunk_file in iterator:
                try:
                    table = pq.read_table(chunk_file)
                    writer.write_table(table)
                except Exception as e:
                    print(f"Warning: Could not read/write chunk {chunk_file}. Skipping. Error: {e}")
                
    except Exception as e:
        sys.exit(f"Error stitching Parquet files: {e}")
    
    finally:
        # --- 4. Clean up temp dir ---
        print(f"Cleaning up temporary directory: {temp_dir}")
        shutil.rmtree(temp_dir)

    end_time = time.time()
    print("Aggregation complete.")
    print(f"Total time: {end_time - start_time:.2f} seconds")
    
    # --- 5. Final Stats ---
    try:
        final_table = pq.read_table(args.outfile, columns=['type', 'nis_score'])
        print(f"\nFinal file '{args.outfile}' created successfully.")
        print(f"Total interactions processed: {len(final_table)}")
        if len(final_table) != total_records:
            print(f"Warning: Final count ({len(final_table)}) does not match expected ({total_records})! Stitching may have failed.")
        print(f"NIS Score (mean): {final_table['nis_score'].to_pandas().mean():.4f}")
    except Exception as e:
        print(f"Could not read final parquet file for stats: {e}")


if __name__ == "__main__":
    main()