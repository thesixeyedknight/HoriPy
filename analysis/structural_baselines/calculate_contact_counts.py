
import os
import sys
import argparse
import pandas as pd
import numpy as np
from scipy.spatial import KDTree
from concurrent.futures import ProcessPoolExecutor, as_completed
import re
import time
from tqdm import tqdm

# Constants
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(SCRIPT_DIR, "clean_benchmark.csv")
OUTPUT_CSV = os.path.join(SCRIPT_DIR, "contact_counts_clean.csv")
CUTOFF_DIST = 4.0
NUM_WORKERS = 256

# Parsing helpers from parse_skempi_csv.py
def split_pdb_chainsets(pdb_field: str):
    if not isinstance(pdb_field, str):
        return None, [], []
    toks = pdb_field.strip().split('_')
    if len(toks) < 3:
        if len(toks) == 1:
            pid = toks[0][:4]
            return pid, [], []
        return toks[0][:4], list(toks[-2]), list(toks[-1])
    pid = toks[0][:4]
    setA = list(toks[1])
    setB = list(toks[2])
    return pid, setA, setB

def parse_mutation(mut_str: str):
    if not isinstance(mut_str, str):
        return None
    s = mut_str.strip()
    m = re.match(r'^([A-Z])([A-Za-z])(\d+)([A-Za-z]?)([A-Z])$', s)
    if not m:
        return None
    orig, chain, num, ins, mut = m.groups()
    return orig, chain, int(num), (ins or ''), mut

def parse_mapping_file(mapping_path):
    """
    Parses .mapping file.
    Format: AA Chain OrigRes CleanRes
    Example: CYS E 1 1
    Returns: dict { (chain, orig_res_str): clean_res_str }
    Same logic as smart_join_skempi.py::parse_mapping_file, ported here so the
    structural contact-count baselines resolve residues against the same
    numbering scheme the main HORI-EN SKEMPI join already uses.
    """
    mapping = {}
    try:
        with open(mapping_path, 'r') as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 4:
                    chain = parts[1]
                    orig = parts[2]
                    clean = parts[3]
                    mapping[(chain, orig)] = clean
    except Exception:
        pass
    return mapping

def parse_pdb_custom(path):
    structure = {}  # chain -> (resnum,ins) -> atoms list

    with open(path, 'r') as f:
        for line in f:
            if line.startswith('ATOM'):
                try:
                    chain = line[21]
                    resnum_str = line[22:26].strip()
                    resnum = int(resnum_str)
                    ins = line[26].strip()

                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])

                    if chain not in structure:
                        structure[chain] = {}

                    key = (resnum, ins)
                    if key not in structure[chain]:
                        structure[chain][key] = []

                    structure[chain][key].append([x, y, z])
                except Exception:
                    continue
    return structure

def resolve_mut_atoms(structure, mapping, mut_chain, mut_resnum, mut_ins):
    """
    Try direct (original-numbering) lookup first; if absent, fall back to the
    mapping-file-based clean-numbering translation (same fallback order used
    downstream elsewhere in the pipeline: direct match preferred, mapping used
    only when the direct lookup fails).
    """
    key = (mut_resnum, mut_ins)
    if mut_chain in structure and key in structure[mut_chain]:
        return structure[mut_chain][key], 'direct'

    if mapping:
        clean_str = mapping.get((mut_chain, str(mut_resnum)))
        if clean_str is not None:
            try:
                clean_resnum = int(clean_str)
            except ValueError:
                clean_resnum = None
            if clean_resnum is not None:
                key2 = (clean_resnum, mut_ins)
                if mut_chain in structure and key2 in structure[mut_chain]:
                    return structure[mut_chain][key2], 'mapped'
    return [], None

def process_pdb_group(pdb_field, mutations, pdb_dir):
    pdb_id_base, setA, setB = split_pdb_chainsets(pdb_field)

    pdb_path = os.path.join(pdb_dir, f"{pdb_field}.pdb")
    if not os.path.exists(pdb_path):
        pdb_path = os.path.join(pdb_dir, f"{pdb_id_base}.pdb")
        if not os.path.exists(pdb_path):
            return []

    mapping_path = os.path.join(pdb_dir, f"{pdb_id_base}.mapping")
    mapping = parse_mapping_file(mapping_path) if os.path.exists(mapping_path) else {}

    try:
        structure = parse_pdb_custom(pdb_path)
    except Exception:
        return []

    chain_coords = {}
    for c in structure:
        coords = []
        for r in structure[c]:
            coords.extend(structure[c][r])
        chain_coords[c] = np.array(coords) if coords else np.empty((0, 3))

    results = []

    for idx, row in mutations.iterrows():
        mut_str = row['Mutation(s)_PDB']
        parsed = parse_mutation(mut_str)
        if not parsed:
            results.append({'idx': idx, 'contact_count': None, 'error': 'parse_error', 'resolve_mode': None})
            continue

        orig, mut_chain, mut_resnum, mut_ins, mut_aa = parsed

        partners = []
        if mut_chain in setA:
            partners = setB
        elif mut_chain in setB:
            partners = setA
        else:
            results.append({'idx': idx, 'contact_count': None, 'error': 'chain_not_in_sets', 'resolve_mode': None})
            continue

        mut_atoms, mode = resolve_mut_atoms(structure, mapping, mut_chain, mut_resnum, mut_ins)

        if not mut_atoms:
            results.append({'idx': idx, 'contact_count': None, 'error': 'residue_missing', 'resolve_mode': None})
            continue

        mut_coords = np.array(mut_atoms)

        partner_coords_list = []
        for pc in partners:
            if pc in chain_coords and len(chain_coords[pc]) > 0:
                partner_coords_list.append(chain_coords[pc])

        if not partner_coords_list:
            results.append({'idx': idx, 'contact_count': 0, 'error': None, 'resolve_mode': mode})
            continue

        all_partner_coords = np.concatenate(partner_coords_list)

        tree = KDTree(all_partner_coords)
        indices_list = tree.query_ball_point(mut_coords, r=CUTOFF_DIST)

        contact_indices = set()
        for sublist in indices_list:
            for i in sublist:
                contact_indices.add(i)

        count = len(contact_indices)
        results.append({'idx': idx, 'contact_count': count, 'error': None, 'resolve_mode': mode})

    return results

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default=CSV_PATH)
    parser.add_argument("--output", default=OUTPUT_CSV)
    parser.add_argument("--pdb-dir", required=True,
                         help="Directory of downloaded SKEMPI2 structures + .mapping files "
                              "(same directory passed to smart_join_skempi.py --pdb-dir).")
    args = parser.parse_args()
    csv_path, output_csv, pdb_dir = args.input, args.output, args.pdb_dir

    if not os.path.exists(csv_path):
        print(f"CSV not found: {csv_path}")
        sys.exit(1)

    df = pd.read_csv(csv_path)
    df.columns = [c.lstrip('#').strip() for c in df.columns]

    grouped = df.groupby('Pdb')

    tasks = []
    for pdb_field, group in grouped:
        tasks.append((pdb_field, group.copy(), pdb_dir))

    print(f"Processing {len(tasks)} PDB groups with {NUM_WORKERS} workers...")

    final_results = []

    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as executor:
        futures = {executor.submit(process_pdb_group, *t): t[0] for t in tasks}

        for future in tqdm(as_completed(futures), total=len(tasks)):
            pdb_f = futures[future]
            try:
                res = future.result()
                final_results.extend(res)
            except Exception as e:
                print(f"Error on {pdb_f}: {e}")

    res_df = pd.DataFrame(final_results)
    res_map = res_df.set_index('idx')['contact_count']
    mode_map = res_df.set_index('idx')['resolve_mode']
    err_map = res_df.set_index('idx')['error']

    df['contact_count'] = df.index.map(res_map)
    df['resolve_mode'] = df.index.map(mode_map)
    df['contact_error'] = df.index.map(err_map)

    df.to_csv(output_csv, index=False)
    print(f"Saved contact counts to {output_csv}")
    print("resolve_mode counts:")
    print(df['resolve_mode'].value_counts(dropna=False))
    print("error counts:")
    print(df['contact_error'].value_counts(dropna=False))

if __name__ == "__main__":
    main()
