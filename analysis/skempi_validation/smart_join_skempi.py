
import argparse
import os
import sys
import pickle
import pandas as pd
import numpy as np
from collections import defaultdict
from itertools import permutations
from glob import glob
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm

# AA Map 3 to 1
AA3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}

def safe_get(d, *path, default=None):
    cur = d
    for k in path:
        if isinstance(cur, dict) and k in cur:
            cur = cur[k]
        else:
            return default
    return cur

def aggregate_per_residue_features(data, chains_A, chains_B):
    """
    Collects per-residue NIS features for residues in chains_A interacting with chains_B.
    features: "max_nis", "sum_nis", "count"
    """
    feats = defaultdict(lambda: {"max_nis": 0.0, "sum_nis": 0.0, "count": 0})
    
    res_map = data.get("residues", {})
    
    chains_A_set = set(chains_A)
    chains_B_set = set(chains_B)
    
    # Iterate all residue pairs
    res_interactions = data.get("residue_interactions", {})
    
    for pair_key, pair_data in res_interactions.items():
        try:
            r1_key, r2_key = pair_key.split("__")
        except ValueError:
            continue
            
        r1_info = res_map.get(r1_key)
        r2_info = res_map.get(r2_key)
        
        if not r1_info or not r2_info:
            continue
            
        c1, n1 = r1_info['chain'], r1_info['resi']
        c2, n2 = r2_info['chain'], r2_info['resi']
        
        # Check interaction direction 1->2 (c1 in A, c2 in B)
        if c1 in chains_A_set and c2 in chains_B_set:
            # Aggregate for c1 (A)
            stats1 = feats[(c1, int(n1))]
            # Aggregate for c2 (B) - ALSO CREDIT B!
            stats2 = feats[(c2, int(n2))]

            atomic_int_keys = pair_data.get("atomic_interaction_keys", [])
            for key in atomic_int_keys:
                atom_int = data.get("atomic_interactions", {}).get(key)
                if not atom_int: continue
                
                nis_data = atom_int.get("nis", {})
                score = nis_data.get("nis_score", 0.0)
                
                if score is not None:
                     # For c1
                     stats1["sum_nis"] += score
                     if score > stats1["max_nis"]:
                         stats1["max_nis"] = score
                     stats1["count"] += 1
                     
                     # For c2
                     stats2["sum_nis"] += score
                     if score > stats2["max_nis"]:
                         stats2["max_nis"] = score
                     stats2["count"] += 1

        # Check interaction direction 2->1 (c2 in A, c1 in B)
        elif c2 in chains_A_set and c1 in chains_B_set:
            # Aggregate for c2 (A)
            stats2 = feats[(c2, int(n2))]
            # Aggregate for c1 (B)
            stats1 = feats[(c1, int(n1))]

            atomic_int_keys = pair_data.get("atomic_interaction_keys", [])
            for key in atomic_int_keys:
                atom_int = data.get("atomic_interactions", {}).get(key)
                if not atom_int: continue

                nis_data = atom_int.get("nis", {})
                score = nis_data.get("nis_score", 0.0)

                if score is not None:
                     # For c2
                     stats2["sum_nis"] += score
                     if score > stats2["max_nis"]:
                         stats2["max_nis"] = score
                     stats2["count"] += 1

                     # For c1
                     stats1["sum_nis"] += score
                     if score > stats1["max_nis"]:
                         stats1["max_nis"] = score
                     stats1["count"] += 1
                     
    return feats

def find_best_chain_mapping(data, mutations, use_clean_res=False):
    """
    mutations: list of dicts { 'mut_chain': 'E', 'mut_resnum': 45, 'mut_from': 'A', 'clean_resnum': 45 }
    data: pickle data
    Returns: dict { label_chain: pickle_chain } or None if failed
    """
    pickle_chains = {r['chain'] for r in data.get('residues', {}).values()}
    label_chains = {m['mut_chain'] for m in mutations}
    
    if pickle_chains == label_chains:
        return {c: c for c in label_chains}
        
    if len(label_chains) > len(pickle_chains):
        return None
        
    p_chain_list = list(pickle_chains)
    l_chain_list = list(label_chains)
    
    best_map = None
    best_score = -1 
    
    for p_perm in permutations(p_chain_list, len(l_chain_list)):
        current_map = dict(zip(l_chain_list, p_perm))
        
        valid_muts = 0
        total_muts = 0
        
        for mut in mutations:
            mc = mut['mut_chain']
            
            # Use mapped resnum if available and requested
            if use_clean_res and 'clean_resnum' in mut:
                mr = int(mut['clean_resnum'])
            else:
                mr = int(mut['mut_resnum'])
                
            mwt = mut['mut_from'] # 1-letter
            
            pc = current_map[mc]
            key = f"{pc}_{mr}"
            res_info = data['residues'].get(key)
            
            if res_info:
                resn_3 = res_info['resn']
                resn_1 = AA3TO1.get(resn_3, 'X')
                if resn_1 == mwt:
                    valid_muts += 1
            total_muts += 1

        if total_muts > 0:
            score = valid_muts / total_muts
        else:
            score = 0
            
        if score > best_score:
            best_score = score
            best_map = current_map
            
        if best_score == 1.0:
            break
            
    if best_score > 0.5:
        return best_map
    
    return None


def parse_mapping_file(mapping_path):
    """
    Parses .mapping file.
    Format: AA Chain OrigRes CleanRes
    Example: CYS E 1 1
    Returns: dict { (chain, orig_res_str): (chain, clean_res_str) }
    """
    mapping = {}
    try:
        with open(mapping_path, 'r') as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 4:
                    # parts[1] = Chain
                    # parts[2] = Orig Residue Number (as in Label/CSV)
                    # parts[3] = Clean Residue Number (as in PDB/Pickle)
                    
                    # Store as string to avoid int casting issues if there are insertion codes?
                    # SKEMPI CSV uses integer residue numbers mostly, sometimes insertion codes? 
                    # parse_skempi_csv parsing:
                    # (\d+)([A-Za-z]?) -> int(num), ins
                    # Here mapping file clean res might be just number.
                    # Let's assume strings for safety, but our Join uses int for resnums usually.
                    
                    chain = parts[1]
                    orig = parts[2]
                    clean = parts[3]
                    
                    mapping[(chain, orig)] = clean
    except Exception:
        pass
    return mapping

def process_pdb_group(args):
    """
    Worker function to process a single PDB group.
    args: (pdb_id, group_df, pkl_path, pdb_dir)
    Returns: list of dicts (results for this PDB)
    """
    pdb_id, group, pkl_path, pdb_dir = args
    results = []
    
    # helper for failure
    def fail_all(status):
        res_list = []
        for idx, row in group.iterrows():
            r = row.to_dict()
            r["join_status"] = status
            r["res_sum_nis"] = 0.0
            r["res_max_nis"] = 0.0
            r["res_cross_count"] = 0
            res_list.append(r)
        return res_list

    if not pkl_path:
        return fail_all("pkl_missing")

    try:
        with open(pkl_path, 'rb') as f:
            data = pickle.load(f)
    except Exception:
        return fail_all("pkl_error")
        
    # --- RESIDUE MAPPING (Label -> Clean PDB) ---
    res_map_dict = {}
    if pdb_dir:
        mapping_file = os.path.join(pdb_dir, f"{pdb_id}.mapping")
        if os.path.exists(mapping_file):
            res_map_dict = parse_mapping_file(mapping_file)
            
    # Prepare mutations for Chain Mapping
    # We must apply residue mapping logic to the mutation list used for verification
    unique_muts = group[['mut_chain', 'mut_resnum', 'mut_from']].drop_duplicates()
    mut_list = unique_muts.to_dict('records')
    
    # If we have a residue map, we update the 'mut_resnum' in mut_list to the Clean ID
    # This allows find_best_chain_mapping to find the residue in the Pickle (which uses Clean IDs)
    
    for m in mut_list:
        mc = m['mut_chain']
        mr = str(m['mut_resnum']) # CSV provides int, convert to str for lookup
        
        # Default: assume no change
        m['clean_resnum'] = m['mut_resnum']
        
        if (mc, mr) in res_map_dict:
             clean_str = res_map_dict[(mc, mr)]
             # Attempt convert to int if possible, usually yes
             try:
                 m['clean_resnum'] = int(clean_str)
             except:
                 m['clean_resnum'] = clean_str
                 
    pickle_chains = {r['chain'] for r in data.get('residues', {}).values()}
    
    # Pass mut_list where we use 'clean_resnum' for validation
    chain_map = find_best_chain_mapping(data, mut_list, use_clean_res=True)
    
    if not chain_map:
         status = "mapping_failed"
         chain_map = {c: c for c in set(group['mut_chain'])}
    else:
         status = "ok"
         
    # Infer remaining chains
    all_label_chains = set()
    for c_list in group["chains_A"]:
        all_label_chains.update(c_list)
    for c_list in group["chains_B"]:
        all_label_chains.update(c_list)
        
    mapped_labels = set(chain_map.keys())
    mapped_pickles = set(chain_map.values())
    
    unmapped_labels = sorted(list(all_label_chains - mapped_labels))
    unmapped_pickles = sorted(list(pickle_chains - mapped_pickles))
    
    for l_c, p_c in zip(unmapped_labels, unmapped_pickles):
        chain_map[l_c] = p_c

    # Aggregate features
    agg_cache = {}

    for idx, row in group.iterrows():
        r = row.to_dict()
        r["join_status"] = status
        
        # Map chains
        mapped_A = [chain_map.get(c, c) for c in row["chains_A"]]
        mapped_B = [chain_map.get(c, c) for c in row["chains_B"]]
        
        cache_key = (tuple(sorted(mapped_A)), tuple(sorted(mapped_B)))
        
        if cache_key not in agg_cache:
            agg_cache[cache_key] = aggregate_per_residue_features(data, mapped_A, mapped_B)
        
        feats_map = agg_cache[cache_key]
        
        m_chain = row["mut_chain"]
        m_res_orig = row["mut_resnum"]
        
        # 1. Map Residue Number (Orig -> Clean)
        m_res_clean = m_res_orig
        
        # Lookup using string key
        map_key = (m_chain, str(m_res_orig))
        if map_key in res_map_dict:
            try:
                m_res_clean = int(res_map_dict[map_key])
            except:
                pass
                
        # 2. Map Chain (Label -> Pickle)
        mapped_mc = chain_map.get(m_chain, m_chain)
        
        # Look up in features using (PickleChain, CleanResNum)
        f = feats_map.get((mapped_mc, m_res_clean))
        if f:
            r["res_sum_nis"] = f["sum_nis"]
            r["res_max_nis"] = f["max_nis"]
            r["res_cross_count"] = f["count"]
        else:
            r["res_sum_nis"] = 0.0
            r["res_max_nis"] = 0.0
            r["res_cross_count"] = 0
            
        results.append(r)
        
    return results

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--labels", required=True)
    parser.add_argument("--pkl-dir", required=True)
    parser.add_argument("--pdb-dir", help="Directory containing .mapping files (optional)")
    parser.add_argument("--outfile", default="skempi_smart_joined.parquet")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--num-workers", type=int, default=16)
    args = parser.parse_args()
    
    print(f"Loading labels from {args.labels}...")
    labels = pd.read_parquet(args.labels)
    by_pdb = labels.groupby("pdb_id")
    
    print(f"Scanning pickles in {args.pkl_dir}...")
    pkl_map = {Path(p).stem.split('_')[0].upper(): p for p in glob(os.path.join(args.pkl_dir, "*.pkl"))}
    
    if args.pdb_dir:
        print(f"Using mapping files from {args.pdb_dir}...")
    
    tasks = []
    processed_count = 0
    
    for pdb_id, group in by_pdb:
        if args.limit and processed_count >= args.limit:
            break
        processed_count += 1
        
        pid = pdb_id.upper()
        pkl_path = pkl_map.get(pid)
        # Pass pdb_dir to worker
        tasks.append((pdb_id, group.copy(), pkl_path, args.pdb_dir))

        
    print(f"Processing {len(tasks)} PDB groups with {args.num_workers} workers...")
    
    all_results = []
    
    with ProcessPoolExecutor(max_workers=args.num_workers) as executor:
        futures = {executor.submit(process_pdb_group, task): task[0] for task in tasks}
        
        for future in tqdm(as_completed(futures), total=len(tasks), desc="Joining"):
            pdb_id = futures[future]
            try:
                res = future.result()
                all_results.extend(res)
            except Exception as e:
                print(f"Error processing {pdb_id}: {e}")

    # Save
    if not all_results:
        print("No results generated.")
        return

    out_df = pd.DataFrame(all_results)
    print(f"Saving {len(out_df)} rows to {args.outfile}")
    out_df.to_parquet(args.outfile)
    
    # stats
    print(out_df["join_status"].value_counts())

if __name__ == "__main__":
    main()
