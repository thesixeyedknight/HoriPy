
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

def get_interactions_and_sasa(data):
    """
    Parses pickle data to build:
    1. Adjacency list: adj[(chain, resi)] = [ { 'partner': (c,r), 'nis': float, 'type': 'intra'/'inter' } ]
    2. SASA map: sasa[(chain, resi)] = float
    """
    adj = defaultdict(list)
    sasa_map = {}
    
    # 1. Residue Info (SASA)
    res_map = data.get("residues", {})
    for key, info in res_map.items():
        # key format "A_10"
        c, r = info['chain'], int(info['resi'])
        sasa_map[(c, r)] = info.get('sasa_total', 0.0)
        
    # 2. Interactions
    res_interactions = data.get("residue_interactions", {})
    for pair_key, pair_data in res_interactions.items():
        try:
            r1_key, r2_key = pair_key.split("__")
        except ValueError:
            continue
            
        r1_info = res_map.get(r1_key)
        r2_info = res_map.get(r2_key)
        if not r1_info or not r2_info: continue
        
        c1, n1 = r1_info['chain'], int(r1_info['resi'])
        c2, n2 = r2_info['chain'], int(r2_info['resi'])
        
        # Calculate NIS for this pair
        score = 0.0
        atomic_int_keys = pair_data.get("atomic_interaction_keys", [])
        for key in atomic_int_keys:
            atom_int = data.get("atomic_interactions", {}).get(key)
            if not atom_int: continue
            nis_val = atom_int.get("nis", {}).get("nis_score", 0.0)
            if nis_val: score += nis_val
            
        if score > 0:
            # Store edge
            adj[(c1, n1)].append({'partner': (c2, n2), 'nis': score, 'chain_partner': c2})
            adj[(c2, n2)].append({'partner': (c1, n1), 'nis': score, 'chain_partner': c1})
            
    return adj, sasa_map

def analyze_mutation_neighborhood(adj, sasa_map, mut_chain, mut_res, chains_A, chains_B):
    """
    Analyzes direct and indirect interactions for a specific mutation.
    chains_A, chains_B: sets of chain IDs for the two binding partners
    """
    
    # Identify which side the mutation is on
    if mut_chain in chains_A:
        self_chains = chains_A
        partner_chains = chains_B
    elif mut_chain in chains_B:
        self_chains = chains_B
        partner_chains = chains_A
    else:
        # Mutation is on a chain not involved in the defined A-B interface?
        return None

    # Stats
    res = {
        "mut_sasa": sasa_map.get((mut_chain, mut_res), 0.0),
        "direct_nis": 0.0,
        "direct_count": 0,
        "bridge_count": 0,
        "indirect_inner_nis": 0.0,
        "indirect_outer_nis": 0.0,
        "avg_bridge_sasa": 0.0
    }
    
    # 1. Direct Interactions
    neighbors = adj.get((mut_chain, mut_res), [])
    
    intra_chain_neighbors = []
    
    for edge in neighbors:
        p_c, p_r = edge['partner']
        nis = edge['nis']
        
        if p_c in partner_chains:
            res["direct_nis"] += nis
            res["direct_count"] += 1
        elif p_c in self_chains:
            # Candidate for bridge
            intra_chain_neighbors.append((p_c, p_r, nis))
            
    # 2. Indirect (Bridge) Interactions
    # A neighbor is a bridge if it interacts with Partner Chains
    valid_bridges = []
    
    for bridge_c, bridge_r, inner_score in intra_chain_neighbors:
        # Check interactions of the bridge residue
        bridge_neighbors = adj.get((bridge_c, bridge_r), [])
        
        outer_score = 0.0
        is_bridge = False
        
        for b_edge in bridge_neighbors:
            # Check if bridge connects to PARTNER
            if b_edge['chain_partner'] in partner_chains:
                outer_score += b_edge['nis']
                is_bridge = True
                
        if is_bridge:
            res["bridge_count"] += 1
            res["indirect_inner_nis"] += inner_score
            res["indirect_outer_nis"] += outer_score
            valid_bridges.append((bridge_c, bridge_r))

    if valid_bridges:
        sasa_sum = sum(sasa_map.get(b, 0.0) for b in valid_bridges)
        res["avg_bridge_sasa"] = sasa_sum / len(valid_bridges)
        
    return res

def find_best_chain_mapping(data, mutations, use_clean_res=False):
    # ... (Same logic as smart_join_skempi)
    AA3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    }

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
    
    from itertools import permutations
    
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
                
            mwt = mut['mut_from'] 
            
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
    Parses .mapping file. (Same as smart_join_skempi.py)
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

import traceback

def process_pdb_group(args):
    pdb_id, group, pkl_path, pdb_dir = args
    results = []
    
    # Default failure result
    def fail_row(row, status):
        r = row.to_dict()
        r["join_status"] = status
        # Fill zeros
        for k in ["mut_sasa", "direct_nis", "direct_count", "bridge_count", 
                  "indirect_inner_nis", "indirect_outer_nis", "avg_bridge_sasa"]:
            r[k] = 0.0
        return r

    if not pkl_path:
        return [fail_row(r, "pkl_missing") for _, r in group.iterrows()]

    try:
        with open(pkl_path, 'rb') as f:
            data = pickle.load(f)
    except Exception:
        return [fail_row(r, "pkl_error") for _, r in group.iterrows()]

    # --- RESIDUE MAPPING (Label -> Clean PDB) ---
    res_map_dict = {}
    if pdb_dir:
        mapping_file = os.path.join(pdb_dir, f"{pdb_id}.mapping")
        if os.path.exists(mapping_file):
            res_map_dict = parse_mapping_file(mapping_file)

    # Mapping
    unique_muts = group[['mut_chain', 'mut_resnum', 'mut_from']].drop_duplicates()
    mut_list = unique_muts.to_dict('records')
    
    # Apply residue mapping to mut_list for chain mapping logic
    for m in mut_list:
        mc = m['mut_chain']
        mr = str(m['mut_resnum']) # CSV provides int, convert to str for lookup
        
        # Default: assume no change
        m['clean_resnum'] = m['mut_resnum']
        
        if (mc, mr) in res_map_dict:
             clean_str = res_map_dict[(mc, mr)]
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

    # Build Graph & SASA Map
    adj, sasa_map = get_interactions_and_sasa(data)

    for idx, row in group.iterrows():
        r = row.to_dict()
        r["join_status"] = status
        
        # Map chains
        mapped_A = {chain_map.get(c, c) for c in row["chains_A"]}
        mapped_B = {chain_map.get(c, c) for c in row["chains_B"]}
        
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
        
        # Analyze using CLEAN coordinates
        analysis = analyze_mutation_neighborhood(adj, sasa_map, mapped_mc, m_res_clean, mapped_A, mapped_B)
        
        if analysis:
            r.update(analysis)
        else:
            # Mutation on irrelevant chain?
            for k in ["mut_sasa", "direct_nis", "direct_count", "bridge_count", 
                      "indirect_inner_nis", "indirect_outer_nis", "avg_bridge_sasa"]:
                r[k] = 0.0
            
        results.append(r)
        
    return results

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--labels", required=True)
    parser.add_argument("--pkl-dir", required=True)
    parser.add_argument("--pdb-dir", help="Directory containing .mapping files (optional)")
    parser.add_argument("--outfile", default="skempi_horipy_eval_indirect.parquet")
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
    
    for pdb_id, group in by_pdb:
        pid = pdb_id.upper()
        pkl_path = pkl_map.get(pid)
        # Pass pdb_dir to worker
        tasks.append((pdb_id, group.copy(), pkl_path, args.pdb_dir))
        
    print(f"Processing {len(tasks)} PDB groups with {args.num_workers} workers...")
    
    all_results = []
    
    with ProcessPoolExecutor(max_workers=args.num_workers) as executor:
        futures = {executor.submit(process_pdb_group, task): task[0] for task in tasks}
        
        for future in tqdm(as_completed(futures), total=len(tasks), desc="Indirect Analysis"):
            try:
                res = future.result()
                all_results.extend(res)
            except Exception as e:
                print(f"Error: {e}")
                traceback.print_exc()

    # Save
    if not all_results:
        print("No results generated.")
        return

    out_df = pd.DataFrame(all_results)
    print(f"Saving {len(out_df)} rows to {args.outfile}")
    out_df.to_parquet(args.outfile)
    
    # Quick sanity check
    print(out_df["join_status"].value_counts())
    print("\nOverview:")
    print(out_df[["mut_sasa", "direct_nis", "indirect_inner_nis", "indirect_outer_nis"]].describe())

if __name__ == "__main__":
    main()
