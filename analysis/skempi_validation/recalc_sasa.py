import argparse
import pandas as pd
import freesasa
import os
import sys
import tempfile
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm

def parse_mapping_file(mapping_path):
    """
    Parses .mapping file.
    Returns dict: (chain, orig_resnum) -> clean_resnum (str)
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

def get_residue_sasa(result, chain, resnum):
    """
    Extracts SASA for a specific residue.
    """
    if not result:
        return 0.0
    areas = result.residueAreas()
    if chain not in areas:
        return 0.0
    res_str = str(resnum)
    if res_str in areas[chain]:
        return areas[chain][res_str].total
    return 0.0

def process_pdb_group(args):
    """
    Worker function to process a single PDB group.
    """
    pdb_id, group, pdb_dir = args
    pdb_path = os.path.join(pdb_dir, f"{pdb_id}.pdb")
    map_path = os.path.join(pdb_dir, f"{pdb_id}.mapping")
    
    # Prepare results (list of modified rows)
    results = []
    
    if not os.path.exists(pdb_path):
        # Return rows with 0.0 and error flag if needed, 
        # or just 0s as defaults
        for idx, row in group.iterrows():
            r = row.to_dict()
            r["recalc_complex_sasa"] = 0.0
            r["recalc_isolated_sasa"] = 0.0
            r["recalc_delta_sasa"] = 0.0
            results.append(r)
        return results

    # Parse mapping
    res_map = parse_mapping_file(map_path) if os.path.exists(map_path) else {}
    
    # Load Complex
    # Suppress freesasa warnings if possible or just let them spam (user has large log buffer)
    # freesasa.setVerbosity(freesasa.silent) # Only if available, safe to omit
    try:
        structure = freesasa.Structure(pdb_path)
        result_complex = freesasa.calc(structure)
    except Exception as e:
        # Failed to load/calc complex
        for idx, row in group.iterrows():
            r = row.to_dict()
            r["recalc_complex_sasa"] = 0.0
            r["recalc_isolated_sasa"] = 0.0
            r["recalc_delta_sasa"] = 0.0
            results.append(r)
        return results

    # Efficiently extract chains
    # Instead of reading PDB text repeatedly, read once
    pdb_content = []
    try:
        with open(pdb_path, 'r') as f:
            pdb_content = f.readlines()
    except:
        pass

    involved_chains = group["mut_chain"].unique()
    isolated_results = {}

    for chain in involved_chains:
        # Extract chain lines
        chain_lines = [line for line in pdb_content 
                       if (line.startswith("ATOM") or line.startswith("HETATM")) 
                       and len(line) > 21 and line[21] == chain]
        
        if not chain_lines:
            continue
            
        try:
            # Use a unique temp file per process/chain
            with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as tmp:
                tmp.writelines(chain_lines)
                tmp_path = tmp.name
            
            struct_iso = freesasa.Structure(tmp_path)
            res_iso = freesasa.calc(struct_iso)
            isolated_results[chain] = res_iso
            
            os.remove(tmp_path)
        except Exception:
            if 'tmp_path' in locals() and os.path.exists(tmp_path):
                os.remove(tmp_path)

    # Calculate values for each row
    for idx, row in group.iterrows():
        r = row.to_dict()
        mc = r["mut_chain"]
        mr_orig = str(r["mut_resnum"])
        
        # Map
        mr_clean = mr_orig
        if (mc, mr_orig) in res_map:
            mr_clean = res_map[(mc, mr_orig)]
            
        c_sasa = get_residue_sasa(result_complex, mc, mr_clean)
        
        i_sasa = 0.0
        if mc in isolated_results:
            i_sasa = get_residue_sasa(isolated_results[mc], mc, mr_clean)
            
        r["recalc_complex_sasa"] = c_sasa
        r["recalc_isolated_sasa"] = i_sasa
        r["recalc_delta_sasa"] = i_sasa - c_sasa
        results.append(r)

    return results

def main():
    parser = argparse.ArgumentParser(description="Recalculate SASA using FreeSASA (Parallel).")
    parser.add_argument("--hotspots", required=True)
    parser.add_argument("--pdb-dir", required=True)
    parser.add_argument("--outfile", required=True)
    parser.add_argument("--workers", type=int, default=100, help="Number of threads/processes")
    args = parser.parse_args()

    print(f"Reading {args.hotspots}...")
    df = pd.read_csv(args.hotspots)
    
    pdb_groups = df.groupby("pdb_id")
    tasks = []
    
    print(f"Preparing tasks for {len(pdb_groups)} PDBs...")
    for pdb_id, group in pdb_groups:
        tasks.append((pdb_id, group, args.pdb_dir))
        
    all_results = []
    print(f"Running with {args.workers} workers...")
    
    # Use ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(process_pdb_group, task): task[0] for task in tasks}
        
        for future in tqdm(as_completed(futures), total=len(tasks), desc="Processing PDBs"):
            try:
                res = future.result()
                all_results.extend(res)
            except Exception as e:
                print(f"Worker Error: {e}")

    # Reassemble DataFrame
    out_df = pd.DataFrame(all_results)
    
    # Ensure correct types if needed (though read_csv infers)
    # Re-calculate stats
    print("\n--- Recalculated SASA Statistics ---")
    if "classification" in out_df.columns:
        stats = out_df.groupby("classification")[["recalc_complex_sasa", "recalc_isolated_sasa", "recalc_delta_sasa"]].mean()
        print(stats)
    
    print(f"\nSaving {len(out_df)} rows to {args.outfile}...")
    out_df.to_csv(args.outfile, index=False)
    print("Done.")

if __name__ == "__main__":
    main()
