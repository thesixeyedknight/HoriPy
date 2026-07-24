#!/usr/bin/env python3
"""
make_titan_standardized_v2.py

Generates "Standardized" PDB files for the Titan HR dataset.
- Fixes merged numbers (1.00100.00).
- Adds calculated Element Symbol (Column 12).
- INJECTS CHAIN 'A' if missing (fixes the 11-column bug).
- STRICTLY formats coordinates.
"""

import argparse
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

# Try to import tqdm for progress bar
try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterable, total=None, desc=""):
        for item in iterable:
            yield item

def read_manifest(manifest_path):
    proteins = {}
    with open(manifest_path, "r") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            pid = row["protein_id"]
            if pid not in proteins:
                proteins[pid] = []
            row["is_native"] = int(row["is_native"])
            row["decoy_index"] = int(row["decoy_index"])
            proteins[pid].append(row)
    return proteins

def get_element_from_name(atom_name):
    name = atom_name.strip()
    if not name: return "  "
    if name[0].isdigit(): raw_el = name[1:]
    else: raw_el = name
    element = ""
    for char in raw_el:
        if char.isalpha(): element += char
        else: break
    return f"{element[:2].upper():>2}"

def format_standard_line(record, serial, atom, res, chain, seq, x, y, z):
    """
    Constructs a 12-column PDB line.
    Enforces a visible Chain ID to ensure column counts match expectations.
    """
    # FIX: If chain is empty space, force it to 'A' so it counts as a column
    if not chain.strip():
        chain = 'A'

    element = get_element_from_name(atom)
    
    return (
        f"{record:<6}{serial:>5} {atom:<4} {res:>3} {chain:1}{seq:>4}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}\n"
    )

def process_native_task(src_path, dst_path):
    try:
        with open(src_path, 'r') as f_in, open(dst_path, 'w') as f_out:
            for line in f_in:
                if not line.startswith(("ATOM", "HETATM")):
                    f_out.write(line)
                    continue
                try:
                    record = line[0:6].strip()
                    serial = line[6:11].strip()
                    atom = line[12:16] 
                    res = line[17:20].strip()
                    chain = line[21]
                    seq = line[22:26].strip()
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    
                    new_line = format_standard_line(record, serial, atom, res, chain, seq, x, y, z)
                    f_out.write(new_line)
                except ValueError:
                    continue
        return True, None
    except Exception as e:
        return False, f"Native error {src_path}: {e}"

def process_decoy_task(protein_id, decoy_index, workdir, output_path):
    llabel_path = os.path.join(workdir, f"{protein_id}.llabel.pdb")
    coord_path = os.path.join(workdir, f"{protein_id}.{decoy_index}.coord.pdb")

    try:
        with open(llabel_path) as fl, open(coord_path) as fc:
            l_lines = fl.readlines()
            c_lines = fc.readlines()

        c_start = 1 if c_lines and c_lines[0].startswith("HEADER") else 0
        
        with open(output_path, 'w') as out:
            if c_start == 1:
                out.write(c_lines[0])

            for i, l_line in enumerate(l_lines):
                c_idx = i + c_start
                if c_idx >= len(c_lines): break
                c_line = c_lines[c_idx]

                if l_line.startswith("ATOM"):
                    try:
                        record = l_line[0:6].strip()
                        serial = l_line[6:11].strip()
                        atom = l_line[12:16]
                        res = l_line[17:20].strip()
                        chain = l_line[21] # Often empty in decoys
                        seq = l_line[22:26].strip()

                        parts = c_line.strip().split()
                        if len(parts) < 3: continue
                        x, y, z = float(parts[0]), float(parts[1]), float(parts[2])

                        # This function now handles the empty chain injection
                        new_line = format_standard_line(record, serial, atom, res, chain, seq, x, y, z)
                        out.write(new_line)
                    except ValueError:
                        continue
                else:
                    out.write(l_line)
        return True, None
    except Exception as e:
        return False, f"Decoy error {output_path}: {e}"

def worker(task):
    kind = task[0]
    if kind == 'native': return process_native_task(task[1], task[2])
    elif kind == 'decoy': return process_decoy_task(task[1], task[2], task[3], task[4])

def main():
    parser = argparse.ArgumentParser(description="Titan PDB Generator (Chain Fix)")
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output-root", required=True)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    manifest = read_manifest(args.manifest)
    tasks = []
    
    for pid, rows in manifest.items():
        out_dir = os.path.join(args.output_root, pid)
        os.makedirs(out_dir, exist_ok=True)
        decoy_dir = rows[0]["decoy_dir"]

        natives = [r for r in rows if r["is_native"] == 1]
        if natives:
            src = os.path.join(decoy_dir, f"{pid}.native.pdb")
            dst = os.path.join(out_dir, f"{pid}_native.pdb")
            if os.path.exists(src):
                if not os.path.exists(dst) or args.overwrite:
                    tasks.append(('native', src, dst))

        decoys = [r for r in rows if r["is_native"] == 0]
        for d in decoys:
            idx = d["decoy_index"]
            dst = os.path.join(out_dir, f"{pid}_decoy_{idx:04d}.pdb")
            if not os.path.exists(dst) or args.overwrite:
                tasks.append(('decoy', pid, idx, decoy_dir, dst))

    print(f"Processing {len(tasks)} files...")
    
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(worker, t) for t in tasks]
        for _ in tqdm(as_completed(futures), total=len(futures)):
            pass

    print("Done.")

if __name__ == "__main__":
    main()