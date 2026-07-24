#!/usr/bin/env python3
"""
sample_titan_decoys.py

For a selected subset of Titan HR proteins, choose up to N decoys per protein
(plus the native) in a RMSD-aware manner and write a manifest.

Input:
    - Subset file from select_titan_proteins.py (TSV)
        protein_id  num_residues  num_decoys  length_bin
    - Titan decoy root directory containing per-protein subdirectories:
        <root>/<protein_id>/
            <protein_id>.native.pdb
            <protein_id>.rmsd
            <protein_id>.llabel.pdb
            <protein_id>.rlabel.pdb
            <protein_id>.<X>.coord.pdb

Output:
    - Manifest TSV with one row per structure (native + selected decoys):
        protein_id  is_native  decoy_index  rmsd_ca  pdb_type_hint  decoy_dir

Usage example:

    python sample_titan_decoys.py \
        --subset-file titanHR_dataset/titan_subset_proteins.txt \
        --decoy-root titanHR_dataset/HRDecoys_root \
        --output titanHR_dataset/titan_subset_manifest.tsv \
        --decoys-per-protein 300 \
        --seed 42
"""

import argparse
import os
import random
from dataclasses import dataclass
from typing import List, Tuple, Dict


@dataclass
class Decoy:
    index: int
    rmsd: float


def read_subset(path: str) -> List[str]:
    """Read titan_subset_proteins.txt and return list of protein_ids."""
    protein_ids: List[str] = []
    with open(path, "r") as f:
        header = f.readline()
        if not header:
            raise ValueError(f"{path} is empty or missing header.")
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if not parts:
                continue
            protein_ids.append(parts[0])
    return protein_ids


def parse_rmsd_file(path: str) -> List[Decoy]:
    """
    Parse <protein>.rmsd file.

    We assume each non-empty line corresponds to one decoy, and that the line
    contains at least one floating-point value representing the CA RMSD.
    Decoy indices are inferred as 1-based line numbers in the order encountered.
    """
    decoys: List[Decoy] = []
    with open(path, "r") as f:
        for i, line in enumerate(f, start=1):
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            rmsd_val = None
            for token in parts:
                try:
                    rmsd_val = float(token)
                    break
                except ValueError:
                    continue
            if rmsd_val is None:
                # No float found on this line; skip
                continue
            decoys.append(Decoy(index=i, rmsd=rmsd_val))
    if not decoys:
        raise ValueError(f"No decoys parsed from RMSD file {path}")
    return decoys


def make_bin_specs(decoys_per_protein: int) -> List[Tuple[str, float, float, int]]:
    """
    Define RMSD bins and target counts per bin.

    Bins:
        0–2 Å   (~27% of budget)
        2–4 Å   (~30%)
        4–6 Å   (~27%)
        >=6 Å   (~16%)

    We scale these proportions to decoys_per_protein and ensure the total
    requested count does not exceed decoys_per_protein.
    """
    # Fractions should sum to ~1
    fractions = [0.27, 0.30, 0.27, 0.16]
    # Raw counts
    raw_counts = [int(round(decoys_per_protein * f)) for f in fractions]
    # Adjust counts to sum exactly to decoys_per_protein
    diff = decoys_per_protein - sum(raw_counts)
    # If diff != 0, adjust the first bins slightly
    i = 0
    while diff != 0 and 0 <= i < len(raw_counts):
        if diff > 0:
            raw_counts[i] += 1
            diff -= 1
        else:
            if raw_counts[i] > 0:
                raw_counts[i] -= 1
                diff += 1
        i = (i + 1) % len(raw_counts)

    # Final bin specs: (name, low, high, target_count)
    # Note: high is exclusive for the first three bins, inclusive for the last.
    specs = [
        ("0-2", 0.0, 2.0, raw_counts[0]),
        ("2-4", 2.0, 4.0, raw_counts[1]),
        ("4-6", 4.0, 6.0, raw_counts[2]),
        (">=6", 6.0, float("inf"), raw_counts[3]),
    ]
    return specs


def assign_bins(decoys: List[Decoy], bin_specs: List[Tuple[str, float, float, int]]) \
        -> Dict[str, List[Decoy]]:
    """
    Assign decoys to RMSD bins defined by bin_specs.

    bin_specs: list of (name, low, high, target_count)
    Returns mapping bin_name -> list of Decoy in that bin.
    """
    bins: Dict[str, List[Decoy]] = {name: [] for (name, _, _, _) in bin_specs}
    for d in decoys:
        placed = False
        for name, low, high, _ in bin_specs:
            if d.rmsd >= low and (d.rmsd < high or high == float("inf")):
                bins[name].append(d)
                placed = True
                break
        if not placed:
            # Should not happen, but if it does, drop the decoy
            continue
    return bins


def sample_decoys_for_protein(
    decoys: List[Decoy],
    decoys_per_protein: int,
    seed: int,
) -> List[Decoy]:
    """
    RMSD-aware sampling of decoys for a single protein.

    - If total decoys <= decoys_per_protein: return all decoys.
    - Otherwise:
        - Build RMSD bins and target counts.
        - Within each bin, sample up to the target count.
        - If some bins don't have enough decoys, redistribute leftover
          capacity to other bins that still have unused decoys.

    Returns a list of Decoy objects.
    """
    random.seed(seed)

    if len(decoys) <= decoys_per_protein:
        return decoys[:]  # all decoys

    bin_specs = make_bin_specs(decoys_per_protein)
    bins = assign_bins(decoys, bin_specs)

    selected: List[Decoy] = []
    selected_ids = set()

    # First pass: per-bin sampling according to targets
    leftover_capacity = 0
    per_bin_selected: Dict[str, List[Decoy]] = {}

    for name, low, high, target in bin_specs:
        bin_decoys = bins.get(name, [])
        if not bin_decoys or target <= 0:
            leftover_capacity += max(target, 0)
            per_bin_selected[name] = []
            continue

        if len(bin_decoys) <= target:
            chosen = bin_decoys[:]
            leftover_capacity += target - len(chosen)
        else:
            chosen = random.sample(bin_decoys, target)
        per_bin_selected[name] = chosen

    # Collect chosen decoys
    for name in per_bin_selected:
        for d in per_bin_selected[name]:
            if d.index not in selected_ids:
                selected.append(d)
                selected_ids.add(d.index)

    # Second pass: if we still have capacity (due to bins with too few decoys),
    # fill from any remaining decoys across bins.
    current_n = len(selected)
    if current_n < decoys_per_protein:
        remaining_needed = decoys_per_protein - current_n
        # Build pool of remaining decoys
        pool = [d for d in decoys if d.index not in selected_ids]
        if remaining_needed > 0 and pool:
            if len(pool) <= remaining_needed:
                extra = pool
            else:
                extra = random.sample(pool, remaining_needed)
            for d in extra:
                if d.index not in selected_ids:
                    selected.append(d)
                    selected_ids.add(d.index)

    # Final sanity cap
    if len(selected) > decoys_per_protein:
        selected = random.sample(selected, decoys_per_protein)

    return selected


def main():
    parser = argparse.ArgumentParser(
        description="Sample Titan HR decoys for a subset of proteins "
                    "in a RMSD-aware manner and write a manifest."
    )
    parser.add_argument(
        "--subset-file",
        required=True,
        help="TSV file from select_titan_proteins.py (titan_subset_proteins.txt).",
    )
    parser.add_argument(
        "--decoy-root",
        required=True,
        help="Root directory containing Titan HR per-protein decoy directories.",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV manifest listing native and selected decoys.",
    )
    parser.add_argument(
        "--decoys-per-protein",
        type=int,
        default=300,
        help="Maximum number of decoys to select per protein (default: 300).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for sampling (default: 42).",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="If set, error out when files/directories are missing. "
             "Otherwise, skip problematic proteins/decoys with warnings.",
    )
    args = parser.parse_args()

    # Read subset protein IDs
    protein_ids = read_subset(args.subset_file)
    print(f"Read {len(protein_ids)} proteins from subset file {args.subset_file}.")

    # Prepare manifest
    total_structures = 0
    total_proteins_ok = 0

    with open(args.output, "w") as out:
        out.write(
            "protein_id\tis_native\tdecoy_index\trmsd_ca\tpdb_type_hint\tdecoy_dir\n"
        )

        for pid in protein_ids:
            prot_dir = os.path.join(args.decoy_root, pid)
            rmsd_path = os.path.join(prot_dir, f"{pid}.rmsd")
            native_path = os.path.join(prot_dir, f"{pid}.native.pdb")

            if not os.path.isdir(prot_dir):
                msg = f"Protein directory not found: {prot_dir}"
                if args.strict:
                    raise FileNotFoundError(msg)
                else:
                    print(f"WARNING: {msg} — skipping protein {pid}")
                    continue

            if not os.path.exists(rmsd_path):
                msg = f"RMSD file not found: {rmsd_path}"
                if args.strict:
                    raise FileNotFoundError(msg)
                else:
                    print(f"WARNING: {msg} — skipping protein {pid}")
                    continue

            if not os.path.exists(native_path):
                msg = f"Native PDB not found: {native_path}"
                if args.strict:
                    raise FileNotFoundError(msg)
                else:
                    print(f"WARNING: {msg} — skipping protein {pid}")
                    continue

            # Parse decoys from RMSD file
            try:
                decoys = parse_rmsd_file(rmsd_path)
            except Exception as e:
                if args.strict:
                    raise
                else:
                    print(f"WARNING: Failed to parse {rmsd_path}: {e} — skipping {pid}")
                    continue

            # Sample decoys
            sampled = sample_decoys_for_protein(
                decoys=decoys,
                decoys_per_protein=args.decoys_per_protein,
                seed=args.seed + hash(pid) % 1000000,  # per-protein variation
            )

            # Write native row
            out.write(
                f"{pid}\t1\t0\t0.0\tnative\t{prot_dir}\n"
            )
            total_structures += 1

            # Write decoy rows
            for d in sampled:
                out.write(
                    f"{pid}\t0\t{d.index}\t{d.rmsd:.3f}\tcoord\t{prot_dir}\n"
                )
                total_structures += 1

            total_proteins_ok += 1
            print(
                f"Protein {pid}: selected {len(sampled)} decoys "
                f"(total structures so far: {total_structures})"
            )

    print(
        f"Done. Proteins processed: {total_proteins_ok}. "
        f"Total structures (native + decoys): {total_structures}."
    )
    print(f"Manifest written to {args.output}")


if __name__ == "__main__":
    main()
