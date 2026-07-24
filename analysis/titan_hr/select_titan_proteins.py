#!/usr/bin/env python3
"""
select_titan_proteins.py

Select a subset of Titan High-Resolution Decoy proteins for a pilot experiment.

- Starts from the official Titan test set (Test150.txt).
- Joins with DecoyInfo.txt to get number of residues and decoys.
- Applies a residue-length filter (e.g. 60 <= Nres <= 400).
- Stratifies proteins into 4 bins by length (short to long).
- Randomly samples a target number of proteins across bins (default 100),
  in a reproducible way using a random seed.

Output: a TSV file with columns:
    protein_id  num_residues  num_decoys  length_bin

Usage example:

    python select_titan_proteins.py \
        --test-file titanHR_dataset/Test150.txt \
        --decoy-info titanHR_dataset/DecoyInfo.txt \
        --output titanHR_dataset/titan_subset_proteins.txt \
        --n-proteins 100 \
        --min-length 60 \
        --max-length 400 \
        --seed 42
"""

import argparse
import random
from dataclasses import dataclass
from typing import Dict, List, Tuple


@dataclass
class ProteinInfo:
    protein_id: str
    num_residues: int
    num_decoys: int
    length_bin: int = -1  # will be set later


def read_test_ids(path: str) -> List[str]:
    """Read Test150.txt and return a list of protein IDs."""
    ids: List[str] = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            ids.append(s)
    return ids


def read_decoy_info(path: str) -> Dict[str, ProteinInfo]:
    """
    Read DecoyInfo.txt and return a mapping: protein_id -> ProteinInfo.

    Expected format (whitespace-separated, after header lines):
        pdb    Nres  Ndecoys
        -----  ----  -------
        101m_   154      823
        102l_   163      995
        ...
    """
    info: Dict[str, ProteinInfo] = {}
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # skip header lines
            if line.startswith("pdb") or line.startswith("-----"):
                continue
            parts = line.split()
            if len(parts) < 3:
                # unexpected line; skip
                continue
            protein_id = parts[0]
            try:
                nres = int(parts[1])
                ndecoys = int(parts[2])
            except ValueError:
                # malformed numeric fields; skip
                continue
            info[protein_id] = ProteinInfo(
                protein_id=protein_id,
                num_residues=nres,
                num_decoys=ndecoys,
            )
    return info


def assign_length_bins(proteins: List[ProteinInfo], n_bins: int = 4) -> None:
    """
    Assign each ProteinInfo a length_bin in [0, n_bins-1] based on num_residues.

    Approach:
        - Sort proteins by num_residues ascending.
        - Assign bins by rank: bin_index = int(rank * n_bins / N), capped at n_bins-1.
    """
    proteins.sort(key=lambda p: p.num_residues)
    N = len(proteins)
    if N == 0:
        return
    for rank, p in enumerate(proteins):
        bin_index = int(rank * n_bins / N)
        if bin_index >= n_bins:
            bin_index = n_bins - 1
        p.length_bin = bin_index


def stratified_sample(
    proteins: List[ProteinInfo],
    n_proteins: int,
    n_bins: int,
    seed: int,
) -> List[ProteinInfo]:
    """
    Stratified random sampling of proteins across length bins.

    Steps:
        - Group proteins by length_bin.
        - Compute initial quota per bin (roughly equal).
        - For each bin, sample up to its quota (or all if fewer than quota).
        - If total selected < n_proteins, fill remaining slots from
          remaining unselected proteins across all bins.
    """
    random.seed(seed)

    # Group by bins
    bins: Dict[int, List[ProteinInfo]] = {i: [] for i in range(n_bins)}
    for p in proteins:
        if p.length_bin not in bins:
            bins[p.length_bin] = []
        bins[p.length_bin].append(p)

    # Initial quotas
    base_quota = n_proteins // n_bins
    remainder = n_proteins % n_bins
    quotas = [base_quota] * n_bins
    for i in range(remainder):
        quotas[i] += 1  # distribute extras to first few bins

    selected: List[ProteinInfo] = []
    selected_ids = set()

    # First pass: try to satisfy quotas per bin
    leftover_slots = 0
    for bin_idx in range(n_bins):
        bin_proteins = bins.get(bin_idx, [])
        quota = quotas[bin_idx]
        if quota <= 0 or not bin_proteins:
            leftover_slots += quota
            continue

        if len(bin_proteins) <= quota:
            chosen = bin_proteins[:]  # all of them
            leftover_slots += quota - len(chosen)
        else:
            chosen = random.sample(bin_proteins, quota)

        for p in chosen:
            if p.protein_id not in selected_ids:
                selected.append(p)
                selected_ids.add(p.protein_id)

    # Second pass: if we still need more to reach n_proteins, fill from remaining pool
    current_n = len(selected)
    if current_n < n_proteins:
        remaining_needed = n_proteins - current_n
        # build pool of remaining
        pool: List[ProteinInfo] = [
            p for p in proteins if p.protein_id not in selected_ids
        ]
        if len(pool) <= remaining_needed:
            extra = pool
        else:
            extra = random.sample(pool, remaining_needed)
        for p in extra:
            selected.append(p)
            selected_ids.add(p.protein_id)

    return selected


def main():
    parser = argparse.ArgumentParser(
        description="Select a Titan HR test-set subset of proteins "
                    "for a model-quality pilot experiment."
    )
    parser.add_argument(
        "--test-file",
        required=True,
        help="Path to Test150.txt (one protein ID per line).",
    )
    parser.add_argument(
        "--decoy-info",
        required=True,
        help="Path to DecoyInfo.txt (pdb Nres Ndecoys ...).",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV file with selected proteins.",
    )
    parser.add_argument(
        "--n-proteins",
        type=int,
        default=100,
        help="Number of proteins to select (default: 100).",
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=60,
        help="Minimum number of residues to keep (default: 60).",
    )
    parser.add_argument(
        "--max-length",
        type=int,
        default=400,
        help="Maximum number of residues to keep (default: 400).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible sampling (default: 42).",
    )
    parser.add_argument(
        "--bins",
        type=int,
        default=4,
        help="Number of length bins for stratification (default: 4).",
    )

    args = parser.parse_args()

    # Read inputs
    test_ids = read_test_ids(args.test_file)
    decoy_info = read_decoy_info(args.decoy_info)

    print(f"Loaded {len(test_ids)} test-set IDs from {args.test_file}.")
    print(f"Loaded {len(decoy_info)} entries from {args.decoy_info}.")

    # Intersect test IDs with decoy info
    proteins: List[ProteinInfo] = []
    missing = 0
    for pid in test_ids:
        if pid in decoy_info:
            proteins.append(decoy_info[pid])
        else:
            missing += 1

    print(f"Found {len(proteins)} test-set proteins in DecoyInfo.txt "
          f"({missing} missing).")

    if not proteins:
        print("ERROR: No overlap between Test150.txt and DecoyInfo.txt.")
        exit(1)

    # Apply length filter
    filtered: List[ProteinInfo] = []
    for p in proteins:
        if args.min_length <= p.num_residues <= args.max_length:
            filtered.append(p)

    print(
        f"After length filter [{args.min_length}, {args.max_length}], "
        f"{len(filtered)} proteins remain."
    )

    if len(filtered) < args.n_proteins:
        print(
            f"ERROR: Requested {args.n_proteins} proteins, "
            f"but only {len(filtered)} satisfy the length filter."
        )
        exit(1)

    # Assign bins and stratified sample
    assign_length_bins(filtered, n_bins=args.bins)
    selected = stratified_sample(
        filtered, n_proteins=args.n_proteins, n_bins=args.bins, seed=args.seed
    )

    # Sanity check
    if len(selected) != args.n_proteins:
        print(
            f"WARNING: Selected {len(selected)} proteins instead of "
            f"requested {args.n_proteins}."
        )

    # Count per bin
    bin_counts: Dict[int, int] = {}
    for p in selected:
        bin_counts[p.length_bin] = bin_counts.get(p.length_bin, 0) + 1

    print("Selected proteins per length bin:")
    for b in sorted(bin_counts):
        print(f"  Bin {b}: {bin_counts[b]}")

    # Write output TSV
    with open(args.output, "w") as out:
        out.write("protein_id\tnum_residues\tnum_decoys\tlength_bin\n")
        for p in selected:
            out.write(
                f"{p.protein_id}\t{p.num_residues}\t{p.num_decoys}\tbin{p.length_bin + 1}\n"
            )

    print(f"Wrote {len(selected)} proteins to {args.output}.")


if __name__ == "__main__":
    main()