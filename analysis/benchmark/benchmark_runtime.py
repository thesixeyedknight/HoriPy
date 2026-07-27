#!/usr/bin/env python3
"""
Runtime + peak-memory benchmark for the full HORI-EN pipeline (Hori.__init__,
i.e. PDB2PQR + interaction detection + higher-order networks + KBP scoring),
run end-to-end on structures of increasing size.

Each structure is timed in its own fresh subprocess so that peak RSS
(resource.getrusage, RUSAGE_SELF + RUSAGE_CHILDREN — the latter captures the
PDB2PQR subprocess and any multiprocessing.Pool workers spawned inside Hori())
reflects only that run, not a running maximum across the whole benchmark.

Usage:
    python benchmark_runtime.py [--num-cores N] [--out benchmark_results.csv]
    python benchmark_runtime.py --worker path/to/structure.cif   # internal, one run
"""

from __future__ import annotations

import argparse
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
EXAMPLES_DIR = SCRIPT_DIR.parent.parent / "examples"

DEFAULT_STRUCTURES = [
    EXAMPLES_DIR / "5DNO.cif",   # ~170 residues
    EXAMPLES_DIR / "1a2p.pdb",   # ~320 residues
    EXAMPLES_DIR / "5KJI.cif",   # ~1240 residues
    EXAMPLES_DIR / "1BVP.cif",   # ~2090 residues
]


def _residue_count(filename: str) -> int:
    """Count residues directly from the raw file (PDB auth numbering, or mmCIF
    auth_seq_id/auth_asym_id columns). Deliberately does NOT go through
    hori.parsing.make_pdb_from_cif, which indexes CIF residues by label_seq_id
    instead of auth_seq_id (see tests/test_5dno_bug.py) and silently collapses
    distinct residues onto the same number for every bundled .cif example."""
    with open(filename) as f:
        lines = f.readlines()
    is_cif = filename.endswith(".cif")
    residues = set()
    for line in lines:
        if not line.startswith("ATOM"):
            continue
        cols = line.split()
        if is_cif:
            residues.add((cols[18], cols[16]))  # auth_asym_id, auth_seq_id
        else:
            residues.add((line[21], line[22:27].strip()))  # chain, resSeq (fixed-width PDB columns)
    return len(residues)


def _run_worker(filename: str, num_cores: int) -> dict:
    from hori.analysis import Hori

    n_residues = _residue_count(filename)

    start = time.perf_counter()
    Hori(filename=filename, num_cores=num_cores)
    elapsed = time.perf_counter() - start

    self_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    children_kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    peak_mb = (self_kb + children_kb) / 1024.0

    return {
        "file": filename,
        "n_residues": n_residues,
        "wall_seconds": elapsed,
        "peak_mb": peak_mb,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", metavar="FILE",
                         help=argparse.SUPPRESS)  # internal: run a single structure and print JSON
    parser.add_argument("--num-cores", type=int, default=8)
    parser.add_argument("--structures", nargs="+", default=None,
                         help="Structure files to benchmark (default: bundled examples spanning small/medium/large)")
    parser.add_argument("--out", default=str(SCRIPT_DIR / "benchmark_results.csv"))
    args = parser.parse_args()

    if args.worker:
        result = _run_worker(args.worker, args.num_cores)
        print(json.dumps(result))
        return

    structures = [Path(s) for s in args.structures] if args.structures else DEFAULT_STRUCTURES

    rows = []
    for structure in structures:
        if not structure.exists():
            print(f"Skipping missing file: {structure}", file=sys.stderr)
            continue
        print(f"Running {structure.name} ...", file=sys.stderr)
        proc = subprocess.run(
            [sys.executable, str(Path(__file__).resolve()),
             "--worker", str(structure), "--num-cores", str(args.num_cores)],
            capture_output=True, text=True, cwd=SCRIPT_DIR.parent.parent,
        )
        if proc.returncode != 0:
            print(proc.stdout, file=sys.stderr)
            print(proc.stderr, file=sys.stderr)
            raise RuntimeError(f"Benchmark subprocess failed for {structure}")
        # The worker only ever prints one JSON line; ignore any library stdout noise before it.
        result = json.loads(proc.stdout.strip().splitlines()[-1])
        rows.append(result)
        print(f"  {result['n_residues']} residues: {result['wall_seconds']:.1f} s, "
              f"{result['peak_mb']:.0f} MB peak RSS", file=sys.stderr)

    with open(args.out, "w") as f:
        f.write("file,n_residues,wall_seconds,peak_mb\n")
        for r in rows:
            f.write(f"{Path(r['file']).name},{r['n_residues']},{r['wall_seconds']:.2f},{r['peak_mb']:.1f}\n")
    print(f"Wrote {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
