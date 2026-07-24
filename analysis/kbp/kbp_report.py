#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
kbp_report.py

Render a concise Markdown report from:
  - kbp_validation.json (required)
  - kbp_results.json (optional, for meta/binning summaries)
  - cv_results.json (optional, for fold details)

Usage:
python kbp_report.py \
  --validation kbp_validation.json \
  --kbp kbp_results.json \
  --cv cv_results.json \
  --out kbp_report.md
"""

import argparse
import json
import os
from datetime import datetime

def sec(title): return f"\n## {title}\n"

def table_row(k, v): return f"| {k} | {v} |\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--validation", required=True)
    ap.add_argument("--kbp", default="")
    ap.add_argument("--cv", default="")
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    with open(args.validation, "r") as f:
        val = json.load(f)
    kbp = {}
    if args.kbp and os.path.exists(args.kbp):
        with open(args.kbp, "r") as f:
            kbp = json.load(f)
    cv = {}
    if args.cv and os.path.exists(args.cv):
        with open(args.cv, "r") as f:
            cv = json.load(f)

    md = []
    md.append(f"# KBP Validation Report\n\nGenerated: {datetime.now().isoformat()}\n")
    md.append(sec("Versions"))
    md.append("| Key | Value |\n|---|---|\n")
    md.append(table_row("KBP script version", val.get("version","unknown")))
    if kbp:
        md.append(table_row("Output meta version", kbp.get("meta",{}).get("version","-")))
        md.append(table_row("Structures used", kbp.get("meta",{}).get("n_structures_used","-")))

    if "edge_check" in val:
        md.append(sec("Edge-Case Check"))
        md.append("| Family | Dim | On-Edges / Total |\n|---|---|---|\n")
        for fam, dims in val["edge_check"].items():
            for dim, d in dims.items():
                md.append(f"| {fam} | {dim} | {d['n_on_edges']}/{d['n_total']} |\n")

    if "kl_checks" in val:
        md.append(sec("KL Sign Checks (per family/dim)"))
        md.append("| Family | Dim | ⟨U⟩_obs (<=0) | ⟨U⟩_ref (>=0) | KL(obs||ref) | KL(ref||obs) |\n|---|---|---:|---:|---:|---:|\n")
        for fam, dims in val["kl_checks"].items():
            for dim, d in dims.items():
                md.append(f"| {fam} | {dim} | {d.get('mean_U_obs','nan'):.4f} | {d.get('mean_U_ref','nan'):.4f} | {d.get('kl_obs_ref','nan'):.4f} | {d.get('kl_ref_obs','nan'):.4f} |\n")

    if "pseudocount_sensitivity" in val:
        md.append(sec("Pseudocount Sensitivity (Spearman, RMS, Sign flips)"))
        for pc, fams in val["pseudocount_sensitivity"].items():
            md.append(f"\n**pc = {pc}**\n\n| Family | Dim | Spearman | RMS | Sign flips |\n|---|---|---:|---:|---:|\n")
            for fam, dims in fams.items():
                for dim, d in dims.items():
                    md.append(f"| {fam} | {dim} | {d.get('spearman_order',float('nan')):.3f} | {d.get('rms',float('nan')):.3e} | {d.get('sign_flips',0)} |\n")

    if "determinism" in val:
        md.append(sec("Determinism"))
        md.append("| Metric | Value |\n|---|---|\n")
        md.append(table_row("Sum abs diffs (all keys)", val['determinism'].get('sum_abs_diffs','-')))

    if "invariance" in val:
        md.append(sec("Rigid-Body Invariance"))
        md.append("| Metric | Value |\n|---|---|\n")
        md.append(table_row("Sum abs diffs (subset)", val['invariance'].get('sum_abs_diffs','-')))

    if "symmetry" in val:
        s = val["symmetry"]
        md.append(sec("Symmetry Check (order invariance)"))
        md.append("| Metric | Value |\n|---|---|\n")
        md.append(table_row("Checked interactions", s.get('checked','-')))
        md.append(table_row("Mismatches", s.get('mismatches','-')))

    if "shuffle_controls" in val:
        md.append(sec("Shuffle Controls"))
        md.append("Reported per-file native and shuffled totals (U_kT). Spot-check several files for native < shuffled.\n")

    if cv:
        md.append(sec(f"{len(cv.get('folds',[]))}-Fold CV Results"))
        for fold in cv.get('folds', []):
            md.append(f"\n**Held-out fold {fold.get('held_out')}** — test n={fold.get('n_test')}\n")

    out = "".join(md)
    if args.out:
        with open(args.out, "w") as f:
            f.write(out)
    else:
        print(out)

if __name__ == "__main__":
    main()
