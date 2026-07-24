#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
parse_skempi_csv.py
- Input : skempi_v2.csv (semicolon-delimited)
- Output: skempi_parsed_labels.csv, skempi_parsed_labels.parquet

Notes:
- No SASA filtering; we keep all sites.
- Defaults to SINGLE mutations (clean mapping); use --include-multi to keep multi.
- ΔΔG = R*T*ln(Kd_mut/Kd_wt), R = 1.98720425864083e-3 kcal/mol/K, T in Kelvin (default 298.15 if missing).
"""

import argparse
import re
import sys
import math
import numpy as np
import pandas as pd
from pathlib import Path

R_KCAL = 1.98720425864083e-3  # kcal/(mol*K)

MUT_COL = "Mutation(s)_PDB"

def parse_mutation(mut_str: str):
    """
    Parse a single SKEMPI mutation token like 'LI45G' or 'AE102A' or 'RI45AG' (with insertion code).
    Returns (orig_aa, chain, resnum:int, ins:str or '', mut_aa).
    """
    if not isinstance(mut_str, str):
        return None
    s = mut_str.strip()
    # pattern: orig(1) + chain(1) + resnum(digits) + ins(optional 1 letter) + mutant(1)
    m = re.match(r'^([A-Z])([A-Za-z])(\d+)([A-Za-z]?)([A-Z])$', s)
    if not m:
        return None
    orig, chain, num, ins, mut = m.groups()
    return orig, chain, int(num), (ins or ''), mut

def split_pdb_chainsets(pdb_field: str):
    """
    SKEMPI 'Pdb' looks like '1CSE_E_I' or '1XYZ_AB_CD'.
    Returns (pdb_id, setA(list of chains), setB(list of chains))
    """
    if not isinstance(pdb_field, str):
        return None, [], []
    toks = pdb_field.strip().split('_')
    if len(toks) < 3:
        # sometimes they include more underscores; be conservative
        # assume first token has pdbid, last two are chain sets
        if len(toks) == 1:
            pid = toks[0][:4]
            return pid, [], []
        return toks[0][:4], list(toks[-2]), list(toks[-1])
    pid = toks[0][:4]
    setA = list(toks[1])
    setB = list(toks[2])
    return pid, setA, setB

def main():
    ap = argparse.ArgumentParser(description="Parse SKEMPI v2 CSV → labels with ΔΔG.")
    ap.add_argument("--csv", required=True, help="Path to skempi_v2.csv")
    ap.add_argument("--out-prefix", default="skempi_parsed_labels",
                    help="Output prefix (writes <prefix>.csv and <prefix>.parquet)")
    ap.add_argument("--include-multi", action="store_true",
                    help="Include multi-mutation rows (default: False)")
    ap.add_argument("--hotspot-thresh", type=float, default=2.0,
                    help="Hotspot threshold in kcal/mol (ΔΔG ≥ thresh)")
    ap.add_argument("--clean-neg-band", type=float, default=0.5,
                    help="Clean negative band |ΔΔG| ≤ this")
    ap.add_argument("--default-T", type=float, default=298.15,
                    help="Default temperature (K) if missing")
    args = ap.parse_args()

    # Load CSV (semicolon-delimited). Header often has '#Pdb'—strip '#'.
    df = pd.read_csv(args.csv, sep=';', dtype=str, keep_default_na=False)
    df.columns = [c.lstrip('#').strip() for c in df.columns]

    # Coerce numeric columns we need
    def to_num(s):
        try:
            return float(s)
        except Exception:
            return np.nan

    aff_mut = df.get("Affinity_mut_parsed", df.get("Affinity_mut (M)", None))
    aff_wt  = df.get("Affinity_wt_parsed",  df.get("Affinity_wt (M)", None))
    temp    = df.get("Temperature", None)

    df["_Kd_mut"] = [to_num(x) for x in (aff_mut if aff_mut is not None else [np.nan]*len(df))]
    df["_Kd_wt"]  = [to_num(x) for x in (aff_wt  if aff_wt  is not None else [np.nan]*len(df))]
    df["_T"]      = [to_num(x) for x in (temp    if temp    is not None else [np.nan]*len(df))]
    df["_T"] = df["_T"].fillna(args.default_T)

    # Keep a copy of raw fields
    df["_pdb_raw"] = df["Pdb"]
    df["_mut_raw"] = df[MUT_COL]

    # single vs multi mutations
    df["_is_single_mut"] = ~df[MUT_COL].str.contains(',', regex=False)

    if not args.include_multi:
        df = df[df["_is_single_mut"]].copy()

    # Parse PDB id and chain sets
    parsed = df["_pdb_raw"].apply(split_pdb_chainsets)
    df["pdb_id"] = [t[0] for t in parsed]
    df["chains_A"] = [t[1] for t in parsed]
    df["chains_B"] = [t[2] for t in parsed]

    # Parse mutation token (single)
    parsed_mut = df["_mut_raw"].apply(parse_mutation)
    ok_mask = parsed_mut.notnull()
    df = df[ok_mask].copy()
    tup = list(parsed_mut[ok_mask])

    df["mut_from"] = [t[0] for t in tup]
    df["mut_chain"] = [t[1] for t in tup]
    df["mut_resnum"] = [t[2] for t in tup]
    df["mut_ins"] = [t[3] for t in tup]
    df["mut_to"] = [t[4] for t in tup]

    # Partner side (A/B/unknown)
    def side(ch, A, B):
        if ch in A: return "A"
        if ch in B: return "B"
        return "unknown"
    df["mut_partner_side"] = [side(c, a, b) for c, a, b in zip(df["mut_chain"], df["chains_A"], df["chains_B"])]

    # Compute ΔΔG (kcal/mol), positive if mutant weaker (Kd larger)
    # ΔΔG = R*T*ln(Kd_mut/Kd_wt)
    df["ddG_kcal"] = np.nan
    valid = (df["_Kd_mut"] > 0) & (df["_Kd_wt"] > 0) & df["_T"].notna()
    df.loc[valid, "ddG_kcal"] = R_KCAL * df.loc[valid, "_T"] * np.log(df.loc[valid, "_Kd_mut"] / df.loc[valid, "_Kd_wt"])

    # Labels
    thresh = float(args.hotspot_thresh)
    clean = float(args.clean_neg_band)
    df["hotspot_label"] = (df["ddG_kcal"] >= thresh).astype("Int64")
    df["clean_neg_label"] = (df["ddG_kcal"].abs() <= clean).astype("Int64")

    # Keep rows with parsed keys and finite ddG
    df["keep"] = df["ddG_kcal"].apply(lambda x: bool(np.isfinite(x)))
    df = df[df["keep"]].copy()

    # Minimal keys for join with HoriPy
    df["mut_res_key_nominal"] = df["mut_chain"].astype(str) + "_" + df["mut_resnum"].astype(int).astype(str)

    # Write outputs
    out_csv = f"{args.out_prefix}.csv"
    out_parq = f"{args.out_prefix}.parquet"
    out_cols = [
        "pdb_id","chains_A","chains_B","mut_chain","mut_resnum","mut_ins","mut_from","mut_to",
        "mut_partner_side","ddG_kcal","hotspot_label","clean_neg_label","_is_single_mut",
        "mut_res_key_nominal"
    ]
    # keep context too
    context_cols = ["_pdb_raw","_mut_raw","_Kd_wt","_Kd_mut","_T"]
    out_cols = out_cols + context_cols

    df[out_cols].to_csv(out_csv, index=False)
    df[out_cols].to_parquet(out_parq, index=False)
    print(f"Wrote: {out_csv}\nWrote: {out_parq}")
    print(f"Rows kept: {len(df)}; hotspots: {int(df['hotspot_label'].sum())}; clean-negs: {int(df['clean_neg_label'].sum())}")

if __name__ == "__main__":
    main()
