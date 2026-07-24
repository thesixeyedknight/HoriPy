
"""
Evaluate the 3-way structural-baseline comparison (All-Atom / Ca-Cb contact
counts vs. HORI-EN). labels/contact_all/contact_cacb are all row-order-aligned
1:1 with the input label file passed to calculate_contact_counts.py /
calculate_cacb_contacts.py (verified: identical Pdb/Mutation(s)_PDB per row,
same order, same length). (Pdb, Mutation(s)_PDB) is NOT a unique key in this
data (371/2882 duplicated in the clean set -- repeat SKEMPI measurements of
the same physical mutation), so a key-based merge causes a many-to-many row
explosion. Concatenate by position instead.
"""
import pandas as pd
import numpy as np
from sklearn.metrics import roc_auc_score
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

DATASETS = {
    "clean": {
        "labels": os.path.join(SCRIPT_DIR, "clean_benchmark.csv"),
        "contact_all": os.path.join(SCRIPT_DIR, "contact_counts_clean.csv"),
        "contact_cacb": os.path.join(SCRIPT_DIR, "cacb_contacts_clean.csv"),
    },
    "full": {
        "labels": os.path.join(SCRIPT_DIR, "full_benchmark.csv"),
        "contact_all": os.path.join(SCRIPT_DIR, "contact_counts_full.csv"),
        "contact_cacb": os.path.join(SCRIPT_DIR, "cacb_contacts_full.csv"),
    }
}

def run(dname):
    paths = DATASETS[dname]
    labels = pd.read_csv(paths["labels"])
    aa = pd.read_csv(paths["contact_all"])
    cacb = pd.read_csv(paths["contact_cacb"])

    assert len(labels) == len(aa) == len(cacb)
    assert (labels['Pdb'].values == aa['Pdb'].values).all()
    assert (labels['Mutation(s)_PDB'].values == aa['Mutation(s)_PDB'].values).all()
    assert (labels['Pdb'].values == cacb['Pdb'].values).all()
    assert (labels['Mutation(s)_PDB'].values == cacb['Mutation(s)_PDB'].values).all()

    merged = labels.copy()
    merged['contact_count'] = aa['contact_count'].values
    merged['cacb_count'] = cacb['cacb_count'].values

    print(f"[{dname}] label rows (== main pipeline N): {len(merged)}")
    valid = merged.dropna(subset=['contact_count', 'cacb_count', 'res_sum_nis']).copy()
    print(f"[{dname}] valid rows (all 3 arms present): {len(valid)}  (dropped {len(merged)-len(valid)})")

    y = valid['class'].astype(int).values
    aucs = {}
    for name, col in [("All-Atom", "contact_count"), ("Ca/Cb", "cacb_count"), ("Hori-EN", "res_sum_nis")]:
        aucs[name] = roc_auc_score(y, valid[col].values)

    with open(os.path.join(SCRIPT_DIR, f"stats_{dname}.txt"), "w") as f:
        f.write(f"N: {len(valid)}\n")
        f.write(f"Positives: {int(y.sum())}\n")
        for name, auc in aucs.items():
            f.write(f"AUC {name}: {auc:.4f}\n")

    print(f"[{dname}] N={len(valid)}, positives={int(y.sum())}, AUCs={aucs}\n")

run("clean")
run("full")
