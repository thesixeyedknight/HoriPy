
"""
Rebuild the label/mutation table needed by calculate_contact_counts.py /
calculate_cacb_contacts.py directly from the SAME joined output the main
SKEMPI HORI-EN evaluation uses (skempi_v2_horipy_eval.parquet), instead of an
independently-labeled benchmark. This makes the 3-way structural-baseline
comparison a true subset of the main N=4,806/2,882 evaluation rather than a
separately-constructed near-equal-N dataset.
"""
import pandas as pd
import os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(SCRIPT_DIR, "..", "skempi_validation", "skempi_v2_horipy_eval.parquet")
OUT_DIR = SCRIPT_DIR

df = pd.read_parquet(SRC)
ok = df[df['join_status'] == 'ok'].copy()
print("Full (join_status==ok) N:", len(ok))

# Reconstruct 'Pdb' compound field and 'Mutation(s)_PDB' token expected by the
# contact-count scripts.
def chains_to_str(x):
    if isinstance(x, (list, tuple)):
        return ''.join(x)
    return str(x)

ok['Pdb'] = ok['pdb_id'].astype(str) + '_' + ok['chains_A'].apply(chains_to_str) + '_' + ok['chains_B'].apply(chains_to_str)
ok['Mutation(s)_PDB'] = (
    ok['mut_from'].astype(str) + ok['mut_chain'].astype(str) +
    ok['mut_resnum'].astype(int).astype(str) + ok['mut_ins'].fillna('').astype(str) +
    ok['mut_to'].astype(str)
)
ok['class'] = ok['hotspot_label'].astype(int)

full_out = ok[['Pdb', 'Mutation(s)_PDB', 'class', 'ddG_kcal', 'hotspot_label', 'clean_neg_label', 'res_sum_nis']].copy()
full_out.to_csv(os.path.join(OUT_DIR, 'full_benchmark.csv'), index=False)
print("Wrote full_benchmark.csv, N =", len(full_out), "positives =", full_out['class'].sum())

clean = ok[(ok['hotspot_label'] == 1) | (ok['clean_neg_label'] == 1)].copy()
clean_out = clean[['Pdb', 'Mutation(s)_PDB', 'class', 'ddG_kcal', 'hotspot_label', 'clean_neg_label', 'res_sum_nis']].copy()
clean_out.to_csv(os.path.join(OUT_DIR, 'clean_benchmark.csv'), index=False)
print("Wrote clean_benchmark.csv, N =", len(clean_out), "positives =", clean_out['class'].sum())
