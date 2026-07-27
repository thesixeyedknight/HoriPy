# data/

Runtime data files shipped with the HORI-EN package (loaded by `hori/` at analysis time):

- `kbp_results.npz` — trained knowledge-based potential (KBP) parameters.
- `nis_cdf_pack_v2_production.json.gz` — production NIS (Neighborhood Interaction Score) empirical
  CDF pack, loaded by `hori/nis.py` (filename is a literal runtime dependency — do not rename).
- `atomtypes.atp`, `ffnonbonded.itp` — GROMACS-format force-field parameter files used for atom
  typing / non-bonded interaction parameters.

## How these were built, and how to reproduce them

The training, validation, and manuscript-figure code lives in `../analysis/`, organized by
component. Each script takes its inputs/outputs as command-line arguments (`--infile`,
`--outfile`, etc.) rather than hardcoded paths, so they can be rerun from anywhere once you supply
your own data locations.

- **`analysis/kbp/`** — builds `kbp_results.npz` (`build_kbp.py`), plus cross-validation and
  reporting scripts (`kbp_report.py`, `kbp_plots_and_summary.py`, `test_kbp.py`) and their output
  (`kbp_validation.json`, `cv_results.json`, `kbp_analysis/`).
- **`analysis/nis/`** — builds `nis_cdf_pack_v2_production.json.gz` (`build_production_nis_cdf.py`,
  the file `hori/nis.py` actually loads at runtime), plus the k-fold cross-validation pack used for
  validation metrics only (`build_cdf_packs.py` → `nis_cdf_packs_k10.json.gz`, not used at
  runtime) and the validation report chain (`generate_nis_report.py`,
  `generate_nis_report_robustness.py`, `aggregate_nis_data.py`, `plot_nis_validation_report.py`).
  `aggregate_nis_data.py` regenerates the (large, not published here) aggregated validation
  parquet that `generate_nis_report.py` reads — rerun it against a local HORI-EN output directory
  to reproduce.
- **`analysis/get_pdb_subsets/`** — training-set curation: the PDB ID manifest actually used
  (`pdb_assemblys_pc30_res0.0-2.0_noBrks_len40-10000_R0.25_Xray_d2025_05_12.txt`, 9,741 IDs from a
  PISCES cullpdb query at the parameters encoded in the filename) and the download script
  (`download_pdbs.py`) that pulls the first biological assembly for each entry. No structure files
  are stored here — rerun the download script against the manifest.
- **`analysis/skempi_validation/`** — SKEMPI v2 parsing (`parse_skempi_csv.py` →
  `skempi_parsed_labels.{csv,parquet}`), structural join using SKEMPI `.mapping`-file clean
  numbering (`smart_join_skempi.py` → `skempi_v2_horipy_eval.parquet`, the file every downstream
  SKEMPI number in the manuscript traces back to), the direct/bridge contact analysis
  (`analyze_indirect_contacts.py` → `skempi_v2_horipy_eval_indirect.parquet`), evaluation scripts
  (`compute_hotspot_auc.py`, `get_nis_stats.py`, `get_enrichment_stats.py`,
  `analyze_alanine_subset.py`, `analyze_correlation.py`, `analyze_locations.py`,
  `aggregate_hotspots.py`, `recalc_sasa.py`), and plotting (`plot_skempi.py` → `figs/`).
  `smart_join_skempi.py`, `calculate_contact_counts.py`, `calculate_cacb_contacts.py`, and
  `recalc_sasa.py` all take `--pdb-dir`, a directory of downloaded SKEMPI2 structures + `.mapping`
  files — not published here (raw structures); `skempi_pdb_list.txt` is the manifest of PDB IDs
  needed to populate it. The exact Direct-only/Bridge-only/Direct+Bridge ablation numbers reported
  in the manuscript (Fig. 2D) are computed from `skempi_v2_horipy_eval_indirect.parquet`'s
  `direct_nis`/`indirect_inner_nis`/`indirect_outer_nis` columns in
  `analysis/figures/generate_figure2_skempi.py` (below).
- **`analysis/structural_baselines/`** — the structural-baseline comparison (all-atom / Cα-Cβ
  contact-count AUCs vs. HORI-EN) reported in Results. Rebuilds its labels directly from
  `skempi_v2_horipy_eval.parquet` (`build_labels.py` → `full_benchmark.csv`,
  `clean_benchmark.csv`), so it's a documented subset of the same rows as the main SKEMPI
  evaluation rather than a separately-constructed dataset. `calculate_contact_counts.py` (4.0 Å
  all-atom cutoff) and `calculate_cacb_contacts.py` (7.0 Å Cα/Cβ cutoff) both take `--pdb-dir` (see
  above) and fall back to `.mapping`-based clean-numbering lookup when direct residue-number
  lookup fails — the fix for a residue-numbering bug in an earlier, unpublished version of this
  pipeline. `evaluate_3way.py` produces `stats_clean.txt`/`stats_full.txt`.
- **`analysis/titan_hr/`** — Titan HR decoy-set selection and generation
  (`select_titan_proteins.py`, `make_titan_pdbs.py`, `sample_titan_decoys.py`) and the
  discrimination analysis pipeline (`extract_deep_features.py`, `recalculate_kbp_violations.py`,
  `run_final_analysis.py`, which applies the steric-clash filter described in Methods) with its
  output CSVs (`titan_hr_run/`). Raw decoy structures are **not** published here (multi-GB
  archives) — use `titanHR_dataset/download_hrdecoys.sh` and the protein manifest
  (`titanHR_dataset/titan_subset_proteins.txt`, `titan_subset_manifest.tsv`) to regenerate the
  decoy set locally, then run the HORI-EN pipeline over it to produce the analysis pickles
  `extract_deep_features.py`/`recalculate_kbp_violations.py` expect in `titan_hr_run/`.
- **`analysis/figures/`** — one script per manuscript figure, run directly against the published
  data above with no other inputs needed. `generate_figure2_skempi.py` reads
  `analysis/skempi_validation/skempi_v2_horipy_eval(_indirect).parquet` and reproduces Fig. 2A–D
  (hotspot ROC-AUC, enrichment, Direct/Bridge ablation). `generate_figure3_titan.py` reads
  `analysis/titan_hr/titan_hr_run/titan_deep_features.csv` and `kbp_violation_analysis.csv` and
  reproduces Fig. 3A–D (native-vs-decoy discrimination, RMSD correlation). Both scripts print the
  exact numbers cited in the Results text (AUCs, p-values, Spearman ρ) alongside writing the SVG,
  so the output can be checked directly against the manuscript.
- **`analysis/benchmark/`** — `benchmark_runtime.py` reproduces the runtime/peak-memory numbers
  reported in Results, timing the full `Hori()` pipeline on the bundled `examples/` structures
  (172–2,094 residues) in isolated subprocesses so peak RSS (`resource.getrusage`, summed across
  the main process and reaped children — the PDB2PQR subprocess and multiprocessing worker pool)
  reflects only that one run. Output: `benchmark_results.csv`.

None of the large intermediate/raw files (multi-GB validation parquets, decoy structure archives,
downloaded PDB structures) are stored in this repository. Every excluded file is either
regenerable from a published script + manifest pair above, or was single-use scratch/debug output
superseded by the files listed here.
