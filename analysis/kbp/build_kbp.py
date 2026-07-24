#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
build_kbp.py (v1.2)

Builds knowledge-based potentials (KBPs) from Hori V2 interaction pickles.

This version incorporates memory-efficient map-reduce processing, robust
heuristics for reference states, enhanced configurability, and detailed
metadata for full reproducibility.

Run example:
python build_kbp.py \
	--input-dir /path/to/pickles \
	--outfile kbp_results.json \
	--npz-out kbp_results.npz \
	--nprocs 16 \
	--progress
"""

import argparse
import pickle
import json
import os
import sys
from datetime import datetime, timezone
from glob import glob
from collections import defaultdict

import numpy as np
from scipy.spatial import cKDTree
from joblib import Parallel, delayed

try:
	from tqdm import tqdm
except ImportError:
	def tqdm(iterator, **kwargs): return iterator

# --- KBP Schema and Constants ---
KBP_VERSION = "kbp_v1.3"

FAMILIES_SCHEMA = {
	'hbond': ['distance', 'angle'], 'pi_pi': ['distance', 'angle'],
	'cation_pi': ['distance'], 'disulfide': ['chi_ss', 'chi1_cys1', 'chi1_cys2'],
	'salt_bridge': ['distance'], 'vdw': ['rred']
}

AROMATIC_RESN = {'PHE', 'TYR', 'HIS', 'TRP'}
AROMATIC_RINGS = {
	'PHE': ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'],
	'TYR': ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'],
	'HIS': ['CG', 'ND1', 'CD2', 'CE1', 'NE2'],
	'TRP': ['CG', 'CD1', 'NE1', 'CE2', 'CD2', 'CE3', 'CZ2', 'CH2', 'CZ3'],
}

# --- Helper Functions ---

def convert_defaultdict_to_dict(d):
	"""Recursively converts defaultdicts to plain dicts for JSON serialization."""
	if isinstance(d, defaultdict):
		d = {k: convert_defaultdict_to_dict(v) for k, v in d.items()}
	return d

def get_bin_definitions(args, coarsen=False):
	"""Returns a dictionary with bin edges for all interaction families."""
	defs = {}
	hbond_dist_delta = 0.2 if coarsen else 0.1
	hbond_angle_delta = 10 if coarsen else 5
	defs['hbond'] = {
		'distance_edges': np.arange(args.hbond_dist_min, args.hbond_dist_max + hbond_dist_delta, hbond_dist_delta),
		'angle_edges': np.arange(90.0, 180.0 + hbond_angle_delta, hbond_angle_delta)
	}
	pi_pi_dist_delta = 0.5 if coarsen else 0.25
	pi_pi_angle_delta = 20 if coarsen else 10
	defs['pi_pi'] = {
		'distance_edges': np.arange(3.0, 7.0 + pi_pi_dist_delta, pi_pi_dist_delta),
		'angle_edges': np.arange(0.0, 180.0 + pi_pi_angle_delta, pi_pi_angle_delta)
	}
	cation_pi_dist_delta = 0.5 if coarsen else 0.25
	defs['cation_pi'] = {'distance_edges': np.arange(2.0, 7.0 + cation_pi_dist_delta, cation_pi_dist_delta)}
	disulfide_chi_delta = 20 if coarsen else 10
	defs['disulfide'] = {'chi_edges': np.arange(-180.0, 180.0 + disulfide_chi_delta, disulfide_chi_delta)}
	salt_bridge_dist_delta = 0.2 if coarsen else 0.1
	defs['salt_bridge'] = {'distance_edges': np.arange(1.5, 6.0 + salt_bridge_dist_delta, salt_bridge_dist_delta)}
	vdw_rred_delta = 0.05 if coarsen else 0.025
	defs['vdw'] = {'rred_edges': np.arange(0.6, 1.30 + vdw_rred_delta, vdw_rred_delta)}
	return defs

def get_ring_properties(residue, atom_id_map):
	"""Calculates centroid and normal vector for a canonical aromatic ring."""
	resn = residue['resn'].upper()
	if resn not in AROMATIC_RESN: return None

	ring_atom_names = AROMATIC_RINGS[resn]
	#ring_atoms = [atom_id_map[aid] for aid in residue['aids'] if atom_id_map.get(aid, {}).get('name', '').upper() in ring_atom_names]
	ring_atoms = []
	for aid in residue['aids']:
		atom = atom_id_map.get(aid)
		if atom and atom.get('name', '').upper() in ring_atom_names:
			ring_atoms.append(atom)
	
	if len(ring_atoms) < 3: return None
	
	coords = np.array([[a['x'], a['y'], a['z']] for a in ring_atoms])
	centroid = np.mean(coords, axis=0)
	
	for i in range(2, len(coords)):
		v1 = coords[1] - coords[0]
		v2 = coords[i] - coords[0]
		normal = np.cross(v1, v2)
		norm_mag = np.linalg.norm(normal)
		if norm_mag > 1e-6:
			return {'centroid': centroid, 'normal': normal / norm_mag}
	return None

def get_angle_ref_masses(edges_deg):
	"""Calculates reference probability masses for angle bins based on sin(theta)."""
	rad_edges = np.deg2rad(edges_deg)
	masses = np.cos(rad_edges[:-1]) - np.cos(rad_edges[1:])
	total_mass = np.sum(np.abs(masses))
	return masses / total_mass if total_mass > 1e-9 else np.ones_like(masses) / len(masses)

def process_file(file_path, bin_defs, args):
	"""Processes a single pickle file, histograms data, and returns count arrays."""
	try:
		with open(file_path, 'rb') as f:
			data = pickle.load(f)
	except Exception:
		return None

	results = {'scalar_counts': defaultdict(int), 'hist_counts': {}}
	atoms, residues, atomic_interactions = data.get('atoms'), data.get('residues'), data.get('atomic_interactions')
	if not all([atoms, residues, atomic_interactions]): return None
	
	# --- Observed State ---
	if not args.skip_observed:
		obs_values = defaultdict(lambda: defaultdict(list))
		for interaction in atomic_interactions.values():
			int_type, geom = interaction['type'], interaction.get('geom_metrics', {})
			if int_type in ['hbond_strong', 'hbond_weak']:
				if 'd_a_dist' in geom: obs_values['hbond']['distance'].append(geom['d_a_dist'])
				if 'dha_angle' in geom: obs_values['hbond']['angle'].append(geom['dha_angle'])
			elif int_type == 'pi_pi':
				if 'centroid_dist' in geom: obs_values['pi_pi']['distance'].append(geom['centroid_dist'])
				if 'plane_angle' in geom: obs_values['pi_pi']['angle'].append(geom['plane_angle'])
			elif int_type == 'cation_pi':
				if 'cation_centroid_dist' in geom: obs_values['cation_pi']['distance'].append(geom['cation_centroid_dist'])
			elif int_type == 'disulfide':
				if 'dihedral_chi_ss' in geom: obs_values['disulfide']['chi_ss'].append(geom['dihedral_chi_ss'])
				if 'dihedral_chi1_cys1' in geom: obs_values['disulfide']['chi1_cys1'].append(geom['dihedral_chi1_cys1'])
				if 'dihedral_chi1_cys2' in geom: obs_values['disulfide']['chi1_cys2'].append(geom['dihedral_chi1_cys2'])
			elif int_type == 'salt_bridge':
				obs_values['salt_bridge']['distance'].append(interaction['dist'])
			elif int_type == 'vdw':
				a1, a2 = atoms.get(interaction['a1']), atoms.get(interaction['a2'])
				if a1 and a2 and (r1 := a1.get('radius', 0)) > 0 and (r2 := a2.get('radius', 0)) > 0:
					obs_values['vdw']['rred'].append(interaction['dist'] / (r1 + r2))
		
		for fam, dims in obs_values.items():
			for dim, values in dims.items():
				bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
				edges = bin_defs[fam][bin_key]
				values_arr = np.array(values)
				results['hist_counts'][f'{fam}_observed_{dim}_counts'], _ = np.histogram(values_arr, bins=edges)
				results['scalar_counts'][f'{fam}_{dim}_oor'] += np.sum((values_arr < edges[0]) | (values_arr > edges[-1]))

	# --- Reference State ---
	if not args.skip_reference:
		atom_id_map = {a['id']: a for a in atoms.values()}
		atom_id_to_reskey = {aid: reskey for reskey, resdata in residues.items() for aid in resdata['aids']}
		heavy_atoms = [a for a in atoms.values() if not a['name'].upper().startswith('H')]
		if len(heavy_atoms) < 2: return results
		heavy_atom_coords, heavy_atom_map = np.array([[a['x'],a['y'],a['z']] for a in heavy_atoms]), {i:a for i,a in enumerate(heavy_atoms)}
		heavy_atom_tree = cKDTree(heavy_atom_coords, leafsize=16)

		# H-bond reference
		reskey_to_atoms = defaultdict(list)
		for atom in atoms.values():
			if (reskey := atom_id_to_reskey.get(atom['id'])): reskey_to_atoms[reskey].append(atom)
		donors, acceptors = [], []
		for res_atoms in reskey_to_atoms.values():
			res_heavy_atoms = [a for a in res_atoms if not a['name'].upper().startswith('H')]
			res_h_atoms = [a for a in res_atoms if a['name'].upper().startswith('H')]
			has_hydrogens = bool(res_h_atoms)
			res_h_tree = cKDTree(np.array([[h['x'],h['y'],h['z']] for h in res_h_atoms]), leafsize=16) if has_hydrogens else None
			for ha in res_heavy_atoms:
				if ha['name'].upper().startswith(('O', 'N')):
					has_bonded_h = has_hydrogens and res_h_tree.query_ball_point(np.array([ha['x'],ha['y'],ha['z']]), 1.2)
					if has_bonded_h or (not has_hydrogens and ha.get('charge', 0.0) >= args.donor_charge_min): donors.append(ha)
					if not has_bonded_h and ha.get('charge', 0.0) <= args.acceptor_charge_max: acceptors.append(ha)
		if donors and acceptors:
			donor_coords, acceptor_coords = np.array([[d['x'],d['y'],d['z']] for d in donors]), np.array([[a['x'],a['y'],a['z']] for a in acceptors])
			ref_dists = [np.linalg.norm(donor_coords[i] - acceptor_coords[j]) for i,j_list in enumerate(cKDTree(donor_coords, leafsize=16).query_ball_tree(cKDTree(acceptor_coords, leafsize=16), r=args.hbond_ref_cutoff)) for j in j_list if atom_id_to_reskey.get(donors[i]['id']) != atom_id_to_reskey.get(acceptors[j]['id'])]
			if ref_dists: results['hist_counts']['hbond_reference_distance_counts'], _ = np.histogram(ref_dists, bins=bin_defs['hbond']['distance_edges'])

		# Pi-Pi & Cation-Pi reference
		aromatic_rings = {}
		for rkey, res in residues.items():
			if res['resn'].upper() in AROMATIC_RESN:
				props = get_ring_properties(res, atom_id_map)
				if props: aromatic_rings[rkey] = props
				else: results['scalar_counts']['rings_skipped_degenerate'] += 1
		cations = [a for a in heavy_atoms if a.get('charge', 0.0) >= args.cation_charge_min]
		if len(aromatic_rings) >= 2:
			ring_items = list(aromatic_rings.items()); centroids = np.array([p['centroid'] for _, p in ring_items])
			ref_dists = [np.linalg.norm(centroids[i] - centroids[j]) for i,j in cKDTree(centroids, leafsize=16).query_pairs(r=args.pi_ref_cutoff) if ring_items[i][0] != ring_items[j][0]]
			if ref_dists: results['hist_counts']['pi_pi_reference_distance_counts'], _ = np.histogram(ref_dists, bins=bin_defs['pi_pi']['distance_edges'])
		if cations and aromatic_rings:
			cation_coords = np.array([[c['x'], c['y'], c['z']] for c in cations]); ring_items = list(aromatic_rings.items()); centroids = np.array([p['centroid'] for _, p in ring_items])
			ref_dists = [np.linalg.norm(cation_coords[i] - centroids[j]) for i, j_list in enumerate(cKDTree(cation_coords, leafsize=16).query_ball_tree(cKDTree(centroids, leafsize=16), r=args.catpi_ref_cutoff)) for j in j_list if atom_id_to_reskey.get(cations[i]['id']) != ring_items[j][0]]
			if ref_dists: results['hist_counts']['cation_pi_reference_distance_counts'], _ = np.histogram(ref_dists, bins=bin_defs['cation_pi']['distance_edges'])

		# Salt-bridge reference
		pos_indices = [i for i, a in heavy_atom_map.items() if a.get('charge', 0.0) >= args.salt_charge_thresh]
		neg_indices = [i for i, a in heavy_atom_map.items() if a.get('charge', 0.0) <= -args.salt_charge_thresh]
		if pos_indices and neg_indices:
			pos_coords, neg_coords = heavy_atom_coords[pos_indices], heavy_atom_coords[neg_indices]
			ref_dists = [np.linalg.norm(pos_coords[i] - neg_coords[j]) for i, j_list in enumerate(cKDTree(pos_coords, leafsize=16).query_ball_tree(cKDTree(neg_coords, leafsize=16), r=args.salt_ref_cutoff)) for j in j_list if atom_id_to_reskey.get(heavy_atom_map[pos_indices[i]]['id']) != atom_id_to_reskey.get(heavy_atom_map[neg_indices[j]]['id'])]
			if ref_dists: results['hist_counts']['salt_bridge_reference_distance_counts'], _ = np.histogram(ref_dists, bins=bin_defs['salt_bridge']['distance_edges'])
		
		# vdW reference
		if (pairs := heavy_atom_tree.query_pairs(r=args.vdw_ref_max, output_type='ndarray')).size > 0:
			dists = np.linalg.norm(heavy_atom_coords[pairs[:, 0]] - heavy_atom_coords[pairs[:, 1]], axis=1)
			ref_rred = []
			for (i, j), dist in zip(pairs[dists >= args.vdw_ref_min], dists[dists >= args.vdw_ref_min]):
				a1, a2 = heavy_atom_map[i], heavy_atom_map[j]
				reskey1, reskey2 = atom_id_to_reskey.get(a1['id']), atom_id_to_reskey.get(a2['id'])
				if not reskey1 or not reskey2 or reskey1 == reskey2: continue
				try:
					chain1, resi1 = reskey1.split('_'); chain2, resi2 = reskey2.split('_')
					if chain1 == chain2 and abs(int(resi1) - int(resi2)) == 1: continue
				except (ValueError, IndexError): pass
				if (r1 := a1.get('radius', 0)) > 0 and (r2 := a2.get('radius', 0)) > 0: ref_rred.append(dist / (r1 + r2))
			if ref_rred: results['hist_counts']['vdw_reference_rred_counts'], _ = np.histogram(ref_rred, bins=bin_defs['vdw']['rred_edges'])

	return results

def calculate_potentials(obs_counts, ref_counts, pseudocount):
	"""Calculates log-odds potentials in kT units."""
	N_obs_total, N_ref_total = np.sum(obs_counts), np.sum(ref_counts)
	if N_obs_total == 0 or N_ref_total == 0:
		return np.full_like(obs_counts, np.nan, dtype=float)
	n_bins = len(obs_counts)
	P_obs = (obs_counts + pseudocount) / (N_obs_total + pseudocount * n_bins)
	P_ref = (ref_counts + pseudocount) / (N_ref_total + pseudocount * n_bins)
	with np.errstate(divide='ignore', invalid='ignore'):
		ratio = np.clip(P_obs / P_ref, 1e-12, 1e12)
	return -np.log(ratio)

def main():
	"""Main execution function to parse arguments, run processing, and write results."""
	parser = argparse.ArgumentParser(description=f"Builds knowledge-based potentials (v{KBP_VERSION}).", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	grp_in = parser.add_argument_group('Input/Output'); grp_proc = parser.add_argument_group('Processing'); grp_stat = parser.add_argument_group('Statistics'); grp_ref = parser.add_argument_group('Reference State Thresholds')
	grp_in.add_argument("--input-dir", required=True, help="Directory of Hori V2 pickle files."); grp_in.add_argument("--outfile", default="kbp_results.json", help="Output JSON file."); grp_in.add_argument("--npz-out", help="Optional output NPZ file for arrays.")
	grp_proc.add_argument("--nprocs", type=int, default=32, help="Number of parallel processes."); grp_proc.add_argument("--max-files", type=int, help="Max files to process (for testing)."); grp_proc.add_argument("--skip-observed", action='store_true', help="Skip processing of observed interactions."); grp_proc.add_argument("--skip-reference", action='store_true', help="Skip processing of reference states.")
	grp_stat.add_argument("--kT", type=float, default=0.593, help="Value of kT in kcal/mol (at 298K)."); grp_stat.add_argument("--pseudocount", type=float, default=1.0, help="Pseudocount for statistics."); grp_stat.add_argument("--coarsen", action="store_true", help="Double all histogram bin widths.")
	grp_ref.add_argument("--hbond-dist-min", type=float, default=2.0, help="H-bond D...A distance min for binning (Å)."); grp_ref.add_argument("--hbond-dist-max", type=float, default=4.0, help="H-bond D...A distance max for binning (Å)."); grp_ref.add_argument("--hbond-ref-cutoff", type=float, default=4.5, help="H-bond D...A ref distance search cutoff (Å)."); grp_ref.add_argument("--donor-charge-min", type=float, default=0.1, help="Min charge for N/O to be a donor if no H present."); grp_ref.add_argument("--acceptor-charge-max", type=float, default=-0.1, help="Max charge for N/O to be an acceptor (if no bonded H)."); grp_ref.add_argument("--salt-ref-cutoff", type=float, default=8.0, help="Salt bridge ref distance search cutoff (Å)."); grp_ref.add_argument("--salt-charge-thresh", type=float, default=0.2, help="Min |charge| for salt bridge ref atoms."); grp_ref.add_argument("--pi-ref-cutoff", type=float, default=8.0, help="Pi-pi ref distance search cutoff (Å)."); grp_ref.add_argument("--catpi-ref-cutoff", type=float, default=8.0, help="Cation-pi ref distance search cutoff (Å)."); grp_ref.add_argument("--cation-charge-min", type=float, default=0.5, help="Min charge for cation in cation-pi ref."); grp_ref.add_argument("--vdw-ref-min", type=float, default=2.5, help="VdW ref min distance search cutoff (Å)."); grp_ref.add_argument("--vdw-ref-max", type=float, default=6.0, help="VdW ref max distance search cutoff (Å).")
	parser.add_argument("--progress", action="store_true", help="Show a progress bar.")
	args = parser.parse_args()
	
	print(f"Starting KBP build process (v{KBP_VERSION}) at {datetime.now(timezone.utc).isoformat()}")
	pickle_files = sorted(glob(os.path.join(args.input_dir, '*.pkl')))
	n_found = len(pickle_files)
	if n_found == 0: sys.exit(f"Error: No pickle files (*.pkl) found in {args.input_dir}")
	if args.max_files: pickle_files = pickle_files[:args.max_files]
	
	bin_defs = get_bin_definitions(args, args.coarsen)
	print(f"Processing {len(pickle_files)} of {n_found} found files using {args.nprocs} processes...")
	iterator = tqdm(pickle_files, desc="Processing files") if args.progress else pickle_files
	results = Parallel(n_jobs=args.nprocs)(delayed(process_file)(f, bin_defs, args) for f in iterator)
	
	results = [r for r in results if r is not None]
	n_used = len(results)
	if n_used == 0: sys.exit("Error: No data could be processed from any file.")

	print("Aggregating results...")
	final_hists = defaultdict(lambda: np.zeros(0, dtype=np.int64)); final_scalars = defaultdict(int)
	for res in results:
		for key, counts in res.get('hist_counts', {}).items():
			if final_hists[key].size == 0: final_hists[key] = np.zeros_like(counts)
			final_hists[key] += counts
		for key, count in res.get('scalar_counts', {}).items(): final_scalars[key] += count

	print("Calculating potentials and finalizing results...")
	final_output = defaultdict(lambda: defaultdict(dict))
	for family, dims in FAMILIES_SCHEMA.items():
		for dim in dims:
			bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
			num_bins = len(bin_defs[family][bin_key]) - 1
			obs_counts = final_hists.get(f'{family}_observed_{dim}_counts', np.zeros(num_bins, dtype=np.int64))
			N_obs = np.sum(obs_counts)
			dim_pseudocount = args.pseudocount
			if family in ['pi_pi', 'cation_pi'] and N_obs > 0 and np.any(obs_counts < 10):
				dim_pseudocount = 5.0

			if 'angle' in dim:
				angle_masses = get_angle_ref_masses(bin_defs[family]['angle_edges'])
				N_ref, ref_counts = N_obs, N_obs * angle_masses
				final_output[family]['reference']['angle_reference_masses'] = angle_masses.tolist()
			elif family == 'disulfide':
				N_ref, ref_counts = N_obs, np.full_like(obs_counts, N_obs / num_bins if num_bins > 0 else 0, dtype=float)
			else:
				ref_counts = final_hists.get(f'{family}_reference_{dim}_counts', np.zeros(num_bins, dtype=np.int64))
				N_ref = np.sum(ref_counts)
			
			U_kT = calculate_potentials(obs_counts, ref_counts, dim_pseudocount)
			final_output[family]['observed'][f'{dim}_counts'] = obs_counts.tolist()
			final_output[family]['U_kT'][dim], final_output[family]['U_kcal'][dim] = U_kT.tolist(), (U_kT * args.kT).tolist()
			final_output[family]['N_obs'][dim], final_output[family]['N_ref'][dim] = int(N_obs), int(N_ref)
			oor_count = final_scalars[f'{family}_{dim}_oor']
			if N_obs > 0 and (oor_count / N_obs > 0.01): print(f"  WARNING: For {family}/{dim}, {oor_count}/{N_obs} ({oor_count/N_obs:.1%}) observed values were out of binning range.")

	if args.progress:
		print("\n--- KBP Coverage Summary ---")
		for fam, dims in FAMILIES_SCHEMA.items():
			for dim in dims:
				N_obs, obs_counts = final_output[fam]['N_obs'][dim], np.array(final_output[fam]['observed'][f'{dim}_counts'])
				U_kT_arr = np.array(final_output[fam]['U_kT'][dim])
				attractive_bins = np.sum(U_kT_arr < 0)
				print(f"  {fam:<12} {dim:<15} | N_obs: {N_obs:<8} | Empty Bins: {np.sum(obs_counts==0)}/{len(obs_counts)} | Attractive Bins: {attractive_bins}/{len(obs_counts)}")
				if N_obs > 0:
					valid_indices = np.where(~np.isnan(U_kT_arr))[0]
					if len(valid_indices) > 0:
						top5_indices = valid_indices[np.argsort(U_kT_arr[valid_indices])[:5]]
						edges = bin_defs[fam]['chi_edges' if 'chi' in dim else 'rred_edges' if 'rred' in dim else f'{dim}_edges']
						top_bins_str = ", ".join([f"[{edges[i]:.2f}, {edges[i+1]:.2f}): {U_kT_arr[i]:.2f}kT" for i in top5_indices])
						print(f"    - Top 5 Attractive Bins [range): potential]: {top_bins_str}")
	
	meta = { "version": KBP_VERSION, "created": datetime.now(timezone.utc).isoformat(), "kT_kcal_per_mol": args.kT, "pseudocount_base": args.pseudocount, "coarsened_bins": args.coarsen, "input_dir": os.path.abspath(args.input_dir), "n_structures_found": n_found, "n_structures_used": n_used, "angle_reference": "sin-theta-analytic", "n_rings_skipped_due_to_degenerate_normal": final_scalars['rings_skipped_degenerate'], "reference_parameters": {k:v for k,v in vars(args).items() if 'cutoff' in k or 'thresh' in k or 'charge' in k or 'dist' in k}, "binning": {fam: {k: v.tolist() for k, v in bin_defs[fam].items()} for fam in FAMILIES_SCHEMA}}
	output_data = {"meta": meta, "families": convert_defaultdict_to_dict(final_output)}
	
	print(f"\nWriting results to {args.outfile}...")
	with open(args.outfile, 'w') as f: json.dump(output_data, f, indent=2)
		
	if args.npz_out:
		print(f"Writing arrays to {args.npz_out}...")
		npz_dict = {}
		for fam, fam_data in final_output.items():
			for cat, cat_data in fam_data.items():
				if isinstance(cat_data, dict):
					for dim, arr_or_val in cat_data.items():
						npz_dict[f'{fam}_{cat}_{dim}'] = np.array(arr_or_val) if isinstance(arr_or_val, list) else arr_or_val
		for fam, bin_data in output_data['meta']['binning'].items():
			for bin_name, edges in bin_data.items(): npz_dict[f'{fam}_binning_{bin_name}'] = np.array(edges)
		np.savez_compressed(args.npz_out, **npz_dict)

	print("Done.")

if __name__ == "__main__":
	main()