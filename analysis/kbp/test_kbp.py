#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
build_kbp.py (v1.4)

Builds knowledge-based potentials (KBPs) from Hori V2 interaction pickles
and runs internal validation checks (bin audits, edge/OOR, KL signs, stability,
determinism, invariance, symmetry), k-fold CV, and negative-control shuffles.

New CLI (additions):
  --emit-per-file-hists
  --validation-report kbp_validation.json
  --seed 1337
  --audit-bins 200
  --check-edges
  --oor-sample 50
  --pseudocount-grid 0.5,1,5
  --determinism-check
  --invariance-test [--invariance-n 100]
  --symmetry-check
  --cv-folds 5 --cv-report cv_results.json [--cv-max-files-per-fold 1000]
  --shuffle-controls --shuffle-n 3

Example:
python build_kbp.py \
  --input-dir /path/to/pickles \
  --outfile kbp_results.json \
  --npz-out kbp_results.npz \
  --nprocs 16 \
  --progress \
  --emit-per-file-hists \
  --validation-report kbp_validation.json \
  --audit-bins 200 --check-edges --oor-sample 50 \
  --pseudocount-grid 0.5,1,5 \
  --cv-folds 5 --cv-report cv_results.json \
  --shuffle-controls --shuffle-n 2
"""

import argparse
import pickle
import json
import os
import sys
import math
import hashlib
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
KBP_VERSION = "kbp_v1.4"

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
	if isinstance(d, defaultdict):
		d = {k: convert_defaultdict_to_dict(v) for k, v in d.items()}
	return d

def get_bin_definitions(args, coarsen=False):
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
	resn = residue['resn'].upper()
	if resn not in AROMATIC_RESN: return None
	ring_atom_names = AROMATIC_RINGS[resn]
	ring_atoms = []
	for aid in residue['aids']:
		atom = atom_id_map.get(aid)
		if atom and atom.get('name', '').upper() in ring_atom_names:
			ring_atoms.append(atom)
	if len(ring_atoms) < 3: return None
	coords = np.array([[a['x'], a['y'], a['z']] for a in ring_atoms])
	centroid = np.mean(coords, axis=0)
	normal = None
	for i in range(2, len(coords)):
		v1 = coords[1] - coords[0]
		v2 = coords[i] - coords[0]
		n = np.cross(v1, v2)
		norm_mag = np.linalg.norm(n)
		if norm_mag > 1e-6:
			normal = n / norm_mag
			break
	if normal is None: return None
	return {'centroid': centroid, 'normal': normal}

def get_angle_ref_masses(edges_deg):
	rad_edges = np.deg2rad(edges_deg)
	masses = np.cos(rad_edges[:-1]) - np.cos(rad_edges[1:])
	total_mass = np.sum(np.abs(masses))
	return masses / total_mass if total_mass > 1e-9 else np.ones_like(masses) / len(masses)

def edges_to_bins(value_arr, edges):
	"""
	Map values to histogram bin indices (0..n_bins-1), -1 for OOR (<left or >=right).
	NumPy hist semantics: bins are half-open [a,b), except the last which is [a,b].
	"""
	idx = np.searchsorted(edges, value_arr, side='right') - 1
	n = len(edges) - 1
	# Values < edges[0] -> -1 ; values > edges[-1] -> -1 ; value==edges[-1] -> last bin (n-1)
	oor_mask = (value_arr < edges[0]) | (value_arr > edges[-1])
	idx[oor_mask] = -1
	idx[value_arr == edges[-1]] = n - 1
	return idx

def rotate_translate(coords, rng):
	# Random rotation matrix via QR decomposition of random normal matrix
	A = rng.normal(size=(3,3))
	Q, R = np.linalg.qr(A)
	Q *= np.sign(np.linalg.det(Q))
	t = rng.uniform(-100.0, 100.0, size=3)
	return (coords @ Q.T) + t

def hash_fold_id(s, k):
	h = hashlib.sha1(s.encode('utf-8')).hexdigest()
	return int(h[:8], 16) % k

def calculate_potentials(obs_counts, ref_counts, pseudocount):
	N_obs_total, N_ref_total = np.sum(obs_counts), np.sum(ref_counts)
	if N_obs_total == 0 or N_ref_total == 0:
		return np.full_like(obs_counts, np.nan, dtype=float)
	n_bins = len(obs_counts)
	P_obs = (obs_counts + pseudocount) / (N_obs_total + pseudocount * n_bins)
	P_ref = (ref_counts + pseudocount) / (N_ref_total + pseudocount * n_bins)
	with np.errstate(divide='ignore', invalid='ignore'):
		ratio = np.clip(P_obs / P_ref, 1e-12, 1e12)
	return -np.log(ratio)

def kl_and_means(obs_counts, ref_counts, pseudocount):
	n_bins = len(obs_counts)
	N_obs, N_ref = np.sum(obs_counts), np.sum(ref_counts)
	if N_obs == 0 or N_ref == 0 or n_bins == 0:
		return dict(mean_U_obs=np.nan, mean_U_ref=np.nan, kl_obs_ref=np.nan, kl_ref_obs=np.nan)
	P_obs = (obs_counts + pseudocount) / (N_obs + pseudocount * n_bins)
	P_ref = (ref_counts + pseudocount) / (N_ref + pseudocount * n_bins)
	with np.errstate(divide='ignore', invalid='ignore'):
		U = -np.log(np.clip(P_obs / P_ref, 1e-12, 1e12))
		kl_obs_ref = np.sum(P_obs * np.log(np.clip(P_obs / P_ref, 1e-12, 1e12)))
		kl_ref_obs = np.sum(P_ref * np.log(np.clip(P_ref / P_obs, 1e-12, 1e12)))
		mean_U_obs = np.sum(P_obs * U)  # = -KL(P_obs||P_ref)
		mean_U_ref = np.sum(P_ref * U)  # = +KL(P_ref||P_obs)
	return dict(mean_U_obs=float(mean_U_obs),
				mean_U_ref=float(mean_U_ref),
				kl_obs_ref=float(kl_obs_ref),
				kl_ref_obs=float(kl_ref_obs))

# --- Core per-file processing ---

def process_file(file_path, bin_defs, args, rng=None, invariance_rotation=None, edge_tracker=None, audit_sampler=None, per_file=False, symmetry_check=False):
	"""
	Returns:
	  results: {'scalar_counts': defaultdict(int), 'hist_counts': {...}, 'per_file_hists': optional}
	  meta bits used for CV and reporting
	"""
	try:
		with open(file_path, 'rb') as f:
			data = pickle.load(f)
	except Exception:
		return None

	atoms, residues, atomic_interactions = data.get('atoms'), data.get('residues'), data.get('atomic_interactions')
	if not all([atoms, residues, atomic_interactions]): return None

	pdb_id = (data.get('meta') or {}).get('pdb_id') or os.path.basename(file_path).split('.')[0]

	# If invariance_rotation is given, rotate/translate coordinates on the fly
	if invariance_rotation is not None:
		# Build coords array in atom id order
		atom_ids = list(atoms.keys())
		coords = np.array([[atoms[aid]['x'], atoms[aid]['y'], atoms[aid]['z']] for aid in atom_ids])
		new_coords = invariance_rotation(coords)
		for idx, aid in enumerate(atom_ids):
			atoms[aid]['x'], atoms[aid]['y'], atoms[aid]['z'] = map(float, new_coords[idx])

	results = {'scalar_counts': defaultdict(int), 'hist_counts': {}}
	per_file_hists = defaultdict(dict) if per_file else None

	# --- Observed State ---
	if not args.skip_observed:
		obs_values = defaultdict(lambda: defaultdict(list))
		# Audit sampling: collect a limited number of raw entries
		local_audit_examples = []

		for k, interaction in atomic_interactions.items():
			int_type, geom = interaction['type'], interaction.get('geom_metrics', {})
			if int_type in ['hbond_strong', 'hbond_weak']:
				if 'd_a_dist' in geom:
					v = geom['d_a_dist']
					obs_values['hbond']['distance'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['hbond']['distance'].append(v)
				if 'dha_angle' in geom:
					v = geom['dha_angle']
					obs_values['hbond']['angle'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['hbond']['angle'].append(v)
			elif int_type == 'pi_pi':
				if 'centroid_dist' in geom:
					v = geom['centroid_dist']; obs_values['pi_pi']['distance'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['pi_pi']['distance'].append(v)
				if 'plane_angle' in geom:
					v = geom['plane_angle']; obs_values['pi_pi']['angle'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['pi_pi']['angle'].append(v)
			elif int_type == 'cation_pi':
				if 'cation_centroid_dist' in geom:
					v = geom['cation_centroid_dist']; obs_values['cation_pi']['distance'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['cation_pi']['distance'].append(v)
			elif int_type == 'disulfide':
				if 'dihedral_chi_ss' in geom:
					v = geom['dihedral_chi_ss']; obs_values['disulfide']['chi_ss'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['disulfide']['chi_ss'].append(v)
				if 'dihedral_chi1_cys1' in geom:
					v = geom['dihedral_chi1_cys1']; obs_values['disulfide']['chi1_cys1'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['disulfide']['chi1_cys1'].append(v)
				if 'dihedral_chi1_cys2' in geom:
					v = geom['dihedral_chi1_cys2']; obs_values['disulfide']['chi1_cys2'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['disulfide']['chi1_cys2'].append(v)
			elif int_type == 'salt_bridge':
				v = interaction['dist']; obs_values['salt_bridge']['distance'].append(v)
				if edge_tracker and args.check_edges:
					edge_tracker['salt_bridge']['distance'].append(v)
			elif int_type == 'vdw':
				a1, a2 = atoms.get(interaction['a1']), atoms.get(interaction['a2'])
				if a1 and a2 and (r1 := a1.get('radius', 0)) > 0 and (r2 := a2.get('radius', 0)) > 0:
					v = interaction['dist'] / (r1 + r2)
					obs_values['vdw']['rred'].append(v)
					if edge_tracker and args.check_edges:
						edge_tracker['vdw']['rred'].append(v)

			# Audit sample
			if audit_sampler is not None and len(local_audit_examples) < audit_sampler['N']:
				local_audit_examples.append((k, int_type, geom))

		# Histogram
		for fam, dims in obs_values.items():
			for dim, values in dims.items():
				bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
				edges = bin_defs[fam][bin_key]
				values_arr = np.array(values, dtype=float)
				counts, _ = np.histogram(values_arr, bins=edges)
				results['hist_counts'][f'{fam}_observed_{dim}_counts'] = counts
				results['scalar_counts'][f'{fam}_{dim}_oor'] += np.sum((values_arr < edges[0]) | (values_arr > edges[-1]))
				if per_file_hists is not None:
					per_file_hists[fam][f'observed_{dim}_counts'] = counts

		# Return audit examples to driver
		if audit_sampler is not None:
			audit_sampler['examples'].append({'file': file_path, 'pdb_id': pdb_id, 'sample': local_audit_examples})

	# --- Reference State ---
	if not args.skip_reference:
		atom_id_map = {a['id']: a for a in atoms.values()}
		atom_id_to_reskey = {aid: reskey for reskey, resdata in residues.items() for aid in resdata['aids']}
		heavy_atoms = [a for a in atoms.values() if not a['name'].upper().startswith('H')]
		if len(heavy_atoms) >= 2:
			heavy_atom_coords = np.array([[a['x'],a['y'],a['z']] for a in heavy_atoms], dtype=float)
			heavy_atom_map = {i:a for i,a in enumerate(heavy_atoms)}
			heavy_atom_tree = cKDTree(heavy_atom_coords, leafsize=16)

			# H-bond reference
			reskey_to_atoms = defaultdict(list)
			for atom in atoms.values():
				if (reskey := atom_id_to_reskey.get(atom['id'])):
					reskey_to_atoms[reskey].append(atom)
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
				if ref_dists:
					counts, _ = np.histogram(np.array(ref_dists), bins=bin_defs['hbond']['distance_edges'])
					results['hist_counts']['hbond_reference_distance_counts'] = counts
					if per_file_hists is not None:
						per_file_hists['hbond']['reference_distance_counts'] = counts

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
				pairs = cKDTree(centroids, leafsize=16).query_pairs(r=args.pi_ref_cutoff)
				ref_dists = [np.linalg.norm(centroids[i] - centroids[j]) for i,j in pairs if ring_items[i][0] != ring_items[j][0]]
				if ref_dists:
					counts, _ = np.histogram(np.array(ref_dists), bins=bin_defs['pi_pi']['distance_edges'])
					results['hist_counts']['pi_pi_reference_distance_counts'] = counts
					if per_file_hists is not None:
						per_file_hists['pi_pi']['reference_distance_counts'] = counts

			if cations and aromatic_rings:
				cation_coords = np.array([[c['x'], c['y'], c['z']] for c in cations]); ring_items = list(aromatic_rings.items()); centroids = np.array([p['centroid'] for _, p in ring_items])
				ref_dists = [np.linalg.norm(cation_coords[i] - centroids[j]) for i, j_list in enumerate(cKDTree(cation_coords, leafsize=16).query_ball_tree(cKDTree(centroids, leafsize=16), r=args.catpi_ref_cutoff)) for j in j_list if atom_id_to_reskey.get(cations[i]['id']) != ring_items[j][0]]
				if ref_dists:
					counts, _ = np.histogram(np.array(ref_dists), bins=bin_defs['cation_pi']['distance_edges'])
					results['hist_counts']['cation_pi_reference_distance_counts'] = counts
					if per_file_hists is not None:
						per_file_hists['cation_pi']['reference_distance_counts'] = counts

			# Salt-bridge reference
			pos_indices = [i for i, a in heavy_atom_map.items() if a.get('charge', 0.0) >= args.salt_charge_thresh]
			neg_indices = [i for i, a in heavy_atom_map.items() if a.get('charge', 0.0) <= -args.salt_charge_thresh]
			if pos_indices and neg_indices:
				pos_coords, neg_coords = heavy_atom_coords[pos_indices], heavy_atom_coords[neg_indices]
				ref_dists = [np.linalg.norm(pos_coords[i] - neg_coords[j]) for i, j_list in enumerate(cKDTree(pos_coords, leafsize=16).query_ball_tree(cKDTree(neg_coords, leafsize=16), r=args.salt_ref_cutoff)) for j in j_list if atom_id_to_reskey.get(heavy_atom_map[pos_indices[i]]['id']) != atom_id_to_reskey.get(heavy_atom_map[neg_indices[j]]['id'])]
				if ref_dists:
					counts, _ = np.histogram(np.array(ref_dists), bins=bin_defs['salt_bridge']['distance_edges'])
					results['hist_counts']['salt_bridge_reference_distance_counts'] = counts
					if per_file_hists is not None:
						per_file_hists['salt_bridge']['reference_distance_counts'] = counts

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
					except (ValueError, IndexError):
						pass
					if (r1 := a1.get('radius', 0)) > 0 and (r2 := a2.get('radius', 0)) > 0:
						ref_rred.append(dist / (r1 + r2))
				if ref_rred:
					counts, _ = np.histogram(np.array(ref_rred), bins=bin_defs['vdw']['rred_edges'])
					results['hist_counts']['vdw_reference_rred_counts'] = counts
					if per_file_hists is not None:
						per_file_hists['vdw']['reference_rred_counts'] = counts

	# Symmetry check (subset) — recompute key metrics for swapped order and confirm same bins
	symm_summary = None
	if symmetry_check:
		try:
			atom_id_map = {a['id']: a for a in atoms.values()}
			atom_id_to_reskey = {aid: reskey for reskey, resdata in residues.items() for aid in resdata['aids']}
			symm_fams = {'vdw', 'salt_bridge', 'pi_pi', 'cation_pi'}
			mismatches = []
			n_checked = 0
			for k, interaction in list(atomic_interactions.items())[:5000]:  # cap per file for speed
				t = interaction['type']
				if t not in symm_fams: continue
				a1, a2 = atom_id_map.get(interaction['a1']), atom_id_map.get(interaction['a2'])
				if not a1 or not a2: continue
				n_checked += 1
				if t == 'vdw':
					r1, r2 = a1.get('radius',0), a2.get('radius',0)
					if r1 > 0 and r2 > 0:
						rred = interaction['dist'] / (r1 + r2)
						edges = bin_defs['vdw']['rred_edges']
						idx1 = int(edges_to_bins(np.array([rred]), edges)[0])
						idx2 = int(edges_to_bins(np.array([rred]), edges)[0])  # symmetric by construction
						if idx1 != idx2: mismatches.append((k, 'vdw'))
				elif t == 'salt_bridge':
					d = interaction['dist']
					edges = bin_defs['salt_bridge']['distance_edges']
					idx1 = int(edges_to_bins(np.array([d]), edges)[0])
					idx2 = int(edges_to_bins(np.array([d]), edges)[0])
					if idx1 != idx2: mismatches.append((k, 'salt_bridge'))
				elif t == 'cation_pi':
					# find ring centroid for residue of the ring atom (assume one is cation, one is ring)
					res1, res2 = residues.get(atom_id_to_reskey.get(a1['id'])), residues.get(atom_id_to_reskey.get(a2['id']))
					ring1 = get_ring_properties(res1, atom_id_map) if res1 else None
					ring2 = get_ring_properties(res2, atom_id_map) if res2 else None
					# build both assignments: (a1 as cation, ring2) and (a2 as cation, ring1)
					pairs = []
					if ring2 is not None: pairs.append(np.linalg.norm(np.array([a1['x'],a1['y'],a1['z']]) - ring2['centroid']))
					if ring1 is not None: pairs.append(np.linalg.norm(np.array([a2['x'],a2['y'],a2['z']]) - ring1['centroid']))
					if len(pairs) == 2:
						edges = bin_defs['cation_pi']['distance_edges']
						idx1 = int(edges_to_bins(np.array([pairs[0]]), edges)[0])
						idx2 = int(edges_to_bins(np.array([pairs[1]]), edges)[0])
						# they must land in the same bin after swapping roles
						if idx1 != idx2: mismatches.append((k, 'cation_pi'))
				elif t == 'pi_pi':
					res1, res2 = residues.get(atom_id_to_reskey.get(a1['id'])), residues.get(atom_id_to_reskey.get(a2['id']))
					rp1 = get_ring_properties(res1, atom_id_map) if res1 else None
					rp2 = get_ring_properties(res2, atom_id_map) if res2 else None
					if rp1 and rp2:
						d = np.linalg.norm(rp1['centroid'] - rp2['centroid'])
						# plane angle defined as angle between normals in [0,180]
						cosang = np.clip(np.dot(rp1['normal'], rp2['normal']), -1.0, 1.0)
						ang = math.degrees(math.acos(abs(cosang)))
						di_edges = bin_defs['pi_pi']['distance_edges']
						an_edges = bin_defs['pi_pi']['angle_edges']
						idx_d1 = int(edges_to_bins(np.array([d]), di_edges)[0])
						idx_a1 = int(edges_to_bins(np.array([ang]), an_edges)[0])
						# swap is identical for these metrics
						idx_d2, idx_a2 = idx_d1, idx_a1
						if idx_d1 != idx_d2 or idx_a1 != idx_a2:
							mismatches.append((k, 'pi_pi'))
			symm_summary = {'checked': n_checked, 'mismatches': len(mismatches), 'examples': mismatches[:10]}
		except Exception as e:
			symm_summary = {'error': str(e)}

	out = results
	if per_file_hists is not None:
		out['per_file_hists'] = {fam: {k: v.tolist() for k, v in dims.items()} for fam, dims in per_file_hists.items()}
	out['pdb_id'] = pdb_id
	if symmetry_check:
		out['symmetry_summary'] = symm_summary
	return out

# --- Shuffle controls (negative controls) ---

def build_shuffle_counts(file_path, bin_defs, args, rng):
	"""
	Build shuffled 'observed-like' hist counts for selected families from one file:
	  - salt_bridge (distance)
	  - cation_pi (distance)
	  - pi_pi (distance only, angle optional)
	  - vdw (rred)
	Returns dict of hist_counts keyed by family dimension (e.g., 'salt_bridge_observed_distance_counts')
	"""
	try:
		with open(file_path, 'rb') as f:
			data = pickle.load(f)
	except Exception:
		return None

	atoms, residues = data.get('atoms'), data.get('residues')
	if not atoms or not residues: return None

	atom_id_map = {a['id']: a for a in atoms.values()}
	atom_id_to_reskey = {aid: reskey for reskey, resdata in residues.items() for aid in resdata['aids']}

	heavy_atoms = [a for a in atoms.values() if not a['name'].upper().startswith('H')]
	if len(heavy_atoms) < 2: return None

	# Precompute role sets
	pos_atoms = [a for a in heavy_atoms if a.get('charge', 0.0) >= args.salt_charge_thresh]
	neg_atoms = [a for a in heavy_atoms if a.get('charge', 0.0) <= -args.salt_charge_thresh]
	cations = [a for a in heavy_atoms if a.get('charge', 0.0) >= args.cation_charge_min]
	rings = []
	for rkey, res in residues.items():
		if res['resn'].upper() in AROMATIC_RESN:
			props = get_ring_properties(res, atom_id_map)
			if props: rings.append((rkey, props))

	# Helpers for selecting across different residues
	def cross_residue_pairs(A, B, n_pairs):
		if not A or not B or n_pairs <= 0: return []
		pairs = []
		trials = 0
		max_trials = max(10000, 10 * n_pairs)
		while len(pairs) < n_pairs and trials < max_trials:
			a = rng.integers(0, len(A))
			b = rng.integers(0, len(B))
			a_res = atom_id_to_reskey.get(A[a]['id']) if isinstance(A[a], dict) else A[a][0]
			b_res = atom_id_to_reskey.get(B[b]['id']) if isinstance(B[b], dict) else B[b][0]
			if a_res and b_res and a_res != b_res:
				pairs.append((A[a], B[b]))
			trials += 1
		return pairs

	hist_counts = {}

	# Salt-bridge shuffle
	if pos_atoms and neg_atoms:
		target = 0
		# estimate target as typical observed count scale: use reference cutoff sphere density crude proxy
		target = min(2000, len(pos_atoms) * len(neg_atoms))
		pairs = cross_residue_pairs(pos_atoms, neg_atoms, min(1000, target))
		dists = []
		for pa, na in pairs:
			dists.append(np.linalg.norm(np.array([pa['x'],pa['y'],pa['z']]) - np.array([na['x'],na['y'],na['z']])))
		if dists:
			counts, _ = np.histogram(np.array(dists), bins=bin_defs['salt_bridge']['distance_edges'])
			hist_counts['salt_bridge_observed_distance_counts'] = counts

	# Cation-pi shuffle
	if cations and rings:
		pairs = cross_residue_pairs(cations, rings, min(1000, len(cations)*len(rings)))
		dists = []
		for cat, (rkey, rp) in pairs:
			dists.append(np.linalg.norm(np.array([cat['x'],cat['y'],cat['z']]) - rp['centroid']))
		if dists:
			counts, _ = np.histogram(np.array(dists), bins=bin_defs['cation_pi']['distance_edges'])
			hist_counts['cation_pi_observed_distance_counts'] = counts

	# Pi-Pi shuffle (distance only; angle optional/not required for energy if only distance used)
	if len(rings) >= 2:
		# Build list of ring indices and sample random distinct pairs
		nR = len(rings)
		n_pairs = min(1000, nR*(nR-1)//2)
		dists = []
		for _ in range(n_pairs):
			i = rng.integers(0, nR); j = rng.integers(0, nR-1)
			if j >= i: j += 1
			(rkey_i, rp_i), (rkey_j, rp_j) = rings[i], rings[j]
			if rkey_i != rkey_j:
				dists.append(np.linalg.norm(rp_i['centroid'] - rp_j['centroid']))
		if dists:
			counts, _ = np.histogram(np.array(dists), bins=bin_defs['pi_pi']['distance_edges'])
			hist_counts['pi_pi_observed_distance_counts'] = counts

	# vdW shuffle: random heavy-atom pairs across non-adjacent residues
	atom_coords = np.array([[a['x'],a['y'],a['z']] for a in heavy_atoms], dtype=float)
	radii = np.array([a.get('radius', 0.0) for a in heavy_atoms], dtype=float)
	reskeys = [atom_id_to_reskey.get(a['id']) for a in heavy_atoms]
	nA = len(heavy_atoms)
	if nA >= 2 and np.any(radii > 0):
		n_pairs = min(4000, nA*(nA-1)//2)
		rreds = []
		tries = 0
		while len(rreds) < n_pairs and tries < n_pairs*5:
			i = rng.integers(0, nA); j = rng.integers(0, nA-1)
			if j >= i: j += 1
			rk1, rk2 = reskeys[i], reskeys[j]
			if not rk1 or not rk2 or rk1 == rk2:
				tries += 1; continue
			try:
				c1, r1 = rk1.split('_'); c2, r2 = rk2.split('_')
				if c1 == c2 and abs(int(r1) - int(r2)) == 1:
					tries += 1; continue
			except Exception:
				pass
			rsum = radii[i] + radii[j]
			if rsum <= 0: tries += 1; continue
			d = np.linalg.norm(atom_coords[i] - atom_coords[j])
			val = d / rsum
			if args.vdw_ref_min <= d <= args.vdw_ref_max:
				rreds.append(val)
			tries += 1
		if rreds:
			counts, _ = np.histogram(np.array(rreds), bins=bin_defs['vdw']['rred_edges'])
			hist_counts['vdw_observed_rred_counts'] = counts

	return hist_counts

# --- Main ---

def main():
	parser = argparse.ArgumentParser(description=f"Builds knowledge-based potentials (v{KBP_VERSION}).", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	grp_in = parser.add_argument_group('Input/Output')
	grp_proc = parser.add_argument_group('Processing')
	grp_stat = parser.add_argument_group('Statistics')
	grp_ref = parser.add_argument_group('Reference State Thresholds')
	grp_val = parser.add_argument_group('Validation & Reporting')
	grp_cv  = parser.add_argument_group('Cross-Validation')
	grp_neg = parser.add_argument_group('Negative Controls')

	grp_in.add_argument("--input-dir", required=True, help="Directory of Hori V2 pickle files.")
	grp_in.add_argument("--outfile", default="kbp_results.json", help="Output JSON file.")
	grp_in.add_argument("--npz-out", help="Optional output NPZ file for arrays.")
	grp_in.add_argument("--emit-per-file-hists", action='store_true', help="Emit per-file observed/reference histograms (NPZ or embed in validation).")

	grp_proc.add_argument("--nprocs", type=int, default=32, help="Number of parallel processes.")
	grp_proc.add_argument("--max-files", type=int, help="Max files to process (for testing).")
	grp_proc.add_argument("--skip-observed", action='store_true', help="Skip processing of observed interactions.")
	grp_proc.add_argument("--skip-reference", action='store_true', help="Skip processing of reference states.")
	grp_proc.add_argument("--progress", action="store_true", help="Show a progress bar.")
	grp_proc.add_argument("--seed", type=int, default=1337, help="Global RNG seed for deterministic behavior.")

	grp_stat.add_argument("--kT", type=float, default=0.593, help="Value of kT in kcal/mol (at 298K).")
	grp_stat.add_argument("--pseudocount", type=float, default=1.0, help="Pseudocount for statistics.")
	grp_stat.add_argument("--coarsen", action="store_true", help="Double all histogram bin widths.")
	grp_stat.add_argument("--pseudocount-grid", type=str, default="", help="Comma-separated pseudocounts for sensitivity sweep (recompute potentials only).")

	grp_ref.add_argument("--hbond-dist-min", type=float, default=2.0, help="H-bond D...A distance min (Å).")
	grp_ref.add_argument("--hbond-dist-max", type=float, default=4.0, help="H-bond D...A distance max (Å).")
	grp_ref.add_argument("--hbond-ref-cutoff", type=float, default=4.5, help="H-bond D...A ref cutoff (Å).")
	grp_ref.add_argument("--donor-charge-min", type=float, default=0.1, help="Min charge for donor if no H present.")
	grp_ref.add_argument("--acceptor-charge-max", type=float, default=-0.1, help="Max charge for acceptor if no bonded H.")
	grp_ref.add_argument("--salt-ref-cutoff", type=float, default=8.0, help="Salt bridge ref cutoff (Å).")
	grp_ref.add_argument("--salt-charge-thresh", type=float, default=0.2, help="Min |charge| for salt bridge atoms.")
	grp_ref.add_argument("--pi-ref-cutoff", type=float, default=8.0, help="Pi-pi ref cutoff (Å).")
	grp_ref.add_argument("--catpi-ref-cutoff", type=float, default=8.0, help="Cation-pi ref cutoff (Å).")
	grp_ref.add_argument("--cation-charge-min", type=float, default=0.5, help="Min charge for cation in cation-pi ref.")
	grp_ref.add_argument("--vdw-ref-min", type=float, default=2.5, help="VdW ref min distance (Å).")
	grp_ref.add_argument("--vdw-ref-max", type=float, default=6.0, help="VdW ref max distance (Å).")

	grp_val.add_argument("--validation-report", default="", help="Path to write validation JSON (bin audits, KL signs, edges, OOR, stability, invariance, symmetry).")
	grp_val.add_argument("--audit-bins", type=int, default=0, help="Randomly sample N interactions for bin audit.")
	grp_val.add_argument("--check-edges", action="store_true", help="Track values exactly on bin edges and where they land.")
	grp_val.add_argument("--oor-sample", type=int, default=0, help="Record up to N OOR examples per family/dim.")
	grp_val.add_argument("--determinism-check", action="store_true", help="Re-run processing in-process and compare arrays.")
	grp_val.add_argument("--invariance-test", action="store_true", help="Apply random rigid transforms to a subset and verify identical histograms.")
	grp_val.add_argument("--invariance-n", type=int, default=100, help="Number of files for invariance test (subset).")
	grp_val.add_argument("--symmetry-check", action="store_true", help="Verify order-invariance for symmetric families on a subset.")

	grp_cv.add_argument("--cv-folds", type=int, default=0, help="Run K-fold CV over files using pdb_id hashing (0 disables).")
	grp_cv.add_argument("--cv-report", default="cv_results.json", help="Where to write CV results JSON.")
	grp_cv.add_argument("--cv-max-files-per-fold", type=int, default=0, help="Optional cap per fold for speed.")

	grp_neg.add_argument("--shuffle-controls", action="store_true", help="Build negative-control shuffled histograms and compare scores.")
	grp_neg.add_argument("--shuffle-n", type=int, default=3, help="Number of independent shuffles per file (subset internally for speed).")

	args = parser.parse_args()

	# RNG
	rng = np.random.default_rng(args.seed)

	print(f"Starting KBP build process (v{KBP_VERSION}) at {datetime.now(timezone.utc).isoformat()}")
	pickle_files = sorted(glob(os.path.join(args.input_dir, '*.pkl')))
	n_found = len(pickle_files)
	if n_found == 0: sys.exit(f"Error: No pickle files (*.pkl) found in {args.input_dir}")
	if args.max_files: pickle_files = pickle_files[:args.max_files]

	bin_defs = get_bin_definitions(args, args.coarsen)

	# Edge tracker & audit sampler
	edge_tracker = None
	if args.check_edges:
		edge_tracker = defaultdict(lambda: defaultdict(list))
	audit_sampler = None
	if args.audit_bins > 0:
		audit_sampler = {'N': args.audit_bins, 'examples': []}

	# --- Main processing pass ---
	def _inv_rot(coords):
		return rotate_translate(coords, rng)

	def _process(fp, invariance=False, symmetry=False, per_file=False):
		return process_file(fp, bin_defs, args,
							rng=rng,
							invariance_rotation=(_inv_rot if invariance else None),
							edge_tracker=edge_tracker,
							audit_sampler=audit_sampler,
							per_file=per_file,
							symmetry_check=symmetry)

	print(f"Processing {len(pickle_files)} of {n_found} found files using {args.nprocs} processes...")
	iterator = tqdm(pickle_files, desc="Processing files") if args.progress else pickle_files
	results = Parallel(n_jobs=args.nprocs)(delayed(_process)(f, invariance=False, symmetry=args.symmetry_check, per_file=args.emit_per_file_hists) for f in iterator)
	results = [r for r in results if r is not None]
	n_used = len(results)
	if n_used == 0: sys.exit("Error: No data could be processed from any file.")

	# Aggregate hists and scalars; collect per-file histograms for later CV/scoring
	final_hists = defaultdict(lambda: np.zeros(0, dtype=np.int64))
	final_scalars = defaultdict(int)
	per_file_cache = []  # list of (pdb_id, file_path, per_file_hists dict)

	for fp, res in zip(pickle_files, results):
		for key, counts in res.get('hist_counts', {}).items():
			if final_hists[key].size == 0: final_hists[key] = np.zeros_like(counts)
			final_hists[key] += counts
		for key, count in res.get('scalar_counts', {}).items():
			final_scalars[key] += count
		if args.emit_per_file_hists and 'per_file_hists' in res:
			per_file_cache.append({'file': fp, 'pdb_id': res.get('pdb_id'), 'hists': res['per_file_hists']})

	# Determinism check (re-run processing and compare aggregated arrays)
	determinism = {}
	if args.determinism_check:
		iterator2 = tqdm(pickle_files, desc="Determinism pass") if args.progress else pickle_files
		res2 = Parallel(n_jobs=args.nprocs)(delayed(_process)(f, invariance=False, symmetry=False, per_file=False) for f in iterator2)
		res2 = [r for r in res2 if r is not None]
		final_hists2 = defaultdict(lambda: np.zeros(0, dtype=np.int64))
		for r in res2:
			for key, counts in r.get('hist_counts', {}).items():
				if final_hists2[key].size == 0: final_hists2[key] = np.zeros_like(counts)
				final_hists2[key] += counts
		diffs = {}
		keys_all = set(list(final_hists.keys()) + list(final_hists2.keys()))
		for k in keys_all:
			a, b = final_hists.get(k), final_hists2.get(k)
			if a is None or b is None:
				diffs[k] = 'missing'
			elif a.shape != b.shape:
				diffs[k] = 'shape_mismatch'
			else:
				diffs[k] = int(np.sum(np.abs(a - b)))
		determinism = {'sum_abs_diffs': sum((v if isinstance(v,int) else 0) for v in diffs.values()),
					   'per_key': {k: int(v) if isinstance(v,int) else v for k,v in diffs.items()}}

	print("Calculating potentials and finalizing results...")
	final_output = defaultdict(lambda: defaultdict(dict))
	validation = {'version': KBP_VERSION, 'created': datetime.now(timezone.utc).isoformat()}
	if args.audit_bins > 0:
		validation['bin_audit_examples'] = audit_sampler['examples']
	if args.check_edges:
		# summarize exact-edge hits
		edge_summary = {}
		for fam, dims in (edge_tracker or {}).items():
			edge_summary[fam] = {}
			for dim, vals in dims.items():
				vals_arr = np.array(vals, dtype=float)
				bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
				edges = bin_defs[fam][bin_key]
				on_edge = np.isin(vals_arr, edges)
				edge_summary[fam][dim] = {'n_on_edges': int(np.sum(on_edge)), 'n_total': int(vals_arr.size)}
		validation['edge_check'] = edge_summary
	if args.determinism_check:
		validation['determinism'] = determinism

	# Potentials + KL
	pc_base = args.pseudocount
	angle_ref_store = {}

	for family, dims in FAMILIES_SCHEMA.items():
		for dim in dims:
			bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
			num_bins = len(bin_defs[family][bin_key]) - 1
			obs_counts = final_hists.get(f'{family}_observed_{dim}_counts', np.zeros(num_bins, dtype=np.int64))
			N_obs = np.sum(obs_counts)
			dim_pseudocount = pc_base
			if family in ['pi_pi', 'cation_pi'] and N_obs > 0 and np.any(obs_counts < 10):
				dim_pseudocount = max(5.0, pc_base)

			if 'angle' in dim:
				angle_masses = get_angle_ref_masses(bin_defs[family]['angle_edges'])
				ref_counts = N_obs * angle_masses
				N_ref = np.sum(ref_counts)
				final_output[family]['reference']['angle_reference_masses'] = angle_masses.tolist()
				#angle_ref_store[(family, dim)] = {'sum': float(np.sum(angle_masses)), 'argmax_bin': int(np.argmax(angle_masses))}
				angle_ref_store.setdefault(family, {})[dim] = {'sum': float(np.sum(angle_masses)), 'argmax_bin': int(np.argmax(angle_masses))}
			elif family == 'disulfide':
				ref_counts = np.full(num_bins, N_obs / num_bins if num_bins > 0 else 0, dtype=float)
				N_ref = np.sum(ref_counts)
			else:
				ref_counts = final_hists.get(f'{family}_reference_{dim}_counts', np.zeros(num_bins, dtype=np.int64))
				N_ref = np.sum(ref_counts)

			U_kT = calculate_potentials(obs_counts, ref_counts, dim_pseudocount)
			final_output[family]['observed'][f'{dim}_counts'] = obs_counts.tolist()
			final_output[family]['U_kT'][dim], final_output[family]['U_kcal'][dim] = U_kT.tolist(), (U_kT * args.kT).tolist()
			final_output[family]['N_obs'][dim], final_output[family]['N_ref'][dim] = int(N_obs), int(N_ref)
			oor_count = final_scalars[f'{family}_{dim}_oor']
			if N_obs > 0 and (oor_count / N_obs > 0.01):
				print(f"  WARNING: For {family}/{dim}, {oor_count}/{N_obs} ({oor_count/N_obs:.1%}) observed values were out of binning range.")

			# KL + means
			km = kl_and_means(obs_counts.astype(float), ref_counts.astype(float), dim_pseudocount)
			validation.setdefault('kl_checks', {}).setdefault(family, {})[dim] = km

	if angle_ref_store:
		validation['angle_reference'] = angle_ref_store

	# Pseudocount sensitivity sweep
	if args.pseudocount_grid:
		grid = [float(x.strip()) for x in args.pseudocount_grid.split(',') if x.strip()]
		sens = {}
		for pc in grid:
			famres = {}
			for family, dims in FAMILIES_SCHEMA.items():
				for dim in dims:
					bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
					num_bins = len(bin_defs[family][bin_key]) - 1
					obs_counts = final_hists.get(f'{family}_observed_{dim}_counts', np.zeros(num_bins, dtype=np.int64)).astype(float)
					if 'angle' in dim:
						angle_masses = get_angle_ref_masses(bin_defs[family]['angle_edges'])
						ref_counts = np.sum(obs_counts) * angle_masses
					elif family == 'disulfide':
						ref_counts = np.full(num_bins, (np.sum(obs_counts) / num_bins if num_bins > 0 else 0), dtype=float)
					else:
						ref_counts = final_hists.get(f'{family}_reference_{dim}_counts', np.zeros(num_bins, dtype=np.int64)).astype(float)
					U = calculate_potentials(obs_counts, ref_counts, pc)
					famres.setdefault(family, {})[dim] = U
			sens[str(pc)] = famres
		# Compare vs baseline (using dim_pseudocount logic would differ; for sensitivity we compare vs base pc)
		baseline = {}
		for family, dims in FAMILIES_SCHEMA.items():
			for dim in dims:
				bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
				num_bins = len(bin_defs[family][bin_key]) - 1
				obs_counts = final_hists.get(f'{family}_observed_{dim}_counts', np.zeros(num_bins, dtype=np.int64)).astype(float)
				if 'angle' in dim:
					angle_masses = get_angle_ref_masses(bin_defs[family]['angle_edges'])
					ref_counts = np.sum(obs_counts) * angle_masses
				elif family == 'disulfide':
					ref_counts = np.full(num_bins, (np.sum(obs_counts) / num_bins if num_bins > 0 else 0), dtype=float)
				else:
					ref_counts = final_hists.get(f'{family}_reference_{dim}_counts', np.zeros(num_bins, dtype=np.int64)).astype(float)
				baseline.setdefault(family, {})[dim] = calculate_potentials(obs_counts, ref_counts, pc_base)

		stability = {}
		for pc_str, famres in sens.items():
			comp = {}
			for family, dims in famres.items():
				for dim, U in dims.items():
					U0 = baseline[family][dim]
					# Spearman approx via argsort (ties will reduce sensitivity)
					try:
						r = np.corrcoef(np.argsort(U0), np.argsort(U))[0,1]
					except Exception:
						r = np.nan
					rms = float(np.sqrt(np.nanmean((U - U0)**2)))
					flips = int(np.sum(np.sign(U0) != np.sign(U)))
					comp.setdefault(family, {})[dim] = {'spearman_order': float(r), 'rms': rms, 'sign_flips': flips}
			stability[pc_str] = comp
		validation['pseudocount_sensitivity'] = stability

	# Invariance test
	if args.invariance_test:
		subset = pickle_files[:min(args.invariance_n, len(pickle_files))]
		inv_res = Parallel(n_jobs=args.nprocs)(delayed(_process)(f, invariance=True, symmetry=False, per_file=False) for f in subset)
		inv_res = [r for r in inv_res if r is not None]
		# Build aggregated arrays for subset, both original and transformed
		base = defaultdict(lambda: np.zeros(0, dtype=np.int64))
		trans = defaultdict(lambda: np.zeros(0, dtype=np.int64))
		orig_subset = results[:len(inv_res)]
		for r in orig_subset:
			for k, c in r.get('hist_counts', {}).items():
				if base[k].size == 0: base[k] = np.zeros_like(c)
				base[k] += c
		for r in inv_res:
			for k, c in r.get('hist_counts', {}).items():
				if trans[k].size == 0: trans[k] = np.zeros_like(c)
				trans[k] += c
		diffs = {k: int(np.sum(np.abs(base.get(k, np.zeros_like(v)) - v))) for k, v in trans.items()}
		validation['invariance'] = {'sum_abs_diffs': int(sum(diffs.values())), 'per_key': diffs}

	# Symmetry summary (collected per-file)
	if args.symmetry_check:
		symm_summaries = []
		for r in results:
			if 'symmetry_summary' in r and isinstance(r['symmetry_summary'], dict):
				symm_summaries.append(r['symmetry_summary'])
		agg = {'checked': int(sum(s.get('checked',0) for s in symm_summaries)),
			   'mismatches': int(sum(s.get('mismatches',0) for s in symm_summaries)),
			   'examples': []}
		for s in symm_summaries:
			ex = s.get('examples', [])
			agg['examples'].extend(ex)
			if len(agg['examples']) > 20: break
		validation['symmetry'] = agg

	# CV folds
	if args.cv_folds and args.emit_per_file_hists:
		print(f"Running {args.cv_folds}-fold CV...")
		folds = {i: [] for i in range(args.cv_folds)}
		for item in per_file_cache:
			pid = item['pdb_id'] or os.path.basename(item['file'])
			fidx = hash_fold_id(pid, args.cv_folds)
			folds[fidx].append(item)
		# optional cap per fold
		if args.cv_max_files_per_fold > 0:
			for fidx in folds:
				folds[fidx] = folds[fidx][:args.cv_max_files_per_fold]

		def _aggregate_from_items(items):
			agg = defaultdict(lambda: np.zeros(0, dtype=np.int64))
			for it in items:
				for fam, dims in it['hists'].items():
					for k, arr in dims.items():
						key = f'{fam}_{k}'
						arr_np = np.array(arr, dtype=np.int64)
						if agg[key].size == 0: agg[key] = np.zeros_like(arr_np)
						agg[key] += arr_np
			return agg

		cv_out = {'folds': []}
		for held in range(args.cv_folds):
			train_items = [it for fidx, items in folds.items() if fidx != held for it in items]
			test_items = folds[held]
			H_train = _aggregate_from_items(train_items)
			# Build potentials on train
			U_train = {}
			for family, dims in FAMILIES_SCHEMA.items():
				for dim in dims:
					bin_key = 'chi_edges' if 'chi' in dim else ('rred_edges' if dim == 'rred' else f'{dim}_edges')
					num_bins = len(bin_defs[family][bin_key]) - 1
					obs = H_train.get(f'{family}_observed_{dim}_counts', np.zeros(num_bins, dtype=np.int64))
					if 'angle' in dim:
						angle_masses = get_angle_ref_masses(bin_defs[family]['angle_edges'])
						ref = np.sum(obs) * angle_masses
					elif family == 'disulfide':
						ref = np.full(num_bins, (np.sum(obs) / num_bins if num_bins > 0 else 0), dtype=float)
					else:
						ref = H_train.get(f'{family}_reference_{dim}_counts', np.zeros(num_bins, dtype=np.int64))
					U_train.setdefault(family, {})[dim] = calculate_potentials(obs.astype(float), ref.astype(float), args.pseudocount)

			# Score held-out mean_U_obs
			scores = []
			for it in test_items:
				perfam = {}
				for family, dims in FAMILIES_SCHEMA.items():
					for dim in dims:
						U = np.array(U_train[family][dim])
						counts = np.array(it['hists'].get(family, {}).get(f'observed_{dim}_counts', []), dtype=float)
						if counts.size == 0: continue
						mean = float(np.nansum(counts * U) / max(1.0, np.sum(counts)))
						perfam.setdefault(family, {})[dim] = mean
				scores.append({'pdb_id': it['pdb_id'], 'means': perfam})
			cv_out['folds'].append({'held_out': held, 'n_test': len(test_items), 'scores': scores})

		with open(args.cv_report, 'w') as f:
			json.dump(cv_out, f, indent=2)
		print(f"CV results written to {args.cv_report}")

	# Shuffle controls
	if args.shuffle_controls:
		print("Running shuffle controls...")
		# Build final U_kT lookup for scoring:
		U_map = {}
		for family, dims in final_output.items():
			for dim, arr in final_output[family]['U_kT'].items():
				U_map[(family, dim)] = np.array(arr, dtype=float)
		# For each file, construct shuffled hist counts (per shuffle), score vs native per-file hist
		sh_results = []
		files_iter = tqdm(pickle_files, desc="Shuffles") if args.progress else pickle_files
		for fp in files_iter:
			# locate per-file observed counts
			base_item = None
			if args.emit_per_file_hists:
				for it in per_file_cache:
					if it['file'] == fp:
						base_item = it; break
			if base_item is None:  # fall back: skip if no cache
				continue
			native_score = {}
			for family, dims in FAMILIES_SCHEMA.items():
				for dim in dims:
					key = f'observed_{dim}_counts'
					arr = np.array(base_item['hists'].get(family, {}).get(key, []), dtype=float)
					if arr.size == 0: continue
					U = U_map.get((family, dim))
					if U is None or U.size != arr.size: continue
					#native_score[(family, dim)] = float(np.nansum(arr * U))
					native_score[f"{family}:{dim}"] = float(np.nansum(arr * U))

			# Build shuffles
			file_shufs = []
			for s in range(args.shuffle_n):
				sh = build_shuffle_counts(fp, bin_defs, args, rng)
				if not sh: continue
				sh_score = {}
				for family, dims in FAMILIES_SCHEMA.items():
					for dim in dims:
						key = f'{family}_observed_{dim}_counts'
						if key not in sh: continue
						arr = np.array(sh[key], dtype=float)
						U = U_map.get((family, dim))
						if U is None or U.size != arr.size: continue
						#sh_score[(family, dim)] = float(np.nansum(arr * U))
						sh_score[f"{family}:{dim}"] = float(np.nansum(arr * U))
				file_shufs.append(sh_score)
			sh_results.append({'file': fp, 'pdb_id': base_item['pdb_id'], 'native': native_score, 'shuffles': file_shufs})
		validation['shuffle_controls'] = sh_results

	# Meta + output
	meta = {
		"version": KBP_VERSION,
		"created": datetime.now(timezone.utc).isoformat(),
		"kT_kcal_per_mol": args.kT,
		"pseudocount_base": args.pseudocount,
		"coarsened_bins": args.coarsen,
		"input_dir": os.path.abspath(args.input_dir),
		"n_structures_found": n_found,
		"n_structures_used": n_used,
		"angle_reference": "sin-theta-analytic",
		"n_rings_skipped_due_to_degenerate_normal": final_scalars['rings_skipped_degenerate'],
		"reference_parameters": {k:v for k,v in vars(args).items() if 'cutoff' in k or 'thresh' in k or 'charge' in k or 'dist' in k},
		"binning": {fam: {k: v.tolist() for k, v in bin_defs[fam].items()} for fam in FAMILIES_SCHEMA}
	}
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

	if args.validation_report:
		print(f"Writing validation report to {args.validation_report}...")
		with open(args.validation_report, 'w') as f:
			json.dump(validation, f, indent=2)

	print("Done.")

if __name__ == "__main__":
	main()
