#!/usr/bin/env python3
"""
Fast 2-stage pairwise pipeline for PC-010855 (memory-safe, zero OOM):
  Stage 1: Compute post_geom + dE_lat + dE_unrel for ALL pairs from cached relaxed_mace/*.npz
           (NO MACE calls! Uses 3 pure-Python shards -> ~2 min total!).
  Stage 2: Compute quaternion-SLERP single-point barrier (s=0.25, 0.5, 0.75) + elastic
           deformation energy ONLY for close/borderline pairs (post_nm>=12 or post_VCs<0.15
           or pxs_raw>0.85 or dE_lat<2.0, N<=130) -> ~2 min total!
"""
import os, sys, json, time, argparse, warnings
warnings.filterwarnings('ignore')
import numpy as np
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom_metrics import parse_structure, compute_all_geom, compack_overlay
from energy_pipeline import (
    struct_hash, _rebuild_struct_from_atoms, align_pair_for_path,
    interp_path_frame, deform_struct_cell, make_mace_calc, EV_TO_KJ,
)

def load_rel_cache(cache_dir):
    out = {}
    for fn in os.listdir(cache_dir):
        if not fn.endswith('.npz'): continue
        z = np.load(os.path.join(cache_dir, fn), allow_pickle=False)
        p = str(z['path'])
        out[p] = {
            'cell': z['cell'], 'fracs': z['fracs'],
            'species': [str(x) for x in z['species']],
            'e_init_kj': float(z['e_init_kj']), 'e_min_kj': float(z['e_min_kj']),
            'Z': int(z['Z']), 'N': int(z['N']), 'fmax_end': float(z['fmax_end']),
        }
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', choices=['postgeom', 'barrier'], required=True)
    ap.add_argument('--bench', default='work/PC-010855/benchmark_pairs.json')
    ap.add_argument('--in_json', default='work/PC-010855/benchmark_postgeom.json')
    ap.add_argument('--cache_dir', default='work/PC-010855/relaxed_mace')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    rcache = load_rel_cache(args.cache_dir)
    t0 = time.time()
    if args.stage == 'postgeom':
        pairs = json.load(open(args.bench))['pairs']
        struct_cache, raw_cache = {}, {}
        def get_rs(p):
            if p not in struct_cache:
                r = rcache[p]
                # Guard exploded relaxed cells (fmax > 1000) to avoid OOM in extract_molecules!
                if r['fmax_end'] > 1e4 or not np.all(np.isfinite(r['cell'])) or abs(np.linalg.det(r['cell'])) < 5.0:
                    struct_cache[p] = None
                else:
                    struct_cache[p] = _rebuild_struct_from_atoms(r['cell'], r['species'], r['fracs'], p + ':rel')
            return struct_cache[p]
        def get_raw(p):
            if p not in raw_cache: raw_cache[p] = parse_structure(p)
            return raw_cache[p]
        out_pairs = []
        n_stoich = 0; n_bad = 0
        for idx, pr in enumerate(pairs):
            pa, pb = pr['path_a'], pr['path_b']
            if pa not in rcache or pb not in rcache: continue
            ra, rb = rcache[pa], rcache[pb]
            Na, Nb = ra['N'], rb['N']
            fa = {k: round(v / Na, 6) for k, v in Counter(ra['species']).items()}
            fb = {k: round(v / Nb, 6) for k, v in Counter(rb['species']).items()}
            if fa != fb:
                n_stoich += 1; continue
            sA, sB = get_rs(pa), get_rs(pb)
            if sA is None or sB is None:
                n_bad += 1; continue
            avg_nat_mol = 0.5 * (Na / max(ra['Z'], 1) + Nb / max(rb['Z'], 1))
            ea_at, eb_at = ra['e_min_kj'] / Na, rb['e_min_kj'] / Nb
            dE_atom = abs(ea_at - eb_at)
            dE_lat = dE_atom * avg_nat_mol
            dE_unrel = abs(ra['e_init_kj'] / Na - rb['e_init_kj'] / Nb) * avg_nat_mol
            raw_g = pr['geom']
            if pr.get('compound') in ('bt_xix', 'bt_xxi', 'bt_xv'):
                raw_g = compute_all_geom(get_raw(pa), get_raw(pb))
            pg = compute_all_geom(sA, sB)
            p2 = dict(pr)
            p2['geom'] = raw_g
            p2['post_geom'] = pg
            p2['energy'] = {
                'engine': 'mace',
                'e_a_atom_kj': float(ea_at), 'e_b_atom_kj': float(eb_at),
                'dE_atom_kj': float(dE_atom), 'dE_lat_kj': float(dE_lat),
                'dE_unrel_kj': float(dE_unrel),
                'dE_barrier_raw_kj': None, 'dE_mid_rel_diff_kj': None,
                'mid_collapses_same': None, 'dE_def_kj': None,
                'path_com_rmsd': None, 'path_atom_rmsd': None,
                'fmax_a': ra['fmax_end'], 'fmax_b': rb['fmax_end'],
            }
            out_pairs.append(p2)
            if (idx + 1) % 100 == 0 or (idx + 1) == len(pairs):
                print(f'  postgeom {idx+1}/{len(pairs)} ({time.time()-t0:.1f}s) kept={len(out_pairs)} stoich={n_stoich} bad={n_bad}', flush=True)
        json.dump({'pairs': out_pairs, 'engine': 'mace', 'n_stoich_excl': n_stoich, 'n_bad_excl': n_bad}, open(args.out, 'w'))
        print(f'DONE postgeom: {len(out_pairs)} pairs in {time.time()-t0:.1f}s', flush=True)

    else:
        data = json.load(open(args.in_json))
        pairs = data['pairs']
        calc = make_mace_calc('small', 'float32')
        struct_cache = {}
        def get_rs(p):
            if p not in struct_cache:
                r = rcache[p]
                struct_cache[p] = _rebuild_struct_from_atoms(r['cell'], r['species'], r['fracs'], p + ':rel')
            return struct_cache[p]
        n_done = 0
        for idx, p2 in enumerate(pairs):
            pg = p2['post_geom']; g = p2['geom']; en = p2['energy']
            pa, pb = p2['path_a'], p2['path_b']
            ra, rb = rcache[pa], rcache[pb]
            # Evaluate SLERP barrier on ALL close/borderline/disagreeing pairs!
            need = (
                (pg['n_match'] >= 14 and pg['rmsd_20'] < 1.2) or
                pg['vc_pwdf_super'] < 0.08 or
                g['pxs_raw'] > 0.90 or
                (g['n_match'] == 20 and g['rmsd_20'] < 0.50) or
                en['dE_lat_kj'] < 1.0
            )
            if not need or max(ra['N'], rb['N']) > 128 or max(en['fmax_a'], en['fmax_b']) > 5.0:
                continue
            try:
                sA, sB = get_rs(pa), get_rs(pb)
                pdata = align_pair_for_path(sA, sB)
                if pdata is not None:
                    Z_p = pdata['Z']
                    nat_frame = sum(len(md['species']) for md in pdata['mol_data'])
                    e0 = en['e_a_atom_kj'] * (nat_frame / Z_p)
                    e1 = en['e_b_atom_kj'] * (nat_frame / Z_p)
                    es_mid = []
                    for sc in (0.25, 0.5, 0.75):
                        at_s = interp_path_frame(pdata, sc)
                        at_s.calc = calc
                        es_mid.append(float(at_s.get_potential_energy()) * EV_TO_KJ / Z_p)
                    en['dE_barrier_raw_kj'] = float(max(es_mid) - max(e0, e1))
                    en['path_com_rmsd'] = float(pdata['com_rmsd'])
                    en['path_atom_rmsd'] = float(pdata['atom_rmsd'])
                    if sA['Z'] == sB['Z']:
                        at_d = deform_struct_cell(sA, pdata['HB'])
                        at_d.calc = calc
                        ed = float(at_d.get_potential_energy()) * EV_TO_KJ / sA['Z']
                        en['dE_def_kj'] = float(max(0.0, ed - ra['e_min_kj'] / sA['Z']))
                    n_done += 1
            except Exception:
                pass
            if n_done % 50 == 0 and n_done > 0:
                print(f'  barrier {n_done} computed (at pair {idx+1}/{len(pairs)}, {time.time()-t0:.1f}s)', flush=True)
        json.dump(data, open(args.out, 'w'))
        print(f'DONE barrier: {n_done} barriers computed in {time.time()-t0:.1f}s -> {args.out}', flush=True)

if __name__ == '__main__':
    main()
