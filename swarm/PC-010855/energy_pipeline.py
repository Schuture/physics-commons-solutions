#!/usr/bin/env python3
"""
Energetic and basin-connectivity pipeline for PC-010855.
Supports two independent engines:
  - 'mace': MACE-OFF23 (small, trained on SPICE wB97M-D3(BJ)/def2-TZVPPD — independent of QE B86bPBE-XDM!)
  - 'mmff': Periodic MMFF94 (fast C++ buffered-14-7 + 3D Ewald kernel ff_kernel.so)

For each unique crystal structure, performs unconstrained P1 variable-cell relaxation
and caches the minimum. For each benchmark pair (A, B), computes:
  - Post-minimization geometric collapse (post_rmsd20, post_nmatch, post_vc_pwdf,
    post_vc_pwdf_super, post_strain, post_dV_rel, post_rmsd_conf)
  - Lattice-energy gap dE_lat_kj (per molecule) and dE_atom_kj (per atom)
  - Unrelaxed single-point energy gap dE_unrel_kj
  - Quaternion-SLERP molecular pathway barrier dE_barrier_raw_kj (on cell-matched pairs)
  - Shared-averaged-cell midpoint relaxation (for borderline / close pairs, testing PMC13439669!)
  - Rigid-molecule cell-deformation energy dE_def_kj
"""
import os, sys, json, time, math, hashlib, warnings, argparse
warnings.filterwarnings('ignore')
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation, Slerp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom_metrics import (
    parse_structure, extract_molecules, niggli_cell, _transform_struct,
    _enumerate_cell_transforms, _match_mol_perms, _kabsch, compute_all_geom,
    compack_overlay, vc_pwdf,
)

EV_TO_KJ = 96.48533212
KCAL_TO_KJ = 4.184

def struct_hash(path):
    return hashlib.sha1(os.path.abspath(path).encode()).hexdigest()[:16]

def _rebuild_struct_from_atoms(cell, species, fracs, path='relaxed'):
    H = np.asarray(cell, dtype=np.float64)
    fr = np.asarray(fracs, dtype=np.float64) % 1.0
    if np.linalg.det(H) < 0:
        H = H.copy(); H[2] = -H[2]; fr[:, 2] = (-fr[:, 2]) % 1.0
    s = {'cell': H, 'species': list(species), 'fracs': fr, 'temperature': 0.0, 'disordered': False, 'spacegroup': 'P 1', 'path': path}
    s['mols'] = extract_molecules(s)
    s['Z'] = len(s['mols'])
    return s

def align_pair_for_path(A, B):
    """
    Attempt to map B onto A's Niggli cell (det=1, or 2x supercell if Z_A == 2*Z_B)
    and align every molecule in B to a corresponding molecule in A via periodic COM
    Hungarian assignment + rigid-molecule quaternion interpolation data.
    Returns dict or None if incompatible / strain > 0.65.
    """
    if A['Z'] == 2 * B['Z']:
        det_t = 2
    elif 2 * A['Z'] == B['Z']:
        sw = align_pair_for_path(B, A)
        if sw is None:
            return None
        sw['swapped'] = True
        return sw
    elif A['Z'] == B['Z']:
        det_t = 1
    else:
        return None
    HA, PA = niggli_cell(A['cell'])
    HB, PB = niggli_cell(B['cell'])
    An = _transform_struct(A, PA)
    Bn = _transform_struct(B, PB)
    cands = _enumerate_cell_transforms(An['cell'], Bn['cell'], max_len_ratio=1.45, max_ang_diff=35.0, max_cands=25, det_target=det_t)
    if not cands:
        # Fallback: identity cell if close
        cands = [(0.5, np.eye(3, dtype=int))] if det_t == 1 else []
    if not cands:
        return None
    # Re-extract molecules of An once
    sA = _rebuild_struct_from_atoms(An['cell'], An['species'], An['fracs'], 'An')
    if sA['Z'] != max(A['Z'], B['Z']):
        return None
    molsA = sA['mols']
    Z = len(molsA)
    centA_f = np.array([m['fracs'].mean(axis=0) for m in molsA])
    # Try best cell candidates (lowest strain) AND allow cell-origin shift matching molecule 0 of A to each molecule of B!
    best_path = None
    best_score = 1e9
    for sn, P in cands[:6]:
        Bt = _transform_struct(Bn, P)
        sB = _rebuild_struct_from_atoms(Bt['cell'], Bt['species'], Bt['fracs'], 'Bt')
        if sB['Z'] != Z:
            continue
        molsB = sB['mols']
        # Also test enantiomorph/inversion of B (-f) for achiral/enantiomorph settings!
        for inv_flag in (False, True):
            if inv_flag:
                mB_f_all = [(-m['fracs']) for m in molsB]
                HB_use = sB['cell']
            else:
                mB_f_all = [m['fracs'] for m in molsB]
                HB_use = sB['cell']
            # Test origin shifts placing mol B[k] onto mol A[0] (try up to min(Z, 4) candidate targets)
            cB_f_all = np.array([mf.mean(axis=0) for mf in mB_f_all])
            # Match molecule 0 of A to each molecule k of B
            for k0 in range(min(Z, 8)):
                shift = centA_f[0] - cB_f_all[k0]
                cB_sh = (cB_f_all + shift[None, :]) % 1.0
                # Pairwise minimum-image fractional distance matrix in cell sA (using average cell)
                H_avg = 0.5 * (sA['cell'] + HB_use)
                df = cB_sh[None, :, :] - centA_f[:, None, :]
                df_w = df - np.round(df)
                dmat = np.linalg.norm(df_w @ H_avg, axis=-1)
                ri, ci = linear_sum_assignment(dmat)
                com_rmsd = float(np.sqrt(np.mean(dmat[ri, ci] ** 2)))
                if com_rmsd > 3.0:
                    continue
                # Quick heavy-atom distance check after optimal atom permutation per molecule
                # Using common fractional cell frame: map each mol via rigid centroid + Kabsch rotation
                mol_data = []
                tot_disp2 = 0.0
                tot_at = 0
                ok = True
                for i_a, j_b in zip(ri, ci):
                    ma = molsA[i_a]
                    mb_sp = molsB[j_b]['species']
                    mb_fr = mB_f_all[j_b] + shift[None, :]
                    # Wrap mb centroid to nearest periodic image of ma centroid
                    dfc = mb_fr.mean(axis=0) - ma['fracs'].mean(axis=0)
                    mb_fr = mb_fr - np.round(dfc)[None, :]
                    mb_cart = mb_fr @ HB_use
                    ma_cart = ma['cart']
                    perms = _match_mol_perms(ma_cart, ma['species'], mb_cart, mb_sp, max_perms=12)
                    if not perms:
                        ok = False; break
                    best_p = None; best_r = 99.0; best_R = np.eye(3)
                    # Check rigid alignment in molecule-centered frame (only proper rotations for physical path!)
                    cA0 = ma_cart.mean(axis=0); cB0 = mb_cart.mean(axis=0)
                    for pm in perms:
                        P0 = ma_cart - cA0
                        Q0 = mb_cart[pm] - cB0
                        # Direct atom-to-atom RMSD (unrotated!) — picks closest periodic orientation!
                        r_dir = float(np.sqrt(np.mean(np.sum((P0 - Q0) ** 2, axis=1))))
                        if r_dir < best_r:
                            best_r = r_dir; best_p = pm
                    # Compute proper rotation R taking P0 -> Q0 (for quaternion SLERP!)
                    P0 = ma_cart - cA0
                    Q0 = mb_cart[best_p] - cB0
                    R_ab, _, _ = _kabsch(P0, Q0, allow_reflection=False)
                    # Check if Q0 is actually inverted relative to P0 (if so, skip or handle)
                    disp = (ma_cart - mb_cart[best_p])
                    tot_disp2 += float(np.sum(disp * disp))
                    tot_at += len(ma['species'])
                    mol_data.append({
                        'species': ma['species'],
                        'cA_f': ma['fracs'].mean(axis=0),
                        'cB_f': mb_fr.mean(axis=0),
                        'P0': P0,
                        'Q0': Q0,
                        'R_ab': R_ab,
                    })
                if not ok:
                    continue
                score = math.sqrt(tot_disp2 / max(tot_at, 1)) + 0.5 * sn
                if score < best_score:
                    best_score = score
                    best_path = {
                        'HA': sA['cell'],
                        'HB': HB_use,
                        'Z': Z,
                        'strain': float(sn),
                        'com_rmsd': com_rmsd,
                        'atom_rmsd': math.sqrt(tot_disp2 / max(tot_at, 1)),
                        'mol_data': mol_data,
                        'inverted': inv_flag,
                        'swapped': False,
                    }
    return best_path

def interp_path_frame(pdata, s):
    """Generate crystal frame at reaction coordinate s in [0, 1] using quaternion SLERP + linear COM/cell."""
    from ase import Atoms
    H = (1.0 - s) * pdata['HA'] + s * pdata['HB']
    syms, pos = [], []
    for md in pdata['mol_data']:
        cf = (1.0 - s) * md['cA_f'] + s * md['cB_f']
        cc = cf @ H
        # Interpolate rotation via Rotation.from_matrix + SLERP from I to R_ab
        rot_vec = Rotation.from_matrix(md['R_ab'].T).as_rotvec() # row-vector convention: P0 @ R_ab ~ Q0 => R_ab.T @ P0.T ~ Q0.T
        R_s = Rotation.from_rotvec(s * rot_vec).as_matrix().T
        # Also blend internal conformation smoothly in molecule-aligned frame!
        Q0_back = md['Q0'] @ md['R_ab'].T
        int_s = (1.0 - s) * md['P0'] + s * Q0_back
        coords = cc[None, :] + int_s @ R_s
        syms.extend(md['species'])
        pos.append(coords)
    pos_arr = np.vstack(pos)
    return Atoms(symbols=syms, positions=pos_arr, cell=H, pbc=True)

def deform_struct_cell(A, H_target):
    """Deform A's lattice to H_target keeping molecular centroids fractional & internal geometry rigid."""
    from ase import Atoms
    syms, pos = [], []
    for m in A['mols']:
        cf = m['fracs'].mean(axis=0)
        cc = cf @ H_target
        coords = cc[None, :] + (m['cart'] - m['cart'].mean(axis=0)[None, :])
        syms.extend(m['species'])
        pos.append(coords)
    return Atoms(symbols=syms, positions=np.vstack(pos), cell=H_target, pbc=True)

def make_mace_calc(model='small', dtype='float32'):
    import torch
    from mace.calculators import mace_off
    torch.set_num_threads(1)
    return mace_off(model=model, device='cpu', default_dtype=dtype)

def relax_one_mace(calc, s, fmax=0.05, steps=80):
    from ase import Atoms
    from ase.filters import FrechetCellFilter
    from ase.optimize import LBFGS
    at = Atoms(symbols=s['species'], scaled_positions=s['fracs'], cell=s['cell'], pbc=True)
    at.calc = calc
    e_init = float(at.get_potential_energy()) * EV_TO_KJ
    try:
        opt = LBFGS(FrechetCellFilter(at), logfile=None)
        opt.run(fmax=fmax, steps=steps)
        nsteps = int(opt.get_number_of_steps())
    except Exception:
        nsteps = 0
    e_min = float(at.get_potential_energy()) * EV_TO_KJ
    f_all = at.get_forces()
    fmax_end = float(np.max(np.linalg.norm(f_all, axis=1)))
    return {
        'cell': at.get_cell().array.copy(),
        'fracs': at.get_scaled_positions().copy() % 1.0,
        'species': list(s['species']),
        'Z': s['Z'],
        'N': len(s['species']),
        'e_init_kj': e_init,
        'e_min_kj': e_min,
        'fmax_end': fmax_end,
        'steps': nsteps,
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['relax_shard', 'pairs', 'conv_check'], required=True)
    ap.add_argument('--engine', choices=['mace', 'mmff'], default='mace')
    ap.add_argument('--bench', default='work/PC-010855/benchmark_pairs.json')
    ap.add_argument('--cache_dir', default='work/PC-010855/relaxed_mace')
    ap.add_argument('--out', default='work/PC-010855/benchmark_with_energy.json')
    ap.add_argument('--shard', type=int, default=0)
    ap.add_argument('--nshards', type=int, default=1)
    ap.add_argument('--fmax', type=float, default=0.05)
    ap.add_argument('--steps', type=int, default=80)
    ap.add_argument('--dtype', default='float32')
    ap.add_argument('--include_tiers', default='')
    ap.add_argument('--skip_midpoint', action='store_true')
    args = ap.parse_args()

    data = json.load(open(args.bench))
    pairs = data['pairs']
    if args.include_tiers:
        keep = set(args.include_tiers.split(','))
        pairs = [p for p in pairs if p['tier'] in keep]

    os.makedirs(args.cache_dir, exist_ok=True)
    if args.mode == 'relax_shard':
        uniq_paths = sorted({p['path_a'] for p in pairs} | {p['path_b'] for p in pairs})
        my_paths = [p for idx, p in enumerate(uniq_paths) if idx % args.nshards == args.shard]
        print(f'[shard {args.shard}/{args.nshards}] {len(my_paths)}/{len(uniq_paths)} unique structures ({args.engine})')
        calc = make_mace_calc('small', args.dtype) if args.engine == 'mace' else None
        t0 = time.time()
        done = 0
        for idx, p in enumerate(my_paths):
            h = struct_hash(p)
            cfile = os.path.join(args.cache_dir, f'{h}.npz')
            if os.path.exists(cfile):
                done += 1; continue
            s = parse_structure(p)
            if args.engine == 'mace':
                res = relax_one_mace(calc, s, fmax=args.fmax, steps=args.steps)
            else:
                from crystal_ff import prepare_crystal_ff, minimize_crystal
                ff = prepare_crystal_ff(s)
                mr = minimize_crystal(ff, maxiter=250)
                e0, _, _, _ = __import__('crystal_ff').eval_crystal_ff(ff, ff['cell0'], ff['fracs0'], return_grad=True)
                res = {
                    'cell': mr['H'], 'fracs': mr['fracs'] % 1.0, 'species': list(ff['species']),
                    'Z': s['Z'], 'N': ff['N'], 'e_init_kj': float(e0 * KCAL_TO_KJ),
                    'e_min_kj': float(mr['e_cell_kcal'] * KCAL_TO_KJ), 'fmax_end': float(mr['grad_norm']),
                    'steps': int(mr['nit']),
                }
            np.savez(cfile, path=p, cell=res['cell'], fracs=res['fracs'],
                     species=np.array(res['species']), Z=res['Z'], N=res['N'],
                     e_init_kj=res['e_init_kj'], e_min_kj=res['e_min_kj'],
                     fmax_end=res['fmax_end'], steps=res['steps'])
            done += 1
            if done % 10 == 0 or done == len(my_paths):
                print(f'  [shard {args.shard}] {done}/{len(my_paths)} ({time.time()-t0:.1f}s) last={os.path.basename(p)} N={res["N"]} fmax={res["fmax_end"]:.3f} st={res["steps"]}', flush=True)

    elif args.mode == 'pairs':
        calc = make_mace_calc('small', args.dtype) if args.engine == 'mace' else None
        def load_rel(p):
            cfile = os.path.join(args.cache_dir, f'{struct_hash(p)}.npz')
            if not os.path.exists(cfile):
                return None
            z = np.load(cfile, allow_pickle=False)
            s = _rebuild_struct_from_atoms(z['cell'], [str(x) for x in z['species']], z['fracs'], p + ':rel')
            return {
                'struct': s,
                'e_init_kj': float(z['e_init_kj']),
                'e_min_kj': float(z['e_min_kj']),
                'Z': int(z['Z']),
                'N': int(z['N']),
                'fmax_end': float(z['fmax_end']),
            }
        # Compute pairwise post-min geometry + energy + barrier!
        t0 = time.time()
        raw_cache = {}
        def get_raw(p):
            if p not in raw_cache: raw_cache[p] = parse_structure(p)
            return raw_cache[p]
        rel_cache = {}
        def get_rel(p):
            if p not in rel_cache: rel_cache[p] = load_rel(p)
            return rel_cache[p]

        out_pairs = []
        n_miss = 0
        n_stoich = 0
        from collections import Counter
        for idx, pr in enumerate(pairs):
            ra, rb = get_rel(pr['path_a']), get_rel(pr['path_b'])
            if ra is None or rb is None:
                n_miss += 1; continue
            sA, sB = ra['struct'], rb['struct']
            # Enforce exact same chemical composition (per-atom element fractions)!
            N_a, N_b = ra['N'], rb['N']
            fa = {k: round(v / N_a, 6) for k, v in Counter(sA['species']).items()}
            fb = {k: round(v / N_b, 6) for k, v in Counter(sB['species']).items()}
            if fa != fb:
                n_stoich += 1; continue
            # Common formula unit size: normalize per molecule (for multi-component crystals, consistent via avg N/Z)
            avg_nat_mol = 0.5 * (N_a / max(ra['Z'], 1) + N_b / max(rb['Z'], 1))
            e_a_atom = ra['e_min_kj'] / N_a
            e_b_atom = rb['e_min_kj'] / N_b
            dE_atom = abs(e_a_atom - e_b_atom)
            dE_lat = dE_atom * avg_nat_mol
            dE_unrel = abs(ra['e_init_kj'] / N_a - rb['e_init_kj'] / N_b) * avg_nat_mol
            # Recompute raw geom for multi-component crystals (xix, xxi, xv) using fixed heaviest-molecule COMPACK!
            raw_g = pr['geom']
            if pr.get('compound') in ('bt_xix', 'bt_xxi', 'bt_xv'):
                raw_g = compute_all_geom(get_raw(pr['path_a']), get_raw(pr['path_b']))
            # Post-minimization geometric collapse!
            pg = compute_all_geom(sA, sB)
            # Also check relaxation drift of each input structure (raw -> relaxed)!
            # (Just use volume drift fast; full drift computed separately if needed)
            # Pathway barrier + deformation energy (for MACE engine)
            barrier_raw = None
            barrier_mid_rel_diff = None
            mid_collapses_same = None
            dE_def_kj = None
            path_com_rmsd = None
            path_atom_rmsd = None
            if args.engine == 'mace':
                # Align relaxed pair for interpolation path!
                pdata = align_pair_for_path(sA, sB)
                if pdata is not None:
                    path_com_rmsd = pdata['com_rmsd']
                    path_atom_rmsd = pdata['atom_rmsd']
                    # Single-point energies along quaternion-SLERP path s in [0.0, 0.25, 0.5, 0.75, 1.0]
                    Z_p = pdata['Z']
                    nat_p = len(pdata['mol_data'][0]['species'])
                    es = []
                    for sc in (0.0, 0.25, 0.5, 0.75, 1.0):
                        at_s = interp_path_frame(pdata, sc)
                        at_s.calc = calc
                        es.append(float(at_s.get_potential_energy()) * EV_TO_KJ / Z_p)
                    e_end_max = max(es[0], es[-1])
                    barrier_raw = float(max(es) - e_end_max)
                    # Elastic deformation cost A->B_cell (if same Z)
                    if sA['Z'] == sB['Z']:
                        at_d = deform_struct_cell(sA, pdata['HB'])
                        at_d.calc = calc
                        e_d = float(at_d.get_potential_energy()) * EV_TO_KJ / sA['Z']
                        dE_def_kj = float(max(0.0, e_d - ra['e_min_kj'] / sA['Z']))
                    # Shared-averaged-cell relaxation (PMC13439669 test!) for close / borderline pairs
                    is_borderline = (
                        pg['n_match'] >= 14 or pg['vc_pwdf_super'] < 0.15 or
                        pr['geom']['pxs_raw'] > 0.85 or pr['geom']['n_match'] >= 14 or
                        dE_lat < 1.5
                    )
                    if (not args.skip_midpoint) and is_borderline and path_atom_rmsd < 3.0 and (pdata['Z'] * nat_p <= 130):
                        from ase.filters import FrechetCellFilter
                        from ase.optimize import LBFGS
                        at_m = interp_path_frame(pdata, 0.5)
                        at_m.calc = calc
                        try:
                            LBFGS(FrechetCellFilter(at_m), logfile=None).run(fmax=0.05, steps=50)
                            em_kj = float(at_m.get_potential_energy()) * EV_TO_KJ / Z_p
                            barrier_mid_rel_diff = float(em_kj - min(es[0], es[-1]))
                            sM = _rebuild_struct_from_atoms(at_m.get_cell().array, at_m.get_chemical_symbols(), at_m.get_scaled_positions(), 'mid')
                            cMA = compack_overlay(sM, sA, n_cluster=20)
                            cMB = compack_overlay(sM, sB, n_cluster=20)
                            mid_collapses_same = bool(cMA['n_match'] == 20 and cMA['rmsd_20'] < 0.35 and cMB['n_match'] == 20 and cMB['rmsd_20'] < 0.35)
                        except Exception:
                            pass
            pr_out = dict(pr)
            pr_out['geom'] = raw_g
            pr_out['energy'] = {
                'engine': args.engine,
                'e_a_atom_kj': float(e_a_atom),
                'e_b_atom_kj': float(e_b_atom),
                'dE_atom_kj': float(dE_atom),
                'dE_lat_kj': float(dE_lat),
                'dE_unrel_kj': float(dE_unrel),
                'dE_barrier_raw_kj': barrier_raw,
                'dE_mid_rel_diff_kj': barrier_mid_rel_diff,
                'mid_collapses_same': mid_collapses_same,
                'dE_def_kj': dE_def_kj,
                'path_com_rmsd': path_com_rmsd,
                'path_atom_rmsd': path_atom_rmsd,
                'fmax_a': ra['fmax_end'],
                'fmax_b': rb['fmax_end'],
            }
            pr_out['post_geom'] = pg
            out_pairs.append(pr_out)
            if (idx + 1) % 50 == 0 or (idx + 1) == len(pairs):
                print(f'  pairs {idx+1}/{len(pairs)} ({time.time()-t0:.1f}s) miss={n_miss}', flush=True)
        json.dump({'pairs': out_pairs, 'engine': args.engine, 'n_miss': n_miss, 'n_stoich_excl': n_stoich}, open(args.out, 'w'), indent=1)
        print(f'Saved {args.out}: {len(out_pairs)} pairs ({n_miss} missing cache, {n_stoich} stoich-mismatch excl), {time.time()-t0:.1f}s')

if __name__ == '__main__':
    main()
