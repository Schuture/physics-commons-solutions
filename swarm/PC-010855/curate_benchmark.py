#!/usr/bin/env python3
"""
Curate the PC-010855 multi-source molecular crystal benchmark with independent
ground-truth labels and compute all raw geometric similarity metrics.

Tiers:
  A. cod_vt_same     : Experimental variable-T / redetermination series from COD (same form)
  B. cod_poly_diff   : Distinct named experimental polymorphs from COD (different form)
  C. pv18_poly       : Weatherby/Otero-de-la-Roza PV18 pairs (17 distinct + 2 audited dupes)
  D. x23_expt_vs_dft : X23 experimental finite-T vs 0 K B86bPBE-XDM DFT-relaxed (same form)
  E. csp_vs_expt     : CCDC CSP Blind Test 1-5 initial submitted structures vs expt
                       (labels determined independently from QE B86bPBE-XDM DFT-relaxed identity)
  F. csp_cand_close  : Close candidate-vs-candidate CSP pairs (|dE_DFT| < 0.25 kJ/mol)
                       including both duplicate submissions and distinct near-degenerate packings
  G. csp_init_vs_dft : Initial submitted CSP structure vs its own B86bPBE-XDM relaxation (same)

Also adds a controlled synthetic check flag later (never mixed into real test error rates).
"""
import os, sys, glob, json, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom_metrics import parse_structure, compute_all_geom, compack_overlay, vc_pwdf

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
COD_DIR = os.path.join(ROOT, 'work/PC-010855/cod')
REF_DIR = os.path.join(ROOT, 'work/PC-010855/refdata')

def cod_path(cid):
    return os.path.join(COD_DIR, f'{cid}.cif')

def load_din_energies(path):
    txt = open(path).read()
    lines = [l.strip() for l in txt.splitlines() if l.strip() and not l.strip().startswith('#')]
    vals = {}
    i = 0
    while i + 5 < len(lines):
        n1, n2, v = lines[i+1], lines[i+3], float(lines[i+5].split()[0])
        vals[n2] = 0.0
        vals[n1] = v * 4.184 # kJ/mol/mol
        i += 6
    return vals

def build_manifest():
    pairs = []
    # ---- Tier A: COD Variable-T & redeterminations (same form) ----
    cod_same_groups = [
        ('aspirin', 'I', [7050900, 7050903, 7050897, 7050898, 7050899, 7050901, 7050902], 'neutron VT 20-300 K'),
        ('aspirin', 'II', [1515582, 1515581], 'X-ray 120-123 K'),
        ('urea', 'I', [1008787, 1008786, 1566520, 1008785], 'neutron VT 60-293 K + HAR 123 K'),
        ('glycine', 'alpha', [2105696, 4504969, 2105697, 2105698, 2105699, 2105700], 'X-ray VT 288-323 K'),
        ('paracetamol', 'I', [2007205, 2102013, 2300455], 'SCXRD 150/293 K + PXRD 298 K'),
        ('paba', 'delta', [7232198, 7232196, 7232199, 7232195, 7232197], 'SCXRD VT 100-296 K'),
        ('dl_methionine', 'beta', [2205625, 2240074], 'SCXRD 105 K redet'),
        ('benzene', 'I', [2100348, 2100350], 'SCXRD 296 K redet'),
    ]
    for mol, form, cids, note in cod_same_groups:
        cids = [c for c in cids if os.path.exists(cod_path(c))]
        for a, b in itertools.combinations(cids, 2):
            pairs.append({
                'id': f'A_{mol}_{form}_{a}_{b}',
                'tier': 'cod_vt_same',
                'compound': f'cod_{mol}',
                'label': 1, # 1 = same form
                'path_a': cod_path(a),
                'path_b': cod_path(b),
                'source': f'COD {a} vs {b} ({note})',
            })

    # ---- Tier B: COD distinct named polymorphs (different) ----
    cod_diff_groups = [
        ('aspirin', [7050900, 7050903, 7050897, 7050898, 7050899, 7050901, 7050902], [1515582, 1515581], 'Form I vs Form II (near-identical layer polytype)'),
        ('glycine', [2105696, 4504969, 2105697, 2105698, 2105699, 2105700], [2201044], 'alpha vs beta (2D layer similarity)'),
        ('glycine', [2105696, 4504969, 2105697, 2105698, 2105699, 2105700], [1556579], 'alpha vs gamma (3D ED)'),
        ('glycine', [2201044], [1556579], 'beta vs gamma'),
        ('paracetamol', [2007205, 2102013, 2300455], [1548348], 'Form I vs Form II (ED)'),
        ('paracetamol', [2007205, 2102013, 2300455], [2021811], 'Form I vs Form III-m (PXRD)'),
        ('paracetamol', [1548348], [2021811], 'Form II vs Form III-m'),
        ('paba', [7232198, 7232196, 7232199, 7232195, 7232197], [2205712], 'delta vs beta'),
        ('benzene', [2100348, 2100350], [4501704], 'Form I (Pbca) vs Form II (P21/c)'),
    ]
    for mol, ga, gb, note in cod_diff_groups:
        for a in ga:
            for b in gb:
                if os.path.exists(cod_path(a)) and os.path.exists(cod_path(b)):
                    pairs.append({
                        'id': f'B_{mol}_{a}_{b}',
                        'tier': 'cod_poly_diff',
                        'compound': f'cod_{mol}',
                        'label': 0, # 0 = distinct polymorph
                        'path_a': cod_path(a),
                        'path_b': cod_path(b),
                        'source': f'COD {a} vs {b} ({note})',
                    })

    # ---- Tier C: PV18 pairs (17 distinct + 2 audited redundant settings!) ----
    pv18_din = os.path.join(REF_DIR, '10_din/pv18.din')
    lines = [l.strip() for l in open(pv18_din).read().splitlines() if l.strip() and not l.strip().startswith('#')]
    i = 0
    while i + 5 < len(lines):
        n1, n2, val = lines[i+1], lines[i+3], lines[i+5].split()
        dE_dft = float(val[0]) * 4.184
        lbl = val[1]
        is_dupe = lbl in ('PYRAZI', 'BNZQUI') # verified: exact swapped axes, dE<0.002 kJ/mol, rmsd<=0.023 A, VC=0.000
        pairs.append({
            'id': f'C_pv18_{lbl}',
            'tier': 'pv18_dupe_audit' if is_dupe else 'pv18_poly_diff',
            'compound': f'pv18_{lbl.lower()}',
            'label': 1 if is_dupe else 0,
            'path_a': os.path.join(REF_DIR, f'25_pv18/{n1}/{n1}.scf.in'),
            'path_b': os.path.join(REF_DIR, f'25_pv18/{n2}/{n2}.scf.in'),
            'dE_dft_kj': dE_dft,
            'source': f'PV18 {n1} vs {n2}' + (' [audited redundant setting: swapped axes]' if is_dupe else ''),
        })
        i += 6

    # ---- Tier D: X23 expt vs B86bPBE-XDM DFT (same form) ----
    for cif in sorted(glob.glob(os.path.join(REF_DIR, '25_x23/expt/*.cif'))):
        name = os.path.basename(cif).replace('.cif', '')
        scf = os.path.join(REF_DIR, f'25_x23/b86bpbe-xdm/{name}.scf.in')
        if os.path.exists(scf):
            pairs.append({
                'id': f'D_x23_{name}',
                'tier': 'x23_expt_vs_dft',
                'compound': f'x23_{name}',
                'label': 1,
                'path_a': cif,
                'path_b': scf,
                'source': f'X23 {name} expt vs B86bPBE-XDM',
            })

    # ---- Tiers E, F, G: CCDC CSP Blind Test 1-5 (25_polymorph, 13 non-B molecules!) ----
    bt_mols = ['i', 'ii', 'vii', 'viii', 'ix', 'xi', 'xii', 'xiii', 'xv', 'xvi', 'xvii', 'xix', 'xxi']
    struct_cache = {}
    def get_s(p):
        if p not in struct_cache:
            struct_cache[p] = parse_structure(p)
        return struct_cache[p]

    gray_zone = []
    for mol in bt_mols:
        din_vals = load_din_energies(os.path.join(REF_DIR, f'10_din/polymorph_{mol}.din'))
        cifs = sorted(glob.glob(os.path.join(REF_DIR, f'25_polymorph/expt/{mol}/*.cif')))
        names = [os.path.basename(c).replace('.cif', '') for c in cifs]
        expt_names = [n for n in names if 'expt' in n]
        ref_expt = expt_names[0]
        # Tier E: every non-ref_expt structure (initial!) vs ref_expt (initial!)
        # Label independently from QE B86bPBE-XDM DFT-relaxed geometry + DFT dE!
        p_expt_dft = os.path.join(REF_DIR, f'25_polymorph/b86bpbe-xdm/{mol}/{ref_expt}.scf.in')
        s_expt_dft = get_s(p_expt_dft)
        for nm in names:
            if nm == ref_expt:
                continue
            p_cand_dft = os.path.join(REF_DIR, f'25_polymorph/b86bpbe-xdm/{mol}/{nm}.scf.in')
            p_cand_init = os.path.join(REF_DIR, f'25_polymorph/expt/{mol}/{nm}.cif')
            p_expt_init = os.path.join(REF_DIR, f'25_polymorph/expt/{mol}/{ref_expt}.cif')
            s_cand_dft = get_s(p_cand_dft)
            dE_dft = abs(din_vals.get(nm, 999.0) - din_vals.get(ref_expt, 0.0))
            # Check DFT-relaxed identity
            cp_d = compack_overlay(s_cand_dft, s_expt_dft, n_cluster=20)
            vp_d = vc_pwdf(s_cand_dft, s_expt_dft, allow_supercell=True)
            is_same_dft = (cp_d['n_match'] == 20 and cp_d['rmsd_20'] < 0.35 and vp_d['vc_pwdf'] < 0.04 and dE_dft < 0.25)
            is_diff_dft = (cp_d['n_match'] < 20 or cp_d['rmsd_20'] > 0.55 or vp_d['vc_pwdf'] > 0.07 or dE_dft > 0.40)
            if is_same_dft:
                lbl = 1
            elif is_diff_dft:
                lbl = 0
            else:
                gray_zone.append((mol, nm, ref_expt, dE_dft, cp_d['n_match'], cp_d['rmsd_20'], vp_d['vc_pwdf']))
                continue
            pairs.append({
                'id': f'E_bt_{mol}_{nm}_vs_{ref_expt}',
                'tier': 'csp_vs_expt',
                'compound': f'bt_{mol}',
                'label': lbl,
                'path_a': p_expt_init,
                'path_b': p_cand_init,
                'dE_dft_kj': float(dE_dft),
                'dft_check': {'nm': cp_d['n_match'], 'rmsd': cp_d['rmsd_20'], 'vc': vp_d['vc_pwdf']},
                'source': f'CSP-BT {mol}: {ref_expt} vs {nm} (label from QE B86bPBE-XDM relaxed)',
            })
        # Tier F: close candidate-vs-candidate pairs (|dE_DFT| < 0.20 kJ/mol, non-expt)
        cands = [n for n in names if n != ref_expt]
        f_count = 0
        for a, b in itertools.combinations(cands, 2):
            dE_dft = abs(din_vals.get(a, 999.0) - din_vals.get(b, 0.0))
            if dE_dft > 0.20:
                continue
            s_a_dft = get_s(os.path.join(REF_DIR, f'25_polymorph/b86bpbe-xdm/{mol}/{a}.scf.in'))
            s_b_dft = get_s(os.path.join(REF_DIR, f'25_polymorph/b86bpbe-xdm/{mol}/{b}.scf.in'))
            cp_d = compack_overlay(s_a_dft, s_b_dft, n_cluster=20)
            vp_d = vc_pwdf(s_a_dft, s_b_dft, allow_supercell=True)
            if cp_d['n_match'] == 20 and cp_d['rmsd_20'] < 0.35 and vp_d['vc_pwdf'] < 0.04 and dE_dft < 0.15:
                lbl = 1
            elif cp_d['n_match'] < 20 or cp_d['rmsd_20'] > 0.55 or vp_d['vc_pwdf'] > 0.07:
                lbl = 0
            else:
                gray_zone.append((mol, a, b, dE_dft, cp_d['n_match'], cp_d['rmsd_20'], vp_d['vc_pwdf']))
                continue
            pairs.append({
                'id': f'F_bt_{mol}_{a}_vs_{b}',
                'tier': 'csp_cand_close',
                'compound': f'bt_{mol}',
                'label': lbl,
                'path_a': os.path.join(REF_DIR, f'25_polymorph/expt/{mol}/{a}.cif'),
                'path_b': os.path.join(REF_DIR, f'25_polymorph/expt/{mol}/{b}.cif'),
                'dE_dft_kj': float(dE_dft),
                'dft_check': {'nm': cp_d['n_match'], 'rmsd': cp_d['rmsd_20'], 'vc': vp_d['vc_pwdf']},
                'source': f'CSP-BT {mol} close pair: {a} vs {b} (|dE_DFT|={dE_dft:.4f} kJ/mol)',
            })
            f_count += 1
        # Tier G: expt_init vs expt_dft + first 3 non-expt candidates init vs dft (same form check!)
        pick_g = expt_names + [n for n in names if n not in expt_names][:3]
        for nm in pick_g:
            p_i = os.path.join(REF_DIR, f'25_polymorph/expt/{mol}/{nm}.cif')
            p_d = os.path.join(REF_DIR, f'25_polymorph/b86bpbe-xdm/{mol}/{nm}.scf.in')
            pairs.append({
                'id': f'G_bt_{mol}_{nm}_init_vs_dft',
                'tier': 'csp_init_vs_dft',
                'compound': f'bt_{mol}',
                'label': 1,
                'path_a': p_i,
                'path_b': p_d,
                'source': f'CSP-BT {mol}: {nm} initial vs B86bPBE-XDM relaxed',
            })
        print(f'  mol={mol:4s}: expt={ref_expt}, cands={len(cands)}, F_close={f_count}')
    if gray_zone:
        print('GRAY ZONE PAIRS (excluded pending manual review):')
        for g in gray_zone:
            print(' ', g)
    return pairs, gray_zone

if __name__ == '__main__':
    t0 = time.time()
    print('Building benchmark manifest...')
    pairs, gz = build_manifest()
    print(f'Total pairs: {len(pairs)} (gray zone: {len(gz)}), manifest built in {time.time()-t0:.1f}s')

    # Compute raw geometric metrics for ALL pairs!
    print('Computing geometric metrics...')
    scache = {}
    def gs(p):
        if p not in scache:
            scache[p] = parse_structure(p)
        return scache[p]
    t1 = time.time()
    for idx, pr in enumerate(pairs):
        A, B = gs(pr['path_a']), gs(pr['path_b'])
        g = compute_all_geom(A, B)
        pr['geom'] = g
        pr['Z_a'], pr['Z_b'] = A['Z'], B['Z']
        pr['T_a'], pr['T_b'] = A['temperature'], B['temperature']
        if (idx + 1) % 100 == 0:
            print(f'  {idx+1}/{len(pairs)} ({time.time()-t1:.1f}s)')

    out_path = os.path.join(os.path.dirname(__file__), 'benchmark_pairs.json')
    json.dump({'pairs': pairs, 'gray_zone': gz}, open(out_path, 'w'), indent=1)
    print(f'Saved {out_path} ({time.time()-t0:.1f}s total)')

    # Print summary table by tier and raw geometric baselines!
    from collections import Counter
    tc = Counter((p['tier'], p['label']) for p in pairs)
    print('\n=== Tier counts (same=1, diff=0) ===')
    for k in sorted(tc): print(f'  {k[0]:18s} label={k[1]}: {tc[k]}')

    def eval_rule(name, pred_fn, subset):
        tp = sum(1 for p in subset if pred_fn(p) and p['label'] == 1)
        fn = sum(1 for p in subset if (not pred_fn(p)) and p['label'] == 1)
        fp = sum(1 for p in subset if pred_fn(p) and p['label'] == 0)
        tn = sum(1 for p in subset if (not pred_fn(p)) and p['label'] == 0)
        ns, nd = tp + fn, fp + tn
        fsr = fn / ns if ns else float('nan')
        fmr = fp / nd if nd else float('nan')
        print(f'  {name:34s} | n={len(subset):3d} (S={ns:3d},D={nd:3d}) | FSR={fsr*100:5.2f}% ({fn}/{ns}) | FMR={fmr*100:5.2f}% ({fp}/{nd})')

    def p_pxs(p): return p['geom']['pxs_raw'] >= 0.965
    def p_cp03(p): return p['geom']['n_match'] == 20 and p['geom']['rmsd_20'] < 0.30
    def p_cp05(p): return p['geom']['n_match'] == 20 and p['geom']['rmsd_20'] < 0.50
    def p_vc(p): return p['geom']['vc_pwdf'] < 0.03
    def p_vcs(p): return p['geom']['vc_pwdf_super'] < 0.03
    def p_comb(p): return p_cp05(p) and p_vc(p)

    print('\n=== Raw Geometric Baselines (ALL pairs) ===')
    for nm, fn in [('PXS >= 0.965', p_pxs), ('COMPACK20 < 0.30 A', p_cp03), ('COMPACK20 < 0.50 A', p_cp05),
                   ('VC-PWDF < 0.03', p_vc), ('VC-PWDF-super < 0.03', p_vcs), ('COMPACK0.5 + VC<0.03', p_comb)]:
        eval_rule(nm, fn, pairs)

    disagree = [p for p in pairs if p_pxs(p) != p_cp05(p)]
    disagree_vc = [p for p in pairs if p_vc(p) != p_cp05(p)]
    print(f'\n=== Disagreeing Subsets ===')
    print(f'  PXS vs COMPACK-20(0.5A) disagree: {len(disagree)} pairs ({len(disagree)/len(pairs)*100:.1f}%)')
    for nm, fn in [('PXS >= 0.965', p_pxs), ('COMPACK20 < 0.50 A', p_cp05), ('VC-PWDF < 0.03', p_vc)]:
        eval_rule(nm, fn, disagree)
    print(f'  VC-PWDF vs COMPACK-20(0.5A) disagree: {len(disagree_vc)} pairs')
    for nm, fn in [('COMPACK20 < 0.50 A', p_cp05), ('VC-PWDF < 0.03', p_vc)]:
        eval_rule(nm, fn, disagree_vc)
    # Near-identical distinct polymorphs
    near_diff = [p for p in pairs if p['label'] == 0 and (p['geom']['pxs_raw'] > 0.90 or p['geom']['vc_pwdf_super'] < 0.08 or (p['geom']['n_match'] >= 14 and p['geom']['rmsd_20'] < 0.8))]
    print(f'\n=== Near-identical Distinct Polymorphs: {len(near_diff)} pairs ===')
    for p in near_diff[:20]:
        g = p['geom']
        print(f"  {p['id']:38s} PXS={g['pxs_raw']:.3f} VC={g['vc_pwdf']:.3f} VCs={g['vc_pwdf_super']:.3f} nm={g['n_match']:2d} rmsd={g['rmsd_20']:.3f}")
