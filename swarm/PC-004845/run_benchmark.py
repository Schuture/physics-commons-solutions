#!/usr/bin/env python3
"""
Orchestrate virtual-spacecraft ROC evaluation across all PC-004845 PIC runs,
producing compact JSON/CSV tables for submission/PC-004845/.
"""
import argparse, csv, glob, json, os
import numpy as np
from analyze_pic import (
    unit_test_agyrotropy, read_snapshot, prepare_fields,
    find_xpoint_and_edr, sample_crossings, roc_summary,
)

METRICS = [
    'sqQ', 'Dng', 'Aphi',
    'De_pos', 'De_abs', 'De_par', 'Ep_mag', 'uediff',
    'ueL_rev', 'ueL_peak',
    'mft_bidir', 'mft_ion_bidir', 'mft_bidir_clip', 'mft_sign_bidir', 'mft_ion_sign_bidir', 'exb3d_bidir',
    'mft_div_exact', 'mft_div_ion_exact', 'mft_div_sc', 'mft_div_ion_sc', 'mft_quad_sc', 'mft_div_1sc',
    'mft_and_De', 'mft_div_and_De', 'mft_sign_and_De',
]


def load_peak_snapshot(rundir, is_recon=True):
    """Select snapshot near peak reconnection rate (or late evolved state for controls)."""
    ts_path = os.path.join(rundir, 'timeseries.csv')
    snaps = sorted(glob.glob(os.path.join(rundir, 'snap_*.bin')))
    if not snaps:
        raise FileNotFoundError(f"No snapshots in {rundir}")
    # Load timeseries
    t_ci, psi, rel_dE, divE, divB = [], [], [], [], []
    with open(ts_path) as f:
        r = csv.DictReader(f)
        for row in r:
            t_ci.append(float(row['t_ci']))
            psi.append(float(row['psi_rec']))
            rel_dE.append(float(row['rel_dE']))
            divE.append(float(row['divE_err']))
            divB.append(float(row['divB_err']))
    t_ci = np.array(t_ci)
    psi = np.array(psi)
    if is_recon and len(t_ci) > 5:
        # Smooth dpsi/dt to pick snapshot closest to peak reconnection rate (for t_ci >= 5)
        dpsi = np.gradient(psi, t_ci)
        # Mild box smoothing
        if len(dpsi) >= 5:
            dpsi_s = np.convolve(dpsi, np.ones(5)/5.0, mode='same')
        else:
            dpsi_s = dpsi
        mask = t_ci >= min(5.0, 0.3 * t_ci[-1])
        t_peak = float(t_ci[mask][np.argmax(dpsi_s[mask])])
        rate_peak = float(np.max(dpsi_s[mask]))
    else:
        t_peak = float(t_ci[int(0.75 * len(t_ci))]) if len(t_ci) else 0.0
        rate_peak = 0.0

    best_s = snaps[-1]
    best_dt = 1e30
    for s in snaps:
        sn = read_snapshot(s)
        dt = abs(sn['meta']['t_ci'] - t_peak)
        if dt < best_dt:
            best_dt = dt
            best_s = s
    sn = read_snapshot(best_s)
    diag = dict(
        snap_file=os.path.basename(best_s),
        t_ci_snap=float(sn['meta']['t_ci']),
        t_ci_peak_rate=t_peak,
        peak_ER_dpsi_dt=rate_peak,
        psi_max=float(np.max(psi)),
        max_abs_rel_dE=float(np.max(np.abs(rel_dE))),
        final_rel_dE=float(rel_dE[-1]),
        max_divE=float(np.max(divE)),
        max_divB=float(np.max(divB)),
    )
    return sn, diag, snaps


def eval_pair(recon_snap, recon_mode, ctrl_snaps_modes,
              sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
              d_sc_de=4.0, eps_B_frac=0.0, e_thresh_frac=0.2,
              crossing_type="oblique", n_pos=300, n_neg_exh=200, n_neg_ctrl=150,
              seed=100, neg_pool="all"):
    rng = np.random.default_rng(seed)
    f_r = prepare_fields(recon_snap, sigma_de=sigma_de, noise_frac=noise_frac,
                         rng=rng, eps_B_frac=eps_B_frac)
    xX, edr_mask, E_R = find_xpoint_and_edr(f_r, recon_snap['meta'],
                                            e_thresh_frac=e_thresh_frac, mode=recon_mode)
    edr_area_de2 = float(np.sum(edr_mask) * recon_snap['meta']['dx'] * recon_snap['meta']['dz'])

    rows_pos_exh = sample_crossings(
        f_r, recon_snap['meta'], edr_mask, xX, recon_mode,
        n_pos=n_pos, n_neg=n_neg_exh, crossing_type=crossing_type,
        seed=seed, tilt_sigma_deg=tilt_sigma_deg, d_sc_de=d_sc_de, eps_B_frac=eps_B_frac
    )
    pos_rows = [r for r in rows_pos_exh if r['label'] == 1]
    exh_rows = [r for r in rows_pos_exh if r['label'] == 0]

    ctrl_rows_by_mode = {}
    for cname, (csnap, cmode) in ctrl_snaps_modes.items():
        f_c = prepare_fields(csnap, sigma_de=sigma_de, noise_frac=noise_frac,
                             rng=rng, eps_B_frac=eps_B_frac)
        crows = sample_crossings(
            f_c, csnap['meta'], None, None, cmode,
            n_pos=0, n_neg=n_neg_ctrl, crossing_type=crossing_type,
            seed=seed + hash(cname) % 10000, tilt_sigma_deg=tilt_sigma_deg,
            d_sc_de=d_sc_de, eps_B_frac=eps_B_frac
        )
        ctrl_rows_by_mode[cname] = crows

    # Build negative pool
    if neg_pool == "exhaust":
        neg_rows = exh_rows
    elif neg_pool == "controls_only":
        neg_rows = [r for rs in ctrl_rows_by_mode.values() for r in rs]
    elif neg_pool in ctrl_rows_by_mode:
        neg_rows = ctrl_rows_by_mode[neg_pool]
    else:
        neg_rows = exh_rows + [r for rs in ctrl_rows_by_mode.values() for r in rs]

    all_rows = pos_rows + neg_rows
    summary = roc_summary(all_rows, METRICS, n_boot=200, seed=seed)
    meta_info = dict(
        xX=list(xX) if xX else None,
        E_R_Xpoint=E_R,
        edr_area_de2=edr_area_de2,
        n_pos=len(pos_rows),
        n_neg=len(neg_rows),
        n_neg_exhaust=len(exh_rows),
        neg_pool=neg_pool,
    )
    return summary, meta_info, pos_rows, exh_rows, ctrl_rows_by_mode


from sklearn.metrics import roc_auc_score


def paired_auc_diffs(rows, pairs, n_boot=300, seed=777):
    y = np.array([r['label'] for r in rows])
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]
    rng = np.random.default_rng(seed)
    idx_list = [np.concatenate([rng.choice(pos, len(pos), True), rng.choice(neg, len(neg), True)]) for _ in range(n_boot)]
    out = {}
    for a, b in pairs:
        sa = np.array([r[a] for r in rows])
        sb = np.array([r[b] for r in rows])
        diff0 = float(roc_auc_score(y, sa) - roc_auc_score(y, sb))
        ds = [roc_auc_score(y[idx], sa[idx]) - roc_auc_score(y[idx], sb[idx]) for idx in idx_list]
        out[f"{a}_minus_{b}"] = dict(diff=diff0, ci95=[float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--base', default='.tmp/pc004845/runs')
    ap.add_argument('--out', default='submission/PC-004845/benchmark_results.json')
    args = ap.parse_args()

    unit_test_agyrotropy()
    base = args.base

    def maybe_load(name, is_recon=True):
        p = os.path.join(base, name)
        if not os.path.isdir(p):
            return None
        return load_peak_snapshot(p, is_recon=is_recon)

    results = {'diagnostics': {}, 'main_sweep': {}, 'main_sweep_epsB05': {},
               'strict_matched': {}, 'paired_diffs': {}, 'neg_breakdown': {},
               'sensitivities': {}, 'convergence': {}}
    PAIRS = [
        ('mft_div_ion_sc', 'sqQ'), ('mft_quad_sc', 'sqQ'),
        ('mft_div_ion_sc', 'Dng'), ('mft_bidir', 'sqQ'),
        ('mft_ion_bidir', 'sqQ'), ('mft_ion_sign_bidir', 'sqQ'),
        ('mft_div_and_De', 'sqQ'), ('De_pos', 'sqQ'), ('uediff', 'sqQ'),
        ('mft_div_ion_sc', 'ueL_rev'), ('mft_div_ion_sc', 'De_pos'),
        ('mft_quad_sc', 'mft_div_ion_sc'),
    ]

    # Load all controls
    ctrl_map = {}
    for cname in ['ctrl_eq_bg2', 'ctrl_eq_bg4', 'ctrl_wave_bg2', 'ctrl_wave_bg4',
                  'ctrl_shear_bg2', 'ctrl_thin_bg2']:
        ld = maybe_load(cname, is_recon=False)
        if ld is not None:
            ctrl_map[cname] = (ld[0], cname)
            results['diagnostics'][cname] = ld[1]

    # 1. Main force-free & Harris guide-field sweep
    recon_names = ['ff_bg05', 'ff_bg1', 'ff_bg2', 'ff_bg4', 'ha_bg0', 'ha_bg2', 'ha_bg4']
    loaded_recon = {}
    for rname in recon_names:
        ld = maybe_load(rname, is_recon=True)
        if ld is None:
            continue
        sn, diag, snaps = ld
        loaded_recon[rname] = (sn, diag, snaps)
        results['diagnostics'][rname] = diag
        # Pick matching controls for bg=2 vs bg=4
        if 'bg4' in rname:
            use_ctrls = {k: v for k, v in ctrl_map.items() if 'bg4' in k or 'shear' in k or 'thin' in k}
        else:
            use_ctrls = {k: v for k, v in ctrl_map.items() if 'bg2' in k or 'shear' in k or 'thin' in k}

        summ, info, pos_r, exh_r, ctrl_r = eval_pair(
            sn, 'recon', use_ctrls,
            sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
            d_sc_de=4.0, e_thresh_frac=0.2, crossing_type='oblique',
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101
        )
        results['main_sweep'][rname] = {'meta': info, 'roc': summ}
        all_rows_r = pos_r + exh_r + [r for rs in ctrl_r.values() for r in rs]
        results['paired_diffs'][rname] = paired_auc_diffs(all_rows_r, PAIRS, n_boot=250, seed=777)

        # Regularized eps_B = 0.05 B0 comparison on main sweep
        summ_r05, info_r05, pos_05, exh_05, ctrl_05 = eval_pair(
            sn, 'recon', use_ctrls,
            sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
            d_sc_de=4.0, eps_B_frac=0.05, e_thresh_frac=0.2, crossing_type='oblique',
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101
        )
        results['main_sweep_epsB05'][rname] = {'meta': info_r05, 'roc': summ_r05}

        # Strictly matched-Bg pool (no cross-Bg controls!)
        if 'bg4' in rname:
            sm_rows = pos_r + exh_r + ctrl_r.get('ctrl_eq_bg4', []) + ctrl_r.get('ctrl_wave_bg4', [])
            results['strict_matched'][rname] = {
                'pool': 'exhaust+ctrl_eq_bg4+ctrl_wave_bg4',
                'roc': roc_summary(sm_rows, METRICS, n_boot=150, seed=102),
                'paired': paired_auc_diffs(sm_rows, PAIRS, n_boot=200, seed=778),
            }
        elif 'bg2' in rname:
            results['strict_matched'][rname] = {
                'pool': 'exhaust+ctrl_eq_bg2+ctrl_wave_bg2+ctrl_shear_bg2+ctrl_thin_bg2',
                'roc': summ,
                'paired': results['paired_diffs'][rname],
            }
        else:
            sm_rows = pos_r + exh_r
            results['strict_matched'][rname] = {
                'pool': 'exhaust_only',
                'roc': roc_summary(sm_rows, METRICS, n_boot=150, seed=102),
                'paired': paired_auc_diffs(sm_rows, PAIRS, n_boot=200, seed=778),
            }

        print(f"[main] {rname}: t_ci={diag['t_ci_snap']:.2f} E_R={info['E_R_Xpoint']:.3f} "
              f"edr_area={info['edr_area_de2']:.1f}de2 | "
              f"sqQ={summ['sqQ']['auroc']:.3f} Dng={summ['Dng']['auroc']:.3f} "
              f"Aphi={summ['Aphi']['auroc']:.3f} De={summ['De_pos']['auroc']:.3f} "
              f"ueL_rev={summ['ueL_rev']['auroc']:.3f} mft_bi={summ['mft_bidir']['auroc']:.3f} "
              f"mft_divI={summ['mft_div_ion_sc']['auroc']:.3f} mft_Q={summ['mft_quad_sc']['auroc']:.3f} "
              f"| reg05 bi={summ_r05['mft_bidir']['auroc']:.3f} divI={summ_r05['mft_div_ion_sc']['auroc']:.3f}")

        # Negative-type breakdown (FPR at Qi2022 pub thresholds and AUROC vs each negative pool)
        nb = {}
        for pool_name, nr in [('exhaust', exh_r)] + list(ctrl_r.items()):
            if len(nr) < 10:
                continue
            nb[pool_name] = roc_summary(pos_r + nr, METRICS, n_boot=60, seed=202)
        results['neg_breakdown'][rname] = nb

    # 2. Detailed sensitivities on ff_bg2 (and ff_bg4 if present)
    for rname in ['ff_bg2', 'ff_bg4']:
        if rname not in loaded_recon:
            continue
        sn, diag, snaps = loaded_recon[rname]
        use_ctrls = {k: v for k, v in ctrl_map.items()
                     if (('bg4' in k) if 'bg4' in rname else ('bg2' in k)) or 'shear' in k or 'thin' in k}
        sdict = {}
        # LMN tilt sensitivity (critical for knotted/MVA errors!)
        for tilt in [0.0, 2.0, 5.0, 10.0, 20.0]:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, tilt_sigma_deg=tilt, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=303)
            sdict[f'tilt_{int(tilt)}deg'] = {'meta': info, 'roc': summ}
        # Synthetic measurement noise
        for nf in [0.0, 0.5, 1.0, 2.0]:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, noise_frac=nf, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=404)
            sdict[f'noise_{nf}'] = {'meta': info, 'roc': summ}
        # Spacecraft separation d_sc/d_e for 4-sc MFT div
        for dsc in [1.0, 2.0, 4.0, 8.0, 16.0]:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, d_sc_de=dsc, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=505)
            sdict[f'dsc_{int(dsc)}de'] = {'meta': info, 'roc': summ}
        # MFT regularization eps_B / B0
        for eb in [0.0, 0.02, 0.05, 0.1]:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, eps_B_frac=eb, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=606)
            sdict[f'epsB_{eb}'] = {'meta': info, 'roc': summ}
        # Ground-truth EDR threshold sensitivity
        for et in [0.15, 0.2, 0.3, 0.5]:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, e_thresh_frac=et, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=707)
            sdict[f'ethr_{et}'] = {'meta': info, 'roc': summ}
        # Crossing angle bias
        for ct in ['oblique', 'normal', 'horizontal']:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, crossing_type=ct, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=808)
            sdict[f'xtype_{ct}'] = {'meta': info, 'roc': summ}
        # Spatial smoothing width
        for sg in [0.0, 0.25, 0.5, 1.0]:
            summ, info, *_ = eval_pair(sn, 'recon', use_ctrls, sigma_de=sg, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=909)
            sdict[f'sigma_{sg}de'] = {'meta': info, 'roc': summ}
        # Snapshot time sensitivity (earlier & later than peak)
        if len(snaps) >= 3:
            for idx_label, s_path in [('early', snaps[max(0, len(snaps)//2 - 1)]), ('late', snaps[-1])]:
                sn_t = read_snapshot(s_path)
                summ, info, *_ = eval_pair(sn_t, 'recon', use_ctrls, n_pos=200, n_neg_exh=120, n_neg_ctrl=80, seed=1010)
                sdict[f'time_{idx_label}_{sn_t["meta"]["t_ci"]:.1f}'] = {'meta': info, 'roc': summ}
        results['sensitivities'][rname] = sdict

    # 3. Numerical convergence checks (ppc, dx, wpe/wce, mi/me)
    use_ctrls_bg2 = {k: v for k, v in ctrl_map.items() if 'bg2' in k or 'shear' in k or 'thin' in k}
    for cname in ['conv_ppc160_bg2', 'conv_dx025_bg2', 'conv_wpe25_bg2', 'conv_mi100_bg2', 'conv_smooth2_bg2']:
        ld = maybe_load(cname, is_recon=True)
        if ld is None:
            continue
        sn, diag, snaps = ld
        results['diagnostics'][cname] = diag
        summ, info, *_ = eval_pair(sn, 'recon', use_ctrls_bg2, n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=1111)
        summ_r, info_r, *_ = eval_pair(sn, 'recon', use_ctrls_bg2, eps_B_frac=0.05, n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=1111)
        results['convergence'][cname] = {'meta': info, 'roc': summ, 'roc_epsB05': summ_r}
        print(f"[conv] {cname}: t_ci={diag['t_ci_snap']:.2f} E_R={info['E_R_Xpoint']:.3f} "
              f"dE={diag['max_abs_rel_dE']:.3e} divE={diag['max_divE']:.2e} | "
              f"sqQ={summ['sqQ']['auroc']:.3f} De={summ['De_pos']['auroc']:.3f} "
              f"ueL_rev={summ['ueL_rev']['auroc']:.3f} mft_bi={summ['mft_bidir']['auroc']:.3f} "
              f"mft_divI={summ['mft_div_ion_sc']['auroc']:.3f} mft_Q={summ['mft_quad_sc']['auroc']:.3f} "
              f"joint={summ['mft_div_and_De']['auroc']:.3f} | reg05 bi={summ_r['mft_bidir']['auroc']:.3f} divI={summ_r['mft_div_ion_sc']['auroc']:.3f}")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == '__main__':
    main()
