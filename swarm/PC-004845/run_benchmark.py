#!/usr/bin/env python3
"""
Orchestrate virtual-spacecraft ROC evaluation across all PC-004845 PIC runs,
producing compact JSON tables for submission/benchmark_results.json.

Key methodological guarantees (revised after review):
  1. Ground-truth EDR masks are computed ONCE per snapshot from UNPERTURBED
     fields (primary: purely magnetic-topological X-point box centered on the
     saddle of unperturbed flux psi, using zero E', zero J, zero P_e, zero MFT;
     cross-checked against non-E' electron current sheet 'j_e_sheet' and frozen
     unperturbed 'fixed_EpM') and held strictly invariant across all smoothing,
     noise, tilt, d_sc, eps_B, and crossing-angle sensitivity evaluations.
  2. Every guide field (Bg/B0 = 0.5, 1, 2, 4 for force-free; 0, 2, 4 for Harris)
     is benchmarked exclusively against non-reconnecting controls (eq, wave,
     shear, thin) simulated at the EXACT SAME guide field Bg/B0.
  3. Deterministic seeding (MD5-based per-control offsets) guarantees bit-exact
     reproducibility independent of PYTHONHASHSEED.
"""
import argparse, csv, glob, hashlib, json, os
import numpy as np
from sklearn.metrics import roc_auc_score
from analyze_pic import (
    unit_test_agyrotropy, read_snapshot, smooth_field, prepare_fields,
    find_xpoint_from_flux, build_edr_mask, sample_crossings, roc_summary, fast_auc_boot_matrix,
)

METRICS = [
    'sqQ', 'Dng', 'Aphi',
    'De_pos', 'De_abs', 'De_par', 'Ep_mag', 'uediff',
    'ueL_rev', 'ueL_peak',
    'mft_bidir', 'mft_ion_bidir', 'mft_bidir_clip', 'mft_sign_bidir', 'mft_ion_sign_bidir', 'exb3d_bidir',
    'mft_div_exact', 'mft_div_ion_exact', 'mft_div_sc', 'mft_div_ion_sc', 'mft_quad_sc', 'mft_div_1sc',
    'mft_and_De', 'mft_div_and_De', 'mft_sign_and_De',
]

PAIRS = [
    ('mft_div_ion_sc', 'sqQ'), ('mft_quad_sc', 'sqQ'),
    ('mft_div_ion_sc', 'Dng'), ('mft_bidir', 'sqQ'),
    ('mft_ion_bidir', 'sqQ'), ('mft_ion_sign_bidir', 'sqQ'),
    ('mft_div_and_De', 'sqQ'), ('De_pos', 'sqQ'), ('uediff', 'sqQ'),
    ('mft_div_ion_sc', 'ueL_rev'), ('mft_div_ion_sc', 'De_pos'),
    ('mft_quad_sc', 'mft_div_ion_sc'),
]

BG_TAG_MAP = {
    'ff_bg05': 'bg05',
    'ff_bg1': 'bg1',
    'ff_bg2': 'bg2',
    'ff_bg4': 'bg4',
    'ha_bg0': 'bg0',
    'ha_bg2': 'bg2',
    'ha_bg4': 'bg4',
}


def stable_seed_offset(name):
    return int(hashlib.md5(name.encode('utf-8')).hexdigest()[:8], 16) % 10000


def load_peak_snapshot(rundir, is_recon=True):
    """Select snapshot near peak reconnection rate (or fixed evolved state for controls)."""
    ts_path = os.path.join(rundir, 'timeseries.csv')
    snaps = sorted(glob.glob(os.path.join(rundir, 'snap_*.bin')))
    if not snaps:
        raise FileNotFoundError(f"No snapshots in {rundir}")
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
        dpsi = np.gradient(psi, t_ci)
        if len(dpsi) >= 5:
            dpsi_s = np.convolve(dpsi, np.ones(5) / 5.0, mode='same')
        else:
            dpsi_s = dpsi
        mask = t_ci >= min(5.0, 0.3 * t_ci[-1])
        t_peak = float(t_ci[mask][np.argmax(dpsi_s[mask])])
        rate_peak = float(np.max(dpsi_s[mask]))
    else:
        # Uniform evolved control time across all Bg: t_ci = 7.5 for thin_ctrl, 9.0 for eq/wave/shear
        base_name = os.path.basename(rundir.rstrip('/'))
        t_peak = 7.5 if 'thin' in base_name else 9.0
        rate_peak = 0.0

    # Filter out snap_0000 (t=0) and any un-averaged end-cap snapshot written
    # < 0.75 Omega_ci^-1 after the previous snapshot (fewer than avg_steps samples).
    valid_snaps = []
    prev_t = -1e9
    for s in snaps:
        sn_tmp = read_snapshot(s)
        t_cur = float(sn_tmp['meta']['t_ci'])
        if t_cur < 0.5:
            prev_t = t_cur
            continue
        if prev_t >= 0.5 and (t_cur - prev_t) < 0.75:
            continue
        valid_snaps.append((s, sn_tmp, t_cur))
        prev_t = t_cur
    if not valid_snaps:
        valid_snaps = [(snaps[-1], read_snapshot(snaps[-1]), float(read_snapshot(snaps[-1])['meta']['t_ci']))]

    if is_recon:
        # Select snapshot at peak local reconnection electric field E_R at the unperturbed
        # magnetic flux saddle (for t_ci >= 8.0, avoiding early transient and endpoint gradient noise).
        cands = [item for item in valid_snaps if item[2] >= 8.0] or valid_snaps
        best_s, sn, _ = max(cands, key=lambda item: find_xpoint_from_flux(item[1], mode="recon")[1])
    else:
        best_s, sn, _ = min(valid_snaps, key=lambda item: abs(item[2] - t_peak))
    snaps = [item[0] for item in valid_snaps]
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


def eval_pair_fixed_mask(recon_snap, xX, edr_mask, E_R, recon_mode, ctrl_snaps_modes,
                         sigma_de=0.5, noise_frac=0.0, noise_order="after",
                         tilt_sigma_deg=0.0, d_sc_de=4.0, eps_B_frac=0.0,
                         crossing_type="oblique", n_pos=250, n_neg_exh=180, n_neg_ctrl=120,
                         seed=100, neg_pool="all", mask_label="geom_box_4.0x1.5"):
    """
    Evaluate ROC metrics using a PRECOMPUTED, FIXED ground-truth (xX, edr_mask).
    The mask is NEVER recomputed from smoothed or noisy fields.
    """
    rng_noise = np.random.default_rng(seed + 50000)
    f_r = prepare_fields(recon_snap, sigma_de=sigma_de, noise_frac=noise_frac,
                         rng=rng_noise, eps_B_frac=eps_B_frac, noise_order=noise_order)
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
        c_rng_noise = np.random.default_rng(seed + 60000 + stable_seed_offset(cname))
        f_c = prepare_fields(csnap, sigma_de=sigma_de, noise_frac=noise_frac,
                             rng=c_rng_noise, eps_B_frac=eps_B_frac, noise_order=noise_order)
        crows = sample_crossings(
            f_c, csnap['meta'], None, None, cmode,
            n_pos=0, n_neg=n_neg_ctrl, crossing_type=crossing_type,
            seed=seed + stable_seed_offset(cname), tilt_sigma_deg=tilt_sigma_deg,
            d_sc_de=d_sc_de, eps_B_frac=eps_B_frac
        )
        ctrl_rows_by_mode[cname] = crows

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
        mask_label=mask_label,
        xX=list(xX) if xX else None,
        E_R_Xpoint=float(E_R),
        edr_area_de2=edr_area_de2,
        edr_ncells=int(np.sum(edr_mask)),
        n_pos=len(pos_rows),
        n_neg=len(neg_rows),
        n_neg_exhaust=len(exh_rows),
        controls_used=sorted(ctrl_snaps_modes.keys()),
        neg_pool=neg_pool,
    )
    return summary, meta_info, pos_rows, exh_rows, ctrl_rows_by_mode


def paired_auc_diffs(rows, pairs, n_boot=300, seed=777):
    y = np.array([r['label'] for r in rows])
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]
    n1, n0 = len(pos), len(neg)
    rng = np.random.default_rng(seed)
    pi_mat = rng.integers(0, n1, size=(n_boot, n1))
    ni_mat = rng.integers(0, n0, size=(n_boot, n0))
    # Cache per-metric bootstrap AUC arrays so each unique metric is computed once
    cache_auc = {}
    cache_boot = {}
    for a, b in pairs:
        for m in (a, b):
            if m not in cache_auc:
                s = np.array([r[m] for r in rows], dtype=np.float64)
                sp, sn = s[pos], s[neg]
                qs = np.sort(sn)
                cache_auc[m] = 0.5 * float(np.sum(np.searchsorted(qs, sp, 'left')
                                                  + np.searchsorted(qs, sp, 'right'))) / (n1 * n0)
                cache_boot[m] = fast_auc_boot_matrix(sp, sn, pi_mat, ni_mat)
    out = {}
    for a, b in pairs:
        diff0 = float(cache_auc[a] - cache_auc[b])
        ds = cache_boot[a] - cache_boot[b]
        out[f"{a}_minus_{b}"] = dict(
            diff=diff0,
            ci95=[float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))],
        )
    return out


def edr_physical_state(sn, xX, mask, sigma_de=0.5):
    """Compact physical state of the EDR and local upstream field at a snapshot."""
    f = prepare_fields(sn, sigma_de=sigma_de, noise_frac=0.0, rng=None, eps_B_frac=0.0)
    m = sn['meta']
    dx, dz, Lx, Lz = m['dx'], m['dz'], m['Lx'], m['Lz']
    ix = int(round(xX[0] / dx)) % m['nx']
    iz = int(np.clip(round(xX[1] / dz), 0, m['nz1'] - 1))
    off = int(round(3.0 / dz))
    Bx_up = 0.5 * (abs(f['Bx'][ix, min(iz + off, m['nz1'] - 1)])
                   + abs(f['Bx'][ix, max(iz - off, 0)])) / m['B0']
    By_edr = float(np.median(np.abs(f['By'][mask]))) / m['B0']
    Te_edr = float(np.median((f['Pexx'][mask] + f['Peyy'][mask] + f['Pezz'][mask])
                             / (3.0 * np.maximum(f['ne'][mask], 1e-6))))
    Te0 = 0.5 * 0.4 * m['B0']**2
    JeM_peak = float(np.max(np.abs(f['ne'][mask] * f['uey'][mask]))) / m['B0']
    sqQ_med = float(np.median(f['sqQ'][mask]))
    sqQ_max = float(np.max(f['sqQ'][mask]))
    x = np.arange(m['nx']) * dx
    dx_p = np.abs(((x - xX[0] + 0.5 * Lx) % Lx) - 0.5 * Lx)
    z = np.arange(m['nz1']) * dz
    exh_band = (dx_p[:, None] >= 3.0 * m['d_i']) & (np.abs(z - 0.5 * Lz)[None, :] <= 1.5)
    sqQ_exh_p90 = float(np.percentile(f['sqQ'][exh_band], 90))
    return dict(
        Bx_up_over_B0=float(Bx_up),
        By_edr_over_B0=float(By_edr),
        local_Bg_over_Bx=float(By_edr / max(Bx_up, 1e-6)),
        Te_over_Te0=float(Te_edr / Te0),
        JeM_peak_over_B0=float(JeM_peak),
        sqQ_edr_med=sqQ_med,
        sqQ_edr_max=sqQ_max,
        sqQ_exh_p90=sqQ_exh_p90,
    )


def matched_controls_for(bg_tag, ctrl_map):
    """Return strictly same-Bg controls (eq, wave, shear, thin) for bg_tag."""
    suf = f"_{bg_tag}"
    return {k: v for k, v in ctrl_map.items() if k.endswith(suf)}


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument('--base', default='runs')
    ap.add_argument('--out', default=os.path.join(script_dir, 'benchmark_results.json'))
    ap.add_argument('--half_L_de', type=float, default=4.0)
    ap.add_argument('--half_N_de', type=float, default=1.5)
    args = ap.parse_args()

    unit_test_agyrotropy()
    base = args.base

    def maybe_load(name, is_recon=True):
        p = os.path.join(base, name)
        if not os.path.isfile(os.path.join(p, 'DONE')) and not os.path.isfile(os.path.join(p, 'timeseries.csv')):
            return None
        if os.path.isdir(p) and not os.path.isfile(os.path.join(p, 'DONE')):
            # Skip in-progress runs if DONE marker is used in base dir
            if glob.glob(os.path.join(base, '*', 'DONE')):
                return None
        if not os.path.isdir(p) or not glob.glob(os.path.join(p, 'snap_*.bin')):
            return None
        return load_peak_snapshot(p, is_recon=is_recon)

    results = {
        'config': {
            'primary_mask': f'geom_box_{args.half_L_de}x{args.half_N_de}de_from_unperturbed_psi',
            'half_L_de': args.half_L_de,
            'half_N_de': args.half_N_de,
            'baseline_sigma_de': 0.5,
            'baseline_d_sc_de': 4.0,
            'matched_controls_policy': 'strict_same_Bg_for_all_runs',
        },
        'diagnostics': {},
        'main_sweep': {},
        'main_sweep_epsB05': {},
        'main_sweep_fixed_EpM': {},
        'main_sweep_je_sheet': {},
        'exhaust_only': {},
        'paired_diffs': {},
        'paired_diffs_epsB05': {},
        'neg_breakdown': {},
        'neg_breakdown_epsB05': {},
        'time_sweep': {},
        'time_pooled': {},
        'noise_filtering': {},
        'sensitivities': {},
        'cross_bg_ablation': {},
    }

    # Load all available same-Bg controls across bg0, bg05, bg1, bg2, bg4
    ctrl_map = {}
    for bg_tag in ['bg0', 'bg05', 'bg1', 'bg2', 'bg4']:
        for ctype in ['eq', 'wave', 'shear', 'thin']:
            cname = f'ctrl_{ctype}_{bg_tag}'
            ld = maybe_load(cname, is_recon=False)
            if ld is not None:
                ctrl_map[cname] = (ld[0], cname)
                results['diagnostics'][cname] = ld[1]

    print(f"Loaded {len(ctrl_map)} control runs: {sorted(ctrl_map.keys())}")

    # 1. Main force-free & Harris guide-field sweep (100% same-Bg matched controls!)
    recon_names = ['ff_bg05', 'ff_bg1', 'ff_bg2', 'ff_bg4', 'ha_bg0', 'ha_bg2', 'ha_bg4']
    loaded_recon = {}
    fixed_masks = {}

    for rname in recon_names:
        ld = maybe_load(rname, is_recon=True)
        if ld is None:
            continue
        sn, diag, snaps = ld
        loaded_recon[rname] = (sn, diag, snaps)
        results['diagnostics'][rname] = diag

        # Compute fixed unperturbed masks ONCE per snapshot
        xX_g, mask_g, E_R = build_edr_mask(
            sn, mask_type="geom_box",
            half_L_de=args.half_L_de, half_N_de=args.half_N_de, mode="recon"
        )
        xX_ep, mask_ep, _ = build_edr_mask(
            sn, mask_type="fixed_EpM", e_thresh_frac=0.2, ref_sigma_de=0.5, mode="recon"
        )
        xX_je, mask_je, _ = build_edr_mask(
            sn, mask_type="j_e_sheet", e_thresh_frac=0.5, ref_sigma_de=0.5, mode="recon"
        )
        fixed_masks[rname] = {
            'geom': (xX_g, mask_g, E_R),
            'fixed_EpM': (xX_ep, mask_ep, E_R),
            'je_sheet': (xX_je, mask_je, E_R),
        }

        bg_tag = BG_TAG_MAP[rname]
        use_ctrls = matched_controls_for(bg_tag, ctrl_map)
        mlbl = f"geom_box_{args.half_L_de}x{args.half_N_de}de"

        # Primary matched sweep (eps_B = 0)
        summ, info, pos_r, exh_r, ctrl_r = eval_pair_fixed_mask(
            sn, xX_g, mask_g, E_R, 'recon', use_ctrls,
            sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
            d_sc_de=4.0, eps_B_frac=0.0, crossing_type='oblique',
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101, mask_label=mlbl
        )
        results['main_sweep'][rname] = {'meta': info, 'roc': summ}
        all_rows_r = pos_r + exh_r + [r for rs in ctrl_r.values() for r in rs]
        results['paired_diffs'][rname] = paired_auc_diffs(all_rows_r, PAIRS, n_boot=250, seed=777)

        # Exhaust-only ROC + paired diffs
        exh_all = pos_r + exh_r
        results['exhaust_only'][rname] = {
            'roc': roc_summary(exh_all, METRICS, n_boot=150, seed=102),
            'paired': paired_auc_diffs(exh_all, PAIRS, n_boot=200, seed=778),
        }

        # Regularized eps_B = 0.05 B0 matched sweep
        summ_r05, info_r05, pos_05, exh_05, ctrl_05 = eval_pair_fixed_mask(
            sn, xX_g, mask_g, E_R, 'recon', use_ctrls,
            sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
            d_sc_de=4.0, eps_B_frac=0.05, crossing_type='oblique',
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101, mask_label=mlbl
        )
        results['main_sweep_epsB05'][rname] = {'meta': info_r05, 'roc': summ_r05}
        all_rows_05 = pos_05 + exh_05 + [r for rs in ctrl_05.values() for r in rs]
        results['paired_diffs_epsB05'][rname] = paired_auc_diffs(all_rows_05, PAIRS, n_boot=250, seed=779)

        # Fixed unperturbed E'_e mask cross-check (same matched controls!)
        summ_ep, info_ep, *_ = eval_pair_fixed_mask(
            sn, xX_ep, mask_ep, E_R, 'recon', use_ctrls,
            sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
            d_sc_de=4.0, eps_B_frac=0.0, crossing_type='oblique',
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101, mask_label="fixed_EpM_0.2"
        )
        results['main_sweep_fixed_EpM'][rname] = {'meta': info_ep, 'roc': summ_ep}

        # Non-E' electron current sheet mask cross-check
        summ_je, info_je, *_ = eval_pair_fixed_mask(
            sn, xX_je, mask_je, E_R, 'recon', use_ctrls,
            sigma_de=0.5, noise_frac=0.0, tilt_sigma_deg=0.0,
            d_sc_de=4.0, eps_B_frac=0.0, crossing_type='oblique',
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101, mask_label="je_sheet_0.5"
        )
        results['main_sweep_je_sheet'][rname] = {'meta': info_je, 'roc': summ_je}

        # Negative-type breakdown (both raw eps_B=0 and regularized eps_B=0.05)
        nb, nb05 = {}, {}
        for pool_name, nr in [('exhaust', exh_r)] + list(ctrl_r.items()):
            if len(nr) >= 10:
                nb[pool_name] = roc_summary(pos_r + nr, METRICS, n_boot=60, seed=202)
        for pool_name, nr in [('exhaust', exh_05)] + list(ctrl_05.items()):
            if len(nr) >= 10:
                nb05[pool_name] = roc_summary(pos_05 + nr, METRICS, n_boot=60, seed=203)
        results['neg_breakdown'][rname] = nb
        results['neg_breakdown_epsB05'][rname] = nb05

        print(f"[main] {rname:8s} ({len(use_ctrls)} ctrls): t_ci={diag['t_ci_snap']:.2f} "
              f"E_R={E_R:.3f} area={info['edr_area_de2']:.1f}de2 | "
              f"sqQ={summ['sqQ']['auroc']:.3f} Aphi={summ['Aphi']['auroc']:.3f} "
              f"De={summ['De_pos']['auroc']:.3f} ueL={summ['ueL_rev']['auroc']:.3f} "
              f"bi={summ['mft_bidir']['auroc']:.3f} divI={summ['mft_div_ion_sc']['auroc']:.3f} "
              f"quad={summ['mft_quad_sc']['auroc']:.3f} J={summ['mft_div_and_De']['auroc']:.3f} "
              f"| reg05 bi={summ_r05['mft_bidir']['auroc']:.3f} divI={summ_r05['mft_div_ion_sc']['auroc']:.3f}")

    # 2. Cross-Bg control ablation on ff_bg4 (directly quantifies Reviewer Point 2)
    if 'ff_bg4' in loaded_recon and all(k in ctrl_map for k in ['ctrl_shear_bg2', 'ctrl_thin_bg2', 'ctrl_shear_bg4', 'ctrl_thin_bg4']):
        sn4, _, _ = loaded_recon['ff_bg4']
        xX4, mask4, ER4 = fixed_masks['ff_bg4']['geom']
        mismatched = {
            'ctrl_eq_bg4': ctrl_map['ctrl_eq_bg4'],
            'ctrl_wave_bg4': ctrl_map['ctrl_wave_bg4'],
            'ctrl_shear_bg2': ctrl_map['ctrl_shear_bg2'],
            'ctrl_thin_bg2': ctrl_map['ctrl_thin_bg2'],
        }
        summ_mm, info_mm, pos_mm, exh_mm, ctrl_mm = eval_pair_fixed_mask(
            sn4, xX4, mask4, ER4, 'recon', mismatched,
            sigma_de=0.5, noise_frac=0.0, d_sc_de=4.0, eps_B_frac=0.0,
            n_pos=250, n_neg_exh=180, n_neg_ctrl=120, seed=101, mask_label="geom_box_4.0x1.5de"
        )
        ab_pools = {}
        for pname, nr in ctrl_mm.items():
            ab_pools[pname] = roc_summary(pos_mm + nr, METRICS, n_boot=60, seed=204)
        results['cross_bg_ablation']['ff_bg4_with_bg2_shear_thin'] = {
            'meta': info_mm, 'roc': summ_mm, 'by_control': ab_pools
        }
        print(f"[ablation] ff_bg4 mismatched bg2 shear/thin: sqQ={summ_mm['sqQ']['auroc']:.3f} "
              f"(vs shear_bg2={ab_pools['ctrl_shear_bg2']['sqQ']['auroc']:.3f}, "
              f"thin_bg2={ab_pools['ctrl_thin_bg2']['sqQ']['auroc']:.3f}) "
              f"vs matched bg4 sqQ={results['main_sweep']['ff_bg4']['roc']['sqQ']['auroc']:.3f}")

    # 3. Detailed sensitivities on ff_bg2 & ff_bg4 (FIXED unperturbed mask + 100% same-Bg controls!)
    for rname in ['ff_bg2', 'ff_bg4']:
        if rname not in loaded_recon:
            continue
        sn, diag, snaps = loaded_recon[rname]
        bg_tag = BG_TAG_MAP[rname]
        use_ctrls = matched_controls_for(bg_tag, ctrl_map)
        xX_g, mask_g, ER_g = fixed_masks[rname]['geom']
        xX_ep, mask_ep, ER_ep = fixed_masks[rname]['fixed_EpM']
        mlbl = f"geom_box_{args.half_L_de}x{args.half_N_de}de"
        sdict = {}

        # LMN tilt sensitivity
        sn_p, sn_e, sn_c = 150, 100, 75
        for tilt in [0.0, 2.0, 5.0, 10.0, 20.0]:
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                tilt_sigma_deg=tilt, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=303, mask_label=mlbl
            )
            sdict[f'tilt_{int(tilt)}deg'] = {'meta': info, 'roc': summ}

        # Synthetic measurement noise (FIXED mask! Both eps_B=0 and eps_B=0.05!)
        for nf in [0.0, 0.5, 1.0, 2.0]:
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                noise_frac=nf, eps_B_frac=0.0, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=404, mask_label=mlbl
            )
            sdict[f'noise_{nf}'] = {'meta': info, 'roc': summ}
            summ_r, info_r, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                noise_frac=nf, eps_B_frac=0.05, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=404, mask_label=mlbl
            )
            sdict[f'noise_reg05_{nf}'] = {'meta': info_r, 'roc': summ_r}
            # Also verify noise under frozen unperturbed fixed_EpM mask
            summ_e, info_e, *_ = eval_pair_fixed_mask(
                sn, xX_ep, mask_ep, ER_ep, 'recon', use_ctrls,
                noise_frac=nf, eps_B_frac=0.0, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=404, mask_label="fixed_EpM_0.2"
            )
            sdict[f'noise_fixedEpM_{nf}'] = {'meta': info_e, 'roc': summ_e}

        # Spacecraft separation d_sc/d_e
        for dsc in [1.0, 2.0, 4.0, 8.0, 16.0]:
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                d_sc_de=dsc, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=505, mask_label=mlbl
            )
            sdict[f'dsc_{int(dsc)}de'] = {'meta': info, 'roc': summ}

        # MFT regularization eps_B / B0
        for eb in [0.0, 0.02, 0.05, 0.1]:
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                eps_B_frac=eb, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=606, mask_label=mlbl
            )
            sdict[f'epsB_{eb}'] = {'meta': info, 'roc': summ}

        # Spatial smoothing sigma / d_e (FIXED unperturbed mask! Both geom_box and fixed_EpM!)
        for sg in [0.0, 0.25, 0.5, 1.0]:
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                sigma_de=sg, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=909, mask_label=mlbl
            )
            sdict[f'sigma_{sg}de'] = {'meta': info, 'roc': summ}
            summ_e, info_e, *_ = eval_pair_fixed_mask(
                sn, xX_ep, mask_ep, ER_ep, 'recon', use_ctrls,
                sigma_de=sg, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=909, mask_label="fixed_EpM_0.2"
            )
            sdict[f'sigma_fixedEpM_{sg}de'] = {'meta': info_e, 'roc': summ_e}

        # Crossing angle bias
        for ct in ['oblique', 'normal', 'horizontal']:
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                crossing_type=ct, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=808, mask_label=mlbl
            )
            sdict[f'xtype_{ct}'] = {'meta': info, 'roc': summ}

        # Ground-truth EDR mask-definition sensitivity (all computed from unperturbed snapshot!)
        mask_specs = [
            ('mask_geom_2.5x1.0', dict(mask_type='geom_box', half_L_de=2.5, half_N_de=1.0)),
            ('mask_geom_4.0x1.5', dict(mask_type='geom_box', half_L_de=4.0, half_N_de=1.5)),
            ('mask_geom_6.0x2.0', dict(mask_type='geom_box', half_L_de=6.0, half_N_de=2.0)),
            ('mask_je_0.5',       dict(mask_type='j_e_sheet', e_thresh_frac=0.5, ref_sigma_de=0.5)),
            ('mask_fixedEpM_0.2', dict(mask_type='fixed_EpM', e_thresh_frac=0.2, ref_sigma_de=0.5)),
            ('mask_fixedEpM_0.3', dict(mask_type='fixed_EpM', e_thresh_frac=0.3, ref_sigma_de=0.5)),
            ('mask_fixedEpM_0.5', dict(mask_type='fixed_EpM', e_thresh_frac=0.5, ref_sigma_de=0.5)),
        ]
        for mkey, kw in mask_specs:
            xXm, mmask, ERm = build_edr_mask(sn, mode='recon', **kw)
            summ, info, *_ = eval_pair_fixed_mask(
                sn, xXm, mmask, ERm, 'recon', use_ctrls,
                sigma_de=0.5, n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=707, mask_label=mkey
            )
            sdict[mkey] = {'meta': info, 'roc': summ}

        # Snapshot time sensitivity (earlier & later than peak, each with its own fixed unperturbed mask)
        if len(snaps) >= 3:
            for idx_label, s_path in [('early', snaps[max(1, len(snaps) // 2 - 1)]), ('late', snaps[-1])]:
                sn_t = read_snapshot(s_path)
                xXt, mask_t, ERt = build_edr_mask(
                    sn_t, mask_type="geom_box",
                    half_L_de=args.half_L_de, half_N_de=args.half_N_de, mode="recon"
                )
                summ, info, *_ = eval_pair_fixed_mask(
                    sn_t, xXt, mask_t, ERt, 'recon', use_ctrls,
                    n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c, seed=1010, mask_label=mlbl
                )
                sdict[f'time_{idx_label}_{sn_t["meta"]["t_ci"]:.1f}'] = {'meta': info, 'roc': summ}

        results['sensitivities'][rname] = sdict
        print(f"[sens] {rname}: fixed-mask area={sdict['sigma_0.0de']['meta']['edr_area_de2']:.1f}de2 "
              f"(constant across sigma & noise!) | "
              f"sigma 0->0.5->1.0 sqQ={sdict['sigma_0.0de']['roc']['sqQ']['auroc']:.3f}->"
              f"{sdict['sigma_0.5de']['roc']['sqQ']['auroc']:.3f}->"
              f"{sdict['sigma_1.0de']['roc']['sqQ']['auroc']:.3f} | "
              f"noise 0->1->2 sqQ={sdict['noise_0.0']['roc']['sqQ']['auroc']:.3f}->"
              f"{sdict['noise_1.0']['roc']['sqQ']['auroc']:.3f}->"
              f"{sdict['noise_2.0']['roc']['sqQ']['auroc']:.3f}")

    # 4. Full snapshot-time sweep across ALL FOUR force-free guide fields (Point 1)
    #    Evaluates every valid snapshot t_ci >= 6.0 with fixed unperturbed geom_box mask
    #    and 100% same-Bg controls (same sample sizes & seed=101 as main_sweep).
    mlbl = f"geom_box_{args.half_L_de}x{args.half_N_de}de"
    for rname in ['ff_bg05', 'ff_bg1', 'ff_bg2', 'ff_bg4']:
        if rname not in loaded_recon:
            continue
        _, _, snaps = loaded_recon[rname]
        bg_tag = BG_TAG_MAP[rname]
        use_ctrls = matched_controls_for(bg_tag, ctrl_map)
        t_entries = []
        pool_all8_pe_raw, pool_all8_pe_r05 = [], []
        pool_fast_pe_raw, pool_fast_pe_r05 = [], []
        n_all8, n_fast = 0, 0
        # Precompute same-Bg control crossings ONCE per (rname, eps_B) for bit-exact speed
        cached_ctrls = {}
        for eb_c in (0.0, 0.05):
            c_by_m = {}
            for cname, (csnap, cmode) in use_ctrls.items():
                f_c = prepare_fields(csnap, sigma_de=0.5, noise_frac=0.0, rng=None, eps_B_frac=eb_c)
                c_by_m[cname] = sample_crossings(
                    f_c, csnap['meta'], None, None, cmode,
                    n_pos=0, n_neg=120, crossing_type='oblique',
                    seed=101 + stable_seed_offset(cname),
                    tilt_sigma_deg=0.0, d_sc_de=4.0, eps_B_frac=eb_c
                )
            cached_ctrls[eb_c] = [r for rs in c_by_m.values() for r in rs]

        for s_path in snaps:
            sn_t = read_snapshot(s_path)
            t_cur = float(sn_t['meta']['t_ci'])
            if t_cur < 5.5:
                continue
            xXt, mask_t, ERt = build_edr_mask(
                sn_t, mask_type="geom_box",
                half_L_de=args.half_L_de, half_N_de=args.half_N_de, mode="recon"
            )
            phys = edr_physical_state(sn_t, xXt, mask_t, sigma_de=0.5)
            edr_area = float(np.sum(mask_t) * sn_t['meta']['dx'] * sn_t['meta']['dz'])

            f_r0 = prepare_fields(sn_t, sigma_de=0.5, noise_frac=0.0, rng=None, eps_B_frac=0.0)
            pe_0 = sample_crossings(
                f_r0, sn_t['meta'], mask_t, xXt, 'recon',
                n_pos=250, n_neg=180, crossing_type='oblique',
                seed=101, tilt_sigma_deg=0.0, d_sc_de=4.0, eps_B_frac=0.0
            )
            pos_r = [r for r in pe_0 if r['label'] == 1]
            exh_r = [r for r in pe_0 if r['label'] == 0]
            all_raw = pos_r + exh_r + cached_ctrls[0.0]
            summ_raw = roc_summary(all_raw, METRICS, n_boot=200, seed=101)
            pdiff_raw = paired_auc_diffs(all_raw, PAIRS, n_boot=200, seed=777)
            exh_roc_raw = roc_summary(pos_r + exh_r, METRICS, n_boot=100, seed=102)
            info_raw = dict(
                mask_label=mlbl, xX=list(xXt), E_R_Xpoint=float(ERt),
                edr_area_de2=edr_area, edr_ncells=int(np.sum(mask_t)),
                n_pos=len(pos_r), n_neg=len(exh_r) + len(cached_ctrls[0.0]),
                n_neg_exhaust=len(exh_r), controls_used=sorted(use_ctrls.keys()), neg_pool='all',
            )

            f_r05 = prepare_fields(sn_t, sigma_de=0.5, noise_frac=0.0, rng=None, eps_B_frac=0.05)
            pe_05 = sample_crossings(
                f_r05, sn_t['meta'], mask_t, xXt, 'recon',
                n_pos=250, n_neg=180, crossing_type='oblique',
                seed=101, tilt_sigma_deg=0.0, d_sc_de=4.0, eps_B_frac=0.05
            )
            pos_05 = [r for r in pe_05 if r['label'] == 1]
            exh_05 = [r for r in pe_05 if r['label'] == 0]
            all_r05 = pos_05 + exh_05 + cached_ctrls[0.05]
            summ_r05 = roc_summary(all_r05, METRICS, n_boot=200, seed=101)
            pdiff_r05 = paired_auc_diffs(all_r05, PAIRS, n_boot=200, seed=779)
            exh_roc_r05 = roc_summary(pos_05 + exh_05, METRICS, n_boot=100, seed=102)

            t_entries.append(dict(
                snap_file=os.path.basename(s_path),
                t_ci=t_cur,
                meta=info_raw,
                phys=phys,
                roc=summ_raw,
                paired=pdiff_raw,
                exhaust_roc=exh_roc_raw,
                roc_epsB05=summ_r05,
                paired_epsB05=pdiff_r05,
                exhaust_roc_epsB05=exh_roc_r05,
            ))
            if t_cur >= 7.5:
                pool_all8_pe_raw.extend(pos_r + exh_r)
                pool_all8_pe_r05.extend(pos_05 + exh_05)
                n_all8 += 1
                if ERt >= 0.025:
                    pool_fast_pe_raw.extend(pos_r + exh_r)
                    pool_fast_pe_r05.extend(pos_05 + exh_05)
                    n_fast += 1

            print(f"[time] {rname:7s} t={t_cur:5.2f} ER={ERt:.4f} Bx_up={phys['Bx_up_over_B0']:.2f} | "
                  f"sqQ={summ_raw['sqQ']['auroc']:.3f} Aphi={summ_raw['Aphi']['auroc']:.3f} "
                  f"De={summ_raw['De_pos']['auroc']:.3f} bi={summ_raw['mft_bidir']['auroc']:.3f} "
                  f"divI={summ_raw['mft_div_ion_sc']['auroc']:.3f} quad={summ_raw['mft_quad_sc']['auroc']:.3f} | "
                  f"reg05 bi={summ_r05['mft_bidir']['auroc']:.3f} divI={summ_r05['mft_div_ion_sc']['auroc']:.3f} "
                  f"quad={summ_r05['mft_quad_sc']['auroc']:.3f}")

        results['time_sweep'][rname] = t_entries
        # Sample non-duplicated control trajectories proportional to snapshot count K
        def sample_pooled_ctrls(K, eps_b, base_seed):
            rows_c = []
            for cname, (csnap, cmode) in use_ctrls.items():
                f_c = prepare_fields(csnap, sigma_de=0.5, noise_frac=0.0, rng=None, eps_B_frac=eps_b)
                rows_c.extend(sample_crossings(
                    f_c, csnap['meta'], None, None, cmode,
                    n_pos=0, n_neg=120 * K, crossing_type='oblique',
                    seed=base_seed + stable_seed_offset(cname),
                    tilt_sigma_deg=0.0, d_sc_de=4.0, eps_B_frac=eps_b
                ))
            return rows_c

        tp = {}
        for tag, K, per, per05, cseed in [
            ('t_ge_8', n_all8, pool_all8_pe_raw, pool_all8_pe_r05, 1300),
            ('t_ge_8_ER_ge_025', n_fast, pool_fast_pe_raw, pool_fast_pe_r05, 1400),
        ]:
            if K > 0:
                pr = per + sample_pooled_ctrls(K, 0.0, cseed)
                pr05 = per05 + sample_pooled_ctrls(K, 0.05, cseed)
                tp[tag] = dict(
                    n_snaps=K,
                    n_total=len(pr),
                    roc=roc_summary(pr, METRICS, n_boot=200, seed=1201),
                    paired=paired_auc_diffs(pr, PAIRS, n_boot=200, seed=1202),
                    exhaust_roc=roc_summary(per, METRICS, n_boot=100, seed=1203),
                    roc_epsB05=roc_summary(pr05, METRICS, n_boot=200, seed=1204),
                    paired_epsB05=paired_auc_diffs(pr05, PAIRS, n_boot=200, seed=1205),
                    exhaust_roc_epsB05=roc_summary(per05, METRICS, n_boot=100, seed=1206),
                )
        results['time_pooled'][rname] = tp

    # 5. Noise-filtering comparison: independent per-cell noise added AFTER vs BEFORE
    #    Gaussian smoothing at sigma = 0.5 and 1.0 d_e, for both matched controls & exhaust-only (Point 2)
    rng_att = np.random.default_rng(2026)
    white2d = rng_att.normal(0.0, 1.0, (160, 81))
    att_2d = {}
    for sg in [0.25, 0.5, 1.0]:
        sm = smooth_field(white2d, sg, 0.5, 0.5)
        att_2d[f'sigma_{sg}de'] = float(np.std(sm) / np.std(white2d))
    results['noise_filtering']['filter_rms_attenuation_2d'] = att_2d

    for rname in ['ff_bg2', 'ff_bg4']:
        if rname not in loaded_recon:
            continue
        sn, _, _ = loaded_recon[rname]
        bg_tag = BG_TAG_MAP[rname]
        use_ctrls = matched_controls_for(bg_tag, ctrl_map)
        xX_g, mask_g, ER_g = fixed_masks[rname]['geom']
        nf_dict = {}
        sn_p, sn_e, sn_c = 150, 100, 75
        for sg in [0.5, 1.0]:
            for order in ['after', 'before']:
                for eb in [0.0, 0.05]:
                    for nf in [0.0, 0.5, 1.0, 2.0]:
                        summ, info, pos_r, exh_r, _ = eval_pair_fixed_mask(
                            sn, xX_g, mask_g, ER_g, 'recon', use_ctrls,
                            sigma_de=sg, noise_frac=nf, noise_order=order,
                            d_sc_de=4.0, eps_B_frac=eb,
                            n_pos=sn_p, n_neg_exh=sn_e, n_neg_ctrl=sn_c,
                            seed=404, mask_label=mlbl
                        )
                        exh_summ = roc_summary(pos_r + exh_r, METRICS, n_boot=100, seed=405)
                        key = f"sig{sg}_{order}_epsB{eb}_n{nf}"
                        nf_dict[key] = dict(
                            sigma_de=sg, noise_order=order, eps_B_frac=eb, noise_frac=nf,
                            meta=info, roc_matched=summ, roc_exhaust=exh_summ
                        )
                        if eb == 0.0 and nf in (0.5, 1.0):
                            print(f"[noise] {rname} {key:28s} | matched: sqQ={summ['sqQ']['auroc']:.3f} "
                                  f"De={summ['De_pos']['auroc']:.3f} bi={summ['mft_bidir']['auroc']:.3f} "
                                  f"divI={summ['mft_div_ion_sc']['auroc']:.3f} quad={summ['mft_quad_sc']['auroc']:.3f} | "
                                  f"exh: De={exh_summ['De_pos']['auroc']:.3f} bi={exh_summ['mft_bidir']['auroc']:.3f} "
                                  f"divI={exh_summ['mft_div_ion_sc']['auroc']:.3f}")
        results['noise_filtering'][rname] = nf_dict

    out_dir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(out_dir, exist_ok=True)
    with open(args.out, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == '__main__':
    main()
