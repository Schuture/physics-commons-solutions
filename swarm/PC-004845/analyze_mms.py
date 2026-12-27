#!/usr/bin/env python3
"""
Real MMS1-4 burst-mode check of EDR signatures vs non-EDR windows (PC-004845).
Uses publicly downloaded LASP MMS SDC L2 burst CDF files for:
  - 2016-12-09 09:03:54 UT (Phan et al. 2018, magnetosheath, Bg/BL > 5, electron-only, 4-sc EDP)
  - 2015-09-08 11:01 UT    (Eriksson et al. 2016, magnetopause KH, Bg/BL ~ 4)
  - 2015-12-08 11:20:43 UT (Burch & Phan 2016, magnetopause, Bg/BL ~ 1)
  - 2015-10-16 13:07:02 UT (Burch et al. 2016, magnetopause, Bg/BL ~ 0)
Computes sqrt(Q), D_ng, A_phi_e, D_e = J.(E + ue x B), |u_eL - u_iL| reversal,
and MFT U_psi (plus 4-spacecraft div(U_psi)/f_ce on 2016-12-09) in BOTH the EDR window
and non-EDR background / current-sheet windows within the same burst intervals.
"""
import glob, json, math, os, sys
sys.path.insert(0, os.environ.get('CDFLIB_PATH', '.tmp/pc004845/pylib'))
import cdflib
import numpy as np
from analyze_pic import agyrotropy_pointwise, unit_test_agyrotropy

E_CH = 1.602176634e-19
M_E = 9.1093837015e-31
M_P = 1.67262192369e-27
MU0 = 4.0e-7 * math.pi


def load_sc(evdir, sc):
    def find1(pat):
        fs = sorted(glob.glob(os.path.join(evdir, f"{sc}_{pat}")))
        return fs[0] if fs else None

    fgm_f = find1("fgm_brst_l2_*.cdf")
    des_f = find1("fpi_brst_l2_des-moms_*.cdf")
    dis_f = find1("fpi_brst_l2_dis-moms_*.cdf")
    edp_f = find1("edp_brst_l2_dce_*.cdf")
    if not (fgm_f and des_f and dis_f):
        return None

    cfgm = cdflib.CDF(fgm_f)
    t_b = cfgm.varget("Epoch").astype(np.float64) * 1e-9  # seconds (TT2000 ns -> s)
    B = cfgm.varget(f"{sc}_fgm_b_gse_brst_l2")[:, :3].astype(np.float64)  # nT
    t_r = cfgm.varget("Epoch_state").astype(np.float64) * 1e-9
    R = cfgm.varget(f"{sc}_fgm_r_gse_brst_l2")[:, :3].astype(np.float64)  # km

    cdes = cdflib.CDF(des_f)
    t_e = cdes.varget("Epoch").astype(np.float64) * 1e-9
    ne = cdes.varget(f"{sc}_des_numberdensity_brst").astype(np.float64)  # cm^-3
    ve = cdes.varget(f"{sc}_des_bulkv_gse_brst").astype(np.float64)     # km/s
    Pe = cdes.varget(f"{sc}_des_prestensor_gse_brst").astype(np.float64) # nPa (N,3,3)

    cdis = cdflib.CDF(dis_f)
    t_i = cdis.varget("Epoch").astype(np.float64) * 1e-9
    ni = cdis.varget(f"{sc}_dis_numberdensity_brst").astype(np.float64)
    vi = cdis.varget(f"{sc}_dis_bulkv_gse_brst").astype(np.float64)

    out = dict(t_b=t_b, B=B, t_r=t_r, R=R, t_e=t_e, ne=ne, ve=ve, Pe=Pe, t_i=t_i, ni=ni, vi=vi)
    if edp_f:
        cedp = cdflib.CDF(edp_f)
        t_E = cedp.varget(f"{sc}_edp_epoch_brst_l2").astype(np.float64) * 1e-9
        E = cedp.varget(f"{sc}_edp_dce_gse_brst_l2").astype(np.float64)  # mV/m
        out['t_E'] = t_E
        out['E'] = E
    return out


def interp_vec(t_src, arr, t_dst):
    if arr.ndim == 1:
        return np.interp(t_dst, t_src, arr)
    return np.column_stack([np.interp(t_dst, t_src, arr[:, k]) for k in range(arr.shape[1])])


def bin_avg_vec(t_src, arr, t_dst):
    """Anti-aliased boxcar average of high-cadence FGM/EDP onto FPI DES bins (centers t_dst)."""
    if len(t_dst) < 2:
        return interp_vec(t_src, arr, t_dst)
    dt_half = 0.5 * float(np.median(np.diff(t_dst)))
    edges = np.empty(len(t_dst) + 1)
    edges[1:-1] = 0.5 * (t_dst[:-1] + t_dst[1:])
    edges[0] = t_dst[0] - dt_half
    edges[-1] = t_dst[-1] + dt_half
    idx = np.searchsorted(t_src, edges)
    if arr.ndim == 1:
        out = np.empty(len(t_dst))
        for i in range(len(t_dst)):
            a, b = idx[i], idx[i+1]
            out[i] = float(np.mean(arr[a:b])) if b > a else float(np.interp(t_dst[i], t_src, arr))
        return out
    out = np.empty((len(t_dst), arr.shape[1]))
    for i in range(len(t_dst)):
        a, b = idx[i], idx[i+1]
        if b > a:
            out[i] = np.mean(arr[a:b], axis=0)
        else:
            for k in range(arr.shape[1]):
                out[i, k] = np.interp(t_dst[i], t_src, arr[:, k])
    return out


def to_tt2000_s(iso_utc):
    import re
    m = re.match(r'(\d+)-(\d+)-(\d+)T(\d+):(\d+):(\d+(?:\.\d+)?)', iso_utc)
    yr, mo, dy, hh, mm = [int(m.group(i)) for i in range(1, 6)]
    sec = float(m.group(6))
    si = int(sec)
    ms = int((sec - si) * 1e3)
    us = int(((sec - si) * 1e3 - ms) * 1e3)
    ns = int((((sec - si) * 1e3 - ms) * 1e3 - us) * 1e3)
    return float(cdflib.cdfepoch.compute_tt2000([yr, mo, dy, hh, mm, si, ms, us, ns])) * 1e-9


def mva_lmn(B):
    """Minimum Variance Analysis on B (N, 3): L=max, M=intermed, N=min (right-handed)."""
    Bm = B - np.mean(B, axis=0)
    cov = (Bm.T @ Bm) / max(len(B), 1)
    vals, vecs = np.linalg.eigh(cov)
    # Ascending: 0=N, 1=M, 2=L
    L = vecs[:, 2]
    M = vecs[:, 1]
    N = vecs[:, 0]
    if np.dot(np.cross(L, M), N) < 0:
        N = -N
    return np.vstack([L, M, N]), vals[::-1]


def bisect_lmn(B):
    """Bisection LMN from start/end asymptotic B vectors."""
    n = max(5, len(B) // 10)
    b1 = np.mean(B[:n], axis=0); b1 /= np.linalg.norm(b1)
    b2 = np.mean(B[-n:], axis=0); b2 /= np.linalg.norm(b2)
    M = b1 + b2
    if np.linalg.norm(M) < 1e-6:
        return mva_lmn(B)[0]
    M /= np.linalg.norm(M)
    N = np.cross(b1, b2)
    if np.linalg.norm(N) < 1e-6:
        return mva_lmn(B)[0]
    N /= np.linalg.norm(N)
    L = np.cross(M, N); L /= np.linalg.norm(L)
    if np.dot(b1, L) < 0:
        L = -L; N = -N
    return np.vstack([L, M, N])


def reciprocal_vectors(rs):
    """Chanteur (1998) exact reciprocal vectors for 4-spacecraft tetrahedron (4,3)."""
    r0 = np.mean(rs, axis=0)
    dr = rs - r0  # (4, 3)
    # Volumetric tensor R_ij = sum_a dr_a,i dr_a,j
    R = dr.T @ dr
    Rinv = np.linalg.inv(R)
    # grad(f) = sum_a k_a f_a where k_a = Rinv @ dr_a
    return (Rinv @ dr.T).T  # (4, 3)


def analyze_event(tag, evdir, t_edr_iso, win_half_s=1.0, use_4sc_div=False, bg_win_s=2.0):
    sc1 = load_sc(evdir, "mms1")
    if sc1 is None or 'E' not in sc1:
        print(f"[MMS] {tag}: missing mms1 data")
        return None
    t0 = to_tt2000_s(t_edr_iso)

    # Interpolate onto DES time grid (30 ms cadence)
    t = sc1['t_e']
    # Restrict to overlapping valid range of B, E, vi
    tmin = max(sc1['t_b'][0], sc1['t_E'][0], sc1['t_i'][0], t[0])
    tmax = min(sc1['t_b'][-1], sc1['t_E'][-1], sc1['t_i'][-1], t[-1])
    ok = (t >= tmin) & (t <= tmax) & np.isfinite(sc1['ne']) & (sc1['ne'] > 0.05)
    t = t[ok]
    ne = sc1['ne'][ok]
    ve = sc1['ve'][ok]
    Pe = sc1['Pe'][ok]
    B = bin_avg_vec(sc1['t_b'], sc1['B'], t)
    # Anti-aliased bin average of 8192 Hz EDP onto 30 ms DES integration cadence
    E_raw = bin_avg_vec(sc1['t_E'], sc1['E'], t)
    vi = interp_vec(sc1['t_i'], sc1['vi'], t)

    # EDR window mask
    edr_sel = (t >= t0 - win_half_s) & (t <= t0 + win_half_s)
    if np.sum(edr_sel) < 10:
        print(f"[MMS] {tag}: too few samples in EDR window ({np.sum(edr_sel)})")
        return None

    # Determine LMN on EDR window via MVA (also check bisection)
    # Use slightly wider window (+-2s) for stable asymptotic B
    ctx_sel = (t >= t0 - 2.0 * win_half_s) & (t <= t0 + 2.0 * win_half_s)
    lmn_mva, evals = mva_lmn(B[ctx_sel])
    lmn_bis = bisect_lmn(B[ctx_sel])

    def window_metrics(sel, lmn, div_arr=None):
        Bs = B[sel] @ lmn.T        # nT
        Es = E_raw[sel] @ lmn.T    # mV/m
        ves = ve[sel] @ lmn.T      # km/s
        vis = vi[sel] @ lmn.T      # km/s
        nes = ne[sel]              # cm^-3
        Pes = Pe[sel]              # nPa

        # Estimate upstream reconnecting BL and guide field BM
        BL_amp = 0.5 * (np.percentile(Bs[:, 0], 95) - np.percentile(Bs[:, 0], 5))
        BM_med = float(np.median(Bs[:, 1]))
        bg_ratio = abs(BM_med) / max(BL_amp, 1e-3)
        Bmag_med = float(np.median(np.linalg.norm(Bs, axis=1)))

        # Upstream Alfven speed based on BL_amp and median ne (in km/s)
        n_si = float(np.median(nes)) * 1e6
        vA_L = (BL_amp * 1e-9) / math.sqrt(MU0 * n_si * M_P) * 1e-3  # km/s
        if vA_L < 1.0:
            vA_L = 1.0

        # Agyrotropy in GSE (frame-invariant!)
        sqQ, Dng, Aphi = agyrotropy_pointwise(
            Pes[:,0,0], Pes[:,1,1], Pes[:,2,2],
            Pes[:,0,1], Pes[:,0,2], Pes[:,1,2],
            B[sel,0], B[sel,1], B[sel,2]
        )

        # Electron-frame E' = E + ve x B (mV/m: km/s * nT = 1e3 * 1e-9 V/m = 1e-6 V/m = 1e-3 mV/m)
        Ep = Es + np.cross(ves, Bs) * 1e-3
        J = E_CH * (nes[:, None] * 1e6) * (vis - ves) * 1e3  # A/m^2
        De_pW = np.sum(J * (Ep * 1e-3), axis=1) * 1e12  # pW/m^3 = W/m^3 * 1e12

        # Reversing electron jet relative to ion mean flow
        ueL_rel = (ves[:, 0] - np.mean(vis[:, 0]))
        ueL_rel = ueL_rel - 0.5 * (np.median(ueL_rel[:3]) + np.median(ueL_rel[-3:]))
        ueL_rev = max(0.0, min(float(np.max(ueL_rel)), float(-np.min(ueL_rel)))) / vA_L

        # MFT: U_psi (km/s) = (E_M [mV/m] / B_p^2 [nT^2]) * (B_N, -B_L) [nT] * 1e3
        # Check units: (1e-3 V/m) / (1e-9 T) = 1e6 m/s = 1e3 km/s! EXACT!
        Bp2 = Bs[:, 0]**2 + Bs[:, 2]**2
        floor2 = (0.05 * max(BL_amp, 1.0))**2
        UL = (Es[:, 1] * Bs[:, 2]) / (Bp2 + floor2) * 1e3 - vis[:, 0]
        UN = (-Es[:, 1] * Bs[:, 0]) / (Bp2 + floor2) * 1e3 - vis[:, 2]
        mft_bidir = min(float(np.max(np.abs(UL))), float(np.max(np.abs(UN)))) / vA_L
        mft_L_rev = max(0.0, min(float(np.max(UL)), float(-np.min(UL)))) / vA_L
        mft_N_rev = max(0.0, min(float(np.max(UN)), float(-np.min(UN)))) / vA_L
        mft_sign = min(mft_L_rev, mft_N_rev)

        out = dict(
            BL_nT=float(BL_amp), BM_nT=float(BM_med), bg_ratio=float(bg_ratio),
            vA_L_kms=float(vA_L), Bmag_nT=float(Bmag_med),
            sqQ_max=float(np.max(sqQ)), Dng_max=float(np.max(Dng)), Aphi_max=float(np.max(Aphi)),
            De_max_pW=float(np.max(De_pW)), De_abs_pW=float(np.max(np.abs(De_pW))),
            ueL_rev_vAL=float(ueL_rev),
            mft_bidir_vAL=float(mft_bidir), mft_sign_vAL=float(mft_sign),
            dB_shear_deg=float(math.degrees(math.acos(np.clip(
                np.dot(np.mean(B[sel][:5], axis=0), np.mean(B[sel][-5:], axis=0)) /
                (np.linalg.norm(np.mean(B[sel][:5], axis=0))*np.linalg.norm(np.mean(B[sel][-5:], axis=0)) + 1e-30),
                -1.0, 1.0)))),
        )
        if div_arr is not None:
            out['mft_div_fce'] = float(np.max(np.abs(div_arr[sel])))
        return out

    # Optional 4-spacecraft divergence (both Qi2022 raw and Galilean-invariant ion-frame E_ion = E + vi x B)
    div_fce = None
    div_ion_fce = None
    Jcurl_mag = None
    if use_4sc_div:
        scs = [load_sc(evdir, f"mms{k}") for k in range(1, 5)]
        if all(s is not None and 'E' in s for s in scs):
            rs_km = np.array([interp_vec(s['t_r'], s['R'], np.array([t0]))[0] for s in scs])
            k_gse = reciprocal_vectors(rs_km)  # 1/km
            Ba_all = [bin_avg_vec(s['t_b'], s['B'], t) for s in scs]
            Ea_all = [bin_avg_vec(s['t_E'], s['E'], t) for s in scs]
            via_all = [interp_vec(s['t_i'], s['vi'], t) for s in scs]
            curlB = np.zeros((len(t), 3))
            for a in range(4):
                curlB += np.cross(k_gse[a], Ba_all[a])
            Jcurl_mag = np.linalg.norm(curlB * 1e-12 / MU0, axis=1) * 1e9  # nA/m^2
            Bmag_s = np.linalg.norm(B, axis=1) * 1e-9
            fce_Hz = E_CH * Bmag_s / (2.0 * math.pi * M_E)
            def compute_div_for_lmn(sel, lmn, ff=0.05):
                Bs_l = B[sel] @ lmn.T
                BL_l = 0.5 * (np.percentile(Bs_l[:, 0], 95) - np.percentile(Bs_l[:, 0], 5))
                fl2 = (ff * max(BL_l, 1.0))**2 + 1e-6
                k_lmn = k_gse @ lmn.T
                d_raw = np.zeros(np.sum(sel))
                d_ion = np.zeros(np.sum(sel))
                for a in range(4):
                    Ba = Ba_all[a][sel] @ lmn.T
                    Ea = Ea_all[a][sel] @ lmn.T
                    via = via_all[a][sel] @ lmn.T
                    Ei = (Ea_all[a][sel] + np.cross(via_all[a][sel], Ba_all[a][sel]) * 1e-3) @ lmn.T
                    bp2 = Ba[:, 0]**2 + Ba[:, 2]**2 + fl2
                    d_raw += k_lmn[a, 0] * ((Ea[:, 1] * Ba[:, 2]) / bp2 * 1e3 - via[:, 0]) + k_lmn[a, 2] * ((-Ea[:, 1] * Ba[:, 0]) / bp2 * 1e3 - via[:, 2])
                    d_ion += k_lmn[a, 0] * ((Ei[:, 1] * Ba[:, 2]) / bp2 * 1e3) + k_lmn[a, 2] * ((-Ei[:, 1] * Ba[:, 0]) / bp2 * 1e3)
                fc = np.maximum(fce_Hz[sel], 1.0)
                return float(np.max(np.abs(d_raw) / fc)), float(np.max(np.abs(d_ion) / fc))
            div_fce = compute_div_for_lmn
            d_ij = [np.linalg.norm(rs_km[i]-rs_km[j]) for i in range(4) for j in range(i+1, 4)]
            n_med = float(np.median(ne[edr_sel])) * 1e6
            d_e_km = math.sqrt(M_E / (MU0 * n_med * E_CH**2)) * 1e-3
            sep_info = dict(mean_sep_km=float(np.mean(d_ij)), d_e_km=float(d_e_km),
                            sep_de=float(np.mean(d_ij)/d_e_km))
        else:
            sep_info = None
    else:
        sep_info = None

    edr_mva = window_metrics(edr_sel, lmn_mva, None)
    edr_bis = window_metrics(edr_sel, lmn_bis, None)
    if div_fce is not None:
        edr_mva['mft_div_raw_fce'], edr_mva['mft_div_ion_fce'] = div_fce(edr_sel, lmn_mva, 0.05)
        edr_bis['mft_div_raw_fce'], edr_bis['mft_div_ion_fce'] = div_fce(edr_sel, lmn_bis, 0.05)
        edr_bis['mft_div_ion_f10_fce'] = div_fce(edr_sel, lmn_bis, 0.10)[1]

    # Scan non-EDR background windows (excluding +-3.5s around t0) using LOCAL bisection LMN
    bg_rows = []
    ts_start = t[0] + 0.5 * bg_win_s
    ts_end = t[-1] - 0.5 * bg_win_s
    tc = ts_start
    while tc <= ts_end:
        if abs(tc - t0) > 3.5:
            ws = (t >= tc - 0.5 * bg_win_s) & (t <= tc + 0.5 * bg_win_s)
            if np.sum(ws) >= 20:
                lmn_w = bisect_lmn(B[ws])
                wm = window_metrics(ws, lmn_w, None)
                wm['t_rel_s'] = float(tc - t0)
                if div_fce is not None:
                    wm['mft_div_raw_fce'], wm['mft_div_ion_fce'] = div_fce(ws, lmn_w, 0.05)
                    wm['mft_div_ion_f10_fce'] = div_fce(ws, lmn_w, 0.10)[1]
                    wm['Jcurl_max_nAm2'] = float(np.max(Jcurl_mag[ws]))
                bg_rows.append(wm)
        tc += bg_win_s

    # Summarize false-alarm rates on non-EDR windows at representative thresholds
    bg_summary = {}
    if bg_rows:
        for k, thrs in [
            ('sqQ_max', [0.02, 0.05, 0.10, 0.20]),
            ('Dng_max', [0.03, 0.05, 0.10, 0.20]),
            ('Aphi_max', [0.05, 0.20, 0.40]),
            ('mft_bidir_vAL', [0.5, 1.0, 2.0]),
            ('mft_sign_vAL', [0.5, 1.0]),
            ('ueL_rev_vAL', [0.5, 1.0, 2.0]),
            ('De_max_pW', [100.0, 500.0, 1000.0]),
        ]:
            vals = np.array([r[k] for r in bg_rows])
            bg_summary[k] = {
                'med': float(np.median(vals)),
                'p90': float(np.percentile(vals, 90)),
                'fpr': {str(th): float(np.mean(vals >= th)) for th in thrs}
            }
        if div_fce is not None:
            for k in ['mft_div_raw_fce', 'mft_div_ion_fce', 'mft_div_ion_f10_fce']:
                vals = np.array([r[k] for r in bg_rows])
                bg_summary[k] = {
                    'med': float(np.median(vals)),
                    'p90': float(np.percentile(vals, 90)),
                    'fpr': {'0.05': float(np.mean(vals >= 0.05)), '0.1': float(np.mean(vals >= 0.1)), '0.2': float(np.mean(vals >= 0.2))}
                }
            # Split by |J_curl| < 400 vs >= 400 nA/m^2
            lo = [r['mft_div_ion_fce'] for r in bg_rows if r['Jcurl_max_nAm2'] < 400]
            hi = [r['mft_div_ion_fce'] for r in bg_rows if r['Jcurl_max_nAm2'] >= 400]
            bg_summary['Jcurl_split'] = {
                'n_low_J': len(lo), 'low_J_med': float(np.median(lo)) if lo else None,
                'low_J_fpr05': float(np.mean(np.array(lo) >= 0.05)) if lo else None,
                'n_high_J': len(hi), 'high_J_med': float(np.median(hi)) if hi else None,
                'high_J_fpr05': float(np.mean(np.array(hi) >= 0.05)) if hi else None,
            }

    print(f"[MMS] {tag} (Bisect): Bg/BL={edr_bis['bg_ratio']:.2f} shear={edr_bis['dB_shear_deg']:.1f}deg "
          f"vA_L={edr_bis['vA_L_kms']:.0f}km/s | EDR: sqQ={edr_bis['sqQ_max']:.3f} Dng={edr_bis['Dng_max']:.3f} "
          f"Aphi={edr_bis['Aphi_max']:.3f} De={edr_bis['De_max_pW']:.0f}pW/m3 ueL_rev={edr_bis['ueL_rev_vAL']:.2f} "
          f"mft_bi={edr_bis['mft_bidir_vAL']:.2f} mft_sign={edr_bis['mft_sign_vAL']:.2f}"
          + (f" div_raw={edr_bis['mft_div_raw_fce']:.3f} div_ion={edr_bis['mft_div_ion_fce']:.3f} sep={sep_info['sep_de']:.1f}de" if div_fce is not None else "")
          + f" | n_bg={len(bg_rows)}")
    if div_fce is not None and bg_rows:
        sp = bg_summary['Jcurl_split']
        print(f"      bg div_ion/fce: med={bg_summary['mft_div_ion_fce']['med']:.3f} FPR(0.05)={bg_summary['mft_div_ion_fce']['fpr']['0.05']:.2f} "
              f"FPR(0.20)={bg_summary['mft_div_ion_fce']['fpr']['0.2']:.2f} | low-|J| n={sp['n_low_J']} FPR05={sp['low_J_fpr05']} | high-|J| n={sp['n_high_J']} FPR05={sp['high_J_fpr05']}")
    return dict(
        tag=tag, t_edr_iso=t_edr_iso, win_half_s=win_half_s,
        mva_evals=evals.tolist(), sep_info=sep_info,
        edr_mva=edr_mva, edr_bis=edr_bis,
        n_bg_windows=len(bg_rows), bg_summary=bg_summary,
    )


def main():
    unit_test_agyrotropy()
    events = [
        ("20161209_bg5", ".tmp/pc004845/mms/20161209_bg5", "2016-12-09T09:03:54.3", 1.0, True),
        ("20150908_bg3", ".tmp/pc004845/mms/20150908_bg3", "2015-09-08T11:00:24.6", 1.5, True),
        ("20151208_bg1", ".tmp/pc004845/mms/20151208_bg1", "2015-12-08T11:20:43.4", 1.0, False),
        ("20151016_bg0", ".tmp/pc004845/mms/20151016_bg0", "2015-10-16T13:07:01.0", 1.5, True),
    ]
    out = {}
    for tag, d, tiso, hw, d4 in events:
        if os.path.isdir(d):
            res = analyze_event(tag, d, tiso, win_half_s=hw, use_4sc_div=d4)
            if res:
                out[tag] = res
    out_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "mms_validation.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == '__main__':
    main()
