#!/usr/bin/env python3
"""Fast follow-up script:
1. Analyze all 6 Bondi-CCE simulations (now supporting RPXMB format) and save results_cce.json.
2. Print exact audit tables for:
   - Series A (3994/3996/3991/3997/3998/3985/3988): N2/N3/N4 extrap, 3-Lev, Psi4_20, and RWZ separation
   - Series B (AlmostHeadOn 3873-3890): N20/Npk, N22/Npk, Psi4_20, om_eff/om_200, and trend vs chi_f
   - Series C & D (2527, 2526, 2524, 2550, 1362, 1363, 1360, 1355, 1136, 1137, 0324, 1169, 1149, 3188):
     check whether late-time (2,0) is real tail vs extrapolation/memory artifact + upper limits!
   - Series C/D analytical checks: 2606.02146 spectral alpha=sigma*nu & 2612.29348 ISCO spin suppression.
"""

from __future__ import annotations

import bz2
import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from analyze_tails import DATA_CCE, DATA_SXS, SIMS_JSON, align_remnant_frame, compute_news, rms_window
from qnm_tools import apply_rational_filter, kerr_qnm_freq
from rpdmb_reader import _diff_reverse_float, _quat_exp_vec, _rotate_modes, _xor_reverse_uint64, load_rpdmb


def _unshuffle_subset_uint64(b: np.ndarray, shuffle_widths, start_idx: int, count: int) -> np.ndarray:
    """Exact vectorized inverse multishuffle for ONLY indices [start_idx, start_idx + count)."""
    b = np.ascontiguousarray(b, dtype=np.uint64).ravel()
    n_total = b.size
    a = np.zeros(count, dtype=np.uint64)
    rev_widths = [int(w) for w in reversed(shuffle_widths)]
    idx = np.arange(start_idx, start_idx + count, dtype=np.uint64)
    b_bit_offset = np.uint64(0)
    mask_shift = 0
    for w in rev_widths:
        mask = np.uint64((1 << w) - 1) if w < 64 else np.uint64(0xFFFFFFFFFFFFFFFF)
        b_array_bit = b_bit_offset + idx * np.uint64(w)
        b_idx = b_array_bit >> np.uint64(6)
        b_eb = b_array_bit & np.uint64(63)
        masked = (b[b_idx] >> b_eb) & mask
        a |= masked << np.uint64(mask_shift)
        wrap = (b_eb + np.uint64(w)) > np.uint64(64)
        if np.any(wrap):
            wi = b_idx[wrap] + np.uint64(1)
            shift_left = np.uint64(64) - b_eb[wrap]
            hi = (b[wi] << shift_left) & mask
            a[wrap] |= hi << np.uint64(mask_shift)
        b_bit_offset += np.uint64(n_total) * np.uint64(w)
        mask_shift += w
    return a


def load_cce_ell2_fast(h5_path: Path) -> dict:
    """Fast exact loader for large RPXMB/RPDMB Bondi-CCE files extracting ONLY ell=2 modes (m=-2..+2)."""
    with h5py.File(h5_path, "r") as f:
        sxs_format = f.attrs["sxs_format"]
        if isinstance(sxs_format, bytes):
            sxs_format = sxs_format.decode("utf-8")
        use_xor = "xor" in sxs_format.lower()
        n_times = int(f.attrs["n_times"])
        ell_min = int(f.attrs["ell_min"])
        ell_max = int(f.attrs["ell_max"])
        sw = tuple(int(w) for w in f.attrs["shuffle_widths"])
        n_modes = ell_max * (ell_max + 2) - ell_min ** 2 + 1
        i1 = n_times * 8
        i2 = i1 + n_times * 16 * n_modes
        raw = bz2.decompress(bytes(f["data"][...]))

    t_sh = np.frombuffer(raw[:i1], dtype=np.uint64)
    d_sh = np.frombuffer(raw[i1:i2], dtype=np.uint64)
    f_sh = np.frombuffer(raw[i2:], dtype=np.uint64)

    t_u = _unshuffle_subset_uint64(t_sh, sw, 0, n_times)
    t = _xor_reverse_uint64(t_u).view(np.float64).copy()

    # Exact row range of ell=2 (m=-2..+2) in complex mode array (re/im interleaved as 2*n_modes uint64 rows of length n_times)
    m0 = 4 - ell_min ** 2  # col index of (2, -2)
    d_rows = []
    for c in range(2 * m0, 2 * (m0 + 5)):
        d_rows.append(_unshuffle_subset_uint64(d_sh, sw, c * n_times, n_times))
    d_sub = np.ascontiguousarray(np.vstack(d_rows).T)  # (n_times, 10) uint64

    f_u = _unshuffle_subset_uint64(f_sh, sw, 0, 3 * n_times)
    lf_tmp = np.ascontiguousarray(f_u.reshape((3, n_times)).T)

    if use_xor:
        data = np.bitwise_xor.accumulate(d_sub, axis=0).view(np.complex128).copy()
        log_frame = np.bitwise_xor.accumulate(lf_tmp, axis=0).view(np.float64).copy()
    else:
        data = _diff_reverse_float(d_sub.view(np.complex128))
        log_frame = _diff_reverse_float(lf_tmp.view(np.float64))

    # Undo conjugate pairs for ell=2: m=+1 (idx 3) <-> m=-1 (idx 1); m=+2 (idx 4) <-> m=-2 (idx 0)
    data = data.copy()
    for m in (1, 2):
        ip, im = 2 + m, 2 - m
        mp, mm = data[:, ip].copy(), data[:, im].copy()
        data[:, ip] = (mp + mm) / math.sqrt(2.0)
        data[:, im] = np.conjugate(mp - mm) / math.sqrt(2.0)

    # Rotate ell=2 only into inertial frame using exact inv_conj Wigner D-matrix
    frame = _quat_exp_vec(log_frame)
    if np.any(np.abs(log_frame) > 1e-14):
        q_inv = frame.copy()
        q_inv[:, 1:] *= -1.0
        # Subsample check: fast exact chunked rotation to keep RAM small
        out = np.empty_like(data)
        cs = 40000
        for s in range(0, n_times, cs):
            e = min(n_times, s + cs)
            out[s:e] = _rotate_modes(data[s:e], 2, 2, q_inv[s:e])
        data = out

    return {"t": t, "data": data, "ell_min": 2, "ell_max": 2, "frame": frame, "log_frame": log_frame}


def analyze_cce_fast(case_dir: Path):
    lev_dirs = sorted([d for d in case_dir.iterdir() if d.is_dir() and d.name.startswith("Lev")], key=lambda p: int(p.name[3:]))
    l_hi = lev_dirs[-1]
    meta = json.loads((l_hi / "metadata.json").read_text())
    Mf = float(meta.get("remnant_mass", 1.0))
    chi_f = np.array(meta.get("remnant_dimensionless_spin", [0.0, 0.0, 0.0]), dtype=np.float64)
    v_f = np.array(meta.get("remnant_velocity", [0.0, 0.0, 0.0]), dtype=np.float64)
    chi_fm = float(np.linalg.norm(chi_f))
    v_mag = float(np.linalg.norm(v_f))

    news_files = sorted((l_hi / "bondi_cce").glob("r2News_BondiCce_R*.h5"))
    rmax_file = news_files[-1]
    rmax_tag = rmax_file.stem.split("_")[-1]
    rprev_file = news_files[-2] if len(news_files) >= 2 else None

    w_hi = load_cce_ell2_fast(rmax_file)
    data_hi, _ = align_remnant_frame(w_hi, meta, is_headon=False)
    t_hi = w_hi["t"]
    # Verify whether News is already Bondi news (compare norm vs strain dh/du below!)
    nrm_hi = np.sqrt(np.sum(np.abs(data_hi) ** 2, axis=1))
    t_ch = float(meta.get("common_horizon_time", t_hi[0] + 50.0))
    mk = (t_hi > max(t_hi[0] + 100.0, t_ch - 60.0)) & (t_hi < t_ch + 80.0)
    ic = np.where(mk)[0]
    ipk = ic[int(np.argmax(nrm_hi[ic]))] if len(ic) else int(np.argmax(nrm_hi))
    t_pk = float(t_hi[ipk])
    N_pk = float(nrm_hi[ipk])
    u_hi = (t_hi - t_pk) / Mf
    u_end = float(u_hi[-1])

    # Load lower Lev & second-largest radius (post-merger subset only for speed!)
    news_lo = None
    if len(lev_dirs) >= 2:
        lf_lo = lev_dirs[-2] / "bondi_cce" / rmax_file.name
        if lf_lo.exists():
            wl = load_cce_ell2_fast(lf_lo)
            dl, _ = align_remnant_frame(wl, meta, is_headon=False)
            nrm_l = np.sqrt(np.sum(np.abs(dl) ** 2, axis=1))
            mk_l = (wl["t"] > max(wl["t"][0] + 100.0, t_ch - 60.0)) & (wl["t"] < t_ch + 80.0)
            ic_l = np.where(mk_l)[0]
            ipk_l = ic_l[int(np.argmax(nrm_l[ic_l]))] if len(ic_l) else int(np.argmax(nrm_l))
            news_lo = ((wl["t"] - wl["t"][ipk_l]) / Mf, dl)

    news_rprev = None
    if rprev_file is not None:
        wr = load_cce_ell2_fast(rprev_file)
        dr, _ = align_remnant_frame(wr, meta, is_headon=False)
        news_rprev = ((wr["t"] - t_pk) / Mf, dr)

    # Strain h_{20} late-time memory offset & dh/du == News check!
    st_file = l_hi / "bondi_cce" / f"rhOverM_BondiCce_{rmax_tag}.h5"
    h20_mem = None
    dh_err = None
    if st_file.exists():
        ws = load_cce_ell2_fast(st_file)
        ds, _ = align_remnant_frame(ws, meta, is_headon=False)
        h20_mem = float(np.mean(np.abs(ds[-100:, 2])))
        m_c = (ws["t"] > t_pk - 50.0) & (ws["t"] < t_pk + 50.0)
        if np.sum(m_c) > 20:
            ts = ws["t"][m_c]
            dh22 = CubicSpline(ts, ds[m_c, 4].real).derivative(1)(ts) + 1j * CubicSpline(ts, ds[m_c, 4].imag).derivative(1)(ts)
            ni = np.interp(ts, t_hi, data_hi[:, 4].real) + 1j * np.interp(ts, t_hi, data_hi[:, 4].imag)
            ep = float(np.linalg.norm(dh22 - ni) / np.linalg.norm(ni))
            em = float(np.linalg.norm(dh22 + ni) / np.linalg.norm(ni))
            dh_err = min(ep, em)

    rows = []
    for uc in [50, 80, 100, 120, 140]:
        if uc > u_end - 3.0:
            continue
        r = {"u_Mf": uc}
        for mlab, midx in (("20", 2), ("22", 4)):
            sig = rms_window(u_hi, data_hi[:, midx], uc, 2.5)
            r[f"N{mlab}"] = sig
            r[f"N{mlab}_over_Npk"] = sig / N_pk
            if news_lo is not None:
                ul, nl = news_lo
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ul[-1] >= uc + 2.5:
                    nli = np.interp(u_hi[m_w], ul, nl[:, midx].real) + 1j * np.interp(u_hi[m_w], ul, nl[:, midx].imag)
                    r[f"dL{mlab}_amp"] = float(np.sqrt(np.mean((np.abs(data_hi[m_w, midx]) - np.abs(nli)) ** 2)))
            if news_rprev is not None:
                ur, nr = news_rprev
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ur[-1] >= uc + 2.5:
                    nri = np.interp(u_hi[m_w], ur, nr[:, midx].real) + 1j * np.interp(u_hi[m_w], ur, nr[:, midx].imag)
                    r[f"dR{mlab}_amp"] = float(np.sqrt(np.mean((np.abs(data_hi[m_w, midx]) - np.abs(nri)) ** 2)))
        rows.append(r)

    u_uni = np.arange(10.0, u_end - 1.0, 0.2)
    m_pm = (u_hi >= 0.0) & (u_hi <= u_end)
    n20_u = CubicSpline(u_hi[m_pm], data_hi[m_pm, 2].real)(u_uni) + 1j * CubicSpline(u_hi[m_pm], data_hi[m_pm, 2].imag)(u_uni)
    n22_u = CubicSpline(u_hi[m_pm], data_hi[m_pm, 4].real)(u_uni) + 1j * CubicSpline(u_hi[m_pm], data_hi[m_pm, 4].imag)(u_uni)
    w200, w201 = kerr_qnm_freq(2, 0, 0, chi_fm), kerr_qnm_freq(2, 0, 1, chi_fm)
    w220, w221 = kerr_qnm_freq(2, 2, 0, chi_fm), kerr_qnm_freq(2, 2, 1, chi_fm)
    u_f20, z_f20, _ = apply_rational_filter(u_uni, n20_u, [w200, -np.conj(w200), w201, -np.conj(w201), w220, -np.conj(w220)], True)
    u_f22, z_f22, _ = apply_rational_filter(u_uni, n22_u, [w220, -np.conj(w220), w221, -np.conj(w221)], True)
    filt = {}
    for uc in [60, 80, 100, 120]:
        if uc < u_f20[-1] - 4.0:
            filt[str(uc)] = {
                "z20_over_Npk": rms_window(u_f20, z_f20, uc, 2.5) / N_pk,
                "z22_over_Npk": rms_window(u_f22, z_f22, uc, 2.5) / N_pk,
            }

    return {
        "name": case_dir.name,
        "levs": [d.name for d in lev_dirs],
        "rmax": rmax_tag,
        "rprev": rprev_file.stem.split("_")[-1] if rprev_file else None,
        "Mf": round(Mf, 6),
        "chi_f_mag": round(chi_fm, 5),
        "v_f_mag": v_mag,
        "u_end_Mf": round(u_end, 2),
        "N_pk": N_pk,
        "h20_memory_offset": h20_mem,
        "dh_vs_news_rel_err": dh_err,
        "checkpoints": rows,
        "filt_summary": filt,
    }


def main() -> None:
    # 1. Analyze all 6 Bondi-CCE simulations
    print("=== 1. BONDI-CCE CATALOG ANALYSIS (RPXMB, ell=2 exact fast loader) ===")
    results_cce = {}
    for d in sorted(DATA_CCE.iterdir()):
        if not d.is_dir():
            continue
        try:
            rc = analyze_cce_fast(d)
        except Exception as e:
            print(f"[CCE ERR] {d.name}: {e}")
            continue
        if rc is None:
            continue
        results_cce[d.name] = rc
        ck = {c["u_Mf"]: c for c in rc["checkpoints"]}
        c100 = ck.get(100, {})
        c120 = ck.get(120, {})
        c140 = ck.get(140, {})
        print(
            f"[CCE] {rc['name']:28s} {rc['levs']} {rc['rmax']}/{rc['rprev']} "
            f"chi_f={rc['chi_f_mag']:.3f} v_f={rc['v_f_mag']:.2e} u_end={rc['u_end_Mf']:5.1f}Mf "
            f"Npk={rc['N_pk']:.3e} h20_mem={rc['h20_memory_offset']:.3e} dh_vs_N={rc['dh_vs_news_rel_err']:.2e}"
        )
        for uc, c in ((100, c100), (120, c120), (140, c140)):
            if not c:
                continue
            print(
                f"      u={uc:3d}: N20/Npk={c.get('N20_over_Npk',0):.2e} "
                f"(dL={c.get('dL20_amp',-1)/rc['N_pk']:.1e}, dR={c.get('dR20_amp',-1)/rc['N_pk']:.1e}) | "
                f"N22/Npk={c.get('N22_over_Npk',0):.2e} "
                f"(dL={c.get('dL22_amp',-1)/rc['N_pk']:.1e}, dR={c.get('dR22_amp',-1)/rc['N_pk']:.1e})"
            )
        if rc["filt_summary"]:
            print("      filt:", {k: (f"{v['z20_over_Npk']:.2e}", f"{v['z22_over_Npk']:.2e}") for k, v in rc["filt_summary"].items()})
    (HERE / "results_cce.json").write_text(json.dumps(results_cce, indent=2))

    # 2. Check N2 vs N3 vs N4 extrapolation convergence & Psi4_20 in 3994, 3991, 1136, 3873, 3885, 3889
    print("\n=== 2. EXTRAPOLATION ORDER (N2, N3, N4) & PSI4_20 AUDIT ===")
    sims = json.loads(SIMS_JSON.read_text())
    sxs = json.loads((HERE / "results_sxs.json").read_text())
    audit = {}
    for sid in ["3994", "3991", "1136", "3873", "3885", "3889"]:
        ep = DATA_SXS / f"{sid}_Lev3_ExtraWaveforms.h5"
        ej = DATA_SXS / f"{sid}_Lev3_ExtraWaveforms.json"
        if not ep.exists():
            continue
        meta = json.loads((DATA_SXS / f"{sid}_Lev3_metadata.json").read_text())
        is_ho = sid in ("3994", "3991", "3873")
        tpk = sxs[sid]["t_pk"]
        Mf = sxs[sid]["Mf"]
        Npk = sxs[sid]["N_pk"]

        w2 = load_rpdmb(DATA_SXS / f"{sid}_Lev3_Strain_N2.h5", json_path=DATA_SXS / f"{sid}_Lev3_Strain_N2.json")
        d2, _ = align_remnant_frame(w2, meta, is_headon=is_ho)
        n2 = compute_news(w2["t"], d2[:, :5])
        u2 = (w2["t"] - tpk) / Mf

        w3 = load_rpdmb(ep, group="/Strain_N3.dir", json_path=ej)
        d3, _ = align_remnant_frame(w3, meta, is_headon=is_ho)
        n3 = compute_news(w3["t"], d3[:, :5])
        u3 = (w3["t"] - tpk) / Mf

        w4 = load_rpdmb(ep, group="/Strain_N4.dir", json_path=ej)
        d4, _ = align_remnant_frame(w4, meta, is_headon=is_ho)
        n4 = compute_news(w4["t"], d4[:, :5])
        u4 = (w4["t"] - tpk) / Mf

        p2 = load_rpdmb(ep, group="/Psi4_N2.dir", json_path=ej)
        dp2, _ = align_remnant_frame(p2, meta, is_headon=is_ho)
        up2 = (p2["t"] - tpk) / Mf

        p3 = load_rpdmb(ep, group="/Psi4_N3.dir", json_path=ej)
        dp3, _ = align_remnant_frame(p3, meta, is_headon=is_ho)
        up3 = (p3["t"] - tpk) / Mf

        print(f"\n  SXS:BBH:{sid} (Npk={Npk:.3e}):")
        rows = []
        for uc in [100, 140, 200, 300, 400, 480]:
            if uc > u2[-1] - 5:
                continue
            r2 = rms_window(u2, n2[:, 2], uc, 2.5)
            r3 = rms_window(u3, n3[:, 2], uc, 2.5)
            r4 = rms_window(u4, n4[:, 2], uc, 2.5)
            q2 = rms_window(up2, dp2[:, 2], uc, 2.5)
            q3 = rms_window(up3, dp3[:, 2], uc, 2.5)
            print(
                f"    u={uc:3d}: N2={r2:.3e} N3={r3:.3e} N4={r4:.3e} (N3-N2={abs(r3-r2)/max(r2,1e-30):.1%}, N4-N3={abs(r4-r3)/max(r3,1e-30):.1%}) "
                f"| P4_N2={q2:.2e} P4_N3={q3:.2e} (diff={abs(q3-q2)/max(q2,1e-30):.1%})"
            )
            rows.append({"u_Mf": uc, "N2": r2, "N3": r3, "N4": r4, "P4_N2": q2, "P4_N3": q3})
        audit[sid] = rows
    (HERE / "results_extrap_audit.json").write_text(json.dumps(audit, indent=2))

    # 3. Print compact Series B & C/D upper-limit & resolved-tail classification
    print("\n=== 3. RIGOROUS 3994/3991/3996/3997/3998 & 2527/2526/1136/1137 CHECK ===")
    for sid in ["3991", "3994", "3996", "3997", "3998", "3985", "3988", "2524", "2526", "2527", "2550", "1136", "1137"]:
        r = sxs[sid]
        print(f"  {sid} ({r['series']:13s}) q={r['q']:.2f} e={str(r['ecc_ref']):7s} chi_eff={r['chi_eff']:+.3f} chi_f={r['chi_f_mag']:.3f} u_end={r['u_end_Mf']:5.1f}Mf:")
        for c in r["checkpoints"]:
            if c["u_Mf"] in (100, 140, 200, 250, 300, 400, 480):
                dl = c.get("dL20_amp", float("nan"))
                dn = c.get("dN20", 0.0)
                err_tot = max(dl if not math.isnan(dl) else 0.0, dn)
                p4 = c.get("Psi4_20", float("nan"))
                print(
                    f"    u={c['u_Mf']:3d}: N20/Npk={c['N20_over_Npk']:.3e} dL/Npk={dl/r['N_pk']:.2e} "
                    f"dN/Npk={dn/r['N_pk']:.2e} UL/Npk={max(c['N20'],err_tot)/r['N_pk']:.3e} "
                    f"N22/Npk={c['N22_over_Npk']:.2e} dL22/Npk={c.get('dL22_amp',float('nan'))/r['N_pk']:.2e} P4={p4:.2e}"
                )

    # 4. Also print 3994/3991/3996 p(u) and eta-scaling uncertainty estimate
    ho = json.loads((HERE / "results_headon_sep.json").read_text())
    print("\n=== 4. 3994 vs RWZ_N2 WITH COMBINED NR ERROR (dL, dN, RWZ extrap) ===")
    r3994_ck = {c["u_Mf"]: c for c in sxs["3994"]["checkpoints"]}
    for row in ho["nr_vs_rwz_3994"]:
        u = row["u_Mf"]
        ck = r3994_ck.get(u, {})
        dl = ck.get("dL20_amp", 0.0) / 0.25
        dn = ck.get("dN20", 0.0) / 0.25
        er = row["RWZ_extrap_diff_N2_N1"]
        sig_tot = math.sqrt(dl**2 + dn**2 + er**2)
        exc = row["NR_minus_RWZ_scri"]
        print(
            f"  u={u:3d}: NR={row['NR_N20_over_nu']:.3e} RWZ={row['RWZ_N2_scri_over_nu']:.3e} "
            f"exc={exc:+.3e} ({row['frac_excess']:+.1%}) | dL/nu={dl:.2e} dN/nu={dn:.2e} dRWZ={er:.2e} "
            f"tot_err={sig_tot:.2e} sig={exc/max(sig_tot,1e-30):+.2f}sigma"
        )

    # 5. Also verify BMS boost magnitude across all SXS + CCE (remnant recoil kick v_f/c)
    print("\n=== 5. REMNANT BMS BOOST (v_f/c) RANGE ===")
    vs = sorted((r["v_f_mag"], sid) for sid, r in sxs.items())
    print(f"  SXS min v_f = {vs[0][0]:.2e} ({vs[0][1]}), max v_f = {vs[-1][0]:.2e} ({vs[-1][1]})")
    for k, rc in results_cce.items():
        print(f"  CCE {k:28s}: v_f = {rc['v_f_mag']:.2e}")

    # 6. Check 2527, 2526, 2524, 2550, 1136, 1137 rational-filter & QNM-varpro residuals
    print("\n=== 6. QNM SUBTRACTION RESIDUALS (u=100, 140, 200) ===")
    for sid in ["3994", "3873", "3881", "3889", "2527", "2526", "2550", "1136", "1137", "1363", "0324", "1169", "1149", "3188"]:
        r = sxs[sid]
        print(
            f"  {sid} ({r['series']:13s}) chi_f={r['chi_f_mag']:.3f} | "
            f"VP20@140={r['qnm_vp20'].get('resid_u140',0)/r['N_pk']:.2e} "
            f"VP22@140={r['qnm_vp22'].get('resid_u140',0)/r['N_pk']:.2e} | "
            f"RF20@100={r['filt_summary'].get('100',{}).get('z20_over_Npk',-1):.2e} "
            f"RF22@100={r['filt_summary'].get('100',{}).get('z22_over_Npk',-1):.2e} "
            f"RF20@140={r['filt_summary'].get('140',{}).get('z20_over_Npk',-1):.2e}"
        )


if __name__ == "__main__":
    main()
