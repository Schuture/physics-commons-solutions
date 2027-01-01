#!/usr/bin/env python3
"""
Structureless (Jointly Gaussian & Phase-Randomized Surrogate) Baseline Analyzer for PC-005922.

Implements three independent structureless baselines on saved 3D KREHM checkpoints (state.bin):
  1. Analytical jointly Gaussian baseline (Theorem 4):
       F_Gam1_Gauss(theta) = erfc(theta/sqrt(2)) + (theta/sqrt(2*pi))*exp(-theta^2/2)
       (55.93% inside |J_z|>J_rms, 15.35% inside |J_z|>2*J_rms, 26.96% in top 10% |J_z|)
  2. Surrogate S2 (common-phase randomization of (J_z, g_m, tilde{nabla}_par g_m)):
       Multiplies all fields at wavevector k by the SAME Hermitian-symmetric random phase
       exp(i*theta_k). Destroys all coherent current sheets (K_Jz -> 3) while preserving
       ALL 2-point auto/cross-spectra, exact mean Gamma_{m+1/2}, and exact mean D_coll
       (verified to <1e-14 by Parseval's theorem).
  3. Surrogate S1 (common-phase randomization of primary state (n, psi, g_2..g_M) before
       evaluating tilde{nabla}_par = d_z - (1/rho_s){A, .}).

Also computes:
  - Excess over baseline Delta_F = F_true - F_surr at both fixed thresholds (theta = 1, 2, 3)
    and equal-volume quantiles (top 1%, 5%, 10%, 20%, 30% of |J_z|).
  - Strictly sub-ion filtered (k_perp * rho_i >= 1) J_z, Gamma_{m+1/2}, and d_nu compared
    against their own phase-randomized surrogate baseline.
  - Linear-factor baseline at m=1: F_lin1 = 0.5*F_E1 + 0.5*V (separates heavy-tailed J_z^2
    amplitude weighting from genuine structural phase-mixing enhancement).
"""
import os
import sys
import json
import struct
import numpy as np
from scipy.special import i0e, erfc, erfcinv


def gauss_vol(th):
    return float(erfc(th / np.sqrt(2.0)))


def gauss_x2(th):
    return float(erfc(th / np.sqrt(2.0)) + np.sqrt(2.0 / np.pi) * th * np.exp(-0.5 * th**2))


def gauss_gam1(th):
    return float(erfc(th / np.sqrt(2.0)) + (th / np.sqrt(2.0 * np.pi)) * np.exp(-0.5 * th**2))


def gauss_gam1_quantile(q):
    th = float(np.sqrt(2.0) * erfcinv(q))
    return gauss_gam1(th)


def load_state(state_path):
    with open(state_path, "rb") as f:
        nx, ny, nz, M = struct.unpack("4i", f.read(16))
        nxk = nx // 2 + 1
        nc = nz * ny * nxk
        data = np.fromfile(f, dtype=np.float64, count=(M + 1) * 2 * nc)
    U = (data[0::2] + 1j * data[1::2]).reshape(M + 1, nz, ny, nxk)
    return nx, ny, nz, M, U


def make_grids(nx, ny, nz, rho_i, d_e, tau=1.0):
    kx = np.arange(nx // 2 + 1, dtype=np.float64)
    ky = np.fft.fftfreq(ny, d=1.0 / ny)
    kz = np.fft.fftfreq(nz, d=1.0 / nz)
    KZ, KY, KX = np.meshgrid(kz, ky, kx, indexing="ij")
    k2p = KX**2 + KY**2
    kp = np.sqrt(k2p)
    kxmax = (nx - 1) // 3
    kymax = (ny - 1) // 3
    kzmax = (nz - 1) // 3
    dealias = (np.abs(KX) <= kxmax) & (np.abs(KY) <= kymax) & (np.abs(KZ) <= kzmax)
    alpha = 0.5 * k2p * rho_i**2
    G0 = i0e(alpha)
    tau_bar = np.zeros_like(k2p)
    mask = k2p > 0
    tau_bar[mask] = tau / (1.0 - G0[mask])
    inv_1pk2de2 = 1.0 / (1.0 + k2p * d_e**2)
    return dict(KX=KX, KY=KY, KZ=KZ, k2p=k2p, kp=kp, dealias=dealias,
                tau_bar=tau_bar, inv_1pk2de2=inv_1pk2de2)


def c2r(arr_k, nx, ny, nz):
    return np.fft.irfftn(arr_k, s=(nz, ny, nx), axes=(0, 1, 2)) * (nx * ny * nz)


def r2c(arr_r):
    nz, ny, nx = arr_r.shape
    return np.fft.rfftn(arr_r, axes=(0, 1, 2)) / (nx * ny * nz)


def random_hermitian_phases(nz, ny, nx, rng):
    nxk = nx // 2 + 1
    theta = rng.uniform(0.0, 2.0 * np.pi, size=(nz, ny, nxk))
    P = np.exp(1j * theta)
    special_ix = [0] + ([nx // 2] if nx % 2 == 0 else [])
    for ix in special_ix:
        for iz in range(nz):
            izn = (nz - iz) % nz
            for iy in range(ny):
                iyn = (ny - iy) % ny
                if (iz, iy) == (izn, iyn):
                    P[iz, iy, ix] = 1.0
                elif (iz, iy) < (izn, iyn):
                    P[izn, iyn, ix] = np.conj(P[iz, iy, ix])
    return P


def compute_npar(fk, dAx, dAy, rho_s, G, nx, ny, nz):
    dfx = c2r(1j * G["KX"] * fk, nx, ny, nz)
    dfy = c2r(1j * G["KY"] * fk, nx, ny, nz)
    dfz = c2r(1j * G["KZ"] * fk, nx, ny, nz)
    return dfz - (dAx * dfy - dAy * dfx) / rho_s


def eval_field_metrics(Jz, gm_dict, npar_dict, d_nu, Lambda, m_list):
    absJ = np.abs(Jz)
    j2_mean = float(np.mean(Jz**2))
    jrms = float(np.sqrt(j2_mean))
    kurt = float(np.mean(Jz**4) / (j2_mean**2 + 1e-30))
    jr = absJ / (jrms + 1e-30)

    masks_th = {th: (jr > th) for th in (1.0, 2.0, 3.0)}
    qs = (0.01, 0.05, 0.10, 0.20, 0.30)
    masks_q = {q: (absJ >= np.quantile(absJ, 1.0 - q)) for q in qs}

    dn_sum = float(np.sum(d_nu)) + 1e-30
    res = {
        "kurt": kurt,
        "max_over_rms": float(np.max(jr)),
        "D_coll_mean": float(np.mean(d_nu)),
        "V_t1": float(np.mean(masks_th[1.0])),
        "V_t2": float(np.mean(masks_th[2.0])),
        "V_t3": float(np.mean(masks_th[3.0])),
        "Fd_t1": float(np.sum(d_nu[masks_th[1.0]]) / dn_sum),
        "Fd_t2": float(np.sum(d_nu[masks_th[2.0]]) / dn_sum),
        "Fd_t3": float(np.sum(d_nu[masks_th[3.0]]) / dn_sum),
        "Fd_q01": float(np.sum(d_nu[masks_q[0.01]]) / dn_sum),
        "Fd_q05": float(np.sum(d_nu[masks_q[0.05]]) / dn_sum),
        "Fd_q10": float(np.sum(d_nu[masks_q[0.10]]) / dn_sum),
        "Fd_q20": float(np.sum(d_nu[masks_q[0.20]]) / dn_sum),
        "Fd_q30": float(np.sum(d_nu[masks_q[0.30]]) / dn_sum),
        "by_m": {},
    }
    for m in m_list:
        if m not in gm_dict or (m + 1) not in gm_dict:
            continue
        coef = 0.5 * Lambda * np.sqrt(0.5 * (m + 1))
        gm, gp = gm_dict[m], gm_dict[m + 1]
        npm, npp = npar_dict[m], npar_dict[m + 1]
        gam = coef * (gm * npp - gp * npm)
        gtot = float(np.sum(gam)) + 1e-30
        em = 0.5 * gm**2
        etot = float(np.sum(em)) + 1e-30
        gpos = np.maximum(gam, 0.0)
        gneg = np.maximum(-gam, 0.0)
        res["by_m"][str(m)] = {
            "Gam_mean": float(np.mean(gam)),
            "FG_t1": float(np.sum(gam[masks_th[1.0]]) / gtot),
            "FG_t2": float(np.sum(gam[masks_th[2.0]]) / gtot),
            "FG_t3": float(np.sum(gam[masks_th[3.0]]) / gtot),
            "FG_q01": float(np.sum(gam[masks_q[0.01]]) / gtot),
            "FG_q05": float(np.sum(gam[masks_q[0.05]]) / gtot),
            "FG_q10": float(np.sum(gam[masks_q[0.10]]) / gtot),
            "FG_q20": float(np.sum(gam[masks_q[0.20]]) / gtot),
            "FG_q30": float(np.sum(gam[masks_q[0.30]]) / gtot),
            "FE_t1": float(np.sum(em[masks_th[1.0]]) / etot),
            "FE_t2": float(np.sum(em[masks_th[2.0]]) / etot),
            "FE_q10": float(np.sum(em[masks_q[0.10]]) / etot),
            "Rloc_in1": float(np.sum(gneg[masks_th[1.0]]) / (np.sum(gpos[masks_th[1.0]]) + 1e-30)),
            "Rloc_out1": float(np.sum(gneg[~masks_th[1.0]]) / (np.sum(gpos[~masks_th[1.0]]) + 1e-30)),
            "Rloc_in_q10": float(np.sum(gneg[masks_q[0.10]]) / (np.sum(gpos[masks_q[0.10]]) + 1e-30)),
            "Rloc_out_q10": float(np.sum(gneg[~masks_q[0.10]]) / (np.sum(gpos[~masks_q[0.10]]) + 1e-30)),
        }
    return res


def avg_metrics(lst):
    out = {}
    for k in lst[0]:
        if k == "by_m":
            out["by_m"] = {}
            for ms in lst[0]["by_m"]:
                out["by_m"][ms] = {
                    kk: float(np.mean([x["by_m"][ms][kk] for x in lst]))
                    for kk in lst[0]["by_m"][ms]
                }
        else:
            out[k] = float(np.mean([x[k] for x in lst]))
    return out


def analyze_checkpoint_surrogates(run_dir, n_surr=8, seed=12345, m_list=(1, 2, 3, 5, 7, 10, 15, 20), do_subion=True):
    summary = json.load(open(os.path.join(run_dir, "summary.json")))
    nx, ny, nz, M, U = load_state(os.path.join(run_dir, "state.bin"))
    rho_i = summary["rho_i"]
    d_e = summary["d_e"]
    tau = summary.get("tau", 1.0)
    rho_s = rho_i / np.sqrt(2.0 * tau)
    Lambda = np.sqrt(2.0) * rho_s / d_e
    nu_coll = summary.get("nu_coll", 0.0)
    coll_pow = summary.get("coll_pow", 6)
    G = make_grids(nx, ny, nz, rho_i, d_e, tau)

    m_valid = [m for m in m_list if m < M]
    m_needed = sorted(set(m_valid + [m + 1 for m in m_valid]))

    psik = U[1] * G["dealias"]
    Ak = psik * G["inv_1pk2de2"]
    Jzk = G["k2p"] * Ak
    g1k = -d_e * Jzk
    dAx = c2r(1j * G["KX"] * Ak, nx, ny, nz)
    dAy = c2r(1j * G["KY"] * Ak, nx, ny, nz)
    Jz = c2r(Jzk, nx, ny, nz)

    gm_k, gm_r, npar_r, npar_k = {}, {}, {}, {}
    for m in m_needed:
        gk = g1k if m == 1 else (U[m] * G["dealias"])
        gm_k[m] = gk
        gm_r[m] = c2r(gk, nx, ny, nz)
        npar_r[m] = compute_npar(gk, dAx, dAy, rho_s, G, nx, ny, nz)
        npar_k[m] = r2c(npar_r[m])

    d_nu = np.zeros((nz, ny, nx), dtype=np.float64)
    diss_ms = []
    for m in range(3, M + 1):
        nu_m = nu_coll * m if coll_pow == 1 else nu_coll * (m / float(M)) ** coll_pow
        if nu_m > 0:
            diss_ms.append((m, nu_m))
            gmr = gm_r[m] if m in gm_r else c2r(U[m] * G["dealias"], nx, ny, nz)
            d_nu += nu_m * gmr**2

    true_res = eval_field_metrics(Jz, gm_r, npar_r, d_nu, Lambda, m_valid)

    # Surrogates S2 and S1
    rng = np.random.default_rng(seed)
    s2_list, s1_list = [], []
    max_parseval_err_gam = 0.0
    max_parseval_err_d = 0.0
    for _ in range(n_surr):
        P = random_hermitian_phases(nz, ny, nx, rng)
        Jz_s = c2r(Jzk * P, nx, ny, nz)
        gm_s = {m: c2r(gm_k[m] * P, nx, ny, nz) for m in m_needed}
        np_s2 = {m: c2r(npar_k[m] * P, nx, ny, nz) for m in m_needed}
        d_nu_s = np.zeros((nz, ny, nx), dtype=np.float64)
        for m, nu_m in diss_ms:
            gmr_s = gm_s[m] if m in gm_s else c2r((U[m] * G["dealias"]) * P, nx, ny, nz)
            d_nu_s += nu_m * gmr_s**2
        r2 = eval_field_metrics(Jz_s, gm_s, np_s2, d_nu_s, Lambda, m_valid)
        s2_list.append(r2)
        max_parseval_err_d = max(max_parseval_err_d, abs(r2["D_coll_mean"] - true_res["D_coll_mean"]) / (abs(true_res["D_coll_mean"]) + 1e-30))
        for m in m_valid:
            ms = str(m)
            err = abs(r2["by_m"][ms]["Gam_mean"] - true_res["by_m"][ms]["Gam_mean"]) / (abs(true_res["by_m"][ms]["Gam_mean"]) + 1e-30)
            max_parseval_err_gam = max(max_parseval_err_gam, err)

        dAx_s = c2r(1j * G["KX"] * Ak * P, nx, ny, nz)
        dAy_s = c2r(1j * G["KY"] * Ak * P, nx, ny, nz)
        np_s1 = {m: compute_npar(gm_k[m] * P, dAx_s, dAy_s, rho_s, G, nx, ny, nz) for m in m_needed}
        s1_list.append(eval_field_metrics(Jz_s, gm_s, np_s1, d_nu_s, Lambda, m_valid))

    s2_avg = avg_metrics(s2_list)
    s1_avg = avg_metrics(s1_list)

    out = {
        "run_dir": os.path.basename(run_dir.rstrip("/")),
        "grid": f"{nx}x{ny}x{nz}",
        "M": M,
        "rho_i": rho_i,
        "d_e": d_e,
        "beta_e_mi_me": summary["beta_e_mi_me"],
        "n_surr": n_surr,
        "parseval_rel_err_Gamma": float(max_parseval_err_gam),
        "parseval_rel_err_Dcoll": float(max_parseval_err_d),
        "true": true_res,
        "surrogate_S2": s2_avg,
        "surrogate_S1": s1_avg,
    }

    # Sub-ion filtered (k_perp * rho_i >= 1) conditioning + surrogate (for trans-ion runs where k_f*rho_i < 1)
    sub_mask = (G["kp"] * rho_i >= 1.0) & G["dealias"]
    if do_subion and np.any(sub_mask) and np.any((G["kp"] * rho_i < 1.0) & (G["kp"] > 0)):
        Jzk_sub = Jzk * sub_mask
        Jz_sub = c2r(Jzk_sub, nx, ny, nz)
        # Conditioning BOTH full flux and strictly sub-ion flux (g_m^{sub}, nabla_par^{sub}) on |J_z^{sub}|
        gm_k_sub = {m: gm_k[m] * sub_mask for m in m_needed}
        gm_r_sub = {m: c2r(gm_k_sub[m], nx, ny, nz) for m in m_needed}
        npar_r_sub = {m: compute_npar(gm_k_sub[m], dAx, dAy, rho_s, G, nx, ny, nz) for m in m_needed}
        npar_k_sub = {m: r2c(npar_r_sub[m]) for m in m_needed}
        d_nu_sub = np.zeros((nz, ny, nx), dtype=np.float64)
        for m, nu_m in diss_ms:
            gmr_s = gm_r_sub[m] if m in gm_r_sub else c2r(U[m] * sub_mask, nx, ny, nz)
            d_nu_sub += nu_m * gmr_s**2

        sub_true = eval_field_metrics(Jz_sub, gm_r_sub, npar_r_sub, d_nu_sub, Lambda, m_valid)
        sub_s2_list = []
        for _ in range(n_surr):
            P = random_hermitian_phases(nz, ny, nx, rng)
            Jz_ss = c2r(Jzk_sub * P, nx, ny, nz)
            gm_ss = {m: c2r(gm_k_sub[m] * P, nx, ny, nz) for m in m_needed}
            np_ss = {m: c2r(npar_k_sub[m] * P, nx, ny, nz) for m in m_needed}
            d_nu_ss = np.zeros((nz, ny, nx), dtype=np.float64)
            for m, nu_m in diss_ms:
                gmr_ss = gm_ss[m] if m in gm_ss else c2r((U[m] * sub_mask) * P, nx, ny, nz)
                d_nu_ss += nu_m * gmr_ss**2
            sub_s2_list.append(eval_field_metrics(Jz_ss, gm_ss, np_ss, d_nu_ss, Lambda, m_valid))
        out["subion_only"] = {
            "kperp_min_subion": float(1.0 / rho_i),
            "true": sub_true,
            "surrogate_S2": avg_metrics(sub_s2_list),
        }

    return out


def print_summary(res):
    t, s2 = res["true"], res["surrogate_S2"]
    print(f"\n=== {res['run_dir']} ({res['grid']}, M={res['M']}, beta={res['beta_e_mi_me']}, rho_i={res['rho_i']}, d_e={res['d_e']}) ===")
    print(f"  Parseval invariance check: max_err_Gamma={res['parseval_rel_err_Gamma']:.2e}, max_err_Dcoll={res['parseval_rel_err_Dcoll']:.2e}")
    print(f"  Kurtosis K_Jz: True={t['kurt']:.2f} (max/rms={t['max_over_rms']:.2f}) | Surr S2={s2['kurt']:.2f}")
    print(f"  Vol(>1s, >2s, >3s): True=({t['V_t1']:.3f}, {t['V_t2']:.3f}, {t['V_t3']:.4f}) | S2=({s2['V_t1']:.3f}, {s2['V_t2']:.3f}, {s2['V_t3']:.4f})")
    print(f"  Heating Fd: top10% True={t['Fd_q10']:.3f} vs S2={s2['Fd_q10']:.3f} (excess={t['Fd_q10']-s2['Fd_q10']:+.4f}) | "
          f">2s True={t['Fd_t2']:.3f} vs S2={s2['Fd_t2']:.3f} (excess={t['Fd_t2']-s2['Fd_t2']:+.4f})")
    print(f"  {'m':>3s} | {'FG_t1':>6s} {'S2_t1':>6s} {'d_t1':>7s} | {'FG_t2':>6s} {'S2_t2':>6s} {'d_t2':>7s} | {'FG_q10':>6s} {'S2_q10':>6s} {'d_q10':>7s} | {'Rin10':>6s} {'Rout10':>6s}")
    for ms, tm in t["by_m"].items():
        sm = s2["by_m"][ms]
        print(f"  {int(ms):3d} | {tm['FG_t1']:6.3f} {sm['FG_t1']:6.3f} {tm['FG_t1']-sm['FG_t1']:+7.4f} | "
              f"{tm['FG_t2']:6.3f} {sm['FG_t2']:6.3f} {tm['FG_t2']-sm['FG_t2']:+7.4f} | "
              f"{tm['FG_q10']:6.3f} {sm['FG_q10']:6.3f} {tm['FG_q10']-sm['FG_q10']:+7.4f} | "
              f"{tm['Rloc_in_q10']:6.3f} {tm['Rloc_out_q10']:6.3f}")
    if "1" in t["by_m"]:
        m1 = t["by_m"]["1"]
        lin_t1 = 0.5 * m1["FE_t1"] + 0.5 * t["V_t1"]
        lin_t2 = 0.5 * m1["FE_t2"] + 0.5 * t["V_t2"]
        lin_q10 = 0.5 * m1["FE_q10"] + 0.5 * 0.10
        print(f"  [m=1 linear-J^2-factor check 0.5*F_E1+0.5*V]: t1 True={m1['FG_t1']:.3f} vs Lin={lin_t1:.3f} ({m1['FG_t1']-lin_t1:+.4f}) | "
              f"t2 True={m1['FG_t2']:.3f} vs Lin={lin_t2:.3f} ({m1['FG_t2']-lin_t2:+.4f}) | "
              f"q10 True={m1['FG_q10']:.3f} vs Lin={lin_q10:.3f} ({m1['FG_q10']-lin_q10:+.4f})")
    if "subion_only" in res:
        st, ss = res["subion_only"]["true"], res["subion_only"]["surrogate_S2"]
        print(f"  [SUB-ION ONLY k_perp*rho_i >= 1 (k_perp >= {res['subion_only']['kperp_min_subion']:.1f})]")
        print(f"    K_Jz_sub: True={st['kurt']:.2f} (max/rms={st['max_over_rms']:.2f}) | S2={ss['kurt']:.2f}")
        print(f"    Sub-ion Heating Fd(top10%): True={st['Fd_q10']:.3f} vs S2={ss['Fd_q10']:.3f} (excess={st['Fd_q10']-ss['Fd_q10']:+.4f}) | "
              f">2s True={st['Fd_t2']:.3f} vs S2={ss['Fd_t2']:.3f} (excess={st['Fd_t2']-ss['Fd_t2']:+.4f})")
        for ms in ("1", "3", "7"):
            if ms in st["by_m"]:
                tm, sm = st["by_m"][ms], ss["by_m"][ms]
                print(f"    Sub-ion m={int(ms):2d}: q10 True={tm['FG_q10']:.3f} vs S2={sm['FG_q10']:.3f} (excess={tm['FG_q10']-sm['FG_q10']:+.4f}) | "
                      f">2s True={tm['FG_t2']:.3f} vs S2={sm['FG_t2']:.3f} (excess={tm['FG_t2']-sm['FG_t2']:+.4f})")


def main():
    if len(sys.argv) < 2:
        print("Usage: surrogate_baseline.py <run_dir> [...] [--n_surr 8] [--out out.json]")
        sys.exit(1)
    dirs = []
    out_path = None
    n_surr = 8
    i = 1
    while i < len(sys.argv):
        if sys.argv[i] == "--out" and i + 1 < len(sys.argv):
            out_path = sys.argv[i + 1]
            i += 2
        elif sys.argv[i] == "--n_surr" and i + 1 < len(sys.argv):
            n_surr = int(sys.argv[i + 1])
            i += 2
        else:
            dirs.append(sys.argv[i])
            i += 1
    results = []
    for d in dirs:
        if not os.path.exists(os.path.join(d, "state.bin")):
            print(f"[SKIP] no state.bin in {d}")
            continue
        res = analyze_checkpoint_surrogates(d, n_surr=n_surr)
        print_summary(res)
        results.append(res)
    if out_path:
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
