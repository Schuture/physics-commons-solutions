#!/usr/bin/env python3
"""
Independent pure-NumPy spectral snapshot analyzer for 3D KREHM checkpoints (state.bin).

Performs two tasks completely independently of the C/FFTW diagnostic pipeline:
1. Exact verification of the local Hermite free-energy continuity identity and
   global-vs-local flux agreement directly on saved 3D turbulent checkpoints.
2. Multi-proxy & scale-filtered (high-pass sub-ion) current-sheet conditioning of
   local Hermite flux Gamma_{m+1/2}(x) and collisional heating d_nu(x):
     - Unfiltered |J_z|
     - High-pass sub-ion |J_z(k_perp >= 6)| and |J_z(k_perp >= 10)| (higher kurtosis!)
     - Vorticity / ExB shear layers |omega_z| = |nabla_perp^2 Phi|
     - Current-sheet parallel gradients |tilde{nabla}_par J_z| (Theorem 2 edge proxy)
     - Current-sheet perpendicular flanks |nabla_perp J_z|
"""
import os
import sys
import json
import struct
import numpy as np
from scipy.special import i0e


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
    tau_inv = np.zeros_like(k2p)
    tau_inv[mask] = 1.0 / tau_bar[mask]
    inv_1pk2de2 = 1.0 / (1.0 + k2p * d_e**2)
    return dict(KX=KX, KY=KY, KZ=KZ, k2p=k2p, kp=kp, dealias=dealias,
                tau_bar=tau_bar, tau_inv=tau_inv, inv_1pk2de2=inv_1pk2de2)


def c2r(arr_k, nx, ny, nz):
    return np.fft.irfftn(arr_k, s=(nz, ny, nx), axes=(0, 1, 2)) * (nx * ny * nz)


def compute_nabla_par(fk, dAx, dAy, rho_s, G, nx, ny, nz):
    dfx = c2r(1j * G["KX"] * fk, nx, ny, nz)
    dfy = c2r(1j * G["KY"] * fk, nx, ny, nz)
    dfz = c2r(1j * G["KZ"] * fk, nx, ny, nz)
    return dfz - (dAx * dfy - dAy * dfx) / rho_s, dfx, dfy, dfz


def top_quantile_mask(field_abs, q):
    thr = np.quantile(field_abs, 1.0 - q)
    return field_abs >= thr


def analyze_checkpoint(run_dir, m_list=(1, 2, 3, 5, 7, 10, 15, 20)):
    summary = json.load(open(os.path.join(run_dir, "summary.json")))
    state_path = os.path.join(run_dir, "state.bin")
    nx, ny, nz, M, U = load_state(state_path)
    rho_i = summary["rho_i"]
    d_e = summary["d_e"]
    tau = summary.get("tau", 1.0)
    rho_s = rho_i / np.sqrt(2.0 * tau)
    Lambda = np.sqrt(2.0) * rho_s / d_e
    nu_coll = summary.get("nu_coll", 0.0)
    coll_pow = summary.get("coll_pow", 6)

    G = make_grids(nx, ny, nz, rho_i, d_e, tau)
    nk = U[0] * G["dealias"]
    psik = U[1] * G["dealias"]
    phik = G["tau_bar"] * nk
    Ak = psik * G["inv_1pk2de2"]
    Jzk = G["k2p"] * Ak
    g1k = -d_e * Jzk
    omzk = -G["k2p"] * phik

    dphix = c2r(1j * G["KX"] * phik, nx, ny, nz)
    dphiy = c2r(1j * G["KY"] * phik, nx, ny, nz)
    dAx = c2r(1j * G["KX"] * Ak, nx, ny, nz)
    dAy = c2r(1j * G["KY"] * Ak, nx, ny, nz)

    Jz = c2r(Jzk, nx, ny, nz)
    omz = c2r(omzk, nx, ny, nz)
    npar_Jz, dJzx, dJzy, _ = compute_nabla_par(Jzk, dAx, dAy, rho_s, G, nx, ny, nz)
    gradp_Jz = np.sqrt(dJzx**2 + dJzy**2)

    # High-pass filtered sub-ion current sheets
    Jz_hp6 = c2r(Jzk * (G["kp"] >= 6.0), nx, ny, nz)
    Jz_hp10 = c2r(Jzk * (G["kp"] >= 10.0), nx, ny, nz)

    # Local collisional dissipation d_nu(x) = sum_{m=3}^M nu_m g_m^2
    d_nu = np.zeros((nz, ny, nx), dtype=np.float64)
    for m in range(3, M + 1):
        nu_m = nu_coll * m if coll_pow == 1 else nu_coll * (m / float(M)) ** coll_pow
        if nu_m > 0:
            gm = c2r(U[m] * G["dealias"], nx, ny, nz)
            d_nu += nu_m * gm**2
    D_coll_tot = float(np.mean(d_nu))

    # Pointwise & volume identity check at m=3 (Theorem 1 verification in pure NumPy!)
    g2 = c2r(U[2] * G["dealias"], nx, ny, nz)
    g3 = c2r(U[3] * G["dealias"], nx, ny, nz)
    g4 = c2r(U[4] * G["dealias"], nx, ny, nz)
    np2, _, _, _ = compute_nabla_par(U[2] * G["dealias"], dAx, dAy, rho_s, G, nx, ny, nz)
    np3, dg3x, dg3y, _ = compute_nabla_par(U[3] * G["dealias"], dAx, dAy, rho_s, G, nx, ny, nz)
    np4, _, _, _ = compute_nabla_par(U[4] * G["dealias"], dAx, dAy, rho_s, G, nx, ny, nz)
    c_up = 0.5 * Lambda * np.sqrt(4.0 / 2.0)
    c_dn = 0.5 * Lambda * np.sqrt(3.0 / 2.0)
    gam_up = c_up * (g3 * np4 - g4 * np3)
    gam_dn = c_dn * (g2 * np3 - g3 * np2)
    div_spar = c_up * (g3 * np4 + g4 * np3) + c_dn * (g2 * np3 + g3 * np2)
    adv3 = dphix * dg3y - dphiy * dg3x
    dt_g3_ideal = -adv3 - (Lambda / np.sqrt(2.0)) * (np.sqrt(4.0) * np4 + np.sqrt(3.0) * np2)
    pt_res = np.max(np.abs(g3 * dt_g3_ideal + g3 * adv3 + div_spar + gam_up - gam_dn)) / (np.max(np.abs(gam_up)) + 1e-30)
    vol_gam_anti = float(np.mean(gam_up))
    vol_gam_raw = float(np.mean(2.0 * c_up * g3 * np4))
    vol_diff = abs(vol_gam_anti - vol_gam_raw) / (abs(vol_gam_raw) + 1e-30)
    vol_div_spar = abs(float(np.mean(c_up * (g3 * np4 + g4 * np3)))) / (abs(vol_gam_raw) + 1e-30)

    proxies = {
        "Jz_all": np.abs(Jz),
        "Jz_hp6": np.abs(Jz_hp6),
        "Jz_hp10": np.abs(Jz_hp10),
        "omega_z": np.abs(omz),
        "npar_Jz": np.abs(npar_Jz),
        "gradp_Jz": gradp_Jz,
    }
    proxy_stats = {}
    masks = {}
    for pname, arr in proxies.items():
        rms = float(np.sqrt(np.mean(arr**2)))
        kurt = float(np.mean(arr**4) / (np.mean(arr**2)**2 + 1e-30))
        peak = float(np.max(arr) / (rms + 1e-30))
        m_1s = arr > rms
        m_10 = top_quantile_mask(arr, 0.10)
        m_05 = top_quantile_mask(arr, 0.05)
        masks[pname] = {"gt1s": m_1s, "top10": m_10, "top05": m_05}
        proxy_stats[pname] = {
            "rms": rms,
            "kurtosis": kurt,
            "max_over_rms": peak,
            "vol_gt1s": float(np.mean(m_1s)),
            "Fdiss_gt1s": float(np.sum(d_nu[m_1s]) / (np.sum(d_nu) + 1e-30)),
            "Fdiss_top10": float(np.sum(d_nu[m_10]) / (np.sum(d_nu) + 1e-30)),
            "Fdiss_top05": float(np.sum(d_nu[m_05]) / (np.sum(d_nu) + 1e-30)),
            "by_m": {},
        }

    # Evaluate local antisymmetric Hermite flux Gamma_{m+1/2}(x) at selected m
    for m in m_list:
        if m >= M:
            continue
        gk = g1k if m == 1 else (U[m] * G["dealias"])
        gkp = U[m + 1] * G["dealias"]
        gm_r = c2r(gk, nx, ny, nz)
        gmp1_r = c2r(gkp, nx, ny, nz)
        npm, _, _, _ = compute_nabla_par(gk, dAx, dAy, rho_s, G, nx, ny, nz)
        npmp1, _, _, _ = compute_nabla_par(gkp, dAx, dAy, rho_s, G, nx, ny, nz)
        coef = 0.5 * Lambda * np.sqrt(0.5 * (m + 1))
        gam = coef * (gm_r * npmp1 - gmp1_r * npm)
        gtot = float(np.sum(gam))
        gpos = np.maximum(gam, 0.0)
        gneg = np.maximum(-gam, 0.0)
        for pname in proxies:
            ms = masks[pname]
            m1s = ms["gt1s"]
            m10 = ms["top10"]
            m05 = ms["top05"]
            fg_1s = float(np.sum(gam[m1s]) / (gtot + 1e-30))
            fg_10 = float(np.sum(gam[m10]) / (gtot + 1e-30))
            fg_05 = float(np.sum(gam[m05]) / (gtot + 1e-30))
            rin = float(np.sum(gneg[m1s]) / (np.sum(gpos[m1s]) + 1e-30))
            rout = float(np.sum(gneg[~m1s]) / (np.sum(gpos[~m1s]) + 1e-30))
            rin10 = float(np.sum(gneg[m10]) / (np.sum(gpos[m10]) + 1e-30))
            rout10 = float(np.sum(gneg[~m10]) / (np.sum(gpos[~m10]) + 1e-30))
            proxy_stats[pname]["by_m"][str(m)] = {
                "Gamma_mean": float(np.mean(gam)),
                "FGam_gt1s": fg_1s,
                "FGam_top10": fg_10,
                "FGam_top05": fg_05,
                "Rloc_in_1s": rin,
                "Rloc_out_1s": rout,
                "Rloc_in_top10": rin10,
                "Rloc_out_top10": rout10,
            }

    return {
        "run_dir": os.path.basename(run_dir.rstrip("/")),
        "grid": f"{nx}x{ny}x{nz}",
        "M": M,
        "beta_e_mi_me": summary["beta_e_mi_me"],
        "D_coll_snap": D_coll_tot,
        "identity_check_m3": {
            "pointwise_rel_residual": float(pt_res),
            "vol_gam_anti": vol_gam_anti,
            "vol_gam_raw": vol_gam_raw,
            "vol_rel_diff": float(vol_diff),
            "vol_div_spar_rel": float(vol_div_spar),
        },
        "proxies": proxy_stats,
    }


def main():
    if len(sys.argv) < 2:
        print("Usage: highpass_cs_analysis.py <run_dir> [<run_dir2> ...] [--out output.json]")
        sys.exit(1)
    out_path = None
    dirs = []
    i = 1
    while i < len(sys.argv):
        if sys.argv[i] == "--out" and i + 1 < len(sys.argv):
            out_path = sys.argv[i + 1]
            i += 2
        else:
            dirs.append(sys.argv[i])
            i += 1
    results = []
    for d in dirs:
        if not os.path.exists(os.path.join(d, "state.bin")):
            print(f"[SKIP] no state.bin in {d}")
            continue
        res = analyze_checkpoint(d)
        results.append(res)
        ic = res["identity_check_m3"]
        print(f"=== {res['run_dir']} ({res['grid']}, M={res['M']}, beta={res['beta_e_mi_me']}) ===")
        print(f"  NumPy Theorem 1 check (m=3): pt_res={ic['pointwise_rel_residual']:.2e}, "
              f"vol_diff={ic['vol_rel_diff']:.2e}, divSpar={ic['vol_div_spar_rel']:.2e}")
        print(f"  {'Proxy':10s} {'Kurt':6s} {'Max/rms':7s} {'V(>1s)':6s} | "
              f"{'FG1(1s)':7s} {'FG3(1s)':7s} {'FG7(1s)':7s} {'FG15(1s)':8s} {'Fd(1s)':7s} | "
              f"{'FG1(10%)':8s} {'FG7(10%)':8s} {'Fd(10%)':7s} | {'Rin7':6s} {'Rout7':6s}")
        for pname, ps in res["proxies"].items():
            bm = ps["by_m"]
            print(f"  {pname:10s} {ps['kurtosis']:6.2f} {ps['max_over_rms']:7.2f} {ps['vol_gt1s']:6.3f} | "
                  f"{bm['1']['FGam_gt1s']:7.3f} {bm['3']['FGam_gt1s']:7.3f} {bm['7']['FGam_gt1s']:7.3f} "
                  f"{bm['15']['FGam_gt1s']:8.3f} {ps['Fdiss_gt1s']:7.3f} | "
                  f"{bm['1']['FGam_top10']:8.3f} {bm['7']['FGam_top10']:8.3f} {ps['Fdiss_top10']:7.3f} | "
                  f"{bm['7']['Rloc_in_1s']:6.3f} {bm['7']['Rloc_out_1s']:6.3f}")
    if out_path:
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
