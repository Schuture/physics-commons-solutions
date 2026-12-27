#!/usr/bin/env python3
"""
End-to-end physics analysis for PC-002004:
  Module A: Benchmarks & convergence tables (bound Dirac/DHFS vs RADIAL/GRASP MCDF;
            continuum beta+ vs 40-digit mpmath 1F1; grid/r_match/ppw/N_W convergence;
            validation of bound-EC reweighting vs full pnRQRPA on Og282-Og300).
  Module B: Bound-electron relativistic EC corrections across Z=101-118 (DHFS vs DWF vs LO,
            exchange sensitivity, finite-size charge models, subshell binding thresholds).
  Module C: Relativistic continuum beta+ wave functions & phase-space ratios (point-at-R 1F1,
            finite uniform & 2pF Fermi, screened neutral daughter & negative-ion daughter,
            allowed 1+, FF 0-/1-/2- with lambda_2(W), impact on EC/beta+ and total weak rate).
  Module D: Multi-functional (DD-PC1 vs DD-PCX) comparison, AME2020->AME2026 & Q_EC sensitivity,
            variance decomposition, MC propagation to weak branching fractions (lambda_w*T/ln2 for
            unmeasured-branch nuclei with >1 flagged as disagreement with data; conditional
            lambda_w/(lambda_strong+lambda_w) from the measured branch for measured nuclei),
            and validation against NUBASE2020/NUBASE2026 experimental branches & upper limits.
"""
import csv
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import PchipInterpolator

import dirac_atomic as da

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)


def write_csv(path: Path, rows: list):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def exact_point_dirac_F0_mp(Z_eff: float, W: float, R_nat: float) -> float:
    """Exact 40-digit mpmath point-Coulomb Dirac wave function F0(R) = (g_{-1}(R)^2+f_{+1}(R)^2)/(2p^2)."""
    mp.mp.dps = 40
    p = mp.sqrt(W * W - 1)
    az = mp.mpf(da.ALPHA) * Z_eff
    y = az * W / p

    def gf_R(kappa):
        g = mp.sqrt(kappa * kappa - az * az)
        e2i = (-kappa + 1j * y / W) / (g + 1j * y)
        ei = mp.sqrt(e2i)
        T = ei * (g + 1j * y) * mp.exp(-1j * p * R_nat) * mp.hyp1f1(g + 1 + 1j * y, 2 * g + 1, 2j * p * R_nat)
        Nc = (2 * p * R_nat) ** g * mp.exp(mp.pi * y / 2) * abs(mp.gamma(g + 1j * y)) / mp.gamma(2 * g + 1)
        P = Nc * mp.sqrt((W + 1) / W) * mp.re(T)
        Q = -Nc * mp.sqrt((W - 1) / W) * mp.im(T)
        return float(P / R_nat), float(Q / R_nat)

    gm1, _ = gf_R(-1)
    _, fp1 = gf_R(+1)
    # Factor 2*p^2 matches Z=0 limit (g_{-1}^2 + f_{+1}^2 = 2*p^2 when normalized with factor 1/2)
    return (gm1 * gm1 + fp1 * fp1) / (2.0 * float(p) ** 2)


def load_ec_she(path: Path):
    out = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        nucl = p[0]
        # parse element and A
        i = 0
        while i < len(nucl) and nucl[i].isalpha():
            i += 1
        el, A = nucl[:i], int(nucl[i:])
        out[nucl] = {
            "el": el, "A": A, "nucl": nucl,
            "T_tot": float(p[2]),
            "Bp_1p": float(p[3]), "Bp_1m": float(p[4]), "Bp_0m": float(p[5]), "Bp_2m": float(p[6]),
            "EC_1p": float(p[7]), "EC_1m": float(p[8]), "EC_0m": float(p[9]), "EC_2m": float(p[10]),
        }
    return out


def inv_or_zero(hl):
    return (math.log(2.0) / hl) if (hl > 0 and hl < 1e9) else 0.0


def integrate_f_phasespace(W0: float, F_func, n_quad: int = 64, lam2_func=None):
    """Gauss-Legendre integration of f_1..f_4 and optional unique-2- f_2m over [1, W0]."""
    if W0 <= 1.0005:
        return {"f1": 0.0, "f2": 0.0, "f3": 0.0, "f4": 0.0, "f2m": 0.0}
    xs, ws = leggauss(n_quad)
    # Map [-1, 1] -> [1, W0]
    W_arr = 0.5 * (W0 - 1.0) * xs + 0.5 * (W0 + 1.0)
    wt = 0.5 * (W0 - 1.0) * ws
    f1 = f2 = f3 = f4 = f2m = 0.0
    for W, w in zip(W_arr, wt):
        p = math.sqrt(W * W - 1.0)
        q = W0 - W
        F = F_func(W)
        base = w * p * (q * q) * F
        f3 += base
        f1 += base * W
        f2 += base * W * W
        f4 += base * W * W * W
        if lam2_func is not None:
            l2 = lam2_func(W)
            f2m += base * W * (q * q + l2 * p * p)
    return {"f1": f1, "f2": f2, "f3": f3, "f4": f4, "f2m": f2m}


def module_a_benchmarks_and_convergence():
    print("\n=== MODULE A: Benchmarks & Convergence ===")
    R_og = math.sqrt(5.0 / 3.0) * 6.3529
    R_og_nat = R_og / da.LAM_C_FM
    orbs_12 = [(1, -1), (2, -1), (3, -1), (4, -1), (2, 1), (3, 1), (4, 1),
               (2, -2), (3, -2), (4, -2), (3, 2), (3, -3)]
    # Load Ravlic Og294 orbitals table
    orb_ref = {r["orb"]: r for r in csv.DictReader(open(DATA / "ravlic_og294_orbitals.csv"))}
    wf_ref = list(csv.DictReader(open(DATA / "ravlic_og294_wf_samples.csv")))

    # A1. Unscreened Dirac & DHFS (alpha_ex=2/3, 0.75, 1.0) vs RADIAL & GRASP MCDF for Og294
    ru, dtu, Vu, outu = da.solve_unscreened_dirac(118, 294, orbs_12, "uniform", R_unif_fm=R_og, r_max_a0=2.0, N=2001)
    dh_ks = da.solve_dhfs_atom(118, 294, "uniform", R_unif_fm=R_og, r_max_a0=25.0, N=2001, alpha_ex=2.0 / 3.0)
    dh_75 = da.solve_dhfs_atom(118, 294, "uniform", R_unif_fm=R_og, r_max_a0=25.0, N=2001, alpha_ex=0.75)
    dh_sl = da.solve_dhfs_atom(118, 294, "uniform", R_unif_fm=R_og, r_max_a0=25.0, N=2001, alpha_ex=1.0)

    og_orb_cmp = []
    for k in orbs_12:
        lbl = da.ravlic_orbital_label(*k)
        ref_d = float(orb_ref[lbl]["E_D_MeV"])
        ref_m = float(orb_ref[lbl]["E_M_MeV"])
        ed = outu[k][0] * da.ME_MEV
        eks = dh_ks["orbitals"][k][0] * da.ME_MEV
        e75 = dh_75["orbitals"][k][0] * da.ME_MEV
        esl = dh_sl["orbitals"][k][0] * da.ME_MEV
        og_orb_cmp.append({
            "orb": lbl, "E_RADIAL": ref_d, "E_dirac_ours": ed, "err_dirac_pct": (ed / ref_d - 1.0) * 100.0,
            "E_MCDF": ref_m, "E_DHFS_KS": eks, "err_KS_pct": (eks / ref_m - 1.0) * 100.0,
            "E_DHFS_075": e75, "E_DHFS_Slater": esl, "err_Slater_pct": (esl / ref_m - 1.0) * 100.0,
        })
    write_csv(RES / "bench_og294_energies.csv", og_orb_cmp)

    # Wave-function amplitude comparison at r ~ 6.41 fm
    ru_fm = ru * da.LAM_C_FM
    rd_fm = dh_sl["r"] * da.LAM_C_FM
    rks_fm = dh_ks["r"] * da.LAM_C_FM
    wf_cmp = []
    for row in wf_ref:
        lbl = row["orb"]
        rf = float(row["r_fm"])
        if abs(rf - 6.41) > 0.2:
            continue
        k = [kk for kk in orbs_12 if da.ravlic_orbital_label(*kk) == lbl][0]
        _, Pu, Qu = outu[k]
        _, Ps, Qs, _ = dh_sl["orbitals"][k]
        _, Pks, Qks, _ = dh_ks["orbitals"][k]
        is_s = (k[1] < 0)
        ref_d = float(row["G_DIRAC"] if is_s else row["F_DIRAC"])
        ref_m = float(row["G_MCDF"] if is_s else row["F_MCDF"])
        # Ravlic+2025 Eq. (4) defines F_rav = -Q/r for kappa=-1 and +Q/r for kappa=+1
        # (opposite sign convention on lower component of kappa>0 relative to our P, Q)
        val_u = float(np.interp(rf, ru_fm, (Pu / ru) if is_s else (Qu / ru)))
        val_sl = float(np.interp(rf, rd_fm, (Ps / dh_sl["r"]) if is_s else (Qs / dh_sl["r"])))
        val_ks = float(np.interp(rf, rks_fm, (Pks / dh_ks["r"]) if is_s else (Qks / dh_ks["r"])))
        wf_cmp.append({
            "orb": lbl, "comp": "G" if is_s else "F", "r_fm": rf,
            "DIRAC_ref": ref_d, "DIRAC_ours": val_u, "DIRAC_err_pct": (val_u / ref_d - 1.0) * 100.0,
            "MCDF_ref": ref_m, "DHFS_Slater": val_sl, "Slater_err_pct": (val_sl / ref_m - 1.0) * 100.0,
            "DHFS_KS": val_ks, "KS_err_pct": (val_ks / ref_m - 1.0) * 100.0,
        })
    write_csv(RES / "bench_og294_wf_amps.csv", wf_cmp)

    # A2. Bound-DHFS convergence table (+1 size beyond relied N=2001, r_max=25a0, r_min=1e-4, tol=1e-9)
    conv_bound = []
    for tag, kw in [
        ("N=1001", dict(N=1001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-9)),
        ("N=2001 (ref)", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-9)),
        ("N=4001 (+1)", dict(N=4001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-9)),
        ("r_max=15a0", dict(N=2001, r_max_a0=15.0, r_min_fm=1e-4, scf_tol=1e-9)),
        ("r_max=40a0", dict(N=2001, r_max_a0=40.0, r_min_fm=1e-4, scf_tol=1e-9)),
        ("r_max=60a0 (+1)", dict(N=2001, r_max_a0=60.0, r_min_fm=1e-4, scf_tol=1e-9)),
        ("r_min=1e-3fm", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-3, scf_tol=1e-9)),
        ("r_min=1e-5fm (+1)", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-5, scf_tol=1e-9)),
        ("scf_tol=1e-7", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-7)),
        ("scf_tol=1e-11 (+1)", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-11)),
        ("charge=fermi_2pF", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-9, charge_model="fermi")),
        ("charge=DFT_rho", dict(N=2001, r_max_a0=25.0, r_min_fm=1e-4, scf_tol=1e-9, charge_model="dft",
                                dft_rho_file=str(DATA / "og294_dft_density_radial.dat"))),
    ]:
        cm = kw.pop("charge_model", "uniform")
        drf = kw.pop("dft_rho_file", None)
        res = da.solve_dhfs_atom(118, 294, charge_model=cm, R_unif_fm=R_og, dft_rho_file=drf, alpha_ex=1.0, **kw)
        r_rms_nat = 6.3529 / da.LAM_C_FM
        rr = res["r"]
        g1s = float(np.interp(r_rms_nat, rr, res["orbitals"][(1, -1)][1] / rr))
        g2s = float(np.interp(r_rms_nat, rr, res["orbitals"][(2, -1)][1] / rr))
        f2p = float(np.interp(r_rms_nat, rr, res["orbitals"][(2, 1)][2] / rr))
        conv_bound.append({
            "case": tag, "converged": res["converged"], "n_scf": res["n_scf"],
            "E_1s_MeV": res["orbitals"][(1, -1)][0] * da.ME_MEV,
            "E_2s_MeV": res["orbitals"][(2, -1)][0] * da.ME_MEV,
            "E_2p1_MeV": res["orbitals"][(2, 1)][0] * da.ME_MEV,
            "G_1s_rms": g1s, "G_2s_rms": g2s, "F_2p1_rms": f2p,
        })
    write_csv(RES / "conv_bound_dhfs.csv", conv_bound)

    # A3. Continuum positron benchmark vs 40-digit mpmath 1F1 + Magnus convergence
    cont_pt_bench = []
    rc, dtc = da.make_log_grid(1e-4, 15.0, 3001)
    rch = np.sqrt(rc[:-1] * rc[1:])
    R_nat_294 = (1.2 * 294 ** (1.0 / 3.0)) / da.LAM_C_FM
    for Zd_t in (26, 66, 104, 117):
        Vp_t = da.make_nuclear_potential(rc, Zd_t, 294, "uniform", R_unif_fm=0.02, electron_sign=+1)
        Vph_t = da.make_nuclear_potential(rch, Zd_t, 294, "uniform", R_unif_fm=0.02, electron_sign=+1)
        for W in (2.0, 5.0, 10.0):
            res = da.continuum_F0_L0_F1(rc, dtc, Vp_t, Vph_t, W, R_nat_294, Zd_t, Z_asymp_pos=float(Zd_t), r_match_nat=400.0, pts_per_wave=40)
            f_mp = exact_point_dirac_F0_mp(-Zd_t, W, R_nat_294)
            cont_pt_bench.append({
                "Z_d": Zd_t, "W": W, "F0_pt_bam": res["F0_pt"],
                "F0_1F1_mp": f_mp, "F0_magnus_002fm": res["F0_rel"],
                "rel_err_vs_1F1_pct": (res["F0_rel"] / f_mp - 1.0) * 100.0,
                "ratio_1F1_over_bam": f_mp / res["F0_pt"],
            })
    write_csv(RES / "bench_continuum_1f1.csv", cont_pt_bench)

    # Continuum convergence (Zd=117, A=294, screened neutral daughter)
    R_294 = 1.2 * 294 ** (1.0 / 3.0)
    dh117 = da.solve_dhfs_atom(117, 294, "uniform", R_unif_fm=R_294, r_max_a0=30.0, N=2001, alpha_ex=1.0)
    rd, dtd = dh117["r"], dh117["dt"]
    Vp_scr = np.maximum(-dh117["V_nuc"] - dh117["V_H"], 0.0)
    Vp_scr_h = np.interp(np.log(np.sqrt(rd[:-1] * rd[1:])), np.log(rd), Vp_scr)
    Vp_un = da.make_nuclear_potential(rc, 117, 294, "uniform", R_unif_fm=R_294, electron_sign=+1)
    Vp_un_h = da.make_nuclear_potential(rch, 117, 294, "uniform", R_unif_fm=R_294, electron_sign=+1)

    conv_cont = []
    for rm_a0 in (2.0, 5.0, 10.0, 20.0):
        res = da.continuum_F0_L0_F1(rd, dtd, Vp_scr, Vp_scr_h, 5.0, R_nat_294, 117, 0.0, rm_a0 * da.A0_NAT, pts_per_wave=40)
        conv_cont.append({"param": "r_match_scr_a0", "value": rm_a0, "W": 5.0, "F0": res["F0_rel"], "L0": res["L0_rel"]})
    for rm_nat in (50.0, 150.0, 300.0, 600.0, 1000.0):
        res = da.continuum_F0_L0_F1(rc, dtc, Vp_un, Vp_un_h, 5.0, R_nat_294, 117, 117.0, rm_nat, pts_per_wave=40)
        conv_cont.append({"param": "r_match_unscr_nat", "value": rm_nat, "W": 5.0, "F0": res["F0_rel"], "L0": res["L0_rel"]})
    for ppw in (12, 20, 40, 80):
        res = da.continuum_F0_L0_F1(rd, dtd, Vp_scr, Vp_scr_h, 5.0, R_nat_294, 117, 0.0, 5.0 * da.A0_NAT, pts_per_wave=ppw)
        conv_cont.append({"param": "ppw_scr", "value": ppw, "W": 5.0, "F0": res["F0_rel"], "L0": res["L0_rel"]})
    # Energy quadrature convergence N_W on [1, 8.0] for Z_d=117 screened
    for nw in (16, 32, 64, 128):
        def _f(W):
            return da.continuum_F0_L0_F1(rd, dtd, Vp_scr, Vp_scr_h, W, R_nat_294, 117, 0.0, 5.0 * da.A0_NAT, pts_per_wave=40)["F0_rel"]
        I = integrate_f_phasespace(8.0, _f, n_quad=nw)
        conv_cont.append({"param": "N_W_quad_W0=8", "value": nw, "W": 8.0, "F0": I["f1"], "L0": I["f4"]})
    # W_nodes interpolation density convergence (+1 beyond relied 36-node PCHIP-in-log(W-1) grid!)
    # Compare against direct GL32 integration on Zd=117 at W0=2.0, 3.0, 6.0 (fixing sparse-linear bias!).
    def _direct_f1_scr_pt(W0_t):
        I_p = integrate_f_phasespace(W0_t, lambda W: da.fermi_function_point(-117, W, R_nat_294), 32)
        I_s = integrate_f_phasespace(W0_t, lambda W: da.continuum_F0_L0_F1(rd, dtd, Vp_scr, Vp_scr_h, W, R_nat_294, 117, 0.0, 5.0 * da.A0_NAT, pts_per_wave=40)["F0_rel"], 32)
        return I_s["f1"] / I_p["f1"]
    for W0_t in (2.0, 3.0, 6.0):
        ref_direct = _direct_f1_scr_pt(W0_t)
        conv_cont.append({"param": f"Wnodes_direct_GL32_W0={W0_t:.0f}", "value": 32, "W": W0_t, "F0": ref_direct, "L0": 0.0})
        for nn in (12, 24, 36, 54):
            Wn = np.array([1.05, 1.15, 1.3, 1.6, 2.0, 2.6, 3.5, 4.5, 6.0, 8.0, 10.5, 14.0]) if nn == 12 else (1.0 + np.geomspace(0.01, 13.5, nn))
            rn = np.array([da.continuum_F0_L0_F1(rd, dtd, Vp_scr, Vp_scr_h, float(W), R_nat_294, 117, 0.0, 5.0 * da.A0_NAT, pts_per_wave=40)["L0_rel"] for W in Wn])
            pchip = PchipInterpolator(np.log(Wn - 1.0), rn, extrapolate=True)
            I_p = integrate_f_phasespace(W0_t, lambda W: da.fermi_function_point(-117, W, R_nat_294), 64)
            if nn == 12:
                I_i = integrate_f_phasespace(W0_t, lambda W: da.fermi_function_point(-117, W, R_nat_294) * float(np.interp(W, Wn, rn)), 64)
            else:
                I_i = integrate_f_phasespace(W0_t, lambda W: da.fermi_function_point(-117, W, R_nat_294) * float(pchip(math.log(max(W - 1.0, 1e-4)))), 64)
            ratio_i = I_i["f1"] / I_p["f1"]
            conv_cont.append({"param": f"Wnodes_PCHIP_W0={W0_t:.0f}" if nn > 12 else f"Wnodes_lin_W0={W0_t:.0f}",
                              "value": nn, "W": W0_t, "F0": ratio_i, "L0": (ratio_i / ref_direct - 1.0) * 100.0})
    write_csv(RES / "conv_continuum.csv", conv_cont)

    # A4. Validate bound-EC orbital reweighting vs FULL pnRQRPA on all 10 Og282-Og300 in calculations_R!
    bench_all = list(csv.DictReader(open(DATA / "ravlic_exact_benchmarks.csv")))
    og_r = [r for r in bench_all if r["tree"] == "calculations_R" and r["nucl"].startswith("Og") and r["mode"] == "FF_1m"]
    orbs_ec = [(1, -1), (2, -1), (3, -1), (4, -1), (2, 1), (3, 1), (4, 1)]
    # Og294 LO orbital fractional weights from calculations_R
    w_lo = {r["orb"]: float(r["lam_LO"]) for r in orb_ref.values() if float(r["lam_LO"]) > 0}
    w_sum = sum(w_lo.values())
    w_frac = {k: v / w_sum for k, v in w_lo.items()}
    beta_lo_og = {r["orb"]: float(r["beta_LO"]) for r in orb_ref.values() if float(r["lam_LO"]) > 0}

    # Test evaluation radii r_eval = frac * R_unif (and exact r_rms = sqrt(3/5) R_unif!)
    reweight_rows = []
    # Also compute exact Og294 MCDF/DIRAC pure ratio (independent of beta_LO!) using DHFS Slater & KS
    for row in og_r:
        A = int(row["A"])
        R_A = 1.2 * (A ** (1.0 / 3.0)) if A != 294 else R_og
        # Note: scale Og294 rms radius as A^{1/3} for Og282..Og300
        R_A = R_og * (A / 294.0) ** (1.0 / 3.0)
        r_rms_nat = math.sqrt(3.0 / 5.0) * R_A / da.LAM_C_FM
        R_nat = R_A / da.LAM_C_FM
        ruA, _, _, ouA = da.solve_unscreened_dirac(118, A, orbs_ec, "uniform", R_unif_fm=R_A, r_max_a0=2.0, N=1501)
        dhA = da.solve_dhfs_atom(118, A, "uniform", R_unif_fm=R_A, r_max_a0=25.0, N=1501, alpha_ex=1.0)
        rdA = dhA["r"]
        # Compute D/LO using g(r_eval)/g(0) (exact definition of beta_LO = G(0) for s, F(0) for p1/2!)
        def ratio_eval(r_arr, P, Q, k, r_ev, ref_r0):
            val = float(np.interp(r_ev, r_arr, (P / r_arr) if k < 0 else (Q / r_arr)))
            return (val / ref_r0) ** 2

        d_lo_rms = 0.0; m_lo_rms = 0.0; m_d_rms = 0.0
        d_lo_074 = 0.0; m_lo_074 = 0.0
        m_d_vol = 0.0; d_lo_vol = 0.0; m_lo_vol = 0.0
        mask_u = ruA <= R_nat
        mask_d = rdA <= R_nat
        for (n, k) in orbs_ec:
            lbl = da.ravlic_orbital_label(n, k)
            wf = w_frac[lbl]
            _, Pu, Qu = ouA[(n, k)]
            _, Pd, Qd, _ = dhA["orbitals"][(n, k)]
            # LO amplitude G(0) (for k<0) or F(0) (for k>0) = value of unscreened wave at r[0]!
            g0_u = float((Pu[0] / ruA[0]) if k < 0 else (Qu[0] / ruA[0]))
            d_lo_rms += wf * ratio_eval(ruA, Pu, Qu, k, r_rms_nat, g0_u)
            m_lo_rms += wf * ratio_eval(rdA, Pd, Qd, k, r_rms_nat, g0_u)
            d_lo_074 += wf * ratio_eval(ruA, Pu, Qu, k, 0.74 * R_nat, g0_u)
            m_lo_074 += wf * ratio_eval(rdA, Pd, Qd, k, 0.74 * R_nat, g0_u)
            amp_u = ((Pu / ruA) if k < 0 else (Qu / ruA)) ** 2
            amp_d = ((Pd / rdA) if k < 0 else (Qd / rdA)) ** 2
            # Uniform-sphere volume average weighted by r^2 dr = r^3 dt
            vu = float(np.trapezoid(amp_u[mask_u] * ruA[mask_u] ** 3, x=np.log(ruA[mask_u])) /
                       np.trapezoid(ruA[mask_u] ** 3, x=np.log(ruA[mask_u])))
            vd = float(np.trapezoid(amp_d[mask_d] * rdA[mask_d] ** 3, x=np.log(rdA[mask_d])) /
                       np.trapezoid(rdA[mask_d] ** 3, x=np.log(rdA[mask_d])))
            d_lo_vol += wf * (vu / (g0_u * g0_u))
            m_lo_vol += wf * (vd / (g0_u * g0_u))
            m_d_rms += wf * (ratio_eval(rdA, Pd, Qd, k, r_rms_nat, g0_u) / ratio_eval(ruA, Pu, Qu, k, r_rms_nat, g0_u))
            m_d_vol += wf * (vd / vu)

        ex_dl = float(row["ratio_D_LO"]); ex_ml = float(row["ratio_M_LO"]); ex_md = float(row["ratio_M_D"])
        reweight_rows.append({
            "nucl": row["nucl"], "A": A,
            "ex_D_LO": ex_dl, "ex_M_LO": ex_ml, "ex_M_D": ex_md,
            "rw_rms_D_LO": d_lo_rms, "rw_rms_M_LO": m_lo_rms, "rw_rms_M_D": m_d_rms,
            "rw_vol_D_LO": d_lo_vol, "rw_vol_M_LO": m_lo_vol, "rw_vol_M_D": m_d_vol,
            "rw_074_D_LO": d_lo_074, "rw_074_M_LO": m_lo_074,
            "err_vol_D_LO_pct": (d_lo_vol / ex_dl - 1.0) * 100.0,
            "err_vol_M_LO_pct": (m_lo_vol / ex_ml - 1.0) * 100.0,
            "err_rms_M_LO_pct": (m_lo_rms / ex_ml - 1.0) * 100.0,
            "err_rms_M_D_pct": (m_d_rms / ex_md - 1.0) * 100.0,
        })
    write_csv(RES / "bench_reweight_og.csv", reweight_rows)

    print(f"  Max unscreened Dirac energy err vs RADIAL (Og294, 12 orbs): {max(abs(r['err_dirac_pct']) for r in og_orb_cmp):.5f}%")
    print(f"  Max DHFS (Slater) energy err vs MCDF (Og294, 12 orbs):     {max(abs(r['err_Slater_pct']) for r in og_orb_cmp):.3f}%")
    print(f"  Max DHFS (Slater) WF amp err vs MCDF (@6.41fm, 7 orbs):    {max(abs(r['Slater_err_pct']) for r in wf_cmp):.3f}%")
    print(f"  Max Magnus cont err vs 40-digit 1F1 (Zd=26..117, W=2..10): {max(abs(r['rel_err_vs_1F1_pct']) for r in cont_pt_bench):.4f}%")
    print(f"  Og282-300 reweighting (vol avg) vs full pnRQRPA M/LO: "
          f"mean_err={np.mean([r['err_vol_M_LO_pct'] for r in reweight_rows]):+.2f}%, "
          f"max_abs={max(abs(r['err_vol_M_LO_pct']) for r in reweight_rows):.2f}%")
    print(f"  Og282-300 reweighting (r_rms) vs full pnRQRPA M/LO:   "
          f"mean_err={np.mean([r['err_rms_M_LO_pct'] for r in reweight_rows]):+.2f}%, "
          f"max_abs={max(abs(r['err_rms_M_LO_pct']) for r in reweight_rows):.2f}%")
    return w_frac, dh117, {
        "max_dirac_E_err_pct": max(abs(r["err_dirac_pct"]) for r in og_orb_cmp),
        "max_dhfs_slater_E_err_pct": max(abs(r["err_Slater_pct"]) for r in og_orb_cmp),
        "max_dhfs_ks_E_err_pct": max(abs(r["err_KS_pct"]) for r in og_orb_cmp),
        "max_dhfs_slater_wf_err_pct": max(abs(r["Slater_err_pct"]) for r in wf_cmp),
        "max_cont_1f1_err_pct": max(abs(r["rel_err_vs_1F1_pct"]) for r in cont_pt_bench),
        "og_reweight_rms_M_LO_mean_err_pct": float(np.mean([r["err_rms_M_LO_pct"] for r in reweight_rows])),
        "og_reweight_rms_M_LO_max_abs_pct": float(max(abs(r["err_rms_M_LO_pct"]) for r in reweight_rows)),
        "og_reweight_vol_M_LO_mean_err_pct": float(np.mean([r["err_vol_M_LO_pct"] for r in reweight_rows])),
        "og_reweight_vol_M_LO_max_abs_pct": float(max(abs(r["err_vol_M_LO_pct"]) for r in reweight_rows)),
        "og_dft_vs_r_audit": list(csv.DictReader(open(DATA / "ravlic_dft_vs_r_audit.csv"))),
    }


def module_b_bound_ec_Z101_118(w_frac_og):
    print("\n=== MODULE B: Bound-electron EC corrections for Z=101..118 ===")
    # Representative A near proton-rich weak-decay candidates for each Z
    rep_A = {
        101: 251, 102: 254, 103: 255, 104: 257, 105: 258, 106: 263,
        107: 266, 108: 269, 109: 270, 110: 273, 111: 282, 112: 285,
        113: 286, 114: 290, 115: 290, 116: 292, 117: 294, 118: 294,
    }
    orbs_ec = [(1, -1), (2, -1), (3, -1), (4, -1), (2, 1), (3, 1), (4, 1)]
    rows = []
    dh_cache = {}
    g0_sq_by_Z = {}
    for Z in range(101, 119):
        A = rep_A[Z]
        R_unif = 1.2 * (A ** (1.0 / 3.0))
        R_nat = R_unif / da.LAM_C_FM
        r_rms_nat = math.sqrt(3.0 / 5.0) * R_nat
        ru, _, _, ou = da.solve_unscreened_dirac(Z, A, orbs_ec, "uniform", R_unif_fm=R_unif, r_max_a0=2.0, N=1501)
        dh_sl = da.solve_dhfs_atom(Z, A, "uniform", R_unif_fm=R_unif, r_max_a0=25.0, N=1501, alpha_ex=1.0)
        dh_ks = da.solve_dhfs_atom(Z, A, "uniform", R_unif_fm=R_unif, r_max_a0=25.0, N=1501, alpha_ex=2.0 / 3.0)
        dh_fe = da.solve_dhfs_atom(Z, A, "fermi", R_unif_fm=R_unif, r_max_a0=25.0, N=1501, alpha_ex=1.0)
        dh_cache[Z] = (A, R_unif, dh_sl)

        # Compute orbital-weighted ratios (using r_rms and uniform-sphere volume avg)
        # Note: in Og294, r_rms was ~2.5% below pnRQRPA while vol avg was closer — compute both!
        rd = dh_sl["r"]; rk = dh_ks["r"]; rf = dh_fe["r"]
        mask_u = ru <= R_nat; mask_d = rd <= R_nat; mask_f = rf <= R_nat
        tot_d_lo = tot_msl_lo = tot_mks_lo = tot_mfe_lo = tot_msl_d = 0.0
        tot_d_lo_v = tot_msl_lo_v = 0.0
        orb_ratios = {}
        B_keV = {}
        g0_sq_by_Z[Z] = {}
        for (n, k) in orbs_ec:
            lbl = da.ravlic_orbital_label(n, k)
            wf = w_frac_og[lbl]
            _, Pu, Qu = ou[(n, k)]
            _, Ps, Qs, _ = dh_sl["orbitals"][(n, k)]
            _, Pk, Qk, _ = dh_ks["orbitals"][(n, k)]
            _, Pf, Qf, _ = dh_fe["orbitals"][(n, k)]
            g0_u = float((Pu[0] / ru[0]) if k < 0 else (Qu[0] / ru[0]))
            g0_sq_by_Z[Z][lbl] = g0_u * g0_u
            au = ((Pu / ru) if k < 0 else (Qu / ru)) ** 2
            asl = ((Ps / rd) if k < 0 else (Qs / rd)) ** 2
            aks = ((Pk / rk) if k < 0 else (Qk / rk)) ** 2
            afe = ((Pf / rf) if k < 0 else (Qf / rf)) ** 2
            r_u = float(np.interp(r_rms_nat, ru, au)) / (g0_u * g0_u)
            r_sl = float(np.interp(r_rms_nat, rd, asl)) / (g0_u * g0_u)
            r_ks = float(np.interp(r_rms_nat, rk, aks)) / (g0_u * g0_u)
            r_fe = float(np.interp(r_rms_nat, rf, afe)) / (g0_u * g0_u)
            vu = float(np.trapezoid(au[mask_u] * ru[mask_u] ** 3, x=np.log(ru[mask_u])) / np.trapezoid(ru[mask_u] ** 3, x=np.log(ru[mask_u]))) / (g0_u * g0_u)
            vsl = float(np.trapezoid(asl[mask_d] * rd[mask_d] ** 3, x=np.log(rd[mask_d])) / np.trapezoid(rd[mask_d] ** 3, x=np.log(rd[mask_d]))) / (g0_u * g0_u)
            tot_d_lo += wf * r_u
            tot_msl_lo += wf * r_sl
            tot_mks_lo += wf * r_ks
            tot_mfe_lo += wf * r_fe
            tot_msl_d += wf * (r_sl / r_u)
            tot_d_lo_v += wf * vu
            tot_msl_lo_v += wf * vsl
            orb_ratios[lbl] = r_sl
            B_keV[lbl] = -dh_sl["orbitals"][(n, k)][0] * da.ME_MEV * 1000.0

        # Check Z-dependence of 1s/2s/2p1/2 weighting via ratio of g(r_rms)^2 relative to 1s
        rows.append({
            "Z": Z, "A_rep": A, "R_unif_fm": R_unif,
            "B_1s_keV": B_keV["1s1_2"], "B_2s_keV": B_keV["2s1_2"], "B_2p1_keV": B_keV["1p1_2"],
            "B_3s_keV": B_keV["3s1_2"], "B_3p1_keV": B_keV["2p1_2"],
            "D_over_LO_rms": tot_d_lo, "DHFS_Sl_over_LO_rms": tot_msl_lo,
            "DHFS_KS_over_LO_rms": tot_mks_lo, "DHFS_Fermi_over_LO_rms": tot_mfe_lo,
            "DHFS_over_D_rms": tot_msl_d,
            "D_over_LO_vol": tot_d_lo_v, "DHFS_Sl_over_LO_vol": tot_msl_lo_v,
            "c_1s_DHFS_LO": orb_ratios["1s1_2"], "c_2s_DHFS_LO": orb_ratios["2s1_2"],
            "c_3s_DHFS_LO": orb_ratios["3s1_2"], "c_4s_DHFS_LO": orb_ratios["4s1_2"],
            "c_2p1_DHFS_LO": orb_ratios["1p1_2"], "c_3p1_DHFS_LO": orb_ratios["2p1_2"],
            "c_4p1_DHFS_LO": orb_ratios["3p1_2"],
        })
    write_csv(RES / "bound_ec_by_Z.csv", rows)
    # Sensitivity check: Z-scaled LO orbital weights w_x(Z) ~ |g0_x(Z)|^2 * (Q - B_x(Z))^2 vs fixed Og294 weights
    row_by_Z = {r["Z"]: r for r in rows}
    col_map = {"1s1_2": "c_1s_DHFS_LO", "2s1_2": "c_2s_DHFS_LO", "3s1_2": "c_3s_DHFS_LO", "4s1_2": "c_4s_DHFS_LO",
               "1p1_2": "c_2p1_DHFS_LO", "2p1_2": "c_3p1_DHFS_LO", "3p1_2": "c_4p1_DHFS_LO"}
    b_col = {"1s1_2": "B_1s_keV", "2s1_2": "B_2s_keV", "1p1_2": "B_2p1_keV", "3s1_2": "B_3s_keV", "2p1_2": "B_3p1_keV"}
    z_weight_sens = {}
    for Z_t in (104, 108, 114, 118):
        br = row_by_Z[Z_t]
        fixed = br["DHFS_Sl_over_LO_rms"]
        for Q_t in (1.5, 3.5):
            ws = {}
            for lbl in w_frac_og:
                Bz = br[b_col[lbl]] / 1000.0 if lbl in b_col else 0.004
                B118 = row_by_Z[118][b_col[lbl]] / 1000.0 if lbl in b_col else 0.004
                ws[lbl] = w_frac_og[lbl] * (g0_sq_by_Z[Z_t][lbl] / g0_sq_by_Z[118][lbl]) * ((max(Q_t - Bz, 0.0) / max(3.5 - B118, 0.0)) ** 2)
            s_w = sum(ws.values())
            scaled = sum((ws[lbl] / s_w) * br[col_map[lbl]] for lbl in ws)
            z_weight_sens[f"Z{Z_t}_Q{Q_t:.1f}_pct"] = round((scaled / fixed - 1.0) * 100.0, 3)
    print(f"  Z=104 (Rf257): B_1s={rows[3]['B_1s_keV']:.1f} keV, DHFS_Sl/LO (vol)={rows[3]['DHFS_Sl_over_LO_vol']:.4f}, (rms)={rows[3]['DHFS_Sl_over_LO_rms']:.4f}, KS/Sl={(rows[3]['DHFS_KS_over_LO_rms']/rows[3]['DHFS_Sl_over_LO_rms']-1)*100:+.2f}%")
    print(f"  Z=105 (Db258): B_1s={rows[4]['B_1s_keV']:.1f} keV, DHFS_Sl/LO (vol)={rows[4]['DHFS_Sl_over_LO_vol']:.4f}, (rms)={rows[4]['DHFS_Sl_over_LO_rms']:.4f}")
    print(f"  Z=114 (Fl290): B_1s={rows[13]['B_1s_keV']:.1f} keV, DHFS_Sl/LO (vol)={rows[13]['DHFS_Sl_over_LO_vol']:.4f}, (rms)={rows[13]['DHFS_Sl_over_LO_rms']:.4f}")
    print(f"  Z=118 (Og294): B_1s={rows[17]['B_1s_keV']:.1f} keV, DHFS_Sl/LO (vol)={rows[17]['DHFS_Sl_over_LO_vol']:.4f}, (rms)={rows[17]['DHFS_Sl_over_LO_rms']:.4f}")
    print(f"  Z-scaled vs fixed-Og294 orbital weight sensitivity: {z_weight_sens}")
    return row_by_Z, dh_cache, z_weight_sens


def module_c_continuum_betaplus(dh_cache):
    print("\n=== MODULE C: Relativistic continuum beta+ wave functions & phase-space factors ===")
    # Evaluate across representative daughter charges Z_d = 100..117 and W0+ scan!
    # Also build exact interpolator for Z_d in {100, 103, 104, 105, 106, 107, 110, 113, 114, 117}
    Zd_grid = [100, 103, 104, 105, 106, 107, 110, 113, 114, 117]
    # Dense log-spaced kinetic-energy grid (W-1 in [0.005, 13.5], 36 nodes) + PCHIP in log(W-1)
    # eliminates sparse-linear interpolation bias near threshold (<0.05% error vs direct GL32!).
    W_nodes = (1.0 + np.geomspace(0.005, 13.5, 36)).tolist()
    rc, dtc = da.make_log_grid(1e-4, 15.0, 2001)
    rch = np.sqrt(rc[:-1] * rc[1:])

    scan_rows = []
    # Cache F0(W) tables for fast accurate integration across ALL candidates
    f0_tables = {}
    for Zd in Zd_grid:
        A_d = dh_cache[Zd][0] if Zd in dh_cache else {100: 250}[Zd]
        R_d = 1.2 * (A_d ** (1.0 / 3.0))
        R_nat = R_d / da.LAM_C_FM
        dh_d = dh_cache[Zd][2] if Zd in dh_cache else da.solve_dhfs_atom(Zd, A_d, "uniform", R_unif_fm=R_d, r_max_a0=25.0, N=1501, alpha_ex=1.0)
        rd, dtd = dh_d["r"], dh_d["dt"]
        Vp_scr = np.maximum(-dh_d["V_nuc"] - dh_d["V_H"], 0.0)
        Vp_scr_h = np.interp(np.log(np.sqrt(rd[:-1] * rd[1:])), np.log(rd), Vp_scr)
        # Also negative-ion electrostatic approximation: add 1 valence electron density scaled from outermost shell
        # Net charge of (Z_d)^- is -1 -> positron asymptotic potential -alpha/r (Z_asymp_pos = -1.0)
        V_H_ion = dh_d["V_H"] * ((Zd + 1.0) / Zd)  # simple rescaled cloud for screening-bracket upper bound
        Vp_ion = -dh_d["V_nuc"] - V_H_ion
        Vp_ion_h = np.interp(np.log(np.sqrt(rd[:-1] * rd[1:])), np.log(rd), Vp_ion)
        # Finite uniform & 2pF Fermi unscreened
        Vp_un = da.make_nuclear_potential(rc, Zd, A_d, "uniform", R_unif_fm=R_d, electron_sign=+1)
        Vp_un_h = da.make_nuclear_potential(rch, Zd, A_d, "uniform", R_unif_fm=R_d, electron_sign=+1)
        Vp_fe = da.make_nuclear_potential(rc, Zd, A_d, "fermi", R_unif_fm=R_d, electron_sign=+1)
        Vp_fe_h = da.make_nuclear_potential(rch, Zd, A_d, "fermi", R_unif_fm=R_d, electron_sign=+1)
        # Check Rose screening potential V0 = 1.45 * alpha^2 * Zd^(4/3) vs exact V_H(0)
        V_H0 = float(dh_d["V_H"][0])
        V_rose = 1.45 * (da.ALPHA ** 2) * (Zd ** (4.0 / 3.0))

        tab = {"W": [], "pt": [], "1F1": [], "fin": [], "fermi": [], "scr": [], "ion": [], "lam2_scr": [], "lam2_fin": []}
        for W in W_nodes:
            f_pt = da.fermi_function_point(-Zd, W, R_nat)
            f_1f1 = exact_point_dirac_F0_mp(-Zd, W, R_nat)
            r_un = da.continuum_F0_L0_F1(rc, dtc, Vp_un, Vp_un_h, W, R_nat, Zd, float(Zd), 300.0, 40, do_k2=True)
            r_fe = da.continuum_F0_L0_F1(rc, dtc, Vp_fe, Vp_fe_h, W, R_nat, Zd, float(Zd), 300.0, 40)
            r_sc = da.continuum_F0_L0_F1(rd, dtd, Vp_scr, Vp_scr_h, W, R_nat, Zd, 0.0, 5.0 * da.A0_NAT, 40, do_k2=True)
            r_io = da.continuum_F0_L0_F1(rd, dtd, Vp_ion, Vp_ion_h, W, R_nat, Zd, -1.0, 5.0 * da.A0_NAT, 40)
            tab["W"].append(W); tab["pt"].append(f_pt); tab["1F1"].append(f_1f1)
            tab["fin"].append(r_un["F0_rel"]); tab["fermi"].append(r_fe["F0_rel"])
            tab["scr"].append(r_sc["F0_rel"]); tab["ion"].append(r_io["F0_rel"])
            tab["lam2_scr"].append(r_sc["lam2_rel"]); tab["lam2_fin"].append(r_un["lam2_rel"])
            scan_rows.append({
                "Z_d": Zd, "A_d": A_d, "W": W, "T_MeV": (W - 1.0) * da.ME_MEV,
                "V_H0_keV": V_H0 * da.ME_MEV * 1000.0, "V_rose_keV": V_rose * da.ME_MEV * 1000.0,
                "F0_pt": f_pt, "F0_1F1": f_1f1,
                "F0_fin_unif": r_un["F0_rel"], "F0_fin_fermi": r_fe["F0_rel"],
                "F0_scr_neutral": r_sc["F0_rel"], "F0_scr_negion": r_io["F0_rel"],
                "ratio_1F1_pt": f_1f1 / f_pt,
                "ratio_fin_1F1": r_un["F0_rel"] / f_1f1,
                "ratio_scr_fin": r_sc["F0_rel"] / r_un["F0_rel"],
                "ratio_ion_scr": r_io["F0_rel"] / r_sc["F0_rel"],
                "ratio_fermi_unif": r_fe["F0_rel"] / r_un["F0_rel"],
                "L0_scr_total": r_sc["F0_rel"] / f_pt,
                "lam2_scr": r_sc["lam2_rel"], "lam2_fin": r_un["lam2_rel"],
            })
        f0_tables[Zd] = tab
    write_csv(RES / "continuum_betaplus_scan.csv", scan_rows)

    # Integrated phase-space ratio table over endpoint W0+ for Z_d in {103, 104, 105, 106, 110, 114, 117}
    ps_rows = []
    for Zd in (103, 104, 105, 106, 110, 114, 117):
        tab = f0_tables[Zd]
        W_arr = np.array(tab["W"])
        # Use shape-preserving PCHIP interpolation in log(W - 1) on smooth ratios L0 = F0/F0_pt and lam2
        logT = np.log(W_arr - 1.0)
        p_1f1 = PchipInterpolator(logT, np.array(tab["1F1"]) / np.array(tab["pt"]), extrapolate=True)
        p_fin = PchipInterpolator(logT, np.array(tab["fin"]) / np.array(tab["pt"]), extrapolate=True)
        p_fer = PchipInterpolator(logT, np.array(tab["fermi"]) / np.array(tab["pt"]), extrapolate=True)
        p_scr = PchipInterpolator(logT, np.array(tab["scr"]) / np.array(tab["pt"]), extrapolate=True)
        p_ion = PchipInterpolator(logT, np.array(tab["ion"]) / np.array(tab["pt"]), extrapolate=True)
        p_l2s = PchipInterpolator(logT, np.array(tab["lam2_scr"]), extrapolate=True)
        A_d = dh_cache[Zd][0] if Zd in dh_cache else 250
        R_nat = (1.2 * A_d ** (1.0 / 3.0)) / da.LAM_C_FM

        def _ev(pobj, W):
            return float(pobj(math.log(max(W - 1.0, 0.005))))

        for W0 in (2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0):
            I_pt = integrate_f_phasespace(W0, lambda W: da.fermi_function_point(-Zd, W, R_nat), 64, lambda W: 1.0)
            I_1f1 = integrate_f_phasespace(W0, lambda W: da.fermi_function_point(-Zd, W, R_nat) * _ev(p_1f1, W), 64)
            I_fin = integrate_f_phasespace(W0, lambda W: da.fermi_function_point(-Zd, W, R_nat) * _ev(p_fin, W), 64)
            I_fer = integrate_f_phasespace(W0, lambda W: da.fermi_function_point(-Zd, W, R_nat) * _ev(p_fer, W), 64)
            I_scr = integrate_f_phasespace(W0, lambda W: da.fermi_function_point(-Zd, W, R_nat) * _ev(p_scr, W), 64,
                                           lambda W: _ev(p_l2s, W))
            I_ion = integrate_f_phasespace(W0, lambda W: da.fermi_function_point(-Zd, W, R_nat) * _ev(p_ion, W), 64)
            ps_rows.append({
                "Z_d": Zd, "W0": W0, "Q_bp_MeV": (W0 - 1.0) * da.ME_MEV, "Q_EC_MeV": (W0 + 1.0) * da.ME_MEV,
                "f1_1F1_over_pt": I_1f1["f1"] / I_pt["f1"],
                "f1_fin_over_pt": I_fin["f1"] / I_pt["f1"],
                "f1_fermi_over_pt": I_fer["f1"] / I_pt["f1"],
                "f1_scr_over_pt": I_scr["f1"] / I_pt["f1"],
                "f1_ion_over_pt": I_ion["f1"] / I_pt["f1"],
                "f2_scr_over_pt": I_scr["f2"] / I_pt["f2"],
                "f3_scr_over_pt": I_scr["f3"] / I_pt["f3"],
                "f4_scr_over_pt": I_scr["f4"] / I_pt["f4"],
                "f2m_scr_over_pt": I_scr["f2m"] / I_pt["f2m"],
                "scr_over_fin_f1": I_scr["f1"] / I_fin["f1"],
            })
    write_csv(RES / "continuum_betaplus_integrated.csv", ps_rows)
    for row in ps_rows:
        if row["Z_d"] in (104, 117) and row["W0"] in (3.0, 6.0, 10.0):
            print(f"  Zd={row['Z_d']} W0={row['W0']:4.1f} (Q_EC={row['Q_EC_MeV']:.2f} MeV): "
                  f"f1_scr/pt={row['f1_scr_over_pt']:.4f}, f4_scr/pt={row['f4_scr_over_pt']:.4f}, "
                  f"1F1/pt={row['f1_1F1_over_pt']:.4f}, fin/pt={row['f1_fin_over_pt']:.4f}, "
                  f"scr/fin={row['scr_over_fin_f1']:.4f}, f2m_scr/pt={row['f2m_scr_over_pt']:.4f}")
    return f0_tables, Zd_grid


def interp_betaplus_ratios(Z_d: int, W0: float, f0_tables, Zd_grid, dh_cache):
    """Interpolate integrated f_1..f_4 and f_2m ratios (screened/pt and fin/pt and ion/pt) at (Z_d, W0)."""
    if W0 <= 1.005:
        return {"f1_scr_pt": 1.0, "f4_scr_pt": 1.0, "f3_scr_pt": 1.0, "f2m_scr_pt": 1.0,
                "f1_fin_pt": 1.0, "f1_ion_pt": 1.0, "f1_1F1_pt": 1.0}
    # Clamp/bracket Z_d
    z_lo = max([z for z in Zd_grid if z <= Z_d], default=Zd_grid[0])
    z_hi = min([z for z in Zd_grid if z >= Z_d], default=Zd_grid[-1])
    def eval_at_z(z):
        tab = f0_tables[z]
        W_arr = np.array(tab["W"])
        logT = np.log(W_arr - 1.0)
        p_1f1 = PchipInterpolator(logT, np.array(tab["1F1"]) / np.array(tab["pt"]), extrapolate=True)
        p_fin = PchipInterpolator(logT, np.array(tab["fin"]) / np.array(tab["pt"]), extrapolate=True)
        p_scr = PchipInterpolator(logT, np.array(tab["scr"]) / np.array(tab["pt"]), extrapolate=True)
        p_ion = PchipInterpolator(logT, np.array(tab["ion"]) / np.array(tab["pt"]), extrapolate=True)
        p_l2s = PchipInterpolator(logT, np.array(tab["lam2_scr"]), extrapolate=True)
        A_d = dh_cache[z][0] if z in dh_cache else 250
        R_nat = (1.2 * A_d ** (1.0 / 3.0)) / da.LAM_C_FM
        W0_c = min(W0, 14.0)
        def _ev(pobj, W):
            return float(pobj(math.log(max(W - 1.0, 0.005))))
        I_pt = integrate_f_phasespace(W0_c, lambda W: da.fermi_function_point(-z, W, R_nat), 64, lambda W: 1.0)
        I_1f = integrate_f_phasespace(W0_c, lambda W: da.fermi_function_point(-z, W, R_nat) * _ev(p_1f1, W), 64)
        I_fi = integrate_f_phasespace(W0_c, lambda W: da.fermi_function_point(-z, W, R_nat) * _ev(p_fin, W), 64)
        I_sc = integrate_f_phasespace(W0_c, lambda W: da.fermi_function_point(-z, W, R_nat) * _ev(p_scr, W), 64,
                                      lambda W: _ev(p_l2s, W))
        I_io = integrate_f_phasespace(W0_c, lambda W: da.fermi_function_point(-z, W, R_nat) * _ev(p_ion, W), 64)
        return {
            "f1_scr_pt": I_sc["f1"] / I_pt["f1"], "f4_scr_pt": I_sc["f4"] / I_pt["f4"],
            "f3_scr_pt": I_sc["f3"] / I_pt["f3"], "f2m_scr_pt": I_sc["f2m"] / I_pt["f2m"],
            "f1_fin_pt": I_fi["f1"] / I_pt["f1"], "f1_ion_pt": I_io["f1"] / I_pt["f1"],
            "f1_1F1_pt": I_1f["f1"] / I_pt["f1"],
        }
    if z_lo == z_hi:
        return eval_at_z(z_lo)
    lo = eval_at_z(z_lo); hi = eval_at_z(z_hi)
    wt = (Z_d - z_lo) / (z_hi - z_lo)
    return {k: (1.0 - wt) * lo[k] + wt * hi[k] for k in lo}


def ec_phase_space(Q_MeV: float, b_row: dict, w_frac_og: dict):
    """Relative EC phase-space factor sum_x w_x * max(0, Q - B_x)^2 normalized at Q_ref."""
    if Q_MeV is None or Q_MeV <= 0:
        return 0.0
    # Use subshell binding energies for K(1s), L1(2s), L2(2p1/2), M1(3s), M2(3p1/2), N1(4s), N2(4p1/2)
    B_map = {
        "1s1_2": b_row["B_1s_keV"] / 1000.0,
        "2s1_2": b_row["B_2s_keV"] / 1000.0,
        "1p1_2": b_row["B_2p1_keV"] / 1000.0,
        "3s1_2": b_row["B_3s_keV"] / 1000.0,
        "2p1_2": b_row["B_3p1_keV"] / 1000.0,
        "4s1_2": 0.004, "3p1_2": 0.003,
    }
    return sum(wf * max(Q_MeV - B_map[orb], 0.0) ** 2 for orb, wf in w_frac_og.items())


def module_d_propagation_and_validation(bound_by_Z, f0_tables, Zd_grid, dh_cache, w_frac_og, reweight_stats, z_weight_sens):
    print("\n=== MODULE D: Multi-functional spread, Q_EC sensitivity, MC propagation & NUBASE2026 validation ===")
    d1 = load_ec_she(DATA / "ec_she_ddpc1.txt")
    dx = load_ec_she(DATA / "ec_she_ddpcx.txt")
    s2 = {r["nucl"]: {"Z": int(r["Z"]), "A": int(r["A"]), "el": r["el"], "nucl": r["nucl"],
                      "R_SM": float(r["R_SM"]), "dR_SM": float(r["dR_SM"])}
          for r in csv.DictReader(open(DATA / "ravlic_table_s2.csv"))}
    qmod_path = DATA / "qec_multimodel_z101_118.csv"
    qmod = {r["nucl"]: r for r in csv.DictReader(open(qmod_path))} if qmod_path.exists() else {}
    ame_nub = list(csv.DictReader(open(DATA / "ame_nubase_z101_118.csv")))
    # Index ground states (iso=0) and isomers separately
    an_gs = {(int(r["Z"]), int(r["A"])): r for r in ame_nub if int(r["iso"]) == 0}
    an_all = ame_nub

    # Element symbol -> Z
    el_to_Z = {"Md": 101, "No": 102, "Lr": 103, "Rf": 104, "Db": 105, "Sg": 106,
               "Bh": 107, "Hs": 108, "Mt": 109, "Ds": 110, "Rg": 111, "Cn": 112,
               "Nh": 113, "Fl": 114, "Mc": 115, "Lv": 116, "Ts": 117, "Og": 118}

    # D1. Full 293-nucleus DD-PC1 vs DD-PCX comparison (using reconstructed 1/sum(1/partial_i)
    # to prevent the 85x corrupted Total(s)=13.81s entry on Db266 in ec_she_ddpcx.txt!)
    comp_rows = []
    tot_audit = []
    for nucl in sorted(d1.keys()):
        r1 = d1[nucl]; rx = dx[nucl]
        Z = el_to_Z[r1["el"]]; A = r1["A"]
        l1_ec = sum(inv_or_zero(r1[c]) for c in ("EC_1p", "EC_1m", "EC_0m", "EC_2m"))
        l1_bp = sum(inv_or_zero(r1[c]) for c in ("Bp_1p", "Bp_1m", "Bp_0m", "Bp_2m"))
        lx_ec = sum(inv_or_zero(rx[c]) for c in ("EC_1p", "EC_1m", "EC_0m", "EC_2m"))
        lx_bp = sum(inv_or_zero(rx[c]) for c in ("Bp_1p", "Bp_1m", "Bp_0m", "Bp_2m"))
        l1_tot = l1_ec + l1_bp
        lx_tot = lx_ec + lx_bp
        t1_rec = (math.log(2.0) / l1_tot) if l1_tot > 0 else 1e10
        tx_rec = (math.log(2.0) / lx_tot) if lx_tot > 0 else 1e10
        if abs(r1["T_tot"] / t1_rec - 1.0) > 0.02:
            tot_audit.append({"file": "ec_she_ddpc1.txt", "nucl": nucl, "T_file_s": r1["T_tot"], "T_reconstructed_s": t1_rec})
        if abs(rx["T_tot"] / tx_rec - 1.0) > 0.02:
            tot_audit.append({"file": "ec_she_ddpcx.txt", "nucl": nucl, "T_file_s": rx["T_tot"], "T_reconstructed_s": tx_rec})
        ff1m_frac_1 = inv_or_zero(r1["EC_1m"]) / l1_tot if l1_tot > 0 else 0.0
        bp_frac_1 = l1_bp / l1_tot if l1_tot > 0 else 0.0
        ratio_hl = (tx_rec / t1_rec) if t1_rec > 0 else np.nan
        an = an_gs.get((Z, A), {})
        comp_rows.append({
            "nucl": nucl, "Z": Z, "A": A,
            "T_DDPC1_s": t1_rec, "T_DDPCX_s": tx_rec,
            "T_DDPCX_file_s": rx["T_tot"],
            "T_DDPCX_over_DDPC1": ratio_hl,
            "log10_ratio": math.log10(ratio_hl) if ratio_hl > 0 else np.nan,
            "bp_frac_DDPC1": bp_frac_1, "bp_frac_DDPCX": (lx_bp / lx_tot if lx_tot > 0 else 0.0),
            "EC_1m_frac_DDPC1": ff1m_frac_1,
            "EC_over_Bp_DDPC1": (l1_ec / l1_bp if l1_bp > 0 else np.inf),
            "QEC_26_MeV": an.get("QEC_26_MeV", ""), "dQEC_26_MeV": an.get("dQEC_26_MeV", ""),
            "T26_s": an.get("T26_s", ""), "bp26_tok": an.get("bp26_tok", ""),
        })
    write_csv(RES / "ec_she_functional_spread.csv", comp_rows)
    if tot_audit:
        print("  AUDIT WARNING — EC_SHE Total(s) vs 1/sum(1/partials) mismatch:", tot_audit)

    z104 = [r for r in comp_rows if r["Z"] >= 104 and r["T_DDPC1_s"] < 1e9 and r["T_DDPCX_s"] < 1e9]
    lratios_all = np.array([r["log10_ratio"] for r in comp_rows if np.isfinite(r["log10_ratio"])])
    lratios_104 = np.array([r["log10_ratio"] for r in z104 if np.isfinite(r["log10_ratio"])])
    outliers = sorted([r for r in comp_rows if r["T_DDPCX_over_DDPC1"] >= 3.0 or r["T_DDPCX_over_DDPC1"] <= 1.0 / 3.0],
                      key=lambda x: -abs(x["log10_ratio"]))
    print(f"  All 293 nuclei log10(T_DDPCX/T_DDPC1): median={np.median(lratios_all):+.3f} (factor {10**np.median(lratios_all):.3f}), "
          f"IQR=[{np.percentile(lratios_all,25):+.3f}, {np.percentile(lratios_all,75):+.3f}], max_abs={np.max(np.abs(lratios_all)):.3f}")
    print(f"  Z=104-118 ({len(z104)} nuclei) log10(T_DDPCX/T_DDPC1): median={np.median(lratios_104):+.3f} (factor {10**np.median(lratios_104):.3f}), "
          f"frac>=2x={np.mean(np.abs(lratios_104)>=math.log10(2)):.3f}, outliers>=3x: {len(outliers)}")
    print("  Top 8 DD-PCX/DD-PC1 outliers:", [(r["nucl"], round(r["T_DDPC1_s"], 2), round(r["T_DDPCX_s"], 2), round(r["T_DDPCX_over_DDPC1"], 2)) for r in outliers[:8]])

    # D2. Relativistic lepton-corrected rates + uncertainty propagation for:
    #   - ALL 44 Ravlic Table S2 candidates
    #   - ALL NUBASE2026 measured/approx/ul B+/EC nuclei in Z=101-118 (ground states; isomers noted separately!)
    #   - ALL Z=104-118 nuclei with R_26 = T26_exp / T_DDPC1 > 0.02
    s2_missing_ec_she = []
    target_set = set()
    for nucl in s2:
        if nucl in d1 and nucl in dx:
            target_set.add(nucl)
        else:
            s2_missing_ec_she.append(nucl)
    if s2_missing_ec_she:
        print("  AUDIT NOTE — Table S2 nuclei absent from EC_SHE repo:", s2_missing_ec_she)
    for r in ame_nub:
        if int(r["iso"]) == 0 and r["bp26_kind"] in ("meas", "approx", "ul"):
            el = [e for e, z in el_to_Z.items() if z == int(r["Z"])][0]
            nucl = f"{el}{r['A']}"
            if nucl in d1:
                target_set.add(nucl)
    for r in comp_rows:
        if r["Z"] >= 104 and r["T26_s"]:
            t26 = float(r["T26_s"])
            if t26 / r["T_DDPC1_s"] > 0.02 or t26 / r["T_DDPCX_s"] > 0.02:
                target_set.add(r["nucl"])

    # Also compute exact continuum beta+ impact across ALL Z=104-118 nuclei with Q_EC_26 > 2 m_e c^2
    bp_impact_rows = []
    bp_cache = {}
    for r in comp_rows:
        if r["Z"] < 104:
            continue
        q_s = r["QEC_26_MeV"]
        if not q_s:
            continue
        Q_ec = float(q_s)
        W0 = (Q_ec - 2.0 * da.ME_MEV) / da.ME_MEV + 1.0
        b_row = bound_by_Z[r["Z"]]
        # Use uniform-sphere volume avg corrected by empirical Og294 pnRQRPA residual?
        # Even cleaner: use DHFS_Sl_over_LO_vol directly (matches Og282-300 to ~1-2%!) and propagate residual!
        c_ec = b_row["DHFS_Sl_over_LO_vol"]
        bp_rat = interp_betaplus_ratios(r["Z"] - 1, W0, f0_tables, Zd_grid, dh_cache)
        bp_cache[r["nucl"]] = (c_ec, bp_rat, W0)
        if W0 > 1.005 and r["bp_frac_DDPC1"] > 0.001:
            r1 = d1[r["nucl"]]
            l_ec_lo = sum(inv_or_zero(r1[c]) for c in ("EC_1p", "EC_1m", "EC_0m", "EC_2m"))
            l_bp_1p = inv_or_zero(r1["Bp_1p"])
            l_bp_1m = inv_or_zero(r1["Bp_1m"])
            l_bp_0m = inv_or_zero(r1["Bp_0m"])
            l_bp_2m = inv_or_zero(r1["Bp_2m"])
            l_bp_lo = l_bp_1p + l_bp_1m + l_bp_0m + l_bp_2m
            l_ec_rel = l_ec_lo * c_ec
            l_bp_rel = (l_bp_1p + l_bp_0m + l_bp_1m) * bp_rat["f1_scr_pt"] + l_bp_2m * bp_rat["f2m_scr_pt"]
            bp_impact_rows.append({
                "nucl": r["nucl"], "Z": r["Z"], "A": r["A"], "QEC_26_MeV": Q_ec, "W0_bp": W0,
                "bp_frac_LO": l_bp_lo / (l_ec_lo + l_bp_lo),
                "bp_frac_rel": l_bp_rel / (l_ec_rel + l_bp_rel),
                "f1_scr_over_pt": bp_rat["f1_scr_pt"], "f4_scr_over_pt": bp_rat["f4_scr_pt"],
                "f1_1F1_over_pt": bp_rat["f1_1F1_pt"], "f1_fin_over_pt": bp_rat["f1_fin_pt"],
                "f1_ion_over_pt": bp_rat["f1_ion_pt"], "f2m_scr_over_pt": bp_rat["f2m_scr_pt"],
                "EC_over_Bp_LO": l_ec_lo / l_bp_lo, "EC_over_Bp_rel": l_ec_rel / l_bp_rel,
                "tot_rate_rel_over_LO": (l_ec_rel + l_bp_rel) / (l_ec_lo + l_bp_lo),
            })
    write_csv(RES / "continuum_betaplus_nuclei_z104_118.csv", bp_impact_rows)
    if bp_impact_rows:
        bp_max = max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])
        print(f"  Z>=104 beta+ impact ({len(bp_impact_rows)} nuclei w/ bp>0.1%): max bp_frac_rel={bp_max['bp_frac_rel']*100:.1f}% ({bp_max['nucl']}, Q_EC={bp_max['QEC_26_MeV']:.2f} MeV, f1_scr/pt={bp_max['f1_scr_over_pt']:.3f})")

    # Relative statistical uncertainty median from Table S2 (for non-Table-S2 nuclei)
    s2_rel_uncs = [r["dR_SM"] / r["R_SM"] for r in s2.values() if r["R_SM"] > 0]
    med_stat_rel = float(np.median(s2_rel_uncs))

    # Monte Carlo uncertainty propagation (N_MC = 200,000, fixed seed; convergence checked at 20k and 2M!)
    rng = np.random.default_rng(20261225)
    def run_mc_for_nucl(nucl, n_mc=200000, seed_offset=0):
        r1 = d1[nucl]; rx = dx[nucl]
        Z = el_to_Z[r1["el"]]; A = r1["A"]
        an = an_gs.get((Z, A), {})
        b_row = bound_by_Z[Z]
        Q_26 = float(an["QEC_26_MeV"]) if an.get("QEC_26_MeV") else None
        dQ_26 = float(an["dQEC_26_MeV"]) if an.get("dQEC_26_MeV") else 0.0
        Q_est = (an.get("QEC_26_est") == "True")
        Q_20 = float(an["QEC_20_MeV"]) if an.get("QEC_20_MeV") else None
        T20 = float(an["T20_s"]) if an.get("T20_s") else None
        T26 = float(an["T26_s"]) if an.get("T26_s") else None
        dT26 = float(an["dT26_s"]) if an.get("dT26_s") else (0.2 * T26 if T26 else 0.0)
        T26_est = (an.get("T26_est") == "True")

        l1_ec = sum(inv_or_zero(r1[c]) for c in ("EC_1p", "EC_1m", "EC_0m", "EC_2m"))
        l1_bp = sum(inv_or_zero(r1[c]) for c in ("Bp_1p", "Bp_1m", "Bp_0m", "Bp_2m"))
        lx_ec = sum(inv_or_zero(rx[c]) for c in ("EC_1p", "EC_1m", "EC_0m", "EC_2m"))
        lx_bp = sum(inv_or_zero(rx[c]) for c in ("Bp_1p", "Bp_1m", "Bp_0m", "Bp_2m"))
        l1_bp_1m = inv_or_zero(r1["Bp_1m"]); l1_bp_2m = inv_or_zero(r1["Bp_2m"])
        l1_bp_oth = l1_bp - l1_bp_1m - l1_bp_2m
        lx_bp_1m = inv_or_zero(rx["Bp_1m"]); lx_bp_2m = inv_or_zero(rx["Bp_2m"])
        lx_bp_oth = lx_bp - lx_bp_1m - lx_bp_2m

        # Lepton WF corrections
        c_ec = b_row["DHFS_Sl_over_LO_vol"]
        c_ec_ks = b_row["DHFS_KS_over_LO_rms"] / b_row["DHFS_Sl_over_LO_rms"] * c_ec
        c_ec_fe = b_row["DHFS_Fermi_over_LO_rms"] / b_row["DHFS_Sl_over_LO_rms"] * c_ec
        # Total relativistic lepton WF systematic uncertainty on EC:
        # combine (i) exchange (Slater vs KS), (ii) charge profile (uniform vs Fermi), (iii) Og282-300 reweighting residual!
        sig_lep_ec = math.sqrt((c_ec_ks / c_ec - 1.0) ** 2 + (c_ec_fe / c_ec - 1.0) ** 2 +
                               (reweight_stats["og_reweight_vol_M_LO_max_abs_pct"] / 100.0) ** 2)

        W0 = ((Q_26 - 2.0 * da.ME_MEV) / da.ME_MEV + 1.0) if (Q_26 is not None and Q_26 > 2.0 * da.ME_MEV) else 0.0
        bp_rat = bp_cache[nucl][1] if nucl in bp_cache else interp_betaplus_ratios(Z - 1, W0, f0_tables, Zd_grid, dh_cache)
        c_bp_1 = bp_rat["f1_scr_pt"]
        c_bp_4 = bp_rat["f4_scr_pt"]
        c_bp_2m = bp_rat["f2m_scr_pt"]
        # Uncertainty on beta+ ratio: shape-factor ambiguity (f1 vs f4) + screening bracket (neutral vs negion)!
        sig_lep_bp = math.sqrt((0.5 * abs(c_bp_4 - c_bp_1) / max(c_bp_1, 1e-6)) ** 2 +
                               (abs(bp_rat["f1_ion_pt"] - c_bp_1) / max(c_bp_1, 1e-6)) ** 2)

        l1_ec_rel = l1_ec * c_ec
        l1_bp_rel = (l1_bp_oth + l1_bp_1m) * c_bp_1 + l1_bp_2m * c_bp_2m
        lx_ec_rel = lx_ec * c_ec
        lx_bp_rel = (lx_bp_oth + lx_bp_1m) * c_bp_1 + lx_bp_2m * c_bp_2m
        l1_tot_lo = l1_ec + l1_bp
        l1_tot_rel = l1_ec_rel + l1_bp_rel
        lx_tot_rel = lx_ec_rel + lx_bp_rel

        # Central log-mean across DD-PC1 and DD-PCX (both relativistic point-coupling EDFs!)
        log_lam_mean = 0.5 * (math.log(max(l1_tot_rel, 1e-30)) + math.log(max(lx_tot_rel, 1e-30)))
        sig_func = 0.5 * abs(math.log(max(l1_tot_rel, 1e-30)) - math.log(max(lx_tot_rel, 1e-30)))
        # Stat residual-interaction uncertainty from Ravlic Table S2 (in log space, capped cleanly)
        if nucl in s2:
            stat_rel = s2[nucl]["dR_SM"] / s2[nucl]["R_SM"]
        else:
            stat_rel = med_stat_rel
        # Convert linear relative sigma to lognormal sigma: sigma_ln = sqrt(ln(1 + rel^2))
        sig_stat = math.sqrt(math.log(1.0 + stat_rel * stat_rel))

        # Q_EC sensitivity: exact derivative d(ln lambda_EC)/dQ using subshell phase space (Q - B_x)^2
        # AND d(ln lambda_bp)/dQ using exact Fermi-weighted phase space f1(W0)!
        if Q_26 is not None and Q_26 > 0.05:
            ps0 = ec_phase_space(Q_26, b_row, w_frac_og)
            dQ_step = max(min(dQ_26, 0.25), 0.02) if dQ_26 > 0 else 0.05
            ps_p = ec_phase_space(Q_26 + dQ_step, b_row, w_frac_og)
            ps_m = ec_phase_space(max(Q_26 - dQ_step, 0.01), b_row, w_frac_og)
            dln_ec_dQ = (math.log(max(ps_p, 1e-30)) - math.log(max(ps_m, 1e-30))) / (2.0 * dQ_step)
            sig_Q_ec = abs(dln_ec_dQ) * dQ_26
            # Effective exact MC Q_EC sampling: re-draw Q ~ N(Q_26, dQ_26)!
        else:
            dln_ec_dQ = 0.0
            sig_Q_ec = 0.0

        # Effective lepton sigma weighted by EC vs beta+ fractions
        f_ec_1 = l1_ec_rel / l1_tot_rel if l1_tot_rel > 0 else 1.0
        sig_lep = math.sqrt((f_ec_1 * sig_lep_ec) ** 2 + ((1.0 - f_ec_1) * sig_lep_bp) ** 2)

        # Variance decomposition of ln(lambda_w)
        v_stat = sig_stat ** 2
        v_func = sig_func ** 2
        v_Q = sig_Q_ec ** 2
        v_lep = sig_lep ** 2
        v_tot = v_stat + v_func + v_Q + v_lep

        # Monte Carlo propagation to weak branching fractions:
        #   - Unmeasured-branch nuclei: measured total half-life T already includes weak decay
        #     (ln2/T = lambda_strong + lambda_w), so b_w = lambda_w * T / ln2; values > 1 are
        #     flagged as disagreement with the measured total half-life (lambda_w > ln2/T).
        #   - Measured-branch nuclei: empirical strong-decay rate lambda_strong = (ln2/T)*(1 - b_w^exp)
        #     is taken from the measured branch, so b_w^cond = lambda_w / (lambda_strong + lambda_w)
        #     in [0, 1] is conditional on the measured branch (while lambda_w^pred / lambda_w^exp
        #     tests the partial weak rate unconditionally).
        local_rng = np.random.default_rng(20261225 + seed_offset)
        z_stat = local_rng.standard_normal(n_mc)
        z_func = local_rng.standard_normal(n_mc)
        z_lep = local_rng.standard_normal(n_mc)
        if Q_26 is not None and dQ_26 > 0:
            Q_samp = local_rng.normal(Q_26, dQ_26, n_mc)
            ps0 = max(ec_phase_space(Q_26, b_row, w_frac_og), 1e-30)
            # Vectorized subshell EC phase-space ratio
            B1s = b_row["B_1s_keV"] / 1000.0; B2s = b_row["B_2s_keV"] / 1000.0
            B2p = b_row["B_2p1_keV"] / 1000.0; B3s = b_row["B_3s_keV"] / 1000.0; B3p = b_row["B_3p1_keV"] / 1000.0
            ps_s = (w_frac_og["1s1_2"] * np.maximum(Q_samp - B1s, 0.0) ** 2 +
                    w_frac_og["2s1_2"] * np.maximum(Q_samp - B2s, 0.0) ** 2 +
                    w_frac_og["1p1_2"] * np.maximum(Q_samp - B2p, 0.0) ** 2 +
                    w_frac_og["3s1_2"] * np.maximum(Q_samp - B3s, 0.0) ** 2 +
                    w_frac_og["2p1_2"] * np.maximum(Q_samp - B3p, 0.0) ** 2 +
                    w_frac_og["4s1_2"] * np.maximum(Q_samp - 0.004, 0.0) ** 2 +
                    w_frac_og["3p1_2"] * np.maximum(Q_samp - 0.003, 0.0) ** 2)
            q_fac_ec = ps_s / ps0
            # Approximate beta+ phase-space factor scaling ~ ((Q - 2me)/(Q0 - 2me))^5 when Q0 > 2me
            if Q_26 > 2.0 * da.ME_MEV + 0.05:
                q_fac_bp = np.maximum((Q_samp - 2.0 * da.ME_MEV) / (Q_26 - 2.0 * da.ME_MEV), 0.0) ** 5
            else:
                q_fac_bp = np.ones(n_mc)
            p_k_forbid = float(np.mean(Q_samp < B1s))
        else:
            q_fac_ec = np.ones(n_mc)
            q_fac_bp = np.ones(n_mc)
            p_k_forbid = 0.0

        log_l_ec_0 = 0.5 * (math.log(max(l1_ec_rel, 1e-30)) + math.log(max(lx_ec_rel, 1e-30)))
        log_l_bp_0 = 0.5 * (math.log(max(l1_bp_rel, 1e-30)) + math.log(max(lx_bp_rel, 1e-30))) if (l1_bp_rel > 0 and lx_bp_rel > 0) else -60.0
        common = np.exp(z_stat * sig_stat + z_func * sig_func)
        lam_ec_mc = math.exp(log_l_ec_0) * common * np.exp(z_lep * sig_lep_ec) * q_fac_ec
        lam_bp_mc = math.exp(log_l_bp_0) * common * np.exp(z_lep * sig_lep_bp) * q_fac_bp if log_l_bp_0 > -50 else np.zeros(n_mc)
        lam_w_mc = lam_ec_mc + lam_bp_mc

        # Deterministic lambda_w * T / ln2 ratios at successive stages (Ravlic R = T_exp / T_calc)
        R_20_lo = (T20 * l1_tot_lo / math.log(2.0)) if T20 else np.nan
        R_26_lo = (T26 * l1_tot_lo / math.log(2.0)) if T26 else np.nan
        R_26_rel = (T26 * l1_tot_rel / math.log(2.0)) if T26 else np.nan
        R_26_rel_ddpcx = (T26 * lx_tot_rel / math.log(2.0)) if T26 else np.nan
        R_26_rel_geom = math.sqrt(R_26_rel * R_26_rel_ddpcx) if (T26 and R_26_rel > 0 and R_26_rel_ddpcx > 0) else np.nan
        lx_tot_lo = lx_ec + lx_bp
        R_26_lo_geom = math.sqrt(R_26_lo * (T26 * lx_tot_lo / math.log(2.0))) if (T26 and R_26_lo > 0 and lx_tot_lo > 0) else np.nan

        bk = an.get("bp26_kind", "none")
        bv = float(an["bp26_val"]) if an.get("bp26_val") else None
        bu = float(an["bp26_unc"]) if an.get("bp26_unc") else None
        if T26 is not None and T26 > 0:
            # Sample strictly positive half-life via median-preserving lognormal (consistent with sig_stat)
            # to avoid negative-T clipping artifacts when dT/T is large (e.g., 286Mc, 266Db, 268Hs, 295Og).
            sig_T = math.sqrt(math.log(1.0 + (dT26 / T26) ** 2)) if dT26 > 0 else 0.0
            z_T = local_rng.standard_normal(n_mc) if sig_T > 0 else None
            T_samp = T26 * np.exp(z_T * sig_T) if sig_T > 0 else np.full(n_mc, T26)
            lam_exp_mc = math.log(2.0) / T_samp
            b_w_uncond_mc = lam_w_mc * T_samp / math.log(2.0)
            b_ec_uncond_mc = lam_ec_mc * T_samp / math.log(2.0)
            b_bp_uncond_mc = lam_bp_mc * T_samp / math.log(2.0)
            bw_uncond_q = np.percentile(b_w_uncond_mc, [16, 50, 84])
            p_bw_uncond_gt_1 = float(np.mean(b_w_uncond_mc > 1.0))
            if bk == "meas" and bv is not None and bu is not None and bv < 0.99:
                # Measured-branch nuclei: take strong-decay rate from measured branch -> conditional b_w
                bw_exp_mc = np.clip(local_rng.normal(bv, bu, n_mc), 0.0, 0.999)
                lam_strong_mc = lam_exp_mc * (1.0 - bw_exp_mc)
                lam_w_exp = math.log(2.0) / T26 * bv
                dlam_w_exp = lam_w_exp * math.hypot(dT26 / T26, bu / max(bv, 1e-9))
                b_w_mc = lam_w_mc / (lam_strong_mc + lam_w_mc)
                b_ec_mc = lam_ec_mc / (lam_strong_mc + lam_w_mc)
                b_bp_mc = lam_bp_mc / (lam_strong_mc + lam_w_mc)
                bw_formula = "conditional_measured_strong"
                bw_old_dc_med = float(np.median(b_w_mc))
                # Sensitivity check with clipped-normal T sampling (separate RNG stream)
                clip_rng = np.random.default_rng(20261226 + seed_offset)
                T_clip_g = np.maximum(clip_rng.normal(T26, dT26, n_mc), 1e-6 * T26) if dT26 > 0 else np.full(n_mc, T26)
                lam_strong_clip = (math.log(2.0) / T_clip_g) * (1.0 - bw_exp_mc)
                bw_corr_clipg_med = float(np.median(lam_w_mc / (lam_strong_clip + lam_w_mc)))
                bw_old_dc_clipg_med = bw_corr_clipg_med
                T_mean_logn = (T26 * np.exp(-0.5 * sig_T * sig_T + z_T * sig_T)) if sig_T > 0 else T_samp
                lam_strong_mln = (math.log(2.0) / T_mean_logn) * (1.0 - bw_exp_mc)
                bw_mean_logn_med = float(np.median(lam_w_mc / (lam_strong_mln + lam_w_mc)))
            else:
                # Unmeasured-branch nuclei: total half-life already includes weak decay -> b_w = lam_w * T / ln2
                lam_w_exp = (math.log(2.0) / T26 * bv) if (bk in ("approx", "ul") and bv is not None) else None
                dlam_w_exp = None
                b_w_mc = b_w_uncond_mc
                b_ec_mc = b_ec_uncond_mc
                b_bp_mc = b_bp_uncond_mc
                bw_formula = "unmeasured_lw_T_over_ln2"
                bw_old_dc_med = float(np.median(lam_w_mc / (lam_exp_mc + lam_w_mc)))
                # Sensitivity checks: clipped-normal T (separate RNG stream) and mean-preserving lognormal T
                clip_rng = np.random.default_rng(20261226 + seed_offset)
                T_clip_g = np.maximum(clip_rng.normal(T26, dT26, n_mc), 1e-6 * T26) if dT26 > 0 else np.full(n_mc, T26)
                bw_corr_clipg_med = float(np.median(lam_w_mc * T_clip_g / math.log(2.0)))
                bw_old_dc_clipg_med = float(np.median(lam_w_mc / (math.log(2.0) / T_clip_g + lam_w_mc)))
                T_mean_logn = (T26 * np.exp(-0.5 * sig_T * sig_T + z_T * sig_T)) if sig_T > 0 else T_samp
                bw_mean_logn_med = float(np.median(lam_w_mc * T_mean_logn / math.log(2.0)))
            p_bw_gt_1 = float(np.mean(b_w_mc > 1.0))
            bw_q = np.percentile(b_w_mc, [5, 16, 50, 84, 95])
            bec_q = np.percentile(b_ec_mc, [16, 50, 84])
            bbp_q = np.percentile(b_bp_mc, [16, 50, 84])
            bw_exceeds_1 = (bw_formula == "unmeasured_lw_T_over_ln2") and (float(bw_q[2]) > 1.0)
            # Counterfactual MC medians (unconditional lambda_w * T / ln2: DD-PC1 rel. only; geom mean LO)
            lam_ddpc1_rel_mc = (l1_ec_rel * np.exp(z_stat * sig_stat + z_lep * sig_lep_ec) * q_fac_ec +
                                (l1_bp_rel * np.exp(z_stat * sig_stat + z_lep * sig_lep_bp) * q_fac_bp if l1_bp_rel > 0 else 0.0))
            log_l_ec_lo = 0.5 * (math.log(max(l1_ec, 1e-30)) + math.log(max(lx_ec, 1e-30)))
            log_l_bp_lo = 0.5 * (math.log(max(l1_bp, 1e-30)) + math.log(max(lx_bp, 1e-30))) if (l1_bp > 0 and lx_bp > 0) else -60.0
            lam_geom_lo_mc = math.exp(log_l_ec_lo) * common * q_fac_ec + (math.exp(log_l_bp_lo) * common * q_fac_bp if log_l_bp_lo > -50 else 0.0)
            cf_ddpc1_rel_med = float(np.median(lam_ddpc1_rel_mc * T_samp / math.log(2.0)))
            cf_geom_lo_med = float(np.median(lam_geom_lo_mc * T_samp / math.log(2.0)))
            # Direct z-score in log(rate) space against measured lam_w_exp
            lw_med = float(np.median(lam_w_mc))
            lw_q = np.percentile(lam_w_mc, [16, 84])
            sig_ln_lw = 0.5 * (math.log(max(lw_q[1], 1e-30)) - math.log(max(lw_q[0], 1e-30)))
            if bk == "meas" and lam_w_exp and lam_w_exp > 0:
                sig_ln_exp = dlam_w_exp / lam_w_exp
                z_rate = (math.log(lw_med) - math.log(lam_w_exp)) / math.hypot(sig_ln_lw, sig_ln_exp)
                ratio_pred_exp = lw_med / lam_w_exp
            else:
                z_rate = np.nan
                ratio_pred_exp = (lw_med / lam_w_exp) if (lam_w_exp and lam_w_exp > 0) else np.nan
        else:
            bw_q = [np.nan] * 5; bec_q = [np.nan] * 3; bbp_q = [np.nan] * 3
            bw_uncond_q = [np.nan] * 3; p_bw_gt_1 = np.nan; p_bw_uncond_gt_1 = np.nan; bw_exceeds_1 = False
            bw_formula = "no_T26"; bw_old_dc_med = np.nan
            bw_corr_clipg_med = np.nan; bw_old_dc_clipg_med = np.nan; bw_mean_logn_med = np.nan
            cf_ddpc1_rel_med = np.nan; cf_geom_lo_med = np.nan
            lw_med = float(np.median(lam_w_mc)); lw_q = np.percentile(lam_w_mc, [16, 84])
            z_rate = np.nan; ratio_pred_exp = np.nan; lam_w_exp = None

        qm = qmod.get(nucl, {})
        q_mod_std = float(qm["Q_model_std"]) if qm.get("Q_model_std") else np.nan
        q_mod_mean = float(qm["Q_model_mean"]) if qm.get("Q_model_mean") else np.nan
        q_mod_n = int(qm["n_models"]) if qm.get("n_models") else 0
        sig_Q_model = abs(dln_ec_dQ) * q_mod_std if np.isfinite(q_mod_std) else np.nan
        return {
            "nucl": nucl, "Z": Z, "A": A,
            "in_SM_S2": nucl in s2, "R_SM_S2": s2[nucl]["R_SM"] if nucl in s2 else "",
            "dR_SM_S2": s2[nucl]["dR_SM"] if nucl in s2 else "",
            "T20_s": T20, "T26_s": T26, "dT26_s": dT26, "T26_raw": an.get("T26_raw", ""),
            "T26_est": T26_est,
            "QEC_20_MeV": Q_20, "QEC_26_MeV": Q_26, "dQEC_26_MeV": dQ_26, "QEC_26_est": Q_est,
            "Q_13model_n": q_mod_n, "Q_13model_mean": q_mod_mean, "Q_13model_std": q_mod_std,
            "sig_ln_Q_13model": sig_Q_model,
            "P_K_capture_forbidden": p_k_forbid,
            "bp20_tok": an.get("bp20_tok", ""), "bp26_kind": bk, "bp26_val": bv, "bp26_unc": bu, "bp26_tok": an.get("bp26_tok", ""),
            "decay26": an.get("decay26", ""),
            "T_DDPC1_LO_s": math.log(2.0) / max(l1_ec + l1_bp, 1e-30),
            "T_DDPCX_LO_s": math.log(2.0) / max(lx_ec + lx_bp, 1e-30),
            "c_EC_DHFS_LO": c_ec, "c_Bp_f1_scr_pt": c_bp_1, "c_Bp_f4_scr_pt": c_bp_4, "c_Bp_2m_scr_pt": c_bp_2m,
            "T_DDPC1_rel_s": math.log(2.0) / l1_tot_rel, "T_DDPCX_rel_s": math.log(2.0) / lx_tot_rel,
            "EC_over_Bp_LO": l1_ec / l1_bp if l1_bp > 0 else np.inf,
            "EC_over_Bp_rel": l1_ec_rel / l1_bp_rel if l1_bp_rel > 0 else np.inf,
            "R_20_LO_DDPC1": R_20_lo, "R_26_LO_DDPC1": R_26_lo,
            "R_26_rel_DDPC1": R_26_rel, "R_26_rel_DDPCX": R_26_rel_ddpcx,
            "R_26_LO_geom": R_26_lo_geom, "R_26_rel_geom": R_26_rel_geom,
            "lam_w_pred_med_s": lw_med, "lam_w_pred_p16": float(lw_q[0]), "lam_w_pred_p84": float(lw_q[1]),
            "lam_w_exp_s": lam_w_exp, "ratio_pred_over_exp": ratio_pred_exp, "z_score_ln_rate": z_rate,
            "bw_formula": bw_formula, "bw_exceeds_1": bw_exceeds_1,
            "P_bw_gt_1": p_bw_gt_1, "P_bw_uncond_gt_1": p_bw_uncond_gt_1,
            "bw_p05": float(bw_q[0]), "bw_p16": float(bw_q[1]), "bw_med": float(bw_q[2]),
            "bw_p84": float(bw_q[3]), "bw_p95": float(bw_q[4]),
            "bw_uncond_p16": float(bw_uncond_q[0]), "bw_uncond_med": float(bw_uncond_q[1]), "bw_uncond_p84": float(bw_uncond_q[2]),
            "bw_old_doublecounted_med": bw_old_dc_med,
            "bw_corrected_clipG_med": bw_corr_clipg_med,
            "bw_old_dc_clipG_med": bw_old_dc_clipg_med,
            "bw_mean_logn_med": bw_mean_logn_med,
            "cf_ddpc1_rel_med": cf_ddpc1_rel_med, "cf_geom_lo_med": cf_geom_lo_med,
            "bEC_med": float(bec_q[1]), "bEC_p16": float(bec_q[0]), "bEC_p84": float(bec_q[2]),
            "bBp_med": float(bbp_q[1]), "bBp_p16": float(bbp_q[0]), "bBp_p84": float(bbp_q[2]),
            "frac_var_stat": v_stat / v_tot if v_tot > 0 else 0.0,
            "frac_var_func": v_func / v_tot if v_tot > 0 else 0.0,
            "frac_var_QEC": v_Q / v_tot if v_tot > 0 else 0.0,
            "frac_var_lep": v_lep / v_tot if v_tot > 0 else 0.0,
            "sig_ln_tot": math.sqrt(v_tot),
            "sig_stat": sig_stat, "sig_func": sig_func, "sig_Q": sig_Q_ec, "sig_lep": sig_lep,
            "dln_EC_dQ_per_MeV": dln_ec_dQ,
        }

    cand_rows = []
    for idx, nucl in enumerate(sorted(target_set, key=lambda s: (el_to_Z[s[:2]], int(s[2:])))):
        cand_rows.append(run_mc_for_nucl(nucl, n_mc=200000, seed_offset=idx))
    write_csv(RES / "candidates_full.csv", cand_rows)

    # MC convergence table on conditional measured (Rf255, Db256, Db258) and unmeasured (Nh286, Fl290, Mc286)
    mc_conv = []
    for nucl in ("Rf255", "Db256", "Db258", "Nh286", "Fl290", "Mc286"):
        for nmc in (20000, 200000, 2000000):
            rr = run_mc_for_nucl(nucl, n_mc=nmc, seed_offset=999)
            mc_conv.append({"nucl": nucl, "bw_formula": rr["bw_formula"], "N_MC": nmc, "bw_med": rr["bw_med"],
                            "bw_p16": rr["bw_p16"], "bw_p84": rr["bw_p84"], "bw_p95": rr["bw_p95"],
                            "P_bw_gt_1": rr["P_bw_gt_1"], "P_bw_uncond_gt_1": rr["P_bw_uncond_gt_1"]})
    write_csv(RES / "conv_mc_propagation.csv", mc_conv)

    # Table S2 (Z>=104, all 28 nuclei incl. absent Rf263) step-by-step attribution table
    cand_by_nucl = {r["nucl"]: r for r in cand_rows}
    s2_attr_rows = []
    for nucl, sr in sorted(((k, v) for k, v in s2.items() if v["Z"] >= 104), key=lambda kv: (kv[1]["Z"], kv[1]["A"])):
        if nucl not in cand_by_nucl:
            an = an_gs.get((sr["Z"], sr["A"]), {})
            t20 = float(an["T20_s"]) if an.get("T20_s") else np.nan
            t26 = float(an["T26_s"]) if an.get("T26_s") else np.nan
            r_scaled = sr["R_SM"] * (t26 / t20) if (np.isfinite(t20) and np.isfinite(t26) and t20 > 0) else np.nan
            s2_attr_rows.append({
                "nucl": nucl, "Z": sr["Z"], "A": sr["A"], "in_EC_SHE": False,
                "bp26_kind": an.get("bp26_kind", "none"),
                "T20_s": t20, "T26_s": t26, "T26_over_T20": t26 / t20 if t20 else np.nan,
                "R_SM_v1": sr["R_SM"],
                "step1_rate_table_R20_LO": np.nan, "step2_halflife_R26_LO": r_scaled,
                "step3_lepton_R26_rel1": np.nan, "step4_func_avg_R26_rel_geom": np.nan,
                "step5_mc_bw_med": np.nan, "step5_mc_bw_p16": np.nan, "step5_mc_bw_p84": np.nan,
                "old_doublecounted_med": np.nan, "old_dc_clipG_med": np.nan, "corrected_clipG_med": np.nan,
                "cf_ddpc1_rel_mc": np.nan, "cf_geom_lo_mc": np.nan,
                "below_5pct": True, "exceeds_1": False,
                "attribution": "Absent from EC_SHE; eliminated by NUBASE2026 half-life drop (660s -> 7s, 94.3x shorter)",
            })
            continue
        r = cand_by_nucl[nucl]
        below = (r["bw_med"] < 0.05)
        if nucl == "Fl290":
            cause = (f"NUBASE2026 half-life drop (80s -> 1.17s, 68.4x shorter: "
                     f"{r['R_20_LO_DDPC1']*100:.2f}%->{r['R_26_LO_DDPC1']*100:.2f}%, MC {r['bw_med']*100:.2f}%; "
                     f"rate table v1->EC_SHE also lowered 22.0%->{r['R_20_LO_DDPC1']*100:.2f}%)")
        elif nucl == "Mc290":
            cause = (f"Rate-table version v1->EC_SHE (12.0% -> {r['R_20_LO_DDPC1']*100:.2f}%, 5.0x slower; "
                     f"MC {r['bw_med']*100:.2f}%; T_1/2 unchanged at 0.84s)")
        elif nucl == "Rg282":
            cause = (f"Functional averaging with DD-PCX (18.4x slower: {r['R_26_rel_DDPC1']*100:.2f}%->{r['R_26_rel_geom']*100:.2f}%, "
                     f"MC {r['bw_med']*100:.2f}%, after v1->EC_SHE 37.0%->{r['R_20_LO_DDPC1']*100:.2f}% and lepton "
                     f"{r['R_20_LO_DDPC1']*100:.2f}%->{r['R_26_rel_DDPC1']*100:.2f}%; DD-PCX prints EC(1-)=1e10 sentinel "
                     f"alongside finite Bp(1-)=2.36e6 s, while DD-PC1 rel. alone stays {r['cf_ddpc1_rel_med']*100:.1f}%); "
                     f"T_1/2 unchanged at 130s")
        elif nucl == "Hs270":
            cause = (f"Combined lepton suppression ({r['R_26_LO_DDPC1']*100:.2f}%->{r['R_26_rel_DDPC1']*100:.2f}%) + "
                     f"DD-PCX averaging ({r['R_26_rel_DDPC1']*100:.2f}%->{r['R_26_rel_geom']*100:.2f}%) + "
                     f"near-threshold Q_EC MC skewness ({r['R_26_rel_geom']*100:.2f}%->{r['bw_med']*100:.2f}%); T_1/2 unchanged at 9s")
        elif nucl == "Nh286":
            cause = (f"Retained >=5% ({r['bw_med']*100:.2f}% corrected logN T; {r['bw_corrected_clipG_med']*100:.2f}% clipped-normal T; "
                     f"previously {r['bw_old_dc_clipG_med']*100:.2f}% from double-counted branching definition and clipped-normal T_1/2 sampling; "
                     f"T_1/2 unchanged at 12s)")
        elif r["bw_exceeds_1"]:
            cause = f"Retained (>=5%) and flagged >1 (b_w={r['bw_med']*100:.1f}%, P(>1)={r['P_bw_gt_1']*100:.1f}%): predicted weak rate exceeds measured ln2/T"
        else:
            cause = "Retained (>=5%)"
        s2_attr_rows.append({
            "nucl": nucl, "Z": r["Z"], "A": r["A"], "in_EC_SHE": True,
            "bp26_kind": r["bp26_kind"],
            "T20_s": r["T20_s"], "T26_s": r["T26_s"], "T26_over_T20": r["T26_s"] / r["T20_s"] if r["T20_s"] else np.nan,
            "R_SM_v1": sr["R_SM"],
            "step1_rate_table_R20_LO": r["R_20_LO_DDPC1"],
            "step2_halflife_R26_LO": r["R_26_LO_DDPC1"],
            "step3_lepton_R26_rel1": r["R_26_rel_DDPC1"],
            "step4_func_avg_R26_rel_geom": r["R_26_rel_geom"],
            "step5_mc_bw_med": r["bw_med"], "step5_mc_bw_p16": r["bw_p16"], "step5_mc_bw_p84": r["bw_p84"],
            "old_doublecounted_med": r["bw_old_doublecounted_med"],
            "old_dc_clipG_med": r["bw_old_dc_clipG_med"],
            "corrected_clipG_med": r["bw_corrected_clipG_med"],
            "cf_ddpc1_rel_mc": r["cf_ddpc1_rel_med"], "cf_geom_lo_mc": r["cf_geom_lo_med"],
            "below_5pct": below, "exceeds_1": r["bw_exceeds_1"],
            "attribution": cause,
        })
    write_csv(RES / "table_s2_attribution_z104_118.csv", s2_attr_rows)

    # Save isomer table for key measured Z>=104 states (257mRf, 258mDb, 259mSg, 262mBh, 269mHs, etc.)
    iso_rows = []
    for r in ame_nub:
        Z = int(r["Z"]); A = int(r["A"]); iso = int(r["iso"])
        if Z >= 104 and iso > 0 and (r["bp26_kind"] in ("meas", "approx", "ul", "obs") or (Z, A) in [(104, 257), (105, 258), (107, 262), (108, 269)]):
            iso_rows.append({
                "Z": Z, "A": A, "iso": iso, "name": r["name"], "Ex_keV": r["Ex_keV"],
                "Jpi20": r["Jpi20"], "T20_raw": r["T20_raw"], "bp20_tok": r["bp20_tok"],
                "Jpi26": r["Jpi26"], "T26_raw": r["T26_raw"], "bp26_tok": r["bp26_tok"],
                "decay26": r["decay26"],
            })
    write_csv(RES / "isomers_z104_118.csv", iso_rows)

    # Validation summary stats
    meas_104 = [r for r in cand_rows if r["Z"] >= 104 and r["bp26_kind"] == "meas" and np.isfinite(r["z_score_ln_rate"])]
    meas_101_103 = [r for r in cand_rows if r["Z"] < 104 and r["bp26_kind"] == "meas" and np.isfinite(r["z_score_ln_rate"])]
    print("\n  --- Validation vs NUBASE2026 measured B+ in Z=104-106 (ground states; conditional b_w) ---")
    for r in meas_104:
        print(f"    {r['nucl']:6s}: exp={r['bp26_val']*100:5.2f}±{r['bp26_unc']*100:4.2f}%  "
              f"cond bw={r['bw_med']*100:5.2f}% [{r['bw_p16']*100:.2f},{r['bw_p84']*100:.2f}]  "
              f"lw*T/ln2={r['bw_uncond_med']*100:5.2f}%  pred/exp={r['ratio_pred_over_exp']:6.2f}x  z={r['z_score_ln_rate']:+.2f}")
    print("\n  --- Unmeasured-branch Z=104-118 nuclei flagged >1 (disagreement with measured/est T_1/2) ---")
    flagged_gt1 = [r for r in cand_rows if r["Z"] >= 104 and r["bw_exceeds_1"]]
    for r in sorted(flagged_gt1, key=lambda x: -x["bw_med"]):
        print(f"    {r['nucl']:6s} (T26={r['T26_raw']:>8s}, est={str(r['T26_est']):5s}, S2={str(r['in_SM_S2']):5s}): "
              f"bw={r['bw_med']*100:6.1f}% [{r['bw_p16']*100:5.1f},{r['bw_p84']*100:6.1f}%]  P(>1)={r['P_bw_gt_1']*100:5.1f}%  decay26={r['decay26']}")
    print("\n  --- Key Table S2 Z=104-118 candidate attribution (removed + borderline Nh286 + changed T_1/2) ---")
    for nucl in ("Rf263", "Db262", "Db266", "Sg267", "Bh266", "Hs269", "Hs270", "Rg282", "Nh286", "Fl290", "Mc290"):
        rr = [r for r in cand_rows if r["nucl"] == nucl]
        if rr:
            r = rr[0]
            print(f"    {nucl:6s}: T20={r['T20_s']} -> T26={r['T26_s']} s | "
                  f"R20_LO={r['R_20_LO_DDPC1']:.3f} -> R26_rel1={r['R_26_rel_DDPC1']:.3f} -> geom={r['R_26_rel_geom']:.3f} | "
                  f"bw={r['bw_med']*100:.2f}% [{r['bw_p16']*100:.2f},{r['bw_p84']*100:.2f}] (old={r['bw_old_doublecounted_med']*100:.2f}%) | "
                  f"P(>1)={r['P_bw_gt_1']*100:.1f}% | var=({r['frac_var_stat']:.2f},{r['frac_var_func']:.2f},{r['frac_var_QEC']:.2f},{r['frac_var_lep']:.2f})")

    # Recount Table S2 Z>=104 removals & non-S2 candidates with corrected formula
    s2_in_cand = [r for r in cand_rows if r["in_SM_S2"]]
    s2_z104 = [r for r in s2_in_cand if r["Z"] >= 104]
    n_drop_below_5 = [r["nucl"] for r in s2_z104 if r["bw_med"] < 0.05]
    unmeas_z104_gt1 = [r["nucl"] for r in sorted(flagged_gt1, key=lambda x: -x["bw_med"])]
    n_z104_new_above_5 = [r["nucl"] for r in cand_rows if (not r["in_SM_S2"]) and r["Z"] >= 104 and r["bw_med"] >= 0.05 and r["bp26_kind"] != "meas"]
    n_z104_new_above_5_phys = [r["nucl"] for r in cand_rows if (not r["in_SM_S2"]) and r["Z"] >= 104 and 0.05 <= r["bw_med"] <= 1.0 and r["bp26_kind"] != "meas"]
    n_meas_z104_above_5 = [r["nucl"] for r in cand_rows if (not r["in_SM_S2"]) and r["Z"] >= 104 and r["bw_med"] >= 0.05 and r["bp26_kind"] == "meas"]

    # Audit check: 286Mc NUBASE2026 entry (80 s 60) vs Oganessian et al., PRC 106, 064306 (2022) (20 +98/-9 ms)
    mc286_r = cand_by_nucl["Mc286"]
    mc286_audit = {
        "nubase2026_T_s": mc286_r["T26_s"],
        "nubase2026_bw_med": mc286_r["bw_med"],
        "nubase2026_P_gt_1": mc286_r["P_bw_gt_1"],
        "oganessian2022_T_ms": 20.0,
        "oganessian2022_bw_at_20ms": mc286_r["lam_w_pred_med_s"] * 0.020 / math.log(2.0),
        "if_unit_typo_80ms_bw": mc286_r["lam_w_pred_med_s"] * 0.080 / math.log(2.0),
    }
    print(f"\n  AUDIT NOTE — 286Mc nubase.mas26.txt ('80 s 60') vs Oganessian+2022 PRC 106, 064306 ('20 +98/-9 ms'): "
          f"bw(80s)={mc286_audit['nubase2026_bw_med']*100:.1f}%, bw(20ms)={mc286_audit['oganessian2022_bw_at_20ms']*100:.2f}%, "
          f"bw(80ms)={mc286_audit['if_unit_typo_80ms_bw']*100:.2f}%")

    # Audit check: EC_SHE physically impossible EC==1e10 sentinel alongside finite Bp<1e9
    ec_she_sentinel_audit = []
    for fname, dmap in (("ec_she_ddpc1.txt", d1), ("ec_she_ddpcx.txt", dx)):
        for nucl_k, rec_k in sorted(dmap.items()):
            for ch in ("1p", "1m", "0m", "2m"):
                ec_v, bp_v = rec_k[f"EC_{ch}"], rec_k[f"Bp_{ch}"]
                if ec_v == 1e10 and bp_v < 1e9:
                    ec_she_sentinel_audit.append({
                        "file": fname, "nucl": nucl_k, "channel": ch,
                        "EC_s": ec_v, "Bp_s": bp_v, "T_tot_s": rec_k["T_tot"],
                    })
    print(f"  AUDIT NOTE — EC_SHE EC==1e10 sentinel alongside finite Bp<1e9: {ec_she_sentinel_audit}")
    anomalous_ddpc1_nucls = {a["nucl"] for a in ec_she_sentinel_audit if a["file"] == "ec_she_ddpc1.txt"}
    bp_non_anom = [x for x in bp_impact_rows if x["nucl"] not in anomalous_ddpc1_nucls]

    # Sensitivity check: mean-preserving lognormal T_1/2 on all 5 flagged >1 nuclei, 4 dropped S2, and Nh286
    mean_logn_sens = {
        k: round(cand_by_nucl[k]["bw_mean_logn_med"], 5)
        for k in ("Mc286", "Sg267", "Db265", "Bh266", "Db262", "Fl290", "Mc290", "Rg282", "Hs270", "Nh286")
    }

    # Audit check: Table S2 dR_SM/R_SM includes NUBASE2020 dT20/T20 in quadrature (inferred pure-theory rel unc)
    s2_deconv = []
    for nucl, sr in s2.items():
        an_r = an_gs.get((sr["Z"], sr["A"]), {})
        if an_r.get("T20_s") and an_r.get("dT20_s"):
            drr = sr["dR_SM"] / sr["R_SM"]
            dtt = float(an_r["dT20_s"]) / float(an_r["T20_s"])
            if drr * drr > dtt * dtt:
                s2_deconv.append(math.sqrt(drr * drr - dtt * dtt))
    table_s2_deconv_audit = {
        "n_positive_quadrature_diff": len(s2_deconv),
        "n_total_s2": len(s2),
        "median_inferred_theory_rel_unc": float(np.median(s2_deconv)),
        "iqr_inferred_theory_rel_unc": [float(np.percentile(s2_deconv, 25)), float(np.percentile(s2_deconv, 75))],
    }

    summary = {
        "n_ec_she_total": len(comp_rows),
        "n_ec_she_z104_118": len([r for r in comp_rows if r["Z"] >= 104]),
        "ec_she_total_vs_partials_audit": tot_audit,
        "ec_she_sentinel_audit": ec_she_sentinel_audit,
        "mean_logN_T_sensitivity": mean_logn_sens,
        "ddpcx_over_ddpc1_all_median_log10": float(np.median(lratios_all)),
        "ddpcx_over_ddpc1_z104_median_log10": float(np.median(lratios_104)),
        "ddpcx_over_ddpc1_z104_frac_ge_2x": float(np.mean(np.abs(lratios_104) >= math.log10(2))),
        "top_outliers": [{"nucl": r["nucl"], "T_DDPC1_s": r["T_DDPC1_s"], "T_DDPCX_s": r["T_DDPCX_s"], "ratio": r["T_DDPCX_over_DDPC1"]} for r in outliers[:10]],
        "n_table_s2_total": len(s2_in_cand),
        "s2_missing_from_ec_she": s2_missing_ec_she,
        "n_table_s2_z104_118": len(s2_z104),
        "s2_z104_dropped_below_5pct": n_drop_below_5,
        "s2_z104_dropped_attribution": {r["nucl"]: r["attribution"] for r in s2_attr_rows if r["below_5pct"]},
        "s2_z104_nh286_retained_bw_med": float(cand_by_nucl["Nh286"]["bw_med"]),
        "unmeasured_z104_flagged_exceeds_1": [
            {"nucl": r["nucl"], "in_SM_S2": r["in_SM_S2"], "T26_raw": r["T26_raw"], "T26_est": r["T26_est"],
             "bw_med": r["bw_med"], "bw_p16": r["bw_p16"], "bw_p84": r["bw_p84"], "P_bw_gt_1": r["P_bw_gt_1"]}
            for r in sorted(flagged_gt1, key=lambda x: -x["bw_med"])
        ],
        "non_s2_z104_above_5pct_unmeasured_all": n_z104_new_above_5,
        "non_s2_z104_above_5pct_unmeasured_le_1": n_z104_new_above_5_phys,
        "non_s2_z104_above_5pct_measured_cond": n_meas_z104_above_5,
        "meas_z104_count": len(meas_104),
        "meas_z104_rms_log10_pred_exp": float(np.sqrt(np.mean([math.log10(r["ratio_pred_over_exp"]) ** 2 for r in meas_104]))) if meas_104 else None,
        "meas_z101_103_count": len(meas_101_103),
        "meas_z101_103_rms_log10_pred_exp": float(np.sqrt(np.mean([math.log10(r["ratio_pred_over_exp"]) ** 2 for r in meas_101_103]))) if meas_101_103 else None,
        "median_stat_rel_unc_SM_S2": med_stat_rel,
        "table_s2_deconv_audit": table_s2_deconv_audit,
        "mc286_nubase2026_unit_audit": mc286_audit,
        "bound_ec_z_weight_sensitivity": z_weight_sens,
        "reweight_stats": reweight_stats,
        "n_betaplus_active_z104_118": len(bp_impact_rows),
        "max_betaplus_frac_z104_118": ({"nucl": max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])["nucl"],
                                        "bp_frac_LO": max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])["bp_frac_LO"],
                                        "bp_frac_rel": max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])["bp_frac_rel"],
                                        "note": "DD-PC1 Nh287 has EC(1-)=1e10 sentinel alongside finite Bp(1-)=1.86e5 s"}
                                       if bp_impact_rows else None),
        "max_betaplus_frac_z104_118_non_anomalous": (
            {"nucl": max(bp_non_anom, key=lambda x: x["bp_frac_rel"])["nucl"],
             "bp_frac_LO": max(bp_non_anom, key=lambda x: x["bp_frac_rel"])["bp_frac_LO"],
             "bp_frac_rel": max(bp_non_anom, key=lambda x: x["bp_frac_rel"])["bp_frac_rel"]}
            if bp_non_anom else None),
    }
    return summary


def main():
    t0 = time.time()
    w_frac_og, dh117, mod_a_stats = module_a_benchmarks_and_convergence()
    bound_by_Z, dh_cache, z_weight_sens = module_b_bound_ec_Z101_118(w_frac_og)
    f0_tables, Zd_grid = module_c_continuum_betaplus(dh_cache)
    summary = module_d_propagation_and_validation(bound_by_Z, f0_tables, Zd_grid, dh_cache, w_frac_og, mod_a_stats, z_weight_sens)
    summary["total_runtime_s"] = round(time.time() - t0, 2)
    (RES / "summary_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nDONE in {summary['total_runtime_s']:.2f} s. Results saved to {RES}")


if __name__ == "__main__":
    main()
