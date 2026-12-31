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
  Module D: Multi-functional (DD-PC1 vs DD-PCX, excluding unphysical EC==1e10 & Bp<1e9
            placeholder rows) comparison, AME2020->AME2026 & Q_EC sensitivity, variance
            decomposition (using published PRC 111, L051305 residual-interaction stat
            uncertainties from ravlic_no_stat_unc.txt), MC propagation to weak branching
            fractions (lambda_w*T/ln2 for unmeasured-branch nuclei with >1 flagged as
            disagreement with data; conditional lambda_w/(lambda_strong+lambda_w) from the
            measured branch for measured nuclei), comparison against published Phys. Rev. C
            111, L051305 Table S2 (plus arXiv:2409.04620v1 bridge), and validation against
            NUBASE2020/NUBASE2026 experimental branches & upper limits.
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


def exact_point_dirac_BB_mp(Z_eff: float, W: float, R_nat: float) -> dict:
    """Exact 40-digit mpmath point-Coulomb Dirac-Coulomb Behrens-Buehring functions
    F0 (= L0_abs), M0_abs, N0_abs, and lambda_2 evaluated at r = R_nat."""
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

    gm1, fm1 = gf_R(-1)
    gp1, fp1 = gf_R(+1)
    gm2, _ = gf_R(-2)
    _, fp2 = gf_R(+2)
    pf = float(p)
    F0 = (gm1 * gm1 + fp1 * fp1) / (2.0 * pf * pf)
    M0_abs = (fm1 * fm1 + gp1 * gp1) / (2.0 * pf * pf * R_nat * R_nat)
    N0_abs = (fm1 * gm1 - gp1 * fp1) / (2.0 * pf * pf * R_nat)
    lam2 = (gm2 * gm2 + fp2 * fp2) / (((pf * R_nat) ** 2 / 9.0) * (gm1 * gm1 + fp1 * fp1))
    return {"F0": F0, "M0_abs": M0_abs, "N0_abs": N0_abs, "lam2": lam2}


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

    # A4b. Validate bound-EC DHFS screening & reweighting on all 13 GT_1p benchmarks (Fe50, Pd96, Dy150, Og282-300)
    gt_r = [r for r in bench_all if r["tree"] == "calculations_R" and r["mode"] == "GT_1p"]
    gt_rows = []
    for row in gt_r:
        Z_g = int(row["Z"]); A_g = int(row["A"]); nucl_g = row["nucl"]
        R_g = (R_og * (A_g / 294.0) ** (1.0 / 3.0)) if Z_g == 118 else (1.2 * (A_g ** (1.0 / 3.0)))
        R_g_nat = R_g / da.LAM_C_FM
        r_g_rms = math.sqrt(3.0 / 5.0) * R_g_nat
        s_orbs = [(1, -1), (2, -1), (3, -1), (4, -1)] if Z_g >= 46 else [(1, -1), (2, -1), (3, -1)]
        ru_g, _, _, ou_g = da.solve_unscreened_dirac(Z_g, A_g, s_orbs, "uniform", R_unif_fm=R_g, r_max_a0=2.0, N=1501)
        dh_g = da.solve_dhfs_atom(Z_g, A_g, "uniform", R_unif_fm=R_g, r_max_a0=25.0, N=1501, alpha_ex=1.0)
        rd_g = dh_g["r"]
        mu_g = ru_g <= R_g_nat; md_g = rd_g <= R_g_nat
        ws_g = {k: float(ou_g[k][1][0] / ru_g[0]) ** 2 for k in s_orbs}
        wsum_g = sum(ws_g.values())
        m_lo_rms_g = m_lo_vol_g = m_d_rms_g = 0.0
        for k in s_orbs:
            wf_g = ws_g[k] / wsum_g
            au_g = (ou_g[k][1] / ru_g) ** 2; ad_g = (dh_g["orbitals"][k][1] / rd_g) ** 2
            ru_v = float(np.interp(r_g_rms, ru_g, au_g)) / ws_g[k]
            rd_v = float(np.interp(r_g_rms, rd_g, ad_g)) / ws_g[k]
            vd_g = float(np.trapezoid(ad_g[md_g] * rd_g[md_g] ** 3, x=np.log(rd_g[md_g])) /
                         np.trapezoid(rd_g[md_g] ** 3, x=np.log(rd_g[md_g]))) / ws_g[k]
            m_lo_rms_g += wf_g * rd_v
            m_lo_vol_g += wf_g * vd_g
            m_d_rms_g += wf_g * (rd_v / ru_v)
        ex_ml_g = float(row["ratio_M_LO"]); ex_md_g = float(row["ratio_M_D"])
        gt_rows.append({
            "nucl": nucl_g, "Z": Z_g, "A": A_g,
            "ex_M_LO": ex_ml_g, "ex_M_D": ex_md_g,
            "rw_rms_M_LO": m_lo_rms_g, "rw_vol_M_LO": m_lo_vol_g, "rw_rms_M_D": m_d_rms_g,
            "err_rms_M_LO_pct": (m_lo_rms_g / ex_ml_g - 1.0) * 100.0,
            "err_vol_M_LO_pct": (m_lo_vol_g / ex_ml_g - 1.0) * 100.0,
            "err_rms_M_D_pct": (m_d_rms_g / ex_md_g - 1.0) * 100.0,
        })
    write_csv(RES / "bench_reweight_gt.csv", gt_rows)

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
        "gt_reweight_Z46_118_M_D_max_abs_pct": float(max(abs(r["err_rms_M_D_pct"]) for r in gt_rows if r["Z"] >= 46)),
        "gt_reweight_og290_M_LO_err_pct": float([r["err_rms_M_LO_pct"] for r in gt_rows if r["nucl"] == "Og290"][0]),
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

    # QED one-loop finite-nucleus Uehling vacuum-polarization audit:
    # 1. Benchmark on hydrogenic U^{91+} (Z=92, r_rms=5.857 fm) vs Johnson & Soff (ADNDT 33, 405, 1985: -93.6 eV)
    r_u92, dt_u92 = da.make_log_grid(1e-4, 2.0, 2001)
    R_u92_fm = math.sqrt(5.0 / 3.0) * 5.857
    R_u92_nat = R_u92_fm / da.LAM_C_FM
    _, _, Vu92, out_u92 = da.solve_unscreened_dirac(92, 238, [(1, -1)], "uniform", R_unif_fm=R_u92_fm, r_max_a0=2.0, N=2001)
    Vvp_u92_64 = da.uehling_potential_uniform(r_u92, 92, R_u92_nat, electron_sign=-1, n_quad=64, u_max=10.0)
    Vvp_u92_128 = da.uehling_potential_uniform(r_u92, 92, R_u92_nat, electron_sign=-1, n_quad=128, u_max=12.0)
    vp_quad_rel_diff = float(np.max(np.abs(Vvp_u92_64[r_u92 < 10.0] - Vvp_u92_128[r_u92 < 10.0]) / np.maximum(np.abs(Vvp_u92_128[r_u92 < 10.0]), 1e-30)))
    e_u0, Pu0, Qu0 = out_u92[(1, -1)]
    dE_u92_1st_eV = float(np.trapezoid((Pu0 * Pu0 + Qu0 * Qu0) * Vvp_u92_64 * r_u92, dx=dt_u92) * da.ME_MEV * 1e6)
    rh_u92 = np.sqrt(r_u92[:-1] * r_u92[1:])
    Vu92_h = da.make_nuclear_potential(rh_u92, 92, 238, "uniform", R_unif_fm=R_u92_fm, electron_sign=-1)
    Vvp_u92_h = da.uehling_potential_uniform(rh_u92, 92, R_u92_nat, electron_sign=-1, n_quad=64, u_max=10.0)
    e_u1, _, _ = da.solve_bound_orbital(r_u92, dt_u92, Vu92 + Vvp_u92_64, Vu92_h + Vvp_u92_h, 1, -1, eps_guess=e_u0)
    dE_u92_all_eV = float((e_u1 - e_u0) * da.ME_MEV * 1e6)

    # 2. Full-SCF DHFS + Uehling bound-EC shift across Z=104, 108, 112, 114, 118
    qed_bound_Z = {}
    for Z_q in (104, 108, 112, 114, 118):
        A_q, R_q, dh_base = dh_cache[Z_q]
        r_rms_q = math.sqrt(3.0 / 5.0) * R_q / da.LAM_C_FM
        dh_vp = da.solve_dhfs_atom(Z_q, A_q, "uniform", R_unif_fm=R_q, r_max_a0=25.0, N=1501,
                                   alpha_ex=1.0, mix=0.35, max_scf=120, include_uehling=True)
        rb, rv = dh_base["r"], dh_vp["r"]
        sub_pct = {}
        tot_w0 = tot_w1 = 0.0
        for (n_q, k_q) in orbs_ec:
            lbl_q = da.ravlic_orbital_label(n_q, k_q)
            wf_q = w_frac_og[lbl_q]
            _, Pb, Qb, _ = dh_base["orbitals"][(n_q, k_q)]
            _, Pv, Qv, _ = dh_vp["orbitals"][(n_q, k_q)]
            ab = float(np.interp(r_rms_q, rb, ((Pb / rb) if k_q < 0 else (Qb / rb)) ** 2))
            av = float(np.interp(r_rms_q, rv, ((Pv / rv) if k_q < 0 else (Qv / rv)) ** 2))
            if lbl_q in ("1s1_2", "2s1_2", "1p1_2"):
                sub_pct[lbl_q] = round((av / ab - 1.0) * 100.0, 3)
            tot_w0 += wf_q * ab
            tot_w1 += wf_q * av
        dE1s_keV = (dh_vp["orbitals"][(1, -1)][0] - dh_base["orbitals"][(1, -1)][0]) * da.ME_MEV * 1000.0
        # Include phase-space q_x^2 shift at Q_EC = 4.0 MeV using orbital weights
        ec_wf_pct = (tot_w1 / tot_w0 - 1.0) * 100.0
        qed_bound_Z[f"Z{Z_q}"] = {
            "A": A_q, "converged": dh_vp["converged"], "n_scf": dh_vp["n_scf"],
            "dE_1s_keV": round(float(dE1s_keV), 3),
            "d_psi2_1s_pct": sub_pct["1s1_2"],
            "d_psi2_2s_pct": sub_pct["2s1_2"],
            "d_psi2_2p1_pct": sub_pct["1p1_2"],
            "d_ec_weighted_pct": round(float(ec_wf_pct), 3),
        }

    # 3. Continuum beta+ Uehling Klein-zone check (Z=26, 66, 104, 118)
    rc_q, dtc_q = da.make_log_grid(1e-4, 25.0, 1501)
    rc_qh = np.sqrt(rc_q[:-1] * rc_q[1:])
    qed_cont_bp = {}
    for Z_c, A_c, W_c in ((26, 56, 6.0), (66, 150, 2.0), (104, 260, 2.0), (118, 294, 2.0), (118, 294, 6.0)):
        R_c_fm = 1.2 * (A_c ** (1.0 / 3.0))
        R_c_nat = R_c_fm / da.LAM_C_FM
        Vp_c = da.make_nuclear_potential(rc_q, Z_c, A_c, "uniform", R_unif_fm=R_c_fm, electron_sign=+1)
        Vp_ch = da.make_nuclear_potential(rc_qh, Z_c, A_c, "uniform", R_unif_fm=R_c_fm, electron_sign=+1)
        Vvp_c = da.uehling_potential_uniform(rc_q, Z_c, R_c_nat, electron_sign=+1)
        Vvp_ch = da.uehling_potential_uniform(rc_qh, Z_c, R_c_nat, electron_sign=+1)
        f_b = da.continuum_F0_L0_F1(rc_q, dtc_q, Vp_c, Vp_ch, W_c, R_c_nat, Z_c, float(Z_c), 600.0, 40)["F0_rel"]
        f_v = da.continuum_F0_L0_F1(rc_q, dtc_q, Vp_c + Vvp_c, Vp_ch + Vvp_ch, W_c, R_c_nat, Z_c, float(Z_c), 600.0, 40)["F0_rel"]
        qed_cont_bp[f"Z{Z_c}_W{W_c:.1f}"] = {
            "dF0_pct": round((f_v / f_b - 1.0) * 100.0, 3),
            "r_klein_lamC": round(da.ALPHA * Z_c / (W_c + 1.0), 3),
        }
    qed_uehling_audit = {
        "u91_benchmark_1st_order_eV": round(dE_u92_1st_eV, 3),
        "u91_benchmark_all_orders_eV": round(dE_u92_all_eV, 3),
        "u91_johnson_soff_1985_eV": -93.6,
        "quadrature_64_vs_128_max_rel_diff": round(vp_quad_rel_diff, 8),
        "bound_dhfs_uehling_by_Z": qed_bound_Z,
        "continuum_betaplus_uehling_klein_zone": qed_cont_bp,
    }
    print(f"  QED Uehling audit: U91+ 1st={dE_u92_1st_eV:.3f} eV (ref -93.6 eV); "
          f"DHFS+Uehling EC shift Z=104 {qed_bound_Z['Z104']['d_ec_weighted_pct']:+.3f}% .. Z=118 {qed_bound_Z['Z118']['d_ec_weighted_pct']:+.3f}%; "
          f"beta+ Klein-zone dF0(Z=118,W=2)={qed_cont_bp['Z118_W2.0']['dF0_pct']:+.3f}% vs (Z=26,W=6)={qed_cont_bp['Z26_W6.0']['dF0_pct']:+.3f}%")

    # 4. Relativistic Bahcall (no-hole) & Vatai (hole-state) atomic exchange-overlap audit:
    # Benchmarks Z=26 (Fe55 vs Bambynek RMP 49, 77, 1977: X_K=0.990, X_L1=1.113, X_M1=1.320), Z=54, Z=80,
    # and superheavy Z=104, 108, 114, 118 (all 7 EC subshells for exact orbital-weighted shift!)
    exov_rows = []
    exov_summary = {}
    for Z_e, A_e in ((26, 55), (54, 127), (80, 197), (104, 257), (108, 269), (114, 290), (118, 294)):
        if Z_e in dh_cache:
            A_e, R_e_fm, dh_p_e = dh_cache[Z_e]
        else:
            R_e_fm = 1.2 * (A_e ** (1.0 / 3.0))
            dh_p_e = None
        shells_e = orbs_ec if Z_e >= 104 else ((1, -1), (2, -1), (2, 1), (3, -1))
        ex_res = da.atomic_exchange_overlap_vatai(Z_e, A_e, R_e_fm, dh_parent=dh_p_e, shells=shells_e, alpha_ex=1.0)
        row_e = {
            "Z": Z_e, "A": A_e,
            "all_converged": all(v["vatai_converged"] and v["bahcall_converged"] for v in ex_res.values()),
            "X_1s_vatai": round(ex_res[(1, -1)]["X_vatai"], 5),
            "X_2s_vatai": round(ex_res[(2, -1)]["X_vatai"], 5),
            "X_2p1_vatai": round(ex_res[(2, 1)]["X_vatai"], 5),
            "X_3s_vatai": round(ex_res[(3, -1)]["X_vatai"], 5),
            "B_1s_vatai": round(ex_res[(1, -1)]["B_vatai"], 5),
            "B_2s_vatai": round(ex_res[(2, -1)]["B_vatai"], 5),
            "B_2p1_vatai": round(ex_res[(2, 1)]["B_vatai"], 5),
            "B_3s_vatai": round(ex_res[(3, -1)]["B_vatai"], 5),
            "X_1s_bahcall": round(ex_res[(1, -1)]["X_bahcall"], 5),
            "X_2s_bahcall": round(ex_res[(2, -1)]["X_bahcall"], 5),
            "X_3s_bahcall": round(ex_res[(3, -1)]["X_bahcall"], 5),
            "L1_over_K_X_vatai": round(ex_res[(2, -1)]["X_vatai"] / ex_res[(1, -1)]["X_vatai"], 5),
            "M1_over_K_X_vatai": round(ex_res[(3, -1)]["X_vatai"] / ex_res[(1, -1)]["X_vatai"], 5),
            "tot_EC_X_vatai_pct": "",
            "tot_EC_B_vatai_pct": "",
        }
        if Z_e >= 104:
            x_w = sum(w_frac_og[da.ravlic_orbital_label(*k)] * ex_res[k]["X_vatai"] for k in orbs_ec)
            b_w = sum(w_frac_og[da.ravlic_orbital_label(*k)] * ex_res[k]["B_vatai"] for k in orbs_ec)
            row_e["tot_EC_X_vatai_pct"] = round((x_w - 1.0) * 100.0, 3)
            row_e["tot_EC_B_vatai_pct"] = round((b_w - 1.0) * 100.0, 3)
        exov_rows.append(row_e)
        exov_summary[f"Z{Z_e}"] = row_e
    write_csv(RES / "bound_ec_exchange_overlap.csv", exov_rows)
    qed_uehling_audit["atomic_exchange_overlap_vatai"] = exov_summary
    print(f"  Relativistic Vatai exchange-overlap audit: Z=26 X(1s,2s,3s)=({exov_summary['Z26']['X_1s_vatai']:.4f}, {exov_summary['Z26']['X_2s_vatai']:.4f}, {exov_summary['Z26']['X_3s_vatai']:.4f}); "
          f"turnover Z=80->118 X_1s={exov_summary['Z80']['X_1s_vatai']:.4f}->{exov_summary['Z118']['X_1s_vatai']:.4f}; "
          f"total EC shift Z=104..118: X={exov_summary['Z104']['tot_EC_X_vatai_pct']:+.3f}%..{exov_summary['Z118']['tot_EC_X_vatai_pct']:+.3f}%, "
          f"B={exov_summary['Z104']['tot_EC_B_vatai_pct']:+.3f}%..{exov_summary['Z118']['tot_EC_B_vatai_pct']:+.3f}%")

    # 5. Relativistic DHFS + Vatai subshell capture ratios (L1/K, L2/L1, L/K, M/K, P_K, P_L)
    # for experimental X-ray identification of superheavy EC candidates (reusing dh_cache[Z], <0.05 s)
    ame_q26 = {}
    for ar in csv.DictReader(open(DATA / "ame_nubase_z101_118.csv")):
        if int(ar["iso"]) == 0 and ar["QEC_26_MeV"]:
            ame_q26[(int(ar["Z"]), int(ar["A"]))] = float(ar["QEC_26_MeV"])
    z_grid_ex = np.array([104, 108, 114, 118], dtype=float)
    x_interp = {
        k_s: np.array([exov_summary[f"Z{int(z_g)}"][col_s] for z_g in z_grid_ex])
        for k_s, col_s in (((1, -1), "X_1s_vatai"), ((2, -1), "X_2s_vatai"), ((2, 1), "X_2p1_vatai"), ((3, -1), "X_3s_vatai"))
    }
    sub_cases = [
        ("Rf257", 104, 257), ("Db258", 105, 258), ("Db260", 105, 260), ("Db262", 105, 262),
        ("Sg267", 106, 267), ("Bh266", 107, 266), ("Hs270", 108, 270),
        ("Rg282", 111, 282), ("Nh286", 113, 286), ("Fl290", 114, 290), ("Og294", 118, 294),
    ]
    sub_rows = []
    for nm_s, Z_s, A_s in sub_cases:
        Q_s = ame_q26.get((Z_s, A_s), 3.500)
        _, R_s_fm, dh_s = dh_cache[Z_s]
        r_s = dh_s["r"]
        r_rms_s = math.sqrt(3.0 / 5.0) * R_s_fm / da.LAM_C_FM

        def _rproxy(n_o, k_o):
            eo, Po, Qo, _ = dh_s["orbitals"][(n_o, k_o)]
            B_mev = -eo * da.ME_MEV
            q_mev = max(Q_s - B_mev, 0.0)
            amp = float(np.interp(r_rms_s, r_s, (Po / r_s) if k_o < 0 else (Qo / r_s)))
            return (amp * amp) * (q_mev * q_mev), B_mev * 1000.0

        r1s, B1s = _rproxy(1, -1)
        r2s, _ = _rproxy(2, -1)
        r2p, _ = _rproxy(2, 1)
        r3s, _ = _rproxy(3, -1)
        r3p, _ = _rproxy(3, 1)
        x1s = float(np.interp(Z_s, z_grid_ex, x_interp[(1, -1)]))
        x2s = float(np.interp(Z_s, z_grid_ex, x_interp[(2, -1)]))
        x2p = float(np.interp(Z_s, z_grid_ex, x_interp[(2, 1)]))
        x3s = float(np.interp(Z_s, z_grid_ex, x_interp[(3, -1)]))
        l1k = (r2s * x2s) / (r1s * x1s) if r1s > 0 else np.nan
        l2l1 = (r2p * x2p) / (r2s * x2s) if r2s > 0 else np.nan
        lk = (r2s * x2s + r2p * x2p) / (r1s * x1s) if r1s > 0 else np.nan
        mk = (r3s * x3s + r3p * x2p) / (r1s * x1s) if r1s > 0 else np.nan
        tot_klm = r1s * x1s + r2s * x2s + r2p * x2p + r3s * x3s + r3p * x2p
        sub_rows.append({
            "nucl": nm_s, "Z": Z_s, "A": A_s, "Q_EC_26_MeV": round(Q_s, 3), "B_1s_keV": round(B1s, 1),
            "L1_over_K": round(l1k, 4), "L2_over_L1": round(l2l1, 4),
            "L_over_K": round(lk, 4), "M_over_K": round(mk, 4),
            "P_K_pct": round(100.0 * (r1s * x1s) / tot_klm, 2),
            "P_L_pct": round(100.0 * (r2s * x2s + r2p * x2p) / tot_klm, 2),
            "P_M_pct": round(100.0 * (r3s * x3s + r3p * x2p) / tot_klm, 2),
        })
    write_csv(RES / "bound_ec_subshell_ratios.csv", sub_rows)
    og_ref_sub = {r["orb"]: r for r in csv.DictReader(open(DATA / "ravlic_og294_orbitals.csv"))}
    og_mcdf_lk = (float(og_ref_sub["2s1_2"]["lam_M"]) + float(og_ref_sub["1p1_2"]["lam_M"])) / float(og_ref_sub["1s1_2"]["lam_M"])
    og_mcdf_l2l1 = float(og_ref_sub["1p1_2"]["lam_M"]) / float(og_ref_sub["2s1_2"]["lam_M"])
    qed_uehling_audit["subshell_capture_ratios_xray"] = {
        "og294_grasp_mcdf_ref": {"L_over_K": round(og_mcdf_lk, 4), "L2_over_L1": round(og_mcdf_l2l1, 4)},
        "candidates": {r["nucl"]: r for r in sub_rows},
    }
    print(f"  X-ray subshell capture ratios (DHFS+Vatai): Og294 L/K={sub_rows[-1]['L_over_K']:.4f} (GRASP MCDF ref {og_mcdf_lk:.4f}); "
          f"Rg282 P_L={sub_rows[7]['P_L_pct']}%, Nh286 P_L={sub_rows[8]['P_L_pct']}%, Hs270 L/K={sub_rows[6]['L_over_K']:.3f}, Fl290 L/K={sub_rows[9]['L_over_K']:.3f} (P_L={sub_rows[9]['P_L_pct']}%)")
    return row_by_Z, dh_cache, z_weight_sens, qed_uehling_audit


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
    # Sensitivity check: isotopic nuclear-radius A-dependence (R(A) vs R(A_rep)) at Zd=104 and Zd=114
    rad_A_sens = {}
    for Zd_s, As_s in ((104, (252, 257, 264)), (114, (284, 290, 296))):
        dh_map = {}
        for A_s in As_s:
            R_s = 1.2 * (A_s ** (1.0 / 3.0))
            dh_s = da.solve_dhfs_atom(Zd_s, A_s, "uniform", R_unif_fm=R_s, r_max_a0=25.0, N=1501, alpha_ex=1.0)
            rd_s, dtd_s = dh_s["r"], dh_s["dt"]
            Vp_s = np.maximum(-dh_s["V_nuc"] - dh_s["V_H"], 0.0)
            Vph_s = np.interp(np.log(np.sqrt(rd_s[:-1] * rd_s[1:])), np.log(rd_s), Vp_s)
            dh_map[A_s] = (rd_s, dtd_s, Vp_s, Vph_s, R_s / da.LAM_C_FM)
        max_pct = 0.0
        for W_s in (2.0, 6.0, 10.0):
            l0s = {A_s: da.continuum_F0_L0_F1(dh_map[A_s][0], dh_map[A_s][1], dh_map[A_s][2], dh_map[A_s][3],
                                               W_s, dh_map[A_s][4], Zd_s, 0.0, 5.0 * da.A0_NAT, 40)["L0_rel"]
                   for A_s in As_s}
            a0 = As_s[1]
            max_pct = max(max_pct, abs(l0s[As_s[0]] / l0s[a0] - 1.0) * 100.0, abs(l0s[As_s[2]] / l0s[a0] - 1.0) * 100.0)
        rad_A_sens[f"Zd{Zd_s}_A{As_s[0]}_{As_s[1]}_{As_s[2]}_max_abs_pct"] = round(max_pct, 3)
    for row in ps_rows:
        if row["Z_d"] in (104, 117) and row["W0"] in (3.0, 6.0, 10.0):
            print(f"  Zd={row['Z_d']} W0={row['W0']:4.1f} (Q_EC={row['Q_EC_MeV']:.2f} MeV): "
                  f"f1_scr/pt={row['f1_scr_over_pt']:.4f}, f4_scr/pt={row['f4_scr_over_pt']:.4f}, "
                  f"1F1/pt={row['f1_1F1_over_pt']:.4f}, fin/pt={row['f1_fin_over_pt']:.4f}, "
                  f"scr/fin={row['scr_over_fin_f1']:.4f}, f2m_scr/pt={row['f2m_scr_over_pt']:.4f}")
    # Self-consistent DHFS negative-ion benchmark: Ts^- (Z_d=117, N_e=118, closed 7p3/2^4 shell)
    # verifying that rescaled-core V_H*(Z_d+1)/Z_d is a conservative upper bracket on true anion screening!
    dh117_n = da.solve_dhfs_atom(117, 294, "uniform", R_unif_fm=1.2 * (294 ** (1.0 / 3.0)), r_max_a0=25.0, N=1501, alpha_ex=1.0)
    r_an, dt_an = dh117_n["r"], dh117_n["dt"]
    log_r_an = np.log(r_an); log_rh_an = np.log(np.sqrt(r_an[:-1] * r_an[1:]))
    V_nuc_an = dh117_n["V_nuc"]; cfg_an = da.get_atomic_config(118)
    V_eff_an = dh117_n["V_eff"].copy(); V_eff_an_h = np.interp(log_rh_an, log_r_an, V_eff_an)
    eps_an_prev = {}
    for scf_an in range(80):
        rho_an = np.zeros_like(r_an); out_an = {}
        for (n_a, k_a, occ_a) in cfg_an:
            e_a, P_a, Q_a = da.solve_bound_orbital(r_an, dt_an, V_eff_an, V_eff_an_h, n_a, k_a,
                                                   eps_guess=eps_an_prev.get((n_a, k_a)), tol=1e-11)
            out_an[(n_a, k_a)] = (e_a, P_a, Q_a, occ_a)
            rho_an += occ_a * (P_a * P_a + Q_a * Q_a) / (4.0 * math.pi * r_an * r_an)
        V_H_an, V_x_an, q_an = da.hartree_slater_potential(r_an, rho_an, alpha_ex=1.0)
        V_cand_an = np.minimum(V_nuc_an + V_H_an + V_x_an, 0.0)
        rdiff_an = float(np.max(np.abs(r_an * (V_cand_an - V_eff_an)) / da.ALPHA))
        eps_an_prev = {k: out_an[k][0] for k in out_an}
        V_eff_an = 0.65 * V_eff_an + 0.35 * V_cand_an
        V_eff_an_h = np.interp(log_rh_an, log_r_an, V_eff_an)
        if scf_an >= 5 and rdiff_an < 1e-7:
            break
    R_an_nat = (1.2 * (294 ** (1.0 / 3.0))) / da.LAM_C_FM
    Vp_n117 = np.maximum(-V_nuc_an - dh117_n["V_H"], 0.0); Vp_n117_h = np.interp(log_rh_an, log_r_an, Vp_n117)
    Vp_a117 = -V_nuc_an - V_H_an; Vp_a117_h = np.interp(log_rh_an, log_r_an, Vp_a117)
    Vp_r117 = -V_nuc_an - dh117_n["V_H"] * (118.0 / 117.0); Vp_r117_h = np.interp(log_rh_an, log_r_an, Vp_r117)
    ts117_sc_anion = {
        "scf_iters": scf_an + 1, "q_tot": round(q_an, 6),
        "E_7p3_eV": round(out_an[(7, -2)][0] * da.ME_MEV * 1e6, 2),
        "VH0_neutral_keV": round(float(dh117_n["V_H"][0] * da.ME_MEV * 1000.0), 4),
        "VH0_sc_anion_keV": round(float(V_H_an[0] * da.ME_MEV * 1000.0), 4),
        "dVH0_sc_anion_eV": round(float((V_H_an[0] - dh117_n["V_H"][0]) * da.ME_MEV * 1e6), 1),
        "dVH0_rescaled_core_eV": round(float((dh117_n["V_H"][0] / 117.0) * da.ME_MEV * 1e6), 1),
        "F0_shift_pct": {},
    }
    for W_a in (1.02, 1.05, 1.148, 2.0, 6.0):
        r0_a = da.continuum_F0_L0_F1(r_an, dt_an, Vp_n117, Vp_n117_h, W_a, R_an_nat, 117, 0.0, 10.0 * da.A0_NAT, 40)
        ra_a = da.continuum_F0_L0_F1(r_an, dt_an, Vp_a117, Vp_a117_h, W_a, R_an_nat, 117, -1.0, 15.0 * da.A0_NAT, 40)
        rr_a = da.continuum_F0_L0_F1(r_an, dt_an, Vp_r117, Vp_r117_h, W_a, R_an_nat, 117, -1.0, 15.0 * da.A0_NAT, 40)
        ts117_sc_anion["F0_shift_pct"][f"W_{W_a:.3f}"] = {
            "sc_anion_vs_neut_pct": round((ra_a["F0_rel"] / r0_a["F0_rel"] - 1.0) * 100.0, 3),
            "rescaled_core_vs_neut_pct": round((rr_a["F0_rel"] / r0_a["F0_rel"] - 1.0) * 100.0, 3),
        }
    rad_A_sens["ts117_sc_anion_check"] = ts117_sc_anion
    print(f"  Self-consistent Ts^- (Z=117, Ne=118) vs Ts^0: dVH(0)={ts117_sc_anion['dVH0_sc_anion_eV']:+.1f} eV "
          f"(vs rescaled {ts117_sc_anion['dVH0_rescaled_core_eV']:+.1f} eV), F0 shifts: {ts117_sc_anion['F0_shift_pct']}")
    print(f"  Isotopic radius R(A) vs R(A_rep) sensitivity (W=2..10): {rad_A_sens['Zd104_A252_257_264_max_abs_pct']}% / {rad_A_sens['Zd114_A284_290_296_max_abs_pct']}%")

    # Exact Behrens-Buehring first-forbidden continuum beta+ Coulomb functions (L0, M0, N0, lambda_2):
    # 1. Benchmark our Magnus solver at near-point R_core=0.02 fm against 40-digit exact point-Coulomb mpmath
    r_bb_pt, dt_bb_pt = da.make_log_grid(1e-4, 25.0, 2001)
    r_bb_pth = np.sqrt(r_bb_pt[:-1] * r_bb_pt[1:])
    R_bench_nat = 7.8 / da.LAM_C_FM
    bb_bench = {}
    for Zd_b in (104, 117):
        Vp_b = da.make_nuclear_potential(r_bb_pt, Zd_b, 280, "uniform", R_unif_fm=0.02, electron_sign=+1)
        Vp_bh = da.make_nuclear_potential(r_bb_pth, Zd_b, 280, "uniform", R_unif_fm=0.02, electron_sign=+1)
        for W_b in (1.5, 5.0):
            ex_b = exact_point_dirac_BB_mp(-Zd_b, W_b, R_bench_nat)
            nm_b = da.continuum_F0_L0_F1(r_bb_pt, dt_bb_pt, Vp_b, Vp_bh, W_b, R_bench_nat, Zd_b, float(Zd_b), 600.0, 40, do_k2=True)
            pb = math.sqrt(W_b * W_b - 1.0)
            m0_n = (nm_b["fm1"] ** 2 + nm_b["gp1"] ** 2) / (2.0 * pb * pb * R_bench_nat * R_bench_nat)
            n0_n = (nm_b["fm1"] * nm_b["gm1"] - nm_b["gp1"] * nm_b["fp1"]) / (2.0 * pb * pb * R_bench_nat)
            bb_bench[f"Zd{Zd_b}_W{W_b:.1f}"] = {
                "F0_err_pct": round((nm_b["F0_rel"] / ex_b["F0"] - 1.0) * 100.0, 4),
                "M0_err_pct": round((m0_n / ex_b["M0_abs"] - 1.0) * 100.0, 4),
                "N0_err_pct": round((n0_n / ex_b["N0_abs"] - 1.0) * 100.0, 4),
                "lam2_err_pct": round((nm_b["lam2_rel"] / ex_b["lam2"] - 1.0) * 100.0, 4),
            }
    # 2. Finite-size (uniform & 2pF Fermi) and DHFS-screening ratios across Zd = 104, 108, 112, 114, 117
    ff_rows = []
    for Zd_f in (104, 108, 112, 114, 117):
        A_f, R_f_fm, dh_f = dh_cache[Zd_f]
        R_f_nat = R_f_fm / da.LAM_C_FM
        rf, dtf = dh_f["r"], dh_f["dt"]
        rfh = np.sqrt(rf[:-1] * rf[1:])
        lrf, lrfh = np.log(rf), np.log(rfh)
        Vp_u = -dh_f["V_nuc"]
        Vp_uh = np.interp(lrfh, lrf, Vp_u)
        Vp_s = np.maximum(-dh_f["V_nuc"] - dh_f["V_H"], 0.0)
        Vp_sh = np.interp(lrfh, lrf, Vp_s)
        xi_lo = da.ALPHA * Zd_f / (2.0 * R_f_nat)
        for W_f in (1.15, 2.0, 5.0, 10.0):
            ex_f = exact_point_dirac_BB_mp(-Zd_f, W_f, R_f_nat)
            pf = math.sqrt(W_f * W_f - 1.0)
            ru_f = da.continuum_F0_L0_F1(rf, dtf, Vp_u, Vp_uh, W_f, R_f_nat, Zd_f, float(Zd_f), 600.0, 40, do_k2=True)
            rs_f = da.continuum_F0_L0_F1(rf, dtf, Vp_s, Vp_sh, W_f, R_f_nat, Zd_f, 0.0, 10.0 * da.A0_NAT, 40, do_k2=True)
            M0_u = (ru_f["fm1"] ** 2 + ru_f["gp1"] ** 2) / (2.0 * pf * pf * R_f_nat * R_f_nat)
            N0_u = (ru_f["fm1"] * ru_f["gm1"] - ru_f["gp1"] * ru_f["fp1"]) / (2.0 * pf * pf * R_f_nat)
            M0_s = (rs_f["fm1"] ** 2 + rs_f["gp1"] ** 2) / (2.0 * pf * pf * R_f_nat * R_f_nat)
            N0_s = (rs_f["fm1"] * rs_f["gm1"] - rs_f["gp1"] * rs_f["fp1"]) / (2.0 * pf * pf * R_f_nat)
            L0_fs = ru_f["F0_rel"] / ex_f["F0"]
            M0_fs = M0_u / ex_f["M0_abs"]
            N0_fs = N0_u / ex_f["N0_abs"]
            ff_rows.append({
                "Z_d": Zd_f, "A_d": A_f, "W": W_f, "xi_LO": round(xi_lo, 4),
                "L0_FS_over_pt": round(L0_fs, 5),
                "M0_FS_over_pt": round(M0_fs, 5),
                "N0_FS_over_pt": round(N0_fs, 5),
                "M0_over_L0_FS_rel_pt": round(M0_fs / L0_fs, 5),
                "N0_over_L0_FS_rel_pt": round(N0_fs / L0_fs, 5),
                "M0_over_F0_FS_over_xi2": round((M0_u / ru_f["F0_rel"]) / (xi_lo * xi_lo), 5),
                "N0_over_F0_FS_over_xi": round((N0_u / ru_f["F0_rel"]) / xi_lo, 5),
                "L0_scr_over_FS": round(rs_f["F0_rel"] / ru_f["F0_rel"], 5),
                "M0_scr_over_FS": round(M0_s / M0_u, 5),
                "N0_scr_over_FS": round(N0_s / N0_u, 5),
                "lam2_scr_over_FS": round(rs_f["lam2_rel"] / ru_f["lam2_rel"], 5),
            })
    write_csv(RES / "continuum_betaplus_ff_coulomb.csv", ff_rows)
    # 2pF Fermi vs uniform at fixed r_rms for Zd=104, 117 at W=2.0
    fermi_m0_n0 = {}
    for Zd_fm in (104, 117):
        A_fm, R_fm_u, _ = dh_cache[Zd_fm]
        R_fm_nat = R_fm_u / da.LAM_C_FM
        Vu_fm = da.make_nuclear_potential(rc, Zd_fm, A_fm, "uniform", R_unif_fm=R_fm_u, electron_sign=+1)
        Vuh_fm = da.make_nuclear_potential(rch, Zd_fm, A_fm, "uniform", R_unif_fm=R_fm_u, electron_sign=+1)
        Vf_fm = da.make_nuclear_potential(rc, Zd_fm, A_fm, "fermi", R_unif_fm=R_fm_u, electron_sign=+1)
        Vfh_fm = da.make_nuclear_potential(rch, Zd_fm, A_fm, "fermi", R_unif_fm=R_fm_u, electron_sign=+1)
        p2 = math.sqrt(3.0)
        ru2 = da.continuum_F0_L0_F1(rc, dtc, Vu_fm, Vuh_fm, 2.0, R_fm_nat, Zd_fm, float(Zd_fm), 600.0, 40)
        rf2 = da.continuum_F0_L0_F1(rc, dtc, Vf_fm, Vfh_fm, 2.0, R_fm_nat, Zd_fm, float(Zd_fm), 600.0, 40)
        m0u2 = (ru2["fm1"] ** 2 + ru2["gp1"] ** 2) / (2.0 * p2 * p2 * R_fm_nat * R_fm_nat)
        m0f2 = (rf2["fm1"] ** 2 + rf2["gp1"] ** 2) / (2.0 * p2 * p2 * R_fm_nat * R_fm_nat)
        n0u2 = (ru2["fm1"] * ru2["gm1"] - ru2["gp1"] * ru2["fp1"]) / (2.0 * p2 * p2 * R_fm_nat)
        n0f2 = (rf2["fm1"] * rf2["gm1"] - rf2["gp1"] * rf2["fp1"]) / (2.0 * p2 * p2 * R_fm_nat)
        fermi_m0_n0[f"Zd{Zd_fm}_W2.0"] = {
            "dL0_pct": round((rf2["F0_rel"] / ru2["F0_rel"] - 1.0) * 100.0, 3),
            "dM0_pct": round((m0f2 / m0u2 - 1.0) * 100.0, 3),
            "dN0_pct": round((n0f2 / n0u2 - 1.0) * 100.0, 3),
        }
    continuum_ff_M0_N0_audit = {
        "point_coulomb_40digit_benchmark_Rcore_0p02fm": bb_bench,
        "summary_ranges_W1p15_to_10": {
            "Zd104_L0_FS": [min(r["L0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 104), max(r["L0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 104)],
            "Zd104_M0_FS": [min(r["M0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 104), max(r["M0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 104)],
            "Zd104_N0_FS": [min(r["N0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 104), max(r["N0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 104)],
            "Zd117_L0_FS": [min(r["L0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 117), max(r["L0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 117)],
            "Zd117_M0_FS": [min(r["M0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 117), max(r["M0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 117)],
            "Zd117_N0_FS": [min(r["N0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 117), max(r["N0_FS_over_pt"] for r in ff_rows if r["Z_d"] == 117)],
            "Zd104_M0_over_F0_rel_xi2": [min(r["M0_over_F0_FS_over_xi2"] for r in ff_rows if r["Z_d"] == 104), max(r["M0_over_F0_FS_over_xi2"] for r in ff_rows if r["Z_d"] == 104)],
            "Zd117_M0_over_F0_rel_xi2": [min(r["M0_over_F0_FS_over_xi2"] for r in ff_rows if r["Z_d"] == 117), max(r["M0_over_F0_FS_over_xi2"] for r in ff_rows if r["Z_d"] == 117)],
        },
        "fermi_2pF_vs_uniform_fixed_rrms": fermi_m0_n0,
    }
    print(f"  Behrens-Buehring FF Coulomb audit: Zd=104 M0_FS={continuum_ff_M0_N0_audit['summary_ranges_W1p15_to_10']['Zd104_M0_FS']} "
          f"(M0/F0/xi^2={continuum_ff_M0_N0_audit['summary_ranges_W1p15_to_10']['Zd104_M0_over_F0_rel_xi2']}), "
          f"Zd=117 M0_FS={continuum_ff_M0_N0_audit['summary_ranges_W1p15_to_10']['Zd117_M0_FS']} "
          f"(M0/F0/xi^2={continuum_ff_M0_N0_audit['summary_ranges_W1p15_to_10']['Zd117_M0_over_F0_rel_xi2']})")
    return f0_tables, Zd_grid, rad_A_sens, continuum_ff_M0_N0_audit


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


def load_no_stat_unc(path: Path):
    """Load published PRC 111, L051305 SM Fig. S2 residual-interaction stat uncertainties (No238-257)."""
    per_nucl = {}
    rels_1p = []
    rels_1m = []
    rels_tot = []
    for line in open(path):
        if line.strip().startswith("#") or not line.strip():
            continue
        p = line.split()
        nucl = p[0]
        ec1p, dec1p, ec1m, dec1m = float(p[3]), float(p[4]), float(p[5]), float(p[6])
        r1p = dec1p / ec1p
        r1m = dec1m / ec1m
        l1p = math.log(2.0) / ec1p
        l1m = math.log(2.0) / ec1m
        rtot = math.hypot(l1p * r1p, l1m * r1m) / (l1p + l1m)
        per_nucl[nucl] = {"rel_1p": r1p, "rel_1m": r1m, "rel_tot": rtot}
        rels_1p.append(r1p)
        rels_1m.append(r1m)
        rels_tot.append(rtot)
    return {
        "per_nucl": per_nucl,
        "med_rel_1p": float(np.median(rels_1p)),
        "med_rel_1m": float(np.median(rels_1m)),
        "min_rel_1m": float(np.min(rels_1m)),
        "max_rel_1m": float(np.max(rels_1m)),
        "med_rel_tot": float(np.median(rels_tot)),
        "min_rel_tot": float(np.min(rels_tot)),
        "max_rel_tot": float(np.max(rels_tot)),
    }


def module_d_propagation_and_validation(bound_by_Z, f0_tables, Zd_grid, dh_cache, w_frac_og, reweight_stats, z_weight_sens, rad_A_sens, qed_uehling_audit, continuum_ff_M0_N0_audit):
    print("\n=== MODULE D: Multi-functional spread, Q_EC sensitivity, MC propagation & NUBASE2026 validation ===")
    d1 = load_ec_she(DATA / "ec_she_ddpc1.txt")
    dx = load_ec_she(DATA / "ec_she_ddpcx.txt")
    # Published Phys. Rev. C 111, L051305 (2025) Table S2 (50 nuclei: 45 both-functional + 5 DD-PC1-only)
    pub_s2 = {r["nucl"]: {"Z": int(r["Z"]), "A": int(r["A"]), "el": r["el"], "nucl": r["nucl"],
                          "R_DDPC1_pub": float(r["R_DDPC1_pub"]), "R_DDPCX_pub": float(r["R_DDPCX_pub"]),
                          "consistent_both": (r["consistent_both_gt_005"] == "True")}
              for r in csv.DictReader(open(DATA / "ravlic_prc2025_table_s2.csv"))}
    # Historical arXiv:2409.04620v1 Table S2 (44 nuclei, DD-PC1, beta-minus fit)
    s2_v1 = {r["nucl"]: {"Z": int(r["Z"]), "A": int(r["A"]), "el": r["el"], "nucl": r["nucl"],
                         "R_SM": float(r["R_SM"]), "dR_SM": float(r["dR_SM"])}
             for r in csv.DictReader(open(DATA / "ravlic_table_s2.csv"))}
    no_stat = load_no_stat_unc(DATA / "ravlic_no_stat_unc.txt")
    qmod_path = DATA / "qec_multimodel_z101_118.csv"
    qmod = {r["nucl"]: r for r in csv.DictReader(open(qmod_path))} if qmod_path.exists() else {}
    ame_nub = list(csv.DictReader(open(DATA / "ame_nubase_z101_118.csv")))
    # Index ground states (iso=0) and isomers separately
    an_gs = {(int(r["Z"]), int(r["A"])): r for r in ame_nub if int(r["iso"]) == 0}

    # Element symbol -> Z
    el_to_Z = {"Md": 101, "No": 102, "Lr": 103, "Rf": 104, "Db": 105, "Sg": 106,
               "Bh": 107, "Hs": 108, "Mt": 109, "Ds": 110, "Rg": 111, "Cn": 112,
               "Nh": 113, "Fl": 114, "Mc": 115, "Lv": 116, "Ts": 117, "Og": 118}

    # D0. Audit EC_SHE for physically impossible EC==1e10 placeholders alongside finite Bp<1e9
    #     (any transition open to beta+ is necessarily open to electron capture!), plus general
    #     EC>=1e9 alongside Bp<1e9 check across all 586 rows (which additionally catches Db266 DD-PCX
    #     negligible subdominant 1+/0- channels).
    ec_she_sentinel_audit = []
    ec_she_general_anom_audit = []
    ddpc1_placeholder_nucls = set()
    ddpcx_placeholder_nucls = set()
    for fname, dmap, ph_set in (("ec_she_ddpc1.txt", d1, ddpc1_placeholder_nucls),
                                ("ec_she_ddpcx.txt", dx, ddpcx_placeholder_nucls)):
        for nucl_k, rec_k in sorted(dmap.items()):
            for ch in ("1p", "1m", "0m", "2m"):
                ec_v, bp_v = rec_k[f"EC_{ch}"], rec_k[f"Bp_{ch}"]
                if ec_v == 1e10 and bp_v < 1e9:
                    ph_set.add(nucl_k)
                    ec_she_sentinel_audit.append({
                        "file": fname, "nucl": nucl_k, "channel": ch,
                        "EC_s": ec_v, "Bp_s": bp_v, "T_tot_s": rec_k["T_tot"],
                    })
                elif ec_v >= 1e9 and bp_v < 1e9:
                    ec_she_general_anom_audit.append({
                        "file": fname, "nucl": nucl_k, "channel": ch,
                        "EC_s": ec_v, "Bp_s": bp_v, "T_tot_s": rec_k["T_tot"],
                    })
    any_placeholder_nucls = ddpc1_placeholder_nucls | ddpcx_placeholder_nucls
    print(f"  AUDIT NOTE — EC_SHE unphysical EC==1e10 alongside finite Bp<1e9: {ec_she_sentinel_audit}")

    # D1. Full 293-nucleus DD-PC1 vs DD-PCX comparison (using reconstructed 1/sum(1/partial_i)
    # to fix the 85x corrupted Total(s)=13.81s entry on Db266 in ec_she_ddpcx.txt, and excluding
    # the unphysical EC==1e10 & Bp<1e9 placeholder rows from clean functional-spread statistics!)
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
        ph1 = nucl in ddpc1_placeholder_nucls
        phx = nucl in ddpcx_placeholder_nucls
        ec1m_sent = (r1["EC_1m"] == 1e10) or (rx["EC_1m"] == 1e10)
        any_ec_sent = any((r1[f"EC_{c}"] == 1e10) or (rx[f"EC_{c}"] == 1e10) for c in ("1p", "1m", "0m", "2m"))
        comp_rows.append({
            "nucl": nucl, "Z": Z, "A": A,
            "T_DDPC1_s": t1_rec, "T_DDPCX_s": tx_rec,
            "T_DDPCX_file_s": rx["T_tot"],
            "T_DDPCX_over_DDPC1": ratio_hl,
            "log10_ratio": math.log10(ratio_hl) if ratio_hl > 0 else np.nan,
            "placeholder_ddpc1": ph1, "placeholder_ddpcx": phx,
            "placeholder_any": (ph1 or phx),
            "ec1m_sentinel_any": ec1m_sent,
            "any_ec_sentinel": any_ec_sent,
            "bp_frac_DDPC1": bp_frac_1, "bp_frac_DDPCX": (lx_bp / lx_tot if lx_tot > 0 else 0.0),
            "EC_1m_frac_DDPC1": ff1m_frac_1,
            "EC_over_Bp_DDPC1": (l1_ec / l1_bp if l1_bp > 0 else np.inf),
            "QEC_26_MeV": an.get("QEC_26_MeV", ""), "dQEC_26_MeV": an.get("dQEC_26_MeV", ""),
            "T26_s": an.get("T26_s", ""), "bp26_tok": an.get("bp26_tok", ""),
        })
    write_csv(RES / "ec_she_functional_spread.csv", comp_rows)
    if tot_audit:
        print("  AUDIT WARNING — EC_SHE Total(s) vs 1/sum(1/partials) mismatch:", tot_audit)

    # Audit Published PRC 111, L051305 Table S2 against T_NUBASE2020 / T_reconstructed(EC_SHE)
    comp_by_nucl = {r["nucl"]: r for r in comp_rows}
    pub_s2_mismatches = []
    pub_s2_both_unrounded = 0
    for nucl, pr in pub_s2.items():
        cr = comp_by_nucl[nucl]
        t20 = float(an_gs[(pr["Z"], pr["A"])]["T20_s"])
        r1_c = t20 / cr["T_DDPC1_s"]
        rx_c = t20 / cr["T_DDPCX_s"]
        if r1_c > 0.05 and rx_c > 0.05:
            pub_s2_both_unrounded += 1
        if abs(round(r1_c, 2) - pr["R_DDPC1_pub"]) > 0.011 or abs(round(rx_c, 2) - pr["R_DDPCX_pub"]) > 0.011:
            pub_s2_mismatches.append({
                "nucl": nucl, "R_DDPC1_pub": pr["R_DDPC1_pub"], "R_DDPC1_calc": round(r1_c, 3),
                "R_DDPCX_pub": pr["R_DDPCX_pub"], "R_DDPCX_calc": round(rx_c, 3),
            })

    def _spread_stats(sub):
        lr = np.array([r["log10_ratio"] for r in sub if np.isfinite(r["log10_ratio"])])
        outs = sorted([r for r in sub if r["T_DDPCX_over_DDPC1"] >= 3.0 or r["T_DDPCX_over_DDPC1"] <= 1.0 / 3.0],
                      key=lambda x: -abs(x["log10_ratio"]))
        return {
            "n": len(sub),
            "median_log10": float(np.median(lr)),
            "median_ratio": float(10.0 ** np.median(lr)),
            "iqr_log10": [float(np.percentile(lr, 25)), float(np.percentile(lr, 75))],
            "frac_ge_2x": float(np.mean(np.abs(lr) >= math.log10(2.0))),
            "n_outliers_ge_3x": len(outs),
            "outliers_ge_3x": [
                {"nucl": r["nucl"], "T_DDPC1_s": r["T_DDPC1_s"], "T_DDPCX_s": r["T_DDPCX_s"],
                 "ratio": r["T_DDPCX_over_DDPC1"], "ec1m_sentinel_any": r["ec1m_sentinel_any"]}
                for r in outs
            ],
        }

    clean_all = [r for r in comp_rows if not r["placeholder_any"]]
    clean_z104 = [r for r in clean_all if r["Z"] >= 104]
    clean_no1m_all = [r for r in clean_all if not r["ec1m_sentinel_any"]]
    clean_no1m_z104 = [r for r in clean_no1m_all if r["Z"] >= 104]
    clean_noany_z104 = [r for r in comp_rows if r["Z"] >= 104 and not r["any_ec_sentinel"]]
    raw_all = comp_rows
    raw_z104 = [r for r in comp_rows if r["Z"] >= 104]

    sp_clean_all = _spread_stats(clean_all)
    sp_clean_z104 = _spread_stats(clean_z104)
    sp_no1m_z104 = _spread_stats(clean_no1m_z104)
    sp_noany_z104 = _spread_stats(clean_noany_z104)
    sp_raw_all = _spread_stats(raw_all)
    sp_raw_z104 = _spread_stats(raw_z104)

    print(f"  CLEAN (excl. 4 unphys EC=1e10&Bp<1e9: {sorted(any_placeholder_nucls)}):")
    print(f"    All (n={sp_clean_all['n']}): med={sp_clean_all['median_log10']:+.4f} (ratio {sp_clean_all['median_ratio']:.3f}), "
          f"IQR=[{sp_clean_all['iqr_log10'][0]:+.3f}, {sp_clean_all['iqr_log10'][1]:+.3f}], frac>=2x={sp_clean_all['frac_ge_2x']:.4f}, n>=3x={sp_clean_all['n_outliers_ge_3x']}")
    print(f"    Z=104-118 (n={sp_clean_z104['n']}): med={sp_clean_z104['median_log10']:+.4f} (ratio {sp_clean_z104['median_ratio']:.3f}), "
          f"IQR=[{sp_clean_z104['iqr_log10'][0]:+.3f}, {sp_clean_z104['iqr_log10'][1]:+.3f}], frac>=2x={sp_clean_z104['frac_ge_2x']:.4f}, n>=3x={sp_clean_z104['n_outliers_ge_3x']}")
    print("    Clean Z>=104 outliers >=3x:", [(r["nucl"], round(r["ratio"], 3)) for r in sp_clean_z104["outliers_ge_3x"]])
    print(f"    Sens. excl. +Rg283 (EC(1-)=1e10 in both, n={sp_no1m_z104['n']}): med={sp_no1m_z104['median_ratio']:.3f}, frac>=2x={sp_no1m_z104['frac_ge_2x']:.4f}, n>=3x={sp_no1m_z104['n_outliers_ge_3x']}")
    print(f"  Published PRC Table S2 audit: {len(pub_s2)} rows ({pub_s2_both_unrounded} both>0.05 unrounded), >0.01 mismatches vs EC_SHE+NUB20: {pub_s2_mismatches}")

    # D2. Relativistic lepton-corrected rates + uncertainty propagation for:
    #   - ALL 50 Published PRC 111, L051305 Table S2 candidates
    #   - ALL 43 EC_SHE-present arXiv:2409.04620v1 Table S2 candidates (Rf263 absent)
    #   - ALL NUBASE2026 measured/approx/ul B+/EC nuclei in Z=101-118 (ground states; isomers noted separately!)
    #   - ALL Z=104-118 nuclei with R_26 = T26_exp / T_calc > 0.02 in either functional
    s2_v1_missing_ec_she = []
    target_set = set()
    for nucl in pub_s2:
        assert nucl in d1 and nucl in dx, f"Published Table S2 nucleus {nucl} missing from EC_SHE"
        target_set.add(nucl)
    for nucl in s2_v1:
        if nucl in d1 and nucl in dx:
            target_set.add(nucl)
        else:
            s2_v1_missing_ec_she.append(nucl)
    if s2_v1_missing_ec_she:
        print("  AUDIT NOTE — arXiv v1 Table S2 nuclei absent from EC_SHE / published PRC Table S2:", s2_v1_missing_ec_she)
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
                "placeholder_ddpc1": (r["nucl"] in ddpc1_placeholder_nucls),
                "bp_frac_LO": l_bp_lo / (l_ec_lo + l_bp_lo),
                "bp_frac_rel": l_bp_rel / (l_ec_rel + l_bp_rel),
                "f1_scr_over_pt": bp_rat["f1_scr_pt"], "f4_scr_over_pt": bp_rat["f4_scr_pt"],
                "f1_1F1_over_pt": bp_rat["f1_1F1_pt"], "f1_fin_over_pt": bp_rat["f1_fin_pt"],
                "f1_ion_over_pt": bp_rat["f1_ion_pt"], "f2m_scr_over_pt": bp_rat["f2m_scr_pt"],
                "EC_over_Bp_LO": l_ec_lo / l_bp_lo, "EC_over_Bp_rel": l_ec_rel / l_bp_rel,
                "tot_rate_rel_over_LO": (l_ec_rel + l_bp_rel) / (l_ec_lo + l_bp_lo),
            })
    write_csv(RES / "continuum_betaplus_nuclei_z104_118.csv", bp_impact_rows)
    bp_clean_rows = [x for x in bp_impact_rows if not x["placeholder_ddpc1"]]
    if bp_clean_rows:
        bp_max_clean = max(bp_clean_rows, key=lambda x: x["bp_frac_rel"])
        print(f"  Z>=104 beta+ impact ({len(bp_clean_rows)} clean / {len(bp_impact_rows)} raw nuclei w/ bp>0.1%): "
              f"max clean bp_frac_rel={bp_max_clean['bp_frac_rel']*100:.2f}% ({bp_max_clean['nucl']}, Q_EC={bp_max_clean['QEC_26_MeV']:.2f} MeV, f1_scr/pt={bp_max_clean['f1_scr_over_pt']:.3f})")

    # Historical v1 Table S2 median relative stat unc (for legacy sensitivity check only)
    s2_v1_rel_uncs = [r["dR_SM"] / r["R_SM"] for r in s2_v1.values() if r["R_SM"] > 0]
    med_stat_rel_v1 = float(np.median(s2_v1_rel_uncs))

    # Monte Carlo uncertainty propagation (N_MC = 200,000, fixed seed; convergence checked at 20k and 2M!)
    def run_mc_for_nucl(nucl, n_mc=200000, seed_offset=0, use_legacy_v1_stat=False, sig_func_override=None):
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
        lx_tot_lo = lx_ec + lx_bp
        l1_tot_rel = l1_ec_rel + l1_bp_rel
        lx_tot_rel = lx_ec_rel + lx_bp_rel

        # Uniform handling of unphysical EC==1e10 & Bp<1e9 placeholder rows:
        # exclude the corrupted functional row rather than averaging it into the central rate!
        ph1 = nucl in ddpc1_placeholder_nucls
        phx = nucl in ddpcx_placeholder_nucls
        if phx and not ph1:
            func_status = "ddpc1_only_ddpcx_placeholder"
            log_l_ec_0 = math.log(max(l1_ec_rel, 1e-30))
            log_l_bp_0 = math.log(max(l1_bp_rel, 1e-30)) if l1_bp_rel > 0 else -60.0
            log_l_ec_lo = math.log(max(l1_ec, 1e-30))
            log_l_bp_lo = math.log(max(l1_bp, 1e-30)) if l1_bp > 0 else -60.0
            sig_func = 0.0 if sig_func_override is None else float(sig_func_override)
        elif ph1 and not phx:
            func_status = "ddpcx_only_ddpc1_placeholder"
            log_l_ec_0 = math.log(max(lx_ec_rel, 1e-30))
            log_l_bp_0 = math.log(max(lx_bp_rel, 1e-30)) if lx_bp_rel > 0 else -60.0
            log_l_ec_lo = math.log(max(lx_ec, 1e-30))
            log_l_bp_lo = math.log(max(lx_bp, 1e-30)) if lx_bp > 0 else -60.0
            sig_func = 0.0 if sig_func_override is None else float(sig_func_override)
        else:
            func_status = "both_functionals"
            log_l_ec_0 = 0.5 * (math.log(max(l1_ec_rel, 1e-30)) + math.log(max(lx_ec_rel, 1e-30)))
            log_l_bp_0 = 0.5 * (math.log(max(l1_bp_rel, 1e-30)) + math.log(max(lx_bp_rel, 1e-30))) if (l1_bp_rel > 0 and lx_bp_rel > 0) else -60.0
            log_l_ec_lo = 0.5 * (math.log(max(l1_ec, 1e-30)) + math.log(max(lx_ec, 1e-30)))
            log_l_bp_lo = 0.5 * (math.log(max(l1_bp, 1e-30)) + math.log(max(lx_bp, 1e-30))) if (l1_bp > 0 and lx_bp > 0) else -60.0
            sig_func = 0.5 * abs(math.log(max(l1_tot_rel, 1e-30)) - math.log(max(lx_tot_rel, 1e-30))) if sig_func_override is None else float(sig_func_override)

        # Residual-interaction calibration statistical uncertainty:
        # Primary: published PRC 111, L051305 calibration (from data/ravlic_no_stat_unc.txt, No238-257:
        #   exact per-isotope value for No238-257, multipole-weighted median dEC(1+)/EC(1+)=36.4% and
        #   dEC(1-)/EC(1-)=4.73% elsewhere, consistent with PRC 111, L051305's EC/beta+-constrained fit).
        # Legacy sensitivity check: arXiv v1 Table S2 dR_SM/R_SM (median 44.1%, beta--only fit + NUB20 dT).
        if use_legacy_v1_stat:
            stat_rel = (s2_v1[nucl]["dR_SM"] / s2_v1[nucl]["R_SM"]) if nucl in s2_v1 else med_stat_rel_v1
        else:
            if nucl in no_stat["per_nucl"]:
                stat_rel = no_stat["per_nucl"][nucl]["rel_tot"]
            else:
                f_1p = inv_or_zero(r1["EC_1p"]) / max(l1_tot_lo, 1e-30)
                stat_rel = math.hypot(f_1p * no_stat["med_rel_1p"], (1.0 - f_1p) * no_stat["med_rel_1m"])
        sig_stat = math.sqrt(math.log(1.0 + stat_rel * stat_rel))

        # Q_EC sensitivity: exact derivative d(ln lambda_EC)/dQ using subshell phase space (Q - B_x)^2
        if Q_26 is not None and Q_26 > 0.05:
            dQ_step = max(min(dQ_26, 0.25), 0.02) if dQ_26 > 0 else 0.05
            ps_p = ec_phase_space(Q_26 + dQ_step, b_row, w_frac_og)
            ps_m = ec_phase_space(max(Q_26 - dQ_step, 0.01), b_row, w_frac_og)
            dln_ec_dQ = (math.log(max(ps_p, 1e-30)) - math.log(max(ps_m, 1e-30))) / (2.0 * dQ_step)
            sig_Q_ec = abs(dln_ec_dQ) * dQ_26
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
            if Q_26 > 2.0 * da.ME_MEV + 0.05:
                q_fac_bp = np.maximum((Q_samp - 2.0 * da.ME_MEV) / (Q_26 - 2.0 * da.ME_MEV), 0.0) ** 5
            else:
                q_fac_bp = np.ones(n_mc)
            p_k_forbid = float(np.mean(Q_samp < B1s))
        else:
            q_fac_ec = np.ones(n_mc)
            q_fac_bp = np.ones(n_mc)
            p_k_forbid = 0.0

        common = np.exp(z_stat * sig_stat + z_func * sig_func)
        lam_ec_mc = math.exp(log_l_ec_0) * common * np.exp(z_lep * sig_lep_ec) * q_fac_ec
        lam_bp_mc = math.exp(log_l_bp_0) * common * np.exp(z_lep * sig_lep_bp) * q_fac_bp if log_l_bp_0 > -50 else np.zeros(n_mc)
        lam_w_mc = lam_ec_mc + lam_bp_mc

        # Deterministic lambda_w * T / ln2 ratios at successive stages (Ravlic R = T_exp / T_calc)
        R_20_lo = (T20 * l1_tot_lo / math.log(2.0)) if T20 else np.nan
        R_20_lo_ddpcx = (T20 * lx_tot_lo / math.log(2.0)) if (T20 and not phx) else np.nan
        R_26_lo = (T26 * l1_tot_lo / math.log(2.0)) if T26 else np.nan
        R_26_lo_ddpcx = (T26 * lx_tot_lo / math.log(2.0)) if (T26 and not phx) else np.nan
        R_26_rel = (T26 * l1_tot_rel / math.log(2.0)) if T26 else np.nan
        R_26_rel_ddpcx = (T26 * lx_tot_rel / math.log(2.0)) if (T26 and not phx) else np.nan
        if func_status == "ddpc1_only_ddpcx_placeholder":
            R_26_rel_central = R_26_rel
            R_26_lo_central = R_26_lo
        elif func_status == "ddpcx_only_ddpc1_placeholder":
            R_26_rel_central = R_26_rel_ddpcx
            R_26_lo_central = R_26_lo_ddpcx
        else:
            R_26_rel_central = math.sqrt(R_26_rel * R_26_rel_ddpcx) if (T26 and R_26_rel > 0 and R_26_rel_ddpcx > 0) else np.nan
            R_26_lo_central = math.sqrt(R_26_lo * R_26_lo_ddpcx) if (T26 and R_26_lo > 0 and R_26_lo_ddpcx > 0) else np.nan

        bk = an.get("bp26_kind", "none")
        bv = float(an["bp26_val"]) if an.get("bp26_val") else None
        bu = float(an["bp26_unc"]) if an.get("bp26_unc") else None
        if T26 is not None and T26 > 0:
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
                bw_exp_mc = np.clip(local_rng.normal(bv, bu, n_mc), 0.0, 0.999)
                lam_strong_mc = lam_exp_mc * (1.0 - bw_exp_mc)
                lam_w_exp = math.log(2.0) / T26 * bv
                dlam_w_exp = lam_w_exp * math.hypot(dT26 / T26, bu / max(bv, 1e-9))
                b_w_mc = lam_w_mc / (lam_strong_mc + lam_w_mc)
                b_ec_mc = lam_ec_mc / (lam_strong_mc + lam_w_mc)
                b_bp_mc = lam_bp_mc / (lam_strong_mc + lam_w_mc)
                bw_formula = "conditional_measured_strong"
                bw_old_dc_med = float(np.median(b_w_mc))
                clip_rng = np.random.default_rng(20261226 + seed_offset)
                T_clip_g = np.maximum(clip_rng.normal(T26, dT26, n_mc), 1e-6 * T26) if dT26 > 0 else np.full(n_mc, T26)
                lam_strong_clip = (math.log(2.0) / T_clip_g) * (1.0 - bw_exp_mc)
                bw_corr_clipg_med = float(np.median(lam_w_mc / (lam_strong_clip + lam_w_mc)))
                bw_old_dc_clipg_med = bw_corr_clipg_med
                T_mean_logn = (T26 * np.exp(-0.5 * sig_T * sig_T + z_T * sig_T)) if sig_T > 0 else T_samp
                lam_strong_mln = (math.log(2.0) / T_mean_logn) * (1.0 - bw_exp_mc)
                bw_mean_logn_med = float(np.median(lam_w_mc / (lam_strong_mln + lam_w_mc)))
            else:
                lam_w_exp = (math.log(2.0) / T26 * bv) if (bk in ("approx", "ul") and bv is not None) else None
                dlam_w_exp = None
                b_w_mc = b_w_uncond_mc
                b_ec_mc = b_ec_uncond_mc
                b_bp_mc = b_bp_uncond_mc
                bw_formula = "unmeasured_lw_T_over_ln2"
                bw_old_dc_med = float(np.median(lam_w_mc / (lam_exp_mc + lam_w_mc)))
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
            # Counterfactual MC medians (unconditional lambda_w * T / ln2: DD-PC1 rel. only; central LO)
            lam_ddpc1_rel_mc = (l1_ec_rel * np.exp(z_stat * sig_stat + z_lep * sig_lep_ec) * q_fac_ec +
                                (l1_bp_rel * np.exp(z_stat * sig_stat + z_lep * sig_lep_bp) * q_fac_bp if l1_bp_rel > 0 else 0.0))
            lam_geom_lo_mc = math.exp(log_l_ec_lo) * common * q_fac_ec + (math.exp(log_l_bp_lo) * common * q_fac_bp if log_l_bp_lo > -50 else 0.0)
            cf_ddpc1_rel_med = float(np.median(lam_ddpc1_rel_mc * T_samp / math.log(2.0)))
            cf_geom_lo_med = float(np.median(lam_geom_lo_mc * T_samp / math.log(2.0)))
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
            "in_PRC2025_S2": nucl in pub_s2,
            "in_PRC2025_45": (nucl in pub_s2 and pub_s2[nucl]["consistent_both"]),
            "R_PRC2025_DDPC1": pub_s2[nucl]["R_DDPC1_pub"] if nucl in pub_s2 else "",
            "R_PRC2025_DDPCX": pub_s2[nucl]["R_DDPCX_pub"] if nucl in pub_s2 else "",
            "in_SM_S2_v1": nucl in s2_v1,
            "R_SM_S2_v1": s2_v1[nucl]["R_SM"] if nucl in s2_v1 else "",
            "dR_SM_S2_v1": s2_v1[nucl]["dR_SM"] if nucl in s2_v1 else "",
            "func_status": func_status,
            "T20_s": T20, "T26_s": T26, "dT26_s": dT26, "T26_raw": an.get("T26_raw", ""),
            "T26_est": T26_est,
            "QEC_20_MeV": Q_20, "QEC_26_MeV": Q_26, "dQEC_26_MeV": dQ_26, "QEC_26_est": Q_est,
            "Q_13model_n": q_mod_n, "Q_13model_mean": q_mod_mean, "Q_13model_std": q_mod_std,
            "sig_ln_Q_13model": sig_Q_model,
            "P_K_capture_forbidden": p_k_forbid,
            "bp20_tok": an.get("bp20_tok", ""), "bp26_kind": bk, "bp26_val": bv, "bp26_unc": bu, "bp26_tok": an.get("bp26_tok", ""),
            "decay26": an.get("decay26", ""),
            "T_DDPC1_LO_s": math.log(2.0) / max(l1_ec + l1_bp, 1e-30),
            "T_DDPCX_LO_s": (math.log(2.0) / max(lx_ec + lx_bp, 1e-30)) if not phx else np.nan,
            "c_EC_DHFS_LO": c_ec, "c_Bp_f1_scr_pt": c_bp_1, "c_Bp_f4_scr_pt": c_bp_4, "c_Bp_2m_scr_pt": c_bp_2m,
            "T_DDPC1_rel_s": math.log(2.0) / l1_tot_rel,
            "T_DDPCX_rel_s": (math.log(2.0) / lx_tot_rel) if not phx else np.nan,
            "EC_over_Bp_LO": l1_ec / l1_bp if l1_bp > 0 else np.inf,
            "EC_over_Bp_rel": l1_ec_rel / l1_bp_rel if l1_bp_rel > 0 else np.inf,
            "R_20_LO_DDPC1": R_20_lo, "R_20_LO_DDPCX": R_20_lo_ddpcx,
            "R_26_LO_DDPC1": R_26_lo, "R_26_LO_DDPCX": R_26_lo_ddpcx,
            "R_26_rel_DDPC1": R_26_rel, "R_26_rel_DDPCX": R_26_rel_ddpcx,
            "R_26_LO_geom": R_26_lo_central, "R_26_rel_geom": R_26_rel_central,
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

    # MC convergence table on conditional measured (Rf255, Db256, Db258) and unmeasured (Hs270, Rg282, Nh286, Fl290, Mc286)
    mc_conv = []
    for nucl in ("Rf255", "Db256", "Db258", "Hs270", "Rg282", "Nh286", "Fl290", "Mc286"):
        for nmc in (20000, 200000, 2000000):
            rr = run_mc_for_nucl(nucl, n_mc=nmc, seed_offset=999)
            mc_conv.append({"nucl": nucl, "bw_formula": rr["bw_formula"], "func_status": rr["func_status"],
                            "N_MC": nmc, "bw_med": rr["bw_med"],
                            "bw_p16": rr["bw_p16"], "bw_p84": rr["bw_p84"], "bw_p95": rr["bw_p95"],
                            "P_bw_gt_1": rr["P_bw_gt_1"], "P_bw_uncond_gt_1": rr["P_bw_uncond_gt_1"]})
    write_csv(RES / "conv_mc_propagation.csv", mc_conv)

    cand_by_nucl = {r["nucl"]: r for r in cand_rows}

    # PRIMARY attribution table: Published Phys. Rev. C 111, L051305 (2025) Table S2 (all 28 Z>=104 nuclei:
    # 26 consistent-both-functional candidates from the paper's 45 + 2 DD-PC1-only rows Db259 and Rg282)
    pub_attr_rows = []
    for nucl, pr in sorted(((k, v) for k, v in pub_s2.items() if v["Z"] >= 104), key=lambda kv: (kv[1]["Z"], kv[1]["A"])):
        r = cand_by_nucl[nucl]
        below = (r["bw_med"] < 0.05)
        if nucl == "Fl290":
            cause = (f"NUBASE2026 half-life drop (80s -> 1.17s, 68.4x shorter: "
                     f"DD-PC1 {r['R_20_LO_DDPC1']*100:.2f}%->{r['R_26_LO_DDPC1']*100:.2f}%, "
                     f"geom rel. {r['R_26_rel_geom']*100:.2f}%, MC {r['bw_med']*100:.2f}%)")
        elif nucl == "Hs270":
            cause = (f"Combined relativistic lepton suppression (DD-PC1 {r['R_26_LO_DDPC1']*100:.2f}%->{r['R_26_rel_DDPC1']*100:.2f}%, "
                     f"geom {r['R_26_LO_geom']*100:.2f}%->{r['R_26_rel_geom']*100:.2f}%) + DD-PC1/DD-PCX averaging + "
                     f"near-threshold Q_EC MC skewness ({r['R_26_rel_geom']*100:.2f}%->{r['bw_med']*100:.2f}%); T_1/2 unchanged at 9s")
        elif nucl == "Db259":
            cause = (f"Single-functional in PRC 2025 Table S2 (pub DD-PC1 0.07, DD-PCX 0.05 [unrounded 4.58%]); "
                     f"relativistic lepton suppression lowers geom mean {r['R_26_LO_geom']*100:.2f}%->{r['R_26_rel_geom']*100:.2f}% "
                     f"(MC {r['bw_med']*100:.2f}%; DD-PC1 rel. stays {r['cf_ddpc1_rel_med']*100:.2f}%); T_1/2 unchanged at 0.51s")
        elif nucl == "Rg282":
            cause = (f"Retained >=5% using DD-PC1 alone ({r['bw_med']*100:.2f}% MC, {r['R_26_rel_DDPC1']*100:.2f}% det.); "
                     f"DD-PCX excluded as unphysical placeholder (EC(1-)=1e10 alongside finite Bp(1-)=2.36e6 s, which also "
                     f"gave R(DD-PCX)=0.01 in PRC 2025 Table S2 and excluded Rg282 from the paper's 45 consistent candidates); T_1/2 unchanged at 130s")
        elif nucl == "Nh286":
            cause = (f"Retained >=5% ({r['bw_med']*100:.2f}% corrected logN T; {r['bw_corrected_clipG_med']*100:.2f}% clipped-normal T; "
                     f"{r['bw_mean_logn_med']*100:.2f}% mean-logN T; T_1/2 unchanged at 12s)")
        elif r["bw_exceeds_1"]:
            cause = f"Retained (>=5%) and flagged >1 (b_w={r['bw_med']*100:.1f}%, P(>1)={r['P_bw_gt_1']*100:.1f}%): predicted weak rate exceeds measured ln2/T"
        else:
            cause = "Retained (>=5%)"
        pub_attr_rows.append({
            "nucl": nucl, "Z": r["Z"], "A": r["A"],
            "in_PRC2025_45": pr["consistent_both"],
            "func_status": r["func_status"],
            "bp26_kind": r["bp26_kind"],
            "T20_s": r["T20_s"], "T26_s": r["T26_s"], "T26_over_T20": r["T26_s"] / r["T20_s"] if r["T20_s"] else np.nan,
            "R_PRC2025_DDPC1": pr["R_DDPC1_pub"], "R_PRC2025_DDPCX": pr["R_DDPCX_pub"],
            "step1_NUB26_LO_DDPC1": r["R_26_LO_DDPC1"], "step1_NUB26_LO_DDPCX": r["R_26_LO_DDPCX"],
            "step2_lepton_R26_rel1": r["R_26_rel_DDPC1"], "step2_lepton_R26_relX": r["R_26_rel_DDPCX"],
            "step3_central_det": r["R_26_rel_geom"],
            "step4_mc_bw_med": r["bw_med"], "step4_mc_bw_p16": r["bw_p16"], "step4_mc_bw_p84": r["bw_p84"],
            "corrected_clipG_med": r["bw_corrected_clipG_med"], "mean_logn_med": r["bw_mean_logn_med"],
            "cf_ddpc1_rel_mc": r["cf_ddpc1_rel_med"], "cf_geom_lo_mc": r["cf_geom_lo_med"],
            "below_5pct": below, "exceeds_1": r["bw_exceeds_1"],
            "attribution": cause,
        })
    write_csv(RES / "table_s2_prc2025_attribution_z104_118.csv", pub_attr_rows)

    # HISTORICAL v1 bridge table (keep filename table_s2_attribution_z104_118.csv; explicitly labeled arXiv:2409.04620v1)
    s2_attr_rows = []
    for nucl, sr in sorted(((k, v) for k, v in s2_v1.items() if v["Z"] >= 104), key=lambda kv: (kv[1]["Z"], kv[1]["A"])):
        if nucl not in cand_by_nucl:
            an = an_gs.get((sr["Z"], sr["A"]), {})
            t20 = float(an["T20_s"]) if an.get("T20_s") else np.nan
            t26 = float(an["T26_s"]) if an.get("T26_s") else np.nan
            r_scaled = sr["R_SM"] * (t26 / t20) if (np.isfinite(t20) and np.isfinite(t26) and t20 > 0) else np.nan
            s2_attr_rows.append({
                "nucl": nucl, "Z": sr["Z"], "A": sr["A"], "in_EC_SHE": False, "in_PRC2025_S2": False,
                "func_status": "absent", "bp26_kind": an.get("bp26_kind", "none"),
                "T20_s": t20, "T26_s": t26, "T26_over_T20": t26 / t20 if t20 else np.nan,
                "R_SM_v1": sr["R_SM"],
                "step1_prc2025_R20_LO": np.nan, "step2_halflife_R26_LO": r_scaled,
                "step3_lepton_R26_rel1": np.nan, "step4_func_central_det": np.nan,
                "step5_mc_bw_med": np.nan, "step5_mc_bw_p16": np.nan, "step5_mc_bw_p84": np.nan,
                "old_doublecounted_med": np.nan, "old_dc_clipG_med": np.nan, "corrected_clipG_med": np.nan,
                "cf_ddpc1_rel_mc": np.nan, "cf_geom_lo_mc": np.nan,
                "below_5pct": True, "exceeds_1": False,
                "attribution": "Already omitted in published PRC 111, L051305 / EC_SHE; independently eliminated by NUBASE2026 half-life drop (660s -> 7s, 94.3x shorter)",
            })
            continue
        r = cand_by_nucl[nucl]
        below = (r["bw_med"] < 0.05)
        if nucl == "Fl290":
            cause = (f"NUBASE2026 half-life drop (80s -> 1.17s, 68.4x shorter: "
                     f"{r['R_20_LO_DDPC1']*100:.2f}%->{r['R_26_LO_DDPC1']*100:.2f}%, MC {r['bw_med']*100:.2f}%; "
                     f"v1->PRC 2025 re-calibration by original authors already lowered 22.0%->{r['R_20_LO_DDPC1']*100:.2f}%)")
        elif nucl == "Mc290":
            cause = (f"Already removed by original authors between arXiv v1 and published PRC 111, L051305 "
                     f"(12.0% -> {r['R_20_LO_DDPC1']*100:.2f}% DD-PC1 / {r['R_20_LO_DDPCX']*100:.2f}% DD-PCX; "
                     f"rel. MC {r['bw_med']*100:.2f}%; T_1/2 unchanged at 0.84s)")
        elif nucl == "Rg282":
            cause = (f"Retained >=5% using DD-PC1 alone ({r['bw_med']*100:.2f}% MC, {r['R_26_rel_DDPC1']*100:.2f}% det.); "
                     f"DD-PCX excluded as unphysical placeholder (EC(1-)=1e10 alongside finite Bp(1-)=2.36e6 s); "
                     f"v1->PRC 2025 shifted DD-PC1 37.0%->{r['R_20_LO_DDPC1']*100:.2f}%; T_1/2 unchanged at 130s")
        elif nucl == "Hs270":
            cause = (f"Combined lepton suppression ({r['R_26_LO_DDPC1']*100:.2f}%->{r['R_26_rel_DDPC1']*100:.2f}%) + "
                     f"DD-PCX averaging ({r['R_26_rel_DDPC1']*100:.2f}%->{r['R_26_rel_geom']*100:.2f}%) + "
                     f"near-threshold Q_EC MC skewness ({r['R_26_rel_geom']*100:.2f}%->{r['bw_med']*100:.2f}%); T_1/2 unchanged at 9s")
        elif nucl == "Nh286":
            cause = (f"Retained >=5% ({r['bw_med']*100:.2f}% corrected logN T; {r['bw_corrected_clipG_med']*100:.2f}% clipped-normal T; "
                     f"T_1/2 unchanged at 12s)")
        elif r["bw_exceeds_1"]:
            cause = f"Retained (>=5%) and flagged >1 (b_w={r['bw_med']*100:.1f}%, P(>1)={r['P_bw_gt_1']*100:.1f}%): predicted weak rate exceeds measured ln2/T"
        else:
            cause = "Retained (>=5%)"
        s2_attr_rows.append({
            "nucl": nucl, "Z": r["Z"], "A": r["A"], "in_EC_SHE": True, "in_PRC2025_S2": (nucl in pub_s2),
            "func_status": r["func_status"], "bp26_kind": r["bp26_kind"],
            "T20_s": r["T20_s"], "T26_s": r["T26_s"], "T26_over_T20": r["T26_s"] / r["T20_s"] if r["T20_s"] else np.nan,
            "R_SM_v1": sr["R_SM"],
            "step1_prc2025_R20_LO": r["R_20_LO_DDPC1"],
            "step2_halflife_R26_LO": r["R_26_LO_DDPC1"],
            "step3_lepton_R26_rel1": r["R_26_rel_DDPC1"],
            "step4_func_central_det": r["R_26_rel_geom"],
            "step5_mc_bw_med": r["bw_med"], "step5_mc_bw_p16": r["bw_p16"], "step5_mc_bw_p84": r["bw_p84"],
            "old_doublecounted_med": r["bw_old_doublecounted_med"],
            "old_dc_clipG_med": r["bw_old_dc_clipG_med"],
            "corrected_clipG_med": r["bw_corrected_clipG_med"],
            "cf_ddpc1_rel_mc": r["cf_ddpc1_rel_med"], "cf_geom_lo_mc": r["cf_geom_lo_med"],
            "below_5pct": below, "exceeds_1": r["bw_exceeds_1"],
            "attribution": cause,
        })
    write_csv(RES / "table_s2_attribution_z104_118.csv", s2_attr_rows)

    # Save isomer table for key measured Z>=104 states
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
        print(f"    {r['nucl']:6s} (T26={r['T26_raw']:>8s}, est={str(r['T26_est']):5s}, PRC_S2={str(r['in_PRC2025_S2']):5s}): "
              f"bw={r['bw_med']*100:6.1f}% [{r['bw_p16']*100:5.1f},{r['bw_p84']*100:6.1f}%]  P(>1)={r['P_bw_gt_1']*100:5.1f}%  "
              f"var=({r['frac_var_stat']:.2f},{r['frac_var_func']:.2f},{r['frac_var_QEC']:.2f},{r['frac_var_lep']:.2f})")
    print("\n  --- Key Published PRC 2025 Table S2 Z=104-118 candidates ---")
    for nucl in ("Rf259", "Db259", "Db262", "Db266", "Sg267", "Bh266", "Hs269", "Hs270", "Rg282", "Nh286", "Fl290"):
        r = cand_by_nucl[nucl]
        print(f"    {nucl:6s} ({r['func_status'][:10]:10s}): T20={r['T20_s']} -> T26={r['T26_s']} s | "
              f"R26_rel1={r['R_26_rel_DDPC1']*100:.2f}% -> central={r['R_26_rel_geom']*100:.2f}% | "
              f"bw={r['bw_med']*100:.2f}% [{r['bw_p16']*100:.2f},{r['bw_p84']*100:.2f}] | "
              f"P(>1)={r['P_bw_gt_1']*100:.1f}% | var=({r['frac_var_stat']:.2f},{r['frac_var_func']:.2f},{r['frac_var_QEC']:.2f},{r['frac_var_lep']:.2f})")

    # Candidate recount: PRIMARY (Published PRC 111, L051305) + HISTORICAL (arXiv v1)
    prc_s2_z104 = [r for r in cand_rows if r["in_PRC2025_S2"] and r["Z"] >= 104]
    prc_45_z104 = [r for r in cand_rows if r["in_PRC2025_45"] and r["Z"] >= 104]
    prc_45_z104_dropped = [r["nucl"] for r in prc_45_z104 if r["bw_med"] < 0.05]
    prc_s2_z104_dropped = [r["nucl"] for r in prc_s2_z104 if r["bw_med"] < 0.05]
    prc_s2_z104_retained_both = [r["nucl"] for r in prc_s2_z104 if r["bw_med"] >= 0.05 and r["func_status"] == "both_functionals"]
    prc_s2_z104_retained_single = [r["nucl"] for r in prc_s2_z104 if r["bw_med"] >= 0.05 and r["func_status"] != "both_functionals"]

    s2_v1_z104 = [r for r in cand_rows if r["in_SM_S2_v1"] and r["Z"] >= 104]
    s2_v1_z104_dropped = [r["nucl"] for r in s2_v1_z104 if r["bw_med"] < 0.05]

    non_prc_s2_z104_unmeas_all = [r["nucl"] for r in cand_rows if (not r["in_PRC2025_S2"]) and r["Z"] >= 104 and r["bw_med"] >= 0.05 and r["bp26_kind"] != "meas"]
    non_prc_s2_z104_unmeas_le_1 = [r["nucl"] for r in cand_rows if (not r["in_PRC2025_S2"]) and r["Z"] >= 104 and 0.05 <= r["bw_med"] <= 1.0 and r["bp26_kind"] != "meas"]
    non_prc_s2_z104_meas = [r["nucl"] for r in cand_rows if (not r["in_PRC2025_S2"]) and r["Z"] >= 104 and r["bw_med"] >= 0.05 and r["bp26_kind"] == "meas"]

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

    # Sensitivity checks:
    # (1) Mean-preserving lognormal and clipped-normal T_1/2 on flagged >1, dropped, and borderline nuclei
    mean_logn_sens = {
        k: round(cand_by_nucl[k]["bw_mean_logn_med"], 5)
        for k in ("Mc286", "Sg267", "Db265", "Bh266", "Db262", "Fl290", "Mc290", "Db259", "Rg282", "Hs270", "Nh286")
    }
    clipg_sens = {
        k: round(cand_by_nucl[k]["bw_corrected_clipG_med"], 5)
        for k in ("Mc286", "Sg267", "Db265", "Bh266", "Db262", "Fl290", "Mc290", "Db259", "Rg282", "Hs270", "Nh286")
    }
    # (2) Rg282 sensitivity check if adding typical clean Z>=104 median half-spread sig_func = 0.5*ln(median_ratio)
    sig_func_typ = 0.5 * math.log(sp_clean_z104["median_ratio"])
    rg282_with_typ_func = run_mc_for_nucl("Rg282", n_mc=200000, seed_offset=777, sig_func_override=sig_func_typ)
    # (3) Legacy v1-dR_SM statistical uncertainty sensitivity check (transparency bridge to earlier revision)
    legacy_v1_stat_sens = {}
    for k in ("Rf255", "Rf257", "Rf259", "Db256", "Db258", "Db263", "Sg261",
              "Mc286", "Sg267", "Db265", "Bh266", "Db262", "Hs270", "Db259", "Rg282", "Nh286", "Fl290"):
        rr = run_mc_for_nucl(k, n_mc=200000, seed_offset=888, use_legacy_v1_stat=True)
        legacy_v1_stat_sens[k] = {
            "bw_med": round(rr["bw_med"], 5), "bw_p16": round(rr["bw_p16"], 5), "bw_p84": round(rr["bw_p84"], 5),
            "z_score": round(rr["z_score_ln_rate"], 3) if np.isfinite(rr["z_score_ln_rate"]) else None,
            "P_gt_1": round(rr["P_bw_gt_1"], 4) if np.isfinite(rr["P_bw_gt_1"]) else None,
        }

    # Historical v1 Table S2 dR_SM deconvolution audit (why v1 dR_SM included NUBASE2020 dT20)
    s2_deconv = []
    for nucl, sr in s2_v1.items():
        an_r = an_gs.get((sr["Z"], sr["A"]), {})
        if an_r.get("T20_s") and an_r.get("dT20_s"):
            drr = sr["dR_SM"] / sr["R_SM"]
            dtt = float(an_r["dT20_s"]) / float(an_r["T20_s"])
            if drr * drr > dtt * dtt:
                s2_deconv.append(math.sqrt(drr * drr - dtt * dtt))
    table_s2_v1_deconv_audit = {
        "n_positive_quadrature_diff": len(s2_deconv),
        "n_total_s2_v1": len(s2_v1),
        "median_inferred_theory_rel_unc": float(np.median(s2_deconv)),
        "iqr_inferred_theory_rel_unc": [float(np.percentile(s2_deconv, 25)), float(np.percentile(s2_deconv, 75))],
    }

    # Isomer vs ground-state experimental partial weak half-life comparison (257,257mRf and 258,258mDb)
    an_by_key = {(int(r["Z"]), int(r["A"]), int(r["iso"])): r for r in ame_nub}
    isomer_partial_audit = []
    for Z_i, A_i, iso_i, nucl_pred in ((104, 257, 0, "Rf257"), (104, 257, 1, "Rf257"),
                                       (105, 258, 0, "Db258"), (105, 258, 1, "Db258")):
        ar = an_by_key[(Z_i, A_i, iso_i)]
        T_i = float(ar["T26_s"]); dT_i = float(ar["dT26_s"])
        bw_i = float(ar["bp26_val"]); dbw_i = float(ar["bp26_unc"])
        tw_exp = T_i / bw_i
        dtw_exp = tw_exp * math.hypot(dT_i / T_i, dbw_i / bw_i)
        tw_pred = math.log(2.0) / cand_by_nucl[nucl_pred]["lam_w_pred_med_s"]
        isomer_partial_audit.append({
            "state": f"{ar['name']}{'_m' if iso_i else '_gs'}",
            "Jpi26": ar["Jpi26"], "T26_s": T_i, "bp26_pct": round(bw_i * 100.0, 2),
            "Tw_exp_s": round(tw_exp, 2), "dTw_exp_s": round(dtw_exp, 2),
            "Tw_pred_eqfill_s": round(tw_pred, 2), "pred_over_exp_rate": round(tw_exp / tw_pred, 3),
        })

    # Audit check: experimental EC/beta+ upper limits in Z=104-107 from primary literature / ENSDF
    # (1) 255Rf: NUBASE2026 encodes 'B+=0.06 2', from Chakma et al., PRC 107, 014326 (2023), which explicitly
    #     reports B_EC/beta+ = 0.06 +/- 0.02% as an UPPER LIMIT (zero 255Lr alpha decays identified).
    # (2) 260Db: Bemis et al., PRC 16, 1146 (1977) / ENSDF NDS 87, 301 (1999) gives %EC < 2.5% (absence of
    #     Z=104 L-series X-rays; NUBASE2026 retains T=1.52 s, A=90.4(6)%, SF=9.6(6)%, B+ ?).
    # (3) 262Db: NUBASE2026 gives A=48(4)%, SF=52(4)%, B+ ?, bounding b_w <= 1 - b_alpha = 52 +/- 4% even if all
    #     observed SF were EC-delayed fission of 262Rf (T_1/2=2.1 s, which invalidates 1977BeZM's ~5% limit).
    # (4) 260Bh: Nelson et al., PRL 100, 022501 (2008) / ENSDF gives %EC < 18% (84% CL; consistency check).
    rf255_r = cand_by_nucl["Rf255"]
    rf255_chakma_audit = {
        "nubase2026_tok": rf255_r["bp26_tok"],
        "primary_source": "Chakma et al., Phys. Rev. C 107, 014326 (2023)",
        "primary_classification": "upper_limit (zero 255Lr alpha decays identified)",
        "bw_uncond_med": rf255_r["bw_uncond_med"],
        "bw_cond_med": rf255_r["bw_med"],
        "lower_bound_overprediction_factor": rf255_r["ratio_pred_over_exp"],
    }
    def _mc_ul_prob(nucl_k, ul_val, ul_unc=0.0, seed_off=610):
        rr = cand_by_nucl[nucl_k]
        rng_u = np.random.default_rng(20261231 + seed_off)
        n_u = 200000
        sig_T = math.sqrt(math.log(1.0 + (rr["dT26_s"] / rr["T26_s"]) ** 2))
        sig_tot = math.hypot(rr["sig_ln_tot"], sig_T)
        bw_s = rr["R_26_rel_geom"] * np.exp(rng_u.standard_normal(n_u) * sig_tot)
        ul_s = rng_u.normal(ul_val, ul_unc, n_u) if ul_unc > 0 else ul_val
        return float(np.mean(bw_s > ul_s))

    db260_r = cand_by_nucl["Db260"]
    db262_r = cand_by_nucl["Db262"]
    bh260_r = cand_by_nucl["Bh260"] if "Bh260" in cand_by_nucl else run_mc_for_nucl("Bh260", n_mc=200000, seed_offset=605)
    upper_limit_constraints_audit = {
        "Rf255": {
            "source": "Chakma et al., Phys. Rev. C 107, 014326 (2023) (NUBASE2026 encodes 'B+=0.06 2')",
            "limit_desc": "b_w <= 0.06 +/- 0.02% (zero 255Lr alphas identified)",
            "pred_uncond_med": round(rf255_r["bw_uncond_med"], 5),
            "pred_uncond_p16": round(rf255_r["bw_uncond_p16"], 5),
            "pred_uncond_p84": round(rf255_r["bw_uncond_p84"], 5),
            "pred_over_limit": round(rf255_r["ratio_pred_over_exp"], 2),
            "status": "strongly_exceeds_limit",
        },
        "Db260": {
            "source": "Bemis et al., Phys. Rev. C 16, 1146 (1977); ENSDF NDS 87, 301 (1999)",
            "limit_desc": "b_EC < 2.5% (absence of Z=104 L x-rays; NUBASE2026 A=90.4(6)%, SF=9.6(6)%, B+ ?)",
            "pred_bw_med": round(db260_r["bw_med"], 5),
            "pred_bw_p16": round(db260_r["bw_p16"], 5),
            "pred_bw_p84": round(db260_r["bw_p84"], 5),
            "pred_over_limit": round(db260_r["bw_med"] / 0.025, 2),
            "P_gt_limit": round(_mc_ul_prob("Db260", 0.025, 0.0, 611), 5),
            "status": "exceeds_limit",
        },
        "Db262": {
            "source": "NUBASE2026 A=48(4)%, SF=52(4)%, B+ ? (non-alpha ceiling; 1977 ~5% limit invalid for T(262Rf)=2.1s)",
            "limit_desc": "b_w <= 1 - b_alpha = 52 +/- 4% (even if all SF were EC-delayed fission of 262Rf)",
            "pred_bw_med": round(db262_r["bw_med"], 5),
            "pred_bw_p16": round(db262_r["bw_p16"], 5),
            "pred_bw_p84": round(db262_r["bw_p84"], 5),
            "pred_over_limit": round(db262_r["bw_med"] / 0.52, 2),
            "P_gt_1": round(db262_r["P_bw_gt_1"], 5),
            "P_gt_non_alpha_ceiling": round(_mc_ul_prob("Db262", 0.52, 0.04, 612), 5),
            "status": "exceeds_both_unity_and_non_alpha_ceiling",
        },
        "Bh260": {
            "source": "Nelson et al., Phys. Rev. Lett. 100, 022501 (2008); ENSDF (84% CL)",
            "limit_desc": "b_EC < 18% (84% CL; NUBASE2026 T=41(14) ms, A~100, B+ ?, SF ?)",
            "pred_bw_med": round(bh260_r["bw_med"], 5),
            "pred_bw_p16": round(bh260_r["bw_p16"], 5),
            "pred_bw_p84": round(bh260_r["bw_p84"], 5),
            "P_gt_limit": round(_mc_ul_prob("Bh260", 0.18, 0.0, 613), 5) if "Bh260" in cand_by_nucl else 0.0,
            "status": "consistent_with_limit",
        },
    }

    # Sensitivity check: average daughter excitation energy Ex = 0.00, 0.25, 0.50 MeV in Q_EC phase-space MC
    # on borderline / removed published PRC Table S2 nuclei (Hs270, Nh286, Rg282, Db259, Fl290)
    borderline_Ex_sensitivity = {}
    for idx_ex, nucl_ex in enumerate(("Hs270", "Nh286", "Rg282", "Db259", "Fl290")):
        rr = cand_by_nucl[nucl_ex]
        Z_ex = rr["Z"]; Q0_ex = rr["QEC_26_MeV"]; dQ_ex = rr["dQEC_26_MeV"]
        b_ex = bound_by_Z[Z_ex]
        Bs_ex = {"1s1_2": b_ex["B_1s_keV"] / 1000.0, "2s1_2": b_ex["B_2s_keV"] / 1000.0,
                 "1p1_2": b_ex["B_2p1_keV"] / 1000.0, "3s1_2": b_ex["B_3s_keV"] / 1000.0,
                 "2p1_2": b_ex["B_3p1_keV"] / 1000.0, "4s1_2": 0.004, "3p1_2": 0.003}
        sig_T_ex = math.sqrt(math.log(1.0 + (rr["dT26_s"] / rr["T26_s"]) ** 2))
        sig_other_ex = math.sqrt(rr["sig_stat"] ** 2 + rr["sig_func"] ** 2 + rr["sig_lep"] ** 2 + sig_T_ex ** 2)
        rng_ex = np.random.default_rng(20261240 + idx_ex)
        z_o_ex = rng_ex.standard_normal(200000)
        Qs_ex = rng_ex.normal(Q0_ex, dQ_ex, 200000)
        ex_map = {}
        for Ex_v in (0.0, 0.25, 0.50):
            ps0_ex = sum(wf * max(Q0_ex - Ex_v - Bs_ex[o], 0.0) ** 2 for o, wf in w_frac_og.items())
            if ps0_ex <= 1e-12:
                ex_map[f"Ex_{Ex_v:.2f}MeV"] = {"status": "closed_at_Q0"}
                continue
            ps_s_ex = sum(wf * np.maximum(Qs_ex - Ex_v - Bs_ex[o], 0.0) ** 2 for o, wf in w_frac_og.items())
            bw_ex = rr["R_26_rel_geom"] * np.exp(z_o_ex * sig_other_ex) * (ps_s_ex / ps0_ex)
            q16_e, q50_e, q84_e = np.percentile(bw_ex, [16, 50, 84])
            ex_map[f"Ex_{Ex_v:.2f}MeV"] = {
                "bw_med": round(float(q50_e), 5),
                "bw_p16": round(float(q16_e), 5),
                "bw_p84": round(float(q84_e), 5),
                "P_K_forbid": round(float(np.mean(Qs_ex - Ex_v < Bs_ex["1s1_2"])), 4),
            }
        borderline_Ex_sensitivity[nucl_ex] = ex_map

    # Sensitivity check: substituting 13-model and top-8 mass-model Q_EC std for AME2026 dQ_EC in MC
    # across all 5 flagged >1 nuclei, key candidates, and borderline published Table S2 nuclei
    top8_cols = ["Q_FRDM12", "Q_HFB24", "Q_SV", "Q_SKP", "Q_WS4", "Q_WS4_RBF", "Q_BCPM", "Q_D1M"]
    qec_multimodel_mc_sensitivity = {}
    for idx_q, nucl_q in enumerate(("Mc286", "Sg267", "Db265", "Bh266", "Db262", "Hs269", "Db266", "Rg282", "Nh286", "Hs270", "Db259", "Fl290")):
        rr = cand_by_nucl[nucl_q]; qm = qmod.get(nucl_q, {})
        if not qm or not qm.get("Q_model_std"):
            continue
        Z_q = rr["Z"]; Q0_q = rr["QEC_26_MeV"]
        dq_13 = float(qm["Q_model_std"])
        t8_vals = [float(qm[c]) for c in top8_cols if qm.get(c)]
        dq_t8 = float(np.std(t8_vals, ddof=1)) if len(t8_vals) >= 2 else dq_13
        b_q = bound_by_Z[Z_q]
        Bs_q = {"1s1_2": b_q["B_1s_keV"] / 1000.0, "2s1_2": b_q["B_2s_keV"] / 1000.0,
                "1p1_2": b_q["B_2p1_keV"] / 1000.0, "3s1_2": b_q["B_3s_keV"] / 1000.0,
                "2p1_2": b_q["B_3p1_keV"] / 1000.0, "4s1_2": 0.004, "3p1_2": 0.003}
        ps0_q = max(sum(wf * max(Q0_q - Bs_q[o], 0.0) ** 2 for o, wf in w_frac_og.items()), 1e-30)
        sig_T_q = math.sqrt(math.log(1.0 + (rr["dT26_s"] / rr["T26_s"]) ** 2))
        sig_o_q = math.sqrt(rr["sig_stat"] ** 2 + rr["sig_func"] ** 2 + rr["sig_lep"] ** 2 + sig_T_q ** 2)
        entry_q = {"dQ_AME26_MeV": round(rr["dQEC_26_MeV"], 3), "dQ_13model_MeV": round(dq_13, 3), "dQ_top8_MeV": round(dq_t8, 3),
                   "bw_AME26_med": round(rr["bw_med"], 5)}
        for lbl_q, dq_use, s_off in (("13model", dq_13, 100), ("top8", dq_t8, 200)):
            rng_q = np.random.default_rng(20261250 + idx_q + s_off)
            Qs_q = rng_q.normal(Q0_q, dq_use, 200000)
            z_oq = rng_q.standard_normal(200000)
            ps_sq = sum(wf * np.maximum(Qs_q - Bs_q[o], 0.0) ** 2 for o, wf in w_frac_og.items())
            bw_q = rr["R_26_rel_geom"] * np.exp(z_oq * sig_o_q) * (ps_sq / ps0_q)
            q16_q, q50_q, q84_q = np.percentile(bw_q, [16, 50, 84])
            entry_q[f"bw_{lbl_q}_med"] = round(float(q50_q), 5)
            entry_q[f"bw_{lbl_q}_p16"] = round(float(q16_q), 5)
            entry_q[f"bw_{lbl_q}_p84"] = round(float(q84_q), 5)
        qec_multimodel_mc_sensitivity[nucl_q] = entry_q

    # Audit check: 267Sg gs (14 m = 840 s, 9/2+#, flagged >1) vs NUBASE2026 isomer 267mSg (130 s, 1/2-#)
    sg267_r = cand_by_nucl["Sg267"]
    sg267m_ar = an_by_key.get((106, 267, 1))
    sg267_isomer_audit = {
        "gs_T26_s": sg267_r["T26_s"], "gs_bw_med": round(sg267_r["bw_med"], 5), "gs_P_gt_1": round(sg267_r["P_bw_gt_1"], 5),
        "iso_T26_s": float(sg267m_ar["T26_s"]) if sg267m_ar else 130.0,
        "iso_Jpi26": sg267m_ar["Jpi26"] if sg267m_ar else "1/2-#",
        "iso_decay26": sg267m_ar["decay26"] if sg267m_ar else "SF~100;A ?",
        "iso_bw_at_eqfill_rate": round(sg267_r["lam_w_pred_med_s"] * (float(sg267m_ar["T26_s"]) if sg267m_ar else 130.0) / math.log(2.0), 5),
    }

    # Cross-family nuclear-structure check: non-relativistic Skyrme SLy4 HF+BCS+QRPA (allowed GT 1+ only,
    # Sarriguren PLB 815, 136149 (2021) & PRC 105, 014312 (2022), data/sarriguren_sly4_z104_118.csv)
    # vs. relativistic point-coupling DD-PC1/DD-PCX pnRQRPA (1+ alone and relativistic-lepton-corrected total)
    sarr_path = DATA / "sarriguren_sly4_z104_118.csv"
    sarr_rows = list(csv.DictReader(open(sarr_path))) if sarr_path.exists() else []
    xfam_rows = []
    for sr in sarr_rows:
        nucl_s = sr["nucl"]
        if nucl_s not in d1 or nucl_s in any_placeholder_nucls:
            continue
        Z_s = int(sr["Z"]); A_s = int(sr["A"]); t_sly = float(sr["T_SLy4_1p_s"])
        r1s = d1[nucl_s]; rxs = dx[nucl_s]
        l1p_1 = inv_or_zero(r1s["EC_1p"]) + inv_or_zero(r1s["Bp_1p"])
        l1p_x = inv_or_zero(rxs["EC_1p"]) + inv_or_zero(rxs["Bp_1p"])
        t1p_1 = math.log(2.0) / l1p_1 if l1p_1 > 0 else np.nan
        t1p_x = math.log(2.0) / l1p_x if l1p_x > 0 else np.nan
        cr_s = comp_by_nucl[nucl_s]
        c_ec_s = bound_by_Z[Z_s]["DHFS_Sl_over_LO_vol"]
        if nucl_s in cand_by_nucl:
            t_rel_s = math.log(2.0) / cand_by_nucl[nucl_s]["lam_w_pred_med_s"]
        else:
            t_rel_s = math.sqrt(cr_s["T_DDPC1_s"] * cr_s["T_DDPCX_s"]) / c_ec_s
        an_s = an_gs.get((Z_s, A_s), {})
        t26_s = float(an_s["T26_s"]) if an_s.get("T26_s") else np.nan
        bw_sly_s = (t26_s / t_sly) if np.isfinite(t26_s) else np.nan
        xfam_rows.append({
            "nucl": nucl_s, "Z": Z_s, "A": A_s, "source": sr["source"],
            "T_SLy4_1p_s": t_sly, "T_DDPC1_1p_s": t1p_1, "T_DDPCX_1p_s": t1p_x,
            "T_DDPC1_tot_LO_s": cr_s["T_DDPC1_s"], "T_DDPCX_tot_LO_s": cr_s["T_DDPCX_s"],
            "T_DDPC_rel_s": t_rel_s,
            "ratio_SLy4_over_DDPC1_1p": t_sly / t1p_1 if np.isfinite(t1p_1) else np.nan,
            "ratio_SLy4_over_DDPC_rel": t_sly / t_rel_s,
            "T26_s": t26_s if np.isfinite(t26_s) else "",
            "bw_SLy4_T26": bw_sly_s if np.isfinite(bw_sly_s) else "",
        })
    write_csv(RES / "cross_family_sly4_vs_ddpc.csv", xfam_rows)

    def _xf_stats(sub):
        lt = np.array([math.log10(x["ratio_SLy4_over_DDPC_rel"]) for x in sub])
        l1 = np.array([math.log10(x["ratio_SLy4_over_DDPC1_1p"]) for x in sub if np.isfinite(x["ratio_SLy4_over_DDPC1_1p"])])
        return {
            "n": len(sub),
            "tot_med_dex": round(float(np.median(lt)), 3),
            "tot_med_ratio": round(float(10.0 ** np.median(lt)), 2),
            "tot_rms_dex": round(float(np.sqrt(np.mean(lt ** 2))), 3),
            "tot_rms_factor": round(float(10.0 ** np.sqrt(np.mean(lt ** 2))), 2),
            "tot_range": [round(float(10.0 ** np.min(lt)), 2), round(float(10.0 ** np.max(lt)), 1)],
            "gt1p_med_dex": round(float(np.median(l1)), 3),
            "gt1p_med_ratio": round(float(10.0 ** np.median(l1)), 2),
            "gt1p_rms_dex": round(float(np.sqrt(np.mean(l1 ** 2))), 3),
            "gt1p_rms_factor": round(float(10.0 ** np.sqrt(np.mean(l1 ** 2))), 2),
            "gt1p_range": [round(float(10.0 ** np.min(l1)), 3), round(float(10.0 ** np.max(l1)), 1)],
        }

    cross_family_sly4_audit = {
        "n_tabulated_sly4": len(sarr_rows),
        "n_clean_overlap_z104_118": len(xfam_rows),
        "elements_covered": sorted(set(x["Z"] for x in xfam_rows)),
        "all_z104_118": _xf_stats(xfam_rows),
        "z104_109": _xf_stats([x for x in xfam_rows if x["Z"] <= 109]),
        "z110_118": _xf_stats([x for x in xfam_rows if x["Z"] >= 110]),
        "key_benchmark_cases": {
            x["nucl"]: {
                "T_SLy4_1p_s": x["T_SLy4_1p_s"],
                "T_DDPC_rel_s": round(x["T_DDPC_rel_s"], 2),
                "ratio_SLy4_over_DDPC_rel": round(x["ratio_SLy4_over_DDPC_rel"], 2),
                "ratio_SLy4_over_DDPC1_1p": round(x["ratio_SLy4_over_DDPC1_1p"], 3),
                "bw_SLy4_T26": round(x["bw_SLy4_T26"], 4) if x["bw_SLy4_T26"] != "" else None,
            }
            for x in xfam_rows if x["nucl"] in ("Rf255", "Rf257", "Rf259", "Db263", "Sg267", "Db265", "Hs270", "Og295", "Fl288")
        },
    }
    print(f"  Cross-family Skyrme SLy4 vs DD-PC (n={len(xfam_rows)}, Z=104-118): "
          f"1+ GT RMS={cross_family_sly4_audit['all_z104_118']['gt1p_rms_dex']:.3f} dex ({cross_family_sly4_audit['all_z104_118']['gt1p_rms_factor']:.1f}x); "
          f"tot RMS={cross_family_sly4_audit['all_z104_118']['tot_rms_dex']:.3f} dex ({cross_family_sly4_audit['all_z104_118']['tot_rms_factor']:.1f}x)")

    # Spectroscopic J^pi selection-rule & Nilsson-blocking audit from NUBASE2026 (parent -> daughter states)
    nub_by_za = {}
    for nr in csv.DictReader(open(DATA / "ame_nubase_z101_118.csv")):
        nub_by_za.setdefault((int(nr["Z"]), int(nr["A"])), []).append(nr)
    spec_targets = [
        (104, 255, "Rf255"), (104, 257, "Rf257"), (104, 259, "Rf259"),
        (105, 256, "Db256"), (105, 258, "Db258"), (105, 260, "Db260"),
        (105, 262, "Db262"), (105, 263, "Db263"), (106, 261, "Sg261"),
        (106, 267, "Sg267"), (107, 260, "Bh260"), (107, 266, "Bh266"),
    ]
    spectroscopic_selection_rules_audit = {}
    for Z_sp, A_sp, nucl_sp in spec_targets:
        p_states = [
            {"iso": int(x["iso"]), "Ex_keV": x["Ex_keV"] or "0", "Jpi": x["Jpi26"], "T26": x["T26_raw"], "bp": x["bp26_tok"]}
            for x in nub_by_za.get((Z_sp, A_sp), []) if int(x["iso"]) <= 2
        ]
        d_states = [
            {"iso": int(x["iso"]), "Ex_keV": x["Ex_keV"] or "0", "Jpi": x["Jpi26"], "T26": x["T26_raw"]}
            for x in nub_by_za.get((Z_sp - 1, A_sp), []) if int(x["iso"]) <= 2
        ]
        spectroscopic_selection_rules_audit[nucl_sp] = {
            "parent_states": p_states,
            "daughter_states": d_states,
        }

    summary = {
        "n_ec_she_total_raw": len(comp_rows),
        "n_ec_she_z104_118_raw": len(raw_z104),
        "n_ec_she_total_clean": sp_clean_all["n"],
        "n_ec_she_z104_118_clean": sp_clean_z104["n"],
        "placeholder_excluded_all": sorted(any_placeholder_nucls),
        "placeholder_excluded_z104_118": sorted(n for n in any_placeholder_nucls if comp_by_nucl[n]["Z"] >= 104),
        "ec_she_total_vs_partials_audit": tot_audit,
        "ec_she_sentinel_audit": ec_she_sentinel_audit,
        "ec_she_general_ec_ge_1e9_bp_lt_1e9_audit": ec_she_general_anom_audit,
        "published_prc2025_table_s2_audit": {
            "n_total": len(pub_s2),
            "n_consistent_both_gt_005": pub_s2_both_unrounded,
            "n_z104_118_total": len(prc_s2_z104),
            "n_z104_118_consistent_both": len(prc_45_z104),
            "single_functional_z104_118": [n for n, p in sorted(pub_s2.items()) if p["Z"] >= 104 and not p["consistent_both"]],
            "added_vs_v1_all": sorted(set(pub_s2) - set(s2_v1)),
            "removed_vs_v1_all": sorted(set(s2_v1) - set(pub_s2)),
            "mismatches_gt_001_vs_ec_she_nub20": pub_s2_mismatches,
        },
        "published_prc2025_stat_unc_no238_257": {
            "med_rel_1p": no_stat["med_rel_1p"],
            "med_rel_1m": no_stat["med_rel_1m"],
            "min_rel_1m": no_stat["min_rel_1m"],
            "max_rel_1m": no_stat["max_rel_1m"],
            "med_rel_tot": no_stat["med_rel_tot"],
            "min_rel_tot": no_stat["min_rel_tot"],
            "max_rel_tot": no_stat["max_rel_tot"],
        },
        "ddpcx_over_ddpc1_clean_all": sp_clean_all,
        "ddpcx_over_ddpc1_clean_z104": sp_clean_z104,
        "ddpcx_over_ddpc1_excl_ec1m_z104": sp_no1m_z104,
        "ddpcx_over_ddpc1_excl_any_ec_sent_z104": sp_noany_z104,
        "ddpcx_over_ddpc1_raw_all_summary": {k: sp_raw_all[k] for k in ("n", "median_log10", "median_ratio", "frac_ge_2x", "n_outliers_ge_3x")},
        "ddpcx_over_ddpc1_raw_z104_summary": {k: sp_raw_z104[k] for k in ("n", "median_log10", "median_ratio", "frac_ge_2x", "n_outliers_ge_3x")},
        "prc2025_45_z104_dropped_below_5pct": prc_45_z104_dropped,
        "prc2025_s2_z104_dropped_below_5pct": prc_s2_z104_dropped,
        "prc2025_s2_z104_retained_both_func": prc_s2_z104_retained_both,
        "prc2025_s2_z104_retained_single_func": prc_s2_z104_retained_single,
        "prc2025_s2_z104_attribution": {r["nucl"]: r["attribution"] for r in pub_attr_rows if r["below_5pct"] or r["nucl"] in ("Rg282", "Nh286")},
        "prc2025_z104_nh286_retained_bw_med": float(cand_by_nucl["Nh286"]["bw_med"]),
        "prc2025_z104_rg282_ddpc1_only": {
            "R_26_rel_DDPC1": float(cand_by_nucl["Rg282"]["R_26_rel_DDPC1"]),
            "bw_med": float(cand_by_nucl["Rg282"]["bw_med"]),
            "bw_p16": float(cand_by_nucl["Rg282"]["bw_p16"]),
            "bw_p84": float(cand_by_nucl["Rg282"]["bw_p84"]),
            "with_typ_func_spread_sig": round(sig_func_typ, 4),
            "with_typ_func_spread_bw_med": round(rg282_with_typ_func["bw_med"], 5),
            "with_typ_func_spread_bw_p16": round(rg282_with_typ_func["bw_p16"], 5),
            "with_typ_func_spread_bw_p84": round(rg282_with_typ_func["bw_p84"], 5),
        },
        "v1_table_s2_bridge": {
            "n_v1_total_present_in_ec_she": len([r for r in cand_rows if r["in_SM_S2_v1"]]),
            "v1_missing_from_ec_she": s2_v1_missing_ec_she,
            "n_v1_z104_present_in_ec_she": len(s2_v1_z104),
            "v1_z104_dropped_below_5pct": s2_v1_z104_dropped,
            "v1_z104_dropped_attribution": {r["nucl"]: r["attribution"] for r in s2_attr_rows if r["below_5pct"]},
        },
        "unmeasured_z104_flagged_exceeds_1": [
            {"nucl": r["nucl"], "in_PRC2025_S2": r["in_PRC2025_S2"], "in_SM_S2_v1": r["in_SM_S2_v1"],
             "T26_raw": r["T26_raw"], "T26_est": r["T26_est"],
             "bw_med": r["bw_med"], "bw_p16": r["bw_p16"], "bw_p84": r["bw_p84"], "P_bw_gt_1": r["P_bw_gt_1"]}
            for r in sorted(flagged_gt1, key=lambda x: -x["bw_med"])
        ],
        "non_prc2025_s2_z104_above_5pct_unmeasured_all": non_prc_s2_z104_unmeas_all,
        "non_prc2025_s2_z104_above_5pct_unmeasured_le_1": non_prc_s2_z104_unmeas_le_1,
        "non_prc2025_s2_z104_above_5pct_measured_cond": non_prc_s2_z104_meas,
        "mean_logN_T_sensitivity": mean_logn_sens,
        "clipped_normal_T_sensitivity": clipg_sens,
        "legacy_v1_stat_unc_sensitivity": legacy_v1_stat_sens,
        "meas_z104_count": len(meas_104),
        "meas_z104_rms_log10_pred_exp": float(np.sqrt(np.mean([math.log10(r["ratio_pred_over_exp"]) ** 2 for r in meas_104]))) if meas_104 else None,
        "meas_z104_rms_log10_excl_rf255": float(np.sqrt(np.mean([math.log10(r["ratio_pred_over_exp"]) ** 2 for r in meas_104 if r["nucl"] != "Rf255"]))) if meas_104 else None,
        "meas_z101_103_count": len(meas_101_103),
        "meas_z101_103_rms_log10_pred_exp": float(np.sqrt(np.mean([math.log10(r["ratio_pred_over_exp"]) ** 2 for r in meas_101_103]))) if meas_101_103 else None,
        "median_stat_rel_unc_v1_S2": med_stat_rel_v1,
        "table_s2_v1_deconv_audit": table_s2_v1_deconv_audit,
        "mc286_nubase2026_unit_audit": mc286_audit,
        "rf255_chakma2023_upper_limit_audit": rf255_chakma_audit,
        "upper_limit_constraints_audit": upper_limit_constraints_audit,
        "borderline_Ex_sensitivity": borderline_Ex_sensitivity,
        "qec_multimodel_mc_sensitivity": qec_multimodel_mc_sensitivity,
        "sg267_isomer_audit": sg267_isomer_audit,
        "cross_family_sly4_audit": cross_family_sly4_audit,
        "qed_uehling_audit": qed_uehling_audit,
        "continuum_ff_M0_N0_audit": continuum_ff_M0_N0_audit,
        "spectroscopic_selection_rules_audit": spectroscopic_selection_rules_audit,
        "isomer_partial_weak_halflife_audit": isomer_partial_audit,
        "continuum_radius_A_sensitivity": rad_A_sens,
        "bound_ec_z_weight_sensitivity": z_weight_sens,
        "reweight_stats": reweight_stats,
        "n_betaplus_active_z104_118_clean": len(bp_clean_rows),
        "n_betaplus_active_z104_118_raw": len(bp_impact_rows),
        "max_betaplus_frac_z104_118_clean": (
            {"nucl": max(bp_clean_rows, key=lambda x: x["bp_frac_rel"])["nucl"],
             "bp_frac_LO": max(bp_clean_rows, key=lambda x: x["bp_frac_rel"])["bp_frac_LO"],
             "bp_frac_rel": max(bp_clean_rows, key=lambda x: x["bp_frac_rel"])["bp_frac_rel"]}
            if bp_clean_rows else None),
        "max_betaplus_frac_z104_118_raw_incl_placeholder": (
            {"nucl": max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])["nucl"],
             "bp_frac_LO": max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])["bp_frac_LO"],
             "bp_frac_rel": max(bp_impact_rows, key=lambda x: x["bp_frac_rel"])["bp_frac_rel"],
             "note": "Excluded from clean max: DD-PC1 Nh287 has unphysical EC(1-)=1e10 placeholder alongside finite Bp(1-)=1.86e5 s"}
            if bp_impact_rows else None),
    }
    return summary


def main():
    t0 = time.time()
    w_frac_og, dh117, mod_a_stats = module_a_benchmarks_and_convergence()
    bound_by_Z, dh_cache, z_weight_sens, qed_uehling_audit = module_b_bound_ec_Z101_118(w_frac_og)
    f0_tables, Zd_grid, rad_A_sens, continuum_ff_M0_N0_audit = module_c_continuum_betaplus(dh_cache)
    summary = module_d_propagation_and_validation(bound_by_Z, f0_tables, Zd_grid, dh_cache, w_frac_og, mod_a_stats, z_weight_sens, rad_A_sens, qed_uehling_audit, continuum_ff_M0_N0_audit)
    summary["total_runtime_s"] = round(time.time() - t0, 2)
    (RES / "summary_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nDONE in {summary['total_runtime_s']:.2f} s. Results saved to {RES}")


if __name__ == "__main__":
    main()
