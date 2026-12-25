#!/usr/bin/env python3
"""
Main quantitative production scan for PC-002216 (part 1):
  1) Ultra-low-T asymptotics lambda(T -> 0) verifying whether pure plasmon
     and plasmon+polar-phonon cross lambda=1 at ANY T > 0
  2) Cooperative phonon + plasmon synergy: required lambda_ph for T_c = 3.8 K
     and exact effective Coulomb pseudopotential mu*_eff (static vs plasmon vs full)
  3) Carrier density scan n = 1e17 to 4e20 cm^-3 (all channels & modes)
  4) Heavy-mass & 3D UEG Rietschel-Sham benchmark (rs = 0.14 to 5.0, m* = 0.155 to 2.6 m_e)
  5) Material parameter sensitivity (eps_inf, M, vp, vz, Sushkov2010 vs WBF2015, chi, Hubbard G)
"""
from __future__ import annotations
import json
import os
import numpy as np
from scipy import optimize
import dirac_rpa as dr
import eliashberg as el


def run_ultralow_T():
    print("=== 1. Ultra-low-T asymptotics at n=1.4e20 cm^-3 (A1g, A1u, Eu) ===")
    n = 1.4e20
    sol_p = el.DiracEliashbergSolver(n, mode="plasmon_only")
    sol_ph = el.DiracEliashbergSolver(n, mode="phonon_only")
    sol_f = el.DiracEliashbergSolver(n, mode="full")
    Ts = [1e-6, 1e-4, 1e-2, 0.1, 1.0, 3.8, 10.0]
    out = {}
    for cut in [1.0, 15.0]:
        print(f"--- cut = {cut:.1f} EF ---")
        rows = []
        for T in Ts:
            Te = T * dr.KB_EV
            lp_g, _ = sol_p.solve(Te, "A1g", cut, cut, M_disc=16, n_log=48, n_xi=16, n_ang=24)
            lp_u, _ = sol_p.solve(Te, "A1u", cut, cut, M_disc=16, n_log=48, n_xi=16, n_ang=24)
            lp_e, _ = sol_p.solve(Te, "Eu",  cut, cut, M_disc=16, n_log=48, n_xi=16, n_ang=24)
            lph_g, _ = sol_ph.solve(Te, "A1g", cut, cut, M_disc=16, n_log=48, n_xi=16, n_ang=24)
            lf_g, _ = sol_f.solve(Te, "A1g", cut, cut, M_disc=16, n_log=48, n_xi=16, n_ang=24)
            lf_u, _ = sol_f.solve(Te, "A1u", cut, cut, M_disc=16, n_log=48, n_xi=16, n_ang=24)
            print(f"  T={T:8.1e} K | pl(A1g,A1u,Eu)={lp_g:.4f},{lp_u:.4f},{lp_e:.4f} | ph(A1g)={lph_g:.4f} | full(A1g,A1u)={lf_g:.4f},{lf_u:.4f}")
            rows.append({"T_K": T, "pl_A1g": lp_g, "pl_A1u": lp_u, "pl_Eu": lp_e,
                         "ph_A1g": lph_g, "full_A1g": lf_g, "full_A1u": lf_u})
        out[f"cut_{cut:.1f}"] = rows
    return out


def run_cooperative_phonon():
    print("\n=== 2. Cooperative Phonon + Plasmon at n=1.4e20 cm^-3, T=3.8 K (w_D = 15 meV) ===")
    n = 1.4e20
    T38 = 3.8 * dr.KB_EV
    wD = 0.015  # ~174 K Debye scale (Kriener 2011)
    # Use cut = 1.0 EF and 15.0 EF
    out = {}
    for cut in [1.0, 15.0]:
        print(f"--- cut = {cut:.1f} EF ---")
        rows = []
        # Pure phonon baseline (no Coulomb)
        ws, wts, _ = el.build_matsubara_grid(T38, cut * 0.3434, M_disc=16, n_log=40)
        def find_lam_ph(solver, inc_chi=False):
            if solver is None:
                def f(lp):
                    l, _ = el.solve_fs_eliashberg(ws, wts, lambda nu: -lp * (wD**2 / (wD**2 + nu**2)), include_Z=True)
                    return l - 1.0
                return float(optimize.brentq(f, 0.05, 1.5, xtol=1e-4))
            def f(lp):
                l, _ = solver.solve(T38, "A1g", cut, cut, M_disc=16, n_log=32, n_xi=14, n_ang=20,
                                    include_Z=True, include_chi=inc_chi, extra_phonon_lam=lp, extra_phonon_wD=wD)
                return l - 1.0
            return float(optimize.brentq(f, 0.05, 1.5, xtol=1e-4))

        lp_bare = find_lam_ph(None)
        sol_zero = el.DiracEliashbergSolver(n, mode="static_inf", dset=dr.make_dielec_const(1e12, "zero"))
        lp_dirac_bare = find_lam_ph(sol_zero)
        print(f"  bare_FS={lp_bare:.4f}, bare_dirac_offshell(W=0)={lp_dirac_bare:.4f}")
        res_modes = {"bare_dirac_offshell": {"lam_ph_req": lp_dirac_bare}}
        for mode in ["static_0", "static_inf", "phonon_only", "plasmon_only", "full"]:
            sol = el.DiracEliashbergSolver(n, mode=mode)
            lp_req = find_lam_ph(sol)
            lam_at_bare, _ = sol.solve(T38, "A1g", cut, cut, M_disc=16, n_log=32, n_xi=14, n_ang=20,
                                       include_Z=True, extra_phonon_lam=lp_bare, extra_phonon_wD=wD)
            def f_mu(mu_s):
                l, _ = el.solve_fs_eliashberg(ws, wts, lambda nu: -lp_req * (wD**2 / (wD**2 + nu**2)),
                                              include_Z=True, mu_extra=mu_s)
                return l - 1.0
            mu_star = float(optimize.brentq(f_mu, -0.3, 0.5, xtol=1e-4))
            print(f"  {mode:12s}: lam_ph_req(3.8K)={lp_req:.4f} (d_dirac={lp_req-lp_dirac_bare:+.4f}), mu*_eff={mu_star:+.4f}, lam(lp_bare={lp_bare:.3f})={lam_at_bare:.4f}")
            res_modes[mode] = {"lam_ph_req": lp_req, "delta_vs_bare": lp_req - lp_bare,
                               "delta_vs_dirac_bare": lp_req - lp_dirac_bare,
                               "mu_star_eff_at_wcut": mu_star, "lam_at_lp_bare": lam_at_bare}
        # Compute Tc(lp = lp_req_static_inf) for plasmon_only and full vs static_inf!
        lp_ref = res_modes["static_inf"]["lam_ph_req"]
        tc_comp = {}
        for mode in ["static_inf", "plasmon_only", "phonon_only", "full"]:
            sol = el.DiracEliashbergSolver(n, mode=mode)
            def fT(logT):
                T_eV = np.exp(logT) * dr.KB_EV
                l, _ = sol.solve(T_eV, "A1g", cut, cut, M_disc=16, n_log=32, n_xi=14, n_ang=20,
                                 include_Z=True, extra_phonon_lam=lp_ref, extra_phonon_wD=wD)
                return l - 1.0
            # Bracket around 3.8 K
            if mode == "static_inf":
                tc_comp[mode] = 3.8
            else:
                l_lo, l_hi = np.log(0.1), np.log(80.0)
                if fT(l_lo) < 0:
                    tc_comp[mode] = 0.0
                elif fT(l_hi) > 0:
                    tc_comp[mode] = 80.0
                else:
                    tc_comp[mode] = float(np.exp(optimize.brentq(fT, l_lo, l_hi, xtol=1e-2)))
            print(f"  At fixed lam_ph={lp_ref:.4f} (T_c[static_inf]=3.8K) -> T_c[{mode}] = {tc_comp[mode]:.2f} K")
        # Also compute standard Morel-Anderson mu*_eff defined at cutoff wD = 15 meV (i.e. 1/(lam-mu*) = ln(1.13 wD/Tc))
        # Using bare phonon check:
        res_modes["bare_no_coulomb"] = {"lam_ph_req": lp_bare}
        res_modes["Tc_at_lp_ref_K"] = tc_comp
        res_modes["lp_ref"] = lp_ref
        out[f"cut_{cut:.1f}"] = res_modes
    return out


def run_density_scan():
    print("\n=== 3. Carrier Density Scan n = 1e17 .. 4e20 cm^-3 (T = 3.8 K, cut = 1.0 & 15.0 EF) ===")
    T38 = 3.8 * dr.KB_EV
    densities = [1e17, 1e18, 1e19, 3e19, 1e20, 1.4e20, 2e20, 4e20]
    rows = []
    print(f"{'n':>9} {'EF(meV)':>7} {'wp/EF':>6} {'pl1_g':>7} {'pl1_u':>7} {'fl1_g':>7} {'fl1_u':>7} {'pl15_g':>7} {'fl15_g':>7} {'Z_fl1':>6}")
    for n in densities:
        sp = el.DiracEliashbergSolver(n, mode="plasmon_only")
        sf = el.DiracEliashbergSolver(n, mode="full")
        d = sp.d
        # Analytical unscreened-by-phonons wp_perp/EF
        wp_p = np.sqrt(4 * np.pi * dr.E2_4PIEPS0 * d["n"] * d["vp"]**2 / (29.0 * d["mu"]))
        # Guard small EF where pi*T > 0.5*EF (T=3.8K -> pi*T=1.03 meV, EF=5.8 meV at 1e17 -> fine!)
        pl1_g, _ = sp.solve(T38, "A1g", 1.0, 1.0, 16, 32, 14, 20)
        pl1_u, _ = sp.solve(T38, "A1u", 1.0, 1.0, 16, 32, 14, 20)
        fl1_g, ifl = sf.solve(T38, "A1g", 1.0, 1.0, 16, 32, 14, 20)
        fl1_u, _ = sf.solve(T38, "A1u", 1.0, 1.0, 16, 32, 14, 20)
        pl15_g, _ = sp.solve(T38, "A1g", 15.0, 15.0, 16, 32, 14, 20)
        fl15_g, _ = sf.solve(T38, "A1g", 15.0, 15.0, 16, 32, 14, 20)
        print(f"{n:9.1e} {d['EF']*1e3:7.1f} {wp_p/d['EF']:6.3f} {pl1_g:+7.4f} {pl1_u:+7.4f} {fl1_g:+7.4f} {fl1_u:+7.4f} {pl15_g:+7.4f} {fl15_g:+7.4f} {ifl['Z_kF0']:6.3f}")
        rows.append({"n_cm3": n, "EF_eV": d["EF"], "wp_inf_perp_EF": float(wp_p / d["EF"]),
                     "pl_cut1_A1g": pl1_g, "pl_cut1_A1u": pl1_u, "full_cut1_A1g": fl1_g, "full_cut1_A1u": fl1_u,
                     "pl_cut15_A1g": pl15_g, "full_cut15_A1g": fl15_g, "Z_full_cut1": ifl["Z_kF0"]})
    return rows


def run_ueg_and_heavy_mass():
    print("\n=== 4. 3D UEG Rietschel-Sham Benchmark & Bi2Se3 Heavy-Mass Sensitivity ===")
    # Part A: pure UEG (eps_inf = 1) Tc/EF across rs = 0.2 .. 5.0 (with Z, both chi=False and chi=True)
    ueg_rows = []
    print("Pure 3D UEG (eps_inf=1, cut=15 EF, T=1e-3 EF):")
    for rs in [0.15, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0]:
        EF = dr.HBAR2_2ME * ((9*np.pi/4)**(1/3) / (rs * 2*dr.HBAR2_2ME/dr.E2_4PIEPS0))**2
        l_noz, i_noz = el.solve_offshell_eliashberg_ueg(1e-3*EF, rs, eps_inf=1.0, E_cut_EF=15.0, w_cut_EF=15.0,
                                                        M_disc=12, n_log=32, n_xi=12, n_ang=20, include_Z=True, include_chi=False)
        l_c1, _ = el.solve_offshell_eliashberg_ueg(1e-3*EF, rs, eps_inf=1.0, E_cut_EF=1.0, w_cut_EF=1.0,
                                                   M_disc=12, n_log=32, n_xi=12, n_ang=20, include_Z=True, include_chi=False)
        l_chi, i_chi = el.solve_offshell_eliashberg_ueg(1e-3*EF, rs, eps_inf=1.0, E_cut_EF=15.0, w_cut_EF=15.0,
                                                        M_disc=12, n_log=32, n_xi=12, n_ang=20, include_Z=True, include_chi=True)
        # Find Tc/EF for rs >= 2.0 (where lam > 1 occurs!)
        tc_ef = 0.0
        if rs >= 2.5:
            def fT(logr):
                l, _ = el.solve_offshell_eliashberg_ueg(np.exp(logr)*EF, rs, eps_inf=1.0, E_cut_EF=15.0, w_cut_EF=15.0,
                                                        M_disc=12, n_log=32, n_xi=12, n_ang=20, include_Z=True, include_chi=False)
                return l - 1.0
            if fT(np.log(1e-5)) > 0 and fT(np.log(5e-2)) < 0:
                tc_ef = float(np.exp(optimize.brentq(fT, np.log(1e-5), np.log(5e-2), xtol=2e-2)))
        print(f"  rs={rs:4.2f} (wp/EF={i_noz['wp_eV']/EF:.2f}): lam(cut1)={l_c1:+.4f}, lam(cut15)={l_noz:+.4f}, lam(chi,15)={l_chi:+.4f}, Z={i_noz['Z_kF0']:.3f}, Tc/EF={tc_ef:.2e}")
        ueg_rows.append({"rs": rs, "wp_EF": i_noz["wp_eV"]/EF, "lam_cut1": l_c1, "lam_cut15": l_noz,
                         "lam_chi_cut15": l_chi, "Z_kF0": i_noz["Z_kF0"], "Tc_over_EF": tc_ef})

    # Part B: Parabolic Bi2Se3 at n = 1.4e20 cm^-3, eps_inf = 25.6, varying m* = 0.155 .. 2.6 m_e
    print("\nParabolic Bi2Se3 (n=1.4e20, eps_inf=25.6, T=3.8 K):")
    n_A3 = 1.4e20 / dr.CM3_TO_A3
    kF = (3 * np.pi**2 * n_A3) ** (1.0 / 3.0)
    mass_rows = []
    for m_me in [0.155, 0.24, 0.50, 1.00, 1.80, 2.60]:
        aB = 2.0 * dr.HBAR2_2ME * 25.6 / (m_me * dr.E2_4PIEPS0)
        rs = (9 * np.pi / 4) ** (1.0 / 3.0) / (kF * aB)
        EF = (dr.HBAR2_2ME / m_me) * kF**2
        T38 = 3.8 * dr.KB_EV
        l1, i1 = el.solve_offshell_eliashberg_ueg(T38, rs, m_star_me=m_me, eps_inf=25.6, E_cut_EF=1.0, w_cut_EF=1.0,
                                                  M_disc=16, n_log=32, n_xi=14, n_ang=20, include_Z=True, include_chi=False)
        l15, i15 = el.solve_offshell_eliashberg_ueg(T38, rs, m_star_me=m_me, eps_inf=25.6, E_cut_EF=15.0, w_cut_EF=15.0,
                                                    M_disc=16, n_log=32, n_xi=14, n_ang=20, include_Z=True, include_chi=False)
        l15c, ic = el.solve_offshell_eliashberg_ueg(T38, rs, m_star_me=m_me, eps_inf=25.6, E_cut_EF=15.0, w_cut_EF=15.0,
                                                    M_disc=16, n_log=32, n_xi=14, n_ang=20, include_Z=True, include_chi=True)
        print(f"  m*={m_me:5.3f} m_e (rs={rs:.3f}, EF={EF*1e3:5.1f} meV, wp/EF={i1['wp_eV']/EF:.2f}): lam(cut1)={l1:+.4f}, lam(cut15)={l15:+.4f}, lam(chi,15)={l15c:+.4f}, Z={i15['Z_kF0']:.3f}")
        mass_rows.append({"m_star_me": m_me, "rs": rs, "EF_eV": EF, "wp_EF": i1["wp_eV"]/EF,
                          "lam_cut1": l1, "lam_cut15": l15, "lam_chi_cut15": l15c, "Z_cut15": i15["Z_kF0"]})
    return {"ueg_rs_scan": ueg_rows, "bi2se3_mass_scan": mass_rows}


def run_sensitivity():
    print("\n=== 5. Material Parameter Sensitivity at n=1.4e20 cm^-3, T=3.8 K (cut=1.0 & 15.0 EF) ===")
    T38 = 3.8 * dr.KB_EV
    configs = [
        ("WBF2015_base (M=0.15, vp=3.33, vz=2.26)", 0.15, 3.33, 2.26, dr.DIELEC_WBF2015),
        ("Sushkov2010  (M=0.15, vp=3.33, vz=2.26)", 0.15, 3.33, 2.26, dr.DIELEC_SUSHKOV2010),
        ("Wray_iso     (M=0.15, vp=3.80, vz=3.80)", 0.15, 3.80, 3.80, dr.DIELEC_WBF2015),
        ("Liu_iso      (M=0.15, vp=3.33, vz=3.33)", 0.15, 3.33, 3.33, dr.DIELEC_WBF2015),
        ("Aniso_vz1.0  (M=0.15, vp=3.33, vz=1.00)", 0.15, 3.33, 1.00, dr.DIELEC_WBF2015),
        ("Aniso_vz0.5  (M=0.15, vp=3.33, vz=0.50)", 0.15, 3.33, 0.50, dr.DIELEC_WBF2015),
        ("Mass_0.10    (M=0.10, vp=3.33, vz=2.26)", 0.10, 3.33, 2.26, dr.DIELEC_WBF2015),
        ("Mass_0.28    (M=0.28, vp=3.33, vz=2.26)", 0.28, 3.33, 2.26, dr.DIELEC_WBF2015),
        ("eps_inf=15   (const)",                     0.15, 3.33, 2.26, dr.make_dielec_const(15.0, "eps15")),
        ("eps_inf=10   (const)",                     0.15, 3.33, 2.26, dr.make_dielec_const(10.0, "eps10")),
        ("eps_inf=40   (const)",                     0.15, 3.33, 2.26, dr.make_dielec_const(40.0, "eps40")),
    ]
    rows = []
    for label, M, vp, vz, dset in configs:
        sp = el.DiracEliashbergSolver(1.4e20, M=M, vp=vp, vz=vz, dset=dset, mode="plasmon_only")
        sf = el.DiracEliashbergSolver(1.4e20, M=M, vp=vp, vz=vz, dset=dset, mode="full")
        pl1_g, ip = sp.solve(T38, "A1g", 1.0, 1.0, 16, 32, 14, 20)
        pl1_u, _  = sp.solve(T38, "A1u", 1.0, 1.0, 16, 32, 14, 20)
        pl15_g, _ = sp.solve(T38, "A1g", 15.0, 15.0, 16, 32, 14, 20)
        fl1_g, ifl = sf.solve(T38, "A1g", 1.0, 1.0, 16, 32, 14, 20)
        fl15_g, _ = sf.solve(T38, "A1g", 15.0, 15.0, 16, 32, 14, 20)
        eps_i = (2/3)*dset["eps_inf_perp"] + (1/3)*dset["eps_inf_z"]
        wp_EF = np.sqrt(4*np.pi*dr.E2_4PIEPS0 * sp.d["n"] * sp.v_bar**2 / (eps_i * sp.mu)) / sp.EF
        print(f"  {label:40s} EF={sp.EF*1e3:5.1f} wp/EF={wp_EF:.3f} | pl1={pl1_g:+.4f}/{pl1_u:+.4f} pl15={pl15_g:+.4f} | fl1={fl1_g:+.4f} fl15={fl15_g:+.4f} | Zpl={ip['Z_kF0']:.3f}")
        rows.append({"label": label, "M": M, "vp": vp, "vz": vz, "dset": dset["name"],
                     "EF_eV": sp.EF, "wp_EF": float(wp_EF), "pl1_A1g": pl1_g, "pl1_A1u": pl1_u,
                     "pl15_A1g": pl15_g, "full1_A1g": fl1_g, "full15_A1g": fl15_g, "Z_pl": ip["Z_kF0"], "Z_full": ifl["Z_kF0"]})
    return rows


if __name__ == "__main__":
    results = {}
    results["ultralow_T"] = run_ultralow_T()
    results["cooperative_phonon"] = run_cooperative_phonon()
    results["density_scan"] = run_density_scan()
    results["ueg_and_heavy_mass"] = run_ueg_and_heavy_mass()
    results["sensitivity"] = run_sensitivity()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "main_scan.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved work/PC-002216/main_scan.json")
