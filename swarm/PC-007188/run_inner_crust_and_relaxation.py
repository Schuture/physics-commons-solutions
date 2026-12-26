from pathlib import Path
"""Production script 3: Realistic inner-crust zones (Negele-Vautherin Z1-Z5 beta=1,3 from
arXiv:1408.4298 + Wlazlowski 2016 TDDFT benchmarks from arXiv:2208.11494), self-consistent
steady-state equilibrium lag omega_inf(T), sensitivity to Lambda & entrainment,
post-glitch spin-relaxation time tau_relax(T), and nonlinear two-component glitch recovery curves.

Saves compact JSON to .tmp/PC-007188/data/inner_crust_relaxation.json.
"""
import json
import os
import numpy as np
from scipy.integrate import solve_ivp
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, crossover_summary
import crust_params as cp

(Path(__file__).resolve().parent / "data").mkdir(parents=True, exist_ok=True)


def zone_potential_spec(p, use_bare_xi=False, Lambda_override=None, f_free_override=None, c_gap=1.5):
    s = cp.derived_scales(p, use_bare_xi=use_bare_xi, Lambda_override=Lambda_override, f_free_override=f_free_override)
    # Choose potential family faithfully matching zone geometry:
    #   - Overlapping cores (b_perp/xi_p < 2.0, e.g. NV-Z4-b3, NV-Z5): smooth cos_sep washboard!
    #   - Repulsive IP (isolated): IP gate (c_gap=1.5)
    #   - Attractive NP (isolated): NP Gaussian lattice
    if s["b_perp_over_xip"] < 2.0:
        kind = "cos_sep"
        sig = None
        bp = max(s["b_perp_over_xip"], 0.25)
    elif p["kind"] == "IP":
        kind = "IP"
        sig = s["sigma_z"]
        bp = s["b_perp_over_xip"]
    else:
        kind = "NP"
        sig = s["sigma_z"]
        bp = s["b_perp_over_xip"]
    # Choose L_half and grid resolution appropriate for gamma
    g = s["gamma"]
    if g >= 10.0:
        Lh, nzc = 4.0, 20
    elif g >= 1.0:
        Lh, nzc = 5.0, 14
    elif g >= 0.15:
        Lh, nzc = 8.0, 10
    else:
        Lh, nzc = min(40.0, 5.0 / np.sqrt(max(g, 1e-6))), 6
        sig = None  # continuum accurate for gamma << 1!
    if kind == "cos_sep":
        Lh = min(30.0, max(5.0, 3.0 / np.sqrt(max(g, 1e-5))))
        nzc = max(6, int(round(120 / Lh)))
        sig = None
    return s, kind, sig, bp, c_gap, Lh, nzc


def make_eta_grid_system(p, eta, use_bare_xi=False, Lambda_override=None, f_free_override=None, c_gap=1.5, nzc_cap=16):
    s, kind, sig, bp, cg, _, _ = zone_potential_spec(p, use_bare_xi=use_bare_xi, Lambda_override=Lambda_override,
                                                     f_free_override=f_free_override, c_gap=c_gap)
    g = s["gamma"]
    # Exact bulge-length scaling: L_half ~ 5.5 / (sqrt(gamma) * (1 - eta)^{1/4})
    w_b = 1.0 / (np.sqrt(max(g, 1e-5)) * max(1.0 - eta, 0.02) ** 0.25)
    Lh = float(int(np.ceil(min(40.0, max(4.0, 6.0 * w_b)))))
    if g >= 10.0 and kind != "cos_sep":
        Lh = 4.0
    if kind == "cos_sep":
        sig = None
        nzc = max(3, int(round(90.0 / Lh)))
    elif g < 0.15 or Lh >= 16.0:
        sig = None  # continuum accurate to <1% for weak/broad bulges; keeps Nz fast!
        nzc = max(3, int(round(80.0 / Lh)))
    else:
        nzc = min(nzc_cap, 20 if g >= 10.0 else (12 if Lh <= 8.0 else 8))
    Nz = max(40, int(round(Lh * nzc)))
    z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
    pot = Potential(kind, g, z, sigma_z=sig, b_perp=bp, c_gap=cg)
    return s, kind, sig, bp, Lh, Nz, z, dz, D2, pot


def eval_zone_static_table(p, etas=(0.2, 0.4, 0.5, 0.65, 0.8, 0.9, 0.95, 0.98), **kwargs):
    s, kind, sig0, bp, cg, Lh0, nzc0 = zone_potential_spec(p, **kwargs)
    rows = []
    fc_ref = None
    for eta in etas:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(p, eta, **kwargs)
        fc = find_fc(z, dz, D2, pot)
        fc_ref = fc
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        xs, oks, _ = sys.solve_sphaleron(xm)
        if not (okm and oks):
            continue
        dE = float(sys.energy_static(xs) - sys.energy_static(xm))
        mu_m, _, _, _, _ = sys.static_spectrum(xm)
        mu_s, _, _, _, _ = sys.static_spectrum(xs)
        if mu_s is None or mu_s[0] >= 0:
            continue
        w0 = float(np.sqrt(mu_m[0]))
        wb = float(np.sqrt(-mu_s[0]))
        T0_K = (wb / (2.0 * np.pi)) * s["T_OmegaK"]
        Tq0_K = 0.5 * w0 * s["T_OmegaK"]
        wc_rad_s = (fc / s["gamma"]) * s["omega_0_rad_s"]
        dE_MeV = dE * s["E_star"]
        rows.append(dict(eta_f=float(eta), dE_t=dE, dE_MeV=float(dE_MeV), w0=w0, wb=wb,
                         T0_K=float(T0_K), Tq0_K=float(Tq0_K), wc_rad_s=float(wc_rad_s),
                         L_half=Lh, Nz=Nz, xsp_end_diff=float(abs(xs[-1] - xm[-1]))))
    # Also compute Fujiwara 2023 / Nam 2025 formula: omega_0 = pi kappa Lambda / (4 R_ws^2)
    Lam = kwargs.get("Lambda_override", p["Lambda"])
    if Lam is None:
        Lam = p["Lambda"]
    T_q_F23 = (np.pi**2 / 4.0) * cp.HBAR2_2M * Lam / (p["R_ws"] ** 2 * cp.K_B_MEV)
    T_q_LL_weak = 0.2e-3 * (Lam / 3.0) * (p["b_z"] / 50.0) ** (-2) / cp.K_B_MEV
    T_q_LL_strong = 60.0e-3 * (Lam / 3.0) * (p["b_z"] / 50.0) ** (-2) / cp.K_B_MEV
    mu_m_core = 0.25 * Lam * (p["xi"] / p["b_z"]) ** 2
    mass_shift_05 = None
    if rows:
        row05 = min(rows, key=lambda r: abs(r["eta_f"] - 0.5))
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(p, row05["eta_f"], **kwargs)
        fc05 = find_fc(z, dz, D2, pot)
        sys05 = VortexSystem(z, dz, D2, pot, row05["eta_f"] * fc05)
        xm05, okm, _ = sys05.solve_min()
        xs05, oks, _ = sys05.solve_sphaleron(xm05)
        if okm and oks:
            nu_m = sys05.crossover_T0_with_mass_drag(xs05, mu_m=mu_m_core, alpha_d=0.0)
            mass_shift_05 = float(nu_m / row05["wb"])
    if fc_ref is None:
        fc_ref = 0.0
    return dict(
        name=p["name"], zone=p["zone"], beta=p["beta"], rho=p["rho"],
        kind_phys=p["kind"], kind_model=kind, b_z=p["b_z"], xi_p=s["xi_p"],
        b_perp_over_xip=s["b_perp_over_xip"], sigma_z_model=sig0,
        gamma=s["gamma"], Lambda_Q=s["Lambda_Q"], E_star_MeV=s["E_star"],
        T_OmegaK=s["T_OmegaK"], T_K=s["T_K"], T_q_F23=float(T_q_F23),
        T_q_LL_weak=float(T_q_LL_weak), T_q_LL_strong=float(T_q_LL_strong),
        wc_rad_s=float((fc_ref / s["gamma"]) * s["omega_0_rad_s"]),
        mu_m_core=float(mu_m_core), mass_T0_ratio_05=mass_shift_05,
        fc_over_g=float(fc_ref / s["gamma"]), L_half=Lh0, Nz=0, etas=rows,
    )


def compute_exact_bounce_surface(p, eta_list, M=24, ds=0.18, max_steps=140, T_min_frac=0.22):
    """For a given zone, compute full bounce S_B(T) and Tc at each eta_f in eta_list."""
    entries = []
    s_ref = None
    fc_ref = None
    for eta in eta_list:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(p, eta, nzc_cap=12)
        s_ref = s
        fc = find_fc(z, dz, D2, pot)
        fc_ref = fc
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        xs, oks, _ = sys.solve_sphaleron(xm)
        if not (okm and oks):
            continue
        res = sys.continue_bounce(xm, xs, M=M, init_amp=0.05, ds=ds, max_steps=max_steps,
                                  T_min_frac=T_min_frac, max_H_spread_frac=0.10)
        summ = crossover_summary(res)
        br = res["branch"]
        Ts_K = [float(b["T_t"] * s["T_OmegaK"]) for b in br]
        SB_phys = [float(b["S_B"] * s["Lambda_Q"]) for b in br]
        Sth_phys = [float(b["S_th"] * s["Lambda_Q"]) for b in br]
        entries.append(dict(
            eta_f=float(eta), dE_MeV=float(res["dE_sp"] * s["E_star"]),
            T0_K=float(res["T0"] * s["T_OmegaK"]),
            Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
            Tmax_K=float(summ["T_max"] * s["T_OmegaK"]),
            Tc_over_T0=float(summ["Tc_over_T0"]),
            cross_type=summ["cross_type"],
            E_jump_frac=float(summ["E_jump_frac"]),
            max_Hs_frac=float(summ["max_Hs_frac"]),
            L_half=Lh, Nz=Nz, xsp_end_diff=float(abs(xs[-1] - xm[-1])),
            Ts_K=Ts_K, SB_phys=SB_phys, Sth_phys=Sth_phys,
        ))
    return dict(name=p["name"], gamma=s_ref["gamma"], Lambda_Q=s_ref["Lambda_Q"],
                wc_rad_s=float((fc_ref / s_ref["gamma"]) * s_ref["omega_0_rad_s"]),
                entries=entries)


def S_eff_from_surface(entry, T_K):
    """Return S_eff / hbar = min(S_th(T), S_B(T)) from a single eta_f bounce curve."""
    dE_MeV = entry["dE_MeV"]
    S_th = dE_MeV / (cp.K_B_MEV * T_K)
    Ts = np.array(entry["Ts_K"])
    SB = np.array(entry["SB_phys"])
    # Check all crossings with T_K
    best = S_th
    for i in range(len(Ts) - 1):
        if (Ts[i] - T_K) * (Ts[i + 1] - T_K) <= 0 and Ts[i] != Ts[i + 1]:
            a = (T_K - Ts[i]) / (Ts[i + 1] - Ts[i])
            val = SB[i] + a * (SB[i + 1] - SB[i])
            if val < best:
                best = float(val)
    # If T_K is below the lowest converged bounce temperature, clamp smoothly using monotonic extrapolation
    min_T = float(np.min(Ts))
    if T_K < min_T:
        # Take S_B at lowest converged T (nearly flat as T -> 0!)
        val_low = float(SB[int(np.argmin(Ts))])
        if val_low < best:
            best = val_low
    return best, S_th


def compute_relaxation_comparison(zone_static, bounce_surf, T_grid_K, C_ss=30.0, Omega_dot=1.58e-13):
    """Compare equilibrium lag eta_eq(T) and post-glitch relaxation time tau_relax(T) across:
      1. Exact finite-T bounce + Langer-Affleck (S_eff = min(S_th, S_B))
      2. Alpar et al. (1993) thermal-only (S_th = dE(eta) / (k_B T))
      3. Fujiwara et al. (2023) / Nam & Sekizawa (2025) quantum-only coth (T_q^F23)
      4. Larson & Link (1999) coth using exact pinned mode T_q0 = hbar*w0/(2*k_B)
      5. Fixed-eta_f relaxation ratio tau_th / tau_exact (shutoff time contrast!)
    """
    wc = bounce_surf["wc_rad_s"]
    entries = sorted(bounce_surf["entries"], key=lambda e: e["eta_f"])
    etas = np.array([e["eta_f"] for e in entries])
    dEs = np.array([e["dE_MeV"] for e in entries])
    T0s = np.array([e["T0_K"] for e in entries])
    Tcs = np.array([e["Tc_K"] for e in entries])
    T_q_F23 = zone_static["T_q_F23"]
    # Exact pinned mode T_q0 at eta=0.5 (or interpolate from static table)
    T_q0 = float(np.interp(0.5, [r["eta_f"] for r in zone_static["etas"]], [r["Tq0_K"] for r in zone_static["etas"]]))
    T_q_LL_w = zone_static["T_q_LL_weak"]
    T_q_LL_s = zone_static["T_q_LL_strong"]

    def solve_eta_and_tau(S_func_of_eta):
        Ss = np.array([S_func_of_eta(i) for i in range(len(entries))])
        # S decreases monotonically with eta; solve S(eta) = C_ss
        if Ss[-1] > C_ss:
            # Even at max eta, barrier > C_ss -> eta very close to 1; use power-law tail dE ~ A*(1-eta)^{3/2}!
            tail_A = Ss[-1] / (1.0 - etas[-1]) ** 1.5
            eta_eq = 1.0 - (C_ss / tail_A) ** (2.0 / 3.0)
            dS_deta = -1.5 * tail_A * (1.0 - eta_eq) ** 0.5
        elif Ss[0] < C_ss:
            # Low barrier -> linear creep regime! Extrapolate or cap at lowest eta
            eta_eq = float(etas[0])
            dS_deta = float((Ss[1] - Ss[0]) / (etas[1] - etas[0]))
        else:
            idx = int(np.searchsorted(-Ss, -C_ss))
            i0, i1 = max(0, idx - 1), min(len(etas) - 1, idx)
            if i0 == i1 or Ss[i0] == Ss[i1]:
                eta_eq = float(etas[i0])
                dS_deta = float((Ss[min(i0 + 1, len(etas) - 1)] - Ss[max(i0 - 1, 0)]) / max(etas[min(i0 + 1, len(etas) - 1)] - etas[max(i0 - 1, 0)], 1e-6))
            else:
                a = (C_ss - Ss[i0]) / (Ss[i1] - Ss[i0])
                eta_eq = float(etas[i0] + a * (etas[i1] - etas[i0]))
                dS_deta = float((Ss[i1] - Ss[i0]) / (etas[i1] - etas[i0]))
        tau_s = (wc / Omega_dot) / max(-dS_deta, 1e-12)
        return float(eta_eq), float(tau_s)

    rows = []
    for T in T_grid_K:
        # 1. Exact finite-T bounce
        eta_ex, tau_ex = solve_eta_and_tau(lambda i: S_eff_from_surface(entries[i], T)[0])
        # 2. Thermal-only (Alpar 1993)
        eta_th, tau_th = solve_eta_and_tau(lambda i: dEs[i] / (cp.K_B_MEV * T))
        # 3. Fujiwara 2023 / Nam 2025 coth
        Teff_F23 = T_q_F23 / np.tanh(T_q_F23 / T)
        eta_F23, tau_F23 = solve_eta_and_tau(lambda i: dEs[i] / (cp.K_B_MEV * Teff_F23))
        # 4. Larson-Link coth with exact pinned ground-state mode T_q0
        Teff_q0 = T_q0 / np.tanh(T_q0 / T)
        eta_q0, tau_q0 = solve_eta_and_tau(lambda i: dEs[i] / (cp.K_B_MEV * Teff_q0))
        # Exact T0 and Tc at equilibrium lag eta_ex!
        T0_eq = float(np.interp(eta_ex, etas, T0s))
        Tc_eq = float(np.interp(eta_ex, etas, Tcs))
        # Fixed-eta = 0.70 rate ratio (controls shutoff/recoupling time after large glitch!)
        i_fix = int(np.argmin(np.abs(etas - 0.70)))
        S_ex_fix, S_th_fix = S_eff_from_surface(entries[i_fix], T)
        regime = "quantum" if T < Tc_eq else "thermal"
        rows.append(dict(
            T_K=float(T), regime=regime, T0_eq_K=T0_eq, Tc_eq_K=Tc_eq,
            eta_ex=eta_ex, tau_ex_d=tau_ex / 86400.0,
            eta_th=eta_th, tau_th_d=tau_th / 86400.0,
            eta_F23=eta_F23, tau_F23_d=tau_F23 / 86400.0,
            eta_q0=eta_q0, tau_q0_d=tau_q0 / 86400.0,
            tau_F23_over_ex=tau_F23 / tau_ex,
            tau_th_over_ex=tau_th / tau_ex,
            tau_q0_over_ex=tau_q0 / tau_ex,
            dS_fix070=float(S_th_fix - S_ex_fix),
        ))
    return dict(name=zone_static["name"], C_ss=C_ss, Omega_dot=Omega_dot,
                T_q_F23=T_q_F23, T_q0=T_q0, T_q_LL_weak=T_q_LL_w, T_q_LL_strong=T_q_LL_s,
                wc_rad_s=wc, rows=rows)


def integrate_glitch_recovery(rel_dict, T_K, delta_eta_frac=1e-2, I_s_over_I=0.02):
    """Integrate exact two-component post-glitch recovery for Delta omega_0 = -delta_eta_frac * omega_inf
    comparing thermal-only, exact bounce, and Fujiwara-2023 quantum-only!
    Returns Delta dot{Omega}_c(t) / Delta dot{Omega}_c(0) at representative times (days).
    """
    row = min(rel_dict["rows"], key=lambda r: abs(r["T_K"] - T_K))
    wc = rel_dict["wc_rad_s"]
    Od = rel_dict["Omega_dot"]
    Ic_over_I = 1.0 - I_s_over_I
    out = dict(T_K=row["T_K"], name=rel_dict["name"], delta_eta_frac=delta_eta_frac)
    for key, tau_d, eta_eq in [("exact", row["tau_ex_d"], row["eta_ex"]),
                               ("thermal", row["tau_th_d"], row["eta_th"]),
                               ("F23", row["tau_F23_d"], row["eta_F23"])]:
        tau_s = tau_d * 86400.0
        # Standard Alpar et al. (1984a, 1993) nonlinear step response:
        #   d(w)/dt = Od - (1/Ic_over_I) * Od * exp((w - w_eq) / varpi),  where varpi = Od * tau_s!
        # Analytical closed-form solution for step dw(0) = -dw0 (with dw0 = delta_eta_frac * eta_eq * wc):
        #   dot{Omega}_s(t) / (-Od) = [1 + (exp(t_0/tau_eff) - 1) exp(-t/tau_eff)]^{-1}
        #   where tau_eff = Ic_over_I * tau_s,  t_0 = dw0 / Od (waiting/recoupling time!).
        dw0 = delta_eta_frac * eta_eq * wc
        tau_eff = Ic_over_I * tau_s
        t0_s = Ic_over_I * dw0 / Od  # exact waiting time with I_c/I recoupling factor!
        t0_d = t0_s / 86400.0
        # Fractional spin-down rate recovery f_rec(t) = 1 - dot{Omega}_s(t)/(-Od) = 1 - 1/(1 + (e^{t0/tau}-1)e^{-t/tau})
        # Check t=0: f_rec(0) = 1 - e^{-t0/tau} (~1 for nonlinear glitch!); t=t0: f_rec(t0) = 0.5!
        ts_d = np.array([0.0, 0.1 * t0_d, 0.5 * t0_d, 0.9 * t0_d, t0_d, t0_d + tau_eff / 86400.0, t0_d + 3.0 * tau_eff / 86400.0])
        # Compute stably
        x = (t0_s - ts_d * 86400.0) / tau_eff
        f_rec = np.where(x > 50, 1.0, np.where(x < -50, 0.0, 1.0 / (1.0 + np.exp(-x))))
        # Wait: exact response is 1/(1 + e^{t/tau - t0/tau}?) -> Check:
        # At t=0: exp(t0/tau) >> 1 => dot{Omega}_s ~ 0 => f_rec = 1!
        # At t >> t0: exp((t0-t)/tau) << 1 => dot{Omega}_s ~ -Od => f_rec = 0!
        # Specifically dot{Omega}_s(t)/(-Od) = 1 / (1 + (exp(t0/tau) - 1)*exp(-t/tau))
        # Let u(t) = exp(-x) = exp((t-t0)/tau); ignoring -1 when t0 >> tau, exact:
        exact_dot = []
        for t_s in ts_d * 86400.0:
            # Stable evaluation of 1 - 1 / (1 + exp((t0-t)/tau) - exp(-t/tau))
            if (t0_s - t_s) / tau_eff > 40:
                exact_dot.append(1.0)
            else:
                denom = 1.0 + np.exp((t0_s - t_s) / tau_eff) - np.exp(-t_s / tau_eff)
                exact_dot.append(float(1.0 - 1.0 / denom))
        out[key] = dict(tau_eff_d=float(tau_eff / 86400.0), t0_d=float(t0_d),
                        times_d=ts_d.tolist(), f_rec=exact_dot)
    return out


if __name__ == "__main__":
    print("=== 1. Static Table: All Negele-Vautherin Zones (beta=1,3) + Wlazlowski 2016 DFT ===")
    all_zones = []
    for p in cp.negele_zones() + cp.wlazlowski_benchmarks():
        if p["zone"] == 5 and p["beta"] == 3:
            # xi = 116.5 fm >> R_ws = 13.8 fm; note explicitly as out of pinning regime
            s = cp.derived_scales(p)
            print(f"  [{p['name']:10s}] SKIPPED (xi={p['xi']} fm >> b_z={p['b_z']} fm, gamma={s['gamma']:.1e})")
            all_zones.append(dict(name=p["name"], zone=5, beta=3, rho=p["rho"], kind_phys="NP",
                                  gamma=s["gamma"], Lambda_Q=s["Lambda_Q"], T_K=s["T_K"],
                                  status="overlapping-core (no isolated pinning)"))
            continue
        r = eval_zone_static_table(p)
        all_zones.append(r)
        r05 = min(r["etas"], key=lambda e: abs(e["eta_f"] - 0.5))
        r95 = min(r["etas"], key=lambda e: abs(e["eta_f"] - 0.95))
        print(f"  [{r['name']:10s}] {r['kind_model']:7s} g={r['gamma']:7.3g} LQ={r['Lambda_Q']:6.1f} "
              f"T0(0.5)={r05['T0_K']:.2e} T0(0.95)={r95['T0_K']:.2e} Tq0={r05['Tq0_K']:.2e} "
              f"T_F23={r['T_q_F23']:.2e} mu_m={r['mu_m_core']:.3f} (mT0/T0={r['mass_T0_ratio_05']})")

    print("\n=== 2. Lambda & Entrainment Sensitivity (NV-Z3-b3 and NV-Z3-b1) ===")
    sens = []
    z3b3 = [p for p in cp.negele_zones() if p["name"] == "NV-Z3-b3"][0]
    z3b1 = [p for p in cp.negele_zones() if p["name"] == "NV-Z3-b1"][0]
    for p in (z3b3, z3b1):
        for Lam in [2.0, 3.0, 6.0, 10.0]:
            r = eval_zone_static_table(p, etas=(0.5, 0.9), Lambda_override=Lam)
            r05 = r["etas"][0]
            sens.append(dict(name=p["name"], var=f"Lambda={Lam}", gamma=r["gamma"], Lambda_Q=r["Lambda_Q"],
                             T0_05=r05["T0_K"], T0_09=r["etas"][1]["T0_K"], T_F23=r["T_q_F23"]))
            print(f"  [{p['name']}] Lam={Lam:4.1f}: g={r['gamma']:.3f} T0(0.5)={r05['T0_K']:.2e} T0(0.9)={r['etas'][1]['T0_K']:.2e} T_F23={r['T_q_F23']:.2e}")
        for ent in [0.25, 0.5, 1.0]:
            r = eval_zone_static_table(p, etas=(0.5, 0.9), f_free_override=p["f_free"] * ent)
            r05 = r["etas"][0]
            sens.append(dict(name=p["name"], var=f"ns/nfree={ent}", gamma=r["gamma"], Lambda_Q=r["Lambda_Q"],
                             T0_05=r05["T0_K"], T0_09=r["etas"][1]["T0_K"], T_F23=r["T_q_F23"]))
            print(f"  [{p['name']}] ent={ent:4.2f}: g={r['gamma']:.3f} LQ={r['Lambda_Q']:.1f} T0(0.5)={r05['T0_K']:.2e} T0(0.9)={r['etas'][1]['T0_K']:.2e}")

    print("\n=== 3. Exact Bounce Surfaces & Post-Glitch Relaxation Comparison (5 Flagship Zones) ===")
    flagship_names = ["NV-Z2-b3", "NV-Z3-b3", "NV-Z3-b1", "DFT-0.04", "DFT-0.02"]
    all_p = {p["name"]: p for p in cp.negele_zones() + cp.wlazlowski_benchmarks()}
    zone_map = {z["name"]: z for z in all_zones}
    eta_grid = [0.30, 0.50, 0.70, 0.85, 0.93, 0.97]
    T_grid_K = [5e5, 1e6, 2e6, 5e6, 1e7, 2e7, 5e7, 1e8, 2e8, 5e8]
    surfaces = {}
    relax_old = {}
    recoveries = {}
    for nm in flagship_names:
        print(f"\n  Computing bounce surface for {nm}...")
        p = all_p[nm]
        M_use = 20 if nm in ("NV-Z2-b3", "NV-Z3-b3") else 24
        surf = compute_exact_bounce_surface(p, eta_grid, M=M_use, ds=0.20, max_steps=130, T_min_frac=0.20)
        surfaces[nm] = surf
        for e in surf["entries"]:
            print(f"    eta={e['eta_f']:.2f}: dE={e['dE_MeV']:.3f} MeV  T0={e['T0_K']:.2e} K  Tc={e['Tc_K']:.2e} K ({e['cross_type'][:5]}, Tc/T0={e['Tc_over_T0']:.3f})  Hs={e['max_Hs_frac']:.1e}")
        # Old warm NS (t_age ~ 1e6 yr, Omega_dot = 1.58e-13 rad/s^2, C_ss = 30)
        rel = compute_relaxation_comparison(zone_map[nm], surf, T_grid_K, C_ss=30.0, Omega_dot=1.58e-13)
        relax_old[nm] = rel
        print(f"    Relaxation (old NS, t_age=1e6 yr, C_ss=30, |Odot|=1.58e-13):")
        for r in rel["rows"]:
            if r["T_K"] in (1e6, 5e6, 1e7, 5e7, 1e8, 5e8):
                print(f"      T={r['T_K']:.0e} ({r['regime']:7s}): T0eq={r['T0_eq_K']:.1e} Tceq={r['Tc_eq_K']:.1e} "
                      f"eta_ex={r['eta_ex']:.3f} tau_ex={r['tau_ex_d']:8.2f}d  tau_th={r['tau_th_d']:8.2f}d  "
                      f"tau_F23={r['tau_F23_d']:8.2f}d  tau_q0={r['tau_q0_d']:8.2f}d  F23/ex={r['tau_F23_over_ex']:6.2f}  th/ex={r['tau_th_over_ex']:5.2f}")
        recoveries[nm] = integrate_glitch_recovery(rel, T_K=1e7, delta_eta_frac=1e-2)

    # Also evaluate Vela-like younger pulsar (t_age ~ 1e4 yr, |Odot| = 1e-10 rad/s^2, C_ss = 25) for NV-Z3-b1 and NV-Z3-b3
    relax_vela = {}
    for nm in ("NV-Z3-b3", "NV-Z3-b1", "DFT-0.02"):
        relax_vela[nm] = compute_relaxation_comparison(zone_map[nm], surfaces[nm], [1e7, 3e7, 1e8, 2e8, 5e8], C_ss=25.0, Omega_dot=1e-10)

    out = dict(
        zones=all_zones,
        sensitivity=sens,
        bounce_surfaces={k: {kk: (vv if kk != "entries" else [{ek: ev for ek, ev in e.items() if ek not in ("Ts_K", "SB_phys", "Sth_phys")} for e in vv]) for kk, vv in v.items()} for k, v in surfaces.items()},
        relaxation_old_1e6yr=relax_old,
        relaxation_vela_1e4yr=relax_vela,
        glitch_recoveries_1e7K=recoveries,
    )
    with open(str(Path(__file__).resolve().parent / "data" / "inner_crust_relaxation.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print("\nSaved .tmp/PC-007188/data/inner_crust_relaxation.json")
