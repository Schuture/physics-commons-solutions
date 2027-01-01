from pathlib import Path
"""Production script 3: Realistic inner-crust zones (Negele-Vautherin Z1-Z5 beta=1,3 from
arXiv:1408.4298 + Wlazlowski 2016 TDDFT benchmarks from arXiv:2208.11494), self-consistent
steady-state equilibrium lag omega_inf(T) solved directly at every equilibrium lag (no
(1-eta)^{3/2} extrapolation above eta=0.97), high-eta flexible-string scaling verification,
sensitivity to Lambda & entrainment, post-glitch spin-relaxation time tau_relax(T), and
nonlinear two-component glitch recovery curves.

Saves compact JSON to data/inner_crust_relaxation.json.
"""
import concurrent.futures
import json
import time
import numpy as np
from scipy.optimize import brentq
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, crossover_summary
import crust_params as cp

DATA_DIR = Path(__file__).resolve().parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def zone_potential_spec(p, use_bare_xi=False, Lambda_override=None, f_free_override=None, c_gap=1.5):
    s = cp.derived_scales(p, use_bare_xi=use_bare_xi, Lambda_override=Lambda_override, f_free_override=f_free_override)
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
    g = s["gamma"]
    if g >= 10.0:
        Lh, nzc = 4.0, 20
    elif g >= 1.0:
        Lh, nzc = 5.0, 14
    elif g >= 0.15:
        Lh, nzc = 8.0, 10
    else:
        Lh, nzc = min(40.0, 5.0 / np.sqrt(max(g, 1e-6))), 6
        sig = None
    if kind == "cos_sep":
        Lh = min(30.0, max(5.0, 3.0 / np.sqrt(max(g, 1e-5))))
        nzc = max(6, int(round(120 / Lh)))
        sig = None
    return s, kind, sig, bp, c_gap, Lh, nzc


def make_eta_grid_system(p, eta, use_bare_xi=False, Lambda_override=None, f_free_override=None, c_gap=1.5, nzc_cap=16):
    s, kind, sig, bp, cg, _, _ = zone_potential_spec(p, use_bare_xi=use_bare_xi, Lambda_override=Lambda_override,
                                                     f_free_override=f_free_override, c_gap=c_gap)
    g = s["gamma"]
    w_b = 1.0 / (np.sqrt(max(g, 1e-5)) * max(1.0 - eta, 0.02) ** 0.25)
    Lh = float(int(np.ceil(min(40.0, max(4.0, 6.0 * w_b)))))
    if g >= 10.0 and kind != "cos_sep":
        Lh = 4.0
    if kind == "cos_sep":
        sig = None
        nzc = max(3, int(round(90.0 / Lh)))
    elif g < 0.15 or Lh >= 16.0:
        sig = None
        nzc = max(3, int(round(80.0 / Lh)))
    else:
        nzc = min(nzc_cap, 20 if g >= 10.0 else (12 if Lh <= 8.0 else 8))
    Nz = max(40, int(round(Lh * nzc)))
    z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
    pot = Potential(kind, g, z, sigma_z=sig, b_perp=bp, c_gap=cg)
    return s, kind, sig, bp, Lh, Nz, z, dz, D2, pot


def build_direct_zone_system(p, eta, Lh_override=None, force_sig=None, c_gap=1.5):
    """Unclamped bulge-aware spatial grid for direct solutions up to arbitrary eta -> 1."""
    s, kind, sig0, bp, cg, _, _ = zone_potential_spec(p, c_gap=c_gap)
    g = s["gamma"]
    eps = max(1.0 - eta, 1e-6)
    w_b = 1.0 / (np.sqrt(max(g, 1e-5)) * eps ** 0.25)
    mult = 7.5 if kind == "IP" else 6.5
    Lh = float(Lh_override) if Lh_override is not None else float(int(np.ceil(max(4.0, mult * w_b))))
    if force_sig is not None:
        sig = sig0 if force_sig else None
    else:
        if kind == "cos_sep" or g < 0.5 or Lh > 20.0:
            sig = None
        else:
            sig = sig0
    if sig is None:
        Nz = 72
    else:
        nzc = 14 if g >= 10.0 else (10 if Lh <= 10.0 else 8)
        Nz = max(48, int(round(Lh * nzc)))
    z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
    pot = Potential(kind, g, z, sigma_z=sig, b_perp=bp, c_gap=cg)
    return s, kind, sig, bp, Lh, Nz, z, dz, D2, pot


_FC_DIRECT_CACHE = {}


def _get_fc_direct(p, s, kind, sig, bp, cg, dz):
    key = (p["name"], sig is not None, round(dz, 8) if sig is not None else 0.0)
    if key in _FC_DIRECT_CACHE:
        return _FC_DIRECT_CACHE[key]
    if sig is None:
        z0 = np.array([0.0]); dz0 = 0.5; D20 = np.array([[0.0]])
        p0 = Potential(kind, s["gamma"], z0, sigma_z=None, b_perp=bp, c_gap=cg)
        fc = find_fc(z0, dz0, D20, p0)
    else:
        nzc = int(round(1.0 / dz))
        z1, dz1, D21 = make_z_grid(1.0, nzc, bc="neumann")
        p1 = Potential(kind, s["gamma"], z1, sigma_z=sig, b_perp=bp, c_gap=cg)
        fc = find_fc(z1, dz1, D21, p1)
    _FC_DIRECT_CACHE[key] = fc
    return fc


def solve_static_direct(p, eta, Lh_override=None, force_sig=None):
    """Fast, accurate static minimum + bulge sphaleron + exact bifurcation T0 at lag eta."""
    s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = build_direct_zone_system(
        p, eta, Lh_override=Lh_override, force_sig=force_sig
    )
    fc = _get_fc_direct(p, s, kind, sig, bp, pot.c_gap, dz)
    sys_v = VortexSystem(z, dz, D2, pot, eta * fc)
    xm, okm, _ = sys_v.solve_min()
    g = s["gamma"]
    eps = max(1.0 - eta, 1e-6)
    w_est = 1.0 / (np.sqrt(max(g, 1e-4)) * eps ** 0.25)
    bh = pot.hop_dist
    amp_est = np.sqrt(eps) * bh

    xs, oks = None, False
    if eta >= 0.80:
        fast_w = [w_est, 0.7 * w_est]
        fast_a = [amp_est, 1.4 * amp_est] if p["name"] != "DFT-0.02" else [amp_est, 0.6 * amp_est, 1.5 * amp_est]
        xs, oks, _ = sys_v.solve_sphaleron(xm, widths=fast_w, amps=fast_a)
    if not oks:
        if p["name"] == "DFT-0.02":
            widths = [w_est, 0.5 * w_est, 0.4, 0.8, 1.5, 2.5]
            amps = [amp_est, 0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7]
        else:
            widths = [w_est, 0.5 * w_est, 1.8 * w_est, 0.7, 2.5, 8.0]
            amps = [amp_est, 0.5 * bh, 0.35 * bh, 0.7 * bh, 0.15 * bh]
        xs, oks, _ = sys_v.solve_sphaleron(xm, widths=widths, amps=amps)
    assert okm and oks, f"Static direct solve failed for {p['name']} at eta={eta}"
    dE_sp = float(sys_v.energy_static(xs) - sys_v.energy_static(xm))
    dE_MeV = dE_sp * s["E_star"]
    mu_s, _, _, _, _ = sys_v.static_spectrum(xs)
    wb = float(np.sqrt(-mu_s[0]))
    T0_K = (wb / (2.0 * np.pi)) * s["T_OmegaK"]
    bulge_amp = float(np.max(xs - xm))
    end_rel = float(abs(xs[-1] - xm[-1])) / max(bulge_amp, 1e-12)
    return dict(s=s, sys=sys_v, xm=xm, xs=xs, fc=fc, Lh=Lh, Nz=Nz, sig=sig,
                dE_sp=dE_sp, dE_MeV=dE_MeV, wb=wb, T0_K=T0_K, bulge_amp=bulge_amp,
                end_diff=float(abs(xs[-1] - xm[-1])), end_rel=end_rel)


def hermite_Seff_at_T(clean_branch, s, T_K, dE_MeV):
    """Evaluate S_eff(T_K)/hbar via cubic Hermite interpolation in beta_t using exact dS_B/dbeta_t = dE_H."""
    S_th = float(dE_MeV / (cp.K_B_MEV * T_K))
    if not clean_branch:
        return S_th, S_th
    LamQ = s["Lambda_Q"]
    beta_target = s["T_OmegaK"] / T_K
    betas = np.array([float(b["beta_t"]) for b in clean_branch])
    SBs = np.array([float(b["S_B"] * LamQ) for b in clean_branch])
    dSBs = np.array([float(b["dE_H"] * LamQ) for b in clean_branch])
    best = S_th
    for i in range(len(betas) - 1):
        b0, b1 = betas[i], betas[i + 1]
        if (b0 - beta_target) * (b1 - beta_target) <= 0 and b0 != b1:
            h = b1 - b0
            t = (beta_target - b0) / h
            h00 = (1.0 + 2.0 * t) * (1.0 - t) ** 2
            h10 = t * (1.0 - t) ** 2
            h01 = t ** 2 * (3.0 - 2.0 * t)
            h11 = t ** 2 * (t - 1.0)
            val = float(h00 * SBs[i] + h10 * h * dSBs[i] + h01 * SBs[i + 1] + h11 * h * dSBs[i + 1])
            if val < best:
                best = val
    max_b_idx = int(np.argmax(betas))
    if beta_target > betas[max_b_idx]:
        if SBs[max_b_idx] < best:
            best = float(SBs[max_b_idx])
    return best, S_th


def eval_bounce_direct(st, T_K=None, M=18, T_min_frac=0.24):
    """Amplitude-scaled clean bounce continuation at static state st."""
    s = st["s"]
    T0_K = st["T0_K"]
    dE_MeV = st["dE_MeV"]
    if T_K is not None:
        S_th = float(dE_MeV / (cp.K_B_MEV * T_K))
        if T_K >= 1.02 * T0_K and st["bulge_amp"] < 1.2:
            return dict(S_eff=S_th, S_th=S_th, SB_low=float("nan"), Tc_K=T0_K, T0_K=T0_K,
                        Tmax_K=T0_K, Tc_over_T0=1.0, cross="second-order", E_jump_frac=0.0,
                        max_Hs=0.0, T_min_K=T0_K, clean_branch=[])
    amp_scale = min(1.0, st["bulge_amp"])
    init_amp = 0.05 * amp_scale
    ds = 0.22 * amp_scale
    if T_K is not None and T_K > 0.30 * T0_K:
        target_frac = max(T_min_frac, min(0.88, 0.85 * T_K / T0_K))
    else:
        target_frac = T_min_frac
    res = st["sys"].continue_bounce(
        st["xm"], st["xs"], M=M, init_amp=init_amp, ds=ds, max_steps=140,
        T_min_frac=target_frac, max_amp=3.5 * max(st["bulge_amp"], 0.5), max_H_spread_frac=0.025
    )
    dE_sp = res["dE_sp"]
    clean = [b for b in res["branch"]
             if b["H_spread"] <= 0.025 * dE_sp and b["S_B"] > 0 and b["E"] >= res["E_min"] - 5e-3 * dE_sp]
    if not clean:
        clean = res["branch"][:1]
    res_c = dict(res)
    res_c["branch"] = clean
    summ = crossover_summary(res_c)
    Tc_K = float(summ["Tc"] * s["T_OmegaK"])
    Tmax_K = float(summ["T_max"] * s["T_OmegaK"])
    min_T_idx = int(np.argmin([b["T_t"] for b in clean]))
    SB_low = float(clean[min_T_idx]["S_B"] * s["Lambda_Q"])
    T_min_K = float(clean[min_T_idx]["T_t"] * s["T_OmegaK"])
    max_Hs = float(max(b["H_spread"] for b in clean) / dE_sp)
    out = dict(SB_low=SB_low, Tc_K=Tc_K, T0_K=T0_K, Tmax_K=Tmax_K,
               Tc_over_T0=float(summ["Tc_over_T0"]), cross=summ["cross_type"],
               E_jump_frac=float(summ["E_jump_frac"]), max_Hs=max_Hs,
               T_min_K=T_min_K, clean_branch=clean)
    if T_K is not None:
        S_eff, S_th = hermite_Seff_at_T(clean, s, T_K, dE_MeV)
        out["S_eff"] = S_eff
        out["S_th"] = S_th
    return out


def _secant_log_root(f_log_S, target_log_S, u0, slope_init, u_min=np.log(1e-5), u_max=np.log(0.70), tol=3e-5):
    """Fast damped secant root-finder in u = ln(1 - eta) for ln S(u) = ln C_ss (3-5 evals!)."""
    y0 = f_log_S(u0) - target_log_S
    if abs(y0) < tol:
        return u0
    u1 = float(np.clip(u0 - y0 / slope_init, u_min, u_max))
    if abs(u1 - u0) < 1e-7:
        u1 = float(np.clip(u0 + 0.05, u_min, u_max))
    y1 = f_log_S(u1) - target_log_S
    for _ in range(10):
        if abs(y1) < tol:
            return u1
        if abs(y1 - y0) < 1e-12:
            break
        step = y1 * (u1 - u0) / (y1 - y0)
        step = float(np.clip(step, -1.0, 1.0))
        u2 = float(np.clip(u1 - step, u_min, u_max))
        y2 = f_log_S(u2) - target_log_S
        u0, y0 = u1, y1
        u1, y1 = u2, y2
    # Fallback to brentq if secant didn't hit tolerance
    lo, hi = min(u0, u1) - 0.15, min(u_max, max(u0, u1) + 0.15)
    while f_log_S(lo) - target_log_S > 0:
        lo -= 0.4
    while f_log_S(hi) - target_log_S < 0:
        hi = min(u_max, hi + 0.4)
    return float(brentq(lambda u: f_log_S(u) - target_log_S, lo, hi, xtol=1e-5))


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


def compute_high_eta_scaling(p, etas=(0.97, 0.985, 0.993, 0.997, 0.999), M=18):
    """Direct high-eta flexible-string scaling check: dE ~ (1-eta)^{5/4}, T0 ~ (1-eta)^{1/4}, SB0 ~ (1-eta)^1."""
    rows = []
    prev = None
    for eta in etas:
        st = solve_static_direct(p, eta)
        rb0 = eval_bounce_direct(st, T_K=None, M=M, T_min_frac=0.24)
        S_eff_1e6, S_th_1e6 = hermite_Seff_at_T(rb0["clean_branch"], st["s"], 1e6, st["dE_MeV"])
        eps = 1.0 - eta
        p_dE = p_T0 = p_SB = None
        if prev is not None:
            deps = np.log(eps / prev["eps"])
            p_dE = float(np.log(st["dE_MeV"] / prev["dE_MeV"]) / deps)
            p_T0 = float(np.log(st["T0_K"] / prev["T0_K"]) / deps)
            p_SB = float(np.log(rb0["SB_low"] / prev["SB_low"]) / deps)
        row = dict(
            eta_f=float(eta), eps=float(eps), L_half=float(st["Lh"]), Nz=int(st["Nz"]),
            sig_discrete=bool(st["sig"] is not None), end_rel=float(st["end_rel"]),
            dE_MeV=float(st["dE_MeV"]), T0_K=float(st["T0_K"]), SB0_phys=float(rb0["SB_low"]),
            S_eff_1e6K=float(S_eff_1e6), S_th_1e6K=float(S_th_1e6), max_Hs=float(rb0["max_Hs"]),
            exp_dE=p_dE, exp_T0=p_T0, exp_SB0=p_SB,
        )
        rows.append(row)
        prev = dict(eps=eps, dE_MeV=st["dE_MeV"], T0_K=st["T0_K"], SB_low=rb0["SB_low"])
    return rows


def compute_relaxation_direct(p, zone_static, high_eta_rows, T_grid_K, C_ss=30.0, Omega_dot=1.58e-13, M=18):
    """Solve equilibrium lag eta_eq(T) and local derivative -d(S/hbar)/d(eta) DIRECTLY with the
    (1+1)D solver at every temperature T (no (1-eta)^{3/2} extrapolation above 0.97).
    Verifies S_eff(eta_eq, T)/hbar == C_ss on every reported row.
    """
    s0 = cp.derived_scales(p)
    st05 = solve_static_direct(p, 0.50)
    wc = float((st05["fc"] / s0["gamma"]) * s0["omega_0_rad_s"])
    T_q_F23 = float(zone_static["T_q_F23"])
    T_q0 = float(np.interp(0.5, [r["eta_f"] for r in zone_static["etas"]], [r["Tq0_K"] for r in zone_static["etas"]]))
    T_q_LL_w = float(zone_static["T_q_LL_weak"])
    T_q_LL_s = float(zone_static["T_q_LL_strong"])

    # Fast 10-point static guide table for instant 3-step secant convergence
    guide_etas = [0.30, 0.50, 0.70, 0.85, 0.93, 0.97, 0.985, 0.993, 0.997, 0.999, 0.9996]
    guide = []
    for ge in guide_etas:
        try:
            st = solve_static_direct(p, ge)
            guide.append((np.log(1.0 - ge), np.log(st["dE_MeV"]), st["dE_MeV"], st["T0_K"]))
        except AssertionError:
            break
    guide.sort(key=lambda x: x[0])
    g_u = np.array([x[0] for x in guide])
    g_ldE = np.array([x[1] for x in guide])
    g_dE = np.array([x[2] for x in guide])
    g_lSth_T0 = np.array([np.log(x[2] / (cp.K_B_MEV * x[3])) for x in guide])

    # High-eta bounce guide for instant 3-step secant convergence of plateau root
    h_u = np.array([np.log(1.0 - r["eta_f"]) for r in high_eta_rows][::-1])
    h_lSB = np.array([np.log(r["SB0_phys"]) for r in high_eta_rows][::-1])

    static_root_cache = {}
    ln_Css = float(np.log(C_ss))

    def solve_static_root_and_tau(T_eff_K, allow_floor=False):
        cache_key = (round(float(T_eff_K), 3), bool(allow_floor))
        if cache_key in static_root_cache:
            return static_root_cache[cache_key]
        S_at_030 = float(g_dE[-1] / (cp.K_B_MEV * T_eff_K))
        if allow_floor and S_at_030 < C_ss:
            eta_eq = 0.30
            st0 = solve_static_direct(p, eta_eq)
            de = 1e-3
            stp = solve_static_direct(p, eta_eq + de, Lh_override=st0["Lh"], force_sig=(st0["sig"] is not None))
            stm = solve_static_direct(p, eta_eq - de, Lh_override=st0["Lh"], force_sig=(st0["sig"] is not None))
            dS = (stp["dE_MeV"] - stm["dE_MeV"]) / (2.0 * de * cp.K_B_MEV * T_eff_K)
            tau_d = float((wc / Omega_dot) / (-dS) / 86400.0)
            out = dict(eta=eta_eq, tau_d=tau_d, S_check=S_at_030, st=st0, clamped=True)
            static_root_cache[cache_key] = out
            return out

        u_est = float(np.interp(np.log(C_ss * cp.K_B_MEV * T_eff_K), g_ldE, g_u))

        def f_log(u):
            st = solve_static_direct(p, 1.0 - np.exp(u))
            return float(np.log(st["dE_MeV"] / (cp.K_B_MEV * T_eff_K)))

        u_root = _secant_log_root(f_log, ln_Css, u_est, slope_init=1.25, tol=2e-5)
        eta_eq = float(1.0 - np.exp(u_root))
        st0 = solve_static_direct(p, eta_eq)
        S_check = float(st0["dE_MeV"] / (cp.K_B_MEV * T_eff_K))
        de = min(1e-3, 0.02 * (1.0 - eta_eq))
        stp = solve_static_direct(p, eta_eq + de, Lh_override=st0["Lh"], force_sig=(st0["sig"] is not None))
        stm = solve_static_direct(p, eta_eq - de, Lh_override=st0["Lh"], force_sig=(st0["sig"] is not None))
        dS = (stp["dE_MeV"] - stm["dE_MeV"]) / (2.0 * de * cp.K_B_MEV * T_eff_K)
        tau_d = float((wc / Omega_dot) / (-dS) / 86400.0)
        out = dict(eta=eta_eq, tau_d=tau_d, S_check=S_check, st=st0, clamped=False)
        static_root_cache[cache_key] = out
        return out

    # Exact self-consistent crossover temperature Tc_eq* where S_th(eta*, T0(eta*)) = C_ss
    u_tc_est = float(np.interp(ln_Css, g_lSth_T0, g_u))

    def f_tc_log(u):
        st = solve_static_direct(p, 1.0 - np.exp(u))
        return float(np.log(st["dE_MeV"] / (cp.K_B_MEV * st["T0_K"])))

    u_tc = _secant_log_root(f_tc_log, ln_Css, u_tc_est, slope_init=1.0, tol=2e-5)
    eta_tc_star = float(1.0 - np.exp(u_tc))
    st_tc_star = solve_static_direct(p, eta_tc_star)
    Tc_eq_star = float(st_tc_star["T0_K"])

    # Exact T -> 0 quantum plateau root: S_B(eta_plat, T_min) = C_ss
    if ln_Css >= h_lSB[0] and ln_Css <= h_lSB[-1]:
        u_q_est = float(np.interp(ln_Css, h_lSB, h_u))
    else:
        # Extrapolate initial guess linearly with slope 1.0 from nearest high-eta point
        u_q_est = float(h_u[-1] + (ln_Css - h_lSB[-1]) / 1.0) if ln_Css > h_lSB[-1] else float(h_u[0] + (ln_Css - h_lSB[0]) / 1.0)

    def f_q0_log(u):
        st = solve_static_direct(p, 1.0 - np.exp(u))
        rb = eval_bounce_direct(st, T_K=None, M=M, T_min_frac=0.24)
        return float(np.log(rb["SB_low"]))

    u_q_plat = _secant_log_root(f_q0_log, ln_Css, u_q_est, slope_init=1.0, tol=5e-5)
    eta_plat = float(1.0 - np.exp(u_q_plat))
    st_plat = solve_static_direct(p, eta_plat)
    rb_plat = eval_bounce_direct(st_plat, T_K=None, M=M, T_min_frac=0.24)
    de_p = min(1e-3, 0.02 * (1.0 - eta_plat))
    stp_p = solve_static_direct(p, eta_plat + de_p, Lh_override=st_plat["Lh"], force_sig=(st_plat["sig"] is not None))
    stm_p = solve_static_direct(p, eta_plat - de_p, Lh_override=st_plat["Lh"], force_sig=(st_plat["sig"] is not None))
    rbp_p = eval_bounce_direct(stp_p, T_K=None, M=M, T_min_frac=0.24)
    rbm_p = eval_bounce_direct(stm_p, T_K=None, M=M, T_min_frac=0.24)
    dS_plat = (rbp_p["SB_low"] - rbm_p["SB_low"]) / (2.0 * de_p)
    tau_plat_d = float((wc / Omega_dot) / (-dS_plat) / 86400.0)

    rows = []
    for T_K in T_grid_K:
        r_th = solve_static_root_and_tau(T_K, allow_floor=False)
        Teff_F23 = T_q_F23 / np.tanh(T_q_F23 / T_K)
        r_F23 = solve_static_root_and_tau(Teff_F23, allow_floor=True)
        Teff_q0 = T_q0 / np.tanh(T_q0 / T_K)
        r_q0 = solve_static_root_and_tau(Teff_q0, allow_floor=False)

        if T_K >= r_th["st"]["T0_K"]:
            eta_ex = r_th["eta"]
            tau_ex_d = r_th["tau_d"]
            S_ex_check = r_th["S_check"]
            T0_eq = float(r_th["st"]["T0_K"])
            Tc_eq = T0_eq
            regime = "thermal"
            Hs_ex = 0.0
            end_rel_ex = float(r_th["st"]["end_rel"])
        elif T_K <= rb_plat["T_min_K"]:
            eta_ex = eta_plat
            tau_ex_d = tau_plat_d
            S_ex_check, _ = hermite_Seff_at_T(rb_plat["clean_branch"], st_plat["s"], T_K, st_plat["dE_MeV"])
            T0_eq = float(st_plat["T0_K"])
            Tc_eq = float(rb_plat["Tc_K"])
            regime = "quantum"
            Hs_ex = float(rb_plat["max_Hs"])
            end_rel_ex = float(st_plat["end_rel"])
        else:
            def f_ex_log(u):
                st = solve_static_direct(p, 1.0 - np.exp(u))
                rb = eval_bounce_direct(st, T_K=T_K, M=M, T_min_frac=0.24)
                return float(np.log(rb["S_eff"]))

            u_ex_est = float(0.5 * (np.log(1.0 - r_th["eta"]) + np.log(1.0 - eta_plat)))
            u_ex = _secant_log_root(f_ex_log, ln_Css, u_ex_est, slope_init=1.1, tol=5e-5)
            eta_ex = float(1.0 - np.exp(u_ex))
            st_ex = solve_static_direct(p, eta_ex)
            rb_ex = eval_bounce_direct(st_ex, T_K=T_K, M=M, T_min_frac=0.24)
            S_ex_check = float(rb_ex["S_eff"])
            T0_eq = float(st_ex["T0_K"])
            Tc_eq = float(rb_ex["Tc_K"])
            de_x = min(1e-3, 0.02 * (1.0 - eta_ex))
            stp = solve_static_direct(p, eta_ex + de_x, Lh_override=st_ex["Lh"], force_sig=(st_ex["sig"] is not None))
            stm = solve_static_direct(p, eta_ex - de_x, Lh_override=st_ex["Lh"], force_sig=(st_ex["sig"] is not None))
            rbp = eval_bounce_direct(stp, T_K=T_K, M=M, T_min_frac=0.24)
            rbm = eval_bounce_direct(stm, T_K=T_K, M=M, T_min_frac=0.24)
            dS_ex = (rbp["S_eff"] - rbm["S_eff"]) / (2.0 * de_x)
            tau_ex_d = float((wc / Omega_dot) / (-dS_ex) / 86400.0)
            regime = "quantum" if T_K < Tc_eq else "thermal"
            Hs_ex = float(rb_ex["max_Hs"])
            end_rel_ex = float(st_ex["end_rel"])

        assert abs(S_ex_check - C_ss) < 1e-2, f"S_ex check failed for {p['name']} T={T_K}: {S_ex_check} vs {C_ss}"
        assert abs(r_th["S_check"] - C_ss) < 1e-2, f"S_th check failed for {p['name']} T={T_K}: {r_th['S_check']} vs {C_ss}"
        assert abs(r_q0["S_check"] - C_ss) < 1e-2, f"S_q0 check failed for {p['name']} T={T_K}: {r_q0['S_check']} vs {C_ss}"
        if not r_F23["clamped"]:
            assert abs(r_F23["S_check"] - C_ss) < 1e-2, f"S_F23 check failed for {p['name']} T={T_K}: {r_F23['S_check']} vs {C_ss}"

        rows.append(dict(
            T_K=float(T_K), regime=regime, T0_eq_K=T0_eq, Tc_eq_K=Tc_eq,
            eta_ex=eta_ex, tau_ex_d=tau_ex_d, S_ex_check=float(S_ex_check),
            eta_th=float(r_th["eta"]), tau_th_d=float(r_th["tau_d"]), S_th_check=float(r_th["S_check"]),
            eta_F23=float(r_F23["eta"]), tau_F23_d=float(r_F23["tau_d"]), S_F23_check=float(r_F23["S_check"]),
            F23_clamped=bool(r_F23["clamped"]),
            eta_q0=float(r_q0["eta"]), tau_q0_d=float(r_q0["tau_d"]), S_q0_check=float(r_q0["S_check"]),
            tau_F23_over_ex=float(r_F23["tau_d"] / tau_ex_d),
            tau_th_over_ex=float(r_th["tau_d"] / tau_ex_d),
            tau_q0_over_ex=float(r_q0["tau_d"] / tau_ex_d),
            Hs_ex=Hs_ex, end_rel_ex=end_rel_ex,
        ))
    return dict(name=zone_static["name"], C_ss=C_ss, Omega_dot=Omega_dot,
                T_q_F23=T_q_F23, T_q0=T_q0, T_q_LL_weak=T_q_LL_w, T_q_LL_strong=T_q_LL_s,
                wc_rad_s=wc, Tc_eq_star_K=Tc_eq_star, eta_tc_star=eta_tc_star,
                eta_plateau=eta_plat, T0_plateau_K=float(st_plat["T0_K"]),
                tau_plateau_d=tau_plat_d, rows=rows)


def integrate_glitch_recovery(rel_dict, T_K, delta_eta_frac=1e-2, I_s_over_I=0.02):
    """Integrate exact two-component post-glitch recovery for Delta omega_0 = -delta_eta_frac * omega_inf."""
    row = min(rel_dict["rows"], key=lambda r: abs(r["T_K"] - T_K))
    wc = rel_dict["wc_rad_s"]
    Od = rel_dict["Omega_dot"]
    Ic_over_I = 1.0 - I_s_over_I
    out = dict(T_K=row["T_K"], name=rel_dict["name"], delta_eta_frac=delta_eta_frac,
               regime=row["regime"], F23_clamped=row.get("F23_clamped", False))
    for key, tau_d, eta_eq in [("exact", row["tau_ex_d"], row["eta_ex"]),
                               ("thermal", row["tau_th_d"], row["eta_th"]),
                               ("F23", row["tau_F23_d"], row["eta_F23"])]:
        tau_s = tau_d * 86400.0
        dw0 = delta_eta_frac * eta_eq * wc
        tau_eff = Ic_over_I * tau_s
        t0_s = Ic_over_I * dw0 / Od
        t0_d = t0_s / 86400.0
        ts_d = np.array([0.0, 0.1 * t0_d, 0.5 * t0_d, 0.9 * t0_d, t0_d,
                         t0_d + tau_eff / 86400.0, t0_d + 3.0 * tau_eff / 86400.0])
        exact_dot = []
        for t_s in ts_d * 86400.0:
            if (t0_s - t_s) / tau_eff > 40:
                exact_dot.append(1.0)
            else:
                denom = 1.0 + np.exp((t0_s - t_s) / tau_eff) - np.exp(-t_s / tau_eff)
                exact_dot.append(float(1.0 - 1.0 / denom))
        out[key] = dict(eta_eq=float(eta_eq), tau_eff_d=float(tau_eff / 86400.0),
                        t0_d=float(t0_d), times_d=ts_d.tolist(), f_rec=exact_dot)
    return out


def _run_flagship_worker(args):
    nm, p, zstatic, T_grid_K, do_vela = args
    t0 = time.time()
    scaling = compute_high_eta_scaling(p, etas=(0.97, 0.985, 0.993, 0.997, 0.999), M=18)
    rel_old = compute_relaxation_direct(p, zstatic, scaling, T_grid_K, C_ss=30.0, Omega_dot=1.58e-13, M=18)
    rec_1e7 = integrate_glitch_recovery(rel_old, T_K=1e7, delta_eta_frac=1e-2)
    rec_1e6 = integrate_glitch_recovery(rel_old, T_K=1e6, delta_eta_frac=1e-2)
    rel_vela = None
    if do_vela:
        rel_vela = compute_relaxation_direct(p, zstatic, scaling, [1e7, 3e7, 1e8, 2e8, 5e8],
                                             C_ss=25.0, Omega_dot=1e-10, M=18)
    print(f"  [worker done: {nm} in {time.time() - t0:.1f}s]", flush=True)
    return nm, scaling, rel_old, rel_vela, rec_1e7, rec_1e6, time.time() - t0


def _eval_zone_worker(p):
    if p["zone"] == 5 and p["beta"] == 3:
        s = cp.derived_scales(p)
        return dict(name=p["name"], zone=5, beta=3, rho=p["rho"], kind_phys="NP",
                    gamma=s["gamma"], Lambda_Q=s["Lambda_Q"], T_K=s["T_K"],
                    status="overlapping-core (no isolated pinning)")
    return eval_zone_static_table(p)


if __name__ == "__main__":
    t_all = time.time()
    print("=== 1. Static Table: All Negele-Vautherin Zones (beta=1,3) + Wlazlowski 2016 DFT ===", flush=True)
    ps_all = cp.negele_zones() + cp.wlazlowski_benchmarks()
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        all_zones = list(ex.map(_eval_zone_worker, ps_all))
    for r in all_zones:
        if "status" in r:
            print(f"  [{r['name']:10s}] SKIPPED ({r['status']})", flush=True)
            continue
        r05 = min(r["etas"], key=lambda e: abs(e["eta_f"] - 0.5))
        r95 = min(r["etas"], key=lambda e: abs(e["eta_f"] - 0.95))
        print(f"  [{r['name']:10s}] {r['kind_model']:7s} g={r['gamma']:7.3g} LQ={r['Lambda_Q']:6.1f} "
              f"T0(0.5)={r05['T0_K']:.2e} T0(0.95)={r95['T0_K']:.2e} Tq0={r05['Tq0_K']:.2e} "
              f"T_F23={r['T_q_F23']:.2e} mT0/T0={r['mass_T0_ratio_05']}", flush=True)

    print("\n=== 2. Lambda & Entrainment Sensitivity (NV-Z3-b3 and NV-Z3-b1) ===", flush=True)
    sens = []
    z3b3 = [p for p in cp.negele_zones() if p["name"] == "NV-Z3-b3"][0]
    z3b1 = [p for p in cp.negele_zones() if p["name"] == "NV-Z3-b1"][0]
    for p in (z3b3, z3b1):
        for Lam in [2.0, 3.0, 6.0, 10.0]:
            r = eval_zone_static_table(p, etas=(0.5, 0.9), Lambda_override=Lam)
            r05 = r["etas"][0]
            sens.append(dict(name=p["name"], var=f"Lambda={Lam}", gamma=r["gamma"], Lambda_Q=r["Lambda_Q"],
                             T0_05=r05["T0_K"], T0_09=r["etas"][1]["T0_K"], T_F23=r["T_q_F23"]))
        for ent in [0.25, 0.5, 1.0]:
            r = eval_zone_static_table(p, etas=(0.5, 0.9), f_free_override=p["f_free"] * ent)
            r05 = r["etas"][0]
            sens.append(dict(name=p["name"], var=f"ns/nfree={ent}", gamma=r["gamma"], Lambda_Q=r["Lambda_Q"],
                             T0_05=r05["T0_K"], T0_09=r["etas"][1]["T0_K"], T_F23=r["T_q_F23"]))
    print(f"  Sections 1+2 done in {time.time() - t_all:.1f}s", flush=True)

    print("\n=== 3. High-eta Scaling & Direct Equilibrium Relaxation (5 Flagship Zones) ===", flush=True)
    flagship_names = ["NV-Z2-b3", "NV-Z3-b3", "NV-Z3-b1", "DFT-0.04", "DFT-0.02"]
    vela_names = {"NV-Z3-b3", "NV-Z3-b1", "DFT-0.02"}
    all_p = {p["name"]: p for p in ps_all}
    zone_map = {z["name"]: z for z in all_zones}
    T_grid_K = [5e5, 1e6, 2e6, 5e6, 1e7, 2e7, 5e7, 1e8, 2e8, 5e8]

    tasks = [(nm, all_p[nm], zone_map[nm], T_grid_K, nm in vela_names) for nm in flagship_names]
    high_eta_scaling, relax_old, relax_vela = {}, {}, {}
    recoveries_1e7, recoveries_1e6 = {}, {}

    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        results = list(ex.map(_run_flagship_worker, tasks))

    for nm, sc, r_old, r_vela, rec7, rec6, dt in results:
        high_eta_scaling[nm] = sc
        relax_old[nm] = r_old
        if r_vela is not None:
            relax_vela[nm] = r_vela
        recoveries_1e7[nm] = rec7
        recoveries_1e6[nm] = rec6
        print(f"\n  [{nm}] ({dt:.1f}s) Tc_eq*={r_old['Tc_eq_star_K']:.3e} K (eta*={r_old['eta_tc_star']:.6f}), "
              f"plateau eta={r_old['eta_plateau']:.6f}")
        for row in sc:
            exps = f"exp=({row['exp_dE']:.3f},{row['exp_T0']:.3f},{row['exp_SB0']:.3f})" if row["exp_dE"] is not None else ""
            print(f"    scale eta={row['eta_f']:.3f}: dE={row['dE_MeV']:.5f} T0={row['T0_K']:.2e} SB0={row['SB0_phys']:7.2f} "
                  f"Seff(1e6)={row['S_eff_1e6K']:7.2f} end={row['end_rel']:.3f} {exps}")
        print(f"    Relaxation (old NS, C_ss=30):")
        for r in r_old["rows"]:
            if r["T_K"] in (5e5, 1e6, 2e6, 5e6, 1e7, 5e7, 1e8):
                cf = "*" if r["F23_clamped"] else " "
                print(f"      T={r['T_K']:7.1e} ({r['regime']:7s}) T0eq={r['T0_eq_K']:.2e} eta_ex={r['eta_ex']:.6f} "
                      f"(S={r['S_ex_check']:.4f}) tau_ex={r['tau_ex_d']:9.3e}d tau_th={r['tau_th_d']:9.3e}d "
                      f"tau_F23={r['tau_F23_d']:9.3e}d{cf} th/ex={r['tau_th_over_ex']:5.3f} "
                      f"F23/ex={r['tau_F23_over_ex']:6.2f}{cf} q0/ex={r['tau_q0_over_ex']:4.2f}")
        if r_vela is not None:
            print(f"    Relaxation (Vela, C_ss=25):")
            for r in r_vela["rows"]:
                cf = "*" if r["F23_clamped"] else " "
                print(f"      T={r['T_K']:7.1e} ({r['regime']:7s}) T0eq={r['T0_eq_K']:.2e} eta_ex={r['eta_ex']:.6f} "
                      f"(S={r['S_ex_check']:.4f}) tau_ex={r['tau_ex_d']:8.2f}d tau_th={r['tau_th_d']:8.2f}d "
                      f"tau_F23={r['tau_F23_d']:9.2f}d{cf} th/ex={r['tau_th_over_ex']:5.3f} F23/ex={r['tau_F23_over_ex']:6.2f}{cf}")

    # Preserve existing low-eta bounce_surfaces metadata if present, or record compact high_eta_scaling
    out = dict(
        zones=all_zones,
        sensitivity=sens,
        high_eta_scaling=high_eta_scaling,
        relaxation_old_1e6yr=relax_old,
        relaxation_vela_1e4yr=relax_vela,
        glitch_recoveries_1e7K=recoveries_1e7,
        glitch_recoveries_1e6K=recoveries_1e6,
    )
    out_path = DATA_DIR / "inner_crust_relaxation.json"
    with open(str(out_path), "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t_all:.1f}s")
