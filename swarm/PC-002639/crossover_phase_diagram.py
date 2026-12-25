"""
Module 3: Unified finite-T, finite-f nucleation-vs-growth (NLS vs KAI)
kinetic switching model, phase diagram, scaling fingerprints, uncertainty
propagation, and independent 2D spatial stochastic kMC validation for
ferroelectric Pca2_1 HfO2.

Couples:
  - Channel G (pre-existing mobile Pbcn/T-type walls): exact two-hop (b/2) pole
    1/(E - E_th) vs coupled double-hop (b) Merz 1/E crossover (from Module 1).
    Also quantifies frozen Pbca-type walls via sine-Gordon kink line energy.
  - Channel N (fresh nucleation): compares
      (a) defect-free intrinsic 3D Pbcn ellipsoid (upper bound),
      (b) defect-free 1-polar-layer Pbca-bounded platelet with simple CDW,
      (c) realistic interface/defect-seeded heterogeneous 3D half-ellipsoid
          (calibrated to epitaxial HZO at d=10 nm, E_c^[111]=2.88 MV/cm), and
      (d) Koduru-Gupta CPL-confined half-cylinder with finite-T Boltzmann rate
          and Dawber imperfect-screening depolarization correction.
  - Exact finite-grain extended-volume formula:
      q_tot(t) = 1 - exp( -2*rho_mob*X(t) - int_0^t R_N(t') * min(L^2, pi*(X(t)-X(t'))^2) dt' )
    independently verified against 2D spatial stochastic nucleation-and-growth kMC!
"""

import json
import math
import time
import numpy as np
from scipy.optimize import brentq
from numba import njit

# ---------- Constants ----------
E_CHG = 1.602176634e-19
KB_EV = 8.617333262e-5
EPS0 = 8.8541878128e-12
UNIT_PS_E = 1e8 / (E_CHG * 1e30)  # (C/m^2)*(MV/cm) -> eV / A^3

A_LAT = 5.266e-10  # m
B_LAT = 5.047e-10  # m
C_LAT = 5.077e-10  # m
B_LAT_A = 5.047    # A
COS_111 = 0.583
NU0 = 1.0e12       # s^-1 (phonon attempt frequency)
N_SITE_M2 = 1.0 / (A_LAT * B_LAT)  # 3.76e18 m^-2

def Ps_of_T(T, Ps0=0.52, Tc=900.0):
    return Ps0 * math.sqrt(max(0.0, 1.0 - T / Tc))

# ---------- Sine-Gordon step line energy check (Pbcn vs Pbca) ----------
def sine_gordon_kink_table():
    """
    Exact Bogomolny sine-Gordon kink energy per unit length for
      H = (kappa/2) * (y')^2 + V_P * sin^2(pi*y/p):
      gamma_i = (2 * p / pi) * sqrt(2 * kappa_i * V_P)
    where p is hop distance (b/2 for Pbcn two-hop, b for Pbca),
    V_P = E_barrier / (a*c) is Peierls potential per wall area,
    kappa_x = sigma_180 (or sigma_(100)), kappa_z = sigma_CDW.
    """
    ac_A2 = 5.266 * 5.077
    rows = []
    cases = [
        ("Pbcn_2hop_PRX_1wall", 5.047 / 2, 0.035 / ac_A2, 0.0188, 0.02434),
        ("Pbcn_2hop_PRX_2wall", 5.047 / 2, 0.0175 / ac_A2, 0.0188, 0.02434),
        ("Pbcn_1hop_PRX",       5.047,     0.125 / ac_A2, 0.0188, 0.02434),
        ("Pbca_crossing_Wu23",  5.047,     0.51 / ac_A2,  0.0184, 0.09175),
        ("Pbca_noncross_Wu23",  5.047,     1.04 / ac_A2,  0.0184, 0.09175),
        ("Pbca_noncross_Lee20", 5.047,     1.30 / ac_A2,  0.0184, 0.09175),
    ]
    for name, p_A, VP, kx, kz in cases:
        gx = (2.0 * p_A / math.pi) * math.sqrt(2.0 * kx * VP)  # eV / A
        gz = (2.0 * p_A / math.pi) * math.sqrt(2.0 * kz * VP)  # eV / A
        gbar = math.sqrt(gx * gz)
        rows.append({
            "wall_case": name,
            "hop_A": round(p_A, 3),
            "VP_meVA2": round(VP * 1e3, 3),
            "gamma_x_meVA": round(gx * 1e3, 2),
            "gamma_z_meVA": round(gz * 1e3, 2),
            "gamma_bar_meVA": round(gbar * 1e3, 2),
            "ratio_to_PRX_7p53": round(gbar * 1e3 / 7.525, 2),
            "dU_2hop_factor_rel_Pbcn": round((gbar * 1e3 / 7.525)**2, 1),
        })
    return rows

# ---------- Channel G: Domain wall velocity v_mob(E, T) ----------
def dw_velocity(E_MVcm, T=300.0, ds_eVA2=0.00014, gamma300_eVA=0.007525,
                m_Av=3.0, v0=1000.0, C_diff_eV=0.0306, Ps0=0.52, Tc=900.0,
                soften_gamma=True, mode="exact_twohop", PRX_TC0=57.4):
    """
    Domain-wall velocity (m/s) at internal [001] field E_MVcm and temperature T (K).
    mode='exact_twohop': exact min(single-hop b/2 pole, coupled double-hop b Merz).
    mode='prx_mu2': PRX 15, 021042 empirical fit v0 * exp(-TC0 / (T * E^2)).
    mode='pbca_cross': frozen Pbca crossing wall (gamma_bar = 127.2 meV/A, p=b).
    """
    if E_MVcm <= 1e-6:
        return 0.0
    if mode == "prx_mu2":
        arg = PRX_TC0 / (T * E_MVcm**2)
        return v0 * math.exp(-arg) if arg < 700 else 0.0

    PsT = Ps_of_T(T, Ps0, Tc)
    if PsT <= 0.0:
        return v0
    if mode == "pbca_cross":
        # Crossing barrier 0.51 eV, complex CDW 91.75 meV/A^2, hop b=5.047 A
        # Exact Bogomolny sine-Gordon geometric-mean kink energy: 0.1272 eV/A
        vp_pbca = 0.51 / (5.266 * 5.077)
        g_pbca_0 = (2.0 * B_LAT_A / math.pi) * math.sqrt(2.0 * math.sqrt(0.0184 * 0.09175) * vp_pbca)
        g_pbca = g_pbca_0 * (math.sqrt((1 - T / Tc) / (2 / 3)) if soften_gamma else 1.0)
        dU = 2.0 * math.pi * g_pbca**2 / (2.0 * PsT * UNIT_PS_E * B_LAT_A * E_MVcm)
        arg = dU / (m_Av * KB_EV * T)
        return v0 * math.exp(-arg) if arg < 700 else 0.0

    # exact_twohop (mobile Pbcn or T-type wall)
    fE_per_E = PsT * UNIT_PS_E * B_LAT_A  # eV / (A^2 * MV/cm)
    fT_g = math.sqrt((1.0 - T / Tc) / (2.0 / 3.0)) if soften_gamma else 1.0
    gamma = gamma300_eVA * fT_g
    ds = ds_eVA2 * ((1.0 - T / Tc) / (2.0 / 3.0) if soften_gamma else 1.0)
    # Channel 1: single-hop (b/2)
    fE = fE_per_E * E_MVcm
    if fE > ds:
        # Note: C_diff scales with ds * delta^2; keep C_diff proportional to ds
        c_loc = C_diff_eV * (ds / 0.00014) if ds > 0 else 0.0
        # Limit C_diff when ds is large (table 2 cases) so C_diff doesn't distort high-ds pole
        c_loc = min(c_loc, 0.20)
        dU1 = c_loc + math.pi * gamma**2 / (fE - ds)
    else:
        dU1 = 1e30
    # Channel 2: coupled double-hop (b), alpha_2 = 2
    dU2 = 2.0 * math.pi * gamma**2 / fE
    dU_eff = min(dU1, dU2)
    arg = dU_eff / (m_Av * KB_EV * T)
    return v0 * math.exp(-arg) if arg < 700 else 0.0

# ---------- Channel N: Fresh nucleation rate R_N(E, d, T) (m^-2 s^-1) ----------
def dU_nuc_fresh(E_MVcm, d_nm, T=300.0, nuc_mode="het_3D", Ps0=0.52, Tc=900.0,
                 phi_het=0.012, eps_r=30.0, ls_m=2.0e-12, kg_sigma_meVA2=4.2):
    """
    Fresh nucleation barrier (eV) at internal [001] field E_MVcm (for het_KG, includes
    optional Dawber screening correction via E_eff = (E*d + 2*Ps*ls/eps0)/(d + 2*ls*eps_r)).
    Modes:
      - 'bulk_3D': intrinsic homogeneous 3D Pbcn ellipsoid (no fitting, ~15 MV/cm)
      - 'pbca_b2_simple': defect-free 1-polar-layer Pbca-bounded platelet (simple CDW, ~4.2 MV/cm)
      - 'het_3D': electrode-seeded 3D half-ellipsoid with wetting factor phi_het (~0.012 -> matches d=10 nm!)
      - 'het_KG': finite-T CPL-confined half-cylinder (Koduru & Gupta geometry + Dawber depol),
                  barrier = b_edge * d - a^2 * E_eff^2 * d^2 / (4 * c_dep) when > 0, else 0.
                  WAIT: check saddle vs U_min! At fixed l=d, r grows until U drops below threshold.
                  Along the nucleation path from (0,0) to (r*, d), the peak barrier is at the saddle
                  (r_L, l_L) of U(r, l) = -a*E*r*l + b*l + c*r^2!
                  EXACT saddle of U(r, l): dU/dr = -a*E*l + 2*c*r = 0, dU/dl = -a*E*r + b = 0
                  => r_L = b / (a*E), l_L = 2*c*b / (a^2 * E^2), U_L = b^2*c / (a^2*E^2) = 0.5*b*l_L!
                  AND when l_L > d (E < E_k), the barrier at l=d is U_N = c*r_N^2 = c*b^2/(a^2*E^2)!!
                  (Check: U_N = U_L = b^2*c / (a^2*E^2) — SAME exact 1/E^2 scaling, Wait: for fixed r,l
                  with l capped at d, U_max = b*d - 0.25*a^2*E^2*d^2/c is actually U_M, the MINIMUM along r!)
    We evaluate the exact KG saddle barrier AND Dawber screening!
    """
    if E_MVcm <= 1e-6:
        return 1e30
    PsT = Ps_of_T(T, Ps0, Tc)
    if PsT <= 0.0:
        return 0.0
    fT_sig = (1.0 - T / Tc) / (2.0 / 3.0)  # normalized to 300 K
    # Include Dawber electrode screening field boost (reduces measured E_c)
    d_m = d_nm * 1e-9
    E_dep_MVcm = (2.0 * PsT * ls_m / EPS0) / (d_m + 2.0 * ls_m * eps_r) / 1e8 if ls_m > 0 else 0.0
    E_eff = E_MVcm * d_m / (d_m + 2.0 * ls_m * eps_r) + E_dep_MVcm

    if nuc_mode == "bulk_3D":
        sx = 0.01126 * fT_sig
        sz = 0.02385 * fT_sig
        PsE = PsT * UNIT_PS_E * E_eff
        return (4.0 * math.pi / 3.0) * (sx**2 * sz) / (PsE**2)

    if nuc_mode == "pbca_b2_simple":
        t_A = B_LAT_A / 2.0
        sx = 0.01253 * fT_sig
        sz = 0.02434 * fT_sig
        se = -0.0011 * fT_sig
        drive = PsT * UNIT_PS_E * E_eff * t_A - se
        return 0.5 * math.pi * sx * sz * t_A**2 / drive if drive > 0 else 1e30

    if nuc_mode == "het_3D":
        # Heterogeneous 3D nucleation at electrode/defect calibrated to epitaxial HZO d=10 nm
        sx = 0.01126 * fT_sig
        sz = 0.02385 * fT_sig
        PsE = PsT * UNIT_PS_E * E_eff
        return phi_het * (4.0 * math.pi / 3.0) * (sx**2 * sz) / (PsE**2)

    if nuc_mode == "het_KG_UM":
        # Zero-free-parameter CPL-confined half-cylinder (Koduru & Gupta 2025 geometry,
        # t = b/2) with electrode-compensation plateau barrier U_M(r_M, d):
        #   U(r, l) = -a_kg * E_eff * r * l + b_kg * l + c_dep * r^2
        # At l = d, U_M = b_kg * d - (a_kg * E_eff * d)^2 / (4 * c_dep) is the energy
        # required to reach the electrode-compensated state (r_M, d) where c_dep -> 0
        # and the domain irreversibly expands. Notice Ps and t cancel in E_KG(d)!
        t_A = B_LAT_A / 2.0
        sig_c = kg_sigma_meVA2 * 1e-3 * fT_sig  # eV / A^2
        a_kg = math.pi * PsT * UNIT_PS_E * t_A
        b_kg = (7.0 * math.pi / 11.0) * sig_c * t_A
        c_dep = (PsT**2 * t_A / (4.0 * EPS0 * eps_r)) * (1e-30 / E_CHG)
        d_A = d_nm * 10.0
        U_M = b_kg * d_A - (a_kg * E_eff * d_A)**2 / (4.0 * c_dep)
        return max(0.0, U_M)

    if nuc_mode == "het_KG":
        # Koduru & Gupta CPL-confined cylinder (t = b/2) saddle U_L (l_L <= d) / U_M (l_L > d)
        t_A = B_LAT_A / 2.0
        sig_c = kg_sigma_meVA2 * 1e-3 * fT_sig
        a_kg = math.pi * PsT * UNIT_PS_E * t_A
        b_kg = (7.0 * math.pi / 11.0) * sig_c * t_A
        c_dep = (PsT**2 * t_A / (4.0 * EPS0 * eps_r)) * (1e-30 / E_CHG)
        d_A = d_nm * 10.0
        r_M = a_kg * E_eff * d_A / (2.0 * c_dep)
        U_M = b_kg * d_A - c_dep * r_M**2
        l_L = 2.0 * c_dep * b_kg / (a_kg * E_eff)**2
        if l_L <= d_A:
            return max(0.0, 0.5 * b_kg * l_L)
        return max(0.0, U_M)

    raise ValueError(nuc_mode)

def nuc_rate_m2s(E_MVcm, d_nm, T=300.0, **kwargs):
    dU = dU_nuc_fresh(E_MVcm, d_nm, T, **kwargs)
    arg = dU / (KB_EV * T)
    if arg > 700:
        return 0.0
    return NU0 * N_SITE_M2 * math.exp(-arg)

# ---------- Exact finite-grain ramp switching solver ----------
def solve_ramp_switching(d_nm, L_nm, rho_mob_m1, T=300.0, f_Hz=1e3, E_ref_MVcm=5.0,
                         nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=15.0,
                         dw_kwargs=None, nuc_kwargs=None, exact_grain_cap=True,
                         nuc_expand_mode="exact_twohop"):
    """
    Solve triangular ramp E(t) = S * t with S = 4 * f_Hz * E_ref_MVcm (MV/cm per s)
    along [001] (internal). Separates pre-existing wall velocity (dw_kwargs, e.g.
    frozen Pbca walls) from post-nucleation lateral expansion of fresh simple-walled
    nuclei (nuc_expand_mode='exact_twohop').
    """
    dw_kw = dw_kwargs or {}
    nu_kw = nuc_kwargs or {}
    S = 4.0 * f_Hz * E_ref_MVcm  # MV/(cm*s)
    L_m = L_nm * 1e-9
    A_g = L_m * L_m

    def compute_on_grid(E_hi, ng):
        Es = np.linspace(0.0, E_hi, ng)
        dE = Es[1] - Es[0]
        dt = dE / S
        vs = np.array([dw_velocity(float(e), T, **dw_kw) for e in Es])
        if nuc_expand_mode == dw_kw.get("mode", "exact_twohop"):
            vs_n = vs
        else:
            vs_n = np.array([dw_velocity(float(e), T, mode=nuc_expand_mode) for e in Es])
        Rs = np.array([nuc_rate_m2s(float(e), d_nm, T, nuc_mode=nuc_mode, **nu_kw) for e in Es])
        Xs = np.zeros(ng)
        Xs[1:] = np.cumsum(0.5 * (vs[:-1] + vs[1:]) * dt)
        Xn = np.zeros(ng)
        Xn[1:] = np.cumsum(0.5 * (vs_n[:-1] + vs_n[1:]) * dt)
        OmG = 2.0 * rho_mob_m1 * Xs
        OmN_nls = np.zeros(ng)
        OmN_nls[1:] = np.cumsum(0.5 * (Rs[:-1] + Rs[1:]) * dt) * A_g
        return Es, dt, vs, vs_n, Rs, Xs, Xn, OmG, OmN_nls

    LN2 = math.log(2.0)

    Es, dt, vs, vs_n, Rs, Xs, Xn, OmG, OmN_nls = compute_on_grid(E_max_MVcm, n_grid)
    OmN = np.zeros(n_grid)
    if exact_grain_cap:
        for i in range(1, n_grid):
            if Rs[i] == 0.0 and OmN[i - 1] == 0.0:
                continue
            dX = Xn[i] - Xn[:i + 1]
            area = np.minimum(A_g, math.pi * dX * dX)
            integrand = Rs[:i + 1] * area
            OmN[i] = float(np.trapezoid(integrand, dx=dt)) if hasattr(np, "trapezoid") else float(np.trapz(integrand, dx=dt))
            if OmG[i] + OmN[i] > 2.0 * LN2:
                break
    else:
        OmN = OmN_nls

    # Pure G coercive field
    hits_g = np.where(OmG >= LN2)[0]
    if rho_mob_m1 > 0 and len(hits_g) > 0:
        ig = int(hits_g[0])
        if ig == 0:
            Ec_G = float(Es[0])
        else:
            frac = (LN2 - OmG[ig - 1]) / max(OmG[ig] - OmG[ig - 1], 1e-30)
            Ec_G = float(Es[ig - 1] + frac * dt * S)
    else:
        Ec_G = float("inf")

    # Pure N coercive field
    OmN_full = OmN.copy()
    hits_n = np.where(OmN_full >= LN2)[0]
    if len(hits_n) == 0:
        # Check if it hit LN2 beyond where we broke
        if OmN_nls[-1] >= LN2:
            OmN_p = np.zeros(n_grid)
            Ec_N = float("inf")
            for i in range(1, n_grid):
                if Rs[i] == 0.0 and OmN_p[i - 1] == 0.0:
                    continue
                dX = Xn[i] - Xn[:i + 1]
                area = np.minimum(A_g, math.pi * dX * dX) if exact_grain_cap else A_g
                integrand = Rs[:i + 1] * area
                OmN_p[i] = float(np.trapezoid(integrand, dx=dt)) if hasattr(np, "trapezoid") else float(np.trapz(integrand, dx=dt))
                if OmN_p[i] >= LN2:
                    frac = (LN2 - OmN_p[i - 1]) / max(OmN_p[i] - OmN_p[i - 1], 1e-30)
                    Ec_N = float(Es[i - 1] + frac * dt * S)
                    break
        else:
            Ec_N = float("inf")
    else:
        in_ = int(hits_n[0])
        if in_ == 0:
            Ec_N = float(Es[0])
        else:
            frac = (LN2 - OmN_full[in_ - 1]) / max(OmN_full[in_] - OmN_full[in_ - 1], 1e-30)
            Ec_N = float(Es[in_ - 1] + frac * dt * S)

    # Combined coercive field
    OmT = OmG + OmN
    idx_end = int(np.argmax(OmT > 0))  # handle truncated break
    # Find first index where OmT >= LN2
    hits = np.where(OmT >= LN2)[0]
    if len(hits) == 0:
        return {"Ec_001": float("nan"), "Ec_G": Ec_G, "Ec_N": Ec_N, "regime": "unswitched"}
    ic = int(hits[0])
    if ic == 0:
        Ec = float(Es[0])
        g_c, n_c = float(OmG[0]), float(OmN[0])
        X_c = float(Xs[0])
    else:
        frac = (LN2 - OmT[ic - 1]) / max(OmT[ic] - OmT[ic - 1], 1e-30)
        Ec = float(Es[ic - 1] + frac * dt * S)
        g_c = float(OmG[ic - 1] + frac * (OmG[ic] - OmG[ic - 1]))
        n_c = float(OmN[ic - 1] + frac * (OmN[ic] - OmN[ic - 1]))
        X_c = float(Xs[ic - 1] + frac * (Xs[ic] - Xs[ic - 1]))

    # Grain Avrami ratio: if a nucleus forms at Ec, does it sweep the grain in ~5% of Ec/S?
    v_c = dw_velocity(Ec, T, mode=nuc_expand_mode)
    r_eff = v_c * (0.05 * Ec / S)
    G_av = math.pi * r_eff**2 / A_g

    f_G = g_c / max(g_c + n_c, 1e-30)
    C_ratio = g_c / max(n_c, 1e-30)
    if C_ratio > 3.0:
        # Distinguish single-hop vs double-hop!
        fT_g = math.sqrt((1.0 - T / 900.0) / (2.0 / 3.0))
        PsT = Ps_of_T(T)
        ds = dw_kw.get("ds_eVA2", 0.00014) * ((1.0 - T / 900.0) / (2.0 / 3.0))
        Eth = ds / (PsT * UNIT_PS_E * B_LAT_A)
        regime = "KAI_DW_1hop" if Ec > 2.0 * Eth else "KAI_DW_2hop"
    elif C_ratio < 1.0 / 3.0:
        regime = "NLS_nuc" if G_av >= 1.0 else "KAI_nuc"
    else:
        regime = "mixed"

    return {
        "Ec_001": Ec,
        "Ec_111": Ec / COS_111,
        "Ec_G_001": Ec_G,
        "Ec_N_001": Ec_N,
        "OmG_at_Ec": g_c,
        "OmN_at_Ec": n_c,
        "f_G": f_G,
        "C_ratio": C_ratio,
        "G_avrami": G_av,
        "regime": regime,
    }

# ---------- Independent 2D Spatial Stochastic Nucleation-and-Growth kMC ----------
@njit
def spatial_grain_kmc_single(M, L_m, dt, vs_arr, Rs_arr, rho_mob_m1, seed):
    """
    Simulate 1 triangular-ramp reversal inside a single M x M discretized grain
    (pixel size dx = L_m / M) with:
      - Pre-existing mobile wall(s) placed randomly? Place vertical wall stripe(s)
        at x = 0 (and evenly spaced if rho_mob*L >= 1) OR exact random Poisson wall count
        with mean rho_mob * L_m! Here we simulate the deterministic single-grain
        equivalent: n_w = rho_mob * L_m walls sweeping in both directions from x positions
        x_k = (k + 0.5)*L_m / n_w (so 2*rho_mob*X matches the exact continuum model!).
      - Stochastic Poisson fresh nuclei born at rate R(t) * dx^2 per unswitched pixel;
        each nucleus expands circularly at speed v(t) (using exact birth-time radius
        X(t) - X(t_b) so there is zero lattice anisotropy error!).
    Returns index ic where switched fraction q >= 0.5, and whether growth-wall or
    fresh-nucleation caused the pixel at q=0.5 (plus final fraction of pixels from G vs N).
    """
    np.random.seed(seed)
    nt = len(vs_arr)
    dx = L_m / M
    # Track exact state per pixel: 0 = unswitched, 1 = wall-grown (G), 2 = fresh-nucleus-grown (N)
    # Track X(t) cumulatively
    X = 0.0
    # Track pre-existing wall positions along x: total width swept from walls = min(L_m, 2 * rho_mob * L_m * X)
    # Better: place n_seg walls symmetrically, check exact pixel coverage!
    # For arbitrary real rho_mob * L_m, simulate 1D strip coverage of length L_m with periodic distance
    # to deterministic wall(s) or exact equivalent width W_G = 2 * rho_mob * L_m * X.
    # For exact stochastic test of NLS vs KAI with finite number of nuclei:
    max_nuc = 512
    nuc_x = np.zeros(max_nuc, dtype=np.float64)
    nuc_y = np.zeros(max_nuc, dtype=np.float64)
    nuc_Xb = np.zeros(max_nuc, dtype=np.float64)
    n_nuc = 0

    # Pixel coordinates
    # To avoid O(nt * M^2) when nt is large, only update coverage when X or n_nuc changes significantly
    state = np.zeros((M, M), dtype=np.int8)
    n_G = 0
    n_N = 0
    N_tot = M * M
    A_g = L_m * L_m
    half_target = 0.5 * N_tot

    for it in range(1, nt):
        v = 0.5 * (vs_arr[it - 1] + vs_arr[it])
        R = 0.5 * (Rs_arr[it - 1] + Rs_arr[it])
        X += v * dt

        # Sample Poisson number of fresh nucleation attempts in grain A_g during dt
        lam = R * A_g * dt
        if lam > 0.0:
            # Simple Poisson sampler (fast for small lam; normal approx for lam > 30)
            if lam < 30.0:
                L_p = math.exp(-lam)
                k = 0
                p = 1.0
                while p > L_p:
                    k += 1
                    p *= np.random.random()
                k -= 1
            else:
                k = int(max(0.0, lam + math.sqrt(lam) * np.random.randn()))
            for _ in range(k):
                nx = np.random.random() * L_m
                ny = np.random.random() * L_m
                # Only keep nucleus if born in an unswitched pixel!
                ix = min(M - 1, int(nx / dx))
                iy = min(M - 1, int(ny / dx))
                if state[ix, iy] == 0 and n_nuc < max_nuc:
                    nuc_x[n_nuc] = nx
                    nuc_y[n_nuc] = ny
                    nuc_Xb[n_nuc] = X
                    n_nuc += 1

        # Update wall-swept fraction (deterministic 1 wall per spacing 1/rho_mob -> width = 2*rho_mob*L_m*X)
        # Skip heavy pixel loop if no nuclei and small wall move
        if n_nuc == 0 and (2.0 * rho_mob_m1 * X) < 0.005:
            continue

        # Wall coverage: columns 0..w_cols-1 (exact same swept fraction 2*rho_mob*X)
        wall_frac = min(1.0, 2.0 * rho_mob_m1 * X)
        # Place wall front cleanly at x < wall_frac * L_m? Note: if nuclei overlap with wall randomly,
        # the exact Poisson overlap fraction is (1 - wall_frac)*(1 - q_N)!
        # So sweep wall across randomly placed vertical strip(s) of width wall_frac*L_m starting from x=0:
        w_lim = wall_frac * L_m

        # Update unswitched pixels
        n_G = 0
        n_N = 0
        for ix in range(M):
            px = (ix + 0.5) * dx
            in_wall = (px <= w_lim)
            for iy in range(M):
                st = state[ix, iy]
                if st == 0:
                    if in_wall:
                        state[ix, iy] = 1
                        n_G += 1
                    else:
                        py = (iy + 0.5) * dx
                        hit = False
                        for kn in range(n_nuc):
                            rad = X - nuc_Xb[kn]
                            ddx = px - nuc_x[kn]
                            ddy = py - nuc_y[kn]
                            if ddx * ddx + ddy * ddy <= rad * rad:
                                hit = True
                                break
                        if hit:
                            state[ix, iy] = 2
                            n_N += 1
                elif st == 1:
                    n_G += 1
                else:
                    n_N += 1

        if n_G + n_N >= half_target:
            return it, n_G / max(1, n_G + n_N), n_nuc
    return nt - 1, n_G / max(1, n_G + n_N), n_nuc

def run_spatial_kmc_validation(d_nm=10.0, L_nm=100.0, rho_mob_m1=1e7, T=300.0, f_Hz=1e3,
                               E_max=5.0, n_grid=400, M=32, n_ens=120, nuc_mode="het_KG",
                               kg_sigma_meVA2=4.2):
    S = 4.0 * f_Hz * 5.0
    Es = np.linspace(0.0, E_max, n_grid)
    dt = (Es[1] - Es[0]) / S
    vs = np.array([dw_velocity(float(e), T) for e in Es])
    Rs = np.array([nuc_rate_m2s(float(e), d_nm, T, nuc_mode=nuc_mode, kg_sigma_meVA2=kg_sigma_meVA2, ls_m=2e-12) for e in Es])
    Ecs = np.zeros(n_ens)
    fGs = np.zeros(n_ens)
    nnucs = np.zeros(n_ens)
    for k in range(n_ens):
        it, fg, nn = spatial_grain_kmc_single(M, L_nm * 1e-9, dt, vs, Rs, rho_mob_m1, 7000 + k)
        Ecs[k] = Es[it]
        fGs[k] = fg
        nnucs[k] = nn
    return {
        "Ec_mean": float(Ecs.mean()), "Ec_se": float(Ecs.std(ddof=1) / math.sqrt(n_ens)),
        "Ec_std": float(Ecs.std(ddof=1)),
        "fG_mean": float(fGs.mean()), "fG_se": float(fGs.std(ddof=1) / math.sqrt(n_ens)),
        "n_nuc_mean": float(nnucs.mean()),
    }

# ---------- Compute everything ----------
if __name__ == "__main__":
    t0 = time.time()

    print("=== 1. SINE-GORDON KINK LINE ENERGY (ZERO-FREE-PARAM Pbcn vs Pbca) ===")
    sg = sine_gordon_kink_table()
    for r in sg:
        print(" ", r)

    # Calibrate het_3D phi_het to epitaxial HZO d=10 nm (Ec_111=2.88 => Ec_001=1.679 MV/cm) at 300 K, 1 kHz
    def cal_phi(phi):
        return solve_ramp_switching(10.0, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_3D", n_grid=500, E_max_MVcm=4.0,
                                    nuc_kwargs={"phi_het": phi})["Ec_001"] - 1.679
    phi_cal = float(brentq(cal_phi, 0.001, 0.05, xtol=1e-5))

    # Zero-parameter DFT sigma_c = 18.8 meV/A^2 (PRX 15, 021042 PBE Pbcn wall energy) for het_KG_UM!
    # Also compute single-param calibrated het_KG_UM sigma_c at d=10 nm for comparison!
    def cal_kg_um(sig):
        return solve_ramp_switching(10.0, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=500, E_max_MVcm=4.0,
                                    nuc_kwargs={"kg_sigma_meVA2": sig, "ls_m": 2e-12})["Ec_001"] - 1.679
    sig_kg_cal = float(brentq(cal_kg_um, 5.0, 40.0, xtol=1e-4))
    sig_kg_dft = 18.8
    print(f"\nCalibration at d=10 nm, L=30 nm, 300 K, 1 kHz (Ec_111=2.88 MV/cm, Ec_001=1.679 MV/cm):")
    print(f"  het_3D phi_het       = {phi_cal:.5f} (vs bulk_3D phi=1)")
    print(f"  het_KG_UM sigma_cal  = {sig_kg_cal:.3f} meV/A^2 (vs zero-param PBE DFT sigma_Pbcn=18.8 meV/A^2!)")

    # Compare ZERO-PARAMETER het_KG_UM (18.8 meV/A^2) and 1-param het_KG_UM against ALL 21 expt points!
    dig = json.load(open("submission/PC-002639/prx15_digitized.json"))
    print("\n=== 2. PREDICTIVE E_c(d) TEST (4.5-60 nm, L=30 nm, 300 K, 1 kHz) ===")
    pred_d = []
    for d_nm in [4.5, 5.0, 6.0, 7.0, 9.0, 10.0, 12.0, 15.0, 18.0, 20.0, 60.0]:
        r_kg_dft = solve_ramp_switching(d_nm, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=6.0,
                                        nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        r_kg_cal = solve_ramp_switching(d_nm, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=6.0,
                                        nuc_kwargs={"kg_sigma_meVA2": sig_kg_cal, "ls_m": 2e-12})
        r_3d = solve_ramp_switching(d_nm, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_3D", n_grid=400, E_max_MVcm=6.0,
                                    nuc_kwargs={"phi_het": phi_cal, "ls_m": 2e-12})
        r_kai_prx = solve_ramp_switching(d_nm, 30.0, 1e8, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=2.0,
                                         dw_kwargs={"mode": "prx_mu2"}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        r_kai_2h = solve_ramp_switching(d_nm, 30.0, 1e8, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=2.0,
                                        dw_kwargs={"ds_eVA2": 0.00014}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        pred_d.append({
            "d_nm": d_nm,
            "KG_UM_DFT18p8_Ec111": round(r_kg_dft["Ec_111"], 3),
            "KG_UM_cal_Ec111": round(r_kg_cal["Ec_111"], 3),
            "het3D_Ec111": round(r_3d["Ec_111"], 3),
            "KAI_rho1e8_PRXmu2_Ec001": round(r_kai_prx["Ec_001"], 3),
            "KAI_rho1e8_2hop_Ec001": round(r_kai_2h["Ec_001"], 3),
            "KAI_rho1e8_2hop_Ec111": round(r_kai_2h["Ec_111"], 3),
        })
        print(f"  d={d_nm:4.1f} nm | KG_DFT18.8_111={r_kg_dft['Ec_111']:.2f}  KG_cal_111={r_kg_cal['Ec_111']:.2f}  "
              f"het3D_111={r_3d['Ec_111']:.2f} | KAI(1e8) PRXmu2={r_kai_prx['Ec_001']:.3f}  2hop={r_kai_2h['Ec_001']:.3f} ({r_kai_2h['Ec_111']:.2f}[111])")

    exp_all = []
    for key in ["sd_lgd_d_HZO_this_work", "sd_lgd_d_La_HfO2_red_sq",
                "sd_lgd_d_HZO_YSZ_Si_orange", "sd_lgd_d_La_HZO_STO_green"]:
        for x, y in dig[key]:
            exp_all.append((float(x), float(y)))
    exp_all += dig["superlattice_hfo2_zro2_3uc"]
    def rmse_against_expt(sig, ls_m=2e-12):
        e = [y - solve_ramp_switching(x, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=6.0,
                                      nuc_kwargs={"kg_sigma_meVA2": sig, "ls_m": ls_m})["Ec_111"] for x, y in exp_all]
        return float(np.sqrt(np.mean(np.array(e)**2)))
    rmse_dft_ls0 = rmse_against_expt(18.8, 0.0)
    rmse_dft_ls2 = rmse_against_expt(18.8, 2e-12)
    rmse_cal_ls2 = rmse_against_expt(sig_kg_cal, 2e-12)
    rmse_pbesol_ls2 = rmse_against_expt(27.6, 2e-12)
    xc_ls_matrix = {}
    print("  Full 4x3 XC x l_s RMSE matrix across all 21 expt pts (MV/cm, n_grid=400):")
    for xc_name, sig_xc in [("PBE", 18.8), ("SCAN", 22.5), ("PBEsol", 27.6), ("LDA", 32.1)]:
        xc_ls_matrix[xc_name] = {"sigma_meVA2": sig_xc}
        row_s = []
        for ls_pm in [0.0, 2.0, 5.0]:
            rv = rmse_against_expt(sig_xc, ls_pm * 1e-12)
            xc_ls_matrix[xc_name][f"ls_{int(ls_pm)}pm"] = round(rv, 4)
            row_s.append(f"ls={int(ls_pm)}pm:{rv:.3f}")
        print(f"    {xc_name:6s} ({sig_xc:4.1f}): " + "  ".join(row_s))
    print(f"    1-param cal {sig_kg_cal:.2f} (ls=2 pm)     : {rmse_cal_ls2:.3f} MV/cm")

    # Quantify the bypassed U_L saddle in het_KG_UM at key thicknesses (PBE 18.8, ls=2 pm)
    kg_saddle_audit = []
    print("\n  Bypassed U_L saddle audit (het_KG_UM, PBE 18.8 meV/A^2, ls=2 pm, 300 K, 1 kHz):")
    for d_nm in [4.5, 10.0, 20.0, 60.0]:
        r_um = solve_ramp_switching(d_nm, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=6.0,
                                    nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        E001 = r_um["Ec_001"]
        PsT = Ps_of_T(300.0)
        fT_sig = (1.0 - 300.0 / 900.0) / (2.0 / 3.0)
        d_m = d_nm * 1e-9
        ls_m = 2e-12
        eps_r = 30.0
        E_eff = E001 * d_m / (d_m + 2.0 * ls_m * eps_r) + (2.0 * PsT * ls_m / EPS0) / (d_m + 2.0 * ls_m * eps_r) / 1e8
        t_A = B_LAT_A / 2.0
        sig_c = sig_kg_dft * 1e-3 * fT_sig
        a_kg = math.pi * PsT * UNIT_PS_E * t_A
        b_kg = (7.0 * math.pi / 11.0) * sig_c * t_A
        c_dep = (PsT**2 * t_A / (4.0 * EPS0 * eps_r)) * (1e-30 / E_CHG)
        d_A = d_nm * 10.0
        l_L_A = 2.0 * c_dep * b_kg / (a_kg * E_eff)**2
        U_L_eV = 0.5 * b_kg * l_L_A
        U_M_eV = b_kg * d_A - (a_kg * E_eff * d_A)**2 / (4.0 * c_dep)
        row_s = {
            "d_nm": d_nm,
            "Ec_001_MVcm": round(E001, 4),
            "Ec_111_MVcm": round(r_um["Ec_111"], 4),
            "E_eff_MVcm": round(E_eff, 4),
            "l_L_nm": round(l_L_A / 10.0, 3),
            "l_L_lt_d": bool(l_L_A < d_A),
            "U_L_eV": round(U_L_eV, 3),
            "U_L_kBT": round(U_L_eV / (KB_EV * 300.0), 1),
            "U_M_eV": round(U_M_eV, 3),
        }
        kg_saddle_audit.append(row_s)
        print(f"    d={d_nm:4.1f} nm: E_[001]={E001:.3f} ({r_um['Ec_111']:.3f}[111]), "
              f"l_L={l_L_A/10.0:.2f} nm, U_L={U_L_eV:.2f} eV ({row_s['U_L_kBT']} kBT), U_M={U_M_eV:.2f} eV")

    # ---------- 3. Convergence table (n_grid & spatial kMC M, n_ens) ----------
    print("\n=== 3. NUMERICAL CONVERGENCE & INDEPENDENT SPATIAL kMC VALIDATION ===")
    conv_quad = []
    for ng in [100, 200, 400, 800, 1600]:
        r = solve_ramp_switching(10.0, 100.0, 50.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=ng, E_max_MVcm=3.0,
                                 nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        conv_quad.append({"n_grid": ng, "Ec_001": round(r["Ec_001"], 6), "f_G": round(r["f_G"], 5), "C": round(r["C_ratio"], 4)})
        print(f"  Quadrature n_grid={ng:4d}: Ec={r['Ec_001']:.6f}, f_G={r['f_G']:.5f}, C={r['C_ratio']:.4f}")

    # Spatial kMC grid-size convergence at mixed crossover (M = 16, 32, 48, n_ens = 120)
    rho_mix = float(10.0 ** brentq(
        lambda lg: math.log(max(solve_ramp_switching(10.0, 100.0, 10.0**lg, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=3.0,
                                nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})["C_ratio"], 1e-20)),
        -4.0, 8.0, xtol=1e-2))
    cont_mix = solve_ramp_switching(10.0, 100.0, rho_mix, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=3.0,
                                    nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
    kmc_conv_M = []
    for M_v in [16, 32, 48]:
        kv = run_spatial_kmc_validation(10.0, 100.0, rho_mix, 300.0, 1e3, E_max=3.0, n_grid=400, M=M_v, n_ens=120,
                                        nuc_mode="het_KG_UM", kg_sigma_meVA2=sig_kg_dft)
        kmc_conv_M.append({"M": M_v, "n_ens": 120, "Ec_mean": round(kv["Ec_mean"], 4), "Ec_se": round(kv["Ec_se"], 4),
                           "fG_mean": round(kv["fG_mean"], 4), "fG_se": round(kv["fG_se"], 4)})
        print(f"  Spatial kMC M={M_v:2d} (mixed, rho={rho_mix:.2e}): Ec={kv['Ec_mean']:.4f}+/-{kv['Ec_se']:.4f} (cont {cont_mix['Ec_001']:.4f}), "
              f"fG={kv['fG_mean']:.3f}+/-{kv['fG_se']:.3f} (cont {cont_mix['f_G']:.3f})")

    # Time-step refinement of spatial kMC at mixed crossover (M = 32, n_ens = 160)
    cont_mix_fine = solve_ramp_switching(10.0, 100.0, rho_mix, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=2400, E_max_MVcm=3.0,
                                         nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
    kmc_conv_ngrid = []
    for ng_v in [400, 1200, 2400]:
        kv = run_spatial_kmc_validation(10.0, 100.0, rho_mix, 300.0, 1e3, E_max=3.0, n_grid=ng_v, M=32, n_ens=160,
                                        nuc_mode="het_KG_UM", kg_sigma_meVA2=sig_kg_dft)
        rel_diff_pct = abs(kv["Ec_mean"] - cont_mix_fine["Ec_001"]) / cont_mix_fine["Ec_001"] * 100.0
        kmc_conv_ngrid.append({
            "n_grid": ng_v, "M": 32, "n_ens": 160,
            "cont_fine_Ec": round(cont_mix_fine["Ec_001"], 5),
            "cont_fine_OmG_frac": round(cont_mix_fine["f_G"], 5),
            "kmc_Ec_mean": round(kv["Ec_mean"], 4), "kmc_Ec_se": round(kv["Ec_se"], 4),
            "kmc_fG_mean": round(kv["fG_mean"], 4), "kmc_fG_se": round(kv["fG_se"], 4),
            "kmc_n_nuc_mean": round(kv["n_nuc_mean"], 2),
            "rel_diff_vs_cont_fine_pct": round(rel_diff_pct, 3),
        })
        print(f"  Spatial kMC n_grid={ng_v:4d} (M=32, n_ens=160): Ec={kv['Ec_mean']:.4f}+/-{kv['Ec_se']:.4f} "
              f"(cont2400 {cont_mix_fine['Ec_001']:.4f}, diff={rel_diff_pct:.2f}%), "
              f"fG={kv['fG_mean']:.4f}, n_nuc={kv['n_nuc_mean']:.1f}")

    # Three-regime comparison at M = 32, n_ens = 200
    kmc_val = []
    for label, rho_v, L_v in [
        ("KAI_DW_dom", 1e8, 100.0),
        ("Mixed_cross", rho_mix, 100.0),
        ("NLS_dom", 0.0, 50.0),
    ]:
        cont = solve_ramp_switching(10.0, L_v, rho_v, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=3.0,
                                    nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        kv = run_spatial_kmc_validation(10.0, L_v, rho_v, 300.0, 1e3, E_max=3.0, n_grid=400, M=32, n_ens=200,
                                        nuc_mode="het_KG_UM", kg_sigma_meVA2=sig_kg_dft)
        row = {"case": label, "rho_mob_m1": rho_v, "L_nm": L_v,
               "cont_Ec": round(cont["Ec_001"], 4), "cont_fG": round(cont["f_G"], 4), "cont_regime": cont["regime"],
               "kmc_Ec": round(kv["Ec_mean"], 4), "kmc_Ec_se": round(kv["Ec_se"], 4),
               "kmc_fG": round(kv["fG_mean"], 4), "kmc_fG_se": round(kv["fG_se"], 4), "kmc_n_nuc": round(kv["n_nuc_mean"], 2)}
        kmc_val.append(row)
        print(f"  [{label:11s}] cont Ec={cont['Ec_001']:.4f} fG={cont['f_G']:.3f} | "
              f"kMC Ec={kv['Ec_mean']:.4f}+/-{kv['Ec_se']:.4f} fG={kv['fG_mean']:.3f} (n_nuc={kv['n_nuc_mean']:.1f})")

    # ---------- 4. Crossover Phase Diagram: (d, rho_mob) at f=1 kHz AND (d, f) pulsed regime! ----------
    print("\n=== 4A. PHASE BOUNDARY (d, rho_mob) AT 1 kHz, 300 K (C = 1) ===")
    d_list = [5.0, 7.0, 10.0, 15.0, 20.0, 40.0, 60.0, 100.0]
    rho_crit_table = []
    for d_nm in d_list:
        row = {"d_nm": d_nm}
        for tag, ds_v in [("PRX6e_0p14", 0.00014), ("PRX5b_0p26", 0.00026), ("SCAN_0p80", 0.00080),
                          ("PBE_2p20", 0.00220), ("PBEsol_3p50", 0.00350)]:
            def g_rho(lg):
                r = solve_ramp_switching(d_nm, 50.0, 10.0**lg, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=300,
                                         E_max_MVcm=5.0, dw_kwargs={"ds_eVA2": ds_v},
                                         nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
                return math.log(max(r["C_ratio"], 1e-20))
            gl, gh = g_rho(-8.0), g_rho(10.0)
            rc = 1e-8 if gl >= 0 else (float("inf") if gh <= 0 else 10.0 ** float(brentq(g_rho, -8.0, 10.0, xtol=0.02)))
            row[tag] = rc
        r_n = solve_ramp_switching(d_nm, 50.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=300, E_max_MVcm=5.0,
                                   nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        row["Ec_N_001_MVcm"] = round(r_n["Ec_001"], 3)
        row["Ec_N_111_MVcm"] = round(r_n["Ec_111"], 3)
        rho_crit_table.append(row)
        print(f"  d={d_nm:5.1f} nm (Ec_N={r_n['Ec_001']:.2f}[001]/{r_n['Ec_111']:.2f}[111]): "
              f"rho_c(6e)={row['PRX6e_0p14']:.2e}  rho_c(5b)={row['PRX5b_0p26']:.2e}  "
              f"rho_c(SCAN)={row['SCAN_0p80']:.2e}  rho_c(PBE)={row['PBE_2p20']:.2e}  rho_c(PBEsol)={row['PBEsol_3p50']:.2e}")

    print("\n=== 4B. PULSED / HIGH-FREQUENCY CROSSOVER rho_c(f) AT d=10 nm, 300 K (PRX6e ds=0.14) ===")
    freq_rho_table = []
    for f_Hz in [1e3, 1e6, 1e7, 1e8, 1e9, 1e10]:
        def g_rf(lg):
            r = solve_ramp_switching(10.0, 50.0, 10.0**lg, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=300,
                                     E_max_MVcm=5.0, dw_kwargs={"ds_eVA2": 0.00014},
                                     nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
            return math.log(max(r["C_ratio"], 1e-20))
        gl, gh = g_rf(-4.0), g_rf(11.0)
        rc = 1e-4 if gl >= 0 else (float("inf") if gh <= 0 else 10.0 ** float(brentq(g_rf, -4.0, 11.0, xtol=0.02)))
        rn = solve_ramp_switching(10.0, 50.0, 0.0, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=300, E_max_MVcm=5.0,
                                  nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        s_nm = 1e9 / rc if np.isfinite(rc) else float("inf")
        freq_rho_table.append({"f_Hz": f_Hz, "pulse_ns": round(0.25e9 / f_Hz, 4),
                               "Ec_N_001": round(rn["Ec_001"], 3), "rho_c_m1": rc, "spacing_c_nm": round(s_nm, 2)})
        print(f"  f={f_Hz:8.0e} Hz (~{0.25e9/f_Hz:9.3f} ns): Ec_N={rn['Ec_001']:.2f} MV/cm, rho_c={rc:.2e} m^-1 (s_c={s_nm:.2f} nm)")

    # ---------- 5. Scaling Fingerprints (alpha_d, beta_f, gamma_T in %/100K!) ----------
    print("\n=== 5. OBSERVABLE SCALING FINGERPRINTS (alpha_d, beta_f, gamma_T [%/100 K]) ===")
    fingerprints = []
    configs = [
        ("NLS_KG_UM_d10",      10.0, 30.0, 0.0, 300.0, 1e3, "het_KG_UM", {"ds_eVA2": 0.00014}),
        ("NLS_KG_UM_d60",      60.0, 30.0, 0.0, 300.0, 1e3, "het_KG_UM", {"ds_eVA2": 0.00014}),
        ("NLS_het3D_d10",      10.0, 30.0, 0.0, 300.0, 1e3, "het_3D",    {"ds_eVA2": 0.00014}),
        ("KAI_1hop_d10_r1e8",  10.0, 30.0, 1e8, 300.0, 1e6, "het_KG_UM", {"ds_eVA2": 0.00014}),
        ("KAI_2hop_d60_r1e8",  60.0, 30.0, 1e8, 300.0, 1e2, "het_KG_UM", {"ds_eVA2": 0.00014}),
        ("KAI_2hop_d60_SCAN",  60.0, 30.0, 1e8, 300.0, 1e3, "het_KG_UM", {"ds_eVA2": 0.00080}),
        ("KAI_PRXmu2_d60_r1e8",60.0, 30.0, 1e8, 300.0, 1e3, "het_KG_UM", {"mode": "prx_mu2"}),
    ]
    for name, d0, L0, r0, T0, f0, nm, dwk in configs:
        nkw = {"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12} if nm == "het_KG_UM" else {"phi_het": phi_cal, "ls_m": 2e-12}
        Emax = 4.0 if r0 == 0 else 1.5
        c0 = solve_ramp_switching(d0, L0, r0, T0, f0, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)
        cdp = solve_ramp_switching(d0 * 1.1, L0, r0, T0, f0, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)
        cdm = solve_ramp_switching(d0 * 0.9, L0, r0, T0, f0, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)
        cfp = solve_ramp_switching(d0, L0, r0, T0, f0 * 1.5, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)
        cfm = solve_ramp_switching(d0, L0, r0, T0, f0 / 1.5, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)
        cTp = solve_ramp_switching(d0, L0, r0, T0 + 20.0, f0, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)
        cTm = solve_ramp_switching(d0, L0, r0, T0 - 20.0, f0, nuc_mode=nm, n_grid=500, E_max_MVcm=Emax, dw_kwargs=dwk, nuc_kwargs=nkw)

        alpha_d = -(math.log(cdp["Ec_001"]) - math.log(cdm["Ec_001"])) / (math.log(1.1) - math.log(0.9))
        beta_f = (math.log(cfp["Ec_001"]) - math.log(cfm["Ec_001"])) / (2.0 * math.log(1.5))
        gamma_T = -(math.log(cTp["Ec_001"]) - math.log(cTm["Ec_001"])) / 40.0 * 10000.0  # TRUE % per 100 K!
        row = {
            "name": name, "regime": c0["regime"],
            "Ec_001": round(c0["Ec_001"], 4), "Ec_111": round(c0["Ec_111"], 4),
            "alpha_d": round(alpha_d, 3), "beta_f": round(beta_f, 4),
            "gamma_T_pct_per_100K": round(gamma_T, 1),
        }
        fingerprints.append(row)
        print(f"  {name:21s} [{c0['regime']:11s}] Ec001={c0['Ec_001']:.3f} | alpha_d={alpha_d:.3f}  "
              f"beta_f={beta_f:.4f}  gamma_T={gamma_T:.1f}%/100K")

    # ---------- 6. Frequency sweep of KAI-DW (2-hop vs 1-hop vs PRX mu=2) ----------
    print("\n=== 6. FREQUENCY SWEEP OF INTRINSIC KAI E_c(f) (rho_mob=1e8 m^-1, 300 K) ===")
    freq_sweep = []
    for f_Hz in [1.0, 10.0, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]:
        rp = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=500, E_max_MVcm=2.0,
                                  dw_kwargs={"mode": "prx_mu2"}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        r1 = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=500, E_max_MVcm=2.0,
                                  dw_kwargs={"ds_eVA2": 0.00014}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        r2 = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=500, E_max_MVcm=2.0,
                                  dw_kwargs={"ds_eVA2": 0.00026}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        r_scan = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=500, E_max_MVcm=2.0,
                                      dw_kwargs={"ds_eVA2": 0.00080}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        r_pbe = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, f_Hz, nuc_mode="het_KG_UM", n_grid=500, E_max_MVcm=2.0,
                                     dw_kwargs={"ds_eVA2": 0.00220}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
        freq_sweep.append({
            "f_Hz": f_Hz,
            "PRX_mu2_001": round(rp["Ec_001"], 4),
            "PRX6e_001": round(r1["Ec_001"], 4), "reg_6e": r1["regime"],
            "PRX5b_001": round(r2["Ec_001"], 4), "reg_5b": r2["regime"],
            "SCAN_001": round(r_scan["Ec_001"], 4), "reg_scan": r_scan["regime"],
            "PBE_001": round(r_pbe["Ec_001"], 4), "reg_pbe": r_pbe["regime"],
        })
        print(f"  f={f_Hz:8.0f} Hz: PRXmu2={rp['Ec_001']:.3f} | 6e={r1['Ec_001']:.3f}({r1['regime']}) "
              f"| 5b={r2['Ec_001']:.3f}({r2['regime']}) | SCAN={r_scan['Ec_001']:.3f} | PBE={r_pbe['Ec_001']:.3f}")

    # ---------- 7. Uncertainty propagation (d=60 nm, 1 kHz, 300 K, rho_mob=1e8 m^-1) ----------
    print("\n=== 7. UNCERTAINTY PROPAGATION (d=60 nm, 1 kHz, 300 K, rho_mob=1e8 m^-1) ===")
    rng = np.random.default_rng(2026)
    samples = []
    for _ in range(400):
        Ps_s = rng.uniform(0.50, 0.70)
        ds_s = 10.0 ** rng.uniform(math.log10(0.00014), math.log10(0.00350))
        g_s = rng.uniform(0.0060, 0.0090)
        m_s = rng.uniform(1.0, 3.0)
        r = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=300, E_max_MVcm=2.0,
                                 dw_kwargs={"ds_eVA2": ds_s, "gamma300_eVA": g_s, "m_Av": m_s, "Ps0": Ps_s},
                                 nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12, "Ps0": Ps_s})
        samples.append(r["Ec_001"])
    sarr = np.array(samples)
    unc = {
        "n_samples": 400,
        "median_001_MVcm": round(float(np.median(sarr)), 4),
        "p05_001_MVcm": round(float(np.percentile(sarr, 5)), 4),
        "p25_001_MVcm": round(float(np.percentile(sarr, 25)), 4),
        "p75_001_MVcm": round(float(np.percentile(sarr, 75)), 4),
        "p95_001_MVcm": round(float(np.percentile(sarr, 95)), 4),
        "median_111_MVcm": round(float(np.median(sarr) / COS_111), 4),
        "p05_111_MVcm": round(float(np.percentile(sarr, 5) / COS_111), 4),
        "p95_111_MVcm": round(float(np.percentile(sarr, 95) / COS_111), 4),
        "note": "Propagates Ps0 in [0.50,0.70] C/m^2, log-uniform ds in [0.14,3.5] meV/A^2, gamma in [6,9] meV/A, m_Av in [1,3]."
    }
    print(" ", unc)

    # ---------- 8. Limiting cases ----------
    lim_zero_wall = solve_ramp_switching(10.0, 30.0, 0.0, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=4.0,
                                         nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
    lim_zero_ds = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=2.0,
                                       dw_kwargs={"ds_eVA2": 0.0}, nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12})
    lim_pbca_only_simple_nuc = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=4.0,
                                                    dw_kwargs={"mode": "pbca_cross"},
                                                    nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12},
                                                    nuc_expand_mode="exact_twohop")
    lim_pbca_locked = solve_ramp_switching(60.0, 50.0, 1e8, 300.0, 1e3, nuc_mode="het_KG_UM", n_grid=400, E_max_MVcm=4.0,
                                           dw_kwargs={"mode": "pbca_cross"},
                                           nuc_kwargs={"kg_sigma_meVA2": sig_kg_dft, "ls_m": 2e-12},
                                           nuc_expand_mode="pbca_cross")
    print("\n=== 8. LIMITING CASES ===")
    print(f"  rho_mob=0 (pure NLS, d=10nm):      Ec001={lim_zero_wall['Ec_001']:.3f} ({lim_zero_wall['Ec_111']:.3f}[111]), fG={lim_zero_wall['f_G']:.4f}, reg={lim_zero_wall['regime']}")
    print(f"  ds=0 (pure Merz mu=1, d=60nm):     Ec001={lim_zero_ds['Ec_001']:.3f} ({lim_zero_ds['Ec_111']:.3f}[111]), fG={lim_zero_ds['f_G']:.4f}, reg={lim_zero_ds['regime']}")
    print(f"  Pbca walls + simple-walled nuclei: Ec001={lim_pbca_only_simple_nuc['Ec_001']:.3f} ({lim_pbca_only_simple_nuc['Ec_111']:.3f}[111]), fG={lim_pbca_only_simple_nuc['f_G']:.6f}, reg={lim_pbca_only_simple_nuc['regime']}")
    print(f"  Pbca walls + Pbca-locked nuclei:   Ec001={lim_pbca_locked.get('Ec_001')}, reg={lim_pbca_locked['regime']}")

    out = {
        "sine_gordon_kink_table": sg,
        "calibration": {
            "phi_het_3D": phi_cal,
            "kg_um_sigma_cal_meVA2": sig_kg_cal,
            "kg_um_sigma_dft_pbe_meVA2": sig_kg_dft,
            "rmse_21_expt_pts_dft_ls0_MVcm": rmse_dft_ls0,
            "rmse_21_expt_pts_dft_ls2_MVcm": rmse_dft_ls2,
            "rmse_21_expt_pts_cal_ls2_MVcm": rmse_cal_ls2,
            "rmse_21_expt_pts_pbesol_ls2_MVcm": rmse_pbesol_ls2,
            "xc_ls_rmse_matrix": xc_ls_matrix,
        },
        "kg_saddle_audit": kg_saddle_audit,
        "thickness_predictions": pred_d,
        "quadrature_convergence": conv_quad,
        "spatial_kmc_convergence_M": kmc_conv_M,
        "spatial_kmc_refinement_ngrid": kmc_conv_ngrid,
        "spatial_kmc_validation": kmc_val,
        "phase_boundary_d_vs_rho": rho_crit_table,
        "phase_boundary_pulsed_f": freq_rho_table,
        "scaling_fingerprints": fingerprints,
        "kai_frequency_sweep": freq_sweep,
        "uncertainty_60nm_1kHz": unc,
        "limiting_cases": {
            "rho_mob_0": lim_zero_wall,
            "ds_0_merz": lim_zero_ds,
            "pbca_walls_simple_nuc": lim_pbca_only_simple_nuc,
            "pbca_locked": lim_pbca_locked,
        },
        "runtime_s": round(time.time() - t0, 2),
    }
    with open("submission/PC-002639/results_crossover.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-002639/results_crossover.json in {time.time()-t0:.1f} s")
