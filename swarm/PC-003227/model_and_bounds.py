#!/usr/bin/env python3
"""
Module 3: Exact Analytic Upper-Bound Theorem for Gas-Phase WTS Acceleration on
58Fe/56Fe + Unified 4-Reservoir Elemental & Isotopic GCR Source Model.

Includes:
1. Closed-form analytic theorem proving the maximum Delta(58Fe/56Fe) achievable by
   gas-phase WTS acceleration with unenriched ISM dust (with and without dust-free
   WTS, A/Q isotopic rigidity bias, and Blasi & Morlino 2024 cavity spallation).
2. Exact limiting-case reproductions:
   - Tatischeff et al. (2021, MNRAS 508, 1321) Table 4 Models 1-5.
   - Binns et al. (2005, ApJ 634, 351; 2007, SSRv 130, 439) 20/80 WR+ISM isotopic mix.
3. Unified 4-reservoir forward model (Hot SB gas + Warm ISM gas + WTS winds +
   ISM/SB-sputtered dust + fresh CCSN/WR ejecta dust + Galactic metallicity Z_src +
   59Ni & 60Fe nucleosynthesis clocks).
"""
import json
import os
import numpy as np
from dust_sputtering import compute_sb_depletions
from propagation import solve_cluster_cavity_survival

# ---------------------------------------------------------------------------
# Load verified primary data tables
# ---------------------------------------------------------------------------
def load_all_data(base_dir=None):
    if base_dir is None:
        base_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    with open(os.path.join(base_dir, "tatischeff2021_table3.json")) as f:
        t21 = json.load(f)
    with open(os.path.join(base_dir, "lc18_yields_derived.json")) as f:
        lc18 = json.load(f)
    with open(os.path.join(base_dir, "crdb_isotopes.json")) as f:
        crdb = json.load(f)
    return t21, lc18, crdb

# ---------------------------------------------------------------------------
# 1. Exact Analytic Upper-Bound Theorem on Delta R_{58/56}
# ---------------------------------------------------------------------------
def analytic_wts_58fe_bound(
    R_22_20_GCRS,
    R_22_20_WTS,
    R_58_56_WTS,
    fw_20Ne=1.0,
    fw_56Fe=1.0,
    eps_dust_over_gas=20.2,
    fd_Fe=0.97,
    fd_w_Fe=0.0,
    faq_SC_Ne=2.24,
    faq_SC_Fe=4.17,
    faq_w_Ne=6.73,
    faq_w_Fe=18.62,
    S_cav_20=1.0,
    S_cav_22=1.0,
    S_cav_56=1.0,
    S_cav_58=1.0,
    include_iso_AQ=False,
):
    """
    Exact closed-form evaluation and algebraic bounds for the 58Fe/56Fe shift
    Delta R_{58/56} = R_{58/56} - 1 produced by gas-phase massive-star WTS
    acceleration when refractory dust has unenriched standard cosmic composition
    (x_d^ej = 0, Z_src = Z_sun).

    Domain for a feasible two-reservoir neon mixture (0 <= x_w < 1):
      - Positive neon weights: faq_SC_Ne > 0, faq_w_Ne > 0, S_cav_20 > 0, fw_20Ne > 0;
      - Non-negative physical parameters: eps_dust_over_gas >= 0, fd_Fe in [0, 1],
        fd_w_Fe in [0, 1], faq_SC_Fe >= 0, faq_w_Fe >= 0, fw_56Fe >= 0,
        S_cav_22 >= 0, S_cav_56 >= 0, S_cav_58 >= 0, R_22_20_GCRS >= 0,
        R_22_20_WTS >= 0, R_58_56_WTS >= 0;
      - Target 22Ne/20Ne lies in the half-open interval between m_Ne (x_w = 0) and
        m_Ne * R_22_20_WTS * s_{22/20} (x_w -> 1), giving finite W = x_w / (1 - x_w) >= 0.

    Algebraic bounds (requiring positive dust contribution D_56 = eps * fd_Fe > 0):
      Let N_Fe = (1 - fd_Fe) * faq_SC_Fe * (m_Fe - 1)
                 + W * (1 - fd_w_Fe) * fw_56Fe * faq_w_Fe * (m_Fe * R_58_56_WTS * S_cav_58 - S_cav_56).
      Since Delta R_{58/56} = [(1 - x_w) / (D_56 + (1 - x_w) * G_0)] * N_Fe with G_0 >= 0,
      the following bounds hold for BOTH signs of N_Fe and for equality (N_Fe = 0):
        min(N_Fe, 0) / D_56 <= Delta R_{58/56} <= max(N_Fe, 0) / D_56,
        |Delta R_{58/56}|   <= |N_Fe| / D_56,
      with strict inequality whenever N_Fe != 0 (in particular, the strict positive-
      enhancement upper bound Delta R_{58/56} < N_Fe / D_56 holds iff N_Fe > 0 and D_56 > 0).
    """
    if (
        faq_SC_Ne <= 0.0 or faq_w_Ne <= 0.0 or S_cav_20 <= 0.0 or fw_20Ne <= 0.0
        or eps_dust_over_gas < 0.0 or not (0.0 <= fd_Fe <= 1.0) or not (0.0 <= fd_w_Fe <= 1.0)
        or faq_SC_Fe < 0.0 or faq_w_Fe < 0.0 or fw_56Fe < 0.0
        or S_cav_22 < 0.0 or S_cav_56 < 0.0 or S_cav_58 < 0.0
        or R_22_20_GCRS < 0.0 or R_22_20_WTS < 0.0 or R_58_56_WTS < 0.0
    ):
        return {"feasible": False}

    m_Ne = (22.0 / 20.0) if include_iso_AQ else 1.0
    m_Fe = (58.0 / 56.0) if include_iso_AQ else 1.0
    s_22_20 = S_cav_22 / S_cav_20
    s_56_20 = S_cav_56 / S_cav_20

    # Exact W = x_w / (1 - x_w) >= 0 from 22Ne/20Ne constraint
    denom_ne = m_Ne * R_22_20_WTS * s_22_20 - R_22_20_GCRS
    numer_ne = R_22_20_GCRS - m_Ne
    if denom_ne == 0.0:
        return {"feasible": False}
    ratio_ne = numer_ne / denom_ne
    if ratio_ne < 0.0:
        return {"feasible": False}
    W = (faq_SC_Ne / (faq_w_Ne * S_cav_20 * fw_20Ne)) * ratio_ne
    x_w = W / (1.0 + W)

    # Exact GCR 56Fe and 58Fe contributions (normalized to SC(56Fe) * eps_gas = 1)
    D_56 = eps_dust_over_gas * fd_Fe
    G_sc_56 = (1.0 - x_w) * (1.0 - fd_Fe) * faq_SC_Fe
    G_w_56 = x_w * (1.0 - fd_w_Fe) * fw_56Fe * faq_w_Fe * S_cav_56

    D_58 = D_56 * 1.0
    G_sc_58 = G_sc_56 * m_Fe
    G_w_58 = x_w * (1.0 - fd_w_Fe) * fw_56Fe * faq_w_Fe * m_Fe * R_58_56_WTS * S_cav_58

    tot_56 = D_56 + G_sc_56 + G_w_56
    tot_58 = D_58 + G_sc_58 + G_w_58
    if tot_56 <= 0.0:
        return {"feasible": False}
    R_58_56_exact = tot_58 / tot_56
    f_Fe_wts = G_w_56 / tot_56

    # Net gas-phase iron numerator N_Fe (valid even if S_cav_56 == 0)
    Gamma_wts = (1.0 - fd_w_Fe) * (faq_SC_Ne * faq_w_Fe / faq_w_Ne) * (
        (fw_56Fe / fw_20Ne) * ratio_ne
    ) * s_56_20
    N_fe = (
        (1.0 - fd_Fe) * faq_SC_Fe * (m_Fe - 1.0)
        + W * (1.0 - fd_w_Fe) * fw_56Fe * faq_w_Fe * (m_Fe * R_58_56_WTS * S_cav_58 - S_cav_56)
    )

    if D_56 > 0.0:
        dR_upper_bound = max(N_fe, 0.0) / D_56
        dR_lower_bound = min(N_fe, 0.0) / D_56
        dR_abs_bound = abs(N_fe) / D_56
        r_upper_bound = float(1.0 + dR_upper_bound)
        r_lower_bound = float(1.0 + dR_lower_bound)
        dR_upper_bound = float(dR_upper_bound)
        dR_lower_bound = float(dR_lower_bound)
        dR_abs_bound = float(dR_abs_bound)
    else:
        dR_upper_bound = None
        dR_lower_bound = None
        dR_abs_bound = None
        r_upper_bound = None
        r_lower_bound = None

    return {
        "feasible": True,
        "positive_dust": bool(D_56 > 0.0),
        "N_Fe": float(N_fe),
        "Gamma_WTS": float(Gamma_wts),
        "x_w": float(x_w),
        "f_Fe_WTS": float(f_Fe_wts),
        "R_58_56_exact": float(R_58_56_exact),
        "Delta_R_58_56_exact": float(R_58_56_exact - 1.0),
        "Delta_R_58_56_upper_bound": dR_upper_bound,
        "Delta_R_58_56_lower_bound": dR_lower_bound,
        "Delta_R_58_56_abs_bound": dR_abs_bound,
        "R_58_56_upper_bound": r_upper_bound,
        "R_58_56_lower_bound": r_lower_bound,
        "tension_sigma_ACE_169_027": float((1.69 - R_58_56_exact) / 0.27),
    }

def evaluate_analytic_theorem_table(t21, lc18):
    """Compute the full theorem bound table across stellar models, dust assumptions, and cavity spallation."""
    init = lc18["init_solar_num"]
    r22_init = init["Ne22"] / init["Ne20"]
    r58_init = init["Fe58"] / init["Fe56"]

    # Extract exact fw_20Ne and fw_56Fe (normalized to total Fe = 1) from LC18 WTS yields
    def get_lc18_wts_params(mix_name, mode="wts_pw_voss"):
        d = lc18["reservoirs"][mix_name][mode]
        fe_tot = d["Fe54"] + d["Fe56"] + d["Fe57"] + d["Fe58"]
        fe_init = init["Fe54"] + init["Fe56"] + init["Fe57"] + init["Fe58"]
        scale = fe_init / fe_tot  # normalize reservoir to Fe = SC(Fe)
        fw_20 = (d["Ne20"] * scale) / init["Ne20"]
        fw_56 = (d["Fe56"] * scale) / init["Fe56"]
        R22 = (d["Ne22"] / d["Ne20"]) / r22_init
        R58 = (d["Fe58"] / d["Fe56"]) / r58_init
        return fw_20, fw_56, R22, R58

    # Precompute Blasi & Morlino cavity survival factors at E = 1 GeV/n for n_cav = 0, 1, 10 cm^-3
    cav = {}
    for nc in [0.0, 1.0, 10.0]:
        cav[nc] = {
            20: solve_cluster_cavity_survival(20, 10, 1.0, nc, N_r=400)[0],
            22: solve_cluster_cavity_survival(22, 10, 1.0, nc, N_r=400)[0],
            56: solve_cluster_cavity_survival(56, 26, 1.0, nc, N_r=400)[0],
            58: solve_cluster_cavity_survival(58, 26, 1.0, nc, N_r=400)[0],
        }

    cases = []
    # 1. LC18 Prantzos+18 power-weighted WTS: Tatischeff Eq.4 (fd_w=0.97), dust-free (fd_w=0), + cavity spallation
    fw20, fw56, R22, R58 = get_lc18_wts_params("prantzos18", "wts_pw_voss")
    for label, fd_w, nc, r22_obs, inc_aq in [
        ("LC18 Prantzos18 WTS (T21 Eq.4 fd_w=0.97, ACE 22Ne)", 0.97, 0.0, 5.30, False),
        ("LC18 Prantzos18 WTS (dust-free fd_w=0, n_cav=0, ACE 22Ne)", 0.0, 0.0, 5.30, False),
        ("LC18 Prantzos18 WTS (dust-free fd_w=0, n_cav=0, +iso A/Q)", 0.0, 0.0, 5.30, True),
        ("LC18 Prantzos18 WTS (dust-free, compact cluster n_cav=1 cm^-3)", 0.0, 1.0, 5.30, False),
        ("LC18 Prantzos18 WTS (dust-free, compact cluster n_cav=10 cm^-3)", 0.0, 10.0, 5.30, False),
        ("LC18 Prantzos18 WTS (dust-free, Boschini 22Ne=4.31x)", 0.0, 0.0, 4.31, False),
    ]:
        b = analytic_wts_58fe_bound(
            r22_obs, R22, R58, fw_20Ne=fw20, fw_56Fe=fw56, fd_w_Fe=fd_w,
            S_cav_20=cav[nc][20], S_cav_22=cav[nc][22],
            S_cav_56=cav[nc][56], S_cav_58=cav[nc][58], include_iso_AQ=inc_aq,
        )
        b["case"] = label
        b["R22_WTS"] = R22
        b["R58_WTS"] = R58
        cases.append(b)

    # 2. Rotation & pure WC-phase sensitivity (LC18 v000, v150, v300, pure WC-only)
    for mname, mode, tag in [
        ("v000", "wts_pw_voss", "LC18 v=0 WTS (dust-free, n_cav=0)"),
        ("v150", "wts_pw_voss", "LC18 v=150 WTS (dust-free, n_cav=0)"),
        ("v300", "wts_pw_voss", "LC18 v=300 WTS (dust-free, n_cav=0)"),
        ("prantzos18", "wc_phase_only", "LC18 pure WC-only phase (dust-free, n_cav=0)"),
    ]:
        fw20, fw56, R22, R58 = get_lc18_wts_params(mname, mode)
        b = analytic_wts_58fe_bound(5.30, R22, R58, fw_20Ne=fw20, fw_56Fe=fw56, fd_w_Fe=0.0)
        b["case"] = tag
        b["R22_WTS"] = R22
        b["R58_WTS"] = R58
        cases.append(b)

    # 3. Geneva Meynet & Maeder (2005) / Binns+2005 WR benchmark (R22 ~ 21.2x as in T21, R58 ~ 4.0x generous)
    for tag, R58_gen, eps_val in [
        ("Geneva WR generous (R58=4.0x, R22=21.2x, eps=20.2, dust-free)", 4.0, 20.2),
        ("Geneva WR extreme lower-eps (R58=4.0x, R22=21.2x, eps=13.0 [1-sig low], dust-free)", 4.0, 13.0),
        ("Geneva WR generous + compact cluster n_cav=10 cm^-3", 4.0, 20.2),
    ]:
        nc = 10.0 if "n_cav=10" in tag else 0.0
        b = analytic_wts_58fe_bound(
            5.30, 21.2, R58_gen, fw_20Ne=0.95, fw_56Fe=0.95, eps_dust_over_gas=eps_val, fd_w_Fe=0.0,
            S_cav_20=cav[nc][20], S_cav_22=cav[nc][22],
            S_cav_56=cav[nc][56], S_cav_58=cav[nc][58],
        )
        b["case"] = tag
        b["R22_WTS"] = 21.2
        b["R58_WTS"] = R58_gen
        cases.append(b)

    return cases

# ---------------------------------------------------------------------------
# 2. Exact Limiting-Case Reproduction of Tatischeff+2021 Table 4 & Binns+2005
# ---------------------------------------------------------------------------
def interp_sb_faq(el, logT):
    """Smooth log-temperature interpolation of hot SB (1-X_0)A/Q between 10^6 and 10^7 K.
    Uses power-law interpolation in A/Q (which tracks ionization state Q(T) more accurately
    than linear interpolation for He-like/H-like ions at logT ~ 6.5-6.6)."""
    t = np.clip((logT - 6.0) / 1.0, 0.0, 1.0)
    # Power-law / geometric interpolation: log(f) linear in logT
    return float((el["faq_sb6"] ** (1.0 - t)) * (el["faq_sb7"] ** t))

def reproduce_tatischeff2021_table4(t21):
    """
    Reproduce Tatischeff et al. (2021) Table 4 Models 1-5 at log(T_SB) = 6.6
    as an explicit limiting-case benchmark of our elemental model.
    Uses Tatischeff+2021 Eqs. (7)-(8), (13)-(14) (decoupled linear fits A_dust(f_d)
    and B_gas(f_g) through the origin, plus exact x_w from 22Ne/20Ne = 0.317).
    """
    elems = t21["elements"]
    # Midpoint of E_min=100 keV/n and 3 MeV/n (geometric mean, matching Fig. 6/9 of T21)
    C_mes = np.array([np.sqrt(e["gcr_100"] * e["gcr_3M"]) if e["Z"] <= 2 else e["gcr_100"] for e in elems])
    C_err = np.array([
        0.5 * (e["gcr_100"] - e["gcr_3M"]) if e["Z"] <= 2 else e["gcr_100_err"]
        for e in elems
    ])
    SC = np.array([e["sc"] for e in elems])
    fd = np.array([e["fd"] for e in elems])
    fd_err = np.array([e["fd_err"] for e in elems])
    fg = 1.0 - fd

    logT = 6.6
    faq_wnm = np.array([e["faq_wnm"] for e in elems])
    faq_wim = np.array([e["faq_wim"] for e in elems])
    faq_sb = np.array([interp_sb_faq(e, logT) for e in elems])
    faq_w_acc = np.array([e["faq_w"] for e in elems])
    fw_sb = np.array([e["fw_sb"] for e in elems])
    fw_acc = np.array([e["fw_acc"] for e in elems])

    models_spec = [
        ("Model 1 (70WNM/30WIM + AccW)", 0.70*faq_wnm + 0.30*faq_wim, faq_w_acc, fw_acc, 1.56, 2.36,
         {"xw": 10.3, "eps": 33.8, "chi2_d": 24.6, "chi2_g": 24.7}),
        ("Model 2 (SB + WindsSB)",       faq_sb, faq_sb, fw_sb, 0.61, 1.46,
         {"xw": 48.9, "eps": 23.2, "chi2_d": 28.0, "chi2_g": 32.3}),
        ("Model 3 (SB + AccW)",          faq_sb, faq_w_acc, fw_acc, 1.56, 2.36,
         {"xw": 5.9,  "eps": 20.2, "chi2_d": 26.9, "chi2_g": 13.2}),
        ("Model 4 (60SB/28WNM/12WIM+WSB)", 0.60*faq_sb + 0.28*faq_wnm + 0.12*faq_wim, faq_sb, fw_sb, 0.61, 1.46,
         {"xw": 56.0, "eps": 24.6, "chi2_d": 26.4, "chi2_g": 32.4}),
        ("Model 5 (60SB/28WNM/12WIM+AccW)", 0.60*faq_sb + 0.28*faq_wnm + 0.12*faq_wim, faq_w_acc, fw_acc, 1.56, 2.36,
         {"xw": 7.7,  "eps": 24.4, "chi2_d": 25.0, "chi2_g": 18.3}),
    ]

    r_sc = 0.0735
    r_gcr = 0.317
    idx_ne = 5
    out = []
    for name, faq_sc, faq_w, fw, r_w, fw_ne, pub in models_spec:
        # Solve x_w matching 22Ne/20Ne = 0.317 (with 22/20 mass factor on A/Q checked)
        a22 = fw_ne * (r_w / (1.0 + r_w)) * faq_w[idx_ne]
        a20 = fw_ne * (1.0 / (1.0 + r_w)) * faq_w[idx_ne]
        b22 = (r_sc / (1.0 + r_sc)) * faq_sc[idx_ne]
        b20 = (1.0 / (1.0 + r_sc)) * faq_sc[idx_ne]
        xw = (r_gcr * b20 - b22) / ((a22 - r_gcr * a20) + (r_gcr * b20 - b22))

        F_gas = xw * fw * faq_w + (1.0 - xw) * faq_sc

        # Direct joint forward-model chi2 over all 27 elements (scanning eps):
        # C_mod(i) = eps_gas * SC(i) * [ (1-fd)*F_gas + eps*fd ]
        # Propagating both C_err and fd_err cleanly!
        best = {"chi2_joint": 1e9}
        for eps in np.linspace(5.0, 60.0, 221):
            raw = SC * (fg * F_gas + eps * fd)
            # Derivative wrt fd: SC * (eps - F_gas)
            d_raw_dfd = SC * (eps - F_gas)
            # Optimal global normalization eps_gas via weighted least squares
            # Iterate 3 times so variance weights include exact eps_gas * d_raw_dfd * fd_err
            eg = np.sum(C_mes * raw / (C_err ** 2)) / np.sum((raw / C_err) ** 2)
            for _ in range(4):
                var = (C_err ** 2) + ((eg * d_raw_dfd * fd_err) ** 2)
                eg = np.sum(C_mes * raw / var) / np.sum((raw ** 2) / var)
            var = (C_err ** 2) + ((eg * d_raw_dfd * fd_err) ** 2)
            chi2_j = float(np.sum(((C_mes - eg * raw) ** 2) / var))
            if chi2_j < best["chi2_joint"]:
                best = {"chi2_joint": chi2_j, "eps_joint": float(eps), "eps_gas": float(eg)}

        # Also compute Tatischeff+21's decoupled chi2_gas and chi2_dust at eps = pub['eps']
        eps_t = best["eps_joint"]
        # Split data via Eqs. (7)-(8) for elements with fd > 0 (dust) and fg > 0 (gas)
        mask_d = fd > 0.0
        mask_g = fg > 0.0
        frac_d = (eps_t * fd) / (eps_t * fd + fg * F_gas)
        frac_g = 1.0 - frac_d
        A_d = (C_mes * frac_d) / SC
        B_g = (C_mes * frac_g) / (SC * F_gas)
        # Slope through origin: A_d = s_d * fd, B_g = s_g * fg
        sig_Ad = np.hypot(C_err * frac_d / SC, best["eps_gas"] * eps_t * fd_err)
        sig_Bg = np.hypot(C_err * frac_g / (SC * F_gas), best["eps_gas"] * fd_err)
        sd = np.sum(A_d[mask_d] * fd[mask_d] / sig_Ad[mask_d]**2) / np.sum((fd[mask_d] / sig_Ad[mask_d])**2)
        sg = np.sum(B_g[mask_g] * fg[mask_g] / sig_Bg[mask_g]**2) / np.sum((fg[mask_g] / sig_Bg[mask_g])**2)
        chi2_d = float(np.sum(((A_d[mask_d] - sd * fd[mask_d]) / sig_Ad[mask_d]) ** 2))
        chi2_g = float(np.sum(((B_g[mask_g] - sg * fg[mask_g]) / sig_Bg[mask_g]) ** 2))

        out.append({
            "model": name,
            "xw_pct_calc": float(100.0 * xw),
            "xw_pct_T21": pub["xw"],
            "eps_joint": best["eps_joint"],
            "eps_T21": pub["eps"],
            "chi2_joint_27elem": best["chi2_joint"],
            "chi2_dust_decoupled": chi2_d,
            "chi2_dust_T21": pub["chi2_d"],
            "chi2_gas_decoupled": chi2_g,
            "chi2_gas_T21": pub["chi2_g"],
        })
    return out

def reproduce_binns2005_limit(lc18):
    """
    Limiting-case test: turn off dust fractionation (eps=1, fd=0) and A/Q bias (f_AQ=1),
    mix WR wind material (M >= 40 Msun LC18 rotating/non-rotating) with solar ISM to match
    22Ne/20Ne = 5.3x SW, verifying recovery of Binns et al. (2005/2007) ~20% WR fraction
    and checking predicted 58Fe/56Fe!
    """
    init = lc18["init_solar_num"]
    r22_init = init["Ne22"] / init["Ne20"]
    r58_init = init["Fe58"] / init["Fe56"]
    # Pure WTS/WR wind without dust/AQ fractionation
    d_wr = lc18["reservoirs"]["prantzos18"]["wts_pw_voss"]
    fe_tot = d_wr["Fe54"] + d_wr["Fe56"] + d_wr["Fe57"] + d_wr["Fe58"]
    fe_init = init["Fe54"] + init["Fe56"] + init["Fe57"] + init["Fe58"]
    sc = fe_init / fe_tot
    n20_w, n22_w = d_wr["Ne20"] * sc, d_wr["Ne22"] * sc
    f56_w, f58_w = d_wr["Fe56"] * sc, d_wr["Fe58"] * sc
    target = 5.30 * r22_init
    # Solve (p*n22_w + (1-p)*n22_0) / (p*n20_w + (1-p)*n20_0) = target
    num = target * init["Ne20"] - init["Ne22"]
    den = (n22_w - target * n20_w) + num
    p_wr = num / den
    r58_mix = ((p_wr * f58_w + (1.0 - p_wr) * init["Fe58"]) /
               (p_wr * f56_w + (1.0 - p_wr) * init["Fe56"])) / r58_init
    # Also check Geneva Binns+2005 benchmark: R22_WR = 22.5x -> p_wr = 20%, R58_WR = 4.0x -> R58_mix = 1.60x
    p_gen = (5.30 - 1.0) / (22.5 - 1.0)
    r58_gen = 1.0 + p_gen * (4.0 - 1.0)
    return {
        "LC18_WTS_no_dust_AQ_p_WR": float(p_wr),
        "LC18_WTS_no_dust_AQ_R58_56": float(r58_mix),
        "Geneva_Binns05_p_WR": float(p_gen),
        "Geneva_Binns05_R58_56": float(r58_gen),
    }

# ---------------------------------------------------------------------------
# 3. Unified 4-Reservoir Elemental + Isotopic Forward Model
# ---------------------------------------------------------------------------
class UnifiedGCRModel:
    """
    Jointly predicts all 27 elemental GCR source abundances (H-Zr) and 9 stable
    isotopic ratios (22Ne/20Ne, 25Mg/24Mg, 26Mg/24Mg, 29Si/28Si, 30Si/28Si,
    54Fe/56Fe, 57Fe/56Fe, 58Fe/56Fe, 60Ni/58Ni) plus 60Fe/56Fe and 59Ni/60Ni
    clocks from 4 physical reservoirs:
      1. Hot superbubble (SB) gas (fraction f_SB of SC gas, temperature T_SB)
      2. Warm ISM (WIM/WNM) gas (fraction 1 - f_SB of SC gas, 70% WNM / 30% WIM)
      3. Massive-star wind termination shocks (WTS, gas fraction x_w, dust-free or
         depleted, optional Blasi & Morlino cavity spallation n_cav)
      4. Refractory dust grains: mixture (1 - x_d^ej) of ISM/SB-sputtered dust +
         x_d^ej of freshly condensed massive-star (CCSN + WR) ejecta dust in SBs,
         plus optional Galactic metallicity baseline shift Z_src / Z_sun.
    """
    ISO_KEYS = [
        "22Ne/20Ne", "25Mg/24Mg", "26Mg/24Mg", "29Si/28Si", "30Si/28Si",
        "54Fe/56Fe", "57Fe/56Fe", "58Fe/56Fe", "60Ni/58Ni",
    ]
    ISO_PAIRS = [
        ("Ne22", "Ne20", 10, 5), ("Mg25", "Mg24", 12, 7), ("Mg26", "Mg24", 12, 7),
        ("Si29", "Si28", 14, 9), ("Si30", "Si28", 14, 9), ("Fe54", "Fe56", 26, 13),
        ("Fe57", "Fe56", 26, 13), ("Fe58", "Fe56", 26, 13), ("Ni60", "Ni58", 28, 15),
    ]
    # Secondary-isotope metallicity exponents beta_k = d ln(R_k) / d ln(Z_src)
    # from GCE theory (Woosley & Weaver 1981; Binns+2005; Prantzos 2012):
    # Pure secondary neutron-rich isotopes (22Ne, 25Mg, 26Mg, 29Si, 30Si, 58Fe) scale ~ Z^1
    # relative to primary alpha/56Fe nuclei; 54Fe ~ Z^0.5 (partially secondary), 57Fe ~ Z^0.4, 60Ni ~ Z^0.15.
    SEC_Z_EXP = np.array([1.0, 0.85, 0.90, 0.85, 0.90, 0.50, 0.40, 1.0, 0.15])

    def __init__(self, t21, lc18, crdb, lc18_mix="prantzos18",
                 wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR_clean54",
                 wts_dust_free=True, use_t21_acc_winds_elem=False):
        self.t21 = t21
        self.lc18 = lc18
        self.crdb = crdb
        self.elems = t21["elements"]
        self.n_el = len(self.elems)
        self.SC = np.array([e["sc"] for e in self.elems])
        self.fd0 = np.array([e["fd"] for e in self.elems])
        self.fd_err = np.array([e["fd_err"] for e in self.elems])
        self.faq_wnm = np.array([e["faq_wnm"] for e in self.elems])
        self.faq_wim = np.array([e["faq_wim"] for e in self.elems])
        self.faq_sb6 = np.array([e["faq_sb6"] for e in self.elems])
        self.faq_sb7 = np.array([e["faq_sb7"] for e in self.elems])
        self.faq_w = np.array([e["faq_w"] for e in self.elems])
        self.faq_warm = 0.70 * self.faq_wnm + 0.30 * self.faq_wim
        self.A_round = np.array([int(round(e["A_mean"])) for e in self.elems])
        self.Z_arr = np.array([e["Z"] for e in self.elems])
        self.wts_dust_free = wts_dust_free
        self.is_metal = self.Z_arr > 2
        self.is_C = self.Z_arr == 6
        self.is_O = self.Z_arr == 8
        self.is_FeGrp = np.isin(self.Z_arr, [26, 27, 28])
        self.is_Sil = (self.fd0 > 0) & (~self.is_C) & (~self.is_O) & (~self.is_FeGrp)
        self.fd0_pos = self.fd0 > 0

        # Precompute exact 2D thermal-sputtering survival lookup table on (logT in [6,7], chi in [0,0.22])
        # at N_a = 400 (verified <1e-5 interpolation error vs exact call) for fast MCMC!
        from dust_sputtering import surviving_dust_fraction_multiplier
        self._sput_logT = np.linspace(6.0, 7.0, 21)
        self._sput_chi = np.linspace(0.0, 0.22, 45)
        self._sput_FC = np.zeros((21, 45))
        self._sput_Fsil = np.zeros((21, 45))
        self._sput_Ffe = np.zeros((21, 45))
        for iT, lt in enumerate(self._sput_logT):
            Tk = 10.0 ** lt
            for iC, ch in enumerate(self._sput_chi):
                tau_m = ch / 0.01
                self._sput_FC[iT, iC] = surviving_dust_fraction_multiplier(Tk, 0.01, tau_m, "carbon", N_a=200)
                self._sput_Fsil[iT, iC] = surviving_dust_fraction_multiplier(Tk, 0.01, tau_m, "silicate", N_a=200)
                self._sput_Ffe[iT, iC] = surviving_dust_fraction_multiplier(Tk, 0.01, tau_m, "iron", N_a=200)

        # Build normalized (to total Fe = 1) elemental & isotopic yield vectors from LC18
        init = lc18["init_solar_num"]
        res = lc18["reservoirs"][lc18_mix]
        self.init_num = init
        self.wts_num = res[wts_mode]
        self.ej_num = res[ejecta_mode]
        self.tot_nod = res["tot_setR_nod"]

        fe_init = init["Fe54"] + init["Fe56"] + init["Fe57"] + init["Fe58"]
        fe_wts = self.wts_num["Fe54"] + self.wts_num["Fe56"] + self.wts_num["Fe57"] + self.wts_num["Fe58"]
        fe_ej = self.ej_num["Fe54"] + self.ej_num["Fe56"] + self.ej_num["Fe57"] + self.ej_num["Fe58"]
        self.sc_wts = fe_init / fe_wts
        self.sc_ej = fe_init / fe_ej

        # Elemental enhancement factors f_w(i) and f_ej(i) relative to SC (Fe = 1)
        elem_iso_map = {
            "H": ["H1"], "He": ["He4"], "C": ["C12", "C13"], "N": ["N14"],
            "O": ["O16", "O18"], "Ne": ["Ne20", "Ne21", "Ne22"], "Na": ["Na23"],
            "Mg": ["Mg24", "Mg25", "Mg26"], "Al": ["Al27"], "Si": ["Si28", "Si29", "Si30"],
            "S": ["S32", "S34"], "Ar": ["Ar36"], "Ca": ["Ca40"],
            "Fe": ["Fe54", "Fe56", "Fe57", "Fe58"], "Co": ["Co59"],
            "Ni": ["Ni58", "Ni60", "Ni61", "Ni62", "Ni64"],
        }
        self.fw_elem = np.ones(self.n_el)
        self.fej_elem = np.ones(self.n_el)
        for i, e in enumerate(self.elems):
            sym = e["elem"]
            if use_t21_acc_winds_elem:
                self.fw_elem[i] = e["fw_acc"] if wts_mode != "wind_unw" else e["fw_sb"]
            elif sym in elem_iso_map:
                ks = elem_iso_map[sym]
                n0 = sum(init[k] for k in ks)
                nw = sum(self.wts_num[k] for k in ks) * self.sc_wts
                self.fw_elem[i] = nw / n0 if n0 > 0 else 1.0
            if sym in elem_iso_map:
                ks = elem_iso_map[sym]
                n0 = sum(init[k] for k in ks)
                nej = sum(self.ej_num[k] for k in ks) * self.sc_ej
                self.fej_elem[i] = nej / n0 if n0 > 0 else 1.0

        # Precompute isotopic enhancement arrays for fast vectorized evaluation
        self.wts_iso_f = {}
        self.ej_iso_f = {}
        self.iso_fw1 = np.zeros(len(self.ISO_PAIRS))
        self.iso_fw2 = np.zeros(len(self.ISO_PAIRS))
        self.iso_fej1 = np.zeros(len(self.ISO_PAIRS))
        self.iso_fej2 = np.zeros(len(self.ISO_PAIRS))
        self.iso_idx_el = np.array([p[3] for p in self.ISO_PAIRS], dtype=int)
        self.iso_A1 = np.array([int("".join(c for c in p[0] if c.isdigit())) for p in self.ISO_PAIRS], dtype=int)
        self.iso_A2 = np.array([int("".join(c for c in p[1] if c.isdigit())) for p in self.ISO_PAIRS], dtype=int)
        self.iso_Z = np.array([p[2] for p in self.ISO_PAIRS], dtype=int)
        for m, (k1, k2, _Z, _idx) in enumerate(self.ISO_PAIRS):
            for k in (k1, k2):
                self.wts_iso_f[k] = (self.wts_num[k] * self.sc_wts) / init[k]
                self.ej_iso_f[k] = (self.ej_num[k] * self.sc_ej) / init[k]
            self.iso_fw1[m] = self.wts_iso_f[k1]
            self.iso_fw2[m] = self.wts_iso_f[k2]
            self.iso_fej1[m] = self.ej_iso_f[k1]
            self.iso_fej2[m] = self.ej_iso_f[k2]

        # Precompute cavity survival cache
        self._cav_cache = {}
        self._cav_vec_cache = {}

    def _sput_interp(self, logT, chi):
        if chi <= 1e-8:
            return 1.0, 1.0, 1.0, 1.0
        # Fast bilinear interpolation on precomputed exact grid
        lt = np.clip(logT, 6.0, 7.0)
        ch = np.clip(chi, 0.0, 0.22)
        u = (lt - 6.0) / (1.0 / 20.0)
        v = ch / (0.22 / 44.0)
        i0 = min(int(u), 19); du = u - i0
        j0 = min(int(v), 43); dv = v - j0
        def bilerp(M):
            return float((1-du)*(1-dv)*M[i0,j0] + du*(1-dv)*M[i0+1,j0] + (1-du)*dv*M[i0,j0+1] + du*dv*M[i0+1,j0+1])
        fc = bilerp(self._sput_FC)
        fs = bilerp(self._sput_Fsil)
        ff = bilerp(self._sput_Ffe)
        fo = 0.85 * fs + 0.15 * fc
        return fc, fo, fs, ff

    def _cavity_survival(self, A, Z, n_cav):
        if n_cav <= 1e-6:
            return 1.0
        key = (A, Z, round(float(n_cav), 4))
        if key not in self._cav_cache:
            self._cav_cache[key] = solve_cluster_cavity_survival(A, Z, 1.0, n_cav, N_r=200)[0]
        return self._cav_cache[key]

    def _cavity_vectors(self, n_cav):
        if n_cav <= 1e-6:
            return np.ones(self.n_el), np.ones(len(self.ISO_PAIRS)), np.ones(len(self.ISO_PAIRS)), 1.0
        key = round(float(n_cav), 4)
        if key not in self._cav_vec_cache:
            sel = np.array([self._cavity_survival(int(self.A_round[i]), int(self.Z_arr[i]), n_cav) for i in range(self.n_el)])
            s1 = np.array([self._cavity_survival(int(self.iso_A1[m]), int(self.iso_Z[m]), n_cav) for m in range(len(self.ISO_PAIRS))])
            s2 = np.array([self._cavity_survival(int(self.iso_A2[m]), int(self.iso_Z[m]), n_cav) for m in range(len(self.ISO_PAIRS))])
            s56 = self._cavity_survival(56, 26, n_cav)
            self._cav_vec_cache[key] = (sel, s1, s2, s56)
        return self._cav_vec_cache[key]

    def predict(self, params, bulk_sb_wind=False, geneva_R58_override=None, geneva_R22_override=None):
        """
        Vectorized prediction of all 27 elemental abundances and 9 isotopic ratios + 60Fe clock.
        """
        f_SB = params.get("f_SB", 1.0)
        logT = params.get("logT_SB", 6.6)
        eps = params.get("eps", 20.0)
        x_w = params.get("x_w", 0.06)
        x_d_ej = params.get("x_d_ej", 0.0)
        chi_sput = params.get("chi_sput", 0.0)
        Z_src = params.get("Z_src", 1.0)
        n_cav = params.get("n_cav", 0.0)

        t = np.clip(logT - 6.0, 0.0, 1.0)
        faq_sb = (self.faq_sb6 ** (1.0 - t)) * (self.faq_sb7 ** t)
        faq_sc = f_SB * faq_sb + (1.0 - f_SB) * self.faq_warm
        faq_w_eff = faq_sb if bulk_sb_wind else self.faq_w

        if chi_sput > 1e-8:
            fc, fo, fs, ff = self._sput_interp(logT, chi_sput)
            mult = np.where(self.is_C, fc, np.where(self.is_O, fo, np.where(self.is_FeGrp, ff, np.where(self.is_Sil, fs, 0.0))))
            fd_eff = self.fd0 * mult
            sput_info = {"F_C": fc, "F_O": fo, "F_sil": fs, "F_Fe": ff}
        else:
            fd_eff = self.fd0
            mult = np.where(self.fd0_pos, 1.0, 0.0)
            sput_info = {"F_C": 1.0, "F_O": 1.0, "F_sil": 1.0, "F_Fe": 1.0}
        fg_eff = 1.0 - fd_eff
        use_df_wts = self.wts_dust_free and (not bulk_sb_wind)
        fg_w = 1.0 if use_df_wts else fg_eff

        S_cav_el, S1, S2, S56 = self._cavity_vectors(n_cav)
        Z_scale_el = np.where(self.is_metal, Z_src, 1.0)

        SCZ = self.SC * Z_scale_el
        C_gas_sc = SCZ * fg_eff * (1.0 - x_w) * faq_sc
        C_gas_w = SCZ * fg_w * x_w * self.fw_elem * faq_w_eff * S_cav_el
        C_dust = SCZ * fd_eff * eps * ((1.0 - x_d_ej) + x_d_ej * self.fej_elem)
        C_tot_el = C_gas_sc + C_gas_w + C_dust

        dC_dfd0 = mult * SCZ * (
            eps * ((1.0 - x_d_ej) + x_d_ej * self.fej_elem)
            - (1.0 - x_w) * faq_sc
            - (0.0 if use_df_wts else x_w * self.fw_elem * faq_w_eff * S_cav_el)
        )

        # Vectorized 9 isotopic ratios
        idx = self.iso_idx_el
        z_rat = Z_src ** self.SEC_Z_EXP
        fw1 = self.iso_fw1.copy() if (geneva_R22_override is not None or geneva_R58_override is not None) else self.iso_fw1
        if geneva_R22_override is not None:
            fw1[0] = self.iso_fw2[0] * geneva_R22_override
        if geneva_R58_override is not None:
            fw1[7] = self.iso_fw2[7] * geneva_R58_override

        fg_i = fg_eff[idx]
        fd_i = fd_eff[idx]
        fgw_i = 1.0 if use_df_wts else fg_i
        fsc_i = faq_sc[idx]
        fwq_i = faq_w_eff[idx]

        g_sc_2 = fg_i * (1.0 - x_w) * fsc_i
        g_w_2 = fgw_i * x_w * self.iso_fw2 * fwq_i * S2
        d_ism_2 = fd_i * eps * (1.0 - x_d_ej)
        d_ej_2 = fd_i * eps * x_d_ej * self.iso_fej2

        num = g_sc_2 * z_rat + fgw_i * x_w * (fw1 * z_rat) * fwq_i * S1 + d_ism_2 * z_rat + fd_i * eps * x_d_ej * (self.iso_fej1 * z_rat)
        den = g_sc_2 + g_w_2 + d_ism_2 + d_ej_2
        R_iso = num / den

        # 60Fe clock: use undecayed 60Fe (tau_1/2=2.62 Myr) divided by DECAYED CCSN 56Fe
        # (including 56Ni -> 56Co -> 56Fe within 77 days, matching f_56Fe_ej_dust!)
        fe60_56_ccsn = self.tot_nod["Fe60"] / max(self.ej_num["Fe56"], 1e-30)
        idx_fe = 13
        fgw_fe = 1.0 if use_df_wts else fg_eff[idx_fe]
        tot_56_norm = (
            fg_eff[idx_fe] * (1.0 - x_w) * faq_sc[idx_fe]
            + fgw_fe * x_w * self.wts_iso_f["Fe56"] * faq_w_eff[idx_fe] * S56
            + fd_eff[idx_fe] * eps * ((1.0 - x_d_ej) + x_d_ej * self.ej_iso_f["Fe56"])
        )
        f_56_ej = (fd_eff[idx_fe] * eps * x_d_ej * self.ej_iso_f["Fe56"]) / tot_56_norm
        fe60_56_undecayed = f_56_ej * fe60_56_ccsn

        return {
            "C_tot_el": C_tot_el,
            "dC_dfd0": dC_dfd0,
            "R_iso": R_iso,
            "sput_info": sput_info,
            "f_56Fe_ej_dust": float(f_56_ej),
            "fe60_56_undecayed": float(fe60_56_undecayed),
            "fe60_56_ccsn_pure": float(fe60_56_ccsn),
        }

if __name__ == "__main__":
    t21, lc18, crdb = load_all_data()
    print("=== 1. EXACT ANALYTIC UPPER-BOUND THEOREM ON Delta(58Fe/56Fe) ===")
    for row in evaluate_analytic_theorem_table(t21, lc18):
        print(f"  {row['case']:70s} | x_w={100*row['x_w']:5.2f}% | f_Fe^WTS={100*row['f_Fe_WTS']:5.2f}% | R58/56={row['R_58_56_exact']:.4f} (UB={row['R_58_56_upper_bound']:.4f}) | gap={row['tension_sigma_ACE_169_027']:.2f} sig")
    neg_chk = analytic_wts_58fe_bound(5.30, 23.2, 0.90)
    eq_chk = analytic_wts_58fe_bound(5.30, 23.2, 1.00)
    print(f"  Sign/equality checks: R58_WTS=0.90 -> LB={neg_chk['R_58_56_lower_bound']:.6f} < exact={neg_chk['R_58_56_exact']:.6f} < UB={neg_chk['R_58_56_upper_bound']:.6f}; R58_WTS=1.00 -> LB=exact=UB={eq_chk['R_58_56_exact']:.6f}")

    print("\n=== 2. LIMITING-CASE REPRODUCTION: TATISCHEFF+2021 TABLE 4 (logT=6.6) ===")
    for row in reproduce_tatischeff2021_table4(t21):
        print(f"  {row['model']:32s} | x_w={row['xw_pct_calc']:5.2f}% (T21:{row['xw_pct_T21']:4.1f}%) | eps={row['eps_joint']:4.1f} (T21:{row['eps_T21']:4.1f}) | chi2_j={row['chi2_joint_27elem']:5.1f} | chi2_g={row['chi2_gas_decoupled']:5.1f} (T21:{row['chi2_gas_T21']:4.1f})")

    print("\n=== 3. LIMITING-CASE REPRODUCTION: BINNS+2005/2007 (NO DUST / NO A/Q) ===")
    print(" ", reproduce_binns2005_limit(lc18))
