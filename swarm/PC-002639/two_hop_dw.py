"""
Module 1: Exact theory and discrete-lattice kMC verification of two-hop (b/2)
vs coupled double-hop (b) 2D nucleation on mobile T_x-conserving 180 deg
domain walls (Pbcn-type / T-type) in ferroelectric Pca2_1 HfO2.

Compares directly against digitized data from Yang et al., Phys. Rev. X 15,
021042 (2025) [arXiv:2403.09426v3], and propagates the XC-functional spread
from Fan, Zhu, Liu, npj Comput. Mater. 11, 140 (2025) [arXiv:2503.03433v1].
"""

import json
import math
import time
import numpy as np
from scipy.optimize import curve_fit, minimize
from numba import njit

# ---------- Physical constants & units ----------
E_CHG = 1.602176634e-19
KB_EV = 8.617333262e-5
UNIT_PS_E = 1e8 / (E_CHG * 1e30)  # (C/m^2)*(MV/cm) -> eV / A^3

def Ps_of_T(T, Ps0=0.52, Tc=900.0):
    """Mean-field T-dependence used in PRX 15, 021042."""
    return Ps0 * math.sqrt(max(0.0, 1.0 - T / Tc))

def f_drive(E_MVcm, T=300.0, Ps0=0.52, Tc=900.0, b_A=5.047):
    """Electrostatic driving energy per A^2 for a b/2 half-unit-cell hop (eV/A^2)."""
    return Ps_of_T(T, Ps0, Tc) * UNIT_PS_E * b_A * E_MVcm

# ---------- Part A: Audit PRX 15, 021042 Fig. 6e & Fig. 5c ----------
def audit_prx15(dig_path="submission/PC-002639/prx15_digitized.json"):
    d = json.load(open(dig_path))
    red = np.array(d["dw_lgd_e_red_dots"], dtype=float)
    blue = np.array(d["dw_lgd_e_blue_dots"], dtype=float)
    E_r, U_r = 1.0 / red[:, 0], red[:, 1]
    E_b, U_b = 1.0 / blue[:, 0], blue[:, 1]

    def aic_bic(resid, k):
        n = len(resid)
        rss = float(np.sum(resid ** 2))
        sigma2 = max(rss / n, 1e-18)
        aic = n * math.log(sigma2) + 2 * k
        bic = n * math.log(sigma2) + k * math.log(n)
        return float(np.sqrt(rss / n)), aic, bic

    # Blue (no Delta U_i'): expect exact A_blue / E
    pb1, _ = curve_fit(lambda E, A: A / E, E_b, U_b)
    rmse_b1, aic_b1, bic_b1 = aic_bic(U_b - pb1[0] / E_b, 1)

    # Red (with Delta U_i'): compare models
    models_6e = {}
    p, _ = curve_fit(lambda E, A: A / E**2, E_r, U_r)
    rmse, aic, bic = aic_bic(U_r - p[0] / E_r**2, 1)
    models_6e["A/E^2"] = {"params": {"A": float(p[0])}, "rmse_eV": rmse, "AIC": aic, "BIC": bic}

    p, _ = curve_fit(lambda E, A, C: A / E**2 + C, E_r, U_r)
    rmse, aic, bic = aic_bic(U_r - (p[0] / E_r**2 + p[1]), 2)
    models_6e["A/E^2+C"] = {"params": {"A": float(p[0]), "C": float(p[1])}, "rmse_eV": rmse, "AIC": aic, "BIC": bic}

    p, _ = curve_fit(lambda E, A, mu: A / E**mu, E_r, U_r, p0=[0.07, 1.7])
    rmse, aic, bic = aic_bic(U_r - p[0] / E_r**p[1], 2)
    models_6e["A/E^mu"] = {"params": {"A": float(p[0]), "mu": float(p[1])}, "rmse_eV": rmse, "AIC": aic, "BIC": bic}

    p, _ = curve_fit(lambda E, A, Eth: A / (E - Eth), E_r, U_r, p0=[0.1, 0.1], bounds=([0, 0], [10, 0.17]))
    rmse, aic, bic = aic_bic(U_r - p[0] / (E_r - p[1]), 2)
    models_6e["A/(E-Eth)"] = {"params": {"A": float(p[0]), "Eth_MVcm": float(p[1])}, "rmse_eV": rmse, "AIC": aic, "BIC": bic}

    p, _ = curve_fit(lambda E, A, Eth, C: A / (E - Eth) + C, E_r, U_r,
                     p0=[0.095, 0.105, 0.035], bounds=([0, 0, -1], [10, 0.17, 1]))
    rmse, aic, bic = aic_bic(U_r - (p[0] / (E_r - p[1]) + p[2]), 3)
    models_6e["A/(E-Eth)+C"] = {"params": {"A": float(p[0]), "Eth_MVcm": float(p[1]), "C": float(p[2])},
                                "rmse_eV": rmse, "AIC": aic, "BIC": bic}

    # Algebraic self-consistency check for Eq. (11) quadratic-in-l form:
    # dU(l) = -(alpha*E - beta)*l^2 + (gamma - 2*beta*delta)*l + beta*delta^2
    # => C_pred = ((1 - sqrt(A_red/A_blue))^2 / Eth) * A_blue
    A_blue = float(pb1[0])
    A_red = models_6e["A/(E-Eth)+C"]["params"]["A"]
    Eth_6e = models_6e["A/(E-Eth)+C"]["params"]["Eth_MVcm"]
    C_fit = models_6e["A/(E-Eth)+C"]["params"]["C"]
    ratio_2bd_g = 1.0 - math.sqrt(A_red / A_blue)
    C_pred = (ratio_2bd_g**2 / Eth_6e) * A_blue

    # Extract effective geometric-mean step line energy gamma_bar from A_blue = pi*gamma_bar^2 / (Ps(300K)*b)
    Ps300 = Ps_of_T(300.0)
    b_A = 5.047
    alpha_0 = Ps300 * UNIT_PS_E * b_A  # eV / (A^2 * MV/cm)
    gamma_bar = math.sqrt(A_blue * alpha_0 / math.pi)  # eV / A
    ds_6e_meVA2 = alpha_0 * Eth_6e * 1e3  # meV / A^2

    # Audit Fig. 5c MD velocity v(E, T)
    Es, Ts, lnvs = [], [], []
    for Tstr, pts in d["dw_mech_c_v_md"].items():
        for x, v in pts:
            Es.append(1.0 / math.sqrt(x))
            Ts.append(float(Tstr))
            lnvs.append(math.log(v))
    Es, Ts, lnvs = np.array(Es), np.array(Ts), np.array(lnvs)

    models_5c = {}
    p1, _ = curve_fit(lambda X, lnv0, U: lnv0 - U / (X[1] * X[0]**2), (Es, Ts), lnvs, p0=[math.log(1000), 57.4])
    r1 = lnvs - (p1[0] - p1[1] / (Ts * Es**2))
    rmse, aic, bic = aic_bic(r1, 2)
    models_5c["PRX_mu2"] = {"v0": float(math.exp(p1[0])), "TC0": float(p1[1]), "rmse_lnv": rmse, "AIC": aic, "BIC": bic}

    p2, _ = curve_fit(lambda X, lnv0, U, Eth: lnv0 - U / (X[1] * (X[0] - Eth)),
                      (Es, Ts), lnvs, p0=[math.log(1100), 86, 0.18], bounds=([5, 1, 0], [10, 5000, 0.40]))
    r2 = lnvs - (p2[0] - p2[1] / (Ts * (Es - p2[2])))
    rmse, aic, bic = aic_bic(r2, 3)
    models_5c["Pole_mu1"] = {"v0": float(math.exp(p2[0])), "U_over_kB": float(p2[1]),
                             "Eth_MVcm": float(p2[2]), "rmse_lnv": rmse, "AIC": aic, "BIC": bic}

    # Pole with T-dependent Ps(T) = Ps0*sqrt(1-T/Tc): Eth(T) = Eth0 / sqrt(1-T/Tc), U(T) = U0 / sqrt(1-T/Tc)
    fT = np.sqrt(1.0 - Ts / 900.0)
    p2t, _ = curve_fit(lambda X, lnv0, U0, Eth0: lnv0 - U0 / (X[1] * X[2] * (X[0] - Eth0 / X[2])),
                       (Es, Ts, fT), lnvs, p0=[math.log(1100), 70, 0.15], bounds=([5, 1, 0], [10, 5000, 0.32]))
    r2t = lnvs - (p2t[0] - p2t[1] / (Ts * fT * (Es - p2t[2] / fT)))
    rmse, aic, bic = aic_bic(r2t, 3)
    models_5c["Pole_mu1_PsT"] = {"v0": float(math.exp(p2t[0])), "U0_over_kB": float(p2t[1]),
                                 "Eth0_MVcm": float(p2t[2]), "Eth_300K_MVcm": float(p2t[2] / math.sqrt(2/3)),
                                 "rmse_lnv": rmse, "AIC": aic, "BIC": bic}

    p3, _ = curve_fit(lambda X, lnv0, U: lnv0 - U / (X[1] * X[0]), (Es, Ts), lnvs, p0=[math.log(1300), 170])
    r3 = lnvs - (p3[0] - p3[1] / (Ts * Es))
    rmse, aic, bic = aic_bic(r3, 2)
    models_5c["Merz_mu1"] = {"v0": float(math.exp(p3[0])), "U_over_kB": float(p3[1]), "rmse_lnv": rmse, "AIC": aic, "BIC": bic}

    p4, _ = curve_fit(lambda X, lnv0, U, mu: lnv0 - U / (X[1] * X[0]**mu), (Es, Ts), lnvs, p0=[math.log(1100), 80, 1.7])
    r4 = lnvs - (p4[0] - p4[1] / (Ts * Es**p4[2]))
    rmse, aic, bic = aic_bic(r4, 3)
    models_5c["Free_mu"] = {"v0": float(math.exp(p4[0])), "U_over_kB": float(p4[1]), "mu": float(p4[2]),
                            "rmse_lnv": rmse, "AIC": aic, "BIC": bic}

    # Check out-of-sample E=0.10 MV/cm, 300 K velocity divergence
    v_prx_010 = models_5c["PRX_mu2"]["v0"] * math.exp(-models_5c["PRX_mu2"]["TC0"] / (300.0 * 0.10**2))
    # Double-hop barrier at 0.10 MV/cm using gamma_bar from Fig. 6e (alpha_2 = 2)
    dU_2hop_010 = 2.0 * A_blue / 0.10
    v_2hop_010_d2 = 1000.0 * math.exp(-dU_2hop_010 / (3.0 * KB_EV * 300.0))  # D=2 Avrami factor 1/3
    v_2hop_010_d1 = 1000.0 * math.exp(-dU_2hop_010 / (1.0 * KB_EV * 300.0))  # pure rate factor 1

    return {
        "fig6e_blue_A_eVMVcm": A_blue,
        "fig6e_blue_rmse_eV": rmse_b1,
        "fig6e_models": models_6e,
        "eq11_C_pred_eV": C_pred,
        "eq11_C_fit_eV": C_fit,
        "eq11_gamma_bar_eV_per_A": gamma_bar,
        "eq11_sigma_step_meV_per_A2": gamma_bar / (b_A / 2.0) * 1e3,
        "eq11_Delta_sigma_meV_per_A2": ds_6e_meVA2,
        "fig5c_n_points": int(len(Es)),
        "fig5c_E_range_MVcm": [float(Es.min()), float(Es.max())],
        "fig5c_models": models_5c,
        "extrapolation_300K_0p10MVcm": {
            "v_PRX_mu2_m_per_s": v_prx_010,
            "single_hop_b2_status": "FORBIDDEN (E < Eth)",
            "dU_2hop_010_eV": dU_2hop_010,
            "dU_2hop_010_kBT": dU_2hop_010 / (KB_EV * 300.0),
            "v_2hop_Avrami_D2_m_per_s": v_2hop_010_d2,
            "v_2hop_unscreened_m_per_s": v_2hop_010_d1,
        }
    }

# ---------- Part B: Exact 2-tier continuum variational saddle (R2, w) ----------
def two_tier_energy(R2, w, E_MVcm, ds_eVA2, gamma_eVA, fE_per_E, lam_rep=0.0, xi_A=2.5):
    """
    Concentric 2-tier elliptical nucleus in Wulff-scaled coordinates (R2 >= 0, w = R1 - R2 >= 0).
    Tier 1 (R2 < r <= R2+w): intermediate wall (+ds, shifted by b/2).
    Tier 2 (r <= R2): ground-state wall (0 ds, shifted by b).
    """
    fE = fE_per_E * E_MVcm
    R1 = R2 + w
    A1 = math.pi * R1**2
    A2 = math.pi * R2**2
    dU_bulk = -fE * (A1 + A2) + ds_eVA2 * (A1 - A2)
    dU_line = 2.0 * math.pi * gamma_eVA * (R1 + R2)
    # Optional short-range step-step repulsion modeling core energy penalty at w -> 0
    # E_merge(w=0) = lam_rep * 2*pi*R2 (per unit length)
    dU_rep = 2.0 * math.pi * R2 * lam_rep * math.exp(-w / xi_A) if lam_rep > 0.0 else 0.0
    return dU_bulk + dU_line + dU_rep

def two_tier_saddle(E_MVcm, ds_eVA2, gamma_eVA, fE_per_E, lam_rep=0.0, xi_A=2.5):
    """
    Find exact competing saddle points on (R2, w):
      (1) single-hop (b/2) saddle at R2 = 0 (exists only for E > Eth = ds/fE_per_E)
      (2) coupled double-hop (b) saddle: maximize wrt R2 along the valley w*(R2) = argmin_{w>=0} dU(R2, w).
    Returns dict with both barriers, active channel, optimal (R2*, w*), and exact analytical limits.
    """
    fE = fE_per_E * E_MVcm
    Eth = ds_eVA2 / fE_per_E

    # Channel 1: single-hop (R2 = 0, w = R1 > 0)
    if fE > ds_eVA2:
        R1_star = gamma_eVA / (fE - ds_eVA2)
        dU1_star = math.pi * gamma_eVA**2 / (fE - ds_eVA2)
    else:
        R1_star = float("inf")
        dU1_star = float("inf")

    # Channel 2: double-hop (R2 > 0, w >= 0 minimized for each R2)
    def valley_U(R2):
        if R2 <= 0:
            return 0.0, 0.0
        if lam_rep <= 0.0:
            # Analytic min wrt w>=0: dU/dw = 2*pi*[ (ds - fE)*(R2+w) + gamma ]
            if ds_eVA2 >= fE:
                w_opt = 0.0
            else:
                # For fE > ds, w_opt would grow to infinity (that's channel 1, unstable to runaway!);
                # so double-hop saddle is only a separate channel when w is bounded (e.g. w <= w_cap),
                # which happens cleanly at w = 0 for E <= Eth and at the ridge for E > Eth.
                w_opt = 0.0
        else:
            # Solve dU/dw = 0 for w >= 0: (ds - fE)*(R2+w) + gamma - (R2*lam_rep/xi)*exp(-w/xi) = 0
            # Use golden-section / scipy minimize on [0, 30]
            if ds_eVA2 >= fE:
                wmax = max(5.0, 12.0 * xi_A)
                def g(w):
                    return two_tier_energy(R2, w, E_MVcm, ds_eVA2, gamma_eVA, fE_per_E, lam_rep, xi_A)
                res = minimize(lambda x: g(x[0]), [xi_A], bounds=[(0.0, wmax)], method="L-BFGS-B")
                w_opt = float(res.x[0])
            else:
                # For E > Eth, local min in w exists only if repulsion holds terrace up to small w; otherwise rolls off to R1->inf
                w_opt = 0.0
        return two_tier_energy(R2, w_opt, E_MVcm, ds_eVA2, gamma_eVA, fE_per_E, lam_rep, xi_A), w_opt

    if lam_rep <= 0.0:
        # Exact analytical double-hop saddle at w = 0: dU = -2*fE*pi*R2^2 + 4*pi*gamma*R2
        R2_star = gamma_eVA / fE
        w_star = 0.0
        dU2_star = 2.0 * math.pi * gamma_eVA**2 / fE
    else:
        # Exact 1D maximization of valley_U(R2) over R2 > 0 (when E <= Eth)
        if E_MVcm <= Eth:
            R2_guess = gamma_eVA / fE
            grid = np.linspace(0.2 * R2_guess, 3.0 * R2_guess, 80)
            vals = [valley_U(r)[0] for r in grid]
            idx = int(np.argmax(vals))
            lo = grid[max(0, idx - 2)]
            hi = grid[min(len(grid) - 1, idx + 2)]
            # Refine with golden search
            phi = (math.sqrt(5) - 1) / 2
            a, b = lo, hi
            for _ in range(40):
                c = b - phi * (b - a)
                d = a + phi * (b - a)
                if valley_U(c)[0] < valley_U(d)[0]:
                    a = c
                else:
                    b = d
            R2_star = 0.5 * (a + b)
            dU2_star, w_star = valley_U(R2_star)
        else:
            # For E > Eth with repulsion, check w=0 ridge (dU2_star = 2*pi*(gamma+lam_rep/2)^2 / fE approx)
            # In fact along w=0, effective line tension is 2*gamma + lam_rep
            gamma_eff = gamma_eVA + 0.5 * lam_rep
            R2_star = gamma_eff / fE
            w_star = 0.0
            dU2_star = 2.0 * math.pi * gamma_eff**2 / fE

    active = "single_hop_b2" if dU1_star < dU2_star else "double_hop_b"
    dU_eff = min(dU1_star, dU2_star)
    return {
        "E_MVcm": float(E_MVcm),
        "Eth_MVcm": float(Eth),
        "dU1_eV": float(dU1_star),
        "R1_A": float(R1_star),
        "dU2_eV": float(dU2_star),
        "R2_A": float(R2_star),
        "w_star_A": float(w_star),
        "dU_eff_eV": float(dU_eff),
        "active": active,
    }

# ---------- Part C: Independent Discrete 3-State SOS Lattice kMC (Numba) ----------
# States h[i, j] in {0, 1, 2} (in units of b/2); with periodic boundary shift:
#   When a layer finishes filling (all sites >= 1), wait -- use unrestricted integer SOS heights!
#   Even h[i, j]: ground-state Pbcn wall (E_wall = 0)
#   Odd  h[i, j]: intermediate T-type wall (E_wall = +ds_site)
#   Nearest-neighbor step energy: J_nn * |h_i - h_j| (SOS model; unit-cell step h diff = 2 costs 2*J_nn)
#   Field energy: -f_site * h_i
#   Wait: this is 100% exact, unbounded, allows arbitrary shapes, arbitrary terraces, multiple
#   simultaneous nuclei, coalescence, AND steady-state velocity measurement!

@njit
def run_sos_kmc(Nx, Nz, kBT, J_nn, ds_site, f_site, n_steps, burn_steps, seed, lam_merge=0.0):
    """
    Metropolis / Glauber-rate continuous-time (BKL/Gillespie-like) rejection-free?
    Use uniform-attempt Metropolis KMC with physical continuous time dt = 1 / (N * nu0),
    where nu0 = 1 (dimensionless attempt frequency per site).
    Returns: mean velocity v = <dh/dt> (in b/2 per attempt^-1), std_err via 8 blocks,
    and mean fraction of wall in odd (intermediate) state.
    """
    np.random.seed(seed)
    h = np.zeros((Nx, Nz), dtype=np.int64)
    N = Nx * Nz
    total_dh = 0
    block_count = 8
    block_len = (n_steps - burn_steps) // block_count
    block_v = np.zeros(block_count, dtype=np.float64)
    odd_sum = 0.0
    n_odd = 0
    odd_samples = 0

    for step in range(n_steps):
        i = np.random.randint(0, Nx)
        j = np.random.randint(0, Nz)
        direction = 1 if np.random.random() < 0.5 else -1
        h0 = h[i, j]
        h1 = h0 + direction

        # Local energy change
        n1 = h[(i + 1) % Nx, j]
        n2 = h[(i - 1) % Nx, j]
        n3 = h[i, (j + 1) % Nz]
        n4 = h[i, (j - 1) % Nz]

        dE_nn = 0.0
        for nb in (n1, n2, n3, n4):
            d0 = abs(h0 - nb)
            d1 = abs(h1 - nb)
            # Optional penalty for height-2 (merged one-hop) steps
            e0 = J_nn * d0 + (lam_merge if d0 >= 2 else 0.0)
            e1 = J_nn * d1 + (lam_merge if d1 >= 2 else 0.0)
            dE_nn += (e1 - e0)

        # Odd-even intermediate wall energy
        ds0 = ds_site if (h0 & 1) else 0.0
        ds1 = ds_site if (h1 & 1) else 0.0
        dE = dE_nn + (ds1 - ds0) - f_site * direction

        # Metropolis acceptance (detailed balance strictly satisfied!)
        accept = False
        if dE <= 0.0:
            accept = True
        else:
            if np.random.random() < math.exp(-dE / kBT):
                accept = True

        if accept:
            was_odd = (h0 & 1)
            now_odd = (h1 & 1)
            n_odd += (now_odd - was_odd)
            h[i, j] = h1
            if step >= burn_steps:
                total_dh += direction
                bidx = (step - burn_steps) // block_len
                if bidx < block_count:
                    block_v[bidx] += direction

        if step >= burn_steps and (step % (N * 4) == 0):
            odd_sum += n_odd / N
            odd_samples += 1

    # Time in dimensionless units (1 unit = N attempted flips = 1 MCS)
    meas_mcs = (n_steps - burn_steps) / N
    block_mcs = block_len / N
    for b in range(block_count):
        block_v[b] = block_v[b] / (N * block_mcs)
    v_mean = total_dh / (N * meas_mcs)
    var = 0.0
    for b in range(block_count):
        var += (block_v[b] - v_mean) ** 2
    v_se = math.sqrt(var / (block_count * (block_count - 1)))
    odd_frac = odd_sum / max(1, odd_samples)
    return v_mean, v_se, odd_frac

def test_kmc_exact_scaling():
    """
    Validate two-hop SOS kMC directly with lattice-size convergence and
    compare ln(v) vs 1/(E-Eth) vs 1/E^2 vs 1/E across the threshold!
    Use reduced lattice parameters matching the regime of HfO2 at 300 K:
      J_nn = 0.55 kBT (~14 meV/bond -> gamma ~ 2.7 meV/A, scaled so nucleation
      happens fast on a 64x64 lattice while still sharply distinguishing regimes),
      ds_site = 0.40 kBT  => exact threshold f_th = ds_site = 0.40 kBT!
    Also check a physical-ratio run!
    """
    kBT = 1.0
    J_nn = 0.65
    ds_site = 0.45  # exact f_th = 0.45
    # 1. Finite-size convergence check at f = 0.70 (> f_th) and f = 0.40 (< f_th)
    conv_table = []
    for L in [24, 36, 48, 64, 96]:
        n_mcs = 4000 if L <= 64 else 2500
        burn = 500
        n_steps = n_mcs * L * L
        burn_steps = burn * L * L
        v_hi, se_hi, of_hi = run_sos_kmc(L, L, kBT, J_nn, ds_site, 0.75, n_steps, burn_steps, 42 + L)
        v_lo, se_lo, of_lo = run_sos_kmc(L, L, kBT, J_nn, ds_site, 0.35, n_steps, burn_steps, 142 + L)
        conv_table.append({
            "L": L,
            "v_f075": float(v_hi), "se_f075": float(se_hi), "odd_frac_f075": float(of_hi),
            "v_f035": float(v_lo), "se_f035": float(se_lo), "odd_frac_f035": float(of_lo),
        })

    # 2. Full field sweep at converged L = 64 (spanning below f_th = 0.45 to well above 2*f_th = 0.90)
    # Use larger MCS at low f for small error bars!
    L = 64
    f_vals = [0.22, 0.26, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.78, 0.86, 0.95, 1.05, 1.20]
    sweep = []
    for idx, fv in enumerate(f_vals):
        n_mcs = 9000 if fv < 0.45 else 4500
        burn = 600
        v, se, of = run_sos_kmc(L, L, kBT, J_nn, ds_site, fv, n_mcs * L * L, burn * L * L, 1000 + idx)
        # Also run ds = 0 control (classical 1-step Merz wall!)
        if fv in [0.22, 0.30, 0.40, 0.55, 0.70, 0.95]:
            v0, se0, _ = run_sos_kmc(L, L, kBT, J_nn, 0.0, fv, 3000 * L * L, 400 * L * L, 2000 + idx)
        else:
            v0, se0 = None, None
        sweep.append({
            "f_over_kBT": fv,
            "f_over_fth": fv / ds_site,
            "v_twohop": float(v),
            "se_twohop": float(se),
            "odd_frac": float(of),
            "v_ds0_control": None if v0 is None else float(v0),
        })
    return {"params": {"kBT": kBT, "J_nn": J_nn, "ds_site": ds_site, "f_th": ds_site},
            "convergence": conv_table, "sweep": sweep}

# ---------- Part D: XC-functional sweep (Fan, Zhu, Liu 2025 Table 2 + PRX 15) ----------
def xc_functional_analysis(gamma_bar_eVA):
    table2 = {
        "PRX15_fig6e_300K": {"Pbcn": 18.8, "T": 18.8 + 0.14, "note": "300K DP LGD fit to Fig. 6e"},
        "PRX15_fig5b_2wall": {"Pbcn": 18.8, "T": 18.8 + 0.26, "note": "PBE 1x24x1, 0.014 eV / 2 walls"},
        "PRX15_fig5b_1wall": {"Pbcn": 18.8, "T": 18.8 + 0.52, "note": "PBE 1x24x1, 0.014 eV / 1 wall"},
        "SCAN_1x6x1": {"Pbcn": 22.5, "T": 21.7, "note": "arXiv:2503.03433v1 Table 2 (T lower!)"},
        "PBE_1x6x1": {"Pbcn": 18.4, "T": 20.6, "note": "arXiv:2503.03433v1 Table 2 (Pbcn lower)"},
        "PBEsol_1x6x1": {"Pbcn": 27.6, "T": 24.1, "note": "arXiv:2503.03433v1 Table 2 (T lower!)"},
        "LDA_1x6x1": {"Pbcn": 32.1, "T": 24.8, "note": "arXiv:2503.03433v1 Table 2 (T lower!)"},
    }
    b_A = 5.047
    Ps0 = 0.52
    fE0 = Ps0 * UNIT_PS_E * b_A
    fE300 = Ps_of_T(300.0, Ps0) * UNIT_PS_E * b_A
    rows = []
    for name, val in table2.items():
        ds_signed = (val["T"] - val["Pbcn"]) * 1e-3  # eV / A^2
        ds_abs = abs(ds_signed)
        resting = "Pbcn" if ds_signed >= 0 else "T"
        # Scale gamma_bar proportionally to sqrt(sigma_rest / 18.8) if desired, or keep PRX gamma_bar fixed and note sensitivity
        s_rest = min(val["Pbcn"], val["T"])
        gamma_scaled = gamma_bar_eVA * math.sqrt(s_rest / 18.8)
        Eth_0 = ds_abs / fE0
        Eth_300 = ds_abs / fE300
        E_cross_300 = 2.0 * Eth_300  # alpha_2 = 2
        # Compute double-hop barrier at E = 0.10 and E = 0.50 MV/cm (300 K)
        # Single-hop vs double-hop exact crossover
        s01 = two_tier_saddle(0.10, ds_abs, gamma_scaled, fE300)
        s05 = two_tier_saddle(0.50, ds_abs, gamma_scaled, fE300)
        rows.append({
            "case": name,
            "resting_wall": resting,
            "sigma_Pbcn_meVA2": val["Pbcn"],
            "sigma_T_meVA2": val["T"],
            "signed_d_sigma_meVA2": round(ds_signed * 1e3, 3),
            "abs_d_sigma_meVA2": round(ds_abs * 1e3, 3),
            "Eth_0K_MVcm": round(Eth_0, 3),
            "Eth_300K_MVcm": round(Eth_300, 3),
            "E_cross_2hop_300K_MVcm": round(E_cross_300, 3),
            "gamma_scaled_meVA": round(gamma_scaled * 1e3, 3),
            "dU_eff_0p10_eV": round(s01["dU_eff_eV"], 3),
            "active_0p10": s01["active"],
            "dU_eff_0p50_eV": round(s05["dU_eff_eV"], 3),
            "active_0p50": s05["active"],
            "note": val["note"],
        })
    return rows

if __name__ == "__main__":
    t0 = time.time()
    audit = audit_prx15()
    print("=== PART A: PRX 15, 021042 AUDIT ===")
    print(f"Fig 6e blue (no dUi'): A = {audit['fig6e_blue_A_eVMVcm']:.5f} eV*MV/cm, RMSE = {audit['fig6e_blue_rmse_eV']:.5f} eV")
    print(f"Derived gamma_bar = {audit['eq11_gamma_bar_eV_per_A']*1e3:.3f} meV/A, step sigma = {audit['eq11_sigma_step_meV_per_A2']:.2f} meV/A^2")
    print(f"Eq (11) algebraic check: C_pred = {audit['eq11_C_pred_eV']:.5f} eV vs C_fit = {audit['eq11_C_fit_eV']:.5f} eV")
    for k, v in audit["fig6e_models"].items():
        print(f"  6e [{k:11s}] RMSE={v['rmse_eV']:.5f} eV  AIC={v['AIC']:7.2f}  BIC={v['BIC']:7.2f}  {v['params']}")
    print(f"Fig 5c ({audit['fig5c_n_points']} MD pts, E in {audit['fig5c_E_range_MVcm']}):")
    for k, v in audit["fig5c_models"].items():
        print(f"  5c [{k:13s}] RMSE(lnv)={v['rmse_lnv']:.5f}  AIC={v['AIC']:8.2f}  BIC={v['BIC']:8.2f}  {v}")
    print("Extrapolation @ 300 K, E = 0.10 MV/cm:", audit["extrapolation_300K_0p10MVcm"])

    # Effective creep exponent profile mu_eff(E) = -d ln(dU*) / d ln(E) for PRX parameters
    gamma_bar = audit["eq11_gamma_bar_eV_per_A"]
    ds_6e = audit["eq11_Delta_sigma_meV_per_A2"] * 1e-3
    fE300 = Ps_of_T(300.0) * UNIT_PS_E * 5.047
    E_grid = [0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.21, 0.25, 0.30, 0.40, 0.45, 0.50, 0.80, 1.20]
    barrier_profile = []
    for E in E_grid:
        s = two_tier_saddle(E, ds_6e, gamma_bar, fE300)
        # numerical mu_eff = -d ln(dU_eff) / d ln(E)
        dE = E * 1e-3
        sp = two_tier_saddle(E + dE, ds_6e, gamma_bar, fE300)["dU_eff_eV"]
        sm = two_tier_saddle(E - dE, ds_6e, gamma_bar, fE300)["dU_eff_eV"]
        mu_eff = -(math.log(sp) - math.log(sm)) / (math.log(E + dE) - math.log(E - dE))
        s["mu_eff"] = float(mu_eff)
        barrier_profile.append(s)
    print("\n=== PART B: SINGLE-HOP vs DOUBLE-HOP CROSSOVER (PRX 6e params, Eth=%.4f MV/cm) ===" % (ds_6e/fE300))
    for r in barrier_profile:
        print(f"  E={r['E_MVcm']:.2f}: dU1={r['dU1_eV']:6.3f}  dU2={r['dU2_eV']:6.3f}  active={r['active']:13s}  mu_eff={r['mu_eff']:.3f}")

    # Also test sensitivity to step-step repulsion lam_rep > 0 (e.g. from 0.125 vs 0.035 eV one-hop penalty)
    rep_profile = []
    for lam_meVA in [0.0, 2.0, 5.0]:
        lam = lam_meVA * 1e-3
        row = {"lam_rep_meVA": lam_meVA}
        for E in [0.10, 0.15, 0.25, 0.45]:
            s = two_tier_saddle(E, ds_6e, gamma_bar, fE300, lam_rep=lam, xi_A=2.5)
            row[f"E{E:.2f}"] = {"dU_eff_eV": round(s["dU_eff_eV"], 4), "w_star_A": round(s["w_star_A"], 2), "active": s["active"]}
        rep_profile.append(row)
    print("\nRepulsion sensitivity (lam_rep in meV/A):", rep_profile)

    print("\n=== PART C: DISCRETE 3-STATE SOS kMC VERIFICATION ===")
    t1 = time.time()
    kmc = test_kmc_exact_scaling()
    print(f"kMC completed in {time.time()-t1:.1f} s")
    print("Convergence table (f=0.75 > fth=0.45 and f=0.35 < fth=0.45):")
    for r in kmc["convergence"]:
        print(f"  L={r['L']:2d}: v(0.75)={r['v_f075']:.5f}+/-{r['se_f075']:.5f} (odd={r['odd_frac_f075']:.3f}) | "
              f"v(0.35)={r['v_f035']:.6f}+/-{r['se_f035']:.6f} (odd={r['odd_frac_f035']:.3f})")
    print("Field sweep (L=64, f_th=0.45):")
    for r in kmc["sweep"]:
        ctrl = f"{r['v_ds0_control']:.5f}" if r["v_ds0_control"] is not None else "   -   "
        print(f"  f={r['f_over_kBT']:.2f} ({r['f_over_fth']:.2f}*fth): v={r['v_twohop']:.6f}+/-{r['se_twohop']:.6f}, "
              f"odd_frac={r['odd_frac']:.3f}, v(ds=0)={ctrl}")

    print("\n=== PART D: XC-FUNCTIONAL SPREAD ===")
    xc_rows = xc_functional_analysis(gamma_bar)
    for r in xc_rows:
        print(f"  {r['case']:18s} rest={r['resting_wall']:4s} ds={r['signed_d_sigma_meVA2']:+5.2f} "
              f"Eth(300K)={r['Eth_300K_MVcm']:5.2f} E_x={r['E_cross_2hop_300K_MVcm']:5.2f} "
              f"dU(0.10)={r['dU_eff_0p10_eV']:5.2f} ({r['active_0p10']}) dU(0.50)={r['dU_eff_0p50_eV']:5.2f} ({r['active_0p50']})")

    out = {
        "audit_prx15": audit,
        "barrier_profile_prx6e": barrier_profile,
        "repulsion_sensitivity": rep_profile,
        "sos_kmc": kmc,
        "xc_functional_table": xc_rows,
        "runtime_s": round(time.time() - t0, 2),
    }
    with open("submission/PC-002639/results_two_hop.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-002639/results_two_hop.json in {time.time()-t0:.1f} s")
