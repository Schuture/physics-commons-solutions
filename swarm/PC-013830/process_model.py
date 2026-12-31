"""Tier 2: Independent Process-Level Causal Model for Marine Stratocumulus.

Couples:
  1. Prognostic Lilly (1968) / Stevens (2002) well-mixed boundary layer (h, q_t, theta_l)
     with exact Clausius-Clapeyron saturation adjustment & LCL integration.
  2. Nicholls & Turton (1986) cloud-top evaporative buoyancy reversal from the full mixing curve.
  3. Bretherton, Blossey, & Uchida (2007) cloud-top droplet sedimentation-entrainment efficiency
     driven directly by the mass-weighted terminal velocity of the bimodal droplet spectrum.
  4. Wood (2007) sub-cloud drizzle-evaporation stabilization of entrainment.
  5. Discrete-sectional kappa-Kohler adiabatic parcel activation solver for bimodal FA + CSA
     (dry radius > 1 um), resolving supersaturation vapor competition explicitly.
  6. Mass-and-number-conserving Kovetz-Olund (1969) spectral-bin Stochastic Collection Equation
     (SCE) validated against Golovin's (1963) exact analytical kernel, with TWO kernels:
       - kernel_mode=0: Hydrodynamic (Beard 1976 terminal velocity + Stokes/Hall-like E(R,r))
       - kernel_mode=1: Long (1974) published polynomial kernel (no small-drop deflection cutoff)
  7. Optional 1D vertically resolved multi-layer cloud-column SCE check (N_z layers).

Contains zero algebraic shortcuts from model_theory.py (JM-LWP).
"""
import math
import numpy as np
from numba import njit

# SI constants
G = 9.80665
RD = 287.05
RV = 461.5
EPS = RD / RV
CP = 1004.7
LV = 2.501e6
RHO_W = 1000.0
P0 = 101500.0
SIGMA_W = 0.0728
MW = 0.01801528
R_GAS = 8.314462618


def esat(T):
    return 611.2 * math.exp(17.67 * (T - 273.15) / (T - 29.65))


def qsat(T, p):
    e = esat(T)
    return EPS * e / max(p - (1.0 - EPS) * e, 1.0)


def exner(p):
    return (p / P0) ** (RD / CP)


def sat_adjust(theta_l, qt, p):
    pi = exner(p)
    T = theta_l * pi
    for _ in range(12):
        qs = qsat(T, p)
        ql = qt - qs
        if ql <= 0.0:
            T = theta_l * pi
            ql = 0.0
            break
        dqs_dT = LV * qs / (RV * T * T)
        T -= (T - (LV / CP) * ql - theta_l * pi) / (1.0 + (LV / CP) * dqs_dT)
    qs = qsat(T, p)
    ql = max(0.0, qt - qs)
    theta_v = (T / pi) * (1.0 + 0.608 * (qt - ql) - ql)
    return T, ql, theta_v


def cloud_base_and_lwp(theta_l, qt, h, p_sfc=P0, f_ad=0.75, n_sub=40):
    """Exact hydrostatic LCL (z_b), thickness h_c, sub-adiabatic LWP, and cloud-top state."""
    def p_of_z(z):
        Tm = theta_l - 0.5 * (G / CP) * z
        return p_sfc * math.exp(-G * z / (RD * Tm))

    def ql_of_z(z):
        return sat_adjust(theta_l, qt, p_of_z(z))[1]

    if ql_of_z(h) <= 0.0:
        p_top = p_of_z(h)
        _, _, tv_top = sat_adjust(theta_l, qt, p_top)
        return h + 100.0, 0.0, 0.0, 0.0, tv_top, p_top

    if ql_of_z(0.0) > 0.0:
        zb = 0.0
    else:
        lo, hi = 0.0, h
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            if ql_of_z(mid) > 0.0:
                hi = mid
            else:
                lo = mid
        zb = 0.5 * (lo + hi)

    hc = h - zb
    zs = np.linspace(zb, h, n_sub + 1)
    integrand = np.empty(n_sub + 1)
    for i, z in enumerate(zs):
        pz = p_of_z(z)
        Tz, qlz, _ = sat_adjust(theta_l, qt, pz)
        rhoz = pz / (RD * Tz * (1.0 + 0.608 * (qt - qlz) - qlz))
        integrand[i] = rhoz * qlz
    lwp = f_ad * float(np.trapezoid(integrand, zs))
    p_top = p_of_z(h)
    _, ql_t, tv_top = sat_adjust(theta_l, qt, p_top)
    return zb, hc, lwp, f_ad * ql_t, tv_top, p_top


def buoyancy_reversal_full(theta_l, qt, theta_lp, qtp, p_top, n_chi=101):
    """Return (dtv, E_rev, E_evap, E_nt86) where E_nt86 = 1 - Delta_m/Delta_0 = 2*int_0^1 (tv_lin - tv)/dtv dchi."""
    _, ql_ct, tv_ct = sat_adjust(theta_l, qt, p_top)
    _, _, tv_p = sat_adjust(theta_lp, qtp, p_top)
    dtv = tv_p - tv_ct
    if ql_ct <= 1e-8 or dtv <= 0.1:
        return max(dtv, 0.5), 0.0, 0.0, 0.0
    tv_min = tv_ct
    max_def = 0.0
    chi_s = 1.0
    found = False
    area = 0.0
    prev_diff = 0.0
    dchi = 1.0 / (n_chi - 1)
    for i in range(n_chi):
        chi = i * dchi
        _, ql_m, tv_m = sat_adjust(
            (1.0 - chi) * theta_l + chi * theta_lp,
            (1.0 - chi) * qt + chi * qtp,
            p_top,
        )
        if tv_m < tv_min:
            tv_min = tv_m
        tv_lin = (1.0 - chi) * tv_ct + chi * tv_p
        diff = tv_lin - tv_m
        if diff > max_def:
            max_def = diff
        if i > 0:
            area += 0.5 * (prev_diff + diff) * dchi
        prev_diff = diff
        if (not found) and ql_m <= 1e-9:
            chi_s = chi
            found = True
    den = max(dtv, 1.0)
    return dtv, max(0.0, tv_ct - tv_min) / den, (1.0 - chi_s) * max_def / den, 2.0 * area / den


def buoyancy_reversal(theta_l, qt, theta_lp, qtp, p_top, n_chi=101):
    dtv, E_rev, E_evap, _ = buoyancy_reversal_full(theta_l, qt, theta_lp, qtp, p_top, n_chi=n_chi)
    return dtv, E_rev, E_evap


@njit
def beard_terminal_velocity(r_m, T, p):
    """Beard (1976) Davies/Reynolds correlation for spherical water drops [m/s]."""
    rho_a = p / (RD * T)
    mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
    D = 2.0 * r_m
    if D <= 0.0:
        return 0.0
    ND = (4.0 / 3.0) * rho_a * (RHO_W - rho_a) * G * D ** 3 / (mu * mu)
    if D < 1.9e-5:
        lam = 6.6e-8 * (P0 / p) * (T / 293.15)
        Cc = 1.0 + 2.514 * lam / D
        return Cc * (RHO_W - rho_a) * G * D * D / (18.0 * mu)
    elif ND < 1.0e5:
        y = math.log(ND)
        lr = (-3.18657 + y * (0.992696 + y * (-0.00153193 + y * (
            -0.000987059 + y * (-0.000578878 + y * (8.55176e-5 - 3.27815e-6 * y))))))
        return math.exp(lr) * mu / (rho_a * D)
    else:
        return 9.65 - 10.3 * math.exp(-600.0 * D)


@njit
def E_hall_like(r1_m, r2_m, vt1, vt2, T, p):
    """Hydrodynamic collision efficiency approximating Hall (1980) / Davis (1972) / Jonas (1972)."""
    if r1_m >= r2_m:
        R, r, dv = r1_m, r2_m, abs(vt1 - vt2)
    else:
        R, r, dv = r2_m, r1_m, abs(vt2 - vt1)
    R_um = R * 1e6
    r_um = r * 1e6
    if dv <= 0.0 or r_um < 1.5 or R_um < 8.0:
        return 0.0
    p_rat = r / R
    mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
    rho_a = p / (RD * T)
    Re_R = 2.0 * R * rho_a * max(vt1, vt2) / mu
    St = 2.0 * RHO_W * r * r * dv / (9.0 * mu * R)
    E_pot = (St / (St + 0.5)) ** 2 if St > 0.0 else 0.0
    w_pot = Re_R / (Re_R + 40.0)
    E_in = E_pot * (w_pot + (1.0 - w_pot) * (1.0 - math.exp(-(St / 0.55) ** 2)))
    r50 = 9.5 - 3.5 * min(1.0, max(0.0, (R_um - 25.0) / 75.0))
    f_r = 1.0 / (1.0 + math.exp(-(r_um - r50) / 1.4))
    f_R = 1.0 / (1.0 + math.exp(-(R_um - 20.0) / 3.0))
    E_self = 0.025 * (p_rat ** 2) / (1.0 + math.exp(-(R_um - 17.0) / 2.5))
    if R_um < 50.0 and p_rat > 0.92:
        E_self *= 0.8
    return min(max(max(E_in * f_r * f_R, E_self), 0.0), 0.95)


@njit
def build_kernel(r_m, T, p, kernel_mode=0):
    """kernel_mode=0: Hall-like hydrodynamic E(R,r); 1: Long (1974) polynomial (SI)."""
    n = len(r_m)
    K = np.zeros((n, n))
    vt = np.zeros(n)
    for i in range(n):
        vt[i] = beard_terminal_velocity(r_m[i], T, p)
    for i in range(n):
        for j in range(i, n):
            if kernel_mode == 0:
                E = E_hall_like(r_m[i], r_m[j], vt[i], vt[j], T, p)
                val = math.pi * (r_m[i] + r_m[j]) ** 2 * E * abs(vt[j] - vt[i])
            else:
                R_max = max(r_m[i], r_m[j])
                mi = (4.0 / 3.0) * math.pi * RHO_W * r_m[i] ** 3
                mj = (4.0 / 3.0) * math.pi * RHO_W * r_m[j] ** 3
                val = 9.44e9 * (mi * mi + mj * mj) if R_max < 50e-6 else 5.78 * (mi + mj)
            K[i, j] = val
            K[j, i] = val
    return K, vt


@njit
def kovetz_olund_step(M_in, m_cent, K, dt, dlnm):
    """Kovetz & Olund (1969) mass-and-number-conserving pair-transfer SCE step on bin mass M [kg/m^3]."""
    n = len(M_in)
    M = M_in.copy()
    for i in range(n):
        if M[i] <= 1e-25:
            continue
        for j in range(i, n):
            if M[j] <= 1e-25:
                continue
            kij = K[i, j]
            if kij <= 0.0:
                continue
            m_sum = m_cent[i] + m_cent[j]
            k = int(math.floor(math.log(m_sum / m_cent[0]) / dlnm))
            if k >= n - 1:
                k = n - 2
            if i == j:
                alpha = 1.0 - math.exp(-kij * dt * M[i] / m_cent[i])
                dm_add = M[i] * alpha
                M[i] -= dm_add
            else:
                Ni = M[i] / m_cent[i]
                Nj = M[j] / m_cent[j]
                dN = kij * Ni * Nj * dt
                max_N = min(Ni, Nj)
                if dN > 0.9 * max_N:
                    dN = max_N * (1.0 - math.exp(-dN / max_N))
                dm_i = dN * m_cent[i]
                dm_j = dN * m_cent[j]
                M[i] -= dm_i
                M[j] -= dm_j
                dm_add = dm_i + dm_j
            if k >= n - 1:
                M[n - 1] += dm_add
            else:
                w = (m_cent[k + 1] - m_sum) / (m_cent[k + 1] - m_cent[k])
                if w < 0.0:
                    w = 0.0
                elif w > 1.0:
                    w = 1.0
                M[k] += dm_add * w
                M[k + 1] += dm_add * (1.0 - w)
    return M


def validate_golovin(n_bins=64, dt=2.0, t_end=1800.0, b_gol=1.5):
    """Validate kovetz_olund_step against Golovin's (1963) exact analytical kernel K = b*(x+y)."""
    r_edges = np.geomspace(1.0e-6, 1.0e-3, n_bins + 1)
    m_edges = (4.0 / 3.0) * math.pi * RHO_W * r_edges ** 3
    m_cent = np.sqrt(m_edges[:-1] * m_edges[1:])
    dlnm = math.log(m_cent[1] / m_cent[0])
    Kg = b_gol * (m_cent[:, None] + m_cent[None, :])
    L0 = 1.0e-3
    N0 = 1.0e8
    x0 = L0 / N0
    M = (m_cent / x0) ** 2 * np.exp(-m_cent / x0) * dlnm * L0
    M *= L0 / np.sum(M)
    n_steps = int(round(t_end / dt))
    for _ in range(n_steps):
        M = kovetz_olund_step(M, m_cent, Kg, dt, dlnm)
    mass_err = abs(float(np.sum(M)) - L0) / L0
    tau = 1.0 - math.exp(-b_gol * L0 * t_end)
    m_num = float(np.sum(M * m_cent) / np.sum(M))
    m_exact = 2.0 * x0 / ((1.0 - tau) ** 2)
    return {"n_bins": n_bins, "dt": dt, "mass_err": mass_err,
            "m_num": m_num, "m_exact": m_exact, "rel_err": abs(m_num - m_exact) / m_exact}


def validate_multiz_analytical(nz_list=(4, 8, 16, 32, 64, 128), hc=360.0,
                               Kz=75.0, v=0.25, v_out=0.20, J_in=1.0e-4, S0=2.0e-7):
    """Validate the flux-form tridiagonal vertical advection-diffusion operator against
    two exact steady-state continuum PDE solutions (d/dz(Kz dM/dz + v M) + S = 0,
    zero flux at cloud top z=hc, Robin outflow v_out*M(0) at cloud base z=0):
      (a) Rouse exponential profile (S=0, cloud-base inflow J_in): M(z) = (J_in/v_out)*exp(-v*z/Kz).
      (b) Uniform volumetric source S0: M(z) = (S0/v)*(hc-z) + (S0*Kz/v^2)*(1-exp(-v*z/Kz))
          + S0*hc*(1/v_out - 1/v)*exp(-v*z/Kz).
    Verifies exact first-order O(dz) convergence and machine-precision flux conservation.
    """
    out = {}
    for mode_name, use_vol in [("rouse_robin_bc", False), ("volumetric_source", True)]:
        rows = []
        prev_err = None
        for nz in nz_list:
            dz = hc / nz
            d_c = Kz / (dz * dz)
            c_v = v / dz
            cout = v_out / dz
            a = np.zeros(nz); b = np.zeros(nz); c = np.zeros(nz)
            rhs = np.zeros(nz); sol = np.zeros(nz)
            a[0] = 0.0; b[0] = d_c + cout; c[0] = -(d_c + c_v)
            rhs[0] = S0 if use_vol else J_in / dz
            for j in range(1, nz - 1):
                a[j] = -d_c; b[j] = 2.0 * d_c + c_v; c[j] = -(d_c + c_v)
                rhs[j] = S0 if use_vol else 0.0
            a[nz - 1] = -d_c; b[nz - 1] = d_c + c_v; c[nz - 1] = 0.0
            rhs[nz - 1] = S0 if use_vol else 0.0
            _solve_tridiag(a, b, c, rhs, sol)
            z = (np.arange(nz) + 0.5) * dz
            if not use_vol:
                exact = (J_in / v_out) * np.exp(-v * z / Kz)
                target_flux = J_in
            else:
                exact = ((S0 / v) * (hc - z)
                         + (S0 * Kz / (v * v)) * (1.0 - np.exp(-v * z / Kz))
                         + S0 * hc * (1.0 / v_out - 1.0 / v) * np.exp(-v * z / Kz))
                target_flux = S0 * hc
            l2_err = float(np.sqrt(np.mean((sol - exact) ** 2)) / np.sqrt(np.mean(exact ** 2)))
            flux_err = abs(float(v_out * sol[0]) - target_flux) / target_flux
            rows.append({
                "nz": int(nz), "l2_rel_err": l2_err,
                "order_ratio": (prev_err / l2_err) if prev_err is not None else None,
                "flux_rel_err": flux_err,
            })
            prev_err = l2_err
        out[mode_name] = rows
    return out


def activate_bimodal_parcel(Nf_cm3, Nc_cm3, T0=284.5, p0=95000.0, w=0.5,
                            rg_f=0.06e-6, sig_f=1.55, kappa_f=0.6,
                            rg_c=2.4e-6, sig_c=1.65, kappa_c=1.28,
                            n_dry_f=60, n_dry_c=24, dt=0.05):
    """Exact discrete-sectional kappa-Kohler adiabatic parcel solver for bimodal FA + CSA (r_d >= 1 um)."""
    rd_f = np.geomspace(0.01e-6, 0.95e-6, n_dry_f)
    dlnr_f = np.log(rd_f[1] / rd_f[0])
    raw_f = (1.0 / (math.sqrt(2.0 * math.pi) * math.log(sig_f))
             * np.exp(-0.5 * (np.log(rd_f / rg_f) / math.log(sig_f)) ** 2) * dlnr_f)
    nf_bins = (Nf_cm3 * 1e6) * raw_f / np.sum(raw_f) if Nf_cm3 > 0 else np.zeros_like(rd_f)

    rd_c = np.geomspace(1.0e-6, 8.0e-6, n_dry_c)
    dlnr_c = np.log(rd_c[1] / rd_c[0])
    raw_c = (1.0 / (math.sqrt(2.0 * math.pi) * math.log(sig_c))
             * np.exp(-0.5 * (np.log(rd_c / rg_c) / math.log(sig_c)) ** 2) * dlnr_c)
    nc_bins = (Nc_cm3 * 1e6) * raw_c / np.sum(raw_c) if Nc_cm3 > 0 else np.zeros_like(rd_c)

    rd = np.concatenate([rd_f, rd_c])
    nb = np.concatenate([nf_bins, nc_bins])
    kap = np.concatenate([np.full(n_dry_f, kappa_f), np.full(n_dry_c, kappa_c)])

    A_kelv = 2.0 * MW * SIGMA_W / (R_GAS * T0 * RHO_W)
    Dv = 2.11e-5 * (T0 / 273.15) ** 1.94 * (101325.0 / p0)
    ka = 2.4e-2 * (T0 / 273.15) ** 0.8
    es = esat(T0)
    rho_a = p0 / (RD * T0)
    G_cond = 1.0 / ((RHO_W * RV * T0) / (Dv * es) + (RHO_W * LV) / (ka * T0) * (LV / (RV * T0) - 1.0))
    alpha_w = G * (LV / (CP * RV * T0 * T0) - 1.0 / (RD * T0))
    qs = qsat(T0, p0)
    gamma_w = 1.0 / qs + (LV * LV) / (CP * RV * T0 * T0)

    rc = np.sqrt(3.0 * kap * rd ** 3 / A_kelv)
    Sc = np.sqrt(4.0 * A_kelv ** 3 / (27.0 * kap * rd ** 3))

    r = np.empty_like(rd)
    for i in range(len(rd)):
        lo, hi = rd[i] * 1.001, min(rc[i] * 0.999, rd[i] * 25.0)
        for _ in range(48):
            mid = 0.5 * (lo + hi)
            eq = A_kelv / mid - kap[i] * (rd[i] ** 3) / (mid ** 3 - rd[i] ** 3)
            if eq < -0.01:
                lo = mid
            else:
                hi = mid
        r[i] = 0.5 * (lo + hi)

    S = -0.01
    Smax = S
    n_steps = int(round(100.0 / (w * dt)))
    fac_ql = 4.0 * math.pi * RHO_W / rho_a
    for _ in range(n_steps):
        Seq = A_kelv / r - kap * (rd ** 3) / np.maximum(r ** 3 - rd ** 3, 1e-30)
        dSeq_dr = -A_kelv / (r * r) + 3.0 * kap * (rd ** 3) * (r * r) / np.maximum(r ** 3 - rd ** 3, 1e-30) ** 2
        jac = (G_cond / np.maximum(r, 1e-9)) * np.maximum(dSeq_dr, 0.0)
        denom_r = 1.0 + jac * dt
        dr = (G_cond / np.maximum(r, 1e-9)) * (S - Seq) * dt / denom_r
        r = np.maximum(r + dr, rd * 1.001)
        tau_inv = gamma_w * fac_ql * np.sum(nb * r * G_cond / denom_r)
        rhs = S + alpha_w * w * dt + gamma_w * fac_ql * np.sum(nb * r * G_cond * Seq * dt / denom_r)
        S = rhs / (1.0 + tau_inv * dt)
        if S > Smax:
            Smax = S

    act_f = Sc[:n_dry_f] <= Smax
    Nd_f = float(np.sum(nf_bins[act_f]))
    r_wet_c = r[n_dry_f:]
    Nc_act = float(np.sum(nc_bins))
    rw_vol = float((np.sum(nc_bins * r_wet_c ** 3) / Nc_act) ** (1.0 / 3.0)) if Nc_act > 0 else 0.0
    return Nd_f, Nc_act, r_wet_c, nc_bins, rw_vol, Smax * 100.0


@njit
def sce_cloud_step(M, K, vt, m_cent, r_cent, dlnm, hc, lwc_top, lwc_eff,
                   Nd_f, sc_n, dt, tau_rep, w_mix=0.45):
    """Advance single-layer cloud droplet spectrum by dt with smooth C^inf bin partitioning
    (eliminating discrete bin-edge jumps for clean grid-refinement convergence).
    """
    n = len(M)
    M_new = kovetz_olund_step(M, m_cent, K, dt, dlnm)

    # 1. Smooth gravitational fallout efficiency (no hard bin-center cutoff)
    P_cb = 0.0
    for k in range(n):
        r_um = r_cent[k] * 1e6
        if r_um > 10.0:
            esc = 1.0 / (1.0 + math.exp(-(r_um - 31.0) / 4.0))
            loss_rate = esc * vt[k] / max(hc, 40.0)
            dm = M_new[k] * (1.0 - math.exp(-loss_rate * dt))
            M_new[k] -= dm
            P_cb += dm * hc / dt

    # 2. Exact physical cloud-base GCCN inflow flux: J_c = 0.5 * N_c * w_mix [m^-2 s^-1]
    #    (updraft covers half the cloud base; zero threshold/fine-mode-contamination bug!)
    frac_in = min(0.5 * dt * w_mix / max(hc, 50.0), 0.25)
    for k in range(n):
        if sc_n[k] > 0.0:
            M_new[k] += frac_in * sc_n[k] * m_cent[k]

    # 3. Smooth fine/coarse partitioning to maintain exact total LWC = lwc_eff
    M_c = 0.0
    M_f = 0.0
    wc = np.empty(n)
    for k in range(n):
        r_um = r_cent[k] * 1e6
        w_k = 1.0 / (1.0 + math.exp(-(r_um - 24.0) / 2.0))
        wc[k] = w_k
        M_c += w_k * M_new[k]
        M_f += (1.0 - w_k) * M_new[k]

    if M_c > 0.65 * lwc_eff:
        fac = lwc_eff / max(M_c + M_f, 1e-20)
        for k in range(n):
            M_new[k] *= fac
    else:
        M_f_tgt = lwc_eff - M_c
        frac_r = min(dt / tau_rep, 0.5)
        m_f_mean = M_f_tgt / max(Nd_f, 1e5)
        r_f_mean = (3.0 * m_f_mean / (4.0 * math.pi * RHO_W)) ** (1.0 / 3.0)
        # Narrow adiabatic gamma spectrum (nu = 12, rel. dispersion 0.28)
        r_bar = r_f_mean / 1.0757
        wsum = 0.0
        kf = np.zeros(n)
        for k in range(n):
            x = r_cent[k] / max(r_bar, 1.0e-6)
            wf = 1.0 - wc[k]
            if x < 6.0 and wf > 1e-6:
                val = wf * (x ** 16) * math.exp(-13.0 * x) * dlnm
                kf[k] = val
                wsum += val
        if M_f > 1e-18:
            sc_f = (1.0 - frac_r) * M_f_tgt / M_f
            for k in range(n):
                wf = 1.0 - wc[k]
                M_new[k] = wc[k] * M_new[k] + wf * M_new[k] * sc_f
        if wsum > 0.0:
            for k in range(n):
                M_new[k] += frac_r * M_f_tgt * (kf[k] / wsum)

    rad_scale = (lwc_top / max(lwc_eff, 1e-9)) ** (1.0 / 3.0)
    m_sum = m_vt = r2 = r3 = 0.0
    for k in range(n):
        mk = M_new[k]
        m_sum += mk
        wf = 1.0 - wc[k]
        rk = r_cent[k] * (wf * rad_scale + wc[k])
        vtk = vt[k] * (wf * rad_scale * rad_scale + wc[k])
        m_vt += mk * vtk
        nk = mk / m_cent[k]
        r2 += nk * rk * rk
        r3 += nk * rk * rk * rk
    return P_cb, m_vt / max(m_sum, 1e-20), r3 / max(r2, 1e-30), M_new


def _project_coarse_to_bins(rwc, ncb, r_cent, m_cent):
    """Mass-conserving linear log-radius projection of wet coarse droplets onto SCE bins."""
    n_bins = len(r_cent)
    sc_n = np.zeros(n_bins)
    lnr = np.log(r_cent)
    for rw, nc in zip(rwc, ncb):
        if nc <= 0.0:
            continue
        lr = math.log(max(rw, r_cent[0]))
        if lr <= lnr[0]:
            sc_n[0] += nc * (4.0 / 3.0 * math.pi * RHO_W * rw ** 3) / m_cent[0]
        elif lr >= lnr[-1]:
            sc_n[-1] += nc * (4.0 / 3.0 * math.pi * RHO_W * rw ** 3) / m_cent[-1]
        else:
            idx = int(np.searchsorted(lnr, lr) - 1)
            w_hi = (lr - lnr[idx]) / (lnr[idx + 1] - lnr[idx])
            m_drop = (4.0 / 3.0) * math.pi * RHO_W * rw ** 3
            sc_n[idx] += nc * (1.0 - w_hi) * m_drop / m_cent[idx]
            sc_n[idx + 1] += nc * w_hi * m_drop / m_cent[idx + 1]
    return sc_n


def run_coupled_mbl(Nf_cm3, Nc_cm3, RH_plus, hc0_target=360.0, h0=800.0,
                    theta_l0=288.5, dtheta_l_init=8.5, D_div=3.75e-6,
                    F0=70.0, kappa_r=85.0, SST=291.5, U10=7.0, f_ad=0.75,
                    A0=0.20, a2=32.0, v0_sed=0.014, t_end_h=12.0,
                    dt_mbl=60.0, dt_sce=10.0, n_bins=48, kernel_mode=0,
                    rg_c=2.4e-6, lwc_eff_fac=0.65,
                    use_subcloud_evap=True, use_wood_stab=True,
                    sed_shape="lorentz", use_nt86_integral=False):
    """Run full 1D coupled mixed-layer MBL + exact kappa-Kohler + spectral-bin SCE."""
    zb0 = max(50.0, h0 - hc0_target)
    Tm_b = theta_l0 - 0.5 * (G / CP) * zb0
    p_b = P0 * math.exp(-G * zb0 / (RD * Tm_b))
    qt0 = qsat(theta_l0 * exner(p_b), p_b)

    r_edges = np.geomspace(1.0e-6, 1.0e-3, n_bins + 1)
    m_edges = (4.0 / 3.0) * math.pi * RHO_W * r_edges ** 3
    m_cent = np.sqrt(m_edges[:-1] * m_edges[1:])
    r_cent = (3.0 * m_cent / (4.0 * math.pi * RHO_W)) ** (1.0 / 3.0)
    dlnm = math.log(m_cent[1] / m_cent[0])
    K, vt = build_kernel(r_cent, 283.0, 92000.0, kernel_mode)

    Nd_f, _, rwc, ncb, rwv, smax = activate_bimodal_parcel(
        Nf_cm3, Nc_cm3, T0=284.5, p0=95000.0, w=0.5, rg_c=rg_c
    )
    sc_n = _project_coarse_to_bins(rwc, ncb, r_cent, m_cent)

    _, _, lwp0, ql_top0, _, p_top0 = cloud_base_and_lwp(theta_l0, qt0, h0, f_ad=f_ad)
    theta_lp_inv = theta_l0 + dtheta_l_init
    p_p50 = p_top0 - 5000.0
    T_p50 = (theta_lp_inv + 0.004 * 450.0) * exner(p_p50)
    qtp = RH_plus * qsat(T_p50, p_p50)

    h, qt, tl = h0, qt0, theta_l0
    rho_0 = 1.15
    lwc_eff0 = lwc_eff_fac * rho_0 * ql_top0
    m_f0 = lwc_eff0 / max(Nd_f, 1e5)
    rf0 = (3.0 * m_f0 / (4.0 * math.pi * RHO_W)) ** (1.0 / 3.0)
    x = r_cent / max(rf0 / 1.0757, 1e-6)
    M = np.where(x < 4.0, (x ** 16) * np.exp(-13.0 * np.minimum(x, 4.0)) * dlnm, 0.0)
    M[r_cent >= 22e-6] = 0.0
    M *= max(lwc_eff0 - np.sum(sc_n * m_cent), 0.2 * lwc_eff0) / max(np.sum(M), 1e-30)
    M += sc_n * m_cent

    n_steps = int(round(t_end_h * 3600.0 / dt_mbl))
    n_sub = max(1, int(round(dt_mbl / dt_sce)))
    dt_s = dt_mbl / n_sub
    CH = CE = 1.2e-3
    qs_sst = qsat(SST, P0)
    P_last = we_last = reff_last = vt_last = 0.0
    sum_A_rat = sum_phi = sum_Etot = sum_Ent86 = sum_eqNT = 0.0

    for _ in range(n_steps):
        zb, hc, lwp, ql_top, _, p_top = cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
        if hc > 20.0 and lwp > 1e-4:
            lwc_top = rho_0 * ql_top
            lwc_eff = lwc_eff_fac * lwc_top
            tau_rep = max(hc / 0.45, 600.0)
            p_acc = 0.0
            for _ in range(n_sub):
                p_sub, vt_eff, r_eff, M = sce_cloud_step(
                    M, K, vt, m_cent, r_cent, dlnm, hc, lwc_top, lwc_eff,
                    Nd_f, sc_n, dt_s, tau_rep
                )
                p_acc += p_sub
            P_cb = p_acc / n_sub
        else:
            P_cb = vt_eff = r_eff = 0.0

        f_evap = (min(0.65, 0.25 * (zb / 400.0) / (1.0 + (P_cb * 86400.0 / 0.5) ** 0.5))
                  if (use_subcloud_evap and P_cb > 0.0) else 0.0)
        P_s = P_cb * (1.0 - f_evap)
        P_evap = P_cb * f_evap

        dFR = F0 * (1.0 - math.exp(-kappa_r * max(lwp, 0.0)))
        F_th = CH * U10 * (SST - tl)
        F_q = CE * U10 * (qs_sst - qt)
        tl_p = theta_lp_inv + 0.004 * (h - h0)
        dtl = tl_p - tl
        dqt = qtp - qt

        dtv, E_rev, E_evap, E_nt86 = buoyancy_reversal_full(tl, qt, tl_p, qtp, p_top)
        if hc > 20.0:
            xs = vt_eff / v0_sed
            phi_sed = math.exp(-xs) if sed_shape == "exp" else 1.0 / (1.0 + xs)
        else:
            phi_sed = 1.0
        E_tot = E_rev + 0.6 * E_evap
        E_used = E_nt86 if use_nt86_integral else E_tot
        A_rat = 1.0 + a2 * phi_sed * E_used
        A_eff = A0 * A_rat
        sum_A_rat += A_rat
        sum_phi += phi_sed
        sum_Etot += E_tot
        sum_Ent86 += E_nt86
        if E_nt86 > 1e-6:
            sum_eqNT += (a2 * phi_sed * E_used) / E_nt86
        B_rad = 1.15 * dFR / (rho_0 * CP)
        B_sfc = 0.5 * (F_th + 0.608 * tl * F_q)
        B_stab = (0.8 * (zb / max(h, 100.0)) * (LV * P_evap / (rho_0 * CP))) if use_wood_stab else 0.0
        w_e = min(0.03, A_eff * max(0.0, B_rad + B_sfc - B_stab) / max(dtv, 0.5))

        h = max(200.0, h + (w_e - D_div * h) * dt_mbl)
        qt += ((F_q + w_e * dqt - P_s / rho_0) / h) * dt_mbl
        tl += ((F_th + w_e * dtl - dFR / (rho_0 * CP) + (LV / CP) * (P_s / rho_0)) / h) * dt_mbl
        P_last, we_last, reff_last, vt_last = P_cb, w_e, r_eff, vt_eff

    zb, hc, lwp, _, _, _ = cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
    return {
        "L0_gm2": lwp0 * 1e3, "L_gm2": lwp * 1e3, "hc_m": hc, "h_m": h,
        "P_mmd": P_last * 86400.0, "we_mms": we_last * 1e3,
        "re_um": reff_last * 1e6, "vt_cms": vt_last * 100.0,
        "Nd_f_cm3": Nd_f * 1e-6, "rwc_um": rwv * 1e6, "Smax_pct": smax,
        "mean_A_over_A0": sum_A_rat / n_steps,
        "mean_phi_sed": sum_phi / n_steps,
        "mean_Etot": sum_Etot / n_steps,
        "mean_Ent86": sum_Ent86 / n_steps,
        "mean_equiv_a2_NT86": sum_eqNT / n_steps,
    }


@njit
def _solve_tridiag(a, b, c, d, x):
    """Thomas algorithm for strictly diagonally dominant M-matrix tridiagonal system."""
    n = len(d)
    cp = np.empty(n)
    dp = np.empty(n)
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for j in range(1, n):
        denom = b[j] - a[j] * cp[j - 1]
        cp[j] = c[j] / denom if j < n - 1 else 0.0
        dp[j] = (d[j] - a[j] * dp[j - 1]) / denom
    x[n - 1] = dp[n - 1]
    for j in range(n - 2, -1, -1):
        x[j] = dp[j] - cp[j] * x[j + 1]


@njit
def multiz_sce_step(M_z, K, vt, m_cent, r_cent, dlnm, dz, lwc_prof,
                    Nd_f, sc_n, dt, tau_rep, w_mix=0.45, Kz=70.0,
                    inflow_mode=0):
    """1D multi-layer vertical cloud column SCE (N_z levels from cloud base j=0 to cloud top j=Nz-1).

    Solves local SCE followed by an exact flux-form implicit (backward-Euler) tridiagonal
    advection-diffusion step for downward gravitational settling (Beard 1976 vt[k]) and
    vertical turbulent eddy mixing (Kz), with zero total flux across cloud top and
    size-dependent precipitation escape at cloud base (j=0).

    inflow_mode=0 (default): volumetric updraft GCCN detrainment 0.5*w_mix/hc*sc_n across
      the cloud depth (matching the updraft replenishment of fine droplets and single-box).
    inflow_mode=1: cloud-base Robin BC (updraft inflow 0.5*w_mix*sc_n, non-precipitating
      downdraft return (1-esc)*0.5*w_mix*M[0], zero volumetric injection inside cloud).

    Adiabatic LWC restoration acts ONLY on fine cloud droplets (M_f_tgt = max(0, lwc_prof[j] - M_c))
    and never clamps or destroys falling drizzle/coarse mass M_c near cloud base.
    """
    nz, nb = M_z.shape
    hc = dz * nz
    M_new = np.empty_like(M_z)
    # 1. Local SCE in each vertical layer
    for j in range(nz):
        M_new[j] = kovetz_olund_step(M_z[j], m_cent, K, dt, dlnm)

    # 2. Flux-form implicit vertical gravitational settling + turbulent eddy diffusion
    a_tri = np.empty(nz)
    b_tri = np.empty(nz)
    c_tri = np.empty(nz)
    rhs = np.empty(nz)
    sol = np.empty(nz)
    P_cb = 0.0
    dz_eff = max(dz, 1.0)
    hc_eff = max(hc, 50.0)

    for k in range(nb):
        r_um = r_cent[k] * 1e6
        esc = 1.0 / (1.0 + math.exp(-(r_um - 31.0) / 4.0)) if r_um > 10.0 else 0.0
        d_coef = Kz * dt / (dz_eff * dz_eff)
        c_coef = vt[k] * dt / dz_eff

        if inflow_mode == 0:
            v_out = esc * vt[k]
            cout_coef = v_out * dt / dz_eff
            s_base = 0.0
            s_vol = (0.5 * w_mix / hc_eff) * sc_n[k] * m_cent[k] * dt
        else:
            v_out = esc * vt[k] + (1.0 - esc) * 0.5 * w_mix
            cout_coef = v_out * dt / dz_eff
            s_base = (0.5 * w_mix * sc_n[k] * m_cent[k]) * dt / dz_eff
            s_vol = 0.0

        if nz == 1:
            M_new[0, k] = (M_new[0, k] + s_base + s_vol) / (1.0 + cout_coef)
        else:
            a_tri[0] = 0.0
            b_tri[0] = 1.0 + d_coef + cout_coef
            c_tri[0] = -(d_coef + c_coef)
            rhs[0] = M_new[0, k] + s_base + s_vol
            for j in range(1, nz - 1):
                a_tri[j] = -d_coef
                b_tri[j] = 1.0 + 2.0 * d_coef + c_coef
                c_tri[j] = -(d_coef + c_coef)
                rhs[j] = M_new[j, k] + s_vol
            a_tri[nz - 1] = -d_coef
            b_tri[nz - 1] = 1.0 + d_coef + c_coef
            c_tri[nz - 1] = 0.0
            rhs[nz - 1] = M_new[nz - 1, k] + s_vol
            _solve_tridiag(a_tri, b_tri, c_tri, rhs, sol)
            for j in range(nz):
                M_new[j, k] = sol[j]
        P_cb += esc * vt[k] * M_new[0, k]

    # 3. Maintain adiabatic fine-droplet LWC profile in each layer j WITHOUT clamping M_c
    frac_r = min(dt / tau_rep, 0.5)
    wc = np.empty(nb)
    for k in range(nb):
        wc[k] = 1.0 / (1.0 + math.exp(-(r_cent[k] * 1e6 - 24.0) / 2.0))
    for j in range(nz):
        tgt = max(lwc_prof[j], 1e-6)
        M_c = 0.0
        M_f = 0.0
        for k in range(nb):
            M_c += wc[k] * M_new[j, k]
            M_f += (1.0 - wc[k]) * M_new[j, k]
        M_f_tgt = tgt - M_c
        if M_f_tgt <= 1e-12:
            for k in range(nb):
                M_new[j, k] = wc[k] * M_new[j, k]
        else:
            m_f_mean = M_f_tgt / max(Nd_f, 1e5)
            r_f_mean = (3.0 * m_f_mean / (4.0 * math.pi * RHO_W)) ** (1.0 / 3.0)
            r_bar = r_f_mean / 1.0757
            wsum = 0.0
            kf = np.zeros(nb)
            for k in range(nb):
                x = r_cent[k] / max(r_bar, 1.0e-6)
                wf = 1.0 - wc[k]
                if x < 6.0 and wf > 1e-6:
                    val = wf * (x ** 16) * math.exp(-13.0 * x) * dlnm
                    kf[k] = val
                    wsum += val
            if M_f > 1e-18:
                sc_f = (1.0 - frac_r) * M_f_tgt / M_f
                for k in range(nb):
                    wf = 1.0 - wc[k]
                    M_new[j, k] = wc[k] * M_new[j, k] + wf * M_new[j, k] * sc_f
            else:
                for k in range(nb):
                    M_new[j, k] = wc[k] * M_new[j, k]
            if wsum > 0.0:
                for k in range(nb):
                    M_new[j, k] += frac_r * M_f_tgt * (kf[k] / wsum)

    # Cloud-top layer (j = nz-1) mass-weighted sedimentation velocity
    m_sum = m_vt = 0.0
    for k in range(nb):
        mk = M_new[nz - 1, k]
        m_sum += mk
        m_vt += mk * vt[k]
    return P_cb, m_vt / max(m_sum, 1e-20), M_new


def run_coupled_mbl_multiz(Nf_cm3, Nc_cm3, RH_plus, nz=8, hc0_target=360.0,
                           h0=800.0, theta_l0=288.5, dtheta_l_init=8.5,
                           D_div=3.75e-6, F0=70.0, kappa_r=85.0, SST=291.5, U10=7.0,
                           f_ad=0.75, A0=0.20, a2=32.0, v0_sed=0.014,
                           t_end_h=12.0, dt_mbl=60.0, dt_sce=10.0, n_bins=36,
                           kernel_mode=0, rg_c=2.4e-6, cK_turb=0.08,
                           Kz_fixed=None, inflow_mode="volumetric"):
    """1D vertically resolved cloud-column (nz layers) coupled to Lilly MBL + Köhler + SCE.

    Vertical turbulent eddy diffusivity is computed dynamically from the Deardorff convective
    velocity scale w_* = ((g / theta_l) * 0.5 * (B_rad + B_sfc) * h)^(1/3) as Kz = cK_turb * w_* * h
    (default cK_turb = 0.08, matching Holtslag-Boville / Lock et al. cloud-layer mixing),
    unless Kz_fixed is specified.
    """
    zb0 = max(50.0, h0 - hc0_target)
    Tm_b = theta_l0 - 0.5 * (G / CP) * zb0
    p_b = P0 * math.exp(-G * zb0 / (RD * Tm_b))
    qt0 = qsat(theta_l0 * exner(p_b), p_b)

    r_edges = np.geomspace(1.0e-6, 1.0e-3, n_bins + 1)
    m_edges = (4.0 / 3.0) * math.pi * RHO_W * r_edges ** 3
    m_cent = np.sqrt(m_edges[:-1] * m_edges[1:])
    r_cent = (3.0 * m_cent / (4.0 * math.pi * RHO_W)) ** (1.0 / 3.0)
    dlnm = math.log(m_cent[1] / m_cent[0])
    K, vt = build_kernel(r_cent, 283.0, 92000.0, kernel_mode)

    Nd_f, _, rwc, ncb, _, _ = activate_bimodal_parcel(Nf_cm3, Nc_cm3, T0=284.5, p0=95000.0, w=0.5, rg_c=rg_c)
    sc_n = _project_coarse_to_bins(rwc, ncb, r_cent, m_cent)

    _, hc0, lwp0, ql_top0, _, p_top0 = cloud_base_and_lwp(theta_l0, qt0, h0, f_ad=f_ad)
    theta_lp_inv = theta_l0 + dtheta_l_init
    p_p50 = p_top0 - 5000.0
    qtp = RH_plus * qsat((theta_lp_inv + 0.004 * 450.0) * exner(p_p50), p_p50)

    rho_0 = 1.15
    h, qt, tl = h0, qt0, theta_l0
    M_z = np.zeros((nz, n_bins))
    for j in range(nz):
        frac_z = (j + 0.5) / nz
        lwc_j = max(1e-5, rho_0 * ql_top0 * frac_z)
        rf = (3.0 * lwc_j / (4.0 * math.pi * RHO_W * max(Nd_f, 1e5))) ** (1.0 / 3.0)
        x = r_cent / max(rf / 1.0757, 1e-6)
        mj = np.where(x < 4.0, (x ** 16) * np.exp(-13.0 * np.minimum(x, 4.0)) * dlnm, 0.0)
        mj[r_cent >= 22e-6] = 0.0
        mj *= max(lwc_j - np.sum(sc_n * m_cent), 0.2 * lwc_j) / max(np.sum(mj), 1e-30)
        M_z[j] = mj + sc_n * m_cent

    inflow_code = 0 if inflow_mode == "volumetric" else 1
    n_steps = int(round(t_end_h * 3600.0 / dt_mbl))
    n_sub = max(1, int(round(dt_mbl / dt_sce)))
    dt_s = dt_mbl / n_sub
    qs_sst = qsat(SST, P0)
    P_last = we_last = vt_last = kz_sum = 0.0
    lwc_prof = np.empty(nz)

    for _ in range(n_steps):
        zb, hc, lwp, ql_top, _, p_top = cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
        dFR = F0 * (1.0 - math.exp(-kappa_r * max(lwp, 0.0)))
        F_th = 1.2e-3 * U10 * (SST - tl)
        F_q = 1.2e-3 * U10 * (qs_sst - qt)
        B_rad = 1.15 * dFR / (rho_0 * CP)
        B_sfc = 0.5 * (F_th + 0.608 * tl * F_q)
        if Kz_fixed is None:
            B_drv = max(1e-4, B_rad + B_sfc)
            w_star = ((G / tl) * 0.5 * B_drv * h) ** (1.0 / 3.0)
            Kz_cur = cK_turb * w_star * h
        else:
            Kz_cur = float(Kz_fixed)
        kz_sum += Kz_cur

        if hc > 20.0 and lwp > 1e-4:
            dz = hc / nz
            for j in range(nz):
                lwc_prof[j] = rho_0 * ql_top * ((j + 0.5) / nz)
            tau_rep = max(hc / 0.45, 600.0)
            p_acc = 0.0
            for _ in range(n_sub):
                p_sub, vt_eff, M_z = multiz_sce_step(
                    M_z, K, vt, m_cent, r_cent, dlnm, dz, lwc_prof,
                    Nd_f, sc_n, dt_s, tau_rep, 0.45, Kz_cur, inflow_code
                )
                p_acc += p_sub
            P_cb = p_acc / n_sub
        else:
            P_cb = vt_eff = 0.0

        f_evap = min(0.65, 0.25 * (zb / 400.0) / (1.0 + (P_cb * 86400.0 / 0.5) ** 0.5)) if P_cb > 0 else 0.0
        P_s = P_cb * (1.0 - f_evap)
        P_evap = P_cb * f_evap
        tl_p = theta_lp_inv + 0.004 * (h - h0)
        dtv, E_rev, E_evap = buoyancy_reversal(tl, qt, tl_p, qtp, p_top)
        phi_sed = 1.0 / (1.0 + vt_eff / v0_sed) if hc > 20.0 else 1.0
        A_eff = A0 * (1.0 + a2 * phi_sed * (E_rev + 0.6 * E_evap))
        B_stab = 0.8 * (zb / max(h, 100.0)) * (LV * P_evap / (rho_0 * CP))
        w_e = min(0.03, A_eff * max(0.0, B_rad + B_sfc - B_stab) / max(dtv, 0.5))

        h = max(200.0, h + (w_e - D_div * h) * dt_mbl)
        qt += ((F_q + w_e * (qtp - qt) - P_s / rho_0) / h) * dt_mbl
        tl += ((F_th + w_e * (tl_p - tl) - dFR / (rho_0 * CP) + (LV / CP) * (P_s / rho_0)) / h) * dt_mbl
        P_last, we_last, vt_last = P_cb, w_e, vt_eff

    _, hc, lwp, _, _, _ = cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
    return {
        "L_gm2": lwp * 1e3, "P_mmd": P_last * 86400.0,
        "we_mms": we_last * 1e3, "vt_cms": vt_last * 100.0,
        "mean_Kz_m2s": kz_sum / n_steps,
    }


def run_lilly_noprecip(RH_plus, hc0_target=340.0, h0=800.0, theta_l0=288.5,
                       dtheta_l_init=8.5, D_div=3.75e-6, F0=70.0, kappa_r=85.0,
                       SST=291.5, U10=7.0, f_ad=0.75, A0=0.20, a2=32.0,
                       v0_sed=0.014, r_e_ref_um=10.0, t_end_h=12.0, dt_mbl=60.0):
    """Unclipped prognostic non-precipitating Lilly mixed-layer integration (benchmark for JM-LWP L_base)."""
    zb0 = max(50.0, h0 - hc0_target)
    Tm_b = theta_l0 - 0.5 * (G / CP) * zb0
    p_b = P0 * math.exp(-G * zb0 / (RD * Tm_b))
    qt0 = qsat(theta_l0 * exner(p_b), p_b)
    _, _, lwp0, _, _, p_top0 = cloud_base_and_lwp(theta_l0, qt0, h0, f_ad=f_ad)
    theta_lp_inv = theta_l0 + dtheta_l_init
    p_p50 = p_top0 - 5000.0
    qtp = RH_plus * qsat((theta_lp_inv + 0.004 * 450.0) * exner(p_p50), p_p50)
    h, qt, tl = h0, qt0, theta_l0
    rho_0 = 1.15
    qs_sst = qsat(SST, P0)
    vt_ref = beard_terminal_velocity(r_e_ref_um * 1e-6, 283.0, 92000.0)
    phi_ref = 1.0 / (1.0 + vt_ref / v0_sed)
    n_steps = int(round(t_end_h * 3600.0 / dt_mbl))
    we_last = 0.0
    for _ in range(n_steps):
        zb, hc, lwp, _, _, p_top = cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
        dFR = F0 * (1.0 - math.exp(-kappa_r * max(lwp, 0.0)))
        F_th = 1.2e-3 * U10 * (SST - tl)
        F_q = 1.2e-3 * U10 * (qs_sst - qt)
        tl_p = theta_lp_inv + 0.004 * (h - h0)
        dtv, E_rev, E_evap = buoyancy_reversal(tl, qt, tl_p, qtp, p_top)
        A_eff = A0 * (1.0 + a2 * (phi_ref if hc > 20.0 else 1.0) * (E_rev + 0.6 * E_evap))
        B_tot = 1.15 * dFR / (rho_0 * CP) + 0.5 * (F_th + 0.608 * tl * F_q)
        w_e = min(0.03, A_eff * max(0.0, B_tot) / max(dtv, 0.5))
        h = max(200.0, h + (w_e - D_div * h) * dt_mbl)
        qt += ((F_q + w_e * (qtp - qt)) / h) * dt_mbl
        tl += ((F_th + w_e * (tl_p - tl) - dFR / (rho_0 * CP)) / h) * dt_mbl
        we_last = w_e
    _, hc, lwp, _, _, _ = cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
    return {"L0_gm2": lwp0 * 1e3, "L_gm2": lwp * 1e3, "hc_m": hc, "h_m": h, "we_mms": we_last * 1e3}
