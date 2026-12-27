#!/usr/bin/env python3
"""
PC-002786 Module 1: Generalized coreNFW + Delta W_{bar-DM} energetics,
Shinozaki et al. (2026, arXiv:2601.13868) benchmark verification, empirical
SPARC (Lelli+2016) coreNFW fitting & epsilon_eff calibration, and exact
Pontzen & Governato (2012) impulsive 1-cycle analytic benchmark.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 energetics_and_sparc.py
"""
from __future__ import annotations
import csv, json, math, time
from pathlib import Path
import numpy as np
from scipy import integrate, optimize

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)
SPARC_DIR = DATA / "sparc" if (DATA / "sparc" / "SPARC_Lelli2016c.mrt").exists() else Path(".tmp/PC-002786/sparc")

# Cosmological & physical constants (Planck 2018 flat LambdaCDM; kpc, Msun, erg, km/s)
G_KPC_MSUN_KMS2 = 4.300917270e-6   # kpc (km/s)^2 / Msun
MSUN_G = 1.98847e33
KMS_CMS = 1.0e5
ERG_PER_MSUN_KMS2 = MSUN_G * (KMS_CMS**2)  # 1.98847e43 erg
E51_ERG = 1.0e51
H_VAL = 0.674
OMEGA_M = 0.315
OMEGA_L = 0.685
RHO_CRIT_0 = 2.77536627e2 * (H_VAL**2)  # Msun / kpc^3 (~126.0 Msun/kpc^3)

# SNII yields per Msun formed (Shinozaki et al. 2026, arXiv:2601.13868 Sec. 2.2)
F_SNII = {
    "Chabrier": 14.335e-3,
    "Kroupa":   12.846e-3,
    "Salpeter": 7.4217e-3,
}


def rho_crit_z(z: float) -> float:
    return RHO_CRIT_0 * (OMEGA_M * (1.0 + z)**3 + OMEGA_L)


def r200_kpc(M200: float, z: float = 0.0) -> float:
    return (3.0 * M200 / (4.0 * math.pi * 200.0 * rho_crit_z(z)))**(1.0 / 3.0)


def c200_shinozaki(M200: float) -> float:
    """Shinozaki+2026 (2601.13868) Eq. (9) c200(M200) at z=0."""
    lm = math.log10(M200)
    c0 = 48.29
    return c0 * (1.0 - 0.01863 * lm - 0.008262 * lm**2 + 0.0003651 * lm**3)


def c200_dm14(M200: float, z: float = 0.0) -> float:
    """Dutton & Maccio (2014) Planck-cosmology c200(M200, z) relation (Table 3),
    with physical high-z upturn floor (Diemer & Kravtsov 2015 / Correa+2015):
    DM14's linear b(z) = -0.101 + 0.026*z is only valid for z <= 4 (flips sign above z=3.9
    and drops below 2 at z>=6); for z > 4 we hold z_slope=3.5 and apply floor c_min=3.5."""
    z_eff = min(z, 3.5)
    a = 0.520 + (0.905 - 0.520) * math.exp(-0.617 * (z**1.21))
    b = -0.101 + 0.026 * z_eff
    c_val = 10.0**(a + b * math.log10(M200 * H_VAL / 1.0e12))
    return max(c_val, 3.5)


def psi_nfw_eq16(c: float) -> float:
    """Shinozaki+2026 (2601.13868) Eq. (16): |W_NFW| / (M200 * phi200) = 2 * psi_NFW? Check exact coeff!"""
    f_c = (1.0 + c) * math.log(1.0 + c) - c
    # Note: in Eq. (16), denom is 4 * [ (1+c) ln(1+c) - c ]^2; check:
    # W_NFW = -4pi G int rho M dr = -G M200^2/r200 * c * [c(2+c)-2(1+c)ln(1+c)] / [2 ((1+c)ln(1+c)-c)^2]
    # Wait: check factor of 2! E_vir = W/2 => |E_NFW| = psi_NFW * M200 * phi200 where phi200 = G M200/r200!
    num = c * (c * (2.0 + c) - 2.0 * (1.0 + c) * math.log(1.0 + c))
    den = 4.0 * (f_c * f_c)
    return num / den


def psi_bkt_eq17_fit(M200: float) -> float:
    """Shinozaki+2026 (2601.13868) Eq. (17) cubic fit for psi_BKT(M200)."""
    lm = math.log10(M200)
    a0, a1, a2, a3 = -0.1121, 0.04690, -0.007454, 0.0002226
    return 10.0**(a0 + a1 * lm + a2 * lm**2 + a3 * lm**3)


def nfw_F(x: float | np.ndarray) -> float | np.ndarray:
    return np.log(1.0 + x) - x / (1.0 + x)


def burkert_F(x: float | np.ndarray) -> float | np.ndarray:
    """Exact Burkert enclosed-mass function (2601.13868 Eq. 6): int_0^x y^2/((1+y)(1+y^2)) dy."""
    return 0.25 * np.log(1.0 + x * x) + 0.5 * np.log(1.0 + x) - 0.5 * np.arctan(x)


def burkert_match_eta(c: float, f_loss: float = 0.0) -> float:
    """Solve Shinozaki+2026 Eq. (7) for eta = r_B / r_N matching M_BKT(r200) = (1-f)*M_NFW(r200) & rho_B(r200)=rho_N(r200)."""
    # g(eta) = (c+eta)(c^2+eta^2) / (c (1+c)^2) ? Check rho_B(r200)=rho_N(r200) ratio:
    # rho_N(r) = rho_N0 / (x(1+x)^2), rho_B(r) = rho_B0 / ((1+y)(1+y^2)) with y = x/eta.
    # Equating rho(r200) -> rho_B0/rho_N0 = (1+c/eta)(1+c^2/eta^2) / (c(1+c)^2)
    # Equating M(r200) -> (rho_B0 eta^3 F_B(c/eta)) / (rho_N0 F_N(c)) = (1 - f_loss)
    # => eta^3 * (1+c/eta)(1+c^2/eta^2) / (c(1+c)^2) * F_B(c/eta)/F_N(c) = (1 - f_loss)
    # Note eta^3*(1+c/eta)(1+c^2/eta^2) = (eta+c)*(eta^2+c^2) ! Exact match to Eq. (7)!
    def resid(eta):
        y = c / eta
        rho_ratio = (c + eta) * (c * c + eta * eta) / (c * (1.0 + c)**2)
        return rho_ratio * float(burkert_F(y)) / float(nfw_F(c)) - (1.0 - f_loss)
    return optimize.brentq(resid, 0.05, 10.0)


def exact_nfw_W_virial(M200: float, c: float, z: float = 0.0) -> float:
    """Exact |W_NFW| via direct integral int_0^{r200} 4pi r^2 rho (GM/r) dr [Msun (km/s)^2] -> compare 2*psi_NFW."""
    R = r200_kpc(M200, z)
    rs = R / c
    Fc = float(nfw_F(c))
    # Direct integration of 0.5 * G * M^2(r) / r^2 dr + surface term 0.5 * G M200^2 / R (Wait: check BT08 Eq. 2.17!)
    # W = -int_0^R G M(r) dM(r) / r = -(G M^2/(2R) + 0.5 int_0^R G M^2(r)/r^2 dr) (by parts!)
    def ig(r):
        x = r / rs
        Mr = M200 * float(nfw_F(x)) / Fc
        return 0.5 * G_KPC_MSUN_KMS2 * (Mr * Mr) / (r * r)
    I, _ = integrate.quad(ig, 0.0, R, epsabs=0.0, epsrel=1e-9, limit=200)
    # Surface term cancels in Delta W when M(R) is fixed, so BT08 Eq. (2.24) gives W_int = -0.5 int G M^2/r^2 dr - 0.5 G M^2/R
    return I + 0.5 * G_KPC_MSUN_KMS2 * M200 * M200 / R


def exact_burkert_psi(M200: float, c: float, z: float = 0.0) -> tuple[float, float]:
    """Compute exact psi_BKT = |E_BKT|/(M200*phi200) = |W_BKT|/(2 M200 phi200) and eta."""
    R = r200_kpc(M200, z)
    eta = burkert_match_eta(c, 0.0)
    rB = eta * (R / c)
    FB = float(burkert_F(R / rB))
    def ig(r):
        Mr = M200 * float(burkert_F(r / rB)) / FB
        return 0.5 * G_KPC_MSUN_KMS2 * (Mr * Mr) / (r * r)
    I, _ = integrate.quad(ig, 0.0, R, epsabs=0.0, epsrel=1e-9, limit=200)
    W_abs = I + 0.5 * G_KPC_MSUN_KMS2 * M200 * M200 / R
    phi200 = G_KPC_MSUN_KMS2 * M200 / R
    return 0.5 * W_abs / (M200 * phi200), eta


def corenfw_delta_W_DM(M200: float, c: float, r_c: float, n: float, z: float = 0.0) -> tuple[float, float, float]:
    """
    Exact Mancera Pina+2026 (2609.25220) Eq. (10):
      Delta W_DM = -0.5 * int_0^{R200} G (M_cNFW^2(r) - M_NFW^2(r)) / r^2 dr  [Msun (km/s)^2]
    Also returns |W_NFW| and R200. Normalize M_cNFW so M_cNFW(R200) = M200 exactly.
    """
    if n <= 1.0e-12:
        R = r200_kpc(M200, z)
        return 0.0, exact_nfw_W_virial(M200, c, z), R
    R = r200_kpc(M200, z)
    rs = R / c
    Fc = float(nfw_F(c))
    # Exact boundary normalization so M_cNFW(R200) = M200 (usually tanh^n(R/rc) > 0.999)
    log_t_edge = math.log(math.tanh(R / r_c))
    def ig_dW(r):
        x = r / rs
        M_nfw = M200 * float(nfw_F(x)) / Fc
        th = math.tanh(r / r_c)
        if th <= 0.0:
            diff_fac = -1.0
        else:
            diff_fac = math.expm1(2.0 * n * (math.log(th) - log_t_edge))
        return -0.5 * G_KPC_MSUN_KMS2 * (M_nfw * M_nfw * diff_fac) / (r * r)
    # Split integration around r_c for high precision
    pts = [p for p in [0.1 * r_c, r_c, 3.0 * r_c, rs] if 0.0 < p < R]
    dW, _ = integrate.quad(ig_dW, 0.0, R, points=sorted(pts), epsabs=0.0, epsrel=1e-9, limit=250)
    # Virial energy |E_NFW| = 0.5 |W_NFW|
    phi200 = G_KPC_MSUN_KMS2 * M200 / R
    W_nfw_abs = 2.0 * psi_nfw_eq16(c) * M200 * phi200
    return dW, W_nfw_abs, R


def corenfw_rho_enclosed(r: np.ndarray, M200: float, c: float, r_c: float, n: float, z: float = 0.0):
    """Return (M_cNFW(r), rho_cNFW(r)) matching M200 at R200."""
    R = r200_kpc(M200, z)
    rs = R / c
    Fc = float(nfw_F(c))
    rho_s = M200 / (4.0 * math.pi * (rs**3) * Fc)
    x = r / rs
    M_nfw = M200 * nfw_F(x) / Fc
    rho_nfw = rho_s / (x * (1.0 + x)**2)
    if n <= 0.0:
        return M_nfw, rho_nfw
    u = r / r_c
    th = np.tanh(u)
    fn = th**n
    # Normalization at R200
    t_edge = math.tanh(R / r_c) ** n
    # Exact Read+2016 Eq. (18): rho_cNFW = f^n rho_NFW + (n f^(n-1) (1-f^2) / (4pi r^2 r_c)) * M_NFW
    sech2 = 1.0 - th * th
    # Avoid 0^(n-1) singularity when u is tiny: tanh(u) ~ u
    fn_m1 = np.where(u < 1e-6, u**(n - 1.0), th**(n - 1.0)) if n < 1.0 else th**(n - 1.0)
    rho_c = (fn * rho_nfw + (n * fn_m1 * sech2 / (4.0 * math.pi * r * r * r_c)) * M_nfw) / t_edge
    return M_nfw * fn / t_edge, rho_c


def corenfw_delta_W_bar_DM(M200: float, c: float, r_c: float, n: float,
                           M_bar: float, a_bar: float, z: float = 0.0) -> float:
    """
    Exact Mancera Pina+2026 (2609.25220) Eq. (11) for a spherical Hernquist baryonic potential:
      Phi_bar(r) = -G M_bar / (r + a_bar),  r_half_3D = (1 + sqrt(2)) a_bar.
      Delta W_{bar-DM} = int_0^{R200} 4 pi r^2 (rho_cNFW(r) - rho_NFW(r)) Phi_bar(r) dr.
    """
    if n <= 0.0 or M_bar <= 0.0:
        return 0.0
    R = r200_kpc(M200, z)
    rg = np.geomspace(1e-4 * min(r_c, a_bar), R, 1200)
    _, rho_c = corenfw_rho_enclosed(rg, M200, c, r_c, n, z)
    _, rho_n = corenfw_rho_enclosed(rg, M200, c, r_c, 0.0, z)
    phi_b = -G_KPC_MSUN_KMS2 * M_bar / (rg + a_bar)
    ig = 4.0 * math.pi * (rg**2) * (rho_c - rho_n) * phi_b
    return float(np.trapezoid(ig, rg))


def r_half_star_kpc(M_star: float) -> float:
    """Empirical dwarf 3D half-light radius r_{1/2}(M_*) [kpc] (smoothly joining UFDs to SPARC dwarfs)."""
    # Fits Simon (2019) UFDs (~0.04-0.25 kpc at 1e3-1e5 Msun) & Read+17 / McConnachie dSphs (~0.3-0.8 kpc at 1e6-1e7) & Lelli dwarfs (~1-3 kpc at 1e8-1e9)
    # 2D R_e ~ 0.18 * (M_*/1e5)^0.24 kpc (floor 0.03 kpc), r_{1/2,3D} ~ 1.33 * R_e
    R_e = max(0.03, 0.18 * ((max(M_star, 1.0) / 1.0e5)**0.24))
    return 1.33 * R_e


# ---------------------------------------------------------------------------
# SPARC Parsing & coreNFW Fitting
# ---------------------------------------------------------------------------
def load_sparc():
    """Parse SPARC_Lelli2016c.mrt and MassModels_Lelli2016c.mrt (whitespace-delimited tokens)."""
    gal = {}
    lines = (SPARC_DIR / "SPARC_Lelli2016c.mrt").read_text().splitlines()
    for ln in lines:
        toks = ln.split()
        if len(toks) < 19:
            continue
        try:
            D = float(toks[2])
            Inc = float(toks[5])
            L36 = float(toks[7]) * 1.0e9   # Lsun
            Reff = float(toks[9])
            MHI = float(toks[13]) * 1.0e9  # Msun
            Vflat = float(toks[15])
            Q = int(toks[17])
        except ValueError:
            continue
        name = toks[0]
        gal[name] = {
            "name": name, "D": D, "Inc": Inc, "L36": L36, "Reff": Reff,
            "MHI": MHI, "Vflat": Vflat, "Q": Q, "rc": [],
        }
    lines2 = (SPARC_DIR / "MassModels_Lelli2016c.mrt").read_text().splitlines()
    for ln in lines2:
        toks = ln.split()
        if len(toks) < 8:
            continue
        name = toks[0]
        if name not in gal:
            continue
        try:
            R = float(toks[2])
            Vobs = float(toks[3])
            eV = float(toks[4])
            Vgas = float(toks[5])
            Vdisk = float(toks[6])
            Vbul = float(toks[7])
        except ValueError:
            continue
        gal[name]["rc"].append((R, Vobs, max(eV, 0.5), Vgas, Vdisk, Vbul))
    return gal


def fit_sparc_sample(gal: dict, ml_disk: float = 0.5, eta: float = 1.75,
                     n_max: float = 1.0, vflat_max: float = 150.0):
    """
    Fit coreNFW + fixed baryons (Upsilon_[3.6]=ml_disk, Upsilon_bul=1.4*ml_disk, 1.33*HI gas)
    to SPARC Q<=2, Inc>=30 deg, N_pts>=5 galaxies with V_max <= vflat_max.
    Apply mild DM14 c(M200, z=0) log-normal prior (sigma_log10_c = 0.11 dex).
    """
    rows = []
    for name, g in sorted(gal.items()):
        if g["Q"] > 2 or g["Inc"] < 30.0 or len(g["rc"]) < 5:
            continue
        arr = np.array(g["rc"], float)
        R, Vobs, eV, Vgas, Vdisk, Vbul = arr.T
        if np.max(Vobs) > vflat_max or np.max(Vobs) <= 0.0:
            continue
        Vbar2 = Vgas * np.abs(Vgas) + ml_disk * (Vdisk**2) + (1.4 * ml_disk) * (Vbul**2)
        M_star = ml_disk * g["L36"]
        M_gas = 1.33 * g["MHI"]
        r_half_3d = max(0.05, 1.33 * max(g["Reff"], 0.1))
        r_c_fixed = eta * r_half_3d

        # Fit 1: Pure NFW (log10 M200, log10 c200)
        def res_nfw(p):
            lm, lc = p
            M2 = 10.0**lm
            c2 = 10.0**lc
            M_enc, _ = corenfw_rho_enclosed(R, M2, c2, r_c_fixed, 0.0, 0.0)
            Vdm2 = G_KPC_MSUN_KMS2 * M_enc / R
            Vmod = np.sqrt(np.maximum(Vbar2 + Vdm2, 0.0))
            prior = (lc - math.log10(c200_dm14(M2, 0.0))) / 0.11
            return np.append((Vmod - Vobs) / eV, prior)

        lm0 = max(8.5, min(12.5, math.log10(max(M_star, 1e6)) + 2.3))
        lc0 = math.log10(c200_dm14(10.0**lm0, 0.0))
        sol_nfw = optimize.least_squares(res_nfw, [lm0, lc0], bounds=([8.0, 0.3], [13.5, 1.7]))
        chi2_nfw = float(np.sum(sol_nfw.fun[:-1]**2))

        # Fit 2: coreNFW (log10 M200, log10 c200, n in [0, n_max]) with fixed r_c = eta * r_{1/2}
        def res_cnfw(p):
            lm, lc, n_val = p
            M2 = 10.0**lm
            c2 = 10.0**lc
            M_enc, _ = corenfw_rho_enclosed(R, M2, c2, r_c_fixed, n_val, 0.0)
            Vdm2 = G_KPC_MSUN_KMS2 * M_enc / R
            Vmod = np.sqrt(np.maximum(Vbar2 + Vdm2, 0.0))
            prior = (lc - math.log10(c200_dm14(M2, 0.0))) / 0.11
            return np.append((Vmod - Vobs) / eV, prior)

        sol_c = optimize.least_squares(res_cnfw, [sol_nfw.x[0], sol_nfw.x[1], 0.5],
                                       bounds=([8.0, 0.3, 0.0], [13.5, 1.7, n_max]))
        M2_f, c2_f, n_f = 10.0**sol_c.x[0], 10.0**sol_c.x[1], float(sol_c.x[2])
        chi2_c = float(np.sum(sol_c.fun[:-1]**2))
        dof = max(len(R) - 3, 1)
        red_chi2 = chi2_c / dof

        # Compute exact Delta W_DM and Delta W_{bar-DM} (using observed stellar+gas potential modeled via Hernquist)
        dW_dm, W_nfw_abs, R2 = corenfw_delta_W_DM(M2_f, c2_f, r_c_fixed, n_f, 0.0)
        M_bar = M_star + M_gas
        a_bar = r_half_3d / (1.0 + math.sqrt(2.0))
        dW_bdm = corenfw_delta_W_bar_DM(M2_f, c2_f, r_c_fixed, n_f, M_bar, a_bar, 0.0)
        dW_tot = max(dW_dm + dW_bdm, 0.0)
        E_core_erg = 0.5 * dW_tot * ERG_PER_MSUN_KMS2
        E_sn_erg = E51_ERG * F_SNII["Chabrier"] * max(M_star, 1.0)
        eps_eff = E_core_erg / max(E_sn_erg, 1e-30)

        rows.append({
            "name": name, "Q": g["Q"], "N_pts": len(R), "R_min_kpc": float(R.min()),
            "V_max_kms": float(Vobs.max()), "M_star_Msun": M_star, "M_gas_Msun": M_gas,
            "r_half_3d_kpc": r_half_3d, "r_c_kpc": r_c_fixed,
            "M200_nfw": float(10.0**sol_nfw.x[0]), "c200_nfw": float(10.0**sol_nfw.x[1]), "chi2_nfw": chi2_nfw,
            "M200_cnfw": M2_f, "c200_cnfw": c2_f, "n_cnfw": n_f, "chi2_cnfw": chi2_c, "red_chi2": red_chi2,
            "dchi2_gain": chi2_nfw - chi2_c,
            "dW_dm_erg": dW_dm * ERG_PER_MSUN_KMS2,
            "dW_bar_dm_erg": dW_bdm * ERG_PER_MSUN_KMS2,
            "eps_eff": eps_eff,
        })
    return rows


# ---------------------------------------------------------------------------
# Pontzen & Governato (2012) Exact 1-Cycle Impulsive Benchmark
# ---------------------------------------------------------------------------
def verify_pontzen_governato_1cycle():
    """
    Verify exact PG12 1-cycle energy shift for a 1D radial/isotropic harmonic potential
    (Phi = 0.5 * w^2 * r^2) experiencing an instantaneous blowout + reaccretion:
      w0 -> w1 (instant) -> wait T_out -> w0 (instant).
    Check exact analytic Delta E / E_0 = 0.5 * (w0/w1 - w1/w0)^2 * sin^2(w1*T_out)
    (phase-averaged: 0.25 * (w0/w1 - w1/w0)^2!) vs symplectic leapfrog!
    """
    w0 = 1.0
    w1 = 0.7  # ~50% central mass removed
    T_out = math.pi / (2.0 * w1)  # quarter-period at w1: max energy gain!
    # Analytic for arbitrary initial phase (r0 = cos(phi), v0 = -w0*sin(phi)) averaged over phi:
    # After instant drop to w1: r(t) = r0 cos(w1 t) + (v0/w1) sin(w1 t), v(t) = -r0 w1 sin(w1 t) + v0 cos(w1 t)
    # After instant jump back to w0: E_f = 0.5*(v(T)^2 + w0^2 r(T)^2).
    # Phase average (<r0^2>=0.5, <v0^2>=0.5 w0^2, <r0 v0>=0):
    # <E_f>/E0 - 1 = 0.5 * (w0/w1 - w1/w0)^2 * sin^2(w1*T_out) !
    dE_analytic = 0.5 * (w0 / w1 - w1 / w0)**2 * (math.sin(w1 * T_out)**2)
    # Leapfrog numerical check with 200 phases & varying tau_ramp/T0
    phis = np.linspace(0.0, 2.0 * math.pi, 400, endpoint=False)
    def run_cycle(tau_ramp):
        dt = 0.001
        r = np.cos(phis)
        v = -w0 * np.sin(phis)
        t_tot = tau_ramp + T_out + tau_ramp
        n_steps = int(round(t_tot / dt))
        def w2_of_t(t):
            if t < tau_ramp:
                s = t / max(tau_ramp, 1e-12)
                return w0**2 + (w1**2 - w0**2) * s
            elif t < tau_ramp + T_out:
                return w1**2
            else:
                s = min((t - tau_ramp - T_out) / max(tau_ramp, 1e-12), 1.0)
                return w1**2 + (w0**2 - w1**2) * s
        # Velocity Verlet
        w2 = w2_of_t(0.0)
        for k in range(n_steps):
            t = k * dt
            v += -0.5 * dt * w2 * r
            r += dt * v
            w2 = w2_of_t(t + dt)
            v += -0.5 * dt * w2 * r
        Ef = 0.5 * (v * v + (w0**2) * r * r)
        return float(np.mean(Ef / 0.5 - 1.0))

    results = {"analytic_impulsive_dE_over_E0": dE_analytic, "ramp_sweep": []}
    for tau_over_T0 in [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0]:
        tau = tau_over_T0 * (2.0 * math.pi / w0)
        dE_num = run_cycle(tau)
        results["ramp_sweep"].append({"tau_over_T0": tau_over_T0, "dE_over_E0": dE_num})
    results["rel_err_impulsive"] = abs(results["ramp_sweep"][0]["dE_over_E0"] - dE_analytic) / dE_analytic
    return results


def main():
    t0 = time.time()
    print("=== PC-002786 Module 1: Energetics, Benchmarks & SPARC Calibration ===")

    # [1] Verify Shinozaki+2026 (2601.13868) Eqs. (9), (16)-(17) & Delta E / |E_NFW| ~ 0.1
    print("\n[1] Shinozaki+2026 (2601.13868) Benchmark Verification:")
    s26_rows = []
    for lm in [8.0, 9.0, 10.0, 11.0, 12.0]:
        M2 = 10.0**lm
        c_s = c200_shinozaki(M2)
        p_nfw_eq16 = psi_nfw_eq16(c_s)
        # Verify Eq. (16) against direct numerical quad of |E_NFW| = 0.5 |W_NFW|
        R = r200_kpc(M2, 0.0)
        phi2 = G_KPC_MSUN_KMS2 * M2 / R
        p_nfw_num = 0.5 * exact_nfw_W_virial(M2, c_s, 0.0) / (M2 * phi2)
        p_bkt_num, eta_b = exact_burkert_psi(M2, c_s, 0.0)
        p_bkt_fit = psi_bkt_eq17_fit(M2)
        dE_frac = (p_nfw_eq16 - p_bkt_num) / p_nfw_eq16  # Delta E / |E_NFW|
        # Critical stellar mass at eps=0.01 (Chabrier)
        dE_erg = (p_nfw_eq16 - p_bkt_num) * M2 * phi2 * ERG_PER_MSUN_KMS2
        M_crit_001 = dE_erg / (0.01 * E51_ERG * F_SNII["Chabrier"])
        s26_rows.append({
            "logM200": lm, "c200_s26": c_s, "psi_nfw_eq16": p_nfw_eq16, "psi_nfw_quad": p_nfw_num,
            "psi_bkt_quad": p_bkt_num, "psi_bkt_eq17": p_bkt_fit, "eta_BKT": eta_b,
            "bkt_fit_rel_err": abs(p_bkt_fit - p_bkt_num) / p_bkt_num,
            "nfw_quad_rel_err": abs(p_nfw_eq16 - p_nfw_num) / p_nfw_num,
            "dE_over_E_NFW": dE_frac, "M_star_crit_eps001": M_crit_001,
        })
        print(f"  logM={lm:.0f} c={c_s:5.2f}: psiN(eq16)={p_nfw_eq16:.4f} (quad err={abs(p_nfw_eq16-p_nfw_num)/p_nfw_num:.2e}), "
              f"psiB={p_bkt_num:.4f} (fit err={abs(p_bkt_fit-p_bkt_num)/p_bkt_num:.3%}), dE/|E_N|={dE_frac:.4f}, M*_crit(1%)={M_crit_001:.2e}")

    # [2] Pontzen & Governato (2012) exact 1-cycle analytic check
    pg12 = verify_pontzen_governato_1cycle()
    print(f"\n[2] PG12 1-cycle benchmark: analytic dE/E0={pg12['analytic_impulsive_dE_over_E0']:.6f}, "
          f"leapfrog rel_err={pg12['rel_err_impulsive']:.2e}")
    for x in pg12["ramp_sweep"]:
        print(f"  tau/T0={x['tau_over_T0']:4.2f}: dE/E0={x['dE_over_E0']:.6f}")

    # [3] SPARC Q<=2 coreNFW fits & empirical epsilon_eff calibration
    print("\n[3] Fitting SPARC Q<=2 (Inc>=30, N>=5, V_max<=150 km/s) with coreNFW + Delta W_{bar-DM}...")
    gal = load_sparc()
    print(f"  Loaded {len(gal)} total SPARC galaxies.")
    sparc_rows = fit_sparc_sample(gal, ml_disk=0.5, eta=1.75, n_max=1.0, vflat_max=150.0)
    # Also ML sensitivity (0.4, 0.7) and eta=1.5 check on core-preferred sample
    cored_good = [r for r in sparc_rows if r["n_cnfw"] >= 0.25 and r["dchi2_gain"] >= 1.0 and r["red_chi2"] < 5.0 and r["eps_eff"] > 0]
    eps_all_pos = [r["eps_eff"] for r in sparc_rows if r["n_cnfw"] >= 0.25 and r["eps_eff"] > 0 and r["eps_eff"] <= 1.0]
    eps_good = [r["eps_eff"] for r in cored_good if r["eps_eff"] <= 1.0]
    print(f"  Fitted {len(sparc_rows)} dwarfs/low-mass disks (V_max<=150 km/s).")
    print(f"  Well-fitted cored (n>=0.25, dchi2>=1, red_chi2<5, eps<=1): N={len(eps_good)}")
    print(f"  SPARC empirical eps_eff (cored, eps<=1, N={len(eps_all_pos)}): "
          f"median={np.median(eps_all_pos):.4f}, IQR=[{np.percentile(eps_all_pos,25):.4f}, {np.percentile(eps_all_pos,75):.4f}], mean={np.mean(eps_all_pos):.4f}")
    if eps_good:
        print(f"  SPARC strict cored (N={len(eps_good)}): "
              f"median={np.median(eps_good):.4f}, IQR=[{np.percentile(eps_good,25):.4f}, {np.percentile(eps_good,75):.4f}], mean={np.mean(eps_good):.4f}")
    # Also test ML=0.4 and 0.7 sensitivity
    sparc_ml = {}
    for ml_v in [0.4, 0.5, 0.7]:
        sr = fit_sparc_sample(gal, ml_disk=ml_v, eta=1.75, n_max=1.0, vflat_max=150.0)
        eg = [r["eps_eff"] for r in sr if r["n_cnfw"] >= 0.25 and r["dchi2_gain"] >= 1.0 and r["red_chi2"] < 5.0 and 0 < r["eps_eff"] <= 1.0]
        sparc_ml[f"ML_{ml_v}"] = {"N": len(eg), "median_eps": float(np.median(eg)) if eg else None,
                                  "p25": float(np.percentile(eg, 25)) if eg else None,
                                  "p75": float(np.percentile(eg, 75)) if eg else None}
        print(f"  ML={ml_v}: strict N={len(eg)}, median eps={np.median(eg):.4f}")
    # Write CSV
    csv_path = OUT / "sparc_corenfw_fits.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sparc_rows[0].keys()))
        w.writeheader()
        w.writerows(sparc_rows)

    # Show fraction of Delta W_{bar-DM} vs Delta W_DM across dwarfs
    bdm_fracs = [r["dW_bar_dm_erg"] / max(r["dW_dm_erg"], 1e-30) for r in cored_good if r["dW_dm_erg"] > 0]
    print(f"  Delta W_bar-DM / Delta W_DM (strict cored): median={np.median(bdm_fracs):.3f}, max={np.max(bdm_fracs):.3f}")

    # [4] Generalized coreNFW + Delta W_{bar-DM} + c(M,z) scatter phase boundary
    print("\n[4] Computing generalized coreNFW + Delta W_{bar-DM} + c(M,z) phase boundaries...")
    logM_grid = np.linspace(7.0, 11.0, 17)
    n_crits = [0.25, 0.5, 0.75, 1.0]
    etas = [1.5, 1.8]
    z_forms = [0.0, 2.0, 6.0, 10.0]
    eps_med_sparc = float(np.median(eps_good)) if eps_good else 0.01
    eps_list = [1e-3, 1e-2, 0.05, 0.10, round(eps_med_sparc, 5)]

    rng = np.random.default_rng(2026)
    phase = {"logM200": logM_grid.tolist(), "eps_med_sparc": eps_med_sparc, "boundaries": {}}
    # Compute M_{star,crit} by solving E_core(M200, c, n_crit, eta, M_star) = eps * e51 * f_SNII * M_star
    # (Including self-consistent r_{1/2}(M_*) and Delta W_{bar-DM}(M_*)!)
    def solve_Mstar_crit(M2, c2, z, n_c, eta_v, eps_v, include_bar_dm=True):
        def resid(lm_s):
            Ms = 10.0**lm_s
            rc = eta_v * r_half_star_kpc(Ms)
            dW_dm, _, _ = corenfw_delta_W_DM(M2, c2, rc, n_c, z)
            if include_bar_dm:
                a_b = r_half_star_kpc(Ms) / (1.0 + math.sqrt(2.0))
                dW_b = corenfw_delta_W_bar_DM(M2, c2, rc, n_c, Ms, a_b, z)
            else:
                dW_b = 0.0
            E_req = 0.5 * (dW_dm + dW_b) * ERG_PER_MSUN_KMS2
            E_av = eps_v * E51_ERG * F_SNII["Chabrier"] * Ms
            return math.log10(max(E_req, 1e30)) - math.log10(max(E_av, 1e30))
        lo, hi = 1.0, 11.5
        rlo, rhi = resid(lo), resid(hi)
        if rlo <= 0.0:
            return 10.0**lo
        if rhi >= 0.0:
            return 10.0**hi
        return 10.0**optimize.brentq(resid, lo, hi, xtol=1e-4)

    # Core grid: z=0, eta=1.8, all n_crit, eps=0.01 + eps_med_sparc + 1e-3 + 0.05 + 0.10
    for n_c in n_crits:
        for eps_v in [1e-3, 1e-2, 0.05, 0.10]:
            key = f"z0_eta1.8_n{n_c}_eps{eps_v}"
            vals = [solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, 0.0), 0.0, n_c, 1.8, eps_v, True) for lm in logM_grid]
            phase["boundaries"][key] = vals
    # Vary z_form, eta=1.5 vs 1.8, and no-bar-DM check at n=0.5 and n=1.0, eps=0.01
    for zf in z_forms:
        for n_c in [0.5, 1.0]:
            key = f"z{zf}_eta1.8_n{n_c}_eps0.01"
            phase["boundaries"][key] = [solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, zf), zf, n_c, 1.8, 0.01, True) for lm in logM_grid]
    for eta_v in etas:
        key = f"z0_eta{eta_v}_n0.5_eps0.01"
        phase["boundaries"][key] = [solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, 0.0), 0.0, 0.5, eta_v, 0.01, True) for lm in logM_grid]
    phase["boundaries"]["z0_eta1.8_n0.5_eps0.01_noBarDM"] = [
        solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, 0.0), 0.0, 0.5, 1.8, 0.01, False) for lm in logM_grid
    ]
    phase["boundaries"]["z0_eta1.8_n1.0_eps0.01_noBarDM"] = [
        solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, 0.0), 0.0, 1.0, 1.8, 0.01, False) for lm in logM_grid
    ]
    # Matched concentration-mass curves using Shinozaki+2026 Eq. (9) c(M) for coreNFW too
    for n_c in [0.5, 1.0]:
        phase["boundaries"][f"z0_s26c_eta1.8_n{n_c}_eps0.01"] = [
            solve_Mstar_crit(10.0**lm, c200_shinozaki(10.0**lm), 0.0, n_c, 1.8, 0.01, True) for lm in logM_grid
        ]
        phase["boundaries"][f"z0_s26c_eta1.8_n{n_c}_eps0.01_noBarDM"] = [
            solve_Mstar_crit(10.0**lm, c200_shinozaki(10.0**lm), 0.0, n_c, 1.8, 0.01, False) for lm in logM_grid
        ]
    # SPARC-median eps_DM static curves (DM14 and S26)
    phase["boundaries"]["z0_eta1.8_n0.5_epsSPARC"] = [
        solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, 0.0), 0.0, 0.5, 1.8, eps_med_sparc, True) for lm in logM_grid
    ]
    # c(M, z=0) scatter band (+/- 2 sigma with sigma_log10_c = 0.14 dex, Diemer & Kravtsov / DM14) at n=0.5, eps=0.01, eta=1.8
    for sig_tag, fac in [("c_m2sig", 10.0**(-0.28)), ("c_p2sig", 10.0**(+0.28))]:
        phase["boundaries"][f"z0_eta1.8_n0.5_eps0.01_{sig_tag}"] = [
            solve_Mstar_crit(10.0**lm, c200_dm14(10.0**lm, 0.0) * fac, 0.0, 0.5, 1.8, 0.01, True) for lm in logM_grid
        ]

    # Exact Burkert static curves on logM_grid under BOTH Shinozaki+2026 Eq. (9) c(M) AND DM14 c(M)
    phase["shinozaki_burkert_eps001"] = []
    phase["dm14_burkert_eps001"] = []
    for lm in logM_grid:
        M2 = 10.0**lm
        R = r200_kpc(M2, 0.0)
        phi2 = G_KPC_MSUN_KMS2 * M2 / R
        for c_fn, key in [(c200_shinozaki, "shinozaki_burkert_eps001"), (lambda m: c200_dm14(m, 0.0), "dm14_burkert_eps001")]:
            c_v = c_fn(M2)
            pN = psi_nfw_eq16(c_v)
            pB, _ = exact_burkert_psi(M2, c_v, 0.0)
            dE = (pN - pB) * M2 * phi2 * ERG_PER_MSUN_KMS2
            phase[key].append(dE / (0.01 * E51_ERG * F_SNII["Chabrier"]))

    # Build clean matched c(M) comparison summary table at M200 = 1e7..1e11 (eps_DM = 1%, z=0, eta=1.8)
    matched_cm = []
    print("\n  Matched c(M) Burkert vs coreNFW (eta=1.8, eps_DM=1%, z=0) comparison:")
    for idx, lm in [(0, 7.0), (4, 8.0), (8, 9.0), (12, 10.0), (16, 11.0)]:
        M2 = 10.0**lm
        R = r200_kpc(M2, 0.0)
        c_s26 = c200_shinozaki(M2)
        c_dm = c200_dm14(M2, 0.0)
        _, eta_b_s26 = exact_burkert_psi(M2, c_s26, 0.0)
        _, eta_b_dm = exact_burkert_psi(M2, c_dm, 0.0)
        rB_s26 = eta_b_s26 * (R / c_s26)
        rB_dm = eta_b_dm * (R / c_dm)
        bkt_s26 = phase["shinozaki_burkert_eps001"][idx]
        bkt_dm = phase["dm14_burkert_eps001"][idx]
        c05_s26 = phase["boundaries"]["z0_s26c_eta1.8_n0.5_eps0.01"][idx]
        c05_s26_nb = phase["boundaries"]["z0_s26c_eta1.8_n0.5_eps0.01_noBarDM"][idx]
        c10_s26 = phase["boundaries"]["z0_s26c_eta1.8_n1.0_eps0.01"][idx]
        c05_dm = phase["boundaries"]["z0_eta1.8_n0.5_eps0.01"][idx]
        c05_dm_nb = phase["boundaries"]["z0_eta1.8_n0.5_eps0.01_noBarDM"][idx]
        c10_dm = phase["boundaries"]["z0_eta1.8_n1.0_eps0.01"][idx]
        row_m = {
            "logM200": lm, "M200": M2, "c200_s26": c_s26, "c200_dm14": c_dm,
            "s26_matched": {
                "burkert_Mstar": bkt_s26, "r_B_kpc": rB_s26,
                "cnfw_n05_Mstar": c05_s26, "cnfw_n05_noBarDM_Mstar": c05_s26_nb,
                "r_c_n05_kpc": 1.8 * r_half_star_kpc(c05_s26),
                "ratio_bkt_over_n05": bkt_s26 / c05_s26,
                "ratio_bkt_over_n05_noBarDM": bkt_s26 / c05_s26_nb,
                "bar_dm_shift_pct_n05": 100.0 * (c05_s26 / c05_s26_nb - 1.0),
                "cnfw_n10_Mstar": c10_s26, "r_c_n10_kpc": 1.8 * r_half_star_kpc(c10_s26),
                "ratio_bkt_over_n10": bkt_s26 / c10_s26,
            },
            "dm14_matched": {
                "burkert_Mstar": bkt_dm, "r_B_kpc": rB_dm,
                "cnfw_n05_Mstar": c05_dm, "cnfw_n05_noBarDM_Mstar": c05_dm_nb,
                "r_c_n05_kpc": 1.8 * r_half_star_kpc(c05_dm),
                "ratio_bkt_over_n05": bkt_dm / c05_dm,
                "ratio_bkt_over_n05_noBarDM": bkt_dm / c05_dm_nb,
                "bar_dm_shift_pct_n05": 100.0 * (c05_dm / c05_dm_nb - 1.0),
                "cnfw_n10_Mstar": c10_dm, "r_c_n10_kpc": 1.8 * r_half_star_kpc(c10_dm),
                "ratio_bkt_over_n10": bkt_dm / c10_dm,
            },
        }
        matched_cm.append(row_m)
        print(f"    logM={lm:.0f}: S26 matched n=0.5 -> {bkt_s26/c05_s26:5.1f}x (n=1.0 -> {bkt_s26/c10_s26:4.1f}x, dW_bar +{row_m['s26_matched']['bar_dm_shift_pct_n05']:.2f}%); "
              f"DM14 matched n=0.5 -> {bkt_dm/c05_dm:5.1f}x (n=1.0 -> {bkt_dm/c10_dm:4.1f}x, dW_bar +{row_m['dm14_matched']['bar_dm_shift_pct_n05']:.2f}%)")
    phase["matched_cm_comparison"] = matched_cm

    (OUT / "energetics_phase_boundary.json").write_text(json.dumps({
        "shinozaki_2026_verification": s26_rows,
        "pg12_1cycle_benchmark": pg12,
        "sparc_ml_sensitivity": sparc_ml,
        "sparc_summary": {
            "N_fitted": len(sparc_rows),
            "N_cored_eps_le1": len(eps_all_pos),
            "N_strict_cored_eps_le1": len(eps_good),
            "median_eps_strict": eps_med_sparc,
            "iqr_eps_strict": [float(np.percentile(eps_good, 25)), float(np.percentile(eps_good, 75))] if eps_good else None,
            "mean_eps_strict": float(np.mean(eps_good)) if eps_good else None,
            "median_dW_bar_over_dm": float(np.median(bdm_fracs)) if bdm_fracs else None,
        },
        "phase_boundaries": phase,
    }, indent=2))
    print(f"\nDONE in {time.time() - t0:.1f} s! Saved to {OUT}/")


if __name__ == "__main__":
    main()
