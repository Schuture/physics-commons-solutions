"""Anisotropic ionic-correlation, Bjerrum-pairing, BSK, and nonlocal-solvent
screening-length models for PC-007939.

All planar-force decay lengths along the wall normal z are extracted from the
k_parallel = 0 channel (where eps_perp governs the bare Coulomb propagator
4*pi*lB_vac / (eps_perp * k_z^2)) while eps_parallel enters through:
  (1) the exact anisotropic Born solvation energy (prolate/oblate spheroid),
  (2) the effective in-plane Bjerrum length lB_eff = lB_vac / sqrt(eps_par * eps_perp),
  (3) the 3D anisotropic Bjerrum ion-pairing association constant K_A(eps_par, eps_perp),
  (4) the stretched-coordinate mapping z_tilde = sqrt(eps_par/eps_perp) * z.

Models implemented:
  - Exact Waisman-Lebowitz MSA dispersion relation 1 - 2*n*c_Z^MSA(k) = 0
    (verifies exact Kirkwood point x_K = 1.2289 and normal underscreening).
  - Anisotropic MSA upper/lower bounds (normal-diameter x_z vs lateral-diameter x_par,
    with and without anisotropic Born salt expulsion).
  - Shell-excluded Coulomb (Adar-Safran-Diamant-Andelman style: sin(ka)/(ka) and cos(ka)).
  - Anisotropic BSK gradient model: eps_perp(k_z) = eps_perp * (1 + l_c^2 k_z^2).
  - Anisotropic nonlocal solvent model (extending Behjatian, Blossey, Krishnan 2025,
    arXiv:2410.23920): exact double-exponential modes kappa_pm.
  - Exact 3D anisotropic Bjerrum ion-pairing mass-action model (linking dos Santos &
    Levin 2026 in-plane correlation enhancement directly to free-ion Debye length).
  - Comparison benchmark: Lee-Perez-Martinez-Smith-Perkin (2017) anomalous scaling
    lambda_s / lambda_D ~ (a / lambda_D)^3 (as quoted in CPL 843, 2024 & arXiv:2603.08326).
"""

from __future__ import annotations
import numpy as np
from scipy import optimize, special

from dielectric_models import (
    MOLAR_TO_NM3, SALT_PARAMS,
    aniso_born_energy_kbt, bjerrum_nm, debye_nm, eps_bulk_gp,
)


def msa_F(u: complex, x: float) -> complex:
    """Exact Waisman-Lebowitz MSA kernel so dispersion relation is 1 + x^2 * msa_F(u, x) = 0,
    with u = k * a and x = kappa_D * a.

    From Waisman & Lebowitz (1972):
      c_Z(r) = -lB / r                         for r > a
      c_Z(r) = -(lB / a) * (2B - B^2 * r / a)  for r < a
    with B = (1 + x - sqrt(1 + 2x)) / x.
    """
    B = (1.0 + x - np.sqrt(1.0 + 2.0 * x)) / x
    if abs(u) < 1e-4:
        # Series expansion of (cos(u) + I1(u)) / u^2 around u = 0
        return 1.0 / (u * u) + (-0.5 + 2.0 * B / 3.0 - B**2 / 4.0)
    su = np.sin(u)
    cu = np.cos(u)
    I1 = (2.0 * B * (su - u * cu) / u
          - B**2 * (2.0 * u * su - (u**2 - 2.0) * cu - 2.0) / u**2)
    return (cu + I1) / (u**2)


def solve_msa_leading_pole(x: float) -> tuple[float, float]:
    """Return (omega*a, kappa_s*a) for the slowest-decaying pole (smallest Im(u) > 0)
    of 1 + x^2 * msa_F(u, x) = 0. Thus lambda_s = a / (kappa_s*a) and
    lambda_s / lambda_D = x / (kappa_s*a).
    """
    if x <= 0.0:
        return 0.0, 0.0

    def eq(v):
        val = 1.0 + x**2 * msa_F(v[0] + 1j * v[1], x)
        return [val.real, val.imag]

    guesses = [
        (0.0, x), (0.0, min(x, 1.4)), (0.0, 2.0), (0.0, 3.0),
        (0.5, 1.8), (1.2, 2.0), (2.0, 1.8), (2.8, 1.4),
        (3.3, 1.0), (3.8, 0.7), (4.3, 0.4), (4.8, 0.2),
        (5.5, 0.15), (6.0, 0.1), (np.pi, 0.5), (1.5 * np.pi, 0.3),
    ]
    # Note: for x just below x_K there is a pure imaginary root; above x_K two roots merge
    # and split into +-omega + i*y. Check multiple guesses carefully!
    best = None
    for gw, gy in guesses:
        try:
            sol = optimize.root(eq, [gw, gy], tol=1e-13, method="hybr")
        except Exception:
            continue
        if not sol.success:
            continue
        w, y = abs(float(sol.x[0])), float(sol.x[1])
        if y <= 1e-10 or w > 20.0:
            continue
        res = abs(1.0 + x**2 * msa_F(w + 1j * y, x))
        if res < 1e-9:
            if best is None or y < best[1] - 1e-9:
                best = (w, y)
    # Also scan pure imaginary line w=0 for real exponential branch
    if x < 1.35:
        def eq_im(y):
            return (1.0 + x**2 * msa_F(1j * y, x)).real
        ys = np.linspace(0.01 * x, 4.0, 200)
        vals = [eq_im(yv) for yv in ys]
        for i in range(len(ys) - 1):
            if vals[i] * vals[i + 1] <= 0:
                try:
                    yr = optimize.brentq(eq_im, ys[i], ys[i + 1], xtol=1e-13)
                    if best is None or yr < best[1] - 1e-9:
                        best = (0.0, float(yr))
                except Exception:
                    pass
    if best is None:
        raise RuntimeError(f"Failed to find MSA pole for x={x}")
    return best


def solve_shell_coulomb_pole(x: float, mode: str = "cos") -> tuple[float, float]:
    """Solve 1 + x^2 * kernel(u) / u^2 = 0 for u = w + i*y (y > 0), where:
      mode='cos': truncated Coulomb c(r)=-lB/r (r>a), 0 (r<a) => kernel = cos(u)
      mode='sinc': spherical shell charge => kernel = sin(u)/u.
    """
    def eq(v):
        u = v[0] + 1j * v[1]
        ker = np.cos(u) if mode == "cos" else (np.sin(u) / u)
        val = u**2 + x**2 * ker
        return [val.real, val.imag]

    guesses = [(0.0, x), (0.0, min(x, 1.5)), (1.0, 1.0), (1.5, 0.5),
               (2.0, 0.4), (3.0, 0.3), (4.0, 0.2), (np.pi, 0.2)]
    best = None
    for gw, gy in guesses:
        sol = optimize.root(eq, [gw, gy], tol=1e-13)
        if not sol.success:
            continue
        w, y = abs(float(sol.x[0])), float(sol.x[1])
        if y <= 1e-10 or w > 20.0:
            continue
        u = w + 1j * y
        ker = np.cos(u) if mode == "cos" else (np.sin(u) / u)
        if abs(u**2 + x**2 * ker) < 1e-9:
            if best is None or y < best[1] - 1e-9:
                best = (w, y)
    if best is None:
        return float("nan"), float("nan")
    return best


def bsk_screening_length_nm(lD_perp_nm: float, lc_nm: float) -> tuple[float, float]:
    """Exact decay length and oscillation wavenumber for BSK gradient electrostatics:
        lc^2 k_z^4 + k_z^2 + k_{D,perp}^2 = 0.
    Returns (omega_nm^-1, lambda_s_nm).
    """
    kD = 1.0 / lD_perp_nm
    if lc_nm <= 0.0:
        return 0.0, lD_perp_nm
    disc = 1.0 - 4.0 * (kD * lc_nm)**2
    if disc >= 0.0:
        # Two pure imaginary roots; slower decay is the smaller |k_z|
        kz2 = (-1.0 + np.sqrt(disc)) / (2.0 * lc_nm**2)  # negative
        kappa = np.sqrt(-kz2)
        return 0.0, float(1.0 / kappa)
    # Complex conjugate roots: Re(k_z) = omega, Im(k_z) = kappa
    # k_z^2 = (-1 + i*sqrt(4 kD^2 lc^2 - 1)) / (2 lc^2)
    # => |k_z^2| = kD / lc
    mod = kD / lc_nm
    re_kz2 = -1.0 / (2.0 * lc_nm**2)
    kappa = np.sqrt(0.5 * (mod - re_kz2))
    omega = np.sqrt(0.5 * (mod + re_kz2))
    return float(omega), float(1.0 / kappa)


def nonlocal_behjatian_modes_nm(lD_perp_nm: float, xi_perp_nm: float,
                                eps_perp: float, eps_inf: float = 4.9) -> dict:
    """Exact double-exponential modes from Behjatian, Blossey, Krishnan (2025),
    arXiv:2410.23920 Eq. (kappa), generalized to the uniaxial k_parallel=0 channel.

    Parameters:
      theta = eps_perp / eps_inf
      lambda_p = xi_perp * sqrt(theta)
      delta = lambda_p / lD_perp
    """
    theta = eps_perp / eps_inf
    lam_p = xi_perp_nm * np.sqrt(theta)
    delta = lam_p / lD_perp_nm
    if theta <= 1.0 or xi_perp_nm <= 0.0:
        return {"lambda_long_nm": lD_perp_nm, "lambda_short_nm": 0.0, "delta": 0.0, "theta": theta}
    disc = 1.0 - 4.0 * delta**2 / (theta * (delta**2 + 1.0)**2)
    k_minus = np.sqrt(theta * (1.0 + delta**2) / (2.0 * delta**2) * (1.0 - np.sqrt(max(0.0, disc))))
    k_plus = np.sqrt(theta * (1.0 + delta**2) / (2.0 * delta**2) * (1.0 + np.sqrt(max(0.0, disc))))
    return {
        "theta": float(theta),
        "lambda_p_nm": float(lam_p),
        "delta": float(delta),
        "lambda_long_nm": float(lD_perp_nm / k_minus),
        "lambda_short_nm": float(lD_perp_nm / k_plus),
    }


def aniso_bjerrum_KA_nm3(eps_par: float, eps_perp: float, a_nm: float,
                         n_theta: int = 128, n_r: int = 128) -> dict:
    """Exact 3D anisotropic Bjerrum ion-pairing constant (in nm^3) and free-ion
    fraction using the exact anisotropic Coulomb pair energy:
        -beta * u_{+-}(r, theta) = lB_eff / (r * sqrt(sin^2(theta) + alpha^2 cos^2(theta)))
    where lB_eff = lB_vac / sqrt(eps_par * eps_perp), alpha = sqrt(eps_par / eps_perp).

    Bjerrum cutoff surface: r_c(theta) = lB_eff / (2 * g(theta)) where
    g(theta) = sqrt(sin^2(theta) + alpha^2 cos^2(theta)), so -beta*u_{+-}(r_c, theta) = 2.
    (Note: in the isotropic limit alpha=1, g=1, r_c = lB/2 and this reproduces the
    exact Bjerrum (1926) integral 4*pi * int_a^{lB/2} r^2 exp(lB/r) dr!)
    Wait: for large alpha, along the normal axis g(0) = alpha so r_c(0) = lB_vac/(2*eps_par) < a,
    meaning pairs exist ONLY near the equatorial plane (in-plane pairing!) — capturing the
    exact physics of dos Santos & Levin (2026)!
    """
    lB_vac = bjerrum_nm(1.0)
    lB_eff = lB_vac / np.sqrt(eps_par * eps_perp)
    alpha = np.sqrt(eps_par / eps_perp)

    # Gauss-Legendre on u = cos(theta) in [0, 1] (symmetry theta <-> pi - theta)
    us, wu = np.polynomial.legendre.leggauss(n_theta)
    u = 0.5 * (us + 1.0)
    w_u = 0.5 * wu
    g = np.sqrt((1.0 - u**2) + (alpha**2) * u**2)
    r_c = 0.5 * lB_eff / g  # Bjerrum cutoff along angle u

    # For each u with r_c(u) > a_nm, integrate r^2 * exp(lB_eff / (g * r)) from a_nm to r_c
    # Substitute t = lB_eff / (g * r) in [2, t_max] where t_max = lB_eff / (g * a_nm)
    # r = lB_eff/(g*t), r^2 dr = -(lB_eff/g)^3 t^-4 dt
    ts_ref, wt_ref = np.polynomial.legendre.leggauss(n_r)
    KA_u = np.zeros_like(u)
    t_max_arr = lB_eff / (g * a_nm)
    for idx in range(len(u)):
        tm = t_max_arr[idx]
        if tm <= 2.0:
            continue
        # Integrate int_2^{tm} exp(t) / t^4 dt cleanly
        t = 0.5 * (tm - 2.0) * (ts_ref + 1.0) + 2.0
        wt = 0.5 * (tm - 2.0) * wt_ref
        # Prevent overflow for extreme anisotropy by log-domain or splitting
        integ = np.sum(wt * np.exp(np.minimum(t, 600.0)) / (t**4))
        KA_u[idx] = (lB_eff / g[idx])**3 * integ

    # Factor 4*pi (2*pi phi integral * 2 for u in [-1,1])
    KA = float(4.0 * np.pi * np.sum(w_u * KA_u))
    # Also compute fraction of solid angle that allows pairing (r_c > a)
    f_solid = float(np.sum(w_u * (t_max_arr > 2.0)))
    return {
        "KA_nm3": KA,
        "KA_M_inv": KA * MOLAR_TO_NM3,
        "lB_eff_nm": float(lB_eff),
        "r_c_inplane_nm": float(0.5 * lB_eff),
        "r_c_normal_nm": float(0.5 * lB_eff / alpha),
        "pairing_solid_angle_frac": f_solid,
    }


def bjerrum_free_fraction(c_in_M: float, KA_M_inv: float) -> float:
    """Solve (1 - alpha_f) / alpha_f^2 = KA * c_in for free-ion fraction alpha_f in (0, 1]."""
    y = KA_M_inv * c_in_M
    if y <= 1e-12:
        return 1.0
    # y*a^2 + a - 1 = 0 => a = (-1 + sqrt(1 + 4y)) / (2y)
    return float((-1.0 + np.sqrt(1.0 + 4.0 * y)) / (2.0 * y))


def run_correlation_suite(salt: str = "NaCl") -> dict:
    """Run comprehensive anisotropic correlation comparison across c_r and eps_perp."""
    p = SALT_PARAMS[salt]
    a_nm = p["d_nm"]
    aB_nm = 0.5 * p["dB_nm"]

    # 1. Verify exact MSA isotropic curve and Kirkwood point
    msa_iso = []
    for x in [0.1, 0.5, 1.0, 1.2289, 1.25, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0]:
        w, y = solve_msa_leading_pole(x)
        msa_iso.append({
            "x_kDa": x, "omega_a": w, "kappa_a": y,
            "lam_s_over_a": 1.0 / y, "lam_s_over_lam_D": x / y,
        })

    # 2. Concentration x uniform eps_perp grid (hypothetical gap-wide anisotropy upper bound!)
    concs = [0.1, 0.5, 1.0, 2.0, 3.0, 4.0]
    eps_perps = [None, 40.0, 20.0, 10.0, 4.0]  # None means eps_perp = eps_b(c) (isotropic)
    grid = []
    for c_M in concs:
        eb = eps_bulk_gp(c_M, salt)
        lD = debye_nm(c_M, eb)
        lB = bjerrum_nm(eb)
        # Anomalous scaling benchmark: lambda_anom / lambda_D = (a / lambda_D)^3 (for a/lD > 1)
        x_b = a_nm / lD
        # Note Smith, Lee, Perkin (2016) / Lee et al. (2017) use a_ion ~ 0.3–0.5 nm (hydrated or crystal)
        # Here report both crystal/MC diameter a_nm=0.249 nm and typical hydrated a_eff=0.35 nm.
        lam_anom_d = lD * max(1.0, x_b**3)
        lam_anom_035 = lD * max(1.0, (0.35 / lD)**3)
        for ep_raw in eps_perps:
            ez = eb if ep_raw is None else ep_raw
            ep = eb  # fixed bulk-like parallel permittivity (dos Santos & Levin 2026)
            dmu_born = float(aniso_born_energy_kbt(ep, ez, eb, aB_nm))
            c_in_born = c_M * np.exp(-dmu_born)
            # DH decay lengths along normal z
            lD_perp_noB = lD * np.sqrt(ez / eb)
            lD_perp_B = lD * np.sqrt((ez / eb) * (c_M / c_in_born))
            # MSA poles: (i) normal-diameter upper bound x_z without Born, (ii) with Born,
            # (iii) lateral-diameter lower bound x_par = kD*a * sqrt(eb/ep) = kD*a!
            x_z_noB = a_nm / lD_perp_noB
            x_z_B = a_nm / lD_perp_B
            _, y_noB = solve_msa_leading_pole(x_z_noB)
            _, y_B = solve_msa_leading_pole(x_z_B)
            _, y_par = solve_msa_leading_pole(x_b)  # lower bound (stretched lateral frame)
            lam_msa_noB = a_nm / y_noB
            lam_msa_B = a_nm / y_B
            lam_msa_par_lb = (a_nm / y_par) * np.sqrt(ez / ep)
            # Also shell-model cos(ka) check
            _, y_cos_noB = solve_shell_coulomb_pole(x_z_noB, mode="cos")
            lam_cos_noB = a_nm / y_cos_noB if np.isfinite(y_cos_noB) else float("nan")
            # BSK with lc = a_nm
            _, lam_bsk_noB = bsk_screening_length_nm(lD_perp_noB, a_nm)
            # Anisotropic Bjerrum ion pairing (no Born expulsion, and with Born expulsion)
            bj = aniso_bjerrum_KA_nm3(ep, ez, a_nm)
            af_noB = bjerrum_free_fraction(c_M, bj["KA_M_inv"])
            af_B = bjerrum_free_fraction(c_in_born, bj["KA_M_inv"])
            lD_bj_noB = lD_perp_noB / np.sqrt(af_noB)
            lD_bj_B = lD_perp_B / np.sqrt(af_B)
            # Compare against isotropic low-eps control (ep = ez!)
            dmu_iso = float(aniso_born_energy_kbt(ez, ez, eb, aB_nm))
            c_in_iso = c_M * np.exp(-dmu_iso)
            lD_iso_B = lD * np.sqrt((ez / eb) * (c_M / c_in_iso)) if c_in_iso > 1e-300 else float("inf")
            # Nonlocal solvent-electrolyte mode (Behjatian et al. 2025, xi_perp = 0.3 nm bulk water)
            nl_03 = nonlocal_behjatian_modes_nm(lD_perp_noB, 0.3, ez, eps_inf=min(4.9, ez))
            grid.append({
                "c_M": c_M, "eps_b": round(eb, 3), "eps_par": round(ep, 3), "eps_perp": round(ez, 3),
                "lambda_D_bulk_nm": lD,
                "x_bulk": x_b,
                "beta_dmu_born_aniso": dmu_born,
                "c_in_born_ratio": float(np.exp(-dmu_born)),
                "lD_perp_noB_over_lD": lD_perp_noB / lD,
                "lD_perp_B_over_lD": lD_perp_B / lD,
                "x_z_noB": x_z_noB, "x_z_B": x_z_B,
                "lam_msa_noB_nm": lam_msa_noB, "lam_msa_noB_over_lD": lam_msa_noB / lD,
                "lam_msa_B_nm": lam_msa_B, "lam_msa_B_over_lD": lam_msa_B / lD,
                "lam_msa_par_lb_over_lD": lam_msa_par_lb / lD,
                "lam_cos_noB_over_lD": lam_cos_noB / lD,
                "lam_bsk_noB_over_lD": lam_bsk_noB / lD,
                "bjerrum_KA_M_inv": bj["KA_M_inv"],
                "bjerrum_alpha_free_noB": af_noB,
                "bjerrum_alpha_free_B": af_B,
                "lD_bj_noB_over_lD": lD_bj_noB / lD,
                "lD_bj_B_over_lD": lD_bj_B / lD,
                "lD_iso_B_over_lD": float(lD_iso_B / lD),
                "nl_xi03_long_over_lD": nl_03["lambda_long_nm"] / lD,
                "lam_anom_d025_nm": lam_anom_d,
                "lam_anom_a035_nm": lam_anom_035,
            })

    # 3. Phase boundary for Born+DH sign flip: lD_perp_B / lD = 1 <=> beta*dmu_Born = ln(eps_b/eps_perp)
    phase_boundary = []
    for c_M in [0.01, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 4.0]:
        eb = eps_bulk_gp(c_M, salt)
        lB = bjerrum_nm(eb)
        for ez in [40.0, 20.0, 10.0, 4.0]:
            if ez >= eb:
                continue
            f_an = float(aniso_born_energy_kbt(eb, ez, eb, 1.0) / (lB / 2.0))  # = ratio - 1
            aB_crit = (lB / 2.0) * f_an / np.log(eb / ez)
            phase_boundary.append({
                "c_M": c_M, "eps_b": round(eb, 2), "eps_perp": ez,
                "aB_crit_nm": float(aB_crit),
                "NaCl_aB_nm": aB_nm,
                "lengthens_for_NaCl": bool(aB_nm < aB_crit),
            })

    return {"salt": salt, "d_nm": a_nm, "aB_nm": aB_nm,
            "msa_iso": msa_iso, "grid": grid, "born_sign_boundary": phase_boundary}


if __name__ == "__main__":
    out = run_correlation_suite("NaCl")
    print("=== Isotropic MSA check ===")
    for row in out["msa_iso"]:
        print(f"  x={row['x_kDa']:6.3f}: w*a={row['omega_a']:.4f}, k*a={row['kappa_a']:.4f}, lam_s/a={row['lam_s_over_a']:.4f}, lam_s/lam_D={row['lam_s_over_lam_D']:.4f}")
    print("\n=== NaCl uniform anisotropic upper bound (c = 1.0 M and 3.0 M) ===")
    for r in out["grid"]:
        if r["c_M"] in (1.0, 3.0):
            print(f"  c={r['c_M']:.1f}M ez={r['eps_perp']:5.2f}: dmuB={r['beta_dmu_born_aniso']:5.2f} "
                  f"lD_noB={r['lD_perp_noB_over_lD']:.3f} lD_B={r['lD_perp_B_over_lD']:.3f} "
                  f"MSA_noB={r['lam_msa_noB_over_lD']:.3f} MSA_B={r['lam_msa_B_over_lD']:.3f} "
                  f"Bj_noB={r['lD_bj_noB_over_lD']:.3f} Bj_B={r['lD_bj_B_over_lD']:.3f} "
                  f"BSK={r['lam_bsk_noB_over_lD']:.3f} (anom035={r['lam_anom_a035_nm']:.2f}nm, lD={r['lambda_D_bulk_nm']:.3f}nm)")
    print("\n=== Born+DH sign-flip critical Born radius aB_crit (lengthens if aB < aB_crit; NaCl aB=0.1845 nm) ===")
    for b in out["born_sign_boundary"]:
        if b["eps_perp"] == 4.0:
            print(f"  c={b['c_M']:4.2f}M eb={b['eps_b']:5.2f} ez=4: aB_crit={b['aB_crit_nm']:.4f} nm -> lengthens? {b['lengthens_for_NaCl']}")
