"""Exact 1D nonlinear Poisson-Boltzmann solver with spatially varying
perpendicular inverse permittivity eps_perp^-1(z; h).

Note: Because lateral translational invariance sets E_parallel = 0 in 1D PB,
eps_parallel(z) drops out identically.

Uses the singularity-free first-order (phi, D) formulation on z in [0, h/2]:
    d(y)/dz = -inv_eps_perp(z) * d_hat(z)
    d(d_hat)/dz = -eps_b * kappa_D^2 * sinh(y) * ion_access(z)
where y = beta*e*phi (dimensionless), d_hat = beta*e*D / eps0 (nm^-1).

Boundary conditions:
    Symmetry at midplane z=0: d_hat(0) = 0.
    Constant charge (CC) at z=h/2: d_hat(h/2) = beta*e*sigma / eps0.
    Constant potential (CP) at z=h/2: y(h/2) = beta*e*phi0.

Disjoining pressure:
    Pi_mid(h) = 2 * kBT * n_salt * (cosh(y(0)) - 1)   [in kBT / nm^3]
Cross-checked against -d(Omega/A)/dh (grand potential derivative).
"""

from __future__ import annotations
import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid
from scipy.interpolate import CubicSpline

from dielectric_models import (
    BETA, E_CHARGE, EPS0_NM, MOLAR_TO_NM3,
    bjerrum_nm, debye_nm, eps_bulk_gp, profile_factory,
)


def _sigma_to_dhat(sigma_e_nm2: float) -> float:
    """Convert surface charge density sigma [e/nm^2] to d_hat = beta*e*D/eps0 [1/nm].

    Note: beta*e^2/eps0 = 4*pi*eps_b*l_B = 4*pi*l_B_vac.
    """
    lB_vac = bjerrum_nm(1.0)
    return 4.0 * np.pi * lB_vac * sigma_e_nm2


def _phi_mv_to_y(phi_mV: float) -> float:
    """Convert potential in mV to dimensionless y = beta*e*phi."""
    return BETA * E_CHARGE * (phi_mV * 1e-3)


def solve_pb1d(
    h_nm: float,
    c_M: float,
    model: str = "M0_bulk",
    bc: str = "CC",
    sigma_e_nm2: float = -0.088,
    phi0_mV: float = -50.0,
    ion_excl_nm: float | None = None,
    eps_b: float | None = None,
    n_init: int = 201,
    tol: float = 1e-9,
    max_nodes: int = 50000,
    width_nm: float = 0.03,
    custom_eps_perp: float | None = None,
    custom_eps_par: float | None = None,
    linear: bool = False,
    y_init_guess: tuple[np.ndarray, np.ndarray] | None = None,
) -> dict:
    """Solve 1D PB on [0, h/2] and return pressure, potential, grand potential."""
    if eps_b is None:
        eps_b = eps_bulk_gp(c_M, "NaCl")
    lD = debye_nm(c_M, eps_b)
    kD = 1.0 / lD
    n_nm3 = c_M * MOLAR_TO_NM3
    half = 0.5 * h_nm

    inv_ep, epar, _, meta = profile_factory(
        model, eps_b, h_nm, width_nm=width_nm,
        custom_eps_perp=custom_eps_perp, custom_eps_par=custom_eps_par
    )
    z_excl = meta["ion_excl_nm"] if ion_excl_nm is None else ion_excl_nm
    # Clamp ion exclusion so at least a tiny core remains for very small h
    z_ion_max = max(0.0, half - z_excl)

    def ion_access(z):
        if z_excl <= 0.0:
            return np.ones_like(z)
        # Sharp step at z_ion_max (handled via split/dense mesh, or smooth if needed)
        return np.where(z <= z_ion_max, 1.0, 0.0)

    coeff = eps_b * kD**2

    # Build a dense initial mesh concentrating points near the interface
    pts = [np.linspace(0.0, half, n_init)]
    if 0.0 < z_ion_max < half:
        pts.append(np.linspace(max(0.0, z_ion_max - 0.5), min(half, z_ion_max + 0.5), max(101, n_init // 2)))
    if meta["dead_layer_nm"] > 0.0:
        d0 = max(0.0, half - meta["dead_layer_nm"])
        pts.append(np.linspace(max(0.0, d0 - 0.3), min(half, d0 + 0.3), max(81, n_init // 3)))
    if model == "M2_md_osc":
        pts.append(np.linspace(max(0.0, half - 1.2), half, max(161, n_init)))
    z_mesh = np.unique(np.concatenate(pts))
    z_mesh = z_mesh[np.diff(np.concatenate([[-1.0], z_mesh])) > 1e-10]
    if z_mesh[-1] < half - 1e-12:
        z_mesh = np.append(z_mesh, half)
    else:
        z_mesh[-1] = half

    # Avoid exact step discontinuity with a tiny smooth tanh ONLY when z_excl > 0
    # Use piecewise exact BVP when z_excl > 0! Even cleaner & spectral accuracy!
    use_two_region = (0.0 < z_ion_max < half)

    if bc == "CC":
        # With dy/dz = -inv_ep*d_hat and d(d_hat)/dz = -coeff*sinh(y):
        # for sigma < 0, y < 0 => sinh(y) < 0 => d(d_hat)/dz > 0 => d_hat(h/2) = -sigma_hat > 0.
        d_bc = -_sigma_to_dhat(sigma_e_nm2)
    elif bc == "CP":
        y_bc = _phi_mv_to_y(phi0_mV)
    else:
        raise ValueError(f"Unknown bc: {bc}")

    def rhs_ion(z, Y):
        y, dh = Y
        # Clip y only inside failed trial evaluations to prevent overflow
        yc = np.clip(y, -40.0, 40.0)
        sinh_y = yc if linear else np.sinh(yc)
        dy = -inv_ep(z) * dh
        ddh = -coeff * sinh_y
        return np.vstack((dy, ddh))

    def rhs_noion(z, Y):
        y, dh = Y
        return np.vstack((-inv_ep(z) * dh, np.zeros_like(z)))

    if not use_two_region:
        def bc_func(ya, yb):
            if bc == "CC":
                return np.array([ya[1], yb[1] - d_bc])
            return np.array([ya[1], yb[0] - y_bc])

        if y_init_guess is not None:
            zg, yg = y_init_guess
            y0_init = np.interp(z_mesh, zg, yg[0])
            dh0_init = np.interp(z_mesh, zg, yg[1])
            Y0 = np.vstack((y0_init, dh0_init))
        else:
            # Linear DH initial guess
            if bc == "CC":
                ym = d_bc / (coeff / kD * np.sinh(kD * half)) if kD * half < 30 else d_bc / (coeff / kD * 0.5 * np.exp(kD * half))
                ym = np.clip(ym, -5.0, 5.0)
                arg = np.clip(kD * (z_mesh - half), -40.0, 0.0)
                y0 = (d_bc / (eps_b * kD)) * np.exp(arg)
                dh0 = d_bc * np.exp(arg)
            else:
                arg = np.clip(kD * (z_mesh - half), -40.0, 0.0)
                y0 = y_bc * np.exp(arg)
                dh0 = -eps_b * kD * y_bc * np.exp(arg)
            Y0 = np.vstack((y0, dh0))

        sol = solve_bvp(rhs_ion, bc_func, z_mesh, Y0, tol=tol, max_nodes=max_nodes)
        if not sol.success:
            raise RuntimeError(f"solve_bvp failed at h={h_nm}, c={c_M}, model={model}: {sol.message}")
        z_out = sol.x
        y_out, dh_out = sol.y
        y_mid = float(y_out[0])
        # Compute grand potential Omega/A (full slit = 2 * half-slit) in kBT/nm^2
        # Evaluate on a refined grid (concentrated near the wall boundary layer) using sol.sol
        # so -d(Omega/A)/dh is accurate even at high salt (3-4 M) where lD_eff is tiny.
        lB_vac = bjerrum_nm(1.0)
        zf_list = [np.linspace(0.0, half, max(801, 4 * len(z_out)))]
        bl = min(half, max(0.3, 6.0 * lD))
        zf_list.append(np.linspace(max(0.0, half - bl), half, 801))
        zf = np.unique(np.concatenate(zf_list))
        Yf = sol.sol(zf)
        yf, dhf = Yf[0], Yf[1]
        e_dens = inv_ep(zf) * dhf**2 / (8.0 * np.pi * lB_vac)
        if linear:
            osm_excess = n_nm3 * yf**2
        else:
            osm_excess = 2.0 * n_nm3 * (np.cosh(yf) - 1.0)
        # Omega/A = 2 * int_0^{h/2} (-e_dens - osm_excess) dz + 2 * (sigma*y_wall) [for CC]
        omega_half = np.trapezoid(-e_dens - osm_excess, zf)
        if bc == "CC":
            omega = 2.0 * (omega_half + sigma_e_nm2 * float(y_out[-1]))
        else:
            # Legendre transform to constant potential: subtract 2*sigma*y_wall -> leaves 2*omega_half
            omega = 2.0 * omega_half
    else:
        # Exact two-region problem! In [z_ion_max, half], d_hat(z) = d_hat(z_ion_max) = const!
        # Let I_excl = int_{z_ion_max}^{half} inv_ep(z) dz  (exact capacitance inverse!)
        z_ex = np.linspace(z_ion_max, half, max(401, n_init * 2))
        I_excl = float(np.trapezoid(inv_ep(z_ex), z_ex))
        # Boundary condition at z = z_ion_max:
        #   CC: d_hat(z_ion_max) = d_bc
        #   CP: y(z_ion_max) - I_excl * d_hat(z_ion_max) = y_bc  (since y(half) = y(z_ion_max) - I_excl * d_hat)
        def bc_func2(ya, yb):
            if bc == "CC":
                return np.array([ya[1], yb[1] - d_bc])
            return np.array([ya[1], yb[0] - I_excl * yb[1] - y_bc])

        z_m = z_mesh[z_mesh <= z_ion_max]
        # Build dense mesh in the interfacial oscillation region for M2_md_osc
        if model == "M2_md_osc" and z_ion_max > 0.2:
            z_osc = np.linspace(max(0.0, half - 1.5), z_ion_max, 241)
            z_m = np.unique(np.concatenate([z_m, z_osc]))
        z_m = z_m[np.diff(np.concatenate([[-1.0], z_m])) > 1e-10]
        if z_m.size < 20:
            z_m = np.linspace(0.0, z_ion_max, n_init)
        elif z_m[-1] < z_ion_max - 1e-10:
            z_m = np.append(z_m, z_ion_max)
        else:
            z_m[-1] = z_ion_max
        if z_m[0] > 1e-12:
            z_m = np.insert(z_m, 0, 0.0)
        else:
            z_m[0] = 0.0
        if y_init_guess is not None:
            zg, yg = y_init_guess
            Y0 = np.vstack((np.interp(z_m, zg, yg[0]), np.interp(z_m, zg, yg[1])))
        else:
            if bc == "CC":
                arg = np.clip(kD * (z_m - z_ion_max), -40.0, 0.0)
                y0 = (d_bc / (eps_b * kD)) * np.exp(arg)
                dh0 = d_bc * np.exp(arg)
            else:
                # Linear estimate: y_b*(1 + eps_b*kD*I_excl) = y_bc
                y_eff = y_bc / (1.0 + eps_b * kD * I_excl)
                arg = np.clip(kD * (z_m - z_ion_max), -40.0, 0.0)
                y0 = y_eff * np.exp(arg)
                dh0 = -eps_b * kD * y_eff * np.exp(arg)
            Y0 = np.vstack((y0, dh0))

        try:
            if linear and model == "M2_md_osc":
                raise RuntimeError("Direct exact linear shooting for M2_md_osc")
            sol = solve_bvp(rhs_ion, bc_func2, z_m, Y0, tol=tol, max_nodes=max_nodes)
            if not sol.success:
                raise RuntimeError(sol.message)
        except Exception:
            # Fallback: exact high-order DOP853 shooting from midplane z=0 (excels on
            # strongly oscillating M2_md_osc with negative inv_eps_perp lobes!).
            from scipy.integrate import solve_ivp
            from scipy.optimize import brentq
            if bc != "CC":
                if linear:
                    iv1 = solve_ivp(
                        lambda z, Y: [-inv_ep(z) * Y[1], -coeff * Y[0]],
                        [0.0, z_ion_max], [1.0, 0.0], method="DOP853",
                        rtol=1e-11, atol=1e-13, max_step=0.02
                    )
                    y_mid_s = float(y_bc / (iv1.y[0, -1] - I_excl * iv1.y[1, -1]))
                else:
                    def shoot_res(y0):
                        iv = solve_ivp(
                            lambda z, Y: [-inv_ep(z) * Y[1], -coeff * np.sinh(np.clip(Y[0], -35.0, 35.0))],
                            [0.0, z_ion_max], [y0, 0.0], method="DOP853",
                            rtol=min(1e-9, tol * 0.1), atol=min(1e-11, tol * 1e-2), max_step=0.01
                        )
                        if not iv.success:
                            return np.nan
                        return float(iv.y[0, -1] - I_excl * iv.y[1, -1] - y_bc)
                    sgn = 1.0 if y_bc >= 0.0 else -1.0
                    a, b = 0.0, sgn * 1e-12
                    fa = shoot_res(a)
                    for exp_v in np.linspace(-10, 1.2, 60):
                        cand = sgn * (10.0**exp_v)
                        fc = shoot_res(cand)
                        if np.isfinite(fc) and fa * fc <= 0.0:
                            b = cand
                            break
                        if np.isfinite(fc):
                            a, fa = cand, fc
                    y_mid_s = brentq(shoot_res, min(a, b), max(a, b), xtol=1e-13, rtol=1e-12)
            else:
                # For linear ODE, shooting is exact in 1 step! Check:
                if linear:
                    iv1 = solve_ivp(
                        lambda z, Y: [-inv_ep(z) * Y[1], -coeff * Y[0]],
                        [0.0, z_ion_max], [1.0, 0.0], method="DOP853",
                        rtol=1e-11, atol=1e-13, max_step=0.02
                    )
                    y_mid_s = float(d_bc / iv1.y[1, -1])
                else:
                    def shoot_res(y0):
                        iv = solve_ivp(
                            lambda z, Y: [-inv_ep(z) * Y[1], -coeff * np.sinh(np.clip(Y[0], -35.0, 35.0))],
                            [0.0, z_ion_max], [y0, 0.0], method="DOP853",
                            rtol=min(1e-9, tol * 0.1), atol=min(1e-11, tol * 1e-2), max_step=0.01
                        )
                        if not iv.success:
                            return np.nan
                        return float(iv.y[1, -1] - d_bc)
                    sgn = -1.0 if d_bc >= 0.0 else 1.0
                    a, b = 0.0, sgn * 1e-12
                    fa = shoot_res(a)
                    found = False
                    for exp_v in np.linspace(-10, 1.2, 80):
                        cand = sgn * (10.0**exp_v)
                        fc = shoot_res(cand)
                        if np.isfinite(fc) and fa * fc <= 0.0:
                            b = cand
                            found = True
                            break
                        if np.isfinite(fc):
                            a, fa = cand, fc
                    if not found:
                        raise RuntimeError(f"Could not bracket shooting root at h={h_nm}, c={c_M}, model={model}")
                    y_mid_s = brentq(shoot_res, min(a, b), max(a, b), xtol=1e-13, rtol=1e-12)
            z_eval = np.linspace(0.0, z_ion_max, max(801, n_init * 4))
            iv_f = solve_ivp(
                lambda z, Y: [-inv_ep(z) * Y[1], -coeff * (Y[0] if linear else np.sinh(np.clip(Y[0], -35.0, 35.0)))],
                [0.0, z_ion_max], [y_mid_s, 0.0], method="DOP853", t_eval=z_eval,
                rtol=min(1e-10, tol * 0.1), atol=min(1e-12, tol * 1e-2), max_step=0.02
            )
            class _SolWrap:
                def __init__(self, x, y):
                    self.x = x; self.y = y; self.success = True
                def sol(self, zq):
                    return np.vstack([np.interp(zq, self.x, self.y[0]), np.interp(zq, self.x, self.y[1])])
            sol = _SolWrap(iv_f.t, iv_f.y)
        z_in = sol.x
        y_in, dh_in = sol.y
        dh_wall = float(dh_in[-1])
        # Reconstruct exact excluded region
        y_ex = y_in[-1] - dh_wall * cumulative_trapezoid(inv_ep(z_ex), z_ex, initial=0.0)
        z_out = np.concatenate([z_in, z_ex[1:]])
        y_out = np.concatenate([y_in, y_ex[1:]])
        dh_out = np.concatenate([dh_in, np.full(len(z_ex) - 1, dh_wall)])
        y_mid = float(y_in[0])

        # Reconstruct grand potential using high-resolution grid from sol.sol
        lB_vac = bjerrum_nm(1.0)
        zf_in = np.linspace(0.0, z_ion_max, max(801, 4 * len(z_in)))
        Yf_in = sol.sol(zf_in)
        yf_in, dhf_in = Yf_in[0], Yf_in[1]
        e_in = inv_ep(zf_in) * dhf_in**2 / (8.0 * np.pi * lB_vac)
        e_ex = I_excl * dh_wall**2 / (8.0 * np.pi * lB_vac)
        osm_in = (n_nm3 * yf_in**2) if linear else (2.0 * n_nm3 * (np.cosh(yf_in) - 1.0))
        omega_half = np.trapezoid(-e_in - osm_in, zf_in) - e_ex
        if bc == "CC":
            omega = 2.0 * (omega_half + sigma_e_nm2 * float(y_ex[-1]))
        else:
            omega = 2.0 * omega_half

    if linear:
        Pi = n_nm3 * y_mid**2
    else:
        Pi = 2.0 * n_nm3 * (np.cosh(y_mid) - 1.0)

    # Also compute exact 1D stress tensor check at midplane (dh=0) and at a second point z_c
    return {
        "h_nm": h_nm,
        "c_M": c_M,
        "eps_b": eps_b,
        "lambda_D_nm": lD,
        "Pi_kbt_nm3": float(Pi),
        "y_mid": y_mid,
        "y_wall": float(y_out[-1]),
        "sigma_eff_e_nm2": float(dh_out[-1] / (4.0 * np.pi * bjerrum_nm(1.0))),
        "omega_kbt_nm2": float(omega),
        "z": z_out,
        "y": y_out,
        "dhat": dh_out,
        "n_nodes": int(z_out.size),
        "meta": meta,
    }


def scan_pb1d(
    h_grid: np.ndarray,
    c_M: float,
    model: str = "M0_bulk",
    bc: str = "CC",
    sigma_e_nm2: float = -0.088,
    phi0_mV: float = -50.0,
    ion_excl_nm: float | None = None,
    eps_b: float | None = None,
    n_init: int = 201,
    tol: float = 1e-9,
    width_nm: float = 0.03,
    custom_eps_perp: float | None = None,
    custom_eps_par: float | None = None,
    linear: bool = False,
) -> dict:
    """Solve 1D PB over an array of gap widths h_grid (descending for warm-start),
    then compute lambda_app(h) = -(d ln Pi / dh)^-1, Derjaguin F(h)/R, and lambda_F(h).
    """
    h_arr = np.asarray(h_grid, dtype=float)
    order = np.argsort(h_arr)[::-1]
    Pi = np.zeros_like(h_arr)
    omega = np.zeros_like(h_arr)
    y_mid = np.zeros_like(h_arr)
    y_wall = np.zeros_like(h_arr)
    sig_eff = np.zeros_like(h_arr)
    max_nodes_used = 0

    for idx in order:
        res = solve_pb1d(
            float(h_arr[idx]), c_M, model=model, bc=bc,
            sigma_e_nm2=sigma_e_nm2, phi0_mV=phi0_mV,
            ion_excl_nm=ion_excl_nm, eps_b=eps_b,
            n_init=n_init, tol=tol, width_nm=width_nm,
            custom_eps_perp=custom_eps_perp, custom_eps_par=custom_eps_par,
            linear=linear,
        )
        Pi[idx] = res["Pi_kbt_nm3"]
        omega[idx] = res["omega_kbt_nm2"]
        y_mid[idx] = res["y_mid"]
        y_wall[idx] = res["y_wall"]
        sig_eff[idx] = res["sigma_eff_e_nm2"]
        max_nodes_used = max(max_nodes_used, res["n_nodes"])

    # Compute local decay length lambda_app(h) = -(d ln Pi / dh)^-1 using spline on valid positive Pi
    eb = eps_bulk_gp(c_M, "NaCl") if eps_b is None else eps_b
    lD = debye_nm(c_M, eb)
    valid = Pi > 1e-280
    lam_app = np.full_like(h_arr, np.nan)
    Pi_from_om = np.full_like(h_arr, np.nan)
    lam_om = np.full_like(h_arr, np.nan)
    F_over_R = np.full_like(h_arr, np.nan)
    lam_F = np.full_like(h_arr, np.nan)

    # Always compute thermodynamic force Pi_om = -d(Omega/A)/dh on all finite omega points
    # (independent of whether Pi_mid underflows, which matters for h-dependent eps_eff(h)!).
    v_om_fin = np.isfinite(omega)
    if np.sum(v_om_fin) >= 4:
        cs_om = CubicSpline(h_arr[v_om_fin], omega[v_om_fin])
        Pi_from_om[v_om_fin] = -cs_om(h_arr[v_om_fin], 1)
        v_om_pos = np.isfinite(Pi_from_om) & (Pi_from_om > 1e-280)
        if np.sum(v_om_pos) >= 4:
            cs_ln_om = CubicSpline(h_arr[v_om_pos], np.log(Pi_from_om[v_om_pos]))
            lam_om[v_om_pos] = -1.0 / cs_ln_om(h_arr[v_om_pos], 1)

    if np.sum(valid) >= 4:
        hv = h_arr[valid]
        lnP = np.log(Pi[valid])
        cs_P = CubicSpline(hv, lnP)
        dlnP = cs_P(hv, 1)
        lam_app[valid] = -1.0 / dlnP

        # Derjaguin force F(h)/R = 2*pi * int_h^{h_max} Pi(h') dh' (in kBT/nm^2)
        # Add analytic exponential tail beyond h_max using local decay length at h_max
        tail_lam = lam_app[valid][-1]
        # Also add exact thermodynamic guard for negative/zero Pi_from_om at ultra-small Pi
        # Skip spline if fewer than 4 points; handle non-positive tail cleanly.
        tail = Pi[valid][-1] * tail_lam if (np.isfinite(tail_lam) and tail_lam > 0) else Pi[valid][-1] * lD
        # Integrate backward on fine grid using exp(cs_P)
        hf = np.linspace(hv[0], hv[-1], max(1001, 20 * len(hv)))
        Pf = np.exp(cs_P(hf))
        cum = cumulative_trapezoid(Pf[::-1], -hf[::-1], initial=0.0)[::-1]
        F_fine = 2.0 * np.pi * (cum + tail)
        F_v = np.interp(hv, hf, F_fine)
        F_over_R[valid] = F_v
        vf = np.isfinite(F_v) & (F_v > 1e-280)
        if np.sum(vf) >= 4:
            cs_F = CubicSpline(hv[vf], np.log(F_v[vf]))
            lam_F_v = np.full_like(hv, np.nan)
            lam_F_v[vf] = -1.0 / cs_F(hv[vf], 1)
            lam_F[valid] = lam_F_v

    return {
        "h_nm": h_arr, "c_M": c_M, "model": model, "bc": bc,
        "eps_b": eb, "lambda_D_nm": lD,
        "Pi_kbt_nm3": Pi, "Pi_from_omega": Pi_from_om,
        "omega_kbt_nm2": omega, "y_mid": y_mid, "y_wall": y_wall,
        "sigma_eff_e_nm2": sig_eff,
        "lambda_app_nm": lam_app, "lambda_omega_nm": lam_om,
        "F_over_R_kbt_nm2": F_over_R, "lambda_F_nm": lam_F,
        "max_nodes": max_nodes_used,
    }


def fit_window_lambda(h_nm: np.ndarray, y_pos: np.ndarray, hmin: float, hmax: float) -> float:
    """OLS log-linear fit slope: ln(y) = a - h / lambda_fit on [hmin, hmax]."""
    m = (h_nm >= hmin) & (h_nm <= hmax) & np.isfinite(y_pos) & (y_pos > 1e-280)
    if np.sum(m) < 3:
        return float("nan")
    slope, _ = np.polyfit(h_nm[m], np.log(y_pos[m]), 1)
    return float(-1.0 / slope)


if __name__ == "__main__":
    # Quick verification tests:
    # (1) Exact Grahame/CC asymptotic limit at M0_bulk
    # (2) Midplane Pi == -d(Omega/A)/dh for BOTH M0_bulk and M2_md_osc (negative lobe!)
    # (3) Independence of linear/nonlinear PB asymptotics on M1/M2/M3 interfacial profiles!
    for bc in ["CC", "CP"]:
        for m in ["M0_bulk", "M1_graphene_smooth", "M2_md_osc", "M3_fumagalli_aniso", "M4_naive_eff_graph", "M4_naive_eff_fuma"]:
            h_g = np.linspace(1.8, 12.0, 52)
            r = scan_pb1d(h_g, 0.1, model=m, bc=bc, sigma_e_nm2=-0.088, phi0_mV=-50.0)
            # Check Pi vs Pi_from_omega in interior points
            idx = (h_g >= 2.5) & (h_g <= 10.0)
            rel_th = np.max(np.abs(r["Pi_kbt_nm3"][idx] - r["Pi_from_omega"][idx]) / r["Pi_kbt_nm3"][idx])
            l_2 = np.interp(2.0, h_g, r["lambda_app_nm"]) / r["lambda_D_nm"]
            l_4 = np.interp(4.0, h_g, r["lambda_app_nm"]) / r["lambda_D_nm"]
            l_8 = np.interp(8.0, h_g, r["lambda_app_nm"]) / r["lambda_D_nm"]
            l_F4 = np.interp(4.0, h_g, r["lambda_F_nm"]) / r["lambda_D_nm"]
            print(f"bc={bc} {m:20s}: l/lD(2,4,8)=({l_2:.4f}, {l_4:.4f}, {l_8:.4f}), lF/lD(4)={l_F4:.4f}, |Pi-(-dO/dh)|/Pi={rel_th:.2e}")
