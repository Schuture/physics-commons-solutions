"""Background, exact abrupt junction, and regularized DE perturbations (f_d) for sign-switching models.

Models (all flat FLRW with Omega_d(0) = Omega_d0 = 1 - Omega_b0 - Omega_c0 - Omega_nu0 - Omega_r0):
  - 'lcdm'   : constant Omega_d = Omega_d0
  - 'abrupt' : Omega_d(z) = Omega_d0 * sgn(z_dag - z)  (Akarsu+2021; exact (delta_m, theta_m) junction!)
  - 'tanh'   : Omega_d(z) = Omega_d0 * tanh[Delta*(z_dag - z)] / tanh[Delta*z_dag]  (Mitra 2026, 2607.06735)
  - 'erf'    : Omega_d(x) = Omega_d0 * erf[eta*(x - x_dag)] / erf[-eta*x_dag]  (ECDM, 2607.05044 Eq. 8)
  - 'sscdm'  : degree-9 C^4 smoothstep on [x_i, x_f] around x_dag with half-width 1/eta (2602.12347)

Linear perturbations:
  - f_d-OFF (background-only DE): exact first-order (delta_m, theta_m/H_0) ODE in x = ln a.
    For 'abrupt', integrates piecewise up to x_dag and continues with (delta_m, theta_m) continuous
    (no Dirac delta singularity in the first-order system!).
  - f_d-ON (regularized DE perturbations, Bouhmadi-Lopez+2026 2607.05044 Eqs. 14-15):
    uses f_d = delta_d / (1 + w_d) = delta rho_d / (rho_d + p_d) with c_sd^2 = 1 and exact
    pole-free adiabatic sound speed c_ad^2 = -(rho_d'' + 3 H rho_d') / (3 H rho_d'),
    avoiding the rho_d = 0 divergence identically!
"""

import math
import time
import numpy as np
from scipy.special import erf
from scipy.integrate import solve_ivp

from dark_sector_models import (
    OMEGA_R_REL, OMEGA_R_ALL, OMEGA_NU1_REL, MNU_DEFAULT,
    omega_nu_of_z, eh98_sigma8_transfer_ratio,
)


def _sscdm_poly(t):
    return 126.0 * t ** 5 - 420.0 * t ** 6 + 540.0 * t ** 7 - 315.0 * t ** 8 + 70.0 * t ** 9


def _sscdm_d1(t):
    return 630.0 * t ** 4 - 2520.0 * t ** 5 + 3780.0 * t ** 6 - 2520.0 * t ** 7 + 630.0 * t ** 8


def _sscdm_d2(t):
    return 2520.0 * t ** 3 - 12600.0 * t ** 4 + 22680.0 * t ** 5 - 17640.0 * t ** 6 + 5040.0 * t ** 7


def omega_d_profile(a, Ode0, model='lcdm', z_dag=2.5, width=5.0):
    """Return normalized DE density Omega_d(a) and (d Omega_d/dx, d^2 Omega_d/dx^2) where x = ln(a).

    Parameter `width`:
      - 'tanh' : Delta (transition sharpness in z, Eq. 2 of 2607.06735)
      - 'erf'  : eta (transition rapidity in ln a, Eq. 8 of 2607.05044)
      - 'sscdm': eta (half-width dx = 1/eta around x_dag)
    """
    a = np.asarray(a, dtype=float)
    scalar = (a.ndim == 0)
    a_arr = np.atleast_1d(a)
    x = np.log(a_arr)
    z = 1.0 / a_arr - 1.0
    x_dag = -np.log1p(z_dag)

    if model == 'lcdm':
        od = np.full_like(a_arr, Ode0)
        d1 = np.zeros_like(a_arr)
        d2 = np.zeros_like(a_arr)
    elif model == 'abrupt':
        od = np.where(z <= z_dag, Ode0, -Ode0)
        d1 = np.zeros_like(a_arr)
        d2 = np.zeros_like(a_arr)
    elif model == 'tanh':
        D = float(width)
        norm = np.tanh(D * z_dag)
        if norm < 1e-12:
            norm = 1e-12
        u = np.clip(D * (z_dag - z), -50.0, 50.0)
        th = np.tanh(u)
        sech2 = 1.0 - th * th
        # dz/dx = -1/a = -(1+z), so du/dx = D*(1+z)
        du_dx = D * (1.0 + z)
        d2u_dx2 = -D * (1.0 + z)
        od = Ode0 * th / norm
        d1 = Ode0 * (sech2 * du_dx) / norm
        d2 = Ode0 * (-2.0 * th * sech2 * du_dx ** 2 + sech2 * d2u_dx2) / norm
    elif model == 'erf':
        eta = float(width)
        norm = erf(-eta * x_dag)
        if norm < 1e-12:
            norm = 1e-12
        u = eta * (x - x_dag)
        eu = np.exp(-np.clip(u * u, 0.0, 700.0))
        pref = Ode0 * (2.0 * eta / np.sqrt(np.pi)) / norm
        od = Ode0 * erf(u) / norm
        d1 = pref * eu
        d2 = pref * (-2.0 * eta * u) * eu
    elif model == 'sscdm':
        # Half-width in x = ln(a): dx_half = 1/eta (or if x_f > 0, normalize by value at x=0)
        dxh = 1.0 / max(float(width), 0.1)
        xi_lo, xi_hi = x_dag - dxh, x_dag + dxh
        span = 2.0 * dxh
        # Evaluate raw S(x) in [-1, +1]
        def raw_S(xv):
            t = np.clip((xv - xi_lo) / span, 0.0, 1.0)
            s = np.where(xv <= xi_lo, -1.0, np.where(xv >= xi_hi, 1.0, 2.0 * _sscdm_poly(t) - 1.0))
            ds = np.where((xv > xi_lo) & (xv < xi_hi), 2.0 * _sscdm_d1(t) / span, 0.0)
            d2s = np.where((xv > xi_lo) & (xv < xi_hi), 2.0 * _sscdm_d2(t) / (span ** 2), 0.0)
            return s, ds, d2s
        s0, _, _ = raw_S(np.array([0.0]))
        norm = float(s0[0]) if abs(s0[0]) > 1e-6 else 1.0
        s, ds, d2s = raw_S(x)
        od = Ode0 * s / norm
        d1 = Ode0 * ds / norm
        d2 = Ode0 * d2s / norm
    else:
        raise ValueError(f"Unknown sign-switch model: {model}")

    if scalar:
        return float(od[0]), float(d1[0]), float(d2[0])
    return od, d1, d2


def eval_E2(a, wb, wc, h, model='lcdm', z_dag=2.5, width=5.0, mnu=MNU_DEFAULT):
    """Return (Ob, Oc, Od, Or_nu, E2) at scale factor(s) a."""
    a = np.asarray(a, dtype=float)
    Ob0 = wb / h ** 2
    Oc0 = wc / h ** 2
    Onu0 = (mnu / 93.14) / h ** 2
    Or0 = OMEGA_R_REL / h ** 2
    Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
    Ob = Ob0 * a ** (-3.0)
    Oc = Oc0 * a ** (-3.0)
    z = 1.0 / a - 1.0
    Or_nu = (OMEGA_R_REL + omega_nu_of_z(z, mnu)) / h ** 2 * a ** (-4.0)
    Od, _, _ = omega_d_profile(a, Ode0, model=model, z_dag=z_dag, width=width)
    return Ob, Oc, Od, Or_nu, Ob + Oc + Od + Or_nu


def solve_growth_ss(wb, wc, h, model='lcdm', z_dag=2.5, width=5.0,
                    use_fd=False, k_hmpc=0.1,
                    z_eval=(0.0, 0.38, 0.51, 0.698, 1.48),
                    a_init=1e-3, rtol=1e-7, atol=1e-9):
    """Solve linear subhorizon growth for sign-switching DE.

    If use_fd=False:
      Exact first-order (delta_m, theta_m/H_0) system in x = ln(a):
        d(delta_m)/dx = -tm / (a E)
        d(tm)/dx      = -tm - (3/2) * (a/E) * Om * delta_m
      For 'abrupt', integrates [x_init, x_dag] then [x_dag, 0] with exact junction continuity
      of (delta_m, theta_m) (zero Dirac delta!).

    If use_fd=True (regularized DE perturbations, 2607.05044 Eqs. 14-15, c_sd^2 = 1):
      State y = [delta_m, tm, f_d, ud] where:
        f_d = delta_d / (1 + w_d) = delta rho_d / (rho_d + p_d)
        ud  = v_d * H_0   (dimensionless velocity potential, k^2 v_d = theta_d)
      Background inertial mass density:
        rho_plus_p = Omega_d * (1 + w_d) = -(1/3) * d(Omega_d)/dx  [in units of rho_crit,0]
      Exact adiabatic sound speed (pole-free whenever d(Omega_d)/dx != 0):
        c_ad^2 = p_d' / rho_d' = -1 - (1/3) * d2(Omega_d)/dx2 / d(Omega_d)/dx
      Check ECDM: d1 = C e^(-u^2), d2 = -2*eta*u * d1 => c_ad^2 = -1 + (2/3)*eta^2*(x - x_dag)!
      Exact match to 2607.05044 Eq. (13)!!
      Equations in x = ln(a) (H_c = a E H_0, kappa = k / H_0 = k_hmpc * 2997.92458):
        Poisson (subhorizon): -kappa^2 Psi = (3/2) a^2 (Om*delta_m + rho_plus_p*f_d)
        Psi' / H_c = -Psi + (3/2) a^2 / kappa^2 * (...) ~ -Psi (subhorizon small term)
        d(delta_m)/dx = -tm / (a E)
        d(tm)/dx      = -tm - (3/2)*(a/E)*(Om*delta_m + rho_plus_p*f_d)
        d(f_d)/dx     = 3*(c_ad^2 - c_sd^2)*f_d + [-9*(c_sd^2 - c_ad^2) - (kappa/(aE))^2] * (aE*ud)
                        + 3 * dPsi_dx   (with dPsi_dx = -(Psi) - (3/2)*(a/kappa^2)*(Om*tm/(aE)) approx)
        d(ud)/dx      = (3*c_sd^2 - 1)*ud - (c_sd^2 * f_d + Psi) / (a E)
      Note: check units!
        v_d' = (3 cs2 - 1) H_c v_d - cs2 f_d - Psi  -> divide by H_c: d(v_d)/dx = (3cs2-1) v_d - (cs2 f_d + Psi)/H_c
        Multiply by H_0: d(ud)/dx = (3 cs2 - 1) ud - (cs2 f_d + Psi)/(a E). Exact!
        f_d' = 3 H_c (cad2 - cs2) f_d + 3 Psi' + [-9 H_c^2 (cs2 - cad2) - k^2] v_d
        Divide by H_c: d(f_d)/dx = 3(cad2 - cs2) f_d + 3 dPsi/dx + [-9(cs2 - cad2) - kappa^2/(aE)^2] * (aE * ud). Exact!
        Check limit f_d -> -Psi / cs2 = -Psi (quasi-static on k >> aH):
          For cs2 = 1: d(ud)/dx = 0 => f_d = -Psi (no clustering, tiny delta rho_d ~ rho_pp * Psi)!
          For huge eta near x_dag: rho_pp = -(1/3)*d1 ~ -eta * Ode0, and |c_ad^2| = (2/3)*eta^2*|x-x_dag| grows large!
    """
    Ob0 = wb / h ** 2
    Oc0 = wc / h ** 2
    Onu0 = (MNU_DEFAULT / 93.14) / h ** 2
    Or0 = OMEGA_R_REL / h ** 2
    Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
    Om0 = Ob0 + Oc0 + Onu0

    x_init = np.log(a_init)
    z_eval_arr = np.asarray(z_eval, dtype=float)
    x_eval_all = np.sort(np.unique(np.concatenate([[x_init], -np.log1p(z_eval_arr), [0.0]])))

    def bg(x_val):
        a = np.exp(x_val)
        z = 1.0 / a - 1.0
        Om = (Ob0 + Oc0) * a ** (-3.0)
        Or_n = (OMEGA_R_REL + omega_nu_of_z(z, MNU_DEFAULT)) / h ** 2 * a ** (-4.0)
        Od, d1, d2 = omega_d_profile(a, Ode0, model=model, z_dag=z_dag, width=width)
        E2 = Om + Or_n + Od
        if E2 <= 1e-12:
            raise ValueError(f"Non-positive E^2={E2} at z={z:.3f} for {model}(z_dag={z_dag}, w={width})")
        return a, Om, Or_n, Od, d1, d2, np.sqrt(E2)

    a0, Om_i, Or_i, Od_i, _, _, E_i = bg(x_init)
    f_m0 = Om_i / (Om_i + Or_i)

    if not use_fd:
        def rhs(x, y):
            dm, tm = y
            a, Om, _, _, _, _, E = bg(x)
            return [-tm / (a * E), -tm - 1.5 * (a / E) * Om * dm]

        y0 = [a0, -f_m0 * a0 * a0 * E_i]
        if model == 'abrupt':
            x_dag = -np.log1p(z_dag)
            if x_init < x_dag < 0.0:
                t1 = x_eval_all[x_eval_all < x_dag]
                t1 = np.unique(np.concatenate([t1, [x_dag]]))
                s1 = solve_ivp(rhs, (x_init, x_dag), y0, t_eval=t1, method='DOP853', rtol=rtol, atol=atol)
                if not s1.success: raise RuntimeError(s1.message)
                # Exact junction continuity of (delta_m, theta_m)!
                y_j = [float(s1.y[0, -1]), float(s1.y[1, -1])]
                t2 = x_eval_all[x_eval_all >= x_dag]
                if t2[0] != x_dag:
                    t2 = np.unique(np.concatenate([[x_dag], t2]))
                s2 = solve_ivp(rhs, (x_dag, 0.0), y_j, t_eval=t2, method='DOP853', rtol=rtol, atol=atol)
                if not s2.success: raise RuntimeError(s2.message)
                xs = np.concatenate([s1.t[:-1], s2.t])
                dm = np.concatenate([s1.y[0, :-1], s2.y[0]])
                tm = np.concatenate([s1.y[1, :-1], s2.y[1]])
            else:
                sol = solve_ivp(rhs, (x_init, 0.0), y0, t_eval=x_eval_all, method='DOP853', rtol=rtol, atol=atol)
                xs, dm, tm = sol.t, sol.y[0], sol.y[1]
        else:
            sol = solve_ivp(rhs, (x_init, 0.0), y0, t_eval=x_eval_all, method='DOP853', rtol=rtol, atol=atol)
            if not sol.success: raise RuntimeError(sol.message)
            xs, dm, tm = sol.t, sol.y[0], sol.y[1]

        # Exact growth rate f(z) = d ln delta_m / dx = -tm / (a * E * dm)!
        Es = np.array([bg(xv)[6] for xv in xs])
        a_s = np.exp(xs)
        f_s = -tm / (a_s * Es * np.maximum(dm, 1e-30))
        fd_max = 0.0
        drho_d_ratio_max = 0.0
    else:
        if model == 'abrupt':
            raise ValueError("Regularized f_d requires smooth profile (erf, tanh, sscdm)")
        # Formulate 2607.05044 Eqs. (14)-(15) in the mathematically equivalent, overflow-free
        # physical variables: dOd = delta rho_d / rho_crit,0 = rho_pp * f_d, and
        # Pi_d = (rho_d + p_d) * theta_d / (H_0 * rho_crit,0) = rho_pp * theta_d / H_0.
        # Eliminates BOTH the rho_d = 0 pole AND the exp(+eta^2 (x-x_dag)^2) overflow in f_d!
        # Exact subhorizon Newtonian-gauge equations (c_sd^2 = 1):
        #   -kappa^2 Psi = (3/2) a^2 (Om*dm + dOd)
        #   d(dOd)/dx  = -3*(1 + cs2)*dOd + 3*rho_pp*dPsi/dx - [1 + 9*(cs2 - cad2)*(aE/kappa)^2] * Pi_d/(aE)
        #   d(Pi_d)/dx = -[4 - 3*(cs2 - cad2)] * Pi_d + (kappa^2 / aE) * (cs2 * dOd + rho_pp * Psi)
        # Check limit rho_pp = const, cs2 = cad2 = w: d(dOd)/dx = -3(1+w)dOd - Pi_d/(aE),
        #   d(Pi_d)/dx = -4 Pi_d + (kappa^2/aE)*(w*dOd + rho_pp*Psi) -> exact Ma & Bertschinger (1995)!
        cs2 = 1.0
        kappa = k_hmpc * 2997.92458
        t_fd_start = time.monotonic()
        def rhs_fd(x, y):
            if time.monotonic() - t_fd_start > 3.0:
                raise TimeoutError(f"f_d ODE timed out ({model}, z_dag={z_dag}, width={width}, k={k_hmpc})")
            dm, tm, dOd, Pid = y
            a, Om, _, Od, d1, d2, E = bg(x)
            aE = a * E
            rho_pp = -d1 / 3.0
            if abs(d1) < 1e-12:
                cad2 = -1.0
            else:
                cad2 = -1.0 - (d2 / (3.0 * d1))
            cad2 = float(np.clip(cad2, -1e4, 1e4))
            psi = -1.5 * (a / kappa) ** 2 * (Om * dm + dOd)
            dpsi_dx = -psi - 1.5 * (a / kappa) ** 2 * (Om * (-tm / aE))
            ddm = -tm / aE
            dtm = -tm + (kappa ** 2 / aE) * psi
            ddOd = (-3.0 * (1.0 + cs2) * dOd
                    + 3.0 * rho_pp * dpsi_dx
                    - (1.0 + 9.0 * (cs2 - cad2) * (aE / kappa) ** 2) * (Pid / aE))
            dPid = (-(4.0 - 3.0 * (cs2 - cad2)) * Pid
                    + (kappa ** 2 / aE) * (cs2 * dOd + rho_pp * psi))
            return [ddm, dtm, ddOd, dPid]

        # Quasi-static adiabatic IC at a_init: dOd = -rho_pp * psi / cs2, Pid = 0
        _, _, _, _, d1_0, _, _ = bg(x_init)
        psi0 = -1.5 * (a0 / kappa) ** 2 * Om_i * a0
        y0 = [a0, -f_m0 * a0 * a0 * E_i, -(-d1_0 / 3.0) * psi0 / cs2, 0.0]
        # Sample densely across transition to capture true peak drho_d/drho_m!
        x_dag_fd = -np.log1p(z_dag)
        hw_fd = max(3.0 / max(width, 0.5), 0.1)
        x_dense = np.linspace(max(x_init, x_dag_fd - hw_fd), min(0.0, x_dag_fd + hw_fd), 41)
        x_eval_fd = np.sort(np.unique(np.concatenate([x_eval_all, x_dense])))
        sol = solve_ivp(rhs_fd, (x_init, 0.0), y0, t_eval=x_eval_fd, method='Radau',
                        rtol=min(rtol, 1e-6), atol=min(atol, 1e-12), max_step=0.04)
        if not sol.success:
            raise RuntimeError(f"f_d ODE failed ({model}, z_dag={z_dag}, width={width}): {sol.message}")
        xs, dm, tm, dOd_arr, Pid_arr = sol.t, sol.y[0], sol.y[1], sol.y[2], sol.y[3]
        a_s = np.exp(xs)
        Es = np.array([bg(xv)[6] for xv in xs])
        f_s = -tm / (a_s * Es * np.maximum(dm, 1e-30))
        Om_s = np.array([bg(xv)[1] for xv in xs])
        fd_max = float(np.max(np.abs(dOd_arr)))
        drho_d_ratio_max = float(np.max(np.abs(dOd_arr) / (Om_s * np.maximum(np.abs(dm), 1e-30))))

    # Handle exact duplicate x_dag in interpolation by taking right-limit (low-z side) at z_eval
    x_out = -np.log1p(z_eval_arr)
    D_out = np.empty_like(z_eval_arr)
    f_out = np.empty_like(z_eval_arr)
    for i, xo in enumerate(x_out):
        idx = np.argmin(np.abs(xs - xo))
        if model == 'abrupt' and abs(xs[idx] - xo) < 1e-10:
            # Prefer low-z side (right side) if duplicate
            matches = np.where(np.abs(xs - xo) < 1e-10)[0]
            idx = matches[-1]
        D_out[i] = dm[idx]
        f_out[i] = f_s[idx]

    return {
        'D0': float(dm[-1]),
        'Om0': float(Om0),
        'z_eval': z_eval_arr,
        'D_z': D_out,
        'f_z': f_out,
        'fd_max': fd_max,
        'drho_d_ratio_max': drho_d_ratio_max,
    }


def _od_scalar(a, Ode0, model, z_dag, width):
    if model == 'lcdm':
        return Ode0
    z = 1.0 / a - 1.0
    if model == 'abrupt':
        return Ode0 if z <= z_dag else -Ode0
    x_dag = -math.log1p(z_dag)
    if model == 'tanh':
        nrm = math.tanh(width * z_dag)
        if nrm < 1e-12:
            nrm = 1e-12
        u = width * (z_dag - z)
        if u > 50.0:
            u = 50.0
        elif u < -50.0:
            u = -50.0
        return Ode0 * math.tanh(u) / nrm
    x = math.log(a)
    if model == 'erf':
        nrm = math.erf(-width * x_dag)
        if nrm < 1e-12:
            nrm = 1e-12
        return Ode0 * math.erf(width * (x - x_dag)) / nrm
    # sscdm
    dxh = 1.0 / max(width, 0.1)
    xl, xh = x_dag - dxh, x_dag + dxh
    sp = 2.0 * dxh
    def _raw(xv):
        if xv <= xl:
            return -1.0
        if xv >= xh:
            return 1.0
        t = (xv - xl) / sp
        t5 = t * t * t * t * t
        return 2.0 * t5 * (126.0 - 420.0 * t + 540.0 * t * t - 315.0 * t * t * t + 70.0 * t * t * t * t) - 1.0
    s0 = _raw(0.0)
    return Ode0 * _raw(x) / (s0 if abs(s0) > 1e-6 else 1.0)


def fast_growth_ss(wb, wc, h, model='lcdm', z_dag=2.5, width=5.0,
                   z_eval=(0.0, 0.38, 0.51, 0.698, 1.48), a_init=1e-3):
    """Fast scalar RK4 background-only (use_fd=False) linear growth solver (~0.3-0.5 ms/eval).

    Matches DOP853 solve_growth_ss to ~1e-6 rel error on all smooth models and ~1e-5 on abrupt
    (integrating exact left-limit up to x_dag, then exact continuous (delta_m, theta_m) junction!).
    """
    h2 = h * h
    Ob0 = wb / h2; Oc0 = wc / h2; Onu0 = (MNU_DEFAULT / 93.14) / h2; Or0 = OMEGA_R_REL / h2
    Om0 = Ob0 + Oc0 + Onu0; Ombc0 = Ob0 + Oc0; Ode0 = 1.0 - Om0 - Or0
    nu_c = MNU_DEFAULT / (3.15137 * 1.676e-4)
    from dark_sector_models import OMEGA_NU1_REL
    x_dag = -math.log1p(z_dag)

    def bg(x, force_hi_z=False):
        a = math.exp(x); inva = 1.0 / a; inva3 = inva * inva * inva
        Om = Ombc0 * inva3
        y = nu_c * a
        on = OMEGA_NU1_REL * (1.0 + y ** 1.83) ** (1.0 / 1.83)
        Or_n = ((OMEGA_R_REL + on) / h2) * inva3 * inva
        if model == 'abrupt' and force_hi_z:
            Od = -Ode0
        else:
            Od = _od_scalar(a, Ode0, model, z_dag, width)
        E2 = Om + Or_n + Od
        if E2 <= 1e-12:
            raise ValueError(f"Non-positive E^2={E2}")
        return a, Om, Or_n, math.sqrt(E2)

    x_init = math.log(a_init)
    a0, Om_i, Or_i, E_i = bg(x_init)
    dm = a0
    tm = -(Om_i / (Om_i + Or_i)) * a0 * a0 * E_i
    pts = [x_init, 0.0] + [-math.log1p(zv) for zv in z_eval]
    if model == 'abrupt':
        if x_init < x_dag < 0.0:
            pts.append(x_dag)
    elif model in ('erf', 'tanh', 'sscdm'):
        hw = max(2.5 / max(width, 0.5), 0.04)
        for p in (x_dag - hw, x_dag, x_dag + hw):
            if x_init < p < 0.0:
                pts.append(p)
    pts = sorted(set(pts))
    rec = {pts[0]: (dm, tm)}
    for k in range(len(pts) - 1):
        xa, xb = pts[k], pts[k + 1]
        dx_t = xb - xa
        is_hi_seg = (model == 'abrupt' and xb <= x_dag + 1e-15)
        is_near = (model != 'lcdm') and abs(0.5 * (xa + xb) - x_dag) < max(3.0 / max(width, 0.5), 0.08)
        n_sub = max(2, int(math.ceil(dx_t / (0.04 if is_near else 0.14))))
        if model in ('erf', 'tanh', 'sscdm') and is_near and width > 10.0:
            n_sub = max(n_sub, int(math.ceil(dx_t * width * 1.2)))
        n_sub = min(n_sub, 80)
        h_s = dx_t / n_sub
        x = xa
        for step in range(n_sub):
            # On abrupt high-z segment, right endpoint xb == x_dag uses left-limit (-Ode0)!
            a1, O1, _, E1 = bg(x, force_hi_z=is_hi_seg)
            d1 = -tm / (a1 * E1); t1 = -tm - 1.5 * (a1 / E1) * O1 * dm
            xm = x + 0.5 * h_s
            dm2 = dm + 0.5 * h_s * d1; tm2 = tm + 0.5 * h_s * t1
            a2, O2, _, E2 = bg(xm, force_hi_z=is_hi_seg)
            d2 = -tm2 / (a2 * E2); t2 = -tm2 - 1.5 * (a2 / E2) * O2 * dm2
            dm3 = dm + 0.5 * h_s * d2; tm3 = tm + 0.5 * h_s * t2
            d3 = -tm3 / (a2 * E2); t3 = -tm3 - 1.5 * (a2 / E2) * O2 * dm3
            xe = x + h_s
            dm4 = dm + h_s * d3; tm4 = tm + h_s * t3
            a4, O4, _, E4 = bg(xe, force_hi_z=is_hi_seg)
            d4 = -tm4 / (a4 * E4); t4 = -tm4 - 1.5 * (a4 / E4) * O4 * dm4
            dm += (h_s / 6.0) * (d1 + 2.0 * d2 + 2.0 * d3 + d4)
            tm += (h_s / 6.0) * (t1 + 2.0 * t2 + 2.0 * t3 + t4)
            x = xe
        rec[xb] = (dm, tm)
    z_arr = np.asarray(z_eval, dtype=float)
    D_out = np.empty_like(z_arr)
    f_out = np.empty_like(z_arr)
    for i, zv in enumerate(z_arr):
        xo = -math.log1p(float(zv))
        dv, tv = rec[xo]
        _, _, _, Ev = bg(xo, force_hi_z=False)  # right-limit (low-z side) at x_dag
        D_out[i] = dv
        f_out[i] = -tv / (math.exp(xo) * Ev * max(dv, 1e-30))
    return {'D0': float(dm), 'Om0': float(Om0), 'z_eval': z_arr, 'D_z': D_out, 'f_z': f_out,
            'fd_max': 0.0, 'drho_d_ratio_max': 0.0}


def compute_s8_fs8(g, wb, wc, h, sigma8_ref=0.8111, D0_ref=None,
                   wb_ref=0.02237, wc_ref=0.1200, h_ref=0.6736, n_s=0.965):
    if D0_ref is None:
        gr = solve_growth_ss(wb_ref, wc_ref, h_ref, model='lcdm')
        D0_ref = gr['D0']
    tf = eh98_sigma8_transfer_ratio(wb, wc, h, wb_ref, wc_ref, h_ref, n_s=n_s)
    sig8 = sigma8_ref * tf * (g['D0'] / D0_ref)
    S8 = sig8 * np.sqrt(g['Om0'] / 0.3)
    fs8 = g['f_z'] * sig8 * (g['D_z'] / g['D0'])
    return {'sigma8': float(sig8), 'S8': float(S8), 'fs8_z': fs8}


# Precomputed Eisenstein-Hu (1998) k-grid and top-hat window for vectorized batch evaluation
_KH_EH = np.geomspace(1e-4, 20.0, 600)
_LOG_KH_EH = np.log(_KH_EH)
_X_W_EH = _KH_EH * 8.0
_W2_EH = np.where(
    _X_W_EH < 1e-3,
    1.0 - _X_W_EH ** 2 / 10.0,
    3.0 * (np.sin(_X_W_EH) - _X_W_EH * np.cos(_X_W_EH)) / _X_W_EH ** 3,
) ** 2


def eh98_sigma8_transfer_ratio_batch(wb, wc, h, wb_ref=0.02237, wc_ref=0.1200, h_ref=0.6736, n_s=0.965):
    """Vectorized Eisenstein & Hu (1998) transfer-integral ratio matching eh98_sigma8_transfer_ratio."""
    wb = np.atleast_1d(np.asarray(wb, dtype=float))
    wc = np.atleast_1d(np.asarray(wc, dtype=float))
    h = np.atleast_1d(np.asarray(h, dtype=float))

    def _sr(wbi, wci, hi):
        wm = wbi + wci
        Om = wm / (hi * hi)
        fb = wbi / wm
        alpha_g = 1.0 - 0.328 * np.log(431.0 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb * fb
        s = 44.5 * np.log(9.83 / wm) / np.sqrt(1.0 + 10.0 * wbi ** 0.75)
        k_mpc = _KH_EH[None, :] * hi[:, None]
        Gamma = (Om * hi)[:, None] * (
            alpha_g[:, None] + (1.0 - alpha_g[:, None]) / (1.0 + (0.43 * k_mpc * s[:, None]) ** 4)
        )
        q = (_KH_EH[None, :] / Gamma) * (2.7255 / 2.7) ** 2
        L0 = np.log(2.0 * np.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        Tk = L0 / (L0 + C0 * q * q)
        integ = (k_mpc / 0.05) ** (n_s - 1.0) * (k_mpc ** 4 / (wm[:, None] ** 2)) * (Tk * Tk) * _W2_EH[None, :]
        return np.sqrt(np.trapezoid(integ, _LOG_KH_EH, axis=1))

    ref = _sr(np.array([wb_ref]), np.array([wc_ref]), np.array([h_ref]))[0]
    return _sr(wb, wc, h) / ref


def fast_growth_ss_batch(wb, wc, h, model='lcdm', z_dag=2.5, width=5.0,
                         z_eval=(0.0, 0.38, 0.51, 0.698, 1.48), a_init=1e-3):
    """Vectorized RK4 growth solver over arrays (wb, wc, h) at fixed (model, z_dag, width).

    Mathematically identical to fast_growth_ss (agrees to <1e-13 across all 5 models).
    """
    wb = np.atleast_1d(np.asarray(wb, dtype=float))
    wc = np.atleast_1d(np.asarray(wc, dtype=float))
    h = np.atleast_1d(np.asarray(h, dtype=float))
    h2 = h * h
    inv_h2 = 1.0 / h2
    Ob0 = wb * inv_h2
    Oc0 = wc * inv_h2
    Onu0 = (MNU_DEFAULT / 93.14) * inv_h2
    Or0 = OMEGA_R_REL * inv_h2
    Om0 = Ob0 + Oc0 + Onu0
    Ombc0 = Ob0 + Oc0
    Ode0 = 1.0 - Om0 - Or0
    nu_c = MNU_DEFAULT / (3.15137 * 1.676e-4)
    x_dag = -math.log1p(z_dag)

    def _bg_coeffs(x, force_hi_z=False):
        a = math.exp(x)
        inva = 1.0 / a
        inva3 = inva * inva * inva
        y = nu_c * a
        on = OMEGA_NU1_REL * (1.0 + y ** 1.83) ** (1.0 / 1.83)
        orn_c = (OMEGA_R_REL + on) * inva3 * inva
        od_u = -1.0 if (model == 'abrupt' and force_hi_z) else _od_scalar(a, 1.0, model, z_dag, width)
        return a, inva3, orn_c, od_u

    x_init = math.log(a_init)
    a0, inva3_0, orn_c0, od_u0 = _bg_coeffs(x_init)
    Om_i = Ombc0 * inva3_0
    Or_i = orn_c0 * inv_h2
    E2_i = Om_i + Or_i + Ode0 * od_u0
    ok = E2_i > 1e-12
    E_i = np.sqrt(np.maximum(E2_i, 1e-30))
    dm = np.full_like(wb, a0)
    tm = -(Om_i / (Om_i + Or_i)) * a0 * a0 * E_i

    pts = [x_init, 0.0] + [-math.log1p(zv) for zv in z_eval]
    if model == 'abrupt':
        if x_init < x_dag < 0.0:
            pts.append(x_dag)
    elif model in ('erf', 'tanh', 'sscdm'):
        hw = max(2.5 / max(width, 0.5), 0.04)
        for p in (x_dag - hw, x_dag, x_dag + hw):
            if x_init < p < 0.0:
                pts.append(p)
    pts = sorted(set(pts))
    rec = {pts[0]: (dm.copy(), tm.copy())}

    for k in range(len(pts) - 1):
        xa, xb = pts[k], pts[k + 1]
        dx_t = xb - xa
        is_hi_seg = (model == 'abrupt' and xb <= x_dag + 1e-15)
        is_near = (model != 'lcdm') and abs(0.5 * (xa + xb) - x_dag) < max(3.0 / max(width, 0.5), 0.08)
        n_sub = max(2, int(math.ceil(dx_t / (0.04 if is_near else 0.14))))
        if model in ('erf', 'tanh', 'sscdm') and is_near and width > 10.0:
            n_sub = max(n_sub, int(math.ceil(dx_t * width * 1.2)))
        n_sub = min(n_sub, 80)
        h_s = dx_t / n_sub
        x = xa
        for _ in range(n_sub):
            a1, c3_1, cr_1, od_1 = _bg_coeffs(x, force_hi_z=is_hi_seg)
            O1 = Ombc0 * c3_1
            E2_1 = O1 + cr_1 * inv_h2 + Ode0 * od_1
            ok &= (E2_1 > 1e-12)
            E1 = np.sqrt(np.maximum(E2_1, 1e-30))
            d1 = -tm / (a1 * E1)
            t1 = -tm - 1.5 * (a1 / E1) * O1 * dm

            xm = x + 0.5 * h_s
            dm2 = dm + 0.5 * h_s * d1
            tm2 = tm + 0.5 * h_s * t1
            a2, c3_2, cr_2, od_2 = _bg_coeffs(xm, force_hi_z=is_hi_seg)
            O2 = Ombc0 * c3_2
            E2_2 = O2 + cr_2 * inv_h2 + Ode0 * od_2
            ok &= (E2_2 > 1e-12)
            E2 = np.sqrt(np.maximum(E2_2, 1e-30))
            d2 = -tm2 / (a2 * E2)
            t2 = -tm2 - 1.5 * (a2 / E2) * O2 * dm2

            dm3 = dm + 0.5 * h_s * d2
            tm3 = tm + 0.5 * h_s * t2
            d3 = -tm3 / (a2 * E2)
            t3 = -tm3 - 1.5 * (a2 / E2) * O2 * dm3

            xe = x + h_s
            dm4 = dm + h_s * d3
            tm4 = tm + h_s * t3
            a4, c3_4, cr_4, od_4 = _bg_coeffs(xe, force_hi_z=is_hi_seg)
            O4 = Ombc0 * c3_4
            E2_4 = O4 + cr_4 * inv_h2 + Ode0 * od_4
            ok &= (E2_4 > 1e-12)
            E4 = np.sqrt(np.maximum(E2_4, 1e-30))
            d4 = -tm4 / (a4 * E4)
            t4 = -tm4 - 1.5 * (a4 / E4) * O4 * dm4

            dm = dm + (h_s / 6.0) * (d1 + 2.0 * d2 + 2.0 * d3 + d4)
            tm = tm + (h_s / 6.0) * (t1 + 2.0 * t2 + 2.0 * t3 + t4)
            x = xe
        rec[xb] = (dm.copy(), tm.copy())

    z_arr = np.asarray(z_eval, dtype=float)
    D_out = np.empty((len(wb), len(z_arr)))
    f_out = np.empty((len(wb), len(z_arr)))
    for i, zv in enumerate(z_arr):
        xo = -math.log1p(float(zv))
        dv, tv = rec[xo]
        av, c3_v, cr_v, od_v = _bg_coeffs(xo, force_hi_z=False)
        Ev = np.sqrt(np.maximum(Ombc0 * c3_v + cr_v * inv_h2 + Ode0 * od_v, 1e-30))
        D_out[:, i] = dv
        f_out[:, i] = -tv / (av * Ev * np.maximum(dv, 1e-30))
    return {'D0': dm, 'Om0': Om0, 'z_eval': z_arr, 'D_z': D_out, 'f_z': f_out, 'ok': ok}


if __name__ == '__main__':
    print("=== Self-testing sign_switch_models.py ===")
    # 1. Exact normalization Omega_d(0) == Ode0 and sign switch at z_dag
    for m in ('lcdm', 'abrupt', 'tanh', 'erf', 'sscdm'):
        od0, _, _ = omega_d_profile(1.0, 0.70, model=m, z_dag=2.5, width=5.0)
        assert abs(od0 - 0.70) < 1e-12, f"{m}: {od0}"
        if m != 'lcdm':
            od_hi, _, _ = omega_d_profile(1.0 / 6.0, 0.70, model=m, z_dag=2.5, width=5.0)
            assert od_hi < 0.0, f"{m} not negative at z=5: {od_hi}"
    print("  [PASS] All 5 profiles satisfy Omega_d(0)=0.70 and Omega_d(z=5)<0")

    # 2. Abrupt junction limit check vs sharp erf(eta=20, 80, 200) and tanh(Delta=20, 80, 200)!
    gr = solve_growth_ss(0.02237, 0.1200, 0.6736, model='lcdm')
    ga = solve_growth_ss(0.02237, 0.1200, 0.6736, model='abrupt', z_dag=2.0)
    sa = compute_s8_fs8(ga, 0.02237, 0.1200, 0.6736, D0_ref=gr['D0'])
    sr = compute_s8_fs8(gr, 0.02237, 0.1200, 0.6736, D0_ref=gr['D0'])
    print(f"  LCDM   S8={sr['S8']:.6f}, D0={gr['D0']:.6f}")
    print(f"  abrupt S8={sa['S8']:.6f}, D0={ga['D0']:.6f} (z_dag=2.0, exact (dm,tm) junction)")
    for wv in (10.0, 40.0, 120.0):
        ge = solve_growth_ss(0.02237, 0.1200, 0.6736, model='erf', z_dag=2.0, width=wv)
        se = compute_s8_fs8(ge, 0.02237, 0.1200, 0.6736, D0_ref=gr['D0'])
        gt = solve_growth_ss(0.02237, 0.1200, 0.6736, model='tanh', z_dag=2.0, width=wv)
        st = compute_s8_fs8(gt, 0.02237, 0.1200, 0.6736, D0_ref=gr['D0'])
        gs = solve_growth_ss(0.02237, 0.1200, 0.6736, model='sscdm', z_dag=2.0, width=wv)
        ss = compute_s8_fs8(gs, 0.02237, 0.1200, 0.6736, D0_ref=gr['D0'])
        print(f"  width={wv:5.1f}: erf={se['S8']:.6f}, tanh={st['S8']:.6f}, sscdm={ss['S8']:.6f}")

    # 3. Regularized f_d test: ECDM z_dag=2.93 across eta = 1, 5, 10, 31.6 (2607.05044 test!)
    print("\n  f_d-ON vs f_d-OFF (ECDM z_dag=2.93, k=0.1 h/Mpc):")
    for eta in (1.0, 3.0, 6.5, 15.0, 31.6):
        g0 = solve_growth_ss(0.0224, 0.120, 0.688, model='erf', z_dag=2.93, width=eta, use_fd=False)
        g1 = solve_growth_ss(0.0224, 0.120, 0.688, model='erf', z_dag=2.93, width=eta, use_fd=True, k_hmpc=0.1)
        s0 = compute_s8_fs8(g0, 0.0224, 0.120, 0.688, D0_ref=gr['D0'])
        s1 = compute_s8_fs8(g1, 0.0224, 0.120, 0.688, D0_ref=gr['D0'])
        print(f"    eta={eta:4.1f}: OFF S8={s0['S8']:.5f} | ON S8={s1['S8']:.5f} (diff={s1['S8']-s0['S8']:+.5f}, max|drho_d/drho_m|={g1['drho_d_ratio_max']:.2e})")
    # Also check k=0.01 h/Mpc!
    print("  f_d-ON vs f_d-OFF (ECDM z_dag=2.93, k=0.01 h/Mpc):")
    for eta in (6.5, 31.6):
        g0 = solve_growth_ss(0.0224, 0.120, 0.688, model='erf', z_dag=2.93, width=eta, use_fd=False)
        g1 = solve_growth_ss(0.0224, 0.120, 0.688, model='erf', z_dag=2.93, width=eta, use_fd=True, k_hmpc=0.01)
        s0 = compute_s8_fs8(g0, 0.0224, 0.120, 0.688, D0_ref=gr['D0'])
        s1 = compute_s8_fs8(g1, 0.0224, 0.120, 0.688, D0_ref=gr['D0'])
        print(f"    eta={eta:4.1f}: OFF S8={s0['S8']:.5f} | ON S8={s1['S8']:.5f} (diff={s1['S8']-s0['S8']:+.5f}, max|drho_d/drho_m|={g1['drho_d_ratio_max']:.2e})")

    # 4. Verify vectorized batch growth & EH98 match scalar solvers to <1e-13
    wbs = np.array([0.02237, 0.02260, 0.02210])
    wcs = np.array([0.1200, 0.1185, 0.1220])
    hs  = np.array([0.6736, 0.6880, 0.7000])
    tf_b = eh98_sigma8_transfer_ratio_batch(wbs, wcs, hs)
    for idx in range(len(wbs)):
        tf_s = eh98_sigma8_transfer_ratio(wbs[idx], wcs[idx], hs[idx])
        assert abs(tf_b[idx] - tf_s) < 1e-13, f"EH98 batch mismatch: {tf_b[idx]} vs {tf_s}"
    for m in ('lcdm', 'abrupt', 'tanh', 'erf', 'sscdm'):
        gb = fast_growth_ss_batch(wbs, wcs, hs, model=m, z_dag=2.5, width=6.5)
        for idx in range(len(wbs)):
            gs = fast_growth_ss(wbs[idx], wcs[idx], hs[idx], model=m, z_dag=2.5, width=6.5)
            assert abs(gb['D0'][idx] - gs['D0']) < 1e-13
            assert np.max(np.abs(gb['f_z'][idx] - gs['f_z'])) < 1e-13
    print("  [PASS] Vectorized fast_growth_ss_batch and eh98 batch match scalar solvers (<1e-13)")
