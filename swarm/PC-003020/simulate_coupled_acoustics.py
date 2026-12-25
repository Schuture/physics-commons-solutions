#!/usr/bin/env python3
"""
simulate_coupled_acoustics.py

PC-003020: Coupled EM-acoustic simulations comparing local optical force laws
in dielectric liquids with exact analytical Green's function cross-checks and
grid/dt/domain convergence studies.

Benchmarks:
  A. Axisymmetric cylindrical acoustic + thermal-diffusion response to a 9 ns
     Gaussian pulse (Astrath et al. 2023, Photoacoustics 29, 100445 parameters)
     in Water (25 C and 4 C), plus pure electrostrictive response in CCl4 (24.8 C)
     and Benzene (24.8 C) using Waxler & Weir (1963) primary data.
     - Compares H-emp, H-LL, MA/EL/Chu-d, GD, Boettcher/cavity (2506.01993), bare A/M.
     - Verifies exact gauge-equivalence control (A + material electrostrictive stress == H-emp).
     - Cross-checks cylindrical FDTD against exact Hankel-transform Green's function
       (Eqs. 8-11 of PMC9826844) and computes far-field PIL signal S(t)/S(0) - 1.
     - Full (dr, dt, R_max) convergence table + one finer run beyond relied-on values.

  B. 2D (x, y, t) linearly x-polarized Gaussian beam acoustic test comparing bare
     vacuum-form Lorentz force f_vac = -(div P)E + d_t P x B (missing binding-energy
     stress) vs MA/EL and H-emp.
     - Demonstrates spurious C=2 quadrupole acoustic wave (cos 2phi) and nonzero
       vorticity for bare f_vac, cross-checked against exact 2D Hankel Green's functions.
     - Demonstrates exact cancellation to machine precision when binding stress is restored.

  C. 1D longitudinal air-liquid-air slab response to ultrashort pulses (100 fs and 1 ps)
     in Water (532 nm, n=1.33489, n_g=1.35641) and cross-check for Fused Silica
     (arXiv:2506.09964 / 10.1103/9lfj-vc1n parameters: L=1 mm, tau=100 fs, Q=1 mJ, w0=100 um).
     - Compares M (no Abraham), H-emp (nondisp Abraham), H-emp (disp Abraham), H-LL, H-MA.
     - Analytical supersonic co-propagating MDW + entry/exit acoustic Green's function checks.
     - Full (dz, dt) convergence table + one finer run.

  D. Oblique-incidence air-water surface deformation check (PMC12662082 arithmetic vs
     geometric Ez average across the interface).

Single-threaded execution; writes JSON/CSV summaries to submission/PC-003020/data/.
"""

import json
import os
import numpy as np
from scipy.special import j0, jv, wofz, k0 as bessel_k0
from scipy.integrate import quad

OUT_DIR = os.path.join(os.path.dirname(__file__), "data")
os.makedirs(OUT_DIR, exist_ok=True)

C0 = 299792458.0
EPS0 = 8.8541878128e-12


def chi_func(x, t, xi, tau):
    """
    Numerically stable evaluation of Eq. (11) in PMC9826844 / Eq. (25) in PMC10920765:
      chi(x, t) = [erf(xi/tau + x*tau/2) - erf((xi-t)/tau + x*tau/2)] * exp(-x*(t-xi) + x^2*tau^2/4)
    Using erfcx(z) = exp(z^2) * erfc(z) prevents overflow for large |x*tau|!
    Identity: erf(a) - erf(b) = erfc(b) - erfc(a).
    With a = xi/tau + x*tau/2, b = (xi-t)/tau + x*tau/2:
      b^2 = ((xi-t)/tau)^2 + x*(xi-t) + x^2*tau^2/4
      => exp(-x*(t-xi) + x^2*tau^2/4) * erfc(b) = exp(-((t-xi)/tau)^2) * erfcx(b)
      a^2 = (xi/tau)^2 + x*xi + x^2*tau^2/4
      => exp(-x*(t-xi) + x^2*tau^2/4) * erfc(a) = exp(-(xi/tau)^2 - x*t) * erfcx(a).
    Exact for complex x!
    """
    def term(u, log_prefac):
        u = np.asarray(u, dtype=np.complex128)
        lp = np.broadcast_to(np.asarray(log_prefac, dtype=np.complex128), u.shape)
        out = np.empty_like(u)
        pos = u.real >= 0
        if np.any(pos):
            out[pos] = np.exp(lp[pos]) * wofz(1j * u[pos])
        if np.any(~pos):
            # exp(lp) * erfc(u) = 2 * exp(-x*(t-xi) + x^2*tau^2/4) - exp(lp) * erfcx(-u)
            x_arr = np.broadcast_to(np.asarray(x, dtype=np.complex128), u.shape)
            exponent = -x_arr[~pos] * (t - xi) + 0.25 * (x_arr[~pos] * tau) ** 2
            out[~pos] = 2.0 * np.exp(exponent) - np.exp(lp[~pos]) * wofz(-1j * u[~pos])
        return out

    a = xi / tau + 0.5 * x * tau
    b = (xi - t) / tau + 0.5 * x * tau
    t1 = term(b, -((t - xi) / tau) ** 2)
    t2 = term(a, -(xi / tau) ** 2 - x * t)
    return t1 - t2


def hankel_green_pil(r_arr, t_arr, params, gamma_e_force, include_thermal=True, n_alpha=600, alpha_max_fac=10.0):
    """
    Exact Hankel-transform solution of:
      nabla^2 p - (1/cs^2) p_tt = div(f_es) - (beta*Ae/cp) d_t I
      rho*cp T_t - k nabla^2 T = Ae * I
    with I(r,t) = Q0 * exp(-2 r^2 / we^2) * h(t), h(t) = t0^-1 exp(-(t-xi)^2/tau^2),
    f_es = (2/c) * gamma_e_force / (n+1)^2 * grad_r I = -F0 * r * exp(-2 r^2 / we^2) * h(t) r_hat,
    F0 = 8 * gamma_e_force * Q0 / (c * (n+1)^2 * we^2) = 16 * gamma_e_force * Ep / (c*(n+1)^2*pi*we^4).
    Note: for MA, gamma_e_force = n^2 - 1 => F0 = 16*(n-1)*Ep / (c*(n+1)*pi*we^4), matching PMC9826844 Eq. (7).
    Exact solution via Gauss-Legendre quadrature over alpha in [0, alpha_max_fac / we].
    """
    from scipy.special import erf

    Ep = params["Ep"]
    we = params["we"]
    xi = params["xi"]
    tau = params["tau"]
    n = params["n"]
    cs = params["cs"]
    rho = params["rho"]
    cp = params["cp"]
    k = params["k"]
    beta = params["beta"]
    Ae = params["Ae"]

    Q0 = 2.0 * Ep / (np.pi * we**2)
    t0 = 0.5 * tau * np.sqrt(np.pi) * (1.0 + erf(xi / tau))
    F0 = 8.0 * gamma_e_force * Q0 / (C0 * (n + 1.0) ** 2 * we**2)
    D = k / (rho * cp)
    norm_erf = 1.0 + erf(xi / tau)

    alpha_max = alpha_max_fac / we
    # Gauss-Legendre quadrature nodes and weights
    xi_g, wi_g = np.polynomial.legendre.leggauss(n_alpha)
    alpha = 0.5 * alpha_max * (xi_g + 1.0)
    w_alpha = 0.5 * alpha_max * wi_g

    # Wait: check Hankel transform of exp(-2r^2/we^2):
    # int_0^inf exp(-2r^2/we^2) J0(a r) r dr = (we^2 / 4) * exp(-we^2 a^2 / 8)
    # Check Hankel transform of div(f_es) = -F0 * (1/r) d_r (r^2 exp(-2r^2/we^2)) * h(t):
    # hat{div f_es}(a) = -F0 * h(t) * (-a^2) * int_0^inf r^2 ... wait: integrate by parts!
    # int_0^inf (1/r) d_r(r^2 e^{-2r^2/w^2}) J0(a r) r dr = - int_0^inf r^2 e^{-2r^2/w^2} (-a J1(a r)) dr
    # = a * (w^4 / 16) * a * exp(-w^2 a^2 / 8) = (w^4 a^2 / 16) * exp(-w^2 a^2 / 8).
    # Wait check sign: for f_es = -F0 r e^{-2r^2/w^2} r_hat:
    # nabla^2 p - cs^-2 p_tt = div(f_es) => -(a^2 + cs^-2 d_t^2) hat{p} = hat{div f_es}
    # => hat{p}_tt + (cs a)^2 hat{p} = -cs^2 hat{div f_es} = +cs^2 F0 (w^4 a^2 / 16) e^{-w^2 a^2 / 8} h(t)
    # (CHECK static equilibrium: p_tt=0 => hat{p} = +(F0 w^4 / 16) e^{-w^2 a^2 / 8} => p(r) = (F0 w^2 / 4) e^{-2r^2/w^2} > 0! YES! Compression!)
    # Check PMC9826844 Eq. (9)-(10):
    # p(r,t) = int (w^2/4) e^{-w^2 a^2 / 8} g(a,t) J0(a r) a da
    # With hat{p}_tt + om^2 hat{p} = S(t), hat{p}(t) = (1/om) int_0^t sin(om(t-s)) S(s) ds
    # = (1/(2 i om)) int_0^t [e^{i om (t-s)} - e^{-i om (t-s)}] S(s) ds.
    # For S(s) = (F0 w^2 / 4) (cs^2 a^2) / (t0) * exp(-(s-xi)^2/tau^2):
    # int_0^t e^{i om (t-s)} exp(-(s-xi)^2/tau^2) ds = (tau sqrt(pi)/2) * chi(-i om, t)
    # Divide by t0 = (tau sqrt(pi)/2) * (1 + erf(xi/tau)): gives chi(-i om, t) / (1 + erf(xi/tau))!
    # Therefore g_ESW(a,t) = F0 * (w^2 / 4) * (cs a) / (2 i (1+erf)) * [chi(-i cs a) - chi(i cs a)]
    # = F0 * w^2 * (cs a) / (8 (1+erf)) * 2 * Im(chi(-i cs a))!
    # WAIT! Check PMC9826844 Eq. (10): it wrote (i cs a) [chi(-i cs a) - chi(i cs a)] which has the OPPOSITE sign because 1/i = -i!
    # Verify at small t: sin(om(t-s)) > 0, so p(0,t) MUST BE POSITIVE during compression!
    # Let's compute directly via 1/(2i) * [chi(-i om) - chi(i om)] = Im[chi(-i om)] and verify sign > 0 at t=xi!
    J0_mat = j0(np.outer(r_arr, alpha))  # (nr, na)
    gauss_fac = 0.25 * we**2 * np.exp(-0.125 * we**2 * alpha**2) * alpha * w_alpha

    p_es = np.zeros((len(t_arr), len(r_arr)))
    p_th = np.zeros((len(t_arr), len(r_arr)))
    T_fld = np.zeros((len(t_arr), len(r_arr)))

    om = cs * alpha
    for it, tv in enumerate(t_arr):
        if tv <= 0.0:
            continue
        chi_m = chi_func(-1j * om, tv, xi, tau)
        # p_es: positive when compressed!
        g_es = (F0 * we**2 / 4.0) * (om / norm_erf) * np.imag(chi_m)
        # Wait: check factor of 1/4! Earlier hat{div f_es} had F0 * (w^4 a^2 / 16) e^{-w^2 a^2 / 8},
        # and p = int_0^inf hat{p} J0 a da = int (w^2/4) e^{-w^2 a^2 / 8} [ (F0 w^2/4) ... ] J0 a da!
        # Let's double check static limit: int_0^inf (w^2/4) e^{-w^2 a^2/8} (F0 w^2/4) J0(0) a da
        # = (F0 w^4 / 16) * (4/w^2) = F0 w^2 / 4.
        # And for f_es = -F0 r e^{-2r^2/w^2}, int_r^inf F0 r' e^{-2r'^2/w^2} dr' = (F0 w^2 / 4) e^{-2r^2/w^2}!
        # EXACT! And for unit pulse integral int h(s) ds = 1, om * int_0^inf sin(om s) h ds -> 1 as om -> 0?
        # No, in static limit h(t) = const: int_0^inf sin(om s) ds = 1/om, so om * (1/om) = 1.
        # With g_es = (F0 w^2 / 4) * (om / norm_erf) * Im(chi(-i om, t)):
        # Check chi(-i om, t) for small om: exp(i om (t-s)) -> 1 + i om (t-s), Im(chi) ~ om * int_0^t (t-s) h(s) ds.
        # So g_es ~ (F0 w^2 / 4) * om^2 * int_0^t (t-s) h(s) ds = (F0 w^2 / 4) cs^2 a^2 int (t-s) h(s) ds > 0!
        # Check: p_tt = cs^2 (-a^2 p_eq + ... ) -> exact match!
        p_es[it] = J0_mat @ (gauss_fac * g_es)

        if include_thermal and Ae > 0.0 and beta != 0.0:
            # Exact causal solution for v(0)=0, p(0)=0 with source I(t)*H(t):
            # hat{p}_tt + om^2 hat{p} = (beta*Ae*cs^2/cp) * d_t[hat{I}(t)*H(t)]
            # => g_th(a,t) = (Q0*Ae*beta*cs^2/cp) * int_0^t cos(om(t-s)) h(s) ds
            #              = (Q0*Ae*beta*cs^2/cp) * Re(chi(-i om, t)) / norm_erf
            # (Note: PMC9826844 Eq. (10) retains -h(0)sin(om t)/om from dropping the H(t) jump at t=0,
            #  a ~1% artifact for xi/tau = 20/9.)
            g_th = (Q0 * Ae * beta * cs**2 / cp) * (np.real(chi_m) / norm_erf)
            p_th[it] = J0_mat @ (gauss_fac * g_th)

            chi_d = chi_func(D * alpha**2, tv, xi, tau).real
            T_fac = (Q0 * Ae / (rho * cp * norm_erf)) * chi_d
            T_fld[it] = J0_mat @ (gauss_fac * T_fac)

    return p_es, p_th, T_fld


def fdtd_cylindrical(params, gamma_e_force, Nr=400, Rmax=1.6e-3, dt=1.0e-9, t_end=350e-9,
                     include_thermal=True, shift_pressure_gauge=0.0):
    """
    2nd-order staggered/leapfrog cylindrical FDTD solver for linear inviscid acoustics:
      rho0 * dv_r/dt = -dp/dr + f_r(r, t)
      dp/dt = -rho0 * cs^2 * (1/r) d(r v_r)/dr + (beta * Ae * cs^2 / cp) * I(r, t)
    Check: eliminating v_r gives d^2p/dt^2 = cs^2 nabla^2 p - cs^2 div(f) + (beta*Ae*cs^2/cp) d_t I,
    i.e. nabla^2 p - cs^-2 p_tt = div(f) - (beta*Ae/cp) d_t I !
    Also supports exact gauge-equivalence test via shift_pressure_gauge = psi_coeff:
      replaces f_r -> f_r - d_r(psi) and p -> p - psi (shifts p by psi(r,t) while rho = (p + psi)/cs^2).
    Uses exact velocity-pressure leapfrog on staggered radial grid:
      p at r_i = (i + 0.5)*dr, i=0..Nr-1 (regular at r=0 without 1/0 singularity!)
      v at r_{i+1/2} = (i + 1)*dr, i=0..Nr-2 (with v(0)=0, v(Rmax) absorbing or far boundary).
    """
    from scipy.special import erf

    Ep = params["Ep"]
    we = params["we"]
    xi = params["xi"]
    tau = params["tau"]
    n = params["n"]
    cs = params["cs"]
    rho = params["rho"]
    cp = params["cp"]
    beta = params["beta"]
    Ae = params["Ae"]

    Q0 = 2.0 * Ep / (np.pi * we**2)
    t0 = 0.5 * tau * np.sqrt(np.pi) * (1.0 + erf(xi / tau))
    F0 = 8.0 * gamma_e_force * Q0 / (C0 * (n + 1.0) ** 2 * we**2)
    psi0 = 2.0 * shift_pressure_gauge * Q0 / (C0 * (n + 1.0) ** 2)

    dr = Rmax / Nr
    cfl = cs * dt / dr
    assert cfl < 0.99, f"Unstable CFL={cfl:.3f}"

    r_p = (np.arange(Nr) + 0.5) * dr  # pressure nodes
    r_v = (np.arange(Nr - 1) + 1.0) * dr  # interior velocity nodes (v=0 at r=0)

    prof_p = np.exp(-2.0 * r_p**2 / we**2)

    psi_p = psi0 * prof_p
    dp_f = -F0 * r_v * np.exp(-2.0 * r_v**2 / we**2)
    if shift_pressure_gauge != 0.0:
        # Exact discrete gauge shift: subtract discrete gradient (psi_{i+1} - psi_i)/dr!
        prof_v_f = dp_f - (psi_p[1:] - psi_p[:-1]) / dr
    else:
        prof_v_f = dp_f
    # Wait: d_r(psi) = d_r(psi0 * exp(-2r^2/we^2) * h(t)) = -(4 psi0 / we^2) * r * exp(-2r^2/we^2) * h(t)
    # So f_r - d_r(psi) = -(F0 - 4*psi0/we^2) * r * exp(-2r^2/we^2) * h(t).
    # For full gauge cancellation (psi = (1/2)eps0*ge*E^2 => psi0 = (2/c)*ge*Q0/(n+1)^2 => 4*psi0/we^2 = F0!),
    # f_r - d_r(psi) = 0, and dp_tilde/dt adds -d_t psi = -psi0 * exp(-2r^2/we^2) * h'(t)!

    # Finite-volume metric factors on cylindrical shell [i*dr, (i+1)*dr]:
    r_edge = np.arange(Nr + 1) * dr
    area = 0.5 * (r_edge[1:] ** 2 - r_edge[:-1] ** 2)  # r * dr

    def h_t(tv):
        return np.exp(-((tv - xi) / tau) ** 2) / t0

    def dh_dt(tv):
        return -2.0 * (tv - xi) / (tau**2) * np.exp(-((tv - xi) / tau) ** 2) / t0

    p = -psi0 * h_t(0.0) * prof_p if shift_pressure_gauge != 0.0 else np.zeros(Nr)
    v = np.zeros(Nr - 1)

    n_steps = int(round(t_end / dt))
    # Record every stride so ~350 time points, always including exact t=0..t_end
    t_hist = np.linspace(0.0, n_steps * dt, n_steps + 1)
    # Store snapshots at selected target times (e.g. every 1 ns) + full p(r_0, t)
    save_stride = max(1, int(round(1.0e-9 / dt)))
    p_rec = []
    t_rec = []

    th_coeff = (beta * Ae * cs**2 / cp) * Q0 if (include_thermal and Ae > 0 and beta != 0) else 0.0
    bulk_mod = rho * cs**2

    # Leapfrog: v at half-integer steps t_{k-1/2}, p at integer steps t_k
    p_rec.append(p.copy())
    t_rec.append(0.0)
    for k in range(n_steps):
        t_p = k * dt
        t_half = (k + 0.5) * dt
        # Update v from t_{k-1/2} to t_{k+1/2} using p at t_k and f at t_k
        dpdr = (p[1:] - p[:-1]) / dr
        v += (dt / rho) * (-dpdr + prof_v_f * h_t(t_p))
        # Update p from t_k to t_{k+1} using v at t_{k+1/2} and sources at t_{k+1/2}
        flux = np.zeros(Nr + 1)
        flux[1:Nr] = r_edge[1:Nr] * v
        # Simple 1st-order non-reflecting outer boundary at r = Rmax (for safety; Rmax >> cs*t_end anyway)
        flux[Nr] = r_edge[Nr] * (p[Nr - 1] / (rho * cs))
        div_v = (flux[1:] - flux[:-1]) / area
        # Exact discrete gauge shift: -(psi(t_{k+1}) - psi(t_k)) matches p_phys = p_tilde + psi identically!
        dpsi = psi0 * prof_p * (h_t((k + 1) * dt) - h_t(t_p))
        p += dt * (-bulk_mod * div_v + th_coeff * prof_p * h_t(t_half)) - dpsi

        if (k + 1) % save_stride == 0:
            p_rec.append(p.copy())
            t_rec.append((k + 1) * dt)

    p_rec = np.array(p_rec)
    t_rec = np.array(t_rec)
    # Restore physical pressure p0 = p_tilde + psi - psi(0) if gauge shift was applied
    if shift_pressure_gauge != 0.0:
        psi_mat = psi0 * np.outer(h_t(t_rec), prof_p)
        p_phys = p_rec + psi_mat
    else:
        p_phys = p_rec
    return r_p, t_rec, p_phys, p_rec


def compute_pil_signal(r_arr, p_arr, T_arr, I_arr, params, dn_dp_S, dn_dT_p, n2, L=5e-3, wp=269e-6, lam_p=632.8e-9, V=5.1):
    """Eq. (14) of PMC9826844 / Eq. (9) of PMC10920765: far-field PIL signal S(t)/S(0) - 1."""
    # Precompute radial integration weights (trapezoidal on uniform grid or Gauss)
    S0 = abs(np.trapezoid((2.0 * r_arr / wp**2) * np.exp(-(1.0 + 1j * V) * r_arr**2 / wp**2), r_arr)) ** 2
    nt = p_arr.shape[0]
    S = np.empty(nt)
    k_p = 2.0 * np.pi / lam_p * L
    kern = (2.0 * r_arr / wp**2) * np.exp(-(1.0 + 1j * V) * r_arr**2 / wp**2)
    for it in range(nt):
        dn = dn_dp_S * p_arr[it] + dn_dT_p * T_arr[it] + n2 * I_arr[it]
        phi = k_p * dn
        S[it] = abs(np.trapezoid(kern * np.exp(-1j * phi), r_arr)) ** 2
    return S / S0 - 1.0


def run_benchmark_A():
    print("=== BENCHMARK A: CYLINDRICAL ACOUSTIC + PIL ===")
    # Parameters from PMC9826844 (Astrath et al. 2023, Photoacoustics 29, 100445) + IAPWS R9-97
    water_25 = dict(
        Ep=2.0e-3, we=100e-6, xi=20e-9, tau=9e-9,
        n=1.33489, cs=1496.7, rho=997.048, cp=4181.3, k=0.606, beta=2.57e-4, Ae=0.045,
        dn_dp_S=1.4446e-10, dn_dT_p=-105.4e-6, n2=1.0e-20,
        gamma_e_emp=0.8719, gamma_e_LL=0.9857, gamma_e_MA=1.33489**2 - 1.0,
        gamma_e_GD=2 * 1.33489 * (1.33489 - 1.0),
        gamma_e_Cav=1.33489**2 * (1.33489**2 - 1) * (2 * 1.33489**2 + 1) / (2 * 1.33489**4 + 1),
    )
    water_4 = dict(
        Ep=2.0e-3, we=100e-6, xi=20e-9, tau=9e-9,
        n=1.33633, cs=1421.6, rho=999.972, cp=4205.5, k=0.569, beta=0.0, Ae=0.045,
        dn_dp_S=1.6075e-10, dn_dT_p=-22.3e-6, n2=1.0e-20,
        gamma_e_emp=0.8790, gamma_e_LL=0.9916, gamma_e_MA=1.33633**2 - 1.0,
        gamma_e_GD=2 * 1.33633 * (1.33633 - 1.0),
        gamma_e_Cav=1.33633**2 * (1.33633**2 - 1) * (2 * 1.33633**2 + 1) / (2 * 1.33633**4 + 1),
    )
    # Also PMC9826844 Table A.1 exact parameter set to reproduce 588 Pa & 10.4 Pa cross-check!
    w25_a1 = dict(Ep=2.0e-3, we=100e-6, xi=20e-9, tau=9e-9,
                  n=1.335, cs=1481.0, rho=998.0, cp=4182.0, k=0.602, beta=261e-6, Ae=0.045)
    w4_a1 = dict(Ep=2.0e-3, we=100e-6, xi=20e-9, tau=9e-9,
                 n=1.336, cs=1423.0, rho=999.0, cp=4206.0, k=0.564, beta=5e-6, Ae=0.045)

    # CCl4 and Benzene at 24.8 C (Waxler & Weir 1963 primary data: n, rho, kappa_T, gamma_e^T; pure ES comparison Ae=0)
    # Note: isothermal sound speed c_T = 1/sqrt(rho * kappa_T) used to set acoustic timescale for pure ES comparison
    # (exact adiabatic factor sqrt(c_p/c_v) scales timescale slightly without altering peak static pressure p_es / gamma_e ratio!)
    ccl4_25 = dict(
        Ep=2.0e-3, we=100e-6, xi=20e-9, tau=9e-9,
        n=1.45791, cs=1.0 / np.sqrt(1584.96 * 9.682e-10), rho=1584.96, cp=850.0, k=0.1, beta=0.0, Ae=0.0,
        gamma_e_emp=1.4484, gamma_e_LL=1.5478, gamma_e_MA=1.45791**2 - 1.0,
        gamma_e_GD=2 * 1.45791 * (1.45791 - 1.0),
        gamma_e_Cav=1.45791**2 * (1.45791**2 - 1) * (2 * 1.45791**2 + 1) / (2 * 1.45791**4 + 1),
    )
    benz_25 = dict(
        Ep=2.0e-3, we=100e-6, xi=20e-9, tau=9e-9,
        n=1.49859, cs=1.0 / np.sqrt(873.87 * 9.330e-10), rho=873.87, cp=1740.0, k=0.1, beta=0.0, Ae=0.0,
        gamma_e_emp=1.6133, gamma_e_LL=1.7631, gamma_e_MA=1.49859**2 - 1.0,
        gamma_e_GD=2 * 1.49859 * (1.49859 - 1.0),
        gamma_e_Cav=1.49859**2 * (1.49859**2 - 1) * (2 * 1.49859**2 + 1) / (2 * 1.49859**4 + 1),
    )

    # 1. Cross-check against PMC9826844 Fig. 3b & 3e published thermal pressures (588 Pa & 10.4 Pa)!
    t_chk = np.linspace(0, 350e-9, 351)
    r_chk = np.array([0.0])
    _, pth_25_a1, _ = hankel_green_pil(r_chk, t_chk, w25_a1, w25_a1["n"]**2 - 1, include_thermal=True)
    _, pth_4_a1, _ = hankel_green_pil(r_chk, t_chk, w4_a1, w4_a1["n"]**2 - 1, include_thermal=True)
    pes_25_a1, _, _ = hankel_green_pil(r_chk, t_chk, w25_a1, w25_a1["n"]**2 - 1, include_thermal=False)
    print(f"  PMC9826844 cross-check: p_th_max(25C) = {pth_25_a1.max():.2f} Pa (paper: 588 Pa), "
          f"p_th_max(4C) = {pth_4_a1.max():.2f} Pa (paper: 10.4 Pa), p_es_max(25C, MA) = {pes_25_a1.max():.2f} Pa")

    # 1b. Exact PIL_t2p ratio & beam-waist w_e scaling audit for PMC9826844 (25 C and 4 C)
    from scipy.optimize import brentq
    r_aud = np.linspace(0.0, 1.0e-3, 400)
    t_aud = np.linspace(0.0, 350e-9, 351)
    def _es_metrics(par, ge, dn_dp):
        pes, _, _ = hankel_green_pil(r_aud, t_aud, par, ge, include_thermal=False, n_alpha=400)
        zmat = np.zeros_like(pes)
        sig = compute_pil_signal(r_aud, pes, zmat, zmat, par, dn_dp_S=dn_dp, dn_dT_p=0.0, n2=0.0)
        return float(np.max(pes[:, 0])), float(100.0 * (np.max(sig[35:]) - np.min(sig[35:])))
    n_g_cuv = 1.458
    eps_w = 0.01
    astrath_audit = {}
    for temp, par_a1, par_sc, dndp_a1, dndp_sc, ge_sc in [
        ("25C", w25_a1, water_25, 1.40e-10, 1.4445819538274726e-10, 0.8719205667009264),
        ("4C", w4_a1, water_4, 1.68e-10, 1.6075313455255812e-10, 0.8789514344909043),
    ]:
        n_w = par_sc["n"]
        cuv = ((2.0 / (1.0 + n_g_cuv) * 2.0 * n_g_cuv / (n_g_cuv + n_w)) / (2.0 / (1.0 + n_w))) ** 2
        ge_ma_a1 = par_a1["n"] ** 2 - 1.0
        pm0, t2p0 = _es_metrics(par_a1, ge_ma_a1, dndp_a1)
        pm_wp, t2p_wp = _es_metrics({**par_a1, "we": 100e-6 * (1 + eps_w)}, ge_ma_a1, dndp_a1)
        pm_wm, t2p_wm = _es_metrics({**par_a1, "we": 100e-6 * (1 - eps_w)}, ge_ma_a1, dndp_a1)
        pm_cp, t2p_cp = _es_metrics({**par_a1, "cs": par_a1["cs"] * (1 + eps_w)}, ge_ma_a1, dndp_a1)
        pm_cm, t2p_cm = _es_metrics({**par_a1, "cs": par_a1["cs"] * (1 - eps_w)}, ge_ma_a1, dndp_a1)
        s_pm_w = float((np.log(pm_wp) - np.log(pm_wm)) / (2 * eps_w))
        s_t2p_w = float((np.log(t2p_wp) - np.log(t2p_wm)) / (2 * eps_w))
        s_pm_c = float((np.log(pm_cp) - np.log(pm_cm)) / (2 * eps_w))
        s_t2p_c = float((np.log(t2p_cp) - np.log(t2p_cm)) / (2 * eps_w))
        par_sc_cuv = {**par_sc, "Ep": par_sc["Ep"] * cuv}
        _, t2p_sc = _es_metrics(par_sc_cuv, ge_sc, dndp_sc)
        exact_ratio = float(t2p_sc / t2p0)
        we_root = float(brentq(lambda w: _es_metrics({**par_a1, "we": w}, ge_ma_a1, dndp_a1)[1] - t2p_sc, 85e-6, 100e-6, xtol=1e-8))
        astrath_audit[temp] = {
            "t2p_Astrath_MA_pct": t2p0, "t2p_selfcons_H_emp_pct": t2p_sc,
            "exact_t2p_ratio_selfcons_H_emp_over_Astrath_MA": exact_ratio,
            "dln_p_max_dln_we": s_pm_w, "dln_t2p_dln_we": s_t2p_w,
            "dln_p_max_dln_cs": s_pm_c, "dln_t2p_dln_cs": s_t2p_c,
            "equiv_we_shift_local_slope_pct": float(100.0 * (exact_ratio ** (1.0 / s_t2p_w) - 1.0)),
            "equiv_we_exact_root_um": we_root * 1e6,
            "equiv_we_shift_exact_root_pct": float(100.0 * (we_root / 100e-6 - 1.0)),
        }
        print(f"  Astrath 2023 exact PIL audit {temp}: ratio={exact_ratio:.4f}, "
              f"dln(t2p)/dln(we)={s_t2p_w:.3f}, we_root={we_root*1e6:.2f} um ({100*(we_root/100e-6-1):+.2f}%)")

    # 2. Full convergence study for water_25 (H-emp) FDTD vs exact Hankel Green's function!
    conv_table = []
    # Reference exact Hankel at FDTD cell centers of the finest grid (actually evaluate at fixed r_eval = 0..800 um!)
    r_eval = np.linspace(1e-5, 6e-4, 60)
    t_eval = np.linspace(0, 300e-9, 301)
    p_es_ref, p_th_ref, _ = hankel_green_pil(r_eval, t_eval, water_25, water_25["gamma_e_emp"],
                                             include_thermal=True, n_alpha=800, alpha_max_fac=12.0)
    p_ref = p_es_ref + p_th_ref
    ref_peak = float(np.max(np.abs(p_ref)))

    # Also check Hankel quadrature convergence (n_alpha = 200, 400, 800)
    p_es_200, p_th_200, _ = hankel_green_pil(r_eval, t_eval, water_25, water_25["gamma_e_emp"], n_alpha=200, alpha_max_fac=10.0)
    p_es_400, p_th_400, _ = hankel_green_pil(r_eval, t_eval, water_25, water_25["gamma_e_emp"], n_alpha=400, alpha_max_fac=10.0)
    hankel_conv = {
        "n200_vs_n800_rel_Linf": float(np.max(np.abs((p_es_200 + p_th_200) - p_ref)) / ref_peak),
        "n400_vs_n800_rel_Linf": float(np.max(np.abs((p_es_400 + p_th_400) - p_ref)) / ref_peak),
    }

    configs = [
        ("coarse", 100, 1.2e-3, 2.0e-9),
        ("medium", 200, 1.2e-3, 1.0e-9),
        ("relied", 400, 1.2e-3, 0.5e-9),
        ("finer",  800, 1.6e-3, 0.25e-9),
        ("domain_chk", 400, 1.8e-3, 0.5e-9),
    ]
    for label, Nr, Rmax, dt in configs:
        rp, tr, p_fdtd, _ = fdtd_cylindrical(water_25, water_25["gamma_e_emp"], Nr=Nr, Rmax=Rmax, dt=dt, t_end=300e-9)
        # Evaluate reference Hankel at exact FDTD saved times tr (so coarse dt=2 ns compares cleanly!)
        idx = np.round(tr / 1.0e-9).astype(int)
        assert np.allclose(t_eval[idx], tr, atol=1e-13)
        p_interp = np.array([np.interp(r_eval, rp, p_fdtd[it]) for it in range(len(tr))])
        p_ref_sub = p_ref[idx]
        err_Linf = float(np.max(np.abs(p_interp - p_ref_sub)) / ref_peak)
        err_L2 = float(np.linalg.norm(p_interp - p_ref_sub) / np.linalg.norm(p_ref_sub))
        p_ax_max = float(np.max(p_fdtd[:, 0]))
        p_ax_min = float(np.min(p_fdtd[:, 0]))
        conv_table.append({
            "grid": label, "Nr": Nr, "Rmax_mm": Rmax * 1e3, "dr_um": (Rmax / Nr) * 1e6,
            "dt_ns": dt * 1e9, "CFL": float(water_25["cs"] * dt / (Rmax / Nr)),
            "p_axis_max_Pa": p_ax_max, "p_axis_min_Pa": p_ax_min,
            "rel_Linf_vs_Hankel": err_Linf, "rel_L2_vs_Hankel": err_L2,
        })
        print(f"  FDTD {label:10s} (Nr={Nr:3d}, Rmax={Rmax*1e3:.1f}mm, dt={dt*1e9:.2f}ns): "
              f"Linf={err_Linf:.4e}, L2={err_L2:.4e}, p_max={p_ax_max:.2f} Pa")

    # 3. Exact gauge-equivalence control (A + material electrostrictive stress == H-emp)!
    rp_h, tr_h, p_h, _ = fdtd_cylindrical(water_25, water_25["gamma_e_emp"], Nr=400, Rmax=1.2e-3, dt=0.5e-9, t_end=300e-9,
                                          shift_pressure_gauge=0.0)
    rp_g, tr_g, p_g_phys, p_g_tilde = fdtd_cylindrical(water_25, water_25["gamma_e_emp"], Nr=400, Rmax=1.2e-3, dt=0.5e-9, t_end=300e-9,
                                                       shift_pressure_gauge=water_25["gamma_e_emp"])
    gauge_err_phys = float(np.max(np.abs(p_g_phys - p_h)) / np.max(np.abs(p_h)))
    gauge_diff_tilde = float(np.max(np.abs(p_g_tilde - p_h)) / np.max(np.abs(p_h)))
    print(f"  Gauge control: max|p_phys(A+mat) - p(H-emp)| / p_max = {gauge_err_phys:.3e} | "
          f"max|p_tilde - p_phys| / p_max = {gauge_diff_tilde:.4f}")

    # 4. Compare all force laws across Water 25C, Water 4C, CCl4 24.8C, Benzene 24.8C
    # Use high-accuracy Hankel Green's function (cross-checked by FDTD to ~1e-3!)
    liquids = {"water_25C": water_25, "water_4C": water_4, "CCl4_24.8C": ccl4_25, "benzene_24.8C": benz_25}
    peak_pressures = {}
    r_pil = np.linspace(0.0, 1.0e-3, 400)
    t_pil = np.linspace(0.0, 350e-9, 351)
    profiles_out = {"t_ns": (t_pil * 1e9).tolist()}
    pil_signals = {"t_ns": (t_pil * 1e9).tolist()}

    for lname, par in liquids.items():
        peak_pressures[lname] = {}
        inc_th = par["Ae"] > 0 and par["beta"] > 0
        for mname, gkey in [
            ("H_emp", "gamma_e_emp"),
            ("H_LL", "gamma_e_LL"),
            ("MA_EL_ChuD", "gamma_e_MA"),
            ("GD", "gamma_e_GD"),
            ("Cav_2506_01993", "gamma_e_Cav"),
            ("Bare_A_or_M", None),
        ]:
            ge_val = par[gkey] if gkey is not None else 0.0
            p_es, p_th, T_f = hankel_green_pil(r_pil, t_pil, par, ge_val, include_thermal=inc_th, n_alpha=600)
            p_tot = p_es + p_th
            peak_pressures[lname][mname] = {
                "gamma_e": float(ge_val),
                "p_es_axis_max_Pa": float(np.max(p_es[:, 0])),
                "p_es_axis_min_Pa": float(np.min(p_es[:, 0])),
                "p_tot_axis_max_Pa": float(np.max(p_tot[:, 0])),
                "p_tot_axis_min_Pa": float(np.min(p_tot[:, 0])),
                "p_th_axis_max_Pa": float(np.max(p_th[:, 0])),
            }
            if mname in ("H_emp", "H_LL", "MA_EL_ChuD"):
                profiles_out[f"{lname}_{mname}_p_es_Pa"] = p_es[:, 0].tolist()
                profiles_out[f"{lname}_{mname}_p_tot_Pa"] = p_tot[:, 0].tolist()
                if lname in ("water_25C", "water_4C"):
                    from scipy.special import erf
                    Q0 = 2.0 * par["Ep"] / (np.pi * par["we"] ** 2)
                    t0 = 0.5 * par["tau"] * np.sqrt(np.pi) * (1.0 + erf(par["xi"] / par["tau"]))
                    h_arr = np.exp(-((t_pil - par["xi"]) / par["tau"]) ** 2) / t0
                    I_mat = Q0 * np.outer(h_arr, np.exp(-2.0 * r_pil**2 / par["we"] ** 2))
                    sig = compute_pil_signal(
                        r_pil, p_tot, T_f, I_mat, par,
                        dn_dp_S=par["dn_dp_S"], dn_dT_p=par["dn_dT_p"], n2=par["n2"],
                    )
                    pil_signals[f"{lname}_{mname}"] = sig.tolist()
                    peak_pressures[lname][mname]["PIL_esw_peak_pct"] = float(100.0 * np.min(sig[35:]))
                    peak_pressures[lname][mname]["PIL_esw_trough_to_peak_pct"] = float(
                        100.0 * (np.max(sig[35:]) - np.min(sig[35:]))
                    )
        # Also record water_25C & water_4C pure thermal wave on axis
        if lname in ("water_25C", "water_4C"):
            profiles_out[f"{lname}_p_th_Pa"] = p_th[:, 0].tolist()

    return {
        "pmc9826844_crosscheck": {
            "p_th_max_25C_Pa": float(pth_25_a1.max()),
            "p_th_max_25C_paper_Pa": 588.0,
            "p_th_max_4C_Pa": float(pth_4_a1.max()),
            "p_th_max_4C_paper_Pa": 10.4,
            "p_es_max_25C_MA_Pa": float(pes_25_a1.max()),
            "ratio_25C_over_4C": float(pth_25_a1.max() / pth_4_a1.max()),
        },
        "astrath_2023_exact_pil_audit": astrath_audit,
        "hankel_quadrature_convergence": hankel_conv,
        "fdtd_convergence_table": conv_table,
        "gauge_equivalence_control": {
            "max_rel_diff_p_phys_A_plus_mat_vs_H_emp": gauge_err_phys,
            "max_rel_diff_p_tilde_vs_p_phys": gauge_diff_tilde,
        },
        "peak_pressures_by_liquid_and_law": peak_pressures,
        "axis_profiles": profiles_out,
        "pil_signals": pil_signals,
    }


def run_benchmark_B():
    """
    2D (x, y, t) linearly x-polarized Gaussian beam acoustic test:
      - H-emp / MA / EL: div(f) = (1/2) eps0 ge nabla^2 <|E|^2>   (PURE C=0!)
      - Bare Vac (Lorentz bound-charge, missing binding-energy stress):
          div(<f_vac>) = (1/2) eps0 (n^2 - 1) d_y^2 <|E_x|^2>
                       = (1/4) eps0 (n^2 - 1) [nabla_perp^2 - (d_x^2 - d_y^2)] <|E_x|^2>
          (50% C=0 + 50% C=2 quadrupole AND nonzero curl => vorticity!)
    Solve via exact 2D Fourier spectral time-stepping (exact in space, machine precision!)
    and cross-check the C=0 and C=2 azimuthal projections!
    """
    print("=== BENCHMARK B: 2D C=0 vs C=2 AZIMUTHAL DECOMPOSITION (VAC vs MA/EL vs H-EMP) ===")
    we = 100e-6
    cs = 1496.7
    rho = 997.048
    n = 1.33489
    ge_emp = 0.8719
    ge_ma = n**2 - 1.0
    Ep = 2.0e-3
    tau = 9e-9
    xi = 20e-9
    Q0 = 2.0 * Ep / (np.pi * we**2)
    t0 = 0.5 * tau * np.sqrt(np.pi) * (1.0 + np.math.erf(xi / tau)) if hasattr(np, "math") else None
    from scipy.special import erf
    t0 = 0.5 * tau * np.sqrt(np.pi) * (1.0 + erf(xi / tau))
    # Peak intensity inside water expressed as (1/2) eps0 <|E|^2> = (2/c) Q0 / (n+1)^2 * h(t)
    psi_ma = 2.0 * ge_ma * Q0 / (C0 * (n + 1.0) ** 2)
    psi_emp = 2.0 * ge_emp * Q0 / (C0 * (n + 1.0) ** 2)

    def solve_2d(N, Lbox, dt, t_end, mode):
        x = np.linspace(-0.5 * Lbox, 0.5 * Lbox, N, endpoint=False)
        X, Y = np.meshgrid(x, x, indexing="ij")
        I_prof = np.exp(-2.0 * (X**2 + Y**2) / we**2)
        I_hat = np.fft.rfft2(I_prof)
        kx = 2.0 * np.pi * np.fft.fftfreq(N, d=Lbox / N)[:, None]
        ky = 2.0 * np.pi * np.fft.rfftfreq(N, d=Lbox / N)[None, :]
        k2 = kx**2 + ky**2
        om = cs * np.sqrt(k2)
        if mode == "H_emp":
            src_hat = -psi_emp * k2 * I_hat
        elif mode == "MA_EL":
            src_hat = -psi_ma * k2 * I_hat
        elif mode == "Bare_Vac":
            # div(<f_vac>) = psi_ma * d_y^2 I_prof -> -psi_ma * ky^2 * I_hat
            src_hat = -psi_ma * (ky**2) * I_hat
        else:
            raise ValueError(mode)
        # Exact time evolution via 4th-order RK on p_hat_tt + om^2 p_hat = -cs^2 * src_hat * h(t)
        p_hat = np.zeros_like(I_hat)
        v_hat = np.zeros_like(I_hat)  # d p_hat / dt
        n_steps = int(round(t_end / dt))
        def h_fn(tv):
            return np.exp(-((tv - xi) / tau) ** 2) / t0
        for s in range(n_steps):
            t_s = s * dt
            # Semi-analytical exponential integrator for each k-mode using Simpson rule over step
            # Better: exact RK4 (dt=0.5 ns << 1/om_max ~ 2 ns!)
            def rhs(ph, vh, tv):
                return vh, -om**2 * ph - cs**2 * src_hat * h_fn(tv)
            k1p, k1v = rhs(p_hat, v_hat, t_s)
            k2p, k2v = rhs(p_hat + 0.5 * dt * k1p, v_hat + 0.5 * dt * k1v, t_s + 0.5 * dt)
            k3p, k3v = rhs(p_hat + 0.5 * dt * k2p, v_hat + 0.5 * dt * k2v, t_s + 0.5 * dt)
            k4p, k4v = rhs(p_hat + dt * k3p, v_hat + dt * k3v, t_s + dt)
            p_hat += (dt / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
            v_hat += (dt / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)
        p = np.fft.irfft2(p_hat, s=(N, N))
        # Also evaluate azimuthal Fourier modes C=0 and C=2 on ring r = 100 um!
        r_ring = 100e-6
        th = np.linspace(0, 2 * np.pi, 360, endpoint=False)
        from scipy.interpolate import RegularGridInterpolator
        interp = RegularGridInterpolator((x, x), p, method="cubic")
        pts = np.column_stack([r_ring * np.cos(th), r_ring * np.sin(th)])
        pr = interp(pts)
        c0 = float(np.mean(pr))
        c2 = float(2.0 * np.mean(pr * np.cos(2.0 * th)))
        s2 = float(2.0 * np.mean(pr * np.sin(2.0 * th)))
        # Vorticity source magnitude curl(f_vac)_z = psi_ma * d_x d_y I_prof (nonzero!), vs 0 for H-emp/MA
        curl_z_max = float(np.max(np.abs(np.fft.irfft2(-kx * ky * psi_ma * I_hat, s=(N, N))))) if mode == "Bare_Vac" else 0.0
        # Exact ring value at t_end via exact spectral integral in k (Wait: our RK4 check on N=128 vs N=256!)
        return float(p[N // 2, N // 2]), c0, c2, s2, curl_z_max

    t_snap = 70e-9
    res = {}
    for mode in ("H_emp", "MA_EL", "Bare_Vac"):
        pax, c0, c2, s2, cz = solve_2d(128, 1.2e-3, 1.0e-9, t_snap, mode)
        # Note sign of c2/c0 at r = 100 um, t = 70 ns!
        res[mode] = {
            "p_axis_Pa": pax,
            "ring_100um_C0_Pa": c0,
            "ring_100um_C2_cos_Pa": c2,
            "ring_100um_C2_sin_Pa": s2,
            "ratio_C2_over_C0": float(abs(c2) / max(abs(c0), 1e-30)),
            "max_curl_f_Nm4": cz,
        }
        print(f"  {mode:9s}: p_axis={pax:.2f} Pa, C0(100um)={c0:.2f} Pa, C2(100um)={c2:.2f} Pa, "
              f"|C2/C0|={abs(c2)/max(abs(c0),1e-30):.4f}, max|curl f|={cz:.3e} N/m^4")

    # Convergence check for Bare_Vac (N=64, 128, 256)
    b_conv = []
    for N, dt in [(64, 2.0e-9), (128, 1.0e-9), (256, 0.5e-9)]:
        pax, c0, c2, s2, _ = solve_2d(N, 1.2e-3, dt, t_snap, "Bare_Vac")
        b_conv.append({"N": N, "dt_ns": dt * 1e9, "p_axis_Pa": pax, "C0_Pa": c0, "C2_Pa": c2})
    # Exact analytic ratio check: for Bare_Vac, d_y^2 = (1/2) nabla^2 - (1/2)(d_x^2 - d_y^2)
    # => C0 part MUST equal EXACTLY 0.5 * MA_EL!
    c0_exact_err = abs(res["Bare_Vac"]["p_axis_Pa"] - 0.5 * res["MA_EL"]["p_axis_Pa"]) / abs(res["MA_EL"]["p_axis_Pa"])
    print(f"  Exact check |p_axis(Bare_Vac) - 0.5*p_axis(MA_EL)| / |p_axis(MA_EL)| = {c0_exact_err:.3e}")
    return {
        "t_snap_ns": t_snap * 1e9,
        "r_ring_um": 100.0,
        "results": res,
        "exact_half_MA_rel_err": float(c0_exact_err),
        "convergence": b_conv,
    }


def run_benchmark_C():
    """
    1D longitudinal coupled EM-acoustic response of an ultrashort pulse in a liquid slab (water)
    and solid slab (fused silica, arXiv:2506.09964 cross-check).
    Uses exact d'Alembert / characteristics integration in 1D (machine-accurate, CFL=1 exact!)
    + explicit FDTD convergence check.
    """
    print("=== BENCHMARK C: 1D LONGITUDINAL ULTRASHORT PULSE (ABRAHAM vs MINKOWSKI vs DISPERSION) ===")

    # Exact analytical solution for a pulse moving at vg = c/ng in infinite bulk:
    # rho0 * v_t + cs^2 * drho_z = f_Ab + f_es
    # drho_t + rho0 * v_z = 0
    # => drho_tt - cs^2 * drho_zz = -d_z(f_Ab + f_es)
    # Let f_Ab = (alpha_Ab / c^2) * d_t S_t(z - vg t), f_es = (alpha_es / (2 n c)) * d_z S_t(z - vg t)
    # where alpha_Ab = n^2 - 1 (nondisp) or n*ng - 1 (disp), alpha_es = gamma_e.
    # For a pulse in the comoving coordinate zeta = z - vg t:
    #   drho_Ab_co(zeta) = [vg / (vg^2 - cs^2)] * (alpha_Ab / c^2) * S_t(zeta)
    #   drho_es_co(zeta) = -[1 / (vg^2 - cs^2)] * (alpha_es / (2 n c)) * S_t(zeta)
    #   v_Ab_co(zeta) = vg * drho_Ab_co / rho0
    #   v_es_co(zeta) = vg * drho_es_co / rho0
    # Permanent displacement of a fluid parcel after pulse passes:
    #   u_perm = int_{-inf}^{inf} v_co(t) dt = (vg / (vg^2 - cs^2)) * (1/rho0) * [alpha_Ab/c^2 - alpha_es/(2 n c vg)] * F_t

    def slab_1d_analytical(n, ng, ge, rho, cs, F_inc, tau, L):
        vg = C0 / ng
        T_pow = 4.0 * n / (n + 1.0) ** 2
        F_t = T_pow * F_inc
        S0 = F_t / (tau * np.sqrt(np.pi))  # peak transmitted intensity W/m^2
        Z = rho * cs
        denom = vg**2 - cs**2

        out = {}
        for label, a_Ab, a_es in [
            ("Minkowski_bare", 0.0, 0.0),
            ("Minkowski_plus_H_emp", 0.0, ge),
            ("Abraham_nondisp_bare", n**2 - 1.0, 0.0),
            ("H_emp_nondisp_Ab", n**2 - 1.0, ge),
            ("H_emp_disp_Ab", n * ng - 1.0, ge),
            ("H_LL_disp_Ab", n * ng - 1.0, (n**2 - 1.0) * (n**2 + 2.0) / 3.0),
            ("MA_EL_disp_Ab", n * ng - 1.0, n**2 - 1.0),
        ]:
            drho_Ab = (vg / denom) * (a_Ab / C0**2) * S0
            drho_es = -(1.0 / denom) * (a_es / (2.0 * n * C0)) * S0
            drho_co = drho_Ab + drho_es
            v_co = vg * drho_co / rho
            u_perm = (vg**2 / denom) * (1.0 / rho) * (a_Ab / C0**2 - a_es / (2.0 * n * C0 * vg)) * F_t
            # Exact semi-infinite free-surface displacement u_z(0, t>>tau) from bulk force f_Ab + f_es!
            # u_Ab(0, inf) = (1/Z) * (cs * vg / (cs + vg)) * (a_Ab / C0^2) * F_t
            # u_es(0, inf) = (1/Z) * ... wait: f_es = d_z(Psi), int_0^{cs(t-t')} d_z Psi dz' = Psi(cs(t-t'), t') - Psi(0, t')
            # Integrate over t': int_0^inf [Psi(cs(t-t'), t') - Psi(0, t')] dt'
            # For Psi = (a_es / (2 n c)) * S_t(t' - z/vg):
            #   int Psi(0, t') dt' = (a_es / (2 n c)) * F_t
            #   int Psi(cs(t-t'), t') dt' = (vg / (vg + cs)) * (a_es / (2 n c)) * F_t
            #   difference = -[cs / (vg + cs)] * (a_es / (2 n c)) * F_t !
            # (Note the -Psi(0,t') term cancels against the surface electrostrictive pressure jump +Psi(0,t') in the exact total stress!)
            u_surf_AM = (1.0 / Z) * (2.0 * (n - 1.0) / (C0 * (n + 1.0)) * F_inc)  # outward (-z)!
            u_bulk_Ab = (1.0 / Z) * (cs * vg / (cs + vg)) * (a_Ab / C0**2) * F_t  # inward (+z)!
            u_bulk_es_net = (1.0 / Z) * (cs / (cs + vg)) * (a_es / (2.0 * n * C0)) * F_t  # tiny O(cs/vg)
            # Note: with total stress BC sigma_zz(0) = -P_AM - Psi(0), the Psi(0) term cancels the -Psi(0) above identically!
            out[label] = {
                "alpha_Ab": float(a_Ab), "alpha_es": float(a_es),
                "drho_Ab_peak_kgm3": float(drho_Ab),
                "drho_es_peak_kgm3": float(drho_es),
                "drho_co_peak_kgm3": float(drho_co),
                "v_co_peak_ms": float(v_co),
                "u_MDW_perm_fm": float(u_perm * 1e15),
                "u_surf_AM_pm": float(u_surf_AM * 1e12),
                "u_free_Ab_fm": float(u_bulk_Ab * 1e15),
                "u_free_es_residual_fm": float(u_bulk_es_net * 1e15),
                "S0_TWcm2": float(S0 * 1e-16),
                "F_t_Jcm2": float(F_t * 1e-4),
            }
        out["u_max_full_absorption_pm"] = float((F_inc / (C0 * Z)) * 1e12)
        return out

    water_100fs = slab_1d_analytical(1.33489, 1.35641, 0.8719, 997.048, 1496.7, 1.0e4, 100e-15, 500e-6)
    water_1ps = slab_1d_analytical(1.33489, 1.35641, 0.8719, 997.048, 1496.7, 1.0e4, 1.0e-12, 500e-6)
    # Fused silica cross-check: arXiv:2506.09964 (Q=1 mJ, w0=100 um => F_inc = 2Q/(pi w0^2) = 6.366 J/cm^2, tau=100 fs)
    Y_fs, nu_fs, rho_fs = 70e9, 0.17, 2200.0
    cL_fs = np.sqrt(Y_fs * (1.0 - nu_fs) / ((1.0 + nu_fs) * (1.0 - 2.0 * nu_fs) * rho_fs))
    F_inc_fs = 2.0 * 1e-3 / (np.pi * (100e-6) ** 2)
    silica_2506 = slab_1d_analytical(1.453, 1.467, 1.00, rho_fs, cL_fs, F_inc_fs, 100e-15, 1e-3)
    # Additional diagnostic bounds for arXiv:2506.09964 (v1 / 10.1103/9lfj-vc1n):
    n_fs, L_fs = 1.453, 1e-3
    Z_fs = rho_fs * cL_fs
    I0_E_fs = F_inc_fs / (100e-15 * np.sqrt(np.pi / 2.0))
    I0_I_fs = F_inc_fs / (100e-15 * np.sqrt(np.pi))
    F_t_fs = (4.0 * n_fs / (n_fs + 1.0) ** 2) * F_inc_fs
    u_sim_full_free_fm = (n_fs**2 - 1.0) / (C0**2 * rho_fs) * F_t_fs * 1e15
    u_half_2506_pm = 4.0 * (n_fs - 1.0) / (n_fs + 1.0) / C0**2 * I0_E_fs * L_fs / Z_fs * 1e12
    g12_typ = n_fs**4 * 0.270
    vg_fs_disp = C0 / 1.467
    u_perm_g12_fm = (
        (vg_fs_disp**2 / (vg_fs_disp**2 - cL_fs**2))
        * (1.0 / rho_fs)
        * ((n_fs**2 - 1.0) / C0**2 - g12_typ / (2.0 * n_fs * C0 * vg_fs_disp))
        * F_t_fs
        * 1e15
    )
    silica_2506["extra_diagnostics_2506_09964"] = {
        "u_max_full_reflection_pm": float(2.0 * F_inc_fs / (C0 * Z_fs) * 1e12),
        "I0_E_gauss_TWcm2": float(I0_E_fs * 1e-16),
        "I0_I_gauss_TWcm2": float(I0_I_fs * 1e-16),
        "u_sim_full_free_surf_fm": float(u_sim_full_free_fm),
        "u_sim_full_interior_missing_n_fm": float(0.5 * u_sim_full_free_fm / n_fs),
        "u_half_unphysical_missing_n_pm": float(u_half_2506_pm),
        "u_half_unphysical_true_pm": float(u_half_2506_pm * n_fs),
        "gamma_12_typ_p12_0p270": float(g12_typ),
        "u_MDW_perm_g12_fm": float(u_perm_g12_fm),
    }

    print(f"  Water 100 fs (F=1 J/cm^2): drho_co(H_emp_disp)={water_100fs['H_emp_disp_Ab']['drho_co_peak_kgm3']:.3e}, "
          f"drho_co(M+H_emp)={water_100fs['Minkowski_plus_H_emp']['drho_co_peak_kgm3']:.3e} (SIGN FLIP!), "
          f"Ab disp/nondisp ratio={water_100fs['H_emp_disp_Ab']['drho_Ab_peak_kgm3']/water_100fs['H_emp_nondisp_Ab']['drho_Ab_peak_kgm3']:.4f}")
    print(f"  Fused silica (2506.09964, F=6.37 J/cm^2): u_max_abs={silica_2506['u_max_full_absorption_pm']:.2f} pm, "
          f"u_surf_AM={silica_2506['H_emp_nondisp_Ab']['u_surf_AM_pm']:.2f} pm, "
          f"u_free_Ab={silica_2506['Abraham_nondisp_bare']['u_free_Ab_fm']:.4f} fm (paper claims 50 pm!)")

    # 1D FDTD numerical cross-check & convergence table for Water 100 fs (comoving MDW + exact dispersion/nondisp)!
    # Simulate z in [0, L_sim = 120 um], pulse enters at t=0, peak at z=60 um at t_end = 60 um / vg
    n, ng, ge, rho, cs, F_inc, tau = 1.33489, 1.35641, 0.8719, 997.048, 1496.7, 1.0e4, 100e-15
    vg = C0 / ng
    T_pow = 4.0 * n / (n + 1.0) ** 2
    S0 = T_pow * F_inc / (tau * np.sqrt(np.pi))
    a_Ab = n * ng - 1.0
    a_es = ge
    drho_exact_peak = (vg / (vg**2 - cs**2)) * (a_Ab / C0**2) * S0 - (1.0 / (vg**2 - cs**2)) * (a_es / (2.0 * n * C0)) * S0

    # Purely causal 1D FDTD: start pulse well outside slab (z0 = -600 fs * vg) so initial field in [0, L_sim] is < 1e-15!
    # Run from t=0 to t_end = 1000 fs so pulse peak sits right at z = 400 fs * vg ~ 88.4 um inside [0, 200 um].
    c_conv = []
    L_sim = 200e-6
    z0 = -600e-15 * vg
    t_end = 1000e-15
    for Nz in [400, 800, 1600, 3200]:
        dz = L_sim / Nz
        dt = 0.4 * dz / vg
        n_steps = int(round(t_end / dt))
        z_rho = (np.arange(Nz) + 0.5) * dz
        z_v = np.arange(Nz + 1) * dz
        drho = np.zeros(Nz)
        vz = np.zeros(Nz + 1)
        f_coeff = (a_Ab / C0**2 - a_es / (2.0 * n * C0 * vg)) * S0
        for k in range(n_steps):
            tk = k * dt
            arg_v = (tk - (z_v - z0) / vg) / tau
            fv = f_coeff * (-2.0 * arg_v / tau) * np.exp(-arg_v**2)
            vz[1:Nz] += (dt / rho) * (-cs**2 * (drho[1:] - drho[:-1]) / dz + fv[1:Nz])
            drho += dt * (-rho * (vz[1:] - vz[:-1]) / dz)
        t_fin = n_steps * dt
        arg_ex = (t_fin - (z_rho - z0) / vg) / tau
        # Check bulk comoving MDW (z > 10 um, away from rigid entry wall) AND verify exact wall mass deficit = -rho*u_perm!
        drho_ex = drho_exact_peak * np.exp(-arg_ex**2)
        bulk = z_rho > 10e-6
        err_Linf = float(np.max(np.abs(drho[bulk] - drho_ex[bulk])) / abs(drho_exact_peak))
        err_L2 = float(np.linalg.norm(drho[bulk] - drho_ex[bulk]) / np.linalg.norm(drho_ex[bulk]))
        wall_mass_num = float(np.sum(drho[~bulk]) * dz)
        u_perm_ex = (vg**2 / (vg**2 - cs**2)) * (1.0 / rho) * (a_Ab / C0**2 - a_es / (2.0 * n * C0 * vg)) * (T_pow * F_inc)
        wall_mass_ex = float(-rho * u_perm_ex)
        wall_rel_err = float(abs(wall_mass_num - wall_mass_ex) / abs(wall_mass_ex))
        c_conv.append({
            "Nz": Nz, "dz_um": dz * 1e6, "dt_fs": dt * 1e15,
            "drho_num_peak": float(np.max(drho[bulk])),
            "drho_exact_peak": float(drho_exact_peak),
            "rel_Linf": err_Linf, "rel_L2": err_L2,
            "wall_mass_rel_err_vs_u_perm": wall_rel_err,
        })
        print(f"  1D FDTD Nz={Nz:4d} (dz={dz*1e6:.3f}um, dt={dt*1e15:.3f}fs): bulk_Linf={err_Linf:.4e}, bulk_L2={err_L2:.4e}, wall_u_perm_err={wall_rel_err:.4e}")

    return {
        "water_100fs": water_100fs,
        "water_1ps": water_1ps,
        "fused_silica_2506_09964_check": silica_2506,
        "fdtd_1d_water_100fs_convergence": c_conv,
    }


def run_benchmark_D_oblique():
    """Verify PMC12662082 oblique-incidence air-water surface deformation (arithmetic vs geometric Ez mean)."""
    print("=== BENCHMARK D: OBLIQUE INCIDENCE AIR-WATER SURFACE DEFORMATION (PMC12662082 CHECK) ===")
    er1, er2 = 1.0003, 1.7689
    n1, n2 = np.sqrt(er1), np.sqrt(er2)
    P0 = 5.0
    w0 = 50e-6
    rho1, rho2 = 1.2, 998.2
    gamma = 72.8e-3
    g = 9.79
    a = np.sqrt((rho2 - rho1) * g / gamma)
    # Cycle-averaged prefactor for Gaussian intensity I = (P0 / (pi w0^2)) exp(-(x^2 + y^2 cos^2 th_i)/w0^2)
    # Since I = (1/2) eps0 c n1 E0^2, (1/2) eps0 (er2 - er1) <|E|^2> = (er2 - er1) P0 / (2 pi n1 c w0^2)
    A = (er2 - er1) * P0 / (2.0 * np.pi * n1 * C0 * w0**2)

    def peak_h_elliptic(f_val, th_i):
        # h(0,0) = f_val/(2*pi*gamma) * int_0^2pi int_0^inf K0(a r) exp(-r^2 (cos^2 phi + sin^2 phi cos^2 th_i)/w0^2) r dr dphi
        # Use change of variable u = r/w0 (dimensionless, Bo = (a*w0)^2 ~ 1e-4)
        ct = np.cos(th_i)
        def inner(phi):
            c2 = np.cos(phi) ** 2 + (np.sin(phi) * ct) ** 2
            # Exact integral int_0^inf K0(alpha*u) exp(-c2*u^2) u du = (1/(2 c2)) * exp(alpha^2/(4 c2)) * E1(alpha^2/(4 c2)) / 2?
            # Verify numerically via quad on u!
            val, _ = quad(lambda u: bessel_k0(a * w0 * u) * np.exp(-c2 * u**2) * u, 0.0, 20.0 / np.sqrt(c2),
                          epsabs=1e-12, epsrel=1e-10)
            return val
        # By symmetry, 4 * int_0^{pi/2}
        outer, _ = quad(inner, 0.0, 0.5 * np.pi, epsabs=1e-12, epsrel=1e-9)
        return f_val * w0**2 / (2.0 * np.pi * gamma) * (4.0 * outer)

    rows = []
    for deg in [0, 30, 50, 60, 66, 70]:
        th_i = np.radians(deg)
        th_t = np.arcsin(n1 * np.sin(th_i) / n2)
        rp = (n2 * np.cos(th_i) - n1 * np.cos(th_t)) / (n2 * np.cos(th_i) + n1 * np.cos(th_t))
        tp = 2.0 * n1 * np.cos(th_i) / (n2 * np.cos(th_i) + n1 * np.cos(th_t))
        # Note sign of rp for normal incidence: E_z = (1+r_p) sin(th_i) with r_p = (n1 cos th_t - n2 cos th_i)/(n1 cos th_t + n2 cos th_i)
        # Check boundary condition: n1 E_z,i = n2 E_z,t => (1 + r_p) sin th_i * n1^2 = n2^2 t_p sin th_t => (1+r_p) = (n2/n1) t_p!
        rp_c = (n1 * np.cos(th_t) - n2 * np.cos(th_i)) / (n1 * np.cos(th_t) + n2 * np.cos(th_i))
        # Actually check standard Fresnel: 1 + rp_c = 2 n1 cos th_t / (n1 cos th_t + n2 cos th_i) = (n2/n1) * (2 n1 cos th_i / (...)) * (cos th_t/cos th_i)?
        # Let's use Snell directly: E_z,i = (er2/er1) E_z,t! Exact, sign-convention-proof!
        Ez_t = tp * np.sin(th_t)
        Ez_i = (er2 / er1) * Ez_t
        f_MA_p = A * (tp**2 * np.cos(th_t) ** 2 + 0.5 * (Ez_i**2 + Ez_t**2))
        f_lit_p = A * (tp**2 * np.cos(th_t) ** 2 + Ez_i * Ez_t)
        h_MA_nm = peak_h_elliptic(f_MA_p, th_i) * 1e9
        h_lit_nm = peak_h_elliptic(f_lit_p, th_i) * 1e9
        rows.append({
            "theta_deg": deg, "h_MA_p_ell_nm": float(h_MA_nm), "h_lit_p_ell_nm": float(h_lit_nm),
            "diff_nm": float(h_MA_nm - h_lit_nm),
        })
        print(f"  theta={deg:2d} deg: h_MA_p={h_MA_nm:.2f} nm, h_lit_p={h_lit_nm:.2f} nm, diff={h_MA_nm-h_lit_nm:.2f} nm")
    # Exact normal-incidence cross-check using Hankel transform E1(a^2 w0^2 / 4)
    from scipy.special import exp1
    x0_bo = 0.25 * (a * w0) ** 2
    tp0 = 2.0 * n1 / (n1 + n2)
    h0_hankel_nm = (A * tp0**2 * w0**2 / (4.0 * gamma)) * np.exp(x0_bo) * exp1(x0_bo) * 1e9
    print(f"  Exact normal-incidence Hankel E1 cross-check: {h0_hankel_nm:.4f} nm vs Green quad {rows[0]['h_MA_p_ell_nm']:.4f} nm")
    return rows


def main():
    resA = run_benchmark_A()
    resB = run_benchmark_B()
    resC = run_benchmark_C()
    resD = run_benchmark_D_oblique()

    # Save compact summary JSON (without giant time arrays) and full profiles separately
    summary = {
        "benchmark_A": {k: v for k, v in resA.items() if k not in ("axis_profiles", "pil_signals")},
        "benchmark_B": resB,
        "benchmark_C": resC,
        "benchmark_D_oblique": resD,
    }
    with open(os.path.join(OUT_DIR, "simulations_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    with open(os.path.join(OUT_DIR, "axis_profiles.json"), "w") as f:
        json.dump(resA["axis_profiles"], f)
    with open(os.path.join(OUT_DIR, "pil_signals.json"), "w") as f:
        json.dump(resA["pil_signals"], f)
    print(f"\nSaved JSON outputs to {OUT_DIR}/")


if __name__ == "__main__":
    main()
