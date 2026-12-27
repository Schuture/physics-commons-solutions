#!/usr/bin/env python3
"""PC-004000. Two-branch direct ATI model with lab-frame attenuation.

Reproduce the loss and resolution tests, the original illustrative
displacement calibration, the abstract two-branch Gaussian-state thresholds
in lab amplitude b, and the field-consistent strong-field ATI calibration
checks. Run from any directory. Set BLAS thread counts to one before launching.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid
from scipy.linalg import expm, eigvalsh, eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import eval_hermite, gammaln

# Also expose the original public functions from this module.
if __package__:
    from .mixed_loss import (Branch, bipartite_log_neg, complex_thermal_en,
                             duan_simon_2branch, exact_displaced_parity,
                             gaussian_bounds, log_negativity, loss_kernel_x,
                             optimize_chsh_2branch, optimize_parity,
                             quadrature_witness, thermal_en, z_only)
    from .feasibility import (E0_AU, abstract_feasibility_study, compare_old,
                              cover_complex_fixed_E0_chsh, mixed_en,
                              mode_volume, parity_upper,
                              strong_field_fixed_E0_study,
                              strong_field_scaled_study,
                              unconstrained_field_diagnostic, upward)
else:
    from mixed_loss import (Branch, bipartite_log_neg, complex_thermal_en,
                            duan_simon_2branch, exact_displaced_parity,
                            gaussian_bounds, log_negativity, loss_kernel_x,
                            optimize_chsh_2branch, optimize_parity,
                            quadrature_witness, thermal_en, z_only)
    from feasibility import (E0_AU, abstract_feasibility_study, compare_old,
                             cover_complex_fixed_E0_chsh, mixed_en,
                             mode_volume, parity_upper,
                             strong_field_fixed_E0_study,
                             strong_field_scaled_study,
                             unconstrained_field_diagnostic, upward)

DATA_DIR = Path(__file__).resolve().parent / "data"


def verify_kernel_and_parity():
    """Verify exact Gaussian kernel & displaced parity vs Fock-space Kraus channel."""
    N = 36
    r, eta = 0.5, 0.70
    b1, b2 = 0.30 + 0.15j, -0.25 + 0.10j
    bm = 0.18 - 0.22j
    a = np.diag(np.sqrt(np.arange(1, N)), 1)
    ad = a.T
    S = expm(0.5 * r * (a @ a - ad @ ad))
    D1 = expm(b1 * ad - np.conj(b1) * a)
    D2 = expm(b2 * ad - np.conj(b2) * a)
    Dm = expm(bm * ad - np.conj(bm) * a)
    vac = np.zeros(N); vac[0] = 1.0
    rho0 = np.outer(D1 @ S @ vac, np.conj(D2 @ S @ vac))
    rho_f = np.zeros((N, N), dtype=complex)
    ak = np.eye(N)
    en = np.diag(eta**(0.5 * np.arange(N)))
    for k in range(N):
        if k > 0: ak = ak @ a
        K = math.sqrt((1.0 - eta)**k / math.factorial(k)) * (en @ ak)
        rho_f += K @ rho0 @ K.T.conj()
    xs = np.linspace(-3.0, 3.0, 25)
    H = np.array([(1.0 / math.pi)**0.25 / math.sqrt(2.0**n * math.factorial(n)) * eval_hermite(n, xs) * np.exp(-0.5 * xs**2) for n in range(N)])
    K_f = H.T @ rho_f @ H
    K_a = loss_kernel_x(xs, b1, b2, r, eta)
    ker_err = float(np.max(np.abs(K_f - K_a)))
    Pi_op = Dm @ np.diag((-1.0)**np.arange(N)) @ Dm.T.conj()
    pi_f = np.trace(Pi_op @ rho_f)
    pi_a = exact_displaced_parity(bm, b1, b2, r, eta)
    pi_err = float(abs(pi_f - pi_a))
    pi_pure = exact_displaced_parity(b1, b1, b1, r, 1.0)
    print(f"=== 1. Kernel & Parity Verification vs Fock Kraus (N={N}, r={r}, eta={eta}) ===")
    print(f"  max |K_fock - K_analytic|  = {ker_err:.3e}")
    print(f"  |Pi_fock - Pi_analytic|    = {pi_err:.3e}  (Fock={pi_f:.6f}, Ana={pi_a:.6f})")
    print(f"  Tr[Pi(b1) |b1,r><b1,r|]    = {pi_pure.real:.12f} (exact = 1.0)")
    return {"ker_err": ker_err, "parity_err": pi_err, "pure_parity": float(pi_pure.real)}


def dati_F(r, omega, t, theta=0.0):
    """Single-mode driving term divided by the lab coupling."""
    return 1j * (math.cosh(r) * np.exp(1j * omega * t) - math.sinh(r) * np.exp(-1j * (omega * t - theta))) / omega


def dati_delta(v, t, t1, E0=0.053, omega=0.057, theta=0.0, n_pts=400):
    """Real-time displacement per epsilon in the large-r approximation."""
    tau = np.linspace(t1, t, n_pts)
    A_cl = -(E0 / omega) * np.sin(omega * tau)
    F_norm = 1j * (np.exp(1j * omega * tau) - np.exp(-1j * (omega * tau - theta))) / omega
    return 0.5 * trapezoid((v + A_cl) * F_norm, tau)


def benchmark_2508_Slin():
    """Illustrative short-trajectory model with real ionization times."""
    E0, omega, Ip = 0.053, 0.057, 0.5
    Up = E0**2 / (4.0 * omega**2)
    v_lim = math.sqrt(2.0 * Up)
    vs = np.linspace(-v_lim, v_lim, 36)

    def slin_for(eps, n_cyc):
        t_end = 2.0 * math.pi * n_cyc / omega
        states_a = []
        states_w = []
        for v in vs:
            s_arg = np.clip(omega * v / E0, -0.99, 0.99)
            phi_0 = math.asin(s_arg)
            alphas_v = []
            weights_v = []
            for k in range(n_cyc):
                for phi in (phi_0, math.pi - phi_0):
                    t_r = (2.0 * math.pi * k + phi) / omega
                    if t_r <= 0 or t_r >= t_end:
                        continue
                    c_phi = abs(math.cos(phi))
                    w_tun = math.exp(-(2.0 * Ip)**1.5 / (3.0 * E0 * max(c_phi, 0.15)))
                    d_v = dati_delta(v, t_end, t_r, E0=E0, omega=omega, theta=0.0, n_pts=200)
                    alphas_v.append(eps * d_v)
                    tau = np.linspace(t_r, t_end, 120)
                    Acl = -(E0 / omega) * np.sin(omega * tau)
                    S_sc = 0.5 * trapezoid((v + Acl)**2, tau) + Ip * t_r
                    weights_v.append(w_tun * np.exp(-1j * S_sc))
            states_a.append(np.array(alphas_v))
            states_w.append(np.array(weights_v))
        n_v = len(vs)
        norms2 = np.zeros(n_v)
        for i in range(n_v):
            ai, wi = states_a[i], states_w[i]
            ov = np.exp(-0.5 * (np.abs(ai)[:, None]**2 + np.abs(ai)[None, :]**2) + np.conj(ai)[:, None] * ai[None, :])
            norms2[i] = max(0.0, float(np.real(np.conj(wi) @ ov @ wi)))
        p_v = norms2 / np.sum(norms2)
        tr_rho2 = 0.0
        for i in range(n_v):
            ai, wi = states_a[i], states_w[i]
            ni = math.sqrt(norms2[i])
            if ni == 0: continue
            for j in range(i, n_v):
                aj, wj = states_a[j], states_w[j]
                nj = math.sqrt(norms2[j])
                if nj == 0: continue
                ov = np.exp(-0.5 * (np.abs(ai)[:, None]**2 + np.abs(aj)[None, :]**2) + np.conj(ai)[:, None] * aj[None, :])
                ip = (np.conj(wi) @ ov @ wj) / (ni * nj)
                contrib = (p_v[i] * p_v[j]) * (abs(ip)**2)
                tr_rho2 += contrib if i == j else 2.0 * contrib
        return 1.0 - tr_rho2

    print("\n=== 2. Illustrative lossless direct ATI calculation ===")
    res = []
    for log_eps in (-4.5, -4.0, -3.5, -3.0, -2.5):
        eps = 10.0**log_eps
        row = {"log10_eps": log_eps, "eps": eps}
        for nc in (2, 5, 10):
            row[f"n{nc}"] = slin_for(eps, nc)
        print(f"  eps=10^{log_eps:+.1f}: S_lin(n=2)={row['n2']:.4f}, S_lin(n=5)={row['n5']:.4f}, S_lin(n=10)={row['n10']:.4f}")
        res.append(row)
    t_end = 2.0 * math.pi * 10 / omega
    d_p = dati_delta(+0.8 * v_lim, t_end, 0.25 * math.pi / omega, E0=E0, omega=omega)
    d_m = dati_delta(-0.8 * v_lim, t_end, 0.25 * math.pi / omega, E0=E0, omega=omega)
    disp_coeff = float(0.5 * abs(d_p - d_m))
    print(f"  Characteristic displacement coefficient |d_p - d_m|/2 = {disp_coeff:.1f} a.u. per unit eps (at n_cyc=10)")
    return res, disp_coeff


def calibration_check(d0):
    """Analytic sine integral and resolution of the historical calibration."""
    omega, E0 = 0.057, 0.053
    v = 0.8 * E0 / (math.sqrt(2) * omega)
    t0, tf = math.pi / (4 * omega), 20 * math.pi / omega
    checks = []
    for n in (400, 800, 1600, 3200, 6400):
        m = 0.5 * abs(dati_delta(v, tf, t0, n_pts=n) - dati_delta(-v, tf, t0, n_pts=n))
        checks.append(dict(points=n, d0=float(m)))
    analytic = v * (1 - math.cos(math.pi / 4)) / omega**2
    return dict(d0_used=d0, analytic=analytic, trapezoid=checks,
                g_rescale_if_analytic=d0 / analytic,
                V_rescale_if_analytic=(analytic / d0)**2,
                delta_at_eps_reference=d0 * 10**(-3.5))


def analyze_2610_16077(disp_coeff=None):
    """Indicative mode-volume scenarios at the reported mean BSV intensity."""
    a0_m = 5.29177210543e-11
    c_SI = 299792458.0
    lam_m = 1600e-9
    omega_au = 0.04556335 / 1.6
    I_1600 = 3.5e12
    E_1600_au = math.sqrt(I_1600 / 3.509445e16)
    print("\n=== 3. 1600 nm coupling and quadrature contrast ===")
    print(f"  omega_1600 = {omega_au:.5f} a.u., intensity-equivalent E_1600 = {E_1600_au:.5f} a.u.")
    rows = []
    for w0_um in (2.0, 5.0, 15.0, 30.0):
        for tau_fs in (15.0, 40.0):
            w0_m = w0_um * 1e-6
            tau_s = tau_fs * 1e-15
            V_m3 = 0.5 * math.pi * w0_m**2 * (c_SI * tau_s)
            V_au = V_m3 / a0_m**3
            g_au = math.sqrt(2.0 * math.pi * omega_au / V_au)
            n_bar = (E_1600_au / (2.0 * g_au))**2
            r_bsv = math.asinh(math.sqrt(n_bar))
            eps_lossless = math.exp(r_bsv) * g_au
            eps_95 = g_au / math.sqrt(0.95 * math.exp(-2 * r_bsv) + 0.05) * math.sqrt(0.95)
            eps_99 = g_au / math.sqrt(0.99 * math.exp(-2 * r_bsv) + 0.01) * math.sqrt(0.99)
            rows.append({"w0_um": w0_um, "tau_fs": tau_fs, "V_eff_lam3": V_m3 / lam_m**3,
                         "g_au": g_au, "n_bar": n_bar, "r_bsv": r_bsv,
                         "eps_lossless": eps_lossless, "eps_eta095": eps_95, "eps_eta099": eps_99})
            print(f"  w0={w0_um:4.1f} um, tau={tau_fs:4.1f} fs: V/lam^3={V_m3/lam_m**3:8.1f} | g={g_au:.2e} a.u. | <n>={n_bar:.2e} | r={r_bsv:.2f} | eps(eta=1)={eps_lossless:.2e} | eps(0.99)={eps_99:.2e} | eps(0.95)={eps_95:.2e}")
    return rows


def grid_convergence(r, loss, grids):
    b = 0.6 * math.exp(-r)
    return [bipartite_log_neg([1, 1], [b, -b], r, 1 - loss, N_x=n, n_sig=m)
            for n, m in grids]


def convergence():
    """Separate position resolution, integration range and thermal cutoff."""
    high = Branch.fixed_delta(0.6, 10.4, 1e-6)
    grids = [(n, 5.5) for n in (80, 160, 240, 320, 400, 480, 640)]
    grids += [(n, 8.5) for n in (400, 640, 800, 960, 1120)]
    grids += [(1280, 10.0)]
    fine = grid_convergence(high.r, high.loss, grids)
    osc = [thermal_en(high.nu, high.w, high.h, levels=m)
           for m in (64, 128, 256, 384, 512, 768, 960, 1152)]
    if abs(fine[-1]["E_N"] - osc[-1]["E_N"]) > 2e-12:
        raise ArithmeticError("high-r convergence check failed")
    print("\n=== 4. Convergence at r=10.4, intensity loss=1e-6 ===")
    for row in fine:
        print("  N_x={N_x:4d}, span={n_sig:4.1f} sigma, legacy={legacy_clipped:.12g}, "
              "normalized={E_N:.12g}".format(**row))
    print("  Oscillator result at 1152 levels:", osc[-1]["E_N"])
    return dict(r=high.r, delta_sq=0.6, loss=high.loss, nu=high.nu,
                grid=fine, thermal_levels=osc,
                Gaussian_bounds=gaussian_bounds(high))


def loss_sweep(d0):
    """Hold the squeezed-frame half separation fixed, changing lab b with r."""
    rows = []
    for r in (10.4, 3.0, 2.0, 1.0, 0.0):
        for loss in (0.0, 1e-8, 1e-6, 1e-4, 0.01, 0.05, 0.10, 0.30):
            a = Branch.fixed_delta(0.6, r, loss)
            levels = 1152 if r == 10.4 and loss == 1.e-6 else None
            en = log_negativity(a, levels=levels)
            lo, hi = gaussian_bounds(a)
            cvq = quadrature_witness(a)
            ch = optimize_parity(a)
            bell_upper = parity_upper(a.nu, a.d, a.q, a.h)
            if ch["B_CHSH_opt"] > bell_upper + 1e-9:
                raise ArithmeticError("parity result exceeds upper bound")
            rows.append(dict(r=r, eta=1 - loss, loss=loss, delta_sq=0.6, beta_lab=a.b,
                             implied_g_at_fixed_d0=a.b / d0, nu=a.nu, **en,
                             Gaussian_bounds=[lo, hi], M_CVQ=cvq["M_CVQ"],
                             B_CHSH=ch["B_CHSH_opt"], B_CHSH_upper=bell_upper,
                             B_sigz_only=ch["B_sigz_only"], settings=ch["scaled_settings"]))
            if r == 10.4:
                print(f'  loss={loss:.1e}, E_N={en["E_N"]:.10g}, '
                      f'M={cvq["M_CVQ"]:.6g}, CHSH={ch["B_CHSH_opt"]:.7g}')
    return rows


def null_control():
    a = Branch.fixed_delta(0.6, 1.0, 0.05)
    return dict(r=a.r, eta=1 - a.loss, delta_sq=0.6, E_N_cl=0.0,
                M_CVQ_cl=a.A * a.B, B_cl=z_only(a))


def lab_fock(b, r, loss, imag_beta, levels):
    """Use the input-mode Fock expansion and a vacuum environment."""
    t, n = math.tanh(r), levels
    f = np.zeros(n)
    f[0] = math.exp(-0.5 * (1 + t) * b * b) / math.sqrt(math.cosh(r))
    for j in range(n - 1):
        f[j + 1] = ((1 + t) * b * f[j] - t * math.sqrt(j) * f[j - 1]) / math.sqrt(j + 1)
    weight = float(f @ f)
    j, k = np.triu_indices(n)
    amp = np.zeros((2 * n, n))
    u = k - j
    amp[j, u] = f[k] * np.exp(0.5 * (gammaln(k + 1) - gammaln(j + 1) - gammaln(u + 1)
                                     + j * np.log1p(-loss) + u * math.log(loss)))
    amp[n + j, u] = (-1.0)**k * amp[j, u]
    rho = (amp @ amp.T) / (2 * weight)
    pt = rho.reshape(2, n, 2, n).transpose(2, 1, 0, 3).reshape(2 * n, 2 * n)
    e = eigvalsh(pt)
    en = math.log2(float(np.abs(e).sum()))
    # At i*imag_beta, D(beta) Pi D(beta)^dagger = D(2 beta) Pi.
    ev_x, vec_x = eigh_tridiagonal(np.zeros(n), np.sqrt(np.arange(1, n)))
    disp = (vec_x * np.exp(2j * imag_beta * ev_x)) @ vec_x.T
    parity = disp * ((-1.0)**np.arange(n))[None, :]
    v = np.einsum('ikjl,lk->ij', rho.reshape(2, n, 2, n), parity)
    bell = 2 * np.hypot(2 * v[0, 1].real, (v[0, 0] - v[1, 1]).real) + 4 * abs(v[0, 1].imag)
    return dict(levels=n, input_norm2=weight, trace=float(np.trace(rho)), E_N=en,
                B_CHSH=float(bell))


def threshold_cross_checks(abstract_phase, fixed_E0_phase, scaled_phase):
    """Cross-check abstract, fixed-E0, and field-scaled 1%/5% working points."""
    checks = []
    for row in abstract_phase:
        loss = row["loss"]
        if loss not in (0.01, 0.05):
            continue
        e = row["EN"]["working_point"]
        b = e["beta_lab"]
        grids = [bipartite_log_neg([1, 1], [b, -b], e["r"], 1 - loss, N_x=n, n_sig=8.5)
                 for n in (320, 480, 640, 800)]
        if abs(grids[-1]["E_N"] - e["achieved"]) > 1e-10:
            raise ArithmeticError("abstract EN position grid disagrees")
        ch = row["CHSH"]["working_point"]
        b_ch = ch["beta_lab"]
        fock = [lab_fock(b_ch, ch["r"], loss, ch["parity_beta_im"], m)
                for m in (96, 160, 240)]
        en_check = mixed_en(b_ch, ch["r"], loss)
        if (abs(fock[-1]["B_CHSH"] - ch["achieved"]) > 1e-10
                or abs(fock[-1]["E_N"] - en_check) > 1e-10):
            raise ArithmeticError("abstract lab Fock benchmark disagrees")
        # Fixed r = 4 comparison in dimensionless b.
        b4_raw = brentq(lambda u: mixed_en(u, 4.0, loss) - 0.10, 0.9 * b, 1.1 * b, xtol=1e-14)
        b4 = upward(b4_raw * 1.00001, 7)
        grid4 = bipartite_log_neg([1, 1], [b4, -b4], 4.0, 1 - loss, N_x=480, n_sig=8.5)
        val4 = mixed_en(b4, 4.0, loss)
        if val4 <= 0.1 or abs(grid4["E_N"] - val4) > 1e-10:
            raise ArithmeticError("r=4 check failed")
        four = dict(r=4.0, E_N_at_unrestricted_b_plus=mixed_en(b, 4.0, loss),
                    beta_lab=b4, achieved=val4, grid=grid4)
        # Cross-check fixed-E0 and field-scaled CHSH working points via lab Fock.
        fe_row = next(r for r in fixed_E0_phase if r["loss"] == loss)
        sc_row = next(r for r in scaled_phase if r["loss"] == loss)
        fe_ch = fe_row["CHSH"]["working_point"]
        sc_ch = sc_row["CHSH"]["working_point"]
        n_fe = 960 if fe_ch["r"] > 2.0 else 240
        n_sc = 560 if sc_ch["r"] > 1.5 else 240
        fock_fe = lab_fock(fe_ch["beta_lab"], fe_ch["r"], loss, fe_ch["parity_beta_im"], n_fe)
        fock_sc = lab_fock(sc_ch["beta_lab"], sc_ch["r"], loss, sc_ch["parity_beta_im"], n_sc)
        if abs(fock_fe["B_CHSH"] - fe_ch["achieved"]) > 1e-9:
            raise ArithmeticError(f"fixed-E0 CHSH lab Fock disagrees: {fock_fe['B_CHSH']} vs {fe_ch['achieved']}")
        if abs(fock_sc["B_CHSH"] - sc_ch["achieved"]) > 1e-9:
            raise ArithmeticError(f"scaled CHSH lab Fock disagrees: {fock_sc['B_CHSH']} vs {sc_ch['achieved']}")
        checks.append(dict(
            loss=loss, EN_point_grid=grids, CHSH_point_lab_fock=fock,
            CHSH_point_thermal_EN=en_check, EN_at_fixed_r4=four,
            fixed_E0_CHSH_lab_fock=fock_fe, scaled_CHSH_lab_fock=fock_sc))
        print(f'  {100*loss:g}% cross-checks: abstract EN grid={grids[-1]["E_N"]:.10f}, '
              f'abstract CHSH Fock={fock[-1]["B_CHSH"]:.10f}, '
              f'fixed-E0 CHSH Fock={fock_fe["B_CHSH"]:.10f}, '
              f'scaled CHSH Fock={fock_sc["B_CHSH"]:.10f}')
    return checks


def complex_trajectory_check(fixed_E0_phase):
    """Evaluate the effect of restoring the dropped antisqueezed displacement
    b_Im from dati_F (analytic d_re = 47.4172, d_im = -114.4752) along E = E0,
    using the exact unitary complex thermal-basis reduction across all 7 losses
    plus an N_x = 600 position-grid cross-check at 50% loss.
    """
    omega, E0 = 0.057, E0_AU
    v0 = 0.8 * E0 / (math.sqrt(2.0) * omega)
    d_re = v0 * (1.0 - math.cos(math.pi / 4.0)) / omega**2
    d_im = -v0 * math.sin(math.pi / 4.0) / omega**2
    en_rows = []
    for row in fixed_E0_phase:
        loss = row["loss"]
        g = row["EN"]["g_upper_au"]
        r = math.asinh(E0 / (2.0 * g))
        en_re = log_negativity(Branch(d_re * g, r, loss), tol=1e-12)["E_N"]
        ans_c = complex_thermal_en(d_re * g, d_im * g, r, loss, tol=1e-12)
        entry = dict(loss=loss, g_au=g, r=r, E_N_real_analytic_d0=en_re,
                     E_N_complex_thermal=ans_c["E_N"],
                     truncation_bound_EN=ans_c["truncation_bound_EN"],
                     diff=ans_c["E_N"] - en_re)
        if loss == 0.50:
            b_c = (d_re + 1j * d_im) * g
            grid_c = bipartite_log_neg([1, 1], [b_c, -b_c], r, 1.0 - loss, N_x=600, n_sig=8.5)["E_N"]
            if abs(grid_c - ans_c["E_N"]) > 1e-12:
                raise ArithmeticError("complex thermal vs position grid mismatch at 50%")
            entry["E_N_complex_grid_N600"] = grid_c
        en_rows.append(entry)
    chsh_certs = {}
    chsh_exclusions = []
    for loss, goal in [(0.05, 1.81), (0.10, 1.41)]:
        cert = cover_complex_fixed_E0_chsh(loss, d_re, d_im, E0, goal=goal)
        chsh_certs[f"{loss:g}"] = cert
        chsh_exclusions.append(dict(
            loss=loss, certified_ceiling=goal,
            all_g_upper_bound=max(cert["max_upper"], cert["small_tail_ub"],
                                  cert["large_tail_ub"]),
            leaves=cert["leaves"]))
    print("  [complex dati_F] EN diffs (0.01%..50%):",
          ", ".join(f"{r['diff']:+.2e}" for r in en_rows))
    print("  [complex dati_F] CHSH certified all-g ceilings:",
          ", ".join(f"{100*r['loss']:g}% < {r['certified_ceiling']:.2f}" for r in chsh_exclusions))
    return dict(d_re_analytic=d_re, d_im_analytic=d_im, ratio_im_to_re=abs(d_im / d_re),
                fixed_E0_EN_comparison=en_rows,
                fixed_E0_CHSH_exclusions=chsh_exclusions), chsh_certs


def main():
    kv = verify_kernel_and_parity()
    if kv["ker_err"] > 1e-8 or kv["parity_err"] > 1e-11:
        raise ArithmeticError("Kraus comparison failed")
    slin_bench, d0 = benchmark_2508_Slin()
    li2610 = analyze_2610_16077()
    conv = convergence()
    print("\n=== 5. Fixed lossless delta_sq=0.6, lab-frame loss ===")
    rows = loss_sweep(d0)
    print("\n=== 6. Abstract two-branch Gaussian thresholds in b, r >= 0 ===")
    abstract_phase, abstract_covers = abstract_feasibility_study()
    field_diag = unconstrained_field_diagnostic(d0, abstract_phase)
    print("\n=== 7. Strong-field consistent checks: fixed E = E0 = 0.053 a.u. ===")
    fixed_E0_phase, fixed_E0_covers = strong_field_fixed_E0_study(d0)
    print("\n=== 8. Strong-field consistent checks: field-scaled b = d0*(E/E0)*g ===")
    scaled_phase, scaled_covers, uncapped_wit = strong_field_scaled_study(d0)
    old = compare_old(d0)
    xchecks = threshold_cross_checks(abstract_phase, fixed_E0_phase, scaled_phase)
    print("\n=== 9. Full complex trajectory displacement diagnostic along E = E0 ===")
    cplx_diag, cplx_certs = complex_trajectory_check(fixed_E0_phase)
    out = {
        "kernel_verification": kv,
        "S_lin_benchmark_2508": slin_bench,
        "disp_coeff_ncyc10": d0,
        "E0_calibration_au": E0_AU,
        "calibration_check": calibration_check(d0),
        "li2026_2610_16077_coupling": li2610,
        "Nx_convergence": grid_convergence(1.5, 0.1, [(n, 5.5) for n in (24, 40, 64, 96, 128)]),
        "high_r_convergence": conv,
        "lossless_two_branch_checks": {
            "delta_sq": 0.6,
            "S_lin": 0.5 * (1 - math.exp(-4 * 0.6**2)),
            "E_N": math.log2(1 + math.sqrt(1 - math.exp(-4 * 0.6**2))),
            "B_arbitrary_dichotomic": 2 * math.sqrt(2 - math.exp(-4 * 0.6**2))},
        "loss_sweep": rows,
        "classical_null_control": null_control(),
        "old_couplings_diagnostic": old,
        "threshold_cross_checks": xchecks,
        "abstract_threshold_convention": {
            "domain": "r >= 0, dimensionless lab-frame half-displacement b >= 0, eta = 1 - intensity loss",
            "b_lower": "All b up to this endpoint excluded by numerical upper bounds over all r >= 0",
            "b_upper": "Working point with a direct mixed-state evaluation",
            "interpretation": "Property of the abstract two-branch Gaussian state; no ATI coupling or mode volume assigned",
            "optical_settings": "arbitrary complex displaced parity, no postselection"},
        "feasibility_phase_map": abstract_phase,
        "unconstrained_field_diagnostic": field_diag,
        "strong_field_fixed_E0": fixed_E0_phase,
        "strong_field_scaled_CHSH": scaled_phase,
        "strong_field_scaled_EN_uncapped_witness": uncapped_wit,
        "complex_trajectory_diagnostic": cplx_diag,
    }
    covers = {
        "abstract": abstract_covers,
        "fixed_E0": fixed_E0_covers,
        "scaled_CHSH": scaled_covers,
        "complex_fixed_E0_CHSH": cplx_certs,
    }
    DATA_DIR.mkdir(exist_ok=True)
    for name, content in [("dati_squeezed_loss", out), ("threshold_covers", covers)]:
        (DATA_DIR / (name + ".json")).write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")
        print(f"Saved data/{name}.json")


if __name__ == "__main__":
    main()
