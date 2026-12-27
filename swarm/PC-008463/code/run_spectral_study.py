"""
Pillar 1 Production Study: Exact 3D Visco-Resistive MHD Linear Stability Sweeps
across Lundquist number S_L in [10^4, 10^12], guide field b_g in [0, 1.5],
box aspect ratio Lz/a (minimum wavenumber kz_min*a = 2*pi*a/Lz), plasma beta_inf,
equilibrium type (Harris zeta=0 vs force-free zeta=1), magnetic Prandtl number Pm,
intrinsic outflow jet vx(y), and out-of-plane shear vz(y).

Self-contained: writes outputs relative to the package data/ directory.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import time
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from cheb_3d_rmhd import solve_incompressible, solve_compressible, resonant_surface

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


def max_growth_1d_kz(b_g, S_a=1e5, Pm=1.0, zeta=0.0, vz0=0.10, av=1.0,
                     N=112, kz_min=0.04, kz_max=0.98):
    """
    Maximize incompressible 3D visco-resistive KHI growth rate over kz inside the
    physical Rayleigh-Chandrasekhar unstable band kz*a < min(0.98, 1.05*sqrt(1-(b_g/vz0)^2))
    (for uniform b_g >= vz0, Howard's semicircle / Chandrasekhar theorem guarantees stability).
    """
    if zeta == 0.0 and b_g >= vz0:
        # Verify at kz_min with high resolution; strictly stable by Chandrasekhar bound
        s = solve_incompressible(
            0.0, float(kz_min), S_a=S_a, Pm=Pm, b_g=b_g, zeta=0.0,
            vz0=vz0, av=av, N=max(N, 128), Ly=max(25.0, 8.0 / kz_min),
            cluster=1.5, require_localized=True
        )
        return float(kz_min), max(0.0, float(s.real)) if s.real > 1e-4 else 0.0

    kz_hi = kz_max
    if zeta == 0.0 and vz0 > 0.0:
        kz_hi = min(kz_max, max(kz_min * 1.5, 1.08 * np.sqrt(max(0.0, 1.0 - (b_g / vz0) ** 2))))

    def neg_g(kz):
        Ly_use = max(20.0, 8.0 / max(float(kz), 0.05))
        s = solve_incompressible(
            0.0, float(kz), S_a=S_a, Pm=Pm, b_g=b_g, zeta=zeta,
            vz0=vz0, av=av, N=N, Ly=Ly_use, cluster=1.5, require_localized=True
        )
        return -float(s.real)

    kzs = np.linspace(kz_min, kz_hi, 8)
    vals = [-neg_g(k) for k in kzs]
    im = int(np.argmax(vals))
    if vals[im] <= 1e-6:
        return float(kzs[im]), max(0.0, float(vals[im]))
    lo = kzs[max(0, im - 1)]
    hi = kzs[min(len(kzs) - 1, im + 1)]
    res = minimize_scalar(neg_g, bounds=(lo, hi), method="bounded", options={"xatol": 2e-3, "maxiter": 10})
    return float(res.x), max(0.0, float(-res.fun))


def find_bg_crit_khi(S_a=1e5, Pm=1.0, zeta=0.0, vz0=0.10, av=1.0,
                     N=112, gamma_thresh=2e-4, kz_min=0.04):
    """Locate exact critical guide field b_g_crit where max_{kz>=kz_min} gamma_KHI(b_g) = gamma_thresh."""
    def f(bg):
        _, g = max_growth_1d_kz(bg, S_a=S_a, Pm=Pm, zeta=zeta, vz0=vz0, av=av, N=N, kz_min=kz_min)
        return g - gamma_thresh

    if f(0.0) <= 0.0:
        return 0.0
    hi = vz0 * 1.01 if zeta == 0.0 else max(1.15 * vz0, 0.05)
    while f(hi) > 0.0 and hi < 2.0:
        hi *= 1.3
    if f(hi) > 0.0:
        return float(hi)
    return float(brentq(f, 0.0, hi, xtol=4e-4, maxiter=20))


def find_bg_crit_fixed_kz_incomp(kz, S_a=1e4, Pm=1.0, vz0=0.12, N=128, gamma_thresh=1e-4):
    """Exact incompressible KHI marginal guide field at a single wavenumber kz (finite Lz/a = 2*pi/kz)."""
    Ly_use = max(16.0, 8.0 / kz)
    def f(bg):
        s = solve_incompressible(
            0.0, float(kz), S_a=S_a, Pm=Pm, b_g=float(bg), zeta=0.0,
            vz0=vz0, N=N, Ly=Ly_use, cluster=1.5, require_localized=True
        )
        return float(s.real) - gamma_thresh

    g0 = f(0.0) + gamma_thresh
    if g0 <= gamma_thresh:
        return 0.0, max(0.0, g0)
    hi = vz0 * 1.02
    return float(brentq(f, 0.0, hi, xtol=2e-4, maxiter=20)), g0


def find_bg_crit_compressible_fixed_kz(kz=0.44, S_a=1e4, Pm=1.0, vz0=0.12,
                                       beta_inf=2.0, density_mode="uniform",
                                       N=72, gamma_thresh=2e-4):
    """Exact compressible 7-variable KHI threshold at wavenumber kz (critical-layer resolved)."""
    def f(bg):
        s = solve_compressible(
            0.0, kz, S_a=S_a, Pm=Pm, b_g=float(bg), zeta=0.0,
            beta_inf=beta_inf, density_mode=density_mode, vz0=vz0,
            N=N, Ly=16.0, cluster=1.5, pure_growing_only=True
        )
        return float(s.real) - gamma_thresh

    g0 = f(0.0) + gamma_thresh
    if g0 <= gamma_thresh:
        return 0.0, max(0.0, g0)
    hi = vz0 * (np.sqrt(1.0 + 1.0 / beta_inf) if density_mode == "isothermal" else 1.0) * 1.15
    while f(hi) > 0.0 and hi < 2.0:
        hi *= 1.3
    if f(hi) > 0.0:
        return float(hi), g0
    return float(brentq(f, 0.0, hi, xtol=3e-4, maxiter=18)), g0


def max_tearing_rate(S_a, b_g=0.0, zeta=0.0, kz_over_kx=0.0, Pm=0.0, N=96):
    """Find fastest tearing mode kx* and growth rate gamma*(a/V_A) for given oblique ratio kz/kx."""
    k_est = 1.36 * (S_a ** (-0.25)) / np.sqrt(1.0 + kz_over_kx**2)
    ks = k_est * np.geomspace(0.45, 2.0, 8)
    best_g, best_k = -1.0, float(k_est)
    for kx in ks:
        kz = kz_over_kx * kx
        s = solve_incompressible(float(kx), float(kz), S_a=S_a, Pm=Pm, b_g=b_g, zeta=zeta, N=N)
        if s.real > best_g:
            best_g, best_k = float(s.real), float(kx)
    lo, hi = best_k * 0.72, best_k * 1.38
    res = minimize_scalar(
        lambda kx: -float(solve_incompressible(float(kx), float(kz_over_kx * kx),
                                               S_a=S_a, Pm=Pm, b_g=b_g, zeta=zeta, N=N).real),
        bounds=(lo, hi), method="bounded", options={"xatol": best_k * 1e-2, "maxiter": 10}
    )
    return float(res.x), max(0.0, float(-res.fun))


def main():
    t0 = time.time()
    out = {}

    print("[1/6] Running benchmarks & 5-level Chebyshev convergence (N=48..160)...", flush=True)
    tearing_bench = []
    for S_a in [1e4, 1e6, 1e8, 1e10, 1e12]:
        k_est = 1.36 * (S_a ** (-0.25))
        s96 = solve_incompressible(k_est, 0.0, S_a=S_a, N=96)
        s128 = solve_incompressible(k_est, 0.0, S_a=S_a, N=128)
        s160 = solve_incompressible(k_est, 0.0, S_a=S_a, N=160)
        tearing_bench.append(dict(
            S_a=S_a, k_est=k_est,
            gS12_N96=float(s96.real * np.sqrt(S_a)),
            gS12_N128=float(s128.real * np.sqrt(S_a)),
            gS12_N160=float(s160.real * np.sqrt(S_a)),
            rel_diff_128_160=float(abs(s128.real - s160.real) / abs(s160.real)),
        ))

    conv_table = []
    for N in [48, 72, 96, 128, 160]:
        s_obl = solve_incompressible(0.3, 0.2, S_a=1e4, b_g=0.5, zeta=0.0, N=N)
        s_khi = solve_incompressible(0.0, 0.45, S_a=1e6, b_g=0.05, vz0=0.10, N=N, Ly=25.0, cluster=1.5, require_localized=True)
        s_jet = solve_incompressible(0.4, 0.0, S_a=1e4, Pm=1.0, b_g=0.0, vx0=1.0, N=N, Ly=20.0, cluster=0.5)
        conv_table.append(dict(
            N=N,
            gamma_oblique_tear=float(s_obl.real),
            gamma_khi_corr=float(s_khi.real),
            gamma_streaming_jet_tear=float(s_jet.real),
        ))

    s_inc_k = solve_incompressible(0.0, 0.45, S_a=1e6, b_g=0.05, vz0=0.10, N=96, Ly=25.0, cluster=1.5, require_localized=True)
    s_cmp_k = solve_compressible(0.0, 0.45, S_a=1e6, b_g=0.05, vz0=0.10, beta_inf=100.0, N=72, Ly=20.0, cluster=1.5, pure_growing_only=True)
    s_inc_t = solve_incompressible(0.3, 0.2, S_a=1e4, b_g=0.5, zeta=0.0, N=96)
    s_cmp_t = solve_compressible(0.3, 0.2, S_a=1e4, b_g=0.5, zeta=0.0, beta_inf=100.0, N=72, pure_growing_only=True)
    cross_check = dict(
        khi_inc=float(s_inc_k.real), khi_cmp_b100=float(s_cmp_k.real),
        khi_rel_diff=float(abs(s_inc_k.real - s_cmp_k.real) / abs(s_inc_k.real)),
        tear_inc=float(s_inc_t.real), tear_cmp_b100=float(s_cmp_t.real),
        tear_rel_diff=float(abs(s_inc_t.real - s_cmp_t.real) / abs(s_inc_t.real)),
    )
    out["benchmarks"] = dict(tearing_coppi_pucci=tearing_bench, convergence=conv_table, cross_check=cross_check)

    print("[2/6] Sweep 1A: 3D oblique tearing spectrum vs b_g (Harris vs Force-Free)...", flush=True)
    oblique_scan = []
    for eq_name, zeta in [("harris", 0.0), ("force_free", 1.0)]:
        for b_g in [0.0, 0.05, 0.15, 0.50, 0.75]:
            angles = []
            for th_deg in [0, 15, 30, 45, 60, 75]:
                ratio = np.tan(np.radians(th_deg))
                kx_star, g_star = max_tearing_rate(1e4, b_g=b_g, zeta=zeta, kz_over_kx=ratio, N=80)
                ys = resonant_surface(kx_star, ratio * kx_star, b_g=b_g, zeta=zeta)
                angles.append(dict(
                    theta_deg=th_deg, kz_over_kx=float(ratio),
                    kx_star=kx_star, kz_star=float(ratio * kx_star),
                    gamma_star=g_star, y_s=ys
                ))
            oblique_scan.append(dict(equilibrium=eq_name, zeta=zeta, b_g=b_g, S_a=1e4, angles=angles))
    out["oblique_tearing"] = oblique_scan

    print("[3/6] Sweep 1B: Intrinsic outflow-jet vx(y) = V_out sech^2(y) (converged N=96)...", flush=True)
    jet_scan = []
    for V_out in [0.0, 0.5, 0.8, 1.0, 1.3, 1.6]:
        for b_g in [0.0, 0.05, 0.30, 0.75]:
            s_2d = solve_incompressible(0.4, 0.0, S_a=1e4, Pm=1.0, b_g=b_g, vx0=V_out, N=96, Ly=20.0, cluster=0.5)
            s_3d = solve_incompressible(0.4, 0.4, S_a=1e4, Pm=1.0, b_g=b_g, vx0=V_out, N=96, Ly=20.0, cluster=0.4)
            jet_scan.append(dict(
                V_out=V_out, b_g=b_g, S_a=1e4, Pm=1.0,
                gamma_2d=float(max(0.0, s_2d.real)), omega_2d=float(-s_2d.imag),
                gamma_3d_45deg=float(max(0.0, s_3d.real)), omega_3d_45deg=float(-s_3d.imag),
            ))
    out["outflow_jet_3d"] = jet_scan

    print("[4/6] Sweep 1C: Corrugation KHI curves, finite-Lz neutral curve, zeta, beta, Pm...", flush=True)
    khi_bg_curves = []
    bg_grid = [0.0, 0.02, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50, 0.75]
    for vz0 in [0.08, 0.10, 0.12, 0.15, 0.20]:
        pts = []
        for bg in bg_grid:
            kzs, gs = max_growth_1d_kz(bg, S_a=1e5, Pm=1.0, zeta=0.0, vz0=vz0, N=72)
            pts.append(dict(b_g=bg, kz_star=kzs, gamma_max=gs))
        khi_bg_curves.append(dict(vz0=vz0, S_a=1e5, Pm=1.0, zeta=0.0, points=pts))

    # Exact finite-box aspect-ratio neutral curve: b_g_crit(kz_min) for Lz/a = 2*pi/kz_min
    finite_lz = []
    for kz_m in [0.05, 0.10, 0.20, 0.30, 2.0 * np.pi / 16.0, 0.44, 0.60, 0.80, 0.90]:
        bg_c15, _ = find_bg_crit_fixed_kz_incomp(kz_m, S_a=5000.0, Pm=1.0, vz0=0.15, N=128, gamma_thresh=1e-4)
        bg_c12, _ = find_bg_crit_fixed_kz_incomp(kz_m, S_a=1e4, Pm=1.0, vz0=0.12, N=128, gamma_thresh=1e-4)
        finite_lz.append(dict(
            kz_a=float(kz_m), Lz_over_a=float(2.0 * np.pi / kz_m),
            bg_crit_vz015_Sa5e3=bg_c15, bg_over_vz_vz015=bg_c15 / 0.15,
            bg_crit_vz012_Sa1e4=bg_c12, bg_over_vz_vz012=bg_c12 / 0.12,
        ))

    zeta_scan = []
    for zeta in [0.0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.25, 0.50, 0.75, 1.0]:
        kzs, gs = max_growth_1d_kz(0.0, S_a=1e5, Pm=1.0, zeta=zeta, vz0=0.12, N=96)
        zeta_scan.append(dict(zeta=zeta, b_g=0.0, vz0=0.12, kz_star=kzs, gamma_max=gs))

    beta_scan = []
    for density_mode in ["uniform", "isothermal"]:
        for beta_inf in [0.5, 1.0, 2.0, 8.0, 64.0]:
            bg_c, g0 = find_bg_crit_compressible_fixed_kz(
                kz=0.44, S_a=1e4, Pm=1.0, vz0=0.12,
                beta_inf=beta_inf, density_mode=density_mode, N=72, gamma_thresh=2e-4
            )
            bg_th = 0.12 * (np.sqrt(1.0 + 1.0 / beta_inf) if density_mode == "isothermal" else 1.0)
            beta_scan.append(dict(
                density_mode=density_mode, beta_inf=beta_inf, vz0=0.12, kz=0.44, S_a=1e4,
                gamma_bg0=g0, b_g_crit=bg_c, b_g_crit_local_VA_theory=float(bg_th)
            ))

    pm_scan = []
    for S_a in [1e3, 1e4, 1e5]:
        for Pm in [0.0, 1.0, 10.0, 50.0]:
            kzs, g0 = max_growth_1d_kz(0.0, S_a=S_a, Pm=Pm, zeta=0.0, vz0=0.12, N=96)
            bg_c = find_bg_crit_khi(S_a=S_a, Pm=Pm, zeta=0.0, vz0=0.12, N=96, gamma_thresh=5e-4)
            pm_scan.append(dict(S_a=S_a, Pm=Pm, vz0=0.12, kz_star=kzs, gamma_bg0=g0, b_g_crit=bg_c))

    out["corrugation_khi"] = dict(
        bg_curves=khi_bg_curves,
        finite_Lz_neutral_curve=finite_lz,
        hybrid_zeta=zeta_scan,
        beta_compressibility=beta_scan,
        prandtl_scan=pm_scan,
    )

    print("[5/6] Sweep 1D: Asymptotic S_L in [10^4, 10^12] KHI vs Tearing crossover...", flush=True)
    coronal_scan = []
    vz0_ref = 0.12
    for S_L in [1e4, 3e4, 1e5, 1e6, 1e8, 1e10, 1e12]:
        S_a_sp = np.sqrt(S_L)
        _, g_tear_sp = max_tearing_rate(S_a_sp, b_g=0.0, N=96)
        _, g_khi_sp0 = max_growth_1d_kz(0.0, S_a=S_a_sp, Pm=1.0, vz0=vz0_ref, N=80)
        # Marginal cutoff occurs at longest allowed wavelength kz_min=0.04 (monotonic in kz)
        bg_marg_sp, _ = find_bg_crit_fixed_kz_incomp(0.04, S_a=S_a_sp, Pm=1.0, vz0=vz0_ref, N=128, gamma_thresh=2e-4)
        bg_cross_sp = find_bg_crit_khi(S_a=S_a_sp, Pm=1.0, vz0=vz0_ref, N=80, gamma_thresh=g_tear_sp)

        S_a_pv = S_L ** (2.0 / 3.0)
        _, g_tear_pv = max_tearing_rate(S_a_pv, b_g=0.0, N=96)
        _, g_khi_pv0 = max_growth_1d_kz(0.0, S_a=S_a_pv, Pm=1.0, vz0=vz0_ref, N=80)
        bg_marg_pv, _ = find_bg_crit_fixed_kz_incomp(0.04, S_a=S_a_pv, Pm=1.0, vz0=vz0_ref, N=128, gamma_thresh=2e-4)
        bg_cross_pv = find_bg_crit_khi(S_a=S_a_pv, Pm=1.0, vz0=vz0_ref, N=128, gamma_thresh=max(g_tear_pv, 2e-4))

        S_a_core = 0.01 * S_L
        _, g_khi_core0 = max_growth_1d_kz(0.0, S_a=S_a_core, Pm=1.0, vz0=vz0_ref, N=80)
        bg_marg_core, _ = find_bg_crit_fixed_kz_incomp(0.04, S_a=S_a_core, Pm=1.0, vz0=vz0_ref, N=128, gamma_thresh=2e-4)

        coronal_scan.append(dict(
            S_L=S_L, vz0=vz0_ref,
            S_a_sp=float(S_a_sp), g_tear_sp=g_tear_sp, g_khi_sp0=g_khi_sp0,
            bg_marg_sp=bg_marg_sp, bg_cross_sp=bg_cross_sp,
            S_a_pv=float(S_a_pv), g_tear_pv=g_tear_pv, g_khi_pv0=g_khi_pv0,
            bg_marg_pv=bg_marg_pv, bg_cross_pv=bg_cross_pv,
            S_a_core=float(S_a_core), g_khi_core0=g_khi_core0, bg_marg_core=bg_marg_core,
            g_tear_sp_global=float(g_tear_sp * np.sqrt(S_L)),
            g_khi_sp_global=float(g_khi_sp0 * np.sqrt(S_L)),
            g_tear_pv_global=float(g_tear_pv * (S_L ** (1.0 / 3.0))),
            g_khi_pv_global=float(g_khi_pv0 * (S_L ** (1.0 / 3.0))),
        ))

    out["coronal_scaling"] = coronal_scan
    out["elapsed_s"] = round(time.time() - t0, 2)

    os.makedirs(DATA_DIR, exist_ok=True)
    with open(os.path.join(DATA_DIR, "spectral_study.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"[6/6] Saved {os.path.join(DATA_DIR, 'spectral_study.json')} in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
