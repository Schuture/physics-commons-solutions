from pathlib import Path
"""Production script 1: Analytic benchmarks & full (1+1)D discretization/box convergence tables.
Saves compact JSON results to .tmp/PC-007188/data/benchmarks_convergence.json.
"""
import json
import os
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, eigvalsh
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, crossover_summary

(Path(__file__).resolve().parent / "data").mkdir(parents=True, exist_ok=True)


def benchmark_0d_cubic():
    z0 = np.array([0.0]); dz0 = 0.5; D20 = np.array([[0.0]])
    pot0 = Potential("cubic", 1.0, z0, sigma_z=None, b_perp=1.0)
    sys0 = VortexSystem(z0, dz0, D20, pot0, f=0.0)
    xm0, _, _ = sys0.solve_min(np.array([0.0]))
    xs0, _, _ = sys0.solve_sphaleron(xm0, widths=[1.0], amps=[1.0])
    M = 48
    res = sys0.continue_bounce(xm0, xs0, M=M, init_amp=0.05, ds=0.14, max_steps=160, T_min_frac=0.14, save_vecs=True)

    def exact_P_S(E):
        rs = np.sort(np.real(np.roots([-1.0 / 3.0, 0.5, 0.0, -E])))
        x1, x2 = rs[1], rs[2]
        xm, xr = 0.5 * (x1 + x2), 0.5 * (x2 - x1)
        def U(x): return 0.5 * x**2 - x**3 / 3.0
        P = 2.0 * quad(lambda p: xr * np.cos(p) / np.sqrt(max(2.0 * (U(xm + xr * np.sin(p)) - E), 1e-30)),
                       -np.pi / 2 + 1e-12, np.pi / 2 - 1e-12, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        W = 2.0 * quad(lambda p: xr * np.cos(p) * np.sqrt(max(2.0 * (U(xm + xr * np.sin(p)) - E), 0.0)),
                       -np.pi / 2 + 1e-12, np.pi / 2 - 1e-12, epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        return P, W + P * E

    rows = []
    max_err_S = 0.0
    max_err_P = 0.0
    br = res["branch"]
    for i, b in enumerate(br):
        if 1e-4 < b["E"] < 1.0 / 6.0 - 1e-4:
            Pe, Se = exact_P_S(b["E"])
            err_S = abs(b["S_B"] - Se)
            err_P = abs(b["beta_t"] - Pe)
            max_err_S = max(max_err_S, err_S)
            max_err_P = max(max_err_P, err_P)
            if i in (0, len(br) // 3, 2 * len(br) // 3, len(br) - 1):
                pf = sys0.bounce_fluctuation_prefactor(b["vec"], b["Omega"], M, xm0, M_eval=M)
                rows.append(dict(T_over_T0=b["T_t"] / res["T0"], E=b["E"], S_B=b["S_B"], S_exact=Se,
                                 err_S=err_S, err_P=err_P, H_spread=b["H_spread"],
                                 n_neg=pf["n_neg"], zero_ev_abs=abs(pf["zero_ev"]), zm_res=pf["zm_res"]))
    # Check thermodynamic derivative interior points with small dbeta
    td_errs = []
    for i in range(1, len(br) - 1):
        db = br[i + 1]["beta_t"] - br[i - 1]["beta_t"]
        if 0.01 < abs(db) < 1.0:
            dSdb = (br[i + 1]["S_B"] - br[i - 1]["S_B"]) / db
            td_errs.append(abs(dSdb - br[i]["dE_H"]))
    # Exact Poschl-Teller determinant convergence + UV tail correction exp(-dV_int / (pi * K_max))
    beta_pt = 40.0
    pt_rows = []
    for Nt in [65, 129, 257]:
        t = np.linspace(-beta_pt / 2, beta_pt / 2, Nt, endpoint=False)
        dt = beta_pt / Nt
        ks = 2.0 * np.pi * np.fft.fftfreq(Nt, d=dt)
        F = np.fft.fft(np.eye(Nt), axis=0)
        D2 = np.real(np.fft.ifft((-ks**2)[:, None] * F, axis=0))
        xf = 1.5 / np.cosh(t / 2.0)**2
        ev1 = eigvalsh(-D2 + np.diag(1.0 - 2.0 * xf))
        ev0 = eigvalsh(-D2 + np.eye(Nt))
        iz = int(np.argmin(np.abs(ev1)))
        log_det = float(np.sum(np.log(np.abs(ev0))) - np.sum(np.log(np.abs(np.delete(ev1, iz)))))
        K_max = 2.0 * np.pi * (Nt // 2) / beta_pt
        dV_int = -12.0  # exact int_{-inf}^{inf} (-3 sech^2(t/2)) dt = -12
        log_det_corr = log_det - dV_int / (np.pi * K_max)
        K_corr = np.sqrt(1.2 / (2.0 * np.pi)) * np.exp(0.5 * log_det_corr)
        pt_rows.append(dict(Nt=Nt, det_raw=float(np.exp(log_det)), det_corr=float(np.exp(log_det_corr)),
                            K_corr=float(K_corr), K_exact=float(6.0 / np.sqrt(np.pi)),
                            ev1_low=ev1[:3].tolist()))
    out = dict(wb=res["wb"], T0=res["T0"], order=res["order"],
               S_B_lowest=br[-1]["S_B"], S_B_T0_exact=1.2,
               max_err_S=float(max_err_S), max_err_P=float(max_err_P),
               max_td_err=float(max(td_errs)) if td_errs else None,
               rows=rows, poschl_teller=pt_rows)
    print(f"[0D cubic] wb={res['wb']:.12f} max|dS|={max_err_S:.2e} max|dP|={max_err_P:.2e} "
          f"max_td={out['max_td_err']:.2e} SB_low={br[-1]['S_B']:.8f} PT_corr={pt_rows[-1]['det_corr']:.4f} (ex 60)")
    return out


def benchmark_kronig_penney():
    rows = []
    for g in [0.01, 0.1, 1.0, 3.0, 10.0, 30.0, 100.0]:
        lo, hi = 1e-8, np.pi - 1e-12
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if 2.0 * mid * np.tan(mid / 2.0) < g:
                lo = mid
            else:
                hi = mid
        w_kp = (0.5 * (lo + hi)) ** 2
        vals = {}
        for sig in [0.06, 0.03, 0.015]:
            # Use isolated single-site harmonic potential (no neighbor Gaussians in x) by large b_perp=10.0
            Nz = 128 if sig >= 0.03 else 256
            z, dz, D2 = make_z_grid(0.5, Nz, bc="neumann")
            pot = Potential("NP", g, z, sigma_z=sig, b_perp=10.0)
            sys = VortexSystem(z, dz, D2, pot, f=0.0)
            mu, _, _, _, _ = sys.static_spectrum(np.zeros(Nz))
            vals[str(sig)] = float(np.sqrt(mu[0]))
        rows.append(dict(gamma=g, w_KP=float(w_kp), w_006=vals["0.06"], w_003=vals["0.03"], w_0015=vals["0.015"],
                         rel_err_0015=float(abs(vals["0.015"] - w_kp) / w_kp)))
    print("[Kronig-Penney] g=10: w_KP={:.5f}, sig=0.06/0.03/0.015 -> {:.5f}/{:.5f}/{:.5f} (rel={:.2e})".format(
        rows[4]["w_KP"], rows[4]["w_006"], rows[4]["w_003"], rows[4]["w_0015"], rows[4]["rel_err_0015"]))
    return rows


def benchmark_continuum_scaling():
    rows = []
    for g in [0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]:
        # Scale box L_half = 8 / sqrt(g) with fixed Nz = 160 so resolution relative to kink width is IDENTICAL!
        L_half = 8.0 / np.sqrt(g)
        z, dz, D2 = make_z_grid(L_half, 160, bc="neumann")
        pot = Potential("NP", g, z, sigma_z=None, b_perp=4.0)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, 0.5 * fc)
        xm, _, _ = sys.solve_min()
        xs, _, _ = sys.solve_sphaleron(xm)
        dE = sys.energy_static(xs) - sys.energy_static(xm)
        mu_m, _, _, _, _ = sys.static_spectrum(xm)
        mu_s, _, _, _, _ = sys.static_spectrum(xs)
        rows.append(dict(gamma=g, fc_over_g=float(fc / g), dE_over_sqrtg=float(dE / np.sqrt(g)),
                         w0_over_g=float(np.sqrt(mu_m[0]) / g), wb_over_g=float(np.sqrt(-mu_s[0]) / g)))
    print(f"[Continuum scaling] dE/sqrt(g) range: {min(r['dE_over_sqrtg'] for r in rows):.6f} .. {max(r['dE_over_sqrtg'] for r in rows):.6f}; "
          f"wb/g range: {min(r['wb_over_g'] for r in rows):.6f} .. {max(r['wb_over_g'] for r in rows):.6f}")
    return rows


def benchmark_mass_drag_0d():
    """Verify exact 0D analytic crossover formula with inertial mass mu_m and Ohmic drag alpha_d."""
    z0 = np.array([0.0]); dz0 = 0.5; D20 = np.array([[0.0]])
    pot0 = Potential("NP", 1.0, z0, sigma_z=None, b_perp=4.0)
    fc = find_fc(z0, dz0, D20, pot0)
    sys0 = VortexSystem(z0, dz0, D20, pot0, 0.5 * fc)
    xm, _, _ = sys0.solve_min()
    xs, _, _ = sys0.solve_sphaleron(xm)
    _, _, _, Vxx, Vyy, _ = pot0.eval_all(xs, np.zeros(1))
    a = -float(Vxx[0])
    b = -float(Vyy[0])
    rows = []
    for mu_m, al in [(0.0, 0.0), (0.0, 0.5), (0.0, 2.0), (0.5, 0.0), (2.0, 0.0), (0.5, 0.5)]:
        nu_num = sys0.crossover_T0_with_mass_drag(xs, mu_m=mu_m, alpha_d=al)
        # Solve exact quartic: (mu_m nu^2 + al nu - a)(mu_m nu^2 + al nu + b) + nu^2 = 0
        coeffs = [mu_m**2, 2.0 * mu_m * al, al**2 + mu_m * (b - a) + 1.0, al * (b - a), -a * b]
        rs = np.roots(coeffs)
        nu_ex = float(np.max(np.real(rs[np.abs(np.imag(rs)) < 1e-10])))
        rows.append(dict(mu_m=mu_m, alpha_d=al, nu_num=float(nu_num), nu_exact=nu_ex, err=float(abs(nu_num - nu_ex))))
    print(f"[Mass/drag 0D] max err = {max(r['err'] for r in rows):.2e}")
    return rows


def interp_SB(branch, T_target):
    Ts = np.array([b["T_t"] for b in branch])
    SB = np.array([b["S_B"] for b in branch])
    # Use lower (minimum-action) branch if multivalued!
    best = None
    for i in range(len(Ts) - 1):
        if (Ts[i] - T_target) * (Ts[i + 1] - T_target) <= 0 and Ts[i] != Ts[i + 1]:
            a = (T_target - Ts[i]) / (Ts[i + 1] - Ts[i])
            val = SB[i] + a * (SB[i + 1] - SB[i])
            if best is None or val < best:
                best = float(val)
    return best


def run_conv_case(kind, gamma, eta_f, L_half, nz_cell, M, sigma_z=0.15, b_perp=4.0, ds=0.20, T_probe_frac=0.65):
    Nz = int(round(L_half * nz_cell))
    z, dz, D2 = make_z_grid(L_half, Nz, bc="neumann")
    pot = Potential(kind, gamma, z, sigma_z=sigma_z, b_perp=b_perp)
    fc = find_fc(z, dz, D2, pot)
    sys = VortexSystem(z, dz, D2, pot, eta_f * fc)
    xm, okm, _ = sys.solve_min()
    xs, oks, _ = sys.solve_sphaleron(xm)
    assert okm and oks
    dE = sys.energy_static(xs) - sys.energy_static(xm)
    mu_m, _, _, _, _ = sys.static_spectrum(xm)
    mu_s, _, _, _, _ = sys.static_spectrum(xs)
    w0 = float(np.sqrt(mu_m[0]))
    wb = float(np.sqrt(-mu_s[0]))
    T0 = wb / (2.0 * np.pi)
    res = sys.continue_bounce(xm, xs, M=M, init_amp=0.05, ds=ds, max_steps=160,
                              T_min_frac=min(0.45, T_probe_frac - 0.1), max_H_spread_frac=0.15)
    summ = crossover_summary(res)
    SB_p = interp_SB(res["branch"], T_probe_frac * T0)
    return dict(L_half=L_half, nz_cell=nz_cell, Nz=Nz, M=M, fc_over_g=float(fc / gamma),
                dE_over_g=float(dE / gamma), w0=w0, wb=wb, T0=T0,
                cross_type=summ["cross_type"], Tc_over_T0=summ["Tc_over_T0"],
                Tmax_over_T0=summ["Tmax_over_T0"], SB_probe=SB_p,
                T_probe_frac=T_probe_frac, max_Hs_frac=summ["max_Hs_frac"],
                xsp_end_diff=float(abs(xs[-1] - xm[-1])))


def convergence_tables():
    tables = {}
    # Case 1: Second-order (NP, gamma=1.0, eta_f=0.90)
    print("\n[Convergence: NP g=1.0 eta=0.90 (2nd order)]")
    c1_nz = [run_conv_case("NP", 1.0, 0.90, 5.0, nzc, 20, T_probe_frac=0.60) for nzc in [8, 12, 16, 24]]
    c1_L = [run_conv_case("NP", 1.0, 0.90, Lh, 12, 20, T_probe_frac=0.60) for Lh in [3.0, 5.0, 7.0, 10.0]]
    c1_M = [run_conv_case("NP", 1.0, 0.90, 5.0, 12, M, T_probe_frac=0.60) for M in [10, 14, 20, 28, 40]]
    for tag, arr in [("nz_cell", c1_nz), ("L_half", c1_L), ("M", c1_M)]:
        print(f"  Sweep {tag}:")
        for r in arr:
            print(f"    Lh={r['L_half']:4.1f} nzc={r['nz_cell']:2d} M={r['M']:2d} fc/g={r['fc_over_g']:.6f} dE/g={r['dE_over_g']:.6f} "
                  f"T0={r['T0']:.6f} SB(0.6T0)={r['SB_probe']} Hs={r['max_Hs_frac']:.1e}")
    tables["NP_g1_eta090"] = dict(nz_cell=c1_nz, L_half=c1_L, M=c1_M)

    # Case 2: First-order (NP, gamma=1.0, eta_f=0.50)
    print("\n[Convergence: NP g=1.0 eta=0.50 (1st order)]")
    c2_nz = [run_conv_case("NP", 1.0, 0.50, 5.0, nzc, 24, T_probe_frac=0.75) for nzc in [8, 12, 16, 24]]
    c2_L = [run_conv_case("NP", 1.0, 0.50, Lh, 12, 24, T_probe_frac=0.75) for Lh in [3.0, 5.0, 7.0, 10.0]]
    c2_M = [run_conv_case("NP", 1.0, 0.50, 5.0, 12, M, T_probe_frac=0.75) for M in [12, 16, 24, 32, 44]]
    for tag, arr in [("nz_cell", c2_nz), ("L_half", c2_L), ("M", c2_M)]:
        print(f"  Sweep {tag}:")
        for r in arr:
            print(f"    Lh={r['L_half']:4.1f} nzc={r['nz_cell']:2d} M={r['M']:2d} fc/g={r['fc_over_g']:.6f} dE/g={r['dE_over_g']:.6f} "
                  f"T0={r['T0']:.6f} Tc/T0={r['Tc_over_T0']:.5f} Tmax/T0={r['Tmax_over_T0']:.5f} SB(0.75T0)={r['SB_probe']} Hs={r['max_Hs_frac']:.1e}")
    tables["NP_g1_eta050"] = dict(nz_cell=c2_nz, L_half=c2_L, M=c2_M)

    # Case 3: Strong-pinning static spectrum convergence (NP, gamma=30.0, eta_f=0.50)
    print("\n[Convergence: NP g=30.0 eta=0.50 (strong pinning)]")
    c3_nz = []
    for nzc in [12, 16, 24, 32, 48]:
        Lh = 4.0
        Nz = int(round(Lh * nzc))
        z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
        pot = Potential("NP", 30.0, z, sigma_z=0.15, b_perp=4.0)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, 0.5 * fc)
        xm, _, _ = sys.solve_min()
        xs, _, _ = sys.solve_sphaleron(xm)
        dE = sys.energy_static(xs) - sys.energy_static(xm)
        mu_m, _, _, _, _ = sys.static_spectrum(xm)
        mu_s, _, _, _, _ = sys.static_spectrum(xs)
        row = dict(L_half=Lh, nz_cell=nzc, Nz=Nz, fc_over_g=float(fc / 30.0), dE_over_g=float(dE / 30.0),
                   w0=float(np.sqrt(mu_m[0])), wb=float(np.sqrt(-mu_s[0])), T0=float(np.sqrt(-mu_s[0]) / (2 * np.pi)))
        c3_nz.append(row)
        print(f"    nzc={nzc:2d} Nz={Nz:3d} fc/g={row['fc_over_g']:.6f} dE/g={row['dE_over_g']:.6f} w0={row['w0']:.5f} wb={row['wb']:.5f} T0={row['T0']:.5f}")
    tables["NP_g30_eta050_static"] = c3_nz
    return tables


if __name__ == "__main__":
    data = dict(
        cubic_0d=benchmark_0d_cubic(),
        kronig_penney=benchmark_kronig_penney(),
        continuum_scaling=benchmark_continuum_scaling(),
        mass_drag_0d=benchmark_mass_drag_0d(),
        convergence=convergence_tables(),
    )
    with open(str(Path(__file__).resolve().parent / "data" / "benchmarks_convergence.json"), "w") as fp:
        json.dump(data, fp, indent=2)
    print("\nSaved .tmp/PC-007188/data/benchmarks_convergence.json")
