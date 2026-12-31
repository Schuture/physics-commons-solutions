#!/usr/bin/env python3
"""
analyze_results.py
Analytical theory verification (Independent-Orientation Kinematic Relations,
Lorentz-reciprocal Swan-Brady Rotne-Prager-Blake hydrodynamic raft mobility,
rim escape-cone balance, and Ginot monomer-exchange speed scaling) + complete
statistical analysis of sim_janus simulation outputs in data/.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 analyze_results.py
"""
import json
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import curve_fit
from scipy.special import iv

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")


def hex_raft(N_target, spacing=2.6):
    pts = []
    rmax = int(np.ceil(np.sqrt(N_target))) + 3
    for i in range(-rmax, rmax + 1):
        for j in range(-rmax, rmax + 1):
            x = spacing * (i + 0.5 * j)
            y = spacing * (np.sqrt(3.0) / 2.0 * j)
            pts.append((x * x + y * y, x, y))
    pts.sort()
    coords = np.array([[p[1], p[2]] for p in pts[:N_target]], dtype=float)
    coords -= coords.mean(axis=0)
    return coords


def regular_ring(N_pts, spacing=2.6):
    if N_pts == 2:
        return np.array([[-0.5 * spacing, 0.0], [0.5 * spacing, 0.0]], dtype=float)
    radius = spacing / (2.0 * np.sin(np.pi / N_pts))
    ang = np.linspace(0.0, 2.0 * np.pi, N_pts, endpoint=False)
    coords = np.column_stack([radius * np.cos(ang), radius * np.sin(ang)])
    coords -= coords.mean(axis=0)
    return coords


def swan_brady_rpb_2d(coords, h, a=1.0):
    """Exact 2D parallel-parallel Swan & Brady (2007) Phys. Fluids 19, 113306
    Rotne-Prager-Blake mobility matrix (in units of mu_0 = 1/(6 pi eta a))
    for N spheres of radius a at z = h above a no-slip wall z = 0."""
    N = len(coords)
    if np.isinf(h):
        mu_self = 1.0
    else:
        xi = a / h
        eps = (h - a) / a
        if eps < 0.08:
            mu_self = 1.0 / (-(8.0 / 15.0) * np.log(eps) + 0.9588)
        else:
            mu_self = (
                1.0
                - (9.0 / 16.0) * xi
                + (1.0 / 8.0) * xi**3
                - (45.0 / 256.0) * xi**4
                - (1.0 / 16.0) * xi**5
            )
    M = np.zeros((2 * N, 2 * N), dtype=float)
    for i in range(N):
        M[2 * i, 2 * i] = mu_self
        M[2 * i + 1, 2 * i + 1] = mu_self
    I2 = np.eye(2)
    for i in range(N):
        for j in range(i + 1, N):
            dx = coords[i, 0] - coords[j, 0]
            dy = coords[i, 1] - coords[j, 1]
            r2 = dx * dx + dy * dy
            r = np.sqrt(r2)
            rr_hat = np.array([[dx * dx, dx * dy], [dx * dy, dy * dy]]) / r2
            Mij = (0.75 * a / r) * (I2 + rr_hat) + (0.5 * a**3 / r**3) * (I2 - 3.0 * rr_hat)
            if not np.isinf(h):
                R2 = r2 + 4.0 * h * h
                R = np.sqrt(R2)
                R3 = 2.0 * h
                RaRb = np.array([[dx * dx, dx * dy], [dx * dy, dy * dy]])
                ee = RaRb / R2
                f0 = I2 / R**3 - 3.0 * RaRb / R**5
                f1 = -3.0 * R3 * I2 / R**5 + 15.0 * R3 * RaRb / R**7
                f2 = (-3.0 / R**5 + 15.0 * R3**2 / R**7) * I2 + (
                    15.0 / R**7 - 105.0 * R3**2 / R**9
                ) * RaRb
                M_im = (
                    -(0.75 * a / R) * (I2 + ee)
                    - (0.5 * a**3 / R**3) * (I2 - 3.0 * ee)
                    + (0.75 * a)
                    * (-2.0 * h * h * f0 - (4.0 / 3.0) * a * a * h * f1 - (2.0 / 9.0) * (a**4) * f2)
                )
                Mij = Mij + M_im
            M[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = Mij
            M[2 * j : 2 * j + 2, 2 * i : 2 * i + 2] = Mij
    return M


def rim_phoretic_ratio(N, kappa, spacing=2.6, h=1.15, Lambda_c=1.0, alpha_t=2.0):
    coords = hex_raft(N, spacing=spacing)
    radii = np.linalg.norm(coords, axis=1)
    idx_rim = int(np.argmax(radii))
    r_rim = coords[idx_rim]
    r_hat = r_rim / np.linalg.norm(r_rim)
    J = np.zeros(2)
    for j in range(N):
        if j == idx_rim:
            continue
        dr = r_rim - coords[j]
        r = np.linalg.norm(dr)
        c_dir = -np.exp(-kappa * r) * (1.0 + kappa * r) / (r**3)
        rs = np.sqrt(r * r + 4.0 * h * h)
        c_im = -Lambda_c * np.exp(-kappa * rs) * (1.0 + kappa * rs) / (rs**3)
        J += (c_dir + c_im) * dr
    return alpha_t * float(np.dot(J, -r_hat))


def load_jsonl(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


def main():
    print("=========================================================================")
    print("1. INDEPENDENT-ORIENTATION KINEMATIC RELATIONS & RIM ESCAPE-CONE BALANCE")
    print("=========================================================================")
    print("\n--- 1A. Von Mises (2D) & Langevin (3D) Independent-Orientation Baseline ---")
    print(f"{'lam':>5s} | {'m1_2D':>6s} {'Rv_p(2D)':>8s} {'ROm_p(2D)':>9s} | {'Rv_N12':>7s} {'ROm_N12':>8s} | {'Rv_p(3D)':>8s} {'ROm_p(3D)':>9s}")
    # For compact disk N=12: Phi_p ~ 0.72, w_p ~ 0.88
    Phi_p12, w_p12 = 0.72, 0.88
    for lam in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0]:
        if lam == 0:
            m1, m2, rv2, rom2, rv3, rom3 = 0.0, 0.0, 1.0, 1.0, 1.0, 1.0
        else:
            m1 = float(iv(1, lam) / iv(0, lam))
            m2 = float(iv(2, lam) / iv(0, lam))
            rv2 = 1.0 - m1 * m1
            rom2 = 1.0 - m2
            L = 1.0 / np.tanh(lam) - 1.0 / lam
            c2 = 1.0 - 2.0 * L / lam
            rv3 = ((c2 - L * L) + 0.5 * (1.0 - c2)) / (2.0 / 3.0)
            rom3 = 0.5 * (1.0 - c2) / (1.0 / 3.0)
        rv12 = (1.0 - Phi_p12) + Phi_p12 * rv2
        rom12 = (1.0 - w_p12) + w_p12 * rom2
        print(f"{lam:5.1f} | {m1:6.3f} {rv2:8.3f} {rom2:9.3f} | {rv12:7.3f} {rom12:8.3f} | {rv3:8.3f} {rom3:9.3f}")

    print("\n--- 1A-ii. Non-Circular 3:1 Elliptical Rim Verification of Corrected Eq. (2) ---")
    a_el, b_el = 3.0, 1.0
    def _ds_dt(t):
        return np.sqrt(a_el**2 * np.sin(t)**2 + b_el**2 * np.cos(t)**2)
    def _r2_el(t):
        return a_el**2 * np.cos(t)**2 + b_el**2 * np.sin(t)**2
    def _chi_trig(t):
        x, y = a_el * np.cos(t), b_el * np.sin(t)
        nx, ny = x / (a_el**2), y / (b_el**2)
        nn = np.sqrt(nx * nx + ny * ny)
        nx /= nn; ny /= nn
        r = np.sqrt(x * x + y * y)
        c = (x * nx + y * ny) / r
        s = (x * ny - y * nx) / r
        return c * c - s * s, s * s
    I_cont, _ = quad(lambda t: _r2_el(t) * _ds_dt(t), 0.0, 2.0 * np.pi)
    c2_cont = quad(lambda t: _r2_el(t) * _chi_trig(t)[0] * _ds_dt(t), 0.0, 2.0 * np.pi)[0] / I_cont
    s2_cont = quad(lambda t: _r2_el(t) * _chi_trig(t)[1] * _ds_dt(t), 0.0, 2.0 * np.pi)[0] / I_cont
    # Discrete N=200 arc-length-spaced rim + Monte Carlo
    N_el = 200
    ts_dense = np.linspace(0.0, 2.0 * np.pi, 200000, endpoint=False)
    ds_dense = _ds_dt(ts_dense) * (ts_dense[1] - ts_dense[0])
    s_cum = np.cumsum(ds_dense); s_cum -= s_cum[0]
    s_tot = s_cum[-1] + ds_dense[-1]
    ts_el = np.interp(np.linspace(0.0, s_tot, N_el, endpoint=False), s_cum, ts_dense)
    x_el, y_el = a_el * np.cos(ts_el), b_el * np.sin(ts_el)
    nx_el, ny_el = x_el / (a_el**2), y_el / (b_el**2)
    nn_el = np.sqrt(nx_el**2 + ny_el**2); nx_el /= nn_el; ny_el /= nn_el
    r2_el = x_el**2 + y_el**2; r_el = np.sqrt(r2_el); I_el = float(np.sum(r2_el))
    c_el = (x_el * nx_el + y_el * ny_el) / r_el
    s_el = (x_el * ny_el - y_el * nx_el) / r_el
    c2_disc = float(np.sum(r2_el * (c_el**2 - s_el**2)) / I_el)
    s2_disc = float(np.sum(r2_el * (s_el**2)) / I_el)
    dgeom_om = float(2.0 / I_el * (np.sum(r_el * s_el))**2)
    print(f"  3:1 ellipse continuum: <cos2chi>_I={c2_cont:.6f}, <sin2chi>_I={s2_cont:.6f}")
    print(f"  3:1 ellipse N={N_el} arc-length: <cos2chi>_I={c2_disc:.6f}, <sin2chi>_I={s2_disc:.6f}, delta_geom_Om={dgeom_om:.2e}")
    print(f"  {'lam':>5s} | {'circ':>7s} {'no_mean2':>9s} {'Eq2_corr':>9s} {'MC(1e5)':>14s}")
    rng_el = np.random.default_rng(42)
    for lam in [0.0, 1.0, 2.0, 5.0, 10.0]:
        m1 = 0.0 if lam == 0.0 else float(iv(1, lam) / iv(0, lam))
        m2 = 0.0 if lam == 0.0 else float(iv(2, lam) / iv(0, lam))
        circ = 1.0 - m2
        no_mean2 = 1.0 - m2 * c2_disc
        corr = 1.0 - m2 * c2_disc - 2.0 * (m1**2) * s2_disc + (m1**2) * dgeom_om
        n_mc, chunk = 100000, 10000
        tau2_vals = []
        for _ in range(n_mc // chunk):
            psi = rng_el.vonmises(0.0, lam, size=(chunk, N_el)) if lam > 0 else rng_el.uniform(-np.pi, np.pi, size=(chunk, N_el))
            ex = np.cos(psi) * nx_el[None, :] - np.sin(psi) * ny_el[None, :]
            ey = np.cos(psi) * ny_el[None, :] + np.sin(psi) * nx_el[None, :]
            tau = np.sum(x_el[None, :] * ey - y_el[None, :] * ex, axis=1)
            tau2_vals.append(2.0 * (tau**2) / I_el)
        tau2_all = np.concatenate(tau2_vals)
        mc_mean = float(tau2_all.mean())
        mc_se = float(tau2_all.std(ddof=1) / np.sqrt(n_mc))
        print(f"  {lam:5.1f} | {circ:7.4f} {no_mean2:9.4f} {corr:9.4f} {mc_mean:7.4f}+/-{mc_se:.4f}")

    print("\n--- 1A-iii. Direct Langevin Verification of Eq. (3) Sign Convention ---")
    # sim_janus.cpp: dth/dt = (9/4)*alpha_r*Pe*(e x J)_z + sqrt(2)*eta.
    # At rim with inward J = -(Gamma/2)*n_hat and psi = angle(n_hat, e): (e x J)_z = +(Gamma/2)*sin(psi).
    # Thus dpsi/dt = +(9/8)*alpha_r*Pe*Gamma*sin(psi) + sqrt(2)*eta = -lambda*sin(psi) + sqrt(2)*eta,
    # with lambda = -(9/8)*alpha_r*Pe*Gamma (> 0 outward when alpha_r < 0).
    alpha_r_chk, Pe_chk, Gamma_chk = -0.025, 62.5, 1.63
    lam_chk = -(9.0 / 8.0) * alpha_r_chk * Pe_chk * Gamma_chk
    rng_fp = np.random.default_rng(123)
    ths = rng_fp.uniform(-np.pi, np.pi, size=16000)
    dt_fp = 2e-3
    om_pref = (9.0 / 8.0) * alpha_r_chk * Pe_chk * Gamma_chk
    for _ in range(4000):
        ths += om_pref * np.sin(ths) * dt_fp + np.sqrt(2.0 * dt_fp) * rng_fp.standard_normal(ths.size)
    print(f"  alpha_r={alpha_r_chk}, Pe={Pe_chk}, Gamma={Gamma_chk} => lambda=-9/8*alpha_r*Pe*Gamma = {lam_chk:+.4f}")
    print(f"  Langevin steady state: m1={np.mean(np.cos(ths)):+.4f} (von Mises {float(iv(1, lam_chk)/iv(0, lam_chk)):+.4f}), "
          f"m2={np.mean(np.cos(2*ths)):+.4f} (von Mises {float(iv(2, lam_chk)/iv(0, lam_chk)):+.4f})")

    print("\n--- 1B. Rim Inward Phoretic Pull Gamma(N) = v_ph(rim)/v0 (d=2.6a; assumed alpha_t=2, h=1.15a) ---")
    print(f"{'kap':>5s} {'Lc':>4s} | {'N=3':>6s} {'N=7':>6s} {'N=12':>6s} {'N=20':>6s} {'N=37':>6s} {'N=61':>6s} {'N=100':>6s}")
    for kap, lc in [(0.0, 1.0), (0.12, 1.0), (0.20, 1.0), (0.20, 0.0), (0.20, -1.0), (0.35, 1.0), (0.50, 1.0), (0.60, 1.0)]:
        vals = [rim_phoretic_ratio(n, kap, spacing=2.6, h=1.15, Lambda_c=lc) for n in [3, 7, 12, 20, 37, 61, 100]]
        print(f"{kap:5.2f} {lc:4.1f} | " + " ".join(f"{v:6.3f}" for v in vals))

    print("\n--- 1B-ii. Sensitivity of Rim Pull Gamma(N) to Assumed alpha_t and h/a (kap=0.20, Lc=1.0) ---")
    print(f"{'param':>13s} | {'N=3':>6s} {'N=7':>6s} {'N=12':>6s} {'N=20':>6s} {'N=37':>6s} {'N=61':>6s} {'N=100':>6s}")
    for at in [1.0, 4.0 / 3.0, 1.5, 2.0, 2.5, 3.0]:
        vals = [rim_phoretic_ratio(n, 0.20, spacing=2.6, h=1.15, Lambda_c=1.0, alpha_t=at) for n in [3, 7, 12, 20, 37, 61, 100]]
        print(f"at={at:5.3f},h=1.15 | " + " ".join(f"{v:6.3f}" for v in vals))
    for h_val in [1.05, 1.15, 1.50, 2.00, 3.00]:
        vals = [rim_phoretic_ratio(n, 0.20, spacing=2.6, h=h_val, Lambda_c=1.0, alpha_t=2.0) for n in [3, 7, 12, 20, 37, 61, 100]]
        print(f"at=2.00,h={h_val:4.2f} | " + " ".join(f"{v:6.3f}" for v in vals))

    print("\n--- 1C. Ideal Rafts Swan-Brady RPB Force-Free vs Externally Forced (spacing=2.6a) ---")
    print(f"{'h/a':>5s} {'geom':>10s} {'N':>3s} | {'eigmin':>7s} {'zeta_T':>7s} {'Rv_ext':>7s} {'Rv_FF':>7s} {'ROm_FF':>7s} | {'res_ME':>8s} {'res_MT':>8s}")
    geoms = [
        ("dimer", 2, regular_ring(2, spacing=2.6)),
        ("triangle", 3, regular_ring(3, spacing=2.6)),
        ("hex-ring", 6, regular_ring(6, spacing=2.6)),
        ("hex-raft", 7, hex_raft(7, spacing=2.6)),
        ("hex-raft", 19, hex_raft(19, spacing=2.6)),
        ("hex-raft", 37, hex_raft(37, spacing=2.6)),
        ("hex-raft", 61, hex_raft(61, spacing=2.6)),
    ]
    for h in [1.10, 1.15, 1.50, 2.00, np.inf]:
        for gname, N, coords in geoms:
            M = swan_brady_rpb_2d(coords, h, a=1.0)
            eigmin = float(np.linalg.eigvalsh(M).min())
            Rmat = np.linalg.inv(M)
            E = np.zeros((2 * N, 2)); E[0::2, 0] = 1.0; E[1::2, 1] = 1.0
            Trot = np.zeros((2 * N, 1)); Trot[0::2, 0] = -coords[:, 1]; Trot[1::2, 0] = coords[:, 0]
            C = np.hstack([E, Trot])
            W = np.linalg.solve(C.T @ Rmat @ C, C.T @ Rmat)
            I_N = float(np.sum(coords[:, 0]**2 + coords[:, 1]**2))
            Rv_FF = 0.5 * N * float(np.sum(W[0:2, :]**2))
            ROm_FF = I_N * float(np.sum(W[2, :]**2))
            Xi_T = E.T @ Rmat @ E
            xi_T1 = 1.0 / M[0, 0]
            zeta_T = 0.5 * float(np.trace(Xi_T)) / (N * xi_T1)
            Xi_T_inv = np.linalg.inv(Xi_T)
            Rv_ext = 0.5 * (N * xi_T1)**2 * float(np.sum(Xi_T_inv**2))
            Q_C, _ = np.linalg.qr(C)
            P_perp = np.eye(2 * N) - Q_C @ Q_C.T
            res_ME = float(np.linalg.norm(P_perp @ (M @ E)))
            res_MT = float(np.linalg.norm(P_perp @ (M @ Trot)))
            hstr = "inf" if np.isinf(h) else f"{h:5.2f}"
            print(f"{hstr:>5s} {gname:>10s} {N:3d} | {eigmin:7.4f} {zeta_T:7.4f} {Rv_ext:7.2f} {Rv_FF:7.4f} {ROm_FF:7.4f} | {res_ME:8.2e} {res_MT:8.2e}")

    print("\n=========================================================================")
    print("2. BATCH 1: CALIBRATED BASELINE (SPEED, DENSITY, CSD, KINEMATICS)")
    print("=========================================================================")
    b1 = load_jsonl(os.path.join(DATA, "batch1_main.jsonl"))
    if b1:
        b1.sort(key=lambda r: (r["phi"], r["Pe"], r["seed"]))
        # Multi-seed summary for Ginot baseline (phi=0.09, Pe=62.5, N=1000)
        g_seeds = [r for r in b1 if abs(r["phi"] - 0.09) < 1e-4 and abs(r["Pe"] - 62.5) < 0.1 and r["N"] == 1000]
        if g_seeds:
            print(f"\nGinot baseline (N=1000, phi=0.09, Pe=62.5, n_seeds={len(g_seeds)}):")
            for k in ["Sw", "Nge1", "Nge3", "Smax", "fcl3", "fcl10", "Q", "Rv_all", "ROm_all", "Rv_int", "ROm_int", "m1_perim", "m2_perim"]:
                arr = np.array([r[k] for r in g_seeds])
                print(f"  {k:>10s} = {arr.mean():.4f} +/- {arr.std(ddof=1)/np.sqrt(len(arr)):.4f} (SE)")
        # Linear fits to Theurkauff speed curve at phi=0.05 (primary comparison: <N>_(>=3), matching N >= 3)
        def _linfit(rows_sub, field):
            v = np.array([r["v0_ums"] for r in rows_sub], dtype=float)
            y = np.array([r[field] for r in rows_sub], dtype=float)
            p = np.polyfit(v, y, 1)
            r2 = 1.0 - np.sum((y - np.polyval(p, v))**2) / np.sum((y - y.mean())**2)
            return p[1], p[0], r2

        t_rows_04 = [r for r in b1 if abs(r["phi"] - 0.05) < 1e-4 and r["v0_ums"] <= 4.1]
        t_rows_14 = [r for r in b1 if abs(r["phi"] - 0.05) < 1e-4 and 0.5 <= r["v0_ums"] <= 4.1]
        if t_rows_04:
            print("\nTheurkauff speed fits at phi=0.05 (batch1_main.jsonl; Theurkauff N>=3 measured slope = 1.6 s/um):")
            for label, sub in [("v0 in [0, 4.0] um/s (all runs)", t_rows_04), ("v0 in [1, 4.0] um/s (active runs)", t_rows_14)]:
                a_n3, b_n3, r2_n3 = _linfit(sub, "Nge3")
                a_sw, b_sw, r2_sw = _linfit(sub, "Sw")
                print(f"  {label}:")
                print(f"    <N>_(>=3)(v0) = {a_n3:.3f} + {b_n3:.3f} * v0  (R^2 = {r2_n3:.4f}; {b_n3/1.6:.2f}x Theurkauff 1.6 s/um)")
                print(f"    Sw(v0) [wt.]  = {a_sw:.3f} + {b_sw:.3f} * v0  (R^2 = {r2_sw:.4f}; secondary weight average)")
            # Per-speed means for phi=0.05 (and combined 3-seed confirmation if batch3_speed_seeds.jsonl exists)
            b3_spd = load_jsonl(os.path.join(DATA, "batch3_speed_seeds.jsonl"))
            all_05 = [r for r in b1 if abs(r["phi"] - 0.05) < 1e-4] + [
                r for r in b3_spd if abs(r["phi"] - 0.05) < 1e-4 and abs(r["alpha_t"] - 2.0) < 1e-3 and abs(r["kappa"] - 0.20) < 1e-3
            ]
            if b3_spd:
                by_v = {}
                for r in all_05:
                    by_v.setdefault(round(r["Pe"], 1), []).append(r)
                print("\n  3-seed confirmation of phi=0.05 speed curve (alpha_t=2.0, kap=0.20; batch1_main + batch3_speed_seeds):")
                print(f"  {'v0':>5s} {'Pe':>5s} {'ns':>2s} | {'<N>_(>=3) (mean+/-SE)':>21s} | {'Sw (mean+/-SE)':>16s} | {'fcl3':>6s} {'fcl10':>6s}")
                avg_rows = []
                for pe_k in sorted(by_v):
                    rs = by_v[pe_k]
                    ns = len(rs)
                    v_m = np.mean([x["v0_ums"] for x in rs])
                    n3_arr = np.array([x["Nge3"] for x in rs])
                    sw_arr = np.array([x["Sw"] for x in rs])
                    f3_m = np.mean([x["fcl3"] for x in rs])
                    f10_m = np.mean([x["fcl10"] for x in rs])
                    n3_se = n3_arr.std(ddof=1) / np.sqrt(ns) if ns > 1 else 0.0
                    sw_se = sw_arr.std(ddof=1) / np.sqrt(ns) if ns > 1 else 0.0
                    print(f"  {v_m:5.2f} {pe_k:5.1f} {ns:2d} | {n3_arr.mean():8.3f} +/- {n3_se:<8.3f} | {sw_arr.mean():6.3f} +/- {sw_se:<6.3f} | {f3_m:6.3f} {f10_m:6.3f}")
                    avg_rows.append({"v0_ums": v_m, "Nge3": float(n3_arr.mean()), "Sw": float(sw_arr.mean())})
                for label, sub in [
                    ("3-seed per-speed mean [0, 4.0]", [r for r in avg_rows if r["v0_ums"] <= 4.1]),
                    ("3-seed per-speed mean [1, 4.0]", [r for r in avg_rows if 0.5 <= r["v0_ums"] <= 4.1]),
                ]:
                    a_n3, b_n3, r2_n3 = _linfit(sub, "Nge3")
                    a_sw, b_sw, r2_sw = _linfit(sub, "Sw")
                    print(f"    {label}: <N>_(>=3) = {a_n3:.3f} + {b_n3:.3f}*v0 (R^2={r2_n3:.4f}, {b_n3/1.6:.2f}x 1.6); Sw = {a_sw:.3f} + {b_sw:.3f}*v0 (R^2={r2_sw:.4f})")

                # Also check recalibrated (alpha_t=3.0, kap=0.35) speed curve at phi=0.05 if present
                recal_05 = [
                    r for r in b3_spd if abs(r["phi"] - 0.05) < 1e-4 and abs(r["alpha_t"] - 3.0) < 1e-3 and abs(r["kappa"] - 0.35) < 1e-3
                ]
                if recal_05:
                    by_vr = {}
                    for r in recal_05:
                        by_vr.setdefault(round(r["Pe"], 1), []).append(r)
                    # Add passive v0=0 hard-disk reference (identical at Pe=0)
                    pass0 = [r for r in all_05 if r["Pe"] == 0.0]
                    print("\n  Recalibrated (alpha_t=3.0, kap=0.35, ar=-0.025) phi=0.05 speed curve (3 seeds each):")
                    avg_rec = [{"v0_ums": 0.0, "Nge3": float(np.mean([x["Nge3"] for x in pass0])), "Sw": float(np.mean([x["Sw"] for x in pass0]))}]
                    for pe_k in sorted(by_vr):
                        rs = by_vr[pe_k]
                        ns = len(rs)
                        v_m = np.mean([x["v0_ums"] for x in rs])
                        n3_arr = np.array([x["Nge3"] for x in rs])
                        sw_arr = np.array([x["Sw"] for x in rs])
                        n3_se = n3_arr.std(ddof=1) / np.sqrt(ns) if ns > 1 else 0.0
                        sw_se = sw_arr.std(ddof=1) / np.sqrt(ns) if ns > 1 else 0.0
                        print(f"  {v_m:5.2f} {pe_k:5.1f} {ns:2d} | {n3_arr.mean():8.3f} +/- {n3_se:<8.3f} | {sw_arr.mean():6.3f} +/- {sw_se:<6.3f}")
                        avg_rec.append({"v0_ums": v_m, "Nge3": float(n3_arr.mean()), "Sw": float(sw_arr.mean())})
                    for label, sub in [
                        ("recal [0, 4.0]", avg_rec),
                        ("recal [1, 4.0]", [r for r in avg_rec if r["v0_ums"] >= 0.5]),
                    ]:
                        a_n3, b_n3, r2_n3 = _linfit(sub, "Nge3")
                        a_sw, b_sw, r2_sw = _linfit(sub, "Sw")
                        print(f"    {label}: <N>_(>=3) = {a_n3:.3f} + {b_n3:.3f}*v0 (R^2={r2_n3:.4f}, {b_n3/1.6:.2f}x 1.6); Sw = {a_sw:.3f} + {b_sw:.3f}*v0 (R^2={r2_sw:.4f})")
        # Also report phi=0.09 speed curve fit (both <N>_(>=3) and Sw)
        g_rows = [r for r in b1 if abs(r["phi"] - 0.09) < 1e-4 and r["N"] == 1000]
        if g_rows:
            by_v9 = {}
            for r in g_rows:
                by_v9.setdefault(round(r["Pe"], 1), []).append(r)
            avg09 = [{"v0_ums": float(np.mean([x["v0_ums"] for x in rs])),
                      "Nge3": float(np.mean([x["Nge3"] for x in rs])),
                      "Sw": float(np.mean([x["Sw"] for x in rs]))} for _, rs in sorted(by_v9.items())]
            a_n3, b_n3, r2_n3 = _linfit(avg09, "Nge3")
            a_sw, b_sw, r2_sw = _linfit(avg09, "Sw")
            print(f"\nGinot speed fit at phi=0.09 (v0 in [1.8, 8.6] um/s, N=1000):")
            print(f"  <N>_(>=3)(v0) = {a_n3:.3f} + {b_n3:.3f} * v0  (R^2 = {r2_n3:.4f})")
            print(f"  Sw(v0) [wt.]  = {a_sw:.3f} + {b_sw:.3f} * v0  (R^2 = {r2_sw:.4f})")

        # 1-second kinetic-persistence check at phi=0.05 (kin_lag = 0.125 tau_r = 1.0 s)
        pers_specs = [(0.0, "pers_v0"), (1.004, "pers_v1"), (1.994, "pers_v2"), (2.998, "pers_v3"), (4.001, "pers_v4")]
        if all(os.path.exists(os.path.join(DATA, f"{p}_csd.txt")) for _, p in pers_specs):
            print("\n  1-second kinetic-persistence check at phi=0.05 (kin_lag = 0.125 tau_r = 1.0 s):")
            print(f"  {'v0':>5s} | {'<N>_(>=3) inst':>14s} {'<N>_(>=3) 1s-core':>17s} {'<N>_(>=3) 1s-same':>17s} | {'surv_core':>9s} {'surv_same':>9s}")
            prows = []
            for v0_p, pref in pers_specs:
                dat = np.loadtxt(os.path.join(DATA, f"{pref}_csd.txt"))
                if dat.ndim == 1:
                    dat = dat[None, :]
                sub = dat[dat[:, 0] >= 3]
                ns_p = sub[:, 0]
                cnt_i = sub[:, 1]
                rcnt = sub[:, 3]
                rsame = rcnt * sub[:, 6]
                n_inst = float(np.sum(ns_p * cnt_i) / np.sum(cnt_i)) if np.sum(cnt_i) > 0 else 0.0
                n_core = float(np.sum(ns_p * rcnt) / np.sum(rcnt)) if np.sum(rcnt) > 0 else 0.0
                n_same = float(np.sum(ns_p * rsame) / np.sum(rsame)) if np.sum(rsame) > 0 else 0.0
                sc = float(np.sum(rcnt) / np.sum(cnt_i)) if np.sum(cnt_i) > 0 else 0.0
                ss = float(np.sum(rsame) / np.sum(cnt_i)) if np.sum(cnt_i) > 0 else 0.0
                print(f"  {v0_p:5.2f} | {n_inst:14.3f} {n_core:17.3f} {n_same:17.3f} | {sc:9.3f} {ss:9.3f}")
                prows.append({"v0_ums": v0_p, "inst": n_inst, "core": n_core, "same": n_same})
            for label, subp in [("1s-persist [0, 4.0]", prows), ("1s-persist [1, 4.0]", [x for x in prows if x["v0_ums"] >= 0.5])]:
                ai, bi, r2i = _linfit(subp, "inst")
                ac, bc, r2c = _linfit(subp, "core")
                as_, bs_, r2s = _linfit(subp, "same")
                print(f"    {label}: inst={ai:.2f}+{bi:.3f}*v0 (R2={r2i:.3f}), 1s-core={ac:.2f}+{bc:.3f}*v0 (R2={r2c:.3f}, {bc/1.6:.2f}x 1.6), 1s-same={as_:.2f}+{bs_:.3f}*v0 (R2={r2s:.3f}, {bs_/1.6:.2f}x 1.6)")

    # 2B. 3-seed N=1000 Ginot binned kinematics (Table 4.2) & CSD + monomer rates (Section 4.1)
    kin_files = [os.path.join(DATA, f"ginot_base_s{s}_kin.txt") for s in [1, 2, 3]]
    if all(os.path.exists(f) for f in kin_files):
        print("\n--- 2B. Binned Kinematics (Ginot baseline N=1000, phi=0.09, Pe=62.5, 3 seeds) ---")
        bins = {}
        for fn in kin_files:
            dat = np.loadtxt(fn)
            if dat.ndim == 1:
                dat = dat[None, :]
            for row in dat:
                key = (int(row[0]), int(row[1]))
                cnt = row[2]
                if key not in bins:
                    bins[key] = [0.0, np.zeros(12)]
                bins[key][0] += cnt
                bins[key][1] += cnt * row[3:15]
        print(f"{'bin':>8s} {'cnt':>6s} {'Navg':>5s} | {'Rv':>5s} {'ROm':>5s} {'Rv_i':>5s} {'ROm_dk':>6s} | {'m1':>6s} {'m2':>6s} {'Phib':>5s} {'wb':>5s} | {'Th_Rv':>5s} {'Th_ROm':>6s}")
        for k in sorted(bins):
            cnt = bins[k][0]
            Navg, Rv, ROm, Rvd, ROmd, Rvi, ROmi, ROm_dk, m1, m2, Phib, wb = bins[k][1] / cnt
            th_Rv = Phib + (1.0 - Phib) * (1.0 - m1 * m1)
            th_ROm = wb + (1.0 - wb) * (1.0 - m2)
            print(f"{k[0]:3d}-{k[1]:<4d} {int(cnt):6d} {Navg:5.1f} | {Rv:5.2f} {ROm:5.2f} {Rvi:5.2f} {ROm_dk:6.2f} | {m1:6.3f} {m2:6.3f} {Phib:5.2f} {wb:5.2f} | {th_Rv:5.2f} {th_ROm:6.2f}")

    csd_files = [os.path.join(DATA, f"ginot_base_s{s}_csd.txt") for s in [1, 2, 3]]
    if all(os.path.exists(f) for f in csd_files):
        print("\n--- 2C. 3-Seed N=1000 Ginot CSD Fit & Monomer Exchange Rates ---")
        csd = {}
        for fn in csd_files:
            dat = np.loadtxt(fn)
            for row in dat:
                n = int(row[0])
                if n not in csd:
                    csd[n] = np.zeros(5)
                csd[n][0] += row[1]
                csd[n][1] += row[2] / 3.0
                csd[n][2] += row[3]
                csd[n][3] += row[3] * row[4]
                csd[n][4] += row[3] * row[5]
        ns = np.array(sorted([n for n in csd if n >= 3 and csd[n][0] >= 10]))
        CN = np.array([csd[n][1] for n in ns])
        mask = (ns >= 3) & (ns <= 60)
        popt, pcov = curve_fit(lambda n, a, g, c: a - g * np.log(n) - n * c, ns[mask], np.log(CN[mask]), p0=[2.0, 1.6, 0.02])
        perr = np.sqrt(np.diag(pcov))
        print(f"  CSD fit (n=3..60): gamma = {popt[1]:.3f} +/- {perr[1]:.3f}, Nc = {1.0/popt[2]:.2f} +/- {perr[2]/popt[2]**2:.2f}")
        for n in [3, 5, 8, 12, 18, 25, 35, 50]:
            if n in csd and csd[n][2] > 20:
                an_s = (csd[n][3] / csd[n][2]) / 8.0
                fn_s = (csd[n][4] / csd[n][2]) / 8.0
                print(f"  N={n:2d}: C_N={csd[n][1]:7.3f}, A_N={an_s:5.3f} s^-1, F_N={fn_s:5.3f} s^-1")

    cl_path = os.path.join(DATA, "ginot_base_s1_clusters.txt")
    if os.path.exists(cl_path):
        print("\n--- 2D. Exact Swan-Brady RPB Hydrodynamics on 60 Dumped Irregular Clusters ---")
        dat_cl = np.loadtxt(cl_path)
        cids = np.unique(dat_cl[:, 0]).astype(int)
        sizes_all = [int(np.sum(dat_cl[:, 0] == cid)) for cid in cids]
        print(f"  Cluster count = {len(cids)}, size range = {min(sizes_all)}..{max(sizes_all)}, mean N = {np.mean(sizes_all):.2f}")
        # Free-draining diagonal vs off-diagonal pairwise orientation-correlation decomposition
        rv_fd_c, rv_cross_c, rom_fd_c, rom_diag_c, rom_cross_c = [], [], [], [], []
        for cid in cids:
            sub = dat_cl[dat_cl[:, 0] == cid]
            s = len(sub)
            r = sub[:, 3:5]
            ev = sub[:, 5:7]
            I_N = float(np.sum(r[:, 0]**2 + r[:, 1]**2))
            se = ev.sum(axis=0)
            rv_v = float(np.dot(se, se)) / s
            rv_fd_c.append(rv_v); rv_cross_c.append(rv_v - 1.0)
            ti = r[:, 0] * ev[:, 1] - r[:, 1] * ev[:, 0]
            rom_v = 2.0 * float(ti.sum()**2) / I_N
            rom_d = 2.0 * float(np.sum(ti**2)) / I_N
            rom_fd_c.append(rom_v); rom_diag_c.append(rom_d); rom_cross_c.append(rom_v - rom_d)
        print(
            f"  Pairwise orientation correlations (free-draining): "
            f"Rv_FD={np.mean(rv_fd_c):.3f} = 1.000 (diag) {np.mean(rv_cross_c):+.3f} (pair, SE={np.std(rv_cross_c,ddof=1)/np.sqrt(len(cids)):.3f}); "
            f"ROm_FD={np.mean(rom_fd_c):.3f} = {np.mean(rom_diag_c):.3f} (diag) {np.mean(rom_cross_c):+.3f} (pair, SE={np.std(rom_cross_c,ddof=1)/np.sqrt(len(cids)):.3f})"
        )
        # Physical outward phoretic normal n_hat = -J/|J| test of corrected Eq. (2) & rim non-equilibration
        kap_c, h_c, Lc_c, at_c, ar_c, Pe_c = 0.20, 1.15, 1.0, 2.0, -0.025, 62.5
        c2_ir, s2_ir, dgom_ir, old10_ir, new10_ir, mc10_ir = [], [], [], [], [], []
        m1_ph_ir, m1_rad_ir, lam_ir, m1_eq_ir = [], [], [], []
        rng_ir = np.random.default_rng(101)
        m1_10 = float(iv(1, 10.0) / iv(0, 10.0))
        m2_10 = float(iv(2, 10.0) / iv(0, 10.0))
        for cid in cids:
            sub = dat_cl[dat_cl[:, 0] == cid]
            s = len(sub)
            r = sub[:, 3:5]
            ev = sub[:, 5:7]
            p_idx = np.where(sub[:, 9].astype(int) == 1)[0]
            if len(p_idx) < 3:
                continue
            J = np.zeros((s, 2))
            for i in range(s):
                for j in range(s):
                    if i == j:
                        continue
                    dr = r[i] - r[j]
                    d2 = dr[0]**2 + dr[1]**2
                    d = np.sqrt(d2)
                    rs2 = d2 + 4.0 * h_c * h_c
                    rs = np.sqrt(rs2)
                    cd = -np.exp(-kap_c * d) * (1.0 + kap_c * d) / (d2 * d)
                    ci = -Lc_c * np.exp(-kap_c * rs) * (1.0 + kap_c * rs) / (rs2 * rs)
                    J[i] += (cd + ci) * dr
            rp = r[p_idx]; ep = ev[p_idx]; Jp = J[p_idx]
            Jmag = np.linalg.norm(Jp, axis=1)
            n_hat = -Jp / Jmag[:, None]
            rn = np.linalg.norm(rp, axis=1)
            r_hat = rp / rn[:, None]
            r2p = rn**2; Ip = float(np.sum(r2p))
            cc = np.sum(r_hat * n_hat, axis=1)
            sc = r_hat[:, 0] * n_hat[:, 1] - r_hat[:, 1] * n_hat[:, 0]
            c2v = float(np.sum(r2p * (cc**2 - sc**2)) / Ip)
            s2v = float(np.sum(r2p * (sc**2)) / Ip)
            dgv = float(2.0 / Ip * (np.sum(rn * sc))**2)
            c2_ir.append(c2v); s2_ir.append(s2v); dgom_ir.append(dgv)
            old10_ir.append(1.0 - m2_10 * c2v)
            new10_ir.append(1.0 - m2_10 * c2v - 2.0 * (m1_10**2) * s2v + (m1_10**2) * dgv)
            psi = rng_ir.vonmises(0.0, 10.0, size=(10000, len(p_idx)))
            ex = np.cos(psi) * n_hat[None, :, 0] - np.sin(psi) * n_hat[None, :, 1]
            ey = np.cos(psi) * n_hat[None, :, 1] + np.sin(psi) * n_hat[None, :, 0]
            tau = np.sum(rp[None, :, 0] * ey - rp[None, :, 1] * ex, axis=1)
            mc10_ir.append(float(2.0 * np.mean(tau**2) / Ip))
            m1_ph_ir.extend(np.sum(ep * n_hat, axis=1))
            m1_rad_ir.extend(np.sum(ep * r_hat, axis=1))
            lam_loc = -(9.0 / 8.0) * ar_c * Pe_c * (at_c * Jmag)
            lam_ir.extend(lam_loc)
            m1_eq_ir.extend(iv(1, lam_loc) / iv(0, lam_loc))
        print(
            f"  Physical phoretic normal (-J/|J|) on 60 irregular rims: "
            f"<cos2chi>_IP={np.mean(c2_ir):.3f}+/-{np.std(c2_ir,ddof=1)/np.sqrt(len(c2_ir)):.3f}, "
            f"<sin^2chi>_IP={np.mean(s2_ir):.3f}+/-{np.std(s2_ir,ddof=1)/np.sqrt(len(s2_ir)):.3f}, "
            f"delta_geom_Om={np.mean(dgom_ir):.4f}"
        )
        print(
            f"  Irregular-rim Eq.(2) check at lam=10: no_mean2={np.mean(old10_ir):.4f}, "
            f"Eq2_corr={np.mean(new10_ir):.4f}, MC={np.mean(mc10_ir):.4f}"
        )
        print(
            f"  Rim non-equilibration: <lam_rim>={np.mean(lam_ir):+.3f} => eq von Mises <m1>={np.mean(m1_eq_ir):+.3f} "
            f"vs actual m1_ph={np.mean(m1_ph_ir):+.3f}+/-{np.std(m1_ph_ir,ddof=1)/np.sqrt(len(m1_ph_ir)):.3f} "
            f"(m1_rad={np.mean(m1_rad_ir):+.3f})"
        )
        for h_val in [1.15, 2.0, np.inf]:
            rv_ff_iso, rom_ff_iso, rv_ff_act, rom_ff_act, rv_fd_act, rom_fd_act, rv_ext_2x2, rv_ext_x = [], [], [], [], [], [], [], []
            for cid in cids:
                sub = dat_cl[dat_cl[:, 0] == cid]
                s = len(sub)
                coords = sub[:, 3:5]
                evec = sub[:, 5:7].reshape(-1)
                M = swan_brady_rpb_2d(coords, h_val, a=1.0)
                if np.linalg.eigvalsh(M).min() <= 1e-6:
                    continue
                Rmat = np.linalg.inv(M)
                E = np.zeros((2 * s, 2)); E[0::2, 0] = 1.0; E[1::2, 1] = 1.0
                Trot = np.zeros((2 * s, 1)); Trot[0::2, 0] = -coords[:, 1]; Trot[1::2, 0] = coords[:, 0]
                C = np.hstack([E, Trot])
                W = np.linalg.solve(C.T @ Rmat @ C, C.T @ Rmat)
                I_N = float(np.sum(coords[:, 0]**2 + coords[:, 1]**2))
                rv_ff_iso.append(0.5 * s * float(np.sum(W[0:2, :]**2)))
                rom_ff_iso.append(I_N * float(np.sum(W[2, :]**2)))
                U_ff = W @ evec
                rv_ff_act.append(s * (U_ff[0]**2 + U_ff[1]**2))
                rom_ff_act.append(2.0 * I_N * U_ff[2]**2)
                v_fd = np.array([evec[0::2].mean(), evec[1::2].mean()])
                om_fd = float(np.sum(coords[:, 0] * evec[1::2] - coords[:, 1] * evec[0::2])) / I_N
                rv_fd_act.append(s * (v_fd[0]**2 + v_fd[1]**2))
                rom_fd_act.append(2.0 * I_N * om_fd**2)
                # Full 2x2 translational resistance Xi_T = E^T R E:
                Xi_T = E.T @ Rmat @ E
                xi_T1 = 1.0 / M[0, 0]
                Xi_T_inv = np.linalg.inv(Xi_T)
                # For isotropic f_i = xi_T1 v0 e_i: N <|V|^2>/v0^2 = (N^2 xi_T1^2 / 2) * Tr(Xi_T_inv^2)
                rv_ext_2x2.append(0.5 * (s * xi_T1)**2 * float(np.sum(Xi_T_inv**2)))
                rv_ext_x.append((s * xi_T1 / Xi_T[0, 0])**2)
            hstr = "inf" if np.isinf(h_val) else f"{h_val:.2f}"
            n_ok = len(rv_ff_iso)
            print(
                f"  h/a={hstr:>4s}: Rv_FF_iso={np.mean(rv_ff_iso):.3f}+/-{np.std(rv_ff_iso):.3f} (SD; SE={np.std(rv_ff_iso,ddof=1)/np.sqrt(n_ok):.3f}), "
                f"ROm_FF_iso={np.mean(rom_ff_iso):.3f}+/-{np.std(rom_ff_iso):.3f} (SD; SE={np.std(rom_ff_iso,ddof=1)/np.sqrt(n_ok):.3f}) | "
                f"actual FF/FD={np.mean(rv_ff_act)/np.mean(rv_fd_act):.3f}/{np.mean(rom_ff_act)/np.mean(rom_fd_act):.3f} | "
                f"Rv_ext(2x2)={np.mean(rv_ext_2x2):.2f}"
            )

    print("\n=========================================================================")
    print("3. BATCH 2A: SYSTEMATIC ABLATION & PERTURBATION MATRIX")
    print("=========================================================================")
    b2_abl = load_jsonl(os.path.join(DATA, "batch2_ablations.jsonl"))
    if b2_abl:
        print(f"{'phi':>4s} {'Pe':>4s} {'at':>3s} {'aos':>3s} {'ar':>6s} {'kap':>4s} {'Lc':>4s} {'vdw':>3s} {'dep':>4s} {'hi':>2s} {'bsq':>4s} {'H':>3s} | {'Sw':>6s} {'Ng3':>6s} {'Smax':>5s} {'f10':>5s} {'Q':>4s} | {'Rv':>5s} {'ROm':>5s} {'Rvi':>5s} {'ROmi':>5s} {'m1':>6s} {'etab':>5s}")
        for r in b2_abl:
            print(
                f"{r['phi']:4.2f} {r['Pe']:4.1f} {r['alpha_t']:3.1f} {r['alpha_osm']:3.1f} {r['alpha_r']:6.3f} "
                f"{r['kappa']:4.2f} {r['Lambda_c']:4.1f} {r['eps_vdw_kT']:3.1f} {r['beta_dep']:4.2f} "
                f"{r['hi_sq']:2d} {r['beta_sq']:4.1f} {r['slab_H']:3.0f} | "
                f"{r['Sw']:6.2f} {r['Nge3']:6.2f} {r['Smax']:5.1f} {r['fcl10']:5.3f} {r['Q']:4.2f} | "
                f"{r['Rv_all']:5.2f} {r['ROm_all']:5.2f} {r['Rv_int']:5.2f} {r['ROm_int']:5.2f} {r['m1_perim']:6.3f} {r['eta_core']:5.2f}"
            )

    print("\n=========================================================================")
    print("4. BATCH 2B: CONVERGENCE SUITE (N, dt, rc, FFT-Ewald, Soft vs Hard Core)")
    print("=========================================================================")
    b2_conv = load_jsonl(os.path.join(DATA, "batch2_convergence.jsonl"))
    # Include all N=1000 baseline seeds from Batch 1 for complete multi-seed N-table
    if b1:
        for r in b1:
            if abs(r["phi"] - 0.09) < 1e-4 and abs(r["Pe"] - 62.5) < 0.1 and r["N"] == 1000:
                b2_conv.append(r)
    if b2_conv:
        # Group by configuration (N, dt, rc, slab_H, is_soft)
        groups = {}
        for r in b2_conv:
            is_soft = 1 if r["min_r"] < 2.59 else 0
            key = (r["slab_H"], is_soft, r["N"], round(r["dt"], 6), round(r["rc"], 2))
            groups.setdefault(key, []).append(r)
        print(f"{'N':>4s} {'dt':>8s} {'rc':>4s} {'H':>4s} {'sft':>3s} {'ns':>2s} | {'Sw (mean+/-SE)':>15s} {'Ng3':>12s} {'f3':>6s} {'f10':>13s} {'Q':>5s} | {'Rv':>11s} {'ROm':>12s} {'m1':>7s}")
        for key in sorted(groups):
            rows = groups[key]
            ns = len(rows)
            r0 = rows[0]
            def _ms(field):
                arr = np.array([x[field] for x in rows], dtype=float)
                return arr.mean(), (arr.std(ddof=1) / np.sqrt(ns) if ns > 1 else 0.0)
            sw_m, sw_e = _ms("Sw")
            ng_m, ng_e = _ms("Nge3")
            f3_m, _ = _ms("fcl3")
            f10_m, f10_e = _ms("fcl10")
            q_m, _ = _ms("Q")
            rv_m, rv_e = _ms("Rv_all")
            rom_m, rom_e = _ms("ROm_all")
            m1_m, _ = _ms("m1_perim")
            sw_s = f"{sw_m:6.2f}+/-{sw_e:<5.2f}" if ns > 1 else f"{sw_m:6.2f}       "
            ng_s = f"{ng_m:5.2f}+/-{ng_e:<4.2f}" if ns > 1 else f"{ng_m:5.2f}      "
            f10_s = f"{f10_m:5.3f}+/-{f10_e:<5.3f}" if ns > 1 else f"{f10_m:5.3f}       "
            rv_s = f"{rv_m:4.2f}+/-{rv_e:<4.2f}" if ns > 1 else f"{rv_m:4.2f}      "
            rom_s = f"{rom_m:5.3f}+/-{rom_e:<5.3f}" if ns > 1 else f"{rom_m:5.3f}      "
            print(
                f"{r0['N']:4d} {r0['dt']:8.5f} {r0['rc']:4.1f} {r0['slab_H']:4.0f} {key[1]:3d} {ns:2d} | "
                f"{sw_s:>15s} {ng_s:>12s} {f3_m:6.3f} {f10_s:>13s} {q_m:5.2f} | "
                f"{rv_s:>11s} {rom_s:>12s} {m1_m:+7.3f}"
            )

    print("\n=========================================================================")
    print("5. KINEMATICS CHECK FOR KEY ABLATIONS (STRONG TORQUE, UNSCREENED, SLOWDOWN)")
    print("=========================================================================")
    for name in ["abl_unscreened", "abl_notorque", "abl_strongtorque_k20", "abl_strongtorque_k10", "abl_fueldep25", "abl_fueldep50", "abl_Lc0", "lim_pure_mips", "conv_N2000", "conv_N4000"]:
        fn = os.path.join(DATA, f"{name}_kin.txt")
        if not os.path.exists(fn):
            continue
        dat = np.loadtxt(fn)
        if dat.size == 0:
            continue
        if dat.ndim == 1:
            dat = dat[None, :]
        # Print clusters with N >= 8 (bins >= 8)
        sub = dat[dat[:, 0] >= 8]
        if len(sub) == 0:
            sub = dat
        w = sub[:, 2]
        tot = w.sum()
        if tot <= 0:
            continue
        navg = np.sum(w * sub[:, 3]) / tot
        rv = np.sum(w * sub[:, 4]) / tot
        rom = np.sum(w * sub[:, 5]) / tot
        rvi = np.sum(w * sub[:, 8]) / tot
        romi = np.sum(w * sub[:, 9]) / tot
        m1 = np.sum(w * sub[:, 11]) / tot
        m2 = np.sum(w * sub[:, 12]) / tot
        phib = np.sum(w * sub[:, 13]) / tot
        wb = np.sum(w * sub[:, 14]) / tot
        etab = np.sum(w * sub[:, 15]) / tot
        etap = np.sum(w * sub[:, 16]) / tot
        # Circular/radial independent-orientation estimate using measured m1, m2, phib, wb, etab, etap:
        th_rv = phib * etab**2 + (1.0 - phib) * etap**2 * (1.0 - m1**2)
        th_rom = wb * etab**2 + (1.0 - wb) * etap**2 * (1.0 - m2)
        print(f"  {name:22s} (N>=8, cnt={int(tot):5d}, <N>={navg:5.1f}): Rv={rv:5.2f} (th={th_rv:5.2f}), ROm={rom:5.2f} (th={th_rom:5.2f}), m1={m1:6.3f}, m2={m2:6.3f}, etab={etab:4.2f}, etap={etap:4.2f}")

    # Also check CSD fit at N=2000, N=4000, and abl_ar030
    for name in ["conv_N2000", "conv_N4000", "abl_ar030"]:
        fn = os.path.join(DATA, f"{name}_csd.txt")
        if os.path.exists(fn):
            dat = np.loadtxt(fn)
            ns = dat[:, 0]; cnts = dat[:, 1]; CN = dat[:, 2]
            mask = (ns >= 3) & (ns <= 60) & (cnts >= 5)
            if mask.sum() >= 10:
                popt, pcov = curve_fit(lambda n, a, g, c: a - g * np.log(n) - n * c, ns[mask], np.log(CN[mask]), p0=[2.0, 1.6, 0.02])
                perr = np.sqrt(np.diag(pcov))
                print(f"  CSD fit {name}: gamma = {popt[1]:.3f} +/- {perr[1]:.3f}, Nc = {1.0/popt[2]:.1f} +/- {perr[2]/popt[2]**2:.1f}")

    print("\n=========================================================================")
    print("6. BATCH 3: SENSITIVITY TO ASSUMED alpha_t AND h/a & RECALIBRATION CHECKS")
    print("=========================================================================")
    b3_sens = load_jsonl(os.path.join(DATA, "batch3_sensitivity.jsonl"))
    if b3_sens:
        sgroups = {}
        for r in b3_sens:
            key = (
                round(r["alpha_t"], 3),
                round(r.get("h", 1.15), 2),
                round(r["kappa"], 3),
                round(r["alpha_r"], 4),
                round(r["slab_H"], 0),
            )
            sgroups.setdefault(key, []).append(r)
        print(f"{'at':>5s} {'h/a':>4s} {'kap':>5s} {'ar':>7s} {'H':>3s} {'ns':>2s} {'G100':>5s} | {'Sw (mean+/-SE)':>16s} {'Ng3 (mean+/-SE)':>16s} {'Smax':>6s} {'f10':>12s} | {'Rv':>5s} {'ROm':>5s} {'m1':>7s}")
        for key in sorted(sgroups):
            rows = sgroups[key]
            ns = len(rows)
            at_v, h_v, kap_v, ar_v, H_v = key
            g100 = rim_phoretic_ratio(100, kap_v, spacing=2.6, h=h_v, Lambda_c=1.0, alpha_t=at_v)
            def _ms3(field):
                arr = np.array([x[field] for x in rows], dtype=float)
                return arr.mean(), (arr.std(ddof=1) / np.sqrt(ns) if ns > 1 else 0.0)
            sw_m, sw_e = _ms3("Sw")
            ng_m, ng_e = _ms3("Nge3")
            sm_m, _ = _ms3("Smax")
            f10_m, f10_e = _ms3("fcl10")
            rv_m, _ = _ms3("Rv_all")
            rom_m, _ = _ms3("ROm_all")
            m1_m, _ = _ms3("m1_perim")
            print(
                f"{at_v:5.3f} {h_v:4.2f} {kap_v:5.3f} {ar_v:7.3f} {H_v:3.0f} {ns:2d} {g100:5.2f} | "
                f"{sw_m:7.2f}+/-{sw_e:<6.2f} {ng_m:7.2f}+/-{ng_e:<6.2f} {sm_m:6.1f} {f10_m:5.3f}+/-{f10_e:<5.3f} | "
                f"{rv_m:5.2f} {rom_m:5.2f} {m1_m:+7.3f}"
            )


if __name__ == "__main__":
    main()
