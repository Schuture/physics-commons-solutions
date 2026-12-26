#!/usr/bin/env python3
"""
analyze_results.py
Analytical theory verification (Kinematic Discrimination Theorem, Lorentz-reciprocal
Swan-Brady Rotne-Prager-Blake hydrodynamic raft mobility, rim escape-cone balance,
and Ginot monomer-exchange speed scaling) + complete statistical analysis of
sim_janus simulation outputs in submission/PC-001351/data/.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-001351/analyze_results.py
"""
import json
import os
import numpy as np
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
    print("1. ANALYTICAL KINEMATIC DISCRIMINATION THEOREM & RIM ESCAPE-CONE BALANCE")
    print("=========================================================================")
    print("\n--- 1A. Von Mises (2D) & Langevin (3D) Perimeter Polarization Bounds ---")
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

    print("\n--- 1B. Rim Inward Phoretic Pull Gamma(N) = v_ph(rim)/v0 (d=2.6a, alpha_t=2, h=1.15a) ---")
    print(f"{'kap':>5s} {'Lc':>4s} | {'N=3':>6s} {'N=7':>6s} {'N=12':>6s} {'N=20':>6s} {'N=37':>6s} {'N=61':>6s} {'N=100':>6s}")
    for kap, lc in [(0.0, 1.0), (0.12, 1.0), (0.20, 1.0), (0.20, 0.0), (0.20, -1.0), (0.35, 1.0), (0.50, 1.0), (0.60, 1.0)]:
        vals = [rim_phoretic_ratio(n, kap, spacing=2.6, h=1.15, Lambda_c=lc) for n in [3, 7, 12, 20, 37, 61, 100]]
        print(f"{kap:5.2f} {lc:4.1f} | " + " ".join(f"{v:6.3f}" for v in vals))

    print("\n--- 1C. Ideal Hex-Raft Swan-Brady RPB Force-Free vs Externally Forced (spacing=2.6a) ---")
    print(f"{'h/a':>5s} {'N':>3s} | {'eigmin':>7s} {'zeta_T':>7s} {'Rv_ext':>7s} {'Rv_FF':>7s} {'ROm_FF':>7s}")
    for h in [1.10, 1.15, 1.50, 2.00, np.inf]:
        for N in [7, 19, 37, 61]:
            coords = hex_raft(N, spacing=2.6)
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
            xi_TN = float((E.T @ Rmat @ E)[0, 0])
            xi_T1 = 1.0 / M[0, 0]
            zeta_T = xi_TN / (N * xi_T1)
            hstr = "inf" if np.isinf(h) else f"{h:5.2f}"
            print(f"{hstr:>5s} {N:3d} | {eigmin:7.4f} {zeta_T:7.4f} {1/zeta_T**2:7.2f} {Rv_FF:7.4f} {ROm_FF:7.4f}")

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
        # Linear fit to Theurkauff speed curve at phi=0.05 over v0 in [0, 4.0] um/s
        t_rows = [r for r in b1 if abs(r["phi"] - 0.05) < 1e-4 and r["v0_ums"] <= 4.1]
        if t_rows:
            v0s = np.array([r["v0_ums"] for r in t_rows])
            sws = np.array([r["Sw"] for r in t_rows])
            ng3 = np.array([r["Nge3"] for r in t_rows])
            p_sw = np.polyfit(v0s, sws, 1)
            r2_sw = 1.0 - np.sum((sws - np.polyval(p_sw, v0s))**2) / np.sum((sws - sws.mean())**2)
            p_n3 = np.polyfit(v0s, ng3, 1)
            r2_n3 = 1.0 - np.sum((ng3 - np.polyval(p_n3, v0s))**2) / np.sum((ng3 - ng3.mean())**2)
            print(f"\nTheurkauff linear speed fit (phi=0.05, v0 in [0, 4.0] um/s):")
            print(f"  Sw(v0)   = {p_sw[1]:.3f} + {p_sw[0]:.3f} * v0  (R^2 = {r2_sw:.4f})")
            print(f"  Nge3(v0) = {p_n3[1]:.3f} + {p_n3[0]:.3f} * v0  (R^2 = {r2_n3:.4f})")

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
    # Include N=1000 seed 1 from Batch 1 for complete N-table!
    if b1:
        for r in b1:
            if abs(r["phi"] - 0.09) < 1e-4 and abs(r["Pe"] - 62.5) < 0.1 and r["N"] == 1000 and r["seed"] == 1:
                b2_conv.append(r)
    if b2_conv:
        b2_conv.sort(key=lambda r: (r["slab_H"], r["K_rep"] if r["min_r"] < 2.59 else 0, r["N"], r["dt"], r["rc"]))
        print(f"{'N':>4s} {'dt':>8s} {'rc':>4s} {'H':>4s} {'minr':>5s} | {'Sw':>6s} {'Ng3':>6s} {'Smax':>6s} {'f3':>5s} {'f10':>5s} {'Q':>4s} | {'Rv':>5s} {'ROm':>5s} {'Rvi':>5s} {'ROmi':>5s} {'m1':>6s}")
        for r in b2_conv:
            print(
                f"{r['N']:4d} {r['dt']:8.5f} {r['rc']:4.1f} {r['slab_H']:4.0f} {r['min_r']:5.2f} | "
                f"{r['Sw']:6.2f} {r['Nge3']:6.2f} {r['Smax']:6.1f} {r['fcl3']:5.3f} {r['fcl10']:5.3f} {r['Q']:4.2f} | "
                f"{r['Rv_all']:5.2f} {r['ROm_all']:5.2f} {r['Rv_int']:5.2f} {r['ROm_int']:5.2f} {r['m1_perim']:6.3f}"
            )

    print("\n=========================================================================")
    print("5. KINEMATICS CHECK FOR KEY ABLATIONS (STRONG TORQUE, UNSCREENED, FUEL DEP)")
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
        # Analytical theorem prediction using measured m1, m2, phib, wb, etab, etap:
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


if __name__ == "__main__":
    main()
