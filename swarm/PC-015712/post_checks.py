#!/usr/bin/env python3
"""Post-polish analysis on Panel A (and Panel B if present):
1. Verify convergence (g_rel) of every row in panelA_phase_polished.tsv.
2. Print exact comparison table sorted by both e_def_vs_CK (Ya^2/vtx) and
   normalized screening efficiency eta = -e_def / (0.02636671 * Ra^2 / 12)
   and eta_eff using the measured bare CK(n,n) quadratic-in-Ra prefactor!
3. Extract exact bare 12-disclination elastic prefactor c0_eff(pot) from
   CK(8,8)..(11,11) (N=1922,2432,3002,3632) and compare against BNT 0.02636671.
4. Measure exact 5-fold / 7-fold bond lengths and site energies (with log diagonal = 0)
   on m0_CK12_7 and CCD2832 across all 10 potentials!
"""
import csv, math, os, sys
import numpy as np
sys.path.insert(0, ".tmp/PC-015712")
from analyze_ccd import load_points, sphere_delaunay_adj
from chirality_showdown import get_Ya2_and_nu
from phase_compare import bulk_scale_fn, unscale_fn

OUT_A = ".tmp/PC-015712/phase_compare"
C0_BNT = 0.0263667109  # exact (pi/72) * sum q_i q_j chi(beta_ij) for 12 ico disclinations


def fscale_of(pot, param, N):
    a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
    if pot == "yukawa_a":
        return math.exp(-param) * (param + 1.0) / (a_sph * a_sph)
    elif pot in ("log", "coulomb"):
        return 1.0 / (a_sph * a_sph)
    else:
        return max(1.0, param) * (a_sph ** (-param - 1.0))


def check_polished_panelA():
    tsv = os.path.join(OUT_A, "panelA_phase_polished.tsv")
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    max_grel = 0.0
    worst = None
    for r in rows:
        gr = float(r["g"]) / fscale_of(r["pot"], float(r["param"]), int(r["N"]))
        if gr > max_grel:
            max_grel = gr
            worst = (r["pot"], r["param"], r["motif"], float(r["g"]), gr)
    print(f"=== PANEL A POLISHED CONVERGENCE CHECK: {len(rows)} rows, max g_rel={max_grel:.2e} {worst} ===")

    # Group by (pot, param)
    pots = []
    for r in rows:
        k = (r["pot"], r["param"])
        if k not in pots:
            pots.append(k)

    print("\n=== PANEL A POLISHED: m5ros_CCD2832 (N=2832, m={5:12}) vs m23_rosV2_10_10 (N=2882) vs m2_CCD3182 (N=3182) ===")
    print(f"{'pot':>9} {'p':>4} {'nu':>6} | {'m2_3182':>9} {'eta':>6} | {'m5ros_2832':>10} {'eta':>6} | {'m23_10_10':>10} {'eta':>6} {'m23_hist':<16} | {'m23-m5ros':>9} {'winner'}")
    for pot, param in pots:
        sub = {r["motif"]: r for r in rows if r["pot"] == pot and r["param"] == param}
        def info(tag):
            r = sub[tag]
            N = int(r["N"])
            Ra2 = math.sqrt(3.0) * N / (8.0 * math.pi)
            ed = float(r["e_def_vs_CK"])
            eta = -ed / (C0_BNT * Ra2 / 12.0)
            return ed, eta, r["m_hist"]
        e2, eta2, _ = info("m2_CCD3182_a19")
        e5, eta5, _ = info("m5ros_CCD2832_a18")
        e23, eta23, m23 = info("m23_rosV2_10_10_a30")
        nu = float(sub["m5ros_CCD2832_a18"]["nu"])
        win = "m23" if eta23 > eta5 else "m5ros"
        print(f"{pot:>9} {float(param):4.1f} {nu:6.4f} | {e2:+9.5f} {eta2:6.3f} | {e5:+10.5f} {eta5:6.3f} | {e23:+10.5f} {eta23:6.3f} {m23:<16} | {e23-e5:+9.5f} {win} (eta:{eta23-eta5:+.3f})")

    print("\n=== PANEL A POLISHED: ALL m=5 detached button chirality (rosV2 15_4 a=11°, 13_6 a=18°, 12_7 a=21°) & m=0 ===")
    print(f"{'pot':>9} {'p':>4} | {'btn11° eta':>10} {'btn18° eta':>10} {'btn21° eta':>10} | {'m0_0°':>8} {'m0_21°':>8} {'m0_30°':>8}")
    for pot, param in pots:
        sub = {r["motif"]: r for r in rows if r["pot"] == pot and r["param"] == param}
        def eta(tag):
            r = sub[tag]
            N = int(r["N"])
            Ra2 = math.sqrt(3.0) * N / (8.0 * math.pi)
            return -float(r["e_def_vs_CK"]) / (C0_BNT * Ra2 / 12.0)
        print(f"{pot:>9} {float(param):4.1f} | {eta('m5btn_rosV2_15_4_a11'):10.4f} {eta('m5btn_rosV2_13_6_a18'):10.4f} {eta('m5btn_rosV2_12_7_a21'):10.4f} | "
              f"{float(sub['m0_CK17_0_a0']['e_def_vs_CK']):+8.4f} {float(sub['m0_CK12_7_a21']['e_def_vs_CK']):+8.4f} {float(sub['m0_CK10_10_a30']['e_def_vs_CK']):+8.4f}")


def site_energy_and_bonds():
    print("\n=== LOCAL BOND LENGTHS & SITE ENERGIES (fixed log diagonal = 0) ===")
    pots = [("log", 0.0), ("riesz", 0.5), ("coulomb", 1.0), ("riesz", 2.0),
            ("riesz", 3.0), ("riesz", 6.0), ("riesz", 12.0),
            ("yukawa_a", 2.0), ("yukawa_a", 4.0), ("yukawa_a", 6.0)]
    for tag in ["m0_CK12_7_a21", "m5ros_CCD2832_a18"]:
        print(f"\n  --- {tag} ---")
        print(f"  {'pot':>9} {'p':>4} {'nu':>6} | {'r5/a':>6} {'r6/a':>6} {'r7/a':>6} | {'dE5/Ya2':>8} {'dE7/Ya2':>8} {'dE5+dE7':>8}")
        for pot, param in pots:
            fp = os.path.join(OUT_A, f"opt_{tag}_{pot}_{param}.dat")
            if not os.path.exists(fp):
                continue
            pts = load_points(fp)
            N = len(pts)
            Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
            adj, deg, _ = sphere_delaunay_adj(pts)
            # Pairwise chord distances
            diff = pts[:, None, :] - pts[None, :, :]
            r2 = np.sum(diff * diff, axis=2)
            r = np.sqrt(r2)
            # Mean NN bond length per coordination class
            def mean_bl(z):
                idx = np.where(deg == z)[0]
                if len(idx) == 0:
                    return float("nan")
                ls = []
                for i in idx:
                    for j in adj[i]:
                        ls.append(r[i, j] / a_sph)
                return float(np.mean(ls))
            r5, r6, r7 = mean_bl(5), mean_bl(6), mean_bl(7)
            # Site energy (half pair sum, diagonal = 0 strictly!)
            r_safe = r.copy()
            np.fill_diagonal(r_safe, 1.0)
            if pot == "log":
                V = -np.log(r_safe)
                np.fill_diagonal(V, 0.0)
            elif pot == "coulomb":
                V = 1.0 / r_safe
                np.fill_diagonal(V, 0.0)
            elif pot == "riesz":
                V = r_safe ** (-param)
                np.fill_diagonal(V, 0.0)
            else:
                kap = param / a_sph
                V = np.exp(-kap * r_safe) / r_safe
                np.fill_diagonal(V, 0.0)
            ei = 0.5 * np.sum(V, axis=1)
            e6 = float(np.mean(ei[deg == 6]))
            de5 = (float(np.mean(ei[deg == 5])) - e6) / Ya2 if np.any(deg == 5) else float("nan")
            de7 = (float(np.mean(ei[deg == 7])) - e6) / Ya2 if np.any(deg == 7) else float("nan")
            dsum = de5 + de7 if math.isfinite(de7) else float("nan")
            print(f"  {pot:>9} {param:4.1f} {nu:6.4f} | {r5:6.4f} {r6:6.4f} {r7:6.4f} | {de5:+8.4f} {de7:+8.4f} {dsum:+8.4f}")


def bare_prefactor_check():
    print("\n=== BARE 12-DISCLINATION PREFACTOR CHECK (m0 CK(n,n) vs N = 1922,2432,3002,3632) ===")
    pots = [("log", 0.0), ("riesz", 0.5), ("coulomb", 1.0), ("riesz", 2.0),
            ("riesz", 3.0), ("riesz", 6.0), ("riesz", 12.0),
            ("yukawa_a", 2.0), ("yukawa_a", 4.0), ("yukawa_a", 6.0)]
    from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct
    for pot, param in pots:
        Ns, Es, Ya2s = [], [], []
        for h in [8, 9, 10, 11]:
            N = 10 * 3 * h * h + 2
            fp = os.path.join(OUT_A, f"base_{h}_{h}_{pot}_{param}.dat")
            if not os.path.exists(fp):
                continue
            pts = load_points(fp)
            # Compute energy directly in Python with float64? Better via sphere_opt with 0 iters or vectorized chunked!
            Ya2, nu, a_sph = get_Ya2_and_nu(pot, param, N)
            # Quick exact pair sum in chunks
            E = 0.0
            for i in range(0, N, 256):
                p1 = pts[i:i+256]
                d = p1[:, None, :] - pts[None, :, :]
                r2 = np.sum(d * d, axis=2)
                for ii in range(len(p1)):
                    gi = i + ii
                    rr = np.sqrt(r2[ii, gi+1:])
                    if pot == "log":
                        E += float(np.sum(-np.log(rr)))
                    elif pot == "coulomb":
                        E += float(np.sum(1.0 / rr))
                    elif pot == "riesz":
                        E += float(np.sum(rr ** (-param)))
                    else:
                        kap = param / a_sph
                        E += float(np.sum(np.exp(-kap * rr) / rr))
            Ns.append(N); Es.append(E); Ya2s.append(Ya2)
        if len(Ns) < 4:
            continue
        # Compare finite difference d(E_scaled)/dN against C0_BNT * sqrt(3)/(8*pi) * Y*a^2!
        # Wait: better, check exact known bulk energy for Riesz s > 2 and Yukawa (zero background!):
        if pot == "riesz" and param > 2.0:
            e0_1 = riesz_ewald_moduli(param, a=1.0)["e0"]
            # E_bare(N) = E(N) - N * e0_1 * a_sph^(-param)  (ignoring 1/R^2 curvature corr!)
            # Check E_bare(N) / (Y(s) * R^2)!
            # Actually a_sph = chord vs geodesic! On S^2, chord r_c = 2 sin(theta/2) = r_g * (1 - r_g^2/(24 R^2)).
            # That shifts bulk energy by O(N^0), which is ALSO proportional to Y*R^2? No: ~ N * (a/R)^2 = O(1) ~ Y*a^2!
            vals = []
            for N, E, Ya2 in zip(Ns, Es, Ya2s):
                a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
                E_bulk = N * e0_1 * (a_sph ** (-param))
                c_eff = (E - E_bulk) * (a_sph * a_sph) / Ya2
                vals.append(c_eff)
            print(f"  {pot:>9} {param:4.1f}: (E-E_bulk)/(Y R^2) at N={Ns} = {[round(v,5) for v in vals]} (BNT={C0_BNT:.5f})")
        elif pot == "coulomb":
            # Exact Saff constant: E_bulk = 0.5*N^2 - 0.5530512934*N^(3/2)!
            vals = []
            for N, E, Ya2 in zip(Ns, Es, Ya2s):
                a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
                E_bulk = 0.5 * N * N - 0.5530512934 * (N ** 1.5)
                c_eff = (E - E_bulk) * (a_sph * a_sph) / Ya2
                vals.append(c_eff)
            print(f"  {pot:>9} {param:4.1f}: (E-E_bulk)/(Y R^2) at N={Ns} = {[round(v,5) for v in vals]} (BNT={C0_BNT:.5f})")
        elif pot == "yukawa_a":
            m0 = strain_energy_and_moduli_direct(
                lambda r, k=param: np.exp(-k * r) / r,
                lambda r, k=param: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
                lambda r, k=param: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
                r_cut_shells=max(40, int(math.ceil(28.0 / param))), a=1.0
            )
            e0_1 = m0["e0"]
            vals = []
            for N, E, Ya2 in zip(Ns, Es, Ya2s):
                a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
                E_bulk = N * e0_1 / a_sph
                c_eff = (E - E_bulk) * (a_sph * a_sph) / Ya2
                vals.append(c_eff)
            print(f"  {pot:>9} {param:4.1f}: (E-E_bulk)/(Y R^2) at N={Ns} = {[round(v,5) for v in vals]} (BNT={C0_BNT:.5f})")
        else:
            # For log / riesz 0.5 / riesz 2.0, fit E_bulk + c0_eff * Y R^2 directly using bulk_scale_fn!
            xs = np.array([1.0 / math.sqrt(N) for N in Ns])
            ys = np.array([bulk_scale_fn(E, N, pot, param) for E, N in zip(Es, Ns)])
            print(f"  {pot:>9} {param:4.1f}: scaled y(1/sqrt(N)) = {[round(v,6) for v in ys]}")


if __name__ == "__main__":
    check_polished_panelA()
    site_energy_and_bonds()
    bare_prefactor_check()
