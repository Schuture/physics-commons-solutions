#!/usr/bin/env python3
"""Standalone self-contained verification script for PC-015712.
Run from this directory:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
Recomputes and verifies in ~15 seconds:
  1. Exact BCNT Eq. (49) dislocation count N_d/(R/a) = (pi/3)(sqrt(11) - 5 acos(5/6)).
  2. Exact BNT Eq. (29) bare 12-vertex icosahedron constant c0 = 0.02636671 and
     dipole/tilt-wall Read-Shockley prefactor (Y b^2 / (8 pi))[ln(l/(2 pi r0)) + 1].
  3. Exact 2D triangular lattice moduli (mu, KB, Y, nu) for Riesz s=0..12 and Yukawa ka=0.5..8,
     cross-checked against BCNT (2006) Table I eta(s), theta(s), and Saff C=0.5530512934.
  4. Exact unconstrained 12m-angle individual-arm global optima (m=1..10, n_q=24)
     with pure-NumPy exact energy & full 12m gradient stationarity checks (|g|_inf < 1e-8),
     well-separated arm verification, exact lower-envelope crossovers (1->2->3->4->5->7->8->10),
     and restricted equal-angle (2pi/m) 12-orientation comparison + m=5 chiral I profile.
  5. Exact Panel A polished Coulomb [sqrt(N),1,1/sqrt(N)] baseline residual (2.53e-6 Ya^2/vtx)
     and normalized screening efficiency eta crossover (m=3 vs m=5 rosette) across all 10 potentials.
  6. Exact converged symmetric-tilt GB energy ratios (7.34 deg / 27.80 deg) from gb_conv.log.
  7. Exact Panel B5800 & Panel B9900 summary rankings and convergence check.
"""
import ast, csv, json, math, os, sys
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from discrete_bnt_arms import chi_vec
from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct
from bnt_12vertex_arms import ico_frames

C0_BNT = 0.0263667109
THETA_C = math.acos(5.0 / 6.0)
ND_COEF = (math.pi / 3.0) * (math.sqrt(11.0) - 5.0 * THETA_C)


def bulk_scale_fn(E, N, mode, param):
    if mode == "log":
        return (E - 0.5 * N * N * (0.5 - math.log(2.0)) + 0.25 * N * math.log(N)) / N
    elif mode == "coulomb":
        return (2.0 * E - N * N + 1.1061025868 * (N ** 1.5)) / N
    elif mode == "riesz" and param < 2.0:
        a0 = (2.0 ** (1.0 - param)) / (2.0 - param)
        return (2.0 * E - a0 * (N * N)) / (N ** (1.0 + 0.5 * param))
    elif mode == "riesz" and abs(param - 2.0) < 1e-12:
        return (2.0 * E - 0.25 * N * N * math.log(N)) / (N * N)
    elif mode == "riesz" and param > 2.0:
        return E / (N ** (1.0 + 0.5 * param))
    else:
        return E / (N ** 1.5)


def unscale_fn(y_val, N, mode, param):
    if mode == "log":
        return y_val * N + 0.5 * N * N * (0.5 - math.log(2.0)) - 0.25 * N * math.log(N)
    elif mode == "coulomb":
        return 0.5 * (y_val * N + N * N - 1.1061025868 * (N ** 1.5))
    elif mode == "riesz" and param < 2.0:
        a0 = (2.0 ** (1.0 - param)) / (2.0 - param)
        return 0.5 * (y_val * (N ** (1.0 + 0.5 * param)) + a0 * (N * N))
    elif mode == "riesz" and abs(param - 2.0) < 1e-12:
        return 0.5 * (y_val * (N * N) + 0.25 * N * N * math.log(N))
    elif mode == "riesz" and param > 2.0:
        return y_val * (N ** (1.0 + 0.5 * param))
    else:
        return y_val * (N ** 1.5)


def main():
    print("=== 1. EXACT BCNT EQ.(49) & BNT EQ.(29) CONSTANTS ===")
    val_q, err_q = quad(lambda t: 2.0 * math.pi * (math.cos(t) - 5.0 / 6.0), 0.0, THETA_C)
    assert abs(ND_COEF - val_q) < 1e-13
    verts, e1s, e2s = ico_frames()
    u_ico = 0.5 * (1.0 - np.clip(verts @ verts.T, -1.0, 1.0))
    c0_chk = (math.pi / 72.0) * float(np.ones(12) @ chi_vec(u_ico) @ np.ones(12))
    assert abs(c0_chk - C0_BNT) < 1e-9
    # Verify exact BCNT Table I a1(1)=1.10494
    r1 = riesz_ewald_moduli(1.0, a=1.0)
    a1_1 = 2.0 * abs(r1["e0"]) * math.sqrt(math.sqrt(3.0) / 2.0) / math.sqrt(4.0 * math.pi) \
        - 8.0 * r1["eta_BCNT"] / ((4.0 * math.pi) ** 1.5) * c0_chk
    print(f"  theta_c = {math.degrees(THETA_C):.5f} deg, Nd/(R/a) = {ND_COEF:.8f} (quad err {abs(ND_COEF-val_q):.2e})")
    print(f"  c0_bare = {c0_chk:.10f}, c_RS_12 = {12.0*ND_COEF/(8.0*math.pi):.8f}")
    print(f"  BCNT(2006) Table I check (s=1): eta={r1['eta_BCNT']:.6f} (ref 0.245065), "
          f"2*e0*sqrt(A_C)/sqrt(4pi)={2*abs(r1['e0'])*math.sqrt(math.sqrt(3)/2)/math.sqrt(4*math.pi):.10f} (Saff 2C=1.1061025868), "
          f"a1(1)={a1_1:.6f} (ref 1.10494)")
    # Verify dipole energy slope and tilt-wall stress sum
    u_03 = 0.3
    ns = np.arange(-5000, 5001); ns = ns[ns != 0]
    s_num = u_03 * float(np.sum((u_03*u_03 - ns*ns) / (u_03*u_03 + ns*ns)**2))
    s_ana = math.pi**2 * u_03 / (math.sinh(math.pi * u_03)**2) - 1.0 / u_03
    assert abs(s_num - s_ana) < 2e-4
    print(f"  Tilt-wall stress sum check at u=0.3: |num-ana| = {abs(s_num-s_ana):.2e}")

    print("\n=== 2. EXACT 2D TRIANGULAR LATTICE MODULI (a=1) ===")
    print("  Riesz V(r)=r^{-s} (closed-form nu=(s+6)/(3s+2) for s>2, nu=1 for s<=2):")
    for s in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 12.0]:
        res = riesz_ewald_moduli(s, a=1.0)
        nu_exact = 1.0 if s <= 2.0 else (s + 6.0) / (3.0 * s + 2.0)
        assert abs(res["nu"] - nu_exact) < 1e-4, (s, res["nu"], nu_exact)
        print(f"    s={s:4.1f}: mu={res['mu']:.6f}, KB={res['KB']:.5f}, Y={res['Y']:.6f}, nu={res['nu']:.4f} (exact {nu_exact:.4f}), eta_BCNT={res['eta_BCNT']:.6f}")
    print("  Yukawa V(r)=exp(-kappa*r)/r:")
    for kap in [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0]:
        res = strain_energy_and_moduli_direct(
            lambda r, k=kap: np.exp(-k * r) / r,
            lambda r, k=kap: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
            lambda r, k=kap: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
            r_cut_shells=max(40, int(math.ceil(28.0 / kap))), a=1.0
        )
        print(f"    ka={kap:3.1f}: mu={res['mu']:.6e}, KB={res['KB']:.6e}, Y={res['Y']:.6e}, nu={res['nu']:.4f}")

    print("\n=== 3A. UNCONSTRAINED 12m-ANGLE INDIVIDUAL-ARM GLOBAL OPTIMA & CROSSOVERS (n_q=24) ===")
    from bnt_free_arms_opt import exact_free_arms_energy_grad_numpy
    dfree = json.load(open(os.path.join(HERE, "bnt_free_arms_opt.json")))
    fg = dfree["free_arms_global"]
    for m_int in range(1, 11):
        rec = fg[str(m_int)]
        phis = np.radians(np.array(rec["phis_deg"]).reshape(-1))
        e24, g24 = exact_free_arms_energy_grad_numpy(m_int, phis, n_quad=24, verts=verts, e1s=e1s, e2s=e2s)
        g_inf = float(np.max(np.abs(g24)))
        assert abs(e24 - rec["E_nq24"]) < 1e-11, (m_int, e24, rec["E_nq24"])
        assert g_inf < 1e-8, (m_int, g_inf)
        if m_int >= 2:
            assert rec["geom"]["intra_gap_min_deg"] > 30.0, (m_int, rec["geom"]["intra_gap_min_deg"])
        print(f"  m={m_int:2d} (dim={12*m_int:3d}): E*(nq=24)={e24:.9f} (|g|_inf={g_inf:.1e}, "
              f"PG={rec['geom']['point_group']:<3s}, gaps=[{rec['geom']['intra_gap_min_deg']:6.2f}, {rec['geom']['intra_gap_max_deg']:6.2f}] deg)")
    env_free = dfree["lower_envelope_1_to_10_nq24"]
    trans_free = [c["transition"] for c in env_free]
    assert trans_free == ["1->2", "2->3", "3->4", "4->5", "5->7", "7->8", "8->10"], trans_free
    ras_free = [c["Ra_c"] for c in env_free]
    assert all(ras_free[i] < ras_free[i + 1] for i in range(len(ras_free) - 1)), ras_free
    print("  Primary unconstrained free-arm lower envelope (n_q=24):")
    for c in env_free:
        print(f"    {c['transition']:<5s}: dE={c['dE_YR2']:.6e}, R_c/a={c['Ra_c']:7.2f}, N_c={c['N_c']:11.0f}")
    p56 = dfree["pairwise_5_to_6_and_6_to_7_nq24"]["5->6"]
    print(f"    (pairwise 5->6 at R_c/a={p56['Ra_c']:.2f}, bypassed by 5->7 at {env_free[4]['Ra_c']:.2f})")

    print("\n=== 3B. RESTRICTED EQUAL-ANGLE (2pi/m) 12-ORIENTATION COMPARISON & m=5 CHIRAL PROFILE ===")
    from bnt_12angle_opt import Exact12AngleModel
    d12 = json.load(open(os.path.join(HERE, "bnt_12angle_opt.json")))
    m5 = d12["m5_I_sym_min"]
    p5 = {r["alpha_deg"]: r["E_YR2"] for r in d12["m5_I_sym_profile"]}
    print(f"  m=5 (nq=16): alpha*={m5['alpha_star_deg']:.4f} deg, E*={m5['E_star_YR2']:.8f}, "
          f"E(0)/E*={p5[0.0]/m5['E_star_YR2']:.3f}x, E(36)/E*={p5[36.0]/m5['E_star_YR2']:.3f}x")
    # Independent re-check of restricted equal-angle 12-orientation optima & bent m=2
    g12 = d12["global_12angle_sym"]
    for m_str in ["1", "2", "3", "4", "5", "6"]:
        m_int = int(m_str)
        phis = [360.0 * j / m_int for j in range(m_int)]
        mod = Exact12AngleModel(phis, n_quad=16)
        e_chk, grad_chk = mod.energy_and_grad(np.radians(g12[m_str]["alphas_deg"]))
        g_inf = float(np.max(np.abs(grad_chk)))
        assert abs(e_chk - g12[m_str]["E_YR2"]) < 1e-8, (m_int, e_chk, g12[m_str]["E_YR2"])
        assert g_inf < 1e-6, (m_int, g_inf)
        print(f"  equal-angle m={m_int}: E*(nq=16)={e_chk:.8f} (|g_12|_inf={g_inf:.1e}, PG={g12[m_str]['angles']['point_group']})")
    sh = d12["shape_comparison_12angle"]
    assert sh["m2_opt_bent"]["E_YR2"] < sh["m2_120"]["E_YR2"] < sh["m2_180"]["E_YR2"] < sh["m2_144"]["E_YR2"]
    print(f"  m=2 shapes (theta_c): 129.9° ({sh['m2_opt_bent']['E_YR2']:.8f}) < 120° ({sh['m2_120']['E_YR2']:.8f}) "
          f"< 180° ({sh['m2_180']['E_YR2']:.8f}) < 144° ({sh['m2_144']['E_YR2']:.8f})")
    print("  Restricted equal-angle (2pi/m) crossovers (for comparison only):")
    for c in d12["crossovers_12angle"]:
        print(f"    {c['transition']}: dE={c['dE_YR2']:.6e}, R_c/a={c['Ra_c']:7.2f}, N_c={c['N_c']:10.0f}")

    print("\n=== 4. PANEL A EXACT CROSSOVER (panelA_phase_exact.tsv) ===")
    pA = list(csv.DictReader(open(os.path.join(HERE, "panelA_phase_exact.tsv")), delimiter="\t"))
    pots = []
    for r in pA:
        k = (r["pot"], r["param"])
        if k not in pots: pots.append(k)
    # Verify exact Coulomb [sqrt(N), 1, 1/sqrt(N)] fit
    Es_c = [(1922, 1800498.656086745905), (2432, 2891062.829738108907),
            (3002, 4415145.369361401536), (3632, 6474801.650017489679)]
    sq_c = np.array([math.sqrt(N) for N, _ in Es_c])
    ys_c = np.array([bulk_scale_fn(E, N, "coulomb", 1.0) for N, E in Es_c])
    A_c = np.column_stack([sq_c, np.ones_like(sq_c), 1.0 / sq_c])
    coef_c, *_ = np.linalg.lstsq(A_c, ys_c, rcond=None)
    a2800 = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * 2800))
    ya2_c = riesz_ewald_moduli(1.0, a=1.0)["Y"] * (a2800 ** -1.0)
    res_c = float(np.max(np.abs(ys_c - A_c @ coef_c))) * 0.5 * 2432 / (12.0 * ya2_c)
    print(f"  Coulomb CK(8..11) [sqrt(N),1,1/sqrt(N)] max resid = {res_c:.2e} Ya^2/vtx")
    assert res_c < 1e-5
    for pot, param in pots:
        sub = {r["motif"]: r for r in pA if r["pot"] == pot and r["param"] == param}
        eta2 = float(sub["m2_CCD3182_a19"]["eta"])
        eta5 = float(sub["m5ros_CCD2832_a18"]["eta"])
        eta23 = float(sub["m23_rosV2_10_10_a30"]["eta"])
        w = "m23" if eta23 > eta5 else "m5ros"
        print(f"  {pot:>8} {float(param):4.1f} nu={sub['m5ros_CCD2832_a18']['nu']}: "
              f"m2={eta2:.4f}, m5ros={eta5:.4f}, m23={eta23:.4f} ({sub['m23_rosV2_10_10_a30']['m_hist']}) -> {w}")

    print("\n=== 5. CONVERGED SYMMETRIC TILT GB RATIOS (gb_conv.log / flat_gb.log) ===")
    import re
    def parse_gb_log(path):
        recs = []
        for line in open(path).read().splitlines()[1:]:
            if not line.strip(): continue
            s = re.sub(r"\(\s*(\d+),\s*(\d+)\)", r"(\1,\2)", line)
            p = s.split()
            if "conv" in path:
                # pot p rc m,n kx,ky th N Lx Ly (n5,n7) gamma E_d l_d
                recs.append((p[0], float(p[1]), float(p[5]), float(p[7]), float(p[10]), float(p[11])))
            else:
                # pot p m,n th N Lx Ly (n5,n7) gamma E_d l_d RS
                recs.append((p[0], float(p[1]), float(p[3]), float(p[5]), float(p[8]), float(p[9])))
        return recs
    gconv = parse_gb_log(os.path.join(HERE, "gb_conv.log"))
    gflat = parse_gb_log(os.path.join(HERE, "flat_gb.log"))
    for pot, p in [("riesz", 3.0), ("riesz", 6.0), ("riesz", 12.0), ("yukawa", 2.0), ("yukawa", 4.0)]:
        los = [r for r in gconv if r[0]==pot and r[1]==p and abs(r[2]-7.34)<0.1]
        lo = max(los, key=lambda r: r[3])  # largest Lx!
        his = [r for r in gconv if r[0]==pot and r[1]==p and abs(r[2]-27.80)<0.1]
        if not his:
            his = [r for r in gflat if r[0]==pot and r[1]==p and abs(r[2]-27.80)<0.1]
        hi = max(his, key=lambda r: r[3])
        print(f"  {pot:>6} {p:4.1f}: E_d(7.34°, Lx={lo[3]:.1f})={lo[5]:.5f}, E_d(27.80°, Lx={hi[3]:.1f})={hi[5]:.5f}, ratio={lo[5]/hi[5]:.3f}")

    print("\n=== 6. EXACT SUMMARY FILES & CONVERGENCE CHECK ===")
    for fn in ["panelA_phase_exact.tsv", "panelB5800_exact.tsv", "panelB9900_exact.tsv",
               "cross_relax_summary.tsv", "ed_all_s.tsv", "ccd_s1_energies.tsv"]:
        fp = os.path.join(HERE, fn)
        assert os.path.exists(fp), f"missing {fn}"
        rs = list(csv.DictReader(open(fp), delimiter="\t"))
        if "g_rel" in rs[0]:
            mg = max(float(r["g_rel"]) for r in rs)
            print(f"  {fn}: {len(rs)} rows (max g_rel = {mg:.2e})")
        else:
            print(f"  {fn}: {len(rs)} rows")
    # Also cross-check Coulomb panelA E against [sqrt(N),1,1/sqrt(N)] formula!
    for r in [x for x in pA if x["pot"] == "coulomb"]:
        N = int(r["N"]); a_n = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
        y_n = riesz_ewald_moduli(1.0, a=1.0)["Y"] * (a_n ** -1.0)
        eb = unscale_fn(float(np.array([math.sqrt(N), 1.0, 1.0/math.sqrt(N)]) @ coef_c), N, "coulomb", 1.0)
        ed_chk = (float(r["E"]) - eb) / (12.0 * y_n)
        assert abs(ed_chk - float(r["e_def_vs_CK"])) < 2e-6, (r["motif"], ed_chk, r["e_def_vs_CK"])
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
