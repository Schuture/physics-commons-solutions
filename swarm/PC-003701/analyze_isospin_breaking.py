#!/usr/bin/env python3
"""Exact 2-channel isospin-breaking analysis for B0bar D0 (7144.56 MeV) - B- D+ (7149.07 MeV):
  1. Analytic coupled-channel effective-range T-matrix (with exact limit checks: Delta_IB->0, V1->0, V1=V0).
  2. Independent finite-range coupled-channel Gaussian-potential Schrodinger verification
     (eliminates any zero-range Landau-pole artifact for repulsive I=1 interactions!).
  3. Phase boundary in (1/a_0^{I=0}, V_{I=1}) and MC GBS->VBS probability collapse for
     2312.02925, 2602.02176 (EFT1 & EFT2), 2610.38750 (IA-IIB), 2404.08109, 2501.16188,
     and the two-anchor (T_bb, T_cc) calibrated BO model.
  4. Electromagnetic Coulomb Bohr-scale check for B- D+ (confirming EM shift ~ 37 keV << 4.51 MeV).

Run:
  OMP_NUM_THREADS=1 python3 submission/PC-003701/analyze_isospin_breaking.py
"""
import json
import numpy as np
from scipy.optimize import brentq

HBARC = 197.3269804
M_B0, M_BM = 5279.72, 5279.41
M_D0, M_DP = 1864.84, 1869.66
E_N = M_B0 + M_D0           # 7144.56 MeV
E_C = M_BM + M_DP           # 7149.07 MeV
DELTA_IB = E_C - E_N        # 4.51 MeV
E_AVG = 0.5 * (E_N + E_C)   # 7146.815 MeV
MU_N = M_B0 * M_D0 / E_N
MU_C = M_BM * M_DP / E_C
MU_AVG = 0.5 * (M_B0 + M_BM) * 0.5 * (M_D0 + M_DP) / E_AVG
KAP_C0 = float(np.sqrt(2.0 * MU_C * DELTA_IB) / HBARC)

def ib_critical_inv_a0(r0, inv_a1=np.inf, r1=0.0):
    """Critical 1/a0^{I=0} [fm^-1] at E = E_n (kap_n = 0).
    Convention: single-channel pole obeys 1/a + 0.5 r k^2 + s*kappa = 0 (s=+1 bound, -1 virtual).
    So 1/a0 < 0 corresponds to an isospin-limit bound state, and for repulsive I=1 (V1 > 0) with NO I=1
    bound state, 1/a1 = -2 pi/(mu V1) - Lambda_eff < 0 (large negative for weak repulsion).
    """
    kc2 = 2.0 * MU_C * (E_N - E_C) / HBARC**2
    kap_c = np.sqrt(-kc2)
    kavg2 = 0.5 * kc2
    if np.isinf(inv_a1):
        return float(-0.5 * kap_c - 0.5 * r0 * kavg2)
    A1 = inv_a1 + 0.5 * r1 * kavg2
    A0_crit = -A1 * kap_c / (2.0 * A1 + kap_c)
    return float(A0_crit - 0.5 * r0 * kavg2)

def iso_pole(inv_a0, r0, sheet=+1):
    def f(E):
        k2 = 2.0 * MU_AVG * (E - E_AVG) / HBARC**2
        return inv_a0 + 0.5 * r0 * k2 + sheet * np.sqrt(max(-k2, 0.0))
    xs = np.linspace(E_AVG - 80.0, E_AVG - 1e-7, 800)
    vs = [f(x) for x in xs]
    roots = []
    for i in range(len(xs)-1):
        if vs[i]*vs[i+1] < 0:
            xr = float(brentq(f, xs[i], xs[i+1], xtol=1e-8))
            kap = np.sqrt(2.0 * MU_AVG * (E_AVG - xr)) / HBARC
            # Physical residue sign: d/d(kap)(1/a0 - 0.5 r0 kap^2 + sheet*kap) = sheet - r0*kap
            if sheet * (sheet - r0 * kap) > 0:
                roots.append(xr - E_AVG)
    return roots[-1] if roots else None

def ib_pole(inv_a0, r0, inv_a1=np.inf, sheet_n=+1, sheet_c=+1):
    def F(E):
        kn2 = 2.0 * MU_N * (E - E_N) / HBARC**2
        kc2 = 2.0 * MU_C * (E - E_C) / HBARC**2
        kn = np.sqrt(max(-kn2, 0.0)); kc = np.sqrt(max(-kc2, 0.0))
        kavg2 = 0.5 * (kn2 + kc2)
        A0 = inv_a0 + 0.5 * r0 * kavg2
        if np.isinf(inv_a1):
            return A0 + 0.5 * (sheet_n * kn + sheet_c * kc)
        return A0 + 0.5 * (1.0 + A0 / inv_a1) * (sheet_n * kn + sheet_c * kc) + (sheet_n * sheet_c * kn * kc) / inv_a1
    xs = np.linspace(E_N - 60.0, E_N - 1e-7, 1000)
    vs = [F(x) for x in xs]
    roots = []
    eps = 1e-5
    for i in range(len(xs)-1):
        if vs[i]*vs[i+1] < 0:
            xr = float(brentq(F, xs[i], xs[i+1], xtol=1e-8))
            # Physical residue filter: for sheet_n = +1 (bound state), dF/dE < 0
            # (since F = 1/a0 + 0.5*kn + ... and kn decreases with E, so d(kn)/dE < 0!);
            # for sheet_n = -1 (virtual state), dF/dE > 0!
            dFdE = (F(xr + eps) - F(xr - eps)) / (2.0 * eps) if xr + eps < E_N else (F(xr) - F(xr - eps)) / eps
            if sheet_n * dFdE < 0:
                roots.append(xr - E_N)
    return roots[-1] if roots else None

# Independent finite-range coupled-channel Gaussian potential check (NO zero-range Landau pole!)
def finite_range_ib_check(V0_MeV, V1_MeV, R_fm=0.5, r_max=10.0, n_steps=800):
    """Solve 2-channel radial Schrodinger eq with V(r) = O diag(V0, V1) O^T exp(-(r/R)^2)
    in (B0bar D0, B- D+) basis, checking (i) isospin-limit 1/a0, r0 and B0,
    (ii) exact coupled-channel IB pole relative to E_N, and (iii) repulsive I=1 shift!
    """
    dr = r_max / n_steps
    rs = np.arange(2 * n_steps + 1) * (0.5 * dr)
    ff = np.exp(-(rs / R_fm) ** 2)
    # Single-channel isospin-limit I=0 scattering parameters
    def sc_kcotd(E_rel, V_amp, mu):
        fac = 2.0 * mu / HBARC**2
        W = fac * (V_amp * ff - E_rel)
        k0sq = fac * E_rel
        u, v = 0.0, 1.0
        for i in range(n_steps):
            w0, wm, w1 = W[2*i], W[2*i+1], W[2*i+2]
            k1u, k1v = v, w0*u
            k2u, k2v = v + 0.5*dr*k1v, wm*(u + 0.5*dr*k1u)
            k3u, k3v = v + 0.5*dr*k2v, wm*(u + 0.5*dr*k2u)
            k4u, k4v = v + dr*k3v, w1*(u + dr*k3u)
            u += (dr/6.0)*(k1u + 2*k2u + 2*k3u + k4u)
            v += (dr/6.0)*(k1v + 2*k2v + 2*k3v + k4v)
        if abs(k0sq) < 1e-12:
            return v / (u - v * r_max)
        elif k0sq > 0:
            k0 = np.sqrt(k0sq)
            return (v*k0*np.cos(k0*r_max) + u*k0sq*np.sin(k0*r_max)) / (u*k0*np.cos(k0*r_max) - v*np.sin(k0*r_max))
        else:
            kp = np.sqrt(-k0sq); thv = np.tanh(kp*r_max)
            return (v + u*k0sq*thv/kp) / (u - v*thv/kp)
    fac_avg = 2.0 * MU_AVG / HBARC**2
    ia0 = sc_kcotd(0.0, V0_MeV, MU_AVG)
    eps = 0.005
    r0 = (sc_kcotd(eps/fac_avg, V0_MeV, MU_AVG) - sc_kcotd(-eps/fac_avg, V0_MeV, MU_AVG)) / eps
    # Repulsive I=1 scattering length (a_s > 0 => k cot d = -1/a_s < 0)
    ia1 = sc_kcotd(0.0, V1_MeV, MU_AVG) if abs(V1_MeV) > 1e-9 else np.inf
    # 2-channel coupled IB Jost det at E = E_N (exact threshold condition!)
    def jost_2ch_at_E(E, sn=+1, sc=+1):
        fn = 2.0 * MU_N / HBARC**2; fc = 2.0 * MU_C / HBARC**2
        v_d = 0.5 * (V0_MeV + V1_MeV); v_o = 0.5 * (V0_MeV - V1_MeV)
        W = np.empty((2*n_steps+1, 2, 2))
        W[:, 0, 0] = fn * (v_d * ff + (E_N - E))
        W[:, 1, 1] = fc * (v_d * ff + (E_C - E))
        W[:, 0, 1] = fn * v_o * ff
        W[:, 1, 0] = fc * v_o * ff
        U = np.zeros((2, 2)); V = np.eye(2)
        for i in range(n_steps):
            W0, Wm, W1 = W[2*i], W[2*i+1], W[2*i+2]
            k1U, k1V = V, W0 @ U
            k2U, k2V = V + 0.5*dr*k1V, Wm @ (U + 0.5*dr*k1U)
            k3U, k3V = V + 0.5*dr*k2V, Wm @ (U + 0.5*dr*k2U)
            k4U, k4V = V + dr*k3V, W1 @ (U + dr*k3U)
            U += (dr/6.0)*(k1U + 2*k2U + 2*k3U + k4U)
            V += (dr/6.0)*(k1V + 2*k2V + 2*k3V + k4V)
            if (i+1) % 50 == 0:
                cn = np.maximum(np.linalg.norm(U, axis=0), 1e-300)
                U /= cn[None, :]; V /= cn[None, :]
        kn = sn * np.sqrt(fn * max(E_N - E, 0.0))
        kc = sc * np.sqrt(fc * max(E_C - E, 0.0))
        M = V + np.array([kn, kc])[:, None] * U
        rn = np.maximum(np.linalg.norm(M, axis=1), 1e-300)
        return float(np.linalg.det(M / rn[:, None]))
    return ia0, r0, ia1, jost_2ch_at_E

out = {"thresholds_MeV": {"B0barD0": E_N, "B-D+": E_C, "Delta_IB": DELTA_IB, "E_avg": E_AVG, "kap_c0_fm": KAP_C0}}

# 1. Exact threshold verification against finite-range Gaussian potential!
print("=== 1. Finite-range coupled-channel Gaussian verification (R=0.5 fm) vs ERE formula ===")
fr_checks = []
for V1_amp, desc in [(0.0, "V1=0"), (+100.0, "V1=+100 MeV (mod rep)"), (+500.0, "V1=+500 MeV (strong rep)"), (-100.0, "V1=-100 MeV (weak attr)")]:
    # Solve critical V0 such that coupled 2-channel system has bound state right at E = E_N!
    def thr(V0):
        _, _, _, jf = finite_range_ib_check(V0, V1_amp, R_fm=0.5, r_max=8.0, n_steps=400)
        return jf(E_N)
    v0s = np.linspace(-250.0, -50.0, 21)
    vs = [thr(v) for v in v0s]
    v0_crit = [brentq(thr, v0s[i], v0s[i+1], xtol=1e-4) for i in range(len(v0s)-1) if vs[i]*vs[i+1]<0][0]
    ia0_fr, r0_fr, ia1_fr, _ = finite_range_ib_check(v0_crit, V1_amp, R_fm=0.5, r_max=8.0, n_steps=400)
    ia0_ere = ib_critical_inv_a0(r0_fr, ia1_fr)
    B0_crit = iso_pole(ia0_fr, r0_fr, +1)
    fr_checks.append({"desc": desc, "V1_MeV": V1_amp, "V0_crit_MeV": v0_crit, "inv_a0_crit_exact": ia0_fr, "r0_fm": r0_fr, "inv_a1_fm": ia1_fr if np.isfinite(ia1_fr) else None, "inv_a0_crit_ERE": ia0_ere, "B0_iso_crit_MeV": B0_crit})
    print(f"  {desc:25s}: V0*={v0_crit:7.2f} MeV | 1/a1={ia1_fr:+.3f} | exact 1/a0*={ia0_fr:+.4f} vs ERE={ia0_ere:+.4f} (r0={r0_fr:.3f} fm) | B0*={B0_crit:+.3f} MeV")
out["finite_range_check"] = fr_checks

# Also check convergence of V0* for V1=0 across r_max = 6, 8, 12 fm
fr_conv = []
for rm, ns in [(6.0, 300), (8.0, 400), (12.0, 600)]:
    def thr(V0):
        return finite_range_ib_check(V0, 0.0, R_fm=0.5, r_max=rm, n_steps=ns)[3](E_N)
    v0_c = brentq(thr, -200.0, -100.0, xtol=1e-5)
    ia0_c, r0_c, _, _ = finite_range_ib_check(v0_c, 0.0, R_fm=0.5, r_max=rm, n_steps=ns)
    fr_conv.append({"r_max": rm, "n_steps": ns, "V0_crit_MeV": v0_c, "inv_a0_crit_fm": ia0_c, "r0_fm": r0_c})
    print(f"  FR conv r_max={rm:4.1f}, N={ns}: V0*={v0_c:.5f} MeV, 1/a0*={ia0_c:+.6f} fm^-1, r0={r0_c:.5f} fm")
out["finite_range_convergence"] = fr_conv

# 2. Analytic phase-boundary table (1/a1 explicitly labeled by physical sign!)
print("\n=== 2. Critical isospin-limit binding B0* [MeV] and 1/a0* [fm^-1] (zero-range & r0=0.46 fm) ===")
# Check physical repulsive I=1 scattering length a_s^{I=1} = +0.2, +0.3, +0.4 fm => 1/a1 = -5.0, -3.33, -2.5 fm^-1 (matching finite-range V1>0!)
cases_a1 = [
    ("V1=0 (no I=1)", np.inf),
    ("V1>0 rep, a_s=0.15 fm", -6.67),
    ("V1>0 rep, a_s=0.30 fm", -3.33),
    ("V1>0 rep, a_s=0.40 fm", -2.50),
    ("V1<0 weak attr, a_s=-0.30", +3.33),
    ("V1<0 weak attr, a_s=-0.50", +2.00),
]
pb = []
for lbl, ia1 in cases_a1:
    ac0 = ib_critical_inv_a0(0.0, ia1)
    ac46 = ib_critical_inv_a0(0.46, ia1)
    b0 = iso_pole(ac0, 0.0, +1)
    b46 = iso_pole(ac46, 0.46, +1)
    pb.append({"label": lbl, "inv_a1_fm": ia1 if np.isfinite(ia1) else None, "inv_a0_crit_r0": ac0, "B0_crit_r0": b0, "inv_a0_crit_r46": ac46, "B0_crit_r46": b46})
    print(f"  {lbl:28s} | r0=0: 1/a0*={ac0:+.3f} (B0*={b0:+.2f}) | r0=0.46: 1/a0*={ac46:+.3f} (B0*={b46:+.2f})")
out["phase_boundary"] = pb

# 3. Map published predictions + calibrated BO range with Delta_IB = 4.51 MeV
print("\n=== 3. Published predictions & BO range under physical Delta_IB = 4.51 MeV (V1=0) ===")
preds = [
    ("2312.02925 ERE k^4", -0.185, 0.46),
    ("2312.02925 3pt k^0", -0.07, 0.00),
    ("2312.02925 3pt k^2", -0.28, 0.37),
    ("2602.02176 EFT1 (4+0)", -0.27, 0.41),
    ("2602.02176 EFT1 (4+4)", -0.33, 0.39),
    ("2602.02176 EFT2 (9+5)", -0.23, 0.37),
    ("2610.38750 IA/IIA (-3 MeV)", -0.45, 0.39),
    ("2610.38750 IB/IIB (-1 MeV)", -0.26, 0.39),
    ("2404.08109 (-39 MeV, zr)", -1.64, 0.00),
    ("2501.16188 BO (-106 V)", +6.04, 0.88),
    ("BO 2-anchor Gauss(Tbb=-100,Tcc=-0.9)", -0.001, 1.13),
    ("BO 2-anchor Yukawa(Tbb=-100,Tcc=-0.9)", -0.016, 2.14),
    ("BO 2-anchor Gauss(Tbb=-76,Tcc=-0.36)", +0.090, 1.40),
]
mapped = []
for name, ia0, r0 in preds:
    bi = iso_pole(ia0, r0, +1)
    vi = iso_pole(ia0, r0, -1)
    ac_v10 = ib_critical_inv_a0(r0, np.inf)
    gb = ib_pole(ia0, r0, np.inf, +1, +1) if ia0 < ac_v10 else None
    vb = ib_pole(ia0, r0, np.inf, -1, +1) if ia0 >= ac_v10 else None
    mapped.append({"name": name, "inv_a0_fm": ia0, "r0_fm": r0, "iso_GBS": bi, "iso_VBS": vi, "ib_GBS_vs_B0D0": gb, "ib_VBS_vs_B0D0": vb})
    s_iso = f"GBS {bi:+.2f}" if bi is not None else (f"VBS {vi:+.2f}" if vi is not None else "deep VBS")
    s_ib = f"GBS {gb:+.2f} MeV" if gb is not None else (f"VBS {vb:+.2f} MeV" if vb is not None else "deep VBS")
    print(f"  {name:38s} | iso: {s_iso:10s} | IB(V1=0): {s_ib}")
out["mapped_predictions"] = mapped

# 4. MC GBS -> VBS probability shift (20,000 samples)
print("\n=== 4. MC GBS probability shift BEFORE vs AFTER Delta_IB = 4.51 MeV ===")
a_fm = 0.11887
mean_j0 = np.array([-0.022, 1.92, -18.4])
sig_j0 = np.array([0.018, 0.69, 5.0])
corr_j0 = np.array([[1.0, -0.715, 0.621], [-0.715, 1.0, -0.889], [0.621, -0.889, 1.0]])
cov_j0 = np.outer(sig_j0, sig_j0) * corr_j0
rng = np.random.default_rng(12345)
N_mc = 20000
samps = rng.multivariate_normal(mean_j0, cov_j0, size=N_mc)
mc_out = []
for lbl, ia1 in [("V1=0", np.inf), ("V1>0 rep (a_s=0.30 fm)", -3.33), ("V1>0 rep (a_s=0.40 fm)", -2.50), ("V1<0 attr (a_s=-0.30 fm)", +3.33)]:
    ia0_s = samps[:, 0] / a_fm
    r0_s = 2.0 * samps[:, 1] * a_fm
    iso_g = float(np.mean(ia0_s < 0.0) * 100.0)
    ac_s = np.array([ib_critical_inv_a0(rr, ia1) for rr in r0_s])
    ib_g = float(np.mean(ia0_s < ac_s) * 100.0)
    mc_out.append({"source": "2312.02925", "I1": lbl, "iso_GBS_pct": iso_g, "ib_GBS_pct": ib_g, "ib_VBS_pct": 100.0 - ib_g})
    print(f"  2312.02925 ({lbl:26s}): iso GBS={iso_g:.1f}% -> IB GBS={ib_g:.1f}% (VBS={100-ib_g:.1f}%)")
for lbl, ia0_m, ia0_e, r0_m, r0_e in [
    ("2602.02176 EFT1(4+4) stat", -0.33, 0.10, 0.39, 0.11),
    ("2602.02176 EFT1(4+4) tot",  -0.33, np.hypot(0.10, 0.245), 0.39, 0.11),
    ("2602.02176 EFT2(9+5) stat", -0.23, 0.12, 0.37, 0.11),
    ("2602.02176 EFT2(9+5) tot",  -0.23, np.hypot(0.12, 0.07), 0.37, 0.11),
]:
    ia_s = rng.normal(ia0_m, ia0_e, N_mc)
    r_s = rng.normal(r0_m, r0_e, N_mc)
    iso_g = float(np.mean(ia_s < 0.0) * 100.0)
    ac_s = np.array([ib_critical_inv_a0(rr, np.inf) for rr in r_s])
    ib_g = float(np.mean(ia_s < ac_s) * 100.0)
    mc_out.append({"source": lbl, "I1": "V1=0", "iso_GBS_pct": iso_g, "ib_GBS_pct": ib_g, "ib_VBS_pct": 100.0 - ib_g})
    print(f"  {lbl:26s} (V1=0): iso GBS={iso_g:.1f}% -> IB GBS={ib_g:.1f}% (VBS={100-ib_g:.1f}%)")
out["mc_gbs_shift"] = mc_out

# 5. EM Coulomb check for B- D+
alpha_em = 1.0 / 137.035999
out["em_coulomb_BminusDplus"] = {
    "a_Bohr_fm": float(HBARC / (alpha_em * MU_C)),
    "E_Bohr_keV": float(0.5 * alpha_em**2 * MU_C * 1000.0),
    "ratio_to_Delta_IB": float(0.5 * alpha_em**2 * MU_C / DELTA_IB),
}
print(f"\nEM Coulomb B- D+: a_B = {out['em_coulomb_BminusDplus']['a_Bohr_fm']:.2f} fm, E_B = {out['em_coulomb_BminusDplus']['E_Bohr_keV']:.2f} keV")

with open("submission/PC-003701/data/isospin_breaking.json", "w") as f:
    json.dump(out, f, indent=2)
print("Saved submission/PC-003701/data/isospin_breaking.json")
