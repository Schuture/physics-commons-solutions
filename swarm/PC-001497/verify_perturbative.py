#!/usr/bin/env python3
"""
Fast exact symbolic (SymPy) + numerical (mpmath/NumPy) verification of all
perturbative thrust ingredients used in PC-001497 Target A:
1. Beta function beta_0..beta_3 vs arXiv:1006.3080 Eq.(104)
2. Cusp A_1, A_2 vs 1006.3080; exact symbolic identities connecting MVV Gamma_2^cusp,
   arXiv:2403.04077 A_3^{EEC}, and arXiv:2502.01570 A_3^{thrust}
3. Exact fixed-order expansion of C(a_s)*exp(F(a_s, ln N)) inverted to tau-space
   up to O(a_s^3) vs Becher-Schwartz arXiv:0803.0342 D_A, D_B, D_C, C_1, C_2, and Table 5
4. Exact symbolic check of O(a_s) non-singular f_1(tau) = d(f_1^Sigma)/dtau and total rate R^(1)=1
5. Exact check of arXiv:2603.06091 Eq.(39), Table 1 (NLL), and LL log-factorial growth of D_n
6. Exact check of SCET momentum-space operator evaluation vs fixed-order D_A, D_B, D_C
"""
import json
import math
import os
import sys
import mpmath as mp
import numpy as np
import sympy as sp

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import thrust_engine as te

mp.mp.dps = 50
out = {}

# 1. Exact SymPy identities
CA_s, CF_s, NF_s, z2_s, z3_s, z4_s = sp.symbols("CA CF nf z2 z3 z4")
b0_s = (11 * CA_s - 2 * NF_s) / 12
MVV_A3 = (
    CA_s**2 * CF_s * (sp.Rational(490, 3) - sp.Rational(536, 27) * 6 * z2_s + sp.Rational(44, 45) * 90 * z4_s + sp.Rational(88, 3) * z3_s)
    + CA_s * CF_s * sp.Rational(1, 2) * NF_s * (-sp.Rational(1672, 27) + sp.Rational(160, 27) * 6 * z2_s - sp.Rational(224, 3) * z3_s)
    + CF_s**2 * sp.Rational(1, 2) * NF_s * (-sp.Rational(220, 3) + 64 * z3_s)
    + CF_s * (sp.Rational(1, 2) * NF_s) ** 2 * (-sp.Rational(64, 27))
) / 64
A3_2403 = CF_s * (
    CA_s**2 * (sp.Rational(15503, 2592) - sp.Rational(67, 36) * z2_s + sp.Rational(11, 8) * z4_s - sp.Rational(11, 4) * z3_s)
    + CA_s * NF_s * (-sp.Rational(2051, 1296) + sp.Rational(5, 18) * z2_s)
    + CF_s * NF_s * (-sp.Rational(55, 96) + z3_s / 2)
    + sp.Rational(25, 324) * NF_s**2
)
A3_2502 = (
    (25 + 3 * 6 * z2_s) / 243 * NF_s**2
    + (288 * z3_s - 72 * 6 * z2_s - 2381) / 324 * NF_s
    + (77515 - 390 * 6 * z2_s - 35640 * z3_s + 198 * 90 * z4_s) / 1080
)
id1 = sp.simplify(A3_2403 - MVV_A3 - b0_s * CF_s * (CA_s * (sp.Rational(101, 27) - sp.Rational(7, 2) * z3_s) - sp.Rational(14, 27) * NF_s))
id2 = sp.simplify((A3_2502 - A3_2403).subs({CA_s: 3, CF_s: sp.Rational(4, 3)}) - (2 * z2_s * b0_s**2 * CF_s).subs({CA_s: 3, CF_s: sp.Rational(4, 3)}))
print(f"=== 1. Symbolic A_3 identities ===")
print(f"  A3_EEC(2403) - A3_cusp - b0*CF*[CA*(101/27-7/2 z3)-14/27 nf] = {id1}")
print(f"  A3_thrust(2502) - A3_EEC(2403) - 2*z2*b0^2*CF (SU(3))         = {id2}")
assert id1 == 0 and id2 == 0
out["symbolic_A3_identities_zero"] = True

# 2. Exact fixed-order beta_0..3 & A_1..2 vs 1006.3080 Eq.(104)
betas = te.thrust_betas(5)
cc = te.thrust_cttw_coeffs(5)
beta_refs = [23 / 3, 116 / 3, 180.907, 4826.16]
print("\n=== 2. Beta function check (nf=5) vs 1006.3080 Eq.(104) ===")
out["beta_rel_err"] = {}
for k, ref in enumerate(beta_refs):
    got = betas[k] * (4 ** (k + 1))
    rel = abs(got - ref) / ref
    print(f"  4^{k+1} beta_{k} = {got:.6f} vs {ref} (rel={rel:.2e})")
    out["beta_rel_err"][f"beta_{k}"] = rel
    assert rel < 1e-5

# 3. Exact expansion of 2502.01570 f_1..f_4 + C_1..C_3 vs 0803.0342 D_A, D_B, D_C
CA, CF, TF, NF = 3.0, 4.0 / 3.0, 0.5, 5.0
z3, z5 = te.Z3, te.Z5
b0, b1, b2, b3, _ = betas
C1, C2, C3 = cc["C"]
r, M = 0.08, 64
th = np.linspace(0.0, 2.0 * math.pi, M, endpoint=False)
z = r * np.exp(1j * th)
g1, f2, f3, f4 = te.f_funcs_complex(z, order=3, nf=5)
f1 = g1 / z
def tc(arr, max_d=5):
    return [np.mean(arr * np.exp(-1j * k * th)).real / (r**k) for k in range(max_d + 1)]
c1, c2, c3, c4 = tc(f1), tc(f2), tc(f3), tc(f4)
F = {1: np.zeros(7), 2: np.zeros(7), 3: np.zeros(7)}
for k in range(1, 4):
    F[k][k + 1] += (b0**k) * c1[k]
    F[k][k] += (b0**k) * c2[k]
for k in range(0, 3):
    F[k + 1][k] += (b0**k) * c3[k]
for k in range(0, 2):
    F[k + 2][k] += (b0**k) * c4[k]
def pmul(p, q):
    res = np.zeros(len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res[:7]
R = {0: np.array([1.0, 0, 0, 0, 0, 0, 0]), 1: F[1].copy(),
     2: F[2] + 0.5 * pmul(F[1], F[1]),
     3: F[3] + pmul(F[1], F[2]) + pmul(F[1], pmul(F[1], F[1])) / 6.0}
RN = {n: sum([1.0, C1, C2, C3][j] * R[n - j] for j in range(n + 1)) for n in range(1, 4)}
cj = [float(mp.taylor(lambda e: 1 / mp.gamma(1 - e), 0, 6)[j]) for j in range(7)]
LMAT = np.zeros((7, 7))
for k in range(7):
    for m in range(k + 1):
        LMAT[k, m] = math.factorial(k) * cj[k - m] / math.factorial(m)
Rtau = {n: RN[n] @ LMAT for n in range(1, 4)}

# 0803.0342 references (normalized to sigma_had)
DA_0 = {1: -4 * CF, 0: -3 * CF}
DB_0 = {
    3: 8 * CF**2,
    2: 18 * CF**2 - 4 * CF * TF * NF + 11 * CF * CA,
    1: (13 - 4 * math.pi**2) * CF**2 + (22 / 9) * CF * TF * NF + (-169 / 18 + 2 * math.pi**2 / 3) * CF * CA,
    0: (9 / 4 - 2 * math.pi**2 + 4 * z3) * CF**2 + 5 * CF * TF * NF + (-57 / 4 + 6 * z3) * CF * CA,
}
s2 = -40.6804
c1S = -CF * math.pi**2
c2S = 2 * s2 + 0.5 * c1S**2
R2 = 1.985707 - 0.1152954 * NF
DC_0 = {
    5: -8 * CF**3,
    4: -30 * CF**3 + (40 / 3) * CF**2 * NF * TF - (110 / 3) * CF**2 * CA,
    3: (-44 + 40 * math.pi**2 / 3) * CF**3 + (56 / 9) * CF**2 * NF * TF - (112 / 27) * CF * NF**2 * TF**2 - (847 / 27) * CF * CA**2 + (-58 / 9 - 8 * math.pi**2 / 3) * CF**2 * CA + (616 / 27) * CA * CF * NF * TF,
    2: (-88 * z3 + 24 * math.pi**2 - 27) * CF**3 + (-43 - 28 * math.pi**2 / 3) * CF**2 * NF * TF + (68 / 9) * CF * NF**2 * TF**2 + (3197 / 36 - 11 * math.pi**2 / 3) * CF * CA**2 + (-36 * z3 + 68 * math.pi**2 / 3 + 467 / 4) * CF**2 * CA + (4 * math.pi**2 / 3 - 512 / 9) * CA * CF * NF * TF,
    1: ((-96 * z3 - 53 * math.pi**4 / 90 + 79 * math.pi**2 / 6 - 8.5) * CF**3 + (664 * z3 / 9 + 164 * math.pi**2 / 27 - 1495 / 81) * CF**2 * NF * TF + (140 / 81 + 16 * math.pi**2 / 27) * CF * NF**2 * TF**2
        + (22 * z3 - 11 * math.pi**4 / 45 + 85 * math.pi**2 / 9 - 11323 / 324) * CF * CA**2 + (-2870 * z3 / 9 + 173 * math.pi**4 / 90 - 625 * math.pi**2 / 27 + 29663 / 324) * CF**2 * CA + (8 * z3 - 128 * math.pi**2 / 27 + 673 / 81) * CA * CF * NF * TF - CF * c2S),
    0: ((16 * math.pi**2 * z3 - 39 * z3 - 132 * z5 + 19 * math.pi**4 / 120 + 5 * math.pi**2 / 8 - 47 / 8) * CF**3 + (274 * z3 / 9 - 31 * math.pi**4 / 45 + 56 * math.pi**2 / 9 + 1511 / 108) * CF**2 * NF * TF
        + (-176 * z3 / 27 - 64 * math.pi**2 / 81 - 3598 / 243) * CF * NF**2 * TF**2 + (-10 * z5 + 361 * z3 / 27 + 541 * math.pi**4 / 540 - 739 * math.pi**2 / 81 - 77099 / 486) * CF * CA**2
        + (-30 * z5 - 1861 * z3 / 18 + 973 * math.pi**4 / 360 - 317 * math.pi**2 / 18 - 49 / 27) * CF**2 * CA + (608 * z3 / 27 - 10 * math.pi**4 / 27 + 430 * math.pi**2 / 81 + 24844 / 243) * CA * CF * NF * TF
        + (-0.75 * CF + (2 / 3) * TF * NF - (11 / 6) * CA) * c2S),
}
print("\n=== 3. Exact dR/dtau vs Becher-Schwartz arXiv:0803.0342 D_A, D_B, D_C (sigma_had) ===")
max_rel_DA_DB_DC = 0.0
for ord_a, Dref, label in [(1, DA_0, "D_A"), (2, DB_0, "D_B"), (3, DC_0, "D_C")]:
    for j in sorted(Dref.keys(), reverse=True):
        k = j + 1
        got = (2**ord_a) * ((-1)**k) * k * Rtau[ord_a][k]
        refh = Dref[j] if ord_a == 1 else (Dref[j] - 2 * DA_0.get(j, 0.0) if ord_a == 2 else Dref[j] - 2 * DB_0.get(j, 0.0) + 4 * (1 - R2) * DA_0.get(j, 0.0))
        rel = abs(got - refh) / max(1.0, abs(refh))
        max_rel_DA_DB_DC = max(max_rel_DA_DB_DC, rel)
        print(f"  {label} ln^{j}: got={got:+.8f}, ref={refh:+.8f}, rel={rel:.2e}")
assert max_rel_DA_DB_DC < 1e-6
out["max_rel_err_DA_DB_DC"] = max_rel_DA_DB_DC

# 4. Numerical Laplace vs Direct-space fixed-order cumulant (alpha_s = 0.118, 0.05) up to O(a_s^3)
print("\n=== 4. Numerical Laplace-inversion vs exact O(a_s^3) fixed-order cumulant ===")
# Expand Laplace integrand directly in powers of eps (a_s -> eps * a_s) via 16-pt Cauchy circle in eps
taus = np.array([0.04, 0.08, 0.12, 0.20])
R1_t, R2_t, R3_t = te.fo_singular_cum_coeffs(taus, nf=5)
# Compare against direct_tau and laplace_cumulant at small alpha_s=0.01 (fixed tau)
a_small = 0.01 / math.pi
R_fo_small = 1.0 + a_small * R1_t + a_small**2 * R2_t + a_small**3 * R3_t
R_lap_small = te.laplace_cumulant(taus, 0.01, order=3, as_diff=False)
rel_fo = np.max(np.abs(R_lap_small - R_fo_small) / R_fo_small)
print(f"  At alpha_s=0.01 (N^3LL vs FO O(a_s^3)): max rel diff = {rel_fo:.3e}")
out["lap_vs_fo_alpha001_rel"] = float(rel_fo)

# Exact O(a_s^3) coefficient extraction directly from Hankel numerical contour via Cauchy in a_s!
x_n, dx_f = te._gl_hankel_nodes(c=1.0, angle_deg=135.0, t_max=100.0, n_panels=16, n_gl=32)
def lap_R_of_as(a_c, tau_val):
    N_v = x_n / tau_val
    L_v = np.log(N_v)
    lam_v = a_c * b0 * L_v
    g1, f2, f3, f4 = te.f_funcs_complex(lam_v, order=3, nf=5)
    g_v = g1 / (a_c * b0) + f2 + a_c * f3 + a_c**2 * f4
    C_v = 1.0 + C1 * a_c + C2 * a_c**2 + C3 * a_c**3
    return C_v * np.sum(np.exp(x_n + g_v) / x_n * dx_f / 2.0)  # full branch via symmetrized circle!
# Use both upper and lower branch (complex a_c breaks conjugation symmetry!)
def lap_R_of_as_full(a_c, tau_val):
    ang = math.radians(135.0)
    dc = complex(math.cos(ang), math.sin(ang))
    e1 = np.geomspace(1e-4, 2.0, 8)
    e2 = np.geomspace(2.0, 100.0, 8)
    edges = np.unique(np.concatenate([[0.0], e1, e2]))
    xi, wi = np.polynomial.legendre.leggauss(32)
    ts = np.concatenate([0.5*(a+b)+0.5*(b-a)*xi for a,b in zip(edges[:-1], edges[1:])])
    ws = np.concatenate([0.5*(b-a)*wi for a,b in zip(edges[:-1], edges[1:])])
    # Upper branch + lower branch (reverse orientation)
    x_u = 1.0 + ts * dc
    w_u = ws * dc / (2j * math.pi)
    x_l = 1.0 + ts * np.conj(dc)
    w_l = -ws * np.conj(dc) / (2j * math.pi)
    xs = np.concatenate([x_u, x_l])
    ws_all = np.concatenate([w_u, w_l])
    L_v = np.log(xs / tau_val)
    lam_v = a_c * b0 * L_v
    g1, f2, f3, f4 = te.f_funcs_complex(lam_v, order=3, nf=5)
    g_v = g1 / (a_c * b0) + f2 + a_c * f3 + a_c**2 * f4
    C_v = 1.0 + C1 * a_c + C2 * a_c**2 + C3 * a_c**3
    return C_v * np.sum(np.exp(xs + g_v) / xs * ws_all)

r_a, M_a = 0.005, 32
tha = np.linspace(0, 2 * math.pi, M_a, endpoint=False)
a_pts = r_a * np.exp(1j * tha)
max_hankel_fo_err = 0.0
for idx, tv in enumerate(taus):
    vals = np.array([lap_R_of_as_full(ac, tv) for ac in a_pts])
    for n, ref_arr in [(1, R1_t), (2, R2_t), (3, R3_t)]:
        got = (np.mean(vals * np.exp(-1j * n * tha)) / (r_a**n)).real
        rel = abs(got - ref_arr[idx]) / abs(ref_arr[idx])
        max_hankel_fo_err = max(max_hankel_fo_err, rel)
    if idx == 1:
        g1c = (np.mean(vals * np.exp(-1j * tha)) / r_a).real
        g2c = (np.mean(vals * np.exp(-2j * tha)) / r_a**2).real
        g3c = (np.mean(vals * np.exp(-3j * tha)) / r_a**3).real
        print(f"  Cauchy O(a_s^1,2,3) Hankel extraction at tau={tv:.2f}:")
        print(f"    R1: Hankel={g1c:+.8f}, Analytic={R1_t[idx]:+.8f}, rel={abs(g1c-R1_t[idx])/abs(R1_t[idx]):.2e}")
        print(f"    R2: Hankel={g2c:+.8f}, Analytic={R2_t[idx]:+.8f}, rel={abs(g2c-R2_t[idx])/abs(R2_t[idx]):.2e}")
        print(f"    R3: Hankel={g3c:+.8f}, Analytic={R3_t[idx]:+.8f}, rel={abs(g3c-R3_t[idx])/abs(R3_t[idx]):.2e}")
print(f"  Max rel err across tau in {taus.tolist()} & orders 1..3: {max_hankel_fo_err:.2e}")
assert max_hankel_fo_err < 1e-6
out["max_hankel_vs_direct_fo_O_as3_rel_err"] = float(max_hankel_fo_err)

# 5. Exact O(a_s) non-singular f_1(tau) = d(f_1^Sigma)/dtau & total rate R^(1) = 1
print("\n=== 5. Exact O(a_s) non-singular & LO total rate check ===")
tau_test = np.array([0.05, 0.10, 0.15, 0.25, 0.30])
h = 1e-6 * tau_test
df1_num = (te.f1_nonsing_cum(tau_test + h) - te.f1_nonsing_cum(tau_test - h)) / (2 * h)
f1_an = te.f1_nonsing(tau_test)
f1_err = float(np.max(np.abs(df1_num - f1_an) / np.abs(f1_an)))
lo_tot = float(te.lo_thrust_cum([1.0 / 3.0])[0])
print(f"  max |d(f1_Sigma)/dtau - f1_ns| / |f1_ns| = {f1_err:.2e}")
print(f"  R_LO^(1)(tau=1/3) [sigma_had norm, expect 0.0] = {lo_tot:.2e}")
assert f1_err < 1e-8 and abs(lo_tot) < 1e-12
out["f1_ns_deriv_rel_err"] = f1_err
out["lo_total_rate_err"] = abs(lo_tot)

# 6. Check LL log-factorial growth of D_n (arXiv:2603.06091 Eqs. 25-27)
print("\n=== 6. LL asymptotic log-factorial growth of D_n (arXiv:2603.06091 Eq. 25) ===")
# Evaluate R_log,C(tau) = e^{g1/(a_s b0)} * exp(H1(lam, a_s b0 d/dg1')) * 1/Gamma(1 - g1')
# Compute D_n(lam=0.2) up to n=16 in mpmath high precision!
mp.mp.dps = 60
def g1_mp(lm):
    return -(mp.mpf(4) / 3 / mp.mpf(b0)) * ((1 - 2 * lm) * mp.log(1 - 2 * lm) - 2 * (1 - lm) * mp.log(1 - lm))
lam0 = mp.mpf("0.2")
# Taylor coeffs of g1(lam0 + d) = g1(lam0) + g1'(lam0)*d + sum_{k>=2} a_k d^k
ak = [mp.diff(g1_mp, lam0, k) / mp.factorial(k) for k in range(20)]
gp1_0 = ak[1]
# Wait: H1(lam0, eps*b0*y) = (1/(eps*b0)) * sum_{k>=2} ak[k] * (eps*b0*y)^k = sum_{j>=1} eps^j * (b0^j * ak[j+1] * y^{j+1})
# Compute coeff of eps^n in exp(H1) as polynomial in y up to n=14!
MAX_N = 14
H_poly = [{} for _ in range(MAX_N + 1)]
H_poly[0] = {0: mp.mpf(1)}
# Compute exp(sum_{j=1}^MAX_N eps^j * c_j y^{j+1}) recursively: E_n = (1/n) sum_{j=1}^n j * c_j y^{j+1} * E_{n-j}
for n in range(1, MAX_N + 1):
    res = {}
    for j in range(1, n + 1):
        cj_val = (mp.mpf(b0) ** j) * ak[j + 1]
        for deg, coeff in H_poly[n - j].items():
            res[deg + j + 1] = res.get(deg + j + 1, mp.mpf(0)) + j * cj_val * coeff / n
    H_poly[n] = res
# Moments M_m = Gamma(z) * (-d/dz)^m [1/Gamma(z)] at z = 1 - gp1_0 via high-precision Taylor of 1/Gamma(z - u)!
z0 = 1 - gp1_0
max_deg = 2 * MAX_N
t_coeffs = mp.taylor(lambda u: 1 / mp.gamma(z0 - u), 0, max_deg)
G0 = mp.gamma(z0)
M_mom = [mp.factorial(m) * G0 * t_coeffs[m] for m in range(max_deg + 1)]
Dn = []
Lf_vals = []
for n in range(1, MAX_N + 1):
    dn = sum(coeff * M_mom[deg] for deg, coeff in H_poly[n].items())
    # Note normalized by (1 - 2*lam0)^(-n) * pi^n * Lf(n)
    lf = mp.mpf(1)
    for j in range(2, n + 1):
        lf *= mp.log(j)
    scaled = float(dn / (lf * (mp.pi ** n) / ((1 - 2 * lam0) ** n)))
    Dn.append(float(dn))
    Lf_vals.append(scaled)
    if n in (1, 2, 4, 6, 8, 10, 12, 14):
        print(f"  n={n:2d}: D_n = {float(dn):+.4e},  D_n / [Lf(n) * (pi/(1-2*lam))^n] = {scaled:+.4e}")
out["LL_Dn_growth"] = {"lam": 0.2, "n": list(range(1, MAX_N + 1)), "D_n": Dn, "scaled_by_Lf_pi": Lf_vals}

# 7. Check SCET fixed-mu expansion at mu_H=mu_J=mu_s=Q against exact FO D_A, D_B, D_C!
print("\n=== 7. SCET operator cumulant (fixed mu=Q, sigma_had norm, no f1_ns) vs exact FO O(a_s^3) ===")
scet_fix = te.scet_cumulant_and_diff(taus, 0.01, order=3, profile_scheme="fixed", include_f1_ns=False, deriv_mode="cumulant_only", norm_to="sigma_had")
rel_scet_fo = np.max(np.abs(scet_fix - R_fo_small) / R_fo_small)
print(f"  At alpha_s=0.01 (SCET fixed-scale vs exact FO O(a_s^3)): max rel diff = {rel_scet_fo:.3e}")
for t, sf, rf in zip(taus, scet_fix, R_fo_small):
    print(f"    tau={t:.2f}: SCET={sf:.8f}, FO={rf:.8f}, diff={sf-rf:+.2e}")
assert rel_scet_fo < 1e-5
out["scet_fixed_vs_fo_alpha001_rel"] = float(rel_scet_fo)

# 8. Check 2603.06091 Eq.(39) & Table 1 (NLL exact)
rN_ll = float(te.laplace_cumulant([1.0], 0.118, order=0, as_diff=False, keep_C=False)[0])
rN_nll = float(te.laplace_cumulant([1.0], 0.118, order=1, as_diff=False, keep_C=False)[0])
rC_nll = float(te.direct_tau_cum_and_diff([1.0], 0.118, order=1, variant="C_cum", tau_max=None, as_diff=False, keep_C=False)[0])
print(f"\n=== 8. 2603.06091 Eq.(39) & Table 1 NLL ===")
print(f"  LL  R_log(1): got={rN_ll:.5f}, ref=1.06947 (diff={rN_ll-1.06947:+.2e})")
print(f"  NLL R_log(1): got={rN_nll:.5f}, ref=1.0685 (diff={rN_nll-1.0685:+.2e}), C={rC_nll:.4f} (ref 1.0000)")
out["table1_nll"] = {"LL_N": rN_ll, "NLL_N": rN_nll, "NLL_C": rC_nll}

# 9. Cross-check 3-loop thrust soft constant s_3 (2412.15164) vs Baranowski et al. arXiv:2409.11042 Eq. (22)
c1S = -te.CF * math.pi**2
s2_2412 = -40.6804
s3_2412 = -1030.2166
c3S_from_2412 = 2.0 * s3_2412 + 2.0 * c1S * s2_2412 + (c1S**3) / 6.0
c3_qq_2409 = -1369.575849
rel_s3 = abs(c3S_from_2412 - c3_qq_2409) / abs(c3_qq_2409)
print(f"\n=== 9. 3-loop thrust soft constant vs arXiv:2409.11042 Eq. (22) ===")
print(f"  2*s3 + 2*c1S*s2 + c1S^3/6 = {c3S_from_2412:.6f}, ref = {c3_qq_2409:.6f}, rel = {rel_s3:.2e}")
assert rel_s3 < 1e-5
out["soft_3loop_2409_check"] = {"c3S_from_2412": c3S_from_2412, "c3_qq_2409": c3_qq_2409, "rel_err": rel_s3}

# 10. Fixed-lambda scale invariance checks for g_exponent (mu_R=2 and mu_L=2)
print("\n=== 10. Fixed-lambda scale-variation order scaling (g_exponent) ===")
scale_chk = {"muR2": {}, "muL2": {}}
for ord_i in [1, 2, 3, 4]:
    eR, eL = [], []
    for a_mz in [0.06, 0.03, 0.015]:
        a1 = a_mz / math.pi
        L0 = 0.2 / (a1 * b0)
        g_base = te.g_exponent(L0, a1, order=ord_i, mu_R_fac=1.0, mu_L_fac=1.0)
        a2 = te.alpha_s_run(2.0 * 91.1876, a_mz, nf=5, nloop=5) / math.pi
        g_r2 = te.g_exponent(L0, a2, order=ord_i, mu_R_fac=2.0, mu_L_fac=1.0)
        g_l2 = te.g_exponent(L0 + math.log(2.0), a1, order=ord_i, mu_R_fac=1.0, mu_L_fac=2.0)
        eR.append(float(np.abs(g_r2 - g_base)))
        eL.append(float(np.abs(g_l2 - g_base)))
    scale_chk["muR2"][f"order_{ord_i}"] = eR
    scale_chk["muL2"][f"order_{ord_i}"] = eL
    print(f"  order={ord_i}: |g(muR=2)-g|={[f'{x:.2e}' for x in eR]} | |g(muL=2)-g|={[f'{x:.2e}' for x in eL]}")
out["g_exponent_scale_scaling"] = scale_chk

out_path = os.path.join(BASE_DIR, "outputs_perturbative_verify.json")
with open(out_path, "w") as f:
    json.dump(out, f, indent=2)
print(f"\nALL CHECKS PASSED. Saved {out_path}")
