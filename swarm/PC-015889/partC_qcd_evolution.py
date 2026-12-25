#!/usr/bin/env python3
"""
Part C: Operator-level QCD checks + CSS/TMD evolution & twist-3 Kang (2011) evolution
analysis of the Schaefer-Teryaev sum rule.
"""
import os, json, math
import numpy as np
import sympy as sp
from scipy import integrate, special
import mpmath as mp

os.makedirs("submission/PC-015889", exist_ok=True)
mp.mp.dps = 25

results = {}

# ==============================================================================
# 1. Exact 4D Dirac algebra check of PT and Hermiticity on H_F(z, z_1) and H_1^perp
# ==============================================================================
print("=== 1. Exact PT and Hermiticity check on H_F(z, z1) and H_1^perp ===")
I = sp.I
s0 = sp.eye(2); s1 = sp.Matrix([[0,1],[1,0]]); s2 = sp.Matrix([[0,-I],[I,0]]); s3 = sp.Matrix([[1,0],[0,-1]]); Z2 = sp.zeros(2)
g0 = sp.BlockMatrix([[s0, Z2],[Z2, -s0]]).as_explicit()
g1 = sp.BlockMatrix([[Z2, s1],[-s1, Z2]]).as_explicit()
g2 = sp.BlockMatrix([[Z2, s2],[-s2, Z2]]).as_explicit()
g3 = sp.BlockMatrix([[Z2, s3],[-s3, Z2]]).as_explicit()
gam = [g0, g1, g2, g3]
g5 = I * g0 * g1 * g2 * g3
gp = (g0 + g3) / sp.sqrt(2)
gm = (g0 - g3) / sp.sqrt(2)
sig_1p = (I/2)*(g1*gp - gp*g1)
sig_2p = (I/2)*(g2*gp - gp*g2)
sig_1m = (I/2)*(g1*gm - gm*g1)
isig1m_g5 = I * sig_1m * g5

# Combined PT (anti-unitary): U_PT = i gamma^0 gamma^1 gamma^3
U_PT = g0 * (I * g1 * g3)
U_PT_inv = U_PT.inv()
for mu in range(4):
    assert sp.simplify(U_PT * gam[mu].conjugate() * U_PT_inv - gam[mu]) == sp.zeros(4)
print("  Verified: U_PT gamma^{mu*} U_PT^{-1} = +gamma^mu for mu=0,1,2,3")

pt_signs = {}
hc_signs = {}
for nm, mat in [("sigma^{1+}", sig_1p), ("sigma^{2+}", sig_2p), ("gamma^+", gp), ("gamma_5", g5), ("i sigma^{1-} g5", isig1m_g5)]:
    tm = sp.simplify(U_PT * mat.conjugate() * U_PT_inv)
    s_pt = +1 if tm == mat else (-1 if tm == -mat else 0)
    hm = sp.simplify(g0 * mat.H * g0)
    s_hc = +1 if hm == mat else (-1 if hm == -mat else 0)
    pt_signs[nm] = s_pt; hc_signs[nm] = s_hc
    print(f"  {nm:16s}: PT = {s_pt:+d},  g0 G^dag g0 = {s_hc:+d}")

tr_pp = int(sp.simplify(sp.trace(sig_1p * sig_1p)))
tr_pm = int(sp.simplify(sp.trace(sig_1p * sig_1m)))
print(f"  Tr[sigma^{{1+}} sigma^{{1+}}] = {tr_pp},  Tr[sigma^{{1+}} sigma^{{1-}}] = {tr_pm}")
results["dirac_checks"] = {"PT_signs": pt_signs, "HC_signs": hc_signs, "Tr_1p_1p": tr_pp, "Tr_1p_1m": tr_pm}

# Also check the exact PT sign on H_F(z1, z2) and E_F(z1, z2):
# In Kang (2011, 1012.3419, evlff1214.tex Eqs. hd-td & line 120) and Yuan-Zhou (0903.4680):
#   H_D contains i D_perp^alpha, and H_F replaces D_perp^alpha -> g F^{+alpha} KEEPING the explicit i,
#   i.e., H_F contains i g F^{+alpha} (consistent with [iD^+, iD_perp^alpha] = i g F^{+alpha} and real EOM).
# Under anti-unitary PT: sigma^{alpha+} -> -sigma^{alpha+}, g F^{+alpha} -> -g F^{+alpha}, i -> -i,
#   so product = (-1)^3 = -1 => H_{F,vac}^{(+)}(z1, z2) = -H_{F,vac}^{(-)}(z1, z2) (NOT +)!
#   By contrast, E_F (no explicit i) has (-1)^2 = +1 => E_{F,vac}^{(+)}(z1, z2) = +E_{F,vac}^{(-)}(z1, z2).
# Moreover, the v-dressed tensor M^{mu nu} = m^3 [v^mu v_rho sigma^{nu rho} - (mu <-> nu)]/(xi.v)^2
#   is PT-odd (-1) since PT(v)=+v, PT(xi)=-xi, PT(sigma)=-sigma; since PT(i g F^{+alpha}) = (-i)(-g F^{+alpha}) = +i g F^{+alpha},
#   their contraction is PT-odd (-1), matching H(z) (where PT(i D_perp) = +i D_perp).
#   And off-diagonal (z1 != z2) universality H_F^{(+)} = +H_F^{(-)} has NOT been proved
#   (only diagonal H(z) in 0812.3783 / 0803.2632 / 0903.4680), and for hadron-only sum_{h in H}
#   PT maps out -> in so it does not force vanishing anyway.
# Note also line below (t1 + t2) tests ONLY the symmetric part H_F^S = (H_F(z,z1) + H_F(z1,z))/2!

# ==============================================================================
# 2. Check Kang (2011, 1012.3419) evolution kernels A(z_hat) and B(z_h, z, z_1)
# ==============================================================================
print("\n=== 2. Kang (2011, 1012.3419) twist-3 evolution kernel checks ===")
CF = 4.0 / 3.0
CA = 3.0

def B_CF(zh, z, z1):
    return CF * (2.0 * zh / z) * (1.0 + zh / z1 - zh / z)

def B_CA_YZ(zh, z, z1):
    # Note: Yuan-Zhou 0903.4680 Eq. (7) numerator z z1 (z+z1) - zh (z^2+z1^2)
    return -(CA / 2.0) * (2.0 * zh / z) * (z * z1 * (z + z1) - zh * (z**2 + z1**2)) / ((z1 - z) * (z1 - zh) * z)

# Exact analytical integral of symmetrized C_F kernel over zh in [0, min(z, z1)]:
cf_checks = []
for z, z1 in [(0.6, 0.3), (0.8, 0.4), (0.7, 0.5), (0.9, 0.2)]:
    zm = min(z, z1)
    def ker_CF(zh):
        t1 = (1.0 / (z * z1**2)) * (1.0 / (1.0/z - 1.0/z1)) * B_CF(zh, z, z1)
        t2 = (1.0 / (z1 * z**2)) * (1.0 / (1.0/z1 - 1.0/z)) * B_CF(zh, z1, z)
        return t1 + t2
    iCF, _ = integrate.quad(ker_CF, 0.0, zm, epsrel=1e-12)
    # Closed-form check:
    # t1 + t2 = (2 CF / (z1 - z)) * [ zh / (z z1) * (1 + zh/z1 - zh/z) - zh / (z z1) * (1 + zh/z - zh/z1) ]
    #         = (2 CF / (z1 - z)) * (2 zh^2 / (z z1)) * (1/z1 - 1/z)
    #         = -(4 CF zh^2) / (z^2 z1^2)!
    # WAIT A SECOND! CHECK THAT!
    # 1/(z z1^2) * (z z1 / (z1 - z)) * (2 zh / z) = 2 zh / (z z1 (z1 - z))!
    # Check: (1/z - 1/z1) = (z1 - z)/(z z1), so 1/(1/z - 1/z1) = z z1 / (z1 - z).
    # t1 = 2 CF zh / (z z1 (z1 - z)) * (1 + zh/z1 - zh/z)
    # t2 = 2 CF zh / (z z1 (z - z1)) * (1 + zh/z - zh/z1)
    # t1 + t2 = 2 CF zh / (z z1 (z1 - z)) * [ 2 zh (1/z1 - 1/z) ] = -4 CF zh^2 / (z^2 z1^2)!!
    # int_0^zm (-4 CF zh^2 / (z^2 z1^2)) dzh = -4 CF zm^3 / (3 z^2 z1^2)!
    iCF_ex = -4.0 * CF * (zm**3) / (3.0 * z**2 * z1**2)
    assert abs(iCF - iCF_ex) < 1e-12, (iCF, iCF_ex)
    print(f"  (z,z1)=({z},{z1}): int_0^{zm:.1f} ker_CF(zh) dzh = {iCF:+.10f}  (exact = -4 C_F min(z,z1)^3/(3 z^2 z1^2) = {iCF_ex:+.10f})")
    cf_checks.append({"z": z, "z1": z1, "int_ker_CF": iCF, "exact": iCF_ex})
results["kang2011_CF_checks"] = cf_checks

# Homogeneous evolution of ST sum rule:
nf = 4
beta0 = 11.0 - 2.0 * nf / 3.0
def alpha_s_1loop(mu, Lam_QCD=0.25):
    return 4.0 * math.pi / (beta0 * math.log(mu**2 / Lam_QCD**2))

mu0 = 1.5
as0 = alpha_s_1loop(mu0)
hom_table = []
print(f"\n  Homogeneous twist-3 evolution (n_f={nf}, beta0={beta0:.4f}, C_F/beta0={CF/beta0:.6f}):")
for mu in [1.5, 2.0, 5.0, 10.0, 91.2, 1000.0]:
    asu = alpha_s_1loop(mu)
    rat = (asu / as0) ** (CF / beta0)
    print(f"    mu={mu:6.1f} GeV: alpha_s={asu:.5f}, ST(mu)/ST(mu_0) = {rat:.6f}")
    hom_table.append({"mu_GeV": mu, "alpha_s": asu, "ratio": rat})
results["twist3_homogeneous_evolution"] = hom_table

# ==============================================================================
# 3. CSS TMD evolution: fixed b_T^CSS vs fixed b_T^had = b_T^CSS / z
# ==============================================================================
print("\n=== 3. CSS TMD evolution: fixed b_T^CSS vs fixed b_T^had = b_T^CSS / z ===")
c_bal = float(mp.beta(mp.mpf('2.7'), 3) / mp.beta(mp.mpf('1.3'), 3))
def H_asym(z):
    return (z**1.7 - c_bal * z**0.3) * (1.0 - z)**2

st_init, _ = integrate.quad(H_asym, 0.0, 1.0, epsrel=1e-13)
L1_norm, _ = integrate.quad(lambda z: abs(H_asym(z)), 0.0, 1.0, epsrel=1e-13)
print(f"  Model II (asymmetric balanced, KPSY-like alpha_u=1.7, alpha_d=0.3): c_bal={c_bal:.8f}, ST(Q0)={st_init:.2e}, L1={L1_norm:.6f}")

b0_css = 2.0 * math.exp(-float(mp.euler))
Q0 = 2.0
b_had_fixed = 0.5
print(f"  {'Q [GeV]':>8} {'eta_CS':>9} {'ST(b_had)/R(b_h)':>19} {'ST/L1':>12} {'ST(z>0.01)':>14} {'ST_NP(b_CSS=0.5)':>18}")
css_table = []
for Q in [2.0, 3.0, 5.0, 10.0, 30.0, 91.2, 200.0]:
    eta = (2.0 * alpha_s_1loop(Q0) * CF / math.pi) * math.log(Q / Q0)
    if eta < 1.29:
        st_ev = float(mp.beta(mp.mpf('2.7') - eta, 3) - c_bal * mp.beta(mp.mpf('1.3') - eta, 3))
        st_ev_rel = st_ev / L1_norm
    else:
        st_ev = None
        st_ev_rel = None
    st_z01, _ = integrate.quad(lambda z: H_asym(z) * (z ** (-eta)), 0.01, 1.0, epsrel=1e-10)
    st_np_css, _ = integrate.quad(lambda z: H_asym(z) * math.exp(-0.042 * (0.5 / z)**2), 0.0, 1.0, epsrel=1e-11)
    s_ev = f"{st_ev:+19.8e}" if st_ev is not None else "       DIVERGENT!  "
    s_rel = f"{st_ev_rel:+12.5f}" if st_ev_rel is not None else "    INF!    "
    print(f"  {Q:8.1f} {eta:9.5f} {s_ev} {s_rel} {st_z01:+14.6e} {st_np_css:+18.8e}")
    css_table.append({"Q_GeV": Q, "eta_CS": eta, "ST_bhad_exact": st_ev, "ST_bhad_rel_L1": st_ev_rel,
                      "ST_bhad_zmin001": st_z01, "ST_NP_bCSS": st_np_css})
results["css_evolution_breaking"] = css_table

# Verify exact running-alpha_s evolution ratio R(z*b_had; Q, Q0) / R(b_had; Q, Q0) == z^{-eta_CS(Q, Q0)}!
def check_running_ratio():
    Q = 10.0; Q0_ = 2.0; bh = 0.5
    for z in [0.1, 0.3, 0.7]:
        # Evolve zeta: Q0^2 -> Q^2 at mu = Q0, then mu: Q0 -> Q at zeta = Q^2
        # Check path independence of CSS RG equation: d K_tilde / d ln mu = -2 Gamma_cusp(alpha_s(mu))!
        # Alternative path: mu: Q0 -> Q at zeta = Q0^2, then zeta: Q0^2 -> Q^2 at mu = Q!
        # Both paths give the SAME z-dependence z^{-eta_CS(Q0)}? CHECK PATH 2!
        # Path 1: K_tilde(z*bh, Q0) * ln(Q/Q0) + RG(Q0->Q, zeta=Q^2)
        # Path 2: K_tilde(z*bh, Q) * ln(Q/Q0) + RG(Q0->Q, zeta=Q0^2)
        # Difference of K_tilde(z*bh, Q) - K_tilde(z*bh, Q0) = -2 int_{Q0}^Q Gamma_cusp dmu'/mu', which is z-INDEPENDENT!
        # YES! Wait: ONLY when evolved from fixed (mu_0, zeta_0) with mu_0 = Q_0!
        # If instead you match at mu_b = b_0 / (z*b_had) (standard CSS b_* prescription!), then alpha_s(mu_b) ALSO depends on z!!
        K1 = -(2.0 * alpha_s_1loop(Q0_) * CF / math.pi) * math.log(Q0_ * z * bh / b0_css) * math.log(Q / Q0_)
        K1_1 = -(2.0 * alpha_s_1loop(Q0_) * CF / math.pi) * math.log(Q0_ * bh / b0_css) * math.log(Q / Q0_)
        eta = (2.0 * alpha_s_1loop(Q0_) * CF / math.pi) * math.log(Q / Q0_)
        assert abs(math.exp(K1 - K1_1) - z**(-eta)) < 1e-13
        # Check standard CSS b_* prescription mu_b(z) = b_0 / (z * bh):
        mub_z = b0_css / (z * bh)
        mub_1 = b0_css / bh
        S_z, _ = integrate.quad(lambda t: (2*CF/math.pi)*alpha_s_1loop(math.exp(t))*(math.log(Q)-t-0.75), math.log(mub_z), math.log(Q))
        S_1, _ = integrate.quad(lambda t: (2*CF/math.pi)*alpha_s_1loop(math.exp(t))*(math.log(Q)-t-0.75), math.log(mub_1), math.log(Q))
        print(f"    z={z:.1f}: fixed-Q0 R(zb)/R(b)={z**(-eta):.6f}, CSS-mub(z) e^(-(S_z-S_1))={math.exp(-(S_z-S_1)):.6f} (note: mu_b(z)={mub_z:.2f} GeV)")
print("  Check fixed-Q0 vs CSS mu_b(z) = b_0/(z b_had) at Q=10 GeV, b_had=0.5 GeV^-1:")
check_running_ratio()

# Direct KPSY (1505.05589) matching convolution check at fixed b_CSS = 0.5 GeV^-1:
def conv_C(zh, fn, as_val):
    def ig(z):
        x = zh / z
        c_reg = -2.0 if abs(1.0 - x) < 1e-12 else 2.0 * x * math.log(x) / (1.0 - x)
        return (1.0 / z) * c_reg * fn(z)
    val, _ = integrate.quad(ig, zh, 1.0, epsrel=1e-10)
    return fn(zh) + (as_val / math.pi) * CF * val

as_b = alpha_s_1loop(b0_css / 0.5)
st_conv_bal, _ = integrate.quad(lambda zh: conv_C(zh, H_asym, as_b), 0.0, 1.0, epsrel=1e-8)
fn_unbal = lambda z: (z**1.7) * (1.0 - z)**2
st_unbal_in, _ = integrate.quad(fn_unbal, 0.0, 1.0, epsrel=1e-12)
st_unbal_out, _ = integrate.quad(lambda zh: conv_C(zh, fn_unbal, as_b), 0.0, 1.0, epsrel=1e-8)
fac_pred = 1.0 + (as_b / math.pi) * CF * (2.0 - math.pi**2 / 3.0)
print(f"\n  Direct KPSY matching convolution check (alpha_s(mu_b)={as_b:.5f}):")
print(f"    Balanced (ST=0) -> ST_matched = {st_conv_bal:+.3e}  (exact 0!)")
print(f"    Unbalanced      -> ST_matched/ST_in = {st_unbal_out/st_unbal_in:.10f}  vs  1+(as/pi)CF(2-pi^2/3) = {fac_pred:.10f}")
results["kpsy_matching_check"] = {
    "alpha_s_mub": as_b, "ST_balanced_matched": st_conv_bal,
    "unbalanced_ratio_num": st_unbal_out/st_unbal_in, "unbalanced_ratio_exact": fac_pred
}

# ==============================================================================
# 4. CS-kernel breaking of the bare 2-body MMP fixed-b_had ST sum rule
# ==============================================================================
print("\n=== 4. CS-kernel breaking of the bare 2-body MMP fixed-b_had ST sum rule (b_had=0.5, r=0.35) ===")
J0_Z = special.jn_zeros(0, 40)
def mmp_F(k2, r=0.35):
    th = (1.0 + r)**2
    if k2 <= th: return 0.0
    r2 = r*r; lam = (k2 - (1+r)**2)*(k2 - (1-r)**2); sq = math.sqrt(lam)
    I1 = (math.pi/(2*k2))*sq
    I2 = -(math.pi/(2*sq))*math.log1p(lam/(k2 - (1-r2)**2))
    ImSig = (1/(16*math.pi**2))*(1 - (1-r2)/k2)*I1
    ImGam = -(1/(8*math.pi**2))*((k2-1+r2)/lam)*(I1 + (k2-1-2*r2)*I2)
    return ImSig/(k2-1)**2 + ImGam/(k2-1)

def bT_in(a, beta, r=0.35):
    b2 = beta*beta; b4 = b2*b2
    def ig(x): return (2/b4)*x**3*mmp_F(a + x*x/b2, r)
    s = [integrate.quad(lambda x: ig(x)*special.j0(x), 0.0, J0_Z[0], epsrel=1e-9, limit=100)[0]]
    for n in range(len(J0_Z)-1):
        s.append(integrate.quad(lambda x: ig(x)*special.j0(x), J0_Z[n], J0_Z[n+1], epsrel=1e-9, limit=100)[0])
    base = sum(s[:10]); tail = np.array(s[10:])
    aseq = np.array([((-1)**n)*tail[n] for n in range(len(tail))])
    if np.all(aseq > 0) or np.all(aseq < 0):
        cur = aseq[:25].copy(); es = 0.0; pw = 0.5
        for _ in range(len(cur)):
            es += pw * cur[0]; pw *= 0.5
            if len(cur)==1: break
            cur = cur[:-1] - cur[1:]
        return base + es
    return base + np.sum(tail)

xs, ws = np.polynomial.legendre.leggauss(48)
zs = 0.5*(xs + 1.0); wz = 0.5*ws
b_mmp = 0.5; r_mmp = 0.35; pref = 1.0/(16*math.pi**2)
vals_q = np.array([z*(1-z)*bT_in(1/z + r_mmp**2/(1-z), b_mmp*math.sqrt(z*(1-z)), r_mmp) for z in zs])
# Also verify convergence n_gl = 24 vs 48!
xs24, ws24 = np.polynomial.legendre.leggauss(24)
zs24 = 0.5*(xs24 + 1.0); wz24 = 0.5*ws24
vals_q24 = np.array([z*(1-z)*bT_in(1/z + r_mmp**2/(1-z), b_mmp*math.sqrt(z*(1-z)), r_mmp) for z in zs24])
mmp_cs_table = []
for eta in [0.0, 0.1, 0.3, 0.6, 0.9]:
    st_tot = pref * float(np.sum(wz * vals_q * (zs**(-eta) - (1.0 - zs)**(-eta))))
    st_q   = pref * float(np.sum(wz * vals_q * (zs**(-eta))))
    st_tot24 = pref * float(np.sum(wz24 * vals_q24 * (zs24**(-eta) - (1.0 - zs24)**(-eta))))
    print(f"  eta_CS={eta:.1f}: ST_q={st_q:+.8e}, ST_tot={st_tot:+.8e}, rel={st_tot/st_q:+.6f}, |n48-n24|={abs(st_tot-st_tot24):.2e}")
    mmp_cs_table.append({"eta_CS": eta, "ST_q": st_q, "ST_tot": st_tot, "rel": st_tot/st_q, "conv_diff_24_48": abs(st_tot-st_tot24)})
results["mmp_bhad_cs_breaking"] = mmp_cs_table

with open("submission/PC-015889/partC_results.json", "w") as f:
    json.dump(results, f, indent=2)
print("\nSaved submission/PC-015889/partC_results.json")
