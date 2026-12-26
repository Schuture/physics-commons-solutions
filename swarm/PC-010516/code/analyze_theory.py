"""
Rigorous analytical, symbolic, and published-DNS-spectrum analysis for PC-010516.
Tests the proposed crossover mechanism L_c ~ g*tau^2 of Fouxon, Lee & Lee (PRF 2022, arXiv:2205.06972)
using:
  1. SymPy symbolic verification of exact isotropic spectral identities and factor-of-2 audit of Eq. (c0).
  2. Uniform O(1) bounds and Frisch-Vergassola multifractal scaling for L_c^{Eul}/eta.
  3. Direct evaluation on Buaria & Sreenivasan (2020, arXiv:2004.06274) DNS spectra (R_lambda = 140..1300)
     plus sensitivity to IR tail, UV cutoff, and extrapolated NDR stretched exponent gamma(10^4) = 0.36.
  4. Exact closed-form evaluation of the linearized droplet-flow velocity-gradient correlation
     C_drop(r_perp; ell_g) and C_drop(z; ell_g) from Eq. (real) of arXiv:2205.06972, proving that
     for eta << ell_g << L_int, L_c^{drop,int}/eta -> C_int * (ell_g/eta)^(2/3) << ell_g/eta.
  5. Comparison with the 4th-order cumulant non-Gaussianity breakdown (Eq. fsa).
"""
import json, math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.special import j0, gamma as sp_gamma
from scipy.optimize import minimize_scalar

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
OUT = {}

# ---------------------------------------------------------------------------
# 1. SymPy exact verification of isotropic tensor contractions & integrals
# ---------------------------------------------------------------------------
mu = sp.Symbol("mu", real=True)
# Exact 2D transverse trace of P_ij = delta_ij - k_i k_j / k^2:
# sum_{alpha=1}^2 (1 - k_alpha^2/k^2) = 2 - (1 - mu^2) = 1 + mu^2
assert sp.simplify((1 - (1 - mu**2)/2) * 2 - (1 + mu**2)) == 0
# Exact factor in C_drop(0; ell_g -> 0): (1/2) int_{-1}^1 (1 - mu^2)(1 + mu^2) dmu = 4/5
int_zero = sp.Rational(1, 2) * sp.integrate((1 - mu**2) * (1 + mu**2), (mu, -1, 1))
assert int_zero == sp.Rational(4, 5), int_zero
# Exact isotropic single-point contraction <d_beta u_alpha d_beta u_alpha> / (eps/nu)
# Using <d_k u_i d_r u_p> = (eps/(30 nu)) * (4 d_ip d_kr - d_ik d_pr - d_ir d_pk)
cp_coeff = sum(
    (4 * (i == p) * (k == r) - (i == k) * (p == r) - (i == r) * (p == k))
    for i in (0, 1) for p in (0, 1) for k in (0, 1) for r in (0, 1)
    if i == p and k == r
)
assert sp.Rational(cp_coeff, 30) == sp.Rational(2, 5)
# Exact ratio for L_c^{Eul} = I_perp / C_perp(0):
# I_perp = (pi/2) int k E(k) dk, C_perp(0) = (2/5)(eps/nu) = (4/5) int k^2 E(k) dk (since eps = 2 nu int k^2 E dk)
Lc_coeff = sp.simplify(sp.Rational(1, 2) * sp.pi / sp.Rational(4, 5))
c0_coeff = sp.simplify(sp.Rational(1, 8) * sp.pi / 2)  # since eps/nu = 2 int k^2 E dk
assert Lc_coeff == sp.Rational(5, 8) * sp.pi
assert c0_coeff == sp.Rational(1, 16) * sp.pi
assert sp.simplify(Lc_coeff / c0_coeff) == 10
# Exact factor in C_drop(0; ell_g -> inf) matching Eq. (d01) of arXiv:2205.06972:
d01_trace = sum(
    (3 * (i == p) * (k == r) - (i == k) * (p == r) - (i == r) * (k == p))
    for i in (0, 1) for p in (0, 1) for k in (0, 1) for r in (0, 1)
    if i == p and k == r
)
assert d01_trace == 8  # (c0 Fr / (2 tau^2)) * 8 = 4 c0 Fr / tau^2 = (pi/(2 ell_g)) int k E dk
# Check x-direction Eulerian integral: int_0^1 sqrt(1-mu^2)(1+mu^2) dmu = 5*pi/16
int_x0 = sp.integrate(sp.sqrt(1 - mu**2) * (1 + mu**2), (mu, 0, 1))
assert sp.simplify(int_x0 - sp.Rational(5, 16) * sp.pi) == 0
# Exact Eulerian zero-gravity aspect ratio: L_c^{Eul,z} / L_c^{Eul,x} = (pi/2) / (5*pi/16) = 8/5 = 1.6
asp_eul_0 = sp.simplify((sp.Rational(1, 2) * sp.pi) / int_x0)
assert asp_eul_0 == sp.Rational(8, 5)
# Exact Taylor frozen-field check for Eq. (real) at r <= ell_g = g*tau^2 = (St^2/Fr)*eta:
#   t_g(r)/tau(r) = (r/(g*tau)) / (r^(2/3) * eps^(-1/3)) = (r/ell_g)^(1/3) * (Fr^2/St)^(1/3)
St_s, Fr_s, r_s = sp.symbols("St Fr r", positive=True)
ell_g_s = St_s**2 / Fr_s  # in units of eta
tau_r_s = r_s**sp.Rational(2, 3)  # in units of tau_K
t_g_s = r_s / (St_s / Fr_s)  # g*tau/u_K = St/Fr, so r/(g*tau) in units of tau_K
assert sp.simplify(t_g_s / tau_r_s - (r_s / ell_g_s)**sp.Rational(1, 3) * (Fr_s**2 / St_s)**sp.Rational(1, 3)) == 0
# Exact small-mu expansion of Frisch-Vergassola exponent for log-normal D(h)
h, mup = sp.symbols("h mu", positive=True)
D_expr = 3 - sp.Rational(9, 2) / mup * (h - (sp.Rational(1, 3) + mup / 6))**2
# Stationary point of (D - 2h - 2)/(1 + h):
f1 = (D_expr - 2*h - 2) / (1 + h)
# Evaluate with h = 1/3 + c*mu:
c = sp.Symbol("c", real=True)
f1_sub = sp.simplify(f1.subs(h, sp.Rational(1, 3) + c * mup))
f1_ser = sp.series(f1_sub, mup, 0, 2).removeO()
c_opt = sp.solve(sp.diff(f1_ser, c), c)[0]
gamma_Re_sym = sp.simplify(f1_ser.subs(c, c_opt) - sp.Rational(1, 4))
assert sp.simplify(gamma_Re_sym + sp.Rational(9, 128) * mup) == 0
# Exact Cauchy-Schwarz constant: (5*pi/8)*sqrt(3)/15^(1/4)
cs_const = float((sp.Rational(5, 8) * sp.pi * sp.sqrt(3) / sp.Integer(15)**sp.Rational(1, 4)).evalf())
# Exact K41 asymptotic constant C_int in L_c^{drop,int}(ell_g)/eta = C_int * (ell_g/eta)^(2/3)
# Derivation (eta << ell_g << L_int):
#   C_drop(0; ell_g) = (pi/(2 ell_g)) * I_1,   I_1 = int_0^inf k E(k) dk = (16 c0 / pi) (I_2 eta)
#   int_0^inf C_drop(r; ell_g) dr = C_K eps^(2/3) int_0^inf k^(-2/3) dk int_0^1 sqrt(1-mu^2)(1+mu^2)/(1+(k ell_g mu)^2) dmu
#   Set s = k ell_g: factor ell_g^(-1/3) * int_0^inf s^(-2/3) ds int_0^1 sqrt(1-mu^2)(1+mu^2)/(1+s^2 mu^2) dmu
#   Using int_0^inf s^(-2/3)/(1 + s^2 mu^2) ds = mu^(-1/3) * pi / (2 sin(pi/6)) = pi * mu^(-1/3)!
#   Wait: check int_0^inf t^(-2/3)/(1+t^2) dt = (1/2) int_0^inf u^(-5/6)/(1+u) du = (pi/2)/sin(5*pi/6) = pi!
#   So angular integral is pi * int_0^1 mu^(-1/3) sqrt(1-mu^2)(1+mu^2) dmu = (pi/2) * [B(1/3, 3/2) + B(4/3, 3/2)]!
t = sp.Symbol("t", positive=True)
beta_ang = sp.beta(sp.Rational(1, 3), sp.Rational(3, 2)) + sp.beta(sp.Rational(4, 3), sp.Rational(3, 2))
K_ang = float((sp.pi / 2 * beta_ang).evalf())
# Check integral numerically
ss = np.geomspace(1e-12, 1e8, 40000)
chk_s = np.trapezoid(ss**(-2/3) / (1.0 + ss**2), ss)
assert abs(chk_s - math.pi) / math.pi < 1e-3, chk_s
# Check angular integral numerically
tt = np.linspace(0, 1, 20001)
uu = tt**3
chk_ang = math.pi * np.trapezoid(3.0 * tt * np.sqrt(1 - uu**2) * (1 + uu**2), tt)
assert abs(chk_ang - K_ang) / K_ang < 1e-5, (chk_ang, K_ang)
# Note: eps = 2 nu I_2 => (I_2 eta) = 1/(2 eta^2) * eps^(2/3) eta^(2/3)? In Kolmogorov units (eps=nu=eta=1), I_2 = 1/2, I_1 = 8 c0 / pi.
# So C_drop(0; ell_g) = (pi/(2 ell_g)) * (8 c0 / pi) = 4 c0 / ell_g.
# And int_0^inf C_drop(r; ell_g) dr = C_K * K_ang * ell_g^(-1/3).
# Therefore C_int = C_K * K_ang / (4 * c0)!
print(f"SymPy checks PASSED!")
print(f"  Exact Cauchy-Schwarz bound: Lc_Eul/eta <= {cs_const:.6f} * Re_lambda^(1/2)")
print(f"  Exact small-mu FV exponent: Delta_lam = -(9/64)*mu = {-9/64:.6f}*mu")
print(f"  Exact K41 angular constant K_ang = {K_ang:.6f} (check {chk_ang:.6f})")
print(f"  Exact K41 asymptotic L_c^(drop,int)/eta = (C_K*{K_ang:.4f}/(4*c0)) * (ell_g/eta)^(2/3)")
OUT["symbolic"] = {
    "Lc_Eul_coeff": "5*pi/8",
    "Lc_Eul_x_coeff": "25*pi/64",
    "Lc_Eul_z_over_x_zero_gravity": 1.6,
    "c0_coeff": "pi/16",
    "taylor_ratio_at_ell_g": "(Fr^2/St)^(1/3)",
    "cauchy_schwarz_const": cs_const,
    "fv_small_mu_Delta_lambda_over_mu": -9.0 / 64.0,
    "K_ang_drop_int": K_ang,
}

# ---------------------------------------------------------------------------
# 2. Multifractal exponents (Log-normal mu=0.25, 0.20, She-Leveque 1994)
# ---------------------------------------------------------------------------
def D_ln(h, mu_v=0.25):
    return 3.0 - 4.5 / mu_v * (h - (1.0 / 3.0 + mu_v / 6.0))**2

def D_sl(h):
    a = 2.0 * math.log(1.5) / 3.0
    if h <= 1.0 / 9.0: return -1e9
    t = (h - 1.0 / 9.0) / a
    if t <= 0: return -1e9
    p = 3.0 * math.log(t) / math.log(2.0 / 3.0)
    return 3.0 + p * h - (p / 9.0 + 2.0 * (1.0 - t))

mf_results = []
for name, Dfn, hlo in [
    ("Log-normal (mu=0.25)", lambda h: D_ln(h, 0.25), 0.05),
    ("Log-normal (mu=0.20)", lambda h: D_ln(h, 0.20), 0.05),
    ("She-Leveque (1994)",   D_sl,                    0.112),
]:
    r2 = minimize_scalar(lambda h: -(Dfn(h) - 2*h - 1.0)/(1.0 + h), bounds=(hlo, 0.6), method="bounded")
    r1 = minimize_scalar(lambda h: -(Dfn(h) - 2*h - 2.0)/(1.0 + h), bounds=(hlo, 0.6), method="bounded")
    rF = minimize_scalar(lambda h: -(Dfn(h) - 3.0 + 4*(1-h))/(1.0 + h), bounds=(hlo, 0.6), method="bounded")
    rK1 = minimize_scalar(lambda h: -(Dfn(h) - 3.0 + 4*(1-h) - 1.0)/(1.0 + h), bounds=(hlo, 0.6), method="bounded")
    rK3 = minimize_scalar(lambda h: -(Dfn(h) - 3.0 + 4*(1-h) - 3.0)/(1.0 + h), bounds=(hlo, 0.6), method="bounded")
    g2, g1 = -r2.fun, -r1.fun
    Delta_lam = 2.0 * (g1 - g2 + 0.75)
    gamma_F4  = 2.0 * (-rF.fun - 2.0)
    gamma_K1  = 2.0 * (-rK1.fun - 1.25)
    gamma_K3  = 2.0 * (-rK3.fun + 0.25)
    mf_results.append({
        "model": name, "g2_eps": g2, "h2": r2.x, "g1_I1": g1, "h1": r1.x,
        "Delta_lambda_Lc_Eul": Delta_lam,
        "gamma_F4_Re_lambda": gamma_F4,
        "gamma_K4_1D_int_Re_lambda": gamma_K1,
        "gamma_K4_3D_int_Re_lambda": gamma_K3,
    })
    print(f"MF {name:22s}: g2={g2:.6f}, Delta_lam(Lc_Eul)={Delta_lam:+.5f}, gamma(F4)={gamma_F4:+.4f}, gamma(K4_1D)={gamma_K1:+.4f}, gamma(K4_3D)={gamma_K3:+.4f}")
OUT["multifractal"] = mf_results

# ---------------------------------------------------------------------------
# 3. Buaria & Sreenivasan (2020, arXiv:2004.06274) DNS spectra (R_lambda = 140..1300)
# ---------------------------------------------------------------------------
buaria_rows = []
for R, kmin_clean in [(140, 0.011), (240, 0.010), (390, 0.005), (650, 0.0025), (1300, 0.0015)]:
    d = np.loadtxt(DATA_DIR / f"buaria2020_R{R}.csv", delimiter=",", skiprows=1)
    m = (d[:, 0] >= kmin_clean) & (d[:, 1] <= 5.0) & (d[:, 1] >= 1e-10)
    ke, yc, Es = d[m, 0], d[m, 1], d[m, 2]
    ke, idx = np.unique(ke, return_index=True)
    yc, Es = yc[idx], Es[idx]

    i1_obs = float(np.trapezoid(ke * Es, ke))
    i2_obs = float(np.trapezoid(ke**2 * Es, ke))
    d_obs  = 2.0 * i2_obs
    Lc_raw = (5 * math.pi / 8) * i1_obs / i2_obs

    ke_ir = np.geomspace(1e-6, ke[0], 4000)
    # K41 IR plateau C_K = 1.58 (Donzis & Sreenivasan 2010)
    i1_k41 = i1_obs + float(np.trapezoid(ke_ir**(-2/3) * 1.58, ke_ir))
    i2_k41 = i2_obs + float(np.trapezoid(ke_ir**(1/3) * 1.58, ke_ir))
    Lc_k41 = (5 * math.pi / 8) * i1_k41 / i2_k41
    # Alternative C_K = 1.50 and 1.70 (sensitivity)
    Lc_k150 = (5 * math.pi / 8) * (i1_obs + float(np.trapezoid(ke_ir**(-2/3)*1.50, ke_ir))) / (i2_obs + float(np.trapezoid(ke_ir**(1/3)*1.50, ke_ir)))
    Lc_k170 = (5 * math.pi / 8) * (i1_obs + float(np.trapezoid(ke_ir**(-2/3)*1.70, ke_ir))) / (i2_obs + float(np.trapezoid(ke_ir**(1/3)*1.70, ke_ir)))
    # Intermittency IR slope mu_E = 0.036 anchored at [0.018, 0.035]
    yc_a = float(np.median(yc[(ke >= 0.018) & (ke <= 0.035)]))
    i1_mf = i1_obs + float(np.trapezoid(ke_ir**(-2/3) * yc_a * (ke_ir / 0.025)**(-0.036), ke_ir))
    i2_mf = i2_obs + float(np.trapezoid(ke_ir**(1/3) * yc_a * (ke_ir / 0.025)**(-0.036), ke_ir))
    Lc_mf = (5 * math.pi / 8) * i1_mf / i2_mf
    # Matched high-k windows (identical across all 5 R_lambda!)
    mh = (ke >= 0.015) & (ke <= 2.89)
    Lc_hi = (5 * math.pi / 8) * float(np.trapezoid(ke[mh]*Es[mh], ke[mh]) / np.trapezoid(ke[mh]**2*Es[mh], ke[mh]))
    md = (ke >= 0.1) & (ke <= 2.89)
    Lc_d = (5 * math.pi / 8) * float(np.trapezoid(ke[md]*Es[md], ke[md]) / np.trapezoid(ke[md]**2*Es[md], ke[md]))
    # Fraction of dissipation and I1 above k*eta = 1.0
    m1 = ke >= 1.0
    diss_gt1 = 2.0 * float(np.trapezoid(ke[m1]**2 * Es[m1], ke[m1])) / d_obs
    i1_gt1   = float(np.trapezoid(ke[m1] * Es[m1], ke[m1])) / i1_k41
    # Exact check of theoretical IR deficit formula: Lc_k41 - Lc_raw ≈ (5*pi/8)*2*3*C_K*(ke0)^(1/3)
    deficit_pred = (5 * math.pi / 8) * 2.0 * 3.0 * 1.58 * (ke[0]**(1.0 / 3.0))
    buaria_rows.append({
        "R_lambda": R, "keta_min": float(ke[0]), "keta_max": float(ke[-1]),
        "diss_obs": d_obs, "Lc_raw": Lc_raw, "Lc_K41_158": Lc_k41,
        "Lc_K41_150": Lc_k150, "Lc_K41_170": Lc_k170, "Lc_MF_036": Lc_mf,
        "Lc_015_289": Lc_hi, "Lc_100_289": Lc_d,
        "diss_frac_gt1": diss_gt1, "I1_frac_gt1": i1_gt1,
        "IR_deficit_obs": Lc_k41 - Lc_raw, "IR_deficit_K41_pred": deficit_pred,
    })

OUT["buaria2020_spectra"] = buaria_rows
# Compute exact log-log slopes & IR-deficit fit across R_lambda = 140..1300 (verbatim for solution.md)
_R = np.array([r["R_lambda"] for r in buaria_rows], dtype=float)
_lr = np.log(_R)
_ke0 = np.array([r["keta_min"] for r in buaria_rows], dtype=float)
buaria_fits = {}
for col in ["Lc_raw", "Lc_K41_158", "Lc_K41_150", "Lc_K41_170", "Lc_MF_036", "Lc_015_289", "Lc_100_289"]:
    _v = np.array([r[col] for r in buaria_rows], dtype=float)
    b, a = np.polyfit(_lr, np.log(_v), 1)
    resid = np.log(_v) - (a + b * _lr)
    se_b = math.sqrt((np.sum(resid**2) / (len(_lr) - 2)) / np.sum((_lr - _lr.mean())**2))
    buaria_fits[col] = {
        "slope": float(b), "se": float(se_b),
        "val_at_1e4": float(math.exp(a + b * math.log(1e4))),
        "min": float(_v.min()), "max": float(_v.max()),
    }
    print(f"  B&S20 {col:12s}: slope={b:+.4f} +/- {se_b:.4f}, range=[{_v.min():.3f}, {_v.max():.3f}], extrap(1e4)={math.exp(a+b*math.log(1e4)):.3f}")
# IR-deficit fits on Lc_raw: A + B*R^(-1/2) and Lc_raw vs ke0^(1/3)
_raw = np.array([r["Lc_raw"] for r in buaria_rows], dtype=float)
_b_r, _a_r = np.polyfit(_R**(-0.5), _raw, 1)
_b_k, _a_k = np.polyfit(_ke0**(1.0/3.0), _raw, 1)
buaria_fits["raw_vs_R_inv_sqrt"] = {
    "intercept": float(_a_r), "coeff": float(_b_r),
    "max_abs_resid": float(np.max(np.abs(_raw - (_a_r + _b_r * _R**(-0.5))))),
}
buaria_fits["raw_vs_kmin_cbrt"] = {
    "intercept": float(_a_k), "coeff": float(_b_k),
    "max_abs_resid": float(np.max(np.abs(_raw - (_a_k + _b_k * _ke0**(1.0/3.0))))),
    "K41_coeff_pred": float(-(5*math.pi/8)*2*3*1.58),
}
print(f"  IR deficit fit Lc_raw = {_a_r:.3f} + ({_b_r:.2f})*R^(-1/2) [max_resid={buaria_fits['raw_vs_R_inv_sqrt']['max_abs_resid']:.3f}]")
print(f"  IR deficit fit Lc_raw = {_a_k:.3f} + ({_b_k:.2f})*keta_min^(1/3) [K41 pred coeff={buaria_fits['raw_vs_kmin_cbrt']['K41_coeff_pred']:.2f}, max_resid={buaria_fits['raw_vs_kmin_cbrt']['max_abs_resid']:.3f}]")
OUT["buaria2020_fits"] = buaria_fits

print("\n=== Buaria & Sreenivasan (2020) NDR tail sensitivity at R_lambda = 10^4 ===")
# Take R1300 spectrum for keta <= 1.0 and replace keta > 1.0 with stretched exp exp(-beta * keta^gamma)
# with gamma = 0.50 (R=1300), 0.36 (R=10^4 extrap from gamma ~ R^-0.16), and 1.0 (pure exp)
d13 = np.loadtxt(DATA_DIR / "buaria2020_R1300.csv", delimiter=",", skiprows=1)
m13 = (d13[:, 0] >= 0.0015) & (d13[:, 1] <= 5.0) & (d13[:, 1] >= 1e-10)
ke13, yc13 = d13[m13, 0], d13[m13, 1]
ke13, idx13 = np.unique(ke13, return_index=True)
yc13 = yc13[idx13]
# Value & log-derivative at k*eta = 1.0
y1 = float(np.interp(1.0, ke13, yc13))
p1 = float(np.interp(1.05, ke13, yc13)); m1v = float(np.interp(0.95, ke13, yc13))
phi1 = (math.log(p1) - math.log(m1v)) / (math.log(1.05) - math.log(0.95))
ke_lo = ke13[ke13 <= 1.0]
yc_lo = yc13[ke13 <= 1.0]
ke_ir = np.geomspace(1e-6, ke_lo[0], 4000)
ke_hi = np.geomspace(1.0, 20.0, 4000)
ndr_sens = []
for gam in [1.0, 0.67, 0.50, 0.36, 0.25]:
    # Match E_comp(1) = y1 and phi(1) = phi1 => -beta*gamma = phi1 (with alpha=0)
    beta = -phi1 / gam
    yc_hi = y1 * np.exp(-beta * (ke_hi**gam - 1.0))
    i1 = float(np.trapezoid(ke_ir**(-2/3)*1.58, ke_ir) + np.trapezoid(ke_lo**(-2/3)*yc_lo, ke_lo) + np.trapezoid(ke_hi**(-2/3)*yc_hi, ke_hi))
    i2 = float(np.trapezoid(ke_ir**(1/3)*1.58, ke_ir)  + np.trapezoid(ke_lo**(1/3)*yc_lo, ke_lo)  + np.trapezoid(ke_hi**(1/3)*yc_hi, ke_hi))
    lc = (5 * math.pi / 8) * i1 / i2
    ndr_sens.append({"gamma_NDR": gam, "beta": beta, "diss_tot": 2.0*i2, "Lc_Eul_eta": lc})
    print(f"  gamma={gam:.2f}, beta={beta:.2f}: 2*I2={2*i2:.4f}, Lc_Eul/eta={lc:.3f}")
OUT["ndr_tail_sensitivity"] = ndr_sens

# ---------------------------------------------------------------------------
# 4. Exact finite ell_g droplet-flow horizontal & vertical correlation lengths
# ---------------------------------------------------------------------------
def pope_spectrum(x, xL, C_K=1.58, beta=5.2, c_eta=0.40):
    fL = ((x / xL) / np.sqrt((x / xL)**2 + 6.78))**(5.0 / 3.0 + 2.0)
    feta = np.exp(-beta * ((x**4 + c_eta**4)**0.25 - c_eta))
    return C_K * x**(-5.0 / 3.0) * fL * feta

def solve_pope_xL(ReL, x):
    target_EK = 1.5 * ReL / math.sqrt(15.0)
    lo, hi = 1e-8, 0.5
    for _ in range(42):
        mid = math.sqrt(lo * hi)
        E = pope_spectrum(x, mid)
        norm = 2.0 * np.trapezoid(x**2 * E, x)
        if np.trapezoid(E, x) / norm > target_EK:
            lo = mid
        else:
            hi = mid
    xL = math.sqrt(lo * hi)
    E = pope_spectrum(x, xL)
    E /= (2.0 * np.trapezoid(x**2 * E, x))
    return xL, E

# Use exact substitution mu = tan(u) / (k * ell_g) so 1/(1+(k*ell_g*mu)^2) dmu = du / (k*ell_g) — machine precision for ALL ell_g!
def exact_drop_integrals(x, E, ell_g, n_u=64):
    ug, wug = np.polynomial.legendre.leggauss(n_u)
    C0_k = np.empty_like(x)
    Id_k = np.empty_like(x)
    for idx, kv in enumerate(x):
        a = kv * ell_g
        umax = math.atan(a)
        u = 0.5 * umax * (ug + 1.0)
        wu = 0.5 * umax * wug
        muv = np.tan(u) / a
        # Jacobian dmu / (1 + a^2 mu^2) = du / a
        C0_k[idx] = np.sum(wu * (1.0 - muv**4)) / a
        Id_k[idx] = np.sum(wu * np.sqrt(np.maximum(0.0, 1.0 - muv**2)) * (1.0 + muv**2)) / a
    I1 = float(np.trapezoid(x * E, x))
    C0 = float(np.trapezoid(x**2 * E * C0_k, x))
    Id = float(np.trapezoid(x * E * Id_k, x))
    return Id / C0, (0.5 * math.pi * I1) / C0

def exact_drop_profile(x, E, ell_g, r_perp_arr, z_arr, n_u=64):
    """Evaluate exact normalized C_drop(r_perp, 0; ell_g)/C_drop(0) and C_drop(0, z; ell_g)/C_drop(0)."""
    ug, wug = np.polynomial.legendre.leggauss(n_u)
    C0 = 0.0
    Cp = np.zeros_like(r_perp_arr, dtype=float)
    Cz = np.zeros_like(z_arr, dtype=float)
    # Vectorize across k using Simpson/trapz weights on x
    wx = np.zeros_like(x)
    wx[0] = 0.5 * (x[1] - x[0])
    wx[-1] = 0.5 * (x[-1] - x[-2])
    wx[1:-1] = 0.5 * (x[2:] - x[:-2])
    k2Ew = wx * (x**2) * E
    # Fast Gauss-Legendre in u = atan(k*ell_g*mu) if ell_g > 0 else mu in [0,1]
    if ell_g == 0.0:
        muv = 0.5 * (ug + 1.0)
        wmu = 0.5 * wug
        s = np.sqrt(np.maximum(0.0, 1.0 - muv**2))
        ang = (1.0 - muv**4) * wmu
        C0 = float(np.sum(k2Ew) * np.sum(ang))
        for ir, rv in enumerate(r_perp_arr):
            arg = np.outer(x * rv, s)
            Cp[ir] = float(np.dot(k2Ew, j0(arg) @ ang))
        for iz, zv in enumerate(z_arr):
            arg = np.outer(x * zv, muv)
            Cz[iz] = float(np.dot(k2Ew, np.cos(arg) @ ang))
    else:
        a = x * ell_g
        umax = np.arctan(a)  # (Nk,)
        u = 0.5 * umax[:, None] * (ug[None, :] + 1.0)  # (Nk, Nu)
        wu = 0.5 * umax[:, None] * wug[None, :]
        muv = np.tan(u) / a[:, None]
        s = np.sqrt(np.maximum(0.0, 1.0 - muv**2))
        ang = wu * (1.0 - muv**4) / a[:, None]  # (Nk, Nu)
        C0 = float(np.dot(k2Ew, np.sum(ang, axis=1)))
        for ir, rv in enumerate(r_perp_arr):
            Cp[ir] = float(np.dot(k2Ew, np.sum(j0((x[:, None] * rv) * s) * ang, axis=1)))
        for iz, zv in enumerate(z_arr):
            Cz[iz] = float(np.dot(k2Ew, np.sum(np.cos((x[:, None] * zv) * muv) * ang, axis=1)))
    return Cp / C0, Cz / C0

def half_width(r_arr, c_norm):
    idx = np.where(c_norm <= 0.5)[0]
    if len(idx) == 0:
        return float("nan")
    i = int(idx[0])
    if i == 0:
        return float(r_arr[0])
    t = (0.5 - c_norm[i - 1]) / (c_norm[i] - c_norm[i - 1])
    return float(r_arr[i - 1] + t * (r_arr[i] - r_arr[i - 1]))

x_grid = np.geomspace(1e-7, 15.0, 5000)
drop_rows = []
print("\n=== Asymptotic verification of L_c^(drop,int)/eta = C_int * (ell_g/eta)^(2/3) at R_lambda = 10^4 ===")
xL_10k, E_10k = solve_pope_xL(10000, x_grid)
I1_10k = float(np.trapezoid(x_grid * E_10k, x_grid))
I2_10k = float(np.trapezoid(x_grid**2 * E_10k, x_grid))
c0_10k = (math.pi / 16.0) * I1_10k / I2_10k
Lc_eul_10k = 10.0 * c0_10k
C_int_exact = 1.58 * K_ang / (4.0 * c0_10k)
print(f"  Exact Pope R=10^4 c0={c0_10k:.4f}, Lc_Eul_z={Lc_eul_10k:.3f}, Lc_Eul_x={0.625*Lc_eul_10k:.3f} -> analytical C_int = {C_int_exact:.4f}")
for ell_g in [0.0, 20.0, 30.0, 50.0, 100.0, 300.0, 1000.0, 3000.0]:
    if ell_g == 0.0:
        Lc_drp, Lc_z = 0.625 * Lc_eul_10k, Lc_eul_10k
        ratio_C = float("nan")
        r_ov_eg = float("nan")
    else:
        Lc_drp, Lc_z = exact_drop_integrals(x_grid, E_10k, ell_g, n_u=64)
        ratio_C = Lc_drp / (ell_g**(2.0 / 3.0))
        r_ov_eg = Lc_drp / ell_g
    row = {
        "Re_lambda": 10000, "ell_g_over_eta": ell_g,
        "Lc_drop_int_eta": Lc_drp, "Lc_drop_z_eta": Lc_z,
        "aspect_z_over_int": Lc_z / Lc_drp,
        "aspect_excess_over_eul": (Lc_z / Lc_drp) / 1.6,
        "Lc_drop_int_over_ell_g": r_ov_eg,
        "Lc_drop_int_over_ell_g_23": ratio_C,
    }
    drop_rows.append(row)
    print(f"  ell_g={ell_g:6.0f}: Lc_drop_int={Lc_drp:7.2f}, Lc_z={Lc_z:8.2f}, aspect={Lc_z/Lc_drp:5.2f} (xEul={row['aspect_excess_over_eul']:.2f}), int/ell_g={r_ov_eg:.4f}, int/ell_g^(2/3)={ratio_C:.4f}")

# Half-maximum correlation widths r_{perp,1/2}/eta and z_{1/2}/eta at R_lambda=10^4
print("\n=== Half-maximum correlation widths C_drop/C_drop(0) = 0.5 (Pope R=10^4) ===")
x_hw = np.geomspace(1e-6, 15.0, 2000)
xL_hw, E_hw = solve_pope_xL(10000, x_hw)
hw_rows = []
for ell_g in [0.0, 20.0, 30.0, 100.0, 1000.0]:
    rp_arr = np.linspace(0.5, 16.0, 63)
    z_max = max(20.0, 2.2 * ell_g)
    z_arr = np.linspace(0.5, z_max, 120) if ell_g <= 100 else np.geomspace(1.0, z_max, 120)
    Cp, Cz = exact_drop_profile(x_hw, E_hw, ell_g, rp_arr, z_arr, n_u=64)
    rp_h = half_width(rp_arr, Cp)
    z_h = half_width(z_arr, Cz)
    hw_rows.append({"ell_g": ell_g, "r_perp_half": rp_h, "z_half": z_h, "z_half_over_r_half": z_h / rp_h})
    print(f"  ell_g={ell_g:6.0f}: r_perp_1/2={rp_h:.3f} eta, z_1/2={z_h:.3f} eta, z_1/2/r_1/2={z_h/rp_h:.3f}")
OUT["drop_half_widths_pope_10k"] = hw_rows

# Check asymptotic convergence at xL = 1e-10 (clean scale separation eta << ell_g << L_int!)
x_hi = np.geomspace(1e-12, 15.0, 7000)
xL_7 = 1e-10
fL_7 = ((x_hi/xL_7)/np.sqrt((x_hi/xL_7)**2 + 6.78))**(5.0/3.0 + 2.0)
E_7 = 1.58 * x_hi**(-5.0/3.0) * fL_7 * np.exp(-5.2*((x_hi**4 + 0.40**4)**0.25 - 0.40))
E_7 /= (2.0 * np.trapezoid(x_hi**2 * E_7, x_hi))
c0_7 = (math.pi/16.0) * float(np.trapezoid(x_hi*E_7, x_hi) / np.trapezoid(x_hi**2*E_7, x_hi))
C_K_7 = float(np.median((E_7 * x_hi**(5.0/3.0))[(x_hi >= 1e-6) & (x_hi <= 1e-2)]))
C_int_7 = C_K_7 * K_ang / (4.0 * c0_7)
print(f"\n=== Exact K41 asymptotic test (xL=1e-10, c0={c0_7:.5f}, C_K={C_K_7:.5f}, C_int={C_int_7:.5f}) ===")
asym_test = []
for ell_g in [100.0, 1000.0, 10000.0, 100000.0, 1000000.0]:
    Lc_drp, Lc_z = exact_drop_integrals(x_hi, E_7, ell_g, n_u=96)
    asym_test.append({"ell_g": ell_g, "Lc_drop_int_over_ell_g_23": Lc_drp/ell_g**(2/3), "C_int_theory": C_int_7, "ratio_to_theory": Lc_drp/(C_int_7*ell_g**(2/3)), "Lz_over_ell_g": Lc_z/ell_g})
    print(f"  ell_g={ell_g:8.0f}: int/ell_g^(2/3)={Lc_drp/ell_g**(2/3):.5f} (theory {C_int_7:.5f}, ratio={Lc_drp/(C_int_7*ell_g**(2/3)):.4f}), Lz/ell_g={Lc_z/ell_g:.4f}")
OUT["drop_asym_test_xL1e-10"] = asym_test

# Also evaluate C_drop directly on Buaria R=140..1300 spectrum!
print("\n=== Direct C_drop on Buaria & Sreenivasan (2020) R_lambda=140..1300 (with finite-R f_L IR) ===")
buaria_drop = []
for ell_g in [20.0, 30.0, 100.0]:
    for R, kmin_clean in [(140, 0.011), (390, 0.005), (650, 0.0025), (1300, 0.0015)]:
        d = np.loadtxt(DATA_DIR / f"buaria2020_R{R}.csv", delimiter=",", skiprows=1)
        m = (d[:, 0] >= kmin_clean) & (d[:, 1] <= 5.0) & (d[:, 1] >= 1e-10)
        ke, yc, Es = d[m, 0], d[m, 1], d[m, 2]
        ke, idx = np.unique(ke, return_index=True)
        Es = Es[idx]
        xL_R, _ = solve_pope_xL(R, x_grid)
        ke_ir = np.geomspace(1e-6, ke[0], 1000)
        fL_ir = ((ke_ir / xL_R) / np.sqrt((ke_ir / xL_R)**2 + 6.78))**(5.0 / 3.0 + 2.0)
        E_ir = 1.58 * ke_ir**(-5.0 / 3.0) * fL_ir
        kx = np.concatenate([ke_ir[:-1], ke])
        Ex = np.concatenate([E_ir[:-1], Es])
        Ex /= (2.0 * np.trapezoid(kx**2 * Ex, kx))
        Lc_drp, Lc_z = exact_drop_integrals(kx, Ex, ell_g, n_u=64)
        buaria_drop.append({"ell_g": ell_g, "R_lambda": R, "Lc_drop_int_eta": Lc_drp, "Lc_drop_z_eta": Lc_z, "aspect": Lc_z / Lc_drp, "aspect_excess_over_eul": (Lc_z / Lc_drp) / 1.6})
        print(f"  ell_g={ell_g:5.0f}, R={R:4d}: Lc_drop_int={Lc_drp:6.2f}, Lc_z={Lc_z:7.2f}, aspect={Lc_z/Lc_drp:5.2f}, int/ell_g={Lc_drp/ell_g:.3f}")

OUT["drop_corr_pope_10k"] = drop_rows
OUT["drop_corr_buaria"] = buaria_drop
OUT["C_int_K41_analytical_at_10k"] = C_int_exact

# Also check Lc_Eul/eta for Pope at R=32..10^4 (for direct comparison with our DNS!)
pope_rows = []
for ReL in [14, 20, 32, 46, 58, 70, 140, 240, 390, 650, 1300, 10000]:
    xL, E = solve_pope_xL(ReL, x_grid)
    I1 = float(np.trapezoid(x_grid * E, x_grid))
    I2 = float(np.trapezoid(x_grid**2 * E, x_grid))
    pope_rows.append({"R_lambda": ReL, "xL": xL, "Lc_Eul_eta": (5*math.pi/8)*I1/I2, "c0": (math.pi/16)*I1/I2})
OUT["pope_Lc_Eul"] = pope_rows

with open(DATA_DIR / "theory_results.json", "w") as f:
    json.dump(OUT, f, indent=2)
print(f"\nSaved {DATA_DIR / 'theory_results.json'}")
