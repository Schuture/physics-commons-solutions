"""
Rigorous analytical, symbolic, and published-DNS-spectrum analysis for PC-010516.
Tests the proposed crossover mechanism L_c ~ g*tau^2 of Fouxon, Lee & Lee (PRF 2022, arXiv:2205.06972)
using:
  1. SymPy symbolic verification of exact isotropic spectral identities and factor-of-2 audit of Eq. (c0).
  2. Uniform O(1) bounds and Frisch-Vergassola multifractal scaling for L_c^{Eul}/eta.
  3. Direct evaluation on Buaria & Sreenivasan (2020, arXiv:2004.06274) DNS spectra (R_lambda = 140..1300)
     comparing finite-R_lambda flows (raw box, Pope f_L IR completion, and Pope 2000 model) against
     pure-K41 (C_K = 1.58) large-R_lambda estimates and IR-completion sensitivity (C_K in [1.50, 1.70],
     tilted low-k slope mu_E = 0.036, exact k -> 0 check), plus NDR stretched-exponential tail sensitivity.
  4. Exact closed-form evaluation of the linearized droplet-flow velocity-gradient correlation
     C_drop(r_perp; ell_g) and C_drop(z; ell_g) from Eq. (real) of arXiv:2205.06972:
     - Asymptotic Fr -> 0 (eta << ell_g << L_int) scaling L_c^{drop,int}/eta -> C_int * (ell_g/eta)^(2/3),
       verified on both pure K41 and Pope (x_L = 1e-10) spectra.
     - Finite-Fr evaluation of L_c^{drop,int}/g*tau^2, exact crossover Fr_* where L_c^{drop,int}/g*tau^2 = 1,
       and numerator/denominator decomposition of the ~1.8x pre-asymptotic enhancement at Fr = 0.05.
  5. Comparison with the 4th-order cumulant non-Gaussianity breakdown (Eq. fsa).
"""
import json, math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.special import j0

from scipy.optimize import minimize_scalar

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
OUT = {}

# ---------------------------------------------------------------------------
# 1. SymPy exact verification of isotropic tensor contractions & integrals
# ---------------------------------------------------------------------------
mu = sp.Symbol("mu", real=True)
assert sp.simplify((1 - (1 - mu**2)/2) * 2 - (1 + mu**2)) == 0
int_zero = sp.Rational(1, 2) * sp.integrate((1 - mu**2) * (1 + mu**2), (mu, -1, 1))
assert int_zero == sp.Rational(4, 5), int_zero
cp_coeff = sum(
    (4 * (i == p) * (k == r) - (i == k) * (p == r) - (i == r) * (p == k))
    for i in (0, 1) for p in (0, 1) for k in (0, 1) for r in (0, 1)
    if i == p and k == r
)
assert sp.Rational(cp_coeff, 30) == sp.Rational(2, 5)
Lc_coeff = sp.simplify(sp.Rational(1, 2) * sp.pi / sp.Rational(4, 5))
c0_coeff = sp.simplify(sp.Rational(1, 8) * sp.pi / 2)
assert Lc_coeff == sp.Rational(5, 8) * sp.pi
assert c0_coeff == sp.Rational(1, 16) * sp.pi
assert sp.simplify(Lc_coeff / c0_coeff) == 10
d01_trace = sum(
    (3 * (i == p) * (k == r) - (i == k) * (p == r) - (i == r) * (k == p))
    for i in (0, 1) for p in (0, 1) for k in (0, 1) for r in (0, 1)
    if i == p and k == r
)
assert d01_trace == 8
int_x0 = sp.integrate(sp.sqrt(1 - mu**2) * (1 + mu**2), (mu, 0, 1))
assert sp.simplify(int_x0 - sp.Rational(5, 16) * sp.pi) == 0
asp_eul_0 = sp.simplify((sp.Rational(1, 2) * sp.pi) / int_x0)
assert asp_eul_0 == sp.Rational(8, 5)
St_s, Fr_s, r_s = sp.symbols("St Fr r", positive=True)
ell_g_s = St_s**2 / Fr_s
tau_r_s = r_s**sp.Rational(2, 3)
t_g_s = r_s / (St_s / Fr_s)
assert sp.simplify(t_g_s / tau_r_s - (r_s / ell_g_s)**sp.Rational(1, 3) * (Fr_s**2 / St_s)**sp.Rational(1, 3)) == 0
h, mup = sp.symbols("h mu", positive=True)
D_expr = 3 - sp.Rational(9, 2) / mup * (h - (sp.Rational(1, 3) + mup / 6))**2
f1 = (D_expr - 2*h - 2) / (1 + h)
c = sp.Symbol("c", real=True)
f1_sub = sp.simplify(f1.subs(h, sp.Rational(1, 3) + c * mup))
f1_ser = sp.series(f1_sub, mup, 0, 2).removeO()
c_opt = sp.solve(sp.diff(f1_ser, c), c)[0]
gamma_Re_sym = sp.simplify(f1_ser.subs(c, c_opt) - sp.Rational(1, 4))
assert sp.simplify(gamma_Re_sym + sp.Rational(9, 128) * mup) == 0
cs_const = float((sp.Rational(5, 8) * sp.pi * sp.sqrt(3) / sp.Integer(15)**sp.Rational(1, 4)).evalf())
beta_ang = sp.beta(sp.Rational(1, 3), sp.Rational(3, 2)) + sp.beta(sp.Rational(4, 3), sp.Rational(3, 2))
K_ang = float((sp.pi / 2 * beta_ang).evalf())
ss = np.geomspace(1e-12, 1e8, 40000)
chk_s = np.trapezoid(ss**(-2/3) / (1.0 + ss**2), ss)
assert abs(chk_s - math.pi) / math.pi < 1e-3, chk_s
tt = np.linspace(0, 1, 20001)
uu = tt**3
chk_ang = math.pi * np.trapezoid(3.0 * tt * np.sqrt(1 - uu**2) * (1 + uu**2), tt)
assert abs(chk_ang - K_ang) / K_ang < 1e-5, (chk_ang, K_ang)
# Exact small-r smoothness (Taylor) microscale identities for C_drop(r_perp, z; ell_g)
dp_0 = sp.Rational(1, 4) * sp.integrate((1 - mu**4) * (1 - mu**2), (mu, -1, 1))
dz_0 = sp.Rational(1, 2) * sp.integrate((1 - mu**4) * mu**2, (mu, -1, 1))
assert dp_0 == sp.Rational(32, 105) and dz_0 == sp.Rational(4, 21)
assert sp.simplify(2 * int_zero / dp_0 - sp.Rational(21, 4)) == 0
assert sp.simplify(2 * int_zero / dz_0 - sp.Rational(42, 5)) == 0
taylor_asp_0 = float(sp.sqrt(dp_0 / dz_0).evalf())  # 2*sqrt(10)/5 = 1.264911
# As ell_g -> inf: C_drop(0) -> (pi/(2 ell_g)) I_1, -C_rr(0) -> (pi/(4 ell_g)) I_3, -C_zz(0) -> (4/(5 ell_g^2)) I_2
# => lambda_perp^2 -> 4 I_1 / I_3 (ell_g-independent!), lambda_z^2 -> (5*pi/4)*ell_g*(I_1/I_2) = 2 * ell_g * L_c^{Eul}
assert sp.simplify(2 * (sp.pi / 2) / (sp.Rational(4, 5)) - 2 * Lc_coeff) == 0
print("SymPy checks PASSED!")
print(f"  Exact Cauchy-Schwarz bound: Lc_Eul/eta <= {cs_const:.6f} * Re_lambda^(1/2)")
print(f"  Exact small-mu FV exponent: Delta_lam = -(9/64)*mu = {-9/64:.6f}*mu")
print(f"  Exact K41 angular constant K_ang = {K_ang:.6f} (check {chk_ang:.6f})")
print(f"  Exact Taylor smoothness ratio (ell_g=0): lambda_z/lambda_perp = 2*sqrt(10)/5 = {taylor_asp_0:.6f}")
OUT["symbolic"] = {
    "Lc_Eul_coeff": "5*pi/8",
    "Lc_Eul_x_coeff": "25*pi/64",
    "Lc_Eul_z_over_x_zero_gravity": 1.6,
    "taylor_z_over_perp_zero_gravity": taylor_asp_0,
    "taylor_perp_asym_formula": "sqrt(4*I_1/I_3)",
    "taylor_z_asym_formula": "sqrt(2*ell_g*L_c^{Eul})",
    "c0_coeff": "pi/16",
    "taylor_ratio_at_ell_g": "(Fr^2/St)^(1/3)",
    "cauchy_schwarz_const": cs_const,
    "fv_small_mu_Delta_lambda_over_mu": -9.0 / 64.0,
    "K_ang_drop_int": K_ang,
    "C_int_pure_K41_continuum": 2.0 * K_ang / (3.0 * math.pi),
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
# Helpers: Pope (2000) spectrum and exact droplet-flow quadrature
# ---------------------------------------------------------------------------
def pope_spectrum(x, xL, C_K=1.58, beta=5.2, c_eta=0.40):
    fL = ((x / xL) / np.sqrt((x / xL)**2 + 6.78))**(5.0 / 3.0 + 2.0)
    feta = np.exp(-beta * ((x**4 + c_eta**4)**0.25 - c_eta))
    return C_K * x**(-5.0 / 3.0) * fL * feta

def solve_pope_xL(ReL, x):
    target_EK = 1.5 * ReL / math.sqrt(15.0)
    lo, hi = 1e-8, 0.5
    for _ in range(44):
        mid = math.sqrt(lo * hi)
        E = pope_spectrum(x, mid)
        norm = 2.0 * np.trapezoid(x**2 * E, x)
        if np.trapezoid(E, x) / norm > target_EK:
            lo = mid
        else:
            hi = mid
    xL = math.sqrt(lo * hi)
    E_raw = pope_spectrum(x, xL)
    norm = float(2.0 * np.trapezoid(x**2 * E_raw, x))
    E = E_raw / norm
    return xL, E, norm

def exact_drop_integrals(x, E, ell_g, n_u=64):
    """Evaluate exact Lc_drop_int, Lc_drop_z, numerator Id, denominator C0, and I1."""
    ug, wug = np.polynomial.legendre.leggauss(n_u)
    a = x * ell_g
    umax = np.arctan(a)
    u = 0.5 * umax[:, None] * (ug[None, :] + 1.0)
    wu = 0.5 * umax[:, None] * wug[None, :]
    muv = np.tan(u) / a[:, None]
    C0_k = np.sum(wu * (1.0 - muv**4), axis=1) / a
    Id_k = np.sum(wu * np.sqrt(np.maximum(0.0, 1.0 - muv**2)) * (1.0 + muv**2), axis=1) / a
    I1 = float(np.trapezoid(x * E, x))
    C0 = float(np.trapezoid(x**2 * E * C0_k, x))
    Id = float(np.trapezoid(x * E * Id_k, x))
    return Id / C0, (0.5 * math.pi * I1) / C0, Id, C0, I1

def find_drop_crossover(x, E, n_u=64):
    """Find exact ell_g/eta (and Fr = eta/ell_g for St=1) where Lc_drop_int(ell_g) == ell_g."""
    lo, hi = 5.0, 30.0
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        Lc_d, _, _, _, _ = exact_drop_integrals(x, E, mid, n_u=n_u)
        if Lc_d > mid:
            lo = mid
        else:
            hi = mid
    eg_star = 0.5 * (lo + hi)
    Lc_d, Lz_d, _, _, _ = exact_drop_integrals(x, E, eg_star, n_u=n_u)
    return {
        "ell_g_star_eta": float(eg_star),
        "Fr_star_St1": float(1.0 / eg_star),
        "Lc_drop_z_at_star": float(Lz_d),
        "aspect_at_star": float(Lz_d / Lc_d),
    }

def exact_drop_profile(x, E, ell_g, r_perp_arr, z_arr, n_u=64):
    ug, wug = np.polynomial.legendre.leggauss(n_u)
    Cp = np.zeros_like(r_perp_arr, dtype=float)
    Cz = np.zeros_like(z_arr, dtype=float)
    wx = np.zeros_like(x)
    wx[0] = 0.5 * (x[1] - x[0])
    wx[-1] = 0.5 * (x[-1] - x[-2])
    wx[1:-1] = 0.5 * (x[2:] - x[:-2])
    k2Ew = wx * (x**2) * E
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
        umax = np.arctan(a)
        u = 0.5 * umax[:, None] * (ug[None, :] + 1.0)
        wu = 0.5 * umax[:, None] * wug[None, :]
        muv = np.tan(u) / a[:, None]
        s = np.sqrt(np.maximum(0.0, 1.0 - muv**2))
        ang = wu * (1.0 - muv**4) / a[:, None]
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

# ---------------------------------------------------------------------------
# 3. Buaria & Sreenivasan (2020) DNS spectra & Pope (2000) Eulerian comparison
# ---------------------------------------------------------------------------
buaria_specs = [(140, 0.011), (240, 0.010), (390, 0.005), (650, 0.0025), (1300, 0.0015)]
buaria_rows = []
for R, kmin_clean in buaria_specs:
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
    # Finite-R_lambda Pope low-k rolloff completion (f_L with C_K = 1.58)
    xL_R, _, _ = solve_pope_xL(R, x_grid)
    fL_ir = ((ke_ir / xL_R) / np.sqrt((ke_ir / xL_R)**2 + 6.78))**(5.0 / 3.0 + 2.0)
    i1_fL = i1_obs + float(np.trapezoid(ke_ir**(-2/3) * 1.58 * fL_ir, ke_ir))
    i2_fL = i2_obs + float(np.trapezoid(ke_ir**(1/3) * 1.58 * fL_ir, ke_ir))
    Lc_fL = (5 * math.pi / 8) * i1_fL / i2_fL

    # Pure-K41 large-R_lambda estimates (C_K = 1.58, plus sensitivity C_K = 1.50, 1.70 on [1e-6, ke[0]])
    i1_k41 = i1_obs + float(np.trapezoid(ke_ir**(-2/3) * 1.58, ke_ir))
    i2_k41 = i2_obs + float(np.trapezoid(ke_ir**(1/3) * 1.58, ke_ir))
    Lc_k41 = (5 * math.pi / 8) * i1_k41 / i2_k41
    Lc_k150 = (5 * math.pi / 8) * (i1_obs + float(np.trapezoid(ke_ir**(-2/3)*1.50, ke_ir))) / (i2_obs + float(np.trapezoid(ke_ir**(1/3)*1.50, ke_ir)))
    Lc_k170 = (5 * math.pi / 8) * (i1_obs + float(np.trapezoid(ke_ir**(-2/3)*1.70, ke_ir))) / (i2_obs + float(np.trapezoid(ke_ir**(1/3)*1.70, ke_ir)))

    # Intermittency IR slope mu_E = 0.036 anchored at [0.018, 0.035]
    yc_a = float(np.median(yc[(ke >= 0.018) & (ke <= 0.035)]))
    i1_mf = i1_obs + float(np.trapezoid(ke_ir**(-2/3) * yc_a * (ke_ir / 0.025)**(-0.036), ke_ir))
    i2_mf = i2_obs + float(np.trapezoid(ke_ir**(1/3) * yc_a * (ke_ir / 0.025)**(-0.036), ke_ir))
    Lc_mf = (5 * math.pi / 8) * i1_mf / i2_mf

    # Analytical k -> 0 IR-continuation check (removing the k_ir*eta = 1e-6 lower integration floor)
    k0 = float(ke[0])
    Lc_k150_k0 = (5 * math.pi / 8) * (i1_obs + 1.50 * 3.0 * k0**(1.0/3.0)) / (i2_obs + 1.50 * 0.75 * k0**(4.0/3.0))
    Lc_k158_k0 = (5 * math.pi / 8) * (i1_obs + 1.58 * 3.0 * k0**(1.0/3.0)) / (i2_obs + 1.58 * 0.75 * k0**(4.0/3.0))
    Lc_k170_k0 = (5 * math.pi / 8) * (i1_obs + 1.70 * 3.0 * k0**(1.0/3.0)) / (i2_obs + 1.70 * 0.75 * k0**(4.0/3.0))
    _mu_ir = 0.036
    Lc_mf_k0 = (5 * math.pi / 8) * (
        i1_obs + yc_a * (0.025**_mu_ir) * k0**(1.0/3.0 - _mu_ir) / (1.0/3.0 - _mu_ir)
    ) / (
        i2_obs + yc_a * (0.025**_mu_ir) * k0**(4.0/3.0 - _mu_ir) / (4.0/3.0 - _mu_ir)
    )

    # Matched high-k windows
    mh = (ke >= 0.015) & (ke <= 2.89)
    Lc_hi = (5 * math.pi / 8) * float(np.trapezoid(ke[mh]*Es[mh], ke[mh]) / np.trapezoid(ke[mh]**2*Es[mh], ke[mh]))
    md = (ke >= 0.1) & (ke <= 2.89)
    Lc_d = (5 * math.pi / 8) * float(np.trapezoid(ke[md]*Es[md], ke[md]) / np.trapezoid(ke[md]**2*Es[md], ke[md]))
    m1 = ke >= 1.0
    diss_gt1 = 2.0 * float(np.trapezoid(ke[m1]**2 * Es[m1], ke[m1])) / d_obs
    i1_gt1   = float(np.trapezoid(ke[m1] * Es[m1], ke[m1])) / i1_k41
    deficit_pred = (5 * math.pi / 8) * 2.0 * 3.0 * 1.58 * (ke[0]**(1.0 / 3.0))
    buaria_rows.append({
        "R_lambda": R, "keta_min": float(ke[0]), "keta_max": float(ke[-1]),
        "E_comp_at_0015": float(np.interp(0.015, ke, yc)),
        "diss_obs": d_obs, "Lc_raw": Lc_raw, "Lc_fL_158": Lc_fL,
        "Lc_K41_158": Lc_k41, "Lc_K41_150": Lc_k150, "Lc_K41_170": Lc_k170,
        "Lc_MF_036": Lc_mf, "Lc_015_289": Lc_hi, "Lc_100_289": Lc_d,
        "Lc_K41_150_exact_k0": Lc_k150_k0, "Lc_K41_158_exact_k0": Lc_k158_k0,
        "Lc_K41_170_exact_k0": Lc_k170_k0, "Lc_MF_036_exact_k0": Lc_mf_k0,
        "diss_frac_gt1": diss_gt1, "I1_frac_gt1": i1_gt1,
        "IR_deficit_obs": Lc_k41 - Lc_raw, "IR_deficit_K41_pred": deficit_pred,
    })

OUT["buaria2020_spectra"] = buaria_rows
_R = np.array([r["R_lambda"] for r in buaria_rows], dtype=float)
_lr = np.log(_R)
_ke0 = np.array([r["keta_min"] for r in buaria_rows], dtype=float)
buaria_fits = {}
print("\n=== Buaria & Sreenivasan (2020) Eulerian L_c/eta fits (R_lambda = 140..1300) ===")
for col in ["Lc_raw", "Lc_fL_158", "Lc_K41_158", "Lc_K41_150", "Lc_K41_170", "Lc_MF_036", "Lc_015_289", "Lc_100_289"]:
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
print(f"  IR deficit fit Lc_raw = {_a_k:.3f} + ({_b_k:.2f})*keta_min^(1/3) [K41 pred={buaria_fits['raw_vs_kmin_cbrt']['K41_coeff_pred']:.2f}, max_resid={buaria_fits['raw_vs_kmin_cbrt']['max_abs_resid']:.3f}]")
OUT["buaria2020_fits"] = buaria_fits

# Corresponding St = 1 Froude-number thresholds Fr_max = eta / max(L_c^{Eul}) across R_lambda = 140..1300
fr_thresh = {}
for key in ["Lc_K41_150", "Lc_K41_158", "Lc_K41_170", "Lc_MF_036",
            "Lc_K41_150_exact_k0", "Lc_K41_158_exact_k0", "Lc_K41_170_exact_k0", "Lc_MF_036_exact_k0"]:
    vals = [r[key] for r in buaria_rows]
    vmax = max(vals)
    fr_thresh[key] = {"min_Lc": float(min(vals)), "max_Lc": float(vmax), "Fr_threshold_St1": float(1.0 / vmax)}
OUT["buaria2020_Fr_thresholds"] = fr_thresh
print("  B&S20 Eulerian Fr thresholds (St=1, 1/max Lc): "
      f"K41(1.58)={fr_thresh['Lc_K41_158']['Fr_threshold_St1']:.4f} (k->0: {fr_thresh['Lc_K41_158_exact_k0']['Fr_threshold_St1']:.4f}), "
      f"K41(1.70)={fr_thresh['Lc_K41_170']['Fr_threshold_St1']:.4f}, "
      f"MF(0.036)={fr_thresh['Lc_MF_036']['Fr_threshold_St1']:.4f} (k->0: {fr_thresh['Lc_MF_036_exact_k0']['Fr_threshold_St1']:.4f})")

print("\n=== Buaria & Sreenivasan (2020) NDR tail sensitivity (K41-completed R1300) ===")
d13 = np.loadtxt(DATA_DIR / "buaria2020_R1300.csv", delimiter=",", skiprows=1)
m13 = (d13[:, 0] >= 0.0015) & (d13[:, 1] <= 5.0) & (d13[:, 1] >= 1e-10)
ke13, yc13 = d13[m13, 0], d13[m13, 1]
ke13, idx13 = np.unique(ke13, return_index=True)
yc13 = yc13[idx13]
y1 = float(np.interp(1.0, ke13, yc13))
p1 = float(np.interp(1.05, ke13, yc13)); m1v = float(np.interp(0.95, ke13, yc13))
phi1 = (math.log(p1) - math.log(m1v)) / (math.log(1.05) - math.log(0.95))
ke_lo = ke13[ke13 <= 1.0]
yc_lo = yc13[ke13 <= 1.0]
ke_ir = np.geomspace(1e-6, ke_lo[0], 4000)
ke_hi = np.geomspace(1.0, 20.0, 4000)
ndr_sens = []
for gam in [1.0, 0.67, 0.50, 0.36, 0.25]:
    beta = -phi1 / gam
    yc_hi = y1 * np.exp(-beta * (ke_hi**gam - 1.0))
    i1 = float(np.trapezoid(ke_ir**(-2/3)*1.58, ke_ir) + np.trapezoid(ke_lo**(-2/3)*yc_lo, ke_lo) + np.trapezoid(ke_hi**(-2/3)*yc_hi, ke_hi))
    i2 = float(np.trapezoid(ke_ir**(1/3)*1.58, ke_ir)  + np.trapezoid(ke_lo**(1/3)*yc_lo, ke_lo)  + np.trapezoid(ke_hi**(1/3)*yc_hi, ke_hi))
    lc = (5 * math.pi / 8) * i1 / i2
    ndr_sens.append({"gamma_NDR": gam, "beta": beta, "diss_tot": 2.0*i2, "Lc_Eul_eta": lc})
    print(f"  gamma={gam:.2f}, beta={beta:.2f}: 2*I2={2*i2:.4f}, Lc_Eul/eta={lc:.3f}")
OUT["ndr_tail_sensitivity"] = ndr_sens

# Pope (2000) Eulerian table and effective finite-R_lambda slopes
pope_rows = []
for ReL in [14, 20, 32, 46, 58, 70, 140, 240, 390, 650, 1300, 10000]:
    xL, E, _ = solve_pope_xL(ReL, x_grid)
    I1 = float(np.trapezoid(x_grid * E, x_grid))
    I2 = float(np.trapezoid(x_grid**2 * E, x_grid))
    pope_rows.append({"R_lambda": ReL, "xL": xL, "Lc_Eul_eta": (5*math.pi/8)*I1/I2, "c0": (math.pi/16)*I1/I2})
OUT["pope_Lc_Eul"] = pope_rows

p_140_1300 = [r for r in pope_rows if 140 <= r["R_lambda"] <= 1300]
_pR = np.array([r["R_lambda"] for r in p_140_1300], dtype=float)
_pL = np.array([r["Lc_Eul_eta"] for r in p_140_1300], dtype=float)
b_pope_140_1300, _ = np.polyfit(np.log(_pR), np.log(_pL), 1)
ep_pope_140_1300 = math.log(_pL[-1] / _pL[0]) / math.log(_pR[-1] / _pR[0])
p_20_70 = [r for r in pope_rows if 20 <= r["R_lambda"] <= 70]
b_pope_20_70, _ = np.polyfit(np.log([r["R_lambda"] for r in p_20_70]), np.log([r["Lc_Eul_eta"] for r in p_20_70]), 1)

# Pope Re_lambda -> inf (xL = 1e-10)
x_hi = np.geomspace(1e-12, 15.0, 7000)
xL_7 = 1e-10
fL_7 = ((x_hi/xL_7)/np.sqrt((x_hi/xL_7)**2 + 6.78))**(5.0/3.0 + 2.0)
E_7 = 1.58 * x_hi**(-5.0/3.0) * fL_7 * np.exp(-5.2*((x_hi**4 + 0.40**4)**0.25 - 0.40))
E_7 /= (2.0 * np.trapezoid(x_hi**2 * E_7, x_hi))
c0_7 = (math.pi/16.0) * float(np.trapezoid(x_hi*E_7, x_hi) / np.trapezoid(x_hi**2*E_7, x_hi))
C_K_7 = float(np.median((E_7 * x_hi**(5.0/3.0))[(x_hi >= 1e-6) & (x_hi <= 1e-2)]))
C_int_7 = C_K_7 * K_ang / (4.0 * c0_7)

# Local effective Pope exponent d ln(L_c^{Eul}/eta) / d ln(R_lambda)
pope_local_slopes = []
for Rloc in [35, 70, 140, 240, 390, 650, 1300, 3000, 10000]:
    _, E0, _ = solve_pope_xL(Rloc, x_grid)
    _, Ep, _ = solve_pope_xL(Rloc * 1.05, x_grid)
    _, Em, _ = solve_pope_xL(Rloc / 1.05, x_grid)
    lc0 = (5*math.pi/8) * float(np.trapezoid(x_grid*E0, x_grid) / np.trapezoid(x_grid**2*E0, x_grid))
    lcp = (5*math.pi/8) * float(np.trapezoid(x_grid*Ep, x_grid) / np.trapezoid(x_grid**2*Ep, x_grid))
    lcm = (5*math.pi/8) * float(np.trapezoid(x_grid*Em, x_grid) / np.trapezoid(x_grid**2*Em, x_grid))
    pope_local_slopes.append({
        "R_lambda": Rloc, "Lc_Eul_eta": lc0,
        "local_dlnLc_dlnR": float((math.log(lcp) - math.log(lcm)) / (2.0 * math.log(1.05))),
    })

OUT["pope_fits"] = {
    "slope_OLS_140_1300": float(b_pope_140_1300),
    "slope_endpoint_140_1300": float(ep_pope_140_1300),
    "slope_OLS_20_70": float(b_pope_20_70),
    "Lc_Eul_inf_xL1e-10": float(10.0 * c0_7),
    "c0_inf_xL1e-10": float(c0_7),
    "local_effective_slopes": pope_local_slopes,
}
print(f"\nPope (2000) R_lambda=140..1300: Lc_Eul/eta={_pL[0]:.3f} -> {_pL[-1]:.3f}, OLS slope={b_pope_140_1300:+.4f}, endpoint={ep_pope_140_1300:+.4f}; R->inf asymptote={10*c0_7:.3f}")

# ---------------------------------------------------------------------------
# 4. Exact finite-Fr & asymptotic droplet-flow correlation lengths (Eq. real)
# ---------------------------------------------------------------------------
print("\n=== Linearized droplet-flow L_c^(drop,int) on Pope Re_lambda = 10^4 ===")
xL_10k, E_10k, norm_10k = solve_pope_xL(10000, x_grid)
I1_10k = float(np.trapezoid(x_grid * E_10k, x_grid))
I2_10k = float(np.trapezoid(x_grid**2 * E_10k, x_grid))
c0_10k = (math.pi / 16.0) * I1_10k / I2_10k
Lc_eul_10k = 10.0 * c0_10k
# Use post-normalization inertial-range Kolmogorov constant C_K_eff (correcting pre-norm 1.58 by 1/norm_10k)
C_K_eff_10k = float(np.median((E_10k * x_grid**(5.0 / 3.0))[(x_grid >= 1e-3) & (x_grid <= 2e-2)]))
C_int_10k = C_K_eff_10k * K_ang / (4.0 * c0_10k)
print(f"  Pope R=10^4: norm={norm_10k:.5f}, C_K_eff={C_K_eff_10k:.5f}, c0={c0_10k:.5f}, C_int(10^4)={C_int_10k:.5f}, C_int(inf)={C_int_7:.5f}")

drop_rows = []
for ell_g in [0.0, 10.0, 12.0, 14.0, 15.0, 16.0, 20.0, 30.0, 50.0, 100.0, 300.0, 1000.0, 3000.0]:
    if ell_g == 0.0:
        Lc_drp, Lc_z = 0.625 * Lc_eul_10k, Lc_eul_10k
        row = {
            "Re_lambda": 10000, "ell_g_over_eta": 0.0, "Fr_St1": float("nan"),
            "Lc_drop_int_eta": Lc_drp, "Lc_drop_z_eta": Lc_z,
            "aspect_z_over_int": 1.6, "aspect_excess_over_eul": 1.0,
            "Lc_drop_int_over_ell_g": float("nan"),
            "Lc_drop_int_over_ell_g_23": float("nan"),
            "asym_Cint_10k": float("nan"), "ratio_to_asym_10k": float("nan"),
            "asym_Cint_inf": float("nan"), "ratio_to_asym_inf": float("nan"),
            "Id_over_Id_asym": float("nan"), "C0_over_C0_asym": float("nan"),
        }
    else:
        Lc_drp, Lc_z, Id, C0, I1 = exact_drop_integrals(x_grid, E_10k, ell_g, n_u=64)
        asym_10k = C_int_10k * (ell_g**(2.0 / 3.0))
        asym_inf = C_int_7 * (ell_g**(2.0 / 3.0))
        Id_as = C_K_eff_10k * K_ang * (ell_g**(-1.0 / 3.0))
        C0_as = (0.5 * math.pi / ell_g) * I1
        row = {
            "Re_lambda": 10000, "ell_g_over_eta": ell_g, "Fr_St1": 1.0 / ell_g,
            "Lc_drop_int_eta": Lc_drp, "Lc_drop_z_eta": Lc_z,
            "aspect_z_over_int": Lc_z / Lc_drp,
            "aspect_excess_over_eul": (Lc_z / Lc_drp) / 1.6,
            "Lc_drop_int_over_ell_g": Lc_drp / ell_g,
            "Lc_drop_int_over_ell_g_23": Lc_drp / (ell_g**(2.0 / 3.0)),
            "asym_Cint_10k": asym_10k, "ratio_to_asym_10k": Lc_drp / asym_10k,
            "asym_Cint_inf": asym_inf, "ratio_to_asym_inf": Lc_drp / asym_inf,
            "Id_over_Id_asym": Id / Id_as, "C0_over_C0_asym": C0 / C0_as,
        }
        print(f"  ell_g={ell_g:6.0f} (Fr={1/ell_g:.4f}): Lc_d={Lc_drp:7.2f}, Lc_d/ell_g={Lc_drp/ell_g:.4f}, "
              f"Lz={Lc_z:8.2f}, aspect={Lc_z/Lc_drp:5.2f}, Lc_d/asym10k={Lc_drp/asym_10k:.3f} (inf:{Lc_drp/asym_inf:.3f})")
    drop_rows.append(row)

OUT["drop_corr_pope_10k"] = drop_rows
OUT["C_K_eff_pope_10k"] = C_K_eff_10k
OUT["C_int_K41_analytical_at_10k"] = C_int_10k
OUT["C_int_K41_analytical_inf"] = C_int_7

# Exact full-3D gradient trace sum_{i,j} <d_j v_i(0) d_j v_i(x)> on Pope Re_lambda = 10^4
# Exact closed-form angular kernels: int_0^1 dmu/(1+a^2 mu^2) = atan(a)/a and
# int_0^1 dmu/(sqrt(1-mu^2)(1+a^2 mu^2)) = pi/(2 sqrt(1+a^2)); zero-gravity aspect ratio = 1.00.
from scipy.special import beta as sp_beta
C_int_3d_10k = C_K_eff_10k * math.pi * float(sp_beta(1.0 / 3.0, 0.5)) / (8.0 * c0_10k)
drop_3d_rows = []
for ell_g in [15.0, 20.0, 30.0, 50.0, 100.0, 1000.0]:
    aa = x_grid * ell_g
    C0_a = 2.0 * float(np.trapezoid(x_grid**2 * E_10k * (np.arctan(aa) / aa), x_grid))
    Id_a = 2.0 * float(np.trapezoid(x_grid * E_10k * (0.5 * math.pi / np.sqrt(1.0 + aa**2)), x_grid))
    Ld_a = Id_a / C0_a
    Lz_a = math.pi * I1_10k / C0_a
    drop_3d_rows.append({
        "ell_g_over_eta": ell_g, "Fr_St1": 1.0 / ell_g,
        "Lc_drop_all_eta": Ld_a, "Lc_drop_all_over_ell_g": Ld_a / ell_g,
        "Lz_drop_all_eta": Lz_a, "aspect_3d": Lz_a / Ld_a,
        "C_int_3d": C_int_3d_10k,
    })
# Bisect exact 3D-trace crossover ell_g* where Lc_drop_all == ell_g
_lo3, _hi3 = 10.0, 40.0
for _ in range(42):
    _m3 = 0.5 * (_lo3 + _hi3)
    _aa = x_grid * _m3
    _ld = float(np.trapezoid(x_grid * E_10k * (0.5 * math.pi / np.sqrt(1.0 + _aa**2)), x_grid)) / float(np.trapezoid(x_grid**2 * E_10k * (np.arctan(_aa) / _aa), x_grid))
    if _ld > _m3: _lo3 = _m3
    else: _hi3 = _m3
_eg3 = 0.5 * (_lo3 + _hi3)
OUT["drop_corr_3d_trace_pope_10k"] = drop_3d_rows
OUT["drop_crossover_3d_trace_pope_10k"] = {"ell_g_star_eta": float(_eg3), "Fr_star_St1": float(1.0 / _eg3), "C_int_3d": float(C_int_3d_10k)}
print(f"  Full 3D trace (Pope 10^4): C_int_3d={C_int_3d_10k:.4f}, at Fr=0.05 Lc_all/ell_g={drop_3d_rows[1]['Lc_drop_all_over_ell_g']:.4f}, crossover ell_g*={_eg3:.2f} (Fr*={1/_eg3:.4f})")

# Exact Fr_* crossover where Lc_drop_int / ell_g == 1
crossovers = {
    "pope_10k": find_drop_crossover(x_grid, E_10k, n_u=64),
    "pope_inf_xL1e-10": find_drop_crossover(x_hi, E_7, n_u=96),
}
Lc_d20_inf, Lz_d20_inf, _, _, _ = exact_drop_integrals(x_hi, E_7, 20.0, n_u=96)
crossovers["pope_inf_xL1e-10"]["Lc_drop_int_over_ell_g_at_Fr005"] = float(Lc_d20_inf / 20.0)
print(f"  Crossover Lc_drop_int==ell_g: Pope 10^4 ell_g={crossovers['pope_10k']['ell_g_star_eta']:.3f} (Fr={crossovers['pope_10k']['Fr_star_St1']:.5f}); "
      f"Pope inf ell_g={crossovers['pope_inf_xL1e-10']['ell_g_star_eta']:.3f} (Fr={crossovers['pope_inf_xL1e-10']['Fr_star_St1']:.5f}, at Fr=0.05: {Lc_d20_inf/20:.4f})")

# Half-maximum, 1/e, and small-r Taylor smoothness scales of C_drop (Pope R=10^4)
print("\n=== Scale hierarchy (Taylor, half-max, 1/e) of C_drop (Pope R=10^4) ===")
def level_width(r_arr, c_norm, level):
    idx = np.where(c_norm <= level)[0]
    if len(idx) == 0:
        return float("nan")
    i = int(idx[0])
    if i == 0:
        return float(r_arr[0])
    t = (level - c_norm[i - 1]) / (c_norm[i] - c_norm[i - 1])
    return float(r_arr[i - 1] + t * (r_arr[i] - r_arr[i - 1]))

x_hw = np.geomspace(1e-6, 15.0, 2000)
_, E_hw, _ = solve_pope_xL(10000, x_hw)
I3_10k = float(np.trapezoid(x_grid**3 * E_10k, x_grid))
I4_10k = float(np.trapezoid(x_grid**4 * E_10k, x_grid))
lam_perp_asym_10k = math.sqrt(4.0 * I1_10k / I3_10k)
ug_t, wug_t = np.polynomial.legendre.leggauss(64)
hw_rows = []
for ell_g in [0.0, 15.0, 20.0, 30.0, 50.0, 100.0, 1000.0]:
    rp_arr = np.linspace(0.5, 28.0, 111)
    z_max = max(25.0, 2.5 * ell_g)
    z_arr = np.linspace(0.5, z_max, 140) if ell_g <= 100 else np.geomspace(1.0, z_max, 140)
    Cp, Cz = exact_drop_profile(x_hw, E_hw, ell_g, rp_arr, z_arr, n_u=64)
    rp_h = level_width(rp_arr, Cp, 0.5)
    z_h = level_width(z_arr, Cz, 0.5)
    rp_e = level_width(rp_arr, Cp, math.exp(-1.0))
    z_e = level_width(z_arr, Cz, math.exp(-1.0))
    if ell_g == 0.0:
        lam_p = math.sqrt(21.0 / 4.0 * I2_10k / I4_10k)
        lam_z = math.sqrt(42.0 / 5.0 * I2_10k / I4_10k)
    else:
        aa = x_grid * ell_g
        umax = np.arctan(aa)
        u = 0.5 * umax[:, None] * (ug_t[None, :] + 1.0)
        wu = 0.5 * umax[:, None] * wug_t[None, :]
        muv = np.tan(u) / aa[:, None]
        C0_t = float(np.trapezoid(x_grid**2 * E_10k * (np.sum(wu * (1.0 - muv**4), axis=1) / aa), x_grid))
        Crr_t = 0.5 * float(np.trapezoid(x_grid**4 * E_10k * (np.sum(wu * (1.0 - muv**4) * (1.0 - muv**2), axis=1) / aa), x_grid))
        Czz_t = float(np.trapezoid(x_grid**4 * E_10k * (np.sum(wu * (1.0 - muv**4) * (muv**2), axis=1) / aa), x_grid))
        lam_p = math.sqrt(2.0 * C0_t / Crr_t)
        lam_z = math.sqrt(2.0 * C0_t / Czz_t)
    hw_rows.append({
        "ell_g": ell_g,
        "lambda_perp_taylor": lam_p, "lambda_z_taylor": lam_z,
        "lambda_perp_over_ell_g": lam_p / ell_g if ell_g > 0 else float("nan"),
        "r_perp_half": rp_h, "z_half": z_h, "z_half_over_r_half": z_h / rp_h,
        "r_perp_half_over_ell_g": rp_h / ell_g if ell_g > 0 else float("nan"),
        "r_perp_1e": rp_e, "z_1e": z_e, "z_1e_over_r_1e": z_e / rp_e,
        "r_perp_1e_over_ell_g": rp_e / ell_g if ell_g > 0 else float("nan"),
    })
    print(f"  ell_g={ell_g:6.0f}: lam_p={lam_p:.3f}, r_1/2={rp_h:.3f}, r_1/e={rp_e:.3f} | lam_z={lam_z:.2f}, z_1/2={z_h:.2f}, z_1/e={z_e:.2f}")
OUT["drop_half_widths_pope_10k"] = hw_rows
OUT["lambda_perp_taylor_asym_pope_10k"] = lam_perp_asym_10k

# Asymptotic K41 convergence tests: Pope xL=1e-10 AND pure K41 on [1e-12, 1]
print(f"\n=== Exact K41 asymptotic test (Pope xL=1e-10, c0={c0_7:.5f}, C_K={C_K_7:.5f}, C_int={C_int_7:.5f}) ===")
asym_test = []
for ell_g in [20.0, 100.0, 1000.0, 10000.0, 100000.0, 1000000.0]:
    Lc_drp, Lc_z, _, _, _ = exact_drop_integrals(x_hi, E_7, ell_g, n_u=96)
    asym_test.append({
        "ell_g": ell_g, "Lc_drop_int_eta": Lc_drp, "Lc_drop_int_over_ell_g": Lc_drp / ell_g,
        "Lc_drop_int_over_ell_g_23": Lc_drp / ell_g**(2/3),
        "C_int_theory": C_int_7, "ratio_to_theory": Lc_drp / (C_int_7 * ell_g**(2/3)),
        "Lz_over_ell_g": Lc_z / ell_g,
    })
    print(f"  ell_g={ell_g:8.0f}: int/ell_g={Lc_drp/ell_g:.4f}, int/ell_g^(2/3)={Lc_drp/ell_g**(2/3):.5f} (ratio={Lc_drp/(C_int_7*ell_g**(2/3)):.4f}), Lz/ell_g={Lc_z/ell_g:.4f}")
OUT["drop_asym_test_xL1e-10"] = asym_test

# Pure K41 spectrum on [1e-12, 1] (20,000 points)
x_pk = np.geomspace(1e-12, 1.0, 20000)
E_pk = x_pk**(-5.0 / 3.0)
I1_pk = float(np.trapezoid(x_pk * E_pk, x_pk))
I2_pk = float(np.trapezoid(x_pk**2 * E_pk, x_pk))
E_pk /= (2.0 * I2_pk)
c0_pk = (math.pi / 16.0) * I1_pk / I2_pk
C_int_pk_disc = (1.0 / (2.0 * I2_pk)) * K_ang / (4.0 * c0_pk)
pure_k41_rows = []
for ell_g in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7]:
    Lc_drp, Lc_z, _, _, _ = exact_drop_integrals(x_pk, E_pk, ell_g, n_u=96)
    pure_k41_rows.append({
        "ell_g": ell_g, "C_int_disc": C_int_pk_disc,
        "ratio_to_theory": Lc_drp / (C_int_pk_disc * ell_g**(2.0 / 3.0)),
    })
OUT["drop_asym_test_pure_k41"] = pure_k41_rows
print(f"Pure K41 [1e-12,1]: C_int_cont={2*K_ang/(3*math.pi):.6f}, disc={C_int_pk_disc:.6f}, ratios={[round(r['ratio_to_theory'],4) for r in pure_k41_rows]}")

# Direct C_drop on ALL 5 Buaria & Sreenivasan (2020) spectra (finite-R f_L + K41 IR at R=1300)
print("\n=== Direct C_drop on Buaria & Sreenivasan (2020) R_lambda=140..1300 (finite-R f_L IR) ===")
buaria_drop = []
for R, kmin_clean in buaria_specs:
    d = np.loadtxt(DATA_DIR / f"buaria2020_R{R}.csv", delimiter=",", skiprows=1)
    m = (d[:, 0] >= kmin_clean) & (d[:, 1] <= 5.0) & (d[:, 1] >= 1e-10)
    ke, Es = d[m, 0], d[m, 2]
    ke, idx = np.unique(ke, return_index=True)
    Es = Es[idx]
    xL_R, _, _ = solve_pope_xL(R, x_grid)
    ke_ir = np.geomspace(1e-6, ke[0], 1000)
    fL_ir = ((ke_ir / xL_R) / np.sqrt((ke_ir / xL_R)**2 + 6.78))**(5.0 / 3.0 + 2.0)
    E_ir = 1.58 * ke_ir**(-5.0 / 3.0) * fL_ir
    kx = np.concatenate([ke_ir[:-1], ke])
    Ex = np.concatenate([E_ir[:-1], Es])
    Ex /= (2.0 * np.trapezoid(kx**2 * Ex, kx))
    crossovers[f"buaria_R{R}_fL"] = find_drop_crossover(kx, Ex, n_u=64)
    for ell_g in [15.0, 20.0, 30.0, 50.0, 100.0]:
        Lc_drp, Lc_z, _, _, _ = exact_drop_integrals(kx, Ex, ell_g, n_u=64)
        buaria_drop.append({
            "ell_g": ell_g, "Fr_St1": 1.0 / ell_g, "R_lambda": R,
            "Lc_drop_int_eta": Lc_drp, "Lc_drop_z_eta": Lc_z,
            "Lc_drop_int_over_ell_g": Lc_drp / ell_g,
            "aspect": Lc_z / Lc_drp, "aspect_excess_over_eul": (Lc_z / Lc_drp) / 1.6,
        })
    # K41-completed large-R_lambda estimate on R=1300
    if R == 1300:
        E_ir_k = 1.58 * ke_ir**(-5.0 / 3.0)
        Ex_k = np.concatenate([E_ir_k[:-1], Es])
        norm_k = float(2.0 * np.trapezoid(kx**2 * Ex_k, kx))
        Ex_k /= norm_k
        c0_bs1300_k = (math.pi / 16.0) * float(np.trapezoid(kx * Ex_k, kx) / np.trapezoid(kx**2 * Ex_k, kx))
        C_K_eff_bs = 1.58 / norm_k
        C_int_bs1300 = C_K_eff_bs * K_ang / (4.0 * c0_bs1300_k)
        crossovers["buaria_R1300_K41_IR"] = find_drop_crossover(kx, Ex_k, n_u=64)
        bs1300_k_rows = []
        for ell_g in [15.0, 20.0, 30.0, 50.0, 100.0, 300.0, 1000.0]:
            Lc_drp, Lc_z, _, _, _ = exact_drop_integrals(kx, Ex_k, ell_g, n_u=64)
            asym_bs = C_int_bs1300 * (ell_g**(2.0 / 3.0))
            bs1300_k_rows.append({
                "ell_g": ell_g, "Fr_St1": 1.0 / ell_g,
                "Lc_drop_int_eta": Lc_drp, "Lc_drop_z_eta": Lc_z,
                "Lc_drop_int_over_ell_g": Lc_drp / ell_g,
                "aspect": Lc_z / Lc_drp,
                "C_int_bs1300": C_int_bs1300,
                "ratio_to_asym": Lc_drp / asym_bs,
            })
        OUT["drop_corr_buaria_R1300_K41_IR"] = bs1300_k_rows
        print(f"  B&S20 R=1300 (K41 IR): C_int={C_int_bs1300:.4f}, Fr*={crossovers['buaria_R1300_K41_IR']['Fr_star_St1']:.4f} (ell_g*={crossovers['buaria_R1300_K41_IR']['ell_g_star_eta']:.2f}), "
              f"at Fr=0.05: Lc_d/ell_g={bs1300_k_rows[1]['Lc_drop_int_over_ell_g']:.4f} (ratio to asym={bs1300_k_rows[1]['ratio_to_asym']:.3f})")

for r in buaria_drop:
    if r["ell_g"] in (20.0, 30.0, 100.0):
        print(f"  ell_g={r['ell_g']:5.0f}, R={r['R_lambda']:4d}: Lc_d={r['Lc_drop_int_eta']:6.2f}, Lc_z={r['Lc_drop_z_eta']:7.2f}, aspect={r['aspect']:5.2f}, int/ell_g={r['Lc_drop_int_over_ell_g']:.3f}")

OUT["drop_corr_buaria"] = buaria_drop
OUT["drop_crossover_Fr"] = crossovers

# ---------------------------------------------------------------------------
# 5. IBC16 parameter-grid evaluation (Fr = 0.052, St in {0.3,0.5,1,3}, R = 90..10^4)
#    and intermittency-tilt sensitivity (E(k) ~ k^(-5/3 - mu_E), mu_E = 0.036)
# ---------------------------------------------------------------------------
print("\n=== Linearized L_c^(drop,int)/g*tau^2 across IBC16 (Fr=0.052) parameter grid (Pope) ===")
ibc_grid = []
for R in [90, 147, 230, 398, 10000]:
    _, E_R, _ = solve_pope_xL(R, x_grid)
    for St in [0.3, 0.5, 1.0, 3.0]:
        ell_g = (St ** 2) / 0.052
        Lc_d, Lc_z, _, _, _ = exact_drop_integrals(x_grid, E_R, ell_g, n_u=64)
        ibc_grid.append({
            "R_lambda": R, "St": St, "Fr": 0.052, "ell_g_over_eta": ell_g,
            "Lc_drop_int_eta": Lc_d, "Lc_drop_z_eta": Lc_z,
            "Lc_drop_int_over_ell_g": Lc_d / ell_g, "aspect": Lc_z / Lc_d,
        })
for St in [0.3, 0.5, 1.0, 3.0]:
    sub = [r for r in ibc_grid if r["St"] == St]
    vals = ", ".join([f"R={r['R_lambda']}:{r['Lc_drop_int_over_ell_g']:.3f}(asp {r['aspect']:.2f})" for r in sub])
    print(f"  St={St:g} (ell_g/eta={sub[0]['ell_g_over_eta']:6.2f}): {vals}")
OUT["ibc2016_param_grid_Lc_drop"] = ibc_grid

# Intermittency-tilt check: E(k) ~ k^(-5/3 - mu_E) => L_c^(drop,int)/eta ~ ell_g^(2/3 + mu_E)
mu_E = 0.036
alpha_t = 2.0 / 3.0 + mu_E
K_ang_muE = float(
    (math.pi / (4.0 * math.cos(0.5 * math.pi * alpha_t)))
    * (math.gamma(0.5 * alpha_t) * math.gamma(1.5) / math.gamma(0.5 * alpha_t + 1.5)
       + math.gamma(0.5 * alpha_t + 1.0) * math.gamma(1.5) / math.gamma(0.5 * alpha_t + 2.5))
)
E_pk_mu = x_pk ** (-5.0 / 3.0 - mu_E)
E_pk_mu /= (2.0 * np.trapezoid(x_pk**2 * E_pk_mu, x_pk))
I1_pk_mu = float(np.trapezoid(x_pk * E_pk_mu, x_pk))
C_K_pk_mu = float(E_pk_mu[0] * x_pk[0] ** (5.0 / 3.0 + mu_E))
C_int_pk_mu = (2.0 / math.pi) * C_K_pk_mu * K_ang_muE / I1_pk_mu
tilt_ratios = []
for ell_g in [1e2, 1e3, 1e4, 1e5, 1e6]:
    Lc_d, _, _, _, _ = exact_drop_integrals(x_pk, E_pk_mu, ell_g, n_u=64)
    tilt_ratios.append({"ell_g": ell_g, "ratio_to_theory": Lc_d / (C_int_pk_mu * ell_g ** alpha_t)})
# Tilted Pope spectrum at Re_lambda = 10^4 (modifying inertial slope to -5/3 - mu_E)
xL_10k_ref, _, _ = solve_pope_xL(10000, x_grid)
fL_t = ((x_grid / xL_10k_ref) / np.sqrt((x_grid / xL_10k_ref)**2 + 6.78)) ** (5.0 / 3.0 + mu_E + 2.0)
E_p10_mu = 1.58 * x_grid ** (-5.0 / 3.0 - mu_E) * fL_t * np.exp(-5.2 * ((x_grid**4 + 0.40**4)**0.25 - 0.40))
E_p10_mu /= (2.0 * np.trapezoid(x_grid**2 * E_p10_mu, x_grid))
Lc_p10_mu20, Lz_p10_mu20, _, _, _ = exact_drop_integrals(x_grid, E_p10_mu, 20.0, n_u=64)
cross_p10_mu = find_drop_crossover(x_grid, E_p10_mu, n_u=64)
OUT["drop_intermittency_tilt_muE"] = {
    "mu_E": mu_E, "asymptotic_exponent": alpha_t,
    "K_ang_muE": K_ang_muE, "pure_k41_C_int_muE": C_int_pk_mu,
    "pure_k41_ratios": tilt_ratios,
    "pope_10k_muE_Fr005_Lc_over_ell_g": Lc_p10_mu20 / 20.0,
    "pope_10k_muE_Fr_star_St1": cross_p10_mu["Fr_star_St1"],
}
print(f"\n=== Intermittency-tilt check (mu_E={mu_E}): exp=2/3+mu_E={alpha_t:.4f} < 1, K_ang={K_ang_muE:.4f} ===")
print(f"  Pure tilted K41 ratios [1e2..1e6]: {[round(r['ratio_to_theory'], 4) for r in tilt_ratios]}")
print(f"  Pope 10^4 tilted (mu_E=0.036): at Fr=0.05 Lc_d/ell_g={Lc_p10_mu20/20.0:.4f}, Fr*={cross_p10_mu['Fr_star_St1']:.4f}")

# Cloud-Re_lambda = 10^4 hybrid check: B&S20 R_lambda = 1300 bottleneck/dissipation spectrum + finite-R_lambda=10^4 Pope f_L IR
print("\n=== Cloud-Re_lambda = 10^4 hybrid (B&S20 R=1300 + finite-Re=10^4 Pope f_L IR) ===")
ke13_h = d13[m13, 0]; yc13_h = d13[m13, 1]; Es13_h = d13[m13, 2]
ke13_h, idx13_h = np.unique(ke13_h, return_index=True)
yc13_h = yc13_h[idx13_h]; Es13_h = Es13_h[idx13_h]
ke_ir_10k = np.geomspace(1e-8, ke13_h[0], 4000)
fL_10k_h = ((ke_ir_10k / xL_10k) / np.sqrt((ke_ir_10k / xL_10k)**2 + 6.78))**(5.0 / 3.0 + 2.0)
yc_a13 = float(np.median(yc13_h[(ke13_h >= 0.018) & (ke13_h <= 0.035)]))
hybrid_10k = []
for lbl, E_ir_h in [
    ("K41_CK150", 1.50 * ke_ir_10k**(-5.0 / 3.0) * fL_10k_h),
    ("K41_CK158", 1.58 * ke_ir_10k**(-5.0 / 3.0) * fL_10k_h),
    ("K41_CK170", 1.70 * ke_ir_10k**(-5.0 / 3.0) * fL_10k_h),
    ("MF_muE036", yc_a13 * (ke_ir_10k / 0.025)**(-0.036) * ke_ir_10k**(-5.0 / 3.0) * fL_10k_h),
]:
    kx_h = np.concatenate([ke_ir_10k[:-1], ke13_h])
    Ex_h = np.concatenate([E_ir_h[:-1], Es13_h])
    i1_h = float(np.trapezoid(kx_h * Ex_h, kx_h))
    i2_h = float(np.trapezoid(kx_h**2 * Ex_h, kx_h))
    lc_eul_h = (5.0 * math.pi / 8.0) * i1_h / i2_h
    Ex_hn = Ex_h / (2.0 * i2_h)
    ld20_h, lz20_h, _, _, _ = exact_drop_integrals(kx_h, Ex_hn, 20.0, n_u=64)
    cr_h = find_drop_crossover(kx_h, Ex_hn, n_u=64)
    hybrid_10k.append({
        "ir_model": lbl,
        "Lc_Eul_eta": lc_eul_h,
        "Fr_Eul_threshold_St1": 1.0 / lc_eul_h,
        "Lc_drop_int_Fr005_over_ell_g": ld20_h / 20.0,
        "aspect_Fr005": lz20_h / ld20_h,
        "Fr_drop_crossover_St1": cr_h["Fr_star_St1"],
        "ell_g_drop_crossover_eta": cr_h["ell_g_star_eta"],
    })
    print(f"  Hybrid {lbl:10s}: Lc_Eul={lc_eul_h:.3f} (Fr_max={1/lc_eul_h:.4f}), Fr=0.05 Lc_drop/ell_g={ld20_h/20:.4f}, Fr*={cr_h['Fr_star_St1']:.4f}")
OUT["buaria_R1300_fL_10k_hybrid"] = hybrid_10k

with open(DATA_DIR / "theory_results.json", "w") as f:
    json.dump(OUT, f, indent=2)
print(f"\nSaved {DATA_DIR / 'theory_results.json'}")
