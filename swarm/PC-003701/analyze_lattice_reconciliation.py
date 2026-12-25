#!/usr/bin/env python3
"""Reconcile lattice QCD scattering determinations of I(J^P)=0(0^+) T_bc:
  - Alexandrou et al., PRL 132, 151902 (2024) [arXiv:2312.02925]
  - Radhakrishnan, Padmanath & Mathur, PRD 110, 034506 (2024) [arXiv:2404.08109]
  - Meinel, Pflaumer & Wagner, PRD 106, 034507 (2022) [arXiv:2205.13982]
  - Abolnikov et al. (2026) [arXiv:2602.02176] and Shi et al. (2026) [arXiv:2610.38750]

Run:
  OMP_NUM_THREADS=1 python3 submission/PC-003701/analyze_lattice_reconciliation.py
"""
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize

HBARC = 197.3269804  # MeV * fm
# PDG 2024 meson masses (MeV)
M_B0, M_BM = 5279.72, 5279.41
M_D0, M_DP = 1864.84, 1869.66
M_B_AVG = 0.5 * (M_B0 + M_BM)
M_D_AVG = 0.5 * (M_D0 + M_DP)
E_AVG = M_B_AVG + M_D_AVG          # 7146.815 MeV
MU_AVG = M_B_AVG * M_D_AVG / E_AVG # 1379.39 MeV

def z00_ewald(q2, eta=1.0, n_max=6):
    """Luescher zeta function Z_00(1; q^2) via Ewald splitting."""
    rng = np.arange(-n_max, n_max + 1)
    nx, ny, nz = np.meshgrid(rng, rng, rng, indexing="ij")
    n2 = (nx**2 + ny**2 + nz**2).ravel()
    s1 = np.sum(np.exp(-eta * (n2 - q2)) / (n2 - q2))
    i0 = -2.0 / np.sqrt(eta)
    i1, _ = quad(lambda u: 2.0 * (np.exp(u*u * q2) - 1.0) / (u*u) if u > 1e-8 else 2.0 * q2,
                 0.0, np.sqrt(eta), epsabs=1e-12, epsrel=1e-12, limit=200)
    i2 = 0.0
    unique_m2, counts = np.unique(n2, return_counts=True)
    for m2, mult in zip(unique_m2, counts):
        if m2 == 0 or m2 > n_max**2:
            continue
        if np.exp(-np.pi**2 * m2 / eta + eta * max(q2, 0.0)) < 1e-18:
            continue
        val, _ = quad(lambda u: 2.0 * np.exp(u*u * q2 - np.pi**2 * m2 / (u*u)) / (u*u),
                      1e-8, np.sqrt(eta), epsabs=1e-14, epsrel=1e-14)
        i2 += int(mult) * val
    return float((s1 + np.pi**1.5 * (i0 + i1 + i2)) / np.sqrt(4.0 * np.pi))

def z00_direct_check(q2, n_cut):
    """Independent direct 3D cutoff sum (subtracting linearly divergent 4 pi n_cut) for negative q^2 check."""
    rng = np.arange(-n_cut, n_cut + 1)
    nx, ny, nz = np.meshgrid(rng, rng, rng, indexing="ij")
    n2 = (nx**2 + ny**2 + nz**2).ravel()
    mask = n2 <= n_cut**2
    return float((np.sum(1.0 / (n2[mask] - q2)) - 4.0 * np.pi * n_cut) / np.sqrt(4.0 * np.pi))

results = {}

# 1. Z_00 convergence table
conv_z = []
for n_max in [3, 4, 5, 6, 7]:
    conv_z.append({
        "n_max": n_max,
        "Z00_0p55": z00_ewald(0.55, eta=1.0, n_max=n_max),
        "Z00_m0p15": z00_ewald(-0.15, eta=1.0, n_max=n_max),
    })
conv_eta = [{"eta": eta, "Z00_0p55": z00_ewald(0.55, eta=eta, n_max=6)} for eta in [0.4, 0.8, 1.0, 1.5, 2.5]]
# Compare Ewald against direct finite-cutoff sum at q^2=-0.15
direct_cmp = [{"n_cut": nc, "Z00_direct": z00_direct_check(-0.15, nc)} for nc in [20, 40, 60]]
results["z00_convergence"] = {"n_max": conv_z, "eta": conv_eta, "direct_check_m0p15": direct_cmp}

print("=== 1. Z_00 convergence ===")
for r in conv_z:
    print(f"  n_max={r['n_max']}: Z00(0.55)={r['Z00_0p55']:.12f}, Z00(-0.15)={r['Z00_m0p15']:.12f}")
for r in direct_cmp:
    print(f"  direct n_cut={r['n_cut']}: Z00(-0.15)={r['Z00_direct']:.5f} (Ewald={conv_z[-1]['Z00_m0p15']:.5f}, diff={r['Z00_direct']-conv_z[-1]['Z00_m0p15']:+.5f})")

# 2. Reproduce 2312.02925 Tables IV (J=0) & V (J=1) and ERE + conformal-LHC fit
a_fm = 0.11887
aE_B, aE_D = 3.121, 1.172
j0_data = [
    (24, -0.0065, -0.0100, 0.0035, -0.057, 0.042),
    (24,  0.0215,  0.0378, 0.0024,  0.046, 0.023),
    (24,  0.0566,  0.0987, 0.0026, -0.001, 0.042),
    (24,  0.0973,  0.1706, 0.0046, -0.181, 0.087),
    (32, -0.0014, -0.0035, 0.0025,  0.008, 0.090),
    (32,  0.0112,  0.0182, 0.0017, -0.001, 0.017),
    (32,  0.0329,  0.0554, 0.0017, -0.004, 0.035),
    (32,  0.0585,  0.0999, 0.0019, -0.037, 0.048),
    (32,  0.0760,  0.1307, 0.0043, -0.130, 0.110),
]
j0_check = []
print("\n=== 2. 2312.02925 Table IV (J=0) Luescher check ===")
for Ns, adE, ak2, e_ak2, pub, epub in j0_data:
    mine = 2.0 * z00_ewald(ak2 * (Ns / (2.0 * np.pi))**2) / (np.sqrt(np.pi) * Ns)
    j0_check.append({"Ns": Ns, "ak2": ak2, "e_ak2": e_ak2, "akcotd_ewald": round(mine, 5), "akcotd_pub": pub, "e_pub": epub, "diff": round(mine - pub, 5)})
    print(f"  L={Ns}a ak^2={ak2:+.4f}: Ewald={mine:+.4f} vs pub={pub:+.3f}({epub:.3f}) diff={mine-pub:+.4f}")
results["alexandrou_2024_j0_check"] = j0_check

# Conformal-mapping LHC-aware ERE fit to the 9 J=0 points (diagonal errors approximation!)
# Note: we explicitly note diagonal errors neglect jackknife cross-correlations published only implicitly via Table VI.
mpi_val_lat = 226.5 * a_fm / HBARC   # m_pi_val * a ~ 0.1364 (MeV * fm / (MeV * fm))
x_lhc = -(mpi_val_lat ** 2)          # -0.01862
def w_conf(x):
    """Maps 2pi left-hand cut x <= x_lhc onto |w| = 1, with w(0) = 0."""
    s = np.sqrt(x - x_lhc + 0j)
    s0 = np.sqrt(-x_lhc)
    return (s - s0) / (s + s0)

xs_9 = np.array([d[2] for d in j0_data])
ex_9 = np.array([d[3] for d in j0_data])
ys_9 = np.array([d[4] for d in j0_data])
ey_9 = np.array([d[5] for d in j0_data])
Ns_9 = np.array([d[0] for d in j0_data])

def fit_model(model_fn, p0, xs, ex, ys, ey):
    """Orthogonal-distance chi^2 promoting true x_i to nuisance parameters (diagonal errors)."""
    def chi2_total(params):
        # For each i, optimize x_true_i quickly using 1-step Gauss-Newton or direct 1D
        # Use joint vector [params, xs_true] with analytic gradient? L-BFGS-B on 3+9=12 vars is instant!
        p = params[:len(p0)]
        xt = params[len(p0):]
        r_x = (xt - xs) / ex
        r_y = (model_fn(xt, p) - ys) / ey
        return float(np.sum(r_x**2 + r_y**2))
    init = np.concatenate([p0, xs])
    bnds = [(None, None)] * len(p0) + [(x_lhc + 1e-4, 0.25)] * len(xs)
    res = minimize(chi2_total, init, method="L-BFGS-B", bounds=bnds)
    p_best = res.x[:len(p0)]
    # Compute numerical Hessian covariance on p_best with xs_true profiled at optimal values
    eps = 1e-4
    n_p = len(p0)
    def chi2_prof(p):
        r = minimize(lambda xt: float(np.sum(((xt - xs)/ex)**2 + ((model_fn(xt, p) - ys)/ey)**2)),
                     res.x[n_p:], method="L-BFGS-B", bounds=[(x_lhc + 1e-4, 0.25)] * len(xs))
        return float(r.fun)
    f0 = chi2_prof(p_best)
    Hm = np.zeros((n_p, n_p))
    steps = np.maximum(np.abs(p_best) * 1e-3, 1e-4)
    for i in range(n_p):
        ei = np.zeros(n_p); ei[i] = steps[i]
        Hm[i, i] = (chi2_prof(p_best + ei) - 2.0 * f0 + chi2_prof(p_best - ei)) / steps[i]**2
        for j in range(i + 1, n_p):
            ej = np.zeros(n_p); ej[j] = steps[j]
            val = (chi2_prof(p_best + ei + ej) - chi2_prof(p_best + ei - ej) - chi2_prof(p_best - ei + ej) + chi2_prof(p_best - ei - ej)) / (4.0 * steps[i] * steps[j])
            Hm[i, j] = Hm[j, i] = val
    try:
        cov_p = 2.0 * np.linalg.inv(Hm)
    except np.linalg.LinAlgError:
        cov_p = np.zeros((n_p, n_p))
    return p_best, cov_p, float(f0), len(xs) - len(p0)

# Compare polynomial ERE (k^4) vs conformal LHC-aware ERE (w^2) on the exact same 9 points!
p_ere, cov_ere, chi2_ere, dof_ere = fit_model(lambda x, p: p[0] + p[1]*x + p[2]*x**2, [-0.02, 1.9, -18.0], xs_9, ex_9, ys_9, ey_9)
p_cnf, cov_cnf, chi2_cnf, dof_cnf = fit_model(lambda x, p: p[0] + p[1]*np.real(w_conf(x)) + p[2]*np.real(w_conf(x))**2, [-0.02, 0.14, -0.3], xs_9, ex_9, ys_9, ey_9)
# Also 2-param conformal (w^1)
p_cn2, cov_cn2, chi2_cn2, dof_cn2 = fit_model(lambda x, p: p[0] + p[1]*np.real(w_conf(x)), [-0.02, 0.1], xs_9, ex_9, ys_9, ey_9)
# Also fit conformal with Luescher curve correlation (exact 1D E_n residual along Z_00!)
def fit_direct_luescher(model_fn, p0):
    def chi2_fv(p):
        c = 0.0
        for Ns, x_obs, ex_i in zip(Ns_9, xs_9, ex_9):
            # find nearest FV root of 2 Z00 / (sqrt(pi) Ns) - model(x, p) = 0 near x_obs
            lo = max(x_obs - 0.03, x_lhc + 1e-4)
            hi = x_obs + 0.03
            grid = np.linspace(lo, hi, 40)
            vals = [2.0 * z00_ewald(g * (Ns / (2*np.pi))**2) / (np.sqrt(np.pi) * Ns) - model_fn(g, p) for g in grid]
            best = None
            for i in range(len(grid) - 1):
                if abs(vals[i]) < 5.0 and abs(vals[i+1]) < 5.0 and vals[i]*vals[i+1] < 0:
                    xr = brentq(lambda g: 2.0 * z00_ewald(g * (Ns / (2*np.pi))**2) / (np.sqrt(np.pi) * Ns) - model_fn(g, p), grid[i], grid[i+1], xtol=1e-7)
                    if best is None or abs(xr - x_obs) < abs(best - x_obs):
                        best = xr
            if best is None:
                return 1e6
            c += ((best - x_obs) / ex_i) ** 2
        return c
    # Nelder-Mead then Powell (fast, robust)
    res = minimize(chi2_fv, p0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 400})
    return res.x, float(res.fun)

def x_to_dE(x):
    return float((np.sqrt(aE_B**2 + x) + np.sqrt(aE_D**2 + x) - aE_B - aE_D) * (HBARC / a_fm))

def find_pole_fn(fn, x_cut=x_lhc):
    xs = np.linspace(x_cut + 1e-5, -1e-9, 400)
    fg = np.array([fn(x) + np.sqrt(-x) for x in xs])
    fv = np.array([fn(x) - np.sqrt(-x) for x in xs])
    gbs, vbs = [], []
    for i in range(len(xs) - 1):
        if fg[i]*fg[i+1] < 0:
            xr = brentq(lambda x: fn(x) + np.sqrt(-x), xs[i], xs[i+1])
            gbs.append(xr)
        if fv[i]*fv[i+1] < 0:
            xr = brentq(lambda x: fn(x) - np.sqrt(-x), xs[i], xs[i+1])
            vbs.append(xr)
    if gbs:
        return "GBS", gbs[-1], x_to_dE(gbs[-1])
    if vbs:
        return "VBS", vbs[-1], x_to_dE(vbs[-1])
    return "NBS", None, None

print("\n=== 3. Uncorrelated ERE vs Conformal-LHC-aware fit on 2312.02925 J=0 (9 points) ===")
for name, p, cov, c2, dof, fn in [
    ("ERE k^4 (diag err)", p_ere, cov_ere, chi2_ere, dof_ere, lambda x, p=p_ere: p[0]+p[1]*x+p[2]*x**2),
    ("Conformal w^2 (diag err)", p_cnf, cov_cnf, chi2_cnf, dof_cnf, lambda x, p=p_cnf: p[0]+p[1]*np.real(w_conf(x))+p[2]*np.real(w_conf(x))**2),
    ("Conformal w^1 (diag err)", p_cn2, cov_cn2, chi2_cn2, dof_cn2, lambda x, p=p_cn2: p[0]+p[1]*np.real(w_conf(x))),
]:
    err = np.sqrt(np.maximum(np.diag(cov), 0.0))
    kind, xp, dEp = find_pole_fn(fn)
    ia0_fm = p[0] / a_fm
    eia0_fm = err[0] / a_fm
    print(f"  {name:26s}: p={np.round(p,4)} +- {np.round(err,4)} | 1/a0={ia0_fm:+.3f}({eia0_fm:.3f}) fm^-1 | chi2/dof={c2:.2f}/{dof} | pole={kind} {dEp if dEp is not None else 'none'}")

# Also test exact published 2312.02925 Table VI covariance with FV-filter (reproducing 88.5% / 11.5% / 0.0%!)
mean_j0 = np.array([-0.022, 1.92, -18.4])
sig_j0 = np.array([0.018, 0.69, 5.0])
corr_j0 = np.array([[1.0, -0.715, 0.621], [-0.715, 1.0, -0.889], [0.621, -0.889, 1.0]])
cov_j0 = np.outer(sig_j0, sig_j0) * corr_j0
rng = np.random.default_rng(42)
samps = rng.multivariate_normal(mean_j0, cov_j0, size=10000)
# Exact FV filter: require sub-threshold root in BOTH L=24a and L=32a!
def has_fv_subth(c0, c1, c2, Ns):
    xs = np.linspace(-0.04, -1e-6, 40)
    vals = [c0 + c1*x + c2*x**2 - 2.0 * z00_ewald(x * (Ns/(2*np.pi))**2) / (np.sqrt(np.pi)*Ns) for x in xs]
    return any(vals[i]*vals[i+1] < 0 for i in range(len(xs)-1))
# Precompute Z_00 curves on grid for speed!
xg_fv = np.linspace(-0.04, -1e-6, 80)
z24 = np.array([2.0 * z00_ewald(x * (24.0/(2*np.pi))**2) / (np.sqrt(np.pi)*24.0) for x in xg_fv])
z32 = np.array([2.0 * z00_ewald(x * (32.0/(2*np.pi))**2) / (np.sqrt(np.pi)*32.0) for x in xg_fv])
n_keep = n_g = n_v = n_n = 0
dE_g = []
for c0, c1, c2 in samps:
    fvals = c0 + c1*xg_fv + c2*xg_fv**2
    d24 = fvals - z24
    d32 = fvals - z32
    if not (np.any(d24[:-1]*d24[1:] < 0) and np.any(d32[:-1]*d32[1:] < 0)):
        continue
    n_keep += 1
    kind, xp, dEp = find_pole_fn(lambda x, c0=c0, c1=c1, c2=c2: c0 + c1*x + c2*x**2, x_cut=-0.03)
    if kind == "GBS":
        n_g += 1; dE_g.append(dEp)
    elif kind == "VBS":
        n_v += 1
    else:
        n_n += 1
print(f"  2312.02925 Table VI MC w/ FV filter (kept {n_keep}/10000): GBS={100*n_g/n_keep:.1f}%, VBS={100*n_v/n_keep:.1f}%, NBS={100*n_n/n_keep:.1f}% (pub: 88.5%, 11.5%, 0.0%)")
p16, p50, p84 = np.percentile(dE_g, [16, 50, 84])
best_kind, best_xp, best_dE = find_pole_fn(lambda x: mean_j0[0] + mean_j0[1]*x + mean_j0[2]*x**2)
print(f"  Best-fit dE_GBS = {best_dE:.3f} MeV, 16/50/84% = [{p16:.3f}, {p50:.3f}, {p84:.3f}] MeV (pub: -0.5 +0.4/-1.5)")
results["alexandrou_2024_conformal"] = {
    "ere_diag": {"params": p_ere.tolist(), "inv_a0_fm": float(p_ere[0]/a_fm), "chi2": chi2_ere, "dof": dof_ere, "pole_kind": find_pole_fn(lambda x: p_ere[0]+p_ere[1]*x+p_ere[2]*x**2)[0], "pole_MeV": find_pole_fn(lambda x: p_ere[0]+p_ere[1]*x+p_ere[2]*x**2)[2]},
    "conf_w2": {"params": p_cnf.tolist(), "inv_a0_fm": float(p_cnf[0]/a_fm), "chi2": chi2_cnf, "dof": dof_cnf, "pole_kind": find_pole_fn(lambda x: p_cnf[0]+p_cnf[1]*np.real(w_conf(x))+p_cnf[2]*np.real(w_conf(x))**2)[0], "pole_MeV": find_pole_fn(lambda x: p_cnf[0]+p_cnf[1]*np.real(w_conf(x))+p_cnf[2]*np.real(w_conf(x))**2)[2]},
    "conf_w1": {"params": p_cn2.tolist(), "inv_a0_fm": float(p_cn2[0]/a_fm), "chi2": chi2_cn2, "dof": dof_cn2, "pole_kind": find_pole_fn(lambda x: p_cn2[0]+p_cn2[1]*np.real(w_conf(x)))[0], "pole_MeV": find_pole_fn(lambda x: p_cn2[0]+p_cn2[1]*np.real(w_conf(x)))[2]},
    "pub_tableVI_mc_fv": {"kept": n_keep, "gbs_pct": 100*n_g/n_keep, "vbs_pct": 100*n_v/n_keep, "nbs_pct": 100*n_n/n_keep, "best_dE_MeV": best_dE, "p16": float(p16), "p50": float(p50), "p84": float(p84)},
}

# 4. Radhakrishnan, Padmanath & Mathur (2404.08109) extracted data analysis
with open("submission/PC-003701/data/radhakrishnan_2024_extracted.json") as f:
    ext = json.load(f)

# Verify Table I linear-in-a fits
kc = ext["kcotd"]
tab1_check = []
print("\n=== 4. 2404.08109 Table I cross-check & chiral extrapolation sensitivity ===")
for mps in [0.5, 0.6, 0.7, 1.0, 3.0]:
    sub = [r for r in kc if r["Mps_GeV"] == mps]
    a_v = np.array([r["a_fm"] for r in sub])
    y_v = np.array([r["kcotd_over_Eth"] for r in sub])
    s_v = np.array([r["kcotd_over_Eth_err"] for r in sub])
    X = np.column_stack([np.ones_like(a_v), a_v])
    W = np.diag(1.0 / s_v**2)
    cov = np.linalg.inv(X.T @ W @ X)
    beta = cov @ X.T @ W @ y_v
    err = np.sqrt(np.diag(cov))
    chi2 = float((y_v - X @ beta).T @ W @ (y_v - X @ beta))
    tab1_check.append({"Mps_GeV": mps, "A0": float(beta[0]), "eA0": float(err[0]), "A1": float(beta[1]), "eA1": float(err[1]), "chi2": chi2})
    print(f"  Mps={mps}: A0={beta[0]:+.4f}({err[0]:.4f}), A1={beta[1]:+.3f}({err[1]:.3f}), chi2={chi2:.2f}/2")
results["radhakrishnan_2024_tab1_check"] = tab1_check

# Check S1 vs L1 consistency at M_ps = 3.0 GeV (why chi2=28.35 vs pub 5.32!)
r_s1_3 = [r for r in kc if r["Mps_GeV"] == 3.0 and r["ens"] == "S1"][0]
r_l1_3 = [r for r in kc if r["Mps_GeV"] == 3.0 and r["ens"] == "L1"][0]
z_s1l1_3 = (r_s1_3["kcotd_over_Eth"] - r_l1_3["kcotd_over_Eth"]) / np.hypot(r_s1_3["kcotd_over_Eth_err"], r_l1_3["kcotd_over_Eth_err"])
print(f"  Note M_ps=3.0 S1 vs L1 (uncorrelated kcotd): {r_s1_3['kcotd_over_Eth']:+.5f}({r_s1_3['kcotd_over_Eth_err']:.5f}) vs {r_l1_3['kcotd_over_Eth']:+.5f}({r_l1_3['kcotd_over_Eth_err']:.5f}), diff={z_s1l1_3:+.2f} sigma (pub chi2=5.32/2 includes full k^2 covariance)")

# Chiral refits (5 pts vs 4 light pts)
cpts = ext["continuum"]["points"]
xs_c = np.array([p["x_Mps2_over_Eth2"] for p in cpts])
ys_c = np.array([p["y"] for p in cpts])
es_c = np.array([p["y_err"] for p in cpts])
m_pi_norm = 0.135 / (E_AVG / 1000.0)
x_pi = m_pi_norm ** 2
chiral_fits = []
for label, idx in [("5pts", [0,1,2,3,4]), ("4pts_no3GeV", [0,1,2,3])]:
    xm, xx, yy, ww = np.sqrt(xs_c[idx]), xs_c[idx], ys_c[idx], 1.0 / es_c[idx]**2
    for fname, X, x0 in [
        ("f_l", np.column_stack([np.ones_like(xm), xm]), np.array([1.0, m_pi_norm])),
        ("f_s", np.column_stack([np.ones_like(xx), xx]), np.array([1.0, x_pi])),
        ("f_q", np.column_stack([np.ones_like(xm), xm, xx]), np.array([1.0, m_pi_norm, x_pi])),
        ("f_0", np.ones((len(xm), 1)), np.array([1.0])),
    ]:
        W = np.diag(ww)
        cov = np.linalg.inv(X.T @ W @ X)
        beta = cov @ X.T @ W @ yy
        c2 = float((yy - X @ beta).T @ W @ (yy - X @ beta))
        y0 = float(x0 @ beta); e0 = float(np.sqrt(x0 @ cov @ x0))
        ia0 = y0 * E_AVG / HBARC; eia0 = e0 * E_AVG / HBARC
        dE_zr = -(ia0 * HBARC)**2 / (2.0 * MU_AVG) if ia0 < 0 else None
        chiral_fits.append({"set": label, "form": fname, "inv_a0_fm": ia0, "e_inv_a0_fm": eia0, "dE_zr_MeV": dE_zr, "chi2": c2, "dof": len(idx)-X.shape[1]})
        print(f"  {label:11s} {fname}: 1/a0={ia0:+.3f}({eia0:.3f}) fm^-1, E_zr={dE_zr if dE_zr else np.nan:+.1f} MeV, chi2/dof={c2:.2f}/{len(idx)-X.shape[1]}")
results["radhakrishnan_2024_chiral_refits"] = chiral_fits

# 5. Effective-range, physical-residue bound, and 2-pi LHC table
kap_39 = np.sqrt(2.0 * MU_AVG * 39.0) / HBARC
lhc_table = []
print("\n=== 5. Exact 2-pi left-hand branch points ===")
for name, mpi in [("pi0 pi0", 134.977), ("pi+ pi-", 139.570), ("a12m220 sea", 217.5), ("a12m220 val", 226.5), ("S1 sea", 305.0), ("M_ps=0.5", 500.0), ("M_ps=0.6", 600.0), ("M_ps=0.7", 700.0), ("M_ps=1.0", 1000.0)]:
    dE_lhc = float(np.sqrt(M_B_AVG**2 - mpi**2) + np.sqrt(M_D_AVG**2 - mpi**2) - E_AVG)
    k2_lhc = -(mpi / HBARC)**2
    lhc_table.append({"case": name, "m_pi_MeV": mpi, "dE_lhc_MeV": dE_lhc, "k2_lhc_fm2": k2_lhc, "ratio_39_to_lhc": 39.0 / abs(dE_lhc)})
    print(f"  {name:12s} (m_pi={mpi:6.2f}): dE_lhc={dE_lhc:7.2f} MeV, k^2={k2_lhc:+.4f} fm^-2, 39/|dE_lhc|={39.0/abs(dE_lhc):.2f}")
results["lhc_table"] = lhc_table

residue_table = []
print(f"\n=== 6. Physical-residue bound on 2404.08109 (-39 MeV, kappa={kap_39:.4f} fm^-1) ===")
for label, r0_v in [("zero-range (2404.08109)", 0.0), ("2602.02176 EFT2 (0.37 fm)", 0.37), ("2602.02176 EFT1 (0.39 fm)", 0.39), ("2312.02925 ERE (0.46 fm)", 0.46), ("residue limit (1/kappa)", 1.0/kap_39), ("BO 2501.16188 (0.88 fm)", 0.88)]:
    ia0 = -kap_39 + 0.5 * r0_v * kap_39**2
    res_fac = 1.0 - kap_39 * r0_v
    pull = (ia0 - (-0.185)) / 0.151
    residue_table.append({"label": label, "r0_fm": r0_v, "inv_a0_fm": ia0, "residue_factor": res_fac, "pull_vs_2312": pull})
    print(f"  {label:28s}: 1/a0={ia0:+.3f} fm^-1, 1-kap*r0={res_fac:+.3f}, pull={pull:+.2f} sigma")
results["residue_bound_table"] = residue_table

# Also test the raw FV energy comparison on the a~0.12 fm MILC HISQ ensemble family!
raw_cmp = {
    "24^3_a0p12": {"2312_m220_MeV": -10.8, "2312_err": 3.8, "2404_S1_M500_MeV": -33.8, "2404_err": 8.8, "diff_MeV": 23.0, "sigma": 23.0 / np.hypot(3.8, 8.8)},
    "largeV_a0p12_sea217": {"2312_32_MeV": -2.3, "2312_err": 2.8, "2404_L1_M500_MeV": -28.6, "2404_err": 8.1, "diff_MeV": 26.3, "sigma": 26.3 / np.hypot(2.8, 8.1)},
    "2404_B39_in_2312_32": {"predicted_MeV": -39.0, "observed_MeV": -2.3, "obs_err": 2.8, "kappaL": float(kap_39 * 32 * a_fm), "sigma": (39.0 - 2.3) / 2.8},
    "2205_C00078_m139_L5p48": {"dE0_MeV": -39.0, "err": 43.0, "sigma_vs_m0p5": 38.5/43.0, "sigma_vs_m39": 0.0},
}
results["raw_fv_comparison"] = raw_cmp

# Compare 2404.08109 M_ps=0.5..1.0 L1 vs 2312.02925 ERE at matched negative k^2 = -2.0 fm^-2 and at k^2 = 0
matched_k2 = []
for k2_fm in [0.0, -0.5, -1.0, -1.32, -2.0, -2.76]:
    ak2 = k2_fm * a_fm**2
    v = np.array([1.0, ak2, ak2**2])
    val = float(v @ mean_j0) / a_fm
    err = float(np.sqrt(v @ cov_j0 @ v)) / a_fm
    matched_k2.append({"k2_fm2": k2_fm, "kcotd_2312_fm": val, "err_2312_fm": err})
results["matched_k2_2312"] = matched_k2

with open("submission/PC-003701/data/lattice_reconciliation.json", "w") as f:
    json.dump(results, f, indent=2)
print("\nSaved submission/PC-003701/data/lattice_reconciliation.json")
