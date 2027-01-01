"""Extract compact Gaussian CMB+lensing summaries and CAMB surrogates from
official NASA LAMBDA ACT DR6.02 gamma_camb chains (Calabrese et al. 2025).

Requires p_actbase.npz, p_actbase_l_b.npz, w_actbase_l_bboss16_fsig8.npz in
the cache directory ($TMPDIR/PC-007591 or .cache/, obtainable via
`python3 download_data.py --with-lambda`). Writes compact .npz summaries to data/.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from cosmo_lib import compute_AL_eff_grid, OM_NU_H2
from scipy.interpolate import RegularGridInterpolator

TMP = os.environ.get("PC007591_CACHE") or (
    os.path.join(os.environ["TMPDIR"], "PC-007591")
    if os.environ.get("TMPDIR")
    else os.path.join(HERE, ".cache")
)
OUT = os.path.join(HERE, "data")

def make_AL_interp(norm="a1"):
    om_g = np.linspace(0.20, 0.45, 26)
    g_g = np.linspace(-0.5, 2.5, 61)
    AL = compute_AL_eff_grid(om_g, g_g, norm=norm, a_star=0.01, n_z=300, n_g=500, ell_eff=150.0)
    return om_g, g_g, AL, RegularGridInterpolator((om_g, g_g), AL, method="cubic")

om_g, g_g, AL_a1, interp_a1 = make_AL_interp("a1")
_, _, AL_as, interp_as = make_AL_interp("astar")

# Check Jacobian |dAL/dgamma| for a=1 norm across [0.45, 0.85]
eps = 1e-3
def dAL_dg(om, g):
    pts_p = np.column_stack([om, g + eps])
    pts_m = np.column_stack([om, g - eps])
    return np.abs(interp_a1(pts_p) - interp_a1(pts_m)) / (2.0 * eps)

def save_gauss(name, npz, sub_cols=None, apply_jac=True):
    z = np.load(os.path.join(TMP, npz), allow_pickle=True)
    cols = list(z["cols"]); d = z["data"]
    w = d[:, cols.index("weight")].copy()
    if sub_cols:
        lw = np.zeros_like(w)
        for sc in sub_cols:
            lw += 0.5 * d[:, cols.index(sc)]
        lw -= lw.max()
        w *= np.exp(lw)
    H0 = d[:, cols.index("H0")]
    om = d[:, cols.index("Omega_m")] if "Omega_m" in cols else (d[:, cols.index("ombh2")] + d[:, cols.index("omch2")] + OM_NU_H2) / (H0 / 100.0)**2
    gam = d[:, cols.index("gamma0")]
    ok = (om >= 0.20) & (om <= 0.45) & (gam >= 0.0) & (gam <= 2.0)
    d = d[ok]; w = w[ok]; om = om[ok]; gam = gam[ok]
    AL = interp_a1(np.column_stack([om, gam]))
    if apply_jac:
        w = w * dAL_dg(om, gam)
    w /= w.sum()
    pnames = ["ombh2", "omch2", "H0", "logA", "ns", "tau", "AL"]
    X = np.column_stack([d[:, cols.index(p)] for p in pnames[:6]] + [AL])
    mu = (w[:, None] * X).sum(axis=0)
    dx = X - mu[None, :]
    cov = (dx * w[:, None]).T @ dx
    sd = np.sqrt(np.diag(cov))
    skew = ((dx / sd)**3 * w[:, None]).sum(axis=0)
    kurt = ((dx / sd)**4 * w[:, None]).sum(axis=0) - 3.0
    ess = 1.0 / np.sum(w**2)
    print(f"{name:14s} jac={str(apply_jac):5s} ESS={ess:8.0f} | AL={mu[6]:.5f}+-{sd[6]:.5f} (skew={skew[6]:+.3f}, ek={kurt[6]:+.3f}) | H0={mu[2]:.3f}+-{sd[2]:.3f} | oc={mu[1]:.5f}+-{sd[1]:.5f}")
    if apply_jac:
        np.savez(os.path.join(OUT, f"gauss_{name}.npz"), pnames=np.array(pnames), mu=mu, cov=cov)

save_gauss("P_ACT", "p_actbase.npz", apply_jac=False)
save_gauss("P_ACT", "p_actbase.npz", apply_jac=True)
save_gauss("P_ACT_L", "p_actbase_l_b.npz", sub_cols=["chi2__bao.desi_2024_bao_all"], apply_jac=False)
save_gauss("P_ACT_L", "p_actbase_l_b.npz", sub_cols=["chi2__bao.desi_2024_bao_all"], apply_jac=True)
save_gauss("P_ACT_LB", "p_actbase_l_b.npz", apply_jac=True)
# W-ACT-L (subtract sdss_dr16_baoplus_lrg & fsigma8) — check ESS/skew!
save_gauss("W_ACT_L", "w_actbase_l_bboss16_fsig8.npz", sub_cols=["chi2__bao.sdss_dr16_baoplus_lrg", "chi2__fsigma8.fsigma8"], apply_jac=True)
save_gauss("W_ACT_LB_BOSS", "w_actbase_l_bboss16_fsig8.npz", sub_cols=["chi2__fsigma8.fsigma8"], apply_jac=True)

# Save AL_eff table too for quick verification
np.savez(os.path.join(OUT, "AL_eff_tables.npz"), om_g=om_g, g_g=g_g, AL_a1=AL_a1, AL_astar=AL_as)

# Check rdrag and sigma8_GR surrogates
z = np.load(os.path.join(TMP, "p_actbase_l_b.npz"), allow_pickle=True)
cols = list(z["cols"]); d = z["data"]
ob, oc, H0, la, ns = d[:, cols.index("ombh2")], d[:, cols.index("omch2")], d[:, cols.index("H0")], d[:, cols.index("logA")], d[:, cols.index("ns")]
h = H0 / 100.0; rd = d[:, cols.index("rdrag")]; s8 = d[:, cols.index("sigma8")]
X_rd = np.column_stack([np.ones_like(ob), np.log(ob), np.log(oc), np.log(ob)**2, np.log(oc)**2, np.log(ob)*np.log(oc)])
c_rd, *_ = np.linalg.lstsq(X_rd[::2], np.log(rd[::2]), rcond=None)
X_s8 = np.column_stack([np.ones_like(ob), np.log(ob), np.log(oc), np.log(h), la, ns,
                        np.log(ob)**2, np.log(oc)**2, np.log(h)**2, ns**2,
                        np.log(ob)*np.log(oc), np.log(oc)*np.log(h), np.log(oc)*ns, np.log(h)*ns])
c_s8, *_ = np.linalg.lstsq(X_s8[::2], np.log(s8[::2]), rcond=None)
np.savez(os.path.join(OUT, "camb_surrogates.npz"), c_rd=c_rd, c_s8=c_s8)
print("Saved all compact inputs to", OUT)
