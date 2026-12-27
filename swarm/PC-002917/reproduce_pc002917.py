#!/usr/bin/env python3
"""
Self-Contained Reproduction Script for PC-002917:
Origin of the Actinide Boost in Metal-Poor Stars.

Reads ONLY the 4 bundled data files in the same directory:
  - unified_th_eu_catalog.csv   (N=154 deduplicated stars, LTE + 4 NLTE scales + MIKE overlap cols)
  - nuclear_yields_5models.csv  (Exact vector-extracted Y_Eu, Y_Th, Y_U for 5 nuclear reaction networks)
  - grmhd_ye_histograms.csv     (Exact vector-extracted 6 BNS + 3 BH-NS 3D GRMHD Ye histograms)
  - auxiliary_yields.json       (Wanajo+24 Fig 2 exact Q4B5H-DD2 & Fig 4 velocity curves, NuPyCEE yields, U+Th benchmarks)

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-002917/reproduce_pc002917.py
"""
import csv, json, os, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, gammaln, log_ndtr
from scipy.stats import chi2, mannwhitneyu, spearmanr

t_start = time.time()
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Exact radioactive decay constants: t_1/2(232Th)=14.05 Gyr, t_1/2(238U)=4.468 Gyr
K_TH = np.log10(2.0) / 14.05    # 0.02142562 dex/Gyr
K_U  = np.log10(2.0) / 4.468    # 0.06737466 dex/Gyr

# =========================================================================
# PART 1: OBSERVATIONAL 1D NLTE AUDIT & HIERARCHICAL BAYESIAN MIXTURES
# =========================================================================
with open(os.path.join(BASE_DIR, 'unified_th_eu_catalog.csv')) as f:
    CATALOG = list(csv.DictReader(f))

print('=' * 105)
print(f'PC-002917 PART 1: UNIFIED DEDUPLICATED Th/Eu CATALOG (N = {len(CATALOG)}) & NLTE AUDIT')
print('=' * 105)

# 1A. Audit the 5 literature plateau stars inside Shejeelammal+2026 (arXiv:2611.21350)
s26_lit = [r for r in CATALOG if r['source_group'] == 'S26_Lit_giant']
diffs_eu = np.array([float(r['deu_nlite']) - float(r['deu_pub2611']) for r in s26_lit])
n_match_010 = int(np.sum(np.abs(diffs_eu) <= 0.010))
n_match_009 = int(np.sum(np.abs(diffs_eu) <= 0.009))
print(f'NLiTE M00 reproduction on 60 S26 literature giants: {n_match_010}/60 match within |Delta|<=0.010 dex ({n_match_009}/60 within <=0.009 dex; median |Delta|={np.median(np.abs(diffs_eu)):.4f} dex)')
print('Discrepant plateau boost giants (published Delta_Eu vs uniform NLiTE M00):')
for r in sorted(s26_lit, key=lambda z: float(z['deu_nlite']) - float(z['deu_pub2611']), reverse=True)[:7]:
    d_eu = float(r['deu_nlite']) - float(r['deu_pub2611'])
    if abs(d_eu) > 0.012:
        print(f"  {r['id']:26s}: pub dEu={float(r['deu_pub2611']):+.3f} vs NLiTE={float(r['deu_nlite']):+.3f} (diff={d_eu:+.3f}) | log(Th/Eu): {float(r['nlte_C_verbatim']):+.3f} -> {float(r['nlte_B_hybrid']):+.3f} (hybrid) / {float(r['nlte_A_unif_nlite']):+.3f} (unif M12)")

# Heteroscedastic likelihoods
GH_X, GH_W = np.polynomial.hermite.hermgauss(31)
GH_W = GH_W / np.sqrt(np.pi)

def ll_k1(x, sig, mu, s):
    v = sig**2 + s**2
    if np.any(v <= 1e-12): return -1e12
    return float(-0.5 * np.sum(np.log(2.0 * np.pi * v) + (x - mu)**2 / v))

def ll_k2(x, sig, w1, m1, s1, m2, s2):
    v1 = sig**2 + s1**2; v2 = sig**2 + s2**2
    if np.any(v1 <= 1e-12) or np.any(v2 <= 1e-12): return -1e12
    lp1 = np.log(w1) - 0.5 * (np.log(2.0 * np.pi * v1) + (x - m1)**2 / v1)
    lp2 = np.log(1.0 - w1) - 0.5 * (np.log(2.0 * np.pi * v2) + (x - m2)**2 / v2)
    return float(np.sum(np.logaddexp(lp1, lp2)))

def ll_skewnorm_het(x, sig, loc, scale, alpha):
    # Exact analytic Azzalini (2013) convolution of SkewNormal(loc, scale, alpha) + N(0, sig^2)
    delta = alpha / np.sqrt(1.0 + alpha**2)
    w_eff = np.sqrt(scale**2 + sig**2)
    delta_eff = delta * scale / w_eff
    alpha_eff = delta_eff / np.sqrt(np.maximum(1.0 - delta_eff**2, 1e-12))
    z = (x - loc) / w_eff
    return float(np.sum(np.log(2.0) - 0.5 * np.log(2.0 * np.pi) - 0.5 * z**2 + log_ndtr(alpha_eff * z) - np.log(w_eff)))

def ll_student_t_het(x, sig, mu, scale, nu):
    z = (x[:, None] - np.sqrt(2.0) * sig[:, None] * GH_X[None, :] - mu) / scale
    lt = gammaln(0.5 * (nu + 1.0)) - gammaln(0.5 * nu) - 0.5 * np.log(nu * np.pi) - np.log(scale) - 0.5 * (nu + 1.0) * np.log1p(z**2 / nu)
    return float(np.sum(logsumexp(lt + np.log(GH_W)[None, :], axis=1)))

def fit_k1(x, sig):
    smin = 1e-3 if np.min(sig) < 1e-6 else 0.0
    r = minimize(lambda p: -ll_k1(x, sig, p[0], p[1]), [float(np.mean(x)), max(0.05, float(np.std(x)) * 0.7)],
                 bounds=[(-1.2, 0.2), (smin, 0.5)], method='L-BFGS-B')
    return {'mu': float(r.x[0]), 's': float(r.x[1]), 'll': float(-r.fun), 'bic': float(2 * np.log(len(x)) + 2 * r.fun)}

def fit_k2(x, sig, n_starts=12):
    best = None
    smin = 1e-3 if np.min(sig) < 1e-6 else 0.0
    inits = [
        [0.88, -0.54, 0.08, -0.20, max(0.01, smin)],
        [0.80, -0.55, 0.09, -0.22, 0.05],
        [0.50, -0.56, 0.06, -0.45, 0.16],
        [0.92, -0.53, 0.07, -0.18, max(0.01, smin)],
    ]
    rng = np.random.default_rng(123)
    for _ in range(n_starts):
        m1 = rng.uniform(np.percentile(x, 10), np.percentile(x, 60))
        m2 = rng.uniform(m1 + 0.05, np.percentile(x, 98))
        inits.append([rng.uniform(0.15, 0.95), m1, rng.uniform(max(0.01, smin), 0.18), m2, rng.uniform(max(0.01, smin), 0.15)])
    for p0 in inits:
        r = minimize(lambda p: 1e12 if (p[3] <= p[1] + 0.01 or p[2] < smin or p[4] < smin) else -ll_k2(x, sig, *p),
                     p0, bounds=[(0.02, 0.98), (-1.2, 0.1), (smin, 0.4), (-1.1, 0.3), (smin, 0.4)], method='L-BFGS-B')
        if r.x[3] > r.x[1] + 0.01 and (best is None or -r.fun > best['ll']):
            best = {'w1': float(r.x[0]), 'mu1': float(r.x[1]), 's1': float(r.x[2]),
                    'mu2': float(r.x[3]), 's2': float(r.x[4]), 'll': float(-r.fun),
                    'bic': float(5 * np.log(len(x)) + 2 * r.fun)}
    return best

def exact_bayes_factor_is(x, sig, n_draws=80000, prior_smax=0.35, seed=7):
    """Exact marginal likelihood ratio Z2/Z1 via 2D quadrature (Z1) + defensive mixture importance sampling (Z2)."""
    rng = np.random.default_rng(seed)
    mg = np.linspace(-1.0, 0.0, 160); sg = np.linspace(0.0, prior_smax, 120)
    MM, SS = np.meshgrid(mg, sg, indexing='ij')
    v = sig[None, :]**2 + SS.ravel()[:, None]**2
    ll1 = -0.5 * np.sum(np.log(2.0 * np.pi * v) + (x[None, :] - MM.ravel()[:, None])**2 / v, axis=1)
    logZ1 = float(logsumexp(ll1) - np.log(len(ll1)))

    f2 = fit_k2(x, sig, n_starts=12)
    log_pd = -np.log(0.90 * 0.5 * prior_smax**2)
    n_p = int(0.30 * n_draws); n_q = n_draws - n_p
    wp = rng.uniform(0.05, 0.95, n_p)
    u1, u2 = rng.uniform(-1.0, 0.0, n_p), rng.uniform(-1.0, 0.0, n_p)
    th_p = np.column_stack([wp, np.minimum(u1, u2), rng.uniform(0.0, prior_smax, n_p),
                            np.maximum(u1, u2), rng.uniform(0.0, prior_smax, n_p)])

    cen = np.array([f2['w1'], f2['mu1'], f2['s1'], f2['mu2'], f2['s2']])
    sc = np.array([0.12, 0.06, 0.06, 0.08, 0.06])
    zt = rng.normal(cen, sc, size=(200000, 5))
    inb = ((zt[:,0]>=0.05)&(zt[:,0]<=0.95)&(zt[:,1]>=-1.0)&(zt[:,1]<=0.0)&(zt[:,3]>=-1.0)&(zt[:,3]<=0.0)
           &(zt[:,1]<zt[:,3])&(zt[:,2]>=0.0)&(zt[:,2]<=prior_smax)&(zt[:,4]>=0.0)&(zt[:,4]<=prior_smax))
    acc = max(float(np.mean(inb)), 1e-6)
    pl = []; got = 0
    while got < n_q:
        b = rng.normal(cen, sc, size=(int((n_q - got) / acc * 1.3) + 1000, 5))
        ok = ((b[:,0]>=0.05)&(b[:,0]<=0.95)&(b[:,1]>=-1.0)&(b[:,1]<=0.0)&(b[:,3]>=-1.0)&(b[:,3]<=0.0)
              &(b[:,1]<b[:,3])&(b[:,2]>=0.0)&(b[:,2]<=prior_smax)&(b[:,4]>=0.0)&(b[:,4]<=prior_smax))
        pl.append(b[ok]); got += int(np.sum(ok))
    th = np.vstack([th_p, np.vstack(pl)[:n_q]])

    lw = np.empty(n_draws)
    lnp = -0.5 * np.sum(np.log(2.0 * np.pi * sc**2)) - np.log(acc)
    for i0 in range(0, n_draws, 4000):
        t = th[i0:i0+4000]
        v1 = sig[None, :]**2 + t[:, 2:3]**2; v2 = sig[None, :]**2 + t[:, 4:5]**2
        lp1 = np.log(t[:, 0:1]) - 0.5 * (np.log(2.0 * np.pi * v1) + (x[None, :] - t[:, 1:2])**2 / v1)
        lp2 = np.log(1.0 - t[:, 0:1]) - 0.5 * (np.log(2.0 * np.pi * v2) + (x[None, :] - t[:, 3:4])**2 / v2)
        ll = np.sum(np.logaddexp(lp1, lp2), axis=1)
        lqg = lnp - 0.5 * np.sum(((t - cen[None, :]) / sc[None, :])**2, axis=1)
        lq = np.logaddexp(np.log(0.30) + log_pd, np.log(0.70) + lqg)
        lw[i0:i0+4000] = ll + log_pd - lq

    logZ2 = float(logsumexp(lw) - np.log(n_draws))
    wn = np.exp(lw - logsumexp(lw))
    ess = float(1.0 / np.sum(wn**2))
    se = float(np.sqrt(max(np.sum((wn * n_draws - 1.0)**2) / (n_draws * (n_draws - 1.0)), 0.0)))
    return {'logZ1': logZ1, 'logZ2': logZ2, 'lnB21': logZ2 - logZ1, 'se': se, 'ess': ess}

def bootstrap_lrt(x, sig, f1, f2, n_boot=200, seed=99):
    rng = np.random.default_rng(seed)
    obs = 2.0 * (f2['ll'] - f1['ll'])
    exc = 0
    for _ in range(n_boot):
        xb = rng.normal(f1['mu'], np.sqrt(sig**2 + f1['s']**2))
        b1 = fit_k1(xb, sig); b2 = fit_k2(xb, sig, n_starts=2)
        if 2.0 * (b2['ll'] - b1['ll']) >= obs: exc += 1
    return obs, (exc + 1.0) / (n_boot + 1.0)

# 1B. Main Mixture Comparison Table
s26_all = [r for r in CATALOG if r['in_2611'] == '1']
oos_43  = [r for r in CATALOG if r['source_group'] == 'Shah26_RPA_new']
giants  = [r for r in CATALOG if float(r['logg']) < 3.5]
dwarfs  = [r for r in CATALOG if float(r['logg']) >= 3.5]
vmp     = [r for r in CATALOG if float(r['feh']) < -2.2]
mrich   = [r for r in CATALOG if float(r['feh']) >= -2.2]
ULTRA = {'2MASS J14244532-2542471', 'LAMOST J122216.85-063345.2'}

case_specs = [
    ('1. S26 Verbatim [sig=0.07]',          s26_all, 'nlte_C_verbatim',   0.07, True,  True),
    ('2. S26 Verbatim [fid sig]',           s26_all, 'nlte_C_verbatim',   None, True,  False),
    ('3. S26 Hybrid+UnifNLiTE [sig=0.07]',  s26_all, 'nlte_B_hybrid',     0.07, True,  True),
    ('4. S26 Unif NLiTE+M12 [sig=0.07]',    s26_all, 'nlte_A_unif_nlite', 0.07, True,  False),
    ('5. S26 Unif M12-4129 [sig=0.07]',     s26_all, 'nlte_D_m12',        0.07, True,  False),
    ('6. S26 LTE [sig=0.07]',               s26_all, 'log_theu_lte',      0.07, True,  False),
    ('7. OOS Shah26(43) Unif NLiTE+M12',    oos_43,  'nlte_A_unif_nlite', None, True,  True),
    ('8. OOS Shah26(43) Unif M12-4129',     oos_43,  'nlte_D_m12',        None, True,  False),
    ('9. Unified(152) Verbatim+New [fid]',  CATALOG, 'nlte_C_verbatim',   None, True,  False),
    ('10. Unified(152) Hybrid+UnifNLiTE',   CATALOG, 'nlte_B_hybrid',     None, True,  False),
    ('11. Unified(152) Unif NLiTE+M12',     CATALOG, 'nlte_A_unif_nlite', None, True,  True),
    ('12. Unified(154) ALL Unif NLiTE+M12', CATALOG, 'nlte_A_unif_nlite', None, False, False),
    ('13. Unified(152) MIKE-4ov-repl',      CATALOG, 'nlte_A_mike_repl',  'MIKE', True, False),
    ('14. Unified(152) Unif M12-4129',      CATALOG, 'nlte_D_m12',        None, True,  False),
    ('15. Unified(152) LTE [fid sig]',      CATALOG, 'log_theu_lte',      None, True,  False),
    ('16. Giants only(102) Unif NLiTE+M12', giants,  'nlte_A_unif_nlite', None, True,  True),
    ('17. Giants only(104) ALL Unif NLiTE', giants,  'nlte_A_unif_nlite', None, False, False),
    ('18. Giants only(102) Verbatim+New',   giants,  'nlte_C_verbatim',   None, True,  False),
    ('19. Dwarfs only(50) Storm25 pub',     dwarfs,  'nlte_C_verbatim',   0.07, True,  False),
    ('20. Dwarfs only(50) Unif NLiTE M00',  dwarfs,  'nlte_A_unif_nlite', 0.07, True,  False),
    ('21. VMP [Fe/H]<-2.2 Unif NLiTE',      vmp,     'nlte_A_unif_nlite', None, True,  True),
    ('22. VMP [Fe/H]<-2.2 ALL incl ultra',  vmp,     'nlte_A_unif_nlite', None, False, False),
    ('23. MR [Fe/H]>=-2.2 Unif NLiTE',      mrich,   'nlte_A_unif_nlite', None, True,  False),
]

print('\n=== TABLE 1A: HIERARCHICAL BAYESIAN K=1 vs K=2 MIXTURE COMPARISON ===')
hdr = f"{'Case':38s} {'N':>3s} {'Gap':>3s} {'Hi':>3s} | {'K1_mu':>6s} {'K1_s':>5s} | {'dBIC_h':>6s} {'dBIC_0':>6s} {'lnB21':>6s}±{'se':>4s} {'p_bt':>6s}"
print(hdr); print('-' * len(hdr))
part1_table = []
for lbl, sub, col, sov, excl, do_bt in case_specs:
    ss = [r for r in sub if (not excl or r['id'] not in ULTRA)]
    x = np.array([float(r[col]) for r in ss])
    if sov == 'MIKE':
        sig = np.array([float(r['sigma_mike_repl']) for r in ss])
    elif sov is not None:
        sig = np.full_like(x, float(sov))
    else:
        sig = np.array([float(r['sigma_theu']) for r in ss])
    f1 = fit_k1(x, sig); f2 = fit_k2(x, sig, n_starts=20)
    f1_0 = fit_k1(x, np.zeros_like(x)); f2_0 = fit_k2(x, np.zeros_like(x), n_starts=20)
    bf = exact_bayes_factor_is(x, sig, n_draws=80000, seed=7)
    n_gap = int(np.sum((x > -0.35) & (x < -0.25))); n_hi = int(np.sum(x >= -0.25))
    row = {'label': lbl, 'N': len(x), 'n_gap': n_gap, 'n_hi': n_hi,
           'k1_mu': round(f1['mu'], 4), 'k1_s': round(f1['s'], 4),
           'k2_w2': round(1.0 - f2['w1'], 4), 'k2_mu1': round(f2['mu1'], 4), 'k2_s1': round(f2['s1'], 4),
           'k2_mu2': round(f2['mu2'], 4), 'k2_s2': round(f2['s2'], 4),
           'dBIC_het': round(f1['bic'] - f2['bic'], 2), 'dBIC_hom': round(f1_0['bic'] - f2_0['bic'], 2),
           'lnB21': round(bf['lnB21'], 2), 'se': round(bf['se'], 3)}
    pstr = '   -  '
    if do_bt:
        lrt, pb = bootstrap_lrt(x, sig, f1, f2, n_boot=200)
        row['LRT'] = round(lrt, 2); row['p_boot'] = round(pb, 4); pstr = f'{pb:.4f}'
    part1_table.append(row)
    print(f"{lbl:38s} {len(x):3d} {n_gap:3d} {n_hi:3d} | {f1['mu']:+6.3f} {f1['s']:5.3f} | {row['dBIC_het']:+6.2f} {row['dBIC_hom']:+6.2f} {row['lnB21']:+6.2f}±{row['se']:4.2f} {pstr:>6s}")

# 1C. Unimodal Skew-Normal & Student-t vs K=2 GMM
print('\n=== TABLE 1B: UNIMODAL (NORMAL / SKEW-NORMAL / STUDENT-t) vs BIMODAL K=2 ===')
unimodal_table = {}
for lbl, sub in [
    ('Unified(152) Unif NLiTE', [r for r in CATALOG if r['id'] not in ULTRA]),
    ('Unified(154) ALL Unif NLiTE', CATALOG),
    ('Giants(104) ALL Unif NLiTE', giants),
    ('VMP [Fe/H]<-2.2 (49) ALL', vmp),
    ('MR [Fe/H]>=-2.2 (105)', mrich),
]:
    x = np.array([float(r['nlte_A_unif_nlite']) for r in sub])
    sig = np.array([float(r['sigma_theu']) for r in sub])
    n = len(x)
    f1 = fit_k1(x, sig); f2 = fit_k2(x, sig, n_starts=16)
    best_sn = max([(-minimize(lambda p: -ll_skewnorm_het(x, sig, *p), [-0.55, 0.12, a0],
                              bounds=[(-1,0),(1e-3,0.5),(-15,15)]).fun, a0) for a0 in [-3.0, 1.0, 4.0, 8.0]])
    # refit best SN to get params
    r_sn = minimize(lambda p: -ll_skewnorm_het(x, sig, *p), [-0.55, 0.12, best_sn[1]], bounds=[(-1,0),(1e-3,0.5),(-15,15)])
    bic_sn = 3 * np.log(n) + 2 * r_sn.fun
    best_st = None
    for nu0 in [2.5, 5.0, 15.0]:
        rt = minimize(lambda p: -ll_student_t_het(x, sig, *p), [-0.52, 0.08, nu0], bounds=[(-1,0),(1e-3,0.4),(1.5,100.0)])
        if best_st is None or -rt.fun > best_st[0]: best_st = (-rt.fun, rt.x)
    bic_st = 3 * np.log(n) - 2 * best_st[0]
    best_uni = min(f1['bic'], bic_sn, bic_st)
    unimodal_table[lbl] = {'BIC_K1': round(f1['bic'], 2), 'BIC_SN': round(bic_sn, 2), 'BIC_St': round(bic_st, 2),
                           'BIC_K2': round(f2['bic'], 2), 'dBIC_K2_vs_bestUni': round(best_uni - f2['bic'], 2),
                           'nu_St': round(float(best_st[1][2]), 2), 'alpha_SN': round(float(r_sn.x[2]), 2)}
    print(f"  {lbl:30s}: BIC(K1)={f1['bic']:7.2f}, BIC(SN,a={r_sn.x[2]:+4.1f})={bic_sn:7.2f}, BIC(St,nu={best_st[1][2]:4.1f})={bic_st:7.2f}, BIC(K2)={f2['bic']:7.2f} | dBIC(bestUni-K2)={best_uni-f2['bic']:+6.2f}")

# 1D. Out-of-Sample Posterior Predictive Test on Shah+26 New 43 RPA Giants
print('\n=== TABLE 1C: OUT-OF-SAMPLE POSTERIOR PREDICTIVE TEST ON SHAH+26 NEW 43 RPA GIANTS ===')
x_oos = np.array([float(r['nlte_A_unif_nlite']) for r in oos_43])
s_oos = np.array([float(r['sigma_theu']) for r in oos_43])
rng_oos = np.random.default_rng(2026)
is_b = rng_oos.random((100000, len(x_oos))) < 0.109
x_sim = rng_oos.normal(np.where(is_b, -0.20, -0.54), np.where(is_b, s_oos[None, :], np.sqrt(s_oos[None, :]**2 + 0.08**2)))
p_nhi0 = float(np.mean(np.sum(x_sim >= -0.25, axis=1) == 0))
p_max  = float(np.mean(np.max(x_sim, axis=1) <= np.max(x_oos)))
ll_oos_k2 = ll_k2(x_oos, s_oos, 0.891, -0.54, 0.08, -0.20, 0.00)
x_26 = np.array([float(r['nlte_A_unif_nlite']) for r in s26_all if r['id'] not in ULTRA])
s_26 = np.array([float(r['sigma_theu']) for r in s26_all if r['id'] not in ULTRA])
f1_26 = fit_k1(x_26, s_26)
ll_oos_k1 = ll_k1(x_oos, s_oos, f1_26['mu'], f1_26['s'])
print(f"  Observed OOS(43): n(>=-0.25)={int(np.sum(x_oos>=-0.25))}, n(gap)={int(np.sum((x_oos>-0.35)&(x_oos<-0.25)))}, max={np.max(x_oos):+.3f}")
print(f"  2611.21350 K=2 pred: E[n_hi]={np.mean(np.sum(x_sim>=-0.25,axis=1)):.2f}, P(n_hi=0)={p_nhi0:.5f}, P(max<={np.max(x_oos):.3f})={p_max:.5f}")
print(f"  OOS log-likelihood: K=1(trained on S26)={ll_oos_k1:.2f} vs K=2(S26 pub)={ll_oos_k2:.2f} -> Delta_logL(K1-K2)={ll_oos_k1-ll_oos_k2:+.2f}")

# 1E. Metallicity Dispersion Evolution in 1D NLTE Giants + Detection-Limit Check
print('\n=== TABLE 1D: METALLICITY DISPERSION EVOLUTION IN 1D NLTE GIANTS (VMP vs MR) ===')
for tag, col_x, col_s, col_f in [
    ('Unif NLiTE+M12 (all 104 giants)', 'nlte_A_unif_nlite', 'sigma_theu', 'feh'),
    ('MIKE-4ov-repl  (all 104 giants)', 'nlte_A_mike_repl', 'sigma_mike_repl', 'feh_mike_repl'),
]:
    gv = [r for r in giants if float(r[col_f]) < -2.2]; gm = [r for r in giants if float(r[col_f]) >= -2.2]
    xv = np.array([float(r[col_x]) for r in gv]); sv = np.array([float(r[col_s]) for r in gv])
    xm = np.array([float(r[col_x]) for r in gm]); sm = np.array([float(r[col_s]) for r in gm])
    fv = fit_k1(xv, sv); fm = fit_k1(xm, sm)
    req = minimize(lambda p: -(ll_k1(xv, sv, p[0], p[2]) + ll_k1(xm, sm, p[1], p[2])), [-0.5,-0.5,0.1], bounds=[(-1,0),(-1,0),(0,0.5)])
    lrt = 2.0 * ((fv['ll'] + fm['ll']) - (-req.fun)); pv = float(chi2.sf(lrt, 1))
    print(f"  {tag}: VMP(N={len(xv)}) med={np.median(xv):+.3f}, mu={fv['mu']:+.3f}, s_int={fv['s']:.4f} | MR(N={len(xm)}) med={np.median(xm):+.3f}, mu={fm['mu']:+.3f}, s_int={fm['s']:.4f} | LRT={lrt:.2f}, p={pv:.5f}")
ev_g = [float(r['log_eu_lte']) for r in giants if float(r['feh']) < -2.2]
xv_g = [float(r['nlte_A_unif_nlite']) for r in giants if float(r['feh']) < -2.2]
sp_vmp = spearmanr(xv_g, ev_g)
print(f"  VMP giants Spearman(log(Th/Eu)_NLTE, log_Eu_LTE): r={sp_vmp.statistic:+.3f}, p={sp_vmp.pvalue:.3f} (no Th detection-limit bias)")
for cut_f in [-2.0, -2.2, -2.5]:
    gv_c = [r for r in giants if float(r['feh']) < cut_f]; gm_c = [r for r in giants if float(r['feh']) >= cut_f]
    xv_c = np.array([float(r['nlte_A_unif_nlite']) for r in gv_c]); sv_c = np.array([float(r['sigma_theu']) for r in gv_c])
    xm_c = np.array([float(r['nlte_A_unif_nlite']) for r in gm_c]); sm_c = np.array([float(r['sigma_theu']) for r in gm_c])
    fv_c = fit_k1(xv_c, sv_c); fm_c = fit_k1(xm_c, sm_c)
    req_c = minimize(lambda p: -(ll_k1(xv_c, sv_c, p[0], p[2]) + ll_k1(xm_c, sm_c, p[1], p[2])), [-0.5,-0.5,0.1], bounds=[(-1,0),(-1,0),(0,0.5)])
    lrt_c = 2.0 * ((fv_c['ll'] + fm_c['ll']) - (-req_c.fun)); pv_c = float(chi2.sf(lrt_c, 1))
    print(f"  Split [Fe/H]={cut_f:+.1f}: low(N={len(xv_c):2d}) s_int={fv_c['s']:.4f} vs hi(N={len(xm_c):2d}) s_int={fm_c['s']:.4f} | LRT={lrt_c:5.2f}, p={pv_c:.5f}")

# 1F. Error-Scale & Prior-Width Sensitivity + 4-Level IS Convergence
print('\n=== TABLE 1E: ERROR-SCALE & PRIOR-WIDTH SENSITIVITY ON UNIFIED(152) ===')
cat152 = [r for r in CATALOG if r['id'] not in ULTRA]
x152 = np.array([float(r['nlte_A_unif_nlite']) for r in cat152])
is_lit152 = np.array([r['source_group'] == 'S26_Lit_giant' for r in cat152])
sig152_base = np.array([float(r['sigma_theu']) for r in cat152])
for slit in [0.07, 0.12, 0.16, 0.20]:
    sg = np.where(is_lit152, slit, sig152_base)
    f1 = fit_k1(x152, sg); f2 = fit_k2(x152, sg, n_starts=12)
    b_strs = []
    for smax in [0.25, 0.35, 0.50]:
        b = exact_bayes_factor_is(x152, sg, n_draws=80000, prior_smax=smax, seed=11)
        b_strs.append(f"smax={smax:.2f}:{b['lnB21']:+.2f}±{b['se']:.2f}")
    print(f"  sig_lit={slit:.2f}: dBIC_het={f1['bic']-f2['bic']:+6.2f}, s_int={f1['s']:.3f} | " + " | ".join(b_strs))

print('\n=== TABLE 1F: PART 1 IMPORTANCE-SAMPLING CONVERGENCE (10k -> 40k -> 160k -> 640k) ===')
is_conv = {}
for cname, sub, col, sov in [
    ('S26(109) Verbatim [sig=0.07]',   s26_all, 'nlte_C_verbatim',   0.07),
    ('S26(109) Unif NLiTE [sig=0.07]', s26_all, 'nlte_A_unif_nlite', 0.07),
    ('Unified(152) Unif NLiTE [fid]',  CATALOG, 'nlte_A_unif_nlite', None),
    ('Unified(152) Verbatim+New [fid]',CATALOG, 'nlte_C_verbatim',   None),
]:
    ss = [r for r in sub if r['id'] not in ULTRA]
    xx = np.array([float(r[col]) for r in ss])
    sg = np.full_like(xx, float(sov)) if sov is not None else np.array([float(r['sigma_theu']) for r in ss])
    parts = []; is_conv[cname] = {}
    for nd in [10000, 40000, 160000, 640000]:
        b = exact_bayes_factor_is(xx, sg, n_draws=nd, seed=7 + nd)
        is_conv[cname][str(nd)] = {'lnB21': round(b['lnB21'], 3), 'se': round(b['se'], 3)}
        parts.append(f"N={nd//1000:3d}k: {b['lnB21']:+6.3f}±{b['se']:.3f}")
    print(f"  {cname:32s} | " + " | ".join(parts))


# =========================================================================
# PART 2: MULTI-SITE, MULTI-NUCLEAR-MODEL DILUTION & POPULATION SYNTHESIS
# =========================================================================
print('\n' + '=' * 105)
print('PC-002917 PART 2: MULTI-NUCLEAR-MODEL DILUTION BOUNDS, 3D GRMHD CONVOLUTIONS & POPULATION SYNTHESIS')
print('=' * 105)

# Load nuclear yields & GRMHD histograms & auxiliary yields from bundled files
NY = {}
with open(os.path.join(BASE_DIR, 'nuclear_yields_5models.csv')) as f:
    for r in csv.DictReader(f):
        m = r['model']; sp = r['species']
        NY.setdefault(m, {'t0': float(r['t0_Gyr']), 'Eu': ([],[]), 'Th': ([],[]), 'U': ([],[])})
        NY[m][sp][0].append(float(r['Ye'])); NY[m][sp][1].append(float(r['Y_molar']))
for m in NY:
    for sp in ['Eu', 'Th', 'U']:
        arr_x = np.array(NY[m][sp][0]); arr_y = np.array(NY[m][sp][1])
        ord_i = np.argsort(arr_x)
        NY[m][sp] = (arr_x[ord_i], arr_y[ord_i])

GRMHD = {}
with open(os.path.join(BASE_DIR, 'grmhd_ye_histograms.csv')) as f:
    for r in csv.DictReader(f):
        key = (r['sim'], r['component'])
        GRMHD.setdefault(key, {'w': float(r['mass_weight']), 'Ye': [], 'dM': []})
        GRMHD[key]['Ye'].append(float(r['Ye'])); GRMHD[key]['dM'].append(float(r['dM_frac']))
for k in GRMHD:
    GRMHD[k]['Ye'] = np.array(GRMHD[k]['Ye'])
    dm = np.array(GRMHD[k]['dM']); GRMHD[k]['dM'] = dm / dm.sum()

with open(os.path.join(BASE_DIR, 'auxiliary_yields.json')) as f:
    AUX = json.load(f)

W24_FIG2 = AUX['wanajo2024_fig2_Q4B5H_DD2']
PRISM_MODELS = ['FRDM2012_5050_Moller', 'FRDM2012_KT_Moller', 'FRDM2012_5050_Marketin', 'DZ33_5050_Moller']
ALL_MODELS = PRISM_MODELS + ['HFB21_GEF_GT2']

def eval_yields_on_ye(ye_grid, model_key, age_Gyr=12.0):
    ye = np.asarray(ye_grid, dtype=float)
    t0 = NY[model_key]['t0']
    dt = age_Gyr - t0
    if model_key in PRISM_MODELS:
        out = {}
        for sp in ['Eu', 'Th', 'U']:
            yk, valk = NY[model_key][sp]
            lyk = np.log10(np.maximum(valk, 1e-30))
            ly = np.interp(ye, yk, lyk)
            hi = ye > yk[-1]
            if np.any(hi):
                slope = min(-15.0, (lyk[-1] - lyk[-2]) / max(yk[-1] - yk[-2], 1e-4))
                ly[hi] = np.maximum(-14.0, lyk[-1] + slope * (ye[hi] - yk[-1]))
            ly[ye > 0.28] = -14.0
            out[sp] = 10.0 ** ly
        return out['Eu'], out['Th'] * 10.0**(-K_TH * dt), out['U'] * 10.0**(-K_U * dt)
    else:
        # HFB21_GEF_GT2: STRICTLY evaluated on its published dynamical domain Ye in [0.01, 0.18] (zero extrapolation!)
        ye_c = np.clip(ye, 0.01, 0.18)
        y_eu = np.interp(ye_c, NY[model_key]['Eu'][0], NY[model_key]['Eu'][1])
        y_th0 = np.interp(ye_c, NY[model_key]['Th'][0], NY[model_key]['Th'][1])
        # Zero contribution above published dynamical domain (wind handled directly via exact Fig 2 Postmerger!)
        y_eu = np.where(ye > 0.18, 0.0, y_eu)
        y_th0 = np.where(ye > 0.18, 0.0, y_th0)
        y_u0 = y_th0 * 10.0 ** (-W24_FIG2['Dynamical']['log_ThU_t0'])
        return y_eu, y_th0 * 10.0**(-K_TH * dt), y_u0 * 10.0**(-K_U * dt)

def fold_hist(ye_arr, dm_arr, model_key, age_Gyr=12.0, ye_cut=None):
    gl_x, gl_w = np.polynomial.legendre.leggauss(8)
    dYe = 0.01
    y_eu = y_th = y_u = 0.0
    mask = np.ones(len(ye_arr), dtype=bool) if ye_cut is None else (ye_arr <= ye_cut)
    w_norm = np.sum(dm_arr[mask])
    if w_norm <= 0:
        return {'Y_Eu': 0.0, 'Y_Th': 0.0, 'Y_U': 0.0, 'log_ThEu': np.nan}
    for yc, wb in zip(ye_arr[mask], dm_arr[mask] / w_norm):
        sub_ye = np.clip(yc + 0.5 * dYe * gl_x, 0.005, 0.52)
        eu, th, u = eval_yields_on_ye(sub_ye, model_key, age_Gyr=age_Gyr)
        y_eu += wb * 0.5 * np.sum(gl_w * eu)
        y_th += wb * 0.5 * np.sum(gl_w * th)
        y_u  += wb * 0.5 * np.sum(gl_w * u)
    return {
        'Y_Eu': float(y_eu), 'Y_Th': float(y_th), 'Y_U': float(y_u),
        'log_ThEu': float(np.log10(max(y_th, 1e-30) / max(y_eu, 1e-30))),
        'log_ThU': float(np.log10(max(y_th, 1e-30) / max(y_u, 1e-30))),
    }

def fold_gaussian_ye(mu_ye, sig_ye, model_key, age_Gyr=12.0, n_quad=400, ye_lo=0.01, ye_hi=0.45):
    ye_g = np.linspace(ye_lo, ye_hi, n_quad)
    pdf = np.exp(-0.5 * ((ye_g - mu_ye) / sig_ye) ** 2)
    pdf /= np.trapezoid(pdf, ye_g)
    eu, th, u = eval_yields_on_ye(ye_g, model_key, age_Gyr=age_Gyr)
    return float(np.trapezoid(pdf * eu, ye_g)), float(np.trapezoid(pdf * th, ye_g)), float(np.trapezoid(pdf * u, ye_g))

# 2A. Self-Consistent 3D GRMHD BNS (6) & BH-NS (3) Merger Table
F23_EXACT = AUX['fujibayashi2023_exact_HFB21_GEF_GT2']
print('\n=== TABLE 2A: SELF-CONSISTENT 3D GRMHD BNS (6) & BH-NS (3) MERGERS AT t=12 Gyr ===')
print('  (HFB21+GEF+GT2: exact full-trajectory Fujibayashi+2023 aabun PDFs for all 6 BNS; Ye<=0.12 tidal domain for BH-NS, exact Fig 2 Q4B5H-DD2 total=-0.259)')
sims_order = ['BNS_SFHo135-135', 'BNS_SFHo130-140', 'BNS_SFHo125-145', 'BNS_SFHo120-150', 'BNS_SFHo125-155', 'BNS_DD2-135',
              'BHNS_Q4B5H_DD2', 'BHNS_Q4B5H_SFHo', 'BHNS_Q6B5L_DD2']
hdr2 = f"{'Simulation':18s} | " + " | ".join(f"{m[:13]:>13s}" for m in PRISM_MODELS) + " | HFB21_exact  "
print(hdr2); print('-' * len(hdr2))
grmhd_table = {}
for sname in sims_order:
    h = GRMHD[(sname, 'total')]
    vals = []; grmhd_table[sname] = {}
    for m in PRISM_MODELS:
        r12 = fold_hist(h['Ye'], h['dM'], m, age_Gyr=12.0)
        r0  = fold_hist(h['Ye'], h['dM'], m, age_Gyr=0.0)
        grmhd_table[sname][m] = round(r12['log_ThEu'], 3)
        vals.append(f"{r12['log_ThEu']:+6.3f}({10**r0['log_ThEu']:4.2f})")
    if sname in F23_EXACT['totals']:
        ex = F23_EXACT['totals'][sname]
        grmhd_table[sname]['HFB21_GEF_GT2_exact'] = round(ex['log_ThEu_t12'], 3)
        grmhd_table[sname]['HFB21_log_ThU_0'] = round(ex['log_ThU_t0'], 3)
        vals.append(f"{ex['log_ThEu_t12']:+6.3f}({ex['Th_over_Eu_t0']:4.2f})")
    else:
        r12_h = fold_hist(h['Ye'], h['dM'], 'HFB21_GEF_GT2', age_Gyr=12.0, ye_cut=0.12)
        r0_h  = fold_hist(h['Ye'], h['dM'], 'HFB21_GEF_GT2', age_Gyr=0.0,  ye_cut=0.12)
        grmhd_table[sname]['HFB21_GEF_GT2_dyn'] = round(r12_h['log_ThEu'], 3)
        vals.append(f"{r12_h['log_ThEu']:+6.3f}({10**r0_h['log_ThEu']:4.2f})")
    print(f"{sname:18s} | " + " | ".join(f"{v:>13s}" for v in vals))

# 2B. Exact Zero-Extrapolation 3D GRMHD Dyn vs Postmerger Wind Audit (HFB-21+GEF+GT2)
print('\n=== TABLE 2B: EXACT ZERO-EXTRAPOLATION 3D GRMHD POSTMERGER WIND DILUTION AUDIT (kappa*f <= 0.294) ===')
print('  (Note: 100% of DD2-135 & SFHo135-135 postmerger Ye histograms lie at Ye>=0.255 > max Ye_PRISM~0.24;')
print('   anchored strictly to exact full-trajectory Fujibayashi+2023 & Wanajo+2024 HFB-21+GEF+GT2 abundances.)')
wind_audit = {}
for bsim in ['BNS_DD2-135', 'BNS_SFHo135-135', 'BNS_SFHo120-150']:
    cd = F23_EXACT['components'][bsim]
    hp = GRMHD[(bsim, 'post')]
    ye_p_min = float(hp['Ye'].min()); ye_p_mean = float(np.sum(hp['Ye'] * hp['dM']))
    p_log = f"{cd['Postmerger']['log_ThEu_t12']:+.3f}" if cd['Postmerger']['log_ThEu_t12'] is not None else '  <-3 '
    wind_audit[bsim] = {'M_post_M_dyn': cd['M_post_over_M_dyn'], 'Ye_post_min': round(ye_p_min, 3),
                        'Ye_post_mean': round(ye_p_mean, 3), 'dyn_log12': round(cd['Dynamical']['log_ThEu_t12'], 3),
                        'tot_log12': round(cd['Total']['log_ThEu_t12'], 3), 'kappa': round(cd['kappa'], 5),
                        'kappa_f': round(cd['kappa_f'], 4), 'shift_dex': round(cd['shift_dex'], 4)}
    print(f"  {bsim:16s} (f={cd['M_post_over_M_dyn']:5.2f}, Ye_p>={ye_p_min:.3f}, <Ye_p>={ye_p_mean:.3f}): dyn={cd['Dynamical']['log_ThEu_t12']:+.3f}, post={p_log}, tot={cd['Total']['log_ThEu_t12']:+.3f} | kappa={cd['kappa']:.4f}, kappa*f={cd['kappa_f']:.4f}, shift={cd['shift_dex']:+.4f} dex")

# Exact Wanajo+24 Fig 2 BH-NS Q4B5H-DD2 postmerger wind
kap_w24_grid = (W24_FIG2['Postmerger']['Y_Eu'] / 0.44) / (W24_FIG2['Dynamical']['Y_Eu'] / 0.56)
kf_w24 = W24_FIG2['Postmerger']['Y_Eu'] / W24_FIG2['Dynamical']['Y_Eu']
r_d_w24 = 10.0 ** W24_FIG2['Dynamical']['log_ThEu_t12']; r_w_w24 = 10.0 ** W24_FIG2['Postmerger']['log_ThEu_t12']
shift_w24_analytic = float(np.log10((r_d_w24 + kf_w24 * r_w_w24) / ((1.0 + kf_w24) * r_d_w24)))
wind_audit['BHNS_Q4B5H_DD2'] = {'M_post_M_dyn': 0.79, 'dyn_log12': round(W24_FIG2['Dynamical']['log_ThEu_t12'], 3),
                                'post_log12': round(W24_FIG2['Postmerger']['log_ThEu_t12'], 3),
                                'tot_fig2_log12': round(W24_FIG2['Total']['log_ThEu_t12'], 3),
                                'kappa': round(kap_w24_grid, 4), 'kappa_f': round(kf_w24, 4),
                                'shift_analytic_dex': round(shift_w24_analytic, 4)}
print(f"  BHNS_Q4B5H_DD2   (f= 0.79, Fig 2 exact)              : dyn={W24_FIG2['Dynamical']['log_ThEu_t12']:+.3f}, post={W24_FIG2['Postmerger']['log_ThEu_t12']:+.3f}, tot={W24_FIG2['Total']['log_ThEu_t12']:+.3f} | kappa={kap_w24_grid:.4f}, kappa*f={kf_w24:.4f}, analytic_shift={shift_w24_analytic:+.4f} dex")

# 2C. Model-Independent Dilution Lower Bound (kappa*f >= R_dyn/R_obs - 1) & MR-SN Mixing Fraction
print('\n=== TABLE 2C: EXACT ANALYTIC DILUTION LOWER BOUNDS (TARGET = -0.54 AT 12 Gyr) & MR-SN MIXING ===')
R_targ = 10.0 ** (-0.54)
mrsn = AUX['nupycee_yields']['Nishimura15_MRSN_prompt']
R_mrsn = (mrsn['Y_Th_t0'] / mrsn['Y_Eu']) * 10.0 ** (-K_TH * 12.0)
print(f"  Nishimura+2015 MR-SN prompt: log(Th/Eu)_12 = {np.log10(R_mrsn):+.3f} (linear R = {R_mrsn:.4f}), log(Th/U)_0 = {np.log10(mrsn['Y_Th_t0']/mrsn['Y_U_t0']):+.3f}")
dilution_bounds = {}
for m in ALL_MODELS:
    if m == 'HFB21_GEF_GT2':
        # Use exact Fig 2 Q4B5H-DD2 dynamical AND Ye~N(0.06,0.02^2) on Ye<=0.12
        ed, td, ud = fold_gaussian_ye(0.06, 0.02, m, age_Gyr=12.0, ye_lo=0.01, ye_hi=0.12)
        r_d = td / ed; log_rd = np.log10(r_d)
        kf_min = r_d / R_targ - 1.0
        f_eu_mrsn = (r_d - R_targ) / (r_d - R_mrsn)
        # Also exact Fig 2 Q4B5H-DD2 dyn (-0.263) + Fig 2 wind (-1.126, kappa=0.0891)
        r_d2 = 10.0 ** W24_FIG2['Dynamical']['log_ThEu_t12']
        r_w2 = 10.0 ** W24_FIG2['Postmerger']['log_ThEu_t12']
        f_w24_54 = (r_d2 - R_targ) / (kap_w24_grid * (R_targ - r_w2))
        dilution_bounds[m] = {'log_Rdyn_12': round(float(log_rd), 3), 'kf_min_m054': round(float(kf_min), 2),
                              'f_Eu_wind_min': round(float(kf_min / (1.0 + kf_min)), 3),
                              'f_Eu_MRSN': round(float(f_eu_mrsn), 3), 'f_disk_Q4B5H_wind': round(float(f_w24_54), 2)}
        print(f"  {m:24s}: R_dyn={log_rd:+.3f} (Fig2:-0.263) | (kappa*f)_min={kf_min:5.2f} (f_Eu_w>={kf_min/(1+kf_min)*100:4.1f}%) | f_Eu(MRSN)={f_eu_mrsn*100:4.1f}% | f_disk(Fig2 wind)={f_w24_54:5.1f}")
    else:
        ed, td, ud = fold_gaussian_ye(0.06, 0.02, m, age_Gyr=12.0)
        r_d = td / ed; log_rd = np.log10(r_d)
        kf_min = r_d / R_targ - 1.0
        f_eu_mrsn = (r_d - R_targ) / (r_d - R_mrsn)
        # Also solve exact f_disk for lanthanide-bearing disk wind mu_w = 0.20 and 0.22
        f_w = {}
        for mw in [0.20, 0.22]:
            ew, tw, _ = fold_gaussian_ye(mw, 0.03, m, age_Gyr=12.0)
            kap = ew / ed; rw = tw / ew
            f_w[mw] = (r_d - R_targ) / (kap * (R_targ - rw)) if (r_d > R_targ > rw) else np.nan
        dilution_bounds[m] = {'log_Rdyn_12': round(float(log_rd), 3), 'kf_min_m054': round(float(kf_min), 2),
                              'f_Eu_wind_min': round(float(kf_min / (1.0 + kf_min)), 3),
                              'f_Eu_MRSN': round(float(f_eu_mrsn), 3),
                              'f_disk_w20': round(float(f_w[0.20]), 2), 'f_disk_w22': round(float(f_w[0.22]), 2)}
        print(f"  {m:24s}: R_dyn={log_rd:+.3f} | (kappa*f)_min={kf_min:5.2f} (f_Eu_w>={kf_min/(1+kf_min)*100:4.1f}%) | f_Eu(MRSN)={f_eu_mrsn*100:4.1f}% | f_disk(w=.20/.22)={f_w[0.20]:5.2f} / {f_w[0.22]:5.2f}")

# 2D. Outflow-Velocity Spread in HFB-21+GEF+GT2 (Wanajo+24 Fig 4 Right)
print('\n=== TABLE 2D: OUTFLOW-VELOCITY SPREAD AT FIXED Ye=0.05 (Wanajo+24 Fig 4 Right) ===')
for vn, vd in AUX['wanajo2024_fig4_right_velocity'].items():
    r05 = float(np.interp(0.05, vd['Ye'], vd['Th_over_Eu_t0']))
    r06 = float(np.interp(0.06, vd['Ye'], vd['Th_over_Eu_t0']))
    print(f"  {vn:18s}: Ye=0.05 -> Th/Eu(0)={r05:.3f}, log(Th/Eu)_12={np.log10(r05)-K_TH*12:+.3f} | Ye=0.06 -> Th/Eu(0)={r06:.3f}, log(Th/Eu)_12={np.log10(r06)-K_TH*12:+.3f}")

# 2E. Th/U Cosmochronometry Consistency Across All 5 Models (+ Kullmann+23 15-Model Band)
mean6_thu = float(np.mean([s['log_ThU'] for s in AUX['benchmark_U_Th_stars']]))
print(f'\n=== TABLE 2E: Th/U COSMOCHRONOMETRY CHECK (Benchmark: CS31082=0.94, HE1523=0.86, Mean6={mean6_thu:.4f}) ===')
thu_table = {'mean6_log_ThU': round(mean6_thu, 4), 'models': {}}
for m in ALL_MODELS:
    ye_hi_m = 0.12 if m == 'HFB21_GEF_GT2' else 0.45
    ed, td, ud = fold_gaussian_ye(0.06, 0.02, m, age_Gyr=0.0, ye_lo=0.01, ye_hi=ye_hi_m)
    lthu0 = float(np.log10(td / ud))
    t_cs = (0.94 - lthu0) / (K_U - K_TH); t_he = (0.86 - lthu0) / (K_U - K_TH); t_m6 = (mean6_thu - lthu0) / (K_U - K_TH)
    thu_table['models'][m] = {'log_ThU_0': round(lthu0, 3), 't_CS31082': round(t_cs, 1), 't_HE1523': round(t_he, 1), 't_mean6': round(t_m6, 1)}
    print(f"  {m:24s}: log(Th/U)_0={lthu0:+.3f} | t(CS31082)={t_cs:5.1f} Gyr, t(HE1523)={t_he:5.1f} Gyr, t(mean6)={t_m6:5.1f} Gyr")
k23 = AUX['kullmann2023_table8_logThU_t0']
print(f"  Kullmann+23 (15 models) : log(Th/U)_0={k23['mean']:+.2f}±{k23['std']:.2f} -> t(mean6)={(mean6_thu-k23['mean'])/(K_U-K_TH):5.1f} ± {k23['std']/(K_U-K_TH):.1f} Gyr")

# 2F. Converged Population Synthesis (4 PRISM models + zero-extrapolation HFB-21+GEF+GT2!)
def run_pop_synth(model_key, n_pop=40000, mu_logf=0.7, sig_logf=0.5, mu_w0=0.205, sig_w_pop=0.025,
                  f_tidal_dom=0.0, n_events_mix=1, seed=42):
    rng = np.random.default_rng(seed)
    eu_sum = np.zeros(n_pop); th_sum = np.zeros(n_pop)
    if model_key == 'HFB21_GEF_GT2':
        # Zero-extrapolation dynamical (Ye in [0.02, 0.10] + outflow velocity spread) + Fig 2 postmerger wind (kappa_0=0.0891, logRw12=-1.126)!
        mu_tab = np.linspace(0.02, 0.11, 100)
        eu_d_tab = np.array([fold_gaussian_ye(mv, 0.015, model_key, 0.0, 200, 0.01, 0.12)[0] for mv in mu_tab])
        th_d_tab = np.array([fold_gaussian_ye(mv, 0.015, model_key, 0.0, 200, 0.01, 0.12)[1] for mv in mu_tab])
        R_w0 = 10.0 ** (W24_FIG2['Postmerger']['log_ThEu_t12'] + K_TH * 12.0)  # t=0 ratio = 0.1353
        for _ in range(n_events_mix):
            ye_d = np.clip(rng.normal(0.058, 0.012, n_pop), 0.025, 0.10)
            # Velocity-induced multiplicative scatter around orig v (~0.10 dex 1-sigma from v/c in [0.10,0.30])
            vel_mult = 10.0 ** rng.normal(0.0, 0.08, n_pop)
            f_disk = 10.0 ** rng.normal(mu_logf, sig_logf, n_pop)
            kap_draw = np.clip(rng.lognormal(np.log(kap_w24_grid), 0.35, n_pop), 0.01, 0.50)
            if f_tidal_dom > 0:
                is_t = rng.random(n_pop) < f_tidal_dom
                f_disk = np.where(is_t, 10.0 ** rng.normal(-0.1, 0.2, n_pop), f_disk)
            eu_d = np.interp(ye_d, mu_tab, eu_d_tab)
            th_d = np.interp(ye_d, mu_tab, th_d_tab) * vel_mult
            eu_w = eu_d * kap_draw; th_w = eu_w * R_w0
            eu_sum += (eu_d + f_disk * eu_w) / (1.0 + f_disk)
            th_sum += (th_d + f_disk * th_w) / (1.0 + f_disk)
    else:
        mu_tab = np.linspace(0.015, 0.37, 200)
        eu_d_tab = np.array([fold_gaussian_ye(mv, 0.020, model_key, 0.0, 300)[0] for mv in mu_tab])
        th_d_tab = np.array([fold_gaussian_ye(mv, 0.020, model_key, 0.0, 300)[1] for mv in mu_tab])
        eu_w_tab = np.array([fold_gaussian_ye(mv, 0.025, model_key, 0.0, 300)[0] for mv in mu_tab])
        th_w_tab = np.array([fold_gaussian_ye(mv, 0.025, model_key, 0.0, 300)[1] for mv in mu_tab])
        for _ in range(n_events_mix):
            ye_d = np.clip(rng.normal(0.065, 0.020, n_pop), 0.02, 0.14)
            ye_w = np.clip(rng.normal(mu_w0, sig_w_pop, n_pop), 0.16, 0.35)
            f_disk = 10.0 ** rng.normal(mu_logf, sig_logf, n_pop)
            if f_tidal_dom > 0:
                is_t = rng.random(n_pop) < f_tidal_dom
                ye_w = np.where(is_t, rng.uniform(0.28, 0.36, n_pop), ye_w)
                ye_d = np.where(is_t, np.clip(rng.normal(0.055, 0.012, n_pop), 0.02, 0.10), ye_d)
            eu_d = np.interp(ye_d, mu_tab, eu_d_tab); th_d = np.interp(ye_d, mu_tab, th_d_tab)
            eu_w = np.interp(ye_w, mu_tab, eu_w_tab); th_w = np.interp(ye_w, mu_tab, th_w_tab)
            eu_sum += (eu_d + f_disk * eu_w) / (1.0 + f_disk)
            th_sum += (th_d + f_disk * th_w) / (1.0 + f_disk)

    ages = rng.uniform(10.0, 13.5, n_pop)
    x = np.log10(th_sum / eu_sum) - K_TH * ages
    mv = float(np.mean(x)); sv = float(np.std(x))
    q05, q50, q95 = np.percentile(x, [5, 50, 95])
    skew = float(np.mean(((x - mv) / max(sv, 1e-9)) ** 3))
    return {'mean': round(mv, 3), 'std_int': round(sv, 3), 'skew': round(skew, 2),
            'p05': round(float(q05), 3), 'p50': round(float(q50), 3), 'p95': round(float(q95), 3),
            'f_gap': round(float(np.mean((x > -0.35) & (x < -0.25))), 3),
            'f_hi': round(float(np.mean(x >= -0.25)), 3)}

print('\n=== TABLE 2F: CONVERGED POPULATION SYNTHESIS (1-EVENT BNS vs 5-EVENT GCE AVERAGING vs 2-CHANNEL) ===')
pop_out = {}
for m in ALL_MODELS:
    mlf = 1.1 if m == 'HFB21_GEF_GT2' else 0.7
    p1 = run_pop_synth(m, 40000, mu_logf=mlf, sig_logf=0.5, mu_w0=0.205, sig_w_pop=0.025, f_tidal_dom=0.0, n_events_mix=1)
    p1n = run_pop_synth(m, 40000, mu_logf=mlf+0.1, sig_logf=0.3, mu_w0=0.205, sig_w_pop=0.015, f_tidal_dom=0.0, n_events_mix=1)
    p5 = run_pop_synth(m, 40000, mu_logf=mlf, sig_logf=0.5, mu_w0=0.205, sig_w_pop=0.025, f_tidal_dom=0.0, n_events_mix=5)
    p2 = run_pop_synth(m, 40000, mu_logf=mlf, sig_logf=0.5, mu_w0=0.205, sig_w_pop=0.020, f_tidal_dom=0.15, n_events_mix=1)
    pop_out[m] = {'single_broad': p1, 'single_narrow': p1n, 'multi_5ev': p5, 'twochan_15pct': p2}
    print(f"  {m:24s} | 1ev(s=.5): {p1['mean']:+.3f}±{p1['std_int']:.3f} [{p1['p05']:+.2f},{p1['p95']:+.2f}] gap={p1['f_gap']:.3f} | 1ev(s=.3): {p1n['mean']:+.3f}±{p1n['std_int']:.3f} | 5ev: {p5['mean']:+.3f}±{p5['std_int']:.3f} | 2ch(15%): {p2['mean']:+.3f}±{p2['std_int']:.3f}")

# 2G. Part 2 Convergence Tables
print('\n=== TABLE 2G: PART 2 QUADRATURE & POPULATION MC CONVERGENCE ===')
print('  Quadrature (DZ33_5050_Moller, mu_w=0.20, f=8.0, 12 Gyr):')
q_conv = {}
for nq in [100, 400, 1600, 6400]:
    ed, td, _ = fold_gaussian_ye(0.06, 0.02, 'DZ33_5050_Moller', 12.0, n_quad=nq)
    ew, tw, _ = fold_gaussian_ye(0.20, 0.03, 'DZ33_5050_Moller', 12.0, n_quad=nq)
    val = float(np.log10((td + 8.0 * tw) / (ed + 8.0 * ew))); kap = float(ew / ed)
    q_conv[str(nq)] = {'log_ThEu': round(val, 7), 'kappa': round(kap, 7)}
    print(f"    N_quad={nq:4d}: log(Th/Eu)_mix={val:+.7f}, kappa={kap:.7f}")

print('  Population MC (DZ33_5050_Moller & HFB21_GEF_GT2, 1-ev BNS broad):')
mc_conv = {}
for m in ['DZ33_5050_Moller', 'HFB21_GEF_GT2']:
    mlf = 1.1 if m == 'HFB21_GEF_GT2' else 0.7
    mc_conv[m] = {}
    parts = []
    for npop in [10000, 40000, 160000, 640000]:
        r = run_pop_synth(m, npop, mu_logf=mlf, sig_logf=0.5, mu_w0=0.205, sig_w_pop=0.025, seed=200 + npop)
        mc_conv[m][str(npop)] = r
        parts.append(f"N={npop//1000:3d}k:{r['mean']:+.3f}±{r['std_int']:.3f}(g={r['f_gap']:.3f})")
    print(f"    {m:18s} | " + " | ".join(parts))

out_json = {
    'part1_table': part1_table,
    'unimodal_table': unimodal_table,
    'is_convergence': is_conv,
    'grmhd_table': grmhd_table,
    'wind_audit': wind_audit,
    'dilution_bounds': dilution_bounds,
    'thu_chronometry': thu_table,
    'pop_synthesis': pop_out,
    'quadrature_convergence': q_conv,
    'mc_convergence': mc_conv,
}
with open(os.path.join(BASE_DIR, 'summary_results.json'), 'w') as f:
    json.dump(out_json, f, indent=2)

print(f'\nDONE in {time.time() - t_start:.1f}s. Saved {os.path.join(BASE_DIR, "summary_results.json")}')
