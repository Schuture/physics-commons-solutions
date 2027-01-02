#!/usr/bin/env python3
"""
reproduce_extended.py — Self-contained (~20 min, 1 core) reproduction of all extended tables,
ablations, and convergence checks for PC-001156:
  1. Empirical Bcd lambda_abs vs L, 8 trunk boundary scaling slopes S_k, bin convergence
     (Raw WBC & MI-invariant Copula WBC, nL = 4, 5, 8, 10, 15), and nc14 temporal windows (N=609).
  2. Tangent-vs-FD verification (eps = 1e-2, 1e-3, 1e-4) and exact Green's superposition check.
  3. All 8 maternal scaling regimes (POL23, with separated pre-network du, clamped NoCross, and
     FullNet cancellation), 16-edge attribution (POL23 & Scaled_R1b), Jacobian J(T8) spectral/Rayleigh
     rates across all 23 circuits, and adjoint projection U_1..U_8.
  4. Route 1 fixed-Manu lower bound, Route 2 early t_cut shutoff, Feedforward nulls (T=0, T=diag).
  5. Scaled_R1b 5-circuit family stochastic 2x2 factorial (Raw & Copula WBC, tr(C), rms|S|, bdry_SD),
     multi-seed N=582, bootstrap N_sim = 582/2000/5000, and fresh non-duplicated Bcd N_sim = 582/2000/5000
     + 5-circuit N=2000 MC convergence (with marginal vs. correlation variability split),
     Petkova (2019) mutant-only vs. separate WT comparison (6 patterned mutants + triple-null control),
     Wu (2015) +20% large-embryo test, domain-BC [29-98%] check, and Crombach dm_hkgn53_sss check.
"""
import os, re, json, time, ctypes, subprocess
import numpy as np
from scipy.special import digamma, ndtri
from scipy.stats import rankdata
from scipy.integrate import solve_ivp
import scipy.io

t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
so_path = os.path.join(HERE, "libgapcircuit.so")
c_path  = os.path.join(HERE, "gap_circuit.c")
if (not os.path.exists(so_path)) or (os.path.getmtime(c_path) > os.path.getmtime(so_path)):
    subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", "-o", so_path, c_path, "-lm"])

lib = ctypes.CDLL(so_path)
c_dp = ctypes.POINTER(ctypes.c_double); c_ip = ctypes.POINTER(ctypes.c_int); NULL_DP = ctypes.POINTER(ctypes.c_double)()
lib.integrate_nonlinear.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double] + [c_dp]*17 + [ctypes.c_int, c_ip, c_dp, c_dp, c_dp]
lib.integrate_tangent.argtypes   = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double] + [c_dp]*22 + [ctypes.c_int, c_ip, c_dp]
lib.compute_propagator.argtypes  = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double] + [c_dp]*17
lib.simulate_ensemble.argtypes   = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double] + [c_dp]*18 + [ctypes.c_double, ctypes.c_ulonglong, c_dp]
def dp(a): return np.ascontiguousarray(a, dtype=np.float64).ctypes.data_as(c_dp)

emp = np.load(os.path.join(HERE, "empirical_data_compact.npz"))
L_bcd = emp["L_bcd"].astype(float); P_bcd = emp["P_bcd"].astype(float); xs_bcd = emp["xs_bcd"].astype(float)
mb = np.nanmean(P_bcd, 0); P_bcd_n = (P_bcd - mb.min()) / (mb.max() - mb.min())
L_gap = emp["L_gap301"].astype(float); G301 = emp["G301_90"].astype(float); xs_gap = emp["xs_gap"].astype(float)
for g_i in range(4):
    vc = np.any(np.isfinite(G301[:,:,g_i]), axis=0)
    m = np.nanmean(G301[:,vc,g_i], 0)
    G301[:,vc,g_i] = (G301[:,vc,g_i] - np.nanmin(m)) / (np.nanmax(m) - np.nanmin(m))

L_609 = emp["L_gap609"].astype(float); age_609 = emp["age_gap609"].astype(float)
G609 = emp["G609_90"].astype(float)
for g_i in range(4):
    vc = np.any(np.isfinite(G609[:,:,g_i]), axis=0)
    m = np.nanmean(G609[:,vc,g_i], 0)
    G609[:,vc,g_i] = (G609[:,vc,g_i] - np.nanmin(m)) / (np.nanmax(m) - np.nanmin(m))

lines_d = [l.strip() for l in open(os.path.join(HERE, "figr_fly_xntg.txt")) if l.strip()]
A_fly = np.array([float(x) for l in lines_d[4:] for x in l.split()]).reshape(7, 9, 58)
tt_fly = np.array([0.00, 3.125, 9.375, 15.625, 21.875, 28.125, 34.375, 40.625, 46.875])
xs_58 = np.linspace(0.35, 0.92, 58)

bcd_on58 = np.array([np.interp(xs_58, xs_bcd, P_bcd[e]) for e in range(len(L_bcd))])
mb_m = xs_58 <= 0.85
coef_b = np.linalg.lstsq(np.vstack([bcd_on58.mean(0)[mb_m], np.ones(mb_m.sum())]).T, A_fly[4, 0, mb_m], rcond=None)[0]
bcd_emp_fly = np.maximum(0.0, coef_b[0] * bcd_on58 + coef_b[1])
dlnL_b = (L_bcd - L_bcd.mean()) / L_bcd.mean()
dbcd_emp = np.ascontiguousarray((dlnL_b @ (bcd_emp_fly - bcd_emp_fly.mean(0)[None,:])) / (dlnL_b @ dlnL_b), np.float64)

def adaptive_bins(L, nL):
    s = np.sort(L); cuts = s[np.ceil(np.arange(1, nL+1)*len(L)/nL).astype(int)-1]
    qL = np.zeros(len(L), dtype=int)
    for b in range(1, nL): qL[(L > cuts[b-1]) & (L <= cuts[b])] = b
    return qL

def wishart_bias(n, d):
    return 0.5/np.log(2.0)*(np.sum(digamma(0.5*(n-np.arange(1,d+1)))) - d*np.log(0.5*n))

def normal_scores(X):
    N, Nx, d = X.shape; Z = np.full_like(X, np.nan)
    for j in range(Nx):
        for g in range(d):
            v = X[:, j, g]
            if np.all(np.isfinite(v)):
                Z[:, j, g] = ndtri(rankdata(v, method="average") / (N + 1.0))
    return Z

def wbc_decomp(X, L, nL=5, copula=False, with_marg_corr=False):
    Xf_in = normal_scores(X) if copula else X
    N, Nx, d = Xf_in.shape; cols = np.all(np.isfinite(Xf_in), axis=(0,2)); Xf = Xf_in[:,cols,:]; M = Xf.shape[1]
    qL = adaptive_bins(L, nL); mu = Xf.mean(0); Xc = Xf - mu[None,:,:]
    Ca = np.einsum("nmi,nmj->mij", Xc, Xc)/N; Cw = np.zeros((M, d, d)); ldq = np.zeros(M); ldq_d = np.zeros(M); nq, pq = [], []
    for q in range(nL):
        mq = (qL==q); nqi = int(mq.sum()); pqi = nqi/N; nq.append(nqi); pq.append(pqi)
        Xq = Xf[mq]; Xqc = Xq - Xq.mean(0)[None,:,:]
        Cq = np.einsum("nmi,nmj->mij", Xqc, Xqc)/nqi; Cw += pqi*Cq
        _, l = np.linalg.slogdet(Cq + 1e-15*np.eye(d)[None,:,:]); ldq += pqi*0.5*l/np.log(2)
        if with_marg_corr:
            ldq_d += pqi * 0.5 * np.sum(np.log2(np.maximum(np.diagonal(Cq, axis1=1, axis2=2), 1e-15)), axis=1)
    _, la = np.linalg.slogdet(Ca + 1e-15*np.eye(d)[None,:,:]); _, lw = np.linalg.slogdet(Cw + 1e-15*np.eye(d)[None,:,:])
    ba = wishart_bias(N, d); bq = np.array([wishart_bias(n, d) for n in nq]); pqa = np.array(pq)
    bw = 0.5/np.log(2)*(np.sum(digamma(0.5*(N-nL+1-np.arange(1,d+1)))) - d*np.log(0.5*N))
    dm = float(np.mean(0.5*(la-lw)/np.log(2) - (ba - bw)))
    dv = float(np.mean(0.5*lw/np.log(2) - ldq - (bw - np.sum(pqa*bq))))
    res = dict(tot=round(dm+dv, 5), mean=round(dm, 5), var=round(dv, 5))
    if with_marg_corr:
        lw_d = 0.5 * np.sum(np.log2(np.maximum(np.diagonal(Cw, axis1=1, axis2=2), 1e-15)), axis=1)
        bq1 = np.array([d * wishart_bias(n, 1) for n in nq])
        bw1 = d * (0.5/np.log(2)*(digamma(0.5*(N-nL)) - np.log(0.5*N)))
        dvm = float(np.mean(lw_d - ldq_d - (bw1 - np.sum(pqa*bq1))))
        res["var_marg"] = round(dvm, 5)
        res["var_corr"] = round(dv - dvm, 5)
    return res

# 1. Empirical Bcd decay lengths, boundary S_k, bin convergence (Raw & Copula WBC), nc14 temporal windows
qLb = adaptive_bins(L_bcd, 5); bcd_bins = []
for q in range(5):
    iq = (qLb == q); Lq = float(L_bcd[iq].mean()); pq = P_bcd_n[iq].mean(0)
    mf = (xs_bcd >= 0.15) & (xs_bcd <= 0.55) & (pq > 0.02)
    px = np.polyfit(xs_bcd[mf]*Lq, np.log(pq[mf]), 1)
    bcd_bins.append(dict(L_mean=round(Lq,2), lam_um=round(float(-1.0/px[0]),2), lam_over_L=round(float(-1.0/(px[0]*Lq)),4), A0=round(float(np.exp(px[1])),4)))
mu_bcd = P_bcd_n.mean(0); s_bcd = (dlnL_b @ (P_bcd_n - mu_bcd[None,:])) / (dlnL_b @ dlnL_b)
s_unsc = xs_bcd * np.gradient(mu_bcd, xs_bcd); mb2 = (xs_bcd >= 0.10) & (xs_bcd <= 0.75)
bcd_cos = float(np.dot(s_bcd[mb2], s_unsc[mb2]) / (np.linalg.norm(s_bcd[mb2])*np.linalg.norm(s_unsc[mb2])))
bcd_slp = float(np.dot(s_bcd[mb2], s_unsc[mb2]) / np.dot(s_unsc[mb2], s_unsc[mb2]))

def find_b(p, xs, x0, x1, direc):
    m = (xs >= x0) & (xs <= x1); pp = p[m]; xx = xs[m]
    if pp.max() - pp.min() < 0.15: return np.nan
    pn = (pp - pp.min()) / (pp.max() - pp.min())
    for k in range(len(pn)-1):
        if direc == "down" and pn[k] >= 0.5 and pn[k+1] < 0.5: return float(xx[k]+(0.5-pn[k])/(pn[k+1]-pn[k])*(xx[k+1]-xx[k]))
        if direc == "up"   and pn[k] <= 0.5 and pn[k+1] > 0.5: return float(xx[k]+(0.5-pn[k])/(pn[k+1]-pn[k])*(xx[k+1]-xx[k]))
    return np.nan

emp_b_specs = [("Hb_ant_post",0,0.35,0.58,"down"),("Kr_ant",3,0.35,0.52,"up"),("Kr_post",3,0.48,0.68,"down"),
               ("Kni_ant",2,0.50,0.65,"up"),("Kni_post",2,0.60,0.78,"down"),("Gt_post_ant",1,0.58,0.76,"up"),
               ("Gt_post_post",1,0.72,0.88,"down"),("Hb_post_ant",0,0.72,0.88,"up")]
emp_bdry = {}
for bn, gi, x0, x1, dr in emp_b_specs:
    xb = np.array([find_b(G301[e,:,gi], xs_gap, x0, x1, dr) for e in range(len(L_gap))])
    v = np.isfinite(xb); dl = (L_gap[v]-L_gap[v].mean())/L_gap[v].mean()
    S = float(np.dot(dl, xb[v]-xb[v].mean())/np.dot(dl, dl))
    se = float(np.sqrt(np.sum(((xb[v]-xb[v].mean())-S*dl)**2)/(v.sum()-2)/np.dot(dl,dl)))
    emp_bdry[bn] = dict(mean_xi=round(float(xb[v].mean()),4), sd_xi=round(float(xb[v].std()),4), S=round(S,4), se_S=round(se,4))

bin_conv = {}
for name, arr, Lv in [("Bcd", P_bcd_n[:,:,None], L_bcd), ("4-Gap", G301, L_gap)]:
    bin_conv[name] = {
        "raw_wbc": {str(nL): wbc_decomp(arr, Lv, nL, copula=False) for nL in [4,5,8,10,15]},
        "cop_wbc": {str(nL): wbc_decomp(arr, Lv, nL, copula=True)  for nL in [4,5,8,10,15]},
    }

nc14_emp_windows = {}
for lbl, lo, hi in [("early_15_30", 15, 30), ("mid_30_40", 30, 40), ("midlate_40_50", 40, 50), ("late_50_65", 50, 65)]:
    m = (age_609 >= lo) & (age_609 < hi)
    if m.sum() >= 60:
        nc14_emp_windows[lbl] = dict(N=int(m.sum()), cop_4gap=wbc_decomp(G609[m], L_609[m], nL=4, copula=True),
                                     cop_3gap=wbc_decomp(G609[m][:,:,[0,1,3]], L_609[m], nL=4, copula=True))

# 2. Circuit infrastructure
def build_grid(A_src, xs_arr, dt=0.0625):
    t_max = 46.875; ns = int(round(t_max/dt)); Nx = len(xs_arr)
    t_g = np.linspace(0, t_max, ns+1); t_m = t_g[:-1]+0.5*dt
    def it(arr, ts):
        out = np.empty((len(ts), Nx))
        for j, t in enumerate(ts):
            if t <= 0: out[j] = arr[0]
            elif t >= t_max: out[j] = arr[-1]
            else:
                k = np.searchsorted(tt_fly, t)-1; w = (t-tt_fly[k])/(tt_fly[k+1]-tt_fly[k])
                out[j] = (1-w)*arr[k]+w*arr[k+1]
        return np.ascontiguousarray(out)
    return dict(Nx=Nx, dt=dt, n_steps=ns, save_steps=np.array([int(round(t/dt)) for t in tt_fly], np.int32), xs=xs_arr,
                V0=np.ascontiguousarray(A_src[:4,0]), bcd=np.ascontiguousarray(A_src[4,0]),
                cad_g=it(A_src[5], t_g), cad_m=it(A_src[5], t_m), tll_g=it(A_src[6], t_g), tll_m=it(A_src[6], t_m))

G58 = build_grid(A_fly, xs_58)
M_full = np.ones((4,4)); M_diag = np.eye(4); Z0 = np.zeros((4,58))
pol23 = json.load(open(os.path.join(HERE, "manu23_polished.json")))
raw23 = json.load(open(os.path.join(HERE, "manu23_circuits.json")))
scR1b = json.load(open(os.path.join(HERE, "scaled_circuits_R1b.json")))
ff_T0 = json.load(open(os.path.join(HERE, "FF_no_gap_T0.json")))
ff_Td = json.load(open(os.path.join(HERE, "FF_self_only_Tdiag.json")))

def gp(c):
    return (np.array(c["R"], np.float64), np.array(c["T"], np.float64), np.array(c["m_bcd"], np.float64),
            np.array(c["E_cad"], np.float64), np.array(c["E_tll"], np.float64), np.array(c["h"], np.float64),
            np.array(c["D"], np.float64), np.log(2.0)/np.array(c["t_half"], np.float64))

def solve_nl(c, G, M=M_full, diff_scale=1.0, V0=None, bcd=None, cad_g=None, cad_m=None, tll_g=None, tll_m=None, Vref_g=None, Vref_m=None, record_all=False):
    R, T, mb, Ec, Et, h, D, lam = gp(c); Nx, ns, dt, ss = G["Nx"], G["n_steps"], G["dt"], G["save_steps"]
    V_out = np.empty((len(ss), 4, Nx))
    ag = np.empty((ns+1, 4, Nx)) if record_all else None; am = np.empty((ns, 4, Nx)) if record_all else None
    lib.integrate_nonlinear(Nx, ns, dt, diff_scale, dp(R), dp(T), dp(M), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(G["V0"] if V0 is None else V0), dp(G["bcd"] if bcd is None else bcd),
        dp(G["cad_g"] if cad_g is None else cad_g), dp(G["cad_m"] if cad_m is None else cad_m),
        dp(G["tll_g"] if tll_g is None else tll_g), dp(G["tll_m"] if tll_m is None else tll_m),
        dp(Vref_g) if Vref_g is not None else NULL_DP, dp(Vref_m) if Vref_m is not None else NULL_DP,
        len(ss), ss.ctypes.data_as(c_ip), dp(V_out), dp(ag) if record_all else NULL_DP, dp(am) if record_all else NULL_DP)
    return (V_out.transpose(1,0,2), ag, am) if record_all else V_out.transpose(1,0,2)

def solve_tan(c, G, Vbg, Vbm, M, S0, dbcd=None, dcad_g=None, dcad_m=None, dtll_g=None, dtll_m=None, d_diff=0.0):
    R, T, mb, Ec, Et, h, D, lam = gp(c); Nx, ns, dt, ss = G["Nx"], G["n_steps"], G["dt"], G["save_steps"]
    S_out = np.empty((len(ss), 4, Nx))
    lib.integrate_tangent(Nx, ns, dt, 1.0, d_diff, dp(R), dp(T), dp(M), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(S0), dp(Vbg), dp(Vbm), dp(G["bcd"]), dp(G["cad_g"]), dp(G["cad_m"]), dp(G["tll_g"]), dp(G["tll_m"]),
        dp(dbcd) if dbcd is not None else NULL_DP, dp(dcad_g) if dcad_g is not None else NULL_DP, dp(dcad_m) if dcad_m is not None else NULL_DP,
        dp(dtll_g) if dtll_g is not None else NULL_DP, dp(dtll_m) if dtll_m is not None else NULL_DP,
        len(ss), ss.ctypes.data_as(c_ip), dp(S_out))
    return S_out.transpose(1,0,2)

def d_warp(prof, xs, mode="scaled", alpha=0.0):
    if mode == "scaled" and alpha == 0.0: return np.zeros_like(prof)
    dp_dx = np.gradient(prof, xs, axis=-1)
    out = xs*dp_dx if mode=="ant" else (-(1.0-xs)*dp_dx if mode=="post" else np.zeros_like(prof))
    if alpha != 0.0: out = out + alpha*prof
    return np.ascontiguousarray(out, np.float64)

def warp_1d(prof, xs, ratio, mode="scaled", alpha=0.0):
    if mode == "scaled" and alpha == 0.0: return prof.copy()
    xq = xs*ratio if mode=="ant" else (1.0-(1.0-xs)*ratio if mode=="post" else xs)
    out = np.interp(xq, xs, prof)
    l = xq < xs[0]; r = xq > xs[-1]
    if np.any(l): out[l] = np.maximum(0.0, prof[0] + (prof[1]-prof[0])/(xs[1]-xs[0])*(xq[l]-xs[0]))
    if np.any(r): out[r] = np.maximum(0.0, prof[-1] + (prof[-1]-prof[-2])/(xs[-1]-xs[-2])*(xq[r]-xs[-1]))
    return out * (ratio**alpha) if alpha != 0.0 else out

B_SPECS = [
    ("Hb_ant_post", 0, 0.36, 0.58, "down"), ("Kr_ant", 1, 0.36, 0.54, "up"),
    ("Kr_post", 1, 0.48, 0.68, "down"),     ("Kni_ant", 3, 0.50, 0.66, "up"),
    ("Kni_post", 3, 0.58, 0.78, "down"),    ("Gt_post_ant", 2, 0.56, 0.76, "up"),
    ("Gt_post_post", 2, 0.70, 0.88, "down"),("Hb_post_ant", 0, 0.70, 0.88, "up"),
]
def ext_bdry(p, xs, x0, x1, d):
    m = (xs >= x0) & (xs <= x1); pp = p[m]; xx = xs[m]
    if pp.max() - pp.min() < 15.0: return np.nan
    th = 0.5 * (pp.max() + pp.min())
    for k in range(len(pp) - 1):
        if d == "down" and pp[k] >= th and pp[k+1] < th: return float(xx[k] + (th-pp[k])/(pp[k+1]-pp[k])*(xx[k+1]-xx[k]))
        if d == "up" and pp[k] <= th and pp[k+1] > th: return float(xx[k] + (th-pp[k])/(pp[k+1]-pp[k])*(xx[k+1]-xx[k]))
    return np.nan

def bdry_tan_rms(V, S, xs):
    vals = []
    for _, g, x0, x1, dr in B_SPECS:
        xi = ext_bdry(V[g], xs, x0, x1, dr)
        if np.isnan(xi): continue
        m = (xs >= x0) & (xs <= x1)
        idx_pk = np.where(m)[0][np.argmax(V[g, m])]
        dV = float(np.interp(xi, xs, np.gradient(V[g], xs)))
        if abs(dV) > 1e-6:
            vals.append(-(float(np.interp(xi, xs, S[g])) - 0.5 * S[g, idx_pk]) / dV)
    return float(np.sqrt(np.mean(np.array(vals)**2))) if vals else np.nan

bases = {cid: solve_nl(c, G58, record_all=True) for cid, c in sorted(pol23.items())}
bases_sc = {cid: solve_nl(c, G58, record_all=True) for cid, c in sorted(scR1b.items())}

# 2a. FD vs Tangent verification & exact Green's superposition (c007, R1a)
c007 = pol23["007"]; Vb0, Vbg0, Vbm0 = bases["007"]
dcg_a, dcm_a = d_warp(G58["cad_g"], xs_58, "ant"), d_warp(G58["cad_m"], xs_58, "ant")
dcg_p, dcm_p = d_warp(G58["cad_g"], xs_58, "post"), d_warp(G58["cad_m"], xs_58, "post")
dtg_p, dtm_p = d_warp(G58["tll_g"], xs_58, "post"), d_warp(G58["tll_m"], xs_58, "post")
S0_p = np.vstack([d_warp(G58["V0"][0], xs_58, "post"), np.zeros((3,58))])
S0_a = np.vstack([d_warp(G58["V0"][0], xs_58, "ant"),  np.zeros((3,58))])
dbcd_fix = d_warp(G58["bcd"], xs_58, "ant")
dbcd_wu  = d_warp(G58["bcd"], xs_58, "ant", alpha=2.5)
S_tan_R1a = solve_tan(c007, G58, Vbg0, Vbm0, M_full, S0_p, dbcd_fix, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:,-1]
S_sum_R1a = (solve_tan(c007, G58, Vbg0, Vbm0, M_full, Z0, dbcd=dbcd_fix)[:,-1]
             + solve_tan(c007, G58, Vbg0, Vbm0, M_full, Z0, dcad_g=dcg_a, dcad_m=dcm_a)[:,-1]
             + solve_tan(c007, G58, Vbg0, Vbm0, M_full, Z0, dtll_g=dtg_p, dtll_m=dtm_p)[:,-1]
             + solve_tan(c007, G58, Vbg0, Vbm0, M_full, S0_p)[:,-1]
             + solve_tan(c007, G58, Vbg0, Vbm0, M_full, Z0, d_diff=-2.0)[:,-1])
superpos_err = float(np.max(np.abs(S_tan_R1a - S_sum_R1a)))
fd_vs_tan = {}
for eps in [1e-2, 1e-3, 1e-4]:
    Vp_m = []
    for sgn in [+1, -1]:
        r = np.exp(sgn*eps)
        V0w = G58["V0"].copy(); V0w[0] = warp_1d(G58["V0"][0], xs_58, r, "post")
        bw = warp_1d(G58["bcd"], xs_58, r, "ant")
        cgw = np.array([warp_1d(G58["cad_g"][k], xs_58, r, "ant") for k in range(G58["n_steps"]+1)])
        cmw = np.array([warp_1d(G58["cad_m"][k], xs_58, r, "ant") for k in range(G58["n_steps"])])
        tgw = np.array([warp_1d(G58["tll_g"][k], xs_58, r, "post") for k in range(G58["n_steps"]+1)])
        tmw = np.array([warp_1d(G58["tll_m"][k], xs_58, r, "post") for k in range(G58["n_steps"])])
        Vp_m.append(solve_nl(c007, G58, M_full, r**(-2.0), V0w, bw, cgw, cmw, tgw, tmw)[:,-1])
    S_fd = (Vp_m[0] - Vp_m[1]) / (2*eps)
    fd_vs_tan[str(eps)] = float(np.linalg.norm(S_fd - S_tan_R1a) / np.linalg.norm(S_tan_R1a))

# 2b. All 8 maternal regimes on POL23
regime_specs = {
    "R1a_phys_fixedA": (dbcd_fix, dcg_a, dcm_a, dtg_p, dtm_p, S0_p),
    "R1b_phys_empBcd": (dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, S0_p),
    "R1c_phys_WuA":    (dbcd_wu,  dcg_a, dcm_a, dtg_p, dtm_p, S0_p),
    "R2_pole_anchored":(dbcd_fix, dcg_p, dcm_p, dtg_p, dtm_p, S0_p),
    "R3a_BcdOnly_fixA":(dbcd_fix, None,  None,  None,  None,  Z0),
    "R3b_BcdOnly_emp": (dbcd_emp, None,  None,  None,  None,  Z0),
    "R3c_BcdOnly_WuA": (dbcd_wu,  None,  None,  None,  None,  Z0),
    "R4_all_ant":      (dbcd_fix, dcg_a, dcm_a, d_warp(G58["tll_g"],xs_58,"ant"), d_warp(G58["tll_m"],xs_58,"ant"), S0_a),
}
pol23_8regimes = {}
for rname, (db, dcg, dcm, dtg, dtm, s0r) in regime_specs.items():
    rf, rnc, bf, bnc, canc_f, canc_nc, canc_du, att_pc = [], [], [], [], [], [], [], []
    nrms = lambda a: float(np.sqrt(np.mean(a**2)))
    for cid, c in sorted(pol23.items()):
        Vb, Vbg, Vbm = bases[cid]
        R_, T_, mb_, Ec_, Et_, h_, D_, lam_ = gp(c)
        Sf = solve_tan(c, G58, Vbg, Vbm, M_full, s0r, db, dcg, dcm, dtg, dtm, -2.0)[:,-1]
        Snc = solve_tan(c, G58, Vbg, Vbm, M_diag, s0r, db, dcg, dcm, dtg, dtm, -2.0)[:,-1]
        n_f = nrms(Sf); n_nc = nrms(Snc)
        rf.append(n_f); rnc.append(n_nc); bf.append(bdry_tan_rms(Vb[:,-1], Sf, xs_58)); bnc.append(bdry_tan_rms(Vb[:,-1], Snc, xs_58))
        att_pc.append(100.0*(1.0 - n_f/n_nc))
        # Full-network (M_full, cross-reg active, diffusion omitted) channel cancellation:
        sb = nrms(solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=db)[:,-1])
        sc = nrms(solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dcad_g=dcg, dcad_m=dcm)[:,-1]) if dcg is not None else 0.0
        st = nrms(solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dtll_g=dtg, dtll_m=dtm)[:,-1]) if dtg is not None else 0.0
        sm = nrms(solve_tan(c, G58, Vbg, Vbm, M_full, s0r)[:,-1]) if np.any(s0r) else 0.0
        s_mat = nrms(solve_tan(c, G58, Vbg, Vbm, M_full, s0r, db, dcg, dcm, dtg, dtm, 0.0)[:,-1])
        denom = sb + sc + st + sm
        canc_f.append(100.0*(1.0 - s_mat/denom) if denom > 0 else 0.0)
        # Purely maternal cross-regulation-clamped (M_diag) channel cancellation:
        sbn = nrms(solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dbcd=db)[:,-1])
        scn = nrms(solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dcad_g=dcg, dcad_m=dcm)[:,-1]) if dcg is not None else 0.0
        stn = nrms(solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dtll_g=dtg, dtll_m=dtm)[:,-1]) if dtg is not None else 0.0
        smn = nrms(solve_tan(c, G58, Vbg, Vbm, M_diag, s0r)[:,-1]) if np.any(s0r) else 0.0
        s_mat_n = nrms(solve_tan(c, G58, Vbg, Vbm, M_diag, s0r, db, dcg, dcm, dtg, dtm, 0.0)[:,-1])
        denom_n = sbn + scn + stn + smn
        canc_nc.append(100.0*(1.0 - s_mat_n/denom_n) if denom_n > 0 else 0.0)
        # Pre-network linear input forcing du (Bcd, Cad, Tll; no mHb IC):
        ns1 = Vbg.shape[0]
        ub = np.broadcast_to(mb_[None,:,None]*db[None,None,:], (ns1,4,58))
        uc = Ec_[None,:,None]*dcg[:,None,:] if dcg is not None else np.zeros_like(ub)
        ut = Et_[None,:,None]*dtg[:,None,:] if dtg is not None else np.zeros_like(ub)
        du_den = nrms(ub) + (nrms(uc) if dcg is not None else 0.0) + (nrms(ut) if dtg is not None else 0.0)
        canc_du.append(100.0*(1.0 - nrms(ub+uc+ut)/du_den) if du_den > 0 else 0.0)
    pol23_8regimes[rname] = dict(
        rms_s_full=round(float(np.median(rf)), 1), rms_s_nocross=round(float(np.median(rnc)), 1),
        rms_S_full=round(float(np.median(bf)), 3), rms_S_nocross=round(float(np.median(bnc)), 3),
        mat_cancel_du_pct=round(float(np.median(canc_du)), 1),
        mat_cancel_nocross_pct=round(float(np.median(canc_nc)), 1),
        mat_cancel_fullnet_pct=round(float(np.median(canc_f)), 1),
        cross_atten_ratio_of_meds_pct=round(100.0*(1.0 - float(np.median(rf))/float(np.median(rnc))), 1),
        cross_atten_med_per_circuit_pct=round(float(np.median(att_pc)), 1),
    )

# 2c. 16-edge attribution on POL23 and Scaled_R1b (R1b)
gnames = ["Hb", "Kr", "Gt", "Kni"]
edge_attr = {}
for flbl, fam, fbases in [("POL23", pol23, bases), ("Scaled_R1b", scR1b, bases_sc)]:
    ea = {}
    for a in range(4):
        for b in range(4):
            Me = M_full.copy(); Me[a, b] = 0.0
            dpct = []
            for cid, c in sorted(fam.items()):
                Vb, Vbg, Vbm = fbases[cid]
                Sf = solve_tan(c, G58, Vbg, Vbm, M_full, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:,-1]
                Se = solve_tan(c, G58, Vbg, Vbm, Me,     S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:,-1]
                dpct.append(100.0*(np.sqrt(np.mean(Se**2))/np.sqrt(np.mean(Sf**2)) - 1.0))
            ea[f"{gnames[a]}<-{gnames[b]}"] = round(float(np.median(dpct)), 1)
    edge_attr[flbl] = ea

# 2d. Jacobian J(T8) spectral/Rayleigh summary across all 23 circuits + Adjoint projection
ray_sc, ray_sh, ev_max, ev_med, n_amp_list, r2_u5_list, r2_u10_list = [], [], [], [], [], [], []
for cid, c in sorted(pol23.items()):
    Vb, Vbg, Vbm = bases[cid]; Vt8 = Vb[:,-1]
    R, T, mb, Ec, Et, h, D, lam = gp(c)
    u = T @ Vt8 + mb[:,None]*G58["bcd"][None,:] + Ec[:,None]*G58["cad_g"][-1][None,:] + Et[:,None]*G58["tll_g"][-1][None,:] + h[:,None]
    dg = 0.5/((u*u+1.0)**1.5)
    J = np.zeros((232, 232))
    for i in range(58):
        for a in range(4):
            row = a*58+i
            for b in range(4): J[row, b*58+i] += R[a]*dg[a,i]*T[a,b]
            J[row, row] -= lam[a]
            if i == 0: J[row, row] -= D[a]; J[row, row+1] += D[a]
            elif i == 57: J[row, row] -= D[a]; J[row, row-1] += D[a]
            else: J[row, row] -= 2*D[a]; J[row, row-1] += D[a]; J[row, row+1] += D[a]
    ev = np.sort(np.linalg.eigvals(J).real)[::-1]
    ev_max.append(float(ev[0])); ev_med.append(float(np.median(ev)))
    dV = np.gradient(Vt8, xs_58, axis=1)
    psc = (xs_58[None,:]*dV).ravel(); psc /= np.linalg.norm(psc)
    psh = dV.ravel(); psh /= np.linalg.norm(psh)
    ray_sc.append(float(psc @ J @ psc)); ray_sh.append(float(psh @ J @ psh))
    Phi = np.empty((232, 232))
    lib.compute_propagator(58, G58["n_steps"], G58["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(Vbg), dp(Vbm), dp(G58["bcd"]), dp(G58["cad_g"]), dp(G58["cad_m"]), dp(G58["tll_g"]), dp(G58["tll_m"]), dp(Phi))
    Uc, svc, _ = np.linalg.svd(Phi.T)
    n_amp_list.append(int(np.sum(svc > 1.0)))
    r2_u5_list.append(float(np.sum((psc @ Uc[:,:5])**2)))
    r2_u10_list.append(float(np.sum((psc @ Uc[:,:10])**2)))
    if cid == "007": U0 = Uc
jac_summary = dict(ev_max_med=round(float(np.median(ev_max)), 5), ev_med_med=round(float(np.median(ev_med)), 4),
                   ray_scale_med=round(float(np.median(ray_sc)), 6), tau_scale_min=round(float(-1.0/np.median(ray_sc)), 1),
                   ray_shift_med=round(float(np.median(ray_sh)), 6), tau_shift_min=round(float(-1.0/np.median(ray_sh)), 1),
                   n_amp_sv_med=int(np.median(n_amp_list)), R2_scale_U5_med=round(float(np.median(r2_u5_list)), 3),
                   R2_scale_U10_med=round(float(np.median(r2_u10_list)), 3))
Stot0 = solve_tan(c007, G58, Vbg0, Vbm0, M_full, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:,-1].ravel()
adj_proj = dict(U1_pct=round(100*float((Stot0 @ U0[:,0])**2/np.dot(Stot0,Stot0)), 1),
                U1_to_U5_pct=round(100*float(np.sum((Stot0 @ U0[:,:5])**2)/np.dot(Stot0,Stot0)), 1),
                U1_to_U8_pct=round(100*float(np.sum((Stot0 @ U0[:,:8])**2)/np.dot(Stot0,Stot0)), 1))

# 2e. Route 1 lower bound & Route 2 early shutoff (t_cut)
r1_emp, r1_emp_S, r1_free, r1_free_S = [], [], [], []
for cid, c in sorted(pol23.items()):
    Vb, Vbg, Vbm = bases[cid]
    sbe = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=dbcd_emp)[:,-1]
    sbf = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=dbcd_fix)[:,-1]
    sba = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=G58["bcd"])[:,-1]
    sca = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dcad_g=dcg_a, dcad_m=dcm_a)[:,-1]
    scp = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dcad_g=dcg_p, dcad_m=dcm_p)[:,-1]
    stp = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dtll_g=dtg_p, dtll_m=dtm_p)[:,-1]
    smp = solve_tan(c, G58, Vbg, Vbm, M_full, S0_p)[:,-1]
    sdf = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, d_diff=-2.0)[:,-1]
    A1 = np.column_stack([x.ravel() for x in [sca, scp, stp, smp]])
    w1 = np.linalg.lstsq(A1, -(sbe+sdf).ravel(), rcond=None)[0]
    S1 = (sbe+sdf) + (A1 @ w1).reshape(4,58)
    r1_emp.append(float(np.sqrt(np.mean(S1**2)))); r1_emp_S.append(bdry_tan_rms(Vb[:,-1], S1, xs_58))
    A2 = np.column_stack([x.ravel() for x in [sba, sca, scp, stp, smp]])
    w2 = np.linalg.lstsq(A2, -(sbf+sdf).ravel(), rcond=None)[0]
    S2 = (sbf+sdf) + (A2 @ w2).reshape(4,58)
    r1_free.append(float(np.sqrt(np.mean(S2**2)))); r1_free_S.append(bdry_tan_rms(Vb[:,-1], S2, xs_58))

t_g = np.linspace(0, 46.875, G58["n_steps"]+1); t_m = t_g[:-1]+0.5*G58["dt"]
route2_shutoff = {}
for tc in [0.0, 5.0, 10.0, 15.0, 25.0, 46.875]:
    # Time-gated maternal forcing (note: integrate_tangent takes static dbcd, so emulate gated dbcd via
    # integrating up to t_cut with forcing then continuing with zero forcing, or exact RK4 split)
    # Exact split at step k_cut:
    k_cut = int(round(tc / G58["dt"])); ns = G58["n_steps"]
    rf_t, rnc_t, bf_t = [], [], []
    for cid, c in sorted(pol23.items()):
        Vb, Vbg, Vbm = bases[cid]
        R, T, mb, Ec, Et, h, D, lam = gp(c)
        for tag, Mm, bucket in [("f", M_full, rf_t), ("nc", M_diag, rnc_t)]:
            if k_cut == 0:
                S_mid = S0_p.copy()
            else:
                ss1 = np.array([k_cut], np.int32); out1 = np.empty((1, 4, 58))
                lib.integrate_tangent(58, k_cut, G58["dt"], 1.0, -2.0, dp(R), dp(T), dp(Mm), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
                    dp(S0_p), dp(Vbg[:k_cut+1]), dp(Vbm[:k_cut]), dp(G58["bcd"]), dp(G58["cad_g"][:k_cut+1]), dp(G58["cad_m"][:k_cut]),
                    dp(G58["tll_g"][:k_cut+1]), dp(G58["tll_m"][:k_cut]), dp(dbcd_emp), dp(dcg_a[:k_cut+1]), dp(dcm_a[:k_cut]),
                    dp(dtg_p[:k_cut+1]), dp(dtm_p[:k_cut]), 1, ss1.ctypes.data_as(c_ip), dp(out1))
                S_mid = out1[0]
            if k_cut == ns:
                Sf = S_mid
            else:
                rem = ns - k_cut; ss2 = np.array([rem], np.int32); out2 = np.empty((1, 4, 58))
                lib.integrate_tangent(58, rem, G58["dt"], 1.0, -2.0, dp(R), dp(T), dp(Mm), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
                    dp(S_mid), dp(Vbg[k_cut:]), dp(Vbm[k_cut:]), dp(G58["bcd"]), dp(G58["cad_g"][k_cut:]), dp(G58["cad_m"][k_cut:]),
                    dp(G58["tll_g"][k_cut:]), dp(G58["tll_m"][k_cut:]), NULL_DP, NULL_DP, NULL_DP, NULL_DP, NULL_DP,
                    1, ss2.ctypes.data_as(c_ip), dp(out2))
                Sf = out2[0]
            bucket.append(float(np.sqrt(np.mean(Sf**2))))
            if tag == "f": bf_t.append(bdry_tan_rms(Vb[:,-1], Sf, xs_58))
    route2_shutoff[str(tc)] = dict(rms_s_full=round(float(np.median(rf_t)), 1), rms_s_nocross=round(float(np.median(rnc_t)), 1),
                                   rms_S_full=round(float(np.median(bf_t)), 3))

# 2f. Feedforward nulls (WT RMS & stochastic N=582 Raw/Copula WBC) + chunked MC engine
L_mean = float(L_bcd.mean()); ratios_582 = L_bcd / L_mean

# Smooth homoscedastic generative Bcd model (empirical mean + L-tangent + residual covariance; zero duplication)
mu_b0 = bcd_emp_fly.mean(0)
resid_b = bcd_emp_fly - (mu_b0[None, :] + np.outer(dlnL_b, dbcd_emp))
cov_b = (resid_b.T @ resid_b) / (len(L_bcd) - 1)
eig_vb, eig_ub = np.linalg.eigh(cov_b); eig_vb = np.maximum(eig_vb, 0.0)
L_chol_b = eig_ub @ np.diag(np.sqrt(eig_vb))

def draw_fresh_bcd(N_sim, seed=5000):
    rng = np.random.default_rng(seed)
    L_draw = np.clip(rng.normal(L_mean, L_bcd.std(ddof=1), size=N_sim), L_bcd.min(), L_bcd.max())
    dln = (L_draw - L_mean) / L_mean
    B = np.maximum(0.0, mu_b0[None, :] + np.outer(dln, dbcd_emp) + rng.standard_normal((N_sim, 58)) @ L_chol_b.T)
    return L_draw, B

def sim_stoch_metrics(c, M_mask, joint_mat, N_sim=582, seed=42, sigma_int=2.5,
                      L_override=None, bcd_override=None, with_marg_corr=False, chunk=500):
    Vb, Vbg, Vbm = solve_nl(c, G58, record_all=True)
    R, T, mb, Ec, Et, h, D, lam = gp(c); ns = G58["n_steps"]
    if L_override is not None and bcd_override is not None:
        L_sub = L_override; bcd_all = np.ascontiguousarray(bcd_override, np.float64); N_sim = len(L_sub)
    else:
        rng = np.random.default_rng(seed)
        idx = np.arange(len(L_bcd)) if N_sim == len(L_bcd) else rng.integers(0, len(L_bcd), size=N_sim)
        L_sub = L_bcd[idx]; bcd_all = np.ascontiguousarray(bcd_emp_fly[idx], np.float64)
    out = np.empty((N_sim, 4, 58))
    vr_g = NULL_DP if np.all(M_mask == 1.0) else dp(Vbg); vr_m = NULL_DP if np.all(M_mask == 1.0) else dp(Vbm)
    step_c = N_sim if N_sim <= 600 else chunk
    for s0 in range(0, N_sim, step_c):
        s1 = min(N_sim, s0 + step_c); nc = s1 - s0
        rr = L_sub[s0:s1] / L_mean
        V0_ens = np.repeat(G58["V0"][None,:,:], nc, 0)
        cg_ens = np.repeat(G58["cad_g"][None,:,:], nc, 0); cm_ens = np.repeat(G58["cad_m"][None,:,:], nc, 0)
        tg_ens = np.repeat(G58["tll_g"][None,:,:], nc, 0); tm_ens = np.repeat(G58["tll_m"][None,:,:], nc, 0)
        if joint_mat:
            for e in range(nc):
                r = rr[e]
                xq_p = np.clip(1.0 - (1.0 - xs_58) * r, xs_58[0], xs_58[-1])
                V0_ens[e, 0] = np.interp(xq_p, xs_58, G58["V0"][0])
                xq_a = np.clip(xs_58 * r, xs_58[0], xs_58[-1])
                ia = np.clip(np.searchsorted(xs_58, xq_a) - 1, 0, 56); wa = (xq_a - xs_58[ia]) / (xs_58[ia+1] - xs_58[ia])
                cg_ens[e] = (1-wa)[None,:]*G58["cad_g"][:,ia] + wa[None,:]*G58["cad_g"][:,ia+1]
                cm_ens[e] = (1-wa)[None,:]*G58["cad_m"][:,ia] + wa[None,:]*G58["cad_m"][:,ia+1]
                ip = np.clip(np.searchsorted(xs_58, xq_p) - 1, 0, 56); wp = (xq_p - xs_58[ip]) / (xs_58[ip+1] - xs_58[ip])
                tg_ens[e] = (1-wp)[None,:]*G58["tll_g"][:,ip] + wp[None,:]*G58["tll_g"][:,ip+1]
                tm_ens[e] = (1-wp)[None,:]*G58["tll_m"][:,ip] + wp[None,:]*G58["tll_m"][:,ip+1]
        ds_ens = np.ascontiguousarray(rr**(-2.0), np.float64); out_c = np.empty((nc, 4, 58))
        c_seed = seed if s0 == 0 else (seed + 100003 * s0)
        lib.simulate_ensemble(nc, 58, ns, G58["dt"], dp(R), dp(T), dp(M_mask), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
            dp(ds_ens), dp(V0_ens), dp(np.ascontiguousarray(bcd_all[s0:s1], np.float64)), dp(cg_ens), dp(cm_ens), dp(tg_ens), dp(tm_ens),
            vr_g, vr_m, sigma_int, ctypes.c_ulonglong(c_seed), dp(out_c))
        out[s0:s1] = out_c
    Xn = out.transpose(0, 2, 1).copy()
    for g in range(4):
        m = Xn[:,:,g].mean(0); sp = max(m.max()-m.min(), 1e-6); Xn[:,:,g] = (Xn[:,:,g]-m.min())/sp
    raw = wbc_decomp(Xn, L_sub, 5, copula=False)
    cop = wbc_decomp(Xn, L_sub, 5, copula=True, with_marg_corr=with_marg_corr)
    trC = float(np.mean(np.sum(np.var(Xn, axis=0), axis=1)))
    dl = (L_sub - L_sub.mean()) / L_sub.mean()
    Ss, sds = [], []
    for _, gi, x0, x1, dr in B_SPECS:
        xb = np.array([ext_bdry(out[e,gi], xs_58, x0, x1, dr) for e in range(N_sim)])
        v = np.isfinite(xb)
        if v.sum() > N_sim // 2:
            Ss.append(float(np.dot(dl[v], xb[v]-xb[v].mean())/np.dot(dl[v], dl[v])))
            sds.append(float(xb[v].std()))
    return dict(raw=raw, cop=cop, tr_C=round(trC, 5), rms_S=round(float(np.sqrt(np.mean(np.array(Ss)**2))), 4),
                bdry_SD_pct=round(100.0*float(np.mean(sds)), 3))

ff_results = {}
for fnm, fc in [("FF_no_gap_T0", ff_T0), ("FF_self_only_Tdiag", ff_Td)]:
    Vff = solve_nl(fc, G58)
    wt_rms = float(np.sqrt(np.mean((Vff - A_fly[:4])**2)))
    ff_results[fnm] = dict(wt_rms=round(wt_rms, 2),
                           BcdOnly=sim_stoch_metrics(fc, M_full, False, 582, 42, 2.5),
                           JointMat=sim_stoch_metrics(fc, M_full, True, 582, 42, 2.5))

# 2g. Scaled_R1b 5-circuit family stochastic 2x2 factorial + MC convergence on ScR1b_007
sc5_fac = {}
for tag, jm, Mm in [("BcdOnly_NoCross", False, M_diag), ("BcdOnly_FullCross", False, M_full),
                    ("JointMat_NoCross", True, M_diag), ("JointMat_FullCross", True, M_full)]:
    ms = [sim_stoch_metrics(c, Mm, jm, 582, 8000, 2.5) for cid, c in sorted(scR1b.items())]
    sc5_fac[tag] = dict(
        cop_tot_med=round(float(np.median([x["cop"]["tot"] for x in ms])), 4),
        cop_mean_med=round(float(np.median([x["cop"]["mean"] for x in ms])), 4),
        cop_var_med=round(float(np.median([x["cop"]["var"] for x in ms])), 4),
        raw_tot_med=round(float(np.median([x["raw"]["tot"] for x in ms])), 4),
        raw_mean_med=round(float(np.median([x["raw"]["mean"] for x in ms])), 4),
        raw_var_med=round(float(np.median([x["raw"]["var"] for x in ms])), 4),
        tr_C_med=round(float(np.median([x["tr_C"] for x in ms])), 4),
        rms_S_med=round(float(np.median([x["rms_S"] for x in ms])), 4),
        bdry_SD_pct_med=round(float(np.median([x["bdry_SD_pct"] for x in ms])), 3),
    )

mc_conv = {}
for N_sim in [582, 2000, 5000]:
    mc_conv[str(N_sim)] = {
        "JointMat_NoCross":  sim_stoch_metrics(scR1b["007"], M_diag, True, N_sim, 100+N_sim, 2.5, with_marg_corr=True),
        "JointMat_FullCross": sim_stoch_metrics(scR1b["007"], M_full, True, N_sim, 100+N_sim, 2.5, with_marg_corr=True),
    }

# Multi-seed exact N=582 empirical Bcd on ScR1b_007 (5 independent intrinsic-noise seeds, all 4 cells)
mc_multiseed_582 = {}
for tag, jm, Mm in [("BcdOnly_NoCross", False, M_diag), ("JointMat_NoCross", True, M_diag),
                    ("BcdOnly_FullCross", False, M_full), ("JointMat_FullCross", True, M_full)]:
    runs = [sim_stoch_metrics(scR1b["007"], Mm, jm, 582, 1000 + sd, 2.5, with_marg_corr=True) for sd in range(5)]
    mc_multiseed_582[tag] = dict(
        n_seeds=5,
        cop_mean_avg=round(float(np.mean([r["cop"]["mean"] for r in runs])), 4),
        cop_mean_sd=round(float(np.std([r["cop"]["mean"] for r in runs], ddof=1)), 4),
        cop_var_avg=round(float(np.mean([r["cop"]["var"] for r in runs])), 4),
        cop_var_sd=round(float(np.std([r["cop"]["var"] for r in runs], ddof=1)), 4),
        cop_var_min=round(float(min(r["cop"]["var"] for r in runs)), 4),
        cop_var_max=round(float(max(r["cop"]["var"] for r in runs)), 4),
        tr_C_avg=round(float(np.mean([r["tr_C"] for r in runs])), 4),
        bdry_SD_pct_avg=round(float(np.mean([r["bdry_SD_pct"] for r in runs])), 3),
    )

# Fresh non-duplicated homoscedastic Bcd convergence on ScR1b_007 (N=582, 2000, 5000, all 4 cells)
mc_fresh_007 = {}
fresh_N2000_007 = {}
for N_sim in [582, 2000, 5000]:
    Ls_f, Bs_f = draw_fresh_bcd(N_sim, seed=5000 + N_sim)
    inp_cop = wbc_decomp(Bs_f[:, :, None], Ls_f, 5, copula=True)
    rec_n = {"input_bcd_cop": inp_cop}
    for tag, jm, Mm in [("BcdOnly_NoCross", False, M_diag), ("JointMat_NoCross", True, M_diag),
                        ("BcdOnly_FullCross", False, M_full), ("JointMat_FullCross", True, M_full)]:
        rec_n[tag] = sim_stoch_metrics(scR1b["007"], Mm, jm, N_sim, 6000 + N_sim, 2.5,
                                       L_override=Ls_f, bcd_override=Bs_f, with_marg_corr=True)
    mc_fresh_007[str(N_sim)] = rec_n
    if N_sim == 2000:
        fresh_N2000_007 = (Ls_f, Bs_f, rec_n)

# Fresh non-duplicated Bcd across all 5 Scaled_R1b circuits at N=2000 (all 4 cells; reuses 007)
Ls2, Bs2, rec007_2 = fresh_N2000_007
mc_fresh_5circ_N2000 = {}
for tag, jm, Mm in [("BcdOnly_NoCross", False, M_diag), ("JointMat_NoCross", True, M_diag),
                    ("BcdOnly_FullCross", False, M_full), ("JointMat_FullCross", True, M_full)]:
    per_c = {}
    for cid, c in sorted(scR1b.items()):
        if cid == "007":
            per_c[cid] = rec007_2[tag]
        else:
            per_c[cid] = sim_stoch_metrics(c, Mm, jm, 2000, 6000 + 2000, 2.5,
                                           L_override=Ls2, bcd_override=Bs2, with_marg_corr=True)
    mc_fresh_5circ_N2000[tag] = dict(
        cop_mean_med=round(float(np.median([v["cop"]["mean"] for v in per_c.values()])), 4),
        cop_var_med=round(float(np.median([v["cop"]["var"] for v in per_c.values()])), 4),
        cop_var_marg_med=round(float(np.median([v["cop"]["var_marg"] for v in per_c.values()])), 4),
        cop_var_corr_med=round(float(np.median([v["cop"]["var_corr"] for v in per_c.values()])), 4),
        cop_var_per_circuit={cid: round(v["cop"]["var"], 4) for cid, v in per_c.items()},
        tr_C_med=round(float(np.median([v["tr_C"] for v in per_c.values()])), 4),
        rms_S_med=round(float(np.median([v["rms_S"] for v in per_c.values()])), 4),
        bdry_SD_pct_med=round(float(np.median([v["bdry_SD_pct"] for v in per_c.values()])), 3),
    )

# 2h. Wu (2015) +20% large-embryo test on POL23 and Scaled_R1b
def wu_test(fam, fbases):
    ratio = 1.20; dln = np.log(ratio)
    out_w = {}
    for mode_lbl, jm, Mm in [("Wu_BcdOnly_Full", False, M_full), ("Wu_BcdOnly_NoCross", False, M_diag),
                             ("PhysJoint_20pct_Full", True, M_full), ("PhysJoint_20pct_NoCross", True, M_diag)]:
        kr_drop, kni_waves, rms_S_list = [], [], []
        for cid, c in sorted(fam.items()):
            Vb, Vbg, Vbm = fbases[cid]
            V0w = G58["V0"].copy(); bw = warp_1d(G58["bcd"], xs_58, ratio, "ant", alpha=2.5 if not jm else 0.0)
            if not jm:
                cgw, cmw, tgw, tmw = G58["cad_g"], G58["cad_m"], G58["tll_g"], G58["tll_m"]
            else:
                V0w[0] = warp_1d(G58["V0"][0], xs_58, ratio, "post")
                cgw = np.array([warp_1d(G58["cad_g"][k], xs_58, ratio, "ant") for k in range(G58["n_steps"]+1)])
                cmw = np.array([warp_1d(G58["cad_m"][k], xs_58, ratio, "ant") for k in range(G58["n_steps"])])
                tgw = np.array([warp_1d(G58["tll_g"][k], xs_58, ratio, "post") for k in range(G58["n_steps"]+1)])
                tmw = np.array([warp_1d(G58["tll_m"][k], xs_58, ratio, "post") for k in range(G58["n_steps"])])
            Vr_g = None if np.all(Mm==1.0) else Vbg; Vr_m = None if np.all(Mm==1.0) else Vbm
            Vw = solve_nl(c, G58, Mm, ratio**(-2.0), V0w, bw, cgw, cmw, tgw, tmw, Vr_g, Vr_m)
            kr_drop.append(100.0*(Vw[1,-1].max() - Vb[1,-1].max())/Vb[1,-1].max())
            kw = []
            for ti in range(1, 9):
                x0 = find_b(Vb[3,ti]/max(Vb[3,ti].max(),1e-6), xs_58, 0.60, 0.78, "down")
                x1 = find_b(Vw[3,ti]/max(Vw[3,ti].max(),1e-6), xs_58, 0.60, 0.78, "down")
                kw.append((x1-x0)/dln if np.isfinite(x0) and np.isfinite(x1) else np.nan)
            kni_waves.append(kw)
            Ss = []
            for _, gi, a0, a1, dr in B_SPECS:
                x0 = ext_bdry(Vb[gi,-1], xs_58, a0, a1, dr)
                x1 = ext_bdry(Vw[gi,-1], xs_58, a0, a1, dr)
                if np.isfinite(x0) and np.isfinite(x1): Ss.append((x1-x0)/dln)
            rms_S_list.append(float(np.sqrt(np.mean(np.array(Ss)**2))))
        out_w[mode_lbl] = dict(kr_peak_change_pct=round(float(np.median(kr_drop)), 2),
                               rms_S_T8=round(float(np.median(rms_S_list)), 4),
                               kni_post_S_T1_T8=[round(float(np.nanmedian([w[i] for w in kni_waves])), 4) for i in range(8)])
    return out_w

wu_res = dict(POL23=wu_test(pol23, bases), Scaled_R1b=wu_test(scR1b, bases_sc))

# 2i. Domain boundary check [29-98%] vs [35-92%]
xs_70 = np.linspace(0.29, 0.98, 70)
A70 = np.empty((7, 9, 70))
for g in range(7):
    for ti in range(9):
        A70[g,ti] = 351.0*np.exp(-xs_70/0.1651) if g==4 else np.interp(xs_70, xs_58, A_fly[g,ti])
G70 = build_grid(A70, xs_70)
V70, V70g, V70m = solve_nl(c007, G70, record_all=True)
S58 = solve_tan(c007, G58, Vbg0, Vbm0, M_full, S0_p, dbcd_fix, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)
S70 = solve_tan(c007, G70, V70g, V70m, M_full, np.vstack([d_warp(G70["V0"][0],xs_70,"post"), np.zeros((3,70))]),
                d_warp(G70["bcd"],xs_70,"ant"), d_warp(G70["cad_g"],xs_70,"ant"), d_warp(G70["cad_m"],xs_70,"ant"),
                d_warp(G70["tll_g"],xs_70,"post"), d_warp(G70["tll_m"],xs_70,"post"), -2.0)
dom_rel_pct = float(100.0 * np.sqrt(np.mean((S58[:,-1,7:52]-S70[:,-1,13:58])**2)) / np.sqrt(np.mean(S58[:,-1,7:52]**2)))
dom_rms_dV  = float(np.sqrt(np.mean((Vb0[:,-1,7:52]-V70[:,-1,13:58])**2)))

# 2j. Petkova (2019) mutant-only (genotype==2) comparison with WT (genotype==1) reported separately
pet_corrs = {}
cad_u_g = np.repeat(np.max(G58["cad_g"],1,keepdims=True), 58, 1)
cad_u_m = np.repeat(np.max(G58["cad_m"],1,keepdims=True), 58, 1)
mhb_u = np.full(58, G58["V0"][0,0])
PAT_MUTS = ["etsl", "osk", "bcdE1", "bcd_tsl", "bcd_osk", "bcd_only"]
ALL_MUTS = PAT_MUTS + ["bcd_nos_tsl"]

def run_pet_mutant(fam, mn, bcd_only_mode="germline_half_wt", zero_zyg_ic=False):
    Vs = []
    for cid, c in sorted(fam.items()):
        V0m = G58["V0"].copy(); bm = G58["bcd"].copy(); cgm = G58["cad_g"].copy(); cmm = G58["cad_m"].copy(); tgm = G58["tll_g"].copy(); tmm = G58["tll_m"].copy()
        if zero_zyg_ic and mn != "wt":
            V0m[1:] = 0.0
        if mn == "etsl":
            tgm[:] = 0; tmm[:] = 0
        elif mn == "osk":
            V0m[0] = mhb_u
        elif mn == "bcdE1":
            bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] *= 0.5
        elif mn == "bcd_tsl":
            bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; tgm[:] = 0; tmm[:] = 0; V0m[0] *= 0.5
        elif mn == "bcd_osk":
            bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] = mhb_u * 0.5
        elif mn == "bcd_only":
            tgm[:] = 0; tmm[:] = 0
            if bcd_only_mode == "germline_half_wt":
                V0m[0] *= 0.5
            elif bcd_only_mode == "orig_mhb_u":
                V0m[0] = mhb_u
            elif bcd_only_mode == "zero_hb":
                V0m[0] = 0.0
        elif mn == "bcd_nos_tsl":
            bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; tgm[:] = 0; tmm[:] = 0; V0m[0] = mhb_u * 0.5
        Vs.append(solve_nl(c, dict(G58, V0=V0m, bcd=bm, cad_g=cgm, cad_m=cmm, tll_g=tgm, tll_m=tmm))[:,-1])
    return np.median(Vs, 0)

def score_against_emp(emp_norm, pred_norm):
    rs = [round(float(np.corrcoef(emp_norm[g], pred_norm[g])[0,1]), 3) if (np.std(pred_norm[g]) > 1e-6 and np.std(emp_norm[g]) > 1e-6) else None for g in range(4)]
    rmses = [round(float(np.sqrt(np.mean((emp_norm[g] - pred_norm[g])**2))), 3) for g in range(4)]
    valid_r = [r for r in rs if r is not None]
    expr_r = [rs[g] for g in range(4) if rs[g] is not None and float(np.std(emp_norm[g])) > 0.03]
    return dict(
        r=rs,
        mean_r=round(float(np.mean(valid_r)), 3) if valid_r else None,
        mean_r_expressed=round(float(np.mean(expr_r)), 3) if expr_r else None,
        rmse=rmses,
        mean_rmse=round(float(np.mean(rmses)), 3),
        emp_norm_max=[round(float(emp_norm[g].max()), 3) for g in range(4)],
        pred_norm_max=[round(float(pred_norm[g].max()), 3) for g in range(4)],
    )

for fam_lbl, fam in [("POL23", pol23), ("Scaled_R1b", scR1b)]:
    Vw = run_pet_mutant(fam, "wt")
    wmin = Vw.min(axis=1, keepdims=True); wmax = Vw.max(axis=1, keepdims=True)
    norm_pred = lambda V: (V - wmin) / (wmax - wmin)
    Vw_n = norm_pred(Vw)

    # Wild type reported separately (main wt + 40-44m + 7 simultaneous slide-WT cohorts)
    wt_main_s = score_against_emp(emp["pet_wt_norm"].astype(float), Vw_n)
    wt_main_s["N_wt"] = int(emp["pet_N_wt"])
    wt_40_s = score_against_emp(emp["pet_40_44_wt_norm"].astype(float), Vw_n)
    wt_40_s["N_wt_40_44"] = int(emp["pet_N_40_44_wt"])
    slide_wt = {}
    for mn in ALL_MUTS:
        sw = score_against_emp(emp[f"pet_slidewt_{mn}_norm"].astype(float), Vw_n)
        slide_wt[mn] = dict(N_wt_slide=int(emp[f"pet_N_slidewt_{mn}"]), r=sw["r"], mean_r=sw["mean_r"], mean_rmse=sw["mean_rmse"])

    # 6 patterned maternal mutants (strictly genotype == 2; germline-clone bcd_only)
    mut6, mut6_40 = {}, {}
    for mn in PAT_MUTS:
        Vm_n = norm_pred(run_pet_mutant(fam, mn, bcd_only_mode="germline_half_wt", zero_zyg_ic=False))
        s = score_against_emp(emp[f"pet_{mn}_norm"].astype(float), Vm_n)
        s["N_mut"] = int(emp[f"pet_N_{mn}"])
        s["N_wt_slide"] = int(emp[f"pet_N_slidewt_{mn}"])
        mut6[mn] = s
        s40 = score_against_emp(emp[f"pet_40_44_{mn}_norm"].astype(float), Vm_n)
        mut6_40[mn] = dict(N_mut_40_44=int(emp[f"pet_N_40_44_{mn}"]), mean_r=s40["mean_r"], mean_rmse=s40["mean_rmse"])

    # Triple-null control bcd_nos_tsl (strictly genotype == 2, empirically flat profiles)
    emp_tri = emp["pet_bcd_nos_tsl_norm"].astype(float)
    Vtri_wtIC = norm_pred(run_pet_mutant(fam, "bcd_nos_tsl", zero_zyg_ic=False))
    Vtri_zIC  = norm_pred(run_pet_mutant(fam, "bcd_nos_tsl", zero_zyg_ic=True))
    tri_res = dict(
        N_mut=int(emp["pet_N_bcd_nos_tsl"]),
        N_wt_slide=int(emp["pet_N_slidewt_bcd_nos_tsl"]),
        emp_norm_mean=[round(float(emp_tri[g].mean()), 3) for g in range(4)],
        emp_norm_std=[round(float(emp_tri[g].std()), 3) for g in range(4)],
        wt_t0_ic=dict(
            rmse=[round(float(np.sqrt(np.mean((emp_tri[g]-Vtri_wtIC[g])**2))), 3) for g in range(4)],
            mean_rmse=round(float(np.mean([np.sqrt(np.mean((emp_tri[g]-Vtri_wtIC[g])**2)) for g in range(4)])), 3),
            pred_norm_max=[round(float(Vtri_wtIC[g].max()), 3) for g in range(4)],
        ),
        zero_zyg_ic=dict(
            rmse=[round(float(np.sqrt(np.mean((emp_tri[g]-Vtri_zIC[g])**2))), 3) for g in range(4)],
            mean_rmse=round(float(np.mean([np.sqrt(np.mean((emp_tri[g]-Vtri_zIC[g])**2)) for g in range(4)])), 3),
            pred_uniform_mean=[round(float(Vtri_zIC[g].mean()), 3) for g in range(4)],
        ),
    )

    # Sensitivity checks: (a) unrevised bcd_only mhb_u rule; (b) bcd_only V0[0]=0; (c) zeroed zygotic T0 ICs across all 6 mutants
    s_orig_bo = score_against_emp(emp["pet_bcd_only_norm"].astype(float), norm_pred(run_pet_mutant(fam, "bcd_only", bcd_only_mode="orig_mhb_u")))
    s_zero_bo = score_against_emp(emp["pet_bcd_only_norm"].astype(float), norm_pred(run_pet_mutant(fam, "bcd_only", bcd_only_mode="zero_hb")))
    orig_6_r = round(float(np.mean([mut6[m]["mean_r"] for m in PAT_MUTS[:-1]] + [s_orig_bo["mean_r"]])), 3)
    orig_6_rmse = round(float(np.mean([mut6[m]["mean_rmse"] for m in PAT_MUTS[:-1]] + [s_orig_bo["mean_rmse"]])), 3)
    z_rs, z_rmses = [], []
    for mn in PAT_MUTS:
        sz = score_against_emp(emp[f"pet_{mn}_norm"].astype(float), norm_pred(run_pet_mutant(fam, mn, bcd_only_mode="zero_hb", zero_zyg_ic=True)))
        z_rs.append(sz["mean_r"]); z_rmses.append(sz["mean_rmse"])

    pet_corrs[fam_lbl] = dict(
        wt_separate=dict(main_wt=wt_main_s, main_wt_40_44=wt_40_s, slide_wt_cohorts=slide_wt),
        mutants_6_patterned=mut6,
        mutants_6_summary=dict(
            mean_r=round(float(np.mean([mut6[m]["mean_r"] for m in PAT_MUTS])), 3),
            mean_r_expressed=round(float(np.mean([mut6[m]["mean_r_expressed"] for m in PAT_MUTS])), 3),
            mean_rmse=round(float(np.mean([mut6[m]["mean_rmse"] for m in PAT_MUTS])), 3),
            mean_r_40_44=round(float(np.mean([mut6_40[m]["mean_r"] for m in PAT_MUTS])), 3),
            mean_rmse_40_44=round(float(np.mean([mut6_40[m]["mean_rmse"] for m in PAT_MUTS])), 3),
            per_mutant_40_44=mut6_40,
        ),
        triple_null_bcd_nos_tsl=tri_res,
        sensitivity_checks=dict(
            bcd_only_orig_uniform_mhb=s_orig_bo,
            mut6_with_orig_bcd_only_mean_r=orig_6_r,
            mut6_with_orig_bcd_only_mean_rmse=orig_6_rmse,
            bcd_only_zero_hb_ic=s_zero_bo,
            zero_zyg_ic_all_6mut_mean_r=round(float(np.mean(z_rs)), 3),
            zero_zyg_ic_all_6mut_mean_rmse=round(float(np.mean(z_rmses)), 3),
        ),
    )

# 2j-ii. Petkova robustness checks: T7/midpoint/T8 timepoints, per-circuit distributions (POL23, Scaled_R1b, Scaled_R3b, RAW23),
#        maternal-Hb IC fraction sweep, and embryo-level bootstrap 95% CIs (B=500)
def _sim_mut_all_t(c, mn, frac=0.5):
    V0m = G58["V0"].copy(); bm = G58["bcd"].copy(); cgm = G58["cad_g"].copy(); cmm = G58["cad_m"].copy(); tgm = G58["tll_g"].copy(); tmm = G58["tll_m"].copy()
    if mn == "etsl": tgm[:] = 0; tmm[:] = 0
    elif mn == "osk": V0m[0] = mhb_u
    elif mn == "bcdE1": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] *= frac
    elif mn == "bcd_tsl": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; tgm[:] = 0; tmm[:] = 0; V0m[0] *= frac
    elif mn == "bcd_osk": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] = mhb_u * frac
    elif mn == "bcd_only": tgm[:] = 0; tmm[:] = 0; V0m[0] *= frac
    return solve_nl(c, dict(G58, V0=V0m, bcd=bm, cad_g=cgm, cad_m=cmm, tll_g=tgm, tll_m=tmm))

def _pair_score(emp_n, pred_n):
    rs = [float(np.corrcoef(emp_n[g], pred_n[g])[0,1]) for g in range(4)]
    rm = [float(np.sqrt(np.mean((emp_n[g] - pred_n[g])**2))) for g in range(4)]
    return float(np.mean(rs)), float(np.mean(rm))

raw23 = json.load(open(os.path.join(HERE, "manu23_circuits.json")))
scR3b = json.load(open(os.path.join(HERE, "scaled_circuits_R3b.json")))
pet_time_pc = {}
for t_lbl, t_fn in [("T7_40.6m", lambda V: V[:, 7]), ("Mid_43.8m", lambda V: 0.5*(V[:,7]+V[:,8])), ("T8_46.9m", lambda V: V[:, 8])]:
    pet_time_pc[t_lbl] = {}
    for fam_lbl, fam in [("POL23", pol23), ("Scaled_R1b", scR1b), ("Scaled_R3b", scR3b), ("RAW23", raw23)]:
        Vw_all = {cid: t_fn(_sim_mut_all_t(c, "wt")) for cid, c in sorted(fam.items())}
        Vm_all = {mn: {cid: t_fn(_sim_mut_all_t(c, mn)) for cid, c in sorted(fam.items())} for mn in PAT_MUTS}
        Vw = np.median(list(Vw_all.values()), 0); wmin, wmax = Vw.min(1, keepdims=True), Vw.max(1, keepdims=True)
        wt_r, wt_rm = _pair_score(emp["pet_wt_norm"].astype(float), (Vw - wmin)/(wmax - wmin))
        mr_e, mrm_e = [], []
        for mn in PAT_MUTS:
            Vm = np.median(list(Vm_all[mn].values()), 0)
            r, rm = _pair_score(emp[f"pet_{mn}_norm"].astype(float), (Vm - wmin)/(wmax - wmin))
            mr_e.append(r); mrm_e.append(rm)
        pc_r, pc_rm = [], []
        for cid in sorted(fam.keys()):
            Vwc = Vw_all[cid]; cmin, cmax = Vwc.min(1, keepdims=True), Vwc.max(1, keepdims=True)
            rs_c, rms_c = [], []
            for mn in PAT_MUTS:
                rc, rmc = _pair_score(emp[f"pet_{mn}_norm"].astype(float), (Vm_all[mn][cid] - cmin)/(cmax - cmin))
                rs_c.append(rc); rms_c.append(rmc)
            pc_r.append(np.mean(rs_c)); pc_rm.append(np.mean(rms_c))
        pet_time_pc[t_lbl][fam_lbl] = dict(
            wt_r=round(wt_r, 3), wt_rmse=round(wt_rm, 3),
            mut6_ens_r=round(float(np.mean(mr_e)), 3), mut6_ens_rmse=round(float(np.mean(mrm_e)), 3),
            per_circ_r_med=round(float(np.median(pc_r)), 3), per_circ_r_range=[round(float(min(pc_r)), 3), round(float(max(pc_r)), 3)],
            per_circ_rmse_med=round(float(np.median(pc_rm)), 3), per_circ_rmse_range=[round(float(min(pc_rm)), 3), round(float(max(pc_rm)), 3)],
        )

pet_frac_sweep = {}
for frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
    fk = f"frac_{frac:.2f}"
    pet_frac_sweep[fk] = {}
    for fam_lbl, fam in [("POL23", pol23), ("Scaled_R1b", scR1b)]:
        Vw = np.median([_sim_mut_all_t(c, "wt")[:, 8] for c in fam.values()], 0)
        wmin, wmax = Vw.min(1, keepdims=True), Vw.max(1, keepdims=True)
        rs_m, rm_m = [], []
        for mn in PAT_MUTS:
            Vm = np.median([_sim_mut_all_t(c, mn, frac=frac)[:, 8] for c in fam.values()], 0)
            r, rm = _pair_score(emp[f"pet_{mn}_norm"].astype(float), (Vm - wmin)/(wmax - wmin))
            rs_m.append(r); rm_m.append(rm)
        pet_frac_sweep[fk][fam_lbl] = dict(mut6_r=round(float(np.mean(rs_m)), 3), mut6_rmse=round(float(np.mean(rm_m)), 3))

# Embryo-level bootstrap 95% CIs (B=500) on Delta_r and Delta_RMSE (Scaled_R1b - POL23)
pet_boot = {}
raw_dir = os.path.join(HERE, "petkova_raw")
if os.path.isdir(raw_dir):
    _fmap = dict(etsl="gap_data_raw_dorsal_wt_etsl.mat", osk="gap_data_raw_dorsal_wt_osk.mat",
                 bcdE1="gap_data_raw_dorsal_wt_bcdE1.mat", bcd_tsl="gap_data_raw_dorsal_wt_bcd_tsl.mat",
                 bcd_osk="gap_data_raw_dorsal_wt_bcd_osk.mat", bcd_only="gap_data_raw_dorsal_wt_bcd_only_germline_clones.mat")
    _genes = ["Hb", "Kr", "Gt", "Kni"]; _xs1000 = (np.arange(1000) + 0.5) / 1000.0; _xsn = np.linspace(0.10, 0.90, 801)
    _preds = {}
    for fam_lbl, fam in [("POL23", pol23), ("Scaled_R1b", scR1b)]:
        Vw = run_pet_mutant(fam, "wt"); wmin, wmax = Vw.min(1, keepdims=True), Vw.max(1, keepdims=True)
        _preds[fam_lbl] = {mn: (run_pet_mutant(fam, mn, "germline_half_wt", False) - wmin)/(wmax - wmin) for mn in PAT_MUTS}
    _raw_c = {}
    for mn, fn in _fmap.items():
        mat = scipy.io.loadmat(os.path.join(raw_dir, fn), squeeze_me=True)["data"]
        g1 = [i for i in range(len(mat)) if int(mat[i]["genotype"])==1 and int(mat[i]["orient"])==1]
        g2 = [i for i in range(len(mat)) if int(mat[i]["genotype"])==2 and int(mat[i]["orient"])==1]
        _raw_c[mn] = (
            np.array([[np.interp(_xsn, _xs1000, np.asarray(mat[i][gn], float)) for gn in _genes] for i in g1]),
            np.array([[np.interp(xs_58, _xs1000, np.asarray(mat[i][gn], float)) for gn in _genes] for i in g2]),
        )
    rng_b = np.random.default_rng(42)
    b_dr = {mn: [] for mn in PAT_MUTS}; b_dm = {mn: [] for mn in PAT_MUTS}; b_dr6, b_dm6 = [], []
    for _ in range(500):
        dr_i, dm_i = [], []
        for mn in PAT_MUTS:
            wt_ng, mut58 = _raw_c[mn]
            wm = wt_ng[rng_b.integers(0, len(wt_ng), size=len(wt_ng))].mean(0)
            mnorm = (mut58[rng_b.integers(0, len(mut58), size=len(mut58))].mean(0) - wm.min(1, keepdims=True)) / (wm.max(1, keepdims=True) - wm.min(1, keepdims=True))
            rp, rmp = _pair_score(mnorm, _preds["POL23"][mn]); rs, rms = _pair_score(mnorm, _preds["Scaled_R1b"][mn])
            b_dr[mn].append(rs - rp); b_dm[mn].append(rms - rmp); dr_i.append(rs - rp); dm_i.append(rms - rmp)
        b_dr6.append(np.mean(dr_i)); b_dm6.append(np.mean(dm_i))
    for mn in PAT_MUTS:
        pet_boot[mn] = dict(
            delta_r_ci95=[round(float(x), 3) for x in np.percentile(b_dr[mn], [2.5, 97.5])],
            delta_rmse_ci95=[round(float(x), 3) for x in np.percentile(b_dm[mn], [2.5, 97.5])],
        )
    pet_boot["mut6_mean"] = dict(
        delta_r_ci95=[round(float(x), 3) for x in np.percentile(b_dr6, [2.5, 97.5])],
        delta_rmse_ci95=[round(float(x), 3) for x in np.percentile(b_dm6, [2.5, 97.5])],
    )

pet_corrs["robustness_checks"] = dict(
    timepoint_and_per_circuit=pet_time_pc,
    maternal_hb_ic_fraction_sweep=pet_frac_sweep,
    embryo_bootstrap_95ci_B500=pet_boot,
)

# 2k. Independent Crombach/Jaeger dm_hkgn53_sss check
txt_dm = open(os.path.join(HERE, "dm_hkgn53_sss")).read()
def get_sec(nm): return re.search(r'^\$'+nm+r'\b(.*?)^\$\$', txt_dm, re.M|re.S).group(1)
ndm = [float(x) for x in re.findall(r'[-+]?\d+\.\d+', get_sec("eqparms"))]
R_dm, T_dm, E_dm, h_dm, D_dm, lam_dm = np.array(ndm[0:4]), np.array(ndm[4:20]).reshape(4,4), np.array(ndm[20:36]).reshape(4,4), np.array(ndm[40:44]), np.array(ndm[44:48]), np.log(2)/np.array(ndm[48:52])
def p53(sn):
    rows = [l.split() for l in get_sec(sn).splitlines() if len(l.split())>=6 and re.fullmatch(r'\d+', l.split()[0])]
    ts = sorted(set(float(r[1]) for r in rows if 8227<=int(r[0])<=8279)); tm = {t:i for i,t in enumerate(ts)}
    arr = np.zeros((len(ts), 53, 4))
    for r in rows:
        li = int(r[0])
        if 8227<=li<=8279: arr[tm[float(r[1])], li-8227] = [float(x) for x in r[2:6]]
    return np.array(ts), arr
t_ext_dm, ext_dm = p53("ext_wt"); t_fac_dm, fac_dm = p53("facts_wt"); xs_53 = np.linspace(0.35, 0.87, 53)
def run_dm(ratio=1.0, mode="R1a", M=M_full, Vref=None):
    def gex(t):
        i = np.clip(np.searchsorted(t_ext_dm, t)-1, 0, len(t_ext_dm)-2)
        w = np.clip((t-t_ext_dm[i])/(t_ext_dm[i+1]-t_ext_dm[i]), 0, 1)
        ex = ((1-w)*ext_dm[i]+w*ext_dm[i+1]).copy()
        if ratio != 1.0:
            ex[:,0] = warp_1d(ex[:,0], xs_53, ratio, "ant")
            if mode == "R1a":
                ex[:,1] = warp_1d(ex[:,1], xs_53, ratio, "ant"); ex[:,2] = warp_1d(ex[:,2], xs_53, ratio, "post"); ex[:,3] = warp_1d(ex[:,3], xs_53, ratio, "post")
        return ex
    V0d = fac_dm[0].T.copy()
    if ratio != 1.0 and mode == "R1a": V0d[0] = warp_1d(V0d[0], xs_53, ratio, "post")
    ds = ratio**(-2.0)
    def rhs(t, y):
        V = y.reshape(4,53); ex = gex(t)
        if Vref is not None:
            Vr = Vref(t).reshape(4,53); u = h_dm[:,None] + E_dm @ ex.T
            for a in range(4):
                for b in range(4): u[a] += T_dm[a,b]*(M[a,b]*V[b]+(1-M[a,b])*Vr[b])
        else: u = T_dm @ V + E_dm @ ex.T + h_dm[:,None]
        g = 0.5*(u/np.sqrt(u*u+1.0)+1.0); lap = np.zeros_like(V)
        lap[:,1:-1]=V[:,:-2]-2*V[:,1:-1]+V[:,2:]; lap[:,0]=V[:,1]-V[:,0]; lap[:,-1]=V[:,-2]-V[:,-1]
        return (R_dm[:,None]*g + (D_dm*ds)[:,None]*lap - lam_dm[:,None]*V).ravel()
    return solve_ivp(rhs, [t_fac_dm[0], t_fac_dm[-1]], V0d.ravel(), dense_output=True, rtol=1e-8, atol=1e-10)
sol_dmb = run_dm(1.0); eps_d = 1e-3; dm_res = {}
for mode in ["R3a", "R1a"]:
    for tag, Mm, vr in [("Full", M_full, None), ("NoCross", M_diag, sol_dmb.sol)]:
        S = (run_dm(np.exp(eps_d), mode, Mm, vr).sol(t_fac_dm[-1]) - run_dm(np.exp(-eps_d), mode, Mm, vr).sol(t_fac_dm[-1]))/(2*eps_d)
        dm_res[f"{mode}_{tag}"] = round(float(np.sqrt(np.mean(S**2))), 2)

out = dict(
    bcd_bins=bcd_bins, bcd_unscaled_cos=round(bcd_cos,4), bcd_unscaled_slope=round(bcd_slp,4),
    emp_boundaries=emp_bdry, bin_conv=bin_conv, nc14_emp_windows=nc14_emp_windows,
    tangent_verification=dict(superposition_max_err=superpos_err, fd_vs_tangent_rel_err=fd_vs_tan),
    pol23_8regimes=pol23_8regimes, edge_attribution_R1b=edge_attr,
    jacobian_T8_23circuits=jac_summary, adjoint_energy_R1b_c007=adj_proj,
    route1_lower_bound=dict(empBcd_rms_s=round(float(np.median(r1_emp)),2), empBcd_rms_S=round(float(np.median(r1_emp_S)),4),
                            freeAlphaBcd_rms_s=round(float(np.median(r1_free)),2), freeAlphaBcd_rms_S=round(float(np.median(r1_free_S)),4)),
    route2_early_shutoff=route2_shutoff, feedforward_nulls=ff_results,
    scaled_R1b_5circuit_factorial=sc5_fac, mc_convergence_ScR1b_007=mc_conv,
    mc_multiseed_emp582_ScR1b_007=mc_multiseed_582,
    mc_fresh_bcd_ScR1b_007=mc_fresh_007,
    mc_fresh_bcd_5circuits_N2000=mc_fresh_5circ_N2000,
    wu_2015_large_embryo=wu_res,
    domain_bc_check=dict(interior_rms_dV=round(dom_rms_dV, 4), rel_ds_pct=round(dom_rel_pct, 2)),
    petkova_mutant_corrs=pet_corrs, crombach_dm_hkgn53=dm_res,
    elapsed_sec=round(time.time()-t0, 2),
)
json.dump(out, open(os.path.join(HERE, "extended_summary.json"), "w"), indent=2)
print(f"reproduce_extended.py finished in {out['elapsed_sec']}s")
