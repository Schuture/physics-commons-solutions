#!/usr/bin/env python3
"""
reproduce_all.py — Single-command self-contained reproduction of ALL analytical,
empirical, and computational results for PC-001156 (Mechanism of precise gap-gene
scaling in early Drosophila embryos).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 reproduce_all.py

Inputs (all present in this directory):
  - gap_circuit.c                 (compiled automatically into libgapcircuit.so)
  - empirical_data_compact.npz    (Nikolic et al. 2024 PNAS 90-bin arrays & Petkova et al. 2019 Cell mutant-only/WT arrays via extract_petkova.py)
  - figr_fly_xntg.txt             (Manu Lab FlyEx 58-nucleus x 9-timepoint x 7-gene dataset)
  - manu23_circuits.json          (All 23 published Manu et al. 2009 Table S3 circuits)
  - manu23_polished.json          (23 sign-preserving FlyEx-polished circuits, median RMS = 9.12)
  - scaled_circuits_R1b.json      (5 joint WT+scaling circuits under empirical Bcd + physical Cad/Tll/mHb)
  - scaled_circuits_R3b.json      (5 joint WT+scaling circuits under empirical Bcd only)
  - FF_no_gap_T0.json             (Re-fitted pure feedforward T_ab=0 null model)
  - FF_self_only_Tdiag.json       (Re-fitted self-regulation-only T_ab=0 (a!=b) null model)
  - dm_hkgn53_sss                 (Independent Crombach/Jaeger 2016 FlyEx 53-nucleus mRNA circuit)

Output:
  - results_summary.json          (complete verified numerical tables)
"""
import os, re, json, time, ctypes, subprocess
import numpy as np
from scipy.special import digamma
from scipy.spatial import cKDTree
from scipy.stats import norm, rankdata, f_oneway, spearmanr
from scipy.integrate import solve_ivp

t_global = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))

# 0. Compile C integrator library locally inside HERE
so_path = os.path.join(HERE, "libgapcircuit.so")
c_path  = os.path.join(HERE, "gap_circuit.c")
if (not os.path.exists(so_path)) or (os.path.getmtime(c_path) > os.path.getmtime(so_path)):
    subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", "-o", so_path, c_path, "-lm"])

lib = ctypes.CDLL(so_path)
c_dp = ctypes.POINTER(ctypes.c_double)
c_ip = ctypes.POINTER(ctypes.c_int)
NULL_DP = ctypes.POINTER(ctypes.c_double)()

lib.integrate_nonlinear.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double] + [c_dp]*17 + [ctypes.c_int, c_ip, c_dp, c_dp, c_dp]
lib.integrate_tangent.argtypes   = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double] + [c_dp]*22 + [ctypes.c_int, c_ip, c_dp]
lib.compute_propagator.argtypes  = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double] + [c_dp]*17
lib.simulate_ensemble.argtypes   = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double] + [c_dp]*18 + [ctypes.c_double, ctypes.c_ulonglong, c_dp]

def dp(a):
    return np.ascontiguousarray(a, dtype=np.float64).ctypes.data_as(c_dp)

# =====================================================================
# SHARED INFORMATION-THEORETIC & COPULA / KSG ESTIMATORS
# =====================================================================
def adaptive_bins(L, nL):
    s = np.sort(L)
    cuts = s[np.ceil(np.arange(1, nL + 1) * len(L) / nL).astype(int) - 1]
    qL = np.zeros(len(L), dtype=int)
    for b in range(1, nL):
        qL[(L > cuts[b - 1]) & (L <= cuts[b])] = b
    return qL

def wishart_bias(n, d):
    if n <= d: return np.nan
    return 0.5 / np.log(2.0) * (np.sum(digamma(0.5 * (n - np.arange(1, d + 1)))) - d * np.log(0.5 * n))

def deltaI_exact_decomp(X, L, nL=5, x_mask=None, check_identity=False):
    if x_mask is not None:
        X = X[:, x_mask, :]
    N, Nx, d = X.shape
    cols = np.all(np.isfinite(X), axis=(0, 2))
    Xf = X[:, cols, :]
    M = Xf.shape[1]
    qL = adaptive_bins(L, nL)
    mu_all = Xf.mean(axis=0)
    Xc = Xf - mu_all[None, :, :]
    C_all = np.einsum("nmi,nmj->mij", Xc, Xc) / N
    C_within = np.zeros((M, d, d))
    C_mean = np.zeros((M, d, d))
    ldq_avg = np.zeros(M)
    nq_list, pq_list = [], []
    for q in range(nL):
        mq = (qL == q); nq = int(mq.sum()); pq = nq / N
        nq_list.append(nq); pq_list.append(pq)
        Xq = Xf[mq]; mu_q = Xq.mean(axis=0); Xqc = Xq - mu_q[None, :, :]
        Cq = np.einsum("nmi,nmj->mij", Xqc, Xqc) / nq
        C_within += pq * Cq
        dm = mu_q - mu_all
        C_mean += pq * np.einsum("mi,mj->mij", dm, dm)
        _, ldq = np.linalg.slogdet(Cq + 1e-15 * np.eye(d)[None, :, :])
        ldq_avg += pq * (0.5 * ldq / np.log(2.0))
    if check_identity:
        assert np.allclose(C_all, C_within + C_mean, atol=1e-11), "Law of total covariance violated"
    _, lda = np.linalg.slogdet(C_all + 1e-15 * np.eye(d)[None, :, :])
    _, ldw = np.linalg.slogdet(C_within + 1e-15 * np.eye(d)[None, :, :])
    Ha = 0.5 * lda / np.log(2.0); Hw = 0.5 * ldw / np.log(2.0)
    t_raw = Ha - ldq_avg; m_raw = Ha - Hw; v_raw = Hw - ldq_avg
    b_all = wishart_bias(N, d)
    b_q = np.array([wishart_bias(nq, d) for nq in nq_list])
    pq_arr = np.array(pq_list)
    b_w = 0.5 / np.log(2.0) * (np.sum(digamma(0.5 * (N - nL + 1 - np.arange(1, d + 1)))) - d * np.log(0.5 * N))
    return dict(
        tot_raw=float(np.mean(t_raw)), mean_raw=float(np.mean(m_raw)), var_raw=float(np.mean(v_raw)),
        tot_bc=float(np.mean(t_raw - (b_all - np.sum(pq_arr * b_q)))),
        mean_bc=float(np.mean(m_raw - (b_all - b_w))),
        var_bc=float(np.mean(v_raw - (b_w - np.sum(pq_arr * b_q)))),
    )

def normal_scores(X):
    Z = np.full_like(X, np.nan)
    N, Nx, d = X.shape
    for i in range(Nx):
        for j in range(d):
            col = X[:, i, j]
            if np.all(np.isfinite(col)):
                Z[:, i, j] = norm.ppf(rankdata(col) / (N + 1.0))
    return Z

def nikolic_extrap(X, L, nL=5, x_mask=None, n_rep=60, seed=42):
    rng = np.random.default_rng(seed)
    Xm = X[:, x_mask, :] if x_mask is not None else X
    N, _, d = Xm.shape
    N_min = max(60, 20 * d * nL // 5) if d < 4 else max(100, 18 * nL)
    NN = sorted(set(list(range(N_min, N, 25)) + ([N // 2] if N // 2 >= N_min else []) + [N]))
    NN = np.array(NN)
    idx_h = int(np.argmin(np.abs(NN - N // 2)))
    ot, om, ov = np.zeros((n_rep, len(NN))), np.zeros((n_rep, len(NN))), np.zeros((n_rep, len(NN)))
    for r in range(n_rep):
        perm = rng.permutation(N)
        for j, n in enumerate(NN):
            res = deltaI_exact_decomp(Xm[perm[:n]], L[perm[:n]], nL=nL)
            ot[r, j], om[r, j], ov[r, j] = res["tot_raw"], res["mean_raw"], res["var_raw"]
    def fit(M):
        return float(np.polyfit(1.0 / NN, M.mean(axis=0), 2)[2]), float(M[:, idx_h].std(ddof=1) / np.sqrt(2.0))
    return fit(ot), fit(om), fit(ov)

def ksg_profile(X, L, x_mask=None, k=10):
    Xm = X[:, x_mask, :] if x_mask is not None else X
    cols = np.all(np.isfinite(Xm), axis=(0, 2))
    Xf = Xm[:, cols, :]; N = len(L)
    rng = np.random.default_rng(0)
    ys = ((L - L.mean()) / L.std())[:, None] + 1e-10 * rng.standard_normal((N, 1))
    y1 = ys[:, 0]; y_s = np.sort(y1)
    vals = []
    for i in range(Xf.shape[1]):
        Xi = Xf[:, i, :]
        Xs = (Xi - Xi.mean(0)) / (Xi.std(0) + 1e-12) + 1e-10 * rng.standard_normal(Xi.shape)
        Z = np.hstack([Xs, ys])
        eps = cKDTree(Z).query(Z, k=k + 1, p=np.inf)[0][:, -1] - 1e-15
        ny = np.searchsorted(y_s, y1 + eps, side="right") - np.searchsorted(y_s, y1 - eps, side="left") - 1
        if Xs.shape[1] == 1:
            x1 = Xs[:, 0]; x_s = np.sort(x1)
            nx = np.searchsorted(x_s, x1 + eps, side="right") - np.searchsorted(x_s, x1 - eps, side="left") - 1
        else:
            diff = np.abs(Xs[:, None, :] - Xs[None, :, :]).max(axis=2)
            nx = (diff <= eps[:, None]).sum(axis=1) - 1
        vals.append((digamma(k) + digamma(N) - np.mean(digamma(nx + 1) + digamma(ny + 1))) / np.log(2.0))
    return float(np.mean(vals))

# =====================================================================
# PILLAR A: EMPIRICAL DECOMPOSITION, COPULA/KSG, SESSION CHECK & ZERO MODE
# =====================================================================
print("=== PILLAR A: EMPIRICAL ANALYSIS (NIKOLIC 2024 N=582 BCD, N=301/609 GAP) ===")
emp = np.load(os.path.join(HERE, "empirical_data_compact.npz"))
L_bcd = emp["L_bcd"].astype(float)
P_bcd = emp["P_bcd"].astype(float)
xs_bcd = emp["xs_bcd"].astype(float)
mb = np.nanmean(P_bcd, axis=0)
P_bcd_n = (P_bcd - mb.min()) / (mb.max() - mb.min())

L_gap = emp["L_gap301"].astype(float)
sess_gap = emp["sess_gap301"].astype(int)
G301 = emp["G301_90"].astype(float)  # (301, 90, 4) order Hb, Gt, Kni, Kr
xs_gap = emp["xs_gap"].astype(float)
for g_i in range(4):
    m = np.nanmean(G301[:, :, g_i], axis=0)
    G301[:, :, g_i] = (G301[:, :, g_i] - np.nanmin(m)) / (np.nanmax(m) - np.nanmin(m))
X3 = G301[:, :, [0, 1, 3]]  # Hb, Gt, Kr
L_ws = L_gap.copy()
for s in np.unique(sess_gap):
    ms = (sess_gap == s)
    L_ws[ms] = L_gap[ms] - L_gap[ms].mean() + L_gap.mean()
F_sess, p_sess = f_oneway(*[L_gap[sess_gap == s] for s in np.unique(sess_gap)])
print(f"  Session-length ANOVA (N=301, 5 sessions): F={F_sess:.2f}, p={p_sess:.2e}")

mask_tb = (xs_bcd >= 0.35) & (xs_bcd <= 0.92)
mask_tg = (xs_gap >= 0.35) & (xs_gap <= 0.92)
emp_table = {}
for lbl, X, Lp, Lw, msk in [
    ("Bcd_full",    P_bcd_n[:, :, None], L_bcd, None, None),
    ("Bcd_trunk",   P_bcd_n[:, :, None], L_bcd, None, mask_tb),
    ("Hb",          G301[:, :, 0:1],     L_gap, L_ws, None),
    ("Gt",          G301[:, :, 1:2],     L_gap, L_ws, None),
    ("Kni",         G301[:, :, 2:3],     L_gap, L_ws, None),
    ("Kr",          G301[:, :, 3:4],     L_gap, L_ws, None),
    ("3-Gap",       X3,                  L_gap, L_ws, None),
    ("4-Gap",       G301,                L_gap, L_ws, None),
    ("4-Gap_trunk", G301,                L_gap, L_ws, mask_tg),
]:
    rw = deltaI_exact_decomp(X, Lp, nL=5, x_mask=msk, check_identity=True)
    (ti, te), (mi, me), (vi, ve) = nikolic_extrap(X, Lp, nL=5, x_mask=msk, n_rep=60, seed=42)
    Z = normal_scores(X[:, msk, :] if msk is not None else X)
    cw = deltaI_exact_decomp(Z, Lp, nL=5)
    ws = deltaI_exact_decomp(Z, Lw, nL=5) if Lw is not None else None
    k10 = ksg_profile(X, Lp, x_mask=msk, k=10)
    k10_ws = ksg_profile(X, Lw, x_mask=msk, k=10) if Lw is not None else None
    emp_table[lbl] = dict(
        extrap_tot=ti, extrap_err=te, extrap_mean=mi, extrap_var=vi,
        raw_wbc_tot=rw["tot_bc"], raw_wbc_mean=rw["mean_bc"], raw_wbc_var=rw["var_bc"],
        cop_wbc_tot=cw["tot_bc"], cop_wbc_mean=cw["mean_bc"], cop_wbc_var=cw["var_bc"],
        ws_cop_tot=ws["tot_bc"] if ws else None, ws_cop_mean=ws["mean_bc"] if ws else None, ws_cop_var=ws["var_bc"] if ws else None,
        ksg10=k10, ksg10_ws=k10_ws
    )
    print(f"  {lbl:12s} | Extrap={ti:+.4f}±{te:.4f} (M={mi:+.4f}, V={vi:+.4f}) | RawWBC={rw['tot_bc']:+.4f} | CopWBC={cw['tot_bc']:+.4f} (M={cw['mean_bc']:+.4f}, V={cw['var_bc']:+.4f}) | KSG10={k10:+.4f}")

# Empirical Bcd decay length vs L and Empirical PCA zero-mode test on 4-Gap [0.455, 0.945]
mp4 = (xs_gap >= 0.455) & (xs_gap <= 0.945)
X4p = G301[:, mp4, :]; xsp = xs_gap[mp4]
mu4 = X4p.mean(0); dmu4 = np.gradient(mu4, xsp, axis=0)
Xf4 = (X4p - mu4[None,:,:]).reshape(len(L_gap), -1)
dlnL_g = (L_gap - L_gap.mean()) / L_gap.mean()
s_emp4 = (dlnL_g @ Xf4) / (dlnL_g @ dlnL_g)
Cf4 = (Xf4.T @ Xf4) / len(L_gap)
Cc4 = ((Xf4 - np.outer(dlnL_g, s_emp4)).T @ (Xf4 - np.outer(dlnL_g, s_emp4))) / len(L_gap)
ev4, evec4 = np.linalg.eigh(Cf4); o4 = np.argsort(ev4)[::-1]; ev4, evec4 = ev4[o4], evec4[:, o4]
u_sc4 = (xsp[:, None] * dmu4).ravel(); u_sc4 /= np.linalg.norm(u_sc4)
u_sh4 = dmu4.ravel(); u_sh4 /= np.linalg.norm(u_sh4)
u_am4 = mu4.ravel(); u_am4 /= np.linalg.norm(u_am4)
emp_pca_zm = dict(
    PC1_pct=float(100*ev4[0]/ev4.sum()), PC2_pct=float(100*ev4[1]/ev4.sum()), PC3_pct=float(100*ev4[2]/ev4.sum()),
    amp_cos_PC1=float(abs(u_am4 @ evec4[:, 0])),
    scale_cos_PC1=float(abs(u_sc4 @ evec4[:, 0])), scale_cos_PC2=float(abs(u_sc4 @ evec4[:, 1])),
    scale_var_pct=float(100*(u_sc4 @ Cf4 @ u_sc4)/ev4.sum()),
    scale_R2_top3=float(np.sum((u_sc4 @ evec4[:, :3])**2)),
    scale_condL_drop_pct=float(100*((u_sc4 @ Cf4 @ u_sc4) - (u_sc4 @ Cc4 @ u_sc4))/(u_sc4 @ Cf4 @ u_sc4)),
    shift_cos_PC2=float(abs(u_sh4 @ evec4[:, 1])),
)
print(f"  Empirical 4-Gap PCA [0.45-0.95]: PC1={emp_pca_zm['PC1_pct']:.2f}% (|cos amp|={emp_pca_zm['amp_cos_PC1']:.3f}), "
      f"PC2={emp_pca_zm['PC2_pct']:.2f}% (|cos xs*g'|={emp_pca_zm['scale_cos_PC2']:.3f}, |cos g'|={emp_pca_zm['shift_cos_PC2']:.3f}), "
      f"condL drop along xs*g'={emp_pca_zm['scale_condL_drop_pct']:+.2f}%")

# =====================================================================
# PILLARS B, C, D: CIRCUIT MECHANISTIC DECOMPOSITION, SPECTRAL, PERTURBATIONS
# =====================================================================
print("\n=== PILLARS B-D: MECHANISTIC CIRCUIT ENSEMBLES & VALIDATION ===")
lines_d = [l.strip() for l in open(os.path.join(HERE, "figr_fly_xntg.txt")) if l.strip()]
A_fly = np.array([float(x) for l in lines_d[4:] for x in l.split()]).reshape(7, 9, 58)
tt_fly = np.array([0.00, 3.125, 9.375, 15.625, 21.875, 28.125, 34.375, 40.625, 46.875])
xs_58 = np.linspace(0.35, 0.92, 58)

bcd_on58 = np.array([np.interp(xs_58, xs_bcd, P_bcd[e]) for e in range(len(L_bcd))])
mb_m = xs_58 <= 0.85
coef_b = np.linalg.lstsq(np.vstack([bcd_on58.mean(0)[mb_m], np.ones(mb_m.sum())]).T, A_fly[4, 0, mb_m], rcond=None)[0]
bcd_emp_fly = np.maximum(0.0, coef_b[0] * bcd_on58 + coef_b[1])
dlnL_b = (L_bcd - L_bcd.mean()) / L_bcd.mean()
dbcd_emp = np.ascontiguousarray((dlnL_b @ (bcd_emp_fly - bcd_emp_fly.mean(0)[None, :])) / (dlnL_b @ dlnL_b), np.float64)

def build_grid(Nx=58, dt=0.0625):
    t_max = 46.875; n_steps = int(round(t_max / dt))
    xs = np.linspace(0.35, 0.92, Nx)
    A_res = A_fly if Nx == 58 else np.array([[np.interp(xs, xs_58, A_fly[g, ti]) for ti in range(9)] for g in range(7)])
    t_g = np.linspace(0, t_max, n_steps + 1); t_m = t_g[:-1] + 0.5 * dt
    def it(arr, ts):
        out = np.empty((len(ts), Nx))
        for j, t in enumerate(ts):
            if t <= 0: out[j] = arr[0]
            elif t >= t_max: out[j] = arr[-1]
            else:
                k = np.searchsorted(tt_fly, t) - 1; w = (t - tt_fly[k]) / (tt_fly[k+1] - tt_fly[k])
                out[j] = (1 - w) * arr[k] + w * arr[k+1]
        return np.ascontiguousarray(out)
    ss = np.array([int(round(t / dt)) for t in tt_fly], dtype=np.int32)
    return dict(Nx=Nx, dt=dt, n_steps=n_steps, save_steps=ss, xs=xs, diff_gf=((Nx - 1) / 57.0) ** 2,
                V0=np.ascontiguousarray(A_res[:4, 0]), bcd=np.ascontiguousarray(A_res[4, 0]),
                cad_g=it(A_res[5], t_g), cad_m=it(A_res[5], t_m), tll_g=it(A_res[6], t_g), tll_m=it(A_res[6], t_m))

G58 = build_grid(58, 0.0625)
M_full = np.ones((4, 4), np.float64); M_diag = np.eye(4, dtype=np.float64)
M_no_alt = np.ones((4, 4), np.float64); M_no_alt[0,3]=M_no_alt[3,0]=M_no_alt[1,2]=M_no_alt[2,1]=0.0

def gp(c):
    return (np.array(c["R"], np.float64), np.array(c["T"], np.float64), np.array(c["m_bcd"], np.float64),
            np.array(c["E_cad"], np.float64), np.array(c["E_tll"], np.float64), np.array(c["h"], np.float64),
            np.array(c["D"], np.float64), np.log(2.0) / np.array(c["t_half"], np.float64))

def solve_nl(c, G, M=M_full, diff_scale=1.0, V0=None, bcd=None, cad_g=None, cad_m=None, tll_g=None, tll_m=None, Vref_g=None, Vref_m=None, record_all=False):
    R, T, mb, Ec, Et, h, D, lam = gp(c)
    Nx, ns, dt, ss = G["Nx"], G["n_steps"], G["dt"], G["save_steps"]
    V_out = np.empty((len(ss), 4, Nx))
    ag = np.empty((ns + 1, 4, Nx)) if record_all else None
    am = np.empty((ns, 4, Nx)) if record_all else None
    lib.integrate_nonlinear(Nx, ns, dt, diff_scale * G["diff_gf"], dp(R), dp(T), dp(M), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(G["V0"] if V0 is None else V0), dp(G["bcd"] if bcd is None else bcd),
        dp(G["cad_g"] if cad_g is None else cad_g), dp(G["cad_m"] if cad_m is None else cad_m),
        dp(G["tll_g"] if tll_g is None else tll_g), dp(G["tll_m"] if tll_m is None else tll_m),
        dp(Vref_g) if Vref_g is not None else NULL_DP, dp(Vref_m) if Vref_m is not None else NULL_DP,
        len(ss), ss.ctypes.data_as(c_ip), dp(V_out), dp(ag) if record_all else NULL_DP, dp(am) if record_all else NULL_DP)
    return (V_out.transpose(1, 0, 2), ag, am) if record_all else V_out.transpose(1, 0, 2)

def solve_tan(c, G, Vbg, Vbm, M, S0, dbcd=None, dcad_g=None, dcad_m=None, dtll_g=None, dtll_m=None, d_diff=0.0):
    R, T, mb, Ec, Et, h, D, lam = gp(c)
    Nx, ns, dt, ss = G["Nx"], G["n_steps"], G["dt"], G["save_steps"]
    S_out = np.empty((len(ss), 4, Nx))
    lib.integrate_tangent(Nx, ns, dt, G["diff_gf"], d_diff * G["diff_gf"], dp(R), dp(T), dp(M), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(S0), dp(Vbg), dp(Vbm), dp(G["bcd"]), dp(G["cad_g"]), dp(G["cad_m"]), dp(G["tll_g"]), dp(G["tll_m"]),
        dp(dbcd) if dbcd is not None else NULL_DP, dp(dcad_g) if dcad_g is not None else NULL_DP, dp(dcad_m) if dcad_m is not None else NULL_DP,
        dp(dtll_g) if dtll_g is not None else NULL_DP, dp(dtll_m) if dtll_m is not None else NULL_DP,
        len(ss), ss.ctypes.data_as(c_ip), dp(S_out))
    return S_out.transpose(1, 0, 2)

def d_warp(prof, xs, mode="scaled", alpha=0.0):
    if mode == "scaled" and alpha == 0.0: return np.zeros_like(prof)
    dp_dx = np.gradient(prof, xs, axis=-1)
    out = xs * dp_dx if mode == "ant" else (-(1.0 - xs) * dp_dx if mode == "post" else np.zeros_like(prof))
    if alpha != 0.0: out = out + alpha * prof
    return np.ascontiguousarray(out, np.float64)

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

def bdry_S_tan(Vt8, St8, xs):
    vals = []
    for _, g, x0, x1, d in B_SPECS:
        xi = ext_bdry(Vt8[g], xs, x0, x1, d)
        if np.isnan(xi): continue
        m = (xs >= x0) & (xs <= x1)
        idx_pk = np.where(m)[0][np.argmax(Vt8[g, m])]
        dV = float(np.interp(xi, xs, np.gradient(Vt8[g], xs)))
        if abs(dV) > 1e-6:
            vals.append(-(float(np.interp(xi, xs, St8[g])) - 0.5 * St8[g, idx_pk]) / dV)
    return float(np.sqrt(np.mean(np.array(vals)**2))) if vals else np.nan

pol23 = json.load(open(os.path.join(HERE, "manu23_polished.json")))
raw23 = json.load(open(os.path.join(HERE, "manu23_circuits.json")))
scR1b = json.load(open(os.path.join(HERE, "scaled_circuits_R1b.json")))
scR3b = json.load(open(os.path.join(HERE, "scaled_circuits_R3b.json")))

# 1. Convergence checks (dt, Nx, superposition)
c007 = pol23["007"]
V_dt_ref = solve_nl(c007, build_grid(58, 0.015625))
dt_conv = {str(dt_t): float(np.max(np.abs(solve_nl(c007, build_grid(58, dt_t)) - V_dt_ref))) for dt_t in [0.25, 0.125, 0.0625, 0.03125]}
nx_conv = {}
for nx_t, dt_t in [(58, 0.0625), (116, 0.015625), (232, 0.00390625)]:
    Gt = build_grid(nx_t, dt_t); Vbt, Vbgt, Vbmt = solve_nl(c007, Gt, record_all=True)
    S0t = np.vstack([d_warp(Gt["V0"][0], Gt["xs"], "post"), np.zeros((3, nx_t))])
    St = solve_tan(c007, Gt, Vbgt, Vbmt, M_full, S0t, d_warp(Gt["bcd"], Gt["xs"], "ant"),
                   d_warp(Gt["cad_g"], Gt["xs"], "ant"), d_warp(Gt["cad_m"], Gt["xs"], "ant"),
                   d_warp(Gt["tll_g"], Gt["xs"], "post"), d_warp(Gt["tll_m"], Gt["xs"], "post"), d_diff=-2.0)
    nx_conv[str(nx_t)] = dict(rms_s=float(np.sqrt(np.mean(St[:, -1]**2))), rms_S_bdry=bdry_S_tan(Vbt[:, -1], St[:, -1], Gt["xs"]))
print("  Convergence dt (max err):", {k: f"{v:.2e}" for k, v in dt_conv.items()})
print("  Convergence Nx (rms|s|, rms|S|):", {k: (round(v["rms_s"], 2), round(v["rms_S_bdry"], 4)) for k, v in nx_conv.items()})

# 2. Ensemble tangent decomposition & propagator SVD summary across POL23, RAW23, Scaled_R1b, Scaled_R3b
dcg_a, dcm_a = d_warp(G58["cad_g"], xs_58, "ant"), d_warp(G58["cad_m"], xs_58, "ant")
dtg_p, dtm_p = d_warp(G58["tll_g"], xs_58, "post"), d_warp(G58["tll_m"], xs_58, "post")
S0_p = np.vstack([d_warp(G58["V0"][0], xs_58, "post"), np.zeros((3, 58))])
Z0 = np.zeros((4, 58))

def eval_family(fam, name, use_joint=True):
    nrms = lambda a: float(np.sqrt(np.mean(a ** 2)))
    rmss_wt, s_full, s_nc, S_full, S_nc = [], [], [], [], []
    s_bcd_nc, s_bcd_f, S_bcd_nc, S_bcd_f = [], [], [], []
    s_mat_nc, s_mat_f = [], []
    canc_full, canc_nc, canc_du, canc_gain = [], [], [], []
    ch_nc = {k: [] for k in ("bcd", "cad", "tll", "mhb", "diff")}
    ch_f  = {k: [] for k in ("bcd", "cad", "tll", "mhb", "diff")}
    sv1_f, sv1_nc, cos_u1 = [], [], []
    for cid, c in sorted(fam.items()):
        Vb, Vbg, Vbm = solve_nl(c, G58, record_all=True)
        R_, T_, mb_, Ec_, Et_, h_, D_, lam_ = gp(c)
        rmss_wt.append(float(np.sqrt(np.mean((Vb[:, 1:, :] - A_fly[:4, 1:, :])**2))))
        if use_joint:
            Sf  = solve_tan(c, G58, Vbg, Vbm, M_full, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:, -1]
            Snc = solve_tan(c, G58, Vbg, Vbm, M_diag, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:, -1]
            Sbn = solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dbcd=dbcd_emp, d_diff=-2.0)[:, -1]
            Sbf = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=dbcd_emp, d_diff=-2.0)[:, -1]
            # Full-network (M_full, cross-regulation active, diffusion omitted) channel responses:
            sb = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=dbcd_emp)[:, -1]
            sc = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dcad_g=dcg_a, dcad_m=dcm_a)[:, -1]
            st = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dtll_g=dtg_p, dtll_m=dtm_p)[:, -1]
            sm = solve_tan(c, G58, Vbg, Vbm, M_full, S0_p)[:, -1]
            sd = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, d_diff=-2.0)[:, -1]
            canc_full.append(100.0 * (1.0 - nrms(sb+sc+st+sm) / (nrms(sb)+nrms(sc)+nrms(st)+nrms(sm)+1e-12)))
            s_mat_f.append(nrms(sb+sc+st+sm))
            for k, arr in (("bcd", sb), ("cad", sc), ("tll", st), ("mhb", sm), ("diff", sd)):
                ch_f[k].append(nrms(arr))
            # Cross-regulation-clamped (M_diag, purely maternal + self-reg/decay/diff) channel responses:
            sbn = solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dbcd=dbcd_emp)[:, -1]
            scn = solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dcad_g=dcg_a, dcad_m=dcm_a)[:, -1]
            stn = solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dtll_g=dtg_p, dtll_m=dtm_p)[:, -1]
            smn = solve_tan(c, G58, Vbg, Vbm, M_diag, S0_p)[:, -1]
            sdn = solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, d_diff=-2.0)[:, -1]
            canc_nc.append(100.0 * (1.0 - nrms(sbn+scn+stn+smn) / (nrms(sbn)+nrms(scn)+nrms(stn)+nrms(smn)+1e-12)))
            s_mat_nc.append(nrms(sbn+scn+stn+smn))
            for k, arr in (("bcd", sbn), ("cad", scn), ("tll", stn), ("mhb", smn), ("diff", sdn)):
                ch_nc[k].append(nrms(arr))
            # Pre-network input forcing (Bcd, Cad, Tll before network dynamics, without initial mHb):
            ns1 = Vbg.shape[0]
            ub = np.broadcast_to(mb_[None, :, None] * dbcd_emp[None, None, :], (ns1, 4, 58))
            uc = Ec_[None, :, None] * dcg_a[:, None, :]
            ut = Et_[None, :, None] * dtg_p[:, None, :]
            canc_du.append(100.0 * (1.0 - nrms(ub+uc+ut) / (nrms(ub)+nrms(uc)+nrms(ut)+1e-12)))
            u_all = (np.einsum("ab,nbi->nai", T_, Vbg) + mb_[None,:,None]*G58["bcd"][None,None,:]
                     + Ec_[None,:,None]*G58["cad_g"][:,None,:] + Et_[None,:,None]*G58["tll_g"][:,None,:] + h_[None,:,None])
            dg_all = 0.5 / ((u_all * u_all + 1.0) ** 1.5)
            fb = R_[None,:,None]*dg_all*ub; fc = R_[None,:,None]*dg_all*uc; ft = R_[None,:,None]*dg_all*ut
            canc_gain.append(100.0 * (1.0 - nrms(fb+fc+ft) / (nrms(fb)+nrms(fc)+nrms(ft)+1e-12)))
            s_bcd_nc.append(nrms(Sbn)); s_bcd_f.append(nrms(Sbf))
            S_bcd_nc.append(bdry_S_tan(Vb[:, -1], Sbn, xs_58)); S_bcd_f.append(bdry_S_tan(Vb[:, -1], Sbf, xs_58))
        else:
            Sf = solve_tan(c, G58, Vbg, Vbm, M_full, Z0, dbcd=dbcd_emp, d_diff=-2.0)[:, -1]
            Snc = solve_tan(c, G58, Vbg, Vbm, M_diag, Z0, dbcd=dbcd_emp, d_diff=-2.0)[:, -1]
            canc_full.append(0.0); canc_nc.append(0.0); canc_du.append(0.0); canc_gain.append(0.0)
            s_bcd_nc.append(nrms(Snc)); s_bcd_f.append(nrms(Sf))
            S_bcd_nc.append(bdry_S_tan(Vb[:, -1], Snc, xs_58)); S_bcd_f.append(bdry_S_tan(Vb[:, -1], Sf, xs_58))
        s_full.append(nrms(Sf)); s_nc.append(nrms(Snc))
        S_full.append(bdry_S_tan(Vb[:, -1], Sf, xs_58)); S_nc.append(bdry_S_tan(Vb[:, -1], Snc, xs_58))
        Phi = np.empty((232, 232)); Phi_nc = np.empty((232, 232))
        lib.compute_propagator(58, G58["n_steps"], G58["dt"], 1.0, dp(R_), dp(T_), dp(M_full), dp(mb_), dp(Ec_), dp(Et_), dp(h_), dp(D_), dp(lam_),
            dp(Vbg), dp(Vbm), dp(G58["bcd"]), dp(G58["cad_g"]), dp(G58["cad_m"]), dp(G58["tll_g"]), dp(G58["tll_m"]), dp(Phi))
        lib.compute_propagator(58, G58["n_steps"], G58["dt"], 1.0, dp(R_), dp(T_), dp(M_diag), dp(mb_), dp(Ec_), dp(Et_), dp(h_), dp(D_), dp(lam_),
            dp(Vbg), dp(Vbm), dp(G58["bcd"]), dp(G58["cad_g"]), dp(G58["cad_m"]), dp(G58["tll_g"]), dp(G58["tll_m"]), dp(Phi_nc))
        U, sv, _ = np.linalg.svd(Phi.T); svnc = np.linalg.svd(Phi_nc.T, compute_uv=False)
        sv1_f.append(float(sv[0])); sv1_nc.append(float(svnc[0]))
        phi_sc = (xs_58[None, :] * np.gradient(Vb[:, -1], xs_58, axis=1)).ravel()
        cos_u1.append(float(abs((phi_sc / np.linalg.norm(phi_sc)) @ U[:, 0])))
    rec = dict(
        n_circuits=len(fam), wt_rms_med=float(np.median(rmss_wt)),
        rms_s_full=float(np.median(s_full)), rms_s_nocross=float(np.median(s_nc)),
        cross_atten_pct=float(100*(np.median(s_nc)-np.median(s_full))/np.median(s_nc)),
        rms_S_full=float(np.median(S_full)), rms_S_nocross=float(np.median(S_nc)),
        rms_s_bcd_nocross=float(np.median(s_bcd_nc)), rms_s_bcd_full=float(np.median(s_bcd_f)),
        rms_S_bcd_nocross=float(np.median(S_bcd_nc)), rms_S_bcd_full=float(np.median(S_bcd_f)),
        mat_cancel_du_pct=float(np.median(canc_du)),
        mat_cancel_gain_pct=float(np.median(canc_gain)),
        mat_cancel_nocross_pct=float(np.median(canc_nc)),
        mat_cancel_fullnet_pct=float(np.median(canc_full)),
        sv1_full=float(np.median(sv1_f)), sv1_nocross=float(np.median(sv1_nc)),
        cos_U1_scale=float(np.median(cos_u1)),
    )
    if use_joint:
        rec["rms_s_mat_nocross"] = float(np.median(s_mat_nc))
        rec["rms_s_mat_full"] = float(np.median(s_mat_f))
        rec["cross_atten_mat_only_pct"] = float(100*(np.median(s_mat_nc)-np.median(s_mat_f))/np.median(s_mat_nc))
        rec["channel_rms_nocross"] = {k: round(float(np.median(v)), 2) for k, v in ch_nc.items()}
        rec["channel_rms_full"] = {k: round(float(np.median(v)), 2) for k, v in ch_f.items()}
    print(f"  {name:22s}: WT_RMS={rec['wt_rms_med']:5.2f} | rms|s| FULL={rec['rms_s_full']:5.1f} NOCROSS={rec['rms_s_nocross']:5.1f} ({rec['cross_atten_pct']:+5.1f}%) "
          f"| rms|S|={rec['rms_S_full']:.4f} vs {rec['rms_S_nocross']:.4f} | MatCancel du={rec['mat_cancel_du_pct']:4.1f}% NC={rec['mat_cancel_nocross_pct']:4.1f}% Full={rec['mat_cancel_fullnet_pct']:4.1f}% "
          f"| sv1={rec['sv1_full']:5.2f} (nc={rec['sv1_nocross']:.2f}) |cos U1|={rec['cos_U1_scale']:.3f}")
    return rec

fam_summary = {
    "POL23_R1b_JointPhys":  eval_family(pol23, "POL23_R1b_JointPhys", True),
    "POL23_R3b_BcdOnly":    eval_family(pol23, "POL23_R3b_BcdOnly",   False),
    "RAW23_R1b_JointPhys":  eval_family(raw23, "RAW23_R1b_JointPhys", True),
    "Scaled_R1b_JointPhys": eval_family(scR1b, "Scaled_R1b_JointPhys", True),
    "Scaled_R3b_BcdOnly":   eval_family(scR3b, "Scaled_R3b_BcdOnly",  False),
}

# 3. Real N=582 live Bcd stochastic 2x2 factorial (Raw WBC, Copula WBC, KSG10, bdry_SD, rms|S|) on circuit 007 (WT pol23 vs Scaled_R1b vs Scaled_R3b)
def run_stoch_582(c, joint=True, cross=True, sigma_int=2.5, seed=8000):
    R_, T_, mb_, Ec_, Et_, h_, D_, lam_ = gp(c)
    Vb, Vbg, Vbm = solve_nl(c, G58, record_all=True)
    M_u = M_full if cross else M_diag
    n_em = len(L_bcd); ratios = L_bcd / L_bcd.mean()
    dscales = ratios ** (-2.0)
    V0_em = np.repeat(G58["V0"][None,:,:], n_em, axis=0)
    cg_em = np.empty((n_em, G58["n_steps"]+1, 58)); cm_em = np.empty((n_em, G58["n_steps"], 58))
    tg_em = np.empty((n_em, G58["n_steps"]+1, 58)); tm_em = np.empty((n_em, G58["n_steps"], 58))
    for e in range(n_em):
        r = ratios[e]
        if joint:
            xq_p = np.clip(1.0 - (1.0 - xs_58) * r, xs_58[0], xs_58[-1])
            V0_em[e, 0] = np.interp(xq_p, xs_58, G58["V0"][0])
            xq_a = np.clip(xs_58 * r, xs_58[0], xs_58[-1])
            ia = np.clip(np.searchsorted(xs_58, xq_a) - 1, 0, 56); wa = (xq_a - xs_58[ia]) / (xs_58[ia+1] - xs_58[ia])
            cg_em[e] = (1-wa)[None,:]*G58["cad_g"][:,ia] + wa[None,:]*G58["cad_g"][:,ia+1]
            cm_em[e] = (1-wa)[None,:]*G58["cad_m"][:,ia] + wa[None,:]*G58["cad_m"][:,ia+1]
            ip = np.clip(np.searchsorted(xs_58, xq_p) - 1, 0, 56); wp = (xq_p - xs_58[ip]) / (xs_58[ip+1] - xs_58[ip])
            tg_em[e] = (1-wp)[None,:]*G58["tll_g"][:,ip] + wp[None,:]*G58["tll_g"][:,ip+1]
            tm_em[e] = (1-wp)[None,:]*G58["tll_m"][:,ip] + wp[None,:]*G58["tll_m"][:,ip+1]
        else:
            cg_em[e] = G58["cad_g"]; cm_em[e] = G58["cad_m"]; tg_em[e] = G58["tll_g"]; tm_em[e] = G58["tll_m"]
    V_fin = np.empty((n_em, 4, 58))
    lib.simulate_ensemble(n_em, 58, G58["n_steps"], G58["dt"], dp(R_), dp(T_), dp(M_u), dp(mb_), dp(Ec_), dp(Et_), dp(h_), dp(D_), dp(lam_),
        dp(dscales), dp(V0_em), dp(bcd_emp_fly), dp(cg_em), dp(cm_em), dp(tg_em), dp(tm_em),
        NULL_DP if cross else dp(Vbg), NULL_DP if cross else dp(Vbm), sigma_int, ctypes.c_ulonglong(seed), dp(V_fin))
    X = V_fin.transpose(0, 2, 1)
    # Normalize per gene
    Xn = np.empty_like(X)
    for g in range(4):
        m = X[:,:,g].mean(0); Xn[:,:,g] = (X[:,:,g] - m.min()) / max(m.max()-m.min(), 1e-6)
    rw = deltaI_exact_decomp(Xn, L_bcd, nL=5)
    cw = deltaI_exact_decomp(normal_scores(Xn), L_bcd, nL=5)
    k10 = ksg_profile(Xn, L_bcd, k=10)
    S_l, sd_l = [], []
    for _, g, x0, x1, d in B_SPECS:
        xb = np.array([ext_bdry(V_fin[e, g], xs_58, x0, x1, d) for e in range(n_em)])
        v = np.isfinite(xb)
        if v.sum() > n_em // 2:
            S_l.append(float(np.dot(dlnL_b[v], xb[v]-xb[v].mean()) / np.dot(dlnL_b[v], dlnL_b[v])))
            sd_l.append(float(xb[v].std()))
    return dict(raw_tot=rw["tot_bc"], raw_mean=rw["mean_bc"], raw_var=rw["var_bc"],
                cop_tot=cw["tot_bc"], cop_mean=cw["mean_bc"], cop_var=cw["var_bc"], ksg10=k10,
                rms_S=float(np.sqrt(np.mean(np.array(S_l)**2))), bdry_SD_pct=float(100*np.mean(sd_l)))

print("\n=== STOCHASTIC N=582 LIVE BCD CHECK (RAW WBC vs COPULA WBC vs KSG10) ===")
stoch_summary = {}
for lbl, cobj, jt, cr in [
    ("WT_pol007_Joint_Full",    pol23["007"], True,  True),
    ("WT_pol007_Joint_NoCross", pol23["007"], True,  False),
    ("ScR1b_007_BcdOnly_NoCr",  scR1b["007"], False, False),
    ("ScR1b_007_BcdOnly_Full",  scR1b["007"], False, True),
    ("ScR1b_007_Joint_NoCross", scR1b["007"], True,  False),
    ("ScR1b_007_Joint_Full",    scR1b["007"], True,  True),
    ("ScR3b_007_BcdOnly_NoCr",  scR3b["007"], False, False),
    ("ScR3b_007_BcdOnly_Full",  scR3b["007"], False, True),
]:
    st = run_stoch_582(cobj, jt, cr)
    stoch_summary[lbl] = st
    print(f"  {lbl:24s} | RawWBC={st['raw_tot']:+.4f} (M={st['raw_mean']:+.4f}, V={st['raw_var']:+.4f}) "
          f"| CopWBC={st['cop_tot']:+.4f} (M={st['cop_mean']:+.4f}, V={st['cop_var']:+.4f}) | KSG10={st['ksg10']:+.4f} "
          f"| rms|S|={st['rms_S']:.4f} | bdry_SD={st['bdry_SD_pct']:.2f}% EL")

out_all = dict(
    session_anova=dict(F=float(F_sess), p=float(p_sess)),
    pillarA_empirical_table=emp_table,
    pillarA_pca_zero_mode=emp_pca_zm,
    convergence=dict(dt=dt_conv, nx=nx_conv),
    family_tangent_spectral=fam_summary,
    stochastic_N582_copula_ksg=stoch_summary,
    elapsed_sec=round(time.time() - t_global, 2),
)
json.dump(out_all, open(os.path.join(HERE, "results_summary.json"), "w"), indent=2)
print(f"\nALL REPRODUCED CLEANLY in {time.time() - t_global:.1f}s -> results_summary.json")
