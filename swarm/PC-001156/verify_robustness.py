#!/usr/bin/env python3
"""
verify_robustness.py — Additional robustness & invariance checks (~4.5 min, 1 core)
for Points 1 & 2 of PC-001156:
  1. Point 1: Zero-gap-feedback (M_zero, no self-regulation) vs. clamped cross-regulation
     (M_diag) vs. full network (M_full) cancellation, plus per-gene (Hb, Kr, Gt, Kni)
     cancellation breakdown across Scaled_R1b and POL23.
  2. Point 2a: Intrinsic-noise sweep sigma_int in {0.0, 1.0, 2.5, 5.0} on ScR1b_007
     using fresh non-duplicated homoscedastic Bcd (N=2000), plus bin-count convergence
     (nL in {4, 5, 8, 10}) and non-parametric KSG(10) on the sigma_int=2.5 fresh ensemble.
  3. Point 2b: Parametric nonlinear-exponential fresh-Bcd generative model
     B_e(x_s) = A_e exp(-x_s L_e / lam_e) + eps_e fitted to individual empirical Bcd
     profiles (N=2000 across all 4 factorial cells on ScR1b_007), testing whether
     Point 2 variability conclusions hold under an independent nonlinear Bcd generator.
  4. Petkova (2019) mutant-only RMSE spatial decomposition (mid-trunk [0.35, 0.74] vs.
     posterior [0.75, 0.92]) and causal 3-parameter swap ablation reverting
     (E_cad[Gt], E_tll[Gt], T[Hb<-Gt]) in Scaled_R1b back to matched POL23 values.

Output:
  - robustness_summary.json
"""
import copy, ctypes, json, os, subprocess, time
import numpy as np
from scipy.special import digamma, ndtri
from scipy.spatial import cKDTree
from scipy.stats import rankdata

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
lib.simulate_ensemble.argtypes   = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double] + [c_dp]*18 + [ctypes.c_double, ctypes.c_ulonglong, c_dp]
def dp(a): return np.ascontiguousarray(a, dtype=np.float64).ctypes.data_as(c_dp)

emp = np.load(os.path.join(HERE, "empirical_data_compact.npz"))
L_bcd = emp["L_bcd"].astype(float); P_bcd = emp["P_bcd"].astype(float); xs_bcd = emp["xs_bcd"].astype(float)
lines_d = [l.strip() for l in open(os.path.join(HERE, "figr_fly_xntg.txt")) if l.strip()]
A_fly = np.array([float(x) for l in lines_d[4:] for x in l.split()]).reshape(7, 9, 58)
tt_fly = np.array([0.00, 3.125, 9.375, 15.625, 21.875, 28.125, 34.375, 40.625, 46.875])
xs_58 = np.linspace(0.35, 0.92, 58)
L_mean = float(L_bcd.mean())

bcd_on58 = np.array([np.interp(xs_58, xs_bcd, P_bcd[e]) for e in range(len(L_bcd))])
mb_m = xs_58 <= 0.85
coef_b = np.linalg.lstsq(np.vstack([bcd_on58.mean(0)[mb_m], np.ones(mb_m.sum())]).T, A_fly[4, 0, mb_m], rcond=None)[0]
bcd_emp_fly = np.maximum(0.0, coef_b[0] * bcd_on58 + coef_b[1])
dlnL_b = (L_bcd - L_mean) / L_mean
dbcd_emp = np.ascontiguousarray((dlnL_b @ (bcd_emp_fly - bcd_emp_fly.mean(0)[None, :])) / (dlnL_b @ dlnL_b), np.float64)

dt = 0.0625; t_max = 46.875; ns = int(round(t_max / dt))
t_g = np.linspace(0, t_max, ns + 1); t_m = t_g[:-1] + 0.5 * dt
def it(arr, ts):
    out = np.empty((len(ts), 58))
    for j, t in enumerate(ts):
        if t <= 0: out[j] = arr[0]
        elif t >= t_max: out[j] = arr[-1]
        else:
            k = np.searchsorted(tt_fly, t) - 1; w = (t - tt_fly[k]) / (tt_fly[k + 1] - tt_fly[k])
            out[j] = (1 - w) * arr[k] + w * arr[k + 1]
    return np.ascontiguousarray(out)
ss = np.array([int(round(t / dt)) for t in tt_fly], np.int32)
G58 = dict(Nx=58, dt=dt, n_steps=ns, save_steps=ss, xs=xs_58,
           V0=np.ascontiguousarray(A_fly[:4, 0]), bcd=np.ascontiguousarray(A_fly[4, 0]),
           cad_g=it(A_fly[5], t_g), cad_m=it(A_fly[5], t_m), tll_g=it(A_fly[6], t_g), tll_m=it(A_fly[6], t_m))

M_full = np.ones((4, 4), np.float64); M_diag = np.eye(4, dtype=np.float64); M_zero = np.zeros((4, 4), np.float64)
Z0 = np.zeros((4, 58))
pol23 = json.load(open(os.path.join(HERE, "manu23_polished.json")))
scR1b = json.load(open(os.path.join(HERE, "scaled_circuits_R1b.json")))

def gp(c):
    return (np.array(c["R"], np.float64), np.array(c["T"], np.float64), np.array(c["m_bcd"], np.float64),
            np.array(c["E_cad"], np.float64), np.array(c["E_tll"], np.float64), np.array(c["h"], np.float64),
            np.array(c["D"], np.float64), np.log(2.0) / np.array(c["t_half"], np.float64))

def solve_nl(c):
    R, T, mb, Ec, Et, h, D, lam = gp(c)
    V_out = np.empty((9, 4, 58)); ag = np.empty((ns + 1, 4, 58)); am = np.empty((ns, 4, 58))
    lib.integrate_nonlinear(58, ns, dt, 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(G58["V0"]), dp(G58["bcd"]), dp(G58["cad_g"]), dp(G58["cad_m"]), dp(G58["tll_g"]), dp(G58["tll_m"]),
        NULL_DP, NULL_DP, 9, ss.ctypes.data_as(c_ip), dp(V_out), dp(ag), dp(am))
    return V_out.transpose(1, 0, 2), ag, am

def solve_tan(c, Vbg, Vbm, M, S0, dbcd=None, dcad_g=None, dcad_m=None, dtll_g=None, dtll_m=None, d_diff=0.0):
    R, T, mb, Ec, Et, h, D, lam = gp(c)
    S_out = np.empty((9, 4, 58))
    lib.integrate_tangent(58, ns, dt, 1.0, d_diff, dp(R), dp(T), dp(M), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(S0), dp(Vbg), dp(Vbm), dp(G58["bcd"]), dp(G58["cad_g"]), dp(G58["cad_m"]), dp(G58["tll_g"]), dp(G58["tll_m"]),
        dp(dbcd) if dbcd is not None else NULL_DP, dp(dcad_g) if dcad_g is not None else NULL_DP, dp(dcad_m) if dcad_m is not None else NULL_DP,
        dp(dtll_g) if dtll_g is not None else NULL_DP, dp(dtll_m) if dtll_m is not None else NULL_DP,
        9, ss.ctypes.data_as(c_ip), dp(S_out))
    return S_out.transpose(1, 0, 2)

def d_warp(prof, mode):
    dp_dx = np.gradient(prof, xs_58, axis=-1)
    return np.ascontiguousarray(xs_58 * dp_dx if mode == "ant" else -(1.0 - xs_58) * dp_dx, np.float64)

dcg_a, dcm_a = d_warp(G58["cad_g"], "ant"), d_warp(G58["cad_m"], "ant")
dtg_p, dtm_p = d_warp(G58["tll_g"], "post"), d_warp(G58["tll_m"], "post")
S0_p = np.ascontiguousarray(np.vstack([d_warp(G58["V0"][0], "post"), np.zeros((3, 58))]))

# =====================================================================
# 1. POINT 1 ROBUSTNESS: M_zero (zero gap feedback) & per-gene breakdown
# =====================================================================
print("=== 1. POINT 1: M_zero vs M_diag vs M_full & PER-GENE BREAKDOWN ===")
gnames = ["Hb", "Kr", "Gt", "Kni"]
nrms = lambda a: float(np.sqrt(np.mean(a ** 2)))
p1_robust = {}
for flbl, fam in [("Scaled_R1b", scR1b), ("POL23", pol23)]:
    s0_all, s0_mat, canc_m0 = [], [], []
    per_gene = {g: {"nc_rms": [], "full_rms": [], "m0_rms": [], "nc_cancel": []} for g in gnames}
    for cid, c in sorted(fam.items()):
        _, Vbg, Vbm = solve_nl(c)
        # M_zero (zero gap feedback, no self-regulation either)
        s0_t = solve_tan(c, Vbg, Vbm, M_zero, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:, -1]
        s0_b = solve_tan(c, Vbg, Vbm, M_zero, Z0, dbcd=dbcd_emp)[:, -1]
        s0_c = solve_tan(c, Vbg, Vbm, M_zero, Z0, dcad_g=dcg_a, dcad_m=dcm_a)[:, -1]
        s0_y = solve_tan(c, Vbg, Vbm, M_zero, Z0, dtll_g=dtg_p, dtll_m=dtm_p)[:, -1]
        s0_m = solve_tan(c, Vbg, Vbm, M_zero, S0_p)[:, -1]
        s0_all.append(nrms(s0_t)); s0_mat.append(nrms(s0_b + s0_c + s0_y + s0_m))
        canc_m0.append(100.0 * (1.0 - nrms(s0_b + s0_c + s0_y + s0_m) / (nrms(s0_b) + nrms(s0_c) + nrms(s0_y) + nrms(s0_m))))
        # M_diag and M_full per gene
        sf = solve_tan(c, Vbg, Vbm, M_full, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:, -1]
        sn = solve_tan(c, Vbg, Vbm, M_diag, S0_p, dbcd_emp, dcg_a, dcm_a, dtg_p, dtm_p, -2.0)[:, -1]
        snb = solve_tan(c, Vbg, Vbm, M_diag, Z0, dbcd=dbcd_emp)[:, -1]
        snc = solve_tan(c, Vbg, Vbm, M_diag, Z0, dcad_g=dcg_a, dcad_m=dcm_a)[:, -1]
        sny = solve_tan(c, Vbg, Vbm, M_diag, Z0, dtll_g=dtg_p, dtll_m=dtm_p)[:, -1]
        snm = solve_tan(c, Vbg, Vbm, M_diag, S0_p)[:, -1]
        for gi, gn in enumerate(gnames):
            per_gene[gn]["nc_rms"].append(nrms(sn[gi]))
            per_gene[gn]["full_rms"].append(nrms(sf[gi]))
            per_gene[gn]["m0_rms"].append(nrms(s0_t[gi]))
            den = nrms(snb[gi]) + nrms(snc[gi]) + nrms(sny[gi]) + nrms(snm[gi])
            per_gene[gn]["nc_cancel"].append(100.0 * (1.0 - nrms(snb[gi] + snc[gi] + sny[gi] + snm[gi]) / (den + 1e-12)))
    p1_robust[flbl] = dict(
        rms_s_mzero_with_diff=round(float(np.median(s0_all)), 2),
        rms_s_mzero_mat_only=round(float(np.median(s0_mat)), 2),
        mat_cancel_mzero_pct=round(float(np.median(canc_m0)), 2),
        per_gene={gn: dict(
            mzero_rms=round(float(np.median(v["m0_rms"])), 2),
            nocross_rms=round(float(np.median(v["nc_rms"])), 2),
            full_rms=round(float(np.median(v["full_rms"])), 2),
            cross_atten_pct=round(100.0 * (1.0 - float(np.median(v["full_rms"])) / float(np.median(v["nc_rms"]))), 1),
            mat_cancel_nocross_pct=round(float(np.median(v["nc_cancel"])), 1),
        ) for gn, v in per_gene.items()},
    )
    print(f"  {flbl}: M_zero rms|s|={p1_robust[flbl]['rms_s_mzero_with_diff']} (mat_only={p1_robust[flbl]['rms_s_mzero_mat_only']}), MatCancel_Mzero={p1_robust[flbl]['mat_cancel_mzero_pct']}%")
    for gn in gnames:
        g = p1_robust[flbl]["per_gene"][gn]
        print(f"    {gn:3s}: M0={g['mzero_rms']:6.1f} NC={g['nocross_rms']:6.1f} Full={g['full_rms']:6.1f} (CrossAtten={g['cross_atten_pct']:+5.1f}%, MatNC={g['mat_cancel_nocross_pct']:4.1f}%)")

# =====================================================================
# SHARED STOCHASTIC / COPULA / KSG HELPERS
# =====================================================================
def adaptive_bins(L, nL):
    s = np.sort(L); cuts = s[np.ceil(np.arange(1, nL + 1) * len(L) / nL).astype(int) - 1]
    qL = np.zeros(len(L), dtype=int)
    for b in range(1, nL): qL[(L > cuts[b - 1]) & (L <= cuts[b])] = b
    return qL

def wishart_bias(n, d):
    return 0.5 / np.log(2.0) * (np.sum(digamma(0.5 * (n - np.arange(1, d + 1)))) - d * np.log(0.5 * n))

def normal_scores(X):
    N, Nx, d = X.shape; Z = np.empty_like(X)
    for j in range(Nx):
        for g in range(d):
            Z[:, j, g] = ndtri(rankdata(X[:, j, g], method="average") / (N + 1.0))
    return Z

def wbc_decomp(X, L, nL=5, copula=True):
    Xf = normal_scores(X) if copula else X
    N, M, d = Xf.shape
    qL = adaptive_bins(L, nL); mu = Xf.mean(0); Xc = Xf - mu[None, :, :]
    Ca = np.einsum("nmi,nmj->mij", Xc, Xc) / N; Cw = np.zeros((M, d, d))
    ldq = np.zeros(M); ldq_d = np.zeros(M); nq, pq = [], []
    for q in range(nL):
        mq = (qL == q); nqi = int(mq.sum()); pqi = nqi / N; nq.append(nqi); pq.append(pqi)
        Xq = Xf[mq]; Xqc = Xq - Xq.mean(0)[None, :, :]
        Cq = np.einsum("nmi,nmj->mij", Xqc, Xqc) / nqi; Cw += pqi * Cq
        _, l = np.linalg.slogdet(Cq + 1e-15 * np.eye(d)[None, :, :]); ldq += pqi * 0.5 * l / np.log(2)
        ldq_d += pqi * 0.5 * np.sum(np.log2(np.maximum(np.diagonal(Cq, axis1=1, axis2=2), 1e-15)), axis=1)
    _, la = np.linalg.slogdet(Ca + 1e-15 * np.eye(d)[None, :, :]); _, lw = np.linalg.slogdet(Cw + 1e-15 * np.eye(d)[None, :, :])
    lw_d = 0.5 * np.sum(np.log2(np.maximum(np.diagonal(Cw, axis1=1, axis2=2), 1e-15)), axis=1)
    ba = wishart_bias(N, d); bq = np.array([wishart_bias(n, d) for n in nq]); pqa = np.array(pq)
    bw = 0.5 / np.log(2) * (np.sum(digamma(0.5 * (N - nL + 1 - np.arange(1, d + 1)))) - d * np.log(0.5 * N))
    bq1 = np.array([d * wishart_bias(n, 1) for n in nq])
    bw1 = d * (0.5 / np.log(2) * (digamma(0.5 * (N - nL)) - np.log(0.5 * N)))
    dm = float(np.mean(0.5 * (la - lw) / np.log(2) - (ba - bw)))
    dv = float(np.mean(0.5 * lw / np.log(2) - ldq - (bw - np.sum(pqa * bq))))
    dvm = float(np.mean(lw_d - ldq_d - (bw1 - np.sum(pqa * bq1))))
    return dict(tot=round(dm + dv, 5), mean=round(dm, 5), var=round(dv, 5), var_marg=round(dvm, 5), var_corr=round(dv - dvm, 5))

def ksg10_fast(X, L, k=10):
    N, M, d = X.shape
    rng = np.random.default_rng(0)
    ys = ((L - L.mean()) / L.std())[:, None] + 1e-10 * rng.standard_normal((N, 1))
    y1 = ys[:, 0]; y_s = np.sort(y1)
    vals = []
    for i in range(M):
        Xi = X[:, i, :]
        Xs = (Xi - Xi.mean(0)) / (Xi.std(0) + 1e-12) + 1e-10 * rng.standard_normal(Xi.shape)
        Z = np.hstack([Xs, ys])
        eps = cKDTree(Z).query(Z, k=k + 1, p=np.inf)[0][:, -1] - 1e-15
        ny = np.searchsorted(y_s, y1 + eps, side="right") - np.searchsorted(y_s, y1 - eps, side="left") - 1
        nx = np.array([len(cKDTree(Xs).query_ball_point(Xs[j], r=eps[j], p=np.inf)) - 1 for j in range(N)])
        vals.append((digamma(k) + digamma(N) - np.mean(digamma(nx + 1) + digamma(ny + 1))) / np.log(2.0))
    return float(np.mean(vals))

B_SPECS = [
    ("Hb_ant_post", 0, 0.36, 0.58, "down"), ("Kr_ant", 1, 0.36, 0.54, "up"),
    ("Kr_post", 1, 0.48, 0.68, "down"),     ("Kni_ant", 3, 0.50, 0.66, "up"),
    ("Kni_post", 3, 0.58, 0.78, "down"),    ("Gt_post_ant", 2, 0.56, 0.76, "up"),
    ("Gt_post_post", 2, 0.70, 0.88, "down"),("Hb_post_ant", 0, 0.70, 0.88, "up"),
]
def ext_bdry(p, x0, x1, d):
    m = (xs_58 >= x0) & (xs_58 <= x1); pp = p[m]; xx = xs_58[m]
    if pp.max() - pp.min() < 15.0: return np.nan
    th = 0.5 * (pp.max() + pp.min())
    for k in range(len(pp) - 1):
        if d == "down" and pp[k] >= th and pp[k + 1] < th: return float(xx[k] + (th - pp[k]) / (pp[k + 1] - pp[k]) * (xx[k + 1] - xx[k]))
        if d == "up" and pp[k] <= th and pp[k + 1] > th: return float(xx[k] + (th - pp[k]) / (pp[k + 1] - pp[k]) * (xx[k + 1] - xx[k]))
    return np.nan

def sim_chunked(c, Vbg, Vbm, M_mask, joint_mat, L_sub, bcd_all, seed=42, sigma_int=2.5, chunk=500):
    R, T, mb, Ec, Et, h, D, lam = gp(c); N_sim = len(L_sub)
    out = np.empty((N_sim, 4, 58))
    vr_g = NULL_DP if np.all(M_mask == 1.0) else dp(Vbg); vr_m = NULL_DP if np.all(M_mask == 1.0) else dp(Vbm)
    for s0 in range(0, N_sim, chunk):
        s1 = min(N_sim, s0 + chunk); nc = s1 - s0; rr = L_sub[s0:s1] / L_mean
        V0_ens = np.repeat(G58["V0"][None, :, :], nc, 0)
        cg_ens = np.repeat(G58["cad_g"][None, :, :], nc, 0); cm_ens = np.repeat(G58["cad_m"][None, :, :], nc, 0)
        tg_ens = np.repeat(G58["tll_g"][None, :, :], nc, 0); tm_ens = np.repeat(G58["tll_m"][None, :, :], nc, 0)
        if joint_mat:
            for e in range(nc):
                r = rr[e]
                xq_p = np.clip(1.0 - (1.0 - xs_58) * r, xs_58[0], xs_58[-1])
                V0_ens[e, 0] = np.interp(xq_p, xs_58, G58["V0"][0])
                xq_a = np.clip(xs_58 * r, xs_58[0], xs_58[-1])
                ia = np.clip(np.searchsorted(xs_58, xq_a) - 1, 0, 56); wa = (xq_a - xs_58[ia]) / (xs_58[ia + 1] - xs_58[ia])
                cg_ens[e] = (1 - wa)[None, :] * G58["cad_g"][:, ia] + wa[None, :] * G58["cad_g"][:, ia + 1]
                cm_ens[e] = (1 - wa)[None, :] * G58["cad_m"][:, ia] + wa[None, :] * G58["cad_m"][:, ia + 1]
                ip = np.clip(np.searchsorted(xs_58, xq_p) - 1, 0, 56); wp = (xq_p - xs_58[ip]) / (xs_58[ip + 1] - xs_58[ip])
                tg_ens[e] = (1 - wp)[None, :] * G58["tll_g"][:, ip] + wp[None, :] * G58["tll_g"][:, ip + 1]
                tm_ens[e] = (1 - wp)[None, :] * G58["tll_m"][:, ip] + wp[None, :] * G58["tll_m"][:, ip + 1]
        ds_ens = np.ascontiguousarray(rr ** (-2.0), np.float64); out_c = np.empty((nc, 4, 58))
        lib.simulate_ensemble(nc, 58, ns, dt, dp(R), dp(T), dp(M_mask), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
            dp(ds_ens), dp(V0_ens), dp(np.ascontiguousarray(bcd_all[s0:s1], np.float64)), dp(cg_ens), dp(cm_ens), dp(tg_ens), dp(tm_ens),
            vr_g, vr_m, sigma_int, ctypes.c_ulonglong(seed + 100003 * s0), dp(out_c))
        out[s0:s1] = out_c
    Xn = out.transpose(0, 2, 1).copy()
    for g in range(4):
        m = Xn[:, :, g].mean(0); sp = max(m.max() - m.min(), 1e-6); Xn[:, :, g] = (Xn[:, :, g] - m.min()) / sp
    trC = float(np.mean(np.sum(np.var(Xn, axis=0), axis=1)))
    dl = (L_sub - L_sub.mean()) / L_sub.mean()
    Ss, sds = [], []
    for _, gi, x0, x1, dr in B_SPECS:
        xb = np.array([ext_bdry(out[e, gi], x0, x1, dr) for e in range(N_sim)])
        v = np.isfinite(xb)
        if v.sum() > N_sim // 2:
            Ss.append(float(np.dot(dl[v], xb[v] - xb[v].mean()) / np.dot(dl[v], dl[v])))
            sds.append(float(xb[v].std()))
    return Xn, dict(tr_C=round(trC, 5), rms_S=round(float(np.sqrt(np.mean(np.array(Ss) ** 2))), 4),
                    bdry_SD_pct=round(100.0 * float(np.mean(sds)), 3))

# =====================================================================
# 2. POINT 2a: INTRINSIC NOISE SWEEP + BIN CONVERGENCE + KSG ON FRESH BCD (N=2000)
# =====================================================================
print("\n=== 2. POINT 2a: INTRINSIC-NOISE SWEEP (sigma_int=0,1,2.5,5) & BIN CONVERGENCE (Fresh Bcd N=2000) ===")
mu_b0 = bcd_emp_fly.mean(0)
resid_b = bcd_emp_fly - (mu_b0[None, :] + np.outer(dlnL_b, dbcd_emp))
cov_b = (resid_b.T @ resid_b) / (len(L_bcd) - 1)
eig_vb, eig_ub = np.linalg.eigh(cov_b); eig_vb = np.maximum(eig_vb, 0.0)
L_chol_b = eig_ub @ np.diag(np.sqrt(eig_vb))
rng = np.random.default_rng(7000)
L_fr = np.clip(rng.normal(L_mean, L_bcd.std(ddof=1), size=2000), L_bcd.min(), L_bcd.max())
B_fr = np.maximum(0.0, mu_b0[None, :] + np.outer((L_fr - L_mean) / L_mean, dbcd_emp) + rng.standard_normal((2000, 58)) @ L_chol_b.T)

c007 = scR1b["007"]; _, Vbg0, Vbm0 = solve_nl(c007)
noise_sweep = {}
bin_conv_fresh = {}
for sig in [0.0, 1.0, 2.5, 5.0]:
    rec_s = {}
    for tag, Mm in [("JointMat_NoCross", M_diag), ("JointMat_FullCross", M_full)]:
        Xn, stat = sim_chunked(c007, Vbg0, Vbm0, Mm, True, L_fr, B_fr, seed=9100 + int(10 * sig), sigma_int=sig)
        cop = wbc_decomp(Xn, L_fr, 5, copula=True)
        entry = dict(cop=cop, **stat)
        if sig == 2.5:
            entry["ksg10"] = round(ksg10_fast(Xn, L_fr, k=10), 5)
            bin_conv_fresh[tag] = {str(nL): wbc_decomp(Xn, L_fr, nL, copula=True) for nL in [4, 5, 8, 10]}
        rec_s[tag] = entry
        print(f"  sigma={sig:3.1f} {tag:18s}: Cop M={cop['mean']:.4f} V={cop['var']:.4f} [marg={cop['var_marg']:.4f}, corr={cop['var_corr']:.4f}] | bdry_SD={stat['bdry_SD_pct']:.2f}% tr(C)={stat['tr_C']:.4f}")
    noise_sweep[str(sig)] = rec_s

# =====================================================================
# 3. POINT 2b: PARAMETRIC NONLINEAR EXPONENTIAL FRESH-BCD GENERATOR (N=2000, all 4 cells)
# =====================================================================
print("\n=== 3. POINT 2b: PARAMETRIC NONLINEAR EXPONENTIAL FRESH-BCD GENERATOR (N=2000, 4 cells) ===")
# Fit per-embryo exponential A_e * exp(-xs * L_e / lam_e) + bg_e on empirical Bcd
# Using log-linear fit on [0.35, 0.72] where Bcd > 10 a.u.
logA_list, loglam_list, bg_list = [], [], []
m_fit = (xs_58 >= 0.35) & (xs_58 <= 0.70)
for e in range(len(L_bcd)):
    bg = float(np.median(bcd_emp_fly[e, xs_58 >= 0.82]))
    y = np.maximum(bcd_emp_fly[e, m_fit] - bg, 1.0)
    p = np.polyfit(xs_58[m_fit] * L_bcd[e], np.log(y), 1)
    lam_e = np.clip(-1.0 / min(p[0], -1e-4), 40.0, 200.0)
    logA_list.append(float(p[1])); loglam_list.append(float(np.log(lam_e))); bg_list.append(bg)
pars = np.column_stack([L_bcd, logA_list, loglam_list, bg_list])
mu_p = pars.mean(0); cov_p = np.cov(pars.T)
# Empirical residual covariance around per-embryo exponential fit
B_exp_fit = np.array([np.exp(logA_list[e]) * np.exp(-xs_58 * L_bcd[e] / np.exp(loglam_list[e])) + bg_list[e] for e in range(len(L_bcd))])
res_exp = bcd_emp_fly - B_exp_fit
cov_re = (res_exp.T @ res_exp) / (len(L_bcd) - 1)
ev_re, eu_re = np.linalg.eigh(cov_re); L_re = eu_re @ np.diag(np.sqrt(np.maximum(ev_re, 0.0)))

rng_p = np.random.default_rng(7777)
draw_p = rng_p.multivariate_normal(mu_p, cov_p, size=2000)
L_par = np.clip(draw_p[:, 0], L_bcd.min(), L_bcd.max())
A_par = np.exp(draw_p[:, 1]); lam_par = np.clip(np.exp(draw_p[:, 2]), 40.0, 200.0); bg_par = np.maximum(0.0, draw_p[:, 3])
B_par = np.maximum(0.0, A_par[:, None] * np.exp(-xs_58[None, :] * L_par[:, None] / lam_par[:, None]) + bg_par[:, None] + rng_p.standard_normal((2000, 58)) @ L_re.T)
inp_par = wbc_decomp(B_par[:, :, None], L_par, 5, copula=True)
print(f"  Parametric Bcd input (N=2000): Cop M={inp_par['mean']:.4f}, V={inp_par['var']:.4f}")
param_bcd_2x2 = {"input_bcd_cop": inp_par}
for tag, jm, Mm in [("BcdOnly_NoCross", False, M_diag), ("JointMat_NoCross", True, M_diag),
                    ("BcdOnly_FullCross", False, M_full), ("JointMat_FullCross", True, M_full)]:
    Xn, stat = sim_chunked(c007, Vbg0, Vbm0, Mm, jm, L_par, B_par, seed=9500, sigma_int=2.5)
    cop = wbc_decomp(Xn, L_par, 5, copula=True)
    param_bcd_2x2[tag] = dict(cop=cop, **stat)
    print(f"  {tag:18s}: Cop tot={cop['tot']:.4f} (M={cop['mean']:.4f}, V={cop['var']:.4f} [marg={cop['var_marg']:.4f}, corr={cop['var_corr']:.4f}]) | rms|S|={stat['rms_S']:.4f} bdry_SD={stat['bdry_SD_pct']:.2f}%")

# =====================================================================
# 4. PETKOVA MUTANT-ONLY SPATIAL RMSE DECOMPOSITION & CAUSAL 3-PARAM SWAP
# =====================================================================
print("\n=== 4. PETKOVA MUTANT-ONLY SPATIAL RMSE & CAUSAL SWAP (E_cad[Gt], E_tll[Gt], T[Hb<-Gt]) ===")
cad_u_g = np.repeat(np.max(G58["cad_g"], 1, keepdims=True), 58, 1)
cad_u_m = np.repeat(np.max(G58["cad_m"], 1, keepdims=True), 58, 1)
mhb_u = np.full(58, G58["V0"][0, 0])
PAT_MUTS = ["etsl", "osk", "bcdE1", "bcd_tsl", "bcd_osk", "bcd_only"]

def _solve_mut(c, mn):
    R, T, mb, Ec, Et, h, D, lam = gp(c)
    V0m = G58["V0"].copy(); bm = G58["bcd"].copy()
    cgm = G58["cad_g"].copy(); cmm = G58["cad_m"].copy()
    tgm = G58["tll_g"].copy(); tmm = G58["tll_m"].copy()
    if mn == "etsl": tgm[:] = 0; tmm[:] = 0
    elif mn == "osk": V0m[0] = mhb_u
    elif mn == "bcdE1": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] *= 0.5
    elif mn == "bcd_tsl": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; tgm[:] = 0; tmm[:] = 0; V0m[0] *= 0.5
    elif mn == "bcd_osk": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] = mhb_u * 0.5
    elif mn == "bcd_only": tgm[:] = 0; tmm[:] = 0; V0m[0] *= 0.5
    V_out = np.empty((9, 4, 58))
    lib.integrate_nonlinear(58, ns, dt, 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(D), dp(lam),
        dp(V0m), dp(bm), dp(cgm), dp(cmm), dp(tgm), dp(tmm), NULL_DP, NULL_DP, 9, ss.ctypes.data_as(c_ip), dp(V_out), NULL_DP, NULL_DP)
    return V_out.transpose(1, 0, 2)[:, -1]

def _eval_fam_pet(fam):
    Vw = np.median([_solve_mut(c, "wt") for c in fam.values()], 0)
    wmin, wmax = Vw.min(1, keepdims=True), Vw.max(1, keepdims=True)
    return {mn: (np.median([_solve_mut(c, mn) for c in fam.values()], 0) - wmin) / (wmax - wmin) for mn in PAT_MUTS}

sc_swap = {}
for cid, c in scR1b.items():
    cs = copy.deepcopy(c); cp = pol23[cid]
    cs["E_cad"][2] = cp["E_cad"][2]; cs["E_tll"][2] = cp["E_tll"][2]; cs["T"][0][2] = cp["T"][0][2]
    sc_swap[cid] = cs

pred_pol, pred_sc, pred_sw = _eval_fam_pet(pol23), _eval_fam_pet(scR1b), _eval_fam_pet(sc_swap)
m_mid = xs_58 < 0.75; m_pos = xs_58 >= 0.75
pet_causal = {}
for mn in PAT_MUTS:
    e = emp[f"pet_{mn}_norm"].astype(float)
    rm_full_pol = [round(float(np.sqrt(np.mean((e[g] - pred_pol[mn][g]) ** 2))), 3) for g in range(4)]
    rm_full_sc  = [round(float(np.sqrt(np.mean((e[g] - pred_sc[mn][g]) ** 2))), 3) for g in range(4)]
    rm_full_sw  = [round(float(np.sqrt(np.mean((e[g] - pred_sw[mn][g]) ** 2))), 3) for g in range(4)]
    rm_mid_pol  = [round(float(np.sqrt(np.mean((e[g, m_mid] - pred_pol[mn][g, m_mid]) ** 2))), 3) for g in range(4)]
    rm_mid_sc   = [round(float(np.sqrt(np.mean((e[g, m_mid] - pred_sc[mn][g, m_mid]) ** 2))), 3) for g in range(4)]
    rm_pos_pol  = [round(float(np.sqrt(np.mean((e[g, m_pos] - pred_pol[mn][g, m_pos]) ** 2))), 3) for g in range(4)]
    rm_pos_sc   = [round(float(np.sqrt(np.mean((e[g, m_pos] - pred_sc[mn][g, m_pos]) ** 2))), 3) for g in range(4)]
    pet_causal[mn] = dict(
        full_rmse=dict(POL23=rm_full_pol, POL23_mean=round(float(np.mean(rm_full_pol)), 3),
                       Scaled_R1b=rm_full_sc, Scaled_R1b_mean=round(float(np.mean(rm_full_sc)), 3),
                       Scaled_R1b_3param_swap=rm_full_sw, Scaled_R1b_3param_swap_mean=round(float(np.mean(rm_full_sw)), 3)),
        mid_trunk_035_074=dict(POL23_Hb=rm_mid_pol[0], POL23_mean=round(float(np.mean(rm_mid_pol)), 3),
                               Scaled_R1b_Hb=rm_mid_sc[0], Scaled_R1b_mean=round(float(np.mean(rm_mid_sc)), 3)),
        posterior_075_092=dict(POL23_Hb=rm_pos_pol[0], POL23_mean=round(float(np.mean(rm_pos_pol)), 3),
                               Scaled_R1b_Hb=rm_pos_sc[0], Scaled_R1b_mean=round(float(np.mean(rm_pos_sc)), 3)),
    )
    print(f"  {mn:9s}: Hb RMSE POL23={rm_full_pol[0]:.3f} | ScR1b={rm_full_sc[0]:.3f} (mid={rm_mid_sc[0]:.3f}, post={rm_pos_sc[0]:.3f}) -> 3p-swap={rm_full_sw[0]:.3f} | mean={np.mean(rm_full_sc):.3f}->{np.mean(rm_full_sw):.3f}")

out = dict(
    point1_mzero_and_per_gene=p1_robust,
    point2_noise_sweep_fresh_N2000=noise_sweep,
    point2_fresh_bin_convergence_N2000=bin_conv_fresh,
    point2_parametric_exp_fresh_bcd_N2000=param_bcd_2x2,
    petkova_spatial_and_causal_3param_swap=pet_causal,
    elapsed_sec=round(time.time() - t0, 2),
)
json.dump(out, open(os.path.join(HERE, "robustness_summary.json"), "w"), indent=2)
print(f"\nverify_robustness.py finished in {out['elapsed_sec']}s -> robustness_summary.json")
