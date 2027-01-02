#!/usr/bin/env python3
"""
fit_circuits.py — Self-contained, sign-preserving circuit-fitting pipeline for PC-001156.

Implements and verifies all fitted parameter ensembles in this submission from the raw
published inputs (manu23_circuits.json, figr_fly_xntg.txt, empirical_data_compact.npz):

  1. FlyEx WT polishing (manu23_circuits.json -> manu23_polished.json):
     - Objective: nonlinear least-squares residual r_WT(theta) = vec(V(theta; T1..T8) - V_FlyEx(T1..T8))
       across 4 gap genes x 8 nc14 timepoints (T1..T8) x 58 trunk nuclei (1,856 residuals).
     - Free parameters (40): R (4), T (16), m_bcd (4), E_cad (4), E_tll (4), D (4), t_half (4);
       threshold offsets h = [-2.5, -2.5, -2.5, -2.5] held fixed at Manu et al.'s published value.
     - Bounds: R in [5, 25], D in [0.001, 0.40], t_half in [2, 30]; every nonzero regulatory entry
       in T, m_bcd, E_cad, E_tll is box-constrained to preserve its exact published sign
       (entries > 0 in [0, max(1, 5|v0|)]; entries < 0 in [min(-1, -5|v0|), 0]; exact zeros in [-0.1, 0.1]).
     - Optimizer: scipy.optimize.least_squares(..., method="trf", x_scale="jac",
       ftol=1e-5, xtol=1e-5, max_nfev=60), RK4 dt = 0.0625 min.

  2. Joint WT + tangent scale-invariance fitting (manu23_polished.json -> scaled_circuits_R1b/R3b):
     - Objective: concatenated residual vector
         r(theta) = [ vec(V(theta; T1..T8) - V_FlyEx(T1..T8)),
                      w_s * vec(s(theta; T6..T8)) ],   w_s = 0.35,
       where s(theta; t) = dV/d(ln L) is the exact tangent-linear response integrated under
       R1b (empirical Nikolic Bcd + anterior Cad + posterior Tll + posterior mHb + D/L^2)
       or R3b (empirical Nikolic Bcd + D/L^2 only).
     - Free parameters (40): same 40 parameters with h = [-2.5]*4 fixed.
     - Bounds: R in [5, 30], D in [0.001, 0.45], t_half in [2, 30]; strict zero-flip sign-preserving
       bounds on all entries of T, m_bcd, E_cad, E_tll (zeros held at 0).
     - Optimizer: scipy.optimize.least_squares(..., method="trf", x_scale="jac",
       ftol=1e-6, xtol=1e-6, max_nfev=80), RK4 dt = 0.0625 min.
     - Selection of the 5 scale-invariant circuits:
       Five Manu et al. (2009) circuit IDs (007, 013, 042, 071, 101) were chosen as a stratified
       subset spanning the sorted circuit ID range (first ID 007 through last ID 101) within the
       low-RMS polished ensemble (WT RMS 9.01-9.13) and preserving both Gt<-Kni (T[2,3]) sign
       variants in Manu's Table S3 (three with T[2,3] >= 0: 007, 042, 071; two with T[2,3] < 0:
       013, 101). In --mode verify, five additional held-out IDs (011, 026, 051, 065, 083) are also
       refitted under R1b to verify that the scaling mechanism is independent of ID selection.

  3. Feedforward nulls (FF_no_gap_T0.json, FF_self_only_Tdiag.json):
     - Objective: FlyEx WT T1..T8 residuals with T_ab = 0 (28 params) or T_ab = 0 for a != b (32 params).
     - Bounds: R in [1, 35], m_bcd/E_cad/E_tll in [-1, 1], h in [-15, 15], D in [0, 0.5],
       lam = ln(2)/t_half in [0.01, 0.5] (t_half <= 69.31 min), diag(T) in [-1, 1].
     - Optimizer: scipy.optimize.least_squares(..., method="trf", x_scale="jac",
       ftol=1e-5, xtol=1e-5, max_nfev=100), initialized from POL23 circuit 007.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 fit_circuits.py --mode verify

Flags:
  --mode verify   Refit the 5 selected R1b circuits, 5 held-out R1b circuits, 007 R3b,
                  007 WT polish, and both FF nulls; write fit_verification.json (does not
                  overwrite shipped circuit JSONs).
  --mode all      Refit all 23 polished circuits, 5 R1b, 5 R3b, and both FF nulls into --out-dir.
  --max-nfev N    Override max_nfev for R1b/R3b TRF fits (default: 60 in verify, 80 in all).
  --out-dir DIR   Output directory for newly fitted JSON files (default: refit_out).
"""
import argparse, ctypes, json, os, subprocess, time
import numpy as np
from scipy.optimize import least_squares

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
def dp(a): return np.ascontiguousarray(a, dtype=np.float64).ctypes.data_as(c_dp)

SELECTED_5 = ["007", "013", "042", "071", "101"]
HELDOUT_5  = ["011", "026", "051", "065", "083"]

def load_data():
    emp = np.load(os.path.join(HERE, "empirical_data_compact.npz"))
    L_bcd = emp["L_bcd"].astype(float); P_bcd = emp["P_bcd"].astype(float); xs_bcd = emp["xs_bcd"].astype(float)
    pet_keys = ["wt", "etsl", "osk", "bcdE1", "bcd_tsl", "bcd_osk", "bcd_only", "bcd_nos_tsl"]
    pet_data = {mn: emp[f"pet_{mn}_norm"].astype(float) for mn in pet_keys}
    pet_N = {mn: int(emp[f"pet_N_{mn}"]) for mn in pet_keys}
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
    def d_warp(prof, mode):
        dp_dx = np.gradient(prof, xs_58, axis=-1)
        return np.ascontiguousarray(xs_58 * dp_dx if mode == "ant" else -(1.0 - xs_58) * dp_dx, np.float64)

    V0 = np.ascontiguousarray(A_fly[:4, 0]); bcd = np.ascontiguousarray(A_fly[4, 0])
    cg = it(A_fly[5], t_g); cm = it(A_fly[5], t_m); tg = it(A_fly[6], t_g); tm = it(A_fly[6], t_m)
    return dict(
        A_fly=A_fly, xs_58=xs_58, dt=dt, ns=ns, ss=ss,
        V0=V0, bcd=bcd, cg=cg, cm=cm, tg=tg, tm=tm,
        dbcd_emp=dbcd_emp,
        dcg_a=d_warp(cg, "ant"), dcm_a=d_warp(cm, "ant"),
        dtg_p=d_warp(tg, "post"), dtm_p=d_warp(tm, "post"),
        S0_p=np.ascontiguousarray(np.vstack([d_warp(V0[0], "post"), np.zeros((3, 58))])),
        Z0=np.zeros((4, 58)),
        pet_data=pet_data,
        pet_N=pet_N,
    )

M_full = np.ones((4, 4), np.float64)
M_diag = np.eye(4, dtype=np.float64)

def pack40(c):
    return np.concatenate([c["R"], np.ravel(c["T"]), c["m_bcd"], c["E_cad"], c["E_tll"], c["D"], c["t_half"]]).astype(np.float64)

def unpack40(x):
    return (x[0:4], x[4:20].reshape(4, 4), x[20:24], x[24:28], x[28:32],
            np.array([-2.5] * 4, np.float64), x[32:36], np.log(2.0) / x[36:40])

def to_circuit_dict(cid_str, x, rms_key, rms_val):
    R, T, mb, Ec, Et, h, D, lam = unpack40(x)
    return {
        "id": cid_str,
        "R": R.tolist(), "T": T.tolist(), "m_bcd": mb.tolist(),
        "E_cad": Ec.tolist(), "E_tll": Et.tolist(), "h": h.tolist(),
        "D": D.tolist(), "t_half": (np.log(2.0) / lam).tolist(),
        rms_key: float(rms_val),
    }

def sign_bounds(x0, R_hi, D_hi, allow_zero_move=False):
    lb = np.full(40, -1.0); ub = np.full(40, 1.0)
    lb[0:4] = 5.0; ub[0:4] = R_hi
    lb[32:36] = 0.001; ub[32:36] = D_hi
    lb[36:40] = 2.0; ub[36:40] = 30.0
    for idx in range(4, 32):
        v = x0[idx]
        if v > 0:
            lb[idx] = 0.0; ub[idx] = max(1.0, 5.0 * v)
        elif v < 0:
            lb[idx] = min(-1.0, 5.0 * v); ub[idx] = 0.0
        else:
            lb[idx] = -0.1 if allow_zero_move else 0.0
            ub[idx] =  0.1 if allow_zero_move else 0.0
    return lb, ub

def polish_one(c_raw, D, max_nfev=60):
    x0 = pack40(c_raw)
    lb, ub = sign_bounds(x0, R_hi=25.0, D_hi=0.40, allow_zero_move=True)
    x0 = np.clip(x0, lb, ub)
    V_out = np.empty((9, 4, 58))
    def resid(x):
        R, T, mb, Ec, Et, h, Df, lam = unpack40(x)
        lib.integrate_nonlinear(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
            dp(D["V0"]), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
            NULL_DP, NULL_DP, 9, D["ss"].ctypes.data_as(c_ip), dp(V_out), NULL_DP, NULL_DP)
        return (V_out.transpose(1, 0, 2)[:, 1:, :] - D["A_fly"][:4, 1:, :]).ravel()
    res = least_squares(resid, x0, bounds=(lb, ub), method="trf", x_scale="jac", ftol=1e-5, xtol=1e-5, max_nfev=max_nfev)
    rms = float(np.sqrt(np.mean(res.fun ** 2)))
    return to_circuit_dict(c_raw.get("id", "pol"), res.x, "rms", rms), res

def fit_scaled_one(cid, c_pol, D, regime="R1b", w_scale=0.35, max_nfev=80):
    x0 = pack40(c_pol)
    lb, ub = sign_bounds(x0, R_hi=30.0, D_hi=0.45, allow_zero_move=False)
    x0 = np.clip(x0, lb, ub)
    V_out = np.empty((9, 4, 58)); ag = np.empty((D["ns"] + 1, 4, 58)); am = np.empty((D["ns"], 4, 58))
    S_out = np.empty((9, 4, 58))
    joint = (regime == "R1b")
    def resid(x):
        R, T, mb, Ec, Et, h, Df, lam = unpack40(x)
        lib.integrate_nonlinear(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
            dp(D["V0"]), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
            NULL_DP, NULL_DP, 9, D["ss"].ctypes.data_as(c_ip), dp(V_out), dp(ag), dp(am))
        V = V_out.transpose(1, 0, 2)
        if joint:
            lib.integrate_tangent(58, D["ns"], D["dt"], 1.0, -2.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
                dp(D["S0_p"]), dp(ag), dp(am), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
                dp(D["dbcd_emp"]), dp(D["dcg_a"]), dp(D["dcm_a"]), dp(D["dtg_p"]), dp(D["dtm_p"]),
                9, D["ss"].ctypes.data_as(c_ip), dp(S_out))
        else:
            lib.integrate_tangent(58, D["ns"], D["dt"], 1.0, -2.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
                dp(D["Z0"]), dp(ag), dp(am), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
                dp(D["dbcd_emp"]), NULL_DP, NULL_DP, NULL_DP, NULL_DP,
                9, D["ss"].ctypes.data_as(c_ip), dp(S_out))
        S = S_out.transpose(1, 0, 2)
        return np.concatenate([(V[:, 1:, :] - D["A_fly"][:4, 1:, :]).ravel(), (w_scale * S[:, 6:, :]).ravel()])
    res = least_squares(resid, x0, bounds=(lb, ub), method="trf", x_scale="jac", ftol=1e-6, xtol=1e-6, max_nfev=max_nfev)
    R, T, mb, Ec, Et, h, Df, lam = unpack40(res.x)
    lib.integrate_nonlinear(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
        dp(D["V0"]), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
        NULL_DP, NULL_DP, 9, D["ss"].ctypes.data_as(c_ip), dp(V_out), dp(ag), dp(am))
    V = V_out.transpose(1, 0, 2)
    rms_wt = float(np.sqrt(np.mean((V[:, 1:, :] - D["A_fly"][:4, 1:, :]) ** 2)))
    return to_circuit_dict(f"{cid}_{regime}", res.x, "rms_wt", rms_wt), res

def eval_circuit_metrics(c, D, regime="R1b"):
    R, T, mb, Ec, Et, h, Df, lam = unpack40(pack40(c))
    V_out = np.empty((9, 4, 58)); ag = np.empty((D["ns"] + 1, 4, 58)); am = np.empty((D["ns"], 4, 58))
    lib.integrate_nonlinear(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
        dp(D["V0"]), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
        NULL_DP, NULL_DP, 9, D["ss"].ctypes.data_as(c_ip), dp(V_out), dp(ag), dp(am))
    V = V_out.transpose(1, 0, 2)
    wt_rms = float(np.sqrt(np.mean((V[:, 1:, :] - D["A_fly"][:4, 1:, :]) ** 2)))
    def tan_t8(Mm, s0, db=None, dcg=None, dcm=None, dtg=None, dtm=None, dd=0.0):
        Sout = np.empty((9, 4, 58))
        lib.integrate_tangent(58, D["ns"], D["dt"], 1.0, dd, dp(R), dp(T), dp(Mm), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
            dp(s0), dp(ag), dp(am), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
            dp(db) if db is not None else NULL_DP, dp(dcg) if dcg is not None else NULL_DP, dp(dcm) if dcm is not None else NULL_DP,
            dp(dtg) if dtg is not None else NULL_DP, dp(dtm) if dtm is not None else NULL_DP,
            9, D["ss"].ctypes.data_as(c_ip), dp(Sout))
        return Sout.transpose(1, 0, 2)[:, -1]
    nrms = lambda a: float(np.sqrt(np.mean(a ** 2)))
    if regime == "R1b":
        Sf  = tan_t8(M_full, D["S0_p"], D["dbcd_emp"], D["dcg_a"], D["dcm_a"], D["dtg_p"], D["dtm_p"], -2.0)
        Snc = tan_t8(M_diag, D["S0_p"], D["dbcd_emp"], D["dcg_a"], D["dcm_a"], D["dtg_p"], D["dtm_p"], -2.0)
        sb = tan_t8(M_diag, D["Z0"], db=D["dbcd_emp"])
        sc = tan_t8(M_diag, D["Z0"], dcg=D["dcg_a"], dcm=D["dcm_a"])
        st = tan_t8(M_diag, D["Z0"], dtg=D["dtg_p"], dtm=D["dtm_p"])
        sm = tan_t8(M_diag, D["S0_p"])
        mc_nc = 100.0 * (1.0 - nrms(sb + sc + st + sm) / (nrms(sb) + nrms(sc) + nrms(st) + nrms(sm)))
        ns1 = ag.shape[0]
        ub = np.broadcast_to(mb[None, :, None] * D["dbcd_emp"][None, None, :], (ns1, 4, 58))
        uc = Ec[None, :, None] * D["dcg_a"][:, None, :]
        ut = Et[None, :, None] * D["dtg_p"][:, None, :]
        mc_du = 100.0 * (1.0 - nrms(ub + uc + ut) / (nrms(ub) + nrms(uc) + nrms(ut)))
    else:
        Sf  = tan_t8(M_full, D["Z0"], db=D["dbcd_emp"], dd=-2.0)
        Snc = tan_t8(M_diag, D["Z0"], db=D["dbcd_emp"], dd=-2.0)
        mc_nc = 0.0; mc_du = 0.0
    Phi = np.empty((232, 232)); Phi_nc = np.empty((232, 232))
    lib.compute_propagator(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
        dp(ag), dp(am), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]), dp(Phi))
    lib.compute_propagator(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_diag), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
        dp(ag), dp(am), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]), dp(Phi_nc))
    U, sv, _ = np.linalg.svd(Phi.T)
    sv1 = float(sv[0]); sv1_nc = float(np.linalg.svd(Phi_nc.T, compute_uv=False)[0])
    phi_sc = (D["xs_58"][None, :] * np.gradient(V[:, -1], D["xs_58"], axis=1)).ravel()
    cos_u1 = float(abs((phi_sc / np.linalg.norm(phi_sc)) @ U[:, 0]))
    rf, rnc = nrms(Sf), nrms(Snc)
    return dict(
        wt_rms=round(wt_rms, 4), rms_s_full=round(rf, 2), rms_s_nocross=round(rnc, 2),
        cross_atten_pct=round(100.0 * (1.0 - rf / rnc), 2),
        mat_cancel_nocross_pct=round(mc_nc, 2), mat_cancel_du_pct=round(mc_du, 2),
        sv1_full=round(sv1, 2), sv1_nocross=round(sv1_nc, 2), cos_U1_scale=round(cos_u1, 3),
    )

def eval_petkova_ensemble(circuits_dict, D):
    cad_u_g = np.repeat(np.max(D["cg"], 1, keepdims=True), 58, 1)
    cad_u_m = np.repeat(np.max(D["cm"], 1, keepdims=True), 58, 1)
    mhb_u = np.full(58, D["V0"][0, 0])
    pat_muts = ["etsl", "osk", "bcdE1", "bcd_tsl", "bcd_osk", "bcd_only"]

    def run_mn(mn, bcd_only_mode="germline_half_wt", zero_zyg_ic=False):
        Vs = []
        for cid, c in sorted(circuits_dict.items()):
            R, T, mb, Ec, Et, h, Df, lam = unpack40(pack40(c))
            V0m = D["V0"].copy(); bm = D["bcd"].copy()
            cgm = D["cg"].copy(); cmm = D["cm"].copy(); tgm = D["tg"].copy(); tmm = D["tm"].copy()
            if zero_zyg_ic and mn != "wt": V0m[1:] = 0.0
            if mn == "etsl": tgm[:] = 0; tmm[:] = 0
            elif mn == "osk": V0m[0] = mhb_u
            elif mn == "bcdE1": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] *= 0.5
            elif mn == "bcd_tsl": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; tgm[:] = 0; tmm[:] = 0; V0m[0] *= 0.5
            elif mn == "bcd_osk": bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; V0m[0] = mhb_u * 0.5
            elif mn == "bcd_only":
                tgm[:] = 0; tmm[:] = 0
                V0m[0] = (V0m[0] * 0.5) if bcd_only_mode == "germline_half_wt" else mhb_u
            elif mn == "bcd_nos_tsl":
                bm[:] = 0; cgm[:] = cad_u_g; cmm[:] = cad_u_m; tgm[:] = 0; tmm[:] = 0; V0m[0] = mhb_u * 0.5
            V_out = np.empty((9, 4, 58))
            lib.integrate_nonlinear(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
                dp(V0m), dp(bm), dp(cgm), dp(cmm), dp(tgm), dp(tmm), NULL_DP, NULL_DP, 9, D["ss"].ctypes.data_as(c_ip), dp(V_out), NULL_DP, NULL_DP)
            Vs.append(V_out.transpose(1, 0, 2)[:, -1])
        return np.median(Vs, 0)

    Vw = run_mn("wt")
    wmin = Vw.min(axis=1, keepdims=True); wmax = Vw.max(axis=1, keepdims=True)
    norm_p = lambda V: (V - wmin) / (wmax - wmin)

    def score(mn, Vn):
        emp_n = D["pet_data"][mn]
        rs = [round(float(np.corrcoef(emp_n[g], Vn[g])[0, 1]), 3) if (np.std(Vn[g]) > 1e-6 and np.std(emp_n[g]) > 1e-6) else None for g in range(4)]
        rmses = [round(float(np.sqrt(np.mean((emp_n[g] - Vn[g]) ** 2))), 3) for g in range(4)]
        valid = [r for r in rs if r is not None]
        return dict(N=D["pet_N"][mn], r=rs, mean_r=round(float(np.mean(valid)), 3) if valid else None, rmse=rmses, mean_rmse=round(float(np.mean(rmses)), 3))

    wt_res = score("wt", norm_p(Vw))
    muts = {mn: score(mn, norm_p(run_mn(mn, "germline_half_wt", False))) for mn in pat_muts}
    bo_orig = score("bcd_only", norm_p(run_mn("bcd_only", "orig_mhb_u", False)))
    tri_wt = score("bcd_nos_tsl", norm_p(run_mn("bcd_nos_tsl", zero_zyg_ic=False)))
    tri_z  = score("bcd_nos_tsl", norm_p(run_mn("bcd_nos_tsl", zero_zyg_ic=True)))
    return dict(
        wt_separate=wt_res,
        mutants_6=muts,
        mut6_mean_r=round(float(np.mean([muts[m]["mean_r"] for m in pat_muts])), 3),
        mut6_mean_rmse=round(float(np.mean([muts[m]["mean_rmse"] for m in pat_muts])), 3),
        mut6_orig_bcd_only_mean_r=round(float(np.mean([muts[m]["mean_r"] for m in pat_muts[:-1]] + [bo_orig["mean_r"]])), 3),
        mut6_orig_bcd_only_mean_rmse=round(float(np.mean([muts[m]["mean_rmse"] for m in pat_muts[:-1]] + [bo_orig["mean_rmse"]])), 3),
        triple_null_bcd_nos_tsl_rmse_wtIC=tri_wt["mean_rmse"],
        triple_null_bcd_nos_tsl_rmse_zeroIC=tri_z["mean_rmse"],
    )

def fit_ff_null(c_init, D, self_only=False, max_nfev=100):
    V_out = np.empty((9, 4, 58))
    base_x = np.concatenate([c_init["R"], c_init["m_bcd"], c_init["E_cad"], c_init["E_tll"],
                             c_init["h"], c_init["D"], np.log(2.0) / np.array(c_init["t_half"])])
    base_lb = np.concatenate([[1.0]*4, [-1.0]*4, [-1.0]*4, [-1.0]*4, [-15.0]*4, [0.0]*4, [0.01]*4])
    base_ub = np.concatenate([[35.0]*4, [1.0]*4, [1.0]*4, [1.0]*4, [15.0]*4, [0.5]*4, [0.5]*4])
    if self_only:
        x0 = np.concatenate([base_x, np.diag(np.array(c_init["T"]))])
        lb = np.concatenate([base_lb, [-1.0]*4]); ub = np.concatenate([base_ub, [1.0]*4])
    else:
        x0, lb, ub = base_x, base_lb, base_ub
    x0 = np.clip(x0, lb, ub)
    def resid(x):
        R = x[0:4]; mb = x[4:8]; Ec = x[8:12]; Et = x[12:16]; h = x[16:20]; Df = x[20:24]; lam = x[24:28]
        T = np.diag(x[28:32]) if self_only else np.zeros((4, 4))
        lib.integrate_nonlinear(58, D["ns"], D["dt"], 1.0, dp(R), dp(T), dp(M_full), dp(mb), dp(Ec), dp(Et), dp(h), dp(Df), dp(lam),
            dp(D["V0"]), dp(D["bcd"]), dp(D["cg"]), dp(D["cm"]), dp(D["tg"]), dp(D["tm"]),
            NULL_DP, NULL_DP, 9, D["ss"].ctypes.data_as(c_ip), dp(V_out), NULL_DP, NULL_DP)
        return (V_out.transpose(1, 0, 2)[:, 1:, :] - D["A_fly"][:4, 1:, :]).ravel()
    res = least_squares(resid, x0, bounds=(lb, ub), method="trf", x_scale="jac", ftol=1e-5, xtol=1e-5, max_nfev=max_nfev)
    x = res.x; T = np.diag(x[28:32]) if self_only else np.zeros((4, 4))
    rms = float(np.sqrt(np.mean(res.fun ** 2)))
    return {
        "id": "FF_self_only_Tdiag" if self_only else "FF_no_gap_T0",
        "rms": rms,
        "R": x[0:4].tolist(), "T": T.tolist(), "m_bcd": x[4:8].tolist(),
        "E_cad": x[8:12].tolist(), "E_tll": x[12:16].tolist(), "h": x[16:20].tolist(),
        "D": x[20:24].tolist(), "t_half": (np.log(2.0) / x[24:28]).tolist(),
    }, res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["verify", "all"], default="verify")
    ap.add_argument("--w-scale", type=float, default=0.35)
    ap.add_argument("--max-nfev", type=int, default=None)
    ap.add_argument("--out-dir", type=str, default=None)
    args = ap.parse_args()

    t0 = time.time()
    D = load_data()
    raw23 = json.load(open(os.path.join(HERE, "manu23_circuits.json")))
    pol23 = json.load(open(os.path.join(HERE, "manu23_polished.json")))
    orig_r1b = json.load(open(os.path.join(HERE, "scaled_circuits_R1b.json")))

    if args.mode == "verify":
        nfev = args.max_nfev or 60
        print(f"=== fit_circuits.py --mode verify (w_scale={args.w_scale}, max_nfev={nfev}) ===")
        # 1. Verify WT polishing on circuit 007
        c_pol007, r_p = polish_one(raw23["007"], D, max_nfev=60)
        rel_pol = float(np.linalg.norm(pack40(c_pol007) - pack40(pol23["007"])) / np.linalg.norm(pack40(pol23["007"])))
        print(f"  [Polish 007] refit rms={c_pol007['rms']:.4f} vs shipped={pol23['007']['rms']:.4f} (rel param diff={rel_pol:.4f})")

        # 2. Refit all 5 selected R1b circuits & compare to shipped scaled_circuits_R1b.json
        sel_metrics, sel_circuits = {}, {}
        for cid in SELECTED_5:
            c_fit, r_f = fit_scaled_one(cid, pol23[cid], D, "R1b", w_scale=args.w_scale, max_nfev=nfev)
            sel_circuits[cid] = c_fit
            m = eval_circuit_metrics(c_fit, D, "R1b")
            m["rel_param_diff_vs_shipped"] = round(float(np.linalg.norm(pack40(c_fit) - pack40(orig_r1b[cid])) / np.linalg.norm(pack40(orig_r1b[cid]))), 4)
            m["sign_flips"] = int(np.sum(np.sign(pack40(c_fit)[4:32]) * np.sign(pack40(pol23[cid])[4:32]) < 0))
            sel_metrics[cid] = m
            print(f"  [R1b selected {cid}] WT={m['wt_rms']:.2f} FULL={m['rms_s_full']:.1f} NC={m['rms_s_nocross']:.1f} "
                  f"atten={m['cross_atten_pct']:+.1f}% MatNC={m['mat_cancel_nocross_pct']:.1f}% du={m['mat_cancel_du_pct']:.1f}% "
                  f"sv1={m['sv1_full']:.1f} (nc={m['sv1_nocross']:.2f}, cos={m['cos_U1_scale']:.3f}) diff={m['rel_param_diff_vs_shipped']:.4f} flips={m['sign_flips']}")

        # 3. Refit 5 held-out Manu IDs under R1b to verify selection robustness
        held_metrics, held_circuits = {}, {}
        for cid in HELDOUT_5:
            c_fit, r_f = fit_scaled_one(cid, pol23[cid], D, "R1b", w_scale=args.w_scale, max_nfev=nfev)
            held_circuits[cid] = c_fit
            m = eval_circuit_metrics(c_fit, D, "R1b")
            m["sign_flips"] = int(np.sum(np.sign(pack40(c_fit)[4:32]) * np.sign(pack40(pol23[cid])[4:32]) < 0))
            held_metrics[cid] = m
            print(f"  [R1b held-out {cid}] WT={m['wt_rms']:.2f} FULL={m['rms_s_full']:.1f} NC={m['rms_s_nocross']:.1f} "
                  f"atten={m['cross_atten_pct']:+.1f}% MatNC={m['mat_cancel_nocross_pct']:.1f}% du={m['mat_cancel_du_pct']:.1f}% "
                  f"sv1={m['sv1_full']:.1f} (nc={m['sv1_nocross']:.2f}, cos={m['cos_U1_scale']:.3f}) flips={m['sign_flips']}")

        # 3b. Two-stage raw-to-scaled end-to-end test from unmodified Manu Table S3 (011)
        c_pol011, _ = polish_one(raw23["011"], D, max_nfev=60)
        c_raw2sc011, _ = fit_scaled_one("011", c_pol011, D, "R1b", w_scale=args.w_scale, max_nfev=nfev)
        m_raw2sc011 = eval_circuit_metrics(c_raw2sc011, D, "R1b")
        m_raw2sc011["stage1_polish_rms"] = round(c_pol011["rms"], 4)
        print(f"  [Two-stage raw->pol->R1b 011] pol_rms={m_raw2sc011['stage1_polish_rms']:.2f} -> WT={m_raw2sc011['wt_rms']:.2f} FULL={m_raw2sc011['rms_s_full']:.1f} atten={m_raw2sc011['cross_atten_pct']:+.1f}%")

        # 3c. Petkova (2019) mutant-only comparison (with WT separate) on POL23, shipped, refit selected-5, & held-out-5
        pet_pol = eval_petkova_ensemble(pol23, D)
        pet_ship = eval_petkova_ensemble(orig_r1b, D)
        pet_sel = eval_petkova_ensemble(sel_circuits, D)
        pet_held = eval_petkova_ensemble(held_circuits, D)
        print(
            f"  [Petkova mutant-only 6-mut] "
            f"POL23 r={pet_pol['mut6_mean_r']:.3f}/RMSE={pet_pol['mut6_mean_rmse']:.3f} (WT r={pet_pol['wt_separate']['mean_r']:.3f}), "
            f"shipped R1b r={pet_ship['mut6_mean_r']:.3f}/RMSE={pet_ship['mut6_mean_rmse']:.3f} (WT r={pet_ship['wt_separate']['mean_r']:.3f}), "
            f"refit sel-5 r={pet_sel['mut6_mean_r']:.3f}/RMSE={pet_sel['mut6_mean_rmse']:.3f}, "
            f"held-out-5 r={pet_held['mut6_mean_r']:.3f}/RMSE={pet_held['mut6_mean_rmse']:.3f}"
        )

        # 4. Verify R3b on 007 and both feedforward nulls
        c_r3b007, _ = fit_scaled_one("007", pol23["007"], D, "R3b", w_scale=args.w_scale, max_nfev=nfev)
        m_r3b = eval_circuit_metrics(c_r3b007, D, "R3b")
        c_ff0, _ = fit_ff_null(pol23["007"], D, self_only=False, max_nfev=100)
        c_ffd, _ = fit_ff_null(pol23["007"], D, self_only=True, max_nfev=100)
        print(f"  [R3b 007] WT={m_r3b['wt_rms']:.2f} FULL={m_r3b['rms_s_full']:.1f} NC={m_r3b['rms_s_nocross']:.1f} atten={m_r3b['cross_atten_pct']:+.1f}%")
        print(f"  [FF nulls] T0 T1-T8 RMS={c_ff0['rms']:.2f}, Tdiag T1-T8 RMS={c_ffd['rms']:.2f}")

        def med_summary(d):
            keys = ["wt_rms", "rms_s_full", "rms_s_nocross", "cross_atten_pct", "mat_cancel_nocross_pct", "mat_cancel_du_pct", "sv1_full", "sv1_nocross", "cos_U1_scale"]
            return {k: round(float(np.median([v[k] for v in d.values()])), 3) for k in keys}

        out = dict(
            config=dict(w_scale=args.w_scale, max_nfev=nfev, method="trf", x_scale="jac", dt=0.0625),
            polish_007=dict(refit_rms=round(c_pol007["rms"], 4), shipped_rms=round(pol23["007"]["rms"], 4), rel_param_diff=round(rel_pol, 4)),
            selected_5_R1b=sel_metrics,
            selected_5_medians=med_summary(sel_metrics),
            heldout_5_R1b=held_metrics,
            heldout_5_medians=med_summary(held_metrics),
            two_stage_raw_to_R1b_011=m_raw2sc011,
            petkova_mutant_only_pol23=pet_pol,
            petkova_mutant_only_shipped_R1b=pet_ship,
            petkova_mutant_only_refit_selected_5=pet_sel,
            petkova_mutant_only_refit_heldout_5=pet_held,
            r3b_007=m_r3b,
            ff_nulls=dict(FF_no_gap_T0_rms_T1_T8=round(c_ff0["rms"], 2), FF_self_only_Tdiag_rms_T1_T8=round(c_ffd["rms"], 2)),
            elapsed_sec=round(time.time() - t0, 2),
        )
        out_path = os.path.join(HERE, "fit_verification.json")
        json.dump(out, open(out_path, "w"), indent=2)
        print(f"Saved {out_path} in {out['elapsed_sec']}s")
    else:
        nfev = args.max_nfev or 80
        od = args.out_dir or os.path.join(HERE, "refit_out")
        os.makedirs(od, exist_ok=True)
        pol_new = {}
        for cid, c_raw in sorted(raw23.items()):
            pol_new[cid], _ = polish_one(c_raw, D, max_nfev=60)
        json.dump(pol_new, open(os.path.join(od, "manu23_polished.json"), "w"), indent=2)
        r1b_new, r3b_new = {}, {}
        for cid in SELECTED_5:
            r1b_new[cid], _ = fit_scaled_one(cid, pol_new[cid], D, "R1b", w_scale=args.w_scale, max_nfev=nfev)
            r3b_new[cid], _ = fit_scaled_one(cid, pol_new[cid], D, "R3b", w_scale=args.w_scale, max_nfev=nfev)
        json.dump(r1b_new, open(os.path.join(od, "scaled_circuits_R1b.json"), "w"), indent=2)
        json.dump(r3b_new, open(os.path.join(od, "scaled_circuits_R3b.json"), "w"), indent=2)
        ff0, _ = fit_ff_null(pol_new["007"], D, self_only=False, max_nfev=100)
        ffd, _ = fit_ff_null(pol_new["007"], D, self_only=True, max_nfev=100)
        json.dump(ff0, open(os.path.join(od, "FF_no_gap_T0.json"), "w"), indent=2)
        json.dump(ffd, open(os.path.join(od, "FF_self_only_Tdiag.json"), "w"), indent=2)
        print(f"Full refit completed in {time.time() - t0:.1f}s -> {od}")

if __name__ == "__main__":
    main()
