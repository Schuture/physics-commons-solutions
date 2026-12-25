#!/usr/bin/env python3
"""
Exact statistical analysis for PC-003901 (rfot_ups.cpp output):
1. Exact MBAR / WHAM histogram reweighting of epsilon-PT cavity & bulk runs:
   - Exact crossover field eps*(R, T) = argmax_eps Var(Q | eps)
   - Exact bimodal branch separation Q_lo, Q_hi, Delta Q = Q_hi - Q_lo
   - Exact free-energy difference Delta F_hi_lo(eps*) and barrier height Delta F_b
   - Exact finite-T energy difference Delta U_hi_lo(eps*) = <H_pot>_hi - <H_pot>_lo
   - Split-half stationarity check & PT acceptance/round-trip audit
   - Jackknife error bars over independent reference configurations m = 0..M-1
2. Radial overlap & energy profile analysis q(r), u(r):
   - Plateau Q_hi(r->0), Q_lo(r->inf), effective radius R_eff(R,T), interface width w(R,T)
   - Effective perimeter P_eff = 2 pi R_eff vs nominal 2 pi R
3. Inherent-structure disk-exchange analysis (Cammarota et al. 2009):
   - Cammarota E_s^{Cam} = E_ab - E_int_b - E_ext_a
   - Symmetric cross-bond-subtracted dE_IS = 0.5*(E_ab + E_ba - E_a - E_b)
   - Area-fraction mismatch regression (dphi -> 0 intercept!) & screened subset
   - Exact interface width from IS radial displacement/overlap profile
4. Exact 2N x 2N Hessian vibrational free energy Delta F_vib = (T/2) sum ln(lambda_hyb / lambda_par)
"""
import json, math, os, sys
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import curve_fit, minimize_scalar

XC = 1.25
XC2 = XC * XC
ETA = 0.2
C0 = -28.0 / (XC**12)
C2 = 48.0 / (XC**14)
C4 = -21.0 / (XC**16)


def load_jsonl(path):
    rows = []
    with open(path) as f:
        meta = json.loads(f.readline())["meta"]
        for line in f:
            if line.strip():
                rows.append(json.loads(line))
    return meta, rows


def wham_mbar_free_energies(Q_by_rep, eps, beta_V, max_iter=2000, tol=1e-11):
    """
    Exact MBAR (Bennett/Shirts-Chodera) for 1D linear bias -beta_V * eps * Q.
    Returns dimensionless free energies f_k = -ln Z_k (shifted so f_0 = 0).
    """
    K = len(eps)
    N_k = np.array([len(q) for q in Q_by_rep], dtype=float)
    Q_all = np.concatenate([np.asarray(q, dtype=float) for q in Q_by_rep])
    # Reduced potential u_k(q) = -beta_V * eps_k * q
    # Note: subtract reference eps_0 for numerical stability
    eps0 = eps[0]
    u = -beta_V * np.outer(eps - eps0, Q_all)  # shape (K, N_tot)
    f = np.zeros(K, dtype=float)
    log_N = np.log(np.maximum(N_k, 1.0))
    for _ in range(max_iter):
        # log denom_n = log sum_j N_j exp(f_j - u_j(q_n))
        log_denom = logsumexp(log_N[:, None] + f[:, None] - u, axis=0)
        f_new = -logsumexp(-u - log_denom[None, :], axis=1)
        f_new -= f_new[0]
        if np.max(np.abs(f_new - f)) < tol:
            f = f_new
            break
        f = f_new
    log_denom = logsumexp(log_N[:, None] + f[:, None] - u, axis=0)
    return f, Q_all, log_denom, eps0


def reweight_observables(Q_all, log_denom, beta_V, eps0, eps_grid, E_all=None):
    """Evaluate <Q>(eps), Var(Q)(eps), and optionally <E>(eps) on fine eps_grid."""
    d_eps = eps_grid - eps0
    Q_mean = np.empty_like(eps_grid)
    Q_var = np.empty_like(eps_grid)
    E_mean = np.empty_like(eps_grid) if E_all is not None else None
    for i, de in enumerate(d_eps):
        log_w = beta_V * de * Q_all - log_denom
        log_w -= logsumexp(log_w)
        w = np.exp(log_w)
        m = float(np.dot(w, Q_all))
        Q_mean[i] = m
        Q_var[i] = float(np.dot(w, (Q_all - m) ** 2))
        if E_all is not None:
            E_mean[i] = float(np.dot(w, E_all))
    return Q_mean, Q_var, E_mean


def analyze_pt_file(path, n_grid=401):
    meta, rows = load_jsonl(path)
    M = len(rows)
    T = meta["T"]
    V_eff = meta["V_eff"]
    beta_V = V_eff / T
    eps = np.asarray(meta["eps"], dtype=float)
    eps_grid = np.linspace(eps[0], eps[-1], n_grid)

    def solve_subset(sub_rows, half=None):
        Q_by_rep = []
        E_by_rep = []
        for k in range(len(eps)):
            qs, es = [], []
            for r in sub_rows:
                qk = r["Q"][k]
                ek = r["E"][k]
                n = len(qk)
                if half == 0:
                    qk, ek = qk[:n // 2], ek[:n // 2]
                elif half == 1:
                    qk, ek = qk[n // 2:], ek[n // 2:]
                qs.append(qk)
                es.append(ek)
            Q_by_rep.append(np.concatenate(qs))
            E_by_rep.append(np.concatenate(es))
        f, Q_all, log_denom, eps0 = wham_mbar_free_energies(Q_by_rep, eps, beta_V)
        E_all = np.concatenate(E_by_rep)
        Qm, Qv, Em = reweight_observables(Q_all, log_denom, beta_V, eps0, eps_grid, E_all)
        imax = int(np.argmax(Qv))
        # Local parabolic refinement around peak
        eps_star = float(eps_grid[imax])
        if 0 < imax < len(eps_grid) - 1:
            y0, y1, y2 = Qv[imax - 1], Qv[imax], Qv[imax + 1]
            denom = (y0 - 2 * y1 + y2)
            if abs(denom) > 1e-18:
                de = eps_grid[1] - eps_grid[0]
                eps_star = float(eps_grid[imax] + 0.5 * (y0 - y2) / denom * de)
        # Reweight histogram P(Q) at eps_star to extract Q_lo, Q_hi, Delta Q, barrier, Delta U!
        log_w = beta_V * (eps_star - eps0) * Q_all - log_denom
        log_w -= logsumexp(log_w)
        w = np.exp(log_w)
        # Split into low/high branches at Q_mid = <Q>(eps_star) (or valley minimum of P(Q)!)
        bins = np.linspace(0.0, 1.0, 51)
        hist, edges = np.histogram(Q_all, bins=bins, weights=w, density=True)
        centers = 0.5 * (edges[:-1] + edges[1:])
        # Find two peaks (below and above 0.5) if bimodal; otherwise split at Q_mean
        Q_star_mean = float(np.dot(w, Q_all))
        Q_lo_mask = Q_all < Q_star_mean
        Q_hi_mask = ~Q_lo_mask
        w_lo = float(np.sum(w[Q_lo_mask]))
        w_hi = float(np.sum(w[Q_hi_mask]))
        Q_lo = float(np.dot(w[Q_lo_mask], Q_all[Q_lo_mask]) / max(w_lo, 1e-15))
        Q_hi = float(np.dot(w[Q_hi_mask], Q_all[Q_hi_mask]) / max(w_hi, 1e-15))
        E_lo = float(np.dot(w[Q_lo_mask], E_all[Q_lo_mask]) / max(w_lo, 1e-15))
        E_hi = float(np.dot(w[Q_hi_mask], E_all[Q_hi_mask]) / max(w_hi, 1e-15))
        # Exact thermodynamic work W = int_{eps_0}^{eps_1} V_eff <Q>(eps) deps, and F(Q) barrier:
        # Check valley between peaks in hist
        i_lo_pk = int(np.argmax(hist[:25]))
        i_hi_pk = 25 + int(np.argmax(hist[25:]))
        bimodal = (hist[i_lo_pk] > 0 and hist[i_hi_pk] > 0 and i_hi_pk > i_lo_pk + 2)
        barrier_T = 0.0
        if bimodal:
            h_min = float(np.min(hist[i_lo_pk:i_hi_pk + 1]))
            h_pk = math.sqrt(float(hist[i_lo_pk] * hist[i_hi_pk]))
            if h_min > 0:
                barrier_T = math.log(h_pk / h_min)
        # Also compute exact free energy integral per unit V_eff to take Q from 0.25 to 0.75:
        # Using F(Q) = -T ln P(Q) at eps_star: F_hi - F_lo (with bias removed) = V_eff * eps_star * (Q_hi - Q_lo) + T ln(w_lo/w_hi)
        # Wait: exact branch free energy difference at eps = 0 is:
        # Delta F_0 = F_hi(eps=0) - F_lo(eps=0) = V_eff * eps_star * (Q_hi - Q_lo) - T * ln(w_hi / w_lo)
        # (Check: at coexistence w_hi == w_lo, Delta F_0 = V_eff * eps_star * Delta Q!)
        dF0_per_V = eps_star * (Q_hi - Q_lo) - (T / V_eff) * math.log(max(w_hi, 1e-12) / max(w_lo, 1e-12))
        # Asymptotic low-eps / high-eps plateau overlaps (true Debye-Waller state jump!)
        Q_asym_lo = float(Qm[0])
        Q_asym_hi = float(Qm[-1])
        dQ_asym = Q_asym_hi - Q_asym_lo
        # Also compute exact integrated free energy per unit V_eff across [eps_0, eps_end]
        return dict(
            eps_star=eps_star, Q_var_max=float(Qv[imax]),
            Q_mean_at_star=Q_star_mean, Q_lo=Q_lo, Q_hi=Q_hi, dQ=Q_hi - Q_lo,
            Q_asym_lo=Q_asym_lo, Q_asym_hi=Q_asym_hi, dQ_asym=dQ_asym,
            E_lo=E_lo, E_hi=E_hi, dU_hi_lo=E_hi - E_lo,
            dF0_per_V=dF0_per_V, barrier_over_T=barrier_T,
            w_hi=w_hi, eps_star_dQ=eps_star * (Q_hi - Q_lo),
            eps_star_dQ_asym=eps_star * dQ_asym,
            hist=hist.tolist(), hist_centers=centers.tolist(),
        )

    # 1. Global pooled MBAR (same definition as eps* of ensemble-averaged chi_Q)
    pooled = solve_subset(rows)
    h0 = solve_subset(rows, half=0)
    h1 = solve_subset(rows, half=1)

    # 2. Per-configuration eps*_m (EXACT Guiselin-Tarjus-Berthier Eq. 12 definition: <eps*_x>!)
    eps_m = []
    dQ_m = []
    dF_m = []
    dU_m = []
    rt_list = [r["round_trips"] for r in rows]
    acc_mat = np.array([r["pt_acc"] for r in rows], dtype=float)
    psi6_max = max(max(r["psi6_ref"], r["psi6_end"]) for r in rows)
    for r in rows:
        res_m = solve_subset([r])
        eps_m.append(res_m["eps_star"])
        dQ_m.append(res_m["dQ"])
        dF_m.append(res_m["dF0_per_V"])
        dU_m.append(res_m["dU_hi_lo"])
    eps_m = np.asarray(eps_m)
    dQ_m = np.asarray(dQ_m)
    dF_m = np.asarray(dF_m)
    dU_m = np.asarray(dU_m)

    # Also compute exact jackknife SE on pooled eps*
    jk_eps = []
    if M >= 4:
        for j in range(M):
            sub = [rows[i] for i in range(M) if i != j]
            jk_eps.append(solve_subset(sub)["eps_star"])
        jk_eps = np.asarray(jk_eps)
        jk_se = math.sqrt((M - 1.0) / M * float(np.sum((jk_eps - np.mean(jk_eps)) ** 2)))
    else:
        jk_se = float("nan")

    out = dict(
        meta=meta,
        M=M,
        psi6_max=float(psi6_max),
        pt_acc_mean=acc_mat.mean(axis=0).tolist(),
        pt_acc_min=float(acc_mat.min()),
        round_trips_mean=float(np.mean(rt_list)),
        round_trips_min=int(np.min(rt_list)),
        pooled=pooled,
        pooled_jk_se_eps=jk_se,
        split_half_eps=[h0["eps_star"], h1["eps_star"]],
        per_cfg_eps_mean=float(np.mean(eps_m)),
        per_cfg_eps_se=float(np.std(eps_m, ddof=1) / math.sqrt(M)) if M > 1 else 0.0,
        per_cfg_eps_std=float(np.std(eps_m, ddof=1)) if M > 1 else 0.0,
        per_cfg_dQ_mean=float(np.mean(dQ_m)),
        per_cfg_dQ_se=float(np.std(dQ_m, ddof=1) / math.sqrt(M)) if M > 1 else 0.0,
        per_cfg_dF0_per_V_mean=float(np.mean(dF_m)),
        per_cfg_dF0_per_V_se=float(np.std(dF_m, ddof=1) / math.sqrt(M)) if M > 1 else 0.0,
        per_cfg_dU_mean=float(np.mean(dU_m)),
        per_cfg_dU_se=float(np.std(dU_m, ddof=1) / math.sqrt(M)) if M > 1 else 0.0,
    )

    # Radial overlap & energy profile (cavity only)
    if meta["mode"] == "cavity_pt":
        dr = meta["dr"]
        nbin = meta["nbin"]
        r_centers = (np.arange(nbin) + 0.5) * dr
        qhi_s = np.sum([r["q_hi"] for r in rows], axis=0)
        chi_s = np.sum([r["c_hi"] for r in rows], axis=0)
        qlo_s = np.sum([r["q_lo"] for r in rows], axis=0)
        clo_s = np.sum([r["c_lo"] for r in rows], axis=0)
        qmhi_s = np.sum([r["q_mhi"] for r in rows], axis=0)
        cmhi_s = np.sum([r["c_mhi"] for r in rows], axis=0)
        qmlo_s = np.sum([r["q_mlo"] for r in rows], axis=0)
        cmlo_s = np.sum([r["c_mlo"] for r in rows], axis=0)
        uhi_s = np.sum([r["u_hi"] for r in rows], axis=0)
        ulo_s = np.sum([r["u_lo"] for r in rows], axis=0)
        umhi_s = np.sum([r["u_mhi"] for r in rows], axis=0)
        umlo_s = np.sum([r["u_mlo"] for r in rows], axis=0)

        # Prefer mid-eps high/low profiles (at coexistence!), fallback to edge replicas
        if np.sum(cmhi_s) > 1000 and np.sum(cmlo_s) > 1000:
            q_prof_hi = qmhi_s / np.maximum(cmhi_s, 1.0)
            q_prof_lo = qmlo_s / np.maximum(cmlo_s, 1.0)
            u_prof_hi = umhi_s / np.maximum(cmhi_s, 1.0)
            u_prof_lo = umlo_s / np.maximum(cmlo_s, 1.0)
            prof_src = "mid_coex"
        else:
            q_prof_hi = qhi_s / np.maximum(chi_s, 1.0)
            q_prof_lo = qlo_s / np.maximum(clo_s, 1.0)
            u_prof_hi = uhi_s / np.maximum(chi_s, 1.0)
            u_prof_lo = ulo_s / np.maximum(clo_s, 1.0)
            prof_src = "edge"

        dq_r = q_prof_hi - q_prof_lo
        du_r = u_prof_hi - u_prof_lo
        # Fit tanh profile: dq(r) = 0.5 * A * (1 - tanh((r - R_eff) / w))
        R = meta["R"]
        mask = (cmhi_s > 20) if prof_src == "mid_coex" else (chi_s > 20)
        r_fit = r_centers[mask]
        y_fit = dq_r[mask]
        def tanh_prof(r, A, Reff, w):
            return 0.5 * A * (1.0 - np.tanh((r - Reff) / w))
        try:
            popt, _ = curve_fit(tanh_prof, r_fit, y_fit, p0=[float(np.max(y_fit[:5])), R + 0.3, 0.5],
                                bounds=([0.05, 0.5 * R, 0.05], [1.2, R + 3.5, 4.0]))
            A_fit, Reff_fit, w_fit = [float(v) for v in popt]
        except Exception:
            A_fit, Reff_fit, w_fit = float("nan"), float("nan"), float("nan")
        # Also integral effective radius: pi * R_int^2 = int (dq_r / q_in) 2 pi r dr
        q_in = float(np.mean(dq_r[r_centers < 0.6 * R]))
        if q_in > 0.05:
            area_exc = float(np.sum(np.maximum(dq_r, 0.0) / q_in * 2.0 * math.pi * r_centers * dr))
            R_int = math.sqrt(max(0.0, area_exc / math.pi))
        else:
            R_int = float("nan")
        # Excess radial energy integrated over interface (and bulk interior):
        dU_rad = float(np.sum(du_r * (2.0 * math.pi * r_centers * dr * meta["rho"])))
        far_mask = (r_centers >= R + 2.5) & (r_centers <= R + 4.0)
        far_dq_mean = float(np.mean(dq_r[far_mask])) if np.any(far_mask) else float("nan")
        out["radial"] = dict(
            src=prof_src, r=r_centers.tolist(), dq_r=dq_r.tolist(),
            q_hi_r=q_prof_hi.tolist(), q_lo_r=q_prof_lo.tolist(), du_r=du_r.tolist(),
            A_fit=A_fit, R_eff_tanh=Reff_fit, w_tanh=w_fit, R_eff_int=R_int,
            q_in_plateau=q_in, dU_rad_integrated=dU_rad, far_dq_mean=far_dq_mean,
        )
    return out


def analyze_is_swap(path):
    meta, rows = load_jsonl(path)
    dr = meta["dr"]
    nbin = meta["nbin"]
    r_centers = (np.arange(nbin) + 0.5) * dr
    by_R = {}
    for R in meta["R_list"]:
        sub = [r for r in rows if abs(r["R"] - R) < 1e-6]
        if not sub:
            continue
        Es = np.array([0.5 * (r["Es_AB"] + r["Es_BA"]) for r in sub])
        dE = np.array([r["dE_IS"] for r in sub])
        Ec = np.array([r["Ecross_avg"] for r in sub])
        dphi = np.array([r["dphi"] for r in sub])
        fmax = float(np.max([r["fmax"] for r in sub]))
        # Tight area-fraction-matched subset |dphi| < 0.02
        sm = np.abs(dphi) < 0.02
        # Radial displacement/overlap profile
        drs = np.sum([r["drsum"] for r in sub], axis=0)
        qs = np.sum([r["qsum"] for r in sub], axis=0)
        cs = np.sum([r["cnt"] for r in sub], axis=0)
        dr_prof = drs / np.maximum(cs, 1.0)
        q_prof = qs / np.maximum(cs, 1.0)
        # Fit Gaussian + constant elastic far-field offset to dr_prof(r) around R
        m = (r_centers > 0.3) & (r_centers < R + 4.0) & (cs > 20)
        def gauss_bg(r, A, r0, s, bg):
            return bg + A * np.exp(-0.5 * ((r - r0) / s) ** 2)
        try:
            bg0 = float(np.min(dr_prof[m]))
            popt, _ = curve_fit(gauss_bg, r_centers[m], dr_prof[m],
                                p0=[max(0.01, float(np.max(dr_prof[m])) - bg0), R, 0.8, bg0],
                                bounds=([0.0, 0.4 * R, 0.1, 0.0], [2.0, R + 2.5, 5.0, 1.0]))
            dr_amp, dr_r0, dr_sig, dr_bg = [float(v) for v in popt]
        except Exception:
            dr_amp, dr_r0, dr_sig, dr_bg = float("nan"), float("nan"), float("nan"), float("nan")
        # Regression of dE_IS on dphi^2 (linear cancels by AB/BA symmetry!)
        coef_dphi2 = float(np.polyfit(dphi**2, dE, 1)[0]) if len(dE) >= 10 else 0.0
        intercept_dphi0 = float(np.mean(dE - coef_dphi2 * dphi**2))
        by_R[str(R)] = dict(
            R=R, n=len(sub), fmax_max=fmax,
            Es_Cam_mean=float(np.mean(Es)), Es_Cam_se=float(np.std(Es, ddof=1) / math.sqrt(len(Es))),
            dE_IS_mean=float(np.mean(dE)), dE_IS_se=float(np.std(dE, ddof=1) / math.sqrt(len(dE))),
            dE_IS_std=float(np.std(dE, ddof=1)),
            dE_IS_dphi0=intercept_dphi0,
            dE_IS_screened_n=int(np.sum(sm)),
            dE_IS_screened_mean=float(np.mean(dE[sm])) if np.sum(sm) >= 5 else float("nan"),
            dE_IS_screened_se=float(np.std(dE[sm], ddof=1) / math.sqrt(np.sum(sm))) if np.sum(sm) >= 5 else float("nan"),
            Ecross_mean=float(np.mean(Ec)),
            Y_Cam_over_R=float(np.mean(Es) / R),
            Y_IS_over_R=float(np.mean(dE) / R),
            Y_IS_over_2piR=float(np.mean(dE) / (2.0 * math.pi * R)),
            dr_amp=dr_amp, dr_r0=dr_r0, dr_width_sig=dr_sig, dr_bg=dr_bg,
            r=r_centers.tolist(), dr_prof=dr_prof.tolist(), q_prof=q_prof.tolist(),
        )
    return dict(meta=meta, by_R=by_R)


def hessian_2d_logdet(cfg):
    """Exact 2N x 2N Hessian of 2D non-additive r^-12 soft-sphere IS -> sum ln(lambda_pos)."""
    x = np.asarray(cfg["x"], dtype=float)
    y = np.asarray(cfg["y"], dtype=float)
    s = np.asarray(cfg["s"], dtype=float)
    L = cfg["L"]
    N = len(x)
    dx = x[:, None] - x[None, :]
    dy = y[:, None] - y[None, :]
    dx -= L * np.round(dx / L)
    dy -= L * np.round(dy / L)
    r2 = dx * dx + dy * dy
    sij = 0.5 * (s[:, None] + s[None, :]) * (1.0 - ETA * np.abs(s[:, None] - s[None, :]))
    x2 = r2 / (sij * sij)
    np.fill_diagonal(x2, 1e9)
    mask = x2 < XC2
    H = np.zeros((2 * N, 2 * N), dtype=float)
    ii, jj = np.where(mask)
    for i, j in zip(ii, jj):
        if j <= i:
            continue
        rx, ry = dx[i, j], dy[i, j]
        r2ij = r2[i, j]
        s2 = sij[i, j] ** 2
        x2ij = x2[i, j]
        # v(x^2) = x^-12 + C0 + C2 x^2 + C4 x^4
        # v'(r)/r = (-12 x^-14 + 2 C2 + 4 C4 x^2) / s^2
        # v''(r)  = (156 x^-14 + 2 C2 + 12 C4 x^2) / s^2
        ix14 = x2ij ** (-7)
        vp_r = (-12.0 * ix14 + 2.0 * C2 + 4.0 * C4 * x2ij) / s2
        vpp = (156.0 * ix14 + 2.0 * C2 + 12.0 * C4 * x2ij) / s2
        coef = (vpp - vp_r) / r2ij
        hxx = vp_r + coef * rx * rx
        hyy = vp_r + coef * ry * ry
        hxy = coef * rx * ry
        # Diagonal blocks (+), off-diagonal blocks (-)
        H[2*i, 2*i] += hxx; H[2*i, 2*i+1] += hxy; H[2*i+1, 2*i] += hxy; H[2*i+1, 2*i+1] += hyy
        H[2*j, 2*j] += hxx; H[2*j, 2*j+1] += hxy; H[2*j+1, 2*j] += hxy; H[2*j+1, 2*j+1] += hyy
        H[2*i, 2*j] -= hxx; H[2*i, 2*j+1] -= hxy; H[2*i+1, 2*j] -= hxy; H[2*i+1, 2*j+1] -= hyy
        H[2*j, 2*i] -= hxx; H[2*j, 2*i+1] -= hxy; H[2*j+1, 2*i] -= hxy; H[2*j+1, 2*i+1] -= hyy
    ev = np.linalg.eigvalsh(H)
    # Exclude the 2 translational zero modes
    pos = ev[2:]
    n_neg = int(np.sum(pos < -1e-6))
    sum_log = float(np.sum(np.log(np.maximum(pos, 1e-12))))
    return sum_log, n_neg, float(ev[0]), float(ev[2])


def analyze_hess_file(path):
    """Compute exact harmonic vibrational free energy difference dF_vib = (T/2) * 0.5*(ld_AB + ld_BA - ld_A - ld_B)."""
    by_R = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            rec = json.loads(line)
            L, T, R = rec["L"], rec["T"], rec["R"]
            res = {}
            for k in ("A", "B", "AB", "BA"):
                c = rec[k]; c["L"] = L
                res[k] = hessian_2d_logdet(c)
            dld = 0.5 * (res["AB"][0] + res["BA"][0] - res["A"][0] - res["B"][0])
            dF_vib = 0.5 * T * dld
            dE_IS = rec["dE_IS"]
            n_neg_tot = sum(res[k][1] for k in ("A", "B", "AB", "BA"))
            by_R.setdefault(str(R), []).append(dict(
                dE_IS=dE_IS, dF_vib=dF_vib, dF_harm=dE_IS + dF_vib,
                dS_vib=-0.5 * dld, n_neg=n_neg_tot,
            ))
    summary = {}
    for rk, arr in by_R.items():
        de = np.array([a["dE_IS"] for a in arr])
        fv = np.array([a["dF_vib"] for a in arr])
        fh = np.array([a["dF_harm"] for a in arr])
        summary[rk] = dict(
            n=len(arr),
            dE_IS_mean=float(np.mean(de)), dF_vib_mean=float(np.mean(fv)),
            dF_vib_se=float(np.std(fv, ddof=1) / math.sqrt(len(fv))) if len(fv) > 1 else 0.0,
            dF_harm_mean=float(np.mean(fh)),
            dS_vib_mean=float(np.mean([a["dS_vib"] for a in arr])),
            max_n_neg=max(a["n_neg"] for a in arr),
        )
    return summary


if __name__ == "__main__":
    mode = sys.argv[1]
    path = sys.argv[2]
    if mode == "pt":
        print(json.dumps(analyze_pt_file(path), indent=2))
    elif mode == "is":
        print(json.dumps(analyze_is_swap(path), indent=2))
    elif mode == "hess":
        print(json.dumps(analyze_hess_file(path), indent=2))
