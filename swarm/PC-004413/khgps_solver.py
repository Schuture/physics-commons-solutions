#!/usr/bin/env python3
"""
Finite-inverse-temperature fRSB Parisi PDE solver for the interacting KHGPS model:
  H(x) = sum_i (x_i^4/24 + kappa_i x_i^2/2 - h x_i) + sum_{i<j} J_{ij} x_i x_j,
  P(kappa) proportional to (kappa - kappa_m)^alpha on [kappa_m, kappa_M], E[J_{ij}^2] = J^2/N.

Features:
  - Branch-free C^infinity single-spin evaluator (single_spin.py).
  - Synced substepped monotone Godunov (or Crank-Nicolson) HJB + Scharfetter-Gummel
    Fokker-Planck integrator (parisi_exact.py).
  - Multiplicative lam_node-driven dq update, with a heuristic stopping rule.
  - Singularity-free curvature distribution P(a_tilde) via t = sqrt(1 - xi).
  - Piecewise integration for the Pastur DOS (pastur_exact.py).
"""
import argparse, json, os, time
import numpy as np
from parisi_exact import make_grid, derivs, step_f_chain, P_substep_sg
from single_spin import single_spin_exact
from pastur_exact import solve_pastur_exact


def gauss_legendre_interval(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def make_m_quad(km, kM, alpha, J2chi, n_base=4):
    w = kM - km

    def pdf(k):
        return (alpha + 1.0) / (w**(alpha + 1.0)) * np.maximum(k - km, 0.0)**alpha

    knots = [km]
    if km < J2chi < kM:
        d_neg = J2chi - km
        d_pos = kM - J2chi
        for frac in [0.4, 0.12, 0.03, 0.008, 0.002, 0.0005]:
            knots.append(J2chi - frac * d_neg)
        knots.append(J2chi)
        for frac in [0.0005, 0.002, 0.008, 0.03, 0.12, 0.4]:
            knots.append(J2chi + frac * d_pos)
    knots.append(kM)
    knots = sorted(set(knots))
    ks, ws = [], []
    for a, b in zip(knots[:-1], knots[1:]):
        if b - a < 1e-14:
            continue
        n = n_base if (abs(a - J2chi) < 0.03 or abs(b - J2chi) < 0.03) else max(n_base - 2, 4)
        p, wt = gauss_legendre_interval(a, b, n)
        ks.append(p)
        ws.append(wt * pdf(p))
    ks = np.concatenate(ks)
    ws = np.concatenate(ws)
    ws /= ws.sum()
    return ks - J2chi, ws


def exact_xstar_vec(u, m):
    """Exact T=0 global minimum of x^4/24 + m x^2/2 - u x."""
    out = np.empty_like(u)
    if m >= 0:
        p = 6.0 * m
        q = -6.0 * u
        disc = (0.5 * q)**2 + (p / 3.0)**3
        sq = np.sqrt(np.maximum(disc, 0.0))
        out = np.cbrt(-0.5 * q + sq) + np.cbrt(-0.5 * q - sq)
    else:
        us = (2.0 * np.sqrt(2.0) / 3.0) * (-m)**1.5
        au = np.abs(u)
        trig = au < us
        if np.any(trig):
            r = 2.0 * np.sqrt(-2.0 * m)
            ang = np.arccos(np.clip(3.0 * au[trig] / (-m * r), -1.0, 1.0)) / 3.0
            out[trig] = np.where(u[trig] >= 0, 1.0, -1.0) * r * np.cos(ang)
        if np.any(~trig):
            q = -6.0 * u[~trig]
            p = 6.0 * m
            disc = (0.5 * q)**2 + (p / 3.0)**3
            sq = np.sqrt(np.maximum(disc, 0.0))
            out[~trig] = np.cbrt(-0.5 * q + sq) + np.cbrt(-0.5 * q - sq)
    return out


def compute_Pa_exact(a_grid, ms, P_quad, u, J2chi, km, kM, alpha):
    m_m = km - J2chi
    m_M = kM - J2chi
    ts = np.linspace(0.0, np.sqrt(1.5), 321)
    xis = 1.0 - ts**2
    wt = np.ones_like(ts)
    wt[0] = 0.5
    wt[-1] = 0.5
    wt *= 2.0 * (ts[1] - ts[0])
    uhat = (np.sqrt(2.0) / 3.0) * ts * (1.0 + 2.0 * xis)
    norm_Pm = (alpha + 1.0) / (kM - km)**(alpha + 1.0)
    order = np.argsort(ms)
    ms_s = ms[order]
    Pq = P_quad[order]
    Pa = np.zeros_like(a_grid)
    for ia, at in enumerate(a_grid):
        acc = 0.0
        for xi, uhi, wi in zip(xis, uhat, wt):
            mv = xi * at
            if mv < m_m or mv > m_M:
                continue
            Pmv = norm_Pm * (mv + J2chi - km)**alpha
            uv = (at**1.5) * uhi
            j = np.searchsorted(ms_s, mv)
            if j == 0:
                p_pos = np.interp(uv, u, Pq[0]); p_neg = np.interp(-uv, u, Pq[0])
            elif j >= len(ms_s):
                p_pos = np.interp(uv, u, Pq[-1]); p_neg = np.interp(-uv, u, Pq[-1])
            else:
                t = (mv - ms_s[j - 1]) / (ms_s[j] - ms_s[j - 1])
                p_pos = (1.0 - t) * np.interp(uv, u, Pq[j - 1]) + t * np.interp(uv, u, Pq[j])
                p_neg = (1.0 - t) * np.interp(-uv, u, Pq[j - 1]) + t * np.interp(-uv, u, Pq[j])
            acc += wi * Pmv * (p_pos + p_neg)
        Pa[ia] = (at**1.5 / np.sqrt(2.0)) * acc
    return Pa


def run_m_pass(fk, q_arr, y, J, h_ext, g, use_cn=False, godunov_step=None):
    k = len(y) - 1
    fs = [None] * (k + 1)
    mus = [None] * (k + 1)
    mups = [None] * (k + 1)
    chains = [None] * k
    fs[k] = fk
    mus[k], mups[k] = derivs(fk, g)
    for r in range(k - 1, -1, -1):
        dtau = J**2 * (q_arr[r + 1] - q_arr[r])
        if dtau <= 1e-18:
            fs[r], mus[r], mups[r] = fs[r + 1], mus[r + 1], mups[r + 1]
            chains[r] = None
        else:
            fr, ch = step_f_chain(fs[r + 1], g, dtau, y[r + 1], use_cn=use_cn,
                                  godunov_step=godunov_step)
            fs[r] = fr
            chains[r] = ch
            mus[r], mups[r] = derivs(fr, g)
    u, h_w = g["u"], g["h"]
    var0 = J**2 * max(q_arr[0], 1e-12)
    lp0 = -0.5 * (u - h_ext)**2 / var0 + np.log(h_w)
    lp0 -= lp0.max()
    p = np.exp(lp0)
    p /= p.sum()
    qm = np.empty(k + 1)
    repm = np.empty(k + 1)
    qm[0] = p @ (mus[0]**2)
    repm[0] = p @ (mups[0]**2)
    for r in range(k):
        ch = chains[r]
        if ch is not None:
            yr = y[r + 1]
            for sdt, fl, fr in ch:
                p = P_substep_sg(p, fl, fr, g, sdt, yr)
            p = np.maximum(p, 0.0)
            p /= p.sum()
        qm[r + 1] = p @ (mus[r + 1]**2)
        repm[r + 1] = p @ (mups[r + 1]**2)
    chim = p @ mups[k]
    return qm, chim, repm, p


def solve_khgps(J=0.40, h=0.20, km=0.1, kM=1.0, alpha=0.0, beta=100.0,
                k_levels=32, n_u=361, umax=6.0, n_mbase=4, max_iter=60,
                eta=0.35, damp=0.40, y_min=0.4, init_chi=1.55, init_q0=0.92,
                init_dq_rate=None, use_cn=False, verbose=True, return_profile=False,
                early_stop=True, godunov_step=None):
    u_scale = max(1.0 / beta, 1e-6)
    g = make_grid(umax=umax, n_u=n_u, u_scale=u_scale)
    u = g["u"]
    y = np.concatenate([[0.0], np.geomspace(y_min, beta, k_levels)])
    k = len(y) - 1
    dlny = np.diff(np.log(y[1:]))
    ym = np.sqrt(y[1:-1] * y[2:])
    dq = np.empty(k)
    dq[0] = 0.0
    if init_dq_rate is None:
        dq[1:] = 0.25 * (ym / 0.8)**(-1.6) * dlny
    else:
        ym0, rate0 = init_dq_rate
        ri = np.interp(np.log(ym), np.log(ym0), np.log(np.maximum(rate0, 1e-18)))
        hi = ym > ym0[-1]
        if np.any(hi):
            ri[hi] = np.log(max(rate0[-1], 1e-18)) - 1.6 * np.log(ym[hi] / ym0[-1])
        dq[1:] = np.exp(ri) * dlny
    q0 = float(init_q0)
    chi = float(init_chi)
    prev_chi, prev_q0, prev_dq = chi, q0, dq.copy()
    ss_cache = {}
    t0 = time.time()
    for it in range(max_iter):
        q = np.empty(k + 1)
        q[0] = q0
        q[1:] = q0 + np.cumsum(dq)
        ms, ws = make_m_quad(km, kM, alpha, J**2 * chi, n_base=n_mbase)
        qn = np.zeros(k + 1)
        cn = 0.0
        rep = np.zeros(k + 1)
        for m, wt in zip(ms, ws):
            key = round(float(m), 4) if it > 10 else None
            if key is not None and key in ss_cache:
                fk = ss_cache[key]
            else:
                fk, _, _ = single_spin_exact(u, m, beta)
                if key is not None:
                    ss_cache[key] = fk
            qm, chim, repm, _ = run_m_pass(fk, q, y, J, h, g, use_cn=use_cn,
                                           godunov_step=godunov_step)
            qn += wt * qm
            cn += wt * chim
            rep += wt * repm
        lam_node = 1.0 - J**2 * rep
        step_eta = eta if it < max_iter // 2 else eta * 0.55
        fac = np.exp(-step_eta * np.clip(0.5 * (lam_node[1:-2] + lam_node[2:-1]), -0.4, 0.4))
        if lam_node[1] < -1e-4 and dq[0] == 0.0:
            dq[0] = 1e-4
        elif dq[0] > 0:
            dq[0] *= np.exp(-step_eta * np.clip(0.5 * (lam_node[0] + lam_node[1]), -0.4, 0.4))
            if dq[0] < 1e-9:
                dq[0] = 0.0
        dq[1:-1] *= fac
        if dq[-3] > 1e-14 and dq[-2] > 1e-14:
            ratio = np.clip(dq[-2] / dq[-3], 0.05, 1.0)
            dq[-1] = dq[-2] * ratio * (dlny[-1] / dlny[-2])
        else:
            dq[-1] = dq[-2]
        dq[1:] = np.clip(dq[1:], 0.0, 0.20)
        step_d = damp if it < max_iter // 2 else damp * 0.7
        q0 = (1.0 - step_d) * q0 + step_d * float(qn[0])
        chi_prev = chi
        chi = (1.0 - step_d) * chi + step_d * cn
        if abs(chi - chi_prev) > 2e-4:
            ss_cache.clear()
        eq_sp = float(np.max(np.abs(qn - q)))
        act_int = dq[:-1] > 1e-8
        max_lam_act = float(np.max(np.abs(lam_node[1:-1][act_int]))) if np.any(act_int) else 0.0
        dchi = abs(chi - prev_chi)
        dq0 = abs(q0 - prev_q0)
        ddq = float(np.max(np.abs(dq - prev_dq)))
        prev_chi, prev_q0, prev_dq = chi, q0, dq.copy()
        if verbose and (it % 10 == 0 or it == max_iter - 1):
            print(f"  [a={alpha:.1f} J={J:.2f} b={beta:5.0f}] it={it:2d} ({time.time()-t0:4.1f}s) "
                  f"chi={chi:.6f} J2chi={J**2*chi:.6f} q0={q0:.6f} qk={q[-1]:.6f} eq={eq_sp:.2e} lam={max_lam_act:.4f}")
        if early_stop and it >= 20 and ((eq_sp < 4e-4 and max_lam_act < 4e-3 and abs(cn - chi) < 1e-4)
                         or (dchi < 1.5e-4 and dq0 < 4e-4 and ddq < 3e-4)):
            break

    return evaluate_profile(q0, dq, chi, y, g, n_iter=it + 1, J=J, h=h, km=km, kM=kM,
                            alpha=alpha, beta=beta, n_mbase=n_mbase, use_cn=use_cn,
                            return_profile=return_profile, godunov_step=godunov_step)


def evaluate_profile(q0, dq, chi, y, g, *, n_iter, J, h, km, kM, alpha, beta,
                     n_mbase=4, use_cn=False, return_profile=True, godunov_step=None):
    """Compute finite-temperature observables at a supplied iterate of the equations."""
    k = len(y) - 1
    u, h_w = g["u"], g["h"]
    dlny = np.diff(np.log(y[1:]))
    ym = np.sqrt(y[1:-1] * y[2:])
    q = np.empty(k + 1)
    q[0] = q0
    q[1:] = q0 + np.cumsum(dq)
    J2chi = J**2 * chi
    m_m = km - J2chi
    Pm0 = (alpha + 1.0) / (kM - km)**(alpha + 1.0) * (max(-m_m, 0.0))**alpha if m_m < 0 else 0.0
    ms, ws = make_m_quad(km, kM, alpha, J2chi, n_base=n_mbase)
    P_quad = []
    # Re-evaluate the saddle and the marginality residuals at *one* iterate,
    # without the rounded-m cache, while collecting the output field densities.
    q_rhs = np.zeros_like(q)
    chi_rhs = 0.0
    rep_final = np.zeros_like(q)
    for m, wt in zip(ms, ws):
        fk, _, _ = single_spin_exact(u, m, beta)
        qm, chim, repm, p = run_m_pass(fk, q, y, J, h, g, use_cn=use_cn,
                                       godunov_step=godunov_step)
        q_rhs += wt * qm
        chi_rhs += wt * chim
        rep_final += wt * repm
        P_quad.append(p / h_w)
    lam_final = 1.0 - J**2 * rep_final
    active = dq[:-1] > 1e-8
    fk0, _, _ = single_spin_exact(u, 0.0, beta)
    _, _, _, p0v = run_m_pass(fk0, q, y, J, h, g, use_cn=use_cn,
                              godunov_step=godunov_step)
    P0 = float((p0v / h_w)[np.argmin(np.abs(u))])
    a_grid = np.geomspace(1e-5, 5.0, 280)
    Pa = compute_Pa_exact(a_grid, ms, np.array(P_quad), u, J2chi, km, kM, alpha)
    om_grid = np.geomspace(1e-3, 0.5, 45)
    dos, _, _, Lam_past, Ad_eff = solve_pastur_exact(a_grid, Pa, om_grid, J)
    rate = dq[1:] / dlny
    msk = (ym >= 4.0) & (ym <= 0.30 * beta) & (rate > 1e-12)
    p_fit = float(-np.polyfit(np.log(ym[msk]), np.log(rate[msk]), 1)[0]) if msk.sum() >= 3 else 0.0
    C_num = 0.5 * J**2 * float(np.median(ym[msk]**1.6 * rate[msk])) if msk.sum() >= 3 else 0.0
    result = dict(alpha=alpha, J=J, h=h, km=km, kM=kM, beta=beta, chi=chi, J2chi=J2chi, m_m=m_m,
                  q0=q0, qk=float(q[-1]), Pm0=Pm0, P0=P0, Lam_pastur=float(Lam_past),
                  Ad_eff=float(Ad_eff), Ad_theory=float(2.0 * np.sqrt(3.0) * Pm0 * P0),
                  A_pastur=float(dos[0] / om_grid[0]**4), p_fit=p_fit, C_num=C_num,
                  n_iter=n_iter, max_q_err=float(np.max(np.abs(q_rhs - q))),
                  chi_err=abs(float(chi_rhs - chi)),
                  max_lam_int=float(np.max(np.abs(lam_final[1:-1][active]), initial=0.0)))
    if return_profile:
        result["profile"] = dict(y=y.tolist(), q=q.tolist(), dq=dq.tolist(),
                                 q_rhs=q_rhs.tolist(), chi_rhs=float(chi_rhs),
                                 lambda_node=lam_final.tolist())
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, default=0.0)
    ap.add_argument("--J", type=float, default=0.40)
    ap.add_argument("--h", type=float, default=0.20)
    ap.add_argument("--beta", type=float, default=100.0)
    ap.add_argument("--n_u", type=int, default=361)
    ap.add_argument("--k_levels", type=int, default=32)
    ap.add_argument("--umax", type=float, default=6.0)
    ap.add_argument("--cn", action="store_true")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.smoke:
        res = solve_khgps(J=0.40, h=0.20, alpha=0.0, beta=100.0, k_levels=20, n_u=201,
                          umax=5.5, max_iter=25, init_chi=1.60, init_q0=0.92, use_cn=False)
    else:
        res = solve_khgps(J=args.J, h=args.h, alpha=args.alpha, beta=args.beta,
                          k_levels=args.k_levels, n_u=args.n_u, umax=args.umax, use_cn=args.cn)
    print(json.dumps(res, indent=2))
    if args.out:
        os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
        with open(args.out, "w") as f:
            json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()
