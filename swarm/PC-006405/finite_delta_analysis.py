#!/usr/bin/env python3
"""Finite-Delta easy-axis XXZ analysis (Delta > 1, continuous-time tau=0 and Floquet tau>0):
  1. Exact TBA diffusion constant D(Delta) (arXiv:1812.02701 Eq. 15) and Floquet D(Delta, tau).
  2. Exact continuum vs discrete-lattice diffusing-background tracer integral (factor-of-2 analysis).
  3. Parameter-free finite-time D(t) and Var(Q_t) - c0*t^{1/2} predictions:
       - f(zeta) = (1 - 1/(2*zeta^2))*erf(zeta) + exp(-zeta^2)/(zeta*sqrt(pi))  [D_eff]
       - erf(zeta)                                                               [D_inst]
       - sharp ballistic-vs-diffusive cutoff |v_s|*t > sqrt(2*D*t)
       - comparison with Valli et al. (2409.14442) / 2602.24242 Fig. S1 at Delta=2, tau=1
       - divergence of heuristic V_fast(t) ~ (ln t)^2 / (72*eta^2)
  4. Continuous-time ED crossover (L=10, 12 OBC) across Delta = 2, 4, 8, 20, 80, inf.
"""
import json
import os
import numpy as np
from scipy.integrate import quad
from scipy.special import erf, ive


def K_n(n, u, eta):
    return (1.0 / np.pi) * np.sinh(n * eta) / (np.cosh(n * eta) - np.cos(2.0 * u))


def dK_n(n, u, eta):
    denom = np.cosh(n * eta) - np.cos(2.0 * u)
    return -(1.0 / np.pi) * np.sinh(n * eta) * 2.0 * np.sin(2.0 * u) / (denom * denom)


def D_exact_xxz(Delta):
    eta = np.arccosh(Delta)
    D = 0.0
    for s in range(1, 500):
        term = (1 + s) * ((s + 2) / np.sinh(eta * s) - s / np.sinh(eta * (s + 2)))
        D += term
        if abs(term) < 1e-16:
            break
    return D * 2.0 * np.sinh(eta) / (9.0 * np.pi)


def build_species_data(Delta, tau=0.0, Nu=600):
    if tau == 0.0:
        eta = np.arccosh(Delta)
        delta = 0.0
        D_inf = D_exact_xxz(Delta)
    else:
        cosh_eta = np.sin(Delta * tau / 2.0) / np.sin(tau / 2.0)
        eta = np.arccosh(cosh_eta)
        delta = np.arcsin(np.tan(tau / 2.0) * np.sinh(eta))
        D_inf = None
    u = np.linspace(0.0, np.pi / 2.0, Nu + 1)
    du = u[1] - u[0]
    wt = np.ones_like(u)
    wt[0] = 0.5
    wt[-1] = 0.5
    s_max = min(150, max(20, int(28.0 / eta) + 5))
    data = []
    D_grid = 0.0
    for s in range(1, s_max + 1):
        if tau == 0.0:
            rho = 0.5 * (s + 1) * (K_n(s, u, eta) / s - K_n(s + 2, u, eta) / (s + 2))
            drho = 0.5 * (s + 1) * (dK_n(s, u, eta) / s - dK_n(s + 2, u, eta) / (s + 2))
            v = np.abs(0.5 * np.sinh(eta) * drho / rho)
        else:
            rho_p = 0.5 * (s + 1) * (K_n(s, u + delta / 2, eta) / s - K_n(s + 2, u + delta / 2, eta) / (s + 2))
            rho_m = 0.5 * (s + 1) * (K_n(s, u - delta / 2, eta) / s - K_n(s + 2, u - delta / 2, eta) / (s + 2))
            rho = 0.5 * (rho_p + rho_m)
            v = np.abs((2.0 / tau) * (rho_p - rho_m) / (rho_p + rho_m))
        wt_D = 2.0 * du * wt * rho * v * (2.0 / 9.0) * s * (s + 2)
        D_grid += float(np.sum(wt_D))
        data.append((s, v, wt_D, 2.0 * du * wt * rho))
    if D_inf is None:
        D_inf = D_grid
    return eta, D_inf, D_grid, data


def f_diff_kernel(zeta):
    out = np.empty_like(zeta)
    small = zeta < 1e-3
    zs = zeta[small]
    out[small] = (4.0 / (3.0 * np.sqrt(np.pi))) * zs * (1.0 - zs ** 2 / 5.0 + zs ** 4 / 21.0)
    zl = zeta[~small]
    out[~small] = (1.0 - 0.5 / zl ** 2) * erf(zl) + np.exp(-zl ** 2) / (zl * np.sqrt(np.pi))
    return out


def lattice_tracer_inf_limit(v, D):
    """Exact lim_{t->inf} |v|*t * Var[(1/t) int_0^t sigma(floor(v*tau), tau) dtau]
    for discrete-space (a=1) diffusing background G_lat(d, tau) = ive(|d|, 2*D*tau)."""
    dt = 1.0 / v
    i0, _ = quad(lambda u: 2.0 * (dt - u) * ive(0, 2.0 * D * u), 0.0, dt, limit=100)
    s_inf = i0
    for d in range(1, 500):
        if d <= 20:
            id_v, _ = quad(lambda u: (dt - abs(u)) * ive(d, 2.0 * D * (d * dt + u)), -dt, dt, limit=100)
        else:
            id_v = (dt ** 2) * ive(d, 2.0 * D * d * dt)
        s_inf += 2.0 * id_v
        if id_v < 1e-14 * i0:
            break
    return float(s_inf * v * v)


def ed_xxz_varQ_obc(L, Delta, ts):
    """Exact Sz-block ED of open XXZ chain H = sum (S^x S^x + S^y S^y + Delta S^z S^z)."""
    dim = 1 << L
    R = L // 2 - 1
    S_L = np.array([sum(0.5 if ((st >> j) & 1) else -0.5 for j in range(R + 1)) for st in range(dim)])
    by_n = [[] for _ in range(L + 1)]
    for st in range(dim):
        by_n[st.bit_count()].append(st)
    S2 = float(np.mean(S_L ** 2))
    corr_t = np.zeros(len(ts), dtype=np.float64)
    for nup in range(L + 1):
        sts = by_n[nup]
        m = len(sts)
        if m == 0:
            continue
        idx = {s: i for i, s in enumerate(sts)}
        H = np.zeros((m, m), dtype=np.float64)
        for i, st in enumerate(sts):
            diag = 0.0
            for j in range(L - 1):
                b1, b2 = (st >> j) & 1, (st >> (j + 1)) & 1
                diag += 0.25 * Delta if b1 == b2 else -0.25 * Delta
                if b1 != b2:
                    H[idx[st ^ (1 << j) ^ (1 << (j + 1))], i] += 0.5
            H[i, i] = diag
        sl_b = S_L[sts]
        if m == 1:
            corr_t += sl_b[0] ** 2
        else:
            evals, evecs = np.linalg.eigh(H)
            SL_e = (evecs.T * sl_b[None, :]) @ evecs
            W = SL_e ** 2
            dE = evals[:, None] - evals[None, :]
            for ti, t in enumerate(ts):
                corr_t[ti] += float(np.sum(W * np.cos(dE * t)))
    return {t: float(2.0 * (S2 - corr_t[ti] / dim)) for ti, t in enumerate(ts)}


def main():
    print("=== 1. Continuum vs discrete-lattice tracer variance limit (|v|*t*Var) ===")
    tracer_rows = []
    for v, D in [(1.5, 0.05), (1.5, 0.4244), (1.0, 0.4244), (0.5, 0.4244), (0.3, 0.4244)]:
        lim_lat = lattice_tracer_inf_limit(v, D)
        print(f"  v={v:.2f}, D={D:.4f} (v/D={v/D:5.2f}): lim |v|t*Var_lat = {lim_lat:.5f}  (static=1.0, cont=2.0)")
        tracer_rows.append({"v": v, "D": D, "v_over_D": v / D, "lim_lat": lim_lat})

    print("\n=== 2. Finite-Delta parameter-free D(t) and dVarQ = sqrt(D(t)*t/(4*pi)) - c0*sqrt(t) ===")
    models = {}
    for label, Delta, tau, ts in [
        ("D2_tau1", 2.0, 1.0, [4, 6, 8, 10, 25, 50, 100, 150, 200, 250, 300, 1000, 4000]),
        ("D4_tau0.5", 4.0, 0.5, [2, 4, 6, 8, 16, 64, 256]),
        ("D2_tau0", 2.0, 0.0, [4, 16, 64, 256, 1024, 4096]),
        ("D4_tau0", 4.0, 0.0, [4, 16, 64, 256, 1024, 4096]),
        ("D10_tau0", 10.0, 0.0, [4, 16, 64, 256, 1024, 4096]),
    ]:
        eta, D_inf, D_grid, data = build_species_data(Delta, tau=tau, Nu=600)
        c0 = np.sqrt(D_inf / (4.0 * np.pi))
        print(f"\n  [{label}] eta={eta:.5f}, D_inf={D_inf:.6f} (grid={D_grid:.6f}), c0={c0:.6f}")
        rows = []
        for t in ts:
            Df = De = Df_h = Ds_h = V_h = 0.0
            s_star = 0
            for s, v, wt_D, wt_rho in data:
                vt = v * t
                zeta = v * np.sqrt(t) / (2.0 * np.sqrt(D_inf))
                fb = (9.0 * s ** 2 / (s + 1) ** 4) * vt
                rk_f = np.minimum(f_diff_kernel(zeta), fb)
                rk_e = np.minimum(erf(zeta), fb)
                Df += float(np.sum(wt_D * rk_f))
                De += float(np.sum(wt_D * rk_e))
                if s == 1:
                    Df_h += float(np.sum(wt_D))
                    Ds_h += float(np.sum(wt_D))
                else:
                    Df_h += float(np.sum(wt_D * rk_f))
                    Ds_h += float(np.sum(wt_D * np.minimum(vt / np.maximum(vt, np.sqrt(2.0 * D_inf * t)), fb)))
                mob = vt > np.sqrt(2.0 * D_inf * t)
                if np.any(mob):
                    s_star = max(s_star, s)
                    V_h += float(np.sum(wt_rho[mob]) * s * (s + 2) / 9.0)
            dVf = (np.sqrt(Df / (4 * np.pi)) - c0) * np.sqrt(t)
            dVe = (np.sqrt(De / (4 * np.pi)) - c0) * np.sqrt(t)
            dVfh = (np.sqrt(Df_h / (4 * np.pi)) - c0) * np.sqrt(t)
            dVsh = (np.sqrt(Ds_h / (4 * np.pi)) - c0) * np.sqrt(t)
            if t in (4, 8, 25, 100, 300, 256, 4096):
                print(
                    f"    t={t:4d}: dVf={dVf:+.4f}, dVe={dVe:+.4f}, dVfh={dVfh:+.4f}, dVsh={dVsh:+.4f}, "
                    f"s*={s_star:2d}, V_fast_heur={V_h:.4f}"
                )
            rows.append(
                {
                    "t": float(t), "D_f": Df, "D_e": De, "dV_f": dVf, "dV_e": dVe,
                    "dV_fh": dVfh, "dV_sh": dVsh, "s_star": s_star, "V_fast_heur": V_h,
                }
            )
        models[label] = {"Delta": Delta, "tau": tau, "eta": eta, "D_inf": D_inf, "c0": c0, "rows": rows}

    print("\n=== 3. Continuous-time ED crossover (L=10 OBC, Delta=2..80) ===")
    ts_ed = [0.5, 1.0, 2.0, 4.0]
    ed_rows = []
    for Delta in [2.0, 4.0, 8.0, 20.0, 80.0]:
        res = ed_xxz_varQ_obc(10, Delta, ts_ed)
        c0 = np.sqrt(D_exact_xxz(Delta) / (4.0 * np.pi))
        print(f"  Delta={Delta:4.1f} (c0={c0:.5f}): " + ", ".join(f"t={t}:{res[t]:.6f}" for t in ts_ed))
        ed_rows.append({"Delta": Delta, "c0": c0, "VarQ": {str(t): res[t] for t in ts_ed}})

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "finite_delta_data.json")
    with open(out_path, "w") as fp:
        json.dump({"tracer_inf_limit": tracer_rows, "models": models, "ed_crossover_L10": ed_rows}, fp, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
