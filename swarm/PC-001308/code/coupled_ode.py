#!/usr/bin/env python3
"""
Two-stage coupled 4-ODE model for 2D Fadeev island coalescence (exact geometry of coal2d & Ng+2015).

Normalized units: length = lambda, B = B0, rho = n0*mi, VA = B0/sqrt(mu0*n0*mi),
tau0 = lambda/VA, global Alfven time tA = Lx/VA = 4*pi. Scale separation Lambda = lambda/di.

State y = [x, v, phi, delta]:
  x     = shrinking-island half-separation x_X_sep(t) / 2  (starts at x0(pert); unperturbed x_eq = pi)
  v     = -dx/dt  (> 0 approaching, < 0 during magnetic-pileup rebound/sloshing)
  phi   = reconnected flux Delta_psi(t) in [0, phi0(pert)]
  delta = current-sheet half-thickness HWHM / lambda  (starts at delta0 = 1.186)

Physical structure (directly motivated by 2D Fadeev PDE trajectories):
  Stage I (ideal approach, x > x_col):
    Current sheet stays wide (delta ~ delta0), upstream field stays flat (Bm ~ B_eq = 0.470),
    and the perturbation grows from the exact perturbed initial separation x0(pert) with
    linear-to-nonlinear ideal attraction F_att.
  Stage II (sheet collision, x < x_col):
    Sheet collapses toward delta_target (di-scale for Hall/10m, Sweet-Parker for resistive),
    upstream density drops from n_X0 = 2.53 to ~0.95*n_eq = 1.14, and remaining unreconnected
    flux compresses into the closing gap w(x, di) = sqrt(x^2 + (c_di_gap*di)^2 + w_floor^2):
      B_m(x, phi; di) = B_eq * (1 - phi/phi0) * [1 + c_p * softplus(x_col - x) / w(x, di)].
    Reconnection follows the local-to-global coupling law:
      dphi/dt = R_eff * B_m * (B_m / sqrt(n_m)),   E_R = (dphi/dt) / B'^2,
    where R_loc = R_fast whenever R_fast is supplied (for Hall-MHD, 10-moment, or resistive
    runs in Mode A), and falls back to the Sweet-Parker formula c_sp / sqrt(S_lam * vAm)
    when Lambda <= 0 and R_fast is None (Mode A-SP / Mode B resistive closure).
    Island momentum balance couples global driving, magnetic pileup repulsion, and damping:
      dv/dt = [F_att(x, phi_rem) - L_s * 0.5 * max(0, B_m^2 - B_eq^2) - c_damp * v] / M_eff.
"""
import json, math
import numpy as np
from scipy.integrate import solve_ivp


def geom(eps=0.4, n_b=0.2, pert=0.1, gamma=5.0/3.0):
    B_p = eps / math.sqrt(1.0 - eps*eps)
    xs = np.linspace(0.5*math.pi, 1.8*math.pi, 20000)
    ay = -np.log(1.0 + eps*np.cos(xs)) - 2.0*pert*np.cos(0.5*xs)
    iX = int(np.argmax(ay))
    x_X1 = float(xs[iX])
    x0 = 2.0 * math.pi - x_X1  # half of x_X_sep(0)
    bz = np.gradient(ay, xs)
    Bm0 = float(np.max(np.abs(bz)))
    phi0_exact = float(ay[iX] - (-math.log(1.0 + eps) + 2.0*pert))
    n_X0 = (1.0 - eps*eps) / (1.0 + eps*math.cos(x_X1))**2 + n_b
    return dict(
        eps=eps, n_b=n_b, pert=pert, gamma=gamma, tA=4.0*math.pi,
        B_p=B_p, norm_ER=B_p*B_p, phi0=phi0_exact, x0=x0, Bm0=Bm0, n_X0=n_X0,
    )


def softplus(z, s=0.15):
    u = z / s
    return z if u > 35.0 else s * math.log1p(math.exp(max(-35.0, u)))


def solve_coupled_ode(
    Lambda,
    R_fast=None,         # prescribed/measured local rate (if None & Lambda<=0: Sweet-Parker closure)
    S_lam=None,          # Lundquist number S_lambda = lambda*V_A/eta (for resistive delta_tgt and SP rate)
    pert=0.1,
    # Universal calibrated parameters (Mode A: 6 scalars fit on q256_hmhd_L2p5, q512_hmhd_L10, q512_res_S500)
    gamma_id=0.2867,
    L_s=0.9993,
    c_p=3.1757,
    c_di_gap=0.9716,
    c_damp=0.2308,
    x_col=2.0223,
    # Fixed geometric/physical constants
    k_nl=0.28,
    M_eff=1.0,
    w_floor=0.22,
    B_eq=0.470,
    R_floor=0.005,
    c_sp=1.25,
    t_max_tA=2.5,
    n_eval=500,
    eps=0.4,
    n_b=0.2,
):
    Gp = geom(eps, n_b, pert)
    tA = Gp["tA"]
    x0 = Gp["x0"]
    phi0 = Gp["phi0"]
    norm_ER = Gp["norm_ER"]
    x_eq = math.pi
    n_eq = 1.0 + n_b
    di = (1.0 / Lambda) if Lambda > 0 else 0.0
    delta0 = 1.186

    def aux(y):
        x, v, phi, delta = y
        xc = max(0.05, min(1.15 * x_eq, float(x)))
        phi_c = max(0.0, min(phi0, float(phi)))
        del_c = max(0.02, float(delta))
        f_rem = max(0.0, (phi0 - phi_c) / phi0)

        comp = softplus(x_col - xc, s=0.15)
        w = math.sqrt(xc * xc + (c_di_gap * di) ** 2 + w_floor * w_floor)
        B_m = B_eq * f_rem * (1.0 + c_p * comp / w)

        f_col = 1.0 / (1.0 + math.exp(max(-40.0, min(40.0, (xc - x_col) / 0.14))))
        n_m = 2.53 * (1.0 - f_col) + (0.95 * n_eq) * f_col
        vAm = B_m / math.sqrt(n_m)

        if Lambda <= 0.0:
            S_val = S_lam if S_lam is not None else 1000.0
            del_tgt = 1.0 / math.sqrt(max(1.0, S_val * max(vAm, 0.25)))
            if R_fast is not None:
                R_loc = float(R_fast)
            else:
                R_loc = c_sp / math.sqrt(max(10.0, S_val * max(vAm, 0.25)))
            f_on = 1.0 / (1.0 + (del_c / 0.22) ** 2)
        else:
            del_tgt = max(0.04, 0.25 * di)
            R_loc = 0.20 if R_fast is None else float(R_fast)
            f_on = 1.0 / (1.0 + (del_c / max(0.28, 1.5 * di)) ** 2)

        R_eff = R_loc * f_on + R_floor * (1.0 - f_on)
        dphi = 0.0 if f_rem <= 1e-5 else R_eff * B_m * vAm

        disp = max(0.0, x_eq - xc)
        F_att = (gamma_id ** 2) * disp * (1.0 + k_nl * disp) * math.tanh(xc / 0.5) * (f_rem ** 0.5)
        F_mag = L_s * 0.5 * max(0.0, B_m * B_m - B_eq * B_eq)
        return dict(
            x=xc, w=w, B_m=B_m, n_m=n_m, vAm=vAm, R_eff=R_eff,
            dphi=dphi, F_att=F_att, F_mag=F_mag, E_R=dphi / norm_ER,
            del_tgt=del_tgt, f_col=f_col,
        )

    def rhs(t, y):
        x, v, phi, delta = y
        a = aux(y)
        dx = -v
        dv = (a["F_att"] - a["F_mag"] - c_damp * v) / M_eff
        dphi = a["dphi"]
        ddel = -4.0 * a["f_col"] * (delta - a["del_tgt"])
        return [dx, dv, dphi, ddel]

    t_end = t_max_tA * tA
    t_eval = np.linspace(0.0, t_end, n_eval)
    y0 = [x0, gamma_id * (x_eq - x0), 0.0, delta0]
    sol = solve_ivp(rhs, (0.0, t_end), y0, t_eval=t_eval, method="RK45", rtol=1e-6, atol=1e-8)
    t_tA = sol.t / tA
    sep = 2.0 * sol.y[0]
    phi = sol.y[2]
    auxs = [aux(sol.y[:, i]) for i in range(len(sol.t))]
    Bm = np.array([a["B_m"] for a in auxs])
    ER = np.array([a["E_R"] for a in auxs])

    def avg(tw):
        return float(np.interp(tw, t_tA, phi)) / (tw * tA * norm_ER)

    # Strict pre-merger rebound amplitude: max rise of x_X_sep after a local minimum while phi < 0.88*phi0
    reb_amp = 0.0
    t_reb = None
    m = (t_tA > 0.6) & (t_tA < 2.2) & (phi < 0.88 * phi0)
    idx = np.where(m)[0]
    for ii in range(1, len(idx) - 1):
        i = idx[ii]
        if sep[i] <= sep[i - 1] and sep[i] <= sep[i + 1]:
            later = np.where((t_tA > t_tA[i]) & (phi < 0.92 * phi0))[0]
            if len(later):
                rise = float(np.max(sep[later]) - sep[i])
                if rise > reb_amp:
                    reb_amp = rise
                    t_reb = float(t_tA[i])

    return dict(
        Lambda=Lambda, t_tA=t_tA, x_X_sep=sep, phi=phi, Bm=Bm, ER=ER,
        ER_pk=float(np.max(ER)), t_pk=float(t_tA[int(np.argmax(ER))]),
        ER_1p0=avg(1.0), ER_1p5=avg(1.5), ER_2p0=avg(2.0), ER_2p5=avg(2.5),
        Bm_max=float(np.max(Bm)), phi_end=float(phi[-1]),
        reb_amp=reb_amp, rebound=(reb_amp > 0.08), t_reb=t_reb,
    )


if __name__ == "__main__":
    print("Exact perturbed Fadeev geom (pert=0.10):", json.dumps(geom(0.4, 0.2, 0.1), indent=2))
    print("Exact perturbed Fadeev geom (pert=0.05):", json.dumps(geom(0.4, 0.2, 0.05), indent=2))
    for R in [0.04, 0.08, 0.15, 0.25]:
        o = solve_coupled_ode(10.0, R_fast=R)
        print(f"L=10 R={R:.2f}: ER_pk={o['ER_pk']:.3f} @tA={o['t_pk']:.2f} Bm={o['Bm_max']:.3f} reb_amp={o['reb_amp']:.2f}")
