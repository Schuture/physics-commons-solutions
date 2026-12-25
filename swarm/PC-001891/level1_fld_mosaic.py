#!/usr/bin/env python3
"""
Level 1: Quantitative predictions of phenomenological 3D frustration-limited domain (FLD)
mosaic theory (Kivelson et al. 1995; Tarjus et al. 2000, 2005 [arXiv:cond-mat/0509127,
Eqs. (30)-(38)]) for excess specific heat c_exc(T, K), temperature susceptibility chi_T(t),
four-point dynamic susceptibility chi_4(t), and Berthier-Biroli ratio R(T, K).

Compares two domain-strain scalings in F(L,T) = sigma(T) L^2 - phi(T) L^3 + s(T) L^5:
  (A) KKT (1995) ansatz: L* = K^{-1/2} t^nu, sigma = t^{2nu} => Delta E* ~ K^{-1} t^{4nu}
      (psi = 8/3 for nu = 2/3), requiring s = sigma / (2 L*^3) ~ K^{3/2} t^{-nu}.
  (B) Physical 3D Coulomb strain: s = K m^2 = K t^{(1+eta)nu}, sigma = t^{2nu}
      => L* ~ K^{-1/3} t^{(1-eta)nu/3}, Delta E* ~ K^{-2/3} t^{(8-2eta)nu/3}
      (psi = 1.665 for 3D Ising nu=0.6301, eta=0.0363), and exact RG crossover
      t_K ~ K^{1/[(4-eta)nu]} (0.400 for 3D Ising, 0.500 MF, 0.250 spherical).

Also compares against RFOT mosaic scaling (s_c ~ T - T_K, theta = 2, psi = 2).
"""
import json
import os
import numpy as np
from scipy import optimize


def fld_mosaic_observables(T_over_Tstar, K, nu=2.0 / 3.0, b=1.0, m_sh=0.0, kappa=1.0,
                           B0=1.0, c_bg=1.5, mode="KKT", eta=0.0, n_quad=320, Lmax_fac=4.5):
    """Exact domain-ensemble averages for the TKV FLD mosaic model (T* = a = tau_inf = 1, E_inf = 0)."""
    t = 1.0 - T_over_Tstar
    T = T_over_Tstar
    assert 0.0 < T < 1.0 and K > 0.0

    def params(T_val):
        tt = 1.0 - T_val
        if mode == "KKT":
            Ls = K**(-0.5) * tt**nu
            sig = tt**(2.0 * nu)
            ss = sig / (2.0 * Ls**3)
            ph = tt**(3.0 * nu)
            psi_val = 4.0 * nu
        elif mode == "Coulomb":
            sig = tt**(2.0 * nu)
            ss = K * tt**((1.0 + eta) * nu)
            Ls = (sig / (2.0 * ss))**(1.0 / 3.0)
            ph = tt**(3.0 * nu)
            psi_val = (8.0 - 2.0 * eta) * nu / 3.0
        else:
            raise ValueError(f"Unknown mode: {mode}")
        return Ls, sig, ss, ph, psi_val

    Lstar, sigma, s_coeff, phi, psi = params(T)
    gamma = B0 * sigma * Lstar**2 / T

    def f_dom(x):
        return kappa * x**2 - 1.5 * x**3 + 0.5 * x**5

    res = optimize.minimize_scalar(f_dom, bounds=(0.05, 3.0), method="bounded")
    fmin = res.fun

    # Gauss-Legendre quadrature on [0, Lmax_fac]
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_quad)
    xs = 0.5 * Lmax_fac * (gl_x + 1.0)
    ws = 0.5 * Lmax_fac * gl_w
    fx = f_dom(xs) - fmin

    def domain_dist(T_val):
        Ls, sig, ss, ph, _ = params(T_val)
        gam = B0 * sig * Ls**2 / T_val
        lp = -gam * fx
        mlp = float(np.max(lp))
        un = np.exp(lp - mlp)
        Z = float(np.sum(ws * un))
        p = un / Z
        wv = (ws * p * xs**3) / float(np.sum(ws * p * xs**3))
        bE = b * gam * (xs**2 - m_sh * xs**5)
        if m_sh > 0.0:
            bE = np.maximum(bE, 0.0)
        return Ls, sig, ss, ph, gam, p, wv, Z, mlp, bE

    _, _, _, _, _, p, wv, Z, mlp, bE = domain_dist(T)
    ln_tau_avg = float(np.sum(wv * np.minimum(bE, 500.0)))
    tau_guess = float(np.exp(ln_tau_avg))
    tau_x = np.exp(np.minimum(bE, 500.0))

    s_grid = np.geomspace(1e-3, 1e3, 161)
    t_grid = s_grid * tau_guess
    v1 = float(np.sum(ws * p * xs**3)) * Lstar**3
    wp_x6 = (ws * p * xs**6) / float(np.sum(ws * p * xs**3)) * Lstar**3

    ratio = t_grid[:, None] / tau_x[None, :]
    ex = np.exp(-np.minimum(ratio, 700.0))
    f_alpha = ex @ wv
    chi4_coop = (ex * (1.0 - ex)) @ wp_x6

    i_pk = int(np.argmax(chi4_coop))
    chi4_coop_pk = float(chi4_coop[i_pk])

    if f_alpha[0] > np.e**-1 > f_alpha[-1]:
        tau_a = float(np.exp(np.interp(np.e**-1, f_alpha[::-1], np.log(t_grid[::-1]))))
        y = np.log(-np.log(np.clip(f_alpha, 1e-12, 1.0 - 1e-12)))
        lt = np.log(t_grid)
        beta_kww = float(np.interp(np.log(tau_a), 0.5 * (lt[:-1] + lt[1:]), np.diff(y) / np.diff(lt)))
    else:
        tau_a, beta_kww = tau_guess, 1.0

    def f_exc_at_T(T_val):
        Ls, sig, ss, ph, gam, pp, _, ZZ, m_lp, _ = domain_dist(T_val)
        phi_min = 1.5 * (2.0 * ss * sig**2)**(1.0 / 3.0) - ph
        vmean = float(np.sum(ws * pp * xs**3)) * Ls**3
        lnZ_dom = np.log(Ls * ZZ) + m_lp - gam * fmin
        f_fluct = -T_val * lnZ_dom / vmean
        return phi_min, f_fluct

    def f_alpha_at_T(T_val):
        _, _, _, _, _, _, wvv, _, _, bEE = domain_dist(T_val)
        tx = np.exp(np.minimum(bEE, 500.0))
        rr = t_grid[:, None] / tx[None, :]
        return np.exp(-np.minimum(rr, 700.0)) @ wvv

    hT = min(1e-4, 0.1 * min(t, T))
    fm0, ff0 = f_exc_at_T(T)
    fmp, ffp = f_exc_at_T(T + hT)
    fmm, ffm = f_exc_at_T(T - hT)
    c_bulk = float(-T * (fmp - 2.0 * fm0 + fmm) / hT**2)
    c_fluct = float(-T * (ffp - 2.0 * ff0 + ffm) / hT**2)
    c_exc = c_bulk + c_fluct
    c_tot = c_bg + c_exc

    chiT = (f_alpha_at_T(T + hT) - f_alpha_at_T(T - hT)) / (2.0 * hT)
    chi4_therm = (T**2 * chiT**2) / max(c_tot, 1e-6)
    chi4_nvt = chi4_coop + chi4_therm
    i_nvt = int(np.argmax(chi4_nvt))
    i_th = int(np.argmax(chi4_therm))

    # Laplace asymptotics (kappa=1, m_sh=0, gamma >> 1)
    dE_star = b * B0 * sigma * Lstar**2
    chi4_coop_asym = 0.25 * Lstar**3
    chiT_asym = -(1.0 / np.e) * (dE_star / T**2) * (1.0 + psi * T / t)
    chi4_therm_asym = (T**2 * chiT_asym**2) / max(c_tot, 1e-6)

    xi0 = t**(-nu)
    return dict(
        mode=mode, nu=nu, eta=eta, psi=psi, K=K, T=T, t=t,
        Lstar=Lstar, xi0=xi0, valid_Lstar_ge_xi0=bool(Lstar >= xi0),
        gamma=gamma, dE_star=dE_star, tau_a=tau_a, beta_kww=beta_kww,
        c_bulk=c_bulk, c_fluct=c_fluct, c_exc=c_exc, c_tot=c_tot,
        chi4_coop_pk=chi4_coop_pk, chi4_coop_asym=chi4_coop_asym,
        chi4_therm_pk=float(chi4_therm[i_th]),
        chi4_therm_asym=float(chi4_therm_asym),
        chi4_therm_b2_asym=float(chi4_therm_asym * beta_kww**2),
        chi4_nvt_pk=float(chi4_nvt[i_nvt]), t_pk_nvt=float(t_grid[i_nvt]),
        R_nvt=float(chi4_therm[i_nvt] / chi4_nvt[i_nvt]),
        v1=v1,
    )


def main():
    out = {"convergence": [], "tables": [], "slopes": {}, "rfot": []}

    print("=== Quadrature convergence (KKT, K=0.05, T/T*=0.65, kappa=1.0) ===")
    for nq in [80, 160, 320, 640]:
        r = fld_mosaic_observables(0.65, 0.05, n_quad=nq)
        out["convergence"].append({"n_quad": nq, "c_bulk": r["c_bulk"], "c_fluct": r["c_fluct"],
                                   "tau_a": r["tau_a"], "chi4_coop_pk": r["chi4_coop_pk"],
                                   "chi4_therm_pk": r["chi4_therm_pk"], "R_nvt": r["R_nvt"]})
        print(f"  nq={nq:3d}: c_bulk={r['c_bulk']:+.8f} c_fl={r['c_fluct']:+.8f} "
              f"tau={r['tau_a']:.6e} c4_coop={r['chi4_coop_pk']:.6f} c4_th={r['chi4_therm_pk']:.6f} R={r['R_nvt']:.6f}")

    for mode, nu, eta in [("KKT", 2.0 / 3.0, 0.0), ("Coulomb", 0.6301, 0.0363)]:
        print(f"\n=== Mode: {mode} (nu={nu}, eta={eta}) ===")
        for K in [0.20, 0.05, 0.01]:
            for T in [0.85, 0.80, 0.75, 0.70, 0.65, 0.55]:
                r = fld_mosaic_observables(T, K, mode=mode, nu=nu, eta=eta, n_quad=320)
                out["tables"].append(r)
                flag = "OK" if r["valid_Lstar_ge_xi0"] else "L*<xi0"
                print(f"  K={K:.2f} T={T:.2f} [{flag:6s}] L*={r['Lstar']:5.2f} dE*={r['dE_star']:6.2f} "
                      f"c_bulk={r['c_bulk']:+.3f} c_fl={r['c_fluct']:+.3f} c_exc={r['c_exc']:+.3f} "
                      f"c4_coop={r['chi4_coop_pk']:6.2f} c4_th={r['chi4_therm_pk']:6.2f} "
                      f"(b2*asym={r['chi4_therm_b2_asym']:6.2f}) beta={r['beta_kww']:.3f} R={r['R_nvt']:.4f}")

    print("\n=== Exact asymptotic slopes d ln(chi4)/d ln(ln tau) at K=1e-4, t->0 ===")
    for mode, nu, eta, th_coop, th_th in [
        ("KKT", 2.0 / 3.0, 0.0, 0.75, 2.0 - 1.0 / (2.0 * (2.0 / 3.0))),
        ("Coulomb", 0.6301, 0.0363, 3.0 * (1.0 - 0.0363) / (8.0 - 2.0 * 0.0363),
         2.0 - 3.0 / ((4.0 - 0.0363) * 0.6301)),
    ]:
        r1 = fld_mosaic_observables(0.98, 1e-4, mode=mode, nu=nu, eta=eta)
        r2 = fld_mosaic_observables(0.99, 1e-4, mode=mode, nu=nu, eta=eta)
        sl_coop = np.log(r2["chi4_coop_asym"] / r1["chi4_coop_asym"]) / np.log(r2["dE_star"] / r1["dE_star"])
        ct1 = (r1["dE_star"] / (r1["t"] * r1["T"]))**2
        ct2 = (r2["dE_star"] / (r2["t"] * r2["T"]))**2
        sl_th = np.log(ct2 / ct1) / np.log(r2["dE_star"] / r1["dE_star"])
        out["slopes"][mode] = {"coop_num": float(sl_coop), "coop_exact": float(th_coop),
                               "therm_num": float(sl_th), "therm_exact": float(th_th)}
        print(f"  {mode:7s}: coop={sl_coop:.4f} (exact {th_coop:.4f}), therm={sl_th:.4f} (exact {th_th:.4f})")

    print("\n=== RFOT mosaic reference (T_K=1, xi=(T-1)^-1, dE*=(T-1)^-2, c_tot=2.5) ===")
    for T in [1.80, 1.50, 1.30, 1.20, 1.15]:
        dE = (T - 1.0)**(-2)
        ln_tau = dE / T
        xi = (T - 1.0)**(-1)
        c4_coop = 0.25 * xi**3
        dln_tau_dT = -dE / T**2 - 2.0 * dE / (T * (T - 1.0))
        c4_th = (T**2 * (dln_tau_dT / np.e)**2) / 2.5
        R = c4_th / (c4_coop + c4_th)
        out["rfot"].append({"T": T, "xi": xi, "ln_tau": ln_tau, "c4_coop": c4_coop, "c4_th": c4_th, "R": R})
        print(f"  T={T:.2f}: xi={xi:5.2f} ln_tau={ln_tau:6.2f} c4_coop={c4_coop:7.2f} c4_th={c4_th:9.2f} R={R:.4f}")

    os.makedirs("data", exist_ok=True)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "level1_data.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
