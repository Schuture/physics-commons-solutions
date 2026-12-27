"""Variational 2nd-order Extended Thomas-Fermi (ETF) inner-crust solver across
all 6 competing geometries: sphere (droplet), rod (cylinder/spaghetti),
slab (plate/lasagna), tube (bucatini / inverted cylinder), bubble (Swiss cheese /
inverted sphere), and uniform matter, in cold charge-neutral beta equilibrium.

Supports three smooth profile parametrizations with exact analytic 1st & 2nd
derivatives:
  - 'strd': Eq. (5) of Pearson, Chamel & Potekhin (2020), Phys. Rev. C 101, 015802
            (arXiv:2001.03876) — used for direct BSk24 benchmarking.
  - 'softd': Eqs. (14) and (16) of Shchechilin et al. (2024), Phys. Rev. C 109, 055802
             (arXiv:2404.04020) — C^infty with f'(0)=f'(R)=0 and lasagna-antilasagna symmetry.
  - 'cosws': strictly C^infty periodic Woods-Saxon profile using cos(pi*xi/R),
             satisfying f'(0)=f'(R)=0 and exact lasagna-antilasagna symmetry
             f(R-z) = 1 - f(z) at C = R/2 (cf. Shchechilin et al. 2024, arXiv:2404.04020).
"""

import numpy as np
from scipy.optimize import minimize
from skyrme import (
    SkyrmeForce, M_N, M_P, electron_thermo, skyrme_fields_and_etf,
    skyrme_U_from_etf_profile, ws_coulomb, beta_eq_uniform
)

GEOMS = ("sphere", "rod", "slab", "tube", "bubble")


def _gl_grid(R, n_pts):
    """Gauss-Legendre nodes and weights on [0, R], excluding exact endpoints."""
    x, w = np.polynomial.legendre.leggauss(n_pts)
    xi = 0.5 * R * (x + 1.0)
    wt = 0.5 * R * w
    return xi, wt


def _geom_vol_jac(geom, xi, R):
    if geom in ("sphere", "bubble"):
        return (4.0 * np.pi / 3.0) * R**3, 4.0 * np.pi * xi**2
    elif geom in ("rod", "tube"):
        return np.pi * R**2, 2.0 * np.pi * xi
    elif geom == "slab":
        return 2.0 * R, 2.0 * np.ones_like(xi)
    raise ValueError(geom)


def profile_f_d1_d2(xi, R, C, a, kind="cosws"):
    """Return (f, f', f'') with exact analytic derivatives.

    kind='cosws': u(xi) = (cos(pi*C/R) - cos(pi*xi/R)) / (sin(pi*C/R)*pi*a/R)
      Wait: near C -> 0 or R, use regularized denominator sqrt(sin^2 + 0.04).
    kind='strd': Eq. (5) of 2001.03876:
      u(xi) = ((C - R)/(xi - R))^2 - 1 + (xi - C)/a
    """
    if kind == "cosws":
        sC = np.sin(np.pi * C / R)
        scale = np.pi / R
        denom = np.sqrt(sC * sC + 0.04) * scale * a
        cC = np.cos(np.pi * C / R)
        cx = np.cos(scale * xi)
        sx = np.sin(scale * xi)
        u = (cC - cx) / denom
        du = (scale * sx) / denom
        d2u = (scale * scale * cx) / denom
    elif kind == "softd":
        # Eqs. (14) and (16) of Shchechilin et al. (2024, arXiv:2404.04020):
        # f(xi) = (R-xi)^2 / ((R-xi)^2 + ((C-R)/C)^2 * xi^2 * exp((xi-C)/a))
        alpha = ((C - R) / C) ** 2
        x_exp = (xi - C) / a
        s = np.maximum(x_exp, 0.0)
        em_s = np.exp(-s)
        e_p = np.exp(x_exp - s)
        N = (R - xi) ** 2 * em_s
        N1 = -2.0 * (R - xi) * em_s
        N2 = 2.0 * em_s
        M = alpha * (xi ** 2) * e_p
        M1 = alpha * (2.0 * xi + xi ** 2 / a) * e_p
        M2 = alpha * (2.0 + 4.0 * xi / a + xi ** 2 / (a * a)) * e_p
        D = N + M
        D1 = N1 + M1
        D2 = N2 + M2
        f = N / D
        f1 = (N1 * D - N * D1) / (D * D)
        f2 = (N2 * D - N * D2) / (D * D) - 2.0 * D1 * f1 / D
        return f, f1, f2
    elif kind == "strd":
        xmR = xi - R
        CmR = C - R
        ratio = CmR / xmR
        u = ratio * ratio - 1.0 + (xi - C) / a
        du = -2.0 * (CmR * CmR) / (xmR**3) + 1.0 / a
        d2u = 6.0 * (CmR * CmR) / (xmR**4)
    else:
        raise ValueError(kind)

    uc = np.clip(u, -80.0, 80.0)
    eu = np.exp(uc)
    f = 1.0 / (1.0 + eu)
    # df/du = -f*(1-f), d2f/du2 = f*(1-f)*(1 - 2*f)
    # For large |u|, suppress derivatives to avoid 0*inf
    mask = np.abs(u) < 70.0
    g1 = np.where(mask, -f * (1.0 - f), 0.0)
    g2 = np.where(mask, f * (1.0 - f) * (1.0 - 2.0 * f), 0.0)
    f1 = g1 * du
    f2 = g2 * du * du + g1 * d2u
    return f, f1, f2


def build_densities(geom, xi, wt, R, n_bar, Yp, nBn, Cn, an, nBp, Cp, ap, kind="cosws"):
    """Construct (nn, dnn, d2nn, np_, dnp, d2np) enforcing EXACT average densities
    <n_n> = (1-Yp)*n_bar and <n_p> = Yp*n_bar.
    Normal phases ('sphere','rod','slab') have nL >= 0; inverted ('tube','bubble')
    have nL <= 0.
    """
    vol, jac = _geom_vol_jac(geom, xi, R)
    nn_bar = (1.0 - Yp) * n_bar
    np_bar = Yp * n_bar

    fn, fn1, fn2 = profile_f_d1_d2(xi, R, Cn, an, kind=kind)
    fp, fp1, fp2 = profile_f_d1_d2(xi, R, Cp, ap, kind=kind)

    avg_fn = np.sum(wt * jac * fn) / vol
    avg_fp = np.sum(wt * jac * fp) / vol
    if abs(avg_fn) < 1e-10 or abs(avg_fp) < 1e-10:
        return None
    nLn = (nn_bar - nBn) / avg_fn
    nLp = (np_bar - nBp) / avg_fp

    nn = nBn + nLn * fn
    np_ = nBp + nLp * fp
    if np.min(nn) < 1e-9 or np.min(np_) < 1e-9:
        return None
    # Enforce correct topology sign (no cheating where sphere turns into bubble)
    if geom in ("sphere", "rod", "slab"):
        if nLn < -1e-6 or nLp < -1e-6:
            return None
    else:
        if nLn > 1e-6 or nLp > 1e-6:
            return None
    return (nn, nLn * fn1, nLn * fn2, np_, nLp * fp1, nLp * fp2, nLn, nLp)


def eval_etf_cell(f: SkyrmeForce, geom, n_bar, params, n_pts=160, kind="cosws",
                  include_so=True, weiz_scale=1.0, order_etf=2, return_details=False):
    """Evaluate total energy per nucleon e [MeV] for parameter vector:
      params = [R, Yp, bn_frac, cn_frac, an, bp_frac, cp_frac, ap]
    where:
      - Normal phases (sphere, rod, slab): nBn = bn_frac * nn_bar in [0, nn_bar],
                                           nBp = bp_frac * np_bar in [0, np_bar].
      - Inverted phases (tube, bubble):    nBn = nn_bar + bn_frac * (0.14 - nn_bar) in [nn_bar, 0.14],
                                           nBp = np_bar + bp_frac * (0.06 - np_bar) in [np_bar, 0.06].
    """
    R, Yp, bn_f, cn_f, an, bp_f, cp_f, ap = params
    if R < 4.0 or R > 45.0 or Yp < 1e-4 or Yp > 0.25 or an < 0.25 or ap < 0.25:
        return 1e9 if not return_details else None
    if cn_f < 0.05 or cn_f > 0.95 or cp_f < 0.05 or cp_f > 0.95:
        return 1e9 if not return_details else None

    nn_bar = (1.0 - Yp) * n_bar
    np_bar = Yp * n_bar
    if geom in ("sphere", "rod", "slab"):
        nBn = bn_f * nn_bar
        nBp = bp_f * np_bar
    else:
        # Parameterize inverted phases by cavity minimum fraction (0 < n_cav < n_bar)
        # so np(0) > 0 and nn(0) > 0 are GUARANTEED for every feasible parameter vector!
        # Here bn_f, bp_f in [0.001, 0.995] represent n_cav_q / n_bar_q!
        n_cav_n = bn_f * nn_bar
        n_cav_p = bp_f * np_bar
        xi, wt = _gl_grid(R, n_pts)
        fn, fn1, fn2 = profile_f_d1_d2(xi, R, cn_f * R, an, kind=kind)
        fp, fp1, fp2 = profile_f_d1_d2(xi, R, cp_f * R, ap, kind=kind)
        vol, jac = _geom_vol_jac(geom, xi, R)
        avg_fn = np.sum(wt * jac * fn) / vol
        avg_fp = np.sum(wt * jac * fp) / vol
        dn_f = float(fn[0]) - avg_fn
        dp_f = float(fp[0]) - avg_fp
        if dn_f < 1e-6 or dp_f < 1e-6:
            return 1e9 if not return_details else None
        nBn = nn_bar + (nn_bar - n_cav_n) * avg_fn / dn_f
        nBp = np_bar + (np_bar - n_cav_p) * avg_fp / dp_f

    xi, wt = _gl_grid(R, n_pts)
    Cn = cn_f * R
    Cp = cp_f * R
    built = build_densities(geom, xi, wt, R, n_bar, Yp, nBn, Cn, an, nBp, Cp, ap, kind=kind)
    if built is None:
        return 1e9 if not return_details else None
    nn, dnn, d2nn, np_, dnp, d2np, nLn, nLp = built

    eps_sky, Bn, Bp, Wn, Wp, tn, tp, Jn, Jp = skyrme_fields_and_etf(
        f, geom, xi, nn, dnn, d2nn, np_, dnp, d2np,
        include_so=include_so, weiz_scale=weiz_scale, order_etf=order_etf
    )
    if not np.all(np.isfinite(eps_sky)):
        return 1e9 if not return_details else None

    vol, jac = _geom_vol_jac(geom, xi, R)
    A = n_bar * vol
    E_sky = np.sum(wt * jac * eps_sky)
    E_c, _, Vc, E_dir, E_ex = ws_coulomb(geom, xi, wt, np_, np_bar, drop_coul_ex=f.drop_coul_ex, R=R)
    eps_e, P_e, mu_e = electron_thermo(np_bar)
    e_e = eps_e / n_bar
    # Shifted by M_N c^2: rest mass term is Yp*(M_P - M_N) + Yp*M_E = -Yp*Q_{n,beta}
    # Since eps_e INCLUDES M_E * n_e, we subtract Yp*(M_N - M_P)
    e_tot = (E_sky + E_c) / A + e_e - Yp * (M_N - M_P)

    if not return_details:
        return float(e_tot)

    # Full details including single-particle potentials for Bloch stage
    eps_sky2, Bn, Bp, Un, Up, Wn, Wp, Jn, Jp = skyrme_U_from_etf_profile(
        f, geom, xi, nn, dnn, d2nn, np_, dnp, d2np,
        include_so=include_so, weiz_scale=weiz_scale, order_etf=order_etf
    )
    Up_tot = Up + Vc
    # Fill fraction u = (int (np - np_dilute) dV) / ((np_dense - np_dilute) * V)
    if geom in ("sphere", "rod", "slab"):
        np_dil = float(np_[-1]); np_den = float(np_[0])
        nn_dil = float(nn[-1]); nn_den = float(nn[0])
        Up_dil = float(Up_tot[-1])
        u_fill = (np_bar - np_dil) / max(np_den - np_dil, 1e-12)
        u_n = (nn_bar - nn_dil) / max(nn_den - nn_dil, 1e-12)
    else:
        np_dil = float(np_[0]); np_den = float(np_[-1])
        nn_dil = float(nn[0]); nn_den = float(nn[-1])
        Up_dil = float(Up_tot[0])
        # Volume fraction of dense nuclear phase = 1 - void fraction
        u_fill = (np_bar - np_dil) / max(np_den - np_dil, 1e-12)
        u_n = (nn_bar - nn_dil) / max(nn_den - nn_dil, 1e-12)

    # Z: proton number in sphere/bubble cell, per fm in rod/tube, per fm^2 in slab
    Z = np_bar * vol
    # Thermodynamic bulk-background chemical potentials & pressure (exact in WS equilibrium)
    from skyrme import skyrme_bulk_thermo
    _, mun_bg, mup_bg, P_bg = skyrme_bulk_thermo(f, nn_dil, np_dil)
    # Note: chemical potential of proton in beta eq from bulk neutron & electron:
    # mu_p_beta = mu_n_bg - mu_e + (M_N - M_P)
    mup_beta = float(mun_bg - mu_e + (M_N - M_P))
    # Classical WS drip indicator: mu_p_beta - Up_dil (with Vc shifted so <Vc>=0 -> compare carefully!)
    # Wait: in beta equilibrium with uniform electrons, mu_p(exact) = mu_n_bg - mu_e_eff + (M_N-M_P)
    # where mu_e_eff = mu_e - <Vc> = mu_e (since we chose gauge <Vc>=0!).
    # Verify exactness: Up_tot(xi) + <shift> = Up(xi) + Vc(xi) with Vc gauge <Vc>=0 matches bulk mup_bg at R?
    # Let's store BOTH Up_dil (with <Vc>=0) AND Vc_dil = Vc(dil) AND mup_bg_nuc = mup_bg (no Vc)!
    Vc_dil = float(Vc[-1] if geom in ("sphere", "rod", "slab") else Vc[0])
    # Exact classical turning point check (Eq. 6 of 2001.03876):
    # Compare mu_p_eff = mu_n_bg - mu_e + (M_N - M_P) against Up_tot_dil = Up_nuc(R) + Vc(R)!
    # Notice shifting Vc by constant C shifts BOTH Up_tot(R) and mu_p_eff (Wait: mu_e + e*phi_e = mu_e - <Vc>,
    # so mu_p_eff - Up_tot(R) is STRICTLY GAUGE-INVARIANT under Vc -> Vc + const!).
    # Also compute exact bulk potential comparison using kinetic Fermi energy at background density:
    # E_Fp_bg = Bp_dil * (3*pi^2 * np_dil)^(2/3) >= 0.
    Bp_dil = float(Bp[-1] if geom in ("sphere", "rod", "slab") else Bp[0])
    classical_drip_gap = mup_beta - Up_dil
    return dict(
        geom=geom, n_bar=float(n_bar), e=float(e_tot), e_sky=float(E_sky / A),
        e_c=float(E_c / A), e_e=float(e_e), Yp=float(Yp), Z=float(Z), A=float(A),
        R=float(R), Cn=float(Cn), an=float(an), Cp=float(Cp), ap=float(ap),
        nBn=float(nBn), nBp=float(nBp), nLn=float(nLn), nLp=float(nLp),
        nn_dil=nn_dil, np_dil=np_dil, nn_den=nn_den, np_den=np_den,
        u_fill=float(u_fill), u_n=float(u_n),
        P_bg_plus_e=float(P_bg + P_e), mu_n=float(mun_bg), mu_p_beta=mup_beta,
        mu_p_bg_nuc=float(mup_bg), mu_e=float(mu_e),
        Up_nuc_dil=float(Up[-1] if geom in ("sphere", "rod", "slab") else Up[0]),
        Vc_dil=Vc_dil, Up_tot_dil=Up_dil, Bp_dil=Bp_dil,
        classical_drip_gap=float(classical_drip_gap),
        params=list(map(float, params)),
        xi=xi, wt=wt, nn=nn, np_=np_, Bn=Bn, Bp=Bp, Un=Un, Up=Up_tot, Up_nuc=Up, Vc=Vc, Wn=Wn, Wp=Wp
    )


def optimize_etf_geom(f: SkyrmeForce, geom, n_bar, init_params=None, n_pts=120,
                      kind="cosws", include_so=True, weiz_scale=1.0, order_etf=2,
                      final_n_pts=160):
    """Minimize ETF energy per nucleon for fixed (force, geom, n_bar)."""
    u_ref = beta_eq_uniform(f, n_bar)
    Yp0 = float(np.clip(u_ref["Yp"] * 1.15, 0.015, 0.08))

    if geom in ("sphere", "rod", "slab"):
        bounds = [
            (5.0, 28.0),      # R
            (0.005, 0.12),    # Yp
            (0.0, 0.995),     # bn_f
            (0.15, 0.92),     # cn_f
            (0.35, 2.5),      # an
            (0.0, 0.995),     # bp_f
            (0.12, 0.92),     # cp_f
            (0.35, 2.5),      # ap
        ]
        R_defs = {"sphere": 12.0, "rod": 10.5, "slab": 9.0}[geom]
        c_def = {"sphere": 0.55, "rod": 0.50, "slab": 0.45}[geom]
        starts = [
            [R_defs, Yp0, 0.72, c_def, 0.85, 0.05, c_def * 0.92, 0.65],
            [R_defs * 1.35, Yp0, 0.80, c_def * 0.88, 1.0, 0.02, c_def * 0.80, 0.75],
            [R_defs * 0.85, Yp0 * 0.95, 0.65, min(0.75, c_def * 1.15), 0.75, 0.15, min(0.72, c_def * 1.10), 0.75],
        ]
    else:
        # For inverted phases, cavity center has bn_f=n_cav_n/nn_bar, bp_f=n_cav_p/np_bar
        bounds = [
            (5.0, 28.0),      # R
            (0.005, 0.12),    # Yp
            (0.01, 0.995),    # n_cav_n / nn_bar
            (0.15, 0.90),     # cn_f (cavity radius / R)
            (0.35, 2.5),      # an
            (0.002, 0.995),   # n_cav_p / np_bar
            (0.15, 0.90),     # cp_f (cavity radius / R)
            (0.35, 2.5),      # ap
        ]
        R_defs = {"tube": 12.5, "bubble": 14.5}[geom]
        c_def = {"tube": 0.58, "bubble": 0.65}[geom]
        starts = [
            [R_defs, Yp0, 0.72, c_def, 0.85, 0.08, c_def, 0.75],
            [R_defs * 1.15, Yp0, 0.80, c_def * 0.90, 1.0, 0.20, c_def * 0.90, 0.85],
            [R_defs * 0.88, Yp0, 0.60, min(0.82, c_def * 1.12), 0.75, 0.04, min(0.82, c_def * 1.10), 0.70],
        ]

    if init_params is not None:
        starts = [list(init_params)]
    else:
        starts = starts[:2]

    def obj(x):
        return eval_etf_cell(f, geom, n_bar, x, n_pts=n_pts, kind=kind,
                             include_so=include_so, weiz_scale=weiz_scale, order_etf=order_etf)

    best_e = u_ref["e"] + 1.0
    best_x = None
    for x0 in starts:
        x0_c = [float(np.clip(v, b[0] + 1e-4, b[1] - 1e-4)) for v, b in zip(x0, bounds)]
        res = minimize(obj, x0_c, method="Nelder-Mead",
                       options={"maxiter": 240, "xatol": 8e-4, "fatol": 1e-6})
        if res.fun < best_e:
            best_e = res.fun
            best_x = [float(np.clip(v, b[0] + 1e-5, b[1] - 1e-5)) for v, b in zip(res.x, bounds)]
    if best_x is not None and best_e < 1e8:
        res3 = minimize(obj, best_x, method="L-BFGS-B", bounds=bounds,
                        options={"ftol": 1e-9, "eps": 6e-4, "maxiter": 28})
        if res3.fun < best_e:
            best_e, best_x = res3.fun, res3.x

    if best_x is None or best_e > 1e8:
        return dict(geom=geom, n_bar=float(n_bar), e=float(u_ref["e"]), converged=False,
                    de_from_uniform=0.0, np_dil=float(u_ref["Yp"] * n_bar))

    det = eval_etf_cell(f, geom, n_bar, best_x, n_pts=final_n_pts, kind=kind,
                        include_so=include_so, weiz_scale=weiz_scale, order_etf=order_etf,
                        return_details=True)
    if det is None:
        return dict(geom=geom, n_bar=float(n_bar), e=float(u_ref["e"]), converged=False,
                    de_from_uniform=0.0, np_dil=float(u_ref["Yp"] * n_bar))
    det["converged"] = True
    det["e_uniform"] = float(u_ref["e"])
    det["de_from_uniform"] = float(det["e"] - u_ref["e"])
    det["Yp_uniform"] = float(u_ref["Yp"])
    det["P_uniform"] = float(u_ref["P"])
    # Check whether inhomogeneous solution is genuinely non-uniform (amplitude > 5e-4 fm^-3)
    det["is_inhom"] = bool(abs(det["nn_den"] - det["nn_dil"]) > 5e-4 or abs(det["np_den"] - det["np_dil"]) > 5e-4)
    return det


def scan_density_grid(f: SkyrmeForce, n_grid, kind="cosws", include_so=True, n_pts=100, final_n_pts=160):
    """Run warm-started ETF optimization across all 6 geometries on n_grid (ascending)."""
    results = []
    prev = {g: None for g in GEOMS}
    for n_bar in n_grid:
        u_ref = beta_eq_uniform(f, float(n_bar))
        row = {"n_bar": float(n_bar), "uniform": u_ref, "geoms": {}}
        best_g = "uniform"
        best_e = u_ref["e"]
        for g in GEOMS:
            det = optimize_etf_geom(f, g, float(n_bar), init_params=prev[g],
                                    n_pts=n_pts, final_n_pts=final_n_pts,
                                    kind=kind, include_so=include_so)
            if det.get("converged") and det.get("is_inhom") and det["e"] < u_ref["e"] + 0.05:
                prev[g] = det["params"]
            row["geoms"][g] = det
            if det.get("converged") and det.get("is_inhom") and det["e"] < best_e:
                best_e = det["e"]
                best_g = g
        row["winner"] = best_g
        row["e_winner"] = float(best_e)
        results.append(row)
    return results
