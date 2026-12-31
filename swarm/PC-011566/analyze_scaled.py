#!/usr/bin/env python3
"""Scaled-up analysis of Ji's TLS-density relation and microscopic residuals for PC-011566.

Reads compact binary configurations and NEB path tables from either a fresh
explore_scaled.sh directory (--from-explorer) or data/scaled_raw.zip.
All spectral quantities (A4, chi_*, W, omega_0, f_band, n0_Ji) are computed
strictly from the reference minima before any path data enter.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import struct
import time
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")

import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse.linalg as spla
from scipy.integrate import quad
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import eigh_tridiagonal
from scipy.stats import beta as beta_dist
from scipy.stats import chi2, spearmanr

import analyze_tls as at
import analyze_tls_v2 as v2
import dw_micro_analysis as dw

BASE = Path(__file__).resolve().parent
SCALED_DESIGN = [
    ("ipl12_Tp0.70", 0, 0.70, 90),
    ("ipl12_Tp0.35", 0, 0.35, 60),
    ("ipl12_Tp0.18", 0, 0.18, 60),
    ("ipl6_Tp0.35",  1, 0.35, 90),
    ("ipl6_Tp0.09",  1, 0.09, 60),
    ("tlj_Tp0.70",   2, 0.70, 60),
    ("tlj_Tp0.18",   2, 0.18, 40),
]

LAMS = (0.0156, 0.025, 0.040, 0.060)
X_LO, X_HI = math.sqrt(8.0 / 3.0), math.sqrt(3.0)
U_LO, U_HI = 0.04, 0.16
U_NARROW_LO, U_NARROW_HI = 0.06, 0.14
OVERLAP = 0.99
DMIN_FRACS = (1e-6, 1e-4, 1e-3, 1e-2)
PRIMARY_DMIN_FRAC = 1e-4
# Dimensionless matched energy windows strictly inside (0, W)
BINS_OVER_W = {
    "W_0.05_0.70": (0.05, 0.70),
    "W_0.10_0.50": (0.10, 0.50),
}


def load_cbin(raw: bytes, verify_energy: bool = False) -> dict:
    """Decode compact double-precision configuration and reconstruct contacts."""
    D, N, model = struct.unpack_from("<iii", raw, 0)
    L, U, P, grms = struct.unpack_from("<dddd", raw, 12)
    off = 44
    if D != 3 or N < 1 or len(raw) != off + N * (D + 1) * 8:
        raise ValueError(f"Unexpected compact binary size {len(raw)}")
    pos = np.frombuffer(raw, "<f8", count=N * D, offset=off).reshape(N, D).copy()
    sig = np.frombuffer(raw, "<f8", count=N, offset=off + N * D * 8).copy()
    coeffs = at.pot_coeffs(model)
    xc, c0, c2, c4 = coeffs
    i, j = np.triu_indices(N, 1)
    si, sj = sig[i], sig[j]
    sij = 0.5 * (si + sj) * (1.0 - at.EPS_NA * np.abs(si - sj))
    dr = pos[j] - pos[i]
    dr -= L * np.round(dr / L)
    r2 = np.sum(dr * dr, axis=1)
    inv_s2 = 1.0 / (sij * sij)
    x2 = r2 * inv_s2
    m = x2 < xc * xc
    pi, pj, x2m, inv_s2m = i[m], j[m], x2[m], inv_s2[m]
    d1ox, d2, _ = at.pair_derivs_u(x2m, model, coeffs)
    if verify_energy:
        inv2 = 1.0 / x2m
        inv6 = inv2 * inv2 * inv2
        if model == 0:
            u = inv6 * inv6 + c0 + x2m * (c2 + c4 * x2m)
        elif model == 1:
            u = inv6 + c0 + x2m * (c2 + c4 * x2m)
        else:
            u = 4.0 * (inv6 * inv6 - inv6) + c0 + x2m * (c2 + c4 * x2m)
        if not math.isclose(float(np.sum(u)), U, rel_tol=1e-9, abs_tol=1e-9):
            raise ValueError(f"Energy mismatch: {float(np.sum(u))} vs {U}")
    return {
        "dim": D, "N": N, "model": model, "Nb": int(len(pi)), "L": L,
        "box": np.full(D, L), "U": U, "P": P, "grms": grms,
        "pos": pos, "sig": sig,
        "pairs": np.column_stack([pi, pj]).astype(np.int32),
        "kap": d2 * inv_s2m, "tstr": -d1ox * inv_s2m,
    }


def harmonic_seeds_fast(cfg: dict, check_dense: bool = False):
    """Exact sparse Lanczos + CG calculation of elastic moduli and localized harmonic modes."""
    N, L = cfg["N"], cfg["L"]
    H, Xi, mu_aff, K_aff, rho = at.build_hessian_and_elastic(cfg)
    u, info = spla.cg(H, Xi, rtol=1e-12, maxiter=6000)
    if info != 0:
        # Fallback to dense if CG does not converge
        return at.harmonic_seeds(cfg)
    G_na = float((Xi @ u) / (L ** 3))
    G = max(1e-4, mu_aff - G_na - cfg["P"])
    M = max(1e-4, K_aff + 4.0 * G / 3.0)
    cs, cl = math.sqrt(G / rho), math.sqrt(M / rho)
    kD = (6.0 * math.pi ** 2 * rho) ** (1.0 / 3.0)
    wD = kD * ((2.0 / cs ** 3 + 1.0 / cl ** 3) / 3.0) ** (-1.0 / 3.0)
    w_cut = 0.35 * wD

    # Dynamically request enough lowest eigenpairs to exceed 0.35 * wD cleanly
    k_req = 120
    ev_sp, vec_sp = None, None
    while k_req <= 360:
        try:
            ev_try, vec_try = spla.eigsh(H, k=k_req, sigma=-1e-3, which="LM", tol=1e-11)
        except Exception:
            return at.harmonic_seeds(cfg)
        idx = np.argsort(ev_try)
        ev_try, vec_try = ev_try[idx], vec_try[:, idx]
        if ev_try[-1] > (w_cut * 1.02) ** 2:
            ev_sp, vec_sp = ev_try, vec_try
            break
        k_req += 80
    if ev_sp is None:
        return at.harmonic_seeds(cfg)

    n_neg = int(np.sum(ev_sp < -1e-7))
    nz = ev_sp > 1e-9
    ev, vec = ev_sp[nz], vec_sp[:, nz]
    omega = np.sqrt(ev)
    sq = np.sum(vec.reshape(N, 3, -1) ** 2, axis=1)
    pr = 1.0 / (N * np.sum(sq ** 2, axis=0))
    ids = np.flatnonzero((pr < 0.12) & (omega < w_cut))
    stats = dict(N=N, L=L, rho=rho, e_IS=cfg["U"] / N, grms=cfg["grms"],
                 n_neg=n_neg, cs=cs, M_over_rho=M / rho,
                 w_D=wD, w_T1=cs * 2.0 * math.pi / L)
    seeds = [(int(m), float(omega[m]), float(pr[m]), vec[:, m].copy()) for m in ids]

    if check_dense:
        s_d, seeds_d = at.harmonic_seeds(cfg)
        if not math.isclose(stats["w_D"], s_d["w_D"], rel_tol=1e-9):
            raise AssertionError(f"Sparse vs dense w_D mismatch: {stats['w_D']} vs {s_d['w_D']}")
        if [x[0] for x in seeds] != [x[0] for x in seeds_d]:
            raise AssertionError(f"Sparse vs dense seed indices mismatch")
    return stats, seeds


def _process_one_cfg(args):
    """Worker function for parallel spectral refinement of one configuration."""
    label, model, cfg_idx, raw = args
    cfg = load_cbin(raw, verify_energy=(cfg_idx == 0))
    stats, seeds = harmonic_seeds_fast(cfg, check_dense=(cfg_idx == 0))
    cm = at.CubicModes(cfg, model)
    modes, vecs, harm_vecs = [], [], []
    for m, w, pr, v in seeds:
        initial = v.copy()
        initial /= np.linalg.norm(initial)
        res = opt.minimize(cm.cost_and_gradient, initial, jac=True,
                           method="L-BFGS-B", options=dict(maxiter=800, ftol=1e-14, gtol=1e-8))
        if not res.success:
            res = opt.minimize(cm.cost_and_gradient, res.x, jac=True,
                               method="L-BFGS-B", options=dict(maxiter=1200, ftol=1e-14, gtol=1e-7))
        z = res.x.reshape(-1, 3).copy()
        z -= z.mean(axis=0, keepdims=True)
        z /= np.linalg.norm(z)
        hzz, u3, _, a, b = cm.contractions(z)
        if u3 < 0:
            z = -z
            hzz, u3, _, a, b = cm.contractions(z)
        om = math.sqrt(max(hzz, 1e-30))
        chi = float(np.sum(cm.t4 * a ** 4 + 6.0 * cm.t3 * a ** 2 * b + 3.0 * cm.t2 * b ** 2))
        grad = cm.cost_and_gradient(z.ravel())[1]
        grad_inf = float(np.max(np.abs(grad)))
        x_val = (abs(u3) / (math.sqrt(chi) * om)) if (chi > 0 and om > 0) else float("nan")
        modes.append(dict(
            label=label, cfg=cfg_idx, seed=m, omega_h=w, pr_h=pr,
            below_T1=w < stats["w_T1"], omega=om, kappa=abs(u3), chi=chi, x=x_val,
            chi_pos=chi > 0, nit=int(res.nit), success=bool(res.success), grad_inf=grad_inf,
        ))
        vecs.append(z.ravel().astype(np.float64))
        harm_vecs.append(initial.astype(np.float64))
    return dict(cfg=cfg_idx, n_loc=len(seeds), **stats), modes, vecs, harm_vecs


def clopper_pearson(k: int, n: int, alpha: float = 0.05):
    """Exact two-sided binomial confidence interval for k/n."""
    if n == 0:
        return [None, None]
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return [lo, hi]


def garwood_ci(k: int, alpha: float = 0.05):
    """Exact two-sided Poisson confidence interval for count k."""
    lo = float(chi2.ppf(alpha / 2.0, 2 * k) / 2.0) if k > 0 else 0.0
    hi = float(chi2.ppf(1.0 - alpha / 2.0, 2 * k + 2) / 2.0)
    return [lo, hi]


def exact_delta0_and_wkb(row: dict, lam: float, size: int = 500, pad: float = 0.30):
    """Compute exact avoided-crossing Delta_0 and 1D WKB action along the Hermite MEP."""
    s, V, dV = [np.array([row[f"{k}{i}"] for i in range(13)], dtype=float) for k in ("s", "V", "dV")]
    L = s[-1]
    dV[0] = dV[-1] = 0.0
    spline = CubicHermiteSpline(s, V, dV)
    grid = np.linspace(-pad * L, (1.0 + pad) * L, size)
    h = grid[1] - grid[0]
    inside = (grid >= 0.0) & (grid <= L)
    v0 = np.empty_like(grid)
    v0[inside] = spline(grid[inside])
    for side, mask in ((0, grid < 0.0), (-1, grid > L)):
        u = grid[mask] - s[side]
        k = float(spline(s[side], 2))
        v0[mask] = V[side] + 0.5 * max(1.0, k) * u ** 2

    # 1. Exact avoided-crossing Delta_0 = min_alpha [E1(alpha) - E0(alpha)]
    t = lam ** 2 / (h * h)
    diag_off = np.full(size - 1, -0.5 * t)
    a0 = -(V[-1] - V[0]) / L
    # Search in two stages: broad then tight around minimum
    span = max(0.25, 2.5 * abs(a0) + 0.08)

    def gap_at(alpha):
        vt = v0 + alpha * grid
        vt -= vt.min()
        ev = eigh_tridiagonal(vt + t, diag_off, eigvals_only=True, select="i", select_range=(0, 1))
        return float(ev[1] - ev[0])

    # Coarse grid to guarantee finding the sharp avoided crossing dip
    alphas = np.linspace(a0 - span, a0 + span, 41)
    vals = [gap_at(a) for a in alphas]
    bi = int(np.argmin(vals))
    b_lo = alphas[max(0, bi - 2)]
    b_hi = alphas[min(len(alphas) - 1, bi + 2)]
    res = opt.minimize_scalar(gap_at, bounds=(b_lo, b_hi), method="bounded", options={"xatol": 1e-8})
    # Refine once more tightly around res.x for very sharp crossings
    step_t = max(1e-5, (b_hi - b_lo) * 0.02)
    res2 = opt.minimize_scalar(gap_at, bounds=(res.x - step_t, res.x + step_t),
                               method="bounded", options={"xatol": 1e-10})
    d0 = float(min(res.fun, res2.fun))
    alpha_star = float(res2.x if res2.fun <= res.fun else res.x)

    # 2. Exact WKB action on the detilted/resonant potential between the two wells
    s_dense = np.linspace(0.0, L, 1000)
    v_in = spline(s_dense)
    # Detilt to equal endpoint energies for WKB barrier integral
    v_det = v_in - V[0] - ((V[-1] - V[0]) / L) * s_dense
    v_det -= min(0.0, float(v_det.min()))
    s_wkb = float(np.trapezoid(np.sqrt(2.0 * np.maximum(0.0, v_det)), s_dense) / lam)
    return d0, alpha_star, s_wkb


def pack_scaled(source: Path, dest: Path):
    """Pack compact configs, path CSVs, skipped hops and low-dE hop vectors."""
    with zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for label, _, _, ncfg in SCALED_DESIGN:
            for i in range(ncfg):
                rel = f"{label}/cfg_{i:04d}.cbin"
                z.writestr(zipfile.ZipInfo(rel), (source / rel).read_bytes())
            for fn in ("double_wells.csv", "skipped_high_dE.csv", "hop_vecs.bin"):
                rel = f"{label}/{fn}"
                p = source / rel
                if p.exists():
                    z.writestr(zipfile.ZipInfo(rel), p.read_bytes())


def read_scaled_paths(label: str, text: str):
    rows = []
    ints = ("cfg", "rep", "step", "m1", "m2", "n_min", "is_rev", "ok", "unfiltered_cfg")
    for row_id, raw in enumerate(csv.DictReader(io.StringIO(text))):
        data = {k: int(x) if k in ints else float(x) for k, x in raw.items()}
        data.update(label=label, path=row_id)
        data["accepted"] = data["ok"] == 1 and data["fperp_max"] < 0.05 and data["Vb"] < 50.0
        if data["accepted"]:
            data["action"] = data["s_max"] * math.sqrt(2.0 * data["Vb"])
            data["curvilinearity"] = data["s_max"] / max(data["delta"], 1e-12)
            data["chi_mep"] = 384.0 * data["Vb"] / max(data["s_max"] ** 4, 1e-12)
        rows.append(data)
    return rows


def load_hop_vecs(raw: bytes, N: int = 500):
    """Decode hop_vecs.bin -> dict[global_path_id] = (cfg, unit_vec[3N])."""
    rec_bytes = 8 + 4 * 3 * N
    out = {}
    nrec = len(raw) // rec_bytes
    for i in range(nrec):
        off = i * rec_bytes
        gp, cfg = struct.unpack_from("<ii", raw, off)
        vec = np.frombuffer(raw, "<f4", count=3 * N, offset=off + 8).astype(np.float64)
        out[int(gp)] = (int(cfg), vec)
    return out


def ji_integral(spec_d: dict, lam: float, E_lo: float, E_hi: float, dmin: float, f_slope: float | None):
    """Exact quadrature of Ji Eqs. (6)-(10) over [E_lo, E_hi) strictly inside (dmin, W)."""
    chi = spec_d["chi_c_med"]
    s = v2.scales(lam, chi)
    s["Delta_min"] = dmin
    if not (dmin < E_lo < E_hi < s["W"]):
        return None
    wD = spec_d["w_D"]
    rho = spec_d["rho"]
    A4 = spec_d["A4_dof"]

    def factors(E):
        lwe = math.log(s["W"] / E)
        w0 = s["omega_bar"] * (lwe ** (1.0 / 3.0))
        u0 = w0 / wD
        c0 = rho * math.log(2.0 * E / dmin) / (6.0 * lam * lwe * lwe)
        dl = A4 * (w0 ** 4)
        f = f_slope * u0 if f_slope is not None else None
        n0 = c0 * dl * f if f is not None else None
        return dict(omega_0=w0, u0=u0, log_WE=lwe, C0=c0, D_L=dl, f_c_band=f, n0_band=n0)

    at_lo, at_hi = factors(E_lo), factors(E_hi)
    in_I = (U_LO <= at_hi["u0"] <= at_lo["u0"] <= U_HI) and (at_lo["omega_0"] <= spec_d["w_fit_hi"])
    if f_slope is None:
        n0_mean = None
    elif f_slope == 0.0:
        n0_mean = 0.0
    else:
        n0_mean = quad(lambda E: factors(E)["n0_band"], E_lo, E_hi,
                       epsabs=1e-14, epsrel=1e-10)[0] / (E_hi - E_lo)
    # Also compute mean C0 * D_L (i.e., n0 / f) and mean u0 for diagnostics
    c0dl_mean = quad(lambda E: factors(E)["C0"] * factors(E)["D_L"], E_lo, E_hi,
                     epsabs=1e-14, epsrel=1e-10)[0] / (E_hi - E_lo)
    return dict(
        E_lo=E_lo, E_hi=E_hi, Delta_min=dmin, W=s["W"],
        at_lo=at_lo, at_hi=at_hi, in_spectral_support=in_I,
        n0_band=n0_mean, mean_C0_DL=c0dl_mean,
    )


def run_ensemble(z: zipfile.ZipFile, design, executor: ProcessPoolExecutor):
    label, model, Tp, ncfg = design
    t0 = time.time()
    tasks = [(label, model, i, z.read(f"{label}/cfg_{i:04d}.cbin")) for i in range(ncfg)]
    results = list(executor.map(_process_one_cfg, tasks))

    cfgs, modes, vecs, harm_vecs = [], [], [], []
    for st, ms, vs, hvs in results:
        cfgs.append(st)
        modes.extend(ms)
        vecs.extend(vs)
        harm_vecs.extend(hvs)
    vecs = np.array(vecs, dtype=np.float64) if vecs else np.zeros((0, 1500))
    harm_vecs = np.array(harm_vecs, dtype=np.float64) if harm_vecs else np.zeros((0, 1500))

    wD = float(np.mean([c["w_D"] for c in cfgs]))
    wT1 = float(np.mean([c["w_T1"] for c in cfgs]))
    for r in modes:
        u = r["omega"] / wD
        r["u"] = u
        r["in_I"] = U_LO <= u <= U_HI
        r["in_I_narrow"] = U_NARROW_LO <= u <= U_NARROW_HI
        r["in_band"] = (r["chi_pos"] and X_LO <= r["x"] <= X_HI)

    kept, rep, sim = v2.dedup(modes, vecs, OVERLAP)
    for i, r in enumerate(modes):
        r["keep"] = (i == rep[i])
        r["rep_seed"] = modes[rep[i]]["seed"]
        r["abs_dot_rep"] = sim[i]

    unique = [modes[i] for i in kept]
    unique_pos = [r for r in unique if r["chi_pos"]]
    within = [r for r in unique_pos if r["in_I"]]
    within_narrow = [r for r in unique_pos if r["in_I_narrow"]]
    within_T1 = [r for r in within if r["below_T1"]]

    # Spectral quantities
    N = cfgs[0]["N"]
    rho = float(np.mean([c["rho"] for c in cfgs]))
    w_fit = min(0.20 * wD, max(1.15 * wT1, 2.2))
    n_fit = sum(r["omega_h"] <= w_fit for r in modes)
    A4_dof = 5.0 * n_fit / (3.0 * N * ncfg * (w_fit ** 5))
    # Empirical MLE exponent of D_L(w) ~ w^alpha for w <= w_fit: alpha_hat = 1/mean(ln(w_fit/w)) - 1
    ws_fit = np.array([r["omega_h"] for r in modes if r["omega_h"] <= w_fit])
    alpha_mle = float(1.0 / np.mean(np.log(w_fit / ws_fit)) - 1.0) if len(ws_fit) > 2 else None
    alpha_se = float((alpha_mle + 1.0) / math.sqrt(len(ws_fit))) if alpha_mle is not None else None

    chi_vals = np.array([r["chi"] for r in unique_pos])
    chi_med = float(np.median(chi_vals))
    # Bootstrap 95% CI on chi_med (deterministic seed)
    rng_bs = np.random.default_rng(42 + model * 100 + int(round(Tp * 100)))
    bs_chi = [float(np.median(rng_bs.choice(chi_vals, size=len(chi_vals), replace=True))) for _ in range(2000)]
    chi_ci95 = [float(np.percentile(bs_chi, 2.5)), float(np.percentile(bs_chi, 97.5))]

    # Band estimator & sensitivity variants
    m_I = len(within)
    k_I = sum(r["in_band"] for r in within)
    k_above_I = sum(r["x"] > X_HI for r in within)
    k_below_I = sum(r["x"] < X_LO for r in within)
    u_bar = 0.5 * (U_LO + U_HI)
    band_factor = X_HI / ((X_HI - X_LO) * u_bar)
    f_slope = band_factor * (k_I / m_I) if m_I > 0 else None
    p_lo, p_hi = clopper_pearson(k_I, m_I)
    f_slope_ci95 = [band_factor * p_lo, band_factor * p_hi] if m_I > 0 else [None, None]

    # Sensitivity 1: narrow frequency window [0.06, 0.14]
    m_nar = len(within_narrow)
    k_nar = sum(r["in_band"] for r in within_narrow)
    f_slope_narrow = (X_HI / ((X_HI - X_LO) * 0.10)) * (k_nar / m_nar) if m_nar > 0 else None

    # Sensitivity 2: seeds strictly below first plane wave w_T1
    m_T1 = len(within_T1)
    k_T1 = sum(r["in_band"] for r in within_T1)
    f_slope_T1 = band_factor * (k_T1 / m_T1) if m_T1 > 0 else None

    # Sensitivity 3: fixed ensemble-median chi_* in x_* = |kappa| / (sqrt(chi_*) * omega)
    k_chi_med = sum(X_LO <= (r["kappa"] / (math.sqrt(chi_med) * r["omega"])) <= X_HI for r in within)
    f_slope_chi_med = band_factor * (k_chi_med / m_I) if m_I > 0 else None

    e_IS_arr = np.array([c["e_IS"] for c in cfgs])
    ens = dict(
        label=label, model=model, Tp=Tp, n_cfg=ncfg, N=N, rho=rho,
        e_IS=float(np.mean(e_IS_arr)), e_IS_se=float(np.std(e_IS_arr, ddof=1) / math.sqrt(ncfg)),
        w_D=wD, w_T1=wT1, M_over_rho=float(np.mean([c["M_over_rho"] for c in cfgs])),
        neg_total=sum(c["n_neg"] for c in cfgs),
        n_loc=len(modes), n_unique=len(unique), n_chi_nonpos=len(unique) - len(unique_pos),
        n_converged=sum(r["success"] for r in modes),
        max_grad_inf=max((r["grad_inf"] for r in modes), default=0.0),
        distinct_at_overlap={str(t): len(v2.dedup(modes, vecs, t)[0]) for t in (0.98, 0.99, 0.999)},
        w_fit_hi=w_fit, cnt_fit=n_fit, A4_dof=A4_dof, A4_dof_wD5=A4_dof * (wD ** 5),
        alpha_mle=alpha_mle, alpha_se=alpha_se,
        chi_c_med=chi_med, chi_c_ci95=chi_ci95,
        x_quantiles_in_I={str(q): float(np.percentile([r["x"] for r in within], q)) for q in (10, 50, 90)} if within else {},
        n_in_I=m_I, n_band_in_I=k_I, n_below_band_in_I=k_below_I, n_above_band_in_I=k_above_I,
        n_band_all=sum(r["in_band"] for r in unique_pos),
        f_c_band_per_u0=f_slope, f_c_band_per_u0_ci95=f_slope_ci95,
        band_sensitivity=dict(
            narrow_I=dict(k=k_nar, m=m_nar, slope=f_slope_narrow),
            below_T1=dict(k=k_T1, m=m_T1, slope=f_slope_T1),
            fixed_chi_med=dict(k=k_chi_med, m=m_I, slope=f_slope_chi_med),
        ),
    )

    # Index distinct nonlinear & harmonic vectors per cfg for later QLM-vs-hop overlap
    nonlin_by_cfg = {c: [] for c in range(ncfg)}
    harm_by_cfg = {c: [] for c in range(ncfg)}
    for i, r in enumerate(modes):
        harm_by_cfg[r["cfg"]].append((r, harm_vecs[i]))
        if r["keep"]:
            nonlin_by_cfg[r["cfg"]].append((r, vecs[i]))

    # --- NOW read path data (strictly after spectral parameters are fixed) ---
    cands = read_scaled_paths(label, z.read(f"{label}/double_wells.csv").decode("ascii"))
    accepted = [r for r in cands if r["accepted"]]
    hop_vecs = load_hop_vecs(z.read(f"{label}/hop_vecs.bin"), N=N) if f"{label}/hop_vecs.bin" in z.namelist() else {}
    n_skipped = len(list(csv.DictReader(io.StringIO(z.read(f"{label}/skipped_high_dE.csv").decode("ascii"))))) if f"{label}/skipped_high_dE.csv" in z.namelist() else 0

    ens.update(
        n_dw_raw=len(cands), n_dw_ok=len(accepted),
        n_dw_1b=sum(r["n_min"] == 0 for r in accepted),
        n_dw_multi=sum(r["n_min"] > 0 for r in accepted),
        n_dw_rev=sum(r["is_rev"] == 1 for r in accepted),
        n_dw_unfiltered_ok=sum(r["unfiltered_cfg"] == 1 for r in accepted),
        n_skipped_high_dE=n_skipped,
    )

    # Compute 1D levels across LAMS
    V_box = N / rho
    tot_vol = ncfg * V_box
    sweep = {}
    path_records = []
    tls_hit_details = []

    for lam in LAMS:
        sc = v2.scales(lam, chi_med)
        W = sc["W"]
        eth = sc["E_thr"]
        dmin_prim = PRIMARY_DMIN_FRAC * W

        # Solve 1D Schrödinger for every accepted path
        recs = []
        for row in accepted:
            gap500, wt500 = dw.solve_path(row, lam, 500)
            # Only compute expensive avoided crossing + convergence + WKB for plausible low-gap or unfiltered paths
            d0_ex, alpha_st, s_wkb = None, None, None
            gap1000, wt1000, gap_pad09, wt_pad09 = None, None, None, None
            gap_det500 = None
            if gap500 < 2.5 * W and wt500 > 0.02:
                d0_ex, alpha_st, s_wkb = exact_delta0_and_wkb(row, lam, size=500)
                gap_det500, _ = dw.solve_path(row, lam, 500, detilt=True)
                gap1000, wt1000 = dw.solve_path(row, lam, 1000)
                gap_pad09, wt_pad09 = dw.solve_path(row, lam, 1750, pad=0.90)
            elif row["unfiltered_cfg"] == 1:
                # For unfiltered AUC diagnostics
                gap_det500, _ = dw.solve_path(row, lam, 500, detilt=True)
            rec = dict(
                label=label, path=row["path"], cfg=row["cfg"], rep=row["rep"], step=row["step"],
                T_rep=row["T_rep"], Lambda=lam, dE=row["dE"], Vb=row["Vb"], s_max=row["s_max"],
                delta=row["delta"], pr_hop=row["pr_hop"], n_min=row["n_min"], is_rev=row["is_rev"],
                drift_ref=row["drift_ref"], dE_ref=row["dE_ref"],
                unfiltered_cfg=row["unfiltered_cfg"],
                curvilinearity=row["curvilinearity"], chi_mep=row["chi_mep"],
                action_over_lambda=row["action"] / lam,
                gap500=gap500, weight500=wt500, gap_detilt500=gap_det500,
                Delta0_exact=d0_ex, S_wkb_exact=s_wkb,
                gap1000=gap1000, weight1000=wt1000, gap_pad09=gap_pad09, weight_pad09=wt_pad09,
            )
            recs.append(rec)
            path_records.append(rec)

        # Evaluate matched bins strictly inside E < W
        bins_out = {}
        bin_specs = list(BINS_OVER_W.items())
        if lam == 0.0156 and eth < W:
            bin_specs.append(("Eth_0.5_1.0", (0.5 * eth / W, 1.0 * eth / W)))

        for bname, (f_lo, f_hi) in bin_specs:
            E_lo, E_hi = f_lo * W, f_hi * W
            dE_bin = E_hi - E_lo
            exposure = tot_vol * dE_bin

            # Evaluate across all 4 Delta_min fractions
            dmin_sweep = {}
            for dm_frac in DMIN_FRACS:
                dmin = dm_frac * W
                if dmin >= E_lo:
                    continue
                pred = ji_integral(ens, lam, E_lo, E_hi, dmin, f_slope)
                pred_lo = ji_integral(ens, lam, E_lo, E_hi, dmin, f_slope_ci95[0]) if f_slope_ci95[0] is not None else None
                pred_hi = ji_integral(ens, lam, E_lo, E_hi, dmin, f_slope_ci95[1]) if f_slope_ci95[1] is not None else None
                pred_nar = ji_integral(ens, lam, E_lo, E_hi, dmin, f_slope_narrow)
                pred_t1 = ji_integral(ens, lam, E_lo, E_hi, dmin, f_slope_T1)
                pred_cm = ji_integral(ens, lam, E_lo, E_hi, dmin, f_slope_chi_med)

                # Direct counts under strict and sensitivity definitions
                def count_hits(require_1b=True, require_dE=True, use_detilt=False,
                               only_rev=False, only_ref=False, grid_key="gap500", wt_key="weight500"):
                    hits = []
                    for r in recs:
                        g = r[grid_key]
                        w = r[wt_key]
                        if g is None or w is None:
                            continue
                        if not (E_lo <= g < E_hi and w > 0.05):
                            continue
                        if require_dE and r["dE"] > E_hi:
                            continue
                        if require_1b and r["n_min"] > 0:
                            continue
                        if only_rev and r["is_rev"] != 1:
                            continue
                        if only_ref and r["drift_ref"] > 0.05:
                            continue
                        d0_check = r["gap_detilt500"] if use_detilt else r["Delta0_exact"]
                        if d0_check is not None and d0_check >= dmin:
                            hits.append(r)
                    return hits

                h_1b_strict = count_hits(require_1b=True, require_dE=True)
                h_all_strict = count_hits(require_1b=False, require_dE=True)
                h_1b_nodE = count_hits(require_1b=True, require_dE=False)
                h_all_nodE = count_hits(require_1b=False, require_dE=False)
                h_1b_detilt = count_hits(require_1b=True, require_dE=True, use_detilt=True)
                h_1b_rev = count_hits(require_1b=True, require_dE=True, only_rev=True)
                h_1b_ref = count_hits(require_1b=True, require_dE=True, only_ref=True)
                h_1b_g1000 = count_hits(require_1b=True, require_dE=True, grid_key="gap1000", wt_key="weight1000")
                h_1b_pad09 = count_hits(require_1b=True, require_dE=True, grid_key="gap_pad09", wt_key="weight_pad09")

                # Primary direct count: single-barrier bistable TLS with exact Delta_0 >= dmin and dE <= E_hi
                K = len(h_1b_strict)
                K_all = len(h_all_strict)
                K_ci = garwood_ci(K)
                n_dir = K / exposure
                n_dir_ci = [K_ci[0] / exposure, K_ci[1] / exposure]
                n_dir_all = K_all / exposure
                n_dir_nodE = len(h_1b_nodE) / exposure

                # Bootstrap / combined CI for ratio R = n_dir / n_Ji
                n_ji = pred["n0_band"] if pred else None
                ratio = (n_dir / n_ji) if (n_ji is not None and n_ji > 0) else None
                ratio_all = (n_dir_all / n_ji) if (n_ji is not None and n_ji > 0) else None
                ratio_nodE = (n_dir_nodE / n_ji) if (n_ji is not None and n_ji > 0) else None
                # Conservative ratio interval combining Garwood CI for K and Clopper-Pearson CI for f_band
                # (also noting A4 Poisson uncertainty separately)
                n_ji_lo = pred_lo["n0_band"] if pred_lo else None
                n_ji_hi = pred_hi["n0_band"] if pred_hi else None
                ratio_ci = [
                    (n_dir_ci[0] / n_ji_hi) if (n_ji_hi and n_ji_hi > 0) else None,
                    (n_dir_ci[1] / n_ji_lo) if (n_ji_lo and n_ji_lo > 0) else None,
                ]

                dmin_sweep[f"{dm_frac:.0e}"] = dict(
                    Delta_min=dmin,
                    pred=pred,
                    n0_band_ci95_f=[n_ji_lo, n_ji_hi],
                    n0_band_narrow=pred_nar["n0_band"] if pred_nar else None,
                    n0_band_T1=pred_t1["n0_band"] if pred_t1 else None,
                    n0_band_fixed_chi=pred_cm["n0_band"] if pred_cm else None,
                    K_1b=K, K_all=K_all, K_1b_no_dE_cut=len(h_1b_nodE), K_all_no_dE_cut=len(h_all_nodE),
                    K_1b_detilt=len(h_1b_detilt), K_1b_rev=len(h_1b_rev), K_1b_ref=len(h_1b_ref),
                    K_1b_grid1000=len(h_1b_g1000), K_1b_pad09=len(h_1b_pad09),
                    K_by_rep={str(rp): sum(r["rep"] == rp for r in h_1b_strict) for rp in (0, 1, 2)},
                    exposure=exposure,
                    n0_direct_1b=n_dir, n0_direct_1b_ci95=n_dir_ci,
                    n0_direct_all=n_dir_all, n0_direct_1b_nodE=n_dir_nodE,
                    ratio_1b=ratio, ratio_all=ratio_all, ratio_1b_nodE=ratio_nodE,
                    ratio_1b_ci95_kf=ratio_ci,
                )

                # For primary bin and primary dmin, save detailed microscopic properties + QLM overlap
                if bname == "W_0.05_0.70" and dm_frac == PRIMARY_DMIN_FRAC:
                    w0_mid = 0.5 * (pred["at_lo"]["omega_0"] + pred["at_hi"]["omega_0"])
                    Vb_spm = 3.0 * (w0_mid ** 4) / (8.0 * chi_med)
                    smax_spm = 2.0 * math.sqrt(3.0) * w0_mid / math.sqrt(chi_med)
                    for r in h_all_nodE:
                        # Compute max overlap with localized harmonic & nonlinear modes in SAME cfg
                        max_ov_nl, max_ov_h, best_nl_x, best_nl_u = None, None, None, None
                        w_hop, k_hop, chi_hop, x_hop = None, None, None, None
                        if r["path"] in hop_vecs:
                            c_id, hv = hop_vecs[r["path"]]
                            assert c_id == r["cfg"]
                            if nonlin_by_cfg[c_id]:
                                ovs = [(abs(float(hv @ zv)), mr) for mr, zv in nonlin_by_cfg[c_id]]
                                best_ov, best_mr = max(ovs, key=lambda t: t[0])
                                max_ov_nl = best_ov
                                best_nl_x = best_mr["x"]
                                best_nl_u = best_mr["u"]
                            if harm_by_cfg[c_id]:
                                max_ov_h = max(abs(float(hv @ zv)) for _, zv in harm_by_cfg[c_id])
                            # Local 4th-order Taylor expansion along straight hop vector at reference IS
                            if r["drift_ref"] < 0.05:
                                cfg_ref = load_cbin(z.read(f"{label}/cfg_{c_id:04d}.cbin"))
                                cm_ref = at.CubicModes(cfg_ref, model)
                                hv_mat = hv.reshape(-1, 3)
                                hzz, u3, _, a_h, b_h = cm_ref.contractions(hv_mat)
                                chi_h = float(np.sum(cm_ref.t4 * a_h ** 4 + 6.0 * cm_ref.t3 * a_h ** 2 * b_h + 3.0 * cm_ref.t2 * b_h ** 2))
                                if hzz > 0:
                                    w_hop = math.sqrt(hzz)
                                    k_hop = abs(u3)
                                    chi_hop = chi_h
                                    if chi_h > 0:
                                        x_hop = k_hop / (math.sqrt(chi_h) * w_hop)
                        tls_hit_details.append(dict(
                            label=label, model=model, Tp=Tp, Lambda=lam, path=r["path"], cfg=r["cfg"],
                            rep=r["rep"], T_rep=r["T_rep"], n_min=r["n_min"], is_rev=r["is_rev"],
                            drift_ref=r["drift_ref"], dE=r["dE"], dE_over_W=r["dE"] / W,
                            gap500=r["gap500"], gap_over_W=r["gap500"] / W,
                            weight500=r["weight500"], Delta0_exact=r["Delta0_exact"],
                            Vb=r["Vb"], Vb_over_Vb_spm=r["Vb"] / Vb_spm,
                            s_max=r["s_max"], smax_over_smax_spm=r["s_max"] / smax_spm,
                            delta=r["delta"], curvilinearity=r["curvilinearity"],
                            pr_hop=r["pr_hop"], chi_mep=r["chi_mep"], chi_mep_over_chi_qlm=r["chi_mep"] / chi_med,
                            S_wkb_exact=r["S_wkb_exact"], S_wkb_spm=math.log(W / r["gap500"]),
                            passes_strict=(r["n_min"] == 0 and r["dE"] <= E_hi),
                            max_ov_nonlin_qlm=max_ov_nl, max_ov_harm_qlm=max_ov_h,
                            best_nl_x=best_nl_x, best_nl_u=best_nl_u,
                            w_hop_ref=w_hop, chi_hop_ref=chi_hop, x_hop_ref=x_hop,
                            gap_rel_1000=abs(r["gap1000"] / r["gap500"] - 1.0) if r["gap1000"] else None,
                            gap_rel_pad09=abs(r["gap_pad09"] / r["gap500"] - 1.0) if r["gap_pad09"] else None,
                        ))
            bins_out[bname] = dict(E_lo=E_lo, E_hi=E_hi, dmin_sweep=dmin_sweep)

        sweep[f"{lam:.4f}"] = dict(
            Lambda=lam, E_thr=eth, W=W, omega_bar=sc["omega_bar"],
            W_over_E_thr=W / eth, bins=bins_out,
        )

    ens["lambda_sweep"] = sweep
    # Print compact progress line
    p025 = sweep["0.0250"]["bins"]["W_0.05_0.70"]["dmin_sweep"]["1e-04"]
    p040 = sweep["0.0400"]["bins"]["W_0.05_0.70"]["dmin_sweep"]["1e-04"]
    print(f"{label:14s} ({time.time()-t0:5.1f}s) eIS={ens['e_IS']:.3f}±{ens['e_IS_se']:.3f} "
          f"modes={len(unique)}/{len(modes)} band={k_I}/{m_I} chi={chi_med:.1f} "
          f"ok1b={ens['n_dw_1b']}/{ens['n_dw_ok']} | "
          f"L0.025: K={p025['K_1b']}(all={p025['K_all']},nodE={p025['K_1b_no_dE_cut']}) R={p025['ratio_1b']} | "
          f"L0.040: K={p040['K_1b']}(all={p040['K_all']},nodE={p040['K_1b_no_dE_cut']}) R={p040['ratio_1b']}",
          flush=True)
    return cfgs, modes, ens, path_records, tls_hit_details


def write_json(dest: Path, obj):
    dest.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(dest: Path, rows: list[dict]):
    if not rows:
        return
    with dest.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def compute_unfiltered_aucs(all_records):
    """Unbiased candidate-level ROC-AUCs on the 105 full-unfiltered-NEB configurations."""
    out = {}
    for lam in (0.025, 0.040, 0.060):
        sub = [r for r in all_records if r["unfiltered_cfg"] == 1 and abs(r["Lambda"] - lam) < 1e-6]
        # Label 1: genuine bistable TLS inside [0.05W, 0.70W) (strict 1b, Delta0 >= 1e-4 W, dE <= 0.70W)
        # Label 2: broad screen (gap500 < 0.70W, weight500 > 0.05, dE <= 0.70W)
        # Need W per label — infer from W_over_E_thr or compute from chi_med? Better pass W in caller.
        out[f"{lam:.4f}"] = len(sub)
    return out


def compute_unfiltered_micro(all_records, ens_by_label):
    """Unbiased ROC-AUC diagnostics on the 105 full-unfiltered-NEB configurations inside E < W."""
    feats = {
        "action": lambda r: -r["action_over_lambda"],
        "barrier": lambda r: -r["Vb"],
        "asymmetry": lambda r: -r["dE"],
        "separation": lambda r: -r["delta"],
        "length": lambda r: -r["s_max"],
        "curvilinearity": lambda r: -r["curvilinearity"],
        "participation": lambda r: -r["pr_hop"],
    }

    def auc_group(rows, pred_fn, within=False):
        pos = [r for r in rows if pred_fn(r)]
        neg = [r for r in rows if not pred_fn(r)]
        pairs = [(p, q) for p in pos for q in neg if (not within or p["label"] == q["label"])]
        auc = {}
        for k, fn in feats.items():
            if not pairs:
                auc[k] = None
            else:
                wins = sum((fn(p) > fn(q)) + 0.5 * (fn(p) == fn(q)) for p, q in pairs)
                auc[k] = wins / len(pairs)
        return dict(positive=len(pos), negative=len(neg), pairs=len(pairs), auc=auc)

    out = {}
    for lam in (0.025, 0.040, 0.060):
        sub = [r for r in all_records if r["unfiltered_cfg"] == 1 and abs(r["Lambda"] - lam) < 1e-6]
        def is_tls(r):
            W = ens_by_label[r["label"]]["lambda_sweep"][f"{lam:.4f}"]["W"]
            return (0.05 * W <= r["gap500"] < 0.70 * W and r["weight500"] > 0.05
                    and r["dE"] <= 0.70 * W and r["n_min"] == 0
                    and r["Delta0_exact"] is not None and r["Delta0_exact"] >= 1e-4 * W)
        def is_bistable_W(r):
            W = ens_by_label[r["label"]]["lambda_sweep"][f"{lam:.4f}"]["W"]
            return r["gap500"] < 0.70 * W and r["weight500"] > 0.05 and r["dE"] <= 0.70 * W
        elig = [r for r in sub if r["dE"] <= 0.70 * ens_by_label[r["label"]]["lambda_sweep"][f"{lam:.4f}"]["W"]]
        out[f"{lam:.4f}"] = dict(
            n_unfiltered_paths=len(sub),
            strict_tls_W=dict(
                pooled=auc_group(sub, is_tls),
                within_ensemble=auc_group(sub, is_tls, within=True),
                after_asymmetry_cut=auc_group(elig, is_tls),
            ),
            bistable_W=dict(
                pooled=auc_group(sub, is_bistable_W),
                after_asymmetry_cut=auc_group(elig, is_bistable_W),
            ),
        )
    return out


def analyze_all(archive: Path, out: Path, workers: int = 2):
    data = out / "data"
    data.mkdir(parents=True, exist_ok=True)
    ensembles, all_modes, all_records, all_hits = [], [], [], []

    with zipfile.ZipFile(archive) as z, ProcessPoolExecutor(max_workers=workers) as ex:
        for design in SCALED_DESIGN:
            cs, ms, ens, recs, hits = run_ensemble(z, design, ex)
            write_json(data / f"scaled_ens_{ens['label']}.json", ens)
            ensembles.append(ens)
            all_modes.extend(ms)
            all_records.extend(recs)
            all_hits.extend(hits)

    # Save compact CSV tables
    write_csv(data / "scaled_modes.csv", all_modes)
    write_csv(data / "scaled_tls_hits.csv", all_hits)
    # Compact comparison table across all ensembles, Lambdas, bins, primary dmin
    comp_rows = []
    for e in ensembles:
        for lam_s, sw in e["lambda_sweep"].items():
            for bname, bobj in sw["bins"].items():
                for dm_s, d in bobj["dmin_sweep"].items():
                    pred = d["pred"]
                    comp_rows.append(dict(
                        label=e["label"], model=e["model"], Tp=e["Tp"], n_cfg=e["n_cfg"],
                        e_IS=e["e_IS"], A4_dof=e["A4_dof"], chi_med=e["chi_c_med"],
                        k_band=e["n_band_in_I"], m_I=e["n_in_I"],
                        f_slope=e["f_c_band_per_u0"],
                        Lambda=sw["Lambda"], W=sw["W"], bin=bname, dmin_frac=dm_s,
                        E_lo=bobj["E_lo"], E_hi=bobj["E_hi"],
                        u0_hi=pred["at_lo"]["u0"] if pred else None,
                        u0_lo=pred["at_hi"]["u0"] if pred else None,
                        in_support=pred["in_spectral_support"] if pred else None,
                        n0_band=pred["n0_band"] if pred else None,
                        n0_band_lo=d["n0_band_ci95_f"][0], n0_band_hi=d["n0_band_ci95_f"][1],
                        K_1b=d["K_1b"], K_all=d["K_all"], K_1b_nodE=d["K_1b_no_dE_cut"],
                        K_1b_detilt=d["K_1b_detilt"], K_1b_rev=d["K_1b_rev"], K_1b_ref=d["K_1b_ref"],
                        K_1b_grid1000=d["K_1b_grid1000"], K_1b_pad09=d["K_1b_pad09"],
                        exposure=d["exposure"],
                        n0_direct_1b=d["n0_direct_1b"],
                        n0_direct_1b_lo=d["n0_direct_1b_ci95"][0],
                        n0_direct_1b_hi=d["n0_direct_1b_ci95"][1],
                        n0_direct_all=d["n0_direct_all"],
                        n0_direct_1b_nodE=d["n0_direct_1b_nodE"],
                        ratio_1b=d["ratio_1b"],
                        ratio_1b_lo=d["ratio_1b_ci95_kf"][0],
                        ratio_1b_hi=d["ratio_1b_ci95_kf"][1],
                        ratio_all=d["ratio_all"],
                        ratio_1b_nodE=d["ratio_1b_nodE"],
                    ))
    write_csv(data / "scaled_comparison.csv", comp_rows)

    ens_by_label = {e["label"]: e for e in ensembles}
    micro = compute_unfiltered_micro(all_records, ens_by_label)

    # Pooled microscopic summary of discovered bistable TLS inside [0.05W, 0.70W)
    micro_tls_summary = {}
    for lam in LAMS:
        sub_h = [h for h in all_hits if abs(h["Lambda"] - lam) < 1e-6 and h["passes_strict"]]
        sub_all = [h for h in all_hits if abs(h["Lambda"] - lam) < 1e-6]
        def med_or_none(arr):
            arr = [x for x in arr if x is not None]
            return float(np.median(arr)) if arr else None
        def q_or_none(arr, q):
            arr = [x for x in arr if x is not None]
            return float(np.percentile(arr, q)) if arr else None
        micro_tls_summary[f"{lam:.4f}"] = dict(
            n_strict=len(sub_h), n_all_nodE=len(sub_all),
            med_Vb_over_Vb_spm=med_or_none([h["Vb_over_Vb_spm"] for h in sub_h]),
            iqr_Vb_over_Vb_spm=[q_or_none([h["Vb_over_Vb_spm"] for h in sub_h], 25),
                                q_or_none([h["Vb_over_Vb_spm"] for h in sub_h], 75)],
            med_smax_over_smax_spm=med_or_none([h["smax_over_smax_spm"] for h in sub_h]),
            med_curvilinearity=med_or_none([h["curvilinearity"] for h in sub_h]),
            med_chi_mep_over_chi_qlm=med_or_none([h["chi_mep_over_chi_qlm"] for h in sub_h]),
            med_S_wkb_over_spm=med_or_none([h["S_wkb_exact"] / max(h["S_wkb_spm"], 1e-9) for h in sub_h]),
            med_ov_nonlin_qlm=med_or_none([h["max_ov_nonlin_qlm"] for h in sub_h]),
            med_ov_harm_qlm=med_or_none([h["max_ov_harm_qlm"] for h in sub_h]),
            frac_ov_nl_gt_05=(float(np.mean([h["max_ov_nonlin_qlm"] > 0.5 for h in sub_h if h["max_ov_nonlin_qlm"] is not None]))
                              if any(h["max_ov_nonlin_qlm"] is not None for h in sub_h) else None),
            med_gap_rel_1000=med_or_none([h["gap_rel_1000"] for h in sub_h]),
            med_gap_rel_pad09=med_or_none([h["gap_rel_pad09"] for h in sub_h]),
        )

    summary = dict(
        n_ensembles=len(ensembles),
        n_cfg=sum(e["n_cfg"] for e in ensembles),
        n_loc=sum(e["n_loc"] for e in ensembles),
        n_unique=sum(e["n_unique"] for e in ensembles),
        n_in_I=sum(e["n_in_I"] for e in ensembles),
        n_band_in_I=sum(e["n_band_in_I"] for e in ensembles),
        n_band_all=sum(e["n_band_all"] for e in ensembles),
        n_chi_nonpos=sum(e["n_chi_nonpos"] for e in ensembles),
        n_converged=sum(e["n_converged"] for e in ensembles),
        max_grad_inf=max(e["max_grad_inf"] for e in ensembles),
        n_dw_raw=sum(e["n_dw_raw"] for e in ensembles),
        n_dw_ok=sum(e["n_dw_ok"] for e in ensembles),
        n_dw_1b=sum(e["n_dw_1b"] for e in ensembles),
        n_dw_rev=sum(e["n_dw_rev"] for e in ensembles),
        n_skipped_high_dE=sum(e["n_skipped_high_dE"] for e in ensembles),
        tls_micro_summary=micro_tls_summary,
        unfiltered_micro_auc=micro,
    )
    write_json(data / "scaled_summary.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=BASE)
    parser.add_argument("--from-explorer", type=Path, metavar="DIR")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    data = args.out / "data"
    data.mkdir(parents=True, exist_ok=True)
    archive = data / "scaled_raw.zip"
    if args.from_explorer:
        pack_scaled(args.from_explorer, archive)
    summary = analyze_all(archive, args.out, workers=args.workers)
    print("SCALED SUMMARY:", json.dumps({k: v for k, v in summary.items() if not isinstance(v, dict)}, indent=2))


if __name__ == "__main__":
    main()
