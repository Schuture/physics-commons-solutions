"""Shared vibrational spectrum decomposition methods for PC-011570.

Projector estimates D_Q and complementary D_rest on the original modes sum
to the total spectrum. Interpreting D_rest as acoustic requires additional
evidence. The comparison methods include separate acoustic subtractions:
  1. Linear Debye subtraction (legacy baseline).
  2. Nonlinear-dispersion acoustic subtraction (continuum, discrete-k, and DHO-broadened)
     from current peaks or imposed waves [Lerner & Bouchbinder, arXiv:2605.04986].
  3. Plane-wave / dynamical-structure-factor (C_{T,L}(q,omega)) weights:
     - Fixed-q_D PW projector (naive cutoff baseline)
     - Nonlinear-dispersion adaptive shell projector (w^SQ)
     - Nonlinear-dispersion DHO matched-filter weight (w^MF)
  4. Cage-relative (CR) weights [Mahajan et al., arXiv:2409.13169]:
     - Raw CR norm
     - Nonlinear-dispersion-corrected CR weight
  5. Bond-space operator A = S M^{-1} S^T subspace projection [Giannini et al., arXiv:2106.16231]:
     - Orthonormal right singular vectors v_m = lambda_m^{-1/2} M^{-1/2} S^T b_m
     - Orthonormalized dipole vectors d_m ~ S^T b_m
  6. Pseudoharmonic mode (PHM) subspace projection [Richard et al., arXiv:2303.12887].
  7. Naive participation-ratio (PR) spatial cutoff baseline.
"""
from __future__ import annotations

import math
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def remove_translations(vec: np.ndarray, dim: int) -> np.ndarray:
    """Project out uniform translational zero modes (shape (N*dim,) or (N*dim, M))."""
    v = vec.reshape((-1, dim) + vec.shape[1:])
    return (v - v.mean(axis=0, keepdims=True)).reshape(vec.shape)


def mic_disp(r_diff: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Minimum-image displacement for orthorhombic periodic box."""
    return r_diff - box * np.round(r_diff / box)


def participation_ratios(evecs: np.ndarray, dim: int) -> np.ndarray:
    """PR_alpha = 1 / (N * sum_i |e_{alpha,i}|^4) for columns of evecs (dN, M)."""
    dN, M = evecs.shape
    N = dN // dim
    e = evecs.reshape(N, dim, M)
    sq = np.sum(e * e, axis=1)  # (N, M)
    norms2 = np.sum(sq, axis=0)
    return (norms2 ** 2) / (N * np.sum(sq * sq, axis=0) + 1e-300)


def build_wavevectors(box: np.ndarray, q_max: float, max_shells: int = 400, max_vecs: int = 2500):
    """Enumerate unique half-space admissible wavevectors k = 2*pi*n/L with 0 < |k| <= q_max.

    Returns dict with 'kvecs' (K, d), 'kmag' (K,), 'shell_q' (S,), 'shell_idx' (K,),
    'mult' (K,) where mult=2 because each +k/-k pair carries cos and sin real modes.
    """
    dim = len(box)
    nmax = np.floor(q_max * box / (2.0 * np.pi)).astype(int)
    ranges = [range(-int(nmax[a]), int(nmax[a]) + 1) for a in range(dim)]
    vecs = []
    if dim == 2:
        for nx in ranges[0]:
            for ny in ranges[1]:
                if nx == 0 and ny == 0:
                    continue
                if nx < 0 or (nx == 0 and ny < 0):
                    continue
                k = 2.0 * np.pi * np.array([nx, ny], dtype=float) / box
                km = float(np.linalg.norm(k))
                if km <= q_max + 1e-12:
                    vecs.append((km, k))
    else:
        for nx in ranges[0]:
            for ny in ranges[1]:
                for nz in ranges[2]:
                    if nx == 0 and ny == 0 and nz == 0:
                        continue
                    if nx < 0 or (nx == 0 and ny < 0) or (nx == 0 and ny == 0 and nz < 0):
                        continue
                    k = 2.0 * np.pi * np.array([nx, ny, nz], dtype=float) / box
                    km = float(np.linalg.norm(k))
                    if km <= q_max + 1e-12:
                        vecs.append((km, k))
    vecs.sort(key=lambda x: x[0])
    # Group into shells within tolerance 1e-6
    shells = []
    shell_idx = []
    kept_k = []
    kept_km = []
    for km, k in vecs:
        if not shells or abs(km - shells[-1]) > 1e-5 * max(1.0, shells[-1]):
            if len(shells) >= max_shells:
                break
            shells.append(km)
        kept_k.append(k)
        kept_km.append(km)
        shell_idx.append(len(shells) - 1)
    kvecs = np.array(kept_k, dtype=float)
    kmag = np.array(kept_km, dtype=float)
    shell_idx = np.array(shell_idx, dtype=int)
    shell_q = np.array(shells, dtype=float)

    # Optionally subsample high-q shells deterministically while storing weight factor
    w_k = np.full(len(kmag), 2.0, dtype=float)  # cos + sin per half-space k
    if len(kmag) > max_vecs:
        keep_mask = np.zeros(len(kmag), dtype=bool)
        per_shell = max(4, max_vecs // max(1, len(shells)))
        rng = np.random.default_rng(12345)
        for s in range(len(shells)):
            idxs = np.where(shell_idx == s)[0]
            if len(idxs) <= per_shell:
                keep_mask[idxs] = True
            else:
                chosen = rng.choice(idxs, size=per_shell, replace=False)
                keep_mask[chosen] = True
                w_k[chosen] = 2.0 * len(idxs) / per_shell
        kvecs = kvecs[keep_mask]
        kmag = kmag[keep_mask]
        shell_idx = shell_idx[keep_mask]
        w_k = w_k[keep_mask]
    return {
        "kvecs": kvecs,
        "kmag": kmag,
        "shell_q": shell_q,
        "shell_idx": shell_idx,
        "w_k": w_k,  # effective degeneracy (includes +/-k cos/sin and subsampling)
        "shell_mult": np.array([np.sum(w_k[shell_idx == s]) for s in range(len(shell_q))], dtype=float),
    }


def polarizations(kvec: np.ndarray):
    """Return longitudinal unit vector and list of (d-1) transverse unit vectors."""
    dim = len(kvec)
    khat = kvec / np.linalg.norm(kvec)
    if dim == 2:
        t1 = np.array([-khat[1], khat[0]])
        return khat, [t1]
    ref = np.array([1.0, 0.0, 0.0]) if abs(khat[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    t1 = np.cross(khat, ref)
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(khat, t1)
    t2 /= np.linalg.norm(t2)
    return khat, [t1, t2]


def imposed_wave_dispersion_from_modes(pos: np.ndarray, box: np.ndarray,
                                       evals: np.ndarray, evecs: np.ndarray,
                                       q_max: float, max_shells: int = 40,
                                       max_per_shell: int = 12):
    """Compute exact imposed-wave dispersion omega_{s,l}(k) using full eigenbasis.

    Follows Eqs. (9)-(11) of Lerner & Bouchbinder (arXiv:2605.04986):
      f_i(k) = p_hat * exp(i k.r_i) - mean_j(p_hat * exp(i k.r_j))
      u(k) = H^{-1} f(k)
      omega(k)^2 = (f^dag H^{-1} f) / (f^dag H^{-2} f).
    Also returns dynamic structure factor / current moments (mean & width).
    """
    N, dim = pos.shape
    wdata = build_wavevectors(box, q_max, max_shells=max_shells, max_vecs=max_shells * max_per_shell * 2)
    rng = np.random.default_rng(7)
    mask = evals > 1e-12
    inv1 = 1.0 / evals[mask]
    inv2 = inv1 * inv1
    V = evecs[:, mask]

    shell_q = wdata["shell_q"]
    ns = len(shell_q)
    ws_list = [[] for _ in range(ns)]
    wl_list = [[] for _ in range(ns)]
    ws_mode_list = [[] for _ in range(ns)]  # <omega> weighted by |<f|e>|^2 (DHO check)
    wl_mode_list = [[] for _ in range(ns)]
    omegas_m = np.sqrt(evals[mask])

    for s in range(ns):
        idxs = np.where(wdata["shell_idx"] == s)[0]
        if len(idxs) > max_per_shell:
            idxs = rng.choice(idxs, size=max_per_shell, replace=False)
        for idx in idxs:
            kv = wdata["kvecs"][idx]
            kl, ts = polarizations(kv)
            phase = pos @ kv
            cp = np.cos(phase)
            cp -= cp.mean()
            sp_v = np.sin(phase)
            sp_v -= sp_v.mean()
            for is_l, plist in ((True, [kl]), (False, ts)):
                for ph in plist:
                    fc = (cp[:, None] * ph[None, :]).reshape(-1)
                    fs = (sp_v[:, None] * ph[None, :]).reshape(-1)
                    pc = (V.T @ fc) ** 2
                    ps = (V.T @ fs) ** 2
                    p = pc + ps
                    num = float(np.dot(p, inv1))
                    den = float(np.dot(p, inv2))
                    if den > 0 and num > 0:
                        w_iw = math.sqrt(num / den)
                        if is_l:
                            wl_list[s].append(w_iw)
                            wl_mode_list[s].append(float(np.dot(p, omegas_m) / (np.sum(p) + 1e-300)))
                        else:
                            ws_list[s].append(w_iw)
                            ws_mode_list[s].append(float(np.dot(p, omegas_m) / (np.sum(p) + 1e-300)))

    def summarize(lst):
        mean = np.array([np.mean(x) if x else np.nan for x in lst])
        sem = np.array([np.std(x, ddof=1) / math.sqrt(len(x)) if len(x) > 1 else 0.0 for x in lst])
        return mean, sem

    ws, ws_sem = summarize(ws_list)
    wl, wl_sem = summarize(wl_list)
    return {
        "q": shell_q,
        "w_s": ws, "w_s_sem": ws_sem,
        "w_l": wl, "w_l_sem": wl_sem,
        "w_s_raw": ws_list, "w_l_raw": wl_list,
    }


def imposed_wave_dispersion_solve(pos: np.ndarray, box: np.ndarray,
                                  solve_fn, matvec_fn, q_max: float,
                                  max_shells: int = 30, max_per_shell: int = 6,
                                  seed: int = 7):
    """Imposed-wave dispersion omega_{s,l}(k) via linear solver solve_fn(rhs) -> H^{-1} rhs.

    Used at large N where full diagonalization is infeasible.
    """
    N, dim = pos.shape
    wdata = build_wavevectors(box, q_max, max_shells=max_shells, max_vecs=max_shells * max_per_shell * 2)
    rng = np.random.default_rng(seed)
    shell_q = wdata["shell_q"]
    ns = len(shell_q)
    ws_list = [[] for _ in range(ns)]
    wl_list = [[] for _ in range(ns)]
    for s in range(ns):
        idxs = np.where(wdata["shell_idx"] == s)[0]
        if len(idxs) > max_per_shell:
            idxs = rng.choice(idxs, size=max_per_shell, replace=False)
        for idx in idxs:
            kv = wdata["kvecs"][idx]
            kl, ts = polarizations(kv)
            phase = pos @ kv
            cp = np.cos(phase)
            cp -= cp.mean()
            sp_v = np.sin(phase)
            sp_v -= sp_v.mean()
            for is_l, plist in ((True, [kl]), (False, ts)):
                for ph in plist:
                    num = 0.0
                    den = 0.0
                    for cs in (cp, sp_v):
                        f = (cs[:, None] * ph[None, :]).reshape(-1)
                        u = remove_translations(solve_fn(f), dim)
                        num += float(np.dot(f, u))
                        den += float(np.dot(u, u))
                    if num > 0 and den > 0:
                        w_iw = math.sqrt(num / den)
                        (wl_list if is_l else ws_list)[s].append(w_iw)
    ws = np.array([np.mean(x) if x else np.nan for x in ws_list])
    ws_sem = np.array([np.std(x, ddof=1) / math.sqrt(len(x)) if len(x) > 1 else 0.0 for x in ws_list])
    wl = np.array([np.mean(x) if x else np.nan for x in wl_list])
    wl_sem = np.array([np.std(x, ddof=1) / math.sqrt(len(x)) if len(x) > 1 else 0.0 for x in wl_list])
    return {"q": shell_q, "w_s": ws, "w_s_sem": ws_sem, "w_l": wl, "w_l_sem": wl_sem,
            "w_s_raw": ws_list, "w_l_raw": wl_list}


def fit_dispersion(q: np.ndarray, w: np.ndarray, w_sem: np.ndarray = None,
                   q_fit_max: float = None, model: str = "bvk"):
    """Fit odd dispersion omega(k):
      - 'linear':    c * k
      - 'cubic':     c * k - b * k^3  (b >= 0; b = c*xi^2/96)
      - 'odd_cubic': c * k + b * k^3  (unrestricted sign: allows positive fast-sound dispersion!)
      - 'bvk':       c * k / sqrt(1 + a2 * k^2)  (strictly monotone softening; a2 = xi^2/48)
      - 'quintic':   c * k - b * k^3 + d * k^5
      - 'pade':      c * k / (1 + a2 * k^2)
    Returns dict with params, cov, stderr, rmse, xi (for cubic/bvk/pade), and callable eval_w(k).
    """
    valid = np.isfinite(q) & np.isfinite(w) & (q > 0) & (w > 0)
    if q_fit_max is not None:
        valid &= (q <= q_fit_max)
    qf = q[valid]
    wf = w[valid]
    sf = None
    if w_sem is not None:
        sf = np.where(w_sem[valid] > 1e-6 * wf, w_sem[valid], 0.01 * wf)
    if len(qf) < 3:
        if model == "linear" and len(qf) >= 1:
            pass
        elif model in ("cubic", "odd_cubic", "bvk", "pade") and len(qf) >= 2:
            pass
        else:
            raise ValueError(f"Too few dispersion points ({len(qf)}) for {model} fit")

    if model == "linear":
        def fn(k, c): return c * k
        p0 = [wf[0] / qf[0]]
        bounds = ([0.0], [np.inf])
    elif model == "cubic":
        def fn(k, c, b): return c * k - b * (k ** 3)
        p0 = [wf[0] / qf[0], 0.01 * wf[0] / qf[0]]
        bounds = ([0.0, 0.0], [np.inf, np.inf])
    elif model == "odd_cubic":
        def fn(k, c, b): return c * k + b * (k ** 3)
        p0 = [wf[0] / qf[0], 0.0]
        bounds = ([0.0, -np.inf], [np.inf, np.inf])
    elif model == "bvk":
        def fn(k, c, a2): return c * k / np.sqrt(1.0 + a2 * k * k)
        p0 = [wf[0] / qf[0], 0.05]
        bounds = ([0.0, 0.0], [np.inf, np.inf])
    elif model == "quintic":
        def fn(k, c, b, d): return c * k - b * (k ** 3) + d * (k ** 5)
        p0 = [wf[0] / qf[0], 0.01 * wf[0] / qf[0], 0.0]
        bounds = ([0.0, -np.inf, -np.inf], [np.inf, np.inf, np.inf])
    elif model == "pade":
        def fn(k, c, a2): return c * k / (1.0 + a2 * k * k)
        p0 = [wf[0] / qf[0], 0.01]
        bounds = ([0.0, 0.0], [np.inf, np.inf])
    else:
        raise ValueError(model)

    popt, pcov = opt.curve_fit(fn, qf, wf, p0=p0, sigma=sf, absolute_sigma=(sf is not None),
                               bounds=bounds, maxfev=10000)
    perr = np.sqrt(np.maximum(0.0, np.diag(pcov)))
    res = wf - fn(qf, *popt)
    rmse = float(np.sqrt(np.mean(res * res)))
    out = {
        "model": model,
        "params": popt.tolist(),
        "stderr": perr.tolist(),
        "cov": pcov.tolist(),
        "rmse": rmse,
        "n_pts": int(len(qf)),
        "q_max": float(qf.max()),
        "c": float(popt[0]),
        "c_err": float(perr[0]),
        "fn": lambda k, p=popt, f=fn: f(np.asarray(k, dtype=float), *p),
    }
    if model == "cubic":
        c, b = popt
        xi2 = 96.0 * b / max(c, 1e-30)
        out["xi"] = float(math.sqrt(max(0.0, xi2)))
        dc, db = pcov[0, 0], pcov[1, 1]
        dcb = pcov[0, 1]
        if xi2 > 0:
            grad_c = -96.0 * b / (c * c)
            grad_b = 96.0 / c
            var_xi2 = grad_c ** 2 * dc + grad_b ** 2 * db + 2.0 * grad_c * grad_b * dcb
            out["xi_err"] = float(math.sqrt(max(0.0, var_xi2)) / (2.0 * math.sqrt(xi2)))
        else:
            out["xi_err"] = 0.0
    elif model == "bvk":
        c, a2 = popt
        # c*k / sqrt(1 + a2 k^2) = c*k - (c*a2/2) k^3 => a2/2 = xi^2 / 96 => xi = sqrt(48 * a2)
        out["xi"] = float(math.sqrt(max(0.0, 48.0 * a2)))
        out["xi_err"] = float(0.5 * 48.0 * perr[1] / math.sqrt(max(1e-30, 48.0 * a2))) if a2 > 0 else 0.0
    elif model == "pade":
        c, a2 = popt
        out["xi"] = float(math.sqrt(max(0.0, 96.0 * a2)))
        out["xi_err"] = float(0.5 * 96.0 * perr[1] / math.sqrt(max(1e-30, 96.0 * a2))) if a2 > 0 else 0.0
    elif model == "quintic":
        c, b, d = popt
        out["xi"] = float(math.sqrt(max(0.0, 96.0 * max(0.0, b) / max(c, 1e-30))))
        out["xi_err"] = float("nan")
    return out


def sq_dispersion_from_current(omegas: np.ndarray, curr: dict, sigma_w: float = 0.15,
                               q_max: float = None, c_guess_s: float = None, c_guess_l: float = None,
                               w_cov_max: float = None):
    """Extract acoustic dispersion omega_{s,l}^SQ(q) and linewidth Gamma_{s,l}(q) directly from
    the dynamical current correlation spectrum C_{T,L}(q, omega) via local DHO peak fitting.

    This fit omits the inverse fourth moment of the imposed-wave denominator.
    Overlapping peaks, smoothing and missing frequencies can still bias it.
    """
    qs = curr["wdata"]["shell_q"]
    if q_max is not None:
        smask = qs <= q_max + 1e-12
    else:
        smask = np.ones(len(qs), dtype=bool)
    q_out = qs[smask]
    ns = len(q_out)
    # Build fine omega grid covering the eigenmode range
    w_min = max(0.01, float(np.min(omegas)))
    w_max = float(np.max(omegas))
    grid = np.linspace(w_min, w_max, 240)
    # Vectorized KDE kernel: (n_grid, M) -> do per-shell matmul
    sk = max(sigma_w, (w_max - w_min) / 100.0)
    kern = np.exp(-0.5 * ((grid[:, None] - omegas[None, :]) / sk) ** 2) / (math.sqrt(2.0 * math.pi) * sk)

    ws = np.full(ns, np.nan)
    ws_sem = np.full(ns, np.nan)
    gs = np.full(ns, np.nan)
    wl = np.full(ns, np.nan)
    wl_sem = np.full(ns, np.nan)
    gl = np.full(ns, np.nan)

    def fit_branch(p_mat, c_g, w_out, werr_out, g_out):
        prev_w = None
        for i_out, s in enumerate(np.where(smask)[0]):
            pw = p_mat[s]
            tot = float(np.sum(pw))
            if tot <= 1e-12:
                continue
            prof = kern @ pw
            if c_g is not None and i_out == 0:
                w_init = c_g * qs[s]
            elif prev_w is not None:
                w_init = prev_w * (qs[s] / qs[np.where(smask)[0][i_out - 1]])
            else:
                w_init = float(grid[np.argmax(prof)])
            # Search window around expected peak to avoid picking unrelated flat band
            if prev_w is not None or c_g is not None:
                lo = max(w_min, 0.35 * w_init)
                hi = min(w_max, max(w_init * 1.45, w_init + 1.5 * sk))
                wm = (grid >= lo) & (grid <= hi)
            else:
                wm = np.ones_like(grid, dtype=bool)
            if not np.any(wm):
                continue
            gp = grid[wm]
            pp = prof[wm]
            ip = int(np.argmax(pp))
            w_pk = float(gp[ip])
            # Mask shells whose acoustic peak is truncated by the low-mode ceiling w_cov_max!
            if w_cov_max is not None and (w_pk > 0.85 * w_cov_max or w_init > 0.90 * w_cov_max):
                continue
            p_pk = float(pp[ip])
            # Fit DHO shape A * (w^2 * gam) / ((w^2 - w0^2)^2 + (2*w*gam)^2) near peak (FWHM region)
            fmask = pp >= 0.35 * p_pk
            # Fit points above the height cut in the search window.
            idxs = np.where(fmask)[0]
            if len(idxs) >= 4:
                try:
                    def dho(wv, A, w0, gam):
                        return A * (wv * wv * gam) / ((wv * wv - w0 * w0) ** 2 + (2.0 * wv * gam) ** 2 + 1e-30)
                    popt, pcov = opt.curve_fit(
                        dho, gp[fmask], pp[fmask],
                        p0=[4.0 * p_pk * max(sk, 0.05), w_pk, max(sk, 0.05)],
                        bounds=([0.0, max(w_min, 0.5 * w_pk), 0.2 * sk], [np.inf, min(w_max, 1.5 * w_pk), max(w_pk, 2.0 * sk)]),
                        maxfev=2000,
                    )
                    w_out[i_out] = float(popt[1])
                    werr_out[i_out] = float(max(math.sqrt(max(0.0, pcov[1, 1])), 0.02 * popt[1]))
                    # Deconvolve KDE sigma_w approximately in quadrature
                    g_fit = float(popt[2])
                    g_out[i_out] = math.sqrt(max(0.0, g_fit * g_fit - (1.1774 * sk) ** 2))
                    prev_w = w_out[i_out]
                    continue
                except Exception:
                    pass
            # Fallback to local peak + HWHM
            w_out[i_out] = w_pk
            werr_out[i_out] = 0.05 * w_pk
            # Estimate HWHM
            half = 0.5 * p_pk
            above = gp[pp >= half]
            hwhm = 0.5 * (above[-1] - above[0]) if len(above) >= 2 else sk
            g_out[i_out] = math.sqrt(max(0.0, hwhm * hwhm - (1.1774 * sk) ** 2))
            prev_w = w_pk

    fit_branch(curr["p_s"], c_guess_s, ws, ws_sem, gs)
    fit_branch(curr["p_l"], c_guess_l, wl, wl_sem, gl)
    return {
        "q": q_out, "w_s": ws, "w_s_sem": ws_sem, "gam_s": gs,
        "w_l": wl, "w_l_sem": wl_sem, "gam_l": gl,
    }


def continuum_ph_dos(omega_grid: np.ndarray, dim: int, rho: float,
                     fit_s: dict, fit_l: dict, k_D: float, k_samples: int = 4000) -> np.ndarray:
    """Compute the continuum estimate per particle on the increasing branches.

    Its full-frequency integral is d if both branches extend to k_D.

    Uses exact Jacobian D_{ph,lambda}(omega) = (S_{d-1} / ((2 pi)^d rho)) * k^{d-1} |dk/domega|
    evaluated up to the turning point k_turn (where domega/dk = 0) or k_D, whichever is smaller.
    """
    out = np.zeros_like(omega_grid, dtype=float)
    pref = (2.0 * np.pi / ((2.0 * np.pi) ** 2 * rho)) if dim == 2 else (4.0 * np.pi / ((2.0 * np.pi) ** 3 * rho))
    deg_s = 1 if dim == 2 else 2
    for deg, fit in ((deg_s, fit_s), (1, fit_l)):
        ks = np.linspace(1e-5, k_D, k_samples)
        ws = fit["fn"](ks)
        dw = np.gradient(ws, ks)
        # Keep only monotone ascending acoustic branch up to first turning point
        bad = np.where(dw <= 1e-8 * fit["c"])[0]
        if len(bad) > 0:
            end = bad[0]
            if end < 3:
                continue
            ks, ws, dw = ks[:end], ws[:end], dw[:end]
        k_of_w = np.interp(omega_grid, ws, ks, left=np.nan, right=np.nan)
        dw_of_w = np.interp(omega_grid, ws, dw, left=np.nan, right=np.nan)
        ok = np.isfinite(k_of_w) & (dw_of_w > 0)
        out[ok] += pref * deg * (k_of_w[ok] ** (dim - 1)) / dw_of_w[ok]
    return out


def discrete_ph_dos(omega_grid: np.ndarray, box: np.ndarray, N: int,
                    fit_s: dict, fit_l: dict, k_D: float, sigma_w: float,
                    gamma_fn_s=None, gamma_fn_l=None) -> np.ndarray:
    """Finite-size discrete-wavevector phononic VDoS (Gaussian or DHO broadened) normalized per particle."""
    dim = len(box)
    # Use full wavevector sum up to k_D (large max_shells/max_vecs to avoid truncating BZ!)
    wdata = build_wavevectors(box, k_D, max_shells=600, max_vecs=3000)
    qs = wdata["kmag"]
    wk = wdata["w_k"]
    deg_s = 1 if dim == 2 else 2
    out = np.zeros_like(omega_grid, dtype=float)
    ws_k = fit_s["fn"](qs)
    wl_k = fit_l["fn"](qs)
    # Drop modes beyond a turning point of the fitted branch.
    for arr, fit in ((ws_k, fit_s), (wl_k, fit_l)):
        k_d = np.linspace(1e-5, max(qs.max(), k_D), 2000)
        w_d = fit["fn"](k_d)
        dw_d = np.gradient(w_d, k_d)
        bad_d = np.where(dw_d <= 1e-8 * fit["c"])[0]
        if len(bad_d) > 0 and bad_d[0] > 3:
            k_turn = k_d[bad_d[0]]
            arr[qs > k_turn] = np.nan
    for deg, w_k_br, gfn in ((deg_s, ws_k, gamma_fn_s), (1, wl_k, gamma_fn_l)):
        ok = np.isfinite(w_k_br) & (w_k_br > 0)
        if not np.any(ok):
            continue
        wv = w_k_br[ok]
        qv = qs[ok]
        wt = wk[ok] * deg / N
        if gfn is None:
            # Gaussian broadening matched to histogram/KDE resolution
            diff = omega_grid[:, None] - wv[None, :]
            kern = np.exp(-0.5 * (diff / sigma_w) ** 2) / (math.sqrt(2.0 * math.pi) * sigma_w)
            out += kern @ wt
        else:
            gam = np.maximum(1e-6, gfn(qv))
            w = omega_grid[:, None]
            # Damped oscillator approximation with widths combined in quadrature
            geff = np.sqrt(gam[None, :] ** 2 + sigma_w ** 2)
            denom = (w * w - wv[None, :] ** 2) ** 2 + (2.0 * w * geff) ** 2
            kern = (2.0 / math.pi) * (w * w * geff) / np.maximum(denom, 1e-30)
            out += kern @ wt
    return out


def compute_current_spectrum(pos: np.ndarray, box: np.ndarray,
                             evecs: np.ndarray, q_max: float,
                             max_shells: int = 400, max_vecs: int = 2000,
                             wdata: dict = None):
    """Compute branch-resolved plane-wave projection p_s(shell, alpha), p_l(shell, alpha).

    Uses full wavevector coverage up to q_max (chunked BLAS matmuls for speed).
    """
    N, dim = pos.shape
    M = evecs.shape[1]
    if wdata is None:
        wdata = build_wavevectors(box, q_max, max_shells=max_shells, max_vecs=max_vecs)
    K = len(wdata["kmag"])
    ns = len(wdata["shell_q"])
    p_s = np.zeros((ns, M), dtype=float)
    p_l = np.zeros((ns, M), dtype=float)
    e = evecs.reshape(N, dim, M)
    e = e - e.mean(axis=0, keepdims=True)
    # Process k-vectors in chunks for fast BLAS matrix multiply
    chunk = 64
    e_flat = [e[:, d, :] for d in range(dim)]  # each (N, M)
    for start in range(0, K, chunk):
        end = min(K, start + chunk)
        ksub = wdata["kvecs"][start:end]  # (C, dim)
        ph = ksub @ pos.T  # (C, N)
        cp = np.cos(ph)
        sp_v = np.sin(ph)
        ec = [cp @ e_flat[d] for d in range(dim)]  # list of (C, M)
        es = [sp_v @ e_flat[d] for d in range(dim)]
        for ci in range(end - start):
            idx = start + ci
            kl, ts = polarizations(ksub[ci])
            s = int(wdata["shell_idx"][idx])
            wt = float(wdata["w_k"][idx]) / N
            lc = sum(kl[d] * ec[d][ci] for d in range(dim))
            ls = sum(kl[d] * es[d][ci] for d in range(dim))
            p_l[s] += wt * (lc * lc + ls * ls)
            for t in ts:
                tc = sum(t[d] * ec[d][ci] for d in range(dim))
                ts_v = sum(t[d] * es[d][ci] for d in range(dim))
                p_s[s] += wt * (tc * tc + ts_v * ts_v)
    return {"wdata": wdata, "p_s": p_s, "p_l": p_l}


def pw_and_matched_filter_weights(omegas: np.ndarray, curr: dict,
                                  fit_s: dict, fit_l: dict,
                                  k_D: float, gamma_s_k=None, gamma_l_k=None,
                                  sigma_w: float = 0.05, eta_shell: float = 2.0,
                                  N: int = None, sample_weights: np.ndarray = None):
    """Compute plane-wave / S(q,omega) family of per-mode Q weights w_alpha^Q in [0, 1]:
      - w_pw_qD: fixed-q_D cutoff baseline (1 - sum_{q<=q_D} (p_s+p_l))
      - w_sq_adapt: nonlinear-dispersion adaptive shell weight around k_{s,l}(omega)
      - w_sq_trough: Mizuno-Minamitani-style trough cutoff q_T(omega) from C_T(q,omega)
      - w_mf: DHO matched-filter weight using measured nonlinear omega_{s,l}(k) & Gamma_{s,l}(k)
    Also returns estimated linewidths Gamma_s(q), Gamma_l(q) from C_{T,L}(q,omega) peaks.
    """
    qs = curr["wdata"]["shell_q"]
    mult = curr["wdata"]["shell_mult"]
    p_s = curr["p_s"]  # (ns, M)
    p_l = curr["p_l"]  # (ns, M)
    ns, M = p_s.shape
    dim = curr["wdata"]["kvecs"].shape[1]
    deg_s = 1 if dim == 2 else 2

    # Fixed q_D baseline
    mask_D = qs <= k_D + 1e-12
    w_ph_D = np.sum(p_s[mask_D], axis=0) + np.sum(p_l[mask_D], axis=0)
    w_pw_qD = np.clip(1.0 - w_ph_D, 0.0, 1.0)

    # Estimate branch frequencies and deconvolved intrinsic linewidths directly from C_{T,L}(q,omega)
    # Remember: KDE broadening with sigma_w has HWHM ~ 1.177 * sigma_w, so intrinsic HWHM ~ sqrt(max(0, hwhm_tot^2 - hwhm_kde^2))
    # Also detect the ACTUAL peak frequency w_peak(q) of C(q,omega) for anisotropic/zone-edge shells!
    def estimate_gamma(p_br, fit, deg):
        gam = np.zeros(ns, dtype=float)
        w_peak = np.zeros(ns, dtype=float)
        for s in range(ns):
            wt = p_br[s]
            tot = float(np.sum(wt))
            w0 = float(fit["fn"](qs[s]))
            if tot <= 1e-12 or not np.isfinite(w0) or w0 <= 0:
                gam[s] = 0.0
                w_peak[s] = max(w0, 1e-3)
                continue
            # Robust weighted Lorentzian-like half-width using modes near w0 (exclude distant defect tail)
            win = np.abs(omegas - w0) <= max(3.5 * sigma_w, 0.55 * w0)
            if np.sum(wt[win]) > 0.25 * tot:
                wsub = omegas[win]
                psub = wt[win] / np.sum(wt[win])
                order = np.argsort(wsub)
                cdf = np.cumsum(psub[order])
                q25 = np.interp(0.25, cdf, wsub[order])
                q50 = np.interp(0.50, cdf, wsub[order])
                q75 = np.interp(0.75, cdf, wsub[order])
                # Note: raw mode weights have NO KDE broadening, so 0.5*(q75-q25) is directly the intrinsic HWHM!
                hwhm_intr = max(0.0, 0.5 * (q75 - q25))
                gam[s] = hwhm_intr
                w_peak[s] = q50
            else:
                gam[s] = max(0.08 * w0, 0.0)
                w_peak[s] = w0
        return gam, w_peak

    gam_s_est, wpk_s = estimate_gamma(p_s, fit_s, deg_s)
    gam_l_est, wpk_l = estimate_gamma(p_l, fit_l, 1)
    gam_s = gam_s_est if gamma_s_k is None else np.asarray(gamma_s_k(qs), dtype=float)
    gam_l = gam_l_est if gamma_l_k is None else np.asarray(gamma_l_k(qs), dtype=float)
    gam_s = np.maximum(gam_s, 0.0)
    gam_l = np.maximum(gam_l, 0.0)

    # Adaptive shell weight: keep q <= k_lambda(omega) + eta * dk_lambda(omega)
    # Use inverse of nonlinear fit up to turning point
    def invert_shell_bounds(fit, gam):
        k_dense = np.linspace(1e-5, max(qs.max(), k_D), 2000)
        w_dense = fit["fn"](k_dense)
        dw = np.gradient(w_dense, k_dense)
        bad = np.where(dw <= 1e-8 * fit["c"])[0]
        if len(bad) > 0 and bad[0] > 3:
            k_dense, w_dense, dw = k_dense[:bad[0]], w_dense[:bad[0]], dw[:bad[0]]
        w_max = w_dense[-1]
        k_of_w = np.interp(np.minimum(omegas, w_max), w_dense, k_dense)
        vg_of_w = np.interp(np.minimum(omegas, w_max), w_dense, dw)
        # Approximate linewidth at k(omega)
        g_of_w = np.interp(k_of_w, qs, gam)
        dk = eta_shell * np.maximum(g_of_w, sigma_w) / np.maximum(vg_of_w, 0.1 * fit["c"])
        # Above w_max of branch, cut at k_D (past acoustic band -> no extra high-q modes)
        q_hi = np.where(omegas <= w_max, np.minimum(k_D, k_of_w + dk), k_of_w)
        q_lo = np.where(omegas <= w_max, np.maximum(0.0, k_of_w - dk), k_D + 1.0)
        return q_lo, q_hi, w_max

    qlo_s, qhi_s, wmax_s = invert_shell_bounds(fit_s, gam_s)
    qlo_l, qhi_l, wmax_l = invert_shell_bounds(fit_l, gam_l)
    w_ph_sq = np.zeros(M, dtype=float)
    for m in range(M):
        ms = (qs >= qlo_s[m]) & (qs <= qhi_s[m])
        ml = (qs >= qlo_l[m]) & (qs <= qhi_l[m])
        w_ph_sq[m] = np.sum(p_s[ms, m]) + np.sum(p_l[ml, m])
    w_sq_adapt = np.clip(1.0 - w_ph_sq, 0.0, 1.0)

    # Trough-cutoff q_T(omega) (analog of Mizuno & Minamitani 2026) evaluated per omega bin
    n_bins = max(12, min(60, int(round((omegas.max() - omegas.min()) / max(sigma_w, 1e-3)))))
    edges = np.linspace(max(0.0, omegas.min() - 1e-6), omegas.max() + 1e-6, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    bw = edges[1] - edges[0]
    C_s = np.zeros((ns, n_bins), dtype=float)
    C_l = np.zeros((ns, n_bins), dtype=float)
    C_s_dho = np.zeros((ns, n_bins), dtype=float)
    C_l_dho = np.zeros((ns, n_bins), dtype=float)
    # Normalize per mode count in shell: C_lambda(q, omega) = (1/(N*mult)) sum_alpha p(q,alpha) K(omega-omega_alpha)
    sk = max(sigma_w, bw)
    kern_w = np.exp(-0.5 * ((centers[None, :] - omegas[:, None]) / sk) ** 2)
    kern_w /= math.sqrt(2.0 * math.pi) * sk
    # Use sample_weights=1/n_cfg so C is ensemble-averaged per configuration
    sw = np.ones(M, dtype=float) if sample_weights is None else sample_weights
    # Note: p_s[s, m] sums over shell (degeneracy = mult[s]*deg_s). Divide by mult[s]*deg_s to get per-mode density!
    for s in range(ns):
        denom_s = max(mult[s] * deg_s, 1e-12)
        denom_l = max(mult[s], 1e-12)
        C_s[s] = ((p_s[s] * sw) @ kern_w) / denom_s
        C_l[s] = ((p_l[s] * sw) @ kern_w) / denom_l
        # Approximate the line shape by a pseudo-Voigt profile.
        # When intrinsic gamma -> 0 (pure crystal mode), model is EXACTLY the Gaussian G_{sk}(omega - w0)!
        for C_dho, w0, gam_val in ((C_s_dho, float(fit_s["fn"](qs[s])), gam_s[s]),
                                   (C_l_dho, float(fit_l["fn"](qs[s])), gam_l[s])):
            if np.isfinite(w0) and w0 > 0:
                if gam_val < 0.15 * sk:
                    C_dho[s] = np.exp(-0.5 * ((centers - w0) / sk) ** 2) / (math.sqrt(2.0 * math.pi) * sk)
                else:
                    # Pseudo-Voigt combination of Gaussian(sk) + Lorentzian(gam_val) with matched FWHM
                    # Exact FWHM via Olivero-Longbothum approximation (accurate to <0.02%)
                    fG = 2.35482 * sk
                    fL = 2.0 * gam_val
                    fV = (fG ** 5 + 2.69269 * fG ** 4 * fL + 2.42843 * fG ** 3 * fL ** 2
                          + 4.47163 * fG ** 2 * fL ** 3 + 0.07842 * fG * fL ** 4 + fL ** 5) ** 0.2
                    rL = fL / fV
                    eta_pv = np.clip(1.36603 * rL - 0.47719 * rL ** 2 + 0.11116 * rL ** 3, 0.0, 1.0)
                    sig_v = fV / 2.35482
                    gam_v = 0.5 * fV
                    g_part = np.exp(-0.5 * ((centers - w0) / sig_v) ** 2) / (math.sqrt(2.0 * math.pi) * sig_v)
                    l_part = (gam_v / math.pi) / ((centers - w0) ** 2 + gam_v ** 2)
                    # Blend while preserving exact unit integral over omega
                    C_dho[s] = (1.0 - eta_pv) * g_part + eta_pv * l_part

    # Trough criterion q_T(omega) from C_s(q, omega) vs q at each omega bin
    qT_bin = np.full(n_bins, k_D, dtype=float)
    qL_bin = np.full(n_bins, k_D, dtype=float)
    for b in range(n_bins):
        for Cmat, qout in ((C_s, qT_bin), (C_l, qL_bin)):
            prof = Cmat[:, b]
            if np.max(prof) <= 1e-12:
                continue
            i_max = int(np.argmax(prof))
            S_max = prof[i_max]
            # find first local min after peak
            i_min = len(prof) - 1
            for i in range(i_max + 1, len(prof) - 1):
                if prof[i] <= prof[i - 1] and prof[i] <= prof[i + 1]:
                    i_min = i
                    break
            S_min = prof[i_min]
            target = S_min + 0.5 * (S_max - S_min)
            q_half = qs[i_min]
            for i in range(i_max, i_min):
                if prof[i] >= target >= prof[i + 1]:
                    frac = (prof[i] - target) / max(prof[i] - prof[i + 1], 1e-30)
                    q_half = qs[i] + frac * (qs[i + 1] - qs[i])
                    break
            qout[b] = min(qs[i_min], qs[i_max] + 2.0 * (q_half - qs[i_max]))

    # Acoustic purity ratios A_lambda(q, omega) = min(1, C_dho / C_tot)
    A_s = np.minimum(1.0, C_s_dho / np.maximum(C_s, 1e-30))
    A_l = np.minimum(1.0, C_l_dho / np.maximum(C_l, 1e-30))

    # Map back to each mode alpha by interpolating omega_alpha on centers
    w_ph_mf = np.zeros(M, dtype=float)
    w_ph_trough = np.zeros(M, dtype=float)
    bin_idx = np.clip(np.searchsorted(centers, omegas) - 1, 0, n_bins - 2)
    t_frac = np.clip((omegas - centers[bin_idx]) / np.maximum(centers[bin_idx + 1] - centers[bin_idx], 1e-30), 0.0, 1.0)
    for m in range(M):
        bi = bin_idx[m]
        tf = t_frac[m]
        a_s_m = (1.0 - tf) * A_s[:, bi] + tf * A_s[:, bi + 1]
        a_l_m = (1.0 - tf) * A_l[:, bi] + tf * A_l[:, bi + 1]
        # Normalize by max(1, pw_tot) to prevent disordered-position plane-wave overcompleteness (pw_tot ~ 1.06 at k_D)
        # from collapsing w_mf = 1 - w_ph_mf to zero!
        pw_tot = float(np.sum(p_s[:, m]) + np.sum(p_l[:, m]))
        if pw_tot > 1e-12:
            raw_ph = float(np.sum(a_s_m * p_s[:, m]) + np.sum(a_l_m * p_l[:, m]))
            w_ph_mf[m] = raw_ph / max(1.0, pw_tot)
        qT = (1.0 - tf) * qT_bin[bi] + tf * qT_bin[bi + 1]
        qL = (1.0 - tf) * qL_bin[bi] + tf * qL_bin[bi + 1]
        w_ph_trough[m] = float(np.sum(p_s[qs <= qT, m]) + np.sum(p_l[qs <= qL, m])) / max(1.0, pw_tot)

    w_mf = np.clip(1.0 - w_ph_mf, 0.0, 1.0)
    w_sq_trough = np.clip(1.0 - w_ph_trough, 0.0, 1.0)

    return {
        "w_pw_qD": w_pw_qD,
        "w_sq_adapt": w_sq_adapt,
        "w_sq_trough": w_sq_trough,
        "w_mf": w_mf,
        "gam_s": gam_s,
        "gam_l": gam_l,
        "q": qs,
        "centers": centers,
        "C_s": C_s,
        "C_l": C_l,
        "C_s_dho": C_s_dho,
        "C_l_dho": C_l_dho,
        "A_s": A_s,
        "A_l": A_l,
        "qT_bin": qT_bin,
    }


def build_cage_operator(pos: np.ndarray, box: np.ndarray, pairs: np.ndarray):
    """Build sparse CR displacement operator C such that u_cr = C @ u, using neighbor pairs (N_b, 2).

    u_i^cr = u_i - (1/z_i) sum_{j in N(i)} u_j.
    """
    N, dim = pos.shape
    rows = []
    cols = []
    vals = []
    adj = [[] for _ in range(N)]
    for i, j in pairs:
        i, j = int(i), int(j)
        adj[i].append(j)
        adj[j].append(i)
    for i in range(N):
        nbrs = adj[i]
        rows.append(i)
        cols.append(i)
        vals.append(1.0)
        if nbrs:
            w = -1.0 / len(nbrs)
            for j in nbrs:
                rows.append(i)
                cols.append(j)
                vals.append(w)
    C_node = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
    return C_node, adj


def cage_relative_weights(pos: np.ndarray, box: np.ndarray, pairs: np.ndarray,
                          evecs: np.ndarray, omegas: np.ndarray,
                          fit_s: dict, fit_l: dict, gamma_Q: float = 1.0):
    """Compute raw and nonlinear-dispersion-corrected cage-relative weights in [0, 1].

    For a pure plane wave of wavevector k, the exact cage-averaged CR transfer factor is
    gamma_cr(k) = (1/N) sum_i |1 - (1/z_i) sum_{j in N(i)} exp(i k . r_ij)|^2.
    """
    N, dim = pos.shape
    M = evecs.shape[1]
    C_node, adj = build_cage_operator(pos, box, pairs)
    cr_norm2 = np.zeros(M, dtype=float)
    for m in range(M):
        e = evecs[:, m].reshape(N, dim)
        ecr = C_node @ e
        cr_norm2[m] = float(np.sum(ecr * ecr))

    # Sample the isotropic shell average of gamma_cr(k).
    r_ij_list = []
    for i, j in pairs:
        dv = mic_disp(pos[j] - pos[i], box)
        r_ij_list.append(dv)
    r_ij = np.array(r_ij_list)
    r_len = np.linalg.norm(r_ij, axis=1)
    # Build isotropic average of |1 - (1/z_i) sum_j exp(i k . r_ij)|^2 over random directions
    rng = np.random.default_rng(99)
    n_dir = 32
    dirs = rng.normal(size=(n_dir, dim))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    # Precompute neighbor displacements per node
    nbr_vecs = []
    for i in range(N):
        vs = [mic_disp(pos[j] - pos[i], box) for j in adj[i]]
        nbr_vecs.append(np.array(vs) if vs else np.zeros((0, dim)))

    # Sample k grid up to turning point / Nyquist
    k_grid = np.linspace(0.0, 4.5, 46)
    g_grid = np.zeros_like(k_grid)
    # Subsample up to 200 nodes for speed.
    node_idx = np.linspace(0, N - 1, min(N, 200), dtype=int)
    for ik, k in enumerate(k_grid):
        if k == 0.0:
            continue
        acc = 0.0
        for dvec in dirs:
            kv = k * dvec
            for i in node_idx:
                vs = nbr_vecs[i]
                if len(vs) == 0:
                    acc += 1.0
                    continue
                ph = vs @ kv
                mr = np.mean(np.cos(ph))
                mi = np.mean(np.sin(ph))
                acc += (1.0 - mr) ** 2 + mi ** 2
        g_grid[ik] = acc / (n_dir * len(node_idx))

    # Map omega -> gamma_ph(omega) weighted by nonlinear-dispersion branch DOS
    k_dense = np.linspace(1e-5, k_grid.max(), 1000)
    deg_s = 1 if dim == 2 else 2
    dos_s = np.zeros_like(omegas)
    dos_l = np.zeros_like(omegas)
    gam_s_w = np.zeros_like(omegas)
    gam_l_w = np.zeros_like(omegas)
    for deg, fit, dos_out, gam_out in ((deg_s, fit_s, dos_s, gam_s_w), (1, fit_l, dos_l, gam_l_w)):
        wd = fit["fn"](k_dense)
        dw = np.gradient(wd, k_dense)
        bad = np.where(dw <= 1e-8 * fit["c"])[0]
        kd, wdc, dwc = (k_dense[:bad[0]], wd[:bad[0]], dw[:bad[0]]) if (len(bad) > 0 and bad[0] > 3) else (k_dense, wd, dw)
        kw = np.interp(omegas, wdc, kd, left=np.nan, right=kd[-1])
        dw_w = np.interp(omegas, wdc, dwc, left=np.nan, right=np.nan)
        ok = np.isfinite(kw) & np.isfinite(dw_w) & (dw_w > 0)
        dos_out[ok] = deg * (kw[ok] ** (dim - 1)) / dw_w[ok]
        gam_out[ok] = np.interp(kw[ok], k_grid, g_grid)
        gam_out[~ok] = np.interp(kd[-1], k_grid, g_grid)
    wt_tot = dos_s + dos_l
    gamma_ph = np.where(wt_tot > 0, (dos_s * gam_s_w + dos_l * gam_l_w) / np.maximum(wt_tot, 1e-30),
                        np.interp(k_grid.max(), k_grid, g_grid))

    # For typical dipolar/quadrupolar core, gamma_Q ~ 1.0..1.35 (checked via sensitivity sweep!)
    w_cr_raw = np.clip(cr_norm2, 0.0, 1.0)
    w_cr_nl_unclip = (cr_norm2 - gamma_ph) / np.maximum(gamma_Q - gamma_ph, 0.05)
    w_cr_nl = np.clip(w_cr_nl_unclip, 0.0, 1.0)
    return {
        "cr_norm2": cr_norm2,
        "gamma_ph": gamma_ph,
        "w_cr_raw": w_cr_raw,
        "w_cr_nl": w_cr_nl,
        "w_cr_nl_unclip": w_cr_nl_unclip,
        "k_grid": k_grid,
        "g_grid": g_grid,
    }


def bond_space_weights_dense(S_mat: sp.csr_matrix, evals: np.ndarray, evecs: np.ndarray,
                             lam_cuts=(2.0, 3.0, 5.0, 8.0), mode_filter_tol: float = 1e-10,
                             return_bases: bool = False):
    """Exact bond-space operator A = S M^{-1} S^T decomposition via SVD of B = S M^{-1/2}.

    By SVD: B = sum_m sqrt(lambda_m) |b_m><v_m|, so:
      - |b_m> are eigenvectors of A = B B^T = S M^{-1} S^T with eigenvalues lambda_m.
      - |v_m> are orthonormal eigenvectors of B^T B = M^{-1/2} S^T S M^{-1/2} in R^{dN}.
    Also computes the orthonormalized raw bond-dipole subspace span{S^T |b_m> : lambda_m > lambda_c}.
    Thresholds are multiples of the median positive eigenvalue, a reference scale.
    return_bases exposes the selected QR bases for diagnostics after selection.
    """
    mask = evals > mode_filter_tol
    lam_M = evals[mask]
    V_M = evecs[:, mask]  # (dN, r)
    # Compute B_eig = S @ V_M @ diag(lam_M^{-1/2}), shape (N_b, r)
    # Note: nonzero singular values of B_eig equal those of B = S M^{-1/2}!
    SV = S_mat @ V_M  # (N_b, r)
    B_eig = SV * (1.0 / np.sqrt(lam_M))[None, :]
    # SVD in eigenbasis of M (fast when r <= ~3000)
    U_b, svals, Vt_eig = la.svd(B_eig, full_matrices=False)
    lams = svals * svals  # descending eigenvalues of A
    # Reference scale from all numerically positive eigenvalues.
    nz = lams[lams > 1e-10]
    lam_ph = float(np.median(nz)) if len(nz) > 0 else 1.0

    # Note: columns of Vt_eig.T are |v_m> expressed DIRECTLY in the harmonic eigenbasis V_M!
    # Therefore |<v_m | e_alpha>|^2 = Vt_eig[m, alpha]^2!
    out_v = {}
    out_d = {}
    out_counts = {}
    bases = {}
    # Full-length array mapping back to all columns of evecs
    idx_nz = np.where(mask)[0]
    for mult in lam_cuts:
        lc = mult * lam_ph
        M_Q = int(np.sum(lams > lc))
        wv = np.zeros(len(evals), dtype=float)
        wd = np.zeros(len(evals), dtype=float)
        if M_Q > 0:
            wv[idx_nz] = np.clip(np.sum(Vt_eig[:M_Q, :] ** 2, axis=0), 0.0, 1.0)
            # Raw dipole directions d_m = S^T b_m in coordinate space, orthonormalized via QR/SVD
            D_coord = S_mat.T @ U_b[:, :M_Q]  # (dN, M_Q)
            Q_d, _ = la.qr(D_coord, mode="economic")
            # Overlap with original harmonic modes
            ov = Q_d.T @ evecs  # (M_Q, M_all)
            wd = np.clip(np.sum(ov * ov, axis=0), 0.0, 1.0)
        out_v[mult] = wv
        out_d[mult] = wd
        out_counts[mult] = M_Q
        if return_bases:
            bases[mult] = Q_d if M_Q else np.empty((evecs.shape[0], 0))

    return {
        "lams": lams,
        **({"Q_d": bases} if return_bases else {}),
        "lam_ph": lam_ph,
        "w_A_v": out_v,
        "w_A_d": out_d,
        "M_Q": out_counts,
        "s_bond_score": np.where(mask, np.sum(B_eig * B_eig, axis=0), 0.0) if len(mask) == len(evals) and np.all(mask) else _scatter_score(mask, np.sum(B_eig * B_eig, axis=0)),
    }


def _scatter_score(mask, vals):
    out = np.zeros(len(mask), dtype=float)
    out[mask] = vals
    return out


def bond_space_weights_sparse(S_mat: sp.csr_matrix, H_mat: sp.csr_matrix,
                              evals_low: np.ndarray, evecs_low: np.ndarray,
                              n_top: int = 80, lam_cuts=(2.0, 3.0, 5.0, 8.0),
                              dim: int = 2, lam_ph_override: float = None):
    """Iterative sparse-LU Lanczos extraction of top n_top modes of A = S M^{-1} S^T.

    Approximate the top n_top eigenpairs without building the dense matrix A.
    Check the lowest returned eigenvalue against the cutoff for each sample.
    """
    N_b, dN = S_mat.shape
    N = dN // dim
    # Regularize tiny translational nullspace with tiny shift + explicit projection
    reg = 1e-11
    H_reg = (H_mat + reg * sp.eye(dN, format="csc")).tocsc()
    lu = spla.splu(H_reg)

    def matvec_A(x):
        rhs = remove_translations(S_mat.T @ x, dim)
        sol = remove_translations(lu.solve(rhs), dim)
        return S_mat @ sol

    op = spla.LinearOperator((N_b, N_b), matvec=matvec_A, dtype=float)
    k_req = min(n_top, N_b - 2)
    lams_raw, U_raw = spla.eigsh(op, k=k_req, which="LA", tol=1e-6, maxiter=1000)
    order = np.argsort(lams_raw)[::-1]
    lams = lams_raw[order]
    U_b = U_raw[:, order]

    # Use an external reference when supplied. The fallback differs from the dense median.
    if lam_ph_override is not None:
        lam_ph = float(lam_ph_override)
    else:
        # Median score over the upper 30% of the available low-frequency modes
        tail_idx = max(0, int(0.7 * len(evals_low)))
        SV_tail = S_mat @ evecs_low[:, tail_idx:]
        scores = np.sum(SV_tail * SV_tail, axis=0) / np.maximum(evals_low[tail_idx:], 1e-12)
        lam_ph = float(np.median(scores))

    # Map |b_m> to coordinate space |v_m> = lam_m^{-1/2} M^{-1/2} S^T |b_m>
    # In the low-mode subspace, <v_m | e_alpha> = lam_m^{-1/2} lam_alpha^{-1/2} <b_m | S e_alpha>
    SV_low = S_mat @ evecs_low  # (N_b, M_low)
    mask = evals_low > 1e-12
    B_proj = (U_b.T @ SV_low[:, mask]) / np.sqrt(np.maximum(lams[:, None], 1e-30) * evals_low[None, mask])

    out_v = {}
    out_d = {}
    out_counts = {}
    idx_nz = np.where(mask)[0]
    for mult in lam_cuts:
        lc = mult * lam_ph
        M_Q = int(np.sum(lams > lc))
        wv = np.zeros(len(evals_low), dtype=float)
        wd = np.zeros(len(evals_low), dtype=float)
        if M_Q > 0:
            wv[idx_nz] = np.clip(np.sum(B_proj[:M_Q, :] ** 2, axis=0), 0.0, 1.0)
            D_coord = S_mat.T @ U_b[:, :M_Q]
            Q_d, _ = la.qr(D_coord, mode="economic")
            ov = Q_d.T @ evecs_low
            wd = np.clip(np.sum(ov * ov, axis=0), 0.0, 1.0)
        out_v[mult] = wv
        out_d[mult] = wd
        out_counts[mult] = M_Q
    return {"lams": lams, "lam_ph": lam_ph, "w_A_v": out_v, "w_A_d": out_d, "M_Q": out_counts}


def extract_phm_library(H_mat: sp.csr_matrix, pairs: np.ndarray, dim: int,
                        seeds: np.ndarray, maxiter: int = 80, dedup_overlap: float = 0.88):
    """Extract pseudoharmonic modes minimizing C_PHM(z) = kappa^2 / sum_<i,j> |z_ij|^4.

    Follows Eq. (4) of Richard, Kapteijns & Lerner (Phys. Rev. E 2023, arXiv:2303.12887).
    Each column of `seeds` (dN, n_seeds) is an initial dipole/localized guess.
    """
    dN = H_mat.shape[0]
    N = dN // dim
    pi_i = pairs[:, 0].astype(int)
    pi_j = pairs[:, 1].astype(int)

    def fun_grad(z_flat):
        nrm = float(np.linalg.norm(z_flat))
        if nrm < 1e-15:
            return 1e30, np.zeros_like(z_flat)
        z = z_flat / nrm
        Hz = H_mat @ z
        kappa = float(np.dot(z, Hz))
        Z = z.reshape(N, dim)
        dij = Z[pi_j] - Z[pi_i]  # (Nb, dim)
        r2 = np.sum(dij * dij, axis=1)  # (Nb,)
        denom = float(np.sum(r2 * r2))
        if denom < 1e-30:
            return 1e30, np.zeros_like(z_flat)
        val = (kappa * kappa) / denom
        # Gradient w.r.t. z:
        # d(kappa)/dz = 2 Hz
        # d(denom)/dz_k = sum_{b=(i,j)} 4 r2_b dij_b * (delta_{kj} - delta_{ki})
        g_pair = (4.0 * r2)[:, None] * dij  # (Nb, dim)
        g_denom = np.zeros((N, dim), dtype=float)
        np.add.at(g_denom, pi_j, g_pair)
        np.add.at(g_denom, pi_i, -g_pair)
        g_z = (4.0 * kappa * Hz) / denom - (kappa * kappa / (denom * denom)) * g_denom.reshape(-1)
        # Chain rule for unit normalization z = z_flat / nrm:
        g_flat = (g_z - np.dot(g_z, z) * z) / nrm
        return val, g_flat

    modes = []
    omegas = []
    costs = []
    for s_idx in range(seeds.shape[1]):
        z0 = remove_translations(seeds[:, s_idx].copy(), dim)
        nrm0 = np.linalg.norm(z0)
        if nrm0 < 1e-12:
            continue
        z0 /= nrm0
        res = opt.minimize(fun_grad, z0, jac=True, method="L-BFGS-B",
                           options={"maxiter": maxiter, "ftol": 1e-10, "gtol": 1e-7})
        z = remove_translations(res.x, dim)
        nz = np.linalg.norm(z)
        if nz < 1e-12:
            continue
        z /= nz
        # Deduplicate by absolute inner product
        dup = False
        for m in modes:
            if abs(float(np.dot(z, m))) > dedup_overlap:
                dup = True
                break
        if not dup:
            kappa = float(z @ (H_mat @ z))
            if kappa > 0:
                modes.append(z)
                omegas.append(math.sqrt(kappa))
                costs.append(float(res.fun))
    if not modes:
        return np.zeros((dN, 0)), np.zeros(0), np.zeros(0)
    P = np.column_stack(modes)
    order = np.argsort(omegas)
    return P[:, order], np.array(omegas)[order], np.array(costs)[order]


def phm_projection_weights(P_modes: np.ndarray, evecs: np.ndarray,
                           w_phm: np.ndarray = None, w_cut: float = None):
    """Project original harmonic eigenmodes onto orthonormalized PHM subspace.

    Uses symmetric Löwdin orthonormalization (via SVD) so basis ordering does not bias weights.
    """
    if w_cut is not None and w_phm is not None:
        keep = w_phm <= w_cut
        P = P_modes[:, keep]
    else:
        P = P_modes
    if P.shape[1] == 0:
        return np.zeros(evecs.shape[1], dtype=float), 0
    # SVD-based orthogonal basis of span(P)
    U, s, _ = la.svd(P, full_matrices=False)
    rank = int(np.sum(s > 1e-6 * s[0])) if len(s) > 0 else 0
    if rank == 0:
        return np.zeros(evecs.shape[1], dtype=float), 0
    Q = U[:, :rank]
    ov = Q.T @ evecs
    return np.clip(np.sum(ov * ov, axis=0), 0.0, 1.0), rank


def build_dipole_seeds(pos: np.ndarray, box: np.ndarray, pairs: np.ndarray,
                       H_mat: sp.csr_matrix, n_seeds: int, dim: int, seed_rng: int = 0,
                       evecs_soft: np.ndarray = None):
    """Generate localized seeds for PHM extraction:
      - Combine soft-particle dipole forces H^{-1} f_dipole (approximate via local CG / low modes)
        and high-displacement cores of soft harmonic modes (matching Richard et al. 2023).
    """
    N = pos.shape[0]
    dN = N * dim
    rng = np.random.default_rng(seed_rng)
    seeds = []
    # 1. Local pair dipole displacements on randomly chosen bonds (spread across box)
    if len(pairs) > 0:
        n_b = min(n_seeds // 2, len(pairs))
        b_idx = rng.choice(len(pairs), size=n_b, replace=False)
        for bi in b_idx:
            i, j = int(pairs[bi, 0]), int(pairs[bi, 1])
            dv = mic_disp(pos[j] - pos[i], box)
            nv = np.linalg.norm(dv)
            if nv < 1e-12:
                continue
            dhat = dv / nv
            v = np.zeros((N, dim), dtype=float)
            v[j] = dhat
            v[i] = -dhat
            seeds.append(v.reshape(-1))
    # 2. Localized core windows centered on high-|e_i|^2 particles of low eigenmodes (if given)
    if evecs_soft is not None and evecs_soft.shape[1] > 0:
        n_m = evecs_soft.shape[1]
        n_from_modes = n_seeds - len(seeds)
        for k in range(n_from_modes):
            m = k % n_m
            e = evecs_soft[:, m].reshape(N, dim)
            amp2 = np.sum(e * e, axis=1)
            # Pick particle near max amplitude (perturb over top few per mode)
            top = np.argsort(amp2)[::-1][:min(6, N)]
            ic = int(top[(k // n_m) % len(top)])
            dv = mic_disp(pos - pos[ic], box)
            r2 = np.sum(dv * dv, axis=1)
            win = np.exp(-r2 / (2.0 * 2.2 * 2.2))
            z = (e * win[:, None]).reshape(-1)
            seeds.append(z)
    while len(seeds) < n_seeds:
        ic = int(rng.integers(0, N))
        v = np.zeros((N, dim), dtype=float)
        g = rng.normal(size=dim)
        g /= np.linalg.norm(g)
        v[ic] = g
        seeds.append(v.reshape(-1))
    return np.column_stack(seeds[:n_seeds])


def kde_spectrum(omegas: np.ndarray, weights: np.ndarray, grid: np.ndarray,
                 sigma: float, norm: float = 1.0) -> np.ndarray:
    """Smooth weighted density sum_alpha weights[alpha] * G_sigma(grid - omegas[alpha]) / norm."""
    diff = grid[:, None] - omegas[None, :]
    kern = np.exp(-0.5 * (diff / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)
    return (kern @ weights) / norm
