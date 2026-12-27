#!/usr/bin/env python3
"""Parse harmonic wave-packet correlation files from glass2d and fit 2D nonlinear
dispersion omega_{T,L}(k) = c_{T,L} * k * (1 - alpha_{T,L} * k^2) and attenuation Gamma_{T,L}(k)."""
import glob
import numpy as np
from scipy.optimize import curve_fit


def load_disp_files(pattern):
    """Average C(t) across all configs matching glob pattern for each (kn, pol)."""
    files = sorted(glob.glob(pattern))
    acc = {}
    meta = {}
    for fp in files:
        with open(fp) as f:
            lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
        for i in range(0, len(lines), 2):
            parts = lines[i].split()
            kn = int(parts[1]); k = float(parts[2]); pol = int(parts[3])
            dt = float(parts[4]); stride = int(parts[5]); nrec = int(parts[6])
            vals = np.fromstring(lines[i + 1], sep=" ")
            if len(vals) != nrec:
                continue
            key = (kn, pol)
            if key not in acc:
                acc[key] = []
                meta[key] = (k, dt * stride, nrec)
            acc[key].append(vals)
    out = {}
    for key, arrs in acc.items():
        M = np.vstack(arrs)
        out[key] = (meta[key][0], meta[key][1], M.mean(axis=0), M.std(axis=0) / np.sqrt(len(arrs)), len(arrs))
    return out


def damped_cos(t, w, gam, A):
    return A * np.exp(-0.5 * gam * t) * np.cos(w * t)


def fit_dispersion(disp_data, k_fit_max=1.5):
    """Fit damped cosine to averaged C(t) for each (kn, pol); fallback to FFT peak if overdamped."""
    results = {0: [], 1: []}  # pol=0 (T), 1 (L)
    for (kn, pol), (k, dt_rec, C, C_se, nsamp) in sorted(disp_data.items()):
        t = np.arange(len(C)) * dt_rec
        # Hann-windowed FFT for initial guess of frequency
        win = np.hanning(len(C))
        spec = np.abs(np.fft.rfft(C * win))
        freqs = 2.0 * np.pi * np.fft.rfftfreq(len(C), d=dt_rec)
        # Skip DC bin 0
        pk_idx = int(np.argmax(spec[1:]) + 1)
        w0 = max(freqs[pk_idx], 1e-3)
        # Estimate damping from envelope of C(t)
        try:
            # Fit up to reasonable window where signal is alive
            popt, pcov = curve_fit(
                damped_cos, t, C, p0=[w0, 0.02, 1.0],
                bounds=([0.0, 0.0, 0.2], [np.pi / dt_rec, 20.0, 1.5]),
                maxfev=8000,
            )
            w, gam, A = popt
            w_se = float(np.sqrt(max(pcov[0, 0], 0.0)))
            gam_se = float(np.sqrt(max(pcov[1, 1], 0.0)))
            r2 = 1.0 - float(np.sum((C - damped_cos(t, *popt)) ** 2) / max(np.sum((C - C.mean()) ** 2), 1e-12))
        except Exception:
            w, gam, A, w_se, gam_se, r2 = w0, np.nan, 1.0, np.nan, np.nan, np.nan
        results[pol].append(dict(kn=kn, k=k, w=float(w), w_se=w_se, gam=float(gam), gam_se=gam_se, r2=r2, n=nsamp))

    fits = {}
    for pol in (0, 1):
        pts = [r for r in results[pol] if r["k"] <= k_fit_max and np.isfinite(r["w"]) and (np.isnan(r["r2"]) or r["r2"] > 0.5)]
        if len(pts) >= 4:
            ks = np.array([r["k"] for r in pts])
            ws = np.array([r["w"] for r in pts])
            # Fit w(k) = c*k - c*alpha*k^3 (where alpha = Upsilon * xi^2, Upsilon=1/96 in 2605.04986)
            X = np.column_stack([ks, -(ks ** 3)])
            coef, _, _, _ = np.linalg.lstsq(X, ws, rcond=None)
            c, ca = coef
            alpha = ca / max(c, 1e-12)
            xi = float(np.sqrt(max(alpha * 96.0, 0.0)))
            pred = X @ coef
            rmse = float(np.sqrt(np.mean((ws - pred) ** 2)))
            # Also fit linear c_lin*k to see nonlinear softening improvement
            c_lin = float(np.dot(ks, ws) / np.dot(ks, ks))
            rmse_lin = float(np.sqrt(np.mean((ws - c_lin * ks) ** 2)))
            # Fit quartic dispersion w(k) = c*k - c*a2*k^3 + c*a4*k^5? Keep track of k^3 + check k^4/Rayleigh!
            fits[pol] = dict(c=float(c), alpha=float(alpha), xi_96=xi, rmse=rmse, c_lin=c_lin, rmse_lin=rmse_lin, npts=len(pts))
        else:
            fits[pol] = None
    return results, fits


def inverse_dispersion_2d(omega_arr, c, a):
    """Monotone low-k branch of omega=c*k*(1-a*k**2), for either sign of a."""
    w = np.asarray(omega_arr, dtype=np.float64)
    if not np.isfinite(w).all() or np.any(w < 0) or not (c > 0):
        raise ValueError("Require finite nonnegative frequencies and positive speed")
    if a == 0:
        return w / c
    if a > 0:
        turn = 1 / np.sqrt(3*a)
        if np.any(w >= (2/3)*turn*c):
            raise ValueError("Frequency at or above acoustic turning point")
        hi = np.full_like(w, turn)
    else:
        hi = w / c
    lo = np.zeros_like(w)
    for _ in range(65):
        mid = (lo + hi) / 2
        less = c*mid*(1 - a*mid**2) < w
        lo = np.where(less, mid, lo)
        hi = np.where(less, hi, mid)
    return np.where(w == 0, 0., (lo + hi)/2)


def n_ph_nonlinear_2d(omega_arr, cT, aT, cL, aL, rho=1.0):
    """Continuum density per degree of freedom, on the low-k branches."""
    out = np.zeros_like(omega_arr, dtype=np.float64)
    for c, a in ((cT, aT), (cL, aL)):
        k = inverse_dispersion_2d(omega_arr, c, a)
        out += k / (4*np.pi*rho*c*(1 - 3*a*k**2))
    return out


def continuum_cdf_2d(omega_arr, cT, aT, cL, aL, rho=1.0):
    """Count k-space disks directly. No finite-grid integration error."""
    kT = inverse_dispersion_2d(omega_arr, cT, aT)
    kL = inverse_dispersion_2d(omega_arr, cL, aL)
    return (kT**2 + kL**2) / (8*np.pi*rho)


def fit_excess(w_grid, residual, w_lo, w_hi, floor=1.e-6):
    """Posted estimator. Log slope minus one using at least five selected points.

    Records the selection because sign changes and the residual floor matter.
    This is a descriptive estimator. Points of a cumulative are correlated.
    """
    w = np.asarray(w_grid)
    r = np.asarray(residual)
    in_band = (w >= w_lo) & (w <= w_hi)
    selected = in_band & (r > floor)
    n = int(selected.sum())
    beta = None
    if n >= 5:
        beta = float(np.polyfit(np.log(w[selected]), np.log(r[selected]), 1)[0] - 1)
    return dict(n_window=int(in_band.sum()), n_kept=n, n_nonpositive=int((in_band & (r <= 0)).sum()),
                first=float(w[selected].min()) if n else None, last=float(w[selected].max()) if n else None,
                kept_indices=np.flatnonzero(selected).tolist(), beta=beta)


def discrete_phonon_cdf_2d(omega_arr, L, N, cT, aT, cL, aL, nmax=40):
    """Exact discrete periodic-box acoustic cumulative DOS I_ph^disc(omega) = N_ph(<=omega)/(2N-2)
    on the integer wavevector grid (nx, ny) != (0,0) of a 2D square box of side L."""
    ns = np.arange(-nmax, nmax + 1)
    NX, NY = np.meshgrid(ns, ns, indexing="ij")
    K = (2.0 * np.pi / L) * np.hypot(NX.ravel(), NY.ravel())
    K = K[K > 0]
    ws = []
    for c, a in ((cT, aT), (cL, aL)):
        k_turn = 1.0 / np.sqrt(3.0 * a) if a > 0 else np.inf
        k_use = K[K < k_turn]
        ws.append(c * k_use * (1.0 - a * k_use * k_use))
    wall = np.sort(np.concatenate(ws))
    return np.searchsorted(wall, omega_arr, side="right") / float(2 * N - 2)


if __name__ == "__main__":
    import sys, json
    pat = sys.argv[1]
    kmax = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
    data = load_disp_files(pat)
    res, fits = fit_dispersion(data, k_fit_max=kmax)
    print(json.dumps({"fits": fits, "T": res[0][:12], "L": res[1][:12]}, indent=2))
