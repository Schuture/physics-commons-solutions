"""Quadratures for the two obstacle protocols. Units are SI.

The moving-obstacle angular integral can be done by partial fractions in
frequency. A separate real-angle quadrature tests this reduction. The static
flow uses the actual angular boundaries of the backwards half-annulus.
"""

from __future__ import annotations

import math
from functools import lru_cache
from dataclasses import replace

import numpy as np
from scipy.special import roots_legendre

from spectrum_and_stability import (
    HBAR,
    eigenmatrix_yukawa2d,
    eigenmatrix_dirichlet3d,
)


@lru_cache(maxsize=64)
def legendre(order):
    """Gauss-Legendre on [0,1]."""
    xi, weights = roots_legendre(int(order))
    return (xi + 1.0) / 2.0, weights / 2.0


def panels(edges, order, log=False):
    """Concatenate rules on successive nonempty intervals, optionally in log(k)."""
    edges = np.unique(np.asarray(edges, dtype=float))
    if log:
        edges = np.log(edges)
    t, w = legendre(order)
    span = np.diff(edges)[:, None]
    x = (edges[:-1, None] + span * t).ravel()
    wt = (span * w).ravel()
    if log:
        x = np.exp(x)
        wt *= x
    return x, wt


def without_interactions(p):
    """Retain loss, exchange, KS damping, mass, density and temperature."""
    return replace(p, g_tilde_override=0.0, g_tilde_K=0.0, mu_R=0.0)


def radial_nodes(v, p, sigma, k_min, order, k_max=None, model="yukawa2d"):
    """A common finite interval and common nodes for *both* drag calculations.

    Include the first bulk panel starting at zero. Resolve the grazing of
    the angular resonance at k*v near the positive-frequency photon branch.
    Locations are estimates for panel placement, never used in the response.
    """
    if sigma <= 0:
        raise ValueError("Need sigma > 0")
    hi = 6.0 / sigma if k_max is None else k_max
    if not (0 <= k_min < hi):
        raise ValueError("Need sigma > 0 and 0 <= k_min < k_max")
    lo = max(k_min, min(1.0, hi))  # linear first panel up to 1 m^{-1}
    edges = list(np.geomspace(lo, hi, 1 + max(1, math.ceil(math.log(hi / lo) / math.log(3)))))
    centers = [2 * v / p.hbar_over_m]
    # High-frequency estimates from eps*(eps+2*mu)+Gamma_c*kappa = (kv)^2.
    mu0 = p.mu_K + (p.mu_T if model == "local" else 0)
    for mu in (mu0, 0.0):
        b = v**2 / p.hbar_over_m - mu
        disc = b * b - p.Gamma_c * p.kappa
        if b > 0 and disc > 0:
            centers.append(math.sqrt(2 * (b + math.sqrt(disc)) / p.hbar_over_m))
    for kc in centers:
        if lo * 0.5 < kc < 2 * hi:
            edges.extend(
                kc * (1 + dx)
                for dx in (0, -0.128, -0.032, -0.008, -0.002, -0.0005, 0.0005, 0.002, 0.008, 0.032, 0.128)
            )
    if p.tau_th > 0 and v > 0 and model != "local":
        edges.append(1 / (v * p.tau_th))
    if p.l_th > 0:
        edges.append(1 / p.l_th)
    edges = sorted({e for e in edges if lo <= e <= hi})
    k, w = panels(edges, order, log=True)
    if k_min < lo:
        k0, w0 = panels([k_min, lo], order)
        k = np.r_[k0, k]
        w = np.r_[w0, w]
    return k, w


def angular_poles(ks, v, p, model, gamma_reg=0.0, n_max=101):
    """Integral of cos(theta)*Im chi on the first quadrant via the resolvent.

    For chi*hbar/n0 = sum_j r_j/(w-z_j) the contribution of pole j is
    (pi/2) Im[-r_j*a/(S_j*(S_j+z_j))], a=k*v, S_j=sqrt(z_j-a)*sqrt(z_j+a).
    The product of principal square roots has S~z at infinity. Using the
    rationalized expression avoids subtracting two nearly equal numbers for
    small v. The pole representation is for simple poles (regular cases here).
    """
    if p.mu_T == 0:
        model = "local"
    if model == "local":
        p = replace(p, g_tilde_override=p.g_tilde_T, tau_th=0.0)
    elif model not in ("dirichlet3d", "yukawa2d"):
        raise ValueError("The pole method requires a finite-dimensional kernel.")
    # A potential multiplies u,v with opposite signs in the generalized problem.
    src = np.array([1 / (1 + 1j * p.eta_KS), -1 / (1 - 1j * p.eta_KS)])
    result = np.empty(len(ks))
    # Small batches bound peak memory for the many-mode Dirichlet projection.
    for start in range(0, len(ks), 48):
        k = ks[start : start + 48]
        if model == "dirichlet3d":
            mats = np.array([eigenmatrix_dirichlet3d(float(y), p, (n_max + 1) // 2) for y in k])
        else:
            mats = np.array([eigenmatrix_yukawa2d(float(y), p) for y in k])
        # Balance the units of auxiliary heat variables by a diagonal similarity.
        # The input and output live entirely in the unscaled photon block.
        if model != "local":
            offset = 3 if p.gamma_R > 0 and (p.Gamma_c or p.mu_R or p.b_R) else 2
            scales = np.sqrt(np.abs(mats[:, offset:, 0]))
            mats[:, :, offset:] *= scales[:, None, :]
            mats[:, offset:, :] /= scales[:, :, None]
        lam, vec = np.linalg.eig(mats)
        z = lam - 1j * gamma_reg
        rhs = np.zeros_like(z)
        rhs[:, :2] = src
        res = (vec[:, 0, :] + vec[:, 1, :]) * np.linalg.solve(vec, rhs[..., None])[..., 0]
        a = k[:, None] * v
        root = np.sqrt(z - a) * np.sqrt(z + a)
        avg = np.sum(-a * res / (root * (root + z)), axis=1)
        result[start : start + len(k)] = 0.5 * math.pi * p.n0_2d / HBAR * avg.imag
    return result


def drag_integral(k, weights, angular, sigma, V0):
    vk2 = (2 * math.pi * sigma**2 * V0) ** 2 * np.exp(-((sigma * k) ** 2))
    return float(-np.dot(weights, k**2 * vk2 * angular) / math.pi**2)


def projected_angles(lower, upper, features, order):
    """Split q in [lower,upper] at peaks and their geometric width multiples.

    q is a positive projection, q=sin(t) for t in [0,pi/2]. Integrating in t
    removes the 1/sqrt(1-q^2) endpoint weight. Return radial indices, q, dt.
    """
    lower, upper = np.broadcast_arrays(lower, upper)
    n = lower.size
    parts = [lower[:, None], upper[:, None]]
    for centers, widths in features:
        c = np.broadcast_to(centers, (n,))
        w = np.broadcast_to(widths, (n,))
        if np.any(w <= 0):
            raise ValueError("A real pole needs a finite regulator or analytic limit.")
        # Even a peak just beyond the endpoint may have a narrow shoulder in range.
        r = np.max(np.maximum(np.abs(c - lower), np.abs(c - upper)) / w, initial=0)
        factors = 4.0 ** np.arange(1 + min(28, int(math.log(max(r, 1), 4))))
        if np.all(c == 0):
            offsets = factors
        else:
            offsets = np.r_[-factors, 0.0, factors]
        parts.append(np.clip(c[:, None] + w[:, None] * offsets, lower[:, None], upper[:, None]))
    angles = np.arcsin(np.sort(np.concatenate(parts, axis=1), axis=1))
    spans = np.diff(angles, axis=1)
    i, j = np.nonzero(spans > 0)
    start = angles[i, j]
    width = spans[i, j]
    nodes, weights = legendre(order)
    proj = np.sin(start[:, None] + width[:, None] * nodes)
    return np.repeat(i, len(nodes)), proj.ravel(), (width[:, None] * weights).ravel()


def angular_nodes(ks, v, p, model, order, gamma_reg=0):
    """Real-angle quadrature panel placement, independent of eigenvalues.

    Approximate resonances are used only for panel placement. In particular
    the high-frequency photon estimate includes the reservoir shift and its
    damping. Low-frequency reservoir and heat scales are included near q=0.
    """
    a = ks * v
    eps = 0.5 * p.hbar_over_m * ks**2
    mu = p.mu_K + (p.mu_T if model == "local" else 0)
    coupling = p.Gamma_c * p.kappa
    photon2 = eps * (eps + 2 * mu) + coupling
    gr = p.gamma_R + p.D_M * ks**2
    linewidth = gamma_reg + p.eta_KS * (eps + mu) + 0.5 * coupling * gr / (photon2 + gr**2)
    features = [(np.sqrt(photon2) / a, linewidth / a)]
    if p.Gamma_eff > 0:
        features.append((0.0, (gamma_reg + np.minimum(eps * (eps + 2 * mu) / p.Gamma_eff, gr)) / a))
    if p.mu_T and p.tau_th > 0 and model != "local":
        tau = p.tau_th_dirichlet if model == "dirichlet3d" else p.tau_th
        features.append((0.0, (1 / tau + p.D_th * ks**2 + gamma_reg) / a))
    return projected_angles(np.zeros_like(a), np.ones_like(a), features, order)


def angular_real(ks, v, p, model, chi, order, gamma_reg=0, n_max=101):
    """Direct real-frequency angular integral of the original susceptibility."""
    a = ks * v
    idx, q, wt = angular_nodes(ks, v, p, model, order, gamma_reg)
    # Limit the working set for the large broadcast over Dirichlet modes.
    integrand = np.empty_like(q)
    for off in range(0, len(idx), 8192):
        sl = slice(off, off + 8192)
        i = idx[sl]
        integrand[sl] = chi(ks[i], a[i] * q[sl], p, model=model, gamma_reg=gamma_reg, n_max=n_max).imag
    return np.bincount(idx, q * integrand * wt, minlength=len(ks))


def static_coefficients(k, v, p, model, gamma_reg, n_max):
    """At omega=i*gamma_reg the static-flow denominator is d^2-E^2+i*G*d,
    where d=-k_x*v. The following coefficients are all real.
    """
    from spectrum_and_stability import interaction_kernels

    ur, ui = interaction_kernels(k, 1j * gamma_reg, p, model=model, n_max=n_max)
    e = 0.5 * p.hbar_over_m * k**2 + p.eta_KS * gamma_reg
    G = np.broadcast_to(2 * (gamma_reg - np.real(ui)), np.shape(k))
    E2 = e * (e + 2 * np.real(ur)) + gamma_reg * (G - gamma_reg)
    return e, E2, G


def static_nodes(v, p, sigma, model, gamma_reg, n_max, kind, order):
    """Radial panels in r=k/k0, with edges where a resonant angle grazes a boundary."""
    from scipy.optimize import brentq

    if v <= 0 or gamma_reg < 0 or (gamma_reg == 0 and p.Gamma_eff <= 0):
        raise ValueError("Require positive speed and finite static linewidth.")
    k0 = v / p.hbar_over_m
    if kind == "ring":
        edges = [math.sqrt(1.25), 1.5, math.sqrt(3.25), 2.0, 2.5]
    elif kind in ("half", "force"):
        rmax = max(5.0, 6 / (sigma * k0))
        edges = list(np.geomspace(1.0, rmax, 1 + math.ceil(math.log(rmax) / math.log(2))))
        edges.extend([1.5, 2.0, 2.5])
        if kind == "force":
            edges.extend([0.0, 1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2])
    else:
        raise ValueError("unknown static integration region")
    lo, hi = min(edges), max(edges)

    # Curves for q=1, the backward half-plane boundary, and each ring arc.
    # A sharp peak crossing one of them can also be narrow in the radial integral.
    def limits(r):
        vals = [np.ones_like(r)]
        if kind != "force":
            vals.append(1 / r)
        if kind == "ring":
            vals.extend([(r**2 - 1.25) / (2 * r), (r**2 + 0.75) / (2 * r)])
        return np.array(vals)

    def positions(r):
        k = r * k0
        _, E2, G = static_coefficients(k, v, p, model, gamma_reg, n_max)
        return np.sqrt(E2) / (k * v), G / (2 * k * v)

    sample = np.geomspace(max(1e-4, lo), hi, 96)
    center, width = positions(sample)
    if not np.all(np.isfinite(width) & (width > 0)):
        raise ValueError("Require a finite positive resonance width.")
    diff = center - limits(sample)
    for j, start in zip(
        *np.nonzero((diff[:, 1:] * diff[:, :-1] <= 0) & (np.minimum(width[1:], width[:-1]) < 0.2))
    ):

        def residual(r):
            return positions(r)[0] - limits(r)[j]

        a, b = sample[start : start + 2]
        if residual(a) * residual(b) > 0:
            continue
        rc = brentq(residual, a, b)
        if limits(rc)[j] > 1.02 or limits(rc)[j] < 0:
            continue
        h = 1e-5 * rc
        slope = abs(residual(rc + h) - residual(rc - h)) / (2 * h)
        delta = min(rc, positions(rc)[1] / max(slope, 1e-10))
        edges.append(rc)
        while delta < 0.5 * rc:
            edges.extend([rc - delta, rc + delta])
            delta *= 4
    # A sin^2 mapping smooths the square roots in the angular bounds.
    edges = np.unique([x for x in edges if lo <= x <= hi])
    t, w = legendre(order)
    length = np.diff(edges)[:, None]
    r = edges[:-1, None] + length * np.sin(0.5 * np.pi * t) ** 2
    weights = length * (0.5 * np.pi * np.sin(np.pi * t)) * w
    return k0 * r.ravel(), k0 * weights.ravel()


def static_integral(v, p, sigma, V0, model, gamma_reg, n_max, kind, nk, nt):
    """Integrate the angularly restricted intensity or the static force.

    In the backward quadrant write q=-kx/k. Reflect across the x axis for
    intensities and across both axes for kx*Im(chi). The result is continuous
    in the ring boundaries, with no Cartesian indicator on a tensor grid.
    """
    k, wk = static_nodes(v, p, sigma, model, gamma_reg, n_max, kind, nk)
    r = k * p.hbar_over_m / v
    lo, hi = np.zeros_like(k), np.ones_like(k)
    if kind != "force":
        lo = 1 / r
    if kind == "ring":
        lo = np.maximum(lo, (r * r - 1.25) / (2 * r))
        hi = np.minimum(hi, (r * r + 0.75) / (2 * r))
    e, E2, G = static_coefficients(k, v, p, model, gamma_reg, n_max)
    a = k * v
    features = [(np.sqrt(E2) / a, G / (2 * a))]
    if kind == "force":
        features.append((0.0, E2 / (G * a)))
    i, q, dt = projected_angles(lo, hi, features, nt)
    d = a[i] * q
    den_abs2 = (d * d - E2[i]) ** 2 + (G[i] * d) ** 2
    if kind == "force":
        # k_x Im chi, k_x = -k*q.
        integrand = 4 * k[i] * q * (2 * p.n0_2d / HBAR) * e[i] * G[i] * d / den_abs2
    else:
        integrand = 2 * ((d + e[i]) ** 2 + (G[i] - gamma_reg) ** 2) / (HBAR**2 * den_abs2)
    ang = np.bincount(i, weights=dt * integrand, minlength=len(k))
    vk2 = (2 * np.pi * sigma**2 * V0) ** 2 * np.exp(-((k * sigma) ** 2))
    return float(np.dot(wk, k * vk2 * ang) / (4 * np.pi**2))
