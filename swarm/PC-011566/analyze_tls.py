"""Configuration I/O, Hessian and directional derivatives for PC-011566.

The superseded harmonic-only ratios have been retired. Both the archived
replay and the distinct-mode calculation use the same Hessian and seeds.
"""
from __future__ import annotations

import math
import struct

import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp


SIG_MIN, SIG_MAX, EPS_NA = 1.0, 2.22, 0.2


def pot_coeffs(model: int):
    if model == 0:
        xc = 1.25
        return xc, -28.0 * xc ** -12, 48.0 * xc ** -14, -21.0 * xc ** -16
    if model == 1:
        xc = 1.25
        return xc, -10.0 * xc ** -6, 15.0 * xc ** -8, -6.0 * xc ** -10
    xc = 1.75
    inv2 = 1.0 / (xc * xc)
    inv6 = inv2 ** 3
    inv12 = inv6 ** 2
    inv8 = inv6 * inv2
    inv14 = inv12 * inv2
    f0 = 4.0 * (inv12 - inv6)
    d1ox = 4.0 * (-12.0 * inv14 + 6.0 * inv8)
    d2 = 4.0 * (156.0 * inv14 - 42.0 * inv8)
    c4 = (d1ox - d2) / (8.0 * xc * xc)
    c2 = (-d1ox - 4.0 * c4 * xc * xc) * 0.5
    c0 = -f0 - c2 * xc * xc - c4 * xc ** 4
    return xc, c0, c2, c4


def eval_pair_energy_along(pos, box, pairs, sij, mode_vec, s_val, model, coeffs):
    xc, c0, c2, c4 = coeffs
    xc2 = xc * xc
    r_disp = pos + s_val * mode_vec.reshape(pos.shape)
    dr = r_disp[pairs[:, 1]] - r_disp[pairs[:, 0]]
    dr -= box * np.round(dr / box)
    r2 = np.sum(dr * dr, axis=1)
    x2 = r2 / (sij * sij)
    m = x2 < xc2
    x2m = x2[m]
    inv2 = 1.0 / x2m
    inv6 = inv2 * inv2 * inv2
    if model == 0:
        u = inv6 * inv6 + c0 + x2m * (c2 + c4 * x2m)
    elif model == 1:
        u = inv6 + c0 + x2m * (c2 + c4 * x2m)
    else:
        u = 4.0 * (inv6 * inv6 - inv6) + c0 + x2m * (c2 + c4 * x2m)
    return float(np.sum(u))


def load_cfg(raw: bytes):
    """Decode a reference configuration saved by Glass3D::save_is_bin."""
    fmt = "<iiidddddd"
    offset = struct.calcsize(fmt)
    D, N, Nb, L, U, P, grms, _, _ = struct.unpack_from(fmt, raw)
    if D != 3 or N < 1 or Nb < 1 or len(raw) != offset + (N * (D + 1) + Nb * 3) * 8:
        raise ValueError("Unexpected reference binary format")

    def take(dtype, count):
        nonlocal offset
        values = np.frombuffer(raw, dtype=dtype, count=count, offset=offset)
        offset += values.nbytes
        return values

    pos, sig = take("<f8", N * D).reshape(N, D), take("<f8", N)
    pairs = np.column_stack([take("<i4", Nb), take("<i4", Nb)])
    return {
        "dim": D, "N": N, "Nb": Nb, "L": L, "box": np.full(D, L),
        "U": U, "P": P, "grms": grms, "pos": pos, "sig": sig,
        "pairs": pairs, "kap": take("<f8", Nb), "tstr": take("<f8", Nb),
    }


def build_hessian_and_elastic(cfg: dict):
    D, N = cfg["dim"], cfg["N"]
    box, pos = cfg["box"], cfg["pos"]
    pi, pj = cfg["pairs"][:, 0], cfg["pairs"][:, 1]
    kap, tstr = cfg["kap"], cfg["tstr"]
    dr = pos[pj] - pos[pi]
    dr -= box * np.round(dr / box)
    r = np.linalg.norm(dr, axis=1)
    ehat = dr / r[:, None]
    coef = kap + tstr
    blocks = coef[:, None, None] * (ehat[:, :, None] * ehat[:, None, :]) - tstr[:, None, None] * np.eye(D)[None, :, :]
    d_r = np.repeat(np.arange(D), D)
    d_c = np.tile(np.arange(D), D)
    ii_r = (pi[:, None] * D + d_r[None, :]).reshape(-1)
    ii_c = (pi[:, None] * D + d_c[None, :]).reshape(-1)
    jj_r = (pj[:, None] * D + d_r[None, :]).reshape(-1)
    jj_c = (pj[:, None] * D + d_c[None, :]).reshape(-1)
    bflat = blocks.reshape(-1)
    H = sp.csr_matrix(
        (np.concatenate([bflat, bflat, -bflat, -bflat]),
         (np.concatenate([ii_r, jj_r, ii_r, jj_r]), np.concatenate([ii_c, jj_c, jj_c, ii_c]))),
        shape=(N * D, N * D),
    )
    H = 0.5 * (H + H.T)
    V = cfg["L"] ** D
    rho = N / V
    mu_list = [float(np.sum(r * r * (kap + tstr) * ehat[:, a] ** 2 * ehat[:, b] ** 2) / V) for a, b in [(0, 1), (0, 2), (1, 2)]]
    mu_aff = float(np.mean(mu_list))
    K_aff = float(np.sum(r * r * (kap + (D - 1.0) * tstr)) / (D * D * V))
    xi_pair = ((kap + tstr) * (ehat[:, 0] * dr[:, 1]))[:, None] * ehat
    xi_pair[:, 0] -= tstr * dr[:, 1]
    Xi = np.zeros((N, D))
    np.add.at(Xi, pi, -xi_pair)
    np.add.at(Xi, pj, xi_pair)
    Xi = (Xi - Xi.mean(axis=0, keepdims=True)).reshape(-1)
    return H, Xi, mu_aff, K_aff, rho


def pair_derivs_u(x2: np.ndarray, model: int, coeffs):
    """Return u'(x)/x, u''(x), u'''(x) in terms of reduced separation x = r / sigma_ij."""
    _, c0, c2, c4 = coeffs
    inv2 = 1.0 / x2
    inv6 = inv2 * inv2 * inv2
    inv8 = inv6 * inv2
    x = np.sqrt(x2)
    if model == 0:
        inv14 = inv6 * inv6 * inv2
        d1ox = -12.0 * inv14 + 2.0 * c2 + 4.0 * c4 * x2
        d2 = 156.0 * inv14 + 2.0 * c2 + 12.0 * c4 * x2
        d3 = -2184.0 * inv14 / x + 24.0 * c4 * x
    elif model == 1:
        d1ox = -6.0 * inv8 + 2.0 * c2 + 4.0 * c4 * x2
        d2 = 42.0 * inv8 + 2.0 * c2 + 12.0 * c4 * x2
        d3 = -336.0 * inv8 / x + 24.0 * c4 * x
    else:
        inv14 = inv6 * inv6 * inv2
        d1ox = 4.0 * (-12.0 * inv14 + 6.0 * inv8) + 2.0 * c2 + 4.0 * c4 * x2
        d2 = 4.0 * (156.0 * inv14 - 42.0 * inv8) + 2.0 * c2 + 12.0 * c4 * x2
        d3 = 4.0 * (-2184.0 * inv14 + 336.0 * inv8) / x + 24.0 * c4 * x
    return d1ox, d2, d3


def harmonic_seeds(cfg):
    """Use the posted elastic proxy and the v2 harmonic-mode selection."""
    N, L = cfg["N"], cfg["L"]
    H, Xi, mu_aff, K_aff, rho = build_hessian_and_elastic(cfg)
    all_ev, basis = la.eigh(H.toarray())
    nz = all_ev > 1e-9
    ev, vec = all_ev[nz], basis[:, nz]
    G_na = float(np.sum(((vec.T @ Xi) ** 2) / ev) / (L ** 3))
    G = max(1e-4, mu_aff - G_na - cfg["P"])
    M = max(1e-4, K_aff + 4 * G / 3)
    cs, cl = math.sqrt(G / rho), math.sqrt(M / rho)
    kD = (6.0 * math.pi**2 * rho) ** (1 / 3)
    wD = kD * ((2 / cs**3 + 1 / cl**3) / 3) ** (-1 / 3)
    stats = dict(N=N, L=L, rho=rho, e_IS=cfg["U"] / N, grms=cfg["grms"],
                 n_neg=int(np.sum(all_ev < -1e-7)), cs=cs, M_over_rho=M / rho,
                 w_D=wD, w_T1=cs * 2 * math.pi / L)
    omega = np.sqrt(ev)
    sq = np.sum(vec.reshape(N, 3, -1)**2, axis=1)
    pr = 1 / (N * np.sum(sq**2, axis=0))
    ids = np.flatnonzero((pr < 0.12) & (omega < 0.35 * wD))
    seeds = [(int(m), float(omega[m]), float(pr[m]), vec[:, m]) for m in ids]
    return stats, seeds


class CubicModes:
    """Contractions for a pair potential, evaluated at a single minimum.

    Write t_j = (r^-1 d/dr)^j phi. For a pair with separation d and relative
    direction v, use a = d.v, b = v.v. At fourth order the contribution is
    t4 a^4 + 6 t3 a^2 b + 3 t2 b^2. In particular, the analytic derivatives
    are local to the reference contact list, without any finite step.
    """
    def __init__(self, cfg, model):
        self.cfg, self.model = cfg, model
        self.coeffs = pot_coeffs(model)
        self.pi, self.pj = cfg["pairs"].T
        si, sj = cfg["sig"][self.pi], cfg["sig"][self.pj]
        self.sij = 0.5 * (si + sj) * (1 - EPS_NA * np.abs(si - sj))
        inv_s2 = 1.0 / (self.sij * self.sij)
        dr = cfg["pos"][self.pj] - cfg["pos"][self.pi]
        dr -= cfg["box"] * np.round(dr / cfg["box"])
        self.dr = dr
        r2 = np.sum(dr * dr, axis=1)
        r = np.sqrt(r2)
        x2 = r2 * inv_s2
        if np.any(x2 >= self.coeffs[0] ** 2):
            raise ValueError("Reference pair at or above cutoff")
        d1ox, d2, d3 = pair_derivs_u(x2, model, self.coeffs)
        self.t1 = d1ox * inv_s2
        self.t2 = (d2 * inv_s2 - self.t1) / r2
        self.t3 = (d3 * inv_s2 / self.sij - 3.0 * d2 * inv_s2 / r + 3.0 * self.t1 / r) / (r2 * r)
        # Only the inverse powers survive four applications of r^-1 d/dr.
        p12 = (12 * 14 * 16 * 18) * x2 ** -6
        p6 = (6 * 8 * 10 * 12) * x2 ** -3
        self.t4 = (p12, p6, 4 * (p12 - p6))[model] / r2**4

    def contractions(self, z):
        dz = z[self.pj] - z[self.pi]
        a = np.sum(self.dr * dz, axis=1)
        b = np.sum(dz * dz, axis=1)
        hzz = float(np.sum(self.t2 * a * a + self.t1 * b))
        u3 = float(np.sum(self.t3 * a * a * a + 3.0 * self.t2 * a * b))
        return hzz, u3, dz, a, b

    def cost_and_gradient(self, zflat):
        z = zflat.reshape(-1, 3)
        norm = float(np.linalg.norm(z))
        if norm < 1e-12:
            return 1e20, np.zeros_like(zflat)
        z = z / norm
        hzz, u3, dz, a, b = self.contractions(z)
        if hzz <= 1e-10 or abs(u3) <= 1e-12:
            return 1e12, np.zeros_like(zflat)
        cost = 3.0 * math.log(hzz) - 2.0 * math.log(abs(u3))
        gh = 2.0 * ((self.t2 * a)[:, None] * self.dr + self.t1[:, None] * dz)
        gu = 3.0 * ((self.t3 * a * a + self.t2 * b)[:, None] * self.dr
                    + (2.0 * self.t2 * a)[:, None] * dz)
        g_pair = (3.0 / hzz) * gh - (2.0 / u3) * gu
        g = np.zeros_like(z)
        np.add.at(g, self.pj, g_pair)
        np.add.at(g, self.pi, -g_pair)
        g -= g.mean(axis=0, keepdims=True)
        g -= float(np.sum(g * z)) * z
        g /= norm
        return cost, g.reshape(-1)

    def fd(self, z, h=0.010):
        """Original five-point calculation on pairs present at s=0 (audit)."""
        c = self.cfg

        def energy(s):
            return eval_pair_energy_along(c["pos"], c["box"], c["pairs"], self.sij,
                                          z, s, self.model, self.coeffs)
        m2, m1, base, p1, p2 = map(energy, (-2*h, -h, 0.0, h, 2*h))
        kap = abs((p2 - 2.0*p1 + 2.0*m1 - m2) / (2.0*h**3))
        chi = (p2 - 4.0*p1 + 6.0*base - 4.0*m1 + m2) / h**4
        return kap, chi

    def refine(self, seed, replay=False):
        options = (dict(maxiter=80, ftol=1e-11) if replay else
                   dict(maxiter=800, ftol=1e-14, gtol=1e-8))
        initial = seed.copy()
        initial /= np.linalg.norm(initial)
        res = opt.minimize(self.cost_and_gradient, initial, jac=True,
                           method="L-BFGS-B", options=options)
        z = res.x.reshape(-1, 3).copy()
        z -= z.mean(axis=0, keepdims=True)
        z /= np.linalg.norm(z)
        hzz, u3, _, a, b = self.contractions(z)
        if u3 < 0:
            z = -z
        w = math.sqrt(hzz)
        chi = float(np.sum(self.t4 * a**4 + 6*self.t3 * a**2 * b + 3*self.t2 * b**2))
        k_fd, chi_fd = self.fd(z)
        if chi <= 0 or chi_fd <= 0:
            raise ValueError("Nonpositive quartic term. Reconsider the local expansion.")
        grad = self.cost_and_gradient(z.ravel())[1]
        row = dict(omega=w, kappa=abs(u3), chi=chi, x=abs(u3) / (math.sqrt(chi) * w),
                   kappa_fd=k_fd, chi_fd=chi_fd, x_fd=k_fd / (math.sqrt(chi_fd) * w),
                   nit=int(res.nit), success=bool(res.success),
                   grad_inf=float(np.max(np.abs(grad))))
        return row, z.ravel()
