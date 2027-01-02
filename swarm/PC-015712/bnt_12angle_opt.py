#!/usr/bin/env python3
"""Global 12-angle optimization of restricted equal-angle (2*pi/m) continuum
m-arm grain boundary scars on S^2.

Note: This script optimizes the restricted 12-orientation equal-angle family
(rigidly rotating identical 2*pi/m stars at each of the 12 icosahedral vertices,
plus uniform bent m=2 and crystallographic 72/144/144 m=3 comparisons).
For the unconstrained 12*m-angle optimization of all individual arm angles and
the primary preferred-m crossovers, see bnt_free_arms_opt.py and
bnt_free_arms_opt.json.

Standalone script (zero external cache dependencies): runs directly from the
submission directory and writes bnt_12angle_opt.json alongside this file.

Method:
- Exact analytical energy E(alpha_0, ..., alpha_11) / (Y R^2) and exact
  analytical gradient using chi'(u) = ln(u) / (1 - u).
- Exact 3-class icosahedral pair decomposition (30 NN, 30 NNN, 6 antipodal
  pairs) with a 2D Fourier surrogate for fast global multi-start BFGS
  exploration (canonical uniform, T_h mirror-plane, discrete 36-deg/18-deg
  grid, and random starts), followed by exact full-quadrature BFGS polishing
  (gtol=1e-11) at n_quad=16 and quadrature checks at n_quad=24, 32.
- Computes:
  1. Global 12-angle ground states for equal-angle m = 1..8, 10 (energies,
     optimal angles, canonical arm angles mod 72 deg, 3D point-group
     symmetry within I_h, and relative inter-vertex geometry).
  2. Exact m=5 chiral I-symmetry profile, continuous alpha*, and unlocked
     12-angle bifurcation sweep across arm length theta_end in [10, theta_c].
  3. Shape comparisons with all 12 angles globally optimized: m=2 straight
     (180 deg) vs bent (144, 129.9 [T_h optimum], 120 deg) plus opening-angle
     and arm-length sweeps; m=3 symmetric (120/120/120) vs crystallographic
     (72/144/144).
  4. Exact lower-envelope preferred arm-number crossovers R_c/a and N_c
     (1->2->3->4->5, plus high-m lower envelope 5->7->8->10 showing m=6 is
     bypassed, pairwise 5->6, and bent-m=2 crossover shifts).
  5. Discrete BNT optimization at N = 642, 912, 972, 1382, 2502, 4352, 5792,
     9912 using the converged 12-angle optimal orientations.
"""
import json, math, os, sys, time
from collections import Counter
import numpy as np
from scipy.optimize import minimize, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from bnt_12vertex_arms import ico_frames, sphere_point, bnt_energy_over_YR2
from discrete_bnt_arms import chi_vec

THETA_C = math.acos(5.0 / 6.0)
ND_COEF = (math.pi / 3.0) * (math.sqrt(11.0) - 5.0 * THETA_C)
C_RS_12 = 12.0 * ND_COEF / (8.0 * math.pi)
C0_BNT = 0.0263667109


def chi_prime_vec(u):
    """Exact derivative chi'(u) = ln(u) / (1 - u) for u in (0, 1]."""
    out = np.empty_like(u)
    m0 = u <= 1e-30
    m1 = np.abs(1.0 - u) < 1e-8
    mid = (~m0) & (~m1)
    out[m0] = 0.0
    if np.any(m1):
        d = 1.0 - u[m1]
        out[m1] = -1.0 - 0.5 * d - (d * d) / 3.0 - (d * d * d) / 4.0
    if np.any(mid):
        um = u[mid]
        out[mid] = np.log(um) / (1.0 - um)
    return out


def build_vertex_arm_pts(vi, e1i, e2i, arm_phis_rad, alpha, xs, ws):
    """Return (m*nq, 3) points and (m*nq,) charges for one vertex."""
    m = len(arm_phis_rad)
    nq = len(xs)
    pts = np.empty((m * nq, 3))
    qs = np.empty(m * nq)
    st = np.sqrt(np.maximum(0.0, 1.0 - xs * xs))
    idx = 0
    for j in range(m):
        phi = arm_phis_rad[j] + alpha
        dir_v = math.cos(phi) * e1i + math.sin(phi) * e2i
        pts[idx:idx + nq] = xs[:, None] * vi[None, :] + st[:, None] * dir_v[None, :]
        qs[idx:idx + nq] = (6.0 / m) * ws
        idx += nq
    return pts, qs


def get_Th_mirror_vtx_angles(verts, e1s, e2s):
    """Angles in each vertex frame pointing along the in-plane NN edge of one
    canonical T_h subgroup of I_h (3 orthogonal icosahedral edge-midpoint axes)."""
    dots = verts @ verts.T
    edges = []
    for i in range(12):
        for j in range(i + 1, 12):
            if dots[i, j] > 0.2:
                mid = verts[i] + verts[j]
                mid /= np.linalg.norm(mid)
                if all(abs(float(mid @ e)) < 0.999 for e in edges):
                    edges.append(mid)
    triple = None
    for a in range(len(edges)):
        for b in range(a + 1, len(edges)):
            if abs(float(edges[a] @ edges[b])) < 1e-6:
                for c in range(b + 1, len(edges)):
                    if abs(float(edges[a] @ edges[c])) < 1e-6 and abs(float(edges[b] @ edges[c])) < 1e-6:
                        triple = (edges[a], edges[b], edges[c])
                        break
            if triple:
                break
        if triple:
            break
    th_vtx = np.zeros(12)
    for i in range(12):
        vi = verts[i]
        n_ax = [ax for ax in triple if abs(float(ax @ vi)) < 1e-6][0]
        nns = np.argsort(-dots[i])[1:6]
        nn_in_plane = [j for j in nns if abs(float(n_ax @ verts[j])) < 1e-6]
        vj = verts[nn_in_plane[0]]
        t_vtx = vj - float(vj @ vi) * vi
        t_vtx /= np.linalg.norm(t_vtx)
        th_vtx[i] = math.atan2(float(t_vtx @ e2s[i]), float(t_vtx @ e1s[i]))
    return th_vtx


def build_Ih(verts):
    """Build all 60 proper rotations I and 120 elements of I_h."""
    def rot_axis(axis, ang):
        u = axis / np.linalg.norm(axis)
        c, s = math.cos(ang), math.sin(ang)
        K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
        return c * np.eye(3) + s * K + (1 - c) * np.outer(u, u)
    R5 = rot_axis(verts[0], 2.0 * math.pi / 5.0)
    R2 = rot_axis(verts[0] + verts[1], math.pi)
    I_mats = [np.eye(3)]
    q = [np.eye(3)]
    while q:
        M = q.pop()
        for G in (R5, R2):
            Nmat = G @ M
            if all(np.max(np.abs(Nmat - X)) > 1e-6 for X in I_mats):
                I_mats.append(Nmat)
                q.append(Nmat)
    return I_mats, I_mats + [-M for M in I_mats]


class Exact12AngleModel:
    """Exact Gauss-Legendre 12-vertex continuum scar model with analytical gradient
    and 3-class 2D Fourier pairwise surrogate."""

    def __init__(self, arm_phis_deg, n_quad=16, th_end=THETA_C, verts=None, e1s=None, e2s=None):
        if verts is None:
            verts, e1s, e2s = ico_frames()
        self.verts, self.e1s, self.e2s = verts, e1s, e2s
        self.arm_phis_deg = list(arm_phis_deg)
        self.arm_phis_rad = np.array([math.radians(p) for p in arm_phis_deg], dtype=float)
        self.m = len(arm_phis_deg)
        self.n_quad = n_quad
        self.th_end = th_end
        is_sym = all(abs(arm_phis_deg[j] - 360.0 * j / self.m) < 1e-9 for j in range(self.m))
        self.is_sym = is_sym
        self.period = (2.0 * math.pi / self.m) if is_sym else (2.0 * math.pi)

        xi, wi = np.polynomial.legendre.leggauss(n_quad)
        x0 = math.cos(th_end)
        self.xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
        self.ws = 0.5 * (1.0 - x0) * wi
        self.st = np.sqrt(np.maximum(0.0, 1.0 - self.xs * self.xs))
        self.q_v = np.tile((6.0 / self.m) * self.ws, self.m)
        self.q_rem = 1.0 - 6.0 * (1.0 - math.cos(th_end))
        self.K = self.m * self.n_quad

        p0, _ = self._vertex_pts_and_deriv(0, 0.0)
        u0 = 0.5 * (1.0 - np.clip(p0 @ p0.T, -1.0, 1.0))
        self.E_self_12 = 12.0 * (math.pi / 72.0) * float(self.q_v @ chi_vec(u0) @ self.q_v)
        self._build_pair_geometry()

    def _vertex_pts_and_deriv(self, i, alpha):
        vi, e1, e2 = self.verts[i], self.e1s[i], self.e2s[i]
        phis = self.arm_phis_rad + alpha
        cp = np.cos(phis)[:, None]
        sp = np.sin(phis)[:, None]
        d_v = cp * e1[None, :] + sp * e2[None, :]
        t_v = -sp * e1[None, :] + cp * e2[None, :]
        pts = (self.xs[None, :, None] * vi[None, None, :] +
               self.st[None, :, None] * d_v[:, None, :]).reshape(self.K, 3)
        dpts = (self.st[None, :, None] * t_v[:, None, :]).reshape(self.K, 3)
        return pts, dpts

    def energy_and_grad(self, alphas):
        """Exact full-quadrature energy E/(Y R^2) and exact gradient dE/d(alpha_i)."""
        pts_list, dpts_list = [], []
        for i in range(12):
            p, dp = self._vertex_pts_and_deriv(i, float(alphas[i]))
            pts_list.append(p)
            dpts_list.append(dp)
        pts_arms = np.vstack(pts_list)
        dpts_arms = np.vstack(dpts_list)
        qs_arms = np.tile(self.q_v, 12)
        has_rem = abs(self.q_rem) > 1e-14
        if has_rem:
            pts_all = np.vstack([pts_arms, self.verts])
            qs_all = np.concatenate([qs_arms, np.full(12, self.q_rem)])
        else:
            pts_all = pts_arms
            qs_all = qs_arms

        dots = np.clip(pts_all @ pts_all.T, -1.0, 1.0)
        u = 0.5 * (1.0 - dots)
        E = (math.pi / 72.0) * float(qs_all @ chi_vec(u) @ qs_all)

        cp = chi_prime_vec(u[:12 * self.K, :])
        grad = np.zeros(12)
        fac = -(math.pi / 72.0)
        K = self.K
        for i in range(12):
            s0, s1 = i * K, (i + 1) * K
            cpi = cp[s0:s1].copy()
            cpi[:, s0:s1] = 0.0
            if has_rem:
                cpi[:, 12 * K + i] = 0.0
            w_p = (cpi * qs_all[None, :]) @ pts_all
            grad[i] = fac * float(np.sum((self.q_v[:, None] * dpts_arms[s0:s1]) * w_p))
        return E, grad

    def _build_pair_geometry(self):
        dots = self.verts @ self.verts.T
        self.pairs = []
        self.canon_pairs = {}
        for i in range(12):
            for j in range(i + 1, 12):
                d = dots[i, j]
                cls = 0 if d > 0.2 else (1 if d > -0.9 else 2)
                vi, e1i, e2i = self.verts[i], self.e1s[i], self.e2s[i]
                vj, e1j, e2j = self.verts[j], self.e1s[j], self.e2s[j]
                if cls in (0, 1):
                    tij = vj - d * vi; tij /= np.linalg.norm(tij)
                    tji = vi - d * vj; tji /= np.linalg.norm(tji)
                    psi_ij = math.atan2(float(tij @ e2i), float(tij @ e1i))
                    psi_ji = math.atan2(float(tji @ e2j), float(tji @ e1j))
                else:
                    u = e1i
                    psi_ij = 0.0
                    psi_ji = math.atan2(float(u @ e2j), float(u @ e1j))
                self.pairs.append((cls, i, j, psi_ij, psi_ji))
                if cls not in self.canon_pairs:
                    self.canon_pairs[cls] = (i, j, psi_ij, psi_ji)
        self.pair_cls = np.array([p[0] for p in self.pairs], dtype=int)
        self.pair_i = np.array([p[1] for p in self.pairs], dtype=int)
        self.pair_j = np.array([p[2] for p in self.pairs], dtype=int)
        self.pair_psi_i = np.array([p[3] for p in self.pairs], dtype=float)
        self.pair_psi_j = np.array([p[4] for p in self.pairs], dtype=float)

    def build_fourier_surrogate(self, ng=48, n_modes=14):
        assert abs(self.q_rem) < 1e-14
        period = self.period
        grid = np.linspace(0.0, period, ng, endpoint=False)
        fac = 2.0 * (math.pi / 72.0)
        ks = np.arange(-n_modes, n_modes + 1)
        idx = ks % ng
        coeffs = []
        for cls in (0, 1, 2):
            i, j, psi_ij, psi_ji = self.canon_pairs[cls]
            p_i = np.empty((ng, self.K, 3))
            p_j = np.empty((ng, self.K, 3))
            for a_idx, th in enumerate(grid):
                p_i[a_idx], _ = self._vertex_pts_and_deriv(i, th + psi_ij)
                p_j[a_idx], _ = self._vertex_pts_and_deriv(j, th + psi_ji)
            V = np.empty((ng, ng))
            p_j_flat = p_j.reshape(ng * self.K, 3)
            for a_idx in range(ng):
                dots = np.clip(p_i[a_idx] @ p_j_flat.T, -1.0, 1.0)
                u = 0.5 * (1.0 - dots)
                left = self.q_v @ chi_vec(u)
                V[a_idx] = fac * (left.reshape(ng, self.K) @ self.q_v)
            F = np.fft.fft2(V) / (ng * ng)
            coeffs.append(F[np.ix_(idx, idx)])
        self.surr_C = np.array(coeffs)
        self.surr_ks = ks.astype(float)
        self.surr_omega = 2.0 * math.pi / period
        self.pair_C = self.surr_C[self.pair_cls]

    def surr_energy_and_grad(self, alphas):
        om = self.surr_omega
        ks = self.surr_ks
        th1 = alphas[self.pair_i] - self.pair_psi_i
        th2 = alphas[self.pair_j] - self.pair_psi_j
        e1 = np.exp(1j * om * np.outer(th1, ks))
        e2 = np.exp(1j * om * np.outer(th2, ks))
        B = np.einsum("pab,pb->pa", self.pair_C, e2)
        E = self.E_self_12 + float(np.sum((e1 * B).real))
        ik = 1j * om * ks
        d1 = np.sum((e1 * (ik[None, :] * B)).real, axis=1)
        A = np.einsum("pab,pa->pb", self.pair_C, e1)
        d2 = np.sum((e2 * (ik[None, :] * A)).real, axis=1)
        grad = np.zeros(12)
        np.add.at(grad, self.pair_i, d1)
        np.add.at(grad, self.pair_j, d2)
        return E, grad


def optimize_12_angles_global(arm_phis_deg, verts, e1s, e2s, th_vtx, n_quad=16,
                              n_random=180, n_polish=5, seed=1000):
    """Global multi-start 12-angle optimization with exact full-quadrature BFGS polish."""
    mod = Exact12AngleModel(arm_phis_deg, n_quad=n_quad, verts=verts, e1s=e1s, e2s=e2s)
    ng = 48 if mod.m <= 3 else 36
    n_modes = 14 if mod.m <= 3 else 10
    mod.build_fourier_surrogate(ng=ng, n_modes=n_modes)
    rng = np.random.default_rng(seed)
    period = mod.period

    seeds = []
    for deg in [0.0, 12.0, 18.0, 19.57, 24.0, 30.0, 36.0]:
        seeds.append(np.full(12, math.radians(deg) % period))
    # T_h mirror-plane symmetry seeds (both vertex- and face-centered)
    mid_phi = 0.5 * math.radians(arm_phis_deg[0] + arm_phis_deg[-1]) if len(arm_phis_deg) == 2 else 0.0
    for shift in [0.0, math.pi, -mid_phi, math.pi - mid_phi]:
        seeds.append((th_vtx + shift) % period)
    # Discrete 36-deg and 18-deg lattice seeds
    for _ in range(30):
        seeds.append((rng.integers(0, 10, 12) * math.radians(36.0)) % period)
    for _ in range(20):
        seeds.append((rng.integers(0, 20, 12) * math.radians(18.0)) % period)
    # Random uniform starts (more starts for non-symmetric shapes with full 2*pi period)
    n_rand_eff = max(n_random, 400) if not mod.is_sym else n_random
    n_bh_eff = 30 if not mod.is_sym else 15
    for _ in range(n_rand_eff):
        seeds.append(rng.uniform(0.0, period, 12))

    sols = []
    for s0 in seeds:
        r = minimize(mod.surr_energy_and_grad, s0, method="BFGS", jac=True,
                     options={"gtol": 1e-8, "maxiter": 250})
        sols.append((float(r.fun), r.x % period))
    sols.sort(key=lambda t: t[0])

    # Basin-hopping kicks around top 3 surrogate basins to escape shallow local traps
    top_bh = []
    for e, a in sols:
        if all(abs(e - ed) > 1e-7 for ed, _ in top_bh):
            top_bh.append((e, a))
        if len(top_bh) >= 3:
            break
    for cur_e, cur_a in top_bh:
        for _ in range(n_bh_eff):
            trial = cur_a.copy()
            k_flip = int(rng.integers(1, 7))
            idxs = rng.choice(12, size=k_flip, replace=False)
            trial[idxs] = (trial[idxs] + rng.uniform(0.15 * period, 0.85 * period, size=k_flip)) % period
            r = minimize(mod.surr_energy_and_grad, trial, method="BFGS", jac=True,
                         options={"gtol": 1e-8, "maxiter": 250})
            if r.fun < cur_e - 1e-9:
                cur_e, cur_a = float(r.fun), r.x % period
            sols.append((float(r.fun), r.x % period))
    sols.sort(key=lambda t: t[0])

    # Select top n_polish distinct basins
    cands = []
    for e, a in sols:
        is_dup = False
        for ec, ac in cands:
            if abs(e - ec) < 1e-8:
                da = np.abs((a - ac + 0.5 * period) % period - 0.5 * period)
                if np.max(da) < 1e-3:
                    is_dup = True
                    break
        if not is_dup:
            cands.append((e, a))
        if len(cands) >= n_polish:
            break

    # Polish with exact full-quadrature BFGS
    exact_sols = []
    for _, a0 in cands:
        r = minimize(mod.energy_and_grad, a0, method="BFGS", jac=True,
                     options={"gtol": 1e-11, "maxiter": 150})
        af = r.x % period
        ef, gf = mod.energy_and_grad(af)
        exact_sols.append((ef, af, float(np.max(np.abs(gf)))))
    exact_sols.sort(key=lambda t: t[0])
    return exact_sols[0], mod


def analyze_angles_and_symmetry(verts, e1s, e2s, Ih_mats, arm_phis_deg, alphas):
    """Canonical arm angles in [-36, +36] deg relative to nearest NN vertex direction,
    exact 3D point group within I_h, and relative inter-vertex orientation metrics."""
    dots = verts @ verts.T
    m = len(arm_phis_deg)
    per_v = []
    all_abs = []
    all_signed = []
    dirs = np.zeros((12, m, 3))
    tips = np.zeros((12, m, 3))
    for i in range(12):
        vi, e1, e2 = verts[i], e1s[i], e2s[i]
        nns = np.argsort(-dots[i])[1:6]
        nn_phis = []
        for j in nns:
            t = verts[j] - float(verts[j] @ vi) * vi
            t /= np.linalg.norm(t)
            nn_phis.append(math.atan2(float(t @ e2), float(t @ e1)))
        vs = []
        for j, p0 in enumerate(arm_phis_deg):
            phi = math.radians(p0) + float(alphas[i])
            sd = min((((phi - np0 + math.pi) % (2.0 * math.pi)) - math.pi for np0 in nn_phis), key=abs)
            sdd = math.degrees(sd)
            vs.append(round(sdd, 2))
            all_abs.append(abs(sdd))
            all_signed.append(sdd)
            dv = math.cos(phi) * e1 + math.sin(phi) * e2
            dirs[i, j] = dv
            tips[i, j] = math.cos(THETA_C) * vi + math.sin(THETA_C) * dv
        per_v.append(vs)

    # Exact 3D point group symmetry on (v_i, arm_dirs) within 0.05 deg
    cos_tol = math.cos(math.radians(0.05))
    proper = 0
    improper = 0
    has_inv = False
    proper_orders = []
    for idx, M in enumerate(Ih_mats):
        rv = verts @ M.T
        perm = np.argmax(rv @ verts.T, axis=1)
        ok = True
        for i in range(12):
            rd = dirs[i] @ M.T
            if not np.all(np.max(rd @ dirs[perm[i]].T, axis=1) > cos_tol):
                ok = False
                break
        if ok:
            if idx < 60:
                proper += 1
                tr = np.trace(M)
                ang = math.acos(np.clip((tr - 1.0) / 2.0, -1.0, 1.0))
                proper_orders.append(1 if ang < 1e-3 else round(2.0 * math.pi / ang))
            else:
                improper += 1
                if np.max(np.abs(M + np.eye(3))) < 1e-6:
                    has_inv = True
    ord_c = dict(sorted(Counter(proper_orders).items()))
    order_tot = proper + improper
    if order_tot == 60 and improper == 0:
        pg = "I"
    elif order_tot == 120:
        pg = "I_h"
    elif order_tot == 24 and has_inv:
        pg = "T_h"
    elif order_tot == 12 and improper == 0:
        pg = "T"
    elif order_tot == 6 and has_inv and proper == 3:
        pg = "S_6"
    elif order_tot == 6 and improper == 0 and ord_c.get(3, 0) == 2:
        pg = "D_3"
    elif order_tot == 4 and improper == 0 and ord_c.get(2, 0) == 3:
        pg = "D_2"
    else:
        pg = f"order_{order_tot}_p{proper}_i{improper}"

    info = {
        "point_group": pg,
        "group_order": order_tot,
        "proper_order": proper,
        "has_inversion": has_inv,
        "per_vertex_sdiff_deg": per_v,
        "abs_sdiff_mean": float(np.mean(all_abs)),
        "abs_sdiff_std": float(np.std(all_abs)),
        "abs_sdiff_min_max": [float(np.min(all_abs)), float(np.max(all_abs))],
        "n_pos_neg": [sum(1 for x in all_signed if x > 0.5), sum(1 for x in all_signed if x < -0.5)],
    }

    # Special relative orientation metrics for m=1 and m=2 (straight 180)
    if m == 1:
        nn_r3 = []
        anti = []
        for i in range(12):
            for j in range(i + 1, 12):
                if dots[i, j] > 0.2:
                    nn_r3.append(math.degrees(math.acos(np.clip(float(dirs[i, 0] @ dirs[j, 0]), -1.0, 1.0))))
                elif dots[i, j] < -0.9:
                    anti.append(math.degrees(math.acos(np.clip(float(dirs[i, 0] @ dirs[j, 0]), -1.0, 1.0))))
        info["nn_r3_angle_mean_deg"] = float(np.mean(nn_r3))
        info["nn_r3_angle_min_max_deg"] = [float(np.min(nn_r3)), float(np.max(nn_r3))]
        info["antipodal_angle_deg"] = [round(x, 2) for x in anti]
        info["dipole_sum_norm"] = float(np.linalg.norm(np.sum(dirs[:, 0, :], axis=0)))
    elif m == 2 and abs(arm_phis_deg[1] - arm_phis_deg[0] - 180.0) < 1e-6:
        nn_dih = []
        anti_dih = []
        for i in range(12):
            ni = np.cross(verts[i], dirs[i, 0])
            for j in range(i + 1, 12):
                nj = np.cross(verts[j], dirs[j, 0])
                dih = math.degrees(math.acos(min(1.0, abs(float(ni @ nj)))))
                if dots[i, j] > 0.2:
                    nn_dih.append(dih)
                elif dots[i, j] < -0.9:
                    anti_dih.append(dih)
        info["nn_great_circle_dihedral_mean_deg"] = float(np.mean(nn_dih))
        info["nn_great_circle_dihedral_median_deg"] = float(np.median(nn_dih))
        info["nn_great_circle_dihedral_min_max_deg"] = [float(np.min(nn_dih)), float(np.max(nn_dih))]
        info["antipodal_dihedral_deg"] = [round(x, 2) for x in anti_dih]

    # Minimum inter-vertex arm-tip geodesic separation
    min_tip = 180.0
    for i in range(12):
        for j in range(i + 1, 12):
            dmat = np.clip(tips[i] @ tips[j].T, -1.0, 1.0)
            ang = math.degrees(math.acos(float(np.max(dmat))))
            if ang < min_tip:
                min_tip = ang
    info["min_inter_vertex_tip_sep_deg"] = round(min_tip, 2)
    return info


def main():
    t0 = time.time()
    verts, e1s, e2s = ico_frames()
    th_vtx = get_Th_mirror_vtx_angles(verts, e1s, e2s)
    _, Ih_mats = build_Ih(verts)
    out = {}

    print("=== 1. GLOBAL 12-ANGLE GROUND STATES E_12v*(m) / (Y R^2) (equal-angle 2pi/m) ===", flush=True)
    res_m = {}
    for m in [1, 2, 3, 4, 5, 6, 7, 8, 10]:
        phis = [360.0 * j / m for j in range(m)]
        if m == 10:
            # 10 is a multiple of 5: test uniform chiral I + unlocked refinement
            mod10 = Exact12AngleModel(phis, n_quad=16, verts=verts, e1s=e1s, e2s=e2s)
            grid = np.linspace(0.0, 36.0, 37)
            es = [mod10.energy_and_grad(np.full(12, math.radians(a)))[0] for a in grid]
            bi = int(np.argmin(es))
            r1d = minimize_scalar(lambda a: mod10.energy_and_grad(np.full(12, math.radians(a)))[0],
                                  bounds=(max(0.0, grid[bi] - 2.0), min(36.0, grid[bi] + 2.0)),
                                  method="bounded", options={"xatol": 1e-5})
            a_opt = np.full(12, math.radians(float(r1d.x)))
            e16, g16 = mod10.energy_and_grad(a_opt)
            g_inf = float(np.max(np.abs(g16)))
        else:
            n_rand = 220 if m <= 4 else (120 if m <= 6 else 70)
            n_pol = 6 if m <= 3 else (4 if m <= 6 else 2)
            (e16, a_opt, g_inf), _ = optimize_12_angles_global(
                phis, verts, e1s, e2s, th_vtx, n_quad=16, n_random=n_rand, n_polish=n_pol, seed=1000 + m
            )
            # For m=5 canonicalize to positive alpha* in (0, 36) deg (equivalent enantiomorph)
            if m == 5 and math.degrees(a_opt[0]) > 36.0:
                a_opt = (math.radians(72.0) - a_opt) % (2.0 * math.pi / 5.0)
                mod5 = Exact12AngleModel(phis, n_quad=16, verts=verts, e1s=e1s, e2s=e2s)
                e16, g16 = mod5.energy_and_grad(a_opt)
                g_inf = float(np.max(np.abs(g16)))

        # Quadrature convergence check at nq=24 (and nq=32 for m<=6)
        mod24 = Exact12AngleModel(phis, n_quad=24, verts=verts, e1s=e1s, e2s=e2s)
        e24, _ = mod24.energy_and_grad(a_opt)
        e32 = None
        if m <= 6:
            mod32 = Exact12AngleModel(phis, n_quad=32, verts=verts, e1s=e1s, e2s=e2s)
            e32, _ = mod32.energy_and_grad(a_opt)
        ang_info = analyze_angles_and_symmetry(verts, e1s, e2s, Ih_mats, phis, a_opt)
        res_m[m] = {
            "E_YR2": e16,
            "E_YR2_nq24": e24,
            **({"E_YR2_nq32": e32} if e32 is not None else {}),
            "grad_inf": g_inf,
            "alphas_deg": [round(math.degrees(x), 4) for x in a_opt],
            "angles": ang_info,
        }
        print(f"  m={m:2d}: E(nq=16)={e16:.9f}, E(nq=24)={e24:.9f}, |g|={g_inf:.1e}, "
              f"PG={ang_info['point_group']:<3s} (|G|={ang_info['group_order']:2d}), "
              f"|alpha|={ang_info['abs_sdiff_mean']:5.2f}+-{ang_info['abs_sdiff_std']:4.2f} deg", flush=True)
    out["global_12angle_sym"] = {str(k): v for k, v in res_m.items()}

    print("\n=== 2. m=5 CHIRAL I-SYMMETRY PROFILE AND UNLOCKED BIFURCATION SWEEP ===", flush=True)
    phis5 = [0.0, 72.0, 144.0, 216.0, 288.0]
    mod5_16 = Exact12AngleModel(phis5, n_quad=16, verts=verts, e1s=e1s, e2s=e2s)
    mod5_24 = Exact12AngleModel(phis5, n_quad=24, verts=verts, e1s=e1s, e2s=e2s)
    prof5 = []
    for deg in np.arange(0.0, 36.1, 3.0):
        e16, _ = mod5_16.energy_and_grad(np.full(12, math.radians(float(deg))))
        e24, _ = mod5_24.energy_and_grad(np.full(12, math.radians(float(deg))))
        prof5.append({"alpha_deg": float(deg), "E_YR2": e16, "E_YR2_nq24": e24})
    r5_16 = minimize_scalar(lambda a: mod5_16.energy_and_grad(np.full(12, math.radians(a)))[0],
                            bounds=(18.0, 21.0), method="bounded", options={"xatol": 1e-6})
    r5_24 = minimize_scalar(lambda a: mod5_24.energy_and_grad(np.full(12, math.radians(a)))[0],
                            bounds=(18.0, 21.0), method="bounded", options={"xatol": 1e-6})
    a5_star = float(r5_16.x)
    out["m5_I_sym_profile"] = prof5
    out["m5_I_sym_min"] = {
        "alpha_star_deg": round(a5_star, 4),
        "E_star_YR2": float(r5_16.fun),
        "E_star_YR2_nq24": float(r5_24.fun),
        "E0_over_Estar_nq16": prof5[0]["E_YR2"] / float(r5_16.fun),
        "E36_over_Estar_nq16": prof5[-1]["E_YR2"] / float(r5_16.fun),
        "E0_over_Estar_nq24": prof5[0]["E_YR2_nq24"] / float(r5_24.fun),
        "E36_over_Estar_nq24": prof5[-1]["E_YR2_nq24"] / float(r5_24.fun),
    }
    print(f"  m=5 exact min: alpha*={a5_star:.4f} deg, E*(nq=16)={r5_16.fun:.9f} (E0/E*={prof5[0]['E_YR2']/r5_16.fun:.4f}x, E36/E*={prof5[-1]['E_YR2']/r5_16.fun:.4f}x)")

    # Unlocked m=5 bifurcation sweep vs theta_end
    bif5 = []
    rng_b = np.random.default_rng(555)
    for th_deg in [10.0, 15.0, 20.0, 25.0, 28.0, 29.0, 30.0, 31.0, 32.0, math.degrees(THETA_C)]:
        th_rad = math.radians(th_deg)
        m5_th = Exact12AngleModel(phis5, n_quad=12, th_end=th_rad, verts=verts, e1s=e1s, e2s=e2s)
        grid = np.linspace(0.0, 36.0, 37)
        es = [m5_th.energy_and_grad(np.full(12, math.radians(a)))[0] for a in grid]
        bi = int(np.argmin(es))
        r1 = minimize_scalar(lambda a: m5_th.energy_and_grad(np.full(12, math.radians(a)))[0],
                             bounds=(max(0.0, grid[bi] - 1.5), min(36.0, grid[bi] + 1.5)),
                             method="bounded", options={"xatol": 1e-3})
        al, el = float(r1.x), float(r1.fun)
        e0_th, _ = m5_th.energy_and_grad(np.zeros(12))
        e36_th, _ = m5_th.energy_and_grad(np.full(12, math.radians(36.0)))
        # Unlocked check from perturbed locked + 3 random starts
        best_u = el
        for s0 in [np.full(12, math.radians(al)) + rng_b.normal(0, 0.08, 12)] + [rng_b.uniform(0, 2 * math.pi / 5, 12) for _ in range(3)]:
            ru = minimize(m5_th.energy_and_grad, s0, method="BFGS", jac=True, options={"gtol": 1e-7, "maxiter": 60})
            if ru.fun < best_u:
                best_u = float(ru.fun)
        bif5.append({
            "th_end_deg": round(th_deg, 2),
            "alpha_star_deg": round(al, 2),
            "E_star_YR2": el,
            "E_unlocked_YR2": best_u,
            "E0_over_Estar": e0_th / el,
            "E36_over_Estar": e36_th / el,
        })
    out["m5_theta_end_bifurcation"] = bif5

    print("\n=== 3. SHAPE COMPARISONS (m=2 STRAIGHT vs BENT, m=3 SYM vs 72/144/144) ===", flush=True)
    # Continuous T_h optimum for bent m=2
    r_d16 = minimize_scalar(
        lambda d: Exact12AngleModel([0.0, float(d)], n_quad=16, verts=verts, e1s=e1s, e2s=e2s).energy_and_grad(
            (th_vtx - math.radians(d / 2.0)) % (2.0 * math.pi))[0],
        bounds=(125.0, 135.0), method="bounded", options={"xatol": 1e-5}
    )
    delta_star = float(r_d16.x)
    shapes = {}
    for label, phis in [
        ("m2_180", [0.0, 180.0]),
        ("m2_144", [0.0, 144.0]),
        ("m2_opt_bent", [0.0, round(delta_star, 4)]),
        ("m2_120", [0.0, 120.0]),
        ("m3_120_120_120", [0.0, 120.0, 240.0]),
        ("m3_72_144_144", [0.0, 72.0, 216.0]),
    ]:
        if label == "m2_180":
            e16 = res_m[2]["E_YR2"]; e24 = res_m[2]["E_YR2_nq24"]; g_inf = res_m[2]["grad_inf"]
            a_opt = np.radians(res_m[2]["alphas_deg"])
            ang_info = res_m[2]["angles"]
        elif label == "m3_120_120_120":
            e16 = res_m[3]["E_YR2"]; e24 = res_m[3]["E_YR2_nq24"]; g_inf = res_m[3]["grad_inf"]
            a_opt = np.radians(res_m[3]["alphas_deg"])
            ang_info = res_m[3]["angles"]
        else:
            (e16, a_opt, g_inf), _ = optimize_12_angles_global(
                phis, verts, e1s, e2s, th_vtx, n_quad=16, n_random=180, n_polish=5, seed=2000 + len(label)
            )
            mod24 = Exact12AngleModel(phis, n_quad=24, verts=verts, e1s=e1s, e2s=e2s)
            e24, _ = mod24.energy_and_grad(a_opt)
            ang_info = analyze_angles_and_symmetry(verts, e1s, e2s, Ih_mats, phis, a_opt)
        shapes[label] = {
            "arm_phis_deg": phis,
            "E_YR2": e16,
            "E_YR2_nq24": e24,
            "grad_inf": g_inf,
            "alphas_deg": [round(math.degrees(x), 4) for x in a_opt],
            "angles": ang_info,
        }
        print(f"  {label:<16}: E(nq=16)={e16:.9f}, E(nq=24)={e24:.9f}, PG={ang_info['point_group']:<3s}, "
              f"min_tip={ang_info['min_inter_vertex_tip_sep_deg']:.2f} deg", flush=True)
    out["shape_comparison_12angle"] = shapes

    # m=2 straight vs bent vs arm length theta_end
    m2_th_rows = []
    rng_m2 = np.random.default_rng(314)
    for th_deg in [10.0, 15.0, 20.0, 25.0, 28.0, 30.0, 31.0, 32.0, math.degrees(THETA_C)]:
        th_rad = math.radians(th_deg)
        row = {"th_end_deg": round(th_deg, 2)}
        for lbl, phis, s_ref in [
            ("180", [0.0, 180.0], np.radians(res_m[2]["alphas_deg"])),
            ("144", [0.0, 144.0], np.radians(shapes["m2_144"]["alphas_deg"])),
            ("129.9", [0.0, round(delta_star, 4)], np.radians(shapes["m2_opt_bent"]["alphas_deg"])),
            ("120", [0.0, 120.0], np.radians(shapes["m2_120"]["alphas_deg"])),
        ]:
            m_th10 = Exact12AngleModel(phis, n_quad=10, th_end=th_rad, verts=verts, e1s=e1s, e2s=e2s)
            m_th12 = Exact12AngleModel(phis, n_quad=12, th_end=th_rad, verts=verts, e1s=e1s, e2s=e2s)
            starts = [s_ref, (th_vtx - math.radians(phis[1] / 2.0)) % m_th10.period]
            for _ in range(3):
                starts.append(rng_m2.uniform(0, m_th10.period, 12))
            best = (1e9, None)
            for s0 in starts:
                r = minimize(m_th10.energy_and_grad, s0, method="BFGS", jac=True, options={"gtol": 1e-7, "maxiter": 60})
                if r.fun < best[0]:
                    best = (float(r.fun), r.x)
            ef, _ = m_th12.energy_and_grad(best[1])
            row[f"E_{lbl}"] = ef
        m2_th_rows.append(row)
    out["m2_theta_end_comparison"] = m2_th_rows

    print("\n=== 4. EXACT LOWER-ENVELOPE CROSSOVERS R_c/a, N_c (ZERO FREE PARAMETERS) ===", flush=True)
    # Exact lower envelope over equal-angle m = 1..5 (and separately over m = 1..8, 10)
    def compute_lower_envelope(ms_list, key="E_YR2"):
        trans = []
        m_curr = ms_list[0]
        while m_curr < ms_list[-1]:
            cands = []
            for m2 in ms_list:
                if m2 > m_curr and res_m[m_curr][key] > res_m[m2][key]:
                    dE = res_m[m_curr][key] - res_m[m2][key]
                    dRS = C_RS_12 * math.log(m2 / m_curr)
                    Ra_c = dRS / dE
                    cands.append((Ra_c, m2, dE, dRS))
            Ra_c, m_next, dE, dRS = min(cands, key=lambda t: t[0])
            N_c = (8.0 * math.pi / math.sqrt(3.0)) * Ra_c * Ra_c
            trans.append({"transition": f"{m_curr}->{m_next}", "dE_YR2": dE, "dRS_coef": dRS, "Ra_c": Ra_c, "N_c": N_c})
            m_curr = m_next
        return trans

    env_1_5 = compute_lower_envelope([1, 2, 3, 4, 5], "E_YR2")
    env_1_5_nq24 = compute_lower_envelope([1, 2, 3, 4, 5], "E_YR2_nq24")
    env_all = compute_lower_envelope([1, 2, 3, 4, 5, 6, 7, 8, 10], "E_YR2")
    for c in env_all:
        print(f"  {c['transition']}: dE={c['dE_YR2']:.6e}, dRS={c['dRS_coef']:.6e}*(a/R) => R_c/a={c['Ra_c']:7.2f}, N_c={c['N_c']:11.0f}")

    # Pairwise 5->6 (if restricted to m<=6) and bent-m=2 (delta*=129.9 deg) crossover shifts
    dE_56 = res_m[5]["E_YR2"] - res_m[6]["E_YR2"]
    dRS_56 = C_RS_12 * math.log(6.0 / 5.0)
    Ra_56 = dRS_56 / dE_56
    e2_bent = shapes["m2_opt_bent"]["E_YR2"]
    Ra_12_bent = C_RS_12 * math.log(2.0) / (res_m[1]["E_YR2"] - e2_bent)
    Ra_23_bent = C_RS_12 * math.log(3.0 / 2.0) / (e2_bent - res_m[3]["E_YR2"])
    out["crossovers_12angle"] = env_1_5
    out["crossovers_12angle_nq24"] = env_1_5_nq24
    out["crossovers_lower_envelope_up_to_m10"] = env_all
    out["pairwise_5_to_6_only"] = {
        "transition": "5->6", "dE_YR2": dE_56, "dRS_coef": dRS_56,
        "Ra_c": Ra_56, "N_c": (8.0 * math.pi / math.sqrt(3.0)) * Ra_56 * Ra_56,
        "note": "Skipped on full lower envelope when m>=7 is included (5->7 occurs at R_c/a=584.37).",
    }
    out["crossovers_with_bent_m2"] = {
        "delta_star_deg": round(delta_star, 4),
        "E_m2_bent_YR2": e2_bent,
        "1->2_bent": {"Ra_c": Ra_12_bent, "N_c": (8.0 * math.pi / math.sqrt(3.0)) * Ra_12_bent ** 2},
        "2_bent->3": {"Ra_c": Ra_23_bent, "N_c": (8.0 * math.pi / math.sqrt(3.0)) * Ra_23_bent ** 2},
    }

    # m*(N) table on the true lower envelope
    m_star_N = []
    for N in [50, 100, 500, 1000, 1500, 2000, 3000, 4352, 5792, 9912, 20000, 50000, 100000, 135000, 200000, 1000000, 6000000, 30000000]:
        Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
        bm = min([1, 2, 3, 4, 5, 6, 7, 8, 10], key=lambda m: res_m[m]["E_YR2"] + (C_RS_12 / Ra) * math.log(m))
        m_star_N.append({"N": N, "Ra": Ra, "m_star": bm})
    out["m_star_of_N"] = m_star_N

    print("\n=== 5. DISCRETE BNT AT CONVERGED 12-ANGLE OPTIMAL ORIENTATIONS ===", flush=True)
    disc = {}
    for N in [642, 912, 972, 1382, 2502, 4352, 5792, 9912]:
        Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
        ebare = C0_BNT * Ra * Ra / 12.0
        d = (3.0 / math.pi) / Ra
        cands = []
        for m in [1, 2, 3, 5]:
            alphas_m = np.radians(res_m[m]["alphas_deg"])
            phis = [2.0 * math.pi * j / m for j in range(m)]
            ks = [1, 2] if m == 5 else ([1, 2, 3] if m == 3 else [1, 2, 3, 4])
            for k in ks:
                nd_v = m * k
                if nd_v > (12 if N >= 5000 else (10 if N >= 2500 else 6)):
                    continue
                best_r = (1e9, None)
                for r_max_init in [min(0.32, 0.07 * k + 0.05), min(0.45, 0.11 * k + 0.08)]:
                    x0 = np.linspace(max(0.03, 0.8 * d), r_max_init, k)
                    def obj(x):
                        if np.any(x < max(0.015, 0.55 * d)) or np.any(x > 0.65):
                            return 1e6
                        xs_s = np.sort(x)
                        if k > 1 and np.any(np.diff(xs_s) < 0.018):
                            return 1e6
                        pl = [verts.copy()]
                        ql = [np.ones(12)]
                        for j in range(m):
                            for th in xs_s:
                                pm = np.array([sphere_point(verts[i], e1s[i], e2s[i], th - 0.5 * d, phis[j] + alphas_m[i]) for i in range(12)])
                                pp = np.array([sphere_point(verts[i], e1s[i], e2s[i], th + 0.5 * d, phis[j] + alphas_m[i]) for i in range(12)])
                                pl.append(pm); ql.append(-np.ones(12))
                                pl.append(pp); ql.append(np.ones(12))
                        pts_d = np.vstack(pl); qs_d = np.concatenate(ql)
                        _, e_el, _ = bnt_energy_over_YR2(pts_d, qs_d, Ra, 0.0)
                        return e_el * Ra * Ra / 12.0
                    r = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 250, "xatol": 1e-3, "fatol": 1e-5})
                    if r.fun < best_r[0]:
                        best_r = (float(r.fun), [round(math.degrees(v), 2) for v in np.sort(r.x)])
                cands.append((m, k, nd_v, best_r[0], best_r[1]))
        wins = {}
        for ed in [-0.03, -0.01, 0.0, 0.005, 0.0076, 0.01, 0.02, 0.04]:
            best = (0, 0, 0, ebare, [])
            for c in cands:
                et = c[3] + ed * c[2]
                if et < best[3]:
                    best = (c[0], c[1], c[2], et, c[4])
            wins[str(ed)] = {"m": best[0], "k": best[1], "Nd_vtx": best[2], "dE": best[3] - ebare, "r_deg": best[4]}
        print(f"  N={N:4d} (R/a={Ra:5.2f}): " + "  ".join(f"Ed={ed:+.3f}:m={wins[str(ed)]['m']}(k={wins[str(ed)]['k']})" for ed in [-0.03, 0.0, 0.005, 0.02, 0.04]), flush=True)
        bp = {}
        for m in [1, 2, 3, 5]:
            sub = [c for c in cands if c[0] == m]
            if sub:
                b = min(sub, key=lambda c: c[3] + 0.005 * c[2])
                bp[str(m)] = {"k": b[1], "Nd_vtx": b[2], "E_el": b[3], "dE_at_005": b[3] + 0.005 * b[2] - ebare, "r_deg": b[4]}
        disc[str(N)] = {"Ra": Ra, "E_bare": ebare, "winners": wins, "best_per_m_Ed005": bp}
    out["discrete_bnt_12angle"] = disc

    out_path = os.path.join(HERE, "bnt_12angle_opt.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
