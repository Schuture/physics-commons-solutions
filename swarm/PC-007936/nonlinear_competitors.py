#!/usr/bin/env python3
"""
Full nonlinear 1D and 2D periodic free-energy minimization (no sinusoidal ansatz!)
comparing the bulk transverse polar-twisted nematic (N_PT) against:
  - Uniform biaxial polar (N_bF) and uniform longitudinal polar (N_F)
  - Unrestricted nonlinear 1D splay-bend (N_SB, variation along z, optimizing L_z)
  - Unrestricted nonlinear 1D splay (N_S, variation along x, optimizing L_x)
  - Unrestricted nonlinear 2D periodic textures in (x, z) and (x, y) (double-splay,
    checkerboard, bend-vortex, perturbed N_PT, random; optimizing box sizes L_x, L_z)
  - System-size independence test across commensurate and incommensurate L_z
  - Grid convergence table (1D Nz = 16..256; 2D N = 16^2..48^2)
  - Crossover scan vs bend flexoelectricity e3 (wall-free N_PT vs wall-bearing N_SB)

Uses exact analytic gradients via FFT spectral differentiation and the exact
envelope-theorem gradient of the screened electrostatic energy (isotropic case
exact via FFT; anisotropic case verified in stability_bloch.py).
"""

import json
import os
import time
import numpy as np
from scipy.optimize import minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def solve_npt_state(params):
    from stability_bloch import solve_npt_state as _s
    return _s(params)


class PeriodicSolver:
    """Spectral pseudospectral evaluator with exact analytical gradients in 1D or 2D."""

    def __init__(self, shape, axis_ids, params, fix_L=None):
        """
        shape: tuple (Nz,) for 1D or (Nx, Nz) for 2D
        axis_ids: tuple of spatial coordinate indices (e.g. (2,) for z, (0,) for x, (0,2) for xz, (0,1) for xy)
        """
        self.shape = shape
        self.ndim = len(shape)
        self.axis_ids = axis_ids
        self.params = params
        self.fix_L = fix_L
        self.N = int(np.prod(shape))
        self.k_base = []
        for n in shape:
            # 2*pi * integer modes for unit box [0,1)
            k = 2.0 * np.pi * np.fft.fftfreq(n, d=1.0 / n)
            self.k_base.append(k)
        # Precompute rfft-free full fft meshgrids (unit box)
        self.kmesh = np.meshgrid(*self.k_base, indexing='ij')

    def _derivs_and_k(self, arr, L):
        """Return spatial derivatives along each active axis (shape ndim x ...)."""
        ah = np.fft.fftn(arr, axes=tuple(range(self.ndim)))
        out = []
        for d in range(self.ndim):
            kd = self.kmesh[d] / L[d]
            out.append(np.fft.ifftn(1j * kd * ah, axes=tuple(range(self.ndim))).real)
        return out

    def _grad_scalar(self, f_arr, L):
        """Gradient of scalar field f along all 3 spatial axes (0,1,2), 0 on inactive axes."""
        fh = np.fft.fftn(f_arr, axes=tuple(range(self.ndim)))
        g = [np.zeros(self.shape), np.zeros(self.shape), np.zeros(self.shape)]
        for d, ax in enumerate(self.axis_ids):
            kd = self.kmesh[d] / L[d]
            g[ax] = np.fft.ifftn(1j * kd * fh, axes=tuple(range(self.ndim))).real
        return np.stack(g, axis=-1)

    def _vec_derivs(self, V, L):
        """Compute full tensor d_a V_i with shape (*shape, 3, 3) where [..., a, i] = d_a V_i."""
        dV = np.zeros((*self.shape, 3, 3))
        Vh = np.fft.fftn(V, axes=tuple(range(self.ndim)))
        for d, ax in enumerate(self.axis_ids):
            kd = (self.kmesh[d] / L[d])[..., None]
            dV[..., ax, :] = np.fft.ifftn(1j * kd * Vh, axes=tuple(range(self.ndim))).real
        return dV

    def _div_tensor_adj(self, G, L):
        """Given G[..., a, i] = d f / d (d_a V_i), return -sum_a d_a G[..., a, i]."""
        res = np.zeros((*self.shape, 3))
        for d, ax in enumerate(self.axis_ids):
            kd = (self.kmesh[d] / L[d])[..., None]
            Gh = np.fft.fftn(G[..., ax, :], axes=tuple(range(self.ndim)))
            res -= np.fft.ifftn(1j * kd * Gh, axes=tuple(range(self.ndim))).real
        return res

    def eval_and_grad(self, m, P, L, pen_norm=1.0):
        """
        Evaluate average free energy density f and exact gradients (df/dm, df/dP, df/dL).
        m: unconstrained 3-vector normalized to n = m / |m|, with tiny gauge penalty 1/2 pen_norm (|m|^2 - 1)^2.
        Note: for exact analytical gradient with respect to box length L, we compute the exact
        spectral derivative using d(d_a V_i)/dL_b = -delta_{ab}/L_b * d_a V_i!
        """
        p = self.params
        K1, K2, K3 = p['K1'], p['K2'], p['K3']
        mu_par, mu_perp, nu = p['mu_par'], p['mu_perp'], p['nu']
        nu_a = p.get('nu_a', 0.0)
        kap1, kap2 = p['kap1'], p['kap2']
        e1, e3 = p['e1'], p['e3']
        eps_perp = p.get('eps_perp', None)
        invL2 = p.get('inv_lamD2', 0.0)

        m_norm2 = np.sum(m * m, axis=-1, keepdims=True)
        m_norm = np.sqrt(np.maximum(m_norm2, 1e-30))
        n = m / m_norm

        dn = self._vec_derivs(n, L)   # [..., a, i] = d_a n_i
        dP = self._vec_derivs(P, L)   # [..., a, i] = d_a P_i

        # Splay s = d_a n_a, curl c_k = eps_{k a i} d_a n_i
        div_n = dn[..., 0, 0] + dn[..., 1, 1] + dn[..., 2, 2]
        curl_n = np.stack([
            dn[..., 1, 2] - dn[..., 2, 1],
            dn[..., 2, 0] - dn[..., 0, 2],
            dn[..., 0, 1] - dn[..., 1, 0],
        ], axis=-1)
        T = np.sum(n * curl_n, axis=-1)
        B = np.cross(n, curl_n)
        B2 = np.sum(B * B, axis=-1)

        Pdotn = np.sum(P * n, axis=-1)
        P2 = np.sum(P * P, axis=-1)
        Pcross2 = P2 - Pdotn * Pdotn
        PdotB = np.sum(P * B, axis=-1)

        div_P = dP[..., 0, 0] + dP[..., 1, 1] + dP[..., 2, 2]
        curl_P = np.stack([
            dP[..., 1, 2] - dP[..., 2, 1],
            dP[..., 2, 0] - dP[..., 0, 2],
            dP[..., 0, 1] - dP[..., 1, 0],
        ], axis=-1)
        curlP2 = np.sum(curl_P * curl_P, axis=-1)

        # Energy density (pointwise)
        f_loc = (0.5 * K1 * div_n**2 + 0.5 * K2 * T**2 + 0.5 * K3 * B2
                 + 0.5 * mu_par * Pdotn**2 + 0.5 * mu_perp * Pcross2
                 + 0.25 * nu * P2**2 + 0.5 * nu_a * Pdotn**2 * Pcross2
                 + 0.5 * kap1 * div_P**2 + 0.5 * kap2 * curlP2
                 - e1 * Pdotn * div_n - e3 * PdotB)
        f_avg = float(np.mean(f_loc))
        f_pen = 0.5 * pen_norm * float(np.mean((m_norm2[..., 0] - 1.0)**2))

        # Exact derivatives w.r.t. n, dn, P, dP
        # 1) d f / d div_n = K1 * div_n - e1 * Pdotn
        g_div_n = K1 * div_n - e1 * Pdotn
        # 2) d f / d curl_n = K2 * T * n + (K3 * B - e3 * P) x n
        #    Check: d/dc [B . W] = d/dc [(n x c) . W] = d/dc [c . (W x n)] = W x n!
        W = K3 * B - e3 * P
        g_curl_n = K2 * T[..., None] * n + np.cross(W, n)
        # 3) d f / d n (explicit, holding dn fixed):
        #    from T: K2 * T * curl_n
        #    from B = n x curl_n: d/dn [B . W] = curl_n x W
        #    from Pdotn: ((mu_par - mu_perp) Pdotn + nu_a Pdotn (Pcross2 - Pdotn^2) - e1 div_n) * P
        d_Pdotn = ((mu_par - mu_perp) * Pdotn + nu_a * Pdotn * (Pcross2 - Pdotn**2) - e1 * div_n)
        g_n = K2 * T[..., None] * curl_n + np.cross(curl_n, W) + d_Pdotn[..., None] * P

        # Convert (g_div_n, g_curl_n) to G_dn[..., a, i]
        G_dn = np.zeros((*self.shape, 3, 3))
        G_dn[..., 0, 0] += g_div_n
        G_dn[..., 1, 1] += g_div_n
        G_dn[..., 2, 2] += g_div_n
        # curl_n_0 = dn_{1,2} - dn_{2,1}; curl_n_1 = dn_{2,0} - dn_{0,2}; curl_n_2 = dn_{0,1} - dn_{1,0}
        G_dn[..., 1, 2] += g_curl_n[..., 0]
        G_dn[..., 2, 1] -= g_curl_n[..., 0]
        G_dn[..., 2, 0] += g_curl_n[..., 1]
        G_dn[..., 0, 2] -= g_curl_n[..., 1]
        G_dn[..., 0, 1] += g_curl_n[..., 2]
        G_dn[..., 1, 0] -= g_curl_n[..., 2]

        # 4) d f / d P (explicit) and G_dP
        g_P = (mu_perp * P + nu * P2[..., None] * P + nu_a * Pdotn[..., None]**2 * P
               + d_Pdotn[..., None] * n - e3 * B)
        # Wait: check nu_a derivative w.r.t. P:
        # 1/2 nu_a Pdotn^2 (P2 - Pdotn^2) = 1/2 nu_a (Pdotn^2 P2 - Pdotn^4)
        # d/dP = nu_a Pdotn^2 P + nu_a (Pdotn P2 - 2 Pdotn^3) n
        # Note P2 - 2 Pdotn^2 = Pcross2 - Pdotn^2! MATCHES d_Pdotn exactly!
        g_div_P = kap1 * div_P
        g_curl_P = kap2 * curl_P
        G_dP = np.zeros((*self.shape, 3, 3))
        G_dP[..., 0, 0] += g_div_P
        G_dP[..., 1, 1] += g_div_P
        G_dP[..., 2, 2] += g_div_P
        G_dP[..., 1, 2] += g_curl_P[..., 0]
        G_dP[..., 2, 1] -= g_curl_P[..., 0]
        G_dP[..., 2, 0] += g_curl_P[..., 1]
        G_dP[..., 0, 2] -= g_curl_P[..., 1]
        G_dP[..., 0, 1] += g_curl_P[..., 2]
        G_dP[..., 1, 0] -= g_curl_P[..., 2]

        # Electrostatics (isotropic FFT, exact for eta_eps = 0!)
        grad_L_elec = np.zeros(self.ndim)
        if eps_perp is not None and not np.isinf(eps_perp):
            assert p.get('eta_eps', 0.0) == 0.0, "Use isotropic eps here (anisotropic tested in Bloch/FD)"
            rho = -div_P
            rho_h = np.fft.fftn(rho, axes=tuple(range(self.ndim)))
            k2 = sum((self.kmesh[d] / L[d])**2 for d in range(self.ndim))
            denom = k2 + invL2
            denom_safe = np.where(denom == 0.0, 1.0, denom)
            psi_h = np.where(denom == 0.0, 0.0, rho_h / denom_safe)
            psi = np.fft.ifftn(psi_h, axes=tuple(range(self.ndim))).real
            f_elec = 0.5 / eps_perp * float(np.mean(rho * psi))
            f_avg += f_elec
            # Envelope theorem: d f_elec / d P = (1/eps_perp) grad psi!
            grad_psi = self._grad_scalar(psi, L)
            g_P += (1.0 / eps_perp) * grad_psi
            # Exact d f_elec / d L_d!
            # Write f_elec = 1/(2 eps_perp N^2) sum_k |i k_a P_hat_a(k)|^2 / (k^2 + invL2)
            # Differentiating k_d = kbase_d / L_d gives dk_d/dL_d = -k_d / L_d:
            #   d/dL_d (|rho_h|^2 / denom) = 2 Re(rho_h* (-i k_d/L_d) P_hat_{ax_d}) / denom
            #                                - |rho_h|^2 * (-2 k_d^2 / L_d) / denom^2
            Ph = np.fft.fftn(P, axes=tuple(range(self.ndim)))
            for d, ax in enumerate(self.axis_ids):
                kd = self.kmesh[d] / L[d]
                drho_dLd = -(1j * kd / L[d]) * Ph[..., ax]
                drho_dLd = -drho_dLd  # since rho = -div P, drho_h = -i k_a P_hat_a => drho_h/dL_d = +i (k_d/L_d) P_hat_ax
                ddenom_dLd = -2.0 * kd * kd / L[d]
                # d( |rho|^2 / denom ) = [2 Re(rho* drho) * denom - |rho|^2 ddenom] / denom^2
                # In unnormalized numpy fft, mean(rho*psi) = (1/N^2) sum |rho_h|^2 / denom
                num_term = 2.0 * np.real(np.conj(rho_h) * drho_dLd) * np.where(denom == 0.0, 0.0, 1.0 / denom_safe)
                den_term = -(np.abs(psi_h)**2) * ddenom_dLd
                grad_L_elec[d] = 0.5 / eps_perp * float(np.sum(num_term + den_term)) / (self.N * self.N)

        # Total variational gradients (average energy per unit volume => divide by N)
        df_dn = (g_n + self._div_tensor_adj(G_dn, L)) / self.N
        df_dP = (g_P + self._div_tensor_adj(G_dP, L)) / self.N
        # Chain rule n = m / |m|: df/dm = (df/dn - (n . df/dn) n) / |m| + pen_norm*(|m|^2 - 1)*m / N
        ndg = np.sum(n * df_dn, axis=-1, keepdims=True)
        df_dm = (df_dn - ndg * n) / m_norm + (2.0 * pen_norm * (m_norm2 - 1.0) * m) / self.N

        # Exact d f_local / d L_d (holding n, P fixed as functions of scaled coords u in [0,1)^ndim)
        grad_L = grad_L_elec.copy()
        for d, ax in enumerate(self.axis_ids):
            grad_L[d] += float(np.mean(
                -np.sum(G_dn[..., ax, :] * dn[..., ax, :], axis=-1) / L[d]
                -np.sum(G_dP[..., ax, :] * dP[..., ax, :], axis=-1) / L[d]
            ))

        return f_avg + f_pen, f_avg, df_dm, df_dP, grad_L

    def pack(self, m, P, L):
        parts = [m.ravel(), P.ravel()]
        if self.fix_L is None:
            parts.append(np.log(np.asarray(L, dtype=float)))
        return np.concatenate(parts)

    def unpack(self, x):
        s = 3 * self.N
        m = x[:s].reshape((*self.shape, 3))
        P = x[s:2 * s].reshape((*self.shape, 3))
        if self.fix_L is None:
            L = np.exp(x[2 * s:])
        else:
            L = np.asarray(self.fix_L, dtype=float)
        return m, P, L

    def optimize(self, n_init, P_init, L_init, maxiter=1500, gtol=1e-10, L_bounds=None):
        x0 = self.pack(n_init, P_init, L_init)
        bounds = None
        if self.fix_L is None and L_bounds is not None:
            bounds = [(None, None)] * (6 * self.N) + [(np.log(lo), np.log(hi)) for lo, hi in L_bounds]

        def obj(x):
            m, P, L = self.unpack(x)
            f_tot, f_phys, df_dm, df_dP, gL = self.eval_and_grad(m, P, L)
            parts = [df_dm.ravel(), df_dP.ravel()]
            if self.fix_L is None:
                parts.append(gL * L)  # chain rule for log L
            return f_tot, np.concatenate(parts)

        res = minimize(obj, x0, jac=True, method='L-BFGS-B', bounds=bounds,
                       options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': gtol})
        m, P, L = self.unpack(res.x)
        n = m / np.linalg.norm(m, axis=-1, keepdims=True)
        _, f_phys, df_dm, df_dP, gL = self.eval_and_grad(n, P, L, pen_norm=0.0)
        grad_inf = float(max(np.max(np.abs(df_dm)) * self.N, np.max(np.abs(df_dP)) * self.N))
        return {
            'f': float(f_phys),
            'L': [float(v) for v in L],
            'n': n,
            'P': P,
            'grad_inf': grad_inf,
            'nit': int(res.nit),
            'success': bool(res.success),
        }


def upsample_eval(sv, n, P, L):
    """Re-evaluate (n, P) on a 2x finer grid via Fourier zero-padding to detect any aliasing."""
    new_shape = tuple(2 * s + 1 for s in sv.shape)
    axes = tuple(range(sv.ndim))
    def pad_arr(arr):
        ah = np.fft.fftn(arr, axes=axes)
        ah_shift = np.fft.fftshift(ah, axes=axes)
        pad_width = []
        for d in range(sv.ndim):
            diff = new_shape[d] - sv.shape[d]
            pad_width.append((diff // 2, diff - diff // 2))
        pad_width.append((0, 0))
        ah_pad = np.pad(ah_shift, pad_width)
        ah_up = np.fft.ifftshift(ah_pad, axes=axes) * (np.prod(new_shape) / np.prod(sv.shape))
        return np.fft.ifftn(ah_up, axes=axes).real
    n_up = pad_arr(n)
    n_up /= np.linalg.norm(n_up, axis=-1, keepdims=True)
    P_up = pad_arr(P)
    sv2 = PeriodicSolver(new_shape, sv.axis_ids, sv.params, fix_L=L)
    _, f_up, _, _, _ = sv2.eval_and_grad(n_up, P_up, L, pen_norm=0.0)
    return float(f_up)


def fd_gradient_check(params):
    """Verify PeriodicSolver analytical gradients (incl. electrostatics & d/dL) against finite diff."""
    rng = np.random.default_rng(7)
    sv = PeriodicSolver((9, 11), (0, 2), params)
    m = rng.normal(size=(9, 11, 3))
    m /= np.linalg.norm(m, axis=-1, keepdims=True)
    m *= (1.0 + 0.05 * rng.normal(size=(9, 11, 1)))
    P = rng.normal(size=(9, 11, 3))
    L = np.array([12.3, 17.7])
    x = sv.pack(m, P, L)
    f0, _, dm, dP, gL = sv.eval_and_grad(m, P, L)
    g = np.concatenate([dm.ravel(), dP.ravel(), gL * L])
    dirv = rng.normal(size=x.shape)
    dirv /= np.linalg.norm(dirv)
    eps = 1e-6
    fp, _, _, _, _ = sv.eval_and_grad(*sv.unpack(x + eps * dirv))
    fm, _, _, _, _ = sv.eval_and_grad(*sv.unpack(x - eps * dirv))
    fd = (fp - fm) / (2 * eps)
    an = float(g @ dirv)
    rel = abs(fd - an) / max(1.0, abs(an))
    assert rel < 1e-7, f"Grad check failed: fd={fd}, an={an}, rel={rel}"
    print(f"  2D gradient + elec + d/dL finite-diff check: fd={fd:.10f}, an={an:.10f}, rel_err={rel:.2e}")
    return float(rel)


def run_1d_competitors(params, st_npt, Nz=64):
    """Optimize 1D N_PT, N_SB (planar & wall-type), N_S (along x), and random 3D 1D starts."""
    p_star = st_npt['pitch']
    th_s = st_npt['theta']
    P0_s = st_npt['P0']
    q_s = st_npt['q']

    results = {}
    # 1. N_PT (along z, seeded near exact solution)
    sv_z = PeriodicSolver((Nz,), (2,), params)
    z = np.linspace(0, 1.0, Nz, endpoint=False)
    ang = 2 * np.pi * z
    n_npt = np.stack([np.sin(th_s) * np.cos(ang), np.sin(th_s) * np.sin(ang), np.full(Nz, np.cos(th_s))], axis=-1)
    P_npt = P0_s * np.stack([np.sin(ang), -np.cos(ang), np.zeros(Nz)], axis=-1)
    r_npt = sv_z.optimize(n_npt, P_npt, [p_star], maxiter=1000, L_bounds=[(0.1 * p_star, 5.0 * p_star)])
    results['NPT_1D'] = {
        'f': r_npt['f'], 'L': r_npt['L'][0], 'err_vs_exact': r_npt['f'] - st_npt['f_NPT'],
        'max_abs_Pz': float(np.max(np.abs(r_npt['P'][..., 2]))),
        'max_abs_Pdotn': float(np.max(np.abs(np.sum(r_npt['P'] * r_npt['n'], axis=-1)))),
        'min_Pmag': float(np.min(np.linalg.norm(r_npt['P'], axis=-1))),
        'max_Pmag': float(np.max(np.linalg.norm(r_npt['P'], axis=-1))),
        'grad_inf': r_npt['grad_inf'],
        'f_upsampled_2x': upsample_eval(sv_z, r_npt['n'], r_npt['P'], r_npt['L']),
    }

    # 2. 1D Splay-Bend (N_SB) along z: planar n in xz-plane, P in xz-plane
    #    Try multiple initial periods (0.1x to 3x p_star) and both sinusoidal and sharp-wall seeds!
    best_sb = {'f': 1e9}
    for L_fac in [0.1, 0.3, 0.7, 1.0, 2.0]:
        for kind in ['sin', 'tanh']:
            L0 = L_fac * p_star
            if kind == 'sin':
                th = 0.4 * np.sin(ang)
                Px = P0_s * np.cos(ang)
                Pz = np.zeros(Nz)
            else:
                th = 0.5 * (2.0 / np.pi) * np.arcsin(np.sin(ang))  # triangle wave
                Px = P0_s * np.tanh(4.0 * np.cos(ang))
                Pz = np.zeros(Nz)
            n0 = np.stack([np.sin(th), np.zeros(Nz), np.cos(th)], axis=-1)
            P0v = np.stack([Px, np.zeros(Nz), Pz], axis=-1)
            # Small y-free? Keep strictly planar by projecting y=0 using a tiny wrapper!
            sv_p = PeriodicSolver((Nz,), (2,), params)
            def obj_planar(x):
                m, P, L = sv_p.unpack(x)
                m = m.copy(); P = P.copy()
                m[..., 1] = 0.0; P[..., 1] = 0.0
                ft, _, dm, dP, gL = sv_p.eval_and_grad(m, P, L)
                dm[..., 1] = 0.0; dP[..., 1] = 0.0
                return ft, np.concatenate([dm.ravel(), dP.ravel(), gL * L])
            x0 = sv_p.pack(n0, P0v, [L0])
            bnds = [(None, None)] * (6 * Nz) + [(np.log(max(2.0, 0.02 * p_star)), np.log(10.0 * p_star))]
            res = minimize(obj_planar, x0, jac=True, method='L-BFGS-B', bounds=bnds,
                           options={'maxiter': 1500, 'ftol': 1e-15, 'gtol': 1e-9})
            m, P, L = sv_p.unpack(res.x)
            m[..., 1] = 0.0; P[..., 1] = 0.0
            n = m / np.linalg.norm(m, axis=-1, keepdims=True)
            _, f_ph, _, _, _ = sv_p.eval_and_grad(n, P, L, pen_norm=0.0)
            if f_ph < best_sb['f']:
                best_sb = {
                    'f': float(f_ph), 'L': float(L[0]), 'seed': f'{kind}_{L_fac}',
                    'max_abs_Pz': float(np.max(np.abs(P[..., 2]))),
                    'min_Pmag': float(np.min(np.linalg.norm(P, axis=-1))),
                    'max_Pmag': float(np.max(np.linalg.norm(P, axis=-1))),
                    'nit': int(res.nit),
                    'f_upsampled_2x': upsample_eval(sv_p, n, P, L),
                }
    results['NSB_1D_planar'] = best_sb

    # 3. 1D Splay (N_S) along x: variation along x, planar xz-plane AND unrestricted 3D
    sv_x = PeriodicSolver((Nz,), (0,), params)
    best_ns = {'f': 1e9}
    for L_fac in [0.1, 0.3, 1.0, 2.0]:
        th = 0.4 * np.sin(ang)
        n0 = np.stack([np.sin(th), np.zeros(Nz), np.cos(th)], axis=-1)
        P0v = np.stack([np.zeros(Nz), P0_s * np.ones(Nz), P0_s * np.cos(ang)], axis=-1)
        # Wait: seed standard splay (P along z varying along x, n tilting in xz)
        P0v = np.stack([np.zeros(Nz), np.zeros(Nz), P0_s * np.cos(ang)], axis=-1)
        r = sv_x.optimize(n0, P0v, [L_fac * p_star], maxiter=1200,
                          L_bounds=[(max(2.0, 0.02 * p_star), 10.0 * p_star)])
        if r['f'] < best_ns['f']:
            best_ns = {'f': r['f'], 'L': r['L'][0], 'seed': f'splay_{L_fac}', 'grad_inf': r['grad_inf'],
                       'f_upsampled_2x': upsample_eval(sv_x, r['n'], r['P'], r['L'])}
    results['NS_1D_along_x'] = best_ns

    # 4. Unrestricted random 3D 1D starts along z (does it spontaneously relax to N_PT?)
    rng = np.random.default_rng(101)
    best_rand = {'f': 1e9}
    for trial in range(5):
        L0 = p_star * rng.uniform(0.4, 2.5)
        n0 = np.array([0.0, 0.0, 1.0])[None, :] + 0.4 * rng.normal(size=(Nz, 3))
        n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
        # Smooth low-harmonic perturbation so it explores non-trivial winding
        P0v = np.zeros((Nz, 3))
        for h in [1, 2]:
            P0v += 0.5 * (np.cos(h * ang)[:, None] * rng.normal(size=(1, 3))
                          + np.sin(h * ang)[:, None] * rng.normal(size=(1, 3)))
        r = sv_z.optimize(n0, P0v, [L0], maxiter=1500,
                          L_bounds=[(max(2.0, 0.05 * p_star), 10.0 * p_star)])
        if r['f'] < best_rand['f']:
            best_rand = {
                'f': r['f'], 'L': r['L'][0], 'grad_inf': r['grad_inf'],
                'max_abs_Pz': float(np.max(np.abs(r['P'][..., 2]))),
                'max_abs_Pdotn': float(np.max(np.abs(np.sum(r['P'] * r['n'], axis=-1)))),
                'f_upsampled_2x': upsample_eval(sv_z, r['n'], r['P'], r['L']),
            }
    results['rand_3D_1D_z'] = best_rand
    return results


def run_2d_competitors(params, st_npt, N2d=24):
    """Optimize unrestricted 2D periodic fields in (x, z) and (x, y) from diverse seeds."""
    p_star = st_npt['pitch']
    th_s, P0_s = st_npt['theta'], st_npt['P0']
    rng = np.random.default_rng(202)
    results = {}

    for plane_name, axes in [('2D_xz', (0, 2)), ('2D_xy', (0, 1))]:
        sv = PeriodicSolver((N2d, N2d), axes, params)
        u = np.linspace(0, 1.0, N2d, endpoint=False)
        U, V = np.meshgrid(u, u, indexing='ij')
        a1, a2 = 2 * np.pi * U, 2 * np.pi * V
        seeds = []
        # Seed 1: Double-splay / checkerboard (Rosseto-Selinger style)
        tx = 0.4 * np.sin(a1) * np.cos(a2)
        ty = 0.4 * np.cos(a1) * np.sin(a2)
        n_ds = np.stack([np.sin(tx), np.sin(ty), np.sqrt(np.maximum(0.05, 1.0 - np.sin(tx)**2 - np.sin(ty)**2))], axis=-1)
        n_ds /= np.linalg.norm(n_ds, axis=-1, keepdims=True)
        P_ds = P0_s * np.stack([np.cos(a1) * np.cos(a2), np.sin(a1) * np.sin(a2), np.zeros_like(a1)], axis=-1)
        seeds.append(('checkerboard', n_ds, P_ds, [p_star, p_star]))
        # Seed 2: 2D bend-vortex / skyrmion-like polar blue phase candidate
        psi = 0.8 * np.sin(a1) * np.sin(a2)
        n_vb = np.stack([np.sin(psi) * np.cos(a1), np.sin(psi) * np.sin(a2), np.cos(psi)], axis=-1)
        n_vb /= np.linalg.norm(n_vb, axis=-1, keepdims=True)
        P_vb = P0_s * np.cross(n_vb, np.stack([np.cos(a2), np.sin(a1), np.zeros_like(a1)], axis=-1))
        pn = np.linalg.norm(P_vb, axis=-1, keepdims=True)
        P_vb = P0_s * P_vb / np.maximum(pn, 0.2)
        seeds.append(('polar_blue_cand', n_vb, P_vb, [p_star, p_star]))
        # Seed 3: Strongly perturbed N_PT (tests 2D instability of N_PT directly!)
        ang = a2 if plane_name == '2D_xz' else a1
        n_p = np.stack([np.sin(th_s) * np.cos(ang), np.sin(th_s) * np.sin(ang), np.full_like(ang, np.cos(th_s))], axis=-1)
        n_p += 0.25 * np.stack([np.sin(a1) * np.cos(a2), np.cos(a1) * np.sin(a2), 0.5 * np.sin(a1 + a2)], axis=-1)
        n_p /= np.linalg.norm(n_p, axis=-1, keepdims=True)
        P_p = P0_s * np.stack([np.sin(ang), -np.cos(ang), np.zeros_like(ang)], axis=-1)
        P_p += 0.25 * P0_s * np.stack([np.cos(a1) * np.sin(a2), np.sin(a1) * np.cos(a2), 0.5 * np.cos(a1 - a2)], axis=-1)
        seeds.append(('perturbed_NPT', n_p, P_p, [p_star, p_star]))
        # Seed 4: Smooth random 2D
        n_r = np.zeros((N2d, N2d, 3)); n_r[..., 2] = 1.0
        P_r = np.zeros((N2d, N2d, 3))
        for h1, h2 in [(1, 0), (0, 1), (1, 1), (1, -1)]:
            ph = h1 * a1 + h2 * a2
            n_r += 0.2 * (np.cos(ph)[..., None] * rng.normal(size=(1, 1, 3)) + np.sin(ph)[..., None] * rng.normal(size=(1, 1, 3)))
            P_r += 0.3 * (np.cos(ph)[..., None] * rng.normal(size=(1, 1, 3)) + np.sin(ph)[..., None] * rng.normal(size=(1, 1, 3)))
        n_r /= np.linalg.norm(n_r, axis=-1, keepdims=True)
        seeds.append(('random_2D', n_r, P_r, [0.8 * p_star, 1.3 * p_star]))

        best = {'f': 1e9}
        all_runs = []
        for sname, n0, P0v, L0 in seeds:
            r = sv.optimize(n0, P0v, L0, maxiter=500, gtol=1e-8,
                            L_bounds=[(max(2.0, 0.1 * p_star), 5.0 * p_star)] * 2)
            f_up = upsample_eval(sv, r['n'], r['P'], r['L'])
            all_runs.append({'seed': sname, 'f': r['f'], 'f_upsampled_2x': f_up, 'L': r['L'],
                             'diff_vs_NPT': r['f'] - st_npt['f_NPT'],
                             'diff_up_vs_NPT': f_up - st_npt['f_NPT'], 'grad_inf': r['grad_inf']})
            if r['f'] < best['f']:
                best = all_runs[-1]
        results[plane_name] = {'best': best, 'runs': all_runs}
    return results


def system_size_independence_test(params, st_npt, Nz_per_pitch=32):
    """Verify pitch locks to material p* independent of periodic box size L_z (incl. incommensurate!)."""
    print("\n=== System-Size Independence Test (fixed L_z, unrestricted 1D fields) ===")
    p_star = st_npt['pitch']
    th_s, P0_s = st_npt['theta'], st_npt['P0']
    rng = np.random.default_rng(303)
    rows = []
    for mult in [1.0, 2.0, 3.0, 4.0, 2.5, 5.5, 10.3]:
        Lz = mult * p_star
        Nz = int(round(max(65, Nz_per_pitch * np.ceil(mult))))
        Nz = min(Nz, 385)
        if Nz % 2 == 0:
            Nz += 1
        sv = PeriodicSolver((Nz,), (2,), params, fix_L=[Lz])
        z = np.linspace(0, Lz, Nz, endpoint=False)
        # Seed with a slightly distorted helix near material wavevector q* rounded to nearest integer winding m_seed
        m_expected = max(1, int(round(mult)))
        q_seed = 2.0 * np.pi * m_expected / Lz
        ang = q_seed * z
        n0 = np.stack([np.sin(th_s) * np.cos(ang), np.sin(th_s) * np.sin(ang), np.full(Nz, np.cos(th_s))], axis=-1)
        n0 += 0.2 * rng.normal(size=(Nz, 3))
        n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
        P0v = P0_s * np.stack([np.sin(ang), -np.cos(ang), np.zeros(Nz)], axis=-1) + 0.1 * rng.normal(size=(Nz, 3))
        r = sv.optimize(n0, P0v, [Lz], maxiter=600, gtol=1e-9)
        # Extract dominant Fourier mode of P_x + i P_y
        Pxy = r['P'][..., 0] + 1j * r['P'][..., 1]
        spec = np.abs(np.fft.fft(Pxy))
        k_idx = int(np.argmax(spec))
        m_found = k_idx if k_idx <= Nz // 2 else Nz - k_idx
        p_found = Lz / m_found if m_found > 0 else float('inf')
        row = {
            'Lz_over_pstar': mult, 'Nz': Nz, 'm_found': m_found,
            'p_found_over_pstar': float(p_found / p_star),
            'f': r['f'], 'f_minus_fNPT': float(r['f'] - st_npt['f_NPT']),
            'grad_inf': r['grad_inf'],
        }
        rows.append(row)
        print(f"  L_z/p*={mult:4.1f} (Nz={Nz:3d}): m={m_found:2d}, p/p*={p_found/p_star:.4f}, "
              f"f-f_NPT={r['f']-st_npt['f_NPT']:.3e}, |g|={r['grad_inf']:.2e}")
    return rows


def scan_nsb_vs_npt_vs_e3():
    """Map exact competition between wall-free N_PT and wall-bearing N_SB across bend flexo e3."""
    print("\n=== Crossover Scan: Wall-Free N_PT vs Wall-Bearing N_SB vs e3 (K1=K2=K3=1, mu_perp=-1, eps=1) ===")
    base = dict(K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
                kap1=1.0, kap2=1.0, e1=0.0, e3=0.1, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0)
    rows = []
    for K1v in [1.0, 3.0]:
        for e3v in [0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0]:
            p = dict(base, K1=K1v, e3=e3v)
            st = solve_npt_state(p)
            # Optimize planar N_SB at Nz = 64 with multi-start L
            Nz = 65
            p_star = st['pitch']
            f_nbf = -0.25
            best_sb = f_nbf
            best_L = None
            ang = 2 * np.pi * np.linspace(0, 1.0, Nz, endpoint=False)
            for L_fac in [0.3, 0.7, 1.5]:
                L0 = max(3.0, L_fac * p_star)
                th = 0.6 * np.sin(ang)
                n0 = np.stack([np.sin(th), np.zeros(Nz), np.cos(th)], axis=-1)
                Px = np.tanh(3.0 * np.cos(ang))
                P0v = np.stack([Px, np.zeros(Nz), np.zeros(Nz)], axis=-1)
                sv = PeriodicSolver((Nz,), (2,), p)
                def obj_p(x):
                    m, P, L = sv.unpack(x)
                    m = m.copy(); P = P.copy()
                    m[..., 1] = 0.0; P[..., 1] = 0.0
                    ft, _, dm, dP, gL = sv.eval_and_grad(m, P, L)
                    dm[..., 1] = 0.0; dP[..., 1] = 0.0
                    return ft, np.concatenate([dm.ravel(), dP.ravel(), gL * L])
                bnds = [(None, None)] * (6 * Nz) + [(np.log(1.5), np.log(max(50.0, 10.0 * p_star)))]
                res = minimize(obj_p, sv.pack(n0, P0v, [L0]), jac=True, method='L-BFGS-B', bounds=bnds,
                               options={'maxiter': 800, 'ftol': 1e-15, 'gtol': 1e-8})
                m, P, L = sv.unpack(res.x)
                m[..., 1] = 0.0; P[..., 1] = 0.0
                n = m / np.linalg.norm(m, axis=-1, keepdims=True)
                _, f_ph, _, _, _ = sv.eval_and_grad(n, P, L, pen_norm=0.0)
                if f_ph < best_sb:
                    best_sb = float(f_ph)
                    best_L = float(L[0])
            winner = 'NPT' if st['f_NPT'] < best_sb - 1e-9 else 'NSB'
            row = {
                'K1': K1v, 'e3': e3v, 'pitch_NPT': st['pitch'],
                'f_NPT': st['f_NPT'], 'f_NSB': best_sb, 'f_NbF': f_nbf,
                'f_NSB_minus_f_NPT': best_sb - st['f_NPT'], 'L_NSB': best_L, 'winner': winner,
            }
            rows.append(row)
            print(f"  K1={K1v:.1f}, e3={e3v:.2f}: p*={st['pitch']:7.2f}, f_NPT={st['f_NPT']:.7f}, "
                  f"f_NSB={best_sb:.7f}, dF(SB-PT)={best_sb-st['f_NPT']:+.3e} => {winner}")
    return rows


def main():
    t0 = time.time()
    primary = dict(
        K1=1.0, K2=1.0, K3=1.0, mu_par=1.0, mu_perp=-1.0, nu=1.0, nu_a=0.0,
        kap1=1.0, kap2=1.0, e1=0.0, e3=0.05, eps_perp=1.0, eta_eps=0.0, inv_lamD2=0.0
    )
    print("=== [1] Finite-difference gradient check (2D + isotropic FFT electrostatics + d/dL) ===")
    grad_err = fd_gradient_check(primary)

    st_p = solve_npt_state(primary)
    print(f"\n=== [2] 1D Nonlinear Competitors (primary: e3=0.05, pitch={st_p['pitch']:.3f} xi_P, f_NPT={st_p['f_NPT']:.8f}) ===")
    comp_1d = run_1d_competitors(primary, st_p, Nz=65)
    for k, v in comp_1d.items():
        print(f"  {k:16s}: f={v['f']:.10f}, f_up2x={v['f_upsampled_2x']:.10f}, f-f_NPT={v['f']-st_p['f_NPT']:+.3e}, L={v['L']:.3f}")

    # Grid convergence table for 1D N_PT and 1D N_SB (odd grids: Nyquist-free!)
    print("\n=== [3] Grid Convergence Table (1D odd Nz=17..257, Nyquist-free!) ===")
    p_sharp = dict(primary, e3=0.8)
    st_sh = solve_npt_state(p_sharp)
    conv_1d = []
    for Nz in [17, 33, 65, 129, 257]:
        r_pt = run_1d_competitors(primary, st_p, Nz=Nz)['NPT_1D']
        r_sh = run_1d_competitors(p_sharp, st_sh, Nz=Nz)
        row = {
            'Nz': Nz,
            'e3_0p05_fNPT_err': r_pt['err_vs_exact'],
            'e3_0p8_fNPT_err': r_sh['NPT_1D']['err_vs_exact'],
            'e3_0p8_fNSB': r_sh['NSB_1D_planar']['f'],
            'e3_0p8_fNSB_up2x': r_sh['NSB_1D_planar']['f_upsampled_2x'],
            'e3_0p8_LNSB': r_sh['NSB_1D_planar']['L'],
        }
        conv_1d.append(row)
        print(f"  Nz={Nz:3d}: e3=0.05 |f-f_ex|={abs(row['e3_0p05_fNPT_err']):.2e} | "
              f"e3=0.8 |f_PT-f_ex|={abs(row['e3_0p8_fNPT_err']):.2e}, f_SB={row['e3_0p8_fNSB']:.10f} (up2x={row['e3_0p8_fNSB_up2x']:.10f}, L={row['e3_0p8_LNSB']:.3f})")

    # 2D nonlinear competitors + grid convergence (odd grids: 17^2, 25^2, 33^2, 49^2!)
    print("\n=== [4] 2D Nonlinear Competitors (odd grids, Nyquist-free!) ===")
    comp_2d = {}
    for label, p2d, N2d in [('e3_0p05_N25', primary, 25), ('e3_0p2_N25', dict(primary, e3=0.2), 25), ('e3_0p05_N33', primary, 33)]:
        st2 = solve_npt_state(p2d)
        c2 = run_2d_competitors(p2d, st2, N2d=N2d)
        comp_2d[label] = {'f_NPT': st2['f_NPT'], 'pitch': st2['pitch'], **c2}
        print(f"  {label} (f_NPT={st2['f_NPT']:.8f}): "
              f"xz_best={c2['2D_xz']['best']['f']:.8f} (up2x={c2['2D_xz']['best']['f_upsampled_2x']:.8f}, {c2['2D_xz']['best']['seed']}, dF={c2['2D_xz']['best']['diff_vs_NPT']:+.2e}), "
              f"xy_best={c2['2D_xy']['best']['f']:.8f} (up2x={c2['2D_xy']['best']['f_upsampled_2x']:.8f}, {c2['2D_xy']['best']['seed']}, dF={c2['2D_xy']['best']['diff_vs_NPT']:+.2e})")

    # Extra refined 2D check at N=49^2 (odd grid, one size beyond relied-upon N=33^2!)
    st_p2 = solve_npt_state(primary)
    sv49 = PeriodicSolver((49, 49), (0, 2), primary)
    u49 = np.linspace(0, 1.0, 49, endpoint=False)
    U49, V49 = np.meshgrid(u49, u49, indexing='ij')
    a1, a2 = 2 * np.pi * U49, 2 * np.pi * V49
    n_p49 = np.stack([np.sin(st_p2['theta']) * np.cos(a2), np.sin(st_p2['theta']) * np.sin(a2), np.full_like(a2, np.cos(st_p2['theta']))], axis=-1)
    n_p49 += 0.25 * np.stack([np.sin(a1) * np.cos(a2), np.cos(a1) * np.sin(a2), 0.5 * np.sin(a1 + a2)], axis=-1)
    n_p49 /= np.linalg.norm(n_p49, axis=-1, keepdims=True)
    P_p49 = st_p2['P0'] * np.stack([np.sin(a2), -np.cos(a2), np.zeros_like(a2)], axis=-1)
    P_p49 += 0.25 * st_p2['P0'] * np.stack([np.cos(a1) * np.sin(a2), np.sin(a1) * np.cos(a2), 0.5 * np.cos(a1 - a2)], axis=-1)
    r49 = sv49.optimize(n_p49, P_p49, [st_p2['pitch'], st_p2['pitch']], maxiter=400, gtol=1e-8,
                        L_bounds=[(0.1 * st_p2['pitch'], 5.0 * st_p2['pitch'])] * 2)
    f49_up = upsample_eval(sv49, r49['n'], r49['P'], r49['L'])
    print(f"  2D_xz N=49^2 refined check (perturbed_NPT): f={r49['f']:.10f}, up2x={f49_up:.10f}, dF={r49['f']-st_p2['f_NPT']:+.3e}, L={r49['L']}")

    # Size independence test
    size_rows = system_size_independence_test(primary, st_p)

    # Crossover scan vs e3
    crossover = scan_nsb_vs_npt_vs_e3()

    out = {
        'grad_fd_rel_err': grad_err,
        'primary_state': st_p,
        'comp_1d_primary': comp_1d,
        'conv_1d': conv_1d,
        'comp_2d': comp_2d,
        'comp_2d_N49_refined': {'f': r49['f'], 'f_upsampled_2x': f49_up, 'dF': r49['f'] - st_p2['f_NPT'], 'L': r49['L'], 'grad_inf': r49['grad_inf']},
        'size_independence': size_rows,
        'crossover_NSB_vs_NPT': crossover,
        'elapsed_s': float(time.time() - t0),
    }
    out_path = os.path.join(OUT_DIR, "nonlinear_competitors_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
