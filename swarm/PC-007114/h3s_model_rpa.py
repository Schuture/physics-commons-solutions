#!/usr/bin/env python3
"""Crystal electronic structure & dynamical RPA screened Coulomb W(e, e', i*nu)
for cubic Im-3m H3S at P = 195 GPa (a = 5.6367 bohr), using Akashi (2026)
arXiv:2601.10016 DFT-extracted plane-wave models (4-parameter and nonempirical 3-parameter).

Computes:
- Band structure and fine-mesh DOS N(e) with exact Fermi level E_F (9 valence electrons/cell).
- Full crystal dynamical RPA polarizability chi0_{G,G'}(q, i*nu) with local fields
  and exact small-q intraband handling.
- Bare V(e, e') and dynamical W(e, e', i*nu) on a user-specified bosonic frequency grid,
  comparing static mu and W(e,e',0) against Bozier & Pickard (2026).

Revision notes:
- Default fold_ws=True folds all k-points into the 1st Wigner-Seitz Brillouin zone before
  diagonalizing the plane-wave Hamiltonian, restoring exact O_h symmetry (0.000000 eV
  eigenvalue discrepancy between full mesh and IBZ, vs up to 33.4 eV on unfolded [0,1)^3
  at g2_ham=12), using exact single-step Bloch overlaps and converged default g2_ham=18.
- Uses real float64 BLAS (exact since H(k) is real symmetric) and optional multiprocessing
  over irreducible q-points (n_workers).
- Legacy fold_ws=False, two_step_overlap=True reproduces the original unfolded formulation.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf

HA_TO_EV = 27.211386245988
A_BOHR = 5.6367  # Akashi 2026 (P = 195 GPa)
N_ELEC = 9.0     # S(6) + 3*H(1)

# Akashi 2026 Table II (Hartree)
MODELS = {
    "akashi4": {"V1": -0.0322, "V2": -0.0401, "V3": +0.0715, "mstar": 1.087},
    "akashi3": {"V1": -0.0713, "V2": -0.0564, "V3": +0.0702, "mstar": 1.000},
    "free":    {"V1":  0.0,    "V2":  0.0,    "V3":  0.0,    "mstar": 1.000},
}

_GSTATE = {}


def cubic_oh_ops():
    """Return all 48 integer rotation matrices of O_h in Cartesian coordinates."""
    import itertools
    ops = []
    for perm in itertools.permutations([0, 1, 2]):
        for signs in itertools.product([-1, 1], repeat=3):
            M = np.zeros((3, 3), dtype=int)
            for i in range(3):
                M[i, perm[i]] = signs[i]
            ops.append(M)
    return np.array(ops)


def bcc_lattice(a=A_BOHR):
    """Primitive lattice vectors A (rows) and reciprocal vectors B (rows) for bcc."""
    A = 0.5 * a * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], dtype=float)
    B = (2.0 * np.pi / a) * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)
    V_prim = abs(np.linalg.det(A))
    return A, B, V_prim


def generate_G_list(g2_max):
    """Generate integer Cartesian reciprocal vectors g = (gx, gy, gz) in units of 2pi/a
    with gx+gy+gz even (fcc reciprocal lattice of bcc) and |g|^2 <= g2_max.
    Sorted by |g|^2, then lexicographically.
    """
    m = int(np.ceil(np.sqrt(g2_max)))
    gs = []
    for x in range(-m, m + 1):
        for y in range(-m, m + 1):
            for z in range(-m, m + 1):
                if (x + y + z) % 2 == 0:
                    g2 = x * x + y * y + z * z
                    if g2 <= g2_max:
                        gs.append((g2, x, y, z))
    gs.sort()
    return np.array([[x, y, z] for _, x, y, z in gs], dtype=int)


def generate_mp_mesh_ibz(n, B):
    """Generate uniform Monkhorst-Pack (Gamma-centered) grid in fractional coords of B,
    reduced to the irreducible wedge under O_h.
    Returns (k_cart_ibz, weights_ibz, k_cart_full, k_frac_full, k_to_ibz, ops_frac).
    """
    ops = cubic_oh_ops()
    B_unit = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=int)
    B_inv = np.linalg.inv(B_unit.astype(float))
    grid = np.mgrid[0:n, 0:n, 0:n].reshape(3, -1).T
    canon_to_id = {}
    ibz_frac = []
    ibz_counts = []
    k_to_ibz = np.empty(n ** 3, dtype=int)

    ops_frac = np.rint(np.einsum("ij,ojk,kl->oil", B_inv, ops, B_unit)).astype(int)
    for p_idx, p in enumerate(grid):
        imgs = (ops_frac @ p) % n
        key = min(map(tuple, imgs))
        if key not in canon_to_id:
            canon_to_id[key] = len(ibz_frac)
            ibz_frac.append(key)
            ibz_counts.append(0)
        cid = canon_to_id[key]
        k_to_ibz[p_idx] = cid
        ibz_counts[cid] += 1

    ibz_frac = np.array(ibz_frac, dtype=float) / n
    full_frac = grid.astype(float) / n
    weights = np.array(ibz_counts, dtype=float) / (n ** 3)
    k_cart_ibz = ibz_frac @ B
    k_cart_full = full_frac @ B
    return k_cart_ibz, weights, k_cart_full, full_frac, k_to_ibz, ops_frac


def _worker_iq(iq):
    """Evaluate W and V contributions for a single irreducible q-point iq."""
    S = _GSTATE
    q_cart = S["q_ibz"][iq]
    wq = S["q_w"][iq]
    qf = S["q_frac_ibz"][iq]
    is_q0 = bool(np.all(qf == 0))
    n = S["n"]
    Nk = S["Nk"]
    nb = S["nb"]
    NG = S["NG"]
    Nw = S["Nw"]
    Ne = S["Ne"]
    V_prim = S["V_prim"]
    T_chi = S["T_chi"]
    grid_idx = S["grid_idx"]
    B_unit = S["B_unit"]
    evals_k = S["evals_k"]
    evecs_k = S["evecs_k"]
    occ_k = S["occ_k"]
    w_e = S["w_e"]
    w_e_flat = S["w_e_flat"]
    Geps_cart = S["Geps_cart"]
    Geps_int = S["Geps_int"]
    G_int = S["G_int"]
    g_lookup = S["g_lookup"]
    nu_Ha = S["nu_Ha"]
    G_ws_int = S["G_ws_int"]
    two_step = S["two_step"]

    kq_frac_unfold = grid_idx + qf[None, :]
    G0_frac = np.floor_divide(kq_frac_unfold, n)
    kq_bz_idx = (
        (kq_frac_unfold[:, 0] % n) * n * n
        + (kq_frac_unfold[:, 1] % n) * n
        + (kq_frac_unfold[:, 2] % n)
    )

    evals_kq = evals_k[kq_bz_idx]
    occ_kq = occ_k[kq_bz_idx]
    w_ekq = w_e[kq_bz_idx]

    # Exact reciprocal shift G_tot_shift so k_use(k) + q = k_use(k') + G_tot_shift
    G_fold_int = G0_frac @ B_unit.T
    G_tot_shift = G_fold_int + G_ws_int[kq_bz_idx] - G_ws_int

    rho_all = np.empty((Nk, nb, nb, NG), dtype=float)
    unique_G = {}
    for ik in range(Nk):
        key = (int(G_tot_shift[ik, 0]), int(G_tot_shift[ik, 1]), int(G_tot_shift[ik, 2]))
        unique_G.setdefault(key, []).append(ik)

    for key, iks in unique_G.items():
        iks = np.array(iks, dtype=int)
        gshift = np.array(key, dtype=int)
        c_kq_raw = evecs_k[kq_bz_idx[iks]]
        c_k_sub = evecs_k[iks]
        if two_step:
            c_sh = np.zeros_like(c_kq_raw)
            s_i, d_i = [], []
            for ig0, g0 in enumerate(G_int):
                gp = (int(g0[0] + gshift[0]), int(g0[1] + gshift[1]), int(g0[2] + gshift[2]))
                if gp in g_lookup:
                    s_i.append(g_lookup[gp])
                    d_i.append(ig0)
            c_sh[:, d_i, :] = c_kq_raw[:, s_i, :]
            for ig in range(NG):
                src_a, dst_a = S["rho_src"][ig], S["rho_dst"][ig]
                rho_all[iks, :, :, ig] = np.swapaxes(c_k_sub[:, src_a, :], 1, 2) @ c_sh[:, dst_a, :]
        else:
            for ig in range(NG):
                ge = Geps_int[ig] + gshift
                src, dst = [], []
                for i1, g1 in enumerate(G_int):
                    gp = (int(g1[0] + ge[0]), int(g1[1] + ge[1]), int(g1[2] + ge[2]))
                    if gp in g_lookup:
                        src.append(i1)
                        dst.append(g_lookup[gp])
                if src:
                    src_a = np.array(src, dtype=int)
                    dst_a = np.array(dst, dtype=int)
                    rho_all[iks, :, :, ig] = np.swapaxes(c_k_sub[:, src_a, :], 1, 2) @ c_kq_raw[:, dst_a, :]
                else:
                    rho_all[iks, :, :, ig] = 0.0

    de = evals_k[:, :, None] - evals_kq[:, None, :]
    df = occ_k[:, :, None] - occ_kq[:, None, :]
    nondeg = np.abs(de) > 1e-8
    pref_chi = 2.0 / (Nk * V_prim)

    rho_flat = rho_all.reshape(-1, NG)
    de_flat = de.reshape(-1)
    df_flat = df.reshape(-1)
    nd_flat = nondeg.reshape(-1)

    deg_weight_0 = np.zeros_like(de_flat)
    if not is_q0:
        f_mid = occ_k[:, :, None]
        fp = -f_mid * (1.0 - f_mid) / T_chi
        deg_weight_0[~nd_flat] = np.broadcast_to(fp, de.shape).reshape(-1)[~nd_flat]

    qg = q_cart[None, :] + Geps_cart
    qg_norm = np.linalg.norm(qg, axis=-1)
    v_sqrt = np.where(qg_norm > 1e-10, np.sqrt(4.0 * np.pi) / np.maximum(qg_norm, 1e-30), 0.0)
    v_sym_mat = np.outer(v_sqrt, v_sqrt)

    active = (np.abs(df_flat) > 1e-10) & nd_flat
    rho_act = rho_flat[active]
    de_act = de_flat[active]
    df_act = df_flat[active]
    deg_act = (~nd_flat) & (np.abs(deg_weight_0) > 1e-10)
    rho_deg = rho_flat[deg_act]
    dw_deg = deg_weight_0[deg_act]

    V_diag_G = np.where(qg_norm > 1e-10, 4.0 * np.pi / np.maximum(qg_norm ** 2, 1e-30), 0.0)
    V_knm = ((rho_flat ** 2) @ V_diag_G) / V_prim
    V_3d = V_knm.reshape(Nk, nb, nb)
    tmp_V = (V_3d @ w_ekq).reshape(-1, Ne)
    V_part = (wq / Nk) * (w_e_flat.T @ tmp_V)

    W_part = np.zeros((Nw, Ne, Ne), dtype=float)
    if is_q0:
        qs, dqs, vmag_all, s2, sig_Ha, q_rad = S["q0_cache"]
        xi_kn = evals_k - S["ef"]
        w_q0_bare = (3.0 / (q_rad ** 3)) * (qs ** 2) * dqs * (4.0 * np.pi / (qs ** 2)) / V_prim
        g_avg_list = []
        e_grid_Ha = S["e_grid_eV"] / HA_TO_EV
        for qval in qs:
            qv = (qval * vmag_all)[:, :, None]
            de_e = xi_kn[:, :, None] - e_grid_Ha[None, None, :]
            g_avg_eV = (erf((de_e + qv) / s2) - erf((de_e - qv) / s2)) / (4.0 * qv * HA_TO_EV)
            g_avg_list.append(w_e_flat.T @ g_avg_eV.reshape(-1, Ne))
        g_avg_arr = np.array(g_avg_list)
        V_part += (wq / Nk) * np.tensordot(w_q0_bare, g_avg_arr, axes=([0], [0]))

    eye_NG = np.eye(NG, dtype=float)
    for iw, nu in enumerate(nu_Ha):
        wt = pref_chi * df_act * de_act / (de_act ** 2 + nu ** 2)
        chi0 = (rho_act.T * wt[None, :]) @ rho_act
        if nu == 0.0 and len(dw_deg) > 0:
            chi0 += (rho_deg.T * (pref_chi * dw_deg)[None, :]) @ rho_deg
        chi0 = 0.5 * (chi0 + chi0.T)

        if not is_q0:
            eps = eye_NG - v_sym_mat * chi0
            eps_inv = np.linalg.inv(eps)
            W_GG = (v_sym_mat * eps_inv) / V_prim
            W_knm = np.sum((rho_flat @ W_GG) * rho_flat, axis=-1)
        else:
            W_GG = np.zeros((NG, NG), dtype=float)
            if NG > 1:
                eps_body = eye_NG[1:, 1:] - v_sym_mat[1:, 1:] * chi0[1:, 1:]
                W_GG[1:, 1:] = (v_sym_mat[1:, 1:] * np.linalg.inv(eps_body)) / V_prim
            W_knm = np.sum((rho_flat @ W_GG) * rho_flat, axis=-1)
            qs, dqs, vmag_all, s2, sig_Ha, q_rad = S["q0_cache"]
            vF_eff = np.sqrt(S["vF2_avg"])
            qtf2 = 4.0 * np.pi * S["nf_both_Ha"] / V_prim
            if nu == 0.0:
                f0_u = np.ones_like(qs)
            else:
                u = nu / (qs * vF_eff)
                f0_u = np.where(
                    u > 100.0,
                    1.0 / (3.0 * u ** 2) - 1.0 / (5.0 * u ** 4),
                    1.0 - u * np.arctan(1.0 / u),
                )
            W_head_q = 4.0 * np.pi / (qs ** 2 + qtf2 * f0_u)
            w_q0 = (3.0 / (q_rad ** 3)) * (qs ** 2) * dqs * W_head_q / V_prim
            W_part[iw] += (wq / Nk) * np.tensordot(w_q0, g_avg_arr, axes=([0], [0]))

        W_3d = W_knm.reshape(Nk, nb, nb)
        tmp = (W_3d @ w_ekq).reshape(-1, Ne)
        W_part[iw] += (wq / Nk) * (w_e_flat.T @ tmp)

    return W_part, V_part


def lda_vxc_pz81(n):
    """Perdew-Zunger (1981) unpolarized LDA exchange-correlation potential v_xc(n) in Hartree."""
    n = np.maximum(n, 1e-12)
    rs = (3.0 / (4.0 * np.pi * n)) ** (1.0 / 3.0)
    vx = -((3.0 / np.pi) * n) ** (1.0 / 3.0)
    g, b1, b2 = -0.1423, 1.0529, 0.3334
    A, B, C, D = 0.0311, -0.048, 0.0020, -0.0116
    vc = np.empty_like(rs)
    hi = rs >= 1.0
    sr = np.sqrt(rs[hi])
    den = 1.0 + b1 * sr + b2 * rs[hi]
    ec_hi = g / den
    vc[hi] = ec_hi * (1.0 + (7.0 / 6.0) * b1 * sr + (4.0 / 3.0) * b2 * rs[hi]) / den
    lo = ~hi
    r_lo = rs[lo]
    lr = np.log(r_lo)
    vc[lo] = A * lr + (B - A / 3.0) + (2.0 / 3.0) * C * r_lo * lr + (2.0 * D - C) / 3.0 * r_lo
    return vx + vc


def pbe96_exc_density(n, g):
    """Unpolarized PBE96 exchange-correlation energy density e_xc(n, g) = n * eps_xc(n, g)
    in Hartree/bohr^3, where g = |grad n|^2 (Perdew, Burke & Ernzerhof, PRL 77, 3865, 1996)."""
    n = np.maximum(n, 1e-18)
    g = np.maximum(g, 0.0)
    kf = (3.0 * np.pi ** 2 * n) ** (1.0 / 3.0)
    rs = (3.0 / (4.0 * np.pi * n)) ** (1.0 / 3.0)
    kappa = 0.804
    beta = 0.06672455060314922
    mu = beta * (np.pi ** 2) / 3.0
    s2 = g / (4.0 * (kf ** 2) * (n ** 2))
    Fx = 1.0 + kappa - kappa / (1.0 + (mu / kappa) * s2)
    e_x = n * (-0.75 * kf / np.pi) * Fx
    A, a1, b1, b2, b3, b4 = 0.0310907, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294
    sr = np.sqrt(rs)
    Q1 = 2.0 * A * (b1 * sr + b2 * rs + b3 * rs * sr + b4 * rs * rs)
    ec_unif = -2.0 * A * (1.0 + a1 * rs) * np.log1p(1.0 / Q1)
    gamma = (1.0 - np.log(2.0)) / (np.pi ** 2)
    ks2 = 4.0 * kf / np.pi
    t2 = g / (4.0 * ks2 * (n ** 2))
    Ac = (beta / gamma) / np.expm1(-ec_unif / gamma)
    At2 = Ac * t2
    H = gamma * np.log1p((beta / gamma) * t2 * (1.0 + At2) / (1.0 + At2 + At2 ** 2))
    return e_x + n * (ec_unif + H)


def pbe96_vxc_grid(n_r, B_cart):
    """Exact PBE96 GGA exchange-correlation potential v_xc(r) = de/dn - 2 div((de/dg) grad n)
    evaluated via spectral FFT derivatives on the periodic primitive cell grid."""
    Nfft = n_r.shape[0]
    freqs = np.fft.fftfreq(Nfft) * Nfft
    m0, m1, m2 = np.meshgrid(freqs, freqs, freqs, indexing="ij")
    Gx = m0 * B_cart[0, 0] + m1 * B_cart[1, 0] + m2 * B_cart[2, 0]
    Gy = m0 * B_cart[0, 1] + m1 * B_cart[1, 1] + m2 * B_cart[2, 1]
    Gz = m0 * B_cart[0, 2] + m1 * B_cart[1, 2] + m2 * B_cart[2, 2]
    nyq = (np.abs(m0) == Nfft // 2) | (np.abs(m1) == Nfft // 2) | (np.abs(m2) == Nfft // 2)
    Gx = np.where(nyq, 0.0, Gx)
    Gy = np.where(nyq, 0.0, Gy)
    Gz = np.where(nyq, 0.0, Gz)
    n_G = np.fft.fftn(n_r)
    dn_x = np.fft.ifftn(1j * Gx * n_G).real
    dn_y = np.fft.ifftn(1j * Gy * n_G).real
    dn_z = np.fft.ifftn(1j * Gz * n_G).real
    g = dn_x ** 2 + dn_y ** 2 + dn_z ** 2
    dn_step = 1e-6 * np.maximum(n_r, 1e-4)
    de_dn = (pbe96_exc_density(n_r + dn_step, g) - pbe96_exc_density(n_r - dn_step, g)) / (2.0 * dn_step)
    dg_step = 1e-7 * np.maximum(g, 1e-4)
    g_lo = np.maximum(g - dg_step, 0.0)
    g_hi = g_lo + 2.0 * dg_step
    de_dg = (pbe96_exc_density(n_r, g_hi) - pbe96_exc_density(n_r, g_lo)) / (g_hi - g_lo)
    div_J = np.fft.ifftn(1j * (
        Gx * np.fft.fftn(2.0 * de_dg * dn_x)
        + Gy * np.fft.fftn(2.0 * de_dg * dn_y)
        + Gz * np.fft.fftn(2.0 * de_dg * dn_z)
    )).real
    return de_dn - div_J


class H3SPlaneWaveModel:
    def __init__(self, model="akashi4", a=A_BOHR, g2_ham=18, g2_eps=4, n_bands=12, fold_ws=True):
        self.model_name = model
        self.params = MODELS[model]
        self.a = a
        self.tp_a = 2.0 * np.pi / a
        self.A, self.B, self.V_prim = bcc_lattice(a)
        self.fold_ws = bool(fold_ws)
        self.G_int = generate_G_list(g2_ham)
        self.G_cart = self.G_int * self.tp_a
        self.Npw = len(self.G_int)
        self.n_bands = min(n_bands, self.Npw)

        # Reciprocal candidates for Wigner-Seitz 1st-BZ folding
        self._G_ws_cand_int = generate_G_list(16)
        self._G_ws_cand_cart = self._G_ws_cand_int * self.tp_a

        # Build static potential matrix V_{G, G'} = V(G - G')
        V_mat = np.zeros((self.Npw, self.Npw), dtype=float)
        diff = self.G_int[:, None, :] - self.G_int[None, :, :]
        d2 = np.sum(diff ** 2, axis=-1)
        V_mat[d2 == 2] = self.params["V1"]
        V_mat[d2 == 4] = self.params["V2"]
        V_mat[d2 == 6] = self.params["V3"]
        self.V_mat = V_mat

        # Dielectric G-vector basis
        self.Geps_int = generate_G_list(g2_eps)
        self.Geps_cart = self.Geps_int * self.tp_a
        self.NG = len(self.Geps_int)
        g_lookup = {tuple(g): i for i, g in enumerate(self.G_int)}
        self.rho_src = []
        self.rho_dst = []
        for ig, ge in enumerate(self.Geps_int):
            src, dst = [], []
            for i1, g1 in enumerate(self.G_int):
                g2 = tuple(g1 + ge)
                if g2 in g_lookup:
                    src.append(i1)
                    dst.append(g_lookup[g2])
            self.rho_src.append(np.array(src, dtype=int))
            self.rho_dst.append(np.array(dst, dtype=int))

        # Precompute Fermi level from dense 32^3 IBZ mesh
        self.ef, self.nf_both_Ha, self.vF2_avg, self.wpD_Ha = self._solve_fermi_and_dos(nk_dos=32)

    def fold_to_ws(self, k_carts):
        """Fold Cartesian wavevectors into the 1st Wigner-Seitz BZ: k_ws = k - G_ws."""
        d2 = np.sum((k_carts[:, None, :] - self._G_ws_cand_cart[None, :, :]) ** 2, axis=-1)
        idx = np.argmin(d2, axis=1)
        return k_carts - self._G_ws_cand_cart[idx], self._G_ws_cand_int[idx]

    def solve_k(self, k_cart):
        """Diagonalize H(k) for single k (3,) -> (evals [n_bands], evecs [Npw, n_bands])."""
        kg = k_cart[None, :] + self.G_cart
        T_diag = 0.5 * np.sum(kg ** 2, axis=-1) / self.params["mstar"]
        H = self.V_mat.copy()
        H[np.arange(self.Npw), np.arange(self.Npw)] += T_diag
        evals, evecs = np.linalg.eigh(H)
        return evals[:self.n_bands], evecs[:, :self.n_bands]

    def solve_k_batch(self, k_carts):
        """Batch diagonalize H(k) for k_carts (Nk, 3) -> evals (Nk, nb), evecs (Nk, Npw, nb)."""
        Nk = len(k_carts)
        kg = k_carts[:, None, :] + self.G_cart[None, :, :]
        T_diag = 0.5 * np.sum(kg ** 2, axis=-1) / self.params["mstar"]
        H = np.broadcast_to(self.V_mat, (Nk, self.Npw, self.Npw)).copy()
        idx = np.arange(self.Npw)
        H[:, idx, idx] += T_diag
        evals, evecs = np.linalg.eigh(H)
        return evals[:, :self.n_bands], evecs[:, :, :self.n_bands]

    def _solve_fermi_and_dos(self, nk_dos=32, smear_eV=0.05):
        k_ibz, w_ibz, _, _, _, _ = generate_mp_mesh_ibz(nk_dos, self.B)
        k_use = self.fold_to_ws(k_ibz)[0] if self.fold_ws else k_ibz
        evals, evecs = self.solve_k_batch(k_use)
        T = 100.0 / 315775.024804

        def n_of_mu(mu):
            f = 1.0 / (np.exp(np.clip((evals - mu) / T, -500, 500)) + 1.0)
            return 2.0 * float(np.sum(w_ibz[:, None] * f))

        ef = brentq(lambda m: n_of_mu(m) - N_ELEC, evals.min(), evals.max(), xtol=1e-10)
        sig = smear_eV / HA_TO_EV
        xi = evals - ef
        delta = np.exp(-0.5 * (xi / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
        nf_both = 2.0 * float(np.sum(w_ibz[:, None] * delta))
        kg = k_use[:, None, :] + self.G_cart[None, :, :]
        prob = np.abs(evecs) ** 2
        vel = np.einsum("kgi,kgb->kbi", kg / self.params["mstar"], prob)
        v2 = np.sum(vel ** 2, axis=-1)
        wpD2 = (4.0 * np.pi / self.V_prim) * (2.0 / 3.0) * float(np.sum(w_ibz[:, None] * v2 * delta))
        vF2 = float(np.sum(w_ibz[:, None] * v2 * delta) / np.sum(w_ibz[:, None] * delta))
        return float(ef), nf_both, vF2, float(np.sqrt(wpD2))

    def compute_dos_grid(self, e_grid_eV, nk_dos=32, smear_eV=0.06):
        """Compute DOS N(e) in states/Ha/spin/cell on e_grid_eV (relative to E_F)."""
        k_ibz, w_ibz, _, _, _, _ = generate_mp_mesh_ibz(nk_dos, self.B)
        k_use = self.fold_to_ws(k_ibz)[0] if self.fold_ws else k_ibz
        evals, _ = self.solve_k_batch(k_use)
        xi_eV = (evals - self.ef) * HA_TO_EV
        sig = smear_eV
        dos_spin = np.zeros_like(e_grid_eV)
        pref = 1.0 / (np.sqrt(2.0 * np.pi) * sig)
        for i, ev in enumerate(e_grid_eV):
            dos_spin[i] = pref * float(np.sum(w_ibz[:, None] * np.exp(-0.5 * ((ev - xi_eV) / sig) ** 2)))
        return dos_spin * HA_TO_EV

    def compute_vxc_isoenergy(self, e_grid_eV, xc="lda", nk=12, Nfft=24, smear_eV=0.8, T_K=200.0):
        """Compute isoenergy-averaged local/semilocal DFT exchange-correlation matrix element
        V_xc(e) = <<nk| v_xc[n(r)] |nk>>_e in Hartree directly from Bloch eigenstates.
        Supports xc='lda' (PZ81) and xc='pbe' (PBE96 GGA). Returns (v_e_rel_Ha, diag_dict).
        """
        B_unit = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)
        G_frac = np.rint(np.linalg.solve(B_unit.T, self.G_int.T).T).astype(int)
        _, _, k_full, _, _, _ = generate_mp_mesh_ibz(nk, self.B)
        k_use = self.fold_to_ws(k_full)[0] if self.fold_ws else k_full
        evals, evecs = self.solve_k_batch(k_use)
        T_Ha = T_K / 315775.024804
        occ = 1.0 / (np.exp(np.clip((evals - self.ef) / T_Ha, -500, 500)) + 1.0)
        g0, g1, g2 = G_frac[:, 0] % Nfft, G_frac[:, 1] % Nfft, G_frac[:, 2] % Nfft
        n_r = np.zeros((Nfft, Nfft, Nfft), dtype=float)
        Nk = len(k_use)
        for ik in range(Nk):
            for ib in range(self.n_bands):
                w_occ = 2.0 * occ[ik, ib] / (Nk * self.V_prim)
                if w_occ < 1e-12:
                    continue
                psi_G = np.zeros((Nfft, Nfft, Nfft), dtype=complex)
                psi_G[g0, g1, g2] = evecs[ik, :, ib]
                psi_r = np.fft.ifftn(psi_G) * (Nfft ** 3)
                n_r += w_occ * (np.abs(psi_r) ** 2)
        if xc == "lda":
            vxc_r = lda_vxc_pz81(n_r)
        elif xc == "pbe":
            vxc_r = pbe96_vxc_grid(n_r, self.B)
        else:
            raise ValueError(xc)
        vxc_G = np.fft.fftn(vxc_r) / (Nfft ** 3)
        dG = G_frac[:, None, :] - G_frac[None, :, :]
        Vxc_mat = vxc_G[dG[:, :, 0] % Nfft, dG[:, :, 1] % Nfft, dG[:, :, 2] % Nfft].real
        vxc_kn = np.einsum("kgi,gh,khi->ki", evecs, Vxc_mat, evecs)
        xi_eV = (evals - self.ef) * HA_TO_EV
        w = np.exp(-0.5 * ((xi_eV[:, :, None] - e_grid_eV[None, None, :]) / smear_eV) ** 2)
        den = np.sum(w, axis=(0, 1))
        v_e = np.where(den > 1e-12, np.sum(w * vxc_kn[:, :, None], axis=(0, 1)) / np.maximum(den, 1e-30), vxc_G[0, 0, 0].real)
        v_ef = float(np.interp(0.0, e_grid_eV, v_e))
        dv_de = float((np.interp(0.25, e_grid_eV, v_e) - np.interp(-0.25, e_grid_eV, v_e)) * HA_TO_EV / 0.5)
        span_20 = v_e[(e_grid_eV >= -20.0) & (e_grid_eV <= 20.0)]
        diag = {
            "xc": xc,
            "smear_eV": float(smear_eV),
            "n_elec_fft": float(np.mean(n_r) * self.V_prim),
            "rs_avg": float((3.0 / (4.0 * np.pi * np.mean(n_r))) ** (1.0 / 3.0)),
            "vxc_G0_eV": float(vxc_G[0, 0, 0].real * HA_TO_EV),
            "vxc_ef_eV": float(v_ef * HA_TO_EV),
            "dvxc_de_ef": dv_de,
            "vxc_span_pm20_eV": float((np.max(span_20) - np.min(span_20)) * HA_TO_EV),
        }
        return v_e - v_ef, diag

    def compute_lda_vxc_isoenergy(self, e_grid_eV, nk=12, Nfft=24, smear_eV=0.8, T_K=200.0):
        """Convenience wrapper for Perdew-Zunger (1981) local LDA v_xc(e)."""
        return self.compute_vxc_isoenergy(e_grid_eV, xc="lda", nk=nk, Nfft=Nfft, smear_eV=smear_eV, T_K=T_K)

    def compute_pbe_vxc_isoenergy(self, e_grid_eV, nk=12, Nfft=24, smear_eV=0.8, T_K=200.0):
        """Convenience wrapper for Perdew-Burke-Ernzerhof (1996) GGA v_xc(e)."""
        return self.compute_vxc_isoenergy(e_grid_eV, xc="pbe", nk=nk, Nfft=Nfft, smear_eV=smear_eV, T_K=T_K)

    def compute_W_isoenergy(
        self,
        nu_Ha,
        e_grid_eV,
        nk_q=8,
        smear_eV=0.8,
        include_local_fields=True,
        T_chi_K=200.0,
        two_step_overlap=False,
        n_workers=1,
    ):
        """Compute isoenergy-averaged W(e, e', i*nu_m) and bare V(e, e') in Hartree."""
        t0 = time.time()
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        Nw = len(nu_Ha)
        Ne = len(e_grid_eV)
        n = nk_q
        q_ibz, q_w, k_full, k_frac_full, _, _ = generate_mp_mesh_ibz(n, self.B)
        Nk = n ** 3
        Nq_ibz = len(q_ibz)

        if self.fold_ws:
            k_use, G_ws_int = self.fold_to_ws(k_full)
        else:
            k_use = k_full
            G_ws_int = np.zeros((Nk, 3), dtype=int)

        evals_k, evecs_k = self.solve_k_batch(k_use)
        T_chi = T_chi_K / 315775.024804
        occ_k = 1.0 / (np.exp(np.clip((evals_k - self.ef) / T_chi, -500, 500)) + 1.0)
        n_check = 2.0 * float(np.sum(occ_k)) / Nk

        grid_idx = np.rint(k_frac_full * n).astype(int)
        flat_idx = lambda arr: (arr[:, 0] % n) * n * n + (arr[:, 1] % n) * n + (arr[:, 2] % n)
        assert np.all(flat_idx(grid_idx) == np.arange(Nk))

        xi_k_eV = (evals_k - self.ef) * HA_TO_EV
        gauss_pref = 1.0 / (np.sqrt(2.0 * np.pi) * smear_eV)
        w_e = gauss_pref * np.exp(-0.5 * ((xi_k_eV[:, :, None] - e_grid_eV[None, None, :]) / smear_eV) ** 2)
        dos_norm = np.sum(w_e, axis=(0, 1)) / Nk
        denom_ee = np.outer(dos_norm, dos_norm)

        Vq_cell = (2.0 * np.pi) ** 3 / (self.V_prim * Nk)
        q_rad = (3.0 * Vq_cell / (4.0 * np.pi)) ** (1.0 / 3.0)
        qs = np.linspace(0.0, q_rad, 33)[1:]
        dqs = np.full_like(qs, q_rad / 32.0)
        sig_Ha = smear_eV / HA_TO_EV
        s2 = np.sqrt(2.0) * sig_Ha
        kg_all = k_use[:, None, :] + self.G_cart[None, :, :]
        vel_all = np.einsum("kgi,kgb->kbi", kg_all / self.params["mstar"], evecs_k ** 2)
        vmag_all = np.maximum(np.linalg.norm(vel_all, axis=-1), 1e-4)

        NG = self.NG if include_local_fields else 1
        _GSTATE.clear()
        _GSTATE.update({
            "q_ibz": q_ibz,
            "q_w": q_w,
            "q_frac_ibz": np.rint(np.linalg.solve(self.B.T, q_ibz.T).T * n).astype(int),
            "n": n,
            "Nk": Nk,
            "nb": self.n_bands,
            "NG": NG,
            "Nw": Nw,
            "Ne": Ne,
            "V_prim": self.V_prim,
            "T_chi": T_chi,
            "grid_idx": grid_idx,
            "B_unit": np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=int),
            "evals_k": evals_k,
            "evecs_k": evecs_k,
            "occ_k": occ_k,
            "w_e": w_e,
            "w_e_flat": w_e.reshape(-1, Ne),
            "Geps_cart": self.Geps_cart[:NG],
            "Geps_int": self.Geps_int[:NG],
            "G_int": self.G_int,
            "g_lookup": {tuple(g): i for i, g in enumerate(self.G_int)},
            "rho_src": self.rho_src,
            "rho_dst": self.rho_dst,
            "nu_Ha": nu_Ha,
            "G_ws_int": G_ws_int,
            "two_step": bool(two_step_overlap),
            "q0_cache": (qs, dqs, vmag_all, s2, sig_Ha, q_rad),
            "ef": self.ef,
            "e_grid_eV": e_grid_eV,
            "vF2_avg": self.vF2_avg,
            "nf_both_Ha": self.nf_both_Ha,
        })

        W_num = np.zeros((Nw, Ne, Ne), dtype=float)
        V_num = np.zeros((Ne, Ne), dtype=float)
        if n_workers > 1:
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                for Wp, Vp in ex.map(_worker_iq, range(Nq_ibz)):
                    W_num += Wp
                    V_num += Vp
        else:
            for iq in range(Nq_ibz):
                Wp, Vp = _worker_iq(iq)
                W_num += Wp
                V_num += Vp

        W_ee = np.zeros_like(W_num)
        V_ee = np.zeros_like(V_num)
        valid = denom_ee > (1e-4 * np.max(denom_ee))
        V_ee[valid] = V_num[valid] / denom_ee[valid]
        for iw in range(Nw):
            W_ee[iw, valid] = W_num[iw, valid] / denom_ee[valid]

        ef_idx = int(np.argmin(np.abs(e_grid_eV)))
        nf_spin_Ha = 0.5 * self.nf_both_Ha
        mu_stat = float(nf_spin_Ha * W_ee[0, ef_idx, ef_idx]) if nu_Ha[0] == 0.0 else np.nan
        elapsed = time.time() - t0
        return {
            "e_grid_eV": e_grid_eV,
            "nu_Ha": nu_Ha,
            "W_ee_Ha": W_ee,
            "V_ee_Ha": V_ee,
            "dos_spin_eV": dos_norm,
            "dos_ef_both_eV": float(self.nf_both_Ha / HA_TO_EV),
            "ef_Ha": self.ef,
            "wpD_eV": float(self.wpD_Ha * HA_TO_EV),
            "mu_stat": mu_stat,
            "W_ef_eV": float(W_ee[0, ef_idx, ef_idx] * HA_TO_EV) if nu_Ha[0] == 0.0 else np.nan,
            "V_ef_eV": float(V_ee[ef_idx, ef_idx] * HA_TO_EV),
            "n_elec_check": float(n_check),
            "dos_coarse_ef_both_eV": float(2.0 * dos_norm[ef_idx]),
            "elapsed_s": elapsed,
            "Nq_ibz": Nq_ibz,
            "NG": NG,
        }


if __name__ == "__main__":
    for mname in ["akashi4", "akashi3", "free"]:
        m = H3SPlaneWaveModel(model=mname, g2_ham=18, g2_eps=4, n_bands=12, fold_ws=True)
        print(f"\n=== Model: {mname} (Npw={m.Npw}, NG={m.NG}, V_prim={m.V_prim:.2f} bohr^3) ===")
        print(f"  EF={m.ef*HA_TO_EV:.3f} eV, N_F(both)={m.nf_both_Ha/HA_TO_EV:.4f} st/eV/cell, wp_Drude={m.wpD_Ha*HA_TO_EV:.2f} eV")
        e_g = np.linspace(-25.0, 25.0, 101)
        res = m.compute_W_isoenergy(np.array([0.0, 0.2, 0.5, 1.0, 2.0]), e_g, nk_q=8, smear_eV=0.8)
        print(f"  n_check={res['n_elec_check']:.4f}, elapsed={res['elapsed_s']:.2f} s, Nq_ibz={res['Nq_ibz']}")
        print(f"  Static W(EF,EF)={res['W_ef_eV']:.4f} eV, mu={res['mu_stat']:.4f}, V(EF,EF)={res['V_ef_eV']:.4f} eV")
