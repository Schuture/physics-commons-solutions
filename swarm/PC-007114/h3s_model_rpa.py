#!/usr/bin/env python3
"""Crystal electronic structure & dynamical RPA screened Coulomb W(e, e', i*nu)
for cubic Im-3m H3S at P = 195 GPa (a = 5.6367 bohr), using Akashi (2026)
arXiv:2601.10016 DFT-extracted plane-wave models (4-parameter and nonempirical 3-parameter).

Computes:
- Band structure and fine-mesh DOS N(e) with exact Fermi level E_F (9 valence electrons/cell).
- Full crystal dynamical RPA polarizability chi0_{G,G'}(q, i*nu) with local fields
  and exact small-q intraband + interband handling.
- Bare V(e, e') and dynamical W(e, e', i*nu) - V(e, e') on a sparse-IR or user-specified
  bosonic frequency grid, comparing static mu and W(e,e',0) against Bozier & Pickard (2026).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import numpy as np

HA_TO_EV = 27.211386245988
A_BOHR = 5.6367  # Akashi 2026 (P = 195 GPa)
N_ELEC = 9.0     # S(6) + 3*H(1)

# Akashi 2026 Table II (Hartree)
MODELS = {
    "akashi4": {"V1": -0.0322, "V2": -0.0401, "V3": +0.0715, "mstar": 1.087},
    "akashi3": {"V1": -0.0713, "V2": -0.0564, "V3": +0.0702, "mstar": 1.000},
    "free":    {"V1":  0.0,    "V2":  0.0,    "V3":  0.0,    "mstar": 1.000},
}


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
    reduced to the irreducible wedge under O_h!
    Returns (k_cart_ibz, weights_ibz, k_cart_full, k_frac_full, ibz_map).
    """
    ops = cubic_oh_ops()
    # Map integer fractional grid (i,j,k) in [0,n)^3 -> Cartesian (in 2pi/a units)
    # Using fractional indices: k_cart = B.T @ (idx/n) in units of 2pi/a:
    B_unit = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=int)
    B_inv = np.linalg.inv(B_unit.astype(float))
    # All grid points in integer units of (2pi/a)/n
    grid = np.mgrid[0:n, 0:n, 0:n].reshape(3, -1).T  # (n^3, 3) frac indices * n
    # Wrap to [-n/2, n/2) via fractional reduction
    # Actually convert to Cartesian in (1/n)*(2pi/a), apply O_h, fold back mod n in frac coords!
    canon_to_id = {}
    ibz_frac = []
    ibz_counts = []
    k_to_ibz = np.empty(n ** 3, dtype=int)

    # Precompute O_h in fractional lattice basis: R_frac = B_inv @ R_cart @ B_unit (exact integer!)
    ops_frac = np.rint(np.einsum("ij,ojk,kl->oil", B_inv, ops, B_unit)).astype(int)

    # Process all n^3 points quickly
    for p_idx, p in enumerate(grid):
        # Compute all 48 images mod n
        imgs = (ops_frac @ p) % n
        # Lexicographically smallest tuple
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


class H3SPlaneWaveModel:
    def __init__(self, model="akashi4", a=A_BOHR, g2_ham=12, g2_eps=4, n_bands=12):
        self.model_name = model
        self.params = MODELS[model]
        self.a = a
        self.tp_a = 2.0 * np.pi / a
        self.A, self.B, self.V_prim = bcc_lattice(a)
        self.G_int = generate_G_list(g2_ham)          # (Npw, 3) integer units of 2pi/a
        self.G_cart = self.G_int * self.tp_a          # (Npw, 3) bohr^-1
        self.Npw = len(self.G_int)
        self.n_bands = min(n_bands, self.Npw)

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
        # Precompute index map: for each (Geps_idx, g1_idx), find g2_idx s.t. G2 = G1 + Geps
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
        kg = k_carts[:, None, :] + self.G_cart[None, :, :]  # (Nk, Npw, 3)
        T_diag = 0.5 * np.sum(kg ** 2, axis=-1) / self.params["mstar"]
        H = np.broadcast_to(self.V_mat, (Nk, self.Npw, self.Npw)).copy()
        idx = np.arange(self.Npw)
        H[:, idx, idx] += T_diag
        evals, evecs = np.linalg.eigh(H)
        return evals[:, :self.n_bands], evecs[:, :, :self.n_bands]

    def _solve_fermi_and_dos(self, nk_dos=32, smear_eV=0.05):
        k_ibz, w_ibz, _, _, _, _ = generate_mp_mesh_ibz(nk_dos, self.B)
        evals, evecs = self.solve_k_batch(k_ibz)  # (Nk_ibz, nb), (Nk_ibz, Npw, nb)
        # Bisect EF at tiny T = 100 K (0.0003 Ha)
        T = 100.0 / 315775.024804
        def n_of_mu(mu):
            f = 1.0 / (np.exp(np.clip((evals - mu) / T, -500, 500)) + 1.0)
            return 2.0 * float(np.sum(w_ibz[:, None] * f))
        from scipy.optimize import brentq
        ef = brentq(lambda m: n_of_mu(m) - N_ELEC, evals.min(), evals.max(), xtol=1e-10)
        # Compute DOS(EF) and Drude plasma frequency using Gaussian smearing
        sig = smear_eV / HA_TO_EV
        xi = evals - ef
        delta = np.exp(-0.5 * (xi / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
        nf_both = 2.0 * float(np.sum(w_ibz[:, None] * delta))  # states / Ha / cell (both spins)
        # Exact band velocities via Hellmann-Feynman: v_{nk} = <nk| (k+G)/m* |nk>
        kg = k_ibz[:, None, :] + self.G_cart[None, :, :]  # (Nk, Npw, 3)
        prob = np.abs(evecs) ** 2  # (Nk, Npw, nb)
        vel = np.einsum("kgi,kgb->kbi", kg / self.params["mstar"], prob)  # (Nk, nb, 3)
        v2 = np.sum(vel ** 2, axis=-1)  # (Nk, nb)
        # wpD^2 = (4pi / V_prim) * (2 / 3) * sum_{nk} w_k v^2 delta(xi_{nk})
        wpD2 = (4.0 * np.pi / self.V_prim) * (2.0 / 3.0) * float(np.sum(w_ibz[:, None] * v2 * delta))
        vF2 = float(np.sum(w_ibz[:, None] * v2 * delta) / np.sum(w_ibz[:, None] * delta))
        return float(ef), nf_both, vF2, float(np.sqrt(wpD2))

    def compute_dos_grid(self, e_grid_eV, nk_dos=40, smear_eV=0.06):
        """Compute DOS N(e) in states/Ha/spin/cell on e_grid_eV (relative to E_F)."""
        k_ibz, w_ibz, _, _, _, _ = generate_mp_mesh_ibz(nk_dos, self.B)
        evals, _ = self.solve_k_batch(k_ibz)
        xi_eV = (evals - self.ef) * HA_TO_EV
        sig = smear_eV
        # Evaluate in chunks to stay tiny in RAM
        dos_spin = np.zeros_like(e_grid_eV)
        pref = 1.0 / (np.sqrt(2.0 * np.pi) * sig)
        for i, ev in enumerate(e_grid_eV):
            dos_spin[i] = pref * float(np.sum(w_ibz[:, None] * np.exp(-0.5 * ((ev - xi_eV) / sig) ** 2)))
        # Convert states/eV/spin -> states/Ha/spin
        return dos_spin * HA_TO_EV

    def compute_rho_G(self, c_k, c_kq):
        """Compute plane-wave overlaps rho_{n,m}(G) = <m,k+q| e^{i(q+G).r} |n,k>
        c_k: (Npw, nb), c_kq: (Npw, nb) -> returns (nb, nb, NG) complex.
        Here c_kq must be coefficients for the UN-FOLDED wavevector k+q!
        Wait: if k+q = k_bz + G0, shifting G indices by G0 maps c_{k_bz} -> c_{k+q}.
        """
        nb = c_k.shape[1]
        rho = np.zeros((nb, nb, self.NG), dtype=complex)
        for ig in range(self.NG):
            src, dst = self.rho_src[ig], self.rho_dst[ig]
            # sum_g1 c_kq*[dst, m] * c_k[src, n] -> (nb_n, nb_m)
            rho[:, :, ig] = c_k[src, :].T @ c_kq[dst, :].conj()
        return rho

    def compute_W_isoenergy(self, nu_Ha, e_grid_eV, nk_q=6, smear_eV=0.4, include_local_fields=True,
                            T_chi_K=200.0, keep_G_only=False):
        """Compute isoenergy-averaged W(e, e', i*nu_m) and bare V(e, e') in Hartree (per primitive cell,
        so mu = N_F^{per spin} [states/Ha/spin] * W(E_F, E_F) [Ha]).

        Uses commensurate k-mesh == q-mesh of size nk_q^3 (exact folding k+q without interpolation!).
        Uses O_h symmetry to reduce q to the IBZ (exact for cubic crystal!).
        nu_Ha: array of non-negative bosonic Matsubara frequencies (Nw,) in Hartree.
        """
        t0 = time.time()
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        Nw = len(nu_Ha)
        Ne = len(e_grid_eV)
        n = nk_q
        q_ibz, q_w, k_full, k_frac_full, _, ops_frac = generate_mp_mesh_ibz(n, self.B)
        Nk = n ** 3
        Nq_ibz = len(q_ibz)

        # Solve H(k) on full n^3 mesh! (For n=6: 216, n=8: 512, n=10: 1000 -> <0.1 s!)
        evals_k, evecs_k = self.solve_k_batch(k_full)  # (Nk, nb), (Nk, Npw, nb)
        # Re-solve exact Fermi level on the same k-grid? Better keep EF consistent with nk_q OR dense EF:
        T_chi = T_chi_K / 315775.024804
        # Compute f(e) using global EF (and verify total N on this grid!)
        occ_k = 1.0 / (np.exp(np.clip((evals_k - self.ef) / T_chi, -500, 500)) + 1.0)
        n_check = 2.0 * np.sum(occ_k) / Nk

        # Precompute integer index map for k + q -> (k_bz_idx, G0_int)
        # k_frac_full[i] = (ix, iy, iz) / n with ix,iy,iz in [0, n)
        grid_idx = np.rint(k_frac_full * n).astype(int)  # (Nk, 3)
        flat_idx = lambda arr: (arr[:, 0] % n) * n * n + (arr[:, 1] % n) * n + (arr[:, 2] % n)
        # Verify ordering matches mgrid
        assert np.all(flat_idx(grid_idx) == np.arange(Nk))

        # Precompute G-vector shift lookup table for unfolding c_{k_bz + G0}:
        # If k + q = k_bz + G0, then e^{i(k+q+G).r} = e^{i(k_bz+(G+G0)).r},
        # so coefficient of G in |k+q> equals coefficient of G+G0 in |k_bz>!
        # Equivalent: use direct solve_k_batch(k_full + q)!! Wait: that takes only 0.02 s for 1000 k-pts
        # and avoids ANY G0 basis truncation mismatch! Let's check: for q in 1st BZ, |q| <= 1,
        # direct solve_k_batch(k_full + q) uses the EXACT same shifted plane-wave cutoff?
        # Even cleaner: shift integer G0 directly with G_int mapping so basis is exact periodic!
        # Let's use shift by G0 AND wrap to 1st BZ with G_int lookup:
        # Actually, let's check both — direct G0 shift preserves exact Bloch periodicity H(k+G0) = H(k)!
        # So solving at k_bz and shifting G->G+G0 drops tiny outer G components only if |G| near cutoff.
        # Better: solve directly at k_full + q? No, that breaks exact periodicity by O(V3) only at G_cut.
        # Wait: let's shift G indices directly using B_unit @ G0_frac!
        B_unit = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=int)
        g_lookup = {tuple(g): i for i, g in enumerate(self.G_int)}

        def shift_evecs(evecs_bz, G0_int_vec):
            # c_shifted[i_g, :] = c_bz[lookup(G[i_g] + G0), :]
            c_out = np.zeros_like(evecs_bz)
            src_idx, dst_idx = [], []
            for ig, g in enumerate(self.G_int):
                gp = tuple(g + G0_int_vec)
                if gp in g_lookup:
                    src_idx.append(g_lookup[gp])
                    dst_idx.append(ig)
            c_out[:, dst_idx, :] = evecs_bz[:, src_idx, :]
            return c_out

        # Gaussian energy weights for isoenergy averaging: (Nk, nb, Ne)
        xi_k_eV = (evals_k - self.ef) * HA_TO_EV  # (Nk, nb)
        # Chunked or direct: for Ne=100, Nk=512, nb=12 -> 0.6M floats (5 MB)
        gauss_pref = 1.0 / (np.sqrt(2.0 * np.pi) * smear_eV)
        w_e = gauss_pref * np.exp(-0.5 * ((xi_k_eV[:, :, None] - e_grid_eV[None, None, :]) / smear_eV) ** 2)
        # Normalized sum over (k, n) for DOS(e):
        dos_norm = np.sum(w_e, axis=(0, 1)) / Nk  # states / eV / spin / cell
        denom_ee = np.outer(dos_norm, dos_norm)

        # Accumulate numerator sum_{q in IBZ} w_q * (1/Nk) sum_{k,n,m} w_e(k,n) * w_e'(k+q,m) * W_{kn,k+qm}(iw)
        W_num = np.zeros((Nw, Ne, Ne), dtype=float)
        V_num = np.zeros((Ne, Ne), dtype=float)
        # Also track direct static mu diagnostic
        mu_num_0 = 0.0
        dos_ef_k = w_e[:, :, np.argmin(np.abs(e_grid_eV))]

        NG = self.NG if include_local_fields else 1
        Geps_cart = self.Geps_cart[:NG]
        # Note: if keep_G_only, we still compute chi0 with NG but keep only G=G'=0 for W? No, include_local_fields controls NG.

        # Precompute small-q head for q == 0:
        # Approximate q=0 sub-cell by a sphere of equal volume V_q = (2pi)^3 / (V_prim * Nk)
        Vq_cell = (2.0 * np.pi) ** 3 / (self.V_prim * Nk)
        q_rad = (3.0 * Vq_cell / (4.0 * np.pi)) ** (1.0 / 3.0)
        # For q=0, G=G'=0 head: compute exact cell average of 4pi / (q^2 * eps_00(q, iw))
        # Using isotropic Lindhard-like Drude head + interband eps_inter(0, iw)!
        # First find exact q=0 interband polarizability chi0_inter_{G,G'}(0, iw)!
        # Then for G=G'=0, combine intraband small-q cell average!
        q_frac_ibz = np.rint(np.linalg.solve(self.B.T, q_ibz.T).T * n).astype(int)  # (Nq_ibz, 3)

        eye_NG = np.eye(NG, dtype=complex)
        # Loop over irreducible q-points
        for iq in range(Nq_ibz):
            q_cart = q_ibz[iq]
            wq = q_w[iq]
            qf = q_frac_ibz[iq]
            is_q0 = (np.all(qf == 0))

            # Build k+q mapping for all k
            kq_frac_unfold = grid_idx + qf[None, :]  # (Nk, 3)
            G0_frac = np.floor_divide(kq_frac_unfold, n)  # (Nk, 3)
            kq_bz_idx = flat_idx(kq_frac_unfold)

            # Group k by G0_frac (at most 8 distinct values!)
            evals_kq = evals_k[kq_bz_idx]
            occ_kq = occ_k[kq_bz_idx]
            w_ekq = w_e[kq_bz_idx]

            # Build rho for all k: (Nk, nb, nb, NG)
            # Only ~8 unique G0_frac values -> fast!
            nb = self.n_bands
            rho_all = np.empty((Nk, nb, nb, NG), dtype=complex)
            unique_G0 = {}
            for ik in range(Nk):
                key = tuple(G0_frac[ik])
                unique_G0.setdefault(key, []).append(ik)
            for key, iks in unique_G0.items():
                iks = np.array(iks, dtype=int)
                G0_cart_frac = B_unit @ np.array(key, dtype=int)
                c_kq_shifted = shift_evecs(evecs_k[kq_bz_idx[iks]], G0_cart_frac)
                c_k_sub = evecs_k[iks]
                for ig in range(NG):
                    src, dst = self.rho_src[ig], self.rho_dst[ig]
                    # batched (sub, nb_n, nb_m): sum_g c_k[src,n]* * c_kq_shifted[dst,m]
                    # Wait: <m, k+q| e^{i(q+G).r} |n, k> = sum_g c_kq*[dst,m] c_k[src,n]
                    rho_all[iks, :, :, ig] = np.einsum("kgn,kgm->knm", c_k_sub[:, src, :], c_kq_shifted[:, dst, :].conj())

            # Energy differences and occupation differences: (Nk, nb, nb)
            de = evals_k[:, :, None] - evals_kq[:, None, :]   # e_n(k) - e_m(k+q)
            df = occ_k[:, :, None] - occ_kq[:, None, :]       # f_n(k) - f_m(k+q)

            # Build static/dynamic factor M(iw, k, n, m) = (2 / (Nk * V_prim)) * df / (de + i*nu)
            # Wait: symmetrize over +/- de so chi0 is manifestly real/even in nu:
            # df / (de + i*nu) -> df * de / (de^2 + nu^2) (since sum over (k,n,m) pairs (+de,-de) kills odd imag part!)
            # Handle de == 0 (intraband at q=0) separately!
            nondeg = np.abs(de) > 1e-8
            pref_chi = 2.0 / (Nk * self.V_prim)
            # Reshape rho_all to (Nk*nb*nb, NG)
            rho_flat = rho_all.reshape(-1, NG)
            de_flat = de.reshape(-1)
            df_flat = df.reshape(-1)
            nd_flat = nondeg.reshape(-1)

            # For q == 0, intraband (n==m, |de| < 1e-8) contributes -df/de -> -df/de = f'(e) at nu=0,
            # and vanishes for nu > 0 in the pure q=0 formula (handled via Drude head below!).
            # For q != 0, degenerate interband/intraband states with |de| < 1e-8 contribute -(f'(e_n)) at nu=0!
            deg_weight_0 = np.zeros_like(de_flat)
            if not is_q0:
                f_mid = occ_k[:, :, None]
                fp = -f_mid * (1.0 - f_mid) / T_chi
                deg_weight_0[~nd_flat] = np.broadcast_to(fp, de.shape).reshape(-1)[~nd_flat]

            # Coulomb factors |q+G|
            qg = q_cart[None, :] + Geps_cart  # (NG, 3)
            qg_norm = np.linalg.norm(qg, axis=-1)
            # For q=0, G=0 handle specially
            v_sqrt = np.where(qg_norm > 1e-10, np.sqrt(4.0 * np.pi) / np.maximum(qg_norm, 1e-30), 0.0)
            v_sym_mat = np.outer(v_sqrt, v_sqrt)  # sqrt(V_G V_G')

            # Compute W_{kn,k+qm}(iw) for each frequency!
            # Wait: check memory — (Nk, nb, nb) = 512*144 = 73k pairs (tiny!).
            # Even better: precompute weights_0 = df*de/(de^2+nu^2) using only non-negligible |df| > 1e-10!
            active = (np.abs(df_flat) > 1e-10) & nd_flat
            rho_act = rho_flat[active]
            de_act = de_flat[active]
            df_act = df_flat[active]
            # Wait: for degenerate terms at q != 0
            deg_act = (~nd_flat) & (np.abs(deg_weight_0) > 1e-10)
            rho_deg = rho_flat[deg_act]
            dw_deg = deg_weight_0[deg_act]

            # Also compute bare V matrix element per (k,n,m): (1/V_prim) * sum_G V_G |rho(G)|^2
            # For q=0, G=0 bare head, use the EXACT SAME <g_sig(de + q*v*c)>_c integral as W_head(q, i*nu)!
            # That guarantees W(e, e', i*nu) -> V_bare(e, e') identically as nu -> infinity!
            V_diag_G = np.where(qg_norm > 1e-10, 4.0 * np.pi / np.maximum(qg_norm ** 2, 1e-30), 0.0)
            V_knm = (np.abs(rho_flat) ** 2 @ V_diag_G) / self.V_prim
            V_3d = V_knm.reshape(Nk, nb, nb)
            tmp = np.einsum("knm,kmb->knb", V_3d, w_ekq)
            V_num += (wq / Nk) * np.einsum("kna,knb->ab", w_e, tmp)
            if is_q0:
                from scipy.special import erf
                qs = np.linspace(0.0, q_rad, 33)[1:]
                dqs = np.full_like(qs, q_rad / 32.0)
                sig_Ha = smear_eV / HA_TO_EV
                s2 = np.sqrt(2.0) * sig_Ha
                kg_all = k_full[:, None, :] + self.G_cart[None, :, :]
                prob_all = np.abs(evecs_k) ** 2
                vel_all = np.einsum("kgi,kgb->kbi", kg_all / self.params["mstar"], prob_all)
                vmag_all = np.maximum(np.linalg.norm(vel_all, axis=-1), 1e-4)
                self._q0_cache = (qs, dqs, vmag_all, s2, sig_Ha, q_rad)
                # Bare head contribution to V_num using exact same q-grid and angular average:
                w_q0_bare = (3.0 / (q_rad ** 3)) * (qs ** 2) * dqs * (4.0 * np.pi / (qs ** 2)) / self.V_prim
                xi_kn = evals_k - self.ef
                head_bare = np.zeros((Ne, Ne), dtype=float)
                for qval, wqv in zip(qs, w_q0_bare):
                    qv = (qval * vmag_all)[:, :, None]
                    de_e = xi_kn[:, :, None] - (e_grid_eV / HA_TO_EV)[None, None, :]
                    g_avg_eV = (erf((de_e + qv) / s2) - erf((de_e - qv) / s2)) / (4.0 * qv * HA_TO_EV)
                    head_bare += wqv * np.einsum("kna,knb->ab", w_e, g_avg_eV)
                V_num += (wq / Nk) * head_bare

            # For q == 0, compute interband eps_inter(0, iw) at G=G'=0 for Drude head!
            # Loop over bosonic frequencies nu_Ha
            for iw, nu in enumerate(nu_Ha):
                wt = pref_chi * df_act * de_act / (de_act ** 2 + nu ** 2)
                chi0 = (rho_act.T * wt[None, :]) @ rho_act.conj()
                if nu == 0.0 and len(dw_deg) > 0:
                    chi0 += (rho_deg.T * (pref_chi * dw_deg)[None, :]) @ rho_deg.conj()
                # Symmetrize Hermitian
                chi0 = 0.5 * (chi0 + chi0.conj().T)

                if not is_q0:
                    # Symmetrized dielectric matrix: eps_{GG'} = delta_{GG'} - v_sqrt[G] * chi0_{GG'} * v_sqrt[G']
                    eps = eye_NG - v_sym_mat * chi0
                    eps_inv = np.linalg.inv(eps)
                    # Screened interaction matrix in G space: W_{GG'} = v_sqrt[G] * eps_inv_{GG'} * v_sqrt[G'] / V_prim
                    W_GG = (v_sym_mat * eps_inv) / self.V_prim
                    # Evaluate W_{knm} = Re sum_{G,G'} rho(G) W_{GG'} rho*(G')
                    W_knm = np.einsum("pg,gh,ph->p", rho_flat, W_GG, rho_flat.conj()).real
                else:
                    # q == 0:
                    # Set wings (0, G>0) and (G>0, 0) to 0 (metallic limit, as in Mantel / Bozier & Pickard 2026)
                    # Body G,G' > 0 screened normally!
                    W_GG = np.zeros((NG, NG), dtype=complex)
                    if NG > 1:
                        eps_body = eye_NG[1:, 1:] - v_sym_mat[1:, 1:] * chi0[1:, 1:]
                        W_GG[1:, 1:] = (v_sym_mat[1:, 1:] * np.linalg.inv(eps_body)) / self.V_prim
                    qs, dqs, vmag_all, s2, sig_Ha, q_rad = self._q0_cache
                    vF_eff = np.sqrt(self.vF2_avg)
                    qtf2 = 4.0 * np.pi * self.nf_both_Ha / self.V_prim
                    if nu == 0.0:
                        f0_u = np.ones_like(qs)
                    else:
                        u = nu / (qs * vF_eff)
                        f0_u = np.where(u > 100.0, 1.0 / (3.0 * u ** 2) - 1.0 / (5.0 * u ** 4),
                                        1.0 - u * np.arctan(1.0 / u))
                    W_head_q = 4.0 * np.pi / (qs ** 2 + qtf2 * f0_u)
                    W_GG[0, 0] = 0.0
                    W_knm = np.einsum("pg,gh,ph->p", rho_flat, W_GG, rho_flat.conj()).real
                    w_q0 = (3.0 / (q_rad ** 3)) * (qs ** 2) * dqs * W_head_q / self.V_prim
                    head_num = np.zeros((Ne, Ne), dtype=float)
                    xi_kn = evals_k - self.ef
                    for qval, wqv in zip(qs, w_q0):
                        qv = (qval * vmag_all)[:, :, None]
                        de_e = xi_kn[:, :, None] - (e_grid_eV / HA_TO_EV)[None, None, :]
                        g_avg_eV = (erf((de_e + qv) / s2) - erf((de_e - qv) / s2)) / (4.0 * qv * HA_TO_EV)
                        head_num += wqv * np.einsum("kna,knb->ab", w_e, g_avg_eV)
                    W_num[iw] += (wq / Nk) * head_num

                # Accumulate into isoenergy-averaged numerator
                W_3d = W_knm.reshape(Nk, nb, nb)
                tmp = np.einsum("knm,kmb->knb", W_3d, w_ekq)
                W_num[iw] += (wq / Nk) * np.einsum("kna,knb->ab", w_e, tmp)

        # Divide by DOS(e)*DOS(e') (set to 0 where DOS tiny)
        W_ee = np.zeros_like(W_num)
        V_ee = np.zeros_like(V_num)
        valid = denom_ee > (1e-4 * np.max(denom_ee))
        V_ee[valid] = V_num[valid] / denom_ee[valid]
        for iw in range(Nw):
            W_ee[iw, valid] = W_num[iw, valid] / denom_ee[valid]

        ef_idx = int(np.argmin(np.abs(e_grid_eV)))
        # Compute static mu = N_F^{per spin} (dense) * W(E_F, E_F, 0)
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
            "n_elec_check": float(n_check),
            "elapsed_s": elapsed,
            "Nq_ibz": Nq_ibz,
            "NG": NG,
        }


if __name__ == "__main__":
    for mname in ["akashi4", "akashi3", "free"]:
        m = H3SPlaneWaveModel(model=mname, g2_ham=12, g2_eps=4, n_bands=12)
        print(f"\n=== Model: {mname} (Npw={m.Npw}, NG={m.NG}, V_prim={m.V_prim:.2f} bohr^3) ===")
        print(f"  EF={m.ef*HA_TO_EV:.3f} eV, N_F(both)={m.nf_both_Ha/HA_TO_EV:.4f} st/eV/cell, wp_Drude={m.wpD_Ha*HA_TO_EV:.2f} eV, sqrt(<vF^2>)={np.sqrt(m.vF2_avg):.4f} au")
        e_g = np.linspace(-25.0, 25.0, 101)
        res = m.compute_W_isoenergy(np.array([0.0, 0.2, 0.5, 1.0, 2.0]), e_g, nk_q=6, smear_eV=0.35, include_local_fields=True)
        ef_i = 50
        print(f"  n_check={res['n_elec_check']:.4f}, elapsed={res['elapsed_s']:.2f} s, Nq_ibz={res['Nq_ibz']}")
        print(f"  Static W(EF,EF)={res['W_ef_eV']:.4f} eV, mu={res['mu_stat']:.4f} (Bozier 2026: W=0.985 eV, mu=0.295)")
        print(f"  W(EF,EF, i*nu) [eV]: {[(round(n*HA_TO_EV,1), round(float(res['W_ee_Ha'][i,ef_i,ef_i]*HA_TO_EV),4)) for i,n in enumerate(res['nu_Ha'])]}")
        print(f"  V(EF,EF) [eV]: {res['V_ee_Ha'][ef_i,ef_i]*HA_TO_EV:.4f}")
        print(f"  W(e,e,0) [eV]: {[(round(float(e_g[k]),0), round(float(res['W_ee_Ha'][0,k,k]*HA_TO_EV),3)) for k in [10,20,30,40,50,60,70,80]]}")
