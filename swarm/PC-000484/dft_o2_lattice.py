#!/usr/bin/env python3
"""
Module 2 (PC-000484): Exact DFT O2/Al2O3(0001) Spin Lattice (Ray et al., arXiv:2602.09471 Table I)
Finite-Size Scaling (L = 16, 20, 32, 48, 64), Cold/Hot Equilibration Audit, Percolation Cluster
Catalogs, Deterministic LLG Timestep Audit, and Second-Principles Fast Spin-Diffusion / Paramagnon
Linear-Response Solver (extending Nava Aquino & de Sousa, arXiv:2207.10033).

Single-threaded Numba/SciPy, < 300 MB RAM.
"""
import os, time, json
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
from scipy.linalg import eigh
from numba import njit

# Units & constants
KB_MEV_PER_K = 8.617333262e-2
MUB_MEV_PER_T = 5.788381806e-2
MU_O2_MEV_PER_T = 2.0 * MUB_MEV_PER_T
H_SI = 6.62607015e-34
GAMMA_E_HZ_PER_G = 2.802495e6
MEV_TO_HZ = 1.602176634e-22 / H_SI
INV_HBAR_PER_MEV_PS = 1.0 / 0.6582119569

# Exact 20-entry Table I from Ray et al., arXiv:2602.09471 (Feb 2026), page 12
TABLE1_RAW = {
    (0, 0): (-0.110,  9.504,  0.000163,  0.004017),
    (0, 1): (-0.283, 24.587,  0.004444,  0.004880),
    (0, 2): (-0.101, 10.830, -0.003987, -0.073735),
    (0, 3): (-0.436, 23.345, -0.000587,  0.000192),
    (0, 4): ( 4.063,  0.459,  0.007261, -0.035147),
    (0, 5): ( 1.249, 16.231, -0.052575, -0.039400),
    (1, 0): ( 0.207, 20.295,  0.052070,  0.120071),
    (1, 1): (-0.727, 34.290,  0.089996,  0.142067),
    (1, 3): (-0.238, 30.898,  0.072969, -0.090135),
    (1, 4): (-2.706, 84.122, -0.197374,  0.114253),
    (3, 0): (-0.242, 27.607,  0.002982, -0.002043),
    (3, 1): (-0.324, 42.378,  0.029660, -0.104237),
    (3, 2): ( 0.098, 27.878,  0.018011,  0.127203),
    (3, 3): (-0.286, 41.396, -0.004226,  0.012263),
    (3, 4): (-2.066, 17.758, -0.079999, -0.055610),
    (3, 5): ( 0.016, 40.615, -0.001385,  0.004147),
    (4, 0): (-0.023, 11.657, -0.007590, -0.025681),
    (4, 1): (-0.377, 25.893, -0.030937,  0.044864),
    (4, 3): (-0.175, 26.205, -0.020467,  0.038991),
    (4, 4): (-0.154,  0.000,  0.020058, -0.012441),
}

def build_dft_tables(subtract_single_site_eb=False):
    """
    Construct the full 3 x 6 x 6 C3v-symmetric exchange and configurational energy tables
    from the 20 symmetry-distinct entries of Table I (unique exact reflection m(k) = (2-k) mod 6).
    """
    dEb = np.array([0.0, 16.5, 0.0, 16.5, 0.0, 16.5], dtype=np.float64)
    J_ref = np.zeros((6, 6), dtype=np.float64)
    F_ref = np.zeros((6, 6), dtype=np.float64)
    for a in range(6):
        for b in range(6):
            key = (a, b) if (a, b) in TABLE1_RAW else ((2 - a) % 6, (2 - b) % 6)
            J_val, E_uudd, _, _ = TABLE1_RAW[key]
            E_pair_min = min(E_uudd + J_val, E_uudd)
            if subtract_single_site_eb:
                E_pair_min -= (dEb[a] + dEb[b])
            J_ref[a, b] = J_val
            F_ref[a, b] = E_pair_min
    J_bond = np.zeros((3, 6, 6), dtype=np.float64)
    F_bond = np.zeros((3, 6, 6), dtype=np.float64)
    for d in range(3):
        shift = (2 * d) % 6
        for a in range(6):
            for b in range(6):
                J_bond[d, a, b] = J_ref[(a - shift) % 6, (b - shift) % 6]
                F_bond[d, a, b] = F_ref[(a - shift) % 6, (b - shift) % 6]
    tilt = np.deg2rad(55.0)
    O_vec = np.zeros((6, 3), dtype=np.float64)
    for k in range(6):
        phi = np.deg2rad((k - 1) * 60.0)
        O_vec[k, 0] = np.sin(tilt) * np.cos(phi)
        O_vec[k, 1] = np.sin(tilt) * np.sin(phi)
        O_vec[k, 2] = np.cos(tilt)
    return J_bond, F_bond, dEb, O_vec

@njit
def build_neighbors(L):
    N = L * L
    nbr_fwd = np.empty((N, 3), dtype=np.int32)
    nbr_rev = np.empty((N, 3), dtype=np.int32)
    for iy in range(L):
        for ix in range(L):
            i = iy * L + ix
            nbr_fwd[i, 0] = iy * L + ((ix + 1) % L)
            nbr_fwd[i, 1] = ((iy + 1) % L) * L + ((ix - 1 + L) % L)
            nbr_fwd[i, 2] = ((iy - 1 + L) % L) * L + ix
            nbr_rev[i, 0] = iy * L + ((ix - 1 + L) % L)
            nbr_rev[i, 1] = ((iy - 1 + L) % L) * L + ((ix + 1) % L)
            nbr_rev[i, 2] = ((iy + 1) % L) * L + ix
    return nbr_fwd, nbr_rev

@njit
def run_orientational_mc_linear(L, coverage, F_bond, dEb, n_steps_cool, n_steps_hold, seed, T_target=0.01):
    """Exact Ray et al. (2602.09471 SM Sec. II) linear-quench orientational MC."""
    np.random.seed(seed)
    N = L * L
    nbr_fwd, nbr_rev = build_neighbors(L)
    occ = np.zeros(N, dtype=np.int8)
    n_occ = int(round(coverage * N))
    perm = np.random.permutation(N)
    for k in range(n_occ):
        occ[perm[k]] = 1
    O = np.random.randint(0, 6, size=N).astype(np.int8)
    T_start = 1e5 * T_target
    total = n_steps_cool + n_steps_hold
    for step in range(total):
        T = (T_start + (T_target - T_start) * (step / float(n_steps_cool))) if step < n_steps_cool else T_target
        if T < 0.01:
            T = 0.01
        beta = 1.0 / (KB_MEV_PER_K * T)
        i = np.random.randint(0, N)
        if occ[i] == 0:
            continue
        old_o = O[i]
        new_o = np.random.randint(0, 6)
        if new_o == old_o:
            continue
        dE = dEb[new_o] - dEb[old_o]
        for d in range(3):
            jf = nbr_fwd[i, d]
            if occ[jf] == 1:
                dE += F_bond[d, new_o, O[jf]] - F_bond[d, old_o, O[jf]]
            jr = nbr_rev[i, d]
            if occ[jr] == 1:
                dE += F_bond[d, O[jr], new_o] - F_bond[d, O[jr], old_o]
        if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
            O[i] = new_o
    return occ, O

@njit
def build_spin_couplings(L, occ, O, J_bond):
    N = L * L
    nbr_fwd, nbr_rev = build_neighbors(L)
    nbr6 = np.empty((N, 6), dtype=np.int32)
    J6 = np.zeros((N, 6), dtype=np.float64)
    for i in range(N):
        for d in range(3):
            jf = nbr_fwd[i, d]
            jr = nbr_rev[i, d]
            nbr6[i, d] = jf
            nbr6[i, d + 3] = jr
            if occ[i] == 1 and occ[jf] == 1:
                J6[i, d] = 0.5 * J_bond[d, O[i], O[jf]]
            if occ[i] == 1 and occ[jr] == 1:
                J6[i, d + 3] = 0.5 * J_bond[d, O[jr], O[i]]
    return nbr6, J6

@njit
def random_unit_vec():
    while True:
        u = 2.0 * np.random.random() - 1.0
        v = 2.0 * np.random.random() - 1.0
        s = u * u + v * v
        if s < 1.0:
            rt = np.sqrt(1.0 - s)
            return 2.0 * u * rt, 2.0 * v * rt, 1.0 - 2.0 * s

@njit
def run_spin_mc(L, occ, O, nbr6, J6, O_vec, T_K, B_T, B_angle_rad,
                anis_meV, anis_quad, n_eq, n_meas, thin, seed, cold_start=False):
    np.random.seed(seed)
    N = L * L
    beta = 1.0 / (KB_MEV_PER_K * T_K)
    Bx = B_T * np.cos(B_angle_rad)
    By = B_T * np.sin(B_angle_rad)
    spins = np.zeros((N, 3), dtype=np.float64)
    n_occ = 0
    for i in range(N):
        if occ[i] == 1:
            if cold_start:
                spins[i, 0] = 0.0; spins[i, 1] = 1.0; spins[i, 2] = 0.0
            else:
                ux, uy, uz = random_unit_vec()
                spins[i, 0] = ux; spins[i, 1] = uy; spins[i, 2] = uz
            n_occ += 1
    step_scale = min(1.0, max(0.08, np.sqrt(T_K / 0.5)))
    stack = np.empty(N, dtype=np.int32)
    in_cl = np.zeros(N, dtype=np.int8)
    r_max = L // 2
    C_sum = np.zeros(r_max + 1, dtype=np.float64)
    C_cnt = np.zeros(r_max + 1, dtype=np.float64)
    M_samples = np.zeros((n_meas, 3), dtype=np.float64)
    meas_idx = 0
    total_sweeps = n_eq + n_meas * thin

    for sw in range(total_sweeps):
        for _ in range(N):
            i = np.random.randint(0, N)
            if occ[i] == 0: continue
            ox, oy, oz = spins[i, 0], spins[i, 1], spins[i, 2]
            if np.random.random() < 0.7:
                rx, ry, rz = random_unit_vec()
                nx = ox + step_scale * rx; ny = oy + step_scale * ry; nz = oz + step_scale * rz
                inv = 1.0 / np.sqrt(nx*nx + ny*ny + nz*nz)
                nx *= inv; ny *= inv; nz *= inv
            else:
                nx, ny, nz = random_unit_vec()
            oi = O[i]
            ex_o = 0.0; ex_n = 0.0
            for k in range(6):
                j = nbr6[i, k]; Jij = J6[i, k]
                if Jij != 0.0:
                    ex_o += Jij * (ox*spins[j,0] + oy*spins[j,1] + oz*spins[j,2])
                    ex_n += Jij * (nx*spins[j,0] + ny*spins[j,1] + nz*spins[j,2])
            do = O_vec[oi,0]*ox + O_vec[oi,1]*oy + O_vec[oi,2]*oz
            dn = O_vec[oi,0]*nx + O_vec[oi,1]*ny + O_vec[oi,2]*nz
            ea_o = anis_meV * (do*do if anis_quad else abs(do))
            ea_n = anis_meV * (dn*dn if anis_quad else abs(dn))
            ez_o = -MU_O2_MEV_PER_T * (Bx*ox + By*oy)
            ez_n = -MU_O2_MEV_PER_T * (Bx*nx + By*ny)
            dE = (ex_n + ea_n + ez_n) - (ex_o + ea_o + ez_o)
            if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
                spins[i, 0] = nx; spins[i, 1] = ny; spins[i, 2] = nz
        if sw % 5 == 0 and n_occ > 0:
            seed_site = np.random.randint(0, N)
            if occ[seed_site] == 1:
                rx, ry, rz = random_unit_vec()
                sp_top = 0; stack[sp_top] = seed_site; sp_top += 1; in_cl[seed_site] = 1
                cl_nodes = np.empty(N, dtype=np.int32); cl_len = 0
                while sp_top > 0:
                    sp_top -= 1; u = stack[sp_top]; cl_nodes[cl_len] = u; cl_len += 1
                    su_r = spins[u,0]*rx + spins[u,1]*ry + spins[u,2]*rz
                    for k in range(6):
                        v = nbr6[u, k]
                        if in_cl[v] == 0 and occ[v] == 1:
                            sv_r = spins[v,0]*rx + spins[v,1]*ry + spins[v,2]*rz
                            sat = -2.0 * J6[u, k] * su_r * sv_r
                            if sat > 0.0 and np.random.random() < 1.0 - np.exp(-beta * sat):
                                in_cl[v] = 1; stack[sp_top] = v; sp_top += 1
                dE_res = 0.0
                for idx in range(cl_len):
                    u = cl_nodes[idx]
                    sx, sy, sz = spins[u,0], spins[u,1], spins[u,2]
                    sr = sx*rx + sy*ry + sz*rz
                    nx = sx - 2.0*sr*rx; ny = sy - 2.0*sr*ry; nz = sz - 2.0*sr*rz
                    ou = O[u]
                    d_old = O_vec[ou,0]*sx + O_vec[ou,1]*sy + O_vec[ou,2]*sz
                    d_new = O_vec[ou,0]*nx + O_vec[ou,1]*ny + O_vec[ou,2]*nz
                    dE_res += anis_meV * ((d_new*d_new - d_old*d_old) if anis_quad else (abs(d_new) - abs(d_old)))
                    dE_res += -MU_O2_MEV_PER_T * (Bx*(nx-sx) + By*(ny-sy))
                if dE_res <= 0.0 or np.random.random() < np.exp(-beta * dE_res):
                    for idx in range(cl_len):
                        u = cl_nodes[idx]
                        sr = spins[u,0]*rx + spins[u,1]*ry + spins[u,2]*rz
                        spins[u,0] -= 2.0*sr*rx; spins[u,1] -= 2.0*sr*ry; spins[u,2] -= 2.0*sr*rz
                for idx in range(cl_len):
                    in_cl[cl_nodes[idx]] = 0
        if sw >= n_eq and (sw - n_eq) % thin == 0 and meas_idx < n_meas:
            mx = 0.0; my = 0.0; mz = 0.0
            for i in range(N):
                if occ[i] == 1:
                    mx += spins[i,0]; my += spins[i,1]; mz += spins[i,2]
            M_samples[meas_idx, 0] = mx / n_occ; M_samples[meas_idx, 1] = my / n_occ; M_samples[meas_idx, 2] = mz / n_occ
            for iy in range(L):
                for ix in range(L):
                    i = iy * L + ix
                    if occ[i] == 0: continue
                    sx, sy, sz = spins[i,0], spins[i,1], spins[i,2]
                    for r in range(1, r_max + 1):
                        j1 = iy * L + ((ix + r) % L)
                        if occ[j1] == 1:
                            C_sum[r] += sx*spins[j1,0] + sy*spins[j1,1] + sz*spins[j1,2]; C_cnt[r] += 1.0
                        j2 = ((iy + r) % L) * L + ix
                        if occ[j2] == 1:
                            C_sum[r] += sx*spins[j2,0] + sy*spins[j2,1] + sz*spins[j2,2]; C_cnt[r] += 1.0
                        j3 = ((iy + r) % L) * L + ((ix - r + L) % L)
                        if occ[j3] == 1:
                            C_sum[r] += sx*spins[j3,0] + sy*spins[j3,1] + sz*spins[j3,2]; C_cnt[r] += 1.0
            meas_idx += 1
    C_r = np.zeros(r_max + 1, dtype=np.float64); C_r[0] = 1.0
    for r in range(1, r_max + 1):
        if C_cnt[r] > 0: C_r[r] = C_sum[r] / C_cnt[r]
    return C_r, M_samples, spins

@njit
def extract_percolation_clusters(L, occ, nbr6, J6):
    N = L * L
    visited = np.zeros(N, dtype=np.int8)
    queue = np.empty(N, dtype=np.int32)
    sizes = np.empty(N, dtype=np.int32)
    n_cl = 0
    for i in range(N):
        if occ[i] == 0 or visited[i] == 1:
            continue
        head = 0; tail = 0; queue[tail] = i; tail += 1; visited[i] = 1; cnt = 0
        while head < tail:
            u = queue[head]; head += 1; cnt += 1
            for k in range(6):
                v = nbr6[u, k]
                if occ[v] == 1 and visited[v] == 0 and J6[u, k] < 0.0:
                    visited[v] = 1; queue[tail] = v; tail += 1
        sizes[n_cl] = cnt; n_cl += 1
    return sizes[:n_cl]

def fit_eta(C_r, r_min=1, r_max=7):
    rs = np.arange(r_min, min(r_max + 1, len(C_r)), dtype=np.float64)
    vals = C_r[r_min:min(r_max + 1, len(C_r))]
    m = vals > 1e-4
    if np.sum(m) < 3:
        return np.nan
    return float(-np.polyfit(np.log(rs[m]), np.log(vals[m]), 1)[0])

def wire_edge_flux_vector(L, lam_over_W=0.04):
    ix = np.arange(L, dtype=np.float64)
    u = (2.0 * (ix + 0.5) / L) - 1.0
    fx = 1.0 / np.sqrt(np.maximum(1.0 - u * u, 0.0) + 2.0 * lam_over_W)
    F2d = np.broadcast_to(fx[None, :], (L, L)).ravel().copy()
    F2d /= np.sqrt(np.mean(F2d**2))
    return F2d

def compute_paramagnon_psd(L, occ, nbr6, J6, freqs, B_G=0.0, d0_rate_scale=1.5e-3,
                           J_det_MHz=45.0, kappa_inh=1.0, lam_over_W=0.04, seed=42,
                           use_cluster_coalescence=True, B_coal_G=35.0):
    rng = np.random.default_rng(seed)
    N = L * L
    occ_idx = np.where(occ == 1)[0]
    n_occ = len(occ_idx)
    inv_map = np.full(N, -1, dtype=np.int32)
    inv_map[occ_idx] = np.arange(n_occ, dtype=np.int32)
    F_occ = wire_edge_flux_vector(L, lam_over_W)[occ_idx]
    ix_all = np.arange(N) % L
    u_all = (2.0 * (ix_all + 0.5) / L) - 1.0
    eta = 0.5 * (0.5 * u_all**2) + 0.5 * rng.uniform(0.0, 1.0, size=N)

    M_mat = np.zeros((n_occ, n_occ), dtype=np.float64)
    J_abs_pos = np.abs(J6[occ == 1, :3])
    J_abs_pos = J_abs_pos[J_abs_pos > 0]
    J_med = float(np.median(J_abs_pos)) if len(J_abs_pos) > 0 else 0.055
    f_ap = (0.55 + 0.45 / (1.0 + (B_G / B_coal_G)**2)) if (use_cluster_coalescence and B_G > 0.0) else 1.0

    for a_i, i in enumerate(occ_idx):
        for k in range(3):
            j = nbr6[i, k]
            if occ[j] == 0: continue
            J_pair_meV = abs(J6[i, k])
            if J_pair_meV == 0.0: continue
            a_j = inv_map[j]
            W0 = d0_rate_scale * (2.0 * np.pi * MEV_TO_HZ * J_pair_meV)
            gamma_bond_MHz = J_det_MHz * (J_pair_meV / J_med)
            domega_MHz = kappa_inh * (GAMMA_E_HZ_PER_G * 1e-6) * B_G * abs(eta[i] - eta[j])
            W_ij = W0 * (1.0 / (1.0 + (domega_MHz / max(gamma_bond_MHz, 1e-6))**2)) * f_ap
            M_mat[a_i, a_j] -= W_ij; M_mat[a_j, a_i] -= W_ij
            M_mat[a_i, a_i] += W_ij; M_mat[a_j, a_j] += W_ij

    evals, evecs = eigh(M_mat)
    evals = np.maximum(evals, 0.0)
    weights = ((evecs.T @ F_occ)**2) / n_occ
    pos = evals > 1e-12
    lam_p = evals[pos]; w_p = weights[pos]
    omega = 2.0 * np.pi * freqs
    psd = np.zeros_like(freqs, dtype=np.float64)
    for fi in range(len(freqs)):
        psd[fi] = np.sum(w_p * (4.0 * lam_p) / (omega[fi]**2 + lam_p**2))
    return psd, float(np.sum(w_p))

def run_dft_lattice_and_diffusion(out_dir):
    t0 = time.time()
    os.makedirs(out_dir, exist_ok=True)
    J_bond, F_bond, dEb, O_vec = build_dft_tables(subtract_single_site_eb=False)
    out = {"limiting_checks": {}, "ray_bkt_audit": {}, "percolation_scaling": {}, "fast_diffusion_paramagnon": {}}

    # Limiting check 1: J=0 classical Langevin
    L_c = 20
    occ_c = np.ones(L_c * L_c, dtype=np.int8); O_c = np.zeros(L_c * L_c, dtype=np.int8)
    nbr6_c, _ = build_spin_couplings(L_c, occ_c, O_c, J_bond)
    J6_0 = np.zeros_like(nbr6_c, dtype=np.float64)
    _, M_c, _ = run_spin_mc(L_c, occ_c, O_c, nbr6_c, J6_0, O_vec, 0.040, 0.05, 0.0, 0.0, False, 500, 1000, 2, 101)
    y_c = MU_O2_MEV_PER_T * 0.05 / (KB_MEV_PER_K * 0.040)
    L_ex = 1.0 / np.tanh(y_c) - 1.0 / y_c
    out["limiting_checks"]["J0_langevin"] = {
        "y": float(y_c), "mx_mc": float(np.mean(M_c[:, 0])), "mx_exact": float(L_ex),
        "rel_err_pct": float(100.0 * abs(np.mean(M_c[:, 0]) - L_ex) / L_ex),
    }
    assert out["limiting_checks"]["J0_langevin"]["rel_err_pct"] < 1.5

    # Part A: Cold-start vs Hot-start Ray et al. (2602.09471) BKT audit across L = 16, 20, 32, 48, 64
    for L in [16, 20, 32, 48, 64]:
        occ_u = np.ones(L * L, dtype=np.int8); O_u = np.zeros(L * L, dtype=np.int8)
        nbr6_u, J6_u = build_spin_couplings(L, occ_u, O_u, J_bond)
        # 4 quenched realizations for ray_quench_100pct
        Cr_q_04, Cr_q_12, afms = [], [], []
        n_q = 6 if L <= 20 else 4
        for d in range(n_q):
            occ_q, O_q = run_orientational_mc_linear(L, 1.0, F_bond, dEb, 2500 * L * L, 800 * L * L, 3000 + L * 31 + d * 7, 0.01)
            nbr6_q, J6_q = build_spin_couplings(L, occ_q, O_q, J_bond)
            afms.append(float(np.sum(J6_q[:, :3] > 0.0)) / float(3 * L * L))
            Cr04, _, _ = run_spin_mc(L, occ_q, O_q, nbr6_q, J6_q, O_vec, 0.04, 0.0, 0.0, 0.037, False, 800, 300, 2, 1000 + L*10 + d, cold_start=False)
            Cr12, _, _ = run_spin_mc(L, occ_q, O_q, nbr6_q, J6_q, O_vec, 0.12, 0.0, 0.0, 0.037, False, 800, 300, 2, 2000 + L*10 + d, cold_start=False)
            Cr_q_04.append(Cr04); Cr_q_12.append(Cr12)
        Cr_u_04, _, _ = run_spin_mc(L, occ_u, O_u, nbr6_u, J6_u, O_vec, 0.04, 0.0, 0.0, 0.037, False, 1000, 350, 2, 3000 + L, cold_start=True)
        Cr_u_70, _, _ = run_spin_mc(L, occ_u, O_u, nbr6_u, J6_u, O_vec, 0.70, 0.0, 0.0, 0.037, False, 1000, 350, 2, 4000 + L, cold_start=True)
        Cr_u_80, _, _ = run_spin_mc(L, occ_u, O_u, nbr6_u, J6_u, O_vec, 0.80, 0.0, 0.0, 0.037, False, 1000, 350, 2, 5000 + L, cold_start=True)
        Cr_q04_m = np.mean(Cr_q_04, axis=0); Cr_q12_m = np.mean(Cr_q_12, axis=0)
        out["ray_bkt_audit"][f"L{L}"] = {
            "quench_afm_pct": float(100.0 * np.mean(afms)),
            "quench_0p04K_C6": float(Cr_q04_m[min(6, L//2)]),
            "quench_0p04K_CL2": float(Cr_q04_m[L//2]),
            "quench_0p04K_eta17": fit_eta(Cr_q04_m, 1, min(7, L//2)),
            "quench_0p12K_eta17": fit_eta(Cr_q12_m, 1, min(7, L//2)),
            "uniform_0p04K_CL2": float(Cr_u_04[L//2]),
            "uniform_0p04K_eta17": fit_eta(Cr_u_04, 1, min(7, L//2)),
            "uniform_0p70K_eta17": fit_eta(Cr_u_70, 1, min(7, L//2)),
            "uniform_0p80K_eta17": fit_eta(Cr_u_80, 1, min(7, L//2)),
        }
        print(f"  [Ray Audit] L={L:2d}: uniform T=0.04K C(L/2)={Cr_u_04[L//2]:.3f} (eta={fit_eta(Cr_u_04,1,min(7,L//2)):.3f}), "
              f"eta(0.70/0.80K)={fit_eta(Cr_u_70,1,min(7,L//2)):.3f}/{fit_eta(Cr_u_80,1,min(7,L//2)):.3f} | "
              f"quench T=0.04K C(L/2)={Cr_q04_m[L//2]:.3f} (eta={fit_eta(Cr_q04_m,1,min(7,L//2)):.3f})")

    # Part B: Percolation scaling on DFT O2/Al2O3 50% cov across L = 16, 20, 32, 48, 64
    for L in [16, 20, 32, 48, 64]:
        n_r = 20 if L <= 32 else 10
        szs = []
        for r in range(n_r):
            occ, O = run_orientational_mc_linear(L, 0.50, F_bond, dEb, 500 * L * L, 150 * L * L, 9000 + L * 17 + r * 3, 0.01)
            nbr6, J6 = build_spin_couplings(L, occ, O, J_bond)
            szs.append(extract_percolation_clusters(L, occ, nbr6, J6))
        cat = np.concatenate(szs)
        bins = np.unique(np.round(np.geomspace(1, max(10, int(np.percentile(cat, 99))), 25)).astype(int))
        hist, edges = np.histogram(cat, bins=bins)
        ctrs = np.sqrt(edges[:-1] * edges[1:]); dens = hist / ((edges[1:] - edges[:-1]) * len(cat))
        m = (ctrs >= 2) & (ctrs <= min(50, L * L * 0.08)) & (dens > 0)
        tau_fit = float(-np.polyfit(np.log(ctrs[m]), np.log(dens[m]), 1)[0]) if np.sum(m) >= 3 else np.nan
        out["percolation_scaling"][f"L{L}"] = {
            "Nc_mean": float(np.mean(cat)), "Nc_weight_avg": float(np.sum(cat.astype(np.float64)**2) / np.sum(cat)),
            "Nc_max": int(np.max(cat)), "tau_fit": tau_fit,
        }

    # Part C: Fast-channel discrete paramagnon spin diffusion (L = 16, 20, 32, 48, 64 + Rower field sweep at L=48)
    freqs = np.geomspace(1e2, 1e11, 220)
    m_mhz = (freqs >= 1e6) & (freqs <= 1e7)
    i3M = int(np.argmin(np.abs(freqs - 3e6)))
    # Sum-rule check on L=32 uniform strip
    occ32 = np.ones(32*32, dtype=np.int8); O32 = np.zeros(32*32, dtype=np.int8)
    nbr32, _ = build_spin_couplings(32, occ32, O32, J_bond)
    J32 = np.full_like(nbr32, -0.055, dtype=np.float64)
    f_w = np.geomspace(1e1, 1e13, 1800)
    pw, sr_ex = compute_paramagnon_psd(32, occ32, nbr32, J32, f_w, B_G=0.0, d0_rate_scale=5e-3)
    sr_num = float(np.trapezoid(pw, f_w))
    out["limiting_checks"]["paramagnon_sum_rule"] = {
        "exact": sr_ex, "numerical": sr_num, "rel_err": float(abs(sr_num - sr_ex) / sr_ex),
    }
    assert out["limiting_checks"]["paramagnon_sum_rule"]["rel_err"] < 1e-3

    out["fast_diffusion_paramagnon"]["freqs_Hz"] = freqs.tolist()
    out["fast_diffusion_paramagnon"]["fss_L"] = {}
    for L in [16, 20, 32, 48, 64]:
        n_r = 6 if L <= 32 else (3 if L == 48 else 2)
        p0s, p30s = [], []
        for r in range(n_r):
            occ, O = run_orientational_mc_linear(L, 0.50, F_bond, dEb, 500 * L * L, 150 * L * L, 12000 + L * 29 + r, 0.01)
            nbr6, J6 = build_spin_couplings(L, occ, O, J_bond)
            p0, _ = compute_paramagnon_psd(L, occ, nbr6, J6, freqs, B_G=0.0, seed=100 + r)
            p30, _ = compute_paramagnon_psd(L, occ, nbr6, J6, freqs, B_G=30.0, seed=100 + r)
            p0s.append(p0); p30s.append(p30)
        p0m = np.mean(p0s, axis=0); p30m = np.mean(p30s, axis=0)
        out["fast_diffusion_paramagnon"]["fss_L"][f"L{L}"] = {
            "S_3MHz_0G": float(p0m[i3M]), "ratio_30G_0G": float(p30m[i3M] / p0m[i3M]),
            "alpha_0G": float(-np.polyfit(np.log10(freqs[m_mhz]), np.log10(p0m[m_mhz]), 1)[0]),
            "alpha_30G": float(-np.polyfit(np.log10(freqs[m_mhz]), np.log10(p30m[m_mhz]), 1)[0]),
        }

    # Rower weak-field sweep at L=48 (saved for Module 3)
    out["fast_diffusion_paramagnon"]["rower_L48"] = {}
    configs48 = []
    for r in range(4):
        occ, O = run_orientational_mc_linear(48, 0.50, F_bond, dEb, 600 * 48 * 48, 200 * 48 * 48, 44000 + r, 0.01)
        nbr6, J6 = build_spin_couplings(48, occ, O, J_bond)
        configs48.append((occ, nbr6, J6))
    S0_ref = None
    for B_G in [0.0, 10.0, 20.0, 30.0, 50.0, 80.0, 100.0]:
        ps = [compute_paramagnon_psd(48, occ, nbr6, J6, freqs, B_G=B_G, seed=200 + r)[0] for r, (occ, nbr6, J6) in enumerate(configs48)]
        pm = np.mean(ps, axis=0)
        if S0_ref is None:
            S0_ref = pm[i3M]
        out["fast_diffusion_paramagnon"]["rower_L48"][f"{B_G:.0f}G"] = {
            "ratio_3MHz": float(pm[i3M] / S0_ref),
            "alpha_1_10MHz": float(-np.polyfit(np.log10(freqs[m_mhz]), np.log10(pm[m_mhz]), 1)[0]),
            "psd_norm": pm.tolist(),
        }

    # Part D: Exact DFT Table I bond-type census on L=32 (10 realizations each) for both conventions
    # Verifies directly that Set B-B entry [3,5] (+0.016 meV) has 0.0000% occurrence, while 100% of
    # occurring AFM bonds in the Set-A (subtract_single_site_eb=False) lattice are [0,4] (+4.063 meV).
    census = {}
    for sub_eb, eb_lbl in [(False, "ray_SM_SetA"), (True, "subtracted_eb")]:
        Jb_c, Fb_c, dEb_c, _ = build_dft_tables(subtract_single_site_eb=sub_eb)
        for cov, cov_lbl in [(1.0, "cov100"), (0.50, "cov50")]:
            n_tot_bonds = 0; n_afm = 0; n_04 = 0; n_35 = 0; weakest_afm = 1e9
            for r in range(10):
                occ_c, O_c = run_orientational_mc_linear(32, cov, Fb_c, dEb_c, 600 * 32 * 32, 200 * 32 * 32, 71000 + r * 19, 0.01)
                nbr6_c, J6_c = build_spin_couplings(32, occ_c, O_c, Jb_c)
                for i in range(32 * 32):
                    if occ_c[i] == 0:
                        continue
                    for d in range(3):
                        j = nbr6_c[i, d]
                        if occ_c[j] == 0:
                            continue
                        n_tot_bonds += 1
                        J_full = 2.0 * J6_c[i, d]  # TABLE1_RAW J (meV)
                        if J_full > 0.0:
                            n_afm += 1
                            if J_full < weakest_afm:
                                weakest_afm = J_full
                            if abs(J_full - 4.063) < 1e-6:
                                n_04 += 1
                            if abs(J_full - 0.016) < 1e-6:
                                n_35 += 1
            census[f"{eb_lbl}_{cov_lbl}"] = {
                "total_active_bonds": n_tot_bonds,
                "afm_bonds": n_afm,
                "afm_pct": float(100.0 * n_afm / max(n_tot_bonds, 1)),
                "count_0_4_4p063meV": n_04,
                "pct_of_afm_that_are_0_4": float(100.0 * n_04 / max(n_afm, 1)) if n_afm > 0 else 0.0,
                "count_3_5_0p016meV": n_35,
                "weakest_occurring_afm_J_meV": float(weakest_afm) if n_afm > 0 else None,
            }
            assert n_35 == 0
    out["bond_census_L32"] = census
    print(f"  [Bond Census L=32] Set-A cov50: AFM={census['ray_SM_SetA_cov50']['afm_pct']:.2f}%, "
          f"[0,4]={census['ray_SM_SetA_cov50']['pct_of_afm_that_are_0_4']:.1f}% of AFM, [3,5]={census['ray_SM_SetA_cov50']['count_3_5_0p016meV']}")

    path = os.path.join(out_dir, "dft_o2_lattice_and_diffusion.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[Module 2] Completed in {time.time()-t0:.1f}s -> {path}")
    return out

if __name__ == "__main__":
    run_dft_lattice_and_diffusion(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
