#!/usr/bin/env python3
"""
Module 2 (PC-000484): Exact DFT O2/Al2O3(0001) Spin Lattice (Ray et al., arXiv:2602.09471 Table I)
Finite-Size Scaling (L = 16, 20, 32, 48, 64), Demonstrably Equilibrated Spin MC (Hot/Cold
Wall-Free Agreement, Multi-Seed Cooling + Reverse-Heating Annealing, Parallel-Tempering Cross-Check,
Energies & Per-Realization Spreads), Percolation Cluster Catalogs, Exact Bond Census, and
Second-Principles Fast Spin-Diffusion / Paramagnon Linear-Response Solver (extending Nava Aquino
& de Sousa, arXiv:2207.10033).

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
            nbr_fwd[i, 2] = ((iy - 1) % L) * L + ix
            nbr_rev[i, 0] = iy * L + ((ix - 1 + L) % L)
            nbr_rev[i, 1] = ((iy - 1) % L) * L + ((ix + 1) % L)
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
def total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins, anis_meV, anis_quad):
    e_ex = 0.0
    e_an = 0.0
    for i in range(N):
        if occ[i] == 0:
            continue
        sx, sy, sz = spins[i, 0], spins[i, 1], spins[i, 2]
        for k in range(6):
            j = nbr6[i, k]
            Jij = J6[i, k]
            if Jij != 0.0:
                e_ex += 0.5 * Jij * (sx*spins[j,0] + sy*spins[j,1] + sz*spins[j,2])
        oi = O[i]
        d = O_vec[oi,0]*sx + O_vec[oi,1]*sy + O_vec[oi,2]*sz
        e_an += anis_meV * (d*d if anis_quad else abs(d))
    return e_ex + e_an

@njit
def measure_Cr(L, occ, spins):
    r_max = L // 2
    C_sum = np.zeros(r_max + 1, dtype=np.float64)
    C_cnt = np.zeros(r_max + 1, dtype=np.float64)
    for iy in range(L):
        for ix in range(L):
            i = iy * L + ix
            if occ[i] == 0:
                continue
            sx, sy, sz = spins[i, 0], spins[i, 1], spins[i, 2]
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
    C_r = np.zeros(r_max + 1, dtype=np.float64)
    C_r[0] = 1.0
    for r in range(1, r_max + 1):
        if C_cnt[r] > 0:
            C_r[r] = C_sum[r] / C_cnt[r]
    return C_r

@njit
def sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, step_scale, anis_meV, anis_quad, rev):
    """Symmetric forward/reverse Metropolis sweep."""
    for idx in range(N):
        i = (N - 1 - idx) if rev else idx
        if occ[i] == 0:
            continue
        ox, oy, oz = spins[i, 0], spins[i, 1], spins[i, 2]
        if np.random.random() < 0.8:
            rx, ry, rz = random_unit_vec()
            nx = ox + step_scale * rx; ny = oy + step_scale * ry; nz = oz + step_scale * rz
            inv = 1.0 / np.sqrt(nx*nx + ny*ny + nz*nz)
            nx *= inv; ny *= inv; nz *= inv
        else:
            nx, ny, nz = random_unit_vec()
        hx = 0.0; hy = 0.0; hz = 0.0
        for k in range(6):
            j = nbr6[i, k]; Jij = J6[i, k]
            if Jij != 0.0:
                hx += Jij * spins[j, 0]; hy += Jij * spins[j, 1]; hz += Jij * spins[j, 2]
        dE_ex = (nx - ox)*hx + (ny - oy)*hy + (nz - oz)*hz
        oi = O[i]
        do = O_vec[oi,0]*ox + O_vec[oi,1]*oy + O_vec[oi,2]*oz
        dn = O_vec[oi,0]*nx + O_vec[oi,1]*ny + O_vec[oi,2]*nz
        dE = dE_ex + anis_meV * ((dn*dn - do*do) if anis_quad else (abs(dn) - abs(do)))
        if dE <= 0.0 or np.random.random() < np.exp(-beta * dE):
            spins[i, 0] = nx; spins[i, 1] = ny; spins[i, 2] = nz

@njit
def sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev):
    """Exact microcanonical reflection around local exchange field, Metropolis-checked on anisotropy."""
    for idx in range(N):
        i = (N - 1 - idx) if rev else idx
        if occ[i] == 0:
            continue
        hx = 0.0; hy = 0.0; hz = 0.0
        for k in range(6):
            j = nbr6[i, k]; Jij = J6[i, k]
            if Jij != 0.0:
                hx -= Jij * spins[j, 0]; hy -= Jij * spins[j, 1]; hz -= Jij * spins[j, 2]
        h2 = hx*hx + hy*hy + hz*hz
        if h2 < 1e-24:
            continue
        ox, oy, oz = spins[i, 0], spins[i, 1], spins[i, 2]
        fac = 2.0 * (ox*hx + oy*hy + oz*hz) / h2
        nx = fac * hx - ox; ny = fac * hy - oy; nz = fac * hz - oz
        oi = O[i]
        do = O_vec[oi,0]*ox + O_vec[oi,1]*oy + O_vec[oi,2]*oz
        dn = O_vec[oi,0]*nx + O_vec[oi,1]*ny + O_vec[oi,2]*nz
        dE_an = anis_meV * ((dn*dn - do*do) if anis_quad else (abs(dn) - abs(do)))
        if dE_an <= 0.0 or np.random.random() < np.exp(-beta * dE_an):
            inv = 1.0 / np.sqrt(nx*nx + ny*ny + nz*nz)
            spins[i, 0] = nx * inv; spins[i, 1] = ny * inv; spins[i, 2] = nz * inv

@njit
def wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes):
    """Exact embedded-Ising Wolff inversion s_i -> -s_i (preserves |O_i . s_i| identically at B=0)."""
    seed_site = np.random.randint(0, N)
    if occ[seed_site] == 0:
        return
    sp_top = 0; stack[sp_top] = seed_site; sp_top += 1; in_cl[seed_site] = 1
    cl_len = 0
    while sp_top > 0:
        sp_top -= 1; u = stack[sp_top]; cl_nodes[cl_len] = u; cl_len += 1
        sux, suy, suz = spins[u, 0], spins[u, 1], spins[u, 2]
        for k in range(6):
            v = nbr6[u, k]
            if in_cl[v] == 0 and occ[v] == 1:
                sat = -2.0 * J6[u, k] * (sux*spins[v,0] + suy*spins[v,1] + suz*spins[v,2])
                if sat > 0.0 and np.random.random() < 1.0 - np.exp(-beta * sat):
                    in_cl[v] = 1; stack[sp_top] = v; sp_top += 1
    for idx in range(cl_len):
        u = cl_nodes[idx]
        spins[u, 0] = -spins[u, 0]; spins[u, 1] = -spins[u, 1]; spins[u, 2] = -spins[u, 2]
        in_cl[u] = 0

@njit
def wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes):
    """Exact Wolff reflection with normal perpendicular to seed site's O_vec (100% accepted inside same-O domains)."""
    seed_site = np.random.randint(0, N)
    if occ[seed_site] == 0:
        return
    os_idx = O[seed_site]
    ox, oy, oz = O_vec[os_idx, 0], O_vec[os_idx, 1], O_vec[os_idx, 2]
    while True:
        ux, uy, uz = random_unit_vec()
        dot = ux*ox + uy*oy + uz*oz
        rx = ux - dot*ox; ry = uy - dot*oy; rz = uz - dot*oz
        r2 = rx*rx + ry*ry + rz*rz
        if r2 > 1e-8:
            inv = 1.0 / np.sqrt(r2)
            rx *= inv; ry *= inv; rz *= inv
            break
    sp_top = 0; stack[sp_top] = seed_site; sp_top += 1; in_cl[seed_site] = 1
    cl_len = 0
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
    if dE_res <= 0.0 or np.random.random() < np.exp(-beta * dE_res):
        for idx in range(cl_len):
            u = cl_nodes[idx]
            sr = spins[u,0]*rx + spins[u,1]*ry + spins[u,2]*rz
            spins[u,0] -= 2.0*sr*rx; spins[u,1] -= 2.0*sr*ry; spins[u,2] -= 2.0*sr*rz
    for idx in range(cl_len):
        in_cl[cl_nodes[idx]] = 0

@njit
def run_equil_single_T(L, occ, O, nbr6, J6, O_vec, T_K, anis_meV, anis_quad,
                       n_eq, n_meas, thin, seed, cold_start):
    """Direct single-temperature spin MC (HOT or COLD start) with Metropolis + Overrelax + Wolff."""
    np.random.seed(seed)
    N = L * L
    n_occ = 0
    spins = np.zeros((N, 3), dtype=np.float64)
    o0 = O[0]
    ox0, oy0 = O_vec[o0, 0], O_vec[o0, 1]
    nrm0 = np.sqrt(ox0*ox0 + oy0*oy0)
    for i in range(N):
        if occ[i] == 1:
            n_occ += 1
            if cold_start:
                spins[i, 0] = -oy0 / nrm0; spins[i, 1] = ox0 / nrm0; spins[i, 2] = 0.0
            else:
                ux, uy, uz = random_unit_vec()
                spins[i, 0] = ux; spins[i, 1] = uy; spins[i, 2] = uz
    beta = 1.0 / (KB_MEV_PER_K * T_K)
    ss = min(1.0, max(0.06, np.sqrt(T_K / 0.4)))
    stack = np.empty(N, dtype=np.int32)
    in_cl = np.zeros(N, dtype=np.int8)
    cl_nodes = np.empty(N, dtype=np.int32)
    r_max = L // 2
    C_acc = np.zeros(r_max + 1, dtype=np.float64)
    E_acc = 0.0
    E2_acc = 0.0
    meas_cnt = 0
    total_sweeps = n_eq + n_meas * thin
    for sw in range(total_sweeps):
        rev = (sw & 1) == 1
        sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, ss, anis_meV, anis_quad, rev)
        sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev)
        if sw % 2 == 0:
            wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes)
            wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes)
        if sw >= n_eq and (sw - n_eq) % thin == 0 and meas_cnt < n_meas:
            Cr = measure_Cr(L, occ, spins)
            for rr in range(r_max + 1):
                C_acc[rr] += Cr[rr]
            e = total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins, anis_meV, anis_quad) / n_occ
            E_acc += e; E2_acc += e * e
            meas_cnt += 1
    C_acc /= meas_cnt
    E_mean = E_acc / meas_cnt
    E_std = np.sqrt(max(E2_acc / meas_cnt - E_mean * E_mean, 0.0))
    return C_acc, E_mean, E_std

@njit
def run_anneal_ladder(L, occ, O, nbr6, J6, O_vec, T_sched, anis_meV, anis_quad,
                      n_cool_step, n_eq_plate, n_meas, thin, seed, init_spins, use_init):
    """
    Smoothly ramp across temperature schedule T_sched (either cooling from 1.2 K down to 0.04 K,
    or reverse heating from an equilibrated 0.04 K state back up to 0.80 K).
    """
    np.random.seed(seed)
    N = L * L
    n_occ = 0
    spins = np.zeros((N, 3), dtype=np.float64)
    for i in range(N):
        if occ[i] == 1:
            n_occ += 1
            if use_init:
                spins[i, 0] = init_spins[i, 0]; spins[i, 1] = init_spins[i, 1]; spins[i, 2] = init_spins[i, 2]
            else:
                ux, uy, uz = random_unit_vec()
                spins[i, 0] = ux; spins[i, 1] = uy; spins[i, 2] = uz

    stack = np.empty(N, dtype=np.int32)
    in_cl = np.zeros(N, dtype=np.int8)
    cl_nodes = np.empty(N, dtype=np.int32)

    nT = len(T_sched)
    r_max = L // 2
    C_out = np.zeros((nT, r_max + 1), dtype=np.float64)
    E_out = np.zeros(nT, dtype=np.float64)

    T_prev = 1.2 if not use_init else T_sched[0]
    sw_glob = 0

    for ti in range(nT):
        T_tgt = T_sched[ti]
        if ti > 0 or (not use_init):
            for s in range(n_cool_step):
                frac = float(s + 1) / float(max(n_cool_step, 1))
                T_cur = T_prev * ((T_tgt / T_prev) ** frac)
                beta = 1.0 / (KB_MEV_PER_K * T_cur)
                ss = min(1.0, max(0.06, np.sqrt(T_cur / 0.4)))
                rev = (sw_glob & 1) == 1
                sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, ss, anis_meV, anis_quad, rev)
                sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev)
                if sw_glob % 2 == 0:
                    wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes)
                    wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes)
                sw_glob += 1
        T_prev = T_tgt
        beta = 1.0 / (KB_MEV_PER_K * T_tgt)
        ss = min(1.0, max(0.06, np.sqrt(T_tgt / 0.4)))
        for s in range(n_eq_plate):
            rev = (sw_glob & 1) == 1
            sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, ss, anis_meV, anis_quad, rev)
            sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev)
            if sw_glob % 2 == 0:
                wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes)
                wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes)
            sw_glob += 1
        C_acc = np.zeros(r_max + 1, dtype=np.float64)
        E_acc = 0.0
        for _ in range(n_meas):
            for _ in range(thin):
                rev = (sw_glob & 1) == 1
                sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, ss, anis_meV, anis_quad, rev)
                sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, rev)
                if sw_glob % 2 == 0:
                    wolff_inversion(N, occ, nbr6, J6, spins, beta, stack, in_cl, cl_nodes)
                    wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins, beta, anis_meV, anis_quad, stack, in_cl, cl_nodes)
                sw_glob += 1
            Cr = measure_Cr(L, occ, spins)
            for rr in range(r_max + 1):
                C_acc[rr] += Cr[rr]
            E_acc += total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins, anis_meV, anis_quad) / n_occ
        C_out[ti] = C_acc / n_meas
        E_out[ti] = E_acc / n_meas
    return C_out, E_out, spins

@njit
def run_pt_fast(L, occ, O, nbr6, J6, O_vec, temps, meas_idxs, anis_meV, anis_quad,
                n_eq, n_meas, thin, swap_every, seed, cold_start, use_wolff):
    """Exact Parallel Tempering (Replica Exchange MC) for detailed-balance & equilibration cross-checks."""
    np.random.seed(seed)
    N = L * L
    R = len(temps)
    betas = 1.0 / (KB_MEV_PER_K * temps)
    step_scales = np.empty(R, dtype=np.float64)
    for r in range(R):
        step_scales[r] = min(1.0, max(0.06, np.sqrt(temps[r] / 0.4)))
    spins = np.zeros((R, N, 3), dtype=np.float64)
    n_occ = 0
    for i in range(N):
        if occ[i] == 1: n_occ += 1
    for r in range(R):
        for i in range(N):
            if occ[i] == 1:
                if cold_start:
                    spins[r, i, 0] = 0.0; spins[r, i, 1] = 1.0; spins[r, i, 2] = 0.0
                else:
                    ux, uy, uz = random_unit_vec()
                    spins[r, i, 0] = ux; spins[r, i, 1] = uy; spins[r, i, 2] = uz
    rep_at_T = np.arange(R, dtype=np.int32)
    stack = np.empty(N, dtype=np.int32)
    in_cl = np.zeros(N, dtype=np.int8)
    cl_nodes = np.empty(N, dtype=np.int32)
    n_mT = len(meas_idxs)
    r_max = L // 2
    C_acc = np.zeros((n_mT, r_max + 1), dtype=np.float64)
    E_acc = np.zeros(n_mT, dtype=np.float64)
    swap_acc = np.zeros(R - 1, dtype=np.int64)
    swap_att = np.zeros(R - 1, dtype=np.int64)
    E_cur = np.empty(R, dtype=np.float64)
    total_sweeps = n_eq + n_meas * thin
    meas_cnt = 0
    swap_round = 0
    for sw in range(total_sweeps):
        rev = (sw & 1) == 1
        for t in range(R):
            rep = rep_at_T[t]
            sweep_metro_sym(N, occ, O, nbr6, J6, O_vec, spins[rep], betas[t], step_scales[t], anis_meV, anis_quad, rev)
            sweep_overrelax_sym(N, occ, O, nbr6, J6, O_vec, spins[rep], betas[t], anis_meV, anis_quad, rev)
            if use_wolff and (sw % 4 == 0):
                wolff_inversion(N, occ, nbr6, J6, spins[rep], betas[t], stack, in_cl, cl_nodes)
                wolff_easyplane(N, occ, O, nbr6, J6, O_vec, spins[rep], betas[t], anis_meV, anis_quad, stack, in_cl, cl_nodes)
        if R > 1 and (sw % swap_every == 0):
            for t in range(R):
                E_cur[t] = total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins[rep_at_T[t]], anis_meV, anis_quad)
            for parity in range(2):
                p = (swap_round + parity) % 2
                for t in range(p, R - 1, 2):
                    swap_att[t] += 1
                    delta = (betas[t] - betas[t + 1]) * (E_cur[t] - E_cur[t + 1])
                    if delta >= 0.0 or np.random.random() < np.exp(delta):
                        swap_acc[t] += 1
                        tmp_r = rep_at_T[t]; rep_at_T[t] = rep_at_T[t + 1]; rep_at_T[t + 1] = tmp_r
                        tmp_e = E_cur[t]; E_cur[t] = E_cur[t + 1]; E_cur[t + 1] = tmp_e
            swap_round += 1
        if sw >= n_eq and (sw - n_eq) % thin == 0 and meas_cnt < n_meas:
            for mi in range(n_mT):
                t = meas_idxs[mi]
                rep = rep_at_T[t]
                Cr = measure_Cr(L, occ, spins[rep])
                for rr in range(r_max + 1):
                    C_acc[mi, rr] += Cr[rr]
                E_acc[mi] += total_energy_spin(N, occ, O, nbr6, J6, O_vec, spins[rep], anis_meV, anis_quad) / n_occ
            meas_cnt += 1
    C_acc /= meas_cnt
    E_acc /= meas_cnt
    return C_acc, E_acc, swap_acc / np.maximum(swap_att, 1)

@njit
def run_spin_mc(L, occ, O, nbr6, J6, O_vec, T_K, B_T, B_angle_rad,
                anis_meV, anis_quad, n_eq, n_meas, thin, seed, cold_start=False):
    """Original baseline Metropolis + 3D-Wolff MC (retained for J=0 Langevin check and 800-sweep failure diagnostic)."""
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

def build_pt_ladder(T_targets, R_total):
    temps = np.geomspace(T_targets[0], T_targets[-1], R_total)
    idxs = []
    for Tt in T_targets:
        idx = int(np.argmin(np.abs(temps - Tt)))
        temps[idx] = Tt
        idxs.append(idx)
    return temps, np.array(idxs, dtype=np.int32)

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
    out = {
        "limiting_checks": {},
        "ray_bkt_audit": {},
        "orient_quench_census_12seeds": {},
        "percolation_scaling": {},
        "fast_diffusion_paramagnon": {},
    }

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

    # Limiting check 2: Detailed-balance verification on L=6 frustrated mixed-orientation lattice (25 AFM bonds)
    occ6 = np.ones(36, dtype=np.int8)
    O6 = np.random.default_rng(123).choice([0, 2, 4], size=36).astype(np.int8)
    nbr6_6, J6_6 = build_spin_couplings(6, occ6, O6, J_bond)
    temps6 = np.array([0.04, 0.08, 0.12, 0.20, 0.35, 0.60, 1.00], dtype=np.float64)
    idxs6 = np.array([0, 2, 3, 6], dtype=np.int32)
    C_w, E_w, _ = run_pt_fast(6, occ6, O6, nbr6_6, J6_6, O_vec, temps6, idxs6, 0.037, False, 4000, 4000, 2, 2, 11, False, True)
    C_nw, E_nw, _ = run_pt_fast(6, occ6, O6, nbr6_6, J6_6, O_vec, temps6, idxs6, 0.037, False, 4000, 4000, 2, 2, 22, True, False)
    max_db_dE = float(np.max(np.abs(E_w - E_nw)))
    out["limiting_checks"]["detailed_balance_L6_frustrated"] = {
        "n_afm_bonds": int(np.sum(J6_6[:, :3] > 0.0)),
        "T_K": [float(temps6[i]) for i in idxs6],
        "E_wolff_hot_meV": [float(x) for x in E_w],
        "E_nowolff_cold_meV": [float(x) for x in E_nw],
        "max_abs_dE_meV": max_db_dE,
        "C3_wolff_hot": [float(C_w[i, 3]) for i in range(len(idxs6))],
        "C3_nowolff_cold": [float(C_nw[i, 3]) for i in range(len(idxs6))],
    }
    assert max_db_dE < 1e-3

    # Limiting check 3: Wall-free 800-sweep original hot-start failure diagnostic at L=48, 64 (T=40 mK)
    wf_ctrl = {}
    for L_ctrl in [48, 64]:
        occ_w = np.ones(L_ctrl * L_ctrl, dtype=np.int8); O_w = np.zeros(L_ctrl * L_ctrl, dtype=np.int8)
        nbr_w, J_w = build_spin_couplings(L_ctrl, occ_w, O_w, J_bond)
        Cr_old, _, sp_old = run_spin_mc(L_ctrl, occ_w, O_w, nbr_w, J_w, O_vec, 0.04, 0.0, 0.0, 0.037, False, 800, 300, 2, 7000 + L_ctrl, cold_start=False)
        E_old = float(total_energy_spin(L_ctrl * L_ctrl, occ_w, O_w, nbr_w, J_w, O_vec, sp_old, 0.037, False) / (L_ctrl * L_ctrl))
        wf_ctrl[f"L{L_ctrl}"] = {
            "old_800sw_hot_CL2": float(Cr_old[L_ctrl // 2]),
            "old_800sw_hot_eta17": fit_eta(Cr_old, 1, 7),
            "old_800sw_hot_E_meV": E_old,
        }
    out["limiting_checks"]["wallfree_800sweep_failure_control"] = wf_ctrl

    # Limiting check 4: True high-swap Parallel Tempering (HOT vs COLD, R=36) on frustrated L=20 d=3 vs Annealing
    occ20_3, O20_3 = run_orientational_mc_linear(20, 1.0, F_bond, dEb, 2500*400, 800*400, 3000 + 20*31 + 3*7, 0.01)
    nbr20_3, J20_3 = build_spin_couplings(20, occ20_3, O20_3, J_bond)
    T_pt20_tgt = [0.04, 0.12, 0.20, 0.50, 0.70, 0.80]
    temps20, idxs20 = build_pt_ladder(T_pt20_tgt, 36)
    C_pth, E_pth, srh20 = run_pt_fast(20, occ20_3, O20_3, nbr20_3, J20_3, O_vec, temps20, idxs20, 0.037, False, 2000, 400, 3, 2, 101, False, True)
    C_ptc, E_ptc, src20 = run_pt_fast(20, occ20_3, O20_3, nbr20_3, J20_3, O_vec, temps20, idxs20, 0.037, False, 2000, 400, 3, 2, 202, True, True)
    out["limiting_checks"]["pt_hot_vs_cold_L20_d3"] = {
        "n_replicas": 36,
        "min_swap_rate": float(min(np.min(srh20), np.min(src20))),
        "median_swap_rate": float(np.median(srh20)),
        "T_K": T_pt20_tgt,
        "HOT_CL2": [float(C_pth[i, 10]) for i in range(len(T_pt20_tgt))],
        "COLD_CL2": [float(C_ptc[i, 10]) for i in range(len(T_pt20_tgt))],
        "HOT_E_meV": [float(x) for x in E_pth],
        "COLD_E_meV": [float(x) for x in E_ptc],
        "HOT_eta17": [fit_eta(C_pth[i], 1, 7) for i in range(len(T_pt20_tgt))],
        "COLD_eta17": [fit_eta(C_ptc[i], 1, 7) for i in range(len(T_pt20_tgt))],
        "max_abs_dE_0p04_0p12_meV": float(max(abs(E_pth[0] - E_ptc[0]), abs(E_pth[1] - E_ptc[1]))),
    }
    assert out["limiting_checks"]["pt_hot_vs_cold_L20_d3"]["max_abs_dE_0p04_0p12_meV"] < 5e-4
    print(f"  [Limiting Checks] L=6 DB max|dE|={max_db_dE:.2e} meV; L=20 d=3 PT HOT/COLD @40mK: "
          f"C(10)={C_pth[0,10]:+.4f}/{C_ptc[0,10]:+.4f}, E={E_pth[0]:.5f}/{E_ptc[0]:.5f}")

    # Part A: Demonstrably Equilibrated Ray et al. (2602.09471) Audit across L = 16, 20, 32, 48, 64
    T_grid = np.array([0.04, 0.12, 0.20, 0.30, 0.50, 0.70, 0.80], dtype=np.float64)
    T_down = T_grid[::-1].copy()
    T_up = T_grid.copy()
    nT = len(T_grid)
    out["ray_bkt_audit"]["T_grid_K"] = [float(x) for x in T_grid]

    for L in [16, 20, 32, 48, 64]:
        # 1. Wall-free uniform Set-A lattice: HOT vs COLD direct agreement at T = 0.04, 0.12, 0.70, 0.80 K
        occ_u = np.ones(L * L, dtype=np.int8); O_u = np.zeros(L * L, dtype=np.int8)
        nbr6_u, J6_u = build_spin_couplings(L, occ_u, O_u, J_bond)
        unif_res = {}
        for T_u in [0.04, 0.12, 0.70, 0.80]:
            nm_u, th_u = (600, 3) if T_u >= 0.70 else (400, 2)
            Ch, Eh, _ = run_equil_single_T(L, occ_u, O_u, nbr6_u, J6_u, O_vec, T_u, 0.037, False, 3000, nm_u, th_u, 3100 + L + int(round(T_u*100)), False)
            Cc, Ec, _ = run_equil_single_T(L, occ_u, O_u, nbr6_u, J6_u, O_vec, T_u, 0.037, False, 3000, nm_u, th_u, 4100 + L + int(round(T_u*100)), True)
            lbl = f"{T_u:.2f}K"
            unif_res[lbl] = {
                "hot_CL2": float(Ch[L//2]), "cold_CL2": float(Cc[L//2]),
                "mean_CL2": float(0.5 * (Ch[L//2] + Cc[L//2])),
                "hot_eta17": fit_eta(Ch, 1, min(7, L//2)), "cold_eta17": fit_eta(Cc, 1, min(7, L//2)),
                "mean_eta17": fit_eta(0.5 * (Ch + Cc), 1, min(7, L//2)),
                "hot_E_meV": float(Eh), "cold_E_meV": float(Ec),
                "abs_dE_meV": float(abs(Eh - Ec)),
            }
            assert abs(Eh - Ec) < (2e-4 if T_u <= 0.12 else 1.5e-3)
        eta70 = unif_res["0.70K"]["mean_eta17"]
        eta80 = unif_res["0.80K"]["mean_eta17"]
        unif_res["T_BKT_interp_K"] = float(0.70 + 0.10 * (0.25 - eta70) / (eta80 - eta70)) if eta80 > eta70 else None

        # 2. Quenched-wall realizations (exact original seeds 3000 + L*31 + d*7)
        #    Demonstrated equilibration via 2 independent cooling ladders (1.2 K -> 0.04 K) + 1 reverse heating
        #    ladder (0.04 K -> 0.80 K) + direct cold-start energy comparison at 0.04 K.
        n_q = 6 if L <= 20 else 4
        reals_out = []
        Cr_ens_by_T = [[] for _ in range(nT)]
        dummy_sp = np.zeros((L * L, 3), dtype=np.float64)

        for d in range(n_q):
            occ_q, O_q = run_orientational_mc_linear(L, 1.0, F_bond, dEb, 2500 * L * L, 800 * L * L, 3000 + L * 31 + d * 7, 0.01)
            nbr6_q, J6_q = build_spin_couplings(L, occ_q, O_q, J_bond)
            n_afm = int(np.sum(J6_q[:, :3] > 0.0))
            afm_pct = float(100.0 * n_afm / (3 * L * L))
            ocnt = np.bincount(O_q, minlength=6)
            max_dom_frac = float(np.max(ocnt) / (L * L))

            C1_dn, E1_dn, sp1 = run_anneal_ladder(L, occ_q, O_q, nbr6_q, J6_q, O_vec, T_down, 0.037, False, 700, 1200, 250, 2, 1000 + L*100 + d*10 + 1, dummy_sp, False)
            C2_dn, E2_dn, sp2 = run_anneal_ladder(L, occ_q, O_q, nbr6_q, J6_q, O_vec, T_down, 0.037, False, 700, 1200, 250, 2, 1000 + L*100 + d*10 + 2, dummy_sp, False)
            best_sp = sp1 if E1_dn[-1] <= E2_dn[-1] else sp2
            C_up, E_up, _ = run_anneal_ladder(L, occ_q, O_q, nbr6_q, J6_q, O_vec, T_up, 0.037, False, 350, 1200, 250, 2, 1000 + L*100 + d*10 + 3, best_sp, True)
            C_cd04, E_cd04, _ = run_equil_single_T(L, occ_q, O_q, nbr6_q, J6_q, O_vec, 0.04, 0.037, False, 3000, 300, 2, 1000 + L*100 + d*10 + 4, True)

            by_T = {}
            for ti in range(nT):
                dn_i = nT - 1 - ti
                T_lbl = f"{T_grid[ti]:.2f}K"
                c1 = C1_dn[dn_i]; c2 = C2_dn[dn_i]; cu = C_up[ti]
                e1 = float(E1_dn[dn_i]); e2 = float(E2_dn[dn_i]); eu = float(E_up[ti])
                c_avg = (c1 + c2 + cu) / 3.0
                Cr_ens_by_T[ti].append(c_avg)
                by_T[T_lbl] = {
                    "cool1_CL2": float(c1[L//2]), "cool2_CL2": float(c2[L//2]), "heat_CL2": float(cu[L//2]),
                    "eq_CL2": float(c_avg[L//2]),
                    "cool1_E_meV": e1, "cool2_E_meV": e2, "heat_E_meV": eu,
                    "eq_E_meV": float((e1 + e2 + eu) / 3.0),
                    "max_branch_dE_meV": float(max(abs(e1 - e2), abs(e1 - eu), abs(e2 - eu))),
                    "cool1_eta17": fit_eta(c1, 1, min(7, L//2)),
                    "cool2_eta17": fit_eta(c2, 1, min(7, L//2)),
                    "heat_eta17": fit_eta(cu, 1, min(7, L//2)),
                    "eq_eta17": fit_eta(c_avg, 1, min(7, L//2)),
                }
            reals_out.append({
                "d": d,
                "n_afm_bonds": n_afm,
                "afm_pct": afm_pct,
                "O_counts_024": [int(ocnt[0]), int(ocnt[2]), int(ocnt[4])],
                "max_domain_frac": max_dom_frac,
                "cold_direct_0p04K": {
                    "CL2": float(C_cd04[L//2]),
                    "eta17": fit_eta(C_cd04, 1, min(7, L//2)),
                    "E_meV": float(E_cd04),
                },
                "by_T": by_T,
            })

        # Ensemble summaries across the n_q realizations at every temperature
        q_sum = {}
        for ti in range(nT):
            T_lbl = f"{T_grid[ti]:.2f}K"
            cl2s = [r["by_T"][T_lbl]["eq_CL2"] for r in reals_out]
            es = [r["by_T"][T_lbl]["eq_E_meV"] for r in reals_out]
            etas = [r["by_T"][T_lbl]["eq_eta17"] for r in reals_out]
            dEs = [r["by_T"][T_lbl]["max_branch_dE_meV"] for r in reals_out]
            C_mean_r = np.mean(Cr_ens_by_T[ti], axis=0)
            q_sum[T_lbl] = {
                "CL2_mean": float(np.mean(cl2s)), "CL2_std": float(np.std(cl2s)),
                "CL2_min": float(np.min(cl2s)), "CL2_max": float(np.max(cl2s)),
                "C6_mean": float(C_mean_r[min(6, L//2)]),
                "E_mean_meV": float(np.mean(es)), "E_std_meV": float(np.std(es)),
                "max_branch_dE_meV": float(np.max(dEs)),
                "eta17_of_mean_C": fit_eta(C_mean_r, 1, min(7, L//2)),
                "eta17_per_real_min": float(np.nanmin(etas)),
                "eta17_per_real_max": float(np.nanmax(etas)),
            }

        out["ray_bkt_audit"][f"L{L}"] = {
            "n_realizations": n_q,
            "quench_afm_pct_mean": float(np.mean([r["afm_pct"] for r in reals_out])),
            "quench_afm_pct_std": float(np.std([r["afm_pct"] for r in reals_out])),
            "uniform": unif_res,
            "quench_summary": q_sum,
            "quench_realizations": reals_out,
        }
        print(f"  [Ray Audit] L={L:2d}: uniform T_BKT={unif_res['T_BKT_interp_K']:.3f} K "
              f"(40mK C(L/2) hot/cold={unif_res['0.04K']['hot_CL2']:.3f}/{unif_res['0.04K']['cold_CL2']:.3f}) | "
              f"quench 40mK C(L/2)={q_sum['0.04K']['CL2_mean']:+.3f} [{q_sum['0.04K']['CL2_min']:+.3f}, {q_sum['0.04K']['CL2_max']:+.3f}] "
              f"eta(meanC)={q_sum['0.04K']['eta17_of_mean_C']:.3f}, max_dE={q_sum['0.04K']['max_branch_dE_meV']:.1e} | "
              f"120mK C(L/2)={q_sum['0.12K']['CL2_mean']:+.3f}, eta(meanC)={q_sum['0.12K']['eta17_of_mean_C']:.3f}")

    # Cross-check L=20 d=3 PT vs Annealing agreement
    an20_04 = out["ray_bkt_audit"]["L20"]["quench_realizations"][3]["by_T"]["0.04K"]
    pt20 = out["limiting_checks"]["pt_hot_vs_cold_L20_d3"]
    pt_vs_an_dE = abs(an20_04["eq_E_meV"] - 0.5 * (pt20["HOT_E_meV"][0] + pt20["COLD_E_meV"][0]))
    pt20["anneal_0p04K_CL2"] = an20_04["eq_CL2"]
    pt20["anneal_0p04K_E_meV"] = an20_04["eq_E_meV"]
    pt20["abs_dE_pt_vs_anneal_0p04K_meV"] = float(pt_vs_an_dE)
    assert pt_vs_an_dE < 2e-4

    # Extended 12-seed orientational quench domain census (L = 16..64)
    for L in [16, 20, 32, 48, 64]:
        n_w = 0; afms = []; mfracs = []
        for d in range(12):
            occ_o, O_o = run_orientational_mc_linear(L, 1.0, F_bond, dEb, 2500 * L * L, 800 * L * L, 3000 + L * 31 + d * 7, 0.01)
            nbr_o, J_o = build_spin_couplings(L, occ_o, O_o, J_bond)
            afm = float(100.0 * np.sum(J_o[:, :3] > 0.0) / (3 * L * L))
            afms.append(afm)
            if afm > 0.0: n_w += 1
            mfracs.append(float(np.max(np.bincount(O_o, minlength=6)) / (L * L)))
        out["orient_quench_census_12seeds"][f"L{L}"] = {
            "n_seeds": 12,
            "n_walled": n_w,
            "afm_pct_mean": float(np.mean(afms)),
            "afm_pct_std": float(np.std(afms)),
            "max_dom_frac_mean": float(np.mean(mfracs)),
            "max_dom_frac_median": float(np.median(mfracs)),
            "n_dominant_gt80pct": int(sum(f > 0.80 for f in mfracs)),
        }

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
                        J_full = 2.0 * J6_c[i, d]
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
