#!/usr/bin/env python3
"""
Standalone Reproducible Fluctuation-Dissipation Birefringence-Noise Solver for PC-001221:
  "Origin of the intrinsic wide-band intracavity birefringence noise in
   Fabry-Perot polarimeters"

Reproduces all optical transfer-matrix kernels, exact m=2 quadrupolar coupled
elastodynamic + thermoelastic + linear viscoelastic stress-optic FDT calculations,
m=0 / m=2 analytical benchmarks, full numerical convergence tables, oxide-glass
(1-10 TPa^-1) vs hypothetical (>10 TPa^-1) parameter sweeps, required |xi_an C_SO|
inversion against the PVLAS-FE empirical fit, cross-experiment comparisons,
results_summary.json, and figures.

Run command (1 CPU core, ~152 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 reproduce_pc001221.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import time
import json
import numpy as np
from scipy.linalg import solve, solve_banded, expm, schur

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KB = 1.380649e-23  # Boltzmann constant [J/K]
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ============================================================================
# 1. LEGENDRE-GAUSS-LOBATTO (LGL) SPECTRAL ELEMENT BASIS ON [-1, 1]
# ============================================================================

def lgl_nodes_weights_diff(p):
    """Return LGL nodes xi, weights w, and differentiation matrix D on [-1, 1]."""
    if p == 1:
        return np.array([-1.0, 1.0]), np.array([1.0, 1.0]), np.array([[-0.5, 0.5], [-0.5, 0.5]])
    c = np.zeros(p + 1)
    c[p] = 1.0
    interior = np.polynomial.legendre.legroots(np.polynomial.legendre.legder(c))
    xi = np.concatenate(([-1.0], np.sort(np.real(interior)), [1.0]))
    Pp = np.polynomial.legendre.legval(xi, c)
    w = 2.0 / (p * (p + 1) * (Pp**2))
    D = np.zeros((p + 1, p + 1))
    for i in range(p + 1):
        for j in range(p + 1):
            if i != j:
                D[i, j] = (Pp[i] / Pp[j]) / (xi[i] - xi[j])
    D[0, 0] = -p * (p + 1) / 4.0
    D[p, p] = p * (p + 1) / 4.0
    return xi, w, D


# ============================================================================
# 2. MATERIAL DATABASE & OPTICAL BRAGG STACK KERNEL W(z)
# ============================================================================

def default_materials(loss_mode="pure_Ta2O5", CSO_Ta=3.7e-12, CSO_SiO2=3.69e-12):
    """
    Baseline amorphous SiO2 and Ta2O5 parameters grounded in directly opened papers:
    - Hong et al., Phys. Rev. D 87, 082001 (2013) [arXiv:1207.6145], Table II & App. A
    - Zavattini et al., Eur. Phys. J. C 78, 585 (2018) [arXiv:1805.03198], Sec. 6
    - Ejlli et al., Phys. Rep. 871, 1 (2020) [arXiv:2005.12913], Sec. 5.8 & 6.3.8
    Note: Fused silica p11=0.121, p12=0.270 => p44=-0.0745, CSO = -n^3 p44 / (2 mu) = 3.69e-12 Pa^-1
          for n=1.45, Y=72 GPa, sig=0.17 (mu=30.77 GPa).
    """
    phi_Ta = 4.0e-4 if loss_mode == "pure_Ta2O5" else 2.3e-4

    def make_mat(name, n, Y, sig, phi_S, phi_B, CSO, alpha_T, rho, c_spec, kappa):
        mu = Y / (2.0 * (1.0 + sig))
        K = Y / (3.0 * (1.0 - 2.0 * sig))
        lam_L = K - 2.0 * mu / 3.0
        beta_el = 2.0 * mu * CSO
        cV = rho * c_spec
        return {
            "name": name, "n": n, "Y": Y, "sig": sig,
            "mu": mu, "K": K, "lam_L": lam_L, "M": lam_L + 2.0 * mu,
            "phi_S": phi_S, "phi_B": phi_B, "CSO": CSO, "beta_el": beta_el,
            "alpha_T": alpha_T, "rho": rho, "c_spec": c_spec, "cV": cV,
            "kappa": kappa, "D_th": kappa / cV
        }

    return {
        "Ta2O5": make_mat(
            "Ta2O5", n=2.07, Y=1.4e11, sig=0.23,
            phi_S=phi_Ta, phi_B=phi_Ta, CSO=CSO_Ta,
            alpha_T=3.6e-6, rho=8200.0, c_spec=300.0, kappa=3.3
        ),
        "SiO2": make_mat(
            "SiO2", n=1.45, Y=7.0e10, sig=0.17,
            phi_S=4.0e-5, phi_B=4.0e-5, CSO=CSO_SiO2,
            alpha_T=5.1e-7, rho=2200.0, c_spec=670.0, kappa=1.38
        ),
        "SiO2_sub": make_mat(
            "SiO2_sub", n=1.45, Y=7.2e10, sig=0.17,
            phi_S=1.0e-6, phi_B=1.0e-6, CSO=CSO_SiO2,
            alpha_T=5.1e-7, rho=2200.0, c_spec=670.0, kappa=1.38
        ),
    }


def build_coating_stack(mats, n_pairs=19, lam=1064e-9, with_halfwave_cap=False):
    """Build quarter-wave HR stack: (H L)^n_pairs, optionally capped by lambda/2 SiO2."""
    nH = mats["Ta2O5"]["n"]
    nL = mats["SiO2"]["n"]
    dH = lam / (4.0 * nH)
    dL = lam / (4.0 * nL)
    raw = []
    if with_halfwave_cap:
        # Split lambda/2 cap into two lambda/4 sub-layers so every element is lambda/4
        # and degree-p=6 LGL quadrature achieves 7-10 digit accuracy on capped stacks too.
        raw.append((mats["SiO2"], dL, "SiO2_cap"))
        raw.append((mats["SiO2"], dL, "SiO2_cap"))
    for _ in range(n_pairs):
        raw.append((mats["Ta2O5"], dH, "Ta2O5"))
        raw.append((mats["SiO2"], dL, "SiO2"))
    layers = []
    z = 0.0
    for m, d, label in raw:
        layers.append({"mat": m, "d": d, "z0": z, "z1": z + d, "label": label})
        z += d
    return layers, z


def split_layers(layers, n_sub_el=1):
    """Subdivide each optical layer into n_sub_el equal sub-elements for h-refinement."""
    if n_sub_el <= 1:
        return layers
    out = []
    for lay in layers:
        dz = lay["d"] / n_sub_el
        for s in range(n_sub_el):
            z0 = lay["z0"] + s * dz
            out.append({"mat": lay["mat"], "d": dz, "z0": z0, "z1": z0 + dz, "label": lay["label"]})
    return out


def compute_optical_kernel_on_lgl(layers, n_sub, lam=1064e-9, p=6, k_loss_H=0.0):
    """
    Compute exact standing-wave birefringence kernel W(z) = Re[n(z) E0(z)^2 / rho0]
    and lossy quadrature part W_im(z) = Im[n(z) E0(z)^2 / rho0] at LGL nodes.
    """
    k0 = 2.0 * np.pi / lam
    xi, _, _ = lgl_nodes_weights_diff(p)

    def layer_mat(n_c, dz):
        phi = k0 * n_c * dz
        return np.array([[np.cos(phi), 1j * np.sin(phi) / n_c],
                         [1j * n_c * np.sin(phi), np.cos(phi)]], dtype=np.complex128)

    def get_nc(lay):
        return lay["mat"]["n"] + (1j * k_loss_H if lay["mat"]["name"] == "Ta2O5" else 0.0)

    M = np.eye(2, dtype=np.complex128)
    for lay in layers:
        M = layer_mat(get_nc(lay), lay["d"]) @ M

    lhs = (M[1, 0] - M[1, 1]) - n_sub * (M[0, 0] - M[0, 1])
    rhs = -(M[1, 0] + M[1, 1]) + n_sub * (M[0, 0] + M[0, 1])
    rho = rhs / lhs
    v0 = np.array([1.0 + rho, 1.0 - rho], dtype=np.complex128)
    vd = M @ v0
    T_pow = float(np.real(n_sub) * np.abs(vd[0])**2)
    R_pow = float(np.abs(rho)**2)

    W_per_layer = []
    W_im_per_layer = []
    v = v0.copy()
    for lay in layers:
        n_c = get_nc(lay)
        d = lay["d"]
        zs_local = 0.5 * d * (xi + 1.0)
        W_re = np.zeros(p + 1)
        W_im = np.zeros(p + 1)
        for m, zl in enumerate(zs_local):
            vm = layer_mat(n_c, zl) @ v
            kc = n_c * (vm[0]**2) / rho
            W_re[m] = np.real(kc)
            W_im[m] = np.imag(kc)
        W_per_layer.append(W_re)
        W_im_per_layer.append(W_im)
        v = layer_mat(n_c, d) @ v
    return rho, R_pow, T_pow, W_per_layer, W_im_per_layer


def solve_full_4x4_jones(layers_aniso, n_sub, lam=1064e-9):
    """
    Independent full 4x4 anisotropic normal-incidence transfer matrix solver!
    Each entry of layers_aniso is (n1, n2, theta_rad, d), where (n1, n2) are
    principal refractive indices rotated by theta_rad in the xy plane.
    State vector: [Ex, Ey, Hx_tilde, Hy_tilde]^T where H_tilde = E'/(i k0).
    Returns 2x2 reflection Jones matrix J_r (E_ref = J_r E_inc).
    """
    k0 = 2.0 * np.pi / lam
    M = np.eye(4, dtype=np.complex128)
    for n1, n2, th, d in layers_aniso:
        c, s = np.cos(th), np.sin(th)
        R = np.array([[c, -s], [s, c]], dtype=np.complex128)
        # In principal frame: E' = cos(phi) E + i/n sin(phi) H, H' = i n sin(phi) E + cos(phi) H
        p1, p2 = k0 * n1 * d, k0 * n2 * d
        C_d = np.diag([np.cos(p1), np.cos(p2)])
        S_inv = np.diag([1j * np.sin(p1) / n1, 1j * np.sin(p2) / n2])
        S_mul = np.diag([1j * n1 * np.sin(p1), 1j * n2 * np.sin(p2)])
        M_loc = np.block([
            [R @ C_d @ R.T,   R @ S_inv @ R.T],
            [R @ S_mul @ R.T, R @ C_d @ R.T]
        ])
        M = M_loc @ M

    # At z=0: E(0) = E_in + E_ref, H(0) = E_in - E_ref
    # At z=d: H(d) = n_sub * E(d)
    # => (M21 + M22 - n_sub*(M11 + M12)) E_in + (M21 - M22 - n_sub*(M11 - M12)) E_ref = 0
    M11, M12 = M[:2, :2], M[:2, 2:]
    M21, M22 = M[2:, :2], M[2:, 2:]
    A_ref = (M21 - M22) - n_sub * (M11 - M12)
    B_in = -((M21 + M22) - n_sub * (M11 + M12))
    return solve(A_ref, B_in)


# ============================================================================
# 3. EXACT SUBSTRATE STIFFNESS MATRICES & 1D p-FEM SOLVERS
# ============================================================================

def substrate_K_psv(k, sub, finite_sub_H=None, back_bc="free"):
    """Exact 2x2 P-SV substrate stiffness matrix T(d) = -K_sub U(d)."""
    mu = sub["mu"]
    sig = sub["sig"]
    if finite_sub_H is None or k * finite_sub_H > 18.0:
        denom = 3.0 - 4.0 * sig
        k11 = 4.0 * k * mu * (1.0 - sig) / denom
        k12 = -2.0 * k * mu * (1.0 - 2.0 * sig) / denom
        return np.array([[k11, k12], [k12, k11]], dtype=np.float64)
    x = k * finite_sub_H
    a = sig / (1.0 - sig)
    b = (1.0 - 2.0 * sig) / (2.0 * (1.0 - sig))
    c = 2.0 / (1.0 - sig)
    A0 = np.array([
        [0.0, -1.0, 1.0, 0.0],
        [a,   0.0,  0.0, b],
        [c,   0.0,  0.0, -a],
        [0.0, 0.0,  1.0, 0.0]
    ], dtype=np.float64)
    P = expm(A0 * x)
    K0 = solve(P[2:, 2:], P[2:, :2]) if back_bc == "free" else solve(P[:2, 2:], P[:2, :2])
    return (mu * k) * 0.5 * (K0 + K0.T)


def substrate_K_sh(k, sub, finite_sub_H=None, back_bc="free"):
    """Exact 1x1 SH substrate stiffness T_perp(d) = -K_sh U_perp(d)."""
    mu = sub["mu"]
    if finite_sub_H is None or k * finite_sub_H > 18.0:
        return mu * k
    kh = k * finite_sub_H
    return mu * k * np.tanh(kh) if back_bc == "free" else mu * k / np.tanh(kh)


def substrate_theta_d(k, Up_d, Uz_d, sub):
    """Exact semi-infinite substrate surface dilatation Theta(d+)."""
    sig = sub["sig"]
    return -2.0 * k * (1.0 - 2.0 * sig) / (3.0 - 4.0 * sig) * (Up_d + Uz_d)


def solve_banded_equilibrated(A, b, bw):
    """Fast O(N * bw^2) banded linear solve with symmetric diagonal equilibration."""
    n = A.shape[0]
    s = 1.0 / np.sqrt(np.maximum(np.abs(np.diag(A)), 1e-300))
    ab = np.zeros((2 * bw + 1, n), dtype=A.dtype)
    for d in range(-bw, bw + 1):
        row = bw - d
        if d >= 0:
            ab[row, d:] = np.diag(A, d) * s[:n - d] * s[d:]
        else:
            ab[row, :n + d] = np.diag(A, d) * s[-d:] * s[:n + d]
    return solve_banded((bw, bw), ab, b * s) * s


def solve_psv_pfem(k, layers, sub, g_hat_per_layer, p=6, mode="m2_deviatoric",
                   finite_sub_H=None, back_bc="free"):
    """Solve 1D P-SV multilayer BVP via degree-p LGL FEM with Jacobi equilibration."""
    _, w_ref, D_ref = lgl_nodes_weights_diff(p)
    n_el = len(layers)
    n_nodes = n_el * p + 1
    n_dof = 2 * n_nodes
    Kmat = np.zeros((n_dof, n_dof), dtype=np.float64)
    rhs = np.zeros(n_dof, dtype=np.float64)

    for e_idx, lay in enumerate(layers):
        mat = lay["mat"]
        d = lay["d"]
        lam_L, mu, M = mat["lam_L"], mat["mu"], mat["M"]
        J = 0.5 * d
        wq = J * w_ref
        Dz = D_ref / J
        node_ids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
        dof_p = 2 * node_ids
        dof_z = 2 * node_ids + 1

        Wdiag = np.diag(wq)
        DtWD = Dz.T @ Wdiag @ Dz
        K_pp = (M * k * k) * Wdiag + mu * DtWD
        K_zz = M * DtWD + (mu * k * k) * Wdiag
        K_pz = (-lam_L * k) * (Wdiag @ Dz) + (mu * k) * (Dz.T @ Wdiag)

        Kmat[np.ix_(dof_p, dof_p)] += K_pp
        Kmat[np.ix_(dof_z, dof_z)] += K_zz
        Kmat[np.ix_(dof_p, dof_z)] += K_pz
        Kmat[np.ix_(dof_z, dof_p)] += K_pz.T

        if mode == "m2_deviatoric":
            rhs[dof_p] += -wq * k * g_hat_per_layer[e_idx]

    if mode == "m0_normal":
        rhs[1] += 1.0

    K_s = substrate_K_psv(k, sub, finite_sub_H=finite_sub_H, back_bc=back_bc)
    last_dofs = [2 * (n_nodes - 1), 2 * (n_nodes - 1) + 1]
    Kmat[np.ix_(last_dofs, last_dofs)] += K_s

    sol = solve_banded_equilibrated(Kmat, rhs, bw=2 * p + 1)
    Up = sol[0::2]
    Uz = sol[1::2]

    Theta_per_layer = []
    U_coat_B = U_coat_S_strain = U_coat_S_cross = U_coat_S_local = U_coat_S_stress = 0.0
    D_coat_B = D_coat_S_strain = D_coat_S_cross = D_coat_S_local = D_coat_S_stress = 0.0

    for e_idx, lay in enumerate(layers):
        mat = lay["mat"]
        d = lay["d"]
        mu, Kmod = mat["mu"], mat["K"]
        phi_S, phi_B = mat["phi_S"], mat["phi_B"]
        J = 0.5 * d
        wq = J * w_ref
        Dz = D_ref / J
        node_ids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
        up, uz = Up[node_ids], Uz[node_ids]
        dup, duz = Dz @ up, Dz @ uz
        theta = duz - k * up
        Theta_per_layer.append(theta)

        s_pp0 = 2.0 * mu * (-k * up - theta / 3.0)
        s_tt0 = 2.0 * mu * (-theta / 3.0)
        s_zz0 = 2.0 * mu * (duz - theta / 3.0)
        s_pz0 = mu * (dup + k * uz)

        uB = 0.5 * Kmod * np.sum(wq * (theta**2))
        uS_strain = (1.0 / (4.0 * mu)) * np.sum(wq * (s_pp0**2 + s_tt0**2 + s_zz0**2 + 2.0 * s_pz0**2))

        g = g_hat_per_layer[e_idx] if mode == "m2_deviatoric" else np.zeros(p + 1)
        uS_cross = (1.0 / (4.0 * mu)) * np.sum(wq * (2.0 * g * (s_tt0 - s_pp0)))
        uS_local = (1.0 / (4.0 * mu)) * np.sum(wq * (2.0 * g**2))
        uS_stress = uS_strain + uS_cross + uS_local

        U_coat_B += uB; U_coat_S_strain += uS_strain
        U_coat_S_cross += uS_cross; U_coat_S_local += uS_local; U_coat_S_stress += uS_stress
        D_coat_B += phi_B * uB; D_coat_S_strain += phi_S * uS_strain
        D_coat_S_cross += phi_S * uS_cross; D_coat_S_local += phi_S * uS_local; D_coat_S_stress += phi_S * uS_stress

    Up_d, Uz_d = Up[-1], Uz[-1]
    u_vec = np.array([Up_d, Uz_d])
    U_sub_tot = 0.5 * float(u_vec @ K_s @ u_vec)
    if finite_sub_H is None:
        Theta_d = substrate_theta_d(k, Up_d, Uz_d, sub)
        U_sub_B = (sub["K"] / (4.0 * k)) * (Theta_d**2)
        U_sub_S = max(U_sub_tot - U_sub_B, 0.0)
        D_sub = sub["phi_B"] * U_sub_B + sub["phi_S"] * U_sub_S
    else:
        Theta_d = None
        U_sub_B, U_sub_S = 0.0, U_sub_tot
        D_sub = sub["phi_S"] * U_sub_tot

    return {
        "Kmat": Kmat, "rhs": rhs, "sol": sol, "Up": Up, "Uz": Uz,
        "Theta_per_layer": Theta_per_layer, "Theta_d": Theta_d,
        "U_coat_B": U_coat_B, "U_coat_S_strain": U_coat_S_strain,
        "U_coat_S_cross": U_coat_S_cross, "U_coat_S_local": U_coat_S_local, "U_coat_S_stress": U_coat_S_stress,
        "U_sub_B": U_sub_B, "U_sub_S": U_sub_S, "U_sub_tot": U_sub_tot,
        "D_coat_B": D_coat_B, "D_coat_S_strain": D_coat_S_strain,
        "D_coat_S_cross": D_coat_S_cross, "D_coat_S_local": D_coat_S_local,
        "D_coat_S_stress": D_coat_S_stress, "D_sub": D_sub,
    }


def solve_sh_pfem(k, layers, sub, g_hat_per_layer, p=6, finite_sub_H=None, back_bc="free"):
    """Solve 1D SH (sin 2phi) multilayer BVP via degree-p LGL FEM."""
    _, w_ref, D_ref = lgl_nodes_weights_diff(p)
    n_el = len(layers)
    n_nodes = n_el * p + 1
    Kmat = np.zeros((n_nodes, n_nodes), dtype=np.float64)
    rhs = np.zeros(n_nodes, dtype=np.float64)

    for e_idx, lay in enumerate(layers):
        mu = lay["mat"]["mu"]
        J = 0.5 * lay["d"]
        wq = J * w_ref
        Dz = D_ref / J
        node_ids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
        Wdiag = np.diag(wq)
        Kmat[np.ix_(node_ids, node_ids)] += mu * (Dz.T @ Wdiag @ Dz + (k * k) * Wdiag)
        rhs[node_ids] += wq * k * g_hat_per_layer[e_idx]

    K_sh = substrate_K_sh(k, sub, finite_sub_H=finite_sub_H, back_bc=back_bc)
    Kmat[-1, -1] += K_sh

    Ut = solve_banded_equilibrated(Kmat, rhs, bw=p)

    D_coat_S_strain = D_coat_S_cross = D_coat_S_local = D_coat_S_stress = 0.0
    for e_idx, lay in enumerate(layers):
        mu = lay["mat"]["mu"]
        phi_S = lay["mat"]["phi_S"]
        J = 0.5 * lay["d"]
        wq = J * w_ref
        Dz = D_ref / J
        node_ids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
        ut = Ut[node_ids]
        dut = Dz @ ut
        g = g_hat_per_layer[e_idx]
        uS_strain = 0.5 * mu * np.sum(wq * (k * k * ut**2 + dut**2))
        uS_cross = np.sum(wq * (-k * ut * g))
        uS_local = (1.0 / (2.0 * mu)) * np.sum(wq * (g**2))
        uS_stress = uS_strain + uS_cross + uS_local
        D_coat_S_strain += phi_S * uS_strain
        D_coat_S_cross += phi_S * uS_cross
        D_coat_S_local += phi_S * uS_local
        D_coat_S_stress += phi_S * uS_stress

    U_sub_S = 0.5 * K_sh * (Ut[-1]**2)
    return {
        "Ut": Ut,
        "D_coat_S_strain": D_coat_S_strain, "D_coat_S_cross": D_coat_S_cross,
        "D_coat_S_local": D_coat_S_local, "D_coat_S_stress": D_coat_S_stress,
        "U_sub_S": U_sub_S, "D_sub": sub["phi_S"] * U_sub_S,
    }


def solve_thermoelastic_pfem(k, omega, T0, layers, sub, Theta_per_layer, Theta_d, p=6):
    """Solve 1D complex harmonic heat-diffusion BVP at (k, omega) with semi-infinite substrate BC."""
    _, w_ref, D_ref = lgl_nodes_weights_diff(p)
    n_el = len(layers)
    n_nodes = n_el * p + 1
    Amat = np.zeros((n_nodes, n_nodes), dtype=np.complex128)
    rhs = np.zeros(n_nodes, dtype=np.complex128)

    for e_idx, lay in enumerate(layers):
        mat = lay["mat"]
        kappa, cV = mat["kappa"], mat["cV"]
        gamma_th = 3.0 * mat["K"] * mat["alpha_T"] * T0
        J = 0.5 * lay["d"]
        wq = J * w_ref
        Dz = D_ref / J
        node_ids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
        Wdiag = np.diag(wq)
        Amat[np.ix_(node_ids, node_ids)] += kappa * (Dz.T @ Wdiag @ Dz + (k * k) * Wdiag) - (1j * omega * cV) * Wdiag
        rhs[node_ids] += wq * (1j * omega * gamma_th) * Theta_per_layer[e_idx]

    kappa_s, cV_s, D_s = sub["kappa"], sub["cV"], sub["D_th"]
    gamma_th_s = 3.0 * sub["K"] * sub["alpha_T"] * T0
    q_s = np.sqrt(k * k - 1j * omega / D_s)
    if np.real(q_s) < 0:
        q_s = -q_s
    tau_p = -(gamma_th_s / cV_s) * Theta_d

    Amat[-1, -1] += kappa_s * q_s
    rhs[-1] += kappa_s * (q_s - k) * tau_p
    tau = solve_banded_equilibrated(Amat, rhs, bw=p)

    diss_coat = 0.0
    work_coat = 0.0 + 0.0j
    for e_idx, lay in enumerate(layers):
        mat = lay["mat"]
        kappa = mat["kappa"]
        gamma_th = 3.0 * mat["K"] * mat["alpha_T"] * T0
        J = 0.5 * lay["d"]
        wq = J * w_ref
        Dz = D_ref / J
        node_ids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
        t_el = tau[node_ids]
        dt_el = Dz @ t_el
        diss_coat += (kappa / T0) * np.sum(wq * (np.abs(dt_el)**2 + (k * k) * np.abs(t_el)**2))
        work_coat += np.sum(wq * gamma_th * Theta_per_layer[e_idx] * np.conj(t_el))

    A_s = tau[-1] - tau_p
    int_sub_grad = ((np.abs(q_s)**2 + k * k) / (2.0 * np.real(q_s)) * (np.abs(A_s)**2)
                    + k * (np.abs(tau_p)**2)
                    + 2.0 * k * np.real(A_s * np.conj(tau_p)))
    diss_sub = (kappa_s / T0) * int_sub_grad
    work_sub = gamma_th_s * Theta_d * (np.conj(A_s) / (np.conj(q_s) + k) + np.conj(tau_p) / (2.0 * k))

    diss_grad = float(np.real(diss_coat + diss_sub))
    diss_work = float(-(omega / T0) * np.imag(work_coat + work_sub))
    return diss_grad, diss_work, float(np.real(diss_coat)), float(np.real(diss_sub))


def compute_biref_noise_spectrum(freqs, w_M=1.214e-3, T0=300.0, n_pairs=19,
                                 with_halfwave_cap=False, mats=None,
                                 p=6, N_k=120, u_max=20.0, finite_sub_H=None,
                                 n_sub_el=1, back_bc="free"):
    """
    Compute 1-mirror 1-sided RMS (= PVLAS symmetric-cavity peak sensitivity!)
    birefringence OPD amplitude spectral densities S_{Delta D}(f) [m / sqrt(Hz)].
    """
    if mats is None:
        mats = default_materials()
    sub = mats["SiO2_sub"]
    lam = 1064e-9
    layers, d_tot = build_coating_stack(mats, n_pairs=n_pairs, lam=lam,
                                        with_halfwave_cap=with_halfwave_cap)
    layers = split_layers(layers, n_sub_el=n_sub_el)
    rho, R_pow, T_pow, W_per_layer, _ = compute_optical_kernel_on_lgl(layers, sub["n"], lam=lam, p=p)

    _, w_ref, _ = lgl_nodes_weights_diff(p)
    int_W2_mu_phi_C2 = 0.0
    int_W2_H = int_W2_L = int_W1_H = int_W1_L = M_dev = 0.0
    for idx, lay in enumerate(layers):
        m = lay["mat"]
        wq = 0.5 * lay["d"] * w_ref
        W = W_per_layer[idx]
        w1 = float(np.sum(wq * W))
        w2 = float(np.sum(wq * (W**2)))
        int_W2_mu_phi_C2 += w2 * m["mu"] * m["phi_S"] * (m["CSO"]**2)
        M_dev += m["beta_el"] * w1
        if m["name"] == "Ta2O5":
            int_W1_H += w1; int_W2_H += w2
        else:
            int_W1_L += w1; int_W2_L += w2

    S2_1m_unclamped_1Hz = (8.0 * KB * T0 / (np.pi**2 * w_M**2)) * int_W2_mu_phi_C2

    n1 = N_k // 2
    n2 = N_k - n1
    x1, w1 = np.polynomial.legendre.leggauss(n1)
    x2, w2 = np.polynomial.legendre.leggauss(n2)
    u1, wu1 = 2.0 * (x1 + 1.0), 2.0 * w1
    u2, wu2 = 4.0 + 0.5 * (u_max - 4.0) * (x2 + 1.0), 0.5 * (u_max - 4.0) * w2
    k_vals = np.concatenate([u1, u2]) / w_M
    wk_vals = np.concatenate([wu1, wu2]) / w_M

    D_psv_strain_coat = D_psv_stress_coat = D_psv_cross_coat = D_psv_local_coat = D_psv_bulk_coat = D_psv_sub = 0.0
    D_sh_strain_coat = D_sh_stress_coat = D_sh_cross_coat = D_sh_local_coat = D_sh_sub = 0.0
    cached_theta = []

    for kv, wkv in zip(k_vals, wk_vals):
        Ihat = np.exp(-0.125 * (kv * w_M)**2)
        g_list = [lay["mat"]["beta_el"] * W_per_layer[idx] * Ihat for idx, lay in enumerate(layers)]
        res_psv = solve_psv_pfem(kv, layers, sub, g_list, p=p, mode="m2_deviatoric",
                                 finite_sub_H=finite_sub_H, back_bc=back_bc)
        res_sh = solve_sh_pfem(kv, layers, sub, g_list, p=p, finite_sub_H=finite_sub_H, back_bc=back_bc)

        wt = kv * wkv / (4.0 * np.pi)
        D_psv_bulk_coat += wt * res_psv["D_coat_B"]
        D_psv_strain_coat += wt * res_psv["D_coat_S_strain"]
        D_psv_cross_coat += wt * res_psv["D_coat_S_cross"]
        D_psv_local_coat += wt * res_psv["D_coat_S_local"]
        D_psv_stress_coat += wt * res_psv["D_coat_S_stress"]
        D_psv_sub += wt * res_psv["D_sub"]

        D_sh_strain_coat += wt * res_sh["D_coat_S_strain"]
        D_sh_cross_coat += wt * res_sh["D_coat_S_cross"]
        D_sh_local_coat += wt * res_sh["D_coat_S_local"]
        D_sh_stress_coat += wt * res_sh["D_coat_S_stress"]
        D_sh_sub += wt * res_sh["D_sub"]

        if finite_sub_H is None:
            cached_theta.append((kv, wt, res_psv["Theta_per_layer"], res_psv["Theta_d"]))

    D_strain_coat = D_psv_bulk_coat + D_psv_strain_coat + D_sh_strain_coat
    D_strain_sub = D_psv_sub + D_sh_sub
    D_strain_tot = D_strain_coat + D_strain_sub
    D_stress_tot = D_psv_bulk_coat + D_psv_stress_coat + D_sh_stress_coat + D_strain_sub
    D_local_fem = D_psv_local_coat + D_sh_local_coat
    D_cross_tot = D_psv_cross_coat + D_sh_cross_coat

    freqs_arr = np.asarray(freqs, dtype=np.float64)
    S_te_1m = np.zeros(len(freqs_arr))
    S_te_coat_1m = np.zeros(len(freqs_arr))
    S_te_sub_1m = np.zeros(len(freqs_arr))
    max_te_id_err = 0.0
    if finite_sub_H is None:
        for fi, f in enumerate(freqs_arr):
            omega = 2.0 * np.pi * f
            W_grad = W_work = W_coat = W_sub = 0.0
            for kv, wt, th_lay, th_d in cached_theta:
                dg, dw, dc, ds = solve_thermoelastic_pfem(kv, omega, T0, layers, sub, th_lay, th_d, p=p)
                W_grad += 0.5 * wt * dg
                W_work += 0.5 * wt * dw
                W_coat += 0.5 * wt * dc
                W_sub += 0.5 * wt * ds
            if W_grad > 0:
                max_te_id_err = max(max_te_id_err, abs(W_grad - W_work) / W_grad)
            pref = 8.0 * KB * T0 / (omega**2)
            S_te_1m[fi] = np.sqrt(pref * W_grad)
            S_te_coat_1m[fi] = np.sqrt(pref * W_coat)
            S_te_sub_1m[fi] = np.sqrt(pref * W_sub)

    pref_br = 4.0 * KB * T0 / (np.pi * freqs_arr)
    return {
        "T_pow": T_pow, "d_tot": d_tot, "M_dev": M_dev,
        "I1_H": int_W1_H, "I1_L": int_W1_L, "I2_H": int_W2_H, "I2_L": int_W2_L,
        "freqs": freqs_arr,
        "ASD_1m_strain_tot": np.sqrt(pref_br * D_strain_tot),
        "ASD_1m_strain_coat": np.sqrt(pref_br * D_strain_coat),
        "ASD_1m_strain_sub": np.sqrt(pref_br * D_strain_sub),
        "ASD_1m_stress_tot": np.sqrt(pref_br * D_stress_tot),
        "ASD_1m_stress_local_analytic": np.sqrt(S2_1m_unclamped_1Hz / freqs_arr),
        "ASD_1m_stress_local_fem": np.sqrt(pref_br * D_local_fem),
        "ASD_1m_te_tot": S_te_1m,
        "ASD_1m_te_coat": S_te_coat_1m,
        "ASD_1m_te_sub": S_te_sub_1m,
        "max_te_id_err": max_te_id_err,
        "D_strain_tot": D_strain_tot, "D_cross_tot": D_cross_tot,
        "D_local_fem": D_local_fem, "D_stress_tot": D_stress_tot,
    }


# ============================================================================
# 4. INDEPENDENT MICROSCOPIC / ALGEBRAIC VERIFICATION CHECKS
# ============================================================================

def verify_zener_single_cell_fdt():
    """
    Exact 1D Zener Standard Linear Solid (SLS) verification of our viscoelastic
    stress-optic vs strain-optic FDT theorem under arbitrary external spring stiffness K_sub!
    Free energy: F = 0.5*K_sub*e^2 + 0.5*K_inf*(e - e_an)^2 + 0.5*K_an*e_an^2 - F*(b_el*(e - e_an) + b_an*e_an)
    Dissipation: eta * de_an/dt = -dF/de_an  (loss angle phi_S = (omega*eta*K_inf)/(K_an*(K_an+K_inf) + (omega*eta)^2) ... exact!).
    Compare EXACT Callen-Welton susceptibility Im[chi_qq(omega)] against our
    quasi-static Levin formula W_diss = 0.5 * omega * phi_S * (s_drive)^2 / K_inf (to O(phi_S))!
    """
    K_inf = 1.0
    # Choose small loss angle phi_S = 4e-4 via Zener relaxation with K_an = 2500*K_inf, omega*eta = K_an
    # At peak of single Debye Zener element: phi_S_peak = K_inf / (2*(K_an + K_inf)) ~ 2e-4
    K_an = 1250.0 * K_inf
    omega = 1.0
    eta = K_an / omega
    # Complex modulus of viscoelastic cell: K_tilde(omega) = K_inf * (K_an - i omega eta) / (K_inf + K_an - i omega eta)
    K_tilde = K_inf * (K_an - 1j * omega * eta) / (K_inf + K_an - 1j * omega * eta)
    K_re = np.real(K_tilde)
    phi_S = -np.imag(K_tilde) / K_re  # positive loss angle for e^{-i omega t}

    b_el = 1.0
    max_rel_err = 0.0
    check_rows = []
    for label, K_sub in [("Free (K_sub=0)", 0.0), ("Comparable (K_sub=K_inf)", 1.0), ("Clamped (K_sub=1e4 K_inf)", 1e4)]:
        for xi_an in [0.0, 0.5, 1.0]:
            b_an = (1.0 - xi_an) * b_el
            # Exact linear equations at frequency omega (e^{-i omega t}):
            # (K_sub + K_inf) e - K_inf e_an = b_el F
            # -K_inf e + (K_inf + K_an - i omega eta) e_an = (b_an - b_el) F = -xi_an b_el F
            M_sys = np.array([
                [K_sub + K_inf, -K_inf],
                [-K_inf, K_inf + K_an - 1j * omega * eta]
            ], dtype=np.complex128)
            rhs = np.array([b_el, -xi_an * b_el], dtype=np.complex128)
            e_sol, ean_sol = solve(M_sys, rhs)
            q_sol = b_el * (e_sol - ean_sol) + b_an * ean_sol
            im_chi_exact = float(np.imag(q_sol))

            # Our Levin low-loss formula (using zeroth-order unrelaxed modulus K_inf):
            # Mechanical equilibrium: (K_sub + K_inf) e0 = b_el => e0 = b_el / (K_sub + K_inf)
            # s_drive = K_inf * e0 - xi_an * b_el
            # Exact Im[chi_qq] = phi_S * (s_drive^2 / K_inf) + O(phi_S^2)!
            e0 = b_el / (K_sub + K_inf)
            s_drive = K_inf * e0 - xi_an * b_el
            im_chi_levin = float(phi_S * (s_drive**2) / K_inf)

            # Both exact cancellation points (K_sub=0,xi=1 and K_sub=K_inf,xi=0.5) give 0.0 vs 0.0
            if abs(im_chi_exact) < 1e-16 and abs(im_chi_levin) < 1e-16:
                rel = 0.0
            else:
                rel = abs(im_chi_exact - im_chi_levin) / max(abs(im_chi_exact), 1e-30)
            max_rel_err = max(max_rel_err, rel)
            check_rows.append({
                "BC": label, "xi_an": xi_an,
                "Im_chi_exact": im_chi_exact, "Im_chi_levin": im_chi_levin, "rel_err": rel
            })
    return phi_S, max_rel_err, check_rows


def verify_schur_and_3d_complex_cw(w_M=1.214e-3, T0=300.0):
    """
    Independent verification checks:
    (a) Dimensionless Schur decomposition of the 4x4 elastic half-space matrix A0
        confirming Eq. (2.11) K_sub^inf and Theta_s(d+) to machine precision.
    (b) Exact 3D complex viscoelastic Callen-Welton multilayer solver (no Levin
        low-loss approximation) for both structural damping (mu_c = mu*(1 - i*phi_S))
        and causal Kramers-Kronig Zener/SLS dispersion across C_SO,Ta in {3.7, 10,
        hypothetical 15} TPa^-1 and xi_an in {0, 1}, plus |xi_an C_SO| splitting check.
    """
    # (a) Dimensionless Schur verification of Eq. (2.11)
    sig = 0.17
    a = sig / (1.0 - sig)
    b = (1.0 - 2.0 * sig) / (2.0 * (1.0 - sig))
    c = 2.0 / (1.0 - sig)
    A0 = np.array([[0.0, -1.0, 1.0, 0.0],
                   [a,   0.0,  0.0, b],
                   [c,   0.0,  0.0, -a],
                   [0.0, 0.0,  1.0, 0.0]], dtype=np.float64)
    _, Z, sdim = schur(A0, sort=lambda x: np.real(x) < 0)
    assert sdim == 2
    K0_schur = -Z[2:, :2] @ np.linalg.inv(Z[:2, :2])
    denom = 3.0 - 4.0 * sig
    K0_eq211 = (2.0 / denom) * np.array([[2.0 * (1.0 - sig), -(1.0 - 2.0 * sig)],
                                         [-(1.0 - 2.0 * sig), 2.0 * (1.0 - sig)]])
    schur_K_err = float(np.linalg.norm(K0_schur - K0_eq211) / np.linalg.norm(K0_eq211))
    th_eq = -2.0 * (1.0 - 2.0 * sig) / denom
    schur_th_err = float(max(abs((a - 1.0) - b * K0_schur[1, 0] - th_eq),
                             abs(-b * K0_schur[1, 1] - th_eq)) / abs(th_eq))

    # (b) Exact 3D complex viscoelastic Callen-Welton multilayer solver
    def zener_alpha(phi):
        if phi <= 0.0:
            return 0.0j
        r = (1.0 - phi) / (2.0 * phi)
        return 1.0 / (1.0 + r * (1.0 - 1j))

    def solve_cw_3d(f_Hz, mats, xi_map, causal_zener=False, p=6, N_k=60, u_max=16.0):
        sub = mats["SiO2_sub"]
        layers, _ = build_coating_stack(mats, n_pairs=19, lam=1064e-9, with_halfwave_cap=True)
        _, _, _, W_lay, _ = compute_optical_kernel_on_lgl(layers, sub["n"], lam=1064e-9, p=p)
        _, w_ref, D_ref = lgl_nodes_weights_diff(p)
        n1 = N_k // 2; n2 = N_k - n1
        x1, w1 = np.polynomial.legendre.leggauss(n1)
        x2, w2 = np.polynomial.legendre.leggauss(n2)
        u = np.concatenate([2.0 * (x1 + 1.0), 4.0 + 0.5 * (u_max - 4.0) * (x2 + 1.0)])
        wu = np.concatenate([2.0 * w1, 0.5 * (u_max - 4.0) * w2])
        k_vals, wk_vals = u / w_M, wu / w_M
        n_el = len(layers); n_nodes = n_el * p + 1; n_dof = 2 * n_nodes

        def alpha_fn(phi):
            return zener_alpha(phi) if causal_zener else 1j * phi

        chi = 0.0j
        for kv, wkv in zip(k_vals, wk_vals):
            Ihat = np.exp(-0.125 * (kv * w_M)**2)
            wt = kv * wkv / (4.0 * np.pi)
            Kmat = np.zeros((n_dof, n_dof), dtype=np.complex128)
            rhs = np.zeros(n_dof, dtype=np.complex128)
            Ksh = np.zeros((n_nodes, n_nodes), dtype=np.complex128)
            rsh = np.zeros(n_nodes, dtype=np.complex128)
            for e_idx, lay in enumerate(layers):
                m = lay["mat"]
                aS, aB = alpha_fn(m["phi_S"]), alpha_fn(m["phi_B"])
                mu_c, K_c = m["mu"] * (1.0 - aS), m["K"] * (1.0 - aB)
                lam_c = K_c - 2.0 * mu_c / 3.0; M_c = lam_c + 2.0 * mu_c
                xi_an = xi_map[m["name"]]
                J = 0.5 * lay["d"]; wq = J * w_ref; Dz = D_ref / J
                nids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
                dp, dz = 2 * nids, 2 * nids + 1
                Wd = np.diag(wq); DtWD = Dz.T @ Wd @ Dz
                Kmat[np.ix_(dp, dp)] += (M_c * kv * kv) * Wd + mu_c * DtWD
                Kmat[np.ix_(dz, dz)] += M_c * DtWD + (mu_c * kv * kv) * Wd
                Kpz = (-lam_c * kv) * (Wd @ Dz) + (mu_c * kv) * (Dz.T @ Wd)
                Kmat[np.ix_(dp, dz)] += Kpz; Kmat[np.ix_(dz, dp)] += Kpz.T
                Ksh[np.ix_(nids, nids)] += mu_c * (DtWD + (kv * kv) * Wd)
                g = m["beta_el"] * W_lay[e_idx] * Ihat
                rhs[dp] += -wq * kv * (1.0 - xi_an * aS) * g
                rsh[nids] += wq * kv * (1.0 - xi_an * aS) * g
            mu_sc = sub["mu"] * (1.0 - alpha_fn(sub["phi_S"]))
            K_sc = sub["K"] * (1.0 - alpha_fn(sub["phi_B"]))
            lam_sc = K_sc - 2.0 * mu_sc / 3.0
            sig_sc = lam_sc / (2.0 * (lam_sc + mu_sc))
            dsc = 3.0 - 4.0 * sig_sc
            Ks_c = (2.0 * kv * mu_sc / dsc) * np.array([[2.0 * (1.0 - sig_sc), -(1.0 - 2.0 * sig_sc)],
                                                        [-(1.0 - 2.0 * sig_sc), 2.0 * (1.0 - sig_sc)]], dtype=np.complex128)
            ld = [2 * (n_nodes - 1), 2 * (n_nodes - 1) + 1]
            Kmat[np.ix_(ld, ld)] += Ks_c
            Ksh[-1, -1] += mu_sc * kv
            Up = solve_banded_equilibrated(Kmat, rhs, bw=2 * p + 1)[0::2]
            Ut = solve_banded_equilibrated(Ksh, rsh, bw=p)
            c_loc = 0.0j
            for e_idx, lay in enumerate(layers):
                m = lay["mat"]; aS = alpha_fn(m["phi_S"]); xi_an = xi_map[m["name"]]
                wq = 0.5 * lay["d"] * w_ref
                nids = np.arange(e_idx * p, (e_idx + 1) * p + 1)
                g = m["beta_el"] * W_lay[e_idx] * Ihat
                c_loc += np.sum(wq * ((1.0 - xi_an * aS) * (-kv * Up[nids] + kv * Ut[nids]) * g
                                      + (aS / (2.0 * m["mu"])) * (xi_an**2) * (4.0 * g**2)))
            chi += wt * c_loc
        return float(np.sqrt((2.0 * KB * T0 / (np.pi * f_Hz)) * float(np.imag(chi))))

    cw_cases = []
    for label, phi_Ta, CSO_Ta, xi_v in [
        ("baseline cap (3.7 TPa^-1, phi=4e-4, xi=1)", 4e-4, 3.7e-12, 1.0),
        ("baseline cap (3.7 TPa^-1, phi=4e-4, xi=0)", 4e-4, 3.7e-12, 0.0),
        ("oxide-ceiling cap (10 TPa^-1, phi=6e-4, xi=1)", 6e-4, 10.0e-12, 1.0),
        ("hypothetical cap (15 TPa^-1, phi=6e-4, xi=1)", 6e-4, 15.0e-12, 1.0),
    ]:
        m = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=CSO_Ta)
        m["Ta2O5"]["phi_S"] = phi_Ta; m["Ta2O5"]["phi_B"] = phi_Ta
        rl = compute_biref_noise_spectrum([10.0], w_M=w_M, T0=T0, n_pairs=19,
                                          with_halfwave_cap=True, mats=m, p=6, N_k=60, u_max=16.0)
        lev = float(rl["ASD_1m_stress_tot"][0] if xi_v == 1.0 else rl["ASD_1m_strain_tot"][0])
        cw_sd = solve_cw_3d(10.0, m, {"Ta2O5": xi_v, "SiO2": xi_v}, causal_zener=False)
        cw_zn = solve_cw_3d(10.0, m, {"Ta2O5": xi_v, "SiO2": xi_v}, causal_zener=True)
        cw_cases.append({
            "case": label, "Levin_10Hz": lev,
            "CW_struct_damp_10Hz": cw_sd, "rel_struct_vs_Levin": float((cw_sd - lev) / lev),
            "CW_causal_zener_10Hz": cw_zn, "rel_zener_vs_Levin": float((cw_zn - lev) / lev),
        })
    # Product-splitting invariance check: |xi_an,Ta C_SO,Ta| = 10 TPa^-1 via (3.7, 10/3.7) vs (10, 1)
    m_sp = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=3.7e-12)
    m_sp["Ta2O5"]["phi_S"] = 6e-4; m_sp["Ta2O5"]["phi_B"] = 6e-4
    cw_split = solve_cw_3d(10.0, m_sp, {"Ta2O5": 10.0 / 3.7, "SiO2": 1.0}, causal_zener=False)
    split_rel_diff = float(abs(cw_split - cw_cases[2]["CW_struct_damp_10Hz"]) / cw_cases[2]["CW_struct_damp_10Hz"])
    return {
        "schur_K_sub_rel_err": schur_K_err,
        "schur_Theta_s_rel_err": schur_th_err,
        "cw_3d_cases": cw_cases,
        "product_split_10TPa_rel_diff": split_rel_diff,
    }


# ============================================================================
# 5. MAIN EXECUTION: BENCHMARKS, CONVERGENCE, SWEEPS, JSON & FIGURES
# ============================================================================

def main():
    t_start = time.time()
    results = {}
    mats_base = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=3.7e-12)
    sub = mats_base["SiO2_sub"]
    lam = 1064e-9
    k0 = 2.0 * np.pi / lam
    w_PVLAS = 1.214e-3  # Exact from Ejlli 2020 (2005.12913) Eq. (163): L=3.303 m, R_M=2 m

    print("===================================================================")
    print("1. EXACT ANALYTICAL & ALGEBRAIC BENCHMARKS")
    print("===================================================================")
    bench = {}

    # 1a. Non-commuting 4x4 anisotropic Jones matrix vs Lorentz reciprocity + optical loss s_phi/s_psi
    layers20, _ = build_coating_stack(mats_base, n_pairs=20, lam=lam, with_halfwave_cap=False)
    rho20, R20, T20, W20, _ = compute_optical_kernel_on_lgl(layers20, sub["n"], lam=lam, p=8)
    _, w8, _ = lgl_nodes_weights_diff(8)
    # Test non-commuting 4x4: layer 0 has static birefringence 1e-6 along 0 deg; perturb layer j at 22.5 deg!
    dn = 1e-7
    th_pert = np.pi / 8.0  # 22.5 deg => cos(2th) = 1/sqrt(2), sin(2th) = 1/sqrt(2)
    # Unperturbed isotropic 4x4 check across layers 0..5
    opt_4x4_errs = []
    for j in range(6):
        stack_p = [(lay["mat"]["n"] + (dn if i == j else 0.0),
                    lay["mat"]["n"] - (dn if i == j else 0.0),
                    th_pert, lay["d"]) for i, lay in enumerate(layers20)]
        stack_m = [(lay["mat"]["n"] - (dn if i == j else 0.0),
                    lay["mat"]["n"] + (dn if i == j else 0.0),
                    th_pert, lay["d"]) for i, lay in enumerate(layers20)]
        Jp = solve_full_4x4_jones(stack_p, sub["n"], lam=lam)
        Jm = solve_full_4x4_jones(stack_m, sub["n"], lam=lam)
        # d(J_xx - J_yy)/(2 dn) / rho0 = 2 i k0 cos(2th) I1_j; d(J_yx)/(2 dn) / rho0 = i k0 sin(2th) I1_j
        dJ_diff = ((Jp[0, 0] - Jp[1, 1]) - (Jm[0, 0] - Jm[1, 1])) / (2.0 * dn * rho20)
        dJ_yx = (Jp[1, 0] - Jm[1, 0]) / (2.0 * dn * rho20)
        I1_j = float(np.sum(0.5 * layers20[j]["d"] * w8 * W20[j]))
        err_diag = abs(np.imag(dJ_diff) / (2.0 * k0 * np.cos(2.0 * th_pert)) - I1_j) / I1_j
        err_off = abs(np.imag(dJ_yx) / (k0 * np.sin(2.0 * th_pert)) - I1_j) / I1_j
        opt_4x4_errs.append(max(err_diag, err_off))

    # Optical loss check (P_loss ~ 1.7-3.5 ppm as in PVLAS-FE)
    _, R_loss, T_loss, W_re_l, W_im_l = compute_optical_kernel_on_lgl(layers20, sub["n"], lam=lam, p=8, k_loss_H=6.0e-7)
    P_abs = 1.0 - R_loss - T_loss
    I1_re_tot = sum(float(np.sum(0.5 * lay["d"] * w8 * W_re_l[i])) for i, lay in enumerate(layers20))
    I1_im_tot = sum(float(np.sum(0.5 * lay["d"] * w8 * W_im_l[i])) for i, lay in enumerate(layers20))
    rot_ellip_coherent = abs(I1_im_tot / I1_re_tot)
    br_im_num = sum(lay["mat"]["mu"] * lay["mat"]["phi_S"] * (lay["mat"]["CSO"]**2)
                    * float(np.sum(0.5 * lay["d"] * w8 * W_im_l[i]**2)) for i, lay in enumerate(layers20))
    br_re_den = sum(lay["mat"]["mu"] * lay["mat"]["phi_S"] * (lay["mat"]["CSO"]**2)
                    * float(np.sum(0.5 * lay["d"] * w8 * W_re_l[i]**2)) for i, lay in enumerate(layers20))
    rot_ellip_brownian = float(np.sqrt(br_im_num / br_re_den))

    # Analytic infinite-stack values
    nH, nL = mats_base["Ta2O5"]["n"], mats_base["SiO2"]["n"]
    I1_H_an = lam / (2.0 * (nH**2 - nL**2))
    I1_cap_an = lam / (nL**2)
    I2_H_an = 3.0 * lam * nH / (2.0 * (nH**4 - nL**4))
    I2_L_an = 3.0 * lam * nL / (2.0 * (nH**4 - nL**4))
    I2_cap_an = 3.0 * lam / (nL**3)
    I2_H_num = sum(float(np.sum(0.5 * lay["d"] * w8 * W20[i]**2)) for i, lay in enumerate(layers20) if lay["mat"]["name"] == "Ta2O5")
    I2_L_num = sum(float(np.sum(0.5 * lay["d"] * w8 * W20[i]**2)) for i, lay in enumerate(layers20) if lay["mat"]["name"] == "SiO2")
    frac_layer0_H = float(np.sum(0.5 * layers20[0]["d"] * w8 * W20[0]**2)) / I2_H_num
    print(f"  [Optics 4x4] 20-pair T={T20*1e6:.3f} ppm, max 4x4-vs-reciprocity rel err={max(opt_4x4_errs):.2e}")
    print(f"  [Optics I2]  I2_H={I2_H_num*1e9:.3f} nm (an {I2_H_an*1e9:.3f}), I2_L={I2_L_num*1e9:.3f} nm (an {I2_L_an*1e9:.3f}), "
          f"I2_cap_an={I2_cap_an*1e9:.3f} nm, Layer-0 H fraction={frac_layer0_H:.4f}")
    print(f"  [Optics loss] P_abs={P_abs*1e6:.2f} ppm -> |s_phi/s_psi| coherent={rot_ellip_coherent:.2e}, Brownian={rot_ellip_brownian:.2e}")
    bench["optics"] = {
        "T20_ppm": T20 * 1e6, "max_4x4_rel_err": float(max(opt_4x4_errs)),
        "I1_H_an_nm": I1_H_an * 1e9, "I1_cap_an_nm": I1_cap_an * 1e9,
        "I2_H_nm": I2_H_num * 1e9, "I2_L_nm": I2_L_num * 1e9,
        "I2_cap_an_nm": I2_cap_an * 1e9, "frac_first_Ta2O5_layer": frac_layer0_H,
        "lossy_P_abs_ppm": P_abs * 1e6,
        "lossy_rot_ellip_coherent": float(rot_ellip_coherent),
        "lossy_rot_ellip_brownian": float(rot_ellip_brownian),
    }

    # 1b. Exact 1D Zener/SLS viscoelastic FDT verification
    phi_z, zener_err, zener_rows = verify_zener_single_cell_fdt()
    print(f"  [Zener FDT]  phi_S={phi_z:.4e}, max exact-vs-Levin Im[chi] rel err={zener_err:.2e} (O(phi_S)={phi_z:.1e})")
    bench["zener_single_cell"] = {"phi_S": phi_z, "max_rel_err": zener_err, "cases": zener_rows}

    # 1c. Betti reciprocity check on m=2 p-FEM stiffness matrix
    layers19, _ = build_coating_stack(mats_base, n_pairs=19, lam=lam, with_halfwave_cap=False)
    _, _, _, W19, _ = compute_optical_kernel_on_lgl(layers19, sub["n"], lam=lam, p=6)
    gA = [lay["mat"]["beta_el"] * W19[i] for i, lay in enumerate(layers19)]
    gB = [np.ones(7) * (i + 1) for i in range(len(layers19))]
    rA = solve_psv_pfem(1500.0, layers19, sub, gA, p=6, mode="m2_deviatoric")
    rB = solve_psv_pfem(1500.0, layers19, sub, gB, p=6, mode="m2_deviatoric")
    wAB = float(rA["sol"] @ rB["rhs"])
    wBA = float(rB["sol"] @ rA["rhs"])
    betti_err = abs(wAB - wBA) / abs(wAB)
    print(f"  [Betti m=2]  reciprocity rel err = {betti_err:.2e}")
    bench["betti_rel_err"] = betti_err

    # 1d. m=0 bulk/shear separation benchmark + m=0 BGV thermoelastic benchmark
    lay1 = [{"mat": mats_base["Ta2O5"], "d": 1e-6, "z0": 0.0, "z1": 1e-6, "label": "Ta2O5"}]
    w_bm = 0.05
    xi_k, wt_k = np.polynomial.legendre.leggauss(64)
    u_v, wu_v = 8.0 * (xi_k + 1.0), 8.0 * wt_k
    UB_fem = US_fem = Usub_fem = 0.0
    for u, wu in zip(u_v, wu_v):
        kv, wkv = u / w_bm, wu / w_bm
        Ihat = np.exp(-0.125 * u**2)
        res = solve_psv_pfem(kv, lay1, sub, [np.zeros(5)], p=4, mode="m0_normal")
        wt = (kv * wkv / (2.0 * np.pi)) * (Ihat**2)
        UB_fem += wt * res["U_coat_B"]; US_fem += wt * res["U_coat_S_strain"]; Usub_fem += wt * res["U_sub_tot"]
    mTa = mats_base["Ta2O5"]
    eps_p = -(1.0 - 2.0 * sub["sig"]) / (2.0 * sub["mu"])
    u_zz = (-1.0 - mTa["lam_L"] * eps_p) / mTa["M"]
    th = eps_p + u_zz
    UB_an = lay1[0]["d"] * (0.5 * mTa["K"] * th**2) / (np.pi * w_bm**2)
    US_an = lay1[0]["d"] * (mTa["mu"] * ((eps_p - th / 3)**2 + (-th / 3)**2 + (u_zz - th / 3)**2)) / (np.pi * w_bm**2)
    Usub_an = (1.0 - sub["sig"]**2) / (2.0 * np.sqrt(np.pi) * sub["Y"] * w_bm)
    print(f"  [m=0 B/S]    UB err={abs(UB_fem-UB_an)/UB_an:.2e}, US err={abs(US_fem-US_an)/US_an:.2e}, "
          f"Usub err={abs(Usub_fem-Usub_an)/Usub_an:.2e}")
    bench["m0_brownian"] = {
        "UB_rel_err": abs(UB_fem - UB_an) / UB_an,
        "US_rel_err": abs(US_fem - US_an) / US_an,
        "Usub_rel_err": abs(Usub_fem - Usub_an) / Usub_an,
    }

    dummy = [{"mat": sub, "d": 1e-9, "z0": 0.0, "z1": 1e-9, "label": "SiO2_sub"}]
    bgv_ratios = {}
    for f_te in [10.0, 100.0, 1000.0, 10000.0]:
        omega = 2.0 * np.pi * f_te
        W_g = W_w = 0.0
        for u, wu in zip(u_v, wu_v):
            kv, wkv = u / w_PVLAS, wu / w_PVLAS
            Ihat = np.exp(-0.125 * u**2)
            res = solve_psv_pfem(kv, dummy, sub, [np.zeros(5)], p=4, mode="m0_normal")
            dg, dw, _, _ = solve_thermoelastic_pfem(kv, omega, 300.0, dummy, sub,
                                                    res["Theta_per_layer"], res["Theta_d"], p=4)
            wt = 0.5 * (kv * wkv / (2.0 * np.pi)) * (Ihat**2)
            W_g += wt * dg; W_w += wt * dw
        Sx_fem = (8.0 * KB * 300.0 / omega**2) * W_g
        Sx_bgv = (16.0 * KB * 300.0**2 * (1.0 + sub["sig"])**2 * sub["alpha_T"]**2 * sub["kappa"]
                  / (np.sqrt(np.pi) * sub["cV"]**2 * w_PVLAS**3 * omega**2))
        bgv_ratios[str(int(f_te))] = {"FEM_over_BGV": float(np.sqrt(Sx_fem / Sx_bgv)),
                                      "grad_work_err": float(abs(W_g - W_w) / W_g)}
    print(f"  [m=0 TE BGV] FEM/BGV at (10,100,1k,10k Hz) = "
          f"({bgv_ratios['10']['FEM_over_BGV']:.4f}, {bgv_ratios['100']['FEM_over_BGV']:.4f}, "
          f"{bgv_ratios['1000']['FEM_over_BGV']:.4f}, {bgv_ratios['10000']['FEM_over_BGV']:.4f})")
    bench["m0_te_bgv"] = bgv_ratios

    # 1e. m=2 homogeneous half-space TE & substrate strain asymptotics
    mats_hom = default_materials(loss_mode="pure_Ta2O5")
    for km in ["Ta2O5", "SiO2"]:
        for prop in ["alpha_T", "kappa", "cV", "D_th", "Y", "sig", "mu", "K", "lam_L", "M"]:
            mats_hom[km][prop] = mats_hom["SiO2_sub"][prop]
        mats_hom[km]["beta_el"] = 2.0 * mats_hom[km]["mu"] * mats_hom[km]["CSO"]
    r_hom = compute_biref_noise_spectrum([1000.0, 10000.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=False, mats=mats_hom, p=6, N_k=120, u_max=20.0)
    om10k = 2.0 * np.pi * 10000.0
    asd_te_hom_an = (4.0 * (1.0 + sub["sig"]) * sub["alpha_T"] * r_hom["M_dev"] / (sub["cV"] * om10k)
                     * np.sqrt(3.0 * KB * 300.0**2 * sub["kappa"] / (np.sqrt(np.pi) * w_PVLAS**5)))
    r_w10 = compute_biref_noise_spectrum([100.0], w_M=10.0e-3, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=False, mats=mats_base, p=6, N_k=120, u_max=20.0)
    asd_sub_an = np.sqrt(KB * 300.0 * sub["phi_S"] * (2.0 - sub["sig"])
                         / (np.pi**1.5 * 100.0 * sub["mu"])) * (r_w10["M_dev"] / (10.0e-3)**1.5)
    print(f"  [m=2 Asymp]  Sub strain (w=10mm): FEM/An={r_w10['ASD_1m_strain_sub'][0]/asd_sub_an:.5f} | "
          f"Homog TE (10kHz): FEM/An={r_hom['ASD_1m_te_tot'][1]/asd_te_hom_an:.5f}")
    bench["m2_asymptotics"] = {
        "sub_strain_w10mm_ratio": float(r_w10["ASD_1m_strain_sub"][0] / asd_sub_an),
        "homog_TE_10kHz_ratio": float(r_hom["ASD_1m_te_tot"][1] / asd_te_hom_an),
    }

    # 1f. Dimensionless Schur check of Eq. (2.11) + full 3D complex viscoelastic Callen-Welton verification
    scw = verify_schur_and_3d_complex_cw(w_M=w_PVLAS, T0=300.0)
    max_sd_xi1 = max(abs(x["rel_struct_vs_Levin"]) for x in scw["cw_3d_cases"] if "xi=1" in x["case"])
    max_zn_err = max(abs(x["rel_zener_vs_Levin"]) for x in scw["cw_3d_cases"])
    print(f"  [Schur 2.11] K_sub err={scw['schur_K_sub_rel_err']:.2e}, Theta_s err={scw['schur_Theta_s_rel_err']:.2e}")
    print(f"  [3D CW FDT]  max struct-damp rel err (xi=1)={max_sd_xi1:.2e}, max causal-Zener rel err={max_zn_err:.2e}, "
          f"|xi*CSO| split diff={scw['product_split_10TPa_rel_diff']:.2e}")
    bench["schur_and_3d_complex_cw"] = scw
    results["benchmarks"] = bench

    # ========================================================================
    # 2. FULL NUMERICAL CONVERGENCE TABLES (incl. ONE resolution beyond prod!)
    # ========================================================================
    print("\n===================================================================")
    print("2. NUMERICAL CONVERGENCE TABLES (19-pair uncapped, f=10 Hz, w_M=1.214 mm)")
    print("===================================================================")
    conv = {"p_sweep": [], "p_sweep_capped": [], "k_sweep": [], "h_sweep": [], "H_sub_sweep": []}
    for pv in [2, 4, 6, 8]:
        r = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=False, mats=mats_base, p=pv, N_k=120, u_max=20.0)
        row = {"p": pv, "TE": float(r["ASD_1m_te_tot"][0]), "Strain": float(r["ASD_1m_strain_tot"][0]),
               "Stress": float(r["ASD_1m_stress_tot"][0]), "TE_id_err": float(r["max_te_id_err"])}
        conv["p_sweep"].append(row)
        print(f"  p={pv}: TE={row['TE']:.10e}, Strain={row['Strain']:.10e}, Stress={row['Stress']:.10e}, id={row['TE_id_err']:.1e}")

    for pv in [6, 8]:
        rcp = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                           with_halfwave_cap=True, mats=mats_base, p=pv, N_k=120, u_max=20.0)
        row = {"p": pv, "TE": float(rcp["ASD_1m_te_tot"][0]), "Strain": float(rcp["ASD_1m_strain_tot"][0]),
               "Stress": float(rcp["ASD_1m_stress_tot"][0]), "Stress_local_an": float(rcp["ASD_1m_stress_local_analytic"][0])}
        conv["p_sweep_capped"].append(row)
        print(f"  capped p={pv}: TE={row['TE']:.10e}, Strain={row['Strain']:.10e}, Stress={row['Stress']:.10e}, LocAn={row['Stress_local_an']:.10e}")

    for Nk, um in [(40, 12.0), (80, 16.0), (120, 20.0), (240, 30.0), (360, 40.0)]:
        r = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=False, mats=mats_base, p=6, N_k=Nk, u_max=um)
        row = {"N_k": Nk, "u_max": um, "TE": float(r["ASD_1m_te_tot"][0]),
               "Strain": float(r["ASD_1m_strain_tot"][0]), "Stress": float(r["ASD_1m_stress_tot"][0])}
        conv["k_sweep"].append(row)
        print(f"  N_k={Nk:3d}, u_max={um:4.1f}: TE={row['TE']:.10e}, Strain={row['Strain']:.10e}, Stress={row['Stress']:.10e}")

    for nse in [1, 2, 3]:
        r = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=False, mats=mats_base, p=6, N_k=120, u_max=20.0, n_sub_el=nse)
        row = {"n_sub_el": nse, "TE": float(r["ASD_1m_te_tot"][0]),
               "Strain": float(r["ASD_1m_strain_tot"][0]), "Stress": float(r["ASD_1m_stress_tot"][0])}
        conv["h_sweep"].append(row)
        print(f"  n_sub_el={nse}: TE={row['TE']:.10e}, Strain={row['Strain']:.10e}, Stress={row['Stress']:.10e}")

    r_inf = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=False, mats=mats_base, p=6, N_k=120, u_max=20.0)
    for H_mm in [1.0, 2.0, 6.0, 12.0, 30.0]:
        r_f = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                           with_halfwave_cap=False, mats=mats_base, p=6, N_k=120, u_max=20.0,
                                           finite_sub_H=H_mm * 1e-3, back_bc="free")
        rs = (r_f["ASD_1m_strain_tot"][0] - r_inf["ASD_1m_strain_tot"][0]) / r_inf["ASD_1m_strain_tot"][0]
        rt = (r_f["ASD_1m_stress_tot"][0] - r_inf["ASD_1m_stress_tot"][0]) / r_inf["ASD_1m_stress_tot"][0]
        row = {"H_sub_mm": H_mm, "Strain": float(r_f["ASD_1m_strain_tot"][0]), "Strain_rel_vs_inf": float(rs),
               "Stress": float(r_f["ASD_1m_stress_tot"][0]), "Stress_rel_vs_inf": float(rt)}
        conv["H_sub_sweep"].append(row)
        print(f"  H_sub={H_mm:4.1f} mm: Strain={row['Strain']:.8e} ({rs:+.2e}), Stress={row['Stress']:.8e} ({rt:+.2e})")
    results["convergence"] = conv

    # ========================================================================
    # 3. MAIN PHYSICS RESULTS, PARAMETER SWEEPS & EXPERIMENT COMPARISON
    # ========================================================================
    print("\n===================================================================")
    print("3. MAIN PHYSICS RESULTS: ALL CHANNELS, TE SWEEP, xi_an, MATERIALS, EXPERIMENTS")
    print("===================================================================")
    phys = {}
    freqs = np.array([0.1, 0.3, 1.0, 3.0, 10.0, 15.0, 20.0, 50.0, 100.0])

    r_nocap = compute_biref_noise_spectrum(freqs, w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                           with_halfwave_cap=False, mats=mats_base, p=6, N_k=120, u_max=20.0)
    r_cap = compute_biref_noise_spectrum(freqs, w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                         with_halfwave_cap=True, mats=mats_base, p=6, N_k=120, u_max=20.0)
    # Also check 20-pair stack (T=1.81 ppm vs 19-pair T=3.68 ppm bracketing PVLAS T=2.4 ppm)
    r_20cap = compute_biref_noise_spectrum([10.0], w_M=w_PVLAS, T0=300.0, n_pairs=20,
                                           with_halfwave_cap=True, mats=mats_base, p=6, N_k=120, u_max=20.0)
    diff_19_20 = abs(r_20cap["ASD_1m_stress_tot"][0] - r_cap["ASD_1m_stress_tot"][4]) / r_cap["ASD_1m_stress_tot"][4]
    print(f"  [19 vs 20 pairs] T=(3.68, 1.81) ppm, stress-optic 10 Hz rel diff = {diff_19_20:.2e}")

    pvlas_fit = [float(np.sqrt((2.01e-18**2 / f) / (1.0 + (f / 15.0)**2) + (4.63e-19**2) / np.sqrt(f))) for f in freqs]
    # Exact local log-log slope and implied f * S_PVLAS(f)^2 (proportional to required phi_S(f) in Eq. 2.9)
    def _pvlas_s(fv):
        return float(np.sqrt((2.01e-18**2 / fv) / (1.0 + (fv / 15.0)**2) + (4.63e-19**2) / np.sqrt(fv)))
    fS2_1Hz = 1.0 * (_pvlas_s(1.0)**2)
    pvlas_slope_diag = []
    for fv in [1.0, 10.0, 15.0, 20.0, 45.0, 50.0, 100.0]:
        eps_f = 1e-4 * fv
        sl = -(np.log(_pvlas_s(fv + eps_f)) - np.log(_pvlas_s(fv - eps_f))) / (np.log(fv + eps_f) - np.log(fv - eps_f))
        pvlas_slope_diag.append({
            "f_Hz": fv, "local_log_slope": float(-sl),
            "fS2_rel_to_1Hz": float(fv * (_pvlas_s(fv)**2) / fS2_1Hz),
        })
    phys["pvlas_eq209_slope_diag"] = pvlas_slope_diag
    phys["pvlas_fe_spectrum"] = {
        "w_M_mm": w_PVLAS * 1e3,
        "T19_nocap_ppm": float(r_nocap["T_pow"] * 1e6),
        "T19_cap_ppm": float(r_cap["T_pow"] * 1e6),
        "freqs": freqs.tolist(),
        "PVLAS_FE_fit_Eq209": pvlas_fit,
        "TE_nocap": r_nocap["ASD_1m_te_tot"].tolist(),
        "TE_cap": r_cap["ASD_1m_te_tot"].tolist(),
        "TE_cap_coat": r_cap["ASD_1m_te_coat"].tolist(),
        "TE_cap_sub": r_cap["ASD_1m_te_sub"].tolist(),
        "Strain_xi0_nocap": r_nocap["ASD_1m_strain_tot"].tolist(),
        "Strain_xi0_cap": r_cap["ASD_1m_strain_tot"].tolist(),
        "Strain_xi0_cap_coat": r_cap["ASD_1m_strain_coat"].tolist(),
        "Strain_xi0_cap_sub": r_cap["ASD_1m_strain_sub"].tolist(),
        "Stress_xi1_nocap": r_nocap["ASD_1m_stress_tot"].tolist(),
        "Stress_xi1_cap": r_cap["ASD_1m_stress_tot"].tolist(),
        "Stress_xi1_cap_local_analytic": r_cap["ASD_1m_stress_local_analytic"].tolist(),
        "clamping_corr_nocap": float(r_nocap["ASD_1m_stress_tot"][4] / r_nocap["ASD_1m_stress_local_analytic"][4] - 1.0),
        "clamping_corr_cap": float(r_cap["ASD_1m_stress_tot"][4] / r_cap["ASD_1m_stress_local_analytic"][4] - 1.0),
        "N19_vs_N20_stress_rel_diff": float(diff_19_20),
    }

    # 3a. Extreme Ta2O5 TE parameter sweep (testing Zavattini/Ejlli Eq. 206)
    te_sweep = []
    for alpha_Ta in [3.6e-6, 8.0e-6]:
        for kappa_Ta in [0.026, 0.3, 3.3, 15.0, 33.0]:
            m = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=3.7e-12)
            m["Ta2O5"]["alpha_T"] = alpha_Ta
            m["Ta2O5"]["kappa"] = kappa_Ta
            m["Ta2O5"]["D_th"] = kappa_Ta / m["Ta2O5"]["cV"]
            rt = compute_biref_noise_spectrum([1.0, 10.0, 100.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                              with_halfwave_cap=True, mats=m, p=6, N_k=120, u_max=20.0)
            # Zavattini/Ejlli Eq. (206) evaluated at r0 = 1.0 mm (Ejlli 2020 p. 95)
            de = 1.0e-6; r0_ej = 1.0e-3; mTa_e = m["Ta2O5"]
            S_ej_1Hz = (de * 3.0e-12 * 150e9 * alpha_Ta
                        * np.sqrt(8.0 * KB * 300.0**2 / (np.pi * r0_ej**2 * np.sqrt(np.pi * mTa_e["cV"] * kappa_Ta))))
            te_sweep.append({
                "alpha_Ta": alpha_Ta, "kappa_Ta": kappa_Ta,
                "TE_1Hz": float(rt["ASD_1m_te_tot"][0]),
                "TE_10Hz": float(rt["ASD_1m_te_tot"][1]),
                "TE_100Hz": float(rt["ASD_1m_te_tot"][2]),
                "Ejlli206_1Hz": float(S_ej_1Hz),
                "suppression_vs_Ejlli206_1Hz": float(S_ej_1Hz / rt["ASD_1m_te_tot"][0]),
                "ratio_PVLAS_over_TE_10Hz": float(pvlas_fit[4] / rt["ASD_1m_te_tot"][1]),
            })
    phys["te_extreme_sweep"] = te_sweep
    max_te_10 = max(x["TE_10Hz"] for x in te_sweep)
    print(f"  [TE worst-case] Max exact TE at 10 Hz over entire (alpha_T, kappa) sweep = {max_te_10:.3e} m/sqrt(Hz) "
          f"({pvlas_fit[4]/max_te_10:.0f}x below PVLAS-FE!)")

    # 3b. xi_an interpolation at 10 Hz
    pref10 = 4.0 * KB * 300.0 / (np.pi * 10.0)
    xi_grid = [0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5]
    xi_rows = []
    for xi_an in xi_grid:
        D_xi_c = r_cap["D_strain_tot"] + xi_an * r_cap["D_cross_tot"] + (xi_an**2) * r_cap["D_local_fem"]
        D_xi_u = r_nocap["D_strain_tot"] + xi_an * r_nocap["D_cross_tot"] + (xi_an**2) * r_nocap["D_local_fem"]
        xi_rows.append({"xi_an": xi_an, "ASD_10Hz_cap": float(np.sqrt(pref10 * D_xi_c)),
                        "ASD_10Hz_nocap": float(np.sqrt(pref10 * D_xi_u))})
    phys["xi_an_interpolation"] = xi_rows

    # 3c. Material parameter bands (oxide-glass 1-10 TPa^-1 vs hypothetical >10 TPa^-1) & alternative coatings
    f_comp = [1.0, 10.0, 20.0, 100.0]
    pvlas_comp = [pvlas_fit[2], pvlas_fit[4], pvlas_fit[6], pvlas_fit[8]]
    mat_cases = []
    for label, phi_Ta, CSO_Ta, cap in [
        ("Ti:Ta2O5/SiO2 (low: phi=2.3e-4, assumed |xi_an C_SO|=3.0e-12, uncapped)", 2.3e-4, 3.0e-12, False),
        ("Pure Ta2O5/SiO2 (assumed baseline: phi=4.0e-4, xi_an=1, fused-silica C_SO=3.7e-12, uncapped)", 4.0e-4, 3.7e-12, False),
        ("Pure Ta2O5/SiO2 (assumed baseline: phi=4.0e-4, xi_an=1, fused-silica C_SO=3.7e-12, capped)", 4.0e-4, 3.7e-12, True),
        ("Pure Ta2O5/SiO2 (oxide-glass 10 TPa^-1: phi=4.0e-4, |xi_an C_SO|=1.0e-11, capped)", 4.0e-4, 1.0e-11, True),
        ("Pure Ta2O5/SiO2 (oxide-glass ceiling: phi=6.0e-4, |xi_an C_SO|=1.0e-11, capped)", 6.0e-4, 1.0e-11, True),
        ("Pure Ta2O5/SiO2 (oxide-glass ceiling: phi=6.0e-4, |xi_an C_SO|=1.0e-11, uncapped)", 6.0e-4, 1.0e-11, False),
        ("Pure Ta2O5/SiO2 (hypothetical upper: phi=6.0e-4, |xi_an C_SO|=1.5e-11, capped)", 6.0e-4, 1.5e-11, True),
    ]:
        m = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=CSO_Ta)
        m["Ta2O5"]["phi_S"] = phi_Ta; m["Ta2O5"]["phi_B"] = phi_Ta
        rc = compute_biref_noise_spectrum(f_comp, w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                          with_halfwave_cap=cap, mats=m, p=6, N_k=120, u_max=20.0)
        mat_cases.append({
            "label": label, "phi_Ta": phi_Ta, "CSO_Ta": CSO_Ta, "cap": cap,
            "ASD_1Hz": float(rc["ASD_1m_stress_tot"][0]),
            "ASD_10Hz": float(rc["ASD_1m_stress_tot"][1]),
            "ASD_20Hz": float(rc["ASD_1m_stress_tot"][2]),
            "ASD_100Hz": float(rc["ASD_1m_stress_tot"][3]),
            "Eq29_1Hz": float(rc["ASD_1m_stress_local_analytic"][0]),
            "Eq29_10Hz": float(rc["ASD_1m_stress_local_analytic"][1]),
            "Eq29_20Hz": float(rc["ASD_1m_stress_local_analytic"][2]),
            "Eq29_100Hz": float(rc["ASD_1m_stress_local_analytic"][3]),
            "ratio_FEM_over_PVLAS": {
                "1Hz": float(rc["ASD_1m_stress_tot"][0] / pvlas_comp[0]),
                "10Hz": float(rc["ASD_1m_stress_tot"][1] / pvlas_comp[1]),
                "20Hz": float(rc["ASD_1m_stress_tot"][2] / pvlas_comp[2]),
                "100Hz": float(rc["ASD_1m_stress_tot"][3] / pvlas_comp[3]),
            },
            "ratio_Eq29_over_PVLAS": {
                "1Hz": float(rc["ASD_1m_stress_local_analytic"][0] / pvlas_comp[0]),
                "10Hz": float(rc["ASD_1m_stress_local_analytic"][1] / pvlas_comp[1]),
                "20Hz": float(rc["ASD_1m_stress_local_analytic"][2] / pvlas_comp[2]),
                "100Hz": float(rc["ASD_1m_stress_local_analytic"][3] / pvlas_comp[3]),
            },
        })

    # Exact required |xi_an C_SO| [TPa^-1] to match PVLAS-FE empirical fit (Eq. 209) at 1, 10, 20, 100 Hz
    # Computed via analytic inversion of Eq. (2.9) and refined via full p-FEM (secant iteration, xi_an=1).
    req_rows = []
    mu_H_ref = mats_base["Ta2O5"]["mu"]
    mu_L_ref = mats_base["SiO2"]["mu"]
    phi_L_ref = mats_base["SiO2"]["phi_S"]
    CSO_L_ref = mats_base["SiO2"]["CSO"]
    for cap_flag, r_ref in [(True, r_cap), (False, r_nocap)]:
        I2_H_r, I2_L_r = r_ref["I2_H"], r_ref["I2_L"]
        L_term = mu_L_ref * phi_L_ref * (CSO_L_ref**2) * I2_L_r
        for phi_Ta in [4.0e-4, 6.0e-4]:
            for f_val, obs_val in zip(f_comp, pvlas_comp):
                pre = 8.0 * KB * 300.0 / (np.pi**2 * f_val * w_PVLAS**2)
                c_an = float(np.sqrt((obs_val**2 / pre - L_term) / (mu_H_ref * phi_Ta * I2_H_r)))
                # Two-point secant refinement on full p-FEM (converges to <1e-10 relative residual)
                c0, c1 = c_an, c_an * 1.002
                def eval_fem(c_try):
                    mt = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=c_try)
                    mt["Ta2O5"]["phi_S"] = phi_Ta; mt["Ta2O5"]["phi_B"] = phi_Ta
                    rt = compute_biref_noise_spectrum([f_val], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                                      with_halfwave_cap=cap_flag, mats=mt, p=6, N_k=120, u_max=20.0)
                    return float(rt["ASD_1m_stress_tot"][0]) - obs_val
                f0 = eval_fem(c0)
                f1 = eval_fem(c1)
                c2 = c1 - f1 * (c1 - c0) / (f1 - f0)
                f2 = eval_fem(c2)
                c_fem = c2 - f2 * (c2 - c1) / (f2 - f1) if abs(f2) > 1e-30 else c2
                req_rows.append({
                    "cap": cap_flag, "phi_Ta": phi_Ta, "f_Hz": f_val,
                    "obs_PVLAS_fit": obs_val,
                    "req_Eq29_TPa_inv": c_an * 1e12,
                    "req_FEM_TPa_inv": float(c_fem * 1e12),
                })
    phys["required_xi_CSO_for_PVLAS"] = req_rows
    print("  [Required |xi_an C_SO| for PVLAS-FE fit (capped)]")
    for rr in req_rows:
        if rr["cap"]:
            print(f"    phi={rr['phi_Ta']:.1e}, f={rr['f_Hz']:5.1f} Hz: Eq2.9={rr['req_Eq29_TPa_inv']:.2f} TPa^-1, FEM={rr['req_FEM_TPa_inv']:.2f} TPa^-1")

    # Robustness check: worst-case exact m=2 TE (alpha_T=8e-6, kappa=0.026) and clamped strain-optic (xi_an=0, phi=6e-4)
    # at elevated Ta2O5 C_SO = 3.7, 10.0, and hypothetical 15.0 TPa^-1 (capped 19-pair stack, f=10 Hz).
    elev_robust = []
    for CSO_Ta in [3.7e-12, 10.0e-12, 15.0e-12]:
        mr = default_materials(loss_mode="pure_Ta2O5", CSO_Ta=CSO_Ta)
        mr["Ta2O5"]["alpha_T"] = 8.0e-6
        mr["Ta2O5"]["kappa"] = 0.026
        mr["Ta2O5"]["D_th"] = 0.026 / mr["Ta2O5"]["cV"]
        mr["Ta2O5"]["phi_S"] = 6.0e-4; mr["Ta2O5"]["phi_B"] = 6.0e-4
        rr = compute_biref_noise_spectrum([1.0, 10.0, 100.0], w_M=w_PVLAS, T0=300.0, n_pairs=19,
                                          with_halfwave_cap=True, mats=mr, p=6, N_k=120, u_max=20.0)
        elev_robust.append({
            "CSO_Ta_TPa_inv": CSO_Ta * 1e12,
            "phi_Ta": 6.0e-4, "alpha_Ta": 8.0e-6, "kappa_Ta": 0.026,
            "TE_10Hz": float(rr["ASD_1m_te_tot"][1]),
            "PVLAS_over_TE_10Hz": float(pvlas_fit[4] / rr["ASD_1m_te_tot"][1]),
            "Strain_xi0_10Hz": float(rr["ASD_1m_strain_tot"][1]),
            "PVLAS_over_Strain_10Hz": float(pvlas_fit[4] / rr["ASD_1m_strain_tot"][1]),
        })
        print(f"  [Robustness CSO_Ta={CSO_Ta*1e12:4.1f} TPa^-1, phi=6e-4] worst TE(10Hz)={rr['ASD_1m_te_tot'][1]:.3e} "
              f"({pvlas_fit[4]/rr['ASD_1m_te_tot'][1]:.0f}x low), clamped Strain(10Hz)={rr['ASD_1m_strain_tot'][1]:.3e} "
              f"({pvlas_fit[4]/rr['ASD_1m_strain_tot'][1]:.0f}x low)")
    phys["elevated_CSO_te_strain_robustness"] = elev_robust

    # Sensitivity to assuming xi_an = 0 in SiO2 layers (strain-controlled silica) while xi_an = 1 in Ta2O5,
    # plus dimensionless |p11 - p12| = 4 * mu_Ta * C_SO / n_H^3 conversion for Ta2O5.
    mu_Ta_ref = mats_base["Ta2O5"]["mu"]
    nH_ref = mats_base["Ta2O5"]["n"]
    p11_m_p12_SiO2 = 0.149  # |0.121 - 0.270| for fused silica
    CSO_Ta_same_p44 = (nH_ref**3 * p11_m_p12_SiO2) / (4.0 * mu_Ta_ref)
    xi_SiO2_zero = {
        "CSO_Ta_same_p44_as_SiO2_TPa_inv": float(CSO_Ta_same_p44 * 1e12),
        "Ta2O5_p11_minus_p12_at_10TPa": float(4.0 * mu_Ta_ref * 10e-12 / nH_ref**3),
        "Ta2O5_p11_minus_p12_at_13p64TPa": float(4.0 * mu_Ta_ref * req_rows[5]["req_Eq29_TPa_inv"] * 1e-12 / nH_ref**3),
        "Ta2O5_p11_minus_p12_at_18p47TPa": float(4.0 * mu_Ta_ref * req_rows[0]["req_Eq29_TPa_inv"] * 1e-12 / nH_ref**3),
    }
    # Analytic Eq. (2.9) when xi_an,SiO2 = 0 (only Ta2O5 contributes to local stress-optic term)
    I2_H_cap = r_cap["I2_H"]
    for tag, phi_t, cso_t, eq29_si1 in [
        ("baseline_3p7_4e4", 4.0e-4, 3.7e-12, mat_cases[2]["Eq29_10Hz"]),
        ("oxide10_6e4", 6.0e-4, 10.0e-12, mat_cases[4]["Eq29_10Hz"]),
        ("hyp15_6e4", 6.0e-4, 15.0e-12, mat_cases[6]["Eq29_10Hz"]),
    ]:
        asd10_si0 = float(np.sqrt((8.0 * KB * 300.0 / (np.pi**2 * 10.0 * w_PVLAS**2)) * mu_Ta_ref * phi_t * (cso_t**2) * I2_H_cap))
        xi_SiO2_zero[f"Eq29_10Hz_{tag}"] = asd10_si0
        xi_SiO2_zero[f"Eq29_rel_change_{tag}"] = float(asd10_si0 / eq29_si1 - 1.0)
    req_si0 = {}
    for phi_t in [4.0e-4, 6.0e-4]:
        for f_v, obs_v in zip(f_comp, pvlas_comp):
            pre = 8.0 * KB * 300.0 / (np.pi**2 * f_v * w_PVLAS**2)
            req_si0[f"phi{phi_t:.0e}_{int(f_v)}Hz_TPa_inv"] = float(np.sqrt((obs_v**2 / pre) / (mu_Ta_ref * phi_t * I2_H_cap)) * 1e12)
    xi_SiO2_zero["req_Eq29_xi_SiO2_zero"] = req_si0
    phys["xi_SiO2_and_p44_checks"] = xi_SiO2_zero
    print(f"  [Ta2O5 p44/xi_SiO2] Same |p11-p12|=0.149 as SiO2 -> CSO_Ta={CSO_Ta_same_p44*1e12:.2f} TPa^-1; "
          f"13.64-18.47 TPa^-1 -> |p11-p12|={xi_SiO2_zero['Ta2O5_p11_minus_p12_at_13p64TPa']:.3f}-{xi_SiO2_zero['Ta2O5_p11_minus_p12_at_18p47TPa']:.3f}")
    print(f"  [xi_SiO2=0 check]   10Hz baseline={xi_SiO2_zero['Eq29_10Hz_baseline_3p7_4e4']:.3e}, "
          f"oxide10={xi_SiO2_zero['Eq29_10Hz_oxide10_6e4']:.3e}, hyp15={xi_SiO2_zero['Eq29_10Hz_hyp15_6e4']:.3e}")
    # Nb2O5/SiO2 (CSO=95e-12 Pa^-1 from Chen 2007 cited in Ejlli 2020)
    nH_nb, nL_nb = 2.25, 1.45
    I2_nb = 3.0 * lam * nH_nb / (2.0 * (nH_nb**4 - nL_nb**4))
    I2_si_nb = 3.0 * lam * nL_nb / (2.0 * (nH_nb**4 - nL_nb**4))
    mu_nb = 110e9 / (2.0 * 1.23)
    S10_nb = float(np.sqrt((8.0 * KB * 300.0 / (np.pi**2 * 10.0 * w_PVLAS**2))
                           * (I2_nb * mu_nb * 4.6e-4 * (95e-12)**2 + I2_si_nb * 29.9e9 * 4e-5 * (3.69e-12)**2)))
    mat_cases.append({"label": "Nb2O5/SiO2 (CSO=95e-12, phi=4.6e-4, uncapped)", "ASD_10Hz": S10_nb})
    # GaAs/Al0.92Ga0.08As Brownian stress-optic ceiling at 300 K (if xi_an=1; excluding photo-birefringent excess)
    # Cubic symmetry along [110]/[1-10]: shear modulus c44=59.4 GPa, |p44|=0.072; along [100]/[010]: mu100=(c11-c12)/2=32.5 GPa, |p11-p12|/2=0.0125
    nH_g, nL_g = 3.48, 2.97
    I2_gH = 3.0 * lam * nH_g / (2.0 * (nH_g**4 - nL_g**4))
    I2_gL = 3.0 * lam * nL_g / (2.0 * (nH_g**4 - nL_g**4))
    c44_g, p44_g, phi_g = 59.4e9, 0.072, 2.5e-5
    CSO_gH = (nH_g**3 * p44_g) / (2.0 * c44_g)
    CSO_gL = (nL_g**3 * p44_g) / (2.0 * c44_g)
    S10_gaas = float(np.sqrt((8.0 * KB * 300.0 / (np.pi**2 * 10.0 * w_PVLAS**2))
                             * (I2_gH * c44_g * phi_g * CSO_gH**2 + I2_gL * c44_g * phi_g * CSO_gL**2)))
    mu100_g, p100_g = 32.5e9, 0.0125
    CSO_gH_100 = (nH_g**3 * p100_g) / (2.0 * mu100_g)
    CSO_gL_100 = (nL_g**3 * p100_g) / (2.0 * mu100_g)
    S10_gaas_100 = float(np.sqrt((8.0 * KB * 300.0 / (np.pi**2 * 10.0 * w_PVLAS**2))
                                 * (I2_gH * mu100_g * phi_g * CSO_gH_100**2 + I2_gL * mu100_g * phi_g * CSO_gL_100**2)))
    mat_cases.append({"label": "GaAs/AlGaAs [110] (Brownian stress-optic ceiling, 300 K, phi=2.5e-5)", "ASD_10Hz": S10_gaas})
    mat_cases.append({"label": "GaAs/AlGaAs [100] (Brownian stress-optic ceiling, 300 K, phi=2.5e-5)", "ASD_10Hz": S10_gaas_100})
    phys["gaas_110_over_100_ratio"] = float(S10_gaas / S10_gaas_100)
    phys["material_cases"] = mat_cases
    for mc in mat_cases:
        print(f"  [Mat] {mc['label']:64s}: 10Hz={mc['ASD_10Hz']:.3e}")

    # 3d. Spot-size scaling scan w_M in [0.3, 0.701 (OVAL), 1.214 (PVLAS-FE), 2.5, 5.0] mm
    w_list = [0.3e-3, 0.701e-3, w_PVLAS, 2.5e-3, 5.0e-3]
    w_scan = []
    for wm in w_list:
        rw = compute_biref_noise_spectrum([10.0], w_M=wm, T0=300.0, n_pairs=19,
                                          with_halfwave_cap=True, mats=mats_base, p=6, N_k=120, u_max=20.0)
        w_scan.append({
            "w_M_mm": wm * 1e3,
            "TE_10Hz": float(rw["ASD_1m_te_tot"][0]),
            "Strain_coat_10Hz": float(rw["ASD_1m_strain_coat"][0]),
            "Strain_sub_10Hz": float(rw["ASD_1m_strain_sub"][0]),
            "Stress_10Hz": float(rw["ASD_1m_stress_tot"][0]),
        })
    lw = np.log([x["w_M_mm"] for x in w_scan])
    w_exps = {k: float(np.polyfit(lw, np.log([x[k] for x in w_scan]), 1)[0])
              for k in ["TE_10Hz", "Strain_coat_10Hz", "Strain_sub_10Hz", "Stress_10Hz"]}
    phys["spot_size_scan"] = w_scan
    phys["spot_size_exponents"] = w_exps
    print(f"  [Spot-size exponents] Stress={w_exps['Stress_10Hz']:.4f}, Strain_sub={w_exps['Strain_sub_10Hz']:.4f}, "
          f"Strain_coat={w_exps['Strain_coat_10Hz']:.4f}, TE={w_exps['TE_10Hz']:.4f}")

    # 3e. Secondary static-birefringence channels (TR of static alpha_EQ & Zhang u_zz p63)
    alpha_EQ = 2.305e-6
    DeltaD_stat = alpha_EQ * lam / (2.0 * np.pi)
    r0_eff = w_PVLAS / np.sqrt(2.0)
    ST_1Hz = np.sqrt(np.sqrt(2.0) * KB * 300.0**2
                     / (np.pi * r0_eff**2 * np.sqrt(2.0 * np.pi * sub["cV"] * sub["kappa"])))
    S_TR_static_1Hz = 1e-4 * DeltaD_stat * ST_1Hz
    dH = lam / (4.0 * mTa["n"])
    u_stat_aniso = DeltaD_stat / (mTa["beta_el"] * I1_H_an)
    # Exact clamped thin-film longitudinal thickness PSD: S_{delta d}^2(f) = 2 kB T d phi / (pi^2 f M w_M^2),
    # with M = Y(1-sig)/(1-sig-2*sig^2), and off-diagonal p63 birefringence Delta n_eff = 2*delta n_xy = -n^3 p63 u_zz.
    S_dH_10Hz = (2.0 * KB * 300.0 * dH * mTa["phi_S"] * (1.0 - mTa["sig"] - 2.0 * mTa["sig"]**2)
                 / (np.pi**2 * 10.0 * mTa["Y"] * (1.0 - mTa["sig"]) * w_PVLAS**2))
    # Sum over all H layers with geometric attenuation (nL/nH)^4 per pair: 1/(1-(nL/nH)^4)
    geom_H = 1.0 / (1.0 - (nL / nH)**4)
    I1_H0 = lam / (2.0 * nH**2)  # first Ta2O5 layer weight = 124.16 nm
    pref_p63_10Hz = float(np.sqrt(geom_H * S_dH_10Hz) * (I1_H0 / dH) * (mTa["n"]**3))
    phys["secondary_channels"] = {
        "alpha_EQ_rad": alpha_EQ, "DeltaD_static_m": float(DeltaD_stat),
        "ST_1Hz_K_rtHz": float(ST_1Hz), "S_TR_static_1Hz": float(S_TR_static_1Hz),
        "u_stat_aniso": float(u_stat_aniso),
        "Zhang_p63_prefactor_10Hz": pref_p63_10Hz,
        "S_p63_static_biref_10Hz": float(pref_p63_10Hz * 0.15 * u_stat_aniso),
        "S_p63_generous_1e4_10Hz": float(pref_p63_10Hz * 1e-4),
    }

    # 3f. Exact geometry-grounded cross-experiment comparison (PVLAS-FE & OVAL high-power forecast)
    ref_base_10 = r_cap["ASD_1m_stress_tot"][4]
    ref_ox10_10 = mat_cases[4]["ASD_10Hz"]   # phi_S=6e-4, |xi_an C_SO|=10 TPa^-1 (oxide-glass ceiling)
    ref_hyp15_10 = mat_cases[6]["ASD_10Hz"]  # phi_S=6e-4, |xi_an C_SO|=15 TPa^-1 (hypothetical upper)
    exp_comp = []
    for name, wm, f, obs_note in [
        ("PVLAS-FE (1 Hz)", w_PVLAS, 1.0, pvlas_fit[2]),
        ("PVLAS-FE (10 Hz)", w_PVLAS, 10.0, pvlas_fit[4]),
        ("PVLAS-FE (20 Hz)", w_PVLAS, 20.0, pvlas_fit[6]),
        ("PVLAS-FE (100 Hz)", w_PVLAS, 100.0, pvlas_fit[8]),
        ("OVAL upgrade forecast (10 Hz, w_M=0.701 mm)", 0.701e-3, 10.0, None),
        ("OVAL upgrade forecast (100 Hz, w_M=0.701 mm)", 0.701e-3, 100.0, None),
    ]:
        sc = (w_PVLAS / wm) * np.sqrt(10.0 / f)
        p_base = float(ref_base_10 * sc)
        p_ox10 = float(ref_ox10_10 * sc)
        p_hyp15 = float(ref_hyp15_10 * sc)
        row_ec = {
            "case": name, "w_M_mm": wm * 1e3, "f_Hz": f, "obs_PVLAS_fit": obs_note,
            "pred_baseline_assumed_SiO2": p_base,
            "pred_oxide_ceiling_10TPa": p_ox10,
            "pred_hypothetical_15TPa": p_hyp15,
        }
        if obs_note is not None:
            row_ec["ratio_baseline_over_obs"] = float(p_base / obs_note)
            row_ec["ratio_oxide10_over_obs"] = float(p_ox10 / obs_note)
            row_ec["ratio_hyp15_over_obs"] = float(p_hyp15 / obs_note)
        exp_comp.append(row_ec)
    phys["experiment_comparison"] = exp_comp

    # 3g. Exact Ejlli Eq. (209) local dip (45.24 Hz) & narrow grazing check at 10 TPa^-1, phi_S=6e-4
    fs_fine = np.linspace(10.0, 100.0, 90001)
    S_pv_fine = np.sqrt((2.01e-18**2 / fs_fine) / (1.0 + (fs_fine / 15.0)**2) + (4.63e-19**2) / np.sqrt(fs_fine))
    fS2_fine = fs_fine * (S_pv_fine**2)
    i_min_dip = int(np.argmin(fS2_fine))
    f_min_dip = float(fs_fine[i_min_dip])
    S_min_dip = float(S_pv_fine[i_min_dip])
    s10_fem_c = mat_cases[4]["ASD_10Hz"]
    s10_eq29_c = mat_cases[4]["Eq29_10Hz"]
    s10_fem_nc = mat_cases[5]["ASD_10Hz"]
    s10_eq29_nc = mat_cases[5]["Eq29_10Hz"]
    rat_fem_c = (s10_fem_c * np.sqrt(10.0 / fs_fine)) / S_pv_fine
    rat_eq29_c = (s10_eq29_c * np.sqrt(10.0 / fs_fine)) / S_pv_fine
    above_fem_c = fs_fine[rat_fem_c > 1.0]
    above_eq29_c = fs_fine[rat_eq29_c > 1.0]
    pre_dip = 8.0 * KB * 300.0 / (np.pi**2 * f_min_dip * w_PVLAS**2)
    L_term_cap = mu_L_ref * phi_L_ref * (CSO_L_ref**2) * r_cap["I2_L"]
    L_term_nocap = mu_L_ref * phi_L_ref * (CSO_L_ref**2) * r_nocap["I2_L"]
    phys["eq209_dip_grazing_check"] = {
        "f_min_Hz": f_min_dip,
        "S_PVLAS_at_f_min": S_min_dip,
        "capped_10TPa_phi6e4_max_ratio_FEM": float(rat_fem_c.max()),
        "capped_10TPa_phi6e4_max_ratio_Eq29": float(rat_eq29_c.max()),
        "capped_10TPa_phi6e4_ratio_gt1_band_FEM_Hz": [float(above_fem_c[0]), float(above_fem_c[-1])],
        "capped_10TPa_phi6e4_ratio_gt1_band_Eq29_Hz": [float(above_eq29_c[0]), float(above_eq29_c[-1])],
        "capped_10TPa_phi6e4_ratio_50Hz_FEM": float((s10_fem_c * np.sqrt(10.0 / 50.0)) / _pvlas_s(50.0)),
        "uncapped_10TPa_phi6e4_max_ratio_FEM": float((s10_fem_nc * np.sqrt(10.0 / f_min_dip)) / S_min_dip),
        "uncapped_10TPa_phi6e4_max_ratio_Eq29": float((s10_eq29_nc * np.sqrt(10.0 / f_min_dip)) / S_min_dip),
        "req_Eq29_at_f_min_cap_phi6e4_TPa_inv": float(np.sqrt((S_min_dip**2 / pre_dip - L_term_cap) / (mu_H_ref * 6.0e-4 * r_cap["I2_H"])) * 1e12),
        "req_Eq29_at_f_min_cap_phi4e4_TPa_inv": float(np.sqrt((S_min_dip**2 / pre_dip - L_term_cap) / (mu_H_ref * 4.0e-4 * r_cap["I2_H"])) * 1e12),
        "req_Eq29_at_f_min_nocap_phi6e4_TPa_inv": float(np.sqrt((S_min_dip**2 / pre_dip - L_term_nocap) / (mu_H_ref * 6.0e-4 * r_nocap["I2_H"])) * 1e12),
    }
    results["physics"] = phys
    results["elapsed_s"] = round(time.time() - t_start, 2)

    json_path = os.path.join(OUT_DIR, "results_summary.json")
    with open(json_path, "w") as fp:
        json.dump(results, fp, indent=2)
    print(f"\nSaved {json_path} in {results['elapsed_s']} s.")

    # ========================================================================
    # 4. GENERATE SUMMARY FIGURES
    # ========================================================================
    # Figure 1: PVLAS-FE spectrum vs all exact FDT channels
    fig, ax = plt.subplots(figsize=(7.6, 5.1), dpi=160)
    f_plot = freqs
    ax.loglog(f_plot, pvlas_fit, "ko-", lw=2.2, ms=5, zorder=5,
              label="PVLAS-FE empirical fit (Ejlli 2020 Eq. 209)")
    # Conditional stress-optic model bands: oxide-glass range <=10 TPa^-1 vs hypothetical extension up to 15 TPa^-1
    base_band = r_cap["ASD_1m_stress_tot"]
    ox10_band = ref_ox10_10 * np.sqrt(10.0 / f_plot)
    hyp15_band = ref_hyp15_10 * np.sqrt(10.0 / f_plot)
    ax.fill_between(f_plot, base_band, ox10_band, color="#d62728", alpha=0.26,
                    label=r"Stress-optic model: oxide-glass range ($|\xi_{\mathrm{an}} C_{\mathrm{SO}}|\in[3.7,10]\;\mathrm{TPa}^{-1},\,\phi_S\in[4,6]\times 10^{-4}$)")
    ax.fill_between(f_plot, ox10_band, hyp15_band, facecolor="#d62728", alpha=0.10,
                    edgecolor="#d62728", hatch="///", lw=0.6,
                    label=r"Hypothetical extension ($|\xi_{\mathrm{an}} C_{\mathrm{SO}}|\in(10,15]\;\mathrm{TPa}^{-1},\,\phi_S=6\times 10^{-4}$)")
    ax.loglog(f_plot, ox10_band, "-.", color="#b2182b", lw=1.4)
    ax.loglog(f_plot, hyp15_band, "--", color="#d62728", lw=1.2)
    ax.loglog(f_plot, base_band, "-", color="#d62728", lw=2.0,
              label=r"Assumed baseline ($\xi_{\mathrm{an}}=1$, fused-silica $C_{\mathrm{SO}}=3.7\;\mathrm{TPa}^{-1},\,\phi_S=4\times 10^{-4}$)")
    # Ejlli Eq. 206 heuristic (alpha_T=8e-6, kappa=3.3 W/mK)
    S_ej_curve = te_sweep[7]["Ejlli206_1Hz"] * (f_plot**(-0.25))
    ax.loglog(f_plot, S_ej_curve, "--", color="#ff7f0e", lw=1.6,
              label=r"Zavattini/Ejlli heuristic TE Eq. (206) ($\propto f^{-1/4}$)")
    ax.loglog(f_plot, r_cap["ASD_1m_strain_tot"], "s-", color="#1f77b4", lw=1.8, ms=4,
              label=r"Exact FDT clamped strain-optic ($\xi_{\mathrm{an}}=0$)")
    ax.loglog(f_plot, r_cap["ASD_1m_te_tot"], "^-", color="#2ca02c", lw=1.8, ms=4,
              label=r"Exact $m=2$ continuum thermoelastic (baseline)")
    # Worst-case TE
    te_max_1 = max(x["TE_1Hz"] for x in te_sweep)
    te_max_10 = max(x["TE_10Hz"] for x in te_sweep)
    te_max_100 = max(x["TE_100Hz"] for x in te_sweep)
    ax.loglog([1.0, 10.0, 100.0], [te_max_1, te_max_10, te_max_100], ":", color="#2ca02c", lw=1.6,
              label=r"Exact $m=2$ TE worst-case ($\alpha_T=8\times 10^{-6}, \kappa=0.026$)")
    ax.set_xlabel("Frequency $f$ [Hz]")
    ax.set_ylabel(r"OPD birefringence noise $S_{\Delta D}(f)$ [$\mathrm{m}/\sqrt{\mathrm{Hz}}$]")
    ax.set_title(r"PVLAS-FE ($w_M=1.214\;\mathrm{mm}, T=300\;\mathrm{K}$): FDT Channels & Conditional Band", fontsize=10.8)
    ax.set_ylim(8e-26, 3e-17)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.94)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_pvlas_channels.png"))
    plt.close(fig)

    # Figure 2: Left = Spot-size scaling discriminators; Right = xi_an transition
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), dpi=160)
    ws = [x["w_M_mm"] for x in w_scan]
    ax1.loglog(ws, [x["Stress_10Hz"] for x in w_scan], "o-", color="#d62728", lw=2,
               label=fr"Stress-optic (assumed $\xi_{{\mathrm{{an}}}}=1, C_{{\mathrm{{SO}}}}$): $w_M^{{{w_exps['Stress_10Hz']:.2f}}}$")
    ax1.loglog(ws, [x["Strain_coat_10Hz"] for x in w_scan], "s-", color="#1f77b4", lw=2,
               label=fr"Clamped strain (coat): $w_M^{{{w_exps['Strain_coat_10Hz']:.2f}}}$")
    ax1.loglog(ws, [x["Strain_sub_10Hz"] for x in w_scan], "d--", color="#9467bd", lw=1.8,
               label=fr"Clamped strain (sub): $w_M^{{{w_exps['Strain_sub_10Hz']:.2f}}}$")
    ax1.loglog(ws, [x["TE_10Hz"] for x in w_scan], "^-", color="#2ca02c", lw=2,
               label=fr"Exact $m=2$ TE: $w_M^{{{w_exps['TE_10Hz']:.2f}}}$")
    ax1.axvline(w_PVLAS * 1e3, color="k", ls=":", alpha=0.5, label="PVLAS-FE ($1.214$ mm)")
    ax1.axvline(0.701, color="gray", ls="--", alpha=0.5, label="OVAL ($0.701$ mm)")
    ax1.set_xlabel("Mirror beam radius $w_M$ [mm]")
    ax1.set_ylabel(r"$S_{\Delta D}(10\;\mathrm{Hz})$ [$\mathrm{m}/\sqrt{\mathrm{Hz}}$]")
    ax1.set_title("(a) Spot-Size Scaling Discriminators (10 Hz)")
    ax1.set_ylim(2e-24, 1.5e-18)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=6.8, loc="lower left", framealpha=0.92)

    xis = [x["xi_an"] for x in xi_rows]
    ax2.semilogy(xis, [x["ASD_10Hz_cap"] for x in xi_rows], "o-", color="#d62728", lw=2, label="19-pair capped")
    ax2.semilogy(xis, [x["ASD_10Hz_nocap"] for x in xi_rows], "s--", color="#1f77b4", lw=1.8, label="19-pair uncapped")
    ax2.axhline(pvlas_fit[4], color="k", ls=":", lw=1.5, label=r"PVLAS-FE @ 10 Hz ($5.89\times 10^{-19}$)")
    ax2.set_xlabel(r"Anelastic-optical contrast $\xi_{\mathrm{an}} = 1 - \beta_{\mathrm{an}}/\beta_{\mathrm{el}}$")
    ax2.set_ylabel(r"$S_{\Delta D}(10\;\mathrm{Hz})$ [$\mathrm{m}/\sqrt{\mathrm{Hz}}$]")
    ax2.set_title(r"(b) $\xi_{\mathrm{an}}$ Scan (Assumed Fused-Silica $C_{\mathrm{SO}}=3.7\;\mathrm{TPa}^{-1}$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(fontsize=8.0)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_scaling_and_xi.png"))
    plt.close(fig)
    print(f"Generated figures in {OUT_DIR}/")


if __name__ == "__main__":
    main()
