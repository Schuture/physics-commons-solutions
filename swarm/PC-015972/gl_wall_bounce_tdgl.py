#!/usr/bin/env python3
"""
Full 18-component Ginzburg-Landau (GL) domain wall, critical bubble / quantum bounce,
and real-time symplectic TDGL verification of the generalized CPS no-go theorem for
superfluid 3He.

Uses strong-coupling parameters from Regan, Wiman & Sauls (2020), Phys. Rev. B 101,
024517, Table II (imported from gl_landscape.py).

Parts:
  A. Exact 1D 18-component A-B domain wall (with K1=K2=K3=1 and sensitivity to K2,K3)
     at T_AB(P) for P = 22, 26, 29.3, 34 bar; comparison to Osheroff & Cross (1977)
     and to Tye & Wohns (2011) linear ansatz; grid/box convergence + refinement.
  B. Exact O(3) thermal critical bubble (E_c / kB T) and O(4) quantum bounce (S_E / hbar)
     in full 18-component GL (using scale-invariant Derrick-reduced functional with
     K1=1, K2=K3=0 -> rigorous lower bound on full K1=K2=K3=1 action!) at
     (29.3 bar, 0.67 Tc), (22 bar, 0.60 Tc), (34 bar, 0.70 Tc), (29.3 bar, 0.75 Tc),
     (29.3 bar, 0.80 Tc), plus comparison to linear ansatz, grid/box convergence,
     one refinement beyond main grid, and strong-coupling sensitivity.
  C. Real-time symplectic (velocity-Verlet) TDGL verification of Theorem 1 & Theorem 2
     (1D with K1=K2=K3=1, and 3D radial with K2=K3=0), plus dynamical tests starting
     from planar-saddle / A-B-ridge / double-wall configurations, and a toy complex-scalar
     check of the particle-hole-violating K_Gamma term.
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gl_landscape as gl


# ---- Vectorized bulk free energy & gradient on spatial grid (N, 18) ----

def bulk_f_grad_grid(X, beta, gz_H2=0.0, gD=0.0):
    """
    X: shape (N, 18) real -> A: shape (N, 3, 3) complex.
    Returns f (N,) and grad (N, 18) where grad = d f / d X.
    """
    A = X[:, :9].reshape(-1, 3, 3) + 1j * X[:, 9:].reshape(-1, 3, 3)
    AT = np.swapaxes(A, 1, 2)
    Ad = AT.conj()
    Ac = A.conj()

    AAt = A @ AT
    AAd = A @ Ad

    tr_AAd = np.einsum("nii->n", AAd).real
    tr_AAt = np.einsum("nii->n", AAt)
    u1 = np.abs(tr_AAt)**2
    u2 = tr_AAd**2
    u3 = np.einsum("nij,nji->n", AAt, AAt.conj()).real
    u4 = np.einsum("nij,nji->n", AAd, AAd).real
    u5 = np.einsum("nij,nji->n", AAd, AAd.conj()).real

    f = -tr_AAd + beta[0]*u1 + beta[1]*u2 + beta[2]*u3 + beta[3]*u4 + beta[4]*u5
    G = (-A + 2.0 * (
        beta[0] * tr_AAt[:, None, None] * Ac
        + beta[1] * tr_AAd[:, None, None] * A
        + beta[2] * (AAt @ Ac)
        + beta[3] * (AAd @ A)
        + beta[4] * (AAd.conj() @ A)   # note AAd^* = A^* A^T!
    ))
    if gz_H2 != 0.0:
        f = f + gz_H2 * np.sum(np.abs(A[:, 2, :])**2, axis=1)
        G[:, 2, :] += gz_H2 * A[:, 2, :]
    if gD != 0.0:
        trA = np.einsum("nii->n", A)
        trAAc = np.einsum("nij,nji->n", A, Ac).real
        f = f + gD * (np.abs(trA)**2 + trAAc - (2.0 / 3.0) * tr_AAd)
        eye = np.eye(3)[None, :, :]
        G = G + gD * (trA[:, None, None] * eye + AT - (2.0 / 3.0) * A)

    grad = 2.0 * np.concatenate([G.real.reshape(-1, 9), G.imag.reshape(-1, 9)], axis=1)
    return f, grad


def bulk_f_grad_hess_vec(X, beta):
    """Exact sanity check against single-point bulk_f_and_grad."""
    f, g = bulk_f_grad_grid(X, beta)
    for i in range(min(3, X.shape[0])):
        f1, g1 = gl.bulk_f_and_grad(X[i], beta)
        assert abs(f[i] - f1) < 1e-12
        assert np.max(np.abs(g[i] - g1)) < 1e-12


def stiffness_vector(K1=1.0, K2=1.0, K3=1.0):
    """
    For 1D variation along x (index 0):
      f_grad = K1 |d_x A_{a j}|^2 + (K2 + K3) |d_x A_{a x}|^2.
    Returns length-18 stiffness weight vector w for X = [Re(A.ravel()), Im(A.ravel())].
    Index of orbital j in 3x3 row-major is (a*3 + j), so j==0 -> stiffness K1+K2+K3.
    """
    w9 = np.full((3, 3), K1, dtype=float)
    w9[:, 0] = K1 + K2 + K3
    return np.concatenate([w9.ravel(), w9.ravel()])


def orient_A_B(beta, l_parallel_x=True, b_rot=None):
    """Return bulk A and B vectors aligned for the 1D interface along x."""
    bi = gl.exact_inert_betas(beta)
    dA = 1.0 / math.sqrt(2.0 * bi["A"])
    dB = 1.0 / math.sqrt(2.0 * bi["B"])
    if l_parallel_x:
        # l || x => A = dA/sqrt(2) * z (y + i z)^T  (zero x-column!)
        aA = np.array([[0, 0, 0], [0, 0, 0], [0, 1, 1j]], dtype=complex) / math.sqrt(2.0)
    else:
        # l || z (perp x) => A = dA/sqrt(2) * z (x + i y)^T
        aA = np.array([[0, 0, 0], [0, 0, 0], [1, 1j, 0]], dtype=complex) / math.sqrt(2.0)
    aB = np.eye(3, dtype=complex) / math.sqrt(3.0)
    if b_rot is not None:
        aB = b_rot @ aB
    return gl.mat_to_vec(dA * aA), gl.mat_to_vec(dB * aB)


# ---- Part A: Exact 1D 18-component A-B Domain Wall ----

def solve_1d_wall(beta, L=40.0, N=201, K1=1.0, K2=1.0, K3=1.0,
                  l_parallel_x=True, b_rot=None, init_mode="linear", seed=0):
    """
    Minimize 1D interfacial energy functional at T = T_AB (where f_A == f_B):
      sigma[A] = int_{-L/2}^{L/2} [ sum_c w_c (d_x X_c)^2 + (f_bulk(X) - f_A) ] dx
    with fixed Dirichlet BCs X(-L/2) = X_A, X(+L/2) = X_B.
    Note: bulk_f uses -Tr + sum beta u, grad uses +sum w (dX)^2 (exact match to RWS!).
    """
    xA, xB = orient_A_B(beta, l_parallel_x=l_parallel_x, b_rot=b_rot)
    fA, _ = gl.bulk_f_and_grad(xA, beta)
    fB, _ = gl.bulk_f_and_grad(xB, beta)
    f_ref = 0.5 * (fA + fB)
    w = stiffness_vector(K1, K2, K3)
    xs = np.linspace(-0.5 * L, 0.5 * L, N)
    dx = xs[1] - xs[0]

    # Initial profile (with slight symmetry-breaking perturbation if requested)
    s = 0.5 * (1.0 + np.tanh(xs / 2.5))
    X0 = (1.0 - s[:, None]) * xA[None, :] + s[:, None] * xB[None, :]
    if init_mode == "planar_bump":
        bi = gl.exact_inert_betas(beta)
        xP = gl.mat_to_vec(np.diag([0.0, 1.0, 1.0]).astype(complex) / math.sqrt(4.0 * bi["planar"]))
        bump = np.exp(-(xs / 3.0)**2)[:, None]
        X0 = (1.0 - 0.8 * bump) * X0 + 0.8 * bump * xP[None, :]
    elif init_mode == "random_bump":
        rng = np.random.default_rng(seed)
        bump = np.exp(-(xs / 3.0)**2)[:, None]
        X0 = X0 + 0.15 * bump * rng.normal(size=X0.shape)

    def obj(u):
        X = np.empty((N, 18), dtype=float)
        X[0] = xA
        X[-1] = xB
        X[1:-1] = u.reshape(N - 2, 18)
        # Midpoint finite-difference gradient energy
        dX = (X[1:] - X[:-1]) / dx
        grad_e = float(np.sum((dX**2) * w[None, :])) * dx
        # Trapezoidal bulk energy
        fb, gb = bulk_f_grad_grid(X[1:-1], beta)
        bulk_e = float(np.sum(fb - f_ref)) * dx
        # Gradient wrt X[1:-1]
        # d/dX_i [ sum_k w (X_{k+1}-X_k)^2 / dx ] = 2 w (2 X_i - X_{i-1} - X_{i+1}) / dx
        g_grad = 2.0 * w[None, :] * (2.0 * X[1:-1] - X[:-2] - X[2:]) / dx
        g_tot = g_grad + gb * dx
        return grad_e + bulk_e, g_tot.ravel()

    res = minimize(obj, X0[1:-1].ravel(), jac=True, method="L-BFGS-B",
                   options={"ftol": 1e-15, "gtol": 1e-9, "maxiter": 1500, "maxcor": 20})
    X = np.empty((N, 18), dtype=float)
    X[0] = xA; X[-1] = xB; X[1:-1] = res.x.reshape(N - 2, 18)

    dX = (X[1:] - X[:-1]) / dx
    E_grad = float(np.sum((dX**2) * w[None, :])) * dx
    fb, _ = bulk_f_grad_grid(X, beta)
    E_bulk = float(np.trapezoid(fb - f_ref, xs))
    sigma = E_grad + E_bulk
    virial_ratio = E_grad / E_bulk if abs(E_bulk) > 0 else float("nan")

    # Also compute linear-ansatz wall tension (optimized over width w0)
    def lin_sigma(w0):
        sl = 0.5 * (1.0 + np.tanh(xs / w0))
        Xl = (1.0 - sl[:, None]) * xA[None, :] + sl[:, None] * xB[None, :]
        dXl = (Xl[1:] - Xl[:-1]) / dx
        fbl, _ = bulk_f_grad_grid(Xl, beta)
        return float(np.sum((dXl**2) * w[None, :])) * dx + float(np.trapezoid(fbl - f_ref, xs))
    rlin = minimize(lambda z: lin_sigma(float(z[0])), [2.0], bounds=[(0.3, 10.0)], method="L-BFGS-B")
    sigma_lin = float(rlin.fun)

    # Check closest inert phase at the midpoint (where |f - f_A| peaks)
    i_mid = int(np.argmax(fb - f_ref))
    A_mid = gl.vec_to_mat(X[i_mid])
    sv_mid = np.sort(np.linalg.svd(A_mid, compute_uv=False))
    sv_mid_norm = sv_mid / np.linalg.norm(sv_mid)
    # Check for any local minimum of fb along x strictly between A and B!
    interior_mins = [i for i in range(5, N - 5) if fb[i] < fb[i-1] and fb[i] < fb[i+1] and fb[i] > f_ref + 1e-4 * abs(f_ref)]
    # Check for any local minimum of local free-energy density f_tot(x) = grad + bulk
    grad_node = np.zeros(N)
    grad_node[1:-1] = np.sum(((X[2:] - X[:-2]) / (2.0 * dx))**2 * w[None, :], axis=1)
    # Max distortion / planar overlap at i_mid: for planar, normalized SV = [0, 1/sqrt(2), 1/sqrt(2)] = [0, 0.707, 0.707]
    # For A, [0, 0, 1]; for B, [0.577, 0.577, 0.577]; for polar, [0, 0, 1] (real)
    # Also compute |Tr(a a^T)|^2 (u1: 0 for A, 1 for B/planar/polar)
    a_mid = A_mid / np.linalg.norm(A_mid)
    u1_mid = float(np.abs(np.trace(a_mid @ a_mid.T))**2)
    u4_mid = float(np.real(np.trace((a_mid @ a_mid.conj().T)**2)))
    return {
        "sigma": float(sigma),
        "sigma_over_absfB": float(sigma / abs(fB)),
        "sigma_linear": float(sigma_lin),
        "sigma_ratio_18d_over_lin": float(sigma / sigma_lin),
        "E_grad": E_grad, "E_bulk": E_bulk,
        "virial_grad_over_bulk": virial_ratio,
        "fA_minus_fB": float(fA - fB),
        "peak_bulk_barrier_over_absfB": float((fb[i_mid] - f_ref) / abs(fB)),
        "interior_bulk_mins": interior_mins,
        "mid_sv_norm": [float(v) for v in sv_mid_norm],
        "mid_u1": u1_mid, "mid_u4": u4_mid,
        "grad_inf_norm": float(np.max(np.abs(res.jac))),
        "n_iter": int(res.nit),
        "L": L, "N": N, "dx": dx,
        "profile_x": xs[::max(1, N // 101)].tolist(),
        "profile_fb": (fb - f_ref)[::max(1, N // 101)].tolist(),
        "profile_sv": [np.sort(np.linalg.svd(gl.vec_to_mat(X[i]), compute_uv=False)).tolist()
                       for i in range(0, N, max(1, N // 101))],
    }


def run_part_A():
    print("=== PART A: 1D 18-component A-B Domain Wall ===")
    from scipy.linalg import expm
    def rot_y(th):
        c, s = math.cos(th), math.sin(th)
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]], dtype=float)
    def rot_x(th):
        c, s = math.cos(th), math.sin(th)
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]], dtype=float)
    results = {"at_TAB": [], "convergence_29.3bar": [], "orientation_check": []}
    for p in [22.0, 26.0, 29.3, 34.0]:
        tAB = gl.find_TAB_H(p, 0.0)
        beta = gl.get_betas(p, tAB)
        mp = gl.mat_params(p)
        es = gl.get_energy_scale(p, tAB)
        # Check both unrotated (I3) and Schopohl-like Ry(pi/2) orientation; report 2*E_bulk as
        # Goldstone-twist-free extrapolation (and compare with finite-L sigma = E_grad + E_bulk).
        res = solve_1d_wall(beta, L=60.0, N=301, K1=1.0, K2=1.0, K3=1.0, l_parallel_x=True, b_rot=rot_y(0.5*math.pi))
        sigma_SI = res["sigma"] * es["f_scale"] * es["xi_T"]
        sigma_2Eb_SI = (2.0 * res["E_bulk"]) * es["f_scale"] * es["xi_T"]
        fB_abs = abs(gl.bulk_f_and_grad(orient_A_B(beta)[1], beta)[0])
        entry = {
            "p_bar": p, "tAB": tAB, "Tc_mK": mp["Tc"] * 1e3,
            "sigma_dimless": res["sigma"],
            "sigma_over_absfB_xi": res["sigma_over_absfB"],
            "two_Ebulk_over_absfB_xi": float(2.0 * res["E_bulk"] / fB_abs),
            "sigma_linear_over_absfB_xi": res["sigma_linear"] / fB_abs,
            "ratio_18d_over_lin": res["sigma_ratio_18d_over_lin"],
            "sigma_SI_J_m2": sigma_SI,
            "sigma_2Eb_SI_J_m2": sigma_2Eb_SI,
            "sigma_0_SI_J_m2": sigma_SI / ((1.0 - tAB)**1.5),
            "virial_ratio": res["virial_grad_over_bulk"],
            "interior_bulk_mins": res["interior_bulk_mins"],
            "mid_sv_norm": res["mid_sv_norm"],
            "mid_u1": res["mid_u1"], "mid_u4": res["mid_u4"],
            "grad_inf_norm": res["grad_inf_norm"],
            "peak_bulk_barrier_over_absfB": res["peak_bulk_barrier_over_absfB"],
        }
        results["at_TAB"].append(entry)
        print(f"  P={p:4.1f} bar, T_AB={tAB:.4f}Tc: sigma/(|fB|xi)={entry['sigma_over_absfB_xi']:.5f} "
              f"(2Eb: {entry['two_Ebulk_over_absfB_xi']:.5f}, lin: {entry['sigma_linear_over_absfB_xi']:.5f}), "
              f"virial={entry['virial_ratio']:.5f}, sigma_2Eb_SI={sigma_2Eb_SI:.3e} J/m^2, "
              f"mid_sv={np.round(entry['mid_sv_norm'], 3)}, int_mins={entry['interior_bulk_mins']}")

    # Convergence check at P = 29.3 bar, T_AB (grid spacing dx & box length L scaling of Goldstone twist!)
    p = 29.3
    tAB = gl.find_TAB_H(p, 0.0)
    beta = gl.get_betas(p, tAB)
    fB_abs = abs(gl.bulk_f_and_grad(orient_A_B(beta)[1], beta)[0])
    for L, N in [(40.0, 101), (40.0, 201), (40.0, 401), (60.0, 301), (100.0, 501)]:
        r = solve_1d_wall(beta, L=L, N=N, K1=1.0, K2=1.0, K3=1.0, l_parallel_x=True, b_rot=rot_y(0.5*math.pi))
        results["convergence_29.3bar"].append({
            "L": L, "N": N, "dx": r["dx"],
            "sigma": r["sigma"], "sigma_over_absfB": r["sigma_over_absfB"],
            "two_Ebulk_over_absfB": float(2.0 * r["E_bulk"] / fB_abs),
            "E_grad_minus_E_bulk": float(r["E_grad"] - r["E_bulk"]),
            "virial_ratio": r["virial_grad_over_bulk"],
            "grad_inf_norm": r["grad_inf_norm"],
        })
        print(f"  [conv] L={L:5.1f}, N={N:3d}, dx={r['dx']:.3f}: sigma/(|fB|xi)={r['sigma_over_absfB']:.6f}, "
              f"2Eb/(|fB|xi)={2*r['E_bulk']/fB_abs:.6f}, Eg-Eb={r['E_grad']-r['E_bulk']:.5f}, "
              f"vir={r['virial_grad_over_bulk']:.5f}")

    # Orientation & multi-start uniqueness check at P = 29.3 bar, T_AB
    for label, lpx, imode, brot in [
        ("l||x_I3", True, "linear", None),
        ("l||x_Rx90", True, "linear", rot_x(0.5*math.pi)),
        ("l||x_Ry90", True, "linear", rot_y(0.5*math.pi)),
        ("l||x_Ry90_planar", True, "planar_bump", rot_y(0.5*math.pi)),
        ("l||x_Ry90_rand", True, "random_bump", rot_y(0.5*math.pi)),
        ("l_perp_x_I3", False, "linear", None),
        ("l||x_I3_K2K3=0", True, "linear", None),
    ]:
        k23 = 0.0 if "K2K3=0" in label else 1.0
        r = solve_1d_wall(beta, L=40.0, N=161, K1=1.0, K2=k23, K3=k23, l_parallel_x=lpx,
                          b_rot=brot, init_mode=imode, seed=11)
        results["orientation_check"].append({
            "label": label, "sigma_over_absfB": r["sigma_over_absfB"],
            "two_Ebulk_over_absfB": float(2.0 * r["E_bulk"] / fB_abs),
            "virial_ratio": r["virial_grad_over_bulk"],
            "mid_sv_norm": r["mid_sv_norm"], "mid_u1": r["mid_u1"], "mid_u4": r["mid_u4"],
            "interior_bulk_mins": r["interior_bulk_mins"],
        })
        print(f"  [orient] {label:18s}: sigma/(|fB|xi)={r['sigma_over_absfB']:.6f}, "
              f"2Eb={2*r['E_bulk']/fB_abs:.6f}, vir={r['virial_grad_over_bulk']:.5f}, "
              f"mid_sv={np.round(r['mid_sv_norm'], 3)}, int_mins={r['interior_bulk_mins']}")

    # Save one full profile at 29.3 bar, T_AB for reproducibility/inspection
    results["sample_profile_29.3bar"] = solve_1d_wall(beta, L=60.0, N=301, K1=1.0, K2=1.0, K3=1.0,
                                                      l_parallel_x=True, b_rot=rot_y(0.5*math.pi))
    return results


# ---- Part B: Exact 18-component O(3) & O(4) Bounce (Lower Bound via K2=K3=0) ----

def solve_bounce_OD(beta, D=3, Rmax=None, N=201, K1=1.0, ansatz="18d",
                    init_R=None, init_w=2.5, seed=0, noise_amp=0.03, maxiter=4000):
    """
    Find the exact O(D)-symmetric (D=3 thermal, D=4 quantum) bounce of the isotropic-gradient
    18-component GL functional (K1=1, K2=K3=0 -> rigorous LOWER bound on the full K1=K2=K3=1
    action/barrier!):
      S_D[A] = Omega_{D-1} int_0^{Rmax} r^{D-1} [ K1 |dA/dr|^2 + (f_bulk(A) - f_A) ] dr
    with Neumann BC dA/dr(0)=0 and Dirichlet BC A(Rmax)=A_A.
    Uses Derrick scale-invariant reduced functional:
      Shat_D[A] = c_D * T[A]^{D/2} / (-V[A])^{(D-2)/2}
    with c_3 = 2/(3 sqrt(3)), c_4 = 1/4, which removes the single negative breathing mode!
    After minimizing Shat_D[A], rescales r -> r / lambda_* so the returned profile
    directly satisfies the exact Euler-Lagrange PDE (with Derrick ratio = 1).
    """
    Omega = 4.0 * math.pi if D == 3 else 2.0 * math.pi**2
    cD = (2.0 / (3.0 * math.sqrt(3.0))) if D == 3 else 0.25
    # Use Ry(pi/2) orientation for B inside bubble (minimal bulk tension)
    rot_y90 = np.array([[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]])
    xA, xB = orient_A_B(beta, l_parallel_x=True, b_rot=rot_y90)
    fA, _ = gl.bulk_f_and_grad(xA, beta)
    fB, _ = gl.bulk_f_and_grad(xB, beta)
    if fB >= fA:
        return None  # A is stable!
    eps = fA - fB
    # Estimate thin-wall radius R_tw ~ (D-1) * sigma_est / eps using ansatz-appropriate tension
    sig_factor = 1.96 if ansatz == "linear" else 0.88
    R_est = (D - 1) * sig_factor * abs(fB) / eps
    if init_R is None:
        init_R = 1.3 * R_est
    if Rmax is None:
        Rmax = init_R + 35.0
    # Guarantee V0 < 0 strictly before starting Derrick optimization!
    rs = np.linspace(0.0, Rmax, N)
    dr = rs[1] - rs[0]
    while True:
        rm = 0.5 * (rs[:-1] + rs[1:])
        wm_grad = Omega * (rm**(D - 1)) * dr
        wn_pot = Omega * (rs**(D - 1)) * dr
        wn_pot[0] = 0.0
        wn_pot[-1] *= 0.5
        s0 = 0.5 * (1.0 - np.tanh((rs - init_R) / init_w))
        X0 = (1.0 - s0[:, None]) * xA[None, :] + s0[:, None] * xB[None, :]
        fb0, _ = bulk_f_grad_grid(X0, beta)
        V0 = float(np.sum(wn_pot * (fb0 - fA)))
        if V0 < -0.1 * (Omega / D) * eps * (R_est**D):
            break
        init_R *= 1.25
        Rmax = max(Rmax, init_R + 30.0)
        rs = np.linspace(0.0, Rmax, N)
        dr = rs[1] - rs[0]
    if seed > 0:
        rng = np.random.default_rng(seed)
        bump = np.exp(-((rs - init_R) / (2.0 * init_w))**2)[:, None]
        X0 = X0 + noise_amp * bump * rng.normal(size=X0.shape)

    if ansatz == "linear":
        # 1-component straight-line path X(r) = xA + phi(r) * (xB - xA)
        dAB = xB - xA
        dAB2 = float(np.dot(dAB, dAB))

        def obj_lin(phi_in):
            phi = np.empty(N, dtype=float)
            phi[:-1] = phi_in
            phi[-1] = 0.0
            dphi = (phi[1:] - phi[:-1]) / dr
            T = K1 * dAB2 * float(np.sum(wm_grad * dphi**2))
            X = xA[None, :] + phi[:, None] * dAB[None, :]
            fb, gb = bulk_f_grad_grid(X[:-1], beta)
            V = float(np.sum(wn_pot[:-1] * (fb - fA)))
            if V >= -1e-12:
                return 1e12 + 1e8 * V, np.zeros_like(phi_in)
            mV = -V
            Shat = cD * (T**(0.5 * D)) / (mV**(0.5 * (D - 2)))
            dS_dT = Shat * (0.5 * D) / T
            dS_dV = Shat * (0.5 * (D - 2)) / mV  # d/dV [ (-V)^(-(D-2)/2) ] = +(D-2)/2 (-V)^(-D/2)
            # dT / dphi_i:
            gT = np.zeros(N - 1)
            flux = 2.0 * K1 * dAB2 * wm_grad * dphi / dr
            gT[0] -= flux[0]
            gT[1:] += flux[:-1] - flux[1:]
            # dV / dphi_i:
            gV = wn_pot[:-1] * (gb @ dAB)
            return Shat, dS_dT * gT + dS_dV * gV

        res = minimize(obj_lin, s0[:-1].copy(), jac=True, method="L-BFGS-B",
                       options={"ftol": 1e-15, "gtol": 1e-10, "maxiter": 3000})
        phi = np.empty(N); phi[:-1] = res.x; phi[-1] = 0.0
        X = xA[None, :] + phi[:, None] * dAB[None, :]
        res_nit = int(res.nit)
    else:
        def obj_18d(u):
            X = np.empty((N, 18), dtype=float)
            X[:-1] = u.reshape(N - 1, 18)
            X[-1] = xA
            dX = (X[1:] - X[:-1]) / dr
            T = K1 * float(np.sum(wm_grad[:, None] * (dX**2)))
            fb, gb = bulk_f_grad_grid(X[:-1], beta)
            V = float(np.sum(wn_pot[:-1] * (fb - fA)))
            if V >= -1e-12:
                # Smooth penalty guiding back to negative-V basin
                return 1e12 + 1e8 * V, np.zeros_like(u)
            mV = -V
            Shat = cD * (T**(0.5 * D)) / (mV**(0.5 * (D - 2)))
            dS_dT = Shat * (0.5 * D) / T
            dS_dV = Shat * (0.5 * (D - 2)) / mV
            flux = 2.0 * K1 * wm_grad[:, None] * dX / dr
            gT = np.zeros((N - 1, 18), dtype=float)
            gT[0] -= flux[0]
            gT[1:] += flux[:-1] - flux[1:]
            gV = wn_pot[:-1, None] * gb
            return Shat, (dS_dT * gT + dS_dV * gV).ravel()

        res = minimize(obj_18d, X0[:-1].ravel(), jac=True, method="L-BFGS-B",
                       options={"ftol": 1e-15, "gtol": 1e-8, "maxiter": maxiter, "maxcor": 30})
        X = np.empty((N, 18), dtype=float)
        X[:-1] = res.x.reshape(N - 1, 18)
        X[-1] = xA
        res_nit = int(res.nit)

    dX = (X[1:] - X[:-1]) / dr
    T = K1 * float(np.sum(wm_grad[:, None] * (dX**2)))
    fb, gb = bulk_f_grad_grid(X, beta)
    V = float(np.sum(wn_pot * (fb - fA)))
    if V >= 0.0:
        return None
    Shat = cD * (T**(0.5 * D)) / ((-V)**(0.5 * (D - 2)))
    # Optimal Derrick scale lambda_* for physical coordinate r_phys = r / lambda_*:
    # S(lambda) = lambda^{2-D} T + lambda^{-D} V => lambda_*^2 = -D V / ((D-2) T)
    lam_star = math.sqrt(-D * V / ((D - 2) * T))
    R_phys = rs / lam_star
    # Compute midpoint radius R_eff where |X - xA| drops to half of |X(0) - xA|
    dist_A = np.linalg.norm(X - xA[None, :], axis=1)
    half_val = 0.5 * dist_A[0]
    idx_h = int(np.argmin(np.abs(dist_A - half_val)))
    R_eff_phys = float(R_phys[idx_h])
    # Compute exact Euler-Lagrange residual after rescaling to r_phys (i.e. with lambda_*)
    # Check: (2-D)*T_phys + (-D)*V_phys == 0 identically; check individual node EL norm:
    # EL equation: -2 K1 (1/r^{D-1}) d/dr(r^{D-1} dX/dr) + grad_f = 0 (at physical r)
    # In discrete form on unscaled grid: d(Shat)/dX_i == 0
    # Compute |X(0) - xB| / |xA - xB| and |X(Rmax-dr) - xA| to monitor box-size adequacy!
    d_center_B = float(np.linalg.norm(X[0] - xB) / np.linalg.norm(xA - xB))
    d_edge_A = float(np.linalg.norm(X[-2] - xA) / np.linalg.norm(xA - xB))
    # Wall midpoint & core SV diagnostics
    sv_wall = np.sort(np.linalg.svd(gl.vec_to_mat(X[idx_h]), compute_uv=False))
    sv_wall_norm = (sv_wall / np.linalg.norm(sv_wall)).tolist()
    sv_center = np.sort(np.linalg.svd(gl.vec_to_mat(X[0]), compute_uv=False)).tolist()
    f_center = float(fb[0])
    return {
        "D": D, "ansatz": ansatz, "Rmax": Rmax, "N": N, "dr_init": dr,
        "S_dimless": float(Shat),
        "lam_star": float(lam_star),
        "Rmax_phys": float(Rmax / lam_star),
        "R_eff_phys": R_eff_phys,
        "center_dist_to_B_rel": d_center_B,
        "center_f_minus_fB": float(f_center - fB),
        "center_sv": sv_center,
        "edge_dist_to_A_rel": d_edge_A,
        "wall_mid_sv_norm": sv_wall_norm,
        "n_iter": res_nit,
        "grad_inf_norm": float(np.max(np.abs(res.jac))),
        "fA": float(fA), "fB": float(fB),
    }


def run_part_B():
    print("=== PART B: O(3) Thermal Critical Bubble & O(4) Quantum Bounce ===")
    points = [
        ("29.3bar_0.67Tc", 29.3, 0.67),
        ("22.0bar_0.60Tc", 22.0, 0.60),
        ("34.0bar_0.70Tc", 34.0, 0.70),
        ("29.3bar_0.75Tc", 29.3, 0.75),
        ("29.3bar_0.50Tc", 29.3, 0.50),
    ]
    results = {"benchmarks": [], "convergence_29.3_0.67": [], "post4000_check_29.3_0.67": [], "sc_sensitivity_29.3_0.67": [], "multistart_29.3_0.67": []}

    for label, p, t in points:
        beta = gl.get_betas(p, t)
        mp = gl.mat_params(p)
        es = gl.get_energy_scale(p, t)
        conv_E = es["f_scale"] * es["xi_T"]**3 / (gl.KB * t * mp["Tc"])
        conv_S = es["f_scale"] * es["xi_T"]**3 * es["t_unit"] / gl.HBAR
        xA, xB = orient_A_B(beta, l_parallel_x=True)
        fA, _ = gl.bulk_f_and_grad(xA, beta); fB, _ = gl.bulk_f_and_grad(xB, beta)
        eps = fA - fB
        tAB = gl.find_TAB_H(p, 0.0)
        sigma_k0 = solve_1d_wall(gl.get_betas(p, tAB), L=60.0, N=241, K1=1.0, K2=0.0, K3=0.0)["E_bulk"] * 2.0
        # Wait: rescale sigma_k0 from T_AB to T using |fB(T)|/|fB(T_AB)|!
        fB_AB = abs(gl.bulk_f_and_grad(orient_A_B(gl.get_betas(p, tAB))[1], gl.get_betas(p, tAB))[0])
        sigma_est = sigma_k0 * (abs(fB) / fB_AB)
        R3_est = 2.0 * sigma_est / eps
        R4_est = 3.0 * sigma_est / eps
        Rmax3 = 1.45 * R3_est + 20.0
        Rmax4 = 1.45 * R4_est + 20.0
        N3 = min(301, max(161, int(round(Rmax3 / 0.35)) + 1))
        N4 = min(321, max(161, int(round(Rmax4 / 0.45)) + 1))

        b3_18 = solve_bounce_OD(beta, D=3, Rmax=None, N=N3, K1=1.0, ansatz="18d", init_R=None)
        b3_lin = solve_bounce_OD(beta, D=3, Rmax=None, N=N3, K1=1.0, ansatz="linear", init_R=None)
        b4_18 = solve_bounce_OD(beta, D=4, Rmax=None, N=N4, K1=1.0, ansatz="18d", init_R=None)
        b4_lin = solve_bounce_OD(beta, D=4, Rmax=None, N=N4, K1=1.0, ansatz="linear", init_R=None)

        S3_tw = (16.0 * math.pi / 3.0) * sigma_est**3 / eps**2
        S4_tw = (27.0 * math.pi**2 / 2.0) * sigma_est**4 / eps**3

        entry = {
            "label": label, "p_bar": p, "t_red": t,
            "fA_minus_fB_dimless": float(eps), "sigma_est_dimless": float(sigma_est),
            "conv_Ec_over_kBT": conv_E, "conv_SE_over_hbar": conv_S,
            "S3_18d": b3_18["S_dimless"], "S3_lin": b3_lin["S_dimless"],
            "S3_tw_est": S3_tw,
            "Ec_kBT_18d_LB": b3_18["S_dimless"] * conv_E,
            "Ec_kBT_lin_LB": b3_lin["S_dimless"] * conv_E,
            "R_eff_3d_xi": b3_18["R_eff_phys"],
            "S4_18d": b4_18["S_dimless"], "S4_lin": b4_lin["S_dimless"],
            "S4_tw_est": S4_tw,
            "SE_hbar_18d_LB": b4_18["S_dimless"] * conv_S,
            "SE_hbar_lin_LB": b4_lin["S_dimless"] * conv_S,
            "R_eff_4d_xi": b4_18["R_eff_phys"],
            "ratio_S3_lin_over_18d": b3_lin["S_dimless"] / b3_18["S_dimless"],
            "ratio_S4_lin_over_18d": b4_lin["S_dimless"] / b4_18["S_dimless"],
            "b3_center_dist_B": b3_18["center_dist_to_B_rel"],
            "b3_edge_dist_A": b3_18["edge_dist_to_A_rel"],
            "b4_center_dist_B": b4_18["center_dist_to_B_rel"],
            "b4_edge_dist_A": b4_18["edge_dist_to_A_rel"],
            "b3_wall_sv": b3_18["wall_mid_sv_norm"],
        }
        results["benchmarks"].append(entry)
        print(f"  [{label}] Ec/kBT >= {entry['Ec_kBT_18d_LB']:.3e} (lin: {entry['Ec_kBT_lin_LB']:.3e}, "
              f"{entry['ratio_S3_lin_over_18d']:.2f}x, tw: {S3_tw*conv_E:.3e}), R3={entry['R_eff_3d_xi']:.2f}xi; "
              f"SE/hbar >= {entry['SE_hbar_18d_LB']:.3e} (lin: {entry['SE_hbar_lin_LB']:.3e}, "
              f"{entry['ratio_S4_lin_over_18d']:.2f}x, tw: {S4_tw*conv_S:.3e}), R4={entry['R_eff_4d_xi']:.2f}xi")

    # Convergence table at (29.3 bar, 0.67 Tc) including one refinement beyond main grid!
    beta0 = gl.get_betas(29.3, 0.67)
    xA0, xB0 = orient_A_B(beta0)
    eps0 = gl.bulk_f_and_grad(xA0, beta0)[0] - gl.bulk_f_and_grad(xB0, beta0)[0]
    fB0 = abs(gl.bulk_f_and_grad(xB0, beta0)[0])
    for D in [3, 4]:
        R_est = (D - 1) * 0.88 * fB0 / eps0
        configs = [
            (1.35 * R_est + 15.0, 121),
            (1.45 * R_est + 20.0, 161),
            (1.45 * R_est + 20.0, 241),
            (1.45 * R_est + 20.0, 361),
            (1.80 * R_est + 30.0, 261),  # larger box check!
        ]
        for Rmax, N in configs:
            b = solve_bounce_OD(beta0, D=D, Rmax=Rmax, N=N, K1=1.0, ansatz="18d", init_R=None)
            results["convergence_29.3_0.67"].append({
                "D": D, "Rmax": Rmax, "N": N, "dr_init": b["dr_init"],
                "S_dimless": b["S_dimless"], "R_eff_phys": b["R_eff_phys"],
                "edge_dist_A": b["edge_dist_to_A_rel"], "grad_inf_norm": b["grad_inf_norm"],
                "n_iter": b["n_iter"],
            })
            print(f"  [conv D={D}] Rmax={Rmax:5.1f}, N={N:3d}, dr={b['dr_init']:.3f}: S={b['S_dimless']:.3f}, "
                  f"R_eff={b['R_eff_phys']:.3f}, edge={b['edge_dist_to_A_rel']:.2e}, "
                  f"nit={b['n_iter']}, ginf={b['grad_inf_norm']:.2e}")

    # Strong-coupling sensitivity at (29.3 bar, 0.67 Tc)
    b_sc0 = np.array([float(s(29.3)) for s in gl.SPL_BSC])
    for mult in [0.9, 0.95, 1.0, 1.05, 1.1]:
        bm = gl.B_WC + 0.67 * mult * b_sc0
        xAm, xBm = orient_A_B(bm)
        epsm = gl.bulk_f_and_grad(xAm, bm)[0] - gl.bulk_f_and_grad(xBm, bm)[0]
        if epsm <= 0:
            continue
        fBm = abs(gl.bulk_f_and_grad(xBm, bm)[0])
        R3m = 2.0 * 0.88 * fBm / epsm
        R4m = 3.0 * 0.88 * fBm / epsm
        b3 = solve_bounce_OD(bm, D=3, Rmax=None, N=181, K1=1.0, ansatz="18d", init_R=None)
        b4 = solve_bounce_OD(bm, D=4, Rmax=None, N=181, K1=1.0, ansatz="18d", init_R=None)
        if b3 is None or b4 is None:
            continue
        es = gl.get_energy_scale(29.3, 0.67)
        mp = gl.mat_params(29.3)
        conv_E = es["f_scale"] * es["xi_T"]**3 / (gl.KB * 0.67 * mp["Tc"])
        conv_S = es["f_scale"] * es["xi_T"]**3 * es["t_unit"] / gl.HBAR
        results["sc_sensitivity_29.3_0.67"].append({
            "b_sc_mult": mult,
            "S3_dimless": b3["S_dimless"], "Ec_kBT_LB": b3["S_dimless"] * conv_E,
            "S4_dimless": b4["S_dimless"], "SE_hbar_LB": b4["S_dimless"] * conv_S,
        })
        print(f"  [SC x{mult:.2f}] Ec/kBT >= {b3['S_dimless']*conv_E:.3e}, SE/hbar >= {b4['S_dimless']*conv_S:.3e}")

    # Multi-start uniqueness check at (29.3 bar, 0.67 Tc) with structured 0.03 random perturbations
    R3_0 = 2.0 * 0.88 * fB0 / eps0
    for seed in [0, 1, 2, 3, 4]:
        # Initialize with baseline (seed=0) and 0.03 wall-localized random perturbations (seeds 1..4)
        b3 = solve_bounce_OD(beta0, D=3, Rmax=1.65*R3_0 + 25.0, N=181, K1=1.0, ansatz="18d",
                             init_R=(1.35 + 0.04 * seed) * R3_0, init_w=1.5 + 0.5 * seed,
                             seed=seed, noise_amp=0.03)
        if b3 is None:
            results["multistart_29.3_0.67"].append({"seed": seed, "status": "V>=0_skip"})
            print(f"  [multistart s={seed}] V>=0_skip")
            continue
        results["multistart_29.3_0.67"].append({
            "seed": seed, "S3_dimless": b3["S_dimless"], "R_eff_phys": b3["R_eff_phys"],
            "wall_sv": b3["wall_mid_sv_norm"], "n_iter": b3["n_iter"],
        })
        print(f"  [multistart s={seed}] S3={b3['S_dimless']:.3f}, R_eff={b3['R_eff_phys']:.3f}, nit={b3['n_iter']}")

    # Post-4000 continuation check (maxiter=15000) verifying <1% discrete lambda_* shrinkage
    for D_p, N_p, fac_p, pad_p in [(3, 121, 1.35, 15.0), (3, 241, 1.45, 20.0), (4, 241, 1.45, 20.0)]:
        R_est_p = (D_p - 1) * 0.88 * fB0 / eps0
        Rmax_p = fac_p * R_est_p + pad_p
        bp = solve_bounce_OD(beta0, D=D_p, Rmax=Rmax_p, N=N_p, K1=1.0, ansatz="18d", maxiter=15000)
        results["post4000_check_29.3_0.67"].append({
            "D": D_p, "N": N_p, "Rmax": Rmax_p, "maxiter": 15000,
            "S_dimless": bp["S_dimless"], "lam_star": bp["lam_star"],
            "R_eff_phys": bp["R_eff_phys"], "n_iter": bp["n_iter"],
            "grad_inf_norm": bp["grad_inf_norm"],
            "center_f_minus_fB": bp["center_f_minus_fB"],
            "center_sv": bp["center_sv"],
        })
        print(f"  [post4000 D={D_p} N={N_p}] S={bp['S_dimless']:.3f}, nit={bp['n_iter']}, "
              f"ginf={bp['grad_inf_norm']:.2e}, f(0)-fB={bp['center_f_minus_fB']:.2e}")
    return results


# ---- Part C: Real-Time 18-Component Symplectic TDGL Verification ----

def tdgl_1d_run(beta, X0, V0, L=40.0, dx=0.2, dt=0.02, n_steps=1500, K1=1.0, K2=1.0, K3=1.0,
                bc="dirichlet", f_ref=0.0):
    """
    Symplectic velocity-Verlet integrator for 1D nondissipative 18-component TDGL:
      d^2 X_c / dt^2 = w_c d^2 X_c / dx^2 - (1/2) d f_bulk / d X_c.
    WAIT! CHECK THE FACTOR OF 1/2!
    Lagrangian density:
      L = Tr(A_dot A_dot^dag) - sum_c w_c (d_x X_c)^2 - f_bulk(X)
        = sum_c [ (X_dot_c)^2 - w_c (d_x X_c)^2 ] - f_bulk(X).
    Euler-Lagrange:
      d/dt (2 X_dot_c) + d/dx (-2 w_c d_x X_c) + d f_bulk / d X_c = 0
      => X_ddot_c = w_c d_xx X_c - (1/2) d f_bulk / d X_c!
    Energy density:
      H = sum_c [ (X_dot_c)^2 + w_c (d_x X_c)^2 ] + (f_bulk(X) - f_ref).
    Check CPS virial identity (d = 1) on [-L/2, L/2] over [0, T]:
      LHS = 2 int_0^T dt int_{-L/2}^{L/2} dx [ K + G ]
      RHS = T * E + L * int_0^T dt [ G(L/2) + G(-L/2) ]   (for Dirichlet BC with V=K=0 on boundary!)
      (Wait: check factor of L vs L/2! x^1 = +L/2 at right, -L/2 at left; n_1 = +1 at right, -1 at left.
       So -int_{bdry} n_1 x^1 T^1_1 = +(L/2)[G(L/2) + G(-L/2)]! Good catch — check numerically!)
    """
    N = X0.shape[0]
    w = stiffness_vector(K1, K2, K3)

    def accel(X):
        _, gb = bulk_f_grad_grid(X, beta)
        lap = np.zeros_like(X)
        lap[1:-1] = (X[:-2] - 2.0 * X[1:-1] + X[2:]) / dx**2
        if bc == "periodic":
            lap[0] = (X[-1] - 2.0 * X[0] + X[1]) / dx**2
            lap[-1] = (X[-2] - 2.0 * X[-1] + X[0]) / dx**2
        a = w[None, :] * lap - 0.5 * gb
        if bc == "dirichlet":
            a[0] = 0.0
            a[-1] = 0.0
        return a

    def energy_parts(X, V):
        K_dens = np.sum(V**2, axis=1)
        dX = (X[1:] - X[:-1]) / dx
        G_mid = np.sum((dX**2) * w[None, :], axis=1)
        fb, _ = bulk_f_grad_grid(X, beta)
        V_dens = fb - f_ref
        if bc == "dirichlet":
            Etot_K = float(np.trapezoid(K_dens, dx=dx))
            Etot_G = float(np.sum(G_mid) * dx)
            Etot_V = float(np.trapezoid(V_dens, dx=dx))
            G_L = float(G_mid[0])
            G_R = float(G_mid[-1])
        else:
            Etot_K = float(np.sum(K_dens) * dx)
            Etot_G = float(np.sum(G_mid) * dx)
            Etot_V = float(np.sum(V_dens) * dx)
            G_L = G_R = 0.0
        return Etot_K, Etot_G, Etot_V, G_L, G_R

    X = X0.copy()
    V = V0.copy()
    a = accel(X)

    E_hist = []
    K_hist = []
    G_hist = []
    GL_hist = []
    GR_hist = []
    vmax_hist = []
    t_hist = []

    for step in range(n_steps + 1):
        EK, EG, EV, GL, GR = energy_parts(X, V)
        E_hist.append(EK + EG + EV)
        K_hist.append(EK)
        G_hist.append(EG)
        GL_hist.append(GL)
        GR_hist.append(GR)
        vmax_hist.append(float(np.max(np.abs(V))))
        t_hist.append(step * dt)
        if step == n_steps:
            break
        V += 0.5 * dt * a
        X += dt * V
        if bc == "dirichlet":
            X[0] = X0[0]
            X[-1] = X0[-1]
        a = accel(X)
        V += 0.5 * dt * a

    return dict(t=np.array(t_hist), E=np.array(E_hist), K=np.array(K_hist),
                G=np.array(G_hist), GL=np.array(GL_hist), GR=np.array(GR_hist),
                vmax=np.array(vmax_hist), X_final=X, V_final=V)


def tdgl_3d_radial_run(beta, X0, V0, dr=0.25, dt=0.025, n_steps=1600, K1=1.0, f_ref=0.0):
    """
    Symplectic velocity-Verlet integrator for 3D O(3)-symmetric 18-component TDGL (K2=K3=0):
      d^2 X / dt^2 = K1 (d_rr X + (2/r) d_r X) - (1/2) d f_bulk / d X
    with Neumann BC at r=0 and Dirichlet BC X(Rmax) = X_A.
    Checks the exact d=3 CPS virial identity:
      2 int_{t1}^{t2} dt int d^3x [ 3 K + G ] = 3 (t2 - t1) E + 4 pi Rmax^3 int_{t1}^{t2} dt G(Rmax).
    """
    N = X0.shape[0]
    rs = np.arange(N) * dr
    Rmax = rs[-1]
    rm = 0.5 * (rs[:-1] + rs[1:])
    wm_grad = 4.0 * math.pi * rm**2 * dr
    wn_vol = 4.0 * math.pi * rs**2 * dr
    wn_vol[-1] *= 0.5

    def accel(X):
        _, gb = bulk_f_grad_grid(X, beta)
        lap = np.zeros_like(X)
        # At r=0: lim (X'' + 2 X'/r) = 3 X'' = 6 (X[1] - X[0]) / dr^2
        lap[0] = 6.0 * (X[1] - X[0]) / dr**2
        # Conservative radial Laplacian on interior:
        # (1 / r_i^2 dr) [ r_{i+1/2}^2 (X_{i+1}-X_i)/dr - r_{i-1/2}^2 (X_i-X_{i-1})/dr ]
        dX = (X[1:] - X[:-1]) / dr
        flux = (rm**2)[:, None] * dX
        lap[1:-1] = (flux[1:] - flux[:-1]) / (rs[1:-1, None]**2 * dr)
        a = K1 * lap - 0.5 * gb
        a[-1] = 0.0
        return a

    def energy_parts(X, V):
        EK = float(np.sum(wn_vol * np.sum(V**2, axis=1)))
        dX = (X[1:] - X[:-1]) / dr
        G_mid = K1 * np.sum(dX**2, axis=1)
        EG = float(np.sum(wm_grad * G_mid))
        fb, _ = bulk_f_grad_grid(X, beta)
        EV = float(np.sum(wn_vol * (fb - f_ref)))
        return EK, EG, EV, float(G_mid[-1])

    X = X0.copy(); V = V0.copy(); a = accel(X)
    E_h, K_h, G_h, Gb_h, vmax_h, t_h = [], [], [], [], [], []
    for step in range(n_steps + 1):
        EK, EG, EV, Gb = energy_parts(X, V)
        E_h.append(EK + EG + EV); K_h.append(EK); G_h.append(EG); Gb_h.append(Gb)
        vmax_h.append(float(np.max(np.abs(V)))); t_h.append(step * dt)
        if step == n_steps:
            break
        V += 0.5 * dt * a
        X += dt * V
        X[-1] = X0[-1]
        a = accel(X)
        V += 0.5 * dt * a
    return dict(t=np.array(t_h), E=np.array(E_h), K=np.array(K_h),
                G=np.array(G_h), Gb=np.array(Gb_h), vmax=np.array(vmax_h),
                X_final=X, V_final=V, Rmax=Rmax)


def check_kgamma_toy():
    """
    Test whether a nonzero particle-hole-violating first-order term
      K_Gamma = 2 Gamma Im(phi^* dot{phi}) = 2 Gamma (x y_dot - y x_dot)
    in a 1+1D complex scalar potential V(|phi|^2) (local min at phi=0, deeper min at |phi|=1)
    can produce an E=0 localized solution with phi_dot(t1) = phi_dot(t2) = 0?
    Check using a simple 1+1D symplectic/RK4 integration starting from phi_dot(0)=0
    for a small negative-potential Gaussian bump at E=0, with Gamma = 0 vs 0.05 vs 0.5.
    (Note: in 3He, Gamma / sqrt(|alpha| tau_0) ~ kB Tc / E_F ~ 10^-3!)
    """
    # Potential V(r^2) = r^2 - 3 r^4 + r^6 (false min at r=0 with V=0, true min at r^2 ~ 1.82 with V < 0)
    # Wait: EOM for L = |dot phi|^2 + 2 Gamma (x y_dot - y x_dot) - |d_x phi|^2 - V(|phi|^2):
    #   2 x_ddot + 2 Gamma y_dot = 2 x_xx - V'(r^2) * 2 x => x_ddot = x_xx - Gamma y_dot - x V'(r^2)
    #   2 y_ddot - 2 Gamma x_dot = 2 y_xx - V'(r^2) * 2 y => y_ddot = y_xx + Gamma x_dot - y V'(r^2)
    # Notice Gamma acts as a magnetic field in the (x,y) plane — preserves E = |dot phi|^2 + |d_x phi|^2 + V!
    # Check 0D harmonic oscillator first: x_ddot = -Gamma y_dot - omega^2 x, y_ddot = Gamma x_dot - omega^2 y.
    # For a bump in 1D with E=0, track min_{t>1} max_x |dot phi(x,t)|!
    res = {}
    L = 30.0; N = 151; xs = np.linspace(-L/2, L/2, N); dx = xs[1] - xs[0]
    def Vfun(r2): return r2 - 3.0 * r2**2 + r2**3
    def Vp(r2): return 1.0 - 6.0 * r2 + 3.0 * r2**2
    # Tune amplitude A0 so initial E = 0 with V0 = 0!
    from scipy.optimize import brentq
    def E_of_A(A0):
        x = A0 * np.exp(-(xs / 3.0)**2)
        dx_x = (x[1:] - x[:-1]) / dx
        return float(np.sum(dx_x**2) * dx + np.trapezoid(Vfun(x**2), dx=dx))
    A0 = brentq(E_of_A, 0.5, 1.5)
    for Gamma in [0.0, 0.01, 0.1, 0.5]:
        x = A0 * np.exp(-(xs / 3.0)**2)
        y = np.zeros(N)
        vx = np.zeros(N); vy = np.zeros(N)
        dt = 0.005
        n_steps = 2400  # T = 12.0, same duration as original dt=0.03 * 400
        cos_g = math.cos(Gamma * dt)
        sin_g = math.sin(Gamma * dt)
        def force(xv, yv):
            lx = np.zeros(N); ly = np.zeros(N)
            lx[1:-1] = (xv[:-2] - 2.0 * xv[1:-1] + xv[2:]) / dx**2
            ly[1:-1] = (yv[:-2] - 2.0 * yv[1:-1] + yv[2:]) / dx**2
            vp = Vp(xv**2 + yv**2)
            fx = lx - xv * vp
            fy = ly - yv * vp
            fx[0] = fx[-1] = fy[0] = fy[-1] = 0.0
            return fx, fy
        def energy(xv, yv, vxv, vyv):
            return float(
                np.sum(((xv[1:] - xv[:-1]) / dx)**2 + ((yv[1:] - yv[:-1]) / dx)**2) * dx
                + np.trapezoid(vxv**2 + vyv**2 + Vfun(xv**2 + yv**2), dx=dx)
            )
        # Time-reversible symplectic Boris-Verlet integrator (preserves E cleanly!)
        E0 = energy(x, y, vx, vy)
        max_E_drift = 0.0
        min_vmax = float("inf")
        for step in range(1, n_steps + 1):
            # Drift half-step
            x += 0.5 * dt * vx
            y += 0.5 * dt * vy
            x[0] = x[-1] = y[0] = y[-1] = 0.0
            # Conservative half-kick + exact gyroscopic rotation R(Gamma*dt) + conservative half-kick
            fx, fy = force(x, y)
            vxm = vx + 0.5 * dt * fx
            vym = vy + 0.5 * dt * fy
            vxp = cos_g * vxm - sin_g * vym
            vyp = sin_g * vxm + cos_g * vym
            vx = vxp + 0.5 * dt * fx
            vy = vyp + 0.5 * dt * fy
            vx[0] = vx[-1] = vy[0] = vy[-1] = 0.0
            # Drift half-step
            x += 0.5 * dt * vx
            y += 0.5 * dt * vy
            x[0] = x[-1] = y[0] = y[-1] = 0.0
            if step % 20 == 0:
                max_E_drift = max(max_E_drift, abs(energy(x, y, vx, vy) - E0))
            if step * dt > 0.6:
                vm = float(np.max(np.hypot(vx, vy)))
                if vm < min_vmax:
                    min_vmax = vm
        E_end = energy(x, y, vx, vy)
        max_E_drift = max(max_E_drift, abs(E_end - E0))
        res[str(Gamma)] = {
            "A0": float(A0), "dt": dt, "T": n_steps * dt,
            "E0": E0, "E_end": E_end, "max_E_drift": float(max_E_drift),
            "min_vmax_after_t0.6": min_vmax,
            "max_amp_end": float(np.max(np.hypot(x, y))),
        }
    return res


def run_part_C():
    print("=== PART C: Real-Time 18-Component Symplectic TDGL & Virial Checks ===")
    beta = gl.get_betas(29.3, 0.67)
    xA, xB = orient_A_B(beta, l_parallel_x=True)
    fA, _ = gl.bulk_f_and_grad(xA, beta)
    bi = gl.exact_inert_betas(beta)
    xP = gl.mat_to_vec(np.diag([0.0, 1.0, 1.0]).astype(complex) / math.sqrt(4.0 * bi["planar"]))
    results = {}

    # 1. 1D full K1=K2=K3=1 TDGL: localized E>0 oscillating perturbation around A (finite box Dirichlet)
    L = 30.0; dx = 0.2; N = int(round(L / dx)) + 1
    xs = np.linspace(-0.5 * L, 0.5 * L, N)
    rng = np.random.default_rng(7)
    X0 = xA[None, :] + 0.15 * np.exp(-(xs / 3.0)**2)[:, None] * (xP - xA)[None, :]
    V0 = np.zeros_like(X0)
    r1 = tdgl_1d_run(beta, X0, V0, L=L, dx=dx, dt=0.02, n_steps=1000, f_ref=fA)
    # Find closest-to-turning-point index after step 50
    i2 = 50 + int(np.argmin(r1["vmax"][50:]))
    # Also verify exact discrete virial balance between t=0 and t=T=n*dt (including endpoint term!):
    T_end = r1["t"][-1]
    lhs = 2.0 * float(np.trapezoid(r1["K"] + r1["G"], r1["t"]))
    def endpoint_virial_1d(X, V):
        dX_dx = np.zeros_like(X)
        dX_dx[1:-1] = (X[2:] - X[:-2]) / (2.0 * dx)
        return float(np.trapezoid(2.0 * xs * np.sum(dX_dx * V, axis=1), dx=dx))
    ev_1d = endpoint_virial_1d(r1["X_final"], r1["V_final"])
    rhs = T_end * float(np.mean(r1["E"])) + 0.5 * L * float(np.trapezoid(r1["GL"] + r1["GR"], r1["t"])) - ev_1d
    results["1d_osc_around_A"] = {
        "E0": float(r1["E"][0]), "E_drift_rel": float(np.max(np.abs(r1["E"] - r1["E"][0])) / abs(r1["E"][0])),
        "min_vmax_after_t1": float(r1["vmax"][i2]), "t_at_min_vmax": float(r1["t"][i2]),
        "lhs_2int_K_plus_G": lhs, "rhs_TE_plus_bdry_plus_ep": rhs,
        "bdry_term": 0.5 * L * float(np.trapezoid(r1["GL"] + r1["GR"], r1["t"])),
        "endpoint_term": ev_1d,
        "virial_rel_diff_at_T": float(abs(lhs - rhs) / abs(lhs)),
    }
    print(f"  [1D osc around A] E0={r1['E'][0]:.5f}, drift={results['1d_osc_around_A']['E_drift_rel']:.2e}, "
          f"min_vmax={r1['vmax'][i2]:.4f}, virial_diff={results['1d_osc_around_A']['virial_rel_diff_at_T']:.3e}")

    # 2. 1D full K1=K2=K3=1 TDGL: E=0 B-phase critical-like droplet starting stationary at t=0
    # Tune radius R0 so E=0 exactly (with V0=0) -> test whether it can ever return to V=0!
    from scipy.optimize import brentq
    L2 = 120.0; dx2 = 0.3; N2 = int(round(L2 / dx2)) + 1
    xs2 = np.linspace(-0.5 * L2, 0.5 * L2, N2)
    w_vec = stiffness_vector(1.0, 1.0, 1.0)
    def E_drop_1d(R0):
        s = 0.5 * (np.tanh((xs2 + R0) / 2.0) - np.tanh((xs2 - R0) / 2.0))
        Xd = (1.0 - s[:, None]) * xA[None, :] + s[:, None] * xB[None, :]
        dXd = (Xd[1:] - Xd[:-1]) / dx2
        fb, _ = bulk_f_grad_grid(Xd, beta)
        return float(np.sum((dXd**2) * w_vec[None, :]) * dx2 + np.trapezoid(fb - fA, dx=dx2))
    R0_e0 = brentq(E_drop_1d, 3.0, 50.0)
    s = 0.5 * (np.tanh((xs2 + R0_e0) / 2.0) - np.tanh((xs2 - R0_e0) / 2.0))
    X0_b = (1.0 - s[:, None]) * xA[None, :] + s[:, None] * xB[None, :]
    r2 = tdgl_1d_run(beta, X0_b, np.zeros_like(X0_b), L=L2, dx=dx2, dt=0.025, n_steps=1000, f_ref=fA)
    results["1d_E0_B_droplet"] = {
        "R0_E0": float(R0_e0), "E0": float(r2["E"][0]),
        "E_drift_abs": float(np.max(np.abs(r2["E"] - r2["E"][0]))),
        "vmax_init_after_t1": float(r2["vmax"][40]),
        "min_vmax_after_t1": float(np.min(r2["vmax"][40:])),
        "vmax_end": float(r2["vmax"][-1]),
        "center_dist_to_B_end": float(np.linalg.norm(r2["X_final"][N2 // 2] - xB)),
    }
    print(f"  [1D E=0 B-droplet] R0={R0_e0:.3f}, E0={r2['E'][0]:.2e}, "
          f"drift={results['1d_E0_B_droplet']['E_drift_abs']:.2e}, "
          f"min_vmax={results['1d_E0_B_droplet']['min_vmax_after_t1']:.4f}, vmax_end={r2['vmax'][-1]:.4f}")

    # 3. 1D full K1=K2=K3=1 TDGL: Exact E=0 planar-core seed (testing whether planar traps!)
    def E_planar_1d(R0):
        s = 0.5 * (np.tanh((xs2 + R0) / 2.0) - np.tanh((xs2 - R0) / 2.0))
        Xd = (1.0 - s[:, None]) * xA[None, :] + s[:, None] * xP[None, :]
        dXd = (Xd[1:] - Xd[:-1]) / dx2
        fb, _ = bulk_f_grad_grid(Xd, beta)
        return float(np.sum((dXd**2) * w_vec[None, :]) * dx2 + np.trapezoid(fb - fA, dx=dx2))
    # Note: since f_planar > f_A, E_planar_1d > 0 ALWAYS (strictly positive for every R0 > 0)!
    E_pl_min = float(min(E_planar_1d(r) for r in np.linspace(0.5, 15.0, 30)))
    s_pl = 0.5 * (np.tanh((xs2 + 5.0) / 2.0) - np.tanh((xs2 - 5.0) / 2.0))
    X0_pl = (1.0 - s_pl[:, None]) * xA[None, :] + s_pl[:, None] * xP[None, :]
    r_pl = tdgl_1d_run(beta, X0_pl, np.zeros_like(X0_pl), L=L2, dx=dx2, dt=0.025, n_steps=1000, f_ref=fA)
    results["1d_planar_core_seed"] = {
        "min_E_over_R0": E_pl_min,
        "E0_R5": float(r_pl["E"][0]),
        "min_vmax_after_t1": float(np.min(r_pl["vmax"][40:])),
        "center_dist_to_A_end": float(np.linalg.norm(r_pl["X_final"][N2 // 2] - xA)),
        "center_dist_to_B_end": float(np.linalg.norm(r_pl["X_final"][N2 // 2] - xB)),
        "center_dist_to_P_end": float(np.linalg.norm(r_pl["X_final"][N2 // 2] - xP)),
    }
    print(f"  [1D planar seed] min E(R0)={E_pl_min:.4f} > 0, E0(R=5)={r_pl['E'][0]:.4f}, "
          f"end dist to A={results['1d_planar_core_seed']['center_dist_to_A_end']:.3f}, "
          f"B={results['1d_planar_core_seed']['center_dist_to_B_end']:.3f}, "
          f"P={results['1d_planar_core_seed']['center_dist_to_P_end']:.3f}")

    # 4. 3D radial (K2=K3=0) TDGL: verify d=3 CPS virial identity + E=0 B-bubble expansion
    # Use (22.0 bar, 0.60 Tc) where Rc ~ 19 xi (fits cleanly in Rmax3 = 100 xi!)
    beta3 = gl.get_betas(22.0, 0.60)
    rot_y90 = np.array([[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]])
    xA3, xB3 = orient_A_B(beta3, l_parallel_x=True, b_rot=rot_y90)
    fA3, _ = gl.bulk_f_and_grad(xA3, beta3)
    Rmax3 = 120.0; dr3 = 0.5; N3 = int(round(Rmax3 / dr3)) + 1
    rs3 = np.linspace(0.0, Rmax3, N3)
    def E_bub_3d(R0):
        s = 0.5 * (1.0 - np.tanh((rs3 - R0) / 2.0))
        Xd = (1.0 - s[:, None]) * xA3[None, :] + s[:, None] * xB3[None, :]
        rm = 0.5 * (rs3[:-1] + rs3[1:])
        dXd = (Xd[1:] - Xd[:-1]) / dr3
        EG = float(np.sum(4*math.pi*rm**2*dr3 * np.sum(dXd**2, axis=1)))
        fb, _ = bulk_f_grad_grid(Xd, beta3)
        EV = float(np.trapezoid(4*math.pi*rs3**2 * (fb - fA3), dx=dr3))
        return EG + EV
    R0_3d = brentq(E_bub_3d, 10.0, 105.0)
    s3 = 0.5 * (1.0 - np.tanh((rs3 - R0_3d) / 2.0))
    X0_3d = (1.0 - s3[:, None]) * xA3[None, :] + s3[:, None] * xB3[None, :]
    r3 = tdgl_3d_radial_run(beta3, X0_3d, np.zeros_like(X0_3d), dr=dr3, dt=0.03, n_steps=800, f_ref=fA3)
    # Also run a small localized E>0 mode in 3D to check exact d=3 virial balance 2 int (3K+G) = 3 E T
    # Check exact virial residual including [int r V_dot]:
    lhs3 = 2.0 * float(np.trapezoid(3.0 * r3["K"] + r3["G"], r3["t"]))
    # At t_end, compute exact endpoint virial term [ int d^3x (2 r d_r X . X_dot) ]_0^T!
    def endpoint_virial_3d(X, V):
        dX_dr = np.zeros_like(X)
        dX_dr[1:-1] = (X[2:] - X[:-2]) / (2.0 * dr3)
        return float(np.trapezoid(4*math.pi*rs3**2 * (2.0 * rs3 * np.sum(dX_dr * V, axis=1)), dx=dr3))
    # Recall: d_t (2 r d_r X . X_dot) + d_i (r_j T^i_j) = T^i_i => int_0^T T^i_i = bdry - [int 2 r d_r X . X_dot]_0^T
    # Subtract from 3 E T: 2 int (3K + G) = 3 E T - bdry_T + [int 2 r d_r X . X_dot]_0^T
    ev_T = endpoint_virial_3d(r3["X_final"], r3["V_final"])
    bdry3 = -4.0 * math.pi * Rmax3**3 * float(np.trapezoid(r3["Gb"], r3["t"]))  # n_i x^j T^i_j = -Rmax * G
    rhs3 = 3.0 * float(np.mean(r3["E"])) * r3["t"][-1] - bdry3 - ev_T
    E_wall_3d = float(r3["G"][0])
    results["3d_E0_B_bubble"] = {
        "R0_E0": float(R0_3d), "E0": float(r3["E"][0]),
        "E_wall_initial": E_wall_3d,
        "E_drift_abs": float(np.max(np.abs(r3["E"] - r3["E"][0]))),
        "E_drift_rel_to_wall": float(np.max(np.abs(r3["E"] - r3["E"][0])) / E_wall_3d),
        "min_vmax_after_t1": float(np.min(r3["vmax"][50:])),
        "vmax_end": float(r3["vmax"][-1]),
        "lhs_2int_3K_plus_G": lhs3, "rhs_exact_with_endpoint": rhs3,
        "virial_rel_err": float(abs(lhs3 - rhs3) / max(abs(lhs3), 1e-12)),
    }
    print(f"  [3D E=0 B-bubble] R0={R0_3d:.3f}, E0={r3['E'][0]:.2e}, drift={results['3d_E0_B_bubble']['E_drift_abs']:.2e}, "
          f"min_vmax={results['3d_E0_B_bubble']['min_vmax_after_t1']:.4f}, virial_err={results['3d_E0_B_bubble']['virial_rel_err']:.3e}")

    # 4b. Short-time T=8.0 3D radial virial O(dr^2) refinement check (dr=0.50 -> dr=0.25)
    ref_rows = []
    for dr_r, dt_r, nsteps_r in [(0.50, 0.02, 400), (0.25, 0.01, 800)]:
        Nr = int(round(Rmax3 / dr_r)) + 1
        rs_r = np.linspace(0.0, Rmax3, Nr)
        def _E_bub_r(R0):
            sr = 0.5 * (1.0 - np.tanh((rs_r - R0) / 2.0))
            Xd = (1.0 - sr[:, None]) * xA3[None, :] + sr[:, None] * xB3[None, :]
            rm = 0.5 * (rs_r[:-1] + rs_r[1:])
            dXd = (Xd[1:] - Xd[:-1]) / dr_r
            EG = float(np.sum(4.0 * math.pi * rm**2 * dr_r * np.sum(dXd**2, axis=1)))
            fb, _ = bulk_f_grad_grid(Xd, beta3)
            EV = float(np.trapezoid(4.0 * math.pi * rs_r**2 * (fb - fA3), dx=dr_r))
            return EG + EV
        R0_r = brentq(_E_bub_r, 10.0, 105.0)
        sr0 = 0.5 * (1.0 - np.tanh((rs_r - R0_r) / 2.0))
        X0_r = (1.0 - sr0[:, None]) * xA3[None, :] + sr0[:, None] * xB3[None, :]
        rr = tdgl_3d_radial_run(beta3, X0_r, np.zeros_like(X0_r), dr=dr_r, dt=dt_r, n_steps=nsteps_r, f_ref=fA3)
        lhs_r = 2.0 * float(np.trapezoid(3.0 * rr["K"] + rr["G"], rr["t"]))
        dX_r = np.zeros_like(rr["X_final"])
        dX_r[1:-1] = (rr["X_final"][2:] - rr["X_final"][:-2]) / (2.0 * dr_r)
        ev_r = float(np.trapezoid(4.0 * math.pi * rs_r**2 * (2.0 * rs_r * np.sum(dX_r * rr["V_final"], axis=1)), dx=dr_r))
        bdry_r = -4.0 * math.pi * Rmax3**3 * float(np.trapezoid(rr["Gb"], rr["t"]))
        rhs_r = 3.0 * float(np.mean(rr["E"])) * rr["t"][-1] - bdry_r - ev_r
        verr_r = float(abs(lhs_r - rhs_r) / max(abs(lhs_r), 1e-12))
        ref_rows.append({"T": 8.0, "dr": dr_r, "dt": dt_r, "R0_E0": float(R0_r), "virial_rel_err": verr_r})
    results["3d_virial_refinement_T8"] = {
        "runs": ref_rows,
        "convergence_ratio": float(ref_rows[0]["virial_rel_err"] / ref_rows[1]["virial_rel_err"]),
    }
    print(f"  [3D virial T=8 refinement] dr=0.50: {ref_rows[0]['virial_rel_err']:.3e}, "
          f"dr=0.25: {ref_rows[1]['virial_rel_err']:.3e} (ratio={results['3d_virial_refinement_T8']['convergence_ratio']:.2f}x)")

    # 5. Toy complex scalar check of K_Gamma != 0
    kg = check_kgamma_toy()
    results["kgamma_toy_check"] = kg
    print(f"  [K_Gamma toy] min_vmax at Gamma={[(k, round(v['min_vmax_after_t0.6'],4)) for k,v in kg.items()]}")

    return results


def main():
    t0 = time.time()
    # Quick gradient sanity check
    rng = np.random.default_rng(0)
    bulk_f_grad_hess_vec(rng.normal(size=(5, 18)) * 0.4, gl.get_betas(29.3, 0.67))
    partA = run_part_A()
    partB = run_part_B()
    partC = run_part_C()
    out = {"part_A": partA, "part_B": partB, "part_C": partC, "runtime_s": round(time.time() - t0, 2)}
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "gl_wall_bounce_tdgl_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[done] saved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
