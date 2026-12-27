#!/usr/bin/env python3
"""
Generate dense, l_max=8 converged 2-body coupled-channel scattering table a_s(xi)
for xi in [0.0, 5.2] deg (step 0.05 deg) for BOTH full anisotropic V_sr (2507.15208/2607.06130)
and isotropic C6/r^6 (2606.30589), plus convergence verification table in l_max and radial grid.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
import json
import numpy as np
from scipy.special import sph_harm_y, spherical_jn, spherical_yn

L_U = 3200.0
C3_TILDE = np.sqrt(3.0) * 53100.0 / L_U
A20 = (1400.0 / 3200.0)**4
A40 = (750.0 / 3200.0)**4
A22 = (2000.0 / 3200.0)**4
A42 = (1300.0 / 3200.0)**4
A44 = (1900.0 / 3200.0)**4

def build_angular_matrices(l_max):
    channels = [(l, m) for l in range(0, l_max + 1, 2) for m in range(0, l + 1, 2)]
    nch = len(channels)
    nt = 2 * l_max + 10
    np_phi = 2 * l_max + 10
    xs, wt = np.polynomial.legendre.leggauss(nt)
    thetas = np.arccos(xs)
    phis = np.linspace(0, 2 * np.pi, np_phi, endpoint=False)
    wp = 2 * np.pi / np_phi
    T, P = np.meshgrid(thetas, phis, indexing='ij')
    B = np.zeros((nch, nt, np_phi))
    for idx, (l, m) in enumerate(channels):
        B[idx] = np.real(sph_harm_y(l, 0, T, P)) if m == 0 else np.sqrt(2.0) * np.real(sph_harm_y(l, m, T, P))
    W = wt[:, None] * wp
    ct, st2, c2p, c4p = np.cos(T), np.sin(T)**2, np.cos(2 * P), np.cos(4 * P)
    def mat(f): return np.einsum('ijp,jp,kjp,jp->ik', B, f, B, W)
    return {
        'channels': channels,
        'l_arr': np.array([c[0] for c in channels], dtype=float),
        'dd': mat(st2 * c2p), '20': mat(3*ct**2 - 1),
        '40': mat(35*ct**4 - 30*ct**2 + 3), '22': mat(st2 * c2p),
        '42': mat(st2 * (7*ct**2 - 1) * c2p), '44': mat((st2**2) * c4p),
    }

def johnson_seg(Y, ra, rb, n_even, U_func):
    nch = Y.shape[0]
    I = np.eye(nch)
    h = (rb - ra) / n_even
    Y = Y + (h / 3.0) * U_func(ra)
    for j in range(1, n_even + 1):
        r = ra + j * h
        Y = np.linalg.solve(I + h * Y, Y)
        Uj = U_func(r)
        if j % 2 == 1:
            Y = Y + (4.0 * h / 3.0) * np.linalg.solve(I - (h**2 / 6.0) * Uj, Uj)
        elif j < n_even:
            Y = Y + (2.0 * h / 3.0) * Uj
        else:
            Y = Y + (h / 3.0) * Uj
    return Y

def compute_as(xi_deg, M, full_aniso=True, k=1e-4, r_min=0.14, r_max=250.0, scale=1.0):
    s2x = np.sin(2.0 * np.radians(xi_deg))
    nch = len(M['channels'])
    l_arr = M['l_arr']
    I = np.eye(nch)
    M_c3 = C3_TILDE * s2x * M['dd']
    if full_aniso:
        M_c6 = I - A20*M['20'] - A40*M['40'] - A22*s2x*M['22'] - A42*s2x*M['42'] - A44*(s2x**2)*M['44']
    else:
        M_c6 = I.copy()
    M_cent = np.diag(l_arr * (l_arr + 1.0))
    k2I = (k**2) * I
    def U_func(r):
        ir2 = 1.0 / (r * r); ir3 = ir2 / r; ir6 = ir3 * ir3
        return M_c6 * ir6 + M_c3 * ir3 + M_cent * ir2 - k2I
    Y = 1e12 * I
    for ra, rb, ns in [(r_min, 1.5, int(240*scale)*2), (1.5, 10.0, int(240*scale)*2),
                       (10.0, 60.0, int(200*scale)*2), (60.0, r_max, int(160*scale)*2)]:
        Y = johnson_seg(Y, ra, rb, ns, U_func)
    x = k * r_max
    ls = l_arr.astype(int)
    jl, jlp = spherical_jn(ls, x), spherical_jn(ls, x, derivative=True)
    yl, ylp = spherical_yn(ls, x), spherical_yn(ls, x, derivative=True)
    J, Jp = np.diag(x*jl), np.diag(k*(jl + x*jlp))
    N, Np = np.diag(-x*yl), np.diag(-k*(yl + x*ylp))
    K = np.linalg.solve(Y @ N - Np, Jp - Y @ J)
    return float(-K[0, 0] / k * L_U)

M8 = build_angular_matrices(8)
xis = np.round(np.arange(0.0, 5.25, 0.05), 4)
rows = []
for xi in xis:
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi))
    as_a = compute_as(xi, M8, full_aniso=True)
    as_i = compute_as(xi, M8, full_aniso=False)
    rows.append({"xi_deg": float(xi), "ad2_a0": float(ad2), "as_aniso_a0": as_a, "as_iso_a0": as_i})

# Convergence check at xi = 4.0 and 4.5 deg
conv = {}
for xi in [4.0, 4.5]:
    conv[str(xi)] = {}
    for lmax in [2, 4, 6, 8, 10, 12]:
        Ml = build_angular_matrices(lmax)
        conv[str(xi)][f"lmax_{lmax}"] = compute_as(xi, Ml, full_aniso=True)
    conv[str(xi)]["scale_2x_rmax400"] = compute_as(xi, M8, full_aniso=True, r_min=0.10, r_max=400.0, scale=2.0)

with open("./nacs_scattering_dense.json", "w") as f:
    json.dump({"table": rows, "convergence": conv}, f, indent=2)
print(f"Generated {len(rows)} dense scattering points. Zero crossing of as_aniso:")
for i in range(len(rows)-1):
    if rows[i]["as_aniso_a0"] > 0 and rows[i+1]["as_aniso_a0"] <= 0:
        x0, a0 = rows[i]["xi_deg"], rows[i]["as_aniso_a0"]
        x1, a1 = rows[i+1]["xi_deg"], rows[i+1]["as_aniso_a0"]
        xz = x0 + (x1 - x0) * a0 / (a0 - a1)
        print(f"  as_aniso = 0 at xi = {xz:.4f} deg")
print("Convergence at xi=4.5 deg:", json.dumps(conv["4.5"], indent=2))
