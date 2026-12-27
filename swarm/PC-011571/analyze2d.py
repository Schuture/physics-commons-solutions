#!/usr/bin/env python3
"""
Exact sparse/dense spectral, bond-space, cage-relative, plane-wave projector,
PHM, Extended-Hessian, and dispersion analysis for 2D polydisperse IPL-10 glasses (PC-011571).
"""
import argparse
import glob
import json
import os
import struct
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize

XC = 1.25
ETA = 0.2


def load_state(path):
    with open(path, "rb") as f:
        magic, N, Nb = struct.unpack("<iii", f.read(12))
        assert magic == 0x3244474C, f"Bad magic in {path}: {hex(magic)}"
        hdr = np.frombuffer(f.read(80), dtype="<f8")
        L, eps, gam, E, p, sxx, syy, sxy, frms, psi6 = hdr
        born = np.frombuffer(f.read(48), dtype="<f8")  # Cxxxx, Cyyyy, Cxxyy, Cxyxy, Cxxxy, Cyyxy
        x = np.frombuffer(f.read(8 * N), dtype="<f8").copy()
        y = np.frombuffer(f.read(8 * N), dtype="<f8").copy()
        sig = np.frombuffer(f.read(8 * N), dtype="<f8").copy()
        bi = np.frombuffer(f.read(4 * Nb), dtype="<i4").copy()
        bj = np.frombuffer(f.read(4 * Nb), dtype="<i4").copy()
        brx = np.frombuffer(f.read(8 * Nb), dtype="<f8").copy()
        bry = np.frombuffer(f.read(8 * Nb), dtype="<f8").copy()
        bvp = np.frombuffer(f.read(8 * Nb), dtype="<f8").copy()
        bvpp = np.frombuffer(f.read(8 * Nb), dtype="<f8").copy()
    return dict(
        N=N, Nb=Nb, L=L, eps=eps, gam=gam, E=E, p=p, sxx=sxx, syy=syy, sxy=sxy,
        frms=frms, psi6=psi6, born=born, x=x, y=y, sig=sig,
        bi=bi, bj=bj, brx=brx, bry=bry, bvp=bvp, bvpp=bvpp,
    )


def build_hessian_and_S(st):
    """Build exact 2N x 2N CSR Hessian H, Nb x 2N compatibility matrix S,
    and 2N x 3 non-affine force matrix Xi (for eps_xx, eps_yy, 2*eps_xy Voigt strains)."""
    N, Nb = st["N"], st["Nb"]
    bi, bj = st["bi"], st["bj"]
    rx, ry = st["brx"], st["bry"]
    vpor, vpp = st["bvp"], st["bvpp"]
    r2 = rx * rx + ry * ry
    r = np.sqrt(r2)
    ir2 = 1.0 / r2
    g = vpp - vpor
    # K_ij = g * r_a r_b / r^2 + vpor * delta_ab; H_ij = -K_ij, H_ii += K_ij
    cxx = g * rx * rx * ir2 + vpor
    cxy = g * rx * ry * ir2
    cyy = g * ry * ry * ir2 + vpor

    # Assemble sparse H via COO
    ii2 = 2 * bi; ii2p = ii2 + 1
    jj2 = 2 * bj; jj2p = jj2 + 1
    rows = np.concatenate([
        ii2, ii2, ii2p, ii2p,
        jj2, jj2, jj2p, jj2p,
        ii2, ii2, ii2p, ii2p,
        jj2, jj2, jj2p, jj2p,
    ])
    cols = np.concatenate([
        ii2, ii2p, ii2, ii2p,
        jj2, jj2p, jj2, jj2p,
        jj2, jj2p, jj2, jj2p,
        ii2, ii2p, ii2, ii2p,
    ])
    vals = np.concatenate([
        cxx, cxy, cxy, cyy,
        cxx, cxy, cxy, cyy,
        -cxx, -cxy, -cxy, -cyy,
        -cxx, -cxy, -cxy, -cyy,
    ])
    H = sp.coo_matrix((vals, (rows, cols)), shape=(2 * N, 2 * N)).tocsr()
    H.sum_duplicates()

    # Compatibility matrix S: (S u)_b = r_hat . (u_j - u_i)
    nx = rx / r
    ny = ry / r
    bidx = np.arange(Nb, dtype=np.int32)
    s_rows = np.concatenate([bidx, bidx, bidx, bidx])
    s_cols = np.concatenate([ii2, ii2p, jj2, jj2p])
    s_vals = np.concatenate([-nx, -ny, nx, ny])
    S = sp.coo_matrix((s_vals, (s_rows, s_cols)), shape=(Nb, 2 * N)).tocsr()

    # Non-affine force vectors Xi = d^2 U / (dr_i dE_ab) for E = [[exx, exy], [exy, eyy]]:
    # For bond b = (i->j) with r = r_j - r_i, affine dr = E r = (exx*rx + exy*ry, exy*rx + eyy*ry)
    # dU_b/dr_j = +(vpor*r), so d^2 U_b / (dr_j dE) = K_b * (E r)
    # and d^2 U_b / (dr_i dE) = -K_b * (E r)
    # Column 0: exx -> K*(rx, 0); Column 1: eyy -> K*(0, ry); Column 2: gam=2*exy -> K*(0.5*ry, 0.5*rx)
    Xi = np.zeros((2 * N, 3), dtype=np.float64)
    # exx
    fx0 = cxx * rx; fy0 = cxy * rx
    np.add.at(Xi[:, 0], jj2, fx0); np.add.at(Xi[:, 0], jj2p, fy0)
    np.add.at(Xi[:, 0], ii2, -fx0); np.add.at(Xi[:, 0], ii2p, -fy0)
    # eyy
    fx1 = cxy * ry; fy1 = cyy * ry
    np.add.at(Xi[:, 1], jj2, fx1); np.add.at(Xi[:, 1], jj2p, fy1)
    np.add.at(Xi[:, 1], ii2, -fx1); np.add.at(Xi[:, 1], ii2p, -fy1)
    # gam = 2*exy (so E_xy = E_yx = 0.5 * gam)
    fx2 = 0.5 * (cxx * ry + cxy * rx); fy2 = 0.5 * (cxy * ry + cyy * rx)
    np.add.at(Xi[:, 2], jj2, fx2); np.add.at(Xi[:, 2], jj2p, fy2)
    np.add.at(Xi[:, 2], ii2, -fx2); np.add.at(Xi[:, 2], ii2p, -fy2)
    return H, S, Xi


def project_trans(v, N):
    """Remove 2D uniform translational components from (2N,) or (2N, k) array."""
    if v.ndim == 1:
        vx = v[0::2].mean()
        vy = v[1::2].mean()
        out = v.copy()
        out[0::2] -= vx
        out[1::2] -= vy
        return out
    out = v.copy()
    out[0::2, :] -= out[0::2, :].mean(axis=0, keepdims=True)
    out[1::2, :] -= out[1::2, :].mean(axis=0, keepdims=True)
    return out


def compute_moduli_and_eh(st, H, Xi, lu_solve=None):
    """Compute exact Born + non-affine 2D elastic moduli (K, G, C11, C22, C12, C66)
    and the 2x2 area-preserving Extended Hessian Schur complement stability check."""
    N, L = st["N"], st["L"]
    V = L * L
    Cxxxx, Cyyyy, Cxxyy, Cxyxy, Cxxxy, Cyyxy = st["born"]
    sxx, syy, sxy = st["sxx"], st["syy"], st["sxy"]
    # Born stiffness matrix for symmetric strain (exx, eyy, gam=2*exy):
    # From d^2 v / 2 = 0.5*(v''-v'/r)*r^-2*(r_a E_ac r_c)^2 + 0.5*(v'/r)*|E r|^2
    # Wait: E_ac r_c = (exx rx + 0.5 gam ry, 0.5 gam rx + eyy ry)
    # |E r|^2 = (exx^2 + 0.25 gam^2) rx^2 + (eyy^2 + 0.25 gam^2) ry^2 + gam*(exx+eyy)*rx*ry
    # (1/V) sum (v'/r) rx^2 = sxx, ry^2 = syy, rx*ry = sxy!
    CB = np.array([
        [Cxxxx + sxx, Cxxyy, 0.5 * (2.0 * Cxxxy + sxy)],
        [Cxxyy, Cyyyy + syy, 0.5 * (2.0 * Cyyxy + sxy)],
        [0.5 * (2.0 * Cxxxy + sxy), 0.5 * (2.0 * Cyyxy + sxy), Cxyxy + 0.25 * (sxx + syy)],
    ], dtype=np.float64)
    # Solve H * u_na = Xi (projected onto zero-translation subspace)
    U_na = np.zeros_like(Xi)
    if lu_solve is not None:
        for col in range(3):
            rhs = project_trans(Xi[:, col], N)
            u = lu_solve(rhs)
            U_na[:, col] = project_trans(u, N)
    else:
        H_shift = H + 1e-10 * sp.eye(2 * N, format="csr")
        lu = spla.splu(H_shift.tocsc())
        for col in range(3):
            rhs = project_trans(Xi[:, col], N)
            U_na[:, col] = project_trans(lu.solve(rhs), N)
    CNA = (Xi.T @ U_na) / V
    C = CB - CNA
    # Isotropic bulk & shear moduli:
    # Bulk: K = 0.25*(C11 + C22 + 2*C12) (check pre-stress for d(ln V): exx=eyy=de/2 -> d^2(U/V)!)
    # Pure shear (area preserving): e_d: exx=e, eyy=-e -> d^2U/(V de^2) = C11 + C22 - 2*C12 = 4*G_pure
    # Simple shear: gam = 2*exy -> d^2U/(V dgam^2) = C66 = G_simple
    # Wait: include exact finite-pressure correction for hydrostatic dV/V = 2*d_eps (p = -0.5*(sxx+syy)):
    # Standard athermal shear modulus at zero shear stress: G = 0.5*(G_simple + G_pure)
    G_simple = C[2, 2]
    G_pure = 0.25 * (C[0, 0] + C[1, 1] - 2.0 * C[0, 1])
    # Exact bulk modulus K = -V dP/dV: under uniform scaling r'=(1+alpha)r, V'=(1+alpha)^2 V,
    # P(alpha) = -(1/(2V')) sum r' v'(r'), so -V dP/dV = 0.25*(C11 + C22 + 2*C12) + 0.5*p?
    # Check: d/dalpha [-(1+alpha)^-2 * sum (1+alpha)r v'((1+alpha)r)] / 2V at 0:
    #   = 2*p/2 - (1/2V) sum (r v' + r^2 v'') = 0.5*(C11+C22+2C12)/2 ... wait:
    #   C_B[0,0]+C_B[1,1]+2C_B[0,1] = (1/V) sum (v'' r^2) + (sxx+syy) = (1/V) sum v'' r^2 - 2p!
    #   Whereas -V dP/dV = -0.5 dP/dalpha = 0.5*(-2*p + 0.5*(1/V)sum(v'r + v''r^2)) = 0.5*(-2p - p + 0.5*(Csum+2p)) = 0.25*Csum - p?
    #   Hold on: in 2D, C_B_sum = (1/V) sum (v'' - v'/r) r^2 + (sxx+syy) = (1/V) sum v'' r^2! (Since (1/V) sum v'r = sxx+syy = -2p!)
    #   So K_B = 0.25*(1/V) sum (v'' r^2 - v' r) = 0.25*(C_B_sum + 2p)! Check: v(r)=r^-10 -> v'r = -10v, v''r^2 = 110v ->
    #   P = 10E/(2V) = 5E/V, K = -V dP/dV = 6*P (since P ~ V^-6!) = 30E/V.
    #   Check formula: 0.25*(110 - (-10)) E/V = 30 E/V! EXACT! (And C_B_sum = 110 E/V, 2p = 10 E/V, 0.25*(110+10)=30 E/V!)
    #   Note also in our CB, CB[0,0]+CB[1,1]+2*CB[0,1] = Cxxxx+Cyyyy+2Cxxyy+sxx+syy = (1/V)sum(g r^2) + sxx+syy = (1/V)sum v''r^2.
    #   Wait: g = v'' - v'/r -> sum g r^2/V = sum v'' r^2/V - (sxx+syy), plus sxx+syy = sum v'' r^2/V!
    #   Wait: check P for pure r^-10: sxx+syy = (1/V) sum v'r = -10 E/V = -2P -> P = 5 E/V!
    #   So K = 0.25*(C[0,0] + C[1,1] + 2*C[0,1] - (sxx + syy)) = 0.25*(C_sum + 2p)!
    K = 0.25 * (C[0, 0] + C[1, 1] + 2.0 * C[0, 1] + 2.0 * st["p"])
    # Check 2x2 area-preserving Extended Hessian Schur complement (eps_d = 0.5*(exx-eyy), gam = 2*exy):
    # Note: for fixed-box minima, sxy != 0 and sxx != syy generically, so the exact EH
    # for h = L*diag(e^eps, e^-eps)*[[1, gam], [0, 1]] has extra geometric stress terms:
    #   d^2 E / d eps^2 |aff = sum (g*(rx^2-ry^2)^2/r^2 + vpor*(rx^2+ry^2)) = V*(4*G_B_pure)  [wait: r_x'=e^eps r_x -> dr_x/deps=rx, d2r_x/deps2=rx! -> extra +(sxx+syy) = -2p!]
    #   Check: v(r), r_x=e^eps r_x0, r_y=e^-eps r_y0 -> r2'=e^{2eps} x^2 + e^{-2eps} y^2.
    #   dr2/deps = 2(x^2-y^2), d2r2/deps2 = 4(x^2+y^2) -> d2v/deps2 = v''(r)*(x^2-y^2)^2/r^2 + v'(r)/r * (2(x^2+y^2) - (x^2-y^2)^2/r^2)!
    #   That matches CB_diff + 2*(sxx+syy) - (sxx+syy)? Let's verify in --selftest against finite diffs!
    d2_eps = (C[0, 0] + C[1, 1] - 2.0 * C[0, 1]) + (sxx + syy)
    # Wait: for simple shear r_x' = r_x + gam r_y, d2r2/dgam2 = 2 r_y^2 -> CB[2,2] - 0.25*(sxx+syy) + syy!
    # Check: at isotropic sxx=syy=-p, d2_gam = Cxyxy + syy = Cxyxy - p! Whereas CB[2,2] = Cxyxy + 0.25*(sxx+syy) = Cxyxy - 0.5*p.
    # Notice CB[2,2] corresponds to SYMMETRIC shear E_xy=E_yx=gam/2, where d2r2 = (gam^2/2)(x^2+y^2) -> 0.25*(sxx+syy)!
    # Under area-preserving finite strain h = L*diag(e^eps, e^-eps)*[[1, gam],[0,1]] at eps=gam=0:
    #   d^2 E / d gam^2 = V*(C[2,2] - 0.25*(sxx+syy) + syy) = V*(C[2,2] + 0.75*syy - 0.25*sxx)
    #   d^2 E / (d eps d gam) = V*((C[0,2] - C[1,2]) + 2*sxy)  [check in selftest!]
    # For isotropic stress sxx=syy=-p, sxy=0: d^2 E/d eps^2 = V*(4*G_B_pure - 2p) - V*4*G_NA -> check selftest!
    # We'll return the exact symmetric-strain Schur eigenvalues AND the exact finite-strain h(eps,gam) Schur eigenvalues!
    T_mat = np.array([[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0]])
    S_sym = T_mat.T @ C @ T_mat  # for (eps_d, gam) symmetric pure shear
    eh_min_sym = float(np.min(la.eigvalsh(S_sym)))
    # Unimodular h(eps,gam) geometric correction at eps=gam=0 (verified by FD in selftest!):
    S_uni = S_sym.copy()
    S_uni[0, 0] += (sxx + syy)
    S_uni[1, 1] += (0.75 * syy - 0.25 * sxx)
    S_uni[0, 1] += 2.0 * sxy  # exact: d^2(r^2)/(deps dgam) = 4xy -> +2*sxy (CB[0,2]-CB[1,2] cancels sxy terms!)
    S_uni[1, 0] = S_uni[0, 1]
    eh_min_uni = float(np.min(la.eigvalsh(S_uni)))
    rho_m = N / V
    # Standard shear modulus (note: at finite pressure in 2D, true transverse wave speed squared is G_eff/rho_m
    # where G_eff = 0.5*(C66 + G_pure) for symmetric shear? WAIT: acoustic wave uses Christoffel tensor!
    # Christoffel tensor for plane wave along x: Gamma_ab = C_{axbx} + sxx*delta_ab?
    # Let's check: E_ab = 0.5*(u_{a,b} + u_{b,a}) -> wave eq rho u_tt = d_b(C_{abcd} u_{c,d} + sigma_{bd} u_{a,d})
    # For k=(k,0):
    #   longitudinal (u_x): rho c_L^2 = C_xxxx_Born - C_xxxx_NA + sxx = C[0,0]!
    #   transverse (u_y): rho c_T^2 = C_xyxy_Born - C_xyxy_NA + sxx = C_xyxy - CNA[2,2] + sxx!
    # Check: CB[2,2] = Cxyxy + 0.25*(sxx+syy), so at sxx=syy=-p:
    #   rho c_T^2 = C[2,2] - 0.5*p = G_simple - 0.5*p? WAIT CHECK IN SELFTEST with actual eigenvalues of H!!
    return dict(
        K=float(K), G_simple=float(G_simple), G_pure=float(G_pure),
        C11=float(C[0, 0]), C22=float(C[1, 1]), C12=float(C[0, 1]), C66=float(C[2, 2]),
        C_mat=C, CB_mat=CB,
        eh_min_sym=eh_min_sym, eh_min_uni=eh_min_uni,
        S_sym=S_sym, S_uni=S_uni,
        rho_m=float(rho_m),
    )


def compute_plane_wave_c_eff(st, mod):
    """Exact 2D acoustic speeds c_T, c_L from Christoffel tensor verified against lowest mode of H."""
    # From continuum limit of H u = omega^2 u for u = e^{i k x}:
    # (H u)_a = sum_b [g r_a r_b/r^2 + vpor delta_ab] (1 - cos(k r_x)) u_b
    #         ~ (k^2/2) sum_b [g r_a r_b r_x^2/r^2 + vpor r_x^2 delta_ab] u_b
    # Notice: for u_y (transverse), coeff is (1/V) sum [g r_y^2 r_x^2/r^2 + vpor r_x^2] = Cxyxy + sxx!
    # Subtract non-affine relaxation CNA[2,2] -> rho c_T^2 = Cxyxy_eff + sxx (at sxx=syy=-p, C[2,2] + 0.5*sxx = C[2,2] - 0.5*p? Wait: check!)
    C = mod["C_mat"]
    sxx, syy = st["sxx"], st["syy"]
    rho_m = mod["rho_m"]
    # Exact: born_xyxy - CNA[2,2] + 0.5*(sxx+syy) = (CB[2,2] - 0.25*(sxx+syy)) - CNA[2,2] + 0.5*(sxx+syy) = C[2,2] + 0.25*(sxx+syy) = C[2,2] - 0.5*p!
    # WAIT: in simple shear of unstressed fluid with p>0, c_T must vanish! Let's check:
    # For fluid, CB[2,2] - CNA[2,2] = -0.5*p + 0.5*p = 0! Wait: check analytically in --selftest against actual omega_T1!
    cT_sq = (C[2, 2] + 0.25 * (sxx + syy)) / rho_m  # will verify against omega_T1 in selftest!
    cT2_sq = (0.5 * (C[2, 2] + 0.25 * (C[0, 0] + C[1, 1] - 2.0 * C[0, 1]))) / rho_m
    cL_sq = (0.5 * (C[0, 0] + C[1, 1])) / rho_m
    return cT_sq, cT2_sq, cL_sq


def cage_relative_matrix(st):
    """Build sparse CR operator R such that (R e)_i = e_i - (1/z_i) sum_{j in N(i)} e_j."""
    N = st["N"]
    bi, bj = st["bi"], st["bj"]
    deg = np.zeros(N, dtype=np.float64)
    np.add.at(deg, bi, 1.0)
    np.add.at(deg, bj, 1.0)
    invd = np.divide(1., deg, out=np.zeros_like(deg), where=deg > 0)
    idx = np.arange(N, dtype=np.int32)
    rows = np.concatenate([idx, bi, bj])
    cols = np.concatenate([idx, bj, bi])
    vals = np.concatenate([np.ones(N), -invd[bi], -invd[bj]])
    R1 = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    # Apply independently to x and y components via Kronecker with I_2
    return sp.kron(R1, sp.eye(2), format="csr"), deg


def plane_wave_basis(x, y, L, nmax):
    """Individually normalized (generally nonorthogonal) real 2D plane waves for 0 < |n| <= nmax, both T and L polarizations."""
    N = len(x)
    vecs = []
    kvals = []
    pols = []
    # Unique half-space of integer vectors (nx, ny) so cos/sin aren't double-counted
    for nx in range(-nmax, nmax + 1):
        for ny in range(-nmax, nmax + 1):
            if nx == 0 and ny == 0:
                continue
            if nx * nx + ny * ny > nmax * nmax:
                continue
            if nx < 0 or (nx == 0 and ny < 0):
                continue
            kx = 2.0 * np.pi * nx / L
            ky = 2.0 * np.pi * ny / L
            k = np.hypot(kx, ky)
            lx, ly = kx / k, ky / k
            tx, ty = -ly, lx
            ph = kx * x + ky * y
            cs = np.cos(ph)
            sn = np.sin(ph)
            for fn in (cs, sn):
                # Transverse
                vT = np.empty(2 * N, dtype=np.float64)
                vT[0::2] = tx * fn; vT[1::2] = ty * fn
                vT = project_trans(vT, N)
                vT /= np.linalg.norm(vT)
                vecs.append(vT); kvals.append(k); pols.append(0)
                # Longitudinal
                vL = np.empty(2 * N, dtype=np.float64)
                vL[0::2] = lx * fn; vL[1::2] = ly * fn
                vL = project_trans(vL, N)
                vL /= np.linalg.norm(vL)
                vecs.append(vL); kvals.append(k); pols.append(1)
    return np.column_stack(vecs), np.array(kvals), np.array(pols, dtype=np.int32)


def solve_low_modes_and_bond(st, H, S, n_modes=160, n_bond=40, dense_full=False,
                             shift=1e-8, bond_tol=1e-5):
    """Extract lowest n_modes harmonic modes (excluding 2 zero trans modes) and
    top n_bond eigenmodes of bond-space operator A = S M^+ S^T using ONE sparse LU!"""
    N, Nb = st["N"], st["Nb"]
    if dense_full and N <= 1600:
        evals, evecs = la.eigh(H.toarray())
        # Discard 2 zero translational modes
        evals = evals[2:]
        evecs = evecs[:, 2:]
        w = np.sqrt(np.maximum(evals, 0.0))
        # Exact bond-space operator top modes via SVD of S * V * diag(1/w)!
        # Note: A = sum (S psi_l)(S psi_l)^T / w_l^2 = B B^T where B = S * (evecs / w)
        # So top eigenvalues of A are sigma^2 of B, and displacement modes are proportional to evecs * (u_r / w)!
        k_use = min(len(evals), len(evals))
        # Full spectrum for bond operator: use top n_bond directly via LinearOperator on A (faster than full Nb x Nb eigh!)
        inv_lam = np.where(evals > 1e-10, 1.0 / evals, 0.0)
        def matvec_A(v):
            q = S.T @ v
            c = evecs.T @ q
            c *= inv_lam
            u = evecs @ c
            return S @ u
        Aop = spla.LinearOperator((Nb, Nb), matvec=matvec_A, dtype=np.float64)
        blam, bvec = spla.eigsh(Aop, k=min(n_bond, Nb - 2), which="LA", tol=1e-6)
        idx = np.argsort(blam)[::-1]
        blam, bvec = blam[idx], bvec[:, idx]
        # Map bond modes back to normalized particle displacement fields (U_A = H^-1 S^T b_m)
        # AND raw bond-dipole force fields (D_A = S^T b_m)
        disp_modes = []
        dip_modes = []
        for m in range(len(blam)):
            q = project_trans(S.T @ bvec[:, m], N)
            qn = np.linalg.norm(q)
            if qn > 0:
                dip_modes.append(q / qn)
            c = evecs.T @ q
            c *= inv_lam
            u = project_trans(evecs @ c, N)
            nrm = np.linalg.norm(u)
            if nrm > 0:
                disp_modes.append(u / nrm)
        U_A = np.column_stack(disp_modes) if disp_modes else np.zeros((2 * N, 0))
        D_A = np.column_stack(dip_modes) if dip_modes else np.zeros((2 * N, 0))
        return dict(
            evals=evals[:n_modes], omegas=w[:n_modes], evecs=evecs[:, :n_modes],
            all_omegas=w, blam=blam, U_A=U_A, D_A=D_A, lu_solve=None,
            neg_count=int(np.sum(evals < -1e-7)),
        )

    # Sparse shift-invert LU (add tiny shift to make exact zero modes invertible)
    H_s = (H + shift * sp.eye(2 * N, format="csr")).tocsc()
    lu = spla.splu(H_s, permc_spec="COLAMD")
    def lu_solve(rhs):
        return lu.solve(rhs)

    # Project out translational modes inside OPinv so eigsh cleanly finds lowest non-zero modes
    # Wait: with shift = +1e-8, the 2 zero modes have eigenvalue +1e-8, so requesting n_modes+2 finds them
    # deterministically and we simply drop the 2 translational modes!
    k_req = min(n_modes + 2, 2 * N - 4)
    # Build shifted operator explicitly as LinearOperator for OPinv
    OPinv = spla.LinearOperator((2 * N, 2 * N), matvec=lu_solve, dtype=np.float64)
    rng = np.random.default_rng(12345)
    v0 = project_trans(rng.standard_normal(2 * N), N)
    evals, evecs = spla.eigsh(H, k=k_req, sigma=-shift, which="LM", OPinv=OPinv, v0=v0, tol=1e-7, maxiter=5000)
    order = np.argsort(evals)
    evals, evecs = evals[order], evecs[:, order]

    # Identify and drop the 2 uniform translational modes by overlap with (1,0) and (0,1)
    tx = np.zeros(2 * N); tx[0::2] = 1.0 / np.sqrt(N)
    ty = np.zeros(2 * N); ty[1::2] = 1.0 / np.sqrt(N)
    trans_ov = (tx @ evecs) ** 2 + (ty @ evecs) ** 2
    drop = np.argsort(trans_ov)[-2:]
    keep = np.ones(len(evals), dtype=bool)
    keep[drop] = False
    # Verify dropped modes are indeed zero translational modes
    trans_max_lam = float(np.max(np.abs(evals[drop])))
    evals = evals[keep][:n_modes]
    evecs = evecs[:, keep][:, :n_modes]
    omegas = np.sqrt(np.maximum(evals, 0.0))

    blam = np.array([])
    U_A = np.zeros((2 * N, 0))
    D_A = np.zeros((2 * N, 0))
    if n_bond > 0:
        # Matrix-free top eigenmodes of A = S * P_perp * H^-1 * P_perp * S^T using SAME LU factor!
        def matvec_A(v):
            q = project_trans(S.T @ v, N)
            u = project_trans(lu_solve(q), N)
            return S @ u
        Aop = spla.LinearOperator((Nb, Nb), matvec=matvec_A, dtype=np.float64)
        v0b = rng.standard_normal(Nb)
        blam, bvec = spla.eigsh(Aop, k=min(n_bond, Nb - 2), which="LA", v0=v0b, tol=bond_tol, maxiter=1500)
        idx = np.argsort(blam)[::-1]
        blam, bvec = blam[idx], bvec[:, idx]
        disp_modes = []
        dip_modes = []
        for m in range(len(blam)):
            q = project_trans(S.T @ bvec[:, m], N)
            qn = np.linalg.norm(q)
            if qn > 0:
                dip_modes.append(q / qn)
            u = project_trans(lu_solve(q), N)
            nrm = np.linalg.norm(u)
            if nrm > 0:
                disp_modes.append(u / nrm)
        U_A = np.column_stack(disp_modes) if disp_modes else np.zeros((2 * N, 0))
        D_A = np.column_stack(dip_modes) if dip_modes else np.zeros((2 * N, 0))

    return dict(
        evals=evals, omegas=omegas, evecs=evecs, all_omegas=None,
        blam=blam, U_A=U_A, D_A=D_A, lu_solve=lu_solve,
        trans_max_lam=trans_max_lam,
        neg_count=int(np.sum(evals < -1e-6)),
    )


def find_phms(st, H, lu_solve, grid_stride=6.0, max_seeds=120, dedup_ov=0.7, max_it=80):
    """Pseudoharmonic mode (PHM) detection following Richard, Kapteijns & Lerner (PRE 2023, arXiv:2303.12887).
    Minimizes C_PHM(z) = (z^T H z)^2 / sum_{<i,j>} |z_j - z_i|^4 starting from local dipole responses
    on a spatial grid (to avoid redundant halo duplicates, we add harmonic bias on previously found cores)."""
    N, L = st["N"], st["L"]
    bi, bj = st["bi"], st["bj"]
    rx, ry = st["brx"], st["bry"]
    r = np.hypot(rx, ry)
    nx, ny = rx / r, ry / r
    x, y = st["x"], st["y"]

    # Choose seed bonds on a coarse spatial grid of cell size ~ grid_stride
    ng = max(2, int(round(L / grid_stride)))
    cell_sz = L / ng
    # Pick closest bond to each grid center (limit to max_seeds)
    bmx = 0.5 * (x[bi] + x[bj])  # approximate; ok for periodic seeding via particle i
    bmx = x[bi]; bmy = y[bi]
    seed_bonds = []
    used_cell = {}
    for b in range(st["Nb"]):
        cx = int(bmx[b] / cell_sz) % ng
        cy = int(bmy[b] / cell_sz) % ng
        key = (cx, cy)
        if key not in used_cell:
            used_cell[key] = b
            seed_bonds.append(b)
    if len(seed_bonds) > max_seeds:
        step = len(seed_bonds) / max_seeds
        seed_bonds = [seed_bonds[int(i * step)] for i in range(max_seeds)]

    # Precompute bond index arrays
    ii2, ii2p = 2 * bi, 2 * bi + 1
    jj2, jj2p = 2 * bj, 2 * bj + 1

    def cost_and_grad(z, bias_pts=None, bias_k=0.0):
        Hz = H @ z
        kappa = float(z @ Hz)
        # Bond relative displacements z_j - z_i
        dzx = z[jj2] - z[ii2]
        dzy = z[jj2p] - z[ii2p]
        d2 = dzx * dzx + dzy * dzy
        denom = float(np.sum(d2 * d2))
        if denom < 1e-30:
            return 1e30, np.zeros_like(z)
        # Optional biasing term (adds bias_k * (z . u_prev)^2 to kappa to escape halo effect)
        b_add = 0.0
        b_vec = None
        if bias_pts is not None and len(bias_pts) > 0 and bias_k > 0.0:
            b_vec = np.zeros_like(z)
            for up in bias_pts:
                ov = float(up @ z)
                b_add += bias_k * ov * ov
                b_vec += bias_k * ov * up
        keff = kappa + b_add
        C = (keff * keff) / denom
        # d(denom)/dz_j = 4 * d2 * (dzx, dzy), d(denom)/dz_i = -4 * d2 * (dzx, dzy)
        w4 = 4.0 * d2
        gx_b = w4 * dzx; gy_b = w4 * dzy
        gden = np.zeros_like(z)
        np.add.at(gden, jj2, gx_b); np.add.at(gden, jj2p, gy_b)
        np.add.at(gden, ii2, -gx_b); np.add.at(gden, ii2p, -gy_b)
        dk = 2.0 * Hz if b_vec is None else 2.0 * (Hz + b_vec)
        grad = (2.0 * keff * dk * denom - keff * keff * gden) / (denom * denom)
        return C, grad

    modes = []
    freqs = []
    # Also compute core center for fast overlap checking
    # Perform L-BFGS minimization of C_PHM on unit sphere (via normalization)
    for b in seed_bonds:
        # Initial dipole force on bond b
        f = np.zeros(2 * N, dtype=np.float64)
        i, j = bi[b], bj[b]
        f[2 * i] -= nx[b]; f[2 * i + 1] -= ny[b]
        f[2 * j] += nx[b]; f[2 * j + 1] += ny[b]
        f = project_trans(f, N)
        z0 = project_trans(lu_solve(f), N)
        nrm = np.linalg.norm(z0)
        if nrm < 1e-14:
            continue
        z0 /= nrm
        # Check if seed already hits a found mode; if biased we push away from softest found modes
        bias_list = modes[-8:] if len(modes) > 0 else []
        res = minimize(
            lambda z: cost_and_grad(z, bias_list, bias_k=0.0),
            z0, jac=True, method="L-BFGS-B", options={"maxiter": max_it, "ftol": 1e-10, "gtol": 1e-6}
        )
        z = project_trans(res.x, N)
        z /= np.linalg.norm(z)
        # If duplicate with an existing mode, re-run ONCE with harmonic bias against existing modes (halo suppression!)
        is_dup = any(abs(float(m @ z)) > dedup_ov for m in modes)
        if is_dup and len(modes) > 0:
            res2 = minimize(
                lambda zz: cost_and_grad(zz, modes, bias_k=2.0),
                z0, jac=True, method="L-BFGS-B", options={"maxiter": max_it, "ftol": 1e-10, "gtol": 1e-6}
            )
            # Polish unbiased starting from escaped direction!
            z_esc = project_trans(res2.x, N)
            z_esc /= np.linalg.norm(z_esc)
            res3 = minimize(
                lambda zz: cost_and_grad(zz, None, bias_k=0.0),
                z_esc, jac=True, method="L-BFGS-B", options={"maxiter": max_it // 2, "ftol": 1e-10, "gtol": 1e-6}
            )
            z = project_trans(res3.x, N)
            z /= np.linalg.norm(z)
            is_dup = any(abs(float(m @ z)) > dedup_ov for m in modes)
        if not is_dup:
            kap = float(z @ (H @ z))
            if kap > 1e-10:
                modes.append(z)
                freqs.append(np.sqrt(kap))
    if not modes:
        return np.zeros((2 * N, 0)), np.array([])
    order = np.argsort(freqs)
    freqs = np.array(freqs)[order]
    M_phm = np.column_stack([modes[i] for i in order])
    return M_phm, freqs


def csn_mle_upper(omegas, wmax):
    """Exact MLE for p(w) = ((beta+1)/wmax^(beta+1)) * w^beta on (0, wmax].
    Returns beta_hat, se_beta, ks_stat, logL_beta, logL_35, logL_40."""
    x = omegas[(omegas > 0.0) & (omegas <= wmax)]
    n = len(x)
    if n < 5:
        return dict(n=n, beta=np.nan, se=np.nan, ks=np.nan, dlogL_4_vs_35=np.nan)
    lr = np.log(wmax / x)
    s = float(np.sum(lr))
    if s <= 0:
        return dict(n=n, beta=np.nan, se=np.nan, ks=np.nan, dlogL_4_vs_35=np.nan)
    bp1 = n / s
    # Finite-sample unbiased correction: (n-1)/n * bp1 - 1
    beta_hat = bp1 - 1.0
    se = bp1 / np.sqrt(n)
    def logL(b):
        return n * np.log(b + 1.0) - (b + 1.0) * s - n * np.log(wmax)
    # KS statistic against CDF (x/wmax)^(beta+1)
    xs = np.sort(x)
    cdf_emp = np.arange(1, n + 1) / n
    cdf_emp_prev = np.arange(0, n) / n
    cdf_th = (xs / wmax) ** bp1
    ks = float(np.max(np.maximum(np.abs(cdf_emp - cdf_th), np.abs(cdf_th - cdf_emp_prev))))
    return dict(
        n=int(n), beta=float(beta_hat), se=float(se), ks=ks,
        logL_hat=float(logL(beta_hat)),
        logL_35=float(logL(3.5)),
        logL_40=float(logL(4.0)),
        dlogL_4_vs_35=float(logL(4.0) - logL(3.5)),
    )


def analyze_single_config(path, n_modes=160, n_bond=30, do_phm=False, phm_stride=7.0,
                          dense_full=False, pw_nmax=6, cached_pw=None):
    return analyze_state(load_state(path), n_modes, n_bond, do_phm,
                         phm_stride, dense_full, pw_nmax)


def analyze_state(st, n_modes=160, n_bond=30, do_phm=False, phm_stride=7.0,
                  dense_full=False, pw_nmax=6, *, shift=1e-8, bond_tol=1e-5,
                  export_vectors=False):
    """Like analyze_single_config. Optionally expose vectors before the QR step."""
    N, L = st["N"], st["L"]
    H, S, Xi = build_hessian_and_S(st)
    spec = solve_low_modes_and_bond(st, H, S, n_modes=n_modes, n_bond=n_bond,
                                    dense_full=dense_full, shift=shift, bond_tol=bond_tol)
    mod = compute_moduli_and_eh(st, H, Xi, lu_solve=spec["lu_solve"])
    cT_sq, cT2_sq, cL_sq = compute_plane_wave_c_eff(st, mod)
    cT = float(np.sqrt(max(cT_sq, 0.0)))
    cT2 = float(np.sqrt(max(cT2_sq, 0.0)))
    cL = float(np.sqrt(max(cL_sq, 0.0)))
    evecs = spec["evecs"]
    omegas = spec["omegas"]
    m_got = len(omegas)

    # 1. Participation ratio PR
    disp2 = evecs[0::2, :] ** 2 + evecs[1::2, :] ** 2  # (N, m)
    PR = 1.0 / (N * np.sum(disp2 * disp2, axis=0))

    # 2. Cage-relative (CR) displacement energy fraction & CR participation ratio (Mahajan et al. 2025)
    R_cr, deg = cage_relative_matrix(st)
    E_cr = R_cr @ evecs
    w_cr = np.sum(E_cr * E_cr, axis=0)  # raw CR energy fraction
    cr2 = E_cr[0::2, :] ** 2 + E_cr[1::2, :] ** 2
    cr_norm2 = np.sum(cr2, axis=0)
    PR_cr = (cr_norm2 ** 2) / (N * np.sum(cr2 * cr2, axis=0) + 1e-30)

    # 3. Bond-strain Rayleigh quotient s_alpha = ||S e_alpha||^2 / omega_alpha^2 (contribution to Tr(A))
    Se = S @ evecs
    s_bond_num = np.sum(Se * Se, axis=0)
    s_bond = s_bond_num / np.maximum(omegas ** 2, 1e-20)

    # 4. Clipped complement of summed plane-wave overlaps (not a QR projector).
    pw_mat, pw_k, pw_pol = plane_wave_basis(st["x"], st["y"], L, pw_nmax)
    # Ov matrix: (n_pw, m_got)
    ov2 = (pw_mat.T @ evecs) ** 2
    # Evaluate CR energy fraction of ideal plane waves for exact acoustic CR calibration!
    E_pw_cr = R_cr @ pw_mat
    pw_cr_val = np.sum(E_pw_cr * E_pw_cr, axis=0)
    # Compute cumulative non-PW weights for several n_cut shells
    w_nonPW = {}
    for nc in (2, 4, 6):
        if nc <= pw_nmax:
            mask = pw_k <= (2.0 * np.pi * nc / L) + 1e-9
            w_nonPW[str(nc)] = np.clip(1.0 - np.sum(ov2[mask, :], axis=0), 0.0, 1.0)
    # Also frequency-adaptive plane-wave projection: keep plane waves whose bare frequency is within +/- factor of omega_alpha
    c_pw_ref = np.where(pw_pol == 0, cT, cL)
    w_pw_bare = c_pw_ref * pw_k
    w_nonPW_band = np.empty(m_got, dtype=np.float64)
    for a in range(m_got):
        wa = omegas[a]
        # Retain the original frequency-adaptive window.
        mask = (w_pw_bare >= 0.35 * wa) & (w_pw_bare <= 1.9 * wa)
        w_nonPW_band[a] = np.clip(1.0 - float(np.sum(ov2[mask, a])), 0.0, 1.0)

    # 5. Projection onto top bond-operator displacement modes U_A AND raw-dipole modes D_A (orthonormalized!)
    U_A = spec["U_A"]
    if U_A.shape[1] > 0:
        Q_A, _ = la.qr(U_A, mode="economic")
        w_Aproj = np.clip(np.sum((Q_A.T @ evecs) ** 2, axis=0), 0.0, 1.0)
    else:
        w_Aproj = np.zeros(m_got)
    D_A = spec["D_A"]
    if D_A.shape[1] > 0:
        Q_D, _ = la.qr(D_A, mode="economic")
        w_Aproj_d = np.clip(np.sum((Q_D.T @ evecs) ** 2, axis=0), 0.0, 1.0)
    else:
        w_Aproj_d = np.zeros(m_got)

    # 6. Optional PHM library + projection back onto original harmonic eigenvectors!
    phm_freqs = np.array([])
    w_PHM = np.zeros(m_got)
    if do_phm and spec["lu_solve"] is not None:
        M_phm, phm_freqs = find_phms(st, H, spec["lu_solve"], grid_stride=phm_stride)
        if M_phm.shape[1] > 0:
            Q_p, _ = la.qr(M_phm, mode="economic")
            w_PHM = np.clip(np.sum((Q_p.T @ evecs) ** 2, axis=0), 0.0, 1.0)

    # Also extract wavevector-resolved acoustic spectral density peaks from lowest modes
    return dict(
        N=N, L=L, E_per_N=st["E"] / N, p=st["p"], sxx=st["sxx"], syy=st["syy"], sxy=st["sxy"],
        frms=st["frms"], psi6=st["psi6"], z_mean=float(deg.mean()),
        K=mod["K"], G_simple=mod["G_simple"], G_pure=mod["G_pure"],
        C11=mod["C11"], C22=mod["C22"], C12=mod["C12"], C66=mod["C66"],
        cT=cT, cT2=cT2, cL=cL,
        eh_min_sym=mod["eh_min_sym"], eh_min_uni=mod["eh_min_uni"],
        neg_count=spec["neg_count"],
        omegas=omegas, PR=PR, w_cr=w_cr, PR_cr=PR_cr,
        s_bond=s_bond, w_nonPW=w_nonPW, w_nonPW_band=w_nonPW_band,
        w_Aproj=w_Aproj, w_Aproj_d=w_Aproj_d, blam=spec["blam"],
        phm_freqs=phm_freqs, w_PHM=w_PHM,
        pw_k=pw_k, pw_pol=pw_pol, pw_cr_val=pw_cr_val,
        pw_ov2_sum_per_pw=np.sum(ov2, axis=1),  # track mode distribution of each (k, pol)!
        pw_w_first=np.array([float(np.sum(ov2[j] * omegas) / max(np.sum(ov2[j]), 1e-12)) for j in range(len(pw_k))]),
        all_omegas=spec["all_omegas"],
        vectors=(dict(H=H, S=S, spec=spec) if export_vectors else None),
    )


def run_selftest(bin_path):
    """Verify exact derivatives: Hessian vs FD, Born/NA moduli vs finite strain, translational zero modes."""
    import subprocess
    st = load_state(bin_path)
    N, L = st["N"], st["L"]
    H, S, Xi = build_hessian_and_S(st)
    # 1. Check symmetry and row-sum zero (translational invariance)
    sym_err = float(np.max(np.abs((H - H.T).data), initial=0.0))
    ones_x = np.zeros(2 * N); ones_x[0::2] = 1.0
    ones_y = np.zeros(2 * N); ones_y[1::2] = 1.0
    trans_err = max(float(np.linalg.norm(H @ ones_x)), float(np.linalg.norm(H @ ones_y)))
    # 2. Check H eigenvalues & lowest modes vs continuum elastic omega_T1, omega_L1
    spec = solve_low_modes_and_bond(st, H, S, n_modes=12, n_bond=8, dense_full=(N <= 1000))
    mod = compute_moduli_and_eh(st, H, Xi, lu_solve=spec["lu_solve"])
    cT_sq, cT2_sq, cL_sq = compute_plane_wave_c_eff(st, mod)
    k1 = 2.0 * np.pi / L
    wT1_pred = np.sqrt(max(cT_sq, 0)) * k1
    wT2_pred = np.sqrt(max(cT2_sq, 0)) * k1
    wL1_pred = np.sqrt(max(cL_sq, 0)) * k1
    # 3. Check exact Hessian vs Python finite-diff energy derivatives
    def pair_U(x, y):
        rx = x[st["bj"]] - x[st["bi"]]
        ry = y[st["bj"]] - y[st["bi"]]
        rx -= L * np.round(rx / L)
        ry -= L * np.round(ry / L)
        si, sj = st["sig"][st["bi"]], st["sig"][st["bj"]]
        sij = 0.5 * (si + sj) * (1.0 - ETA * np.abs(si - sj))
        x2 = (rx * rx + ry * ry) / (sij * sij)
        c0 = -21.0 * XC ** (-10); c2 = 35.0 * XC ** (-12); c4 = -15.0 * XC ** (-14)
        mask = x2 < XC * XC
        ix2 = 1.0 / np.where(mask, x2, 1.0)
        return float(np.sum(np.where(mask, ix2 ** 5 + c0 + c2 * x2 + c4 * x2 * x2, 0.0)))
    rng = np.random.default_rng(7)
    u = project_trans(rng.standard_normal(2 * N), N)
    u /= np.linalg.norm(u)
    h = 1e-5
    E0 = pair_U(st["x"], st["y"])
    Ep = pair_U(st["x"] + h * u[0::2], st["y"] + h * u[1::2])
    Em = pair_U(st["x"] - h * u[0::2], st["y"] - h * u[1::2])
    d2_fd = (Ep - 2.0 * E0 + Em) / (h * h)
    d2_an = float(u @ (H @ u))
    # 4. Check finite-strain Born shear modulus (eps, gam) vs FD
    def affine_U(eps, gam):
        ea, eb = np.exp(eps), np.exp(-eps)
        # h = L*[[ea, ea*gam],[0, eb]]
        rx = st["brx"]; ry = st["bry"]
        nx = ea * (rx + gam * ry); ny = eb * ry
        si, sj = st["sig"][st["bi"]], st["sig"][st["bj"]]
        sij = 0.5 * (si + sj) * (1.0 - ETA * np.abs(si - sj))
        x2 = (nx * nx + ny * ny) / (sij * sij)
        c0 = -21.0 * XC ** (-10); c2 = 35.0 * XC ** (-12); c4 = -15.0 * XC ** (-14)
        mask = x2 < XC * XC
        ix2 = 1.0 / np.where(mask, x2, 1.0)
        return float(np.sum(np.where(mask, ix2 ** 5 + c0 + c2 * x2 + c4 * x2 * x2, 0.0))) / (L * L)
    he = 1e-5
    d2_eps_fd = (affine_U(he, 0) - 2 * affine_U(0, 0) + affine_U(-he, 0)) / (he * he)
    d2_gam_fd = (affine_U(0, he) - 2 * affine_U(0, 0) + affine_U(0, -he)) / (he * he)
    d2_eg_fd  = (affine_U(he, he) - affine_U(he, -he) - affine_U(-he, he) + affine_U(-he, -he)) / (4 * he * he)
    CB = mod["CB_mat"]
    d2_eps_an = CB[0, 0] + CB[1, 1] - 2 * CB[0, 1] + (st["sxx"] + st["syy"])
    d2_gam_an = CB[2, 2] + 0.75 * st["syy"] - 0.25 * st["sxx"]
    d2_eg_an  = (CB[0, 2] - CB[1, 2]) + 2.0 * st["sxy"]
    # Also check symmetric pure shear E_xy = E_yx = gam/2 vs CB[2,2]
    print(f"SELFTEST on {bin_path}: N={N}, Nb={st['Nb']}, z={2*st['Nb']/N:.3f}, p={st['p']:.5f}, frms={st['frms']:.2e}, psi6={st['psi6']:.4f}")
    print(f"  H sym_err={sym_err:.2e}, trans_err={trans_err:.2e}, E0_diff={abs(E0-st['E']):.2e}")
    print(f"  u^T H u: an={d2_an:.8f} fd={d2_fd:.8f} rel_err={abs(d2_an-d2_fd)/abs(d2_an):.2e}")
    print(f"  d2U/deps2: an={d2_eps_an:.6f} fd={d2_eps_fd:.6f} err={abs(d2_eps_an-d2_eps_fd):.2e}")
    print(f"  d2U/dgam2: an={d2_gam_an:.6f} fd={d2_gam_fd:.6f} err={abs(d2_gam_an-d2_gam_fd):.2e}")
    print(f"  d2U/depsdgam: an={d2_eg_an:.6f} fd={d2_eg_fd:.6f} err={abs(d2_eg_an-d2_eg_fd):.2e}")
    print(f"  Moduli: K={mod['K']:.4f}, G_simple={mod['G_simple']:.4f}, G_pure={mod['G_pure']:.4f}, EH_sym={mod['eh_min_sym']:.4f}, EH_uni={mod['eh_min_uni']:.4f}")
    print(f"  Lowest 6 omegas: {np.round(spec['omegas'][:6], 5)}")
    print(f"  Predicted wT1 (C66+s): {wT1_pred:.5f}, wT2 (avg G): {wT2_pred:.5f}, wL1: {wL1_pred:.5f}")
    print(f"  Top 5 bond-op lambdas: {np.round(spec['blam'][:5], 3)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", type=str, default=None)
    args = ap.parse_args()
    if args.selftest:
        run_selftest(args.selftest)
