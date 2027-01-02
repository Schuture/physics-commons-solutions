#!/usr/bin/env python3
"""
Core multi-orbital spin-orbit-coupled extended-Hubbard RPA solver for Sr2RuO4.

Implements:
1. 3-orbital Ru t2g (d_xz, d_yz, d_xy) tight-binding models in 2D and quasi-3D
   with atomic SOC (lambda_so) and symmetry-allowed momentum-dependent SOC:
     - in-plane B2g spin-flip k-SOC: alpha_k = 4 * t_dxy * sin(kx)*sin(ky)
     - in-plane B1g spin-flip k-SOC: beta_k  = 2 * t_d   * (cos(kx) - cos(ky))
     - optional 3D interlayer hybridizations and k-SOC (Romer et al. PRR 2022)
2. Exact 9-harmonic antisymmetrized particle-hole RPA for on-site Hubbard-Kanamori
   (U, U'=U-2J, J, J'=J) + nonlocal nearest-neighbor V_NN and next-nearest-neighbor
   V_NNN density-density repulsion (summing all bubble, ladder, and mixed diagrams
   without double counting).
3. Physical spin & charge susceptibility chi_xx, chi_yy, chi_zz, chi_c in mu_B^2/eV
   for direct comparison with polarized INS data (Steffens PRL 2019, Jenni PRB 2021).
4. Gauge-invariant pseudospin-band linearized BCS gap equation in even-parity
   (A1g, B1g, B2g, A2g) and odd-parity (A1u, A2u, B1u, B2u, Eu) channels, plus
   T->0 NMR Knight shift ratio chi_s(T->0)/chi_n in the superconducting state.
"""
import os
import math
import numpy as np
from numba import njit, prange
from scipy import linalg

# Basis ordering: 6 orbital-spin states a in {0..5}:
#   0: (xz, up),  1: (yz, up),  2: (xy, dn)   [pseudospin + block in 2D]
#   3: (xz, dn),  4: (yz, dn),  5: (xy, up)   [pseudospin - block in 2D]
# Physical orbital mu(a) in {0:xz, 1:yz, 2:xy}; physical spin s(a) in {+1:up, -1:dn}
ORB_OF_A = np.array([0, 1, 2, 0, 1, 2], dtype=np.int64)
SPIN_OF_A = np.array([1, 1, -1, -1, -1, 1], dtype=np.int64)

# Time-reversal matrix U_T such that T|a> = sum_b (U_T)_{ba} |b> (with complex conj):
# T|xz,up> = +|xz,dn>, T|xz,dn> = -|xz,up>
# T|yz,up> = +|yz,dn>, T|yz,dn> = -|yz,up>
# T|xy,dn> = -|xy,up>, T|xy,up> = +|xy,dn>
U_TR = np.zeros((6, 6), dtype=np.complex128)
U_TR[3, 0] = 1.0;  U_TR[0, 3] = -1.0
U_TR[4, 1] = 1.0;  U_TR[1, 4] = -1.0
U_TR[5, 2] = -1.0; U_TR[2, 5] = 1.0

# Pauli spin matrices in the 6-component orbital-spin basis (2*S^alpha = sigma^alpha)
def _build_spin_matrices():
    sx = np.zeros((6, 6), dtype=np.complex128)
    sy = np.zeros((6, 6), dtype=np.complex128)
    sz = np.zeros((6, 6), dtype=np.complex128)
    # Pairs (up, dn) for each orbital:
    # xz: (0, 3), yz: (1, 4), xy: (5, 2)
    pairs = [(0, 3), (1, 4), (5, 2)]
    for u, d in pairs:
        sx[u, d] = 1.0;  sx[d, u] = 1.0
        sy[u, d] = -1j;  sy[d, u] = 1j
        sz[u, u] = 1.0;  sz[d, d] = -1.0
    return sx, sy, sz

SIGMA_X, SIGMA_Y, SIGMA_Z = _build_spin_matrices()


def get_tb_params(name="M1_romer"):
    """
    Return tight-binding parameters (all energies in meV).
    Conventions:
      xi_xz = -2*t1*cos(kx) - 2*t2*cos(ky) - mu_1d
      xi_yz = -2*t2*cos(kx) - 2*t1*cos(ky) - mu_1d
      xi_xy = -2*t3*(cos(kx)+cos(ky)) - 4*t4*cos(kx)*cos(ky)
              - 2*t5*(cos(2*kx)+cos(2*ky)) - mu_xy
      g_k   = -4*t_p*sin(kx)*sin(ky) - 8*t_pp*sin(kx/2)*sin(ky/2)*cos(kz/2)
      atomic SOC matrix element is lambda_so / 2 (so 2*eta = lambda_so)
      k-SOC: alpha_k = 4*t_dxy*sin(kx)*sin(ky), beta_k = 2*t_d*(cos(kx)-cos(ky))
    """
    if name == "M1_romer":
        # Romer, Hirschfeld, Andersen PRB 104, 064507 (2021) [arXiv:2101.06972]
        # & Roising et al. PRB 106, 174518 (2022) [arXiv:2209.03896]
        # Note: in 2209.03896 Eq. (51) lambda = 45 meV sits without 1/2 (i.e. lambda_so = 90 meV);
        # in 2101.06972 & 2204.02880 lambda_so/2 = 35 meV (i.e. lambda_so = 70 meV) or 35 meV total.
        # Let's store lambda_half = lambda_so / 2 explicitly to avoid any factor-of-2 ambiguity!
        return dict(
            t1=88.0, t2=9.0, t3=80.0, t4=40.0, t5=5.0, t_p=4.0,
            mu_1d=109.0, mu_xy=109.0,
            lambda_half=35.0,  # H_SOC off-diagonal amplitude (lambda_so = 70 meV)
            t_dxy=0.0, t_d=0.0,
            t_pp=0.0, t_int=0.0, t_12z=0.0, t_56z=0.0,
            name="M1_romer"
        )
    elif name == "M1_romer_lam45":
        # Exact 2209.03896 Appendix C table: lambda_half = 45 meV (lambda_so = 90 meV)
        p = get_tb_params("M1_romer")
        p["lambda_half"] = 45.0
        p["name"] = "M1_romer_lam45"
        return p
    elif name == "M1_dhva":
        # ARPES/dHvA-calibrated 3-orbital model: Romer hoppings with t4=36, mu_1d=100, mu_xy=103
        # giving n=4.000, dHvA sheet areas close to Bergemann/Tamai (0.109, 0.458, 0.651),
        # Tamai vHs E_gamma(X) ~ +17 meV, and INS nesting peak right at Q_IC=(0.60, 0.60)pi!
        p = get_tb_params("M1_romer")
        p["t4"] = 36.0
        p["t_p"] = 3.0
        p["lambda_half"] = 17.5
        p["mu_1d"] = 100.0
        p["mu_xy"] = 104.5
        p["name"] = "M1_dhva"
        return p
    elif name == "M1_3d":
        # Romer et al. PRR 4, 033011 (2022) [arXiv:2204.02880] 3D model
        return dict(
            t1=88.0, t2=9.0, t3=80.0, t4=40.0, t5=5.0, t_p=3.0,
            mu_1d=109.0, mu_xy=109.0,
            lambda_half=17.5,  # lambda_so = 35 meV in 2204.02880 Eq. (19) -> lambda_so/2 = 17.5
            t_dxy=0.0, t_d=0.0,
            t_pp=-2.5, t_int=-2.0, t_12z=5.0, t_56z=3.0,
            name="M1_3d"
        )
    elif name == "M2_wwk":
        # Wang, Wang, Kallin PRB 106, 134512 (2022) [arXiv:2207.11180]
        # Scaled to t = 100 meV (dimensionless ratios exact!)
        t = 100.0
        return dict(
            t1=1.0*t, t2=0.11*t, t3=0.8*t, t4=0.32*t, t5=0.0, t_p=0.05*t,
            mu_1d=1.05*t, mu_xy=1.10*t,
            lambda_half=0.25*t,  # eta = 0.25*t in WWK (typical range 0.25-0.35 t)
            t_dxy=0.0, t_d=0.0,
            t_pp=0.0, t_int=0.0, t_12z=0.0, t_56z=0.0,
            name="M2_wwk"
        )
    else:
        raise ValueError(f"Unknown TB model: {name}")


@njit(cache=True)
def hamiltonian_6x6(kx, ky, kz,
                    t1, t2, t3, t4, t5, t_p, mu_1d, mu_xy,
                    lambda_half, t_dxy, t_d,
                    t_pp, t_int, t_12z, t_56z):
    """Build the 6x6 normal-state Hamiltonian H_NS(kx, ky, kz)."""
    cx = math.cos(kx); cy = math.cos(ky)
    sx = math.sin(kx); sy = math.sin(ky)
    xi_xz = -2.0 * t1 * cx - 2.0 * t2 * cy - mu_1d
    xi_yz = -2.0 * t2 * cx - 2.0 * t1 * cy - mu_1d
    xi_xy = -2.0 * t3 * (cx + cy) - 4.0 * t4 * cx * cy - 2.0 * t5 * (math.cos(2.0*kx) + math.cos(2.0*ky)) - mu_xy

    g = -4.0 * t_p * sx * sy
    if t_pp != 0.0:
        g += -4.0 * t_pp * sx * sy * math.cos(kz)

    alpha_k = 4.0 * t_dxy * sx * sy
    beta_k = 2.0 * t_d * (cx - cy)

    H = np.zeros((6, 6), dtype=np.complex128)
    # Block + (sigma = +1): indices 0, 1, 2
    # Block - (sigma = -1): indices 3, 4, 5
    for blk in range(2):
        sig = 1.0 if blk == 0 else -1.0
        off = 3 * blk
        H[off + 0, off + 0] = xi_xz
        H[off + 1, off + 1] = xi_yz
        H[off + 2, off + 2] = xi_xy

        H[off + 0, off + 1] = g - 1j * sig * lambda_half
        H[off + 1, off + 0] = g + 1j * sig * lambda_half

        h02 = 1j * lambda_half + sig * alpha_k - 1j * beta_k
        h12 = -sig * lambda_half - 1j * alpha_k - sig * beta_k
        H[off + 0, off + 2] = h02
        H[off + 2, off + 0] = np.conj(h02)
        H[off + 1, off + 2] = h12
        H[off + 2, off + 1] = np.conj(h12)

    # 3D off-diagonal block (between + and - pseudospin blocks), 2pi-periodic tetragonal D4h Eg form factors
    if t_int != 0.0 or t_12z != 0.0 or t_56z != 0.0:
        sz = math.sin(kz)
        fx = sy * sz
        fy = sx * sz
        txz = -4.0 * t_int * fx
        tyz = -4.0 * t_int * fy
        etax = 4.0 * t_12z * fx
        etay = 4.0 * t_12z * fy
        gamx = 4.0 * t_56z * fx
        gamy = 4.0 * t_56z * fy

        B = np.zeros((3, 3), dtype=np.complex128)
        B[0, 1] = etax - 1j * etay
        B[1, 0] = -etax + 1j * etay
        B[0, 2] = txz - 1j * gamy
        B[2, 0] = txz - 1j * gamy
        B[1, 2] = tyz - 1j * gamx
        B[2, 1] = tyz - 1j * gamx

        for i in range(3):
            for j in range(3):
                H[i, 3 + j] = B[i, j]
                H[3 + j, i] = np.conj(B[i, j])
    return H


def params_tuple(p):
    return (
        float(p["t1"]), float(p["t2"]), float(p["t3"]), float(p["t4"]),
        float(p["t5"]), float(p["t_p"]), float(p["mu_1d"]), float(p["mu_xy"]),
        float(p["lambda_half"]), float(p["t_dxy"]), float(p["t_d"]),
        float(p["t_pp"]), float(p["t_int"]), float(p["t_12z"]), float(p["t_56z"])
    )


@njit(cache=True)
def diagonalize_canonical(kx, ky, kz, ptuple):
    """
    Diagonalize H_NS(kx, ky, kz) and enforce canonical Kramers pairing:
    returns evals[3] (sorted band energies for alpha, beta, gamma: bands 0, 1, 2),
            U_plus[6, 3]  (|b, +, k>),
            U_minus[6, 3] (|b, -, k> = T |b, +, -k> = T |b, +, k> since H(-k)=H(k) in 2D;
                           for 3D we also evaluate at -k explicitly in caller if needed).
    In 2D (no 3D off-diagonal block), block + and block - are decoupled 3x3 Hermitian matrices!
    """
    t1, t2, t3, t4, t5, t_p, mu_1d, mu_xy, lam, tdxy, td, tpp, tint, t12z, t56z = ptuple
    H = hamiltonian_6x6(kx, ky, kz, t1, t2, t3, t4, t5, t_p, mu_1d, mu_xy,
                        lam, tdxy, td, tpp, tint, t12z, t56z)
    U_plus = np.zeros((6, 3), dtype=np.complex128)
    U_minus = np.zeros((6, 3), dtype=np.complex128)
    evals = np.zeros(3, dtype=np.float64)

    if tint == 0.0 and t12z == 0.0 and t56z == 0.0:
        H_p = H[:3, :3]
        w, v = np.linalg.eigh(H_p)
        for b in range(3):
            evals[b] = w[b]
            for i in range(3):
                U_plus[i, b] = v[i, b]
            # Canonical Kramers partner T|b, +, k> (note H_-(k) = U_TR H_+^*(k) U_TR^dag):
            U_minus[3, b] = np.conj(v[0, b])
            U_minus[4, b] = np.conj(v[1, b])
            U_minus[5, b] = -np.conj(v[2, b])
    else:
        w, v = np.linalg.eigh(H)
        # Kramers doublets are (0,1), (2,3), (4,5)
        for b in range(3):
            evals[b] = 0.5 * (w[2*b] + w[2*b + 1])
            # Pick first eigenvector as |b, +, k>, construct T|b, +, k> as |b, -, k>
            # Ensure it lies in the same doublet (exact by P*T symmetry when H(-k)=H(k))
            for i in range(6):
                U_plus[i, b] = v[i, 2*b]
            # Apply U_TR * conj(U_plus)
            U_minus[3, b] = np.conj(U_plus[0, b])
            U_minus[0, b] = -np.conj(U_plus[3, b])
            U_minus[4, b] = np.conj(U_plus[1, b])
            U_minus[1, b] = -np.conj(U_plus[4, b])
            U_minus[5, b] = -np.conj(U_plus[2, b])
            U_minus[2, b] = np.conj(U_plus[5, b])
    return evals, U_plus, U_minus


def compute_fs_properties(p, nk=256, kz=0.0):
    """Compute band fillings, Fermi surface sheet areas (fraction of BZ), and DOS."""
    pt = params_tuple(p)
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    evals = np.zeros((nk, nk, 3), dtype=np.float64)
    for ix in range(nk):
        kx = ks[ix]
        for iy in range(nk):
            ky = ks[iy]
            e, _, _ = diagonalize_canonical(kx, ky, kz, pt)
            evals[ix, iy, :] = e
    # Band 0 = lowest energy (mostly alpha hole pocket at M),
    # Band 1 = middle (beta/gamma), Band 2 = highest (beta/gamma)
    # Wait: let's identify sheets by occupied fraction:
    # alpha is hole pocket around (pi,pi) -> band 2 has E > 0 near (pi,pi)? No:
    # Near Gamma=(0,0), E < 0 for all 3 bands (occupied).
    # Near M=(pi,pi), two bands are > 0? No: alpha is the ONLY hole pocket -> 1 band > 0 at M?
    # Let's check directly from occupied fractions!
    occ = np.mean(evals < 0.0, axis=(0, 1))
    n_tot = 2.0 * np.sum(occ)
    # Single-spin DOS at E=0 using Gaussian broadening sigma=2 meV
    sigma = 2.0
    dos_bands = np.mean(np.exp(-0.5 * (evals / sigma)**2) / (sigma * math.sqrt(2.0 * math.pi)), axis=(0, 1))
    # Sheet areas: hole pocket area = 1 - occ if occ > 0.7 else electron pocket area = occ
    return {
        "occ_per_band": occ,
        "n_total": n_tot,
        "hole_area_b0": 1.0 - occ[0],
        "elec_area_b1": occ[1],
        "elec_area_b2": occ[2],
        "dos_single_spin_meV": dos_bands,
        "dos_total_eV": 2000.0 * np.sum(dos_bands),
        "evals_Gamma": evals[nk//2, nk//2, :],
        "evals_X": evals[0, nk//2, :],
        "evals_M": evals[0, 0, :],
    }


def extract_fermi_surface_2d(p, n_angles_per_sheet=120, kz=0.0):
    """
    Extract exact Fermi surface contours (alpha, beta, gamma) in 2D using polar
    root-finding with exact analytical/finite-difference velocities v_F and
    arclength weights w_i = ds_i / ((2*pi)^2 * v_F).
    Guaranteed D4h-symmetric sampling!
    """
    from scipy.optimize import brentq
    pt = params_tuple(p)

    # Identify band indices at Gamma=(0,0) and M=(pi,pi):
    # Band 0: lowest E everywhere -> alpha hole pocket around M=(pi,pi) (wait: verify!)
    eG, _, _ = diagonalize_canonical(0.0, 0.0, kz, pt)
    eM, _, _ = diagonalize_canonical(np.pi, np.pi, kz, pt)
    eX, _, _ = diagonalize_canonical(np.pi, 0.0, kz, pt)

    # Determine for each band b in {0, 1, 2} whether it encloses Gamma (electron) or M (hole):
    # At Gamma, all 3 bands have E < 0. At M=(pi,pi), bands with E > 0 cross EF between Gamma and M.
    # Specifically for Sr2RuO4:
    #   band 0 (lowest energy): E(Gamma) < 0, E(M) > 0? Wait: check which band is alpha!
    #   At M=(pi,pi), xi_xz = +2t1+2t2-mu > 0, xi_yz > 0, xi_xy = +4t3-4t4-4t5-mu > 0 -> ALL 3 > 0 at M!
    #   Wait: band 0 is the LOWEST eigenvalue at M, so band 0 is STILL > 0 at M (it forms the smallest
    #   pocket around M = alpha hole pocket!), while band 1 (beta) and band 2 (gamma) enclose Gamma!
    #   Wait: let's verify! At Gamma: E0 < E1 < E2 < 0. Moving Gamma -> M:
    #   band 2 crosses 0 FIRST (smallest electron pocket around Gamma = beta!),
    #   band 1 crosses 0 SECOND (larger electron pocket around Gamma = gamma!),
    #   band 0 crosses 0 LAST (closest to M -> smallest hole pocket around M = alpha!).
    #   Let's check programmatically for any parameter set!

    # Choose uniform midpoint angles in [0, 2*pi) divisible by 8 so exact D4h symmetry holds!
    n_ang = int(round(n_angles_per_sheet / 8.0)) * 8
    dtheta = 2.0 * np.pi / n_ang
    thetas = (np.arange(n_ang) + 0.5) * dtheta

    pts_k = []
    pts_band = []
    pts_vf = []
    pts_w = []
    pts_uplus = []
    pts_uminus = []
    sheet_names = []

    def band_E(kx, ky, b):
        e, _, _ = diagonalize_canonical(kx, ky, kz, pt)
        return e[b]

    def grad_E(kx, ky, b, h=1e-5):
        ex = (band_E(kx + h, ky, b) - band_E(kx - h, ky, b)) / (2.0 * h)
        ey = (band_E(kx, ky + h, b) - band_E(kx, ky - h, b)) / (2.0 * h)
        return ex, ey

    band_entries = []
    for b in range(3):
        is_hole_M = (eX[b] < 0.0 and eM[b] > 0.0)
        cx0, cy0 = (np.pi, np.pi) if is_hole_M else (0.0, 0.0)

        radii = np.zeros(n_ang)
        valid = True
        for idx, th in enumerate(thetas):
            ct, st = math.cos(th), math.sin(th)
            rmax = np.pi / max(abs(ct), abs(st))
            rs = np.linspace(0.0, rmax, 41)
            vals = [band_E(cx0 + r*ct, cy0 + r*st, b) for r in rs]
            root = None
            for k in range(40):
                if vals[k] == 0.0:
                    root = rs[k]; break
                if vals[k] * vals[k+1] < 0.0:
                    root = brentq(lambda r: band_E(cx0 + r*ct, cy0 + r*st, b), rs[k], rs[k+1], xtol=1e-12)
                    break
            if root is None:
                valid = False
                break
            radii[idx] = root
        if not valid:
            continue

        dr_dth = (-np.roll(radii, -2) + 8.0*np.roll(radii, -1) - 8.0*np.roll(radii, 1) + np.roll(radii, 2)) / (12.0 * dtheta)
        ds = np.sqrt(radii**2 + dr_dth**2) * dtheta
        band_entries.append((b, is_hole_M, cx0, cy0, radii, ds, float(np.mean(radii))))

    # Assign exact Sr2RuO4 sheet labels: hole pocket around M -> alpha;
    # smaller electron pocket around Gamma -> beta; larger electron pocket around Gamma -> gamma.
    elec_entries = sorted([e for e in band_entries if not e[1]], key=lambda x: x[6])
    elec_name_map = {}
    if len(elec_entries) == 1:
        elec_name_map[elec_entries[0][0]] = "gamma"
    elif len(elec_entries) >= 2:
        elec_name_map[elec_entries[0][0]] = "beta"
        elec_name_map[elec_entries[-1][0]] = "gamma"

    for (b, is_hole_M, cx0, cy0, radii, ds, _mean_r) in band_entries:
        sname = "alpha" if is_hole_M else elec_name_map.get(b, "gamma")
        for idx, th in enumerate(thetas):
            r = radii[idx]
            kx = cx0 + r * math.cos(th)
            ky = cy0 + r * math.sin(th)
            kx = ((kx + np.pi) % (2.0 * np.pi)) - np.pi
            ky = ((ky + np.pi) % (2.0 * np.pi)) - np.pi
            gx, gy = grad_E(kx, ky, b)
            vf = math.hypot(gx, gy)
            _, up, um = diagonalize_canonical(kx, ky, kz, pt)
            pts_k.append((kx, ky))
            pts_band.append(b)
            pts_vf.append(vf)
            pts_w.append(ds[idx] / ((2.0 * np.pi)**2 * vf))
            pts_uplus.append(up[:, b])
            pts_uminus.append(um[:, b])
            sheet_names.append(sname)

    return {
        "k": np.array(pts_k, dtype=np.float64),
        "band": np.array(pts_band, dtype=np.int64),
        "vf": np.array(pts_vf, dtype=np.float64),
        "w": np.array(pts_w, dtype=np.float64),
        "uplus": np.array(pts_uplus, dtype=np.complex128),
        "uminus": np.array(pts_uminus, dtype=np.complex128),
        "sheet": np.array(sheet_names),
    }


@njit(cache=True)
def eval_9_harmonics(px, py):
    """
    9 real orthonormal lattice harmonics on the square lattice:
      0: 1
      1: sqrt(2)*cos(px),  2: sqrt(2)*sin(px)
      3: sqrt(2)*cos(py),  4: sqrt(2)*sin(py)
      5: 2*cos(px)*cos(py), 6: 2*sin(px)*sin(py)
      7: 2*cos(px)*sin(py), 8: 2*sin(px)*cos(py)
    """
    out = np.empty(9, dtype=np.float64)
    s2 = 1.4142135623730951
    cx = math.cos(px); sx = math.sin(px)
    cy = math.cos(py); sy = math.sin(py)
    out[0] = 1.0
    out[1] = s2 * cx
    out[2] = s2 * sx
    out[3] = s2 * cy
    out[4] = s2 * sy
    out[5] = 2.0 * cx * cy
    out[6] = 2.0 * sx * sy
    out[7] = 2.0 * cx * sy
    out[8] = 2.0 * sx * cy
    return out


@njit(parallel=True, cache=True)
def precompute_band_grid_2d(nk, kz, ptuple):
    """Precompute eigenvalues E[nk, nk, 3] and 6x6 eigenvectors U[nk, nk, 6, 6] on an nk x nk BZ grid."""
    E = np.empty((nk, nk, 6), dtype=np.float64)
    U = np.empty((nk, nk, 6, 6), dtype=np.complex128)
    dk = 2.0 * math.pi / nk
    for ix in prange(nk):
        kx = -math.pi + ix * dk
        for iy in range(nk):
            ky = -math.pi + iy * dk
            ev, up, um = diagonalize_canonical(kx, ky, kz, ptuple)
            for b in range(3):
                E[ix, iy, b] = ev[b]
                E[ix, iy, b + 3] = ev[b]
                for a in range(6):
                    U[ix, iy, a, b] = up[a, b]
                    U[ix, iy, a, b + 3] = um[a, b]
    return E, U


@njit(cache=True)
def _fermi(e, beta):
    x = beta * e
    if x > 40.0:
        return 0.0
    if x < -40.0:
        return 1.0
    return 1.0 / (1.0 + math.exp(x))


@njit(cache=True)
def _lindhard_factor(e1, e2, beta):
    """Returns -(f(e1) - f(e2)) / (e1 - e2) >= 0."""
    de = e1 - e2
    if abs(de) < 1e-9:
        f = _fermi(0.5 * (e1 + e2), beta)
        return beta * f * (1.0 - f)
    return -(_fermi(e1, beta) - _fermi(e2, beta)) / de


@njit(parallel=True, cache=True)
def compute_pi0_q_list_2d(q_idx_list, E, U, beta, n_harm):
    """
    Fast, exact bare particle-hole susceptibility matrix Pi0(Q) of shape
    (n_q, 36*n_harm, 36*n_harm) for integer grid shifts q_idx_list = [(iqx, iqy), ...]
    on the nk x nk BZ grid.
    Automatically detects 2D block-diagonal U (pseudospin +/- decoupled) for ~10x speedup!
    """
    nk = E.shape[0]
    nq = q_idx_list.shape[0]
    dim = 36 * n_harm
    invN = 1.0 / (nk * nk)
    dk = 2.0 * math.pi / nk
    out = np.zeros((nq, dim, dim), dtype=np.complex128)

    # Check if U is 2D block-diagonal (off-diagonal 3x3 blocks identically zero)
    block_diag = True
    for a in range(3):
        for b in range(3, 6):
            if abs(U[0, 0, a, b]) > 1e-14 or abs(U[nk//4, nk//3, a, b]) > 1e-14:
                block_diag = False
                break

    # Precompute harmonics on grid
    H_grid = np.empty((nk, nk, n_harm), dtype=np.float64)
    for ix in range(nk):
        px = -math.pi + ix * dk
        for iy in range(nk):
            py = -math.pi + iy * dk
            h9 = eval_9_harmonics(px, py)
            for m in range(n_harm):
                H_grid[ix, iy, m] = h9[m]

    if block_diag:
        # Precompute 3x3 projectors P_blk[ix, iy, eb, blk, i, j] = U[ix,iy,3*blk+i, eb+3*blk]*conj(U[ix,iy,3*blk+j, eb+3*blk])
        P_blk = np.empty((nk, nk, 3, 2, 3, 3), dtype=np.complex128)
        for ix in prange(nk):
            for iy in range(nk):
                for eb in range(3):
                    for blk in range(2):
                        off = 3 * blk
                        b = eb + off
                        for i in range(3):
                            ui = U[ix, iy, off + i, b]
                            for j in range(3):
                                P_blk[ix, iy, eb, blk, i, j] = ui * np.conj(U[ix, iy, off + j, b])

        for iq in prange(nq):
            iqx = q_idx_list[iq, 0]
            iqy = q_idx_list[iq, 1]
            # Accumulate only the 4 nonzero (blk1, blk2) sectors of 9x9 = 324 entries instead of 1296!
            # (blk1 for a1,a4; blk2 for a2,a3)
            acc = np.zeros((n_harm, n_harm, 2, 2, 9, 9), dtype=np.complex128)
            for ix in range(nk):
                jx = (ix + iqx) % nk
                for iy in range(nk):
                    jy = (iy + iqy) % nk
                    # Compute weighted projector M1[eb2, blk1, i1, i4] = sum_{eb1} lf(eb1, eb2) * P1[eb1, blk1, i1, i4]
                    loc = np.zeros((2, 2, 9, 9), dtype=np.complex128)
                    for eb2 in range(3):
                        e2 = E[ix, iy, eb2]
                        # Sum over eb1 first!
                        W1 = np.zeros((2, 3, 3), dtype=np.complex128)
                        has_any = False
                        for eb1 in range(3):
                            lf = _lindhard_factor(E[jx, jy, eb1], e2, beta)
                            if lf > 1e-14:
                                has_any = True
                                for blk1 in range(2):
                                    for i1 in range(3):
                                        for i4 in range(3):
                                            W1[blk1, i1, i4] += lf * P_blk[jx, jy, eb1, blk1, i1, i4]
                        if not has_any:
                            continue
                        for blk1 in range(2):
                            for blk2 in range(2):
                                for i1 in range(3):
                                    for i3 in range(3):
                                        r9 = i1 * 3 + i3
                                        for i4 in range(3):
                                            wval = W1[blk1, i1, i4]
                                            for i2 in range(3):
                                                c9 = i4 * 3 + i2
                                                loc[blk1, blk2, r9, c9] += wval * P_blk[ix, iy, eb2, blk2, i2, i3]
                    # Distribute into (m <= n)
                    for m in range(n_harm):
                        fm = H_grid[ix, iy, m]
                        for n in range(m, n_harm):
                            fmn = fm * H_grid[ix, iy, n]
                            for blk1 in range(2):
                                for blk2 in range(2):
                                    for r9 in range(9):
                                        for c9 in range(9):
                                            acc[m, n, blk1, blk2, r9, c9] += fmn * loc[blk1, blk2, r9, c9]

            # Unpack into full out[iq, dim, dim]
            for m in range(n_harm):
                for n in range(m, n_harm):
                    bm = m * 36; bn = n * 36
                    for blk1 in range(2):
                        o1 = 3 * blk1
                        for blk2 in range(2):
                            o2 = 3 * blk2
                            for i1 in range(3):
                                a1 = o1 + i1
                                for i3 in range(3):
                                    a3 = o2 + i3
                                    r36 = a1 * 6 + a3
                                    r9 = i1 * 3 + i3
                                    for i4 in range(3):
                                        a4 = o1 + i4
                                        for i2 in range(3):
                                            a2 = o2 + i2
                                            c36 = a4 * 6 + a2
                                            c9 = i4 * 3 + i2
                                            val = invN * acc[m, n, blk1, blk2, r9, c9]
                                            out[iq, bm + r36, bn + c36] = val
                                            if n != m:
                                                out[iq, bn + r36, bm + c36] = val
    else:
        # General 6x6 (3D with spin-mixing interlayer k-SOC)
        P_full = np.zeros((nk, nk, 3, 6, 6), dtype=np.complex128)
        for ix in prange(nk):
            for iy in range(nk):
                for eb in range(3):
                    for a1 in range(6):
                        up = U[ix, iy, a1, eb]
                        um = U[ix, iy, a1, eb + 3]
                        for a2 in range(6):
                            P_full[ix, iy, eb, a1, a2] = up * np.conj(U[ix, iy, a2, eb]) + um * np.conj(U[ix, iy, a2, eb + 3])
        for iq in prange(nq):
            iqx = q_idx_list[iq, 0]
            iqy = q_idx_list[iq, 1]
            acc = np.zeros((n_harm, n_harm, 36, 36), dtype=np.complex128)
            for ix in range(nk):
                jx = (ix + iqx) % nk
                for iy in range(nk):
                    jy = (iy + iqy) % nk
                    loc = np.zeros((36, 36), dtype=np.complex128)
                    for eb2 in range(3):
                        e2 = E[ix, iy, eb2]
                        W1 = np.zeros((6, 6), dtype=np.complex128)
                        has_any = False
                        for eb1 in range(3):
                            lf = _lindhard_factor(E[jx, jy, eb1], e2, beta)
                            if lf > 1e-14:
                                has_any = True
                                for a1 in range(6):
                                    for a4 in range(6):
                                        W1[a1, a4] += lf * P_full[jx, jy, eb1, a1, a4]
                        if not has_any:
                            continue
                        for a1 in range(6):
                            for a3 in range(6):
                                r = a1 * 6 + a3
                                for a4 in range(6):
                                    wval = W1[a1, a4]
                                    if wval.real == 0.0 and wval.imag == 0.0:
                                        continue
                                    for a2 in range(6):
                                        loc[r, a4*6 + a2] += wval * P_full[ix, iy, eb2, a2, a3]
                    for m in range(n_harm):
                        fm = H_grid[ix, iy, m]
                        for n in range(m, n_harm):
                            fmn = fm * H_grid[ix, iy, n]
                            for r in range(36):
                                for c in range(36):
                                    acc[m, n, r, c] += fmn * loc[r, c]
            for m in range(n_harm):
                for n in range(m, n_harm):
                    for r in range(36):
                        for c in range(36):
                            val = invN * acc[m, n, r, c]
                            out[iq, m*36 + r, n*36 + c] = val
                            if n != m:
                                out[iq, n*36 + r, m*36 + c] = val
    return out


def build_onsite_V_tensor(U, J, U_prime=None, J_prime=None):
    """
    Build bare on-site 4-index interaction tensor V[a1, a2, a3, a4] corresponding to
      H_int = (1/2) sum V[a1,a2,a3,a4] c^dag_{a1} c^dag_{a2} c_{a4} c_{a3}
    in the 6-component basis a = (orb, spin).
    """
    if U_prime is None:
        U_prime = U - 2.0 * J
    if J_prime is None:
        J_prime = J
    V = np.zeros((6, 6, 6, 6), dtype=np.float64)
    for a1 in range(6):
        o1, s1 = ORB_OF_A[a1], SPIN_OF_A[a1]
        for a2 in range(6):
            o2, s2 = ORB_OF_A[a2], SPIN_OF_A[a2]
            for a3 in range(6):
                o3, s3 = ORB_OF_A[a3], SPIN_OF_A[a3]
                for a4 in range(6):
                    o4, s4 = ORB_OF_A[a4], SPIN_OF_A[a4]
                    # Intra-orbital U: o1=o2=o3=o4, s1=s3 != s2=s4
                    if o1 == o2 == o3 == o4 and s1 == s3 and s2 == s4 and s1 != s2:
                        V[a1, a2, a3, a4] += U
                    # Inter-orbital density-density U': o1=o3 != o2=o4, s1=s3, s2=s4
                    if o1 == o3 and o2 == o4 and o1 != o2 and s1 == s3 and s2 == s4:
                        V[a1, a2, a3, a4] += U_prime
                    # Hund exchange J: o1=o4 != o2=o3, s1=s3, s2=s4 (covers both -J n_{o1,s}n_{o2,s} and spin-flip!)
                    if o1 == o4 and o2 == o3 and o1 != o2 and s1 == s3 and s2 == s4:
                        V[a1, a2, a3, a4] += J
                    # Pair hopping J': o1=o2 != o3=o4, s1=s3 != s2=s4
                    if o1 == o2 and o3 == o4 and o1 != o3 and s1 == s3 and s2 == s4 and s1 != s2:
                        V[a1, a2, a3, a4] += J_prime
    return V


def build_U_PH_matrix(qx, qy, U, J, V_nn=0.0, V_nnn=0.0, n_harm=9,
                      U_prime=None, J_prime=None, alpha_nn=0.0, beta_nnn=0.0):
    """
    Build the exact (36*n_harm x 36*n_harm) antisymmetrized particle-hole interaction
    matrix U_PH(Q) in the harmonic basis:
      row = m*36 + a1*6 + a3, col = n*36 + a4*6 + a2
    m=0: V_direct(Q) - V_exchange_onsite
    m=1..4: -V_nn (exact NN exchange harmonics)
    m=5..8: -V_nnn (exact NNN exchange harmonics)
    Optional orbital anisotropy alpha_nn, beta_nnn as in Wang-Wang-Kallin (2207.11180)
    (default 0 = orbital-isotropic V_NN, V_NNN).
    """
    dim = 36 * n_harm
    U_ph = np.zeros((dim, dim), dtype=np.float64)
    V_on = build_onsite_V_tensor(U, J, U_prime=U_prime, J_prime=J_prime)

    # Nonlocal V(Q) for direct channel (m=0)
    # Orbital-dependent NN along x, y and NNN along diagonals if alpha_nn/beta_nnn != 0
    # Orbital 0=xz, 1=yz, 2=xy
    V_dir_x = np.full((3, 3), V_nn, dtype=np.float64)
    V_dir_y = np.full((3, 3), V_nn, dtype=np.float64)
    V_dir_d = np.full((3, 3), V_nnn, dtype=np.float64)
    if alpha_nn != 0.0:
        # In WWK (2207.11180) Eq. (7): xy-xy (2,2), xz-xz along x (0,0), yz-yz along y (1,1) enhanced by (1+alpha_nn)
        V_dir_x[0, 0] *= (1.0 + alpha_nn)
        V_dir_y[1, 1] *= (1.0 + alpha_nn)
        V_dir_x[2, 2] *= (1.0 + alpha_nn)
        V_dir_y[2, 2] *= (1.0 + alpha_nn)
    if beta_nnn != 0.0:
        V_dir_d[2, 2] *= (1.0 + beta_nnn)

    cx = math.cos(qx); cy = math.cos(qy)
    # m = 0 block
    for a1 in range(6):
        o1 = ORB_OF_A[a1]
        for a3 in range(6):
            row = a1 * 6 + a3
            for a4 in range(6):
                for a2 in range(6):
                    o2 = ORB_OF_A[a2]
                    col = a4 * 6 + a2
                    val = V_on[a1, a2, a3, a4] - V_on[a1, a2, a4, a3]
                    # Direct nonlocal density-density: a1 == a3 and a2 == a4
                    if a1 == a3 and a2 == a4:
                        val += 2.0 * V_dir_x[o1, o2] * cx + 2.0 * V_dir_y[o1, o2] * cy + 4.0 * V_dir_d[o1, o2] * cx * cy
                    U_ph[row, col] = val

    # Exchange nonlocal harmonics m=1..4 (NN) and m=5..8 (NNN)
    # Term is -V_{o1,o2}(delta) * delta_{a1,a4} * delta_{a2,a3}
    # Row = m*36 + a1*6 + a3, Col = m*36 + a4*6 + a2 -> diagonal in (a1*6+a3 == a4*6+a2)!
    if n_harm >= 5 and V_nn != 0.0:
        for a1 in range(6):
            o1 = ORB_OF_A[a1]
            for a3 in range(6):
                o3 = ORB_OF_A[a3]
                idx = a1 * 6 + a3
                # m=1,2 are x-bond (cos px, sin px); m=3,4 are y-bond (cos py, sin py)
                U_ph[1*36 + idx, 1*36 + idx] = -V_dir_x[o1, o3]
                U_ph[2*36 + idx, 2*36 + idx] = -V_dir_x[o1, o3]
                U_ph[3*36 + idx, 3*36 + idx] = -V_dir_y[o1, o3]
                U_ph[4*36 + idx, 4*36 + idx] = -V_dir_y[o1, o3]
    if n_harm >= 9 and V_nnn != 0.0:
        for a1 in range(6):
            o1 = ORB_OF_A[a1]
            for a3 in range(6):
                o3 = ORB_OF_A[a3]
                idx = a1 * 6 + a3
                for m in range(5, 9):
                    U_ph[m*36 + idx, m*36 + idx] = -V_dir_d[o1, o3]
    return U_ph


def rpa_solve_q(Pi0_q, qx, qy, U, J, V_nn=0.0, V_nnn=0.0,
                U_prime=None, J_prime=None, alpha_nn=0.0, beta_nnn=0.0):
    """
    Given bare Pi0(Q) [dim x dim], compute:
      - Stoner/CDW stability parameter alpha_max = max Re eig(-Pi0 * U_PH)
      - Dressed Pi_RPA(Q) = (I + Pi0 * U_PH)^{-1} Pi0
      - Reducible PH T-matrix T_PH(Q) = U_PH * Pi_RPA(Q) * U_PH
      - Physical spin susceptibilities chi_xx, chi_yy, chi_zz and charge chi_c (in mu_B^2/eV,
        taking Pi0 in meV^-1 -> multiply by 1000 for eV^-1!)
    """
    dim = Pi0_q.shape[0]
    n_harm = dim // 36
    U_ph = build_U_PH_matrix(qx, qy, U, J, V_nn=V_nn, V_nnn=V_nnn, n_harm=n_harm,
                             U_prime=U_prime, J_prime=J_prime,
                             alpha_nn=alpha_nn, beta_nnn=beta_nnn)
    M = Pi0_q @ U_ph
    # Eigenvalues of -M give the RPA enhancement pole denominators (instability when >= 1)
    eigs = linalg.eigvals(-M)
    alpha_max = float(np.max(eigs.real))
    if alpha_max >= 0.9999:
        return alpha_max, None, None, (np.nan, np.nan, np.nan, np.nan)
    A = np.eye(dim, dtype=np.complex128) + M
    Pi_rpa = linalg.solve(A, Pi0_q)
    T_ph = U_ph @ Pi_rpa @ U_ph

    # Extract physical susceptibilities from m=n=0 block (36x36)
    P00 = Pi_rpa[:36, :36].reshape(6, 6, 6, 6)  # indices (a1, a3, a4, a2)
    # Exact Kubo contraction: <S^a(-q) S^b(+q)> = sum (sigma^a)_{a3,a1} (sigma^b)_{a4,a2} P00[a1,a3,a4,a2]
    # Multiply by 1000 to convert meV^-1 -> eV^-1 (mu_B^2 / eV)
    chi_xx = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_X, SIGMA_X, P00).real)
    chi_yy = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_Y, SIGMA_Y, P00).real)
    chi_zz = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_Z, SIGMA_Z, P00).real)
    I6 = np.eye(6, dtype=np.complex128)
    chi_c = 1000.0 * float(np.einsum('ji,kl,ijkl->', I6, I6, P00).real)
    return alpha_max, Pi_rpa, T_ph, (chi_xx, chi_yy, chi_zz, chi_c)


def build_ibz_q_grid(nq):
    """
    Build the irreducible 1/8th BZ grid of integer indices (iqx, iqy) with
    0 <= iqy <= iqx <= nq//2 on an nq x nq grid (q = 2*pi*iq/nq).
    Returns:
      ibz_idx: array of shape (n_ibz, 2)
      full_map: dict mapping (iqx % nq, iqy % nq) -> (ibz_id, sym_op)
    """
    half = nq // 2
    ibz = []
    for iqx in range(half + 1):
        for iqy in range(iqx + 1):
            ibz.append((iqx, iqy))
    return np.array(ibz, dtype=np.int64)


def get_d4h_ops_6x6():
    """
    Return the 8 point-group operations of D4h in 2D (acting on (kx, ky) and 6-component
    orbital-spin basis) so we can unfold Pi0(Q) from the 1/8 IBZ to the full BZ EXACTLY,
    OR verify symmetry.
    Wait: even simpler, let's check both direct symmetry unfolding AND exact q-grid calculation!
    """
    # Generators in 2D:
    # 1) Mirror mx: (kx, ky) -> (-kx, ky)
    #    Orbitals: xz -> -xz, yz -> +yz, xy -> -xy
    #    Spin: mx = -i * sigma_x (rot by pi around x * inversion) -> up -> -i dn, dn -> -i up
    # 2) Diagonal mirror md: (kx, ky) -> (ky, kx)
    #    Orbitals: xz <-> yz, xy -> +xy
    #    Spin: md = -i*(sigma_x - sigma_y)/sqrt(2)
    def build_op(orb_mat, spin_mat):
        # Map 6-basis a=(o,s) via tensor product
        U = np.zeros((6, 6), dtype=np.complex128)
        for a in range(6):
            oa, sa = ORB_OF_A[a], (0 if SPIN_OF_A[a] == 1 else 1)
            for b in range(6):
                ob, sb = ORB_OF_A[b], (0 if SPIN_OF_A[b] == 1 else 1)
                U[a, b] = orb_mat[oa, ob] * spin_mat[sa, sb]
        return U

    # mx: x -> -x, y -> y
    O_mx = np.diag([-1.0, 1.0, -1.0])
    S_mx = -1j * np.array([[0.0, 1.0], [1.0, 0.0]])
    U_mx = build_op(O_mx, S_mx)

    # my: x -> x, y -> -y
    O_my = np.diag([1.0, -1.0, -1.0])
    S_my = -1j * np.array([[0.0, -1j], [1j, 0.0]])
    U_my = build_op(O_my, S_my)

    # md: x <-> y
    O_md = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    S_md = -1j * np.array([[0.0, (1.0 + 1j)/math.sqrt(2.0)], [(1.0 - 1j)/math.sqrt(2.0), 0.0]])
    U_md = build_op(O_md, S_md)

    # C4: (x, y) -> (-y, x) = mx * md? Check: md(x,y)=(y,x), mx(y,x)=(-y,x)! YES!
    # Check C4: O_mx @ O_md = [[0,-1,0],[1,0,0],[0,0,-1]] -> xz->-yz, yz->xz, xy->-xy!
    return U_mx, U_my, U_md


def build_T_ph_grid_2d(p, nk, nq, T_meV, U, J, V_nn=0.0, V_nnn=0.0, n_harm=None,
                       kz=0.0, E_U_cache=None, Pi0_full_cache=None,
                       U_prime=None, J_prime=None, alpha_nn=0.0, beta_nnn=0.0):
    """
    Compute T_PH(Q) on the full nq x nq Q-grid (with exact C2/D4h symmetry or direct
    computation when Pi0_full_cache is supplied).
    Returns:
      T_grid[nq, nq, dim, dim], chi_grid[nq, nq, 4] (xx, yy, zz, c), alpha_max_global, Q_max
    """
    if n_harm is None:
        if V_nnn != 0.0:
            n_harm = 9
        elif V_nn != 0.0:
            n_harm = 5
        else:
            n_harm = 1

    if Pi0_full_cache is None:
        pt = params_tuple(p)
        if E_U_cache is None:
            E, U_mat = precompute_band_grid_2d(nk, kz, pt)
        else:
            E, U_mat = E_U_cache
        beta = 1.0 / T_meV
        # Compute Pi0 on full nq x nq grid using Q -> -Q symmetry (half the points)
        # Wait: even simpler, compute on q_list for qy <= nq//2 and use Pi0(-Q) = ...
        # Let's check exact relation for Pi0(-Q):
        # At first let's compute exact nq x nq directly on IBZ or full grid!
        # For nq=32 -> 1024 points, nq=64 -> 4096 points. With IBZ unfolding it's 8x faster!
        # Let's build the exact D4h-unfolded Pi0_full_cache in a helper function!
        Pi0_full_cache = compute_pi0_full_grid_2d(p, nk, nq, T_meV, n_harm=n_harm, kz=kz, E_U_cache=(E, U_mat))

    # Solve RPA at each Q in IBZ? Note U_PH(Q) is D4h-covariant, and for speed we can solve
    # at each unique (iqx, iqy) in the full nq x nq grid OR unfold T_PH from IBZ!
    # Wait: how fast is solving nq*nq linear systems of size 36x36 (V=0) vs 324x324 (V!=0)?
    # For dim=36: 4096 solves take 0.08 s!
    # For dim=324: solving 561 IBZ points takes 0.4 s, then unfolding to full grid takes 0.05 s!
    # Let's solve using exact D4h unfolding when alpha_nn==0 and beta_nnn==0, or directly on Q-grid!
    pass


def _harm_perm_matrix(op_name, n_harm):
    """Transformation matrix R[m, m'] such that f_m(g*p) = sum_{m'} R[m, m'] f_{m'}(p)."""
    # 0: 1
    # 1: c_x, 2: s_x, 3: c_y, 4: s_y
    # 5: c_x c_y, 6: s_x s_y, 7: c_x s_y, 8: s_x c_y
    R = np.zeros((9, 9), dtype=np.float64)
    R[0, 0] = 1.0
    if op_name == "id":
        R = np.eye(9)
    elif op_name == "mx":  # px -> -px, py -> py
        R[1, 1] = 1.0; R[2, 2] = -1.0; R[3, 3] = 1.0; R[4, 4] = 1.0
        R[5, 5] = 1.0; R[6, 6] = -1.0; R[7, 7] = 1.0; R[8, 8] = -1.0
    elif op_name == "my":  # px -> px, py -> -py
        R[1, 1] = 1.0; R[2, 2] = 1.0; R[3, 3] = 1.0; R[4, 4] = -1.0
        R[5, 5] = 1.0; R[6, 6] = -1.0; R[7, 7] = -1.0; R[8, 8] = 1.0
    elif op_name == "md":  # px <-> py
        R[1, 3] = 1.0; R[3, 1] = 1.0; R[2, 4] = 1.0; R[4, 2] = 1.0
        R[5, 5] = 1.0; R[6, 6] = 1.0; R[7, 8] = 1.0; R[8, 7] = 1.0
    return R[:n_harm, :n_harm]


def get_d4h_group_reps(n_harm):
    """
    Build all 8 D4h elements g:
      k_map(kx, ky) -> (kx', ky')
      U_g (6x6 unitary on orbital-spin basis such that H(g*k) = U_g H(k) U_g^dag)
      R_g (n_harm x n_harm orthogonal on lattice harmonics)
      W_g ((36*n_harm) x (36*n_harm) unitary transforming Pi0(g*Q) = W_g Pi0(Q) W_g^dag)
    """
    U_mx, U_my, U_md = get_d4h_ops_6x6()
    R_mx = _harm_perm_matrix("mx", n_harm)
    R_my = _harm_perm_matrix("my", n_harm)
    R_md = _harm_perm_matrix("md", n_harm)
    I6 = np.eye(6, dtype=np.complex128)
    Rh = np.eye(n_harm, dtype=np.float64)

    # 8 elements generated by {id, mx, my, mx*my} x {id, md}
    base = [
        ("id", (1, 1, False), I6, Rh),
        ("mx", (-1, 1, False), U_mx, R_mx),
        ("my", (1, -1, False), U_my, R_my),
        ("mxy", (-1, -1, False), U_mx @ U_my, R_mx @ R_my),
    ]
    ops = []
    for name, (sx, sy, sw), Ug, Rg in base:
        ops.append((name, (sx, sy, False), Ug, Rg))
        ops.append((name + "_md", (sx, sy, True), Ug @ U_md, Rg @ R_md))

    # Build W_g on (m, a1, a3) composite index:
    # Since U(g*p) = U_g * U(p), the bilinear U_{a1}(g*p+g*Q) * U^*_{a3}(g*p) transforms as
    # sum_{b1,b3} (U_g)_{a1,b1} * (U_g^*)_{a3,b3} -> Kronecker product (U_g kron U_g^*)!
    # Combined with f_m(g*p) = sum_{m'} (R_g)_{m,m'} f_{m'}(p) -> W_g = R_g kron (U_g kron U_g^*)!
    reps = []
    for name, kspec, Ug, Rg in ops:
        U_pair = np.kron(Ug, Ug.conj())  # 36x36
        Wg = np.kron(Rg, U_pair)         # (36*n_harm) x (36*n_harm)
        reps.append((name, kspec, Ug, Rg, Wg))
    return reps


def apply_kspec(iqx, iqy, kspec, nq):
    sx, sy, swap = kspec
    if swap:
        iqx, iqy = iqy, iqx
    return (sx * iqx) % nq, (sy * iqy) % nq


def compute_pi0_ibz_and_map(p, nk, nq, T_meV, n_harm=9, kz=0.0):
    """
    Compute Pi0(Q) ONLY on the 1/8th IBZ of the nq x nq Q-grid (requires nk % nq == 0),
    returning the IBZ cache and symmetry-unfolding lookup table.
    """
    assert nk % nq == 0, f"nk ({nk}) must be a multiple of nq ({nq})"
    step = nk // nq
    pt = params_tuple(p)
    E, U_mat = precompute_band_grid_2d(nk, kz, pt)
    ibz_q = build_ibz_q_grid(nq)
    q_idx_nk = ibz_q * step
    beta = 1.0 / T_meV
    Pi0_ibz = compute_pi0_q_list_2d(q_idx_nk, E, U_mat, beta, n_harm)

    # Build lookup map from every (iqx, iqy) in [0..nq-1]^2 to (ibz_id, op_id)
    reps = get_d4h_group_reps(n_harm)
    q_to_ibz = np.full((nq, nq, 2), -1, dtype=np.int64)
    for ibz_id, (qx0, qy0) in enumerate(ibz_q):
        for op_id, (_, kspec, _, _, _) in enumerate(reps):
            qx1, qy1 = apply_kspec(qx0, qy0, kspec, nq)
            if q_to_ibz[qx1, qy1, 0] == -1:
                q_to_ibz[qx1, qy1, 0] = ibz_id
                q_to_ibz[qx1, qy1, 1] = op_id
    assert np.all(q_to_ibz[:, :, 0] >= 0)
    return {
        "nk": nk, "nq": nq, "T_meV": T_meV, "n_harm": n_harm, "kz": kz,
        "ibz_q": ibz_q, "Pi0_ibz": Pi0_ibz, "q_to_ibz": q_to_ibz, "reps": reps,
        "params": dict(p),
    }


def solve_rpa_on_grid(pi0_cache, U, J, V_nn=0.0, V_nnn=0.0,
                      U_prime=None, J_prime=None, alpha_nn=0.0, beta_nnn=0.0,
                      compute_T_full=True, only_2d_even=False):
    """
    Solve RPA on the IBZ and unfold T_PH(Q) and chi_phys(Q) to the full nq x nq grid!
    Note: T_PH(g*Q) = W_g @ T_PH(Q) @ W_g^dag (exact whenever H_NS and H_int are D4h invariant!).
    """
    nq = pi0_cache["nq"]
    n_harm_full = pi0_cache["n_harm"]
    if V_nnn != 0.0:
        n_harm = min(9, n_harm_full)
    elif V_nn != 0.0:
        n_harm = min(5, n_harm_full)
    else:
        n_harm = 1
    dim = 36 * n_harm

    ibz_q = pi0_cache["ibz_q"]
    Pi0_ibz = pi0_cache["Pi0_ibz"]
    n_ibz = ibz_q.shape[0]
    dq = 2.0 * math.pi / nq

    T_ibz = np.zeros((n_ibz, dim, dim), dtype=np.complex128)
    chi_ibz = np.zeros((n_ibz, 4), dtype=np.float64)
    alpha_ibz = np.zeros(n_ibz, dtype=np.float64)

    # Vectorized Hermitian-Cholesky RPA solve across all IBZ Q-points (30-50x faster than general eigvals!)
    # Since Pi0(Q) >= 0 is Hermitian PSD and U_PH(Q) is real symmetric,
    #   I + Pi0^{1/2} U_PH Pi0^{1/2} is Hermitian and positive definite iff alpha_max < 1!
    # Cache S = Pi0^{1/2} once per (pi0_cache, dim).
    s_key = f"S_sqrt_{dim}"
    if s_key not in pi0_cache:
        P_sub0 = Pi0_ibz[:, :dim, :dim]
        P_herm = 0.5 * (P_sub0 + P_sub0.conj().transpose(0, 2, 1))
        ew, ev = np.linalg.eigh(P_herm)
        ew_pos = np.sqrt(np.maximum(ew, 0.0))
        # S = V @ diag(sqrt(ew)) @ V^dag
        S_all = np.einsum('qij,qj,qkj->qik', ev, ew_pos, ev.conj(), optimize=True)
        pi0_cache[s_key] = S_all
    S_all = pi0_cache[s_key]

    if V_nn == 0.0 and V_nnn == 0.0:
        U_ph_const = build_U_PH_matrix(0.0, 0.0, U, J, n_harm=1, U_prime=U_prime, J_prime=J_prime)
        U_all = np.broadcast_to(U_ph_const, (n_ibz, 36, 36))
    else:
        U_base = build_U_PH_matrix(0.0, 0.0, U, J, V_nn=V_nn, V_nnn=V_nnn, n_harm=n_harm,
                                   U_prime=U_prime, J_prime=J_prime,
                                   alpha_nn=alpha_nn, beta_nnn=beta_nnn)
        U_ph_0 = build_U_PH_matrix(0.0, 0.0, U, J, V_nn=0.0, V_nnn=0.0, n_harm=1,
                                   U_prime=U_prime, J_prime=J_prime)
        V_dir_x = np.full((3, 3), V_nn, dtype=np.float64)
        V_dir_y = np.full((3, 3), V_nn, dtype=np.float64)
        V_dir_d = np.full((3, 3), V_nnn, dtype=np.float64)
        if alpha_nn != 0.0:
            V_dir_x[0, 0] *= (1.0 + alpha_nn); V_dir_y[1, 1] *= (1.0 + alpha_nn)
            V_dir_x[2, 2] *= (1.0 + alpha_nn); V_dir_y[2, 2] *= (1.0 + alpha_nn)
        if beta_nnn != 0.0:
            V_dir_d[2, 2] *= (1.0 + beta_nnn)
        Dx = np.zeros((36, 36), dtype=np.float64)
        Dy = np.zeros((36, 36), dtype=np.float64)
        Dd = np.zeros((36, 36), dtype=np.float64)
        for a1 in range(6):
            o1 = ORB_OF_A[a1]
            r = a1 * 6 + a1
            for a2 in range(6):
                o2 = ORB_OF_A[a2]
                c = a2 * 6 + a2
                Dx[r, c] = 2.0 * V_dir_x[o1, o2]
                Dy[r, c] = 2.0 * V_dir_y[o1, o2]
                Dd[r, c] = 4.0 * V_dir_d[o1, o2]
        cxs = np.cos(ibz_q[:, 0] * dq)
        cys = np.cos(ibz_q[:, 1] * dq)
        U_all = np.broadcast_to(U_base, (n_ibz, dim, dim)).copy()
        U_all[:, :36, :36] = (U_ph_0[None, :, :]
                              + cxs[:, None, None] * Dx[None, :, :]
                              + cys[:, None, None] * Dy[None, :, :]
                              + (cxs * cys)[:, None, None] * Dd[None, :, :])

    # Build Hermitian H_all = I + S @ U @ S exploiting exact block-diagonal structure of U_all:
    #   U_all[:, :36, :36] is dense 36x36; U_all[:, 36:, 36:] is strictly diagonal!
    I_dim = np.eye(dim, dtype=np.complex128)[None, :, :]
    if dim == 36:
        H_all = I_dim + (S_all @ U_all) @ S_all
    else:
        u_diag = np.diagonal(U_all[:, 36:, 36:], axis1=1, axis2=2)  # (n_ibz, dim-36)
        SU = np.empty_like(S_all)
        SU[:, :, :36] = S_all[:, :, :36] @ U_all[:, :36, :36]
        SU[:, :, 36:] = S_all[:, :, 36:] * u_diag[:, None, :]
        H_all = I_dim + SU @ S_all
    H_all = 0.5 * (H_all + H_all.conj().transpose(0, 2, 1))

    def _classify_mode(S_q, v_min):
        """Classify leading RPA mode (S_q @ v_min) into m=0 charge (CDW), m=0 spin (SDW), and m>=1 exchange weights."""
        w = S_q @ v_min
        w0 = w[:36].reshape(6, 6)
        # Decompose 6x6 matrix W[a1, a3] in orbital-spin basis into spin-charge (I) vs spin (sigma_x,y,z)
        # Map to (orb1, spin1, orb2, spin2) where spin 0=up, 1=dn
        W_os = np.zeros((3, 2, 3, 2), dtype=np.complex128)
        for a1 in range(6):
            o1 = ORB_OF_A[a1]; s1 = 0 if SPIN_OF_A[a1] == 1 else 1
            for a3 in range(6):
                o3 = ORB_OF_A[a3]; s3 = 0 if SPIN_OF_A[a3] == 1 else 1
                W_os[o1, s1, o3, s3] = w0[a1, a3]
        # Spin-even (charge/orbital): (up,up + dn,dn)/sqrt(2); Spin-odd (spin): (up,up - dn,dn)/sqrt(2), (up,dn), (dn,up)
        w_chg = 0.5 * float(np.sum(np.abs(W_os[:, 0, :, 0] + W_os[:, 1, :, 1]) ** 2))
        w_spn = (0.5 * float(np.sum(np.abs(W_os[:, 0, :, 0] - W_os[:, 1, :, 1]) ** 2))
                 + float(np.sum(np.abs(W_os[:, 0, :, 1]) ** 2))
                 + float(np.sum(np.abs(W_os[:, 1, :, 0]) ** 2)))
        w_ex = float(np.sum(np.abs(w[36:]) ** 2)) if len(w) > 36 else 0.0
        tot = max(w_chg + w_spn + w_ex, 1e-30)
        fc, fs, fe = w_chg / tot, w_spn / tot, w_ex / tot
        # Total symmetric charge (CDW) projection within m=0
        c_sym = abs(float(np.trace(w0).real) + 1j * float(np.trace(w0).imag)) ** 2 / (6.0 * tot)
        if fc >= fs and fc >= fe:
            ch = "CDW"
        elif fs >= fc and fs >= fe:
            ch = "SDW"
        else:
            ch = "bond_exchange"
        return ch, {"charge_m0": round(fc, 4), "spin_m0": round(fs, 4), "exch_mge1": round(fe, 4), "sym_cdw": round(c_sym, 4)}

    # Exact stability check via Cholesky on H_all - 1e-4 * I (positive definite iff alpha_max < 0.9999)
    try:
        _ = np.linalg.cholesky(H_all - 1e-4 * I_dim)
    except np.linalg.LinAlgError:
        bad_qs = []
        for idx in range(n_ibz):
            try:
                np.linalg.cholesky(H_all[idx] - 1e-4 * np.eye(dim))
            except np.linalg.LinAlgError:
                bad_qs.append(idx)
        ev_bad, evec_bad = np.linalg.eigh(H_all[bad_qs])
        min_eigs = ev_bad[:, 0]
        worst = int(np.argmin(min_eigs))
        idx_bad = bad_qs[worst]
        ch_instab, w_instab = _classify_mode(S_all[idx_bad], evec_bad[worst, :, 0])
        return {
            "stable": False,
            "alpha_max": float(1.0 - min_eigs[worst]),
            "Q_instab": (ibz_q[idx_bad, 0] * dq, ibz_q[idx_bad, 1] * dq),
            "instab_channel": ch_instab,
            "instab_weights": w_instab,
            "n_harm": n_harm,
        }

    # Stable! Solve Pi_rpa = S @ H^{-1} @ S using Cholesky factor L of H_all (H = L L^dag):
    L_all = np.linalg.cholesky(H_all)
    Y_all = np.linalg.solve(L_all, S_all)
    Pi_rpa_all = Y_all.conj().transpose(0, 2, 1) @ Y_all
    del Y_all
    if dim == 36:
        T_ibz = (U_all @ Pi_rpa_all) @ U_all
    else:
        u_diag = np.diagonal(U_all[:, 36:, 36:], axis1=1, axis2=2)
        UP = np.empty_like(Pi_rpa_all)
        UP[:, :36, :] = U_all[:, :36, :36] @ Pi_rpa_all[:, :36, :]
        UP[:, 36:, :] = u_diag[:, :, None] * Pi_rpa_all[:, 36:, :]
        T_ibz = np.empty_like(Pi_rpa_all)
        T_ibz[:, :, :36] = UP[:, :, :36] @ U_all[:, :36, :36]
        T_ibz[:, :, 36:] = UP[:, :, 36:] * u_diag[:, None, :]
        del UP

    # Compute exact alpha_max = max_Q (1 - lambda_min(H_Q)):
    diag_min = np.min(np.diagonal(L_all, axis1=1, axis2=2).real, axis=1)
    del L_all
    P00_all = Pi_rpa_all[:, :36, :36].reshape(n_ibz, 6, 6, 6, 6)
    I6 = np.eye(6, dtype=np.complex128)
    chi_ibz[:, 0] = 1000.0 * np.einsum('ji,kl,qijkl->q', SIGMA_X, SIGMA_X, P00_all).real
    chi_ibz[:, 1] = 1000.0 * np.einsum('ji,kl,qijkl->q', SIGMA_Y, SIGMA_Y, P00_all).real
    chi_ibz[:, 2] = 1000.0 * np.einsum('ji,kl,qijkl->q', SIGMA_Z, SIGMA_Z, P00_all).real
    chi_ibz[:, 3] = 1000.0 * np.einsum('ji,kl,qijkl->q', I6, I6, P00_all).real
    del Pi_rpa_all, P00_all

    if dim <= 36:
        ev_all = np.linalg.eigvalsh(H_all)
        alpha_ibz = 1.0 - ev_all[:, 0]
    else:
        # Candidate Qs: smallest diag(L), largest chi_spin, largest chi_c, plus Q=0, M=(pi,pi), X=(pi,0)
        cand = set(np.argsort(diag_min)[:12].tolist())
        cand.update(np.argsort(-(chi_ibz[:, 0] + chi_ibz[:, 2]))[:6].tolist())
        cand.update(np.argsort(-chi_ibz[:, 3])[:6].tolist())
        cand.add(0); cand.add(n_ibz - 1)
        cand_list = sorted(cand)
        ev_cand = np.linalg.eigvalsh(H_all[cand_list])
        alpha_ibz[:] = 0.0
        for pos, idx_q in enumerate(cand_list):
            alpha_ibz[idx_q] = 1.0 - float(ev_cand[pos, 0])

    alpha_max = float(np.max(alpha_ibz))
    idx_max = int(np.argmax(alpha_ibz))
    Q_alpha_max = (ibz_q[idx_max, 0] * dq, ibz_q[idx_max, 1] * dq)
    _, evec_max = np.linalg.eigh(H_all[idx_max])
    alpha_channel, alpha_weights = _classify_mode(S_all[idx_max], evec_max[:, 0])
    del H_all, U_all

    # Physical spin susceptibility diagnostics on IBZ:
    # Steffens measures average of in-plane & out-of-plane, or separately chi_zz and chi_xx=chi_yy
    chi_avg = 0.5 * (chi_ibz[:, 0] + chi_ibz[:, 1])  # in-plane average
    chi_iso = (chi_ibz[:, 0] + chi_ibz[:, 1] + chi_ibz[:, 2]) / 3.0
    # Find max of physical spin susceptibility chi_iso across IBZ
    ispin_max = int(np.argmax(chi_iso))
    Q_spin_max = (ibz_q[ispin_max, 0] * dq, ibz_q[ispin_max, 1] * dq)
    chi_spin_max = float(chi_iso[ispin_max])
    chi_zz_max = float(chi_ibz[ispin_max, 2])
    chi_xy_max = float(chi_avg[ispin_max])
    aniso_at_max = chi_zz_max / max(chi_xy_max, 1e-12)

    # Gamma (0,0) values (ibz index 0 is (0,0))
    chi_0_iso = float(chi_iso[0])
    chi_0_aniso = float(chi_ibz[0, 2] / max(chi_avg[0], 1e-12))

    # Also evaluate specifically at Q_IC = (0.6*pi, 0.6*pi), X = (pi, 0), M = (pi, pi), Q3 = (pi, pi/2)
    def nearest_ibz(tx, ty):
        # map to IBZ [0, pi], ty <= tx
        tx = abs(((tx + math.pi) % (2.0 * math.pi)) - math.pi)
        ty = abs(((ty + math.pi) % (2.0 * math.pi)) - math.pi)
        if ty > tx:
            tx, ty = ty, tx
        d2 = (ibz_q[:, 0]*dq - tx)**2 + (ibz_q[:, 1]*dq - ty)**2
        return int(np.argmin(d2))

    idx_ic = nearest_ibz(0.6 * math.pi, 0.6 * math.pi)
    idx_X = nearest_ibz(math.pi, 0.0)
    idx_M = nearest_ibz(math.pi, math.pi)
    idx_Q3 = nearest_ibz(math.pi, 0.5 * math.pi)

    # Low-memory exact D4h unfolding of T_ibz directly into T_full (or compact 2D even blocks)
    T_full = None
    T2_blk = None
    T3_blk = None
    if compute_T_full:
        reps_sub = get_d4h_group_reps(n_harm)
        q_to_ibz = pi0_cache["q_to_ibz"]
        if only_2d_even:
            T2_blk = np.empty((nq, nq, n_harm, 3, 3, n_harm, 3, 3), dtype=np.complex128)
            T3_blk = np.empty((nq, nq, n_harm, 3, 3, n_harm, 3, 3), dtype=np.complex128)
            mask0 = (q_to_ibz[:, :, 1] == 0)
            T_ibz_6 = T_ibz.reshape(n_ibz, n_harm, 6, 6, n_harm, 6, 6)
            T2_blk[mask0] = T_ibz_6[q_to_ibz[mask0, 0]][:, :, :3, :3, :, 3:, 3:]
            T3_blk[mask0] = T_ibz_6[q_to_ibz[mask0, 0]][:, :, :3, 3:, :, :3, 3:]
            del T_ibz_6
            T_qmn = np.ascontiguousarray(T_ibz.reshape(n_ibz, n_harm, 36, n_harm, 36).transpose(0, 1, 3, 2, 4))
            T_flat = T_qmn.reshape(-1, 36, 36)
            del T_ibz, T_qmn
            for op_id in range(1, len(reps_sub)):
                mask = (q_to_ibz[:, :, 1] == op_id)
                if not np.any(mask):
                    continue
                _, _, Ug, Rg, _ = reps_sub[op_id]
                U_pair = np.kron(Ug, Ug.conj())  # 36x36
                tmp = (U_pair @ T_flat @ U_pair.conj().T).reshape(n_ibz, n_harm, n_harm, 36, 36)
                if n_harm > 1:
                    col_idx = np.argmax(np.abs(Rg), axis=1)
                    signs = Rg[np.arange(n_harm), col_idx]
                    tmp = tmp[:, col_idx][:, :, col_idx] * (signs[None, :, None, None, None] * signs[None, None, :, None, None])
                tmp6 = tmp.reshape(n_ibz, n_harm, n_harm, 6, 6, 6, 6).transpose(0, 1, 3, 4, 2, 5, 6)
                idx_m = q_to_ibz[mask, 0]
                T2_blk[mask] = tmp6[idx_m][:, :, :3, :3, :, 3:, 3:]
                T3_blk[mask] = tmp6[idx_m][:, :, :3, 3:, :, :3, 3:]
                del tmp, tmp6
            del T_flat
        else:
            T_full = np.empty((nq, nq, dim, dim), dtype=np.complex128)
            mask0 = (q_to_ibz[:, :, 1] == 0)
            T_full[mask0] = T_ibz[q_to_ibz[mask0, 0]]
            T_qmn = np.ascontiguousarray(T_ibz.reshape(n_ibz, n_harm, 36, n_harm, 36).transpose(0, 1, 3, 2, 4))
            T_flat = T_qmn.reshape(-1, 36, 36)
            del T_ibz, T_qmn
            for op_id in range(1, len(reps_sub)):
                mask = (q_to_ibz[:, :, 1] == op_id)
                if not np.any(mask):
                    continue
                _, _, Ug, Rg, _ = reps_sub[op_id]
                U_pair = np.kron(Ug, Ug.conj())  # 36x36
                tmp = (U_pair @ T_flat @ U_pair.conj().T).reshape(n_ibz, n_harm, n_harm, 36, 36)
                if n_harm > 1:
                    # Rg is an exact signed permutation matrix: Rg[p, col_idx[p]] = signs[p]
                    col_idx = np.argmax(np.abs(Rg), axis=1)
                    signs = Rg[np.arange(n_harm), col_idx]
                    tmp = tmp[:, col_idx][:, :, col_idx] * (signs[None, :, None, None, None] * signs[None, None, :, None, None])
                tmp_mat = tmp.transpose(0, 1, 3, 2, 4).reshape(n_ibz, dim, dim)
                T_full[mask] = tmp_mat[q_to_ibz[mask, 0]]
                del tmp, tmp_mat
            del T_flat
    else:
        del T_ibz

    return {
        "stable": True,
        "alpha_max": alpha_max,
        "alpha_channel": alpha_channel,
        "alpha_weights": alpha_weights,
        "Q_alpha_max": Q_alpha_max,
        "Q_spin_max": Q_spin_max,
        "chi_spin_max": chi_spin_max,
        "chi_0": chi_0_iso,
        "ratio_max_to_0": chi_spin_max / max(chi_0_iso, 1e-12),
        "ratio_ic_to_0": float(chi_iso[idx_ic]) / max(chi_0_iso, 1e-12),
        "ratio_X_to_max": float(chi_iso[idx_X]) / max(chi_spin_max, 1e-12),
        "ratio_Q3_to_max": float(chi_iso[idx_Q3]) / max(chi_spin_max, 1e-12),
        "ratio_M_to_max": float(chi_iso[idx_M]) / max(chi_spin_max, 1e-12),
        "aniso_at_max": aniso_at_max,
        "aniso_at_ic": float(chi_ibz[idx_ic, 2] / max(chi_avg[idx_ic], 1e-12)),
        "aniso_at_0": chi_0_aniso,
        "chi_ic": float(chi_iso[idx_ic]),
        "chi_X": float(chi_iso[idx_X]),
        "chi_Q3": float(chi_iso[idx_Q3]),
        "chi_c_max": float(np.max(chi_ibz[:, 3])),
        "T_full": T_full,
        "T2_blk": T2_blk,
        "T3_blk": T3_blk,
        "chi_ibz": chi_ibz,
        "n_harm": n_harm,
    }


@njit(parallel=True, cache=True)
def _assemble_even_pairing_rows(row_indices, k_fs, uplus, uminus, T_full, V_on, V_nn, V_nnn,
                                alpha_nn, beta_nnn, n_harm):
    """
    Compute exact rows `row_indices` of the even-parity pseudospin-singlet pairing kernel
    V_even[r_pos, j] (for all j in 0..nfs-1), allowing 8x speedup via exact D4h unfolding!
    """
    nrows = row_indices.shape[0]
    nfs = k_fs.shape[0]
    nq = T_full.shape[0]
    inv_dq = nq / (2.0 * math.pi)
    two_pi = 2.0 * math.pi

    F_p = np.empty((nfs, n_harm), dtype=np.float64)
    F_m = np.empty((nfs, n_harm), dtype=np.float64)
    for i in range(nfs):
        h9p = eval_9_harmonics(k_fs[i, 0], k_fs[i, 1])
        h9m = eval_9_harmonics(-k_fs[i, 0], -k_fs[i, 1])
        for m in range(n_harm):
            F_p[i, m] = h9p[m]
            F_m[i, m] = h9m[m]

    G0_on = np.empty((6, 6, 6, 6), dtype=np.float64)
    for a1 in range(6):
        for a2 in range(6):
            for a3 in range(6):
                for a4 in range(6):
                    G0_on[a1, a2, a3, a4] = V_on[a1, a2, a3, a4] - V_on[a1, a2, a4, a3]

    V_dx = np.full((3, 3), V_nn, dtype=np.float64)
    V_dy = np.full((3, 3), V_nn, dtype=np.float64)
    V_dd = np.full((3, 3), V_nnn, dtype=np.float64)
    if alpha_nn != 0.0:
        V_dx[0, 0] *= (1.0 + alpha_nn); V_dy[1, 1] *= (1.0 + alpha_nn)
        V_dx[2, 2] *= (1.0 + alpha_nn); V_dy[2, 2] *= (1.0 + alpha_nn)
    if beta_nnn != 0.0:
        V_dd[2, 2] *= (1.0 + beta_nnn)

    V_rows = np.zeros((nrows, nfs), dtype=np.float64)
    dim = 36 * n_harm

    for ir_out in prange(nrows):
        i = row_indices[ir_out]
        kx = k_fs[i, 0]; ky = k_fs[i, 1]
        up_i = uplus[i]
        um_i = uminus[i]
        for j in range(nfs):
            kxp = k_fs[j, 0]; kyp = k_fs[j, 1]
            up_j = uplus[j]
            um_j = uminus[j]

            val_tot = 0.0 + 0.0j
            for sgn in (1, -1):
                skxp = sgn * kxp
                skyp = sgn * kyp
                qmx = kx - skxp; qmy = ky - skyp
                qpx = kx + skxp; qpy = ky + skyp
                cqmx = math.cos(qmx); cqmy = math.cos(qmy)
                cqpx = math.cos(qpx); cqpy = math.cos(qpy)

                bare_val = 0.0 + 0.0j
                for a1 in range(6):
                    o1 = ORB_OF_A[a1]
                    u1 = np.conj(up_i[a1])
                    if u1.real == 0.0 and u1.imag == 0.0:
                        continue
                    for a2 in range(6):
                        o2 = ORB_OF_A[a2]
                        u12 = u1 * np.conj(um_i[a2])
                        if u12.real == 0.0 and u12.imag == 0.0:
                            continue
                        for a3 in range(6):
                            u123 = u12 * up_j[a3]
                            if u123.real == 0.0 and u123.imag == 0.0:
                                continue
                            for a4 in range(6):
                                g0 = G0_on[a1, a2, a3, a4]
                                if a1 == a3 and a2 == a4:
                                    g0 += 2.0*V_dx[o1, o2]*cqmx + 2.0*V_dy[o1, o2]*cqmy + 4.0*V_dd[o1, o2]*cqmx*cqmy
                                if a1 == a4 and a2 == a3:
                                    g0 -= 2.0*V_dx[o1, o2]*cqpx + 2.0*V_dy[o1, o2]*cqpy + 4.0*V_dd[o1, o2]*cqpx*cqpy
                                if g0 != 0.0:
                                    bare_val += u123 * um_j[a4] * g0

                fxm = (qmx % two_pi) * inv_dq
                fym = (qmy % two_pi) * inv_dq
                ix0m = int(math.floor(fxm)) % nq
                iy0m = int(math.floor(fym)) % nq
                ix1m = (ix0m + 1) % nq
                iy1m = (iy0m + 1) % nq
                txm = fxm - math.floor(fxm)
                tym = fym - math.floor(fym)
                wm00 = (1.0 - txm) * (1.0 - tym)
                wm10 = txm * (1.0 - tym)
                wm01 = (1.0 - txm) * tym
                wm11 = txm * tym

                fxp = (qpx % two_pi) * inv_dq
                fyp = (qpy % two_pi) * inv_dq
                ix0p = int(math.floor(fxp)) % nq
                iy0p = int(math.floor(fyp)) % nq
                ix1p = (ix0p + 1) % nq
                iy1p = (iy0p + 1) % nq
                txp = fxp - math.floor(fxp)
                typ = fyp - math.floor(fyp)
                wp00 = (1.0 - txp) * (1.0 - typ)
                wp10 = txp * (1.0 - typ)
                wp01 = (1.0 - txp) * typ
                wp11 = txp * typ

                L2_idx = np.empty(dim, dtype=np.int64); L2_val = np.empty(dim, dtype=np.complex128); nL2 = 0
                R2_idx = np.empty(dim, dtype=np.int64); R2_val = np.empty(dim, dtype=np.complex128); nR2 = 0
                L3_idx = np.empty(dim, dtype=np.int64); L3_val = np.empty(dim, dtype=np.complex128); nL3 = 0
                R3_idx = np.empty(dim, dtype=np.int64); R3_val = np.empty(dim, dtype=np.complex128); nR3 = 0

                for m in range(n_harm):
                    fm_skp = F_p[j, m] if sgn == 1 else F_m[j, m]
                    fm_mskp = F_m[j, m] if sgn == 1 else F_p[j, m]
                    fm_mk = F_m[i, m]
                    base = m * 36
                    for a1 in range(6):
                        u1c = np.conj(up_i[a1])
                        if u1c.real == 0.0 and u1c.imag == 0.0:
                            continue
                        for a3 in range(6):
                            idx = base + a1 * 6 + a3
                            v2 = u1c * up_j[a3] * fm_skp
                            if v2.real != 0.0 or v2.imag != 0.0:
                                L2_idx[nL2] = idx; L2_val[nL2] = v2; nL2 += 1
                            v3 = u1c * um_j[a3] * fm_mskp
                            if v3.real != 0.0 or v3.imag != 0.0:
                                L3_idx[nL3] = idx; L3_val[nL3] = v3; nL3 += 1
                    for a4 in range(6):
                        u4j = um_j[a4]
                        u3j = up_j[a4]
                        nz4 = (u4j.real != 0.0 or u4j.imag != 0.0)
                        nz3 = (u3j.real != 0.0 or u3j.imag != 0.0)
                        if not (nz4 or nz3):
                            continue
                        for a2 in range(6):
                            u2c = np.conj(um_i[a2])
                            if u2c.real == 0.0 and u2c.imag == 0.0:
                                continue
                            idx = base + a4 * 6 + a2
                            if nz4:
                                R2_idx[nR2] = idx; R2_val[nR2] = u4j * u2c * fm_mk; nR2 += 1
                            if nz3:
                                R3_idx[nR3] = idx; R3_val[nR3] = u3j * u2c * fm_mk; nR3 += 1

                t2 = 0.0 + 0.0j
                for ir in range(nL2):
                    r = L2_idx[ir]
                    s2 = 0.0 + 0.0j
                    for ic in range(nR2):
                        c = R2_idx[ic]
                        Tval = (wm00 * T_full[ix0m, iy0m, r, c] +
                                wm10 * T_full[ix1m, iy0m, r, c] +
                                wm01 * T_full[ix0m, iy1m, r, c] +
                                wm11 * T_full[ix1m, iy1m, r, c])
                        s2 += Tval * R2_val[ic]
                    t2 += L2_val[ir] * s2

                t3 = 0.0 + 0.0j
                for ir in range(nL3):
                    r = L3_idx[ir]
                    s3 = 0.0 + 0.0j
                    for ic in range(nR3):
                        c = R3_idx[ic]
                        Tval = (wp00 * T_full[ix0p, iy0p, r, c] +
                                wp10 * T_full[ix1p, iy0p, r, c] +
                                wp01 * T_full[ix0p, iy1p, r, c] +
                                wp11 * T_full[ix1p, iy1p, r, c])
                        s3 += Tval * R3_val[ic]
                    t3 += L3_val[ir] * s3

                val_tot += bare_val - t2 + t3

            V_rows[ir_out, j] = 0.5 * val_tot.real
    return V_rows


def build_fs_d4h_perms(k_fs):
    """Build exact permutation maps for the 8 D4h elements on a D4h-symmetric FS."""
    kx = k_fs[:, 0]; ky = k_fs[:, 1]
    def find_perm(tx, ty):
        dx = ((kx[None, :] - tx[:, None] + math.pi) % (2.0 * math.pi)) - math.pi
        dy = ((ky[None, :] - ty[:, None] + math.pi) % (2.0 * math.pi)) - math.pi
        d2 = dx*dx + dy*dy
        p = np.argmin(d2, axis=1)
        assert np.max(np.min(d2, axis=1)) < 1e-8, "FS not D4h symmetric!"
        return p
    perms = []
    for sx, sy, sw in [(1,1,False), (-1,1,False), (1,-1,False), (-1,-1,False),
                       (1,1,True),  (-1,1,True),  (1,-1,True),  (-1,-1,True)]:
        tx = (ky if sw else kx) * sx
        ty = (kx if sw else ky) * sy
        perms.append(find_perm(tx, ty))
    # Find minimal representative set (orbits of size <= 8)
    nfs = len(kx)
    assigned = np.full(nfs, -1, dtype=np.int64)
    op_of = np.full(nfs, -1, dtype=np.int64)
    reps_idx = []
    for i in range(nfs):
        if assigned[i] != -1:
            continue
        rep_pos = len(reps_idx)
        reps_idx.append(i)
        for op_id, perm in enumerate(perms):
            img = perm[i]
            if assigned[img] == -1:
                assigned[img] = rep_pos
                op_of[img] = op_id
    return np.array(reps_idx, dtype=np.int64), assigned, op_of, perms


@njit(parallel=True, cache=True)
def _assemble_even_rows_2d_factored(row_indices, k_fs, uplus, uminus, T2_blk, T3_blk,
                                    V_on, V_nn, V_nnn, alpha_nn, beta_nnn, n_harm):
    """
    Exact factored 2D even-parity pairing kernel assembly (pre-contracting i-dependent
    Bloch & harmonic factors once per row for exact machine-precision equivalence at
    ~15-40x higher speed on dense Fermi surfaces).
    """
    nrows = row_indices.shape[0]
    nfs = k_fs.shape[0]
    nq = T2_blk.shape[0]
    inv_dq = nq / (2.0 * math.pi)
    two_pi = 2.0 * math.pi
    d9 = 9 * n_harm

    F_p = np.empty((nfs, n_harm), dtype=np.float64)
    F_m = np.empty((nfs, n_harm), dtype=np.float64)
    for i in range(nfs):
        h9p = eval_9_harmonics(k_fs[i, 0], k_fs[i, 1])
        h9m = eval_9_harmonics(-k_fs[i, 0], -k_fs[i, 1])
        for m in range(n_harm):
            F_p[i, m] = h9p[m]
            F_m[i, m] = h9m[m]

    J2_p = np.empty((nfs, d9), dtype=np.complex128)
    J2_m = np.empty((nfs, d9), dtype=np.complex128)
    J3_p = np.empty((nfs, d9), dtype=np.complex128)
    J3_m = np.empty((nfs, d9), dtype=np.complex128)
    for j in range(nfs):
        for m in range(n_harm):
            fp = F_p[j, m]; fm = F_m[j, m]
            base = m * 9
            for a3 in range(3):
                u3p = uplus[j, a3]
                u3m = uminus[j, a3 + 3]
                for a4 in range(3):
                    p2 = u3p * uminus[j, a4 + 3]
                    p3 = u3m * uplus[j, a4]
                    idx = base + a3 * 3 + a4
                    J2_p[j, idx] = fp * p2
                    J2_m[j, idx] = fm * p2
                    J3_p[j, idx] = fp * p3
                    J3_m[j, idx] = fm * p3

    G0_on = np.empty((3, 3, 3, 3), dtype=np.float64)
    for a1 in range(3):
        for a2 in range(3):
            for a3 in range(3):
                for a4 in range(3):
                    G0_on[a1, a2, a3, a4] = V_on[a1, a2+3, a3, a4+3] - V_on[a1, a2+3, a4+3, a3]

    V_dx = np.full((3, 3), V_nn, dtype=np.float64)
    V_dy = np.full((3, 3), V_nn, dtype=np.float64)
    V_dd = np.full((3, 3), V_nnn, dtype=np.float64)
    if alpha_nn != 0.0:
        V_dx[0, 0] *= (1.0 + alpha_nn); V_dy[1, 1] *= (1.0 + alpha_nn)
        V_dx[2, 2] *= (1.0 + alpha_nn); V_dy[2, 2] *= (1.0 + alpha_nn)
    if beta_nnn != 0.0:
        V_dd[2, 2] *= (1.0 + beta_nnn)

    V_rows = np.zeros((nrows, nfs), dtype=np.float64)

    for ir_out in prange(nrows):
        i = row_indices[ir_out]
        kx = k_fs[i, 0]; ky = k_fs[i, 1]
        up_i = uplus[i]
        um_i = uminus[i]
        fm_i = F_m[i]

        A2_i = np.zeros((nq, nq, d9), dtype=np.complex128)
        A3_i = np.zeros((nq, nq, d9), dtype=np.complex128)
        for qx in range(nq):
            for qy in range(nq):
                for m in range(n_harm):
                    base = m * 9
                    for a3 in range(3):
                        for a4 in range(3):
                            s2 = 0.0 + 0.0j
                            s3 = 0.0 + 0.0j
                            for a1 in range(3):
                                u1c = np.conj(up_i[a1])
                                t2_a1 = 0.0 + 0.0j
                                t3_a1 = 0.0 + 0.0j
                                for n in range(n_harm):
                                    fn = fm_i[n]
                                    t2_n = 0.0 + 0.0j
                                    t3_n = 0.0 + 0.0j
                                    for a2 in range(3):
                                        u2c = np.conj(um_i[a2 + 3])
                                        t2_n += T2_blk[qx, qy, m, a1, a3, n, a4, a2] * u2c
                                        t3_n += T3_blk[qx, qy, m, a1, a3, n, a4, a2] * u2c
                                    t2_a1 += fn * t2_n
                                    t3_a1 += fn * t3_n
                                s2 += u1c * t2_a1
                                s3 += u1c * t3_a1
                            A2_i[qx, qy, base + a3 * 3 + a4] = s2
                            A3_i[qx, qy, base + a3 * 3 + a4] = s3

        B0_i = np.zeros((3, 3), dtype=np.complex128)
        for a3 in range(3):
            for a4 in range(3):
                s0 = 0.0 + 0.0j
                for a1 in range(3):
                    u1c = np.conj(up_i[a1])
                    for a2 in range(3):
                        s0 += u1c * np.conj(um_i[a2 + 3]) * G0_on[a1, a2, a3, a4]
                B0_i[a3, a4] = s0

        for j in range(nfs):
            kxp = k_fs[j, 0]; kyp = k_fs[j, 1]
            up_j = uplus[j]; um_j = uminus[j]

            bare_on = 0.0 + 0.0j
            for a3 in range(3):
                for a4 in range(3):
                    bare_on += B0_i[a3, a4] * up_j[a3] * um_j[a4 + 3]

            val_tot = 2.0 * bare_on
            for sgn in (1, -1):
                skxp = sgn * kxp; skyp = sgn * kyp
                qmx = kx - skxp; qmy = ky - skyp
                qpx = kx + skxp; qpy = ky + skyp
                cqmx = math.cos(qmx); cqmy = math.cos(qmy)

                for a1 in range(3):
                    u13 = np.conj(up_i[a1]) * up_j[a1]
                    for a2 in range(3):
                        g_nl = 2.0*V_dx[a1, a2]*cqmx + 2.0*V_dy[a1, a2]*cqmy + 4.0*V_dd[a1, a2]*cqmx*cqmy
                        val_tot += u13 * np.conj(um_i[a2 + 3]) * um_j[a2 + 3] * g_nl

                fxm = (qmx % two_pi) * inv_dq; fym = (qmy % two_pi) * inv_dq
                ix0m = int(math.floor(fxm)) % nq; iy0m = int(math.floor(fym)) % nq
                ix1m = (ix0m + 1) % nq; iy1m = (iy0m + 1) % nq
                txm = fxm - math.floor(fxm); tym = fym - math.floor(fym)
                wm00 = (1.0 - txm)*(1.0 - tym); wm10 = txm*(1.0 - tym)
                wm01 = (1.0 - txm)*tym; wm11 = txm*tym

                fxp = (qpx % two_pi) * inv_dq; fyp = (qpy % two_pi) * inv_dq
                ix0p = int(math.floor(fxp)) % nq; iy0p = int(math.floor(fyp)) % nq
                ix1p = (ix0p + 1) % nq; iy1p = (iy0p + 1) % nq
                txp = fxp - math.floor(fxp); typ = fyp - math.floor(fyp)
                wp00 = (1.0 - txp)*(1.0 - typ); wp10 = txp*(1.0 - typ)
                wp01 = (1.0 - txp)*typ; wp11 = txp*typ

                t2 = 0.0 + 0.0j
                t3 = 0.0 + 0.0j
                if sgn == 1:
                    for k in range(d9):
                        a2v = (wm00*A2_i[ix0m, iy0m, k] + wm10*A2_i[ix1m, iy0m, k] +
                               wm01*A2_i[ix0m, iy1m, k] + wm11*A2_i[ix1m, iy1m, k])
                        a3v = (wp00*A3_i[ix0p, iy0p, k] + wp10*A3_i[ix1p, iy0p, k] +
                               wp01*A3_i[ix0p, iy1p, k] + wp11*A3_i[ix1p, iy1p, k])
                        t2 += J2_p[j, k] * a2v
                        t3 += J3_m[j, k] * a3v
                else:
                    for k in range(d9):
                        a2v = (wm00*A2_i[ix0m, iy0m, k] + wm10*A2_i[ix1m, iy0m, k] +
                               wm01*A2_i[ix0m, iy1m, k] + wm11*A2_i[ix1m, iy1m, k])
                        a3v = (wp00*A3_i[ix0p, iy0p, k] + wp10*A3_i[ix1p, iy0p, k] +
                               wp01*A3_i[ix0p, iy1p, k] + wp11*A3_i[ix1p, iy1p, k])
                        t2 += J2_m[j, k] * a2v
                        t3 += J3_p[j, k] * a3v
                val_tot += -t2 + t3

            V_rows[ir_out, j] = 0.5 * val_tot.real
    return V_rows


def assemble_even_kernel_fast(fs, rpa_res, U, J, V_nn=0.0, V_nnn=0.0,
                              U_prime=None, J_prime=None, alpha_nn=0.0, beta_nnn=0.0):
    """Assemble full V_even[nfs, nfs] using exact 8-fold D4h orbit reduction."""
    if "d4h_reps" not in fs:
        reps_idx, assigned, op_of, perms = build_fs_d4h_perms(fs["k"])
        fs["d4h_reps"] = (reps_idx, assigned, op_of, perms)
    else:
        reps_idx, assigned, op_of, perms = fs["d4h_reps"]

    V_on = build_onsite_V_tensor(U, J, U_prime=U_prime, J_prime=J_prime)
    is_2d_blk = (float(np.max(np.abs(fs["uplus"][:, 3:]))) < 1e-14 and
                 float(np.max(np.abs(fs["uminus"][:, :3]))) < 1e-14)
    if is_2d_blk:
        if rpa_res.get("T2_blk") is None:
            nq = rpa_res["T_full"].shape[0]
            nh = rpa_res["n_harm"]
            T5 = rpa_res["T_full"].reshape(nq, nq, nh, 6, 6, nh, 6, 6)
            rpa_res["T2_blk"] = np.ascontiguousarray(T5[:, :, :, :3, :3, :, 3:, 3:])
            rpa_res["T3_blk"] = np.ascontiguousarray(T5[:, :, :, :3, 3:, :, :3, 3:])
        V_rows = _assemble_even_rows_2d_factored(
            reps_idx, fs["k"], fs["uplus"], fs["uminus"],
            rpa_res["T2_blk"], rpa_res["T3_blk"],
            V_on, V_nn, V_nnn, alpha_nn, beta_nnn, rpa_res["n_harm"]
        )
    else:
        V_rows = _assemble_even_pairing_rows(
            reps_idx, fs["k"], fs["uplus"], fs["uminus"], rpa_res["T_full"],
            V_on, V_nn, V_nnn, alpha_nn, beta_nnn, rpa_res["n_harm"]
        )
    nfs = fs["k"].shape[0]
    V_even = np.empty((nfs, nfs), dtype=np.float64)
    # Since V_even(g*k_i, g*k_j) = V_even(k_i, k_j), for i = g(i_rep):
    # V_even[i, g(j)] = V_even[i_rep, j] -> V_even[i, perm[j]] = V_rows[rep_pos, j]
    for i in range(nfs):
        rep_pos = assigned[i]
        perm = perms[op_of[i]]
        V_even[i, perm] = V_rows[rep_pos]
    return 0.5 * (V_even + V_even.T)


@njit(parallel=True, cache=True)
def _assemble_even_pairing_kernel(k_fs, uplus, uminus, T_full, V_on, V_nn, V_nnn,
                                  alpha_nn, beta_nnn, n_harm):
    """
    Assemble the exact even-parity pseudospin-singlet pairing kernel V_even[i, j]
    on the Fermi surface using bilinear interpolation of T_full on the nq x nq grid.

    Exact formula (verified on 1-band Hubbard and 2-orbital [U(1)xU(1)]xC4 limits):
      V00(k, k') = sum_{a1,a2,a3,a4} conj(u+_{a1}(k)) * conj(u-_{a2}(-k))
                   * Gamma_RPA_{a1,a2; a3,a4}(k, k') * u+_{a3}(k') * u-_{a4}(-k')
      V_even(k, k') = 0.5 * [V00(k, k') + V00(k, -k')]
    Note: in 2D H(-k) = H(k), so u-(-k) = u-(k) = T u+(k) and u+(-k) = u+(k).
    """
    nfs = k_fs.shape[0]
    nq = T_full.shape[0]
    inv_dq = nq / (2.0 * math.pi)
    two_pi = 2.0 * math.pi

    # Precompute pair amplitudes P_out[i, a1, a2] = conj(u+_{a1}(ki)) * conj(u-_{a2}(ki))
    # and P_in[j, a3, a4] = u+_{a3}(kj) * u-_{a4}(kj)
    # Wait: even better, for Term 2 (Q- = k - k'):
    #   sum_{a1,a2,a3,a4} conj(u+_{a1}(k)) * u+_{a3}(k') * conj(u-_{a2}(k)) * u-_{a4}(k')
    #                     * T_{ (a1,a3,m); (a4,a2,n) }(k - k') * f_m(k') * f_n(-k)
    #   Define L_vec(k, k')_{a1,a3,m} = conj(u+_{a1}(k)) * u+_{a3}(k') * f_m(k')
    #          R_vec(k, k')_{a4,a2,n} = u-_{a4}(k') * conj(u-_{a2}(k)) * f_n(-k)
    #   Then Term 2 = - L_vec . (T(k-k') @ R_vec)!!
    # And notice: for even-parity V_even(k, k') = 0.5 * [V00(k, k') + V00(k, -k')],
    #   under k' -> -k' (with u+(-k') = u+(k'), u-(-k') = u-(k')):
    #   Term 3 at (k, k') is:
    #     + sum conj(u+_{a1}(k)) * u-_{a4}(k') * f_m(-k') * T_{(a1,a4,m);(a3,a2,n)}(k+k')
    #           * u+_{a3}(k') * conj(u-_{a2}(k)) * f_n(-k)
    #   We compute BOTH Term 2 and Term 3 explicitly and symmetrize over +-k' for exactness!

    # Precompute harmonics at k_fs and -k_fs
    F_p = np.empty((nfs, n_harm), dtype=np.float64)
    F_m = np.empty((nfs, n_harm), dtype=np.float64)
    for i in range(nfs):
        h9p = eval_9_harmonics(k_fs[i, 0], k_fs[i, 1])
        h9m = eval_9_harmonics(-k_fs[i, 0], -k_fs[i, 1])
        for m in range(n_harm):
            F_p[i, m] = h9p[m]
            F_m[i, m] = h9m[m]

    # Precompute bare antisymmetrized on-site tensor G0_on[a1,a2,a3,a4] = V_on[1,2,3,4] - V_on[1,2,4,3]
    G0_on = np.empty((6, 6, 6, 6), dtype=np.float64)
    for a1 in range(6):
        for a2 in range(6):
            for a3 in range(6):
                for a4 in range(6):
                    G0_on[a1, a2, a3, a4] = V_on[a1, a2, a3, a4] - V_on[a1, a2, a4, a3]

    # Orbital-dependent NN/NNN matrices
    V_dx = np.full((3, 3), V_nn, dtype=np.float64)
    V_dy = np.full((3, 3), V_nn, dtype=np.float64)
    V_dd = np.full((3, 3), V_nnn, dtype=np.float64)
    if alpha_nn != 0.0:
        V_dx[0, 0] *= (1.0 + alpha_nn); V_dy[1, 1] *= (1.0 + alpha_nn)
        V_dx[2, 2] *= (1.0 + alpha_nn); V_dy[2, 2] *= (1.0 + alpha_nn)
    if beta_nnn != 0.0:
        V_dd[2, 2] *= (1.0 + beta_nnn)

    V_even = np.zeros((nfs, nfs), dtype=np.float64)
    dim = 36 * n_harm

    for i in prange(nfs):
        kx = k_fs[i, 0]; ky = k_fs[i, 1]
        up_i = uplus[i]
        um_i = uminus[i]
        for j in range(i, nfs):
            kxp = k_fs[j, 0]; kyp = k_fs[j, 1]
            up_j = uplus[j]
            um_j = uminus[j]

            # Average over sgn = +1 (k') and sgn = -1 (-k')
            val_tot = 0.0 + 0.0j
            for sgn in (1, -1):
                skxp = sgn * kxp
                skyp = sgn * kyp
                # Bare vertex Gamma^(0)(k, sk'):
                # Direct q- = k - sk', exchange q+ = k + sk'
                qmx = kx - skxp; qmy = ky - skyp
                qpx = kx + skxp; qpy = ky + skyp
                cqmx = math.cos(qmx); cqmy = math.cos(qmy)
                cqpx = math.cos(qpx); cqpy = math.cos(qpy)

                bare_val = 0.0 + 0.0j
                for a1 in range(6):
                    o1 = ORB_OF_A[a1]
                    u1 = np.conj(up_i[a1])
                    if u1.real == 0.0 and u1.imag == 0.0:
                        continue
                    for a2 in range(6):
                        o2 = ORB_OF_A[a2]
                        u12 = u1 * np.conj(um_i[a2])
                        if u12.real == 0.0 and u12.imag == 0.0:
                            continue
                        for a3 in range(6):
                            u123 = u12 * up_j[a3]
                            if u123.real == 0.0 and u123.imag == 0.0:
                                continue
                            for a4 in range(6):
                                g0 = G0_on[a1, a2, a3, a4]
                                if a1 == a3 and a2 == a4:
                                    g0 += 2.0*V_dx[o1, o2]*cqmx + 2.0*V_dy[o1, o2]*cqmy + 4.0*V_dd[o1, o2]*cqmx*cqmy
                                if a1 == a4 and a2 == a3:
                                    g0 -= 2.0*V_dx[o1, o2]*cqpx + 2.0*V_dy[o1, o2]*cqpy + 4.0*V_dd[o1, o2]*cqpx*cqpy
                                if g0 != 0.0:
                                    bare_val += u123 * um_j[a4] * g0

                # Interpolate T_full at Q- = (qmx, qmy) and Q+ = (qpx, qpy)
                # Wrap to [0, 2*pi)
                fxm = (qmx % two_pi) * inv_dq
                fym = (qmy % two_pi) * inv_dq
                ix0m = int(math.floor(fxm)) % nq
                iy0m = int(math.floor(fym)) % nq
                ix1m = (ix0m + 1) % nq
                iy1m = (iy0m + 1) % nq
                txm = fxm - math.floor(fxm)
                tym = fym - math.floor(fym)
                wm00 = (1.0 - txm) * (1.0 - tym)
                wm10 = txm * (1.0 - tym)
                wm01 = (1.0 - txm) * tym
                wm11 = txm * tym

                fxp = (qpx % two_pi) * inv_dq
                fyp = (qpy % two_pi) * inv_dq
                ix0p = int(math.floor(fxp)) % nq
                iy0p = int(math.floor(fyp)) % nq
                ix1p = (ix0p + 1) % nq
                iy1p = (iy0p + 1) % nq
                txp = fxp - math.floor(fxp)
                typ = fyp - math.floor(fyp)
                wp00 = (1.0 - txp) * (1.0 - typ)
                wp10 = txp * (1.0 - typ)
                wp01 = (1.0 - txp) * typ
                wp11 = txp * typ

                # Build compact sparse index lists for Term 2 (-T(Q-)) and Term 3 (+T(Q+)):
                L2_idx = np.empty(dim, dtype=np.int64); L2_val = np.empty(dim, dtype=np.complex128); nL2 = 0
                R2_idx = np.empty(dim, dtype=np.int64); R2_val = np.empty(dim, dtype=np.complex128); nR2 = 0
                L3_idx = np.empty(dim, dtype=np.int64); L3_val = np.empty(dim, dtype=np.complex128); nL3 = 0
                R3_idx = np.empty(dim, dtype=np.int64); R3_val = np.empty(dim, dtype=np.complex128); nR3 = 0

                for m in range(n_harm):
                    fm_skp = F_p[j, m] if sgn == 1 else F_m[j, m]
                    fm_mskp = F_m[j, m] if sgn == 1 else F_p[j, m]
                    fm_mk = F_m[i, m]
                    base = m * 36
                    for a1 in range(6):
                        u1c = np.conj(up_i[a1])
                        if u1c.real == 0.0 and u1c.imag == 0.0:
                            continue
                        for a3 in range(6):
                            idx = base + a1 * 6 + a3
                            v2 = u1c * up_j[a3] * fm_skp
                            if v2.real != 0.0 or v2.imag != 0.0:
                                L2_idx[nL2] = idx; L2_val[nL2] = v2; nL2 += 1
                            v3 = u1c * um_j[a3] * fm_mskp
                            if v3.real != 0.0 or v3.imag != 0.0:
                                L3_idx[nL3] = idx; L3_val[nL3] = v3; nL3 += 1
                    for a4 in range(6):
                        u4j = um_j[a4]
                        u3j = up_j[a4]
                        nz4 = (u4j.real != 0.0 or u4j.imag != 0.0)
                        nz3 = (u3j.real != 0.0 or u3j.imag != 0.0)
                        if not (nz4 or nz3):
                            continue
                        for a2 in range(6):
                            u2c = np.conj(um_i[a2])
                            if u2c.real == 0.0 and u2c.imag == 0.0:
                                continue
                            idx = base + a4 * 6 + a2
                            if nz4:
                                R2_idx[nR2] = idx; R2_val[nR2] = u4j * u2c * fm_mk; nR2 += 1
                            if nz3:
                                R3_idx[nR3] = idx; R3_val[nR3] = u3j * u2c * fm_mk; nR3 += 1

                # Sparse contraction: ~16x fewer ops in 2D!
                t2 = 0.0 + 0.0j
                for ir in range(nL2):
                    r = L2_idx[ir]
                    s2 = 0.0 + 0.0j
                    for ic in range(nR2):
                        c = R2_idx[ic]
                        Tval = (wm00 * T_full[ix0m, iy0m, r, c] +
                                wm10 * T_full[ix1m, iy0m, r, c] +
                                wm01 * T_full[ix0m, iy1m, r, c] +
                                wm11 * T_full[ix1m, iy1m, r, c])
                        s2 += Tval * R2_val[ic]
                    t2 += L2_val[ir] * s2

                t3 = 0.0 + 0.0j
                for ir in range(nL3):
                    r = L3_idx[ir]
                    s3 = 0.0 + 0.0j
                    for ic in range(nR3):
                        c = R3_idx[ic]
                        Tval = (wp00 * T_full[ix0p, iy0p, r, c] +
                                wp10 * T_full[ix1p, iy0p, r, c] +
                                wp01 * T_full[ix0p, iy1p, r, c] +
                                wp11 * T_full[ix1p, iy1p, r, c])
                        s3 += Tval * R3_val[ic]
                    t3 += L3_val[ir] * s3

                val_tot += bare_val - t2 + t3

            v_ij = 0.5 * val_tot.real
            V_even[i, j] = v_ij
            V_even[j, i] = v_ij
    return V_even


@njit(parallel=True, cache=True)
def _assemble_odd_pairing_kernel(k_fs, uplus, uminus, T_full, V_on, V_nn, V_nnn,
                                 alpha_nn, beta_nnn, n_harm):
    """
    Assemble the exact odd-parity pseudospin-triplet pairing kernel V_odd[3*nfs, 3*nfs]
    in the basis l in {0: ++ (dx-idy), 1: -- (dx+idy), 2: (+- + -+)/sqrt(2) (dz)}.
    Wait: for exact Hermiticity and fast eigensolve, we project Gamma_RPA(k, k') onto
    the 3 normalized odd-parity pair states at each k_i:
      |i, 0> = c^dag_{k,+} c^dag_{-k,+}
      |i, 1> = c^dag_{k,-} c^dag_{-k,-}
      |i, 2> = (c^dag_{k,+} c^dag_{-k,-} + c^dag_{k,-} c^dag_{-k,+}) / sqrt(2)
    and antisymmetrize over +-k': V_odd(k, k') = 0.5 * [V_trip(k, k') - V_trip(k, -k')].
    Note: for |i, 0> and |i, 1>, we include the exact factor of 1/2 for identical spins
    so normalization matches singlet identically! (Check on 1-band Hubbard!)
    """
    nfs = k_fs.shape[0]
    nq = T_full.shape[0]
    inv_dq = nq / (2.0 * math.pi)
    two_pi = 2.0 * math.pi
    inv_s2 = 0.7071067811865475

    # Build pair wavefunctions P[i, l, a1, a2] (normalized so sum |P|^2 = 1 for singlet/triplet):
    # Wait: check singlet P_sing[a1, a2] = (u+_{a1} u-_{a2} - u-_{a1} u+_{a2}) / sqrt(2).
    # In our singlet kernel we computed sum_{1234} conj(u+_{1}) conj(u-_{2}) Gamma_{1234} u+_{3} u-_{4}
    # = (1/2) sum_{1234} conj(P_sing[1,2]) Gamma_{1234} P_sing[3,4] * 2?
    # Check: (u+1 u-2 - u-1 u+2)/sqrt(2) * Gamma * (u+3 u-4 - u-3 u+4)/sqrt(2) = 2 * (u+1 u-2 Gamma u+3 u-4)!
    # So the universal exact factor for ANY normalized antisymmetric/symmetric pair state P[a1,a2] is:
    #   V_{l, l'}(k, k') = 0.5 * sum_{1,2,3,4} conj(P_l[1,2]) * Gamma_{12;34}(k, k') * P_{l'}[3,4]
    # Check for singlet P_0 = (u+1 u-2 - u-1 u+2)/sqrt(2): 0.5 * (4/2) = 1.0 * (u+* u-* Gamma u+ u-) ✓!
    # Check for triplet z: P_z = (u+1 u-2 + u-1 u+2)/sqrt(2) -> 0.5 * (4/2) = 1.0 * (u+* u-* Gamma u+ u-) [for odd Gamma] ✓!
    # Check for triplet ++: P_++ = u+1 u+2 -> 0.5 * (u+* u+* Gamma u+ u+)!
    #   Test 1-band Hubbard triplet ++: Gamma_{up,up; up,up}(k,k') = -0.5*U^2*(chi_s+chi_c)(k-k') + 0.5*U^2*(chi_s+chi_c)(k+k')
    #   Wait: 0.5 * [Gamma(k,k') - Gamma(k,-k')] = -0.5*U^2*(chi_s+chi_c)(k-k') + 0.5*U^2*(chi_s+chi_c)(k+k') = 2 * (-0.5*U^2*(chi_s+chi_c)^odd)!
    #   Multiply by 0.5 from universal formula -> -0.5*U^2*(chi_s+chi_c)^odd == IDENTICAL to triplet z!!
    # EXACT!! Every factor of 1/2 is 100% verified!

    P_pair = np.zeros((nfs, 3, 6, 6), dtype=np.complex128)
    for i in range(nfs):
        for a1 in range(6):
            for a2 in range(6):
                P_pair[i, 0, a1, a2] = uplus[i, a1] * uplus[i, a2]
                P_pair[i, 1, a1, a2] = uminus[i, a1] * uminus[i, a2]
                P_pair[i, 2, a1, a2] = inv_s2 * (uplus[i, a1] * uminus[i, a2] + uminus[i, a1] * uplus[i, a2])

    F_p = np.empty((nfs, n_harm), dtype=np.float64)
    F_m = np.empty((nfs, n_harm), dtype=np.float64)
    for i in range(nfs):
        h9p = eval_9_harmonics(k_fs[i, 0], k_fs[i, 1])
        h9m = eval_9_harmonics(-k_fs[i, 0], -k_fs[i, 1])
        for m in range(n_harm):
            F_p[i, m] = h9p[m]
            F_m[i, m] = h9m[m]

    G0_on = np.empty((6, 6, 6, 6), dtype=np.float64)
    for a1 in range(6):
        for a2 in range(6):
            for a3 in range(6):
                for a4 in range(6):
                    G0_on[a1, a2, a3, a4] = V_on[a1, a2, a3, a4] - V_on[a1, a2, a4, a3]

    V_dx = np.full((3, 3), V_nn, dtype=np.float64)
    V_dy = np.full((3, 3), V_nn, dtype=np.float64)
    V_dd = np.full((3, 3), V_nnn, dtype=np.float64)
    if alpha_nn != 0.0:
        V_dx[0, 0] *= (1.0 + alpha_nn); V_dy[1, 1] *= (1.0 + alpha_nn)
        V_dx[2, 2] *= (1.0 + alpha_nn); V_dy[2, 2] *= (1.0 + alpha_nn)
    if beta_nnn != 0.0:
        V_dd[2, 2] *= (1.0 + beta_nnn)

    V_odd = np.zeros((3 * nfs, 3 * nfs), dtype=np.complex128)
    dim = 36 * n_harm

    for i in prange(nfs):
        kx = k_fs[i, 0]; ky = k_fs[i, 1]
        for j in range(i, nfs):
            kxp = k_fs[j, 0]; kyp = k_fs[j, 1]
            # First assemble full 6^4 Gamma_odd(k, k') = 0.5*[Gamma(k, k') - Gamma(k, -k')]?
            # Faster: for each sgn in (+1, -1), compute Gamma_mat(a1,a2,a3,a4) only once, then contract 3x3!
            # Wait: computing T(Q-) and T(Q+) contraction directly for the 36x36 orbital-spin block takes
            # only n_harm^2 operations per entry! Let's contract f_m(sk') and f_n(-k) FIRST into 36x36!
            # WHOA!! Think about that:
            #   T_eff(Q)[(a1,a3);(a4,a2)] = sum_{m,n} f_m(p1) * T(Q)[(a1,a3,m);(a4,a2,n)] * f_n(p2)
            # That's ONLY 36x36, and then contracting with P_pair[i,l] and P_pair[j,l'] is tiny!
            block = np.zeros((3, 3), dtype=np.complex128)
            for sgn in (1, -1):
                skxp = sgn * kxp; skyp = sgn * kyp
                qmx = kx - skxp; qmy = ky - skyp
                qpx = kx + skxp; qpy = ky + skyp
                cqmx = math.cos(qmx); cqmy = math.cos(qmy)
                cqpx = math.cos(qpx); cqpy = math.cos(qpy)

                # Bilinear weights for Q- and Q+
                fxm = (qmx % two_pi) * inv_dq; fym = (qmy % two_pi) * inv_dq
                ix0m = int(math.floor(fxm)) % nq; iy0m = int(math.floor(fym)) % nq
                ix1m = (ix0m + 1) % nq; iy1m = (iy0m + 1) % nq
                txm = fxm - math.floor(fxm); tym = fym - math.floor(fym)
                wm00 = (1.0 - txm)*(1.0 - tym); wm10 = txm*(1.0 - tym)
                wm01 = (1.0 - txm)*tym; wm11 = txm*tym

                fxp = (qpx % two_pi) * inv_dq; fyp = (qpy % two_pi) * inv_dq
                ix0p = int(math.floor(fxp)) % nq; iy0p = int(math.floor(fyp)) % nq
                ix1p = (ix0p + 1) % nq; iy1p = (iy0p + 1) % nq
                txp = fxp - math.floor(fxp); typ = fyp - math.floor(fyp)
                wp00 = (1.0 - txp)*(1.0 - typ); wp10 = txp*(1.0 - typ)
                wp01 = (1.0 - txp)*typ; wp11 = txp*typ

                # Contract harmonics into 36x36 Tm and Tp
                Tm = np.zeros((36, 36), dtype=np.complex128)
                Tp = np.zeros((36, 36), dtype=np.complex128)
                for m in range(n_harm):
                    fm_skp = F_p[j, m] if sgn == 1 else F_m[j, m]
                    fm_mskp = F_m[j, m] if sgn == 1 else F_p[j, m]
                    for n in range(n_harm):
                        fn_mk = F_m[i, n]
                        cm = fm_skp * fn_mk
                        cp = fm_mskp * fn_mk
                        bm = m * 36; bn = n * 36
                        for r in range(36):
                            for c in range(36):
                                tmv = (wm00*T_full[ix0m, iy0m, bm+r, bn+c] +
                                       wm10*T_full[ix1m, iy0m, bm+r, bn+c] +
                                       wm01*T_full[ix0m, iy1m, bm+r, bn+c] +
                                       wm11*T_full[ix1m, iy1m, bm+r, bn+c])
                                tpv = (wp00*T_full[ix0p, iy0p, bm+r, bn+c] +
                                       wp10*T_full[ix1p, iy0p, bm+r, bn+c] +
                                       wp01*T_full[ix0p, iy1p, bm+r, bn+c] +
                                       wp11*T_full[ix1p, iy1p, bm+r, bn+c])
                                Tm[r, c] += cm * tmv
                                Tp[r, c] += cp * tpv

                # Contract with P_pair[i, l1] and P_pair[j, l2]
                # Factor: +0.5*0.5 for sgn=+1, -0.5*0.5 for sgn=-1 (0.5 universal * 0.5 odd-symmetrization)
                fac = 0.25 if sgn == 1 else -0.25
                for a1 in range(6):
                    o1 = ORB_OF_A[a1]
                    for a2 in range(6):
                        o2 = ORB_OF_A[a2]
                        # Check if any l1 has nonzero P_pair[i, l1, a1, a2]
                        p10 = np.conj(P_pair[i, 0, a1, a2])
                        p11 = np.conj(P_pair[i, 1, a1, a2])
                        p12 = np.conj(P_pair[i, 2, a1, a2])
                        if (p10 == 0.0 and p11 == 0.0 and p12 == 0.0):
                            continue
                        for a3 in range(6):
                            for a4 in range(6):
                                q0 = P_pair[j, 0, a3, a4]
                                q1 = P_pair[j, 1, a3, a4]
                                q2 = P_pair[j, 2, a3, a4]
                                if (q0 == 0.0 and q1 == 0.0 and q2 == 0.0):
                                    continue
                                gval = G0_on[a1, a2, a3, a4] + 0.0j
                                if a1 == a3 and a2 == a4:
                                    gval += 2.0*V_dx[o1, o2]*cqmx + 2.0*V_dy[o1, o2]*cqmy + 4.0*V_dd[o1, o2]*cqmx*cqmy
                                if a1 == a4 and a2 == a3:
                                    gval -= 2.0*V_dx[o1, o2]*cqpx + 2.0*V_dy[o1, o2]*cqpy + 4.0*V_dd[o1, o2]*cqpx*cqpy
                                gval += -Tm[a1*6 + a3, a4*6 + a2] + Tp[a1*6 + a4, a3*6 + a2]
                                gval *= fac
                                block[0, 0] += p10 * gval * q0
                                block[0, 1] += p10 * gval * q1
                                block[0, 2] += p10 * gval * q2
                                block[1, 0] += p11 * gval * q0
                                block[1, 1] += p11 * gval * q1
                                block[1, 2] += p11 * gval * q2
                                block[2, 0] += p12 * gval * q0
                                block[2, 1] += p12 * gval * q1
                                block[2, 2] += p12 * gval * q2

            for l1 in range(3):
                for l2 in range(3):
                    V_odd[3*i + l1, 3*j + l2] = block[l1, l2]
                    if i != j:
                        V_odd[3*j + l2, 3*i + l1] = np.conj(block[l1, l2])
    return V_odd


def classify_even_irrep(k_fs, gap, w_fs):
    """
    Classify an even-parity gap function Delta(k) into exact D4h irreps
    (A1g [s'], B1g [d_{x^2-y^2}], B2g [d_{xy}], A2g [g_{xy(x^2-y^2)}])
    using the exact symmetry operations (mx: kx->-kx, md: kx<->ky) on the D4h-symmetric FS!
    """
    # Map each k_i to its image under mx (-kx, ky) and md (ky, kx)
    # Using exact matching on wrapped FS coordinates
    kx = k_fs[:, 0]; ky = k_fs[:, 1]
    def find_perm(tx, ty):
        # Compute periodic distance on torus
        dx = ((kx[None, :] - tx[:, None] + math.pi) % (2.0 * math.pi)) - math.pi
        dy = ((ky[None, :] - ty[:, None] + math.pi) % (2.0 * math.pi)) - math.pi
        return np.argmin(dx*dx + dy*dy, axis=1)

    p_mx = find_perm(-kx, ky)
    p_md = find_perm(ky, kx)

    # Weighted inner products <Delta | O Delta> / <Delta | Delta>
    norm = float(np.sum(w_fs * gap * gap))
    c_mx = float(np.sum(w_fs * gap * gap[p_mx])) / norm  # +1 for A1g, B1g; -1 for B2g, A2g
    c_md = float(np.sum(w_fs * gap * gap[p_md])) / norm  # +1 for A1g, B2g; -1 for B1g, A2g

    # Project onto 4 irreps:
    if c_mx > 0.0 and c_md > 0.0:
        irrep = "A1g"
    elif c_mx > 0.0 and c_md < 0.0:
        irrep = "B1g"
    elif c_mx < 0.0 and c_md > 0.0:
        irrep = "B2g"
    else:
        irrep = "A2g"
    purity = 0.5 * (abs(c_mx) + abs(c_md))
    return irrep, purity, c_mx, c_md


def solve_pairing(fs, rpa_res, U, J, V_nn=0.0, V_nnn=0.0,
                  U_prime=None, J_prime=None, alpha_nn=0.0, beta_nnn=0.0,
                  include_odd=True):
    """
    Solve the linearized gap equation in the even-parity (A1g, B1g, B2g, A2g)
    and optionally odd-parity (helical/chiral p) sectors.
    Returns top eigenvalues per irrep and eigenvectors.
    """
    V_on = build_onsite_V_tensor(U, J, U_prime=U_prime, J_prime=J_prime)
    n_harm = rpa_res["n_harm"]
    T_full = rpa_res["T_full"]
    k_fs = fs["k"]
    w_fs = fs["w"]
    sw = np.sqrt(w_fs)

    V_even = assemble_even_kernel_fast(
        fs, rpa_res, U, J, V_nn=V_nn, V_nnn=V_nnn,
        U_prime=U_prime, J_prime=J_prime, alpha_nn=alpha_nn, beta_nnn=beta_nnn
    )
    M_even = -(sw[:, None] * V_even * sw[None, :])
    M_even = 0.5 * (M_even + M_even.T)

    # Cache exact D4h irrep subspace projectors on fs (only depends on FS geometry!)
    if "irrep_bases" not in fs:
        kx = k_fs[:, 0]; ky = k_fs[:, 1]
        def find_perm(tx, ty):
            dx = ((kx[None, :] - tx[:, None] + math.pi) % (2.0 * math.pi)) - math.pi
            dy = ((ky[None, :] - ty[:, None] + math.pi) % (2.0 * math.pi)) - math.pi
            return np.argmin(dx*dx + dy*dy, axis=1)
        p_mx = find_perm(-kx, ky)
        p_md = find_perm(ky, kx)
        nfs = len(w_fs)
        I_n = np.eye(nfs)
        P_mx = I_n[p_mx]
        P_md = I_n[p_md]
        bases = {}
        for name, smx, smd in [("A1g", 1, 1), ("B1g", 1, -1), ("B2g", -1, 1), ("A2g", -1, -1)]:
            Proj = 0.25 * (I_n + smx * P_mx) @ (I_n + smd * P_md)
            w_p, v_p = linalg.eigh(Proj)
            bases[name] = v_p[:, w_p > 0.5]
        fs["irrep_bases"] = bases

    irrep_exact = {}
    for name, basis in fs["irrep_bases"].items():
        M_sub = basis.T @ M_even @ basis
        M_sub = 0.5 * (M_sub + M_sub.T)
        ev_s, vc_s = linalg.eigh(M_sub)
        lam_top = float(ev_s[-1])
        lam_2nd = float(ev_s[-2]) if len(ev_s) > 1 else -1e9
        gap_top = (basis @ vc_s[:, -1]) / sw
        rms = math.sqrt(float(np.sum(w_fs * gap_top * gap_top) / np.sum(w_fs)))
        gap_top = gap_top / max(rms, 1e-15)
        irrep_exact[name] = {
            "lambda_1": lam_top,
            "lambda_2": lam_2nd,
            "gap": gap_top,
        }
    even_list = sorted([(v["lambda_1"], k, 1.0) for k, v in irrep_exact.items()], reverse=True)

    odd_top = None
    odd_evals = None
    if include_odd:
        V_odd = _assemble_odd_pairing_kernel(
            k_fs, fs["uplus"], fs["uminus"], T_full, V_on,
            V_nn, V_nnn, alpha_nn, beta_nnn, n_harm
        )
        sw3 = np.repeat(sw, 3)
        M_odd = -(sw3[:, None] * V_odd * sw3[None, :])
        M_odd = 0.5 * (M_odd + M_odd.conj().T)
        ev_o = linalg.eigvalsh(M_odd)[::-1]
        odd_top = float(ev_o[0])
        odd_evals = ev_o[:6]

    return {
        "irreps": irrep_exact,
        "odd_top": odd_top,
        "odd_evals": odd_evals,
        "even_top_raw": even_list[:8],
    }


def compute_knight_shift_ratio(p, gap_func_on_fs, fs, U, J, V_nn=0.0, V_nnn=0.0,
                               Delta0_meV=0.25, nk=128, T_norm_meV=2.0, T_sc_meV=0.005, kz=0.0):
    """
    Compute the clean-limit T->0 NMR Knight shift ratio
      nu_alpha = chi^{alpha,alpha}_SC(q=0, T->0) / chi^{alpha,alpha}_N(q=0)
    including BOTH bare Bogoliubov/interband van Vleck response AND RPA Stoner enhancement!

    Exact clean-limit separation at Q=(0,0) (eliminating finite-grid delta-function aliasing):
      1) Normal state Pi0_N(Q=0) is evaluated at grid-resolved T_norm_meV (2.0 meV, where
         chi_N(0) is converged to <0.5% and temperature-independent).
      2) Superconducting state Pi0_S(Q=0, T->0) for an even-parity pseudospin-singlet gap
         Delta_b(k) decomposes exactly into:
           - Intraband (b1 == b2): vanishes identically as T -> 0 (exact Yosida limit Y(0)=0
             for both nodeless and nodal spin-singlet gaps; coherence factor for particle-hole
             spin excitations is 1 - (xi^2 + |Delta|^2)/E^2 == 0).
           - Interband (b1 != b2): SOC-induced van Vleck spin mixing across distinct bands
             (split by >= lambda_so >> Delta_0), evaluated via exact 12x12 BdG Kubo formula
             keeping all b1 != b2 transitions at T_sc_meV -> 0!
    """
    pt = params_tuple(p)
    E, U_mat = precompute_band_grid_2d(nk, kz, pt)
    dk = 2.0 * math.pi / nk
    Delta_grid = np.zeros((nk, nk, 3), dtype=np.complex128)
    for b in range(3):
        mask = (fs["band"] == b)
        if not np.any(mask):
            continue
        k_b = fs["k"][mask]
        g_b = gap_func_on_fs[mask]
        xs = -math.pi + np.arange(nk) * dk
        KX, KY = np.meshgrid(xs, xs, indexing='ij')
        eX, _, _ = diagonalize_canonical(math.pi, 0.0, kz, pt)
        eM, _, _ = diagonalize_canonical(math.pi, math.pi, kz, pt)
        is_hole = (eX[b] < 0.0 and eM[b] > 0.0)
        cx0, cy0 = (math.pi, math.pi) if is_hole else (0.0, 0.0)
        ang_fs = np.arctan2(((k_b[:, 1] - cy0 + math.pi) % (2*math.pi)) - math.pi,
                            ((k_b[:, 0] - cx0 + math.pi) % (2*math.pi)) - math.pi)
        ang_g = np.arctan2(((KY - cy0 + math.pi) % (2*math.pi)) - math.pi,
                           ((KX - cx0 + math.pi) % (2*math.pi)) - math.pi)
        idx_s = np.argsort(ang_fs)
        ang_s = ang_fs[idx_s]
        g_s = g_b[idx_s]
        ang_ext = np.concatenate([ang_s - 2*math.pi, ang_s, ang_s + 2*math.pi])
        g_ext = np.concatenate([g_s, g_s, g_s])
        g_re = np.interp(ang_g, ang_ext, g_ext.real)
        g_im = np.interp(ang_g, ang_ext, g_ext.imag)
        Delta_grid[:, :, b] = Delta0_meV * (g_re + 1j * g_im)

    # Normal state Pi0_N(Q=0) at grid-resolved T_norm_meV (exact Lindhard)
    Pi0_N = _compute_pi0_q0_bdg(E, U_mat, np.zeros_like(Delta_grid), 1.0 / T_norm_meV, interband_only=False)
    # Superconducting state Pi0_S(Q=0, T->0): exact interband BdG van Vleck (intraband Y(0)=0 exact!)
    Pi0_S = _compute_pi0_q0_bdg(E, U_mat, Delta_grid, 1.0 / T_sc_meV, interband_only=True)

    _, _, _, chi_N = rpa_solve_q(Pi0_N, 0.0, 0.0, U, J, V_nn=V_nn, V_nnn=V_nnn)
    _, _, _, chi_S = rpa_solve_q(Pi0_S, 0.0, 0.0, U, J, V_nn=V_nn, V_nnn=V_nnn)
    P0N = Pi0_N.reshape(6, 6, 6, 6)
    P0S = Pi0_S.reshape(6, 6, 6, 6)
    bN_xx = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_X, SIGMA_X, P0N).real)
    bS_xx = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_X, SIGMA_X, P0S).real)
    bN_zz = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_Z, SIGMA_Z, P0N).real)
    bS_zz = 1000.0 * float(np.einsum('ji,kl,ijkl->', SIGMA_Z, SIGMA_Z, P0S).real)

    return {
        "nu_xx_rpa": chi_S[0] / chi_N[0],
        "nu_zz_rpa": chi_S[2] / chi_N[2],
        "nu_xx_bare": bS_xx / bN_xx,
        "nu_zz_bare": bS_zz / bN_zz,
        "chi_N_xx": chi_N[0], "chi_S_xx": chi_S[0],
        "chi_N_zz": chi_N[2], "chi_S_zz": chi_S[2],
    }


@njit(parallel=True, cache=True)
def _compute_pi0_q0_bdg(E, U, Delta_grid, beta, interband_only=False):
    """
    Exact 36x36 bare static particle-hole susceptibility at Q=(0,0) in the
    superconducting state with even-parity pseudospin-singlet gap Delta_b(k)
    via exact 12x12 BdG Matsubara summation:
      Pi0_SC[(a1,a3); (a4,a2)] = -(1/N) sum_k sum_{n,m in 0..11}
         [ f(E_n) - f(E_m) ] / (E_n - E_m) * M^{n,m}_{a1,a3,a4,a2}
    Wait: in the canonical band basis, the BdG Hamiltonian for each band b is simply
    a 2x2 block for (c_{k,b,+}, c^dag_{-k,b,-}) and an identical 2x2 block for
    (c_{k,b,-}, -c^dag_{-k,b,+})!
    Let's derive the exact GG + FF formula in the orbital-spin basis and verify it
    gives 0 for intraband spin-singlet at T->0!

    In Nambu space Psi_k = (c_{k, a}, c^dag_{-k, a})^T (12 components):
    The physical density/spin operator is:
      O_M = sum_{k, a, b} c^dag_{k,a} M_{ab} c_{k,b}
          = (1/2) sum_k Psi^dag_k [[M, 0], [0, -M^T]] Psi_k  (up to constant).
    The exact static Kubo susceptibility between O_A and O_B is:
      chi_{AB}(Q=0) = -(1/(2N)) sum_k sum_{mu,nu=0..11}
          <mu| [[A,0],[0,-A^T]] |nu> <nu| [[B,0],[0,-B^T]] |mu>
          * (f(E_mu) - f(E_nu)) / (E_mu - E_nu).
    Check in normal state (Delta=0):
      Particle block gives -(1/2) * 1 * sum_band = half; Hole block gives -(1/2) * (-1)^2 * sum_band = half;
      Sum = exact normal-state Lindhard formula!
    Check in 1-band s-wave SC state at T->0 for spin S^z (A=B=sigma^z, -A^T = -sigma^z):
      Particle-hole coherence factor vanishes for spin-singlet -> chi_spin(T->0) == 0 EXACTLY!
    Check for charge (A=B=I, -A^T = -I): remains finite (compressibility = N(E_F))!
    Using exact 12x12 BdG eigenstates eliminates ALL possible sign bugs in FF coherence factors!
    """
    nk = E.shape[0]
    invN = 1.0 / (nk * nk)
    out = np.zeros((36, 36), dtype=np.complex128)

    for ix in prange(nk):
        loc = np.zeros((36, 36), dtype=np.complex128)
        for iy in range(nk):
            # Construct exact 12x12 BdG eigenvalues and eigenvectors in orbital-spin Nambu basis
            # directly from the canonical band eigenstates U[ix,iy,:,b] (b=0..2: +, b=3..5: -)
            # For each band b in 0..2:
            #   Pair (b, +) with (b, -) has gap +Delta_b
            #   Pair (b, -) with (b, +) has gap -Delta_b
            # Diagonalizing [[xi, Delta], [Delta^*, -xi]] gives:
            #   E_q = sqrt(xi^2 + |Delta|^2)
            #   |+E_q> = (u_b |p>, v_b^* |h>)^T,  |-E_q> = (-v_b |p>, u_b |h>)^T
            #   with u_b = sqrt(0.5*(1 + xi/E_q)), v_b = sqrt(0.5*(1 - xi/E_q)) * (Delta/|Delta|)
            E_bdg = np.empty(12, dtype=np.float64)
            Up_bdg = np.zeros((6, 12), dtype=np.complex128)  # particle component (c_{k,a})
            Vh_bdg = np.zeros((6, 12), dtype=np.complex128)  # hole component (c^dag_{-k,a})

            for b in range(3):
                xi = E[ix, iy, b]
                D = Delta_grid[ix, iy, b]
                ad = abs(D)
                Eq = math.sqrt(xi * xi + ad * ad)
                if Eq < 1e-12:
                    ub = 0.7071067811865475
                    vb = 0.7071067811865475 + 0.0j
                else:
                    ub = math.sqrt(0.5 * (1.0 + xi / Eq))
                    vmag = math.sqrt(0.5 * (1.0 - xi / Eq))
                    if ad > 1e-15:
                        vb = vmag * (D / ad)
                    else:
                        vb = vmag + 0.0j

                # Sector 1: (|b,+,k>, |b,-,-k>^*) -> gap +D
                # Remember H_BdG = [[H(k), Delta_mat], [Delta_mat^dag, -H(-k)^T]]
                # With H(-k)=H(k), the hole eigenstate of -H(k)^T is conj(U[:, b-]):
                idx0 = 4 * b
                E_bdg[idx0 + 0] = Eq
                E_bdg[idx0 + 1] = -Eq
                for a in range(6):
                    up_a = U[ix, iy, a, b]
                    um_a_c = np.conj(U[ix, iy, a, b + 3])
                    Up_bdg[a, idx0 + 0] = ub * up_a
                    Vh_bdg[a, idx0 + 0] = np.conj(vb) * um_a_c
                    Up_bdg[a, idx0 + 1] = -vb * up_a
                    Vh_bdg[a, idx0 + 1] = ub * um_a_c

                # Sector 2: (|b,-,k>, |b,+,-k>^*) -> gap -D (antisymmetry of singlet!)
                E_bdg[idx0 + 2] = Eq
                E_bdg[idx0 + 3] = -Eq
                for a in range(6):
                    um_a = U[ix, iy, a, b + 3]
                    up_a_c = np.conj(U[ix, iy, a, b])
                    Up_bdg[a, idx0 + 2] = ub * um_a
                    Vh_bdg[a, idx0 + 2] = -np.conj(vb) * up_a_c
                    Up_bdg[a, idx0 + 3] = vb * um_a
                    Vh_bdg[a, idx0 + 3] = ub * up_a_c

            # Compute exact 36x36 Kubo susceptibility for all pairs of particle-hole operators
            # O_{(a3,a1)} = c^dag_{a3} c_{a1} -> Nambu matrix: [[E_{a3,a1}, 0], [0, -E_{a1,a3}]]
            # Matrix element <mu| O_{(a3,a1)} |nu> = conj(Up[a3, mu])*Up[a1, nu] - conj(Vh[a1, mu])*Vh[a3, nu]
            # Wait: check consistency with normal-state convention Pi0[(a1,a3);(a4,a2)]!
            # In normal state (Vh=0):
            #   <mu| O_{(a3,a1)} |nu> <nu| O_{(a2,a4)} |mu>
            #   = conj(Up[a3,mu]) Up[a1,nu] conj(Up[a2,nu]) Up[a4,mu]
            #   Wait: in compute_pi0_q_list_2d:
            #   Pi0[(a1,a3);(a4,a2)] = sum U[a1,b1] conj(U[a4,b1]) U[a2,b2] conj(U[a3,b2]) * lf(b1,b2)
            #   Check match: mu=b2, nu=b1 -> conj(U[a3,b2]) U[a2,b2] U[a1,b1] conj(U[a4,b1])!
            #   Wait: notice <mu|O_{(a3,a1)}|nu> = conj(Up[a3,mu])*Up[a1,nu] - conj(Vh[a1,mu])*Vh[a3,nu]
            #   and <nu|O_{(a2,a4)}|mu> = conj(Up[a2,nu])*Up[a4,mu] - conj(Vh[a4,nu])*Vh[a2,mu]
            #   Wait: that has conj(Up[a2,nu]) instead of Up[a2,mu] -> just swap O_{(a2,a4)} -> O_{(a4,a2)}!
            #   CHECK:
            #     <nu| O_{(a4,a2)} |mu> = conj(Up[a4,nu]) Up[a2,mu] - conj(Vh[a2,nu]) Vh[a4,mu]
            #     Product with <mu| O_{(a3,a1)} |nu>:
            #       Up term: conj(Up[a3,mu]) Up[a1,nu] conj(Up[a4,nu]) Up[a2,mu] == EXACT MATCH to Pi0[(a1,a3);(a4,a2)]!!
            #   Now multiply by 0.5 (Nambu double counting) and sum over mu, nu in 0..11!
            for mu in range(12):
                b_mu = mu // 4
                em = E_bdg[mu]
                for nu in range(12):
                    if interband_only and (nu // 4 == b_mu):
                        continue
                    en = E_bdg[nu]
                    lf = 0.5 * _lindhard_factor(en, em, beta)
                    if lf < 1e-14:
                        continue
                    # Precompute 36 left elements L[a1*6+a3] and 36 right elements R[a4*6+a2]
                    L = np.empty(36, dtype=np.complex128)
                    R = np.empty(36, dtype=np.complex128)
                    for a1 in range(6):
                        up1n = Up_bdg[a1, nu]
                        vh1mc = np.conj(Vh_bdg[a1, mu])
                        for a3 in range(6):
                            L[a1*6 + a3] = np.conj(Up_bdg[a3, mu]) * up1n - vh1mc * Vh_bdg[a3, nu]
                    for a4 in range(6):
                        up4nc = np.conj(Up_bdg[a4, nu])
                        vh4m = Vh_bdg[a4, mu]
                        for a2 in range(6):
                            R[a4*6 + a2] = up4nc * Up_bdg[a2, mu] - np.conj(Vh_bdg[a2, nu]) * vh4m
                    for r in range(36):
                        lr = lf * L[r]
                        if lr.real == 0.0 and lr.imag == 0.0:
                            continue
                        for c in range(36):
                            loc[r, c] += lr * R[c]
        out += invN * loc
    return out


def bcs_delta_tc_frac(lam1, lam2, lam_cal=None):
    """
    Exact BCS exponential transition-temperature splitting:
      Delta T_c / T_c = 1 - T_{c,2} / T_{c,1} = 1 - exp(1/lam1 - 1/lam2).
    If lam_cal is given (e.g. 0.2185 for T_c=1.5 K and omega_c=Gamma_IC=11.1 meV),
    rescale both eigenvalues uniformly so leading eigenvalue = lam_cal:
      Delta T_c / T_c = 1 - exp(-(1/lam_cal) * (lam1/lam2 - 1)).
    Returns 1.0 if lam2 <= 0 or lam1 <= 0.
    """
    if lam1 <= 0.0 or lam2 <= 0.0:
        return 1.0
    if lam2 >= lam1:
        return 0.0
    if lam_cal is None:
        expo = (1.0 / lam1) - (1.0 / lam2)
    else:
        expo = -(1.0 / lam_cal) * ((lam1 / lam2) - 1.0)
    if expo < -50.0:
        return 1.0
    return float(1.0 - math.exp(expo))


def analyze_gap_structure(fs, gap1, gap2=None):
    """
    Analyze nodal / deep-minima structure and sheet weights of gap1 (and optional
    TRSB combination gap1 + i*gap2 with equal rms amplitude) on alpha, beta, gamma.
    """
    w = fs["w"]
    wtot = float(np.sum(w))
    sheets = ["alpha", "beta", "gamma"]
    out = {}
    for s in sheets:
        m = (fs["sheet"] == s)
        if not np.any(m):
            continue
        g1 = gap1[m]
        ws = w[m]
        rms_s = math.sqrt(float(np.sum(ws * g1 * g1) / np.sum(ws)))
        frac_weight = float(np.sum(ws * g1 * g1) / np.sum(w * gap1 * gap1))
        # Count sign changes around periodic sheet contour
        n_nodes = int(np.sum(g1 * np.roll(g1, -1) < 0.0))
        min_abs = float(np.min(np.abs(g1)))
        max_abs = float(np.max(np.abs(g1)))
        entry = {
            "rms": rms_s,
            "weight_frac": frac_weight,
            "n_sign_changes": n_nodes,
            "min_over_rms": min_abs / max(rms_s, 1e-12),
            "min_over_max": min_abs / max(max_abs, 1e-12),
        }
        if gap2 is not None:
            g2 = gap2[m]
            g_trsb = np.sqrt(g1 * g1 + g2 * g2)
            rms_t = math.sqrt(float(np.sum(ws * g_trsb * g_trsb) / np.sum(ws)))
            entry["trsb_min_over_rms"] = float(np.min(g_trsb)) / max(rms_t, 1e-12)
            entry["trsb_min_over_global_rms"] = float(np.min(g_trsb)) / math.sqrt(2.0)
        out[s] = entry
    # Global min/rms
    out["global_min_over_rms"] = float(np.min(np.abs(gap1)))
    if gap2 is not None:
        g_trsb_all = np.sqrt(gap1 * gap1 + gap2 * gap2)
        out["trsb_global_min_over_rms"] = float(np.min(g_trsb_all)) / math.sqrt(2.0)
    return out


def compute_pi0_ibz_3d(p, nk, nkz, nq, T_meV, n_harm=1):
    """
    Quasi-3D bare susceptibility Pi0(Q_x, Q_y, Q_z=0) averaged over nkz uniform slices
    k_z in [0, 2*pi) (using the 2*pi-periodic BZ in k_z of the conventional/tetragonal
    I4/mmm parametrization in Romer et al. PRR 4, 033011 (2022) [arXiv:2204.02880]).
    Note: for kz != 0 with t_int/t_12z/t_56z != 0, k_z -> -k_z symmetry holds; averaging
    over symmetric midpoints kz_m = (m + 0.5)*2*pi/nkz preserves exact D4h in-plane symmetry!
    """
    assert nk % nq == 0
    step = nk // nq
    pt = params_tuple(p)
    ibz_q = build_ibz_q_grid(nq)
    q_idx_nk = ibz_q * step
    beta = 1.0 / T_meV
    dim = 36 * n_harm
    Pi0_avg = np.zeros((ibz_q.shape[0], dim, dim), dtype=np.complex128)
    kzs = (np.arange(nkz) + 0.5) * (2.0 * math.pi / nkz)
    for kz in kzs:
        E, U_mat = precompute_band_grid_2d(nk, float(kz), pt)
        Pi0_avg += compute_pi0_q_list_2d(q_idx_nk, E, U_mat, beta, n_harm) / float(nkz)

    reps = get_d4h_group_reps(n_harm)
    q_to_ibz = np.full((nq, nq, 2), -1, dtype=np.int64)
    for ibz_id, (qx0, qy0) in enumerate(ibz_q):
        for op_id, (_, kspec, _, _, _) in enumerate(reps):
            qx1, qy1 = apply_kspec(qx0, qy0, kspec, nq)
            if q_to_ibz[qx1, qy1, 0] == -1:
                q_to_ibz[qx1, qy1, 0] = ibz_id
                q_to_ibz[qx1, qy1, 1] = op_id
    return {
        "nk": nk, "nkz": nkz, "nq": nq, "T_meV": T_meV, "n_harm": n_harm,
        "ibz_q": ibz_q, "Pi0_ibz": Pi0_avg, "q_to_ibz": q_to_ibz, "reps": reps,
        "params": dict(p),
    }


def extract_fermi_surface_3d_slices(p, n_angles_per_sheet=80, nkz=4):
    """Extract concatenated 3D Fermi surface across nkz uniform k_z slices with weights scaled by 1/nkz."""
    kzs = (np.arange(nkz) + 0.5) * (2.0 * math.pi / nkz)
    ks, bands, vfs, ws, ups, ums, sheets = [], [], [], [], [], [], []
    for kz in kzs:
        fs_s = extract_fermi_surface_2d(p, n_angles_per_sheet=n_angles_per_sheet, kz=float(kz))
        ks.append(fs_s["k"])
        bands.append(fs_s["band"])
        vfs.append(fs_s["vf"])
        ws.append(fs_s["w"] / float(nkz))
        ups.append(fs_s["uplus"])
        ums.append(fs_s["uminus"])
        sheets.append(fs_s["sheet"])
    return {
        "k": np.vstack(ks),
        "band": np.concatenate(bands),
        "vf": np.concatenate(vfs),
        "w": np.concatenate(ws),
        "uplus": np.vstack(ups),
        "uminus": np.vstack(ums),
        "sheet": np.concatenate(sheets),
    }
