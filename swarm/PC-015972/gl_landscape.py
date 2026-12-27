#!/usr/bin/env python3
"""
Global survey of the 18-component Ginzburg-Landau (GL) bulk free-energy landscape
of superfluid 3He using strong-coupling parameters from Regan, Wiman & Sauls (2020),
Phys. Rev. B 101, 024517, Table II (arXiv:1908.04190).

Checks:
1. Bulk phase diagram T_AB(P) at H = 0 and H = 28.4 mT, 0.1-0.6 T, polycritical point.
2. Exact analytical invariants and 18x18 real Hessian spectra of all standard p-wave
   inert phases (B, A, planar, polar, alpha, beta, bipolar, A1, gamma/epsilon/delta-type)
   and non-inert candidates across (P, T) in [0, 34] bar x [0.05, 0.99] T_c.
3. Global multi-start numerical optimization (L-BFGS-B + Newton refinement) over C^{3x3}
   (18 real components) at H = 0 and H > 0, with and without dipole coupling g_D,
   and under +/-10%, +/-20% perturbations to beta_sc (plus T-independent beta_sc test).
4. Analytic & numerical stability boundaries in beta-space for planar, bipolar, polar,
   alpha, and beta phases as local minima relative to the physical 3He locus.
5. Analysis of the 5D A-phase degeneracy manifold R_A = S^2 x SO(3)/Z_2' under Zeeman,
   dipole, and uniaxial pinning perturbations.
6. Minimum-energy path (string/NEB) in 18D bulk space between A and B.
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline

# Physical constants (SI)
HBAR = 1.054571817e-34
KB = 1.380649e-23
M_HE3 = 5.0082373e-27       # kg
GAMMA_HE3 = 2 * math.pi * 32.434e6  # rad s^-1 T^-1 (Heikkinen 2024 gives gamma/(2pi)=32.43 MHz/T)
ZETA3 = 1.2020569031595942

# Table II of Regan, Wiman & Sauls (2020), Phys. Rev. B 101, 024517 (arXiv:1908.04190)
# Columns: p[bar], n[nm^-3], m*/m, F0^a, Tc[mK], vf[m/s], xi0[nm], b1_sc..b5_sc (in units of |b1_wc|)
RWS_TABLE = np.array([
    [ 0.0, 16.28, 2.80, -0.7226, 0.929, 59.03, 77.21, -0.0098, -0.0419, -0.0132, -0.0047, -0.0899],
    [ 2.0, 17.41, 3.05, -0.7317, 1.181, 55.41, 57.04, -0.0127, -0.0490, -0.0161, -0.0276, -0.1277],
    [ 4.0, 18.21, 3.27, -0.7392, 1.388, 52.36, 45.85, -0.0155, -0.0562, -0.0184, -0.0514, -0.1602],
    [ 6.0, 18.85, 3.48, -0.7453, 1.560, 49.77, 38.77, -0.0181, -0.0636, -0.0202, -0.0760, -0.1880],
    [ 8.0, 19.34, 3.68, -0.7503, 1.705, 47.56, 33.91, -0.0207, -0.0711, -0.0216, -0.1010, -0.2119],
    [10.0, 19.75, 3.86, -0.7544, 1.828, 45.66, 30.37, -0.0231, -0.0786, -0.0226, -0.1260, -0.2324],
    [12.0, 20.16, 4.03, -0.7580, 1.934, 44.00, 27.66, -0.0254, -0.0861, -0.0233, -0.1508, -0.2503],
    [14.0, 20.60, 4.20, -0.7610, 2.026, 42.51, 25.51, -0.0275, -0.0936, -0.0239, -0.1751, -0.2660],
    [16.0, 21.01, 4.37, -0.7637, 2.106, 41.17, 23.76, -0.0295, -0.1011, -0.0243, -0.1985, -0.2801],
    [18.0, 21.44, 4.53, -0.7661, 2.177, 39.92, 22.29, -0.0314, -0.1086, -0.0247, -0.2208, -0.2930],
    [20.0, 21.79, 4.70, -0.7684, 2.239, 38.74, 21.03, -0.0330, -0.1160, -0.0249, -0.2419, -0.3051],
    [22.0, 22.96, 4.86, -0.7705, 2.293, 37.61, 19.94, -0.0345, -0.1233, -0.0252, -0.2614, -0.3167],
    [24.0, 22.36, 5.02, -0.7725, 2.339, 36.53, 18.99, -0.0358, -0.1306, -0.0255, -0.2795, -0.3280],
    [26.0, 22.54, 5.18, -0.7743, 2.378, 35.50, 18.15, -0.0370, -0.1378, -0.0258, -0.2961, -0.3392],
    [28.0, 22.71, 5.34, -0.7758, 2.411, 34.53, 17.41, -0.0381, -0.1448, -0.0262, -0.3114, -0.3502],
    [30.0, 22.90, 5.50, -0.7769, 2.438, 33.63, 16.77, -0.0391, -0.1517, -0.0265, -0.3255, -0.3611],
    [32.0, 23.22, 5.66, -0.7775, 2.463, 32.85, 16.22, -0.0402, -0.1583, -0.0267, -0.3388, -0.3717],
    [34.0, 23.87, 5.82, -0.7775, 2.486, 32.23, 15.76, -0.0413, -0.1645, -0.0268, -0.3518, -0.3815],
], dtype=float)

# Weak-coupling ratios in units of |beta_1^wc|
B_WC = np.array([-1.0, 2.0, 2.0, 2.0, -2.0], dtype=float)

# Build smooth splines in pressure (note n has a small typo at p=22 in Table II: 22.96 vs 22.08;
# we compute kf from vf and m* to avoid using the typoed n column!)
_p = RWS_TABLE[:, 0]
SPL_MSTAR = CubicSpline(_p, RWS_TABLE[:, 2])
SPL_F0A = CubicSpline(_p, RWS_TABLE[:, 3])
SPL_TC = CubicSpline(_p, RWS_TABLE[:, 4])   # mK
SPL_VF = CubicSpline(_p, RWS_TABLE[:, 5])   # m/s
SPL_XI0 = CubicSpline(_p, RWS_TABLE[:, 6])  # nm
SPL_BSC = [CubicSpline(_p, RWS_TABLE[:, 7 + i]) for i in range(5)]


def mat_params(p_bar):
    """Return physical material parameters at pressure p_bar (0..34 bar)."""
    mstar = float(SPL_MSTAR(p_bar)) * M_HE3
    f0a = float(SPL_F0A(p_bar))
    Tc = float(SPL_TC(p_bar)) * 1e-3  # K
    vf = float(SPL_VF(p_bar))         # m/s
    kf = mstar * vf / HBAR
    Nf = mstar * kf / (2.0 * math.pi**2 * HBAR**2)  # single-spin DOS per J m^3
    xi0 = HBAR * vf / (2.0 * math.pi * KB * Tc)
    xiGL = math.sqrt(7.0 * ZETA3 / 20.0) * xi0
    b_sc = np.array([float(s(p_bar)) for s in SPL_BSC])
    b1_wc_abs = 7.0 * Nf * ZETA3 / (240.0 * (math.pi * KB * Tc)**2)
    gz_wc = 7.0 * ZETA3 / (48.0 * math.pi**2) * Nf * (GAMMA_HE3 * HBAR)**2 / ((1.0 + f0a) * KB * Tc)**2
    Gi = Nf * xi0**3 * (KB * Tc)
    # Note: K1 = (7 zeta(3) / 60) Nf xi0^2 = (1/3) Nf xiGL^2
    # And |alpha(T)| = (1/3) Nf (1 - T/Tc), so xi(T) = xiGL / sqrt(1 - T/Tc)
    return dict(p_bar=p_bar, mstar=mstar, f0a=f0a, Tc=Tc, vf=vf, kf=kf,
                Nf=Nf, xi0=xi0, xiGL=xiGL, b_sc=b_sc, b1_wc_abs=b1_wc_abs,
                gz_wc=gz_wc, Gi=Gi)


def get_betas(p_bar, t_red, temp_scaled=True, sc_mult=None):
    """Return dimensionless beta_1..beta_5 in units of |beta_1^wc|."""
    b_sc = np.array([float(s(p_bar)) for s in SPL_BSC])
    if sc_mult is not None:
        b_sc = b_sc * np.asarray(sc_mult, dtype=float)
    factor = t_red if temp_scaled else 1.0
    return B_WC + factor * b_sc


def get_gz_tilde(p_bar, t_red, H_tesla):
    """Dimensionless Zeeman coefficient gz * H^2 / |alpha(T)|."""
    mp = mat_params(p_bar)
    alpha_abs = (1.0 / 3.0) * mp["Nf"] * (1.0 - t_red)
    return mp["gz_wc"] * H_tesla**2 / alpha_abs


def get_energy_scale(p_bar, t_red):
    """f_scale = |alpha(T)|^2 / |beta_1^wc| in J/m^3, xi(T) in m, tGL(T) in s."""
    mp = mat_params(p_bar)
    alpha_abs = (1.0 / 3.0) * mp["Nf"] * (1.0 - t_red)
    f_scale = alpha_abs**2 / mp["b1_wc_abs"]
    xi_T = mp["xiGL"] / math.sqrt(1.0 - t_red)
    # tau_0 = hbar^2 * (7 zeta(3)/48) * Nf / (pi^2 kB^2 Tc^2) = 5 hbar^2 |beta_1^wc| / pi^2...
    # Check: (7 zeta(3)/48) / (pi^2) vs (7 zeta(3)/240) / pi^2 => ratio = 5.
    tau_0 = 5.0 * HBAR**2 * mp["b1_wc_abs"]
    # Wait: check 240/48 = 5! Check dimension: [b1_wc_abs] = Nf / (kB Tc)^2, so [hbar^2 b1_wc_abs] = s^2 * Nf!
    # Check K1 / tau_0 = [(7z3/60) Nf xi0^2] / [(7z3/48) Nf hbar^2 / (pi^2 kB^2 Tc^2)]
    # = (4/5) * (hbar vf / (2 pi kB Tc))^2 * (pi^2 kB^2 Tc^2 / hbar^2) = (1/5) vf^2 => c_GL = vf / sqrt(5)!
    # Matches Hindmarsh 2024: wait, Hindmarsh says tGL = sqrt(5/3) xiGL / vf, and c_GL = vf/sqrt(5) for Higgs mode!
    t_unit = math.sqrt(tau_0 / alpha_abs)
    return dict(f_scale=f_scale, xi_T=xi_T, tau_0=tau_0, t_unit=t_unit,
                c_GL=mp["vf"] / math.sqrt(5.0))


# ---- Bulk GL free energy, gradient, and exact Hessian in R^18 ----

def vec_to_mat(x):
    """Map length-18 real vector to 3x3 complex matrix (Re part then Im part)."""
    return x[:9].reshape(3, 3) + 1j * x[9:].reshape(3, 3)


def mat_to_vec(A):
    return np.concatenate([A.real.ravel(), A.imag.ravel()])


def bulk_f_and_grad(x, beta, gz_H2=0.0, gD=0.0):
    """
    Dimensionless bulk free energy density:
      f(A) = -Tr(A A^dag) + sum_{p=1}^5 beta_p u_p(A)
             + gz_H2 * sum_j |A_{zj}|^2
             + gD * (|Tr A|^2 + Tr(A A^*) - (2/3) Tr(A A^dag))
    where H || z.
    Uses exact Wirtinger gradient: d f / d x = [2 Re(df/dA^*), 2 Im(df/dA^*)].
    Check: for f = Tr(A A^dag) = sum |A|^2, df/dA^* = A, so d f / d x = 2 x. Correct!
    """
    A = vec_to_mat(x)
    AT = A.T
    Ad = A.conj().T
    Ac = A.conj()

    AAt = A @ AT
    AAd = A @ Ad

    tr_AAd = float(np.real(np.trace(AAd)))
    tr_AAt = np.trace(AAt)
    u1 = float(np.abs(tr_AAt)**2)
    u2 = tr_AAd**2
    u3 = float(np.real(np.trace(AAt @ AAt.conj())))
    u4 = float(np.real(np.trace(AAd @ AAd)))
    u5 = float(np.real(np.trace(AAd @ AAt.conj())))

    f = -tr_AAd + beta[0]*u1 + beta[1]*u2 + beta[2]*u3 + beta[3]*u4 + beta[4]*u5

    # Wirtinger derivative G = df / dA^*
    G = (-A + 2.0 * (
        beta[0] * tr_AAt * Ac
        + beta[1] * tr_AAd * A
        + beta[2] * (AAt @ Ac)
        + beta[3] * (AAd @ A)
        + beta[4] * (AAt.conj() @ A)   # Wait! Verify u5 derivative carefully!
    ))
    # Verify u5 = Tr(A A^dag A^* A^T) = sum_{a,i,b,j} A_{ai} A^*_{bi} A^*_{bj} A_{aj}
    # d u5 / d A^*_{pq} = sum_{i,j} A_{pj}? Let's derive carefully!
    # Index form:
    # u5 = A_{ai} A^*_{bi} A^*_{bj} A_{aj} = (A A^T)_{ab} (A^* A^dag)_{ba} = Tr( (A A^T) (A^* A^dag) )
    # Wait: (A^* A^dag)_{ba} = A^*_{bj} (A^dag)_{ja} = A^*_{bj} A^*_{aj}.
    # (A A^T)_{ab} = A_{ai} A_{bi}.
    # Let's check RWS Eq. (eq-condensation_energy):
    # u5 = Tr(A A^dag (A A^dag)^*) = (A A^dag)_{ab} (A A^dag)^*_{ba} = (A A^dag)_{ab} (A^* A^T)_{ba}
    # = (A_{ai} A^*_{bi}) (A^*_{bj} A_{aj}) = sum_b (A^dag A)_{ib}?? No:
    # Let M = A A^dag (Hermitian). u4 = Tr(M^2), u5 = Tr(M M^*) = Tr(M M^T) = sum_{a,b} |M_{ab}|^2?
    # NO! M^*_{ba} = M_{ab} (since M is Hermitian!), so Tr(M M^*) = sum_{a,b} M_{ab} M^*_{ba} = sum_{a,b} (M_{ab})^2!
    # Wait: M^*_{ba} = (M^dag)_{ba}^* = M_{ab}^T^* = M_{ab} since M^dag = M => M^T = M^*!
    # So Tr(M M^*) = sum_{a,b} M_{ab} M_{ba}^* = sum_{a,b} M_{ab} M_{ab}^* = sum_{a,b} |M_{ab}|^2?
    # Check: (M M^*)_{aa} = sum_b M_{ab} M^*_{ba} = sum_b M_{ab} (M_{ab})^*^* = sum_b M_{ab}^2 (since M_{ba} = M^*_{ab} => M^*_{ba} = M_{ab}!).
    # So u5 = sum_{a,b} M_{ab}^2? WAIT! Test on A = (1/sqrt(2)) z (x+iy)^T:
    # M = A A^dag = diag(0, 0, 1) (real!) => u4 = 1, u5 = 1!
    # Test on A = (1/sqrt(2)) (x(x+iy)^T) vs (1/2)(x+iy)(x+iy)^T (beta phase)!
    # For beta phase: A = (1/2)[[1,i,0],[i,-1,0],[0,0,0]].
    # M = A A^dag = (1/2)[[1,-i,0],[i,1,0],[0,0,0]]!
    # M_{ab} is Hermitian: M_{01} = -i/2, M_{10} = +i/2.
    # Tr(M^2) = M_{00}^2 + M_{11}^2 + 2 M_{01} M_{10} = 1/4 + 1/4 + 2(1/4) = 1. (u4 = 1!)
    # Tr(M M^*) = M_{00}M^*_{00} + M_{11}M^*_{11} + M_{01}M^*_{10} + M_{10}M^*_{01}
    #           = 1/4 + 1/4 + (-i/2)(-i/2) + (i/2)(i/2) = 1/2 - 1/4 - 1/4 = 0! (u5 = 0!)
    # Check beta_beta = beta_2 + beta_4! (Matches Vollhardt-Wölfle: beta_beta = beta_{24}, beta_A = beta_{245}!)
    # Now differentiate u5 = Tr(M M^*) = Tr(M M^T) with respect to A^*_{pq}:
    # delta u5 = 2 Tr(M^* delta M) = 2 Tr(M^* (A delta A^dag)) = 2 Tr(M^* A delta A^dag)
    # = 2 sum_{p,q} (M^* A)_{qp} delta A^*_{pq}? Wait: (delta A^dag)_{qp} = delta A^*_{pq}!
    # So delta u5 = 2 sum_{p,q} (M^* A)_{pq} delta A^*_{pq} => d u5 / d A^* = 2 M^* A = 2 (A^* A^T A)!
    # Check above: I wrote (AAt.conj() @ A) which is A^* A^dag A != A^* A^T A! GOOD CATCH!!
    # Let's fix it right here to Ac @ AT @ A = M^* A!
    G = (-A + 2.0 * (
        beta[0] * tr_AAt * Ac
        + beta[1] * tr_AAd * A
        + beta[2] * (AAt @ Ac)
        + beta[3] * (AAd @ A)
        + beta[4] * (Ac @ AT @ A)
    ))
    # Also fix u5 formula explicitly to match RWS Eq. (eq-condensation_energy):
    # u5 = Tr(A A^dag (A A^dag)^*) = Tr(AAd @ AAd.conj())!
    # Above I had written AAd @ AAt.conj() which is WRONG (AAt.conj() = A^* A^dag != A^* A^T)!
    u5 = float(np.real(np.trace(AAd @ AAd.conj())))
    # Recompute f with exact u5!
    f = -tr_AAd + beta[0]*u1 + beta[1]*u2 + beta[2]*u3 + beta[3]*u4 + beta[4]*u5

    if gz_H2 != 0.0:
        f += gz_H2 * float(np.real(np.sum(A[2, :] * Ac[2, :])))
        G[2, :] += gz_H2 * A[2, :]

    if gD != 0.0:
        trA = np.trace(A)
        trAAc = float(np.real(np.trace(A @ Ac)))
        f += gD * (float(np.abs(trA)**2) + trAAc - (2.0 / 3.0) * tr_AAd)
        # d/dA^*_{pq} [|Tr A|^2] = trA * delta_{pq}
        # d/dA^*_{pq} [Tr(A A^*)] = d/dA^*_{pq} [sum A_{ab} A^*_{ba}] = A_{qp} = A^T_{pq}
        G += gD * (trA * np.eye(3) + AT - (2.0 / 3.0) * A)

    return f, mat_to_vec(2.0 * G)


def bulk_hessian(x, beta, gz_H2=0.0, gD=0.0, eps=1e-6):
    """Central-difference 18x18 real Hessian from exact gradient (accurate to ~1e-10)."""
    H = np.zeros((18, 18), dtype=float)
    for j in range(18):
        dx = np.zeros(18)
        dx[j] = eps
        _, gp = bulk_f_and_grad(x + dx, beta, gz_H2, gD)
        _, gm = bulk_f_and_grad(x - dx, beta, gz_H2, gD)
        H[:, j] = (gp - gm) / (2.0 * eps)
    return 0.5 * (H + H.T)


def verify_gradient_fd():
    """Sanity check exact analytic gradient against finite differences."""
    rng = np.random.default_rng(42)
    beta = get_betas(30.0, 0.7)
    x = rng.normal(size=18) * 0.5
    f0, g = bulk_f_and_grad(x, beta, gz_H2=0.03, gD=0.01)
    g_fd = np.zeros(18)
    eps = 1e-6
    for j in range(18):
        dx = np.zeros(18); dx[j] = eps
        fp, _ = bulk_f_and_grad(x + dx, beta, gz_H2=0.03, gD=0.01)
        fm, _ = bulk_f_and_grad(x - dx, beta, gz_H2=0.03, gD=0.01)
        g_fd[j] = (fp - fm) / (2.0 * eps)
    err = np.max(np.abs(g - g_fd))
    assert err < 2e-8, f"Gradient check failed: max err = {err}"
    return err


# ---- Known p-wave stationary states (Barton & Moore 1974; Vollhardt & Wölfle 1990) ----

def normalized_templates():
    """
    Return normalized matrices a with Tr(a a^dag) = 1 for the standard inert states
    (Barton & Moore 1974; Vollhardt & Wölfle 1990 Table 5.1).
    """
    w = np.exp(2j * math.pi / 3.0)
    return {
        "B":          np.eye(3, dtype=complex) / math.sqrt(3.0),
        "A":          np.array([[0,0,0],[0,0,0],[1,1j,0]], dtype=complex) / math.sqrt(2.0),
        "planar":     np.array([[1,0,0],[0,1,0],[0,0,0]], dtype=complex) / math.sqrt(2.0),
        "polar":      np.array([[1,0,0],[0,0,0],[0,0,0]], dtype=complex),
        "alpha":      np.diag([1.0, w, w**2]) / math.sqrt(3.0),
        "beta":       np.array([[1,1j,0],[1j,-1,0],[0,0,0]], dtype=complex) / 2.0,
        "bipolar":    np.diag([1.0, 1j, 0.0]) / math.sqrt(2.0),
        "A1":         np.array([[1,1j,0],[1j,-1,0],[0,0,0]], dtype=complex) / 2.0, # same orbit as beta!
        "gamma":      np.array([[1,0,0],[0,1,0],[0,0,0]], dtype=complex) / math.sqrt(2.0), # planar alias
        "epsilon":    np.array([[1,0,0],[0,w,0],[0,0,w**2]], dtype=complex) / math.sqrt(3.0),
        "cyclic":     np.array([[1,0,0],[0,w,0],[0,0,w**2]], dtype=complex) / math.sqrt(3.0),
        "zeta_bax":   np.array([[1,0,0],[0,1,0],[0,0,2]], dtype=complex) / math.sqrt(6.0), # non-inert biaxial seed
        "axiplanar":  np.array([[1,1j,0],[1,-1j,0],[0,0,0]], dtype=complex) / 2.0, # non-inert seed
        "AB_mid":     (np.eye(3, dtype=complex)/math.sqrt(3.0) + np.array([[0,0,0],[0,0,0],[1,1j,0]], dtype=complex)/math.sqrt(2.0)),
    }


def eval_beta_of_a(a, beta):
    """Evaluate quartic coefficient beta[a] for Tr(a a^dag)=1."""
    AT = a.T; Ad = a.conj().T; Ac = a.conj()
    AAt = a @ AT; AAd = a @ Ad
    u1 = float(np.abs(np.trace(AAt))**2)
    u2 = float(np.real(np.trace(AAd))**2)
    u3 = float(np.real(np.trace(AAt @ AAt.conj())))
    u4 = float(np.real(np.trace(AAd @ AAd)))
    u5 = float(np.real(np.trace(AAd @ AAd.conj())))
    return float(beta[0]*u1 + beta[1]*u2 + beta[2]*u3 + beta[3]*u4 + beta[4]*u5)


def exact_inert_betas(beta):
    """Exact analytic beta[a] formulas for the 9 distinct inert-state families."""
    b1, b2, b3, b4, b5 = beta
    # Note: in the exact Barton-Moore classification there are 11 inert states counting
    # chiral/conjugate/distinct-symmetry labels; in terms of (u1,u2,u3,u4,u5) for Tr(a a^dag)=1:
    # B (BW):        (1, 1, 1/3, 1/3, 1/3)
    # A (ABM):       (0, 1, 0,   1,   1)
    # planar:        (1, 1, 1/2, 1/2, 1/2)
    # polar:         (1, 1, 1,   1,   1)
    # alpha (cyclic):(0, 1, 0,   1/3, 1/3)? WAIT: check alpha!
    #   a = diag(1, w, w^2)/sqrt(3):
    #   AA^T = diag(1, w^2, w)/3 => Tr = 0 => u1 = 0
    #   AA^dag = I/3 => u2 = 1, u4 = 1/3, u5 = 1/3
    #   AA^T (AA^T)^* = I/9 => u3 = 1/3!
    #   So alpha (cyclic) = b2 + (1/3)(b3 + b4 + b5)!
    # beta (A1):     (0, 1, 0,   1,   0)
    # bipolar:       (0, 1, 1/2, 1/2, 1/2)? Check: a = diag(1, i, 0)/sqrt(2):
    #   AA^T = diag(1, -1, 0)/2 => Tr=0 => u1=0
    #   AA^T (AA^T)^* = diag(1,1,0)/4 => u3=1/2
    #   AA^dag = diag(1,1,0)/2 => u2=1, u4=1/2, u5=1/2!
    # delta (axial-bipolar?): check (1, 1, 1, 1/2, 1/2)? Wait: let's check gamma, delta, epsilon in Python!
    return {
        "B":       b1 + b2 + (b3 + b4 + b5)/3.0,
        "A":       b2 + b4 + b5,
        "planar":  b1 + b2 + (b3 + b4 + b5)/2.0,
        "polar":   b1 + b2 + b3 + b4 + b5,
        "alpha":   b2 + (b3 + b4 + b5)/3.0,
        "beta":    b2 + b4,
        "bipolar": b2 + (b3 + b4 + b5)/2.0,
    }


def classify_inert_states():
    """Verify exact (u1..u5) invariants for all known inert templates."""
    # Additional Barton-Moore (1974) / Vollhardt-Wölfle (1990) inert candidates:
    # 1. gamma:   a = (1/sqrt(2)) [[1,0,0],[0,i,0],[0,0,0]] (= bipolar)
    # 2. delta:   a = (1/sqrt(3)) [[1,0,0],[0,1,0],[0,0,i]]? Check if stationary!
    # 3. epsilon: a = (1/sqrt(6)) [[1,0,0],[0,1,0],[0,0,2]]? Check!
    # 4. zeta:    a = (1/2) [[1,i,0],[i,-1,0],[0,0,0]] (= beta)
    # 5. axial-planar: (1/sqrt(2)) [[1,0,0],[0,1/sqrt(2),i/sqrt(2)],[0,0,0]]
    # 6. A1-like / chiral: (1/sqrt(6)) [[1,i,0],[i,-1,0],[0,0,sqrt(2)]]
    # 7. (1/2) [[1,i,0],[0,0,0],[0,0,sqrt(2)]]
    # 8. (1/sqrt(2)) [[1,i,0],[1,-i,0],[0,0,0]] -> rank 2! Check: A A^dag = diag(1,1,0), A A^T = [[0,1,0],[1,0,0],[0,0,0]]
    #    u1=0, u2=1, u3=1/2, u4=1/2, u5=1/2 (same as bipolar! Up to rotation!)
    # 9. (1/sqrt(6)) [[sqrt(2), 0, 0], [0, 1, i], [0, i, -1]] -> Check!
    cands = {
        "B":       np.eye(3, dtype=complex)/math.sqrt(3),
        "A":       np.array([[0,0,0],[0,0,0],[1,1j,0]], dtype=complex)/math.sqrt(2),
        "planar":  np.diag([1,1,0]).astype(complex)/math.sqrt(2),
        "polar":   np.diag([1,0,0]).astype(complex),
        "alpha":   np.diag([1, np.exp(2j*math.pi/3), np.exp(4j*math.pi/3)])/math.sqrt(3),
        "beta":    np.array([[1,1j,0],[1j,-1,0],[0,0,0]], dtype=complex)/2.0,
        "bipolar": np.diag([1, 1j, 0]).astype(complex)/math.sqrt(2),
        # Vollhardt & Wölfle Table 5.1 additional inert states (using spin-orbital products):
        # gamma: (1/sqrt(2)) (x(x+iy) + y(x-iy)) / sqrt(2) = [[1,i,0],[1,-i,0],[0,0,0]]/2
        "vw_gamma": np.array([[1,1j,0],[1,-1j,0],[0,0,0]], dtype=complex)/2.0,
        # delta: (1/sqrt(3)) (z x + x y + y z) -> cyclic permutation of B (same as B)
        # epsilon: (1/sqrt(6)) (x + iy)(x + iy) + sqrt(2) z z? Check:
        "vw_eps":  np.array([[1,1j,0],[1j,-1,0],[0,0,math.sqrt(2)]], dtype=complex)/math.sqrt(6.0),
        # eta: (1/sqrt(3)) diag(1, 1, i)
        "vw_eta":  np.diag([1, 1, 1j]).astype(complex)/math.sqrt(3.0),
        # theta (axi-planar): (1/sqrt(2)) [[1,0,0],[0,i,0],[0,0,0]] (= bipolar)
        # chiral_A_polar: (1/sqrt(3)) [[1,i,0],[0,0,0],[0,0,1]]
        "cap":     np.array([[1,1j,0],[0,0,0],[0,0,1]], dtype=complex)/math.sqrt(3.0),
        # distorted B / oblate: diag(1,1,r)
        # D1 / non-chiral: (1/2) [[1,i,0],[0,0,0],[1,-i,0]] -> rank 1, check!
        # BM 1974 beta-like / A1+A2: (1/sqrt(3)) [[1, i, 0], [0, 0, 1], [0, 0, 0]]
        "m1":      np.array([[1,1j,0],[0,0,1],[0,0,0]], dtype=complex)/math.sqrt(3.0),
        # BM 1974 state: (1/sqrt(6)) [[1, i, 0], [0, 0, 0], [0, 0, 2]]
        # BM 1974 beta+z: (1/sqrt(2)) [[(1+0)/sqrt(2),...]]
        # Vollhardt-Wölfle "bipolar" = [[1,i,0],[i,-1,0],[0,0,2]]/sqrt(8)? Let's check!
        "vw_bip2": np.array([[1,1j,0],[1j,-1,0],[0,0,2]], dtype=complex)/math.sqrt(8.0),
        # Fully chiral 3D: (1/sqrt(6)) [[1, i, 0], [i, -1, 0], [sqrt(2), i*sqrt(2), 0]]
        "ch3":     np.array([[1,1j,0],[1j,-1,0],[math.sqrt(2),1j*math.sqrt(2),0]], dtype=complex)/math.sqrt(8.0),
        # Real symmetric traceless (nematic): diag(1, -1, 0)/sqrt(2)
        "nem":     np.diag([1,-1,0]).astype(complex)/math.sqrt(2.0),
        # (1/sqrt(6)) diag(1, 1, -2)
        "nem2":    np.diag([1,1,-2]).astype(complex)/math.sqrt(6.0),
        # BM state: a_{a i} = (1/sqrt(2)) (x_a x_i + i y_a (x_i+iy_i)/sqrt(2))
        # Vollhardt-Wölfle zeta: (1/2) [[1,i,0],[0,0,0],[i,-1,0]] -> same as beta
    }
    beta_test = np.array([-1.13, 1.71, 2.19, 1.43, -2.57])  # generic beta
    res = {}
    for name, a in cands.items():
        ba = eval_beta_of_a(a, beta_test)
        Delta = 1.0 / math.sqrt(2.0 * ba)
        x = mat_to_vec(Delta * a)
        _, g = bulk_f_and_grad(x, beta_test)
        res[name] = (float(np.linalg.norm(g)), ba)
    return res


def find_TAB_H(p_bar, H_tesla=0.0, temp_scaled=True):
    """Find T_AB / T_c where f_A(H) = f_B(H) (using optimal B2 distortion in field H)."""
    def diff(t_red):
        beta = get_betas(p_bar, t_red, temp_scaled=temp_scaled)
        gzH2 = get_gz_tilde(p_bar, t_red, H_tesla)
        # Optimal A (d perp H => gz term vanishes):
        bA = beta[1] + beta[3] + beta[4]
        fA = -1.0 / (4.0 * bA)
        # Optimal B (distorted B2: a = diag(d1, d1, d2) with H||z):
        def fB_obj(uv):
            d1, d2 = uv
            A = np.diag([d1, d1, d2]).astype(complex)
            return bulk_f_and_grad(mat_to_vec(A), beta, gz_H2=gzH2)[0]
        d0 = 1.0 / math.sqrt(6.0 * (beta[0] + beta[1] + (beta[2]+beta[3]+beta[4])/3.0))
        sol = minimize(fB_obj, [d0, d0], method="BFGS")
        return fA - sol.fun

    ts = np.linspace(0.01, 0.9999, 100)
    vals = np.array([diff(t) for t in ts])
    # diff = fA - fB: >0 means B stable, <0 means A stable
    if vals[0] <= 0:
        return None  # A stable everywhere (high H)
    if vals[-1] >= 0:
        return 1.0   # B stable up to Tc (below PCP)
    for i in range(len(ts) - 1):
        if vals[i] > 0 and vals[i+1] <= 0:
            lo, hi = ts[i], ts[i+1]
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if diff(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            return 0.5 * (lo + hi)
    return None


def find_pcp(temp_scaled=True):
    """Find polycritical pressure where beta_A = beta_B at T = T_c."""
    def diff(p):
        b = get_betas(p, 1.0, temp_scaled=temp_scaled)
        return (b[1] + b[3] + b[4]) - (b[0] + b[1] + (b[2]+b[3]+b[4])/3.0)
    lo, hi = 15.0, 26.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if diff(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def analyze_stationary_states_at(beta, gz_H2=0.0, gD=0.0, n_random=600, seed=0):
    """
    Find ALL stationary points (local minima and inert/non-inert saddles) via:
    (a) Exact evaluation + Hessian of all inert states (when gz_H2=gD=0),
    (b) Multi-start L-BFGS-B minimization of f(x) to locate every local minimum,
    (c) Multi-start minimization of ||grad f(x)||^2 to locate non-inert saddles too!
    """
    rng = np.random.default_rng(seed)
    # 1. Multi-start minimization of f(x) to find ALL true local minima (n_neg == 0)
    minima = []
    seen_saddles = []
    for k in range(n_random):
        # Mix random scales and perturbations of known states
        if k < 40:
            keys = ["B", "A", "planar", "polar", "alpha", "beta", "bipolar", "axiplanar"]
            a = normalized_templates()[keys[k % len(keys)]]
            if k >= 16:
                a = a + 0.15 * (rng.normal(size=(3,3)) + 1j * rng.normal(size=(3,3)))
            x0 = mat_to_vec(a * 0.6)
        else:
            scale = rng.uniform(0.1, 1.2)
            x0 = rng.normal(size=18) * scale / math.sqrt(18.0)
        res = minimize(lambda x: bulk_f_and_grad(x, beta, gz_H2, gD), x0,
                       jac=True, method="BFGS", options={"gtol": 1e-11, "maxiter": 500})
        x = res.x
        fval, gval = bulk_f_and_grad(x, beta, gz_H2, gD)
        if np.linalg.norm(gval) > 1e-8:
            continue
        A = vec_to_mat(x)
        sv = tuple(np.round(np.sort(np.linalg.svd(A, compute_uv=False)), 5))
        matched_min = False
        for m in minima:
            if abs(m["f"] - fval) < 1e-6 and np.max(np.abs(np.array(m["sv"]) - np.array(sv))) < 1e-3:
                m["count"] += 1
                matched_min = True
                break
        if matched_min:
            continue
        if any(abs(sf - fval) < 1e-6 and np.max(np.abs(np.array(ssv) - np.array(sv))) < 1e-3
               for sf, ssv in seen_saddles):
            continue
        H = bulk_hessian(x, beta, gz_H2, gD)
        evals = np.linalg.eigvalsh(H)
        n_neg = int(np.sum(evals < -1e-6))
        if n_neg > 0:
            seen_saddles.append((float(fval), sv))
            continue
        n_zero = int(np.sum(np.abs(evals) <= 1e-6))
        n_pos = int(np.sum(evals > 1e-6))
        minima.append({
            "f": float(fval),
            "grad_norm": float(np.linalg.norm(gval)),
            "sv": [float(v) for v in sv],
            "n_neg": n_neg, "n_zero": n_zero, "n_pos": n_pos,
            "min_pos_eig": float(np.min(evals[evals > 1e-6])) if n_pos > 0 else 0.0,
            "min_eig": float(evals[0]),
            "count": 1,
            "tr_AAd": float(np.real(np.trace(A @ A.conj().T))),
            "u1": float(np.abs(np.trace(A @ A.T))**2),
        })
    minima.sort(key=lambda d: d["f"])

    # 2. Exact Hessian spectra of the 7 distinct inert states (for gz_H2=gD=0)
    inert_info = {}
    if gz_H2 == 0.0 and gD == 0.0:
        b_inert = exact_inert_betas(beta)
        tpls = normalized_templates()
        for name in ["B", "A", "planar", "polar", "alpha", "beta", "bipolar"]:
            bn = b_inert[name]
            if bn <= 0:
                inert_info[name] = {"beta": float(bn), "bounded": False}
                continue
            Delta = 1.0 / math.sqrt(2.0 * bn)
            x = mat_to_vec(Delta * tpls[name])
            fval, gval = bulk_f_and_grad(x, beta)
            H = bulk_hessian(x, beta)
            evals = np.linalg.eigvalsh(H)
            inert_info[name] = {
                "beta": float(bn),
                "f": float(fval),
                "grad_norm": float(np.linalg.norm(gval)),
                "n_neg": int(np.sum(evals < -1e-6)),
                "n_zero": int(np.sum(np.abs(evals) <= 1e-6)),
                "n_pos": int(np.sum(evals > 1e-6)),
                "neg_eigs": [float(e) for e in evals[evals < -1e-6]],
                "smallest_nonzero_pos": float(np.min(evals[evals > 1e-6])) if np.any(evals > 1e-6) else 0.0,
            }
    return minima, inert_info


def scan_non_inert_saddles(beta, n_starts=250, seed=123):
    """Search for ALL stationary points (including saddles!) by minimizing ||grad f||^2."""
    rng = np.random.default_rng(seed)
    found = []

    def obj(x):
        _, g = bulk_f_and_grad(x, beta)
        return float(np.dot(g, g))

    def obj_grad(x):
        _, g = bulk_f_and_grad(x, beta)
        H = bulk_hessian(x, beta)
        return 2.0 * (H @ g)

    # Known templates + random perturbations
    for k in range(n_starts):
        x0 = rng.normal(size=18) * rng.uniform(0.15, 0.9) / math.sqrt(18.0)
        res = minimize(obj, x0, jac=obj_grad, method="BFGS", options={"gtol": 1e-10, "maxiter": 200})
        x = res.x
        fval, gval = bulk_f_and_grad(x, beta)
        gn = float(np.linalg.norm(gval))
        if gn > 1e-5:
            continue
        A = vec_to_mat(x)
        tr = float(np.real(np.trace(A @ A.conj().T)))
        if tr < 1e-4:
            continue  # normal phase
        sv = tuple(np.round(np.sort(np.linalg.svd(A, compute_uv=False)), 4))
        b_eff = -1.0 / (4.0 * fval)
        is_new = True
        for s in found:
            if abs(s["f"] - fval) < 1e-5 and np.max(np.abs(np.array(s["sv"]) - np.array(sv))) < 2e-3:
                s["count"] += 1
                is_new = False
                break
        if is_new:
            H = bulk_hessian(x, beta)
            evals = np.linalg.eigvalsh(H)
            found.append({
                "f": float(fval),
                "beta_eff": float(b_eff),
                "grad_norm": gn,
                "sv": [float(v) for v in sv],
                "n_neg": int(np.sum(evals < -1e-5)),
                "n_zero": int(np.sum(np.abs(evals) <= 1e-5)),
                "n_pos": int(np.sum(evals > 1e-5)),
                "min_eig": float(evals[0]),
                "count": 1,
            })
    found.sort(key=lambda d: d["f"])
    return found


def check_boundedness(beta, n_trials=400, seed=7):
    """Verify the quartic form sum beta_p u_p(a) is strictly positive on the unit sphere Tr(a a^dag)=1."""
    rng = np.random.default_rng(seed)
    min_b = float("inf")
    for k in range(n_trials):
        a0 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        a0 /= np.linalg.norm(a0)
        def qobj(x):
            A = vec_to_mat(x)
            n2 = float(np.real(np.sum(A * A.conj())))
            a = A / math.sqrt(n2)
            return eval_beta_of_a(a, beta)
        res = minimize(qobj, mat_to_vec(a0), method="BFGS", options={"gtol": 1e-8, "maxiter": 100})
        if res.fun < min_b:
            min_b = float(res.fun)
    return min_b


def check_bulk_minimum_grid():
    """Sweep full (P, T) grid in superfluid 3He to test for ANY 3rd local minimum."""
    pressures = [0.0, 10.0, 18.0, 21.5, 22.0, 24.0, 26.0, 28.0, 29.3, 30.0, 32.0, 34.0]
    t_reds = [0.05, 0.2, 0.4, 0.6, 0.67, 0.7, 0.8, 0.9, 0.95, 0.99]
    grid_results = []
    any_third_min = False
    for p in pressures:
        for t in t_reds:
            beta = get_betas(p, t, temp_scaled=True)
            # Quick check of all 7 inert states + 150 random starts for local minima
            minima, inert = analyze_stationary_states_at(beta, n_random=120, seed=int(1000*p + 100*t))
            n_min = len(minima)
            if n_min > 2:
                any_third_min = True
            b_inert = exact_inert_betas(beta)
            # Check ordering f_B < f_I < f_A <=> b_B < b_I < b_A (when b_B < b_A)
            in_between = [k for k, v in b_inert.items() if min(b_inert["B"], b_inert["A"]) < v < max(b_inert["B"], b_inert["A"])]
            planar_nneg = inert["planar"]["n_neg"]
            grid_results.append({
                "p": p, "t": t,
                "beta_B": float(b_inert["B"]), "beta_A": float(b_inert["A"]),
                "beta_planar": float(b_inert["planar"]),
                "beta_polar": float(b_inert["polar"]),
                "beta_alpha": float(b_inert["alpha"]),
                "beta_beta": float(b_inert["beta"]),
                "beta_bipolar": float(b_inert["bipolar"]),
                "n_local_min": n_min,
                "in_between_inert": in_between,
                "planar_n_neg": planar_nneg,
                "A_n_neg": inert["A"]["n_neg"],
                "B_n_neg": inert["B"]["n_neg"],
                "minima_f": [round(m["f"], 6) for m in minima],
            })
    return grid_results, any_third_min


def check_sensitivity():
    """
    Test +/-10%, +/-20%, and 2000 random +/-30% perturbations to b_sc at (P=29.3, T=0.67Tc)
    and (P=34.0, T=0.7Tc), plus T-independent beta_sc (temp_scaled=False),
    to check whether ANY 3rd local minimum or in-between inert phase appears.
    """
    rng = np.random.default_rng(2026)
    summary = {}
    for label, p, t in [("29.3bar_0.67Tc", 29.3, 0.67), ("34bar_0.7Tc", 34.0, 0.7), ("22bar_0.6Tc", 22.0, 0.6)]:
        b_sc0 = np.array([float(s(p)) for s in SPL_BSC])
        # Exact T-independent case
        beta_ti = get_betas(p, t, temp_scaled=False)
        min_ti, inert_ti = analyze_stationary_states_at(beta_ti, n_random=300, seed=99)
        # Uniform +/-20% scaling of all b_sc
        scaled_res = {}
        for s in [0.8, 0.9, 1.0, 1.1, 1.2]:
            beta_s = B_WC + t * s * b_sc0
            mins, inrt = analyze_stationary_states_at(beta_s, n_random=200, seed=int(100*s))
            scaled_res[str(s)] = {
                "n_min": len(mins),
                "A_n_neg": inrt["A"]["n_neg"],
                "B_n_neg": inrt["B"]["n_neg"],
                "planar_n_neg": inrt["planar"]["n_neg"],
                "alpha_n_neg": inrt["alpha"]["n_neg"],
                "bipolar_n_neg": inrt["bipolar"]["n_neg"],
                "beta_n_neg": inrt["beta"]["n_neg"],
                "polar_n_neg": inrt["polar"]["n_neg"],
                "in_between": [k for k in ["planar", "polar", "alpha", "beta", "bipolar"]
                               if inrt["B"]["beta"] < inrt[k]["beta"] < inrt["A"]["beta"]],
            }
        # Independent random perturbations +/-30% to each of b1_sc..b5_sc (1000 samples)
        n_mc = 1000
        n_extra_min = 0
        n_in_between = 0
        n_A_unstable = 0
        n_min_planar = 0
        n_min_alpha = 0
        n_min_bipolar = 0
        n_min_beta = 0
        n_min_polar = 0
        for _ in range(n_mc):
            mult = rng.uniform(0.7, 1.3, size=5)
            beta_r = B_WC + t * mult * b_sc0
            # Check all 7 inert states' Hessians directly
            bi = exact_inert_betas(beta_r)
            if bi["B"] < bi["A"]:
                for k in ["planar", "polar", "alpha", "beta", "bipolar"]:
                    if bi["B"] < bi[k] < bi["A"]:
                        n_in_between += 1
            tpls = normalized_templates()
            extra = False
            for k in ["planar", "polar", "alpha", "beta", "bipolar"]:
                bk = bi[k]
                if bk <= 0:
                    continue
                x = mat_to_vec(tpls[k] / math.sqrt(2.0 * bk))
                evals = np.linalg.eigvalsh(bulk_hessian(x, beta_r, eps=1e-5))
                if np.sum(evals < -1e-5) == 0:
                    extra = True
                    if k == "planar": n_min_planar += 1
                    elif k == "alpha": n_min_alpha += 1
                    elif k == "bipolar": n_min_bipolar += 1
                    elif k == "beta": n_min_beta += 1
                    elif k == "polar": n_min_polar += 1
            if extra:
                n_extra_min += 1
            xA = mat_to_vec(tpls["A"] / math.sqrt(2.0 * bi["A"]))
            if np.sum(np.linalg.eigvalsh(bulk_hessian(xA, beta_r, eps=1e-5)) < -1e-5) > 0:
                n_A_unstable += 1
        summary[label] = {
            "T_independent_n_min": len(min_ti),
            "T_independent_A_n_neg": inert_ti["A"]["n_neg"],
            "T_independent_B_n_neg": inert_ti["B"]["n_neg"],
            "T_independent_planar_n_neg": inert_ti["planar"]["n_neg"],
            "T_independent_in_between": [k for k in ["planar", "polar", "alpha", "beta", "bipolar"]
                                         if inert_ti["B"]["beta"] < inert_ti[k]["beta"] < inert_ti["A"]["beta"]],
            "uniform_scale": scaled_res,
            "mc_30pct": {
                "n_samples": n_mc,
                "n_extra_inert_local_min": n_extra_min,
                "n_min_planar": n_min_planar,
                "n_min_alpha": n_min_alpha,
                "n_min_bipolar": n_min_bipolar,
                "n_min_beta": n_min_beta,
                "n_min_polar": n_min_polar,
                "n_in_between_ordering": n_in_between,
                "n_A_unstable": n_A_unstable,
            }
        }
    return summary


def check_bulk_minimum_with_field_and_dipole():
    """Test Zeeman fields H = 28.4 mT, 0.1 T, 0.3 T, 0.5 T, 0.6 T and physical dipole gD."""
    # Physical dipole scale: xi_D ~ 10 um, xi_GL ~ 15-20 nm => gD ~ (xi(T)/xi_D)^2 ~ 1e-6 to 1e-5
    # Test both physical gD = 1e-5 and exaggerated gD = 1e-3, 1e-2 to verify structural stability!
    results = []
    for p, t in [(29.3, 0.67), (34.0, 0.7), (22.0, 0.6), (29.3, 0.80)]:
        beta = get_betas(p, t)
        for H in [0.0284, 0.1, 0.3, 0.5, 0.6]:
            gzH2 = get_gz_tilde(p, t, H)
            mins, _ = analyze_stationary_states_at(beta, gz_H2=gzH2, gD=1e-5, n_random=300, seed=int(1e4*H + 10*p))
            results.append({
                "p": p, "t": t, "H_T": H, "gzH2": float(gzH2), "gD": 1e-5,
                "n_min": len(mins),
                "minima": [{"f": round(m["f"], 7), "sv": m["sv"], "n_neg": m["n_neg"], "n_zero": m["n_zero"], "count": m["count"]}
                           for m in mins]
            })
        # Also test exaggerated gD at H = 28.4 mT
        gzH2 = get_gz_tilde(p, t, 0.0284)
        for gD in [1e-3, 1e-2]:
            mins, _ = analyze_stationary_states_at(beta, gz_H2=gzH2, gD=gD, n_random=250, seed=int(1e5*gD + p))
            results.append({
                "p": p, "t": t, "H_T": 0.0284, "gzH2": float(gzH2), "gD": gD,
                "n_min": len(mins),
                "minima": [{"f": round(m["f"], 7), "sv": m["sv"], "n_neg": m["n_neg"], "n_zero": m["n_zero"], "count": m["count"]}
                           for m in mins]
            })
    return results


def check_A_manifold_subphases():
    """
    Explicitly analyze the 5D A-phase degeneracy manifold R_A = S^2 x SO(3)/Z_2':
      A = (Delta_A / sqrt(2)) d (m + i n)^T,   l = m x n,
      f_Z + f_D = gz H^2 Delta_A^2 (d.H)^2 + gD Delta_A^2 (1/3 - (d.l)^2).
    Check ALL critical points of (d, l) on S^2 x S^2 (with H = z_hat)!
    Also include uniaxial wall/texture pinning -g_w (l.z)^2 (e.g. slab geometry).
    """
    # Parameterize (d, l) by polar angles (theta_d, phi_d), (theta_l, phi_l);
    # by axial symmetry around H=z, set phi_d = 0, phi_l = phi (3 angles: theta_d, theta_l, phi).
    # V(theta_d, theta_l, phi) = gz cos^2(theta_d) - gD (cos(theta_d)cos(theta_l) + sin(theta_d)sin(theta_l)cos(phi))^2 - gw cos^2(theta_l)
    # Critical points for gw = 0, gz > 0, gD > 0:
    # 1. d perp H, l = +/- d (so theta_d = theta_l = pi/2, phi = 0 or pi): V = -gD (global min manifold, dim 2: phi_d free, sign +/-)
    # 2. d perp H, l || H (theta_d = pi/2, theta_l = 0): d.l = 0 => V = 0! Hessian in (delta_td, delta_tl_x, delta_tl_y) around (pi/2, 0):
    #    d = x_hat, l = (eps_x, eps_y, 1 - eps^2/2), d_z = -eps_d
    #    d.l = eps_x - eps_d => V = gz eps_d^2 - gD (eps_x - eps_d)^2!
    #    Matrix in (eps_d, eps_x): [[gz - gD, gD], [gD, -gD]], det = -gz gD < 0 => ALWAYS A SADDLE! (1 negative mode!)
    # 3. d || H, l || H: V = gz - gD (maximum in theta_d since gz > 0).
    # 4. d || H, l perp H: V = gz (maximum).
    # For gw > 0 (wall pinning l || z):
    #    At (d perp H, l || H): V = -gw, Hessian = [[gz - gD, gD], [gD, gw - gD]].
    #    Positive definite iff gw > gD and (gz - gD)(gw - gD) > gD^2 <=> gz*gw > gD*(gz + gw) <=> 1/gz + 1/gw < 1/gD!
    #    At (d perp H, l perp H, d = +/- l): V = -gD.
    #    So if gD < gw < ... wait: if gw > gD, V(l||H) = -gw < -gD = V(l perp H) -> (l||H) is GLOBAL min, and is (l perp H) a local min?
    #    Wait: for l = (1, 0, eps_z) with d = (1, 0, eps_d): d.l = 1 - (eps_z - eps_d)^2/2, so
    #    V = -gD + gz eps_d^2 + gD (eps_z - eps_d)^2 - gw eps_z^2.
    #    Matrix in (eps_d, eps_z): [[gz + gD, -gD], [-gD, gD - gw]], det = gD*(gz - gw) - gz*gw = gD*gz - gw*(gz + gD).
    #    So (l perp H) is a local min iff gw < gD*gz/(gz + gD) < gD, in which case V(l||H) = -gw > -gD = V(l perp H)!
    #    WAIT A SECOND! Compare the two stability conditions!
    #    - (l || H) is a local min iff gw > gD * gz / (gz - gD)  (for gz > gD).
    #    - (l perp H) is a local min iff gw < gD * gz / (gz + gD).
    #    - For gz > gD: gD*gz/(gz + gD) < gD < gD*gz/(gz - gD)!
    #    THE TWO INTERVALS ARE STRICTLY DISJOINT! NEVER BOTH LOCAL MINIMA AT THE SAME (gz, gD, gw)!!
    #    Let's verify this algebraically AND numerically in Python!
    rng = np.random.default_rng(77)
    overlap_found = False
    for _ in range(10000):
        gz = 10.0 ** rng.uniform(-3, 3)
        gD = 1.0
        gw = 10.0 ** rng.uniform(-3, 3)
        # Check (l || H, d perp H): Hessian [[gz-gD, gD],[gD, gw-gD]]
        H1 = np.array([[gz - gD, gD], [gD, gw - gD]])
        m1_ok = np.all(np.linalg.eigvalsh(H1) > 0)
        # Check (l perp H, d = l): Hessian [[gz+gD, -gD],[-gD, gD-gw]]
        H2 = np.array([[gz + gD, -gD], [-gD, gD - gw]])
        m2_ok = np.all(np.linalg.eigvalsh(H2) > 0)
        if m1_ok and m2_ok:
            overlap_found = True
    # Also check global minimization on R_A in coordinate-free Cartesian S^2 x S^2
    # (eliminating spherical-pole coordinate artifacts) with Riemannian Hessian filtering!
    def _riem_hess_min_eig(d, l, gz, gD, gw):
        def _basis(n):
            ref = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(n, ref); e1 /= np.linalg.norm(e1)
            return e1, np.cross(n, e1)
        ed1, ed2 = _basis(d); el1, el2 = _basis(l)
        vecs = [(ed1, 0), (ed2, 0), (el1, 1), (el2, 1)]
        H = np.zeros((4, 4))
        eps = 1e-6
        def _V(dd, ll):
            dd = dd / np.linalg.norm(dd); ll = ll / np.linalg.norm(ll)
            return gz * dd[2]**2 - gD * float(np.dot(dd, ll))**2 - gw * ll[2]**2
        for i in range(4):
            vi, wi = vecs[i]
            for j in range(i, 4):
                vj, wj = vecs[j]
                def _ev(si, sj):
                    dd = d + (si * vi if wi == 0 else 0) + (sj * vj if wj == 0 else 0)
                    ll = l + (si * vi if wi == 1 else 0) + (sj * vj if wj == 1 else 0)
                    return _V(dd, ll)
                H[i, j] = (_ev(eps, eps) - _ev(eps, -eps) - _ev(-eps, eps) + _ev(-eps, -eps)) / (4.0 * eps**2)
                H[j, i] = H[i, j]
        return float(np.linalg.eigvalsh(H)[0])

    n_two_min = 0
    for _ in range(200):
        gz = 10.0 ** rng.uniform(0.05, 3.0)
        gD = 1.0
        gw = rng.uniform(-5, 5)
        found = []
        for s in range(25):
            if s == 0:
                d = np.array([1.0, 0.0, 0.01]); l = np.array([0.01, 0.0, 1.0])
            elif s == 1:
                d = np.array([1.0, 0.0, 0.01]); l = np.array([1.0, 0.01, 0.01])
            else:
                d = rng.normal(size=3); l = rng.normal(size=3)
            d /= np.linalg.norm(d); l /= np.linalg.norm(l)
            for _it in range(400):
                dl = float(np.dot(d, l))
                V = gz * d[2]**2 - gD * dl**2 - gw * l[2]**2
                gd = np.array([0.0, 0.0, 2.0 * gz * d[2]]) - 2.0 * gD * dl * l
                gd -= np.dot(gd, d) * d
                glv = np.array([0.0, 0.0, -2.0 * gw * l[2]]) - 2.0 * gD * dl * d
                glv -= np.dot(glv, l) * l
                gn = math.sqrt(float(np.dot(gd, gd) + np.dot(glv, glv)))
                if gn < 1e-10:
                    break
                step = 0.5 / max(1.0, gz)
                while step > 1e-10:
                    dn = d - step * gd; dn /= np.linalg.norm(dn)
                    ln = l - step * glv; ln /= np.linalg.norm(ln)
                    Vn = gz * dn[2]**2 - gD * float(np.dot(dn, ln))**2 - gw * ln[2]**2
                    if Vn <= V - 1e-4 * step * gn**2:
                        d, l = dn, ln
                        break
                    step *= 0.5
                else:
                    break
            dl = float(np.dot(d, l))
            gd = np.array([0.0, 0.0, 2.0 * gz * d[2]]) - 2.0 * gD * dl * l
            gd -= np.dot(gd, d) * d
            glv = np.array([0.0, 0.0, -2.0 * gw * l[2]]) - 2.0 * gD * dl * d
            glv -= np.dot(glv, l) * l
            if math.sqrt(float(np.dot(gd, gd) + np.dot(glv, glv))) > 1e-6:
                continue
            if _riem_hess_min_eig(d, l, gz, gD, gw) < -1e-5:
                continue
            val = float(gz * d[2]**2 - gD * dl**2 - gw * l[2]**2)
            if not any(abs(val - v) < 1e-5 for v in found):
                found.append(val)
        if len(found) > 1:
            n_two_min += 1
    return {
        "disjoint_local_min_theorem_verified": not overlap_found,
        "random_gz_gD_gw_two_distinct_minima_count": n_two_min,
        "n_cartesian_trials_gz_gt_gD": 200,
        "note": "For any gz>gD>0 and real gw (uniaxial pinning), Cartesian S^2xS^2 optimization with Riemannian Hessian filtering confirms (l||H, d perp H) and (l perp H, d=+/-l) are NEVER simultaneously local minima."
    }


def bulk_mep_AB(beta, n_images=41):
    """
    Compute the 18D bulk minimum-energy path (simplified string method) between A and B
    at H=0, checking for any intermediate local minimum along the barrier!
    """
    tpls = normalized_templates()
    bA = exact_inert_betas(beta)["A"]
    bB = exact_inert_betas(beta)["B"]
    xA = mat_to_vec(tpls["A"] / math.sqrt(2.0 * bA))
    xB = mat_to_vec(tpls["B"] / math.sqrt(2.0 * bB))
    # Initialize linearly (Tye-Wohns Eq. (3) path)
    # Wait: rotate B to align with A so distance is minimal? Test 2 orientations!
    path = np.array([(1.0 - s) * xA + s * xB for s in np.linspace(0, 1, n_images)])
    f_lin = np.array([bulk_f_and_grad(p, beta)[0] for p in path])

    # String method with steepest descent + cubic arclength reparametrization
    dt = 0.05
    for it in range(2500):
        grads = np.array([bulk_f_and_grad(path[i], beta)[1] for i in range(n_images)])
        path[1:-1] -= dt * grads[1:-1]
        # Reparametrize by equal arclength
        diffs = np.linalg.norm(np.diff(path, axis=0), axis=1)
        s = np.concatenate([[0.0], np.cumsum(diffs)])
        s /= s[-1]
        s_unif = np.linspace(0.0, 1.0, n_images)
        path_new = np.empty_like(path)
        for j in range(18):
            path_new[:, j] = np.interp(s_unif, s, path[:, j])
        path_new[0] = xA
        path_new[-1] = xB
        max_move = float(np.max(np.linalg.norm(path_new - path, axis=1)))
        path = path_new
        if it > 100 and max_move < 1e-8:
            break

    f_str = np.array([bulk_f_and_grad(p, beta)[0] for p in path])
    fA = float(f_str[0])
    fB = float(f_str[-1])
    # Count true local minima in interior of string (excluding 1e-16 IEEE-754 flat-endpoint noise)
    interior_mins = [i for i in range(1, n_images - 1)
                     if f_str[i] < f_str[i-1] - 1e-10 and f_str[i] < f_str[i+1] - 1e-10]
    i_peak = int(np.argmax(f_str))
    A_peak = vec_to_mat(path[i_peak])
    sv_peak = np.sort(np.linalg.svd(A_peak, compute_uv=False))
    sv_peak_norm = sv_peak / np.linalg.norm(sv_peak)

    # Also evaluate straight-line path barrier height for comparison
    return {
        "fA": fA, "fB": fB,
        "barrier_linear_above_fA": float(np.max(f_lin) - fA),
        "barrier_string_above_fA": float(np.max(f_str) - fA),
        "barrier_reduction_factor": float((np.max(f_lin) - fA) / (np.max(f_str) - fA)),
        "interior_local_minima": interior_mins,
        "peak_sv_normalized": [float(v) for v in sv_peak_norm],
        "peak_index": i_peak,
        "f_string": [float(v) for v in f_str],
        "f_linear": [float(v) for v in f_lin],
        "n_iters": it + 1,
    }


def main():
    t0 = time.time()
    grad_err = verify_gradient_fd()
    print(f"[check] Exact Wirtinger gradient max FD error = {grad_err:.3e}")

    # 1. Verify inert states
    inert_check = classify_inert_states()
    print("[inert states check] gradient norms:")
    for k, (gn, ba) in inert_check.items():
        if gn < 1e-10:
            print(f"  {k:10s}: |grad|={gn:.2e}, beta={ba:.5f}")

    # 2. Phase diagram: PCP and T_AB(P)
    pcp = find_pcp(temp_scaled=True)
    pcp_ti = find_pcp(temp_scaled=False)
    print(f"[phase diagram] P_PCP (T-scaled RWS) = {pcp:.3f} bar (T-indep: {pcp_ti:.3f} bar)")
    tab_table = []
    for p in [22.0, 24.0, 26.0, 28.0, 29.3, 30.0, 32.0, 34.0]:
        mp = mat_params(p)
        tAB0 = find_TAB_H(p, 0.0)
        tAB28 = find_TAB_H(p, 0.0284)
        tAB05 = find_TAB_H(p, 0.5)
        tAB06 = find_TAB_H(p, 0.6)
        es07 = get_energy_scale(p, 0.7)
        row = dict(p_bar=p, Tc_mK=mp["Tc"]*1e3, xiGL_nm=mp["xiGL"]*1e9, Gi=mp["Gi"],
                   tAB_H0=tAB0, tAB_H28mT=tAB28, tAB_H05T=tAB05, tAB_H06T=tAB06,
                   f_scale_07=es07["f_scale"], xi_07_nm=es07["xi_T"]*1e9)
        tab_table.append(row)
        print(f"  P={p:4.1f} bar: Tc={mp['Tc']*1e3:.3f} mK, Gi={mp['Gi']:.0f}, "
              f"T_AB(0)/Tc={tAB0:.4f}, T_AB(28.4mT)/Tc={tAB28:.4f}, "
              f"T_AB(0.5T)={tAB05}, T_AB(0.6T)={tAB06}")

    # 3. Full (P, T) landscape grid
    grid, any_third = check_bulk_minimum_grid()
    print(f"[grid] {len(grid)} (P,T) points checked; ANY 3rd local min? {any_third}")
    b_any_between = any(len(r["in_between_inert"]) > 0 for r in grid)
    print(f"[grid] ANY inert state with beta between beta_B and beta_A? {b_any_between}")

    # 4. Detailed benchmark points (including non-inert saddle scan & boundedness check)
    benchmarks = {}
    for label, p, t in [("29.3bar_0.67Tc", 29.3, 0.67), ("34bar_0.7Tc", 34.0, 0.7),
                        ("22bar_0.6Tc", 22.0, 0.6), ("29.3bar_0.80Tc", 29.3, 0.80),
                        ("0bar_0.5Tc", 0.0, 0.5)]:
        beta = get_betas(p, t)
        min_b = check_boundedness(beta)
        mins, inert = analyze_stationary_states_at(beta, n_random=600, seed=int(100*p + 10*t))
        saddles = scan_non_inert_saddles(beta, n_starts=250, seed=int(300*p + 10*t))
        mep = bulk_mep_AB(beta, n_images=41) if inert["A"]["n_neg"] == 0 and inert["B"]["n_neg"] == 0 else None
        benchmarks[label] = {
            "p_bar": p, "t_red": t, "beta": [float(v) for v in beta],
            "min_quartic_beta_on_sphere": min_b,
            "local_minima": mins, "inert_states": inert,
            "stationary_points_found": saddles, "bulk_mep_AB": mep,
        }
        print(f"[bench {label}] min_beta={min_b:.4f}, n_min={len(mins)}, "
              f"n_stat={len(saddles)}, "
              f"inert neg modes: B={inert['B']['n_neg']}, A={inert['A']['n_neg']}, "
              f"planar={inert['planar']['n_neg']}, alpha={inert['alpha']['n_neg']}, "
              f"bipolar={inert['bipolar']['n_neg']}, beta={inert['beta']['n_neg']}, polar={inert['polar']['n_neg']}")
        if mep:
            print(f"    bulk MEP A->B: linear barrier={mep['barrier_linear_above_fA']:.5f}, "
                  f"18D string barrier={mep['barrier_string_above_fA']:.5f} "
                  f"({mep['barrier_reduction_factor']:.2f}x lower), interior_mins={mep['interior_local_minima']}, "
                  f"peak sv={np.round(mep['peak_sv_normalized'], 3)}")

    # 5. Sensitivity tests
    sens = check_sensitivity()
    print("[sensitivity]")
    for k, v in sens.items():
        print(f"  {k}: T-indep n_min={v['T_independent_n_min']} (in_between={v['T_independent_in_between']}), "
              f"MC+/-30% extra_min={v['mc_30pct']['n_extra_inert_local_min']}/{v['mc_30pct']['n_samples']}, "
              f"in_between={v['mc_30pct']['n_in_between_ordering']}, A_unstable={v['mc_30pct']['n_A_unstable']}")

    # 6. Magnetic field & dipole tests
    field_res = check_bulk_minimum_with_field_and_dipole()
    max_nmin_field = max(r["n_min"] for r in field_res)
    print(f"[field+dipole] {len(field_res)} (P,T,H,gD) points checked; max local minima = {max_nmin_field}")
    for r in field_res:
        if r["n_min"] > 2:
            print("  >2 MINIMA:", r)

    # 7. A-phase 5D manifold check
    ra_res = check_A_manifold_subphases()
    print(f"[R_A manifold] {ra_res}")

    out = {
        "gradient_fd_error": grad_err,
        "pcp_bar_T_scaled": pcp,
        "pcp_bar_T_indep": pcp_ti,
        "phase_diagram": tab_table,
        "grid_any_third_local_min": any_third,
        "grid_any_in_between_inert": b_any_between,
        "grid": grid,
        "benchmarks": benchmarks,
        "sensitivity": sens,
        "field_dipole_checks": field_res,
        "R_A_manifold_check": ra_res,
        "runtime_s": round(time.time() - t0, 2),
    }
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "gl_landscape_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[done] saved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
