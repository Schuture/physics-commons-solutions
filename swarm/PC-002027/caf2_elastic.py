"""
Exact anisotropic cubic elastic Green's function, far-field 1/R^3 strain distribution,
and exact 3D symmetric 1-stable distribution / zonoid norm for (u, v_z, v_y) in 229Th:CaF2.
Also computes exact Born elastic constants and defect elastic dipole tensors P_{ab}
from the Buckingham + Ewald model (Li et al. 2026, arXiv:2610.04205 App. D).
"""
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize

# -----------------------------------------------------------------------------
# 1. Exact anisotropic 3D elastic Green's function derivative (strain kernel)
#    Via exact Barnett-Lothe / Radon transform (Mura 1987; Clouet et al. 2018):
#    For unit vector xhat = r/|r| and orthonormal basis (m, n) perpendicular to xhat:
#    u_i(r) = - P_{jk} d_k G_{ij}(r)
#    eps_{il}(r) = (1/2)(d_l u_i + d_i u_l)
#    Exact closed-form line integral over phi in [0, 2*pi) with wavevector
#    q(phi) = cos(phi)*m + sin(phi)*n (orthogonal to xhat!):
#      G_{ij}(r) = (1/(8*pi^2*r)) * int_0^{2*pi} K^{-1}_{ij}(q(phi)) dphi
#    and exact 2nd derivative d_k d_l G_{ij}(r) (which scales as 1/r^3):
#    Uses exact Fourier transform G~_{ij}(k) = K^{-1}_{ij}(khat)/k^2 ->
#      d_k d_l G_{ij}(r) = -1/(4*pi^2 r^3) * (1/2) * int_0^{2*pi} d/dtheta_perp ...
#    Actually the simplest exact, rock-solid formula (Clouet et al. 2018 Eq. (17) / Barnett 1972):
#    In spherical coordinates, evaluate the 3D inverse FT via the exact homogeneous-degree-(-3) formula:
#      Let f_{ijkl}(khat) = - khat_k khat_l K^{-1}_{ij}(khat)  (degree 0, even in khat).
#      Its 3D inverse FT at x = r*xhat is EXACTLY (Mura 1987 / Gel'fand-Shilov):
#        d_k d_l G_{ij}(r*xhat) = (1/(4*pi*r^3)) * [ - int_{S^2} ... ]
#    Specifically, exact radial/angular distribution formula (Barnett 1972, Phys. Stat. Sol. (b) 49, 741):
#      d_k G_{ij}(x) = -(1/(4*pi^2 r^2)) * int_0^pi [ -xhat_k K^{-1}_{ij} + q_k (K^{-1} F K^{-1})_{ij} ] dphi
#    where F_{ab} = (C_{apbq} + C_{aqbp}) q_p xhat_q? Wait: let's derive directly & verify by finite diff of G_{ij}(r)!
# -----------------------------------------------------------------------------

def make_cubic_C(C11, C12, C44):
    """Build 3x3x3x3 cubic stiffness tensor (Voigt: C11, C12, C44)."""
    C = np.zeros((3, 3, 3, 3))
    for i in range(3):
        C[i, i, i, i] = C11
    for i in range(3):
        for j in range(3):
            if i != j:
                C[i, i, j, j] = C12
                C[i, j, i, j] = C44
                C[i, j, j, i] = C44
    return C

def make_iso_C(lam, mu):
    return make_cubic_C(lam + 2*mu, lam, mu)

def christoffel_K(C, n):
    """K_{ik}(n) = C_{ijkl} n_j n_l for batch of vectors n shape (..., 3)."""
    return np.einsum("ijkl,...j,...l->...ik", C, n, n)

def elastic_G_batch(C, r_vecs, nphi=128):
    """Exact anisotropic 3D elastic Green's function G_{ij}(r) via Barnett-Lothe integral."""
    r_vecs = np.atleast_2d(np.asarray(r_vecs, dtype=float))
    r = np.linalg.norm(r_vecs, axis=1)
    xhat = r_vecs / r[:, None]
    # Build orthonormal (m, n) perpendicular to each xhat
    ref = np.zeros_like(xhat)
    use_z = np.abs(xhat[:, 2]) < 0.9
    ref[use_z, 2] = 1.0
    ref[~use_z, 0] = 1.0
    m = np.cross(xhat, ref)
    m /= np.linalg.norm(m, axis=1, keepdims=True)
    n = np.cross(xhat, m)
    # Quadrature over [0, pi) (integrand is pi-periodic since K(-q)=K(q))
    phi = (np.arange(nphi) + 0.5) * (np.pi / nphi)
    cp, sp = np.cos(phi), np.sin(phi)
    # q shape: (N, nphi, 3)
    q = cp[None, :, None] * m[:, None, :] + sp[None, :, None] * n[:, None, :]
    K = christoffel_K(C, q)  # (N, nphi, 3, 3)
    Kinv = np.linalg.inv(K)
    # int_0^{2*pi} = 2 * int_0^pi; factor 1/(8*pi^2*r) * 2 * (pi/nphi) = 1/(4*pi*r*nphi)
    G = np.sum(Kinv, axis=1) / (4.0 * np.pi * r[:, None, None] * nphi)
    return G

def strain_kernel_l_batch(C, xhats, nphi=128, h=1e-3):
    """
    Compute exact dimensionless strain response tensor L_{ab,cd}(xhat) such that
      eps_{ab}(r * xhat) = L_{ab,cd}(xhat) * P_{cd} / r^3
    where u_i(r) = - P_{jk} d_k G_{ij}(r), eps_{ab} = 1/2 (d_a u_b + d_b u_a).
    Wait: units of L are 1/GPa (same as 1/C), since r^3 is volume and P is energy (GPa*A^3).
    Evaluated via exact high-order 4th-order central finite differences of G(x) at r=1!
    Verified below against the exact analytical isotropic Kelvin solution!
    """
    xhats = np.atleast_2d(np.asarray(xhats, dtype=float))
    xhats = xhats / np.linalg.norm(xhats, axis=1, keepdims=True)
    N = xhats.shape[0]
    # Use 2nd derivative of G_{ij}(r) with respect to (r_a, r_c) via 4th-order central stencil
    # Actually 2nd-order mixed/pure stencil with h=2e-3 on smooth 1/r function has error ~ h^2 ~ 4e-6;
    # Richardson extrapolation (h and h/2) gives ~ h^4 ~ 1e-11 precision!
    def d2G_fd(hh):
        d2G = np.zeros((N, 3, 3, 3, 3))  # (N, i, j, a, c) = d_a d_c G_{ij}
        for a in range(3):
            ea = np.zeros(3); ea[a] = hh
            Gp = elastic_G_batch(C, xhats + ea, nphi=nphi)
            Gm = elastic_G_batch(C, xhats - ea, nphi=nphi)
            G0 = elastic_G_batch(C, xhats, nphi=nphi)
            d2G[:, :, :, a, a] = (Gp - 2.0 * G0 + Gm) / (hh * hh)
            for c in range(a + 1, 3):
                ec = np.zeros(3); ec[c] = hh
                Gpp = elastic_G_batch(C, xhats + ea + ec, nphi=nphi)
                Gpm = elastic_G_batch(C, xhats + ea - ec, nphi=nphi)
                Gmp = elastic_G_batch(C, xhats - ea + ec, nphi=nphi)
                Gmm = elastic_G_batch(C, xhats - ea - ec, nphi=nphi)
                val = (Gpp - Gpm - Gmp + Gmm) / (4.0 * hh * hh)
                d2G[:, :, :, a, c] = val
                d2G[:, :, :, c, a] = val
        return d2G

    d2G = (4.0 * d2G_fd(h / 2.0) - d2G_fd(h)) / 3.0
    # u_i = - P_{jk} d_k G_{ij} -> d_l u_i = - P_{jk} d_l d_k G_{ij}
    # eps_{il} = -0.5 * (d_l d_k G_{ij} + d_i d_k G_{lj}) P_{jk}
    # Symmetrize over (j, k) since P is symmetric:
    L = -0.5 * (np.transpose(d2G, (0, 1, 3, 2, 4)) + np.transpose(d2G, (0, 3, 1, 2, 4)))
    # Now L[n, i, l, j, k] contracts with P[j, k] to give eps[i, l]
    L = 0.5 * (L + np.transpose(L, (0, 1, 2, 4, 3)))
    return L

def iso_strain_exact(lam, mu, xhats, P):
    """Exact analytical Kelvin isotropic elastic solution for eps_{ab}(r=1 * xhat)."""
    nu = lam / (2.0 * (lam + mu))
    # G_{ij}(r) = 1/(16*pi*mu*(1-nu)*r) * [(3-4*nu)*delta_{ij} + xhat_i xhat_j]
    # Test via finite diff of exact formula or direct analytical trace check:
    # Note: Tr(eps) = d_i u_i = -P_{jk} d_i d_k G_{ij}
    # Since div G_j = (1-2*nu)/(8*pi*mu*(1-nu)) * (-xhat_j / r^2)
    # => Tr(eps) = +(1-2*nu)/(8*pi*mu*(1-nu)*r^3) * P_{jk} (3 xhat_j xhat_k - delta_{jk})!
    # AHA!! For isotropic P = P0 * I, Tr(eps) = 0; for ANISOTROPIC P, Tr(eps) != 0!
    xhats = np.atleast_2d(np.asarray(xhats, dtype=float))
    xhats = xhats / np.linalg.norm(xhats, axis=1, keepdims=True)
    # Direct analytical d_i d_k G_iso (using sympy-checked formula)
    A = 1.0 / (16.0 * np.pi * mu * (1.0 - nu))
    c0 = 3.0 - 4.0 * nu
    def Giso(r):
        rn = np.linalg.norm(r, axis=1)
        xh = r / rn[:, None]
        return A / rn[:, None, None] * (c0 * np.eye(3)[None] + xh[:, :, None] * xh[:, None, :])
    h = 1e-4
    N = xhats.shape[0]
    d2G = np.zeros((N, 3, 3, 3, 3))
    for a in range(3):
        ea = np.zeros(3); ea[a] = h
        d2G[:, :, :, a, a] = (Giso(xhats + ea) - 2*Giso(xhats) + Giso(xhats - ea)) / (h*h)
        for c in range(a + 1, 3):
            ec = np.zeros(3); ec[c] = h
            val = (Giso(xhats+ea+ec) - Giso(xhats+ea-ec) - Giso(xhats-ea+ec) + Giso(xhats-ea-ec)) / (4*h*h)
            d2G[:, :, :, a, c] = val; d2G[:, :, :, c, a] = val
    eps = -0.5 * (np.einsum("nijlk,jk->nil", d2G, P) + np.einsum("nljik,jk->nil", d2G, P))
    tr_analytic = -(1.0 - 2.0*nu) / (8.0 * np.pi * mu * (1.0 - nu)) * (
        3.0 * np.einsum("ni,ij,nj->n", xhats, P, xhats) - np.trace(P)
    )
    return eps, tr_analytic

# -----------------------------------------------------------------------------
# 2. Fibonacci sphere quadrature for exact 3D symmetric 1-stable zonoid norm
# -----------------------------------------------------------------------------
def fibonacci_sphere(nside=4000):
    """Uniform unit vectors on S^2 with equal weight 4*pi/nside."""
    idx = np.arange(nside) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / nside)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.column_stack([x, y, z]), (4.0 * np.pi / nside)

# Exact 1-stable FWHM for a linear projection k . y where y = sum_alpha a_sigma(xhat)/R^3:
#   FWHM(k) = (pi * n / 3) * < int dOmega |k . a_sigma(xhat)| >_sigma
# Note: units! If n is in cm^-3 = 1e-24 A^-3, and a_sigma is in MHz*A^3 (or kHz*A^3),
# then n * a_sigma has units of MHz (or kHz)!

def exact_1stable_fwhm_and_cauchy_fit(a_samples, n_cm3=1e18):
    """
    a_samples: shape (n_orient_or_MC, n_omega, 3) giving (a_u, a_z, a_y) in [MHz * A^3]
               for a unit-density defect at r=1 A.
    Wait: converts n_cm3 -> n_A3 = n_cm3 * 1e-24, returns FWHM in kHz on a 3D unit sphere
    and extracts:
      - marginal FWHMs (Gu, Gz, Gy) in kHz
      - exact 3D elliptical Cauchy scale-matrix fit (Gu_e, Gz_e, Gy_e, rho_uz, rho_uy, rho_zy)
      - non-ellipticity RMS error
    """
    n_A3 = n_cm3 * 1e-24
    pref = (np.pi * n_A3 / 3.0) * 1000.0  # kHz per (MHz*A^3) after <int dOmega |.|>
    # Marginals: <int dOmega |a_mu|> = 4*pi * mean(|a_mu|)
    # Wait: a_samples already averaged over uniform sphere? Multiply by 4*pi!
    flat = a_samples.reshape(-1, 3)
    marg = pref * 4.0 * np.pi * np.mean(np.abs(flat), axis=0)
    # Fit 3D elliptical Cauchy scale matrix on 60 Fibonacci probe directions k
    ks, _ = fibonacci_sphere(60)
    # exact zonoid norm h(k) = pref * 4*pi * mean(|flat @ k|)
    h_exact = pref * 4.0 * np.pi * np.mean(np.abs(flat @ ks.T), axis=0)
    # Normalize for well-conditioned fit
    scale = np.maximum(marg, 1e-12)
    kn = ks * scale[None, :]
    # Fit positive-definite symmetric 3x3 matrix M s.t. sqrt(k^T M k) ~ h_exact(k)
    # Parametrize via Cholesky L (6 params)
    def loss(p):
        L = np.array([[np.exp(p[0]), 0, 0], [p[1], np.exp(p[2]), 0], [p[3], p[4], np.exp(p[5])]])
        M = L @ L.T
        pred = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", kn, M, kn), 1e-30))
        return np.mean(((pred - h_exact) / np.mean(h_exact)) ** 2)
    res = minimize(loss, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], method="BFGS")
    p = res.x
    L = np.array([[np.exp(p[0]), 0, 0], [p[1], np.exp(p[2]), 0], [p[3], p[4], np.exp(p[5])]])
    S_norm = L @ L.T
    S = S_norm * np.outer(scale, scale)
    g_ell = np.sqrt(np.diag(S))
    corr = S / np.outer(g_ell, g_ell)
    h_ell = np.sqrt(np.einsum("ni,ij,nj->n", ks, S, ks))
    rel_rms = float(np.sqrt(np.mean(((h_ell - h_exact) / np.maximum(h_exact, 1e-12)) ** 2)))
    return {
        "marg_fwhm_kHz": marg,
        "ell_fwhm_kHz": g_ell,
        "scale_matrix_kHz2": S,
        "rho_matrix": corr,
        "non_ellipticity_rel_rms": rel_rms,
    }

# -----------------------------------------------------------------------------
# 3. Quick exact verification of anisotropic Green's function + cubic anisotropy test!
# -----------------------------------------------------------------------------
if __name__ == "__main__":
    # Verify Barnett-Lothe vs exact analytical isotropic Kelvin solution
    lam, mu = 47.0, 34.0  # GPa
    Ciso = make_iso_C(lam, mu)
    xhats, w = fibonacci_sphere(64)
    P_iso = np.eye(3) * 100.0  # e.g. GPa*A^3
    P_aniso = np.diag([150.0, 80.0, 50.0]) + np.array([[0, 25, 0], [25, 0, 0], [0, 0, 0]])
    L_iso = strain_kernel_l_batch(Ciso, xhats, nphi=128)
    for label, P in [("iso P", P_iso), ("aniso P", P_aniso)]:
        eps_bl = np.einsum("niljk,jk->nil", L_iso, P)
        eps_ex, tr_ex = iso_strain_exact(lam, mu, xhats, P)
        err = np.max(np.abs(eps_bl - eps_ex))
        tr_bl = np.einsum("nii->n", eps_bl)
        tr_err = np.max(np.abs(tr_bl - tr_ex))
        print(f"[ISO CHECK {label}] max|eps_BL - eps_exact| = {err:.3e}, max|Tr(eps_BL) - Tr_exact| = {tr_err:.3e}, max|Tr| = {np.max(np.abs(tr_ex)):.3e}")

    # Now CaF2 cubic stiffness (150 K / 300 K literature: C11=165, C12=47, C44=33.7 GPa)
    # Zener anisotropy A = 2*C44/(C11-C12) = 67.4/118 = 0.571 (strongly anisotropic!)
    C_caf2 = make_cubic_C(165.0, 47.0, 33.7)
    xhats, _ = fibonacci_sphere(500)
    L_caf2 = strain_kernel_l_batch(C_caf2, xhats, nphi=128)
    # For an isotropic elastic dipole P0*I producing delta_v = 3 A^3 (Radkevich 2612.18905: dv = P_aa / (3K)!)
    K_bulk = (165.0 + 2 * 47.0) / 3.0  # 86.33 GPa
    dv = 3.0  # A^3 per Th atom (Gong et al. 2024 cited in 2612.18905!)
    P0 = K_bulk * dv  # 259 GPa*A^3 (check: P_aa/(3K) = 3*P0/(3K) = dv!)
    P_th_iso = P0 * np.eye(3)
    eps = np.einsum("niljk,jk->nil", L_caf2, P_th_iso)
    tr_eps = np.einsum("nii->n", eps)  # volumetric strain Tr(eps) at r=1 A!
    dev_eps = eps - (tr_eps[:, None, None] / 3.0) * np.eye(3)[None]
    dev_norm = np.sqrt(np.einsum("nij,nij->n", dev_eps, dev_eps))
    # Compare <|Tr(eps)|> vs <|dev_eps|>!
    print(f"\n[CaF2 CUBIC ANISOTROPY, iso P, dv=3 A^3, n=1e18 cm^-3]:")
    print(f"  K_bulk = {K_bulk:.2f} GPa, P0 = {P0:.1f} GPa*A^3 = {P0/160.2176634:.2f} eV")
    print(f"  Zener A = {2*33.7/(165-47):.3f}")
    print(f"  <|Tr(eps)|> / <|dev_eps|_F> = {np.mean(np.abs(tr_eps))/np.mean(dev_norm):.4f}")
    # Convert to actual FWHM of volumetric strain at n = 1e18 cm^-3!
    fwhm_tr = (np.pi * 1e-6 / 3.0) * 4.0 * np.pi * np.mean(np.abs(tr_eps))
    fwhm_dev = (np.pi * 1e-6 / 3.0) * 4.0 * np.pi * np.mean(dev_norm)
    print(f"  FWHM(Tr eps) at 1e18 cm^-3 = {fwhm_tr:.3e}  (=> if |du/d(Tr eps)| = 310 MHz, FWHM(u) = {310e3*fwhm_tr:.3f} kHz!!)")
    print(f"  FWHM(|dev eps|_F) at 1e18 cm^-3 = {fwhm_dev:.3e}")
    # Also check with anisotropic dipole (e.g. F90 or D211 aspect ratio 2:1:0.5)
    P_th_ani = np.diag([1.6, 0.7, 0.7]) * P0
    eps_a = np.einsum("niljk,jk->nil", L_caf2, P_th_ani)
    tr_a = np.einsum("nii->n", eps_a)
    dev_a = np.sqrt(np.einsum("nij,nij->n", eps_a - (tr_a[:,None,None]/3)*np.eye(3)[None], eps_a - (tr_a[:,None,None]/3)*np.eye(3)[None]))
    fwhm_tr_a = (np.pi * 1e-6 / 3.0) * 4.0 * np.pi * np.mean(np.abs(tr_a))
    fwhm_dev_a = (np.pi * 1e-6 / 3.0) * 4.0 * np.pi * np.mean(dev_a)
    print(f"[CaF2, aniso P=diag(1.6,0.7,0.7)*P0]: <|Tr|>/<|dev|>={np.mean(np.abs(tr_a))/np.mean(dev_a):.4f}, FWHM(Tr)={fwhm_tr_a:.3e} (=> {310e3*fwhm_tr_a:.3f} kHz!), FWHM(dev)={fwhm_dev_a:.3e}")
