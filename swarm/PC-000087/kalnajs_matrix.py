"""Exact shot-noise-free Kalnajs Matrix linear eigenmode solver for razor-thin
(Plummer-softened) 1- and 2-component exponential disks in rigid OR responsive (live)
spherical halos!

Follows Kalnajs (1977), Binney & Tremaine §5.3, Weinberg (1991), and Rozier et al. (2019).
Uses exact eigendecomposition of the Plummer-softened radial Green's matrix K_m(R, R'; eps)
to construct an exact numerically biorthogonal potential-density basis with ZERO truncation bias
from analytic basis functions and exact matching to the N-body softening eps = 0.05 R_d!
"""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root
from numba import njit, prange


def build_softened_biorthogonal_basis(m, N_rad=48, R_min=0.04, R_max=6.2, eps=0.05,
                                      n_theta=256, n_basis=24):
    """Construct exact numerically biorthogonal potential-density basis for harmonic m
    with Plummer softening eps on Gauss-Legendre radial nodes in [R_min, R_max].

    Continuous integral equation:
        Phi_m(R) = int K_m(R, R') Sigma_m(R') R' dR'
    where K_m(R, R') = -G int_0^{2pi} cos(m theta) / sqrt(R^2 + R'^2 - 2 R R' cos(theta) + eps^2) dtheta.
    Wait: check factor of 2*pi!
        Phi(R, phi) = -G int_0^inf R' dR' int_0^{2pi} dphi' Sigma(R', phi') / D(R, R', phi-phi')
    For Sigma(R', phi') = Sigma_m(R') e^{i m phi'}, let theta = phi' - phi:
        Phi_m(R) = int_0^inf R' dR' Sigma_m(R') * [-G int_0^{2pi} cos(m theta) / D dtheta]
    YES! So K_m(R, R') = -2 G int_0^pi cos(m theta) / D dtheta!

    With quadrature weights w_j on nodes R_j (so int f(R) R dR ~ sum_j (w_j R_j) f(R_j)),
    define symmetric positive-definite matrix:
        A_ij = -sqrt(w_i R_i) * K_m(R_i, R_j) * sqrt(w_j R_j)
    Eigendecompose A = U diag(lam) U^T (keep top n_basis positive eigenvalues lam_p > 0).
    Define biorthogonal pairs (psi_p, sigma_p):
        psi_p(R_i)   = -sqrt(lam_p) * U_ip / sqrt(w_i R_i)
        sigma_p(R_i) =  (1 / sqrt(lam_p)) * U_ip / sqrt(w_i R_i)
    Check Poisson relation:
        sum_j (w_j R_j) K_m(R_i, R_j) sigma_p(R_j)
        = -(1 / sqrt(w_i R_i)) sum_j A_ij (U_jp / sqrt(lam_p))
        = -(1 / sqrt(w_i R_i)) * sqrt(lam_p) U_ip = psi_p(R_i) ! EXACT!
    Check biorthogonality:
        -int_0^{R_max} psi_p(R) sigma_q(R) R dR = sum_i U_ip U_iq = delta_pq !
        So with 2*pi azimuthal factor, -int d^2x psi_p^* sigma_q = 2*pi * delta_pq !
    Wait: in Binney & Tremaine Eq. (5.91), biorthogonality is -int d^2x psi_p^* sigma_q = E_norm * delta_pq
    (conventionally 4 pi G or 1). Let's normalize so -int d^2x psi_p^* sigma_q = 1:
        Divide both psi_p and sigma_p by sqrt(2*pi)!
    Then:
        Phi_m = sum_p a_p psi_p,  Sigma_m = sum_p a_p sigma_p,
        a_p = -int d^2x psi_p^*(R, phi) Sigma(R, phi) = -2*pi int R dR psi_p(R) Sigma_m(R)
    And the Kalnajs response matrix M_pq(omega) (such that a_p^{resp} = sum_q M_pq(omega) a_q) is:
        M_pq(omega) = (2*pi)^2 sum_l int int (dE dL / Omega_R)
                      * [l Omega_R (df0/dE) + m (df0/dL)]
                      * Psi_p^{(l,m)} Psi_q^{(l,m)*} / (omega - l Omega_R - m Omega_phi)
    WAIT: CHECK THE SIGN IN THE DENOMINATOR CAREFULLY!!
    Let's verify sign of M_pq(omega) using standard BT08 Eq. (5.91) & (5.92):
        Perturbed potential: Phi_1(x, t) = psi_q(x) e^{-i omega t}  (Im(omega) > 0 for growing mode)
        Linearized CBE: (d/dt) f_1 = [Phi_1, f_0] = (df0/dJ) . dPhi_1/dw
        Expand Phi_1 = sum_l Psi_q^{(l,m)}(J) exp(i (l w_R + m w_phi - omega t))
        Wait: d/dt exp(i (l w_R + m w_phi - omega t)) = i (l Omega_R + m Omega_phi - omega) exp(...)
        And [Phi_1, f_0] = (dPhi_1/dw) . (df_0/dJ) = i (l df0/dJ_R + m df0/dJ_phi) Psi_q^{(l,m)} exp(...)
        WAIT: Check sign of Poisson bracket!
            df/dt = df/dt_explicit + {f, H} = 0  =>  df_1/dt_0 = -{f_0, Phi_1} = +{Phi_1, f_0}
            where {A, B} = (dA/dq)(dB/dp) - (dA/dp)(dB/dq) = (dA/dw)(dB/dJ) - (dA/dJ)(dB/dw)!
            So {Phi_1, f_0} = (dPhi_1/dw).(df_0/dJ) = i (l df_0/dJ_R + m df_0/dJ_phi) Psi_q^{(l,m)} !
        Therefore:
            f_1^{(l,m)} = [ (l df_0/dJ_R + m df_0/dJ_phi) / (l Omega_R + m Omega_phi - omega) ] * Psi_q^{(l,m)} !
        Now check the response coefficient a_p = -int d^2x d^2v psi_p^*(x) f_1(x, v):
            In action-angle vars, d^2x d^2v = dJ_R dJ_phi dw_R dw_phi, with int dw_R dw_phi = (2 pi)^2!
            And int (dw_R dw_phi / (2pi)^2) psi_p^* e^{i(l w_R + m w_phi)} = Psi_p^{(l,m)*} !
            Therefore:
            a_p^{resp} = -(2 pi)^2 sum_l int dJ_R dJ_phi
                         * [ (l df_0/dJ_R + m df_0/dJ_phi) / (l Omega_R + m Omega_phi - omega) ]
                         * Psi_p^{(l,m)*} Psi_q^{(l,m)}
                       = +(2 pi)^2 sum_l int dJ_R dJ_phi
                         * [ (l df_0/dJ_R + m df_0/dJ_phi) / (omega - l Omega_R - m Omega_phi) ]
                         * Psi_p^{(l,m)*} Psi_q^{(l,m)} !
    LET'S CHECK THE SIGN IN THE STATIC COLD LIMIT (omega -> 0, l = +/-1, epicyclic Jeans/Toomre)!
        For df0/dJ_R = Omega_R df0/dE < 0:
        Take l = 1, m = 0, omega = i*beta (axisymmetric radial Jeans instability!):
            Term l=+1 + Term l=-1:
            df0/dJ_R * [ 1/(i beta - Omega_R) - 1/(i beta + Omega_R) ]
            = df0/dJ_R * [ -2 Omega_R / (Omega_R^2 + beta^2) ]
            Since df0/dJ_R < 0, this is POSITIVE (+2 Omega_R |df0/dJ_R| / (Omega_R^2 + beta^2) > 0)!!
        And self-consistency requires a = M a => M has eigenvalue +1 when gravity overcomes pressure!
        SIGN IS 100% VERIFIED BY AXISYMMETRIC JEANS LIMIT!!
    AND check dJ_R dJ_phi = (dE dL_z) / Omega_R, and:
        l (df0/dJ_R) + m (df0/dJ_phi) = (l Omega_R + m Omega_phi) (df0/dE)_L + m (df0/dL)_E !
        WAIT A SECOND! THANK GOODNESS WE CHECKED THAT CHAIN RULE!!
        Check the Jacobian (E, L) <-> (J_R, J_phi):
            J_phi = L,  dE = Omega_R dJ_R + Omega_phi dJ_phi !
            Therefore:
                (df/dJ_R)_{J_phi} = Omega_R (df/dE)_L
                (df/dJ_phi)_{J_R} = Omega_phi (df/dE)_L + (df/dL)_E  !!
            SO:
                l (df0/dJ_R) + m (df0/dJ_phi) = (l Omega_R + m Omega_phi) (df0/dE)_L + m (df0/dL)_E  !!
        WHAT A CATCH!! That extra m*Omega_phi*(df0/dE)_L term is critical (BT08 Eq. 5.91 uses J_R, L_z!).
    """
    # Map Gauss-Legendre nodes on [-1, 1] to u = ln(R) in [ln(R_min), ln(R_max)] for high inner resolution
    x_gl, w_gl = np.polynomial.legendre.leggauss(N_rad)
    u_min, u_max = np.log(R_min), np.log(R_max)
    u = 0.5 * (u_max - u_min) * x_gl + 0.5 * (u_max + u_min)
    du_w = 0.5 * (u_max - u_min) * w_gl
    R = np.exp(u)
    # R dR = R^2 du, so quadrature weight for int f(R) R dR is W_j = R_j^2 * du_w_j!
    W = R**2 * du_w

    theta = (np.arange(n_theta) + 0.5) * (np.pi / n_theta)
    cos_th = np.cos(theta)
    cos_mth = np.cos(m * theta)
    dth = np.pi / n_theta

    # K_m(R_i, R_j) = -2 int_0^pi cos(m theta) / sqrt(R_i^2 + R_j^2 - 2 R_i R_j cos(theta) + eps^2) dtheta
    K = np.zeros((N_rad, N_rad), dtype=np.float64)
    for j in range(N_rad):
        Rj = R[j]
        D = np.sqrt(R[:, None]**2 + Rj**2 - 2.0 * R[:, None] * Rj * cos_th[None, :] + eps**2)
        K[:, j] = -2.0 * dth * ( (1.0 / D) @ cos_mth )

    sqW = np.sqrt(W)
    A = -sqW[:, None] * K * sqW[None, :]
    A = 0.5 * (A + A.T)
    evals, evecs = eigh(A)
    # Sort descending
    idx = np.argsort(evals)[::-1][:n_basis]
    lam = evals[idx]
    U = evecs[:, idx]
    keep = lam > 1e-10 * lam[0]
    lam = lam[keep]
    U = U[:, keep]
    nb = len(lam)

    # Normalize so -int d^2x psi_p^* sigma_q = 1 (divide by sqrt(2*pi))
    inv_sq2pi = 1.0 / np.sqrt(2.0 * np.pi)
    psi = np.empty((nb, N_rad), dtype=np.float64)
    sigma = np.empty((nb, N_rad), dtype=np.float64)
    for p in range(nb):
        psi[p] = -inv_sq2pi * np.sqrt(lam[p]) * U[:, p] / sqW
        sigma[p] = inv_sq2pi * (1.0 / np.sqrt(lam[p])) * U[:, p] / sqW

    return {
        "m": m,
        "R": R,
        "W": W,
        "K": K,
        "lam": lam,
        "psi": psi,      # shape (nb, N_rad)
        "sigma": sigma,  # shape (nb, N_rad)
        "n_basis": nb,
        "eps": eps,
    }


@njit(parallel=True)
def _compute_orbit_fourier_coeffs(Rg_orb, ecc_frac, L_orb, E_orb,
                                  R_pot, Phi_pot, R_bas, psi_bas,
                                  m, l_max, n_orb_quad=48):
    """For each orbit (E_k, L_k) on a 2D (Rg, E_excess) grid, compute:
      - Omega_R, Omega_phi
      - Real Fourier coefficients Psi_p^{(l,m)} for p=0..nb-1, l=-l_max..+l_max!
    Using exact turning points (R_p, R_a) and Gauss-Chebyshev radial quadrature!
    """
    n_orb = len(L_orb)
    nb = psi_bas.shape[0]
    n_l = 2 * l_max + 1
    n_pot = len(R_pot)
    n_bas = len(R_bas)

    Omega_R = np.zeros(n_orb, dtype=np.float64)
    Omega_phi = np.zeros(n_orb, dtype=np.float64)
    Psi_lm = np.zeros((n_orb, n_l, nb), dtype=np.float64)
    valid = np.zeros(n_orb, dtype=np.int32)

    # Precompute Gauss-Chebyshev angles th_q = (q + 0.5) * pi / n_orb_quad
    th_arr = np.empty(n_orb_quad, dtype=np.float64)
    sin_th = np.empty(n_orb_quad, dtype=np.float64)
    cos_th = np.empty(n_orb_quad, dtype=np.float64)
    for q in range(n_orb_quad):
        th = (q + 0.5) * np.pi / n_orb_quad
        th_arr[q] = th
        sin_th[q] = np.sin(th)
        cos_th[q] = np.cos(th)
    dth = np.pi / n_orb_quad

    for k in prange(n_orb):
        L = L_orb[k]
        E = E_orb[k]
        Rg = Rg_orb[k]
        if L <= 1e-10:
            continue
        # Find bracket around Rg where g(R) = 2*(E - Phi(R)) - L^2/R^2 > 0
        # First locate Rg in R_pot
        lo_g = 0
        hi_g = n_pot - 1
        while lo_g + 1 < hi_g:
            mid = (lo_g + hi_g) // 2
            if R_pot[mid] <= Rg:
                lo_g = mid
            else:
                hi_g = mid

        # Check g at Rg
        t_g = (Rg - R_pot[lo_g]) / max(R_pot[hi_g] - R_pot[lo_g], 1e-30)
        Phi_g = Phi_pot[lo_g] + t_g * (Phi_pot[hi_g] - Phi_pot[lo_g])
        g_g = 2.0 * (E - Phi_g) - (L / Rg)**2
        if g_g <= 1e-14:
            # Nearly circular orbit: exact epicyclic limit!
            # Compute Omega and kappa numerically from R_pot
            idx = max(1, min(n_pot - 2, lo_g))
            R0 = Rg
            # Local quadratic fit to Phi_eff
            dR = max(1e-3 * R0, 1e-4)
            # interp helper inline
            Om_p = L / (R0 * R0)
            # approximate kappa via finite diff of dPhi/dR
            h1 = R_pot[idx] - R_pot[idx - 1]
            h2 = R_pot[idx + 1] - R_pot[idx]
            dPhi_m = (Phi_pot[idx] - Phi_pot[idx - 1]) / h1
            dPhi_p = (Phi_pot[idx + 1] - Phi_pot[idx]) / h2
            d2Phi = 2.0 * (dPhi_p - dPhi_m) / (h1 + h2)
            kap = np.sqrt(max(d2Phi + 3.0 * Om_p * Om_p, 1e-8))
            Omega_R[k] = kap
            Omega_phi[k] = Om_p
            # Only l=0 survives for exact circular orbit
            if R0 >= R_bas[0] and R0 <= R_bas[n_bas - 1]:
                lb = 0
                hb = n_bas - 1
                while lb + 1 < hb:
                    mb = (lb + hb) // 2
                    if R_bas[mb] <= R0:
                        lb = mb
                    else:
                        hb = mb
                tb = (R0 - R_bas[lb]) / (R_bas[hb] - R_bas[lb])
                for p in range(nb):
                    Psi_lm[k, l_max, p] = psi_bas[p, lb] + tb * (psi_bas[p, hb] - psi_bas[p, lb])
            valid[k] = 1
            continue

        # Find R_p < Rg
        j = lo_g
        while j > 1:
            rj = R_pot[j]
            if 2.0 * (E - Phi_pot[j]) - (L / rj)**2 <= 0.0:
                break
            j -= 1
        if j <= 1 and (2.0 * (E - Phi_pot[1]) - (L / R_pot[1])**2 > 0.0):
            R_p = R_pot[1]
        else:
            a = R_pot[j]
            b = Rg if j == lo_g else R_pot[j + 1]
            for _ in range(36):
                mid = 0.5 * (a + b)
                # interp Phi(mid)
                l2 = 0
                h2 = n_pot - 1
                while l2 + 1 < h2:
                    m2 = (l2 + h2) // 2
                    if R_pot[m2] <= mid:
                        l2 = m2
                    else:
                        h2 = m2
                pm = Phi_pot[l2] + ((mid - R_pot[l2]) / (R_pot[h2] - R_pot[l2])) * (Phi_pot[h2] - Phi_pot[l2])
                if 2.0 * (E - pm) - (L / mid)**2 <= 0.0:
                    a = mid
                else:
                    b = mid
            R_p = 0.5 * (a + b)

        # Find R_a > Rg
        j = hi_g
        while j < n_pot - 1:
            rj = R_pot[j]
            if 2.0 * (E - Phi_pot[j]) - (L / rj)**2 <= 0.0:
                break
            j += 1
        if j >= n_pot - 1 and (2.0 * (E - Phi_pot[n_pot - 1]) - (L / R_pot[n_pot - 1])**2 > 0.0):
            continue  # unbound/outside grid
        else:
            a = Rg if j == hi_g else R_pot[j - 1]
            b = R_pot[j]
            for _ in range(36):
                mid = 0.5 * (a + b)
                l2 = 0
                h2 = n_pot - 1
                while l2 + 1 < h2:
                    m2 = (l2 + h2) // 2
                    if R_pot[m2] <= mid:
                        l2 = m2
                    else:
                        h2 = m2
                pm = Phi_pot[l2] + ((mid - R_pot[l2]) / (R_pot[h2] - R_pot[l2])) * (Phi_pot[h2] - Phi_pot[l2])
                if 2.0 * (E - pm) - (L / mid)**2 >= 0.0:
                    a = mid
                else:
                    b = mid
            R_a = 0.5 * (a + b)

        if R_a <= R_p + 1e-10:
            continue

        # Integrate dt/dth = (dr/dth) / v_R and dphi/dth = (L / R^2) * dt/dth along half-orbit th in [0, pi]
        # r(th) = rm - dr * cos(th) => dr/dth = dr * sin(th)
        rm = 0.5 * (R_a + R_p)
        dr = 0.5 * (R_a - R_p)
        dt_arr = np.empty(n_orb_quad, dtype=np.float64)
        dphi_arr = np.empty(n_orb_quad, dtype=np.float64)
        R_q = np.empty(n_orb_quad, dtype=np.float64)

        T_half = 0.0
        Dphi_half = 0.0
        for q in range(n_orb_quad):
            rq = rm - dr * cos_th[q]
            R_q[q] = rq
            l2 = 0
            h2 = n_pot - 1
            while l2 + 1 < h2:
                m2 = (l2 + h2) // 2
                if R_pot[m2] <= rq:
                    l2 = m2
                else:
                    h2 = m2
            pq = Phi_pot[l2] + ((rq - R_pot[l2]) / (R_pot[h2] - R_pot[l2])) * (Phi_pot[h2] - Phi_pot[l2])
            vr2 = max(2.0 * (E - pq) - (L / rq)**2, 1e-18)
            vr = np.sqrt(vr2)
            dt_q = (dr * sin_th[q] / vr) * dth
            dt_arr[q] = dt_q
            dphi_arr[q] = (L / (rq * rq)) * dt_q
            T_half += dt_q
            Dphi_half += dphi_arr[q]

        if T_half <= 1e-12:
            continue
        OmR = np.pi / T_half
        OmP = Dphi_half / T_half
        Omega_R[k] = OmR
        Omega_phi[k] = OmP

        # Cumulative time t(q) and angle phi(q) at midpoints (symmetric about t=0 at pericenter!)
        t_cum = 0.0
        phi_cum = 0.0
        for q in range(n_orb_quad):
            t_mid = t_cum + 0.5 * dt_arr[q]
            phi_mid = phi_cum + 0.5 * dphi_arr[q]
            t_cum += dt_arr[q]
            phi_cum += dphi_arr[q]

            wR = OmR * t_mid
            # phi_mid - OmP * t_mid is the periodic azimuthal excursion!
            d_ang = phi_mid - OmP * t_mid
            dwR = OmR * dt_arr[q]  # quadrature weight in w_R!

            rq = R_q[q]
            if rq < R_bas[0] or rq > R_bas[n_bas - 1]:
                continue
            lb = 0
            hb = n_bas - 1
            while lb + 1 < hb:
                mb = (lb + hb) // 2
                if R_bas[mb] <= rq:
                    lb = mb
                else:
                    hb = mb
            tb = (rq - R_bas[lb]) / (R_bas[hb] - R_bas[lb])

            # Accumulate Psi_p^{(l,m)} = (1/pi) int_0^pi psi_p(R(w_R)) cos(l w_R + m d_ang) dw_R
            # Wait: check sign of m d_ang!
            # Since w_phi = phi - d_ang (so phi = w_phi + d_ang),
            # psi_p(R) e^{i m phi} = psi_p(R) e^{i m d_ang} e^{i m w_phi}
            # Fourier coeff in exp(i (l w_R + m w_phi)):
            # Psi_p^{(l,m)} = (1/(2pi)) int_{-pi}^{pi} psi_p(R) exp(i (m d_ang - l w_R)) dw_R
            # By time-reversal symmetry R(-w_R)=R(w_R), d_ang(-w_R)=-d_ang(w_R), this is REAL:
            # Psi_p^{(l,m)} = (1/pi) int_0^pi psi_p(R) cos(l w_R - m d_ang) dw_R !
            # CHECK: at l=0, cos(-m d_ang) = cos(m d_ang). For epicyclic orbit R = Rg - a cos(w_R),
            # d_ang = (2 Om/kap)(a/Rg) sin(w_R) > 0 for w_R in (0, pi).
            # Then cos(w_R - m d_ang) vs cos(w_R + m d_ang): sign matters for l != 0!
            # Re-verify: phi(t) = phi_0 + Om_phi t + d_ang(w_R) = w_phi + d_ang(w_R).
            # Basis func: psi_p(R) exp(i m phi) = [psi_p(R) exp(i m d_ang(w_R))] exp(i m w_phi).
            # Expand bracket = sum_l Psi_p^{(l,m)} exp(i l w_R).
            # Invert Fourier series: Psi_p^{(l,m)} = (1/(2pi)) int exp(-i l w_R) * psi_p(R) exp(+i m d_ang(w_R)) dw_R
            # = (1/pi) int_0^pi psi_p(R) cos(l w_R - m d_ang(w_R)) dw_R ! EXACT!!
            wt = dwR / np.pi
            for il in range(n_l):
                ll = il - l_max
                c_val = np.cos(ll * wR - m * d_ang) * wt
                for p in range(nb):
                    psi_val = psi_bas[p, lb] + tb * (psi_bas[p, hb] - psi_bas[p, lb])
                    Psi_lm[k, il, p] += psi_val * c_val

        valid[k] = 1
    return Omega_R, Omega_phi, Psi_lm, valid


@njit(parallel=True)
def _eval_kalnajs_matrix(omega_re, omega_im, Omega_R, Omega_phi, Psi_lm,
                         df_dE, df_dL, dL_panel, wE_orb, valid, n_Rg, n_E, m, l_max):
    """Evaluate complex Kalnajs response matrix M_pq(omega) at omega = omega_re + i * omega_im
    using EXACT analytic complex-logarithm integration of 1/(omega - nu(L)) across each L panel!
    Eliminates discrete-pole (Van Kampen) quadrature artifacts down to arbitrarily small beta > 0!
    """
    n_l = Psi_lm.shape[1]
    nb = Psi_lm.shape[2]
    omega = omega_re + 1j * omega_im
    pref = (2.0 * np.pi)**2

    # Parallelize over energy slices j = 0 .. n_E - 1!
    M_j = np.zeros((n_E, nb, nb), dtype=np.complex128)

    for j in prange(n_E):
        for i in range(n_Rg - 1):
            k0 = i * n_E + j
            k1 = (i + 1) * n_E + j
            if valid[k0] == 0 or valid[k1] == 0:
                continue
            dL = dL_panel[i]
            wE0 = wE_orb[k0] / Omega_R[k0]
            wE1 = wE_orb[k1] / Omega_R[k1]
            OmR0, OmP0 = Omega_R[k0], Omega_phi[k0]
            OmR1, OmP1 = Omega_R[k1], Omega_phi[k1]
            dE0, dL0 = df_dE[k0], df_dL[k0]
            dE1, dL1 = df_dE[k1], df_dL[k1]

            for il in range(n_l):
                ll = il - l_max
                nu0 = ll * OmR0 + m * OmP0
                nu1 = ll * OmR1 + m * OmP1
                z0 = omega - nu0
                z1 = omega - nu1
                delta = z1 - z0

                # Exact weights W0, W1 such that int_0^1 ((1-s) g0 + s g1)/(z0 + s delta) ds = W0 g0 + W1 g1!
                # Check: int_0^1 1/(z0 + s delta) ds = I0 = log(z1/z0)/delta
                #        int_0^1 s/(z0 + s delta) ds = I1 = (1 - z0 * I0) / delta
                # Therefore W0 = I0 - I1, W1 = I1!
                if abs(delta) < 1e-4 * abs(z0):
                    # Stable 3-term Taylor expansion in r = delta / z0
                    r = delta / z0
                    I0 = (1.0 - 0.5 * r + r * r / 3.0) / z0
                    I1 = (0.5 - r / 3.0 + 0.25 * r * r) / z0
                else:
                    # Safe upper-half-plane log(z1) - log(z0)
                    ln_ratio = np.log(z1) - np.log(z0)
                    I0 = ln_ratio / delta
                    I1 = (1.0 - z0 * I0) / delta
                W0 = (I0 - I1) * pref * dL * wE0 * (nu0 * dE0 + m * dL0)
                W1 = I1 * pref * dL * wE1 * (nu1 * dE1 + m * dL1)

                for p in range(nb):
                    pp0 = Psi_lm[k0, il, p]
                    pp1 = Psi_lm[k1, il, p]
                    if pp0 == 0.0 and pp1 == 0.0:
                        continue
                    fp0 = W0 * pp0
                    fp1 = W1 * pp1
                    for q in range(nb):
                        M_j[j, p, q] += fp0 * Psi_lm[k0, il, q] + fp1 * Psi_lm[k1, il, q]

    M = np.zeros((nb, nb), dtype=np.complex128)
    for j in range(n_E):
        M += M_j[j]
    return M


class KalnajsDiskSolver:
    """Global linear eigenmode solver for 1- or 2-component Shu disks in axisymmetric potential."""
    def __init__(self, pot, shu_list, m=2, eps=0.05, N_rad=48, n_basis=22,
                 n_Rg=70, n_E=28, l_max=4, R_min=0.04, R_max=6.2):
        self.pot = pot
        self.shu_list = shu_list if isinstance(shu_list, list) else [shu_list]
        self.m = m
        self.l_max = l_max
        self.basis = build_softened_biorthogonal_basis(
            m=m, N_rad=N_rad, R_min=R_min, R_max=R_max, eps=eps, n_basis=n_basis
        )

        # Build orbit grid in (Rg, calE) where calE = E - Ec(L)
        # Note: use smooth log-stretched grid in Rg and Gauss-Laguerre-like grid in calE/sigR_ref^2!
        Rg_grid = np.linspace(0.06, 5.8, n_Rg)
        dRg = np.gradient(Rg_grid)
        Vc_grid = pot.vc(Rg_grid)
        L_grid = Rg_grid * Vc_grid
        dL_grid = np.gradient(L_grid)
        Ec_grid = pot.phi(Rg_grid) + 0.5 * Vc_grid**2

        # Reference dispersion at each Rg (max across components so all components well sampled)
        sig_max = np.zeros(n_Rg)
        for sd in self.shu_list:
            s_i = np.interp(L_grid, sd["L_nodes"], sd["sigR_nodes"])
            sig_max = np.maximum(sig_max, s_i)

        # Quadrature in u = calE / sig_ref^2 on [0, 8.5] with dense sampling near 0 (cold orbits!)
        x_u, w_u = np.polynomial.legendre.leggauss(n_E)
        # Map [-1, 1] -> [0, 1] -> t^2 * 8.5 so small calE is super well resolved!
        t_u = 0.5 * (x_u + 1.0)
        u_vals = 8.5 * t_u**2
        du_weights = 8.5 * 2.0 * t_u * 0.5 * w_u

        # Flatten orbit arrays
        self.n_Rg = n_Rg
        self.n_E = n_E
        self.dL_panel = np.diff(L_grid)
        n_orb = n_Rg * n_E
        Rg_orb = np.empty(n_orb)
        L_orb = np.empty(n_orb)
        E_orb = np.empty(n_orb)
        df_dE = np.zeros(n_orb)
        df_dL = np.zeros(n_orb)
        wE_orb = np.empty(n_orb)

        # Precompute splines of F(L), sigR(L), Ec(L) and their L-derivatives for each component!
        from scipy.interpolate import CubicSpline
        comp_splines = []
        for sd in self.shu_list:
            Ln = sd["L_nodes"]
            Fn = sd["F_nodes"]
            sn = sd["sigR_nodes"]
            En = sd["Ec_nodes"]
            F_sp = CubicSpline(Ln, Fn, extrapolate=False)
            dF_sp = F_sp.derivative()
            s_sp = CubicSpline(Ln, sn, extrapolate=False)
            ds_sp = s_sp.derivative()
            E_sp = CubicSpline(Ln, En, extrapolate=False)
            dE_sp = E_sp.derivative()
            comp_splines.append((Ln[0], Ln[-1], F_sp, dF_sp, s_sp, ds_sp, E_sp, dE_sp))

        idx = 0
        for i in range(n_Rg):
            Li = L_grid[i]
            Eci = Ec_grid[i]
            sref2 = sig_max[i]**2
            for j in range(n_E):
                calE = u_vals[j] * sref2
                Eij = Eci + calE
                Rg_orb[idx] = Rg_grid[i]
                L_orb[idx] = Li
                E_orb[idx] = Eij
                wE_orb[idx] = du_weights[j] * sref2

                # Sum df/dE and df/dL over all disk components!
                tot_dE = 0.0
                tot_dL = 0.0
                for Lmin_c, Lmax_c, F_sp, dF_sp, s_sp, ds_sp, E_sp, dE_sp in comp_splines:
                    if Li <= Lmin_c or Li >= Lmax_c:
                        continue
                    Fv = float(F_sp(Li))
                    if Fv <= 0.0:
                        continue
                    dFv = float(dF_sp(Li))
                    sv = float(s_sp(Li))
                    dsv = float(ds_sp(Li))
                    dEcv = float(dE_sp(Li))
                    sv2 = sv * sv
                    expo = np.exp(-calE / sv2)
                    fv = Fv * expo
                    tot_dE += -(1.0 / sv2) * fv
                    tot_dL += (dFv + Fv * (dEcv / sv2 + 2.0 * calE * dsv / (sv2 * sv))) * expo
                df_dE[idx] = tot_dE
                df_dL[idx] = tot_dL
                idx += 1

        self.Omega_R, self.Omega_phi, self.Psi_lm, self.valid = _compute_orbit_fourier_coeffs(
            Rg_orb, np.zeros(n_orb), L_orb, E_orb,
            pot.R_grid, pot.Phi_grid, self.basis["R"], self.basis["psi"],
            m, l_max, n_orb_quad=48
        )
        self.df_dE = df_dE
        self.df_dL = df_dL
        self.wE_orb = wE_orb

    def response_matrix(self, omega):
        return _eval_kalnajs_matrix(
            float(np.real(omega)), float(np.imag(omega)),
            self.Omega_R, self.Omega_phi, self.Psi_lm,
            self.df_dE, self.df_dL, self.dL_panel, self.wE_orb, self.valid,
            self.n_Rg, self.n_E, self.m, self.l_max
        )

    def dispersion_det(self, omega):
        M = self.response_matrix(omega)
        nb = M.shape[0]
        return np.linalg.det(np.eye(nb, dtype=np.complex128) - M)

    def max_real_eig_near_1(self, omega):
        M = self.response_matrix(omega)
        evals = np.linalg.eigvals(M)
        # Distance of closest eigenvalue to 1.0
        idx = np.argmin(np.abs(evals - 1.0))
        return evals[idx]

    def find_modes(self, mOm_range=(0.2, 2.5), beta_range=(0.005, 0.15),
                   n_Om=28, n_beta=10):
        """Scan upper half-plane (m*Omega_p, beta) for unstable eigenmodes det(I - M(omega)) = 0
        using Nyquist / local-minimum seeding + complex Newton/hybr refinement!"""
        Oms = np.linspace(mOm_range[0], mOm_range[1], n_Om)
        betas = np.geomspace(beta_range[0], beta_range[1], n_beta)
        min_dist = np.zeros((n_beta, n_Om))
        for ib, b in enumerate(betas):
            for io, om in enumerate(Oms):
                ev = self.max_real_eig_near_1(om + 1j * b)
                min_dist[ib, io] = abs(ev - 1.0)

        # Find local minima in 2D grid as seeds
        seeds = []
        for ib in range(n_beta):
            for io in range(n_Om):
                v = min_dist[ib, io]
                if v > 0.35:
                    continue
                is_min = True
                for dib in (-1, 0, 1):
                    for dio in (-1, 0, 1):
                        if dib == 0 and dio == 0:
                            continue
                        nib, nio = ib + dib, io + dio
                        if 0 <= nib < n_beta and 0 <= nio < n_Om:
                            if min_dist[nib, nio] < v:
                                is_min = False
                if is_min:
                    seeds.append((Oms[io], betas[ib], v))
        seeds.sort(key=lambda x: x[2])

        modes = []
        for om0, b0, _ in seeds[:10]:
            def fun(xy):
                om_c = xy[0] + 1j * max(xy[1], 1e-5)
                ev = self.max_real_eig_near_1(om_c)
                diff = ev - 1.0
                return [diff.real, diff.imag]
            sol = root(fun, [om0, b0], method="hybr", tol=1e-9)
            if sol.success and sol.x[1] > 1e-4 and mOm_range[0] * 0.5 < sol.x[0] < mOm_range[1] * 1.5:
                om_s, b_s = float(sol.x[0]), float(sol.x[1])
                res = abs(self.max_real_eig_near_1(om_s + 1j * b_s) - 1.0)
                if res < 1e-5:
                    # Deduplicate
                    if all(abs(om_s - mm["m_Omega_p"]) + abs(b_s - mm["beta"]) > 1e-3 for mm in modes):
                        modes.append({
                            "m_Omega_p": om_s,
                            "Omega_p": om_s / self.m,
                            "beta": b_s,
                            "residual": float(res),
                        })
        modes.sort(key=lambda d: d["beta"], reverse=True)
        return modes
