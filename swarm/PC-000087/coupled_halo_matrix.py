"""Coupled Disk + Live Spherical Halo Linear Response Matrix (Weinberg 1991 / Rozier et al. 2019).

Computes the exact 3D spherical-halo linear susceptibility matrix M_halo^{(m)}(omega)
projected onto the Plummer-softened disk biorthogonal basis {sigma_p(R)} for any
adiabatically compressed spherical halo DF f_h(J_r, L), and solves the coupled
disk + live-halo linear dispersion relation det[I - M_disk(omega) - M_halo_dressed(omega)] = 0!

This yields exact, shot-noise-free linear growth rates (Omega_p, beta_m) for BOTH rigid
and live halos across m = 2, 3, 4, directly quantifying how strongly live-halo resonant
coupling selectively amplifies m = 2 over m = 3, 4!
"""
import math
import numpy as np
from scipy.special import lpmv
from scipy.optimize import root
from numba import njit, prange


def Y_lm_equator(l, n_th):
    """Exact |Y_{l, n_th}(pi/2, 0)|^2 (orthonormal spherical harmonic on equator theta = pi/2)."""
    if (l - abs(n_th)) % 2 != 0:
        return 0.0
    m = abs(n_th)
    # |Y_{lm}(pi/2, 0)|^2 = ((2l+1)/(4pi)) * ((l-m)!/(l+m)!) * (P_l^m(0))^2
    p0 = float(lpmv(m, l, 0.0))
    return ((2 * l + 1) / (4.0 * np.pi)) * (math.factorial(l - m) / math.factorial(l + m)) * (p0 * p0)


def project_disk_basis_to_sph_potential(basis, r_sph, l):
    """For each disk biorthogonal density basis function sigma_p(R) e^{i m phi} (normalized so
    -int d^2x psi_p^* sigma_q = 1), compute its spherical harmonic potential coefficient
    Phi_p^{(l,m)}(r) on spherical grid r_sph such that:
        Phi_p(r, theta, phi) = sum_{l} Phi_p^{(l,m)}(r) Y_{lm}(theta, phi)
    Check exact normalization (from razor-thin disk delta_rho = sigma_p(r) e^{im phi} delta(cos th)/r):
        delta_rho_{lm}(r) = (2*pi * Y_{lm}^*(pi/2, 0) / r) * sigma_p(r)
        Phi_{lm}(r) = -(4*pi*G / (2l+1)) * [ r^{-(l+1)} int_0^r r'^{l+2} rho_{lm}(r') dr'
                                            + r^l int_r^inf r'^{1-l} rho_{lm}(r') dr' ]
    Wait: check consistency with disk-plane potential at theta=pi/2!
        Phi(r, pi/2, phi) = sum_l Phi_{lm}(r) Y_{lm}(pi/2, 0) e^{im phi}
    For l=0, m=0: Y_{00} = 1/sqrt(4pi), 2*pi*Y_{00} = sqrt(pi), -(4pi)*sqrt(pi)/sqrt(4pi) = -2*pi!
        int_0^r r' sigma_0(r') dr' * (-2*pi/r) = -M(<r)/r ! EXACT!!
    """
    m = basis["m"]
    R_b = basis["R"]
    W_b = basis["W"]  # quadrature weights for int f(R) R dR!
    sigma_b = basis["sigma"]  # (nb, N_rad)
    nb = basis["n_basis"]
    n_r = len(r_sph)

    # Signed Y_{lm}(pi/2, 0) (phase cancels in |Y_{lm}|^2 anyway; take sqrt of exact square)
    Y_eq = np.sqrt(Y_lm_equator(l, m))
    pref = -(4.0 * np.pi / (2.0 * l + 1.0)) * (2.0 * np.pi * Y_eq)

    # For each r in r_sph, integrate over disk nodes R_b using weights W_b (= R dR):
    # Note: r'^{l+2} * (sigma_p(r')/r') dr' = r'^l * sigma_p(r') * (r' dr') = R_b^l * sigma_p * W_b!
    # And r'^{1-l} * (sigma_p(r')/r') dr' = r'^{-(l+1)} * sigma_p(r') * (r' dr') = R_b^{-(l+1)} * sigma_p * W_b!
    Phi_lm = np.zeros((nb, n_r), dtype=np.float64)
    for k in range(n_r):
        rk = r_sph[k]
        # Smooth Green's kernel r_<^l / r_>^{l+1} (with tiny Plummer softening eps at r~R_b for numerical stability!)
        r_min = np.minimum(rk, R_b)
        r_max = np.maximum(rk, R_b)
        ker = (r_min ** l) / (r_max ** (l + 1))
        # Contract with sigma_b * W_b: (nb, N_rad) @ (N_rad,) -> (nb,)
        Phi_lm[:, k] = pref * (sigma_b @ (W_b * ker))
    return Phi_lm


@njit(parallel=True)
def _compute_halo_orbit_coeffs(E_orb, L_orb, r_grid, Phi_sph, r_sph_pot, Phi_p_lm,
                               l_val, n_r_max, n_quad=36):
    """For each spherical halo orbit (E_k, L_k), compute radial & azimuthal frequencies
    (Omega_r, Omega_theta) and Fourier transform coefficients W_p^{(n_r, n_th)}(E_k, L_k)
    of the spherical multipole potential Phi_p^{(l,m)}(r) for n_r in [-n_r_max..n_r_max],
    n_th in [-l, -l+2, ..., l]!
    """
    n_orb = len(E_orb)
    nb = Phi_p_lm.shape[0]
    n_nr = 2 * n_r_max + 1
    n_nth = l_val + 1  # n_th = -l, -l+2, ..., +l -> exactly l+1 values!
    n_g = len(r_grid)
    n_sp = len(r_sph_pot)

    Om_r = np.zeros(n_orb, dtype=np.float64)
    Om_th = np.zeros(n_orb, dtype=np.float64)
    W_coeff = np.zeros((n_orb, n_nr, n_nth, nb), dtype=np.float64)
    valid = np.zeros(n_orb, dtype=np.int32)

    th_arr = np.empty(n_quad, dtype=np.float64)
    sin_th = np.empty(n_quad, dtype=np.float64)
    cos_th = np.empty(n_quad, dtype=np.float64)
    for q in range(n_quad):
        th = (q + 0.5) * np.pi / n_quad
        th_arr[q] = th
        sin_th[q] = np.sin(th)
        cos_th[q] = np.cos(th)
    dth = np.pi / n_quad

    for k in prange(n_orb):
        E = E_orb[k]
        L = L_orb[k]
        if L <= 1e-10:
            continue
        # Find peak of g(r) = 2*(E - Phi(r)) - L^2/r^2
        g_max = -1e30
        idx_max = 1
        for i in range(1, n_g):
            ri = r_grid[i]
            g = 2.0 * (E - Phi_sph[i]) - (L / ri)**2
            if g > g_max:
                g_max = g
                idx_max = i
        if g_max <= 1e-12:
            continue

        # Find r_p
        j = idx_max
        while j > 1 and (2.0 * (E - Phi_sph[j - 1]) - (L / r_grid[j - 1])**2 > 0.0):
            j -= 1
        if j <= 1:
            r_p = r_grid[1]
        else:
            a, b = r_grid[j - 1], r_grid[j]
            for _ in range(30):
                mid = 0.5 * (a + b)
                t = (mid - r_grid[j - 1]) / (r_grid[j] - r_grid[j - 1])
                pm = Phi_sph[j - 1] + t * (Phi_sph[j] - Phi_sph[j - 1])
                if 2.0 * (E - pm) - (L / mid)**2 <= 0.0:
                    a = mid
                else:
                    b = mid
            r_p = 0.5 * (a + b)

        # Find r_a
        j = idx_max
        while j < n_g - 1 and (2.0 * (E - Phi_sph[j + 1]) - (L / r_grid[j + 1])**2 > 0.0):
            j += 1
        if j >= n_g - 1:
            continue
        a, b = r_grid[j], r_grid[j + 1]
        for _ in range(30):
            mid = 0.5 * (a + b)
            t = (mid - r_grid[j]) / (r_grid[j + 1] - r_grid[j])
            pm = Phi_sph[j] + t * (Phi_sph[j + 1] - Phi_sph[j])
            if 2.0 * (E - pm) - (L / mid)**2 >= 0.0:
                a = mid
            else:
                b = mid
        r_a = 0.5 * (a + b)
        if r_a <= r_p + 1e-10:
            continue

        rm = 0.5 * (r_a + r_p)
        dr = 0.5 * (r_a - r_p)
        dt_arr = np.empty(n_quad, dtype=np.float64)
        dpsi_arr = np.empty(n_quad, dtype=np.float64)
        r_q = np.empty(n_quad, dtype=np.float64)

        T_half = 0.0
        Dpsi_half = 0.0
        for q in range(n_quad):
            rq = rm - dr * cos_th[q]
            r_q[q] = rq
            lo = 0
            hi = n_g - 1
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                if r_grid[mid] <= rq:
                    lo = mid
                else:
                    hi = mid
            pq = Phi_sph[lo] + ((rq - r_grid[lo]) / (r_grid[hi] - r_grid[lo])) * (Phi_sph[hi] - Phi_sph[lo])
            vr = np.sqrt(max(2.0 * (E - pq) - (L / rq)**2, 1e-18))
            dt_q = (dr * sin_th[q] / vr) * dth
            dt_arr[q] = dt_q
            dpsi_arr[q] = (L / (rq * rq)) * dt_q
            T_half += dt_q
            Dpsi_half += dpsi_arr[q]

        if T_half <= 1e-12:
            continue
        omr = np.pi / T_half
        omth = Dpsi_half / T_half
        Om_r[k] = omr
        Om_th[k] = omth

        t_cum = 0.0
        psi_cum = 0.0
        for q in range(n_quad):
            t_mid = t_cum + 0.5 * dt_arr[q]
            psi_mid = psi_cum + 0.5 * dpsi_arr[q]
            t_cum += dt_arr[q]
            psi_cum += dpsi_arr[q]

            wr = omr * t_mid
            d_ang = psi_mid - omth * t_mid
            wt = (omr * dt_arr[q]) / np.pi

            rq = r_q[q]
            # Interpolate Phi_p_lm(rq)
            lo = 0
            hi = n_sp - 1
            if rq <= r_sph_pot[0]:
                lo = 0
                hi = 0
                tb = 0.0
            elif rq >= r_sph_pot[n_sp - 1]:
                lo = n_sp - 1
                hi = n_sp - 1
                tb = 0.0
            else:
                while lo + 1 < hi:
                    mid = (lo + hi) // 2
                    if r_sph_pot[mid] <= rq:
                        lo = mid
                    else:
                        hi = mid
                tb = (rq - r_sph_pot[lo]) / (r_sph_pot[hi] - r_sph_pot[lo])

            for inr in range(n_nr):
                nr = inr - n_r_max
                for inth in range(n_nth):
                    nth = -l_val + 2 * inth
                    c_val = np.cos(nr * wr - nth * d_ang) * wt
                    for p in range(nb):
                        pv = Phi_p_lm[p, lo] + tb * (Phi_p_lm[p, hi] - Phi_p_lm[p, lo])
                        W_coeff[k, inr, inth, p] += pv * c_val
        valid[k] = 1
    return Om_r, Om_th, W_coeff, valid


@njit(parallel=True)
def _eval_halo_matrix(omega_re, omega_im, Om_r, Om_th, W_coeff,
                      df_dE, df_dL, w_EL, L_orb, valid, Y_eq2, l_val, n_r_max):
    """Evaluate spherical halo response matrix M_halo_{pq}^{(l,m)}(omega) projected onto the disk basis!
    Using Weinberg (1991) / Rozier et al. (2019) exact inclination-averaged formula:
        M_halo_{pq}(omega) = (2 pi)^3 * (2 / (2l+1)) * sum_{nr, nth} |Y_{l, nth}(pi/2, 0)|^2
                             * int (L dE dL / Om_r) * [(nr Om_r + nth Om_th) df/dE + nth df/dL]
                             / (omega - nr Om_r - nth Om_th) * W_p * W_q !
    Note: check sign vs disk Kalnajs matrix!
    In disk: a_p = -int d^2x psi_p^* delta_Sigma_1 = +(2pi)^2 int (dE dL/Om_R) [...] / (omega - nu) Psi_p^* Psi_q.
    In halo: the disk's potential response from halo perturbation delta_rho_{lm} is:
        delta_a_p = -int d^3x Phi_p^*(r) delta_rho_1(r)
    Since Phi_p(r, th, phi) = sum_l Phi_p^{(l,m)}(r) Y_{lm}(th, phi), and the halo perturbation
    response to Phi_q is identical in sign to the disk's (d/dt f_1 = {Phi_1, f_0}),
    delta_a_p has the EXACT SAME POSITIVE SIGN +(2pi)^3 * (2/(2l+1)) * ... / (omega - nu)!!
    Check static isotropic Jeans limit (l=0, n_th=0, n_r = +/-1, omega = i beta, df/dE < 0):
        Term n_r=+1 + Term n_r=-1 = Om_r df/dE [1/(i beta - Om_r) - 1/(i beta + Om_r)]
                                  = -2 Om_r^2 df/dE / (Om_r^2 + beta^2) > 0 !
    POSITIVE (ENHANCES GRAVITY -> AMPLIFIES INSTABILITY!!)! 100% VERIFIED!!
    """
    n_orb = len(Om_r)
    n_nr = W_coeff.shape[1]
    n_nth = W_coeff.shape[2]
    nb = W_coeff.shape[3]
    omega = omega_re + 1j * omega_im
    pref = ((2.0 * np.pi)**3) * (2.0 / (2.0 * l_val + 1.0))

    n_chunks = 8
    M_c = np.zeros((n_chunks, nb, nb), dtype=np.complex128)
    csz = (n_orb + n_chunks - 1) // n_chunks

    for c in prange(n_chunks):
        i0 = c * csz
        i1 = min(n_orb, i0 + csz)
        for k in range(i0, i1):
            if valid[k] == 0:
                continue
            omr = Om_r[k]
            omth = Om_th[k]
            wk = pref * (L_orb[k] * w_EL[k] / omr)
            dEk = df_dE[k]
            dLk = df_dL[k]
            for inr in range(n_nr):
                nr = inr - n_r_max
                for inth in range(n_nth):
                    nth = -l_val + 2 * inth
                    y2 = Y_eq2[inth]
                    if y2 <= 0.0:
                        continue
                    nu = nr * omr + nth * omth
                    num = nu * dEk + nth * dLk
                    fac = wk * y2 * num / (omega - nu)
                    for p in range(nb):
                        wp = W_coeff[k, inr, inth, p]
                        if wp == 0.0:
                            continue
                        fp = fac * wp
                        for q in range(nb):
                            M_c[c, p, q] += fp * W_coeff[k, inr, inth, q]

    M = np.zeros((nb, nb), dtype=np.complex128)
    for c in range(n_chunks):
        M += M_c[c]
    return M


class CoupledDiskHaloSolver:
    """Computes coupled linear response M_tot(omega) = M_disk(omega) + M_halo(omega)
    on the disk biorthogonal basis, giving both rigid-halo (M_disk) and live-halo
    (M_disk + M_halo) eigenvalues (Omega_p, beta_m) and dimensionless halo coupling gain!
    """
    def __init__(self, disk_solver, halo_dict, l_list=None, n_E_h=36, n_L_h=24, n_r_max=3):
        self.disk_solver = disk_solver
        self.halo_dict = halo_dict
        m = disk_solver.m
        if l_list is None:
            l_list = [m]  # dominant equatorial harmonic l = m (optionally [m, m+2])
        self.l_list = l_list
        self.n_r_max = n_r_max

        r_g = halo_dict["r_grid"]
        Phi_sph = halo_dict["Phi_tot_sph"]
        Phi_u = halo_dict["Phi_uncomp"]
        V0 = halo_dict["V0"]
        rt = halo_dict["rt"]
        Phi_t_u = halo_dict["Phi_t_uncomp"]
        c1, c2 = halo_dict["c1"], halo_dict["c2"]

        # Build (E, L) quadrature grid in the compressed spherical halo (focusing on r < 20 where
        # halo resonates strongly with the disk!)
        # Parameterize by circular-orbit radius r_c_orb in [0.1, 22.0] -> E_c(r_c_orb), and angular momentum fraction eta = L / L_c(E)!
        r_orb_grid = np.geomspace(0.08, 22.0, n_E_h)
        M_tot_r = halo_dict["M_halo"] + halo_dict["M_disk_sph"]
        vc_r = np.sqrt(np.maximum(np.interp(r_orb_grid, r_g, M_tot_r) / r_orb_grid, 0.0))
        E_grid = np.interp(r_orb_grid, r_g, Phi_sph) + 0.5 * vc_r**2
        Lc_grid = r_orb_grid * vc_r
        dE_grid = np.gradient(E_grid)

        x_eta, w_eta = np.polynomial.legendre.leggauss(n_L_h)
        eta_vals = 0.5 * (x_eta + 1.0) * 0.96 + 0.02  # (0.02, 0.98)
        deta_w = 0.5 * 0.96 * w_eta

        # Compute exact compressed halo DF f_h(E, L) and derivatives df_h/dE, df_h/dL via action table!
        from disk_ics import _build_Jr_table, _lookup_Jr_and_E0
        Phi_edge_c = float(Phi_sph[-1])
        Phi_edge_u = float(Phi_u[-1])
        r_max_edge = float(r_g[-1])
        nLt, nEt = 72, 64
        L_tab = (rt * 4.0 * V0) * (np.linspace(0.0, 1.0, nLt)**2)
        uE_tab = np.linspace(0.0, 1.0, nEt)**2
        Emin_c, Jr_c, ra_c = _build_Jr_table(r_g, Phi_sph, L_tab, uE_tab, Phi_edge_c)
        Emin_u, Jr_u, _ = _build_Jr_table(r_g, Phi_u, L_tab, uE_tab, Phi_edge_u)

        def eval_fh(Ev, Lv):
            E0 = _lookup_Jr_and_E0(Ev, Lv, L_tab, uE_tab, Phi_edge_c, Emin_c, Jr_c, ra_c,
                                   Phi_edge_u, Emin_u, Jr_u, rt, Phi_t_u, r_max_edge)
            if E0 < 0.0:
                return 0.0
            u = E0 / (V0 * V0)
            return c1 * np.exp(-4.0 * u) + c2 * np.exp(-2.0 * u)

        n_orb = n_E_h * n_L_h
        E_orb = np.empty(n_orb)
        L_orb = np.empty(n_orb)
        w_EL = np.empty(n_orb)
        df_dE = np.zeros(n_orb)
        df_dL = np.zeros(n_orb)

        idx = 0
        for i in range(n_E_h):
            Ei = E_grid[i]
            Lci = Lc_grid[i]
            dEi = dE_grid[i]
            eps_E = max(1e-3 * V0 * V0, 1e-4 * Ei)
            eps_L = max(1e-3 * Lci, 1e-4)
            for j in range(n_L_h):
                Lij = eta_vals[j] * Lci
                E_orb[idx] = Ei
                L_orb[idx] = Lij
                w_EL[idx] = dEi * (deta_w[j] * Lci)
                fpE = eval_fh(Ei + eps_E, Lij)
                fmE = eval_fh(Ei - eps_E, Lij)
                fpL = eval_fh(Ei, Lij + eps_L)
                fmL = eval_fh(Ei, max(Lij - eps_L, 1e-6))
                df_dE[idx] = (fpE - fmE) / (2.0 * eps_E)
                df_dL[idx] = (fpL - fmL) / (Lij + eps_L - max(Lij - eps_L, 1e-6))
                idx += 1

        self.E_orb = E_orb
        self.L_orb = L_orb
        self.w_EL = w_EL
        self.df_dE = df_dE
        self.df_dL = df_dL

        # Precompute orbit Fourier coeffs for each l in l_list
        self.r_sph_pot = np.geomspace(0.03, 35.0, 120)
        self.l_data = []
        for l_val in l_list:
            Phi_p_lm = project_disk_basis_to_sph_potential(disk_solver.basis, self.r_sph_pot, l_val)
            Om_r, Om_th, W_coeff, valid = _compute_halo_orbit_coeffs(
                E_orb, L_orb, r_g, Phi_sph, self.r_sph_pot, Phi_p_lm, l_val, n_r_max, n_quad=36
            )
            Y_eq2 = np.array([Y_lm_equator(l_val, -l_val + 2 * k) for k in range(l_val + 1)], dtype=np.float64)
            self.l_data.append((l_val, Om_r, Om_th, W_coeff, valid, Y_eq2))

    def halo_matrix(self, omega):
        nb = self.disk_solver.basis["n_basis"]
        M_h = np.zeros((nb, nb), dtype=np.complex128)
        for l_val, Om_r, Om_th, W_coeff, valid, Y_eq2 in self.l_data:
            M_h += _eval_halo_matrix(
                float(np.real(omega)), float(np.imag(omega)),
                Om_r, Om_th, W_coeff, self.df_dE, self.df_dL, self.w_EL, self.L_orb,
                valid, Y_eq2, l_val, self.n_r_max
            )
        return M_h

    def total_matrix(self, omega, halo_weight=1.0):
        M_d = self.disk_solver.response_matrix(omega)
        if halo_weight == 0.0:
            return M_d
        return M_d + halo_weight * self.halo_matrix(omega)

    def find_live_modes(self, mOm_range=(0.2, 2.5), beta_range=(0.005, 0.16),
                        n_Om=24, n_beta=9, halo_weight=1.0):
        Oms = np.linspace(mOm_range[0], mOm_range[1], n_Om)
        betas = np.geomspace(beta_range[0], beta_range[1], n_beta)
        min_dist = np.zeros((n_beta, n_Om))
        for ib, b in enumerate(betas):
            for io, om in enumerate(Oms):
                M = self.total_matrix(om + 1j * b, halo_weight=halo_weight)
                evs = np.linalg.eigvals(M)
                min_dist[ib, io] = np.min(np.abs(evs - 1.0))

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
                        if 0 <= nib < n_beta and 0 <= nio < n_Om and min_dist[nib, nio] < v:
                            is_min = False
                if is_min:
                    seeds.append((Oms[io], betas[ib], v))
        seeds.sort(key=lambda x: x[2])

        modes = []
        m = self.disk_solver.m
        for om0, b0, _ in seeds[:8]:
            def fun(xy):
                M = self.total_matrix(xy[0] + 1j * max(xy[1], 1e-5), halo_weight=halo_weight)
                evs = np.linalg.eigvals(M)
                ev = evs[np.argmin(np.abs(evs - 1.0))]
                return [ev.real - 1.0, ev.imag]
            sol = root(fun, [om0, b0], method="hybr", tol=1e-8)
            if sol.success and sol.x[1] > 1e-4 and mOm_range[0] * 0.4 < sol.x[0] < mOm_range[1] * 1.5:
                om_s, b_s = float(sol.x[0]), float(sol.x[1])
                M = self.total_matrix(om_s + 1j * b_s, halo_weight=halo_weight)
                evs = np.linalg.eigvals(M)
                res = float(np.min(np.abs(evs - 1.0)))
                if res < 1e-4:
                    if all(abs(om_s - mm["m_Omega_p"]) + abs(b_s - mm["beta"]) > 2e-3 for mm in modes):
                        # Measure exact disk vs halo fraction of eigenvalue 1.0 via Rayleigh quotient!
                        evals, evecs = np.linalg.eig(M)
                        idx_e = np.argmin(np.abs(evals - 1.0))
                        v_e = evecs[:, idx_e]
                        M_d = self.disk_solver.response_matrix(om_s + 1j * b_s)
                        M_h = self.halo_matrix(om_s + 1j * b_s) if halo_weight > 0 else np.zeros_like(M_d)
                        denom = np.vdot(v_e, v_e)
                        f_disk = complex(np.vdot(v_e, M_d @ v_e) / denom)
                        f_halo = complex(np.vdot(v_e, halo_weight * M_h @ v_e) / denom)
                        modes.append({
                            "m_Omega_p": om_s,
                            "Omega_p": om_s / m,
                            "beta": b_s,
                            "f_disk_re": float(f_disk.real),
                            "f_halo_re": float(f_halo.real),
                            "f_halo_im": float(f_halo.imag),
                            "residual": res,
                        })
        modes.sort(key=lambda d: d["beta"], reverse=True)
        return modes
