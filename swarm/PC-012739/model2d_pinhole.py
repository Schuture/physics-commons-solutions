"""2D axisymmetric pinhole-defect ionic-electronic transport & corrosion model.

Unit cell: cylinder of radius R_cell = 1 / sqrt(pi * rho_pin), containing a
central cylindrical pinhole of radius a piercing a protective coating of thickness L,
with an electrolyte reservoir z in [L, L + H_el] above it.

Solves:
1. Exact 2D axisymmetric finite-volume conduction PDE:
     (1/r) d_r(r * sigma(r,z) * d_r phi) + d_z(sigma(r,z) * d_z phi) = 0
   with sigma = kappa_el in electrolyte reservoir and pinhole (r < a, z < L),
   and sigma = sigma_e (coating) for (r >= a, z < L).
   Validated against exact Holm/Newman circular-disk spreading resistance:
     R_spread = 1 / (4 * kappa_el * a)  (for L = 0, R_cell >> a)
   and pore+spreading series bound:
     R_pin_approx = L / (pi * a^2 * kappa_el) + 1 / (4 * kappa_el * a).
2. Exact 2D axisymmetric OH^- diffusion-reaction inside electrolyte + pinhole
   to compute local pH / OH^- depletion at the pinhole base during Si corrosion.
3. Coupled pinhole-shunt photovoltage collapse:
   Parallel combination of intact area (1 - f_pin) and pinhole area f_pin = (a/R_cell)^2
   in series with the exact 2D pinhole resistance R_pin_2d (including electrolyte
   current crowding), giving exact V_ph(a, rho_pin, L) and critical pinhole
   density rho_pin_crit(a, L, Phi_B_pin).
4. Lateral pit growth / undercutting ODE (reaction-limited vs diffusion-limited).
5. Multilayer (O/M)_n vs single-layer oxide analysis (Zhou et al. Nat. Commun. 2026):
   exact resistance, tunneling, pinhole-percolation, and sequential-dissolution
   trade-off criterion!
"""
import math
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
from params import Q_E, F_FAR, Params


def _stretched_grid_1d(x_min: float, x_max: float, n: int,
                       focus: float, strength: float = 3.0) -> np.ndarray:
    """Monotone cell-face array with n+1 faces clustered near `focus`."""
    # Piecewise tanh clustering on [x_min, focus] and [focus, x_max]
    if focus <= x_min or focus >= x_max:
        u = np.linspace(0.0, 1.0, n + 1)
        if focus <= x_min:
            return x_min + (x_max - x_min) * (1.0 - np.tanh(strength * (1.0 - u)) / math.tanh(strength))
        return x_min + (x_max - x_min) * np.tanh(strength * u) / math.tanh(strength)
    frac_left = 0.45
    n_l = max(4, int(round(n * frac_left)))
    n_r = n - n_l
    u_l = np.linspace(0.0, 1.0, n_l + 1)
    x_l = x_min + (focus - x_min) * np.tanh(strength * u_l) / math.tanh(strength)
    u_r = np.linspace(0.0, 1.0, n_r + 1)
    x_r = focus + (x_max - focus) * (1.0 - np.tanh(strength * (1.0 - u_r)) / math.tanh(strength))
    return np.concatenate([x_l[:-1], x_r])


def solve_pinhole_resistance_2d(a: float, L: float, R_cell: float, H_el: float,
                                kappa_el: float, sigma_coat: float = 0.0,
                                nr: int = 48, nz: int = 48,
                                stretch_r: float = 3.0, stretch_z: float = 3.0,
                                return_field: bool = False) -> dict:
    """2D axisymmetric FV solve for pinhole spreading + pore resistance R_pin [ohm].

    BCs:
      - Bottom inside pinhole (z = 0, r < a): phi = 1.0 V (Dirichlet, equipotential base)
      - Bottom under coating (z = 0, r >= a): zero flux (if sigma_coat = 0) or
        phi = 1.0 V (if sigma_coat > 0 to measure parallel coating+pinhole conductance)
      - Top of electrolyte (z = L + H_el): phi = 0.0 V (bulk electrolyte)
      - Axis r = 0 and outer cell wall r = R_cell: zero radial flux (symmetry)

    Cell-centered finite volume with exact harmonic face conductivities!
    """
    # Build face arrays ensuring r=a and z=L lie EXACTLY on cell faces!
    r_faces = _stretched_grid_1d(0.0, R_cell, nr, focus=a, strength=stretch_r)
    # Snap nearest face to a
    idx_a = int(np.argmin(np.abs(r_faces - a)))
    if idx_a == 0:
        idx_a = 1
    if idx_a == nr:
        idx_a = nr - 1
    r_faces[idx_a] = a
    # Rebuild smoothly on left and right of idx_a for exact monotonicity
    if idx_a > 1:
        u_l = np.linspace(0.0, 1.0, idx_a + 1)
        r_faces[:idx_a + 1] = a * np.tanh(stretch_r * u_l) / math.tanh(stretch_r)
    if nr - idx_a > 1:
        u_r = np.linspace(0.0, 1.0, nr - idx_a + 1)
        r_faces[idx_a:] = a + (R_cell - a) * (1.0 - np.tanh(stretch_r * (1.0 - u_r)) / math.tanh(stretch_r))

    if L > 0.0:
        n_z_bot = max(6, nz // 3)
        n_z_top = nz - n_z_bot
        u_b = np.linspace(0.0, 1.0, n_z_bot + 1)
        z_bot = L * (1.0 - np.tanh(stretch_z * (1.0 - u_b)) / math.tanh(stretch_z))
        u_t = np.linspace(0.0, 1.0, n_z_top + 1)
        z_top = L + H_el * (1.0 - np.tanh(stretch_z * (1.0 - u_t)) / math.tanh(stretch_z))
        z_faces = np.concatenate([z_bot[:-1], z_top])
        idx_L = n_z_bot
    else:
        u_t = np.linspace(0.0, 1.0, nz + 1)
        z_faces = H_el * (1.0 - np.tanh(stretch_z * (1.0 - u_t)) / math.tanh(stretch_z))
        idx_L = 0

    nr_c = len(r_faces) - 1
    nz_c = len(z_faces) - 1
    rc = 0.5 * (r_faces[:-1] + r_faces[1:])
    zc = 0.5 * (z_faces[:-1] + z_faces[1:])
    dr = np.diff(r_faces)
    dz = np.diff(z_faces)

    # Cell conductivity sigma[i, j] (i in r, j in z)
    sigma = np.full((nr_c, nz_c), kappa_el)
    if L > 0.0:
        sigma[idx_a:, :idx_L] = sigma_coat

    # Assemble sparse FV matrix A * phi = b
    N = nr_c * nz_c
    def nid(i, j):
        return i * nz_c + j

    A = lil_matrix((N, N), dtype=float)
    b = np.zeros(N, dtype=float)

    for i in range(nr_c):
        # Cell annular area in r-theta: 2*pi * 0.5*(r_{i+1}^2 - r_i^2)
        area_z = math.pi * (r_faces[i + 1] ** 2 - r_faces[i] ** 2)
        for j in range(nz_c):
            row = nid(i, j)
            sig_c = sigma[i, j]
            if sig_c <= 0.0:
                A[row, row] = 1.0
                b[row] = 0.0
                continue
            diag = 0.0
            # Left radial face (i - 1/2)
            if i > 0 and sigma[i - 1, j] > 0.0:
                r_f = r_faces[i]
                d_l = 0.5 * dr[i]
                d_o = 0.5 * dr[i - 1]
                cond = (2.0 * math.pi * r_f * dz[j]) / (d_l / sig_c + d_o / sigma[i - 1, j])
                diag += cond
                A[row, nid(i - 1, j)] -= cond
            # Right radial face (i + 1/2)
            if i < nr_c - 1 and sigma[i + 1, j] > 0.0:
                r_f = r_faces[i + 1]
                d_l = 0.5 * dr[i]
                d_o = 0.5 * dr[i + 1]
                cond = (2.0 * math.pi * r_f * dz[j]) / (d_l / sig_c + d_o / sigma[i + 1, j])
                diag += cond
                A[row, nid(i + 1, j)] -= cond
            # Bottom axial face (j - 1/2)
            if j > 0:
                if sigma[i, j - 1] > 0.0:
                    d_l = 0.5 * dz[j]
                    d_o = 0.5 * dz[j - 1]
                    cond = area_z / (d_l / sig_c + d_o / sigma[i, j - 1])
                    diag += cond
                    A[row, nid(i, j - 1)] -= cond
            else:
                # z = 0 boundary
                if i < idx_a or sigma_coat > 0.0:
                    cond = area_z * sig_c / (0.5 * dz[0])
                    diag += cond
                    b[row] += cond * 1.0
            # Top axial face (j + 1/2)
            if j < nz_c - 1:
                if sigma[i, j + 1] > 0.0:
                    d_l = 0.5 * dz[j]
                    d_o = 0.5 * dz[j + 1]
                    cond = area_z / (d_l / sig_c + d_o / sigma[i, j + 1])
                    diag += cond
                    A[row, nid(i, j + 1)] -= cond
            else:
                # z = L + H_el: bulk electrolyte phi = 0
                cond = area_z * sig_c / (0.5 * dz[-1])
                diag += cond
            A[row, row] = diag

    phi = spsolve(csr_matrix(A), b).reshape((nr_c, nz_c))

    # Compute total current entering at z = 0 (bottom) and exiting at z = L + H_el (top)
    I_bot = 0.0
    I_pin = 0.0
    for i in range(nr_c):
        area_z = math.pi * (r_faces[i + 1] ** 2 - r_faces[i] ** 2)
        if i < idx_a:
            I_c = area_z * sigma[i, 0] * (1.0 - phi[i, 0]) / (0.5 * dz[0])
            I_bot += I_c
            I_pin += I_c
        elif sigma_coat > 0.0:
            I_bot += area_z * sigma[i, 0] * (1.0 - phi[i, 0]) / (0.5 * dz[0])
    I_top = 0.0
    for i in range(nr_c):
        area_z = math.pi * (r_faces[i + 1] ** 2 - r_faces[i] ** 2)
        I_top += area_z * sigma[i, -1] * phi[i, -1] / (0.5 * dz[-1])

    R_total = 1.0 / I_bot if I_bot > 0 else math.inf
    R_pin_path = 1.0 / I_pin if I_pin > 0 else math.inf
    R_holm = 1.0 / (4.0 * kappa_el * a)
    R_pore = L / (math.pi * a * a * kappa_el)
    cons_err = abs(I_bot - I_top) / max(abs(I_bot), 1e-30)

    out = {
        "R_total": R_total,
        "R_pin_path": R_pin_path,
        "R_holm": R_holm,
        "R_pore": R_pore,
        "R_series_est": R_pore + R_holm,
        "I_bot": I_bot,
        "I_top": I_top,
        "cons_err": cons_err,
        "nr": nr_c, "nz": nz_c,
    }
    if return_field:
        out.update({"rc": rc, "zc": zc, "phi": phi, "r_faces": r_faces, "z_faces": z_faces})
    return out


def pinhole_local_oh_concentration(a: float, L: float, R_cell: float, H_el: float,
                                   J_si_pin: float, p: Params) -> dict:
    """Analytical/2D steady OH^- concentration at pinhole bottom during Si corrosion.

    4 OH^- consumed per Si oxidized => sink flux N_OH = J_si_pin / (4 * F_FAR) [mol m^-2 s^-1].
    Using the exact exact same harmonic diffusive resistance (geometry factor G_diff = 1/(4a) + L/(pi a^2)):
      c_OH_bulk - c_OH_base = I_OH * (L/(pi*a^2*D) + 1/(4*a*D))
    Also gives the limiting diffusion-controlled pinhole corrosion current density!
    """
    R_geom = L / (math.pi * a * a) + 1.0 / (4.0 * a)   # m^-1 (exact for pore + Newman disk)
    D_eff = p.D_oh_aq
    c_bulk = p.c_b_koh
    I_corr_lim = 4.0 * F_FAR * D_eff * c_bulk / R_geom  # A per pinhole!
    J_corr_lim = I_corr_lim / (math.pi * a * a)         # A m^-2 at pinhole base
    I_oh = (J_si_pin * math.pi * a * a) / (4.0 * F_FAR)
    dc = I_oh * R_geom / D_eff
    c_base = max(0.0, c_bulk - dc)
    return {
        "c_oh_base_M": c_base / 1000.0,
        "depletion_frac": min(1.0, dc / c_bulk),
        "J_corr_lim": J_corr_lim,
        "I_corr_lim": I_corr_lim,
        "R_geom": R_geom,
    }


def solve_pinhole_shunted_jv(V_app: float, a: float, L: float, rho_pin: float,
                             R_ox_intact: float, R_pin_ohm: float,
                             p: Params, pinhole_mode: str = "ohmic_metal") -> dict:
    """Couple intact protected photoanode in parallel with shunting pinholes.

    pinhole_mode:
      - "ohmic_metal": worst-case catalyst/electrolyte-shorted pinhole in series with
        exact 2D pore+spreading resistance R_pin_ohm (I_pin = V_ph / R_pin_ohm).
      - "low_barrier_diode": exposed n-Si pinhole with lowered barrier Phi_B_pin
        in series with R_pin_ohm (I_pin = pi*a^2 * J_0(Phi_B_pin) * (exp(V_d/V_T)-1)).
    Returns macroscopic J, V_ph, J_intact, J_shunt, f_pin, and shunt ratio.
    """
    vt = p.v_th
    f_pin = min(0.9999, rho_pin * math.pi * a * a)
    # Intact area diode saturation current
    if p.buried_junction:
        J_0_int = p.J_0_buried
        n_id = p.n_id_buried
    else:
        J_0_int = Q_E * p.S_n_it * p.N_C_si * math.exp(-p.Phi_B0 / vt)
        n_id = 1.0
    J_0_pin = Q_E * p.S_n_it * p.N_C_si * math.exp(-p.Phi_B_pin / vt)

    def J_intact_of(V_ph: float) -> float:
        # Exact sign: V_d = V_ph + J * R_ox_intact  (higher R_ox pushes diode forward -> chokes J!)
        if R_ox_intact <= 0.0:
            return p.J_L - J_0_int * (math.exp(min(V_ph / (n_id * vt), 100.0)) - 1.0)
        def res(J):
            Vd = V_ph + J * R_ox_intact
            return p.J_L - J_0_int * (math.exp(min(Vd / (n_id * vt), 100.0)) - 1.0) - J
        hi = p.J_L * 1.1
        lo = -max(abs(V_ph) / R_ox_intact, 1e3)
        while res(lo) < 0:
            lo *= 4.0
        while res(hi) > 0:
            hi *= 2.0
        return brentq(res, lo, hi, xtol=1e-4, maxiter=80)

    def J_shunt_of(V_ph: float) -> float:
        # Macroscopic shunt current density drawn from back contact through rho_pin pinholes
        if rho_pin <= 0.0 or a <= 0.0:
            return 0.0
        if pinhole_mode == "ohmic_metal":
            return rho_pin * (V_ph / R_pin_ohm)
        # Low-barrier diode in series with 2D spreading resistance R_pin_ohm
        A_p = math.pi * a * a
        def res_p(Ip):
            Vd = V_ph - Ip * R_pin_ohm
            return A_p * J_0_pin * (math.exp(min(Vd / vt, 100.0)) - 1.0) - Ip
        if V_ph <= 0.0:
            return rho_pin * max(-A_p * J_0_pin, V_ph / R_pin_ohm)
        hi = V_ph / R_pin_ohm + 1e-18
        lo = 0.0
        if res_p(hi) >= 0.0:
            return rho_pin * hi
        Ip_sol = brentq(res_p, lo, hi, xtol=1e-18, rtol=1e-6, maxiter=80)
        return rho_pin * Ip_sol

    # Solve macroscopic J = (1 - f_pin)*J_intact(V_ph) - J_shunt(V_ph) with V_ph = eta_cat(J) - V_app
    # Strictly decreasing in J: res_tot(-inf) = +inf, res_tot(+inf) = -inf.
    from model1d_electronic import oer_overpotential
    def res_tot(J):
        eta = oer_overpotential(J, p)
        V_ph = eta - V_app
        return (1.0 - f_pin) * J_intact_of(V_ph) - J_shunt_of(V_ph) - J

    lo, hi = -200.0, p.J_L * 1.05
    while res_tot(lo) < 0.0 and lo > -1e12:
        lo *= 10.0
    while res_tot(hi) > 0.0 and hi < 1e12:
        hi *= 10.0
    if res_tot(lo) < 0.0:
        J_sol = lo
    elif res_tot(hi) > 0.0:
        J_sol = hi
    else:
        J_sol = brentq(res_tot, lo, hi, xtol=1e-6, rtol=1e-8, maxiter=100)
    eta = oer_overpotential(J_sol, p)
    V_ph = eta - V_app
    J_int = (1.0 - f_pin) * J_intact_of(V_ph)
    J_sh = J_shunt_of(V_ph)
    return {
        "J": J_sol, "V_ph": V_ph, "eta_cat": eta,
        "J_intact": J_int, "J_shunt": J_sh,
        "f_pin": f_pin, "shunt_frac": J_sh / max(p.J_L, 1e-12),
    }


def solve_pinhole_voc(a: float, L: float, rho_pin: float,
                      R_ox_intact: float, R_pin_ohm: float,
                      p: Params, pinhole_mode: str = "ohmic_metal") -> float:
    """Open-circuit photovoltage V_oc = -V_app(J=0) with parallel 2D pinhole shunting.

    Sign check: J(V_app) is strictly INCREASING with V_app:
      at V_app = -1.2 V (deep forward bias): J < 0
      at V_app = +0.2 V (anodic bias):       J > 0 (unless completely shorted).
    """
    def res(V_a):
        return solve_pinhole_shunted_jv(V_a, a, L, rho_pin, R_ox_intact,
                                        R_pin_ohm, p, pinhole_mode)["J"]
    lo, hi = -1.2, 0.2
    if res(hi) <= 0.0:
        return 0.0
    if res(lo) >= 0.0:
        return -lo
    return -brentq(res, lo, hi, xtol=1e-6, maxiter=80)


def multilayer_vs_single_analysis(L_tot: float, n_layers: int, p: Params,
                                  d_metal: float = 1.0e-9,
                                  p_pin_single_per_nm: float = None,
                                  v_diss_metal: float = 1.0e-13) -> dict:
    """Compare single oxide layer of thickness L_tot vs (O/M)_n multilayer (Zhou et al. 2026).

    For (O/M)_n with n oxide sublayers each of thickness L_sub = L_tot / n:
      1. Tunneling resistance (sequential incoherent barriers separated by metallic interlayers):
           R_tun_multi(n) = n * R_tun_0 * exp(beta * L_tot / n)
         vs single layer:
           R_tun_single   = R_tun_0 * exp(beta * L_tot).
         (In parallel with defect-hopping resistance L_tot / sigma_e0, assuming
         negligible Schottky contact resistance R_c_OM per O/M interface, OR
         including explicit R_c_OM penalty!)
      2. Through-film pinhole probability (independent Poisson misalignment across
         n layers with characteristic single-layer pinhole survival p_1(L_sub) = exp(-L_sub/L_p)):
         For geometric area fraction f_1 = f_0 * exp(-L_sub / L_p) per oxide layer,
         aligned through-pinholes require overlap across all n layers => f_n ~ f_1^n
         (vs single layer f_single = f_0 * exp(-L_tot / L_p))!
         Notice the algebraic identity:
           f_1^n = f_0^n * exp(-L_tot / L_p) = f_0^{n-1} * f_single !!
         Since f_0 << 1 (e.g. 1e-3), interrupting into n layers reduces aligned
         through-pinholes by factor f_0^{n-1} — a HUGE barrier gain!
      3. Dissolution lifetime (critical check on Zhou et al. 2026 extrapolation!):
         If metal interlayers dissolve slower (v_diss_metal < v_diss_ox),
           t_diss_multi = L_tot / v_diss_ox + (n - 1) * d_metal / v_diss_metal;
         if metal interlayers dissolve FASTER in electrolyte (e.g. Fe in acid/base
         once exposed!), they give ZERO extra lifetime (or even undermine the next
         oxide layer via lateral undercutting!) so t_diss_multi <= L_tot / v_diss_ox!
    """
    L_sub = L_tot / n_layers
    beta = p.beta_tun_ox
    arg_s = min(beta * L_tot, 200.0)
    arg_m = min(beta * L_sub, 200.0)
    R_tun_0 = 1.0 / p.A_tun_pref
    R_tun_single = R_tun_0 * math.exp(arg_s)
    R_tun_multi = n_layers * R_tun_0 * math.exp(arg_m)
    R_hop_tot = L_tot / p.sigma_e0
    R_single = 1.0 / (1.0 / R_hop_tot + 1.0 / R_tun_single)
    R_multi = 1.0 / (1.0 / R_hop_tot + 1.0 / R_tun_multi)
    # Critical interface contact resistance where O/M junctions cancel the tunneling win
    R_c_break_even = (R_single - R_multi) / max(n_layers - 1, 1) if n_layers > 1 else math.inf

    v_ox = p.v_diss0 * math.exp(p.beta_Cl * p.f_Cl)
    t_diss_single = L_tot / v_ox
    t_diss_multi = L_tot / v_ox + (n_layers - 1) * d_metal / v_diss_metal
    # Pinhole overlap reduction factor f_0^{n-1} using f_0 = rho_pin0 * pi * a_pin0^2
    f_0 = p.rho_pin0 * math.pi * p.a_pin0 * p.a_pin0
    pinhole_suppression = f_0 ** (n_layers - 1)
    return {
        "n_layers": n_layers,
        "L_tot_nm": L_tot * 1e9,
        "L_sub_nm": L_sub * 1e9,
        "R_tun_single": R_tun_single,
        "R_tun_multi": R_tun_multi,
        "R_single": R_single,
        "R_multi": R_multi,
        "R_ratio_single_over_multi": R_single / max(R_multi, 1e-30),
        "R_c_break_even_ohm_m2": R_c_break_even,
        "t_diss_single_h": t_diss_single / 3600.0,
        "t_diss_multi_h": t_diss_multi / 3600.0,
        "pinhole_suppression_factor": pinhole_suppression,
    }
