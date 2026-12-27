"""Static axisymmetric pore resistance, local OH^- supply and circuit topology checks.

Unit cell: cylinder of radius R_cell = 1 / sqrt(pi * rho_pin), containing a
central cylindrical pore of radius a piercing a protective coating of thickness L,
with an electrolyte reservoir z in [L, L + H_el] above it.

Components:
1. Axisymmetric finite-volume conduction PDE:
     (1/r) d_r(r * sigma(r,z) * d_r phi) + d_z(sigma(r,z) * d_z phi) = 0
   with sigma = kappa_el in electrolyte reservoir and pore (r < a, z < L),
   and sigma = sigma_coat for (r >= a, z < L), set to zero in the pore tests.
   Compared with the Holm/Newman circular-disk spreading resistance:
     R_spread = 1 / (4 * kappa_el * a)  (for L = 0, R_cell >> a)
   and pore+spreading series approximation:
     R_pin_approx = L / (pi * a^2 * kappa_el) + 1 / (4 * kappa_el * a).
2. A series-resistance estimate of steady local OH^- depletion at the exposed
   Si pore base during localized alkaline corrosion.
3. Three-node circuit topology check for a buried n-p+-Si junction with an
   oxide-only pore: the pore terminates on the p+ emitter (in parallel with the
   oxide + catalyst, in series with the buried junction), so at open circuit
   I_junc = J = 0 and V_d = V_0 independently of pore density and resistance.
   The earlier parallel-to-junction ohmic shunt model for the buried stack was
   withdrawn because it required an unmodeled low-resistance path directly to
   the n-type base.
4. Multilayer vs single-layer analysis for ideal sequential barriers and
   independent geometric overlap. No time-dependent pit growth is simulated.
"""
import math
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
from params import F_FAR, Params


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
    """Steady OH^- depletion using the pore plus access approximation.

    For Si + 4 OH^- -> SiO2 + 2 H2O + 4 e^-, one OH^- is consumed per
    electron. Thus the OH^- sink is J_si_pin/F_FAR [mol m^-2 s^-1].
    R_cell and H_el are retained for compatibility. The access term uses
    a large reservoir instead of the finite numerical domain.
    """
    R_geom = L / (math.pi * a * a) + 1.0 / (4.0 * a)   # m^-1
    D_eff = p.D_oh_aq
    c_bulk = p.c_b_koh
    I_corr_lim = F_FAR * D_eff * c_bulk / R_geom  # A per pinhole
    J_corr_lim = I_corr_lim / (math.pi * a * a)         # A m^-2 at pinhole base
    I_oh = (J_si_pin * math.pi * a * a) / F_FAR
    dc = I_oh * R_geom / D_eff
    c_base = max(0.0, c_bulk - dc)
    return {
        "c_oh_base_M": c_base / 1000.0,
        "depletion_frac": min(1.0, dc / c_bulk),
        "J_corr_lim": J_corr_lim,
        "I_corr_lim": I_corr_lim,
        "R_geom": R_geom,
    }


def solve_pinhole_oh_depletion_2d(a: float, L: float, R_cell: float, H_el: float,
                                  J_si_pin: float, p: Params,
                                  nr: int = 72, nz: int = 72,
                                  stretch_r: float = 3.5, stretch_z: float = 3.5) -> dict:
    """2D axisymmetric FV solve for steady OH^- diffusion with uniform Neumann sink at pore base.

    Solves -div(D_oh_aq grad u) = 0 for depletion u = c_bulk - c >= 0 on the same
    pore+reservoir geometry as solve_pinhole_resistance_2d, with prescribed uniform
    OH^- flux q_sink = J_si_pin / F_FAR at (z = 0, r < a) and u = 0 at z = L + H_el.
    For a flush disk (L = 0, R_cell, H_el >> a), exact half-space theory gives
    area-averaged access length 8*a/(3*pi) = 0.84883*a and center access length 1.0*a
    (compared to the Dirichlet/Holm estimate pi*a/4 = 0.78540*a).
    """
    r_faces = _stretched_grid_1d(0.0, R_cell, nr, focus=a, strength=stretch_r)
    idx_a = int(np.argmin(np.abs(r_faces - a)))
    idx_a = max(1, min(nr - 1, idx_a))
    r_faces[idx_a] = a
    if idx_a > 1:
        u_l = np.linspace(0.0, 1.0, idx_a + 1)
        r_faces[:idx_a + 1] = a * np.tanh(stretch_r * u_l) / math.tanh(stretch_r)
    if nr - idx_a > 1:
        u_r = np.linspace(0.0, 1.0, nr - idx_a + 1)
        r_faces[idx_a:] = a + (R_cell - a) * (1.0 - np.tanh(stretch_r * (1.0 - u_r)) / math.tanh(stretch_r))

    if L > 0.0:
        n_z_bot = max(8, nz // 3)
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

    nr_c, nz_c = len(r_faces) - 1, len(z_faces) - 1
    dr, dz = np.diff(r_faces), np.diff(z_faces)
    D_arr = np.full((nr_c, nz_c), p.D_oh_aq)
    if L > 0.0:
        D_arr[idx_a:, :idx_L] = 0.0

    q_sink = J_si_pin / F_FAR
    N = nr_c * nz_c
    def nid(i, j):
        return i * nz_c + j

    A = lil_matrix((N, N), dtype=float)
    b = np.zeros(N, dtype=float)
    for i in range(nr_c):
        area_z = math.pi * (r_faces[i + 1] ** 2 - r_faces[i] ** 2)
        for j in range(nz_c):
            row = nid(i, j)
            Dc = D_arr[i, j]
            if Dc <= 0.0:
                A[row, row] = 1.0
                continue
            diag = 0.0
            if i > 0 and D_arr[i - 1, j] > 0.0:
                cond = (2.0 * math.pi * r_faces[i] * dz[j]) / (0.5 * dr[i] / Dc + 0.5 * dr[i - 1] / D_arr[i - 1, j])
                diag += cond
                A[row, nid(i - 1, j)] -= cond
            if i < nr_c - 1 and D_arr[i + 1, j] > 0.0:
                cond = (2.0 * math.pi * r_faces[i + 1] * dz[j]) / (0.5 * dr[i] / Dc + 0.5 * dr[i + 1] / D_arr[i + 1, j])
                diag += cond
                A[row, nid(i + 1, j)] -= cond
            if j > 0 and D_arr[i, j - 1] > 0.0:
                cond = area_z / (0.5 * dz[j] / Dc + 0.5 * dz[j - 1] / D_arr[i, j - 1])
                diag += cond
                A[row, nid(i, j - 1)] -= cond
            elif j == 0 and i < idx_a:
                b[row] += q_sink * area_z
            if j < nz_c - 1 and D_arr[i, j + 1] > 0.0:
                cond = area_z / (0.5 * dz[j] / Dc + 0.5 * dz[j + 1] / D_arr[i, j + 1])
                diag += cond
                A[row, nid(i, j + 1)] -= cond
            elif j == nz_c - 1:
                cond = area_z * Dc / (0.5 * dz[-1])
                diag += cond
            A[row, row] = diag

    u = spsolve(csr_matrix(A), b).reshape((nr_c, nz_c))
    u_base = u[:idx_a, 0] + q_sink * (0.5 * dz[0]) / p.D_oh_aq
    areas = math.pi * (r_faces[1:idx_a + 1] ** 2 - r_faces[:idx_a] ** 2)
    u_avg = float(np.sum(u_base * areas) / np.sum(areas))
    u_max = float(np.max(u_base))
    flux_in = q_sink * math.pi * a * a
    flux_out = float(sum(
        math.pi * (r_faces[i + 1] ** 2 - r_faces[i] ** 2) * D_arr[i, -1] * u[i, -1] / (0.5 * dz[-1])
        for i in range(nr_c)
    ))
    cons_err = abs(flux_in - flux_out) / max(flux_in, 1e-30)
    return {
        "depletion_frac_avg": u_avg / p.c_b_koh,
        "depletion_frac_center": u_max / p.c_b_koh,
        "L_eff_avg_over_a": (u_avg * p.D_oh_aq / q_sink - L) / a,
        "L_eff_center_over_a": (u_max * p.D_oh_aq / q_sink - L) / a,
        "cons_err": cons_err,
        "nr": nr_c, "nz": nz_c,
    }


def solve_buried_oxide_pore_jv(V_app: float, a: float, L: float, rho_pin: float,
                               R_ox_intact: float, R_pin_ohm: float,
                               p: Params, R_int_pore_ohm: float = 0.0) -> dict:
    """Solve the 3-node nonlinear KCL circuit for an oxide-only pore on buried n-p+-Si.

    Nodes:
      - B: n-Si base (back contact, at potential -V_app relative to electrolyte S)
      - E: p+ Si emitter (under intact oxide and at the base of an oxide-only pore)
      - S: bulk aqueous electrolyte (reference potential 0)

    Circuit topology:
      - Buried n-p+ diode connects B to E:
          I_junc(V_d) = J_L - J_0_buried * (exp(V_d / (n_id * V_T)) - 1),
          with V_d = dphi_ES - V_app and dphi_ES = phi_E - phi_S.
      - Between E and S, two branches lie in PARALLEL with each other (and in SERIES
        with the buried diode):
          (1) Intact oxide + NiFe OER catalyst (area fraction 1 - f):
              eta_cat(i_int) + i_int * R_ox_intact = dphi_ES.
          (2) Oxide-only pore (density rho_pin, resistance R_pin_ohm + R_int_pore_ohm
              at equal reversible reference potential):
              I_pore = dphi_ES / (R_pin_ohm + R_int_pore_ohm).
      - KCL at node E:
          I_junc(dphi_ES - V_app) = (1 - f) * i_int(dphi_ES) + rho_pin * I_pore(dphi_ES).
    """
    if not p.buried_junction:
        raise ValueError("solve_buried_oxide_pore_jv applies to buried_junction=True.")
    from model1d_electronic import oer_overpotential

    n_vt = p.n_id_buried * p.v_th
    f_pin = min(0.9999, max(0.0, rho_pin * math.pi * a * a))
    R_pore_tot = R_pin_ohm + max(0.0, R_int_pore_ohm)

    def i_intact_of(dphi_ES: float) -> float:
        if dphi_ES == 0.0:
            return 0.0
        def res_i(i_val: float) -> float:
            return oer_overpotential(i_val, p) + i_val * R_ox_intact - dphi_ES
        lo, hi = -10.0, 10.0
        while res_i(lo) > 0.0:
            lo *= 4.0
        while res_i(hi) < 0.0:
            hi *= 4.0
        return brentq(res_i, lo, hi, xtol=1e-13, rtol=1e-13, maxiter=120)

    def J_ES_of(dphi_ES: float) -> tuple:
        i_int = i_intact_of(dphi_ES)
        I_pore = (dphi_ES / R_pore_tot) if (rho_pin > 0.0 and math.isfinite(R_pore_tot) and R_pore_tot > 0.0) else 0.0
        return (1.0 - f_pin) * i_int, rho_pin * I_pore

    def kcl_node_E(dphi_ES: float) -> float:
        V_d = dphi_ES - V_app
        I_junc = p.J_L - p.J_0_buried * math.expm1(min(V_d / n_vt, 100.0))
        J_int, J_pore = J_ES_of(dphi_ES)
        return I_junc - (J_int + J_pore)

    V_0 = n_vt * math.log1p(p.J_L / p.J_0_buried)
    lo = min(-1.0, V_app - 1.0)
    hi = max(1.0, V_app + V_0 + 0.5)
    while kcl_node_E(lo) < 0.0:
        lo -= 1.0
    while kcl_node_E(hi) > 0.0:
        hi += 0.5
    dphi_ES = brentq(kcl_node_E, lo, hi, xtol=1e-14, rtol=1e-14, maxiter=120)
    V_d = dphi_ES - V_app
    I_junc = p.J_L - p.J_0_buried * math.expm1(min(V_d / n_vt, 100.0))
    J_int, J_pore = J_ES_of(dphi_ES)
    J_tot = J_int + J_pore
    G_intact = (1.0 - f_pin) / R_ox_intact if R_ox_intact > 0.0 else math.inf
    G_pore = rho_pin / R_pore_tot if (rho_pin > 0.0 and math.isfinite(R_pore_tot) and R_pore_tot > 0.0) else 0.0
    R_eff_ES = 1.0 / (G_intact + G_pore) if (G_intact + G_pore) > 0.0 else math.inf
    return {
        "J_A_m2": J_tot,
        "I_junc_A_m2": I_junc,
        "J_intact_A_m2": J_int,
        "J_pore_A_m2": J_pore,
        "kcl_residual_A_m2": abs(I_junc - J_tot),
        "V_d_V": V_d,
        "dphi_ES_V": dphi_ES,
        "f_pin": f_pin,
        "R_ox_intact_ohm_m2": R_ox_intact,
        "R_eff_ES_ohm_m2": R_eff_ES,
    }


def buried_oxide_pore_open_circuit(a: float, L: float, rho_pin: float,
                                   R_ox_intact: float, R_pin_ohm: float,
                                   p: Params, R_int_pore_ohm: float = 0.0) -> dict:
    """Numerically solve J(V_app) = 0 for the 3-node buried n-p+ oxide-only pore circuit.

    Finds V_oc = -V_app|_{J=0} directly by root-finding on solve_buried_oxide_pore_jv
    without hardcoding V_oc = V_0, verifying numerically that an oxide-only pore
    in parallel with the oxide/catalyst leaves V_oc = V_0 unchanged at open circuit.
    """
    if not p.buried_junction:
        raise ValueError("buried_oxide_pore_open_circuit applies to buried_junction=True.")
    V_0 = p.n_id_buried * p.v_th * math.log1p(p.J_L / p.J_0_buried)

    def J_of_Vapp(V_app: float) -> float:
        return solve_buried_oxide_pore_jv(
            V_app, a, L, rho_pin, R_ox_intact, R_pin_ohm, p, R_int_pore_ohm
        )["J_A_m2"]

    V_app_oc = brentq(J_of_Vapp, -V_0 - 0.3, 0.2, xtol=1e-13, rtol=1e-13, maxiter=100)
    sol = solve_buried_oxide_pore_jv(
        V_app_oc, a, L, rho_pin, R_ox_intact, R_pin_ohm, p, R_int_pore_ohm
    )
    V_oc = -V_app_oc
    return {
        "I_junc_A_m2": sol["I_junc_A_m2"],
        "J_A_m2": sol["J_A_m2"],
        "kcl_residual_A_m2": sol["kcl_residual_A_m2"],
        "V_d_V": sol["V_d_V"],
        "V_0_V": V_0,
        "V_oc_V": V_oc,
        "V_oc_over_V_0": V_oc / V_0,
        "dphi_ES_V": sol["dphi_ES_V"],
        "f_pin": sol["f_pin"],
        "R_ox_intact_ohm_m2": sol["R_ox_intact_ohm_m2"],
        "R_eff_ES_ohm_m2": sol["R_eff_ES_ohm_m2"],
    }


def buried_oxide_pore_galvanic_check(a: float, L: float, rho_pin: float,
                                     R_ox_intact: float, J_corr_pore_A_m2: float,
                                     p: Params) -> dict:
    """Open-circuit check with an anodic p+-Si corrosion current at the oxide-only pore.

    Even when bare p+-Si at the base of an oxide-only pore drives a nonzero local
    anodic corrosion current density J_corr_pore_A_m2 (> 0 leaving p+-Si into KOH),
    KCL at node B (n-Si base) at J_ext = 0 still requires I_junc = 0, hence
    V_d = V_0 identically. The internal galvanic loop is closed on the p+ side
    by an equal cathodic current on the intact catalyst, shifting only the p+/KOH
    mixed potential dphi_ES negatively rather than shunting the buried junction.
    """
    if not p.buried_junction:
        raise ValueError("buried_oxide_pore_galvanic_check applies to buried_junction=True.")
    from model1d_electronic import oer_overpotential

    n_vt = p.n_id_buried * p.v_th
    V_0 = n_vt * math.log1p(p.J_L / p.J_0_buried)
    f_pin = min(0.9999, max(0.0, rho_pin * math.pi * a * a))
    J_pore_macro = f_pin * J_corr_pore_A_m2

    # Solve node-E KCL at J_ext = 0: (1 - f_pin) * i_int(dphi_ES) + J_pore_macro = 0
    def res_es(dphi_ES: float) -> float:
        def res_i(i_val: float) -> float:
            return oer_overpotential(i_val, p) + i_val * R_ox_intact - dphi_ES
        lo, hi = -10.0, 10.0
        while res_i(lo) > 0.0:
            lo *= 4.0
        while res_i(hi) < 0.0:
            hi *= 4.0
        i_int = brentq(res_i, lo, hi, xtol=1e-13, rtol=1e-13, maxiter=120)
        return (1.0 - f_pin) * i_int + J_pore_macro

    dphi_ES = brentq(res_es, -2.0, 2.0, xtol=1e-13, rtol=1e-13, maxiter=120)
    # Solve node-B KCL at J_ext = 0: I_junc(V_d) = 0
    V_d = brentq(
        lambda v: p.J_L - p.J_0_buried * math.expm1(min(v / n_vt, 100.0)),
        0.0, V_0 + 0.2, xtol=1e-14, rtol=1e-14, maxiter=100,
    )
    I_junc = p.J_L - p.J_0_buried * math.expm1(min(V_d / n_vt, 100.0))
    return {
        "I_junc_A_m2": I_junc,
        "V_d_V": V_d,
        "V_0_V": V_0,
        "V_d_minus_V_0_V": V_d - V_0,
        "dphi_ES_V": dphi_ES,
        "f_pin": f_pin,
        "J_corr_pore_mA_cm2": J_corr_pore_A_m2 / 10.0,
    }


def multilayer_vs_single_analysis(L_tot: float, n_layers: int, p: Params,
                                  d_metal: float = 1.0e-9,
                                  p_pin_single_per_nm: float = None,
                                  v_diss_metal: float = 1.0e-13) -> dict:
    """Illustrative comparison at fixed total oxide thickness.

    Sequential incoherent tunneling across n barriers gives a resistance
    n exp(beta L_tot/n) / A_tun_pref in parallel with L_tot/sigma_e0.
    A series contact penalty per inserted metal is treated as a budget.
    Independent sublayer pore fractions f_0 exp(-L_sub/L_p) would give
    a through-area fraction f_0**(n-1) times that of a single film.
    The serial loss estimate adds (n-1) d_metal/v_diss_metal for every
    positive finite metal recession speed. It omits lateral undercutting.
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
