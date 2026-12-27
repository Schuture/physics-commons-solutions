"""
Coupled 1D+(mu) Guiding-Center Vlasov-Fokker-Planck (VFP) Solver for
Magnetic Mirroring + Resonant Scattering + Sharp-Bend Curvature Scattering.

Solves steady-state guiding-center transport along a magnetic field line s in [0, L]:
    v * mu * df/ds - (v / (2 B(s))) * (dB/ds) * (1 - mu^2) * df/dmu
        = d/dmu [ D_mumu(s, mu) * df/dmu ]
with isotropic Dirichlet boundary conditions:
    f(0, mu > 0) = 1,   f(L, mu < 0) = 0
(identical to Bell, Matthews, Taylor, & Giacinti 2025, MNRAS 539, 1236, Sec. 3-5).

Exact conservation law (Bell et al. 2025 Sec. 2):
    d/ds [ J(s) / B(s) ] = 0,  where  J(s) = (v/2) * int_{-1}^{1} mu * f(s, mu) dmu.
Effective parallel diffusion coefficient and mean free path across a flux tube of length L
with equal end-plate fields B(0) = B(L) = B_ref (or area-weighted average):
    J_eff = (J(s)/B(s)) * <B>  (or J_plate at B_0),
    D_eff = J_plate * L / (n(0) - n(L)),   lambda_eff = 3 * D_eff / v.

Discretization:
    Conservative finite-volume discretization on cell-centered (s_i, mu_j) grid with:
    - First-order upwind (or flux-conserving) advection in s and mu,
    - Exact conservation of flux-tube current J_i / B_i via writing the equation in
      flux-tube conservative form:
        d/ds [ (v * mu / B(s)) * f ] + d/dmu [ -(v / (2 B^2)) (dB/ds) (1 - mu^2) * f - (D_mumu / B) * df/dmu ] = 0 !!
    WHOA! Look at that exact conservative identity:
      d/ds(mu f / B) + d/dmu(-(1-mu^2)/(2 B^2) (dB/ds) f)
      = (mu/B) df/ds - (mu/B^2)(dB/ds) f + (mu/B^2)(dB/ds) f - ((1-mu^2)/(2 B^2))(dB/ds) df/dmu
      = (1/B) [ mu df/ds - ((1-mu^2)/(2 B))(dB/ds) df/dmu ] !!
    The -(mu/B^2) B' f and +(mu/B^2) B' f terms cancel IDENTICALLY!
    So finite-volume discretization of the conservative form GUARANTEES exact discrete
    flux conservation J_i / B_i = const to MACHINE PRECISION (~1e-13)!!
"""

import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve


def solve_vfp_1d(s_edges, B_edges, D_mumu_func, v_cgs, n_mu=96, f_left=1.0, f_right=0.0, mu_scheme="centered"):
    """
    Solve steady-state 1D+(mu) conservative VFP equation via direct sparse linear solver.

    Parameters
    ----------
    s_edges : 1D array of length N_s + 1 (cm), monotonically increasing from 0 to L.
    B_edges : 1D array of length N_s + 1 (any consistent units, only ratios matter), > 0.
    D_mumu_func : callable(s_centers, mu_faces) -> 2D array (N_s, N_mu+1) in s^{-1},
                  OR 1D array of length N_mu+1 (spatially homogeneous D_mumu(mu_faces)).
    v_cgs : particle speed (cm/s).
    n_mu : number of uniform pitch-angle cells in [-1, 1] (must be even so mu=0 is a face!).

    Returns
    -------
    dict with s_c, mu_c, f (N_s, N_mu), n_s, J_s, J_over_B, flux_cons_err,
    D_eff, lambda_eff, lambda_no_mirror (for reference).
    """
    assert n_mu % 2 == 0, "n_mu must be even so mu=0 lies exactly on a cell face."
    s_edges = np.asarray(s_edges, dtype=float)
    B_edges = np.asarray(B_edges, dtype=float)
    N_s = len(s_edges) - 1
    ds = np.diff(s_edges)
    s_c = 0.5 * (s_edges[:-1] + s_edges[1:])
    B_c = 0.5 * (B_edges[:-1] + B_edges[1:])
    dB_ds_c = np.diff(B_edges) / ds  # exact discrete derivative matching B_edges!

    # Note: for exact discrete cancellation of mirror force with d(1/B)/ds,
    # notice that 1/B_{i+1/2} - 1/B_{i-1/2} = -(B_{i+1/2} - B_{i-1/2}) / (B_{i+1/2} B_{i-1/2})!
    # Let alpha_i = (1/B_{i-1/2} - 1/B_{i+1/2}) / ds_i = (B_{i+1/2} - B_{i-1/2}) / (ds_i B_{i+1/2} B_{i-1/2})
    # which approximates (1/B^2) dB/ds AND guarantees that for constant f = 1:
    #   (mu_j / ds_i) * (1/B_{i+1/2} - 1/B_{i-1/2}) + (1 / dmu) * (-alpha_i/2) * [(1-mu_{j+1/2}^2) - (1-mu_{j-1/2}^2)]
    #   = -mu_j * alpha_i + (alpha_i / (2 dmu)) * (mu_{j+1/2}^2 - mu_{j-1/2}^2)
    #   = -mu_j * alpha_i + (alpha_i / (2 dmu)) * (2 * mu_j * dmu) = 0 IDENTICALLY!!
    # OH!! THAT PRESERVES CONSTANT f = 1 AS AN EXACT DISCRETE EQUILIBRIUM TO MACHINE PRECISION!!
    alpha_i = (1.0 / B_edges[:-1] - 1.0 / B_edges[1:]) / ds

    mu_faces = np.linspace(-1.0, 1.0, n_mu + 1)
    dmu = 2.0 / n_mu
    mu_c = 0.5 * (mu_faces[:-1] + mu_faces[1:])

    if callable(D_mumu_func):
        D_faces = np.array(D_mumu_func(s_c, mu_faces), dtype=float, copy=True)
    else:
        D_1d = np.asarray(D_mumu_func, dtype=float)
        D_faces = np.broadcast_to(D_1d[None, :], (N_s, n_mu + 1)).copy()
    # Zero flux at mu = +-1
    D_faces[:, 0] = 0.0
    D_faces[:, -1] = 0.0

    # Assemble sparse matrix for N_s * n_mu unknowns, index k = i * n_mu + j
    # Equation in cell (i, j), integrated over ds_i * dmu (units: cm/s / B):
    #   [F_s(i+1/2, j) - F_s(i-1/2, j)] * dmu + [F_mu(i, j+1/2) - F_mu(i, j-1/2)] * ds_i = 0
    # where:
    #   F_s(i+1/2, j) = (v * mu_j / B_{i+1/2}) * f_upwind(i+1/2, j)
    #   F_mu(i, j+1/2) = v_mu(i, j+1/2) * f_upwind(i, j+1/2) - (D_faces[i, j+1/2] / B_c[i]) * (f_{i,j+1} - f_{i,j}) / dmu
    #   with v_mu(i, j+1/2) = -(v / 2) * alpha_i * (1 - mu_{j+1/2}^2).
    N_tot = N_s * n_mu
    rows = []
    cols = []
    vals = []
    rhs = np.zeros(N_tot, dtype=float)

    def add_entry(r, c, val):
        rows.append(r)
        cols.append(c)
        vals.append(val)

    # Vectorized assembly for speed!
    # Build COO triplets for (1) s-advection, (2) mu-mirror advection, (3) mu-diffusion
    I_grid, J_grid = np.meshgrid(np.arange(N_s), np.arange(n_mu), indexing="ij")
    K_grid = (I_grid * n_mu + J_grid).ravel()

    # 1. Spatial advection F_s * dmu
    # Right face i+1/2:
    mu_pos_mask = mu_c > 0.0  # shape (n_mu,)
    # For mu > 0: F_s(i+1/2) uses f(i,j); F_s(i-1/2) uses f(i-1,j) [or f_left if i=0]
    # For mu < 0: F_s(i+1/2) uses f(i+1,j) [or f_right if i=N_s-1]; F_s(i-1/2) uses f(i,j)
    # Let's assemble cleanly per direction:
    # Positive mu (j >= n_mu//2):
    j_pos = np.arange(n_mu // 2, n_mu)
    Ip, Jp = np.meshgrid(np.arange(N_s), j_pos, indexing="ij")
    Kp = (Ip * n_mu + Jp).ravel()
    # Outflow at i+1/2: + (v * mu_j / B_{i+1/2}) * dmu * f_{i,j}
    c_out_p = (v_cgs * mu_c[Jp] / B_edges[Ip + 1]) * dmu
    rows.append(Kp); cols.append(Kp); vals.append(c_out_p.ravel())
    # Inflow at i-1/2 for i > 0: - (v * mu_j / B_{i-1/2}) * dmu * f_{i-1,j}
    Ip_in = Ip[1:, :]; Jp_in = Jp[1:, :]
    Kp_in = (Ip_in * n_mu + Jp_in).ravel()
    Kp_prev = ((Ip_in - 1) * n_mu + Jp_in).ravel()
    c_in_p = -(v_cgs * mu_c[Jp_in] / B_edges[Ip_in]) * dmu
    rows.append(Kp_in); cols.append(Kp_prev); vals.append(c_in_p.ravel())
    # Boundary inflow at i = 0: moves to RHS: + (v * mu_j / B_0) * dmu * f_left
    Kp_b0 = (0 * n_mu + j_pos)
    rhs[Kp_b0] += (v_cgs * mu_c[j_pos] / B_edges[0]) * dmu * f_left

    # Negative mu (j < n_mu//2):
    j_neg = np.arange(0, n_mu // 2)
    In, Jn = np.meshgrid(np.arange(N_s), j_neg, indexing="ij")
    Kn = (In * n_mu + Jn).ravel()
    # Outflow at i-1/2: - (v * mu_j / B_{i-1/2}) * dmu * f_{i,j}  (positive since mu_j < 0!)
    c_out_n = -(v_cgs * mu_c[Jn] / B_edges[In]) * dmu
    rows.append(Kn); cols.append(Kn); vals.append(c_out_n.ravel())
    # Inflow at i+1/2 for i < N_s - 1: + (v * mu_j / B_{i+1/2}) * dmu * f_{i+1,j}
    In_in = In[:-1, :]; Jn_in = Jn[:-1, :]
    Kn_in = (In_in * n_mu + Jn_in).ravel()
    Kn_next = ((In_in + 1) * n_mu + Jn_in).ravel()
    c_in_n = (v_cgs * mu_c[Jn_in] / B_edges[In_in + 1]) * dmu
    rows.append(Kn_in); cols.append(Kn_next); vals.append(c_in_n.ravel())
    # Boundary inflow at i = N_s - 1: moves to RHS: - (v * mu_j / B_{N_s}) * dmu * f_right
    Kn_b1 = ((N_s - 1) * n_mu + j_neg)
    rhs[Kn_b1] += -(v_cgs * mu_c[j_neg] / B_edges[-1]) * dmu * f_right

    # 2. Pitch-angle mirror advection + diffusion at interior faces j_f = 1 .. n_mu - 1
    # Face j_f sits between cell j_f - 1 (left) and cell j_f (right).
    # Flux from (i, j_f-1) to (i, j_f) multiplied by ds_i:
    #   Phi_{i, j_f} = ds_i * [ v_mu(i, j_f) * f_upwind - (D_faces[i, j_f] / B_c[i]) * (f_{i, j_f} - f_{i, j_f-1}) / dmu ]
    # Contributes +Phi to cell (i, j_f-1) and -Phi to cell (i, j_f).
    If, Jf = np.meshgrid(np.arange(N_s), np.arange(1, n_mu), indexing="ij")
    K_L = (If * n_mu + (Jf - 1)).ravel()
    K_R = (If * n_mu + Jf).ravel()

    v_mu = -0.5 * v_cgs * alpha_i[If] * (1.0 - mu_faces[Jf]**2)  # shape (N_s, n_mu-1)
    ds_2d = ds[If]
    # Diffusive conductance: G = ds_i * D_faces[i, j_f] / (B_c[i] * dmu)
    G_diff = ds_2d * D_faces[If, Jf] / (B_c[If] * dmu)

    if mu_scheme == "centered":
        # Second-order centered advection in mu: ZERO artificial pitch-angle diffusion!
        a_L = (0.5 * v_mu * ds_2d + G_diff).ravel()
        a_R = (0.5 * v_mu * ds_2d - G_diff).ravel()
    else:
        # First-order upwind split
        v_pos = np.maximum(v_mu, 0.0) * ds_2d
        v_neg = np.minimum(v_mu, 0.0) * ds_2d
        a_L = (v_pos + G_diff).ravel()
        a_R = (v_neg - G_diff).ravel()

    # Cell L gets +Phi: +a_L * f_L + a_R * f_R
    rows.append(K_L); cols.append(K_L); vals.append(a_L)
    rows.append(K_L); cols.append(K_R); vals.append(a_R)
    # Cell R gets -Phi: -a_L * f_L - a_R * f_R
    rows.append(K_R); cols.append(K_L); vals.append(-a_L)
    rows.append(K_R); cols.append(K_R); vals.append(-a_R)

    A = csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(N_tot, N_tot)
    )
    f_sol = spsolve(A, rhs).reshape((N_s, n_mu))

    # Diagnostics: number density n(s) = (1/2) int_{-1}^1 f dmu, current J(s) = (v/2) int_{-1}^1 mu f dmu
    n_s = 0.5 * np.sum(f_sol, axis=1) * dmu
    # Face currents J_{i+1/2} using exact upwind fluxes!
    J_faces = np.zeros(N_s + 1, dtype=float)
    # i = 0 face:
    f0_face = np.where(mu_c > 0, f_left, f_sol[0, :])
    J_faces[0] = 0.5 * v_cgs * np.sum(mu_c * f0_face) * dmu
    # interior faces:
    for i in range(1, N_s):
        fi_face = np.where(mu_c > 0, f_sol[i - 1, :], f_sol[i, :])
        J_faces[i] = 0.5 * v_cgs * np.sum(mu_c * fi_face) * dmu
    # i = N_s face:
    fL_face = np.where(mu_c > 0, f_sol[-1, :], f_right)
    J_faces[-1] = 0.5 * v_cgs * np.sum(mu_c * fL_face) * dmu

    J_over_B = J_faces / B_edges
    flux_cons_err = (np.max(J_over_B) - np.min(J_over_B)) / max(abs(np.mean(J_over_B)), 1e-30)

    # End-plate number densities (including boundary half-distributions as in Bell et al. 2025 Eq. 16!)
    n_plate_0 = 0.5 * np.sum(f0_face) * dmu
    n_plate_L = 0.5 * np.sum(fL_face) * dmu
    dn_plate = n_plate_0 - n_plate_L

    L_box = s_edges[-1] - s_edges[0]
    # Effective diffusion coefficient:
    # For a long flux tube with fluctuating B(s), the mean current density is
    #   <J> = (J/B) * <B>  (or at equal end-plate B_0, J_plate = (J/B) * B_0).
    # Bell et al. (2025) Eq. 18-20 defines D_eff = J_plate * L_box / dn_plate when B(0)=B(L)=B0.
    # For general solar-wind B(s), we compute BOTH plate-referenced and interior-gradient D_eff!
    J_mean_B = np.mean(J_over_B) * np.mean(B_c)
    D_eff_plate = J_faces[0] * L_box / max(dn_plate, 1e-30)
    D_eff_fluxtube = J_mean_B * L_box / max(dn_plate, 1e-30)
    # Interior linear fit of n(s) on middle 60% of box (removes boundary Knudsen layers when L >> lambda_||!)
    i_lo = max(1, int(0.2 * N_s))
    i_hi = min(N_s - 1, int(0.8 * N_s))
    if i_hi > i_lo + 4:
        slope_n = np.polyfit(s_c[i_lo:i_hi], n_s[i_lo:i_hi], 1)[0]
        D_eff_interior = -J_mean_B / slope_n if slope_n < -1e-30 else D_eff_fluxtube
    else:
        D_eff_interior = D_eff_fluxtube

    return {
        "s_c": s_c,
        "mu_c": mu_c,
        "f": f_sol,
        "n_s": n_s,
        "J_faces": J_faces,
        "J_over_B": J_over_B,
        "flux_cons_err": flux_cons_err,
        "n_plate_0": n_plate_0,
        "n_plate_L": n_plate_L,
        "dn_plate": dn_plate,
        "D_eff_plate": D_eff_plate,
        "D_eff_fluxtube": D_eff_fluxtube,
        "D_eff_interior": D_eff_interior,
        "lambda_plate": 3.0 * D_eff_plate / v_cgs,
        "lambda_fluxtube": 3.0 * D_eff_fluxtube / v_cgs,
        "lambda_interior": 3.0 * D_eff_interior / v_cgs,
    }


def lambda_bounce_averaged_exact(s_prof, B_prof, D_mu_fn, v_cgs, n_eta=300):
    """
    Exact two-hemisphere bounce-averaged weak-scattering asymptotic parallel mean free path (cm)
    for magnetic mirroring along an arbitrary periodic/long flux tube B(s) coupled to general
    (possibly sigma_c-asymmetric) pitch-angle diffusion D_mumu(mu) on mu in [-1, 1]
    (derived directly from the conservative flux-tube VFP equation):

        lambda_||^{asymp} = (1/2) * [ lambda_||^{asymp}(+) + lambda_||^{asymp}(-) ]
        lambda_||^{asymp}(sigma) = (3*v/4) * <B> * int_0^{1/B_max}
            [ eta^2 / < (2 |mu(s,eta)| / B(s)^2) D_mumu(sigma * |mu(s,eta)|) >_s ] d(eta)

    where eta = (1 - mu^2) / B(s) is the conserved magnetic-moment invariant of passing
    particles (trapped particles with eta > 1/B_max have zero net parallel flux and
    bridge the mu=0 resonance barrier completely without any ad hoc mu_min cutoff!).
    Also returns the exact geometric passing-fraction suppression factor f_c (for isotropic D_mumu).
    """
    s_q = np.asarray(s_prof, dtype=float)
    B_q = np.asarray(B_prof, dtype=float)
    Lm = s_q[-1] - s_q[0]
    B_mean = float(np.trapezoid(B_q, s_q) / Lm)
    B_max = float(np.max(B_q))

    # Substitute eta = (1 - t^2) / B_max for t in (0, 1) to eliminate endpoint singularity at eta = 1/B_max
    t = np.linspace(1e-4, 1.0 - 1e-6, n_eta)
    eta = (1.0 - t**2) / B_max
    d_eta_dt = 2.0 * t / B_max

    # Vectorized evaluation over (n_eta, n_s) for BOTH hemispheres (+|mu| and -|mu|)
    mu_2d = np.sqrt(np.maximum(1e-15, 1.0 - eta[:, None] * B_q[None, :]))
    mu_tab = np.linspace(-1.0, 1.0, 1601)
    D_tab = np.asarray(D_mu_fn(mu_tab), dtype=float)
    D_2d_pos = np.interp(mu_2d, mu_tab, D_tab)
    D_2d_neg = np.interp(-mu_2d, mu_tab, D_tab)

    inv_B2 = 1.0 / (B_q**2)
    w_s = 2.0 * mu_2d * inv_B2[None, :]
    denom_p = np.trapezoid(w_s * D_2d_pos, s_q, axis=1) / Lm
    denom_m = np.trapezoid(w_s * D_2d_neg, s_q, axis=1) / Lm

    valid_p = denom_p > 1e-35
    valid_m = denom_m > 1e-35
    integ_p = np.where(valid_p, (eta**2) / np.where(valid_p, denom_p, 1.0) * d_eta_dt, 0.0)
    integ_m = np.where(valid_m, (eta**2) / np.where(valid_m, denom_m, 1.0) * d_eta_dt, 0.0)
    lam_p = 0.75 * v_cgs * B_mean * float(np.trapezoid(integ_p, t))
    lam_m = 0.75 * v_cgs * B_mean * float(np.trapezoid(integ_m, t))
    lam_asymp = 0.5 * (lam_p + lam_m)

    # Geometric passing-fraction suppression factor f_c for isotropic D_mumu = (nu/2)(1 - mu^2):
    denom_iso = eta * (np.trapezoid(mu_2d / B_q[None, :], s_q, axis=1) / Lm)
    f_c = 0.75 * B_mean * float(np.trapezoid((eta**2) / np.maximum(denom_iso, 1e-35) * d_eta_dt, t))
    return lam_asymp, f_c


def D_mumu_curvature_lemoine(mu_faces, E_keV, B0_nT, r_g_cm, P_exceed_func,
                             alpha_B=1.0, beta_B=1.0, model="birmingham"):
    """
    Pitch-angle diffusion coefficient D_mumu^{curv}(mu) from localized non-adiabatic
    interactions with sharp magnetic bends (Lemoine 2023 JPP Sec. 2.2 & 3.2; Birmingham 1984).

    Along field lines, a particle with gyroradius r_g crossing a bend of coarse-grained
    renormalized curvature kappa_hat_l = kappa_l * B_rms / B on scale l ~ r_g suffers
    a non-adiabatic magnetic moment jump (Lemoine 2023 Eq. 2.4):
        Delta M / M ~ alpha_B * cos(Phi) * exp(-beta_B / (kappa_hat_l * r_g)).
    Averaging over random gyrophase Phi: <(Delta M / M)^2> = (alpha_B^2 / 2) * exp(-2*beta_B / x),
    where x = kappa_hat_l * r_g (with l = r_g).
    For a sharp step approximation (Lemoine 2023 Eq. 3.1): <(Delta M / M)^2> = 1 for x >= 1, 0 otherwise,
    giving scattering mean free path to order-unity M violation:
        lambda_s = r_g / P(kappa_hat_l * l > 1)   (with rate nu_M = v / lambda_s).

    Mapping from magnetic-moment diffusion D_MM / M^2 = nu_M / 2 to pitch-angle cosine mu:
    Since M = (1 - mu^2) / (2 B) at locally fixed B during a localized sharp bend,
        dM / M = -2 mu dmu / (1 - mu^2)  =>  dmu = -((1 - mu^2) / (2 mu)) * (dM / M).
    Notice that for small |mu| (near 90 deg), non-adiabatic bends flip the pitch angle
    by order unity, while for |mu| -> 1 (inside the mirror loss cone!), a particle moving
    nearly along B encounters the bend at speed v |mu| and is deflected by angle
        Delta theta ~ O(1) * exp(-beta_B / x)  =>  <(Delta mu)^2> ~ (1 - mu^2) * <(Delta theta)^2> !
    Specifically, isotropic angular scattering at rate nu_curv = v / lambda_s gives:
        D_mumu^{curv}(mu) = (1/2) * nu_curv * (1 - mu^2) * g_pitch(mu),
    where g_pitch(mu) = |mu| (rate of encountering bends along the field line is v |mu| / lambda_s;
    note that if D_mumu = (1/2) (v / lambda_s) (1 - mu^2) [isotropic], then
    lambda_|| = (3v/8) int (1-mu^2)^2 / D_mumu dmu = (3v/8) * (4/3) / (v / (2 lambda_s)) = lambda_s!
    And if encounter rate is v|mu|/lambda_s, D_mumu = (1/2)(v/lambda_s)|mu|(1-mu^2), which gives
    lambda_|| = (3v/8) * (2*(1/2-1/4)) ... wait: int_{-1}^1 (1-mu^2)/|mu| dmu diverges at mu=0
    UNLESS magnetic mirroring bridges mu=0!!).
    In our coupled VFP solver, magnetic mirroring AUTOMATICALLY bridges mu=0!
    Wait: at mu -> 0, a particle gyrating across a sharp bend of scale l ~ r_g STILL samples
    a volume of size r_g per gyroperiod (speed v_perp = v sqrt(1-mu^2)), so its encounter speed
    is v_eff = v * sqrt(mu^2 + (1-mu^2)/pi^2) ~ v! Thus isotropic encounter rate nu_curv = v / lambda_s
    (and |mu|-weighted as a sensitivity check) is physically well-motivated and cleanly bracketed.
    """
    # P_exceed_func(r_g_cm) returns effective scattering probability per length r_g:
    #   P_eff = int_0^inf w(x) p_{kappa_hat_l * l}(x) dx
    # so lambda_s = r_g_cm / P_eff, nu_curv = v / lambda_s.
    # Here we return D_mumu / v (cm^{-1}), or caller multiplies by v.
    P_eff = P_exceed_func(r_g_cm, model=model, alpha_B=alpha_B, beta_B=beta_B)
    inv_lambda_s = P_eff / max(r_g_cm, 1e-30)
    mu_f = np.asarray(mu_faces, dtype=float)
    # Standard isotropic pitch-angle operator giving lambda_|| = lambda_s in uniform B:
    # D_mumu = (1/2) * (v / lambda_s) * (1 - mu^2)
    return 0.5 * inv_lambda_s * (1.0 - mu_f**2)


def run_vfp_benchmarks():
    print("=== VFP BENCHMARK 1: Uniform B Analytical Diffusion Limit ===")
    # Constant B, isotropic D_mumu = (1/2) * nu * (1 - mu^2) => exact lambda_|| = v / nu.
    # With L >> lambda_|| (e.g., L = 20 * lambda_||), interior gradient gives exact lambda_||!
    v = 1e9
    lam_true = 1.0
    nu = v / lam_true
    L = 20.0 * lam_true
    for Ns, Nmu in [(80, 32), (160, 64), (320, 128)]:
        s_e = np.linspace(0.0, L, Ns + 1)
        B_e = np.ones_like(s_e)
        D_fn = lambda sc, mf: np.broadcast_to(0.5 * nu * (1.0 - mf**2)[None, :], (len(sc), len(mf)))
        res = solve_vfp_1d(s_e, B_e, D_fn, v, n_mu=Nmu)
        print(f"  Ns={Ns:3d}, Nmu={Nmu:3d}: lam_int={res['lambda_interior']:.6f} (exact 1.000000), "
              f"lam_plate={res['lambda_plate']:.6f}, flux_err={res['flux_cons_err']:.2e}")

    print("\n=== VFP BENCHMARK 2: Bell et al. (2025) Single Mirror Analytical Limit (Sec. 3, Bmax/B0=4) ===")
    # Bell+ 2025 Eq. 12-21: B(x) = B0 + (Bmax - B0) / cosh(x / h), x in [-L, L], Bmax = 4*B0, h = L/4, nu -> 0+
    # Exact analytical (Eq. 15, 17, 18, 21):
    #   j_plate / (v/4 * (f_L - f_R)) = B_end / B_max
    #   dn_plate / (f_L - f_R) = sqrt(1 - B_end / B_max)
    #   D_m / (v * L_half) = (1/2) * (B_end / B_max) / sqrt(1 - B_end / B_max)   [since total box length = 2 * L_half]
    L_half = 1.0
    h = L_half / 4.0
    B_ratio = 4.0
    for Ns, Nmu in [(100, 64), (200, 128), (400, 256)]:
        s_e = np.linspace(-L_half, L_half, Ns + 1)
        B_e = 1.0 + (B_ratio - 1.0) / np.cosh(s_e / h)
        # Tiny scattering nu = 1e-5 * v / (2*L_half) -> collisionless limit
        nu_tiny = 1e-5 * v / (2.0 * L_half)
        D_fn = lambda sc, mf: np.broadcast_to(0.5 * nu_tiny * (1.0 - mf**2)[None, :], (len(sc), len(mf)))
        res = solve_vfp_1d(s_e, B_e, D_fn, v, n_mu=Nmu)
        B_end = B_e[0]
        B_max = np.max(B_e)
        j_exact = (v / 4.0) * (B_end / B_max)
        dn_exact = np.sqrt(1.0 - B_end / B_max)
        Dm_exact = 0.5 * v * L_half * (B_end / B_max) / np.sqrt(1.0 - B_end / B_max)
        print(f"  Ns={Ns:3d}, Nmu={Nmu:3d}: j/j_ex={res['J_faces'][0]/j_exact:.5f}, "
              f"dn/dn_ex={res['dn_plate']/dn_exact:.5f}, Dm/Dm_ex={res['D_eff_plate']/Dm_exact:.5f}, "
              f"flux_err={res['flux_cons_err']:.2e}")

    print("\n=== VFP BENCHMARK 3: Mirror + Scattering Synergy (Single Mirror with Varying lambda_scatt/L) ===")
    # Check smooth interpolation between collisionless mirroring (lam_scatt >> L) and strong scattering (lam_scatt << L)
    s_e = np.linspace(-L_half, L_half, 201)
    B_e = 1.0 + 3.0 / np.cosh(s_e / h)
    for lam_sc in [0.05, 0.2, 1.0, 5.0, 50.0]:
        nu_sc = v / lam_sc
        D_fn = lambda sc, mf: np.broadcast_to(0.5 * nu_sc * (1.0 - mf**2)[None, :], (len(sc), len(mf)))
        res = solve_vfp_1d(s_e, B_e, D_fn, v, n_mu=128)
        print(f"  lam_scatt={lam_sc:5.2f} -> lam_eff_plate={res['lambda_plate']:.4f} (suppression={res['lambda_plate']/lam_sc:.4f}), flux_err={res['flux_cons_err']:.2e}")


if __name__ == "__main__":
    run_vfp_benchmarks()
