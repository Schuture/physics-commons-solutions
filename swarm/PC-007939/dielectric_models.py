"""Physical constants, Gavish-Promislow bulk permittivity, exact anisotropic
Born self-energy, and MD-parameterized anisotropic dielectric profiles for
PC-007939.

Sources for parameters:
- Gavish-Promislow bulk NaCl/KCl/NaI/KI parameters: dos Santos, He & Netz,
  arXiv:2612.14999 (2026), Table 1.
- Graphene, silica, diamond interfacial dielectric shifts: Stärk, Stooß,
  Loche, Bonthuis, Netz & Schlaich, arXiv:2512.07548 (2025/2026), Table
  'shifts_materials' and Sec. V.
- Fumagalli et al. (2018) dead-layer benchmark (d_i = 0.71 nm per wall,
  eps_i = 2.1): quoted in Stärk et al., arXiv:2512.07548, Sec. V.D.
"""

from __future__ import annotations
import numpy as np

# Exact SI constants (2019 redefinition)
E_CHARGE = 1.602176634e-19       # C
EPS0 = 8.8541878128e-12          # F / m
KB = 1.380649e-23                # J / K
NA = 6.02214076e23               # 1 / mol
TEMP = 298.15                    # K
KBT = KB * TEMP                  # J
BETA = 1.0 / KBT                 # 1 / J

# Derived unit conversions (length in nm, concentration in M = mol/L)
MOLAR_TO_NM3 = 1000.0 * NA * 1e-27   # 0.602214076 ions / nm^3 per M
EPS0_NM = EPS0 * 1e-9                # F / nm
# Pressure conversion: kBT / nm^3 in MPa and atm
KBT_NM3_TO_MPA = KBT * 1e27 * 1e-6   # ~4.1164 MPa per (kBT/nm^3)
KBT_NM3_TO_ATM = KBT * 1e27 / 101325.0
# Surface charge density: e / nm^2 -> C / nm^2
E_OVER_EPS0_NM = E_CHARGE / EPS0_NM  # V * nm

# Salt parameters from dos Santos, He & Netz (2026), arXiv:2612.14999, Table 1
SALT_PARAMS = {
    "NaCl": {"d_nm": 0.249, "eps_ms": 27.9, "alpha_p": -11.59, "dB_nm": 0.369},
    "KCl":  {"d_nm": 0.230, "eps_ms": 35.0, "alpha_p": -10.02, "dB_nm": 0.406},
    "NaI":  {"d_nm": 0.270, "eps_ms": 18.3, "alpha_p": -14.58, "dB_nm": 0.392},
    "KI":   {"d_nm": 0.250, "eps_ms": 30.5, "alpha_p": -14.69, "dB_nm": 0.433},
}
EPS_W = 78.54


def eps_bulk_gp(c_M: float, salt: str = "NaCl", fixed_eps: float | None = None) -> float:
    """Gavish-Promislow bulk relative permittivity eps_b(c_r).

    Note: In arXiv:2612.14999 Table 1, alpha_p is tabulated as negative
    (e.g. -11.59 M^-1 for NaCl), while Eq. (gavish) subtracts b*L(3|alpha_p|c/b).
    Using L(x) = coth(x) - 1/x (odd in x), the sign convention that yields
    eps_b(c) decreasing from eps_w=78.54 toward eps_ms is:
        eps_b(c) = eps_w - (eps_w - eps_ms) * L(3 * |alpha_p| * c / (eps_w - eps_ms)).
    At c=3 M NaCl this gives eps_b=50.81 and lambda_D=0.1413 nm, matching
    arXiv:2612.14999's stated kappa_r^-1 = 0.14 nm.
    """
    if fixed_eps is not None:
        return float(fixed_eps)
    if c_M <= 0.0:
        return EPS_W
    p = SALT_PARAMS[salt]
    b = EPS_W - p["eps_ms"]
    x = 3.0 * abs(p["alpha_p"]) * c_M / b
    if x < 1e-4:
        L = x / 3.0 - x**3 / 45.0 + 2.0 * x**5 / 945.0
    else:
        L = 1.0 / np.tanh(x) - 1.0 / x
    return float(EPS_W - b * L)


def bjerrum_nm(eps_r: float) -> float:
    """Bjerrum length l_B = e^2 / (4 pi eps0 eps_r kBT) in nm."""
    return (E_CHARGE**2) / (4.0 * np.pi * EPS0 * eps_r * KBT) * 1e9


def debye_nm(c_M: float, eps_r: float) -> float:
    """Bulk Debye length lambda_D = 1/sqrt(8 pi l_B n_salt) in nm for 1:1 salt."""
    lB = bjerrum_nm(eps_r)
    n_nm3 = c_M * MOLAR_TO_NM3
    return 1.0 / np.sqrt(8.0 * np.pi * lB * n_nm3)


def aniso_born_ratio(eps_par: np.ndarray | float, eps_perp: np.ndarray | float,
                     eps_ref: float) -> np.ndarray | float:
    """Exact ratio U_Born(eps_par, eps_perp) / U_Born(eps_ref, eps_ref) for a
    spherical ion of fixed Born radius in a homogeneous uniaxial dielectric
    diag(eps_par, eps_par, eps_perp).

    By coordinate stretching z_tilde = alpha * z (alpha = sqrt(eps_par/eps_perp)),
    the sphere maps to a prolate (alpha > 1) or oblate (alpha < 1) spheroid in
    an isotropic medium eps_eff = sqrt(eps_par * eps_perp):
      alpha > 1: (eps_ref / eps_eff) * arccosh(alpha) / sqrt(alpha^2 - 1)
      alpha < 1: (eps_ref / eps_eff) * arccos(alpha)  / sqrt(1 - alpha^2)
      alpha = 1: eps_ref / eps_par.
    """
    ep = np.asarray(eps_par, dtype=float)
    ez = np.asarray(eps_perp, dtype=float)
    scalar = (ep.ndim == 0 and ez.ndim == 0)
    ep, ez = np.broadcast_arrays(ep, ez)
    out = np.empty_like(ep, dtype=float)
    ratio = ep / ez
    eeff = np.sqrt(ep * ez)
    alpha = np.sqrt(ratio)

    near = np.abs(ratio - 1.0) < 1e-7
    prol = (~near) & (ratio > 1.0)
    obla = (~near) & (ratio < 1.0)

    if np.any(near):
        # Taylor expansion around alpha=1: f(alpha) = 1 - (1/3)(alpha-1) + ...
        da = alpha[near] - 1.0
        out[near] = (eps_ref / eeff[near]) * (1.0 - da + (11.0 / 15.0) * da**2)
    if np.any(prol):
        a = alpha[prol]
        out[prol] = (eps_ref / eeff[prol]) * np.arccosh(a) / np.sqrt(a**2 - 1.0)
    if np.any(obla):
        a = alpha[obla]
        out[obla] = (eps_ref / eeff[obla]) * np.arccos(a) / np.sqrt(1.0 - a**2)
    return float(out) if scalar else out


def aniso_born_energy_kbt(eps_par: np.ndarray | float, eps_perp: np.ndarray | float,
                          eps_ref: float, aB_nm: float) -> np.ndarray | float:
    """Excess Born solvation energy beta * (U_Born(ep, ez) - U_Born(eps_ref, eps_ref))."""
    lB_ref = bjerrum_nm(eps_ref)
    fac = aniso_born_ratio(eps_par, eps_perp, eps_ref)
    return (lB_ref / (2.0 * aB_nm)) * (fac - 1.0)


def eps_perp_eff_emt(h_nm: float, delta_S_nm: float, eps_b: float) -> float:
    """Effective perpendicular permittivity from equivalent-circuit EMT
    (Stärk et al., arXiv:2512.07548, Eq. 31):
        eps_perp^eff(h) = h / [2*delta_S + (h - 2*delta_S)/eps_b].
    """
    if h_nm <= 2.0 * delta_S_nm:
        return 1.0
    return h_nm / (2.0 * delta_S_nm + (h_nm - 2.0 * delta_S_nm) / eps_b)


def _smooth_step(d: np.ndarray, d0: float, width: float) -> np.ndarray:
    """Smooth transition from 0 (d << d0) to 1 (d >> d0)."""
    return 0.5 * (1.0 + np.tanh((d - d0) / width))


def profile_factory(model: str, eps_b: float, h_nm: float,
                    width_nm: float = 0.03,
                    custom_eps_perp: float | None = None,
                    custom_eps_par: float | None = None):
    """Return callables (inv_eps_perp(z), eps_par(z), eps_perp_pos(z), meta)
    defined on z in [-h/2, h/2] (symmetric about midplane z=0).

    Distance from nearest wall: d(z) = h/2 - |z|.
    """
    half = 0.5 * h_nm

    if model == "M0_bulk":
        def inv_ep(z):
            return np.full_like(np.asarray(z, dtype=float), 1.0 / eps_b)
        def epar(z):
            return np.full_like(np.asarray(z, dtype=float), eps_b)
        meta = {"positive_local": True, "delta_S_perp_nm": 0.0, "delta_S_par_nm": 0.0,
                "dead_layer_nm": 0.0, "ion_excl_nm": 0.0}

    elif model in ("M1_graphene_step", "M1_graphene_smooth"):
        # Match Stärk et al. (2025/2026) graphene: delta_perp^S = 0.150 nm,
        # delta_par^S = -0.006 nm (essentially bulk-like parallel to carbon plane).
        # Vacuum gap of thickness d_v = 0.150 nm (eps=1) gives EXACT integral
        # int_0^{h/2} (1/eps_perp - 1/eps_b) dz = d_v * (1 - 1/eps_b), matching EMT Eq. (31).
        # Using smooth tanh interface of width_nm -> 0 converges to exact step.
        d_v = 0.150
        # For parallel: small excess so int (eps_par - eps_b) dz = 0.006 * (eps_b - 1)
        # Model as vacuum in [0, d_v] (loss d_v*(eps_b-1)) + peak at d_v+0.15 nm compensating
        # so total integral matches delta_par^S = -0.006 nm!
        amp_par = (d_v + 0.006) * (eps_b - 1.0) / (0.12 * np.sqrt(2.0 * np.pi))
        if model == "M1_graphene_step":
            w = 1e-4
        else:
            w = width_nm

        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_v, w)
            return 1.0 + (1.0 / eps_b - 1.0) * s

        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_v, w)
            base = 1.0 + (eps_b - 1.0) * s
        # First hydration peak centered at d = 0.32 nm, sigma = 0.12 nm
        # Truncated smoothly at wall so integral is preserved for h > 1.2 nm.
        # Note: because the peak is multiplied by s(d), actual integrated delta_S_par
        # at eps_b=78.54, h=4 nm is +0.007 nm (vs -0.006 nm target; bulk-like either way).
            bump = amp_par * np.exp(-0.5 * ((d - 0.32) / 0.12)**2) * s
            return base + bump

        meta = {"positive_local": True, "delta_S_perp_nm": d_v, "delta_S_par_nm": -0.006,
                "dead_layer_nm": d_v, "ion_excl_nm": d_v}

    elif model == "M1b_graphene_iso_dead":
        # Control: same dead layer as M1_graphene_smooth, but eps_par drops to 1
        # with NO compensating peak (so delta_par^S = +0.150 nm, isotropic dead layer).
        d_v = 0.150
        w = width_nm
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_v, w)
            return 1.0 + (1.0 / eps_b - 1.0) * s
        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_v, w)
            return 1.0 + (eps_b - 1.0) * s
        meta = {"positive_local": True, "delta_S_perp_nm": d_v, "delta_S_par_nm": d_v,
                "dead_layer_nm": d_v, "ion_excl_nm": d_v}

    elif model == "M1c_silica":
        # Illustrative silica-scale low-eps dead-layer sensitivity test (d_i = 0.30 nm,
        # eps_i = 2.0 -> equivalent vacuum Stern shift delta_perp^S = 0.148 nm at eps_b=78.54).
        # Note: distinct from Stärk et al. (arXiv:2512.07548) Table 'shifts_materials', which
        # reports positive delta_perp^w = +0.08 nm (+0.14 nm incl. surface polarization),
        # i.e. 2*delta_perp^w = L_eff - L_w > 0 (enhanced screening relative to a bulk slab
        # of thickness L_w, NOT a Stern dead-layer thickness delta_perp^S).
        d_i = 0.30
        eps_i = 2.0
        w = width_nm
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_i, w)
            return (1.0 / eps_i) + (1.0 / eps_b - 1.0 / eps_i) * s
        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_i, w)
            return eps_b * (0.9 + 0.1 * s)  # bulk-like parallel response near polar silica
        meta = {"positive_local": True, "delta_S_perp_nm": d_i * (1.0/eps_i - 1.0/eps_b) / (1.0 - 1.0/eps_b),
                "delta_S_par_nm": 0.03, "dead_layer_nm": d_i, "ion_excl_nm": 0.125}

    elif model == "M1d_hydrophilic":
        # Hydrophilic diamond from Stärk et al. Table 'shifts_materials':
        # delta_perp^w = -0.03 nm, delta_par^w = -0.02 nm (water layering enhances screening
        # relative to bulk slab of width L_w; model as negative delta_S^w -> higher-eps near wall).
        d_i = 0.25
        # Choose inv_ep slightly BELOW 1/eps_b near wall (e.g. eps_eff = 2*eps_b in 0.25 nm ->
        # wait: if delta_perp^w = -0.03 nm, L_eff = L_w - 0.06 nm -> LESS screening than bulk slab!
        # Read Stärk et al. carefully: "hydrophilic diamond shows a negative shift... screening
        # of a bulk-like slab of width L_w is more efficient than that of the confined water.")
        # So eps_i < eps_b such that d_i*(1/eps_i - 1/eps_b) = +0.03 nm -> eps_i ~ 7.5 for d_i=0.25 nm.
        eps_i = 1.0 / (1.0 / eps_b + 0.03 / d_i)
        w = width_nm
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_i, w)
            return (1.0 / eps_i) + (1.0 / eps_b - 1.0 / eps_i) * s
        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_i, w)
            # delta_par^w = -0.02 nm -> slightly reduced parallel eps near wall
            eps_ip = eps_b - 0.02 * (eps_b - 1.0) / d_i
            return eps_ip + (eps_b - eps_ip) * s
        meta = {"positive_local": True, "delta_S_perp_nm": 0.03, "delta_S_par_nm": 0.02,
                "dead_layer_nm": d_i, "ion_excl_nm": 0.125}

    elif model == "M2_md_osc":
        # Realistic MD-mimicking profile inspired by Stärk et al. (arXiv:2512.07548)
        # Fig. 2 (TIP4P/eps water in graphene slit):
        # - Vacuum depletion up to ~0.18 nm (inv_ep = 1)
        # - First damped oscillation in inv_ep(d) with negative lobe around d ~ 0.30 nm
        #   (overscreening/zero crossings), positive rebound ~0.48 nm, damped to 1/eps_b
        #   by ~1.0 nm (decay length 0.22 nm).
        # - Amplitude of vacuum edge adjusted so total integral int_0^inf (inv_ep - 1/eps_b) dd
        #   equals delta_perp^S * (1 - 1/eps_b) = 0.150 * (1 - 1/eps_b) nm!
        # - eps_par(d) drops to 1 in vacuum, peaks near ~2.1*eps_b at d~0.30 nm, oscillates
        #   and decays to eps_b by ~1.0 nm.
        target = 0.150 * (1.0 - 1.0 / eps_b)
        d_grid = np.linspace(0.0, 5.0, 10001)
        def _osc_tail(d):
            env = np.exp(-(d - 0.22) / 0.20) * _smooth_step(d, 0.20, 0.03)
            # Negative lobe around 0.28-0.38 nm, positive around 0.45-0.55 nm
            return env * (-1.3 * np.sin(2.0 * np.pi * (d - 0.22) / 0.32))
        I_osc = np.trapezoid(_osc_tail(d_grid), d_grid)
        # Choose d_v so int (1 - 1/eps_b)*(1 - s(d, d_v, 0.03)) + I_osc = target
        d_v = (target - I_osc) / (1.0 - 1.0 / eps_b)
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_v, 0.03)
            return 1.0 + (1.0 / eps_b - 1.0) * s + _osc_tail(d)
        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, 0.20, 0.03)
            osc = 1.15 * eps_b * np.exp(-(d - 0.28) / 0.18) * np.cos(2.0 * np.pi * (d - 0.28) / 0.32) * _smooth_step(d, 0.22, 0.03)
            return 1.0 + (eps_b - 1.0) * s + osc
        meta = {"positive_local": False, "delta_S_perp_nm": 0.150, "delta_S_par_nm": -0.006,
                "dead_layer_nm": d_v, "ion_excl_nm": 0.20}

    elif model == "M2p_md_osc_pos":
        # Strictly positive oscillating profile (layering oscillations without negative
        # local inv_eps lobe, so local nonlinear PB is uniquely solvable and VPB is SPD),
        # constrained to exact integral shift delta_perp^S = 0.150 nm!
        target = 0.150 * (1.0 - 1.0 / eps_b)
        d_grid = np.linspace(0.0, 5.0, 10001)
        def _osc_pos(d):
            env = np.exp(-(d - 0.25) / 0.22) * _smooth_step(d, 0.22, 0.03)
            # Small positive oscillation around 1/eps_b (stays > 0.002 everywhere!)
            return env * (0.010 * np.cos(2.0 * np.pi * (d - 0.28) / 0.30))
        I_osc = np.trapezoid(_osc_pos(d_grid), d_grid)
        d_v = (target - I_osc) / (1.0 - 1.0 / eps_b)
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, d_v, 0.03)
            return np.maximum(1e-4, 1.0 + (1.0 / eps_b - 1.0) * s + _osc_pos(d))
        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, 0.20, 0.03)
            osc = 0.9 * eps_b * np.exp(-(d - 0.28) / 0.20) * np.cos(2.0 * np.pi * (d - 0.28) / 0.30) * _smooth_step(d, 0.22, 0.03)
            return np.maximum(1.0, 1.0 + (eps_b - 1.0) * s + osc)
        meta = {"positive_local": True, "delta_S_perp_nm": 0.150, "delta_S_par_nm": -0.006,
                "dead_layer_nm": d_v, "ion_excl_nm": d_v}

    elif model == "M3_fumagalli_aniso":
        # Fumagalli et al. (2018) dead-layer fit as reported in Stärk et al. (2025/2026):
        # h_i = 0.71 nm per wall, eps_perp,i = 2.1, eps_par,i = eps_b (anisotropic!).
        # Note equivalent vacuum Stern thickness: 0.71 * (1/2.1 - 1/78.54) / (1 - 1/78.54) = 0.333 nm.
        h_i = 0.71
        eps_i = 2.1
        w = width_nm
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, h_i, w)
            return (1.0 / eps_i) + (1.0 / eps_b - 1.0 / eps_i) * s
        def epar(z):
            return np.full_like(np.asarray(z, dtype=float), eps_b)
        meta = {"positive_local": True,
                "delta_S_perp_nm": h_i * (1.0 / eps_i - 1.0 / eps_b) / (1.0 - 1.0 / eps_b),
                "delta_S_par_nm": 0.0, "dead_layer_nm": h_i, "ion_excl_nm": h_i}

    elif model == "M3b_fumagalli_iso":
        # Same Fumagalli dead layer, isotropic: eps_perp,i = eps_par,i = 2.1.
        h_i = 0.71
        eps_i = 2.1
        w = width_nm
        def inv_ep(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, h_i, w)
            return (1.0 / eps_i) + (1.0 / eps_b - 1.0 / eps_i) * s
        def epar(z):
            d = half - np.abs(np.asarray(z, dtype=float))
            s = _smooth_step(d, h_i, w)
            return eps_i + (eps_b - eps_i) * s
        meta = {"positive_local": True,
                "delta_S_perp_nm": h_i * (1.0 / eps_i - 1.0 / eps_b) / (1.0 - 1.0 / eps_b),
                "delta_S_par_nm": h_i * (eps_b - eps_i) / (eps_b - 1.0),
                "dead_layer_nm": h_i, "ion_excl_nm": h_i}

    elif model in ("M4_naive_eff_graph", "M4_naive_eff_fuma"):
        # Commonly invoked (incorrect!) gap-averaged uniform substitution eps_perp(z;h) = eps_perp^eff(h).
        d_S = 0.150 if model == "M4_naive_eff_graph" else 0.338
        eeff = eps_perp_eff_emt(h_nm, d_S, eps_b)
        def inv_ep(z):
            return np.full_like(np.asarray(z, dtype=float), 1.0 / eeff)
        def epar(z):
            return np.full_like(np.asarray(z, dtype=float), eps_b)
        meta = {"positive_local": True, "delta_S_perp_nm": d_S, "delta_S_par_nm": 0.0,
                "dead_layer_nm": 0.0, "ion_excl_nm": 0.0, "eps_eff_h": eeff}

    elif model == "M5_uniform_aniso":
        # Hypothetical gap-wide uniform uniaxial dielectric tensor (dos Santos & Levin 2026)
        ez = float(custom_eps_perp) if custom_eps_perp is not None else 20.0
        ep = float(custom_eps_par) if custom_eps_par is not None else eps_b
        def inv_ep(z):
            return np.full_like(np.asarray(z, dtype=float), 1.0 / ez)
        def epar(z):
            return np.full_like(np.asarray(z, dtype=float), ep)
        meta = {"positive_local": True, "delta_S_perp_nm": 0.0, "delta_S_par_nm": 0.0,
                "dead_layer_nm": 0.0, "ion_excl_nm": 0.0, "eps_perp_u": ez, "eps_par_u": ep}

    else:
        raise ValueError(f"Unknown dielectric model: {model}")

    def ep_pos(z):
        val = inv_ep(z)
        if not meta["positive_local"]:
            raise ValueError(f"Model {model} has negative inv_eps_perp(z); not positive-definite.")
        return 1.0 / val

    return inv_ep, epar, ep_pos, meta


if __name__ == "__main__":
    print("Self-check of dielectric_models.py:")
    for c in [0.01, 0.1, 0.3, 1.0, 2.0, 3.0, 4.0]:
        eb = eps_bulk_gp(c, "NaCl")
        print(f"  NaCl c={c:4.2f} M: eps_b={eb:5.2f}, l_B={bjerrum_nm(eb):.4f} nm, lambda_D={debye_nm(c, eb):.4f} nm")
    z = np.linspace(-2.0, 2.0, 4001)
    for m in ["M0_bulk", "M1_graphene_smooth", "M2_md_osc", "M3_fumagalli_aniso", "M4_naive_eff_graph", "M4_naive_eff_fuma"]:
        inv_ep, epar, _, meta = profile_factory(m, 78.54, 4.0)
        d_s_check = np.trapezoid(inv_ep(z[z >= 0]) - 1.0/78.54, z[z >= 0]) / (1.0 - 1.0/78.54)
        print(f"  {m:22s}: int_delta_S_perp={d_s_check:.4f} nm, min(inv_ep)={inv_ep(z).min():.4f}, min(epar)={epar(z).min():.2f}, max(epar)={epar(z).max():.2f}")
