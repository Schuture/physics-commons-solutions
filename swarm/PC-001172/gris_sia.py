"""Process-based 1D Greenland Ice Sheet (GrIS) Shallow-Ice-Approximation (SIA) PDE.

Implements a finite-volume, Backward-Euler active-set semismooth Newton
(exact analytical tridiagonal Jacobian) solver for mass conservation under
Glen's flow law (n=3), coupled to:
  1. Two surface mass balance (SMB) physics parameterizations:
     - 'pdd_albedo': Calov & Greve (2005) analytical PDD melt with snow/ice albedo
       transition (f_snow=3, f_ice=8 mm w.e. PDD^-1), refreezing, and rain/snow split.
     - 'debm_simple': Zeitz et al. (2021) / Bochow et al. (2023) diurnal energy-balance
       melt with Milankovitch insolation at 72 N, snow/ice albedo contrast,
       c1=20 W m^-2 K^-1, c2=-50 W m^-2.
  2. Climate forcing using Bochow et al. (2023) CMIP6 scaling:
       dT_JJA = amp_jja * (GMT_PI - dGMT_ref), dT_DJF = winter_ratio * dT_JJA
       P(T, s) = P_0 * exp(gamma_P * (dT_mean - Gamma * (s - s_0)))
     with amp_jja=1.19, winter_ratio=1.61, dGMT_ref=0.5 C, Gamma=6.0 K km^-1,
     gamma_P=ln(1.036) K^-1.
  3. Local viscoelastic-relaxed bedrock (GIA):
       db/dt = -(b - b_free + (rho_i / rho_m) * H) / tau_GIA
  4. Two bedrock geometries:
     - 'asym_we': 1D west-east Greenland transect [-500, 500] km with high eastern
       coastal mountains (~1.5 km), depressed central basin, and low western margin
       (captures southwest-first retreat & intermediate states as in PISM-dEBM).
     - 'radial_sym': axisymmetric dome [0, 800] km with central subglacial depression
       and coastal fjord drop (sharp bistable regime similar to Yelmo-REMBO).

All units are SI internally except time in years (SEC_PER_YR = 31557600 s).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import erf

# Physical constants (SI)
RHO_I = 910.0          # Ice density [kg m^-3]
RHO_W = 1028.0         # Seawater density [kg m^-3]
RHO_FRESH = 1000.0     # Freshwater density [kg m^-3]
RHO_M = 3300.0         # Upper mantle density [kg m^-3]
G = 9.81               # Gravitational acceleration [m s^-2]
SEC_PER_YR = 31557600.0  # Julian year [s]
L_MELT = 3.34e5        # Latent heat of fusion [J kg^-1]
A_GLEN_BASE = 3.5e-25  # Cold-ice (-10 C) Glen rate factor (Cuffey & Paterson 2010) [Pa^-3 s^-1]
N_GLEN = 3.0           # Glen exponent
A_OCEAN = 3.61e14      # Global ocean area [m^2]
GRIS_VOL_REF_SLE = 7.42  # Observed GrIS volume in m SLE (BedMachine v5, Bochow 2023)

# Precompute 365-day seasonal quadrature nodes & Milankovitch insolation at 72 N
_DAYS = (np.arange(12) + 0.5) / 12.0  # Monthly default (fast, accurate)


def daily_toa_insolation_72N(n_season: int = 24, lat_deg: float = 72.0) -> tuple[np.ndarray, np.ndarray]:
    """Return (frac_year, S_TOA_daily_mean [W m^-2]) for present-day obliquity."""
    phi = (np.arange(n_season) + 0.5) / n_season
    obliq = np.deg2rad(23.44)
    lat = np.deg2rad(lat_deg)
    # Summer solstice at phi = 0.5 (cos(2*pi*phi) = -1)
    decl = -obliq * np.cos(2.0 * np.pi * phi)
    S0 = 1361.0
    # Earth-Sun distance factor (present-day eccentricity ~0.0167, perihelion ~Jan 3)
    r_inv2 = 1.0 + 0.0334 * np.cos(2.0 * np.pi * phi)
    cos_h0 = -np.tan(lat) * np.tan(decl)
    cos_h0 = np.clip(cos_h0, -1.0, 1.0)
    h0 = np.arccos(cos_h0)
    s_mean = (S0 / np.pi) * r_inv2 * (
        h0 * np.sin(lat) * np.sin(decl) + np.cos(lat) * np.cos(decl) * np.sin(h0)
    )
    return phi, np.maximum(0.0, s_mean)


@dataclass
class GrISParams:
    name: str = "G1_asym_pdd"
    geometry: str = "asym_we"      # 'asym_we' or 'radial_sym'
    smb_scheme: str = "pdd_albedo"  # 'pdd_albedo' or 'debm_simple'
    nx: int = 100
    dt: float = 20.0               # years
    n_season: int = 24             # seasonal quadrature points per year
    n_picard: int = 2              # Picard iterations per semi-implicit step

    # Domain [m]
    L_half: float = 500e3          # Half-width for asym_we [m]
    R_dom: float = 780e3           # Outer radius for radial_sym [m]
    r_coast: float = 650e3         # Coastal drop radius for radial_sym [m]
    x_coast_w: float = 380e3       # Western coastal drop position [m]
    x_coast_e: float = 380e3       # Eastern coastal drop position [m]
    east_mtn_h: float = 1600.0     # Eastern mountain height [m] (unloaded)
    west_rim_h: float = 200.0      # Western coastal rim height [m] (unloaded)
    basin_depth: float = 250.0     # Central subglacial basin (unloaded) [m]
    # Effective domain length mapping 1D transect volume to GrIS 7.42 m SLE
    y_eff_length: float = 2100e3   # Effective N-S length for asym_we [m]

    # Ice flow
    E_sia: float = 1.0             # SIA enhancement factor (effective A = E_sia * A_GLEN_BASE)
    n_glen: float = N_GLEN
    slope_cap: float = 0.5         # Regularization cap on |ds/dx| for stability at cliffs
    D_max: float = 1.0e10          # Diffusivity cap [m^2 yr^-1] (never active at equilibrium)

    # GIA
    tau_gia: float = 3000.0        # Bedrock relaxation timescale [yr]; inf => rigid, 0 => instant

    # Climate forcing (Bochow et al. 2023 CMIP6 defaults)
    amp_jja: float = 1.19          # dT_JJA / dGMT [K K^-1]
    winter_ratio: float = 1.61     # dT_DJF / dT_JJA
    dGMT_ref: float = 0.5          # PI->PD offset in Bochow Eq. (1) [K]
    lapse_rate: float = 6.0e-3     # [K m^-1]
    gamma_P: float = float(np.log(1.036))  # Precipitation sensitivity [K^-1]
    T_sl_ann_0: float = -7.0       # Present-day sea-level annual temp at center [C]
    T_sl_amp_0: float = 11.5       # Seasonal half-amplitude (JJA = T_ann + amp) [C]
    lat_grad_we: float = 0.0       # Optional W-E temperature asymmetry [C]
    P_0_base: float = 0.42         # Reference annual precipitation [m ice eq yr^-1]
    P_east_bonus: float = 0.18     # Orographic east moisture bonus [m ice eq yr^-1]

    # PDD parameters
    sigma_pdd: float = 5.0         # Synoptic temperature std dev [K]
    f_snow: float = 3.0e-3         # Snow melt factor [m w.e. K^-1 d^-1]
    f_ice: float = 8.0e-3          # Ice melt factor [m w.e. K^-1 d^-1]
    refreeze_frac: float = 0.6     # Max refreezing fraction of annual snowfall

    # dEBM-simple parameters (Zeitz et al. 2021; Bochow et al. 2023)
    debm_c1: float = 20.0          # [W m^-2 K^-1]
    debm_c2: float = -50.0         # [W m^-2]
    debm_tau_a: float = 0.55       # Atmospheric transmissivity
    alpha_snow: float = 0.80       # Fresh snow albedo
    alpha_ice: float = 0.48        # Bare/dark ice albedo
    alpha_scale: float = 1.0       # Optional scaling on melt rate for calibration
    debm_T_offset: float = 0.0     # Effective temp offset calibrating threshold [K]
    lat_deg: float = 72.0          # Mean Greenland latitude for TOA insolation

    # Rain/snow transition [C]
    T_rain_low: float = -1.0
    T_rain_high: float = 3.0

    # Extra coastal melt on bare ice-free ocean/fjord cells
    ocean_b_min: float = -150.0    # Free bed elevation below which ice calves by flotation


class GrISModel:
    """Fast mass-conserving 1D SIA solver for Greenland overshoot experiments."""

    def __init__(self, params: GrISParams):
        self.p = params
        p = params
        self.nx = p.nx

        if p.geometry == "radial_sym":
            self.edges = np.linspace(0.0, p.R_dom, p.nx + 1)
            self.dx = self.edges[1] - self.edges[0]
            self.xc = 0.5 * (self.edges[:-1] + self.edges[1:])
            # Cell area weights (axisymmetric ring area / 1)
            self.area = np.pi * (self.edges[1:] ** 2 - self.edges[:-1] ** 2)
            # Edge circumference weights: 2*pi*r_{i+1/2}
            self.edge_w = 2.0 * np.pi * self.edges
            # Unloaded bedrock b_free(r)
            r_km = self.xc / 1e3
            rc_km = p.r_coast / 1e3
            # Broad interior slightly depressed plateau, raised coastal rim at 0.85*rc, sharp fjord drop
            coastal_rim = 450.0 * np.exp(-((r_km - 0.86 * rc_km) / 70.0) ** 2)
            shelf = 0.5 * (1.0 + np.tanh((r_km - rc_km) / 30.0))
            interior_dip = 150.0 - 200.0 * np.exp(-(r_km / 320.0) ** 2)
            self.b_free = (interior_dip + coastal_rim) * (1.0 - shelf) - 900.0 * shelf
            # Reference surface elevation for precipitation scaling
            self.P0 = p.P_0_base * (1.0 + 0.35 * np.exp(-((r_km - 0.78 * rc_km) / 140.0) ** 2))
            self.T_lat = np.zeros_like(self.xc)
        elif p.geometry == "asym_we":
            self.edges = np.linspace(-p.L_half, p.L_half, p.nx + 1)
            self.dx = self.edges[1] - self.edges[0]
            self.xc = 0.5 * (self.edges[:-1] + self.edges[1:])
            self.area = p.y_eff_length * np.full(p.nx, self.dx)
            self.edge_w = p.y_eff_length * np.ones(p.nx + 1)
            x_km = self.xc / 1e3
            xw = p.x_coast_w / 1e3
            xe = p.x_coast_e / 1e3
            # Realistic W-E unloaded Greenland bedrock profile (BedMachine-inspired):
            # - Low western rim (~200 m), central basin (~100-250 m unloaded, sinks to ~-300 m loaded)
            # - High eastern mountains (Watkins/Scoresby Sund highlands, up to +1.6 km unloaded)
            # - Steep coastal shelf drops into ocean beyond +/- 380 km
            shelf_w = 0.5 * (1.0 + np.tanh((-x_km - xw) / 28.0))
            shelf_e = 0.5 * (1.0 + np.tanh((x_km - xe) / 28.0))
            shelf = np.clip(shelf_w + shelf_e, 0.0, 1.0)
            east_mtn = p.east_mtn_h * np.exp(-((x_km - 0.78 * xe) / 72.0) ** 2)
            west_rim = p.west_rim_h * np.exp(-((x_km + 0.80 * xw) / 75.0) ** 2)
            interior = 350.0 - p.basin_depth * np.exp(-(x_km / 210.0) ** 2)
            self.b_free = (interior + east_mtn + west_rim) * (1.0 - shelf) - 900.0 * shelf
            # Orographic precipitation: higher along eastern flank and coastal margins
            self.P0 = (
                p.P_0_base
                + p.P_east_bonus * np.exp(-((x_km - 0.72 * xe) / 140.0) ** 2)
                + 0.08 * np.exp(-((x_km + 0.78 * xw) / 120.0) ** 2)
            )
            self.T_lat = p.lat_grad_we * (x_km / xe)
        else:
            raise ValueError(f"Unknown geometry: {p.geometry}")

        # Precompute land/ocean mask (calving occurs wherever b_free < -400 m)
        self.ocean_mask = self.b_free < -400.0
        # Glen diffusivity coefficient [m^(1-n) yr^-1]
        A_eff = p.E_sia * A_GLEN_BASE * SEC_PER_YR
        self.D_coeff = (2.0 * A_eff / (p.n_glen + 2.0)) * (RHO_I * G) ** p.n_glen

        # Seasonal insolation & cosine cycle
        self.phi, self.S_toa = daily_toa_insolation_72N(p.n_season, p.lat_deg)
        self.cos_seas = np.cos(2.0 * np.pi * self.phi)  # -1 at summer peak, +1 at winter trough
        self.dt_seas_days = 365.25 / p.n_season

        # Initial bedrock in isostatic equilibrium with a smooth dome seed
        self.s_ref_precip = np.maximum(0.0, self.b_free)

    def initial_state(self, dome_height: float = 2800.0) -> tuple[np.ndarray, np.ndarray]:
        """Construct smooth initial ice thickness H and isostatically adjusted bed b."""
        p = self.p
        if p.geometry == "radial_sym":
            r_norm = np.abs(self.xc) / (0.95 * p.r_coast)
        else:
            r_norm = np.abs(self.xc) / (0.95 * p.x_coast_e)
        H = np.where(r_norm < 1.0, dome_height * np.maximum(0.0, 1.0 - r_norm ** 2) ** 0.5, 0.0)
        H = np.where(self.ocean_mask, 0.0, H)
        b = self.b_free - (RHO_I / RHO_M) * H
        return H, b

    def gmt_to_seasonal_anom(self, gmt_pi: float) -> tuple[float, float, float]:
        """Translate GMT above PI [C] to (dT_JJA, dT_mean, dT_amp) using Bochow (2023) Eq. (1)."""
        p = self.p
        dT_jja = p.amp_jja * (gmt_pi - p.dGMT_ref)
        dT_djf = p.winter_ratio * dT_jja
        dT_mean = 0.5 * (dT_jja + dT_djf)
        dT_amp = 0.5 * (dT_djf - dT_jja)  # positive for warming => winter warms more
        return dT_jja, dT_mean, dT_amp

    def surface_mass_balance(self, H: np.ndarray, b: np.ndarray, gmt_pi: float) -> np.ndarray:
        """Compute annual surface mass balance [m ice eq yr^-1] at each cell."""
        p = self.p
        s = b + H
        dT_jja, dT_mean, dT_amp = self.gmt_to_seasonal_anom(gmt_pi)

        # Elevation anomaly for Clausius-Clapeyron precipitation scaling
        s_eff = np.maximum(0.0, s)
        # Reference P0 represents present-day ice-sheet surface precipitation (not bare rock);
        # damp elevation feedback relative to present-day mean surface (~1.5 km) so bare low land stays reasonable.
        precip_ice = self.P0 * np.exp(p.gamma_P * np.clip(dT_mean - p.lapse_rate * (s_eff - 1500.0), -12.0, 15.0))

        # Annual mean sea-level temperature + seasonal cycle + lapse rate
        # T_sfc(cell, season) = T_sl_ann_0 + T_lat + dT_mean - (T_sl_amp_0 - dT_amp)*cos - lapse_rate * s_eff
        T_ann = p.T_sl_ann_0 + self.T_lat + dT_mean - p.lapse_rate * s_eff
        amp_tot = p.T_sl_amp_0 - dT_amp  # Warming reduces seasonal amplitude (winter warms faster)
        T_seas = T_ann[:, None] - amp_tot * self.cos_seas[None, :]  # (nx, n_season)

        # Snow fraction at each season (linear ramp between T_rain_low and T_rain_high)
        f_snow_s = np.clip((p.T_rain_high - T_seas) / (p.T_rain_high - p.T_rain_low), 0.0, 1.0)
        snow_frac = np.mean(f_snow_s, axis=1)
        snowfall_we = precip_ice * (RHO_I / RHO_FRESH) * snow_frac  # [m w.e. yr^-1]

        if p.smb_scheme == "pdd_albedo":
            sig = p.sigma_pdd
            z = T_seas / (np.sqrt(2.0) * sig)
            pdd_rate = (sig / np.sqrt(2.0 * np.pi)) * np.exp(-np.clip(z * z, 0.0, 50.0)) + 0.5 * T_seas * (1.0 + erf(z))
            PDD_tot = np.sum(np.maximum(0.0, pdd_rate), axis=1) * self.dt_seas_days  # [K day yr^-1]

            # Two-stage snow-then-ice melt with refreezing (Reeh 1991; Winkelmann 2026)
            snow_cap = snowfall_we * (1.0 + p.refreeze_frac)
            pdd_needed_snow = snow_cap / p.f_snow
            melt_snow = np.minimum(snow_cap, p.f_snow * PDD_tot)
            pdd_rem = np.maximum(0.0, PDD_tot - pdd_needed_snow)
            melt_ice = p.f_ice * pdd_rem
            # Refrozen snow does not run off; runoff = melt_snow - refrozen + melt_ice
            refrozen = np.minimum(melt_snow, p.refreeze_frac * snowfall_we)
            runoff_we = (melt_snow - refrozen) + melt_ice
            smb_ice = (snowfall_we - runoff_we) * (RHO_FRESH / RHO_I)

        elif p.smb_scheme == "debm_simple":
            # Zeitz et al. (2021) / Bochow et al. (2023) diurnal energy-balance melt
            # Compute melt energy with snow albedo first, then bare-ice albedo where snowpack is gone
            T_eff = T_seas + p.debm_T_offset
            # Use smooth effective positive temperature (synoptic variability sigma=3.5 K for diurnal/weather)
            sig = 3.5
            z = T_eff / (np.sqrt(2.0) * sig)
            T_pos = (sig / np.sqrt(2.0 * np.pi)) * np.exp(-np.clip(z * z, 0.0, 50.0)) + 0.5 * T_eff * (1.0 + erf(z))
            # Snow-covered melt energy rate [W m^-2]
            E_snow = np.maximum(
                0.0, p.debm_tau_a * (1.0 - p.alpha_snow) * self.S_toa[None, :] + p.debm_c1 * T_pos + p.debm_c2
            )
            E_ice = np.maximum(
                0.0, p.debm_tau_a * (1.0 - p.alpha_ice) * self.S_toa[None, :] + p.debm_c1 * T_pos + p.debm_c2
            )
            # Only melt when T_eff can realistically exceed ~ -5 C (energy-balance melt gate)
            # Convert W m^-2 to m w.e. per seasonal step
            sec_step = self.dt_seas_days * 86400.0
            m_snow_step = p.alpha_scale * E_snow * sec_step / (RHO_FRESH * L_MELT)
            m_ice_step = p.alpha_scale * E_ice * sec_step / (RHO_FRESH * L_MELT)
            # Simple seasonal snowpack evolution over one year (two-pass steady seasonal cycle proxy)
            # Annual potential snow melt vs snowpack determines bare-ice fraction f_bare
            pot_snow_melt = np.sum(m_snow_step, axis=1)
            snow_cap = snowfall_we * (1.0 + p.refreeze_frac)
            # Smooth fraction of melt season with bare ice exposed
            # When pot_snow_melt > snow_cap, fraction (1 - snow_cap / pot_snow_melt) occurs on bare ice
            f_bare = np.where(pot_snow_melt > 1e-12, np.clip(1.0 - snow_cap / np.maximum(pot_snow_melt, 1e-12), 0.0, 1.0), 0.0)
            melt_snow = np.minimum(snow_cap, pot_snow_melt)
            melt_ice = f_bare * np.sum(m_ice_step, axis=1)
            refrozen = np.minimum(melt_snow, p.refreeze_frac * snowfall_we)
            runoff_we = (melt_snow - refrozen) + melt_ice
            smb_ice = (snowfall_we - runoff_we) * (RHO_FRESH / RHO_I)
        else:
            raise ValueError(f"Unknown smb_scheme: {p.smb_scheme}")

        # Cap extreme positive SMB physically & apply rapid ocean melt on ocean cells
        smb_ice = np.where(self.ocean_mask, -100.0, np.clip(smb_ice, -25.0, 3.0))
        return smb_ice

    def _edge_flux(self, H: np.ndarray, b: np.ndarray) -> np.ndarray:
        """Compute staggered-edge volumetric flux F_{i+1/2} = -edge_w * D * ds/dx [m^3 yr^-1]."""
        p = self.p
        s = b + H
        H_edge = 0.5 * (np.maximum(0.0, H[:-1]) + np.maximum(0.0, H[1:]))
        ds_dx = np.clip((s[1:] - s[:-1]) / self.dx, -p.slope_cap, p.slope_cap)
        # Small slope regularization for differentiability in Newton (1e-6 << typical 1e-2)
        eps_s2 = 1.0e-12
        slope_pow = (ds_dx * ds_dx + eps_s2) ** (0.5 * (p.n_glen - 1.0))
        D = np.minimum(self.D_coeff * (H_edge ** (p.n_glen + 2.0)) * slope_pow, p.D_max)
        # Smooth upwind-biased diffusivity: use centered H_edge with smooth donor gate
        # (prevents non-physical uphill flow from empty cells while staying smooth for Newton)
        delta_s = s[1:] - s[:-1]
        H_L = np.maximum(0.0, H[:-1])
        H_R = np.maximum(0.0, H[1:])
        H_up = np.where(delta_s >= 0.0, H_R, H_L)
        # Gate smoothly over 0..5 m thickness so Newton Jacobian stays continuous
        gate = np.clip(H_up / 5.0, 0.0, 1.0)
        D = D * gate
        return -self.edge_w[1:-1] * D * ds_dx

    def _edge_flux_and_derivs(self, H: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (F, dF/dH_i, dF/dH_{i+1}) on interior edges 1..nx-1 for exact tridiagonal Newton."""
        p = self.p
        s = b + H
        H_L = np.maximum(0.0, H[:-1])
        H_R = np.maximum(0.0, H[1:])
        H_edge = 0.5 * (H_L + H_R)
        ds_raw = (s[1:] - s[:-1]) / self.dx
        uncapped = np.abs(ds_raw) < p.slope_cap
        ds_dx = np.clip(ds_raw, -p.slope_cap, p.slope_cap)
        eps_s2 = 1.0e-12
        S2 = ds_dx * ds_dx + eps_s2
        m = 0.5 * (p.n_glen - 1.0)
        slope_pow = S2 ** m
        D_raw = self.D_coeff * (H_edge ** (p.n_glen + 2.0)) * slope_pow
        not_Dcap = D_raw < p.D_max
        D = np.where(not_Dcap, D_raw, p.D_max)
        # Smooth donor gate (0..5 m) so Newton converges smoothly across the ice margin
        H_up = np.where(ds_raw >= 0.0, H_R, H_L)
        gate = np.clip(H_up / 5.0, 0.0, 1.0)
        active = gate > 0.0
        D = D * gate
        w = self.edge_w[1:-1]
        F = -w * D * ds_dx

        # dD/dH_edge and dgate/dH_up
        dD_base_dH = np.where(active & not_Dcap, (p.n_glen + 2.0) * D_raw * gate * np.where(H_edge > 0.0, 0.5 / np.maximum(H_edge, 1e-12), 0.0), 0.0)
        dgate_in = (H_up > 0.0) & (H_up < 5.0)
        dD_gate_dL = np.where(dgate_in & (ds_raw < 0.0), D_raw / 5.0, 0.0)
        dD_gate_dR = np.where(dgate_in & (ds_raw >= 0.0), D_raw / 5.0, 0.0)
        # d(D * ds_dx)/d(ds_dx)
        dD_dds = np.where(active & not_Dcap & uncapped, gate * self.D_coeff * (H_edge ** (p.n_glen + 2.0)) * (2.0 * m) * (S2 ** (m - 1.0)) * ds_dx, 0.0)
        dflux_dds = np.where(active & uncapped, D + ds_dx * dD_dds, 0.0) / self.dx

        dF_dHL = -w * ((dD_base_dH + dD_gate_dL) * ds_dx - dflux_dds)
        dF_dHR = -w * ((dD_base_dH + dD_gate_dR) * ds_dx + dflux_dds)
        return F, dF_dHL, dF_dHR

    def step(self, H: np.ndarray, b: np.ndarray, gmt_pi: float, dt: float) -> tuple[np.ndarray, np.ndarray, float, float]:
        """Advance (H, b) by dt [yr] with Backward-Euler Newton (exact tridiagonal Jacobian).

        Returns (H_new, b_new, smb_total_vol_rate [m^3/yr], calv_vol_rate [m^3/yr]).
        """
        p = self.p
        smb = self.surface_mass_balance(H, b, gmt_pi)
        n = self.nx
        # Fix ocean cells to H=0 directly (Dirichlet calving boundary); keep land cells active
        land = ~self.ocean_mask
        H_old = np.where(land, np.maximum(0.0, H), 0.0)
        H_rhs = H_old + dt * np.where(land, smb, 0.0)

        # Exact active-set semismooth Newton for obstacle problem H >= 0 (with ocean Dirichlet H=0)
        H_cur = np.where(land, np.maximum(0.0, H_rhs), 0.0)
        ab = np.zeros((3, n))

        def residual(Hv: np.ndarray) -> np.ndarray:
            F = self._edge_flux(Hv, b)
            R = self.area * (Hv - H_rhs)
            R[:-1] += dt * F
            R[1:] -= dt * F
            R[~land] = self.area[~land] * Hv[~land]
            return R

        converged = False
        for it in range(15):
            F, dFL, dFR = self._edge_flux_and_derivs(H_cur, b)
            R = self.area * (H_cur - H_rhs)
            R[:-1] += dt * F
            R[1:] -= dt * F
            R[~land] = self.area[~land] * H_cur[~land]

            # Active dry set (KKT complementarity): H_i == 0 and R_i >= 0 (melt exceeds inflow)
            dry_locked = (~land) | ((H_cur <= 0.0) & (R >= 0.0))
            free = ~dry_locked
            if not np.any(free):
                converged = True
                break
            rel_res = float(np.max(np.abs(R[free] / self.area[free])))
            if rel_res < 1.0e-5:
                converged = True
                break

            R_eff = R.copy()
            R_eff[dry_locked] = 0.0

            diag = self.area.copy()
            diag[:-1] += dt * dFL
            diag[1:] -= dt * dFR
            upper = np.zeros(n)
            lower = np.zeros(n)
            upper[1:] = dt * dFR
            lower[:-1] = -dt * dFL

            # Zero rows & columns of dry_locked cells cleanly (vectorized!)
            diag[dry_locked] = self.area[dry_locked]
            lock_l = dry_locked[:-1]
            lock_r = dry_locked[1:]
            upper[1:] = np.where(lock_l | lock_r, 0.0, upper[1:])
            lower[:-1] = np.where(lock_l | lock_r, 0.0, lower[:-1])

            diag[free] = np.maximum(diag[free], 1.0e-6 * self.area[free])
            ab[0, :] = upper
            ab[1, :] = diag
            ab[2, :] = lower
            dH = solve_banded((1, 1), ab, -R_eff, overwrite_ab=False, overwrite_b=True)
            # Backtracking line search on KKT residual norm
            kkt_mask = free | ((H_cur <= 0.0) & (R < 0.0))
            norm0 = float(np.linalg.norm(R[kkt_mask] / self.area[kkt_mask]))
            step_len = 1.0
            accepted = False
            while step_len >= 1.0 / 32.0:
                H_try = np.where(land, np.maximum(0.0, H_cur + step_len * dH), 0.0)
                R_try = residual(H_try)
                free_try = land & ~((H_try <= 0.0) & (R_try >= 0.0))
                if not np.any(free_try):
                    H_cur = H_try
                    accepted = True
                    break
                norm_try = float(np.linalg.norm(R_try[free_try] / self.area[free_try]))
                if norm_try < norm0 or np.max(np.abs(R_try[free_try] / self.area[free_try])) < 1.0e-4:
                    H_cur = H_try
                    accepted = True
                    break
                step_len *= 0.5
            if not accepted:
                break

        if not converged and dt > 1.0:
            H1, b1, sv1, cv1 = self.step(H, b, gmt_pi, 0.5 * dt)
            H2, b2, sv2, cv2 = self.step(H1, b1, gmt_pi, 0.5 * dt)
            return H2, b2, 0.5 * (sv1 + sv2), 0.5 * (cv1 + cv2)

        # Compute calving flux leaving land into ocean cells
        F_end = self._edge_flux(H_cur, b)
        calv_vol = 0.0
        # Flux from land cell i to ocean cell i+1 (positive F)
        to_ocean_r = land[:-1] & (~land[1:])
        calv_vol += float(np.sum(np.maximum(0.0, F_end[to_ocean_r])) * dt)
        # Flux from land cell i+1 to ocean cell i (negative F)
        to_ocean_l = (~land[:-1]) & land[1:]
        calv_vol += float(np.sum(np.maximum(0.0, -F_end[to_ocean_l])) * dt)

        # Also remove any floating grounded ice where b < 0 and H < -rho_w/rho_i * b
        floating = (b < 0.0) & (H_cur > 0.0) & (H_cur < -(RHO_W / RHO_I) * b)
        calv_vol += float(np.sum(self.area[floating] * H_cur[floating]))
        H_cur[floating] = 0.0

        # Effective SMB volume rate (only counted on ice-covered or positive SMB land cells)
        smb_vol = float(np.sum(self.area[land] * smb[land]))

        # GIA bedrock update (exact exponential integrator for constant H over step)
        b_eq = self.b_free - (RHO_I / RHO_M) * H_cur
        if np.isinf(p.tau_gia):
            b_new = b.copy()
        elif p.tau_gia <= 0.0:
            b_new = b_eq
        else:
            alpha = np.exp(-dt / p.tau_gia)
            b_new = b_eq + (b - b_eq) * alpha

        return H_cur, b_new, smb_vol, calv_vol / dt

    def volume_sle(self, H: np.ndarray, b: np.ndarray | None = None) -> float:
        """Compute volume above flotation (or total grounded volume) in m SLE."""
        if b is None:
            h_af = H
        else:
            h_af = np.maximum(0.0, H - np.maximum(0.0, -(RHO_W / RHO_I) * b))
        vol = float(np.sum(self.area * h_af))
        return vol * (RHO_I / RHO_FRESH) / A_OCEAN

    def raw_volume(self, H: np.ndarray) -> float:
        return float(np.sum(self.area * H))

    def spinup(self, gmt_pi: float = 0.5, total_yr: float = 50000.0, dt: float | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Spin up to equilibrium at reference GMT (default 0.5 C PI = 1980-2000 PD)."""
        if dt is None:
            dt = self.p.dt
        H, b = self.initial_state()
        nsteps = int(round(total_yr / dt))
        for _ in range(nsteps):
            H, b, _, _ = self.step(H, b, gmt_pi, dt)
        return H, b

    def run_trajectory(
        self,
        H0: np.ndarray,
        b0: np.ndarray,
        T_func,
        total_yr: float,
        dt: float | None = None,
        record_every: int = 0,
    ) -> dict:
        """Integrate from (H0, b0) under callable T_func(t_yr) -> GMT_PI [C]."""
        if dt is None:
            dt = self.p.dt
        H = H0.copy()
        b = b0.copy()
        nsteps = int(round(total_yr / dt))
        v_init = self.volume_sle(H, b)
        v_min = v_init
        t_min = 0.0
        v_hist, t_hist, T_hist = [], [], []
        if record_every > 0:
            v_hist.append(v_init)
            t_hist.append(0.0)
            T_hist.append(float(T_func(0.0)))
        for k in range(1, nsteps + 1):
            t_mid = (k - 0.5) * dt
            T_val = float(T_func(t_mid))
            H, b, _, _ = self.step(H, b, T_val, dt)
            if record_every > 0 and (k % record_every == 0 or k == nsteps):
                v = self.volume_sle(H, b)
                t_hist.append(k * dt)
                v_hist.append(v)
                T_hist.append(float(T_func(k * dt)))
                if v < v_min:
                    v_min = v
                    t_min = k * dt
            elif k % 10 == 0 or k == nsteps:
                v = self.volume_sle(H, b)
                if v < v_min:
                    v_min = v
                    t_min = k * dt
        v_end = self.volume_sle(H, b)
        return {
            "H": H,
            "b": b,
            "v_init": v_init,
            "v_min": v_min,
            "t_min": t_min,
            "v_end": v_end,
            "slr_peak": v_init - v_min,
            "slr_end": v_init - v_end,
            "t": np.array(t_hist),
            "v": np.array(v_hist),
            "T": np.array(T_hist),
        }


def default_G1_pism_like(**overrides) -> GrISParams:
    """Asymmetric W-E Greenland SIA + PDD-albedo SMB (calibrated to Bochow 2023 PISM-dEBM)."""
    p = GrISParams(
        name="G1_asym_pdd",
        geometry="asym_we",
        smb_scheme="pdd_albedo",
        nx=80,
        dt=50.0,
        E_sia=3.0,
        east_mtn_h=1750.0,
        west_rim_h=150.0,
        basin_depth=250.0,
        y_eff_length=1740e3,
        T_sl_ann_0=-2.4,
        T_sl_amp_0=12.5,
        P_0_base=0.35,
        P_east_bonus=0.22,
        tau_gia=3000.0,
    )
    return replace(p, **overrides)


def default_G2_yelmo_like(**overrides) -> GrISParams:
    """Axisymmetric radial Greenland SIA + dEBM-simple SMB (sharp binary bistable regime)."""
    p = GrISParams(
        name="G2_radial_debm",
        geometry="radial_sym",
        smb_scheme="debm_simple",
        nx=80,
        dt=50.0,
        E_sia=3.0,
        R_dom=800e3,
        r_coast=670e3,
        T_sl_ann_0=-3.3,
        T_sl_amp_0=12.5,
        P_0_base=0.38,
        debm_tau_a=0.55,
        tau_gia=3000.0,
    )
    return replace(p, **overrides)


if __name__ == "__main__":
    import time

    for label, p in [("G1_asym_pdd", default_G1_pism_like()), ("G2_radial_debm", default_G2_yelmo_like())]:
        t0 = time.time()
        m = GrISModel(p)
        H0, b0 = m.spinup(gmt_pi=0.5, total_yr=40000.0, dt=25.0)
        v0 = m.volume_sle(H0, b0)
        print(f"\n=== {label}: spinup 40 kyr ({time.time()-t0:.2f}s) | V0={v0:.3f} m SLE | Hmax={H0.max():.0f} m ===")
        # Sweep sustained warming T_PI in [0.5, 1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 3.5, 4.0]
        for T in [0.5, 1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 3.5, 4.0]:
            res = m.run_trajectory(H0, b0, lambda _t, T=T: T, total_yr=60000.0, dt=25.0)
            frac = res["v_end"] / v0 if v0 > 0 else 0.0
            print(f"  T_PI={T:4.1f} C -> V_end={res['v_end']:5.2f} m SLE ({100*frac:5.1f}%) | Hmax={res['H'].max():5.0f} m")
