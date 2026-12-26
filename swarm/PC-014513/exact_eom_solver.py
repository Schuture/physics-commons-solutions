"""
Exact-EOM adaptive BVP solver coupled to WallGo's spectral Boltzmann solver
and exact nonlinear relativistic hydrodynamics.

Replaces WallGo's single-scale tanh ansatz:
    phi_i(z) = v_LT,i + 0.5*(v_HT,i - v_LT,i)*(1 + tanh(z/L_i + delta_i))
with the exact continuous scalar-field equation of motion:
    R_i(z) = -d^2 phi_i/dz^2 + dV_eq(phi, T)/dphi_i + dV_out(phi, z)/dphi_i = 0,
on z in [-z_max, +z_max], folded onto s in [0, z_max] (phi_+(s) = phi(+s),
phi_-(s) = phi(-s)) as a 4*nf-dimensional adaptive 4th-order Lobatto BVP
(scipy.integrate.solve_bvp) with one eigenvalue parameter lam:
    -phi_i''(z) + dV_eq/dphi_i + dV_out/dphi_i = lam * phi_i'(z),
    phi_0(0) = 0.5 * (v_LT,0 + v_HT,0),
    phi_i(-z_max) = v_LT,i,  phi_i(+z_max) = v_HT,i.

At the root lam(v_w) = 0 (exactly equivalent to total pressure P_tot(v_w) =
sum_i int dz phi_i' R_i = 0), R_i(z) = 0 pointwise everywhere across both
the 1/m_i wall core and the 1/Gamma_i behind-the-wall tail.

Decoupling the adaptive scalar BVP from WallGo's Boltzmann collocation grid
eliminates the ~10% error in WallGo's coarse M=30 Grid3Scales second
derivative while keeping Boltzmann solves fast and allowing independent
convergence checks in M_boltz, N_boltz, z_max, and bvp_tol.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import scipy.integrate
import scipy.interpolate
import scipy.optimize

from WallGo import Fields, Polynomial
from WallGo.containers import BoltzmannBackground, BoltzmannDeltas, WallParams
from WallGo.equationOfMotion import EOM
from WallGo.results import BoltzmannResults, WallGoResults


def build_physical_diff_matrices(grid) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Conservative flux-form spectral differentiation matrices on Grid3Scales."""
    chi_full, _, _ = grid.getCompactCoordinates(endpoints=True)
    dummy = Polynomial(np.zeros_like(chi_full), grid, "Cardinal", "z", True)
    D_chi = dummy.derivMatrix("Cardinal", "z", endpoints=True)
    J_int, _, _ = grid.getCompactificationDerivatives()
    invJ_full = np.zeros(len(chi_full), dtype=float)
    invJ_full[1:-1] = 1.0 / J_int
    D_z = invJ_full[:, None] * D_chi
    D_z2 = D_z @ D_z
    return D_z, D_z2, J_int


@dataclass
class ExactEOMResult:
    """Result container for exact-EOM coupled solution."""

    success: bool
    solution_type: str
    message: str
    v_w: float
    v_J: float
    v_w_LTE: float
    T_plus: float
    T_minus: float
    v_mid: float
    z: np.ndarray               # WallGo Boltzmann interior grid (M-1,)
    fields: np.ndarray          # (M-1, nf)
    dphidz: np.ndarray          # (M-1, nf)
    d2phidz2: np.ndarray        # (M-1, nf)
    vev_LT: np.ndarray          # (nf,)
    vev_HT: np.ndarray          # (nf,)
    T_prof: np.ndarray          # (M-1,)
    v_prof: np.ndarray          # (M-1,)
    dVdPhi: np.ndarray          # (M-1, nf)
    dVout: np.ndarray           # (M-1, nf)
    R: np.ndarray               # (M-1, nf)
    lam: float
    R_rms: np.ndarray           # (nf,) normalized continuous RMS residual on dense grid
    R_rms_boltz: np.ndarray     # (nf,) normalized residual on WallGo grid
    pressure_balance: float     # |int sum_i phi_i' R_i dz| / int |sum_i phi_i' (dVeq+dVout)|
    em_violation: tuple[float, float]
    lin_crit1: float = 0.0
    lin_crit2: float = 0.0
    max_df_over_feq: float = 0.0
    max_df_over_feq_bulk: float = 0.0
    neg_f_frac: float = 0.0
    trunc_err: float = 0.0
    L_grad_T: float = 0.0
    L_loc_min_T: float = 0.0
    eps_wkb_bare: float = 0.0
    eps_wkb_th: float = 0.0
    eps_wkb2_th: float = 0.0
    tail_frac: float = 0.0
    z_max_used: float = 0.0
    n_bvp_nodes: int = 0
    bvp_max_res: float = 0.0
    Delta00: Optional[np.ndarray] = None
    wall_params_ref: Optional[WallParams] = None
    z_dense: Optional[np.ndarray] = None
    phi_dense: Optional[np.ndarray] = None
    dphi_dense: Optional[np.ndarray] = None
    d2phi_dense: Optional[np.ndarray] = None
    extras: dict = field(default_factory=dict)


def compute_dVout(eom: EOM, fields: np.ndarray, Delta00: Optional[np.ndarray]) -> np.ndarray:
    """dV_out / dphi_i = 0.5 * sum_a g_a * (dm_a^2/dphi_i) * Delta00_a(z)."""
    if not eom.includeOffEq or Delta00 is None:
        return np.zeros_like(fields, dtype=float)
    fobj = Fields.castFromNumpy(fields)
    out = np.zeros_like(fields, dtype=float)
    for ip, particle in enumerate(eom.particles):
        dmsq = np.asarray(particle.msqDerivative(fobj), dtype=float)
        if dmsq.ndim == 1:
            dmsq = dmsq[:, None]
        out += 0.5 * particle.totalDOFs * dmsq * Delta00[ip, :, None]
    return out


def compute_wkb_metrics(
    z: np.ndarray,
    fields: np.ndarray,
    dphidz: np.ndarray,
    d2phidz2: np.ndarray,
    vev_LT: np.ndarray,
    vev_HT: np.ndarray,
    T_n: float,
    yt: float,
    gs: float,
) -> dict[str, float]:
    """Global and local WKB validity diagnostics for the top quark."""
    h = fields[:, 0]
    dh = dphidz[:, 0]
    d2h = d2phidz2[:, 0]
    dv = abs(float(vev_LT[0] - vev_HT[0]))
    max_dh = float(np.max(np.abs(dh)))
    L_grad = dv / (2.0 * max_dh) if max_dh > 0 else np.inf
    L_grad_T = L_grad * T_n

    mt = np.abs(yt * h / np.sqrt(2.0))
    dmt = np.abs(yt * dh / np.sqrt(2.0))
    d2mt = np.abs(yt * d2h / np.sqrt(2.0))
    mt_th = gs * T_n / np.sqrt(3.0)
    mt_eff = np.sqrt(mt**2 + mt_th**2)

    eps_wkb_th = float(np.max(dmt / (T_n * mt_eff)))
    mask = mt > 0.1 * yt * dv / np.sqrt(2.0)
    eps_wkb_bare = float(np.max(dmt[mask] / (T_n * mt[mask]))) if np.any(mask) else np.inf
    eps_wkb2_th = float(np.max(d2mt / (T_n**2 * mt_eff)))

    # Local steepest inverse width inside the wall core (10%-90% of VEV step)
    h_mid = 0.5 * (vev_LT[0] + vev_HT[0])
    core = np.abs(h - h_mid) < 0.4 * dv
    if np.any(core) and max_dh > 0:
        denom = 2.0 * np.abs((h[core] - vev_HT[0]) * (vev_LT[0] - h[core])) / max(dv, 1e-30)
        valid = denom > 0.05 * dv
        if np.any(valid):
            inv_L_loc = np.abs(dh[core][valid]) / denom[valid]
            L_loc_min_T = float(T_n / np.max(inv_L_loc))
        else:
            L_loc_min_T = L_grad_T
    else:
        L_loc_min_T = L_grad_T

    # Behind-the-wall tail amplitude relative to VEV step (for z < z_mid - 2 L_grad)
    idx_mid = int(np.argmin(np.abs(h - h_mid)))
    z_mid = float(z[idx_mid])
    tail_mask = z < (z_mid - 2.0 * L_grad)
    tail_frac = float(np.max(np.abs(h[tail_mask] - vev_LT[0])) / dv) if (np.any(tail_mask) and dv > 0) else 0.0

    return {
        "L_grad_T": L_grad_T,
        "L_loc_min_T": L_loc_min_T,
        "eps_wkb_th": eps_wkb_th,
        "eps_wkb_bare": eps_wkb_bare,
        "eps_wkb2_th": eps_wkb2_th,
        "tail_frac": tail_frac,
    }


def compute_df_diagnostics(eom: EOM, boltzmannResults: BoltzmannResults, bg: BoltzmannBackground) -> dict[str, float]:
    """Compute max |deltaF / f_eq| in bulk (E_pl/T < 3) and tail (E_pl/T < 8), plus f_eq + deltaF < 0 fraction."""
    if not eom.includeOffEq:
        return {"max_df_feq_8": 0.0, "max_df_feq_3": 0.0, "neg_f_frac": 0.0}
    deltaF = boltzmannResults.deltaF
    df_poly = Polynomial(
        deltaF,
        eom.grid,
        ("Array", eom.boltzmannSolver.basisM, eom.boltzmannSolver.basisN, eom.boltzmannSolver.basisN),
        ("Array", "z", "pz", "pp"),
        False,
    )
    df_poly.changeBasis(("Array", "Cardinal", "Cardinal", "Cardinal"))
    df_vals = df_poly.coefficients

    pz = eom.grid.pzValues[None, None, :, None]
    pp = eom.grid.ppValues[None, None, None, :]
    T = bg.temperatureProfile[None, 1:-1, None, None]
    v = bg.velocityProfile[None, 1:-1, None, None]
    gamma_pl = 1.0 / np.sqrt(1.0 - v**2)
    f_field = bg.fieldProfiles.takeSlice(1, -1, axis=bg.fieldProfiles.overFieldPoints)
    msq = np.array([p.msqVacuum(f_field) for p in eom.particles])[:, :, None, None]
    E = np.sqrt(msq + pz**2 + pp**2)
    E_pl = gamma_pl * (E - v * pz)
    p_mag = np.sqrt(pz**2 + pp**2)
    max_8 = 0.0
    max_3 = 0.0
    neg_cnt = 0
    tot_cnt = 0
    for ip, p in enumerate(eom.particles):
        stat = -1 if p.statistics == "Fermion" else 1
        x_ip = E_pl[ip] / T[0]
        feq = 1.0 / (np.exp(np.minimum(x_ip, 50.0)) - stat)
        m8 = (x_ip < 8.0) & (p_mag[0] < 8.0 * T[0])
        m3 = (x_ip < 3.0) & (p_mag[0] < 3.0 * T[0])
        if np.any(m8):
            max_8 = max(max_8, float(np.max(np.abs(df_vals[ip][m8]) / np.maximum(feq[m8], 1e-12))))
            neg_cnt += int(np.sum((feq[m8] + df_vals[ip][m8]) < 0.0))
            tot_cnt += int(np.sum(m8))
        if np.any(m3):
            max_3 = max(max_3, float(np.max(np.abs(df_vals[ip][m3]) / np.maximum(feq[m3], 1e-12))))
    return {
        "max_df_feq_8": max_8,
        "max_df_feq_3": max_3,
        "neg_f_frac": float(neg_cnt / max(tot_cnt, 1)),
    }


def compute_max_df_over_feq(eom: EOM, boltzmannResults: BoltzmannResults, bg: BoltzmannBackground) -> float:
    return compute_df_diagnostics(eom, boltzmannResults, bg)["max_df_feq_8"]


def _trapz(y, x, axis=0):
    if hasattr(np, "trapezoid"):
        return np.trapezoid(y, x, axis=axis)
    return np.trapz(y, x, axis=axis)


def _eval_R_rms_trapz(z: np.ndarray, R: np.ndarray, d2phi: np.ndarray, dVdPhi: np.ndarray, dVout: np.ndarray) -> np.ndarray:
    num = _trapz(R**2, z, axis=0)
    den = _trapz(d2phi**2 + dVdPhi**2 + dVout**2, z, axis=0)
    return np.sqrt(np.maximum(num, 0.0) / np.maximum(den, 1e-300))


def _eval_pb_trapz(z: np.ndarray, dphi: np.ndarray, R: np.ndarray, dVdPhi: np.ndarray, dVout: np.ndarray) -> float:
    num = _trapz(np.sum(dphi * R, axis=1), z)
    den = _trapz(np.abs(np.sum(dphi * (dVdPhi + dVout), axis=1)), z)
    return float(abs(num) / max(abs(den), 1e-300))


def eval_tanh_diagnostics(
    eom: EOM,
    tanh_res: WallGoResults,
    yt: float,
    gs: float,
    z_max_over_L: float = 20.0,
    n_pts: int = 801,
) -> dict[str, float]:
    """Evaluate continuous R_RMS and WKB metrics on WallGo's converged tanh profile."""
    T_n = float(eom.thermo.Tnucl)
    widths = np.asarray(tanh_res.wallWidths, dtype=float)
    offsets = np.asarray(tanh_res.wallOffsets, dtype=float)
    wp = WallParams(widths=widths, offsets=offsets)
    L_max = float(np.max(widths))
    z_max = z_max_over_L * L_max
    z_u = np.linspace(-z_max, z_max, n_pts)
    z_b = eom.grid.xiValues

    vev_LT = np.asarray(tanh_res.fieldProfiles.getFieldPoint(0), dtype=float).reshape(-1)
    vev_HT = np.asarray(tanh_res.fieldProfiles.getFieldPoint(-1), dtype=float).reshape(-1)
    nf = len(vev_LT)

    arg = z_u[:, None] / widths[None, :] + offsets[None, :]
    arg_clip = np.clip(arg, -35.0, 35.0)
    phi_u = vev_LT[None, :] + 0.5 * (vev_HT - vev_LT)[None, :] * (1.0 + np.tanh(arg_clip))
    dphi_u = 0.5 * (vev_HT - vev_LT)[None, :] / (widths[None, :] * np.cosh(arg_clip)**2)
    d2phi_u = -(vev_HT - vev_LT)[None, :] * np.tanh(arg_clip) / (widths[None, :]**2 * np.cosh(arg_clip)**2)

    T_b = np.asarray(tanh_res.temperatureProfile[1:-1], dtype=float)
    T_spl = scipy.interpolate.PchipInterpolator(z_b, T_b, extrapolate=True)
    T_u = T_spl(z_u)
    T_u[z_u <= z_b[0]] = float(tanh_res.temperatureMinus)
    T_u[z_u >= z_b[-1]] = float(tanh_res.temperaturePlus)

    if eom.includeOffEq and tanh_res.Deltas is not None:
        D_b = np.asarray(tanh_res.Deltas.Delta00.coefficients, dtype=float)
        D_u = np.zeros((D_b.shape[0], n_pts))
        for ip in range(D_b.shape[0]):
            dspl = scipy.interpolate.PchipInterpolator(z_b, D_b[ip], extrapolate=True)
            vals = dspl(z_u)
            vals[(z_u <= z_b[0]) | (z_u >= z_b[-1])] = 0.0
            D_u[ip] = vals
    else:
        D_u = None

    dVdPhi = np.asarray(eom.thermo.effectivePotential.derivField(Fields.castFromNumpy(phi_u), T_u), dtype=float)
    if dVdPhi.ndim == 1:
        dVdPhi = dVdPhi[:, None]
    dVout = compute_dVout(eom, phi_u, D_u)
    R = -d2phi_u + dVdPhi + dVout
    rms = _eval_R_rms_trapz(z_u, R, d2phi_u, dVdPhi, dVout)
    pb = _eval_pb_trapz(z_u, dphi_u, R, dVdPhi, dVout)
    wkb = compute_wkb_metrics(z_u, phi_u, dphi_u, d2phi_u, vev_LT, vev_HT, T_n, yt, gs)

    # Also compute max |df/feq| on tanh solution
    bg_tanh = BoltzmannBackground(
        0.5 * (float(tanh_res.velocityProfile[0]) + float(tanh_res.velocityProfile[-1])),
        np.asarray(tanh_res.velocityProfile, dtype=float),
        tanh_res.fieldProfiles,
        np.asarray(tanh_res.temperatureProfile, dtype=float),
    )
    bres_tanh = BoltzmannResults(
        deltaF=tanh_res.deltaF,
        Deltas=tanh_res.Deltas,
        truncationError=tanh_res.truncationError,
        truncatedTail=(False, False, False),
        spectralPeaks=(0, 0, 0),
    )
    max_df = compute_max_df_over_feq(eom, bres_tanh, bg_tanh) if eom.includeOffEq else 0.0

    return {
        "R_rms_tanh_0": float(rms[0]),
        "R_rms_tanh_max": float(np.max(rms)),
        "R_rms_wallgo_sqrt": float(np.sqrt(tanh_res.eomResidual[0])) if tanh_res.eomResidual is not None else np.nan,
        "pb_tanh": pb,
        "L_h_T_tanh": float(widths[0] * T_n),
        "L_grad_T_tanh": wkb["L_grad_T"],
        "eps_wkb_th_tanh": wkb["eps_wkb_th"],
        "eps_wkb_bare_tanh": wkb["eps_wkb_bare"],
        "max_df_over_feq_tanh": max_df,
    }


class ExactEOMSolver:
    """
    Adaptive folded-domain solve_bvp exact-EOM solver coupled iteratively to
    WallGo's spectral Boltzmann solver and exact relativistic hydrodynamics.
    """

    def __init__(
        self,
        eom: EOM,
        yt: float,
        gs: float,
        bvp_tol: float = 1e-6,
        z_max_factor: float = 20.0,
        outer_tol: float = 1e-4,
        outer_max_iter: int = 35,
        vw_tol: float = 5e-4,
        relaxation: float = 0.65,
        include_off_eq: bool = True,
        max_nodes: int = 4000,
    ):
        self.eom = eom
        self.yt = float(yt)
        self.gs = float(gs)
        self.bvp_tol = float(bvp_tol)
        self.z_max_factor = float(z_max_factor)
        self.outer_tol = float(outer_tol)
        self.outer_max_iter = int(outer_max_iter)
        self.vw_tol = float(vw_tol)
        self.relaxation = float(relaxation)
        self.eom.includeOffEq = include_off_eq
        self.include_off_eq = include_off_eq
        self.max_nodes = int(max_nodes)
        self.nf = eom.nbrFields
        self.T_n = float(eom.thermo.Tnucl)

    def _get_vevs(self, T_minus: float, T_plus: float) -> tuple[np.ndarray, np.ndarray]:
        Tmin_eval = float(
            np.clip(
                T_minus,
                self.eom.thermo.freeEnergyLow.interpolationRangeMin(),
                self.eom.thermo.freeEnergyLow.interpolationRangeMax(),
            )
        )
        Tmax_eval = float(
            np.clip(
                T_plus,
                self.eom.thermo.freeEnergyHigh.interpolationRangeMin(),
                self.eom.thermo.freeEnergyHigh.interpolationRangeMax(),
            )
        )
        vev_LT = np.asarray(self.eom.thermo.freeEnergyLow(Tmin_eval).fieldsAtMinimum, dtype=float).reshape(-1)
        vev_HT = np.asarray(self.eom.thermo.freeEnergyHigh(Tmax_eval).fieldsAtMinimum, dtype=float).reshape(-1)
        return vev_LT, vev_HT

    def _make_interpolators(
        self,
        z_boltz: np.ndarray,
        T_prof: np.ndarray,
        T_minus: float,
        T_plus: float,
        Delta00: Optional[np.ndarray],
        z_max: float,
    ):
        """
        Shape-preserving PCHIP interpolators for T(z) and Delta00(z) so the adaptive
        BVP never suffers spline overshoot in steep regions or tails.
        """
        # Pad with exact asymptotic endpoints beyond z_boltz
        z_pad = np.concatenate(([-max(z_max, abs(z_boltz[0]) * 1.1) - 1e-6], z_boltz, [max(z_max, abs(z_boltz[-1]) * 1.1) + 1e-6]))
        T_pad = np.concatenate(([T_minus], T_prof, [T_plus]))
        T_interp = scipy.interpolate.PchipInterpolator(z_pad, T_pad, extrapolate=True)

        if self.include_off_eq and Delta00 is not None:
            D_interps = []
            for ip in range(Delta00.shape[0]):
                D_pad = np.concatenate(([0.0], Delta00[ip], [0.0]))
                D_interps.append(scipy.interpolate.PchipInterpolator(z_pad, D_pad, extrapolate=True))
        else:
            D_interps = None

        z_lo, z_hi = float(z_pad[0]), float(z_pad[-1])

        def eval_T(z_arr: np.ndarray) -> np.ndarray:
            return np.where(z_arr <= z_lo, T_minus, np.where(z_arr >= z_hi, T_plus, T_interp(z_arr)))

        def eval_D(z_arr: np.ndarray) -> Optional[np.ndarray]:
            if D_interps is None:
                return None
            out = np.zeros((len(D_interps), len(z_arr)), dtype=float)
            inside = (z_arr > z_lo) & (z_arr < z_hi)
            if np.any(inside):
                zi = z_arr[inside]
                for ip, f in enumerate(D_interps):
                    out[ip, inside] = f(zi)
            return out

        return eval_T, eval_D

    def _solve_folded_bvp(
        self,
        z_max: float,
        L_ref: float,
        vev_LT: np.ndarray,
        vev_HT: np.ndarray,
        eval_T,
        eval_D,
        lam_init: float = 0.0,
        prev_sol=None,
        wp_init: Optional[WallParams] = None,
    ):
        """
        Solve on s in [0, z_max]:
            phi_+(s) = phi(+s), u_+(s) = phi'(+s)
            phi_-(s) = phi(-s), u_-(s) = -phi'(-s)
        with eigenvalue p = [lam] enforcing phi_0(0) = 0.5*(v_LT,0 + v_HT,0).
        """
        nf = self.nf
        veff = self.eom.thermo.effectivePotential
        eom = self.eom
        h_pin = 0.5 * (vev_LT[0] + vev_HT[0])
        scale_v = max(float(np.max(np.abs(vev_LT - vev_HT))), 1.0)
        scale_lam = max(float(self.T_n), 1.0)

        def ode(s: np.ndarray, y: np.ndarray, p: np.ndarray) -> np.ndarray:
            lam = p[0] * scale_lam
            phi_p = y[0:nf].T              # (m, nf)
            u_p = y[nf:2*nf].T
            phi_m = y[2*nf:3*nf].T
            u_m = y[3*nf:4*nf].T

            T_p = eval_T(+s)
            T_m = eval_T(-s)
            D_p = eval_D(+s)
            D_m = eval_D(-s)

            dV_p = np.asarray(veff.derivField(Fields.castFromNumpy(phi_p), T_p), dtype=float)
            dV_m = np.asarray(veff.derivField(Fields.castFromNumpy(phi_m), T_m), dtype=float)
            if dV_p.ndim == 1:
                dV_p = dV_p[:, None]
                dV_m = dV_m[:, None]

            dVo_p = compute_dVout(eom, phi_p, D_p)
            dVo_m = compute_dVout(eom, phi_m, D_m)

            # +s: phi'' = dV_eq + dV_out - lam * phi'
            du_p = dV_p + dVo_p - lam * u_p
            # -s: d/dz = -d/ds => d^2phi/ds^2 = dV_eq + dV_out + lam * u_m
            du_m = dV_m + dVo_m + lam * u_m

            return np.vstack([u_p.T, du_p.T, u_m.T, du_m.T])

        def bc(ya: np.ndarray, yb: np.ndarray, p: np.ndarray) -> np.ndarray:
            return np.concatenate([
                (ya[0:nf] - ya[2*nf:3*nf]) / scale_v,
                (ya[nf:2*nf] + ya[3*nf:4*nf]) * (L_ref / scale_v),
                (yb[0:nf] - vev_HT) / scale_v,
                (yb[2*nf:3*nf] - vev_LT) / scale_v,
                np.array([(ya[0] - h_pin) / scale_v]),
            ])

        # Clustered initial mesh: dense inside [0, 4 L_ref], geometric out to z_max
        s_core = np.linspace(0.0, min(4.0 * L_ref, 0.5 * z_max), 80)
        if z_max > 4.0 * L_ref:
            s_tail = np.geomspace(4.0 * L_ref, z_max, 60)[1:]
            s_init = np.concatenate((s_core, s_tail))
        else:
            s_init = np.linspace(0.0, z_max, 100)

        if prev_sol is not None:
            s_mesh = np.unique(np.clip(prev_sol.x, 0.0, z_max))
            # Cap warm-start mesh size to avoid unbounded growth across brentq steps
            if len(s_mesh) > 220:
                idx = np.unique(np.linspace(0, len(s_mesh) - 1, 220, dtype=int))
                s_mesh = s_mesh[idx]
            if s_mesh[-1] < z_max:
                s_mesh = np.append(s_mesh, z_max)
            if s_mesh[0] > 0.0:
                s_mesh = np.insert(s_mesh, 0, 0.0)
            y_init = prev_sol.sol(s_mesh)
        else:
            widths = wp_init.widths if wp_init is not None else L_ref * np.ones(nf)
            offsets = wp_init.offsets if wp_init is not None else np.zeros(nf)
            s_mesh = s_init
            arg_p = np.clip(+s_mesh[:, None] / widths[None, :] + offsets[None, :], -35.0, 35.0)
            arg_m = np.clip(-s_mesh[:, None] / widths[None, :] + offsets[None, :], -35.0, 35.0)
            phi_p0 = vev_LT[None, :] + 0.5 * (vev_HT - vev_LT)[None, :] * (1.0 + np.tanh(arg_p))
            u_p0 = 0.5 * (vev_HT - vev_LT)[None, :] / (widths[None, :] * np.cosh(arg_p)**2)
            phi_m0 = vev_LT[None, :] + 0.5 * (vev_HT - vev_LT)[None, :] * (1.0 + np.tanh(arg_m))
            u_m0 = -0.5 * (vev_HT - vev_LT)[None, :] / (widths[None, :] * np.cosh(arg_m)**2)
            y_init = np.vstack([phi_p0.T, u_p0.T, phi_m0.T, u_m0.T])

        sol = scipy.integrate.solve_bvp(
            ode, bc, s_mesh, y_init, p=[lam_init / scale_lam],
            tol=self.bvp_tol, max_nodes=self.max_nodes,
        )
        lam = float(sol.p[0] * scale_lam)
        return sol, lam

    def _eval_folded_on_z(self, sol, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Evaluate (phi(z), dphi/dz(z)) at arbitrary signed array z from folded sol."""
        nf = self.nf
        s_max = float(sol.x[-1])
        phi = np.empty((len(z), nf), dtype=float)
        dphi = np.empty((len(z), nf), dtype=float)

        pos = z >= 0
        if np.any(pos):
            yp = sol.sol(np.clip(z[pos], 0.0, s_max))
            phi[pos] = yp[0:nf].T
            dphi[pos] = yp[nf:2*nf].T
        neg = ~pos
        if np.any(neg):
            ym = sol.sol(np.clip(-z[neg], 0.0, s_max))
            phi[neg] = ym[2*nf:3*nf].T
            dphi[neg] = -ym[3*nf:4*nf].T
        return phi, dphi

    def _eval_folded_d2phi_on_z(self, sol, z: np.ndarray, eval_T, eval_D, lam: float) -> np.ndarray:
        """Exact d^2phi/dz^2 from the ODE itself (and verify numerically in independent check)."""
        phi, dphi = self._eval_folded_on_z(sol, z)
        T = eval_T(z)
        D = eval_D(z)
        dV = np.asarray(self.eom.thermo.effectivePotential.derivField(Fields.castFromNumpy(phi), T), dtype=float)
        if dV.ndim == 1:
            dV = dV[:, None]
        dVo = compute_dVout(self.eom, phi, D)
        return dV + dVo - lam * dphi

    def solve_at_vw(
        self,
        v_w: float,
        tanh_res: Optional[WallGoResults] = None,
        prev_sol=None,
        boltz_guess: Optional[BoltzmannResults] = None,
        lam_guess: float = 0.0,
    ) -> ExactEOMResult:
        """Fixed-point coupled solve at fixed v_w."""
        eom = self.eom
        c1, c2, T_plus, T_minus, v_mid = eom.hydrodynamics.findHydroBoundaries(v_w)
        vev_LT, vev_HT = self._get_vevs(T_minus, T_plus)

        if tanh_res is not None and tanh_res.wallWidths is not None:
            wp = WallParams(widths=tanh_res.wallWidths.copy(), offsets=tanh_res.wallOffsets.copy())
        else:
            wp = WallParams(widths=(5.0 / self.T_n) * np.ones(self.nf), offsets=np.zeros(self.nf))

        eom._updateGrid(wp, v_mid)
        grid = eom.grid
        z_b = grid.xiValues
        M_int = grid.M - 1
        L_ref = float(np.max(wp.widths))
        # Ensure BVP domain covers at least z_max_factor * L_ref AND the Boltzmann domain
        z_max = max(self.z_max_factor * L_ref, 1.05 * float(np.max(np.abs(z_b))))

        if boltz_guess is not None and boltz_guess.Deltas.Delta00.coefficients.shape[1] == M_int:
            boltz_res = copy.deepcopy(boltz_guess)
        else:
            zeroPoly = Polynomial(
                np.zeros((len(eom.particles), M_int)),
                grid,
                direction=("Array", "z"),
                basis=("Array", "Cardinal"),
            )
            boltz_res = BoltzmannResults(
                deltaF=np.zeros((len(eom.particles), M_int, grid.N - 1, grid.N - 1)),
                Deltas=BoltzmannDeltas(Delta00=zeroPoly, Delta02=zeroPoly, Delta20=zeroPoly, Delta11=zeroPoly),
                truncationError=0.0,
                truncatedTail=(False, False, False),
                spectralPeaks=(0, 0, 0),
            )

        # Initial profile on Boltzmann grid
        if prev_sol is not None:
            phi_b, dphi_b = self._eval_folded_on_z(prev_sol, z_b)
        else:
            f_t, df_t = eom.wallProfile(z_b, Fields.castFromNumpy(vev_LT), Fields.castFromNumpy(vev_HT), wp)
            phi_b = np.asarray(f_t, dtype=float).reshape(M_int, self.nf)
            dphi_b = np.asarray(df_t, dtype=float).reshape(M_int, self.nf)

        lam = lam_guess
        dv_scale = max(float(np.max(np.abs(vev_LT - vev_HT))), 1.0)
        sol_bvp = prev_sol
        converged = False
        T_prof = np.full(M_int, 0.5 * (T_plus + T_minus))
        v_prof = np.full(M_int, v_mid)
        dphi_rel = np.inf
        dlam_rel = np.inf

        for it in range(self.outer_max_iter):
            T_prof, v_prof = eom.findPlasmaProfile(
                c1, c2, v_mid,
                Fields.castFromNumpy(phi_b),
                Fields.castFromNumpy(dphi_b),
                boltz_res.Deltas,
                T_plus, T_minus,
            )

            phi_full = np.empty((M_int + 2, self.nf), dtype=float)
            phi_full[0] = vev_LT
            phi_full[1:-1] = phi_b
            phi_full[-1] = vev_HT
            T_full = np.concatenate(([T_minus], T_prof, [T_plus]))
            v_full = np.concatenate(([v_prof[0]], v_prof, [v_prof[-1]]))
            bg = BoltzmannBackground(v_mid, v_full, Fields.castFromNumpy(phi_full), T_full)

            if self.include_off_eq:
                eom.boltzmannSolver.setBackground(bg)
                boltz_new = eom.boltzmannSolver.getDeltas()
                alpha_b = 1.0 if (it == 0 and boltz_guess is None) else self.relaxation
                boltz_res = alpha_b * boltz_new + (1.0 - alpha_b) * boltz_res
                Delta00 = boltz_res.Deltas.Delta00.coefficients
            else:
                Delta00 = None

            eval_T, eval_D = self._make_interpolators(z_b, T_prof, T_minus, T_plus, Delta00, z_max)

            sol_new, lam_new = self._solve_folded_bvp(
                z_max, L_ref, vev_LT, vev_HT, eval_T, eval_D,
                lam_init=lam, prev_sol=sol_bvp, wp_init=wp,
            )
            if not sol_new.success:
                # Retry once from fresh tanh guess
                sol_new, lam_new = self._solve_folded_bvp(
                    z_max, L_ref, vev_LT, vev_HT, eval_T, eval_D,
                    lam_init=lam, prev_sol=None, wp_init=wp,
                )

            phi_new, dphi_new = self._eval_folded_on_z(sol_new, z_b)
            dphi_rel = float(np.max(np.abs(phi_new - phi_b)) / dv_scale)
            dlam_rel = float(abs(lam_new - lam) / max(abs(lam_new), self.T_n, 1.0))

            alpha_p = 1.0 if (not self.include_off_eq or (it == 0 and prev_sol is None)) else self.relaxation
            phi_b = alpha_p * phi_new + (1.0 - alpha_p) * phi_b
            dphi_b = alpha_p * dphi_new + (1.0 - alpha_p) * dphi_b
            lam = alpha_p * lam_new + (1.0 - alpha_p) * lam
            sol_bvp = sol_new

            if sol_new.success and dphi_rel < self.outer_tol and dlam_rel < self.outer_tol:
                converged = True
                break

        # Final evaluation on both dense uniform grid and WallGo grid
        Delta00 = boltz_res.Deltas.Delta00.coefficients if self.include_off_eq else None
        eval_T, eval_D = self._make_interpolators(z_b, T_prof, T_minus, T_plus, Delta00, z_max)

        # Build dense grid (core + tail) using solution's own adaptive nodes merged with uniform core
        s_nodes = sol_bvp.x
        z_dense = np.unique(np.concatenate((-s_nodes[::-1], s_nodes)))
        phi_d, dphi_d = self._eval_folded_on_z(sol_bvp, z_dense)
        # True numerical 2nd derivative via smooth cubic spline of exact u = dphi/dz
        d2phi_d = np.empty_like(phi_d)
        for j in range(self.nf):
            u_spl = scipy.interpolate.CubicSpline(z_dense, dphi_d[:, j])
            d2phi_d[:, j] = u_spl(z_dense, 1)

        T_d = eval_T(z_dense)
        D_d = eval_D(z_dense)
        dVdPhi_d = np.asarray(eom.thermo.effectivePotential.derivField(Fields.castFromNumpy(phi_d), T_d), dtype=float)
        if dVdPhi_d.ndim == 1:
            dVdPhi_d = dVdPhi_d[:, None]
        dVout_d = compute_dVout(eom, phi_d, D_d)
        R_d = -d2phi_d + dVdPhi_d + dVout_d
        R_rms = _eval_R_rms_trapz(z_dense, R_d, d2phi_d, dVdPhi_d, dVout_d)
        pb = _eval_pb_trapz(z_dense, dphi_d, R_d, dVdPhi_d, dVout_d)

        # Also evaluate on WallGo's Boltzmann grid z_b
        phi_final_b, dphi_final_b = self._eval_folded_on_z(sol_bvp, z_b)
        d2phi_final_b = np.empty_like(phi_final_b)
        for j in range(self.nf):
            u_spl = scipy.interpolate.CubicSpline(z_dense, dphi_d[:, j])
            d2phi_final_b[:, j] = u_spl(z_b, 1)
        dVdPhi_b = np.asarray(eom.thermo.effectivePotential.derivField(Fields.castFromNumpy(phi_final_b), T_prof), dtype=float)
        if dVdPhi_b.ndim == 1:
            dVdPhi_b = dVdPhi_b[:, None]
        dVout_b = compute_dVout(eom, phi_final_b, Delta00)
        R_b = -d2phi_final_b + dVdPhi_b + dVout_b
        R_rms_b = _eval_R_rms_trapz(z_b, R_b, d2phi_final_b, dVdPhi_b, dVout_b)

        em_viol = eom.violationOfEMConservation(
            c1, c2, v_mid,
            Fields.castFromNumpy(phi_final_b),
            Fields.castFromNumpy(dphi_final_b),
            boltz_res.Deltas,
            T_prof, v_prof,
            L_ref,
        )

        # WKB metrics on dense continuous profile (uniform core for clean derivatives)
        wkb = compute_wkb_metrics(z_dense, phi_d, dphi_d, d2phi_d, vev_LT, vev_HT, self.T_n, self.yt, self.gs)

        bvp_max_res = float(np.max(sol_bvp.rms_residuals)) if hasattr(sol_bvp, "rms_residuals") else np.nan

        return ExactEOMResult(
            success=bool(converged and sol_bvp.success and eom.successTemperatureProfile),
            solution_type="AT_VW",
            message=f"conv={converged} bvp={sol_bvp.success} it={it+1} dphi={dphi_rel:.2e} dlam={dlam_rel:.2e} nodes={len(sol_bvp.x)}",
            v_w=float(v_w),
            v_J=float(eom.hydrodynamics.vJ),
            v_w_LTE=float(eom.wallVelocityLTE),
            T_plus=float(T_plus),
            T_minus=float(T_minus),
            v_mid=float(v_mid),
            z=z_b.copy(),
            fields=phi_final_b,
            dphidz=dphi_final_b,
            d2phidz2=d2phi_final_b,
            vev_LT=vev_LT,
            vev_HT=vev_HT,
            T_prof=T_prof.copy(),
            v_prof=v_prof.copy(),
            dVdPhi=dVdPhi_b,
            dVout=dVout_b,
            R=R_b,
            lam=float(lam),
            R_rms=R_rms,
            R_rms_boltz=R_rms_b,
            pressure_balance=pb,
            em_violation=(float(em_viol[0]), float(em_viol[1])),
            trunc_err=float(boltz_res.truncationError),
            L_grad_T=wkb["L_grad_T"],
            L_loc_min_T=wkb["L_loc_min_T"],
            eps_wkb_bare=wkb["eps_wkb_bare"],
            eps_wkb_th=wkb["eps_wkb_th"],
            eps_wkb2_th=wkb["eps_wkb2_th"],
            tail_frac=wkb["tail_frac"],
            z_max_used=z_max,
            n_bvp_nodes=int(len(sol_bvp.x)),
            bvp_max_res=bvp_max_res,
            Delta00=Delta00.copy() if Delta00 is not None else None,
            wall_params_ref=wp,
            z_dense=z_dense,
            phi_dense=phi_d,
            dphi_dense=dphi_d,
            d2phi_dense=d2phi_d,
            extras={"boltz_res": boltz_res, "bg": bg, "sol_bvp": sol_bvp, "it": it + 1, "dphi_rel": dphi_rel, "dlam_rel": dlam_rel},
        )

    def find_wall_velocity(self, tanh_res: WallGoResults, vw_window: float = 0.25) -> ExactEOMResult:
        """Root-find lam(v_w) = 0 starting from WallGo's converged tanh solution."""
        v0 = float(tanh_res.wallVelocity)
        vJ = float(self.eom.hydrodynamics.vJ)
        if v0 <= vJ:
            vmin = max(float(self.eom.hydrodynamics.vMin), v0 - vw_window)
            vmax = min(vJ, float(self.eom.hydrodynamics.fastestDeflag()), v0 + vw_window)
            sol_type = "DEFLAGRATION_HYBRID"
        else:
            vmin = max(vJ + 1e-3, v0 - vw_window)
            vmax = min(0.99, v0 + vw_window)
            sol_type = "DETONATION"

        res0 = self.solve_at_vw(v0, tanh_res=tanh_res)
        dv = min(0.015, 0.25 * (vmax - vmin))
        v_probe = min(vmax, v0 + dv) if v0 + dv <= vmax else max(vmin, v0 - dv)
        res_p = self.solve_at_vw(
            v_probe, tanh_res=tanh_res,
            prev_sol=res0.extras["sol_bvp"],
            boltz_guess=res0.extras["boltz_res"],
            lam_guess=res0.lam,
        )

        if res0.lam * res_p.lam <= 0:
            a, b = (min(v0, v_probe), max(v0, v_probe))
            ra, rb = (res0, res_p) if v0 < v_probe else (res_p, res0)
        else:
            slope = (res_p.lam - res0.lam) / (v_probe - v0)
            step_dir = -1.0 if (res0.lam * slope > 0) else 1.0
            a_v, r_a = v0, res0
            found = False
            for k in range(1, 16):
                step = 0.02 * k if k <= 4 else 0.04 * (k - 2)
                cand = float(np.clip(v0 + step_dir * step, vmin, vmax))
                if abs(cand - a_v) < 1e-6:
                    break
                r_c = self.solve_at_vw(
                    cand, tanh_res=tanh_res,
                    prev_sol=r_a.extras["sol_bvp"],
                    boltz_guess=r_a.extras["boltz_res"],
                    lam_guess=r_a.lam,
                )
                if r_c.lam * r_a.lam <= 0:
                    a, b = (min(a_v, cand), max(a_v, cand))
                    ra, rb = (r_a, r_c) if a_v < cand else (r_c, r_a)
                    found = True
                    break
                a_v, r_a = cand, r_c
            if not found:
                r_a.solution_type = "NO_BRACKET"
                r_a.message = f"No bracket in [{vmin:.4f}, {vmax:.4f}], last lam={r_a.lam:.3e} at vw={r_a.v_w:.4f}"
                return r_a

        cache = {"sol": ra.extras["sol_bvp"], "boltz": ra.extras["boltz_res"], "lam": 0.0}

        def f_lam(vw: float) -> float:
            if abs(vw - a) < 1e-12:
                return ra.lam
            if abs(vw - b) < 1e-12:
                return rb.lam
            r = self.solve_at_vw(
                vw, tanh_res=tanh_res,
                prev_sol=cache["sol"],
                boltz_guess=cache["boltz"],
                lam_guess=cache["lam"],
            )
            cache["sol"] = r.extras["sol_bvp"]
            cache["boltz"] = r.extras["boltz_res"]
            cache["lam"] = r.lam
            return r.lam

        vw_star = scipy.optimize.brentq(f_lam, a, b, xtol=self.vw_tol, maxiter=35)
        res_final = self.solve_at_vw(
            vw_star, tanh_res=tanh_res,
            prev_sol=cache["sol"],
            boltz_guess=cache["boltz"],
            lam_guess=0.0,
        )
        res_final.solution_type = sol_type

        if self.include_off_eq:
            bres, bg = res_final.extras["boltz_res"], res_final.extras["bg"]
            crit1, crit2 = self.eom.boltzmannSolver.checkLinearization(bres.deltaF)
            res_final.lin_crit1 = float(crit1)
            res_final.lin_crit2 = float(crit2)
            dfd = compute_df_diagnostics(self.eom, bres, bg)
            res_final.max_df_over_feq = dfd["max_df_feq_8"]
            res_final.max_df_over_feq_bulk = dfd["max_df_feq_3"]
            res_final.neg_f_frac = dfd["neg_f_frac"]

        return res_final


def independent_uniform_fd_check(
    exact_res: ExactEOMResult,
    eom: EOM,
    z_max_over_L: float = 20.0,
    n_pts: int = 1601,
) -> dict[str, float]:
    """
    Completely independent 2nd-order centered finite-difference check of the continuous
    exact-EOM solution on a uniform physical grid z in [-z_max, +z_max].
    """
    L_eff = exact_res.L_grad_T / float(eom.thermo.Tnucl)
    z_max = min(z_max_over_L * L_eff, float(exact_res.z_dense[-1]))
    z_u = np.linspace(-z_max, z_max, n_pts)
    dz = z_u[1] - z_u[0]

    nf = exact_res.fields.shape[1]
    phi_u = np.zeros((n_pts, nf))
    for j in range(nf):
        spl = scipy.interpolate.CubicSpline(exact_res.z_dense, exact_res.phi_dense[:, j])
        phi_u[:, j] = spl(z_u)

    z_b = exact_res.z
    T_pad = np.concatenate(([exact_res.T_minus], exact_res.T_prof, [exact_res.T_plus]))
    z_pad = np.concatenate(([-max(z_max, abs(z_b[0]) * 1.1) - 1e-6], z_b, [max(z_max, abs(z_b[-1]) * 1.1) + 1e-6]))
    T_u = scipy.interpolate.PchipInterpolator(z_pad, T_pad)(z_u[1:-1])

    if eom.includeOffEq and exact_res.Delta00 is not None:
        D_u = np.zeros((exact_res.Delta00.shape[0], n_pts - 2))
        for ip in range(exact_res.Delta00.shape[0]):
            D_pad = np.concatenate(([0.0], exact_res.Delta00[ip], [0.0]))
            vals = scipy.interpolate.PchipInterpolator(z_pad, D_pad)(z_u[1:-1])
            vals[(z_u[1:-1] <= z_pad[0]) | (z_u[1:-1] >= z_pad[-1])] = 0.0
            D_u[ip] = vals
    else:
        D_u = None

    d2phi_fd = (phi_u[2:] - 2.0 * phi_u[1:-1] + phi_u[:-2]) / dz**2
    dVdPhi = np.asarray(eom.thermo.effectivePotential.derivField(Fields.castFromNumpy(phi_u[1:-1]), T_u), dtype=float)
    if dVdPhi.ndim == 1:
        dVdPhi = dVdPhi[:, None]
    dVout = compute_dVout(eom, phi_u[1:-1], D_u)
    R_fd = -d2phi_fd + dVdPhi + dVout
    rms = _eval_R_rms_trapz(z_u[1:-1], R_fd, d2phi_fd, dVdPhi, dVout)
    return {"fd_rms_per_field": rms.tolist(), "fd_rms_max": float(np.max(rms)), "z_max_over_L": float(z_max / L_eff), "n_pts": int(n_pts)}
