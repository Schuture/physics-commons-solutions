"""
Helper module to run WallGo 1.1.2 on XSMModel benchmarks and extract:
  - Thermodynamics & hydrodynamics (v_J, T_n, alpha_n, LTE wall speed)
  - Full friction curve P_op(v_w) decomposed into P_eq(v_w) and P_out(v_w),
    plus wall widths (L_h, L_s), offset delta_s, T_+, T_-, EM violation,
    linearisation criteria, spectral peaks, truncated tail flags, tanh RMS error.
  - Note on WallGo sign convention (verified in equationOfMotion.py:1419-1440):
      pressure = -int dz (dV_eff/dphi + dV_out/dphi) . dphi/dz
               = P_fric(v_w) - Delta_V_eff
    so pressure < 0 => net ACCELERATING (driving > friction),
       pressure > 0 => net DECELERATING (friction > driving),
       and P_net(gamma_w) = -pressure is the RHS of the bubble-wall EOM.
"""

from __future__ import annotations

import logging
import math
import pathlib
from typing import Dict, List, Optional, Tuple

import numpy as np

import WallGo
from WallGo import Fields, Polynomial

import xsm_model as xm


def setup_wallgo_manager(
    model: xm.XSMModel,
    T_n: float,
    sym_min: np.ndarray,
    brk_min: np.ndarray,
    collision_dir: Optional[pathlib.Path],
    M: int = 30,
    N: int = 7,
    collision_multiplier: float = 1.0,
    include_off_eq: bool = True,
    mfp_scale: float = 50.0,
    wall_thickness_guess: float = 5.0,
    vw_max_deton: float = 0.995,
    tmax_hydro: float = 10.0,
    tmin_hydro: float = 0.01,
    conserve_em: bool = True,
    press_rel_tol: float = 0.05,
    err_tol: float = 1e-3,
    max_iter: int = 20,
    force_improve: bool = False,
    truncation_option: str = "AUTO",
    verbosity: int = logging.WARNING,
) -> Tuple[WallGo.WallGoManager, WallGo.WallSolver]:
    manager = WallGo.WallGoManager()
    manager.setVerbosity(verbosity)

    cfg = manager.config
    cfg.configGrid.spatialGridSize = M
    cfg.configGrid.momentumGridSize = N
    cfg.configGrid.ratioPointsWall = 0.5
    cfg.configGrid.smoothing = 0.1

    cfg.configEOM.errTol = err_tol
    cfg.configEOM.pressRelErrTol = press_rel_tol
    cfg.configEOM.maxIterations = max_iter
    cfg.configEOM.conserveEnergyMomentum = conserve_em
    cfg.configEOM.forceImproveConvergence = force_improve
    cfg.configEOM.wallThicknessBounds = [0.1, 100.0]
    cfg.configEOM.wallOffsetBounds = [-10.0, 10.0]
    cfg.configEOM.vwMaxDeton = vw_max_deton
    cfg.configEOM.nbrPointsMinDeton = 5
    cfg.configEOM.nbrPointsMaxDeton = 20
    cfg.configEOM.overshootProbDeton = 0.05

    cfg.configHydrodynamics.tmin = tmin_hydro
    cfg.configHydrodynamics.tmax = tmax_hydro
    cfg.configHydrodynamics.relativeTol = 1e-6
    cfg.configHydrodynamics.absoluteTol = 1e-10

    cfg.configThermodynamics.tmin = 0.8
    cfg.configThermodynamics.tmax = 1.2
    cfg.configThermodynamics.phaseTracerTol = 1e-6
    cfg.configThermodynamics.phaseTracerFirstStep = None
    cfg.configThermodynamics.interpolationDegree = 1

    cfg.configBoltzmannSolver.collisionMultiplier = collision_multiplier
    cfg.configBoltzmannSolver.basisM = "Cardinal"
    cfg.configBoltzmannSolver.basisN = "Chebyshev"
    cfg.configBoltzmannSolver.truncationOption = truncation_option

    manager.registerModel(model)
    phase_info = WallGo.PhaseInfo(
        temperature=T_n,
        phaseLocation1=Fields(sym_min),
        phaseLocation2=Fields(brk_min),
    )
    deriv_settings = WallGo.VeffDerivativeSettings(
        temperatureVariationScale=max(2.0, 0.1 * T_n),
        fieldValueVariationScale=[max(2.0, 0.05 * float(brk_min[0])), max(2.0, 0.05 * float(sym_min[1]))],
    )
    manager.setupThermodynamicsHydrodynamics(phase_info, deriv_settings)

    if include_off_eq and collision_dir is not None:
        manager.setPathToCollisionData(collision_dir)

    ws_settings = WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=include_off_eq,
        meanFreePathScale=mfp_scale,
        wallThicknessGuess=wall_thickness_guess,
    )
    # Build solver directly using public helper
    solver = manager.setupWallSolver(ws_settings)
    return manager, solver


def eval_pressure_point(
    solver: WallGo.WallSolver,
    v_w: float,
    wall_params_init: WallGo.WallParams | None = None,
    compute_lin_crit: bool = False,
) -> Tuple[Dict[str, object], WallGo.WallParams]:
    """Evaluate WallGo total pressure and P_eq / P_out decomposition at fixed v_w."""
    eom = solver.eom
    T_n = eom.thermo.Tnucl
    if wall_params_init is None:
        wp = WallGo.WallParams(
            widths=np.full(eom.nbrFields, 5.0 / T_n),
            offsets=np.zeros(eom.nbrFields),
        )
    else:
        wp = WallGo.WallParams(
            widths=np.array(wall_params_init.widths, dtype=float),
            offsets=np.array(wall_params_init.offsets, dtype=float),
        )

    pressure, wp_out, bres, bbg, hres, em_t30, em_t33 = eom.wallPressure(v_w, wp)

    # Exact decomposition into P_eq and P_out using the converged wall profile
    Tp, Tm = hres.temperaturePlus, hres.temperatureMinus
    TpEval = max(min(Tp, eom.thermo.freeEnergyHigh.interpolationRangeMax()),
                 eom.thermo.freeEnergyHigh.interpolationRangeMin())
    TmEval = max(min(Tm, eom.thermo.freeEnergyLow.interpolationRangeMax()),
                 eom.thermo.freeEnergyLow.interpolationRangeMin())
    vevLowT = eom.thermo.freeEnergyLow(TmEval).fieldsAtMinimum
    vevHighT = eom.thermo.freeEnergyHigh(TpEval).fieldsAtMinimum
    fields, dPhidz = eom.wallProfile(eom.grid.xiValues, vevLowT, vevHighT, wp_out)
    dVdPhi = eom.thermo.effectivePotential.derivField(fields, bbg.temperatureProfile[1:-1])
    dzdchi, _, _ = eom.grid.getCompactificationDerivatives()

    dVdz_eq = np.sum(np.array(dVdPhi * dPhidz), axis=1)
    P_eq = float(Polynomial(dVdz_eq, eom.grid).integrate(weight=-dzdchi))

    P_out = 0.0
    if eom.includeOffEq:
        dVout = (
            np.sum(
                [
                    particle.totalDOFs
                    * particle.msqDerivative(fields)
                    * bres.Deltas.Delta00.coefficients[i, :, None]
                    for i, particle in enumerate(eom.particles)
                ],
                axis=0,
            )
            / 2.0
        )
        dVdz_out = np.sum(np.array(dVout * dPhidz), axis=1)
        P_out = float(Polynomial(dVdz_out, eom.grid).integrate(weight=-dzdchi))

    tanh_rms = np.nan
    try:
        te = eom.estimateTanhError(wp_out, bbg, bres)
        if isinstance(te, (tuple, list)):
            tanh_rms = float(te[0])
        else:
            tanh_rms = float(te)
    except Exception:
        pass

    lin1, lin2 = np.nan, np.nan
    if compute_lin_crit and eom.includeOffEq:
        try:
            eom.boltzmannSolver.setBackground(bbg)
            c1, c2 = eom.boltzmannSolver.checkLinearization(bres.deltaF)
            lin1, lin2 = float(c1), float(c2)
        except Exception:
            pass

    rec = {
        "v_w": float(v_w),
        "gamma_w": float(1.0 / math.sqrt(max(1e-16, 1.0 - v_w * v_w))),
        "pressure_wallgo": float(pressure),  # P_fric - Delta_V_eff (<0 accelerating)
        "P_eq": P_eq,
        "P_out": P_out,
        "P_eq_plus_out": P_eq + P_out,
        "T_plus": float(Tp),
        "T_minus": float(Tm),
        "v_J": float(hres.velocityJouguet),
        "Lh_Tn": float(wp_out.widths[0] * T_n),
        "Ls_Tn": float(wp_out.widths[1] * T_n) if len(wp_out.widths) > 1 else np.nan,
        "delta_s": float(wp_out.offsets[1]) if len(wp_out.offsets) > 1 else 0.0,
        "em_t30": float(em_t30),
        "em_t33": float(em_t33),
        "converged": bool(eom.successWallPressure),
        "truncation_err": float(bres.truncationError) if eom.includeOffEq else 0.0,
        "truncated_tail": [bool(x) for x in bres.truncatedTail] if eom.includeOffEq else [False, False, False],
        "spectral_peaks": [int(x) for x in bres.spectralPeaks] if eom.includeOffEq else [0, 0, 0],
        "tanh_rms": tanh_rms,
        "lin_crit1": lin1,
        "lin_crit2": lin2,
    }
    return rec, wp_out


def espinosa_kappa_v(alpha: float, v_w: float) -> float:
    """
    Fluid kinetic-energy efficiency factor kappa_v(alpha, v_w) from
    Espinosa, Konstandin, Servant (2010), arXiv:1004.4187 Appendix A.
    """
    c_s = 1.0 / math.sqrt(3.0)
    if alpha <= 0.0:
        return 0.0
    v_J = (math.sqrt(2.0 / 3.0 * alpha + alpha**2) + math.sqrt(1.0 / 3.0)) / (1.0 + alpha)
    kA = v_w**1.2 * (6.9 * alpha) / (1.36 - 0.037 * math.sqrt(alpha) + alpha)
    kB = alpha**0.4 / (0.017 + (0.997 + alpha)**0.4)
    kC = math.sqrt(alpha) / (0.135 + math.sqrt(0.98 + alpha))
    kD = alpha / (0.73 + 0.083 * math.sqrt(alpha) + alpha)
    if v_w < c_s:
        return (c_s**(11.0 / 5.0) * kA * kB) / ((c_s**(11.0 / 5.0) - v_w**(11.0 / 5.0)) * kB + v_w * c_s**(6.0 / 5.0) * kA)
    if v_w < v_J:
        dk = -0.9 * math.log(math.sqrt(alpha) / (1.0 + math.sqrt(alpha)))
        return kB + (v_w - c_s) * dk + ((v_w - c_s) / (v_J - c_s))**3 * (kC - kB - (v_J - c_s) * dk)
    return ((v_J - 1.0)**3 * v_J**2.5 * v_w**(-2.5) * kC * kD) / (
        ((v_J - 1.0)**3 - (v_w - 1.0)**3) * v_J**2.5 * kC + (v_w - 1.0)**3 * kD
    )
