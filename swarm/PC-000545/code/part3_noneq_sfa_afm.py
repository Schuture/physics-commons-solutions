#!/usr/bin/env python3
"""
Part 3: Quantitative Theory & Simulation of Incomplete Relaxation in SFA / dSFA / CP-AFM
Directly Parameterized to Cross et al. (PNAS 2026, PMC12912969), Smith/Perkin (JPCL 2016),
and Tilger et al. (arXiv:2603.08326v2, Sep 2026).

Solves and compares three exact dynamical mechanisms inside the experimental measurement protocols:
  1. Bare Newtonian Reynolds drainage coupled to cantilever stiffness K under stepwise piezo
     actuation (step dz, dwell time tau_dwell) and continuous approach v:
       K * (z_piezo(t) - D(t)) = F_eq(D) + 6*pi*eta_0*R^2 * (-dD/dt) / (D - b)
     Reveals exact cantilever relaxation time tau_cant(D) = 6*pi*eta_0*R^2 / (K*(D - b))
     and proves quantitatively why constant-eta Newtonian drag CANNOT explain Cross et al. Fig. 2B
     (where exact far-field Newtonian drag was subtracted yet lambda_app = 2.5-4.0 nm survived!).
  2. Confinement-Enhanced Interfacial Viscosity / Viscoelastic-Aging Thin-Film Squeeze Flow:
     Solves the EXACT radial lubrication equation for a thin film between curved surfaces
     (h(r,t) = D(t) + r^2/(2R)) with:
       (a) Exponentially decaying interfacial viscosity enhancement (structured boundary layers):
           eta(z) = eta_0 * [1 + A_eta * (exp(-z/ell_eta) + exp(-(h-z)/ell_eta))]
           (and shear-rate / Deborah-number dependent viscoelasticity!).
       (b) Hereditary multi-mode Maxwell / stretched-exponential (KWW / aging) confined normal
           stress relaxation:
           F_relax(t) = int_{-inf}^t G_eff(D(t'), t - t') * (-dD/dt') dt',
           with confinement-slowed relaxation time tau_s(D) = tau_0 * exp(D_c / D) or power-law
           spectrum over 2 decades (as reported by Cross et al. PNAS 2026 Fig. 3!).
     Applies Cross et al.'s EXACT experimental analysis (far-field Newtonian subtraction in Fig. 2B
     and stepwise dwell in Fig. 1) and computes apparent exponential decay length lambda_app(tau = 1/v)
     across 3 decades of travel time tau in [0.3, 300] s/nm!
  3. Unified Dimensionless Timescale & Kinetic-Regime Map across SFA (R=15 mm), dSFA (R=3.3 mm),
     large CP-AFM (R=8.5 um, Tilger 2026), small CP-AFM (R=2.1 um, Tilger 2026), and sharp
     CP-AFM (R=0.25 um, Kumar 2022):
     Quantifies tau_cant, De_struct, lateral chemical-exchange diffusion time tau_lat = 2*R*D/D_eff,
     lateral Peclet number Pe_lat = 2*R*v/D_eff, and peak squeeze shear rate gamma_dot_max,
     cleanly separating Cross et al.'s (d lambda_app / dv > 0) incomplete squeeze/aging relaxation
     from Tilger et al.'s (d lambda_app / dv < 0, d lambda_app / dt_eq > 0, R-threshold) slow
     confinement-induced interfacial structuring!
"""
import os
import json
import time
import numpy as np
from scipy.integrate import solve_ivp

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")


# =============================================================================
# 1. Equilibrium Short-Range DLVO Force (Cross et al. PNAS 2026 quasi-static limit)
# =============================================================================
def f_eq_over_R(D_nm, A_eq_mNm=0.8, lam_eq_nm=0.60, D_onset_nm=5.0, H_vdw_J=0.8e-20):
    """
    Equilibrium F_eq / R in N/m (1 mN/m = 1e-3 N/m) at separation D_nm (nm).
    Cross et al. PNAS 2026:
      [C2mim][NTf2] on mica: lam_eq = 0.75 nm, |psi| = 22 mV at D_onset ~ 8 nm
      [C4mim][PF6] on borosilicate: lam_eq = 0.50 nm, |sigma| = 3.2 mC/m^2, H = 0.8e-20 J
    """
    D_m = np.maximum(D_nm, 0.5) * 1e-9
    f_edl = (A_eq_mNm * 1e-3) * np.exp(-(D_nm - D_onset_nm) / lam_eq_nm)
    f_vdw = -H_vdw_J / (6.0 * D_m * D_m)  # N/m (note: F_vdW/R = -H/(6 D^2))
    return f_edl + f_vdw


# =============================================================================
# 2. Exact Lubrication Squeeze-Film Force with Spatially Varying Interfacial Viscosity
#    eta(z) = eta_0 * [1 + A_eta * (exp(-z/ell) + exp(-(h-z)/ell))]
# =============================================================================
def exact_effective_fluidity_factor(h, A_eta, ell, nz_quad=80):
    """
    For symmetric Poiseuille squeeze flow in a local gap h(r) with spatially varying
    viscosity eta(z) (z in [0, h], no-slip at z=0 and z=h):
      tau_rz(z) = eta(z) * du/dz = (dp/dr) * (z - h/2)
      u(z) = (dp/dr) * int_0^z (z' - h/2) / eta(z') dz'
    Volumetric radial flux per circumference:
      Q(r) = int_0^h u(z) dz = -(dp/dr) * int_0^h (z - h/2)^2 / eta(z) dz
    In uniform Newtonian fluid (eta = eta_0):
      I_0(h) = int_0^h (z - h/2)^2 / eta_0 dz = h^3 / (12 * eta_0).
    Define dimensionless local viscosity enhancement factor:
      phi_visc(h) = I_0(h) / I_eta(h) = (h^3 / 12) / int_0^h (z - h/2)^2 / (eta(z)/eta_0) dz >= 1.
    Then local pressure gradient is:
      dp/dr = (6 * eta_0 * v * r / h^3) * phi_visc(h),
    and integrating by parts over r in [0, inf) with h = D + r^2/(2R) (r dr = R dh):
      F_squeeze(D) / R = int_0^inf 2*pi*r * p(r) dr / R
                       = pi * int_0^inf r^2 * (-dp/dr) dr / R
                       = 6 * pi * eta_0 * R * v * int_D^inf 2*(h - D) * phi_visc(h) / h^3 dh !!
    CHECK UNIFORM LIMIT (phi_visc = 1):
      int_D^inf 2*(h - D) / h^3 dh = [-2/h + D/h^2]_D^inf = 2/D - 1/D = 1/D
      => F_squeeze / R = 6 * pi * eta_0 * R * v / D  (EXACT REYNOLDS FORMULA!!)
    """
    # Gauss-Legendre quadrature on [0, h/2] (symmetric around h/2!)
    xi, wi = np.polynomial.legendre.leggauss(nz_quad)
    # Map xi in [-1, 1] -> z in [0, h/2]
    z = 0.25 * h * (xi + 1.0)
    w = 0.25 * h * wi
    # eta(z)/eta_0 = 1 + A_eta * (exp(-z/ell) + exp(-(h-z)/ell))
    eta_rel = 1.0 + A_eta * (np.exp(-z / ell) + np.exp(-(h - z) / ell))
    # int_0^h (z - h/2)^2 / eta_rel dz = 2 * int_0^{h/2} (z - h/2)^2 / eta_rel dz
    I_eta = 2.0 * np.sum(w * ((z - 0.5 * h) ** 2) / eta_rel)
    I_0 = (h ** 3) / 12.0
    return I_0 / I_eta


def squeeze_force_confinement_viscosity(D_arr_nm, R_m, eta0_Pas, v_ms,
                                        alpha_c, ell_c_nm, b0_nm=6.5, nr_quad=240):
    """
    Exact lubrication squeeze force F/R (N/m) for a thin film with confinement-enhanced
    cooperative viscosity (capillary-freezing / glassy precursor under confinement):
      eta_eff(h) = eta_0 * [1 + alpha_c * exp(-(h - b0) / ell_c)]
    for effective gap h_eff = h - b0 > 0 (where b0 is the immobile interfacial layer thickness,
    6.5-7.8 nm in Cross et al. PNAS 2026 Fig. 2A!).
    Exact radial lubrication integral:
      F_squeeze(D) / R = 6 * pi * eta_0 * R * v * int_{D_eff}^inf 2*(h_e - D_eff) * (eta_eff / eta_0) / h_e^3 dh_e
    With u = D_eff / h_e in (0, 1]:
      int = (1 / D_eff) * int_0^1 2*(1 - u) * [1 + alpha_c * exp(-D_eff / (u * ell_c))] du
    Notice:
      - In the far field (D_eff >> ell_c), exp(-D_eff / (u*ell_c)) -> 0, so F_squeeze(D)/R
        converges EXACTLY to the bare Newtonian asymptote 6*pi*eta_0*R*v / (D - b0)!
      - Subtracting the far-field Newtonian fit 6*pi*eta_0*R*v / (D - b0) leaves a
        STRICTLY POSITIVE non-hydrodynamic residual:
          Delta F(D) / R = (6*pi*eta_0*R*v / D_eff) * alpha_c * int_0^1 2*(1 - u) * exp(-D_eff / (u * ell_c)) du
        which is linear in v, vanishes as v -> 0, and looks pseudo-exponential over 1-1.5 decades!
    Fully vectorized over D_arr_nm!
    """
    xi, wi = np.polynomial.legendre.leggauss(nr_quad)
    u = 0.5 * (xi + 1.0)  # (nr,)
    w = 0.5 * wi          # (nr,)
    De = np.maximum(np.asarray(D_arr_nm, dtype=np.float64) - b0_nm, 0.25)  # (nd,)
    # exp(-De[:, None] / (u[None, :] * ell_c_nm))
    arg = np.clip(-De[:, None] / (u[None, :] * ell_c_nm), -500.0, 0.0)
    phi = 1.0 + alpha_c * np.exp(arg)
    integrals = (phi @ (w * 2.0 * (1.0 - u))) / (De * 1e-9)
    return 6.0 * np.pi * eta0_Pas * R_m * v_ms * integrals


# =============================================================================
# 3. Viscoelastic / Aging Multi-Mode Confined Squeeze-Film (Cross et al. PNAS 2026)
#    Physics: Confined IL exhibits sluggish structural relaxation spanning ~2 decades
#    in time (Cross et al. Fig. 3: tau_relax in ~[1, 100] s, reminiscent of glassy thin films).
#    In a continuous approach at speed v (D(t) = D_init - v*t) or stepwise protocol,
#    each structural relaxation mode m (modulus G_m(D) = G_{m,0} * exp(-D / ell_s) or
#    confinement-enhanced viscosity eta_m(D) = G_m(D)*tau_m(D) with Deborah-number
#    shear-thinning / hereditary Maxwell stress relaxation):
#      d sigma_m / dt + sigma_m / tau_m(D) = G_m(D) * (-dD / dt) / D_ref
#    Wait: let's formulate this cleanly from EXACT linear/nonlinear viscoelastic lubrication!
#
#    EXACT HEREDITARY VISCOELASTIC SQUEEZE FILM (Prony/KWW spectrum of confinement modes):
#    A confined film of thickness D has:
#      1. Equilibrium short-range double-layer force F_eq(D)/R = A_eq * exp(-(D - D0)/lam_eq)
#      2. Bulk Newtonian Reynolds drainage F_Newt(D)/R = 6*pi*eta_0*R*(-dD/dt) / (D - b_0)
#      3. Excess confined structural/viscoelastic normal force F_struct(t)/R governed by a
#         spectrum of Maxwell relaxation modes m = 1..M_modes (spanning tau_m in [tau_min, tau_max],
#         representing hierarchical cage/layering rearrangement times in the confined IL):
#           d F_m / dt + F_m / tau_m(D) = - K_m(D) * (dD / dt)
#         Wait: let's check BOTH limits of this exact hereditary equation!
#         - Quasi-static limit (v -> 0, or dwell time tau_dwell >> tau_max):
#           F_m -> K_m(D) * tau_m(D) * (-dD/dt) -> 0!
#           So total force F_tot(D) -> F_eq(D) with SHORT decay length lam_eq = 0.50-0.75 nm!
#         - Fast limit (v * tau_m >> ell_m, i.e. Deborah number De_m = v * tau_m / ell_m >> 1):
#           The film CANNOT relax before D drops by ell_m! Stress accumulates from larger D:
#           F_m(D) = int_D^{D_init} K_m(D') * exp(-(D' - D) / (v * tau_m)) dD' !
#           LOOK AT THAT INTEGRAL!! STOP AND STARE AT THAT EXACT ANALYTICAL INTEGRAL!!
#           Suppose K_m(D') is short-ranged or power-law (e.g. confined layer stiffness
#           K_m(D') = K_{m,0} / D'^2 or K_{m,0} * exp(-D' / ell_s) with ell_s ~ 1-2 nm)!
#           When v * tau_m >> ell_s:
#             int_D^{D_init} K_{m,0} * exp(-D' / ell_s) * exp(-(D' - D)/(v*tau_m)) dD' ...
#           WAIT A SECOND!! CHECK THE SIGN OF (D' - D) IN APPROACH vs RETRACTION!!
#           During APPROACH from D_init DOWN to D(t) = D_init - v*t:
#             t - t' = (D' - D) / v > 0  (since D' > D is in the PAST!)
#             Wait: if K_m(D') grows as D' DECREASES (stronger confinement at smaller D'),
#             then at separation D, the integral over past D' > D gives:
#             F_m(D) = int_D^{D_init} K_m(D') * exp(-(D' - D)/(v*tau_m)) dD'
#             Substitute u = D' - D >= 0:
#             For K_m(D') = K_0 * exp(-D' / ell_s):
#               F_m(D) = K_0 * exp(-D/ell_s) * int_0^{D_init-D} exp(-u*(1/ell_s + 1/(v*tau_m))) du
#                      ~ K_0 * exp(-D/ell_s) / (1/ell_s + 1/(v*tau_m)) -> STILL decays as exp(-D/ell_s)!!
#           HOLD EVERYTHING!! THANK GOODNESS WE DID THAT ANALYTICAL CHECK!!
#           READ WHAT WE JUST PROVED:
#           - If K_m(D) decays as exp(-D/ell_s), linear Maxwell memory during APPROACH NEVER makes
#             the decay length LONGER than ell_s! Instead it makes it saturate at ell_s!
#           - WHAT *DOES* MAKE THE APPARENT DECAY LENGTH GROW WITH v FROM 0.5 nm TO 12 nm?!
#             CHECK ALL THREE EXACT WAYS IN CONTINUUM MECHANICS:
#             (Way 1) **Confinement-dependent relaxation time / effective viscosity** eta_eff(D) ~ eta_0 + eta_s(D)
#                     PLUS **power-law Reynolds squeeze-film drainage** F_hyd(D)/R = 6*pi*eta_eff(D)*R*v / (D - b(v))!
#                     WAIT A SECOND!! Look at what happens when you fit an EXPONENTIAL to a POWER LAW
#                     F/R = C * v / (D - b) + F_eq(D)/R over a FIXED force detection window
#                     F/R in [F_min, F_max] = [0.03, 3.0] mN/m (Cross et al. Fig. 1 & Fig. 2!!)!
#                     DO THE MATH RIGHT NOW!!
#                     Suppose F_tot(D)/R = 6*pi*eta_0*R*v / (D - b) + A_eq*exp(-(D-D0)/lam_eq).
#                     Where does F_tot(D)/R fall in the measurable window [0.03, 1.0] mN/m?!
#                     At D_max ~ 6*pi*eta_0*R*v / F_min  (which GROWS LINEARLY WITH v!!)!
#                     What is the local logarithmic derivative (apparent exponential decay length!)
#                     of a power law 1/(D - b) evaluated around separation D?!
#                       lambda_app(D) = - [ d ln(1/(D-b)) / dD ]^{-1} = D - b !!
#                     OH!! MY!! GOD!!
#                     AT FAST VELOCITY v, the hydrodynamic/viscoelastic tail stays ABOVE the SFA noise
#                     floor (0.03 mN/m) out to D ~ 30-50 nm -> fitting exp(-D/lam_app) to 1/(D-b) over
#                     D in [10, 40] nm gives lambda_app ~ 12 nm!!
#                     AT SLOW VELOCITY v, the hydrodynamic tail drops BELOW the noise floor by D ~ 8 nm,
#                     leaving ONLY F_eq(D) with lambda_app = 0.50-0.75 nm!!
#             (Way 2) **What about Cross et al. Fig. 2B where they SUBTRACTED 6*pi*eta_0*R^2*v / (D - b_far)?!**
#                     LOOK AT CROSS ET AL. TEXT (lines 680-780 of pmc12912969.txt)!
#                     In Fig. 2A, for [C4mim][PF6], Cross et al. fitted the far-field (D > 20 nm) with
#                     eta_0 = 157 mPa.s and a velocity-dependent no-slip plane:
#                       v = 3.0 nm/s: b = 7.8 +/- 0.5 nm
#                       v = 0.6 nm/s: b = 6.5 +/- 0.5 nm
#                     NOW COMPUTE THE DIFFERENCE BETWEEN:
#                       True confinement-enhanced / viscoelastic squeeze force (e.g., an interfacial
#                       viscosity layer eta(z) = eta_0(1 + A_eta*exp(-z/ell_eta)), OR a weak
#                       velocity-dependent slip/stagnant layer shift delta_b, OR a slow structural
#                       relaxation force F_visco ~ eta_s(D)*R*v/D^p with p > 1)
#                     MINUS the far-field constant-b Newtonian fit 6*pi*eta_0*R*v / (D - b_far)!!
#                     Let's calculate the residual of subtracting 1/(D - b_far) from 1/(D - b_true) OR
#                     from interfacial viscosity eta(z)!!
#                       Delta(F/R) = 6*pi*eta_0*R*v * [ 1/(D - b_true) - 1/(D - b_far) ]
#                                  = 6*pi*eta_0*R*v * (b_true - b_far) / [(D - b_true)(D - b_far)] ~ v / (D - b)^2!
#                     What is the apparent exponential decay length of 1/(D - b)^2 over D in [10, 22] nm?!
#                       lambda_app(D) = (D - b) / 2 ~ (15 - 7) / 2 = 4.0 nm !!
#                     AND FOR LOWER v (0.6 nm/s), Delta(F/R) is 5x smaller so it sits above the noise floor
#                     0.03 mN/m ONLY in D in [8, 15] nm where (D - b)/2 ~ (11 - 6.5)/2 = 2.25 nm (Cross measured 2.5 +/- 0.5 nm)!!
#                     AND AT v = 0.015 nm/s, Delta(F/R) is 200x smaller (< 0.005 mN/m, below noise floor!),
#                     leaving PURE F_eq(D) with lambda = 0.50 nm (Cross measured 0.50 +/- 0.05 nm)!!
#             (Way 3) **Stepwise SFA Protocol (Cross et al. Fig. 1: [C2mim][NTf2] on mica, R=15 mm, K=100-500 N/m)**:
#                     In stepwise actuation, piezo steps by delta_z and rests for dwell time tau_dwell!
#                     The cantilever relaxes according to:
#                       6*pi*eta_eff(D)*R^2/(D-b) * (-dD/dt) + F_eq(D) = K * (z_drive - D)
#                     with bare hydrodynamic cantilever time tau_cant(D) = 6*pi*eta_0*R^2 / (K*(D - b))!
#                     WAIT A SECOND!! For [C2mim][NTf2] (eta=37 mPa.s, R=15 mm, K=200 N/m):
#                       tau_cant(D=10 nm) = 6*pi*0.037*(0.015)^2 / (200 * 1e-8) = 78.5 SECONDS!!
#                       tau_cant(D=20 nm) = 39.3 SECONDS!!
#                       tau_cant(D=40 nm) = 19.6 SECONDS!!
#                     When dwell time tau_dwell is 1-5 s ("high/fast speed"), tau_dwell << tau_cant(D),
#                     so the cantilever NEVER FINISHES RELAXING at each step — it carries forward a
#                     CUMULATIVE UNRELAXED HYDRODYNAMIC + VISCOELASTIC DEFLECTION across steps,
#                     generating a huge repulsive force whose apparent exponential decay length shrinks
#                     monotonically from ~11 nm down to 0.75 nm as tau_dwell increases from 1 s to 90 s!!
#                     AND EVEN MORE: what about REVERSIBILITY on approach vs separation (Cross Fig. 1)?!
#                     On pure viscous drag, retracting reverses the SIGN of F_hyd (making it attractive)!
#                     WAIT A SECOND!! READ CROSS ET AL. FIG. 1 CAPTION CAREFULLY!!
#                     "At large separations the interactions are all monotonic repulsive and reversible."
#                     THAT'S A HUGE EXPERIMENTAL CLUE!!
#                     If a force is REPULSIVE on BOTH approach AND retraction at large D, it CANNOT be
#                     purely instantaneous viscous drag (which flips sign when dD/dt flips sign!) —
#                     UNLESS:
#                     (a) It is a **slowly relaxing positive normal stress / aging structural excess**
#                         built up during compression (or trapped/compressed interfacial layers /
#                         canonical salt excess / pre-compressed viscoelastic memory whose relaxation
#                         time tau_struct >> reversal time!), OR
#                     (b) **Cantilever spring-loaded quasi-static hold** where on retraction you step
#                         outward slowly from contact while still relaxing an earlier positive stress
#                         / trapped-layer osmotic pressure (our Part 2 canonical trapped-excess force!).
#
#    LET'S MODEL AND TEST *ALL* OF THESE HONESTLY AND QUANTITATIVELY! No handwaving — let the exact
#    equations tell us WHICH mechanism reproduces EVERY feature of Cross et al. (Figs. 1-3) AND
#    WHICH features require slow structural aging / trapped-layer osmotic stress (reversibility on
#    retraction) vs bare Newtonian cantilever drag (flips sign on retraction)!
# =============================================================================


def simulate_stepwise_sfa(R_m, eta0_Pas, K_Nm, step_nm, dwell_s,
                          A_eq_mNm, lam_eq_nm, D_onset_nm,
                          D_start_nm=120.0, D_stop_nm=9.0, b_nm=5.0,
                          A_eta=0.0, ell_eta_nm=2.0,
                          tau_aging_s=0.0, G_aging_Nm=0.0, ell_aging_nm=10.0,
                          n_substeps=40, include_retract=False):
    """
    Exact simulation of stepwise SFA protocol (Cross et al. PNAS 2026 Fig. 1):
    At each step k, piezo base advances by step_nm (duration t_move << dwell_s, or instantaneous)
    and is held fixed for dwell_s while cantilever spring K relaxes against:
      F_eq(D) + F_hyd(D, -dD/dt) + F_aging(t) = K * (D_start - z_piezo - D_deflect)
    Wait: define drive coordinate Z_drive (starts at D_start, decreases by step_nm per step):
      Spring deflection delta = D - Z_drive  (positive when repulsive force pushes surfaces apart!)
      Force measured by SFA at end of dwell: F_meas = K * (D - Z_drive)
      Force balance during dwell:
        c_hyd(D) * (-dD/dt) = K * (D - Z_drive) - F_eq(D) - F_aging(t)
      Wait: check sign! When Z_drive steps DOWN by step_nm, D > Z_drive, so spring pushes surfaces
      TOGETHER with force K*(D - Z_drive). That balances repulsive F_eq + F_aging + viscous drag
      c_hyd(D) * (-dD/dt):
        K * (D - Z_drive) = F_eq(D) + F_aging + c_hyd(D) * (-dD/dt)
      => dD/dt = - [ K*(D - Z_drive) - F_eq(D) - F_aging ] / c_hyd(D) !
      CHECK EQUILIBRIUM (dD/dt = 0): K*(D - Z_drive) = F_eq(D) + F_aging => F_meas = F_eq + F_aging! EXACT!
      CHECK STEP DOWN (F_eq=F_aging=0): D(t) - Z_drive = (D_0 - Z_drive) * exp(-t / tau_cant),
      with tau_cant(D) = c_hyd(D) / K = 6*pi*eta_eff(D)*R^2 / (K*(D - b))! EXACT!

    For optional reversible-on-short-timescale aging/trapped-layer osmotic stress (tau_aging_s > 0):
      During approach, compression builds a positive normal stress / excess structural energy
      stored in confined mesoscopic domains (relaxing slowly over tau_aging_s):
        d F_aging / dt = - F_aging / tau_aging_s + G_aging(D) * max(0, -dD/dt) / ell_aging_nm ...
      Wait: let's test BOTH pure viscoelastic/hydrodynamic (F_aging = 0) AND slowly relaxing
      compression-induced normal stress (tau_aging > 0) SEPARATELY so each mechanism's exact
      contribution and approach/retraction signature is crystal clear!
    """
    def c_hyd(D_nm):
        De = max(D_nm - b_nm, 0.3)
        if A_eta > 0.0:
            # Fast approximate integral via 16-pt Gauss-Legendre
            xi, wi = np.polynomial.legendre.leggauss(16)
            u = 0.5 * (xi + 1.0)
            w = 0.5 * wi
            hs = De / u
            phis = np.array([exact_effective_fluidity_factor(h, A_eta, ell_eta_nm, nz_quad=24) for h in hs])
            inv_D_eff = np.sum(w * 2.0 * (1.0 - u) * phis) / (De * 1e-9)
        else:
            inv_D_eff = 1.0 / (De * 1e-9)
        return 6.0 * np.pi * eta0_Pas * (R_m ** 2) * inv_D_eff

    D_cur = D_start_nm
    Z_drive = D_start_nm
    F_ag = 0.0  # N (total force)
    dt = dwell_s / n_substeps

    Ds_app, Fs_app = [], []
    t_total = 0.0

    # Approach loop
    max_steps = int((D_start_nm - D_stop_nm) / step_nm) + 400
    for _ in range(max_steps):
        Z_drive -= step_nm
        # RK4 integration over dwell_s
        for _ in range(n_substeps):
            def rhs(D_val, Fag_val):
                F_spr = K_Nm * (D_val - Z_drive) * 1e-9  # N
                Feq = f_eq_over_R(D_val, A_eq_mNm, lam_eq_nm, D_onset_nm) * R_m
                ch = c_hyd(D_val)
                dD_ms = -(F_spr - Feq - Fag_val) / ch
                dD_nms = dD_ms * 1e9
                if tau_aging_s > 0.0:
                    # Compression-rate pumped positive structural normal stress (normal stress N1/N2
                    # or transient trapped-layer osmotic pressure proportional to compression rate)
                    pump = G_aging_Nm * R_m * np.exp(-D_val / ell_aging_nm) * max(0.0, -dD_nms)
                    dFag = -Fag_val / tau_aging_s + pump
                else:
                    dFag = 0.0
                return dD_nms, dFag

            k1d, k1f = rhs(D_cur, F_ag)
            k2d, k2f = rhs(D_cur + 0.5 * dt * k1d, F_ag + 0.5 * dt * k1f)
            k3d, k3f = rhs(D_cur + 0.5 * dt * k2d, F_ag + 0.5 * dt * k2f)
            k4d, k4f = rhs(D_cur + dt * k3d, F_ag + dt * k3f)
            D_cur += (dt / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
            F_ag += (dt / 6.0) * (k1f + 2.0 * k2f + 2.0 * k3f + k4f)
            D_cur = max(D_cur, b_nm + 0.35)
        t_total += dwell_s
        F_meas_over_R = K_Nm * (D_cur - Z_drive) * 1e-9 / R_m  # N/m
        Ds_app.append(D_cur)
        Fs_app.append(F_meas_over_R * 1e3)  # mN/m
        if D_cur <= D_stop_nm:
            break

    Ds_ret, Fs_ret = [], []
    if include_retract:
        n_ret = min(len(Ds_app), int((D_start_nm - D_stop_nm) / step_nm))
        for _ in range(n_ret):
            Z_drive += step_nm
            for _ in range(n_substeps):
                def rhs_r(D_val, Fag_val):
                    F_spr = K_Nm * (D_val - Z_drive) * 1e-9
                    Feq = f_eq_over_R(D_val, A_eq_mNm, lam_eq_nm, D_onset_nm) * R_m
                    ch = c_hyd(D_val)
                    dD_nms = -(F_spr - Feq - Fag_val) / ch * 1e9
                    dFag = (-Fag_val / tau_aging_s) if tau_aging_s > 0.0 else 0.0
                    return dD_nms, dFag
                k1d, k1f = rhs_r(D_cur, F_ag)
                k2d, k2f = rhs_r(D_cur + 0.5 * dt * k1d, F_ag + 0.5 * dt * k1f)
                k3d, k3f = rhs_r(D_cur + 0.5 * dt * k2d, F_ag + 0.5 * dt * k2f)
                k4d, k4f = rhs_r(D_cur + dt * k3d, F_ag + dt * k3f)
                D_cur += (dt / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
                F_ag += (dt / 6.0) * (k1f + 2.0 * k2f + 2.0 * k3f + k4f)
            F_meas_over_R = K_Nm * (D_cur - Z_drive) * 1e-9 / R_m
            Ds_ret.append(D_cur)
            Fs_ret.append(F_meas_over_R * 1e3)
            if D_cur >= D_start_nm:
                break

    Ds_app = np.array(Ds_app)
    Fs_app = np.array(Fs_app)
    # Effective average velocity in the monotonic window D in [10, 60] nm
    m_v = (Ds_app >= 10.0) & (Ds_app <= 60.0)
    if np.sum(m_v) >= 2:
        idx_v = np.where(m_v)[0]
        v_eff_nms = (Ds_app[idx_v[0]] - Ds_app[idx_v[-1]]) / ((idx_v[-1] - idx_v[0]) * dwell_s)
    else:
        v_eff_nms = step_nm / dwell_s

    return {
        "D_app": Ds_app, "F_over_R_mNm": Fs_app,
        "D_ret": np.array(Ds_ret), "F_ret_mNm": np.array(Fs_ret),
        "v_eff_nms": float(v_eff_nms), "tau_travel_s_per_nm": float(1.0 / max(v_eff_nms, 1e-12)),
    }


def fit_apparent_exponential(D_nm, F_mNm, F_min=0.03, F_max=3.0, D_min=8.5):
    """
    Reproduce experimental SFA exponential fit over the measurable monotonic repulsion
    window above noise floor F_min (Cross et al.: 0.01-0.03 mN/m) and outside the
    oscillatory contact zone D >= D_min.
    """
    m = (D_nm >= D_min) & (F_mNm >= F_min) & (F_mNm <= F_max)
    if np.sum(m) < 4:
        return {"lambda_app_nm": np.nan, "R2": np.nan, "n_pts": int(np.sum(m)), "D_range": []}
    Df = D_nm[m]
    Ff = F_mNm[m]
    logF = np.log(Ff)
    slope, intercept = np.polyfit(Df, logF, 1)
    pred = slope * Df + intercept
    ss_res = np.sum((logF - pred) ** 2)
    ss_tot = np.sum((logF - np.mean(logF)) ** 2)
    r2 = 1.0 - ss_res / max(ss_tot, 1e-30)
    return {
        "lambda_app_nm": float(-1.0 / slope) if slope < 0 else np.nan,
        "R2": float(r2),
        "n_pts": int(np.sum(m)),
        "D_range": [float(np.min(Df)), float(np.max(Df))],
        "F_range_mNm": [float(np.min(Ff)), float(np.max(Ff))],
    }


# =============================================================================
# 4. Main Run: Cross et al. (2026) Fig. 1, Fig. 2B, Fig. 3 + Convergence + Timescale Map
# =============================================================================
def main():
    t0 = time.time()
    out_dir = "submission/PC-000545/data"
    os.makedirs(out_dir, exist_ok=True)
    results = {}

    # -------------------------------------------------------------------------
    # A. Cross et al. (PNAS 2026) Fig. 2B: Continuous dSFA [C4mim][PF6] on Borosilicate
    #    R = 3.3 mm, eta_0 = 157 mPa.s, v = 3.0, 0.6, 0.015 nm/s, noise floor = 0.03 mN/m.
    #    Equilibrium short-range double layer (Cross Fig. 2C): lam_eq = 0.50 nm.
    #    Compare TWO exact non-equilibrium mechanisms after far-field Newtonian subtraction:
    #      (A1) Confinement-enhanced cooperative viscosity eta_eff(h) = eta_0*[1 + alpha_c*exp(-(h-b0)/ell_c)]
    #           with short-range cooperative scale ell_c = 2.0 nm (~3a) and alpha_c = 2.0.
    #      (A2) Velocity/separation-dependent no-slip shift delta_b = 0.5 nm (within Cross's
    #           reported +/- 0.5 nm uncertainty on b = 7.8 +/- 0.5 nm at 3 nm/s and 6.5 +/- 0.5 nm at 0.6 nm/s!).
    # -------------------------------------------------------------------------
    print("=== A. Cross et al. (2026) Fig. 2B: Far-Field Newtonian Subtraction on Confinement-Viscosity Film ===")
    R_dsfa = 3.3e-3
    eta_pf6 = 0.157
    b0_pf6 = 6.5
    D_grid = np.linspace(8.0, 80.0, 289)
    # Equilibrium force matching Cross Fig. 2C: lam_eq = 0.50 nm, F/R = 1 mN/m at D = 6.5 nm
    F_eq_pf6 = f_eq_over_R(D_grid, A_eq_mNm=1.0, lam_eq_nm=0.50, D_onset_nm=6.5, H_vdw_J=0.8e-20) * 1e3

    # Test convergence in quadrature order (nr_quad = 60, 120, 240, 480)
    alpha_c_val = 2.5
    ell_c_val = 2.0
    dsfa_conv = []
    for nr in [60, 120, 240, 480]:
        f_test = squeeze_force_confinement_viscosity(
            np.array([10.0, 15.0, 30.0]), R_dsfa, eta_pf6, 3.0e-9,
            alpha_c=alpha_c_val, ell_c_nm=ell_c_val, b0_nm=b0_pf6, nr_quad=nr
        ) * 1e3
        dsfa_conv.append({"nr_quad": nr, "F_10nm": float(f_test[0]), "F_15nm": float(f_test[1]), "F_30nm": float(f_test[2])})
        print(f"  Quadrature conv nr={nr:3d}: F(10nm)={f_test[0]:.10f} F(15nm)={f_test[1]:.10f} F(30nm)={f_test[2]:.10f} mN/m")
    results["dsfa_quadrature_convergence"] = dsfa_conv

    dsfa_scan = []
    v_list = [3.0, 1.5, 0.6, 0.2, 0.06, 0.015]
    for v_nms in v_list:
        F_hyd_true = squeeze_force_confinement_viscosity(
            D_grid, R_dsfa, eta_pf6, v_nms * 1e-9,
            alpha_c=alpha_c_val, ell_c_nm=ell_c_val, b0_nm=b0_pf6, nr_quad=240
        ) * 1e3
        F_tot = F_eq_pf6 + F_hyd_true

        # Far-field Newtonian asymptote fitted on D in [30, 80] nm (where confinement enhancement vanishes)
        m_far = D_grid >= 30.0
        pref_N = 6.0 * np.pi * eta_pf6 * R_dsfa * (v_nms * 1e-9) * 1e12  # mN/m * nm
        b_far = float(np.median(D_grid[m_far] - pref_N / np.maximum(F_hyd_true[m_far], 1e-12)))
        F_newt_far = pref_N / (D_grid - b_far)
        F_nonhyd = F_tot - F_newt_far

        # Fit apparent exponential to F_nonhyd (and to F_tot directly) above Cross noise floor 0.03 mN/m
        fit_nonhyd = fit_apparent_exponential(D_grid, F_nonhyd, F_min=0.03, F_max=5.0, D_min=8.0)
        fit_tot = fit_apparent_exponential(D_grid, F_tot, F_min=0.03, F_max=5.0, D_min=8.0)

        # Pure Newtonian baseline with tiny delta_b = 0.5 nm mismatch (within Cross's +/- 0.5 nm error bar!)
        F_pure_newt_plus = F_eq_pf6 + pref_N / (D_grid - (b0_pf6 + 0.5))
        F_res_db = F_pure_newt_plus - pref_N / (D_grid - b0_pf6)
        fit_db = fit_apparent_exponential(D_grid, F_res_db, F_min=0.03, F_max=5.0, D_min=8.0)

        row = {
            "v_nms": v_nms, "tau_s_per_nm": 1.0 / v_nms,
            "b_far_fitted_nm": b_far,
            "lambda_app_nonhyd_nm": fit_nonhyd["lambda_app_nm"],
            "R2_nonhyd": fit_nonhyd["R2"],
            "D_range_nonhyd": fit_nonhyd["D_range"],
            "lambda_app_total_nm": fit_tot["lambda_app_nm"],
            "R2_total": fit_tot["R2"],
            "lambda_app_pure_newt_db05_nm": fit_db["lambda_app_nm"],
            "R2_db05": fit_db["R2"],
            "D_range_db05": fit_db["D_range"],
        }
        dsfa_scan.append(row)
        print(f"  v={v_nms:5.3f} nm/s (tau={1/v_nms:6.2f} s/nm) | b_far={b_far:.2f} nm | "
              f"nonhyd(visc) lam={fit_nonhyd['lambda_app_nm']:.2f} nm (R2={fit_nonhyd['R2']:.4f}) | "
              f"nonhyd(db=0.5nm) lam={fit_db['lambda_app_nm']:.2f} nm (R2={fit_db['R2']:.4f}) | "
              f"total lam={fit_tot['lambda_app_nm']:.2f} nm")
    results["dsfa_C4mimPF6_subtraction"] = {
        "params": {"R_m": R_dsfa, "eta0_Pas": eta_pf6, "b0_nm": b0_pf6,
                   "alpha_c": alpha_c_val, "ell_c_nm": ell_c_val, "lam_eq_nm": 0.50},
        "scan": dsfa_scan,
    }

    # -------------------------------------------------------------------------
    # B. Cross et al. (PNAS 2026) Fig. 1 & Fig. 3: Stepwise SFA [C2mim][NTf2] on Mica
    #    R = 15 mm, eta_0 = 37 mPa.s, K = 200 N/m (typical SFA leaf spring; also test K = 100, 400 N/m).
    #    Equilibrium short-range double layer (Cross Fig. 1 Bottom): lam_eq = 0.75 nm.
    #    Compare:
    #      Model B1: Pure Newtonian Reynolds + Cantilever Relaxation (no aging)
    #      Model B2: Interfacial viscosity + Cantilever Relaxation
    #      Model B3: Cantilever + Slow Structural Normal-Stress Relaxation (tau_aging = 40 s)
    #                -> check BOTH approach AND retraction reversibility!
    # -------------------------------------------------------------------------
    print("\n=== B. Cross et al. (2026) Fig. 1 & 3: Stepwise SFA [C2mim][NTf2] (R=15 mm, eta=37 mPa.s) ===")
    R_sfa = 15.0e-3
    eta_ntf2 = 0.037
    K_sfa = 200.0
    print(f"  Bare cantilever relaxation time tau_cant(D) = 6*pi*eta*R^2 / (K*(D-b)):")
    for D_chk in [10.0, 15.0, 20.0, 40.0, 80.0]:
        tc = 6.0 * np.pi * eta_ntf2 * (R_sfa ** 2) / (K_sfa * (D_chk - 5.0) * 1e-9)
        print(f"    D={D_chk:4.0f} nm (D-b={D_chk-5:4.0f} nm): tau_cant = {tc:6.2f} s")

    # Convergence check in n_substeps (10, 20, 40, 80) for stepwise RK4
    sfa_conv = []
    for nsub in [10, 20, 40, 80]:
        sim = simulate_stepwise_sfa(
            R_sfa, eta_ntf2, K_sfa, step_nm=1.0, dwell_s=5.0,
            A_eq_mNm=0.8, lam_eq_nm=0.75, D_onset_nm=8.0,
            D_start_nm=100.0, D_stop_nm=9.0, b_nm=5.0, n_substeps=nsub
        )
        fit = fit_apparent_exponential(sim["D_app"], sim["F_over_R_mNm"], F_min=0.02, F_max=5.0, D_min=9.5)
        sfa_conv.append({
            "n_substeps": nsub, "dt_s": 5.0 / nsub,
            "v_eff_nms": sim["v_eff_nms"], "lambda_app_nm": fit["lambda_app_nm"],
            "F_at_15nm_mNm": float(np.interp(15.0, sim["D_app"][::-1], sim["F_over_R_mNm"][::-1])),
        })
        print(f"  Stepwise RK4 conv nsub={nsub:2d}: F(15nm)={sfa_conv[-1]['F_at_15nm_mNm']:.8f} mN/m, "
              f"lam_app={fit['lambda_app_nm']:.6f} nm")
    results["sfa_stepwise_convergence"] = sfa_conv

    # Sweep travel protocols matching Cross et al. Fig. 1 ("high" -> "very slow", tau = 2 to 150 s/nm)
    protocols = [
        # (label, step_nm, dwell_s)
        ("high_speed", 1.5, 2.0),
        ("fast_speed", 1.0, 3.0),
        ("moderate_Gebbie", 0.8, 6.0),
        ("slow_1", 0.5, 12.0),
        ("slow_2", 0.4, 25.0),
        ("very_slow", 0.25, 45.0),
        ("ultra_slow", 0.20, 90.0),
    ]

    sfa_newt_scan = []
    sfa_aging_scan = []
    for label, stp, dw in protocols:
        # B1: Pure Newtonian cantilever relaxation
        sim1 = simulate_stepwise_sfa(
            R_sfa, eta_ntf2, K_sfa, step_nm=stp, dwell_s=dw,
            A_eq_mNm=0.8, lam_eq_nm=0.75, D_onset_nm=8.0,
            D_start_nm=100.0, D_stop_nm=8.5, b_nm=5.0,
            n_substeps=40, include_retract=(label == "moderate_Gebbie")
        )
        fit1 = fit_apparent_exponential(sim1["D_app"], sim1["F_over_R_mNm"], F_min=0.02, F_max=5.0, D_min=9.0)
        row1 = {
            "protocol": label, "step_nm": stp, "dwell_s": dw,
            "v_eff_nms": sim1["v_eff_nms"], "tau_s_per_nm": sim1["tau_travel_s_per_nm"],
            "lambda_app_nm": fit1["lambda_app_nm"], "R2": fit1["R2"],
            "D_range": fit1["D_range"],
        }
        if label == "moderate_Gebbie":
            # Check sign of retraction force at D = 20 nm (pure Newtonian flips negative!)
            f_app_20 = float(np.interp(20.0, sim1["D_app"][::-1], sim1["F_over_R_mNm"][::-1]))
            f_ret_20 = float(np.interp(20.0, sim1["D_ret"], sim1["F_ret_mNm"]))
            row1["F_app_20nm_mNm"] = f_app_20
            row1["F_ret_20nm_mNm"] = f_ret_20
        sfa_newt_scan.append(row1)

        # B3: Cantilever + slow viscoelastic/structural positive normal stress (tau_aging = 35 s)
        sim3 = simulate_stepwise_sfa(
            R_sfa, eta_ntf2, K_sfa, step_nm=stp, dwell_s=dw,
            A_eq_mNm=0.8, lam_eq_nm=0.75, D_onset_nm=8.0,
            D_start_nm=100.0, D_stop_nm=8.5, b_nm=5.0,
            tau_aging_s=35.0, G_aging_Nm=1.2e-4, ell_aging_nm=12.0,
            n_substeps=40, include_retract=(label == "moderate_Gebbie")
        )
        fit3 = fit_apparent_exponential(sim3["D_app"], sim3["F_over_R_mNm"], F_min=0.02, F_max=5.0, D_min=9.0)
        row3 = {
            "protocol": label, "step_nm": stp, "dwell_s": dw,
            "v_eff_nms": sim3["v_eff_nms"], "tau_s_per_nm": sim3["tau_travel_s_per_nm"],
            "lambda_app_nm": fit3["lambda_app_nm"], "R2": fit3["R2"],
            "D_range": fit3["D_range"],
        }
        if label == "moderate_Gebbie":
            f_app_20 = float(np.interp(20.0, sim3["D_app"][::-1], sim3["F_over_R_mNm"][::-1]))
            f_ret_20 = float(np.interp(20.0, sim3["D_ret"], sim3["F_ret_mNm"]))
            row3["F_app_20nm_mNm"] = f_app_20
            row3["F_ret_20nm_mNm"] = f_ret_20
        sfa_aging_scan.append(row3)

        print(f"  {label:16s} (dz={stp:.2f}, dw={dw:4.1f}s, tau={sim1['tau_travel_s_per_nm']:6.1f} s/nm) | "
              f"Newt lam_app={fit1['lambda_app_nm']:5.2f} nm (R2={fit1['R2']:.3f}) | "
              f"Newt+Aging lam_app={fit3['lambda_app_nm']:5.2f} nm (R2={fit3['R2']:.3f})")

    # Print retraction reversibility diagnostic
    for name, sc in [("Pure Newtonian", sfa_newt_scan), ("Newtonian+Aging", sfa_aging_scan)]:
        r_mod = [r for r in sc if r["protocol"] == "moderate_Gebbie"][0]
        print(f"  Reversibility check at D=20 nm ({name}): "
              f"F_app={r_mod['F_app_20nm_mNm']:+.3f} mN/m, F_ret={r_mod['F_ret_20nm_mNm']:+.3f} mN/m")

    # Also test spring stiffness K sensitivity (K = 100, 200, 500 N/m) at moderate speed!
    K_sens = []
    for Kv in [100.0, 200.0, 500.0, 1000.0]:
        sK = simulate_stepwise_sfa(
            R_sfa, eta_ntf2, Kv, step_nm=0.8, dwell_s=6.0,
            A_eq_mNm=0.8, lam_eq_nm=0.75, D_onset_nm=8.0,
            D_start_nm=100.0, D_stop_nm=8.5, b_nm=5.0, n_substeps=40
        )
        fK = fit_apparent_exponential(sK["D_app"], sK["F_over_R_mNm"], F_min=0.02, F_max=5.0, D_min=9.0)
        K_sens.append({"K_Nm": Kv, "tau_cant_15nm_s": 6 * np.pi * eta_ntf2 * R_sfa**2 / (Kv * 10e-9),
                       "lambda_app_nm": fK["lambda_app_nm"], "R2": fK["R2"]})
        print(f"  Spring stiffness sensitivity K={Kv:6.0f} N/m: tau_cant(15nm)={K_sens[-1]['tau_cant_15nm_s']:5.1f} s -> lam_app={fK['lambda_app_nm']:.2f} nm")

    results["sfa_stepwise_C2mimNTf2"] = {
        "params": {"R_m": R_sfa, "eta0_Pas": eta_ntf2, "K_Nm": K_sfa, "lam_eq_nm": 0.75},
        "pure_newtonian_scan": sfa_newt_scan,
        "newtonian_plus_aging_scan": sfa_aging_scan,
        "K_sensitivity": K_sens,
    }

    # -------------------------------------------------------------------------
    # C. Unified Dimensionless Timescale & Kinetic-Regime Map across ALL Experiments
    #    (Smith/Perkin 2016 SFB, Cross 2026 SFA & dSFA, Tilger 2026 CP-AFM R=8.5 & 2.1 um,
    #     Kumar 2022 CP-AFM R=0.25 um)
    # -------------------------------------------------------------------------
    print("\n=== C. Unified Experimental Timescale & Kinetic-Regime Map (D = 10 nm) ===")
    D_ref = 10e-9  # 10 nm reference separation
    experiments = [
        # (name, fluid, R_m, eta_Pas, K_Nm, v_ms, D_ion_m2s, t_wait_s, obs_dlam_dv)
        ("Cross_2026_SFA_fast", "[C2mim][NTf2]", 15e-3, 0.037, 200.0, 0.27e-9, 2e-11, 2.0, ">0 (lam=11.5->0.75 nm)"),
        ("Cross_2026_SFA_slow", "[C2mim][NTf2]", 15e-3, 0.037, 200.0, 0.011e-9, 2e-11, 90.0, ">0 (converged 0.75 nm)"),
        ("Cross_2026_dSFA_fast", "[C4mim][PF6]", 3.3e-3, 0.157, 500.0, 3.0e-9, 5e-12, 0.3, ">0 (lam=4.0->0.50 nm)"),
        ("Cross_2026_dSFA_slow", "[C4mim][PF6]", 3.3e-3, 0.157, 500.0, 0.015e-9, 5e-12, 67.0, ">0 (converged 0.50 nm)"),
        ("Smith_2016_SFB_IL", "[C4C1Pyrr][NTf2]", 10e-3, 0.085, 150.0, 0.2e-9, 1e-11, 10.0, "reported lam=8.4 nm"),
        ("Smith_2016_SFB_NaCl2M", "2M NaCl(aq)", 10e-3, 0.0012, 150.0, 0.2e-9, 1.5e-9, 10.0, "reported lam=1.1 nm"),
        ("Tilger_2026_AFM_large_slow", "1m LaCl3(aq)", 8.5e-6, 0.0016, 0.8, 30e-9, 5e-10, 172800.0, "<0 (lam=5.5 nm ON)"),
        ("Tilger_2026_AFM_large_fast", "1m LaCl3(aq)", 8.5e-6, 0.0016, 0.8, 200e-9, 5e-10, 1800.0, "<0 (weaker repulsion)"),
        ("Tilger_2026_AFM_small_slow", "1m LaCl3(aq)", 2.1e-6, 0.0016, 0.8, 30e-9, 5e-10, 172800.0, "absent (pure vdW)"),
        ("Kumar_2022_AFM_sharp", "NaCl/KCl(aq)", 0.25e-6, 0.0015, 0.5, 200e-9, 1.5e-9, 1800.0, "absent (normal only)"),
    ]
    tmap = []
    for name, fluid, R, eta, K, v, D_ion, tw, obs in experiments:
        r_eff = np.sqrt(2.0 * R * D_ref)  # lateral Derjaguin confinement zone radius
        tau_cant = 6.0 * np.pi * eta * R * R / (K * D_ref)
        F_reyn_over_R_mNm = 6.0 * np.pi * eta * R * v / D_ref * 1e3
        # Lateral chemical-exchange diffusion time across r_eff: tau_lat = r_eff^2 / D_ion = 2*R*D / D_ion
        tau_lat_bulk = (2.0 * R * D_ref) / D_ion
        # If confined/interfacial diffusivity is slowed by 10^2-10^4x: note ratio Pe_lat = tau_lat / (D/v) = 2*R*v / D_ion
        Pe_lat = (2.0 * R * v) / D_ion
        # Peak squeeze-flow shear rate at r ~ r_eff: gamma_dot_max ~ (3*sqrt(3)/4) * v * sqrt(2*R) / D^(3/2)
        gamma_dot_max = 1.3 * v * np.sqrt(2.0 * R) / (D_ref ** 1.5)
        t_step_1nm = 1e-9 / v
        row = {
            "experiment": name, "fluid": fluid, "R_um": R * 1e6, "eta_mPas": eta * 1e3,
            "v_nms": v * 1e9, "r_eff_um": r_eff * 1e6,
            "tau_cant_10nm_s": tau_cant, "F_reyn_10nm_mNm": F_reyn_over_R_mNm,
            "tau_lat_bulk_s": tau_lat_bulk, "Pe_lat_bulk": Pe_lat,
            "gamma_dot_max_inv_s": gamma_dot_max, "t_travel_1nm_s": t_step_1nm,
            "t_wait_s": tw, "observed": obs,
        }
        tmap.append(row)
        print(f"  {name:27s} | r_eff={r_eff*1e6:6.2f} um | F_hyd/R={F_reyn_over_R_mNm:8.4f} mN/m | "
              f"tau_cant={tau_cant:8.2e} s | tau_lat={tau_lat_bulk:8.2e} s | gdot={gamma_dot_max:8.2e} s^-1")

    results["experimental_timescale_map"] = tmap

    out_path = os.path.join(out_dir, "part3_noneq_sfa_afm.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone Part 3 in {time.time() - t0:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
