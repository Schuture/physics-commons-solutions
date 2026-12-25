"""
Module 2: Audit of PRX 15, 021042's 3D nucleation barrier and exact finite-T /
finite-frequency comparison of candidate atomic nucleation pathways in Pca2_1 HfO2.

Pathways compared:
  1. Homogeneous 3D Pbcn-bounded ellipsoid (exact Wulff vs PRX Eq. 5)
  2. Heterogeneous electrode-interface 3D half-ellipsoid (with wetting factor)
  3. CPL-confined half-prolate elliptical cylinder / platelet (t = b/2, b, n*b/2):
     (3a) Pbcn-bounded (sigma_e = +18.4 meV/A^2)
     (3b) Pbca-bounded (sigma_e = -1.1..-2.6 meV/A^2, Fan-Zhu-Liu 2025 Table 2)
          with simple vs complex CDW edge energy (Zhou & Rappe PNAS 2025)
  4. Pre-existing 180 deg wall-seeded 2D nucleation:
     (4a) Simple wall (Pbcn/PO/T, sigma_CDW = 0.39 J/m^2 = 24.34 meV/A^2)
     (4b) Complex wall (Pbca, sigma_CDW = 1.47 J/m^2 = 91.75 meV/A^2)
  5. Finite-thickness (d) bounded cylinder/ellipsoid with Dawber imperfect-screening
     depolarization correction, compared directly against digitized experimental
     E_c(d) data (4.5 - 60 nm) from arXiv:2403.09426v3.
"""

import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

E_CHG = 1.602176634e-19
KB_EV = 8.617333262e-5
EPS0 = 8.8541878128e-12
UNIT_PS_E = 1e8 / (E_CHG * 1e30)  # (C/m^2)*(MV/cm) -> eV / A^3

A_LAT = 5.266  # A (CPL)
B_LAT = 5.047  # A (APSL, 180 deg DW normal)
C_LAT = 5.077  # A (polar axis z)
COS_111_001 = 0.583

def Ps_of_T(T, Ps0=0.52, Tc=900.0):
    return Ps0 * math.sqrt(max(0.0, 1.0 - T / Tc))

# ---------- 1. Exact 3D anisotropic Wulff vs PRX 15, 021042 Eq. (5) ----------
def dU_3d_exact_wulff(E_MVcm, sigx_eVA2, sigz_eVA2, T=300.0, Ps0=0.52, Tc=900.0):
    """Exact Wulff saddle for dU = -2*Ps*E*V + int sigma(n) dS with sigma(n)=sqrt(sx^2(nx^2+ny^2)+sz^2 nz^2)."""
    PsE = Ps_of_T(T, Ps0, Tc) * UNIT_PS_E * E_MVcm  # eV / A^3
    ax = sigx_eVA2 / PsE
    az = sigz_eVA2 / PsE
    V = (4.0 * math.pi / 3.0) * ax**2 * az
    dU_star = (4.0 * math.pi / 3.0) * (sigx_eVA2**2 * sigz_eVA2) / (PsE**2)
    return {"lx_nm": 2 * ax / 10.0, "lz_nm": 2 * az / 10.0, "V_nm3": V / 1000.0,
            "dU_star_eV": dU_star, "dU_star_kBT": dU_star / (KB_EV * T)}

def dU_3d_prx_eq5(E_MVcm, sigx_eVA2, sigz_eVA2, T=300.0, Ps0=0.52, Tc=900.0):
    """Numerical saddle of PRX 15, 021042 Eq. (5) as literally written."""
    PsE = Ps_of_T(T, Ps0, Tc) * UNIT_PS_E * E_MVcm
    def B_of_ar(ar):
        # lx = 1, lz = ar
        def integ(th):
            lth = ar / math.sqrt(math.cos(th)**2 + (ar * math.sin(th))**2)
            return sigx_eVA2 * math.sqrt(math.sin(th)**2 + (sigz_eVA2 / sigx_eVA2)**2 * math.cos(th)**2) * (lth / 2.0)**2 * math.sin(th)
        return 2.0 * math.pi * quad(integ, 0.0, math.pi, epsabs=1e-12, epsrel=1e-10)[0]
    def saddle_for_ar(ar):
        A = (math.pi / 3.0) * ar * PsE
        B = B_of_ar(ar)
        lx = 2.0 * B / (3.0 * A)
        dU = 4.0 * B**3 / (27.0 * A**2)
        return dU, lx, ar * lx
    res = minimize_scalar(lambda ar: saddle_for_ar(ar)[0], bounds=(0.5, 6.0), method="bounded")
    dU, lx, lz = saddle_for_ar(float(res.x))
    return {"lx_nm": lx / 10.0, "lz_nm": lz / 10.0, "ar": float(res.x),
            "dU_star_eV": dU, "dU_star_kBT": dU / (KB_EV * T)}

def audit_prx15_3d_barrier():
    """
    Show directly from PRX 15, 021042's own reported critical nucleus at 300 K, E=2.5 MV/cm
    (lx*=3.4 nm, lz*=7.2 nm) that Delta U_nuc* = Ps(T)*E*V* = 28.9-35.4 eV >> kBT!
    Also tabulate along the PRX geometric curve E_[111] * d = 30 MV/cm*nm.
    """
    lx_A, lz_A, E0 = 34.0, 72.0, 2.5
    V_A3 = (math.pi / 6.0) * lx_A**2 * lz_A
    rows_Ps = []
    for label, Ps_eff in [("Ps(300K, Tc=900K)=0.425", Ps_of_T(300.0, 0.52)),
                          ("Ps(0K)=0.52 (SI)", 0.52),
                          ("Ps(0K)=0.70 (SA, Wu2023)", 0.70)]:
        dU_star = Ps_eff * UNIT_PS_E * E0 * V_A3  # exact Euler saddle: 0.5 * |dU_V| = Ps*E*V
        rows_Ps.append({
            "case": label, "Ps_Cm2": round(Ps_eff, 4), "V_nm3": round(V_A3 / 1000.0, 3),
            "dU_star_eV": round(dU_star, 2), "dU_star_kBT": round(dU_star / (KB_EV * 300.0), 1),
            "log10_tau_s": round(dU_star / (KB_EV * 300.0 * math.log(10)) - 13.0, 1),
        })

    # Match sigma_x, sigma_z to PRX 3D nucleus (lx*=3.4, lz*=7.2 at E=2.5, 300 K)
    Ps300 = Ps_of_T(300.0, 0.52)
    sigx_fit = (lx_A / 2.0) * Ps300 * UNIT_PS_E * E0  # eV / A^2
    sigz_fit = (lz_A / 2.0) * Ps300 * UNIT_PS_E * E0  # eV / A^2
    w_check = dU_3d_exact_wulff(2.5, sigx_fit, sigz_fit, 300.0)
    p5_check = dU_3d_prx_eq5(2.5, sigx_fit, sigz_fit, 300.0)

    # Also test independent DFT inputs: sigma_x(T)=sigma_Pbcn(0)*(1-T/Tc)=12.5 meV/A^2, sigma_z=simple CDW 24.34 meV/A^2
    sx_dft = 0.0188 * (1.0 - 300.0 / 900.0)
    sz_dft = 0.02434
    w_dft = dU_3d_exact_wulff(2.5, sx_dft, sz_dft, 300.0)

    # Along PRX geometric curve E_[111] * d = 30.0 MV/cm*nm => E_[001] = cos_111_001 * 30.0 / d
    curve_rows = []
    for d_nm in [5.0, 7.2, 10.0, 15.0, 20.0, 60.0]:
        E111 = 30.0 / d_nm
        E001 = E111 * COS_111_001
        w = dU_3d_exact_wulff(E001, sigx_fit, sigz_fit, 300.0)
        # Field actually needed for dU* = 35 kBT (~0.90 eV) in homogeneous 3D bulk
        E001_kin = brentq(lambda E: dU_3d_exact_wulff(E, sigx_fit, sigz_fit, 300.0)["dU_star_kBT"] - 35.0, 0.5, 40.0)
        curve_rows.append({
            "d_nm": d_nm, "E111_geom_MVcm": round(E111, 2), "E001_geom_MVcm": round(E001, 2),
            "lz_nm": round(w["lz_nm"], 2), "dU_star_eV": round(w["dU_star_eV"], 2),
            "dU_star_kBT": round(w["dU_star_kBT"], 0),
            "dU_star_half_ellip_eV": round(0.5 * w["dU_star_eV"], 2),
            "E001_for_35kBT_MVcm": round(E001_kin, 2),
        })

    return {
        "PRX_MD_nucleus_300K_2p5MVcm": rows_Ps,
        "inferred_sigx_meVA2": round(sigx_fit * 1e3, 2),
        "inferred_sigz_meVA2": round(sigz_fit * 1e3, 2),
        "exact_Wulff_at_inferred": w_check,
        "PRX_eq5_at_inferred": p5_check,
        "independent_DFT_check_sx12p5_sz24p3": w_dft,
        "geometric_curve_barriers": curve_rows,
    }

# ---------- 2. CPL-confined elliptical platelet (t = n * b/2), finite T & d ----------
def dU_platelet_saddle(E_MVcm, t_A, sig_e_eVA2, sigx_eVA2, sigz_eVA2, T=300.0, Ps0=0.52, Tc=900.0,
                       half_at_electrode=True, d_nm=None, include_landauer=False, eps_r=30.0):
    """
    Exact variational saddle for a (half-)elliptical cylinder platelet of thickness t_A (along b/APSL),
    semi-axes a_x (along a/CPL) and a_z (along c/polar).
    Note: for a half-ellipse at an electrode (z >= 0), the two flat faces have total area 2*(pi*ax*az/2) = pi*ax*az,
    volume V = (pi/2)*ax*az*t, and curved lateral edge area S_edge = t * int_0^pi sqrt(sx^2 az^2 cos^2 + sz^2 ax^2 sin^2)/bar_s.
    If include_landauer=True, adds Landauer (1957) / Koduru-Gupta (2025) inhomogeneous field energy
    U_i = Ps^2 ax^2 t / (4 eps0 eps_r) (converted to eV), using l >> r form.
    If d_nm is finite and az* > d (or 2*az* > d for bulk), evaluates the thickness-constrained saddle at az = d.
    """
    Ps = Ps_of_T(T, Ps0, Tc)
    PsE = Ps * UNIT_PS_E * E_MVcm  # eV / A^3
    drive = PsE * t_A - sig_e_eVA2  # eV / A^2 (positive means growth is favorable)
    if drive <= 0.0:
        return {"growable": False, "drive_eVA2": float(drive), "dU_star_eV": float("inf"),
                "ax_nm": float("inf"), "az_nm": float("inf"), "V_nm3": float("inf")}

    fac = 0.5 if half_at_electrode else 1.0
    if not include_landauer:
        # Exact Wulff closed form for 2D ellipse:
        # U_full = -drive * pi*ax*az + 2*pi*t*sqrt(sx*sz)*sqrt(ax*az)  at ax/az = sx/sz
        ax_A = t_A * sigx_eVA2 / drive
        az_A = t_A * sigz_eVA2 / drive
        if d_nm is not None:
            d_A = d_nm * 10.0
            z_cap = d_A if half_at_electrode else 0.5 * d_A
            if az_A > z_cap:
                # Constrained vertical extent az = z_cap: maximize U wrt ax? No, once it hits opposite electrode,
                # top face charge is compensated (removes top edge penalty ~ 0.5*sz? Keep exact conservative upper bound
                # by evaluating dU at az = z_cap, ax = argmax U(ax, z_cap)).
                # Exact U(ax, z_cap) = fac * ( -drive * pi * ax * z_cap + 2 * t * int_0^pi sqrt(sx^2 z_cap^2 cos^2 + sz^2 ax^2 sin^2) dphi )
                # For simplicity maximize numerically wrt ax > 0
                def u_of_ax(ax):
                    edge = quad(lambda p: math.sqrt((sigx_eVA2 * z_cap * math.cos(p))**2 + (sigz_eVA2 * ax * math.sin(p))**2),
                                0.0, math.pi, epsabs=1e-10, epsrel=1e-8)[0]
                    return fac * (-drive * math.pi * ax * z_cap + 2.0 * t_A * edge)
                res = minimize_scalar(lambda x: -u_of_ax(x), bounds=(0.5, max(50.0, 5.0 * ax_A)), method="bounded")
                ax_A = float(res.x)
                az_A = z_cap
                dU_star = float(-res.fun)
                V_A3 = fac * math.pi * ax_A * az_A * t_A
                return {"growable": True, "capped_by_d": True, "drive_eVA2": float(drive),
                        "ax_nm": ax_A / 10.0, "az_nm": az_A / 10.0, "V_nm3": V_A3 / 1000.0,
                        "dU_star_eV": dU_star, "dU_star_kBT": dU_star / (KB_EV * T)}
        dU_star = fac * math.pi * sigx_eVA2 * sigz_eVA2 * t_A**2 / drive
        V_A3 = fac * math.pi * ax_A * az_A * t_A
        return {"growable": True, "capped_by_d": False, "drive_eVA2": float(drive),
                "ax_nm": ax_A / 10.0, "az_nm": az_A / 10.0, "V_nm3": V_A3 / 1000.0,
                "dU_star_eV": dU_star, "dU_star_kBT": dU_star / (KB_EV * T)}
    else:
        # Include Landauer depolarization term: c_dep * ax^2, where c_dep = Ps^2 * t / (4 eps0 eps_r) in eV/A^2
        # Convert J/m^3 * m^3: (C/m^2)^2 / (F/m) * A^3 -> eV: 1e-30 / E_CHG
        c_dep = (Ps**2 * t_A / (4.0 * EPS0 * eps_r)) * (1e-30 / E_CHG)  # eV / A^2
        # U(ax, az) = -drive * pi * ax * az + c_dep * ax^2 + 2 * t * int_0^pi sqrt(...) dphi (half ellipse)
        # Note: if half-ellipse hits opposite electrode (az = d), Koduru-Gupta gives:
        # U(r, l) = -2 Ps E (pi/2 r l t) + 2 sig_e (pi/2 r l) + (7*pi/11) sig_c t l + c_dep r^2
        # Here we compute the exact 2D saddle on 0 < az <= d (max wrt az, min? no, saddle is min in r for fixed l, max in l? Check!)
        # For fixed l=d: dU/dr = -drive*pi*d + 2*c_dep*r = 0 => r_min = drive*pi*d/(2*c_dep) (energy MINIMUM along r!)
        # Check sign! As r increases from 0 at fixed l=d, U drops linearly from +(edge) down to U_min at r_min, then rises!
        # The saddle for nucleation at l=d with Koduru-Gupta criterion U_min <= 0 gives E_c ~ d^(-1/2)!
        b_kg = (7.0 * math.pi / 11.0) * sigx_eVA2 * t_A
        a_kg = math.pi * drive
        if d_nm is None:
            return {"growable": False, "note": "Need d_nm for Landauer half-cylinder"}
        d_A = d_nm * 10.0
        r_M = a_kg * d_A / (2.0 * c_dep)
        U_M = b_kg * d_A - c_dep * r_M**2
        # Critical field where U_M = 0: a_kg_c = 2*sqrt(c_dep * b_kg / d_A)
        Ec_kg = (2.0 * math.sqrt(c_dep * b_kg / d_A) / math.pi + sig_e_eVA2) / (Ps * UNIT_PS_E * t_A)
        return {"growable": bool(U_M <= 0), "Ec_KG_MVcm": float(Ec_kg),
                "r_M_nm": float(r_M / 10.0), "U_M_eV": float(U_M), "c_dep_eVA2": float(c_dep)}

# ---------- 3. Compare ALL candidate pathways' kinetic E_c(d, T, f) ----------
def kinetic_Ec_for_pathway(barrier_fn, target_kBT, E_lo=0.05, E_hi=30.0):
    def g(E):
        b = barrier_fn(E)
        if not np.isfinite(b):
            return 1e9
        return b - target_kBT
    glo, ghi = g(E_lo), g(E_hi)
    if glo <= 0:
        return E_lo
    if ghi >= 0:
        return float("nan")
    return float(brentq(g, E_lo, E_hi, xtol=1e-5))

def compare_all_pathways():
    # Target barrier for switching at 300 K, f = 1 kHz (tau = 0.25 ms), grain area (20 nm)^2, nu0 = 1e12 s^-1
    # Typical site count N_sites ~ 10^3 - 10^5 => ln(nu0 * N_sites * tau) ~ ln(1e12 * 1e4 * 2.5e-4) = 28.5
    # Test sensitivity across target_kBT in [25, 30, 35]
    T = 300.0
    fT_sig = 1.0 - T / 900.0  # 2/3 softening benchmark vs unsoftened 0K values
    sx_prx = 0.0188
    sz_simple = 0.02434  # Zhou & Rappe PNAS 2025 simple CDW = 0.39 J/m^2
    sz_complex = 0.09175 # Zhou & Rappe PNAS 2025 complex Pbca CDW = 1.47 J/m^2
    sig_pbcn = 0.0184
    sig_pbca_pbe = -0.0011
    sig_pbca_pbesol = -0.0023
    sig_pbca_lda = -0.0026

    target = 30.0  # ~0.776 eV at 300 K (f ~ 1 kHz, N_sites ~ 4e4, nu0 ~ 1e12 Hz)
    pathways = {}

    # 1. Homogeneous 3D Pbcn ellipsoid (softened to match PRX MD nucleus)
    pathways["1_bulk_3D_Pbcn_soft"] = {
        "E001_kBT30_MVcm": kinetic_Ec_for_pathway(
            lambda E: dU_3d_exact_wulff(E, 0.01129, 0.02391, T)["dU_star_kBT"], target),
        "E001_kBT30_0Ksig_MVcm": kinetic_Ec_for_pathway(
            lambda E: dU_3d_exact_wulff(E, sx_prx, sz_simple, T)["dU_star_kBT"], target),
        "dU_at_2p5_eV": dU_3d_exact_wulff(2.5, 0.01129, 0.02391, T)["dU_star_eV"],
        "dU_at_4p0_eV": dU_3d_exact_wulff(4.0, 0.01129, 0.02391, T)["dU_star_eV"],
    }

    # 2. Heterogeneous electrode 3D half-ellipsoid (theta_c = 90 deg)
    pathways["2_electrode_3D_half_90deg"] = {
        "E001_kBT30_MVcm": kinetic_Ec_for_pathway(
            lambda E: 0.5 * dU_3d_exact_wulff(E, 0.01129, 0.02391, T)["dU_star_kBT"], target),
        "dU_at_2p5_eV": 0.5 * dU_3d_exact_wulff(2.5, 0.01129, 0.02391, T)["dU_star_eV"],
        "dU_at_4p0_eV": 0.5 * dU_3d_exact_wulff(4.0, 0.01129, 0.02391, T)["dU_star_eV"],
    }
    # Effective wetting factor / angle needed to hit 30 kBT at E001 = 2.0 MV/cm (~E111 = 3.4 MV/cm, 7 nm film)
    dU3d_2 = dU_3d_exact_wulff(2.0, 0.01129, 0.02391, T)["dU_star_kBT"]
    phi_req = target / dU3d_2
    theta_deg = math.degrees(brentq(lambda th: 0.25 * (2 + math.cos(th)) * (1 - math.cos(th))**2 - phi_req, 0.01, math.pi))
    pathways["2_electrode_wetting_for_2MVcm"] = {"phi_req": round(phi_req, 4), "theta_c_deg": round(theta_deg, 1)}

    # 3a. Single-polar-layer (t = b/2) Pbcn-bounded platelet (half at electrode)
    pathways["3a_platelet_b2_Pbcn_bound"] = {
        "min_E001_to_grow_MVcm": round(sig_pbcn / (Ps_of_T(T) * UNIT_PS_E * (B_LAT / 2.0)), 2),
        "note": "Needs >27 MV/cm to overcome +18.4 meV/A^2 Pbcn face cost; single-layer Pbcn-bounded nucleation is forbidden!"
    }

    # 3b. Pbca-bounded single polar/unit-cell platelet (t = b = 5.047 A, since Pbca flips Tx across b!)
    for label, se, sz in [
        ("3b_Pbca_1uc_complexCDW_PBE", sig_pbca_pbe, sz_complex),
        ("3b_Pbca_1uc_complexCDW_LDA", sig_pbca_lda, sz_complex),
        ("3b_Pbca_1uc_simpleCDW_PBE", sig_pbca_pbe, sz_simple),
        ("3b_Pbca_b2_simpleCDW_PBE", sig_pbca_pbe, sz_simple),
    ]:
        t_A = B_LAT / 2.0 if "b2" in label else B_LAT
        sx = sx_prx * fT_sig  # softened 12.5 meV/A^2; also check 0K below
        Ec_k = kinetic_Ec_for_pathway(
            lambda E, t=t_A, se=se, sz=sz: dU_platelet_saddle(E, t, se, sx, sz, T)["dU_star_kBT"], target)
        s25 = dU_platelet_saddle(2.5, t_A, se, sx, sz, T)
        s40 = dU_platelet_saddle(4.0, t_A, se, sx, sz, T)
        pathways[label] = {
            "t_A": round(t_A, 3), "sigma_e_meVA2": round(se * 1e3, 2),
            "sigma_x_meVA2": round(sx * 1e3, 2), "sigma_z_meVA2": round(sz * 1e3, 2),
            "E001_kBT30_MVcm": round(Ec_k, 3),
            "E111_kBT30_MVcm": round(Ec_k / COS_111_001, 3),
            "dU_at_2p5_eV": round(s25["dU_star_eV"], 3),
            "V_at_2p5_nm3": round(s25["V_nm3"], 3),
            "dU_at_4p0_eV": round(s40["dU_star_eV"], 3),
        }

    # 3c. Thickness optimality check: n = 1, 2, 3, 4, 6, 10 unit cells of Pbca-bounded platelet
    n_opt = []
    for n in [1, 2, 3, 4, 6, 10]:
        s = dU_platelet_saddle(2.5, n * B_LAT, sig_pbca_pbe, sx_prx * fT_sig, sz_complex, T)
        n_opt.append({"n_uc": n, "t_nm": round(n * B_LAT / 10.0, 3), "dU_star_eV": round(s["dU_star_eV"], 2)})
    pathways["3c_Pbca_optimal_thickness_n_at_2p5MVcm"] = n_opt

    # 4. Pre-existing 180 deg wall-seeded 2D nucleation (sigma_e = 0, t = b/2, half-ellipse at electrode)
    for label, sz, t_A in [
        ("4a_wall_seeded_simple_b2", sz_simple, B_LAT / 2.0),
        ("4b_wall_seeded_complex_Pbca_b2", sz_complex, B_LAT / 2.0),
        ("4c_wall_seeded_complex_Pbca_b", sz_complex, B_LAT),
        ("4d_wall_seeded_simple_b_2hop", sz_simple, B_LAT),
    ]:
        sx = sx_prx * fT_sig
        Ec_k = kinetic_Ec_for_pathway(
            lambda E, t=t_A, sz=sz: dU_platelet_saddle(E, t, 0.0, sx, sz, T)["dU_star_kBT"], target)
        s15 = dU_platelet_saddle(1.5, t_A, 0.0, sx, sz, T)
        s05 = dU_platelet_saddle(0.5, t_A, 0.0, sx, sz, T)
        pathways[label] = {
            "t_A": round(t_A, 3), "sigma_z_meVA2": round(sz * 1e3, 2),
            "E001_kBT30_MVcm": round(Ec_k, 3),
            "E111_kBT30_MVcm": round(Ec_k / COS_111_001, 3),
            "dU_at_1p5_eV": round(s15["dU_star_eV"], 3),
            "dU_at_0p5_eV": round(s05["dU_star_eV"], 3),
            "lz_at_1p5_nm": round(s15["az_nm"], 2),
        }

    # Note: Also check Zhou & Rappe (PNAS 2025) exact numbers (20 nm vs 5 nm at 1.5 MV/cm)!
    # With rectangle, t=b/2, bulk-wall (full ellipse), sz=91.75 vs 24.34 meV/A^2:
    zr_check = {
        "ratio_complex_to_simple_CDW": round(sz_complex / sz_simple, 2),
        "ratio_dU_star_and_Ec": round(sz_complex / sz_simple, 2),
        "complex_lz_at_1p5_nm_full_b": round(dU_platelet_saddle(1.5, B_LAT, 0.0, sx_prx, sz_complex, T, half_at_electrode=False)["az_nm"] * 2, 1),
        "simple_lz_at_1p5_nm_full_b": round(dU_platelet_saddle(1.5, B_LAT, 0.0, sx_prx, sz_simple, T, half_at_electrode=False)["az_nm"] * 2, 1),
    }
    pathways["4_ZhouRappe2025_consistency"] = zr_check

    return pathways

# ---------- 4. Confront thickness-scaling models against digitized expt E_c(d) ----------
def fit_thickness_scaling(dig_path="submission/PC-002639/prx15_digitized.json"):
    d = json.load(open(dig_path))
    # Combine ALL epitaxial HZO / La:HZO / La:HfO2 datasets + 20/60 nm superlattices
    pts = []
    for key in ["sd_lgd_d_HZO_this_work", "sd_lgd_d_La_HfO2_red_sq",
                "sd_lgd_d_HZO_YSZ_Si_orange", "sd_lgd_d_La_HZO_STO_green"]:
        for x, y in d[key]:
            pts.append((float(x), float(y), key.replace("sd_lgd_d_", "")))
    pts_no_sl = np.array([(x, y) for x, y, _ in pts])
    pts_all = np.array([(x, y) for x, y, _ in pts] + d["superlattice_hfo2_zro2_3uc"])

    def fit_pow(arr, alpha):
        xs, ys = arr[:, 0], arr[:, 1]
        c = float(np.sum(ys * xs**(-alpha)) / np.sum(xs**(-2 * alpha)))
        pred = c * xs**(-alpha)
        rmse = float(np.sqrt(np.mean((ys - pred)**2)))
        return {"c": round(c, 3), "rmse_MVcm": round(rmse, 3), "max_err_MVcm": round(float(np.max(np.abs(ys - pred))), 3)}

    def fit_free_pow(arr):
        xs, ys = arr[:, 0], arr[:, 1]
        sl, ic = np.polyfit(np.log(xs), np.log(ys), 1)
        pred = np.exp(ic) * xs**sl
        rmse = float(np.sqrt(np.mean((ys - pred)**2)))
        return {"alpha": round(float(-sl), 3), "c": round(float(np.exp(ic)), 3), "rmse_MVcm": round(rmse, 3)}

    def fit_depol_pow(arr, alpha, ls_m=5e-12, Ps=0.50, eps_f=30.0):
        # E_meas = (E_int(d) * (d + 2*ls*eps_f) - 2*Ps*ls/eps0) / d, with E_int(d) = c * d^(-alpha)
        xs = arr[:, 0] * 1e-9  # m
        ys = arr[:, 1] * 1e8   # V/m
        V_dep = 2.0 * Ps * ls_m / EPS0
        # Invert: E_int = (ys*xs + V_dep) / (xs + 2*ls*eps_f)
        E_int_MV = (ys * xs + V_dep) / (xs + 2.0 * ls_m * eps_f) / 1e8
        d_nm = arr[:, 0]
        c = float(np.sum(E_int_MV * d_nm**(-alpha)) / np.sum(d_nm**(-2 * alpha)))
        pred = ((c * 1e8 * d_nm**(-alpha)) * (xs + 2.0 * ls_m * eps_f) - V_dep) / xs / 1e8
        rmse = float(np.sqrt(np.mean((arr[:, 1] - pred)**2)))
        return {"c": round(c, 3), "rmse_MVcm": round(rmse, 3), "ls_pm": round(ls_m * 1e12, 1)}

    # Also test kinetic Koduru-Gupta cylinder with Dawber screening!
    res = {}
    for name, arr in [("thin_4p5_to_18nm", pts_no_sl), ("full_4p5_to_60nm_incl_SL", pts_all)]:
        res[name] = {
            "n_points": int(len(arr)),
            "free_power_law": fit_free_pow(arr),
            "PRX_d_m1": fit_pow(arr, 1.0),
            "JKD_d_m23": fit_pow(arr, 2.0 / 3.0),
            "KG_d_m12": fit_pow(arr, 0.5),
            "PRX_d_m1_depol_ls2pm": fit_depol_pow(arr, 1.0, 2e-12),
            "PRX_d_m1_depol_ls5pm": fit_depol_pow(arr, 1.0, 5e-12),
            "KG_d_m12_depol_ls2pm": fit_depol_pow(arr, 0.5, 2e-12),
            "JKD_d_m23_depol_ls2pm": fit_depol_pow(arr, 2.0 / 3.0, 2e-12),
        }
    return res

if __name__ == "__main__":
    a3 = audit_prx15_3d_barrier()
    print("=== 1. PRX 15, 021042 3D NUCLEATION BARRIER AUDIT ===")
    for r in a3["PRX_MD_nucleus_300K_2p5MVcm"]:
        print(" ", r)
    print(f"Inferred sigma_x={a3['inferred_sigx_meVA2']} meV/A^2, sigma_z={a3['inferred_sigz_meVA2']} meV/A^2")
    print("Exact Wulff check:", a3["exact_Wulff_at_inferred"])
    print("PRX Eq.(5) check :", a3["PRX_eq5_at_inferred"])
    print("Indep DFT check  :", a3["independent_DFT_check_sx12p5_sz24p3"])
    print("Geometric curve E_[111]*d = 30 MV/cm*nm:")
    for r in a3["geometric_curve_barriers"]:
        print(" ", r)

    print("\n=== 2. ALL CANDIDATE NUCLEATION PATHWAYS (300 K, target=30 kBT = 0.776 eV) ===")
    pw = compare_all_pathways()
    for k, v in pw.items():
        print(f"  {k}: {v}")

    print("\n=== 3. EXPERIMENTAL E_c(d) SCALING FIT (4.5-18 nm & 4.5-60 nm) ===")
    sc = fit_thickness_scaling()
    for k, v in sc.items():
        print(f"  [{k}]")
        for m, mv in v.items():
            print(f"    {m:24s}: {mv}")

    out = {"audit_3d_barrier": a3, "pathways": pw, "thickness_scaling": sc}
    with open("submission/PC-002639/results_nucleation.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-002639/results_nucleation.json")
