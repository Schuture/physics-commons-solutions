#!/usr/bin/env python3
"""
Step 2b for PC-015722:
  All-electron PySCF 2.15.1 (UKS/PBE0, x2c-tzvpall, density fitting, 1 core)
  calibration of isotropic Fermi-contact hyperfine coupling constants A_m^FC(R, r, theta)
  and electric dipole moment d(R, r, theta) for 40K87Rb2, compared directly against:
    - Free 87Rb (exp: 3417.34 MHz) and 40K (exp: -285.73 MHz) atomic A_FC
    - Jachymski, Gronowski, Tomza (2022) arXiv:2110.07501 (>1 GHz drop / >1 GHz Rb / hundreds MHz K)
    - Kendrick et al. (2026) OSTI 3029235 Table 1 stationary geometries (C2v min, bent min, CI min)
    - Our 2x2 DIM valence-bond spin-population model p_m * A_FC^atom (for trajectory ACF calibration!)

Run with: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 step2b_pyscf_hyperfine_calib.py
"""

import json
import math
import os
import time
import numpy as np
from pyscf import gto, dft

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")

# Constants for exact nonrelativistic Fermi-contact formula:
#   A_FC [MHz] = (2*pi/3) * alpha^2 * g_e * g_I * (m_e/m_p) * (Eh/h) * rho_s(R_nuc) [a0^-3]
# Check: mu_0 = 4*pi*alpha^2 (in a.u.), mu_B = 1/2, mu_N = (m_e/m_p)/2,
#   (2/3) * mu_0 * g_e * mu_B * g_I * mu_N = (2*pi/3) * alpha^2 * g_e * g_I * (m_e/m_p).
ALPHA = 1.0 / 137.035999084
G_E = 2.00231930436256
MP_ME = 1836.15267343
EH_MHZ = 6.579683920502e9
G_RB87 = 1.83412   # mu(87Rb)/I = 2.75118/1.5
G_K40 = -0.32453   # mu(40K)/I = -1.2981/4
PREF_RB87 = (2.0 * math.pi / 3.0) * (ALPHA ** 2) * G_E * G_RB87 * (1.0 / MP_ME) * EH_MHZ
PREF_K40  = (2.0 * math.pi / 3.0) * (ALPHA ** 2) * G_E * G_K40  * (1.0 / MP_ME) * EH_MHZ
BOHR_ANG = 0.529177210903
DEBYE_PER_AU = 2.541746473

# DIM 2x2 valence-bond model (matching step2_krb2_trajectories.cpp)
CM_TO_EH = 4.5563352529120e-6
AMU_TO_ME = 1822.888486209
M_RB87 = 86.9091805310 * AMU_TO_ME
M_K40  = 39.963998166  * AMU_TO_ME


def make_morse(De_cm, ZPE_cm, re_ang, mu_me):
    De = De_cm * CM_TO_EH
    ZPE = ZPE_cm * CM_TO_EH
    re = re_ang / BOHR_ANG
    we = 4.0 * De * (1.0 - math.sqrt(1.0 - ZPE / De))
    alpha = we * math.sqrt(mu_me / (2.0 * De))
    return De, alpha, re


def eval_morse(m, r):
    De, a, re = m
    omx = 1.0 - math.exp(-a * (r - re))
    return De * (omx * omx - 1.0)


RB2_S = make_morse(3993.5, 28.1, 4.21, 0.5 * M_RB87)
RB2_T = make_morse(250.0, 6.8, 6.06, 0.5 * M_RB87)
MU_KRB = M_RB87 * M_K40 / (M_RB87 + M_K40)
KRB_S = make_morse(4217.8, 37.8, 4.068, MU_KRB)
KRB_T = make_morse(249.0, 9.0, 5.90, MU_KRB)


def dim_spin_pops(coords_bohr):
    """coords_bohr: [Rb1, Rb2, K] shape (3,3) in bohr -> (V1_cm, gap_cm, p_Rb1, p_Rb2, p_K)."""
    r12 = float(np.linalg.norm(coords_bohr[0] - coords_bohr[1]))
    r13 = float(np.linalg.norm(coords_bohr[0] - coords_bohr[2]))
    r23 = float(np.linalg.norm(coords_bohr[1] - coords_bohr[2]))
    Vs12, Vt12 = eval_morse(RB2_S, r12), eval_morse(RB2_T, r12)
    Vs13, Vt13 = eval_morse(KRB_S, r13), eval_morse(KRB_T, r13)
    Vs23, Vt23 = eval_morse(KRB_S, r23), eval_morse(KRB_T, r23)
    A12, A13, A23 = 0.5 * (Vt12 - Vs12), 0.5 * (Vt13 - Vs13), 0.5 * (Vt23 - Vs23)
    Bsum = Vs12 + Vs13 + Vs23
    H = np.array([
        [Bsum + 1.5 * (A13 + A23), 0.5 * math.sqrt(3.0) * (A23 - A13)],
        [0.5 * math.sqrt(3.0) * (A23 - A13), Bsum + 2.0 * A12 + 0.5 * (A13 + A23)],
    ])
    evals, evecs = np.linalg.eigh(H)
    c1, c2 = evecs[0, 0], evecs[1, 0]
    sq3 = math.sqrt(3.0)
    p1 = (2.0 / 3.0) * c2 * c2 - (2.0 / sq3) * c1 * c2
    p2 = (2.0 / 3.0) * c2 * c2 + (2.0 / sq3) * c1 * c2
    p3 = c1 * c1 - (1.0 / 3.0) * c2 * c2
    V1_cm = (evals[0] + KRB_S[0]) / CM_TO_EH
    gap_cm = (evals[1] - evals[0]) / CM_TO_EH
    return V1_cm, gap_cm, p1, p2, p3


def run_atom(symbol, basis="x2c-tzvpall"):
    mol = gto.M(atom=f"{symbol} 0 0 0", basis=basis, spin=1, verbose=0)
    mf = dft.UKS(mol).density_fit()
    mf.xc = "pbe0"
    mf.conv_tol = 1e-8
    mf.kernel()
    dm_s = mf.make_rdm1()[0] - mf.make_rdm1()[1]
    ao = mol.eval_gto("GTOval_sph", np.array([[0.0, 0.0, 0.0]]))
    rho_s = float((ao @ dm_s @ ao.T)[0, 0])
    pref = PREF_RB87 if symbol == "Rb" else PREF_K40
    return {"e_tot": float(mf.e_tot), "conv": bool(mf.converged), "rho_s": rho_s, "A_FC_MHz": pref * rho_s}


def run_krb2(coords_bohr, label, basis="x2c-svpall", dm0=None):
    t0 = time.time()
    c_ang = coords_bohr * BOHR_ANG
    atom_str = (
        f"Rb {c_ang[0,0]:.6f} {c_ang[0,1]:.6f} {c_ang[0,2]:.6f}; "
        f"Rb {c_ang[1,0]:.6f} {c_ang[1,1]:.6f} {c_ang[1,2]:.6f}; "
        f"K  {c_ang[2,0]:.6f} {c_ang[2,1]:.6f} {c_ang[2,2]:.6f}"
    )
    mol = gto.M(atom=atom_str, basis=basis, spin=1, verbose=0)
    mf = dft.UKS(mol).density_fit()
    mf.xc = "pbe0"
    mf.level_shift = 0.25
    mf.max_cycle = 120
    mf.conv_tol = 1e-7
    mf.kernel(dm0=dm0)
    if not mf.converged:
        mf.level_shift = 0.0
        mf = mf.newton()
        mf.max_cycle = 40
        mf.kernel(dm0=mf.make_rdm1())
    dm = mf.make_rdm1()
    dm_s = dm[0] - dm[1]
    aos = mol.eval_gto("GTOval_sph", mol.atom_coords())
    rhos = [float((aos[i:i+1] @ dm_s @ aos[i:i+1].T)[0, 0]) for i in range(3)]
    A_FC = [PREF_RB87 * rhos[0], PREF_RB87 * rhos[1], PREF_K40 * rhos[2]]
    dip_au = mf.dip_moment(unit="AU", verbose=0)
    dip_D = float(np.linalg.norm(dip_au) * DEBYE_PER_AU)
    v_dim, gap_dim, p1, p2, p3 = dim_spin_pops(coords_bohr)
    return {
        "label": label,
        "basis": basis,
        "e_tot_Eh": float(mf.e_tot),
        "conv": bool(mf.converged),
        "time_s": round(time.time() - t0, 2),
        "rho_s_Rb1_Rb2_K": [round(x, 4) for x in rhos],
        "A_FC_MHz_Rb1_Rb2_K": [round(x, 1) for x in A_FC],
        "dipole_D": round(dip_D, 4),
        "DIM_V1_cm": round(v_dim, 1),
        "DIM_gap_cm": round(gap_dim, 1),
        "DIM_p_Rb1_Rb2_K": [round(p1, 4), round(p2, 4), round(p3, 4)],
        "r_bohr": [
            round(float(np.linalg.norm(coords_bohr[0] - coords_bohr[1])), 3),
            round(float(np.linalg.norm(coords_bohr[0] - coords_bohr[2])), 3),
            round(float(np.linalg.norm(coords_bohr[1] - coords_bohr[2])), 3),
        ],
    }, dm


def geom_from_dists(r_rb2, r_k1, r_k2):
    # Place Rb1 at (-r_rb2/2, 0, 0), Rb2 at (+r_rb2/2, 0, 0), K in xy plane
    x_k = (r_k1 * r_k1 - r_k2 * r_k2) / (2.0 * r_rb2)
    y2 = r_k1 * r_k1 - (x_k + 0.5 * r_rb2) ** 2
    y_k = math.sqrt(max(0.0, y2))
    return np.array([[-0.5 * r_rb2, 0.0, 0.0], [0.5 * r_rb2, 0.0, 0.0], [x_k, y_k, 0.0]])


def geom_linear(R_cm, theta_deg=0.0, r_krb=7.6986):
    # KRb along z centered at COM: Rb2 at +r*mK/M, K at -r*mRb/M
    mK, mRb = 39.964, 86.909
    z_rb2 = r_krb * mK / (mK + mRb)
    z_k = -r_krb * mRb / (mK + mRb)
    th = math.radians(theta_deg)
    rb1 = np.array([R_cm * math.sin(th), 0.0, R_cm * math.cos(th)])
    return np.array([rb1, [0.0, 0.0, z_rb2], [0.0, 0.0, z_k]])


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    print("=== Free-atom x2c-tzvpall & x2c-svpall FC calibration ===")
    atoms = {}
    for basis in ["x2c-svpall", "x2c-tzvpall"]:
        rb = run_atom("Rb", basis)
        k = run_atom("K", basis)
        atoms[basis] = {"Rb87": rb, "K40": k}
        print(f"  {basis}: 87Rb A_FC = {rb['A_FC_MHz']:.1f} MHz (exp 3417.3), 40K A_FC = {k['A_FC_MHz']:.1f} MHz (exp -285.7)")

    # Reference energies for interaction energy E_int = E(KRb2) - E(Rb) - E(KRb)
    basis_run = "x2c-svpall"
    # Use x2c-svpall across all geometries for fast, consistent 1-core sweep, plus check C2v min in x2c-tzvpall!
    mol_krb = gto.M(atom=f"K 0 0 0; Rb 0 0 {7.6986*BOHR_ANG:.6f}", basis=basis_run, spin=0, verbose=0)
    mf_krb = dft.RKS(mol_krb).density_fit(); mf_krb.xc = "pbe0"; mf_krb.conv_tol = 1e-8; mf_krb.kernel()
    E_krb_svp = float(mf_krb.e_tot)
    d_krb_svp = float(np.linalg.norm(mf_krb.dip_moment(unit="AU", verbose=0)) * DEBYE_PER_AU)
    E_ref_svp = E_krb_svp + atoms[basis_run]["Rb87"]["e_tot"]
    print(f"  KRb (x2c-svpall): E={E_krb_svp:.6f} Eh, dipole={d_krb_svp:.4f} D (exp 0.566 D)")

    # Also check x2c-tzvpall KRb monomer
    mol_krb_tz = gto.M(atom=f"K 0 0 0; Rb 0 0 {7.6986*BOHR_ANG:.6f}", basis="x2c-tzvpall", spin=0, verbose=0)
    mf_krb_tz = dft.RKS(mol_krb_tz).density_fit(); mf_krb_tz.xc = "pbe0"; mf_krb_tz.conv_tol = 1e-8; mf_krb_tz.kernel()
    E_ref_tz = float(mf_krb_tz.e_tot) + atoms["x2c-tzvpall"]["Rb87"]["e_tot"]
    d_krb_tz = float(np.linalg.norm(mf_krb_tz.dip_moment(unit="AU", verbose=0)) * DEBYE_PER_AU)
    print(f"  KRb (x2c-tzvpall): dipole={d_krb_tz:.4f} D (exp 0.566 D)")

    # Stationary geometries from OSTI 3029235 Table 1 + linear cuts (Jachymski 2022)
    geoms = [
        ("C2v_min_OSTI",  geom_from_dists(10.43, 8.043, 8.043)),
        ("Bent_min_OSTI", geom_from_dists(8.358, 9.907, 8.030)),
        ("CI_C2v_OSTI",   geom_from_dists(8.736, 8.374, 8.374)),
        ("T_R10",         geom_linear(10.0, 90.0)),
        ("T_R12",         geom_linear(12.0, 90.0)),
        ("T_R16",         geom_linear(16.0, 90.0)),
        ("LinK_R12",      geom_linear(12.0, 180.0)),  # Rb-K-Rb
        ("LinK_R14",      geom_linear(14.0, 180.0)),
        ("LinK_R18",      geom_linear(18.0, 180.0)),
        ("LinK_R24",      geom_linear(24.0, 180.0)),
        ("LinRb_R10",     geom_linear(10.0, 0.0)),    # K-Rb-Rb
        ("LinRb_R12",     geom_linear(12.0, 0.0)),
        ("LinRb_R16",     geom_linear(16.0, 0.0)),
        ("LinRb_R24",     geom_linear(24.0, 0.0)),
        ("CI_ang_R10",    geom_linear(10.0, 76.2)),
        ("CI_ang_R12",    geom_linear(12.0, 76.2)),
    ]

    print(f"\n=== Running {len(geoms)} KRb2 geometries ({basis_run} UKS/PBE0 DF) ===")
    rows = []
    for label, coords in geoms:
        r, _ = run_krb2(coords, label, basis=basis_run)
        r["V_int_DFT_cm"] = round((r["e_tot_Eh"] - E_ref_svp) / CM_TO_EH, 1)
        # Compute effective valence-bond spin fractions normalized to free atom A_FC in same basis
        a_rb_ref = atoms[basis_run]["Rb87"]["A_FC_MHz"]
        a_k_ref = atoms[basis_run]["K40"]["A_FC_MHz"]
        r["DFT_p_eff_Rb1_Rb2_K"] = [
            round(r["A_FC_MHz_Rb1_Rb2_K"][0] / a_rb_ref, 4),
            round(r["A_FC_MHz_Rb1_Rb2_K"][1] / a_rb_ref, 4),
            round(r["A_FC_MHz_Rb1_Rb2_K"][2] / a_k_ref, 4),
        ]
        # Scale to experimental A_FC^atom (eliminating nonrel basis factor)
        r["A_FC_scaled_MHz"] = [
            round(r["DFT_p_eff_Rb1_Rb2_K"][0] * 3417.34, 1),
            round(r["DFT_p_eff_Rb1_Rb2_K"][1] * 3417.34, 1),
            round(r["DFT_p_eff_Rb1_Rb2_K"][2] * (-285.73), 1),
        ]
        rows.append(r)
        print(f"  {label:14s}: V_DFT={r['V_int_DFT_cm']:7.1f} (DIM {r['DIM_V1_cm']:7.1f}) | "
              f"A_scaled={r['A_FC_scaled_MHz']} | p_DFT={r['DFT_p_eff_Rb1_Rb2_K']} vs p_DIM={r['DIM_p_Rb1_Rb2_K']} | "
              f"d={r['dipole_D']:.3f}D | conv={r['conv']} ({r['time_s']}s)")

    # Basis convergence check: run C2v_min_OSTI and LinK_R12 in x2c-tzvpall!
    print("\n=== Basis convergence check (x2c-tzvpall) ===")
    tz_rows = []
    for label, coords in [("C2v_min_OSTI", geom_from_dists(10.43, 8.043, 8.043)),
                          ("LinK_R12", geom_linear(12.0, 180.0))]:
        r, _ = run_krb2(coords, label, basis="x2c-tzvpall")
        r["V_int_DFT_cm"] = round((r["e_tot_Eh"] - E_ref_tz) / CM_TO_EH, 1)
        a_rb_ref = atoms["x2c-tzvpall"]["Rb87"]["A_FC_MHz"]
        a_k_ref = atoms["x2c-tzvpall"]["K40"]["A_FC_MHz"]
        r["DFT_p_eff_Rb1_Rb2_K"] = [
            round(r["A_FC_MHz_Rb1_Rb2_K"][0] / a_rb_ref, 4),
            round(r["A_FC_MHz_Rb1_Rb2_K"][1] / a_rb_ref, 4),
            round(r["A_FC_MHz_Rb1_Rb2_K"][2] / a_k_ref, 4),
        ]
        r["A_FC_scaled_MHz"] = [
            round(r["DFT_p_eff_Rb1_Rb2_K"][0] * 3417.34, 1),
            round(r["DFT_p_eff_Rb1_Rb2_K"][1] * 3417.34, 1),
            round(r["DFT_p_eff_Rb1_Rb2_K"][2] * (-285.73), 1),
        ]
        tz_rows.append(r)
        print(f"  TZ {label:12s}: V_DFT={r['V_int_DFT_cm']:7.1f} | A_scaled={r['A_FC_scaled_MHz']} | "
              f"p_DFT={r['DFT_p_eff_Rb1_Rb2_K']} | d={r['dipole_D']:.3f}D | conv={r['conv']} ({r['time_s']}s)")

    # Compute calibration ratio: RMS(p_DFT) / RMS(p_DIM) across converged geometries
    conv_rows = [r for r in rows if r["conv"]]
    p_dft = np.array([r["DFT_p_eff_Rb1_Rb2_K"] for r in conv_rows])
    p_dim = np.array([r["DIM_p_Rb1_Rb2_K"] for r in conv_rows])
    ratio_rb = float(np.sqrt(np.mean(p_dft[:, :2] ** 2)) / max(np.sqrt(np.mean(p_dim[:, :2] ** 2)), 1e-9))
    ratio_k  = float(np.sqrt(np.mean(p_dft[:, 2] ** 2)) / max(np.sqrt(np.mean(p_dim[:, 2] ** 2)), 1e-9))
    print(f"\nCalibration RMS ratio (DFT / DIM_VB) over {len(conv_rows)} converged geometries: Rb={ratio_rb:.3f}, K={ratio_k:.3f}")

    # Linear regression / scale factor for dipolar moment
    out = {
        "free_atoms": atoms,
        "KRb_monomer": {"svp_dipole_D": round(d_krb_svp, 4), "tz_dipole_D": round(d_krb_tz, 4)},
        "geometries_x2c_svpall": rows,
        "basis_check_x2c_tzvpall": tz_rows,
        "calibration_rms_ratio_dft_over_dim": {"Rb": round(ratio_rb, 3), "K": round(ratio_k, 3)},
    }
    out_path = os.path.join(DATA_DIR, "step2b_pyscf_hyperfine.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
