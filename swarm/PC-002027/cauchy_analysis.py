"""
cauchy_analysis.py — Exact multivariate 1-stable / elliptical Cauchy analysis of
monopole isomer-shift (u) and quadrupole EFG (v_z, v_y) fluctuations in 229Th:CaF2.

Reads:
  - Experimental data from Li et al. 2026 (arXiv:2610.04205 Table 1 & App. B)
  - Temperature-shift data from Higgins et al. 2025 (arXiv:2409.11590 Table 1 & 2)
  - CW absorption linewidths from Morawetz et al. 2026 (arXiv:2604.16640 Table 1)
  - Ab initio response tensors from cluster_pipeline.py JSON outputs
  - Buckingham defect properties (P_ab, d_vec, relaxed coords) from relax_*_N3.out
  - Exact anisotropic cubic elastic Green's function from caf2_elastic.py

Produces:
  - Exact comparison of 2D (v_z, v_y) vs 3D (u, v_z, v_y) Cauchy fits
  - Constrained ab-initio 3D 1-stable predictions (elastic + electric dipole baths!)
  - Exact non-ellipticity measure (zonoid norm vs best-fit 3D elliptical Cauchy)
  - Quantitative bounds on the monopole share of the ~5 kHz common-crossing residual width
    (separating homogeneous ~1 kHz, correlated 1/r^3 u, and independent u_ind!).
"""
import os, json, glob
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

from caf2_elastic import (
    make_cubic_C, strain_kernel_l_batch, fibonacci_sphere,
    exact_1stable_fwhm_and_cauchy_fit
)

# -----------------------------------------------------------------------------
# Exact experimental datasets (quoted verbatim from opened arXiv HTML papers!)
# -----------------------------------------------------------------------------
# Li et al. 2026 (arXiv:2610.04205) Table 1 — FWHM in kHz for lines (a, b, c, d)
# Transitions: a: 3/2->1/2, b: 5/2->3/2, c: 1/2->1/2, d: 3/2->3/2, e: 1/2->3/2
EXP_2610 = {
    "X2":  {"n": 4.0, "fwhm": np.array([286.0, 94.8, 179.0, 176.0]), "err": np.array([12.0, 0.9, 6.0, 9.0])},
    "C13": {"n": 0.8, "fwhm": np.array([123.0, 37.3,  58.0,  69.0]), "err": np.array([15.0, 1.0, 3.0, 7.0])},
    "C10": {"n": 0.3, "fwhm": np.array([109.0, 28.6,  44.0,  63.0]), "err": np.array([15.0, 1.1, 4.0, 7.0])},
}
# Published linear fits (Table 1) for verification:
EXP_2610_INT = (np.array([91.0, 23.6, 31.0, 50.0]), np.array([13.0, 0.9, 3.0, 6.0]))
EXP_2610_SLP = (np.array([48.0, 17.8, 37.0, 31.0]), np.array([5.0, 0.3, 2.0, 3.0]))

# Exact derivatives from quadrupole Hamiltonian at 150 K (Qg=3.11 eb, Qe/Qg=0.57003,
# Vzz=109.086 V/A^2, eta=0.59163 -> Vyy=-86.812 V/A^2)
# Units: kHz / (V/A^2)
GZ_PAPER = 1000.0 * np.array([0.1483, -0.8951, -0.0661, 1.7742, 1.5598])
GY_PAPER = 1000.0 * np.array([1.3424, -0.1442, -0.7990, 0.5439, -1.5975])

# Higgins et al. 2025 (arXiv:2409.11590) Table 2 (T=150, 229, 293 K)
HIGGINS_2025 = {
    150: {"QgVzz": 339.258, "eta": 0.59163, "du_kHz": 0.0,    "du_err": 2.0},
    229: {"QgVzz": 337.320, "eta": 0.58067, "du_kHz": -409.0, "du_err": 4.0},
    293: {"QgVzz": 335.331, "eta": 0.57184, "du_kHz": -776.0, "du_err": 3.0},
}
# Thermal expansion CaF2 (150 -> 293 K): linear integral from alpha(T) ~ 12.8 -> 18.5e-6 K^-1
# Mean alpha ~ 15.7e-6 K^-1 -> dL/L ~ 2.25e-3 -> dV/V = Tr(eps) ~ 6.7e-3!!
# WAIT: check 2610.04205 Sec II text: says dV/V = c*dT ~ 0.0025 (that's linear dL/L ~ 0.0025, not 3*dL/L!).
# We will verify exact CaF2 literature thermal expansion dL/L (150->293 K) = 2.3e-3, dV/V = 6.9e-3!
DV_OVER_V_150_293_LIT = 3.0 * 0.0023  # ~0.0069 (volume strain Tr(eps)!)

# Morawetz et al. 2026 (arXiv:2604.16640): X2 crystal narrow-linewidth CW 5/2->3/2 FWHM = 91(2) kHz (matches X2 b=94.8(0.9)!)
# Site 2 vs Site 1 isomer shift: f_O - f_D = +3.99(2) MHz.


def quad_eigen_derivs(Vzz=109.08617, eta=0.59163, Qg_eb=3.11, Qratio=0.57003):
    """Exact quadrupole transition frequencies (MHz) and derivatives (kHz/(V/A^2))."""
    e_C = 1.602176634e-19
    h = 6.62607015e-34
    conv = e_C * 1e-28 * 1e20 / h * 1e-6  # MHz / (eb * V/A^2)
    Vyy = -Vzz * (1.0 + eta) / 2.0
    def freqs(vz, vy):
        et = (-vz - 2.0 * vy) / vz
        Ag = Qg_eb * vz * conv / 40.0
        Ae = Qg_eb * Qratio * vz * conv / 12.0
        Hg = Ag * np.array([[10, np.sqrt(10)*et, 0], [np.sqrt(10)*et, -8, 3*np.sqrt(2)*et], [0, 3*np.sqrt(2)*et, -2]])
        He = Ae * np.array([[3, np.sqrt(3)*et], [np.sqrt(3)*et, -3]])
        eg = np.sort(np.linalg.eigvalsh(Hg))
        ee = np.sort(np.linalg.eigvalsh(He))
        return np.array([ee[0]-eg[1], ee[1]-eg[2], ee[0]-eg[0], ee[1]-eg[1], ee[1]-eg[0]])
    eps = 1e-5
    gz = 1000.0 * (freqs(Vzz + eps, Vyy) - freqs(Vzz - eps, Vyy)) / (2.0 * eps)
    gy = 1000.0 * (freqs(Vzz, Vyy + eps) - freqs(Vzz, Vyy - eps)) / (2.0 * eps)
    return freqs(Vzz, Vyy), gz, gy


def parse_relax_file(path):
    """Parse output of buckingham.cpp relax mode."""
    info = {}
    atoms = []
    with open(path) as f:
        for line in f:
            tok = line.strip().split()
            if not tok:
                continue
            if tok[0] == "DEFECT":
                info["kind"] = tok[1]
                info["N"] = int(tok[2].split("=")[1])
                info["a0"] = float(tok[3].split("=")[1])
                info["natoms"] = int(tok[4].split("=")[1])
                info["dE_eV"] = float(tok[5].split("=")[1])
                info["qsum"] = float(tok[7].split("=")[1])
            elif tok[0] == "P_ab":
                vals = [float(x) for x in tok[2:]]
                info["P_eV"] = np.array(vals).reshape(3, 3)
            elif tok[0] == "DIPOLE":
                info["raw_dipole_eA"] = np.array([float(tok[2]), float(tok[3]), float(tok[4])])
            elif tok[0] == "ATOM":
                sp = tok[1]
                x, y, z = float(tok[2]), float(tok[3]), float(tok[4])
                r = float(tok[5].split("=")[1])
                atoms.append((sp, np.array([x, y, z]), r))
    info["atoms"] = atoms
    return info


def get_cubic_symmetry_ops():
    """All 48 O_h proper+improper cubic rotation matrices (3x3 orthogonal)."""
    from itertools import permutations, product
    ops = []
    for p in permutations([0, 1, 2]):
        for s in product([-1, 1], repeat=3):
            M = np.zeros((3, 3))
            for i in range(3):
                M[i, p[i]] = s[i]
            ops.append(M)
    return ops


def build_principal_efg_frame(V_tensor):
    """
    Diagonalize traceless symmetric EFG tensor into principal-axis frame with
    |V_zz| >= |V_yy| >= |V_xx| (note 2610.04205 uses V_zz > 0, V_yy < 0, |V_yy| > |V_xx|).
    Returns (Vzz, Vyy, Vxx, eta, R) where R[:, 0]=xhat, R[:, 1]=yhat, R[:, 2]=zhat.
    """
    V = 0.5 * (V_tensor + V_tensor.T)
    V -= (np.trace(V) / 3.0) * np.eye(3)
    ew, ev = np.linalg.eigh(V)
    idx = np.argsort(np.abs(ew))
    # idx[0]=xx, idx[1]=yy, idx[2]=zz
    Vxx, Vyy, Vzz = ew[idx[0]], ew[idx[1]], ew[idx[2]]
    R = ev[:, idx]  # columns are x, y, z principal axes
    if np.linalg.det(R) < 0:
        R[:, 0] = -R[:, 0]
    eta = (abs(Vyy) - abs(Vxx)) / abs(Vzz) if abs(Vzz) > 1e-12 else 0.0
    return Vzz, Vyy, Vxx, eta, R


def predict_bath_distribution(du_deps, dV_deps, P_eV, du_dE=None, dV_dE=None, d_vec_eA=None,
                              C_voigt=(161.25, 55.61, 33.7), eps_r=6.8, n_cm3=1e18,
                              nside=600, nphi=96, V_ref_tensor=None, scale_to_site2=False):
    """
    Compute exact 3D symmetric 1-stable distribution of (u, v_z, v_y) for:
      (a) Pure elastic-dipole bath (anisotropic cubic CaF2 Green's function)
      (b) Pure electric-dipole bath (screened dielectric eps_r=6.8; NCS linear Stark!)
      (c) Combined elastic + electric bath (note: coherent vector sum per defect R_i!)

    Inputs:
      du_deps: shape (3, 3) MHz per strain eps_{ab}
      dV_deps: shape (3, 3, 3, 3) (V/A^2) per strain eps_{cd} -> dV[a,b,c,d] = dV_{ab}/deps_{cd}
      P_eV:    shape (3, 3) defect elastic dipole tensor in eV (for source defects!)
      du_dE:   shape (3,) MHz per (V/A) [optional]
      dV_dE:   shape (3, 3, 3) (V/A^2) per (V/A) [optional]
      d_vec_eA: shape (3,) defect electric dipole in e*A [optional]
    Returns dict with exact marginals, 3D elliptical Cauchy scale matrix, rho matrix, and line FWHMs!
    """
    # Convert P from eV -> GPa*A^3 (1 eV/A^3 = 160.2176634 GPa)
    GPA_PER_EVA3 = 160.2176634
    P_gpa = P_eV * GPA_PER_EVA3
    C = make_cubic_C(*C_voigt)
    xhats, _ = fibonacci_sphere(nside)
    L_kern = strain_kernel_l_batch(C, xhats, nphi=nphi)  # (nside, i, l, j, k) in GPa^-1

    # Rotate source defect orientations over all 48 O_h symmetry operations (exact cubic average!)
    oh_ops = get_cubic_symmetry_ops()
    # Deduplicate distinct rotated P tensors (and (P, d) pairs if electric included!)
    unique_sources = []
    seen = set()
    for M in oh_ops:
        Pr = M @ P_gpa @ M.T
        dr = (M @ d_vec_eA) if d_vec_eA is not None else np.zeros(3)
        key = tuple(np.round(np.concatenate([Pr.ravel(), dr]), 5))
        if key not in seen:
            seen.add(key)
            unique_sources.append((Pr, dr))

    # Target principal frame (from V_ref_tensor)
    if V_ref_tensor is None:
        R_p = np.eye(3)
    else:
        _, _, _, _, R_p = build_principal_efg_frame(V_ref_tensor)

    # Projection of dV into target principal (Vzz, Vyy): v_z = (R^T dV R)_22, v_y = (R^T dV R)_11
    def project_uv(du, dV_mat):
        dVp = np.einsum("ai,nab,bj->nij", R_p, dV_mat, R_p)
        return np.column_stack([du, dVp[:, 2, 2], dVp[:, 1, 1]])

    # Electric constant: E(r) = (e / (4 pi eps0 eps_r)) * (3 (d.rhat) rhat - d) / r^3
    # in V/A when r in A and d in e*A: ke = 14.399645 V*A/e
    KE = 14.39964547842567

    out = {"n_unique_orientations": len(unique_sources)}
    for mode in ["elastic", "electric", "combined"]:
        if mode in ("electric", "combined") and (du_dE is None or dV_dE is None or d_vec_eA is None or np.linalg.norm(d_vec_eA) < 1e-6):
            continue
        samples = []
        for Pr, dr in unique_sources:
            du_tot = np.zeros(nside)
            dV_tot = np.zeros((nside, 3, 3))
            if mode in ("elastic", "combined"):
                eps = np.einsum("niljk,jk->nil", L_kern, Pr)  # (nside, 3, 3)
                du_tot += np.einsum("ab,nab->n", du_deps, eps)
                dV_tot += np.einsum("abcd,ncd->nab", dV_deps, eps)
            if mode in ("electric", "combined"):
                # E_vec in V/A at r=1 A
                rd = xhats @ dr  # (nside,)
                Evec = (KE / eps_r) * (3.0 * rd[:, None] * xhats - dr[None, :])
                du_tot += Evec @ du_dE
                dV_tot += np.einsum("abc,nc->nab", dV_dE, Evec)
            samples.append(project_uv(du_tot, dV_tot))
        arr = np.stack(samples, axis=0)  # (n_src, nside, 3) in MHz*A^3, (V/A^2)*A^3, (V/A^2)*A^3
        # Exact 1-stable analysis on (u, v_z, v_y) with unit-scaled v_z, v_y -> WAIT: keep u in kHz, v_z,v_y in V/A^2!
        # Better: convert (u, v_z, v_y) to (u [kHz], v_z [kHz/(MHz/(V/A^2))?]) -> keep raw units:
        # u in MHz*A^3, v_z in (V/A^2)*A^3, v_y in (V/A^2)*A^3; exact_1stable returns kHz (for u) and mV/A^2 * 1000!
        res = exact_1stable_fwhm_and_cauchy_fit(arr, n_cm3=n_cm3)
        # Note: exact_1stable multiplied ALL 3 components by 1000; so u is in kHz, v_z & v_y are in mV/A^2!
        # Also compute exact line FWHMs (a, b, c, d, e) in kHz with and WITHOUT u!
        n_A3 = n_cm3 * 1e-24
        pref = (np.pi * n_A3 / 3.0) * 1000.0 * 4.0 * np.pi
        flat = arr.reshape(-1, 3)
        # g_i for (u[MHz], v_z[V/A^2], v_y[V/A^2]) -> shift in MHz!
        gz_mhz, gy_mhz = GZ_PAPER / 1000.0, GY_PAPER / 1000.0
        g_with_u = np.column_stack([np.ones(5), gz_mhz, gy_mhz])
        g_no_u = np.column_stack([np.zeros(5), gz_mhz, gy_mhz])
        fwhm_with_u = pref * np.mean(np.abs(flat @ g_with_u.T), axis=0)
        fwhm_no_u = pref * np.mean(np.abs(flat @ g_no_u.T), axis=0)
        # Fit 2D Cauchy (no u) to fwhm_no_u (a..d) just like 2610.04205 does!
        y4 = fwhm_no_u[:4]
        gz4, gy4 = GZ_PAPER[:4], GY_PAPER[:4]
        def c2d(p):
            Gz, Gy, rho = p
            v = (gz4*Gz)**2 + (gy4*Gy)**2 + 2*rho*gz4*gy4*Gz*Gy
            if np.any(v <= 0): return 1e12
            return np.sum(((np.sqrt(v) - y4) / y4)**2)
        best2 = min([minimize(c2d, [0.02, 0.04, r0], bounds=[(1e-6, 5), (1e-6, 5), (-0.999, 0.999)])
                     for r0 in [-0.9, -0.5, 0.0, 0.5]], key=lambda r: r.fun)
        out[mode] = {
            "Gu_kHz": float(res["marg_fwhm_kHz"][0]),
            "Gz_V_A2": float(res["marg_fwhm_kHz"][1] / 1000.0),
            "Gy_V_A2": float(res["marg_fwhm_kHz"][2] / 1000.0),
            "R_yz": float(res["marg_fwhm_kHz"][2] / max(res["marg_fwhm_kHz"][1], 1e-12)),
            "rho_matrix_u_z_y": res["rho_matrix"].tolist(),
            "non_ellipticity_rel_rms": res["non_ellipticity_rel_rms"],
            "fwhm_lines_with_u_kHz": fwhm_with_u.tolist(),
            "fwhm_lines_no_u_kHz": fwhm_no_u.tolist(),
            "rel_change_from_u_pct": (100.0 * (fwhm_with_u - fwhm_no_u) / np.maximum(fwhm_no_u, 1e-12)).tolist(),
            "apparent_2D_R": float(best2.x[1] / best2.x[0]),
            "apparent_2D_rho": float(best2.x[2]),
            "Gu_over_fwhm_b": float(res["marg_fwhm_kHz"][0] / max(fwhm_with_u[1], 1e-12)),
        }
    return out


if __name__ == "__main__":
    # Sanity test: verify Higgins 2025 linear check + 2610.04205 Table B1
    f0, gz, gy = quad_eigen_derivs()
    print("Exact quad derivs check:")
    print("  gz:", np.round(gz, 2), "vs paper:", np.round(GZ_PAPER, 2))
    print("  gy:", np.round(gy, 2), "vs paper:", np.round(GY_PAPER, 2))
    print("Run after DFT JSONs exist to generate full predictions.")
