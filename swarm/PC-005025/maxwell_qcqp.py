"""
Exact binary-material 2D TM (and 3D scalar Helmholtz) FDFD local-constraint
QCQP / SDP formulation following Gertler et al., Science Advances 11, eadl3237
(2025), arXiv:2303.17691.

Discretization (fixed grid spacing h = lambda / ppw, k0*h = 2*pi/ppw):
  L0  = -D_fd - (k0*h)^2 * I          (Hermitian, PEC Dirichlet outer BC)
  L1  = L0 - (k0*h)^2 * chi_c * I     (material susceptibility chi_c)
  Lbg = L0 - (k0*h)^2 * diag(chi_bg)  (0 in air, i*sigma_pml*s^2 in absorbing PML)

Constraints on complex field psi in C^n:
  Design nodes i in I_d:         Re(r0_i^* r1_i) = 0,  Im(r0_i^* r1_i) = 0
  Nondesignable nodes i in I_nd: Re(rbg_i) = 0,  Im(rbg_i) = 0,  |rbg_i|^2 = 0
  Plus implied global redundant identity (automatically satisfied by every
  feasible SDP matrix X because Lbg_i psi = xi_i and |rbg_i|^2 = 0 force
  Lbg_i (W - psi psi^H) = 0):
                                 sum_{i in I_nd} Im(rbg_i^* psi_i) = 0.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def build_2d_tm_qcqp(N, w_pad=1, w_pml=2, ppw=10, chi_c=4.0 + 0.2j,
                     sigma_pml=2.0, objective="ldos"):
    Lg = N + 2 * (w_pad + w_pml)
    n = Lg * Lg
    k0h = 2.0 * np.pi / ppw
    k0h2 = k0h * k0h

    e1 = np.ones(Lg)
    T1 = sp.diags([-e1, 2.0 * e1, -e1], [-1, 0, 1], shape=(Lg, Lg), format="csc")
    I1 = sp.eye(Lg, format="csc")
    neg_lap = sp.kron(I1, T1, format="csc") + sp.kron(T1, I1, format="csc")
    L0 = (neg_lap - k0h2 * sp.eye(n, format="csc")).astype(np.complex128).tocsr()

    lo = w_pml + w_pad
    hi = lo + N
    is_design = np.zeros((Lg, Lg), dtype=bool)
    is_design[lo:hi, lo:hi] = True

    chi_bg = np.zeros((Lg, Lg), dtype=np.complex128)
    if w_pml > 0:
        for ix in range(Lg):
            dx = max(0, w_pml - ix, ix - (Lg - 1 - w_pml))
            for iy in range(Lg):
                dy = max(0, w_pml - iy, iy - (Lg - 1 - w_pml))
                s = max(dx, dy) / float(w_pml)
                if s > 0.0:
                    chi_bg[ix, iy] = 1j * sigma_pml * (s * s)

    chi_bg_flat = chi_bg.ravel()
    design_idx = np.flatnonzero(is_design.ravel()).astype(np.int32)
    nd_idx = np.flatnonzero(~is_design.ravel()).astype(np.int32)
    assert len(design_idx) == N * N

    sc = k0h2 * chi_c
    L1 = (L0 - sc * sp.eye(n, format="csr")).tocsr()
    Lbg = (L0 - k0h2 * sp.diags(chi_bg_flat, format="csr")).tocsr()

    # Point dipole source 1 pixel left of design region, centered in y
    sx = lo - 1
    sy = Lg // 2
    src_idx = sx * Lg + sy
    assert not is_design[sx, sy]
    xi = np.zeros(n, dtype=np.complex128)
    xi[src_idx] = 1.0

    E_vac = spla.spsolve(Lbg.tocsc(), xi)
    P_vac = float(np.imag(np.vdot(xi, E_vac)))

    chi_full = chi_bg_flat.copy()
    chi_full[design_idx] = chi_c
    L_full = (L0 - k0h2 * sp.diags(chi_full, format="csr")).tocsc()
    E_full = spla.spsolve(L_full, xi)

    if objective == "ldos":
        # Normalized Purcell / extracted dipole power: Im(xi^H E) / P_vac = Re((i xi / P_vac)^H E)
        c_obj = (1j * xi) / P_vac
        tar_idx = src_idx
    elif objective == "focus":
        # Transmissive focusing across the full N x N design domain: Re(E(tar)) / |E_vac(tar)|
        tx = hi + (0 if w_pad == 1 else 1)
        ty = Lg // 2
        tar_idx = tx * Lg + ty
        assert not is_design[tx, ty]
        c_obj = np.zeros(n, dtype=np.complex128)
        c_obj[tar_idx] = 1.0 / abs(E_vac[tar_idx])
    else:
        raise ValueError(f"Unknown objective: {objective}")

    val_vac = float(np.real(np.vdot(c_obj, E_vac)))
    val_full = float(np.real(np.vdot(c_obj, E_full)))

    return {
        "dim": 2, "N": N, "Lg": Lg, "Nx": Lg, "Ny": Lg, "n": n,
        "k0h": k0h, "k0h2": k0h2, "ppw": ppw,
        "chi_c": complex(chi_c), "sc": complex(sc),
        "sigma_pml": sigma_pml, "w_pad": w_pad, "w_pml": w_pml,
        "L0": L0, "L1": L1, "Lbg": Lbg,
        "chi_bg_flat": chi_bg_flat,
        "design_idx": design_idx, "nd_idx": nd_idx,
        "xi": xi, "src_idx": src_idx, "tar_idx": tar_idx,
        "E_vac": E_vac, "E_full": E_full,
        "P_vac": P_vac, "val_vac": val_vac, "val_full": val_full,
        "c_obj": c_obj, "objective": objective,
    }


def build_3d_scalar_qcqp(N, w_pad=1, w_pml=2, ppw=10, chi_c=4.0 + 0.2j,
                         sigma_pml=2.0, objective="ldos"):
    """3D scalar Helmholtz FDFD binary-material local-constraint QCQP on Lg^3 cube."""
    Lg = N + 2 * (w_pad + w_pml)
    n = Lg * Lg * Lg
    k0h = 2.0 * np.pi / ppw
    k0h2 = k0h * k0h

    e1 = np.ones(Lg)
    T1 = sp.diags([-e1, 2.0 * e1, -e1], [-1, 0, 1], shape=(Lg, Lg), format="csc")
    I1 = sp.eye(Lg, format="csc")
    I2 = sp.eye(Lg * Lg, format="csc")
    neg_lap_2d = sp.kron(I1, T1, format="csc") + sp.kron(T1, I1, format="csc")
    neg_lap = sp.kron(I1, neg_lap_2d, format="csc") + sp.kron(T1, I2, format="csc")
    L0 = (neg_lap - k0h2 * sp.eye(n, format="csc")).astype(np.complex128).tocsr()

    lo = w_pml + w_pad
    hi = lo + N
    is_design = np.zeros((Lg, Lg, Lg), dtype=bool)
    is_design[lo:hi, lo:hi, lo:hi] = True

    chi_bg = np.zeros((Lg, Lg, Lg), dtype=np.complex128)
    if w_pml > 0:
        idx = np.arange(Lg)
        d = np.maximum(0, np.maximum(w_pml - idx, idx - (Lg - 1 - w_pml))) / float(w_pml)
        s3 = np.maximum(d[:, None, None], np.maximum(d[None, :, None], d[None, None, :]))
        chi_bg = 1j * sigma_pml * (s3 * s3)

    chi_bg_flat = chi_bg.ravel()
    design_idx = np.flatnonzero(is_design.ravel()).astype(np.int32)
    nd_idx = np.flatnonzero(~is_design.ravel()).astype(np.int32)
    assert len(design_idx) == N ** 3

    sc = k0h2 * chi_c
    L1 = (L0 - sc * sp.eye(n, format="csr")).tocsr()
    Lbg = (L0 - k0h2 * sp.diags(chi_bg_flat, format="csr")).tocsr()

    sx, sy, sz = lo - 1, Lg // 2, Lg // 2
    src_idx = (sx * Lg + sy) * Lg + sz
    assert not is_design[sx, sy, sz]
    xi = np.zeros(n, dtype=np.complex128)
    xi[src_idx] = 1.0

    E_vac = spla.spsolve(Lbg.tocsc(), xi)
    P_vac = float(np.imag(np.vdot(xi, E_vac)))

    chi_full = chi_bg_flat.copy()
    chi_full[design_idx] = chi_c
    L_full = (L0 - k0h2 * sp.diags(chi_full, format="csr")).tocsc()
    E_full = spla.spsolve(L_full, xi)

    if objective == "ldos":
        c_obj = (1j * xi) / P_vac
        tar_idx = src_idx
    else:
        raise ValueError(objective)

    return {
        "dim": 3, "N": N, "Lg": Lg, "Nx": Lg, "Ny": Lg, "Nz": Lg, "n": n,
        "k0h": k0h, "k0h2": k0h2, "ppw": ppw,
        "chi_c": complex(chi_c), "sc": complex(sc),
        "sigma_pml": sigma_pml, "w_pad": w_pad, "w_pml": w_pml,
        "L0": L0, "L1": L1, "Lbg": Lbg,
        "chi_bg_flat": chi_bg_flat,
        "design_idx": design_idx, "nd_idx": nd_idx,
        "xi": xi, "src_idx": src_idx, "tar_idx": tar_idx,
        "E_vac": E_vac, "E_full": E_full,
        "P_vac": P_vac,
        "val_vac": float(np.real(np.vdot(c_obj, E_vac))),
        "val_full": float(np.real(np.vdot(c_obj, E_full))),
        "c_obj": c_obj, "objective": objective,
    }


def eval_binary_design(prob, bits):
    chi = prob["chi_bg_flat"].copy()
    chi[prob["design_idx"]] = np.where(bits, prob["chi_c"], 0.0)
    L = (prob["L0"] - prob["k0h2"] * sp.diags(chi, format="csr")).tocsc()
    E = spla.spsolve(L, prob["xi"])
    return float(np.real(np.vdot(prob["c_obj"], E))), E


def best_heuristic_design(prob, psi_hint=None, max_evals=200):
    """Cheap physical lower bound on p*_phys from vac, full, SDP-hint rounded, and greedy flips."""
    n_d = len(prob["design_idx"])
    candidates = [
        np.zeros(n_d, dtype=bool),
        np.ones(n_d, dtype=bool),
    ]
    if psi_hint is not None:
        r0 = np.abs((prob["L0"] @ psi_hint - prob["xi"])[prob["design_idx"]])
        r1 = np.abs((prob["L1"] @ psi_hint - prob["xi"])[prob["design_idx"]])
        candidates.append(r1 < r0)
    best_val = -np.inf
    best_bits = None
    for b in candidates:
        v, _ = eval_binary_design(prob, b)
        if v > best_val:
            best_val, best_bits = v, b.copy()

    # Single-pass coordinate ascent if small enough
    evals = len(candidates)
    if n_d <= 256 and evals < max_evals:
        bits = best_bits.copy()
        rng = np.random.default_rng(0)
        for idx in rng.permutation(n_d):
            if evals >= max_evals:
                break
            bits[idx] = not bits[idx]
            v, _ = eval_binary_design(prob, bits)
            evals += 1
            if v > best_val:
                best_val = v
                best_bits = bits.copy()
            else:
                bits[idx] = not bits[idx]
    return best_val, best_bits
