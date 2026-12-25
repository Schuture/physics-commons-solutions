#!/usr/bin/env python3
"""Self-contained primitive-cell plane-wave GTH pseudopotential DFT, DFPT1,
and second-order Sternheimer DFPT2 solver (with BvK supercell FD comparator).

Formulation:
  Exact gauge-invariant active-passive (A/B) density-matrix perturbation theory
  for general monochromatic atomic displacements (kappa1, alpha1, q) and
  (kappa2, alpha2, q') with arbitrary unequal wavevectors q, q'.
  Covers both insulators (T = 0 step occupation) and semimetals/metals
  (finite-T Fermi-Dirac smearing with exact confluent divided differences D1, D2
  and second-order Fermi-level shift d2 E_F when q + q' = 0 (mod G)).

Units: Hartree atomic units throughout (hbar = m_e = e = 1).
  1 Ha = 2 Ry = 27.211386245988 eV
  1 Bohr = 0.529177210903 Angstrom
  1 amu = 1822.888486209 m_e

Author: swarm worker triage-corr (PC-006980)
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import fft as spfft
from scipy.linalg import eigh
from scipy.special import erfc

from pyscf.dft import libxc
from pyscf.pbc.gto import Cell
from pyscf.pbc.gto.pseudo import pp as gth_pp

HA_TO_EV = 27.211386245988
RY_TO_HA = 0.5
ANG_TO_BOHR = 1.0 / 0.529177210903
AMU_TO_ME = 1822.888486209
HA_TO_THZ = 6579.683920502  # 1 Ha / (2 pi hbar) in THz
HA_TO_CM1 = 219474.63136320


# ---------------------------------------------------------------------------
# Smooth FFT sizing & occupation / divided-difference helpers
# ---------------------------------------------------------------------------
def _next_smooth(n: int) -> int:
    """Smallest integer >= n factoring into 2, 3, 5."""
    n = max(1, int(n))
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 1


def fermi(x: np.ndarray | float, sigma: float):
    if sigma == 0.0:
        if np.ndim(x) == 0:
            return 1.0 if float(x) < 0.0 else 0.0
        return (np.asarray(x) < 0.0).astype(float)
    z = np.clip(np.asarray(x) / sigma, -500.0, 500.0)
    out = 1.0 / (np.exp(z) + 1.0)
    return float(out) if np.ndim(x) == 0 else out


def dfermi(x: np.ndarray | float, sigma: float):
    if sigma == 0.0:
        return 0.0 if np.ndim(x) == 0 else np.zeros_like(x, dtype=float)
    f = fermi(x, sigma)
    return -f * (1.0 - f) / sigma


def d3fermi(x: np.ndarray | float, sigma: float):
    if sigma == 0.0:
        return 0.0 if np.ndim(x) == 0 else np.zeros_like(x, dtype=float)
    f = fermi(x, sigma)
    return -f * (1.0 - f) * (1.0 - 6.0 * f + 6.0 * f * f) / (sigma ** 3)


def div_diff_1(x: float, y: float, sigma: float) -> float:
    """Exact [f(x) - f(y)] / (x - y) with smooth confluent limit."""
    if sigma == 0.0:
        if x < 0.0 and y < 0.0:
            return 0.0
        if x >= 0.0 and y >= 0.0:
            return 0.0
        if abs(x - y) < 1e-13:
            return 0.0
        return (fermi(x, 0.0) - fermi(y, 0.0)) / (x - y)
    diff = x - y
    if abs(diff) > 1e-3 * sigma:
        return (fermi(x, sigma) - fermi(y, sigma)) / diff
    m = 0.5 * (x + y)
    return float(dfermi(m, sigma) + (diff * diff / 24.0) * d3fermi(m, sigma))


def div_diff_1_mat(ex: np.ndarray, ey: np.ndarray, sigma: float) -> np.ndarray:
    """Vectorized D1(ex[i], ey[j])."""
    nx, ny = len(ex), len(ey)
    if sigma == 0.0:
        fx = (ex < 0.0).astype(float)[:, None]
        fy = (ey < 0.0).astype(float)[None, :]
        diff = ex[:, None] - ey[None, :]
        out = np.zeros((nx, ny), dtype=float)
        mask = np.abs(fx - fy) > 0.5
        out[mask] = (fx - fy)[mask] / diff[mask]
        return out
    diff = ex[:, None] - ey[None, :]
    fx = fermi(ex, sigma)[:, None]
    fy = fermi(ey, sigma)[None, :]
    mid = 0.5 * (ex[:, None] + ey[None, :])
    near = np.abs(diff) <= 1e-3 * sigma
    out = np.empty((nx, ny), dtype=float)
    out[~near] = (fx - fy)[~near] / diff[~near]
    if np.any(near):
        mn = mid[near]
        dn = diff[near]
        out[near] = dfermi(mn, sigma) + (dn * dn / 24.0) * d3fermi(mn, sigma)
    return out


_CONTOUR_M = 24
_CONTOUR_ANG = np.linspace(0.0, 2.0 * np.pi, _CONTOUR_M, endpoint=False)
_CONTOUR_EXP = np.exp(1j * _CONTOUR_ANG)


def div_diff_2_tensor(ex: np.ndarray, em: np.ndarray, ey: np.ndarray, sigma: float) -> np.ndarray:
    """Vectorized symmetric 2nd divided difference D2(ex[i], em[m], ey[j])."""
    nx, nm, ny = len(ex), len(em), len(ey)
    if sigma == 0.0:
        # On active manifold of an insulator all f=1 -> D2 = 0 identically.
        if np.all(ex < 0.0) and np.all(em < 0.0) and np.all(ey < 0.0):
            return np.zeros((nx, nm, ny), dtype=float)
        out = np.zeros((nx, nm, ny), dtype=float)
        for i in range(nx):
            for m in range(nm):
                for j in range(ny):
                    a, b, c = sorted((float(ex[i]), float(em[m]), float(ey[j])))
                    if c - a < 1e-12:
                        continue
                    out[i, m, j] = (div_diff_1(b, c, 0.0) - div_diff_1(a, b, 0.0)) / (c - a)
        return out

    # Sort (ex, em, ey) pointwise into a <= b <= c
    X = np.broadcast_to(ex[:, None, None], (nx, nm, ny))
    Y = np.broadcast_to(em[None, :, None], (nx, nm, ny))
    Z = np.broadcast_to(ey[None, None, :], (nx, nm, ny))
    stack = np.stack([X, Y, Z], axis=-1)
    stack.sort(axis=-1)
    a, b, c = stack[..., 0], stack[..., 1], stack[..., 2]
    span = c - a
    out = np.empty((nx, nm, ny), dtype=float)
    far = span > 2e-2 * sigma
    if np.any(far):
        af, bf, cf = a[far], b[far], c[far]
        # Evaluate D1(a,b) and D1(b,c) stably
        dab = bf - af
        fa, fb, fc = fermi(af, sigma), fermi(bf, sigma), fermi(cf, sigma)
        mab = 0.5 * (af + bf)
        near_ab = dab <= 1e-3 * sigma
        d1_ab = np.empty_like(af)
        d1_ab[~near_ab] = (fb[~near_ab] - fa[~near_ab]) / dab[~near_ab]
        if np.any(near_ab):
            d1_ab[near_ab] = dfermi(mab[near_ab], sigma) + (dab[near_ab] ** 2 / 24.0) * d3fermi(mab[near_ab], sigma)
        dbc = cf - bf
        mbc = 0.5 * (bf + cf)
        near_bc = dbc <= 1e-3 * sigma
        d1_bc = np.empty_like(cf)
        d1_bc[~near_bc] = (fc[~near_bc] - fb[~near_bc]) / dbc[~near_bc]
        if np.any(near_bc):
            d1_bc[near_bc] = dfermi(mbc[near_bc], sigma) + (dbc[near_bc] ** 2 / 24.0) * d3fermi(mbc[near_bc], sigma)
        out[far] = (d1_bc - d1_ab) / (cf - af)
    near = ~far
    if np.any(near):
        an, bn, cn = a[near], b[near], c[near]
        mn = (an + bn + cn) / 3.0
        r = 0.3 * sigma
        zz = mn[:, None] + r * _CONTOUR_EXP[None, :]
        fz = 1.0 / (np.exp(np.clip(zz / sigma, -500.0, 500.0)) + 1.0)
        dz = r * _CONTOUR_EXP[None, :]
        vals = fz * dz / ((zz - an[:, None]) * (zz - bn[:, None]) * (zz - cn[:, None]))
        out[near] = np.real(np.mean(vals, axis=1))
    return out


def wrap_q_frac(q_frac: np.ndarray) -> np.ndarray:
    """Wrap fractional wavevector to [0, 1)."""
    w = np.mod(np.asarray(q_frac, dtype=float), 1.0)
    w[np.abs(w - 1.0) < 1e-12] = 0.0
    w[np.abs(w) < 1e-12] = 0.0
    return w


def wrap_q_sym(q_frac: np.ndarray) -> np.ndarray:
    """Wrap fractional wavevector to (-0.5, 0.5]."""
    w = np.mod(np.asarray(q_frac, dtype=float) + 0.5, 1.0) - 0.5
    w[np.abs(w + 0.5) < 1e-12] = 0.5
    w[np.abs(w) < 1e-12] = 0.0
    return w


# ---------------------------------------------------------------------------
# Anderson / Pulay mixer
# ---------------------------------------------------------------------------
class AndersonMixer:
    def __init__(self, beta: float = 0.5, m: int = 8, reg: float = 1e-10):
        self.beta = beta
        self.m = m
        self.reg = reg
        self.xs: List[np.ndarray] = []
        self.fs: List[np.ndarray] = []

    def update(self, x: np.ndarray, f_val: np.ndarray) -> np.ndarray:
        """Update x toward fixed point f_val(x) == x; residual r = f_val - x."""
        r = f_val - x
        xf = x.ravel()
        rf = r.ravel()
        self.xs.append(xf.copy())
        self.fs.append(rf.copy())
        if len(self.xs) > self.m + 1:
            self.xs.pop(0)
            self.fs.pop(0)
        k = len(self.xs) - 1
        if k == 0:
            return x + self.beta * r
        # dF[:, j] = f_{j+1} - f_j
        dX = np.column_stack([self.xs[j + 1] - self.xs[j] for j in range(k)])
        dF = np.column_stack([self.fs[j + 1] - self.fs[j] for j in range(k)])
        # Solve min ||rf - dF c||_2
        A = dF.conj().T @ dF
        diag_max = float(np.max(np.abs(np.diag(A)))) if k > 0 else 1.0
        A += self.reg * max(diag_max, 1e-16) * np.eye(k)
        rhs = dF.conj().T @ rf
        try:
            c = np.linalg.solve(A, rhs)
        except np.linalg.LinAlgError:
            return x + self.beta * r
        x_bar = xf - dX @ c
        r_bar = rf - dF @ c
        out = x_bar + self.beta * r_bar
        return out.reshape(x.shape)


# ---------------------------------------------------------------------------
# Crystal & PW / GTH setup
# ---------------------------------------------------------------------------
@dataclass
class AtomSpec:
    symbol: str
    frac: np.ndarray  # (3,)
    mass: float       # electron masses


class PWCrystal:
    """Plane-wave crystal representation with exact GTH separable PPs."""

    def __init__(
        self,
        a: np.ndarray,
        atoms: List[Tuple[str, Tuple[float, float, float]]],
        masses_amu: List[float],
        kmesh: Tuple[int, int, int] = (2, 2, 2),
        ecut_ry: float = 40.0,
        pseudo: str = "gth-pade",
        xc: str = "LDA_X,LDA_C_VWN",
        sigma_ha: float = 0.0,
        fft_mesh: Optional[Tuple[int, int, int]] = None,
        kshift: Tuple[float, float, float] = (0.0, 0.0, 0.0),
        n_threads: int = 4,
        compute_ewald: bool = True,
    ):
        self.a = np.asarray(a, dtype=float)  # rows are a1, a2, a3 (Bohr)
        self.omega = abs(float(np.linalg.det(self.a)))
        self.b = 2.0 * np.pi * np.linalg.inv(self.a).T  # rows are b1, b2, b3
        self.atoms = [
            AtomSpec(sym, np.asarray(frac, dtype=float), m * AMU_TO_ME)
            for (sym, frac), m in zip(atoms, masses_amu)
        ]
        self.natm = len(self.atoms)
        self.tau = np.array([at.frac @ self.a for at in self.atoms], dtype=float)
        self.kmesh = tuple(int(x) for x in kmesh)
        self.ecut_ry = float(ecut_ry)
        self.ecut = float(ecut_ry) * RY_TO_HA
        self.pseudo_name = pseudo
        self.xc = xc
        self.sigma = float(sigma_ha)
        self.kshift = np.asarray(kshift, dtype=float)
        self.n_threads = int(n_threads)

        # Build PySCF Cell solely to load exact GTH parameters and ionic charges
        unique_syms = list(dict.fromkeys(at.symbol for at in self.atoms))
        pcell = Cell()
        pcell.atom = [[at.symbol, tuple(at.frac @ self.a)] for at in self.atoms]
        pcell.a = self.a
        pcell.unit = "Bohr"
        pcell.pseudo = pseudo
        pcell.basis = "gth-szv"
        pcell.dimension = 3
        pcell.verbose = 0
        # Determine spin just to avoid odd-electron error in Cell.build
        sym_cell_info = {}
        self.zion = np.zeros(self.natm, dtype=float)
        self.pp_params = []
        for sym in unique_syms:
            tc = Cell()
            tc.atom = [[sym, (0.0, 0.0, 0.0)]]
            tc.a = np.eye(3) * 10.0
            tc.unit = "Bohr"
            tc.pseudo = pseudo
            tc.basis = "gth-szv"
            tc.spin = 1 if sym in ("Li", "F", "H", "Na", "Cl", "B", "N", "P") else 0
            tc.verbose = 0
            try:
                tc.build()
            except RuntimeError:
                tc.spin = 1 - tc.spin
                tc.build()
            sym_cell_info[sym] = (float(tc.atom_charge(0)), tc._pseudo[sym])
        for ia, at in enumerate(self.atoms):
            z, pp = sym_cell_info[at.symbol]
            self.zion[ia] = z
            self.pp_params.append(pp)
        self.nelec = int(round(np.sum(self.zion)))
        assert abs(self.nelec - np.sum(self.zion)) < 1e-8
        assert self.nelec % 2 == 0, "Spin-unpolarized closed-shell even nelec required"
        self.nocc = self.nelec // 2

        # Keep a lightweight Cell object matching this crystal for pyscf GTH helper calls
        pcell.spin = 0
        pcell.build(dump_input=False)
        self._pcell = pcell

        # Unpack nonlocal projector matrices h_mat[ia]: (nproj, nproj)
        self.h_mats: List[np.ndarray] = []
        self.proj_specs: List[List[Tuple[int, int, int, float]]] = []  # (l, m, i, rl)
        for ia in range(self.natm):
            pp = self.pp_params[ia]
            specs = []
            blocks = []
            for l, proj in enumerate(pp[5:]):
                rl, nl, hl = proj[:3]
                hl_arr = np.asarray(hl, dtype=float)
                if nl == 0:
                    continue
                for m in range(-l, l + 1):
                    for i in range(nl):
                        specs.append((l, m, i, float(rl)))
                    blocks.append(hl_arr)
            if specs:
                nproj = len(specs)
                Hmat = np.zeros((nproj, nproj), dtype=float)
                off = 0
                for blk in blocks:
                    sz = blk.shape[0]
                    Hmat[off : off + sz, off : off + sz] = blk
                    off += sz
                self.h_mats.append(Hmat)
            else:
                self.h_mats.append(np.zeros((0, 0), dtype=float))
            self.proj_specs.append(specs)

        # Density/potential FFT grid (supports |G| <= 2*G_cut, i.e. E_cut_rho = 4*E_cut)
        gcut = math.sqrt(2.0 * self.ecut)
        if fft_mesh is None:
            # Distance between adjacent planes is 2*pi/|a_i| -> max integer along i is ceil(2*gcut*|a_i|/(2*pi))
            a_norms = np.linalg.norm(self.a, axis=1)
            n_req = [int(math.ceil(2.0 * (2.0 * gcut) * an / (2.0 * np.pi))) + 1 for an in a_norms]
            # Even smooth sizes for clean Nyquist handling
            self.fft_mesh = tuple(_next_smooth(n + (n % 2)) for n in n_req)
        else:
            self.fft_mesh = tuple(int(x) for x in fft_mesh)
        self.nr = int(np.prod(self.fft_mesh))
        nr1, nr2, nr3 = self.fft_mesh

        # FFT integer frequencies (standard numpy/scipy ordering)
        f1 = np.fft.fftfreq(nr1, d=1.0 / nr1).round().astype(int)
        f2 = np.fft.fftfreq(nr2, d=1.0 / nr2).round().astype(int)
        f3 = np.fft.fftfreq(nr3, d=1.0 / nr3).round().astype(int)
        G1, G2, G3 = np.meshgrid(f1, f2, f3, indexing="ij")
        self.G_int = np.stack([G1.ravel(), G2.ravel(), G3.ravel()], axis=1)  # (nr, 3)
        self.Gv = self.G_int @ self.b  # (nr, 3)
        self.G2 = np.sum(self.Gv * self.Gv, axis=1)
        # Real-space fractional coords m/nr for phase factors exp(i K_wrap . r)
        r1 = np.arange(nr1) / nr1
        r2 = np.arange(nr2) / nr2
        r3 = np.arange(nr3) / nr3
        R1, R2, R3 = np.meshgrid(r1, r2, r3, indexing="ij")
        self.r_frac = np.stack([R1, R2, R3], axis=-1)  # (nr1, nr2, nr3, 3)

        # Canonical uniform k-grid in [0, 1)^3
        N1, N2, N3 = self.kmesh
        self.nk = N1 * N2 * N3
        k_list = []
        self.k_index_map: Dict[Tuple[int, int, int], int] = {}
        for i1 in range(N1):
            for i2 in range(N2):
                for i3 in range(N3):
                    kf = wrap_q_frac(np.array([i1 / N1, i2 / N2, i3 / N3]) + self.kshift)
                    idx = len(k_list)
                    k_list.append(kf)
                    self.k_index_map[(i1, i2, i3)] = idx
        self.k_fracs = np.array(k_list, dtype=float)  # (nk, 3)
        self.k_carts = self.k_fracs @ self.b          # (nk, 3)

        # Build per-k plane-wave basis: 0.5 * |k + g @ B|^2 <= ecut
        # Cache extra arbitrary k-points (for incommensurate q, q' tests)
        self._kbasis_cache: Dict[Tuple[float, float, float], Dict] = {}
        self.kbasis = [self._get_kbasis(self.k_fracs[ik]) for ik in range(self.nk)]

        # Precompute Ewald energy (and cache eta); skip for displaced supercell potential-only SCFs
        if compute_ewald:
            self.e_ewald, self._ewald_eta = self._compute_ewald()
        else:
            self.e_ewald, self._ewald_eta = 0.0, 1.5 / (self.omega ** (1.0 / 3.0))
        # Precompute G=0 non-divergent local PP constant (for total energy comparison)
        vloc_g0 = self._eval_gth_vlocG_raw(np.zeros((1, 3)))  # (natm, 1)
        self.e_g0 = self.nelec / self.omega * float(np.sum(-vloc_g0[:, 0]))

    def _kkey(self, k_frac: np.ndarray) -> Tuple[float, float, float]:
        w = wrap_q_frac(k_frac)
        return tuple(np.round(w, 12).tolist())

    def _get_kbasis(self, k_frac: np.ndarray) -> Dict:
        key = self._kkey(k_frac)
        if key in self._kbasis_cache:
            return self._kbasis_cache[key]
        kf = np.array(key, dtype=float)
        kc = kf @ self.b
        # Bound integer g range tightly
        gcut = math.sqrt(2.0 * self.ecut)
        a_norms = np.linalg.norm(self.a, axis=1)
        gmax = [int(math.ceil((gcut + np.linalg.norm(kc)) * an / (2.0 * np.pi))) + 1 for an in a_norms]
        ranges = [np.arange(-gm, gm + 1) for gm in gmax]
        g1, g2, g3 = np.meshgrid(*ranges, indexing="ij")
        g_all = np.stack([g1.ravel(), g2.ravel(), g3.ravel()], axis=1)
        K_all = g_all @ self.b + kc[None, :]
        ke_all = 0.5 * np.sum(K_all * K_all, axis=1)
        mask = ke_all <= self.ecut + 1e-12
        g_int = g_all[mask]
        K = K_all[mask]
        ke = ke_all[mask]
        nr1, nr2, nr3 = self.fft_mesh
        # Verify no aliasing on FFT mesh
        assert np.all(np.abs(g_int[:, 0]) < nr1 // 2)
        assert np.all(np.abs(g_int[:, 1]) < nr2 // 2)
        assert np.all(np.abs(g_int[:, 2]) < nr3 // 2)
        ix = g_int[:, 0] % nr1
        iy = g_int[:, 1] % nr2
        iz = g_int[:, 2] % nr3
        fft_idx = (ix * nr2 + iy) * nr3 + iz

        # Nonlocal GTH projectors at K = k + G (centered at origin; multiply by exp(-i K . tau_a))
        projs_bare = self._eval_gth_projs_bare(K)
        projs = [
            projs_bare[ia] * np.exp(-1j * (K @ self.tau[ia]))[:, None]
            if projs_bare[ia].shape[1] > 0
            else projs_bare[ia]
            for ia in range(self.natm)
        ]
        # Packed nonlocal projectors across all atoms for fast vectorized apply_vnl
        B_cols = [p for p in projs if p.shape[1] > 0]
        if B_cols:
            B_all = np.hstack(B_cols)
            n_tot_p = B_all.shape[1]
            H_all = np.zeros((n_tot_p, n_tot_p), dtype=float)
            off = 0
            for ia in range(self.natm):
                sz = projs[ia].shape[1]
                if sz > 0:
                    H_all[off : off + sz, off : off + sz] = self.h_mats[ia]
                    off += sz
        else:
            B_all = np.zeros((len(ke), 0), dtype=complex)
            H_all = np.zeros((0, 0), dtype=float)
        info = {
            "k_frac": kf,
            "k_cart": kc,
            "g_int": g_int,
            "K": K,
            "ke": ke,
            "npw": len(ke),
            "fft_idx": fft_idx,
            "projs_bare": projs_bare,
            "projs": projs,
            "B_all": B_all,
            "H_all": H_all,
        }
        self._kbasis_cache[key] = info
        return info

    def _eval_gth_vlocG_raw(self, Gv: np.ndarray) -> np.ndarray:
        """Return PySCF positive-convention vlocG (natm, nG); electronic V_loc = -vlocG / omega."""
        G2 = np.sum(Gv * Gv, axis=1)
        g0 = G2 < 1e-24
        coulG = np.zeros_like(G2)
        coulG[~g0] = 4.0 * np.pi / G2[~g0]
        vlocG = np.zeros((self.natm, len(G2)), dtype=float)
        for ia in range(self.natm):
            Z = self.zion[ia]
            pp = self.pp_params[ia]
            rloc, nexp, cexp = pp[1:4]
            G2_red = G2 * rloc * rloc
            v = Z * coulG * np.exp(-0.5 * G2_red)
            v[g0] += -2.0 * np.pi * Z * rloc * rloc
            cfacs = np.zeros_like(G2)
            if nexp >= 1:
                cfacs += cexp[0]
            if nexp >= 2:
                cfacs += cexp[1] * (3.0 - G2_red)
            if nexp >= 3:
                cfacs += cexp[2] * (15.0 - 10.0 * G2_red + G2_red ** 2)
            if nexp >= 4:
                cfacs += cexp[3] * (105.0 - 105.0 * G2_red + 21.0 * G2_red ** 2 - G2_red ** 3)
            v -= (2.0 * np.pi) ** 1.5 * (rloc ** 3) * np.exp(-0.5 * G2_red) * cfacs
            vlocG[ia] = v
        return vlocG

    def _eval_gth_projs_bare(self, K: np.ndarray) -> List[np.ndarray]:
        """Return bare GTH projectors tilde_beta_a(K) = int e^{-i K.r} p(r) Y_lm(r) dr.
        Shape (len(K), nproj_a). Note pyscf get_gth_projG gives conj of this.
        """
        Ks, thetas, phis = gth_pp.cart2polar(K)
        out = []
        for ia in range(self.natm):
            specs = self.proj_specs[ia]
            if not specs:
                out.append(np.zeros((len(K), 0), dtype=complex))
                continue
            cols = []
            for l, m, i, rl in specs:
                ang = gth_pp.Ylm(l, m, thetas, phis)  # Y_lm(hat K)
                rad = gth_pp.projG_li(Ks, l, i, rl)
                cols.append(((-1j) ** l) * rad * ang)
            out.append(np.column_stack(cols))
        return out

    def _compute_ewald(self) -> Tuple[float, float]:
        """Standard 3D Ewald ion-ion energy with neutralizing background."""
        eta = 1.5 / (self.omega ** (1.0 / 3.0))
        # Real-space cutoff
        rcut = 6.5 / eta
        # Bounding cell repeats
        b_norms = np.linalg.norm(self.b, axis=1)
        rmax = [int(math.ceil(rcut * bn / (2.0 * np.pi))) + 1 for bn in b_norms]
        e_real = 0.0
        for i1 in range(-rmax[0], rmax[0] + 1):
            for i2 in range(-rmax[1], rmax[1] + 1):
                for i3 in range(-rmax[2], rmax[2] + 1):
                    R = i1 * self.a[0] + i2 * self.a[1] + i3 * self.a[2]
                    for ia in range(self.natm):
                        for ja in range(self.natm):
                            if ia == ja and i1 == 0 and i2 == 0 and i3 == 0:
                                continue
                            d = np.linalg.norm(self.tau[ia] - self.tau[ja] - R)
                            if d < rcut:
                                e_real += 0.5 * self.zion[ia] * self.zion[ja] * erfc(eta * d) / d
        # Reciprocal space
        gcut = 2.0 * eta * 6.5
        a_norms = np.linalg.norm(self.a, axis=1)
        gmax = [int(math.ceil(gcut * an / (2.0 * np.pi))) + 1 for an in a_norms]
        g1, g2, g3 = np.meshgrid(
            np.arange(-gmax[0], gmax[0] + 1),
            np.arange(-gmax[1], gmax[1] + 1),
            np.arange(-gmax[2], gmax[2] + 1),
            indexing="ij",
        )
        g_int = np.stack([g1.ravel(), g2.ravel(), g3.ravel()], axis=1)
        Gv = g_int @ self.b
        G2 = np.sum(Gv * Gv, axis=1)
        mask = (G2 > 1e-20) & (G2 <= gcut * gcut)
        Gv, G2 = Gv[mask], G2[mask]
        sf = np.sum(self.zion[:, None] * np.exp(-1j * (self.tau @ Gv.T)), axis=0)
        e_rec = (2.0 * np.pi / self.omega) * float(np.sum(np.exp(-G2 / (4.0 * eta * eta)) / G2 * np.abs(sf) ** 2))
        e_self = -(eta / math.sqrt(np.pi)) * float(np.sum(self.zion ** 2))
        e_bg = -(np.pi / (2.0 * eta * eta * self.omega)) * float(np.sum(self.zion)) ** 2
        return e_real + e_rec + e_self + e_bg, eta

    def ewald_dynamical_matrix(self, q_cart: np.ndarray) -> np.ndarray:
        """Exact 3D Ewald contribution to force-constant matrix C_{a1 x1, a2 x2}(q)."""
        eta = self._ewald_eta
        nat = self.natm
        C = np.zeros((3 * nat, 3 * nat), dtype=complex)
        # Reciprocal part
        gcut = 2.0 * eta * 6.5
        a_norms = np.linalg.norm(self.a, axis=1)
        gmax = [int(math.ceil((gcut + np.linalg.norm(q_cart)) * an / (2.0 * np.pi))) + 1 for an in a_norms]
        g1, g2, g3 = np.meshgrid(
            np.arange(-gmax[0], gmax[0] + 1),
            np.arange(-gmax[1], gmax[1] + 1),
            np.arange(-gmax[2], gmax[2] + 1),
            indexing="ij",
        )
        Gv = np.stack([g1.ravel(), g2.ravel(), g3.ravel()], axis=1) @ self.b
        pref = 4.0 * np.pi / self.omega
        # q+G terms
        K = Gv + q_cart[None, :]
        K2 = np.sum(K * K, axis=1)
        mask = (K2 > 1e-18) & (K2 <= gcut * gcut)
        K, K2 = K[mask], K2[mask]
        wt = pref * np.exp(-K2 / (4.0 * eta * eta)) / K2
        ph = np.exp(1j * (self.tau @ K.T))  # (nat, nK)
        for a1 in range(nat):
            for a2 in range(nat):
                zz = self.zion[a1] * self.zion[a2]
                fac = zz * wt * ph[a1] * ph[a2].conj()
                C[3 * a1 : 3 * a1 + 3, 3 * a2 : 3 * a2 + 3] += (K.T * fac[None, :]) @ K
        # q=0 subtraction on diagonal blocks (ASR)
        G2 = np.sum(Gv * Gv, axis=1)
        m0 = (G2 > 1e-18) & (G2 <= gcut * gcut)
        G0, G02 = Gv[m0], G2[m0]
        wt0 = pref * np.exp(-G02 / (4.0 * eta * eta)) / G02
        ph0 = np.exp(1j * (self.tau @ G0.T))
        for a1 in range(nat):
            blk = np.zeros((3, 3), dtype=complex)
            for a2 in range(nat):
                zz = self.zion[a1] * self.zion[a2]
                fac = zz * wt0 * ph0[a1] * ph0[a2].conj()
                blk += (G0.T * fac[None, :]) @ G0
            C[3 * a1 : 3 * a1 + 3, 3 * a1 : 3 * a1 + 3] -= blk

        # Real-space part
        rcut = 6.5 / eta
        b_norms = np.linalg.norm(self.b, axis=1)
        rmax = [int(math.ceil(rcut * bn / (2.0 * np.pi))) + 1 for bn in b_norms]
        for i1 in range(-rmax[0], rmax[0] + 1):
            for i2 in range(-rmax[1], rmax[1] + 1):
                for i3 in range(-rmax[2], rmax[2] + 1):
                    R = i1 * self.a[0] + i2 * self.a[1] + i3 * self.a[2]
                    phR = np.exp(-1j * float(np.dot(q_cart, R)))
                    for a1 in range(nat):
                        for a2 in range(nat):
                            if a1 == a2 and i1 == 0 and i2 == 0 and i3 == 0:
                                continue
                            dvec = self.tau[a1] - self.tau[a2] - R
                            d = float(np.linalg.norm(dvec))
                            if d >= rcut:
                                continue
                            ed = eta * d
                            e1 = erfc(ed)
                            g_e = (2.0 * eta / math.sqrt(np.pi)) * math.exp(-ed * ed)
                            # d^2/dr_i dr_j [erfc(eta r)/r] = (3 e1/r^5 + (3/r^4 + 2 eta^2/r^2) g_e) r_i r_j - (e1/r^3 + g_e/r^2) delta_ij
                            t1 = e1 / (d ** 3) + g_e / (d ** 2)
                            t2 = 3.0 * t1 / (d ** 2) + 2.0 * eta * eta * g_e / (d ** 2)
                            H = self.zion[a1] * self.zion[a2] * (t2 * np.outer(dvec, dvec) - t1 * np.eye(3))
                            C[3 * a1 : 3 * a1 + 3, 3 * a2 : 3 * a2 + 3] -= H * phR
                            C[3 * a1 : 3 * a1 + 3, 3 * a1 : 3 * a1 + 3] += H
        return 0.5 * (C + C.conj().T)

    # --- Plane-wave <-> Real-space FFT helpers ---
    def pw_to_r(self, c: np.ndarray, kb: Dict) -> np.ndarray:
        """Transform PW coeffs c (npw,) or (npw, nb) to lattice-periodic u(r) normalized in uc."""
        nr1, nr2, nr3 = self.fft_mesh
        scale = self.nr / math.sqrt(self.omega)
        if c.ndim == 1:
            buf = np.zeros(self.nr, dtype=complex)
            buf[kb["fft_idx"]] = c
            return spfft.ifftn(buf.reshape(nr1, nr2, nr3), workers=self.n_threads) * scale
        nb = c.shape[1]
        buf = np.zeros((nb, self.nr), dtype=complex)
        buf[:, kb["fft_idx"]] = c.T
        out = spfft.ifftn(buf.reshape(nb, nr1, nr2, nr3), axes=(1, 2, 3), workers=self.n_threads) * scale
        return out

    def r_to_pw(self, u_r: np.ndarray, kb: Dict) -> np.ndarray:
        """Transform real-space (nr1, nr2, nr3) or (nb, nr1, nr2, nr3) back to PW coeffs."""
        scale = math.sqrt(self.omega) / self.nr
        if u_r.ndim == 3:
            fg = spfft.fftn(u_r, workers=self.n_threads).ravel()
            return fg[kb["fft_idx"]] * scale
        nb = u_r.shape[0]
        fg = spfft.fftn(u_r, axes=(1, 2, 3), workers=self.n_threads).reshape(nb, self.nr)
        return fg[:, kb["fft_idx"]].T * scale

    def phase_grid(self, K_int: np.ndarray) -> np.ndarray:
        """Compute exp(i K_int . r) on FFT grid for integer reciprocal vector K_int."""
        if np.all(K_int == 0):
            return 1.0
        return np.exp(2j * np.pi * np.tensordot(self.r_frac, K_int, axes=([-1], [0])))

    # --- Local potential & XC ---
    def local_ionic_vG(self) -> np.ndarray:
        vraw = self._eval_gth_vlocG_raw(self.Gv)  # (natm, nr)
        sf = np.exp(-1j * (self.tau @ self.Gv.T))  # (natm, nr)
        vG = np.sum((-vraw / self.omega) * sf, axis=0)
        vG[0] = 0.0
        return vG

    def d1_local_ionic_vr(self, ia: int, alpha: int, q_sym: np.ndarray) -> np.ndarray:
        """Lattice-periodic e^{-i q_sym.r} d_{ia, alpha, q} V_loc(r) on FFT grid."""
        K = self.Gv + (q_sym @ self.b)[None, :]
        K2 = np.sum(K * K, axis=1)
        vraw = self._eval_gth_vlocG_raw(K)[ia]
        dG = (-1j * K[:, alpha]) * (-vraw / self.omega) * np.exp(-1j * (K @ self.tau[ia]))
        dG[K2 < 1e-24] = 0.0
        nr1, nr2, nr3 = self.fft_mesh
        return spfft.ifftn(dG.reshape(nr1, nr2, nr3), workers=self.n_threads) * self.nr

    def d2_local_ionic_vr(self, ia1: int, a1: int, ia2: int, a2: int, q12_sym: np.ndarray) -> np.ndarray:
        """Lattice-periodic e^{-i q12_sym.r} d^2_{1,2} V_loc(r) on FFT grid."""
        nr1, nr2, nr3 = self.fft_mesh
        if ia1 != ia2:
            return np.zeros((nr1, nr2, nr3), dtype=complex)
        K = self.Gv + (q12_sym @ self.b)[None, :]
        K2 = np.sum(K * K, axis=1)
        vraw = self._eval_gth_vlocG_raw(K)[ia1]
        dG = (-K[:, a1] * K[:, a2]) * (-vraw / self.omega) * np.exp(-1j * (K @ self.tau[ia1]))
        dG[K2 < 1e-24] = 0.0
        return spfft.ifftn(dG.reshape(nr1, nr2, nr3), workers=self.n_threads) * self.nr

    def eval_xc(self, rho: np.ndarray, deriv: int = 1):
        """Evaluate LDA XC energy density, vxc, fxc, kxc using libxc."""
        rho_r = np.maximum(np.real(rho).ravel(), 1e-14)
        res = libxc.eval_xc(self.xc, rho_r, spin=0, deriv=deriv)
        exc = res[0].reshape(self.fft_mesh)
        vxc = res[1][0].reshape(self.fft_mesh) if deriv >= 1 else None
        fxc = res[2][0].reshape(self.fft_mesh) if deriv >= 2 else None
        kxc = res[3][0].reshape(self.fft_mesh) if deriv >= 3 else None
        return exc, vxc, fxc, kxc

    def hartree_vr(self, n_r: np.ndarray, q_sym: Optional[np.ndarray] = None) -> np.ndarray:
        """Hartree potential on FFT grid for lattice-periodic density modulation n_q(r) at q_sym."""
        nr1, nr2, nr3 = self.fft_mesh
        nG = spfft.fftn(n_r, workers=self.n_threads).ravel() / self.nr
        if q_sym is None or np.allclose(q_sym, 0.0, atol=1e-12):
            K2 = self.G2
        else:
            K = self.Gv + (q_sym @ self.b)[None, :]
            K2 = np.sum(K * K, axis=1)
        vG = np.zeros_like(nG)
        mask = K2 > 1e-20
        vG[mask] = (4.0 * np.pi / K2[mask]) * nG[mask]
        return spfft.ifftn(vG.reshape(nr1, nr2, nr3), workers=self.n_threads) * self.nr

    # --- Nonlocal GTH operators ---
    def apply_vnl(self, c: np.ndarray, kb: Dict) -> np.ndarray:
        B = kb["B_all"]
        if B.shape[1] == 0:
            return np.zeros_like(c, dtype=complex)
        return (1.0 / self.omega) * (B @ (kb["H_all"] @ (B.conj().T @ c)))

    def apply_dvnl(self, c: np.ndarray, kb0: Dict, kb1: Dict, ia: int, alpha: int) -> np.ndarray:
        """Apply d_{ia, alpha, q} V_nl mapping kb0 (k) -> kb1 (k+q)."""
        B0 = kb0["projs"][ia]
        if B0.shape[1] == 0:
            return np.zeros((kb1["npw"],) + c.shape[1:], dtype=complex)
        B1 = kb1["projs"][ia]
        H = self.h_mats[ia]
        K0a = kb0["K"][:, alpha]
        K1a = kb1["K"][:, alpha]
        inv_om = 1.0 / self.omega
        if c.ndim == 1:
            t1 = (-1j * K1a) * (B1 @ (H @ (B0.conj().T @ c)))
            t2 = B1 @ (H @ (B0.conj().T @ (1j * K0a * c)))
        else:
            t1 = (-1j * K1a)[:, None] * (B1 @ (H @ (B0.conj().T @ c)))
            t2 = B1 @ (H @ (B0.conj().T @ ((1j * K0a)[:, None] * c)))
        return inv_om * (t1 + t2)

    def apply_d2vnl(
        self, c: np.ndarray, kb0: Dict, kb12: Dict, ia1: int, a1: int, ia2: int, a2: int
    ) -> np.ndarray:
        """Apply d^2_{ia1 a1 q, ia2 a2 q'} V_nl mapping kb0 (k) -> kb12 (k+q+q')."""
        if ia1 != ia2:
            return np.zeros((kb12["npw"],) + c.shape[1:], dtype=complex)
        B0 = kb0["projs"][ia1]
        if B0.shape[1] == 0:
            return np.zeros((kb12["npw"],) + c.shape[1:], dtype=complex)
        B1 = kb12["projs"][ia1]
        H = self.h_mats[ia1]
        K0_1, K0_2 = kb0["K"][:, a1], kb0["K"][:, a2]
        K1_1, K1_2 = kb12["K"][:, a1], kb12["K"][:, a2]
        inv_om = 1.0 / self.omega
        # -(K1_1 - K0_1)(K1_2 - K0_2) = -K1_1 K1_2 + K1_1 K0_2 + K1_2 K0_1 - K0_1 K0_2
        def act(v):
            return B1 @ (H @ (B0.conj().T @ v))
        if c.ndim == 1:
            out = (
                -(K1_1 * K1_2) * act(c)
                + K1_1 * act(K0_2 * c)
                + K1_2 * act(K0_1 * c)
                - act((K0_1 * K0_2) * c)
            )
        else:
            out = (
                -(K1_1 * K1_2)[:, None] * act(c)
                + K1_1[:, None] * act(K0_2[:, None] * c)
                + K1_2[:, None] * act(K0_1[:, None] * c)
                - act((K0_1 * K0_2)[:, None] * c)
            )
        return inv_om * out

    # --- Hamiltonian action & eigensolver ---
    def apply_h(self, c: np.ndarray, kb: Dict, v_loc_tot_r: np.ndarray) -> np.ndarray:
        out = (kb["ke"] * c) if c.ndim == 1 else (kb["ke"][:, None] * c)
        u_r = self.pw_to_r(c, kb)
        out = out + self.r_to_pw(v_loc_tot_r * u_r, kb)
        out = out + self.apply_vnl(c, kb)
        return out

    def build_hmat(self, kb: Dict, v_loc_tot_r: np.ndarray) -> np.ndarray:
        """Explicit dense Hamiltonian matrix (for small npw <= ~1200)."""
        nr1, nr2, nr3 = self.fft_mesh
        vG = spfft.fftn(v_loc_tot_r, workers=self.n_threads) / self.nr
        g = kb["g_int"]
        dg = (g[:, None, :] - g[None, :, :])
        ix = dg[..., 0] % nr1
        iy = dg[..., 1] % nr2
        iz = dg[..., 2] % nr3
        H = vG[ix, iy, iz].astype(complex)
        H[np.arange(kb["npw"]), np.arange(kb["npw"])] += kb["ke"]
        inv_om = 1.0 / self.omega
        for ia in range(self.natm):
            B = kb["projs"][ia]
            if B.shape[1] > 0:
                H += inv_om * (B @ self.h_mats[ia] @ B.conj().T)
        return 0.5 * (H + H.conj().T)

    def diag_h(
        self,
        kb: Dict,
        v_loc_tot_r: np.ndarray,
        nbnd: int,
        c_init: Optional[np.ndarray] = None,
        tol: float = 1e-11,
        maxiter: int = 80,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Compute lowest nbnd eigenpairs via dense eigh (small npw) or Davidson (large npw)."""
        npw = kb["npw"]
        nbnd = min(nbnd, npw)
        if npw <= 600:
            H = self.build_hmat(kb, v_loc_tot_r)
            ev, ec = eigh(H, subset_by_index=[0, nbnd - 1])
            return ev, ec
        # Preconditioned block Davidson
        v_avg = float(np.mean(np.real(v_loc_tot_r)))
        diag = kb["ke"] + v_avg
        if c_init is not None and c_init.shape == (npw, nbnd):
            V = c_init.copy()
        else:
            order = np.argsort(diag)[:nbnd]
            V = np.zeros((npw, nbnd), dtype=complex)
            V[order, np.arange(nbnd)] = 1.0
        V, _ = np.linalg.qr(V)
        HV = self.apply_h(V, kb, v_loc_tot_r)
        max_sub = min(npw, max(2 * nbnd + 16, 40))
        evals = np.zeros(nbnd)
        evecs = V
        for _ in range(maxiter):
            Hsub = V.conj().T @ HV
            Hsub = 0.5 * (Hsub + Hsub.conj().T)
            ev_s, ec_s = eigh(Hsub)
            evals = ev_s[:nbnd]
            evecs = V @ ec_s[:, :nbnd]
            Hevecs = HV @ ec_s[:, :nbnd]
            R = Hevecs - evecs * evals[None, :]
            rnorms = np.linalg.norm(R, axis=0)
            unconv = np.where(rnorms > tol)[0]
            if len(unconv) == 0:
                break
            # Diagonal kinetic preconditioner
            denom = diag[:, None] - evals[None, unconv]
            denom = np.where(np.abs(denom) < 0.25, np.sign(denom + 1e-30) * 0.25, denom)
            T = R[:, unconv] / denom
            # Orthogonalize T against V (twice for stability)
            T -= V @ (V.conj().T @ T)
            T -= V @ (V.conj().T @ T)
            norms = np.linalg.norm(T, axis=0)
            keep = norms > 1e-12
            if not np.any(keep):
                break
            T = T[:, keep]
            T, _ = np.linalg.qr(T)
            if V.shape[1] + T.shape[1] > max_sub:
                V = evecs.copy()
                HV = Hevecs.copy()
                T -= V @ (V.conj().T @ T)
                T -= V @ (V.conj().T @ T)
                norms = np.linalg.norm(T, axis=0)
                keep = norms > 1e-12
                if not np.any(keep):
                    break
                T, _ = np.linalg.qr(T[:, keep])
            HT = self.apply_h(T, kb, v_loc_tot_r)
            V = np.hstack([V, T])
            HV = np.hstack([HV, HT])
        return evals, evecs

    def _find_ef(self, evals_list: List[np.ndarray]) -> Tuple[float, List[np.ndarray]]:
        if self.sigma == 0.0:
            vbm = max(ev[self.nocc - 1] for ev in evals_list)
            cbm = min(ev[self.nocc] for ev in evals_list) if all(len(ev) > self.nocc for ev in evals_list) else vbm
            ef = 0.5 * (vbm + cbm)
            occs = []
            for ev in evals_list:
                o = np.zeros_like(ev)
                o[: self.nocc] = 1.0
                occs.append(o)
            return ef, occs
        all_ev = np.concatenate(evals_list)
        target = 0.5 * self.nelec * len(evals_list)
        lo = float(np.min(all_ev)) - 10.0 * self.sigma
        hi = float(np.max(all_ev)) + 10.0 * self.sigma
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if float(np.sum(fermi(all_ev - mid, self.sigma))) > target:
                hi = mid
            else:
                lo = mid
        ef = 0.5 * (lo + hi)
        occs = [fermi(ev - ef, self.sigma) for ev in evals_list]
        return ef, occs

    def run_scf(self, nbnd: Optional[int] = None, tol: float = 1e-12, maxiter: int = 100, eig_tol: float = 1e-12, verbose: bool = False) -> Dict:
        """Self-consistent ground-state DFT calculation."""
        if nbnd is None:
            nbnd = self.nocc + (6 if self.sigma > 0 else 4)
        v_ion_G = self.local_ionic_vG()
        nr1, nr2, nr3 = self.fft_mesh
        v_ion_r = spfft.ifftn(v_ion_G.reshape(nr1, nr2, nr3), workers=self.n_threads) * self.nr
        v_ion_r = np.real(v_ion_r)

        # Uniform initial density
        rho = np.full(self.fft_mesh, self.nelec / self.omega, dtype=float)
        mixer = AndersonMixer(beta=0.5, m=8)
        evals_list = [None] * self.nk
        evecs_list = [None] * self.nk
        ef = 0.0
        occs = None
        for it in range(maxiter):
            v_h = np.real(self.hartree_vr(rho))
            exc, vxc, _, _ = self.eval_xc(rho, deriv=1)
            v_tot = v_ion_r + v_h + vxc
            rho_new = np.zeros(self.fft_mesh, dtype=float)
            for ik in range(self.nk):
                etol_cur = eig_tol if it > 3 else max(eig_tol, 1e-5)
                ev, ec = self.diag_h(self.kbasis[ik], v_tot, nbnd, c_init=evecs_list[ik], tol=etol_cur)
                evals_list[ik] = ev
                evecs_list[ik] = ec
            ef, occs = self._find_ef(evals_list)
            for ik in range(self.nk):
                occ = occs[ik]
                act = occ > 1e-15
                if np.any(act):
                    u_r = self.pw_to_r(evecs_list[ik][:, act], self.kbasis[ik])
                    rho_new += (2.0 / self.nk) * np.sum((np.abs(u_r) ** 2) * occ[act][:, None, None, None], axis=0)
            drho = np.max(np.abs(rho_new - rho))
            drho_l2 = float(np.sqrt(np.mean((rho_new - rho) ** 2)) * self.omega)
            if verbose and (it % 5 == 0 or drho_l2 < tol):
                print(f"  SCF it={it:3d}  drho_l2={drho_l2:.2e}  max|drho|={drho:.2e}  ef={ef:.6f}")
            if drho_l2 < tol and it >= 2:
                rho = rho_new
                break
            rho = np.maximum(np.real(mixer.update(rho, rho_new)), 1e-14)
        else:
            raise RuntimeError(f"SCF did not converge in {maxiter} iters (drho_l2={drho_l2:.2e})")

        v_h = np.real(self.hartree_vr(rho))
        exc, vxc, fxc, kxc = self.eval_xc(rho, deriv=3)
        v_tot = v_ion_r + v_h + vxc
        # One final eigen-polish with tight tolerance
        for ik in range(self.nk):
            ev, ec = self.diag_h(self.kbasis[ik], v_tot, nbnd, c_init=evecs_list[ik], tol=min(eig_tol, 1e-12))
            evals_list[ik] = ev
            evecs_list[ik] = ec
        ef, occs = self._find_ef(evals_list)

        # Total energy (with neutralizing G=0 & Ewald)
        dvol = self.omega / self.nr
        e_band = (2.0 / self.nk) * sum(float(np.sum(ev * occ)) for ev, occ in zip(evals_list, occs))
        e_h = 0.5 * dvol * float(np.sum(rho * v_h))
        e_xc = dvol * float(np.sum(rho * exc))
        e_vxc = dvol * float(np.sum(rho * vxc))
        e_ts = 0.0
        if self.sigma > 0.0:
            for occ in occs:
                m = (occ > 1e-15) & (occ < 1.0 - 1e-15)
                e_ts += (2.0 / self.nk) * self.sigma * float(np.sum(occ[m] * np.log(occ[m]) + (1.0 - occ[m]) * np.log(1.0 - occ[m])))
        e_tot = e_band - e_h + e_xc - e_vxc + self.e_ewald + self.e_g0 + e_ts
        return {
            "rho": rho,
            "v_ion_r": v_ion_r,
            "v_h": v_h,
            "vxc": vxc,
            "fxc": fxc,
            "kxc": kxc,
            "v_tot": v_tot,
            "evals": evals_list,
            "evecs": evecs_list,
            "ef": ef,
            "occs": occs,
            "nbnd": nbnd,
            "e_tot": e_tot,
        }

    # --- Arbitrary k-point eigenpairs (supports incommensurate q, q' too!) ---
    def get_k_states(self, scf: Dict, k_frac: np.ndarray, nbnd: int, tol: float = 1e-12) -> Tuple[Dict, np.ndarray, np.ndarray, np.ndarray]:
        kf = wrap_q_frac(k_frac)
        key = self._kkey(kf)
        # Check canonical grid first
        for ik in range(self.nk):
            if self._kkey(self.k_fracs[ik]) == key and scf["evals"][ik].shape[0] >= nbnd:
                ev = scf["evals"][ik][:nbnd]
                ec = scf["evecs"][ik][:, :nbnd]
                return self.kbasis[ik], ev, ec, fermi(ev - scf["ef"], self.sigma)
        if "_extra_states" not in scf:
            scf["_extra_states"] = {}
        if key in scf["_extra_states"] and scf["_extra_states"][key][1].shape[0] >= nbnd:
            kb, ev, ec = scf["_extra_states"][key]
            ev, ec = ev[:nbnd], ec[:, :nbnd]
            return kb, ev, ec, fermi(ev - scf["ef"], self.sigma)
        kb = self._get_kbasis(kf)
        ev, ec = self.diag_h(kb, scf["v_tot"], nbnd, tol=tol)
        scf["_extra_states"][key] = (kb, ev, ec)
        return kb, ev, ec, fermi(ev - scf["ef"], self.sigma)

    # --- Matrix-free SPD Preconditioned CG Sternheimer Solver ---
    def solve_sternheimer(
        self,
        kb: Dict,
        v_tot_r: np.ndarray,
        UA: np.ndarray,
        e_shift: np.ndarray,
        rhs: np.ndarray,
        alpha_shift: float,
        tol: float = 1e-11,
        maxiter: int = 200,
    ) -> np.ndarray:
        """Solve (H0_kb - e_shift[a] + alpha_shift * P_A) xi[:, a] = rhs[:, a]
        for each column a, with rhs projected into B (orthogonal to UA).

        Uses exact dense spectral resolution if kb['_eig_full'] is cached
        (cross-check mode), otherwise batched matrix-free preconditioned CG
        (zero unoccupied states required!).
        """
        npw, ncols = rhs.shape
        out = np.zeros((npw, ncols), dtype=complex)
        if ncols == 0:
            return out

        def proj_B(X):
            return X - UA @ (UA.conj().T @ X)

        rhs_b = proj_B(rhs)
        bnorms = np.linalg.norm(rhs_b, axis=0)
        act = np.where(bnorms > 1e-15)[0]
        if len(act) == 0:
            return out

        # Fast exact-spectrum path (strictly optional; only if explicitly cached)
        if "_eig_full" in kb:
            ev_f, ec_f = kb["_eig_full"]
            # B subspace columns: project ec_f? Faster: solve via full spectral shift
            # Note P_A = UA @ UA^dag, assume UA spans first len(e_shift) or project RHS into B
            nA = UA.shape[1]
            # Verify UA matches lowest nA eigenstates -> remaining are B
            UB = ec_f[:, nA:]
            eB = ev_f[nA:]
            rhs_B = UB.conj().T @ rhs_b[:, act]
            denom = eB[:, None] - e_shift[act][None, :]
            out[:, act] = UB @ (rhs_B / denom)
            out[:, act] = proj_B(out[:, act])
            return out

        # Batched matrix-free SPD preconditioned CG (NO unoccupied states!)
        v_avg = float(np.mean(np.real(v_tot_r)))
        ke_diag = kb["ke"] + v_avg
        b_act = rhs_b[:, act]
        bn_act = bnorms[act]
        ea_act = e_shift[act]
        M_inv = 1.0 / np.maximum(ke_diag[:, None] - ea_act[None, :], 0.25)

        def A_op(X, e_vec):
            HX = self.apply_h(X, kb, v_tot_r)
            return HX - X * e_vec[None, :] + alpha_shift * (UA @ (UA.conj().T @ X))

        X = np.zeros_like(b_act)
        R = b_act.copy()
        Z = proj_B(M_inv * R)
        P = Z.copy()
        rz = np.real(np.sum(R.conj() * Z, axis=0))
        active_local = np.arange(len(act))
        for _ in range(maxiter):
            if len(active_local) == 0:
                break
            Pa = P[:, active_local]
            ea_l = ea_act[active_local]
            AP = A_op(Pa, ea_l)
            pAp = np.real(np.sum(Pa.conj() * AP, axis=0))
            good = np.abs(pAp) > 1e-30
            if not np.any(good):
                break
            idx_g = active_local[good]
            alp = rz[idx_g] / pAp[good]
            X[:, idx_g] += Pa[:, good] * alp[None, :]
            R[:, idx_g] -= AP[:, good] * alp[None, :]
            rnorms = np.linalg.norm(R[:, idx_g], axis=0)
            still = rnorms > tol * bn_act[idx_g]
            if not np.any(still):
                break
            idx_s = idx_g[still]
            Zs = proj_B(M_inv[:, idx_s] * R[:, idx_s])
            rz_new = np.real(np.sum(R[:, idx_s].conj() * Zs, axis=0))
            bad = rz_new <= 0.0
            if np.any(bad):
                Zb = R[:, idx_s[bad]]
                Zs[:, bad] = Zb
                rz_new[bad] = np.real(np.sum(Zb.conj() * Zb, axis=0))
                P[:, idx_s[bad]] = Zb
            ok = ~bad
            if np.any(ok):
                io = idx_s[ok]
                beta = rz_new[ok] / rz[io]
                P[:, io] = Zs[:, ok] + P[:, io] * beta[None, :]
            rz[idx_s] = rz_new
            active_local = idx_s
        out[:, act] = proj_B(X)
        return out

    def cache_full_spectrum(self, scf: Dict, k_fracs: Optional[List[np.ndarray]] = None) -> None:
        """Optional: cache exact dense spectra of H0_kb for cross-checking PCG vs exact resolvent."""
        if k_fracs is None:
            kbs = list(self.kbasis)
        else:
            kbs = [self._get_kbasis(kf) for kf in k_fracs]
        for kb in kbs:
            if kb["npw"] <= 1000 and "_eig_full" not in kb:
                H = self.build_hmat(kb, scf["v_tot"])
                kb["_eig_full"] = eigh(H)

    def clear_full_spectrum(self) -> None:
        for kb in self._kbasis_cache.values():
            kb.pop("_eig_full", None)

    # --- Helper: apply perturbation operator H_p (local v_p + nonlocal dV_nl or d2V_nl) ---
    def _apply_pert(
        self,
        c: np.ndarray,
        kb_src: Dict,
        kb_dst: Dict,
        k_wrap: np.ndarray,
        v_r: np.ndarray,
        nl_kind: str,
        nl_args: tuple,
    ) -> np.ndarray:
        """Apply e^{i q_sym . r} v_r(r) + nonlocal derivative, mapping kb_src (k) -> kb_dst (k + q_sym - k_wrap)."""
        u_r = self.pw_to_r(c, kb_src)
        ph = self.phase_grid(k_wrap)
        if c.ndim == 2:
            prod = (ph * v_r)[None, ...] * u_r
        else:
            prod = (ph * v_r) * u_r
        out = self.r_to_pw(prod, kb_dst)
        if nl_kind == "d1":
            ia, alpha = nl_args
            out = out + self.apply_dvnl(c, kb_src, kb_dst, ia, alpha)
        elif nl_kind == "d2":
            ia1, a1, ia2, a2 = nl_args
            out = out + self.apply_d2vnl(c, kb_src, kb_dst, ia1, a1, ia2, a2)
        return out

    def _active_count(self, scf: Dict, ik: int) -> int:
        if self.sigma == 0.0:
            return self.nocc
        ev = scf["evals"][ik]
        ef = scf["ef"]
        # Require f(ev[nA:]) < 1e-12 AND positive gap above last populated state
        n_pop = int(np.sum(fermi(ev - ef, self.sigma) > 1e-12))
        nA = max(n_pop + 2, self.nocc + 2)
        # Ensure clean separation gap >= 0.02 Ha if available
        while nA < len(ev) - 1 and (ev[nA] - ev[nA - 1]) < 0.02:
            nA += 1
        assert nA < len(ev), f"Increase nbnd (current {len(ev)}) so active manifold fits cleanly!"
        return nA

    def _active_states(self, scf: Dict, k_frac: np.ndarray, min_nbnd: int) -> Tuple[Dict, np.ndarray, np.ndarray, np.ndarray]:
        kb, ev, ec, occ = self.get_k_states(scf, k_frac, min_nbnd)
        if self.sigma == 0.0:
            nA = self.nocc
        else:
            ef = scf["ef"]
            n_pop = int(np.sum(fermi(ev - ef, self.sigma) > 1e-12))
            nA = max(n_pop + 2, self.nocc + 2)
            while nA < len(ev) - 1 and (ev[nA] - ev[nA - 1]) < 0.02:
                nA += 1
            if nA >= len(ev):
                # Fetch more bands
                kb, ev, ec, occ = self.get_k_states(scf, k_frac, min_nbnd + 6)
                nA = min(nA, len(ev) - 1)
        return kb, ev[:nA], ec[:, :nA], occ[:nA]

    # -----------------------------------------------------------------------
    # DFPT1: self-consistent first-order response for (ia, alpha, q_frac)
    # -----------------------------------------------------------------------
    def solve_dfpt1(
        self,
        scf: Dict,
        ia: int,
        alpha: int,
        q_frac: np.ndarray,
        tol: float = 1e-11,
        maxiter: int = 120,
        st_tol: float = 1e-11,
        verbose: bool = False,
        _solve_bar: bool = True,
    ) -> Dict:
        q_sym = wrap_q_sym(q_frac)
        q_zero = bool(np.allclose(q_sym, 0.0, atol=1e-12))
        q_bar = wrap_q_sym(-q_sym)
        nbnd_need = scf["nbnd"]
        v_tot = scf["v_tot"]
        fxc = scf["fxc"]
        ef = scf["ef"]

        # Precompute active states at k and k+q (and k-q for bar)
        st_k = []
        st_kq = []
        k_wraps = []
        alpha_shifts = []
        for ik in range(self.nk):
            kf = self.k_fracs[ik]
            k1_raw = kf + q_sym
            k1_red = wrap_q_frac(k1_raw)
            kw = np.round(k1_raw - k1_red).astype(int)
            kb0, e0, U0, f0 = self._active_states(scf, kf, nbnd_need)
            kb1, e1, U1, f1 = self._active_states(scf, k1_red, nbnd_need)
            st_k.append((kb0, e0, U0, f0))
            st_kq.append((kb1, e1, U1, f1))
            k_wraps.append(kw)
            # Safe positive shift for P_A: larger than max(e0) - min(e1) + 2 Ha
            span = max(float(np.max(e0)) - float(np.min(e1)), 0.0)
            alpha_shifts.append(span + 5.0)

        v1_ion = self.d1_local_ionic_vr(ia, alpha, q_sym)
        nq = np.zeros(self.fft_mesh, dtype=complex)
        mixer = AndersonMixer(beta=0.35 if self.sigma > 0 else 0.5, m=8)
        ef1 = 0.0
        xi1 = [None] * self.nk
        xi1_bar = [None] * self.nk
        P1_AA = [None] * self.nk

        # Check whether q_bar == q_sym (mod G) — saves half the solves for q=0, X, L, ...
        same_bar = np.allclose(wrap_q_sym(q_bar - q_sym), 0.0, atol=1e-12)

        prev_err = 1.0
        for it in range(maxiter):
            st_cur = st_tol if it > 3 else max(st_tol, min(1e-5, 1e-2 * prev_err))
            v1_h = self.hartree_vr(nq, q_sym)
            v1_r = v1_ion + v1_h + fxc * nq
            # q=0 metallic Fermi-level shift from charge neutrality Tr(dP)=0
            if q_zero and self.sigma > 0.0:
                num, den = 0.0, 0.0
                for ik in range(self.nk):
                    kb0, e0, U0, _ = st_k[ik]
                    dfA = dfermi(e0 - ef, self.sigma)
                    HU = self._apply_pert(U0, kb0, kb0, k_wraps[ik], v1_r, "d1", (ia, alpha))
                    diag = np.real(np.einsum("ga,ga->a", U0.conj(), HU))
                    num += float(np.sum(dfA * diag))
                    den += float(np.sum(dfA))
                ef1 = num / den

            # Solve Sternheimer for (ia, alpha, q) at every k
            HU_cache = []
            for ik in range(self.nk):
                kb0, e0, U0, f0 = st_k[ik]
                kb1, e1, U1, f1 = st_kq[ik]
                HU = self._apply_pert(U0, kb0, kb1, k_wraps[ik], v1_r, "d1", (ia, alpha))
                HU_cache.append(HU)
                H1_AA = U1.conj().T @ HU
                if q_zero and self.sigma > 0.0:
                    H1_AA = H1_AA - ef1 * np.eye(len(e0))
                D1 = div_diff_1_mat(e1 - ef, e0 - ef, self.sigma)
                P1_AA[ik] = D1 * H1_AA
                # Only solve Sternheimer for states with f0 > 1e-14 (note: passive block is weighted by f0)
                xi1[ik] = self.solve_sternheimer(kb1, v_tot, U1, e0, -HU, alpha_shifts[ik], tol=st_cur)

            # Bar perturbation (ia, alpha, -q) mapping kq -> k
            if same_bar:
                v1b_r = v1_r.conj()
                # Note if q_sym != 0 and q_bar == q_sym (e.g. X point), e^{-i q.r} dV = e^{+i q.r} (e^{-2iq.r} dV),
                # so safer to always compute bar using exact q_bar phase!
                v1b_ion = self.d1_local_ionic_vr(ia, alpha, q_bar)
                v1b_h = self.hartree_vr(nq.conj(), q_bar)
                # Note n_bar relative to q_bar = -q_sym: if q_sym = 0.5, q_bar = +0.5 = q_sym, so K_bar = q_sym - (-q_sym) = 2*q_sym!
                k_conj = np.round(-q_sym - q_bar).astype(int)
                ph_conj = self.phase_grid(k_conj)
                nq_bar = ph_conj * nq.conj()
                v1b_h = self.hartree_vr(nq_bar, q_bar)
                v1b_r = v1b_ion + v1b_h + fxc * nq_bar
            else:
                v1b_ion = self.d1_local_ionic_vr(ia, alpha, q_bar)
                nq_bar = nq.conj()
                v1b_h = self.hartree_vr(nq_bar, q_bar)
                v1b_r = v1b_ion + v1b_h + fxc * nq_bar

            for ik in range(self.nk):
                kb0, e0, U0, f0 = st_k[ik]
                kb1, e1, U1, f1 = st_kq[ik]
                # k1_red + q_bar -> k0_red: wrap vector = round(k1_red + q_bar - k0_red)
                kw_b = np.round(kb1["k_frac"] + q_bar - kb0["k_frac"]).astype(int)
                HUb = self._apply_pert(U1, kb1, kb0, kw_b, v1b_r, "d1", (ia, alpha))
                span_b = max(float(np.max(e1)) - float(np.min(e0)), 0.0)
                xi1_bar[ik] = self.solve_sternheimer(kb0, v_tot, U0, e1, -HUb, span_b + 5.0, tol=st_cur)

            # Assemble nq_new(r) = (2/nk) sum_k e^{-i K_wrap.r} [u_1 P1_AA u_0^* + xi_1 f_0 u_0^* + u_1 f_1 xi_bar^*]
            nq_new = np.zeros(self.fft_mesh, dtype=complex)
            for ik in range(self.nk):
                kb0, e0, U0, f0 = st_k[ik]
                kb1, e1, U1, f1 = st_kq[ik]
                ph_m = self.phase_grid(-k_wraps[ik])
                u0_r = self.pw_to_r(U0, kb0)
                u1_r = self.pw_to_r(U1, kb1)
                x1_r = self.pw_to_r(xi1[ik], kb1)
                xb_r = self.pw_to_r(xi1_bar[ik], kb0)
                # AA: sum_{a', a} u1[a'] P1_AA[a', a] u0[a]^* = sum_{a'} u1[a'] (P1_AA @ u0^*)[a']
                n_k = np.einsum("aijk,ab,bijk->ijk", u1_r, P1_AA[ik], u0_r.conj(), optimize=True)
                n_k += np.einsum("aijk,a,aijk->ijk", x1_r, f0, u0_r.conj(), optimize=True)
                n_k += np.einsum("aijk,a,aijk->ijk", u1_r, f1, xb_r.conj(), optimize=True)
                nq_new += ph_m * n_k
            nq_new *= 2.0 / self.nk

            err = float(np.sqrt(np.mean(np.abs(nq_new - nq) ** 2)) * self.omega)
            prev_err = err
            if verbose and (it % 5 == 0 or err < tol):
                print(f"    DFPT1 (a={ia},dir={alpha},q={q_sym}) it={it:2d}  err={err:.2e}")
            if err < tol and it >= 1:
                nq = nq_new
                break
            nq = mixer.update(nq, nq_new)
        else:
            raise RuntimeError(f"DFPT1 did not converge (err={err:.2e})")

        v1_h = self.hartree_vr(nq, q_sym)
        v1_r = v1_ion + v1_h + fxc * nq
        # Finalize stored objects cleanly
        res = {
            "ia": ia,
            "alpha": alpha,
            "q_sym": q_sym,
            "q_zero": q_zero,
            "nq": nq,
            "v1_ion": v1_ion,
            "v1_r": v1_r,
            "ef1": ef1,
            "st_k": st_k,
            "st_kq": st_kq,
            "k_wraps": k_wraps,
            "xi1": xi1,
            "xi1_bar": xi1_bar,
            "P1_AA": P1_AA,
        }
        if _solve_bar:
            # Also store exact canonical bar response object (for q_bar)
            k_conj = np.round(-q_sym - q_bar).astype(int)
            if np.all(k_conj == 0):
                nq_b = nq.conj()
                v1b_ion = self.d1_local_ionic_vr(ia, alpha, q_bar)
                v1b_r = v1b_ion + self.hartree_vr(nq_b, q_bar) + fxc * nq_b
            else:
                ph_conj = self.phase_grid(k_conj)
                nq_b = ph_conj * nq.conj()
                v1b_ion = self.d1_local_ionic_vr(ia, alpha, q_bar)
                v1b_r = v1b_ion + self.hartree_vr(nq_b, q_bar) + fxc * nq_b
            res["q_bar"] = q_bar
            res["nq_bar"] = nq_b
            res["v1b_r"] = v1b_r
        return res

    # -----------------------------------------------------------------------
    # Helpers to evaluate xi1 / P1_AA / H1 at arbitrary shifted k-point
    # -----------------------------------------------------------------------
    def _eval_d1_at_k(self, scf: Dict, d1: Dict, k_frac: np.ndarray, st_tol: float = 1e-11) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Compute (HU1, H1_AA, P1_AA, xi1, kw) for perturbation d1 starting at arbitrary k_frac."""
        q_sym = d1["q_sym"]
        q_zero = d1["q_zero"]
        ia, alpha = d1["ia"], d1["alpha"]
        v1_r = d1["v1_r"]
        ef = scf["ef"]
        ef1 = d1["ef1"]
        nbnd_need = scf["nbnd"]
        kf = wrap_q_frac(k_frac)
        # Reuse cached canonical k-grid entry when possible
        key = self._kkey(kf)
        for ik in range(self.nk):
            if self._kkey(self.k_fracs[ik]) == key:
                kb0, e0, U0, f0 = d1["st_k"][ik]
                kb1, e1, U1, f1 = d1["st_kq"][ik]
                kw = d1["k_wraps"][ik]
                HU = self._apply_pert(U0, kb0, kb1, kw, v1_r, "d1", (ia, alpha))
                H1_AA = U1.conj().T @ HU
                if q_zero and self.sigma > 0.0:
                    H1_AA = H1_AA - ef1 * np.eye(len(e0))
                return HU, H1_AA, d1["P1_AA"][ik], d1["xi1"][ik], kw

        k1_raw = kf + q_sym
        k1_red = wrap_q_frac(k1_raw)
        kw = np.round(k1_raw - k1_red).astype(int)
        kb0, e0, U0, f0 = self._active_states(scf, kf, nbnd_need)
        kb1, e1, U1, f1 = self._active_states(scf, k1_red, nbnd_need)
        HU = self._apply_pert(U0, kb0, kb1, kw, v1_r, "d1", (ia, alpha))
        H1_AA = U1.conj().T @ HU
        if q_zero and self.sigma > 0.0:
            H1_AA = H1_AA - ef1 * np.eye(len(e0))
        D1 = div_diff_1_mat(e1 - ef, e0 - ef, self.sigma)
        P1_AA = D1 * H1_AA
        span = max(float(np.max(e0)) - float(np.min(e1)), 0.0)
        xi1 = self.solve_sternheimer(kb1, scf["v_tot"], U1, e0, -HU, span + 5.0, tol=st_tol)
        return HU, H1_AA, P1_AA, xi1, kw

    # -----------------------------------------------------------------------
    # DFPT2: self-consistent second-order Sternheimer for general (d1, d2)
    # -----------------------------------------------------------------------
    def solve_dfpt2(
        self,
        scf: Dict,
        d1: Dict,
        d2: Dict,
        tol: float = 1e-10,
        maxiter: int = 120,
        st_tol: float = 1e-11,
        verbose: bool = False,
    ) -> Dict:
        """Solve self-consistent second-order Sternheimer equations for two
        monochromatic perturbations d1=(ia1,a1,q1) and d2=(ia2,a2,q2) with
        general, unequal wavevectors q1 and q2.
        """
        ia1, a1, q1 = d1["ia"], d1["alpha"], d1["q_sym"]
        ia2, a2, q2 = d2["ia"], d2["alpha"], d2["q_sym"]
        q12 = wrap_q_sym(q1 + q2)
        K12 = np.round(q1 + q2 - q12).astype(int)  # e^{i(q1+q2).r} = e^{i q12.r} e^{i K12.r}
        q12_zero = bool(np.allclose(q12, 0.0, atol=1e-12))

        q1b = d1["q_bar"]
        q2b = d2["q_bar"]
        q12b = wrap_q_sym(q1b + q2b)
        K12b = np.round(q1b + q2b - q12b).astype(int)
        # Canonical conjugate of d1, d2
        d1b_info = {
            "ia": ia1, "alpha": a1, "q_sym": q1b, "q_zero": d1["q_zero"],
            "v1_r": d1["v1b_r"], "ef1": d1["ef1"] if d1["q_zero"] else 0.0,
        }
        d2b_info = {
            "ia": ia2, "alpha": a2, "q_sym": q2b, "q_zero": d2["q_zero"],
            "v1_r": d2["v1b_r"], "ef1": d2["ef1"] if d2["q_zero"] else 0.0,
        }

        v_tot = scf["v_tot"]
        fxc = scf["fxc"]
        kxc = scf["kxc"]
        ef = scf["ef"]
        nbnd_need = scf["nbnd"]

        # Exact kxc * n1 * n2 term (with BZ-boundary phase e^{i K12 . r})
        ph_K12 = self.phase_grid(K12)
        v12_kxc = kxc * ph_K12 * d1["nq"] * d2["nq"]
        v12_ion = self.d2_local_ionic_vr(ia1, a1, ia2, a2, q12)
        v12_static = v12_ion + v12_kxc

        ph_K12b = self.phase_grid(K12b)
        v12b_kxc = kxc * ph_K12b * d1["nq_bar"] * d2["nq_bar"]
        v12b_ion = self.d2_local_ionic_vr(ia1, a1, ia2, a2, q12b)
        v12b_static = v12b_ion + v12b_kxc

        # Precompute ALL inhomogeneous quantities (independent of n12!) once per k!
        cache_k = []
        cache_kb = []
        for ik in range(self.nk):
            kf = self.k_fracs[ik]
            k1_red = wrap_q_frac(kf + q1)
            k2_red = wrap_q_frac(kf + q2)
            k12_raw = kf + q12
            k12_red = wrap_q_frac(k12_raw)
            kw12 = np.round(k12_raw - k12_red).astype(int)

            kb0, e0, U0, f0 = self._active_states(scf, kf, nbnd_need)
            kb1, e1, U1, f1 = self._active_states(scf, k1_red, nbnd_need)
            kb2, e2, U2, f2 = self._active_states(scf, k2_red, nbnd_need)
            kb12, e12, U12, f12 = self._active_states(scf, k12_red, nbnd_need)

            # First-order quantities along both paths: k -> k1 -> k12 and k -> k2 -> k12
            _, H1_k_AA, P1_k_AA, xi1_k, kw_1k = self._eval_d1_at_k(scf, d1, kf, st_tol)
            _, H2_k_AA, P2_k_AA, xi2_k, kw_2k = self._eval_d1_at_k(scf, d2, kf, st_tol)
            _, H1_k2_AA, P1_k2_AA, xi1_k2, kw_1k2 = self._eval_d1_at_k(scf, d1, k2_red, st_tol)
            _, H2_k1_AA, P2_k1_AA, xi2_k1, kw_2k1 = self._eval_d1_at_k(scf, d2, k1_red, st_tol)

            # Also bar xi1 at k12 -> k2 (for bar1) and k12 -> k1 (for bar2)
            # We need: xi1_bar(k12) in B_{k2}, xi2_bar(k12) in B_{k1},
            #          xi1_bar(k1) in B_k, xi2_bar(k2) in B_k
            def eval_bar_at(d_info, ksrc_f, kb_src, e_src, U_src, kb_dst, e_dst, U_dst):
                kw_b = np.round(kb_src["k_frac"] + d_info["q_sym"] - kb_dst["k_frac"]).astype(int)
                HUb = self._apply_pert(U_src, kb_src, kb_dst, kw_b, d_info["v1_r"], "d1", (d_info["ia"], d_info["alpha"]))
                span_b = max(float(np.max(e_src)) - float(np.min(e_dst)), 0.0)
                xi_b = self.solve_sternheimer(kb_dst, v_tot, U_dst, e_src, -HUb, span_b + 5.0, tol=st_tol)
                Hb_AA = U_dst.conj().T @ HUb
                if d_info["q_zero"] and self.sigma > 0.0:
                    Hb_AA = Hb_AA - d_info["ef1"] * np.eye(len(e_src))
                Pb_AA = div_diff_1_mat(e_dst - ef, e_src - ef, self.sigma) * Hb_AA
                return HUb, Hb_AA, Pb_AA, xi_b, kw_b

            # Reuse d1["xi1_bar"][ik] for xi1_bar(k1 -> k), etc.
            _, _, _, xi1b_k12, _ = eval_bar_at(d1b_info, k12_red, kb12, e12, U12, kb2, e2, U2)
            _, _, _, xi2b_k12, _ = eval_bar_at(d2b_info, k12_red, kb12, e12, U12, kb1, e1, U1)
            _, _, _, xi1b_k1, _ = eval_bar_at(d1b_info, k1_red, kb1, e1, U1, kb0, e0, U0)
            _, _, _, xi2b_k2, _ = eval_bar_at(d2b_info, k2_red, kb2, e2, U2, kb0, e0, U0)

            # Inhomogeneous Hamiltonian terms on xi1, xi2 (mapping k2->k12 and k1->k12)
            H1_xi2 = self._apply_pert(xi2_k, kb2, kb12, kw_1k2, d1["v1_r"], "d1", (ia1, a1))
            H2_xi1 = self._apply_pert(xi1_k, kb1, kb12, kw_2k1, d2["v1_r"], "d1", (ia2, a2))
            H2_U0 = self._apply_pert(U0, kb0, kb2, kw_2k, d2["v1_r"], "d1", (ia2, a2))
            H1_U0 = self._apply_pert(U0, kb0, kb1, kw_1k, d1["v1_r"], "d1", (ia1, a1))

            # Unshifted H2_k_AA / H1_k_AA for xi2 RHS (since xi is in B orthogonal to A, ef1/ef2 drop out!)
            rhs_static = (
                H1_xi2
                + H2_xi1
                - xi1_k2 @ (U2.conj().T @ H2_U0)
                - xi2_k1 @ (U1.conj().T @ H1_U0)
            )
            # Static part of P2_AA (everything except D1 * H12_AA)
            D1_12 = div_diff_1_mat(e12 - ef, e0 - ef, self.sigma)
            D2_1kb = div_diff_2_tensor(e12 - ef, e2 - ef, e0 - ef, self.sigma)
            D2_2ka = div_diff_2_tensor(e12 - ef, e1 - ef, e0 - ef, self.sigma)
            P2_AA_static = (
                np.einsum("pmj,pm,mj->pj", D2_1kb, H1_k2_AA, H2_k_AA)
                + np.einsum("pmj,pm,mj->pj", D2_2ka, H2_k1_AA, H1_k_AA)
            )
            # m in B term (symmetrized exact singularity-free identity!)
            ov_12_L = xi1b_k12.conj().T @ H2_U0
            ov_12_R = U12.conj().T @ H1_xi2
            ov_12_Q = xi1b_k12.conj().T @ xi2_k
            ov_21_L = xi2b_k12.conj().T @ H1_U0
            ov_21_R = U12.conj().T @ H2_xi1
            ov_21_Q = xi2b_k12.conj().T @ xi1_k
            P2_AA_static += (
                0.5 * (D1_12 * ov_12_L - ov_12_Q * f0[None, :])
                + 0.5 * (D1_12 * ov_12_R - f12[:, None] * ov_12_Q)
                + 0.5 * (D1_12 * ov_21_L - ov_21_Q * f0[None, :])
                + 0.5 * (D1_12 * ov_21_R - f12[:, None] * ov_21_Q)
            )

            # Static real-space density contribution (from BA extra terms + BB block!)
            u0_r = self.pw_to_r(U0, kb0)
            u12_r = self.pw_to_r(U12, kb12)
            xi1_k2_r = self.pw_to_r(xi1_k2, kb12)
            xi2_k1_r = self.pw_to_r(xi2_k1, kb12)
            xi1b_k1_r = self.pw_to_r(xi1b_k1, kb0)
            xi2b_k2_r = self.pw_to_r(xi2b_k2, kb0)
            ph_m12 = self.phase_grid(-kw12)
            n_k_static = (
                np.einsum("aijk,ab,bijk->ijk", u12_r, P2_AA_static, u0_r.conj(), optimize=True)
                + np.einsum("aijk,ab,bijk->ijk", xi1_k2_r, P2_k_AA, u0_r.conj(), optimize=True)
                + np.einsum("aijk,ab,bijk->ijk", xi2_k1_r, P1_k_AA, u0_r.conj(), optimize=True)
                + np.einsum("aijk,a,aijk->ijk", xi1_k2_r, f2, xi2b_k2_r.conj(), optimize=True)
                + np.einsum("aijk,a,aijk->ijk", xi2_k1_r, f1, xi1b_k1_r.conj(), optimize=True)
            )
            span12 = max(float(np.max(e0)) - float(np.min(e12)), 0.0)
            cache_k.append({
                "kb0": kb0, "e0": e0, "U0": U0, "f0": f0, "u0_r": u0_r,
                "kb12": kb12, "e12": e12, "U12": U12, "f12": f12, "u12_r": u12_r,
                "kw12": kw12, "ph_m12": ph_m12, "D1_12": D1_12,
                "rhs_static": rhs_static, "n_k_static": n_k_static,
                "alpha_shift": span12 + 5.0,
            })

            # --- AB block = conjugate of BA for (bar1, bar2) at ksrc = k12_red -> kdst = k0 ---
            kw12b = np.round(kb12["k_frac"] + q12b - kb0["k_frac"]).astype(int)
            kw_1b_from_k12 = np.round(kb12["k_frac"] + q1b - kb2["k_frac"]).astype(int)
            kw_2b_from_k12 = np.round(kb12["k_frac"] + q2b - kb1["k_frac"]).astype(int)
            kw_1b_from_k1 = np.round(kb1["k_frac"] + q1b - kb0["k_frac"]).astype(int)
            kw_2b_from_k2 = np.round(kb2["k_frac"] + q2b - kb0["k_frac"]).astype(int)

            H1b_xi2b = self._apply_pert(xi2b_k12, kb1, kb0, kw_1b_from_k1, d1["v1b_r"], "d1", (ia1, a1))
            H2b_xi1b = self._apply_pert(xi1b_k12, kb2, kb0, kw_2b_from_k2, d2["v1b_r"], "d1", (ia2, a2))
            H2b_U12 = self._apply_pert(U12, kb12, kb1, kw_2b_from_k12, d2["v1b_r"], "d1", (ia2, a2))
            H1b_U12 = self._apply_pert(U12, kb12, kb2, kw_1b_from_k12, d1["v1b_r"], "d1", (ia1, a1))
            rhs_b_static = (
                H1b_xi2b
                + H2b_xi1b
                - xi1b_k1 @ (U1.conj().T @ H2b_U12)
                - xi2b_k2 @ (U2.conj().T @ H1b_U12)
            )
            # P1b_AA at k12->k2 and P2b_AA at k12->k1 (exact Hermitian conj of P1_AA at k2->k12 and P2_AA at k1->k12!)
            P1b_k12_AA = P1_k2_AA.conj().T
            P2b_k12_AA = P2_k1_AA.conj().T
            n_k_ab_static = (
                np.einsum("aijk,ab,bijk->ijk", u12_r, P2b_k12_AA.conj().T, xi1b_k1_r.conj(), optimize=True)
                + np.einsum("aijk,ab,bijk->ijk", u12_r, P1b_k12_AA.conj().T, xi2b_k2_r.conj(), optimize=True)
            )
            span12b = max(float(np.max(e12)) - float(np.min(e0)), 0.0)
            cache_kb.append({
                "kw12b": kw12b, "rhs_b_static": rhs_b_static,
                "n_k_ab_static": n_k_ab_static, "alpha_shift_b": span12b + 5.0,
            })

        # Accumulate static density once
        n12_static_tot = np.zeros(self.fft_mesh, dtype=complex)
        for ik in range(self.nk):
            ck, ckb = cache_k[ik], cache_kb[ik]
            n12_static_tot += ck["ph_m12"] * (ck["n_k_static"] + ckb["n_k_ab_static"])
        n12_static_tot *= 2.0 / self.nk

        # Check conjugate relation for q12_bar
        k_conj12 = np.round(-q12 - q12b).astype(int)
        ph_conj12 = self.phase_grid(k_conj12)
        den_ef = 0.0
        if q12_zero and self.sigma > 0.0:
            den_ef = (2.0 / self.nk) * sum(float(np.sum(dfermi(ck["e0"] - ef, self.sigma))) for ck in cache_k)

        # Self-consistent loop ONLY over n12(r)!
        nq12 = np.zeros(self.fft_mesh, dtype=complex)
        mixer = AndersonMixer(beta=0.35 if self.sigma > 0 else 0.5, m=8)
        ef12 = 0.0

        def eval_n12_from_v(v12_r, v12b_r, ef12_val, st_cur):
            n_out = n12_static_tot.copy()
            for ik in range(self.nk):
                ck, ckb = cache_k[ik], cache_kb[ik]
                kb0, e0, U0, f0, u0_r = ck["kb0"], ck["e0"], ck["U0"], ck["f0"], ck["u0_r"]
                kb12, e12, U12, f12, u12_r = ck["kb12"], ck["e12"], ck["U12"], ck["f12"], ck["u12_r"]

                H12_U0 = self._apply_pert(U0, kb0, kb12, ck["kw12"], v12_r, "d2", (ia1, a1, ia2, a2))
                H12_AA = U12.conj().T @ H12_U0
                if q12_zero and self.sigma > 0.0:
                    H12_AA = H12_AA - ef12_val * np.eye(len(e0))
                P12_AA_dyn = ck["D1_12"] * H12_AA
                xi2 = self.solve_sternheimer(kb12, v_tot, U12, e0, -(H12_U0 + ck["rhs_static"]), ck["alpha_shift"], tol=st_cur)

                H12b_U12 = self._apply_pert(U12, kb12, kb0, ckb["kw12b"], v12b_r, "d2", (ia1, a1, ia2, a2))
                xi2b = self.solve_sternheimer(kb0, v_tot, U0, e12, -(H12b_U12 + ckb["rhs_b_static"]), ckb["alpha_shift_b"], tol=st_cur)

                x2_r = self.pw_to_r(xi2, kb12)
                x2b_r = self.pw_to_r(xi2b, kb0)
                n_k = (
                    np.einsum("aijk,ab,bijk->ijk", u12_r, P12_AA_dyn, u0_r.conj(), optimize=True)
                    + np.einsum("aijk,a,aijk->ijk", x2_r, f0, u0_r.conj(), optimize=True)
                    + np.einsum("aijk,a,aijk->ijk", u12_r, f12, x2b_r.conj(), optimize=True)
                )
                n_out += (2.0 / self.nk) * ck["ph_m12"] * n_k
            return n_out

        prev_err = 1.0
        for it in range(maxiter):
            st_cur = st_tol if it > 3 else max(st_tol, min(1e-5, 1e-2 * prev_err))
            v12_r = v12_static + self.hartree_vr(nq12, q12) + fxc * nq12
            nq12_bar = ph_conj12 * nq12.conj()
            v12b_r = v12b_static + self.hartree_vr(nq12_bar, q12b) + fxc * nq12_bar

            if q12_zero and self.sigma > 0.0:
                n_zero = eval_n12_from_v(v12_r, v12b_r, 0.0, st_cur)
                # Integral of n_zero = (omega / nr) * sum(n_zero), integral of dP/def12 = -den_ef
                ef12 = float(np.real(np.sum(n_zero) * (self.omega / self.nr))) / den_ef
                # Shift nq12_new linearly by -ef12 * (2/nk) sum_k sum_a f'(e0-ef) |u0_a(r)|^2!
                n_ef = np.zeros(self.fft_mesh, dtype=complex)
                for ck in cache_k:
                    dfA = dfermi(ck["e0"] - ef, self.sigma)
                    n_ef += (2.0 / self.nk) * ck["ph_m12"] * np.einsum("aijk,a,aijk->ijk", ck["u12_r"], -dfA * ef12, ck["u0_r"].conj(), optimize=True)
                nq12_new = n_zero + n_ef
            else:
                nq12_new = eval_n12_from_v(v12_r, v12b_r, 0.0, st_cur)

            err = float(np.sqrt(np.mean(np.abs(nq12_new - nq12) ** 2)) * self.omega)
            prev_err = err
            if verbose and (it % 5 == 0 or err < tol):
                print(f"    DFPT2 (({ia1},{a1},{q1}),({ia2},{a2},{q2})) it={it:2d}  err={err:.2e}")
            if err < tol and it >= 1:
                nq12 = nq12_new
                break
            nq12 = mixer.update(nq12, nq12_new)
        else:
            raise RuntimeError(f"DFPT2 did not converge (err={err:.2e})")

        v12_r = v12_static + self.hartree_vr(nq12, q12) + fxc * nq12
        return {
            "ia1": ia1, "a1": a1, "q1": q1,
            "ia2": ia2, "a2": a2, "q2": q2,
            "q12": q12, "K12": K12,
            "nq12": nq12, "v12_r": v12_r, "ef12": ef12,
            "v12_ion": v12_ion, "v12_kxc": v12_kxc,
        }

    # -----------------------------------------------------------------------
    # Matrix elements <u_{m, k+q+q'} | d^2 H | u_{n, k}> & phonon modes
    # -----------------------------------------------------------------------
    def matrix_element_d1(self, scf: Dict, d1: Dict, k_frac: np.ndarray, nbnd: int) -> np.ndarray:
        """Compute M[m, n] = <u_{m, k+q} | d1 H | u_{n, k}> for m, n < nbnd."""
        q_sym = d1["q_sym"]
        kf = wrap_q_frac(k_frac)
        k1_raw = kf + q_sym
        k1_red = wrap_q_frac(k1_raw)
        kw = np.round(k1_raw - k1_red).astype(int)
        kb0, _, U0, _ = self.get_k_states(scf, kf, nbnd)
        kb1, _, U1, _ = self.get_k_states(scf, k1_red, nbnd)
        HU = self._apply_pert(U0, kb0, kb1, kw, d1["v1_r"], "d1", (d1["ia"], d1["alpha"]))
        return U1.conj().T @ HU

    def matrix_element_d2(self, scf: Dict, d2_res: Dict, k_frac: np.ndarray, nbnd: int) -> np.ndarray:
        """Compute M[m, n] = <u_{m, k+q1+q2} | d^2_{1,2} H | u_{n, k}> for m, n < nbnd."""
        q12 = d2_res["q12"]
        kf = wrap_q_frac(k_frac)
        k12_raw = kf + q12
        k12_red = wrap_q_frac(k12_raw)
        kw = np.round(k12_raw - k12_red).astype(int)
        kb0, _, U0, _ = self.get_k_states(scf, kf, nbnd)
        kb12, _, U12, _ = self.get_k_states(scf, k12_red, nbnd)
        HU = self._apply_pert(
            U0, kb0, kb12, kw, d2_res["v12_r"], "d2",
            (d2_res["ia1"], d2_res["a1"], d2_res["ia2"], d2_res["a2"]),
        )
        return U12.conj().T @ HU

    def force_constant_matrix(self, scf: Dict, q_frac: np.ndarray, d1_list: Optional[List[Dict]] = None, tol: float = 1e-11) -> Tuple[np.ndarray, List[Dict]]:
        """Compute exact DFPT1 force-constant matrix C_{a1 x1, a2 x2}(q) = d^2 E / (d tau_{a1 x1, -q} d tau_{a2 x2, q})."""
        q_sym = wrap_q_sym(q_frac)
        q_cart = q_sym @ self.b
        nat = self.natm
        if d1_list is None:
            d1_list = [
                self.solve_dfpt1(scf, ia, al, q_sym, tol=tol)
                for ia in range(nat) for al in range(3)
            ]
        # Start with Ewald contribution
        C = self.ewald_dynamical_matrix(q_cart)
        dvol = self.omega / self.nr
        rho0 = scf["rho"]
        v1_ion_bar = [self.d1_local_ionic_vr(ia, al, wrap_q_sym(-q_sym)) for ia in range(nat) for al in range(3)]
        # Electronic Hellmann-Feynman + second derivative of ionic potential
        for i1 in range(3 * nat):
            ia1, a1 = i1 // 3, i1 % 3
            for i2 in range(3 * nat):
                ia2, a2 = i2 // 3, i2 % 3
                d2 = d1_list[i2]
                # 1) int (d_{1,-q} v_ion) * (d_{2,+q} n)
                k_conj = np.round(-q_sym - wrap_q_sym(-q_sym)).astype(int)
                ph_c = self.phase_grid(k_conj)
                val = dvol * np.sum(v1_ion_bar[i1] * ph_c * d2["nq"])
                # 2) Nonlocal d1_bar * dP + d2_nl * P (diagonal in atom!)
                for ik in range(self.nk):
                    kb0, e0, U0, f0 = d2["st_k"][ik]
                    kb1, e1, U1, f1 = d2["st_kq"][ik]
                    kw_b = np.round(kb1["k_frac"] + wrap_q_sym(-q_sym) - kb0["k_frac"]).astype(int)
                    # d_{1,bar} V_nl acting on P1 * (2/nk)
                    # <U0 | d1b_nl | U1> P1_AA + <U0 | d1b_nl | xi1> f0 + <xi1b | d1b_nl | U1> f1
                    if self.proj_specs[ia1]:
                        d1b_U1 = self.apply_dvnl(U1, kb1, kb0, ia1, a1)
                        d1b_xi1 = self.apply_dvnl(d2["xi1"][ik], kb1, kb0, ia1, a1)
                        # Wait: for AB block, we need xi1_bar of d2 (not d1), already stored in d2["xi1_bar"][ik]!
                        d1b_xi1b_R = self.apply_dvnl(U1, kb1, kb0, ia1, a1)
                        val += (2.0 / self.nk) * (
                            np.sum((U0.conj().T @ d1b_U1) * d2["P1_AA"][ik].T)
                            + np.sum(np.einsum("ga,ga->a", U0.conj(), d1b_xi1) * f0)
                            + np.sum(np.einsum("ga,ga->a", d2["xi1_bar"][ik].conj(), d1b_xi1b_R) * f1)
                        )
                    # 3) On-site (ia1 == ia2) d^2 V_loc * rho0 + d^2 V_nl * P0 (at q=0 total transfer)
                    if ia1 == ia2:
                        d2_nl_U0 = self.apply_d2vnl(U0, kb0, kb0, ia1, a1, ia2, a2)
                        val += (2.0 / self.nk) * np.sum(np.einsum("ga,ga->a", U0.conj(), d2_nl_U0) * f0)
                if ia1 == ia2:
                    d2_loc = self.d2_local_ionic_vr(ia1, a1, ia2, a2, np.zeros(3))
                    val += dvol * np.sum(d2_loc * rho0)
                    # ASR: subtract q=0 term for diagonal block (wait: handled by subtracting sum_a2 C(q=0) below!)
                C[i1, i2] += val
        # Note: exact q=0 ASR subtraction for diagonal block: C_ii(q) -= sum_j C_ij(q=0)!
        # Caller can subtract C(q=0) row sums if needed; here C(q) is already exact if C_0 is included
        # Check: in exact DFPT, the q=0 diagonal term int d2_loc * rho0 cancels the sum_{a2} int (d1_bar v_ion) (d2_0 n)!
        # So we subtract that exact acoustic sum rule shift when q != 0 (or return raw electronic + Ewald).
        return 0.5 * (C + C.conj().T), d1_list

    def dynamical_matrix_and_modes(self, scf: Dict, q_frac: np.ndarray, d1_q0: Optional[List[Dict]] = None, tol: float = 1e-11):
        """Compute mass-weighted dynamical matrix D(q), frequencies omega (Ha), and eigenvectors."""
        q_sym = wrap_q_sym(q_frac)
        nat = self.natm
        # Raw electronic+Ewald force constant at q
        C_raw, d1_q = self.force_constant_matrix(scf, q_sym, tol=tol)
        # Note: the on-site term d^2 E/d tau_{a1}^2 needs subtracting sum_{a2} C_{a1, a2}(0) if not exact from cutoff
        # Better: compute C(0) once and enforce exact diagonal ASR subtraction:
        # C_diag_a1 -= sum_{a2} C_{a1, a2}(0) (this cancels the small G_cut residual and makes acoustic modes ~0!)
        if np.allclose(q_sym, 0.0, atol=1e-12):
            C0 = C_raw.copy()
        else:
            if d1_q0 is None:
                C0, _ = self.force_constant_matrix(scf, np.zeros(3), tol=tol)
            else:
                C0, _ = self.force_constant_matrix(scf, np.zeros(3), d1_list=d1_q0, tol=tol)
        C = C_raw.copy()
        # Subtract residual ASR violation on each atom's 3x3 diagonal block
        for a1 in range(nat):
            res_blk = sum(C0[3 * a1 : 3 * a1 + 3, 3 * a2 : 3 * a2 + 3] for a2 in range(nat))
            C[3 * a1 : 3 * a1 + 3, 3 * a1 : 3 * a1 + 3] -= res_blk
        C = 0.5 * (C + C.conj().T)
        inv_sqrt_m = np.repeat([1.0 / math.sqrt(at.mass) for at in self.atoms], 3)
        D = (inv_sqrt_m[:, None] * C) * inv_sqrt_m[None, :]
        D = 0.5 * (D + D.conj().T)
        w2, vecs = eigh(D)
        freqs = np.sign(w2) * np.sqrt(np.abs(w2))
        return freqs, vecs, d1_q, C, C0


def make_supercell(uc: PWCrystal, N: Tuple[int, int, int]) -> PWCrystal:
    """Construct exact N1 x N2 x N3 BvK supercell sharing identical FFT grid density & ecut."""
    N1, N2, N3 = N
    A_sc = np.array([N1 * uc.a[0], N2 * uc.a[1], N3 * uc.a[2]], dtype=float)
    atoms_sc = []
    masses_sc = []
    for i1 in range(N1):
        for i2 in range(N2):
            for i3 in range(N3):
                for at in uc.atoms:
                    frac_sc = (at.frac + np.array([i1, i2, i3], dtype=float)) / np.array([N1, N2, N3], dtype=float)
                    atoms_sc.append((at.symbol, tuple(frac_sc.tolist())))
                    masses_sc.append(at.mass / AMU_TO_ME)
    fft_sc = (N1 * uc.fft_mesh[0], N2 * uc.fft_mesh[1], N3 * uc.fft_mesh[2])
    return PWCrystal(
        a=A_sc,
        atoms=atoms_sc,
        masses_amu=masses_sc,
        kmesh=(1, 1, 1),
        ecut_ry=uc.ecut_ry,
        pseudo=uc.pseudo_name,
        xc=uc.xc,
        sigma_ha=uc.sigma,
        fft_mesh=fft_sc,
        kshift=(0.0, 0.0, 0.0),
        n_threads=uc.n_threads,
        compute_ewald=False,
    )


def map_uc_to_sc_pw(uc: PWCrystal, sc: PWCrystal, N: Tuple[int, int, int], c_uc: np.ndarray, k_idx_tuple: Tuple[int, int, int], kb_uc: Dict) -> np.ndarray:
    """Exact Dai & Giustino (arXiv:2609.17433) Eq. (16) unitary map c_{n,k}(g) -> c_{sc}(G=k+g)."""
    N1, N2, N3 = N
    k1, k2, k3 = k_idx_tuple
    g_uc = kb_uc["g_int"]
    # Supercell integer vector G_sc = N * g_uc + k_idx
    G_sc = np.column_stack([
        N1 * g_uc[:, 0] + k1,
        N2 * g_uc[:, 1] + k2,
        N3 * g_uc[:, 2] + k3,
    ])
    nr1, nr2, nr3 = sc.fft_mesh
    ix = G_sc[:, 0] % nr1
    iy = G_sc[:, 1] % nr2
    iz = G_sc[:, 2] % nr3
    sc_flat = (ix * nr2 + iy) * nr3 + iz
    # Build lookup from sc.kbasis[0]["fft_idx"] -> position in sc PW vector
    if "_fft_to_pw" not in sc.kbasis[0]:
        mp = np.full(sc.nr, -1, dtype=int)
        mp[sc.kbasis[0]["fft_idx"]] = np.arange(sc.kbasis[0]["npw"], dtype=int)
        sc.kbasis[0]["_fft_to_pw"] = mp
    pos = sc.kbasis[0]["_fft_to_pw"][sc_flat]
    assert np.all(pos >= 0), "PW mismatch between unit cell and BvK supercell!"
    if c_uc.ndim == 1:
        out = np.zeros(sc.kbasis[0]["npw"], dtype=complex)
        out[pos] = c_uc
    else:
        out = np.zeros((sc.kbasis[0]["npw"], c_uc.shape[1]), dtype=complex)
        out[pos, :] = c_uc
    return out


def supercell_matrix_element_V(
    sc: PWCrystal,
    v_tot_sc_r: np.ndarray,
    psi_l_sc: np.ndarray,
    psi_r_sc: np.ndarray,
) -> np.ndarray:
    """Compute <psi_l | V_KS_sc | psi_r>_sc in the BvK supercell (local + nonlocal)."""
    kb_sc = sc.kbasis[0]
    u_r = sc.pw_to_r(psi_r_sc, kb_sc)
    HV_r = sc.r_to_pw(v_tot_sc_r * u_r, kb_sc) + sc.apply_vnl(psi_r_sc, kb_sc)
    return psi_l_sc.conj().T @ HV_r


def displaced_supercell_potential(uc: PWCrystal, N: Tuple[int, int, int], disps: List[Tuple[int, int, float]], tol: float = 1e-12, eig_tol: float = 1e-12, nbnd: Optional[int] = None) -> Tuple[PWCrystal, Dict]:
    """Run SCF for supercell with atomic displacements [(sc_atom_idx, alpha, delta_bohr), ...]."""
    sc = make_supercell(uc, N)
    # Apply displacements in Cartesian Bohr
    tau_new = sc.tau.copy()
    for ia_sc, al, dlt in disps:
        tau_new[ia_sc, al] += dlt
    inv_a = np.linalg.inv(sc.a)
    frac_new = tau_new @ inv_a
    atoms_new = [(sc.atoms[i].symbol, tuple(frac_new[i].tolist())) for i in range(sc.natm)]
    masses_new = [sc.atoms[i].mass / AMU_TO_ME for i in range(sc.natm)]
    sc_d = PWCrystal(
        a=sc.a,
        atoms=atoms_new,
        masses_amu=masses_new,
        kmesh=(1, 1, 1),
        ecut_ry=uc.ecut_ry,
        pseudo=uc.pseudo_name,
        xc=uc.xc,
        sigma_ha=uc.sigma,
        fft_mesh=sc.fft_mesh,
        kshift=(0.0, 0.0, 0.0),
        n_threads=uc.n_threads,
        compute_ewald=False,
    )
    if nbnd is None:
        nbnd = sc_d.nocc + (6 if sc_d.sigma > 0 else 2)
    scf_d = sc_d.run_scf(nbnd=nbnd, tol=tol, eig_tol=eig_tol, maxiter=120)
    return sc_d, scf_d


def build_sc_reference(uc: PWCrystal, scf_uc: Dict, N: Tuple[int, int, int], nbnd_uc: int) -> Dict:
    """Build exact unperturbed BvK supercell reference & mapped unit-cell orbitals."""
    sc = make_supercell(uc, N)
    N1, N2, N3 = N
    psi_all = []
    psi_act = []
    evals_act = []
    for i1 in range(N1):
        for i2 in range(N2):
            for i3 in range(N3):
                ik = uc.k_index_map[(i1, i2, i3)]
                kb = uc.kbasis[ik]
                ev = scf_uc["evals"][ik]
                ec = scf_uc["evecs"][ik]
                psi_all.append(map_uc_to_sc_pw(uc, sc, N, ec[:, :nbnd_uc], (i1, i2, i3), kb))
                if uc.sigma == 0.0:
                    na = uc.nocc
                else:
                    na = int(np.sum(fermi(ev - scf_uc["ef"], uc.sigma) > 1e-12)) + 2
                    na = min(max(na, uc.nocc + 2), ec.shape[1])
                psi_act.append(map_uc_to_sc_pw(uc, sc, N, ec[:, :na], (i1, i2, i3), kb))
                evals_act.append(ev[:na])
    c_init = np.hstack(psi_act)
    # Sort columns by energy so Davidson starts cleanly with lowest states
    order = np.argsort(np.concatenate(evals_act))
    c_init = c_init[:, order]
    rho0 = np.tile(scf_uc["rho"], N)
    v0 = np.tile(scf_uc["v_tot"], N)
    return {"sc": sc, "psi_all": psi_all, "c_init": c_init, "rho0": rho0, "v0": v0, "nbnd_sc": c_init.shape[1]}


def fast_displaced_sc_v(
    uc: PWCrystal,
    sc_ref: Dict,
    disps: List[Tuple[int, int, float]],
    tol: float = 1e-9,
    eig_tol: float = 1e-10,
    maxiter: int = 100,
    need_evals: bool = False,
) -> Tuple[PWCrystal, np.ndarray, Dict]:
    """Run SCF on displaced BvK supercell initialized from exact mapped uc orbitals."""
    sc = sc_ref["sc"]
    tau_new = sc.tau.copy()
    for ia_sc, al, dlt in disps:
        tau_new[ia_sc, al] += dlt
    frac_new = tau_new @ np.linalg.inv(sc.a)
    sc_d = PWCrystal(
        a=sc.a,
        atoms=[(sc.atoms[i].symbol, tuple(frac_new[i].tolist())) for i in range(sc.natm)],
        masses_amu=[sc.atoms[i].mass / AMU_TO_ME for i in range(sc.natm)],
        kmesh=(1, 1, 1),
        ecut_ry=uc.ecut_ry,
        pseudo=uc.pseudo_name,
        xc=uc.xc,
        sigma_ha=uc.sigma,
        fft_mesh=sc.fft_mesh,
        kshift=(0.0, 0.0, 0.0),
        n_threads=uc.n_threads,
        compute_ewald=False,
    )
    nr1, nr2, nr3 = sc_d.fft_mesh
    v_ion_r = np.real(spfft.ifftn(sc_d.local_ionic_vG().reshape(nr1, nr2, nr3), workers=sc_d.n_threads) * sc_d.nr)
    rho = sc_ref["rho0"].copy()
    ec = sc_ref["c_init"].copy()
    nbnd = sc_ref["nbnd_sc"]
    mixer = AndersonMixer(beta=0.5, m=8)
    ev = None
    ef = 0.0
    occs = None
    prev_err = 1.0
    for it in range(maxiter):
        v_h = np.real(sc_d.hartree_vr(rho))
        _, vxc, _, _ = sc_d.eval_xc(rho, deriv=1)
        v_tot = v_ion_r + v_h + vxc
        etol = eig_tol if it > 2 else max(eig_tol, min(1e-4, 5e-2 * prev_err))
        ev, ec = sc_d.diag_h(sc_d.kbasis[0], v_tot, nbnd, c_init=ec, tol=etol)
        ef, occs = sc_d._find_ef([ev])
        occ = occs[0]
        act = occ > 1e-15
        u_r = sc_d.pw_to_r(ec[:, act], sc_d.kbasis[0])
        rho_new = 2.0 * np.sum((np.abs(u_r) ** 2) * occ[act][:, None, None, None], axis=0)
        err = float(np.sqrt(np.mean((rho_new - rho) ** 2)) * sc_d.omega)
        prev_err = err
        if err < tol and it >= 2:
            rho = rho_new
            break
        rho = np.maximum(np.real(mixer.update(rho, rho_new)), 1e-14)
    else:
        raise RuntimeError(f"Supercell SCF failed (err={err:.2e})")
    v_h = np.real(sc_d.hartree_vr(rho))
    _, vxc, _, _ = sc_d.eval_xc(rho, deriv=1)
    v_tot = v_ion_r + v_h + vxc
    if need_evals:
        ev, ec = sc_d.diag_h(sc_d.kbasis[0], v_tot, nbnd, c_init=ec, tol=min(eig_tol, 1e-12))
        ef, occs = sc_d._find_ef([ev])
    return sc_d, v_tot, {"evals": ev, "ef": ef, "rho": rho, "it": it, "err": err}


def make_wave_disps(uc: PWCrystal, N: Tuple[int, int, int], ia: int, alpha: int, q_frac: np.ndarray, amp: float, mode: str = "cos") -> List[Tuple[int, int, float]]:
    """Displacements u_{ia, alpha, p} = amp * cos/sin(2 pi q . p) for exact BvK supercell FD."""
    N1, N2, N3 = N
    nat = uc.natm
    disps = []
    for i1 in range(N1):
        for i2 in range(N2):
            for i3 in range(N3):
                ang = 2.0 * np.pi * (q_frac[0] * i1 + q_frac[1] * i2 + q_frac[2] * i3)
                w = math.cos(ang) if mode == "cos" else math.sin(ang)
                if abs(w) > 1e-14:
                    ia_sc = ((i1 * N2 + i2) * N3 + i3) * nat + ia
                    disps.append((ia_sc, alpha, amp * w))
    return disps


def merge_disps(*disp_lists: List[Tuple[int, int, float]]) -> List[Tuple[int, int, float]]:
    acc: Dict[Tuple[int, int], float] = {}
    for dl in disp_lists:
        for ia_sc, al, amp in dl:
            acc[(ia_sc, al)] = acc.get((ia_sc, al), 0.0) + amp
    return [(ia_sc, al, amp) for (ia_sc, al), amp in acc.items() if abs(amp) > 1e-15]


def build_g2_from_cart(
    M_cart: np.ndarray,
    freqs_q: np.ndarray,
    vecs_q: np.ndarray,
    freqs_qp: np.ndarray,
    vecs_qp: np.ndarray,
    masses: np.ndarray,
) -> np.ndarray:
    """Convert Cartesian mixed derivative tensor M_cart[i1, i2, m, n] = <u_{m,k+q+q'}|d_{i1,q} d_{i2,q'} H|u_{n,k}>
    into mode basis g^(2)_{mn, nu, nu'}(k, q, q') following Dai & Giustino Eq. (6) / Giustino RMP Eq. (40).
    Factor 1/2 included!
    """
    nmode = 3 * len(masses)
    inv_sqrt_m = np.repeat(1.0 / np.sqrt(masses), 3)
    # l_q[i, nu] = sqrt(1 / (2 M_i omega_{q, nu})) * e_{i, nu}(q)
    lq = np.zeros((nmode, nmode), dtype=complex)
    lqp = np.zeros((nmode, nmode), dtype=complex)
    for nu in range(nmode):
        if freqs_q[nu] > 1e-6:
            lq[:, nu] = inv_sqrt_m * math.sqrt(0.5 / freqs_q[nu]) * vecs_q[:, nu]
        if freqs_qp[nu] > 1e-6:
            lqp[:, nu] = inv_sqrt_m * math.sqrt(0.5 / freqs_qp[nu]) * vecs_qp[:, nu]
    # g2[m, n, nu, nup] = 0.5 * sum_{i1, i2} lq[i1, nu] * lqp[i2, nup] * M_cart[i1, i2, m, n]
    return 0.5 * np.einsum("iu,jv,ijmn->mnuv", lq, lqp, M_cart, optimize=True)
