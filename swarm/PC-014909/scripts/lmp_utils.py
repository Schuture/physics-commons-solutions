"""In-memory LAMMPS ML-PACE calculator, relaxation, CI-NEB, and HTST utilities."""
from __future__ import annotations
import os
import ctypes
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.optimize import FIRE
from ase.constraints import FixAtoms
from ase.mep import NEB

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

ROOT = Path(__file__).resolve().parents[2]
POTENTIALS = {
    "pace": ROOT / ".tmp" / "pace_weights" / "output_potential.yace",
    "nqc": ROOT / ".tmp" / "pace_weights" / "FeH_NQC_PACE.yace",
}


class PACECalculator(Calculator):
    """Fast persistent in-memory LAMMPS calculator for Fe-H .yace potentials."""

    implemented_properties = ["energy", "forces", "stress"]

    def __init__(self, potential: str = "pace", **kwargs):
        super().__init__(**kwargs)
        pot_path = POTENTIALS.get(potential, Path(potential))
        if not Path(pot_path).exists():
            raise FileNotFoundError(f"Potential not found: {pot_path}")
        self.pot_path = str(Path(pot_path).resolve())
        self.potential_name = potential
        self._lmp = None
        self._natoms = None
        self._cell_sig = None
        self._pbc_sig = None
        self._types_sig = None

    def close(self):
        if self._lmp is not None:
            try:
                self._lmp.close()
            except Exception:
                pass
            self._lmp = None

    def __del__(self):
        self.close()

    def _build_lmp(self, atoms: Atoms):
        from lammps import lammps

        self.close()
        lmp = lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
        lmp.command("units metal")
        lmp.command("atom_style atomic")
        pbc = atoms.get_pbc()
        bstr = " ".join("p" if b else "f" for b in pbc)
        lmp.command(f"boundary {bstr}")
        # Create triclinic box from ASE cell (upper triangular convention)
        cell = np.array(atoms.get_cell(), dtype=float)
        a, b, c = cell[0], cell[1], cell[2]
        ax = np.linalg.norm(a)
        bx = np.dot(b, a) / ax
        by = np.sqrt(max(np.dot(b, b) - bx * bx, 1e-18))
        cx = np.dot(c, a) / ax
        cy = (np.dot(b, c) - bx * cx) / by
        cz = np.sqrt(max(np.dot(c, c) - cx * cx - cy * cy, 1e-18))
        # Rotation matrix Q mapping Cartesian coords into LAMMPS frame
        e1 = a / ax
        e2 = (b - bx * e1) / by
        e3 = np.cross(e1, e2)
        Q = np.vstack([e1, e2, e3])  # row vectors: x_lmp = x @ Q.T
        self._Q = Q

        pos = atoms.get_positions() @ Q.T
        # Pad non-periodic box bounds so atoms never escape
        pad = [0.0 if pbc[i] else 12.0 for i in range(3)]
        xlo, xhi = 0.0, ax
        ylo, yhi = 0.0, by
        zlo, zhi = 0.0, cz
        if not pbc[0]:
            xlo, xhi = float(pos[:, 0].min() - pad[0]), float(pos[:, 0].max() + pad[0])
        if not pbc[1]:
            ylo, yhi = float(pos[:, 1].min() - pad[1]), float(pos[:, 1].max() + pad[1])
        if not pbc[2]:
            zlo, zhi = float(pos[:, 2].min() - pad[2]), float(pos[:, 2].max() + pad[2])

        xy, xz, yz = bx, cx, cy
        # For non-periodic directions, zero tilts if orthogonal slab
        lmp.command(
            f"region box prism {xlo:.12f} {xhi:.12f} {ylo:.12f} {yhi:.12f} "
            f"{zlo:.12f} {zhi:.12f} {xy:.12f} {xz:.12f} {yz:.12f} units box"
        )
        lmp.command("create_box 2 box")
        lmp.command("mass 1 55.845")
        lmp.command("mass 2 1.00784")

        symbols = atoms.get_chemical_symbols()
        types = np.array([1 if s == "Fe" else 2 for s in symbols], dtype=np.int32)
        n = len(atoms)
        coords_flat = np.ascontiguousarray(pos.reshape(-1), dtype=np.float64)
        ids = np.arange(1, n + 1, dtype=np.int32)
        lmp.create_atoms(n, ids, types, coords_flat)

        lmp.command("pair_style pace")
        lmp.command(f"pair_coeff * * {self.pot_path} Fe H")
        lmp.command("neighbor 1.5 bin")
        lmp.command("neigh_modify every 1 delay 0 check yes")
        lmp.command("thermo_modify lost error")
        self._lmp = lmp
        self._natoms = n
        self._cell_sig = cell.copy()
        self._pbc_sig = tuple(bool(x) for x in pbc)
        self._types_sig = tuple(symbols)

    def _needs_rebuild(self, atoms: Atoms) -> bool:
        if self._lmp is None:
            return True
        if len(atoms) != self._natoms:
            return True
        if tuple(bool(x) for x in atoms.get_pbc()) != self._pbc_sig:
            return True
        if tuple(atoms.get_chemical_symbols()) != self._types_sig:
            return True
        if not np.allclose(np.array(atoms.get_cell()), self._cell_sig, atol=1e-10, rtol=1e-10):
            return True
        return False

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        atoms = self.atoms
        rebuild = self._needs_rebuild(atoms)
        if rebuild:
            self._build_lmp(atoms)
        else:
            pos = np.ascontiguousarray(atoms.get_positions() @ self._Q.T, dtype=np.float64)
            nlocal = int(self._lmp.extract_global("nlocal"))
            if nlocal != self._natoms:
                self._build_lmp(atoms)
            else:
                ids = np.asarray(self._lmp.numpy.extract_atom("id"))[:nlocal]
                x_arr = self._lmp.numpy.extract_atom("x")
                inv_idx = np.argsort(ids)
                x_arr[inv_idx] = pos

        # run 0 evaluates E, F, stress
        self._lmp.command("run 0 post no")
        pe = float(self._lmp.get_thermo("pe"))
        nlocal = int(self._lmp.extract_global("nlocal"))
        if nlocal != self._natoms:
            raise RuntimeError(f"Lost atoms in LAMMPS: nlocal={nlocal} != natoms={self._natoms}")
        ids = np.asarray(self._lmp.numpy.extract_atom("id"))[:nlocal]
        f_lmp = np.array(self._lmp.numpy.extract_atom("f"), copy=True)[:nlocal]
        order = np.argsort(ids)
        f_sorted = f_lmp[order]
        forces = f_sorted @ self._Q  # inverse rotation since Q orthogonal

        # Voigt stress in eV/A^3 (ASE convention: negative pressure = compression? ASE uses -P_lmp * bar_to_eVA3)
        bar_to_eVA3 = 1.0 / 1.602176634e6
        # LAMMPS pxx, pyy, pzz, pyz, pxz, pxy in bar (positive = compression)
        pxx = float(self._lmp.get_thermo("pxx"))
        pyy = float(self._lmp.get_thermo("pyy"))
        pzz = float(self._lmp.get_thermo("pzz"))
        pyz = float(self._lmp.get_thermo("pyz"))
        pxz = float(self._lmp.get_thermo("pxz"))
        pxy = float(self._lmp.get_thermo("pxy"))
        # ASE stress = -sigma_lmp_pressure * bar_to_eVA3 (positive = tension)
        stress_lmp = -np.array([pxx, pyy, pzz, pyz, pxz, pxy]) * bar_to_eVA3
        # Rotate stress tensor back if Q != I
        S_lmp = np.array([
            [stress_lmp[0], stress_lmp[5], stress_lmp[4]],
            [stress_lmp[5], stress_lmp[1], stress_lmp[3]],
            [stress_lmp[4], stress_lmp[3], stress_lmp[2]],
        ])
        S = self._Q.T @ S_lmp @ self._Q
        stress = np.array([S[0, 0], S[1, 1], S[2, 2], S[1, 2], S[0, 2], S[0, 1]])

        self.results["energy"] = pe
        self.results["forces"] = forces
        self.results["stress"] = stress


def relax_atoms(atoms: Atoms, calc: PACECalculator, fmax: float = 0.01, steps: int = 400, fixed_indices=None) -> Atoms:
    a = atoms.copy()
    if fixed_indices is not None and len(fixed_indices) > 0:
        a.set_constraint(FixAtoms(indices=list(fixed_indices)))
    else:
        # Preserve any existing constraints
        if atoms.constraints:
            a.set_constraint([c.copy() for c in atoms.constraints])
    a.calc = calc
    opt = FIRE(a, logfile=None, dt=0.1, maxstep=0.15)
    opt.run(fmax=fmax, steps=steps)
    return a


def run_cineb(
    initial: Atoms,
    final: Atoms,
    calc: PACECalculator,
    n_images: int = 11,
    fmax: float = 0.02,
    steps: int = 500,
    k: float = 0.5,
    climb: bool = True,
    method: str = "improvedtangent",
    mic: bool = True,
) -> dict:
    """Run CI-NEB using ASE's NEB + FIRE with shared persistent PACECalculator."""
    n_mid = n_images - 2
    images = [initial.copy()]
    for _ in range(n_mid):
        img = initial.copy()
        if initial.constraints:
            img.set_constraint([c.copy() for c in initial.constraints])
        images.append(img)
    images.append(final.copy())

    for img in images:
        img.calc = calc

    neb = NEB(images, climb=climb, k=k, method=method, allow_shared_calculator=True)
    neb.interpolate(mic=mic, apply_constraint=False)
    opt = FIRE(neb, logfile=None, dt=0.1, maxstep=0.1)
    converged = opt.run(fmax=fmax, steps=steps)

    energies = np.array([img.get_potential_energy() for img in images], dtype=float)
    rel_e = energies - energies[0]
    # Cumulative reaction coordinate (Cartesian path length across all free atoms, plus H-only)
    s_all = np.zeros(len(images))
    s_h = np.zeros(len(images))
    h_idx = [i for i, sym in enumerate(initial.get_chemical_symbols()) if sym == "H"]
    cell = np.array(initial.get_cell())
    pbc = initial.get_pbc()
    for i in range(1, len(images)):
        d = images[i].get_positions() - images[i - 1].get_positions()
        if mic and any(pbc):
            frac = np.linalg.solve(cell.T, d.T).T
            for ax in range(3):
                if pbc[ax]:
                    frac[:, ax] -= np.round(frac[:, ax])
            d = frac @ cell
        s_all[i] = s_all[i - 1] + np.linalg.norm(d)
        if h_idx:
            s_h[i] = s_h[i - 1] + np.linalg.norm(d[h_idx])

    i_max = int(np.argmax(rel_e))
    # Actual max force on neb
    neb_fmax = float(np.linalg.norm(neb.get_forces(), axis=1).max())
    # Min interatomic distances at saddle point
    saddle = images[i_max]
    min_fe_fe, min_fe_h = min_distances(saddle)

    return {
        "converged": bool(converged),
        "n_steps": int(opt.nsteps),
        "n_images": n_images,
        "fmax_final": neb_fmax,
        "energies_eV": energies.tolist(),
        "rel_energies_eV": rel_e.tolist(),
        "s_all_A": s_all.tolist(),
        "s_H_A": s_h.tolist(),
        "barrier_fwd_eV": float(rel_e[i_max]),
        "barrier_rev_eV": float(rel_e[i_max] - rel_e[-1]),
        "delta_E_eV": float(rel_e[-1]),
        "saddle_idx": i_max,
        "saddle_min_FeFe_A": min_fe_fe,
        "saddle_min_FeH_A": min_fe_h,
        "images": images,
    }


def min_distances(atoms: Atoms) -> tuple[float, float]:
    """Compute shortest Fe-Fe and Fe-H distances (with MIC)."""
    dmat = atoms.get_all_distances(mic=True)
    syms = atoms.get_chemical_symbols()
    fe_idx = [i for i, s in enumerate(syms) if s == "Fe"]
    h_idx = [i for i, s in enumerate(syms) if s == "H"]
    min_fefe = np.inf
    if len(fe_idx) >= 2:
        sub = dmat[np.ix_(fe_idx, fe_idx)]
        np.fill_diagonal(sub, np.inf)
        min_fefe = float(sub.min())
    min_feh = np.inf
    if fe_idx and h_idx:
        min_feh = float(dmat[np.ix_(fe_idx, h_idx)].min())
    return min_fefe, min_feh


def local_environment_metrics(atoms: Atoms, h_idx: int | None = None, r_cut_fe: float = 2.6, r_cut_shell: float = 3.2) -> dict:
    """Summarize local Fe-H distances and coordination around H (sanity / extrapolation proxy)."""
    syms = atoms.get_chemical_symbols()
    if h_idx is None:
        h_idx = [i for i, s in enumerate(syms) if s == "H"][0]
    fe_idx = [i for i, s in enumerate(syms) if s == "Fe"]
    dists = atoms.get_distances(h_idx, fe_idx, mic=True)
    d_sorted = np.sort(dists)
    min_fefe, min_feh = min_distances(atoms)
    return {
        "min_FeFe_A": min_fefe,
        "min_FeH_A": min_feh,
        "H_nearest4_Fe_A": [float(x) for x in d_sorted[:4]],
        "H_CN_2p2A": int(np.sum(dists < 2.2)),
        "H_CN_2p6A": int(np.sum(dists < r_cut_fe)),
        "H_CN_3p2A": int(np.sum(dists < r_cut_shell)),
        "H_nn_mean4_A": float(np.mean(d_sorted[:4])),
    }


def h_frequencies_meV(atoms: Atoms, calc: PACECalculator, h_idx: int | None = None, delta: float = 0.005) -> np.ndarray:
    """Compute local 3x3 Hessian eigenvalues for H (in meV; negative = imaginary mode magnitude)."""
    syms = atoms.get_chemical_symbols()
    if h_idx is None:
        h_idx = [i for i, s in enumerate(syms) if s == "H"][0]
    a = atoms.copy()
    a.calc = calc
    mass_H = 1.00784  # amu
    H_mat = np.zeros((3, 3))
    pos0 = a.get_positions().copy()
    for c in range(3):
        p_plus = pos0.copy()
        p_plus[h_idx, c] += delta
        a.set_positions(p_plus)
        f_plus = a.get_forces()[h_idx]
        p_minus = pos0.copy()
        p_minus[h_idx, c] -= delta
        a.set_positions(p_minus)
        f_minus = a.get_forces()[h_idx]
        H_mat[:, c] = -(f_plus - f_minus) / (2.0 * delta)
    H_mat = 0.5 * (H_mat + H_mat.T)
    evals = np.linalg.eigvalsh(H_mat)  # eV / A^2
    # Convert sqrt(|eval|/m) to meV: hbar * sqrt(1 eV / (A^2 * amu)) = 64.654148 meV
    eV_A2_amu_to_meV = 64.654148
    out = np.sign(evals) * np.sqrt(np.abs(evals) / mass_H) * eV_A2_amu_to_meV
    return out


def htst_rate_s(barrier_eV: float, freqs_min_meV: np.ndarray, freqs_ts_meV: np.ndarray, T_K: float = 300.0) -> dict:
    """Harmonic TST attempt frequency nu_0 (s^-1) and rate (s^-1) in Vineyard fixed-Fe-bath H approximation."""
    meV_to_Hz = 1e-3 * 1.602176634e-19 / 6.62607015e-34  # 1 meV / h = 2.417989e11 Hz
    kBT_eV = 8.617333262e-5 * T_K
    pos_min = np.sort(freqs_min_meV[freqs_min_meV > 0.0])
    pos_ts = np.sort(freqs_ts_meV[freqs_ts_meV > 0.0])
    if len(pos_min) != 3 or len(pos_ts) != 2:
        return {
            "valid": False,
            "nu0_THz": np.nan,
            "rate_s": np.nan,
            "zpe_min_meV": float(0.5 * np.sum(pos_min)),
            "zpe_ts_meV": float(0.5 * np.sum(pos_ts)),
            "dZPE_eV": np.nan,
            "imag_ts_meV": float(freqs_ts_meV[0]) if freqs_ts_meV[0] < 0 else 0.0,
        }
    nu0_Hz = (np.prod(pos_min) / np.prod(pos_ts)) * meV_to_Hz
    dZPE_eV = 0.5 * (np.sum(pos_ts) - np.sum(pos_min)) * 1e-3
    rate_cl = nu0_Hz * np.exp(-barrier_eV / kBT_eV)
    rate_zpe = nu0_Hz * np.exp(-(barrier_eV + dZPE_eV) / kBT_eV)
    return {
        "valid": True,
        "nu0_THz": float(nu0_Hz * 1e-12),
        "rate_cl_s": float(rate_cl),
        "rate_zpe_s": float(rate_zpe),
        "zpe_min_meV": float(0.5 * np.sum(pos_min)),
        "zpe_ts_meV": float(0.5 * np.sum(pos_ts)),
        "dZPE_eV": float(dZPE_eV),
        "barrier_zpe_eV": float(barrier_eV + dZPE_eV),
        "imag_ts_meV": float(freqs_ts_meV[0]),
    }


def make_local_fix_indices(atoms: Atoms, center_xyz: np.ndarray, r_act: float = 6.5, base_fixed=None) -> list[int]:
    """Keep base_fixed AND all Fe atoms farther than r_act (MIC) from center_xyz frozen; H is always free."""
    fixed = set(int(i) for i in (base_fixed or []))
    cell = np.array(atoms.get_cell())
    pbc = atoms.get_pbc()
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    # Orthogonal / general MIC distance via fractional wrap
    diffs = pos - np.asarray(center_xyz, dtype=float)
    if any(pbc):
        frac = np.linalg.solve(cell.T, diffs.T).T
        for ax in range(3):
            if pbc[ax]:
                frac[:, ax] -= np.round(frac[:, ax])
        diffs = frac @ cell
    d2 = np.sum(diffs * diffs, axis=1)
    for i, sym in enumerate(syms):
        if sym == "Fe" and d2[i] > r_act * r_act:
            fixed.add(i)
    return sorted(fixed)


def relax_local(atoms: Atoms, calc: PACECalculator, center_xyz=None, r_act: float = 6.5, fmax: float = 0.015, steps: int = 180) -> Atoms:
    a = atoms.copy()
    base_fix = []
    for c in atoms.constraints:
        if isinstance(c, FixAtoms):
            base_fix.extend(int(i) for i in c.get_indices())
    if center_xyz is None:
        h_idx = [i for i, s in enumerate(a.get_chemical_symbols()) if s == "H"]
        center_xyz = a.positions[h_idx[0]] if h_idx else a.positions.mean(axis=0)
    fix_idx = make_local_fix_indices(a, center_xyz, r_act=r_act, base_fixed=base_fix)
    a.set_constraint(FixAtoms(indices=fix_idx))
    a.calc = calc
    opt = FIRE(a, logfile=None, dt=0.1, maxstep=0.15)
    opt.run(fmax=fmax, steps=steps)
    return a


def run_local_cineb(
    initial: Atoms,
    final: Atoms,
    calc: PACECalculator,
    n_images: int = 13,
    r_act: float = 6.5,
    fmax: float = 0.02,
    steps: int = 280,
    k: float = 0.3,
    climb: bool = True,
    mic: bool = True,
) -> dict:
    """Fast local-active-zone CI-NEB (preserves base FixAtoms + freezes Fe beyond r_act from H midpoint)."""
    base_fix = []
    for c in initial.constraints:
        if isinstance(c, FixAtoms):
            base_fix.extend(int(i) for i in c.get_indices())
    h_idx = [i for i, s in enumerate(initial.get_chemical_symbols()) if s == "H"][0]
    p1 = initial.positions[h_idx]
    p2 = final.positions[h_idx]
    d = p2 - p1
    cell = np.array(initial.get_cell())
    pbc = initial.get_pbc()
    if mic and any(pbc):
        frac = np.linalg.solve(cell.T, d)
        for ax in range(3):
            if pbc[ax]:
                frac[ax] -= round(frac[ax])
        d = frac @ cell
    mid = p1 + 0.5 * d
    fix_idx = make_local_fix_indices(initial, mid, r_act=r_act, base_fixed=base_fix)
    ini = initial.copy(); fin = final.copy()
    ini.set_constraint(FixAtoms(indices=fix_idx))
    fin.set_constraint(FixAtoms(indices=fix_idx))
    return run_cineb(ini, fin, calc, n_images=n_images, fmax=fmax, steps=steps, k=k, climb=climb, mic=mic)
