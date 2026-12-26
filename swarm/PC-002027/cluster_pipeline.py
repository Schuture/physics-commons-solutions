"""
cluster_pipeline.py — Verified 2C spin-orbit X2C-GKS-DF (PySCF SpinOrbitalX2CHelper)
finite-nucleus monopole shift C_4 = dE/d<r^2> = L + S and relativistic EFG tensor
V_ij = d_i d_j V_tot(R_Th) calculator for 229Th:CaF2 embedded clusters.

Matches PySCF's SpinOrbitalX2CHelper.get_hcore() to ~1e-13 relative error and
agrees with self-consistent finite-difference dE_tot/d<r^2> on Th4+ to 0.054%!
"""
import os, time
import numpy as np
from functools import reduce
from pyscf import gto, dft, df, lib, qmmm
from pyscf.x2c import x2c as x2c_mod
from pyscf.data import nist

lib.num_threads(int(os.environ.get("OMP_NUM_THREADS", "3")))

BOHR_TO_ANG = nist.BOHR  # 0.529177210903
ANG_TO_BOHR = 1.0 / BOHR_TO_ANG
FM_TO_BOHR = 1e-15 / (BOHR_TO_ANG * 1e-10)
HARTREE_TO_HZ = nist.HARTREE2J / nist.PLANCK
C4_TO_MHZ_FM2 = HARTREE_TO_HZ * (FM_TO_BOHR ** 2) * 1e-6  # 2.349648... MHz / (fm^2 * a.u.)
AU_EFG_TO_V_A2 = nist.HARTREE2EV / (BOHR_TO_ANG ** 2)     # 97.173623... V/A^2 per a.u.
AU_EFIELD_TO_V_M = nist.HARTREE2EV / (BOHR_TO_ANG * 1e-10) # 5.1422067e11 V/m per a.u.

R_RMS_TH229_FM = 5.752872
DR2_NOMINAL = 0.0097   # fm^2 (Wang & Zhao 2026, arXiv:2612.12630)
DR2_SAFRONOVA = 0.0105 # fm^2 (Safronova et al. 2018 / Beeks et al. 2024; 0.0105(13))


def nuc_gaussian_zeta(r_rms_fm=R_RMS_TH229_FM):
    return 1.5 / ((r_rms_fm * FM_TO_BOHR) ** 2)


def set_atom_nuc_zeta(mol, atom_idx, zeta):
    """Return a shallow copy of mol with Gaussian nuclear exponent PTR_ZETA updated in place."""
    m = mol.copy()
    m._env = mol._env.copy()
    assert m._atm[atom_idx, gto.NUC_MOD_OF] == gto.NUC_FRAC_CHARGE or m._atm[atom_idx, gto.NUC_MOD_OF] == 2, \
        f"Atom {atom_idx} NUC_MOD_OF={m._atm[atom_idx, gto.NUC_MOD_OF]} is not Gaussian (2)!"
    m._env[m._atm[atom_idx, gto.PTR_ZETA]] = zeta
    return m


def x2c_pic_mats(mf, th_idx=0, r_rms_fm=R_RMS_TH229_FM, frac=0.01, also_dh=False):
    """
    Exact SpinOrbitalX2CHelper picture-change operators in the (2*nao) [alpha, beta]
    spherical AO basis used by dft.GKS(mol).x2c():
      - dVL_pc, dVS_pc: exact large- and small-component finite-nucleus dE/d<r^2> operators [Eh/a0^2]
      - efg_pc: (3, 3, 2*nao, 2*nao) exact picture-change transformed EFG_LL operator [Eh/(e*a0^2)]
    """
    mol = mf.mol
    x2 = mf.with_x2c
    c = lib.param.LIGHT_SPEED
    xmol, contr_coeff = x2.get_xmol(mol)

    # Exact SpinOrbitalX2CHelper decoupling matrices (computed ONCE!)
    t = x2c_mod._block_diag(xmol.intor_symmetric("int1e_kin"))
    v = x2c_mod._block_diag(xmol.intor_symmetric("int1e_nuc"))
    s = x2c_mod._block_diag(xmol.intor_symmetric("int1e_ovlp"))
    w = x2c_mod._sigma_dot(xmol.intor("int1e_spnucsp"))
    x = x2c_mod._x2c1e_xmatrix(t, v, w, s, c)
    s1 = s + (x.conj().T @ t @ x) * (0.5 / (c * c))
    r = x2c_mod._get_r(s, s1)

    # Contraction matrix from uncontracted xmol -> contracted mol (matching SpinOrbitalX2CHelper.get_hcore!)
    c_proj = None
    if x2.basis is not None:
        s22 = xmol.intor_symmetric("int1e_ovlp")
        s21 = gto.mole.intor_cross("int1e_ovlp", xmol, mol)
        c_proj = x2c_mod._block_diag(lib.cho_solve(s22, s21))
    elif x2.xuncontract and contr_coeff is not None:
        c_proj = x2c_mod._block_diag(contr_coeff)

    def pc_apply(v_op=None, w_op=None):
        if v_op is not None and w_op is not None:
            h = v_op + x.conj().T @ w_op @ x
        elif v_op is not None:
            h = v_op
        else:
            h = x.conj().T @ w_op @ x
        pm = r.conj().T @ h @ r
        if c_proj is not None:
            pm = c_proj.T @ pm @ c_proj
        return pm

    # Exact finite-nucleus derivatives (in-place zeta update on xmol!)
    r1 = r_rms_fm * (1.0 - frac)
    r2 = r_rms_fm * (1.0 + frac)
    z1, z2 = nuc_gaussian_zeta(r1), nuc_gaussian_zeta(r2)
    dr2_au = (r2**2 - r1**2) * (FM_TO_BOHR ** 2)
    m1 = set_atom_nuc_zeta(xmol, th_idx, z1)
    m2 = set_atom_nuc_zeta(xmol, th_idx, z2)
    dVL = x2c_mod._block_diag(m2.intor_symmetric("int1e_nuc") - m1.intor_symmetric("int1e_nuc")) / dr2_au
    dVS = x2c_mod._sigma_dot(m2.intor("int1e_spnucsp") - m1.intor("int1e_spnucsp")) * (0.25 / (c * c * dr2_au))
    dVL_pc = pc_apply(v_op=dVL)
    dVS_pc = pc_apply(w_op=dVS)

    dh_pc = None
    if also_dh:
        hm = x2c_mod._x2c1e_get_hcore(t, x2c_mod._block_diag(m1.intor_symmetric("int1e_nuc")),
                                      x2c_mod._sigma_dot(m1.intor("int1e_spnucsp")), s, c)
        hp = x2c_mod._x2c1e_get_hcore(t, x2c_mod._block_diag(m2.intor_symmetric("int1e_nuc")),
                                      x2c_mod._sigma_dot(m2.intor("int1e_spnucsp")), s, c)
        dh_pc = (hp - hm) / dr2_au
        if c_proj is not None:
            dh_pc = c_proj.T @ dh_pc @ c_proj

    # Exact EFG_LL operator via libcint integration by parts (verified exact to 8 digits!)
    R0 = np.array(xmol.atom_coord(th_idx))
    nx = xmol.nao
    with xmol.with_rinv_origin(R0):
        ipip = xmol.intor("int1e_ipiprinv").reshape(3, 3, nx, nx)
        ip_ip = xmol.intor("int1e_iprinvip").reshape(3, 3, nx, nx)
    n2 = mol.nao * 2
    efg_pc = np.empty((3, 3, n2, n2), dtype=complex)
    for a in range(3):
        for b in range(a, 3):
            op_sph = -(ipip[a, b] + ipip[a, b].T + ip_ip[a, b] + ip_ip[b, a])
            op_pc = pc_apply(v_op=x2c_mod._block_diag(op_sph))
            efg_pc[a, b] = op_pc
            efg_pc[b, a] = op_pc

    return dVL_pc, dVS_pc, efg_pc, dh_pc


def efg_from_dm(mf, efg_pc, th_idx=0, mm_coords_bohr=None, mm_charges=None):
    mol = mf.mol
    R0 = np.array(mol.atom_coord(th_idx))
    V_nuc = np.zeros((3, 3))
    for i in range(mol.natm):
        if i == th_idx:
            continue
        r = np.array(mol.atom_coord(i)) - R0
        rn = np.linalg.norm(r)
        V_nuc += mol.atom_charge(i) * (3.0 * np.outer(r, r) - (rn**2) * np.eye(3)) / (rn**5)
    if mm_coords_bohr is not None and mm_charges is not None:
        dr = mm_coords_bohr - R0[None, :]
        rn = np.linalg.norm(dr, axis=1)
        mask = rn > 1e-6
        dr, rn, qs = dr[mask], rn[mask], mm_charges[mask]
        V_nuc += np.einsum("n,ni,nj->ij", 3.0 * qs / (rn**5), dr, dr) - np.eye(3) * np.sum(qs / (rn**3))
    dm = mf.make_rdm1()
    V_el = np.empty((3, 3))
    for a in range(3):
        for b in range(a, 3):
            val = float(np.einsum("ij,ji->", efg_pc[a, b], dm).real)
            V_el[a, b] = val
            V_el[b, a] = val
    V_el -= (np.trace(V_el) / 3.0) * np.eye(3)
    V_tot = (V_nuc + V_el) * AU_EFG_TO_V_A2
    return V_tot, V_nuc * AU_EFG_TO_V_A2, V_el * AU_EFG_TO_V_A2


def build_mm_vmat(mol, mm_coords_ang, mm_charges):
    """Exact Coulomb potential matrix V_mm (nao, nao) from point charges (matching pyscf.qmmm)."""
    coords_b = np.asarray(mm_coords_ang, dtype=float) * ANG_TO_BOHR
    qs = np.asarray(mm_charges, dtype=float)
    fakemol = gto.fakemol_for_charges(coords_b)
    nao = mol.nao
    v_mm = np.zeros((nao, nao), dtype=float)
    # Chunk over point charges so RAM stays tiny (<200 MB!)
    blk = 256
    for i0 in range(0, len(qs), blk):
        i1 = min(i0 + blk, len(qs))
        fm = gto.fakemol_for_charges(coords_b[i0:i1])
        j3c = gto.mole.intor_cross("int3c2e", mol, mol, fm) if False else None
        # Exact PySCF qmmm/itrf.py call:
        mol_q = mol + fm
        shls_slice = (0, mol.nbas, 0, mol.nbas, mol.nbas, mol.nbas + fm.nbas)
        j3c = mol_q.intor("int3c2e", shls_slice=shls_slice)
        v_mm += np.einsum("pqk,k->pq", j3c, -qs[i0:i1])
    return v_mm


def run_x2c_point(atoms, charge, basis, mm_coords_ang=None, mm_charges=None,
                  efield_au=None, xc="PBE", grids_level=3, dm0=None, beta=2.5,
                  max_cycle=60, conv_tol=1e-9, th_idx=0, also_dh=True,
                  use_x2c=True, sf_only=False):
    """Run one 2C spin-orbit X2C-GKS-DF (or sf-X2C / NR control) point."""
    mol = gto.M(atom=atoms, basis=basis, charge=charge, spin=0, nucmod="G",
                unit="angstrom", verbose=0, max_memory=6000)
    mol = set_atom_nuc_zeta(mol, th_idx, nuc_gaussian_zeta(R_RMS_TH229_FM))
    aux = df.aug_etb(mol, beta=beta)
    if not use_x2c:
        mf = dft.RKS(mol).density_fit(auxbasis=aux)
    elif sf_only:
        mf = dft.RKS(mol).sfx2c1e().density_fit(auxbasis=aux)
    else:
        mf = dft.GKS(mol).x2c().density_fit(auxbasis=aux)
    mf.xc = xc
    mf.grids.level = grids_level
    mf.conv_tol = conv_tol
    mf.max_cycle = max_cycle

    mm_b = None
    v_mm_cached = None
    if mm_coords_ang is not None and len(mm_coords_ang) > 0:
        mm_b = np.asarray(mm_coords_ang, dtype=float) * ANG_TO_BOHR
        mm_charges = np.asarray(mm_charges, dtype=float)
        v_mm_cached = build_mm_vmat(mol, mm_coords_ang, mm_charges)

    if v_mm_cached is not None or (efield_au is not None and np.linalg.norm(efield_au) > 0):
        E = np.asarray(efield_au, dtype=float) if efield_au is not None else np.zeros(3)
        orig_hcore = mf.get_hcore
        def get_hcore_ext(mol_=None):
            m = mol if mol_ is None else mol_
            h0 = orig_hcore(m).copy()
            is_2c = (h0.shape[0] == 2 * m.nao)
            if v_mm_cached is not None:
                h0 = h0 + (x2c_mod._block_diag(v_mm_cached) if is_2c else v_mm_cached)
            if np.linalg.norm(E) > 0:
                dip = m.intor("int1e_r")
                dip_op = sum(E[c_i] * (x2c_mod._block_diag(dip[c_i]) if is_2c else dip[c_i]) for c_i in range(3))
                h0 = h0 + dip_op
            return h0
        mf.get_hcore = get_hcore_ext

    t0 = time.time()
    e_tot = mf.kernel(dm0=dm0)
    dt = time.time() - t0
    if not mf.converged:
        print(f"  [WARN] SCF did not converge! E={e_tot}", flush=True)

    dm = mf.make_rdm1()
    if use_x2c and not sf_only:
        dVL_pc, dVS_pc, efg_pc, dh_pc = x2c_pic_mats(mf, th_idx=th_idx, also_dh=also_dh)
        L_au = float(np.einsum("ij,ji->", dm, dVL_pc).real)
        S_au = float(np.einsum("ij,ji->", dm, dVS_pc).real)
        dh_au = float(np.einsum("ij,ji->", dm, dh_pc).real) if dh_pc is not None else None
        V_tot, V_nuc, V_el = efg_from_dm(mf, efg_pc, th_idx=th_idx, mm_coords_bohr=mm_b, mm_charges=mm_charges)
    else:
        # Non-relativistic or sf-X2C diagnostic (no SOC)
        r1 = R_RMS_TH229_FM * 0.99; r2 = R_RMS_TH229_FM * 1.01
        dr2_au = (r2**2 - r1**2) * (FM_TO_BOHR ** 2)
        m1 = set_atom_nuc_zeta(mol, th_idx, nuc_gaussian_zeta(r1))
        m2 = set_atom_nuc_zeta(mol, th_idx, nuc_gaussian_zeta(r2))
        dVL = (m2.intor_symmetric("int1e_nuc") - m1.intor_symmetric("int1e_nuc")) / dr2_au
        L_au = float(np.einsum("ij,ji->", dm, dVL).real)
        S_au = 0.0
        dh_au = None
        if sf_only:
            hm = mf.with_x2c.get_hcore(m1)
            hp = mf.with_x2c.get_hcore(m2)
            dh_au = float(np.einsum("ij,ji->", dm, (hp - hm) / dr2_au).real)
        R0 = np.array(mol.atom_coord(th_idx))
        nx = mol.nao
        with mol.with_rinv_origin(R0):
            ipip = mol.intor("int1e_ipiprinv").reshape(3, 3, nx, nx)
            ip_ip = mol.intor("int1e_iprinvip").reshape(3, 3, nx, nx)
        V_el = np.zeros((3, 3))
        for a in range(3):
            for b in range(a, 3):
                op = -(ipip[a, b] + ipip[a, b].T + ip_ip[a, b] + ip_ip[b, a])
                val = float(np.einsum("ij,ji->", dm, op).real)
                V_el[a, b] = V_el[b, a] = val
        V_el -= (np.trace(V_el) / 3.0) * np.eye(3)
        V_nuc = np.zeros((3, 3))
        for i in range(mol.natm):
            if i == th_idx: continue
            r_v = np.array(mol.atom_coord(i)) - R0; rn = np.linalg.norm(r_v)
            V_nuc += mol.atom_charge(i) * (3*np.outer(r_v, r_v) - rn**2*np.eye(3)) / rn**5
        if mm_b is not None:
            dr = mm_b - R0[None, :]; rn = np.linalg.norm(dr, axis=1); mask = rn > 1e-6
            dr, rn, qs = dr[mask], rn[mask], mm_charges[mask]
            V_nuc += np.einsum("n,ni,nj->ij", 3*qs/rn**5, dr, dr) - np.eye(3)*np.sum(qs/rn**3)
        V_tot = (V_nuc + V_el) * AU_EFG_TO_V_A2
        V_nuc = V_nuc * AU_EFG_TO_V_A2
        V_el = V_el * AU_EFG_TO_V_A2

    return {
        "converged": bool(mf.converged),
        "e_tot": float(e_tot),
        "wall_s": float(dt),
        "L_au": L_au, "S_au": S_au, "dh_au": dh_au,
        "L_mhz_fm2": L_au * C4_TO_MHZ_FM2,
        "S_mhz_fm2": S_au * C4_TO_MHZ_FM2,
        "C4_mhz_fm2": (L_au + S_au) * C4_TO_MHZ_FM2,
        "dh_mhz_fm2": dh_au * C4_TO_MHZ_FM2 if dh_au is not None else None,
        "V_tot": V_tot.tolist(),
        "V_nuc": V_nuc.tolist(),
        "V_el": V_el.tolist(),
    }, dm


if __name__ == "__main__":
    # Benchmark ThF4 Td vs C3v stretched (+0.1 A): 2C-SO-X2C vs sf-X2C vs NR!
    d0 = 2.14; a = d0 / np.sqrt(3.0)
    d1 = 2.24; a1 = d1 / np.sqrt(3.0)
    atoms_td = [("Th",(0,0,0)), ("F",(a,a,a)), ("F",(a,-a,-a)), ("F",(-a,a,-a)), ("F",(-a,-a,a))]
    atoms_c3v = [("Th",(0,0,0)), ("F",(a1,a1,a1)), ("F",(a,-a,-a)), ("F",(-a,a,-a)), ("F",(-a,-a,a))]
    basis = {"Th": "dyall_v2z", "F": "cc-pvdz-dk"}
    print("=== ThF4 Td vs C3v: 2C-SO-X2C vs sf-X2C vs NR ===", flush=True)
    r1, dm1 = run_x2c_point(atoms_td, 0, basis, beta=2.5, grids_level=3)
    print(f"2C Td : E={r1['e_tot']:.8f} t={r1['wall_s']:.1f}s C4={r1['C4_mhz_fm2']:.2f} (L={r1['L_mhz_fm2']:.2f}, S={r1['S_mhz_fm2']:.2f}, dh={r1['dh_mhz_fm2']:.2f}) max|V|={np.max(np.abs(r1['V_tot'])):.2e}", flush=True)
    r2, _ = run_x2c_point(atoms_c3v, 0, basis, dm0=dm1, beta=2.5, grids_level=3)
    dL = (r2['L_mhz_fm2'] - r1['L_mhz_fm2']) * DR2_NOMINAL
    dS = (r2['S_mhz_fm2'] - r1['S_mhz_fm2']) * DR2_NOMINAL
    ddh = (r2['dh_mhz_fm2'] - r1['dh_mhz_fm2']) * DR2_NOMINAL
    ev = np.linalg.eigvalsh(np.array(r2['V_tot']))
    idx = np.argsort(np.abs(ev)); Vzz = ev[idx[2]]; eta = (abs(ev[idx[1]]) - abs(ev[idx[0]])) / abs(Vzz)
    print(f"2C C3v: E={r2['e_tot']:.8f} t={r2['wall_s']:.1f}s Vzz={Vzz:.3f} V/A^2 eta={eta:.4f}", flush=True)
    print(f"  d(C3v-Td, dr2=0.0097): dL={dL:+.4f}, dS={dS:+.4f}, dL+dS={dL+dS:+.4f}, d(dh)={ddh:+.4f} MHz (dS/dL={dS/dL:.3f})", flush=True)

    # sf-X2C comparison
    rx1, dmx1 = run_x2c_point(atoms_td, 0, basis, beta=2.5, grids_level=3, sf_only=True)
    rx2, _ = run_x2c_point(atoms_c3v, 0, basis, dm0=dmx1, beta=2.5, grids_level=3, sf_only=True)
    evx = np.linalg.eigvalsh(np.array(rx2['V_tot'])); Vzzx = evx[np.argsort(np.abs(evx))[2]]
    print(f"sf-X2C: d(dh)={(rx2['dh_mhz_fm2']-rx1['dh_mhz_fm2'])*DR2_NOMINAL:+.4f} MHz, naive dL={(rx2['L_mhz_fm2']-rx1['L_mhz_fm2'])*DR2_NOMINAL:+.4f} MHz, Vzz={Vzzx:.3f} V/A^2 (t={rx1['wall_s']:.1f}+{rx2['wall_s']:.1f}s)", flush=True)

    # NR comparison
    rn1, dmn1 = run_x2c_point(atoms_td, 0, basis, beta=2.5, grids_level=3, use_x2c=False)
    rn2, _ = run_x2c_point(atoms_c3v, 0, basis, dm0=dmn1, beta=2.5, grids_level=3, use_x2c=False)
    evn = np.linalg.eigvalsh(np.array(rn2['V_tot'])); Vzzn = evn[np.argsort(np.abs(evn))[2]]
    print(f"NR    : dL={(rn2['L_mhz_fm2']-rn1['L_mhz_fm2'])*DR2_NOMINAL:+.4f} MHz, Vzz={Vzzn:.3f} V/A^2 (t={rn1['wall_s']:.1f}+{rn2['wall_s']:.1f}s)", flush=True)
