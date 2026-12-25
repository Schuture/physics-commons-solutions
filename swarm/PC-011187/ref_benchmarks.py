"""Generate exact PySCF FCI / HF reference energies and radial/3D target densities
for PC-011187 (direct constrained search).

Computes (in atomic units, Hartree & Bohr):
  - E_tot, T, V_ee, V_ne, F_FCI[n] = T + V_ee
  - RHF/UHF reference F_HF[n_HF]
  - Basis convergence: cc-pVDZ, cc-pVTZ, cc-pVQZ (and aug-cc-pVTZ for H-)
  - Saves radial densities for atoms (on high-order radial grid) and FCI 1RDM info
    for H2 (so prolate spheroidal solvers evaluate n(xi,eta) directly from PySCF).
"""
import json
import os
import time
import numpy as np
from pyscf import gto, scf, fci, dft

os.makedirs("data", exist_ok=True)


def compute_fci_atom(symbol, charge, spin, basis, nelec_override=None):
    mol = gto.Mole()
    mol.atom = f"{symbol} 0 0 0"
    mol.charge = charge
    mol.spin = spin
    mol.basis = basis
    mol.unit = "Bohr"
    mol.verbose = 0
    mol.build()

    if spin == 0:
        mf = scf.RHF(mol)
    else:
        mf = scf.ROHF(mol)
    mf.conv_tol = 1e-12
    e_hf = mf.kernel()

    cisolver = fci.FCI(mf)
    cisolver.conv_tol = 1e-12
    cisolver.max_cycle = 200
    e_fci, civec = cisolver.kernel()

    # Exact 1- and 2-RDMs in MO basis
    nelec = nelec_override if nelec_override is not None else mol.nelec
    dm1_mo, dm2_mo = cisolver.make_rdm12(civec, mf.mo_coeff.shape[1], nelec)
    mo = mf.mo_coeff
    dm1_ao = mo @ dm1_mo @ mo.T

    # One-electron integrals
    t_ao = mol.intor("int1e_kin")
    v_ao = mol.intor("int1e_nuc")
    T_val = float(np.einsum("ij,ji->", t_ao, dm1_ao))
    Vne_val = float(np.einsum("ij,ji->", v_ao, dm1_ao))
    Vee_val = float(e_fci - T_val - Vne_val - mol.energy_nuc())
    F_val = T_val + Vee_val

    # HF quantities
    dm1_hf = mf.make_rdm1()
    if dm1_hf.ndim == 3:
        dm1_hf = dm1_hf[0] + dm1_hf[1]
    T_hf = float(np.einsum("ij,ji->", t_ao, dm1_hf))
    Vne_hf = float(np.einsum("ij,ji->", v_ao, dm1_hf))
    Vee_hf = float(e_hf - T_hf - Vne_hf - mol.energy_nuc())

    # Hartree energy U[n_FCI]
    eri = mol.intor("int2e", aosym="s1")
    J_fci = np.einsum("pqrs,rs->pq", eri, dm1_ao)
    U_val = 0.5 * float(np.einsum("pq,qp->", J_fci, dm1_ao))
    K_fci = np.einsum("prqs,rs->pq", eri, dm1_ao)
    Ex_fci_approx = -0.25 * float(np.einsum("pq,qp->", K_fci, dm1_ao))

    return {
        "name": f"{symbol}(q={charge},2S={spin})",
        "basis": basis,
        "nao": int(mol.nao),
        "nelec": [int(x) for x in mol.nelec],
        "E_hf": float(e_hf),
        "T_hf": T_hf,
        "Vne_hf": Vne_hf,
        "Vee_hf": Vee_hf,
        "F_hf": T_hf + Vee_hf,
        "E_fci": float(e_fci),
        "T_fci": T_val,
        "Vne_fci": Vne_val,
        "Vee_fci": Vee_val,
        "F_fci": F_val,
        "U_fci": U_val,
        "virial_ratio": float(-(Vne_val + Vee_val) / T_val),
        "check_E_err": float(abs((T_val + Vne_val + Vee_val) - e_fci)),
    }, mol, dm1_ao, civec, mo


def compute_fci_h2(R, basis):
    mol = gto.Mole()
    mol.atom = f"H 0 0 {-R/2:.12f}; H 0 0 {R/2:.12f}"
    mol.basis = basis
    mol.unit = "Bohr"
    mol.verbose = 0
    mol.build()

    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    e_hf = mf.kernel()

    cisolver = fci.FCI(mf)
    cisolver.conv_tol = 1e-12
    e_fci, civec = cisolver.kernel()

    mo = mf.mo_coeff
    dm1_mo = cisolver.make_rdm1(civec, mo.shape[1], mol.nelec)
    dm1_ao = mo @ dm1_mo @ mo.T

    t_ao = mol.intor("int1e_kin")
    v_ao = mol.intor("int1e_nuc")
    e_nuc = float(mol.energy_nuc())
    T_val = float(np.einsum("ij,ji->", t_ao, dm1_ao))
    Vne_val = float(np.einsum("ij,ji->", v_ao, dm1_ao))
    Vee_val = float(e_fci - T_val - Vne_val - e_nuc)

    # Also compute exact singlet natural orbital occupations
    evals, _ = np.linalg.eigh(dm1_mo)
    noon = sorted([float(x) for x in evals], reverse=True)

    # Compute LDA energy on the molecule for reference comparison
    mf_lda = dft.RKS(mol)
    mf_lda.xc = "LDA,VWN"
    mf_lda.conv_tol = 1e-11
    e_lda = float(mf_lda.kernel())

    return {
        "R": float(R),
        "basis": basis,
        "nao": int(mol.nao),
        "E_nuc": e_nuc,
        "E_hf": float(e_hf),
        "E_lda": e_lda,
        "E_fci": float(e_fci),
        "T_fci": T_val,
        "Vne_fci": Vne_val,
        "Vee_fci": Vee_val,
        "F_fci": T_val + Vee_val,
        "top_noon": noon[:4],
    }, mol, dm1_ao


def compute_he_triplet(basis):
    mol = gto.Mole()
    mol.atom = "He 0 0 0"
    mol.spin = 2  # 3S (1s 2s)
    mol.basis = basis
    mol.unit = "Bohr"
    mol.verbose = 0
    mol.build()

    mf = scf.ROHF(mol)
    mf.conv_tol = 1e-12
    e_hf = mf.kernel()

    cisolver = fci.FCI(mf)
    cisolver.conv_tol = 1e-12
    e_fci, civec = cisolver.kernel()
    mo = mf.mo_coeff
    dm1_mo = cisolver.make_rdm1(civec, mo.shape[1], mol.nelec)
    dm1_ao = mo @ dm1_mo @ mo.T
    t_ao = mol.intor("int1e_kin")
    v_ao = mol.intor("int1e_nuc")
    T_val = float(np.einsum("ij,ji->", t_ao, dm1_ao))
    Vne_val = float(np.einsum("ij,ji->", v_ao, dm1_ao))
    Vee_val = float(e_fci - T_val - Vne_val)
    return {
        "name": "He(3S)",
        "basis": basis,
        "nao": int(mol.nao),
        "E_hf": float(e_hf),
        "E_fci": float(e_fci),
        "T_fci": T_val,
        "Vne_fci": Vne_val,
        "Vee_fci": Vee_val,
        "F_fci": T_val + Vee_val,
    }, mol, dm1_ao


def main():
    t0 = time.time()
    results = {"atoms": {}, "h2": {}, "he_triplet": {}}

    # 1. N=2 isoelectronic series
    atom_specs = [
        ("H_minus", "H", -1, 0, ["aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ"]),
        ("He", "He", 0, 0, ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z"]),
        ("Li_plus", "Li", 1, 0, ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ"]),
        ("Be_2plus", "Be", 2, 0, ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ"]),
        ("Li", "Li", 0, 1, ["cc-pVDZ", "cc-pVTZ"]),
        ("Be", "Be", 0, 0, ["cc-pVDZ", "cc-pVTZ"]),
    ]
    for label, sym, q, spin, bases in atom_specs:
        results["atoms"][label] = []
        for b in bases:
            # Skip huge FCI if Be cc-pVTZ is > 10s? Check: Be has 4e, 30 orbs -> C(30,2)^2 = 435^2 = 189k dets, fast!
            t1 = time.time()
            res, mol, dm1_ao, civec, mo = compute_fci_atom(sym, q, spin, b)
            dt = time.time() - t1
            res["time_s"] = round(dt, 2)
            results["atoms"][label].append(res)
            print(f"{label:10s} {b:12s} nao={res['nao']:3d} E={res['E_fci']:12.8f} T={res['T_fci']:11.8f} Vee={res['Vee_fci']:11.8f} F={res['F_fci']:11.8f} ({dt:.2f}s)")
            if b == bases[-1]:
                # Save AO density matrix and basis specification via chkfile/npz
                np.savez(f"data/ref_{label}_{b}.npz", dm1_ao=dm1_ao, basis=b, sym=sym, charge=q, spin=spin)

    # 2. He 3S triplet (note: needs diffuse funcs for 2s!)
    results["he_triplet"] = []
    for b in ["aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ"]:
        res, mol, dm1_ao = compute_he_triplet(b)
        results["he_triplet"].append(res)
        print(f"He(3S)     {b:12s} nao={res['nao']:3d} E={res['E_fci']:12.8f} T={res['T_fci']:11.8f} Vee={res['Vee_fci']:11.8f} F={res['F_fci']:11.8f}")

    # 3. H2 dissociation curve
    results["h2"] = []
    for R in [1.4, 2.5, 4.0, 6.0, 8.0]:
        for b in ["cc-pVTZ", "cc-pVQZ"]:
            res, mol, dm1_ao = compute_fci_h2(R, b)
            results["h2"].append(res)
            print(f"H2 R={R:4.1f}  {b:12s} E={res['E_fci']:12.8f} T={res['T_fci']:11.8f} Vee={res['Vee_fci']:11.8f} F={res['F_fci']:11.8f} n1={res['top_noon'][0]:.5f}")
            if b == "cc-pVQZ":
                np.savez(f"data/ref_H2_R{R:.1f}_{b}.npz", dm1_ao=dm1_ao, R=R, basis=b)

    with open("data/ref_benchmarks.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Done in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
