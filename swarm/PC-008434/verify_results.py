#!/usr/bin/env python3
"""Read-only numerical cross-checks for PC-008434. Run inside this folder.

This program deliberately does not import the calculation scripts. It checks
the review examples by different discretizations and the stored finite-pulse
coefficients by batch propagation. The proofs are in solution.md.
"""
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np


def read(name):
    return json.loads(Path(name).read_text())


def pauli(x, y, z):
    """Return x*sigma_x + y*sigma_y + z*sigma_z with batch axes first."""
    x, y, z = np.broadcast_arrays(x, y, z)
    return np.stack([z, x-1j*y, x+1j*y, -z], axis=-1).reshape(z.shape+(2, 2))


def adjoint(a):
    return a.conj().swapaxes(-1, -2)


def verify_weyl(results):
    # The dark example. Check the support inequalities with rational inputs.
    dark = results["weyl_dark_shell"]
    a, s, w = (F(str(dark[key])) for key in ("a", "b", "omega"))
    assert w == F(1, 4) and a > 0 and s > 0
    assert 4*(s*s+2*a*a) < F(1, 5)**2 < w*w
    critical = {F(n, 5) for n in (-1, 1, 3, 5)}
    for q in (-w/2, w/2):
        assert abs(5*q) < 1 and q not in critical and abs(q) > s
    assert dark["max_gap"] == 2 and dark["shell_samples"] > 0
    assert max(dark["max_shell_interband_v_squared_by_axis"]) < 1e-18
    assert dark["inside_bump_control"]["interband_vx_squared"] > 0
    # Bound the active shell integral from below with pi < 22/7.
    radius = w/2
    strip_bound = radius**2 * (1-((1+radius)/2)**2) / (4*F(22, 7)*w)
    assert strip_bound > F(339, 100000)
    np.testing.assert_allclose(dark["node_det_finite_difference"],
                               [-float(a*a/5), float(a*a/5)], rtol=1e-8)

    # The optically active example. Change the polar axis to x, use staggered
    # azimuths, explicitly include both preimages and diagonalize the matrices.
    omega = float(w)
    r = omega/2
    ux, weights = np.polynomial.legendre.leggauss(20)
    ux = ux[:, None]
    phi = (np.arange(41)+0.5)*2*np.pi/41
    uy = np.sqrt(1-ux*ux)*np.cos(phi)
    uz = np.sqrt(1-ux*ux)*np.sin(phi)
    x, y = np.arcsin(r*ux), np.arcsin(r*uy)
    z0 = np.arccos(2-np.cos(x)-np.cos(y)-r*uz)
    total = 0.
    for z in (-z0, z0):
        H = pauli(np.sin(x), np.sin(y), 2-np.cos(x)-np.cos(y)-np.cos(z))
        E, U = np.linalg.eigh(H)
        np.testing.assert_allclose(E[..., 1]-E[..., 0], omega, rtol=0, atol=1e-14)
        Vx = pauli(np.cos(x), 0., np.sin(x))
        v2 = abs((adjoint(U) @ Vx @ U)[..., 0, 1])**2
        jac = np.abs(np.cos(x)*np.cos(y)*np.sin(z))
        total += np.sum(weights[:, None]*v2/jac)*2*np.pi/len(phi)
    active = (np.pi/omega)*r*r*total/(2*(2*np.pi)**3)
    reference = results["weyl_bright_shell_xx_by_polar_order"]["32"]
    np.testing.assert_allclose(active, reference, rtol=0, atol=1e-13)
    assert active > results["weyl_bright_shell_xx_analytic_lower_bound"] > 0
    print(f"Weyl checks passed. Dark support excluded at {omega}. "
          f"Active lattice sigma_xx = {active:.12g}.")


def verify_pairing(rows):
    # Shift the k mesh by half a cell. Use the vector potential dependence
    # directly for charge vertices and determinant plaquettes for topology.
    nk = 64
    q = ((np.arange(nk)+0.5)/nk-0.5)*2*np.pi
    x, y = np.meshgrid(q, q, indexing='ij')

    def normal(x, y):
        return pauli(np.sin(x), np.sin(y), 1-np.cos(x)-np.cos(y))

    def hamiltonian(p, ax=0., ay=0.):
        matrix = np.zeros((nk, nk, 4, 4), dtype=complex)
        matrix[..., :2, :2] = normal(x+ax, y+ay)
        matrix[..., 2:, 2:] = -normal(-x+ax, -y+ay).conj()
        matrix[..., :2, 2:] = np.array([[0., p], [-p, 0.]])
        matrix[..., 2:, :2] = np.array([[0., -p], [p, 0.]])
        return matrix

    step = 0.1
    # Every A-dependent term is a first harmonic, so this difference
    # quotient using 2 sin(step) is exact in real arithmetic.
    vx = (hamiltonian(0., step, 0.)-hamiltonian(0., -step, 0.))/(2*np.sin(step))
    vy = (hamiltonian(0., 0., step)-hamiltonian(0., 0., -step))/(2*np.sin(step))
    swap = [2, 3, 0, 1]
    tested = set()
    for row in rows:
        if row["nk"] != nk:
            continue
        p, omega = row["pairing"], row["omega"]
        # Check the analytic continuum bound independently with rational
        # arithmetic, rounding pi upwards to 22/7.
        mass_shift, w = abs(F(str(p))), F(str(omega))
        assert w == F(1, 50) and 2*(1-mass_shift) > w
        d = 4-w**2
        bound = F(22, 7)*(w**2/d + 4*mass_shift/((1-mass_shift)*d)
                          + 16*mass_shift**2/d**2)
        assert row["abs_error_from_minus_one_upper_bound"] < float(bound)
        assert bound < F(174, 1000)
        H = hamiltonian(p)
        np.testing.assert_allclose(H[..., swap, :][..., :, swap].conj(),
                                   -H[::-1, ::-1], atol=1e-14, rtol=0)
        E, U = np.linalg.eigh(H)
        occ = U[..., :2]
        links = []
        for axis in (0, 1):
            overlap = adjoint(occ) @ np.roll(occ, -1, axis=axis)
            link = np.linalg.det(overlap)
            assert np.min(abs(link)) > 0
            links.append(link/abs(link))
        u, v = links
        loop = u*np.roll(v, -1, axis=0)/(v*np.roll(u, -1, axis=1))
        chern = np.angle(loop).sum()/(2*np.pi)
        # Plaquettes have the opposite sign to the Section 7 convention.
        np.testing.assert_allclose(chern, -row["C_BdG_Kubo_convention"], atol=1e-10, rtol=0)
        assert round(chern) == 2
        xvertex, yvertex = adjoint(U) @ vx @ U, adjoint(U) @ vy @ U
        sig = 0.
        for m in (0, 1):
            for n in (2, 3):
                D = E[..., n]-E[..., m]
                assert np.min(D) >= 2*(1-abs(p))-1e-12 > omega
                prod = xvertex[..., m, n]*yvertex[..., n, m]
                sig += -2*np.pi*np.mean(prod.imag/(D**2-omega**2))
        np.testing.assert_allclose(sig, row["Re_sigma_xy_e2_over_h"], atol=1e-11, rtol=0)
        np.testing.assert_allclose(sig, row["sector_trace_sigma"], atol=1e-11, rtol=0)
        assert round(sig) == -1 and row["abs_error_from_minus_one_upper_bound"] < 0.5
        tested.add(p)
        print(f"QWZ at pairing {p:g}. |C_BdG| = {abs(chern):g}, "
              f"sigma_xy = {sig:.12g}, rounded = {round(sig)}.")
    assert tested == {0., 0.05}


def dimer_records(drives, sites, hoppings, nh):
    """Propagate Bloch vectors by Rodrigues rotation, in place of spinors."""
    delta, mass = sites[:, :2], sites[:, 2]
    energy = np.sqrt(hoppings**2 + mass**2)
    records = []
    for spec in drives:
        nt, nc = spec["nt"], spec["nc"]
        t = np.arange(nt)*spec["dt"]
        w = spec["omega"]
        env = np.sin(w*t/(2*nc))**2
        drive = np.stack([spec["Ax0"]*env*np.sin(w*t),
                          spec["Ay0"]*env*np.sin(w*t + spec["phi_y"])], axis=-1)
        phase = drive @ delta.T
        angle = 2*spec["dt"]*energy
        c, s = np.cos(angle), np.sin(angle)
        x, y, z = -hoppings/energy, np.zeros_like(energy), -mass/energy
        j = np.empty((nt, len(hoppings), 2))
        for i, a in enumerate(phase):
            j[i] = (-hoppings*(np.sin(a)*x + np.cos(a)*y)) @ delta
            if i+1 == nt:
                break
            mid = 0.5*(a + phase[i+1])
            nx, ny, nz = hoppings*np.cos(mid)/energy, -hoppings*np.sin(mid)/energy, mass/energy
            comp = (nx*x+ny*y+nz*z)*(1-c)
            x, y, z = (c*x+s*(ny*z-nz*y)+nx*comp, c*y+s*(nz*x-nx*z)+ny*comp,
                       c*z+s*(nx*y-ny*x)+nz*comp)
        for n in range(1, nh+1):
            coeff = np.exp(2j*np.pi*nc*n*np.arange(nt)/nt) @ j.reshape(nt, -1)/nt
            coeff = coeff.reshape(-1, 2)
            records.extend([coeff[:, 0].real, coeff[:, 0].imag,
                            coeff[:, 1].real, coeff[:, 1].imag])
    return np.column_stack(records)


def verify_dimers(data):
    sites = np.asarray(data["dimers_dx_dy_Delta"])
    assert np.all(np.linalg.norm(sites[:, :2], axis=1) < 0.5)
    assert np.all(sites[:, 2] > 1.)
    matches = data["exact_matches"]
    hops, targets, counts = [], [], []
    seeds = {key: np.asarray(vec) for key, vec in data["seed_records"].items()}
    seeds["T"] = np.zeros(data["N_observables"])
    seed_order = {
        "T_vs_Chern1_QWZ": ("QWZ", "T"), "T_vs_Z2_QWZ": ("Z2", "T"),
        "T_vs_Weyl3D": ("Weyl", "T"), "T_vs_Kitaev1D_TSC": ("Kitaev", "T"),
        "Chern1_vs_Weyl3D": ("QWZ", "Weyl"),
        "Chern1_vs_Kitaev1D_TSC": ("QWZ", "Kitaev"),
        "Weyl3D_vs_Kitaev1D_TSC": ("Weyl", "Kitaev"),
    }
    assert matches.keys() == seed_order.keys()
    for name, record in matches.items():
        first, second = seed_order[name]
        target = seeds[first] - seeds[second]
        np.testing.assert_allclose(target, record["target_y"], atol=1e-14, rtol=0)
        M = record["M"]
        assert M > 0 and M % record["spin_copies_per_block"] == 0
        for key in ("c1", "c2"):
            values = np.asarray(record[key])
            assert np.min(values) > 0
            hops.append(np.sqrt(values/M))
        counts.append(M)
        targets.append(target)
    y = dimer_records(data["drives"], sites, np.array(hops), data["n_harm"])
    err = (y[1::2] - y[::2])*np.asarray(counts)[:, None] - targets
    rel = np.linalg.norm(err, axis=1)/np.linalg.norm(targets, axis=1)
    # Different propagation and summation orders matter after multiplying
    # small differences by ~10^11. Test the numerical scale of agreement.
    assert np.max(rel) < 1e-5, rel
    print(f"Replayed {len(matches)} dimer fits against stored seed records. "
          f"Largest relative residual = {np.max(rel):.3g}.")


def verify_other_tables():
    fold = read("cinfty_folding_data.json")
    assert abs(fold["Chern_H1"]-1.) < 1e-10 and abs(fold["Chern_H2"]) < 1e-10
    assert min(fold["gap_H1"], fold["gap_H2"]) > 2.-1e-12
    symmetry = fold["symmetries"]
    assert symmetry["TRIM_parities_TI"] == [1, -1, -1, -1]
    assert symmetry["Fu_Kane_nu_TI"] == 1
    assert max(symmetry["symmetry_max_errs"].values()) < 1e-10
    assert min(symmetry["min_gap_homotopy_leg1_T"],
               symmetry["min_gap_homotopy_leg2_T"]) > 2.-1e-12
    assert fold["ssh_1d"]["bulk_rel_diff"] < 1e-10
    for entry in fold["propagation_blocks"].values():
        assert entry["max_H_error"] < 1e-12 and entry["max_v_fd_error"] < 1e-6
    for name, entry in fold["drives"].items():
        if name.endswith("_x"):
            assert entry["rel_diff_vec"] < 1e-8
        else:
            assert entry["rel_diff_vec"] > 1
    case = read("twoband_exact_match_data.json")["case2_ellip"]
    study = read("twoband_refinement_data.json")
    rows = {(r["nk"], r["nt"]): r for r in study["stored_parameter_checks"]}
    np.testing.assert_allclose(rows[128, 320]["left"]["relative_l2"], case["rel_diff_nk128"],
                               atol=1e-13, rtol=0)
    for rule in ("left", "trapezoid"):
        assert 0.006 < rows[128, 5120][rule]["relative_l2"] < 0.007
        np.testing.assert_allclose(rows[128, 5120][rule]["relative_l2"],
                                   rows[160, 5120][rule]["relative_l2"], atol=1e-10, rtol=0)
    assert study["refit"]["fit"]["left"]["relative_l2"] < 1e-8
    wire = read("tsc_converged_N40.json")
    for row in wire["runs"].values():
        sub, above = row["P_sub_0.50_0.90gap"], row["P_above_1.05_2.50gap"]
        np.testing.assert_allclose(np.log10(sub/above), row["log10_sub_to_above"], atol=1e-12)
        np.testing.assert_allclose(np.log(sub)/np.log(above), row["C_baldelli_eq4_band"], atol=1e-12)
    sampling = read("wire_sampling_data.json")
    compared = sampling["runs"]
    assert len(compared) == 17
    original = wire["runs"]
    replay_errors, step_changes = [], []
    for name, row in compared.items():
        assert row["points"] % row["stride"] == 0
        assert np.pi/(row["stride"]*row["dt"]) > 2.5*wire["params"]["gap"]
        for key, val in row["original_stride"].items():
            np.testing.assert_allclose(val, wire["runs"][name][key], rtol=1e-7, atol=1e-13)
        key = "log10_sub_to_above"
        full = row["every_step"]
        replay_errors.append(abs(row["original_stride"][key]-original[name][key]))
        if name.endswith("_dt0.125"):
            other = name.replace("_dt0.125", "_dt0.25")
            step_changes.append(abs(original[name][key]-original[other][key]))
        ratio = full["P_sub_0.50_0.90gap"]/full["P_above_1.05_2.50gap"]
        np.testing.assert_allclose(np.log10(ratio), full[key], rtol=0., atol=1e-12)
        np.testing.assert_allclose(abs(row["original_stride"][key]-full[key]),
                                   row["abs_change_R"], rtol=0., atol=1e-12)
    assert sampling["max_abs_change_R"] == max(r["abs_change_R"] for r in compared.values())
    assert len(step_changes) == 6
    print(f"N=40 maximum differences in log contrast. Replay {max(replay_errors):.3g}, "
          f"sampling {sampling['max_abs_change_R']:.6g}, propagation step {max(step_changes):.6g}.")
    print("Folding controls, time-refinement records and wire contrast arithmetic passed.")


def main():
    linear = read("positive_theorems_data.json")
    verify_weyl(linear["theorem_B_and_narrow_weyl"])
    verify_pairing(linear["weakly_paired_QWZ"])
    verify_dimers(read("theorem1_data.json"))
    verify_other_tables()


if __name__ == "__main__":
    main()
