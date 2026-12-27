#!/usr/bin/env python3
"""Recheck Section 6 at N=40, keeping the same integration steps and FFT span.

A site-ordered banded solve is used to replay the Crank-Nicolson runs.
Compare the stored sampling rate with recording every integration step.
The two transforms have the same frequency bins in the reported windows.
"""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, solve_banded
from scipy.sparse import csr_matrix

from tsc_mzm_vs_abs import build_bdg, build_current_op, compute_hhg_metrics


def model(name, params):
    n = params["N"]
    delta = np.full(n, .75)
    potential = np.zeros(n)
    field = 2.4 if name.startswith("TSC") else .6
    if "ABS" in name:
        potential[:6] = potential[-6:] = params["vn_edge"]
        delta[:6] = delta[-6:] = 0.
    if "Vedge0.5" in name:
        potential[:3] += .5
        potential[-3:] += .5
    profile = np.ones(n-1)
    if "_edge_" in name or "_bulk_" in name:
        center = 0. if "_edge_" in name else (n-1)/2
        profile = np.exp(-.5*((np.arange(n-1)+.5-center)/5.)**2)
        profile *= np.sqrt(n-1)/np.linalg.norm(profile)
    return dict(N=n, t=1., mu=-2., alpha=.75, B=field, Delta=delta,
                V_site=potential), profile


def replay(name, params, nominal_dt):
    args, profile = model(name, params)
    n = params["N"]
    omega, nc, a0, bias = (params[k] for k in ("omega", "nc", "A0", "eps_c"))
    duration = 2*np.pi*nc/omega
    steps = round(duration/nominal_dt)
    dt = duration/steps
    stride = round(1./nominal_dt)
    count = (steps//stride)*stride

    def drive(time):
        return a0*np.sin(omega*time)*np.sin(omega*time/(2*nc))**2 - bias*time

    h0 = build_bdg(**args, A=0.)
    energy, u = eigh(h0)
    # Group the four Nambu components at each site.
    perm = np.arange(4*n).reshape(4, n).T.ravel()
    occ = np.asfortranarray(u[perm, :2*n])
    h = h0[np.ix_(perm, perm)]
    row, col = np.nonzero(h)
    value = h[row, col]
    # Peierls phase changes sign between electron and hole hopping terms.
    charge = np.where(row % 4 < 2, 1, -1)
    dist = row//4 - col//4
    bond = np.minimum(row//4, col//4)
    slope = 1j * charge * dist * np.r_[profile, 0.][bond]
    # Check site ordering, phase and derivative against both dense operators.
    probe = .37
    data = value*np.exp(slope*probe)
    H = csr_matrix((data, (row, col)), shape=h.shape)
    J = csr_matrix((-slope*data, (row, col)), shape=h.shape)
    href = build_bdg(**args, A=probe*profile)
    jref = build_current_op(n, t=args["t"], alpha=args["alpha"], A=probe*profile,
                            weight=profile)
    np.testing.assert_allclose(H.toarray(), href[np.ix_(perm, perm)], rtol=0, atol=1e-13)
    np.testing.assert_allclose(J.toarray(), jref[np.ix_(perm, perm)], rtol=0, atol=1e-13)
    assert H.has_sorted_indices and J.has_sorted_indices and J.nnz == len(value)

    width = int(np.max(abs(row-col)))
    lhs = np.zeros((2*width+1, 4*n), complex, order="F")
    ts = np.arange(count)*dt
    signal = np.empty(count)
    for i, time in enumerate(ts):
        J.data[:] = -slope * value * np.exp(slope*drive(time))
        signal[i] = np.vdot(occ, J @ occ).real/(2*n)
        lhs[width] = 0.
        lhs[width+row-col, col] = (.5j*dt)*value*np.exp(slope*drive(time+.5*dt))
        lhs[width] += 1.
        # (I+X)^(-1)(I-X) = 2(I+X)^(-1) - I.
        mid = solve_banded((width, width), lhs, occ, check_finite=False)
        occ = 2*mid - occ

    def metrics(s):
        m = compute_hhg_metrics(ts[::s], signal[::s], omega, params["gap"], nc, a0, bias)
        return {k: m[k] for k in ("P_sub_0.50_0.90gap", "P_above_1.05_2.50gap",
                                  "log10_sub_to_above", "C_baldelli_eq4_band")}

    return dict(dt=dt, points=count, stride=stride, E0=float(energy[2*n]),
                E1=float(energy[2*n+1]), original_stride=metrics(stride),
                every_step=metrics(1))


def main():
    filename = "tsc_converged_N40.json"
    data = json.loads(Path(filename).read_text())
    rows = {}
    for name, entry in data["runs"].items():
        if entry["dt"] == .5 or "_Vedge0.5_dt" in name:
            continue  # Section 6 table only.
        row = replay(name, data["params"], entry["dt"])
        rows[name] = row
        for key in ("E0", "E1"):
            np.testing.assert_allclose(row[key], entry[key], rtol=0., atol=1e-11)
        for key, val in row["original_stride"].items():
            np.testing.assert_allclose(val, entry[key], rtol=1e-7, atol=1e-13)
        key = "log10_sub_to_above"
        row["abs_change_R"] = abs(row["original_stride"][key]-row["every_step"][key])
        print(name, row["original_stride"][key], row["every_step"][key], flush=True)
    assert len(rows) == 17
    result = dict(source=filename, runs=rows,
                  max_abs_change_R=max(r["abs_change_R"] for r in rows.values()))
    Path("wire_sampling_data.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print("Maximum change in R", result["max_abs_change_R"])


if __name__ == "__main__":
    main()
