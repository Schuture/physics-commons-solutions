#!/usr/bin/env python3
"""Seeded finite-size audit. Rebuild the low modes and resolve each bond response.

Run with --bins and --generate to repeat the quenches. For a faster replay,
--states reads the shipped coordinates and rebuilds the periodic neighbor list
and all pair derivatives. Only the ensemble boundaries and CR baseline are
taken from the original summary. See solution.md, Sections 3.3 and 5.
"""
import os
for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[env] = "1"

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy.spatial import cKDTree
import analyze2d as a

HERE = Path(__file__).resolve().parent
SETTINGS = {"0.50": (900, 300000), "0.14": (3000, 310000), "0.08": (5500, 320000)}
N = 4000
L = np.sqrt(N)
TOP = 30
BAND_HI = 0.60
SHIFT = 1.e-8
MODES = 54


def prefix(tp):
    return f"N{N}_Tp{tp}"


def generate(path, count):
    """Use the original batch schedule without the optional time propagation."""
    path.mkdir(exist_ok=True, parents=True)
    exe = (path / "glass2d").resolve()
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fopenmp",
                    "-Wall", "-Wextra", "-o", str(exe), str(HERE / "glass2d.cpp")], check=True)
    for tp, (sweeps, base) in SETTINGS.items():
        subprocess.run([str(exe), "batch", str(N), "1.0", tp, str(sweeps),
                        str(count), str(base), "1e-12", "0", str(path / prefix(tp)),
                        "1000", "0"], check=True)


def load_positions(path, count):
    """Extract only the data needed to reconstruct a square-box minimum."""
    positions = {}
    for tp in SETTINGS:
        rows = []
        for sample in range(count):
            st = a.load_state(path / f"{prefix(tp)}_s{sample:04d}.bin")
            if (st["N"] != N or abs(st["L"] - L) > 1.e-11
                    or st["eps"] != 0 or st["gam"] != 0 or not (0 <= st["frms"] < 1.e-10)):
                raise ValueError(f"Invalid input state {tp} {sample}")
            rows.append(np.stack([st[k] for k in ("x", "y", "sig")]))
        positions[prefix(tp)] = np.stack(rows)
    return positions


def state_from_positions(pos):
    """Recompute forces, energy, stresses and Hessian ingredients from positions."""
    if pos.shape != (3, N) or not np.isfinite(pos).all():
        raise ValueError("Invalid position array")
    x, y, sig = pos
    xy = np.column_stack([x, y]) % L
    pairs = cKDTree(xy, boxsize=L).query_pairs(a.XC * np.max(sig), output_type="ndarray")
    ii, jj = pairs.T
    sep = xy[jj] - xy[ii]
    sep -= L * np.rint(sep / L)
    sij = 0.5 * (sig[ii] + sig[jj]) * (1 - a.ETA * np.abs(sig[ii] - sig[jj]))
    r2 = (sep ** 2).sum(axis=1)
    q = r2 / sij ** 2
    m = q < a.XC ** 2
    i, j = ii[m], jj[m]
    rx, ry = sep[m].T
    q, r2, sij = q[m], r2[m], sij[m]
    c0, c2, c4 = -21 * a.XC**-10, 35 * a.XC**-12, -15 * a.XC**-14
    E = (q**-5 + c0 + c2*q + c4*q**2).sum()
    vp_r = (-10*q**-6 + 2*c2 + 4*c4*q) / sij**2
    vpp = (110*q**-6 + 2*c2 + 12*c4*q) / sij**2
    fx, fy = [np.bincount(i, vp_r*r, N) - np.bincount(j, vp_r*r, N) for r in (rx, ry)]
    frms = np.sqrt((fx@fx + fy@fy)/(2*N))
    sxx, syy, sxy = [vp_r @ v / N for v in (rx**2, ry**2, rx*ry)]
    b = (vpp - vp_r)/r2
    born = np.array([b @ v / N for v in (rx**4, ry**4, rx**2*ry**2, rx**2*ry**2,
                                         rx**3*ry, rx*ry**3)])
    z = np.bincount(i, minlength=N) + np.bincount(j, minlength=N)
    angles = np.exp(6j*np.arctan2(ry, rx))
    z6 = np.zeros(N, dtype=complex)
    np.add.at(z6, i, angles)
    np.add.at(z6, j, angles)
    psi6 = abs((z6 / np.maximum(z, 1)).mean())
    return dict(N=N, Nb=len(i), L=L, x=x, y=y, sig=sig, bi=i, bj=j, brx=rx, bry=ry,
                E=E, p=-0.5*(sxx+syy), sxx=sxx, syy=syy, sxy=sxy,
                frms=frms, psi6=psi6, born=born, bvp=vp_r, bvpp=vpp)


def measure(pos, tp, sample, ensemble, shift=SHIFT, n_modes=MODES, initial_rank=TOP):
    st = state_from_positions(pos)
    if not st["frms"] < 1.e-10:
        raise ValueError(f"Force check failed for {tp} {sample}: {st['frms']}")
    lo = ensemble["wT1"]
    lmin = ensemble["blam_fit"]["lmin"]
    # Include the cutoffs as rounded in the original text, too.
    boundary = min(lmin, round(lmin, 2))
    rank = initial_rank
    while True:
        res = a.analyze_state(st, n_modes=n_modes, n_bond=rank, pw_nmax=6,
                              shift=shift, bond_tol=1.e-8, export_vectors=True)
        spec = res["vectors"]["spec"]
        lam, w = res["blam"], res["omegas"]
        if lam[-1] >= boundary or boundary - lam[-1] < 1.e-7:
            rank += 10
            continue
        if w[-1] <= BAND_HI + 1.e-5:
            n_modes += 20
            continue
        break
    if res["neg_count"] or spec["trans_max_lam"] > 1.e-7:
        raise ValueError(f"Low-spectrum check failed for {tp} sample {sample}")
    H, S = res["vectors"]["H"], res["vectors"]["S"]
    U, E = spec["U_A"], spec["evecs"]   # unit columns, before any QR
    if U.shape[1] != len(lam):
        raise ValueError("Unmatched bond response")
    HU, SU = H @ U, S @ U
    om2 = np.sum(U*HU, axis=0)
    snorm2 = np.sum(SU*SU, axis=0)
    if not np.all(om2 > 0):
        raise ValueError("Nonpositive stiffness")
    # S^T S u = lambda (H + delta I) u. Check the vector equation as
    # well as its Rayleigh quotient. The field is translation-free.
    lhs = S.T @ SU
    bond_res = np.linalg.norm(lhs - (HU + shift*U)*lam, axis=0)/np.linalg.norm(lhs, axis=0)
    mode_res = np.linalg.norm(H @ E - E*spec["evals"], axis=0)
    below, inside = (w < lo), ((w >= lo) & (w <= BAND_HI))
    # Fraction of ||u||^2 and of the compliance b^T A b in each harmonic band.
    # The uncomputed complement has w > 0.60. Do not renormalize the low part.
    proj = (E.T @ U)**2
    contr = proj * (w[:, None]**2 + shift)/(om2[None, :] + shift)
    def parts(z):
        return z[below].sum(axis=0), z[inside].sum(axis=0)
    u_lo, u_mid = parts(proj)
    l_lo, l_mid = parts(contr)
    bonds = [dict(Tp=tp, sample=sample, rank=j+1, lam=lam[j],
                  omega_R=np.sqrt(om2[j]), Su2=snorm2[j], vector_res=bond_res[j],
                  u_below=u_lo[j], u_band=u_mid[j],
                  lambda_below=l_lo[j], lambda_band=l_mid[j])
             for j in range(len(lam))]
    # Use the same TOP-dimensional dipole space even when rank was increased.
    if rank == TOP:
        dip = res["w_Aproj_d"]
    else:
        Q, _ = np.linalg.qr(spec["D_A"][:, :TOP], mode="reduced")
        dip = np.clip(((Q.T @ E)**2).sum(axis=0), 0, 1)
    b2, b4 = ensemble["cr_baseline_coef"]
    k = w / ensemble["cT"]
    base = np.clip(b2*k**2 + b4*k**4, 0, .99)
    cr = np.clip((res["w_cr"] - base) / (1 - base), 0, 1)
    modes = [dict(Tp=tp, sample=sample, index=j+1, omega=w[j], w_CR_exc=cr[j],
                  w_nonPW_band=res["w_nonPW_band"][j], w_Aproj_d=dip[j])
             for j in range(len(w))]
    sweeps, seed_base = SETTINGS[tp]
    info = dict(Tp=tp, sample=sample, seed=seed_base + 7919*sample + 13, sweeps=sweeps,
                e_IS=st["E"]/N, frms=st["frms"], cT=res["cT"], cL=res["cL"],
                shift=shift, omega_last=w[-1], n_modes=len(w), zero_count=int((w <= 1.e-4).sum()),
                max_H_res=mode_res.max(), lambda30=lam[TOP-1], rank=len(lam), lambda_last=lam[-1])
    return dict(minima=[info], bond_modes=bonds, harmonic_modes=modes)


def write_rows(path, rows):
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(positions, out, cache=None, repeat=True):
    original = json.loads((HERE/"summary_results.json").read_text())["ensembles"]
    out.mkdir(exist_ok=True, parents=True)
    if cache is not None:
        cache.mkdir(exist_ok=True, parents=True)
    results = {key: [] for key in ("minima", "bond_modes", "harmonic_modes")}
    sensitivity = []
    # Only reuse a cache when code, fixed inputs, and solver options agree.
    digest = hashlib.sha256(Path(__file__).read_bytes() + Path(a.__file__).read_bytes())
    for tp in SETTINGS:
        tag = prefix(tp)
        orig = original[tag]
        for sample, pos in enumerate(positions[tag]):
            def extract(*settings):
                if cache is None:
                    return measure(pos, tp, sample, orig, *settings)
                h = digest.copy()
                h.update(pos.tobytes())
                h.update(repr((tp, sample, settings, orig["wT1"], orig["cT"],
                               orig["blam_fit"]["lmin"], orig["cr_baseline_coef"])).encode())
                file = cache / (h.hexdigest() + ".json")
                if not file.is_file():
                    result = measure(pos, tp, sample, orig, *settings)
                    file.write_text(json.dumps(result, allow_nan=False))
                return json.loads(file.read_text())
            r = extract()
            for key in results:
                results[key].extend(r[key])
            vals = r["minima"][0]
            print(f"{tag} s{sample:04d}, rank {vals['rank']}, "
                  f"lambda_30={vals['lambda30']:.5f}, last harmonic={vals['omega_last']:.4f}, "
                  f"max residual={vals['max_H_res']:.2g}", flush=True)
            if repeat and sample == 0:
                # A larger harmonic basis, more bond eigenpairs and smaller shift.
                alt = extract(1.e-10, 160, 45)
                limits = orig["blam_fit"]["lmin"]
                n1, n2 = [sum(b["lam"] >= limits for b in rec["bond_modes"])
                          for rec in [r, alt]]
                def diff(k):
                    return max(abs(x[k] - y[k]) for x,y in zip(r["bond_modes"][:n1],
                                                              alt["bond_modes"][:n1]))
                sensitivity.append(dict(Tp=tp, sample=sample, n_base=n1, n_repeat=n2,
                                        max_dlam=diff("lam"), max_domega_R=diff("omega_R"),
                                        max_du_band=diff("u_band"),
                                        max_dlambda_band=diff("lambda_band")))
    for key, rows in results.items():
        write_rows(out / f"{key}.csv", rows)
    if repeat:
        write_rows(out / "solver_check.csv", sensitivity)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--states", type=Path, help="Replay from stored coordinates and diameters")
    g.add_argument("--bins", type=Path, help="Read fixed-box .bin files instead")
    p.add_argument("--generate", action="store_true", help="Create .bin files in --bins first")
    p.add_argument("--count", type=int, help="Number of initial seeds per preparation")
    p.add_argument("--out", type=Path, required=True, help="Directory for CSV tables")
    p.add_argument("--cache", type=Path, help="Optional directory for intermediate results")
    p.add_argument("--skip-repeat", action="store_true", help="Skip the s0000 solver reruns")
    args = p.parse_args()
    if args.count is not None and args.count <= 0:
        p.error("--count must be positive")
    if args.states:
        if args.generate:
            p.error("--generate needs --bins")
        with np.load(args.states, allow_pickle=False) as stored:
            positions = {key: stored[key][:args.count] for key in stored.files}
        counts = {len(positions[prefix(tp)]) for tp in SETTINGS}
        if len(counts) != 1 or (args.count is not None and args.count not in counts):
            p.error("missing samples in --states")
    else:
        if not args.count:
            p.error("provide --count for --bins")
        if args.generate:
            generate(args.bins, args.count)
        positions = load_positions(args.bins, args.count)
        args.out.mkdir(exist_ok=True, parents=True)
        np.savez_compressed(args.out / "states.npz", **positions)
    run(positions, args.out, args.cache, repeat=not args.skip_repeat)


if __name__ == "__main__":
    main()
