"""Rebuild the ten missing archives from the 51 posted ones, on one core.

Use --fresh DIR to create a new runnable copy starting with 51 archives.
Without arguments, existing archives are skipped. This is a search routine.
Its iterates, stopping conditions and source vertices have no authority in
the verification, which tests the saved data against the target slice.
"""
import argparse
import json
import shutil
import os
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.linalg import pinv, qr

import cert_core as cc
import geometry
import polyhedra

ROOT = Path(__file__).resolve().parent / "certs"
# No output of this script is needed as an input.
SEEDS = {2: 1, 5: 4, 13: 12, 14: 15, 21: 20, 26: 27, 28: 27,
         45: 40, 53: 52, 54: 55}
UPPER = np.triu_indices(4, 1)


def archive(idx):
    return ROOT / f"slice_{idx:02d}.npz"


def pack_batch(matrices):
    off = matrices[:, UPPER[0], UPPER[1]] * np.sqrt(2.)
    return np.hstack([matrices.diagonal(axis1=1, axis2=2).real, off.real, off.imag])


def project_cone(x, floor):
    """Rowwise Frobenius projections onto H >= floor I in HS coordinates."""
    ev, u = np.linalg.eigh(cc.unpack_hs_batch(x))
    use = ev[:, 0] < floor
    v = u[use]
    change = np.maximum(floor[use, None] - ev[use], 0)
    out = x.copy()
    out[use] += pack_batch((v * change[:, None, :]) @ v.conj().transpose(0, 2, 1))
    return out


def strategies(dual, signs, rng):
    """Find new columns by alternating over signs and complex unit vectors."""
    w = rng.standard_normal((128, 4)) + 1j * rng.standard_normal((128, 4))
    for _ in range(9):
        ww = pack_batch(w[:, :, None] * w.conj()[:, None, :])
        candidates = np.where(ww @ dual[1:].T >= 0, 1., -1.)
        vals, vecs = np.linalg.eigh(cc.unpack_hs_batch(dual[0] + candidates @ dual[1:]))
        w = vecs[:, :, -1]
    seen = {s.tobytes() for s in signs}
    added = []
    for i in np.argsort(-vals[:, -1]):
        s = candidates[i]
        if s.tobytes() not in seen:
            added.append(s)
            seen.add(s.tobytes())
        if len(added) == 40:
            break
    return added


def fit(raw, a0, p, eta, a, b, dirs, delta, signs, initial, rng, fast=False):
    u = cc.align_unitary(raw)
    u8 = np.kron(u, cc.I4)
    aligned = u8.conj().T @ (raw / np.trace(raw).real) @ u8
    t = np.array([cc.pack_hs(h) for h in cc.pauli_comps(aligned)])
    c = (1 - eta) * p
    d1 = 2e-6
    t[0, :4] -= (delta + d1) / 4
    t[3, :4] -= c * delta / 4

    # Eliminate chi_B, chi_x, chi_y, chi_z using the four target blocks.
    def chi(r0, r1):
        return np.array([t[1] / (eta*a), t[2] / (eta*a),
                         (t[3] - c*t[0] + (c-1)*r0 + (c+1)*r1) / (eta*b)])

    # Q X = T encodes sum(sigma) + R0 + R1 = t_B and zero moment errors.
    target = np.vstack([t[0], dirs @ chi(0, 0)])
    dz = dirs[:, 2] / (eta*b)
    x0 = initial
    total = 0
    for rnd in range(36):
        q = np.vstack([np.ones(len(signs) + 2),
                       np.column_stack([signs.T, (1-c)*dz, -(1+c)*dz])])
        scale = np.sqrt(np.maximum(x0[:, :4].sum(axis=1), 2e-4 if fast else 1e-5))[:, None]
        q = q * scale.T
        qinv = pinv(q)
        miss = target - q @ (qinv @ target)
        x = x0 / scale
        # Relaxed Douglas-Rachford iteration in row-scaled HS coordinates.
        if fast:
            iterations = 60 if rnd < 24 else 500
        else:
            iterations = 240 if rnd < 10 else 1200
        for it in range(1, iterations + 1):
            total += 1
            y = x + qinv @ (target - q @ x)
            if it % 20 == 0:
                rows = y * scale
                if np.linalg.norm(miss) < 1e-10 and np.linalg.eigvalsh(cc.unpack_hs_batch(rows)).min() > 5e-8:
                    sigma = rows[:-2]
                    r0, r1 = rows[-2:]
                    components = chi(r0, r1)
                    diag = cc.verify_vertex_cert(
                        raw, a0, u, p, eta, dirs, a, b, signs, sigma, r0, r1,
                        components, delta, d1)
                    bits = np.packbits((signs > 0).astype(np.uint8), axis=1)
                    return (u, bits, sigma, r0, r1, components, np.array([delta, d1])), diag, total
            z = project_cone(2*y - x, 1e-7 / scale[:, 0])
            x += 1.6 * (z - y)
        # The normal to the affine space guides column generation. A poor
        # search direction can slow the fit but cannot validate a bad result.
        dual = qinv.T @ (y - x)
        if np.linalg.norm(miss) > 1e-10:
            dual = miss
        new = strategies(dual, signs, rng)
        x0 = z * scale
        if new:
            score = x0[:-2, :4].sum(axis=1)
            if fast:
                # Preserve columns spanning the sign constraints.
                basis = qr(q[:, :-2] * score[None, :], pivoting=True, mode='economic')[2]
                score[basis[:len(q)]] = np.inf
            keep = np.argsort(-score)[:(500 if fast else 360)-len(new)]
            extras = np.zeros((len(new), 16))
            extras[:, :4] = 2.5e-4
            x0 = np.vstack([x0[keep], extras, x0[-2:]])
            signs = np.vstack([signs[keep], new])
    raise RuntimeError("Search exhausted its iteration limit")


def restore(sl, dirs, out):
    idx = sl["idx"]
    path = out / archive(idx).name
    if path.exists():
        print(f"Skipping existing {path.name}")
        return
    assert sl["kind"] == "geom"
    coords, tris, radii, outer = geometry.build_domain_mesh_mp(
        sl["r_lo"], float(sl["h_target"]), dps=40)
    geometry.verify_domain_mesh_exact(sl["r_lo"], coords, tris, radii, outer, dps=40)
    v_count = len(coords)
    m = len(dirs)
    lo, hi, p, eta, a, b = (float(sl[key]) for key in
                            ("r_lo", "r_hi", "p_xi", "eta_p", "axy", "bz"))
    delta = 8e-5 if hi < 0.12 else 2e-4
    source = SEEDS[idx]
    pack = dict(V=np.int32(v_count), m=np.int32(m))
    print(f"Solving {path.name} [{sl['r_lo']}, {sl['r_hi']}] V={v_count} seed={source}", flush=True)
    with np.load(archive(source), allow_pickle=False) as seed:
        assert int(seed["V"]) >= v_count and int(seed["m"]) == m
        for v, (x, y) in enumerate(coords):
            bits = np.unpackbits(seed[f"S_{v}"], axis=1)[:, :m]
            signs = np.where(bits, 1., -1.)
            initial = np.vstack([seed[f"{key}_{v}"] for key in ("sig", "R0", "R1")])
            if idx in (45, 53) and v > 0:
                signs = np.where(np.unpackbits(vals[1], axis=1)[:, :m], 1., -1.)
                initial = np.vstack([vals[2], vals[3], vals[4]])
            raw, a0 = cc.make_M_raw(float(x), float(y), float(radii[v]), "geom", hi, r_min=lo)
            vals, diag, total = fit(raw, a0, p, eta, a, b, dirs, delta, signs,
                                    initial, np.random.default_rng(idx*1000 + v), fast=idx in (45, 53))
            for name, val in zip(("U", "S", "sig", "R0", "R1", "chi", "d"), vals):
                pack[f"{name}_{v}"] = val
            print(f"  {idx:02}:{v:02} steps={total} K={diag['K']} E_slack={diag['margin_E']:.5e} "
                  f"M_slack={diag['margin_M']:.5e}", flush=True)
    tmp = path.with_suffix(".part.npz")
    np.savez_compressed(tmp, **pack)
    os.replace(tmp, path)
    print(f"[OK] {path.name} {v_count} vertices", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fresh", type=Path, metavar="DIR",
                        help="create DIR with the verification code and only the 51 input archives")
    args = parser.parse_args()
    schedule = json.loads((ROOT / "schedule.json").read_text())
    out = ROOT
    if args.fresh:
        args.fresh.mkdir()  # fail rather than modify any existing directory
        out = args.fresh / "certs"
        out.mkdir()
        for script in ROOT.parent.glob("*.py"):
            shutil.copyfile(script, args.fresh / script.name)
        shutil.copyfile(ROOT / "schedule.json", out / "schedule.json")
        for sl in schedule:
            i = sl["idx"]
            if i not in SEEDS:
                shutil.copyfile(archive(i), out / archive(i).name)
        assert len(list(out.glob("slice_*.npz"))) == 51
        print("Fresh reproduction starts with 51 archives", flush=True)
    axes = {"Dp": np.array(polyhedra.build_dp_exact()[0], dtype=float),
            "D46": np.array(polyhedra.build_d46_exact()[0], dtype=float)}
    for idx in SEEDS:
        assert schedule[idx]["idx"] == idx
        restore(schedule[idx], axes[schedule[idx]["poly"]], out)


if __name__ == "__main__":
    main()
