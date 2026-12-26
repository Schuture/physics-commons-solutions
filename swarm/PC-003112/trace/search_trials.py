"""Replay the revision's preliminary fits without writing any archives.

These are experiments, including a known rejected iterate. For the final
fits and verification use restore_slices.py and verify_all.py instead.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import restore_slices as rs  # sets one-thread limits before importing NumPy
import cert_core as cc
import numpy as np
from scipy.linalg import pinv

schedule = json.loads((rs.ROOT / "schedule.json").read_text())


def inputs(i, v):
    sl = schedule[i]
    directions = {"Dp": rs.polyhedra.build_dp_exact, "D46": rs.polyhedra.build_d46_exact}
    dirs = np.array(directions[sl["poly"]]()[0], dtype=float)
    coords, _, radii, _ = rs.geometry.build_domain_mesh_mp(sl["r_lo"], float(sl["h_target"]))
    lo, hi, p, eta, a, b = (float(sl[key]) for key in
                            ("r_lo", "r_hi", "p_xi", "eta_p", "axy", "bz"))
    delta = 8e-5 if hi < 0.12 else 2e-4
    x, y = map(float, coords[v])
    raw, a0 = cc.make_M_raw(x, y, float(radii[v]), "geom", hi, r_min=lo)
    with np.load(rs.archive(rs.SEEDS[i]), allow_pickle=False) as data:
        signs = np.where(np.unpackbits(data[f"S_{v}"], axis=1)[:, :len(dirs)], 1., -1.)
        w = np.vstack([data[f"{key}_{v}"] for key in ("sig", "R0", "R1")])
        old = data[f"U_{v}"]
    return raw, a0, p, eta, dirs, a, b, delta, signs, w, old


def conic():
    """The ten initial SDP fits, in descending order as in initial-fit.txt."""
    import generate_certs as gen  # optional Clarabel dependency
    assert schedule == gen.build_schedule()
    gen._init_worker()
    last = None
    for v in range(22, 12, -1):
        raw, a0, p, eta, dirs, a, b, delta, signs, _, _ = inputs(2, v)
        for warm, rounds, extra in [(signs, 18, 30), (last, 28, 35), (None, 32, 40)]:
            ok, _, diag, new = gen.solve_vertex_qp(
                raw, a0, p, eta, dirs, a, b, warm_S=warm, delta_abs=delta, delta_1=2e-6,
                max_rounds=rounds, add_per_round=extra, seed=2000+v)
            if ok:
                last = new
                break
        else:
            raise RuntimeError(f"slice 2, vertex {v}: {diag}")
        print(f"02:{v:02} K={diag['K']} E_slack={diag['margin_E']:.5e} "
              f"M_slack={diag['margin_M']:.5e}", flush=True)


def projection(i, v, mode):
    raw, a0, p, eta, dirs, a, b, delta, signs, w, old = inputs(i, v)
    u = cc.align_unitary(raw)
    u8 = np.kron(u, cc.I4)
    aligned = u8.conj().T @ (raw / np.trace(raw).real) @ u8
    t = np.array([cc.pack_hs(h) for h in cc.pauli_comps(aligned)])
    c = (1-eta)*p
    t[0, :4] -= (delta+2e-6)/4
    t[3, :4] -= c*delta/4

    def chi(r0, r1):
        return np.array([t[1]/(eta*a), t[2]/(eta*a),
                         (t[3]-c*t[0]+(c-1)*r0+(c+1)*r1)/(eta*b)])

    def check(rows):
        r0, r1 = rows[-2:]
        return cc.verify_vertex_cert(raw, a0, u, p, eta, dirs, a, b, signs,
                                     rows[:-2], r0, r1, chi(r0, r1), delta, 2e-6)

    target = np.vstack([t[0], dirs @ chi(0, 0)])
    if mode == "fixed":
        # Fixed signs from the seed. The original trial counts iterates from 0.
        ov = np.array([np.vdot(old[:, j], u[:, j]) for j in range(2)])
        print(i, v, rs.SEEDS[i], len(signs), np.linalg.norm(old*(ov/abs(ov))-u))
        q = np.vstack([np.ones(len(signs)+2), np.column_stack(
            [signs.T, dirs[:, 2]*(1-c)/(b*eta), -dirs[:, 2]*(1+c)/(b*eta)])])
        scale = (w[:, :4].sum(axis=1)**.5)[:, None]
        x, q = w/scale, q*scale.T
        inv = pinv(q)
        for it in range(500):
            y = x + inv @ (target - q @ x)
            if it < 4 or it % 20 == 0:
                ev = np.linalg.eigvalsh(cc.unpack_hs_batch(y*scale)).min()
                if it < 4 or it % 100 == 0:
                    print("n", it, "lmin", ev, "distB", np.linalg.norm(target[0]-q[0]@y),
                          "distE", np.linalg.norm(target[1:]-q[1:]@y, axis=1).sum())
                if ev > 0:
                    print("success", it, check(y*scale))
                    return
            floor = 1e-7 if i == 45 else 5e-8
            z = rs.project_cone(2*y-x, floor/scale[:, 0])
            x += 1.6*(z-y)
        print("Fixed signs reached the trial limit")
        return

    short = mode == "prune"
    if short:
        # This deliberately recovers the experiment that pruned columns
        # without preserving a basis. Its moment test rejected the fit.
        d = np.arange(160)+.5
        az = np.pi*(1+5**.5)*d
        co = 1-2*d/len(d)
        si = np.sqrt(1-co**2)
        extra = np.column_stack([si*np.cos(az), si*np.sin(az), co])
        signs = np.unique(np.where(np.vstack([dirs, -dirs, extra])@dirs.T >= 0,
                                   1., -1.), axis=0)
        w = np.zeros((len(signs)+2, 16))
        w[:, :4] = .25/len(w)
    rng = np.random.default_rng(i*1000+v)
    dz = dirs[:, 2]/(eta*b)
    total = 0
    for rnd in range(36 if short else 16):
        q = np.vstack([np.ones(len(signs)+2),
                       np.column_stack([signs.T, (1-c)*dz, -(1+c)*dz])])
        scale = np.sqrt(np.maximum(w[:, :4].sum(axis=1), 2e-4 if short else 1e-5))[:, None]
        x, q = w/scale, q*scale.T
        inv = pinv(q)
        iters = (60 if rnd < 26 else 500) if short else (200 if rnd < 14 else 900)
        for it in range(1, iters+1):
            total += 1
            y = x + inv @ (target-q@x)
            if it % 20 == 0:
                rows = y*scale
                ev = np.linalg.eigvalsh(cc.unpack_hs_batch(rows)).min()
                if ev > 5e-8:
                    try:
                        diag = check(rows)
                    except AssertionError as err:
                        if not short or "flip bound failed" not in str(err):
                            raise
                        print("Rejected by moment test", err)
                        return
                    print(f"{i:02}:{v:02} steps={total} K={diag['K']} "
                          f"E_slack={diag['margin_E']:.5e} M_slack={diag['margin_M']:.5e}")
                    return
            z = rs.project_cone(2*y-x, 1e-7/scale[:, 0])
            x += 1.6*(z-y)
        dual = inv.T @ (y-x)
        new = rs.strategies(dual, signs, rng)
        w = z*scale
        print(rnd, len(new), len(signs), "minev", ev, "dual", np.linalg.norm(dual),
              "step", np.linalg.norm(z-y), flush=True)
        if new:
            keep = np.argsort(-w[:-2, :4].sum(axis=1))[:(400 if short else 600)-len(new)]
            extras = np.zeros((len(new), 16))
            extras[:, :4] = 2.5e-4
            w = np.vstack([w[keep], extras, w[-2:]])
            signs = np.vstack([signs[keep], new])
    print("Search exhausted its iteration limit")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", choices=["fixed", "columns", "prune", "conic"])
    trial = parser.parse_args().trial
    if trial == "conic":
        conic()
    else:
        cases = {"fixed": [(2, 22), (2, 15), (2, 0), (45, 0)],
                 "columns": [(45, 0), (53, 0)], "prune": [(45, 0)]}
        for i, v in cases[trial]:
            print(f"Trial {trial} slice {i:02d} vertex {v}")
            projection(i, v, trial)
