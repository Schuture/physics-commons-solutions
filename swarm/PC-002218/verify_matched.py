#!/usr/bin/env python3
"""Recompute matched first passages and independently classify their snapshots.

For the matched size control only. Python uses periodic k-d trees and SciPy
spherical harmonics, independent of the simulation's Verlet lists, Cartesian
recursion and union-find structure. All boxes are cubic.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy import special
from scipy.spatial import cKDTree

from reanalysis import ROOT, average, numeric, write_table

DT, CAP = 0.005, 8000
R_NEIGHBOR = 1.4


def periodic_pairs(x, L):
    # Use the same strict cutoff as the particle code, also for exact ties.
    p = cKDTree(np.mod(x, L), boxsize=L).query_pairs(R_NEIGHBOR, output_type="ndarray")
    delta = x[p[:, 1]] - x[p[:, 0]]
    delta -= L * np.rint(delta / L)
    d = np.linalg.norm(delta, axis=1)
    ok = d < R_NEIGHBOR
    assert np.all(d[ok] > 0)
    return p[ok], delta[ok], d[ok]


def reclassify(x, L):
    """Direct evaluation of l=6 bond order, coherence and averaged order."""
    pairs, delta, d = periodic_pairs(x, L)
    i, j = pairs.T
    m = np.arange(7)[None, :]
    theta = np.arccos(np.clip(delta[:, 2] / d, -1, 1))[:, None]
    phi = np.arctan2(delta[:, 1], delta[:, 0])[:, None]
    if hasattr(special, "sph_harm_y"):
        harmonics = special.sph_harm_y(6, m, theta, phi)
    else:
        harmonics = special.sph_harm(m, 6, phi, theta)
    # Y_lm(-r) = Y_lm(r) for l=6. The negative m terms double the real
    # contribution for m>0, incorporated by sqrt(2) in each vector.
    harmonics[:, 1:] *= np.sqrt(2.0)
    global_q = np.linalg.norm(harmonics.mean(axis=0)) * np.sqrt(4 * np.pi / 13)
    q = np.zeros((len(x), 7), complex)
    np.add.at(q, i, harmonics)
    np.add.at(q, j, harmonics)
    nn = np.bincount(pairs.ravel(), minlength=len(x))
    q /= np.maximum(nn, 1)[:, None]
    unit = q / np.maximum(np.linalg.norm(q, axis=1), 1e-15)[:, None]
    corr = np.sum(unit[i] * unit[j].conj(), axis=1).real
    c = np.bincount(pairs[corr > 0.50].ravel(), minlength=len(x))
    qbar = q.copy()
    np.add.at(qbar, i, q[j])
    np.add.at(qbar, j, q[i])
    qb = np.linalg.norm(qbar, axis=1) * np.sqrt(4 * np.pi / 13) / (nn + 1)
    return c >= 10, qb > 0.30, global_q


def components(x, L):
    """Breadth-first unwrapping, including a consistency check around cycles.

    Return (particle indices, coordinates, winding flag) for each component.
    A difference of one or more box lengths on revisiting a particle indicates
    winding. In that case the reconstructed Euclidean extent is ambiguous.
    """
    pairs, shifts, _ = periodic_pairs(x, L)
    links = [[] for _ in x]
    for (i, j), dr in zip(pairs, shifts):
        links[i].append((j, dr))
        links[j].append((i, -dr))
    visited = np.zeros(len(x), bool)
    pos = np.zeros_like(x, dtype=float)
    clusters = []
    for start in range(len(x)):
        if visited[start]:
            continue
        members = [start]
        visited[start] = True
        winding = False
        for i in members:
            for j, dr in links[i]:
                new = pos[i] + dr
                if visited[j]:
                    if np.max(np.abs(pos[j] - new)) > 0.5 * L:
                        winding = True
                else:
                    members.append(j)
                    pos[j] = new
                    visited[j] = True
        clusters.append((members, pos[members], winding))
    return sorted(clusters, key=lambda c: -len(c[0]))


def snapshot_metrics(row, positions):
    x = positions[:, :3]
    L = row["L"]
    solid, qsolid, Q6 = reclassify(x, L)
    assert np.array_equal(solid, positions[:, 3]), f"solid labels for seed {row['seed']}"
    assert solid.sum() == row["nsolid"]
    assert abs(Q6 - row["Q6"]) < 1.0e-9
    assert max((len(c[0]) for c in components(x[qsolid], L)), default=0) == row["nmax_q6bar"]
    groups = components(x[solid], L)
    assert len(groups[0][0]) == row["nmax"]
    assert sum(len(c[0]) >= 10 for c in groups) == row["c10"]
    _, u, wind = groups[0]
    rg = np.sqrt(np.sum((u - u.mean(axis=0)) ** 2) / len(u)) if not wind else np.nan
    return dict(
        nmax_hit=int(row["nmax"]),
        nsolid_hit=int(row["nsolid"]),
        c10_hit=int(row["c10"]),
        fsolid_hit=solid.mean(),
        L_hit=L,
        winding=int(wind),
        Rg=rg,
        Rg_over_L=rg / L,
    )


def data_file(path):
    # The replay driver compresses both files with gzip after the final run.
    if path.exists():
        return path
    compressed = Path(str(path) + ".gz")
    if not compressed.exists():
        raise FileNotFoundError(path)
    return compressed


def replay_mfpt(binary, folder):
    """Optional consistency check against the ordinary single-seed MFPT path.

    Use one non-winding trajectory and both observed winding cases.
    Both drivers initialize a full cubic grid for these box populations.
    The old MFPT output rounds to six significant digits and omits step zero.
    This checks the driver, not the shared equations of motion.
    """
    history = numeric(data_file(folder / "matched_history.csv"))
    positions = np.loadtxt(data_file(folder / "matched_hits.csv"), delimiter=",", skiprows=1)
    for seed in (581410004, 581408004, 581410005):
        replay_seed(binary, history, positions, seed)


def replay_seed(binary, history, positions, seed):
    d = history[(history["seed"] == seed) & (history["step"] > 0)]
    if not len(d):
        raise ValueError("The optional replay uses replicates 4 and 5 of the full control.")
    n = int(d["N"][0])
    options = dict(
        mode="mfpt",
        seed=seed,
        N=n,
        T=0.58,
        T_eq=3,
        P=5.68,
        rho_init=1,
        eq_steps=1000,
        prod_steps=int(d["step"][-1]),
        sample_every=20,
        nseeds=1,
        tauT=0.2,
        tauP=0.5,
        betaT=0.02,
        dt=DT,
    )
    (ROOT / ".tmp").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT / ".tmp") as tmp:
        output = Path(tmp) / "replay.csv"
        cmd = [
            str(binary.resolve()),
            "--out",
            str(output),
            "--save_ts_n",
            "40",
            "--save_ts_path",
            str(Path(tmp) / "hit"),
        ]
        for k, v in options.items():
            cmd.extend(["--" + k, str(v)])
        subprocess.run(cmd, check=True, text=True, capture_output=True)
        obs = numeric(Path(str(output) + ".ens.csv"))
        crossings = numeric(output)
        # System::save_cfg stores a native int, the three box lengths, then
        # all x, all y and all z coordinates in double precision.
        with (Path(tmp) / "hit_0.cfg").open("rb") as f:
            assert np.fromfile(f, dtype=np.intc, count=1)[0] == n
            sides = np.fromfile(f, dtype=np.float64, count=3)
            xyz = np.fromfile(f, dtype=np.float64, count=3 * n).reshape(3, n).T
        np.testing.assert_allclose(sides, d["L"][-1], rtol=0, atol=1.0e-11)
        reference = positions[positions[:, 0] == seed, 1:4]
        np.testing.assert_allclose(xyz, reference, rtol=0, atol=1.0e-11)
    assert np.all(obs["cnt"] == 1)
    np.testing.assert_allclose(obs["t"], d["step"] * DT, rtol=0, atol=1e-10)
    np.testing.assert_array_equal(obs["nmax"], d["nmax"])
    np.testing.assert_allclose(obs["f_solid"], d["nsolid"] / n, rtol=5.1e-6, atol=0)
    np.testing.assert_allclose(obs["rho"], n / d["L"] ** 3, rtol=5.1e-6, atol=0)
    np.testing.assert_allclose(obs["Q6"], d["Q6"], rtol=5.1e-6, atol=0)
    for m in (15, 25, 40):
        first = d["step"][d["nmax"] >= m][0]
        assert abs(crossings[f"t_n{m}"][0] - first * DT) < 1e-9
    print(f"MFPT replay matched {len(d)} frames for seed {seed}, t40={crossings['t_n40'][0]}.")


def read_runs(folder):
    history = np.genfromtxt(
        data_file(folder / "matched_history.csv"), delimiter=",", names=True, ndmin=1
    )
    coords = np.loadtxt(data_file(folder / "matched_hits.csv"), delimiter=",", skiprows=1, ndmin=2)
    records = []
    coord_seeds = set(coords[:, 0].astype(int))
    for seed in np.unique(history["seed"].astype(int)):
        d = history[history["seed"] == seed]
        n = int(d["N"][0])
        t = d["T"][0]
        assert np.all(d["T"] == t) and np.all(d["N"] == n)
        assert t in (0.46, 0.58, 0.65) and n in (512, 1000, 2197)
        base = 523400000 + round(100 * t) * 1000000 + round(n ** (1 / 3)) * 1000
        assert 1 <= seed - base <= 999
        assert np.array_equal(d["step"], np.arange(len(d)) * 20)
        assert np.all(d["nmax"][:-1] < 40)
        assert np.all((0 <= d["nmax"]) & (d["nmax"] <= d["nsolid"]) & (d["nsolid"] <= n))
        assert d["step"][-1] <= CAP and np.all(d["L"] > 0)
        record = dict(
            T=t,
            N=n,
            seed=seed,
            Q6_start=d["Q6"][0],
            nmax_start=int(d["nmax"][0]),
            rho_start=n / d["L"][0] ** 3,
        )
        for threshold in (15, 25, 40):
            where = np.flatnonzero(d["nmax"] >= threshold)
            record[f"hit{threshold}"] = int(bool(len(where)))
            step = d["step"][where[0]] if len(where) else CAP
            record[f"capped{threshold}"] = step * DT
        if record["hit40"]:
            snapshot = coords[coords[:, 0] == seed, 1:]
            assert len(snapshot) == n
            record.update(snapshot_metrics(d[-1], snapshot))
            coord_seeds.remove(seed)
        else:
            assert d["step"][-1] == CAP and seed not in coord_seeds
            record.update(
                dict(
                    nmax_hit=np.nan,
                    nsolid_hit=np.nan,
                    c10_hit=np.nan,
                    fsolid_hit=np.nan,
                    L_hit=np.nan,
                    winding=np.nan,
                    Rg=np.nan,
                    Rg_over_L=np.nan,
                )
            )
        records.append(record)
    assert not coord_seeds
    return records


def summarize(records):
    rows = []
    for t, n in sorted({(r["T"], r["N"]) for r in records}):
        by_box = [r for r in records if (r["T"], r["N"]) == (t, n)]
        hits = [r for r in by_box if r["hit40"]]
        box = dict(
            T=t,
            N=n,
            runs=len(by_box),
            max_nmax_start=max(r["nmax_start"] for r in by_box),
            max_Q6_start=max(r["Q6_start"] for r in by_box),
        )
        for threshold in (15, 25, 40):
            key = f"capped{threshold}"
            box[f"hits{threshold}"] = sum(r[f"hit{threshold}"] for r in by_box)
            z = [r[key] for r in by_box]
            box[key], box[key + "_SE"] = average(z) if len(z) > 1 else (z[0], np.nan)
        box["winding_hits"] = sum(r["winding"] for r in hits)
        for key in ["nmax_hit", "fsolid_hit", "Rg", "Rg_over_L"]:
            z = [r[key] for r in hits if np.isfinite(r[key])]
            box["mean_" + key] = np.mean(z) if z else np.nan
            box["SE_" + key] = average(z)[1] if len(z) > 1 else np.nan
        rows.append(box)
    return rows


def endpoint_contrasts(cells):
    """Independent seed sets at the two endpoints, same 40-unit time limit."""
    by_box = {(b["T"], b["N"]): b for b in cells}
    for t in (0.46, 0.58, 0.65):
        a, b = by_box[t, 512], by_box[t, 2197]
        for m in (15, 25, 40):
            key = f"capped{m}"
            yield dict(
                T=t,
                threshold=m,
                cap=CAP * DT,
                small_N=a["N"],
                large_N=b["N"],
                difference=a[key] - b[key],
                SE=np.hypot(a[key + "_SE"], b[key + "_SE"]),
            )


def self_test():
    # A connected cluster across a face can be unwrapped without spanning the torus.
    crossed = np.array([[9.5, 0, 0], [0.5, 0, 0], [1.5, 0, 0], [5.0, 0, 0]])
    c = components(crossed, 10.0)
    assert [len(g[0]) for g in c] == [3, 1] and not c[0][2]
    assert np.isclose(np.ptp(c[0][1][:, 0]), 2.0)
    ring = np.zeros((10, 3))
    ring[:, 0] = np.arange(10.0)
    assert components(ring, 10.0)[0][2]
    # 4x4x4 FCC at density one. All twelve nearest neighbors are coherent.
    offsets = np.array([[0.0, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0.5], [0.5, 0, 0.5]])
    xyz = (np.indices((4, 4, 4)).reshape(3, -1).T[:, None, :] + offsets).reshape(-1, 3)
    solid, qb, g = reclassify(xyz * 4 ** (1 / 3), 4 * 4 ** (1 / 3))
    assert solid.all() and qb.all() and abs(g - 0.574524259714) < 1.0e-10


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=ROOT / "data" / "matched")
    ap.add_argument("--out", type=Path, default=ROOT / "tables")
    ap.add_argument("--mfpt-binary", type=Path, help="Optional compiled lj_spinodal for replay.")
    ap.add_argument("--figdir", type=Path, help="Optionally also write the matched-control plot.")
    args = ap.parse_args()
    self_test()
    if args.mfpt_binary:
        replay_mfpt(args.mfpt_binary, args.src)
    records = read_runs(args.src)
    stats = summarize(records)
    cohorts = [
        {r["seed"] % 1000 for r in records if (r["T"], r["N"]) == (b["T"], b["N"])} for b in stats
    ]
    assert len(cohorts) == 9 and all(group == cohorts[0] for group in cohorts)
    assert sorted(cohorts[0]) == list(range(min(cohorts[0]), max(cohorts[0]) + 1))
    args.out.mkdir(exist_ok=True, parents=True)
    write_table(args.out, "matched_seeds", records)
    write_table(args.out, "matched_summary", stats)
    write_table(args.out, "matched_contrasts", list(endpoint_contrasts(stats)))
    if args.figdir:
        from make_figures import matched_control, style

        args.figdir.mkdir(exist_ok=True, parents=True)
        style()
        matched_control(records, stats, args.figdir)
    print(f"Checked {len(records)} runs and {sum(r['hit40'] for r in records)} crossing frames.")
    print(
        r"| $T^{\ast}$ | $N$ | Hits of 40 (winding) | $t_{15}$ capped | $t_{25}$ capped | $t_{40}$ capped | Solid fraction | $R_g/L$ |"
    )
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for b in stats:
        times = []
        for m in (15, 25, 40):
            mu, se = b[f"capped{m}"], b[f"capped{m}_SE"]
            times.append(f"{mu:.2f} ± {se:.2f}" if np.isfinite(se) else f"{mu:.2f}")
        fr, rg = b["mean_fsolid_hit"], b["mean_Rg_over_L"]
        cols = [
            f"{b['T']:.2f}",
            str(b["N"]),
            f"{b['hits40']}/{b['runs']} ({b['winding_hits']})",
            *times,
            f"{fr:.3f}" if np.isfinite(fr) else "—",
            f"{rg:.3f}" if np.isfinite(rg) else "—",
        ]
        print("| " + " | ".join(cols) + " |")


if __name__ == "__main__":
    main()
