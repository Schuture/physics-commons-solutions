#!/usr/bin/env python3
"""Check every pairwise comparison directly from the six mode archives.

This is a separate calculation: no imports from the simulation, analysis, or
table generator. It uses the likelihood score, not scalar minimization. The
500-draw comparison uses the published seeds, then extends both streams to
50,000 draws for the primary-size FB and SM contrasts in the two main windows.
For these contrasts also resample shared simulation seeds jointly as a check.
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FILES = ("poly_N1500_Tp0.1.npz", "m2_N1500_Tp0.1.npz",
         "minf_N1500_Tp0.1.npz", "kalj_N1000_Tp0.55.npz")
LARGER = ("poly_N3000_Tp0.1.npz", "minf_N3000_Tp0.1.npz")
WINDOWS = [(0.01, 0.50), (0.05, 0.70)]
B = 50_000


def key(a, b):
    return f"[{a:.2f},{b:.2f}]"


def read_arrays(filename):
    """Verify the stored block ordering before reshaping, and use float64."""
    with np.load(DATA / filename, allow_pickle=False) as d:
        meta = json.loads(d["meta"].item())
        cols = dict(zip(json.loads(d["cfg_cols"].item()), d["cfg"].T))
        n = meta["N"]
        k = meta["kmodes"]
        n_cfg = len(cols["stab"])
        assert n_cfg == 2 * meta["parents"] * meta["chain"]
        # Each parent/segment has exactly one FB state and one SM state.
        triplets = set(zip(cols["parent_id"], cols["chain_id"], cols["stab"]))
        assert triplets == set(itertools.product(range(meta["parents"]), range(meta["chain"]), (0, 1)))
        for x, y in (("m_pid", "parent_id"), ("m_cid", "chain_id"), ("m_stab", "stab")):
            np.testing.assert_array_equal(d[x], np.repeat(cols[y], k))
        np.testing.assert_allclose(cols["omega_0"], 2*np.pi*np.sqrt(cols["G"]/meta["rho"]) /
                                   (n/meta["rho"])**(1/3), rtol=1e-10, atol=0)
        y = d["m_w"].reshape(n_cfg, k).astype(float) / cols["omega_0"][:, None]
        npr = d["m_pr"].reshape(n_cfg, k).astype(float) * n
    assert np.isfinite(y).all() and np.isfinite(npr).all()
    assert np.all(y >= 0) and np.all(npr > 0) and np.all(y.max(axis=1) > 0.70)
    return meta, cols, y, npr


def solve_score(tbar, width):
    """Invert E[log(b/y)] = 1/k - log(b/a)/expm1(k log(b/a)), k=beta+1.

    The mean decreases strictly in k (its derivative is minus the variance).
    Bisection within [0.5,16] also implements the bounds of the original fit.
    """
    lower = np.full_like(tbar, 0.5, dtype=float)
    upper = np.full_like(tbar, 16.0, dtype=float)
    for _ in range(44):
        mid = (lower + upper) * 0.5
        larger = 1/mid - width/np.expm1(mid * width) > tbar
        lower = np.where(larger, mid, lower)
        upper = np.where(larger, upper, mid)
    return (lower + upper) * 0.5 - 1


def fit(y, a, b):
    sample = y[(y >= a) & (y <= b)]
    assert len(sample) >= 5
    return float(solve_score(np.mean(np.log(b/sample)), np.log(b/a)))


def draws(y, pids, a, b, seed, size, sparse=False):
    parents, inv = np.unique(pids, return_inverse=True)
    mask = (y >= a) & (y <= b)
    count = np.bincount(inv[mask], minlength=len(parents))
    sums = np.bincount(inv[mask], weights=np.log(b/y[mask]), minlength=len(parents))
    rng = np.random.default_rng(seed)
    take = rng.integers(len(parents), size=(size, len(parents)))
    total = count[take].sum(axis=1)
    ok = total >= 5
    if not sparse:
        assert ok.all()
    return solve_score(sums[take[ok]].sum(axis=1) / total[ok], np.log(b/a))


def shared_seed_check(blocks, pairs):
    """Resample shared seed IDs together and extra seed IDs separately.

    The simulation seed is base_seed + 1000003 * parent_id. The four main
    files share a base seed. Overlap of the simulation inputs could affect
    uncertainties even though the models evolve different trajectories.
    """
    for (wk, c), models in blocks.items():
        for m1, m2 in itertools.combinations(models, 2):
            tag = f"{m1}_vs_{m2}__{c}__{wk}"
            left, right = models[m1], models[m2]
            common = min(len(left[0]), len(right[0]))
            total = max(len(left[0]), len(right[0]))
            paired = np.random.default_rng(103).integers(common, size=(B, common))
            take = paired
            if total > common:
                extra = np.random.default_rng(104).integers(common, total, size=(B, total-common))
                take = np.column_stack([paired, extra])

            def estimates(stats):
                counts, sums, width = stats
                indices = take[:, :len(counts)]
                n = counts[indices].sum(axis=1)
                assert np.all(n >= 5)
                return solve_score(sums[indices].sum(axis=1) / n, width)

            diff = estimates(left) - estimates(right)
            pairs[tag]["ci95_shared_seeds_50000"] = np.percentile(diff, [2.5, 97.5]).tolist()


def ks_stat(x1, x2):
    """Explicit supremum over the pooled empirical support, including ties."""
    grid = np.union1d(x1, x2)
    f1 = np.searchsorted(np.sort(x1), grid, side="right") / len(x1)
    f2 = np.searchsorted(np.sort(x2), grid, side="right") / len(x2)
    return float(np.max(np.abs(f1 - f2)))


def check_model(filename, summary, samples, blocks):
    meta, cols, y, npr = read_arrays(filename)
    assert meta["seed"] == 100000
    model = f"{meta['model']}_N{meta['N']}"
    stored = summary["datasets"][model]
    audit = {}
    for c, state in (("FB", 0), ("SM", 1)):
        good = (cols["stab"] == state) & (cols["n_neg_H"] == 0)
        if c == "SM":
            good &= cols["n_neg_M5_wal"] == 0
        record = stored["classes"][c]
        keep = good[:, None] & (y > 0) & (npr > 2)
        w = y[keep]
        p = cols["parent_id"][np.nonzero(keep)[0]]
        particles = npr[keep]
        assert good.sum() == record["n_cfgs"]
        assert len(np.unique(p)) == meta["parents"] == record["n_parents"]
        denom = 3*(meta["N"] - 1)*good.sum()
        np.testing.assert_allclose((w < 0.5).sum()/denom, record["F_gen_0.5w0"])
        ultra = good[:, None] & (y > 0) & (npr <= 2)
        np.testing.assert_allclose((y[ultra] < 0.5).sum()/denom, record["F_ult_0.5w0"])
        for z in (0.01, 0.05, 0.50, 0.60, 0.70):
            assert not (w == z).any()
        pr_counts = {}
        for a, b in ((0.01, 0.50), (0.50, 0.60), (0.60, 0.70)):
            sel = (w >= a) & (w < b)
            pr_counts[f"[{a:.2f},{b:.2f})"] = {
                "NPR_gt_300": int((particles[sel] > 300).sum()),
                "PR_gt_0.20": int((particles[sel] > 0.20*meta["N"]).sum()),
                "n": int(sel.sum())}
        # Post-fit sensitivity only, preserving the primary definition in the comparison.
        qc = good & (cols["fnorm"] <= 1e-9)
        if c == "SM":
            qc &= cols["sdev"] <= 1e-9
        stat = {
            "n_configurations": int(good.sum()), "n_parents": len(np.unique(p)),
            "minimum_filtered_y": float(w.min()),
            "n_in_0.01_to_0.05": int(((w >= 0.01) & (w < 0.05)).sum()),
            "minimum_of_max_y": float(y[good].max(axis=1).min()),
            "max_force_norm": float(cols["fnorm"][good].max()),
            "max_sdev": float(cols["sdev"][good].max()),
            "above_sdev_target_SM": int((cols["sdev"][good] > 1e-9).sum()) if c == "SM" else None,
            "excluded_in_residual_check": int((good & ~qc).sum()),
            "participation_counts": pr_counts, "fits": {},
        }
        for a, b in WINDOWS:
            wk = key(a, b)
            x = w[(w >= a) & (w <= b)]
            beta = fit(w, a, b)
            orig = record["windows"][wk]["gen"]
            assert orig["n"] == len(x)
            np.testing.assert_allclose(beta, orig["beta"], rtol=0, atol=2e-6)
            ci = np.percentile(draws(w, p, a, b, 42, 500), [2.5, 97.5])
            np.testing.assert_allclose(ci, [orig["ci_lo"], orig["ci_hi"]], rtol=0, atol=2e-6)
            check = {"n": len(x), "beta": beta, "beta_a_0.01": fit(w, 0.01, b),
                     "beta_a_0.05": fit(w, 0.05, b),
                     "beta_NPR_le_300": fit(w[particles <= 300], a, b),
                     "beta_PR_le_0.20": fit(w[particles <= 0.20*meta["N"]], a, b),
                     "beta_residual_check": fit(y[keep & qc[:, None]], a, b)}
            stat["fits"][wk] = check
            samples.setdefault((wk, c), {})[model] = (
                x, beta, draws(w, p, a, b, 101, B), draws(w, p, a, b, 102, B))
            pid = p[(w >= a) & (w <= b)].astype(int)
            size = meta["parents"]
            blocks.setdefault((wk, c), {})[model] = (
                np.bincount(pid, minlength=size),
                np.bincount(pid, weights=np.log(b/x), minlength=size), np.log(b/a))
        audit[c] = stat
    return model, audit


def other_samples(summary, files, primary):
    """Derive the remaining comparisons, with stability selected by eigenvalues.

    The analyst used stored counts of negative eigenvalues. Here we apply
    the sign cut directly to each stored minimum eigenvalue. The two sets
    of sizes are checked separately. No bootstraps cross system sizes
    except for the specified comparisons with KA-LJ.
    """
    pool = {}
    for file in files:
        meta, cols, y, npr = read_arrays(file)
        model = f"{meta['model']}_N{meta['N']}"
        ds = summary["datasets"][model]
        stable = cols["lam_min_H"] >= -1e-7
        vp = cols["lam_min_M5_wal"] >= 0
        lin = cols["lam_min_M5_lin"] >= 0
        np.testing.assert_array_equal(stable, cols["n_neg_H"] == 0)
        np.testing.assert_array_equal(vp, cols["n_neg_M5_wal"] == 0)
        np.testing.assert_array_equal(lin, cols["n_neg_M5_lin"] == 0)
        np.testing.assert_allclose(cols["lam_min_M5_lin"] - cols["lam_min_M5_wal"],
                                   cols["p"]/2, atol=1e-10, rtol=1e-10)
        fb = (cols["stab"] == 0) & stable
        sm = (cols["stab"] == 1) & stable & vp
        masks = {"FB": fb, "SM": sm, "EH_lin5+": fb & lin, "EH_VP5+": fb & vp}
        if primary:
            u, v = cols["aqs_s_msd"], cols["aqs_p_msd"]
            tested = fb & (u >= 0) & (v >= 0)
            assert tested.sum() == ds["qc"]["aqs_n"]
            masks.update(ST_PT=tested & (np.maximum(u, v) < 1e-6),
                         SF_PF=tested & (np.minimum(u, v) >= 1e-6))
            for c in ("ST_PT", "SF_PF"):
                np.testing.assert_allclose(masks[c].sum()/tested.sum(), ds["qc"]["aqs_frac_"+c])
        for c, mask in masks.items():
            rec = ds["classes"][c]
            assert mask.sum() == rec["n_cfgs"]
            positive = mask[:, None] & (y > 0)
            sel = positive & (npr > 2)
            w = y[sel]
            p = cols["parent_id"][np.nonzero(sel)[0]]
            normalizer = 3*(meta["N"]-1)*mask.sum()
            np.testing.assert_allclose(rec["F_gen_0.5w0"], (w < 0.5).sum()/normalizer)
            np.testing.assert_allclose(rec["F_ult_0.5w0"],
                                       np.sum(positive & ~sel & (y < 0.5))/normalizer)
            assert len(np.unique(p)) == rec["n_parents"]
            for a, b in ((0.01, 0.35), (0.01, 0.45), (0.01, 0.50), (0.05, 0.55), (0.05, 0.70)):
                wk = key(a, b)
                if primary and c in ("FB", "SM") and (a, b) in WINDOWS:
                    continue  # already verified with the longer resampling run
                x = w[(w >= a) & (w <= b)]
                fit_record = rec["windows"][wk]["gen"]
                assert len(x) == fit_record["n"]
                beta = None
                boots = [np.empty(0), np.empty(0)]
                if len(x) >= 5:
                    beta = fit(w, a, b)
                    np.testing.assert_allclose(beta, fit_record["beta"], atol=2e-6, rtol=0)
                    single = draws(w, p, a, b, 42, 500, sparse=True)
                    np.testing.assert_allclose(np.percentile(single, [2.5, 97.5]),
                                               [fit_record["ci_lo"], fit_record["ci_hi"]],
                                               atol=2e-6, rtol=0)
                    boots = [draws(w, p, a, b, seed, 500, sparse=True) for seed in (101, 102)]
                else:
                    assert fit_record["beta"] is None
                if b != 0.35:  # the archive has individual fits only for 0.35
                    pool.setdefault((wk, c), {})[model] = (x, beta, *boots)
    return pool


def check_saved_controls():
    """Recompute the quoted tolerance and AQS checks from their paired rows."""
    tol = json.loads((DATA / "tol_convergence.json").read_text())
    aqs = json.loads((DATA / "aqs_dg_convergence.json").read_text())
    for model in ("poly", "minf"):
        rows = tol[model]["rows"]
        assert len(rows) == tol[model]["n_pairs"] == 48
        np.testing.assert_allclose(np.median([r["max_rel_dw_15"] for r in rows]),
                                   tol[model]["med_max_rel_dw15"], rtol=1e-12)
        assert all(r["same_eh_vp5"] for r in rows)
        rows = aqs[model]["rows"]
        assert len(rows) == aqs[model]["n"] == 36
        for kind in ("S", "P"):
            for r in rows:
                assert ((r[f"msd_{kind}_0.002"] < 1e-6) == (r[f"msd_{kind}_0.0005"] < 1e-6))



def contrasts(summary, samples):
    rows = {}
    for (wk, c), sample in samples.items():
        for m1, m2 in itertools.combinations(sample.keys(), 2):
            tag = f"{m1}_vs_{m2}__{c}__{wk}"
            x, bx, dx, _ = sample[m1]
            y, by, _, dy = sample[m2]
            r = summary["comparisons"][tag]
            assert (r["nA"], r["nB"]) == (len(x), len(y))
            if len(x) < 5 or len(y) < 5:
                assert all(r[k] is None for k in ("d_beta", "ci_lo", "ci_hi", "z", "ks2_stat", "ks2_pval"))
                rows[tag] = None
                continue
            d = bx - by
            n_valid = min(len(dx), len(dy))
            assert n_valid > 10
            dd = dx[:n_valid] - dy[:n_valid]
            ci500 = np.percentile(dd[:500], [2.5, 97.5])
            z = d / dd[:500].std(ddof=1)
            np.testing.assert_allclose([d, *ci500, z], [r["d_beta"], r["ci_lo"], r["ci_hi"], r["z"]],
                                       atol=1e-5, rtol=0)
            D = ks_stat(x, y)
            p = ks_2samp(x, y, alternative="two-sided", method="exact").pvalue
            np.testing.assert_allclose([D, p], [r["ks2_stat"], r["ks2_pval"]], rtol=1e-10, atol=1e-14)
            rows[tag] = {"delta_beta": d, "ci95_500": ci500.tolist(),
                         "ks_D": D, "ks_p_nominal": float(p)}
            if len(dd) == B:
                rows[tag]["ci95_50000"] = np.percentile(dd, [2.5, 97.5]).tolist()
    return rows


def compare(old, new):
    """Reproducibility check with roundoff tolerance across library builds."""
    if isinstance(new, dict):
        assert old.keys() == new.keys()
        for k in new:
            compare(old[k], new[k])
    elif isinstance(new, (float, list)):
        np.testing.assert_allclose(old, new, rtol=1e-10, atol=1e-12)
    else:
        assert old == new


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="save the diagnostics instead of comparing")
    args = parser.parse_args()
    summary = json.loads((DATA / "summary_analysis.json").read_text())
    samples, blocks = {}, {}
    diagnostics = dict(check_model(file, summary, samples, blocks) for file in FILES)
    pairs = contrasts(summary, samples)
    assert len(pairs) == 24
    shared_seed_check(blocks, pairs)
    other = contrasts(summary, other_samples(summary, FILES, primary=True))
    larger = contrasts(summary, other_samples(summary, LARGER, primary=False))
    assert len(other) == 120 and len(larger) == 16
    assert set(summary["comparisons"]) == set(pairs) | set(other) | set(larger)
    check_saved_controls()
    print("Checked 160 comparison rows and the paired tolerance and AQS summaries.")
    out = {"checks": diagnostics, "pairs": pairs}
    path = DATA / "window_checks.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        compare(json.loads(path.read_text()), out)
    print(f"Verified {len(pairs)} FB/SM differences, CIs, z scores and KS diagnostics from raw modes.")
    for a, b in WINDOWS:
        for c in ("FB", "SM"):
            rows = [r for k, r in pairs.items() if k.endswith(f"__{c}__{key(a,b)}")]
            assert len(rows) == 6
            counts = [sum(not r[field][0] <= 0 <= r[field][1] for r in rows)
                      for field in ("ci95_500", "ci95_50000", "ci95_shared_seeds_50000")]
            print(f"{key(a,b)} {c}: intervals excluding zero {counts[0]}/6 (500), "
                  f"{counts[1]}/6 ({B}), {counts[2]}/6 ({B} shared seeds)")


if __name__ == "__main__":
    main()
