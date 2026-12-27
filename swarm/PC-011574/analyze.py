#!/usr/bin/env python3
"""Recompute PC-011574 from the supplied spectra, with or without the K correction.

Usage: python3 analyze.py [manifest.json] [--data data] [--out summary.json]
Writes per-run and pooled CSVs alongside the JSON. No simulations are needed.
"""

import argparse
import csv
import gzip
import json
import os
import math
from pathlib import Path

# Keep refitting single-threaded, including BLAS operations.
os.environ.update(
    OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1"
)
import numpy as np
from archive import POTS, repool, tag

HERE = Path(__file__).resolve().parent
WINDOWS = (
    (0.020, 0.050),
    (0.015, 0.055),
    (0.020, 0.060),
    (0.020, 0.070),
    (0.030, 0.080),
    (0.040, 0.100),
    (0.050, 0.100),
)
TARGETS = {"m2": 4.0, "poly": 4.0, "m3": 11 / 3, "m4": 3.5, "m6": 10 / 3, "minf": 3.0}
SEED = 11574
B = 4096
MIN_MODES = 20


def columns(path):
    """Read numeric gzip CSV. IDs are small integers, represented exactly."""
    with gzip.open(path, "rt") as f:
        header = f.readline().strip().split(",")
        values = np.loadtxt(f, delimiter=",", ndmin=2)
    if len(header) != values.shape[1]:
        raise ValueError(f"bad columns in {path}")
    return dict(zip(header, values.T))


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def debye(K, G, rho):
    """Accept scalars or arrays of means for resampled parents."""
    cT = np.sqrt(G / rho)
    cL = np.sqrt((K + 4 * G / 3) / rho)
    cD = (3 / (cL**-3 + 2 * cT**-3)) ** (1 / 3)
    return (6 * math.pi**2 * rho) ** (1 / 3) * cD


def moments(s, L):
    """Mean of z = log(u/b), u in [a,b], L=log(b/a), under u**s."""
    r = 1.0 + np.asarray(s)
    x = r * L
    # Centered expansion avoids the removable singularity at s=-1.
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        return np.where(
            np.abs(x) < 0.0001, L * (-0.5 + x / 12 - x**3 / 720), L / np.expm1(x) - 1 / r
        )


def from_means(z, a, b):
    """Invert the strictly increasing log-frequency moment, also for bootstraps."""
    if a == 0:
        return -1.0 - 1.0 / z
    L = math.log(b / a)
    lo, hi = np.full_like(z, -60.0), np.full_like(z, 60.0)
    require(np.all((moments(lo, L) < z) & (z < moments(hi, L))), "MLE outside bracket")
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        small = moments(mid, L) < z
        lo, hi = np.where(small, mid, lo), np.where(small, hi, mid)
    return (lo + hi) / 2


def fit(values, a, b, target=None):
    """Conditional unbinned likelihood; both frequency endpoints are included."""
    x = values[(values >= a) & (values <= b) & (values > 0)]
    n = int(x.size)
    est = dict(n=n, s=None, ks=None)
    if n < MIN_MODES:
        return est
    z = np.log(np.sort(x) / b)
    zbar = float(z.mean())
    s = float(from_means(np.array(zbar), a, b))
    L = math.log(b / a) if a else math.inf

    def log_norm(s0):
        r = s0 + 1
        return math.log(L if r == 0 else -math.expm1(-r * L) / r)

    def ll(s0):
        return n * (s0 * zbar - math.log(b) - log_norm(s0))

    r = s + 1.0
    if abs(r) < 1.0e-9:
        f = 1 + z / L
    else:
        f = 1 + np.expm1(z * r) / (-math.expm1(-r * L))
    delta = np.arange(1, n + 1) / n - f
    est.update(s=s, ks=float(max(delta.max(), 1 / n - delta.min())), ll=ll(s))
    if target is not None:
        for label, s0 in [("3", 3.0), ("4", 4.0), ("ghet", target)]:
            stat = max(0.0, 2 * (ll(s) - ll(s0)))
            est["LR_vs_" + label] = stat
            # Nominal one-degree-of-freedom reference only, not cluster-adjusted.
            est["p_vs_" + label] = math.erfc(math.sqrt(stat / 2))
    return est


def interval(samples):
    return dict(
        se=float(np.std(samples, ddof=1)),
        ci95=np.percentile(samples, [2.5, 97.5]).tolist(),
        n_boot=len(samples),
    )


class Ensemble:
    def __init__(self, meta, data, old, B):
        self.meta = meta
        name, N, rho = meta["prefix"], meta["N"], meta["rho"]
        self.name = name
        self.old = old
        self.target = 2.0 if meta["Tp"] == 1.0 else TARGETS[meta["pot"]]
        h = columns(data / f"{name}_is.csv.gz")
        m = columns(data / f"{name}_modes.csv.gz")
        P, Q, k = (meta[key] for key in ("n_parents", "quenches", "k"))
        require(
            np.array_equal(h["pid"], np.repeat(np.arange(P), Q))
            and np.array_equal(h["qid"], np.tile(np.arange(Q), P)),
            name + " parent/quench inventory",
        )
        good = (h["conv"] == 1) & (h["saddle"] == 0)
        require(np.array_equal(h["conv"], h["fnorm"] < 1.0e-9), name + " convergence flags")
        require(np.all(h["lam_min"][good] >= -1e-9), name + " negative eigenvalue")
        for col in ("pid", "qid"):
            require(np.array_equal(m[col], np.repeat(h[col][good], k)), name + " mode IDs")
        require(np.array_equal(m["k"], np.tile(np.arange(k), good.sum())), name + " mode indices")
        require(np.all(np.diff(m["omega"].reshape(-1, k), axis=1) >= 0), name + " mode order")
        require(
            np.all(np.isfinite(m["omega"]))
            and np.all(m["omega"] >= 0)
            and np.all((m["pr"] > 0) & (m["pr"] <= 1.000001)),
            name + " mode data",
        )
        require(
            np.allclose(
                m["omega"][::k] ** 2, np.maximum(h["lam_min"][good], 0), rtol=3.0e-8, atol=1.0e-10
            ),
            name + " lowest eigenvalues",
        )
        require(
            np.all(np.isfinite([h[c][good] for c in ("p", "K", "G", "K_born")])),
            name + " invalid retained modulus",
        )
        require(np.all(h["K"][good] <= h["K_born"][good] + 1.0e-7), name + " sign of relaxation")

        def mk(c):
            return float(np.mean(h[c][good]))

        K, G, p, KB = (mk(c) for c in ("K", "G", "p", "K_born"))
        D = float(debye(K, G, rho))
        T = math.sqrt(G / rho)
        L = (N / rho) ** (1 / 3)
        w0 = 2 * math.pi * T / L
        wc = float(m["omega"][k - 1 :: k].min())
        self.scale = {"corrected": D, "original": old["wD"]}
        require(wc > 0.1 * max(self.scale.values()), name + " spectrum ends inside a fitted window")
        self.m = m
        self.filtered = N * m["pr"] > 2
        self.ul = N * m["pr"] < 2
        require(np.all(self.ul | self.filtered), name + " exact PR ties")
        n_good = int(good.sum())
        nref = (3 * N - 3) * n_good
        u = m["omega"] / D
        low = u < 0.1
        ul_low = low & self.ul
        retained = low & self.filtered
        nf = int(np.sum((u < 0.06) & self.filtered))
        info = dict(
            meta,
            n_is_total=P * Q,
            n_is_kept=n_good,
            n_nonconv=int(sum(h["conv"] == 0)),
            n_saddle=int(h["saddle"].sum()),
            fnorm_max=float(h["fnorm"][good].max()),
            p=p,
            K_born=KB,
            K=K,
            G=G,
            p_over_K=p / K,
            Z=mk("Z"),
            Z_act=mk("Z_act"),
            s_ghet=self.target,
            cT=T,
            cL=math.sqrt((K + 4 * G / 3) / rho),
            cD=D / (6 * math.pi**2 * rho) ** (1 / 3),
            wD=D,
            w0=w0,
            w0_over_wD=w0 / D,
            min_max_omega=wc,
            min_max_u=wc / D,
            n_modes_stored=int(len(u)),
            total_norm_modes=nref,
            n_ul_lt_10=int(ul_low.sum()),
            f_ul_lt_10=float(ul_low.sum() / nref),
            n_filtered_lt_06=nf,
            F_filtered_06_over_u5=nf / nref / 0.06**5,
            K_from_old=KB - (KB - old["K_before_correction"]) / 9,
            wD_shift_pct=100 * (D / old["wD"] - 1),
        )
        for klabel, mask in [("ul", ul_low), ("filtered", retained)]:
            info[klabel + "_median_kmax_top_lt_10"] = (
                float(np.median(m["kmax_top"][mask])) if mask.any() else None
            )
        self.stress(data / f"{name}_stress.csv.gz", info, h, good)
        self.info = info
        # Resample entire parent chains WITHIN N, preserving even zero-mode parents.
        # Use the same draws in overlapping frequency windows and both calibrations.
        rng = np.random.default_rng(np.random.SeedSequence([SEED, meta["seed"]]))
        self.weights = rng.multinomial(P, np.full(P, 1 / P), size=B)
        self.by_parent = []
        for pid in range(P):
            raw = m["omega"][self.filtered & (m["pid"] == pid) & (m["omega"] > 0)]
            freq = np.sort(raw)
            self.by_parent.append((freq, np.r_[0.0, np.cumsum(np.log(freq))]))

        def weighted(x):
            totals = np.bincount(h["pid"][good].astype(int), weights=x[good], minlength=P)
            return self.weights @ totals

        counts = weighted(np.ones(len(good)))
        self.resampled_D = debye(weighted(h["K"]) / counts, weighted(h["G"]) / counts, rho)
        require(wc > 0.1 * max(self.resampled_D), name + " insufficient bootstrap coverage")

    @staticmethod
    def stress(path, info, h, good):
        # These samples are the qid=0 quenches, separate from the mode fit.
        ps, ss = [], []
        particle_counts = np.zeros(info["n_parents"], dtype=int)
        with gzip.open(path, "rt") as f:
            rd = csv.reader(f)
            require(next(rd) == ["pid", "level", "abs_sxy"], "bad stress header")
            for pid, level, val in rd:
                if level == "pair":
                    ps.append(float(val))
                elif level == "particle":
                    particle_counts[int(pid)] += 1
                    ss.append(float(val))
                else:
                    raise ValueError(level)
        require(np.array_equal(particle_counts, info["N"] * good[h["qid"] == 0]), "stress parents")
        p = np.asarray(ps) / info["G"]
        t = np.asarray(ss) / info["G"]
        info.update(
            n_pairs_stats=len(p),
            n_particles_stats=len(t),
            frac_sxy_lt_1e_12G=float(np.mean(p < 1e-12)),
        )
        for level, x, lo, hi in [("pair", p, 1e-10, 1e-7), ("part", t, 1e-6, 1e-4)]:
            est = fit(x, lo, hi)
            info["alpha_" + level] = -est["s"] if est["s"] is not None else None
            info["n_" + level + "_stress_fit"] = est["n"]

    def bootstrap_stats(self, a, b, calibration):
        B = len(self.weights)
        d = self.resampled_D if calibration == "recalibrated" else self.scale[calibration]
        n, sumlog = np.zeros(B, dtype=np.int64), np.zeros(B)
        for mult, (x, prefix) in zip(self.weights.T, self.by_parent):
            i = np.searchsorted(x, a * d, side="left")
            j = np.searchsorted(x, b * d, side="right")
            n += mult * (j - i)
            sumlog += mult * (prefix[j] - prefix[i])
        return n, sumlog - n * np.log(b * d)


def boot(group, a, b, calibration):
    n, sz = map(
        lambda parts: np.sum(parts, axis=0),
        zip(*(ens.bootstrap_stats(a, b, calibration) for ens in group)),
    )
    keep = n >= MIN_MODES
    if keep.sum() < 2:
        raise ValueError("too few parent resamples")
    return from_means(sz[keep] / n[keep], a, b)


def window_fit(group, a, b, calibration):
    """Pool normalized individual modes. Never average fitted exponents or raw ω."""
    u = np.concatenate([e.m["omega"] / e.scale[calibration] for e in group])
    use = np.concatenate([e.filtered for e in group])
    f = fit(u[use], a, b, group[0].target)
    all_modes = fit(u, a, b)
    out = dict(
        lo=a,
        hi=b,
        n_unfilt=all_modes["n"],
        s_unfilt=all_modes["s"],
        n_eps1=f["n"],
        s_eps1=f["s"],
        ks=f["ks"],
    )
    out.update({k: v for k, v in f.items() if k.startswith(("LR_", "p_"))})
    draws = None
    if f["s"] is not None:
        draws = boot(group, a, b, calibration)
        fixed = interval(draws)
        out.update(se_eps1=fixed["se"], ci95=fixed["ci95"], n_boot=fixed["n_boot"])
        if calibration == "corrected":
            out["recalibrated_bootstrap"] = interval(boot(group, a, b, "recalibrated"))
    return out, draws


def fits(group, calibration):
    windows, draws = {}, {}
    for a, b in WINDOWS:
        key = tag(a, b)
        windows[key], draws[key] = window_fit(group, a, b, calibration)
    return windows, draws


def sensitivity(group):
    u = np.concatenate([e.m["omega"] / e.scale["corrected"] for e in group])
    npr = np.concatenate([e.meta["N"] * e.m["pr"] for e in group])
    top2 = np.concatenate([e.m["w1"] + e.m["w2"] for e in group])
    result = {}
    for a, b in ((0.0, 0.05), (0.02, 0.06), (0.02, 0.07), (0.03, 0.08)):
        result[tag(a, b)] = {
            name: fit(u[use], a, b)
            for name, use in [
                ("all", np.ones(len(u), bool)),
                ("NPR_gt_2", npr > 2),
                ("NPR_gt_6", npr > 6),
                ("NPR_gt_11", npr > 11),
                ("top2_lt_0.5", top2 < 0.5),
            ]
        }
    return result


def membership(group):
    """Count both entering and departing frequencies when changing the unit."""
    changes = {}
    for a, b in WINDOWS:
        counts = {"enter": 0, "leave": 0}
        for e in group:
            x = e.m["omega"][e.filtered]

            def inside(scale):
                u = x / e.scale[scale]
                return (a <= u) & (u <= b)

            old, new = inside("original"), inside("corrected")
            counts["enter"] += int(np.sum(new & ~old))
            counts["leave"] += int(np.sum(old & ~new))
        changes[tag(a, b)] = counts
    return changes


def drift(wins, draws, B):
    """Paired bootstrap of the change from the posted window to the second review window."""
    x, y = tag(0.02, 0.06), tag(0.03, 0.08)
    require(len(draws[x]) == len(draws[y]) == B, "unpaired resamples")
    return dict(delta_s=wins[y]["s_eps1"] - wins[x]["s_eps1"], **interval(draws[y] - draws[x]))


def audit_run(e):
    info, old = e.info, e.old
    out = dict(
        prefix=e.name,
        n_kept_difference=info["n_is_kept"] - old["n_is_kept"],
        n_pairs_difference=info["n_pairs_stats"] - old["n_pairs_stats"],
        delta_p=info["p"] - old["p"],
        delta_G=info["G"] - old["G"],
        delta_Z=info["Z"] - old["Z"],
        delta_K_vs_formula=info["K"] - info["K_from_old"],
        original_wD=old["wD"],
        corrected_wD=info["wD"],
        shift_percent=info["wD_shift_pct"],
        archived_n_ul_below_w0=old["n_ul_below_w0"],
        archived_f_ul_below_w0=old["n_ul_below_w0"] / ((3 * old["N"] - 3) * old["n_is_kept"]),
    )
    if "fits" in old:
        historical = info["original_windows"]
        out["max_abs_delta_n"] = max(
            abs(historical[w]["n_eps1"] - v["n"]) for w, v in old["fits"].items()
        )
        out["max_abs_delta_s"] = max(
            (
                abs(historical[w]["s_eps1"] - v["s"])
                for w, v in old["fits"].items()
                if historical[w]["s_eps1"] is not None
            ),
            default=None,
        )
    else:
        out.update(max_abs_delta_n=None, max_abs_delta_s=None)
    return out


def run_table(info):
    names = (
        "prefix",
        "pot",
        "N",
        "Tp",
        "rho",
        "kappa",
        "n_parents",
        "n_is_total",
        "n_is_kept",
        "n_saddle",
        "n_nonconv",
        "fnorm_max",
        "p",
        "K_born",
        "K",
        "G",
        "p_over_K",
        "Z",
        "Z_act",
        "wD",
        "w0",
        "w0_over_wD",
        "min_max_u",
        "n_modes_stored",
        "total_norm_modes",
        "n_ul_lt_10",
        "f_ul_lt_10",
        "n_filtered_lt_06",
        "F_filtered_06_over_u5",
        "s_ghet",
        "alpha_pair",
        "alpha_part",
        "frac_sxy_lt_1e_12G",
    )
    out = {key: info[key] for key in names}
    for a, b in ((0.02, 0.06), (0.02, 0.07), (0.03, 0.08), (0.05, 0.10)):
        f = info["window_summary"][tag(a, b)]
        for key in ("n_eps1", "s_eps1", "se_eps1", "s_unfilt"):
            out[f"{key}_{round(a * 100):02}_{round(b * 100):02}"] = f.get(key)
    return out


def pilot_checks(data):
    results = {}
    for n, count in [(256, 480), (1024, 256)]:
        comp = columns(data / f"pilot_{n}.csv.gz")
        require(len(comp["k"]) == count, "pilot sample count")
        result = dict(n=count)
        for v in ("omega", "pr"):
            result["max_abs_delta_" + v] = float(
                np.max(np.abs(comp[v + "_ref"] - comp[v + "_test"]))
            )
        results[str(n)] = result
    return results


def analyze(manifest, data, history, B):
    result = dict(
        seed=SEED,
        bootstrap_replicates=B,
        minimum_fit_count=MIN_MODES,
        runs=[],
        pooled_N256_N1024={},
        original_scale_pooled={},
        filter_sensitivity={},
        window_change={},
        membership_change={},
        audit=[],
        pilot=pilot_checks(data),
    )
    stored = {}
    for meta in manifest:
        name = meta["prefix"]
        e = Ensemble(meta, data, history["runs"][name], B)
        summary = e.info
        summary["window_summary"], _ = fits([e], "corrected")
        if meta["pot"] in POTS and meta["Tp"] == 0.10 and meta["rho"] == 1.0:
            summary["original_windows"], _ = fits([e], "original")
            stored.setdefault(meta["pot"], []).append(e)
        result["runs"].append(summary)
        result["audit"].append(audit_run(e))
        print(
            f"{name:21} n={summary['n_is_kept']:4} K={summary['K']:.6f} "
            f"p/K={summary['p_over_K']:.6f} wD={summary['wD']:.6f} "
            f"min(max u)={summary['min_max_u']:.4f}",
            flush=True,
        )
    for pot in POTS:
        group = sorted(stored[pot], key=lambda e: e.meta["N"])
        require([e.meta["N"] for e in group] == [256, 1024], pot + " size strata")
        require(
            all(
                e.meta["Tp"] == 0.10 and e.meta["rho"] == 1.0 and e.meta["pot"] == pot
                for e in group
            ),
            "only the designated stable runs enter the pool",
        )
        for scale, dest in [
            ("corrected", "pooled_N256_N1024"),
            ("original", "original_scale_pooled"),
        ]:
            wins, draws = fits(group, scale)
            result[dest][pot] = wins
            for key, f in wins.items():
                by_size = "window_summary" if scale == "corrected" else "original_windows"
                ns = [e.info[by_size][key]["n_eps1"] for e in group]
                require(sum(ns) == f["n_eps1"], "pooled count discrepancy")
                f.update(n256=ns[0], n1024=ns[1])
                print(
                    f"{pot:4} {scale:9} {key} {f['s_eps1']:.6f} +/- {f['se_eps1']:.5f} "
                    f"n={f['n_eps1']:4} p3={f['p_vs_3']:.4g} p4={f['p_vs_4']:.4g}"
                )
            if scale == "corrected":
                result["window_change"][pot] = drift(wins, draws, B)
        result["filter_sensitivity"][pot] = sensitivity(group)
        result["membership_change"][pot] = changes = membership(group)
        for key, counts in changes.items():
            require(
                result["pooled_N256_N1024"][pot][key]["n_eps1"]
                == result["original_scale_pooled"][pot][key]["n_eps1"]
                + counts["enter"]
                - counts["leave"],
                "frequency recalibration counts",
            )
    # The historical pool can also be reconstructed without access to mode tables.
    result["archive_comparison"] = []
    for f in repool(history):
        pot, key = f["pot"], tag(f["lo"], f["hi"])
        raw = result["original_scale_pooled"][pot][key]
        result["archive_comparison"].append(
            dict(
                pot=pot, window=key, delta_n=raw["n_eps1"] - f["n"], delta_s=raw["s_eps1"] - f["s"]
            )
        )
    return result


def save(result, out):
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    write_csv(out.with_name("summary_table.csv"), [run_table(r) for r in result["runs"]])
    write_csv(out.with_name("normalization_check.csv"), result["audit"])
    rows = []
    for scale, key in [("corrected", "pooled_N256_N1024"), ("original", "original_scale_pooled")]:
        for pot, entries in result[key].items():
            for f in entries.values():
                row = dict(scale=scale, pot=pot)
                row.update(
                    {k: v for k, v in f.items() if k not in ("ci95", "recalibrated_bootstrap")}
                )
                alt = f.get("recalibrated_bootstrap", {})
                row.update(
                    ci_low=f["ci95"][0],
                    ci_high=f["ci95"][1],
                    se_recalibrated=alt.get("se"),
                    ci_low_recalibrated=alt.get("ci95", [None, None])[0],
                    ci_high_recalibrated=alt.get("ci95", [None, None])[1],
                )
                rows.append(row)
    write_csv(out.with_name("pooled_fits.csv"), rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path, nargs="?", default=HERE / "manifest.json")
    p.add_argument("--data", type=Path, default=HERE / "data")
    p.add_argument("--out", type=Path, default=HERE / "summary.json")
    p.add_argument("--bootstrap", type=int, default=B)
    args = p.parse_args()
    manifest = json.loads(args.manifest.read_text())
    history = json.loads((HERE / "original_fits.json").read_text())
    save(analyze(manifest, args.data, history, args.bootstrap), args.out)


if __name__ == "__main__":
    main()
