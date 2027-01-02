#!/usr/bin/env python3
"""Recount the posted descriptors and analyze finite seeds and new trials.

Run without arguments from any directory. No raw MD run or network required.
Use export_and_analyze.py to produce the same tables plus the figures.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from math import isclose, isfinite, isnan
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
TABLES = DATA / "tables"

SYSTEMS = {
    "mW": dict(tag="mw_200", prefix="mw", T=200, upper=85, first_Q=4, final_Q=30, stages=[3, 4, 5, 6]),
    "ML-mW": dict(tag="mlmw_206t", prefix="mlmw", T=206, upper=85, first_Q=3, final_Q=25, stages=[4, 5, 6, 7, 8]),
}
SHOTS = [
    ("comm16_mw", "mW", 12, 40, 16),
    ("comm16_mlmw", "ML-mW", 10, 34, 16),
    ("comm20_mlmw_s8", "ML-mW", 16, 33, 32),
    ("dt_check_mw", "mW", 12, 40, 16),
]
MOTIFS = ("iso5", "ring", "qt08", "q12")


def check(test, msg):
    if not test:
        raise ValueError(msg)


def eq(x, y):
    return isclose(x, y, rel_tol=1e-10, abs_tol=1e-12)


def num(x):
    try:
        return int(x)
    except ValueError:
        try:
            return float(x)
        except ValueError:
            return x


def read_csv(filename):
    with (DATA / filename).open(newline="") as f:
        reader = csv.DictReader(f)
        rows = []
        for row in reader:
            check(None not in row and None not in row.values(), f"ragged {filename}")
            rows.append({k: num(v) for k, v in row.items()})
        return rows


def save_csv(name, rows):
    if not rows:
        raise ValueError(f"no data for {name}")
    TABLES.mkdir(exist_ok=True)
    with (TABLES / (name+".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def grouped(rows, key):
    by = defaultdict(list)
    for r in rows:
        by[key(r)].append(r)
    return by


def avg(v):
    return mean(v) if v else None


def legacy_integrity():
    manifest = json.loads((DATA / "archive_manifest.json").read_text())
    for name, entry in manifest["csv_projection"].items():
        path = DATA / name
        check(hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"], name)
        check(len(read_csv(path)) == entry["kept_rows"], name)
    # Verify the documented data inventory and the loss of event-level fields.
    check(all(not name.lower().endswith((".xyz", ".xtc", ".dcd", ".trr"))
              for name in manifest["files"]), "review trajectory inventory")
    for name, e in manifest["csv_projection"].items():
        if name.endswith("_stage_stats.csv"):
            check("esurf_iso5" in e["dropped"] and
                  not {"n_iso5_int", "n_iso5_core", "n_iso5"}.intersection(e["old_columns"]), name)
    # An algebraic witness. The archived mixed-ratio formula depends on
    # the strict total, but omits the broad total and the broad core count.
    N, core, shell, strict, hits = 1000, 20, 30, 440, 24
    b = N-core-shell
    old_inputs = ((N, core, shell, strict, hits),)*2
    corrected = []
    for total, core_hits in [(820, 4), (780, 4)]:
        outside = total-hits-core_hits
        check(0 <= core_hits <= core and strict <= outside <= b, "witness feasibility")
        corrected.append((hits/shell)/(outside/b))
    check(old_inputs[0] == old_inputs[1] and corrected[0] != corrected[1],
          "count witness")
    return dict(files=len(manifest["files"]), archived_csvs=len(manifest["csv_projection"]),
                proof="AUDIT.md", example_corrected=corrected)


def stage(r):
    return int(r["path"].split("_")[0][1:])


def archive_roots(model):
    """Successful trial index is the historical XYZ suffix (first 40 saved)."""
    tag = SYSTEMS[model]["tag"]
    rows = read_csv(f"ffs_{tag}_n1k_stage_stats.csv")
    by = grouped(rows, lambda r: r["stage"])
    ids, roots, index = {}, [], []
    for s, group in sorted(by.items()):
        if s > 1:
            for r in group:
                check(r["root"] == roots[r["parent"]], f"{model} stage {s} ancestry")
        roots = [r["root"] for r in group if r["succ"]]
        ids.update({f"s{s}_{i}.xyz": root for i, root in enumerate(roots)})
        index.append(dict(model=model, stage=s, retained_rows=len(group), successes=len(roots),
                          trial_roots=len({r["root"] for r in group})))
    return ids, index


def bounds(r, upper):
    """Outer bounds for the exact-ring label E, using archived snapshot totals."""
    c, s = r["n_I1_max"], r["n_shell_I1"]
    b = 1000-c-s
    if not (5 <= c < upper and s > 0 and b > 20):
        return None
    z = r["n_I0_ring_int"]
    rest = r["n_I0_ring"]-z
    low_hits, high_hits = max(0, rest-c), min(rest, b)
    check(0 < low_hits <= high_hits and 0 <= z <= s, "invalid ring counts")
    return (z/s)/(high_hits/b), (z/s)/(low_hits/b)


def snap_counts(rows, upper):
    e = [bound for r in rows if (bound := bounds(r, upper)) is not None]
    return dict(n=len(rows), mean_Qmax=mean(r["n_Q12_max"] for r in rows),
                mean_Imax=mean(r["n_I1_max"] for r in rows),
                n_inQ_ge1=sum(r["n_I0_Q12_in_maxQ12"] >= 1 for r in rows),
                n_inQ_ge2=sum(r["n_I0_Q12_in_maxQ12"] >= 2 for r in rows),
                n_inQ_ge4=sum(r["n_I0_Q12_in_maxQ12"] >= 4 for r in rows),
                **{f"c0_ge{j}": sum(r["n_c0_Q12_max"] >= j for r in rows)
                   for j in (1, 2, 3, 4, 6, 12)},
                c0_max=max(r["n_c0_Q12_max"] for r in rows),
                n_shell_eligible=len(e), ring_E_lower=avg([v[0] for v in e]),
                ring_E_upper=avg([v[1] for v in e]))


def archive_snapshots():
    summary, table, shots, root_table, provenance, sens, bg = {}, [], {}, [], [], [], []
    limits = []
    sources = {"mW": ["an_mw_200.csv", "an_mw_200_s6.csv"],
               "ML-mW": ["an_mlmw_206t.csv", "sens_mlmw_s7_3.5.csv", "an_mlmw_206t_s8.csv"]}
    for model, m in SYSTEMS.items():
        rows = read_csv(f"snaps_{m['tag']}_all.csv")
        lookup = {r["path"]: r for r in rows}
        orig = [r for fn in sources[model] for r in read_csv(fn)]
        check(len(lookup) == len(rows) == len(orig) and
              all(r == lookup[r["path"]] for r in orig), f"{model} snapshot sources")
        ids, history = archive_roots(model)
        root_table.extend(history)
        shots[model] = (lookup, ids)
        for upper in (m["final_Q"],m["upper"],1000):
            x = snap_counts(rows,upper)
            limits.append(dict(model=model, upper_exclusive=upper, largest_core=max(r["n_I1_max"] for r in rows),
                               eligible=x["n_shell_eligible"], lower=x["ring_E_lower"], upper=x["ring_E_upper"]))
        for r in rows:
            check(r["n_Ic"]+r["n_Ih"] == r["n_I1_max"], r["path"])
            check(r["n_c0_Q12_max"] <= r["n_I0_Q12"], r["path"])
            check(r["n_I0_Q12_in_maxQ12"] <= min(r["n_Q12_max"], r["n_I0_Q12"]), r["path"])
            lohi = bounds(r, m["upper"])
            provenance.append(dict(model=model, key=r["path"], root=ids.get(r["path"]),
                                   eligible=int(lohi is not None),
                                   ring_E_lower=lohi[0] if lohi else None,
                                   ring_E_upper=lohi[1] if lohi else None))
        groups = grouped(rows, stage)
        check(sorted(groups) == m["stages"], "missing snapshot stage")
        for s, g in sorted(groups.items()):
            roots = [ids[r["path"]] for r in g if r["path"] in ids]
            table.append(dict(model=model, stage=s, known_roots=len(set(roots)),
                              unknown_roots=len(g)-len(roots), **snap_counts(g, m["upper"])))
        summary[model] = snap_counts(rows, m["upper"])
        summary[model]["c0_ge4_keys"] = [r["path"] for r in rows if r["n_c0_Q12_max"] >= 4]
        for p in sorted(DATA.glob("sens_mw_*.csv" if model == "mW" else "sens_mlmw_s7_*.csv")):
            s = 5 if model == "mW" else 7
            g = [r for r in read_csv(p.name) if stage(r) == s]
            check({r["path"] for r in g} == {r["path"] for r in groups[s]}, p.name)
            if model == "mW":
                cut, q = p.stem.split("_")[-2:]
            else:
                cut, q = p.stem.split("_")[-1], "13"
            if (cut, q) == ("3.5", "13"):
                check(all(r == lookup[r["path"]] for r in g), p.name)
            counts = snap_counts(g, m["upper"])
            sens.append(dict(model=model, stage=s, r=float(cut), qmin=int(q), n=len(g),
                             mean_Qmax=counts["mean_Qmax"], inQ_ge1=counts["n_inQ_ge1"],
                             c0_max=counts["c0_max"]))
        a = read_csv(f"ffs_{m['tag']}_n1k_bg_segs.csv")
        bg.append(dict(model=model, segments=len(a), observations=sum(r["n_obs"] for r in a),
                       mean_f_ring=mean(r["f_i0_ring"] for r in a),
                       mean_f_q12_ring=mean(r["f_i0_q12"] for r in a),
                       max_c_ring=max(r["max_c0_ring"] for r in a)))
    save_csv("archive_stages", root_table)
    save_csv("snapshot_index", provenance)
    save_csv("snapshots", table)
    save_csv("archive_sensitivity", sens)
    save_csv("snapshot_core_limit", limits)
    save_csv("archive_background", bg)
    return dict(total=summary, by_stage=table, backgrounds=bg, sensitivity=sens, core_limits=limits), shots


def shoot_counts(rows):
    a, b, u = [sum(r[k] for r in rows) for k in ("toA", "toB", "undec")]
    d = a+b
    means = [r["toB"]/(r["toB"]+r["toA"]) for r in rows if r["toB"]+r["toA"]]
    return dict(starts=len(rows), toA=a, toB=b, undec=u, decided=d,
                decided_fraction=b/d if d else None,
                equal_start_mean=avg(means),
                all_low=b/(d+u), all_high=(b+u)/(d+u),
                mean_Qmax=mean(r["n_Q12_max"] for r in rows),
                mean_Imax=mean(r["n_I1"] for r in rows))


def archive_shooting(lookup_ids):
    table, sets, by_start = [], {}, []
    observed = {}
    for label, model, a, b, nshots in SHOTS:
        lookup, ids = lookup_ids[model]
        rows = read_csv(label+"_committor.csv")
        ok, excluded = [], []
        for r in rows:
            x = r["path"]
            orig = {k.lower(): v for k, v in lookup[x].items()}
            for k, v in r.items():
                if k not in ("toA", "toB", "undec", "pB", "pB_se"):
                    target = {"n_I1": "n_I1_max", "n_i0_q12_in_maxq": "n_I0_Q12_in_maxQ12"}.get(k, k)
                    check(v == orig[target.lower()], f"start mismatch {label} {x} {k}")
            check(r["toA"]+r["toB"]+r["undec"] == nshots, x)
            check(abs(r["pB"] - r["toB"]/(r["toB"]+r["toA"])) < 1e-6, x)
            keep = a < r["n_Q12_max"] < b
            (ok if keep else excluded).append(r)
            by_start.append(dict(series=label, model=model, key=x, root=ids.get(x),
                                 in_window=int(keep), Qmax=r["n_Q12_max"], Imax=r["n_I1"],
                                 inQ=r["n_i0_q12_in_maxq"], A=r["toA"], B=r["toB"],
                                 undec=r["undec"]))
        roots = Counter(ids.get(r["path"]) for r in ok)
        unknown = roots.pop(None, 0)
        allroots = Counter(ids.get(r["path"]) for r in rows)
        observed[label] = {r["path"] for r in rows}
        s = dict(model=model, lower=a, upper=b, total_starts=len(rows),
                 known_roots=dict(roots), unknown=unknown, all_root18=allroots[18],
                 outside_window=excluded)
        for present in (0, 1):
            group = [r for r in ok if int(r["n_i0_q12_in_maxq"]>0) == present]
            stats = shoot_counts(group)
            table.append(dict(series=label, model=model, A=a, B=b, inQ_positive=present, **stats))
            s["positive" if present else "zero"] = stats
        s["raw_all_zero"] = shoot_counts([r for r in rows if r["n_i0_q12_in_maxq"]==0])
        sets[label] = s
    sets["shared_ML_starts"] = sorted(observed["comm16_mlmw"] & observed["comm20_mlmw_s8"])
    save_csv("shooting", table)
    save_csv("shooting_starts", by_start)
    return sets


def archive_summary():
    inv = legacy_integrity()
    snap, ids = archive_snapshots()
    return dict(inventory=inv, snapshots=snap, shooting=archive_shooting(ids))


def frame_check(row):
    """Check disjointness and ranges of the new integer event records."""
    for key in ("N", *MOTIFS):
        terms = [row[key+r] for r in ("_core", "_shell", "_outside")]
        check(all(isinstance(x, int) and x >= 0 for x in terms), "invalid regional count")
        check(sum(terms) == row[key], f"{key} does not partition")
    for suffix in ("", "_core", "_shell", "_outside"):
        check(row["iso5"+suffix]+row["ring"+suffix] <= row["N"+suffix], "overlapping motifs")
        check(row["q12"+suffix] <= row["ring"+suffix], "joint flag outside rings")
        check(row["qt08"+suffix] <= row["ring"+suffix], "qt08 outside rings")
    check(row["c0"] <= min(row["q12"], row["Qmax"]), "oversized component")


def frame_E(row, motif, upper):
    if not (5 <= row["N_core"] < upper and row["N_shell"] > 0 and
            row["N_outside"] > 20 and row[motif+"_outside"] > 0):
        return None
    return (row[motif+"_shell"]*row["N_outside"]) / (row["N_shell"]*row[motif+"_outside"])


def compare_ratio(value, code):
    check((value is None and isnan(code)) or (value is not None and eq(value, code)),
          f"reference {value}, engine {code}")


def recall_summary(g):
    sites = sum(r["n"] for r in g)
    first = SYSTEMS[g[0]["model"]]["first_Q"]
    high = [r for r in g if 25*r["kept"] >= 24*r["bonds"]]
    def total(k):
        return sum(r[k] for r in g)
    def maxof(k):
        return max(r[k] for r in g)
    correct = {"I0": "hit_I0Q", "I0_on_Ic": "hit_I0Q", "Ic": "hit_Ic", "Ih": "hit_Ih"}
    label = correct[g[0]["phase"]]
    return dict(inserts=len(g), sites=sites, Q_hits=total("hit_Q"), Q_recall=total("hit_Q")/sites,
                Qmax_hits=total("hit_Qmax"), Qmax_recall=total("hit_Qmax")/sites,
                phase_label=label, phase_hits=total(label), phase_recall=total(label)/sites,
                ring_hits=total("hit_ring"), joint_hits=total("hit_I0Q"),
                I_hits=total("hit_Ic")+total("hit_Ih"),
                joint_seed_component_max=maxof("cc_I0Q"),
                joint_seed_component_ge4=sum(r["cc_I0Q"]>=4 for r in g),
                joint_box_component_max=maxof("c0"),
                joint_box_component_ge4=sum(r["c0"]>=4 for r in g),
                largest_Q_seed_mean=mean(r["cc_Q"] for r in g),
                first_Q=first, target_Q_ge_first=sum(r["cc_Q"]>=first for r in g),
                box_Q_ge_first=sum(r["Qmax"]>=first for r in g),
                bonds=total("bonds"), kept=total("kept"),
                fraction_kept=total("kept")/total("bonds"),
                min_fraction_kept=min(r["kept"]/r["bonds"] for r in g),
                cross=total("cross"), kept_cross=total("kept_cross"),
                min_contacts=min(r["contacts"] for r in g),
                anchor_sites=total("m"), anchor_Q_hits=total("anchor_Q"),
                anchor_I_hits=total("anchor_I"),
                anchor_Imax_hits=total("anchor_Imax"),
                high_retention_inserts=len(high),
                high_retention_sites=sum(r["n"] for r in high),
                high_retention_joint_hits=sum(r["hit_I0Q"] for r in high),
                high_retention_cc_max=max((r["cc_I0Q"] for r in high),default=None))


def controls_summary():
    rows = read_csv("controls/seed_frames.csv")
    index = {r["key"]: r for r in rows}
    check(len(index) == len(rows), "duplicate seed key")
    for r in rows:
        frame_check(r)
        check(r["N"] == 1000, "control size")
        for motif in ("iso5", "ring"):
            compare_ratio(frame_E(r, motif, r["N"]), r["esurf_"+motif])
        if r["state"] == "bath":
            check(r["n"] == r["m"] == 0, "bad bath")
            continue
        n = r["n"]
        check(r["hit_Qmax"] <= r["hit_Q"] <= n and
              r["hit_Imax"] <= r["hit_Ic"]+r["hit_Ih"] <= n and
              r["cc_I0Q"] <= min(r["hit_I0Q"], r["c0"], r["cc_Q"]) and
              r["hit_I0Q"] <= min(r["hit_Q"], r["hit_ring"]), r["key"])
        check(0 <= r["kept"] <= r["bonds"] and r["bonds"] >= n-1 and
              0 <= r["kept_cross"] <= min(r["contacts"], r["cross"]), r["key"])
        check(0 <= r["anchor_Q"] <= r["m"] and
              0 <= r["anchor_Imax"] <= r["anchor_I"] <= r["m"], r["key"])
        check((r["m"] == 64 and r["cross"] >= 3) if r["phase"] == "I0_on_Ic"
              else r["m"] == r["cross"] == 0, "cap contact")
        match = index[r["key"].rsplit("_", 1)[0]+"_held"]
        check(r["bonds"] == match["bonds"] == match["kept"] and
              r["cross"] == match["cross"] == match["kept_cross"], r["key"])
    seeds = [r for r in rows if r["state"] != "bath"]
    grouped_seeds = grouped(seeds, lambda r: (r["model"], r["phase"], r["n"], r["state"]))
    table, pooled, baths, si = [], [], [], []
    for model in SYSTEMS:
        bath = [r for r in rows if r["model"] == model and r["state"] == "bath"]
        check(len(bath) == 3, "expected three baths")
        baths.append(dict(model=model, boxes=len(bath), iso5=mean(r["iso5"] for r in bath),
                          ring=mean(r["ring"] for r in bath),
                          q12_ring=mean(r["q12"] for r in bath)))
        for p in ("I0", "Ic", "Ih", "I0_on_Ic"):
            for state in ("held", "free"):
                sub = []
                for n in (12, 20, 30, 40, 80):
                    g = grouped_seeds[model, p, n, state]
                    check(len(g)==3 and {r["rep"] for r in g} == set(range(3)), "seed replicates")
                    table.append(dict(model=model, phase=p, n=n, state=state, **recall_summary(g)))
                    if 20 <= n <= 40:
                        sub += g
                pooled.append(dict(model=model, phase=p, sizes="20/30/40", state=state,
                                   **recall_summary(sub)))
        for state in ("held", "free"):
            # Anchor-free Ic/Ih test. Require majority overlap of the detected
            # core with the inserted ice-I seed, in addition to geometric eligibility.
            sel = [r for r in seeds if r["model"] == model and r["phase"] in ("Ic", "Ih")
                   and r["state"] == state and r["n"] in (20, 30, 40)]
            g = [r for r in sel if r["hit_Imax"]*2 > r["N_core"] and
                 frame_E(r, "iso5", 1000) is not None]
            e = [frame_E(r, "iso5", 1000) for r in g]
            si.append(dict(model=model, state=state, considered=len(sel), eligible=len(g),
                           iso5_mean=avg(e), iso5_min=min(e) if e else None,
                           iso5_max=max(e) if e else None))
    check(len(seeds) == sum(r["inserts"] for r in table), "unknown seed row")
    save_csv("seed_recall", table)
    save_csv("seed_20_40", pooled)
    save_csv("seed_surface", si)
    save_csv("control_baths", baths)
    return dict(frames=len(rows), baths=baths, by_size=table, pooled_20_40=pooled, iceI_shell=si)


def trial_check(row, frames, upper):
    """Recompute a replayed segment, including undefined-ratio handling."""
    check(len(frames)==row["n_obs"], "length mismatch")
    check(all(f["root"]==row["root"] and f["obs"]==j for j,f in enumerate(frames)),
          "frame ancestry or indexing")
    eg = [f for f in frames if 5 <= f["N_core"] < upper and f["N_shell"] > 0
          and f["N_outside"] > 20]
    check(len(eg)==row["n_esurf_obs"], "geometric eligibility mismatch")
    check(max(f["c0"] for f in frames)==row["max_c0_q12"], "joint maximum")
    for motif in MOTIFS:
        e = [v for f in frames if (v := frame_E(f,motif,upper)) is not None]
        compare_ratio(avg(e), row["esurf_"+motif])
        check(len(e)==row["n_esurf_"+motif], "denominator count mismatch")
        if motif != "iso5":
            check(max((f[motif+"_shell"] for f in eg),default=0)==row["max_i0_"+motif+"_int"],
                  "shell maximum")
    return eg


def sample_error(values, population):
    """Without-replacement standard error conditional on the finite table."""
    n = len(values)
    if n==population:
        return 0.
    if n<2:
        return None
    m = mean(values)
    return ((1-n/population)*sum((x-m)**2 for x in values)/(n*(n-1)))**.5


def stage_surface(est, population, frames, motif, upper):
    values = [r["esurf_"+motif] for r in est]
    check(len(values)>0 and all(map(isfinite, values)), "invalid sampled trial")
    check(all(frame_E(f, motif, upper) is not None for f in frames),
          "empty reference on a summarized frame")
    shell_hits = sum(f[motif+"_shell"] for f in frames)
    shell_sites = sum(f["N_shell"] for f in frames)
    out_hits = sum(f[motif+"_outside"] for f in frames)
    out_sites = sum(f["N_outside"] for f in frames)
    by_root = grouped(est,lambda r:r["root"])
    den = len(frames)
    return {motif+"_"+k:v for k,v in dict(
        E=mean(values), design_se=sample_error(values,population),
        equal_frame=sum(frame_E(f, motif, upper) for f in frames)/den,
        equal_root=mean(mean(r["esurf_"+motif] for r in g) for g in by_root.values()),
        shell_hits=shell_hits, shell_sites=shell_sites,
        outside_hits=out_hits, outside_sites=out_sites,
        site_ratio=(shell_hits/shell_sites)/(out_hits/out_sites)).items()}


def replay_summary():
    from replay import plan
    table, inventory, backgrounds = [], {}, []
    coverage_rows, prefixes, lineages = [], [], []
    for model,m in SYSTEMS.items():
        folder = DATA/"replay"/m["prefix"]
        design = json.loads((folder/"design.json").read_text())
        check(model==design["model"] and design["rng_offset"]==20261226, "wrong design")
        upper = design["core_limit"]
        limit = design.get("through_root")
        check(limit is None or design["depth"] is None, "hybrid selection")
        expected = plan(model,design["depth"],limit)
        replay = read_csv(folder/"stage_stats.csv")
        frames = read_csv(folder/"frames.csv")
        by_trial = grouped(frames,lambda r:(r["stage"],r["trial"]))
        check(len(expected)==len(replay)==len(by_trial), "missing replay segment")
        for frame in frames:
            frame_check(frame)
        selected_frames = defaultdict(list)
        for r,(key,select,_,archived) in zip(replay,expected):
            check((r["stage"],r["trial"])==key and r["selected"]==select, "sampling mismatch")
            for k,v in archived.items():
                check(r[k]==v,f"historical mismatch {model} {key} {k}")
            eg = trial_check(r,by_trial[key],upper)
            if select:
                selected_frames[r["stage"]].extend(eg)
        old = read_csv(f"ffs_{m['tag']}_n1k_stage_stats.csv")
        archive = grouped(old,lambda r:r["stage"])
        recovered = grouped(replay,lambda r:r["stage"])
        domain = [r for r in old if limit is None or r["root"] <= limit]
        check({r["stage"] for r in domain}==set(recovered), "incomplete stage coverage")
        # Reproduce smaller prefixes of the same shuffled lists. These are
        # overlapping samples from one archive, not additional MD runs.
        if limit is None and (design["depth"] is not None or model == "ML-mW"):
            lookup = {(r["stage"], r["trial"]):r for r in replay if r["selected"]}
            depths = (sorted(set(range(2,design["depth"]+1,2)) | {design["depth"]})
                      if design["depth"] is not None else [2, 4, 6, 8, 10])
            for d in depths:
                members = [lookup[key] for key,sel,_,_ in plan(model,d) if sel]
                for stage_id,g in grouped(members,lambda r:r["stage"]).items():
                    values = [r["esurf_iso5"] for r in g]
                    population = sum(r["n_esurf_obs"]>0 for r in archive[stage_id])
                    prefixes.append(dict(model=model,depth=d,stage=stage_id,sampled=len(g),
                                         eligible=population,roots=len({r["root"] for r in g}),
                                         iso5_E=mean(values),iso5_design_se=sample_error(values,population)))
        for stage_id, cohort in archive.items():
            rec = recovered.get(stage_id, [])
            coverage_rows.append(dict(model=model,stage=stage_id,retained=len(cohort),
                                      retained_eligible=sum(x["n_esurf_obs"]>0 for x in cohort),
                                      replayed=len(rec),used=sum(x["selected"] for x in rec),
                                      used_frames=len(selected_frames[stage_id])))
        for stage_id, g in recovered.items():
            draw = [r for r in g if r["selected"]]
            selected = selected_frames[stage_id]
            total_eligible = sum(r["n_esurf_obs"]>0 for r in archive[stage_id])
            eligible = sum(r["n_esurf_obs"]>0 for r in domain if r["stage"]==stage_id)
            if limit is not None:
                check(eligible==len(draw),"missing segment from restricted set")
            if not draw:
                continue
            table.append(dict(model=model,stage=stage_id,retained=len(archive[stage_id]),
                              eligible=total_eligible, in_scope=eligible, replayed=len(g), sampled=len(draw),
                              sampled_successes=sum(r["succ"] for r in draw),
                              roots=len({r["root"] for r in draw}), valid_frames=len(selected),
                              **stage_surface(draw,eligible,selected,"iso5",upper),
                              **stage_surface(draw,eligible,selected,"ring",upper)))
            if limit is not None:
                for motif in ("iso5","ring"):
                    table[-1][motif+"_design_se"] = None  # no random draw across roots
        if limit is None and design["depth"] is None:
            max_s = max(recovered)
            succ_by_s = {s: [r for r in recovered[s] if r["succ"]] for s in recovered}
            l_iso, l_ring, l_c0, l_pre, l_roots = [], [], [], [], set()
            for end_row in succ_by_s[max_s]:
                chain, cur = [], end_row
                for s in range(max_s, 0, -1):
                    chain.append(cur)
                    if s > 1:
                        cur = succ_by_s[s-1][cur["parent"]]
                l_roots.add(end_row["root"])
                l_c0.append(max(r["max_c0_q12"] for r in chain))
                l_pre.append(max(r["max_c0_q12_pre"] for r in chain))
                pf = [f for r in chain for f in by_trial[(r["stage"], r["trial"])]]
                ei = [v for f in pf if (v := frame_E(f, "iso5", upper)) is not None]
                er = [v for f in pf if (v := frame_E(f, "ring", upper)) is not None]
                if ei:
                    l_iso.append(mean(ei))
                if er:
                    l_ring.append(mean(er))
            n_p = len(succ_by_s[max_s])
            lineages.append(dict(
                model=model, final_stage=max_s, paths=n_p, roots=len(l_roots),
                c0_ge1=sum(x>=1 for x in l_c0), c0_ge2=sum(x>=2 for x in l_c0),
                c0_ge4=sum(x>=4 for x in l_c0), c0_max=max(l_c0),
                pre_c0_ge1=sum(x>=1 for x in l_pre),
                iso5_E_mean=avg(l_iso), iso5_E_min=min(l_iso) if l_iso else None,
                iso5_E_max=max(l_iso) if l_iso else None, ring_E_mean=avg(l_ring)))
        bg = read_csv(folder/"background.csv")
        for f in bg:
            frame_check(f)
        b_segments = grouped(bg,lambda r:r["segment"])
        oldbg = read_csv(f"ffs_{m['tag']}_n1k_bg_segs.csv")
        check(len(b_segments)<=len(oldbg), "unmatched background")
        for j, group in b_segments.items():
            check(len(group)==oldbg[j]["n_obs"],"background duration")
            check([f["obs"] for f in group] == list(range(len(group))), "background ordering")
            for k,oldkey in [("ring","f_i0_ring"),("q12","f_i0_q12"),("qt08","f_i0_qt08")]:
                avg_frac = mean(f[k]/f["N"] for f in group)
                check(isclose(avg_frac,oldbg[j][oldkey],abs_tol=5.1e-7),"background label mismatch")
            check(max(f["Qmax"] for f in group)==oldbg[j]["max_q12"], "background Qmax")
            check(max(f["c0"] for f in group)==oldbg[j]["max_c0_q12"], "background c0")
            check(max(f["N_core"] for f in group)==oldbg[j]["max_i1"], "background core")
            backgrounds.append(dict(model=model,segment=j,n_obs=len(group),
                                    f_iso5=mean(f["iso5"]/f["N"] for f in group)))
        scope = ("All retained segments descending from the indicated early crossings only. "
                 "No extrapolation to other roots." if limit is not None else
                 "Complete census of all retained archived segments (all eligible trials included)."
                 if design["depth"] is None else
                 "All eligible retained S1 trials and simple random samples within later stages.")
        inventory[model] = dict(sampling=scope,
                                archived_segments=len(old), replayed_segments=len(replay),
                                eligible_trials=sum(r["n_esurf_obs"]>0 for r in old),
                                scope_eligible=sum(r["n_esurf_obs"]>0 for r in domain),
                                scope_roots=sorted(set(r["root"] for r in domain)),
                                sampled_trials=sum(r["selected"] for r in replay),
                                frames=len(frames), sampled_eligible_frames=sum(map(len,selected_frames.values())),
                                largest_core_replayed=max(f["N_core"] for f in frames),
                                background_segments=len(b_segments),
                                background_fraction_iso5=avg([b["f_iso5"] for b in backgrounds
                                                              if b["model"]==model]),
                                design=design)
    save_csv("corrected_surface",table)
    save_csv("corrected_background",backgrounds)
    save_csv("replay_coverage",coverage_rows)
    if prefixes:
        save_csv("sampling_sensitivity",prefixes)
    if lineages:
        save_csv("replay_lineages",lineages)
    return dict(coverage=inventory, by_stage=table, lineages=lineages)


def result(s):
    """Keep the public record tied to the recomputed numerical tables."""
    snap = s["archive"]["snapshots"]["total"]
    ctrls = s["controls"]["pooled_20_40"]
    surf = s["replay"]["by_stage"]
    primary = {r["model"]: r for r in surf
               if (r["model"],r["stage"]) in [("mW",5), ("ML-mW",7)]}
    systems = {}
    for model, setup in SYSTEMS.items():
        old = snap[model]
        ctrl = {r["phase"]:r for r in ctrls if r["model"]==model and r["state"]=="held"}
        fields = ["stage","eligible","in_scope","sampled","sampled_successes","roots","valid_frames",
                  "iso5_E","iso5_design_se","ring_E"]
        systems[model] = dict(
            temperature_K=setup["T"], N=1000, pressure_target_bar=1,
            archive={k: old[k] for k in ("n","n_inQ_ge1","c0_ge4","c0_ge6","c0_max",
                                         "n_shell_eligible","ring_E_lower","ring_E_upper")},
            held_20_30_40_sites={k:{x:g[x] for x in ("inserts","sites","Q_hits","phase_label",
                                                       "phase_hits","joint_hits","joint_seed_component_max",
                                                       "first_Q","target_Q_ge_first","box_Q_ge_first")}
                                 for k,g in ctrl.items()},
            coverage=s["replay"]["coverage"][model],
            corrected_stage_example={k:primary[model][k] for k in fields})
    def _trial_note(model):
        d = s["replay"]["coverage"][model]["design"]
        row = primary[model]
        if d.get("through_root") is not None:
            return f"{row['sampled']} trials from early crossings"
        if d.get("depth") is None:
            return f"all {row['sampled']} eligible trials"
        return f"{row['sampled']} sampled trials"
    all_census = all(s["replay"]["coverage"][m]["design"].get("depth") is None and
                     s["replay"]["coverage"][m]["design"].get("through_root") is None
                     for m in SYSTEMS)
    return dict(
        title="Ice-0 labels in mW and ML-mW snapshots — the counts do not exclude small ice-0 nuclei",
        verdict="partial",
        claim=("The counts do not exclude small ice-0 nuclei. At a target pressure of 1 bar, a connected "
               "group of at least four joint ring and Q12 labels occurred in "
               f"{snap['mW']['c0_ge4']}/{snap['mW']['n']} mW configurations at 200 K and "
               f"{snap['ML-mW']['c0_ge4']}/{snap['ML-mW']['n']} ML-mW configurations at 206 K. "
               "Finite ice-0 inserts can evade the detector and the sampling coordinate. These observations "
               "describe selected snapshots only."),
        systems=systems,
        correction=("One mixed five-ring mask is used in the core, shell and outside. The corrected ratio "
                    "compares the shell fraction with the fraction outside both core and shell. "
                    "The earlier mixed-motif enrichment claim is withdrawn. In the "
                    + ("full replay census" if all_census else "replay sample") + " the "
                    f"trial-mean ratios are {primary['mW']['iso5_E']:.3f} at mW S5 "
                    f"({_trial_note('mW')}) and "
                    f"{primary['ML-mW']['iso5_E']:.3f} at ML-mW S7 "
                    f"({_trial_note('ML-mW')})."),
        shooting="The short-window outcomes concern a Q12 milestone. They do not establish the sign or size of an effect of ice 0 on freezing.",
        still_open=("The fraction of reactive paths reaching ice I that visit an extended ice-0 nucleus "
                    "or form an ordered ice-0 layer, and the effect on commitment, remain open even in "
                    "these two coarse-grained models. No inference for atomistic or ab initio water."),
        closest_prior_result=("Leoni et al. (https://arxiv.org/abs/1907.05465) studied mW cluster energetics "
                              "and grain boundaries. Piaggi et al. (https://arxiv.org/abs/2203.01376) "
                              "estimated nucleation rates from seeded simulations in another model."),
        searches=["Prior record and peer review for PC-002220","Leoni et al. Q12 criterion",
                  "Chan et al. mW and ML-mW parameters and melting points","GenIce2 ice0.py coordinates"],
        verification=("analyze_ice0.py checks the archive, observed counts, frame partitions and trial "
                      "averages. controls.py remeasures seeds from saved coordinates. reference.py independently "
                      "rebuilds local labels on representative coordinates. See README.md and AUDIT.md."),
        weakest_step=("Limited finite-seed recall and possible coordinate-dependent selection. "
                      + ("" if all_census else "The retrospective sample covers part of the retained trials. ")
                      + "Stage records end early, ancestry is shared, and the shooting boundaries have no "
                      "demonstrated equivalence to liquid and product basins."))


def summary():
    s = dict(archive=archive_summary(), controls=controls_summary(), replay=replay_summary())
    (DATA/"summary_pc002220.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
    (HERE/"result.json").write_text(json.dumps(result(s),indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    for model in SYSTEMS:
        r = s["archive"]["snapshots"]["total"][model]
        a = s["replay"]["coverage"][model]
        print(f"{model}  {r['c0_ge4']}/{r['n']} archival snapshots with c0 >= 4, "
              f"{a['replayed_segments']} replayed segments, "
              f"{a['sampled_trials']} draws, {a['sampled_eligible_frames']} eligible frames")
    return s


if __name__=="__main__":
    summary()
