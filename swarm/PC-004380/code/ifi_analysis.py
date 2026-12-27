"""Paired numerical precision for the review of PC-004380.

Inputs are independently randomized integration batches, not individual events.
Never combine different soft cutoffs or the reviewer's external rerun. Old sample
statistics are retained separately to audit the change in the ratios.
"""
from pathlib import Path
import json
import math

import numpy as np

from ew_params import MZ, GZ, ALPHA_0, ALPHA_S_MZ

FLAVORS = ("mu", "b", "c")
SCHEMES = ["CEEX2", "CEEX2_noIFI", "CEEX2_noFSR"]
S4 = "S4_hf_tag"
V99 = "V_0.99"
CUTS = ("S0_incl", "S1_had_loose", "S2_lep_med", "S3_tight_bare",
        "S3_tight_dress05", S4, "S4b_hf_isoveto")
COMPARISONS = {s: (s, s) for s in CUTS[:-1]}
COMPARISONS.update(realistic_S4_vs_S2=(S4, "S2_lep_med"),
                   realistic_S4_vs_S3bare=(S4, "S3_tight_bare"))
B_REPS = 50000
B_SEED = 43802026

# Frozen superseded ratios from prior rounds for audit traceability only.
PRIOR_ROUND0_RATIOS = {
    "S0_incl": {"b": 1.007102800782, "c": 0.973239728888},
    "S1_had_loose": {"b": 1.073094753505, "c": 1.377649349880},
    "S2_lep_med": {"b": 0.800066072675, "c": 1.482252673597},
    "S3_tight_bare": {"b": 0.569124670780, "c": 1.074624499761},
    "S3_tight_dress05": {"b": 0.612514581558, "c": 1.154319239958},
    "S4_hf_tag": {"b": 1.319542943062, "c": 2.183171359904},
    "realistic_S4_vs_S2": {"b": 0.765741992605, "c": 1.266912908080},
    "realistic_S4_vs_S3bare": {"b": 0.460821585321, "c": 0.762424968727},
}
PRIOR_ROUND1_RATIOS = {
    "S0_incl": {"b": 0.876457517637, "c": 0.629707884865},
    "S1_had_loose": {"b": 1.485260189338, "c": 1.171336461088},
    "S2_lep_med": {"b": 1.086618572559, "c": 0.926791429133},
    "S3_tight_bare": {"b": 0.763823465826, "c": 0.798850904943},
    "S3_tight_dress05": {"b": 0.868717535075, "c": 0.900920841054},
    "S4_hf_tag": {"b": 1.083532813319, "c": 0.966344064607},
    "realistic_S4_vs_S2": {"b": 1.004409525070, "c": 0.895778301364},
    "realistic_S4_vs_S3bare": {"b": 0.613656526186, "c": 0.547286925230},
}
HISTORICAL_REFERENCE = {
    "round0_posted": {
        "u_AFB_b_S4": 6.20e-5, "u_AFB_c_S4": 1.03e-4, "u_AFB_mu_S4": 4.70e-5,
        "S4_ratio_b": 1.320, "S4_ratio_c": 2.183,
    },
    "round1_before_ifi_fix": {
        "u_AFB_b_S4": 6.88e-5, "u_AFB_c_S4": 6.14e-5, "u_AFB_mu_S4": 6.35e-5,
        "S4_ratio_b": 1.084, "S4_ratio_c": 0.966,
        "S4_IFI_1e4": {"mu": [3.1159, 0.2323], "b": [4.3726, 0.1450], "c": [-3.7611, 0.1433]},
        "V99_IFI_1e4": {"mu": [1.5111, 0.2027], "b": [4.5225, 0.1601], "c": [-3.1881, 0.1196]},
        "S0_IFI_1e4": {"mu": [10.0634, 1.2291], "b": [10.0614, 0.1567], "c": [-6.7443, 0.3129]},
    },
}


def read_run(path):
    with open(path, encoding="utf-8") as stream:
        raw = json.load(stream)
    batches = raw["batches"]
    seeds = [b["seed"] for b in batches]
    if (len(set(seeds)) != len(seeds) or len(seeds) < 2 or raw["rts"] != MZ
            or raw["schemes"] != SCHEMES or raw["flavor"] not in FLAVORS
            or raw["columns"] != ["sum_w_nb", "sum_signed_w_nb"]
            or min(raw["counts"]) <= 0):
        raise ValueError(f"invalid batch metadata: {path}")
    meta = {k: v for k, v in raw.items() if k != "batches"}
    meta.update(batch_seeds=seeds, n_batches=len(seeds),
                n_points=len(batches) * sum(raw["counts"]))
    data = {s: np.array([b["sums"][s] for b in batches]) for s in (*CUTS, V99)}
    for x in data.values():
        if (x.shape != (len(seeds), 3, 2) or not np.isfinite(x).all()
                or np.any(x[:, :, 0] <= 0)):
            raise ValueError(f"invalid sums in {path}")
    partial = np.array([b["cumulative_S4"] for b in batches]).reshape(-1, 2, 3, 2)
    return meta, data, partial


def paired(x):
    """x[b,scheme,0:2] are weight and FB-signed weight sums in batch b."""
    a = x[:, :, 1] / x[:, :, 0]
    return a[:, :1] - a[:, 1:]


def batch_summary(d):
    m = float(d.mean())
    se = float(d.std(ddof=1) / math.sqrt(len(d)))
    return {"mean": m, "se": se, "snr": abs(m) / se if se else None}


def sums_stats(x):
    """As in the posted recipe, use the mean of differences of ratios for IFI.
    The CEEX2 central value and the noFSR difference use pooled cross sections.
    Save both forms to diagnose the small ratio-estimator bias.
    """
    avg = x.mean(axis=0)
    afb = avg[:, 1] / avg[:, 0]
    d = paired(x)
    per_batch = x[:, 0, 1] / x[:, 0, 0]
    # Direct delete-one jackknife of the pooled IFI difference.
    leave = x.sum(axis=0) - x
    jk = paired(leave)[:, 0]
    n = len(x)
    se_jk = np.sqrt((n - 1) / n * np.sum((jk - jk.mean())**2))
    return {
        "central": float(afb[0]), "mc_stat": batch_summary(per_batch)["se"],
        "pooled_afb": dict(zip(SCHEMES, map(float, afb))),
        "CEEX2_minus_noIFI": batch_summary(d[:, 0]),
        "ifi_batch_min_max": [float(d[:, 0].min()), float(d[:, 0].max())],
        "CEEX2_minus_noFSR": batch_summary(d[:, 1]),
        "ifi_shift_pooled": float(afb[0] - afb[1]),
        "ifi_se_pooled_jackknife": float(se_jk),
        "fsr_shift_signed": float(afb[0] - afb[2]),
        "corr_ifi_fsr": float(np.corrcoef(d.T)[0, 1]),
    }


def by_stratum(x, partial):
    """Additive contributions to the *pooled* difference, using global denominators."""
    cumulative = np.concatenate([partial, x[:, None]], axis=1)
    sums = np.diff(cumulative, axis=1, prepend=0.).mean(axis=0)
    contents = sums[:, :, 1] / sums[:, :, 0].sum(axis=0)
    return dict(zip(("zero", "one", "multi"), map(float, contents[:, 0] - contents[:, 1])))


def convergence(x):
    n = len(x)
    segments = {"first_quarter": x[:n//4], "first_half": x[:n//2],
                "second_half": x[n//2:], "full": x}
    return {k: {"n_batches": len(v), **batch_summary(paired(v)[:, 0])}
            for k, v in segments.items() if len(v) >= 2}



def replay_estimate(moments, ns):
    """Stratified iid delta-method SE for a difference of paired asymmetries.

    moments[h, hemisphere, column] stores sums of x,y,x^2,y^2,xy where
    x and y already include the 1/N_h integration factors. Rejected events
    have zero weight but count in N_h. Never use this on a scrambled net.
    """
    per_sign = moments[:, :, :2].sum(axis=0)
    den = per_sign.sum(axis=0)
    a = (per_sign[1] - per_sign[0]) / den
    # For each sign the event influence is k_on*w_on + k_off*w_off.
    k = ((np.array([-1., 1.])[:, None] - a) / den) * [1., -1.]
    linear = (moments[:, :, :2] * k).sum(axis=(1, 2))
    k2 = np.column_stack((k**2, 2*k[:, 0]*k[:, 1]))
    square = (moments[:, :, 2:] * k2).sum(axis=(1, 2))
    var_h = (ns*square - linear**2)/(ns-1)
    if np.any(var_h < 0) or abs(linear.sum()) > 1.e-11:
        raise ValueError("invalid paired moment sums")
    return {"sigma_nb": den.tolist(), "afb_on_off": a.tolist(),
            "shift": float(a[0] - a[1]), "se": math.sqrt(var_h.sum()),
            "variance_by_stratum": var_h.tolist()}


def replay_summary(folder, mc_conv):
    with open(folder / "replay.json", encoding="utf-8") as fp:
        raw = json.load(fp)
    with open(folder.parent / "mc_main_batches.json", encoding="utf-8") as fp:
        production = json.load(fp)
    sources = {"mc_main_batches": production, "mc_conv": mc_conv}
    out = {"mc_conv": [], "mc_main_batches": []}
    max_diff = 0.
    for row in raw["runs"]:
        source, i = row["source"], row["index"]
        archived = sources[source][i]
        assert (row["eps"] == archived["eps"] and archived["flavor"] == "mu" and
                sum(row["N"]) == archived["n_events"])
        res = {"index": i, "eps": row["eps"], "n_events": sum(row["N"]), "seed": row["seed"]}
        for j, s in enumerate((S4, V99)):
            y = replay_estimate(np.array(row["moments"])[:, j], np.array(row["N"]))
            res[s] = y
            for l, scheme in enumerate(SCHEMES[:2]):
                old = archived["results"][scheme][s]
                if abs(y["sigma_nb"][l] - old[0]) > 1.e-9:
                    raise ValueError(f"replay rate mismatch for {source} index {i}")
                max_diff = max(max_diff, abs(y["afb_on_off"][l] - old[2]))
        out[source].append(res)
    if max_diff > 1.e-10:
        raise ValueError(f"replay asymmetry mismatch: {max_diff}")
    out["max_abs_afb_difference_from_archive"] = max_diff
    out["eight_batch_check"] = {}
    for s in (S4, V99):
        rows = [r[s] for r in out["mc_main_batches"]]
        out["eight_batch_check"][s] = {
            "mean": sum(r["shift"] for r in rows)/len(rows),
            "paired_iid_se": math.sqrt(sum(r["se"]**2 for r in rows))/len(rows),
            "batch_se": batch_summary(np.array([r["shift"] for r in rows]))["se"]}
    return out


def historical_runs(rows):
    """Keep both mu 400k, eps=1e-4 runs. Index in mc_conv is zero-based.
    Seed 4001 is reused for the size scan. These three rows are not iid.
    """
    out = []
    for i, row in enumerate(rows):
        if row["flavor"] != "mu":
            continue
        r = row["results"]
        def shift(s):
            return r["CEEX2"][s][2] - r["CEEX2_noIFI"][s][2]
        out.append({"index": i, "seed": (3001 + i if i < 8 else 4001),
                    "scan": ("cutoff" if i < 8 else "size"), "eps": row["eps"],
                    "n_events": row["n_events"], "S4": shift(S4),
                    "V_0.99": shift(V99), "S2": shift("S2_lep_med")})
    return out


def fsr_factor(sel, f, bare=0.02):
    if f != "mu" and sel in ("S0_incl", "S1_had_loose", S4, "S4b_hf_isoveto"):
        return 0.015 if sel == "S0_incl" else 0.025
    return bare


def mixed_floor(f):
    return {"b": 1/3, "c": 2/3, "mu": 0.0}[f] * (ALPHA_0 / math.pi) * (
        ALPHA_S_MZ / math.pi) * GZ / MZ


def afb_model(row, sel, f, d, se, fsr, guard=True, improved=False, bare=0.02):
    """Same model with scalar or vector arguments. ISR and pairs are fixed.
    For A_FB the EEX3-EEX2 term is zero up to rounding: a common overall
    factor multiplies every angular weight at fixed flavor, s and cutoff.
    """
    step = row["paired_diffs"]["EEX3_minus_EEX2"]
    if abs(step["mean"]) > 1.e-11:
        raise ValueError("unexpected EEX asymmetry step")
    u_fsr = fsr_factor(sel, f, bare) * np.abs(fsr) * (0.15 if improved else 1.0)
    d_eff = np.abs(d) + (se if guard else 0.)
    u_ifi = np.hypot(0.15 * d_eff * (0.15 if improved else 1.0),
                     mixed_floor(f) * (0.30 if improved else 1.0))
    total = np.sqrt(row["u_isr"]**2 + row["u_pairs"]**2 + u_fsr**2 + u_ifi**2)
    return u_fsr, u_ifi, total


def apply_run(budgets, run, improved=False, bare=0.02):
    """Replace *only* the b,c,mu asymmetry inputs. Preserve old diagnostic pairs."""
    for sel in CUTS:
        for f in FLAVORS:
            old = budgets[sel]["AFB_" + f]
            a = run[f]["selections"][sel]
            p = a["CEEX2_minus_noIFI"]
            uf, ui, u = afb_model(old, sel, f, p["mean"], p["se"], a["fsr_shift_signed"],
                                  improved=improved, bare=bare)
            old["paired_diffs_legacy_diagnostics"] = old.pop("paired_diffs")
            old["paired_diffs"] = {k: a[k] for k in ("CEEX2_minus_noIFI", "CEEX2_minus_noFSR")}
            old.update(central=a["central"], mc_stat=a["mc_stat"],
                       ifi_shift_signed=p["mean"], ifi_diff_se=p["se"],
                       ifi_shift_pooled=a["ifi_shift_pooled"], fsr_shift_signed=a["fsr_shift_signed"],
                       u_fsr=float(uf), u_ifi=float(ui), total_modeling=float(u),
                       rel_modeling=float(u / max(abs(a["central"]), 1.e-12)),
                       source=f"ifi/{f}.json")


def estimates(x, counts):
    """Bootstrap or leave-one-out estimates for IFI mean, SE and FSR shift.
    Preserve common random numbers across weights within every replicate.
    """
    n = counts.sum(axis=1)
    d = paired(x)[:, 0]
    m = (counts @ d) / n
    ss = counts @ (d*d) - n*m*m
    se = np.sqrt(np.maximum(0., ss)/(n*(n-1)))
    sx = (counts @ x.reshape(len(x), -1)).reshape(-1, 3, 2)
    a = sx[:, :, 1] / sx[:, :, 0]
    return m, se, a[:, 0] - a[:, 2]


def interval(y):
    return {"mc_se": float(np.std(y, ddof=1)),
            "bootstrap_p025_p975": np.quantile(y, [0.025, 0.975]).tolist()}


def jk_variance(y):
    return float((len(y)-1)/len(y) * np.sum((y-y.mean())**2))


def analyze(data_dir, budgets, paired_old, mc_conv):
    """Build the numerical supplement using pre-revision nominal budgets.

    A common count vector for all selections of each flavor retains cut and
    numerator/denominator correlations. Flavors use distinct random streams.
    """
    folder = Path(data_dir) / "ifi"
    result = {"nominal": {}, "comparisons": {}, "conv_mu": historical_runs(mc_conv),
              "bootstrap": {"seed": B_SEED, "draws": B_REPS, "unit": "independent scramble",
                            "varied": "IFI mean and SE, FSR difference, b/c/mu independently",
                            "fixed": "ISR, pairs, mixed term, model factors, soft cutoff"}}
    result["replay"] = replay_summary(folder, mc_conv)
    for recorded, replay in zip(result["conv_mu"], result["replay"]["mc_conv"], strict=True):
        assert recorded["index"] == replay["index"] and recorded["seed"] == replay["seed"]
        recorded["S4_se"] = replay[S4]["se"]
        recorded["V_0.99_se"] = replay[V99]["se"]
    seen = set()
    models = {}
    rng = np.random.default_rng(B_SEED)
    for f in FLAVORS:
        meta, data, partial = read_run(folder / (f + ".json"))
        if (meta["flavor"] != f or meta["mode"] != "net" or meta["eps"] != 1.e-4
                or seen.intersection(meta["batch_seeds"])):
            raise ValueError(f"unexpected production run for {f}")
        seen.update(meta["batch_seeds"])
        n = meta["n_batches"]
        count = rng.multinomial(n, np.ones(n) / n, size=B_REPS).astype(float)
        # First row is the point estimate, then n leave-one-out samples, then bootstrap.
        w = np.concatenate([np.ones((1,n)), 1.-np.eye(n), count])
        summ = {"metadata": meta, "selections": {},
                "S4_ifi_pooled_by_stratum": by_stratum(data[S4], partial),
                "convergence": {s: convergence(data[s]) for s in (S4, V99)}}
        for s, x in data.items():
            sel = sums_stats(x)
            summ["selections"][s] = sel
            if s == V99:
                continue
            row = budgets[s]["AFB_"+f]
            sel["batch8_fixed_u"] = row["total_modeling"]
            inputs = estimates(x, w)
            for guard, key in [(True, "guarded"), (False, "without_guard")]:
                uf, ui, u = afb_model(row, s, f, *inputs, guard=guard)
                models[s, f, key] = (u[0], u[1:n+1], u[n+1:])
                sel[key] = {"u_fsr": float(uf[0]), "u_ifi": float(ui[0]),
                            "total": float(u[0]), **interval(u[n+1:])}
        result["nominal"][f] = summ

    for name, (sq, smu) in COMPARISONS.items():
        comp = {"quark_selection": sq, "mu_selection": smu}
        result["comparisons"][name] = comp
        for f in ("b", "c"):
            comp[f] = {
                "prior_round0": PRIOR_ROUND0_RATIOS[name][f],
                "prior_round1": PRIOR_ROUND1_RATIOS[name][f],
                "batch8_fixed": budgets[sq]["AFB_"+f]["total_modeling"] /
                                budgets[smu]["AFB_mu"]["total_modeling"],
            }
        for key in ("guarded", "without_guard"):
            mu0, muj, mur = models[smu, "mu", key]
            joint = []
            for f in ("b", "c"):
                q0, qj, qr = models[sq, f, key]
                # Independent two-sample jackknife (delete from one flavor at a time).
                sjk = math.sqrt(jk_variance(qj/mu0) + jk_variance(q0/muj))
                joint.append(qr/mur)
                comp[f][key] = {"ratio": float(q0/mu0), **interval(joint[-1]),
                                "jackknife_se": sjk,
                                "quark_only_se": float(np.std(qr/mu0, ddof=1)),
                                "mu_only_se": float(np.std(q0/mur, ddof=1))}
            comp["bc_corr_"+key] = float(np.corrcoef(joint)[0, 1])

    result["batch8_fixed_mu"] = {s: paired_old["diffs"][s]["CEEX2_minus_noIFI"]["AFB_mu"]
                                 for s in (S4, V99, "S2_lep_med")}
    n_old = paired_old["n_batches"]
    result["batch8_fixed_mu"]["V99_batch_sd"] = result["batch8_fixed_mu"][V99]["se"] * math.sqrt(n_old)
    result["historical_reference"] = HISTORICAL_REFERENCE

    result["other_runs"] = {}
    for path in sorted(folder.glob("check_*.json")):
        meta, data, partial = read_run(path)
        if seen.intersection(meta["batch_seeds"]):
            raise ValueError(f"duplicate random seed in {path}")
        seen.update(meta["batch_seeds"])
        result["other_runs"][path.stem] = {"metadata": meta, "selections":
            {s: sums_stats(data[s]) for s in (*CUTS, V99)}}

    # Charge-scaling audit (leading-order Q_e Q_f scaling: b/mu = +1/3, c/mu = -2/3, c/b = -2)
    def ratio_err(a, sa, b, sb):
        if abs(b) < 1e-15:
            return None
        r = a / b
        se = abs(r) * math.hypot(sa / abs(a) if abs(a) > 1e-15 else 0.0, sb / abs(b))
        return {"ratio": float(r), "se": float(se)}

    charge_scaling = {}
    for s in (*CUTS, V99):
        smu = result["nominal"]["mu"]["selections"][s]["CEEX2_minus_noIFI"]
        sb = result["nominal"]["b"]["selections"][s]["CEEX2_minus_noIFI"]
        sc = result["nominal"]["c"]["selections"][s]["CEEX2_minus_noIFI"]
        charge_scaling[s] = {
            "mu": smu, "b": sb, "c": sc,
            "b_over_mu": ratio_err(sb["mean"], sb["se"], smu["mean"], smu["se"]),
            "c_over_mu": ratio_err(sc["mean"], sc["se"], smu["mean"], smu["se"]),
            "c_over_b": ratio_err(sc["mean"], sc["se"], sb["mean"], sb["se"]),
            "lo_reference": {"b_over_mu": 1.0 / 3.0, "c_over_mu": -2.0 / 3.0, "c_over_b": -2.0},
        }
    result["charge_scaling"] = charge_scaling

    # Mass-independence audit: nominal m_q vs m_q = m_mu across cuts
    mass_indep = {}
    for f, check_key in (("b", "check_b_m_mu"), ("c", "check_c_m_mu")):
        if check_key not in result["other_runs"]:
            continue
        nom_meta = result["nominal"][f]["metadata"]
        chk_meta = result["other_runs"][check_key]["metadata"]
        rows = {}
        for s in ("S0_incl", "S2_lep_med", "S3_tight_bare", S4, V99):
            a = result["nominal"][f]["selections"][s]["CEEX2_minus_noIFI"]
            b = result["other_runs"][check_key]["selections"][s]["CEEX2_minus_noIFI"]
            diff = b["mean"] - a["mean"]
            se_d = math.hypot(a["se"], b["se"])
            rows[s] = {
                "nominal": a, "light_mass": b,
                "diff_light_minus_nom": float(diff),
                "se_diff": float(se_d),
                "z_score": float(diff / se_d) if se_d > 0 else None,
            }
        mass_indep[f] = {
            "m_nominal_GeV": nom_meta.get("m_f"),
            "m_light_GeV": chk_meta.get("m_f"),
            "check_file": f"ifi/{check_key}.json",
            "selections": rows,
        }
    result["mass_independence"] = mass_indep
    return result
