"""Estimate octet-model finite responses and paired Monte Carlo errors.

All primary inputs are the per-batch band sums in replicas/. No fitted nuisance
distribution, topology uncertainty, luminosity, or inverse Q_s error is assumed.
This program needs NumPy only. It does not initialize a generator.
"""
import json
import math
from pathlib import Path

import numpy as np

from study_config import (BENCHMARK, CENTRAL, CONFIGS, DESIGN, FINE, OBS,
                          TARGETS, edges, seeds)

HERE = Path(__file__).resolve().parent
MAIN = ("had_all", "had_EQ2")
SYMMETRIC = (
    "baseline_beta05_1", "rem_hard_beta3_1", "rem_soft_beta1_3",
    "rem_kT_0p5_sym", "rem_kT_1p0_sym", "target_gluon_isr",
    "lund_hard", "lund_soft", "fsr_pTmin15", "fsr_off", "cr_mode1",
)


def read(path):
    return json.loads((HERE / path).read_text())


def load_group(name):
    sample = read("replicas/" + name + ".json")
    design, batches = sample["design"], sample["batches"]
    site_id, tag, tune, nb, n = DESIGN[name]
    assert (design["name"], design["point"], design["tune"]) == (name, tag, tune)
    assert (design["n_batches"], len(batches), design["n_each"]) == (nb, nb, n)
    assert design["n_pool"] == max(300000, 10*n)
    assert design["band_edges"] == edges(tag).tolist()
    assert (tag, design["sqrt_s"], design["xB"], design["Q2"], design["xg_max"]) in CONFIGS
    for ib, batch in enumerate(batches):
        for it, target in enumerate(TARGETS):
            r = batch[target]
            assert r["n_done"] + r["n_failed"] == n and r["n_done"] > 0
            assert (r["numpy_seed"], r["pythia_seed"]) == seeds(site_id, ib, it)
            v = r["bands"]
            assert set(v) == set(OBS)
            np.testing.assert_allclose(np.add(v["had_EQ2_from_ge"], v["had_EQ2_from_lt"]),
                                       v["had_EQ2"], rtol=1.e-12, atol=0.)
    return design, batches


def family(x):
    """Full estimate followed by one deletion per independent, equal-size batch."""
    total = x.sum(axis=0)
    n = len(x)
    return np.concatenate([(total/n)[None, ...], (total-x)/(n-1)], axis=0)


def covariance(x, y):
    """Delete-batch jackknife covariance. Axis zero indexes the full sample then deletions."""
    n = len(x)-1
    a, b = x[1:], y[1:]
    return ((n-1)/n)*np.sum((a-a.mean(axis=0))*(b-b.mean(axis=0)), axis=0)


def estimate(x):
    x = np.asarray(x)
    if not np.all(np.isfinite(x)):
        raise ValueError("Nonfinite estimate or leave-one-out replicate")
    return dict(value=x[0].tolist(), mc_se=np.sqrt(covariance(x, x)).tolist())


def shapes(v):
    """Divide each target's profile by the sum of its bins, independently."""
    return v/v.sum(axis=-1, keepdims=True)


def ratios(v):
    u = shapes(v)
    return u[:, 1]/u[:, 0], u[:, 2]/u[:, 0]


def paired(v, log_step):
    """The argument includes both the full sample and joint leave-one-out samples."""
    return response(*ratios(v), log_step)


def response(r1, rh, log_step):
    shift = rh-r1
    cov = covariance(r1, rh)
    check = covariance(r1, r1)+covariance(rh, rh)-2*cov
    np.testing.assert_allclose(covariance(shift, shift), check, atol=1.e-18, rtol=1.e-11)
    return dict(R1=estimate(r1), R05=estimate(rh), delta_R=estimate(shift),
                cov_R1_R05=cov.tolist(), secant_cA=estimate(shift/(-0.5)),
                secant_log_Qs=estimate(-shift/log_step))


def array(batches, field, obs):
    x = np.asarray([[b[k][field][obs] for k in TARGETS] for b in batches])
    if field in ("bands", "fine"):
        # Files give per-accepted-event heights. Recover totals per attempt
        # before pooling so batches with rejected events are weighted correctly.
        scale = np.asarray([[b[k]["n_done"]/(b[k]["n_done"]+b[k]["n_failed"])
                             for k in TARGETS] for b in batches])
        x = x * scale[:, :, None]
    return x


def profile(batches, field, obs, log_step):
    v = family(array(batches, field, obs))
    if (v <= 0).any():
        return None
    return dict(**paired(v, log_step), normalized_shapes=estimate(shapes(v)))


def separate_target_check(batches, obs):
    """Cross-check by deleting one batch in a single target at a time.

    Batches for distinct targets are independent. Sum contributions to
    the variance of the difference while sharing the p profile.
    """
    v = family(array(batches, "bands", obs))
    parts = {}
    for it, target in enumerate(TARGETS):
        w = np.broadcast_to(v[0], v.shape).copy()
        w[:, it] = v[:, it]
        r, h = ratios(w)
        change = (h-r)[:, 0]
        parts[target] = float(covariance(change, change))
    return dict(variance_parts=parts, mc_se=math.sqrt(sum(parts.values())))


def matched_results(batches):
    out = {}
    for obs, hard in (("had_all", "hard_qq"), ("had_EQ2", "hard_EQ2")):
        h = family(array(batches, "bands", obs))
        p = family(array(batches, "bands", hard))
        rh, _ = ratios(h)
        rp, _ = ratios(p)
        delta = rh[:, 0] - rp[:, 0]
        out[obs] = dict(
            R_had_minus_hard=estimate(delta),
            contrast_change=estimate(abs(1.-rp[:, 0]) - abs(1.-rh[:, 0])),
            energy_had_over_hard=estimate(h[:, :, 0]/p[:, :, 0]),
        )
    eq2 = family(array(batches, "bands", "had_EQ2"))
    ge = family(array(batches, "bands", "had_EQ2_from_ge"))
    out["event_class_fraction_ge"] = estimate(ge[:, :, 0]/eq2[:, :, 0])
    return out


def summarize(design, batches, qs, reference):
    step = math.log(qs["Qs_rcbk_au_cA10"]/qs["Qs_rcbk_au_cA05"])
    assert step > 0
    base = {}
    for obs in OBS:
        cnt = array(batches, "counts", obs).sum(axis=0)
        base[obs] = {"counts": cnt.tolist()}
        # Skip a sparse channel as a whole instead of dividing by an empty bin.
        if np.min(cnt) >= 15:
            base[obs]["profile"] = profile(batches, "bands", obs, step)
        else:
            base[obs]["profile"] = None
    out = dict(design=design, attempts_per_target=len(batches)*design["n_each"],
               accepted={t: sum(b[t]["n_done"] for b in batches) for t in TARGETS},
               rejected={t: sum(b[t]["n_failed"] for b in batches) for t in TARGETS},
               log_Qs1_over_Qs05=step, observables=base,
               matched=matched_results(batches),
               separate_target_check={obs: separate_target_check(batches, obs) for obs in MAIN},
               xg_clipped=estimate(family(np.array(
                   [[b[t]["frac_xg_clipped"] for t in TARGETS] for b in batches]))),
               max_shower_balance_check=max(b[t]["max_ep_rel_err"] for t in TARGETS for b in batches))
    out["pool"] = {key: profile(batches, "pool_hard_th2_sigma", key, step)
                   for key in ("hard_qq", "hard_EQ2")}
    if "fine_edges" in design:
        out["fine"] = {key: profile(batches, "fine", key, step) for key in FINE}
    if reference is not None:
        eq = family(array(batches, "bands", "had_EQ2"))
        r, _ = ratios(eq)
        out["fixed_x_reference"] = {
            L: dict(Rdet=reference[L]["au10"][0],
                    D=estimate((1.-r[:, 0])/(1.-reference[L]["au10"][0])))
            for L in ("25", "200", "400")}
    return out


def tune_comparison(base, varied):
    """Differences of independent ensembles. Each within-ensemble response was paired."""
    result = {}
    for obs in MAIN:
        a = base["observables"][obs]["profile"]
        b = varied["observables"][obs]["profile"]
        result[obs] = {}
        for key in ("R1", "R05", "delta_R", "secant_log_Qs"):
            result[obs][key] = dict(value=b[key]["value"][0]-a[key]["value"][0],
                                    mc_se=math.hypot(a[key]["mc_se"][0], b[key]["mc_se"][0]))
    return result


def size_check(batches, step):
    """Disjoint 60k chunks at the nominal point, for comparison to a single run."""
    out = {}
    assert len(batches) == 30
    for obs in MAIN:
        v = array(batches, "bands", obs)
        sets = []
        for block in np.split(v, 5):
            m = paired(family(block), step)
            sets.append({k: {q: m[k][q][0] for q in ("value", "mc_se")}
                         for k in ("R1", "R05", "delta_R", "secant_log_Qs")})
        values = [a["delta_R"]["value"] for a in sets]
        out[obs] = dict(groups_of_60000=sets,
                        range_delta_R=[min(values), max(values)],
                        se_from_five_groups=float(np.std(values, ddof=1)/math.sqrt(len(values))))
    return out


def original_paired(blocks, old, step):
    """Two historical 10k runs. Conditional errors do not include pool redraws."""
    fac = blocks["facility"]
    sys = old["eic_140_systematics"]
    orig = old["facility_scan"][CENTRAL]["obs"]
    result = {}
    for obs in MAIN:
        def ratio(p, au):
            a, b = [shapes(family(np.asarray(x[obs]))) for x in (p, au)]
            return b/a

        base, weak = blocks["baseline_beta05_1"], blocks["cA_0p5_weak_sat"]
        sets = {
            "facility": (ratio(fac["p"], fac["au10"]), ratio(fac["p"], fac["au05"]),
                         orig[obs], orig[obs+"_cA05"]),
            "variants": (ratio(base["p"], base["au"]), ratio(weak["p"], weak["au"]),
                         sys["baseline_beta05_1"][obs], sys["cA_0p5_weak_sat"][obs]),
        }
        for key, (r1, rh, posted1, posted05) in sets.items():
            for estimate_set, posted in ((r1, posted1), (rh, posted05)):
                np.testing.assert_allclose(
                    [estimate_set[0, 0], estimate(estimate_set)["mc_se"][0]],
                    [posted["R_lo"], posted["R_lo_err"]], atol=1.e-12, rtol=1.e-12)
            result.setdefault(key, {})[obs] = response(r1[:, 0], rh[:, 0], step)
    return result


def historical_context(old):
    """Keep descriptive ranges separate. No topology variation enters any calculation."""
    variants = old["eic_140_systematics"]
    rows = {}
    for obs in MAIN:
        vals = [variants[k][obs]["R_lo"] for k in SYMMETRIC]
        err = [variants[k][obs]["R_lo_err"] for k in SYMMETRIC]
        hist = old["facility_scan"][CENTRAL]["obs"]
        rows[obs] = dict(
            original_symmetric_range=[min(vals), max(vals)],
            descriptive_half_range=(max(vals)-min(vals))/2,
            single_run_error_range=[min(err), max(err)],
            original_facility_R1=hist[obs]["R_lo"],
            original_facility_se_R1=hist[obs]["R_lo_err"],
            original_facility_R05=hist[obs+"_cA05"]["R_lo"],
            original_facility_se_R05=hist[obs+"_cA05"]["R_lo_err"],
            original_facility_delta=hist[obs+"_cA05"]["R_lo"]-hist[obs]["R_lo"])
    return dict(variants=SYMMETRIC, values=rows)


def analyze(parton, old, blocks):
    qmap = {q["x"]: q for q in parton["Qs_table"]}
    references = {(r["sqrt_s"], r["xB"], r["Q2"]): r for r in parton["deterministic_light_bands"]}
    results = {}
    for name in DESIGN:
        design, batches = load_group(name)
        key = (design["sqrt_s"], design["xB"], design["Q2"])
        item = summarize(design, batches, qmap[design["xB"]], references.get(key))
        if name == CENTRAL:
            size = size_check(batches, item["log_Qs1_over_Qs05"])
        results[name] = item
    variants = {k: tune_comparison(results[CENTRAL], results[k])
                for k in ("central_hard", "central_soft")}
    return dict(
        conventions=dict(target_order=TARGETS, delta_R="R(0.5) - R(1)",
                         secant_log_Qs="delta_R / log[Qs(0.5)/Qs(1)]",
                         errors="Paired delete-one-batch MC standard errors, including independent hard pools",
                         fixed_x_reference="Massless full-dipole 2E<Q, x_F=x_B. No MC error on Rdet.",
                         inference="No nuisance prior, experimental projection, or inverse Qs estimate."),
        octet=results, nominal_60k_checks=size, changes_relative_to_nominal=variants,
        historical_10k=historical_context(old),
        original_conditional_MC=original_paired(blocks, old, results[CENTRAL]["log_Qs1_over_Qs05"]))


def main():
    out = analyze(read("nec_cgc_parton_results.json"), read("pythia_nec_results.json"),
                  read("historical_blocks.json"))
    dest = HERE / "qs_identifiability_results.json"
    dest.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
    for tag, block in out["octet"].items():
        for obs in MAIN:
            p = block["observables"][obs]["profile"]
            line = "  ".join(f"{q}={p[q]['value'][0]:.5f} +/- {p[q]['mc_se'][0]:.5f}"
                             for q in ("R1", "R05", "delta_R", "secant_log_Qs"))
            print(f"{tag:24s} {obs:8s}  {line}")


if __name__ == "__main__":
    main()
