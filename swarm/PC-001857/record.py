#!/usr/bin/env python3
"""Build the machine-readable partial claim from the regenerated score tables."""
import argparse
import csv
import json
import math
from pathlib import Path


def rows(root,name):
    with (root/name).open() as f:
        return list(csv.DictReader(f))


def verify_tables(root, result):
    """Portable cross-check of the summary. Full numerical tests are in validate.py."""
    record=json.loads((root/"result.json").read_text())
    if result!=record:
        raise ValueError("result.json differs from the regenerated record")
    history=rows(Path(__file__).parent,"historical_first.csv")
    nfirst=0
    low=[]
    for row in history:
        step=.0005 if row["glass"]=="HARM2D" else .001
        p,m=float(row["gd1_p"]),float(row["gd1_m"])
        nfirst+=int(step in (p,m))
        if row["glass"]=="PIPL_lo" and min(p,m)>0:
            low.append((int(row["cfg_id"]),step in (p,m)))
    if result["checks"]["original"]!=dict(n=len(history),first_any=nfirst,low_both=len(low),
            low_both_ids=[i for i,_ in low],low_both_with_first=sum(flag for _,flag in low)):
        raise ValueError("historical audit discrepancy")
    meta=rows(root,"n400_meta.csv")+rows(root,"n1024_meta.csv")
    for name,count in result["counts"].items():
        part=[r for r in meta if r["glass"]==name]
        p=[int(r["nd_p"]) for r in part]
        m=[int(r["nd_m"]) for r in part]
        both=[r for r,i,j in zip(part,p,m) if min(i,j)>0]
        expected=dict(N=int(part[0]["N"]),n_cfg=len(part),yield_p=sum(i>0 for i in p),
                      yield_m=sum(i>0 for i in m),drops_p=sum(p),drops_m=sum(m),
                      both=len(both),neither=sum(i==j==0 for i,j in zip(p,m)),
                      event_train=sum(r["split"]=="train" for r in both),
                      event_test=sum(r["split"]=="test" for r in both))
        if expected!=count:
            raise ValueError(f"configuration counts differ for {name}")
    tables={"400":rows(root,"n400_targets.csv"), "1024":rows(root,"n1024_targets.csv"),
            "400_to_1024":rows(root,"xsize_400_to_1024.csv")}
    for v in result["metrics"]:
        pairs=[r for r in tables[v["size"]]
               if r["status"]=="ok" and r["target"]==v["target"] and r["fset"]==v["features"]
               and (r["src"]==r["dst"])==(v["comparison"]=="within")]
        if len(pairs)!=v["pairs"] or sum(float(r["auc"])>.5 for r in pairs)!=v["above_half"]:
            raise ValueError("pair counts differ")
        for col,key in [("auc","auc"),("auc_cfg","mean_configuration_auc")]:
            mean=math.fsum(float(r[col]) for r in pairs)/len(pairs)
            if abs(mean-v[key])>1.e-12 or not math.isfinite(mean):
                raise ValueError(f"pair average differs for {v}")
    print("Historical flags, ensemble counts, pair means and result.json agree.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=Path("."))
    p.add_argument("--verify",action="store_true",help="cross-check the record without writing")
    args=p.parse_args()
    root=args.results
    scores=rows(root,"mean_scores.csv")
    primary=("iso_all","no_rad","motif_theta")
    labels=("y_cycle1_iso","y_drop1_iso","y_cum3_iso")
    metrics={}
    for row in scores:
        if row["model"]!="logreg" or row["scaling"]!="r1" or row["target"] not in labels:
            continue
        if row["fset"] not in primary:
            continue
        key=(row["size"],row["comparison"],row["target"],row["fset"])
        metrics[key]=dict(pairs=int(row["n_pairs"]), above_half=int(row["above_half"]),
                          auc=float(row["auc"]), lo=float(row["auc_lo"]), hi=float(row["auc_hi"]),
                          mean_configuration_auc=float(row["auc_cfg"]))
    def score(label,group="iso_all",comparison="transfer"):
        return metrics["400",comparison,label,group]
    event,forward,cumulative=labels
    ev=score(event)
    mix=score(cumulative)
    table=rows(root,"ensemble_summary.csv")
    counts={r["glass"]:{k:int(r[k]) for k in
            ["N","n_cfg","yield_p","yield_m","both","neither","drops_p","drops_m",
             "event_train","event_test"]} for r in table}
    small=[g for g in counts.values() if g["N"]==400]
    total=sum(g["n_cfg"] for g in small)
    eligible=sum(g["both"] for g in small)
    low=counts["PIPL_lo"]
    totals=next(r for r in rows(root,"event_summary.csv") if r["glass"]=="all_400")
    first=[r for r in rows(root,"events.csv")
           if counts[r["glass"]]["N"]==400 and int(r["number"])==1]
    first_min=min(float(r["max_return"]) for r in first)
    returned=[r for r in rows(root,"first_steps.csv")
              if counts[r["glass"]]["N"]==400 and int(r["old"]) and not int(r["candidate"])
              and float(r["max_return"])<=1.e-5]
    if len(returned)!=int(totals["first_energy_only_returns"]):
        raise ValueError("mismatched first-increment comparison")
    unloading=dict(energy_only_returned=len(returned),
                   negative_elastic_work=sum(int(r["sign"])*float(r["sxy0"])<0 for r in returned),
                   positive_stress_increment=sum(float(r["dsig"])>0 for r in returned))
    # The reverse branch cannot affect forward states. A tighter return cutoff
    # retains every first event if their minimum exceeds it. A looser cutoff
    # cannot introduce an earlier event if every rejection lies below it.
    stability=dict(n_first=len(first), min_first_return=first_min,
                   max_rejected_return=float(totals["max_rejected_return"]),
                   checked_interval=[1.e-6,1.e-4], first_steps_unchanged=(
                       first_min>1.e-4 and float(totals["max_rejected_return"])<=1.e-6))
    control=next(r for r in rows(root,"pipl_lo_check.csv") if r["glass"]=="PIPL_lo"
                 and r["target"]==cumulative and r["subset"]=="neither")
    audit=json.loads((root/"audit.json").read_text())
    checked=json.loads((root/"validation.json").read_text())
    if (len(table)!=8 or audit["configurations"]!=checked["configurations"] or
            int(totals["both"])!=eligible or int(totals["n_cfg"])!=total):
        raise ValueError("require a full audited evaluation")
    claim=(
        f"In fresh 2D simulations, {eligible}/{total} N=400 samples had a stress drop followed "
        f"by a failure to return on reversing one increment under each shear sign. Ranking the top 5% of the "
        f"two-sign first-event return residual from 72 unloaded geometric inputs gave "
        f"mean held-out ROC-AUC {score(event,comparison='within')['auc']:.3f} within ensemble and "
        f"{ev['auc']:.3f} [95% test-configuration interval {ev['lo']:.3f} to {ev['hi']:.3f}] "
        f"across {ev['pairs']} directed ensemble pairs "
        f"({ev['above_half']} above 0.5). Removing radial shells gave {score(event,'no_rad')['auc']:.3f} "
        f"and using a single diameter-aware angle mismatch gave {score(event,'motif_theta')['auc']:.3f} "
        f"in transfer. The forward first-event field gave {score(forward)['auc']:.3f} for the 72 inputs. "
        f"The third-event-or-end displacement with corrected event times, which includes elastic motion, gave "
        f"{score(cumulative,comparison='within')['auc']:.3f} within and {mix['auc']:.3f} across "
        f"{mix['pairs']} pairs for the 72 inputs. The latter endpoint covers all five ensembles. "
        f"PIPL_lo had events under both signs in {low['both']}/{low['n_cfg']} samples. "
        f"On its {control['n_cfg']} samples without a detected event, the raw angle score gave "
        f"cumulative-displacement AUC {float(control['auc']):.3f}. "
        f"The earlier plastic interpretation of the seven previously selected PIPL_lo samples is withdrawn."
    )
    result=dict(
        verdict="partial", claim=claim,
        still_open=("Unconditional probabilities of early rearrangement, weak events below the stress "
                    "screen, dependence on orientation and preparation, and generalization to other "
                    "materials including network and 3D glasses."),
        closest_prior_result=("Richard et al. benchmarked structural and response indicators "
                              "(https://arxiv.org/abs/2003.11629). Fan and Ma predicted orientation-dependent "
                              "susceptibility from static structure "
                              "(https://www.nature.com/articles/s41467-021-21806-z). This test concerns "
                              "transfer of a fixed local ranking between specified 2D ensembles."),
        verification=("The generator, manifest, raw snapshots and logs are included. audit.py checks "
                      "all step decisions and reconstructs the three first-event fields from stored states. "
                      "validate.py checks group splits, rank metrics and macro means, refits geometry "
                      "models using independently selected top-k labels and verifies the scalar rankings. "
                      "test_engine.cpp checks forces, stress derivatives, periodic images and affine residuals. "
                      "step_refinement.py repeats a small subset at half increment."),
        weakest_step=("Detection is conditional on a finite signed stress drop and non-return after one "
                      "increment. A screened-out step can have a large residual. First-event locations "
                      "and counts can depend on the increment. The test-configuration intervals condition "
                      "on one set of training samples and do not cover changes to the preparation."),
        data_origin="Replacement engine and new realizations. The original metadata serve only for the historical audit.",
        counts=counts, particles=checked["particles"], configurations=audit["configurations"],
        event_audit_400={k:int(totals[k]) for k in
                         ("n_cfg","steps","old_full","old_stopped","candidates","accepted",
                          "old_first_any","first_any","first_energy_only","first_energy_only_returns",
                          "first_untagged_nonreturn","yield_p","yield_m","drops_p","drops_m",
                          "both","both3","neither")},
        metric_definition=("Unweighted pair means. 95% percentile intervals resample whole test "
                           "configurations within target ensemble with fits held fixed. Each AUC pools "
                           "test particles within a pair. Unavailable fits are omitted from the means."),
        metrics=[dict(size=size, comparison=c, target=t, features=f, **metrics[size,c,t,f])
                 for size,c,t,f in sorted(metrics)],
        checks=dict(original=audit["historical"], configurations=audit["configurations"],
                    first_increment_unloading_400=unloading,
                    score_validation=checked,
                    return_threshold_400=stability,
                    first_events_recomputed=audit["first_event_snapshots"],
                    max_d2_error=audit["maxima"]["max_d2_error"]))
    if args.verify:
        verify_tables(root, result)
    else:
        (root/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(claim)


if __name__=="__main__":
    main()
