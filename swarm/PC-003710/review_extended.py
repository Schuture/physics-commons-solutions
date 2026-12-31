#!/usr/bin/env python3
"""Full-complex reweighting and corrected scalar (sc_poly, sc_codd) checks at mu a = 0.30.

This analysis is separate from the reconstruction of the published error
scales in review_mu030.py. Never replace a missing imaginary component by zero
in the full-complex ratio. Use the included files unless KCL_REPLAY_DIR is set.
"""
import math
import os
from pathlib import Path
import re
from statistics import mean
import struct

from analyze_runs import autocorr_window
from review_mu030 import (DATA, HERE, OBS, block_se, comparison, log_measurement,
                          old_runs, output, parts, published_reference, read, require)

RUNDIR = Path(os.environ.get("KCL_REPLAY_DIR", DATA / "revision"))


def complex_column(d, key):
    return [complex(x, y) for x, y in zip(d[key+"_re"], d[key+"_im"])]


def initial_plaquette(tag):
    """Read the saved SU(3) links and independently check the oriented starting P.

    Files from save_lattice have two 32-bit dimension fields followed by
    row-major complex doubles, ordered by t,x,y,z,direction,row,column.
    The deposited files use little-endian storage. No solver or NumPy needed.
    """
    buf = (RUNDIR / f"start_{tag}.bin").read_bytes()
    require(len(buf) == 8 + 4**5*18*8 and struct.unpack_from("<ii", buf) == (4,4),
            f"unexpected gauge field header or size for {tag}")
    links = [tuple(complex(a,b) for a,b in zip(rec[::2],rec[1::2]))
             for rec in struct.iter_unpack("<18d",buf[8:])]

    def mm(u, v):
        return tuple(sum(u[3*i+k]*v[3*k+j] for k in range(3))
                     for i in range(3) for j in range(3))

    def check_su3(u):
        det = (u[0]*(u[4]*u[8] - u[5]*u[7]) - u[1]*(u[3]*u[8] - u[5]*u[6])
               + u[2]*(u[3]*u[7] - u[4]*u[6]))
        dag = tuple(u[3*j+i].conjugate() for i in range(3) for j in range(3))
        prod = mm(u, dag)
        return abs(det-1) < 1e-12 and all(abs(a - (i % 4 == 0)) < 1e-12
                                         for i,a in enumerate(prod))

    require(all(check_su3(u) for u in links), f"{tag} is not a unitary start")

    def forward(x, d):
        stride = 4**(3-d)
        return x+stride if (x//stride)%4 < 3 else x-3*stride

    # Tr(U V W^dag X^dag) = Tr((U V)(X W)^dag) at a unitary start.
    total = 0j
    for x in range(4**4):
        for d in range(4):
            for e in range(d+1,4):
                uv = mm(links[4*x+d], links[4*forward(x,d)+e])
                xw = mm(links[4*x+e], links[4*forward(x,e)+d])
                total += sum(a*b.conjugate() for a,b in zip(uv,xw))
    return total / (18*4**4)


def ratio(w, obs, width, old_center=False):
    """Ratio and errors from jointly deleting contiguous numerator/denominator blocks.

    The historical implementation centers the replicas on the full ratio.
    For the new analyses use their own mean. Reject truncation unless the caller
    has explicitly sliced to the historical interval.
    """
    n = len(w)
    require(n == len(obs) and n % width == 0 and n >= 2*width, "bad ratio block length")
    weighted = [a*b for a,b in zip(w, obs)]
    total = sum(weighted)
    den = sum(w)
    value = total / den
    replicas = [(total - sum(weighted[i:i+width])) / (den - sum(w[i:i+width]))
                for i in range(0,n,width)]
    count = len(replicas)
    center = value if old_center else sum(replicas) / count
    def err(component):
        return math.sqrt((count-1)/count * sum(component(v-center)**2 for v in replicas))
    return value, err(lambda z: z.real), err(lambda z: z.imag)


def hmc():
    tag = "A"
    path = RUNDIR / f"hmc_mu030_{tag}.csv"
    t = read(path)
    log = path.with_suffix(".log").read_text()
    start = 30
    require(t["traj"] == list(range(start, start+180, 2)), f"HMC {tag} cadence")
    w = complex_column(t, "phase")
    require(max(abs(abs(x)-1) for x in w) < 2e-9, "phase not of unit modulus")
    # Independent check of complex products and C++ stdout. Its default 20 x 4
    # ratio here uses the first 80 records, not the 84 or 90 reported below.
    for key in OBS:
        m, e = measured_log(log, key)
        full = complex_column(t, key)
        value, sr, _ = ratio(w[:80], full[:80], 4, True)
        require(abs(value.real-m) < 5.2e-7 and abs(sr-e) < 5.2e-7, f"C++ RW {tag} {key}")
    return t


def measured_log(log, key):
    """C++ pads the observable name after the RW marker."""
    return log_measurement(re.sub(r"(?m)^\s*RW\s+", "RW ", log), "RW " + key)


def check_reference(t):
    old, origin = published_reference()
    require(set(t) == set(origin) | {"P_im", "pbp_im"}, "unexpected replay schema")
    diffs = {k:max(abs(x-y) for x,y in zip(t[k],origin[k])) for k in origin}
    require(diffs["traj"] == diffs["acc"] == 0 and max(diffs.values()) < 1e-7,
            "HMC A does not match the original records. Keep the analyses separate.")
    # Use exactly the original 84 records and centering. A distinction between
    # projected and full estimators matters for P and pbp only.
    w = complex_column(t, "phase")[:84]
    results, shifts = {}, {}
    for key in OBS:
        z = complex_column(t, key)[:84]
        proxy = [x.real for x in z] if key != "nq" else z
        value, se, _ = ratio(w, proxy, 7, True)
        require(max(abs(a-b) for a,b in zip(old[key],(value.real,se))) < 1e-7,
                "historical scales did not reproduce")
        value, se, _ = ratio(w, z, 7, True)
        results[key] = (value.real, se)
        # Compute a paired difference, so the denominator and all fluctuations
        # common to the two estimates are retained in every jackknife replica.
        delta, ds, _ = ratio(w, [x-y for x,y in zip(z,proxy)], 7, True)
        require(abs(value.real-old[key][0]-delta.real) < 1e-7, "paired shift")
        shifts[key] = (delta.real, ds)
    return diffs, old, results, shifts


def hmc_markdown(t):
    tag = "A"
    diffs, old, results, shifts = check_reference(t)
    out = ["# Additional checks at mu a = 0.30", "",
           "Generated by `python3 review_extended.py` from the CSV files in `data/revision/`. "
           "No old scalar trajectory contributes to a corrected trajectory. Scales are conditional "
           "finite-run diagnostics and do not account for initial transients or wrong convergence.", "",
           "## Same-record reweighting check", "",
           "A uses the original HMC stream. It includes both missing imaginary components. "
           "The following are maximum absolute differences across the 90 measurements for each "
           "original column. Small differences can arise from floating-point libraries and CSV rounding.", "",
           "| Column | Max difference |", "|---|---:|"]
    for k, d in diffs.items():
        out.append(f"| {k} | {d:.3g} |")
    out.extend(["", "On the original 84-row interval use 12 blocks of seven and center the "
                "delete-one ratios on the full estimate, as in the old analysis. The shift is "
                "full minus original on the same rows. Its scale deletes the same blocks from both.", "",
                "| Observable | Original | Scale | Full complex | Scale | Paired shift | Paired scale |",
                "|---|---:|---:|---:|---:|---:|---:|"])
    for q in OBS:
        out.append(f"| {q} | " + " | ".join(f"{x:.8f}" for x in (*old[q],*results[q],*shifts[q])) + " |")
    out.extend(["", "### Archived CL against the restored 84-row comparison", "",
                "D uses the historical scales in quadrature as in Section 4.2. "
                "The uncorrected scalar traces are retained here purely to isolate the reference change.", "",
                "| Run | Observable | CL | Full RW | Difference | Combined scale | D |",
                "|---|---|---:|---:|---:|---:|---:|"])
    for k, q, v, _, r, _, gap, scale, d in comparison(old_runs(),results):
        out.append(f"| {k} | {q} | {v:.8f} | {r:.8f} | {gap:+.8f} | {scale:.8f} | {d:+.3f} |")
    out.extend(["", "## HMC sensitivity checks", "",
                "The 90 records of A are analyzed together, with the full complex numerator and "
                "denominator. The block length is in measurements taken every second trajectory. "
                "Each block is deleted jointly. Scales below are centered on the mean of the "
                "delete-one ratios. The real and imaginary parts refer to the same complex ratio. "
                "The C++ log's separate 20 x 4 convention uses 80 of the 90 records and is "
                "cross-checked by the script.", "",
                "| HMC | Quantity | Re | Im | Block | Scale Re | Scale Im |",
                "|---|---|---:|---:|---:|---:|---:|"])
    w = complex_column(t, "phase")
    for q in ("phase",)+OBS:
        for width in (5, 10, 15):
            z = complex_column(t, q)
            est, sr, si = ratio([1.]*len(w) if q=="phase" else w, z, width)
            out.append(f"| {tag} | {q} | {est.real:+.8f} | {est.imag:+.8f} | "
                       f"{width} | {sr:.8f} | {si:.8f} |")
    out.extend(["", "### HMC split histories", "",
                "Each half uses 45 records. The last three columns show the real parts after full complex division.", "",
                "| HMC | Half | Mean Re phase | Mean Im phase | RW P | RW pbp | RW nq |",
                "|---|---|---:|---:|---:|---:|---:|"])
    for half in range(2):
        seg = slice(half*45, (half+1)*45)
        w = complex_column(t, "phase")[seg]
        phase = sum(w)/len(w)
        vals = [ratio(w, complex_column(t, q)[seg],5)[0].real for q in OBS]
        out.append(f"| {tag} | {half+1} | {phase.real:+.6f} | {phase.imag:+.6f} | " +
                   " | ".join(f"{v:+.7f}" for v in vals) + " |")
    out.extend(["", "## Preparation of start B", "",
                "The four batches are consecutive. The first begins hot. Each row reports "
                "the first and last measured real plaquette within a batch of 20 trajectories. "
                "The final trajectory of each batch falls after its last measurement. "
                "Acceptance fractions cover all 20 trajectories. These initialization records "
                "do not enter the reweighting comparison.", "",
                "| Seed | Trajectories | Acceptance | First P | Last measured P |",
                "|---:|---:|---:|---:|---:|"])
    for seed in range(1102,1106):
        path = RUNDIR / "hot_B" / f"{seed}.csv"
        prep = read(path)
        log = path.with_suffix(".log").read_text().splitlines()[0]
        meta = dict(re.findall(r"(\w+)=(\S+)", log))
        require(prep["traj"] == list(range(0,20,2)) and int(meta["nmeas"]) == 10
                and float(meta["mu"]) == 0.30, f"B initialization {seed}")
        out.append(f"| {seed} | 20 | {float(meta['acc']):.2f} | "
                   f"{prep['P_re'][0]:.7f} | {prep['P_re'][-1]:.7f} |")
    source = read(DATA / "w1_mu030_sc_poly.csv")
    replay = read(RUNDIR / "legacy_prefix.csv")
    summary = (RUNDIR / "legacy_prefix.log").read_text().splitlines()[0]
    require("stepper=rk2-legacy " in summary and "seed=503 " in summary and
            "fail=0 " in summary and replay["step"] == [200,210] and
            source.keys() == replay.keys(), "legacy scalar replay metadata")
    change = max(abs(v - source[k][i]) for k,xs in replay.items() for i,v in enumerate(xs))
    out.extend(["", "## Scalar legacy replay check", "",
                "With the original fixed positive signs, seed 503 and the final zero-density "
                "field from seed 101, the maximum absolute difference across all exported "
                f"columns at steps 200 and 210 versus `w1_mu030_sc_poly.csv` is {change:.4g}. "
                "This checks the archived update only. The two records are excluded from "
                "the corrected time series."])
    return out


def corrected_trace(tag, kernel="sc_poly"):
    path = RUNDIR / f"cl_{kernel}_{tag}.csv"
    t = read(path)
    log = path.with_suffix(".log").read_text()
    segments = re.split(r"(?m)(?=^CL_SUMMARY )", log.strip())[1:]
    nprod = {"A": 6, "B": 6}[tag]
    require(len(segments) == 1+nprod, f"missing segments in {kernel} chain {tag}")
    firstseed = {"sc_poly": {"A": 1503, "B": 2503},
                 "sc_codd": {"A": 3503, "B": 4503}}[kernel][tag]
    require(t["step"] == list(range(0,200+400*nprod,20)), f"{kernel} {tag} cadence")
    require(abs(initial_plaquette(tag)-complex_column(t,"P")[0]) < 6e-10,
            f"first CL row does not match starting links for {kernel} {tag}")
    row = 0
    for i, summary in enumerate(segments):
        cfg = dict(re.findall(r"(\w+)=(\S+)", summary.splitlines()[0]))
        n = 10 if i == 0 else 20
        expect = {"Ns":"4", "Nt":"4", "stepper":"rk2", "cool":"10", "force_schur":"1",
                  "seed":str(firstseed+i), "therm":"0", "steps":str(20*n), "meas":"20",
                  "fail":"0", "nmeas":str(n)}
        require(all(cfg[k] == v for k,v in expect.items()) and float(cfg["eps"]) == .002
                and float(cfg["mu"]) == .3 and float(cfg["beta"]) == 4.8
                and float(cfg["mq"]) == .1, f"unexpected CL parameters {kernel} {tag} segment {i}")
        for key in ("NU", "P", "pbp", "nq", "LK_P", "LK_pbp", "LK_nq", "L1_P", "L1_pbp", "L1_nq"):
            v, _ = log_measurement(summary,key)
            obs = t[key if key=="NU" else key+"_re"][row:row+n]
            require(math.isclose(mean(obs), v, rel_tol=2e-8, abs_tol=7e-7), f"{kernel} {tag} log mean {key}")
        row += n
    return t


def corrected_markdown(kernel="sc_poly"):
    traces = {tag:corrected_trace(tag, kernel) for tag in ("A", "B")}
    require(traces["A"]["P_re"][0] != traces["B"]["P_re"][0], "same starting plaquette")
    out = [f"## Longer {kernel} tests with corrected signs", "",
           "The starting fields are the respective final HMC fields. The script verifies unitarity "
           "and unit determinant of each saved starting link, and recovers both complex plaquettes "
           "at step zero from these links within 6e-10. Each run has one 200-step initial segment "
           "followed by 400-step segments. We use every measurement from step 200 onward, "
           "without assuming thermalization. The measurement interval is 0.04 and the "
           "duration T includes the last measurement interval.",
           "", "| Chain | Retained n | T | Initial P | Initial pbp | Initial NU | Max measured NU after cut | "
           "Max measured Nkern after cut | Count above 50 |",
           "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    retained = {}
    for tag, t in traces.items():
        kept = {key: xs[10:] for key,xs in t.items()}
        retained[tag] = kept
        n = len(kept["step"])
        out.append(f"| {tag} | {n} | {n*.04:.1f} | {t['P_re'][0]:.8f} | {t['pbp_re'][0]:.8f} | {t['NU'][0]:.5g} | "
                   f"{max(kept['NU']):.7f} | {max(kept['Nkern']):.5f} | "
                   f"{sum(x > 50 for x in kept['Nkern'])} |")
    out.extend(["", "### Successive 0.8-unit windows of each retained history", "",
                "Each window contains 20 observations. The reported observables are real parts.", "",
                "| Run | Window | NU | P | pbp | nq | L_K P | L_1 P | L_K pbp | L_K nq |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"])
    observables = ("NU","P_re","pbp_re","nq_re","LK_P_re","L1_P_re","LK_pbp_re","LK_nq_re")
    for tag, t in retained.items():
        for i, group in enumerate(zip(*(parts(t[key],len(t[key])//20) for key in observables)),1):
            out.append(f"| {tag} | {i} | "+" | ".join(f"{v:+.7f}" for v in group)+" |")
    out.extend(["", "### Matched production times and sensitivity to the initial cut", "",
                "Each pair begins at the indicated step and spans the same Langevin time T. "
                "The first two pairs reproduce the durations of the archived runs. "
                "The final pairs give the longest common window after each cut. "
                "Each line is a separate time average. The windows overlap.", "",
                "| Chain | Cut (steps) | T | n | NU | P | pbp | nq | L_K P |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|"])
    common = min(len(t["step"]) for t in traces.values())
    ranges = [(10,60), (10,70), (0,common), (10,common), (30,common)]
    for i,j in dict.fromkeys(ranges):
        if j > common or j <= i:
            continue
        for tag, t in traces.items():
            vals = [mean(t[key][i:j]) for key in observables[:5]]
            out.append(f"| {tag} | {20*i} | {(j-i)*.04:.1f} | {j-i} | "
                       + " | ".join(f"{v:+.7f}" for v in vals) + " |")
    out.extend(["", "### Means, halves and blocking sensitivity", "",
                "b is the number of successive measurements in each block. Reported scales are "
                "the sample SD of nonoverlapping block means divided by the square root of "
                "the block count. The b = 20 blocks are exactly the windows above. "
                "These describe fluctuations within the indicated window only.", "",
                "| Run | Quantity | First half | Last half | All | b = 1 | b = 5 | b = 10 | b = 20 |",
                "|---|---|---:|---:|---:|---:|---:|---:|---:|"])
    for tag,t in retained.items():
        for key in observables + ("L1_pbp_re","L1_nq_re","P_im","pbp_im","nq_im"):
            xs=t[key]
            vals = parts(xs,2) + [mean(xs)] + [block_se(xs,b) for b in (1,5,10,20)]
            out.append(f"| {tag} | {key} | "+" | ".join(f"{v:+.7f}" for v in vals)+" |")
    out.extend(["", "### Sensitivity to serial correlation", "",
                "For a second scale estimate, use the sample standard deviation divided by "
                "sqrt(n) and multiply by sqrt(2 tau). The window sum for tau starts at 1/2 "
                "and adds the lag correlations until W >= 5 tau or W = floor(n/4). "
                "Each lag covariance uses n minus lag pairs and the overall sample mean. "
                "The normalized sum uses the variance with divisor n. We floor tau at 1/2, "
                "as in `analyze_runs.py`. Cap indicates that the first stopping condition "
                "was never met. Times are in measurement intervals. "
                "Secular change can mimic autocorrelation and invalidate this scale.", "",
                "| Run | Quantity | W | Cap | tau | Independent scale | Window scale |",
                "|---|---|---:|---|---:|---:|---:|"])
    for tag, t in retained.items():
        for key in observables:
            tau, window, capped = autocorr_window(t[key])
            naive = block_se(t[key], 1)
            out.append(f"| {tag} | {key} | {window} | {'yes' if capped else 'no'} | {tau:.3f} "
                       f"| {naive:.7f} | {naive*math.sqrt(2*tau):.7f} |")
    out.extend(["", "### Cutoff sensitivity", "",
                "Retained measurements contribute their real generator values to a sum divided by "
                "the full post-cut count for that chain. This normalization is independent of the number passing each cutoff.", "",
                "| Run | Cut | Count | L_K P | L_K pbp | L_K nq |", "|---|---|---:|---:|---:|---:|"])
    nu_cuts = (("NU", .02), ("NU", .05), ("NU", .10))
    if kernel == "sc_codd":
        nu_cuts = nu_cuts + (("NU", .20), ("NU", .50))
    cuts = nu_cuts + (("Nkern", 20), ("Nkern", 50), ("Nkern", 100), ("Nkern", 250), ("Nkern", math.inf))
    for tag, t in retained.items():
        for key, limit in cuts:
            flags = [y<limit for y in t[key]]
            vals = [sum(x for x,ok in zip(t[f"LK_{q}_re"],flags) if ok)/len(flags) for q in OBS]
            out.append(f"| {tag} | {key} < {limit} | {sum(flags)} | "
                       +" | ".join(f"{v:+.7f}" for v in vals)+" |")
    return out


def zero_density_markdown():
    out = ["## Corrected zero-density scalar controls on 4^4", "",
           "Matching the archived `w2_mu000_*` cadence (100 initial steps, 80 measurements "
           "every 10 steps at eps = 0.002, no cooling, T = 1.6) from `start_A.bin` using the "
           "corrected scalar RK2 stepper (`--stepper rk2`, seeds 8503 and 8603). Unitarity "
           "norms stay below 2e-28. Scales use 20 blocks of four (b = 4, matching Section 3) "
           "and four blocks of 20 (b = 20).", "",
           "| Kernel | Max NU | P (b = 4) | P (b = 20) | pbp (b = 4) | pbp (b = 20) | L_K P (b = 4) | L_1 P (b = 4) |",
           "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for kernel, seed in (("sc_poly", "8503"), ("sc_codd", "8603")):
        path = RUNDIR / f"cl_mu0_{kernel}.csv"
        t = read(path)
        log = path.with_suffix(".log").read_text()
        cfg = dict(re.findall(r"(\w+)=(\S+)", log.splitlines()[0]))
        expect = {"Ns": "4", "Nt": "4", "stepper": "rk2", "cool": "0", "force_schur": "1",
                  "seed": seed, "therm": "100", "steps": "800", "meas": "10", "fail": "0", "nmeas": "80"}
        require(all(cfg[k] == v for k, v in expect.items()) and float(cfg["mu"]) == 0.0
                and float(cfg["eps"]) == 0.002 and float(cfg["beta"]) == 4.8
                and float(cfg["mq"]) == 0.1, f"unexpected mu=0 parameters for {kernel}")
        require(t["step"] == list(range(100, 900, 10)), f"mu=0 {kernel} cadence")
        require(max(t["NU"]) < 2e-28, f"mu=0 {kernel} left SU(3)")
        for key in ("P", "pbp", "LK_P", "L1_P"):
            v, _ = log_measurement(log, key)
            require(math.isclose(mean(t[key + "_re"]), v, rel_tol=2e-8, abs_tol=7e-7),
                    f"mu=0 {kernel} log mean {key}")
        out.append(
            f"| {kernel}, corrected | {max(t['NU']):.4g} | "
            f"{mean(t['P_re']):.7f} ± {block_se(t['P_re'], 4):.7f} | {block_se(t['P_re'], 20):.7f} | "
            f"{mean(t['pbp_re']):.7f} ± {block_se(t['pbp_re'], 4):.7f} | {block_se(t['pbp_re'], 20):.7f} | "
            f"{mean(t['LK_P_re']):+.7f} ± {block_se(t['LK_P_re'], 4):.7f} | "
            f"{mean(t['L1_P_re']):+.7f} ± {block_se(t['L1_P_re'], 4):.7f} |"
        )
    return out


def markdown():
    return "\n".join(hmc_markdown(hmc())+[""]+corrected_markdown("sc_poly")+[""]+corrected_markdown("sc_codd")+[""]+zero_density_markdown()) + "\n"


if __name__ == "__main__":
    output(markdown(), HERE / "audit_extended.md")
