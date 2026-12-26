#!/usr/bin/env python3
"""Reproduce the four lattice settings, shooting, WHAM and sensitivities.

The R-prefixed keys are identifiers from the original run design. No phase
assignment or four-way classification is performed here. One CPU thread.
"""
import argparse, csv, json, math, os, shutil, subprocess

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)
WORK_DIR = os.path.abspath(".tmp/nucl-2step")
os.makedirs(WORK_DIR, exist_ok=True)

BIN = os.path.join(WORK_DIR, "solute_lattice")
SRC = os.path.join(OUT_DIR, "solute_lattice.cpp")
if (not os.path.exists(BIN)) or (os.path.getmtime(SRC) > os.path.getmtime(BIN)):
    subprocess.check_call(["g++", "-O3", "-std=c++17", "-fopenmp", SRC, "-o", BIN])


def run_cmd(args):
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, check=True)
    return p.stdout.strip()


def parse_summary(path):
    with open(path) as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    meta = {}
    for tok in lines[0].split():
        k, v = tok.split("=")
        try:
            meta[k] = float(v)
        except ValueError:
            meta[k] = v
    prof = []
    for ln in lines[2:]:
        parts = ln.split()
        prof.append({
            "c": int(parts[0]), "eq_w": float(parts[1]), "eq_a": float(parts[2]),
            "tpe_n": float(parts[3]), "tpe_a": float(parts[4]), "da_tpe": float(parts[5]),
            "kl_c": float(parts[6]), "cross_rot": int(parts[7]), "cross_ins": int(parts[8]),
        })
    return meta, prof


def parse_committor(csv_path):
    rows = []
    with open(csv_path) as f:
        for r in csv.DictReader(f):
            rows.append({k: float(v) for k, v in r.items()})
    by_a = {}
    for r in rows:
        k = int(r["a_tgt"])
        by_a.setdefault(k, []).append(r)
    bins = []
    for k in sorted(by_a):
        grp = by_a[k]
        toB = sum(x["toB"] for x in grp)
        toA = sum(x["toA"] for x in grp)
        undec = sum(x["undec"] for x in grp)
        tot = toB + toA
        qm = toB / tot if tot > 0 else 0.0
        # Descriptive across-configuration SE, ignoring serial correlations.
        q_cfgs = np.array([x["q_hat"] for x in grp])
        se_cfg = float(np.std(q_cfgs, ddof=1) / math.sqrt(len(q_cfgs))) if len(q_cfgs) > 1 else 0.0
        se_bin = math.sqrt(qm * (1.0 - qm) / tot) if tot > 0 else 0.0
        bins.append({
            "a_tgt": k, "n_cfg": len(grp),
            "c0_mean": float(np.mean([x["c0"] for x in grp])),
            "a0_mean": float(np.mean([x["a0"] for x in grp])),
            "toB": int(toB), "toA": int(toA), "undec": int(undec),
            "q_mean": float(qm), "q_se_cfg": se_cfg, "q_se_bin": float(se_bin),
        })
    return bins


def run_wham_2d(win_files, c_max=30, a_max=80, max_iter=20000, tol=1e-6):
    """Iterate the 2D WHAM equations for sparse umbrella histograms."""
    wins = []
    for fp in win_files:
        with open(fp) as f:
            hdr = f.readline().strip().lstrip("#").split()
            meta = dict(t.split("=") for t in hdr)
            ct, at = float(meta["ctgt"]), float(meta["atgt"])
            kc, ka = float(meta["kc"]), float(meta["ka"])
            counts = {}
            tot = 0.0
            for ln in f:
                c, a, cnt = ln.split()
                c, a, cnt = int(c), int(a), float(cnt)
                if c <= c_max and a <= a_max:
                    counts[(c, a)] = cnt
                    tot += cnt
            if tot > 0:
                wins.append((ct, at, kc, ka, tot, counts))
    all_bins = sorted({b for w in wins for b in w[5]})
    bin_idx = {b: i for i, b in enumerate(all_bins)}
    nbins = len(all_bins)
    nw = len(wins)
    C_tot = np.zeros(nbins)
    N_w = np.array([w[4] for w in wins])
    U_mat = np.zeros((nw, nbins))
    cs = np.array([b[0] for b in all_bins], dtype=float)
    as_ = np.array([b[1] for b in all_bins], dtype=float)
    for iw, (ct, at, kc, ka, tot, counts) in enumerate(wins):
        U_mat[iw, :] = 0.5 * kc * (cs - ct) ** 2 + 0.5 * ka * (as_ - at) ** 2
        for b, cnt in counts.items():
            C_tot[bin_idx[b]] += cnt
    exp_negU = np.exp(-U_mat)
    f_w = np.zeros(nw)
    change_500 = None
    for iteration in range(1, max_iter + 1):
        denom = np.dot(N_w * np.exp(f_w), exp_negU)
        P = C_tot / np.maximum(denom, 1e-300)
        f_new = -np.log(np.maximum(np.dot(exp_negU, P), 1e-300))
        f_new -= f_new[0]
        change = float(np.max(np.abs(f_new - f_w)))
        if iteration == 500:
            change_500 = change
        if change < tol:
            f_w = f_new
            break
        f_w = f_new
    if change >= tol:
        raise RuntimeError("WHAM fixed point did not reach the requested tolerance")
    F_dict = {}
    F_min = -math.log(max(float(np.max(P)), 1e-300))
    for i, (c, a) in enumerate(all_bins):
        if C_tot[i] > 0:
            F_dict[(c, a)] = -math.log(P[i]) - F_min
    info = {"iterations": iteration, "last_change": change, "tolerance": tol,
            "converged": change < tol, "change_at_500_if_reached": change_500,
            "c_max": c_max, "a_max": a_max, "window_offsets": f_w.tolist()}
    # Archive the bins used by the estimator. Columns are target c,a, force
    # constants kc,ka, sampled c,a and count. Rejected blocks are retained.
    archive = np.array([(ct, at, kc, ka, c, a, count)
                        for ct, at, kc, ka, _, counts in wins
                        for (c, a), count in counts.items()])
    return F_dict, info, archive


def run_umbrella():
    # 3. Umbrella sampling of a finite largest-cluster profile at c=0.
    print("=== 3. 2D US + WHAM at c=0 ===", flush=True)
    us_out, histograms = {}, {}
    for name, ji, jc, mu, pr, a_list in [
        ("R0_nonwetting",   0.00, 1.80, -4.45, 0.50, [0, 5, 10, 16, 22]),
        ("R1_wet_fast_rot", 0.55, 1.25, -4.65, 0.80, [0, 8, 16, 26, 38, 52]),
        ("R3_ripening",     0.95, 0.85, -5.08, 0.50, [0, 10, 22, 36, 55, 78, 105]),
    ]:
        def run_win(idx_a):
            iw, at = idx_a
            fp = os.path.join(WORK_DIR, f"us_{name}_a{at}.txt")
            run_cmd([
                "--mode", "us", "--L", 16, "--Q", 6, "--mden", 3, "--mcry", 4,
                "--Jiso", ji, "--Jcry", jc, "--mu", mu, "--prot", pr,
                "--ctgt", 0, "--atgt", at, "--kc", 0.50, "--ka", 0.04,
                "--eqblocks", 500, "--nblocks", 2500, "--submoves", 64,
                "--seed", 500 + iw, "--out", fp
            ])
            return fp
        wfiles = [run_win(pair) for pair in enumerate(a_list)]
        Fd, info, histograms[name] = run_wham_2d(wfiles, c_max=10, a_max=140)
        # Reference the first sampled a in this slice, not necessarily zero.
        c0_prof = sorted([(a, F) for (c, a), F in Fd.items() if c == 0])
        if c0_prof:
            f0 = c0_prof[0][1]
            c0_prof = [(a, float(F - f0)) for a, F in c0_prof]
        us_out[name] = {"F_c0_profile": c0_prof, "wham": info}
        if c0_prof:
            a_end, f_end = c0_prof[-1]
            print(f"  US {name}: c=0 profile spans a=[{c0_prof[0][0]}..{a_end}], F(0,a_end)={f_end:.2f}, max={max(x[1] for x in c0_prof):.2f}", flush=True)
    np.savez_compressed(os.path.join(DATA_DIR, "umbrella_windows.npz"), **histograms)
    return us_out


def run_all():
    out = {"scope": "Four parameter settings. Historical R prefixes are identifiers only.",
           "reference": "eq_* and rho_sol are stopped-path summaries. rho_sol conditions on c=0."}
    # Keep the historical key production_4regimes for compatibility.
    print("=== 1. Four settings, first passages (100 launches per setting, L=16) ===", flush=True)
    audit = {}
    reg_specs = [
        ("R0_nonwetting",   0.00, 1.80, -4.45, 0.50, 100, 4500),
        ("R1_wet_fast_rot", 0.55, 1.25, -4.65, 0.80, 100, 4500),
        ("R2_wet_slow_rot", 0.55, 1.25, -4.65, 0.10, 100, 4500),
        ("R3_ripening",     0.95, 0.85, -5.08, 0.50, 100, 4500),
    ]
    reg_out = {}
    for name, ji, jc, mu, pr, npa, msw in reg_specs:
        pref = os.path.join(WORK_DIR, f"prod_{name}")
        line = run_cmd([
            "--mode", "mfpt", "--L", 16, "--Q", 6, "--mden", 3, "--mcry", 4,
            "--Jiso", ji, "--Jcry", jc, "--mu", mu, "--prot", pr,
            "--npaths", npa, "--maxsw", msw, "--cB", 25, "--threads", 1, "--seed", 101,
            "--audit", 1, "--out", pref
        ])
        print(" ", line, flush=True)
        meta, prof = parse_summary(pref + "_summary.txt")
        reg_out[name] = {"meta": meta, "profile": prof}
        # Compact raw sums and stopped reactive segments for the cutoff audit.
        # reference columns: launch, c, total stride, sum(stride*a)
        # paths columns: launch, c, a, in observation order
        for what in ("reference", "paths"):
            arr = np.loadtxt(pref + "_" + what + ".txt", dtype=np.int64, ndmin=2)
            audit[name + "_" + what] = arr
    np.savez_compressed(os.path.join(DATA_DIR, "lattice_paths.npz"), **audit)
    out["production_4regimes"] = reg_out

    # 2. Four targets for a per setting, 48 configurations x 80 shots.
    print("=== 2. Shooting from biased samples targeting c=10 ===", flush=True)
    shoot_specs = [
        ("R0_nonwetting",   0.00, 1.80, -4.45, 0.50, 10, "0,6,14,24"),
        ("R1_wet_fast_rot", 0.55, 1.25, -4.65, 0.80, 10, "0,12,26,44"),
        ("R2_wet_slow_rot", 0.55, 1.25, -4.65, 0.10, 10, "0,12,26,44"),
        ("R3_ripening",     0.95, 0.85, -5.08, 0.50, 10, "0,20,60,120"),
    ]
    shoot_out = {}
    for name, ji, jc, mu, pr, cs, ag in shoot_specs:
        pref = os.path.join(WORK_DIR, f"shoot_{name}")
        line = run_cmd([
            "--mode", "shoot", "--L", 16, "--Q", 6, "--mden", 3, "--mcry", 4,
            "--Jiso", ji, "--Jcry", jc, "--mu", mu, "--prot", pr,
            "--cshoot", cs, "--agrid", ag, "--cB", 25, "--cA", 0,
            "--nconfigs", 48, "--mshots", 80, "--threads", 1, "--seed", 303,
            "--out", pref
        ])
        print(" ", line, flush=True)
        dst = os.path.join(DATA_DIR, f"committor_{name}.csv")
        shutil.copyfile(pref + "_committor.csv", dst)
        bins = parse_committor(dst)
        G_q = bins[-1]["q_mean"] - bins[0]["q_mean"]
        G_q_se = math.sqrt(bins[-1]["q_se_cfg"] ** 2 + bins[0]["q_se_cfg"] ** 2)
        shoot_out[name] = {"c_shoot": cs, "bins": bins, "G_q": G_q, "G_q_se": G_q_se}
        print(f"    -> G_q(a_hi - a_lo) = {G_q:+.3f} +- {G_q_se:.3f}", flush=True)
    out["committor_shooting"] = shoot_out

    out["us_wham_c0"] = run_umbrella()

    # 4. Size sensitivity for the first two settings
    print("=== 4. Size sensitivity L=12,16,20,24 ===", flush=True)
    fss = {}
    for name, ji, jc, mu, pr in [
        ("R0_nonwetting",   0.00, 1.80, -4.45, 0.50),
        ("R1_wet_fast_rot", 0.55, 1.25, -4.65, 0.80),
    ]:
        rows = []
        for L, npa, msw in [(12, 60, 8000), (16, 60, 4500), (20, 40, 3000), (24, 24, 2000)]:
            pref = os.path.join(WORK_DIR, f"fss_{name}_L{L}")
            line = run_cmd([
                "--mode", "mfpt", "--L", L, "--Q", 6, "--mden", 3, "--mcry", 4,
                "--Jiso", ji, "--Jcry", jc, "--mu", mu, "--prot", pr,
                "--npaths", npa, "--maxsw", msw, "--cB", 25, "--threads", 1, "--seed", 700 + L,
                "--out", pref
            ])
            print(" ", line, flush=True)
            meta, _ = parse_summary(pref + "_summary.txt")
            rows.append(meta)
        fss[name] = rows
    out["finite_size_scaling"] = fss

    # 5. Order-parameter cutoff sensitivity (m_den=2,3,4; m_cry=3,4,5) on R0 vs R1
    print("=== 5. Order-parameter sensitivity ===", flush=True)
    ops = {}
    for tag, md, mc in [("md2_mc4", 2, 4), ("md3_mc4", 3, 4), ("md4_mc4", 4, 4), ("md3_mc3", 3, 3), ("md3_mc5", 3, 5)]:
        pair = {}
        for name, ji, jc, mu, pr in [
            ("R0", 0.00, 1.80, -4.45, 0.50),
            ("R1", 0.55, 1.25, -4.65, 0.80),
        ]:
            pref = os.path.join(WORK_DIR, f"op_{tag}_{name}")
            line = run_cmd([
                "--mode", "mfpt", "--L", 16, "--Q", 6, "--mden", md, "--mcry", mc,
                "--Jiso", ji, "--Jcry", jc, "--mu", mu, "--prot", pr,
                "--npaths", 40, "--maxsw", 4000, "--cB", 25, "--threads", 1, "--seed", 900,
                "--out", pref
            ])
            print(" ", tag, name, line, flush=True)
            meta, _ = parse_summary(pref + "_summary.txt")
            pair[name] = meta
        ops[tag] = pair
    out["op_sensitivity"] = ops

    # 6. Supersaturation sweep J(mu) for R0 vs R1
    print("=== 6. Supersaturation sweep J(mu) ===", flush=True)
    ss = {}
    for name, ji, jc, pr, mus in [
        ("R0", 0.00, 1.80, 0.50, [-4.50, -4.42, -4.34, -4.26]),
        ("R1", 0.55, 1.25, 0.80, [-4.72, -4.65, -4.58, -4.51]),
    ]:
        rows = []
        for mu in mus:
            pref = os.path.join(WORK_DIR, f"ss_{name}_{mu}")
            line = run_cmd([
                "--mode", "mfpt", "--L", 16, "--Q", 6, "--mden", 3, "--mcry", 4,
                "--Jiso", ji, "--Jcry", jc, "--mu", mu, "--prot", pr,
                "--npaths", 40, "--maxsw", 5000, "--cB", 25, "--threads", 1, "--seed", 1100,
                "--out", pref
            ])
            print(" ", line, flush=True)
            meta, _ = parse_summary(pref + "_summary.txt")
            rows.append(meta)
        ss[name] = rows
    out["supersaturation_sweep"] = ss

    return out


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--wham-only", action="store_true",
                     help="rerun only the umbrella windows and update the stored profiles")
    args = cli.parse_args()
    results_path = os.path.join(DATA_DIR, "lattice_results.json")
    if args.wham_only:
        with open(results_path) as f:
            out = json.load(f)
        out["us_wham_c0"] = run_umbrella()
    else:
        out = run_all()
    with open(results_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {DATA_DIR}/lattice_results.json", flush=True)


if __name__ == "__main__":
    main()
