#!/usr/bin/env python3
"""
Deterministic quasistatic (QS) sweep runner for PC-006011.

Compiles epm_dynamic.cpp (if needed) and runs all 36 main QS configurations
in data/qs_summary.tsv plus the 2 dt=0.1 QS convergence checks in
data/qs_convergence.tsv, using explicit, uniform settings:
    --nu2 0.70 --dt 0.2 --warm_strain 12.0 --seed 12345
(with --dt 0.1 for the 2 convergence runs, and --measure_corr 1 on the 10
spatiotemporal-correlation / activity-profile benchmark runs).

All raw outputs are placed in --workdir (default: ./.tmp/qs_raw) and compact
summary tables are written to --data-dir (default: ./data):
  - data/qs_summary.tsv
  - data/qs_convergence.tsv
  - data/qs_corr_prof.tsv
  - data/qs_px_summary.tsv
"""
import argparse
import concurrent.futures
import os
import subprocess
import sys
import time
import numpy as np

# Exact manifest of all 36 primary QS runs (alphabetical by tag, matching data/qs_summary.tsv)
# Tuple: (tag, prop, L, eta, DT, tau_kv, cT, dt, n_aval, measure_corr, seed)
QS_MAIN_RUNS = [
    ("ball_p_32",        "ball",  32, 0.5,  4.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("ball_p_64",        "ball",  64, 0.5,  4.0,  1.0, 2.0, 0.2,  8000, 1, 12345),
    ("ball_u_32",        "ball",  32, 0.0,  4.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("ball_u_64",        "ball",  64, 0.0,  4.0,  1.0, 2.0, 0.2,  8000, 1, 12345),
    ("diff_p_32_DT0.25", "diff",  32, 0.5,  0.25, 1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_p_32_DT16",   "diff",  32, 0.5, 16.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_p_32_DT1",    "diff",  32, 0.5,  1.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_p_32_DT4",    "diff",  32, 0.5,  4.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_p_32_DT64",   "diff",  32, 0.5, 64.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_p_64_DT16",   "diff",  64, 0.5, 16.0,  1.0, 2.0, 0.2,  6000, 0, 12345),
    ("diff_p_64_DT1",    "diff",  64, 0.5,  1.0,  1.0, 2.0, 0.2,  6000, 0, 12345),
    ("diff_p_64_DT64",   "diff",  64, 0.5, 64.0,  1.0, 2.0, 0.2,  6000, 0, 12345),
    ("diff_p_64",        "diff",  64, 0.5,  4.0,  1.0, 2.0, 0.2,  8000, 1, 12345),
    ("diff_u_32_DT0.25", "diff",  32, 0.0,  0.25, 1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_u_32_DT16",   "diff",  32, 0.0, 16.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_u_32_DT1",    "diff",  32, 0.0,  1.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_u_32_DT4",    "diff",  32, 0.0,  4.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_u_32_DT64",   "diff",  32, 0.0, 64.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("diff_u_64_DT16",   "diff",  64, 0.0, 16.0,  1.0, 2.0, 0.2,  6000, 0, 12345),
    ("diff_u_64_DT1",    "diff",  64, 0.0,  1.0,  1.0, 2.0, 0.2,  6000, 0, 12345),
    ("diff_u_64_DT64",   "diff",  64, 0.0, 64.0,  1.0, 2.0, 0.2,  6000, 0, 12345),
    ("diff_u_64",        "diff",  64, 0.0,  4.0,  1.0, 2.0, 0.2,  8000, 1, 12345),
    ("inst_p_128",       "inst", 128, 0.5,  4.0,  1.0, 2.0, 0.2,  6000, 1, 12345),
    ("inst_p_256",       "inst", 256, 0.5,  4.0,  1.0, 2.0, 0.2,  3000, 1, 12345),
    ("inst_p_32",        "inst",  32, 0.5,  4.0,  1.0, 2.0, 0.2, 12000, 0, 12345),
    ("inst_p_512",       "inst", 512, 0.5,  4.0,  1.0, 2.0, 0.2,  1000, 0, 12345),
    ("inst_p_64",        "inst",  64, 0.5,  4.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("inst_u_128",       "inst", 128, 0.0,  4.0,  1.0, 2.0, 0.2,  6000, 1, 12345),
    ("inst_u_256",       "inst", 256, 0.0,  4.0,  1.0, 2.0, 0.2,  3000, 1, 12345),
    ("inst_u_32",        "inst",  32, 0.0,  4.0,  1.0, 2.0, 0.2, 12000, 0, 12345),
    ("inst_u_512",       "inst", 512, 0.0,  4.0,  1.0, 2.0, 0.2,  1000, 0, 12345),
    ("inst_u_64",        "inst",  64, 0.0,  4.0,  1.0, 2.0, 0.2,  8000, 0, 12345),
    ("kv_p_32",          "kv",    32, 0.5,  4.0,  1.0, 2.0, 0.2, 10000, 0, 12345),
    ("kv_p_64",          "kv",    64, 0.5,  4.0,  1.0, 2.0, 0.2,  8000, 1, 12345),
    ("kv_u_32",          "kv",    32, 0.0,  4.0,  1.0, 2.0, 0.2, 10000, 0, 12345),
    ("kv_u_64",          "kv",    64, 0.0,  4.0,  1.0, 2.0, 0.2,  8000, 1, 12345),
]

QS_CONV_RUNS = [
    ("inst_u_64_dt0.1",  "inst",  64, 0.0,  4.0,  1.0, 2.0, 0.1,  8000, 0, 12345),
    ("diff_u_64_dt0.1",  "diff",  64, 0.0,  4.0,  1.0, 2.0, 0.1,  8000, 0, 12345),
]

PX_TAGS = ["inst_u_256", "inst_u_512", "inst_p_256", "diff_u_64", "diff_p_64", "kv_u_64", "ball_u_64"]


def load_aval(fn):
    rows = []
    with open(fn) as f:
        f.readline()
        for line in f:
            p = line.split()
            if len(p) == 11:
                rows.append([float(x) for x in p])
    a = np.array(rows)
    return dict(xmin=a[:, 1], sbar=a[:, 2], S=a[:, 3], T=a[:, 4], Tact=a[:, 5],
                nev=a[:, 6], nuniq=a[:, 7], Rg=a[:, 8], lx=a[:, 9], ly=a[:, 10])


def boot_stat(x, func, n_boot=300, seed=42):
    rng = np.random.default_rng(seed)
    n = len(x)
    v = func(x)
    bs = [func(x[rng.integers(0, n, size=n)]) for _ in range(n_boot)]
    return v, np.std(bs)


def binned_slope(x, y, xlo, xhi, nbins=16):
    m = (x >= xlo) & (x <= xhi) & (y > 0)
    xv, yv = x[m], y[m]
    if len(xv) < 30:
        return np.nan, np.nan
    edges = np.logspace(np.log10(xlo), np.log10(xhi), nbins + 1)
    bx, by, bw = [], [], []
    for i in range(nbins):
        mm = (xv >= edges[i]) & (xv < edges[i + 1])
        c = np.sum(mm)
        if c >= 10:
            bx.append(np.sqrt(edges[i] * edges[i + 1]))
            mu = np.mean(yv[mm])
            by.append(mu)
            se = np.std(yv[mm], ddof=1) / (np.sqrt(c) * mu)
            bw.append(1.0 / max(se, 0.02))
    if len(bx) < 3:
        return np.nan, np.nan
    lx, ly, w = np.log(bx), np.log(by), np.array(bw)
    if len(lx) >= 4:
        p, cov = np.polyfit(lx, ly, 1, w=w, cov=True)
        return p[0], np.sqrt(cov[0, 0])
    return np.polyfit(lx, ly, 1, w=w)[0], np.nan


def compute_qs_metrics(fn, L):
    d = load_aval(fn)
    m = (d["S"] > 1e-6) & (d["T"] > 0)
    S, T, Ta, xm, sb = d["S"][m], d["T"][m], d["Tact"][m], d["xmin"][m], d["sbar"][m]
    S21, S21e = boot_stat(S, lambda z: np.mean(z**2) / np.mean(z))
    S32, S32e = boot_stat(S, lambda z: np.mean(z**3) / np.mean(z**2))
    T21, T21e = boot_stat(T, lambda z: np.mean(z**2) / np.mean(z))
    Tq90, Tq90e = boot_stat(T, lambda z: np.percentile(z, 90))
    Tq95, Tq95e = boot_stat(T, lambda z: np.percentile(z, 95))
    Ta21, Ta21e = boot_stat(Ta, lambda z: np.mean(z**2) / np.mean(z))
    mS = (S >= 4.0) & (S <= 12.0)
    Tfix, Tfixe = (np.mean(T[mS]), np.std(T[mS]) / np.sqrt(np.sum(mS))) if np.sum(mS) >= 10 else (np.nan, np.nan)
    zdf, zdfe = binned_slope(S, T, 2.0, max(10.0, 0.5 * S21))
    delta, deltae = binned_slope(T, S, 4.0, max(15.0, 1.2 * Tq95))
    edges = np.logspace(np.log10(2.0), np.log10(max(8.0, 0.35 * S21)), 14)
    hist, _ = np.histogram(S, bins=edges)
    mids = np.sqrt(edges[:-1] * edges[1:])
    widths = np.diff(edges)
    ok = hist >= 15
    if np.sum(ok) >= 4:
        p, cov = np.polyfit(np.log(mids[ok]), np.log(hist[ok] / widths[ok]), 1, w=np.sqrt(hist[ok]), cov=True)
        tau, taue = -p[0], np.sqrt(cov[0, 0])
    elif np.sum(ok) >= 3:
        tau, taue = -np.polyfit(np.log(mids[ok]), np.log(hist[ok] / widths[ok]), 1)[0], np.nan
    else:
        tau, taue = np.nan, np.nan
    invd = (1.0 / delta) if (delta and np.isfinite(delta) and delta > 0) else np.nan
    return dict(
        L=L, N=len(S), mean_sig=np.mean(sb), mean_xmin=np.mean(xm),
        S2_S1=S21, S2_S1_se=S21e, S3_S2=S32,
        T2_T1=T21, T2_T1_se=T21e, T95=Tq95, T95_se=Tq95e,
        Ta2_Ta1=Ta21, T_fixS=Tfix, T_fixS_se=Tfixe,
        tau=tau, tau_se=taue, z_over_df_TS=zdf, inv_delta_ST=invd,
        T90=Tq90, T90_se=Tq90e,
    )


def summarize_corr_prof(pref, L):
    cfn = pref + "_corr.tsv"
    ae = am = aw = np.nan
    if os.path.exists(cfn):
        cd = np.loadtxt(cfn, comments="#", skiprows=2)
        if cd.ndim == 2 and len(cd) > 0:
            lags = np.unique(cd[:, 0])
            dts, xie, xim, ws = [], [], [], []
            for lag in lags:
                m = cd[:, 0] == lag
                dtv = cd[m, 1][0]
                r = cd[m, 2]
                cax = cd[m, 3]
                ct0 = cd[m, 4]
                ctr = cd[m, 5]
                pos = r >= 1
                rp, cp = r[pos], cax[pos]
                if len(cp) == 0 or cp[0] <= 0:
                    continue
                cn = cp / cp[0]
                idx = np.where(cn <= 0.05)[0]
                kend = idx[0] if len(idx) > 0 else len(cn)
                xi_e = np.nan
                if kend >= 3:
                    sl = np.polyfit(rp[:kend], np.log(cn[:kend]), 1)[0]
                    if sl < 0:
                        xi_e = -1.0 / sl
                neg = np.where((r >= 2) & (ct0 < 0))[0]
                xi_m = r[neg[0]] if len(neg) > 0 else np.nan
                w_val = np.nan
                if ctr[0] > 0:
                    cn_tr = ctr / ctr[0]
                    idx_t = np.where(cn_tr <= 0.1)[0]
                    kt = idx_t[0] if len(idx_t) > 0 else min(len(r), L // 4)
                    if kt >= 3:
                        sl_t = np.polyfit(r[:kt]**2, np.log(cn_tr[:kt]), 1)[0]
                        if sl_t < 0:
                            w_val = np.sqrt(-0.5 / sl_t)
                if np.isfinite(xi_e) and 0.3 < xi_e < L:
                    dts.append(dtv)
                    xie.append(xi_e)
                    xim.append(xi_m)
                    ws.append(w_val)
            dts, xie, xim, ws = map(np.array, (dts, xie, xim, ws))
            me = (dts >= 2) & (dts <= 16) & np.isfinite(xie)
            if np.sum(me) >= 3:
                ae = np.polyfit(np.log(dts[me]), np.log(xie[me]), 1)[0]
            mm = (dts >= 2) & (dts <= 20) & np.isfinite(xim) & (xim > 2)
            if np.sum(mm) >= 3:
                am = np.polyfit(np.log(dts[mm]), np.log(xim[mm]), 1)[0]
            mw = (dts >= 2) & (dts <= 16) & np.isfinite(ws)
            if np.sum(mw) >= 3:
                aw = np.polyfit(np.log(dts[mw]), np.log(ws[mw]), 1)[0]

    pfn = pref + "_prof.tsv"
    w_res = {}
    if os.path.exists(pfn):
        with open(pfn) as f:
            hdr = f.readline().strip().split("\t")
        pd = np.loadtxt(pfn, skiprows=1)
        u = pd[:, 0]
        for wi in [1, 2]:
            if wi < pd.shape[1]:
                nw = int(hdr[wi].split("_n")[1])
                if nw >= 30:
                    y = pd[:, wi]
                    mid = np.mean(y[(u >= 0.4) & (u <= 0.6)])
                    ear = np.mean(y[(u >= 0.05) & (u <= 0.15)])
                    lat = np.mean(y[(u >= 0.85) & (u <= 0.95)])
                    w_res[wi - 1] = (nw, mid / ear, lat / ear)
    return ae, am, aw, w_res


def summarize_px(fn):
    px = np.loadtxt(fn, skiprows=1)
    xm, pdf, cnt = px[:, 0], px[:, 1], px[:, 2]
    m = (xm >= 3e-3) & (xm <= 1.5e-1) & (pdf > 0) & (cnt >= 50)
    if np.sum(m) >= 4:
        p, cov = np.polyfit(np.log(xm[m]), np.log(pdf[m]), 1, cov=True)
        return p[0], np.sqrt(cov[0, 0])
    return np.nan, np.nan


def run_one(args):
    binp, workdir, spec, force = args
    tag, prop, L, eta, DT, tau_kv, cT, dt, n_aval, mcorr, seed = spec
    outp = os.path.join(workdir, tag)
    aval_fn = outp + "_aval.tsv"
    corr_fn = outp + "_corr.tsv"
    need = force or (not os.path.exists(aval_fn)) or (mcorr and not os.path.exists(corr_fn))
    cmd = [
        binp,
        "--mode", "qs",
        "--prop", prop,
        "--L", str(L),
        "--nu2", "0.70",
        "--DT", f"{DT:g}",
        "--tau_kv", f"{tau_kv:g}",
        "--cT", f"{cT:g}",
        "--dt", f"{dt:g}",
        "--eta", f"{eta:g}",
        "--warm_strain", "12.0",
        "--n_aval", str(n_aval),
        "--measure_corr", str(mcorr),
        "--seed", str(seed),
        "--out", outp,
    ]
    t0 = time.time()
    if need:
        subprocess.run(cmd, check=True)
    elapsed = time.time() - t0
    m = compute_qs_metrics(aval_fn, L)
    m["tag"] = tag
    m["prop"] = prop
    m["eta"] = eta
    m["DT"] = DT
    m["dt"] = dt
    m["seed"] = seed
    m["elapsed"] = elapsed
    m["cached"] = not need
    print(
        f"[QS] {tag:18s} ({elapsed:6.1f}s{' cached' if not need else ''}) "
        f"sig={m['mean_sig']:.5f} S2/S1={m['S2_S1']:6.2f} T2/T1={m['T2_T1']:7.2f} T95={m['T95']:6.2f}",
        flush=True,
    )
    return m


def write_summary(path, rows):
    cols = [
        "tag", "L", "N", "mean_sig", "mean_xmin",
        "S2_S1", "S2_S1_se", "S3_S2",
        "T2_T1", "T2_T1_se", "T95", "T95_se",
        "Ta2_Ta1", "T_fixS", "T_fixS_se",
        "tau", "tau_se", "z_over_df_TS", "inv_delta_ST",
        "T90", "T90_se", "seed",
    ]
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            vals = []
            for c in cols:
                v = r[c]
                if isinstance(v, str):
                    vals.append(v)
                elif isinstance(v, (int, np.integer)):
                    vals.append(str(int(v)))
                else:
                    vals.append(f"{float(v):.6g}")
            f.write("\t".join(vals) + "\n")


def main():
    ap = argparse.ArgumentParser(description="Regenerate PC-006011 QS sweep tables.")
    ap.add_argument("--binary", default="./epm_dynamic", help="Path to compiled epm_dynamic binary")
    ap.add_argument("--cpp", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "epm_dynamic.cpp"))
    ap.add_argument("--workdir", default="./_qs_raw", help="Directory for raw *_aval.tsv outputs")
    ap.add_argument("--data-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    ap.add_argument("--workers", type=int, default=2, help="Max concurrent simulation workers")
    ap.add_argument("--force", action="store_true", help="Re-run even if raw files exist")
    ap.add_argument("--skip-conv", action="store_true", help="Skip dt=0.1 convergence runs")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.binary)), exist_ok=True)
    os.makedirs(args.workdir, exist_ok=True)
    os.makedirs(args.data_dir, exist_ok=True)

    if not os.path.exists(args.binary):
        compiled = False
        for lib_arg in ["-lfftw3", "/lib/x86_64-linux-gnu/libfftw3.so.3"]:
            cmd = ["g++", "-O3", "-std=c++20", "-march=native", args.cpp, lib_arg, "-lm", "-o", args.binary]
            if subprocess.run(cmd, stderr=subprocess.DEVNULL).returncode == 0:
                print("Compiled:", " ".join(cmd), flush=True)
                compiled = True
                break
        if not compiled:
            raise RuntimeError("Failed to compile epm_dynamic.cpp with libfftw3")

    all_specs = list(QS_MAIN_RUNS) + ([] if args.skip_conv else list(QS_CONV_RUNS))
    # Schedule heaviest jobs first to minimize 2-core tail latency
    order = sorted(
        all_specs,
        key=lambda s: (s[2]**2 * s[8] * (3.0 if s[1] == "diff" else 1.0) * (2.0 if s[3] > 0 else 1.0) / max(s[4], 0.25)),
        reverse=True,
    )

    results = {}
    t_start = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_one, (args.binary, args.workdir, spec, args.force)) for spec in order]
        for fut in concurrent.futures.as_completed(futs):
            m = fut.result()
            results[m["tag"]] = m

    main_rows = [results[s[0]] for s in QS_MAIN_RUNS]
    write_summary(os.path.join(args.data_dir, "qs_summary.tsv"), main_rows)
    print(f"Wrote {os.path.join(args.data_dir, 'qs_summary.tsv')} ({len(main_rows)} rows)", flush=True)

    if not args.skip_conv:
        conv_rows = [
            results["inst_u_64"],
            results["inst_u_64_dt0.1"],
            results["diff_u_64"],
            results["diff_u_64_dt0.1"],
        ]
        # Record exact dt column in convergence file
        cpath = os.path.join(args.data_dir, "qs_convergence.tsv")
        cols = [
            "tag", "L", "dt", "N", "mean_sig", "S2_S1", "S2_S1_se",
            "T2_T1", "T2_T1_se", "T95", "T95_se", "tau", "z_over_df_TS", "inv_delta_ST", "seed",
        ]
        with open(cpath, "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in conv_rows:
                vals = [str(r[c]) if isinstance(r[c], (str, int, np.integer)) else f"{float(r[c]):.6g}" for c in cols]
                f.write("\t".join(vals) + "\n")
        print(f"Wrote {cpath} ({len(conv_rows)} rows)", flush=True)

    # Extract correlation, profile, and P(x) summaries from raw files
    cp_path = os.path.join(args.data_dir, "qs_corr_prof.tsv")
    with open(cp_path, "w") as f:
        f.write("tag\tL\ta_excite\ta_marginal\ta_width\tw0_n\tw0_mid_ear\tw0_lat_ear\tw1_n\tw1_mid_ear\tw1_lat_ear\n")
        for spec in QS_MAIN_RUNS:
            tag, _, L, _, _, _, _, _, _, mcorr, _ = spec
            if not mcorr:
                continue
            pref = os.path.join(args.workdir, tag)
            ae, am, aw, wres = summarize_corr_prof(pref, L)
            w0 = wres.get(0, (0, np.nan, np.nan))
            w1 = wres.get(1, (0, np.nan, np.nan))
            f.write(
                f"{tag}\t{L}\t{ae:.6g}\t{am:.6g}\t{aw:.6g}\t"
                f"{w0[0]}\t{w0[1]:.6g}\t{w0[2]:.6g}\t{w1[0]}\t{w1[1]:.6g}\t{w1[2]:.6g}\n"
            )
    print(f"Wrote {cp_path}", flush=True)

    px_path = os.path.join(args.data_dir, "qs_px_summary.tsv")
    with open(px_path, "w") as f:
        f.write("tag\tL\ttheta\ttheta_se\n")
        for tag in PX_TAGS:
            L = results[tag]["L"]
            th, the = summarize_px(os.path.join(args.workdir, tag + "_px.tsv"))
            f.write(f"{tag}\t{L}\t{th:.6g}\t{the:.6g}\n")
    print(f"Wrote {px_path}", flush=True)
    print(f"Total elapsed: {time.time() - t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
