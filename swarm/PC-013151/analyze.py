#!/usr/bin/env python3
"""Comprehensive statistical analysis, FSS fits, paired comparisons, and plots for PC-013151."""
import csv, math, os
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figs")
os.makedirs(FIG_DIR, exist_ok=True)

VA_PARAM = "h=0.02_e=1e-10"
Q6_CUT = 0.30

def load_csv(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))

def summarize(vals):
    a = np.asarray(vals, dtype=float)
    n = len(a)
    if n == 0:
        return None
    mu = float(np.mean(a))
    sd = float(np.std(a, ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 1 else 0.0
    var = float(np.var(a, ddof=1)) if n > 1 else 0.0
    if n > 2:
        jk = np.array([np.var(np.delete(a, i), ddof=1) for i in range(n)])
        var_se = float(math.sqrt((n - 1) / n * np.sum((jk - np.mean(jk)) ** 2)))
    else:
        var_se = 0.0
    return {"n": n, "mean": mu, "se": se, "std": sd, "var": var, "var_se": var_se,
            "min": float(np.min(a)), "max": float(np.max(a)), "median": float(np.median(a))}

def is_amorphous(r):
    # Note: for LS/EP where ctol leaves backbone empty (N_nr==0), Q6 was recorded as 0.0
    q6 = float(r["Q6"])
    return q6 < Q6_CUT

def analyze_convergence():
    rows = load_csv(os.path.join(DATA_DIR, "convergence.csv"))
    if not rows:
        return
    print("\n================ CONVERGENCE TABLES (VA-max) ================")
    by_key = defaultdict(dict)
    for r in rows:
        by_key[(int(r["N"]), r["param"])][int(r["seed"])] = r
    for N in sorted({k[0] for k in by_key}):
        print(f"\n--- N = {N} ---")
        ref_param = "h=0.001_e=1e-10" if (N, "h=0.001_e=1e-10") in by_key else "h=0.005_e=1e-10"
        ref = by_key.get((N, ref_param), {})
        print(f"{'param':<20} {'n':>3} {'<phi>':>11} {'SE':>9} {'<f_rat>':>8} {'<|dZ|>':>9} {'n_jam':>6} {'exact':>6} {'med|dphi|':>11} {'max|dphi|':>11} {'wall':>7}")
        for (n_, p), d in sorted(by_key.items()):
            if n_ != N:
                continue
            phis = [float(x["phi"]) for x in d.values()]
            frats = [float(x["f_rat"]) for x in d.values()]
            dzs = [abs(float(x["dZ"])) for x in d.values()]
            nj = sum(int(x["jammed_lp"]) for x in d.values())
            walls = [float(x["wall"]) for x in d.values()]
            diffs = [abs(float(d[s]["phi"]) - float(ref[s]["phi"])) for s in d if s in ref]
            n_exact = sum(1 for x in diffs if x <= 1e-8)
            s = summarize(phis)
            medd = f"{np.median(diffs):.3e}" if diffs else "-"
            maxd = f"{np.max(diffs):.3e}" if diffs else "-"
            nhops = sum(1 for x in d.values() if int(float(x.get("n_hops", 0) or 0)) > 0)
            print(f"{p:<20} {s['n']:>3} {s['mean']:>11.6f} {s['se']:>9.6f} {np.mean(frats):>8.4f} {np.mean(dzs):>9.2e} "
                  f"{nj:>3}/{s['n']:<2} {n_exact:>3}/{len(diffs):<2} {medd:>11} {maxd:>11} {np.mean(walls):>6.2f}s hops={nhops}")

def print_group_table(by_key, groups, title, filt_fn=None):
    print(f"\n================ {title} ================")
    print(f"{'proto':<10} {'param':<18} {'N':>4} {'n':>4} {'<phi>':>10} {'SE':>8} {'std':>8} {'med':>9} {'Var*N':>9} {'<phi_nr>':>9} {'<f_rat>':>7} {'<Q6>':>7} {'cryst%':>6} {'jam%':>6}")
    for key in groups:
        proto, param, N = key
        vals_r = list(by_key[key].values())
        n_tot = len(vals_r)
        n_cryst = sum(1 for x in vals_r if float(x["Q6"]) >= Q6_CUT)
        if filt_fn is not None:
            vals_r = [x for x in vals_r if filt_fn(x)]
        if not vals_r:
            continue
        phis = [float(x["phi"]) for x in vals_r]
        phinr = [float(x["phi_nr"]) for x in vals_r if int(x["N_nr"]) > 0]
        frat = [float(x["f_rat"]) for x in vals_r if int(x["N_nr"]) > 0]
        q6 = [float(x["Q6"]) for x in vals_r if int(x["N_nr"]) > 0]
        jam = 100.0 * sum(int(x["jammed_lp"]) for x in vals_r) / len(vals_r)
        s = summarize(phis)
        print(f"{proto:<10} {param:<18} {N:>4} {s['n']:>4} {s['mean']:>10.6f} {s['se']:>8.6f} {s['std']:>8.5f} "
              f"{s['median']:>9.6f} {s['var']*N:>9.5f} {(np.mean(phinr) if phinr else float('nan')):>9.5f} "
              f"{(np.mean(frat) if frat else float('nan')):>7.4f} {(np.mean(q6) if q6 else float('nan')):>7.4f} "
              f"{100.0*n_cryst/n_tot:>5.1f}% {jam:>5.1f}%")

def print_paired(by_key, groups, vp, title, filt_both=None):
    print(f"\n================ {title} ================")
    print(f"{'proto':<10} {'param':<18} {'N':>4} {'n_pair':>6} {'<dphi>':>10} {'SE':>8} {'med_dp':>10} {'frac<0':>7} {'t_stat':>8} {'t_pval':>10} {'w_pval':>10}")
    for key in groups:
        proto, param, N = key
        if proto == "va_max" and param == vp:
            continue
        vd = by_key.get(("va_max", vp, N), {})
        d = by_key[key]
        common = sorted(set(vd.keys()) & set(d.keys()))
        if filt_both is not None:
            common = [s for s in common if filt_both(d[s], vd[s])]
        if len(common) < 3:
            continue
        dp = np.array([float(d[s]["phi"]) - float(vd[s]["phi"]) for s in common])
        s = summarize(dp)
        frac_neg = float(np.mean(dp < 0.0))
        tstat, pval = stats.ttest_1samp(dp, 0.0)
        try:
            if np.allclose(dp, 0.0):
                wpval = 1.0
            else:
                _, wpval = stats.wilcoxon(dp)
        except Exception:
            wpval = float("nan")
        print(f"{proto:<10} {param:<18} {N:>4} {len(common):>6} {s['mean']:>+10.6f} {s['se']:>8.6f} {s['median']:>+10.6f} "
              f"{frac_neg:>7.3f} {tstat:>+8.2f} {pval:>10.2e} {wpval:>10.2e}")

def fit_fss_series(by_key, proto, param, label, filt_fn=None, min_N=32, col="phi"):
    Ns, mus, ses, vars_, vses = [], [], [], [], []
    for N in [16, 32, 64, 128, 256, 512, 1024]:
        d = by_key.get((proto, param, N), {})
        rs = list(d.values())
        if filt_fn is not None:
            rs = [x for x in rs if filt_fn(x)]
        if col == "phi_nr":
            rs = [x for x in rs if int(x["N_nr"]) > 0]
        if len(rs) < 5:
            continue
        s = summarize([float(x[col]) for x in rs])
        Ns.append(N); mus.append(s["mean"]); ses.append(s["se"])
        vars_.append(s["var"]); vses.append(s["var_se"])
    Ns = np.array(Ns, float); mus = np.array(mus); ses = np.array(ses)
    vars_ = np.array(vars_); vses = np.array(vses)
    mask = Ns >= min_N
    if np.sum(mask) < 3:
        return None
    nm, mm, sm = Ns[mask], mus[mask], ses[mask]
    vm, vsm = vars_[mask], vses[mask]
    print(f"\n{label} [{col}], fit N={[int(x) for x in nm]}:")
    infs = []
    for ename, p in [("1/N", 1.0), ("N^-0.65", 0.65), ("N^-1/2", 0.5), ("N^-1/3", 1.0 / 3.0)]:
        def f(N, phi0, c): return phi0 + c * N ** (-p)
        popt, pcov = curve_fit(f, nm, mm, sigma=sm, absolute_sigma=True)
        chi = float(np.sum(((mm - f(nm, *popt)) / sm) ** 2))
        dof = len(nm) - 2
        infs.append(popt[0])
        print(f"  phi_inf ({ename:<7}): {popt[0]:.5f} +/- {math.sqrt(pcov[0,0]):.5f}  c={popt[1]:+.4f}  chi2/dof={chi:.2f}/{dof}")
    print(f"  model-form spread: [{min(infs):.5f}, {max(infs):.5f}] (range {max(infs)-min(infs):.5f})")
    # Variance power law Var = A * N^{-beta}
    def fv(logN, logA, beta): return logA - beta * logN
    okv = (vm > 0) & (vsm > 0)
    if np.sum(okv) >= 3:
        logv_se = vsm[okv] / vm[okv]
        pv, cv = curve_fit(fv, np.log(nm[okv]), np.log(vm[okv]), sigma=logv_se, absolute_sigma=True)
        chiv = float(np.sum(((np.log(vm[okv]) - fv(np.log(nm[okv]), *pv)) / logv_se) ** 2))
        print(f"  Var ~ A N^-beta  : beta={pv[1]:.3f} +/- {math.sqrt(cv[1,1]):.3f}, A={math.exp(pv[0]):.4f}  chi2/dof={chiv:.2f}/{np.sum(okv)-2}")
    return {"Ns": nm, "mus": mm, "ses": sm, "vars": vm, "vses": vsm}

def analyze_results():
    rows = load_csv(os.path.join(DATA_DIR, "results.csv"))
    if not rows:
        return None
    by_key = defaultdict(dict)
    for r in rows:
        by_key[(r["proto"], r["param"], int(r["N"]))][int(r["seed"])] = r
    groups = sorted(by_key.keys(), key=lambda x: (x[0], x[1], x[2]))

    print_group_table(by_key, groups, "ALL SEEDS BY (proto, param, N)")
    print_group_table(by_key, groups, "AMORPHOUS (Q6 < 0.30) BY (proto, param, N)", filt_fn=is_amorphous)
    print_group_table(by_key, groups, "VA-max JAMMED-ONLY (jammed_lp == 1, Q6 < 0.30)",
                      filt_fn=lambda r: int(r["jammed_lp"]) == 1 and is_amorphous(r))

    # Explicit VA-max hop & isostaticity audit across every N
    va_params = sorted({k[1] for k in by_key if k[0] == "va_max" and k[1].startswith("h=")})
    vp = VA_PARAM if VA_PARAM in va_params else (va_params[0] if va_params else None)
    if vp:
        print("\n================ VA-MAX LP-HOP & ISOSTATICITY AUDIT ================")
        tot_am_jam = 0; tot_exact_iso = 0; max_alpha_am = 0.0; non_iso_rows = []
        for N in sorted({k[2] for k in by_key if k[0] == "va_max" and k[1] == vp}):
            rs = list(by_key[("va_max", vp, N)].values())
            n_tot = len(rs)
            n_jlp = sum(int(x["jammed_lp"]) for x in rs)
            n_sj = sum(1 for x in rs if str(x["solver_jammed"]) == "1")
            n_hop = sum(1 for x in rs if int(float(x.get("n_hops", 0) or 0)) > 0)
            am_j = [x for x in rs if int(x["jammed_lp"]) == 1 and is_amorphous(x)]
            am_hop = sum(1 for x in am_j if int(float(x.get("n_hops", 0) or 0)) > 0)
            tot_am_jam += len(am_j)
            for x in am_j:
                max_alpha_am = max(max_alpha_am, float(x["lp_alpha"]))
                if abs(float(x["dZ"])) < 1e-5:
                    tot_exact_iso += 1
                else:
                    non_iso_rows.append((N, int(x["seed"]), int(x["N_nr"]), float(x["dZ"])))
            print(f"  N={N:3d}: total={n_tot:3d}, jammed_lp={n_jlp:3d}/{n_tot}, solver_jammed=1:{n_sj:3d}/{n_tot}, "
                  f"used_hops={n_hop:2d}/{n_tot} | amorphous jam=1: n={len(am_j):3d} (used_hops={am_hop})")
        print(f"  Isostaticity (amorphous jam=1): {tot_exact_iso}/{tot_am_jam} exact (dZ=0), "
              f"non-iso={non_iso_rows}, max lp_alpha={max_alpha_am:.3e}")

        # Independent finite-step Lerner ED convergence vs exact VA-max
        lerner_groups = [k for k in groups if k[0] in ("lerner_ed", "va_stepcap")]
        if lerner_groups:
            print("\n================ STEP-CAP & INDEPENDENT LERNER ED CONVERGENCE VS VA-MAX ================")
            print(f"{'proto':<12} {'param':<18} {'N':>4} {'n':>4} {'n_jam':>6} {'med|dphi|':>11} {'mean|dphi|':>11} {'max|dphi|':>11} {'<=1e-8':>7} {'<=1e-5':>7} {'<=1e-3':>7}")
            for proto, param, N in lerner_groups:
                vd = by_key.get(("va_max", vp, N), {})
                dd = by_key[(proto, param, N)]
                cm = sorted(set(vd.keys()) & set(dd.keys()))
                if not cm:
                    continue
                diffs = np.array([abs(float(dd[s]["phi"]) - float(vd[s]["phi"])) for s in cm])
                nj = sum(int(dd[s]["jammed_lp"]) for s in cm)
                print(f"{proto:<12} {param:<18} {N:>4} {len(cm):>4} {nj:>3}/{len(cm):<2} "
                      f"{np.median(diffs):>11.3e} {np.mean(diffs):>11.3e} {np.max(diffs):>11.3e} "
                      f"{np.sum(diffs<=1e-8):>3}/{len(cm):<3} {np.sum(diffs<=1e-5):>3}/{len(cm):<3} {np.sum(diffs<=1e-3):>3}/{len(cm):<3}")

        # Screened LS (phi < 0.650) summary and paired comparison vs LP-jammed amorphous VA-max
        print("\n================ SCREENED LS (phi < 0.650) VS AMORPHOUS JAMMED VA-MAX ================")
        for proto, param, N in groups:
            if proto != "ls":
                continue
            dd = by_key[(proto, param, N)]
            scr = [float(x["phi"]) for x in dd.values() if float(x["phi"]) < 0.650]
            if not scr:
                continue
            ss = summarize(scr)
            vd = by_key.get(("va_max", vp, N), {})
            cm = [s for s in sorted(set(vd.keys()) & set(dd.keys()))
                  if float(dd[s]["phi"]) < 0.650 and is_amorphous(vd[s]) and int(vd[s]["jammed_lp"]) == 1]
            if len(cm) >= 3:
                dp = np.array([float(dd[s]["phi"]) - float(vd[s]["phi"]) for s in cm])
                sp = summarize(dp)
                tstat, pval = stats.ttest_1samp(dp, 0.0)
                _, wpval = stats.wilcoxon(dp)
                print(f"  ls {param:<12} N={N:3d}: scr n={ss['n']:3d} <phi>={ss['mean']:.6f}±{ss['se']:.6f} std={ss['std']:.5f} NVar={ss['var']*N:.5f} | "
                      f"paired n={len(cm):3d} <dphi>={sp['mean']:+.6f}±{sp['se']:.6f} med={sp['median']:+.6f} frac<0={np.mean(dp<0):.3f} t={tstat:+.2f} pt={pval:.2e} pW={wpval:.2e}")
            else:
                print(f"  ls {param:<12} N={N:3d}: scr n={ss['n']:3d} <phi>={ss['mean']:.6f}±{ss['se']:.6f} std={ss['std']:.5f} NVar={ss['var']*N:.5f}")

        print_paired(by_key, groups, vp, f"PAIRED ALL SEEDS: proto - VA-max({vp})")
        print_paired(by_key, groups, vp, f"PAIRED AMORPHOUS (both Q6<0.30): proto - VA-max({vp})",
                     filt_both=lambda r1, r2: is_amorphous(r1) and is_amorphous(r2))
        print_paired(by_key, groups, vp, f"PAIRED AMORPHOUS (proto any jam, VA jam=1): proto - VA-max({vp})",
                     filt_both=lambda r1, r2: is_amorphous(r1) and is_amorphous(r2) and int(r2["jammed_lp"]) == 1)
        print_paired(by_key, groups, vp, f"PAIRED JAMMED-ONLY (both jam=1 & Q6<0.30): proto - VA-max({vp})",
                     filt_both=lambda r1, r2: int(r1["jammed_lp"]) == 1 and int(r2["jammed_lp"]) == 1 and is_amorphous(r1) and is_amorphous(r2))

    print("\n================ FINITE-SIZE SCALING FITS ================")
    if vp:
        fit_fss_series(by_key, "va_max", vp, f"VA-max ({vp}) ALL", min_N=32)
        fit_fss_series(by_key, "va_max", vp, f"VA-max ({vp}) Q6<0.30", filt_fn=is_amorphous, min_N=32)
        fit_fss_series(by_key, "va_max", vp, f"VA-max ({vp}) jam=1 & Q6<0.30",
                       filt_fn=lambda r: int(r["jammed_lp"]) == 1 and is_amorphous(r), min_N=32)
        fit_fss_series(by_key, "va_max", vp, f"VA-max ({vp}) jam=1 & Q6<0.30",
                       filt_fn=lambda r: int(r["jammed_lp"]) == 1 and is_amorphous(r), min_N=32, col="phi_nr")
    for proto, param in [("calippso", "smax=None_r2.2"),
                         ("calippso", "smax=None_r1.7"),
                         ("ep", "th=0.9_tau=2"),
                         ("ep", "th=0.9_tau=5"),
                         ("harm", "fire_d1e-3"),
                         ("ls", "g=1_gauss"),
                         ("ls", "g=10_gauss"),
                         ("ls", "g=100_gauss")]:
        fit_fss_series(by_key, proto, param, f"{proto} ({param}) Q6<0.30", filt_fn=is_amorphous, min_N=32)
        fit_fss_series(by_key, proto, param, f"{proto} ({param}) ALL", min_N=32)
    return by_key, vp

def make_plots(by_key, vp):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        print(f"Plot skipped: {e}")
        return

    series = [
        ("va_max", vp, "VA-max (exact, Q6<0.30)", "o", "tab:red", "-"),
        ("calippso", "smax=None_r1.7", "CALiPPSO (r=1.7)", "s", "tab:blue", "-"),
        ("calippso", "smax=None_r2.2", "CALiPPSO (r=2.2)", "s", "tab:cyan", "--"),
        ("harm", "fire_d1e-3", "Harmonic crunch (FIRE)", "^", "tab:green", "-"),
        ("ep", "th=0.9_tau=2", "EP log crunch (CM23, τ=2)", "D", "tab:purple", "-"),
        ("ls", "g=10_gauss", "Fast LS (γ=10)", "v", "tab:orange", "-"),
        ("ls", "g=1_gauss", "LS (γ=1)", ">", "tab:gray", "--"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5))
    for proto, param, label, mk, col, ls in series:
        if param is None:
            continue
        Ns, mus, ses, vars_, vses = [], [], [], [], []
        for N in [16, 32, 64, 128, 256, 512]:
            d = by_key.get((proto, param, N), {})
            rs = [x for x in d.values() if is_amorphous(x)]
            if proto == "va_max":
                rs_j = [x for x in rs if int(x["jammed_lp"]) == 1]
                if rs_j:
                    rs = rs_j
            if len(rs) < 5:
                continue
            s = summarize([float(x["phi"]) for x in rs])
            Ns.append(N); mus.append(s["mean"]); ses.append(s["se"])
            vars_.append(s["var"]); vses.append(s["var_se"])
        if not Ns:
            continue
        Ns = np.array(Ns, float)
        axes[0].errorbar(Ns ** (-1.0/3.0), mus, yerr=ses, marker=mk, color=col, ls=ls, label=label, capsize=3, lw=1.4)
        axes[1].errorbar(Ns, vars_, yerr=vses, marker=mk, color=col, ls=ls, label=label, capsize=3, lw=1.4)
        if proto != "va_max" and vp is not None:
            pNs, dms, dses = [], [], []
            for N in [32, 64, 128, 256]:
                vd = by_key.get(("va_max", vp, N), {})
                dd = by_key.get((proto, param, N), {})
                cm = [s for s in sorted(set(vd.keys()) & set(dd.keys()))
                      if is_amorphous(dd[s]) and is_amorphous(vd[s]) and int(vd[s]["jammed_lp"]) == 1]
                if len(cm) >= 5:
                    dp = np.array([float(dd[s]["phi"]) - float(vd[s]["phi"]) for s in cm])
                    sd = summarize(dp)
                    pNs.append(N); dms.append(sd["mean"]); dses.append(sd["se"])
            if pNs:
                axes[2].errorbar(pNs, dms, yerr=dses, marker=mk, color=col, ls=ls, label=label, capsize=3, lw=1.4)

    axes[0].set_xlabel(r"$N^{-1/3}$")
    axes[0].set_ylabel(r"$\langle \phi_J \rangle$ (amorphous, $Q_6 < 0.30$)")
    axes[0].set_title("Mean jamming density vs $N^{-1/3}$")
    axes[0].legend(fontsize=7.2, loc="best")
    axes[0].grid(alpha=0.3)

    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    xx = np.array([16.0, 512.0])
    axes[1].plot(xx, 0.004 / xx, "k--", lw=1, alpha=0.6, label=r"$\propto 1/N$")
    axes[1].set_xlabel(r"$N$")
    axes[1].set_ylabel(r"$\mathrm{Var}(\phi_J)$")
    axes[1].set_title("Variance scaling (log–log)")
    axes[1].legend(fontsize=7.2, loc="best")
    axes[1].grid(alpha=0.3, which="both")

    axes[2].axhline(0.0, color="k", ls="--", lw=1)
    axes[2].set_xscale("log")
    axes[2].set_xlabel(r"$N$")
    axes[2].set_ylabel(r"$\langle \phi_{\mathrm{proto}} - \phi_{\mathrm{VA\text{-}max}} \rangle$")
    axes[2].set_title("Matched-seed difference vs VA-max")
    axes[2].legend(fontsize=7.2, loc="best")
    axes[2].grid(alpha=0.3)

    plt.tight_layout()
    out1 = os.path.join(FIG_DIR, "fss_and_comparison.png")
    plt.savefig(out1, dpi=160)
    plt.close(fig)
    print(f"Saved {out1}")

    # Figure 2: N=64 distributions, CAL1.7 vs VA-max scatter, and Q6 vs phi across N
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))
    bins = np.linspace(0.595, 0.665, 29)
    for proto, param, label, col in [
        ("va_max", vp, "VA-max (N=64)", "tab:red"),
        ("calippso", "smax=None_r1.7", "CALiPPSO r=1.7 (N=64)", "tab:blue"),
        ("ep", "th=0.9_tau=2", "EP log crunch (N=64)", "tab:purple"),
        ("ls", "g=1_gauss", "LS γ=1 (N=64)", "tab:orange"),
    ]:
        rs = list(by_key.get((proto, param, 64), {}).values())
        if rs:
            phis = [float(x["phi"]) for x in rs]
            axes[0].hist(phis, bins=bins, density=True, histtype="step", lw=1.7, color=col, label=f"{label} (n={len(rs)})")
    axes[0].set_xlabel(r"$\phi_J$")
    axes[0].set_ylabel("Density")
    axes[0].set_title("N=64 endpoint distributions (all seeds)")
    axes[0].legend(fontsize=7.5)
    axes[0].grid(alpha=0.3)

    vd64 = by_key.get(("va_max", vp, 64), {})
    cd64 = by_key.get(("calippso", "smax=None_r1.7", 64), {})
    cm = sorted(set(vd64.keys()) & set(cd64.keys()))
    if cm:
        xs = np.array([float(vd64[s]["phi"]) for s in cm])
        ys = np.array([float(cd64[s]["phi"]) for s in cm])
        axes[1].scatter(xs, ys, s=18, alpha=0.75, color="tab:blue", edgecolor="none")
        lo, hi = min(xs.min(), ys.min()) - 0.002, max(xs.max(), ys.max()) + 0.002
        axes[1].plot([lo, hi], [lo, hi], "k--", lw=1)
        axes[1].set_xlim(lo, hi); axes[1].set_ylim(lo, hi)
        axes[1].set_xlabel(r"$\phi_{\mathrm{VA\text{-}max}}$")
        axes[1].set_ylabel(r"$\phi_{\mathrm{CALiPPSO\,(r=1.7)}}$")
        axes[1].set_title(f"Matched seeds N=64 (n={len(cm)}, below diag={np.mean(ys<xs):.2f})")
        axes[1].grid(alpha=0.3)

    for N, col in [(16, "tab:gray"), (32, "tab:green"), (64, "tab:blue"), (128, "tab:red")]:
        rs = [x for x in by_key.get(("va_max", vp, N), {}).values() if int(x["N_nr"]) > 0]
        if rs:
            axes[2].scatter([float(x["phi"]) for x in rs], [float(x["Q6"]) for x in rs],
                            s=16, alpha=0.7, color=col, label=f"N={N} (n={len(rs)})")
    axes[2].axhline(Q6_CUT, color="k", ls="--", lw=1, label=r"$Q_6=0.30$ cut")
    axes[2].set_xlabel(r"$\phi_J$")
    axes[2].set_ylabel(r"$Q_6$ (global)")
    axes[2].set_title("VA-max crystal contamination vs N")
    axes[2].legend(fontsize=7.5)
    axes[2].grid(alpha=0.3)

    plt.tight_layout()
    out2 = os.path.join(FIG_DIR, "distributions_and_pairs.png")
    plt.savefig(out2, dpi=160)
    plt.close(fig)
    print(f"Saved {out2}")

if __name__ == "__main__":
    analyze_convergence()
    res = analyze_results()
    if res is not None:
        make_plots(*res)
