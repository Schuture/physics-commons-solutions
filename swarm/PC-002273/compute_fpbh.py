#!/usr/bin/env python3
"""End-to-end PBH mass function f_PBH(M) combining:
1. 3D Poisson-Boolean multi-bubble delayed FVD distributions (fvd_mc.cpp)
2. 1D spherical GR + quartic scalar + radiation + Gamma_phi collapse maps (gr_fvd.cpp)
Also computes convergence tables, slicing/IC checks, non-sphericity suppression,
and direct comparisons against Hashino et al. (2501.11040) and Franciolini-Gouttenoire-Jinno (2503.01962).
"""
import csv, math, os, glob
import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

# Exact cosmological conversion constants (entropy conservation; matches Carr et al. 2601.06024)
M_P_GEV = 1.22091e19
GEV_TO_G = 1.78266192e-24
M_SUN_G = 1.98847e33
S0_CM3 = 2891.2
RHO_C_H2_GEV_CM3 = 1.05375e-5
OM_DM_H2 = 0.1200
BETA_EQ_PER_GEV = (4.0 / 3.0) * (OM_DM_H2 * RHO_C_H2_GEV_CM3 / S0_CM3)  # ~5.8315e-10 GeV

def M_H_grams(T_reh_GeV, g_star=106.75):
    H_GeV = math.sqrt(8.0 * math.pi**3 * g_star / 90.0) * (T_reh_GeV**2) / M_P_GEV
    return (M_P_GEV**2 / (2.0 * H_GeV)) * GEV_TO_G

def read_csv_skip_comments(path):
    rows = []
    with open(path) as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    if not lines:
        return rows
    reader = csv.DictReader(lines)
    for r in reader:
        rows.append(r)
    return rows

def logsumexp(arr):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return -np.inf
    m = np.max(arr)
    return float(m + np.log(np.sum(np.exp(arr - m))))

def I_excl_desitter_exact(beta_H, I_ref, R_pH):
    """Exact de Sitter past-light-cone exclusion exponent I_excl(R_pH, t_ref) for v_w=1."""
    xs = np.linspace(1e-7, 1.0, 40000)
    den = np.trapezoid(xs**(beta_H - 1.0) * (1.0 - xs)**3, xs)
    num = np.trapezoid(xs**(beta_H - 1.0) * (1.0 + xs * (R_pH - 1.0))**3, xs)
    return float(I_ref * num / den)

def I_excl_alpha_exact(beta_H, alpha_p, I_p, I_s, R_pH):
    """Exact FLRW (vacuum + radiation) exclusion exponent matching fvd_mc.cpp."""
    t_min = -18.0 if beta_H <= 3.5 else -10.0
    t_max = 6.0
    nt = 3000
    dt = (t_max - t_min) / nt
    i0 = int(round(-t_min / dt))
    ts = np.array([t_min + i * dt for i in range(nt + 1)])
    a = np.ones(nt + 1)
    chi = np.zeros(nt + 1)
    def H_of(av): return math.sqrt(1.0 + 1.0 / (alpha_p * av**4))
    def rk4(av, cv, h):
        k1a, k1c = av * H_of(av), 1.0 / av
        a2 = max(1e-12, av + 0.5 * h * k1a)
        k2a, k2c = a2 * H_of(a2), 1.0 / a2
        a3 = max(1e-12, av + 0.5 * h * k2a)
        k3a, k3c = a3 * H_of(a3), 1.0 / a3
        a4 = max(1e-12, av + h * k3a)
        k4a, k4c = a4 * H_of(a4), 1.0 / a4
        return max(1e-12, av + h*(k1a+2*k2a+2*k3a+k4a)/6.0), cv + h*(k1c+2*k2c+2*k3c+k4c)/6.0
    for i in range(i0, nt):
        a[i+1], chi[i+1] = rk4(a[i], chi[i], dt)
    for i in range(i0, 0, -1):
        ac, cc = a[i], chi[i]
        for _ in range(4):
            ac, cc = rk4(ac, cc, -dt/4.0)
        a[i-1], chi[i-1] = ac, cc
    u_rates = (a**3) * np.exp(beta_H * ts)
    # J0 at t_p = 0
    rb = chi[i0] - chi[:i0+1]
    J0 = (4.0 * math.pi / 3.0) * np.trapezoid(u_rates[:i0+1] * rb**3, dx=dt)
    Gamma0 = I_p / J0
    rates = Gamma0 * u_rates
    I_t = np.zeros(nt + 1)
    for i in range(1, nt + 1):
        rb_i = chi[i] - chi[:i+1]
        I_t[i] = (4.0 * math.pi / 3.0) * np.trapezoid(rates[:i+1] * rb_i**3, dx=dt)
    # Locate t_s where I(t_s) = I_s
    idx = int(np.searchsorted(I_t, I_s))
    idx = max(1, min(nt, idx))
    f = (I_s - I_t[idx-1]) / max(1e-30, I_t[idx] - I_t[idx-1])
    t_s = ts[idx-1] + f * dt
    a_s = a[idx-1] + f * (a[idx] - a[idx-1])
    H_s = H_of(a_s)
    chi_s = chi[idx-1] + f * (chi[idx] - chi[idx-1])
    R_com = R_pH / (a_s * H_s)
    rb_s = chi_s - chi[:idx]
    s = R_com + rb_s
    I_ex = (4.0 * math.pi / 3.0) * np.trapezoid(rates[:idx] * s**3, dx=dt)
    # Final sliver
    if t_s > ts[idx-1]:
        r_s = Gamma0 * (a_s**3) * math.exp(beta_H * t_s)
        I_ex += (4.0 * math.pi / 3.0) * 0.5 * (rates[idx-1]*(R_com + chi_s - chi[idx-1])**3 + r_s*R_com**3) * (t_s - ts[idx-1])
    return float(I_ex), float(t_s), float(a_s), float(H_s)

def print_gr_convergence():
    p = os.path.join(DATA, "gr_conv.csv")
    if not os.path.exists(p): return
    rows = read_csv_skip_comments(p)
    print("=== GR CONVERGENCE (2601.21878 Type B, VF=5e-5, phi_T=0.1, lam=20, ri=10) ===")
    c_rows = [r for r in rows if r["tag"].startswith("c2601_N")]
    prev = None
    for r in c_rows:
        N = int(r["N"]); H2 = float(r["H2_end"]); H2r = float(r["H2_rel"])
        ord_s = "-"
        if prev is not None:
            ord_s = f"{math.log(prev[1]/H2)/math.log(N/prev[0]):.2f}"
        print(f"  N={N:5d}  outcome={r['outcome']:5s}  t_AH={float(r['t_AH']):6.2f}  M_AH={float(r['M_AH']):8.4f}  2M/R={float(r['twoM_R']):.7f}  H2={H2:.3e}  order={ord_s}  H2_rel={H2r:.3e}")
        prev = (N, H2)
    print("=== GR AMR CONVERGENCE (alpha=10, ri=1.2, N_base=500) ===")
    for pref in ["amr_p05_r", "amr_p10_r"]:
        ar = [r for r in rows if r["tag"].startswith(pref)]
        for r in ar:
            print(f"  {r['tag']:12s}  {r['outcome']:5s}  t_AH={float(r['t_AH']):6.3f}  M_AH={float(r['M_AH']):7.4f}  M/MH={float(r['M_AH_MH']):6.4f}  H2_rel={float(r['H2_rel']):.3e}  wall={float(r['wall_s']):.2f}s")
    print("=== GR SLICING / GAUGE COMPARISON ===")
    for r in rows:
        if r["tag"].startswith("sl_"):
            print(f"  {r['tag']:12s}  {r['outcome']:5s}  slicing={r['slicing']} n_bm={r['n_bm']}  A_max={float(r['A_max']):5.2f}  t_AH={float(r['t_AH']):6.3f}  M_AH={float(r['M_AH']):8.4f}  H2_rel={float(r['H2_rel']):.3e}")
    print("=== INIT_MODE 0 vs 1 (alpha=1, phi_T=0.02, lam=4) ===")
    for r in rows:
        if r["tag"].startswith("im") or r["tag"].startswith("chk_"):
            print(f"  {r['tag']:13s}  {r['outcome']:9s}  t_AH={float(r['t_AH']):6.3f}  M_AH={float(r['M_AH']):7.4f}  min_Gam={float(r['min_Gam']):6.3f}  H2_rel={float(r['H2_rel']):.3e}")

def print_2601_thresholds():
    p = os.path.join(DATA, "gr_2601_bench.csv")
    if not os.path.exists(p): return
    rows = read_csv_skip_comments(p)
    print("\n=== 2601.21878 THRESHOLD REPRODUCTION ===")
    def bracket(subset, label):
        subset = sorted(subset, key=lambda r: float(r["tH_tV"]))
        tb = [float(r["tH_tV"]) for r in subset if r["outcome"] == "TypeB"]
        ta = [float(r["tH_tV"]) for r in subset if r["outcome"] == "TypeA"]
        di = [float(r["tH_tV"]) for r in subset if r["outcome"] == "Dispersal"]
        db = [float(r["delta_pt"]) for r in subset if r["outcome"] == "TypeB"]
        da = [float(r["delta_pt"]) for r in subset if r["outcome"] == "TypeA"]
        print(f"  {label:20s}: TypeB tH/tV>={min(tb) if tb else float('nan'):.3f} (max_nonB={max([x for x in ta+di if not tb or x<min(tb)], default=float('nan')):.3f}), "
              f"TypeA tH/tV>={min(ta) if ta else float('nan'):.3f} (max_D={max(di, default=float('nan')):.3f}), "
              f"delta_B>={min(db) if db else float('nan'):.3f}, delta_A>={min(da) if da else float('nan'):.3f}")
    bracket([r for r in rows if r["tag"].startswith("b_vf_")], "lam=20,phi_T=0.1")
    for lam in [10, 30]:
        bracket([r for r in rows if r["tag"].startswith(f"b_l{lam}_")], f"lam={lam},phi_T=0.1")
    for pt in [0.05, 0.2]:
        bracket([r for r in rows if r["tag"].startswith(f"b_pt{pt}_")], f"lam=20,phi_T={pt}")
    print("  Gamma_phi in 2601.21878 regime:")
    for r in rows:
        if r["tag"].startswith("bg_"):
            print(f"    {r['tag']:18s} {r['outcome']:10s} tH/tV={float(r['tH_tV']):.3f} Gphi={r['Gamma_phi']:5s} t_AH={float(r['t_AH']):6.2f} M/MH={float(r['M_AH_MH']):6.3f} Q={float(r['Q_trans']):7.3f} H2_rel={float(r['H2_rel']):.2e}")

def build_gr_interpolators():
    """Returns dict mapping (key) -> sorted list of dicts {ri, outcome, M_ratio, dt_AH, tH_tV, delta_pt}."""
    p = os.path.join(DATA, "gr_supercooled.csv")
    if not os.path.exists(p): return {}
    rows = read_csv_skip_comments(p)
    groups = {}
    for r in rows:
        tag = r["tag"]
        if tag.startswith("sc_a"):
            parts = tag.split("_")
            a = int(parts[1][1:])
            key = ("alpha", a, 0.05, 4, 0.0)
        elif tag.startswith("sc_pt"):
            pt = float(tag.split("_")[1][2:])
            key = ("phi_T", 10, pt, 4, 0.0)
        elif tag.startswith("sc_l"):
            lam = int(tag.split("_")[1][1:])
            key = ("lam", 10, 0.10, lam, 0.0)
        elif tag.startswith("scg_"):
            gp = float(tag.split("_")[2][1:])
            key = ("Gamma_phi", 10, 0.05, 4, gp)
        else:
            continue
        ri = float(r["ri"])
        M_AH = float(r["M_AH"])
        t_AH = float(r["t_AH"])
        twoM_R = float(r["twoM_R"])
        H2_rel = float(r["H2_rel"])
        outcome = r["outcome"]
        # Reject spurious near-origin numerical spikes (|2M/R - 1| > 0.05) from entering the collapse map
        if outcome in ("TypeA", "TypeB") and (twoM_R < 0.95 or twoM_R > 1.05 or H2_rel > 0.6):
            outcome = "Unresolved"
        groups.setdefault(key, []).append({
            "ri": ri, "outcome": outcome,
            "M_ratio": 2.0 * M_AH if (outcome in ("TypeA", "TypeB") and M_AH > 0) else 0.0,
            "dt_AH": max(0.0, t_AH - 0.5) if (outcome in ("TypeA", "TypeB") and t_AH > 0) else -1.0,
            "tH_tV": float(r["tH_tV"]),
            "delta_pt": float(r["delta_pt"]),
            "H2_rel": H2_rel,
        })
    for k in groups:
        groups[k].sort(key=lambda d: d["ri"])
    return groups

def eval_gr_map(curve, R_pH):
    """Interpolate (outcome, M_PBH/M_Hs, dt_AH) at physical radius R_pH (in H_s^-1)."""
    if not curve:
        return "Dispersal", 0.0, -1.0
    # Find minimum collapsing ri
    col = [d for d in curve if d["outcome"] in ("TypeA", "TypeB")]
    if not col:
        return "Dispersal", 0.0, -1.0
    r_min_col = col[0]["ri"]
    if R_pH < r_min_col:
        # Below lowest simulated collapsing radius -> Dispersal (conservative, no extrapolation below threshold!)
        return "Dispersal", 0.0, -1.0
    if R_pH >= col[-1]["ri"]:
        # For R_pH above max simulated ri, use asymptotic Type B scaling M/M_Hs ~ c * R_pH^2 (actually M/M_H(t_H) saturates!)
        d = col[-1]
        m_sat = d["M_ratio"] / (d["ri"]**2) * (R_pH**2)
        dt_sat = d["dt_AH"] + 0.5 * (R_pH**2 - d["ri"]**2)
        return d["outcome"], m_sat, dt_sat
    # Bracket inside col
    for i in range(len(col) - 1):
        d0, d1 = col[i], col[i+1]
        if d0["ri"] <= R_pH <= d1["ri"]:
            f = (R_pH - d0["ri"]) / max(1e-12, d1["ri"] - d0["ri"])
            out = d1["outcome"] if (d0["outcome"] == "TypeB" or (d1["outcome"] == "TypeB" and f >= 0.5)) else "TypeA"
            return out, d0["M_ratio"] + f * (d1["M_ratio"] - d0["M_ratio"]), d0["dt_AH"] + f * (d1["dt_AH"] - d0["dt_AH"])
    return "Dispersal", 0.0, -1.0

def eval_Psurv(row, dt_AH):
    """Interpolate log(P_surv) from exact shrinking 4-volume survival curve dumped by fvd_mc."""
    dts = np.array([0.0, 0.2, 0.4, 0.6, 1.0, 1.5])
    ps = np.array([
        1.0,
        float(row["P_surv_02"]), float(row["P_surv_04"]), float(row["P_surv_06"]),
        float(row["P_surv_10"]), float(row["P_surv_15"])
    ])
    # Guard against underflowed zeros in CSV
    logp = np.array([math.log(v) if v > 1e-300 else -700.0 for v in ps])
    if dt_AH <= 0.0:
        return 0.0
    if dt_AH <= 1.5:
        return float(np.interp(dt_AH, dts, logp))
    # For dt_AH > 1.5, conservatively cap at logp[-1] (or extrapolate linearly with non-positive slope)
    slope = min(0.0, (logp[-1] - logp[-2]) / 0.5)
    return float(logp[-1] + slope * (dt_AH - 1.5))

def run_fpbh_convolution(gr_groups):
    island_files = sorted(glob.glob(os.path.join(DATA, "mc_islands_*.csv")))
    if not island_files:
        print("\nNo mc_islands_*.csv found yet.")
        return
    print("\n=== END-TO-END PBH ABUNDANCE & MASS FUNCTION CONVOLUTION ===")
    # Also write summary CSV and spectrum CSV
    sum_rows = []
    spec_rows = []

    # Save GR threshold table
    with open(os.path.join(DATA, "gr_thresholds.csv"), "w", newline="") as ft:
        w = csv.writer(ft)
        w.writerow(["kind", "alpha", "phi_T", "lam", "Gamma_phi", "r_c_TypeA_min", "r_c_TypeB_min", "tH_tV_TypeB_min", "M_ratio_at_1p0", "dt_AH_at_1p0", "max_H2_rel"])
        for key, curve in sorted(gr_groups.items()):
            ta = [d for d in curve if d["outcome"] in ("TypeA", "TypeB")]
            tb = [d for d in curve if d["outcome"] == "TypeB"]
            out1, m1, dt1 = eval_gr_map(curve, 1.0)
            w.writerow([key[0], key[1], key[2], key[3], key[4],
                        ta[0]["ri"] if ta else -1, tb[0]["ri"] if tb else -1,
                        tb[0]["tH_tV"] if tb else -1, f"{m1:.4f}", f"{dt1:.4f}",
                        f"{max(d['H2_rel'] for d in curve):.3e}"])

    for path in island_files:
        rows = read_csv_skip_comments(path)
        if not rows: continue
        beta_H = float(rows[0]["beta_H"])
        alpha_p = float(rows[0]["alpha_p"])
        I_s = float(rows[0]["I_s"])
        tag_mc = os.path.basename(path).replace("mc_islands_", "").replace(".csv", "")
        # Retrieve a_s, H_s from exact FLRW integral
        _, t_s, a_s, H_s = I_excl_alpha_exact(beta_H, alpha_p if alpha_p < 1e5 else 1e6, 0.34, I_s, 0.0)
        pref_log = math.log(4.0 * math.pi / (3.0 * (a_s * H_s)**3))
        # Match nearest simulated alpha curve (1,3,10,30,100)
        a_key = min([1, 3, 10, 30, 100], key=lambda a: abs(math.log(a / max(1.0, min(100.0, alpha_p)))))

        # Determine variants to compare on this MC distribution
        variants = [
            ("alpha_base", ("alpha", a_key, 0.05, 4, 0.0)),
        ]
        if abs(alpha_p - 10.0) < 0.5 or ("b3.0_a100_Is4.6" == tag_mc) or ("b2.0_a100_Is4.6" == tag_mc) or ("b1.5_a100_Is4.6" == tag_mc):
            for gp in [0.5, 2.0, 10.0, 30.0]:
                if ("Gamma_phi", 10, 0.05, 4, gp) in gr_groups:
                    variants.append((f"Gphi={gp}", ("Gamma_phi", 10, 0.05, 4, gp)))
            for lam in [10, 20]:
                if ("lam", 10, 0.10, lam, 0.0) in gr_groups:
                    variants.append((f"lam={lam}_p10", ("lam", 10, 0.10, lam, 0.0)))

        # Group dumped islands by stratum to normalize weight properly (since dump keeps up to 500 per stratum, renormalize by stratum count vs total!)
        # Actually use mc_scan.csv stratum totals n_density (unbiased!) and take conditional shape/survival distribution within each stratum!
        by_st = {}
        for r in rows:
            by_st.setdefault(int(r["stratum"]), []).append(r)

        # Read matching mc_scan row if available for exact stratum n_density
        scan_path = os.path.join(DATA, f"mc_scan_{tag_mc}.csv")
        scan_map = {}
        if os.path.exists(scan_path):
            for sr in read_csv_skip_comments(scan_path):
                scan_map[int(sr["stratum"])] = sr

        for vname, gkey in variants:
            curve = gr_groups.get(gkey, gr_groups.get(("alpha", 10, 0.05, 4, 0.0)))
            if not curve: continue

            # Also include b3.0_a100_Is4.6 (already matched) and read M_loc / R_pad_fac for exact dx diagnostic
            M_loc_run = 41
            R_pad_run = 5.5 if tag_mc != "b5.0_a100_Is4.6" else 8.0
            scan_path = os.path.join(DATA, f"mc_scan_{tag_mc}.csv")
            if os.path.exists(scan_path):
                with open(scan_path) as sf:
                    for sl in sf:
                        if sl.startswith("# IS_SUMMARY"):
                            for tok in sl.split():
                                if tok.startswith("M_loc="):
                                    M_loc_run = int(tok.split("=")[1])
            R_typ_run = 1.0 / max(1.0, beta_H)
            F_exact_run = math.exp(-I_s)

            def eval_mode(radius_field="R_eq_pH", ca_min=0.0, only_type=None, use_psurv=True):
                logs = []
                logs_meta = []  # (lw, log10_M, st, req_rin, ca, nv)
                M_bins = np.linspace(-2.0, 2.0, 41) # log10(M / M_Hs)
                bin_logs = [[] for _ in range(len(M_bins) - 1)]
                for st, srows in by_st.items():
                    sr = scan_map.get(st)
                    log10_w_ex = float(srows[0]["w_strata"])
                    log_w_ex = log10_w_ex * math.log(10.0)
                    w_rels = np.array([float(r["weight"]) for r in srows])
                    w_sum_dump = np.sum(w_rels)
                    if w_sum_dump <= 0: continue
                    if sr is not None and float(sr["n_density"]) > 0:
                        log_n_st = math.log(float(sr["n_density"]))
                    else:
                        log_n_st = log_w_ex + math.log(w_sum_dump)
                    R_min_st = float(srows[0]["R_min"])
                    R_max_st = float(srows[0]["R_max"])
                    R_box_st = max(R_max_st * 1.8 + 2.0 * R_typ_run, R_min_st + R_pad_run * R_typ_run)
                    dx_st = (2.0 * R_box_st) / (M_loc_run - 1)
                    dx3_st = dx_st ** 3
                    for r, wr in zip(srows, w_rels):
                        ca_val = float(r["ca"])
                        if ca_val < ca_min: continue
                        Rp = float(r[radius_field])
                        out, mr, dt_ah = eval_gr_map(curve, Rp)
                        if mr <= 0.0: continue
                        if only_type is not None and out != only_type: continue
                        lp = eval_Psurv(r, dt_ah) if use_psurv else 0.0
                        if lp < -600.0: continue
                        lw = pref_log + log_n_st + math.log(wr / w_sum_dump) + lp + math.log(mr)
                        req_com = float(r["R_eq_com"])
                        rin_com = float(r["R_in_com"])
                        nv_est = (4.0 * math.pi / 3.0) * (req_com ** 3) / dx3_st
                        logs.append(lw)
                        logs_meta.append((lw, math.log10(mr), st, req_com / max(1e-12, rin_com), ca_val, nv_est))
                        lm = math.log10(mr)
                        bi = int(np.searchsorted(M_bins, lm) - 1)
                        if 0 <= bi < len(bin_logs):
                            bin_logs[bi].append(lw)
                log_beta_s = logsumexp(logs)
                log10_beta_s = log_beta_s / math.log(10.0) if np.isfinite(log_beta_s) else -999.0
                # Reference epoch t_ref = 10 * t_s (common post-formation epoch in RD: beta_ref = sqrt(10) * beta_s)
                log10_beta_ref = log10_beta_s + 0.5 * math.log10(10.0) if log10_beta_s > -900 else -999.0
                # Present-day f_PBH at T_reh = 1e6 GeV (asteroid-mass window) and 100 GeV (EW)
                log10_f_1e6 = log10_beta_s + math.log10(1e6 / BETA_EQ_PER_GEV) if log10_beta_s > -900 else -999.0
                log10_f_100 = log10_beta_s + math.log10(100.0 / BETA_EQ_PER_GEV) if log10_beta_s > -900 else -999.0
                mean_lM = float("nan")
                ess_b = 0.0; top1 = 0.0; mw_st = float("nan"); mw_rr = float("nan"); mw_ca = float("nan")
                f_lt10 = 0.0; f_ca0 = 0.0
                if logs_meta:
                    ws = np.array([x[0] for x in logs_meta])
                    ww = np.exp(ws - np.max(ws))
                    wsum = float(np.sum(ww))
                    wn = ww / wsum
                    ess_b = float(1.0 / np.sum(wn ** 2))
                    top1 = float(np.max(wn))
                    mean_lM = float(np.sum(wn * np.array([x[1] for x in logs_meta])))
                    mw_st = float(np.sum(wn * np.array([x[2] for x in logs_meta])))
                    mw_rr = float(np.sum(wn * np.array([x[3] for x in logs_meta])))
                    mw_ca = float(np.sum(wn * np.array([x[4] for x in logs_meta])))
                    f_lt10 = float(np.sum(wn[np.array([x[5] for x in logs_meta]) < 9.99]))
                    f_ca0 = float(np.sum(wn[np.array([x[4] for x in logs_meta]) < 1e-6]))
                spec = []
                dlnM = 0.1 * math.log(10.0)
                for bi in range(len(bin_logs)):
                    if bin_logs[bi]:
                        lval = (logsumexp(bin_logs[bi]) - math.log(dlnM)) / math.log(10.0)
                        spec.append((0.5*(M_bins[bi]+M_bins[bi+1]), lval))
                return (log10_beta_s, log10_beta_ref, log10_f_1e6, log10_f_100, mean_lM, spec,
                        ess_b, top1, mw_st, mw_rr, mw_ca, f_lt10, f_ca0)

            # Volume budget diagnostic: sum_st n_st * <V_vox_com> / F_exact
            sum_nV = 0.0
            for st, srows in by_st.items():
                sr = scan_map.get(st)
                if sr is None or float(sr["n_density"]) <= 0: continue
                w_rels = np.array([float(r["weight"]) for r in srows])
                vs = np.array([(4.0 * math.pi / 3.0) * (float(r["R_eq_com"]) ** 3) for r in srows])
                if np.sum(w_rels) > 0:
                    sum_nV += float(sr["n_density"]) * float(np.sum(w_rels * vs) / np.sum(w_rels))
            sum_nV_over_F = sum_nV / F_exact_run

            b_all_noP = eval_mode("R_eq_pH", 0.0, None, False)
            b_all = eval_mode("R_eq_pH", 0.0, None, True)
            b_B   = eval_mode("R_eq_pH", 0.0, "TypeB", True)
            b_A   = eval_mode("R_eq_pH", 0.0, "TypeA", True)
            b_c05 = eval_mode("R_eq_pH", 0.5, None, True)
            b_c07 = eval_mode("R_eq_pH", 0.7, None, True)
            b_Rin = eval_mode("R_in_pH", 0.0, None, True)
            valid_grid = "yes" if (beta_H >= 2.5 and b_all[11] < 0.01 and sum_nV_over_F <= 1.0) else "voxel_limited"

            # Literature comparison benchmarks (exact FLRW spherical exclusion for Hashino;
            # heuristic vacuum-patch translation of FGJ 2503.01962 Eqs. 18 & 25):
            # 1. Hashino et al. (2501.11040): thin-wall Type B t_H/t_V = 1.25 => R_pH = sqrt(1.25) * ((1+alpha)/alpha)^(1/4)
            #    Note: 2501.11040 Eq. (28) integrates fixed R_com^3 rather than past-light-cone (R+dchi)^3,
            #    and Eq. (29) uses 1.49e11*(0.25/Om_DM)*(T/100 GeV)*P vs our 1.715e11 (~15% difference).
            Rc_hash = math.sqrt(1.25) * ((1.0 + alpha_p) / alpha_p)**0.25 if alpha_p < 1e5 else math.sqrt(1.25)
            I_hash_p, _, _, _ = I_excl_alpha_exact(beta_H, alpha_p if alpha_p < 1e5 else 1e6, 0.34, 0.34, Rc_hash)
            I_hash_s, _, _, _ = I_excl_alpha_exact(beta_H, alpha_p if alpha_p < 1e5 else 1e6, 0.34, I_s, Rc_hash)
            log10_hash_p = (-I_hash_p + math.log(4.0*math.pi/3.0 * 1.25)) / math.log(10.0)
            log10_hash_s = (-I_hash_s + math.log(4.0*math.pi/3.0 * 1.25)) / math.log(10.0)
            # 2. Heuristic FGJ-inspired proxy (NOT verbatim in 2503.01962; cf. Eqs. 18 & 25):
            #    vacuum-dominated patch R_p = H_V^-1 surviving dt_d = 0.25 * ln(1 + delta_c^(F)).
            I_fgj_lo = 0.34 * math.exp(beta_H * 0.25 * math.log(1.0 + 4.0))
            I_fgj_hi = 0.34 * math.exp(beta_H * 0.25 * math.log(1.0 + 6.7))
            I_ex_fgj_lo = I_excl_desitter_exact(beta_H, I_fgj_lo, 1.0)
            I_ex_fgj_hi = I_excl_desitter_exact(beta_H, I_fgj_hi, 1.0)
            log10_fgj_lo = -I_ex_fgj_lo / math.log(10.0)
            log10_fgj_hi = -I_ex_fgj_hi / math.log(10.0)

            print(f"  [{tag_mc:21s} | {vname:10s}] {valid_grid:13s} | b/H={beta_H:.1f} a={alpha_p:g} Is={I_s:.1f} | "
                  f"all={b_all[0]:6.2f} ESSb={b_all[6]:5.1f} top1={b_all[7]:.2f} lt10={b_all[11]:.3f} ca0={b_all[12]:.3f} nV/F={sum_nV_over_F:.3f} "
                  f"mwR/R={b_all[9]:.2f} mwca={b_all[10]:.3f} | B={b_B[0]:6.2f} A={b_A[0]:6.2f} c05={b_c05[0]:6.2f} c07={b_c07[0]:6.2f} Rin={b_Rin[0]:6.2f} | "
                  f"H(Is)={log10_hash_s:6.1f} FGJh=[{log10_fgj_hi:5.1f},{log10_fgj_lo:5.1f}]")
            sum_rows.append({
                "mc_tag": tag_mc, "variant": vname, "valid_grid": valid_grid,
                "beta_H": beta_H, "alpha_p": alpha_p, "I_s": I_s,
                "t_s": t_s, "a_s": a_s, "H_s": H_s,
                "log10_beta_s_all": b_all[0], "log10_beta_ref_all": b_all[1],
                "log10_fPBH_1e6_all": b_all[2], "log10_fPBH_100_all": b_all[3],
                "log10_beta_s_noPsurv": b_all_noP[0],
                "log10_beta_s_TypeB": b_B[0], "log10_beta_s_TypeA": b_A[0],
                "log10_beta_s_ca05": b_c05[0], "log10_beta_s_ca07": b_c07[0],
                "log10_beta_s_Rin": b_Rin[0],
                "log10_hashino_Ip": log10_hash_p, "log10_hashino_Is": log10_hash_s,
                "log10_FGJ_040": log10_fgj_lo, "log10_FGJ_067": log10_fgj_hi,
                "mean_log10_M_over_MHs": b_all[4],
                "ESS_b": f"{b_all[6]:.2f}", "top1_frac": f"{b_all[7]:.4f}",
                "mw_stratum": f"{b_all[8]:.3f}", "mw_Req_over_Rin": f"{b_all[9]:.3f}",
                "mw_ca": f"{b_all[10]:.4f}", "frac_lt10vox": f"{b_all[11]:.4f}",
                "frac_ca0": f"{b_all[12]:.4f}", "sum_nV_over_F": f"{sum_nV_over_F:.4f}",
            })
            if vname == "alpha_base":
                for lM, lbeta in b_all[5]:
                    spec_rows.append({
                        "mc_tag": tag_mc, "beta_H": beta_H, "alpha_p": alpha_p, "I_s": I_s,
                        "log10_M_over_MHs": f"{lM:.3f}",
                        "log10_beta_s_dlnM": f"{lbeta:.4f}",
                        "log10_beta_ref_dlnM": f"{lbeta + 0.5:.4f}",
                        "log10_fPBH_1e6": f"{lbeta + math.log10(1e6/BETA_EQ_PER_GEV):.4f}",
                        "log10_fPBH_100": f"{lbeta + math.log10(100.0/BETA_EQ_PER_GEV):.4f}",
                    })

    with open(os.path.join(DATA, "fpbh_summary.csv"), "w", newline="") as f:
        if sum_rows:
            w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()))
            w.writeheader(); w.writerows(sum_rows)
    with open(os.path.join(DATA, "fpbh_spectra.csv"), "w", newline="") as f:
        if spec_rows:
            w = csv.DictWriter(f, fieldnames=list(spec_rows[0].keys()))
            w.writeheader(); w.writerows(spec_rows)

def main():
    print(f"Cosmology check: M_H(1e6 GeV, g*=106.75) = {M_H_grams(1e6, 106.75):.4e} g = {M_H_grams(1e6,106.75)/M_SUN_G:.4e} M_sun")
    print(f"Cosmology check: M_H(100 GeV, g*=106.75) = {M_H_grams(100, 106.75):.4e} g = {M_H_grams(100,106.75)/M_SUN_G:.4e} M_sun")
    print(f"Cosmology check: beta_eq_per_GeV = {BETA_EQ_PER_GEV:.4e} GeV (1e2/beta_eq = {100.0/BETA_EQ_PER_GEV:.3e} vs 2501.11040 Eq. 29: 1.49e11)")
    print_gr_convergence()
    print_2601_thresholds()
    gr_groups = build_gr_interpolators()
    run_fpbh_convolution(gr_groups)

if __name__ == "__main__":
    main()
