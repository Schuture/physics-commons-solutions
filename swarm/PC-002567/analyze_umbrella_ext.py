"""WHAM + jackknife + Clausius-Clapeyron + P(rho) analysis for .umb/.ublk files."""
import sys, re, json
import numpy as np


def load_umb(prefix):
    hdr = {}
    wins = []
    data = []
    with open(prefix + ".umb") as fp:
        for line in fp:
            if line.startswith("#"):
                for m in re.finditer(r"(\w+)=([^\s]+)", line):
                    v = m.group(2)
                    try:
                        hdr[m.group(1)] = int(v)
                    except ValueError:
                        hdr[m.group(1)] = float(v)
            elif line.startswith("WIN "):
                p = line.split()
                wins.append({"w": int(p[1]), "lo": int(p[2]), "hi": int(p[3]),
                             "mu": float(p[4]), "swap_att": int(p[5]), "swap_acc": float(p[6])})
            elif line.startswith("DATA "):
                continue
            else:
                p = line.split()
                data.append([float(x) for x in p])
    data = np.array(data)
    NBLK = 10
    W = hdr["W"]
    nmin, nmax = hdr["nmin"], hdr["nmax"]
    nbins = nmax - nmin + 1
    bcnt = np.zeros((NBLK, W, nbins), dtype=np.float64)
    with open(prefix + ".ublk") as fp:
        for line in fp:
            if line.startswith("#"):
                continue
            b, w, n, c = line.split()
            bcnt[int(b), int(w), int(n) - nmin] = float(c)
    C = bcnt.sum(axis=0)
    obs = np.zeros((nbins, 7))  # se, sm, sm2, sm4, sbups, scp2, scp4
    for row in data:
        i = int(row[1]) - nmin
        obs[i] += row[3:10]
    return hdr, wins, C, bcnt, obs


def solve_wham(C, wins, n_occ, beta, mu_ref, max_iter=5000, tol=1e-11):
    W, nbins = C.shape
    M = np.zeros((W, nbins), dtype=np.float64)
    bias = np.zeros((W, nbins), dtype=np.float64)
    for w, wi in enumerate(wins):
        in_w = (n_occ >= wi["lo"]) & (n_occ <= wi["hi"])
        M[w, in_w] = 1.0
        bias[w, :] = beta * (wi["mu"] - mu_ref) * n_occ
    Nw = C.sum(axis=1)
    H = C.sum(axis=0)
    valid = H > 0
    f = np.zeros(W)
    for w in range(W - 1):
        ov = (C[w] > 0) & (C[w + 1] > 0)
        if np.any(ov):
            weights = (C[w, ov] * C[w + 1, ov]) / (C[w, ov] + C[w + 1, ov])
            diff = np.log(C[w + 1, ov] / C[w, ov]) - (bias[w + 1, ov] - bias[w, ov])
            f[w + 1] = f[w] + np.sum(weights * diff) / np.sum(weights)
    log_H = np.full(nbins, -np.inf)
    log_H[valid] = np.log(H[valid])
    err = np.inf
    for _ in range(max_iter):
        A = np.where(M > 0, f[:, None] + bias, -np.inf)
        log_pref = A + np.log(np.maximum(Nw[:, None], 1e-300))
        amax = np.max(log_pref[:, valid], axis=0)
        log_den = amax + np.log(np.sum(np.exp(log_pref[:, valid] - amax[None, :]), axis=0))
        log_Z = np.full(nbins, -np.inf)
        log_Z[valid] = log_H[valid] - log_den
        f_new = np.zeros(W)
        for w in range(W):
            mv = (M[w] > 0) & valid
            vals = log_Z[mv] + bias[w, mv]
            vm = np.max(vals)
            f_new[w] = -(vm + np.log(np.sum(np.exp(vals - vm))))
        f_new -= f_new[0]
        err = float(np.max(np.abs(f_new - f)))
        f = f_new
        if err < tol:
            break
    log_Z[valid] -= np.max(log_Z[valid])
    ov_mins = []
    for w in range(W - 1):
        ov = (M[w] > 0) & (M[w + 1] > 0)
        ov_mins.append(int(min(C[w, ov].sum(), C[w + 1, ov].sum())))
    return log_Z, f, err, ov_mins


def smooth_prob(pr, sigma_b):
    if sigma_b <= 0:
        return pr
    k_rad = int(4 * sigma_b) + 1
    kx = np.arange(-k_rad, k_rad + 1)
    ker = np.exp(-0.5 * (kx / sigma_b) ** 2)
    ker /= ker.sum()
    return np.convolve(pr, ker, mode="same")


def extract_obs(log_Z, n_occ, N, beta, mu_ref, obs=None, cnt_tot=None, sig_frac=0.008, split_rho=0.58):
    valid = np.isfinite(log_Z)
    rho_v = n_occ / N

    def probs(mu):
        lp = log_Z + beta * (mu - mu_ref) * n_occ
        lp -= np.max(lp[valid])
        pr = np.zeros_like(lp)
        pr[valid] = np.exp(lp[valid])
        pr /= np.sum(pr)
        return pr

    slope = np.polyfit(n_occ[valid], log_Z[valid], 1)[0]
    mu_c = mu_ref - slope / beta
    mus = np.linspace(mu_c - 0.04, mu_c + 0.04, 801)
    chis = []
    for mu in mus:
        pr = probs(mu)
        rm = np.sum(pr * rho_v)
        chis.append(beta * N * np.sum(pr * (rho_v - rm) ** 2))
    mu_star = mus[int(np.argmax(chis))]
    mus2 = np.linspace(mu_star - 0.002, mu_star + 0.002, 401)
    chis2 = []
    for mu in mus2:
        pr = probs(mu)
        rm = np.sum(pr * rho_v)
        chis2.append(beta * N * np.sum(pr * (rho_v - rm) ** 2))
    i2 = int(np.argmax(chis2))
    mu_star = float(mus2[i2])
    chi_max = float(chis2[i2])
    pr_s = probs(mu_star)
    rho_s = float(np.sum(pr_s * rho_v))
    dr = rho_v - rho_s
    m2 = np.sum(pr_s * dr ** 2)
    m4 = np.sum(pr_s * dr ** 4)
    U_drho = float(1.0 - m4 / (3.0 * m2 * m2)) if m2 > 0 else 0.0

    # Locate maxima on opposite sides of the chosen split, then the intervening valley.
    def barrier_at(mu, sigma_b):
        pr = probs(mu)
        prs = smooth_prob(pr, sigma_b)
        lo_m = rho_v < split_rho
        hi_m = rho_v >= split_rho
        if not (np.any(lo_m) and np.any(hi_m)):
            return None
        ilo = int(np.argmax(np.where(lo_m, prs, -1.0)))
        ihi = int(np.argmax(np.where(hi_m, prs, -1.0)))
        if ihi <= ilo + 2 or prs[ilo] <= 0 or prs[ihi] <= 0:
            return None
        imin = ilo + int(np.argmin(prs[ilo:ihi + 1]))
        dF_lo = float(np.log(prs[ilo] / max(prs[imin], 1e-300)))
        dF_hi = float(np.log(prs[ihi] / max(prs[imin], 1e-300)))
        return {"dF": 0.5 * (dF_lo + dF_hi), "dF_lo": dF_lo, "dF_hi": dF_hi,
                "diff": float(np.log(prs[ihi] / prs[ilo])),
                "rho_lo": float(rho_v[ilo]), "rho_hi": float(rho_v[ihi]),
                "rho_min": float(rho_v[imin]), "imin": imin,
                "true_bimodal": (dF_lo > 0.02 and dF_hi > 0.02), "prs": prs, "pr": pr}

    sig = max(1.0, sig_frac * N)
    lo_m, hi_m = mu_star - 0.02, mu_star + 0.02
    mu_eq = mu_star
    beq = barrier_at(mu_star, sig)
    if beq is not None:
        for _ in range(44):
            mid = 0.5 * (lo_m + hi_m)
            bm = barrier_at(mid, sig)
            if bm is None:
                break
            if bm["diff"] > 0:
                hi_m = mid
            else:
                lo_m = mid
        mu_eq = 0.5 * (lo_m + hi_m)
        beq = barrier_at(mu_eq, sig)

    # Also equal-weight mu_ew splitting at rho_min of beq (or rho_star)
    mu_ew = mu_star
    dF_ew = 0.0
    if beq is not None and beq["true_bimodal"]:
        cut = beq["imin"]
        lo_m, hi_m = mu_star - 0.02, mu_star + 0.02
        for _ in range(44):
            mid = 0.5 * (lo_m + hi_m)
            pr = probs(mid)
            w_hi = pr[cut:].sum()
            if w_hi > 0.5:
                hi_m = mid
            else:
                lo_m = mid
        mu_ew = 0.5 * (lo_m + hi_m)
        bew = barrier_at(mu_ew, sig)
        if bew and bew["true_bimodal"]:
            dF_ew = bew["dF"]

    # Smoothing sensitivity check
    dF_s = {}
    for sf in (0.004, 0.008, 0.012):
        bs = barrier_at(mu_eq, max(1.0, sf * N))
        dF_s[f"{sf:.3f}"] = float(bs["dF"]) if (bs and bs["true_bimodal"]) else 0.0

    # Number of breaks in the sampled occupancy range.
    vi = np.where(valid)[0]
    int_gaps = int(np.sum(np.diff(vi) > 1)) if len(vi) > 1 else 0

    res = {
        "mu_star": mu_star, "chi_max": chi_max, "rho_star": rho_s, "U_drho": U_drho,
        "mu_eq": float(mu_eq), "mu_ew": float(mu_ew),
        "dF": float(beq["dF"]) if (beq and beq["true_bimodal"]) else 0.0,
        "dF_ew": float(dF_ew),
        "dF_smooth": dF_s,
        "rho_lo": beq["rho_lo"] if (beq and beq["true_bimodal"]) else np.nan,
        "rho_hi": beq["rho_hi"] if (beq and beq["true_bimodal"]) else np.nan,
        "rho_min": beq["rho_min"] if (beq and beq["true_bimodal"]) else np.nan,
        "delta_rho": (beq["rho_hi"] - beq["rho_lo"]) if (beq and beq["true_bimodal"]) else 0.0,
        "tail_lo": float(pr_s[:max(1, int(0.02 * len(n_occ)))].sum()),
        "tail_hi": float(pr_s[-max(1, int(0.02 * len(n_occ))):].sum()),
        "int_gaps": int_gaps,
    }
    # Check unimodalchi_max vs bimodal: peak susceptibility on log_Z
    if obs is not None and cnt_tot is not None:
        vm = cnt_tot > 0
        pr_eq = probs(res["mu_eq"])
        def avg(col, pr):
            v = np.zeros_like(cnt_tot)
            v[vm] = obs[vm, col] / cnt_tot[vm]
            return float(np.sum(pr * v))
        res["m_eq"] = avg(1, pr_eq)
        res["m2_eq"] = avg(2, pr_eq)
        res["m4_eq"] = avg(3, pr_eq)
        res["chi_m_eq"] = float(beta * N * (res["m2_eq"] - res["m_eq"] ** 2))
        res["chi_m_star"] = float(beta * N * (avg(2, pr_s) - avg(1, pr_s) ** 2))
        res["m_star"] = avg(1, pr_s)
        res["m2_star"] = avg(2, pr_s)
        res["U_m_star"] = float(1.0 - avg(3, pr_s) / (3.0 * max(avg(2, pr_s) ** 2, 1e-30)))
        res["U_m_eq"] = float(1.0 - res["m4_eq"] / (3.0 * max(res["m2_eq"] ** 2, 1e-30)))
        res["bups_eq"] = avg(4, pr_eq)
        res["bups_star"] = avg(4, pr_s)
        res["e_star"] = avg(0, pr_s)
        # Clausius-Clapeyron slope from (e, rho) covariance at mu_eq: dmu_c/dT = mu/T - cov(e, rho)/(T*var(rho))
        er_m = avg(0, pr_eq)
        r_m = float(np.sum(pr_eq * rho_v))
        ev = np.zeros_like(cnt_tot)
        ev[vm] = obs[vm, 0] / cnt_tot[vm]
        cov_er = float(np.sum(pr_eq * (ev - er_m) * (rho_v - r_m)))
        var_r = float(np.sum(pr_eq * (rho_v - r_m) ** 2))
        res["dmu_dT_cc"] = float(res["mu_eq"] * beta - beta * cov_er / max(var_r, 1e-30))
        if np.isfinite(res["rho_hi"]) and np.isfinite(res["rho_lo"]):
            mid = 0.5 * (res["rho_lo"] + res["rho_hi"])
            hi_mask = (rho_v > mid) & vm
            lo_mask = (rho_v <= mid) & vm
            if np.any(hi_mask) and np.any(lo_mask):
                pr_hi = pr_eq * hi_mask; pr_hi /= pr_hi.sum()
                pr_lo = pr_eq * lo_mask; pr_lo /= pr_lo.sum()
                res["bups_hi"] = avg(4, pr_hi)
                res["dh_from_ups_hi"] = float(1.0 / (4.0 * np.pi * res["bups_hi"])) if res["bups_hi"] > 0 else np.nan
                res["m_hi"] = avg(1, pr_hi)
                res["m_lo"] = avg(1, pr_lo)
                res["e_hi"] = avg(0, pr_hi)
                res["e_lo"] = avg(0, pr_lo)
                res["rho_hi_mean"] = float(np.sum(pr_hi * rho_v))
                res["rho_lo_mean"] = float(np.sum(pr_lo * rho_v))
                # The p-fold statistic is undefined for continuous XY spins.
                cp2 = avg(5, pr_hi)
                if cp2 > 0:
                    res["U_phi_hi"] = float(1.0 - avg(6, pr_hi) / (2.0 * cp2**2))
                res["dmu_dT_cc2"] = float(res["mu_eq"] * beta - beta * (res["e_hi"] - res["e_lo"]) / max(res["rho_hi_mean"] - res["rho_lo_mean"], 1e-12))
        else:
            res["bups_hi"] = avg(4, pr_s)
            res["dh_from_ups_hi"] = float(1.0 / (4.0 * np.pi * res["bups_hi"])) if res["bups_hi"] > 0 else np.nan
        # Note: chi_rho at mu_eq too
        res["chi_eq"] = float(beta * N * var_r)
    return res


def analyze(prefix, sig_frac=0.008, split_rho=0.58, dump_p=None):
    hdr, wins, C, bcnt, obs = load_umb(prefix)
    nmin, nmax, L = hdr["nmin"], hdr["nmax"], hdr["L"]
    N = L * L
    beta = 1.0 / hdr["T"]
    mu_ref = hdr["mu_ref"]
    n_occ = np.arange(nmin, nmax + 1, dtype=np.float64)
    log_Z, f, wham_err, ov_mins = solve_wham(C, wins, n_occ, beta, mu_ref)
    res = extract_obs(log_Z, n_occ, N, beta, mu_ref, obs=obs, cnt_tot=C.sum(axis=0),
                      sig_frac=sig_frac, split_rho=split_rho)
    res["wham_err"] = float(wham_err)
    res["ov_min"] = int(min(ov_mins)) if ov_mins else 0
    res["swap_min"] = float(min((w["swap_acc"] for w in wins[:-1]), default=1.0))
    res["n_zero_bins"] = int(np.sum(C.sum(axis=0) == 0))
    nb = bcnt.shape[0]
    jks = []
    for b in range(nb):
        Cj = C - bcnt[b]
        lZj, _, _, _ = solve_wham(Cj, wins, n_occ, beta, mu_ref, max_iter=2000, tol=1e-9)
        jks.append(extract_obs(lZj, n_occ, N, beta, mu_ref, sig_frac=sig_frac, split_rho=split_rho))
    for k in ["mu_star", "chi_max", "mu_eq", "dF", "dF_ew", "delta_rho", "U_drho"]:
        vals = np.array([x[k] for x in jks])
        m = vals.mean()
        res[k + "_err"] = float(np.sqrt((nb - 1) / nb * np.sum((vals - m) ** 2)))
    lZ1, _, _, _ = solve_wham(bcnt[:nb // 2].sum(axis=0), wins, n_occ, beta, mu_ref, max_iter=2000, tol=1e-9)
    lZ2, _, _, _ = solve_wham(bcnt[nb // 2:].sum(axis=0), wins, n_occ, beta, mu_ref, max_iter=2000, tol=1e-9)
    r1 = extract_obs(lZ1, n_occ, N, beta, mu_ref, sig_frac=sig_frac, split_rho=split_rho)
    r2 = extract_obs(lZ2, n_occ, N, beta, mu_ref, sig_frac=sig_frac, split_rho=split_rho)
    res["h1_dF"] = r1["dF"]; res["h2_dF"] = r2["dF"]
    res["h1_chi"] = r1["chi_max"]; res["h2_chi"] = r2["chi_max"]
    res["hdr"] = hdr
    if dump_p is not None:
        valid = np.isfinite(log_Z)
        lp = log_Z + beta * (res["mu_eq"] - mu_ref) * n_occ
        lp -= np.max(lp[valid])
        pr = np.zeros_like(lp); pr[valid] = np.exp(lp[valid]); pr /= pr.sum()
        cnt_tot = C.sum(axis=0)
        with open(dump_p, "w") as fp:
            fp.write("n_occ\trho\tP_eq\tlogP_eq\tcnt\te_cond\tm_cond\tbups_cond\n")
            for i in range(len(n_occ)):
                if cnt_tot[i] > 0:
                    fp.write(f"{int(n_occ[i])}\t{n_occ[i]/N:.6f}\t{pr[i]:.8e}\t{np.log(max(pr[i],1e-300)):.6f}\t"
                             f"{int(cnt_tot[i])}\t{obs[i,0]/cnt_tot[i]:.6f}\t{obs[i,1]/cnt_tot[i]:.6f}\t{obs[i,4]/cnt_tot[i]:.6f}\n")
    return res


if __name__ == "__main__":
    args = sys.argv[1:]
    out_json = None
    split_rho = 0.58
    prefixes = []
    i = 0
    while i < len(args):
        if args[i] == "--json":
            out_json = args[i + 1]; i += 2
        elif args[i] == "--split":
            split_rho = float(args[i + 1]); i += 2
        else:
            prefixes.append(args[i]); i += 1
    results = {}
    print(f"{'prefix':<20} {'p':>2} {'L':>3} {'T':>6} {'ovM':>5} {'ig':>2} {'mu_eq':>9} {'chi_max':>12} {'dF_eq':>10} {'dF_ew':>5} {'drho':>11} {'U_dr':>6} {'m_eq':>6} {'chi_m':>7} {'bups_h':>6} {'dh_u':>6} {'dmu/dT':>6} {'h1/h2_dF':>9}")
    for pref in prefixes:
        r = analyze(pref, split_rho=split_rho)
        h = r["hdr"]
        name = pref.split("/")[-1]
        results[name] = r
        print(f"{name:<20} {h['p']:>2} {h['L']:>3} {h['T']:>6.4f} {r['ov_min']:>5} {r['int_gaps']:>2} "
              f"{r['mu_eq']:>9.5f} {r['chi_max']:>7.1f}±{r['chi_max_err']:<4.1f} "
              f"{r['dF']:>5.2f}±{r['dF_err']:<4.2f} {r['dF_ew']:>5.2f} "
              f"{r['delta_rho']:>5.3f}±{r['delta_rho_err']:<5.3f} {r['U_drho']:>6.3f} "
              f"{r.get('m_eq',np.nan):>6.3f} {r.get('chi_m_eq',np.nan):>7.1f} "
              f"{r.get('bups_hi',np.nan):>6.3f} {r.get('dh_from_ups_hi',np.nan):>6.4f} "
              f"{r.get('dmu_dT_cc',np.nan):>6.3f} {r['h1_dF']:>4.2f}/{r['h2_dF']:<4.2f}")
    if out_json:
        with open(out_json, "w") as fp:
            json.dump(results, fp, indent=2)
