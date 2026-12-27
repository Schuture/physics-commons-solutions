#!/usr/bin/env python3
"""Analysis utilities for su2higgs_v6 CSV outputs:
- Exact canonical free-energy F(rbar) = -log P_can(rbar) with 10-block jackknife errors,
  supporting:
    * plain:    exp(W_tot)                          (1-ensemble full-volume / low-k)
    * ht_ncov:  exp(W_tot) / (mult * ncov)          (exact Horvitz-Thompson on {N_cov >= 1})
    * rb:       exp(-log_geff)                      (exact Rao-Blackwellized / marginalized over I, x0)
    * ht_naive: exp(W_tot) / mult                   (diagnostic only: biased by N_cov when N_cov < V)
- Exact fixed-window-centre single-ensemble free-energy differences F_can^fix(k, A) - F_can^fix(0).
- Two-peak equilibrium observables, round-trip tunneling times, and chi2 agreement checks.
"""
import math, re
import numpy as np

def parse_log_wall(log_text):
    m = re.search(r"EE_DONE\s+L=(\d+)\s+mode=(\w+)\s+sweeps=(\d+)\s+wall_s=([\d.]+)\s+ms_per_sw=([\d.]+)\s+rt=(\d+)\s+up=(\d+)\s+dn=(\d+)\s+ert=(\d+)\s+acc_sw=([\d.]+)\s+acc_sh=([\d.]+)\s+acc_h=([\d.]+)\s+acc_g=([\d.]+)", log_text)
    if not m:
        return None
    return {
        "L": int(m.group(1)), "mode": m.group(2), "sweeps": int(m.group(3)),
        "wall_s": float(m.group(4)), "ms_per_sw": float(m.group(5)),
        "rt": int(m.group(6)), "up": int(m.group(7)), "dn": int(m.group(8)),
        "ert": int(m.group(9)), "acc_sw": float(m.group(10)), "acc_sh": float(m.group(11)),
        "acc_h": float(m.group(12)), "acc_g": float(m.group(13)),
    }

def load_csv(path):
    return np.genfromtxt(path, delimiter=",", names=True)

def reweight_weights(d, weight_mode="auto"):
    """Return unnormalized canonical weights and a boolean mask of rows where the weight is valid."""
    names = d.dtype.names
    if weight_mode == "auto":
        if "log_geff" in names and np.any(np.isfinite(d["log_geff"])):
            weight_mode = "rb"
        elif "ncov" in names and np.any(np.isfinite(d["ncov"]) & (d["ncov"] > 0)):
            weight_mode = "ht_ncov"
        elif "mult" in names:
            weight_mode = "ht_naive"
        else:
            weight_mode = "plain"

    if weight_mode == "rb":
        ok = np.isfinite(d["log_geff"])
        lw = np.where(ok, -d["log_geff"], -np.inf)
    elif weight_mode == "ht_ncov":
        ok = np.isfinite(d["ncov"]) & (d["ncov"] > 0)
        lw = np.where(ok, d["W_tot"] - np.log(np.maximum(d["mult"], 1.0)) - np.log(np.maximum(d["ncov"], 1.0)), -np.inf)
    elif weight_mode == "ht_naive":
        ok = np.isfinite(d["W_tot"])
        lw = d["W_tot"] - np.log(np.maximum(d["mult"], 1.0))
    elif weight_mode == "plain":
        ok = np.isfinite(d["W_tot"])
        lw = d["W_tot"].copy()
    else:
        raise ValueError(f"Unknown weight_mode: {weight_mode}")

    lw_max = np.max(lw[ok]) if np.any(ok) else 0.0
    wt = np.where(ok, np.exp(lw - lw_max), 0.0)
    return wt, ok

def reweight_F(d, edges, nblk=10, use_ht=True, weight_mode=None, row_mask=None):
    """Return centers, F (anchored at min), F_err (jackknife over nblk blocks)."""
    if weight_mode is None:
        if not use_ht:
            weight_mode = "plain"
        elif "ncov" in d.dtype.names and np.any(np.isfinite(d["ncov"]) & (d["ncov"] > 0)):
            weight_mode = "ht_ncov"
        else:
            weight_mode = "ht_naive"
    wt_all, ok = reweight_weights(d, weight_mode)
    if row_mask is not None:
        ok = ok & row_mask
    r = d["rbar"][ok]
    wt = wt_all[ok]
    nb = len(edges) - 1
    centers = 0.5 * (edges[:-1] + edges[1:])
    n = (len(r) // nblk) * nblk
    if n < nblk:
        return centers, np.full(nb, np.nan), np.full(nb, np.nan)
    r = r[:n]; wt = wt[:n]
    b_idx = np.clip(np.digitize(r, edges) - 1, -1, nb)

    def hist_from_mask(mask):
        h = np.zeros(nb)
        for k in range(nb):
            sel = mask & (b_idx == k)
            if np.any(sel):
                h[k] = wt[sel].sum()
        return h

    full_h = hist_from_mask(np.ones(n, dtype=bool))
    with np.errstate(divide="ignore"):
        F = -np.log(full_h)
    valid = np.isfinite(F)
    if not np.any(valid):
        return centers, F, np.full(nb, np.nan)
    ref = np.min(F[valid])
    F = F - ref

    # Jackknife blocks
    blk_id = np.arange(n) // (n // nblk)
    jks = np.full((nblk, nb), np.nan)
    for b in range(nblk):
        hb = hist_from_mask(blk_id != b)
        with np.errstate(divide="ignore"):
            Fb = -np.log(hb)
        vb = np.isfinite(Fb) & valid
        if np.any(vb):
            Fb = Fb - np.min(Fb[valid]) if np.all(np.isfinite(Fb[valid])) else Fb - np.min(Fb[vb])
        jks[b] = Fb
    Ferr = np.full(nb, np.nan)
    for k in range(nb):
        vals = jks[:, k]
        if np.all(np.isfinite(vals)):
            Ferr[k] = math.sqrt((nblk - 1) / nblk * np.sum((vals - vals.mean())**2))
    return centers, F, Ferr

def fixed_centre_F(d, ens_idx, extra_mask=None, nblk=10):
    """Exact canonical free energy F_can^fix(ens=ens_idx, extra_mask) - F_can^fix(ens=0)
    for a FIXED window centre x0:
      E_pi[ 1[I=k, A] exp(W_k + eta_k) ] / E_pi[ 1[I=0] exp(W_0 + eta_0) ]
      = Z_can(1_k(x0=0) & A) / Z_can(1_0(x0=0)).
    Note: NO 1/m factor is divided out here because we condition on a single ensemble I=k.
    """
    m0 = d["ens"] == 0
    mk = d["ens"] == ens_idx
    if extra_mask is not None:
        mk = mk & extra_mask
    if not (np.any(m0) and np.any(mk)):
        return None, None
    lw = d["W_tot"]
    # Evaluate ratio stably using per-subset max shifts
    def eval_ratio(sel):
        s0 = sel & m0; sk = sel & mk
        if not (np.any(s0) and np.any(sk)):
            return np.nan
        l0 = lw[s0]; lk = lw[sk]
        m_0 = l0.max(); m_k = lk.max()
        log_z0 = m_0 + math.log(np.sum(np.exp(l0 - m_0)))
        log_zk = m_k + math.log(np.sum(np.exp(lk - m_k)))
        return -(log_zk - log_z0)
    n = (len(d) // nblk) * nblk
    full = eval_ratio(np.arange(len(d)) < n)
    blk_id = np.arange(len(d)) // max(1, n // nblk)
    jks = []
    for b in range(nblk):
        sel = (np.arange(len(d)) < n) & (blk_id != b)
        jks.append(eval_ratio(sel))
    jks = np.array(jks)
    err = float(math.sqrt((nblk - 1) / nblk * np.sum((jks - jks.mean())**2))) if np.all(np.isfinite(jks)) else None
    return float(full), err

def count_rt_series(x, lo, hi):
    st = 0; ups = 0; dns = 0
    t_lo = None; t_hi = None
    up_ts, dn_ts, rt_ts = [], [], []
    last_lo = None
    for t, v in enumerate(x):
        if v <= lo:
            if st == 1:
                dns += 1
                if t_hi is not None: dn_ts.append(t - t_hi)
                if last_lo is not None: rt_ts.append(t - last_lo)
                last_lo = t
            elif st == 0:
                last_lo = t
            if st != -1: t_lo = t
            st = -1
        elif v >= hi:
            if st == -1:
                ups += 1
                if t_lo is not None: up_ts.append(t - t_lo)
            if st != 1: t_hi = t
            st = 1
    rt = min(ups, dns)
    return {
        "ups": ups, "dns": dns, "rt": rt,
        "tau_rt": float(len(x) / rt) if rt > 0 else float("inf"),
        "tau_rt_err": float(len(x) / (rt * math.sqrt(rt))) if rt > 0 else float("inf"),
        "mean_up": float(np.mean(up_ts)) if up_ts else float("inf"),
        "mean_dn": float(np.mean(dn_ts)) if dn_ts else float("inf"),
        "rt_times": rt_ts,
    }

def equal_area_shift_and_barrier(centers, F):
    """Find linear shift delta*r that equalizes probability of symmetric & broken peaks,
    then return delta, rho_S, rho_B, barrier dF_slab (from equal-weight peak max to dip min)."""
    valid = np.isfinite(F)
    c = centers[valid]; f = F[valid]
    if len(c) < 10:
        return None
    # Split around midpoint of peak region
    mid = 0.5 * (c.min() + c.max())
    def area_diff(delta):
        g = f + delta * (c - mid)
        g -= g.min()
        p = np.exp(-g)
        # Find local min in middle third
        mask_mid = (c > 4.5) & (c < 13.0)
        if not np.any(mask_mid):
            return 0.0
        idx_min = np.argmin(g[mask_mid])
        c_sep = c[mask_mid][idx_min]
        return math.log(p[c < c_sep].sum() + 1e-300) - math.log(p[c >= c_sep].sum() + 1e-300)
    # Bisection for delta
    lo, hi = -2.0, 2.0
    if area_diff(lo) * area_diff(hi) > 0:
        return None
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if area_diff(m) * area_diff(lo) <= 0: hi = m
        else: lo = m
    delta = 0.5 * (lo + hi)
    g = f + delta * (c - mid)
    g -= g.min()
    # Locate sym peak, broken peak, and barrier dip
    m_s = c < 5.0
    m_b = c > 11.0
    m_d = (c > 4.5) & (c < 13.5)
    rho_S = c[m_s][np.argmin(g[m_s])]
    rho_B = c[m_b][np.argmin(g[m_b])]
    dF_dip = g[m_d].max()
    # Effective peak height (area vs dip): wait in 1D histogram barrier = g_dip - 0.5*(g_sym_min + g_brk_min)
    g_sym = g[m_s].min(); g_brk = g[m_b].min()
    return {
        "delta": delta, "rho_S": rho_S, "rho_B": rho_B,
        "dR2": rho_B - rho_S,
        "dF_barrier": dF_dip - 0.5 * (g_sym + g_brk),
        "g_eq": g, "c": c,
    }

def compare_F_chi2(c1, F1, E1, c2, F2, E2):
    """Align two F(rbar) curves by optimal constant offset and report chi2/dof."""
    m = np.isfinite(F1) & np.isfinite(F2) & np.isfinite(E1) & np.isfinite(E2) & (E1 > 0) & (E2 > 0)
    if m.sum() < 2:
        return np.nan, 0, np.nan
    diff = F1[m] - F2[m]
    var = E1[m]**2 + E2[m]**2
    w = 1.0 / var
    shift = np.sum(w * diff) / np.sum(w)
    chi2 = float(np.sum(w * (diff - shift)**2))
    dof = int(m.sum() - 1)
    return chi2, dof, chi2 / dof
