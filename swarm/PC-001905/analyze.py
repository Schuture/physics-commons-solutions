#!/usr/bin/env python3
"""Analysis, metrics, tables, and diagnostic plots for PC-001905 atomistic-to-EPM pipeline."""
import argparse
import glob
import json
import math
import os
import re
import numpy as np


def load_curve(path):
    hdr = {}
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                for m in re.finditer(r"(\w+)=([^\s]+)", line):
                    hdr[m.group(1)] = m.group(2)
                continue
            rows.append([float(x) for x in line.split()])
    arr = np.array(rows, dtype=float)
    return hdr, arr


def load_sites(path):
    hdr = {}
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                for m in re.finditer(r"(\w+)=([^\s]+)", line):
                    hdr[m.group(1)] = m.group(2)
                continue
            rows.append([float(x) for x in line.split()])
    return hdr, np.array(rows, dtype=float)


def load_seq(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([float(x) for x in line.split()])
    return np.array(rows, dtype=float) if rows else np.zeros((0, 15))


def curve_metrics(g, s, g_ss_min=0.18):
    # Elastic slope: linear fit on g <= 0.01 (first 3+ points)
    m_el = (g >= 0.0) & (g <= 0.012)
    if m_el.sum() >= 2:
        G_eff = float(np.polyfit(g[m_el], s[m_el], 1)[0])
    else:
        G_eff = float((s[1] - s[0]) / max(1e-9, g[1] - g[0]))
    # Smooth slightly only for peak location? Report both raw peak and binned peak
    i_pk = int(np.argmax(s))
    s_pk = float(s[i_pk])
    g_pk = float(g[i_pk])
    m_ss = g >= g_ss_min
    s_ss = float(np.mean(s[m_ss])) if m_ss.any() else float(s[-1])
    os_val = s_pk - s_ss
    return {
        "G_eff": G_eff,
        "s_peak": s_pk,
        "g_peak": g_pk,
        "s_ss": s_ss,
        "overshoot": os_val,
    }


def compare_curves(g_ref, s_ref, g_pred, s_pred, g_ss_min=0.18):
    s_p = np.interp(g_ref, g_pred, s_pred)
    rmse = float(np.sqrt(np.mean((s_p - s_ref) ** 2)))
    m_ref = curve_metrics(g_ref, s_ref, g_ss_min)
    m_prd = curve_metrics(g_ref, s_p, g_ss_min)
    denom = max(1e-9, abs(m_ref["s_ss"]))
    return {
        "rmse": rmse,
        "nrmse_ss": rmse / denom,
        "rel_G": (m_prd["G_eff"] - m_ref["G_eff"]) / max(1e-9, abs(m_ref["G_eff"])),
        "rel_s_peak": (m_prd["s_peak"] - m_ref["s_peak"]) / max(1e-9, abs(m_ref["s_peak"])),
        "d_g_peak": m_prd["g_peak"] - m_ref["g_peak"],
        "rel_s_ss": (m_prd["s_ss"] - m_ref["s_ss"]) / denom,
        "ref": m_ref,
        "pred": m_prd,
    }


def average_curves(paths):
    curves = []
    g0 = None
    for p in paths:
        h, a = load_curve(p)
        g, s = a[:, 0], a[:, 1]
        if g0 is None:
            g0 = g
        curves.append(np.interp(g0, g, s))
    arr = np.array(curves)
    mean = np.mean(arr, axis=0)
    sem = np.std(arr, axis=0, ddof=1) / math.sqrt(len(curves)) if len(curves) > 1 else np.zeros_like(mean)
    return g0, mean, sem, arr


def summarize_probe(site_paths, seq_paths):
    sites = np.vstack([load_sites(p)[1] for p in site_paths])
    seqs = np.vstack([load_seq(p) for p in seq_paths if os.path.exists(p)])
    h0, _ = load_sites(site_paths[0])
    out = {
        "G0": float(h0.get("G0", 0)),
        "K0": float(h0.get("K0", 0)),
        "w": float(h0.get("w", 0)),
        "R_in": float(h0.get("R_in", 0)),
        "n_sites": int(len(sites)),
        "x_proj_mean": float(np.mean(sites[:, 6])),
        "x_proj_std": float(np.std(sites[:, 6])),
        "tau_c_1_mean": float(np.mean(sites[:, 7])),
        "mu_loc_mean": float(np.mean(sites[:, 5])),
        "mu_loc_std": float(np.std(sites[:, 5])),
        "s2_0_std": float(np.std(sites[:, 3])),
        "r_evt_frac_in": float(np.mean(sites[:, 11] <= float(h0.get("R_in", 5.0)))) if len(sites) else 0.0,
    }
    by_n = {}
    if len(seqs):
        for n in sorted(set(seqs[:, 2].astype(int))):
            sub = seqs[seqs[:, 2].astype(int) == n]
            by_n[int(n)] = {
                "count": int(len(sub)),
                "tau_c_mean": float(np.mean(sub[:, 5])),
                "tau_c_std": float(np.std(sub[:, 5])),
                "dt_res_mean": float(np.mean(sub[:, 6])),
                "drop_c_mean": float(np.mean(sub[:, 7])),
                "m2_mean": float(np.mean(sub[:, 10])),
                "mu_after_mean": float(np.mean(sub[:, 14])),
                "r_evt_frac_in": float(np.mean(sub[:, 12] <= float(h0.get("R_in", 5.0)))),
            }
        # Correlation between tau_c and drop_c (and m2)
        corr_td = float(np.corrcoef(seqs[:, 5], seqs[:, 7])[0, 1]) if len(seqs) > 2 else 0.0
        out["corr_tauc_drop"] = corr_td
    out["by_n"] = by_n
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe_summary", action="store_true")
    ap.add_argument("--sites", nargs="*", default=[])
    ap.add_argument("--seq", nargs="*", default=[])
    args = ap.parse_args()
    if args.probe_summary:
        print(json.dumps(summarize_probe(args.sites, args.seq), indent=2))


if __name__ == "__main__":
    main()
