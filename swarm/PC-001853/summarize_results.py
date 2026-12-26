#!/usr/bin/env python3
"""Parse, aggregate (with leave-one-seed-out jackknife SE), and print all PC-001853 tables.

Handles the updated analyze_excitations.cpp format:
  RATES    : 23 fields (incl. d_unf_any)
  CBFIX    : scaled-bond controls converted to the same counts
  R_m is a ratio of mark switch-offs, with no inference about state loss.
  PAIR     : 12 fields (active->active and active->next onset)
  ESH      : 14 fields (C_sig, C_pos, C_ten, birth_cos4, birth_tens, birth_cnt)
  KICK_SUM : 23 fields (raw, strictly quiescent clean, far-field Eshelby, isotropic 1/r^2)
  KICK_BIN : 15 fields (binned P(hop) for raw, clean, and far-field Eshelby)
"""
import argparse
import math
from collections import defaultdict
import numpy as np


def load_all(path):
    rates = defaultdict(list)
    pairs = defaultdict(list)
    esh = defaultdict(list)
    kick_sum = defaultdict(list)
    kick_bin = defaultdict(list)
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            p = line.split(",")
            tag = p[0]
            if tag == "RATES" and len(p) >= 22:
                vals = [float(x) for x in p[7:23]]
                if len(vals) < 16:
                    vals.append(float("nan"))
                rates[(p[1], p[2], float(p[3]), int(p[4]), float(p[6]))].append(
                    (int(p[5]), np.array(vals, dtype=float))
                )
            elif tag == "CBFIX" and len(p) == 17:
                # Reorder the bond control's counts into the RATES convention.
                ss, sh, n0u, bu, n0f, bf, n1u, du, n1f, df = map(float, p[7:])
                vals = [ss, sh, n0u+n0f, n1u+n1f, n0u, bu, n0f, bf,
                        n1u, du, n1f, df, n0u, bu, 0, 0]
                meta = f"cthr={float(p[5]):.2f}_R=2.50_K=1"
                rates[(tag, meta, float(p[1]), int(p[2]), float(p[4]))].append(
                    (int(p[3]), np.array(vals, dtype=float))
                )
            elif tag == "PAIR" and len(p) >= 12:
                pairs[(float(p[1]), int(p[2]), float(p[4]), float(p[5]), int(p[6]), float(p[7]))].append(
                    (int(p[3]), np.array([float(x) for x in p[8:12]], dtype=float))
                )
            elif tag == "ESH" and len(p) >= 14:
                esh[(float(p[1]), int(p[2]), float(p[4]), float(p[5]))].append(
                    (int(p[3]), np.array([float(x) for x in p[6:14]], dtype=float))
                )
            elif tag == "KICK_SUM" and len(p) >= 23:
                kick_sum[(float(p[1]), int(p[2]), float(p[4]), float(p[5]), float(p[6]))].append(
                    (int(p[3]), np.array([float(x) for x in p[7:23]], dtype=float))
                )
            elif tag == "KICK_BIN" and len(p) >= 15:
                kick_bin[(float(p[1]), int(p[2]), float(p[4]), float(p[5]), float(p[6]), int(p[7]), float(p[8]))].append(
                    (int(p[3]), np.array([float(x) for x in p[9:15]], dtype=float))
                )
    return rates, pairs, esh, kick_sum, kick_bin


def sdiv(a, b):
    return a / b if b > 0 else float("nan")


def jk(rows, fn):
    arr = np.array([r[1] for r in rows], dtype=float)
    tot = arr.sum(axis=0)
    est = fn(tot)
    M = len(arr)
    if M < 2:
        return est, float("nan")
    jks = np.array([fn(tot - arr[i]) for i in range(M)], dtype=float)
    if np.any(np.isnan(jks)) or np.any(np.isinf(jks)):
        return est, float("nan")
    return est, math.sqrt((M - 1) / M * np.sum((jks - np.mean(jks)) ** 2))


def m_rates(v, dt_w):
    sum_sites, sum_h, n0_tot, n1_tot = v[0], v[1], v[2], v[3]
    n0_unf, b_unf, n0_fac, b_fac = v[4], v[5], v[6], v[7]
    n1_unf, d_unf, n1_fac, d_fac = v[8], v[9], v[10], v[11]
    n0_ua, b_ua, n1_ua, d_ua = v[12], v[13], v[14], v[15]
    c = sdiv(sum_h, sum_sites)
    kp_unf = sdiv(b_unf, n0_unf) / dt_w
    kp_fac = sdiv(b_fac, n0_fac) / dt_w
    kp_all = sdiv(b_unf + b_fac, n0_tot) / dt_w
    km_unf = sdiv(d_unf, n1_unf) / dt_w
    km_fac = sdiv(d_fac, n1_fac) / dt_w
    km_all = sdiv(d_unf + d_fac, n1_tot) / dt_w
    R_p = sdiv(kp_fac, kp_unf) if (not math.isnan(kp_unf) and kp_unf > 0) else float("nan")
    R_m = sdiv(km_fac, km_unf) if (not math.isnan(km_unf) and km_unf > 0) else float("nan")
    fp_unf = sdiv(b_unf, b_unf + b_fac)
    p0_unf = sdiv(n0_unf, n0_tot)
    fm_unf = sdiv(d_unf, d_unf + d_fac)
    q0_unf = sdiv(n1_unf, n1_tot)
    return {
        "c": c, "kp_unf": kp_unf, "kp_fac": kp_fac, "kp_all": kp_all, "R_p": R_p,
        "km_unf": km_unf, "km_fac": km_fac, "km_all": km_all, "R_m": R_m,
        "fp_unf": fp_unf, "p0_unf": p0_unf, "supp_p": sdiv(fp_unf, p0_unf),
        "fm_unf": fm_unf, "q0_unf": q0_unf, "supp_m": sdiv(fm_unf, q0_unf),
        "b_unf": b_unf, "b_fac": b_fac, "d_unf": d_unf, "d_fac": d_fac,
        "kp_ua": sdiv(b_ua, n0_ua) / dt_w, "km_ua": sdiv(d_ua, n1_ua) / dt_w,
        "n0_unf": n0_unf, "n0_fac": n0_fac, "n1_unf": n1_unf, "n1_fac": n1_fac,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--label", default="CR")
    ap.add_argument("--meta_substr", default="")
    ap.add_argument("--dtw", type=float, default=None)
    ap.add_argument("--show_pair", action="store_true")
    ap.add_argument("--pair_lag", type=int, default=1)
    ap.add_argument("--show_esh", action="store_true")
    ap.add_argument("--show_kick", action="store_true")
    ap.add_argument("--kick_R", type=float, default=3.0)
    args = ap.parse_args()

    rates, pairs, esh, kick_sum, kick_bin = load_all(args.path)

    rows_out = []
    for (label, meta, T, N, dt_w), rows in rates.items():
        if label != args.label:
            continue
        if args.meta_substr and args.meta_substr not in meta:
            continue
        if args.dtw is not None and abs(dt_w - args.dtw) > 1e-3:
            continue
        tot = np.sum([r[1] for r in rows], axis=0)
        m = m_rates(tot, dt_w)
        _, rp_se = jk(rows, lambda v: m_rates(v, dt_w)["R_p"])
        _, rm_se = jk(rows, lambda v: m_rates(v, dt_w)["R_m"])
        _, ku_se = jk(rows, lambda v: m_rates(v, dt_w)["kp_unf"])
        _, kf_se = jk(rows, lambda v: m_rates(v, dt_w)["kp_fac"])
        _, fp_se = jk(rows, lambda v: m_rates(v, dt_w)["fp_unf"])
        rows_out.append((T, N, dt_w, meta, len(rows), m, rp_se, rm_se, ku_se, kf_se, fp_se))

    rows_out.sort(key=lambda x: (x[1], x[2], x[3], -x[0]))
    if rows_out:
        print("R_- describes mark switch-offs only. Individual rows below are unfiltered.")
        print(f"=== {args.label} (filter='{args.meta_substr}') ===")
        print(f"{'T':>6} {'N':>5} {'dtw':>5} {'ns':>2} {'meta':28s} {'c':>7} {'b_unf':>6} {'b_fac':>6} {'kp_unf':>9} {'kp_fac':>9} {'R_+ (se)':>14} {'fp_unf':>6} {'p0':>6} {'d_unf':>6} {'d_fac':>6} {'p_off':>6} {'R_- (se)':>12}")
        for T, N, dt_w, meta, ns, m, rp_se, rm_se, ku_se, kf_se, fp_se in rows_out:
            print(f"{T:6.3f} {N:5d} {dt_w:5.1f} {ns:2d} {meta:28s} {m['c']:7.4f} {m['b_unf']:6.0f} {m['b_fac']:6.0f} "
                  f"{m['kp_unf']:9.2e} {m['kp_fac']:9.2e} {m['R_p']:7.2f}({rp_se:5.2f}) {m['fp_unf']:6.3f} {m['p0_unf']:6.3f} "
                  f"{m['d_unf']:6.0f} {m['d_fac']:6.0f} {m['km_all']*dt_w:6.3f} {m['R_m']:5.2f}({rm_se:4.2f})")

    if args.show_pair and pairs:
        print(f"\n=== PAIR G_birth(r) = obs/exp - 1 (lag={args.pair_lag}) ===")
        by_key = defaultdict(list)
        for (T, N, dt_w, a, lag, rmid), rows in pairs.items():
            if lag != args.pair_lag:
                continue
            tot = np.sum([r[1] for r in rows], axis=0)
            g_b, g_b_se = jk(rows, lambda v: sdiv(v[2], v[3]) - 1.0)
            g_a, _ = jk(rows, lambda v: sdiv(v[0], v[1]) - 1.0)
            by_key[(T, N, dt_w, a)].append((rmid, g_a, g_b, g_b_se, tot[2]))
        for k in sorted(by_key.keys(), reverse=True):
            vals = sorted(by_key[k])
            s = " ".join(f"{r:.1f}:{gb:+.2f}({int(cnt)})" for r, ga, gb, gse, cnt in vals if r >= 1.4)
            print(f"T={k[0]:.3f} N={k[1]} dtw={k[2]:.0f} a={k[3]:.2f} | {s}")

    if args.show_esh and esh:
        print("\n=== ESHELBY C_sig(r), C_pos(r), C_ten(r), birth_cos4(r), birth_tens(r) ===")
        by_key = defaultdict(list)
        for (T, N, dt_is, rmid), rows in esh.items():
            tot = np.sum([r[1] for r in rows], axis=0)
            cs, cs_se = jk(rows, lambda v: sdiv(v[0], v[1]))
            cp, cp_se = jk(rows, lambda v: sdiv(v[2], v[4]))
            ct, ct_se = jk(rows, lambda v: sdiv(v[3], v[4]))
            bp, bp_se = jk(rows, lambda v: sdiv(v[5], v[7]))
            bt, bt_se = jk(rows, lambda v: sdiv(v[6], v[7]))
            by_key[(T, N, dt_is)].append((rmid, cs, cs_se, cp, ct, bp, bt, tot[4], tot[7]))
        for k in sorted(by_key.keys(), reverse=True):
            vals = sorted(by_key[k])
            print(f"T={k[0]:.3f} C_sig*r^2: " + " ".join(f"{r:.1f}:{cs*r*r:+.2f}" for r, cs, cse, cp, ct, bp, bt, rc, bc in vals if 1.6 <= r <= 14.5))
            print(f"T={k[0]:.3f} b_cos4:    " + " ".join(f"{r:.1f}:{bp:+.3f}({int(bc)})" for r, cs, cse, cp, ct, bp, bt, rc, bc in vals if 1.6 <= r <= 14.5))
            print(f"T={k[0]:.3f} b_tens:    " + " ".join(f"{r:.1f}:{bt:+.3f}" for r, cs, cse, cp, ct, bp, bt, rc, bc in vals if 1.6 <= r <= 14.5))

    if args.show_kick and kick_sum:
        print(f"\n=== STRESS-KICK ON UNFACILITATED SITES (R_cut={args.kick_R}) ===")
        for k in sorted(kick_sum.keys(), reverse=True):
            if abs(k[4] - args.kick_R) > 1e-2:
                continue
            rows = kick_sum[k]
            tot = np.sum([r[1] for r in rows], axis=0)
            ch, sdh, st0h, cq, sdq, st0q = tot[0:6]
            cch, csdh, cst0h, ccq, csdq, cst0q = tot[6:12]
            efh, efq, eih, eiq = tot[12:16]
            r_raw, r_raw_se = jk(rows, lambda v: sdiv(sdiv(v[1], v[0]), sdiv(v[4], v[3])))
            r_cln, r_cln_se = jk(rows, lambda v: sdiv(sdiv(v[7], v[6]), sdiv(v[10], v[9])))
            r_esh, r_esh_se = jk(rows, lambda v: sdiv(sdiv(v[12], v[0]), sdiv(v[13], v[3])))
            r_iso, r_iso_se = jk(rows, lambda v: sdiv(sdiv(v[14], v[0]), sdiv(v[15], v[3])))
            r_t0c, r_t0c_se = jk(rows, lambda v: sdiv(sdiv(v[8], v[6]), sdiv(v[11], v[9])))
            print(f"T={k[0]:.3f} N={k[1]} R={k[4]:.1f} | raw({int(ch)}/{int(cq)})={r_raw:.3f}({r_raw_se:.3f}) | "
                  f"CLEAN({int(cch)}/{int(ccq)}) dtau={r_cln:.3f}({r_cln_se:.3f}) tau0={r_t0c:.3f}({r_t0c_se:.3f}) | "
                  f"ESH_far={r_esh:.3f}({r_esh_se:.3f}) ISO_far={r_iso:.3f}({r_iso_se:.3f})")
        print("  -- CLEAN binned P(hop | dr_local<0.05, |dtau_prior|) --")
        by_k = defaultdict(list)
        for (T, N, dt_is, is_a, is_R, b, edge), rows in kick_bin.items():
            if abs(is_R - args.kick_R) > 1e-2:
                continue
            tot = np.sum([r[1] for r in rows], axis=0)
            by_k[(T, N, dt_is, is_a, is_R)].append((b, edge, tot[0], tot[1], tot[2], tot[3], tot[4], tot[5]))
        for k in sorted(by_k.keys(), reverse=True):
            vals = sorted(by_k[k])
            sc = " ".join(f"[{e:.3f}]:{100*sdiv(ch,ct):.3f}%({int(ch)}/{int(ct)})" for b, e, st, sh, ct, ch, et, eh in vals if ct >= 50)
            se = " ".join(f"[{e:.3f}]:{100*sdiv(eh,et):.3f}%({int(eh)}/{int(et)})" for b, e, st, sh, ct, ch, et, eh in vals if et >= 50)
            print(f"  T={k[0]:.3f} CLEAN: {sc}")
            print(f"  T={k[0]:.3f} ESH  : {se}")


if __name__ == "__main__":
    main()
