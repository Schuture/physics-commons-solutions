#!/usr/bin/env python3
"""Inspect archived HMC and complex Langevin runs.

The HMC analysis retains the published equal-block truncation convention.
P and pbp in the original HMC CSVs lack the imaginary component. The projected
ratios are retained for audit purposes only and are labeled on output.
The CL means and within-run scales use all measurements in the supplied files.
Windowed correlations and block scales are descriptive for drifting runs.
"""
import csv
import glob
import math
import os
import re
import sys


def read_csv(path):
    with open(path) as f:
        r = csv.DictReader(f)
        if not r.fieldnames:
            return []
        nf = len(r.fieldnames)
        out = []
        for row in r:
            if len(row) == nf and all(v is not None and v != '' for v in row.values()):
                out.append(row)
        return out


def autocorr_window(xs, c=5.0):
    """Capped automatic window. Return tau, last lag, and whether the cap stopped the sum."""
    n = len(xs)
    if n < 8:
        return 0.5, 0, True
    m = sum(xs) / n
    var = sum((x - m) ** 2 for x in xs) / n
    if var < 1e-30:
        return 0.5, 0, True
    tau = 0.5
    max_w = n // 4
    for w in range(1, max_w + 1):
        cov = sum((xs[i] - m) * (xs[i + w] - m) for i in range(n - w)) / (n - w)
        rho = cov / var
        tau += rho
        if w >= c * tau:
            return max(0.5, tau), w, False
    return max(0.5, tau), max_w, True


def tau_int_sokal(xs, c=5.0):
    """Madras-Sokal window estimate, in units of measurement intervals."""
    return autocorr_window(xs, c)[0]


def jackknife_mean_se(xs, nb=12):
    n = len(xs)
    if n < 4:
        return (sum(xs) / max(1, n), 0.0)
    nb = min(nb, n // 2)
    bs = n // nb
    m_tot = nb * bs
    blocks = [sum(xs[b * bs:(b + 1) * bs]) for b in range(nb)]
    tot = sum(blocks)
    est = tot / m_tot
    jbs = [(tot - blk) / (m_tot - bs) for blk in blocks]
    se = math.sqrt((nb - 1) / nb * sum((j - est) ** 2 for j in jbs))
    return est, se


def jackknife_ratio_complex(num_r, num_i, den_r, den_i, nb=12):
    n = len(num_r)
    nb = min(nb, n // 2)
    bs = n // nb
    bn_r = [sum(num_r[b * bs:(b + 1) * bs]) for b in range(nb)]
    bn_i = [sum(num_i[b * bs:(b + 1) * bs]) for b in range(nb)]
    bd_r = [sum(den_r[b * bs:(b + 1) * bs]) for b in range(nb)]
    bd_i = [sum(den_i[b * bs:(b + 1) * bs]) for b in range(nb)]
    tn_r, tn_i, td_r, td_i = sum(bn_r), sum(bn_i), sum(bd_r), sum(bd_i)

    def cdiv(ar, ai, br, bi):
        d = br * br + bi * bi
        return ((ar * br + ai * bi) / d, (ai * br - ar * bi) / d)

    er, ei = cdiv(tn_r, tn_i, td_r, td_i)
    sr, si = 0.0, 0.0
    for b in range(nb):
        jr, ji = cdiv(tn_r - bn_r[b], tn_i - bn_i[b], td_r - bd_r[b], td_i - bd_i[b])
        sr += (jr - er) ** 2
        si += (ji - ei) ** 2
    fac = (nb - 1) / nb
    return (er, math.sqrt(fac * sr)), (ei, math.sqrt(fac * si))


def analyze_hmc(path):
    rows = read_csv(path)
    if not rows:
        return None
    pr = [float(r['phase_re']) for r in rows]
    pi = [float(r['phase_im']) for r in rows]
    blocks = min(12, len(rows) // 2)
    out = {'n': len(rows), 'used': blocks * (len(rows) // blocks),
           'path': path, 'projected': []}
    out['phase'] = (jackknife_mean_se(pr), jackknife_mean_se(pi))
    for col in ['P_re', 'Pol_re', 'pbp_re', 'nq_re']:
        xs = [float(r[col]) for r in rows]
        out['PQ_' + col] = jackknife_mean_se(xs)
        out['tau_' + col] = tau_int_sokal(xs)
        im_col = col.replace('_re', '_im')
        if im_col in rows[0]:
            xi = [float(r[im_col]) for r in rows]
        else:
            out['projected'].append(col)
            xi = [0.0] * len(xs)  # reconstruct the historical real-component ratio only
        nr = [xs[k] * pr[k] - xi[k] * pi[k] for k in range(len(xs))]
        ni = [xs[k] * pi[k] + xi[k] * pr[k] for k in range(len(xs))]
        out['RW_' + col] = jackknife_ratio_complex(nr, ni, pr, pi)
    return out


def analyze_cl(path):
    rows = read_csv(path)
    if not rows:
        return None
    out = {'n': len(rows), 'path': path}
    steps = [int(r['step']) for r in rows]
    out['step_range'] = (steps[0], steps[-1])
    # Match the 20-block C++ convention where it tiles the records. Use a
    # divisor for other lengths so no late CL rows are removed from the mean.
    def cl_mean_se(xs, maximum):
        n = len(xs)
        bins = [b for b in range(2, min(maximum,n//2)+1) if n % b == 0]
        if not bins:
            return sum(xs)/n, float("nan")
        return jackknife_mean_se(xs, max(bins))
    for col in ['NU', 'Nraw', 'Nkern', 'P_re', 'P_im', 'Pol_re', 'Pol_im',
                'pbp_re', 'pbp_im', 'nq_re', 'nq_im',
                'LK_P_re', 'LK_pbp_re', 'LK_nq_re', 'L1_P_re', 'L1_pbp_re', 'L1_nq_re']:
        if col not in rows[0]:
            continue
        xs = [float(r[col]) for r in rows]
        out[col] = cl_mean_se(xs, 20)
        out['tau_' + col] = tau_int_sokal(xs)
        out['first_' + col] = xs[0]
        out['last_' + col] = xs[-1]
    # Also compute second-half mean to check thermalization drift
    half = len(rows) // 2
    for col in ['P_re', 'pbp_re', 'nq_re', 'LK_P_re', 'NU']:
        xs = [float(r[col]) for r in rows[half:]]
        out['h2_' + col] = cl_mean_se(xs, 10)
    return out


def parse_log_extras(log_path):
    if not os.path.exists(log_path):
        return {}
    txt = open(log_path).read()
    info = {}
    m = re.search(r'CL_SUMMARY[^\n]+', txt)
    if m:
        info['summary_line'] = m.group(0)
    for key in ['LK_Pol', 'L1_Pol', 'LK_P2', 'L1_P2', 'LK_P', 'L1_P', 'LK_pbp', 'LK_nq', 'Polinv', 'Pinv']:
        m2 = re.search(rf'^\s+{key}\s*=\s*([+-]?[0-9.]+)\s*\+/-\s*([0-9.]+)', txt, re.M)
        if m2:
            info[key] = (float(m2.group(1)), float(m2.group(2)))
    for key in ['BOUNDARY_NU', 'BOUNDARY_DK', 'HIST_NKERN']:
        m3 = re.search(rf'^\s+{key}:\s*(.+)$', txt, re.M)
        if m3:
            info[key] = m3.group(1).strip()
    return info


def main():
    run_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), 'data')
    print(f"=== Analyzing {run_dir} ===")
    print("Finite-run diagnostics only. No error scale here establishes stationarity.")
    print("RW(real component) reweights Re O only. See review_extended.py for full-complex checks.")
    for p in sorted(glob.glob(os.path.join(run_dir, 'hmc_*.csv'))):
        if os.path.basename(p) == "hmc_4x4_b54_mu0.csv":
            print("Skipping excluded cold-start file (no accepted trajectories)", os.path.basename(p))
            continue
        res = analyze_hmc(p)
        if not res:
            continue
        print(f"\n[HMC] {os.path.basename(p)} (using {res['used']} of {res['n']} for ratios and means)")
        print(f"  phase   = {res['phase'][0][0]:+.4f} +/- {res['phase'][0][1]:.4f}")
        for col in ['P_re', 'Pol_re', 'pbp_re', 'nq_re']:
            pm, pe = res['PQ_' + col]
            (rm, re_), (im, ie) = res['RW_' + col]
            label = "RW(real component)" if col in res['projected'] else "RW"
            print(f"  {col:7s}: PQ={pm:+.4f}+/-{pe:.4f} (tau={res['tau_'+col]:.1f}) | {label}={rm:+.4f}+/-{re_:.4f} + i({im:+.4f}+/-{ie:.4f})")

    print("Archived scalar RK2 used all positive auxiliary signs.")
    for p in sorted(glob.glob(os.path.join(run_dir, 'w*.csv')) + glob.glob(os.path.join(run_dir, 'cl_*.csv'))):
        res = analyze_cl(p)
        if not res:
            continue
        logp = p[:-4] + '.log'
        ex = parse_log_extras(logp)
        print(f"\n[CL]  {os.path.basename(p)} (n={res['n']}, steps={res['step_range']})")
        if 'summary_line' in ex:
            print(" ", ex['summary_line'])
        print(f"  NU      = {res['NU'][0]:.5f}+/-{res['NU'][1]:.5f}  ({res['first_NU']:.5f} -> {res['last_NU']:.5f})")
        print(f"  Nkern   = {res['Nkern'][0]:.2f}+/-{res['Nkern'][1]:.2f}  (Nraw={res['Nraw'][0]:.2f})")
        for col in ['P_re', 'pbp_re', 'nq_re']:
            m, e = res[col]
            m2, e2 = res['h2_' + col]
            print(f"  {col:7s} = {m:+.4f}+/-{e:.4f} (tau={res['tau_'+col]:.1f}, 2nd-half={m2:+.4f}+/-{e2:.4f})")
        for col in ['LK_P_re', 'L1_P_re', 'LK_pbp_re', 'LK_nq_re']:
            m, e = res[col]
            print(f"  {col:9s} = {m:+.4f}+/-{e:.4f}")
        for key in ['LK_Pol', 'L1_Pol', 'LK_P2', 'L1_P2']:
            if key in ex:
                m, e = ex[key]
                print(f"  {key:9s} = {m:+.4f}+/-{e:.4f}")
        if 'HIST_NKERN' in ex:
            print("  HIST_NKERN:", ex['HIST_NKERN'])


if __name__ == '__main__':
    main()
