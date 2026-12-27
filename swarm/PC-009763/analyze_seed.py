#!/usr/bin/env python3
"""Analyze sim_harmonic bulk/seed output files: interface R(t), excess overlap, velocity v."""
import sys, math, re
import numpy as np

def parse_header(line):
    meta = {}
    for tok in line.lstrip('#').strip().split():
        if '=' in tok:
            k, v = tok.split('=', 1)
            try:
                meta[k] = float(v)
            except ValueError:
                meta[k] = v
    return meta

def load_seed(path):
    meta = {}
    globals_list = []
    profiles = {} # t -> list of rows
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('#'):
                if 'mode=' in line:
                    meta = parse_header(line)
                continue
            parts = line.split()
            if parts[0] == 'G':
                globals_list.append([float(x) for x in parts[1:]])
            elif parts[0] == 'P':
                t = float(parts[1])
                row = [float(x) for x in parts[2:]] # r_mid n_mob n_ref rho q1 q2 qs qkb pe
                profiles.setdefault(t, []).append(row)
    for t in profiles:
        profiles[t] = np.array(profiles[t])
    return meta, np.array(globals_list), profiles

def interp_radius(r, q, q_thr):
    """Find largest r where q crosses q_thr from above to below."""
    for i in range(len(r) - 1):
        if q[i] >= q_thr and q[i+1] < q_thr:
            frac = (q[i] - q_thr) / (q[i] - q[i+1] + 1e-15)
            return r[i] + frac * (r[i+1] - r[i])
    return float('nan')

def summarize_seed(path, col=4, q_thr=0.35, verbose=True):
    """col: 4=q_coll_same, 5=q_coll_blind, 6=q_self, 7=q_kb, 8=pe_mob."""
    meta, G, profs = load_seed(path)
    geom = meta.get('geom', 'sphere')
    Rs = meta.get('Rs', 0.0)
    L = meta.get('L', 10.0)
    dr = meta.get('dr', 0.5)
    times = sorted(profs.keys())
    rows = []
    for t in times:
        arr = profs[t]
        r = arr[:, 0]
        nref = arr[:, 2]
        q = arr[:, col]
        # Core average (r < max(1.0, 0.5*Rs)) and exterior average (r > min(0.45*L, Rs+3.0))
        core_mask = r <= max(1.0, 0.5 * Rs) if Rs > 0 else r <= 2.0
        ext_mask = (r >= min(0.42 * L, Rs + 2.5)) & (r <= 0.48 * L)
        q_core = float(np.mean(q[core_mask])) if np.any(core_mask) else float('nan')
        q_ext = float(np.mean(q[ext_mask])) if np.any(ext_mask) else float('nan')
        R_thr = interp_radius(r, q, q_thr)
        # Excess overlap using reference particle counts inside r <= 0.48*L (avoids cube corners)
        in_box = r <= 0.48 * L
        if geom == 'slab':
            ex = float(np.sum((q[in_box] - q_ext) * dr))
            q_ex_int = ex
        else:
            # 4 pi r^2 dr weight
            vol_w = 4.0 * math.pi * r[in_box]**2 * dr
            q_ex_int = float(np.sum((q[in_box] - q_ext) * vol_w))
        rows.append((t, q_core, q_ext, R_thr, q_ex_int))
    if verbose:
        print(f"File: {path}")
        print(f"  geom={geom} N={int(meta.get('N',0))} L={L:.3f} T={meta.get('T_rep',0)} c={meta.get('c',0)} "
              f"pin={meta.get('pin_mode','?')} Rs={Rs} perc={int(meta.get('perc_axes',-1))} "
              f"lfrac={meta.get('largest_frac',-1):.3f} free={meta.get('free_frac',-1):.3f}")
        print(f"  {'t':>10s} {'q_core':>8s} {'q_ext':>8s} {'R_thr':>8s} {'Q_excess':>10s} {'q_all':>8s} {'msd_s':>9s} {'msd_e':>9s} {'pe_all':>10s}")
        for idx, (t, qc, qe, R, qex) in enumerate(rows):
            g = G[idx] if idx < len(G) else [0]*7
            print(f"  {t:10.1f} {qc:8.4f} {qe:8.4f} {R:8.3f} {qex:10.3f} {g[1]:8.4f} {g[3]:9.2e} {g[4]:9.2e} {g[5]:10.3e}")
    return meta, G, rows

if __name__ == '__main__':
    col = 4
    q_thr = 0.35
    args = sys.argv[1:]
    paths = []
    for a in args:
        if a.startswith('col='): col = int(a.split('=')[1])
        elif a.startswith('thr='): q_thr = float(a.split('=')[1])
        else: paths.append(a)
    for p in paths:
        summarize_seed(p, col=col, q_thr=q_thr)
