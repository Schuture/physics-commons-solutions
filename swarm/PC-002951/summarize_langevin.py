#!/usr/bin/env python3
"""Summarize particle-space canonical Langevin runs vs SHU_1, SHU_2, HS_2, and [1503]."""
import os
import numpy as np
from collections import defaultdict
from scipy.special import j0

DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')

def check_1d_nonpert():
    fn = os.path.join(DIR, 'lang_1d_N10_M1.dat')
    r = np.linspace(0, 40, 20001)
    ts = np.linspace(0, np.pi, 401)
    ps = np.array([np.trapezoid(r * (j0(r) ** 8) * j0(r * 2.0 * np.cos(t / 2.0)), r) / (2 * np.pi) for t in ts])
    den = np.trapezoid(ps, ts)
    ex = [1.0 + 9 * np.trapezoid(np.cos(q * ts) * ps, ts) / den for q in range(1, 6)]
    d = np.loadtxt(fn)
    print('=== 1D non-perturbative Langevin vs exact Bessel quadrature (M=1, N=10) ===')
    for i in range(5):
        print(f'  q={i+1}: exact={ex[i]:.6f} | lang={d[i,2]:.6f}±{d[i,3]:.6f} (z={(d[i,2]-ex[i])/d[i,3]:+.2f})')

def check_1d_run(label, fn, N, M):
    d = np.loadtxt(os.path.join(DIR, fn))
    hdr = open(os.path.join(DIR, fn)).readline().strip()
    Klist = [k for k in range(-M, M + 1) if k != 0]
    Kset = set(Klist)
    w2 = lambda s: sum(1 for k in Klist if (s - k) in Kset)
    c1s = []; c2s = []; c2h = []; sim = []; ses = []
    for q, x, ss, se in d:
        q = int(q)
        if q <= M or q > 3 * M: continue
        c1 = w2(q) / (2.0 * N)
        cc = sum(1 for k1 in Klist for k2 in Klist if (q - k1 - k2) in Kset)
        cp = w2(q) ** 2
        ct = sum(w2(q - k1) for k1 in Klist if (q - k1) in Kset)
        cd = sum(1 for k1 in Klist for k2 in Klist if (q - k1) in Kset and (q - k2) in Kset and (k1 - k2) in Kset)
        c1s.append(c1)
        c2s.append((-cc / 6.0 + cp / 4.0 + ct / 2.0 - cd / 2.0) / N**2)
        c2h.append((-cc / 4.0 + cp / 8.0 + ct / 2.0 - cd / 8.0) / N**2)
        sim.append(ss); ses.append(se)
    c1s = np.array(c1s); c2s = np.array(c2s); c2h = np.array(c2h)
    sim = np.array(sim); ses = np.array(ses)
    # Fit amplitude A in S(q) = 1 + A * c1(q) on first shell (c1 > 0) for direct test of b_1 = 1/2 (A=1) vs [1503] (A=2)!
    m1 = c1s > 0
    w = 1.0 / (ses[m1] ** 2)
    A_hat = np.sum(w * c1s[m1] * (sim[m1] - 1.0)) / np.sum(w * c1s[m1] ** 2)
    A_se = 1.0 / np.sqrt(np.sum(w * c1s[m1] ** 2))
    nd = len(sim)
    chi2_shu1 = np.sum(((sim - (1.0 + c1s)) / ses) ** 2) / nd
    chi2_shu2 = np.sum(((sim - (1.0 + c1s + c2s)) / ses) ** 2) / nd
    chi2_1503 = np.sum(((sim - (1.0 + 2.0 * c1s)) / ses) ** 2) / nd
    # Also read max_rel_Sin from header
    mr = hdr.split('max_rel_Sin=')[1].split()[0]
    print(f'  {label:20s}: b1/0.5={A_hat:.3f}±{A_se:.3f} (true=1.000, [1503]=2.000) | chi2/dof: SHU1={chi2_shu1:.2f}, SHU2={chi2_shu2:.2f}, [1503]={chi2_1503:.2f} | S(M+1)={sim[0]:.4f}±{ses[0]:.4f} | max_rel_Sin={mr}')

def check_nd_run(label, fn, d, N, k2c):
    raw = np.loadtxt(os.path.join(DIR, fn))
    kmax = int(np.floor(np.sqrt(k2c) + 1e-9))
    if d == 2:
        Klist = [(x, y) for x in range(-kmax, kmax+1) for y in range(-kmax, kmax+1) if 0 < x*x+y*y <= k2c]
    else:
        Klist = [(x, y, z) for x in range(-kmax, kmax+1) for y in range(-kmax, kmax+1) for z in range(-kmax, kmax+1) if 0 < x*x+y*y+z*z <= k2c]
    w2 = defaultdict(int)
    for k1 in Klist:
        for k2 in Klist:
            w2[tuple(k1[a] + k2[a] for a in range(d))] += 1
    c1s = []; sim = []; ses = []
    for row in raw:
        k2 = int(row[0])
        if k2 <= k2c: continue
        if d == 2: q = (int(row[1]), int(row[2])); s, se = row[3], row[4]
        else: q = (int(row[1]), int(row[2]), int(row[3])); s, se = row[4], row[5]
        c1s.append(w2[q] / (2.0 * N)); sim.append(s); ses.append(se)
    c1s = np.array(c1s); sim = np.array(sim); ses = np.array(ses)
    m1 = c1s > 0
    w = 1.0 / (ses[m1] ** 2)
    A_hat = np.sum(w * c1s[m1] * (sim[m1] - 1.0)) / np.sum(w * c1s[m1] ** 2)
    A_se = 1.0 / np.sqrt(np.sum(w * c1s[m1] ** 2))
    rat = 1.27877 if d == 2 else 1.06667
    nd = len(sim)
    chi2_shu1 = np.sum(((sim - (1.0 + c1s)) / ses) ** 2) / nd
    chi2_1503 = np.sum(((sim - (1.0 + rat * c1s)) / ses) ** 2) / nd
    print(f'  {label:20s}: b_d/b_true={A_hat:.3f}±{A_se:.3f} (true=1.000, [1503]={rat:.3f}) | chi2/dof(nd={nd}): SHU1={chi2_shu1:.2f}, [1503]={chi2_1503:.2f}')

if __name__ == '__main__':
    check_1d_nonpert()
    print('\n=== 1D particle-space Langevin convergence & potential independence (chi ~ 0.10) ===')
    check_1d_run('N=40 M=4 e=4e-3 p1', 'lang_1d_N40_M4_e4e-3.dat', 40, 4)
    check_1d_run('N=40 M=4 e=1e-3 p1', 'lang_1d_N40_M4_pot1.dat', 40, 4)
    check_1d_run('N=40 M=4 e=1e-3 dt/2', 'lang_1d_N40_M4_dt2.dat', 40, 4)
    check_1d_run('N=40 M=4 e=1e-3 p0', 'lang_1d_N40_M4_pot0.dat', 40, 4)
    check_1d_run('N=40 M=4 e=1e-3 p2', 'lang_1d_N40_M4_pot2.dat', 40, 4)
    check_1d_run('N=40 M=4 e=2.5e-4', 'lang_1d_N40_M4_e2.5e-4.dat', 40, 4)
    check_1d_run('N=20 M=2 e=5e-4 p1', 'lang_1d_N20_M2.dat', 20, 2)
    check_1d_run('N=80 M=8 e=1e-3 p1', 'lang_1d_N80_M8.dat', 80, 8)
    print('\n=== 2D and 3D particle-space Langevin checks (chi ~ 0.10) ===')
    check_nd_run('d=2 N=20 M=4', 'lang_2d_N20_M4.dat', 2, 20, 2)
    check_nd_run('d=2 N=90 M=18', 'lang_2d_N90_M18.dat', 2, 90, 10)
    check_nd_run('d=3 N=45 M=13', 'lang_3d_N45_M13.dat', 3, 45, 3)
