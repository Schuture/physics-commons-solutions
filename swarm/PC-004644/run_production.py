#!/usr/bin/env python3
"""Unified production & convergence runner for PC-004644.
Usage: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_production.py --worker {1,2,3,4,5,6}
Skips any state point already completed on disk (non-empty output file)."""
import subprocess, os, sys, time, json, glob, argparse

ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
TMP_ROOT = os.environ.get('TMPDIR', '.tmp')
BIN = os.environ.get('PC004644_BIN',
                     f'{TMP_ROOT}/PC-004644/glass_engine_v2' if os.path.exists(f'{TMP_ROOT}/PC-004644/glass_engine_v2')
                     else f'{TMP_ROOT}/PC-004644/glass_engine')
OUT = os.environ.get('PC004644_PROD_DIR', f'{TMP_ROOT}/PC-004644/prod')
os.makedirs(OUT, exist_ok=True)
LOG = []

def done_csv(path, min_lines=5):
    return os.path.exists(path) and sum(1 for _ in open(path)) >= min_lines

def run(cmd, tag):
    t0 = time.time()
    r = subprocess.run(cmd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    line = f"[{dt:6.1f}s] {tag}: {r.stdout.strip()}"
    if r.returncode != 0:
        line += f" ERR={r.stderr.strip()}"
    print(line, flush=True)
    LOG.append({"tag": tag, "dt": dt, "rc": r.returncode, "out": r.stdout.strip(), "err": r.stderr.strip()})
    return r.stdout.strip()

def run_umbrellas(m, Nsz, rho, spref, T, dt, Kumb, max_n=4, seed_base=9000):
    metas = sorted(glob.glob(f"{spref}_sad_*_meta.txt"))
    scored = []
    for mp in metas:
        vals = open(mp).read().split()
        if vals:
            scored.append((float(vals[0]), mp.replace('_meta.txt', '')))
    scored.sort()
    if not scored:
        return
    if len(scored) <= max_n:
        picks = [x[1] for x in scored]
    else:
        picks = [scored[int(f * (len(scored) - 1))][1] for f in [0.1, 0.37, 0.65, 0.92][:max_n]]
    for pi, sbase in enumerate(picks):
        out_u = f"{sbase}_umb.csv"
        if done_csv(out_u, 10):
            continue
        run([BIN, 'umbrella', m, str(Nsz), f'{rho}', sbase, f'{T}', f'{dt}', f'{Kumb}', '1500', '4500', out_u, str(seed_base + pi)], f"UMB {os.path.basename(sbase)}")

def worker1():
    # Pillar 1: Mocanu IPL12 m=2 vs m=inf (rho=1.0, kappa=6, N=200 primary + N=350..2000 conv)
    ipl_temps = [
        (0.25,  1200,  30000),
        (0.18,  1600,  60000),
        (0.14,  2000, 120000),
        (0.115, 2500, 200000),
        (0.10,  3000, 100000),
    ]
    for m in ['ipl12_m2', 'ipl12_minf']:
        for idx, (T, eq_sw, prod_st) in enumerate(ipl_temps):
            tag = f"{m}_N200_T{T:.3f}"
            pref = f"{OUT}/{tag}"
            if not done_csv(f"{pref}_fs.csv", 15):
                run([BIN, 'equil_md', m, '200', '1.0', f'{T}', '0.005', str(eq_sw), str(prod_st), '24', '7.0', pref, str(1000 + idx*17 + (0 if m=='ipl12_m2' else 500))], f"EQ {tag}")
            if not done_csv(f"{pref}_vdos_modes.csv", 100):
                run([BIN, 'vdos_dipole', m, '200', '1.0', pref, '24', f"{pref}_vdos"], f"VDOS {tag}")
            sad_pref = f"{pref}_sads" if T == 0.115 else ""
            if not done_csv(f"{pref}_aseer.csv", 15) or (sad_pref and not glob.glob(f"{sad_pref}_sad_*_meta.txt")):
                cmd_as = [BIN, 'aseer', m, '200', '1.0', pref, '6', '55', '80.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"]
                if sad_pref: cmd_as.append(sad_pref)
                run(cmd_as, f"ASEER {tag}")

        # Fast-reheating tau(Tp -> T')
        for Tp, Tprimes in [
            (0.14,  [0.16, 0.19, 0.23, 0.28]),
            (0.115, [0.14, 0.17, 0.21, 0.26]),
            (0.10,  [0.14, 0.17, 0.21, 0.26]),
        ]:
            pref = f"{OUT}/{m}_N200_T{Tp:.3f}"
            for Tpr in Tprimes:
                msteps = 70000 if Tpr <= 0.15 else (35000 if Tpr <= 0.19 else 18000)
                run([BIN, 'reheat', m, '200', '1.0', pref, '8', f'{Tpr}', '0.005', str(msteps), '7.0', str(777 + int(Tpr*1000))], f"REH {m} {Tp}->{Tpr}")

        # Finite-T umbrella on IPL12 m2 & minf at T=0.115
        run_umbrellas(m, 200, 1.0, f"{OUT}/{m}_N200_T0.115_sads", 0.115, 0.005, 60.0, max_n=4, seed_base=9100 if m=='ipl12_m2' else 9200)

    # System-size convergence for Pillar 1 at T=0.115: N = 350, 500, 1000, 2000 (one size beyond reliance!)
    for Nsz, nsn, do_as in [(350, 10, True), (500, 6, True), (1000, 3, False), (2000, 2, False)]:
        for m in ['ipl12_m2', 'ipl12_minf']:
            tag = f"{m}_N{Nsz}_T0.115"
            pref = f"{OUT}/{tag}"
            eq_sw = 1800 if Nsz <= 500 else 800
            prod_st = 40000 if Nsz <= 500 else 6000
            if not done_csv(f"{pref}_fs.csv", 10):
                run([BIN, 'equil_md', m, str(Nsz), '1.0', '0.115', '0.005', str(eq_sw), str(prod_st), str(nsn), '7.0', pref, str(2000 + Nsz)], f"CONV_EQ {tag}")
            if not done_csv(f"{pref}_vdos_modes.csv", 50):
                run([BIN, 'vdos_dipole', m, str(Nsz), '1.0', pref, str(nsn), f"{pref}_vdos"], f"CONV_VDOS {tag}")
            if do_as and not done_csv(f"{pref}_aseer.csv", 8):
                run([BIN, 'aseer', m, str(Nsz), '1.0', pref, '2', '45', '80.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"CONV_ASEER {tag}")

def worker2():
    # Pillar 2a: KA(12,6) full T scan + reheat + umbrella + full convergence audit
    ka_temps = [
        (0.95, 20000,  40000),
        (0.72, 30000,  60000),
        (0.58, 50000, 110000),
        (0.50, 80000, 200000),
        (0.46, 120000,280000),
    ]
    for idx, (T, eq_st, prod_st) in enumerate(ka_temps):
        tag = f"ka_12_6_N200_T{T:.3f}"
        pref = f"{OUT}/{tag}"
        if not done_csv(f"{pref}_fs.csv", 15):
            run([BIN, 'equil_md', 'ka_12_6', '200', '1.20', f'{T}', '0.005', str(eq_st), str(prod_st), '8', '7.25', pref, str(4000 + idx*23)], f"EQ {tag}")
        if idx in (0, 2, 4) and not done_csv(f"{pref}_vdos_modes.csv", 100):
            run([BIN, 'vdos_dipole', 'ka_12_6', '200', '1.20', pref, '8', f"{pref}_vdos"], f"VDOS {tag}")
        sad_pref = f"{pref}_sads" if idx == 3 else ""
        if not done_csv(f"{pref}_aseer.csv", 15) or (sad_pref and not glob.glob(f"{sad_pref}_sad_*_meta.txt")):
            cmd_as = [BIN, 'aseer', 'ka_12_6', '200', '1.20', pref, '6', '55', '100.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"]
            if sad_pref: cmd_as.append(sad_pref)
            run(cmd_as, f"ASEER {tag}")

    for idx in [2, 3, 4]:
        Tp = ka_temps[idx][0]
        pref = f"{OUT}/ka_12_6_N200_T{Tp:.3f}"
        for mult in [1.15, 1.35, 1.60, 1.90]:
            Tpr = Tp * mult
            msteps = 50000 if mult < 1.3 else 25000
            run([BIN, 'reheat', 'ka_12_6', '200', '1.20', pref, '6', f'{Tpr}', '0.005', str(msteps), '7.25', str(6000 + idx*10 + int(mult*100))], f"REH ka_12_6 {Tp}->{Tpr:.3f}")

    run_umbrellas('ka_12_6', 200, 1.20, f"{OUT}/ka_12_6_N200_T0.500_sads", 0.50, 0.005, 120.0, max_n=4, seed_base=9300)

    # Convergence audit: N = 350, 500, 1000, 2000 + dt + NVE + ASEER params
    for Nsz, eq_st, pr_st, do_as in [(350, 35000, 70000, True), (500, 35000, 70000, True), (1000, 20000, 35000, False), (2000, 12000, 16000, False)]:
        tag = f"ka_12_6_N{Nsz}_T0.580"
        pref = f"{OUT}/{tag}"
        if not done_csv(f"{pref}_fs.csv", 10):
            run([BIN, 'equil_md', 'ka_12_6', str(Nsz), '1.20', '0.58', '0.005', str(eq_st), str(pr_st), '4', '7.25', pref, str(7000 + Nsz)], f"CONV_EQ {tag}")
        if do_as and not done_csv(f"{pref}_aseer.csv", 6):
            run([BIN, 'aseer', 'ka_12_6', str(Nsz), '1.20', pref, '2', '40', '100.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"CONV_ASEER {tag}")

    run([BIN, 'equil_md', 'ka_12_6', '200', '1.20', '0.58', '0.0025', '70000', '200000', '2', '7.25', f"{OUT}/conv_ka_dt0025", '7501', '0'], "CONV_DT_0025")
    run([BIN, 'equil_md', 'ka_12_6', '200', '1.20', '0.58', '0.005',  '50000', '110000', '2', '7.25', f"{OUT}/conv_ka_nve",    '7502', '1'], "CONV_NVE")

    ka_ref = f"{OUT}/ka_12_6_N200_T0.580"
    for cname, kspr, dr, nimg, ftol in [
        ('k50',   50.0,  0.08,  9, '1e-9'),
        ('k200',  200.0, 0.08,  9, '1e-9'),
        ('dr004', 100.0, 0.04,  9, '1e-9'),
        ('img15', 100.0, 0.08, 15, '1e-9'),
        ('tol11', 100.0, 0.08,  9, '1e-11'),
    ]:
        outc = f"{OUT}/conv_aseer_{cname}.csv"
        if not done_csv(outc, 6):
            run([BIN, 'aseer', 'ka_12_6', '200', '1.20', ka_ref, '2', '45', f'{kspr}', f'{dr}', str(nimg), ftol, outc], f"CONV_AS_{cname}")

def worker3():
    # Pillar 2b: WAHN(12,6) + KA(8,5) full T scan + reheat + umbrella
    specs = [
        ('wahn_12_6', 0.75, 6.30, 0.005, 100.0, 120.0, [
            (1.10, 20000,  40000),
            (0.85, 30000,  60000),
            (0.70, 50000, 110000),
            (0.62, 80000, 200000),
            (0.58, 120000,280000),
        ]),
        ('ka_8_5', 1.20, 7.25, 0.005, 80.0, 80.0, [
            (0.60, 20000,  40000),
            (0.42, 30000,  60000),
            (0.32, 50000, 110000),
            (0.26, 80000, 200000),
            (0.22, 120000,280000),
        ]),
    ]
    for m, rho, qstar, dt, kspr, Kumb, tlist in specs:
        for idx, (T, eq_st, prod_st) in enumerate(tlist):
            tag = f"{m}_N200_T{T:.3f}"
            pref = f"{OUT}/{tag}"
            if not done_csv(f"{pref}_fs.csv", 15):
                run([BIN, 'equil_md', m, '200', f'{rho}', f'{T}', f'{dt}', str(eq_st), str(prod_st), '8', f'{qstar}', pref, str(5000 + idx*29 + (0 if m=='wahn_12_6' else 200))], f"EQ {tag}")
            if idx in (0, 2, 4) and not done_csv(f"{pref}_vdos_modes.csv", 100):
                run([BIN, 'vdos_dipole', m, '200', f'{rho}', pref, '8', f"{pref}_vdos"], f"VDOS {tag}")
            sad_pref = f"{pref}_sads" if idx == 3 else ""
            if not done_csv(f"{pref}_aseer.csv", 15) or (sad_pref and not glob.glob(f"{sad_pref}_sad_*_meta.txt")):
                cmd_as = [BIN, 'aseer', m, '200', f'{rho}', pref, '5', '40', f'{kspr}', '0.08', '9', '1e-9', f"{pref}_aseer.csv"]
                if sad_pref: cmd_as.append(sad_pref)
                run(cmd_as, f"ASEER {tag}")

        for idx in [2, 3, 4]:
            Tp = tlist[idx][0]
            pref = f"{OUT}/{m}_N200_T{Tp:.3f}"
            for mult in [1.15, 1.35, 1.60, 1.90]:
                Tpr = Tp * mult
                msteps = 50000 if mult < 1.3 else 25000
                run([BIN, 'reheat', m, '200', f'{rho}', pref, '6', f'{Tpr}', f'{dt}', str(msteps), f'{qstar}', str(6500 + idx*10 + int(mult*100))], f"REH {m} {Tp}->{Tpr:.3f}")

        run_umbrellas(m, 200, rho, f"{OUT}/{m}_N200_T{tlist[3][0]:.3f}_sads", tlist[3][0], dt, Kumb, max_n=4, seed_base=9400 if m=='wahn_12_6' else 9500)

def worker4():
    # Pillar 3: poly_ss3 near-jamming (rho=1.48) vs dense (rho=2.20) + reheat + umbrella + size conv
    ss3_specs = [
        ('ss3_nearJ', 1.48, 0.01, [
            (0.0014, 1500,  25000),
            (0.0009, 1800,  50000),
            (0.0006, 2200, 100000),
            (0.00042,2600, 160000),
        ], 2.0, 0.5),
        ('ss3_dense', 2.20, 0.01, [
            (0.014,  1500,  25000),
            (0.009,  1800,  50000),
            (0.006,  2200, 100000),
            (0.0042, 2600, 160000),
        ], 15.0, 5.0),
    ]
    for label, rho, dt, tlist, kspr, Kumb in ss3_specs:
        for idx, (T, eq_sw, prod_st) in enumerate(tlist):
            tag = f"{label}_N200_T{T:.5f}"
            pref = f"{OUT}/{tag}"
            if not done_csv(f"{pref}_fs.csv", 15):
                run([BIN, 'equil_md', 'poly_ss3', '200', f'{rho}', f'{T}', f'{dt}', str(eq_sw), str(prod_st), '12', '7.2', pref, str(3000 + idx*31 + (0 if label=='ss3_nearJ' else 500))], f"EQ {tag}")
            if idx in (0, 2) and not done_csv(f"{pref}_vdos_modes.csv", 100):
                run([BIN, 'vdos_dipole', 'poly_ss3', '200', f'{rho}', pref, '12', f"{pref}_vdos"], f"VDOS {tag}")
            sad_pref = f"{pref}_sads" if idx == 2 else ""
            if not done_csv(f"{pref}_aseer.csv", 10) or (sad_pref and not glob.glob(f"{sad_pref}_sad_*_meta.txt")):
                cmd_as = [BIN, 'aseer', 'poly_ss3', '200', f'{rho}', pref, '6', '55', f'{kspr}', '0.08', '9', '1e-9', f"{pref}_aseer.csv"]
                if sad_pref: cmd_as.append(sad_pref)
                run(cmd_as, f"ASEER {tag}")

        for idx in [1, 2, 3]:
            Tp = tlist[idx][0]
            pref = f"{OUT}/{label}_N200_T{Tp:.5f}"
            for mult in [1.2, 1.5, 1.9, 2.4]:
                Tpr = Tp * mult
                run([BIN, 'reheat', 'poly_ss3', '200', f'{rho}', pref, '8', f'{Tpr}', f'{dt}', '35000', '7.2', str(888 + idx*10 + int(mult*10))], f"REH {label} {Tp}->{Tpr:.5f}")

        run_umbrellas('poly_ss3', 200, rho, f"{OUT}/{label}_N200_T{tlist[2][0]:.5f}_sads", tlist[2][0], dt, Kumb, max_n=5, seed_base=9600 if label=='ss3_nearJ' else 9700)

    # Size convergence on poly_ss3 nearJ (N=350, 500)
    for Nsz in [350, 500]:
        tag = f"ss3_nearJ_N{Nsz}_T0.00060"
        pref = f"{OUT}/{tag}"
        if not done_csv(f"{pref}_fs.csv", 10):
            run([BIN, 'equil_md', 'poly_ss3', str(Nsz), '1.48', '0.0006', '0.01', '1800', '50000', '4', '7.2', pref, str(3800 + Nsz)], f"CONV_EQ {tag}")
        if not done_csv(f"{pref}_aseer.csv", 6):
            run([BIN, 'aseer', 'poly_ss3', str(Nsz), '1.48', pref, '2', '40', '2.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"CONV_ASEER {tag}")

def worker5():
    # Pillar 3 extension: ss3_midJ (rho=1.68, weakly jammed, few/no rattlers) + ss3_dense colder T (0.0024, 0.0016)
    mid_specs = [
        ('ss3_midJ', 1.68, 0.01, [
            (0.0032, 1600,  25000),
            (0.0020, 2000,  60000),
            (0.0013, 2400, 110000),
            (0.00085,2800, 180000),
        ], 5.0, 1.5),
        ('ss3_dense', 2.20, 0.01, [
            (0.0026, 2600, 140000),
            (0.0017, 3000, 220000),
        ], 15.0, 5.0),
    ]
    for label, rho, dt, tlist, kspr, Kumb in mid_specs:
        for idx, (T, eq_sw, prod_st) in enumerate(tlist):
            tag = f"{label}_N200_T{T:.5f}"
            pref = f"{OUT}/{tag}"
            if not done_csv(f"{pref}_fs.csv", 15):
                run([BIN, 'equil_md', 'poly_ss3', '200', f'{rho}', f'{T}', f'{dt}', str(eq_sw), str(prod_st), '12', '7.2', pref, str(3500 + idx*37)], f"EQ {tag}")
            if idx == 1 and not done_csv(f"{pref}_vdos_modes.csv", 100):
                run([BIN, 'vdos_dipole', 'poly_ss3', '200', f'{rho}', pref, '12', f"{pref}_vdos"], f"VDOS {tag}")
            sad_pref = f"{pref}_sads" if (label == 'ss3_midJ' and idx == 2) or (label == 'ss3_dense' and idx == 0) else ""
            if not done_csv(f"{pref}_aseer.csv", 10) or (sad_pref and not glob.glob(f"{sad_pref}_sad_*_meta.txt")):
                cmd_as = [BIN, 'aseer', 'poly_ss3', '200', f'{rho}', pref, '5', '45', f'{kspr}', '0.08', '9', '1e-9', f"{pref}_aseer.csv"]
                if sad_pref: cmd_as.append(sad_pref)
                run(cmd_as, f"ASEER {tag}")
        for idx in range(len(tlist)):
            if label == 'ss3_midJ' and idx == 0: continue
            Tp = tlist[idx][0]
            pref = f"{OUT}/{label}_N200_T{Tp:.5f}"
            for mult in [1.25, 1.60, 2.05, 2.60]:
                Tpr = Tp * mult
                run([BIN, 'reheat', 'poly_ss3', '200', f'{rho}', pref, '8', f'{Tpr}', f'{dt}', '35000', '7.2', str(988 + idx*10 + int(mult*10))], f"REH {label} {Tp}->{Tpr:.5f}")
        s_T = tlist[2][0] if label == 'ss3_midJ' else tlist[0][0]
        run_umbrellas('poly_ss3', 200, rho, f"{OUT}/{label}_N200_T{s_T:.5f}_sads", s_T, dt, Kumb, max_n=4, seed_base=9800 if label=='ss3_midJ' else 9900)

def worker6():
    # Revision extensions:
    # (A) Colder supercooled poly_ss3 states across rho=2.20, 1.68, 1.48 (equil_md + 4-pt reheat + ASEER)
    ss3_ext = [
        ('ss3_dense', 2.20, 0.00100, 3000, 120000, [0.00125, 0.00160, 0.00205, 0.00260], 15.0, True),
        ('ss3_dense', 2.20, 0.00070, 3500, 160000, [0.00120, 0.00155, 0.00200, 0.00260], 15.0, True),
        ('ss3_midJ',  1.68, 0.00045, 3000, 140000, [0.00056, 0.00072, 0.00092, 0.00117],  5.0, True),
        ('ss3_midJ',  1.68, 0.00025, 3500, 160000, [0.00045, 0.00058, 0.00075, 0.00098],  5.0, True),
        ('ss3_nearJ', 1.48, 0.00022, 3000, 140000, [0.000275, 0.00035, 0.00045, 0.00057], 2.0, False),
        ('ss3_nearJ', 1.48, 0.00012, 3500, 160000, [0.00021, 0.00027, 0.00035, 0.00046],  2.0, False),
        ('ss3_nearJ', 1.48, 0.00007, 4000,  40000, [0.00038, 0.00048, 0.00060, 0.00076],  2.0, False),
    ]
    for lbl, rho, Tp, sw, steps, Tps, kspr, do_as in ss3_ext:
        pref = f"{OUT}/{lbl}_N200_T{Tp:.5f}"
        if not done_csv(f"{pref}_fs.csv", 15):
            run([BIN, 'equil_md', 'poly_ss3', '200', str(rho), str(Tp), '0.01', str(sw), str(steps), '12', '7.2', pref, '4242'], f"EQ_EXT {lbl} T={Tp}")
        for Tpr in Tps:
            run([BIN, 'reheat', 'poly_ss3', '200', str(rho), pref, '8', str(Tpr), '0.01', '50000', '7.2', str(5000 + int(Tpr * 1e6))], f"REH_EXT {lbl} {Tp}->{Tpr}")
        if do_as and not done_csv(f"{pref}_aseer.csv", 8):
            run([BIN, 'aseer', 'poly_ss3', '200', str(rho), pref, '6', '55', str(kspr), '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"ASEER_EXT {lbl} T={Tp}")

    # (B) Binary LJ/Mie 4-point fast-reheating curves for wahn_12_6 and ka_8_5
    for mod, rho, qstar, Tp, eqw, prst, Tlist, seed in [
        ('wahn_12_6', 0.75, 6.30, 0.85, 20000, 30000, [(0.98, 2500), (1.14, 1500), (1.34, 1200), (1.58, 1000)], 5201),
        ('wahn_12_6', 0.75, 6.30, 0.58, 80000, 80000, [(0.72, 8000), (0.84, 4500), (0.98, 2500), (1.16, 1800)], 5202),
        ('ka_8_5',    1.20, 7.25, 0.38, 20000, 30000, [(0.44, 3000), (0.51, 2000), (0.60, 1400), (0.71, 1000)], 6201),
        ('ka_8_5',    1.20, 7.25, 0.23, 80000, 80000, [(0.30, 12000),(0.35, 6000), (0.42, 3500), (0.50, 2000)], 6202),
    ]:
        pref = f"{OUT}/ext_{mod}_N200_T{Tp:.3f}"
        if not os.path.exists(f"{pref}_snap_5.bin"):
            run([BIN, 'equil_md', mod, '200', str(rho), str(Tp), '0.005', str(eqw), str(prst), '6', str(qstar), pref, str(seed)], f"EQ_EXT {mod} T={Tp}")
        for Tpr, mst in Tlist:
            run([BIN, 'reheat', mod, '200', str(rho), pref, '6', str(Tpr), '0.005', str(mst), str(qstar), str(seed + 50 + int(Tpr * 1000))], f"REH_EXT {mod} {Tp}->{Tpr}")

    # (C) Expanded equal-protocol IPL12 ASEER catalogs (10 snaps x 100 Voronoi pairs) + pull-depth saturation (2 snaps x 280 pairs)
    deep_specs = [
        ('ipl12_m2',   0.140, 2000, 1101),
        ('ipl12_m2',   0.115, 2500, 1102),
        ('ipl12_m2',   0.100, 3000, 1103),
        ('ipl12_minf', 0.140, 2000, 1201),
        ('ipl12_minf', 0.115, 2500, 1202),
        ('ipl12_minf', 0.100, 3000, 1203),
    ]
    for m, Tp, sw, seed in deep_specs:
        pref = f"{OUT}/deep_{m}_N200_T{Tp:.3f}"
        if not os.path.exists(f"{pref}_snap_9.bin"):
            run([BIN, 'equil_md', m, '200', '1.0', f'{Tp}', '0.005', str(sw), '200', '10', '7.0', pref, str(seed)], f"EQ_DEEP {m} T={Tp}")
        if not done_csv(f"{pref}_aseer.csv", 20):
            run([BIN, 'aseer', m, '200', '1.0', pref, '10', '100', '80.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"ASEER_DEEP {m} T={Tp}")
    for m, Tp, sw, seed in [('ipl12_m2', 0.140, 2000, 2101), ('ipl12_m2', 0.100, 3000, 2102),
                            ('ipl12_minf', 0.140, 2000, 2201), ('ipl12_minf', 0.100, 3000, 2202)]:
        pref = f"{OUT}/pullsat_{m}_N200_T{Tp:.3f}"
        if not os.path.exists(f"{pref}_snap_1.bin"):
            run([BIN, 'equil_md', m, '200', '1.0', f'{Tp}', '0.005', str(sw), '200', '2', '7.0', pref, str(seed)], f"EQ_PULLSAT {m} T={Tp}")
        if not done_csv(f"{pref}_pullsat.csv", 10):
            run([BIN, 'aseer', m, '200', '1.0', pref, '2', '280', '80.0', '0.08', '9', '1e-9', f"{pref}_pullsat.csv"], f"PULLSAT {m} T={Tp}")

    # (D) Independent deeper-sampling error-separation catalogs for ss3_dense (20x100 via two 10-snap chains), wahn_12_6 (8x60), & ka_12_6 (8x50)
    for tag, Tp, sw, seed in [
        ('deep_ss3_dense_N200_T0.00100',  0.0010, 3000, 7101),
        ('deep_ss3_dense_N200_T0.00070',  0.0007, 3500, 7102),
        ('deep2_ss3_dense_N200_T0.00100', 0.0010, 6000, 7103),
        ('deep2_ss3_dense_N200_T0.00070', 0.0007, 6000, 7104),
    ]:
        pref = f"{OUT}/{tag}"
        if not os.path.exists(f"{pref}_snap_9.bin"):
            run([BIN, 'equil_md', 'poly_ss3', '200', '2.20', f'{Tp}', '0.01', str(sw), '200', '10', '7.2', pref, str(seed)], f"EQ_{tag}")
        if not done_csv(f"{pref}_aseer.csv", 15):
            run([BIN, 'aseer', 'poly_ss3', '200', '2.20', pref, '10', '100', '15.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"ASEER_{tag}")

    for Tp, eq_st, pr_st, seed in [(0.85, 30000, 40000, 8201), (0.58, 120000, 160000, 8202)]:
        pref = f"{OUT}/deep_wahn_12_6_N200_T{Tp:.3f}"
        if not os.path.exists(f"{pref}_snap_7.bin"):
            run([BIN, 'equil_md', 'wahn_12_6', '200', '0.75', f'{Tp}', '0.005', str(eq_st), str(pr_st), '8', '6.30', pref, str(seed)], f"EQ_DEEP_WAHN T={Tp}")
        if not done_csv(f"{pref}_aseer.csv", 15):
            run([BIN, 'aseer', 'wahn_12_6', '200', '0.75', pref, '8', '60', '100.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"ASEER_DEEP_WAHN T={Tp}")

    for Tp, eq_st, pr_st, seed in [(0.58, 50000, 100000, 8301), (0.50, 80000, 160000, 8302)]:
        pref = f"{OUT}/deep_ka_12_6_N200_T{Tp:.3f}"
        if not os.path.exists(f"{pref}_snap_7.bin"):
            run([BIN, 'equil_md', 'ka_12_6', '200', '1.20', f'{Tp}', '0.005', str(eq_st), str(pr_st), '8', '7.25', pref, str(seed)], f"EQ_DEEP_KA T={Tp}")
        if not done_csv(f"{pref}_aseer.csv", 15):
            run([BIN, 'aseer', 'ka_12_6', '200', '1.20', pref, '8', '50', '100.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"ASEER_DEEP_KA T={Tp}")

    for Tp, eq_st, pr_st, seed in [(0.38, 30000, 60000, 8401), (0.23, 80000, 120000, 8402)]:
        pref = f"{OUT}/deep_ka_8_5_N200_T{Tp:.3f}"
        if not os.path.exists(f"{pref}_snap_5.bin"):
            run([BIN, 'equil_md', 'ka_8_5', '200', '1.20', f'{Tp}', '0.005', str(eq_st), str(pr_st), '6', '7.25', pref, str(seed)], f"EQ_DEEP_KA85 T={Tp}")
        if not done_csv(f"{pref}_aseer.csv", 15):
            run([BIN, 'aseer', 'ka_8_5', '200', '1.20', pref, '6', '45', '80.0', '0.08', '9', '1e-9', f"{pref}_aseer.csv"], f"ASEER_DEEP_KA85 T={Tp}")

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--worker', type=int, required=True, choices=[1,2,3,4,5,6])
    args = ap.parse_args()
    [worker1, worker2, worker3, worker4, worker5, worker6][args.worker - 1]()
    open(f"{OUT}/worker{args.worker}_log.json", "w").write(json.dumps(LOG, indent=2))
    print(f"WORKER {args.worker} ALL DONE!", flush=True)
