"""2D phase diagrams for PC-016178 (run one slice per process for fast parallelism).
Usage: python3 run_phase_diagrams.py <slice_name>
Slices: aah2_fz | rm_fz | aah2_Jom | aah_dzom | aah2_Jz
"""
import json
import os
import sys
import time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim_lib as sl

DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)


def classify(mtype, q, N, M, d2, z0, dz, J0, dJ, f, om, center, ncyc=4, dt=0.004, pre_T=25.0):
    ev0 = sl.lowest_band_edge(mtype, N, q, 0.0, z0, dz, J0, dJ)
    A0 = sl.make_seed(N, M, d2, f, max(ev0, 2.0), mode="dimer", center=center)
    fv = np.full(N, f, dtype=np.complex128)
    bu, _, Ar, _ = sl.run_lle(A0, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, f_vec=fv, theta_start=0.0, theta_rate=0.0, dt=dt, T=pre_T, sample_every=500)
    if bu:
        return dict(code=4, dx=np.nan, Emin=0.0, Emax=0.0, bg=0.0, PRmax=0.0)
    T_cyc = 2.0 * np.pi / om
    se = max(1, int(round(min(0.6, T_cyc / 60.0) / dt)))
    bu, h, _, _ = sl.run_lle(Ar, mtype, q, 1, 1.0, d2, z0, dz, J0, dJ, f_vec=fv, theta_start=0.0, theta_rate=om, dt=dt, T=ncyc * T_cyc, sample_every=se)
    if bu:
        return dict(code=4, dx=np.nan, Emin=0.0, Emax=0.0, bg=0.0, PRmax=0.0)
    x0 = float(h[0, 2])
    cum = [float((h[int(np.argmin(np.abs(h[:, 1] - c * T_cyc))), 2] - x0) / q) for c in range(1, ncyc + 1)]
    per = np.diff([0.0] + cum)
    mean_dx = float(np.mean(per[1:]))
    Emin, Emax = float(h[:, 3].min()), float(h[:, 3].max())
    bg = float(h[:, 5].max())
    PRmax = float(h[:, 6].max())
    # Classification codes:
    #   0 = decayed to CW (Emin < 0.25 and bg < 1.5)
    #   1 = quantized pumped DKS (|mean_dx + 1| < 0.05, all per[1:] within 0.08 of -1, Emin >= 0.4, bg < 1.2, PRmax < 5.0)
    #   2 = trapped DKS (|mean_dx| < 0.05, Emin >= 0.4, bg < 1.2, PRmax < 5.0)
    #   3 = fractional / irregular localized drift (localized DKS, neither 0 nor -1)
    #   4 = delocalized MI / Turing / upper-branch chaos (bg >= 1.2 or PRmax >= 5.0 or Emax > 25)
    if bg >= 1.2 or Emax > 25.0:
        code = 4
    elif Emin < 0.25:
        code = 0
    elif PRmax >= 5.0:
        code = 4
    elif abs(mean_dx + 1.0) < 0.05 and np.all(np.abs(per[1:] + 1.0) < 0.08):
        code = 1
    elif abs(mean_dx) < 0.05 and np.all(np.abs(per[1:]) < 0.08):
        code = 2
    else:
        code = 3
    return dict(code=code, dx=mean_dx, Emin=Emin, Emax=Emax, bg=bg, PRmax=PRmax)


def run_slice(name):
    t0 = time.time()
    if name == "aah2_fz":
        fs = np.linspace(1.3, 2.5, 13)
        z0s = np.linspace(4.2, 6.0, 13)
        grid_code = np.zeros((len(fs), len(z0s)), dtype=int)
        grid_dx = np.zeros((len(fs), len(z0s)))
        grid_Emin = np.zeros((len(fs), len(z0s)))
        for i, f in enumerate(fs):
            for j, z0 in enumerate(z0s):
                r = classify(1, 3, 12, 128, 0.05, float(z0), 2.0, 0.5, 0.0, float(f), 0.04, 4, ncyc=3, dt=0.008)
                grid_code[i, j] = r["code"]; grid_dx[i, j] = r["dx"]; grid_Emin[i, j] = r["Emin"]
            print(f"[{name}] f={f:.2f}: {grid_code[i].tolist()}", flush=True)
        np.savez(os.path.join(DATA, f"pd_{name}.npz"), fs=fs, z0s=z0s, code=grid_code, dx=grid_dx, Emin=grid_Emin)

    elif name == "rm_fz":
        fs = np.linspace(1.4, 2.4, 11)
        z0s = np.linspace(3.8, 5.8, 11)
        grid_code = np.zeros((len(fs), len(z0s)), dtype=int)
        grid_dx = np.zeros((len(fs), len(z0s)))
        grid_Emin = np.zeros((len(fs), len(z0s)))
        for i, f in enumerate(fs):
            for j, z0 in enumerate(z0s):
                r = classify(0, 2, 12, 128, 0.05, float(z0), 1.0, 0.7, 0.56, float(f), 0.10, 5, ncyc=3, dt=0.006)
                grid_code[i, j] = r["code"]; grid_dx[i, j] = r["dx"]; grid_Emin[i, j] = r["Emin"]
            print(f"[{name}] f={f:.2f}: {grid_code[i].tolist()}", flush=True)
        np.savez(os.path.join(DATA, f"pd_{name}.npz"), fs=fs, z0s=z0s, code=grid_code, dx=grid_dx, Emin=grid_Emin)

    elif name == "aah2_Jom":
        J0s = np.array([0.2, 0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8])
        oms = np.array([0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.24])
        grid_code = np.zeros((len(J0s), len(oms)), dtype=int)
        grid_dx = np.zeros((len(J0s), len(oms)))
        for i, J0 in enumerate(J0s):
            for j, om in enumerate(oms):
                ncyc = 2 if om <= 0.006 else 3
                dt = 0.008 if om <= 0.12 else 0.005
                r = classify(1, 3, 12, 128, 0.05, 4.9, 2.0, float(J0), 0.0, 1.7, float(om), 4, ncyc=ncyc, dt=dt)
                grid_code[i, j] = r["code"]; grid_dx[i, j] = r["dx"]
            print(f"[{name}] J0={J0:.2f}: {grid_code[i].tolist()}", flush=True)
        np.savez(os.path.join(DATA, f"pd_{name}.npz"), J0s=J0s, oms=oms, code=grid_code, dx=grid_dx)

    elif name == "aah_dzom":
        dzs = np.array([1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
        oms = np.array([0.005, 0.01, 0.015, 0.02, 0.04, 0.08, 0.12, 0.16, 0.22, 0.30])
        grid_code = np.zeros((len(dzs), len(oms)), dtype=int)
        grid_dx = np.zeros((len(dzs), len(oms)))
        for i, dz in enumerate(dzs):
            z0 = 3.1 + float(dz)
            for j, om in enumerate(oms):
                ncyc = 2 if om <= 0.006 else 3
                dt = 0.008 if om <= 0.12 else 0.005
                r = classify(1, 3, 12, 128, 0.05, z0, float(dz), 0.5, 0.0, 1.9, float(om), 4, ncyc=ncyc, dt=dt)
                grid_code[i, j] = r["code"]; grid_dx[i, j] = r["dx"]
            print(f"[{name}] dz={dz:.1f}: {grid_code[i].tolist()}", flush=True)
        np.savez(os.path.join(DATA, f"pd_{name}.npz"), dzs=dzs, oms=oms, code=grid_code, dx=grid_dx)

    elif name == "aah2_Jz":
        J0s = np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2])
        zes = np.linspace(2.6, 4.4, 10)
        grid_code = np.zeros((len(J0s), len(zes)), dtype=int)
        grid_dx = np.zeros((len(J0s), len(zes)))
        for i, J0 in enumerate(J0s):
            e0 = sl.lowest_band_edge(1, 12, 3, 0.0, 0.0, 2.0, float(J0), 0.0)
            for j, ze in enumerate(zes):
                z0 = float(ze) - e0
                r = classify(1, 3, 12, 128, 0.05, z0, 2.0, float(J0), 0.0, 1.7, 0.04, 4, ncyc=3, dt=0.008)
                grid_code[i, j] = r["code"]; grid_dx[i, j] = r["dx"]
            print(f"[{name}] J0={J0:.2f} (e0={e0:.2f}): {grid_code[i].tolist()}", flush=True)
        np.savez(os.path.join(DATA, f"pd_{name}.npz"), J0s=J0s, zes=zes, code=grid_code, dx=grid_dx)

    else:
        raise ValueError(name)
    print(f"[{name}] done in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    run_slice(sys.argv[1])
