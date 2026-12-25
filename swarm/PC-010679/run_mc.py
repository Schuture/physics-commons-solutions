#!/usr/bin/env python3
"""
Compile and run 4D classical Z2 LGT Monte Carlo for both the simple-cubic and
diamond 3D quantum Z2 LGT ideals at g = h = 1 (plus h = 0 and duality sanity
checks), saving all results to submission/PC-010679/mc_data.json.
"""
import json
import math
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD_DIR = os.path.abspath(os.path.join(HERE, "..", "..", ".tmp", "PC-010679", "mc_bin"))


def run_bin(bin_path, args):
    out = subprocess.check_output([bin_path] + [str(a) for a in args]).decode().strip()
    print(out)
    return out


def parse_cubic(line):
    ps = float(line.split("<Ps>=")[1].split("(")[0])
    sps = float(line.split("<Ps>=")[1].split("std=")[1].split(")")[0])
    pt = float(line.split("<Pt>=")[1].split("(")[0])
    pp = {}
    for tok in line.split("PP:")[1].strip().split():
        k, v = tok.split("=")
        pp[k] = float(v)
    return {"Ps": ps, "std_Ps": sps, "Pt": pt, "PP": pp}


def parse_diam(line):
    ps = float(line.split("<Ps>=")[1].split("(")[0])
    sps = float(line.split("<Ps>=")[1].split("std=")[1].split(")")[0])
    pt = float(line.split("<Pt>=")[1].split()[0])
    pp_nn = float(line.split("PP_nn=")[1].split()[0])
    pp_far = float(line.split("PP_far=")[1].split()[0])
    return {"Ps": ps, "std_Ps": sps, "Pt": pt, "PP_nn": pp_nn, "PP_far": pp_far}


def main():
    os.makedirs(BUILD_DIR, exist_ok=True)
    cub = os.path.join(BUILD_DIR, "lgt4d")
    dia = os.path.join(BUILD_DIR, "diamond_lgt4d")
    subprocess.check_call(["gcc", "-O3", "-o", cub, os.path.join(HERE, "lgt4d.c"), "-lm"])
    subprocess.check_call(["gcc", "-O3", "-o", dia, os.path.join(HERE, "diamond_lgt4d.c"), "-lm"])

    data = {"sanity": {}, "cubic_iso": [], "cubic_dt": [], "cubic_size": [], "cubic_lt": [], "diamond_dt": [], "diamond_size": []}

    # Sanity checks: h=0 exact limit & Kramers-Wannier duality (g=0.5 vs g=2.0)
    print("=== Sanity checks ===")
    for dt in (0.15, 0.10):
        bt = -0.5 * math.log(math.tanh(dt))
        Lt = int(round(3.6 / dt))
        res = parse_cubic(run_bin(cub, [2, Lt, 0.0, f"{bt:.8f}", 20000, 0, 888]))
        res["tx"] = math.cosh(2 * bt) - math.sinh(2 * bt) * res["Pt"]
        data["sanity"][f"h0_dt{dt}"] = res
    for g in (0.5, 2.0):
        dt = 0.10
        bt = -0.5 * math.log(math.tanh(g * dt))
        res = parse_cubic(run_bin(cub, [4, 18, f"{dt:.6f}", f"{bt:.8f}", 3000, 0, 66]))
        res["tx"] = math.cosh(2 * bt) - math.sinh(2 * bt) * res["Pt"]
        data["sanity"][f"duality_L4_g{g}"] = res

    # Isotropic self-dual cubic 4D Z2 LGT (beta* = 0.5*ln(1+sqrt(2)) = 0.440687)
    print("=== Cubic isotropic self-dual ===")
    for L in (4, 6, 8):
        for hot, seed in ((0, 101), (1, 202)):
            r = parse_cubic(run_bin(cub, [L, L, 0.440687, 0.440687, 1200, hot, seed]))
            r.update({"L": L, "Lt": L, "beta": 0.440687, "hot": hot})
            data["cubic_iso"].append(r)

    # Cubic Hamiltonian limit (g=h=1): dt convergence at L=6, beta=1.8
    print("=== Cubic Hamiltonian limit dt convergence (L=6, beta=1.8) ===")
    for dt in (0.30, 0.20, 0.15, 0.10):
        bt = -0.5 * math.log(math.tanh(dt))
        Lt = int(round(1.8 / dt))
        for hot, seed in ((0, 2222), (1, 3333)):
            r = parse_cubic(run_bin(cub, [6, Lt, f"{dt:.6f}", f"{bt:.8f}", 2000, hot, seed]))
            r["tx"] = math.cosh(2 * bt) - math.sinh(2 * bt) * r["Pt"]
            r.update({"L": 6, "Lt": Lt, "dt": dt, "bt": bt, "hot": hot})
            data["cubic_dt"].append(r)

    # Cubic Hamiltonian limit: size convergence L=4,6,8 at dt=0.15, Lt=16 (beta=2.4)
    print("=== Cubic Hamiltonian limit size convergence (dt=0.15, Lt=16) ===")
    bt15 = -0.5 * math.log(math.tanh(0.15))
    for L in (4, 6, 8):
        for hot, seed in ((0, 404), (1, 505)):
            r = parse_cubic(run_bin(cub, [L, 16, 0.15, f"{bt15:.8f}", 1500, hot, seed]))
            r["tx"] = math.cosh(2 * bt15) - math.sinh(2 * bt15) * r["Pt"]
            r.update({"L": L, "Lt": 16, "dt": 0.15, "bt": bt15, "hot": hot})
            data["cubic_size"].append(r)

    # Cubic confined-phase Polyakov loop decay (L=8, dt=0.15, hot=1)
    print("=== Cubic confined-phase Polyakov loop decay (L=8, dt=0.15) ===")
    for Lt in (8, 10, 12):
        r = parse_cubic(run_bin(cub, [8, Lt, 0.15, f"{bt15:.8f}", 2500, 1, 1111]))
        r["tx"] = math.cosh(2 * bt15) - math.sinh(2 * bt15) * r["Pt"]
        r.update({"L": 8, "Lt": Lt, "dt": 0.15, "beta": Lt * 0.15, "hot": 1})
        data["cubic_lt"].append(r)

    # Diamond Hamiltonian limit: dt convergence (K=2, beta=1.8) & size convergence (K=2,3, dt=0.15, Lt=12 & Lt=16)
    print("=== Diamond Hamiltonian limit dt convergence (K=2, beta=1.8) ===")
    for dt in (0.20, 0.15, 0.10):
        bt = -0.5 * math.log(math.tanh(dt))
        Lt = int(round(1.8 / dt))
        for hot, seed in ((0, 4444), (1, 5555)):
            r = parse_diam(run_bin(dia, [2, Lt, f"{dt:.6f}", f"{bt:.8f}", 1600, hot, seed]))
            r["tx"] = math.cosh(2 * bt) - math.sinh(2 * bt) * r["Pt"]
            r.update({"K": 2, "Lt": Lt, "dt": dt, "bt": bt, "hot": hot})
            data["diamond_dt"].append(r)

    print("=== Diamond Hamiltonian limit size convergence (K=2,3, dt=0.15, Lt=12) ===")
    for K in (2, 3):
        for hot, seed in ((0, 6666), (1, 7777)):
            r = parse_diam(run_bin(dia, [K, 12, 0.15, f"{bt15:.8f}", 1600, hot, seed]))
            r["tx"] = math.cosh(2 * bt15) - math.sinh(2 * bt15) * r["Pt"]
            r.update({"K": K, "Lt": 12, "dt": 0.15, "bt": bt15, "hot": hot})
            data["diamond_size"].append(r)

    out_path = os.path.join(HERE, "mc_data.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
