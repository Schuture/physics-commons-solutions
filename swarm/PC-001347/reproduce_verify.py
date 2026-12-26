#!/usr/bin/env python3
"""Self-contained independent verifier for submission/PC-001347/.
Run from inside submission/PC-001347/ (or from workspace root):
  OMP_NUM_THREADS=1 python3 submission/PC-001347/reproduce_verify.py
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_ka2d as vk
import phonon_check as pc

def verify_big_box(path):
    lines = open(path).read().splitlines()
    hdr = lines[0].split()
    n, Lx, Ly = int(hdr[0]), float(hdr[1]), float(hdr[2])
    arr = np.loadtxt(lines[1:])
    types = arr[:, 0].astype(np.int64)
    pos = arr[:, 1:3]
    E = 0.0; vir = 0.0; bs = 500
    for i0 in range(0, n, bs):
        i1 = min(n, i0 + bs)
        pi, ti = pos[i0:i1], types[i0:i1]
        for j0 in range(0, n, bs):
            j1 = min(n, j0 + bs)
            pj, tj = pos[j0:j1], types[j0:j1]
            dx = pj[None, :, 0] - pi[:, None, 0]
            dy = pj[None, :, 1] - pi[:, None, 1]
            dx -= Lx * np.round(dx / Lx)
            dy -= Ly * np.round(dy / Ly)
            r2 = dx * dx + dy * dy
            sg = vk.SIG[ti[:, None], tj[None, :]]
            ep = vk.EPS[ti[:, None], tj[None, :]]
            mask = (r2 > 1e-18) & (r2 < (2.5 * sg) ** 2)
            r2m = np.where(mask, r2, 1.0)
            x2 = r2m / (sg * sg)
            ix2 = 1.0 / x2; ix6 = ix2 ** 3; ix12 = ix6 ** 2
            v = 4.0 * ep * (ix12 - ix6 + vk.C0 + vk.C2 * x2 + vk.C4 * x2 * x2)
            w = 4.0 * ep / (sg * sg) * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * vk.C2 + 4.0 * vk.C4 * x2)
            E += 0.5 * float(np.sum(np.where(mask, v, 0.0)))
            vir += 0.5 * float(np.sum(np.where(mask, w * r2m, 0.0)))
    comp = [int(np.sum(types == k)) for k in range(3)]
    assert comp[1] == comp[2] and 3 * comp[0] == 5 * comp[1], f"bad comp {comp}"
    rho = n / (Lx * Ly)
    assert abs(rho - 1.19) < 1e-10, f"bad rho {rho}"
    return n, comp, rho, E, E / n, -0.5 * vir / (Lx * Ly), abs(E - float(hdr[3]))

def main():
    qp = json.load(open(os.path.join(HERE, "exact_quadruple_point.json")))
    fe = json.load(open(os.path.join(HERE, "final_extras.json")))
    P_star = qp["P_star"]
    mu = np.array(qp["mu_star"])

    print(f"=== 1. Exact quadruple-point phases (P* = {P_star:.14f}) ===")
    xs, as_, es = [], [], []
    for p in qp["phases"]:
        E, gc, st, A = vk.pair_energy_all_images(p["cell"], p["types"], p["s"])
        n = p["n"]
        P_int = -0.5 * (st[0, 0] + st[1, 1])
        x = np.array([p["comp"][k] / n for k in range(3)])
        om = E / n + P_star * (A / n) - float(np.dot(mu, x))
        ph = pc.check_phonon_stability(p, nk=16)
        eb = pc.elastic_tensor_2d(p)
        assert abs(E - p["energy"]) < 1e-11
        assert abs(P_int - P_star) < 1e-6
        assert abs(om) < 1e-10
        assert ph["stable"] and eb["born_stable"] and eb["asym_err"] < 1e-12
        print(f"  {str(p['comp']):10s} n={n:2d} e/N={E/n:.13f} a/N={A/n:.12f} P_int={P_int:.10f} max|g|={np.max(np.abs(gc)):.2e} om={om:+.2e} ph16={ph['stable']}(min={ph['min_eig_nonzero']:.5f}) born={[round(x,2) for x in eb['eigs']]}(asym={eb['asym_err']:.1e})")
        xs.append(x); as_.append(A / n); es.append(E / n)

    f = np.array(qp["fractions"])
    assert np.all(f > 0) and abs(np.sum(f) - 1.0) < 1e-12
    x_mix = sum(f[i] * xs[i] for i in range(4))
    a_mix = sum(f[i] * as_[i] for i in range(4))
    e_mix = sum(f[i] * es[i] for i in range(4))
    assert np.max(np.abs(x_mix - np.array([5/11, 3/11, 3/11]))) < 1e-12
    assert abs(a_mix - 1.0 / 1.19) < 1e-12
    print(f"  exact coexistence: e_hull={e_mix:.14f}, sum f*a={a_mix:.12f} (1/1.19={1/1.19:.12f}), x_err={np.max(np.abs(x_mix-np.array([5/11,3/11,3/11]))):.2e}")

    print("\n=== 2. Single periodic crystal N=22 [10,6,6] ===")
    for tag in ("N22_533_rho119", "N22_533_P0"):
        p = fe[tag]
        E, gc, st, A = vk.pair_energy_all_images(p["cell"], p["types"], p["s"])
        P_int = -0.5 * (st[0, 0] + st[1, 1])
        assert abs(E - p["energy"]) < 1e-11
        ph = pc.check_phonon_stability(p, nk=16)
        eb = pc.elastic_tensor_2d(p)
        assert ph["stable"] and eb["born_stable"] and eb["asym_err"] < 1e-12
        print(f"  {tag:14s}: comp={p['comp']} rho={p['n']/A:.10f} e/N={E/p['n']:.13f} P_int={P_int:.8f} max|g|={np.max(np.abs(gc)):.2e} ph16={ph['stable']}(min={ph['min_eig_nonzero']:.5f}) born={[round(x,2) for x in eb['eigs']]}(asym={eb['asym_err']:.1e})")

    print("\n=== 3. Explicit periodic 5:3:3, rho=1.19 coexistence boxes ===")
    for fn in ("uc_N2420.out", "uc_N4840.out", "uc_N9680.out"):
        n, comp, rho, E, en, P_int, dE = verify_big_box(os.path.join(HERE, fn))
        assert dE < 1e-9
        print(f"  {fn:13s}: n={n:4d} comp={comp} rho={rho:.10f} e/N={en:.10f} P_int={P_int:.6f} dE={dE:.2e}")

    print("\nALL CHECKS PASSED.")

if __name__ == "__main__":
    main()
