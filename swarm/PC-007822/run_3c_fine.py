"""Section 5.3 table and momentum-grid refinements, including the H3 gap check."""

from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hhg_solver as hs


def main() -> None:
    t0 = time.time()
    omega = 0.35
    E0 = 0.8
    n_cyc = 8
    Nt = 480
    Af_rcp, _, T = hs.make_smooth_pulse(E0, omega, +1.0, n_cyc)
    Af_lcp, _, _ = hs.make_smooth_pulse(E0, omega, -1.0, n_cyc)
    Af_lp, _, _ = hs.make_smooth_pulse(E0, omega, 0.0, n_cyc)
    ts = np.linspace(0.0, T, Nt, endpoint=False)

    def eval_row(H_fn, V_fn, Nk, bz_basis=None, area_factor=1.0):
        Jxr, Jyr = hs.propagate_2band_current(H_fn, V_fn, Af_rcp, ts, Nk=Nk, bz_basis=bz_basis, area_factor=area_factor)
        Jxl, Jyl = hs.propagate_2band_current(H_fn, V_fn, Af_lcp, ts, Nk=Nk, bz_basis=bz_basis, area_factor=area_factor)
        Jxp, Jyp = hs.propagate_2band_current(H_fn, V_fn, Af_lp, ts, Nk=Nk, bz_basis=bz_basis, area_factor=area_factor)
        ords, sxr = hs.harmonic_spectrum(ts, Jxr, omega, window="hann")
        _, syr = hs.harmonic_spectrum(ts, Jyr, omega, window="hann")
        _, sxl = hs.harmonic_spectrum(ts, Jxl, omega, window="hann")
        _, syl = hs.harmonic_spectrum(ts, Jyl, omega, window="hann")
        _, sxp = hs.harmonic_spectrum(ts, Jxp, omega, window="hann")
        _, syp = hs.harmonic_spectrum(ts, Jyp, omega, window="hann")
        res = {}
        for n in [3, 5, 7]:
            jrp = (hs.sample_harmonics(ords, sxr, [n])[n] - 1j * hs.sample_harmonics(ords, syr, [n])[n]) / np.sqrt(2.0)
            jrm = (hs.sample_harmonics(ords, sxr, [n])[n] + 1j * hs.sample_harmonics(ords, syr, [n])[n]) / np.sqrt(2.0)
            jlp = (hs.sample_harmonics(ords, sxl, [n])[n] - 1j * hs.sample_harmonics(ords, syl, [n])[n]) / np.sqrt(2.0)
            jlm = (hs.sample_harmonics(ords, sxl, [n])[n] + 1j * hs.sample_harmonics(ords, syl, [n])[n]) / np.sqrt(2.0)
            Ir = abs(jrp) ** 2 + abs(jrm) ** 2
            Il = abs(jlp) ** 2 + abs(jlm) ** 2
            Ilp = abs(hs.sample_harmonics(ords, sxp, [n])[n]) ** 2 + abs(hs.sample_harmonics(ords, syp, [n])[n]) ** 2
            res[str(n)] = {"CD_tot": float((Ir - Il) / (Ir + Il + 1e-30)), "I_LP": float(Ilp)}
        return res

    s = np.linspace(-np.pi, np.pi, 48, endpoint=False)
    KX, KY = np.meshgrid(s, s, indexing="ij")
    rows = []
    specs = [
        ("H1_triv (M0=4.0)", "H1", 4.0, 0.0, 64),
        ("H1_topo (M0=2.0)", "H1", 2.0, 0.0, 64),
        ("H2_triv (M0=4.5)", "H2", 4.5, 0.0, 64),
        ("H2_topo (alpha=0.0)", "H2", 2.0, 0.0, 64),
        ("H2_topo (alpha=+0.3)", "H2", 2.0, 0.3, 64),
        ("H2_topo (alpha=+0.6)", "H2", 2.0, 0.6, 64),
        ("H2_topo (alpha=-0.6)", "H2", 2.0, -0.6, 64),
        ("H2_diffeo (beta=+0.4)", "H2d", 2.0, 0.4, 64),
        ("H2_diffeo (beta=-0.4)", "H2d", 2.0, -0.4, 64),
        ("H3_triv (M=2.5)", "H3", 2.5, 0.0, 72),
        ("H3_topo (M=0.0)", "H3", 0.0, 0.0, 72),
    ]
    # Repeat the previously reported higher-resolution checks in the same script.
    refinements = [(*specs[j][:4], nk) for j, nk in
                   [(0, 96), (0, 128), (3, 96), (8, 96), (10, 108)]]
    for label, kind, Mv, param, Nk in specs + refinements:
        if kind == "H1":
            Hf, Vf = hs.make_H1_slice(M0=Mv, kz=0.0)
            C, g, W = hs.fhs_chern_number(Hf(KX, KY), 1)
            out_r = eval_row(Hf, Vf, Nk=Nk)
        elif kind == "H2":
            Hf, Vf = hs.make_H2_slice(M0=Mv, kz=0.0, scale_fn=param)
            C, g, W = hs.fhs_chern_number(Hf(KX, KY), 1)
            out_r = eval_row(Hf, Vf, Nk=Nk)
        elif kind == "H2d":
            H2b, V2b = hs.make_H2_slice(M0=Mv, kz=0.0)
            def _make_d(bv, hb=H2b, vb=V2b):
                def Hd(kx, ky):
                    kx = np.asarray(kx, float); ky = np.asarray(ky, float)
                    return hb(kx + bv * np.sin(kx), ky + bv * np.sin(ky))
                def Vd(kx, ky):
                    kx = np.asarray(kx, float); ky = np.asarray(ky, float)
                    vx, vy = vb(kx + bv * np.sin(kx), ky + bv * np.sin(ky))
                    return vx * (1.0 + bv * np.cos(kx))[..., None, None], vy * (1.0 + bv * np.cos(ky))[..., None, None]
                return Hd, Vd
            Hf, Vf = _make_d(param)
            C, g, W = hs.fhs_chern_number(Hf(KX, KY), 1)
            out_r = eval_row(Hf, Vf, Nk=Nk)
        else:
            Hf, Vf, bz3, ca3 = hs.make_H3_slice(M=Mv, kz=0.0, t0=1.0, t1=0.25, t2=0.5)
            n_fhs = 60 if Nk == 72 else 200
            u = np.linspace(0.0, 1.0, n_fhs, endpoint=False)
            U1, U2 = np.meshgrid(u, u, indexing="ij")
            KX3 = U1 * bz3[0, 0] + U2 * bz3[0, 1]
            KY3 = U1 * bz3[1, 0] + U2 * bz3[1, 1]
            C, g, W = hs.fhs_chern_number(Hf(KX3, KY3), 1)
            out_r = eval_row(Hf, Vf, Nk=Nk, bz_basis=bz3, area_factor=1.0 / ca3)
        rows.append({"label": label, "Nk": Nk, "Nk_fhs": n_fhs if kind == "H3" else 48,
                     "C": C, "gap": g, "W": W, "harmonics": out_r})
        print(f"{label:22s} (Nk={Nk}): C={C:+.2f}, g={g:.3f}, CD3={out_r['3']['CD_tot']:+.4f}, "
              f"CD5={out_r['5']['CD_tot']:+.4f}, CD7={out_r['7']['CD_tot']:+.4f}, "
              f"ILP3={out_r['3']['I_LP']:.3e}, ILP5={out_r['5']['I_LP']:.3e}")

    with open(os.path.join(HERE, "theorem3c_fine.json"), "w") as fp:
        json.dump({"drive": {"E0": E0, "omega": omega, "n_cyc": n_cyc, "Nt": Nt},
                   "rows": rows[:len(specs)], "refinements": rows[len(specs):]},
                  fp, indent=2, allow_nan=False)
        fp.write("\n")
    print(f"Saved theorem3c_fine.json in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
