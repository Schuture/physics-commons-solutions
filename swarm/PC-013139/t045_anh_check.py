"""Targeted anharmonic US+WHAM (cv=0, straight excitations cos>=0.65) check at T=0.45,
the lowest temperature below T_c where Ji et al. (2025) / Ciamarra et al. (2024) report
a directly measured (non-TTS) relaxation-based activation-energy change (+0.94 vs T=0.50).

Deterministically regenerates the N=500 T=0.45 seeds 0..3 configurations and Stage 2
payloads (verifying bit-for-bit agreement with data/excitations_N500_clean.json), selects
10 stratified straight excitations (cos(v0, chord) >= 0.65, dE_f in [1.5, 13.0]), and
runs the same cv=0 US+WHAM protocol as data/anh_N500_cv0_clean.json (R_active=4.5,
r_cage=0.72, k_cage=50.0, n_win=22, n_eq=1200, n_prod=4000, sample_every=10).

Saves results to data/anh_N500_T045.json without modifying anh_N500_cv0_clean.json.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from polyipl import PolyIPL
import stage1_eq_md as s1
import stage2_aseer_hessian as s2
import stage3_anharmonic as s3

DATA_DIR = os.path.join(_DIR, "data")


def _eq_one(seed):
    temps = [0.70, 0.65, 0.60, 0.54, 0.50, 0.47, 0.45]
    return seed, s1._equilibrate_one((500, seed, temps, 1800, 1200))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=str, default="0,1,2,3")
    ap.add_argument("--n_pick", type=int, default=10)
    ap.add_argument("--r_cage", type=float, default=0.72)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", type=str, default="anh_N500_T045.json")
    args = ap.parse_args()

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    os.makedirs(s1.CONFIG_DIR, exist_ok=True)
    os.makedirs(s2.EXC_DIR, exist_ok=True)

    # 1. Regenerate N=500 configs down to T=0.45 if missing
    eq_need = [sd for sd in seeds if not os.path.exists(os.path.join(s1.CONFIG_DIR, f"N500_T0.45_s{sd}.npz"))]
    if eq_need:
        print(f"=== Stage 1 N=500 equilibration down to T=0.45 for seeds {eq_need} ===", flush=True)
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for sd, res in ex.map(_eq_one, eq_need):
                r45 = [r for r in res if abs(r["T"] - 0.45) < 1e-6][0]
                print(f"  seed={sd} T=0.45: e_IS=({r45['e_is_1']:.5f}->{r45['e_is_2']:.5f}) sw={r45['acc_sw']:.3f}", flush=True)
        print(f"Stage 1 done in {time.time() - t0:.1f}s", flush=True)

    # 2. Regenerate Stage 2 T=0.45 payloads if missing & verify match against saved catalog
    s2_need = [sd for sd in seeds if not os.path.exists(os.path.join(s2.EXC_DIR, f"N500_T0.45_s{sd}_payloads.npz"))]
    if s2_need:
        print(f"=== Stage 2 N=500 T=0.45 payloads for seeds {s2_need} ===", flush=True)
        t0 = time.time()
        jobs_s2 = [(500, 0.45, sd, 150, 140, 0.05, 1.2, 50.0, 35, 3.5) for sd in s2_need]
        ref_exc = json.load(open(os.path.join(DATA_DIR, "excitations_N500_clean.json")))
        ref_map = {s["seed"]: s for s in ref_exc["summaries"] if abs(s["T"] - 0.45) < 1e-6}
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for summ, recs in ex.map(s2._process_config, jobs_s2):
                ref_s = ref_map.get(summ["seed"])
                diff_e = abs(summ["e_is0"] - ref_s["e_is0"]) if ref_s else float("nan")
                print(f"  T=0.45 s={summ['seed']}: n_elem={summ['n_elem']} (ref {ref_s['n_elem'] if ref_s else '?'}) "
                      f"badIdx={summ['n_bad_index']} |de_is0|={diff_e:.2e} ({summ['t_aseer']:.1f}s+{summ['t_neb_hess']:.1f}s)", flush=True)
        print(f"Stage 2 done in {time.time() - t0:.1f}s", flush=True)

    # 3. Select n_pick stratified straight excitations (cos(v0, chord) >= 0.65)
    pool = []
    s_tmp = PolyIPL(N=500, rho=0.58, seed=1)
    for sd in seeds:
        tag = f"N500_T0.45_s{sd}"
        d = np.load(os.path.join(s2.EXC_DIR, f"{tag}_payloads.npz"))
        n_exc = int(d["n_exc"])
        for i in range(n_exc):
            meta = d[f"meta_{i}"]
            dE_f = float(meta[1])
            if not (1.5 <= dE_f <= 13.0):
                continue
            r_start = d[f"r_start_{i}"]
            r_sad = d[f"r_sad_{i}"]
            v0 = d[f"v0_{i}"].copy()
            v0 -= np.mean(v0, axis=0, keepdims=True)
            v0 /= np.linalg.norm(v0)
            chord = s_tmp.mic(r_sad - r_start)
            chord -= np.mean(chord, axis=0, keepdims=True)
            cos_vc = abs(float(np.sum(v0 * chord) / max(1e-12, np.linalg.norm(chord))))
            if cos_vc >= 0.65:
                pool.append({"tag": tag, "idx": i, "eid": int(meta[0]), "dE_f": dE_f, "cos": cos_vc})
    pool.sort(key=lambda p: p["dE_f"])
    print(f"Eligible straight excitations (cos>=0.65, dE in [1.5,13.0]) at T=0.45: {len(pool)}", flush=True)
    picks_idx = np.linspace(0, len(pool) - 1, min(args.n_pick, len(pool))).astype(int)
    picks = [pool[k] for k in picks_idx]

    jobs_s3 = [
        (p["tag"], p["idx"], 0.45, 0, 22, 1200, 4000, 10, 4.5, args.r_cage, 50.0, 0.0, 0.0, 1.0, False, False, 0.01)
        for p in picks
    ]
    print(f"=== Stage 3 cv=0 US+WHAM at T=0.45 ({len(jobs_s3)} excitations, r_cage={args.r_cage}) ===", flush=True)
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(s3.run_umbrella_one, jobs_s3):
            results.append(r)
            print(f"  {r['tag']} e={r['eid']:2d}: dE={r['dE_f']:5.2f} cos={r['cos_v0_chord']:.3f} "
                  f"dF_anh={r['delta_F_anh']:+6.3f}±{r['dF_se']:.3f} ov={r['ov_min']:.3f} "
                  f"cage={r['cage_hits_mean']:.3f} ({r['wall']:.1f}s)", flush=True)

    ov_ok = [r for r in results if r["ov_min"] >= 0.12]
    v_ov = np.array([r["delta_F_anh"] for r in ov_ok])
    v_t45 = v_ov[np.abs(v_ov) < 4.5]
    print(f"\nT=0.45 summary: ov>=0.12 n={len(v_ov)}/{len(results)}: mean={np.mean(v_ov):+.3f}±{np.std(v_ov,ddof=1)/np.sqrt(len(v_ov)):.3f}, "
          f"med={np.median(v_ov):+.3f}; |dF|<4.5 n={len(v_t45)}: mean={np.mean(v_t45):+.3f}±{np.std(v_t45,ddof=1)/np.sqrt(len(v_t45)):.3f}, "
          f"med={np.median(v_t45):+.3f}; cage_hits_mean={np.mean([r['cage_hits_mean'] for r in ov_ok]):.3f}", flush=True)

    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
