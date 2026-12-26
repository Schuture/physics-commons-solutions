"""Benchmark our 3-flavor RG-consistent minimal-scheme NJL solver against
Gholami, Hofmann, Mroczek, Noronha-Hostler (arXiv:2512.16720, Dec 2025)
and Gholami, Hofmann, Buballa (arXiv:2408.06704, PRD 111, 014006 (2025)).

Reproduces (RKH parameters: Lambda'=602.3 MeV, G_S Lambda'^2=1.835, K Lambda'^5=12.36,
m_{u,d}=5.5 MeV, m_s=140.7 MeV, mu_Q=0, g_V=0):
  1. Vacuum masses M_{u,d} ~ 367.6 MeV, M_s ~ 549.5 MeV.
  2. G_D = 0 (unpaired NQM): P(T, mu_B) at T = 1, 50, 75, 100 MeV & Gamma_th(n_B, T) dip at strange onset (5-7 n_0).
  3. G_D = G_S (2SC/CFL): 1st-order 2SC -> CFL transition near mu_B ~ 1340 MeV (n_B ~ 6.2 -> 9.0 n_0),
     exponential thermal pressure suppression in CFL for T <= 50 MeV, and Gamma_th(n_B, T) across phases.
  4. RG-consistency cutoff convergence lambda = Lambda/Lambda' = 1, 2, 5, 10, 20, 40.
"""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from njl_api import RKH, HBARC, solve, vacuum

N0 = 0.16

def run_gholami_benchmark(out_json=None):
    Om0, M0 = vacuum(RKH, "rg_min", 10.0)
    res = {"RKH_vac_M": M0.tolist(), "RKH_vac_Om_MeV4": Om0}

    # 1. Unpaired G_D = 0: P(T, muB) and Gamma_th(nB, T) (fine mu_q grid for smooth strange onset!)
    mu_q_arr = np.linspace(370.0, 580.0, 85)  # muB = 1110 .. 1740 MeV, step 7.5 MeV
    unpaired = {}
    for T in [0.0, 10.0, 25.0, 50.0, 75.0, 100.0]:
        Ps, nBs, es, ss, Ms = [], [], [], [], []
        prev = [25.0, 25.0, 460.0]
        for muq in mu_q_arr:
            r = solve(RKH, 0.0, muq, 0.0, T, "NQM", "rg_min", 10.0, prev, 1, 14, 18, 18, 1e-9, 35)
            prev = r["M"]
            P = (Om0 - r["Om"]) / HBARC**3
            nB = r["nq"] / (3.0 * HBARC**3)
            s_ = r["s"] / HBARC**3
            e = -P + T * s_ + 3.0 * muq * nB
            Ps.append(P); nBs.append(nB); es.append(e); ss.append(s_); Ms.append(r["M"][2])
        unpaired[T] = dict(muB=3*mu_q_arr, nB=np.array(nBs), P=np.array(Ps), eps=np.array(es), s=np.array(ss), Ms=np.array(Ms))

    # Sample Gamma_th(nB, T) at fixed nB/n0 = 4, 5, 6, 7, 8, 10, 12
    n0_a = unpaired[0.0]["nB"]; P0_a = unpaired[0.0]["P"]; e0_a = unpaired[0.0]["eps"]
    gth_unpaired = {}
    print("=== Gholami 2512.16720 Fig. 8: RKH rg_min G_D=0 Gamma_th(nB, T) ===")
    for T in [10.0, 25.0, 50.0, 75.0, 100.0]:
        u = unpaired[T]
        row = {}
        for nf in [4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0]:
            nbv = nf * N0
            if nbv < max(u["nB"][0], n0_a[0]) or nbv > min(u["nB"][-1], n0_a[-1]):
                continue
            Pth = float(np.interp(nbv, u["nB"], u["P"]) - np.interp(nbv, n0_a, P0_a))
            eth = float(np.interp(nbv, u["nB"], u["eps"]) - np.interp(nbv, n0_a, e0_a))
            row[f"{nf:.0f}n0"] = round(1.0 + Pth / eth, 4) if eth > 1e-6 else None
        gth_unpaired[f"T{int(T)}"] = row
        print(f"  T={T:5.1f} MeV: " + "  ".join(f"{k}:{v:.3f}" for k, v in row.items() if v is not None))
    res["G_D_0_Gamma_th"] = gth_unpaired
    # Also P at muB = 1200, 1400, 1500 MeV for T=0,50,75,100
    P_tab_0 = {}
    for muB in [1200.0, 1400.0, 1500.0]:
        P_tab_0[f"muB{int(muB)}"] = {f"T{int(T)}": round(float(np.interp(muB, unpaired[T]["muB"], unpaired[T]["P"])), 3)
                                      for T in [0.0, 50.0, 75.0, 100.0]}
    res["G_D_0_P_MeVfm3"] = P_tab_0

    # 2. Paired G_D = G_S (H/G = 1.0): find 1st-order 2SC -> CFL transition at T = 1 MeV!
    print("\n=== Gholami 2512.16720 Fig. 1, 2, 6, 9: RKH rg_min G_D=G_S ===")
    muB_scan = np.linspace(1290.0, 1410.0, 25)
    p2sc, pcfl, n2sc, ncfl = [], [], [], []
    prev2 = [15., 15., 455., 165., -30.]
    prevc = [22., 22., 210., 130., 130., 135., 0., -25.]
    for muB in muB_scan:
        r2 = solve(RKH, 1.0, muB/3.0, 0.0, 1.0, "2SC", "rg_min", 10.0, prev2, 1, 14, 18, 18, 1e-8, 35)
        rc = solve(RKH, 1.0, muB/3.0, 0.0, 1.0, "CFL", "rg_min", 10.0, prevc, 1, 14, 18, 18, 1e-8, 35)
        if r2["ok"] and r2["res"] < 1e-3: prev2 = [r2["M"][0], r2["M"][1], r2["M"][2], r2["D"][2], r2["mu8"]]
        if rc["ok"] and rc["res"] < 1e-3: prevc = [rc["M"][0], rc["M"][1], rc["M"][2], rc["D"][0], rc["D"][1], rc["D"][2], rc["mu3"], rc["mu8"]]
        p2sc.append((Om0 - r2["Om"]) / HBARC**3); n2sc.append(r2["nq"] / (3*HBARC**3))
        pcfl.append((Om0 - rc["Om"]) / HBARC**3); ncfl.append(rc["nq"] / (3*HBARC**3))
    diff_P = np.array(pcfl) - np.array(p2sc)
    ic = np.where(np.diff(np.sign(diff_P)))[0]
    if len(ic):
        k = ic[0]
        w = -diff_P[k] / (diff_P[k+1] - diff_P[k])
        muB_tr = float(muB_scan[k] + w * (muB_scan[k+1] - muB_scan[k]))
        n2_tr = float(n2sc[k] + w * (n2sc[k+1] - n2sc[k]))
        nc_tr = float(ncfl[k] + w * (ncfl[k+1] - ncfl[k]))
        print(f"  1st-order 2SC->CFL at T=1 MeV: muB_c = {muB_tr:.1f} MeV, nB = {n2_tr/N0:.2f} n0 -> {nc_tr/N0:.2f} n0 (Gholami 2512.16720: ~1340 MeV, ~6.2 -> ~9 n0)")
        res["G_D_GS_2SC_CFL"] = dict(muB_c_MeV=round(muB_tr, 2), nB_low_n0=round(n2_tr/N0, 3), nB_high_n0=round(nc_tr/N0, 3))

    # Exponential thermal suppression in CFL at muB = 1500 MeV
    cfl_T = {}
    prevc = [15., 15., 170., 145., 145., 148., 0., -16.]
    for T in [1.0, 20.0, 40.0, 50.0, 75.0, 100.0]:
        rc = solve(RKH, 1.0, 500.0, 0.0, T, "CFL", "rg_min", 10.0, prevc, 1, 16, 20, 20, 1e-8, 35)
        r2 = solve(RKH, 1.0, 500.0, 0.0, T, "2SC", "rg_min", 10.0, [10., 10., 300., 180., -15.], 1, 16, 20, 20, 1e-8, 35)
        rn = solve(RKH, 1.0, 500.0, 0.0, T, "NQM", "rg_min", 10.0, [10., 10., 300.], 1, 16, 20, 20, 1e-8, 35)
        cands = [("CFL", rc), ("2SC", r2), ("NQM", rn)]
        cands = [(n, x) for n, x in cands if x["ok"] and x["res"] < 1e-2]
        ph, best = min(cands, key=lambda kv: kv[1]["Om"])
        if ph == "CFL": prevc = [best["M"][0], best["M"][1], best["M"][2], best["D"][0], best["D"][1], best["D"][2], best["mu3"], best["mu8"]]
        # Classify effective phase from actual gap magnitudes (e.g. D1=D2=0, D3>0 is 2SC!)
        Db = best["D"]
        if np.max(Db) < 1.0:
            ph_eff = "NQM"
        elif Db[0] < 1.0 and Db[1] < 1.0 and Db[2] >= 1.0:
            ph_eff = "2SC"
        elif min(Db) >= 1.0:
            ph_eff = "CFL"
        else:
            ph_eff = ph
        P = (Om0 - best["Om"]) / HBARC**3
        s_ = best["s"] / HBARC**3
        nB = best["nq"] / (3 * HBARC**3)
        cfl_T[f"T{int(T)}"] = dict(phase=ph_eff, P=round(P, 3), s=round(s_, 4), nB_n0=round(nB/N0, 3),
                                   D=np.round(best["D"], 2).tolist())
        print(f"  muB=1500 T={T:5.1f}: {ph_eff:3s} P={P:7.3f} s={s_:6.4f} nB={nB/N0:5.2f}n0 D={np.round(best['D'],1)}")
    res["G_D_GS_muB1500_T"] = cfl_T

    # 3. Lambda/Lambda' RG-consistency convergence (muB=1500, T=50, CFL)
    lam_conv = {}
    print("\n=== RG-consistency lambda = Lambda/Lambda' convergence (RKH, muB=1500, T=50, CFL) ===")
    for lam in [1.0, 2.0, 5.0, 10.0, 20.0, 40.0]:
        sc = "sharp" if lam == 1.0 else "rg_min"
        r = solve(RKH, 1.0, 500.0, 0.0, 50.0, "CFL", sc, lam, [15., 15., 175., 133., 133., 145., 0., -8.], 1, 20, 24, 24, 1e-9, 40)
        P = (Om0 - r["Om"]) / HBARC**3
        nB = r["nq"] / (3 * HBARC**3)
        lam_conv[f"lam{int(lam)}"] = dict(scheme=sc, P=round(P, 5), nB=round(nB, 5), D3=round(float(r["D"][2]), 4))
        print(f"  lam={lam:4.1f} ({sc:6s}): P={P:.5f} MeV/fm3, nB={nB:.5f}, D3={r['D'][2]:.4f} MeV")
    res["lam_convergence"] = lam_conv

    if out_json:
        with open(out_json, "w") as f:
            json.dump(res, f, indent=2)
    return res

if __name__ == "__main__":
    run_gholami_benchmark(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gholami25_benchmark.json"))
