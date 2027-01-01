"""Auxiliary NJL convergence, grid-resolution, Gholami fine-grid, and QHC21T A-D checks for PC-003733."""
import json, os, sys, time
import numpy as np
from scipy.interpolate import CubicHermiteSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from njl_api import HK, RKH, HBARC, solve, vacuum
from bench_gholami25 import run_gholami_benchmark

N0 = 0.16

def build_togashi_subset():
    src = os.path.join(HERE, "Togashi_no_e.npz")
    dst = os.path.join(HERE, "togashi_subset.npz")
    if not os.path.exists(src):
        if os.path.exists(dst):
            sz_mb = os.path.getsize(dst) / (1024 * 1024)
            return dict(size_MB=round(sz_mb, 3), source="prepackaged togashi_subset.npz (CompOSE eos/106)")
        return None
    d = np.load(src)
    nb, T, yq, q = d["nb"], d["T"], d["yq"], d["q"]
    mN = (nb >= 1e-4) & (nb <= 1.5)
    mT = T <= 120.0
    q_sub = q[np.ix_(mT, mN, np.arange(len(yq)), [0, 1, 5])].copy()
    np.savez_compressed(dst, nb=nb[mN], T=T[mT], yq=yq, mn=d["mn"], mp=d["mp"], q=q_sub)
    # Verify exact equality
    from hadronic_togashi import TogashiHadronic
    h_full = TogashiHadronic(src)
    h_sub = TogashiHadronic(dst)
    diffs = []
    for Tv in (0.0, 10.0, 50.0, 100.0):
        for nv in (0.01, 0.16, 0.32, 0.80):
            for Yv in (0.05, 0.25, 0.50):
                a = h_full.thermo(nv, Tv, Yv)
                b = h_sub.thermo(nv, Tv, Yv)
                diffs.append(max(abs(a["P"] - b["P"]), abs(a["F"] - b["F"]), abs(a["s"] - b["s"]), abs(a["mu_Q"] - b["mu_Q"])))
    sz_mb = os.path.getsize(dst) / (1024 * 1024)
    print(f"Built {dst} ({sz_mb:.2f} MB), max abs diff vs full = {max(diffs):.2e}")
    return dict(size_MB=round(sz_mb, 3), max_abs_diff=float(max(diffs)))

def main():
    t0 = time.time()
    out = {}
    out["togashi_subset"] = build_togashi_subset()

    # 1. Re-run Gholami 2512.16720 benchmark with fixed "2SC" phase label
    gh = run_gholami_benchmark(os.path.join(HERE, "gholami25_benchmark.json"))
    out["gholami_2512_16720"] = gh

    # 2. Fine-mu_q check of unpaired G_D=0 strange-onset dip at T=10, 25, 50 MeV
    print("\n=== Fine-mu_q G_D=0 strange-onset check (dmu_q = 1.5 MeV) ===")
    Om0, M0 = vacuum(RKH, "rg_min", 10.0)
    muq_fine = np.arange(400.0, 530.5, 1.5)
    fine_data = {}
    for T in (0.0, 10.0, 25.0, 50.0):
        Ps, nBs, es, Ms = [], [], [], []
        prev = [25.0, 25.0, 460.0]
        for mq in muq_fine:
            r = solve(RKH, 0.0, mq, 0.0, T, "NQM", "rg_min", 10.0, prev, 1, 14, 18, 18, 1e-10, 40)
            prev = r["M"]
            P = (Om0 - r["Om"]) / HBARC**3
            nB = r["nq"] / (3.0 * HBARC**3)
            s_ = r["s"] / HBARC**3
            Ps.append(P); nBs.append(nB); es.append(-P + T * s_ + 3.0 * mq * nB); Ms.append(r["M"][2])
        fine_data[T] = (np.array(nBs), np.array(Ps), np.array(es), np.array(Ms))
    n0_a, P0_a, e0_a, Ms0_a = fine_data[0.0]
    fine_dip = {}
    for T in (10.0, 25.0, 50.0):
        na, Pa, ea, Ma = fine_data[T]
        row = {}
        for nf in (5.0, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0):
            nbv = nf * N0
            Pth = float(np.interp(nbv, na, Pa) - np.interp(nbv, n0_a, P0_a))
            eth = float(np.interp(nbv, na, ea) - np.interp(nbv, n0_a, e0_a))
            row[f"{nf:.1f}n0"] = dict(Gamma_th=round(1.0 + Pth / eth, 4), Pth=round(Pth, 4), eth=round(eth, 4),
                                      Ms_0=round(float(np.interp(nbv, n0_a, Ms0_a)), 1),
                                      Ms_T=round(float(np.interp(nbv, na, Ma)), 1))
        fine_dip[f"T{int(T)}"] = row
        print(f"  T={T:4.1f}: " + "  ".join(f"{k}:{v['Gamma_th']:.3f}" for k, v in row.items()))
    # Check if there is a 1st-order strange-onset jump at T=0!
    dn_max = float(np.max(np.diff(n0_a) / N0))
    i_jmp = int(np.argmax(np.diff(n0_a)))
    print(f"  T=0 max dnB/step = {dn_max:.3f} n0 at muq={muq_fine[i_jmp]:.1f}->{muq_fine[i_jmp+1]:.1f} MeV, Ms={Ms0_a[i_jmp]:.1f}->{Ms0_a[i_jmp+1]:.1f} MeV, nB={n0_a[i_jmp]/N0:.2f}->{n0_a[i_jmp+1]/N0:.2f} n0")
    out["gholami_fine_strange_onset"] = dict(data=fine_dip, T0_max_dnB_n0=round(dn_max, 4),
                                             T0_muq_jump=[float(muq_fine[i_jmp]), float(muq_fine[i_jmp+1])],
                                             T0_nB_jump_n0=[round(float(n0_a[i_jmp]/N0), 3), round(float(n0_a[i_jmp+1]/N0), 3)],
                                             T0_Ms_jump=[round(float(Ms0_a[i_jmp]), 2), round(float(Ms0_a[i_jmp+1]), 2)])

    # 3. Quadrature convergence (RKH, muq=500, T=50, CFL)
    print("\n=== NJL Quadrature convergence ===")
    q_conv = {}
    for nf, nm, nc in [(8, 10, 10), (12, 16, 16), (14, 18, 18), (20, 24, 24), (32, 36, 36), (48, 52, 52)]:
        r = solve(RKH, 1.0, 500.0, 0.0, 50.0, "CFL", "rg_min", 10.0, [15., 15., 175., 133., 133., 145., 0., -8.], 1, nf, nm, nc, 1e-10, 45)
        P = (Om0 - r["Om"]) / HBARC**3
        q_conv[f"{nf}_{nm}_{nc}"] = dict(P=round(P, 8), nB=round(r["nq"]/(3*HBARC**3), 8), D3=round(float(r["D"][2]), 6), res=float(r["res"]))
        print(f"  ({nf:2d},{nm:2d},{nc:2d}): P={P:.8f} D3={r['D'][2]:.6f} res={r['res']:.2e}")
    out["quadrature_convergence"] = q_conv

    # 4. Gap-equation tolerance convergence (HK rg_min H/G=1.52, muq=420, muQ=-40, T=50, CFL)
    print("\n=== NJL Gap-equation tolerance convergence ===")
    Om0_hk, _ = vacuum(HK, "rg_min", 10.0)
    t_conv = {}
    for tol in [1e-4, 1e-6, 1e-8, 1e-10, 1e-12]:
        r = solve(HK, 1.52, 420.0, -40.0, 50.0, "CFL", "rg_min", 10.0, [20., 20., 200., 180., 180., 200., 20., -20.], 1, 16, 20, 20, tol, 60)
        P = (Om0_hk - r["Om"]) / HBARC**3
        t_conv[f"tol_{tol:.0e}"] = dict(P=round(P, 9), nB=round(r["nq"]/(3*HBARC**3), 9), D3=round(float(r["D"][2]), 7), res=float(r["res"]), ok=int(r["ok"]))
        print(f"  tol={tol:.0e}: P={P:.9f} D3={r['D'][2]:.7f} res={r['res']:.2e} ok={r['ok']}")
    out["gap_tol_convergence"] = t_conv

    # 5. Quark (muq, muQ) grid resolution convergence on P_Q(T=50, muB=1600, muQ=-40) & (T=0, muB=1600, muQ=0)
    print("\n=== Quark (muq, muQ) Hermite-table resolution convergence ===")
    gV_rg = 0.90 * HK["GL2"] / HK["Lp"]**2
    grid_conv = {}
    for dmq in (28.0, 14.0, 7.0):
        mqs = np.arange(240.0, 492.0 + 0.1, dmq)
        for Tv, muQ_t, muB_t, key in [(50.0, -40.0, 1600.0, "T50_mQ-40"), (0.0, 0.0, 1600.0, "T0_mQ0")]:
            mBs, Ps, nBs = [], [], []
            prev = [20., 20., 220., 180., 180., 200., -muQ_t/2, -20.]
            for mq in mqs:
                r = solve(HK, 1.52, mq, muQ_t, Tv, "CFL", "rg_min", 10.0, prev, 1, 14, 18, 18, 1e-8, 40)
                if r["ok"] and r["res"] < 1e-3 and min(r["D"]) > 20.0:
                    prev = [*r["M"], *r["D"], r["mu3"], r["mu8"]]
                    mBs.append(3.0 * (mq + 2.0 * gV_rg * r["nq"]))
                    Ps.append((-(r["Om"] - Om0_hk) + gV_rg * r["nq"]**2) / HBARC**3)
                    nBs.append(r["nq"] / (3.0 * HBARC**3))
            mBs, Ps, nBs = np.array(mBs), np.array(Ps), np.array(nBs)
            o = np.argsort(mBs); mBs, Ps, nBs = mBs[o], Ps[o], nBs[o]
            chs = CubicHermiteSpline(mBs, Ps, nBs)
            val_P = float(chs(muB_t)); val_n = float(chs(muB_t, 1))
            grid_conv[f"dmq{int(dmq)}_{key}"] = dict(n_pts=int(len(mBs)), P=round(val_P, 5), nB=round(val_n, 6))
            print(f"  dmq={dmq:4.1f} {key:10s}: n_pts={len(mBs):2d} P(1600)={val_P:.5f} nB={val_n:.6f}")
    out["quark_grid_convergence"] = grid_conv

    # 6. Exact QHC21T A-D quark-sector match (T=0, beta-eq)
    print("\n=== Exact QHC21T A-D quark-sector recovery (HK sharp, T=0, beta-eq) ===")
    Om0_sh, _ = vacuum(HK, "sharp", 1.0)
    ad_res = {}
    for tag, gvr, Hr in [("A", 0.9, 1.50), ("B", 1.0, 1.52), ("C", 1.1, 1.55), ("D", 1.2, 1.57)]:
        d = os.path.join(HERE, "compose", f"QHC21T_{tag}")
        nb_r = np.loadtxt(f"{d}/eos.nb", skiprows=2)
        th_r = np.loadtxt(f"{d}/eos.thermo", skiprows=1)
        mn = float(open(f"{d}/eos.thermo").readline().split()[0])
        P_r = th_r[:, 3] * nb_r
        muB_r = (th_r[:, 5] + 1.0) * mn
        m_q = (nb_r >= 0.56) & (nb_r <= 1.20)
        gV = gvr * HK["GL2"] / HK["Lp"]**2
        mBs, Ps, nBs = [], [], []
        prev = [20., 20., 240., 180., 180., 200., 0., -20.]
        for mq in np.linspace(300.0, 480.0, 37):
            r = solve(HK, Hr, mq, 0.0, 0.0, "CFL", "sharp", 1.0, prev, 1, 16, 20, 20, 1e-9, 50)
            if r["ok"] and r["res"] < 1e-4:
                prev = [*r["M"], *r["D"], r["mu3"], r["mu8"]]
                mBs.append(3.0 * (mq + 2.0 * gV * r["nq"]))
                Ps.append((-(r["Om"] - Om0_sh) + gV * r["nq"]**2) / HBARC**3)
                nBs.append(r["nq"] / (3.0 * HBARC**3))
        chs = CubicHermiteSpline(mBs, Ps, nBs)
        p_ours = chs(muB_r[m_q]); n_ours = chs(muB_r[m_q], 1)
        eP = float(np.max(np.abs(p_ours - P_r[m_q]) / P_r[m_q]))
        en = float(np.max(np.abs(n_ours - nb_r[m_q]) / nb_r[m_q]))
        ad_res[f"QHC21T_{tag}"] = dict(gV_over_G=gvr, H_over_G=Hr, max_rel_P=round(eP, 6), max_rel_nB=round(en, 6))
        print(f"  QHC21T_{tag} (gV/G={gvr}, H/G={Hr}): max |dP/P|={eP:.4%}, max |dnB/nB|={en:.4%}")
    out["QHC21T_AD_quark_match"] = ad_res

    dst = os.path.join(HERE, "convergence_njl.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    print(f"ALL AUX DONE in {time.time() - t0:.1f}s -> {dst}")

if __name__ == "__main__":
    main()
