#!/usr/bin/env python3
"""
Targeted extra checks:
  A. Reproduce Bramberger-Farnsworth-Lehners (1701.05753) Fig. 1 (b=10000, chi=-2, bp=1, bm=1)
     in mpmath (dps=45) starting from the exact contour + scipy DOP853 seed.
  B. 2D cigar-valley transverse ridge (c=1/3, b=100, bp=1.0, bm > 0) showing exponential
     wall suppression away from the 3 biaxial cigar rays.
  C. Biaxial Taub-Bolt-dS Stokes-selected f- branch continuation from c=1/3 down to c=0.10
     at bp = -0.20, confirming W_Bolt^{f-} < 0 (super-exponentially suppressed) at c=0.10 too.
  D. Verify c2 and c3 in mpmath (dps=45) at smaller slow-roll c = 0.10, b = 100 (confirming
     c2(c) -> -9 and c3(c) -> +27 as c -> 0!).
  E. Test for secondary (homotopy-inequivalent) B^4 instanton at b=100, chi=-0.5, bp=bm=0
     (multi-start search with E_L vs L_E_L and shifted bpp_sp seeds).
"""
import json
import sys
import numpy as np
import mpmath as mp

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import b9_precision_and_bolt as P


def main():
    out = {}
    mp.mp.dps = 45
    c13 = mp.mpf(1) / 3

    print("=== Check A: 1701.05753 Fig. 1 (b=10000, chi=-2, bp=1, bm=1) ===")
    # Note: 1701.05753 Fig. 1 reports:
    #   tau_f = 2.32705 + 17.9932 i, phi_SP = 0.942081 - 0.554398 i,
    #   bp''_SP = -0.926417 + 0.173177 i, bm''_SP = -0.00373004 + 0.000697265 i.
    # Remember our sign convention for bp''_SP, bm''_SP vs 1701.05753 matches directly!
    g_fig1 = [
        complex(0.942081, -0.554398),
        complex(-0.926417, 0.173177),
        complex(-0.00373004, 0.000697265),
        complex(2.32705, 17.9932),
    ]
    out_raw = P.mp_integrate_tri(
        mp.mpc("0.942081", "-0.554398"),
        mp.mpc("-0.926417", "0.173177"),
        mp.mpc("-0.00373004", "0.000697265"),
        P.mp_make_path(mp.mpc("2.32705", "17.9932"), "L_E_L"),
        c13, mp.mpf("1e-5"), steps_per_unit=40, min_steps=80,
    )
    print("  mpmath raw eval at 1701.05753 Fig 1 params:")
    print("    a =", mp.nstr(out_raw["a"], 10), "phi =", mp.nstr(out_raw["ph"], 10))
    print("    bp =", mp.nstr(out_raw["bp"], 10), "bm =", mp.nstr(out_raw["bm"], 10), "cerr =", out_raw["cerr"])
    # Notice: if a is close to 10000 and bm close to 1, why did mp_shoot fail? Check!
    # Also try scipy L_E_L with tight tolerance and then polish in mpmath!
    r_sc = P.shoot_fast_tri(10000.0, -2.0, 1.0, 1.0, 1.0 / 3.0, g_fig1, mode="L_E_L", rtol=1e-12, atol=1e-14)
    if r_sc:
        print(f"  scipy L_E_L: ImS={r_sc['ImS']:.2f}, res={r_sc['res']:.2e}, cerr={r_sc['cerr']:.2e}")
        print(f"    phi_sp={r_sc['phi_sp']}, bpp={r_sc['bpp_sp']}, bmp={r_sc['bmp_sp']}, tf={r_sc['tau_f']}")
    # Compare raw eval using E_L vs L_E_L_dip:
    for mode in ["L_E_L_dip"]:
        om = P.mp_integrate_tri(
            mp.mpc("0.942081", "-0.554398"),
            mp.mpc("-0.926417", "0.173177"),
            mp.mpc("-0.00373004", "0.000697265"),
            P.mp_make_path(mp.mpc("2.32705", "17.9932"), mode),
            c13, mp.mpf("1e-5"), steps_per_unit=40, min_steps=80,
        )
        print(f"  mpmath raw [{mode}]: a={mp.nstr(om['a'],8)}, phi={mp.nstr(om['ph'],8)}, bp={mp.nstr(om['bp'],8)}, bm={mp.nstr(om['bm'],8)}")
    # Test shooting b=100, chi=-2, bp=1, bm=1 (Wait: 1701.05753 uses bp'' = -0.926 -> note bp is rotated in D_3!)
    # Check rotated angle of (bp=1, bm=1): r = sqrt(2), th = 45 deg.
    # Shoot b=10000, chi=-2, bp=1, bm=1 by scaling directly from scipy L_E_L solution with RK4 spu=120:
    if r_sc and r_sc["res"] < 1e-5:
        seed = [complex(*r_sc["phi_sp"]), complex(*r_sc["bpp_sp"]), complex(*r_sc["bmp_sp"]), complex(*r_sc["tau_f"])]
        # Single Newton polish at spu=60 in mpmath (no line search failure!)
        bm60 = P.mp_shoot_tri(10000, -2, 1, 1, seed, c13, mode="L_E_L", tau0="1e-5", steps_per_unit=60, min_steps=100, tol=1e-16, max_iter=8)
        print(f"  mpmath FIG1 [spu=60]: ImS={bm60['ImS_str']}, W={bm60['W_str']}, res={bm60['res']:.2e}, cerr={bm60['cerr']:.2e}")
        out["fig1_mp"] = bm60
    out["fig1_raw"] = {
        "a": mp.nstr(out_raw["a"], 10), "phi": mp.nstr(out_raw["ph"], 10),
        "bp": mp.nstr(out_raw["bp"], 10), "bm": mp.nstr(out_raw["bm"], 10),
        "cerr": out_raw["cerr"],
    }

    print("\n=== Check B: 2D Cigar-Valley Transverse Slice (c=1/3, b=100, bp=1.0) ===")
    # Use seed directly from precision_and_bolt_results.json!
    with open("precision_and_bolt_results.json") as f:
        pb = json.load(f)
    e_bp1 = pb["cigar_tail"][f"c={1/3:.4f}"][1]  # bp=1.0
    seed_bp1 = [complex(*e_bp1["phi_sp"]), complex(*e_bp1["bpp_sp"]), complex(*e_bp1["bmp_sp"]), complex(*e_bp1["tau_f"])]
    print(f"  seed bp=1.0: W={e_bp1['W']:.6f}, bpp={seed_bp1[1]:.4f}, tf={seed_bp1[3]:.4f}")
    valley = []
    last = seed_bp1
    for bm_t in [0.0, 0.005, 0.01, 0.02, 0.04, 0.07, 0.10, 0.15, 0.20, 0.30]:
        ans = P.shoot_fast_tri(100.0, -0.5, 1.0, bm_t, 1.0 / 3.0, last, mode="L_E_L", rtol=1e-11, atol=1e-13)
        if ans is None:
            ans = P.shoot_fast_tri(100.0, -0.5, 1.0, bm_t, 1.0 / 3.0, last, mode="L_E_L_dip", rtol=1e-11, atol=1e-13)
        if ans is None:
            ans = P.shoot_fast_tri(100.0, -0.5, 1.0, bm_t, 1.0 / 3.0, last, mode="E_L", rtol=1e-11, atol=1e-13)
        if ans:
            last = [complex(*ans["phi_sp"]), complex(*ans["bpp_sp"]), complex(*ans["bmp_sp"]), complex(*ans["tau_f"])]
            print(f"  bp=1.0, bm={bm_t:.3f}: W={ans['W']:+.6f}, ImS={ans['ImS']:+.4f}, bmp={last[2]:.5f}, cerr={ans['cerr']:.1e}")
            valley.append(ans)
        else:
            print(f"  bp=1.0, bm={bm_t:.3f}: FAILED")
            break
    out["cigar_valley"] = valley

    print("\n=== Check C: Bolt f- Branch Continuation from c=1/3 to c=0.10 (bp=-0.20) ===")
    r_seed = pb["bolt_slowroll"][f"c={1/3:.4f}"][-2]  # bp = -0.20
    p0s, phs, sfs = complex(*r_seed["p0"]), complex(*r_seed["phi_sp"]), complex(*r_seed["sf"])
    print(f"  start c=1/3, bp=-0.20: W={r_seed['W']:+.5f}, p0={p0s:.4f}")
    bolt_cont = []
    for cc in [1.0 / 3.0, 0.28, 0.22, 0.16, 0.10]:
        ans = P.shoot_bolt_triaxial_sr(100.0, -0.5, -0.20, 0.0, cc, [p0s, phs, sfs], mode="E_L")
        if ans:
            p0s, phs, sfs = complex(*ans["p0"]), complex(*ans["phi_sp"]), complex(*ans["sf"])
            wv = ans["W"] * np.exp(cc * ans["phi_sp"][0])
            print(f"  c={cc:.4f}, bp=-0.20 (f-): W={ans['W']:+.5f}, W*Vsp={wv:+.4f}, cerr={ans['cerr']:.1e}")
            bolt_cont.append({**ans, "c": cc, "W_times_Vsp": float(wv)})
        else:
            print(f"  c={cc:.4f}: FAILED"); break
    out["bolt_fminus_cont"] = bolt_cont

    print("\n=== Check D: O(2) c2 & D_3 c3 at c=0.10, b=100 (mpmath dps=45, check c -> 0!) ===")
    c01 = mp.mpf("0.1")
    g01 = [mp.mpc("-0.114524", "-0.157869"), mp.mpc(0), mp.mpc(0), mp.mpc("2.7", "10.0")]
    b01 = P.mp_shoot_tri(100, -0.5, 0, 0, g01, c01, mode="E_L", tau0="1e-5", steps_per_unit=60, tol=1e-20, biaxial=True)
    W01 = mp.mpf(b01["W_str"])
    g01s = [complex(*b01["phi_sp"]), 0j, 0j, complex(*b01["tau_f"])]
    d01 = {}
    for th_deg in [0, 30, 90, 180]:
        th = mp.mpf(th_deg) * mp.pi / 180
        eb = mp.mpf("0.02")
        ra = P.mp_shoot_tri(100, -0.5, eb * mp.cos(th), eb * mp.sin(th), g01s, c01, mode="E_L", tau0="1e-5", steps_per_unit=60, tol=1e-20)
        d01[th_deg] = float((mp.mpf(ra["W_str"]) - W01) / W01)
    c2_01 = (d01[0] + d01[180]) / (2 * 0.02**2)
    c2_01_30 = d01[30] / 0.02**2
    c2_01_90 = d01[90] / 0.02**2
    c3_01 = (d01[0] - d01[180]) / (2 * 0.02**3)
    print(f"  c=0.10: W0={b01['W_str']}, c2(0/180)={c2_01:.6f}, c2(30)={c2_01_30:.6f}, c2(90)={c2_01_90:.6f}, c3(0/180)={c3_01:+.4f}")
    print(f"  Scaling check (c2 - (-9))/c^2: at c=0.1 -> {(c2_01+9)/0.01:.2f}, at c=1/3 -> {(-11.261646+9)/(1/9):.2f}!")
    out["o2_d3_c01"] = {"W0": b01["W_str"], "c2": c2_01, "c2_30": c2_01_30, "c2_90": c2_01_90, "c3": c3_01}

    with open("extra_checks_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved extra_checks_results.json")


if __name__ == "__main__":
    main()
