"""Run zero-DNS-input coupled axisymmetric RB-WKE (rbwke_closed.py) across
all equilibrated DNS settings, plus Nphi / dt / tmax convergence checks!"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
import numpy as np
import rbwke_closed as rc


def summarize(tag, r, d):
    eps = d["eps_inj"]
    kmax = d["kmax"]
    kps = np.arange(1, kmax + 1, dtype=float)
    d2 = np.array(d["TW2D_k"][1:kmax + 1])
    dw = np.array(d["TWw_k"][1:kmax + 1])
    t2 = np.array(r["TW2D_k"][1:kmax + 1])
    tw = np.array(r["TWw_k"][1:kmax + 1])
    c2 = float(np.dot(d2, t2) / (np.linalg.norm(d2) * np.linalg.norm(t2) + 1e-30))
    cw = float(np.dot(dw, tw) / (np.linalg.norm(dw) * np.linalg.norm(tw) + 1e-30))
    EW_c = np.array(r["EW_pz"])
    EW_d = np.array(d["EW_pz"])
    kz1_c = 100.0 * EW_c[:, 1].sum() / max(EW_c.sum(), 1e-30)
    kz1_d = 100.0 * EW_d[:, 1].sum() / max(EW_d.sum(), 1e-30)
    kpk_c = int(np.argmax(t2) + 1)
    kpk_d = int(np.argmax(d2) + 1)
    bS = (r["P_WS"] - r["diss_S"]) / 1.0
    bT = (1.0 - r["diss_S"] - r["diss_W"]) / 1.0
    print(f"  {tag:13s} | EW={r['E_W']:.3f}({d['E_W']:.3f}) kz1={kz1_c:4.1f}%({kz1_d:4.1f}%) | "
          f"P2D={r['P_W2D']:+.4f}({d['P_W2D_frac']:+.4f},c={c2:.3f},k={kpk_c:2d}/{kpk_d:2d}) | "
          f"Pw={r['P_Ww']:+.4f}({d['P_Ww_frac']:+.4f},c={cw:.3f}) | "
          f"PWS={r['P_WS']:+.4f}({d['P_WS_frac']:+.4f},{r['P_WS']/d['P_WS_frac']:.2f}x) | "
          f"bS={bS:+.3f} bT={bT:+.3f} [{r['elapsed_s']:.0f}s]", flush=True)
    return dict(
        E_2D=r["E_2D"], E_w=r["E_w"], E_W=r["E_W"], kz1_pct=kz1_c,
        P_W2D=r["P_W2D"], P_Ww=r["P_Ww"], P_WS=r["P_WS"],
        rat_S=r["P_WS"] / d["P_WS_frac"], cos2D=c2, cosw=cw, kpk_2D=kpk_c,
        bErrS=bS, bErrT=bT, TW2D_k=r["TW2D_k"], TWw_k=r["TWw_k"],
        E2D_k=r["E2D_k"], Ew_k=r["Ew_k"],
    )


def main():
    t0 = time.time()
    # 1. Numerical convergence of rbwke_closed.py on (Om=20, aS=1, EROT sum)
    print("=== 1. Closed RB-WKE convergence (Om=20, aS=1, EROT sum, kmax=21) ===")
    conv = []
    for nm, kw in [
        ("Nphi=8,dt=.05,T=12",  dict(Nphi=8,  dt=0.05, tmax=12.0)),
        ("Nphi=8,dt=.04,T=16",  dict(Nphi=8,  dt=0.04, tmax=16.0)),
        ("Nphi=12,dt=.04,T=16", dict(Nphi=12, dt=0.04, tmax=16.0)),
        ("Nphi=16,dt=.04,T=16", dict(Nphi=16, dt=0.04, tmax=16.0)),
        ("Nphi=8,dt=.02,T=16",  dict(Nphi=8,  dt=0.02, tmax=16.0)),
        ("Nphi=8,dt=.04,T=24",  dict(Nphi=8,  dt=0.04, tmax=24.0)),
    ]:
        r = rc.run_closed(kmax=21, Omega=20.0, kf=8.0, alpha_S=1.0, closure="edqnm_rot_lin",
                          combine="sum", kernel="lorentz", verbose=False, **kw)
        print(f"  {nm:20s}: EW={r['E_W']:.5f} E2D={r['E_2D']:.5f} Ew={r['E_w']:.5f} "
              f"P2D={r['P_W2D']:+.5f} Pw={r['P_Ww']:+.5f} PWS={r['P_WS']:+.5f} bS={(r['P_WS']-r['diss_S']):+.4f} [{r['elapsed_s']:.1f}s]", flush=True)
        conv.append({"cfg": nm, "E_W": r["E_W"], "E_2D": r["E_2D"], "E_w": r["E_w"],
                     "P_W2D": r["P_W2D"], "P_Ww": r["P_Ww"], "P_WS": r["P_WS"], "bS": r["P_WS"] - r["diss_S"]})

    # 2. Zero-DNS-input sweep across all equilibrated DNS runs!
    cases = [
        ("Om10_aS1",    os.path.join(DATA, "dns_N64_Om10_aS1.json"),     16.0),
        ("Om20_aS1",    os.path.join(DATA, "dns_pilot_N64_Om20_aS1.json"), 16.0),
        ("Om20_aS2",    os.path.join(DATA, "dns_N64_Om20_aS2.json"),     16.0),
        ("Om20_aS4",    os.path.join(DATA, "dns_N64_Om20_aS4.json"),     16.0),
        ("Om20_aS0p5",  os.path.join(DATA, "dns_N64_Om20_aS0p5.json"),   20.0),
        ("Om20_aAll0p5",os.path.join(DATA, "dns_N64_Om20_aAll0p5.json"), 12.0),
        ("Om40_aS1",    os.path.join(DATA, "dns_N64_Om40_aS1.json"),     20.0),
        ("Om80_aS2",    os.path.join(DATA, "dns_N64_Om80_aS2.json"),     20.0),
        ("Om20_hypo4",  os.path.join(DATA, "dns_N64_Om20_hypo4.json"),   16.0),
    ]
    closures = [
        ("EROT sum",    dict(closure="edqnm_rot_lin", combine="sum", kernel="lorentz")),
        ("EROT max",    dict(closure="edqnm_rot_lin", combine="max", kernel="lorentz")),
        ("EDQ sum",     dict(closure="edqnm_std",     combine="sum", kernel="lorentz")),
        ("EROT_g sum",  dict(closure="edqnm_rot_lin", combine="sum", kernel="gauss")),
        ("SWP gau sum", dict(closure="sweeping",      combine="sum", kernel="gauss")),
    ]
    all_res = {"conv": conv, "cases": {}}
    for cname, fp, tmax in cases:
        d = json.load(open(fp))
        p = d["params"]
        print(f"\n=== 2. ZERO-DNS CLOSED: {cname} (Om={p['Omega']}, aS={p['alpha_S']}, aAll={p['alpha_all']}, aH={p['alpha_H']}, tmax={tmax}) ===", flush=True)
        res_c = {"dns": dict(E_W=d["E_W"], E_S=d["E_S"], P_W2D=d["P_W2D_frac"], P_Ww=d["P_Ww_frac"], P_WS=d["P_WS_frac"]), "closures": {}}
        for cl_nm, cl_kw in closures:
            # Skip redundant sweeping/gauss on intermediate aS2/aS4 to keep runtime ~5 min? Nah, each run is ~20s, 45 runs = 15 min;
            # Actually skip ER_g/SWP on Om20_aS2/aS4? Better: run all 5 on Om10, Om20_aS1, Om20_aS0p5, Om40, Om80, hypo4, and 3 on aS2/aS4/aAll0p5 (~39 runs -> ~13 min, or dt=0.05 Nphi=8 -> ~10 min)!
            if cname in ("Om20_aS2", "Om20_aS4", "Om20_aAll0p5") and cl_nm in ("EROT_g sum", "SWP gau sum"):
                continue
            r = rc.run_closed(kmax=d["kmax"], Omega=p["Omega"], kf=p["kf"], dk=p["dk"], kz_min=p["kz_min"],
                              eps=p["eps"], nu=p["nu"], nu_h=p["nu_h"], p_h=p["p_h"],
                              alpha_S=p["alpha_S"], alpha_all=p["alpha_all"],
                              alpha_H=p["alpha_H"], k_hypo=p.get("k_hypo", 3.5),
                              Nphi=8, dt=0.04, tmax=tmax, verbose=False, **cl_kw)
            res_c["closures"][cl_nm] = summarize(cl_nm, r, d)
        all_res["cases"][cname] = res_c
    out_fp = os.path.join(DATA, "closed_suite_results.json")
    with open(out_fp, "w") as f:
        json.dump(all_res, f, indent=1)
    print(f"\nSaved {out_fp} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
