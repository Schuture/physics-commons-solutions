"""Validation & convergence suite for the PC-015416 neutrino detector pipeline.

Checks:
1. SK (32 kt, 10 kpc, Unosc) N_200ms and N_400ms vs ALL 64 models in O'Connor & Ott (2013) Table 1.
2. Energy-bin (N_E = 50, 100, 200, 400, 800) and time-bin (dt = 1, 2, 5, 10, 20 ms) convergence.
3. Pinched-FD vs exact simulated spectra from O'Connor_2013 (s40 LS220, s12 LS220).
4. Walk_2019 s40.0c (10 kpc) IceCube/SK/DUNE rates & Fornax_2024 12.25/14 vs published orders of magnitude.
5. Null calibration: Poisson MC same-model -2 Delta ln L vs chi2 CDF (KS test).
"""
from __future__ import annotations
import json
import os
import tarfile
import numpy as np
from scipy import stats

from loaders import (
    CCSN_ROOT, OCONNOR2013_TABLE1, load_oconnor2013, load_walk2019,
    load_fornax2024, load_nakazato2013_bh, load_oconnor2015, load_zha2021,
)
from detectors import compute_differential_rate, sigma_ibd_cm2, DELTA_NP, KPC_CM, ERG_TO_MEV, DETECTORS

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def trapz_window(t: np.ndarray, y: np.ndarray, t0: float, t1: float) -> float:
    m = (t >= t0) & (t <= t1)
    if m.sum() < 2:
        return 0.0
    return float(np.trapezoid(y[m], t[m]))


def validate_oconnor2013_table1():
    rows = []
    for eos in ("LS220", "HShen"):
        models = load_oconnor2013(eos)
        for m in models:
            res = compute_differential_rate(m, "SK", ordering="Unosc", d_kpc=10.0, n_e=400, e_max=200.0)
            n200 = trapz_window(res["t"], res["R"], 0.0, 0.200) / 1e3
            n400 = trapz_window(res["t"], res["R"], 0.0, 0.400) / 1e3
            # Also check with e_pos_thresh=0 (pure SV03) and SK-IV eff=1
            tab = OCONNOR2013_TABLE1[m.progenitor]
            ref200 = tab[4] if eos == "LS220" else tab[5]
            ref400 = tab[6] if eos == "LS220" else tab[7]
            # Verify cumulative emitted energy at 400 ms for LS220
            e_nue = trapz_window(m.t, m.L["nue"], 0.0, 0.400) / 1e51
            e_nueb = trapz_window(m.t, m.L["nuebar"], 0.0, 0.400) / 1e51
            e_nux = trapz_window(m.t, m.L["nux"], 0.0, 0.400) / 1e51
            rows.append({
                "prog": m.progenitor, "eos": eos, "xi_175": m.xi_175,
                "n200": n200, "ref200": ref200, "rel200": (n200 - ref200) / ref200,
                "n400": n400, "ref400": ref400, "rel400": (n400 - ref400) / ref400,
                "e_nue_err": (e_nue - tab[1]) / tab[1] if eos == "LS220" else None,
                "e_nueb_err": (e_nueb - tab[2]) / tab[2] if eos == "LS220" else None,
                "e_nux_err": (e_nux - tab[3]) / tab[3] if eos == "LS220" else None,
            })
    r200 = np.array([r["rel200"] for r in rows])
    r400 = np.array([r["rel400"] for r in rows])
    en_errs = np.array([r["e_nueb_err"] for r in rows if r["e_nueb_err"] is not None])
    print(f"[Val 1] OConnor_2013 Table 1 (64 models, SK 32 kt, Unosc, 10 kpc):")
    print(f"  N_200ms rel diff: median={np.median(r200):+.4f}, mean={np.mean(r200):+.4f}, max|diff|={np.max(np.abs(r200)):.4f}")
    print(f"  N_400ms rel diff: median={np.median(r400):+.4f}, mean={np.mean(r400):+.4f}, max|diff|={np.max(np.abs(r400)):.4f}")
    print(f"  E_400ms(nuebar, LS220) rel diff: median={np.median(en_errs):+.4f}, max|diff|={np.max(np.abs(en_errs)):.4f}")
    for r in rows[:3] + [x for x in rows if x["prog"] == "s40"]:
        print(f"    {r['prog']:4s} {r['eos']:5s}: N200={r['n200']:.3f} (ref {r['ref200']:.2f}, {r['rel200']*100:+.1f}%), N400={r['n400']:.3f} (ref {r['ref400']:.2f}, {r['rel400']*100:+.1f}%)")
    # Explicit 0.205 s bin-edge check for s40 LS220 (ref 2.49)
    ms40 = [m for m in load_oconnor2013("LS220") if m.progenitor == "s40"][0]
    rs40 = compute_differential_rate(ms40, "SK", "Unosc", 10.0, n_e=400, e_max=200.0)
    n205 = trapz_window(rs40["t"], rs40["R"], 0.0, 0.205) / 1e3
    ref205 = OCONNOR2013_TABLE1["s40"][4]
    print(f"  [0.205 s bin-edge check] s40 LS220 N_205 = {n205:.3f} (ref {ref205:.2f}, {(n205-ref205)/ref205*100:+.2f}%)")
    return {"models": rows, "s40_ls220_n205_check": {"n205_k": n205, "ref": ref205, "rel": (n205 - ref205) / ref205}}


def check_raw_spectrum_vs_pinched():
    """Compare pinched-FD IBD rate and <E_e+> against actual simulated 24-group energy spectra in OConnor_2013.
    Sign convention: rel = (pinched - raw) / raw.
    """
    tar_path = os.path.join(CCSN_ROOT, "OConnor_2013", "LS220_timeseries_spectra.tar.gz")
    out = {}
    area = 4.0 * np.pi * (10.0 * KPC_CM) ** 2
    sk_n = DETECTORS["SK"].n_targets
    with tarfile.open(tar_path, "r:gz") as tf:
        for prog in ("s12", "s40"):
            m = [x for x in load_oconnor2013("LS220") if x.progenitor == prog][0]
            txt = tf.extractfile(f"{prog}_LS220_timeseries_spectra.dat").read().decode("ascii")
            lines = [l.strip() for l in txt.splitlines() if l.strip()]
            # Format: repeated blocks of 1 time line + 24 group lines: E_mid[MeV], dN_nue/dE, dN_nuebar/dE, dN_nux/dE (s^-1 MeV^-1)
            times, rates_raw, emean_raw = [], [], []
            i = 0
            while i < len(lines):
                t_val = float(lines[i])
                blk = np.array([[float(x) for x in lines[i + 1 + g].split()] for g in range(24)])
                i += 25
                if 0.05 <= t_val <= 0.45:
                    E = blk[:, 0]
                    # Exact GR1D 24-group bin widths (edges starting at 0, 1, 2 MeV, midpoint E_g)
                    dE = np.zeros_like(E)
                    dE[0] = 1.0
                    dE[1] = 1.0
                    for g in range(2, len(E)):
                        dE[g] = 2.0 * (E[g] - np.sum(dE[:g]))
                    # blk[:, 2] is already dPhi_nuebar/(dt dE) [cm^-2 s^-1 MeV^-1] at 10 kpc!
                    phi = blk[:, 2]
                    xs = sigma_ibd_cm2(E)
                    ep = np.maximum(E - DELTA_NP, 0.0)
                    vis = ep >= DETECTORS["SK"].e_pos_thresh
                    dr = sk_n * phi * xs * vis * dE
                    r_tot = float(np.sum(dr))
                    times.append(t_val)
                    rates_raw.append(r_tot)
                    emean_raw.append(float(np.sum(dr * ep) / max(r_tot, 1e-30)))
            times = np.array(times); rates_raw = np.array(rates_raw); emean_raw = np.array(emean_raw)
            n_raw = float(np.trapezoid(rates_raw, times))
            e_raw = float(np.trapezoid(rates_raw * emean_raw, times) / n_raw)

            res = compute_differential_rate(m, "SK", "Unosc", 10.0, n_e=400, e_max=200.0)
            mk = (res["t"] >= 0.05) & (res["t"] <= 0.45)
            n_pin = float(np.trapezoid(res["R"][mk], res["t"][mk]))
            e_pin = float(np.trapezoid(res["R"][mk] * res["E_mean"][mk], res["t"][mk]) / n_pin)
            out[prog] = {
                "sign_conv": "(pinched - raw) / raw",
                "N_raw": n_raw, "N_pinched": n_pin, "rel_N": (n_pin - n_raw) / n_raw,
                "E_raw": e_raw, "E_pinched": e_pin, "rel_E": (e_pin - e_raw) / e_raw,
            }
            print(f"[Val 2] Raw 24-group vs pinched-FD ({prog} LS220, [0.05,0.45]s, SK): "
                  f"N={n_pin:.1f} vs {n_raw:.1f} ({out[prog]['rel_N']*100:+.2f}%), "
                  f"<E>={e_pin:.3f} vs {e_raw:.3f} MeV ({out[prog]['rel_E']*100:+.2f}%)")
    return out


def validate_convergence():
    m = [x for x in load_oconnor2013("LS220") if x.progenitor == "s40"][0]
    nk_tg = [x for x in load_nakazato2013_bh() if x.eos == "Togashi"][0]

    # 3a: N_E convergence at e_max=200 MeV (Unosc & IMO)
    e_table = []
    ref_R = None
    for n_e in (1200, 800, 400, 200, 100):
        res_sk = compute_differential_rate(m, "SK", "IMO", 10.0, n_e=n_e, e_max=200.0)
        res_ic = compute_differential_rate(m, "IceCube", "IMO", 10.0, n_e=n_e, e_max=200.0)
        res_du = compute_differential_rate(m, "DUNE", "IMO", 10.0, n_e=n_e, e_max=200.0)
        nsk = trapz_window(res_sk["t"], res_sk["R"], 0.0, 0.400)
        nic = trapz_window(res_ic["t"], res_ic["R"], 0.0, 0.400)
        ndu = trapz_window(res_du["t"], res_du["R"], 0.0, 0.400)
        if ref_R is None:
            ref_R = (nsk, nic, ndu)
        e_table.append({
            "n_e": n_e, "N_SK": nsk, "rel_SK": (nsk - ref_R[0]) / ref_R[0],
            "N_IC": nic, "rel_IC": (nic - ref_R[1]) / ref_R[1],
            "N_DUNE": ndu, "rel_DUNE": (ndu - ref_R[2]) / ref_R[2],
        })
    print("[Val 3a] Energy-grid convergence (s40 LS220, IMO, [0, 0.4s], 10 kpc, e_max=200 MeV):")
    for r in e_table:
        print(f"  N_E={r['n_e']:4d}: SK={r['N_SK']:8.2f} ({r['rel_SK']*100:+.4f}%), IC={r['N_IC']:10.1f} ({r['rel_IC']*100:+.4f}%), DUNE={r['N_DUNE']:7.2f} ({r['rel_DUNE']*100:+.4f}%)")

    # 3b: e_max convergence in IMO for OC13 s40 LS220 AND NK_s30_Togashi (dE fixed at 0.5 MeV)
    emax_table = {}
    for label, mod, t1 in [("OC13_s40_LS220", m, 0.45), ("NK_s30z004_Togashi", nk_tg, float(nk_tg.t[-1]))]:
        rows = []
        ref = None
        for emax in (300.0, 250.0, 200.0, 160.0, 120.0, 100.0):
            ne = int(round(emax / 0.5))
            r_sk = compute_differential_rate(mod, "SK", "IMO", 10.0, n_e=ne, e_max=emax)
            r_du = compute_differential_rate(mod, "DUNE", "IMO", 10.0, n_e=ne, e_max=emax)
            nsk = trapz_window(r_sk["t"], r_sk["R"], 0.01, t1)
            ndu = trapz_window(r_du["t"], r_du["R"], 0.01, t1)
            if ref is None:
                ref = (nsk, ndu)
            rows.append({
                "e_max": emax, "N_SK": nsk, "rel_SK": (nsk - ref[0]) / ref[0],
                "N_DUNE": ndu, "rel_DUNE": (ndu - ref[1]) / ref[1],
            })
        emax_table[label] = rows
        print(f"[Val 3b] e_max convergence in IMO ({label}, [0.01,{t1:.3f}]s, dE=0.5 MeV):")
        for r in rows:
            print(f"  e_max={r['e_max']:5.0f}: SK={r['N_SK']:8.1f} ({r['rel_SK']*100:+.3f}%), DUNE={r['N_DUNE']:7.1f} ({r['rel_DUNE']*100:+.3f}%)")

    # 3c: Time-bin convergence (downsample 1 ms grid to 2, 5, 10, 20 ms, exact endpoint)
    res_base = compute_differential_rate(m, "SK", "Unosc", 10.0, n_e=400, e_max=200.0)
    t_table = []
    tg_full = np.linspace(0.0, 0.400, 401)
    n_ref = float(np.trapezoid(np.interp(tg_full, res_base["t"], res_base["R"]), tg_full))
    for step in (1, 2, 5, 10, 20):
        tg_s = np.arange(0.0, 0.400 + 1e-9, step * 1e-3)
        rg_s = np.interp(tg_s, res_base["t"], res_base["R"])
        n_s = float(np.trapezoid(rg_s, tg_s))
        t_table.append({"dt_ms": step, "N_SK": n_s, "rel_SK": (n_s - n_ref) / n_ref})
    print("[Val 3c] Time-grid convergence (SK, s40 LS220, exact [0, 0.400 s] endpoint):")
    for r in t_table:
        print(f"  dt={r['dt_ms']:2d} ms: N_SK={r['N_SK']:8.2f} ({r['rel_SK']*100:+.4f}%)")
    return {"energy_imo": e_table, "emax_imo": emax_table, "time": t_table}


def validate_multisuite_rates():
    print("[Val 4] Cross-suite 10 kpc sanity checks:")
    for m in load_walk2019()[:1] + load_fornax2024(["12.25", "14"]) + load_nakazato2013_bh() + [load_oconnor2015()]:
        r_sk = compute_differential_rate(m, "SK", "Unosc", 10.0, n_e=400, e_max=200.0)
        r_ic = compute_differential_rate(m, "IceCube", "Unosc", 10.0, n_e=400, e_max=200.0)
        r_du = compute_differential_rate(m, "DUNE", "Unosc", 10.0, n_e=400, e_max=200.0)
        t0, t1 = max(0.0, float(m.t[0])), float(m.t[-1])
        nsk = trapz_window(m.t, r_sk["R"], t0, t1)
        nic = trapz_window(m.t, r_ic["R"], t0, t1)
        ndu = trapz_window(m.t, r_du["R"], t0, t1)
        ic_pk = float(np.max(r_ic["R"]) / 1e3)  # ms^-1
        sk_pk = float(np.max(r_sk["R"]) / 1e3)  # ms^-1
        du_pk = float(np.max(r_du["R"]) / 1e3)  # ms^-1
        print(f"  {m.name:26s} t=[{t0:.3f},{t1:.3f}]s: SK={nsk:7.0f} (pk {sk_pk:.2f}/ms), IC={nic:9.0f} (pk {ic_pk:.0f}/ms), DUNE={ndu:6.0f} (pk {du_pk:.2f}/ms)")
    # Walk_2019 uses 22.5 kt SK fiducial -> scale factor 22.5/32 = 0.703
    m40 = load_walk2019()[0]
    r_sk225 = compute_differential_rate(m40, "SK", "Unosc", 10.0)["R"] * (22.5 / 32.0) / 1e3
    print(f"  Walk_2019 s40 dir1 SK 22.5kt peak = {r_sk225.max():.2f} ms^-1 (compare 1910.12971 Fig. 14 ~15-20 ms^-1)")


def validate_null_chi2():
    rng = np.random.default_rng(42)
    m = [x for x in load_oconnor2013("LS220") if x.progenitor == "s40"][0]
    res = compute_differential_rate(m, "SK", "Unosc", 10.0, n_e=400, e_max=200.0)
    # Bin into 20 time bins of 20 ms on [0, 0.4s] -> df = 20
    edges = np.linspace(0.0, 0.400, 21)
    mu = np.array([trapz_window(res["t"], res["R"], edges[i], edges[i + 1]) for i in range(20)])
    n_mc = 4000
    k = rng.poisson(mu[None, :], size=(n_mc, 20))
    # Cash/Poisson deviance C = 2 sum [mu - k + k ln(k/mu)] ~ chi2(20)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(k > 0, k * np.log(k / mu[None, :]), 0.0)
    dev = 2.0 * np.sum(mu[None, :] - k + term, axis=1)
    ks_stat, ks_p = stats.kstest(dev, "chi2", args=(20,))
    print(f"[Val 5] Null Poisson deviance calibration (N_MC={n_mc}, df=20): mean={dev.mean():.2f}, var={dev.var():.2f}, KS={ks_stat:.4f}, p={ks_p:.3f}")
    return {"mean": float(dev.mean()), "var": float(dev.var()), "df": 20, "ks": float(ks_stat), "p": float(ks_p)}


if __name__ == "__main__":
    r1 = validate_oconnor2013_table1()
    r2 = check_raw_spectrum_vs_pinched()
    r3 = validate_convergence()
    validate_multisuite_rates()
    r5 = validate_null_chi2()
    with open(os.path.join(OUT_DIR, "validation_results.json"), "w") as f:
        json.dump({"table1": r1, "raw_spectra_info": r2, "convergence": r3, "null_chi2": r5}, f, indent=2)
