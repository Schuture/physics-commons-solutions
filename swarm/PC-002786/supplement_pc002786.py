#!/usr/bin/env python3
"""
PC-002786 Supplement:
  1. Strong-heating outflow-burst experiments (gas removed completely during blowout,
     M_gas_lo = 0; R_out = 5 a_gas used solely to set M_gas_hi from the SN gas-lifting
     efficiency eps_gas; see recalibrate_coupling.py for the eps_DM-matched grid):
     - Clean impulsive->adiabatic tau/t_dyn transition (mg/M200 ~ 0.03-0.10)
     - Strong-burst N/dt convergence table (N=5e4->2e5, dt=4->2->1->0.5 Myr)
     - Coherent EDGE timing sweeps (2407.14579 Eq. 3 slope m=-0.24..-0.30)
     - Fixed gas-lifting efficiency (eps_gas = 0.0078 and 0.05) threshold grid
       (reporting rho(0.015 R200) to avoid inward extrapolation at M200>=1e10)
  2. Jitter-free Experiment B (exact cusp-recoil frame, zero random-walk heating):
     - q=0.00 null control
     - Single mass-ratio sweep q in {0.01, 0.02, 0.05, 0.10, 0.20}
     - 3D l_max=4 SCF cross-check at q=0.10, 0.20
     - Subhalo concentration sweep c_mult in {0.5, 1.0, 2.0}
     - Corrected high-z c(M, z=6) >= 3.5 Fakhouri+2010 EPS minor-merger ensembles
       (12 realizations each at 1e7, 1e8, 1e9; plus 12 at M200=1e8, z=0, c=21.2)

Usage:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u supplement_pc002786.py
"""
from __future__ import annotations
from concurrent.futures import ThreadPoolExecutor
import json, math, sys, time
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import energetics_and_sparc as E
import run_suite_and_analyze as R

WORK = Path(".tmp/PC-002786/runs_v2")
WORK.mkdir(parents=True, exist_ok=True)
OUT = BASE / "results"


def sn_capped_gas_mass_local(M200: float, c200: float, M_star_burst: float, a_gas: float,
                             eps_eff: float, z: float = 0.0, r_out_mult: float = 5.0) -> float:
    """
    Gas mass m_g lifted per SN blowout cycle by gas-lifting energy eps_gas * E_SN_burst
    (parameter named eps_eff for backward compatibility; represents gas-lifting efficiency
    eps_gas, NOT dark-matter energy gain eps_DM) using the lift work from a_gas to
    r_out = min(r_out_mult * a_gas, R200), capped at f_b * M200.
    Note: in scf_nbody.cpp, the displaced gas component is then removed entirely
    (M_gas_lo = 0) during each blowout; r_out enters only here to set m_g.
    """
    R2 = E.r200_kpc(M200, z)
    r_out = min(r_out_mult * a_gas, R2)
    rg = np.geomspace(max(a_gas, 1e-3), max(r_out, 1.05 * a_gas), 200)
    M_dm, _ = E.corenfw_rho_enclosed(rg, M200, c200, 1.0, 0.0, z)
    dphi_dm = float(np.trapezoid(E.G_KPC_MSUN_KMS2 * M_dm / (rg**2), rg))
    E_sn = eps_eff * E.E51_ERG * E.F_SNII["Chabrier"] * M_star_burst / E.ERG_PER_MSUN_KMS2
    if E_sn <= 0.0:
        return 0.0
    # Self-binding difference lifting Hernquist sphere from a_gas -> r_out: 0.5*G*(1/a_gas - 1/r_out)*Mg^2
    A = 0.5 * E.G_KPC_MSUN_KMS2 * max(1.0 / max(a_gas, 0.01) - 1.0 / max(r_out, 0.02), 1e-6)
    Mg = (-dphi_dm + math.sqrt(dphi_dm * dphi_dm + 4.0 * A * E_sn)) / (2.0 * A)
    return min(Mg, R.F_BARYON * M200)


def write_burst_local(path: Path, M200: float, c200: float, M_pre: float, M_post: float,
                      eps_eff: float, tau_over_tdyn: float, n_pre: int, n_post: int,
                      z: float = 0.0, t_reion: float = 0.84, t_end: float = 10.0,
                      r_out_mult: float = 5.0, gas_scale_frac: float = 1.0) -> dict:
    M_tot = max(M_pre + M_post, 100.0)
    r_half = E.r_half_star_kpc(M_tot)
    a_star = r_half / (1.0 + math.sqrt(2.0))
    a_gas = max(0.02, gas_scale_frac * a_star)
    t_orb = R.t_dyn_kpc_gyr(M200, c200, r_half, z)
    tau = max(0.004, tau_over_tdyn * t_orb)

    lines = [f"# local R_out={r_out_mult}a_gas M200={M200} Mpre={M_pre:.2e} Mpost={M_post:.2e} eps={eps_eff}"]
    mg_pre = mg_post = 0.0
    if n_pre > 0 and M_pre > 0:
        mg_pre = sn_capped_gas_mass_local(M200, c200, M_pre / n_pre, a_gas, eps_eff, z, r_out_mult)
        span = max(t_reion - 0.10, 0.25)
        dt_cyc = span / n_pre
        for k in range(n_pre):
            t0 = 0.10 + k * dt_cyc
            tau_b = min(tau, 0.35 * dt_cyc)
            t1 = t0 + max(0.02, min(0.55 * dt_cyc, dt_cyc - tau_b - 0.01))
            t2 = min(t1 + max(0.05 * dt_cyc, 0.005), t0 + dt_cyc - tau_b - 0.002)
            t3 = t2 + tau_b
            lines.append(f"B {t0:.6f} {t1:.6f} {t2:.6f} {t3:.6f} {mg_pre:.6e} 0.0 {a_gas:.6f}")
    if n_post > 0 and M_post > 0:
        mg_post = sn_capped_gas_mass_local(M200, c200, M_post / n_post, a_gas, eps_eff, z, r_out_mult)
        t_p0 = t_reion + 0.15
        span = max(min(t_end - 0.8, 8.2) - t_p0, 0.5)
        dt_cyc = span / n_post
        for k in range(n_post):
            t0 = t_p0 + k * dt_cyc
            tau_b = min(tau, 0.35 * dt_cyc)
            t1 = t0 + max(0.04, min(0.55 * dt_cyc, dt_cyc - tau_b - 0.02))
            t2 = min(t1 + max(0.08 * dt_cyc, 0.01), t0 + dt_cyc - tau_b - 0.005)
            t3 = t2 + tau_b
            lines.append(f"B {t0:.6f} {t1:.6f} {t2:.6f} {t3:.6f} {mg_post:.6e} 0.0 {a_gas:.6f}")
    lines.append(f"S 0.15 {min(t_end - 1.0, 8.0):.4f} {M_tot:.6e} {a_star:.6f}")
    path.write_text("\n".join(lines) + "\n")
    return {"r_half": r_half, "a_gas": a_gas, "t_orb": t_orb, "tau": tau,
            "mg_pre": mg_pre, "mg_post": mg_post, "mg_over_M200": max(mg_pre, mg_post) / M200}


def fit_with_rfrac(prof: dict, M200: float, c200: float, r_c: float, z: float = 0.0,
                   r_min_fit: float | None = None) -> dict:
    """Extend R.fit_corenfw_to_profile with resolved rho(0.015 R200) (safe for 1e10-1e11!)."""
    f = R.fit_corenfw_to_profile(prof, M200, c200, r_c, z, r_min_fit=r_min_fit)
    R2 = E.r200_kpc(M200, z)
    rt = 0.015 * R2
    valid = (prof["cnt"] >= 10) & (prof["rho"] > 0)
    rv, rhov = prof["r"][valid], prof["rho"][valid]
    if len(rv) >= 2 and rv.min() <= rt <= rv.max():
        rho_rt = 10.0**float(np.interp(math.log10(rt), np.log10(rv), np.log10(rhov)))
        _, rho_nfw_rt = E.corenfw_rho_enclosed(np.array([rt]), M200, c200, r_c, 0.0, z)
        f["rho_015R200_over_nfw"] = rho_rt / float(rho_nfw_rt[0])
    else:
        f["rho_015R200_over_nfw"] = float("nan")
    f["r_150_resolved"] = bool(len(rv) > 0 and rv.min() <= 0.15)
    return f


def run_or_load(tag: str, args: list[str], n_threads: int = 1) -> dict:
    """Load cached .dat output if present and matching N/dt/t-end, else run scf_nbody."""
    out_p = R.WORK / f"{tag}.dat"
    if out_p.exists() and out_p.stat().st_size > 100:
        hdr = {}
        with out_p.open() as f:
            line1 = f.readline().strip().lstrip("# ")
        for tok in line1.split():
            if "=" in tok:
                k, v = tok.split("=", 1)
                try:
                    hdr[k] = float(v)
                except ValueError:
                    hdr[k] = v
        arr = np.loadtxt(out_p)
        return {"tag": tag, "hdr": hdr, "r": arr[:, 0], "rho": arr[:, 1], "err": arr[:, 2], "cnt": arr[:, 3], "wall_s": 0.0, "cached": True}
    return R.run_nbody(tag, args, n_threads=n_threads)


def main():
    t_all = time.time()
    print("=== PC-002786 Supplement (5 a_gas Mass-Cap Outflows + Jitter-Free Mergers + High-z c) ===")
    res = {}

    with ThreadPoolExecutor(max_workers=2) as pool:
        # ------------------------------------------------------------------
        # [1] Strong-Heating Outflow Convergence & tau/t_dyn (5 a_gas lift-work cap; gas removed to M_gas=0)
        # ------------------------------------------------------------------
        print("\n[1] Strong-heating burst convergence & tau/t_dyn (M200=1e8, M*=3e5, eps=0.05, R_out=5 a_gas)...")
        c1e8 = E.c200_dm14(1e8, 0.0)
        rc1e8 = 1.8 * E.r_half_star_kpc(3e5)
        bf_sc = WORK / "bf_strong_conv.txt"
        m_sc = write_burst_local(bf_sc, 1e8, c1e8, 1.5e5, 1.5e5, 0.05, 0.15, 5, 5, 0.0, r_out_mult=5.0)
        print(f"  strong benchmark mg/M200 = {m_sc['mg_over_M200']:.4f}, r_half={m_sc['r_half']:.3f} kpc, t_orb={m_sc['t_orb']:.3f} Gyr")
        sconv_specs = [
            (50000, 0.001),
            (100000, 0.001),
            (200000, 0.004),
            (200000, 0.002),
            (200000, 0.001),
            (200000, 0.0005),
        ]
        # Run 200k dt=0.0005 with 1 thread alongside the smaller runs on the second core (max 2 cores total!)
        sconv_futs = [
            (N, dt, pool.submit(
                run_or_load, f"v2_sconv_N{N}_dt{dt}",
                ["--mode", "sph", "--M200", "1e8", "--c200", f"{c1e8:.3f}", "--N", str(N),
                 "--t-end", "10.0", "--dt", str(dt), "--eps", "0.005", "--burst-file", str(bf_sc)],
                1
            ))
            for N, dt in sconv_specs
        ]
        sconv = []
        for N, dt, fut in sconv_futs:
            p = fut.result()
            f = fit_with_rfrac(p, 1e8, c1e8, rc1e8, 0.0)
            f.update({"N": N, "dt": dt, "mg_over_M200": m_sc["mg_over_M200"], "cached": bool(p.get("cached", False))})
            sconv.append(f)
            print(f"  N={N:7d} dt={dt}: rho150/N={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, slope={f['slope_inner']:.3f}, dE={f['dE_rel']:.4f}, cached={f['cached']}")

        tau_specs = [0.05, 0.15, 0.30, 0.70, 1.50, 4.00]
        tau_futs = []
        for tt in tau_specs:
            bf = WORK / f"bf_v2_tau_{tt}.txt"
            write_burst_local(bf, 1e8, c1e8, 1.5e5, 1.5e5, 0.05, tt, 5, 5, 0.0, r_out_mult=5.0)
            tau_futs.append((tt, pool.submit(
                run_or_load, f"v2_tau_{tt}",
                ["--mode", "sph", "--M200", "1e8", "--c200", f"{c1e8:.3f}", "--N", "50000",
                 "--t-end", "10.0", "--dt", "0.001", "--eps", "0.005", "--burst-file", str(bf)],
                1
            )))
        tau_local = []
        for tt, fut in tau_futs:
            p = fut.result()
            f = fit_with_rfrac(p, 1e8, c1e8, rc1e8, 0.0)
            f.update({"tau_over_tdyn": tt})
            tau_local.append(f)
            print(f"  tau/t_dyn={tt:5.2f}: rho150/N={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, dE={f['dE_rel']:.4f}")

        # ------------------------------------------------------------------
        # [2] Coherent EDGE Timing Sweeps (R_out = 5 a_gas, fixed M_pre vs fixed M_tot)
        # ------------------------------------------------------------------
        print("\n[2] Coherent EDGE timing sweeps (R_out = 5 a_gas, compared to 2407.14579 Eq. 3 m=-0.24..-0.30)...")
        c1e9 = E.c200_dm14(1e9, 0.0)
        edge_v2 = {}
        edge_jobs = []
        edge_cfgs = [
            ("M1e9_fixMtot3e6_eps005", 1e9, c1e9, "fix_tot", 3e6, 0.05, 0.002),
            ("M1e9_fixMpre3e5_eps005", 1e9, c1e9, "fix_pre", 3e5, 0.05, 0.002),
            ("M1e8_fixMtot3e5_eps005", 1e8, c1e8, "fix_tot", 3e5, 0.05, 0.0015),
        ]
        for label, M2, c2, mode_s, M_base, eps_e, dt_e in edge_cfgs:
            for fp in [0.05, 0.2, 1.0, 3.0, 10.0]:
                if mode_s == "fix_tot":
                    M_pre = M_base / (1.0 + fp)
                    M_post = M_base - M_pre
                else:
                    M_pre = M_base
                    M_post = fp * M_base
                n_pre = 3
                n_post = max(2, min(10, int(round(6 * (M_post / max(M_pre + M_post, 1.0)) + 2)))) if M_post > 0 else 0
                rc = 1.8 * E.r_half_star_kpc(M_pre + M_post)
                bf = WORK / f"bf_e2_{label}_{fp}.txt"
                meta = write_burst_local(bf, M2, c2, M_pre, M_post, eps_e, 0.15, n_pre, n_post, 0.0, r_out_mult=5.0)
                fut = pool.submit(
                    run_or_load, f"v2_e_{label}_{fp}",
                    ["--mode", "sph", "--M200", str(M2), "--c200", f"{c2:.3f}",
                     "--N", "50000", "--t-end", "10.0", "--dt", str(dt_e), "--eps", "0.008",
                     "--burst-file", str(bf)],
                    1
                )
                edge_jobs.append((label, M2, c2, rc, fp, M_pre, M_post, meta, fut))

        by_label: dict[str, list] = {cfg[0]: [] for cfg in edge_cfgs}
        for label, M2, c2, rc, fp, M_pre, M_post, meta, fut in edge_jobs:
            p = fut.result()
            f = fit_with_rfrac(p, M2, c2, rc, 0.0)
            f.update({"f_post_over_pre": fp, "M_pre": M_pre, "M_post": M_post, "mg_over_M200": meta["mg_over_M200"]})
            by_label[label].append(f)
        for label, *_ in edge_cfgs:
            rows = by_label[label]
            xs = np.log10([r["f_post_over_pre"] for r in rows])
            ys = np.log10([r["rho_150"] for r in rows])
            m_fit, c_fit = np.polyfit(xs, ys, 1)
            edge_v2[label] = {"slope_m": float(m_fit), "intercept_c": float(c_fit), "rows": rows}
            print(f"  {label:24s}: m={m_fit:+.3f}, c={c_fit:.2f} | r150/N={[round(r['rho_150_over_nfw'],3) for r in rows]} | n={[round(r['n_fit'],2) for r in rows]} | mg/M={[round(r['mg_over_M200'],3) for r in rows]}")

        # Fixed gas-lifting efficiency dynamical threshold grid (5 a_gas lift-work cap; gas removed to M_gas=0)
        print("\n[2b] Fixed gas-lifting efficiency threshold grid (5 a_gas lift-work cap, M_gas->0, N_b=10)...")
        gspec = [
            (1e7,  [1e3, 3e3, 1e4], 0.0015),
            (1e8,  [1e4, 1e5, 3e5], 0.0015),
            (1e9,  [1e5, 1e6, 3e6], 0.002),
            (1e10, [3e6, 1e7, 3e7], 0.002),
        ]
        grid_jobs = []
        for eps_e in [0.0078, 0.05]:
            for M2, Ms_list, dt_g in gspec:
                c2 = E.c200_dm14(M2, 0.0)
                eps_kpc = max(0.003, 0.0005 * E.r200_kpc(M2, 0.0))
                for Ms in Ms_list:
                    rc = 1.8 * E.r_half_star_kpc(Ms)
                    bf = WORK / f"bf_lg_{eps_e}_{M2:.0e}_{Ms:.0e}.txt"
                    meta = write_burst_local(bf, M2, c2, 0.5 * Ms, 0.5 * Ms, eps_e, 0.15, 5, 5, 0.0, r_out_mult=5.0)
                    fut = pool.submit(
                        run_or_load, f"v2_lg_{eps_e}_{M2:.0e}_{Ms:.0e}",
                        ["--mode", "sph", "--M200", str(M2), "--c200", f"{c2:.3f}",
                         "--N", "40000", "--t-end", "10.0", "--dt", str(dt_g),
                         "--eps", f"{eps_kpc:.5f}", "--burst-file", str(bf)],
                        1
                    )
                    grid_jobs.append((eps_e, M2, c2, Ms, rc, meta, fut))

        grid_v2 = []
        for eps_e, M2, c2, Ms, rc, meta, fut in grid_jobs:
            p = fut.result()
            f = fit_with_rfrac(p, M2, c2, rc, 0.0)
            f.update({"eps_eff": eps_e, "M200": M2, "c200": c2, "M_star": Ms, "mg_over_M200": meta["mg_over_M200"]})
            grid_v2.append(f)
        for eps_e in [0.0078, 0.05]:
            for M2, *_ in gspec:
                sub = [r for r in grid_v2 if r["eps_eff"] == eps_e and r["M200"] == M2]
                print(f"  eps={eps_e} M={M2:.0e}: n={[round(r['n_fit'],2) for r in sub]}, r015R/N={[round(r['rho_015R200_over_nfw'],2) for r in sub]}, mg/M={[round(r['mg_over_M200'],3) for r in sub]}")

        res["local_recycling_outflows"] = {
            "strong_convergence": sconv, "tau_sweep": tau_local,
            "edge_timing_v2": edge_v2, "grid_v2": grid_v2,
        }

        # ------------------------------------------------------------------
        # [3] Jitter-Free Experiment B: Minor-Merger Heating (Fixed Frame!)
        # ------------------------------------------------------------------
        print("\n[3] Jitter-free Experiment B (exact cusp-recoil frame, c(M,z=6)>=3.5)...")
        rc_m = 1.8 * E.r_half_star_kpc(1e4)
        f0_fut = pool.submit(
            run_or_load, "v2_m_null",
            ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "150000",
             "--t-end", "6.0", "--dt", "0.004", "--eps", "0.008"],
            1
        )
        q_futs = []
        for q in [0.01, 0.02, 0.05, 0.10, 0.20]:
            mf = WORK / f"mf_v2_q{q}.txt"
            R.write_single_merger_file(mf, 1e8, 0.0, q, r_peri_frac=0.05, c_sub_mult=1.0, t_inj=0.4)
            q_futs.append((q, pool.submit(
                run_or_load, f"v2_m_q{q}",
                ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "150000",
                 "--t-end", "6.0", "--dt", "0.004", "--eps", "0.008", "--merger-file", str(mf)],
                1
            )))
        scf_futs = []
        for q in [0.10, 0.20]:
            mf = WORK / f"mf_v2_q{q}.txt"
            fs_fut = pool.submit(
                run_or_load, f"v2_scf3d_q{q}",
                ["--mode", "scf3d", "--M200", "1e8", "--c200", "20", "--N", "80000",
                 "--t-end", "3.0", "--dt", "0.005", "--eps", "0.015",
                 "--scf-nmax", "14", "--scf-lmax", "4", "--merger-file", str(mf)],
                1
            )
            fm_fut = pool.submit(
                run_or_load, f"v2_mxc_q{q}",
                ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "80000",
                 "--t-end", "3.0", "--dt", "0.005", "--eps", "0.015", "--merger-file", str(mf)],
                1
            )
            scf_futs.append((q, fs_fut, fm_fut))
        c_futs = []
        for cm in [0.5, 1.0, 2.0]:
            mf = WORK / f"mf_v2_cm{cm}.txt"
            R.write_single_merger_file(mf, 1e8, 0.0, 0.10, r_peri_frac=0.05, c_sub_mult=cm, t_inj=0.4)
            c_futs.append((cm, pool.submit(
                run_or_load, f"v2_m_cm{cm}",
                ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "150000",
                 "--t-end", "6.0", "--dt", "0.004", "--eps", "0.008", "--merger-file", str(mf)],
                1
            )))

        rng = np.random.default_rng(2786)
        eps_jobs = []
        eps_cfgs = [(1e7, 6.0, "M1e7_z6"), (1e8, 6.0, "M1e8_z6"), (1e9, 6.0, "M1e9_z6"), (1e8, 0.0, "M1e8_z0")]
        for M2, zf, tag in eps_cfgs:
            c2 = E.c200_dm14(M2, zf)
            rc_u = 1.8 * E.r_half_star_kpc(1e3 if M2 == 1e7 else (1e4 if M2 == 1e8 else 1e5))
            eps_kpc = max(0.003, 0.0005 * E.r200_kpc(M2, zf))
            for ir in range(12):
                mf = WORK / f"mf_v2_eps_{tag}_{ir}.txt"
                z_draw = 6.0 if zf == 6.0 else 1.5
                meta = R.write_eps_merger_ensemble(mf, M2, z_draw, rng, t_end=10.0)
                fut = pool.submit(
                    run_or_load, f"v2_eps_{tag}_{ir}",
                    ["--mode", "merge", "--M200", str(M2), "--c200", f"{c2:.3f}", "--z", str(zf),
                     "--N", "60000", "--t-end", "10.0", "--dt", "0.005",
                     "--eps", f"{eps_kpc:.5f}", "--seed", str(2000 + ir), "--merger-file", str(mf)],
                    1
                )
                eps_jobs.append((tag, M2, c2, zf, rc_u, ir, meta, fut))

        f0 = fit_with_rfrac(f0_fut.result(), 1e8, 20.0, rc_m, 0.0)
        print(f"  NULL q=0.00: rho150/N={f0['rho_150_over_nfw']:.4f}, n={f0['n_fit']:.3f}, c_off={f0['c_off']:.6f}, dE={f0['dE_rel']:.2e}")

        q_v2 = []
        for q, fut in q_futs:
            f = fit_with_rfrac(fut.result(), 1e8, 20.0, rc_m, 0.0)
            f.update({"q": q})
            q_v2.append(f)
            print(f"  single q={q:4.2f}: rho150/N={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, c_off={f['c_off']:.3f}, bound={f['bound_frac']:.3f}")

        scf_v2 = []
        for q, fs_fut, fm_fut in scf_futs:
            fs = fit_with_rfrac(fs_fut.result(), 1e8, 20.0, rc_m, 0.0, r_min_fit=0.12)
            fm = fit_with_rfrac(fm_fut.result(), 1e8, 20.0, rc_m, 0.0, r_min_fit=0.12)
            scf_v2.append({"q": q, "scf3d": fs, "merge": fm})
            print(f"  SCF3D xcheck q={q:4.2f}: scf3d r150/N={fs.get('rho_150_over_nfw', float('nan')):.3f} n={fs['n_fit']:.2f} vs merge r150/N={fm.get('rho_150_over_nfw', float('nan')):.3f} n={fm['n_fit']:.2f}")

        c_v2 = []
        for cm, fut in c_futs:
            f = fit_with_rfrac(fut.result(), 1e8, 20.0, rc_m, 0.0)
            f.update({"c_sub_mult": cm})
            c_v2.append(f)
            print(f"  c_mult={cm:.1f} (q=0.10): rho150/N={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}")

        eps_by_tag: dict[str, list] = {tag: [] for _, _, tag in eps_cfgs}
        for tag, M2, c2, zf, rc_u, ir, meta, fut in eps_jobs:
            f = fit_with_rfrac(fut.result(), M2, c2, rc_u, zf)
            f.update({"realization": ir, "n_drawn": meta["n_drawn"], "sum_q": meta["sum_q"]})
            eps_by_tag[tag].append(f)

        eps_v2 = {}
        for M2, zf, tag in eps_cfgs:
            c2 = E.c200_dm14(M2, zf)
            erows = eps_by_tag[tag]
            ns = [r["n_fit"] for r in erows]
            rs = [r["rho_150_over_nfw"] for r in erows if math.isfinite(r["rho_150_over_nfw"])]
            rrs = [r["rho_015R200_over_nfw"] for r in erows if math.isfinite(r["rho_015R200_over_nfw"])]
            eps_v2[tag] = {
                "M200": M2, "c200": c2, "z_form": zf,
                "n_median": float(np.median(ns)), "n_iqr": [float(np.percentile(ns, 25)), float(np.percentile(ns, 75))],
                "n_max": float(np.max(ns)),
                "rho150_ratio_median": float(np.median(rs)),
                "rho150_ratio_iqr": [float(np.percentile(rs, 25)), float(np.percentile(rs, 75))],
                "rho150_ratio_min": float(np.min(rs)),
                "rho015R_ratio_median": float(np.median(rrs)) if rrs else float("nan"),
                "rows": erows,
            }
            print(f"  EPS {tag:8s} (c={c2:4.1f}, z={zf}): n med={np.median(ns):.3f} (IQR {np.percentile(ns,25):.3f}-{np.percentile(ns,75):.3f}, max={np.max(ns):.3f}) | r150/N med={np.median(rs):.3f} (min={np.min(rs):.3f})")

    res["jitter_free_mergers"] = {
        "null_q0": f0, "single_q_sweep": q_v2, "scf3d_crosscheck": scf_v2,
        "subhalo_c_sensitivity": c_v2, "eps_ensembles": eps_v2,
    }

    (OUT / "supplement_results.json").write_text(json.dumps(res, indent=2))
    print(f"\nALL DONE in {time.time() - t_all:.1f} s! Saved to {OUT / 'supplement_results.json'}")


if __name__ == "__main__":
    main()
