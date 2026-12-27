#!/usr/bin/env python3
"""
PC-002786 Module 2/3: Full converged collisionless N-body suite orchestrating
C++/OpenMP `scf_nbody` (OMP_NUM_THREADS=2):
  1. Isolated 10 Gyr stability, N/dt convergence, exact-shell 2-body test, &
     numerical softening / Power-radius artifact sweep.
  2. Experiment A: SN-energy-capped outflow-burst suite across (M200, M*,
     M_{*,post}/M_{*,pre}, tau_burst/t_dyn, N_burst, gas-lifting efficiency eps_gas),
     fitted directly against Muni+2024 (EDGE, arXiv:2407.14579) Eq. (3) and coreNFW n.
     Note: each blowout removes the central Hernquist gas mass completely (M_gas_lo=0).
  3. Experiment B: Impulsive minor-merger heating suite (1:5..1:100 mass ratios,
     3D l_max=4 SCF cross-check, cusp-replenishment check, and 36-realization
     Fakhouri+2010 EPS stochastic merger ensembles across M200=1e7, 1e8, 1e9).

Usage:
  OMP_NUM_THREADS=2 python3 -u run_suite_and_analyze.py
"""
from __future__ import annotations
import json, math, os, subprocess, sys, time
from pathlib import Path
import numpy as np
from scipy import optimize

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import energetics_and_sparc as E

BIN = Path(".tmp/PC-002786/scf_nbody")
WORK = Path(".tmp/PC-002786/runs")
WORK.mkdir(parents=True, exist_ok=True)
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)

G_KPC_GYR = 4.498502151575286e-6  # kpc^3 Msun^-1 Gyr^-2
KMS_TO_KPC_GYR = 1.022712165      # (kpc/Gyr) / (km/s)
F_BARYON = 0.1565                 # Omega_b / Omega_m (Planck 2018)


def run_nbody(tag: str, args: list[str], n_threads: int = 2) -> dict:
    """Run scf_nbody binary and parse output profile + diagnostics."""
    out_p = WORK / f"{tag}.dat"
    env = dict(os.environ, OMP_NUM_THREADS=str(n_threads))
    cmd = [str(BIN)] + args + ["--out", str(out_p)]
    t0 = time.time()
    res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
    # Parse header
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
    return {"tag": tag, "hdr": hdr, "r": arr[:, 0], "rho": arr[:, 1], "err": arr[:, 2], "cnt": arr[:, 3], "wall_s": time.time() - t0}


def fit_corenfw_to_profile(prof: dict, M200: float, c200: float, r_c: float, z: float = 0.0,
                           r_min_fit: float | None = None, r_max_fit: float | None = None) -> dict:
    """Fit coreNFW n in [0, 1.3] (at fixed M200, c200, r_c) & measure rho(150 pc) and inner slope."""
    r, rho, err, cnt = prof["r"], prof["rho"], prof["err"], prof["cnt"]
    R2 = E.r200_kpc(M200, z)
    r_lo = r_min_fit if r_min_fit is not None else max(3.0 * prof["hdr"]["eps"], 0.005 * R2)
    r_hi = r_max_fit if r_max_fit is not None else 0.6 * R2
    mask = (r >= r_lo) & (r <= r_hi) & (cnt >= 15) & (rho > 0)
    if np.sum(mask) < 4:
        return {"n_fit": 0.0, "rho_150": float("nan"), "slope_150": float("nan"), "chi2_red": float("nan")}
    rm, rhom, errm = r[mask], rho[mask], err[mask]

    def resid(n_arr):
        nv = float(n_arr[0])
        _, rmod = E.corenfw_rho_enclosed(rm, M200, c200, r_c, nv, z)
        return (np.log10(np.maximum(rmod, 1e-10)) - np.log10(rhom)) / (errm / (rhom * math.log(10.0)))

    sol = optimize.least_squares(resid, [0.3], bounds=([0.0], [1.3]))
    n_fit = float(sol.x[0])
    chi2_red = float(np.sum(sol.fun**2) / max(len(rm) - 1, 1))

    # Direct rho_DM(150 pc) via local log-log linear regression on [0.06, 0.35] kpc (or nearest valid bins)
    valid = (cnt >= 10) & (rho > 0)
    rv, rhov = r[valid], rho[valid]
    if rv.min() <= 0.15 <= rv.max():
        rho_150 = 10.0**float(np.interp(math.log10(0.15), np.log10(rv), np.log10(rhov)))
    else:
        # Power-law extrapolation from innermost 3 valid bins
        if len(rv) >= 3:
            p = np.polyfit(np.log10(rv[:3]), np.log10(rhov[:3]), 1)
            rho_150 = 10.0**float(np.polyval(p, math.log10(0.15)))
        else:
            rho_150 = float("nan")
    # Inner slope gamma = -d ln rho / d ln r around [max(0.08, rv[0]), 0.30] kpc (or [0.01 R2, 0.06 R2])
    smask = valid & (r >= max(0.06, 0.008 * R2)) & (r <= max(0.30, 0.06 * R2))
    if np.sum(smask) >= 3:
        p = np.polyfit(np.log10(r[smask]), np.log10(rho[smask]), 1)
        slope = float(-p[0])
    else:
        slope = float("nan")
    # Analytic initial rho_NFW(150 pc) for ratio
    _, rho_ic_150 = E.corenfw_rho_enclosed(np.array([0.15]), M200, c200, r_c, 0.0, z)
    return {
        "n_fit": n_fit, "rho_150": rho_150, "rho_150_over_nfw": rho_150 / float(rho_ic_150[0]),
        "slope_inner": slope, "chi2_red": chi2_red,
        "dE_rel": float(prof["hdr"]["dE_rel"]), "bound_frac": float(prof["hdr"]["bound_frac"]),
        "c_off": math.sqrt(prof["hdr"]["cx"]**2 + prof["hdr"]["cy"]**2 + prof["hdr"]["cz"]**2),
        "wall_s": float(prof["hdr"]["wall_s"]),
    }


def t_dyn_kpc_gyr(M200: float, c200: float, r_kpc: float, z: float = 0.0) -> float:
    """Dynamical time t_dyn(r) = 2 pi * sqrt(r^3 / (G M(<r))) [Gyr] (orbital period!)."""
    M_enc, _ = E.corenfw_rho_enclosed(np.array([r_kpc]), M200, c200, 1.0, 0.0, z)
    return 2.0 * math.pi * math.sqrt((r_kpc**3) / (G_KPC_GYR * max(float(M_enc[0]), 1.0)))


def sn_capped_gas_mass(M200: float, c200: float, M_star_burst: float, a_gas: float,
                       eps_eff: float, z: float = 0.0) -> float:
    """
    Max gas mass expelled per burst by SNII gas-lifting energy eps_gas * e51 * f_SNII * M_star_burst
    (parameter named eps_eff for backward compatibility; represents gas-lifting efficiency eps_gas,
    NOT the fraction of SN energy gained by dark matter eps_DM) against gravitational lift from
    a_gas to R200 (exact DM + self-gas binding energy, capped at cosmic baryon fraction f_b * M200).
    """
    R2 = E.r200_kpc(M200, z)
    rg = np.geomspace(max(0.01 * a_gas, 1e-3), R2, 300)
    M_dm, _ = E.corenfw_rho_enclosed(rg, M200, c200, 1.0, 0.0, z)
    # Work per unit mass lifting from a_gas to R200: Delta phi_DM = int_{a_gas}^{R2} G M_dm(r)/r^2 dr
    m_lift = rg >= a_gas
    dphi_dm = float(np.trapezoid(E.G_KPC_MSUN_KMS2 * M_dm[m_lift] / (rg[m_lift]**2), rg[m_lift]))
    # Include self-binding ~ 0.5 * G * M_g / a_gas (quadratic in M_g!)
    E_sn = eps_eff * E.E51_ERG * E.F_SNII["Chabrier"] * M_star_burst / E.ERG_PER_MSUN_KMS2  # Msun (km/s)^2
    if E_sn <= 0.0:
        return 0.0
    # Solve dphi_dm * Mg + 0.5 * G / a_gas * Mg^2 = E_sn
    A = 0.5 * E.G_KPC_MSUN_KMS2 / max(a_gas, 0.01)
    Mg = (-dphi_dm + math.sqrt(dphi_dm * dphi_dm + 4.0 * A * E_sn)) / (2.0 * A)
    return min(Mg, F_BARYON * M200)


def write_burst_file(path: Path, M200: float, c200: float, M_star_tot: float,
                     f_post_over_pre: float, eps_eff: float, tau_over_tdyn: float,
                     n_bursts: int, z: float = 0.0, t_reion: float = 0.84,
                     t_end: float = 10.0, include_stellar_pot: bool = True,
                     gas_scale_frac: float = 1.0) -> dict:
    """
    Build C++ burst schedule file splitting M_star_tot into pre-reionization [0.2, t_reion]
    and post-reionization [t_reion+0.2, min(t_end-0.5, 8.0)] SN-energy-capped blowouts.
    """
    r_half = E.r_half_star_kpc(max(M_star_tot, 100.0))
    a_star = r_half / (1.0 + math.sqrt(2.0))
    # Gas concentrates slightly more compactly / at stellar scale (1.0 * a_star baseline)
    a_gas = max(0.02, gas_scale_frac * a_star)
    t_orb = t_dyn_kpc_gyr(M200, c200, r_half, z)
    tau = max(0.004, tau_over_tdyn * t_orb)

    # Split stellar mass between pre- and post-reionization
    M_pre = M_star_tot / (1.0 + f_post_over_pre)
    M_post = M_star_tot - M_pre
    n_pre = max(1, int(round(n_bursts * M_pre / max(M_star_tot, 1.0)))) if M_pre > 0 else 0
    n_post = max(1, n_bursts - n_pre) if M_post > 0 else 0
    if M_pre > 0 and M_post > 0 and n_bursts >= 2:
        n_pre = min(max(n_pre, 1), n_bursts - 1)
        n_post = n_bursts - n_pre

    lines = [f"# M200={M200} M*={M_star_tot} f_post/pre={f_post_over_pre} eps={eps_eff} t_orb={t_orb:.4f} tau={tau:.4f}"]
    mg_pre_each = mg_post_each = 0.0
    if n_pre > 0:
        ms_each = M_pre / n_pre
        mg_pre_each = sn_capped_gas_mass(M200, c200, ms_each, a_gas, eps_eff, z)
        span = max(t_reion - 0.10, 0.25)
        dt_cyc = span / n_pre
        for k in range(n_pre):
            t0 = 0.10 + k * dt_cyc
            tau_b = min(tau, 0.35 * dt_cyc)
            t_in = max(0.02, min(0.55 * dt_cyc, dt_cyc - tau_b - 0.01))
            t1 = t0 + t_in
            t2 = min(t1 + max(0.05 * dt_cyc, 0.005), t0 + dt_cyc - tau_b - 0.002)
            t3 = t2 + tau_b
            lines.append(f"B {t0:.6f} {t1:.6f} {t2:.6f} {t3:.6f} {mg_pre_each:.6e} 0.0 {a_gas:.6f}")
    if n_post > 0:
        ms_each = M_post / n_post
        mg_post_each = sn_capped_gas_mass(M200, c200, ms_each, a_gas, eps_eff, z)
        t_p0 = t_reion + 0.15
        span = max(min(t_end - 0.8, 8.2) - t_p0, 0.5)
        dt_cyc = span / n_post
        for k in range(n_post):
            t0 = t_p0 + k * dt_cyc
            tau_b = min(tau, 0.35 * dt_cyc)
            t_in = max(0.04, min(0.55 * dt_cyc, dt_cyc - tau_b - 0.02))
            t1 = t0 + t_in
            t2 = min(t1 + max(0.08 * dt_cyc, 0.01), t0 + dt_cyc - tau_b - 0.005)
            t3 = t2 + tau_b
            lines.append(f"B {t0:.6f} {t1:.6f} {t2:.6f} {t3:.6f} {mg_post_each:.6e} 0.0 {a_gas:.6f}")
    if include_stellar_pot and M_star_tot > 0:
        lines.append(f"S 0.15 {min(t_end - 1.0, 8.0):.4f} {M_star_tot:.6e} {a_star:.6f}")
    path.write_text("\n".join(lines) + "\n")
    return {"r_half": r_half, "a_gas": a_gas, "t_orb": t_orb, "tau": tau,
            "n_pre": n_pre, "n_post": n_post, "mg_pre_each": mg_pre_each, "mg_post_each": mg_post_each,
            "mg_over_M200_max": max(mg_pre_each, mg_post_each) / M200}


def write_single_merger_file(path: Path, M200_host: float, z_host: float, q: float,
                             r_peri_frac: float = 0.06, c_sub_mult: float = 1.0,
                             t_inj: float = 0.5, rng=None, seed_angle: float = 0.0):
    """Place a single NFW subhalo at R200 on an eccentric infalling orbit reaching ~r_peri."""
    R2 = E.r200_kpc(M200_host, z_host)
    M_sub = q * M200_host
    c_sub = max(3.0, E.c200_dm14(M_sub, z_host) * c_sub_mult)
    v200 = math.sqrt(G_KPC_GYR * M200_host / R2)
    # Infall speed ~ 1.05 v200 at R200 with tangential fraction giving pericenter ~ r_peri_frac * R200
    v_tot = 1.05 * v200
    # Approximate angular momentum L ~ r_p * sqrt(2*(E - Phi(r_p))) ~ r_p * 2.0 * v200
    v_tan = min(0.95 * v_tot, (r_peri_frac * 2.2) * v200)
    v_rad = -math.sqrt(max(v_tot * v_tot - v_tan * v_tan, 0.0))
    if rng is not None:
        ct = rng.uniform(-1.0, 1.0)
        st = math.sqrt(max(1.0 - ct * ct, 0.0))
        ph = rng.uniform(0.0, 2.0 * math.pi)
        ux, uy, uz = st * math.cos(ph), st * math.sin(ph), ct
        # Orthogonal unit vector
        tx, ty, tz = -math.sin(ph), math.cos(ph), 0.0
    else:
        ux, uy, uz = math.cos(seed_angle), math.sin(seed_angle), 0.0
        tx, ty, tz = -math.sin(seed_angle), math.cos(seed_angle), 0.0
    x0, y0, z0 = R2 * ux, R2 * uy, R2 * uz
    vx0, vy0, vz0 = v_rad * ux + v_tan * tx, v_rad * uy + v_tan * ty, v_rad * uz + v_tan * tz
    line = f"M {M_sub:.6e} {c_sub:.4f} {z_host:.3f} {t_inj:.4f} {x0:.6f} {y0:.6f} {z0:.6f} {vx0:.6f} {vy0:.6f} {vz0:.6f}\n"
    path.write_text("# single merger\n" + line)
    return {"M_sub": M_sub, "c_sub": c_sub, "r_peri_frac": r_peri_frac, "v_tot_over_v200": v_tot / v200}


def write_eps_merger_ensemble(path: Path, M200_host: float, z_form: float, rng, t_end: float = 10.0) -> dict:
    """
    Draw a realistic minor-merger history (q in [0.01, 0.25]) from z_form -> 0 using
    Fakhouri, Ma & Boylan-Kolchin (2010) Eq. (2):
      dN / (dz dq) = A * (M/1e12)^alpha * q^beta * (1+z)^eta
      A = 0.0104, alpha = 0.133, beta = -2.01, eta = 0.0993 (xi = q).
    """
    A_f, alpha_f, beta_f, eta_f = 0.0104, 0.133, -2.01, 0.0993
    q_lo, q_hi = 0.01, 0.25
    # Integrate over q and z in [0, z_form]
    I_q = (q_hi**(beta_f + 1.0) - q_lo**(beta_f + 1.0)) / (beta_f + 1.0)
    I_z = ((1.0 + z_form)**(eta_f + 1.0) - 1.0) / (eta_f + 1.0)
    mu_N = A_f * ((M200_host / 1.0e12)**alpha_f) * I_q * I_z
    n_m = int(rng.poisson(mu_N))
    # Cap at 15 most massive/infalling for runtime sanity (note q>=0.01 -> typical mu_N ~ 1.5-2.5!)
    n_m = min(n_m, 15)
    lines = [f"# EPS Fakhouri+2010 ensemble M200={M200_host} z_form={z_form} mu_N={mu_N:.3f} drawn={n_m}"]
    events = []
    # Inverse CDF for q ~ q^-2.01
    for _ in range(n_m):
        u = rng.uniform(0.0, 1.0)
        q = (q_lo**(beta_f + 1.0) + u * (q_hi**(beta_f + 1.0) - q_lo**(beta_f + 1.0)))**(1.0 / (beta_f + 1.0))
        t_inj = float(rng.uniform(0.3, min(t_end - 1.5, 7.5)))
        # Pericenter fraction ~ log-normal centered at 0.12 R200 (Jiang+2015 / Wetzel 2011)
        rp = float(np.clip(np.exp(rng.normal(math.log(0.12), 0.55)), 0.02, 0.45))
        c_mult = float(10.0**rng.normal(0.0, 0.12))
        R2 = E.r200_kpc(M200_host, z_form)
        M_sub = q * M200_host
        c_sub = max(3.0, E.c200_dm14(M_sub, z_form) * c_mult)
        v200 = math.sqrt(G_KPC_GYR * M200_host / R2)
        v_tot = float(np.clip(rng.normal(1.05, 0.15), 0.75, 1.45)) * v200
        v_tan = min(0.95 * v_tot, (rp * 2.2) * v200)
        v_rad = -math.sqrt(max(v_tot * v_tot - v_tan * v_tan, 0.0))
        ct = rng.uniform(-1.0, 1.0); st = math.sqrt(max(1.0 - ct * ct, 0.0)); ph = rng.uniform(0.0, 2.0 * math.pi)
        ux, uy, uz = st * math.cos(ph), st * math.sin(ph), ct
        tx, ty, tz = -math.sin(ph), math.cos(ph), 0.0
        lines.append(f"M {M_sub:.6e} {c_sub:.4f} {z_form:.3f} {t_inj:.4f} {R2*ux:.6f} {R2*uy:.6f} {R2*uz:.6f} {v_rad*ux+v_tan*tx:.6f} {v_rad*uy+v_tan*ty:.6f} {v_rad*uz+v_tan*tz:.6f}")
        events.append({"q": q, "rp": rp, "t_inj": t_inj})
    path.write_text("\n".join(lines) + "\n")
    return {"mu_N": mu_N, "n_drawn": n_m, "sum_q": float(sum(e["q"] for e in events)), "events": events}


def main():
    t_all = time.time()
    print("=== PC-002786 Full Collisionless N-body Suite Starting ===")
    results = {}

    # ------------------------------------------------------------------
    # [1] Isolated Stability, N/dt Convergence, Softening & Exact-Shells
    # ------------------------------------------------------------------
    print("\n[1] Convergence, Isolation, Softening & Relaxation Checks (M200=1e8, c=20)...")
    c_1e8 = 20.0
    rc_1e8 = 1.8 * E.r_half_star_kpc(1.0e5)
    # 1a. Isolated N-convergence (10 Gyr, eps=2 pc)
    iso_conv = []
    for N, dt in [(50000, 0.002), (200000, 0.002), (1000000, 0.004)]:
        p = run_nbody(f"iso_N{N}", ["--mode", "sph", "--M200", "1e8", "--c200", "20", "--N", str(N),
                                    "--t-end", "10.0", "--dt", str(dt), "--eps", "0.002"])
        f = fit_corenfw_to_profile(p, 1e8, c_1e8, rc_1e8, 0.0)
        f.update({"N": N, "dt": dt, "eps": 0.002})
        iso_conv.append(f)
        print(f"  iso N={N:7d} dt={dt}: rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, slope={f['slope_inner']:.3f}, dE={f['dE_rel']:.2e}, wall={f['wall_s']:.1f}s")

    # 1b. Softening / Power-radius artifact test (isolated 10 Gyr, N=200k)
    soft_sweep = []
    for eps_pc in [2.0, 10.0, 30.0, 80.0, 150.0, 300.0]:
        p = run_nbody(f"iso_eps{int(eps_pc)}pc", ["--mode", "sph", "--M200", "1e8", "--c200", "20", "--N", "200000",
                                                  "--t-end", "10.0", "--dt", "0.003", "--eps", f"{eps_pc/1000:.4f}"])
        f = fit_corenfw_to_profile(p, 1e8, c_1e8, rc_1e8, 0.0, r_min_fit=0.04, r_max_fit=5.0)
        f.update({"eps_pc": eps_pc})
        soft_sweep.append(f)
        print(f"  soft eps={eps_pc:5.0f} pc: rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, slope={f['slope_inner']:.3f}")

    # 1c. Exact-shells 2-body granularity test (N=50k, 200k)
    exact_shell_tests = []
    for N in [50000, 200000]:
        p = run_nbody(f"iso_exact_N{N}", ["--mode", "sph", "--M200", "1e8", "--c200", "20", "--N", str(N),
                                          "--t-end", "10.0", "--dt", "0.004", "--eps", "0.002", "--exact-shells", "1"])
        f = fit_corenfw_to_profile(p, 1e8, c_1e8, rc_1e8, 0.0)
        f.update({"N": N})
        exact_shell_tests.append(f)
        print(f"  exact-shells N={N:6d}: rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, dE={f['dE_rel']:.2e}")

    # 1d. Burst convergence in N and dt (M200=1e8, M*=1e5, f_post/pre=1.0, eps_eff=0.02, N_b=10)
    bf_conv = WORK / "burst_conv.txt"
    write_burst_file(bf_conv, 1e8, 20.0, 1e5, 1.0, 0.02, 0.25, 10, z=0.0)
    burst_conv = []
    for N, dt in [(50000, 0.004), (200000, 0.004), (200000, 0.002), (200000, 0.001), (1000000, 0.004)]:
        p = run_nbody(f"bconv_N{N}_dt{dt}", ["--mode", "sph", "--M200", "1e8", "--c200", "20", "--N", str(N),
                                             "--t-end", "10.0", "--dt", str(dt), "--eps", "0.005", "--burst-file", str(bf_conv)])
        f = fit_corenfw_to_profile(p, 1e8, 20.0, rc_1e8, 0.0)
        f.update({"N": N, "dt": dt})
        burst_conv.append(f)
        print(f"  burst-conv N={N:7d} dt={dt}: rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, wall={f['wall_s']:.1f}s")

    results["validation_and_convergence"] = {
        "isolated_N": iso_conv, "softening_artifact": soft_sweep,
        "exact_shells_2body": exact_shell_tests, "burst_N_dt": burst_conv,
    }

    # ------------------------------------------------------------------
    # [2] Experiment A: Outflow-Burst Suite
    # ------------------------------------------------------------------
    print("\n[2] Experiment A: Outflow-Burst Suite (SN-energy-capped)...")
    # 2a. SFH timing sweep vs EDGE (2407.14579 Eq. 3): M200=1e9 (c=16, M*=3e5, eps=0.02 & 0.05) and M200=1e8 (c=20, M*=1e5, eps=0.02)
    edge_sweeps = {}
    for label, M2, c2, Ms, eps_e, Nb in [
        ("M1e9_Ms3e5_eps002", 1e9, 16.0, 3e5, 0.02, 16),
        ("M1e9_Ms3e5_eps005", 1e9, 16.0, 3e5, 0.05, 16),
        ("M1e9_Ms1e6_eps002", 1e9, 16.0, 1e6, 0.02, 16),
        ("M1e8_Ms1e5_eps002", 1e8, 20.0, 1e5, 0.02, 12),
    ]:
        rows = []
        rc = 1.8 * E.r_half_star_kpc(Ms)
        for fp in [0.01, 0.05, 0.2, 0.5, 1.0, 3.0, 10.0]:
            bf = WORK / f"bf_{label}_{fp}.txt"
            meta = write_burst_file(bf, M2, c2, Ms, fp, eps_e, 0.20, Nb, z=0.0, t_reion=0.84, t_end=10.0)
            p = run_nbody(f"edge_{label}_{fp}", ["--mode", "sph", "--M200", str(M2), "--c200", str(c2), "--N", "150000",
                                                  "--t-end", "10.0", "--dt", "0.003", "--eps", "0.008", "--burst-file", str(bf)])
            f = fit_corenfw_to_profile(p, M2, c2, rc, 0.0)
            f.update({"f_post_over_pre": fp, "mg_over_M200": meta["mg_over_M200_max"]})
            rows.append(f)
        # Fit log10 rho(150 pc) = m * log10(M*,post/M*,pre) + c (directly comparable to 2407.14579 Eq. 3!)
        xs = np.log10([r["f_post_over_pre"] for r in rows])
        ys = np.log10([r["rho_150"] for r in rows])
        ok = np.isfinite(ys)
        m_fit, c_fit = np.polyfit(xs[ok], ys[ok], 1) if np.sum(ok) >= 3 else (float("nan"), float("nan"))
        edge_sweeps[label] = {"slope_m": float(m_fit), "intercept_c": float(c_fit), "rows": rows}
        print(f"  EDGE timing {label}: m={m_fit:+.3f}, c={c_fit:.2f} | rho150/NFW: {[round(r['rho_150_over_nfw'],3) for r in rows]} | n: {[round(r['n_fit'],2) for r in rows]}")

    # 2b. Burst timescale tau/t_dyn sweep (adiabatic -> impulsive transition!)
    tau_sweep = []
    for tt in [0.05, 0.15, 0.3, 0.7, 1.5, 4.0, 10.0]:
        bf = WORK / f"bf_tau_{tt}.txt"
        write_burst_file(bf, 1e8, 20.0, 1e5, 1.0, 0.02, tt, 10, z=0.0)
        p = run_nbody(f"tau_{tt}", ["--mode", "sph", "--M200", "1e8", "--c200", "20", "--N", "150000",
                                    "--t-end", "10.0", "--dt", "0.003", "--eps", "0.005", "--burst-file", str(bf)])
        f = fit_corenfw_to_profile(p, 1e8, 20.0, rc_1e8, 0.0)
        f.update({"tau_over_tdyn": tt})
        tau_sweep.append(f)
        print(f"  tau/t_dyn={tt:5.2f}: rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}")

    # 2c. Number of bursts N_b sweep at fixed total M* = 1e5, M200 = 1e8
    nb_sweep = []
    for nb in [1, 3, 10, 30]:
        bf = WORK / f"bf_nb_{nb}.txt"
        meta = write_burst_file(bf, 1e8, 20.0, 1e5, 2.0, 0.02, 0.20, nb, z=0.0)
        p = run_nbody(f"nb_{nb}", ["--mode", "sph", "--M200", "1e8", "--c200", "20", "--N", "150000",
                                   "--t-end", "10.0", "--dt", "0.003", "--eps", "0.005", "--burst-file", str(bf)])
        f = fit_corenfw_to_profile(p, 1e8, 20.0, rc_1e8, 0.0)
        f.update({"n_bursts": nb, "mg_over_M200": meta["mg_over_M200_max"]})
        nb_sweep.append(f)
        print(f"  N_burst={nb:2d} (mg/M200={meta['mg_over_M200_max']:.4f}): rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}")

    # 2d. Dynamical (M200, M*) threshold grid at eps_eff = 0.0078 (SPARC median) & 0.01 & 0.05 (f_post/pre = 1.0, N_b = 12)
    grid_rows = []
    grid_spec = [
        (1e7,  [1e2, 3e2, 1e3, 3e3, 1e4]),
        (1e8,  [1e3, 3e3, 1e4, 3e4, 1e5, 3e5]),
        (1e9,  [1e4, 3e4, 1e5, 3e5, 1e6, 3e6]),
        (1e10, [1e5, 1e6, 3e6, 1e7, 3e7]),
        (1e11, [1e7, 1e8, 3e8, 1e9]),
    ]
    for eps_e in [0.0078, 0.05]:
        for M2, Ms_list in grid_spec:
            c2 = E.c200_dm14(M2, 0.0)
            for Ms in Ms_list:
                bf = WORK / f"bf_g_{eps_e}_{M2:.0e}_{Ms:.0e}.txt"
                meta = write_burst_file(bf, M2, c2, Ms, 1.0, eps_e, 0.20, 12, z=0.0, t_end=10.0)
                rc = 1.8 * E.r_half_star_kpc(Ms)
                eps_kpc = max(0.003, 0.0005 * E.r200_kpc(M2, 0.0))
                p = run_nbody(f"g_{eps_e}_{M2:.0e}_{Ms:.0e}", ["--mode", "sph", "--M200", str(M2), "--c200", f"{c2:.3f}",
                                                               "--N", "100000", "--t-end", "10.0", "--dt", "0.005",
                                                               "--eps", f"{eps_kpc:.5f}", "--burst-file", str(bf)])
                f = fit_corenfw_to_profile(p, M2, c2, rc, 0.0)
                f.update({"eps_eff": eps_e, "M200": M2, "c200": c2, "M_star": Ms, "mg_over_M200": meta["mg_over_M200_max"]})
                grid_rows.append(f)
            print(f"  Grid eps={eps_e} M200={M2:.0e}: n={[round(r['n_fit'],2) for r in grid_rows[-len(Ms_list):]]}, rho150/N={[round(r['rho_150_over_nfw'],2) for r in grid_rows[-len(Ms_list):]]}")

    results["experiment_A_outflows"] = {
        "edge_timing_sweeps": edge_sweeps, "tau_sweep": tau_sweep,
        "nb_sweep": nb_sweep, "dynamical_grid": grid_rows,
    }

    # ------------------------------------------------------------------
    # [3] Experiment B: Impulsive Minor-Merger Heating (Zero Late SN!)
    # ------------------------------------------------------------------
    print("\n[3] Experiment B: Impulsive Minor-Merger Heating Suite...")
    # 3a. Single mass-ratio sweep at M200=1e8, c=20, z=0 (r_p=0.05 R200)
    rc_m = 1.8 * E.r_half_star_kpc(1e4)
    q_sweep = []
    for q in [0.01, 0.02, 0.05, 0.10, 0.20]:
        mf = WORK / f"mf_q{q}.txt"
        write_single_merger_file(mf, 1e8, 0.0, q, r_peri_frac=0.05, c_sub_mult=1.0, t_inj=0.4)
        p = run_nbody(f"m_q{q}", ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "150000",
                                  "--t-end", "6.0", "--dt", "0.004", "--eps", "0.008", "--merger-file", str(mf)])
        f = fit_corenfw_to_profile(p, 1e8, 20.0, rc_m, 0.0)
        f.update({"q": q})
        q_sweep.append(f)
        print(f"  single merger q={q:4.2f}: rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}, c_off={f['c_off']:.3f}, bound={f['bound_frac']:.3f}")

    # 3b. Full 3D l_max=4 SCF cross-check vs 'merge' mode on q=0.10 and q=0.20!
    scf_xcheck = []
    for q in [0.10, 0.20]:
        mf = WORK / f"mf_q{q}.txt"
        p_s = run_nbody(f"scf3d_q{q}", ["--mode", "scf3d", "--M200", "1e8", "--c200", "20", "--N", "80000",
                                        "--t-end", "3.0", "--dt", "0.005", "--eps", "0.015",
                                        "--scf-nmax", "14", "--scf-lmax", "4", "--merger-file", str(mf)])
        p_m = run_nbody(f"merge_xc_q{q}", ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "80000",
                                           "--t-end", "3.0", "--dt", "0.005", "--eps", "0.015", "--merger-file", str(mf)])
        fs = fit_corenfw_to_profile(p_s, 1e8, 20.0, rc_m, 0.0, r_min_fit=0.12, r_max_fit=4.0)
        fm = fit_corenfw_to_profile(p_m, 1e8, 20.0, rc_m, 0.0, r_min_fit=0.12, r_max_fit=4.0)
        scf_xcheck.append({"q": q, "scf3d": fs, "merge": fm})
        print(f"  3D SCF xcheck q={q:4.2f} (r>=120pc): scf3d rho150/N={fs['rho_150_over_nfw']:.3f} n={fs['n_fit']:.2f} vs merge rho150/N={fm['rho_150_over_nfw']:.3f} n={fm['n_fit']:.2f} (wall={fs['wall_s']:.1f}s)")

    # 3c. Subhalo concentration (cusp replenishment vs heating) check at q=0.10
    c_rep = []
    for cm in [0.5, 1.0, 2.0]:
        mf = WORK / f"mf_cm{cm}.txt"
        write_single_merger_file(mf, 1e8, 0.0, 0.10, r_peri_frac=0.05, c_sub_mult=cm, t_inj=0.4)
        p = run_nbody(f"m_cm{cm}", ["--mode", "merge", "--M200", "1e8", "--c200", "20", "--N", "150000",
                                    "--t-end", "6.0", "--dt", "0.004", "--eps", "0.008", "--merger-file", str(mf)])
        f = fit_corenfw_to_profile(p, 1e8, 20.0, rc_m, 0.0)
        f.update({"c_sub_mult": cm})
        c_rep.append(f)
        print(f"  subhalo c_mult={cm:.1f} (q=0.10): rho150/NFW={f['rho_150_over_nfw']:.4f}, n={f['n_fit']:.3f}")

    # 3d. Stochastic Fakhouri+2010 EPS minor-merger ensembles (12 realizations x 3 masses = 36 runs!)
    rng = np.random.default_rng(2786)
    eps_ensembles = {}
    for M2, zf in [(1e7, 6.0), (1e8, 6.0), (1e9, 6.0)]:
        c2 = E.c200_dm14(M2, zf)
        rc_u = 1.8 * E.r_half_star_kpc(1e3 if M2 == 1e7 else (1e4 if M2 == 1e8 else 1e5))
        eps_kpc = max(0.003, 0.0005 * E.r200_kpc(M2, zf))
        ens_rows = []
        for ir in range(12):
            mf = WORK / f"mf_eps_{M2:.0e}_{ir}.txt"
            meta = write_eps_merger_ensemble(mf, M2, zf, rng, t_end=10.0)
            p = run_nbody(f"eps_{M2:.0e}_{ir}", ["--mode", "merge", "--M200", str(M2), "--c200", f"{c2:.3f}", "--z", str(zf),
                                                 "--N", "100000", "--t-end", "10.0", "--dt", "0.005",
                                                 "--eps", f"{eps_kpc:.5f}", "--seed", str(1000 + ir), "--merger-file", str(mf)])
            f = fit_corenfw_to_profile(p, M2, c2, rc_u, zf)
            f.update({"realization": ir, "n_drawn": meta["n_drawn"], "sum_q": meta["sum_q"]})
            ens_rows.append(f)
        ns = [r["n_fit"] for r in ens_rows]
        rs = [r["rho_150_over_nfw"] for r in ens_rows if math.isfinite(r["rho_150_over_nfw"])]
        eps_ensembles[f"M{M2:.0e}_z{zf:.0f}"] = {
            "M200": M2, "c200": c2, "z_form": zf,
            "n_median": float(np.median(ns)), "n_iqr": [float(np.percentile(ns, 25)), float(np.percentile(ns, 75))],
            "n_max": float(np.max(ns)), "rho150_ratio_median": float(np.median(rs)),
            "rho150_ratio_iqr": [float(np.percentile(rs, 25)), float(np.percentile(rs, 75))],
            "rho150_ratio_min": float(np.min(rs)),
            "rows": ens_rows,
        }
        print(f"  EPS ensemble M200={M2:.0e} (c={c2:.1f}, z={zf}): n med={np.median(ns):.3f} (IQR {np.percentile(ns,25):.3f}-{np.percentile(ns,75):.3f}, max={np.max(ns):.3f}), "
              f"rho150/N med={np.median(rs):.3f} (min={np.min(rs):.3f})")

    results["experiment_B_mergers"] = {
        "single_q_sweep": q_sweep, "scf3d_crosscheck": scf_xcheck,
        "subhalo_c_sensitivity": c_rep, "eps_ensembles": eps_ensembles,
    }

    (OUT / "nbody_suite_results.json").write_text(json.dumps(results, indent=2))
    print(f"\nALL DONE in {time.time() - t_all:.1f} s! Saved to {OUT / 'nbody_suite_results.json'}")


if __name__ == "__main__":
    main()
