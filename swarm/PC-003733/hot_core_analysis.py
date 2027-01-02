"""Core-vs-envelope radius decomposition (R_core[n_B >= n_0] vs R_env[n_B < n_0]) and
fixed-baryonic-mass (M_b = 2.0, 2.4, 2.6, 2.8 M_sun) GR stability diagnostics comparing
genuine finite-T FT-QHC21T-RG and FT-QHC21T-B against cold QHC + constant Gamma_th in
{1.80, 2.00} matched at both n_ref = 1.5 n_0 and 3.0 n_0.

Directly quantifies:
  1. Why spherical hot-star total radii R_{1.6}(s) inflate dramatically (from ~8% to ~45%
     sub-nuclear envelope fraction between s/n_B = 0 and 3 k_B), invalidating cold-star
     universal fits evaluated on hot isentropic radii.
  2. Matching-density-independent core compression (higher n_c, smaller R_core[n_B >= n_0])
     at fixed conserved baryonic mass M_b = 2.60 and 2.80 M_sun, and the resulting interplay
     between core softening and envelope inflation in the fundamental radial mode f_0 (which
     can shift in either direction depending on M_b and n_ref, whereas at M_b = 2.80 M_sun
     genuine RG loses static equilibrium at s/n_B = 3 while constant-Gamma_th models remain stable).
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp

from hadronic_togashi import TogashiHadronic
from unified_eos import N0, LSEQuarkEOS, UnifiedLSEQHCEOS
from run_full_analysis import (
    build_isentropic_profile, attach_low_density_crust,
    build_cold_plus_gammath_eos, verify_profile_equilibrium,
)
from tov_solver import ColdOrIsentropicEOS, solve_tov_star, CONV_P, MSUN_KM, MN_MSUN, FM3_TO_KM3

WORKDIR = os.path.dirname(os.path.abspath(__file__))


def solve_with_core_radius(eos, P_c, dr_max=0.05, rtol=1e-8, with_radial=True):
    st = solve_tov_star(eos, P_c, dr_max=dr_max, rtol=rtol, with_tidal=False, with_radial=with_radial)
    Pc = P_c * CONV_P
    ec = eos.eps_of_P(Pc)
    r0 = 1e-4
    mc = (4.0 / 3.0) * np.pi * r0**3 * ec
    mbc = (4.0 / 3.0) * np.pi * r0**3 * eos.nB_of_P(Pc) * MN_MSUN * FM3_TO_KM3

    def rhs(r, y):
        m, P, mb = y
        if P <= eos.P_min * 1.0001:
            return [0.0, 0.0, 0.0]
        e = eos.eps_of_P(P)
        f = 1.0 - 2.0 * m / r
        if f <= 1e-6:
            return [0.0, 0.0, 0.0]
        return [
            4.0 * np.pi * r * r * e,
            -(e + P) * (m + 4.0 * np.pi * r**3 * P) / (r * r * f),
            4.0 * np.pi * r * r * eos.nB_of_P(P) * MN_MSUN * FM3_TO_KM3 / np.sqrt(f),
        ]

    def surf(r, y):
        return y[1] - eos.P_min * 1.05
    surf.terminal = True
    surf.direction = -1

    sol = solve_ivp(rhs, (r0, 40.0), [mc, Pc, mbc], events=surf, max_step=dr_max, rtol=rtol, atol=1e-10)
    nBs = np.array([eos.nB_of_P(p) for p in sol.y[1]])
    idx_n0 = np.where(nBs >= N0)[0]
    st["R_core_n0"] = float(sol.t[idx_n0[-1]]) if len(idx_n0) else 0.0
    st["M_core_n0"] = float(sol.y[0, idx_n0[-1]] / MSUN_KM) if len(idx_n0) else 0.0
    st["R_env_n0"] = st["R"] - st["R_core_n0"]
    return st


def scan_sequence(eos_obj, label, n_pc=28):
    p_hi = min(850.0, eos_obj.P_max / 1.337e-6 * 0.90)
    Pcs = np.geomspace(4.0, p_hi, n_pc)
    sts = [solve_with_core_radius(eos_obj, pc, with_radial=True) for pc in Pcs]
    Ms = np.array([s["M"] for s in sts])
    Mbs = np.array([s["Mb"] for s in sts])
    Rs = np.array([s["R"] for s in sts])
    Rcs = np.array([s["R_core_n0"] for s in sts])
    Revs = np.array([s["R_env_n0"] for s in sts])
    ncs = np.array([s["n_c"] / N0 for s in sts])
    f0s = np.array([s["f0_hz"] for s in sts])
    im = int(np.argmax(Ms))
    sl = slice(0, im + 1)

    out = dict(
        Mmax=round(float(Ms[im]), 4),
        Mbmax=round(float(Mbs[im]), 4),
        n_c_Mmax=round(float(ncs[im]), 3),
        f0_at_Mmax_hz=round(float(f0s[im]), 1),
        f0_past_Mmax_hz=round(float(f0s[min(im + 1, len(f0s) - 1)]), 1),
    )
    if Ms[0] <= 1.6 <= Ms[im]:
        r = float(np.interp(1.6, Ms[sl], Rs[sl]))
        rc = float(np.interp(1.6, Ms[sl], Rcs[sl]))
        re = float(np.interp(1.6, Ms[sl], Revs[sl]))
        nc = float(np.interp(1.6, Ms[sl], ncs[sl]))
        out["M1.6"] = dict(
            R=round(r, 3), R_core_n0=round(rc, 3), R_env_n0=round(re, 3),
            env_frac=round(re / r, 4), n_c_n0=round(nc, 3),
        )
    fixed_mb = {}
    for Mb_t in (2.0, 2.4, 2.6, 2.8):
        key = f"Mb{Mb_t:.1f}"
        if Mbs[0] <= Mb_t <= Mbs[im]:
            fixed_mb[key] = dict(
                stable=True,
                M=round(float(np.interp(Mb_t, Mbs[sl], Ms[sl])), 4),
                R=round(float(np.interp(Mb_t, Mbs[sl], Rs[sl])), 3),
                R_core_n0=round(float(np.interp(Mb_t, Mbs[sl], Rcs[sl])), 3),
                R_env_n0=round(float(np.interp(Mb_t, Mbs[sl], Revs[sl])), 3),
                n_c_n0=round(float(np.interp(Mb_t, Mbs[sl], ncs[sl])), 3),
                f0_hz=round(float(np.interp(Mb_t, Mbs[sl], f0s[sl])), 1),
            )
        else:
            fixed_mb[key] = dict(stable=False, reason=f"exceeds Mbmax={Mbs[im]:.4f}")
    out["fixed_Mb"] = fixed_mb
    m16 = out.get("M1.6", {})
    print(f"  {label:20s}: Mmax={out['Mmax']:.4f} Mbmax={out['Mbmax']:.4f} | "
          f"M1.6 R={m16.get('R', np.nan):.3f} (core={m16.get('R_core_n0', np.nan):.3f}, env={m16.get('R_env_n0', np.nan):.3f} [{100*m16.get('env_frac', 0):.1f}%]) | "
          f"Mb2.8={fixed_mb['Mb2.8']}")
    return out


def main():
    t0 = time.time()
    tg = TogashiHadronic(os.path.join(WORKDIR, "togashi_subset.npz"))
    q_rg = LSEQuarkEOS(os.path.join(WORKDIR, "quark_HK_rgmin_H152_wr3.bin"), gV_over_G=0.90, sigma_b=12.0, enforce_cfl_floor=True)
    q_sh = LSEQuarkEOS(os.path.join(WORKDIR, "quark_HK_sharp_H152_wr3.bin"), gV_over_G=1.00, sigma_b=12.0, enforce_cfl_floor=True)
    eos_rg = UnifiedLSEQHCEOS(tg, q_rg, n_cap=2.0 * N0, chi_cap=0.00045, sigma_P=6.0, Delta_B=25.0)
    eos_sh = UnifiedLSEQHCEOS(tg, q_sh, n_cap=2.0 * N0, chi_cap=0.00045, sigma_P=6.0, Delta_B=25.0)
    nb_core = np.geomspace(0.05, 1.30, 38)

    res = {}
    for tag, eos_mod in [("RG", eos_rg), ("B", eos_sh)]:
        cold_f = attach_low_density_crust(build_isentropic_profile(eos_mod, 0.0, nb_core, False), tg, 0.0, False)
        verify_profile_equilibrium(cold_f, Y_L=None, label=f"hot_core {tag} s=0")
        profs = {0: cold_f}
        for sb in (1, 2, 3):
            profs[sb] = attach_low_density_crust(build_isentropic_profile(eos_mod, float(sb), nb_core, False), tg, float(sb), False)
            verify_profile_equilibrium(profs[sb], Y_L=None, label=f"hot_core {tag} s={sb}")

        res[f"genuine_{tag}"] = {}
        print(f"\n=== Genuine FT-QHC21T-{tag} core-vs-envelope & fixed-Mb diagnostics (n_pc=28) ===")
        for sb in (0, 1, 2, 3):
            p = profs[sb]
            res[f"genuine_{tag}"][f"s{sb}"] = scan_sequence(
                ColdOrIsentropicEOS(p["nB"], p["eps"], p["P"], p["cs2"]), f"Genuine {tag} s={sb}"
            )

        res[f"const_Gamma_th_{tag}"] = {}
        print(f"\n=== Cold FT-QHC21T-{tag} + constant Gamma_th (s=2, 3; matched @ 1.5 n0 & 3.0 n0) ===")
        for sb in (2, 3):
            p = profs[sb]
            res[f"const_Gamma_th_{tag}"][f"s{sb}"] = {}
            for nref in (1.5, 3.0):
                eth_ref = float(np.interp(nref * N0, p["nB"], p["eps"]) - np.interp(nref * N0, cold_f["nB"], cold_f["eps"]))
                nkey = f"nref_{nref:.1f}n0"
                res[f"const_Gamma_th_{tag}"][f"s{sb}"][nkey] = {}
                for gth in (1.80, 2.00):
                    eos_c = build_cold_plus_gammath_eos(cold_f["nB"], cold_f["eps"], cold_f["P"], cold_f["cs2"],
                                                        gth, max(eth_ref, 1e-4), nref * N0)
                    res[f"const_Gamma_th_{tag}"][f"s{sb}"][nkey][f"G{gth:.2f}"] = scan_sequence(
                        eos_c, f"{tag} G={gth:.2f} s={sb} @{nref:.1f}n0"
                    )

    out_path = os.path.join(WORKDIR, "hot_core_diagnostics.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Wrote {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
