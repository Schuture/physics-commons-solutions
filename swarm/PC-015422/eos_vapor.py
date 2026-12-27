"""Extract a compact vapor/supercritical EOS cache from Stewart M-ANEOS forsterite (SESAME 301).

Source table: github.com/ststewart/aneos-forsterite-2019 (NEW-SESAME-STD-NOTENSION.TXT)
Units in SESAME 301 (per eostable.py in that repo):
  rho: g/cm^3, T: K, P: GPa, U: MJ/kg, A: MJ/kg, S: MJ/(kg K)
We convert to cgs on extraction:
  rho: g/cm^3, T: K, P: dyn/cm^2, U: erg/g, S: erg/(g K)
"""
from __future__ import annotations

import os
import re
import numpy as np
from scipy.interpolate import RegularGridInterpolator


def parse_sesame_301(path: str) -> dict[str, np.ndarray]:
    with open(path, "r") as f:
        text = f.read()
    m = re.search(r"RECORD\s+TYPE\s*=\s*301\s+NWDS\s*=\s*(\d+)", text)
    if not m:
        raise ValueError(f"RECORD TYPE 301 not found in {path}")
    nwds = int(m.group(1))
    start = m.end()
    # Stop at next RECORD or INDEX line if any
    m_end = re.search(r"\n\s*(RECORD|INDEX)\s+", text[start:])
    block = text[start : start + m_end.start()] if m_end else text[start:]
    vals = np.fromstring(block, sep=" ")
    if vals.size < nwds:
        # Handle Fortran fixed-width numbers without spaces (rare in M-ANEOS, safe check)
        tokens = re.findall(r"[+-]?\d+\.\d+[eE][+-]?\d+", block)
        vals = np.array([float(t) for t in tokens], dtype=np.float64)
    assert vals.size >= nwds, f"Expected {nwds} values, got {vals.size}"
    vals = vals[:nwds]
    nr = int(round(vals[0]))
    nt = int(round(vals[1]))
    assert 2 + nr + nt + 3 * nr * nt == nwds, (
        f"Header mismatch: nr={nr}, nt={nt}, nwds={nwds}"
    )
    i = 2
    rho = vals[i : i + nr]; i += nr
    T = vals[i : i + nt]; i += nt
    P_GPa = vals[i : i + nr * nt].reshape((nt, nr)); i += nr * nt
    U_MJkg = vals[i : i + nr * nt].reshape((nt, nr)); i += nr * nt
    A_MJkg = vals[i : i + nr * nt].reshape((nt, nr)); i += nr * nt
    # Thermodynamic identity: A = U - T * S  =>  S = (U - A) / T  [MJ/(kg K)]
    T2d = T[:, None]
    S_MJkgK = np.where(T2d > 0.0, (U_MJkg - A_MJkg) / np.maximum(T2d, 1e-30), 0.0)
    # Convert to cgs:
    # 1 GPa = 1e10 dyn/cm^2; 1 MJ/kg = 1e6 J/kg = 1e10 erg/g
    return {
        "rho": rho,
        "T": T,
        "P": P_GPa * 1e10,
        "U": U_MJkg * 1e10,
        "S": S_MJkgK * 1e10,
    }


def build_vapor_cache(sesame_path: str, out_npz: str) -> dict[str, np.ndarray]:
    tab = parse_sesame_301(sesame_path)
    rho = tab["rho"]
    T = tab["T"]
    # Select vapor / supercritical / low-density melt regime relevant to protolunar wind:
    # rho in [1e-12, 10.0] g/cm^3, T in [1500, 40000] K, subsampled by 2-3x to keep cache < 1 MB
    ir = np.where((rho >= 1e-12) & (rho <= 10.0))[0]
    it = np.where((T >= 1500.0) & (T <= 40000.0))[0]
    # Keep full raw SESAME density resolution across the saturation kink (1e-5 to 2e-2 g/cm^3),
    # and stride=3 outside, stride=2 in T, to keep cache compact (~1.1 MB).
    ir_sub = np.unique(np.concatenate([
        ir[(rho[ir] < 1e-5) | (rho[ir] > 2e-2)][::3],
        ir[(rho[ir] >= 1e-5) & (rho[ir] <= 2e-2)],
        [ir[-1]],
    ]))
    it_sub = it[::2]
    if it_sub[-1] != it[-1]:
        it_sub = np.append(it_sub, it[-1])

    rho_s = rho[ir_sub]
    T_s = T[it_sub]
    P_s = tab["P"][np.ix_(it_sub, ir_sub)]
    U_s = tab["U"][np.ix_(it_sub, ir_sub)]
    S_s = tab["S"][np.ix_(it_sub, ir_sub)]

    np.savez_compressed(out_npz, rho=rho_s, T=T_s, P=P_s, U=U_s, S=S_s)
    return {"rho": rho_s, "T": T_s, "P": P_s, "U": U_s, "S": S_s}


class ForsteriteVaporEOS:
    """Fast interpolator over the compact Stewart M-ANEOS forsterite vapor cache (cgs)."""

    def __init__(self, cache_path: str | None = None):
        if cache_path is None:
            cache_path = os.path.join(os.path.dirname(__file__), "forsterite_vapor_cache.npz")
        d = np.load(cache_path)
        self.rho = d["rho"]
        self.T = d["T"]
        self.log_rho = np.log10(self.rho)
        self.log_T = np.log10(self.T)
        self.P = np.maximum(d["P"], 1e-30)
        self.U = d["U"]
        self.S = d["S"]
        self._interp_logP = RegularGridInterpolator(
            (self.log_T, self.log_rho), np.log10(self.P), bounds_error=False, fill_value=None
        )
        self._interp_U = RegularGridInterpolator(
            (self.log_T, self.log_rho), self.U, bounds_error=False, fill_value=None
        )
        self._interp_S = RegularGridInterpolator(
            (self.log_T, self.log_rho), self.S, bounds_error=False, fill_value=None
        )

    def eval(self, rho: float | np.ndarray, T: float | np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        r_arr, t_arr = np.broadcast_arrays(np.asarray(rho, float), np.asarray(T, float))
        pts = np.stack([np.log10(t_arr), np.log10(r_arr)], axis=-1)
        P = 10.0 ** self._interp_logP(pts)
        U = self._interp_U(pts)
        S = self._interp_S(pts)
        return P, U, S

    def gamma_ad_and_cs(self, rho: float, T: float, eps: float = 0.01) -> dict[str, float]:
        """Compute exact adiabatic index Gamma_ad = (d ln P / d ln rho)_S and c_s = sqrt(Gamma_ad P / rho)."""
        lr = np.log10(rho)
        lt = np.log10(T)
        d = eps
        # Central finite differences in ln(rho) and ln(T)
        ln_d = d * np.log(10.0)
        P0, U0, S0 = self.eval(rho, T)
        Pp, _, Sp_r = self.eval(10 ** (lr + d), T)
        Pm, _, Sm_r = self.eval(10 ** (lr - d), T)
        Pt_p, Ut_p, St_p = self.eval(rho, 10 ** (lt + d))
        Pt_m, Ut_m, St_m = self.eval(rho, 10 ** (lt - d))

        dlnP_dlnr_T = float(np.asarray((np.log(Pp) - np.log(Pm)) / (2.0 * ln_d)).item())
        dlnP_dlnT_r = float(np.asarray((np.log(Pt_p) - np.log(Pt_m)) / (2.0 * ln_d)).item())
        dS_dlnr_T = float(np.asarray((Sp_r - Sm_r) / (2.0 * ln_d)).item())
        dS_dlnT_r = float(np.asarray((St_p - St_m) / (2.0 * ln_d)).item())
        # Along constant S: dlnT/dlnr|_S = - (dS/dlnr)_T / (dS/dlnT)_r
        dlnT_dlnr_S = -dS_dlnr_T / max(dS_dlnT_r, 1e-30)
        gamma_ad = float(dlnP_dlnr_T + dlnP_dlnT_r * dlnT_dlnr_S)
        P0_f = float(np.asarray(P0).item())
        U0_f = float(np.asarray(U0).item())
        S0_f = float(np.asarray(S0).item())
        Ut_p_f = float(np.asarray(Ut_p).item())
        Ut_m_f = float(np.asarray(Ut_m).item())
        cs = float(np.sqrt(max(gamma_ad * P0_f / rho, 0.0)))
        cv = float((Ut_p_f - Ut_m_f) / (2.0 * T * ln_d))
        mu_eff = float(rho * 1.380649e-16 * T / (P0_f * 1.67262192e-24))
        return {
            "P_dyn": P0_f,
            "P_bar": P0_f / 1e6,
            "U_erg_g": U0_f,
            "S_erg_gK": S0_f,
            "gamma_ad": gamma_ad,
            "dlnT_dlnr_S": float(dlnT_dlnr_S),
            "cs_cm_s": cs,
            "cv_erg_gK": cv,
            "mu_eff_mp": mu_eff,
        }

    def trace_adiabat(self, rho0: float, T0: float, rho_grid: np.ndarray) -> dict[str, np.ndarray]:
        """Trace exact isentrope S(rho, T) = S(rho0, T0) over rho_grid."""
        from scipy.optimize import brentq

        _, _, S0 = self.eval(rho0, T0)
        S_target = float(np.asarray(S0).item())
        T_out = np.empty_like(rho_grid, dtype=float)
        P_out = np.empty_like(rho_grid, dtype=float)
        gam_out = np.empty_like(rho_grid, dtype=float)
        mu_out = np.empty_like(rho_grid, dtype=float)
        T_lo_tab, T_hi_tab = float(self.T[0]), float(self.T[-1])
        for k, r in enumerate(rho_grid):
            def f(lt):
                return float(np.asarray(self.eval(r, 10.0 ** lt)[2]).item()) - S_target
            # Bracket near T0 and fall back to table range
            try:
                lt_sol = brentq(f, np.log10(T_lo_tab * 1.001), np.log10(T_hi_tab * 0.999), xtol=1e-6)
                Tk = 10.0 ** lt_sol
            except ValueError:
                Tk = np.nan
            T_out[k] = Tk
            if np.isfinite(Tk):
                res = self.gamma_ad_and_cs(float(r), Tk)
                P_out[k] = res["P_dyn"]
                gam_out[k] = res["gamma_ad"]
                mu_out[k] = res["mu_eff_mp"]
            else:
                P_out[k] = np.nan
                gam_out[k] = np.nan
                mu_out[k] = np.nan
        # Fit effective polytropic index log P vs log rho where valid
        m = np.isfinite(P_out) & (P_out > 0)
        gam_fit = float(np.polyfit(np.log(rho_grid[m]), np.log(P_out[m]), 1)[0]) if m.sum() >= 3 else np.nan
        return {
            "rho": rho_grid,
            "T": T_out,
            "P": P_out,
            "gamma_ad": gam_out,
            "mu_eff": mu_out,
            "S0": np.array(S_target),
            "gamma_eff_fit": np.array(gam_fit),
        }

    def temp_after_delta_u(self, rho: float, T_init: float, delta_u_erg_g: float) -> float:
        """Solve U(rho, T) = U(rho, T_init) + delta_u_erg_g for post-shock/BL temperature."""
        from scipy.optimize import brentq

        _, U0, _ = self.eval(rho, T_init)
        U_target = float(np.asarray(U0).item()) + delta_u_erg_g
        lt_min, lt_max = np.log10(self.T[0] * 1.001), np.log10(self.T[-1] * 0.999)
        return 10.0 ** brentq(lambda lt: float(np.asarray(self.eval(rho, 10.0 ** lt)[1]).item()) - U_target, lt_min, lt_max, xtol=1e-6)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    sesame_path = os.path.join(here, "NEW-SESAME-STD-NOTENSION.TXT")
    out_npz = os.path.join(here, "forsterite_vapor_cache.npz")
    if os.path.isfile(sesame_path):
        cache = build_vapor_cache(sesame_path, out_npz)
        size_kb = os.path.getsize(out_npz) / 1024.0
        print(f"Wrote {out_npz} ({size_kb:.1f} KB), shape P={cache['P'].shape}, "
              f"rho=[{cache['rho'][0]:.2e}, {cache['rho'][-1]:.2e}], "
              f"T=[{cache['T'][0]:.0f}, {cache['T'][-1]:.0f}] K")
    else:
        print(f"Using existing cache {out_npz} ({os.path.getsize(out_npz)/1024.0:.1f} KB)")

    eos = ForsteriteVaporEOS(out_npz)
    print("\n--- Vapor-phase diagnostics (Stewart M-ANEOS forsterite) ---")
    for rho0 in [1e-4, 1e-3, 1e-2]:
        for T0 in [4000.0, 5000.0, 6000.0, 8000.0, 10000.0]:
            d = eos.gamma_ad_and_cs(rho0, T0)
            print(f"rho={rho0:.0e} T={T0:5.0f}K: P={d['P_bar']:8.2f} bar  "
                  f"Gamma_ad={d['gamma_ad']:.3f}  mu={d['mu_eff_mp']:5.1f}  "
                  f"cs={d['cs_cm_s']/1e5:.2f} km/s  cv={d['cv_erg_gK']/1e7:.2f} J/g/K")

    # Verify boundary-layer energy release delta_u = 0.5 * R^2 * (Omega_K - Omega_E)^2
    G, M_E, R_E = 6.67430e-8, 5.9722e27, 6.371e8
    print("\n--- Boundary-layer heating temperature (from T_init = 3500 K, rho = 1e-3 g/cm^3) ---")
    for R_mult in [1.0, 1.3, 1.75]:
        R = R_mult * R_E
        OmK = np.sqrt(G * M_E / R**3)
        for P_hr in [2.3, 4.05, 5.0]:
            OmE = 2 * np.pi / (P_hr * 3600.0)
            if OmE >= OmK:
                continue
            du = 0.5 * R**2 * (OmK - OmE) ** 2
            du_eV_nuc = du * 1.67262192e-24 / 1.60217663e-12
            T_bl = eos.temp_after_delta_u(1e-3, 3500.0, du)
            print(f"R_BL={R_mult:.2f} R_E, P_E={P_hr:.2f} hr: du={du/1e10:.2f} MJ/kg ({du_eV_nuc:.3f} eV/nuc) -> T_BL={T_bl:.0f} K")

    # Trace adiabat from T0=6000 K, rho0=1e-3 down to 1e-9 g/cm^3
    rgrid = np.logspace(-3, -9, 13)
    ad = eos.trace_adiabat(1e-3, 6000.0, rgrid)
    print(f"\n--- Adiabat from (1e-3 g/cm^3, 6000 K) -> fit Gamma_eff = {float(ad['gamma_eff_fit']):.4f} ---")
    for r, t, p, g, mu in zip(ad["rho"], ad["T"], ad["P"], ad["gamma_ad"], ad["mu_eff"]):
        print(f"  rho={r:.1e}  T={t:6.0f} K  P={p/1e6:9.3e} bar  Gamma_ad={g:.3f}  mu={mu:5.1f}")
