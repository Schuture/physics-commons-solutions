"""
Unified two-step core-shell wetting Classical Nucleation Theory (CNT) and
coupled multi-phase non-isothermal KJMA (Avrami) kinetics for high-pressure carbon.

Includes fast precomputed 2D thermodynamic spline tables (verified < 5e-4 eV/atom
against exact Brent root-finding) for rapid, high-resolution time integration up to N_t = 6400+.
"""

import numpy as np
from scipy import optimize, interpolate
from carbon_eos import (
    build_benedict_eos, phase_boundary_P, phase_boundary_T,
    V_to_rho, KB_EV, EV_A3_TO_GPA, GPA_TO_EV_A3
)


def build_eos_family():
    """
    4-member equilibrium EOS sensitivity family:
      - EOS-B:   Exact Benedict et al. (PRB 2014, Tables I-II) + 4e Sommerfeld liquid
      - EOS-S:   SNAP-calibrated triple point (900 GPa, 7500 K; 2401.08884)
      - EOS-Sun: Sun et al. (2026)-calibrated triple point (830 GPa, 7200 K; 2611.06045)
      - EOS-R:   Revised high-P BC8 boundary hypothesis (P_dia-BC8(300K) = 1500 GPa)
    """
    eos_B = build_benedict_eos(liq_theta_factor=1.0, elec_scale_liq=1.0)

    def fit_shifts(P_tp_target, T_tp_target):
        def res(x):
            dphi_bc8, dphi_liq = x
            e = build_benedict_eos(bc8_phi_shift=dphi_bc8, liq_phi_shift=dphi_liq)
            Gd = e["diamond"].G_V_S_E_of_PT(P_tp_target, T_tp_target)[0]
            Gb = e["bc8"].G_V_S_E_of_PT(P_tp_target, T_tp_target)[0]
            Gl = e["liquid"].G_V_S_E_of_PT(P_tp_target, T_tp_target)[0]
            return [Gb - Gd, Gl - Gd]
        sol = optimize.root(res, [0.05, -0.05], tol=1e-10)
        assert sol.success
        return build_benedict_eos(bc8_phi_shift=sol.x[0], liq_phi_shift=sol.x[1]), tuple(sol.x)

    eos_S, shifts_S = fit_shifts(900.0, 7500.0)
    eos_Sun, shifts_Sun = fit_shifts(830.0, 7200.0)

    def res_R(dphi_bc8):
        e = build_benedict_eos(bc8_phi_shift=float(dphi_bc8))
        return e["bc8"].G_V_S_E_of_PT(1500.0, 300.0)[0] - e["diamond"].G_V_S_E_of_PT(1500.0, 300.0)[0]
    dphi_R = optimize.brentq(res_R, 0.0, 1.0)
    eos_R = build_benedict_eos(bc8_phi_shift=dphi_R, liq_phi_shift=0.0)

    return {
        "EOS-B": (eos_B, (0.0, 0.0)),
        "EOS-S": (eos_S, shifts_S),
        "EOS-Sun": (eos_Sun, shifts_Sun),
        "EOS-R": (eos_R, (dphi_R, 0.0)),
    }


class FastPhaseTable:
    """
    Bicubic spline interpolator for G(P, T) and V(P, T) of each carbon phase, plus 1D cubic
    splines for melting curves T_m(P), latent heats Delta_H_m(P), and V_s(P, T_m).
    Constructed in ~0.4-10 s; evaluates in microseconds with < 5e-4 eV/atom error.
    """

    def __init__(self, eos, P_grid=None, T_grid=None):
        self.eos = eos
        if P_grid is None:
            P_grid = np.concatenate([
                np.linspace(100.0, 1000.0, 10, endpoint=False),
                np.linspace(1000.0, 2600.0, 12, endpoint=False),
                np.linspace(2600.0, 5200.0, 10),
            ])
        if T_grid is None:
            T_grid = np.concatenate([
                np.linspace(300.0, 2000.0, 6, endpoint=False),
                np.linspace(2000.0, 9000.0, 16, endpoint=False),
                np.linspace(9000.0, 13000.0, 6),
            ])
        self.P_grid = P_grid
        self.T_grid = T_grid
        self.G_spl = {}
        self.V_spl = {}
        for name in ["diamond", "bc8", "sc", "liquid"]:
            ph = eos[name]
            Gm = np.empty((len(P_grid), len(T_grid)))
            Vm = np.empty((len(P_grid), len(T_grid)))
            for i, P in enumerate(P_grid):
                for j, T in enumerate(T_grid):
                    try:
                        G, V, _, _ = ph.G_V_S_E_of_PT(float(P), float(T))
                    except ValueError:
                        # Low-P, ultra-high-T spinodal corner (far inside liquid phase, solid unstable)
                        V = ph.p["V_max"]
                        F, _, _, _ = ph.F_P_S_E(V, float(T))
                        G = float(F) + float(P) * GPA_TO_EV_A3 * V
                    Gm[i, j] = G
                    Vm[i, j] = V
            self.G_spl[name] = interpolate.RectBivariateSpline(P_grid, T_grid, Gm, kx=3, ky=3)
            self.V_spl[name] = interpolate.RectBivariateSpline(P_grid, T_grid, Vm, kx=3, ky=3)

        # 1D melting curve splines for diamond, bc8, sc
        self.Tm_spl = {}
        self.dHm_spl = {}
        self.Vs_m_spl = {}
        P_m = np.linspace(50.0, 5200.0, 60)
        for sname in ["diamond", "bc8", "sc"]:
            Tms, dHms, Vms = np.empty(len(P_m)), np.empty(len(P_m)), np.empty(len(P_m))
            for i, P in enumerate(P_m):
                try:
                    Tm = phase_boundary_T(eos[sname], eos["liquid"], float(P), (250.0, 15000.0))
                except Exception:
                    Tm = 200.0
                _, Vs, Ss, _ = eos[sname].G_V_S_E_of_PT(float(P), Tm)
                _, _, Sl, _ = eos["liquid"].G_V_S_E_of_PT(float(P), Tm)
                Tms[i] = Tm
                dHms[i] = max(0.05, (Sl - Ss) * KB_EV * Tm)
                Vms[i] = Vs
            self.Tm_spl[sname] = interpolate.interp1d(P_m, Tms, kind="linear", fill_value="extrapolate")
            self.dHm_spl[sname] = interpolate.interp1d(P_m, dHms, kind="linear", fill_value="extrapolate")
            self.Vs_m_spl[sname] = interpolate.interp1d(P_m, Vms, kind="linear", fill_value="extrapolate")

    def GV(self, name, P, T):
        Pc = np.clip(P, self.P_grid[0], self.P_grid[-1])
        Tc = np.clip(T, self.T_grid[0], self.T_grid[-1])
        return float(self.G_spl[name](Pc, Tc)[0, 0]), float(self.V_spl[name](Pc, Tc)[0, 0])

    def melting(self, sname, P):
        Pc = float(np.clip(P, 50.0, 5200.0))
        return float(self.Tm_spl[sname](Pc)), float(self.dHm_spl[sname](Pc)), float(self.Vs_m_spl[sname](Pc))


class CarbonKineticsModel:
    """
    Two-step core-shell wetting CNT + coupled multi-phase non-isothermal KJMA kinetics.
    """

    def __init__(self, eos,
                 alpha_T_bc8=0.325,
                 alpha_T_dia=0.285,
                 alpha_T_sc=0.260,
                 sigma_ss_mult=1.40,
                 xi_wet=1.2,
                 E_hop_ss=2.2,
                 f_het_GB=0.12,
                 grain_size_nm=5.0,
                 delta_T_GB_premelt=900.0,
                 T0_vft_0=2100.0,
                 dT0_dP=0.16,
                 use_fast_table=True,
                 fast_table=None):
        self.eos = eos
        self.alpha_T_bc8 = alpha_T_bc8
        self.alpha_T_dia = alpha_T_dia
        self.alpha_T_sc = alpha_T_sc
        self.sigma_ss_mult = sigma_ss_mult
        self.xi_wet = xi_wet
        self.E_hop_ss = E_hop_ss
        self.f_het_GB = f_het_GB
        self.grain_size_nm = grain_size_nm
        self.delta_T_GB_premelt = delta_T_GB_premelt
        self.T0_vft_0 = T0_vft_0
        self.dT0_dP = dT0_dP
        if fast_table is not None:
            self.tab = fast_table
        else:
            self.tab = FastPhaseTable(eos) if use_fast_table else None

    def GV(self, name, P_gpa, T):
        if self.tab is not None:
            return self.tab.GV(name, P_gpa, T)
        G, V, _, _ = self.eos[name].G_V_S_E_of_PT(P_gpa, T)
        return G, V

    def melting_T_and_latent(self, solid_name, P_gpa):
        if self.tab is not None:
            return self.tab.melting(solid_name, P_gpa)
        ph_s = self.eos[solid_name]
        ph_l = self.eos["liquid"]
        try:
            Tm = phase_boundary_T(ph_s, ph_l, P_gpa, (250.0, 15000.0))
        except Exception:
            Tm = 200.0
        _, Vs, Ss, _ = ph_s.G_V_S_E_of_PT(P_gpa, Tm)
        _, _, Sl, _ = ph_l.G_V_S_E_of_PT(P_gpa, Tm)
        return Tm, max(0.05, (Sl - Ss) * KB_EV * Tm), Vs

    def sigma_sl(self, solid_name, P_gpa, T):
        Tm, dHm, Vs = self.melting_T_and_latent(solid_name, P_gpa)
        alpha = {"bc8": self.alpha_T_bc8, "diamond": self.alpha_T_dia, "sc": self.alpha_T_sc}[solid_name]
        t_fac = max(0.65, min(1.15, (T / max(Tm, 1500.0))**0.25))
        if solid_name == "diamond" and Tm < 3500.0:
            _, dHm_ref, _ = self.melting_T_and_latent("bc8", P_gpa)
            dHm_eff = max(dHm, 0.75 * dHm_ref)
        else:
            dHm_eff = dHm
        return alpha * dHm_eff * (Vs**(-2.0 / 3.0)) * t_fac

    def liquid_diffusivity(self, P_gpa, T):
        T0_vft = self.T0_vft_0 + self.dT0_dP * min(P_gpa, 5000.0)
        if T <= T0_vft + 50.0:
            return 1e-25
        _, Vl = self.GV("liquid", P_gpa, max(T, 3000.0))
        B_vft = 9000.0
        D0 = 13.0 * (Vl / 2.8)**1.5
        return D0 * np.exp(-B_vft / (T - T0_vft))

    def cnt_single_step(self, parent, child, P_gpa, T, f_het=1.0, dmu_GB_shift=0.0):
        G1, V1 = self.GV(parent, P_gpa, T)
        G2, V2 = self.GV(child, P_gpa, T)
        dmu = (G2 - G1) + dmu_GB_shift
        if dmu >= -1e-7:
            return dict(dG_star=np.inf, R_c=np.inf, N_c=np.inf, dg_V=0.0, dmu=dmu,
                        Z=0.0, f_plus=0.0, I_rate=0.0, v_grow=0.0, sigma=0.0)

        dg_V = dmu / V2
        solid = child if parent == "liquid" else parent
        sigma = self.sigma_sl(solid, P_gpa, T)
        R_c = -2.0 * sigma / dg_V
        dG_hom = (16.0 * np.pi / 3.0) * (sigma**3) / (dg_V**2)
        dG_star = f_het * dG_hom
        N_c = (4.0 * np.pi / 3.0) * (R_c**3) / V2

        Z = np.sqrt(abs(dmu) / (6.0 * np.pi * KB_EV * T * max(N_c, 1.0)))
        D_L_ns = self.liquid_diffusivity(P_gpa, T) * 1000.0
        lam = V2**(1.0 / 3.0)
        n_surf = 4.0 * np.pi * (R_c**2) / (V2**(2.0 / 3.0))
        f_plus = (6.0 * D_L_ns / (lam**2)) * max(n_surf, 1.0)
        v_grow = (D_L_ns / lam) * (1.0 - np.exp(dmu / (KB_EV * T)))

        rho_site = 1.0 / V1
        expo = dG_star / (KB_EV * T)
        I_rate = 0.0 if expo > 700.0 else rho_site * Z * f_plus * np.exp(-expo)
        return dict(
            dG_star=dG_star, dG_hom=dG_hom, R_c=R_c, N_c=N_c, dg_V=dg_V, dmu=dmu,
            Z=Z, f_plus=f_plus, I_rate=I_rate, v_grow=v_grow, sigma=sigma
        )

    def core_shell_barrier(self, child, P_gpa, T):
        Gd, Vd = self.GV("diamond", P_gpa, T)
        Gb, Vb = self.GV(child, P_gpa, T)
        Gl, Vl = self.GV("liquid", P_gpa, T)

        if Gb >= Gd:
            return dict(dG_star=np.inf, R_B=np.inf, delta=0.0, R_L=np.inf, N_tot=np.inf, dG_direct=np.inf)

        dg_dB = (Gb - Gd) / Vb
        dg_dL = (Gl - Gd) / Vl

        sig_dL = self.sigma_sl("diamond", P_gpa, T)
        sig_BL = self.sigma_sl(child, P_gpa, T)
        sig_dB = self.sigma_ss_mult * (sig_dL + sig_BL)
        S_wet = sig_dB - sig_dL - sig_BL

        R_dir = -2.0 * sig_dB / dg_dB
        dG_direct = (16.0 * np.pi / 3.0) * (sig_dB**3) / (dg_dB**2)

        if dg_dL <= 0.0:
            c1 = self.cnt_single_step("diamond", "liquid", P_gpa, T, f_het=1.0)
            c2 = self.cnt_single_step("liquid", child, P_gpa, T, f_het=1.0)
            return dict(
                dG_star=max(c1["dG_star"], c2["dG_star"]),
                R_B=c2["R_c"], delta=max(0.0, c1["R_c"] - c2["R_c"]),
                R_L=max(c1["R_c"], c2["R_c"]),
                N_tot=max(c1["N_c"], c2["N_c"]),
                dG_direct=dG_direct, regime="superheated_two_step"
            )

        xi = self.xi_wet

        def dG_func(R_B, delta):
            R_L = R_B + delta
            return (
                (4.0 * np.pi / 3.0) * (R_B**3) * dg_dB
                + (4.0 * np.pi / 3.0) * (R_L**3 - R_B**3) * dg_dL
                + 4.0 * np.pi * (R_B**2) * sig_BL
                + 4.0 * np.pi * (R_L**2) * sig_dL
                + 4.0 * np.pi * (R_B**2) * S_wet * np.exp(-delta / xi)
            )

        def optimal_delta(R_B):
            def g(d):
                RL = R_B + d
                return (RL**2) * dg_dL + 2.0 * RL * sig_dL - (R_B**2 * S_wet / xi) * np.exp(-d / xi)
            if g(0.0) >= 0.0:
                return 0.0
            d_hi = 1.0
            while g(d_hi) < 0.0 and d_hi < 50.0:
                d_hi *= 2.0
            return optimize.brentq(g, 0.0, d_hi, xtol=1e-10)

        R_upper = max(5.0, min(80.0, 2.5 * R_dir))
        res = optimize.minimize_scalar(lambda r: -dG_func(r, optimal_delta(r)),
                                       bounds=(0.5, R_upper), method="bounded", options={"xatol": 1e-6})
        R_star = float(res.x)
        d_star = optimal_delta(R_star)
        dG_star = -float(res.fun)
        RL_star = R_star + d_star
        N_core = (4.0 * np.pi / 3.0) * (R_star**3) / Vb
        N_shell = (4.0 * np.pi / 3.0) * (RL_star**3 - R_star**3) / Vl
        return dict(
            dG_star=dG_star, R_B=R_star, delta=d_star, R_L=RL_star,
            N_core=N_core, N_shell=N_shell, N_tot=N_core + N_shell,
            dG_direct=dG_direct, regime="submelting_wetted"
        )

    def rates_at_PT(self, P_gpa, T, microstructure="single_crystal", grain_size_nm=None, f_het_liq_to_solid=1.0):
        if grain_size_nm is None:
            grain_size_nm = self.grain_size_nm

        c_dL_hom = self.cnt_single_step("diamond", "liquid", P_gpa, T, f_het=1.0)
        I_dL = c_dL_hom["I_rate"]
        v_dL = c_dL_hom["v_grow"]

        if microstructure in ("ncd", "polycrystal"):
            f_GB_vol = min(0.30, 3.0 * 0.35 / max(grain_size_nm, 2.0))
            dmu_GB = -self.delta_T_GB_premelt * 3.0 * KB_EV * min(1.0, (5.0 / max(grain_size_nm, 5.0))**0.25)
            c_dL_gb = self.cnt_single_step("diamond", "liquid", P_gpa, T, f_het=self.f_het_GB, dmu_GB_shift=dmu_GB)
            I_dL = I_dL + f_GB_vol * c_dL_gb["I_rate"]
            if c_dL_hom["dmu"] < 0:
                v_dL = max(v_dL, c_dL_gb["v_grow"])
            else:
                v_dL = max(v_dL, 0.35 * c_dL_gb["v_grow"])

        c_Lb = self.cnt_single_step("liquid", "bc8", P_gpa, T, f_het=f_het_liq_to_solid)
        c_Lsc = self.cnt_single_step("liquid", "sc", P_gpa, T, f_het=f_het_liq_to_solid)
        c_Ld = self.cnt_single_step("liquid", "diamond", P_gpa, T, f_het=f_het_liq_to_solid)

        I_db_dir, v_db_dir = 0.0, 0.0
        # Direct/wetted solid-solid diamond -> BC8 is only non-negligible below T_m^meta when barrier < ~60 kB T
        # (above T_m^meta, the two-step d->L->BC8 channel already handles it directly without double-counting!)
        if c_dL_hom["dmu"] > 0.0 and T > 2500.0 and P_gpa > 1100.0:
            Gd, Vd = self.GV("diamond", P_gpa, T)
            Gb, Vb = self.GV("bc8", P_gpa, T)
            if Gb < Gd:
                sig_dL = self.sigma_sl("diamond", P_gpa, T)
                sig_BL = self.sigma_sl("bc8", P_gpa, T)
                dg_dB = (Gb - Gd) / Vb
                dG_lb = (16.0 * np.pi / 3.0) * ((sig_dL + sig_BL)**3) / (dg_dB**2)
                if dG_lb / (KB_EV * T) < 75.0:
                    cs = self.core_shell_barrier("bc8", P_gpa, T)
                    expo = cs["dG_star"] / (KB_EV * T)
                    if expo < 120.0:
                        D_L_ns = self.liquid_diffusivity(P_gpa, T) * 1000.0
                        lam = Vb**(1.0 / 3.0)
                        f_hop = 6.0 * D_L_ns / (lam**2) if cs["delta"] > 0.3 else 4e4 * np.exp(-self.E_hop_ss / (KB_EV * T))
                        I_db_dir = (1.0 / Vd) * 0.05 * f_hop * np.exp(-expo)
                        v_db_dir = (D_L_ns / lam if cs["delta"] > 0.3 else lam * f_hop) * (1.0 - np.exp((Gb - Gd) / (KB_EV * T)))

        return dict(
            I_dL=I_dL, v_dL=v_dL, dmu_dL=c_dL_hom["dmu"],
            I_Lb=c_Lb["I_rate"], v_Lb=c_Lb["v_grow"], dG_Lb=c_Lb["dG_star"],
            I_Lsc=c_Lsc["I_rate"], v_Lsc=c_Lsc["v_grow"], dG_Lsc=c_Lsc["dG_star"],
            I_Ld=c_Ld["I_rate"], v_Ld=c_Ld["v_grow"],
            I_db_dir=I_db_dir, v_db_dir=v_db_dir,
        )

    def integrate_kjma_path(self, t_grid, P_grid, T_grid,
                            X0=(1.0, 0.0, 0.0, 0.0),
                            microstructure="single_crystal",
                            grain_size_nm=5.0,
                            f_het_liq_to_solid=1.0,
                            latent_heat_coupling=False,
                            dT_dt_ext=None):
        n = len(t_grid)
        X_hist = np.zeros((n, 4))
        T_hist = np.array(T_grid, dtype=float).copy()
        X = np.array(X0, dtype=float)
        X_hist[0] = X

        q = np.zeros((5, 3))
        R_seed = 4.0

        T_cur = float(T_hist[0])
        for i in range(n - 1):
            dt = float(t_grid[i + 1] - t_grid[i])
            P_mid = 0.5 * (P_grid[i] + P_grid[i + 1])
            T_mid = T_cur if latent_heat_coupling else 0.5 * (T_grid[i] + T_grid[i + 1])

            r = self.rates_at_PT(P_mid, T_mid, microstructure=microstructure,
                                 grain_size_nm=grain_size_nm, f_het_liq_to_solid=f_het_liq_to_solid)

            n_sub = 1
            if r["I_Lb"] * dt > 1e-12 or r["I_dL"] * dt > 1e-12 or r["I_Lsc"] * dt > 1e-12 or np.any(q[:, 2] > 1e-8):
                n_sub = 4

            h = dt / n_sub
            for _ in range(n_sub):
                if latent_heat_coupling and n_sub > 1:
                    r = self.rates_at_PT(P_mid, T_cur, microstructure=microstructure,
                                         grain_size_nm=grain_size_nm, f_het_liq_to_solid=f_het_liq_to_solid)

                Xd, Xl, Xb, Xsc = X
                chans = [
                    (0, 1, r["I_dL"],    r["v_dL"]),
                    (1, 2, r["I_Lb"],    r["v_Lb"]),
                    (1, 3, r["I_Lsc"],   r["v_Lsc"]),
                    (1, 0, r["I_Ld"],    r["v_Ld"]),
                    (0, 2, r["I_db_dir"], r["v_db_dir"]),
                ]

                dX = np.zeros(4)
                for ci, (pi, qi_idx, I_c, v_c) in enumerate(chans):
                    if X[pi] <= 1e-12 or (I_c <= 0.0 and q[ci, 2] <= 0.0) or v_c <= 0.0:
                        if v_c <= 0.0:
                            q[ci, :] = 0.0
                        continue
                    I_eff = min(I_c, 1e-2 / max(h, 1e-6))
                    dq0 = X[pi] * I_eff * h
                    q0_new = min(q[ci, 0] + dq0, 1e-2)
                    q1_new = min(q[ci, 1] + v_c * 0.5 * (q[ci, 0] + q0_new) * h + R_seed * dq0, 1e6)
                    q2_new = min(q[ci, 2] + 2.0 * v_c * 0.5 * (q[ci, 1] + q1_new) * h + (R_seed**2) * dq0, 1e12)
                    dOmega = 4.0 * np.pi * v_c * 0.5 * (q[ci, 2] + q2_new) * h + (4.0 * np.pi / 3.0) * (R_seed**3) * dq0
                    q[ci, 0], q[ci, 1], q[ci, 2] = q0_new, q1_new, q2_new

                    frac_tr = X[pi] * (-np.expm1(-min(dOmega, 50.0)))
                    dX[pi] -= frac_tr
                    dX[qi_idx] += frac_tr

                if microstructure in ("ncd", "polycrystal") and Xd > 1e-9 and (Xb > 1e-5 or Xsc > 1e-5):
                    d_g_A = max(grain_size_nm, 5.0) * 10.0
                    if Xb > 1e-5 and r["v_Lb"] > 0 and r["I_dL"] > 1e-12:
                        rate_int = (3.0 * r["v_Lb"] / d_g_A) * (Xb**(2.0 / 3.0))
                        tr_db = Xd * (-np.expm1(-min(rate_int * h, 50.0)))
                        dX[0] -= tr_db
                        dX[2] += tr_db
                    if Xsc > 1e-5 and r["v_Lsc"] > 0 and r["I_dL"] > 1e-12:
                        rate_int = (3.0 * r["v_Lsc"] / d_g_A) * (Xsc**(2.0 / 3.0))
                        tr_dsc = Xd * (-np.expm1(-min(rate_int * h, 50.0)))
                        dX[0] -= tr_dsc
                        dX[3] += tr_dsc

                for p_idx in range(4):
                    if X[p_idx] + dX[p_idx] < 0.0 and dX[p_idx] < 0.0:
                        dX *= (X[p_idx] / (-dX[p_idx]))

                X = np.clip(X + dX, 0.0, 1.0)
                X /= np.sum(X)

                if latent_heat_coupling:
                    _, dHm_b, _ = self.melting_T_and_latent("bc8", P_mid)
                    _, dHm_d, _ = self.melting_T_and_latent("diamond", P_mid)
                    Cp_ev = 3.5 * KB_EV
                    dT_lat = (dHm_b * dX[2] + dHm_d * dX[0] + dHm_b * dX[3]) / Cp_ev
                    ext_rate = dT_dt_ext(t_grid[i] + 0.5 * dt) if callable(dT_dt_ext) else (T_grid[i + 1] - T_grid[i]) / dt
                    T_cur = max(300.0, T_cur + ext_rate * h + dT_lat)

            X_hist[i + 1] = X
            if latent_heat_coupling:
                T_hist[i + 1] = T_cur

        return X_hist, T_hist
