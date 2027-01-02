"""
Unified 1D Slab-Halo Diffusion-Advection-Spallation Nuclear Transport Solver for PC-003218.

Models the coupled primary + secondary nuclear network {p, 4He, 3He, C, N, O, B}
in rigidity R [GV] with exact relativistic beta(R), exact E_k/n-conserving fragmentation
Jacobians (crucial for 4He -> 3He where R_4He = (4/3) R_3He!), energy-dependent
inelastic cross sections (including high-energy logarithmic rise above ~100 GeV/n),
and force-field solar modulation (Gleeson & Axford 1968).

Calibrated jointly to:
  - AMS-02 B/C(R) (2023PhRvL.130u1002A, 2.27 - 2071 GV)
  - AMS-02 3He/4He(R) (2024PhRvL.13261001A, 2.03 - 20.3 GV)
  - AMS-02 C/O(R) & He/O(R) (2021PhR...894....1A, 2.27 - 2324 GV)
"""
import json
import os
import numpy as np
from scipy.optimize import minimize

# Constants
MP_GEV = 0.938272088
MP_G = 1.67262192369e-24
C_CM_S = 2.99792458e10
KPC_CM = 3.085677581491367e21
MB_TO_CM2 = 1e-27

# Galactic gas disk surface density (Ferriere 2001; Evoli et al. 2019, 2020):
# mu_d = 2 * h_d * n_H * (1.4 m_p) = 2.3 mg/cm^2 -> per H atom (10% He ISM):
MU_D_G_CM2 = 2.3e-3
M_ISM_PER_H = 1.4 * MP_G  # mean ISM mass per hydrogen nucleus (n_He/n_H = 0.1)

# Nuclear species properties: (A, Z)
SPECIES = {
    "p": (1.0, 1.0),
    "He4": (4.0, 2.0),
    "He3": (3.0, 2.0),
    "B": (10.8, 5.0),
    "C": (12.0, 6.0),
    "N": (14.0, 7.0),
    "O": (16.0, 8.0),
    "Heavy": (28.0, 14.0),  # Effective lumped Ne+Mg+Si+Fe primary feed into O, N, C, B (AMS-02 Ne+Mg+Si+Fe/O ~ 0.63)
    "Fe": (56.0, 26.0),
}


def beta_of_R(R_GV, A, Z):
    """Exact relativistic velocity v/c for nucleus (A, Z) at rigidity R [GV]."""
    R = np.asarray(R_GV, dtype=np.float64)
    m_over_Z = (A * MP_GEV) / Z
    return R / np.sqrt(R ** 2 + m_over_Z ** 2)


def ekn_of_R(R_GV, A, Z):
    """Exact kinetic energy per nucleon E_k/n [GeV/n] at rigidity R [GV]."""
    R = np.asarray(R_GV, dtype=np.float64)
    p_per_n = (Z / A) * R
    return np.sqrt(p_per_n ** 2 + MP_GEV ** 2) - MP_GEV


def R_of_ekn(Ekn_GeV, A, Z):
    """Exact rigidity R [GV] at kinetic energy per nucleon E_k/n [GeV/n]."""
    E = np.asarray(Ekn_GeV, dtype=np.float64)
    p_per_n = np.sqrt(E ** 2 + 2.0 * MP_GEV * E)
    return (A / Z) * p_per_n


def inelastic_sigma_mb(species, Ekn_GeV, scale=1.0, p_base_mb=29.0):
    """
    Effective inelastic destruction cross section per ISM H atom (90% H + 10% He target;
    Coste et al. 2012 A&A 539 A88 [1108.4349], Genolini et al. 2018 [1803.04686],
    Evoli et al. 2019 [1904.10220]).
    For protons, p_base_mb = 29.0 mb incorporates leading-nucleon elasticity:
      sigma_eff,p = (1 - <z^(gamma-1)>) * sigma_inel,p,ISM ~ 0.71 * 41 mb = 29.0 mb
    (catastrophic limit p_base_mb = 41.0 mb is bracketed explicitly in part3_diagnostics.py).
    For 4He, sigma_inel(4He+p) ~ 108 mb + 0.1 * 220 mb (He target) = 130.0 mb per ISM H atom.
    Includes mild logarithmic Glauber/PDG rise above 100 GeV/n.
    """
    E = np.maximum(np.asarray(Ekn_GeV, dtype=np.float64), 0.1)
    ln_hi = np.maximum(np.log(E / 100.0), 0.0)
    base_mb = {
        "p": p_base_mb * (1.0 + 0.045 * ln_hi + 0.0025 * (ln_hi ** 2)),
        "He4": 130.0 * (1.0 + 0.022 * ln_hi + 0.0010 * (ln_hi ** 2)),
        "He3": 107.0 * (1.0 + 0.025 * ln_hi + 0.0011 * (ln_hi ** 2)),
        "B": 270.0 * (1.0 + 0.014 * ln_hi),
        "C": 285.0 * (1.0 + 0.013 * ln_hi),
        "N": 315.0 * (1.0 + 0.012 * ln_hi),
        "O": 345.0 * (1.0 + 0.012 * ln_hi),
        "Heavy": 540.0 * (1.0 + 0.010 * ln_hi),
        "Fe": 840.0 * (1.0 + 0.008 * ln_hi),
    }
    return scale * base_mb[species]


def partial_sigma_mb(parent, child, Ekn_GeV, scale=1.0):
    """
    Effective cumulative spallation production cross sections (including ghost-nucleus decay chains,
    per ISM H atom with 10% He target; Coste+12 [1108.4349] App. B, Genolini+18 [1803.04686],
    Evoli+19 [1904.10220]):
      - 4He -> 3He + 3H (3H -> 3He): 64.0 mb out of 130.0 mb inelastic (49.2% Z=2 retention,
        matching Coste+12 App. B 48-52% physical branching ratio!)
      - C, O -> 3He (+3H): 20, 22 mb (~15% of 3He); Heavy (NeMgSiFe) -> 3He: 35 mb (~10%, Coste+12!)
      - C -> B: 72 mb, N -> B: 38 mb, O -> B: 34 mb, Heavy -> B: 28 mb (Genolini+18 + 10% ISM He)
    """
    E = np.maximum(np.asarray(Ekn_GeV, dtype=np.float64), 0.1)
    he_e_dep = 1.0 - 0.10 * np.exp(-E / 1.2)
    table = {
        ("He4", "He3"): 64.0 * he_e_dep,
        ("C", "He3"): 20.0 * np.ones_like(E),
        ("O", "He3"): 22.0 * np.ones_like(E),
        ("Heavy", "He3"): 35.0 * np.ones_like(E),
        ("C", "B"): 72.0 * np.ones_like(E),
        ("N", "B"): 38.0 * np.ones_like(E),
        ("O", "B"): 34.0 * np.ones_like(E),
        ("Heavy", "B"): 28.0 * np.ones_like(E),
        ("O", "C"): 72.0 * np.ones_like(E),
        ("N", "C"): 48.0 * np.ones_like(E),
        ("Heavy", "C"): 36.0 * np.ones_like(E),
        ("O", "N"): 60.0 * np.ones_like(E),
        ("Heavy", "N"): 30.0 * np.ones_like(E),
        ("Heavy", "O"): 65.0 * np.ones_like(E),
    }
    return scale * table[(parent, child)]


class NuclearTransportModel:
    """
    1D slab-halo diffusion-advection-spallation transport solver for GCR nuclei.
    Diffusion coefficient:
      D(R, beta) = D0 * beta^eta * (R/R0)^delta1 * [1 + (R_l/R)^2]^(delta1/2)
                   * [1 + (R/Rb)^(1/s_b)]^(-(delta1-delta2)*s_b)
    with force-field solar modulation phi_GV and lossless per-grid kernel caching.
    """
    def __init__(self, D0_over_H=5.5e27, H_kpc=4.0, delta1=0.55, delta2=0.33,
                 Rb_GV=200.0, s_b=0.15, Rl_GV=0.0, eta=1.0, v_w_km_s=0.0,
                 phi_GV=0.60, xs_scale=1.0, he3_prod_scale=1.0, b_prod_scale=1.0,
                 p_base_mb=29.0):
        self.D0_over_H = float(D0_over_H)
        self.H_kpc = float(H_kpc)
        self.H_cm = self.H_kpc * KPC_CM
        self.D0 = self.D0_over_H * self.H_kpc
        self.delta1 = float(delta1)
        self.delta2 = float(delta2)
        self.Rb_GV = float(Rb_GV)
        self.s_b = float(s_b)
        self.Rl_GV = float(Rl_GV)
        self.eta = float(eta)
        self.v_w_km_s = float(v_w_km_s)
        self.phi_GV = float(phi_GV)
        self.xs_scale = float(xs_scale)
        self.he3_prod_scale = float(he3_prod_scale)
        self.b_prod_scale = float(b_prod_scale)
        self.p_base_mb = float(p_base_mb)
        self._grid_cache = {}
        self._mod_cache = {}

    def D(self, R_GV, A=12.0, Z=6.0):
        R = np.asarray(R_GV, dtype=np.float64)
        beta = beta_of_R(R, A, Z)
        base = self.D0 * (beta ** self.eta) * ((R / 4.0) ** self.delta1)
        if self.Rl_GV > 0.0:
            # Smooth low-rigidity diffusion turnover (Genolini+19 / Weinrich+20 BIG model)
            base = base * ((1.0 + (self.Rl_GV / R) ** 2) ** (0.5 * self.delta1))
        if abs(self.delta1 - self.delta2) < 1e-12 or self.Rb_GV <= 0:
            return base
        x = np.log(R / self.Rb_GV) / self.s_b
        lt = np.where(x > 30.0, x, np.log1p(np.exp(np.clip(x, -60.0, 30.0))))
        return base * np.exp(-(self.delta1 - self.delta2) * self.s_b * lt)

    def X_esc(self, R_GV, A=12.0, Z=6.0):
        """Effective escape grammage X_esc(R) [g/cm^2] in 1D slab halo with wind v_w."""
        beta = beta_of_R(R_GV, A, Z)
        v_cm = beta * C_CM_S
        D_val = self.D(R_GV, A=A, Z=Z)
        v_w_cm = self.v_w_km_s * 1e5
        if v_w_cm > 1e2:
            z = v_w_cm * self.H_cm / D_val
            return (MU_D_G_CM2 * v_cm / (2.0 * v_w_cm)) * (-np.expm1(-np.clip(z, 0.0, 50.0)))
        return MU_D_G_CM2 * v_cm * self.H_cm / (2.0 * D_val)

    def _grammage_inv_inel(self, species, R_GV):
        A, Z = SPECIES[species]
        Ekn = ekn_of_R(R_GV, A, Z)
        sig = inelastic_sigma_mb(species, Ekn, scale=self.xs_scale, p_base_mb=self.p_base_mb) * MB_TO_CM2
        return sig / M_ISM_PER_H  # [cm^2 / g]

    def _grammage_inv_prod(self, parent, child, R_child_GV):
        Ac, Zc = SPECIES[child]
        Ekn = ekn_of_R(R_child_GV, Ac, Zc)
        sc = self.xs_scale
        if child == "He3":
            sc *= self.he3_prod_scale
        elif child == "B":
            sc *= self.b_prod_scale
        sig = partial_sigma_mb(parent, child, Ekn, scale=sc) * MB_TO_CM2
        return sig / M_ISM_PER_H  # [cm^2 / g]

    def _get_grid_kernels(self, R):
        key = (len(R), float(R[0]), float(R[1]), float(R[-1]))
        if key not in self._grid_cache:
            lnR = np.log(R)
            X_tot = {}
            for sp in ("p", "He4", "He3", "B", "C", "N", "O", "Heavy"):
                A, Z = SPECIES[sp]
                X_tot[sp] = 1.0 / (1.0 / self.X_esc(R, A=A, Z=Z) + self._grammage_inv_inel(sp, R))
            prod = {}
            for p_sp, c_sp in (
                ("Heavy", "O"), ("O", "N"), ("Heavy", "N"),
                ("O", "C"), ("N", "C"), ("Heavy", "C"),
                ("C", "B"), ("N", "B"), ("O", "B"), ("Heavy", "B"),
                ("He4", "He3"), ("C", "He3"), ("O", "He3"), ("Heavy", "He3"),
            ):
                prod[(p_sp, c_sp)] = self._grammage_inv_prod(p_sp, c_sp, R)
            self._grid_cache[key] = (lnR, X_tot, prod)
        return self._grid_cache[key]

    def propagate_network(self, R_grid, Q_dict):
        """
        Solve the exact hierarchical nuclear transport network on rigidity grid R_grid [GV]
        given primary source injection spectra Q_dict[sp](R) for sp in {'p', 'He4', 'C', 'N', 'O'}.
        Returns dict of local interstellar (LIS) fluxes J_LIS[sp](R) (dN/dR) for
        {'p', 'He4', 'He3', 'He', 'C', 'N', 'O', 'B', 'Heavy'}.
        """
        R = np.asarray(R_grid, dtype=np.float64)
        lnR, X_tot, prod = self._get_grid_kernels(R)
        out = {}

        def map_parent_flux(parent_sp, child_sp, J_parent):
            Ap, Zp = SPECIES[parent_sp]
            Ac, Zc = SPECIES[child_sp]
            fac = (Ap / Zp) / (Ac / Zc)  # R_parent = fac * R_child
            if abs(fac - 1.0) < 1e-12:
                return J_parent
            R_p = fac * R
            lnJp = np.log(np.maximum(J_parent, 1e-300))
            slope_top = (lnJp[-1] - lnJp[-2]) / (lnR[-1] - lnR[-2])
            lnRp = lnR + np.log(fac)
            lnJp_mapped = np.where(
                R_p <= R[-1],
                np.interp(lnRp, lnR, lnJp),
                lnJp[-1] + slope_top * (lnRp - lnR[-1]),
            )
            return fac * np.exp(lnJp_mapped)

        # 1. Protons
        out["p"] = Q_dict["p"](R) * X_tot["p"]

        # 2. Heavy (lumped Ne+Mg+Si+Fe, default 0.63 * O) -> O -> N -> C -> B
        q_O = Q_dict["O"](R)
        q_hvy = Q_dict["Heavy"](R) if "Heavy" in Q_dict else 0.63 * q_O
        out["Heavy"] = q_hvy * X_tot["Heavy"]

        sec_O = prod[("Heavy", "O")] * map_parent_flux("Heavy", "O", out["Heavy"])
        out["O"] = (q_O + sec_O) * X_tot["O"]
        sec_N = (
            prod[("O", "N")] * map_parent_flux("O", "N", out["O"])
            + prod[("Heavy", "N")] * map_parent_flux("Heavy", "N", out["Heavy"])
        )
        out["N"] = (Q_dict["N"](R) + sec_N) * X_tot["N"]
        sec_C = (
            prod[("O", "C")] * map_parent_flux("O", "C", out["O"])
            + prod[("N", "C")] * map_parent_flux("N", "C", out["N"])
            + prod[("Heavy", "C")] * map_parent_flux("Heavy", "C", out["Heavy"])
        )
        out["C"] = (Q_dict["C"](R) + sec_C) * X_tot["C"]
        sec_B = (
            prod[("C", "B")] * map_parent_flux("C", "B", out["C"])
            + prod[("N", "B")] * map_parent_flux("N", "B", out["N"])
            + prod[("O", "B")] * map_parent_flux("O", "B", out["O"])
            + prod[("Heavy", "B")] * map_parent_flux("Heavy", "B", out["Heavy"])
        )
        out["B"] = sec_B * X_tot["B"]

        # 3. He4 -> He3 (from He4 + C, O, Heavy feed per Coste+12 [1108.4349]) -> total He = He4 + He3
        out["He4"] = Q_dict["He4"](R) * X_tot["He4"]
        sec_he3 = (
            prod[("He4", "He3")] * map_parent_flux("He4", "He3", out["He4"])
            + prod[("C", "He3")] * map_parent_flux("C", "He3", out["C"])
            + prod[("O", "He3")] * map_parent_flux("O", "He3", out["O"])
            + prod[("Heavy", "He3")] * map_parent_flux("Heavy", "He3", out["Heavy"])
        )
        out["He3"] = sec_he3 * X_tot["He3"]
        out["He"] = out["He4"] + out["He3"]

        return out

    def modulate_flux(self, R_obs, R_grid, J_LIS, A, Z, phi_GV=None):
        """
        Exact force-field solar modulation (Gleeson & Axford 1968) in rigidity R:
          J_TOA(R_obs) = (R_obs^2 / R_IS^2) * (beta_obs / beta_IS) * J_LIS(R_IS)
        with E_kn,IS = E_kn,obs + (Z/A)*phi_GV.
        """
        phi = self.phi_GV if phi_GV is None else float(phi_GV)
        R_obs = np.asarray(R_obs, dtype=np.float64)
        gkey = (len(R_grid), float(R_grid[0]), float(R_grid[1]), float(R_grid[-1]))
        if gkey in self._grid_cache:
            lnR_grid = self._grid_cache[gkey][0]
        else:
            lnR_grid = np.log(R_grid)
        mkey = (R_obs.shape, float(R_obs.flat[0]), float(R_obs.flat[-1]), float(A), float(Z), phi)
        if mkey not in self._mod_cache:
            Ekn_obs = ekn_of_R(R_obs, A, Z)
            Ekn_is = Ekn_obs + (Z / A) * phi
            R_is = R_of_ekn(Ekn_is, A, Z)
            beta_obs = beta_of_R(R_obs, A, Z)
            beta_is = beta_of_R(R_is, A, Z)
            prefac = ((R_obs / R_is) ** 2) * (beta_obs / beta_is)
            self._mod_cache[mkey] = (np.log(R_is), prefac)
        lnR_is, prefac = self._mod_cache[mkey]
        lnJ_is = np.interp(lnR_is, lnR_grid, np.log(np.maximum(J_LIS, 1e-300)))
        return prefac * np.exp(lnJ_is)


def calibrate_transport_joint(data, xs_scale=1.0, H_kpc=4.0, n_R=400, p_base_mb=29.0):
    """
    Jointly calibrate the 1D slab-halo nuclear transport parameters
      (D0/H, delta1, delta2, Rb_GV, Rl_GV, phi_GV, gamma_O, primary C/O)
    at FIXED physical Coste+12 / Genolini+18 / Evoli+19 cross sections (b_prod_scale=1.0,
    he3_prod_scale=1.0 -> exact 49.2% 4He->3He+3H branching, no artificial cross-section inflation!)
    to AMS-02 B/C(R) (2.5-2071 GV), AMS-02 3He/4He(R) (2.5-20.3 GV),
    AMS-02 C/O(R) (10-2324 GV), and AMS-02 O(R) (15-2324 GV).
    """
    bc = [r for r in data["B_C_R"]["AMS02(2011/05-2021/05)"] if r["E"] >= 2.5]
    he34 = [r for r in data["He3_He4_R"]["AMS02(2011/05-2021/04)"] if r["E"] >= 2.5]
    co = [r for r in data["C_O_R"]["AMS02(2011/05-2018/05)"] if r["E"] >= 10.0]
    ox = [r for r in data["O_R"]["AMS02(2011/05-2018/05)"] if r["E"] >= 15.0]

    def extract(rows):
        R = np.array([r["E"] for r in rows])
        y = np.array([r["val"] for r in rows])
        e = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in rows])
        return R, y, e

    R_bc, y_bc, e_bc = extract(bc)
    R_34, y_34, e_34 = extract(he34)
    R_co, y_co, e_co = extract(co)
    R_ox, y_ox, e_ox = extract(ox)

    R_opt = np.geomspace(1.0, 2e7, 160)
    R_grid = np.geomspace(1.0, 2e7, n_R)
    bounds = [
        (0.20e28, 2.5e28), (0.35, 0.78), (0.18, 0.48), (np.log(120.0), np.log(700.0)),
        (1.0, 12.0), (0.35, 0.85), (1.95, 2.55), (0.60, 1.05),
    ]

    def make_loss(Rg):
        def eval_loss(p):
            D0_H, d1, d2, lnRb, Rl, phi, gO, c_over_o = p
            if d2 >= d1 - 0.05:
                return 1e12
            for v, (lo, hi) in zip(p, bounds):
                if not (lo <= v <= hi):
                    return 1e12
            tm = NuclearTransportModel(
                D0_over_H=D0_H, H_kpc=H_kpc, delta1=d1, delta2=d2, Rb_GV=np.exp(lnRb),
                s_b=0.15, Rl_GV=Rl, eta=1.0, v_w_km_s=0.0, phi_GV=phi, xs_scale=xs_scale,
                he3_prod_scale=1.0, b_prod_scale=1.0, p_base_mb=p_base_mb,
            )
            Q = {
                "p": lambda R: 100.0 * (R / 10.0) ** (-(gO + 0.08)),
                "He4": lambda R: 28.0 * (R / 10.0) ** (-gO),
                "O": lambda R: 1.0 * (R / 10.0) ** (-gO),
                "N": lambda R: 0.08 * (R / 10.0) ** (-gO),
                "C": lambda R, co_r=c_over_o: co_r * (R / 10.0) ** (-gO),
            }
            lis = tm.propagate_network(Rg, Q)

            pred_bc = tm.modulate_flux(R_bc, Rg, lis["B"], *SPECIES["B"]) / tm.modulate_flux(R_bc, Rg, lis["C"], *SPECIES["C"])
            pred_34 = tm.modulate_flux(R_34, Rg, lis["He3"], *SPECIES["He3"]) / tm.modulate_flux(R_34, Rg, lis["He4"], *SPECIES["He4"])
            pred_co = tm.modulate_flux(R_co, Rg, lis["C"], *SPECIES["C"]) / tm.modulate_flux(R_co, Rg, lis["O"], *SPECIES["O"])
            O_unit = tm.modulate_flux(R_ox, Rg, lis["O"], *SPECIES["O"])
            w_o = 1.0 / (e_ox ** 2)
            kO = float(np.sum(w_o * O_unit * y_ox) / max(np.sum(w_o * O_unit * O_unit), 1e-300))

            c2_bc = float(np.sum(((y_bc - pred_bc) / e_bc) ** 2))
            c2_34 = float(np.sum(((y_34 - pred_34) / e_34) ** 2))
            c2_co = float(np.sum(((y_co - pred_co) / e_co) ** 2))
            c2_ox = float(np.sum(((y_ox - kO * O_unit) / e_ox) ** 2))
            prior = ((phi - 0.60) / 0.12) ** 2
            return c2_bc + c2_34 + c2_co + c2_ox + prior
        return eval_loss

    loss_fast = make_loss(R_opt)
    loss_full = make_loss(R_grid)
    p0 = [0.60e28 * xs_scale, 0.57, 0.33, np.log(200.0), 6.5, 0.65, 2.35, 0.81]
    res1 = minimize(loss_fast, p0, method="Powell", bounds=bounds, options={"maxiter": 22, "ftol": 1e-4})
    res2 = minimize(loss_fast, res1.x, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-5, "fatol": 1e-4})
    res = minimize(loss_full, res2.x, method="Nelder-Mead", options={"maxiter": 350, "xatol": 1e-6, "fatol": 1e-5})

    D0_H, d1, d2, lnRb, Rl, phi, gO, c_over_o = res.x
    tm = NuclearTransportModel(
        D0_over_H=D0_H, H_kpc=H_kpc, delta1=d1, delta2=d2, Rb_GV=np.exp(lnRb),
        s_b=0.15, Rl_GV=Rl, eta=1.0, v_w_km_s=0.0, phi_GV=phi, xs_scale=xs_scale,
        he3_prod_scale=1.0, b_prod_scale=1.0, p_base_mb=p_base_mb,
    )
    Q = {
        "p": lambda R: 100.0 * (R / 10.0) ** (-(gO + 0.08)),
        "He4": lambda R: 28.0 * (R / 10.0) ** (-gO),
        "O": lambda R: 1.0 * (R / 10.0) ** (-gO),
        "N": lambda R: 0.08 * (R / 10.0) ** (-gO),
        "C": lambda R: c_over_o * (R / 10.0) ** (-gO),
    }
    lis = tm.propagate_network(R_grid, Q)
    O_unit = tm.modulate_flux(R_ox, R_grid, lis["O"], *SPECIES["O"])
    w_o = 1.0 / (e_ox ** 2)
    kO = float(np.sum(w_o * O_unit * y_ox) / max(np.sum(w_o * O_unit * O_unit), 1e-300))

    c2_bc = float(np.sum(((y_bc - tm.modulate_flux(R_bc, R_grid, lis["B"], *SPECIES["B"]) / tm.modulate_flux(R_bc, R_grid, lis["C"], *SPECIES["C"])) / e_bc) ** 2))
    c2_34 = float(np.sum(((y_34 - tm.modulate_flux(R_34, R_grid, lis["He3"], *SPECIES["He3"]) / tm.modulate_flux(R_34, R_grid, lis["He4"], *SPECIES["He4"])) / e_34) ** 2))
    c2_co = float(np.sum(((y_co - tm.modulate_flux(R_co, R_grid, lis["C"], *SPECIES["C"]) / tm.modulate_flux(R_co, R_grid, lis["O"], *SPECIES["O"])) / e_co) ** 2))
    c2_ox = float(np.sum(((y_ox - kO * O_unit) / e_ox) ** 2))

    return tm, {
        "D0_over_H_at_4GV": float(D0_H), "H_kpc": H_kpc, "delta1": float(d1), "delta2": float(d2),
        "Rb_GV": float(np.exp(lnRb)), "Rl_GV": float(Rl), "eta": 1.0, "v_w_km_s": 0.0,
        "phi_GV": float(phi), "gamma_O_src": float(gO), "C_over_O_src": float(c_over_o),
        "b_prod_scale": 1.0, "he3_prod_scale": 1.0, "he4_to_he3_branching_hiE": 64.0 / 130.0,
        "p_eff_sigma_mb_100GeV": float(p_base_mb), "xs_scale": xs_scale,
        "X_esc_10GV": float(tm.X_esc(10.0, 12.0, 6.0)),
        "X_esc_100GV": float(tm.X_esc(100.0, 12.0, 6.0)),
        "X_esc_1000GV": float(tm.X_esc(1000.0, 12.0, 6.0)),
        "chi2_BC": c2_bc, "n_BC": int(len(R_bc)),
        "chi2_He3He4": c2_34, "n_He3He4": int(len(R_34)),
        "chi2_CO": c2_co, "n_CO": int(len(R_co)),
        "chi2_O": c2_ox, "n_O": int(len(R_ox)),
        "chi2_total": float(c2_bc + c2_34 + c2_co + c2_ox),
    }


def build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=15.0):
    """
    Build the multi-species dataset spanning 15 GV to 11.2 PV:
      - AMS-02 (R >= 15 GV): H(R), O(R), H/He(R), He/O(R), C/O(R)
      - CALET (2023 PRL): H/He(R) [80.4 GV - 50.1 TV]
      - DAMPE 9-yr (2026 Nature): H(R) [51 GV - 126 TV], He(R) [40.6 GV - 100 TV]
      - LHAASO (2026 PRL, chosen hadronic model): H(R) [178 TV - 11.2 PV], He(R) [89 TV - 5.6 PV]
    All kinetic/total energies converted to rigidity R [GV] with exact relativistic Jacobian dE/dR = Z * beta.
    Per-bin uncertainties combine statistical and systematic errors in quadrature (diagonal-error metric).
    """
    def ext_R(rows, rmin=0.0):
        rr = [r for r in rows if r["E"] >= rmin]
        R = np.array([r["E"] for r in rr])
        y = np.array([r["val"] for r in rr])
        e = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in rr])
        return R, y, e

    def ext_EK_to_R(rows, A, Z):
        m = A * MP_GEV
        E = np.array([r["E"] for r in rows])
        p = np.sqrt(E ** 2 + 2.0 * m * E)
        R = p / Z
        beta = p / (E + m)
        jac = Z * beta
        y = np.array([r["val"] for r in rows]) * jac
        e = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in rows]) * jac
        return R, y, e

    def ext_ETOT_to_R(rows, Z):
        # Ultra-relativistic (E >= 178 TeV -> beta = 1 to 1e-10): R = E / Z, dE/dR = Z
        E = np.array([r["E"] for r in rows])
        R = E / Z
        y = np.array([r["val"] for r in rows]) * Z
        e = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in rows]) * Z
        return R, y, e

    ds = {
        "ams_H": ext_R(data["H_R"]["AMS02(2011/05-2018/05)"], R_min_ams),
        "ams_O": ext_R(data["O_R"]["AMS02(2011/05-2018/05)"], R_min_ams),
        "ams_HHe": ext_R(data["H_He_R"]["AMS02(2011/05-2018/05)"], R_min_ams),
        "ams_HeO": ext_R(data["He_O_R"]["AMS02(2011/05-2018/05)"], R_min_ams),
        "ams_CO": ext_R(data["C_O_R"]["AMS02(2011/05-2018/05)"], R_min_ams),
        "cal_HHe": ext_R(data["H_He_R"]["CALET(2015/10-2022/04)"], 0.0),
        "dam_H": ext_EK_to_R(data["H_EK"]["DAMPE(2016/01-2024/12)"], 1.0, 1.0),
        "dam_He": ext_EK_to_R(data["He_EK"]["DAMPE(2016/01-2024/12)"], 4.0, 2.0),
        "lha_H": ext_ETOT_to_R(data["H_ETOT"][f"LHAASO-KM2A-WFCTA(2021/10-2022/04){lhaaso_model}"], 1.0),
        "lha_He": ext_ETOT_to_R(data["He_ETOT"][f"LHAASO-KM2A-WFCTA(2021/10-2022/04){lhaaso_model}"], 2.0),
        "lhaaso_model": lhaaso_model,
    }
    return ds


def evaluate_joint_chi2(tm, R_grid, Q_dict, ds, include_lhaaso=True,
                        profile_cal_scales=True):
    """
    Evaluate the diagonal-error (stat (+) sys in quadrature) multi-species fit objective chi^2
    for ANY source model Q_dict on either:
      - Regime I (include_lhaaso=False): AMS-02 (H, O, H/He, He/O, C/O) + CALET H/He + DAMPE (H, He) [15 GV - 126 TV]
      - Regime II (include_lhaaso=True): Regime I + LHAASO (H, He) [15 GV - 11.2 PV]
    Profiles over small inter-experiment energy-scale nuisance shifts eps_DAMPE ~ N(0, 0.04^2)
    and eps_LHAASO ~ N(0, 0.05^2) with exact flux Jacobian F_obs(R) = (1+eps)^(-1) F_true(R/(1+eps)).
    Note: bin-to-bin systematic covariance and AMS-02 shared-species correlations are not modeled;
    values and differences represent relative fit penalties under this specified diagonal-error metric.
    """
    lis = tm.propagate_network(R_grid, Q_dict)
    lnR = np.log(R_grid)

    # Precompute TOA modulated splines for AMS-02
    def toa(sp, R_arr):
        return tm.modulate_flux(R_arr, R_grid, lis[sp], *SPECIES[sp])

    def lis_interp(sp, R_arr):
        return np.exp(np.interp(np.log(R_arr), lnR, np.log(np.maximum(lis[sp], 1e-300))))

    parts = {}
    # 1. AMS-02 H, O, H/He, He/O, C/O
    for key, fn in [
        ("ams_H", lambda R: toa("p", R)),
        ("ams_O", lambda R: toa("O", R)),
        ("ams_HHe", lambda R: toa("p", R) / (toa("He4", R) + toa("He3", R))),
        ("ams_HeO", lambda R: (toa("He4", R) + toa("He3", R)) / toa("O", R)),
        ("ams_CO", lambda R: toa("C", R) / toa("O", R)),
    ]:
        R, y, e = ds[key]
        pred = fn(R)
        parts[key] = float(np.sum(((y - pred) / e) ** 2))

    # 2. CALET H/He (R >= 80 GV -> negligible modulation, still use exact TOA!)
    Rc, yc, ec = ds["cal_HHe"]
    pred_cal = toa("p", Rc) / (toa("He4", Rc) + toa("He3", Rc))
    parts["cal_HHe"] = float(np.sum(((yc - pred_cal) / ec) ** 2))

    # 3. DAMPE H & He (shared calorimeter energy-scale nuisance eps_D ~ N(0, 0.04^2), vectorized!)
    Rdh, ydh, edh = ds["dam_H"]
    Rdhe, ydhe, edhe = ds["dam_He"]
    if profile_cal_scales:
        eps_grid = np.linspace(-0.08, 0.08, 17)
        sd = 1.0 + eps_grid  # (17,)
        Rdh_2d = Rdh[None, :] / sd[:, None]
        Rdhe_2d = Rdhe[None, :] / sd[:, None]
        ph = toa("p", Rdh_2d) / sd[:, None]
        phe = (toa("He4", Rdhe_2d) + toa("He3", Rdhe_2d)) / sd[:, None]
        c2_vec = (
            (eps_grid / 0.04) ** 2
            + np.sum(((ydh[None, :] - ph) / edh[None, :]) ** 2, axis=1)
            + np.sum(((ydhe[None, :] - phe) / edhe[None, :]) ** 2, axis=1)
        )
        idx_d = int(np.argmin(c2_vec))
        parts["dam_H_He"] = float(c2_vec[idx_d])
        parts["eps_DAMPE"] = float(eps_grid[idx_d])
    else:
        ph = toa("p", Rdh)
        phe = toa("He4", Rdhe) + toa("He3", Rdhe)
        parts["dam_H_He"] = float(np.sum(((ydh - ph) / edh) ** 2) + np.sum(((ydhe - phe) / edhe) ** 2))
        parts["eps_DAMPE"] = 0.0

    # 4. LHAASO H & He (shared air-shower energy-scale nuisance eps_L ~ N(0, 0.05^2), vectorized!)
    if include_lhaaso:
        Rlh, ylh, elh = ds["lha_H"]
        Rlhe, ylhe, elhe = ds["lha_He"]
        if profile_cal_scales:
            eps_grid_l = np.linspace(-0.10, 0.10, 21)
            sl = 1.0 + eps_grid_l  # (21,)
            ph = lis_interp("p", Rlh[None, :] / sl[:, None]) / sl[:, None]
            phe = lis_interp("He", Rlhe[None, :] / sl[:, None]) / sl[:, None]
            c2_vec_l = (
                (eps_grid_l / 0.05) ** 2
                + np.sum(((ylh[None, :] - ph) / elh[None, :]) ** 2, axis=1)
                + np.sum(((ylhe[None, :] - phe) / elhe[None, :]) ** 2, axis=1)
            )
            idx_l = int(np.argmin(c2_vec_l))
            parts["lha_H_He"] = float(c2_vec_l[idx_l])
            parts["eps_LHAASO"] = float(eps_grid_l[idx_l])
        else:
            ph = lis_interp("p", Rlh)
            phe = lis_interp("He", Rlhe)
            parts["lha_H_He"] = float(np.sum(((ylh - ph) / elh) ** 2) + np.sum(((ylhe - phe) / elhe) ** 2))
            parts["eps_LHAASO"] = 0.0
    else:
        parts["lha_H_He"] = 0.0
        parts["eps_LHAASO"] = 0.0

    chi2_tot = (
        parts["ams_H"] + parts["ams_O"] + parts["ams_HHe"]
        + parts["ams_HeO"] + parts["ams_CO"] + parts["cal_HHe"]
        + parts["dam_H_He"] + parts["lha_H_He"]
    )
    return chi2_tot, parts, lis


if __name__ == "__main__":
    print("=== PC-003218 nuclear_transport.py Unit Tests & Joint Calibration ===")
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(base_dir, "data", "crdb_hadronic.json")))
    R_grid = np.geomspace(1.0, 2e7, 500)

    # Limiting case 1: zero spallation + identical source slopes -> constant H/He and He/O to 1e-14!
    tm0 = NuclearTransportModel(xs_scale=0.0, v_w_km_s=0.0, phi_GV=0.0)
    Q_uni = {
        "p": lambda R: 10.0 * (R / 10.0) ** (-2.30),
        "He4": lambda R: 2.0 * (R / 10.0) ** (-2.30),
        "O": lambda R: 0.08 * (R / 10.0) ** (-2.30),
        "N": lambda R: 0.006 * (R / 10.0) ** (-2.30),
        "C": lambda R: 0.064 * (R / 10.0) ** (-2.30),
    }
    lis0 = tm0.propagate_network(R_grid, Q_uni)
    mask_hi = R_grid >= 50.0
    spread_hhe = np.max(np.abs((lis0["p"][mask_hi] / lis0["He"][mask_hi]) / 5.0 - 1.0))
    spread_heo = np.max(np.abs((lis0["He"][mask_hi] / lis0["O"][mask_hi]) / 25.0 - 1.0))
    print(f"1. Zero-spallation universal-DSA check (R>=50 GV): max dev H/He = {spread_hhe:.2e}, He/O = {spread_heo:.2e}")

    # 2. Joint calibration to AMS-02 B/C + 3He/4He + C/O
    tm_cal, cal_info = calibrate_transport_joint(data)
    print("2. Joint AMS-02 B/C + 3He/4He + C/O calibration:")
    print(json.dumps(cal_info, indent=2))

    # 3. Spallation-only upper bound on Delta_gamma(p-He) for identical universal source slopes!
    lis_sp = tm_cal.propagate_network(R_grid, Q_uni)
    lnR = np.log(R_grid)
    g_hhe_spall = -np.gradient(np.log(lis_sp["p"] / lis_sp["He"]), lnR)
    g_hhe4_spall = -np.gradient(np.log(lis_sp["p"] / lis_sp["He4"]), lnR)
    g_heo_spall = -np.gradient(np.log(lis_sp["He"] / lis_sp["O"]), lnR)
    for R_chk in [20.0, 50.0, 100.0, 300.0, 1000.0, 10000.0]:
        s_tot = float(np.interp(np.log(R_chk), lnR, g_hhe_spall))
        s_he4 = float(np.interp(np.log(R_chk), lnR, g_hhe4_spall))
        s_heo = float(np.interp(np.log(R_chk), lnR, g_heo_spall))
        f3 = float(np.interp(np.log(R_chk), lnR, lis_sp["He3"] / lis_sp["He"]))
        print(f"   R={R_chk:7.1f} GV | spall dG(p-He_tot)={s_tot:+.4f} (vs 4He-only {s_he4:+.4f}, 3He/He={f3:.3f}) | dG(He-O)={s_heo:+.4f}")
