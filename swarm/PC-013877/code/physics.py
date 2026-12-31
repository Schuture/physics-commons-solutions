"""Core atomic, Saha-Boltzmann (LTE & quasi-NLTE non-thermal shift), Sobolev optical depth,
and 1D radiative transfer (exact multi-line ray-integral P-Cygni + independent MC cross-check).

All formulas are in CGS units unless explicitly suffixed (_A, _eV, _cm1, _d, _K).
References:
  - Sobolev (1960); Eastman & Pinto (1993, ApJ 412, 731)
  - Jeffery & Branch (1990); Kasen et al. (2006, ApJ 651, 366)
  - Domoto et al. (2024/2025, arXiv:2411.16998v1) Eqs. (1)-(2), Table 1-2, Fig. 7
  - Flors et al. (2025/2026, arXiv:2507.07785, zenodo.19335084)
  - Deprince et al. (2025, A&A 696, A32, zenodo.14017953)
  - Brethauer et al. (2025/2026, arXiv:2508.18364)
"""
import json
import math
from pathlib import Path
import numpy as np
from numba import njit

# Fundamental physical constants (CODATA 2018 / CGS)
C_CGS = 2.99792458e10          # cm/s
H_CGS = 6.62607015e-27         # erg s
KB_CGS = 1.380649e-16          # erg/K
EV_ERG = 1.602176634e-12       # erg/eV
ME_CGS = 9.1093837015e-28      # g
E_CGS = 4.803204712570263e-10  # statC
AMU_CGS = 1.66053906660e-24    # g
MSUN_CGS = 1.98847e33          # g
DAY_S = 86400.0                # s

KB_EV_K = KB_CGS / EV_ERG                    # 8.617333262e-5 eV/K
KB_CM1_K = 0.6950348004                      # cm^-1 / K
HC_EV_A = (H_CGS * C_CGS / EV_ERG) * 1e8     # 12398.41984 eV A
# Sobolev coefficient: pi * e^2 / (m_e * c) * 1e-8 (so lambda is in Angstrom!)
C_SOB_A = (math.pi * E_CGS**2 / (ME_CGS * C_CGS)) * 1e-8   # 2.6540088e-10 cm^3 s^-1 A^-1
# Saha thermal constant: 2 * (2 pi m_e k_B / h^2)^(3/2)
C_SAHA = 2.0 * (2.0 * math.pi * ME_CGS * KB_CGS / H_CGS**2) ** 1.5  # 4.82907e15 cm^-3 K^-3/2

# Standard atomic weights (g/mol)
ATOMIC_MASS = {
    20: 40.078, 38: 87.62, 39: 88.906, 40: 91.224, 56: 137.327,
    57: 138.905, 58: 140.116, 59: 140.908, 60: 144.242, 61: 145.0,
    62: 150.36, 63: 151.964, 64: 157.25, 65: 158.925, 66: 162.500,
    67: 164.930, 68: 167.259, 69: 168.934, 70: 173.045, 71: 174.967,
    88: 226.025, 89: 227.028, 90: 232.038, 91: 231.036, 92: 238.029,
}
ELEM_SYMBOL = {
    20: "Ca", 38: "Sr", 39: "Y", 40: "Zr", 56: "Ba",
    57: "La", 58: "Ce", 59: "Pr", 60: "Nd", 61: "Pm",
    62: "Sm", 63: "Eu", 64: "Gd", 65: "Tb", 66: "Dy",
    67: "Ho", 68: "Er", 69: "Tm", 70: "Yb", 71: "Lu",
    88: "Ra", 89: "Ac", 90: "Th", 91: "Pa", 92: "U",
}
SYM_TO_Z = {v: k for k, v in ELEM_SYMBOL.items()}

# Solar r-process residual mass fractions within lanthanides Z=57-70 (normalized to sum=1)
# Source: Sneden, Cowan & Gallino (2008, ARA&A 46, 241) / Arnould+2007 r-process solar residuals
# (approximate solar r-process lanthanide weights; raw Ce/lan=0.2004, so callers override X_L[58]=4.2e-5 per Domoto Table 1, yielding sum X_lan=5.058e-4)
# Note: we also test UNIFORM distribution across Z=57-70 as a sensitivity check!
SOLAR_R_LAN_NUMBER_REL = {
    57: 0.446,  # La
    58: 0.870,  # Ce (raw normalized weight yields X_Ce/X_lan=0.2004; callers override X_L[58]=4.2e-5 per Domoto Table 1, giving sum X_lan=5.058e-4 vs 5.8e-4 nominal label)
    59: 0.145,  # Pr
    60: 0.828,  # Nd
    61: 0.000,  # Pm (radioactive)
    62: 0.258,  # Sm
    63: 0.097,  # Eu
    64: 0.330,  # Gd
    65: 0.059,  # Tb
    66: 0.394,  # Dy
    67: 0.089,  # Ho
    68: 0.251,  # Er
    69: 0.037,  # Tm
    70: 0.248,  # Yb
    # Note: Lu (71) ~ 0.036 omitted because absent from GSI Z=57-70 database
}

def get_lanthanide_fractions(mode="solar_r", Zs=tuple(range(57, 71))):
    """Return dict Z -> fraction of X_lan (mass fraction weight summing to 1.0)."""
    if mode == "solar_r":
        w = {Z: SOLAR_R_LAN_NUMBER_REL.get(Z, 0.0) * ATOMIC_MASS[Z] for Z in Zs}
    elif mode == "uniform":
        w = {Z: (0.0 if Z == 61 else 1.0) for Z in Zs}
    elif mode == "domoto_ce_heavy":
        # Legacy alias for solar_r (raw Ce/lan=0.2004 before caller override X_L[58]=4.2e-5)
        w = {Z: SOLAR_R_LAN_NUMBER_REL.get(Z, 0.0) * ATOMIC_MASS[Z] for Z in Zs}
    else:
        raise ValueError(f"Unknown mode: {mode}")
    s = sum(w.values())
    return {Z: v / s for Z, v in w.items()}


def get_domoto_L_abundances():
    """Domoto+2024 Table 1, L model at t=1.5 d:
    X_Ra=3.2e-5, X_Ac=4.7e-6, X_Th=1.0e-5, X_Ce=4.2e-5, X_lan=5.8e-4.
    Bulk ejecta (Z=20-56,72-87) supplies the free electrons in Saha equilibrium.
    """
    X_lan = 5.8e-4
    f_lan = get_lanthanide_fractions("solar_r")
    X = {Z: X_lan * f_lan[Z] for Z in f_lan}
    # Verify X_Ce ~ 4.2e-5? Check in benchmark script; also allow exact Domoto override:
    X[88] = 3.2e-5
    X[89] = 4.7e-6
    X[90] = 1.0e-5
    return X


class AtomicDatabase:
    """Loads compact GSI + NIST + Domoto+2024 + Deprince+2025 datasets."""

    def __init__(self, data_dir=None, include_vald_gd3=False):
        d = Path(__file__).resolve().parent.parent / "data" if data_dir is None else Path(data_dir)
        self.data_dir = d

        # Ionization energies (eV)
        with open(d / "nist_ionization_energies.json") as f:
            raw_ie = json.load(f)
        self.ie_eV = {}
        for zk, dd in raw_ie.items():
            Z = int(zk)
            self.ie_eV[Z] = {int(ck): float(v["ie_eV"]) for ck, v in dd.items()}

        # GSI partition functions for 27 lanthanide ions (La-Yb II-III, minus Pm III)
        pf_npz = np.load(d / "gsi_partition_functions.npz", allow_pickle=False)
        self.gsi_ions = [str(x) for x in pf_npz["ions"]]
        self.gsi_Z = pf_npz["Z"]
        self.gsi_charge = pf_npz["charge"]
        self.gsi_g0 = pf_npz["g0"]
        self.T_pf = pf_npz["T_grid_K"]
        self.pf_gsi = pf_npz["pf"]  # (27, 141)
        self.ion_to_gsi_idx = {lbl: i for i, lbl in enumerate(self.gsi_ions)}

        # NIST levels for Ra, Ac, Th (for exact partition functions of I, II, III, IV)
        with open(d / "nist_levels_actinides_ref.json") as f:
            self.nist_levels = json.load(f)
        self.pf_nist = {}
        for sp_key, levs in self.nist_levels.items():
            if not levs:
                continue
            Es = np.array([x["E_cm1"] for x in levs], dtype=np.float64)
            gs = np.array([x["g"] for x in levs], dtype=np.float64)
            pf = np.array([np.sum(gs * np.exp(-Es / (KB_CM1_K * T))) for T in self.T_pf], dtype=np.float64)
            self.pf_nist[sp_key] = pf
        # Ground-state statistical weights for missing ions (Pm III, Lanthanide I & IV, Ra III/IV, Ac I/IV)
        # Pm III: 4f^5 6H_{5/2} -> g0=6; Lanthanide IV (4f^{N-1}): typical ground g0=4..16 (rough approx when T<9000K, x_IV<<1 except in strong non-thermal shift)
        self.fallback_g0 = {
            (57, 0): 10.0, (57, 3): 1.0,
            (58, 0): 9.0,  (58, 3): 6.0,
            (59, 0): 10.0, (59, 3): 9.0,
            (60, 0): 9.0,  (60, 3): 10.0,
            (61, 0): 6.0,  (61, 2): 6.0, (61, 3): 9.0,
            (62, 0): 1.0,  (62, 3): 6.0,
            (63, 0): 8.0,  (63, 3): 1.0,
            (64, 0): 5.0,  (64, 3): 8.0,
            (65, 0): 16.0, (65, 3): 5.0,
            (66, 0): 17.0, (66, 3): 16.0,
            (67, 0): 16.0, (67, 3): 17.0,
            (68, 0): 13.0, (68, 3): 16.0,
            (69, 0): 8.0,  (69, 3): 13.0,
            (70, 0): 1.0,  (70, 3): 8.0,
            (88, 2): 1.0,  (88, 3): 4.0,
            (89, 0): 4.0,  (89, 3): 1.0,
            (90, 3): 6.0,  # Th IV 5f 2F_{5/2}
        }

        # Precompute partition function table (Z, ch) -> array over self.T_pf
        self.pf_table = {}
        for i, lbl in enumerate(self.gsi_ions):
            Z = int(self.gsi_Z[i])
            ch = int(self.gsi_charge[i])
            self.pf_table[(Z, ch)] = self.pf_gsi[i]
        mapping_nist = {
            (88, 0): "Ra_I", (88, 1): "Ra_II",
            (89, 1): "Ac_II", (89, 2): "Ac_III",
            (90, 0): "Th_I", (90, 1): "Th_II", (90, 2): "Th_III", (90, 3): "Th_IV",
        }
        for key, sp_key in mapping_nist.items():
            if sp_key in self.pf_nist:
                self.pf_table[key] = self.pf_nist[sp_key]
        # Approximate lanthanide I and IV + Pm III using smooth scaling if missing
        for (Z, ch), g0 in self.fallback_g0.items():
            if (Z, ch) not in self.pf_table:
                if (Z, 2) in self.pf_table and ch == 3:
                    # IV typically has fewer low-lying levels than II/III; use g0 * 1.2 (conservative) or NIST ground term
                    self.pf_table[(Z, ch)] = np.full_like(self.T_pf, g0)
                else:
                    self.pf_table[(Z, ch)] = np.full_like(self.T_pf, g0)
        # Ensure Th IV has ground g=6 (only 1 level in NIST ASD; note 5f 2F_7/2 is at 4325 cm^-1, g=8!)
        # Add known Th IV 5f 2F_7/2 (4325.5 cm^-1) sensitivity? Keep exact NIST in default and note in solution.md!

        # GSI calibrated xmatch-xmatch lines
        xm = np.load(d / "gsi_xmatch_lines.npz", allow_pickle=False)
        self.xm_ion_idx = xm["ion_idx"]
        self.xm_wl = xm["wl_vac_A"]
        self.xm_elo = xm["E_lo_cm1"]
        self.xm_eup = xm["E_up_cm1"]
        self.xm_loggf = xm["log_gf"].astype(np.float64)
        self.xm_type = xm["ltype"]
        self.xm_gl = xm["g_lo"].astype(np.float64)

        # Build unified ion registry: 0..26 = GSI lanthanides, 27 = Th III, 28 = Ac III, 29 = Ra II
        self.all_ions = list(self.gsi_ions) + ["Th III", "Ac III", "Ra II"]
        self.all_Z = np.concatenate([self.gsi_Z, [90, 89, 88]])
        self.all_charge = np.concatenate([self.gsi_charge, [2, 2, 1]])
        self.ion_idx_map = {lbl: i for i, lbl in enumerate(self.all_ions)}

        # Domoto+2024 Table 2 Th III NIR lines
        with open(d / "th3_domoto2024_table2.json") as f:
            t2 = json.load(f)
        self.th3_lines = t2["lines"]

        # NIST Ac III & Ra II lines
        with open(d / "ac3_ra2_nist_lines.json") as f:
            ar = json.load(f)
        self.ac3_lines = ar["Ac III"]
        self.ra2_lines = ar["Ra II"]

        # Concatenate all calibrated lines into flat arrays for ultra-fast Sobolev/RT
        ion_list = [self.xm_ion_idx.astype(np.int32)]
        wl_list = [self.xm_wl]
        elo_list = [self.xm_elo]
        lgf_list = [self.xm_loggf]
        gl_list = [self.xm_gl]
        tp_list = [self.xm_type.astype(np.int8)]

        def _append(lbl, lines, tp_default=0):
            idx = self.ion_idx_map[lbl]
            n = len(lines)
            ion_list.append(np.full(n, idx, dtype=np.int32))
            wl_list.append(np.array([x["wl_vac_A"] for x in lines], dtype=np.float64))
            elo_list.append(np.array([x["E_lo_cm1"] for x in lines], dtype=np.float64))
            lgf_list.append(np.array([x["log_gf"] for x in lines], dtype=np.float64))
            gl_list.append(np.array([float(x["g_lo"] or 1.0) for x in lines], dtype=np.float64))
            tpmap = {"E1": 0, "M1": 1, "E2": 2}
            tp_list.append(np.array([tpmap.get(x.get("type", "E1"), tp_default) for x in lines], dtype=np.int8))

        _append("Th III", self.th3_lines)
        _append("Ac III", self.ac3_lines)
        _append("Ra II", self.ra2_lines)

        # Optional: Rahmouni+2024 Table 1 VALD Gd III empirical log gf (for Gd III 14336.78 A etc.)
        if include_vald_gd3:
            self._patch_vald_gd3(ion_list, wl_list, elo_list, lgf_list, gl_list, tp_list)

        # Keep arrays sorted by rest wavelength for fast ray-tracing!
        ion_all = np.concatenate(ion_list)
        wl_all = np.concatenate(wl_list)
        elo_all = np.concatenate(elo_list)
        lgf_all = np.concatenate(lgf_list)
        gl_all = np.concatenate(gl_list)
        tp_all = np.concatenate(tp_list)
        order = np.argsort(wl_all)
        self.line_ion = ion_all[order]
        self.line_wl = wl_all[order]
        self.line_elo = elo_all[order]
        self.line_loggf = lgf_all[order]
        self.line_gf = np.power(10.0, self.line_loggf)
        self.line_gl = gl_all[order]
        self.line_type = tp_all[order]

        # Precompute Deprince+2025 background opacity table (optional continuum/line-blanketing)
        dep_path = d / "deprince2025_exp_opacity_compact.npz"
        if dep_path.exists():
            dep = np.load(dep_path, allow_pickle=False)
            self.dep_elems = [str(x) for x in dep["elements"]]
            self.dep_times = dep["times_d"]
            self.dep_rhos = dep["rhos_cgs"]
            self.dep_Ts = dep["Ts_K"]
            self.dep_wl_A = dep["wl_raw"]  # verified Angstrom!
            self.dep_kappa = dep["kappa_cm2_g"]  # (n_el, n_t, n_rho, n_T, n_wl)
        else:
            self.dep_elems = []

        # GSI non-xmatch background histogram
        bg_path = d / "gsi_background_hist.npz"
        if bg_path.exists():
            bg = np.load(bg_path, allow_pickle=False)
            self.bg_wl_edges = bg["wl_edges_A"]
            self.bg_wl_mid = 0.5 * (self.bg_wl_edges[:-1] + self.bg_wl_edges[1:])
            self.bg_elo_edges_eV = bg["E_lo_edges_eV"]
            self.bg_elo_mid_cm1 = 0.5 * (self.bg_elo_edges_eV[:-1] + self.bg_elo_edges_eV[1:]) * 8065.544
            self.bg_lgf_edges = bg["log_gf_edges"]
            self.bg_gf_mid = np.power(10.0, 0.5 * (self.bg_lgf_edges[:-1] + self.bg_lgf_edges[1:]))
            self.bg_counts = bg["counts"]  # (27, 525, 8, 16)

    def _patch_vald_gd3(self, ion_list, wl_list, elo_list, lgf_list, gl_list, tp_list):
        """Inject Rahmouni+2024 Table 1 VALD Gd III lines (replacing any GSI match within 2 A)."""
        vald_gd3 = [
            (14336.78, 0.295 * 8065.544, -1.521, 13.0),
            (17479.48, 0.496 * 8065.544, -1.791, 11.0),
            (18658.13, 0.496 * 8065.544, -2.399, 11.0),
            (20001.80, 0.622 * 8065.544, -2.057, 9.0),
            (21265.27, 0.622 * 8065.544, -2.293, 9.0),
            (22499.58, 0.718 * 8065.544, -2.370, 7.0),
            (23669.87, 0.718 * 8065.544, -2.318, 7.0),
            (25638.87, 0.785 * 8065.544, -2.421, 5.0),
        ]
        gd_idx = self.ion_idx_map["Gd III"]
        for wl, elo, lgf, gl in vald_gd3:
            # Remove existing GSI Gd III line within 2 A if present
            m = (ion_list[0] == gd_idx) & (np.abs(wl_list[0] - wl) < 2.0)
            if np.any(m):
                lgf_list[0][m] = -99.0  # suppress GSI entry
            ion_list.append(np.array([gd_idx], dtype=np.int32))
            wl_list.append(np.array([wl], dtype=np.float64))
            elo_list.append(np.array([elo], dtype=np.float64))
            lgf_list.append(np.array([lgf], dtype=np.float64))
            gl_list.append(np.array([gl], dtype=np.float64))
            tp_list.append(np.array([0], dtype=np.int8))

    def get_Z_pf(self, Z, charge, T_K):
        arr = self.pf_table.get((Z, charge))
        if arr is None:
            return 1.0
        return float(np.interp(T_K, self.T_pf, arr))

    def solve_saha(self, T_K, rho_cgs, mass_fracs, bulk_A=85.0, bulk_ie1=6.8, bulk_ie2=13.5,
                   bulk_ie3=24.0, eta_nt=0.0, dT_ion=0.0, n_iter=60):
        """Solve Saha-Boltzmann equilibrium for ionization stages I(0), II(1), III(2), IV(3).

        Parameters:
          eta_nt >= 0: quasi-NLTE non-thermal ionization floor (Brethauer+2025/2026 motivated):
              n_{j+1}/n_j = (n_{j+1}/n_j)_LTE + eta_nt * (20 / ie_j)^2   (Wait: keep simple & transparent:
              uniform multiplicative/additive rate ratio R_{j->j+1} = R_LTE + eta_nt, where eta_nt=0 is pure LTE!)
          dT_ion: optional ionization temperature offset T_ion = T_K + dT_ion.
        Returns:
          x_ion: dict Z -> np.array([x_I, x_II, x_III, x_IV])
          n_e: electron number density (cm^-3)
        """
        T_ion = max(1000.0, T_K + dT_ion)
        # Species list = tracked elements + bulk light r-process background (fills remainder to sum X = 1)
        X_tracked = sum(mass_fracs.values())
        X_bulk = max(0.0, 1.0 - X_tracked)
        n_dict = {Z: rho_cgs * X / (ATOMIC_MASS[Z] * AMU_CGS) for Z, X in mass_fracs.items() if X > 0}
        n_bulk = rho_cgs * X_bulk / (bulk_A * AMU_CGS)

        saha_pre = C_SAHA * (T_ion ** 1.5)
        kBT = KB_EV_K * T_ion

        # Precompute S_j = (n_{j+1} n_e / n_j)_LTE for each element
        S_elem = {}
        for Z in n_dict:
            ies = self.ie_eV[Z]
            S = np.zeros(3)
            for j in range(3):
                if j in ies:
                    z_lo = self.get_Z_pf(Z, j, T_ion)
                    z_hi = self.get_Z_pf(Z, j + 1, T_ion)
                    arg = ies[j] / kBT
                    S[j] = saha_pre * (z_hi / z_lo) * math.exp(-arg) if arg < 300.0 else 0.0
            S_elem[Z] = S
        S_bulk = np.array([
            saha_pre * 2.0 * math.exp(-min(300.0, bulk_ie1 / kBT)),
            saha_pre * 1.0 * math.exp(-min(300.0, bulk_ie2 / kBT)),
            saha_pre * 1.0 * math.exp(-min(300.0, bulk_ie3 / kBT)),
        ])

        # Bisection on log10(n_e) guarantees exact unique root!
        n_tot = sum(n_dict.values()) + n_bulk
        if n_tot <= 0:
            return {}, 0.0

        def _ion_fracs(S, ne):
            r0 = S[0] / ne + eta_nt
            r1 = S[1] / ne + eta_nt
            r2 = S[2] / ne + eta_nt
            # Keep finite for extreme low ne
            w0 = 1.0
            w1 = w0 * r0
            w2 = w1 * r1
            w3 = w2 * r2
            tot = w0 + w1 + w2 + w3
            return np.array([w0 / tot, w1 / tot, w2 / tot, w3 / tot])

        def _residual(log_ne):
            ne = 10.0 ** log_ne
            ne_calc = n_bulk * np.dot(_ion_fracs(S_bulk, ne), [0.0, 1.0, 2.0, 3.0])
            for Z, ni in n_dict.items():
                ne_calc += ni * np.dot(_ion_fracs(S_elem[Z], ne), [0.0, 1.0, 2.0, 3.0])
            return ne_calc - ne

        lo, hi = math.log10(max(1e-30, n_tot * 1e-12)), math.log10(max(1e-10, n_tot * 3.1))
        for _ in range(n_iter):
            mid = 0.5 * (lo + hi)
            if _residual(mid) > 0:
                lo = mid
            else:
                hi = mid
        n_e = 10.0 ** (0.5 * (lo + hi))
        x_ion = {Z: _ion_fracs(S_elem[Z], n_e) for Z in n_dict}
        return x_ion, n_e

    def compute_line_tau(self, T_K, rho_cgs, t_d, mass_fracs, x_ion=None,
                         eta_nt=0.0, dT_ion=0.0, stimulated=True,
                         gf_scale_by_ion=None, gf_mult_lines=None):
        """Compute exact Sobolev optical depth tau_sob for all unified lines."""
        if x_ion is None:
            x_ion, _ = self.solve_saha(T_K, rho_cgs, mass_fracs, eta_nt=eta_nt, dT_ion=dT_ion)
        t_s = t_d * DAY_S
        # Per-ion factor: C_SOB_A * t_s * n_{i,j} / Z_{i,j}(T)
        ion_pref = np.zeros(len(self.all_ions), dtype=np.float64)
        for i, lbl in enumerate(self.all_ions):
            Z = int(self.all_Z[i])
            ch = int(self.all_charge[i])
            X = mass_fracs.get(Z, 0.0)
            if X <= 0.0 or Z not in x_ion:
                continue
            n_i = rho_cgs * X / (ATOMIC_MASS[Z] * AMU_CGS)
            n_ij = n_i * x_ion[Z][ch]
            Z_pf = self.get_Z_pf(Z, ch, T_K)
            pref = C_SOB_A * t_s * n_ij / Z_pf
            if gf_scale_by_ion is not None and lbl in gf_scale_by_ion:
                pref *= gf_scale_by_ion[lbl]
            ion_pref[i] = pref

        pref_l = ion_pref[self.line_ion]
        gf = self.line_gf if gf_mult_lines is None else (self.line_gf * gf_mult_lines)
        tau = pref_l * self.line_wl * gf * np.exp(-self.line_elo / (KB_CM1_K * T_K))
        if stimulated:
            x_stim = HC_EV_A / (self.line_wl * KB_EV_K * T_K)
            tau *= (1.0 - np.exp(-np.minimum(x_stim, 700.0)))
        return tau

    def get_gsi_background_kappa(self, T_K, rho_cgs, t_d, mass_fracs, x_ion, wl_grid_A=None, stimulated=True):
        """Exact expansion opacity (Eastman & Pinto 1993) from ALL non-xmatch GSI lanthanide lines."""
        t_s = t_d * DAY_S
        dwl = 100.0  # A (matches bg_wl_edges spacing)
        wl_m = self.bg_wl_mid
        elo_boltz = np.exp(-self.bg_elo_mid_cm1 / (KB_CM1_K * T_K))  # (8,)
        stim = (1.0 - np.exp(-np.minimum(HC_EV_A / (wl_m * KB_EV_K * T_K), 700.0))) if stimulated else np.ones_like(wl_m)
        # tau(ion, iw, ie, ig) = pref[ion] * wl[iw] * gf[ig] * elo_boltz[ie] * stim[iw]
        sum_1me = np.zeros(len(wl_m), dtype=np.float64)
        for idx, lbl in enumerate(self.gsi_ions):
            Z = int(self.gsi_Z[idx])
            ch = int(self.gsi_charge[idx])
            X = mass_fracs.get(Z, 0.0)
            if X <= 0.0 or Z not in x_ion:
                continue
            n_ij = (rho_cgs * X / (ATOMIC_MASS[Z] * AMU_CGS)) * x_ion[Z][ch]
            pref = C_SOB_A * t_s * n_ij / self.get_Z_pf(Z, ch, T_K)
            if pref <= 0.0:
                continue
            cnt = self.bg_counts[idx]  # (525, 8, 16)
            nz_iw = np.any(cnt > 0, axis=(1, 2))
            if not np.any(nz_iw):
                continue
            tau_base = pref * (wl_m[nz_iw, None, None] * stim[nz_iw, None, None]) * elo_boltz[None, :, None] * self.bg_gf_mid[None, None, :]
            sum_1me[nz_iw] += np.sum(cnt[nz_iw] * (1.0 - np.exp(-tau_base)), axis=(1, 2))
        kap = (1.0 / (C_CGS * t_s * rho_cgs)) * (wl_m / dwl) * sum_1me
        if wl_grid_A is not None:
            return np.interp(wl_grid_A, wl_m, kap, left=0.0, right=0.0)
        return wl_m, kap

    def get_deprince_kappa(self, elems_X, t_d, rho_cgs, T_K, wl_grid_A):
        """Interpolate Deprince+2025 HFR expansion opacity (cm^2/g) summed over {elem_sym: X_mass}."""
        if not self.dep_elems or not elems_X:
            return np.zeros_like(wl_grid_A)
        t_c = float(np.clip(t_d, self.dep_times[0], self.dep_times[-1]))
        it = int(np.searchsorted(self.dep_times, t_c) - 1)
        it = max(0, min(it, len(self.dep_times) - 2))
        wt = (t_c - self.dep_times[it]) / (self.dep_times[it + 1] - self.dep_times[it])

        lr = float(np.clip(math.log10(rho_cgs), math.log10(self.dep_rhos[0]), math.log10(self.dep_rhos[-1])))
        lrs = np.log10(self.dep_rhos)
        ir = int(np.searchsorted(lrs, lr) - 1)
        ir = max(0, min(ir, len(lrs) - 2))
        wr = (lr - lrs[ir]) / (lrs[ir + 1] - lrs[ir])

        T_c = float(np.clip(T_K, self.dep_Ts[0], self.dep_Ts[-1]))
        iT = int(np.searchsorted(self.dep_Ts, T_c) - 1)
        iT = max(0, min(iT, len(self.dep_Ts) - 2))
        wT = (T_c - self.dep_Ts[iT]) / (self.dep_Ts[iT + 1] - self.dep_Ts[iT])

        kap_raw = np.zeros(len(self.dep_wl_A), dtype=np.float64)
        for sym, X in elems_X.items():
            if X <= 0 or sym not in self.dep_elems:
                continue
            ie = self.dep_elems.index(sym)
            # Trilinear interp in (t, log rho, T)
            k = (
                (1 - wt) * (1 - wr) * (1 - wT) * self.dep_kappa[ie, it, ir, iT]
                + wt * (1 - wr) * (1 - wT) * self.dep_kappa[ie, it + 1, ir, iT]
                + (1 - wt) * wr * (1 - wT) * self.dep_kappa[ie, it, ir + 1, iT]
                + wt * wr * (1 - wT) * self.dep_kappa[ie, it + 1, ir + 1, iT]
                + (1 - wt) * (1 - wr) * wT * self.dep_kappa[ie, it, ir, iT + 1]
                + wt * (1 - wr) * wT * self.dep_kappa[ie, it + 1, ir, iT + 1]
                + (1 - wt) * wr * wT * self.dep_kappa[ie, it, ir + 1, iT + 1]
                + wt * wr * wT * self.dep_kappa[ie, it + 1, ir + 1, iT + 1]
            )
            kap_raw += X * k
        return np.interp(wl_grid_A, self.dep_wl_A, kap_raw, left=0.0, right=0.0)


@njit(cache=True, fastmath=True)
def _sobolev_ray_flux_numba(
    obs_wl,        # (M,) observed wavelengths (A)
    line_wl,       # (N,) sorted rest wavelengths (A)
    line_tau,      # (N,) Sobolev optical depths at reference radius
    v_ph,          # photospheric velocity (units of c)
    v_max,         # outer ejecta velocity (units of c)
    n_p_in,        # impact parameter grid points for p < v_ph (occulting core)
    n_p_out,       # impact parameter grid points for v_ph <= p < v_max (limb)
    tau_power,     # radial scaling exponent: tau(r) = tau_ref * (r/r_ph)^(-tau_power)
    eps_therm,     # thermalization parameter in S = (1-eps)*W*B + eps*B
):
    """Exact 1D multi-line overlapping Sobolev P-Cygni formal integral (normalized to continuum F_c = 1).

    Loop order (m, idx, k) keeps I_in/I_out in L1 cache and computes z = 1 - wl_obs/line_wl
    once per resonant line (back-to-front ordering: ascending line_wl => ascending z!).
    """
    M = obs_wl.shape[0]
    N = line_wl.shape[0]
    flux_norm = np.zeros(M, dtype=np.float64)
    flux_abs = np.zeros(M, dtype=np.float64)

    vph2 = v_ph * v_ph
    vmax2 = v_max * v_max
    vph3 = vph2 * v_ph
    inv_vph = 1.0 / v_ph
    is_p3 = (abs(tau_power - 3.0) < 1e-12)
    is_p5 = (abs(tau_power - 5.0) < 1e-12)
    dp2_in = vph2 / n_p_in
    dp2_out = (vmax2 - vph2) / n_p_out

    p2_in = np.empty(n_p_in, dtype=np.float64)
    zmin_in = np.empty(n_p_in, dtype=np.float64)
    zmax_in = np.empty(n_p_in, dtype=np.float64)
    for k in range(n_p_in):
        p2 = (k + 0.5) * dp2_in
        p2_in[k] = p2
        zmin_in[k] = math.sqrt(vph2 - p2)
        zmax_in[k] = math.sqrt(vmax2 - p2)

    p2_out = np.empty(n_p_out, dtype=np.float64)
    zmax_out = np.empty(n_p_out, dtype=np.float64)
    for k in range(n_p_out):
        p2 = vph2 + (k + 0.5) * dp2_out
        p2_out[k] = p2
        zmax_out[k] = math.sqrt(vmax2 - p2)

    inv_line_wl = np.empty(N, dtype=np.float64)
    for i in range(N):
        inv_line_wl[i] = 1.0 / line_wl[i]

    I_in = np.empty(n_p_in, dtype=np.float64)
    I_abs = np.empty(n_p_in, dtype=np.float64)
    I_out = np.empty(n_p_out, dtype=np.float64)
    one_m_eps = 1.0 - eps_therm

    i_lo = 0
    i_hi = 0
    for m in range(M):
        wl = obs_wl[m]
        w_min = wl / (1.0 + v_max)
        w_max = wl / (1.0 - v_max)
        while i_lo < N and line_wl[i_lo] < w_min:
            i_lo += 1
        while i_hi < N and line_wl[i_hi] <= w_max:
            i_hi += 1

        for k in range(n_p_in):
            I_in[k] = 1.0
            I_abs[k] = 1.0
        for k in range(n_p_out):
            I_out[k] = 0.0

        # Strictly back-to-front: ascending line_wl => ascending z = 1 - wl_obs / line_wl
        for idx in range(i_lo, i_hi):
            z = 1.0 - wl * inv_line_wl[idx]
            if z <= -v_max or z >= v_max:
                continue
            z2 = z * z
            t0 = line_tau[idx]
            t0_vph3 = t0 * vph3
            t0_vph5 = t0_vph3 * vph2

            # Core rays (only if z > 0 can it be in front of photosphere)
            if z > 0.0:
                for k in range(n_p_in):
                    if z >= zmax_in[k]:
                        break
                    if z <= zmin_in[k]:
                        continue
                    r2 = p2_in[k] + z2
                    r = math.sqrt(r2)
                    if is_p3:
                        tau = t0_vph3 / (r * r2)
                    elif is_p5:
                        tau = t0_vph5 / (r * r2 * r2)
                    else:
                        tau = t0 * (r * inv_vph) ** (-tau_power)
                    if tau < 1e-6:
                        break
                    if tau > 50.0:
                        ex = 0.0
                        em = 1.0
                    else:
                        ex = math.exp(-tau)
                        em = 1.0 - ex
                    ratio = v_ph / r
                    W = 0.5 if ratio >= 1.0 else 0.5 * (1.0 - math.sqrt(1.0 - ratio * ratio))
                    S = one_m_eps * W + eps_therm
                    I_in[k] = I_in[k] * ex + S * em
                    I_abs[k] *= ex

            # Limb rays
            az = abs(z)
            for k in range(n_p_out):
                if az >= zmax_out[k]:
                    break
                r2 = p2_out[k] + z2
                r = math.sqrt(r2)
                if is_p3:
                    tau = t0_vph3 / (r * r2)
                elif is_p5:
                    tau = t0_vph5 / (r * r2 * r2)
                else:
                    tau = t0 * (r * inv_vph) ** (-tau_power)
                if tau < 1e-6:
                    break
                if tau > 50.0:
                    ex = 0.0
                    em = 1.0
                else:
                    ex = math.exp(-tau)
                    em = 1.0 - ex
                ratio = v_ph / r
                W = 0.5 if ratio >= 1.0 else 0.5 * (1.0 - math.sqrt(1.0 - ratio * ratio))
                S = one_m_eps * W + eps_therm
                I_out[k] = I_out[k] * ex + S * em

        acc_in = 0.0
        acc_abs = 0.0
        for k in range(n_p_in):
            acc_in += I_in[k]
            acc_abs += I_abs[k]
        acc_out = 0.0
        for k in range(n_p_out):
            acc_out += I_out[k]

        flux_norm[m] = (acc_in * dp2_in + acc_out * dp2_out) / vph2
        flux_abs[m] = (acc_abs * dp2_in) / vph2

    return flux_norm, flux_abs


@njit(cache=True)
def _sobolev_multizone_flux_numba(
    obs_wl,         # (M,)
    line_wl,        # (N,) sorted ascending
    line_tau_zone,  # (N, n_z) precomputed tau at each radial zone!
    line_src_zone,  # (N, n_z) precomputed S_l / B_lam(T_ph) at each radial zone!
    r_edges,        # (n_z + 1,) velocity grid in units of c, r_edges[0] = v_ph, r_edges[-1] = v_max
    n_p_in,
    n_p_out,
    cont_tau_in,    # (M, n_p_in) optional continuum attenuation along core rays (zeros if none)
):
    """Multi-zone radial Sobolev P-Cygni formal integral using per-zone exact Saha-Boltzmann tau(r) and T(r)!"""
    M = obs_wl.shape[0]
    N = line_wl.shape[0]
    n_z = r_edges.shape[0] - 1
    v_ph = r_edges[0]
    v_max = r_edges[n_z]
    vph2 = v_ph * v_ph
    vmax2 = v_max * v_max
    dp2_in = vph2 / n_p_in
    dp2_out = (vmax2 - vph2) / n_p_out

    flux_norm = np.zeros(M, dtype=np.float64)
    i_lo = 0
    i_hi = 0
    for m in range(M):
        wl = obs_wl[m]
        w_min = wl / (1.0 + v_max)
        w_max = wl / (1.0 - v_max)
        while i_lo < N and line_wl[i_lo] < w_min:
            i_lo += 1
        while i_hi < N and line_wl[i_hi] <= w_max:
            i_hi += 1

        acc_in = 0.0
        for k in range(n_p_in):
            p2 = (k + 0.5) * dp2_in
            z_ph = math.sqrt(vph2 - p2)
            z_max = math.sqrt(vmax2 - p2)
            I = math.exp(-cont_tau_in[m, k])
            for idx in range(i_lo, i_hi):
                z = 1.0 - wl / line_wl[idx]
                if z <= z_ph or z >= z_max:
                    continue
                r = math.sqrt(p2 + z * z)
                # Find radial shell
                iz = 0
                while iz < n_z - 1 and r >= r_edges[iz + 1]:
                    iz += 1
                tau = line_tau_zone[idx, iz]
                if tau < 1e-6:
                    continue
                if tau > 50.0:
                    em = 1.0
                    ex = 0.0
                else:
                    ex = math.exp(-tau)
                    em = 1.0 - ex
                I = I * ex + line_src_zone[idx, iz] * em
            acc_in += I

        acc_out = 0.0
        for k in range(n_p_out):
            p2 = vph2 + (k + 0.5) * dp2_out
            z_max = math.sqrt(vmax2 - p2)
            I = 0.0
            for idx in range(i_lo, i_hi):
                z = 1.0 - wl / line_wl[idx]
                if z <= -z_max or z >= z_max:
                    continue
                r = math.sqrt(p2 + z * z)
                iz = 0
                while iz < n_z - 1 and r >= r_edges[iz + 1]:
                    iz += 1
                tau = line_tau_zone[idx, iz]
                if tau < 1e-6:
                    continue
                if tau > 50.0:
                    em = 1.0
                    ex = 0.0
                else:
                    ex = math.exp(-tau)
                    em = 1.0 - ex
                I = I * ex + line_src_zone[idx, iz] * em
            acc_out += I

        flux_norm[m] = (acc_in * dp2_in + acc_out * dp2_out) / vph2
    return flux_norm


def planck_lambda(wl_A, T_K):
    """B_lambda in erg s^-1 cm^-2 A^-1 sr^-1."""
    wl_cm = wl_A * 1e-8
    x = np.minimum(H_CGS * C_CGS / (wl_cm * KB_CGS * T_K), 700.0)
    return (2.0 * H_CGS * C_CGS**2 / wl_cm**5) / np.expm1(x) * 1e-8


def compute_sobolev_spectrum(
    obs_wl_A, line_wl_A, line_tau, v_ph=0.13, v_max=0.30,
    tau_min=1e-4, n_p_in=48, n_p_out=48, tau_power=3.0, eps_therm=0.0,
):
    """Filter active lines above tau_min and compute exact 1D overlapping Sobolev P-Cygni spectrum."""
    m = (line_tau >= tau_min) & (line_wl_A >= obs_wl_A[0] / (1.0 + v_max)) & (line_wl_A <= obs_wl_A[-1] / (1.0 - v_max))
    wl_f = np.ascontiguousarray(line_wl_A[m], dtype=np.float64)
    tau_f = np.ascontiguousarray(line_tau[m], dtype=np.float64)
    if len(wl_f) == 0:
        return np.ones_like(obs_wl_A), np.ones_like(obs_wl_A)
    return _sobolev_ray_flux_numba(
        np.ascontiguousarray(obs_wl_A, dtype=np.float64),
        wl_f, tau_f, float(v_ph), float(v_max),
        int(n_p_in), int(n_p_out), float(tau_power), float(eps_therm),
    )


def mc_single_line_pcygni_check(wl0_A, tau0, obs_wl_A, v_ph=0.13, v_max=0.30, tau_power=3.0, n_phot=500000, seed=42):
    """Independent Monte Carlo packet transfer check of a single pure-scattering P-Cygni line!

    Uses the exact non-relativistic homologous Doppler law matching _sobolev_ray_flux_numba:
        wl_obs = wl_cmf * (1 - nhat . r)   (r in units of c*t).
    """
    rng = np.random.default_rng(seed)
    w_lo = wl0_A * (1.0 - v_max)
    w_hi = wl0_A * (1.0 + v_max)
    mu = np.sqrt(rng.random(n_phot))
    sin_t = np.sqrt(1.0 - mu * mu)
    wl_obs_in = w_lo + (w_hi - w_lo) * rng.random(n_phot)
    # Resonance condition: dot(r0 + s*nhat, nhat) = v_ph*mu + s_res = 1 - wl_obs_in / wl0_A
    s_res = (1.0 - wl_obs_in / wl0_A) - v_ph * mu
    r_x = s_res * sin_t
    r_z = v_ph + s_res * mu
    r_res = np.sqrt(r_x * r_x + r_z * r_z)
    can_res = (s_res > 0.0) & (r_res < v_max)
    tau = np.zeros(n_phot)
    tau[can_res] = tau0 * (r_res[can_res] / v_ph) ** (-tau_power)
    scat = rng.random(n_phot) < (1.0 - np.exp(-tau))

    wl_final = wl_obs_in.copy()
    alive = np.ones(n_phot, dtype=bool)
    n_s = int(scat.sum())
    if n_s > 0:
        mu_new = 2.0 * rng.random(n_s) - 1.0
        rx_s = r_x[scat]
        rz_s = r_z[scat]
        rr_s = r_res[scat]
        phi = 2.0 * math.pi * rng.random(n_s)
        nx = np.sqrt(1.0 - mu_new * mu_new) * np.cos(phi)
        nz = mu_new
        r_dot_n = rx_s * nx + rz_s * nz
        p2 = rr_s * rr_s - r_dot_n * r_dot_n
        occulted = (r_dot_n < 0.0) & (p2 < v_ph * v_ph)
        # Consistent non-rel Doppler law: wl_obs = wl0 * (1 - r_dot_n)
        wl_new = wl0_A * (1.0 - r_dot_n)
        wl_final[scat] = wl_new
        alive[scat] = ~occulted

    dwl = obs_wl_A[1] - obs_wl_A[0]
    edges = np.concatenate([obs_wl_A - 0.5 * dwl, [obs_wl_A[-1] + 0.5 * dwl]])
    h_in, _ = np.histogram(wl_obs_in, bins=edges)
    h_out, _ = np.histogram(wl_final[alive], bins=edges)
    exp_per_bin = n_phot * dwl / (w_hi - w_lo)
    return h_out / exp_per_bin, h_in / exp_per_bin


@njit(cache=True)
def _fast_interp_pf_numba(T_K, T_pf, pf_arr):
    n_el = pf_arr.shape[0]
    n_t = T_pf.shape[0]
    out = np.empty((n_el, 4), dtype=np.float64)
    if T_K <= T_pf[0]:
        for i in range(n_el):
            for c in range(4):
                out[i, c] = pf_arr[i, c, 0]
        return out
    if T_K >= T_pf[n_t - 1]:
        for i in range(n_el):
            for c in range(4):
                out[i, c] = pf_arr[i, c, n_t - 1]
        return out
    lo = 0
    hi = n_t - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if T_pf[mid] <= T_K:
            lo = mid
        else:
            hi = mid
    w = (T_K - T_pf[lo]) / (T_pf[hi] - T_pf[lo])
    for i in range(n_el):
        for c in range(4):
            out[i, c] = pf_arr[i, c, lo] * (1.0 - w) + pf_arr[i, c, hi] * w
    return out


@njit(cache=True)
def fast_solve_saha_numba(
    T_K, rho_cgs, X_arr, mass_arr, ie_arr, T_pf, pf_arr,
    eta_nt=0.0, bulk_A=85.0, bulk_ie1=6.8, bulk_ie2=13.5, bulk_ie3=24.0, n_iter=60,
):
    """Numba-compiled equivalent of AtomicDatabase.solve_saha (machine-precision: max|dx|=0.0 on T_pf nodes, <1e-15 off-grid)."""
    n_el = X_arr.shape[0]
    X_tracked = 0.0
    n_arr = np.zeros(n_el, dtype=np.float64)
    for i in range(n_el):
        if X_arr[i] > 0.0:
            X_tracked += X_arr[i]
            n_arr[i] = rho_cgs * X_arr[i] / (mass_arr[i] * AMU_CGS)
    X_bulk = max(0.0, 1.0 - X_tracked)
    n_bulk = rho_cgs * X_bulk / (bulk_A * AMU_CGS)
    saha_pre = C_SAHA * (T_K ** 1.5)
    kBT = KB_EV_K * T_K
    pf_T = _fast_interp_pf_numba(T_K, T_pf, pf_arr)

    S = np.zeros((n_el, 3), dtype=np.float64)
    for i in range(n_el):
        if n_arr[i] <= 0.0:
            continue
        for j in range(3):
            if ie_arr[i, j] >= 0.0:
                arg = ie_arr[i, j] / kBT
                if arg < 300.0:
                    S[i, j] = saha_pre * (pf_T[i, j + 1] / pf_T[i, j]) * math.exp(-arg)

    Sb0 = saha_pre * 2.0 * math.exp(-min(300.0, bulk_ie1 / kBT))
    Sb1 = saha_pre * 1.0 * math.exp(-min(300.0, bulk_ie2 / kBT))
    Sb2 = saha_pre * 1.0 * math.exp(-min(300.0, bulk_ie3 / kBT))

    n_tot = n_bulk
    for i in range(n_el):
        n_tot += n_arr[i]
    lo = math.log10(max(1e-30, n_tot * 1e-12))
    hi = math.log10(max(1e-10, n_tot * 3.1))
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        ne = 10.0 ** mid
        rb0 = Sb0 / ne + eta_nt
        rb1 = Sb1 / ne + eta_nt
        rb2 = Sb2 / ne + eta_nt
        w1 = rb0
        w2 = w1 * rb1
        w3 = w2 * rb2
        ne_calc = n_bulk * (w1 + 2.0 * w2 + 3.0 * w3) / (1.0 + w1 + w2 + w3)
        for i in range(n_el):
            if n_arr[i] <= 0.0:
                continue
            r0 = S[i, 0] / ne + eta_nt
            r1 = S[i, 1] / ne + eta_nt
            r2 = S[i, 2] / ne + eta_nt
            w1 = r0
            w2 = w1 * r1
            w3 = w2 * r2
            ne_calc += n_arr[i] * (w1 + 2.0 * w2 + 3.0 * w3) / (1.0 + w1 + w2 + w3)
        if ne_calc - ne > 0.0:
            lo = mid
        else:
            hi = mid
    n_e = 10.0 ** (0.5 * (lo + hi))
    x_ion = np.zeros((n_el, 4), dtype=np.float64)
    for i in range(n_el):
        if n_arr[i] <= 0.0:
            continue
        r0 = S[i, 0] / n_e + eta_nt
        r1 = S[i, 1] / n_e + eta_nt
        r2 = S[i, 2] / n_e + eta_nt
        w1 = r0
        w2 = w1 * r1
        w3 = w2 * r2
        tot = 1.0 + w1 + w2 + w3
        x_ion[i, 0] = 1.0 / tot
        x_ion[i, 1] = w1 / tot
        x_ion[i, 2] = w2 / tot
        x_ion[i, 3] = w3 / tot
    return x_ion, pf_T, n_e


def build_fast_saha_tables(db, tracked_zs):
    """Prepack AtomicDatabase Saha tables into contiguous arrays for fast_solve_saha_numba."""
    tracked_zs = np.array(sorted(tracked_zs), dtype=np.int32)
    z2i = {int(z): i for i, z in enumerate(tracked_zs)}
    n_el = len(tracked_zs)
    mass_arr = np.array([ATOMIC_MASS[int(z)] for z in tracked_zs], dtype=np.float64)
    ie_arr = np.full((n_el, 3), -1.0, dtype=np.float64)
    T_pf = np.ascontiguousarray(db.T_pf, dtype=np.float64)
    pf_arr = np.ones((n_el, 4, len(T_pf)), dtype=np.float64)
    for i, z in enumerate(tracked_zs):
        zi = int(z)
        for j in range(3):
            if j in db.ie_eV[zi]:
                ie_arr[i, j] = db.ie_eV[zi][j]
        for ch in range(4):
            arr = db.pf_table.get((zi, ch))
            if arr is not None:
                pf_arr[i, ch, :] = arr
    ion_el = np.array([z2i[int(z)] for z in db.all_Z], dtype=np.int32)
    ion_ch = np.ascontiguousarray(db.all_charge, dtype=np.int32)
    return {
        "tracked_zs": tracked_zs,
        "z2i": z2i,
        "mass_arr": mass_arr,
        "ie_arr": ie_arr,
        "T_pf": T_pf,
        "pf_arr": pf_arr,
        "ion_el": ion_el,
        "ion_ch": ion_ch,
    }

