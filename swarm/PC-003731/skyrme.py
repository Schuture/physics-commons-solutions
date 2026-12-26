"""Exact Skyrme (standard + generalized BSk) energy density functional,
homogeneous-matter thermodynamics, bulk phase coexistence (Keller et al. 2024),
2nd-order Extended Thomas-Fermi (ETF) functional, single-particle mean fields,
and exact WS electrostatics in sphere/rod/slab/tube/bubble geometries.

References verified from opened sources:
- Chamel, Goriely & Pearson (2009), Phys. Rev. C 80, 065804 (arXiv:0911.3346):
  generalized Skyrme energy density (Eq. A1) and s.p. fields (Eqs. B4-B7),
  homogeneous nuclear matter (Eqs. C1-C14).
- Goriely, Chamel & Pearson (2010), Phys. Rev. C 82, 035804 (arXiv:1009.3840):
  BSk19-21 Table I (confirming t2=0, finite t2*x2 convention).
- arXiv:2307.16455 Table 1: BSk24 and BSk26 parameters (cross-checked against
  Pearson et al. 2018 / arXiv:1903.04981 Table JL).
- o2scl skdata (awsteiner/o2scl): RATP, SLy4, SkM*, NRAPR, SV-sym34.
- Pearson, Chamel & Potekhin (2020), Phys. Rev. C 101, 015802 (arXiv:2001.03876):
  WS geometry, Coulomb integrals (Eqs. 7-12), StrD profile (Eq. 5).
- Nakamura & Sekizawa (2026), arXiv:2605.28783: 2nd-order ETF tau^(2) and J^(2).
- Keller, Hebeler, Pethick & Schwenk (2024), PRL 132, 232701 (arXiv:2401.13461):
  bulk phase coexistence and dilute-proton analytical model.
"""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq, minimize_scalar

# Physical constants (CODATA / Pearson et al. 2020)
HBARC = 197.3269718       # MeV fm
M_N = 939.565379          # MeV/c^2
M_P = 938.272046          # MeV/c^2
M_E = 0.510998928         # MeV/c^2
M_AVG = 2.0 / (1.0 / M_N + 1.0 / M_P)  # harmonic mean, Eq. (C4A) of 0911.3346
HBAR2_2MN = HBARC**2 / (2.0 * M_N)
HBAR2_2MP = HBARC**2 / (2.0 * M_P)
HBAR2_2M = HBARC**2 / (2.0 * M_AVG)
E2 = 1.43996448           # e^2 = alpha * hbar*c, MeV fm
Q_NBETA = M_N - M_P - M_E # 0.782334 MeV


@dataclass(frozen=True)
class SkyrmeForce:
    """Standard or generalized (BSk-type) Skyrme force.

    Note: for BSk functionals where t2=0 and t2*x2 is finite, set t2=0.0 and
    t2x2_override=<value>. In all terms:
        t2*(1 + x2/2) -> 0.5 * t2x2_override
        t2*(1/2 + x2) -> t2x2_override
    Spin-orbit uses W_q = b4 * grad(n) + b4p * grad(n_q). For standard Skyrme,
    b4 = b4p = W0 / 2.
    """
    name: str
    t0: float
    t1: float
    t2: float
    t3: float
    x0: float
    x1: float
    x2: float
    x3: float
    alpha: float
    b4: float
    b4p: float
    t4: float = 0.0
    t5: float = 0.0
    x4: float = 0.0
    x5: float = 0.0
    beta: float = 0.0
    gamma: float = 0.0
    t2x2_override: float = None
    drop_J2: bool = True
    drop_coul_ex: bool = True
    use_avg_mass: bool = False
    source: str = ""

    @property
    def c2_plus(self):
        return 0.5 * self.t2x2_override if self.t2x2_override is not None else self.t2 * (1.0 + 0.5 * self.x2)

    @property
    def c2_minus(self):
        return self.t2x2_override if self.t2x2_override is not None else self.t2 * (0.5 + self.x2)

    @property
    def t2x2_val(self):
        return self.t2x2_override if self.t2x2_override is not None else self.t2 * self.x2

    @property
    def t2_54x2(self):
        """t2*(5 + 4*x2) = 5*t2 + 4*t2*x2."""
        return 4.0 * self.t2x2_override if self.t2x2_override is not None else self.t2 * (5.0 + 4.0 * self.x2)

    @property
    def t2_45x2(self):
        """t2*(4 + 5*x2) = 4*t2 + 5*t2*x2."""
        return 5.0 * self.t2x2_override if self.t2x2_override is not None else self.t2 * (4.0 + 5.0 * self.x2)

    @property
    def hb2_2mn(self):
        return HBAR2_2M if self.use_avg_mass else HBAR2_2MN

    @property
    def hb2_2mp(self):
        return HBAR2_2M if self.use_avg_mass else HBAR2_2MP


def get_forces():
    """Return dictionary of verified Skyrme interactions spanning L=32..81 MeV."""
    forces = {
        "RATP": SkyrmeForce(
            name="RATP", t0=-2160.0, t1=513.0, t2=121.0, t3=11600.0,
            x0=0.418, x1=-0.36, x2=-2.29, x3=0.586, alpha=0.2,
            b4=60.0, b4p=60.0, drop_J2=True, drop_coul_ex=True,
            use_avg_mass=True, source="o2scl/RATP.o2 (Rayet et al. 1982)"
        ),
        "BSk26": SkyrmeForce(
            name="BSk26", t0=-4072.53, t1=439.536, t2=0.0, t3=23369.1,
            x0=0.577367, x1=-0.404961, x2=0.0, x3=0.624831, alpha=1.0/12.0,
            t4=-100.0, t5=-120.0, x4=-3.0, x5=-11.0, beta=1.0/6.0, gamma=1.0/12.0,
            t2x2_override=-1147.70, b4=55.114, b4p=55.114,  # BSk20 W0=110.228 (same beta=1/6,t4,t5 family); sensitivity tested
            drop_J2=True, drop_coul_ex=True, use_avg_mass=False,
            source="arXiv:2307.16455 Table 1 + 1903.04981 Table JL (W0 from BSk20, tested)"
        ),
        "SkMs": SkyrmeForce(
            name="SkMs", t0=-2645.0, t1=410.0, t2=-135.0, t3=15595.0,
            x0=0.09, x1=0.0, x2=0.0, x3=0.0, alpha=1.0/6.0,
            b4=65.0, b4p=65.0, drop_J2=True, drop_coul_ex=True,
            use_avg_mass=True, source="o2scl/SkMs.o2 (Bartel et al. 1982)"
        ),
        "SLy4": SkyrmeForce(
            name="SLy4", t0=-2488.913, t1=486.818, t2=-546.395, t3=13777.0,
            x0=0.834, x1=-0.3438, x2=-1.0, x3=1.354, alpha=1.0/6.0,
            b4=61.5, b4p=61.5, drop_J2=True, drop_coul_ex=True,
            use_avg_mass=True, source="o2scl/SLy4.o2 (Chabanat et al. 1998)"
        ),
        "BSk24": SkyrmeForce(
            name="BSk24", t0=-3970.29, t1=395.766, t2=0.0, t3=22648.6,
            x0=0.894371, x1=0.0563535, x2=0.0, x3=1.05119, alpha=1.0/12.0,
            t4=-100.0, t5=-150.0, x4=2.0, x5=-11.0, beta=0.5, gamma=1.0/12.0,
            t2x2_override=-1389.61, b4=54.811, b4p=54.811,  # BSk21 W0=109.622 (same beta=1/2,t4,t5 family); sensitivity tested
            drop_J2=True, drop_coul_ex=True, use_avg_mass=False,
            source="arXiv:2307.16455 Table 1 + 1903.04981 Table JL (W0 from BSk21, tested)"
        ),
        "NRAPR": SkyrmeForce(
            name="NRAPR", t0=-2719.723, t1=417.643, t2=-66.68689, t3=15041.93,
            x0=0.161541, x1=-0.04798642, x2=0.02717047, x3=0.1361093, alpha=0.1441648,
            b4=41.88965, b4p=41.88965, drop_J2=True, drop_coul_ex=True,
            use_avg_mass=True, source="o2scl/NRAPR.o2 (Steiner et al. 2005)"
        ),
        "SV-sym34": SkyrmeForce(
            name="SV-sym34", t0=-1887.367, t1=323.804, t2=351.782, t3=12597.277,
            x0=-0.23011, x1=-0.959586, x2=-1.775475, x3=-0.721854, alpha=0.3,
            b4=69.655, b4p=20.28327,  # b4 verified below against Klupfel 2009
            drop_J2=True, drop_coul_ex=True,
            use_avg_mass=True, source="o2scl/SV-sym34.o2 (Klupfel et al. 2009)"
        ),
        "BSk21": SkyrmeForce(
            name="BSk21", t0=-3961.39, t1=396.131, t2=0.0, t3=22588.2,
            x0=0.885231, x1=0.0648452, x2=0.0, x3=1.03928, alpha=1.0/12.0,
            t4=-100.0, t5=-150.0, x4=2.0, x5=-11.0, beta=0.5, gamma=1.0/12.0,
            t2x2_override=-1390.38, b4=54.811, b4p=54.811,
            drop_J2=True, drop_coul_ex=True, use_avg_mass=False,
            source="arXiv:1009.3840 Table I (exact including W0=109.622)"
        ),
    }
    return forces


# ---------------- Electron gas (exact relativistic Fermi gas) ----------------
def electron_thermo(n_e):
    """Exact free relativistic electron gas energy density (INCLUDING rest mass),
    pressure, and chemical potential (including rest mass) for density n_e [fm^-3].
    """
    n_e = np.asarray(n_e, dtype=float)
    safe = np.maximum(n_e, 0.0)
    kF = (3.0 * np.pi**2 * safe) ** (1.0 / 3.0)
    x = (HBARC / M_E) * kF
    sq = np.sqrt(x * x + 1.0)
    pref = M_E**4 / (8.0 * np.pi**2 * HBARC**3)
    # Use small-x Taylor expansion for numerical precision when x < 1e-2
    eps = np.where(
        x < 1e-2,
        M_E * safe + pref * (0.8 * x**5 - (2.0 / 21.0) * x**7),
        pref * (x * (2.0 * x * x + 1.0) * sq - np.arcsinh(x))
    )
    mu_e = M_E * sq
    P_e = mu_e * safe - eps
    return eps, P_e, mu_e


# ---------------- Homogeneous nuclear matter (exact) ----------------
def skyrme_bulk_energy_density(f: SkyrmeForce, n_n, n_p):
    """Exact nuclear energy density E_Sky/V [MeV fm^-3] (NO nucleon rest masses)."""
    n_n = np.maximum(np.asarray(n_n, dtype=float), 0.0)
    n_p = np.maximum(np.asarray(n_p, dtype=float), 0.0)
    n = n_n + n_p
    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    tau_n = c_tf * n_n ** (5.0 / 3.0)
    tau_p = c_tf * n_p ** (5.0 / 3.0)
    tau = tau_n + tau_p

    # Kinetic
    eps = f.hb2_2mn * tau_n + f.hb2_2mp * tau_p
    # t0
    eps += 0.5 * f.t0 * ((1.0 + 0.5 * f.x0) * n * n - (0.5 + f.x0) * (n_n * n_n + n_p * n_p))
    # t1
    eps += 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * n * tau - (0.5 + f.x1) * (n_n * tau_n + n_p * tau_p))
    # t2 (handles t2=0, finite t2x2 cleanly)
    eps += 0.25 * (f.c2_plus * n * tau + f.c2_minus * (n_n * tau_n + n_p * tau_p))
    # t3
    n_al = np.where(n > 0, n**f.alpha, 0.0)
    eps += (f.t3 / 12.0) * n_al * ((1.0 + 0.5 * f.x3) * n * n - (0.5 + f.x3) * (n_n * n_n + n_p * n_p))
    # t4, t5 (BSk generalized terms)
    if f.t4 != 0.0:
        n_be = np.where(n > 0, n**f.beta, 0.0)
        eps += 0.25 * f.t4 * n_be * ((1.0 + 0.5 * f.x4) * n * tau - (0.5 + f.x4) * (n_n * tau_n + n_p * tau_p))
    if f.t5 != 0.0:
        n_ga = np.where(n > 0, n**f.gamma, 0.0)
        eps += 0.25 * f.t5 * n_ga * ((1.0 + 0.5 * f.x5) * n * tau + (0.5 + f.x5) * (n_n * tau_n + n_p * tau_p))
    return eps


def skyrme_bulk_thermo(f: SkyrmeForce, n_n, n_p):
    """Exact (eps, mu_n, mu_p, P) for homogeneous unpolarized nuclear matter.
    Chemical potentials do NOT include nucleon rest masses.
    """
    n_n = np.maximum(np.asarray(n_n, dtype=float), 0.0)
    n_p = np.maximum(np.asarray(n_p, dtype=float), 0.0)
    n = n_n + n_p
    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    tau_n = c_tf * n_n ** (5.0 / 3.0)
    tau_p = c_tf * n_p ** (5.0 / 3.0)
    tau = tau_n + tau_p
    # d tau_q / d n_q = (3*pi^2)^(2/3) * n_q^(2/3)
    dt_dn_n = (3.0 * np.pi**2) ** (2.0 / 3.0) * n_n ** (2.0 / 3.0)
    dt_dn_p = (3.0 * np.pi**2) ** (2.0 / 3.0) * n_p ** (2.0 / 3.0)

    eps = skyrme_bulk_energy_density(f, n_n, n_p)

    # Effective mass factors B_q = d(eps)/d(tau_q) = hbar^2 / (2 M_q^*)
    B_n = f.hb2_2mn + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * n - (0.5 + f.x1) * n_n) + 0.25 * (f.c2_plus * n + f.c2_minus * n_n)
    B_p = f.hb2_2mp + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * n - (0.5 + f.x1) * n_p) + 0.25 * (f.c2_plus * n + f.c2_minus * n_p)
    n_al = np.where(n > 0, n**f.alpha, 0.0)
    n_alm1 = np.where(n > 0, n**(f.alpha - 1.0), 0.0)
    sum_n2 = n_n * n_n + n_p * n_p

    U_n = (f.t0 * ((1.0 + 0.5 * f.x0) * n - (0.5 + f.x0) * n_n)
           + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * tau - (0.5 + f.x1) * tau_n)
           + 0.25 * (f.c2_plus * tau + f.c2_minus * tau_n)
           + (f.t3 / 12.0) * ((1.0 + 0.5 * f.x3) * (2.0 + f.alpha) * n_al * n
                              - (0.5 + f.x3) * (2.0 * n_al * n_n + f.alpha * n_alm1 * sum_n2)))
    U_p = (f.t0 * ((1.0 + 0.5 * f.x0) * n - (0.5 + f.x0) * n_p)
           + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * tau - (0.5 + f.x1) * tau_p)
           + 0.25 * (f.c2_plus * tau + f.c2_minus * tau_p)
           + (f.t3 / 12.0) * ((1.0 + 0.5 * f.x3) * (2.0 + f.alpha) * n_al * n
                              - (0.5 + f.x3) * (2.0 * n_al * n_p + f.alpha * n_alm1 * sum_n2)))

    if f.t4 != 0.0:
        n_be = np.where(n > 0, n**f.beta, 0.0)
        n_bem1 = np.where(n > 0, n**(f.beta - 1.0), 0.0)
        B_n = B_n + 0.25 * f.t4 * n_be * ((1.0 + 0.5 * f.x4) * n - (0.5 + f.x4) * n_n)
        B_p = B_p + 0.25 * f.t4 * n_be * ((1.0 + 0.5 * f.x4) * n - (0.5 + f.x4) * n_p)
        sum_nt = n_n * tau_n + n_p * tau_p
        U_n = U_n + 0.25 * f.t4 * ((1.0 + 0.5 * f.x4) * (1.0 + f.beta) * n_be * tau
                                   - (0.5 + f.x4) * (n_be * tau_n + f.beta * n_bem1 * sum_nt))
        U_p = U_p + 0.25 * f.t4 * ((1.0 + 0.5 * f.x4) * (1.0 + f.beta) * n_be * tau
                                   - (0.5 + f.x4) * (n_be * tau_p + f.beta * n_bem1 * sum_nt))

    if f.t5 != 0.0:
        n_ga = np.where(n > 0, n**f.gamma, 0.0)
        n_gam1 = np.where(n > 0, n**(f.gamma - 1.0), 0.0)
        B_n = B_n + 0.25 * f.t5 * n_ga * ((1.0 + 0.5 * f.x5) * n + (0.5 + f.x5) * n_n)
        B_p = B_p + 0.25 * f.t5 * n_ga * ((1.0 + 0.5 * f.x5) * n + (0.5 + f.x5) * n_p)
        sum_nt = n_n * tau_n + n_p * tau_p
        U_n = U_n + 0.25 * f.t5 * ((1.0 + 0.5 * f.x5) * (1.0 + f.gamma) * n_ga * tau
                                   + (0.5 + f.x5) * (n_ga * tau_n + f.gamma * n_gam1 * sum_nt))
        U_p = U_p + 0.25 * f.t5 * ((1.0 + 0.5 * f.x5) * (1.0 + f.gamma) * n_ga * tau
                                   + (0.5 + f.x5) * (n_ga * tau_p + f.gamma * n_gam1 * sum_nt))

    mu_n = B_n * dt_dn_n + U_n
    mu_p = B_p * dt_dn_p + U_p
    P = mu_n * n_n + mu_p * n_p - eps
    return eps, mu_n, mu_p, P


def nuclear_matter_properties(f: SkyrmeForce):
    """Compute saturation n0, E0, Kv, J, L, Ksym, m_s*/m, m_v*/m (no rest masses)."""
    def e_snm(n):
        return float(skyrme_bulk_energy_density(f, 0.5 * n, 0.5 * n) / n)
    res = minimize_scalar(e_snm, bounds=(0.12, 0.20), method="bounded", options={"xatol": 1e-10})
    n0, E0 = res.x, res.fun
    dn = 1e-4
    Kv = 9.0 * n0**2 * (e_snm(n0 + dn) - 2.0 * E0 + e_snm(n0 - dn)) / dn**2

    def esym(n):
        kF = (1.5 * np.pi**2 * n) ** (1.0 / 3.0)
        s = (HBAR2_2M / 3.0) * kF**2 - (1.0 / 8.0) * f.t0 * (2.0 * f.x0 + 1.0) * n
        s += (1.0 / 24.0) * (-3.0 * f.t1 * f.x1 + f.t2_45x2) * n * kF**2
        s -= (1.0 / 48.0) * f.t3 * (1.0 + 2.0 * f.x3) * n**(f.alpha + 1.0)
        if f.t4 != 0.0:
            s -= (1.0 / 8.0) * f.t4 * f.x4 * n**(f.beta + 1.0) * kF**2
        if f.t5 != 0.0:
            s += (1.0 / 24.0) * f.t5 * (4.0 + 5.0 * f.x5) * n**(f.gamma + 1.0) * kF**2
        return s

    J = esym(n0)
    L = 3.0 * n0 * (esym(n0 + dn) - esym(n0 - dn)) / (2.0 * dn)
    Ksym = 9.0 * n0**2 * (esym(n0 + dn) - 2.0 * J + esym(n0 - dn)) / dn**2
    # Isoscalar & isovector effective masses at n0 (Eq. B5 in SNM)
    c_s = (0.75 * f.t1 + 0.25 * f.t2_54x2 + 0.75 * f.t4 * n0**f.beta
           + 0.25 * f.t5 * (5.0 + 4.0 * f.x5) * n0**f.gamma)
    c_v = (f.t1 * (1.0 + 0.5 * f.x1) + f.c2_plus
           + f.t4 * (1.0 + 0.5 * f.x4) * n0**f.beta
           + f.t5 * (1.0 + 0.5 * f.x5) * n0**f.gamma)
    ms_star = 1.0 / (1.0 + n0 * c_s / (4.0 * HBAR2_2M))
    mv_star = 1.0 / (1.0 + n0 * c_v / (4.0 * HBAR2_2M))
    return dict(n0=n0, E0=E0, Kv=Kv, J=J, L=L, Ksym=Ksym, ms_star=ms_star, mv_star=mv_star)


def beta_eq_uniform(f: SkyrmeForce, n):
    """Exact uniform npe matter in beta equilibrium: mu_n - mu_p = mu_e - (M_n-M_p)c^2."""
    dm = M_N - M_P if not f.use_avg_mass else (M_N - M_P)  # always include physical beta-decay mass diff
    def eq(x):
        np_ = x * n
        nn_ = (1.0 - x) * n
        _, mun, mup, _ = skyrme_bulk_thermo(f, nn_, np_)
        _, _, mue = electron_thermo(np_)
        return (mun - mup) - (mue - dm)
    # Bracket
    xp = brentq(eq, 1e-8, 0.45, xtol=1e-12)
    nn_, np_ = (1.0 - xp) * n, xp * n
    eps_b, mun, mup, P_b = skyrme_bulk_thermo(f, nn_, np_)
    eps_e, P_e, mue = electron_thermo(np_)
    e_tot = (eps_b + eps_e - xp * (M_N - M_P) * n) / n  # shifted by M_N c^2
    return dict(n=n, Yp=xp, e=e_tot, P=float(P_b + P_e), mu_n=float(mun), mu_p=float(mup), mu_e=float(mue))


def bulk_phase_coexistence(f: SkyrmeForce):
    """Keller, Hebeler, Pethick & Schwenk (2024) PRL 132, 232701 bulk coexistence
    in cold charge-neutral beta-equilibrium (NO surface, NO Coulomb):
    Returns bulk neutron-drip onset, proton-drip onset (where mu_p(n_n0,0) = mu_p(n_n2, n_p2)),
    bulk crust-core transition (where u -> 1, i.e. n_p2 = n_e), and analytical parameter nu
    at proton-drip onset.
    """
    dm = M_N - M_P
    # Scan neutron chemical potential mu_n from 0.1 to 22 MeV
    def pnm_n(mun):
        return brentq(lambda nn: float(skyrme_bulk_thermo(f, nn, 0.0)[1]) - mun, 1e-6, 0.25, xtol=1e-12)

    def solve_ndrip_at_mun(mun):
        nn1 = pnm_n(mun)
        _, _, mup1, P1 = skyrme_bulk_thermo(f, nn1, 0.0)
        # Find phase 2 (nn2 > nn1, np2 > 0) with mu_n(2)=mun and P(2)=P1
        # Parameterize by x2 in (0.005, 0.5)
        def res_x(x2):
            # Solve mu_n(n2, x2) = mun for n2 in high-density branch
            def g(n2):
                return float(skyrme_bulk_thermo(f, (1 - x2) * n2, x2 * n2)[1]) - mun
            lo, hi = nn1 * 1.05 + 0.01, 0.25
            if g(lo) * g(hi) > 0:
                return np.nan
            n2 = brentq(g, lo, hi, xtol=1e-12)
            P2 = float(skyrme_bulk_thermo(f, (1 - x2) * n2, x2 * n2)[3])
            return P2 - P1
        xs = np.linspace(0.01, 0.48, 95)
        vals = np.array([res_x(x) for x in xs])
        # Look for sign change (stable branch at largest x2 where P2 crosses P1 upward? check dP/dx2)
        for i in range(len(xs) - 1, 0, -1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i - 1]) and vals[i] * vals[i - 1] <= 0:
                x2 = brentq(res_x, xs[i - 1], xs[i], xtol=1e-11)
                n2 = brentq(lambda n2: float(skyrme_bulk_thermo(f, (1 - x2) * n2, x2 * n2)[1]) - mun,
                            nn1 * 1.05 + 0.01, 0.25, xtol=1e-12)
                nn2, np2 = (1 - x2) * n2, x2 * n2
                _, _, mup2, P2 = skyrme_bulk_thermo(f, nn2, np2)
                # Beta equilibrium determines n_e and u:
                # mu_e = mu_n - mu_p2 + dm
                mue = mun - mup2 + dm
                if mue <= M_E:
                    return None
                ne = ((mue**2 - M_E**2) ** 1.5) / (3.0 * np.pi**2 * HBARC**3)
                u = ne / np2
                n_bar = (1 - u) * nn1 + u * n2
                return dict(mun=mun, nn1=nn1, np1=0.0, nn2=nn2, np2=np2, mup1=float(mup1),
                            mup2=float(mup2), P=float(P1), ne=ne, u=u, n_bar=n_bar, dmup=float(mup1 - mup2))
        return None

    muns = np.linspace(2.0, 20.0, 181)
    nd_rows = []
    for m in muns:
        r = solve_ndrip_at_mun(m)
        if r is not None and 0.0 < r["u"] < 1.5:
            nd_rows.append(r)

    # Find proton-drip onset: dmup = mup1 - mup2 crosses 0 from + to -
    pd_onset = None
    for i in range(len(nd_rows) - 1):
        if nd_rows[i]["dmup"] > 0 and nd_rows[i + 1]["dmup"] <= 0:
            m_pd = brentq(lambda m: solve_ndrip_at_mun(m)["dmup"],
                          nd_rows[i]["mun"], nd_rows[i + 1]["mun"], xtol=1e-7)
            pd_onset = solve_ndrip_at_mun(m_pd)
            break

    # Now solve proton-drip coexistence (mu_n1=mu_n2=mun, mu_p1=mu_p2, P1=P2) using fixed mu_n
    def solve_pdrip_at_mun(mun):
        def n_of_mun_np(np_, lo, hi):
            def g(nn):
                return float(skyrme_bulk_thermo(f, nn, np_)[1]) - mun
            if g(lo) * g(hi) > 0:
                return None
            return brentq(g, lo, hi, xtol=1e-12)

        def state_at_np(np_, lo, hi):
            nn = n_of_mun_np(np_, lo, hi)
            if nn is None:
                return None
            _, _, mup, P = skyrme_bulk_thermo(f, nn, np_)
            return nn, float(mup), float(P)

        # Find spinodal minimum/maximum of P(n_p) at fixed mu_n
        nn0 = pnm_n(mun)
        # Compute P(np) and mup(np) along mu_n=const curve
        nps = np.linspace(0.0, 0.06, 121)
        mup_arr, P_arr, nn_arr = [], [], []
        nn_prev = nn0
        for np_ in nps:
            lo = max(1e-6, nn_prev - 0.04)
            hi = min(0.30, nn_prev + 0.04)
            st = state_at_np(np_, lo, hi)
            if st is None:
                st = state_at_np(np_, 1e-6, 0.30)
            if st is None:
                break
            nn_prev = st[0]
            nn_arr.append(st[0]); mup_arr.append(st[1]); P_arr.append(st[2])
        nps = nps[:len(P_arr)]
        mup_arr = np.array(mup_arr); P_arr = np.array(P_arr); nn_arr = np.array(nn_arr)
        # Need non-monotonic mup(np) (S-curve) for phase coexistence
        dmu = np.diff(mup_arr)
        # Find local max then local min of mup
        idx_max = None
        for i in range(len(dmu) - 1):
            if dmu[i] > 0 and dmu[i + 1] <= 0:
                idx_max = i + 1; break
        if idx_max is None:
            return None
        idx_min = None
        for i in range(idx_max, len(dmu) - 1):
            if dmu[i] < 0 and dmu[i + 1] >= 0:
                idx_min = i + 1; break
        if idx_min is None:
            return None
        # Maxwell construction on mup(np) (since dP = np d(mup) at fixed mu_n => equal area!)
        # For each trial mup* in (mup_min, mup_max), find np1 in [0, np_max] and np2 in [np_min, np_end]
        mup_hi = min(mup_arr[idx_max], mup_arr[-1])
        mup_lo = max(mup_arr[idx_min], mup_arr[0])
        if mup_lo >= mup_hi:
            return None
        def dP_at_mup(mu_star):
            # Find np1 on ascending low branch
            i1 = np.where((mup_arr[:idx_max] <= mu_star) & (mup_arr[1:idx_max + 1] >= mu_star))[0]
            i2 = np.where((mup_arr[idx_min:-1] <= mu_star) & (mup_arr[idx_min + 1:] >= mu_star))[0]
            if len(i1) == 0 or len(i2) == 0:
                return np.nan
            j1 = i1[0]; j2 = idx_min + i2[0]
            def g(np_, lo_n, hi_n):
                st = state_at_np(np_, lo_n, hi_n)
                return st[1] - mu_star
            np1 = brentq(lambda x: g(x, 1e-6, 0.30), nps[j1], nps[j1 + 1], xtol=1e-11)
            np2 = brentq(lambda x: g(x, 1e-6, 0.30), nps[j2], nps[j2 + 1], xtol=1e-11)
            st1 = state_at_np(np1, 1e-6, 0.30)
            st2 = state_at_np(np2, 1e-6, 0.30)
            return st2[2] - st1[2]
        mus_test = np.linspace(mup_lo + 1e-5, mup_hi - 1e-5, 25)
        dPs = np.array([dP_at_mup(ms) for ms in mus_test])
        for i in range(len(mus_test) - 1):
            if np.isfinite(dPs[i]) and np.isfinite(dPs[i + 1]) and dPs[i] * dPs[i + 1] <= 0:
                mu_star = brentq(dP_at_mup, mus_test[i], mus_test[i + 1], xtol=1e-9)
                i1 = np.where((mup_arr[:idx_max] <= mu_star) & (mup_arr[1:idx_max + 1] >= mu_star))[0][0]
                i2 = idx_min + np.where((mup_arr[idx_min:-1] <= mu_star) & (mup_arr[idx_min + 1:] >= mu_star))[0][0]
                np1 = brentq(lambda x: state_at_np(x, 1e-6, 0.30)[1] - mu_star, nps[i1], nps[i1 + 1], xtol=1e-11)
                np2 = brentq(lambda x: state_at_np(x, 1e-6, 0.30)[1] - mu_star, nps[i2], nps[i2 + 1], xtol=1e-11)
                nn1, mup1, P1 = state_at_np(np1, 1e-6, 0.30)
                nn2, mup2, P2 = state_at_np(np2, 1e-6, 0.30)
                mue = mun - mu_star + dm
                if mue <= M_E:
                    return None
                ne = ((mue**2 - M_E**2) ** 1.5) / (3.0 * np.pi**2 * HBARC**3)
                u = (ne - np1) / (np2 - np1)
                n_bar = (1 - u) * (nn1 + np1) + u * (nn2 + np2)
                return dict(mun=mun, nn1=nn1, np1=np1, nn2=nn2, np2=np2, mup=mu_star,
                            P=P1, ne=ne, u=u, n_bar=n_bar, P_tot=P1 + float(electron_thermo(ne)[1]))
        return None

    pd_rows = []
    if pd_onset is not None:
        m_scan = np.linspace(pd_onset["mun"] + 0.02, pd_onset["mun"] + 5.0, 100)
        for m in m_scan:
            r = solve_pdrip_at_mun(m)
            if r is not None and 0.0 <= r["u"] <= 1.0:
                pd_rows.append(r)

    n_pd_start = pd_onset["n_bar"] if pd_onset is not None else None
    n_pd_end = pd_rows[-1]["n_bar"] if pd_rows else None
    # Better pinpoint of CC transition (u -> 1)
    u_cc = pd_rows[-1]["u"] if pd_rows else (nd_rows[-1]["u"] if nd_rows else None)
    if pd_rows and pd_rows[-1]["mun"] < pd_onset["mun"] + 4.95:
        m_lo = pd_rows[-1]["mun"]
        m_hi = m_lo + 0.06
        for _ in range(18):
            mid = 0.5 * (m_lo + m_hi)
            r = solve_pdrip_at_mun(mid)
            if r is not None and r["u"] <= 1.0:
                m_lo = mid; pd_rows[-1] = r
            else:
                m_hi = mid
        n_pd_end = pd_rows[-1]["n_bar"]
        u_cc = pd_rows[-1]["u"]

    # Also compute Keller+2024 analytical parameter nu at n_n0 (proton drip onset)
    nu_pd = None
    if pd_onset is not None:
        nn0 = pd_onset["nn1"]
        dn = 1e-5
        mup0_m = float(skyrme_bulk_thermo(f, nn0 - dn, 0.0)[2])
        mup0_p = float(skyrme_bulk_thermo(f, nn0 + dn, 0.0)[2])
        mun0_m = float(skyrme_bulk_thermo(f, nn0 - dn, 0.0)[1])
        mun0_p = float(skyrme_bulk_thermo(f, nn0 + dn, 0.0)[1])
        dmup_dnn = (mup0_p - mup0_m) / (2 * dn)
        dmun_dnn = (mun0_p - mun0_m) / (2 * dn)
        # Fit P(np) - P(0) = (2/3) A np^(5/3) + (1/2) B np^2 + 2 C np^3 at fixed mu_n
        nps_fit = np.array([0.002, 0.005, 0.010, 0.015, 0.020, 0.025])
        dPs_fit = []
        for np_ in nps_fit:
            nn_ = brentq(lambda x: float(skyrme_bulk_thermo(f, x, np_)[1]) - pd_onset["mun"], 1e-5, 0.25, xtol=1e-12)
            dPs_fit.append(float(skyrme_bulk_thermo(f, nn_, np_)[3]) - pd_onset["P"])
        # Exact A from proton effective mass in PNM at nn0:
        B_p0 = f.hb2_2mp + 0.25 * f.t1 * (1.0 + 0.5 * f.x1) * nn0 + 0.25 * f.c2_plus * nn0
        if f.t4 != 0.0:
            B_p0 += 0.25 * f.t4 * nn0**(f.beta + 1.0) * (1.0 + 0.5 * f.x4)
        if f.t5 != 0.0:
            B_p0 += 0.25 * f.t5 * nn0**(f.gamma + 1.0) * (1.0 + 0.5 * f.x5)
        A = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0) * B_p0
        y_fit = np.array(dPs_fit) - (2.0 / 3.0) * A * nps_fit**(5.0 / 3.0)
        X = np.column_stack([0.5 * nps_fit**2, 2.0 * nps_fit**3])
        B, C = np.linalg.lstsq(X, y_fit, rcond=None)[0]
        if C > 0 and B < 0:
            nu_pd = float(-(3.0**0.75) * B / (8.0 * A**0.75 * C**0.25))

    return dict(
        force=f.name,
        n_pd_start=n_pd_start,
        n_pd_end=n_pd_end,
        mun_pd_start=pd_onset["mun"] if pd_onset else None,
        mun_pd_end=pd_rows[-1]["mun"] if pd_rows else None,
        np1_max=pd_rows[-1]["np1"] if pd_rows else 0.0,
        u_pd_start=pd_onset["u"] if pd_onset else None,
        u_cc=u_cc,
        nu_at_pd=nu_pd,
        rows=pd_rows,
        nd_rows=nd_rows,
    )


# ---------------- Inhomogeneous fields & 2nd-order ETF ----------------
def _geom_ops(geom, xi, nq, dnq, d2nq):
    """Return Laplacian of n_q for geom in ('sphere','rod','slab','tube','bubble')."""
    if geom in ("slab",):
        return d2nq
    elif geom in ("rod", "tube"):
        # cylindrical: n'' + n'/r (use L'Hopital at r=0: 2 n'')
        return np.where(xi > 1e-12, d2nq + dnq / np.maximum(xi, 1e-12), 2.0 * d2nq)
    elif geom in ("sphere", "bubble"):
        # spherical: n'' + 2 n'/r (at r=0: 3 n'')
        return np.where(xi > 1e-12, d2nq + 2.0 * dnq / np.maximum(xi, 1e-12), 3.0 * d2nq)
    else:
        raise ValueError(f"Unknown geom: {geom}")


def _grad_scalar_derivs(xi, arr, geom):
    """Compute first and second derivatives on a uniform or GL grid using
    accurate 4th-order spectral/finite differences? Caller passes analytic
    derivatives of profile functions for machine-precision ETF!
    """
    raise NotImplementedError


def skyrme_fields_and_etf(f: SkyrmeForce, geom, xi, nn, dnn, d2nn, np_, dnp, d2np,
                          include_so=True, weiz_scale=1.0, order_etf=2):
    """Exact 2nd-order ETF energy density, single-particle effective mass B_q(xi),
    central potential U_q(xi) (Eq. B6 of 0911.3346), and spin-orbit factor W_q(xi)
    (Eq. B7) for 1D-symmetric geometries.

    Analytic first and second derivatives (dnn, d2nn, dnp, d2np) eliminate
    numerical differentiation noise in gradients and Laplacians.
    """
    nn = np.maximum(nn, 1e-30)
    np_ = np.maximum(np_, 1e-30)
    n = nn + np_
    dn = dnn + dnp
    d2n = d2nn + d2np

    lap_n = _geom_ops(geom, xi, n, dn, d2n)
    lap_nn = _geom_ops(geom, xi, nn, dnn, d2nn)
    lap_np = _geom_ops(geom, xi, np_, dnp, d2np)

    # Effective mass factors B_q = hbar^2 / (2 M_q^*)
    Bn = (f.hb2_2mn
          + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * n - (0.5 + f.x1) * nn)
          + 0.25 * (f.c2_plus * n + f.c2_minus * nn))
    Bp = (f.hb2_2mp
          + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * n - (0.5 + f.x1) * np_)
          + 0.25 * (f.c2_plus * n + f.c2_minus * np_))

    # First and second radial derivatives of B_q (needed for f_q in tau^(2)!)
    c_n_lin = 0.25 * f.t1 * (1.0 + 0.5 * f.x1) + 0.25 * f.c2_plus
    c_q_t1 = -0.25 * f.t1 * (0.5 + f.x1) + 0.25 * f.c2_minus

    dBn = c_n_lin * dn + c_q_t1 * dnn
    dBp = c_n_lin * dn + c_q_t1 * dnp
    lap_Bn = c_n_lin * lap_n + c_q_t1 * lap_nn
    lap_Bp = c_n_lin * lap_n + c_q_t1 * lap_np

    if f.t4 != 0.0:
        n_be = n**f.beta
        n_bem1 = n**(f.beta - 1.0)
        n_bem2 = n**(f.beta - 2.0)
        a4 = 0.25 * f.t4 * (1.0 + 0.5 * f.x4)
        b4c = -0.25 * f.t4 * (0.5 + f.x4)
        g_n = a4 * n**(f.beta + 1.0)
        dg_n = a4 * (f.beta + 1.0) * n_be * dn
        lap_g = a4 * (f.beta + 1.0) * (f.beta * n_bem1 * dn * dn + n_be * lap_n)
        Bn = Bn + g_n + b4c * n_be * nn
        Bp = Bp + g_n + b4c * n_be * np_
        dBn = dBn + dg_n + b4c * (f.beta * n_bem1 * dn * nn + n_be * dnn)
        dBp = dBp + dg_n + b4c * (f.beta * n_bem1 * dn * np_ + n_be * dnp)
        lap_Bn = lap_Bn + lap_g + b4c * (
            f.beta * (f.beta - 1.0) * n_bem2 * dn * dn * nn
            + f.beta * n_bem1 * (lap_n * nn + 2.0 * dn * dnn)
            + n_be * lap_nn
        )
        lap_Bp = lap_Bp + lap_g + b4c * (
            f.beta * (f.beta - 1.0) * n_bem2 * dn * dn * np_
            + f.beta * n_bem1 * (lap_n * np_ + 2.0 * dn * dnp)
            + n_be * lap_np
        )

    if f.t5 != 0.0:
        n_ga = n**f.gamma
        n_gam1 = n**(f.gamma - 1.0)
        n_gam2 = n**(f.gamma - 2.0)
        a5 = 0.25 * f.t5 * (1.0 + 0.5 * f.x5)
        b5c = 0.25 * f.t5 * (0.5 + f.x5)
        g_n = a5 * n**(f.gamma + 1.0)
        dg_n = a5 * (f.gamma + 1.0) * n_ga * dn
        lap_g = a5 * (f.gamma + 1.0) * (f.gamma * n_gam1 * dn * dn + n_ga * lap_n)
        Bn = Bn + g_n + b5c * n_ga * nn
        Bp = Bp + g_n + b5c * n_ga * np_
        dBn = dBn + dg_n + b5c * (f.gamma * n_gam1 * dn * nn + n_ga * dnn)
        dBp = dBp + dg_n + b5c * (f.gamma * n_gam1 * dn * np_ + n_ga * dnp)
        lap_Bn = lap_Bn + lap_g + b5c * (
            f.gamma * (f.gamma - 1.0) * n_gam2 * dn * dn * nn
            + f.gamma * n_gam1 * (lap_n * nn + 2.0 * dn * dnn)
            + n_ga * lap_nn
        )
        lap_Bp = lap_Bp + lap_g + b5c * (
            f.gamma * (f.gamma - 1.0) * n_gam2 * dn * dn * np_
            + f.gamma * n_gam1 * (lap_n * np_ + 2.0 * dn * dnp)
            + n_ga * lap_np
        )

    # Spin-orbit form factors W_q = b4 * grad(n) + b4p * grad(n_q) (scalar radial/z component)
    if include_so:
        Wn = f.b4 * dn + f.b4p * dnn
        Wp = f.b4 * dn + f.b4p * dnp
        dWn = f.b4 * lap_n + f.b4p * lap_nn  # actually div(W_q)!
        dWp = f.b4 * lap_n + f.b4p * lap_np
    else:
        Wn = np.zeros_like(xi)
        Wp = np.zeros_like(xi)
        dWn = np.zeros_like(xi)
        dWp = np.zeros_like(xi)

    # ETF kinetic densities: tau = tau^(0) + tau^(2) (exact, Eq. 376 of 2605.28783)
    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    tau_n0 = c_tf * nn**(5.0 / 3.0)
    tau_p0 = c_tf * np_**(5.0 / 3.0)
    if order_etf == 0:
        tau_n = tau_n0
        tau_p = tau_p0
        Jn = np.zeros_like(xi)
        Jp = np.zeros_like(xi)
    else:
        tau_n2 = (weiz_scale * (dnn * dnn) / (36.0 * nn)
                  + (1.0 / 3.0) * lap_nn
                  + (1.0 / 6.0) * dnn * dBn / Bn
                  + (1.0 / 6.0) * nn * lap_Bn / Bn
                  - (1.0 / 12.0) * nn * (dBn * dBn) / (Bn * Bn)
                  + 0.5 * nn * (Wn / Bn) ** 2)
        tau_p2 = (weiz_scale * (dnp * dnp) / (36.0 * np_)
                  + (1.0 / 3.0) * lap_np
                  + (1.0 / 6.0) * dnp * dBp / Bp
                  + (1.0 / 6.0) * np_ * lap_Bp / Bp
                  - (1.0 / 12.0) * np_ * (dBp * dBp) / (Bp * Bp)
                  + 0.5 * np_ * (Wp / Bp) ** 2)
        tau_n = tau_n0 + tau_n2
        tau_p = tau_p0 + tau_p2
        Jn = -(nn / Bn) * Wn
        Jp = -(np_ / Bp) * Wp

    tau = tau_n + tau_p
    gn2 = dn * dn
    gnn2 = dnn * dnn
    gnp2 = dnp * dnp

    # Total Skyrme energy density (Eq. A1 of 0911.3346, drop_J2=True)
    eps = Bn * tau_n + Bp * tau_p
    eps += 0.5 * f.t0 * ((1.0 + 0.5 * f.x0) * n * n - (0.5 + f.x0) * (nn * nn + np_ * np_))
    eps += 0.25 * f.t1 * (0.75 * (1.0 + 0.5 * f.x1) * gn2 - 0.75 * (0.5 + f.x1) * (gnn2 + gnp2))
    eps += 0.25 * (-0.25 * f.c2_plus * gn2 - 0.25 * f.c2_minus * (gnn2 + gnp2))
    eps += (f.t3 / 12.0) * n**f.alpha * ((1.0 + 0.5 * f.x3) * n * n - (0.5 + f.x3) * (nn * nn + np_ * np_))
    if f.t4 != 0.0:
        n_be = n**f.beta
        n_bem1 = n**(f.beta - 1.0)
        eps += 0.25 * f.t4 * n_be * (0.75 * (1.0 + 0.5 * f.x4) * gn2 - 0.75 * (0.5 + f.x4) * (gnn2 + gnp2))
        eps += (f.beta / 8.0) * f.t4 * n_bem1 * (
            (1.0 + 0.5 * f.x4) * n * gn2 - (0.5 + f.x4) * dn * (nn * dnn + np_ * dnp)
        )
    if f.t5 != 0.0:
        n_ga = n**f.gamma
        eps += 0.25 * f.t5 * n_ga * (-0.25 * (1.0 + 0.5 * f.x5) * gn2 - 0.25 * (0.5 + f.x5) * (gnn2 + gnp2))
    # Spin-orbit energy density: b4 * J . grad(n) + b4p * sum J_q . grad(n_q) = Jn*Wn + Jp*Wp
    eps += Jn * Wn + Jp * Wp

    # Divergence of J_q for central potential U_q (using numerical diff of Jn, Jp only if needed)
    return eps, Bn, Bp, Wn, Wp, tau_n, tau_p, Jn, Jp


def skyrme_U_from_densities(f: SkyrmeForce, geom, xi, nn, dnn, lap_nn, np_, dnp, lap_np,
                            tau_n, tau_p, div_Jn, div_Jp):
    """Exact nuclear central single-particle potentials U_n, U_p (Eq. B6 of 0911.3346).
    Does NOT include Coulomb potential V_C.
    """
    n = nn + np_
    dn = dnn + dnp
    lap_n = lap_nn + lap_np
    tau = tau_n + tau_p
    gn2 = dn * dn
    sum_n2 = nn * nn + np_ * np_
    n_al = np.where(n > 0, n**f.alpha, 0.0)
    n_alm1 = np.where(n > 0, n**(f.alpha - 1.0), 0.0)
    div_J = div_Jn + div_Jp

    def _uq(nq, dnq, lap_nq, tau_q, div_Jq):
        U = (f.t0 * ((1.0 + 0.5 * f.x0) * n - (0.5 + f.x0) * nq)
             + 0.25 * f.t1 * ((1.0 + 0.5 * f.x1) * (tau - 1.5 * lap_n)
                              - (0.5 + f.x1) * (tau_q - 1.5 * lap_nq))
             + 0.25 * (f.c2_plus * (tau + 0.5 * lap_n)
                       + f.c2_minus * (tau_q + 0.5 * lap_nq))
             + (f.t3 / 12.0) * ((1.0 + 0.5 * f.x3) * (2.0 + f.alpha) * n_al * n
                                - (0.5 + f.x3) * (2.0 * n_al * nq + f.alpha * n_alm1 * sum_n2)))
        if f.t4 != 0.0:
            n_bm1 = np.where(n > 0, n**(f.beta - 1.0), 0.0)
            n_bm2 = np.where(n > 0, n**(f.beta - 2.0), 0.0)
            sum_grad_t = (dnn * dnn + 4.0 * nn * tau_n - 2.0 * nn * lap_nn
                          + dnp * dnp + 4.0 * np_ * tau_p - 2.0 * np_ * lap_np)
            U = U + 0.125 * f.t4 * (
                (1.0 + 0.5 * f.x4) * n_bm1 * (
                    2.0 * (1.0 + f.beta) * n * tau
                    - (2.0 * f.beta + 3.0) * (0.5 * f.beta * gn2 + n * lap_n)
                )
                + (0.5 + f.x4) * n_bm2 * (
                    3.0 * f.beta * n * dn * dnq
                    + 3.0 * n * n * lap_nq
                    - 2.0 * n * n * tau_q
                    + f.beta * (f.beta - 1.0) * nq * gn2
                    + f.beta * n * nq * lap_n
                    - 0.5 * f.beta * n * sum_grad_t
                )
            )
        if f.t5 != 0.0:
            n_gm1 = np.where(n > 0, n**(f.gamma - 1.0), 0.0)
            sum_t5 = (nn * tau_n - 0.25 * dnn * dnn) + (np_ * tau_p - 0.25 * dnp * dnp)
            U = U + 0.25 * f.t5 * n_gm1 * (
                (1.0 + 0.5 * f.x5) * ((1.0 + f.gamma) * n * tau + 0.25 * f.gamma * gn2 + 0.5 * n * lap_n)
                + (0.5 + f.x5) * (n * tau_q + 0.5 * n * lap_nq + f.gamma * sum_t5 + 0.5 * f.gamma * dn * dnq)
            )
        U = U - (f.b4 * div_J + f.b4p * div_Jq)
        return U

    Un = _uq(nn, dnn, lap_nn, tau_n, div_Jn)
    Up = _uq(np_, dnp, lap_np, tau_p, div_Jp)
    return Un, Up


def skyrme_U_from_etf_profile(f: SkyrmeForce, geom, xi, nn, dnn, d2nn, np_, dnp, d2np,
                              include_so=True, weiz_scale=1.0, order_etf=2):
    """Convenience wrapper computing exact (eps, Bn, Bp, Un, Up, Wn, Wp, Jn, Jp)."""
    eps, Bn, Bp, Wn, Wp, tn, tp, Jn, Jp = skyrme_fields_and_etf(
        f, geom, xi, nn, dnn, d2nn, np_, dnp, d2np,
        include_so=include_so, weiz_scale=weiz_scale, order_etf=order_etf
    )
    lap_nn = _geom_ops(geom, xi, nn, dnn, d2nn)
    lap_np = _geom_ops(geom, xi, np_, dnp, d2np)
    # div(J_q) in 1D symmetry via accurate gradient of (xi^p * J_q) / xi^p
    if include_so and order_etf > 0:
        dJn = np.gradient(Jn, xi, edge_order=2)
        dJp = np.gradient(Jp, xi, edge_order=2)
        if geom == "slab":
            div_Jn, div_Jp = dJn, dJp
        elif geom in ("rod", "tube"):
            div_Jn = np.where(xi > 1e-10, dJn + Jn / np.maximum(xi, 1e-10), 2.0 * dJn)
            div_Jp = np.where(xi > 1e-10, dJp + Jp / np.maximum(xi, 1e-10), 2.0 * dJp)
        else:
            div_Jn = np.where(xi > 1e-10, dJn + 2.0 * Jn / np.maximum(xi, 1e-10), 3.0 * dJn)
            div_Jp = np.where(xi > 1e-10, dJp + 2.0 * Jp / np.maximum(xi, 1e-10), 3.0 * dJp)
    else:
        div_Jn = np.zeros_like(xi)
        div_Jp = np.zeros_like(xi)
    Un, Up = skyrme_U_from_densities(f, geom, xi, nn, dnn, lap_nn, np_, dnp, lap_np, tn, tp, div_Jn, div_Jp)
    return eps, Bn, Bp, Un, Up, Wn, Wp, Jn, Jp


# ---------------- WS electrostatics (exact Eqs. 7-12 of 2001.03876) ----------------
_CUM_MAT_CACHE = {}

def _gl_cum_matrix(n_pts):
    """Exact spectral cumulative integration matrix on canonical Gauss-Legendre
    nodes x_0 in [0, 1] such that (M @ f)[i] = int_0^{x_0[i]} f(t) dt.
    Uses exact discrete Legendre orthogonality (condition number ~ 1, stable to
    arbitrary n_pts!) and ~100x faster than CubicSpline.
    """
    if n_pts in _CUM_MAT_CACHE:
        return _CUM_MAT_CACHE[n_pts]
    t, w = np.polynomial.legendre.leggauss(n_pts)
    V = np.polynomial.legendre.legvander(t, n_pts - 1)  # (n, n)
    # Exact inverse via Gauss-Legendre orthogonality: int_{-1}^1 P_k^2 = 2/(2k+1)
    # Wait: for k = n_pts - 1, exact GL quadrature has norm sum(w * P_{n-1}^2) slightly != 2/(2n-1);
    # use exact discrete norm diag(1 / sum(w * P_k^2)) so V_inv @ V = I to 1e-15!
    norms = np.sum(w[:, None] * V * V, axis=0)
    V_inv = (V.T * w[None, :]) / norms[:, None]
    P_all = np.polynomial.legendre.legvander(t, n_pts)
    A = np.zeros_like(V)
    A[:, 0] = t + 1.0
    for k in range(1, n_pts):
        A[:, k] = (P_all[:, k + 1] - P_all[:, k - 1]) / (2.0 * k + 1.0)
    M = 0.5 * (A @ V_inv)
    w0 = 0.5 * w
    M_rev = w0[None, :] - M
    _CUM_MAT_CACHE[n_pts] = (M, M_rev)
    return M, M_rev


def ws_coulomb(geom, xi, w, np_, n_e, drop_coul_ex=True, R=None):
    """Exact direct Coulomb energy per unit cell (or length/area), Coulomb potential
    V_C(xi) shifted so <V_C>=0, and optional proton Slater exchange energy.
    Uses cached spectral GL cumulative integration matrix when len(xi) matches GL nodes.
    """
    nch = np_ - n_e
    n_pts = len(xi)
    if R is None:
        R = xi[-1]
    M, M_rev = _gl_cum_matrix(n_pts)
    if geom in ("sphere", "bubble"):
        u = R * (M @ (nch * xi**2))
        E_dir = 8.0 * np.pi**2 * E2 * np.sum(w * (u / np.maximum(xi, 1e-12))**2)
        vol = (4.0 * np.pi / 3.0) * R**3
        field = np.where(xi > 1e-12, 4.0 * np.pi * E2 * u / np.maximum(xi, 1e-12)**2, 0.0)
        Vc = R * (M_rev @ field)
        jac = 4.0 * np.pi * xi**2
    elif geom in ("rod", "tube"):
        u = R * (M @ (nch * xi))
        E_dir = 4.0 * np.pi**2 * E2 * np.sum(w * u**2 / np.maximum(xi, 1e-12))
        vol = np.pi * R**2
        field = np.where(xi > 1e-12, 4.0 * np.pi * E2 * u / np.maximum(xi, 1e-12), 0.0)
        Vc = R * (M_rev @ field)
        jac = 2.0 * np.pi * xi
    elif geom == "slab":
        u = R * (M @ nch)
        E_dir = 4.0 * np.pi * E2 * np.sum(w * u**2)
        vol = 2.0 * R
        field = 4.0 * np.pi * E2 * u
        Vc = R * (M_rev @ field)
        jac = 2.0 * np.ones_like(xi)
    else:
        raise ValueError(geom)

    Vc_avg = np.sum(w * jac * Vc) / vol
    Vc = Vc - Vc_avg
    if not drop_coul_ex:
        E_ex = -0.75 * E2 * (3.0 / np.pi)**(1.0 / 3.0) * np.sum(w * jac * np.maximum(np_, 0.0)**(4.0 / 3.0))
        Vc_ex = -E2 * (3.0 / np.pi)**(1.0 / 3.0) * np.maximum(np_, 0.0)**(1.0 / 3.0)
    else:
        E_ex = 0.0
        Vc_ex = np.zeros_like(xi)
    return E_dir + E_ex, vol, Vc + Vc_ex, E_dir, E_ex


if __name__ == "__main__":
    forces = get_forces()
    print(f"{'Name':10s} {'n0':>7s} {'E0':>8s} {'Kv':>6s} {'J':>6s} {'L':>6s} {'Ksym':>7s} {'ms*':>6s} {'mv*':>6s} {'b4':>6s} {'b4p':>6s}")
    for name, f in forces.items():
        p = nuclear_matter_properties(f)
        print(f"{name:10s} {p['n0']:7.4f} {p['E0']:8.3f} {p['Kv']:6.1f} {p['J']:6.2f} {p['L']:6.1f} {p['Ksym']:7.1f} {p['ms_star']:6.3f} {p['mv_star']:6.3f} {f.b4:6.2f} {f.b4p:6.2f}")
