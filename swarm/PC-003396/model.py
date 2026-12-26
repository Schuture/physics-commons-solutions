"""Classically conformal gauged-U(1)_X general 2HDM (CC-g2HDM+S_X) and
minimal pure CC-g2HDM effective potentials (PC-003396).

Strictly scale-invariant (zero tree-level mass parameters):
  V_tree(Phi_1, Phi_2, S) =
      (l1/2) |Phi_1|^4 + (l2/2) |Phi_2|^4 + l3 |Phi_1|^2 |Phi_2|^2
    + l4 |Phi_1^dag Phi_2|^2 + [ (l5/2) (Phi_1^dag Phi_2)^2
                                + l6 |Phi_1|^2 (Phi_1^dag Phi_2)
                                + l7 |Phi_2|^2 (Phi_1^dag Phi_2) + h.c. ]
    + lS |S|^4 + lS1 |S|^2 |Phi_1|^2 + lS2 |S|^2 |Phi_2|^2
    - [ lS12 |S|^2 (Phi_1^dag Phi_2) + h.c. ].

Top-philic Yukawa structure in the Higgs basis:
  Y_1^u = diag(0, 0, y_t),   Y_2^u = diag(0, 0, rho_tt) (complex),
  all other rho^f = 0 (RG-stable for Barr-Zee eEDM since beta_{rho_ee} ~ rho_tt^*).

Two-step radiative symmetry breaking:
  Step 1: U(1)_X Coleman-Weinberg breaking (0,0,0,0) -> (0,0,0,v_S) at T_{n,1} >> T_{c,2}.
  Step 2: Dynamically induced EWPT (0,0,0,v_S) -> (v,0,0,v_S) with
          m11^2 = lS1 v_S^2 / 2, m22^2 = lS2 v_S^2 / 2, m12^2 = lS12 v_S^2 / 2.

Supports both Parwani ('parwani') and Arnold-Espinosa ('ae') daisy resummation.
"""

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, minimize_scalar, root_scalar

# ==============================================================================
# Machine-accurate thermal integrals J_B(a), J_F(a)
# ==============================================================================
def _J_exact(a, fermion=False):
    sgn = 1.0 if fermion else -1.0
    if a > 120.0:
        return 0.0
    if a > 0.0:
        def integrand_pos(x):
            e = np.sqrt(x * x + a)
            if e > 500.0:
                return 0.0
            if e > 1e-6:
                return x * x * np.log1p(sgn * np.exp(-e))
            return x * x * np.log(max(1.0 + sgn * np.exp(-e), 1e-300))

        res, _ = quad(integrand_pos, 0.0, 40.0 + np.sqrt(a), epsabs=1e-13, epsrel=1e-12, limit=300)
        return -sgn * res
    if a == 0.0:
        return -np.pi ** 4 / 45.0 if not fermion else -7.0 * np.pi ** 4 / 360.0
    xc = np.sqrt(-a)

    def int_lt(x):
        y = np.sqrt(max(0.0, -a - x * x))
        val = 2.0 * np.sin(0.5 * y) if not fermion else 2.0 * np.cos(0.5 * y)
        return x * x * np.log(max(abs(val), 1e-300))

    def int_gt(x):
        e = np.sqrt(max(0.0, x * x + a))
        if e > 500.0:
            return 0.0
        return x * x * (np.log(max(1.0 - np.exp(-e), 1e-300)) if not fermion else np.log1p(np.exp(-e)))

    pts_lt = (
        [np.sqrt(xc * xc - (2 * np.pi * k) ** 2) for k in range(1, int(xc / (2 * np.pi)) + 1) if 2 * np.pi * k < xc]
        if not fermion
        else None
    )
    res1, _ = quad(int_lt, 0.0, xc, points=pts_lt if pts_lt else None, epsabs=1e-9, epsrel=1e-8, limit=200)
    res2, _ = quad(int_gt, xc, xc + 35.0, epsabs=1e-10, epsrel=1e-9, limit=200)
    return -sgn * (res1 + res2)


_a_pos = np.unique(
    np.concatenate([
        np.array([0.0, 1e-4, 5e-4, 1e-3, 3e-3, 1e-2]),
        np.linspace(0.02, 0.5, 50),
        np.linspace(0.55, 5.0, 50),
        np.linspace(5.2, 25.0, 50),
        np.linspace(26.0, 100.0, 40),
    ])
)
_a_neg = np.linspace(-4.0, 0.0, 50)
_JB_pos = CubicSpline(_a_pos, [_J_exact(a, False) for a in _a_pos])
_JF_pos = CubicSpline(_a_pos, [_J_exact(a, True) for a in _a_pos])
_JB_neg = CubicSpline(_a_neg, [_J_exact(a, False) for a in _a_neg])
_JF_neg = CubicSpline(_a_neg, [_J_exact(a, True) for a in _a_neg])
_JB_ZERO = -np.pi ** 4 / 45.0
_cB = 1.5 - 2.0 * 0.5772156649015329 + 2.0 * np.log(4.0 * np.pi)


def JB(a):
    if a >= 0.0:
        if a > 100.0:
            return 0.0
        if a < 1e-3:
            return (
                _JB_ZERO
                + (np.pi ** 2 / 12.0) * a
                - (np.pi / 6.0) * (a ** 1.5)
                - (a * a / 32.0) * (np.log(max(a, 1e-300)) - _cB)
            )
        return float(_JB_pos(a))
    if a >= -4.0:
        return float(_JB_neg(a))
    return _J_exact(float(a), False)


def JF(a):
    if a >= 0.0:
        return 0.0 if a > 100.0 else float(_JF_pos(a))
    if a >= -4.0:
        return float(_JF_neg(a))
    return _J_exact(float(a), True)


def _cw(m2, c_i, mu2):
    if m2 <= 0.0:
        return 0.0
    return m2 * m2 * (np.log(m2 / mu2) - c_i)


# ==============================================================================
# Step 1: Classically conformal gauged U(1)_X dark-singlet sector
# ==============================================================================
class Step1_U1X:
    def __init__(self, vS=2000.0, gX=1.1, mu_scale=1.0):
        self.vS = float(vS)
        self.gX = float(gX)
        self.mZp = gX * vS
        # Gildener-Weinberg scale where lS(mu) = 0
        self.LamGW = self.mZp * np.exp(-1.0 / 6.0)
        self.mu = float(mu_scale) * self.LamGW
        # Exact 1-loop tadpole condition fixes lS(mu):
        # V = (lS/4) s^4 + (3 gX^4 s^4 / (64 pi^2)) [ln(gX^2 s^2 / mu^2) - 5/6]
        # dV/ds|_{vS} = 0 => lS = -(3 gX^4 / (16 pi^2)) [ln(mZp^2 / mu^2) - 1/3]
        self.lS = -(3.0 * gX ** 4 / (16.0 * np.pi ** 2)) * (np.log(self.mZp ** 2 / self.mu ** 2) - 1.0 / 3.0)
        self.m_hs = np.sqrt(3.0 * gX ** 4 / (8.0 * np.pi ** 2)) * vS
        self.cS = gX ** 2 / 4.0 + self.lS / 3.0
        self.PiZp = (gX ** 2) / 3.0
        # Background g_* = SM+2HDM symmetric (110.75); dynamic adds S (2) + Z'_T (2) = 114.75
        self.g_bg = 110.75
        self.mu_scale = float(mu_scale)

    def V_eff(self, s, T=0.0, scheme="parwani"):
        Vt = 0.25 * self.lS * s ** 4
        mu2 = self.mu ** 2
        mZpT2 = (self.gX * s) ** 2
        ms2_0 = 3.0 * self.lS * s ** 2
        mG2_0 = self.lS * s ** 2
        if T <= 0.0:
            Vcw = (3.0 * _cw(mZpT2, 5.0 / 6.0, mu2) + _cw(ms2_0, 1.5, mu2) + _cw(mG2_0, 1.5, mu2)) / (64.0 * np.pi ** 2)
            return Vt + Vcw
        T2 = T * T
        mZpL2 = mZpT2 + self.PiZp * T2
        if scheme == "parwani":
            ms2 = ms2_0 + self.cS * T2
            mG2 = mG2_0 + self.cS * T2
            Vcw = (
                2.0 * _cw(mZpT2, 0.5, mu2)
                + _cw(mZpL2, 1.5, mu2)
                + _cw(ms2, 1.5, mu2)
                + _cw(mG2, 1.5, mu2)
            ) / (64.0 * np.pi ** 2)
            VT = (
                2.0 * JB(mZpT2 / T2)
                + (JB(mZpL2 / T2) - _JB_ZERO)
                + JB(ms2 / T2)
                + JB(mG2 / T2)
            ) * (T2 * T2) / (2.0 * np.pi ** 2)
            return Vt + Vcw + VT
        # Arnold-Espinosa scheme
        Vcw = (3.0 * _cw(mZpT2, 5.0 / 6.0, mu2) + _cw(ms2_0, 1.5, mu2) + _cw(mG2_0, 1.5, mu2)) / (64.0 * np.pi ** 2)
        VT = (3.0 * JB(mZpT2 / T2) + JB(ms2_0 / T2) + JB(mG2_0 / T2)) * (T2 * T2) / (2.0 * np.pi ** 2)
        ms2_th = max(ms2_0 + self.cS * T2, 0.0)
        mG2_th = max(mG2_0 + self.cS * T2, 0.0)
        Vdaisy = -(T / (12.0 * np.pi)) * (
            (mZpL2 ** 1.5 - mZpT2 ** 1.5)
            + (ms2_th ** 1.5 - max(ms2_0, 0.0) ** 1.5)
            + (mG2_th ** 1.5 - max(mG2_0, 0.0) ** 1.5)
        )
        return Vt + Vcw + VT + Vdaisy

    def free_energy(self, s, T, scheme="parwani"):
        return self.V_eff(s, T, scheme=scheme) - (np.pi ** 2 / 90.0) * self.g_bg * T ** 4

    def find_min(self, T, scheme="parwani"):
        Vf = self.V_eff(0.0, T, scheme=scheme)
        ss = np.linspace(0.1 * self.vS, 1.25 * self.vS, 35)
        vs = [self.V_eff(s, T, scheme=scheme) - Vf for s in ss]
        i0 = int(np.argmin(vs))
        if vs[i0] >= 0.0:
            return float(ss[i0]), float(vs[i0])
        lo = ss[max(0, i0 - 1)]
        hi = ss[min(len(ss) - 1, i0 + 1)]
        res = minimize_scalar(
            lambda s: self.V_eff(s, T, scheme=scheme) - Vf,
            bounds=(lo, hi),
            method="bounded",
            options={"xatol": 1e-2},
        )
        return float(res.x), float(res.fun)

    def thermo_props(self, s, T, hT=0.2, scheme="parwani"):
        f0 = self.free_energy(s, T, scheme=scheme)
        fp = self.free_energy(s, T + hT, scheme=scheme)
        fm = self.free_energy(s, T - hT, scheme=scheme)
        s_ent = -(fp - fm) / (2.0 * hT)
        cv = -T * (fp - 2.0 * f0 + fm) / (hT * hT)
        return {"p": -f0, "e": f0 + T * s_ent, "s": s_ent, "w": T * s_ent, "cs2": s_ent / cv if cv > 0 else 1.0 / 3.0}


# ==============================================================================
# Minimal Pure CC-g2HDM (no singlet; exact analytic 4x4 Hessian)
# ==============================================================================
class CCg2HDM:
    def __init__(
        self,
        l1,
        l2,
        l3,
        l4,
        l5,
        l6,
        l7,
        rho_tt,
        mu,
        v=246.22,
        mt=172.69,
        mW=80.377,
        mZ=91.1876,
        mh=125.18,
        scheme="parwani",
    ):
        self.l1, self.l2, self.l3, self.l4 = float(l1), float(l2), float(l3), float(l4)
        self.l5, self.l6, self.l7 = complex(l5), complex(l6), complex(l7)
        self.rho = complex(rho_tt)
        self.mu = float(mu)
        self.v = v
        self.mt = mt
        self.mW = mW
        self.mZ = mZ
        self.mh = mh
        self.scheme = scheme
        self.g = 2.0 * mW / v
        self.gp = 2.0 * np.sqrt(mZ ** 2 - mW ** 2) / v
        self.yt = np.sqrt(2.0) * mt / v
        self.c11 = (6 * self.l1 + 4 * self.l3 + 2 * self.l4) / 24.0 + (3 * self.g ** 2 + self.gp ** 2) / 16.0 + self.yt ** 2 / 4.0
        self.c22 = (6 * self.l2 + 4 * self.l3 + 2 * self.l4) / 24.0 + (3 * self.g ** 2 + self.gp ** 2) / 16.0 + abs(self.rho) ** 2 / 4.0
        self.c12 = (self.l6 + self.l7) / 4.0 + self.yt * np.conj(self.rho) / 4.0
        self.PiW = 2.0 * self.g ** 2
        self.PiB = 2.0 * self.gp ** 2
        # Light SM (gamma_T(2) + gluons(16) + fermions != t (68.25)) = 86.25
        # Dynamic adds t(10.5) + W(6) + Z(3) + Phi1(4) + Phi2(4) - 3(thermal A0 double-count avoided via JB-_JB_ZERO) = 24.5 -> 110.75!
        self.g_bg = 86.25

    def V_tree_3(self, p1, p2, p3):
        x = 0.5 * p1 * p1
        y = 0.5 * (p2 * p2 + p3 * p3)
        z = 0.5 * p1 * (p2 + 1j * p3)
        return (
            0.5 * self.l1 * x * x
            + 0.5 * self.l2 * y * y
            + (self.l3 + self.l4) * x * y
            + (self.l5 * z * z).real
            + 2.0 * (self.l6 * x * z).real
            + 2.0 * (self.l7 * y * z).real
        )

    def neutral_hessian_exact(self, p1, p2, p3, T=0.0):
        l1, l2, l34 = self.l1, self.l2, self.l3 + self.l4
        l5R, l5I = self.l5.real, self.l5.imag
        l6R, l6I = self.l6.real, self.l6.imag
        l7R, l7I = self.l7.real, self.l7.imag
        a, c, d = p1, p2, p3
        X = 0.5 * a * a
        Y = 0.5 * (c * c + d * d)
        U = a * c
        W = a * d
        dX = np.array([a, 0.0, 0.0, 0.0])
        dY = np.array([0.0, 0.0, c, d])
        dU = np.array([c, d, a, 0.0])
        dW = np.array([d, -c, 0.0, a])
        HX = np.diag([1.0, 1.0, 0.0, 0.0])
        HY = np.diag([0.0, 0.0, 1.0, 1.0])
        HU = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]], float)
        HW = np.array([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]], float)

        def osym(p, q):
            return np.outer(p, q) + np.outer(q, p)

        M = (
            l1 * (np.outer(dX, dX) + X * HX)
            + l2 * (np.outer(dY, dY) + Y * HY)
            + l34 * (osym(dX, dY) + Y * HX + X * HY)
            + 0.5 * l5R * (np.outer(dU, dU) + U * HU - np.outer(dW, dW) - W * HW)
            - 0.5 * l5I * (osym(dU, dW) + W * HU + U * HW)
            + l6R * (osym(dX, dU) + U * HX + X * HU)
            - l6I * (osym(dX, dW) + W * HX + X * HW)
            + l7R * (osym(dY, dU) + U * HY + Y * HU)
            - l7I * (osym(dY, dW) + W * HY + Y * HW)
        )
        if T > 0.0:
            T2 = T * T
            c12R, c12I = self.c12.real, self.c12.imag
            M += T2 * np.array([
                [self.c11, 0.0, c12R, -c12I],
                [0.0, self.c11, c12I, c12R],
                [c12R, c12I, self.c22, 0.0],
                [-c12I, c12R, 0.0, self.c22],
            ])
        return M

    def scalar_masses_sq(self, p1, p2, p3, T=0.0):
        Mn = self.neutral_hessian_exact(p1, p2, p3, T)
        z1 = p1 / np.sqrt(2.0)
        z2 = (p2 + 1j * p3) / np.sqrt(2.0)
        x = abs(z1) ** 2
        y = abs(z2) ** 2
        z = np.conj(z1) * z2
        M11 = self.l1 * x + self.l3 * y + 2.0 * (self.l6 * z).real
        M22 = self.l2 * y + self.l3 * x + 2.0 * (self.l7 * z).real
        M12 = self.l4 * np.conj(z) + self.l5 * z + self.l6 * x + self.l7 * y
        if T > 0.0:
            T2 = T * T
            M11 += T2 * self.c11
            M22 += T2 * self.c22
            M12 += T2 * self.c12
        en = np.linalg.eigvalsh(Mn)
        tr = M11 + M22
        d = M11 - M22
        disc = np.sqrt(d * d + 4.0 * (M12.real ** 2 + M12.imag ** 2))
        ec = (0.5 * (tr - disc), 0.5 * (tr + disc))
        return en, ec

    def _V_cw_plus_T(self, p1, p2, p3, T=0.0):
        mu2 = self.mu * self.mu
        s2 = p1 * p1 + p2 * p2 + p3 * p3
        mWT2 = 0.25 * self.g ** 2 * s2
        mZT2 = 0.25 * (self.g ** 2 + self.gp ** 2) * s2
        mc = (self.yt * p1 + self.rho * (p2 - 1j * p3)) / np.sqrt(2.0)
        mt2 = mc.real ** 2 + mc.imag ** 2

        if T <= 0.0:
            en0, ec0 = self.scalar_masses_sq(p1, p2, p3, 0.0)
            return (
                _cw(en0[0], 1.5, mu2) + _cw(en0[1], 1.5, mu2) + _cw(en0[2], 1.5, mu2) + _cw(en0[3], 1.5, mu2)
                + 2.0 * (_cw(ec0[0], 1.5, mu2) + _cw(ec0[1], 1.5, mu2))
                + 6.0 * _cw(mWT2, 5.0 / 6.0, mu2)
                + 3.0 * _cw(mZT2, 5.0 / 6.0, mu2)
                - 12.0 * _cw(mt2, 1.5, mu2)
            ) / (64.0 * np.pi ** 2)

        T2 = T * T
        mWL2 = mWT2 + self.PiW * T2
        a = mWL2
        b = 0.25 * self.gp ** 2 * s2 + self.PiB * T2
        c = -0.25 * self.g * self.gp * s2
        tr = a + b
        diff = a - b
        disc = np.sqrt(diff * diff + 4.0 * c * c)
        mZL2 = 0.5 * (tr + disc)
        mgamL2 = 0.5 * (tr - disc)

        if self.scheme == "parwani":
            en, ec = self.scalar_masses_sq(p1, p2, p3, T)
            Vcw = (
                _cw(en[0], 1.5, mu2) + _cw(en[1], 1.5, mu2) + _cw(en[2], 1.5, mu2) + _cw(en[3], 1.5, mu2)
                + 2.0 * (_cw(ec[0], 1.5, mu2) + _cw(ec[1], 1.5, mu2))
                + 4.0 * _cw(mWT2, 0.5, mu2) + 2.0 * _cw(mZT2, 0.5, mu2)
                + 2.0 * _cw(mWL2, 1.5, mu2) + _cw(mZL2, 1.5, mu2) + _cw(mgamL2, 1.5, mu2)
                - 12.0 * _cw(mt2, 1.5, mu2)
            ) / (64.0 * np.pi ** 2)
            VT = (
                JB(en[0] / T2) + JB(en[1] / T2) + JB(en[2] / T2) + JB(en[3] / T2)
                + 2.0 * (JB(ec[0] / T2) + JB(ec[1] / T2))
                + 4.0 * JB(mWT2 / T2) + 2.0 * JB(mZT2 / T2)
                + 2.0 * (JB(mWL2 / T2) - _JB_ZERO)
                + (JB(mZL2 / T2) - _JB_ZERO)
                + (JB(mgamL2 / T2) - _JB_ZERO)
                + 12.0 * JF(mt2 / T2)
            ) * (T2 * T2) / (2.0 * np.pi ** 2)
            return Vcw + VT

        # Arnold-Espinosa scheme
        en0, ec0 = self.scalar_masses_sq(p1, p2, p3, 0.0)
        enT, ecT = self.scalar_masses_sq(p1, p2, p3, T)
        Vcw = (
            _cw(en0[0], 1.5, mu2) + _cw(en0[1], 1.5, mu2) + _cw(en0[2], 1.5, mu2) + _cw(en0[3], 1.5, mu2)
            + 2.0 * (_cw(ec0[0], 1.5, mu2) + _cw(ec0[1], 1.5, mu2))
            + 6.0 * _cw(mWT2, 5.0 / 6.0, mu2)
            + 3.0 * _cw(mZT2, 5.0 / 6.0, mu2)
            - 12.0 * _cw(mt2, 1.5, mu2)
        ) / (64.0 * np.pi ** 2)
        VT = (
            JB(en0[0] / T2) + JB(en0[1] / T2) + JB(en0[2] / T2) + JB(en0[3] / T2)
            + 2.0 * (JB(ec0[0] / T2) + JB(ec0[1] / T2))
            + 6.0 * JB(mWT2 / T2) + 3.0 * JB(mZT2 / T2)
            + 12.0 * JF(mt2 / T2)
        ) * (T2 * T2) / (2.0 * np.pi ** 2)
        d_s = sum(max(enT[i], 0.0) ** 1.5 - max(en0[i], 0.0) ** 1.5 for i in range(4))
        d_c = 2.0 * sum(max(ecT[i], 0.0) ** 1.5 - max(ec0[i], 0.0) ** 1.5 for i in range(2))
        d_g = 2.0 * (mWL2 ** 1.5 - mWT2 ** 1.5) + (mZL2 ** 1.5 - mZT2 ** 1.5) + mgamL2 ** 1.5
        Vdaisy = -(T / (12.0 * np.pi)) * (d_s + d_c + d_g)
        return Vcw + VT + Vdaisy

    def V_eff(self, p1, p2, p3, T=0.0):
        return self.V_tree_3(p1, p2, p3) + self._V_cw_plus_T(p1, p2, p3, T)

    def free_energy(self, p1, p2, p3, T):
        return self.V_eff(p1, p2, p3, T) - (np.pi ** 2 / 90.0) * self.g_bg * T ** 4

    def grad_V(self, p1, p2, p3, T=0.0, h=5e-3):
        return np.array([
            (self.V_eff(p1 + h, p2, p3, T) - self.V_eff(p1 - h, p2, p3, T)) / (2.0 * h),
            (self.V_eff(p1, p2 + h, p3, T) - self.V_eff(p1, p2 - h, p3, T)) / (2.0 * h),
            (self.V_eff(p1, p2, p3 + h, T) - self.V_eff(p1, p2, p3 - h, T)) / (2.0 * h),
        ])

    def mt_complex(self, p1, p2, p3):
        return (self.yt * p1 + self.rho * (p2 - 1j * p3)) / np.sqrt(2.0)

    def find_min_1d(self, T):
        Vf = self.V_eff(0.0, 0.0, 0.0, T)
        ps = np.linspace(80.0, 260.0, 37)
        vs = [self.V_eff(p, 0.0, 0.0, T) - Vf for p in ps]
        i0 = int(np.argmin(vs))
        if vs[i0] >= 0.0:
            return float(ps[i0]), float(vs[i0])
        lo = ps[max(0, i0 - 1)]
        hi = ps[min(len(ps) - 1, i0 + 1)]
        res = minimize_scalar(
            lambda p: self.V_eff(p, 0.0, 0.0, T) - Vf,
            bounds=(lo, hi),
            method="bounded",
            options={"xatol": 1e-3},
        )
        return float(res.x), float(res.fun)

    def find_min(self, T, guess=(220.0, 0.0, 0.0)):
        res = minimize(
            lambda x: self.V_eff(x[0], x[1], x[2], T),
            guess,
            method="BFGS",
            options={"gtol": 1e-3, "maxiter": 60},
        )
        return res.x, float(res.fun)

    def thermo_props(self, p, T, hT=0.05):
        f0 = self.free_energy(*p, T)
        fp = self.free_energy(*p, T + hT)
        fm = self.free_energy(*p, T - hT)
        s = -(fp - fm) / (2.0 * hT)
        cv = -T * (fp - 2.0 * f0 + fm) / (hT * hT)
        return {"p": -f0, "e": f0 + T * s, "s": s, "w": T * s, "cs2": s / cv if cv > 0 else 1.0 / 3.0}


def build_cc_g2hdm(l2, l4, l5, l7, rho, mu_scale=1.0, scheme="parwani"):
    """Build the singlet-free model using the one-loop GW relation and five tadpole iterations."""
    v = 246.22
    mt = 172.69
    mW = 80.377
    mZ = 91.1876
    mh = 125.18
    sm_part = 6 * mW ** 4 + 3 * mZ ** 4 - 12 * mt ** 4

    def gw_res(l3):
        mHp2 = 0.5 * l3 * v * v
        m22 = 0.5 * (l3 + l4 + l5.real) * v * v
        m32 = 0.5 * (l3 + l4 - l5.real) * v * v
        if min(mHp2, m22, m32) <= 0:
            return -1e20
        return 2 * mHp2 ** 2 + m22 ** 2 + m32 ** 2 + sm_part - 8 * np.pi ** 2 * v ** 2 * mh ** 2

    lo = max(0.01, -(l4 + l5.real) + 0.01, -(l4 - l5.real) + 0.01)
    l3 = root_scalar(gw_res, bracket=(lo, 15.0)).root
    mHp2 = 0.5 * l3 * v * v
    m22 = 0.5 * (l3 + l4 + l5.real) * v * v
    m32 = 0.5 * (l3 + l4 - l5.real) * v * v
    B = (2 * mHp2 ** 2 + m22 ** 2 + m32 ** 2 + sm_part) / (64 * np.pi ** 2 * v ** 4)
    A = (
        2 * mHp2 ** 2 * (-1.5 + np.log(mHp2 / v ** 2))
        + m22 ** 2 * (-1.5 + np.log(m22 / v ** 2))
        + m32 ** 2 * (-1.5 + np.log(m32 / v ** 2))
        + 6 * mW ** 4 * (-5.0 / 6.0 + np.log(mW ** 2 / v ** 2))
        + 3 * mZ ** 4 * (-5.0 / 6.0 + np.log(mZ ** 2 / v ** 2))
        - 12 * mt ** 4 * (-1.5 + np.log(mt ** 2 / v ** 2))
    ) / (64 * np.pi ** 2 * v ** 4)
    LamGW = v * np.exp(A / (2 * B) + 0.25)
    mu = mu_scale * LamGW
    l1, l6 = 0.0, 0.0j
    for _ in range(5):
        m = CCg2HDM(l1, l2, l3, l4, l5, l6, l7, rho, mu, scheme=scheme)
        g = m.grad_V(v, 0.0, 0.0, 0.0, h=1e-2)
        l1 -= 2.0 * g[0] / v ** 3
        l6 -= complex(2.0 * g[1] / v ** 3, -2.0 * g[2] / v ** 3)
    m = CCg2HDM(l1, l2, l3, l4, l5, l6, l7, rho, mu, scheme=scheme)
    hv = 0.05
    H = np.zeros((3, 3))
    for i in range(3):
        for j in range(i, 3):
            ei = np.zeros(3)
            ei[i] = hv
            ej = np.zeros(3)
            ej[j] = hv
            if i == j:
                val = (m.V_eff(*(np.array([v, 0, 0]) + ei)) - 2 * m.V_eff(v, 0, 0) + m.V_eff(*(np.array([v, 0, 0]) - ei))) / hv ** 2
            else:
                val = (
                    m.V_eff(*(np.array([v, 0, 0]) + ei + ej))
                    - m.V_eff(*(np.array([v, 0, 0]) + ei - ej))
                    - m.V_eff(*(np.array([v, 0, 0]) - ei + ej))
                    + m.V_eff(*(np.array([v, 0, 0]) - ei - ej))
                ) / (4 * hv ** 2)
            H[i, j] = H[j, i] = val
    evals, evecs = np.linalg.eigh(H)
    R = evecs.T
    for i in range(3):
        if R[i, i] < 0:
            R[i, :] *= -1
    return m, np.sqrt(np.maximum(evals, 0.0)), R, H, LamGW


# ==============================================================================
# Step 2 of CC-g2HDM+S_X (<s> = v_S frozen, Goldstone-IR-regulated EP scheme)
# ==============================================================================
class Step2_g2HDM(CCg2HDM):
    def __init__(
        self,
        mPhi,
        M,
        l2,
        l4,
        l5,
        l7,
        rho_tt,
        mu=None,
        v=246.22,
        mt=172.69,
        mW=80.377,
        mZ=91.1876,
        mh=125.18,
        scheme="parwani",
        ir_reg=True,
        vS=2000.0,
    ):
        self.mPhi = float(mPhi)
        self.M = float(M)
        self.vS = float(vS)
        self.ir_reg = bool(ir_reg)
        l1 = mh ** 2 / v ** 2
        l3 = 2.0 * (mPhi ** 2 - M ** 2) / v ** 2
        if mu is None:
            mu = mPhi
        super().__init__(l1, l2, l3, l4, l5, 0.0j, l7, rho_tt, mu, v, mt, mW, mZ, mh, scheme=scheme)
        self.m11_2 = -0.5 * l1 * v ** 2
        self.m22_2 = M ** 2
        self.m12_2 = 0.0j
        self.dm11_2 = 0.0
        self.dm22_2 = 0.0
        self.dm12_2 = 0.0j
        self.dl1_ct = 0.0
        self.dl6_ct = 0.0j
        self._calibrate_ep()

    def _V_tree_raw(self, p1, p2, p3):
        x = 0.5 * p1 * p1
        y = 0.5 * (p2 * p2 + p3 * p3)
        z = 0.5 * p1 * (p2 + 1j * p3)
        return (
            self.m11_2 * x
            + self.m22_2 * y
            - 2.0 * (self.m12_2 * z).real
            + 0.5 * self.l1 * x * x
            + 0.5 * self.l2 * y * y
            + (self.l3 + self.l4) * x * y
            + (self.l5 * z * z).real
            + 2.0 * (self.l6 * x * z).real
            + 2.0 * (self.l7 * y * z).real
        )

    def _V_ct(self, p1, p2, p3):
        x = 0.5 * p1 * p1
        y = 0.5 * (p2 * p2 + p3 * p3)
        z = 0.5 * p1 * (p2 + 1j * p3)
        return (
            self.dm11_2 * x
            + self.dm22_2 * y
            - 2.0 * (self.dm12_2 * z).real
            + 0.5 * self.dl1_ct * x * x
            + 2.0 * (self.dl6_ct * x * z).real
        )

    def scalar_masses_sq(self, p1, p2, p3, T=0.0):
        Mn = self.neutral_hessian_exact(p1, p2, p3, T)
        m12R, m12I = self.m12_2.real, self.m12_2.imag
        Mn += np.array([
            [self.m11_2, 0.0, -m12R, m12I],
            [0.0, self.m11_2, -m12I, -m12R],
            [-m12R, -m12I, self.m22_2, 0.0],
            [m12I, -m12R, 0.0, self.m22_2],
        ])
        z1 = p1 / np.sqrt(2.0)
        z2 = (p2 + 1j * p3) / np.sqrt(2.0)
        x = abs(z1) ** 2
        y = abs(z2) ** 2
        z = np.conj(z1) * z2
        M11 = self.m11_2 + self.l1 * x + self.l3 * y + 2.0 * (self.l6 * z).real
        M22 = self.m22_2 + self.l2 * y + self.l3 * x + 2.0 * (self.l7 * z).real
        M12 = -self.m12_2 + self.l4 * np.conj(z) + self.l5 * z + self.l6 * x + self.l7 * y
        if T > 0.0:
            T2 = T * T
            M11 += T2 * self.c11
            M22 += T2 * self.c22
            M12 += T2 * self.c12
        en = np.linalg.eigvalsh(Mn)
        tr = M11 + M22
        d = M11 - M22
        disc = np.sqrt(d * d + 4.0 * (M12.real ** 2 + M12.imag ** 2))
        ec = (0.5 * (tr - disc), 0.5 * (tr + disc))
        return en, ec

    def _V_cw_ir(self, p1, p2, p3, ir_m2):
        mu2 = self.mu * self.mu
        en, ec = self.scalar_masses_sq(p1, p2, p3, 0.0)
        # Regulate the 3 Goldstone modes (m_G^2 -> max(m_G^2, ir_m2)) to eliminate log(0) IR divergence
        en_r = np.array([max(en[i], ir_m2) if en[i] < 0.5 * self.mh ** 2 else en[i] for i in range(4)])
        ec_r = (max(ec[0], ir_m2) if ec[0] < 0.5 * self.mh ** 2 else ec[0], ec[1])
        s2 = p1 * p1 + p2 * p2 + p3 * p3
        mWT2 = 0.25 * self.g ** 2 * s2
        mZT2 = 0.25 * (self.g ** 2 + self.gp ** 2) * s2
        mc = (self.yt * p1 + self.rho * (p2 - 1j * p3)) / np.sqrt(2.0)
        mt2 = mc.real ** 2 + mc.imag ** 2
        return (
            sum(_cw(en_r[i], 1.5, mu2) for i in range(4))
            + 2.0 * (_cw(ec_r[0], 1.5, mu2) + _cw(ec_r[1], 1.5, mu2))
            + 6.0 * _cw(mWT2, 5.0 / 6.0, mu2)
            + 3.0 * _cw(mZT2, 5.0 / 6.0, mu2)
            - 12.0 * _cw(mt2, 1.5, mu2)
        ) / (64.0 * np.pi ** 2)

    def _calibrate_ep(self):
        v = self.v
        h = 0.05
        # Use physical IR regulator m_IR = m_h (standard EP Goldstone treatment, cf. 2603.07189 Eq. 35)
        # for the counterterm evaluation, and verify with finite-diff gradient & Hessian!
        ir_m2 = (self.mh ** 2) if self.ir_reg else 0.0

        def Vcw(p1, p2, p3):
            return self._V_cw_ir(p1, p2, p3, ir_m2) if self.ir_reg else self._V_cw_plus_T(p1, p2, p3, 0.0)

        V0 = Vcw(v, 0.0, 0.0)
        g1 = (Vcw(v + h, 0, 0) - Vcw(v - h, 0, 0)) / (2 * h)
        g2 = (Vcw(v, h, 0) - Vcw(v, -h, 0)) / (2 * h)
        g3 = (Vcw(v, 0, h) - Vcw(v, 0, -h)) / (2 * h)
        h11 = (Vcw(v + h, 0, 0) - 2 * V0 + Vcw(v - h, 0, 0)) / h ** 2
        h12 = (Vcw(v + h, h, 0) - Vcw(v + h, -h, 0) - Vcw(v - h, h, 0) + Vcw(v - h, -h, 0)) / (4 * h ** 2)
        h13 = (Vcw(v + h, 0, h) - Vcw(v + h, 0, -h) - Vcw(v - h, 0, h) + Vcw(v - h, 0, -h)) / (4 * h ** 2)
        h22 = (Vcw(v, h, 0) - 2 * V0 + Vcw(v, -h, 0)) / h ** 2
        self.dl1_ct = (g1 / v - h11) / v ** 2
        self.dm11_2 = -g1 / v - 0.5 * self.dl1_ct * v ** 2
        dl6R = (g2 / v - h12) / v ** 2
        dm12R = g2 / v + 0.5 * dl6R * v ** 2
        dl6I = -(g3 / v - h13) / v ** 2
        dm12I = -g3 / v + 0.5 * dl6I * v ** 2
        self.dl6_ct = complex(dl6R, dl6I)
        self.dm12_2 = complex(dm12R, dm12I)
        self.dm22_2 = -h22
        # Store equivalent quartic portal couplings in CC-g2HDM+S_X!
        self.lS1_eff = 2.0 * (self.m11_2 + self.dm11_2) / (self.vS ** 2)
        self.lS2_eff = 2.0 * (self.m22_2 + self.dm22_2) / (self.vS ** 2)
        self.lS12_eff = 2.0 * (self.m12_2 + self.dm12_2) / (self.vS ** 2)
        self.l1_eff = self.l1 + self.dl1_ct
        self.l6_eff = self.l6 + self.dl6_ct

    def V_eff(self, p1, p2, p3, T=0.0):
        if T <= 0.0 and self.ir_reg:
            return self._V_tree_raw(p1, p2, p3) + self._V_ct(p1, p2, p3) + self._V_cw_ir(p1, p2, p3, self.mh ** 2)
        return self._V_tree_raw(p1, p2, p3) + self._V_ct(p1, p2, p3) + self._V_cw_plus_T(p1, p2, p3, T)

    def V_eff_unreg_T0(self, p1, p2, p3):
        """Unregulated T=0 V_eff (to cross-check Goldstone IR sensitivity)."""
        return self._V_tree_raw(p1, p2, p3) + self._V_ct(p1, p2, p3) + self._V_cw_plus_T(p1, p2, p3, 0.0)

    def exact_masses_and_mixing(self, h=0.05):
        v = self.v
        H = np.zeros((3, 3))
        V0 = self.V_eff(v, 0.0, 0.0, 0.0)
        for i in range(3):
            for j in range(i, 3):
                ei = np.zeros(3)
                ei[i] = h
                ej = np.zeros(3)
                ej[j] = h
                if i == j:
                    val = (self.V_eff(*(np.array([v, 0, 0]) + ei)) - 2 * V0 + self.V_eff(*(np.array([v, 0, 0]) - ei))) / h ** 2
                else:
                    val = (
                        self.V_eff(*(np.array([v, 0, 0]) + ei + ej))
                        - self.V_eff(*(np.array([v, 0, 0]) + ei - ej))
                        - self.V_eff(*(np.array([v, 0, 0]) - ei + ej))
                        + self.V_eff(*(np.array([v, 0, 0]) - ei - ej))
                    ) / (4 * h ** 2)
                H[i, j] = H[j, i] = val
        evals, evecs = np.linalg.eigh(H)
        R = evecs.T
        for i in range(3):
            if R[i, i] < 0:
                R[i, :] *= -1
        return np.sqrt(np.maximum(evals, 0.0)), R, H

    def check_quartic_bfb(self, n_ang=4000, seed=42):
        """Numerical global tree-level BFB check including charge-breaking directions."""
        rng = np.random.default_rng(seed)
        # Parametrize |Phi1|^2 = c^2, |Phi2|^2 = s^2, Phi1^dag Phi2 = c s r e^{i phi} with r in [0, 1]
        u = rng.uniform(0.0, 1.0, n_ang)
        c2 = u
        s2 = 1.0 - u
        c = np.sqrt(c2)
        s = np.sqrt(s2)
        r = rng.uniform(0.0, 1.0, n_ang)
        phi = rng.uniform(0.0, 2.0 * np.pi, n_ang)
        z = c * s * r * np.exp(1j * phi)
        l1 = self.l1_eff
        l2 = self.l2
        l3 = self.l3
        l4 = self.l4
        l5 = self.l5
        l6 = self.l6_eff
        l7 = self.l7
        V4 = (
            0.5 * l1 * c2 ** 2
            + 0.5 * l2 * s2 ** 2
            + l3 * c2 * s2
            + l4 * (np.abs(z) ** 2)
            + (l5 * z ** 2).real
            + 2.0 * (l6 * c2 * z).real
            + 2.0 * (l7 * s2 * z).real
        )
        # Also include singlet direction with s_S^2 = t^2
        # Tree-level necessary copositivity check:
        l1_ok = l1 > 0
        l2_ok = l2 > 0
        l3_ok = l3 + np.sqrt(l1 * l2) > 0
        l345_ok = l3 + l4 - abs(l5) + np.sqrt(l1 * l2) > 0
        return {
            "V4_min": float(np.min(V4)),
            "l1_pos": bool(l1_ok),
            "l2_pos": bool(l2_ok),
            "l3_copos": bool(l3_ok),
            "l345_copos": bool(l345_ok),
            "bfb_pass": bool(np.min(V4) > 0 and l1_ok and l2_ok and l3_ok and l345_ok),
        }

    def check_global_vacuum_T0(self):
        """Scan 4-field (incl. charge-breaking) directions at T=0 relative to EW vacuum."""
        VEW = self.V_eff(self.v, 0.0, 0.0, 0.0)
        V0 = self.V_eff(0.0, 0.0, 0.0, 0.0)
        # 1. Neutral 3D grid + local minimization
        rng = np.random.default_rng(7)
        min_V = VEW
        min_pt = (self.v, 0.0, 0.0)
        for rad in [100.0, 300.0, 600.0, 1200.0, 2500.0]:
            for _ in range(15):
                d = rng.normal(size=3)
                d /= np.linalg.norm(d)
                pt = rad * d
                if pt[0] < 0:
                    pt[0] = -pt[0]
                val = self.V_eff(pt[0], pt[1], pt[2], 0.0)
                if val < min_V - 1e2:
                    res = minimize(lambda x: self.V_eff(x[0], x[1], x[2], 0.0), pt, method="BFGS")
                    if res.fun < min_V:
                        min_V = float(res.fun)
                        min_pt = tuple(float(x) for x in res.x)
        # 2. Check tree+CW charge-breaking direction: Phi1 = (0, p1/sqrt2), Phi2 = (cp/sqrt2, 0)
        V_EW_tree = self._V_tree_raw(self.v, 0.0, 0.0) + self._V_ct(self.v, 0.0, 0.0)
        min_CB = V_EW_tree
        for p1 in [0.0, 150.0, 246.22, 500.0, 1000.0]:
            for cp in [100.0, 300.0, 600.0, 1500.0]:
                x = 0.5 * p1 * p1
                y = 0.5 * cp * cp
                Vt = (
                    (self.m11_2 + self.dm11_2) * x
                    + (self.m22_2 + self.dm22_2) * y
                    + 0.5 * self.l1_eff * x * x
                    + 0.5 * self.l2 * y * y
                    + self.l3 * x * y
                )
                if Vt < min_CB:
                    min_CB = float(Vt)
        return {
            "V_EW": float(VEW),
            "V_0": float(V0),
            "min_neutral_V": float(min_V),
            "min_neutral_pt": min_pt,
            "EW_is_global_neutral": bool(min_V >= VEW - 1e3),
            "min_CB_tree": float(min_CB),
            "V_EW_tree": float(V_EW_tree),
            "CB_safe_tree": bool(min_CB >= V_EW_tree - 1e-3),
        }

    def shift_singlet_est(self, p1, p2, p3, step1):
        """Leading shift delta s / v_S induced by EW VEV via lS1, lS2, lS12 portals."""
        x = 0.5 * p1 * p1
        y = 0.5 * (p2 * p2 + p3 * p3)
        z = 0.5 * p1 * (p2 + 1j * p3)
        dv_ds = (self.lS1_eff * x + self.lS2_eff * y - 2.0 * (self.lS12_eff * z).real) * self.vS
        ds = -dv_ds / (step1.m_hs ** 2)
        return float(ds), float(ds / self.vS)


if __name__ == "__main__":
    s1 = Step1_U1X(vS=2000.0, gX=1.1)
    print(f"Step1: mZp={s1.mZp:.1f}, m_hs={s1.m_hs:.1f}, LamGW={s1.LamGW:.1f}, lS={s1.lS:.5f}")
    m = Step2_g2HDM(350.0, 0.0, 0.8, 0.0, 0.0, 1.0, 0.5j)
    g = m.grad_V(m.v, 0.0, 0.0, 0.0, h=0.02)
    ms, R, H = m.exact_masses_and_mixing()
    ds, frac = m.shift_singlet_est(m.v, 0.0, 0.0, s1)
    print(f"Step2 IR-reg EP check: |g|={np.linalg.norm(g):.2e}, H12={H[0,1]:.2e}, H13={H[0,2]:.2e}, masses={ms}")
    print(f"  portals: lS1={m.lS1_eff:.5f}, lS2={m.lS2_eff:.5f}, lS12={m.lS12_eff:.5f}, ds/vS={frac:+.4f}")
    print(f"  BFB: {m.check_quartic_bfb()}")
    print(f"  Global T=0: {m.check_global_vacuum_T0()}")
