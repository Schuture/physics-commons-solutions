"""
High-precision (mpmath) Fefferman-Graham perturbiner solver for pure Einstein
gravity in Euclidean AdS4:
    ds^2 = z^{-2} (dz^2 + gamma_{mu nu}(x, z) dx^mu dx^nu),
    gamma_{mu nu} = delta_{mu nu} + sum_P h_{mu nu, P}(z) e^{i k_P . x} eps^P.

Each function of z is represented as a linear combination of z^r * exp(-E * z)
keyed by exact symbolic energy-sum keys (sorted tuples of word tuples), e.g.
  ()           -> E = 0 (even boundary-metric polynomials h^{(0)})
  ((1,),)      -> E = k_1
  ((1,2),)     -> E = k_{12}
  ((1,),(2,))  -> E = k_1 + k_2
This avoids floating-point collisions and preserves exact term provenance.
"""
from itertools import combinations
import mpmath as mp

mp.mp.dps = 100
ZERO_TOL = mp.mpf('1e-80')


class ZFunc:
    """Exact symbolic-energy linear combination of z^r * exp(-E * z)."""
    __slots__ = ('terms',)

    def __init__(self, terms=None):
        self.terms = terms if terms is not None else {}

    @staticmethod
    def zero():
        return ZFunc({})

    @staticmethod
    def const(val):
        if abs(val) == 0:
            return ZFunc({})
        return ZFunc({(): [mp.mpc(val)]})

    def is_zero(self, tol=None):
        t = ZERO_TOL if tol is None else tol
        for coeffs in self.terms.values():
            for c in coeffs:
                if abs(c) > t:
                    return False
        return True

    def clean(self, tol=None):
        t = ZERO_TOL if tol is None else tol
        out = {}
        for k, cs in self.terms.items():
            c2 = list(cs)
            while c2 and abs(c2[-1]) <= t:
                c2.pop()
            if c2:
                out[k] = c2
        return ZFunc(out)

    def copy(self):
        return ZFunc({k: list(v) for k, v in self.terms.items()})

    def __add__(self, other):
        if isinstance(other, (int, float, complex, mp.mpf, mp.mpc)):
            other = ZFunc.const(other)
        out = {k: list(v) for k, v in self.terms.items()}
        for k, v in other.terms.items():
            if k in out:
                u = out[k]
                if len(v) > len(u):
                    u.extend([mp.mpc(0)] * (len(v) - len(u)))
                for i, c in enumerate(v):
                    u[i] += c
            else:
                out[k] = list(v)
        return ZFunc(out)

    def __radd__(self, other):
        return self.__add__(other)

    def __neg__(self):
        return ZFunc({k: [-c for c in v] for k, v in self.terms.items()})

    def __sub__(self, other):
        if isinstance(other, (int, float, complex, mp.mpf, mp.mpc)):
            other = ZFunc.const(other)
        return self.__add__(-other)

    def __mul__(self, other):
        if isinstance(other, (int, float, complex, mp.mpf, mp.mpc)):
            s = mp.mpc(other)
            if s == 0:
                return ZFunc({})
            return ZFunc({k: [c * s for c in v] for k, v in self.terms.items()})
        out = {}
        for k1, v1 in self.terms.items():
            for k2, v2 in other.terms.items():
                k = tuple(sorted(k1 + k2))
                prod = [mp.mpc(0)] * (len(v1) + len(v2) - 1)
                for i, a in enumerate(v1):
                    if a == 0:
                        continue
                    for j, b in enumerate(v2):
                        prod[i + j] += a * b
                if k in out:
                    u = out[k]
                    if len(prod) > len(u):
                        u.extend([mp.mpc(0)] * (len(prod) - len(u)))
                    for i, c in enumerate(prod):
                        u[i] += c
                else:
                    out[k] = prod
        return ZFunc(out)

    def __rmul__(self, other):
        return self.__mul__(other)

    def mul_z(self, p=1):
        if p == 0:
            return self.copy()
        if p > 0:
            return ZFunc({k: [mp.mpc(0)] * p + list(v) for k, v in self.terms.items()})
        m = -p
        div_tol = max(mp.mpf('1e-55'), ZERO_TOL * mp.mpf('1e15'))
        out = {}
        for k, v in self.terms.items():
            for i in range(min(m, len(v))):
                assert abs(v[i]) < div_tol, (
                    f"Non-zero coeff {v[i]} at z^{i} for energy {k} when dividing by z^{m}"
                )
            if len(v) > m:
                out[k] = list(v[m:])
        return ZFunc(out)

    def eval_at(self, z, E_map):
        s = mp.mpc(0)
        for k, v in self.terms.items():
            E = energy_val(k, E_map)
            p = mp.mpc(0)
            for c in reversed(v):
                p = p * z + c
            s += p * mp.exp(-E * z)
        return s

    def coeff_z(self, r, E_map):
        """Coefficient of z^r in Taylor expansion around z = 0."""
        s = mp.mpc(0)
        for k, v in self.terms.items():
            E = energy_val(k, E_map)
            for j, c in enumerate(v):
                if j <= r:
                    s += c * ((-E) ** (r - j)) / mp.factorial(r - j)
        return s

    def eval_0(self):
        return sum((v[0] for v in self.terms.values() if v), mp.mpc(0))

    def diff_z(self, E_map):
        out = {}
        for k, v in self.terms.items():
            E = energy_val(k, E_map)
            dv = [mp.mpc(0)] * len(v)
            for i, c in enumerate(v):
                if i >= 1:
                    dv[i - 1] += i * c
                dv[i] += -E * c
            out[k] = dv
        return ZFunc(out).clean()


def energy_val(ekey, E_map):
    s = mp.mpc(0)
    for w in ekey:
        s += E_map[w]
    return s


def integrate_dz_general(f, E_map):
    """Antiderivative of f(z): polynomial (with F(0)=0) for E=0, decaying at z->inf for E!=0."""
    out = {}
    for k, v in f.clean().terms.items():
        if k == ():
            b = [mp.mpc(0)] * (len(v) + 1)
            for i, c in enumerate(v):
                b[i + 1] = c / (i + 1)
            out[k] = b
        else:
            E = energy_val(k, E_map)
            n = len(v)
            b = [mp.mpc(0)] * n
            for i in range(n - 1, -1, -1):
                rhs = v[i] - ((i + 1) * b[i + 1] if i + 1 < n else 0)
                b[i] = -rhs / E
            out[k] = b
    return ZFunc(out).clean()


def solve_Lk(rhs, k_word, k_P, E_map, enforce_dirichlet=True):
    """
    Solve L_{k_P} u = (-d_z^2 + (2/z) d_z + k_P^2) u = rhs in the exact upper-triangular basis
        b_0(E; z) = (1 + E z) e^{-E z},   L_k b_0 = S b_0,
        b_r(E; z) = z^r e^{-E z} (r>=2),  L_k b_2 = S b_2 + 2 b_0,
                                          L_k b_3 = S b_3 + 4 E b_2,
                                          L_k b_r = S b_r + 2 E (r-1) b_{r-1} - r(r-3) b_{r-2},
    where S = k_P^2 - E^2. For E = 0, b_0 = 1 and b_r = z^r with diagonal entry k_P^2.
    """
    rhs = rhs.clean()
    out = {}
    rem_tol = max(mp.mpf('1e-55'), ZERO_TOL * mp.mpf('1e15'))
    for ekey, coeffs in rhs.terms.items():
        if ekey == ():
            rem = list(coeffs)
            rem.extend([mp.mpc(0)] * max(0, 2 - len(rem)))
            u = [mp.mpc(0)] * len(rem)
            for r in range(len(rem) - 1, 1, -1):
                cr = rem[r] / (k_P ** 2)
                u[r] = cr
                rem[r] -= (k_P ** 2) * cr
                if r >= 4:
                    rem[r - 2] += r * (r - 3) * cr
                elif r == 2:
                    rem[0] -= 2 * cr
            assert abs(rem[1]) < rem_tol * (1 + abs(rem[0])), f"Unexpected E=0 z^1 term: {rem}"
            u[0] = rem[0] / (k_P ** 2)
            out[()] = u
            continue
        E = energy_val(ekey, E_map)
        S = k_P ** 2 - E ** 2
        if abs(S) < mp.mpf('1e-60'):
            raise ValueError(f"Resonant energy S=0 for k_word={k_word}, ekey={ekey}")
        rem = list(coeffs)
        rem.extend([mp.mpc(0)] * max(0, 2 - len(rem)))
        u = [mp.mpc(0)] * len(rem)
        for r in range(len(rem) - 1, 1, -1):
            cr = rem[r] / S
            u[r] = cr
            rem[r] -= S * cr
            if r >= 4:
                rem[r - 1] -= 2 * E * (r - 1) * cr
                rem[r - 2] += r * (r - 3) * cr
            elif r == 3:
                rem[2] -= 4 * E * cr
            elif r == 2:
                rem[1] -= 2 * E * cr
                rem[0] -= 2 * cr
        if abs(rem[1] - E * rem[0]) > rem_tol * (1 + abs(rem[0]) + abs(rem[1])):
            raise ValueError(
                f"Non-b0 remainder in solve_Lk for {k_word}, ekey={ekey}: "
                f"rem1-E*rem0={rem[1]-E*rem[0]}"
            )
        c0 = rem[0] / S
        u[0] = c0
        u[1] = E * c0
        out[ekey] = u
    sol = ZFunc(out).clean()
    if enforce_dirichlet:
        bdy = sol.eval_0()
        if abs(bdy) > ZERO_TOL:
            hom = ZFunc({(k_word,): [-bdy, -bdy * k_P]})
            sol = (sol + hom).clean()
    return sol


class FGSolver:
    """Exact perturbiner solver for pure Einstein gravity in Euclidean AdS4 (FG gauge)."""

    def __init__(self, momenta, pols, enforce_constant_dirichlet=True):
        self.momenta = momenta
        self.pols = pols
        self.enforce_constant_dirichlet = enforce_constant_dirichlet
        self.k_vec = {}
        self.E_map = {}
        self.h = {}
        self.ginv = {}
        self.D = {}
        self.DD = {}
        self.A = {}
        self.G3 = {}
        self.R3_full = {}

    def get_k(self, w):
        if w not in self.k_vec:
            kv = [sum(self.momenta[i][a] for i in w) for a in range(3)]
            k2 = sum(kv[a] ** 2 for a in range(3))
            self.k_vec[w] = kv
            self.E_map[w] = mp.sqrt(k2)
        return self.k_vec[w], self.E_map[w]

    @staticmethod
    def mat_zero():
        return [[ZFunc.zero() for _ in range(3)] for _ in range(3)]

    @staticmethod
    def mat_add(M1, M2):
        return [[M1[i][j] + M2[i][j] for j in range(3)] for i in range(3)]

    @staticmethod
    def mat_mul(M1, M2):
        return [[sum((M1[i][k] * M2[k][j] for k in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]

    @staticmethod
    def mat_clean(M):
        return [[M[i][j].clean() for j in range(3)] for i in range(3)]

    @staticmethod
    def proper_splits(w):
        n = len(w)
        res = []
        for mask in range(1, (1 << n) - 1):
            w1 = tuple(w[i] for i in range(n) if (mask >> i) & 1)
            w2 = tuple(w[i] for i in range(n) if not ((mask >> i) & 1))
            res.append((w1, w2))
        return res

    def linear_R3(self, kv, hmat):
        k2 = sum(kv[a] ** 2 for a in range(3))
        trh = hmat[0][0] + hmat[1][1] + hmat[2][2]
        kh = [sum((kv[r] * hmat[r][m] for r in range(3)), ZFunc.zero()) for m in range(3)]
        R = self.mat_zero()
        for m in range(3):
            for n in range(3):
                R[m][n] = mp.mpf('0.5') * (
                    k2 * hmat[m][n] - kv[m] * kh[n] - kv[n] * kh[m] + kv[m] * kv[n] * trh
                )
        return R

    def compute_derived(self, w):
        hw = self.h[w]
        self.D[w] = [[hw[i][j].diff_z(self.E_map) for j in range(3)] for i in range(3)]
        self.DD[w] = [[self.D[w][i][j].diff_z(self.E_map) for j in range(3)] for i in range(3)]
        gi = self.mat_zero()
        for w1, w2 in self.proper_splits(w):
            gi = self.mat_add(gi, self.mat_mul(self.ginv[w1], self.h[w2]))
        self.ginv[w] = self.mat_clean([[-gi[i][j] - hw[i][j] for j in range(3)] for i in range(3)])
        Aw = self.mat_add(self.D[w], self.mat_zero())
        for w1, w2 in self.proper_splits(w):
            Aw = self.mat_add(Aw, self.mat_mul(self.ginv[w1], self.D[w2]))
        self.A[w] = self.mat_clean(Aw)
        G = [[[ZFunc.zero() for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for w1, w2 in [((), w)] + self.proper_splits(w):
            k2, _ = self.get_k(w2)
            h2 = self.h[w2]
            for r in range(3):
                for m in range(3):
                    for n in range(3):
                        val = ZFunc.zero()
                        for q in range(3):
                            g1 = ZFunc.const(1 if r == q else 0) if w1 == () else self.ginv[w1][r][q]
                            if g1.is_zero():
                                continue
                            val = val + g1 * (
                                mp.mpc(0, 1) * (k2[m] * h2[n][q] + k2[n] * h2[m][q] - k2[q] * h2[m][n])
                            )
                        G[r][m][n] = G[r][m][n] + mp.mpf('0.5') * val
        self.G3[w] = [[[G[r][m][n].clean() for n in range(3)] for m in range(3)] for r in range(3)]

    def solve_order_1(self, i):
        w = (i,)
        kv, k = self.get_k(w)
        eps = self.pols[i]
        hw = [[ZFunc({(w,): [mp.mpc(eps[a][b]), mp.mpc(eps[a][b]) * k]}) for b in range(3)] for a in range(3)]
        self.h[w] = hw
        self.compute_derived(w)
        self.R3_full[w] = self.mat_clean(self.linear_R3(kv, hw))

    def sources_for_word(self, w):
        kv, _ = self.get_k(w)
        splits = self.proper_splits(w)

        A_nl = self.mat_zero()
        for w1, w2 in splits:
            A_nl = self.mat_add(A_nl, self.mat_mul(self.ginv[w1], self.D[w2]))
        A_nl = self.mat_clean(A_nl)
        trA_nl = A_nl[0][0] + A_nl[1][1] + A_nl[2][2]

        Sz = [ZFunc.zero() for _ in range(3)]
        for mu in range(3):
            val = sum((mp.mpc(0, 1) * kv[r] * A_nl[r][mu] for r in range(3)), ZFunc.zero())
            val = val - mp.mpc(0, 1) * kv[mu] * trA_nl
            for w1, w2 in splits:
                G1, A2 = self.G3[w1], self.A[w2]
                for r in range(3):
                    for p in range(3):
                        val = val + G1[r][r][p] * A2[p][mu] - G1[p][r][mu] * A2[r][p]
            Sz[mu] = (mp.mpf('0.5') * val).clean()

        G_nl = [[[ZFunc.zero() for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for w1, w2 in splits:
            k2, _ = self.get_k(w2)
            h2 = self.h[w2]
            for r in range(3):
                for m in range(3):
                    for n in range(3):
                        val = ZFunc.zero()
                        for q in range(3):
                            g1 = self.ginv[w1][r][q]
                            if g1.is_zero():
                                continue
                            val = val + g1 * (
                                mp.mpc(0, 1) * (k2[m] * h2[n][q] + k2[n] * h2[m][q] - k2[q] * h2[m][n])
                            )
                        G_nl[r][m][n] = (G_nl[r][m][n] + mp.mpf('0.5') * val).clean()

        R3_nl = self.mat_zero()
        for m in range(3):
            for n in range(3):
                val = ZFunc.zero()
                for r in range(3):
                    val = val + mp.mpc(0, 1) * kv[r] * G_nl[r][m][n] - mp.mpc(0, 1) * kv[n] * G_nl[r][m][r]
                for w1, w2 in splits:
                    G1, G2 = self.G3[w1], self.G3[w2]
                    for r in range(3):
                        for p in range(3):
                            val = val + G1[r][r][p] * G2[p][m][n] - G1[r][n][p] * G2[p][m][r]
                R3_nl[m][n] = val.clean()

        SH = R3_nl[0][0] + R3_nl[1][1] + R3_nl[2][2]
        for w1, w2 in splits:
            g1, R2 = self.ginv[w1], self.R3_full[w2]
            for m in range(3):
                for n in range(3):
                    SH = SH + g1[m][n] * R2[m][n]
        SH = SH + 2 * trA_nl.mul_z(-1)
        trA2_nl = ZFunc.zero()
        trAsq_nl = ZFunc.zero()
        for w1, w2 in splits:
            A1, A2 = self.A[w1], self.A[w2]
            trAsq_nl = trAsq_nl + (A1[0][0] + A1[1][1] + A1[2][2]) * (A2[0][0] + A2[1][1] + A2[2][2])
            for r in range(3):
                for s in range(3):
                    trA2_nl = trA2_nl + A1[r][s] * A2[s][r]
        SH = (SH + mp.mpf('0.25') * (trA2_nl - trAsq_nl)).clean()

        Smn = [
            [R3_nl[i][j] + mp.mpf('0.5') * trA_nl.mul_z(-1) * (1 if i == j else 0) for j in range(3)]
            for i in range(3)
        ]
        for w1, w2 in splits:
            tA1 = self.A[w1][0][0] + self.A[w1][1][1] + self.A[w1][2][2]
            tA1_z = tA1.mul_z(-1)
            h2, D2 = self.h[w2], self.D[w2]
            for i in range(3):
                for j in range(3):
                    Smn[i][j] = Smn[i][j] + mp.mpf('0.5') * tA1_z * h2[i][j] - mp.mpf('0.25') * tA1 * D2[i][j]
        for w1, w2 in splits:
            D1, A2 = self.D[w1], self.A[w2]
            for i in range(3):
                for j in range(3):
                    for s in range(3):
                        Smn[i][j] = Smn[i][j] + mp.mpf('0.5') * D1[i][s] * A2[s][j]
        Smn = self.mat_clean(Smn)

        asym_tol = max(mp.mpf('1e-55'), ZERO_TOL * mp.mpf('1e15'))
        for i in range(3):
            for j in range(i + 1, 3):
                assert (R3_nl[i][j] - R3_nl[j][i]).is_zero(asym_tol), f"R3_nl asym at {w}"
                assert (Smn[i][j] - Smn[j][i]).is_zero(asym_tol), f"Smn asym at {w}"
        return Sz, SH, Smn, R3_nl

    def solve_word(self, w, need_full_h=True):
        kv, k = self.get_k(w)
        k2 = k ** 2
        khat = [kv[a] / k for a in range(3)]
        Pi = [[(mp.mpc(1) if i == j else mp.mpc(0)) - khat[i] * khat[j] for j in range(3)] for i in range(3)]

        Sz, SH, Smn, R3_nl = self.sources_for_word(w)

        Pi_Sz = [sum((Pi[mu][nu] * Sz[nu] for nu in range(3)), ZFunc.zero()) for mu in range(3)]
        k_Sz = sum((kv[nu] * Sz[nu] for nu in range(3)), ZFunc.zero())
        V_p = [(2 / k2 * Pi_Sz[mu]).clean() for mu in range(3)]
        tau_p = (mp.mpc(0, -2) / k2 * k_Sz).clean()

        V = [integrate_dz_general(V_p[mu], self.E_map) for mu in range(3)]
        tau = integrate_dz_general(tau_p, self.E_map)
        if self.enforce_constant_dirichlet:
            V = [(V[mu] - V[mu].eval_0()).clean() for mu in range(3)]
            tau = (tau - tau.eval_0()).clean()

        sigma_p = (-tau_p - mp.mpf('0.5') * (SH + k2 * tau).mul_z(1)).clean()
        sigma = integrate_dz_general(sigma_p, self.E_map)
        if self.enforce_constant_dirichlet:
            sigma = (sigma - sigma.eval_0()).clean()

        hLT = self.mat_zero()
        for i in range(3):
            for j in range(3):
                hLT[i][j] = (
                    mp.mpc(0, 1) * (kv[i] * V[j] + kv[j] * V[i])
                    + mp.mpf('0.5') * tau * Pi[i][j]
                    + sigma * khat[i] * khat[j]
                ).clean()

        def project_TT(M):
            PiM = [[sum((Pi[i][a] * M[a][j] for a in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]
            PiMPi = [[sum((PiM[i][b] * Pi[b][j] for b in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]
            trP = PiMPi[0][0] + PiMPi[1][1] + PiMPi[2][2]
            return self.mat_clean([[PiMPi[i][j] - mp.mpf('0.5') * Pi[i][j] * trP for j in range(3)] for i in range(3)])

        rhs_TT = project_TT([[-2 * Smn[i][j] for j in range(3)] for i in range(3)])
        hTT = self.mat_zero()
        for i in range(3):
            for j in range(i, 3):
                sol = ZFunc.zero() if rhs_TT[i][j].is_zero() else solve_Lk(
                    rhs_TT[i][j], w, k, self.E_map, enforce_dirichlet=True
                )
                hTT[i][j] = sol
                hTT[j][i] = sol

        hw = self.mat_clean(self.mat_add(hTT, hLT))
        self.h[w] = hw
        if need_full_h:
            self.compute_derived(w)
            self.R3_full[w] = self.mat_clean(self.mat_add(self.linear_R3(kv, hw), R3_nl))
        return hTT, hLT, hw

    def check_equations(self, w, z_test=mp.mpf('0.7')):
        kv, _ = self.get_k(w)
        Dw, DDw, Aw = self.D[w], self.DD[w], self.A[w]
        trA = Aw[0][0] + Aw[1][1] + Aw[2][2]
        trA_p = trA.diff_z(self.E_map)
        splits = self.proper_splits(w)

        Ezz = -mp.mpf('0.5') * trA_p + mp.mpf('0.5') * trA.mul_z(-1)
        for w1, w2 in splits:
            for r in range(3):
                for s in range(3):
                    Ezz = Ezz - mp.mpf('0.25') * self.A[w1][r][s] * self.A[w2][s][r]
        ezz_v = abs(Ezz.eval_at(z_test, self.E_map))

        ez_max = mp.mpf(0)
        for mu in range(3):
            val = sum((mp.mpc(0, 1) * kv[r] * Aw[r][mu] for r in range(3)), ZFunc.zero()) - mp.mpc(0, 1) * kv[mu] * trA
            for w1, w2 in splits:
                for r in range(3):
                    for p in range(3):
                        val = val + self.G3[w1][r][r][p] * self.A[w2][p][mu] - self.G3[w1][p][r][mu] * self.A[w2][r][p]
            ez_max = max(ez_max, abs((mp.mpf('0.5') * val).eval_at(z_test, self.E_map)))

        emn_max = mp.mpf(0)
        R3w = self.R3_full[w]
        for i in range(3):
            for j in range(3):
                val = R3w[i][j] - mp.mpf('0.5') * DDw[i][j] + Dw[i][j].mul_z(-1)
                val = val + mp.mpf('0.5') * trA.mul_z(-1) * (1 if i == j else 0)
                for w1, w2 in splits:
                    tA1 = self.A[w1][0][0] + self.A[w1][1][1] + self.A[w1][2][2]
                    val = val + mp.mpf('0.5') * tA1.mul_z(-1) * self.h[w2][i][j]
                    val = val - mp.mpf('0.25') * tA1 * self.D[w2][i][j]
                    for s in range(3):
                        val = val + mp.mpf('0.5') * self.D[w1][i][s] * self.A[w2][s][j]
                emn_max = max(emn_max, abs(val.eval_at(z_test, self.E_map)))
        return ezz_v, ez_max, emn_max

    def extract_g3(self, w):
        hw = self.h[w]
        return [[hw[i][j].coeff_z(3, self.E_map) for j in range(3)] for i in range(3)]


def make_tt_pol(kv, helicity=+1):
    """Complex null polarization vector eps^mu (k.eps = eps.eps = 0) and tensor eps^mu eps^nu."""
    k = mp.sqrt(sum(c ** 2 for c in kv))
    khat = [c / k for c in kv]
    ref = [mp.mpc(0), mp.mpc(0), mp.mpc(1)]
    if abs(khat[2]) > mp.mpf('0.8'):
        ref = [mp.mpc(1), mp.mpc(0), mp.mpc(0)]
    def cross(a, b):
        return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
    e1 = cross(ref, khat)
    n1 = mp.sqrt(sum(c ** 2 for c in e1))
    e1 = [c / n1 for c in e1]
    e2 = cross(khat, e1)
    eps_v = [e1[a] + helicity * mp.mpc(0, 1) * e2[a] for a in range(3)]
    eps_t = [[eps_v[a] * eps_v[b] for b in range(3)] for a in range(3)]
    return eps_v, eps_t


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def matadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(3)] for i in range(3)]


def tr3(A):
    return sum(A[i][i] for i in range(3))


def correlator_from_fg(ks, ets, N, e_map_override=None, enforce_const=True, check_eom=False):
    """Compute M_{N+1} = [sqrt(g0) tr(e_{N+1} g0^{-1} g3 g0^{-1})]_{e1..eN} (S_ren = -(3/2) M_{N+1})."""
    sol = FGSolver(ks, ets, enforce_constant_dirichlet=enforce_const)
    if e_map_override is not None:
        for w, val in e_map_override.items():
            sol.k_vec[w] = [sum(ks[i][a] for i in w) for a in range(3)]
            sol.E_map[w] = val
    items = list(range(1, N + 1))
    for size in range(1, N + 1):
        for w in combinations(items, size):
            if size == 1:
                sol.solve_order_1(w[0])
            else:
                sol.solve_word(w, need_full_h=(size < N))
                if check_eom and size < N:
                    ezz, ez, emn = sol.check_equations(w)
                    assert max(ezz, ez, emn) < max(mp.mpf('1e-40'), ZERO_TOL * mp.mpf('1e20')), (
                        f"EoM fail {w}: {ezz}, {ez}, {emn}"
                    )
    I3 = [[mp.mpc(1 if i == j else 0) for j in range(3)] for i in range(3)]
    Z3 = [[mp.mpc(0) for _ in range(3)] for _ in range(3)]
    h0 = {(i,): ets[i] for i in items}
    ginv0 = {(): I3}
    trlog = {(): mp.mpc(0)}
    pow_h = {0: {(): I3}, 1: dict(h0)}
    for p in range(2, N):
        cur = {}
        for w1, M1 in pow_h[p - 1].items():
            for i in items:
                if i in w1:
                    continue
                w = tuple(sorted(w1 + (i,)))
                prod = matmul(M1, ets[i])
                cur[w] = matadd(cur[w], prod) if w in cur else prod
        pow_h[p] = cur
    for p in range(1, N):
        sgn = (-1) ** p
        for w, M in pow_h[p].items():
            ginv0[w] = matadd(ginv0.get(w, Z3), [[sgn * M[i][j] for j in range(3)] for i in range(3)])
            trlog[w] = trlog.get(w, mp.mpc(0)) + (mp.mpf(sgn * (-1)) / p) * tr3(M)
    sqrtg = {(): mp.mpc(1)}
    for size in range(1, N):
        for w in combinations(items, size):
            val = mp.mpc(0)
            n = len(w)
            for mask in range(1, 1 << n):
                w1 = tuple(w[i] for i in range(n) if (mask >> i) & 1)
                w2 = tuple(w[i] for i in range(n) if not ((mask >> i) & 1))
                val += len(w1) * mp.mpf('0.5') * trlog.get(w1, 0) * sqrtg[w2]
            sqrtg[w] = val / n
    g3_map = {w: sol.extract_g3(w) for size in range(1, N + 1) for w in combinations(items, size)}
    total = mp.mpc(0)
    for wg_size in range(1, N + 1):
        for wg in combinations(items, wg_size):
            rem = [x for x in items if x not in wg]
            g3w = g3_map[wg]
            m = len(rem)
            def rec(idx, ws, wl, wr):
                nonlocal total
                if idx == m:
                    s = sqrtg.get(tuple(ws), 0)
                    if s == 0:
                        return
                    L = ginv0.get(tuple(wl))
                    R = ginv0.get(tuple(wr))
                    if L is None or R is None:
                        return
                    total += s * tr3(matmul(matmul(ets[N + 1], L), matmul(g3w, R)))
                    return
                x = rem[idx]
                rec(idx + 1, ws + [x], wl, wr)
                rec(idx + 1, ws, wl + [x], wr)
                rec(idx + 1, ws, wl, wr + [x])
            rec(0, [], [], [])
    return total, sol
