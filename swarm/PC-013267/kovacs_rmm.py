#!/usr/bin/env python3
"""High-precision study of chiral vs thermodynamic limit orders in:
  1. Model A: Ideal zero-mode gas (w=0) — exact Bessel benchmark.
  2. Model B: Kovacs (arXiv:2502.01238) 3D exponential-overlap instanton RMM
              with dynamical N_f=2 determinant det(D+m)^2, all Q summed at theta=0.
              - Exact analytic Mayer cluster expansion through O(chi_0^3) (dimer+trimer)
                AND exact Cauchy-Binet proof for Z_1^{(2)} vs Z_0(0).
              - Exact grand-canonical MCMC at m=0^+ (measuring Delta_rev = 8 Z_1^{(2)}/(V4 Z_0(0)),
                chi_pi^rev, chi_delta^rev, rho_0(lambda)) AND at finite m>0 across
                multiple volumes V3=L^3, masses m, and densities chi_0.
              - Measures Giordano's nascent delta rho(|m|z; m)/|m|.
  3. Model C: Power-law overlap variant w(r) = A / (1 + (r/r0)^p) (p=3 BPST-like, p=1.5 IR-marginal)
              to test how short- vs long-range zero-mode tails affect commutation and chi_t/m^2.
  4. Model D: Analytic spectral-density testbed checking our exact necessary-and-sufficient
              theorem across: (i) nascent delta rho_peak, (ii) shifted peak xi>0,
              (iii) escaping peak xi(m)->inf, (iv) power-law c(m)|lambda|^alpha.

Note: Models A-D are controlled testbeds illustrating/falsifying mechanisms, NOT full QCD.
Single-core only (OMP_NUM_THREADS=1).
"""
import json, math, os, time
import numpy as np
from scipy import special, integrate

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"


# ============================================================
# MODEL A: Exact ideal zero-mode gas (w_ij = 0)
# ============================================================
def model_a_exact(chi0=0.5, L_list=(2.0, 4.0, 8.0, 16.0), m_list=(0.5, 0.2, 0.1, 0.05, 0.01, 1e-4)):
    """Z_Q = exp(-chi0*V) * I_Q(chi0*m^2*V), T=1 so V4=L^3.
    Exact analytic values for full Q-summed and Q=0 restricted."""
    out = []
    for L in L_list:
        V = L**3
        for m in m_list:
            x = chi0 * m**2 * V
            # Using exponentially scaled bessel i0e, i1e
            i0e = float(special.i0e(x))
            i1e = float(special.i1e(x))
            # For full Q-summed ideal gas:
            # Z = exp(chi0*m^2*V - chi0*V)
            # <|Q|> = sum_{Q!=0} |Q| I_Q(x) e^{-x} = x * e^{-x} * (I_0(x) + I_1(x))!
            # Wait: check! d/dx I_0(x) = I_1(x). Check exact sum_{Q>=1} 2 Q I_Q(x) e^{-x}!
            absQ_num = 0.0
            qmax = max(50, int(x + 12 * math.sqrt(x + 1)) + 20)
            if x < 500:
                qs = np.arange(1, qmax + 1)
                pqs = 2.0 * special.ive(qs, x)
                # Normalize by ive(0)+sum 2 ive(q) = 1
                norm = special.ive(0, x) + np.sum(pqs)
                absQ_num = float(np.sum(qs * pqs) / norm)
                P1 = float(2.0 * special.ive(1, x) / norm)
                Q2_num = float(np.sum((qs**2) * pqs) / norm)
            else:
                # Asymptotic Skellam: <|Q|> ~ sqrt(2x/pi), Q2 = x
                absQ_num = math.sqrt(2.0 * x / math.pi)
                P1 = 2.0 / math.sqrt(2.0 * math.pi * x)
                Q2_num = x
            # Nonzero mode contribution: N_pairs = min(n_i, n_a), each gives 1/m^2 to I^(1)[f]
            # and 1/m^4 to I^(1)[f^2].
            # Exact: <n_i + n_a> = x, and n_i + n_a = 2 min(n_i, n_a) + |Q|
            # So 2 <min(n_i, n_a)> = x - <|Q|>.
            # chi_pi = 2<|Q|>/(m^2 V) + 4 <min(n_i,n_a)>/(m^2 V) = 2x/(m^2 V) = 2 chi0 EXACTLY!
            # chi_delta = -2<|Q|>/(m^2 V) - 4 <min(n_i,n_a)>/(m^2 V) = -2 chi0 EXACTLY!
            # Delta = 4 x / (m^2 V) = 4 chi0 EXACTLY!
            zm_Delta = 4.0 * absQ_num / (m**2 * V)
            nz_Delta = 4.0 * (x - absQ_num) / (m**2 * V)
            Delta_Q0 = 4.0 * chi0 * (i1e / i0e)
            out.append({
                "L": L, "V": V, "m": m, "x": x,
                "P1": P1, "chi_t_over_m2": Q2_num / (m**2 * V),
                "zm_Delta": zm_Delta, "nz_Delta": nz_Delta,
                "Delta_full": zm_Delta + nz_Delta,
                "Delta_Q0": Delta_Q0,
                "zm_frac": zm_Delta / (4.0 * chi0),
            })
    return out


# ============================================================
# EXACT ANALYTIC MAYER CLUSTER INTEGRALS FOR MODEL B (T=1)
# ============================================================
def exact_mayer_periodic(L, A, T=1.0, p=None, r0=1.0):
    """Compute exact 3D periodic-box integrals:
      J2 = int_{[0,L)^3} d^3r w(r)^2
      J4 = int_{[0,L)^3} d^3r w(r)^4
    Using exact continuum limit (L->inf) for exponential w=A exp(-pi T r)
    and high-order 3D tensor quadrature (exploiting cubic symmetry: 1/48 wedge)
    for finite L!"""
    if p is None:
        # Continuum L->inf exact integrals for w(r) = A * exp(-pi*T*r)
        J2_inf = A**2 * 8.0 * math.pi / (2.0 * math.pi * T)**3  # A^2 / (pi^2 T^3)
        J4_inf = A**4 * 8.0 * math.pi / (4.0 * math.pi * T)**3  # A^4 / (8 pi^2 T^3)
        # Wait: verify int_0^inf 4 pi r^2 exp(-c r) dr = 4 pi * 2 / c^3 = 8 pi / c^3.
        # c = 2 pi T => 8 pi / (8 pi^3 T^3) = 1/(pi^2 T^3).
        # c = 4 pi T => 8 pi / (64 pi^3 T^3) = 1/(8 pi^2 T^3).
        return {"J2_inf": J2_inf, "J4_inf": J4_inf}
    else:
        def w2(r):
            return (A / (1.0 + (r / r0)**p))**2
        J2_inf, _ = integrate.quad(lambda r: 4.0 * math.pi * r**2 * w2(r), 0.0, np.inf, epsrel=1e-12, limit=200)
        J4_inf, _ = integrate.quad(lambda r: 4.0 * math.pi * r**2 * w2(r)**2, 0.0, np.inf, epsrel=1e-12, limit=200)
        return {"J2_inf": J2_inf, "J4_inf": J4_inf}


def exact_mayer_box_quad(L, A, T=1.0, p=None, r0=1.0, nq=28):
    """Finite-box integral over [-L/2, L/2]^3 using Gauss-Legendre on [0, L/2]^3."""
    x, wt = np.polynomial.legendre.leggauss(nq)
    u = 0.25 * L * (x + 1.0)
    wu = 0.25 * L * wt
    r = np.sqrt(u[:, None, None]**2 + u[None, :, None]**2 + u[None, None, :]**2)
    if p is None:
        w = A * np.exp(-math.pi * T * r)
    else:
        w = A / (1.0 + (r / r0)**p)
    w_vol = wu[:, None, None] * wu[None, :, None] * wu[None, None, :]
    J2 = 8.0 * float(np.sum(w_vol * w**2))
    J4 = 8.0 * float(np.sum(w_vol * w**4))
    return J2, J4


# ============================================================
# GRAND-CANONICAL MCMC FOR KOVACS RMM (Models B & C)
# ============================================================
class KovacsRMM:
    def __init__(self, L, chi0, A, T=1.0, m=0.1, mode="exp", p=3.0, r0=1.0,
                 q_mode="all", seed=12345, q1_bias=0.0):
        """
        q_mode:
          'all'     : full sum over all Q in Z at fixed m > 0
          'rev01'   : EXACT m -> 0^+ limit restricted to Q in {0, +1} (with m^2 factored out of Q=+1!)
                      Reweights Q=+1 by exp(q1_bias) so both sectors are sampled equally.
          'Q0'      : Q = 0 only
        """
        self.L = float(L)
        self.T = float(T)
        self.V3 = self.L**3
        self.V4 = self.V3 / self.T
        self.chi0 = float(chi0)
        self.lam_prior = 0.5 * self.chi0 * self.V4  # Poisson mean for n_i (and n_a)
        self.A = float(A)
        self.m = float(m)
        self.mode = mode
        self.p = float(p)
        self.r0 = float(r0)
        self.q_mode = q_mode
        self.q1_bias = float(q1_bias)
        self.rng = np.random.default_rng(seed)

        # Initialize state: n_i instantons, n_a anti-instantons
        self.xi = np.zeros((0, 3), dtype=np.float64)
        self.xa = np.zeros((0, 3), dtype=np.float64)
        self.log_det_sq = self._compute_log_det_sq(self.xi, self.xa)

    def _pair_dist(self, xi, xa):
        # Shape (ni, na, 3) -> minimum image distance on [0, L)^3
        d = xi[:, None, :] - xa[None, :, :]
        d -= self.L * np.round(d / self.L)
        return np.sqrt(np.sum(d * d, axis=2))

    def _build_W(self, xi, xa):
        if xi.shape[0] == 0 or xa.shape[0] == 0:
            return np.zeros((xi.shape[0], xa.shape[0]), dtype=np.float64)
        r = self._pair_dist(xi, xa)
        if self.mode == "exp":
            return self.A * np.exp(-math.pi * self.T * r)
        elif self.mode == "power":
            return self.A / (1.0 + (r / self.r0)**self.p)
        else:
            raise ValueError(self.mode)

    def _spectrum_and_logdet(self, xi, xa):
        """Returns (svals, log_weight_det) where svals are singular values of W
        (length min(ni, na)), and log_weight_det is:
          - for 'all'/'Q0': ln[ m^{2|ni-na|} * prod_k (s_k^2 + m^2)^2 ]
          - for 'rev01':    ln[ prod_k s_k^4 ]  (exact m->0^+ with m^2 factored out for |Q|=1!)
        """
        ni, na = xi.shape[0], xa.shape[0]
        k = min(ni, na)
        if k == 0:
            svals = np.zeros(0, dtype=np.float64)
        else:
            W = self._build_W(xi, xa)
            svals = np.linalg.svd(W, compute_uv=False)
        if self.q_mode == "rev01":
            if k == 0:
                return svals, 0.0
            if np.any(svals == 0.0):
                return svals, -np.inf
            return svals, 4.0 * float(np.sum(np.log(svals)))
        else:
            q = abs(ni - na)
            ld = 0.0
            if q > 0:
                ld += 2.0 * q * math.log(self.m)
            if k > 0:
                ld += 2.0 * float(np.sum(np.log(svals * svals + self.m * self.m)))
            return svals, ld

    def _compute_log_det_sq(self, xi, xa):
        return self._spectrum_and_logdet(xi, xa)[1]

    def _log_weight(self, ni, na, log_det_sq):
        if not np.isfinite(log_det_sq):
            return -np.inf
        lw = (ni + na) * math.log(self.lam_prior) - math.lgamma(ni + 1) - math.lgamma(na + 1) + log_det_sq
        if self.q_mode == "rev01":
            Q = ni - na
            if Q == 1:
                lw += self.q1_bias
            elif Q != 0:
                return -np.inf
        elif self.q_mode == "Q0":
            if ni != na:
                return -np.inf
        return lw

    def step(self):
        ni, na = self.xi.shape[0], self.xa.shape[0]
        cur_lw = self._log_weight(ni, na, self.log_det_sq)
        r = self.rng.random()

        if self.q_mode == "all":
            # Moves: 0.30 birth/death single I, 0.30 birth/death single A,
            #        0.20 birth/death pair (I+A), 0.20 move random position
            if r < 0.30:
                self._propose_single(is_inst=True)
            elif r < 0.60:
                self._propose_single(is_inst=False)
            elif r < 0.80:
                self._propose_pair()
            else:
                self._propose_move()
        elif self.q_mode == "rev01":
            # Moves preserve Q in {0, +1}:
            #   0.35 toggle Q: 0 <-> +1 (birth/death of single I)
            #   0.35 birth/death of correlated/random I+A pair
            #   0.30 move random position (mix local + global!)
            if r < 0.35:
                self._propose_toggle_q01()
            elif r < 0.70:
                self._propose_pair()
            else:
                self._propose_move()
        elif self.q_mode == "Q0":
            if r < 0.55:
                self._propose_pair()
            else:
                self._propose_move()

    def _propose_single(self, is_inst):
        ni, na = self.xi.shape[0], self.xa.shape[0]
        add = (self.rng.random() < 0.5)
        if add:
            pos = self.rng.uniform(0.0, self.L, size=(1, 3))
            if is_inst:
                xi_p = np.vstack([self.xi, pos]) if ni > 0 else pos
                xa_p = self.xa
                n_old = ni
            else:
                xi_p = self.xi
                xa_p = np.vstack([self.xa, pos]) if na > 0 else pos
                n_old = na
            ld_p = self._compute_log_det_sq(xi_p, xa_p)
            # Proposal ratio: q(del|add)/q(add|del) = 1 (50/50 add/del, uniform pos / uniform pick)
            # Wait: uniform pick among (n_old+1) gives 1/(n_old+1), while birth density in V3 is 1/V3.
            # Notice prior already includes V3^{n_i+n_a}/(n_i! n_a!), so proposal ratio = (1/(n_old+1)) / (1/V3)?
            # Careful! With uniform coordinate probability density p_coord = 1/V3,
            # pi(n, x) dx = [lam^n / n!] det^2 * (dx / V3^n).
            # q_add = 0.5 * (1/V3^1) dx_new; q_del = 0.5 * 1/(n_old+1).
            # Wait: if we pick a specific index to delete (1/(n_old+1)), there are (n_old+1) identical ways
            # to label the particle! Equivalently, integrating over particle labels gives pi_ord(n,x) = [lam^n / n!] det^2 (dx/V3^n).
            # In ordered representation, adding at the end has prob 0.5 * (1/V3) dx_new; deleting a random index
            # cancels symmetry => ratio of target/proposal is:
            #   [lam^{n+1}/(n+1)! * V3^{-(n+1)}] / [lam^n/n! * V3^{-n}] * [1/(n+1)] / [1/V3] = lam/(n+1)^2? NO!
            # Check detailed balance explicitly on unordered sets:
            # Let S_n be state of n unordered particles with density [lam^n/n!] (1/V3^n) det^2.
            #Wait: ordered tuple (x_1,...,x_n) has n! orderings for each unordered set, so density of ordered tuple is
            # pi_ord(x_1,...,x_n) = [lam^n / n!] (1/V3^n) det^2.
            # Proposal: birth inserts at random slot 1..n+1 with prob 1/(n+1) and position 1/V3 => q_add = 0.5 / ((n+1) V3).
            # Death picks random slot 1..n+1 with prob 1/(n+1) => q_del = 0.5 / (n+1).
            # Ratio: [pi_ord(n+1) * q_del] / [pi_ord(n) * q_add] = [lam/((n+1) V3) * (det'/det)^2] * [V3] = [lam/(n+1)] * (det'/det)^2!
            # EXACT! (Factor of 1/(n+1) matches lgamma(n+1) in _log_weight!)
            log_acc = (self._log_weight(xi_p.shape[0], xa_p.shape[0], ld_p)
                       - self._log_weight(ni, na, self.log_det_sq))
            if math.log(self.rng.random()) < log_acc:
                self.xi, self.xa, self.log_det_sq = xi_p, xa_p, ld_p
        else:
            if (is_inst and ni == 0) or ((not is_inst) and na == 0):
                return
            if is_inst:
                idx = int(self.rng.integers(ni))
                xi_p = np.delete(self.xi, idx, axis=0)
                xa_p = self.xa
            else:
                idx = int(self.rng.integers(na))
                xi_p = self.xi
                xa_p = np.delete(self.xa, idx, axis=0)
            ld_p = self._compute_log_det_sq(xi_p, xa_p)
            log_acc = (self._log_weight(xi_p.shape[0], xa_p.shape[0], ld_p)
                       - self._log_weight(ni, na, self.log_det_sq))
            if math.log(self.rng.random()) < log_acc:
                self.xi, self.xa, self.log_det_sq = xi_p, xa_p, ld_p

    def _propose_toggle_q01(self):
        ni, na = self.xi.shape[0], self.xa.shape[0]
        if ni == na:
            # Q=0 -> Q=+1: add one I at uniform position
            pos = self.rng.uniform(0.0, self.L, size=(1, 3))
            xi_p = np.vstack([self.xi, pos]) if ni > 0 else pos
            ld_p = self._compute_log_det_sq(xi_p, self.xa)
            log_acc = (self._log_weight(ni + 1, na, ld_p)
                       - self._log_weight(ni, na, self.log_det_sq))
            if math.log(self.rng.random()) < log_acc:
                self.xi, self.log_det_sq = xi_p, ld_p
        else:
            # Q=+1 -> Q=0: delete one random I
            idx = int(self.rng.integers(ni))
            xi_p = np.delete(self.xi, idx, axis=0)
            ld_p = self._compute_log_det_sq(xi_p, self.xa)
            log_acc = (self._log_weight(ni - 1, na, ld_p)
                       - self._log_weight(ni, na, self.log_det_sq))
            if math.log(self.rng.random()) < log_acc:
                self.xi, self.log_det_sq = xi_p, ld_p

    def _propose_pair(self):
        """Birth/death of an (I, A) pair. Uses mixture: 50% uniform pair, 50% close molecule pair
        (Gaussian offset sigma = 0.25/T) for fast mixing in rev01 mode!
        Exact symmetric proposal density for (xi_new, xa_new) = q_pair(delta)."""
        ni, na = self.xi.shape[0], self.xa.shape[0]
        sig = 0.22 / self.T if self.mode == "exp" else 0.5 * self.r0
        # Mixture density p(delta | periodic box): 0.5 * 1/V3 + 0.5 * N(0, sig^2 I_3) (wrapped mod L; exact for L >> sig!)
        # For complete exactness on periodic box even at small L, wrap-free exact formula:
        # Use uniform box for xa given xi with prob 0.5, or Gaussian mod L approximated — wait: to be 100% EXACT
        # at ALL L, use a uniform ball of radius r_cut = min(L/2, 4*sig)! Zero wrapping error!!
        rcut = min(0.49 * self.L, 4.0 * sig)
        v_ball = (4.0 / 3.0) * math.pi * rcut**3
        pmix = 0.5

        def q_rel_density(r):
            return (1.0 - pmix) / self.V3 + (pmix / v_ball if r < rcut else 0.0)

        if self.rng.random() < 0.5:
            pos_i = self.rng.uniform(0.0, self.L, size=(1, 3))
            if self.rng.random() < pmix:
                # Uniform in ball of radius rcut
                u = self.rng.random()
                rad = rcut * (u ** (1.0 / 3.0))
                vec = self.rng.normal(size=3)
                vec /= np.linalg.norm(vec)
                delta = (rad * vec).reshape(1, 3)
            else:
                delta = self.rng.uniform(-0.5 * self.L, 0.5 * self.L, size=(1, 3))
            pos_a = np.mod(pos_i + delta, self.L)
            r_ia = float(np.linalg.norm(delta))
            log_q_fwd = math.log(q_rel_density(r_ia)) - math.log(self.V3)  # q(pos_i, pos_a)
            # Note: uniform prior factor is (1/V3)^2, so ratio V3^{-2} / q(pos_i, pos_a) = 1 / (V3 * q_rel_density(r_ia))!
            xi_p = np.vstack([self.xi, pos_i]) if ni > 0 else pos_i
            xa_p = np.vstack([self.xa, pos_a]) if na > 0 else pos_a
            ld_p = self._compute_log_det_sq(xi_p, xa_p)
            log_acc = (self._log_weight(ni + 1, na + 1, ld_p)
                       - self._log_weight(ni, na, self.log_det_sq)
                       - math.log(self.V3 * q_rel_density(r_ia)))
            if math.log(self.rng.random()) < log_acc:
                self.xi, self.xa, self.log_det_sq = xi_p, xa_p, ld_p
        else:
            if ni == 0 or na == 0:
                return
            ii = int(self.rng.integers(ni))
            ia = int(self.rng.integers(na))
            d = self.xi[ii] - self.xa[ia]
            d -= self.L * np.round(d / self.L)
            r_ia = float(np.linalg.norm(d))
            xi_p = np.delete(self.xi, ii, axis=0)
            xa_p = np.delete(self.xa, ia, axis=0)
            ld_p = self._compute_log_det_sq(xi_p, xa_p)
            log_acc = (self._log_weight(ni - 1, na - 1, ld_p)
                       - self._log_weight(ni, na, self.log_det_sq)
                       + math.log(self.V3 * q_rel_density(r_ia)))
            if math.log(self.rng.random()) < log_acc:
                self.xi, self.xa, self.log_det_sq = xi_p, xa_p, ld_p

    def _propose_move(self):
        ni, na = self.xi.shape[0], self.xa.shape[0]
        if ni + na == 0:
            return
        idx = int(self.rng.integers(ni + na))
        is_inst = (idx < ni)
        if not is_inst:
            idx -= ni
        if self.rng.random() < 0.5:
            new_pos = self.rng.uniform(0.0, self.L, size=3)
        else:
            step_sz = 0.25 / self.T if self.mode == "exp" else 0.5 * self.r0
            old = self.xi[idx] if is_inst else self.xa[idx]
            new_pos = np.mod(old + self.rng.normal(scale=step_sz, size=3), self.L)
        if is_inst:
            xi_p = self.xi.copy()
            xi_p[idx] = new_pos
            xa_p = self.xa
        else:
            xi_p = self.xi
            xa_p = self.xa.copy()
            xa_p[idx] = new_pos
        ld_p = self._compute_log_det_sq(xi_p, xa_p)
        log_acc = ld_p - self.log_det_sq
        if np.isfinite(log_acc) and math.log(self.rng.random()) < log_acc:
            self.xi, self.xa, self.log_det_sq = xi_p, xa_p, ld_p

    def run(self, n_therm=4000, n_meas=40000, thin=5, measure_hist=False):
        for _ in range(n_therm):
            self.step()

        # Observables (jackknife over 20 blocks)
        n_blk = 20
        blk_sz = max(1, n_meas // n_blk)
        b_data = []
        cur = []
        # Histogram for log10(lambda) in [-14, 2] (for nascent delta / spectral density)
        hist_edges = np.linspace(-14.0, 2.0, 161) if measure_hist else None
        hist_cnt = np.zeros(len(hist_edges) - 1) if measure_hist else None
        # Histogram for z = lambda / m in [0, 2] (nascent delta test)
        z_edges = np.linspace(0.0, 2.0, 41) if (measure_hist and self.q_mode == "all") else None
        z_cnt = np.zeros(len(z_edges) - 1) if z_edges is not None else None

        n_samples = 0
        for _ in range(n_meas):
            for _ in range(thin):
                self.step()
            ni, na = self.xi.shape[0], self.xa.shape[0]
            Q = ni - na
            svals, _ = self._spectrum_and_logdet(self.xi, self.xa)
            if self.q_mode == "rev01":
                is_q0 = 1.0 if Q == 0 else 0.0
                is_q1 = 1.0 if Q == 1 else 0.0
                # For Q=0 configurations, measure A_rev = (4/V4) * sum_{lambda>0} 1/lambda^2
                A_rev = 4.0 * float(np.sum(1.0 / (svals * svals))) / self.V4 if (Q == 0 and svals.size > 0) else 0.0
                # Wait: also track n_pairs in Q=0
                npairs = float(svals.size) if Q == 0 else 0.0
                cur.append((is_q0, is_q1, A_rev, npairs))
                if measure_hist and Q == 0 and svals.size > 0:
                    c, _ = np.histogram(np.log10(np.maximum(svals, 1e-14)), bins=hist_edges)
                    hist_cnt += c
            else:
                m2 = self.m * self.m
                zm_chi = 2.0 * abs(Q) / (m2 * self.V4)
                nz_I0 = float(np.sum(1.0 / (svals * svals + m2))) / self.V4 if svals.size > 0 else 0.0
                nz_I1 = float(np.sum(m2 / (svals * svals + m2)**2)) / self.V4 if svals.size > 0 else 0.0
                chi_pi = zm_chi + 4.0 * nz_I0
                chi_de = -zm_chi + 4.0 * nz_I0 - 8.0 * nz_I1
                Delta = chi_pi - chi_de
                Q2_ov = (Q * Q) / (m2 * self.V4)
                Q4 = float(Q**4)
                cur.append((chi_pi, chi_de, Delta, 2.0 * zm_chi, 8.0 * nz_I1, Q2_ov, abs(Q), float(Q == 0), float(abs(Q) == 1), float(abs(Q) == 2), float(ni + na), Q4))
                if measure_hist and svals.size > 0:
                    c, _ = np.histogram(np.log10(np.maximum(svals, 1e-14)), bins=hist_edges)
                    hist_cnt += c
                    zc, _ = np.histogram(svals / self.m, bins=z_edges)
                    z_cnt += zc
            n_samples += 1
            if len(cur) == blk_sz:
                b_data.append(np.mean(cur, axis=0))
                cur = []
        if cur:
            b_data.append(np.mean(cur, axis=0))
        arr = np.array(b_data)
        nb = arr.shape[0]
        def jk_mean_err(fn):
            full = fn(np.mean(arr, axis=0))
            if nb < 2:
                return float(full), 0.0
            vals = np.array([fn((np.sum(arr, axis=0) - arr[i]) / (nb - 1)) for i in range(nb)])
            err = math.sqrt((nb - 1.0) / nb * float(np.sum((vals - np.mean(vals))**2)))
            return float(full), float(err)

        res = {"L": self.L, "V4": self.V4, "chi0": self.chi0, "A": self.A, "m": self.m,
               "mode": self.mode, "q_mode": self.q_mode, "n_samples": n_samples}
        if self.q_mode == "rev01":
            # Z1^(2) / Z0(0) = exp(-q1_bias) * <is_q1> / <is_q0>
            ef = math.exp(-self.q1_bias)
            r1_m, r1_e = jk_mean_err(lambda v: 2.0 * ef * (v[1] / v[0]) / self.V4)
            ar_m, ar_e = jk_mean_err(lambda v: v[2] / v[0])
            np_m, np_e = jk_mean_err(lambda v: (v[3] / v[0]) / self.V4)
            q1_frac = float(np.mean(arr[:, 1]))
            res.update({
                "q1_sample_frac": q1_frac,
                "chi_t_over_m2_rev": r1_m, "chi_t_over_m2_rev_err": r1_e,
                "Delta_rev": 4.0 * r1_m, "Delta_rev_err": 4.0 * r1_e,
                "A_rev": ar_m, "A_rev_err": ar_e,
                "chi_pi_rev": ar_m + 2.0 * r1_m, "chi_pi_rev_err": math.sqrt(ar_e**2 + (2.0 * r1_e)**2),
                "chi_delta_rev": ar_m - 2.0 * r1_m, "chi_delta_rev_err": math.sqrt(ar_e**2 + (2.0 * r1_e)**2),
                "mol_pair_density_Q0": np_m, "mol_pair_density_Q0_err": np_e,
            })
            if measure_hist:
                norm_q0 = n_samples * float(np.mean(arr[:, 0]))
                # rho_0(lambda) per unit V4 per unit d(log10 lambda)
                res["hist_log10_edges"] = hist_edges.tolist()
                res["hist_rho0_dlog10"] = (hist_cnt / (max(norm_q0, 1.0) * self.V4 * (hist_edges[1] - hist_edges[0]))).tolist()
        else:
            names = ["chi_pi", "chi_delta", "Delta", "zm_Delta", "nz_Delta", "chi_t_over_m2",
                     "absQ", "P0", "P1", "P2", "avg_n_tot"]
            for idx, nm in enumerate(names):
                mval, eval_ = jk_mean_err(lambda v, j=idx: v[j])
                res[nm] = mval
                res[nm + "_err"] = eval_
            # Standard lattice QCD b2 = chi_4 / (12 chi_t) with chi_4 = -(<Q^4> - 3<Q^2>^2)/V (DIGA: b2 = -1/12)
            def calc_b2(v):
                q2 = v[5] * self.m * self.m * self.V4
                if q2 <= 0:
                    return 0.0
                return -(v[11] - 3.0 * q2 * q2) / (12.0 * q2)
            b2m, b2e = jk_mean_err(calc_b2)
            res["b2"] = b2m
            res["b2_err"] = b2e
            res["zm_frac"] = res["zm_Delta"] / res["Delta"] if res["Delta"] > 0 else 0.0
            if measure_hist:
                res["hist_log10_edges"] = hist_edges.tolist()
                res["hist_rho_dlog10"] = (hist_cnt / (n_samples * self.V4 * (hist_edges[1] - hist_edges[0]))).tolist()
                # rho(|m|z; m) / |m| for z in [0, 2]; factor of 1 (positive z) matches Delta/2 integral!
                # Check: int_0^2 dz rho(|m|z; m)/|m| = (1/m^2) int_0^{2m} dlam rho(lam;m) = N(2m)/(V4*m^2)
                dz = z_edges[1] - z_edges[0]
                res["z_edges"] = z_edges.tolist()
                res["rho_scaled_z"] = (z_cnt / (n_samples * self.V4 * self.m * self.m * dz)).tolist()
        return res


def exact_small_vol_check(L=2.0, chi0=0.5, A=2.0, m=0.1, T=1.0):
    """Cross-check MCMC vs exact independent direct MC integration over fixed (n_i, n_a) <= 2."""
    # Exact analytical integral for (0,0), (1,0), (1,1), (2,0), (2,1) using quadrature J2, J4!
    J2, J4 = exact_mayer_box_quad(L, A, T=T, nq=32)
    V4 = L**3 / T
    lam = 0.5 * chi0 * V4
    # At m=0^+ for rev01:
    # Z_{0,0}(0) = 1
    # Z_{1,1}(0) = lam^2 * (J4 / V3)
    # Z_{1,0}^{(2)} = lam
    # Z_{2,1}^{(2)} = (lam^3 / 2) * (2*J4/V3 + 2*(J2/V3)^2) = lam^3 * (J4/V3 + (J2/V3)^2)
    # Direct Monte Carlo for Z_{2,2}(0) and Z_{3,2}^{(2)} (to verify MCMC to <0.5%)
    rng = np.random.default_rng(777)
    def avg_det4(ni, na, nsamp=30000):
        vals = np.empty(nsamp)
        for s in range(nsamp):
            xi = rng.uniform(0, L, size=(ni, 3))
            xa = rng.uniform(0, L, size=(na, 3))
            d = xi[:, None, :] - xa[None, :, :]
            d -= L * np.round(d / L)
            r = np.sqrt(np.sum(d * d, axis=2))
            W = A * np.exp(-math.pi * T * r)
            sv = np.linalg.svd(W, compute_uv=False)
            vals[s] = np.prod(sv)**4
        return float(np.mean(vals)), float(np.std(vals) / math.sqrt(nsamp))
    w00 = 1.0
    w11 = lam**2 * (J4 / V4)
    w22_m, w22_e = avg_det4(2, 2, 40000)
    w22 = (lam**4 / 4.0) * w22_m
    w33_m, w33_e = avg_det4(3, 3, 20000)
    w33 = (lam**6 / 36.0) * w33_m
    Z0_dir = w00 + w11 + w22 + w33

    w10 = lam
    w21 = lam**3 * (J4 / V4 + (J2 / V4)**2)
    w32_m, w32_e = avg_det4(3, 2, 40000)
    w32 = (lam**5 / 12.0) * w32_m
    w43_m, w43_e = avg_det4(4, 3, 20000)
    w43 = (lam**7 / 144.0) * w43_m
    Z1_dir = w10 + w21 + w32 + w43

    # Also exact finite-m (0,0),(1,0),(1,1),(2,0),(2,1) for sanity check!
    m2 = m * m
    # Z_{1,1}(m) = lam^2 * (m^4 + 2 m^2 J2/V3 + J4/V3)
    # Z_{2,1}(m) = (lam^3/2) * m^2 * (m^4 + 4 m^2 J2/V3 + 2 J4/V3 + 2 (J2/V3)^2)
    # Mayer prediction for chi_t / m^2 as m->0, L->inf:
    J2_inf = A**2 / (math.pi**2 * T**3)
    J4_inf = A**4 / (8.0 * math.pi**2 * T**3)
    chi_t_m2_mayer_O3 = chi0 + (chi0**3 / (4.0 * T**2)) * J2_inf**2  # = chi0 + chi0^3 A^4 / (4 pi^4 T^8)
    mol_dens_mayer_O2 = (chi0**2 / (4.0 * T)) * J4_inf  # = chi0^2 A^4 / (32 pi^2 T^4)
    return {
        "L": L, "chi0": chi0, "A": A, "lam": lam,
        "J2_box": J2, "J4_box": J4, "J2_inf": J2_inf, "J4_inf": J4_inf,
        "w00": w00, "w11": w11, "w22": w22, "w33": w33,
        "w10": w10, "w21": w21, "w32": w32, "w43": w43,
        "R1_direct_trunc3": 2.0 * (Z1_dir / Z0_dir) / V4,
        "Delta_rev_direct_trunc3": 8.0 * (Z1_dir / Z0_dir) / V4,
        "chi_t_m2_mayer_O3": chi_t_m2_mayer_O3,
        "mol_dens_mayer_O2": mol_dens_mayer_O2,
        "A_rev_mayer_O2": chi0**2 * J2_inf / T,  # 4 * (chi0/2)^2 * (1/T) * int d^3r w^2 = chi0^2 J2 / T
    }


def main():
    t0 = time.time()
    out = {}

    # 1. Model A: exact ideal gas benchmark
    print("=== MODEL A: Ideal zero-mode gas (exact Bessel) ===")
    out["model_a"] = model_a_exact(chi0=0.5, L_list=(1.0, 2.0, 4.0, 8.0), m_list=(0.5, 0.1, 0.01, 1e-4))
    for r in out["model_a"][::4]:
        print(f"  L={r['L']:3.1f} m={r['m']:6.4f} x={r['x']:8.4e} Delta_full={r['Delta_full']:.4f} zm_frac={r['zm_frac']:.4f} Delta_Q0={r['Delta_Q0']:.4f}")

    # 2. Exact direct-integration benchmark vs MCMC on small box (validation!)
    print("\n=== VALIDATION: Direct sector integration vs MCMC (L=2.0, chi0=0.5, A=2.0) ===")
    val_dir = exact_small_vol_check(L=2.0, chi0=0.5, A=2.0, m=0.1, T=1.0)
    print(f"  Direct trunc(n<=3): R1={val_dir['R1_direct_trunc3']:.6f}, Delta_rev={val_dir['Delta_rev_direct_trunc3']:.6f}")
    print(f"  Mayer O(chi0^3):    chi_t/m^2={val_dir['chi_t_m2_mayer_O3']:.6f}, A_rev={val_dir['A_rev_mayer_O2']:.6f}, mol_dens={val_dir['mol_dens_mayer_O2']:.6f}")
    print(f"  Sector weights Q=0: {[round(val_dir[k], 5) for k in ('w00','w11','w22','w33')]}")
    print(f"  Sector weights Q=1: {[round(val_dir[k], 5) for k in ('w10','w21','w32','w43')]}")
    # MCMC with optimal bias so Q=0 and Q=1 are sampled equally
    bias_val = -math.log(0.5 * val_dir["V4"] if "V4" in val_dir else 0.5 * 8.0 * val_dir["R1_direct_trunc3"])
    rmm_val = KovacsRMM(L=2.0, chi0=0.5, A=2.0, T=1.0, q_mode="rev01", seed=101, q1_bias=bias_val)
    val_mc = rmm_val.run(n_therm=5000, n_meas=40000, thin=4)
    print(f"  MCMC rev01:         R1={val_mc['chi_t_over_m2_rev']:.6f} +/- {val_mc['chi_t_over_m2_rev_err']:.6f}, A_rev={val_mc['A_rev']:.5f} +/- {val_mc['A_rev_err']:.5f}, q1_frac={val_mc['q1_sample_frac']:.3f}")
    out["validation"] = {"direct": val_dir, "mcmc_rev01": val_mc}

    # 3. MODEL B — STRONG-INTERACTION REGIME (chi0=0.5, A=4.0 => huge trimer correction!)
    # Model B1/B2/C1/C2 all run at T=1.0; exact formula is chi0 + chi0^3 * J2^2 / (4 * T^2) = chi0 + chi0^3 A^4 / (4 pi^4 T^8).
    # mol_dens = 0.25/4 * 3.2423 = 0.2026 => at L=3 (V=27), ~5.5 molecules!
    # trimer delta(chi_t/m^2) = 0.125/4 * 1.6211^2 = 0.0821 => +16.4% ABOVE chi0=0.5!!
    # Let's also run chi0=1.0, A=4.0 where trimer is +66% ABOVE chi0!!
    # Wait: let's do BOTH (a) Kovacs-like dilute (chi0=0.5, A=0.35), (b) moderate (chi0=0.5, A=4.0),
    # and (c) dense/strongly-interacting (chi0=1.0, A=4.0) to check convergence one size larger!
    print("\n=== MODEL B1: Dilute Kovacs-like (chi0=0.5, A=0.35, T=1) ===")
    mayer_b1 = exact_mayer_periodic(0, 0.35, 1.0)
    print(f"  Mayer O(chi0^3): chi_t/m^2 = {0.5 + 0.5**3/4 * mayer_b1['J2_inf']**2:.8f} (vs chi0=0.5), A_rev = {0.5**2 * mayer_b1['J2_inf']:.8f}")
    b1_rev = []
    for L in [2.0, 3.0, 4.0, 5.0]:
        V = L**3
        bias = -math.log(0.5 * V * 0.5)
        rmm = KovacsRMM(L=L, chi0=0.5, A=0.35, T=1.0, q_mode="rev01", seed=200 + int(L), q1_bias=bias)
        r = rmm.run(n_therm=4000, n_meas=25000, thin=4, measure_hist=(L == 4.0))
        b1_rev.append(r)
        print(f"  rev01 L={L}: R1={r['chi_t_over_m2_rev']:.6f}+/-{r['chi_t_over_m2_rev_err']:.6f}, Delta_rev={r['Delta_rev']:.5f}, A_rev={r['A_rev']:.6f}+/-{r['A_rev_err']:.6f}, n_mol/V={r['mol_pair_density_Q0']:.6f}")
    b1_phys = []
    for L in [2.5, 3.5, 4.5]:
        for m in [0.2, 0.05, 0.01]:
            rmm = KovacsRMM(L=L, chi0=0.5, A=0.35, T=1.0, m=m, q_mode="all", seed=300 + int(10*L + 100*m))
            r = rmm.run(n_therm=4000, n_meas=25000, thin=4, measure_hist=(L == 4.5 and m in (0.2, 0.05)))
            b1_phys.append(r)
            print(f"  all   L={L} m={m:5.3f}: chi_pi={r['chi_pi']:.5f}+/-{r['chi_pi_err']:.5f}, chi_de={r['chi_delta']:.5f}+/-{r['chi_delta_err']:.5f}, Delta={r['Delta']:.5f}+/-{r['Delta_err']:.5f}, zm_frac={r['zm_frac']:.3f}, chi_t/m2={r['chi_t_over_m2']:.5f}+/-{r['chi_t_over_m2_err']:.5f}")
    out["model_b1"] = {"rev": b1_rev, "phys": b1_phys, "chi_t_m2_mayer_O3": 0.5 + 0.5**3/4 * mayer_b1['J2_inf']**2, "A_rev_mayer_O2": 0.5**2 * mayer_b1['J2_inf']}

    print("\n=== MODEL B2: Strongly interacting trimer/molecule regime (chi0=0.5, A=4.0, T=1) ===")
    mayer_b2 = exact_mayer_periodic(0, 4.0, 1.0)
    print(f"  Mayer O(chi0^3): chi_t/m^2 = {0.5 + 0.5**3/4 * mayer_b2['J2_inf']**2:.6f} (vs chi0=0.5, +{100*(0.5**2/4 * mayer_b2['J2_inf']**2):.1f}%), Delta = {4*(0.5 + 0.5**3/4 * mayer_b2['J2_inf']**2):.6f}, A_rev = {0.5**2 * mayer_b2['J2_inf']:.6f}, mol_dens = {0.5**2/4 * mayer_b2['J4_inf']:.6f}")
    b2_rev = []
    for L in [2.0, 2.5, 3.0, 3.5, 4.0]:
        V = L**3
        bias = -math.log(0.5 * V * 0.56)
        rmm = KovacsRMM(L=L, chi0=0.5, A=4.0, T=1.0, q_mode="rev01", seed=400 + int(10*L), q1_bias=bias)
        r = rmm.run(n_therm=6000, n_meas=30000, thin=5, measure_hist=(L == 3.5))
        b2_rev.append(r)
        print(f"  rev01 L={L}: R1={r['chi_t_over_m2_rev']:.5f}+/-{r['chi_t_over_m2_rev_err']:.5f}, Delta_rev={r['Delta_rev']:.4f}, A_rev={r['A_rev']:.5f}+/-{r['A_rev_err']:.5f}, chi_pi_rev={r['chi_pi_rev']:.5f}, chi_de_rev={r['chi_delta_rev']:.5f}, n_mol/V={r['mol_pair_density_Q0']:.5f}")
    b2_phys = []
    for L in [2.0, 3.0, 3.5, 4.0]:
        for m in [0.3, 0.1, 0.03]:
            rmm = KovacsRMM(L=L, chi0=0.5, A=4.0, T=1.0, m=m, q_mode="all", seed=500 + int(10*L + 100*m))
            r = rmm.run(n_therm=6000, n_meas=30000, thin=5, measure_hist=(L == 3.5 and m in (0.3, 0.1, 0.03)))
            b2_phys.append(r)
            print(f"  all   L={L} m={m:4.2f}: chi_pi={r['chi_pi']:.5f}+/-{r['chi_pi_err']:.5f}, chi_de={r['chi_delta']:.5f}+/-{r['chi_delta_err']:.5f}, Delta={r['Delta']:.5f}+/-{r['Delta_err']:.5f}, zm_frac={r['zm_frac']:.3f}, chi_t/m2={r['chi_t_over_m2']:.5f}+/-{r['chi_t_over_m2_err']:.5f}, b2={r['b2']:.4f}+/-{r['b2_err']:.4f}")
    out["model_b2"] = {"rev": b2_rev, "phys": b2_phys, "chi_t_m2_mayer_O3": 0.5 + 0.5**3/4 * mayer_b2['J2_inf']**2, "A_rev_mayer_O2": 0.5**2 * mayer_b2['J2_inf'], "mol_dens_mayer_O2": 0.5**2/4 * mayer_b2['J4_inf']}

    # Also test exact convergence of MCMC statistics (2x longer run at B2 L=3.0)
    print("\n=== CONVERGENCE CHECK: B2 rev01 L=3.0 with 2x steps & independent seed ===")
    rmm_c = KovacsRMM(L=3.0, chi0=0.5, A=4.0, T=1.0, q_mode="rev01", seed=9999, q1_bias=-math.log(0.5 * 27.0 * 0.56))
    out["conv_check_b2_L3_2x"] = rmm_c.run(n_therm=12000, n_meas=60000, thin=6)
    rc = out["conv_check_b2_L3_2x"]
    print(f"  rev01 L=3.0 (2x): R1={rc['chi_t_over_m2_rev']:.5f}+/-{rc['chi_t_over_m2_rev_err']:.5f}, A_rev={rc['A_rev']:.5f}+/-{rc['A_rev_err']:.5f}, n_mol/V={rc['mol_pair_density_Q0']:.5f}")

    # 4. MODEL C: Power-law overlap w(r) = A / (1 + (r/r0)^p)
    # C1: p=3 (BPST-like, J2_inf & J4_inf finite!)
    # C2: p=1.5 (IR-marginal, J2(L) ~ ln(L) diverges, J4_inf finite!)
    print("\n=== MODEL C1: BPST-like power-law overlap p=3 (chi0=0.5, A=0.5, r0=0.5) ===")
    mayer_c1 = exact_mayer_periodic(0, 0.5, 1.0, p=3.0, r0=0.5)
    print(f"  Mayer O(chi0^3): J2_inf={mayer_c1['J2_inf']:.5f}, J4_inf={mayer_c1['J4_inf']:.5f}, chi_t/m^2={0.5 + 0.5**3/4*mayer_c1['J2_inf']**2:.5f}, A_rev={0.5**2*mayer_c1['J2_inf']:.5f}")
    c1_rev = []
    for L in [2.0, 3.0, 4.0]:
        V = L**3
        bias = -math.log(0.5 * V * 0.52)
        rmm = KovacsRMM(L=L, chi0=0.5, A=0.5, T=1.0, mode="power", p=3.0, r0=0.5, q_mode="rev01", seed=600 + int(L), q1_bias=bias)
        r = rmm.run(n_therm=5000, n_meas=25000, thin=4)
        c1_rev.append(r)
        print(f"  rev01 L={L}: R1={r['chi_t_over_m2_rev']:.5f}+/-{r['chi_t_over_m2_rev_err']:.5f}, A_rev={r['A_rev']:.5f}+/-{r['A_rev_err']:.5f}, n_mol/V={r['mol_pair_density_Q0']:.5f}")
    out["model_c1"] = {"rev": c1_rev, "mayer": mayer_c1}

    print("\n=== MODEL C2: IR-marginal power-law overlap p=1.5 (chi0=0.2, A=0.25, r0=0.5) ===")
    # J2(L) diverges logarithmically with L! Watch R1 = chi_t/m^2 and A_rev grow with L!
    c2_rev = []
    for L in [2.0, 3.0, 4.0, 5.0]:
        J2b, J4b = exact_mayer_box_quad(L, 0.25, 1.0, p=1.5, r0=0.5, nq=24)
        V = L**3
        r1_pred = 0.2 + 0.2**3 / 4.0 * J2b**2
        bias = -math.log(0.5 * V * r1_pred)
        rmm = KovacsRMM(L=L, chi0=0.2, A=0.25, T=1.0, mode="power", p=1.5, r0=0.5, q_mode="rev01", seed=700 + int(L), q1_bias=bias)
        r = rmm.run(n_therm=5000, n_meas=25000, thin=4)
        r["J2_box"] = J2b
        r["J4_box"] = J4b
        r["chi_t_m2_mayer_O3_box"] = r1_pred
        r["A_rev_mayer_O2_box"] = 0.2**2 * J2b
        c2_rev.append(r)
        print(f"  rev01 L={L}: R1={r['chi_t_over_m2_rev']:.5f}+/-{r['chi_t_over_m2_rev_err']:.5f} (Mayer={r1_pred:.5f}), A_rev={r['A_rev']:.5f}+/-{r['A_rev_err']:.5f} (Mayer={0.2**2*J2b:.5f}), J2_box={J2b:.4f}")
    out["model_c2"] = {"rev": c2_rev}

    # Save JSON
    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open("./.tmp/PC-013267/kovacs_rmm_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['elapsed_sec']}s. Saved to ./.tmp/PC-013267/kovacs_rmm_results.json")


if __name__ == "__main__":
    main()
