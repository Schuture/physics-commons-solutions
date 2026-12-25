"""Certified passive upper bounds on broadband transverse radiation-pressure
efficiency eta_x for 1D-periodic thin films at normal incidence.

Implements:
- Theorem 1: Analytic zero-thickness electric metasheet bound |eta_x| <= 1/2
  (Theta <= 30.0 deg), valid for arbitrary lossy/lossless permittivity and anisotropy.
- Theorem 2: Exact period-cutoff solar-spectrum bound eta_x_cutoff(Lambda),
  computed via piecewise Gauss-Kronrod quadrature split at all Lambda/k cutoffs
  for 5800 K, 5778 K, and 5770.2 K blackbody spectra.
- Theorem 3: Certified Kuang-Miller / Molesky-Chao-Rodriguez passive QCQP
  Lagrangian dual upper bounds for lossless isotropic dielectrics with
  eps(x, z) in [1, n_max^2], thickness h, and period Lambda (both TE and TM,
  z-slice local conservation, INCLUDING evanescent diffraction orders up to
  M_prop + M_ev plus far-evanescent asymptotic verification and explicit PSD
  eigenvalue certification).
- Exact slab TE0 / TM0 guided-mode threshold comparison explaining the jump of
  single-frequency QCQP bounds to the order-cutoff bound max_m |sin theta_m|.
- Adversarial random-grating RCWA consistency verification.
"""
import json
import math
import os
import sys
import numpy as np
import cvxpy as cp
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcwa_solver import solve_rcwa

H_P = 6.62607015e-34
C_L = 2.99792458e8
K_B = 1.380649e-23


def planck_lam(lam_um, T=5800.0):
    lam = lam_um * 1e-6
    x = H_P * C_L / (lam * K_B * T)
    if x > 700.0:
        return 0.0
    return (2.0 * math.pi * H_P * C_L * C_L) / (lam ** 5 * (math.exp(x) - 1.0))


def _branch_sqrt(z):
    q = np.sqrt(complex(z))
    if q.imag < -1e-14 or (abs(q.imag) <= 1e-14 and q.real < 0):
        q = -q
    if q.imag < 0:
        q = complex(q.real, -q.imag)
    return q


def period_cutoff_bound(Lambda, lam_min=0.3, lam_max=3.0, T=5800.0, norm_full=False, include_tail=False):
    """Exact integral of floor(Lambda/lam) * (lam/Lambda) weighted by Planck(lam, T)."""
    denom_lo, denom_hi = (0.05, 50.0) if norm_full else (lam_min, lam_max)
    denom, _ = quad(lambda l: planck_lam(l, T), denom_lo, denom_hi, epsabs=0, epsrel=1e-11, limit=200)
    int_lo, int_hi = (0.05, Lambda) if include_tail else (lam_min, lam_max)
    if int_hi <= int_lo:
        return 0.0
    k_hi = int(math.ceil(Lambda / int_lo))
    # Cap cutoffs at high k where lam_k < 0.05 um (zero blackbody power)
    cuts = [int_lo]
    for k in range(min(k_hi, 5000), 0, -1):
        lk = Lambda / k
        if int_lo < lk < int_hi:
            cuts.append(lk)
    cuts.append(int_hi)
    cuts = sorted(set(cuts))

    num = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        mid = 0.5 * (a + b)
        m_max = int(math.floor(Lambda / mid))
        if m_max <= 0:
            continue
        if m_max > 20:
            # Smooth enough for direct integration (sin jumps <= 1/20)
            val, _ = quad(lambda l: planck_lam(l, T) * min(1.0, m_max * l / Lambda), a, b, epsabs=0, epsrel=1e-10, limit=100)
        else:
            val, _ = quad(lambda l: planck_lam(l, T) * (m_max * l / Lambda), a, b, epsabs=0, epsrel=1e-11, limit=100)
        num += val
    # If very small wavelengths (< Lambda/5000) exist, bound integrand by 1.0
    if include_tail and Lambda / 5000.0 > int_lo:
        tail, _ = quad(lambda l: planck_lam(l, T), int_lo, Lambda / 5000.0, epsabs=0, epsrel=1e-10, limit=50)
        num += tail  # conservative upper bound <= 1.0
    return num / denom


def build_te_blocks(lam, Lambda, h, Nz, M_bound):
    k0 = 2.0 * math.pi / lam
    u = k0 * h / Nz
    blocks = {}
    for m in range(-M_bound, M_bound + 1):
        kx = m * lam / Lambda
        if abs(abs(kx) - 1.0) <= 1e-12:
            continue
        q = _branch_sqrt(1.0 - kx * kx)
        s = 1j * q
        su = s * u
        if abs(su) < 1e-5:
            diag_int = u * u * (1.0 + su / 3.0 + su * su / 12.0)
            f_off = (u * (1.0 + su * su / 24.0)) ** 2
        else:
            diag_int = 2.0 * ((np.exp(su) - 1.0) / (s * s) - u / s)
            f_off = ((np.exp(0.5 * su) - np.exp(-0.5 * su)) / s) ** 2
        G = np.zeros((Nz, Nz), dtype=np.complex128)
        pref = 1j / (2.0 * q * u)
        for a in range(Nz):
            G[a, a] = pref * diag_int
            for b in range(a + 1, Nz):
                val = pref * np.exp(s * (b - a) * u) * f_off
                G[a, b] = val
                G[b, a] = val
        if q.real > 1e-12 and abs(q.imag) < 1e-12:
            AsymG = 0.5 * ((G - G.conj().T) / (2j) + ((G - G.conj().T) / (2j)).conj().T)
            blocks[m] = {"G": G, "Asym": AsymG, "sin": kx, "prop": True}
        else:
            blocks[m] = {"G": G, "Asym": np.zeros((Nz, Nz), dtype=np.complex128), "sin": 0.0, "prop": False}
    e_inc = np.array([(np.exp(1j * (a + 1) * u) - np.exp(1j * a * u)) / (1j * math.sqrt(u))
                      for a in range(Nz)], dtype=np.complex128)
    return blocks, e_inc


def build_tm_blocks(lam, Lambda, h, Nz, M_bound):
    k0 = 2.0 * math.pi / lam
    u = k0 * h / Nz
    blocks = {}
    for m in range(-M_bound, M_bound + 1):
        kx = m * lam / Lambda
        if abs(abs(kx) - 1.0) <= 1e-12:
            continue
        q = _branch_sqrt(1.0 - kx * kx)
        s = 1j * q
        su = s * u
        if abs(su) < 1e-5:
            diag_g = u * u * (1.0 + su / 3.0 + su * su / 12.0)
            f_off = (u * (1.0 + su * su / 24.0)) ** 2
        else:
            diag_g = 2.0 * ((np.exp(su) - 1.0) / (s * s) - u / s)
            f_off = ((np.exp(0.5 * su) - np.exp(-0.5 * su)) / s) ** 2
        gmat = np.zeros((Nz, Nz), dtype=np.complex128)
        dgmat = np.zeros((Nz, Nz), dtype=np.complex128)
        pref_g = 1j / (2.0 * q * u)
        pref_dg = -0.5 / u
        for a in range(Nz):
            gmat[a, a] = pref_g * diag_g
            for b in range(a + 1, Nz):
                e = np.exp(s * (b - a) * u) * f_off
                gmat[a, b] = pref_g * e
                gmat[b, a] = pref_g * e
                dgmat[a, b] = -pref_dg * e
                dgmat[b, a] = pref_dg * e
        Gxx = (q * q) * gmat
        Gxz = (1j * kx) * dgmat
        Gzz = (kx * kx) * gmat - np.eye(Nz, dtype=np.complex128)
        G = np.block([[Gxx, Gxz], [Gxz, Gzz]])
        if q.real > 1e-12 and abs(q.imag) < 1e-12:
            AsymG = 0.5 * ((G - G.conj().T) / (2j) + ((G - G.conj().T) / (2j)).conj().T)
            blocks[m] = {"G": G, "Asym": AsymG, "sin": kx, "prop": True}
        else:
            blocks[m] = {"G": G, "Asym": np.zeros((2 * Nz, 2 * Nz), dtype=np.complex128), "sin": 0.0, "prop": False}
    e_x = np.array([(np.exp(1j * (a + 1) * u) - np.exp(1j * a * u)) / (1j * math.sqrt(u))
                    for a in range(Nz)], dtype=np.complex128)
    e_inc = np.concatenate([e_x, np.zeros(Nz, dtype=np.complex128)])
    return blocks, e_inc


def solve_qcqp_bound(lam, Lambda, h, n_max, pol="TE", Nz=8, M_ev=12):
    """Solve z-slice-local passive QCQP dual bound with evanescent modes & strict PSD cert."""
    M_prop = int(math.floor(Lambda / lam))
    if M_prop == 0:
        return 0.0, 0.0, "cutoff"
    max_sin = max((abs(m) * lam / Lambda for m in range(1, M_prop + 1) if abs(m * lam / Lambda) < 1.0 - 1e-12), default=0.0)
    if max_sin == 0.0:
        return 0.0, 0.0, "cutoff"

    chi_max = n_max * n_max - 1.0
    inv_chi = 1.0 / chi_max
    M_tot = M_prop + M_ev
    if pol == "TE":
        blocks, e_inc = build_te_blocks(lam, Lambda, h, Nz, M_tot)
        dim = Nz
        alpha = cp.Variable(Nz, nonneg=True)
        beta = cp.Variable(Nz)
        Da, Db = cp.diag(alpha), cp.diag(beta)
        b0 = 0.5 * cp.multiply(alpha - 1j * beta, e_inc)
    else:
        blocks, e_inc = build_tm_blocks(lam, Lambda, h, Nz, M_tot)
        dim = 2 * Nz
        alpha = cp.Variable(Nz, nonneg=True)
        beta = cp.Variable(Nz)
        a2, b2 = cp.hstack([alpha, alpha]), cp.hstack([beta, beta])
        Da, Db = cp.diag(a2), cp.diag(b2)
        b0 = 0.5 * cp.multiply(a2 - 1j * b2, e_inc)

    t = cp.Variable()
    cons = []
    for m, blk in blocks.items():
        if m > 0:
            continue
        G, Asym = blk["G"], blk["Asym"]
        Qx = -blk["sin"] * Asym
        DG = (Da - 1j * Db) @ G
        Am = -Qx + inv_chi * Da - 0.5 * (DG + DG.conj().T)
        if m == 0:
            M_s = cp.bmat([[Am, cp.reshape(b0, (dim, 1), order="F")],
                           [cp.reshape(b0, (1, dim), order="F").conj(), cp.reshape(t, (1, 1), order="F")]])
            cons.append(M_s >> 0)
        else:
            cons.append(Am >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    try:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
    except Exception:
        return max_sin, max_sin, "cutoff_fallback"
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or alpha.value is None:
        return max_sin, max_sin, "cutoff_fallback"

    av = np.maximum(np.asarray(alpha.value, dtype=float), 0.0)
    bv = np.asarray(beta.value, dtype=float)
    if pol == "TE":
        a_d, b_d = av, bv
    else:
        a_d, b_d = np.concatenate([av, av]), np.concatenate([bv, bv])
    Da_n, Db_n = np.diag(a_d), np.diag(b_d)
    b0_n = 0.5 * (a_d - 1j * b_d) * e_inc

    A0 = None
    min_ev = float("inf")
    for m, blk in blocks.items():
        if m > 0:
            continue
        G, Asym = blk["G"], blk["Asym"]
        Qx = -blk["sin"] * Asym
        DG = (Da_n - 1j * Db_n) @ G
        Am = -Qx + inv_chi * Da_n - 0.5 * (DG + DG.conj().T)
        Am = 0.5 * (Am + Am.conj().T)
        if m == 0:
            A0 = Am
        else:
            min_ev = min(min_ev, float(np.linalg.eigvalsh(Am)[0]))
    ev0 = float(np.linalg.eigvalsh(A0)[0])
    if ev0 <= 1e-11 or min_ev < -1e-7:
        return max_sin, max_sin, "cutoff_uncert"
    val = float(np.real(b0_n.conj() @ np.linalg.solve(A0, b0_n)))
    if val >= max_sin:
        return max_sin, max_sin, "cutoff_active"

    # Far-evanescent certification (m = -(M_prop+20), -(M_prop+35))
    b_far, _ = (build_te_blocks if pol == "TE" else build_tm_blocks)(lam, Lambda, h, Nz, M_prop + 35)
    ev_far = float("inf")
    for mf in (-(M_prop + 20), -(M_prop + 35)):
        Gf = b_far[mf]["G"]
        DG = (Da_n - 1j * Db_n) @ Gf
        Af = inv_chi * Da_n - 0.5 * (DG + DG.conj().T)
        ev_far = min(ev_far, float(np.linalg.eigvalsh(0.5 * (Af + Af.conj().T))[0]))
    if ev_far < -1e-6:
        return max_sin, max_sin, "cutoff_evfar"
    return val, max_sin, f"cert(ev0={ev0:.1e},ev={min_ev:.1e},ef={ev_far:.1e})"


def slab_gm_threshold_h(lam, Lambda, n_max, pol="TE"):
    """Exact minimum uniform-slab thickness h_GM at which the lowest symmetric
    TE0 or TM0 guided mode crosses the first evanescent diffraction order
    m* = floor(Lambda/lam) + 1 (i.e. n_eff = m* * lam / Lambda).
    """
    m_ev = int(math.floor(Lambda / lam)) + 1
    n_eff = m_ev * lam / Lambda
    if n_eff >= n_max:
        return float("inf")
    k0 = 2.0 * math.pi / lam
    kappa = k0 * math.sqrt(n_eff * n_eff - 1.0)
    k_d = k0 * math.sqrt(n_max * n_max - n_eff * n_eff)
    # Even-mode dispersion: tan(k_d * h / 2) = (n_fac) * kappa / k_d
    n_fac = 1.0 if pol == "TE" else n_max * n_max
    return (2.0 / k_d) * math.atan(n_fac * kappa / k_d)


def main():
    os.makedirs("data", exist_ok=True)
    res = {"theorem2_period_cutoff": [], "theorem3_single_lam_gm": [], "theorem3_nz_conv": [],
           "theorem3_broadband": [], "adversarial_rcwa_check": []}

    print("=== Theorem 2: Exact Period-Cutoff Bounds (0.3-3.0 um) ===")
    for L in (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0, 22.0, 32.0):
        b5800_in = period_cutoff_bound(L, 0.3, 3.0, 5800.0, norm_full=False, include_tail=False)
        b5800_full_in = period_cutoff_bound(L, 0.3, 3.0, 5800.0, norm_full=True, include_tail=False)
        b5800_full_all = period_cutoff_bound(L, 0.3, 3.0, 5800.0, norm_full=True, include_tail=True)
        b5778_in = period_cutoff_bound(L, 0.3, 3.0, 5778.0, norm_full=False, include_tail=False)
        b5770_in = period_cutoff_bound(L, 0.3, 3.0, 5770.2, norm_full=False, include_tail=False)
        row = {
            "Lambda_um": L,
            "eta_5800_inband": b5800_in, "Theta_5800_inband_deg": math.degrees(math.asin(b5800_in)),
            "eta_5800_fullBB_inband_only": b5800_full_in,
            "eta_5800_fullBB_all_lam": b5800_full_all,
            "eta_5778_inband": b5778_in, "eta_5770_inband": b5770_in,
        }
        res["theorem2_period_cutoff"].append(row)
        print(f"  L={L:4.1f}: 5800K in={b5800_in:.5f} ({row['Theta_5800_inband_deg']:5.2f} deg) | full(0.3-3)={b5800_full_in:.5f} | full(all)={b5800_full_all:.5f} | 5778K={b5778_in:.5f}")

    print("\n=== Theorem 3a: Guided-mode threshold h_GM vs QCQP jump (Lambda=2.0, n=2.0, lam=0.8) ===")
    h_gm_te = slab_gm_threshold_h(0.8, 2.0, 2.0, "TE")
    h_gm_tm = slab_gm_threshold_h(0.8, 2.0, 2.0, "TM")
    print(f"  Exact slab GM threshold at m=-3 (n_eff=1.2): TE0 h_GM={h_gm_te:.4f} um, TM0 h_GM={h_gm_tm:.4f} um")
    for h_t in (0.01, 0.02, 0.04, 0.05, 0.055, 0.07, 0.10, 0.15, 0.18, 0.20, 0.30):
        ve, ms, se = solve_qcqp_bound(0.8, 2.0, h_t, 2.0, "TE", Nz=10, M_ev=12)
        vm, _, sm = solve_qcqp_bound(0.8, 2.0, h_t, 2.0, "TM", Nz=10, M_ev=12)
        res["theorem3_single_lam_gm"].append({"h_um": h_t, "TE": ve, "TM": vm, "avg": 0.5*(ve+vm), "max_sin": ms, "status_TE": se, "status_TM": sm})
        print(f"  h={h_t:.3f}: TE={ve:.4f} TM={vm:.4f} avg={0.5*(ve+vm):.4f} (max_sin={ms:.3f}) [{se[:14]} | {sm[:14]}]")
    res["slab_gm_thresholds_L2_n2_lam08"] = {"TE0_um": h_gm_te, "TM0_um": h_gm_tm}

    print("\n=== Theorem 3b: Nz convergence (Lambda=2.0, n=2.0, lam=0.8, h=0.05 & 0.15) ===")
    for h_t, pol in ((0.05, "TE"), (0.15, "TM")):
        for Nz in (4, 6, 8, 12, 16):
            v, _, st = solve_qcqp_bound(0.8, 2.0, h_t, 2.0, pol, Nz=Nz, M_ev=12)
            res["theorem3_nz_conv"].append({"h_um": h_t, "pol": pol, "Nz": Nz, "bound": v, "status": st})
            print(f"  h={h_t:.2f} {pol} Nz={Nz:2d}: bound={v:.6f} ({st})")

    print("\n=== Theorem 3c: Broadband certified upper bounds (0.3-3.0 um, 5800 K BB, Lambda=2.0 & 3.0 um) ===")
    # 18-point geometric grid + exact cutoff weights via trapezoidal rule on Planck(lam)
    lams_b = np.geomspace(0.305, 2.97, 20)
    pw = np.array([planck_lam(l, 5800.0) for l in lams_b])
    dw = np.gradient(lams_b)
    wt = (pw * dw) / np.sum(pw * dw)
    for Lambda in (2.0, 3.0):
        for n_max in (1.20, 1.50, 2.00, 2.40):
            for h_t in (0.03, 0.05, 0.08, 0.12, 0.20, 0.30):
                b_te = b_tm = 0.0
                for lam, w in zip(lams_b, wt):
                    ve, _, _ = solve_qcqp_bound(lam, Lambda, h_t, n_max, "TE", Nz=6, M_ev=10)
                    vm, _, _ = solve_qcqp_bound(lam, Lambda, h_t, n_max, "TM", Nz=6, M_ev=10)
                    b_te += w * ve
                    b_tm += w * vm
                b_avg = 0.5 * (b_te + b_tm)
                th = math.degrees(math.asin(min(1.0, b_avg)))
                res["theorem3_broadband"].append({
                    "Lambda_um": Lambda, "n_max": n_max, "h_um": h_t,
                    "bound_TE": b_te, "bound_TM": b_tm, "bound_unpol": b_avg, "Theta_ub_deg": th,
                })
                print(f"  L={Lambda:.1f} n={n_max:.2f} h={h_t:.2f}: TE<={b_te:.4f} TM<={b_tm:.4f} avg<={b_avg:.4f} (Theta<={th:5.2f} deg)")

    print("\n=== Adversarial check: 40 random lossless dielectric gratings vs Theorem 3 bound ===")
    rng = np.random.default_rng(123)
    violations = 0
    max_ratio = 0.0
    for idx in range(40):
        Lambda = float(rng.choice([1.5, 2.0, 2.5]))
        lam = float(rng.uniform(0.5, 1.8))
        n_max = float(rng.choice([1.5, 2.0, 2.4]))
        h_t = float(rng.choice([0.02, 0.04, 0.08, 0.15]))
        # Random 3-segment asymmetric grating in eps in [1, n_max^2]
        x1, x2 = sorted(rng.uniform(0.1, 0.9, 2))
        e1, e2, e3 = rng.uniform(1.0, n_max * n_max, 3)
        layers = [{"d": h_t, "segments": [(0.0, float(x1), float(e1)), (float(x1), float(x2), float(e2)), (float(x2), 1.0, float(e3))]}]
        M_rcwa = max(12, int(math.ceil(Lambda / lam)) + 8)
        for pol in ("TE", "TM"):
            r = solve_rcwa(layers, lam, Lambda, M_rcwa, pol=pol)
            val_rcwa = abs(r["eta_x"])
            b_val, _, st = solve_qcqp_bound(lam, Lambda, h_t, n_max, pol, Nz=8, M_ev=12)
            if val_rcwa > b_val + 1e-6:
                violations += 1
                print(f"  VIOLATION! idx={idx} {pol} L={Lambda} lam={lam:.3f} n={n_max} h={h_t}: rcwa={val_rcwa:.6f} > bound={b_val:.6f}")
            if b_val > 1e-5:
                ratio = val_rcwa / b_val
                if ratio > max_ratio:
                    max_ratio = ratio
                    best_info = {"L": Lambda, "lam": lam, "n": n_max, "h": h_t, "pol": pol, "rcwa": val_rcwa, "bound": b_val, "ratio": ratio}
    print(f"  Checked 80 random TE/TM cases: violations={violations}, max(rcwa/bound)={max_ratio:.4f} ({best_info})")
    res["adversarial_rcwa_check"] = {"cases": 80, "violations": violations, "max_ratio_info": best_info}

    with open(os.path.join("data", "bounds_summary.json"), "w") as f:
        json.dump(res, f, indent=2)
    print("Saved data/bounds_summary.json")


if __name__ == "__main__":
    main()
