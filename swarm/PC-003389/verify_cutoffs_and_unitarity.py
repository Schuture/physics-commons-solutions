#!/usr/bin/env python3
"""PC-003389, Part 2. Checks of Sections 4-6.

[1,2] Kinematic scans and a P4 bound.
[3] Finite-dimensional spectator conversion with nonzero regular terms.
[4] Optical theorem for the spectator-summed matrix amplitudes, including the
    disconnected pair amplitude when checking full S-matrix unitarity.
[5] A separate scalar quadrature and intermediate block-resolvent check.
[6] Elastic Schur complement and pair subtraction with a closed channel.
[7] A direct ordered PV integral for one off-diagonal spectator switch.
[8] Summed amplitudes with both open and subthreshold pair momenta.

All matrices used in [3,4,6,8] are finite test inputs. They do not implement the
continuum singular exchange integral or establish the sum-integral estimates.
"""
import json
import os
import numpy as np
from scipy.special import sph_harm_y
from scipy.linalg import block_diag
from numpy.linalg import solve

OUT = {}


def J_smooth(x):
    """Flat C-infinity RFT transition function."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    mid = (x > 0.0) & (x < 1.0)
    xm = x[mid]
    out[mid] = np.exp(-np.exp(-1.0 / (1.0 - xm)) / xm)
    out[x >= 1.0] = 1.0
    return out


def sigma_pi_landau_curve(E_star, M_N, M_pi):
    """Positive s solving Re M12^2(s) = (M_N+2M_pi)^2, using HRS labels.

    Use the algebraic root also when it lies below the allowed support.
    It then simply gives a weaker restriction than M_N^2+2 M_pi^2.
    """
    t = E_star**2 + M_N**2 + 2*M_pi**2 - 2*(M_N+2*M_pi)**2
    prod = (E_star**2 - M_pi**2)*(M_N**2 - M_pi**2)
    return (t + np.sqrt(t*t + 4*prod))/2


def sigma_pi_min_mod(E_star, M_N, M_pi, safety_frac=0.05):
    """Smooth upper envelope in energy of the two lower boundaries.

    In terms of the two positive gaps a,c below the N-pi threshold use
    g=(a^-32+c^-32)^(-1/32). This is between 2^(-1/32)*min(a,c) and
    min(a,c). Factor out the smaller gap for numerical stability.
    """
    sig_std = M_N**2 + 2*M_pi**2
    sig_th = (M_N + M_pi)**2
    sc = sigma_pi_landau_curve(E_star, M_N, M_pi)
    small, large = sorted((sig_th - sig_std, sig_th - sc))
    assert 0. < small and 0. < safety_frac < 1.
    gap = small*(1. + (small/large)**32)**(-1./32)
    return sig_th - (1. - safety_frac)*gap

def test_cutoffs_and_nonoverlap():
    print("=== [1] Modified cutoffs H_pi^{mod}, H_N^{2+3}, H_3, H_2 & non-overlap ===")
    results = []
    for label, M_N, M_pi in [
        ("physical", 0.93892, 0.13957),
        ("HRS_AppB", 1.000, 0.200),
        ("HRS_Sec5", 1.100, 0.300),
        ("heavy_pi", 1.000, 0.320),
    ]:
        E_min = np.sqrt(M_N**2 + 2*M_pi**2) + M_pi
        E_max = M_N + 3*M_pi
        sig_N_min = 2.5 * M_pi**2  # alpha_N = 3/2 in (0, 3)
        sig_N_th = 4.0 * M_pi**2
        sig_pi_th = (M_N + M_pi)**2

        Es = np.linspace(E_min + 1e-4*M_pi, E_max - 1e-4*M_pi, 80)
        max_overlap_N = 0.0
        max_overlap_pi = 0.0
        max_M12_excess = -1e9
        max_M13_excess = -1e9
        min_gap_sig_pi = 1e9
        min_gap_sig_2pi = 1e9
        eps_H = 0.0
        smallest_ratio = 1.
        largest_closure_error = 0.

        for E in Es:
            smin_pi = sigma_pi_min_mod(E, M_N, M_pi, safety_frac=0.05)
            # Cross-check the analytic root with the orthogonal configuration
            # using the unexpanded energy formulas of Sec. 4.1.
            sc = sigma_pi_landau_curve(E, M_N, M_pi)
            om1_c = (E**2 + M_pi**2 - sc)/(2*E)
            om3_c = (E - om1_c)*(sc + M_pi**2 - M_N**2)/(2*sc)
            err = abs(E**2 - 2*E*om3_c + M_pi**2 - (M_N+2*M_pi)**2)
            largest_closure_error = max(largest_closure_error, float(err/M_pi**2))
            old = max(M_N**2+2*M_pi**2, sc)
            ratio = (sig_pi_th-smin_pi)/(.95*(sig_pi_th-old))
            assert 2**(-1/32)-1e-12 <= ratio <= 1+1e-12
            smallest_ratio = min(smallest_ratio, float(ratio))
            min_gap_sig_pi = min(min_gap_sig_pi, (sig_pi_th - smin_pi) / M_pi**2)
            min_gap_sig_2pi = min(min_gap_sig_2pi, (smin_pi - M_N**2) / M_pi**2)

            # Test H_N^{2+3}(p) * H_2^{(Npi)}(p) == 0 for shared nucleon momentum p
            pN_max = np.sqrt(max(0.0, ((E**2 + M_N**2 - M_pi**2)/(2*E))**2 - M_N**2)) * 1.5
            pNs = np.linspace(0.0, pN_max, 200)
            sigN = E**2 - 2*E*np.sqrt(pNs**2 + M_N**2) + M_N**2
            zN = (1 + eps_H) * (sigN - sig_N_min) / (sig_N_th - sig_N_min)
            z2N = (sig_N_min - sigN) / (sig_N_min - M_pi**2)
            HN = J_smooth(zN)
            H2N = J_smooth(z2N)
            max_overlap_N = max(max_overlap_N, float(np.max(HN * H2N)))

            # Verify on-shell unity for H_N^{2+3} (sigN >= 4 M_pi^2) and H2N (sigN <= M_pi^2)
            assert np.all(HN[sigN >= sig_N_th] == 1.0)
            assert np.all(H2N[sigN <= M_pi**2] == 1.0)

            # Test H_pi^{mod}(E, p) * H_2^{(Npi)}(P - p) == 0 for shared pion momentum p
            ppi_max = np.sqrt(max(0.0, ((E**2 + M_pi**2 - M_N**2)/(2*E))**2 - M_pi**2)) * 1.5
            ppis = np.linspace(0.0, ppi_max, 300)
            om1 = np.sqrt(ppis**2 + M_pi**2)
            sigpi = E**2 - 2*E*om1 + M_pi**2
            zpi = (1 + eps_H) * (sigpi - smin_pi) / (sig_pi_th - smin_pi)
            z2pi = (smin_pi - sigpi) / (smin_pi - M_N**2)
            Hpi = J_smooth(zpi)
            H2pi = J_smooth(z2pi)
            max_overlap_pi = max(max_overlap_pi, float(np.max(Hpi * H2pi)))
            assert np.all(Hpi[sigpi >= sig_pi_th] == 1.0)
            assert np.all(H2pi[sigpi <= M_N**2] == 1.0)

            # Check M_12 < M_N + 2 M_pi and M_13(pipi) < 4 M_pi everywhere Hpi > 0 & subthreshold
            sub = (sigpi > smin_pi) & (sigpi < sig_pi_th)
            if np.any(sub):
                m23sq = sigpi[sub]; m23 = np.sqrt(m23sq); om1s = om1[sub]
                om3s = (m23sq + M_pi**2 - M_N**2) / (2*m23)
                om2s = (m23sq + M_N**2 - M_pi**2) / (2*m23)
                om3_lab = (E - om1s)/m23 * om3s
                om2_lab = (E - om1s)/m23 * om2s
                m12 = np.sqrt(E**2 - 2*E*om3_lab + M_pi**2)
                m13 = np.sqrt(E**2 - 2*E*om2_lab + M_N**2)
                max_M12_excess = max(max_M12_excess, float(np.max((m12 - (M_N + 2*M_pi))/M_pi)))
                max_M13_excess = max(max_M13_excess, float(np.max((m13 - 4*M_pi)/M_pi)))

        # Also verify exact H_3 == 0 below E_min = sqrt(M_N^2 + 2 M_pi^2) + M_pi
        E_below = E_min - 1e-3*M_pi
        sigpi_max_below = (E_below - M_pi)**2
        assert sigpi_max_below < M_N**2 + 2*M_pi**2
        assert (E_below-M_N)**2 < sig_N_min
        assert largest_closure_error < 1e-11
        # Check exact HRS App. B.4 comparison: M_{12}^2 gap at E = M_N + 3 M_pi is ~ 3 M_pi^3/(M_N+M_pi)
        gap_M12_formula = 3.0 * M_pi**3 / (M_N + M_pi)

        assert max_overlap_N == 0.0 and max_overlap_pi == 0.0
        assert max_M12_excess < 0.0 and max_M13_excess < 0.0
        assert min_gap_sig_pi > 0.0 and min_gap_sig_2pi >= 2.0
        rec = {
            "label": label, "M_pi_over_M_N": M_pi/M_N,
            "M_N": M_N, "M_pi": M_pi,
            "min_gap_ratio_to_nonsmooth": smallest_ratio,
            "max_root_closure_in_Mpi2": largest_closure_error,
            "E_min": E_min, "E_max": E_max,
            "min_gap_sig_pi_in_Mpi2": float(min_gap_sig_pi),
            "min_gap_sig_2pi_in_Mpi2": float(min_gap_sig_2pi),
            "max_M12_minus_thr_in_Mpi": float(max_M12_excess),
            "max_M13_minus_4Mpi_in_Mpi": float(max_M13_excess),
            "max_overlap_N": max_overlap_N, "max_overlap_pi": max_overlap_pi,
            "hrs_M12sq_gap_at_Emax_in_Mpi2": float(gap_M12_formula / M_pi**2),
        }
        results.append(rec)
        print(f"  {label:8s}: overlap=0, min d(sig_pi)/Mpi^2={min_gap_sig_pi:.3f}, "
              f"min d(sig_2pi)/Mpi^2={min_gap_sig_2pi:.3f}, "
              f"max(M12-thr)/Mpi={max_M12_excess:+.4f}, max(M13-4Mpi)/Mpi={max_M13_excess:+.4f}")

    OUT["test1_cutoffs"] = results


def test_tree_2to3_grid():
    print("\n=== [2] Kinematic grid for ten 2->3 partitions ===")
    out_rows = []
    for label, M_N, M_pi in [("physical", 0.93892, 0.13957), ("HRS_AppB", 1.0, 0.2), ("HRS_Sec5", 1.1, 0.3)]:
        E_min = np.sqrt(M_N**2 + 2*M_pi**2) + M_pi
        E_max = M_N + 3*M_pi
        sig_N_min = 2.5 * M_pi**2
        # All values are grid margins of the real parts relative to the
        # indicated singularities. Include the closure of the cutoff support.
        margins = {f"P{i}": np.inf for i in range(1,11)}
        samples_a = samples_b = 0

        for E in np.linspace(E_min + 1e-4*M_pi, E_max - 1e-4*M_pi, 50):
            smin_pi = sigma_pi_min_mod(E, M_N, M_pi, safety_frac=0.05)
            wk2 = (E**2 + M_pi**2 - M_N**2) / (2*E)
            wk1 = E - wk2
            k = np.sqrt(max(0.0, wk2**2 - M_pi**2))
            allowed_b = (E-M_pi)**2 >= smin_pi
            allowed_a = (E-M_N)**2 >= sig_N_min
            if not (allowed_a or allowed_b):
                continue
            # P1: q = P (N, q^2 > MN^2)
            margins["P1"] = min(margins["P1"], (E**2 - M_N**2) / M_pi**2)

            # Case (b): p1 (pi) real, (p2, p3) = (pi, N) subthreshold with smin_pi <= m23^2 < (MN+Mpi)^2
            pmax_b = np.sqrt(max(0.0, ((E**2 + M_pi**2 - smin_pi)/(2*E))**2 - M_pi**2))
            for p in np.linspace(0.0, pmax_b, 50) if allowed_b else ():
                om1 = np.sqrt(p**2 + M_pi**2)
                m23sq = E**2 - 2*E*om1 + M_pi**2
                if m23sq >= (M_N + M_pi)**2:
                    continue
                assert m23sq >= smin_pi - 1e-13
                samples_b += 1
                m23 = np.sqrt(m23sq)
                om2s = (m23sq + M_pi**2 - M_N**2) / (2*m23)
                om3s = (m23sq + M_N**2 - M_pi**2) / (2*m23)
                # (P - p1) . k1 >= m23 * M_N (reverse Cauchy-Schwarz), compute exact min over cthk
                Pd1_k1 = (E - om1)*wk1 - p*k
                Pd1_k2 = (E - om1)*wk2 - p*k
                # P2: q = k1 - p1 (N, real-real, < MN^2)
                margins["P2"] = min(margins["P2"], (M_N**2 - (M_N**2 + M_pi**2 - 2*(wk1*om1 - k*p))) / M_pi**2)
                # P3: q = k1 - p2 (N, Re q^2 < MN^2)
                margins["P3"] = min(margins["P3"], (M_N**2 - (M_N**2 + M_pi**2 - 2*(om2s/m23)*Pd1_k1)) / M_pi**2)
                # P4: q = k1 - p3 (pi, Re q^2 < Mpi^2)
                margins["P4"] = min(margins["P4"], (M_pi**2 - (2*M_N**2 - 2*(om3s/m23)*Pd1_k1)) / M_pi**2)
                # P5: q = k2 - p1 (2pi cut, real-real, < 4 Mpi^2)
                margins["P5"] = min(margins["P5"], (4*M_pi**2 - (2*M_pi**2 - 2*(wk2*om1 - k*p))) / M_pi**2)
                # P6: q = k2 - p2 (2pi cut, Re q^2 < 4 Mpi^2)
                margins["P6"] = min(margins["P6"], (4*M_pi**2 - (2*M_pi**2 - 2*(om2s/m23)*Pd1_k2)) / M_pi**2)
                # P7: q = p3 - k2 (N, Re q^2 < MN^2)
                margins["P7"] = min(margins["P7"], (M_N**2 - (M_N**2 + M_pi**2 - 2*(om3s/m23)*Pd1_k2)) / M_pi**2)
                # P8: q = p1 + p2 (4pi cut 16 Mpi^2 for 1PR tree propagator; matches solution.md Sec. 4.3)
                Pd1_p1 = E*om1 - M_pi**2
                margins["P8"] = min(margins["P8"], (16*M_pi**2 - (2*M_pi**2 + 2*(om2s/m23)*Pd1_p1)) / M_pi**2)
                # P9: q = p1 + p3 (N > MN^2 AND Npipi cut < (MN+2Mpi)^2)
                req9 = M_N**2 + M_pi**2 + 2*(om3s/m23)*Pd1_p1
                margins["P9"] = min(margins["P9"], (req9 - M_N**2) / M_pi**2, ((M_N + 2*M_pi)**2 - req9) / M_pi**2)
                # P10: q = p2 + p3, s in between the two indicated singularities.
                margins["P10"] = min(margins["P10"], (m23sq - M_N**2) / M_pi**2,
                                     ((M_N + 2*M_pi)**2-m23sq) / M_pi**2)

            # Case (a): p3 (N) real, (p1, p2) = (pi, pi) subthreshold with sig_N_min <= m12^2 < 4 Mpi^2
            pmax_a = np.sqrt(max(0.0, ((E**2 + M_N**2 - sig_N_min)/(2*E))**2 - M_N**2))
            for p in np.linspace(0.0, pmax_a, 50) if allowed_a else ():
                om3 = np.sqrt(p**2 + M_N**2)
                m12sq = E**2 - 2*E*om3 + M_N**2
                if m12sq >= 4*M_pi**2:
                    continue
                assert m12sq >= sig_N_min - 1e-13
                samples_a += 1
                Pd3_k1 = (E - om3)*wk1 - p*k
                Pd3_k2 = (E - om3)*wk2 - p*k
                Pd3_p3 = E*om3 - M_N**2
                margins["P2"] = min(margins["P2"], (M_N**2 - (M_N**2 + M_pi**2 - Pd3_k1)) / M_pi**2)
                margins["P3"] = min(margins["P3"], (M_N**2 - (M_N**2 + M_pi**2 - Pd3_k1)) / M_pi**2)
                margins["P4"] = min(margins["P4"], (M_pi**2 - (2*M_N**2 - 2*(wk1*om3 - k*p))) / M_pi**2)
                margins["P5"] = min(margins["P5"], (4*M_pi**2 - (2*M_pi**2 - Pd3_k2)) / M_pi**2)
                margins["P6"] = min(margins["P6"], (4*M_pi**2 - (2*M_pi**2 - Pd3_k2)) / M_pi**2)
                margins["P7"] = min(margins["P7"], (M_N**2 - (M_N**2 + M_pi**2 - 2*(wk2*om3 - k*p))) / M_pi**2)
                margins["P8"] = min(margins["P8"], (16*M_pi**2 - m12sq) / M_pi**2)
                req9a = M_N**2 + M_pi**2 + Pd3_p3
                margins["P9"] = min(margins["P9"], (req9a - M_N**2) / M_pi**2, ((M_N + 2*M_pi)**2 - req9a) / M_pi**2)
                margins["P10"] = min(margins["P10"], (req9a - M_N**2) / M_pi**2, ((M_N + 2*M_pi)**2 - req9a) / M_pi**2)

        # Case (b) with p2 instead of p1 real interchanges exactly these
        # pairs of formulas. Case (a) is invariant under the same exchange.
        for pair in (("P2","P3"), ("P5","P6"), ("P9","P10")):
            margins[pair[0]] = margins[pair[1]] = min(margins[t] for t in pair)
        assert samples_a and samples_b
        assert all(0. < v < np.inf for v in margins.values()), f"Grid failure in {label}: {margins}"
        min_key = min(margins, key=margins.get)
        out_rows.append({"label": label, "N_real_samples": samples_a,
                         "samples_per_real_pion_choice": samples_b, "min_margin_key": min_key, "min_margin_in_Mpi2": float(margins[min_key]),
                         "margins_in_Mpi2": {k: float(v) for k, v in margins.items()}})
        print(f"  {label:8s}: Positive grid margins. Tightest: {min_key} = +{margins[min_key]:.4f} Mpi^2")

    # Verify the exact analytical bound for P4 (T1b): Mpi^2 - Re(q^2) >= (m23-MN)(MN(m23-MN)+Mpi^2)/m23
    M_N, M_pi = 0.93892, 0.13957
    m23 = np.sqrt(M_N**2 + 2*M_pi**2)
    bound_P4 = (m23 - M_N)*(M_N*(m23 - M_N) + M_pi**2) / (m23 * M_pi**2)
    print(f"  Exact analytic bound on P4 at m23^2=MN^2+2Mpi^2 (physical): +{bound_P4:.4f} Mpi^2 "
          f"(numerical min={out_rows[0]['margins_in_Mpi2']['P4']:.4f} Mpi^2)")

    OUT["test2_tree_2to3"] = out_rows
    OUT["test2_P4_lower_bound_in_Mpi2"] = float(bound_P4)


def adj(a):
    return a.conj().T


def im_op(a):
    return (a - adj(a)) / (2j)


def norm(a):
    """Max entry norm, used for all residuals unless stated otherwise."""
    return float(np.max(np.abs(a)))


def random_matrix(rng, m, n):
    return (rng.normal(size=(m, n)) + 1j*rng.normal(size=(m, n))) / np.sqrt(m+n)


def hermitian(rng, n):
    a = random_matrix(rng, n, n)
    return (a + adj(a)) / np.sqrt(2.0)


def right_solve(a, b):
    """Return a @ inv(b), preserving matrix order."""
    return solve(b.T, a.T).T


def split(a, m):
    return a[:m, :m], a[:m, m:], a[m:, :m], a[m:, m:]


def nested(K, rho2, f):
    """Eqs. (6.3a-e). No inverses of individual K blocks are needed."""
    m, n = len(rho2), len(f)
    A, B, C, D = split(K, m)
    left, right = np.eye(m) + A @ rho2, np.eye(m) + rho2 @ A
    V = D - C @ rho2 @ solve(left, B)
    T33 = solve(np.eye(n) + V @ f, V)
    T23 = solve(left, B - B @ f @ T33)
    T32 = right_solve(C - T33 @ f @ C, right)
    T22 = solve(left, A - B @ f @ T32)
    return np.block([[T22, T23], [T32, T33]])


def test_pair_subtraction_and_overlap():
    """Check equality of the two conventions and eliminate a *closed* channel."""
    MN, mp = 0.93892, 0.13957
    E = 1.19
    assert np.sqrt(MN**2 + 2*mp**2) + mp < E < MN + 2*mp
    sig_min = [2.5*mp**2, sigma_pi_min_mod(E, MN, mp)]
    shifts = []
    rho = []
    h_samples = []
    # Three closed-pair samples for each of the two spectator species.
    for spectator, a, b, low in [(MN, mp, mp, sig_min[0]), (mp, MN, mp, sig_min[1])]:
        high = (E - spectator)**2
        threshold = (a+b)**2
        assert low < high < threshold
        sigma = low + (high - low)*np.array([0.25, 0.60, 0.95])
        H = J_smooth((sigma-low)/(threshold-low))
        qabs = np.sqrt((threshold-sigma)*(sigma-(a-b)**2)/(4*sigma))
        r = qabs/(8*np.pi*np.sqrt(sigma))
        rho.extend(H*r)
        shifts.extend((1-H)*r)
        h_samples.extend(H)
    assert 0 < min(h_samples) < max(h_samples) < 1
    rh = np.diag(rho)
    shift = np.diag(shifts)
    rt = rh + shift
    # Pair inputs in the hatted normalization (pi-pi K already divided by 2).
    n, m = len(rh), 4
    k0inv = np.diag([0.023, 0.033, 0.025, 0.040, 0.037, 0.029])
    khinv = k0inv + shift
    Mpair = solve(khinv+rh, np.eye(n))
    M0 = solve(k0inv+rt, np.eye(n))
    doubled = solve(khinv+rt, np.eye(n))
    pair_err = norm(Mpair-M0)
    bad_pair_err = norm(doubled-M0)
    assert pair_err < 1e-12 and bad_pair_err > 1e-2
    # Noncommuting complex Hermitian kernels in a real analytic basis.
    rng = np.random.default_rng(3389)
    Gpv = 0.008*hermitian(rng, n)
    ladder = solve(np.eye(n)+Mpair@Gpv, Mpair)
    f = rh @ (np.eye(n)/3 - ladder @ rh)
    q = np.sqrt((E**2-(MN+mp)**2)*(E**2-(MN-mp)**2))/(2*E)
    rho2 = -1j*q/(8*np.pi*E)*np.eye(m)
    A = 50*hermitian(rng, m)
    B = 70*random_matrix(rng, m, n)
    D = 130*hermitian(rng, n)
    K = np.block([[A, B], [adj(B), D]])
    T = solve(np.eye(m+n) + K @ block_diag(rho2, f), K)
    nested_err = norm(nested(K, rho2, f)-T)
    T22, _, _, T33 = split(T, m)

    def eliminate(pivot):
        return A - B @ f @ solve(np.eye(n)+pivot@f, adj(B))

    def dress(effective):
        return solve(np.eye(m)+effective@rho2, effective)

    good, old = eliminate(D), eliminate(T33)
    # Independent extraction by inverting only the elastic relation.
    extracted = right_solve(T22, np.eye(m)-rho2@T22)
    schur_err, old_err = norm(dress(good)-T22), norm(dress(old)-T22)
    assert norm(f-adj(f)) < 1e-14 and norm(D@f-f@D) > 1e-4
    assert nested_err < 1e-10 and norm(good-extracted) < 1e-10
    assert schur_err < 1e-10 and old_err > 1e-5
    assert norm(im_op(good)) < 1e-11 and norm(im_op(old)) > 1e-6
    assert norm(im_op(T22) - adj(T22) @ (-im_op(rho2)) @ T22) < 1e-10
    # Also eliminate channel 3 in 1+F K before continuation of the
    # two-body loop. F2trial is a Hermitian test matrix, not a box sum.
    F2trial = np.diag([.010, .010, -.006, -.006])
    total = np.eye(m+n) + block_diag(F2trial, f)@K
    determinant = np.linalg.det(total)
    det3 = np.linalg.det(np.eye(n)+f@D)
    def det_resid(pivot):
        return float(abs(det3*np.linalg.det(np.eye(m)+F2trial@pivot)/determinant - 1))
    assert abs(determinant) > 1.e-3
    assert det_resid(good) < 1e-12 and det_resid(old) > 1e-6
    OUT["test6_overlap"] = dict(
        err_QC_schur_relative=det_resid(good), err_QC_old_relative=det_resid(old),
        E_star_GeV=E, H_samples=[float(v) for v in h_samples],
        err_pair_two_conventions=pair_err, err_pair_double_count=bad_pair_err,
        err_nested=nested_err, err_extracted_K=norm(good-extracted),
        err_T22_K33=schur_err, err_T22_T33=old_err,
        err_K_hermitian=norm(im_op(good)), err_old_K_hermitian=norm(im_op(old)),
        commutator=norm(D@f-f@D), correction_size=norm(A-good),
        err_elastic_cut=norm(im_op(T22)-adj(T22) @ (-im_op(rho2)) @ T22))
    print(f"[6] T22 residuals with K33 {schur_err:.3e}, with T33 {old_err:.3e}")
    print(f"    pair conventions {pair_err:.3e}, duplicate shift {bad_pair_err:.3e}")


def spectator_maps(iso, cells):
    """Node basis on unordered triples. Each cell has two lab spins.

    The three coordinate groups are N, pi_1, pi_2. The two pion groups
    sample different momentum arguments of the same two N-pi isospin slots.
    Output rows are S,A. Multiplicity of N versus pi is in X and Y.
    """
    t = np.diag([1., -1.])
    if iso == "1/2":
        p = np.array([[0., 1.], [1., 0.]])  # order A,S -> S,A
        c = np.array([[np.sqrt(2), -1], [1, np.sqrt(2)]])/np.sqrt(3)
    elif iso == "3/2":
        p = np.eye(2)  # already S,A
        c = np.array([[-1, -np.sqrt(5)], [-np.sqrt(5), 1]])/np.sqrt(6)
    else:
        raise ValueError(iso)
    x = np.hstack((np.sqrt(2)*p, c, t@c))
    y = np.vstack((p.T/np.sqrt(2), c.T, c.T@t))
    spin_cells = np.eye(2*cells)
    X = np.kron(x, spin_cells)
    Y = np.kron(y, spin_cells)
    # Exchanging the ordered pion labels reverses the N-spectator odd wave
    # and interchanges the two possible pion spectators.
    z = np.zeros((2, 2))
    ex = np.block([[p.T@t@p, z, z], [z, z, np.eye(2)], [z, np.eye(2), z]])
    exch = np.kron(ex, spin_cells)
    eta = np.kron(t, spin_cells)
    assert norm(X @ exch-eta @ X) < 1e-14
    assert norm(exch @ Y-Y @ eta) < 1e-14
    assert norm(X@Y - 3*np.eye(len(X))) < 1e-14
    return X, Y


def switches(iso, w):
    """Independent switch coefficients from (5.5), in a directional basis.

    Uses the physical primary member of each pair: reversing an angular
    argument for P_l has already been done. The odd pi-pi slot changes sign
    for the second pion assignment. No X, Y or amplitude enters this routine.
    """
    if iso == "1/2":
        npia = np.array([[np.sqrt(2/3), np.sqrt(4/3)],
                         [np.sqrt(4/3), -np.sqrt(2/3)]])
        npib = np.diag([-1., 1.]) @ npia
        ab = np.array([[1, -2*np.sqrt(2)], [-2*np.sqrt(2), -1]])/3
    else:
        npia = np.array([[-np.sqrt(1/3), -np.sqrt(5/3)],
                         [-np.sqrt(5/3), np.sqrt(1/3)]])
        npib = np.diag([1., -1.]) @ npia
        ab = np.array([[-2, np.sqrt(5)], [np.sqrt(5), 2]])/3
    z = np.zeros((2, 2))
    switch_coeff = np.block([[z, npia, npib], [npia.T, z, ab], [npib.T, ab.T, z]])
    weight = np.diag(np.repeat(w, 2))  # spin is conserved at each cut
    same = np.kron(np.diag([2., 2., 1., 1., 1., 1.]), weight)
    cross = np.kron(switch_coeff, weight)
    return same, cross


def fragment_check(iso):
    """Start one step earlier than test [3], with physical fragments.

    The regular I2, I3 entries model the first subtractions of Sec. 5.2a.
    Their no-switch part dresses a fixed-spectator pair. The PV remainders
    J in Sec. 5.2c are independent of this first subtraction.
    """
    rng = np.random.default_rng(338903)
    cells, m = 2, 4
    X3, Y3 = spectator_maps(iso, cells)
    X = block_diag(np.eye(m), X3)
    Y = block_diag(np.eye(m), Y3)
    n = Y3.shape[0]
    one = np.eye(m+n)
    P = block_diag(np.eye(m), np.eye(n)/3)
    S = Y@X
    # Before doing ANY integral: the physical mixed blocks have one
    # apiece of the two possible three-particle ends, and 33 has two.
    physical = 0.45*hermitian(rng, len(X))
    connected = P@Y@physical@adj(Y)@P
    tree_err = max(norm(X@connected@adj(X)-physical),
                   norm(S@connected@adj(S)-Y@physical@adj(Y)))
    no_shares = Y@physical@adj(Y)
    unshared = split(X@no_shares@adj(X), m)
    factors = [norm(v)/norm(u) for v, u in zip(unshared, split(physical, m))]
    assert tree_err < 1e-13 and np.allclose(factors, [1, 3, 3, 9], atol=1e-13, rtol=0)

    # The disconnected contribution carries its own spectator delta,
    # NOT the factor 1/9 of the connected three-to-three vertex.
    h = np.eye(2*cells)
    bare3 = block_diag(.17*h, -.25*h, *(0.30*hermitian(rng, 2*cells) for _ in range(4)))
    bare_pair = block_diag(np.zeros((m, m)), bare3)
    fragments = bare_pair + connected
    # Common spin identity for all cut terms. Nontrivial switch coefficients
    # are supplied independently of X and Y by Eq. (5.5).
    def cuts(v2, vf, vg):
        diag3 = np.kron(np.diag(np.tile(vf, 6)), np.eye(2))
        _, switch3 = switches(iso, np.asarray(vg))
        f = block_diag(np.kron(np.diag(v2), np.eye(2)), diag3)
        return f, f+block_diag(np.zeros((m, m)), switch3)
    IF, I = cuts([.025, -.11], [.21, -.07], [-.19, .13])
    F0, Q0 = cuts([0.,0.], [.085, -.16], [.021, .095])
    b = solve(one+bare_pair@IF, bare_pair)
    asymmetric = solve(one+fragments@I, fragments)
    U = asymmetric-b
    assert norm(U-connected) > 1e-3 and norm(b-bare_pair) > 1e-3
    assert norm(U-adj(U)) < 1e-13
    JR, JL, J0 = Q0-F0@S, Q0-adj(S)@F0, Q0-adj(S)@P@F0@S
    Z = right_solve(solve(one+b@JR, U), one+JL@b)
    W = J0+JL@b@JR
    K = S@solve(one+Z@W, Z)@adj(S)
    assert norm(K-U) > 1e-2
    errors = []
    control = []
    for scale in (-.6, .35, .9):
        F2 = np.diag(np.repeat(scale*np.array([.45, -.20]), 2))
        fp, gp = switches(iso, scale*np.array([.53, -.37]))
        F = F0 + block_diag(F2, fp)
        Q = Q0 + block_diag(F2, fp+gp)
        # This solve uses the fragments and all the cuts in ONE step.
        # No b, U, S, K, D, L, R or J enters the reference.
        full = solve(one+fragments@(I+Q), fragments)
        disc = solve(one+bare_pair@(IF+F), bare_pair)
        ref = X@(full-disc)@adj(X)
        D = solve(one+b@Q, b)
        M = solve(one+b@F, b)
        Fs = P@F - F@D@F
        T = solve(one+K@Fs, K)
        new = X@(D-M+(P-D@F)@T@(P-F@D))@adj(X)
        errors.append([norm(v) for v in split(new-ref, m)])
        # With an unshared connected fragment the same cut series overcounts.
        bad = bare_pair + no_shares
        bad_full = solve(one+bad@(I+Q), bad)
        control.append(norm(X@(bad_full-disc)@adj(X)-ref))
        assert norm(disc-M) < 1e-14
    assert np.max(errors) < 1e-12 and min(control) > .1
    return dict(tree_error=tree_err, no_shares_22_23_32_33=factors,
                max_connected_err_22_23_32_33=np.max(errors, axis=0).tolist(),
                min_error_no_shares=min(control), pair_dressing_change=norm(b-bare_pair),
                first_sewing_change=norm(U-connected))


def test_spectator_conversion():
    """Sections 5.2a-d. Algebra on three different sets of pole weights.

    Regular parts are fixed surrogate PV operators. We construct the moving
    cut residues from (5.5), independently of the spectator maps. This tests
    the actual transformation, not the field-theoretic origin of the residues.
    """
    print("\n[3] Regular terms, mixed blocks, spectator sums and determinants")
    records = {}
    for iso in ("1/2", "3/2"):
        rng = np.random.default_rng(202612)
        cells, m = 3, 4
        X3, Y3 = spectator_maps(iso, cells)
        X = block_diag(np.eye(m), X3)
        Y = block_diag(np.eye(m), Y3)
        S = Y@X
        n = S.shape[0] - m
        eye = np.eye(m+n)
        P = block_diag(np.eye(m), np.eye(n)/3)
        assert norm(X@P@S-X) < 1e-14
        # Spectator-momentum weights of the K_2 factors have been absorbed.
        # N spectator is spin diagonal. The pion sectors contain spin mixing.
        B3 = block_diag(np.kron(np.diag(np.linspace(0.15, 0.28, 2*cells)), np.eye(2)),
                        *(0.31*hermitian(rng, 2*cells) for _ in range(4)))
        b = block_diag(np.zeros((m, m)), B3)
        U = 0.41*hermitian(rng, m+n)  # intentionally asymmetric in spectator labels
        # L-independent pieces of the three-body F and G sewings. J0, Jr, Jl
        # are different here. Their definitions involve *only* regular pieces.
        f0 = block_diag(np.zeros((m, m)),
                        np.kron(np.diag(rng.uniform(-0.2, 0.3, n//2)), np.eye(2)))
        _, switch0 = switches(iso, np.ones(cells))
        g0 = block_diag(np.zeros((m, m)), np.kron(
            switch0[::2*cells, ::2*cells],
            np.kron(0.21*hermitian(rng, cells).real, np.eye(2))))
        q0 = f0+g0
        Jr, Jl = q0-f0@S, q0-adj(S)@f0
        J0 = q0-adj(S)@P@f0@S
        assert norm(Jl-adj(Jr)) < 1e-14 and norm(Jl-Jr) > 1e-2
        A, C = eye + b@Jr, eye + Jl@b
        Z = right_solve(solve(A, U), C)
        W = J0 + Jl@b@Jr
        Kp = solve(eye + Z@W, Z)
        K = S@Kp@adj(S)
        # Independent block expansion using only three-sector solves.
        u22, u23, u32, u33 = split(U, m)
        a, c, w = A[m:, m:], C[m:, m:], W[m:, m:]
        z23, z32 = right_solve(u23, c), solve(a, u32)
        z33 = right_solve(solve(a, u33), c)
        h = w @ solve(np.eye(n) + z33@w, np.eye(n))
        s = Y3@X3
        by_blocks = np.block([
            [u22-z23@h@z32, (z23-z23@h@z33)@adj(s)],
            [s@(z32-z33@h@z32), s@(z33-z33@h@z33)@adj(s)]])
        err_blocks = norm(K-by_blocks)
        assert err_blocks < 2e-14 and norm(K-adj(K)) < 1e-13
        assert norm(K-U) > 0.1 and norm(K[:m,:m]-u22) > 1e-4
        # Reconstruct from the underlying spin matrices in S,A space.
        reduced = X @ Kp @ adj(X)
        assert norm(K-Y@reduced@adj(Y)) < 1e-14
        widths = np.arange(len(X3)) < 2*cells
        mixed = reduced[:m, m:]
        assert min(norm(mixed[:, widths]), norm(mixed[:, ~widths])) > 0.01
        table = []
        for v in (-0.65, 0.32, 0.72):
            pole_f, pole_g = switches(iso, v*np.array([0.81, -0.32, 0.53]))
            F2 = np.diag(v*np.array([0.41, 0.41, -0.13, -0.13]))
            F = f0+block_diag(F2, pole_f)
            Q = F+g0+block_diag(np.zeros((m, m)), pole_g)
            id_err = max(norm(Q-Jr-F@S), norm(Q-Jl-adj(S)@F),
                         norm(Q-J0-adj(S)@P@F@S))
            D = solve(eye+b@Q, b)
            pair = solve(eye+b@F, b)
            raw_f = Q-Q@D@Q
            Fs = P@F - F@D@F
            L, R = P-D@F, P-F@D
            assert norm(Fs-F@L) < 1e-13 and norm(Fs-R@F) < 1e-13
            bridge_err = norm(C@raw_f@A - W-adj(S)@Fs@S)
            raw = solve(eye+(b+U)@Q, b+U)
            separated = D+(eye-D@Q) @ solve(eye+U@raw_f, U) @ (eye-Q@D)
            # Compare *connected* amplitudes including end factors on both sides.
            direct = X @ (raw - pair) @ adj(X)
            def converted(Ktrial):
                T = solve(eye+Ktrial@Fs, Ktrial)
                return X @ (D - pair + L@T@R) @ adj(X)
            new = converted(K)
            residuals = [norm(r) for r in split(new-direct, m)]
            T = nested(K, F2, Fs[m:, m:])
            det = np.linalg.det(eye + Q@(b+U))
            det_product = (np.linalg.det(eye+Q@b)*np.linalg.det(eye+W@Z)
                           *np.linalg.det(eye+Fs@K))
            det_err = float(abs(det_product/det - 1))
            # Between arbitrary external sources, test Eq. (5.1j).
            # Start directly with Q[1+(b+U)Q]^-1. Test the full matrix,
            # including the purely integral term and both end factors.
            prop = right_solve(Q, eye+(b+U)@Q)
            smooth = right_solve(W, eye+Z@W)
            pole = adj(S)@right_solve(Fs, eye+K@Fs)@S
            dressed = smooth+right_solve(solve(eye+W@Z, pole), eye+Z@W)
            prop_err = norm(prop-right_solve(solve(C,dressed),A))
            assert prop_err < 1e-11
            # Deliberately omit all regular sewings or reuse the input kernel.
            bare = norm(converted(S@U@adj(S))-direct)
            reused = norm(converted(U)-direct)
            row = dict(weight_scale=v, err_cut_identities=id_err,
                       err_separation=norm(raw-separated), err_bridge=bridge_err, err_correlator=prop_err,
                       err_22_23_32_33=residuals, err_det_relative=det_err,
                       err_nested=norm(T-solve(eye+K@Fs, K)),
                       err_no_regular_terms=bare, err_reuse_U=reused)
            assert max(id_err, bridge_err, row["err_separation"], *residuals,
                       det_err, row["err_nested"]) < 1e-11
            assert min(bare, reused) > 1e-3
            table.append(row)
        records[iso] = dict(err_block_formula=err_blocks, sym_minus_raw=norm(K-U),
                            fragment_test=fragment_check(iso),
                            K22_shift=norm(K[:m,:m]-u22), trials=table)
        print(f"    I={iso}  worst amplitude error "
              f"{max(max(r['err_22_23_32_33']) for r in table):.3e}, "
              f"det {max(r['err_det_relative'] for r in table):.3e}")
    OUT["test3_spectator_conversion"] = records


def angular_grid():
    """A tetrahedral rule exact for products of l=0,1 harmonics."""
    dirs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/np.sqrt(3)
    theta, phi = np.arccos(dirs[:, 2]), np.arctan2(dirs[:, 1], dirs[:, 0])
    h = np.array([np.sqrt(4*np.pi)*sph_harm_y(l, m, theta, phi)
                  for l, m in [(0, 0), (1,-1), (1,0), (1,1)]]).T
    x2 = np.kron(h, np.eye(2))
    y2 = adj(x2)/4
    assert norm(y2 @ x2-np.eye(8)) < 1e-14
    return dirs, x2, y2


def spinful_pair(qstar, beta, mass, waves):
    """Dimensionless pair matrix on four directions with lab-frame spin.

    The spin part of the boost from the lab to the pair rest frame follows
    Sec. 5. The tetrahedral rule is a test basis, not an angular convergence
    claim about the continuum Wigner rotations.
    """
    dirs, x, y = angular_grid()
    v = np.zeros((8, 2))
    v[4, 0], v[7, 0] = np.sqrt(1/3), -np.sqrt(2/3)
    v[2, 1], v[5, 1] = np.sqrt(2/3), -np.sqrt(1/3)
    S = np.diag([1., 1., 0, 0, 0, 0, 0, 0])
    P = v @ v.T
    star = waves[0]*S + waves[1]*P + waves[2]*(np.eye(8)-S-P)
    ga = np.sqrt(1+(qstar/mass)**2)
    gb = 1/np.sqrt(1-beta@beta)
    boosts = []
    for direction in dirs:
        q = qstar*direction
        glab = gb*(ga-beta@q/mass)
        ch = (1+gb+ga+glab)/np.sqrt(2*(1+gb)*(1+ga)*(1+glab))
        axis = np.cross(beta, q)
        if np.linalg.norm(axis) == 0:
            boosts.append(np.eye(2))
            continue
        a, b, c = axis / np.linalg.norm(axis)
        pauli = np.array([[c, a-1j*b], [a+1j*b, -c]])
        boosts.append(ch*np.eye(2) + 1j*np.sqrt(max(0, 1-ch**2))*pauli)
    lab_to_star = block_diag(*boosts)
    assert norm(lab_to_star @ adj(lab_to_star)-np.eye(8)) < 1e-14
    assert norm(lab_to_star-np.eye(8)) > 1e-4
    return adj(lab_to_star) @ x @ star @ y @ lab_to_star


def open_model(iso):
    """Finite open-channel quadrature in spin and spectator coordinates.

    Each point represents a pion-interchange orbit. Use two radial nodes
    for the first pion and four pair orientations per node. Phase space
    contains the identical-pion 1/2. The direction of the outer pion is
    sampled once. The second assignment has distinct spectator momenta.
    All PV and interaction values are test matrices, not QCD input.
    """
    rng = np.random.default_rng(17017465)
    MN, mp, E = 0.93892, 0.13957, 1.32
    assert MN+2*mp < E < MN+3*mp
    _, x2, y2 = angular_grid()
    q = np.sqrt((E**2-(MN+mp)**2)*(E**2-(MN-mp)**2))/(2*E)
    w2 = q/(8*np.pi*E)
    rho2 = -1j*w2*np.eye(8)
    pmax = np.sqrt(((E**2+mp**2-(MN+mp)**2)/(2*E))**2-mp**2)
    xs, ws = np.polynomial.legendre.leggauss(2)
    p, dp = (1+xs)*pmax/2, ws*pmax/2
    energy = np.sqrt(mp**2+p**2)
    s = E**2+mp**2-2*E*energy
    qpair = np.sqrt((s-(MN+mp)**2)*(s-(MN-mp)**2)/(4*s))
    # dmu_spectator times q*/(8pi E_pair), divided by two and by four angles.
    wrad = (p*p*dp/(4*np.pi**2*energy))*qpair/(8*np.pi*np.sqrt(s))
    weights = np.repeat(wrad/8, 4)
    cells = len(weights)
    X, Y = spectator_maps(iso, cells)
    W, exchange = switches(iso, weights)
    rho = -1j*W
    phi3 = np.tile(np.repeat(weights, 2), 2)
    phi = np.r_[np.full(8, w2/4), phi3]
    assert norm(adj(x2) @ np.diag(phi[:8]) @ x2 - 1j*rho2) < 1e-14
    # The transfer cut is assembled from (5.5), not inferred from A.
    rootW = np.sqrt(np.diag(W))
    cut = adj(X) @ np.diag(phi3) @ X
    gram_err = norm(W+exchange-cut)/norm(cut)
    right_err = norm(cut@Y-3*W@Y)/norm(cut)
    assert max(gram_err, right_err) < 1e-13

    axis = np.array([1., 2., 4.])/np.sqrt(21)
    # Generate the actual two pion arguments at which X is evaluated.
    # Boost the primary N from the N-pi CM to the total CM. The other pion
    # follows by momentum conservation. No two assignments coincide here.
    dirs, _, _ = angular_grid()
    pion1 = np.repeat(p[:,None]*axis, 4, axis=0)
    nucleon = []
    for pp, om, qp in zip(p, energy, qpair):
        beta = -axis*pp/(E-om)
        gamma = 1/np.sqrt(1-beta@beta)
        star = qp*dirs
        coeff = (gamma**2/(1+gamma))*(star@beta) + gamma*np.sqrt(MN**2+qp**2)
        nucleon.extend(star+coeff[:,None]*beta)
    nucleon = np.asarray(nucleon)
    pion2 = -pion1-nucleon
    def energy3(v, mass):
        return np.sqrt(mass**2+np.sum(v*v,axis=1))
    residual = norm(energy3(pion1,mp)+energy3(pion2,mp)+energy3(nucleon,MN)-E)
    separation = np.min(np.linalg.norm(pion1-pion2,axis=1))
    assert residual < 1.e-14 and separation > 1.e-4
    OUT["test4_kinematics"] = dict(E_star_GeV=E, p1_GeV=pion1.tolist(),
                                    p2_GeV=pion2.tolist(), pN_GeV=nucleon.tolist(),
                                    orbit_weight=weights.tolist(),
                                    closure_GeV=residual, min_separation_GeV=float(separation))
    pi_blocks = []
    for waves in [(0.30, -0.16, 0.50), (-0.21, 0.34, 0.18)]:
        pi_blocks.append(block_diag(*(spinful_pair(qp, axis*pp/(E-om), MN, waves)
                                       for qp, pp, om in zip(qpair, p, energy))))
    # N pair slots have fixed pion-exchange parity. In the second pion
    # assignment each spectator is sampled only once, with scalar pair input.
    ne, no = 0.31, -0.14
    Nslots = [no, ne] if iso == "1/2" else [ne, no]
    Bscaled = block_diag(*(k*np.eye(2*cells) for k in Nslots), *pi_blocks,
                         0.21*np.eye(2*cells), -0.27*np.eye(2*cells))
    pair_K = Bscaled/np.outer(rootW, rootW)
    coeff = switches(iso, np.ones(1))[1][::2, ::2]
    kernel = np.kron(0.42*hermitian(rng, cells).real, np.eye(2))
    Gpv = np.kron(coeff, kernel)*np.outer(rootW, rootW)
    assert norm(Gpv-adj(Gpv)) < 1e-14
    # Hermitian, non-commuting trial interactions with S and A transitions.
    # Flux factors here keep the linear systems well-scaled across channels.
    physical = 0.42*hermitian(rng, len(phi))/np.sqrt(np.outer(phi, phi))
    Yall = block_diag(y2, Y)
    K = Yall @ physical @ adj(Yall)
    assert norm(K-adj(K)) < 1e-13*norm(K)
    assert norm(physical[:8, 8:8+2*cells]) > 0 and norm(physical[:8, 8+2*cells:]) > 0
    return K, physical, pair_K, rho2, rho, Gpv, exchange, phi, x2, X, Y, gram_err, right_err


def test_summed_unitarity():
    """Full and connected optical relations, with identical-input controls."""
    print("\n[4] Optical theorem after both external spectator sums")
    records = {}
    for iso in ("1/2", "3/2"):
        (K, physical, pair_K, rho2, rho, Gpv, exchange, phi, x2, X, Y,
         gram_err, right_err) = open_model(iso)
        m, n = len(rho2), len(rho)
        eye = np.eye(n)
        rootphi = np.sqrt(np.outer(phi, phi))

        # Independent reference only for this all-open, purely imaginary r.
        # Absorb the PV switches into the pair kernel, then work entirely in
        # physical coordinates. No spectator L, R, f or T enters this solve.
        V = solve(eye + pair_K@Gpv, pair_K)
        reduced_K = physical + block_diag(np.zeros((m, m)), X@V@adj(X))
        kflux = rootphi*reduced_K
        reference = solve(np.eye(len(phi))-1j*kflux, kflux)
        assert norm(kflux-adj(kflux)) < 1e-12

        def run(control="standard"):
            # Only the named ingredient changes. Standard always retains 1/3.
            pair_input = np.zeros_like(pair_K) if control == "K2_zero" else pair_K
            G = Gpv if control == "omit_switch_cut" else Gpv - 1j*exchange
            M2 = solve(eye + pair_input@rho, pair_input)
            D = -solve(eye+M2@G, M2@G@M2)
            d = M2 + D
            c = 1.0 if control == "replace_thirds" else 1/3
            L, R = c*eye - d@rho, c*eye - rho@d
            f = rho@L
            assert norm(f-R@rho) < 1e-13*norm(f)
            Ktrial = K.copy()
            if control == "K23_zero":
                Ktrial[:m, m:] = Ktrial[m:, :m] = 0
            T = nested(Ktrial, rho2, f)
            direct = solve(np.eye(n+m) + Ktrial@block_diag(rho2, f), Ktrial)
            assert norm(T-direct) < 1e-11*norm(T)
            T22, T23, T32, T33 = split(T, m)
            if control == "swap_LR":
                L, R = R, L
            ext = X.copy()
            if control == "only_N":
                ext[:, n//3:] = 0
            # Eqs. (6.4a,b): FULL external sums on the three-particle sides.
            M22 = x2 @ T22 @ adj(x2)
            M23 = x2 @ T23 @ R @ adj(ext)
            M32 = ext @ L @ T32 @ adj(x2)
            M33 = ext @ (D + L@T33@R) @ adj(ext)
            Mconn = np.block([[M22, M23], [M32, M33]])
            disc = block_diag(np.zeros_like(M22), ext @ M2 @ adj(ext))
            full = Mconn + disc
            # The phase-space weights contain the pion factorial exactly once.
            # Evaluate in unit-flux normalization to compare the four blocks.
            A = rootphi*full
            C = rootphi*Mconn
            B = rootphi*disc
            rhs = 2j*adj(A)@A
            delta = A - adj(A) - rhs
            rel = norm(delta)/norm(rhs)
            # Equivalent connected optical relation, displaying the terms
            # that would be lost if the disconnected amplitude were dropped.
            rhs_conn = 2j*(adj(C)@C + adj(B)@C + adj(C)@B)
            rhs_conn += 2j*adj(B)@B - (B-adj(B))
            err_conn = norm(C-adj(C)-rhs_conn)/norm(rhs_conn)
            # Check separately with the unscaled physical phase-space measure.
            physical_rhs = 2j*adj(full)@np.diag(phi)@full
            physical_err = full-adj(full)-physical_rhs
            by_block = [norm(l)/norm(r) if norm(r) > 0 else norm(l)
                        for l, r in zip(split(physical_err, m), split(physical_rhs, m))]
            cut = adj(X)@np.diag(phi[m:])@X
            cut_resid = adj(Y) @ (-im_op(f) - adj(L)@cut@L) @ Y
            F = block_diag(rho2, f)
            intermediate_rhs = -2j*adj(T)@im_op(F)@T
            err_T = norm(T-adj(T)-intermediate_rhs)/norm(intermediate_rhs)
            if control in ("standard", "K23_zero", "K2_zero"):
                assert max(rel, *by_block, err_conn, err_T) < 1e-11
                assert norm(cut_resid) < 1e-12*norm(f)
                if control == "K23_zero":
                    assert norm(M23)+norm(M32) == 0
                    assert norm(T22-solve(np.eye(m)+K[:m, :m]@rho2, K[:m, :m])) < 1e-11
                if control == "standard":
                    assert norm(A-reference) < 1e-11*norm(reference)
                    assert norm(d@rho-rho@d) > 1e-3
                    assert min(norm(v) for v in (M22, M23, M32, M33, disc)) > 0
            return dict(rel_full=rel, abs_full_flux=norm(delta), rel_connected=err_conn,
                        rel_physical_direct=norm(A-reference)/norm(reference),
                        rel_physical_blocks=by_block, rel_T=err_T,
                        normalized_cut_residual=norm(cut_resid)/norm(f),
                        err_if_disconnected_dropped=norm(C-adj(C)-2j*adj(C)@C),
                        commutator=norm(d@rho-rho@d))

        baseline = run()
        controls = {case: run(case)["rel_full"] for case in
                    ("swap_LR", "omit_switch_cut", "replace_thirds", "only_N")}
        assert min(controls.values()) > 1e-5
        assert baseline["err_if_disconnected_dropped"] > 1e-4
        # Turning off the three-sector cut in the nested equation leaves QC2.
        closed = nested(K, rho2, np.zeros_like(rho))
        elastic = solve(np.eye(m) + K[:m, :m]@rho2, K[:m, :m])
        assert norm(closed[:m, :m]-elastic) < 1e-11
        records[iso] = dict(standard=baseline, controls=controls,
                            zero_K23_rel=run("K23_zero")["rel_full"],
                            zero_K2_rel=run("K2_zero")["rel_full"],
                            zero_f_err=norm(closed[:m, :m]-elastic),
                            gram_rel=gram_err, cut_on_Y_rel=right_err)
        print(f"    I={iso}  relative full {baseline['rel_full']:.3e}, "
              f"connected {baseline['rel_connected']:.3e}, swap {controls['swap_LR']:.3e}")
    OUT["test4_summed_unitarity"] = records


def test_scalar_quadrature():
    """A smooth scalar kernel, not the on-shell exchange cut used in [4].

    Split at the pair threshold and use square-root coordinates on each side.
    Store matrices in a square-root-weight basis so that every internal
    momentum has precisely one integration measure, including in R rho_H.
    """
    print("\n[5] Scalar quadrature, intermediate T identity")
    MN, mp, E = 0.93892, 0.13957, 1.32
    low, threshold = 2.5*mp**2, 4*mp**2
    def p_at(sigma):
        return np.sqrt(((E**2+MN**2-sigma)/(2*E))**2-MN**2)
    pc, pmax = p_at(threshold), p_at(low)
    q2 = np.sqrt((E**2-(MN+mp)**2)*(E**2-(MN-mp)**2))/(2*E)
    r2 = np.array([[-1j*q2/(8*np.pi*E)]])
    A = np.array([[12.0 + 18.0/(E-MN)]])
    rows = []
    for n in [6, 10, 14, 18, 24, 32, 48, 64]:
        # n is the total number of nodes. Both sides get n/2 nodes.
        x, w = np.polynomial.legendre.leggauss(n//2)
        u = (x+1)/2
        p = np.r_[pc-pc*u*u, pc+(pmax-pc)*u*u]
        dp = np.r_[pc*u*w, (pmax-pc)*u*w]
        om = np.sqrt(MN**2+p**2)
        sigma = E**2 - 2*E*om + MN**2
        H = J_smooth((sigma-low)/(threshold-low))
        root = np.sqrt(p*p*dp/(4*np.pi**2*om))
        qabs = np.sqrt(abs(sigma/4-mp**2))
        rt = np.where(sigma >= threshold, -1j*qabs, qabs)/(8*np.pi*np.sqrt(sigma))
        rh = np.diag(H*rt)
        k0 = 0.5*25/(1+0.3*(sigma-threshold))  # unshifted, identical pair
        M2 = np.diag(k0/(1+rt*k0))
        G = -np.outer(H*root, H*root)/(p[:, None]**2+p[None, :]**2+4*mp**2)
        d = solve(np.eye(n)+M2@G, M2)
        L, R = np.eye(n)/3-d@rh, np.eye(n)/3-rh@d
        f = rh@L
        assert norm(f-R@rh) < 1e-14
        B = 1.5*root[None, :]
        K = np.block([[A, B], [B.T, 5*np.outer(root, root)]])
        T = nested(K, r2, f)
        F = block_diag(r2, f)
        val = T[0, 0]
        residual = norm(T-adj(T)+2j*adj(T)@im_op(F)@T)
        assert residual < 1e-10
        rows.append(dict(N_r=n, Re_T22=float(val.real), Im_T22=float(val.imag),
                         T_identity_abs=residual))
    ref = complex(rows[-1]['Re_T22'], rows[-1]['Im_T22'])
    for row in rows:
        row['abs_diff_vs_64'] = abs(complex(row['Re_T22'], row['Im_T22'])-ref)
        print(f"    n={row['N_r']:2d}  |T22-T22(64)|={row['abs_diff_vs_64']:.3e}")
    assert rows[-2]['abs_diff_vs_64'] < 1e-9
    OUT["test5_inteq_convergence"] = rows


def test_mixed_support():
    """Keep both open and subthreshold spectator momenta at E*=1.32 GeV.

    In this control the extra nodes communicate with the open ones through
    the mixed and 33 kernels. The PV switch between the two sets is chosen
    to be zero, permitting an independent elimination in physical variables.
    """
    print("\n[8] Mixed support, closed pair nodes in the full amplitude")
    M, m, E = 0.93892, 0.13957, 1.32
    # Two Gauss nodes across each closed-pair interval. Use s waves only
    # there (one N-even slot and two N-pi isospins), with both lab spins.
    def closed_nodes(ms, ma, mb, low, qcot):
        high = (ma+mb)**2
        def p_of(s):
            return np.sqrt(((E*E+ms*ms-s)/(2*E))**2-ms*ms)
        lo, hi = p_of(high), p_of(low)
        x, w = np.polynomial.legendre.leggauss(2)
        p = (lo+hi)/2+(hi-lo)*x/2
        om = np.sqrt(p*p+ms*ms)
        sigma = E*E+ms*ms-2*E*om
        H = J_smooth((sigma-low)/(high-low))
        kappa = np.sqrt((high-sigma)*(sigma-(ma-mb)**2)/(4*sigma))
        # Spectator measure absorbed into r and the inverse of the pair
        # matrix (one inverse weight in a spectator delta in the latter).
        measure = (hi-lo)*w*p*p/(8*np.pi**2*om)
        unit = measure/(8*np.pi*np.sqrt(sigma))
        return np.repeat(np.array([unit*qcot, unit*kappa, H]), 2, axis=1)
    low_pi = sigma_pi_min_mod(E,M,m)
    inv0, rt, H = np.hstack([closed_nodes(M,m,m,2.5*m*m,.12),
                             closed_nodes(m,M,m,low_pi,-.40),
                             closed_nodes(m,M,m,low_pi,.60)])
    nc = len(H)
    assert np.all((0 < H) & (H < 1))
    rc = np.diag(H*rt)
    shift = (1-H)*rt
    records = {}
    for iso in ("1/2", "3/2"):
        (K, physical, pair, rho2, ro, Gpv, exchange, phi, x2, X, Y,
         _, _) = open_model(iso)
        no, n2 = len(ro), len(rho2)
        rng = np.random.default_rng(338908)
        # A Hermitian extension of the input before spectator projection.
        koc = (.46*random_matrix(rng,len(phi),nc))/np.sqrt(np.outer(phi,rt))
        kcc = (.18*hermitian(rng,nc))/np.sqrt(np.outer(rt,rt))
        coupling = block_diag(adj(x2)/4,Y)@koc
        Kext = np.block([[K,coupling],[adj(coupling),kcc]])
        Xext = np.hstack([X,np.zeros((len(X),nc))])
        # Reference: unshifted pair convention and a closed-space Schur
        # complement, followed by a direct solve in physical variables.
        dc = np.diag(1/(inv0+rt))
        fc = rc/3 - rc@dc@rc
        effective = physical-koc@fc@solve(np.eye(nc)+kcc@fc,adj(koc))
        V = solve(np.eye(no)+pair@Gpv,pair)
        rootphi = np.sqrt(np.outer(phi,phi))
        u = rootphi*(effective + block_diag(np.zeros((n2,n2)),X@V@adj(X)))
        reference = solve(np.eye(len(u))-1j*u,u)
        # Compare the separate nested route, now with shifted pair inputs.
        Rho = block_diag(ro,rc)
        G = block_diag(Gpv-1j*exchange,np.zeros((nc,nc)))
        eye = np.eye(no+nc)
        def nested_result(duplicate=False):
            closed_pair = np.diag(1/(inv0 + shift + H*rt + int(duplicate)*shift))
            M2 = block_diag(solve(np.eye(no)+pair@ro, pair), closed_pair)
            D = -solve(eye+M2@G,M2@G@M2)
            L, R = eye/3-(M2+D)@Rho, eye/3-Rho@(M2+D)
            T = nested(Kext,rho2,Rho@L)
            T22,T23,T32,T33 = split(T,n2)
            conn = np.block([[x2@T22@adj(x2), x2@T23@R@adj(Xext)],
                             [Xext@L@T32@adj(x2),Xext@(D+L@T33@R)@adj(Xext)]])
            disc = block_diag(np.zeros((n2,n2)),Xext@M2@adj(Xext))
            A = rootphi*(conn+disc)
            rhs = 2j*adj(A)@A
            return norm(A-reference)/norm(reference), norm(A-adj(A)-rhs)/norm(rhs)
        residual, optical = nested_result()
        wrong, wrong_optical = nested_result(True)
        change = norm(rootphi*(effective-physical))
        assert max(optical,residual,wrong_optical) < 1.e-11
        assert change > 1e-3 and wrong > 1e-5
        records[iso] = dict(rel_reference=residual, rel_optical=optical,
                            rel_double_count=wrong, rel_optical_double_count=wrong_optical,
                            max_elimination_change_flux=change)
        print(f"    I={iso} reference {residual:.3e}, optical {optical:.3e}, "
              f"duplicate shift {wrong:.3e} (optical {wrong_optical:.3e})")
    OUT["test8_mixed_support"] = dict(E_star=E, H=H.tolist(), comparisons=records)


def test_ordered_pv():
    """One ordered off-diagonal sewing, Eq. (5.1d), at N spectator p=0.

    Divide out the outer spectator weight, the lab-spin delta and a fixed
    isospin factor. Use the positive-energy TOPT denominator before changing
    to other off-shell extensions. In the open pion pair the only singularity
    is the Cauchy pole at k=q. Calculate the PV integral of the original
    function independently of both the projected F and the discrete switch.
    """
    from scipy.integrate import quad
    print("\n[7] Reprojection and an ordered PV switch integral")
    M, m, E = 0.93892, 0.13957, 1.32
    W = E-M
    q2 = W*W/4 - m*m
    q = np.sqrt(q2)
    low = sigma_pi_min_mod(E, M, m)
    high = (M+m)**2
    pmax = np.sqrt(((E*E+m*m-low)/(2*E))**2-m*m)
    plateau = np.sqrt(((E*E+m*m-high)/(2*E))**2-m*m)
    assert 0 < q < plateau < pmax and W > 2*m
    # Right leg in N-spectator coordinates. The coefficient at k=q is one.
    def radial(k):
        x = (k**2-q2)/(m*m)
        return 1. + 0.6*x + 0.15*x*x

    def cutoff(k):
        sig = E**2-2*E*np.sqrt(k*k+m*m)+m*m
        return J_smooth((sig-low)/(high-low))**2

    records = []
    for ell in (0, 1):
        # The angular average of the product of harmonics is (k/q)^(2 l);
        # the same is true over each complete cubic shell for l=0 or l=1.
        def smooth(k):
            om = np.sqrt(k*k+m*m)
            return -(k*k/(2*np.pi**2))*(k*k/q2)**ell*cutoff(k)*(W+2*om)/(16*om**2*(k+q))
        def pv(z):
            v, err = quad(lambda k: smooth(k)*z(k), 0., pmax, weight="cauchy",
                          wvar=q, epsabs=2e-14, epsrel=2e-13, limit=200)
            return v, err
        j_r, err_j = pv(radial)
        sub, err_f = pv(lambda k: 1.)
        # Check the PV difference by a regular integral after cancellation.
        def regular(k):
            x = (k**2-q2)/(m*m)
            return smooth(k)*(k+q)/(m*m)*(.6+.15*x)
        finite, _ = quad(regular, 0., pmax, points=[plateau], epsabs=2e-14, epsrel=2e-13)
        assert abs(finite-j_r+sub) < 1e-12
        rows = []
        for mL in (6, 10, 14, 20, 30, 40, 60, 80, 120, 160, 240):
            L = mL/m
            step = 2*np.pi/L
            n = int(np.floor(pmax/step))
            ns = np.arange(-n, n+1)
            # Keep complete shells. Sum k_z^2 directly so the l=1 result also
            # checks the cubic average used only in the radial subtraction.
            nx, ny, nz = np.meshgrid(ns, ns, ns, indexing="ij", sparse=True)
            r2 = (nx*nx+ny*ny+nz*nz)*(step*step)
            a2 = np.ones_like(r2) if ell == 0 else np.broadcast_to(3*nz*nz*(step*step)/q2, r2.shape)
            idx = r2 <= pmax*pmax
            r = np.sqrt(r2[idx])
            om = np.sqrt(r*r+m*m)
            assert np.min(np.abs(W-2*om)) > 1e-10
            wt = a2[idx]*cutoff(r)/(4*om*om*(W-2*om)*L**3)
            switch = np.sum(wt*radial(r))
            projected = np.sum(wt)-sub
            error = float(abs(switch-projected-j_r))
            wrong = float(abs(switch-projected))
            rows.append(dict(m_pi_L=mL, switch_sum=float(switch),
                             projected_F=float(projected), err_with_PV=error, err_omit_PV=wrong))
            print(f"    ell={ell} mpL={mL:3d} J_R={j_r:+.9f}, err={error:.3e}, omit={wrong:.3e}")
        assert rows[-1]["err_with_PV"] < 2.e-9
        assert rows[-1]["err_omit_PV"] > 8.e-3
        assert rows[-1]["err_with_PV"] < 1.e-4*rows[0]["err_with_PV"]
        records.append(dict(ell=ell, q_GeV=float(q), p_max_GeV=float(pmax), J_R=j_r,
                            projected_subtraction=sub, quadrature_error_est=max(err_j, err_f),
                            regular_integral_difference=abs(finite-j_r+sub), scan=rows))
    OUT["test7_ordered_PV"] = records


if __name__ == "__main__":
    test_cutoffs_and_nonoverlap()
    test_tree_2to3_grid()
    test_spectator_conversion()
    test_summed_unitarity()
    test_scalar_quadrature()
    test_pair_subtraction_and_overlap()
    test_ordered_pv()
    test_mixed_support()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_part2_results.json")
    with open(out_path, "w") as f:
        json.dump(OUT, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {out_path}")
