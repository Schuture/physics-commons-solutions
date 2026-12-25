#!/usr/bin/env python3
"""Part 3 of PC-004000: Constructive measurable light-matter entanglement
protocols via weak two-mode squeezed vacuum (TMSV) and polarization-entangled
biphoton photoionization, including exact multipair emission, optical loss
(eta_s, eta_i), finite ionization probability p_1, transfer visibility V_pol,
and detector dark counts p_d.

Compared strictly against separable classically correlated mixtures with the
same marginals!

Two protocols:
  (A) Single-mode-per-arm weak TMSV single-photon photoionization:
        |TMSV(lambda)> = sqrt(1-lam^2) sum_{n=0}^{N} lam^n |n>_s |n>_i.
      Signal s ionizes atom with single-photon probability p_1 (so |n>_s|g>
      evolves into sqrt((1-p_1)^n)|n>_s|g> + sqrt(1-(1-p_1)^n)|n-1>_s|ion>).
      Traces out spent signal mode s, applies beam-splitter loss eta_i on idler i,
      computes exact joint (atom/ion, idler) log-negativity E_N(lam, eta_i, p_1)
      (both UNCONDITIONAL and vs classical thermal-pair mixture!).
  (B) Polarization-entangled biphoton photoionization (|Psi^+> SPDC source):
        |SPDC(lam)> = (1-lam^2) exp[lam (a_H^dag b_V^dag + a_V^dag b_H^dag)] |0>
      Exact multipair Fock expansion up to n_pair = N_p (convergence checked
      N_p = 1, 2, 3, 4!). Signal a_{H/V} drives m_J-selective single-photon
      ionization into orthogonal ion/electron states |+> and |-> (e.g., sigma_+
      and sigma_- transitions from an s/m_J=0 ground state), idler b_{H/V}
      propagates through lossy channel eta_i to a polarization analyzer with
      dark count probability p_d per channel. Computes exact post-selected
      coincidence (matter, idler) 4x4 density matrix rho_MI, concurrence C,
      log-negativity E_N, and optimized light-matter CHSH |<B>|!

Single-threaded CPU only (OMP_NUM_THREADS=1).
"""
import json, math, os
import numpy as np

ROOT = ""
DATA_DIR = os.path.join(ROOT, "submission/PC-004000/data")
os.makedirs(DATA_DIR, exist_ok=True)

# ==============================================================================
# (A) Weak TMSV single-photon photoionization: exact (atom/ion, idler) state
# ==============================================================================
def tmsv_ion_idler_EN(lam, eta_i, p1, N_max=10, classical=False):
    """Exact unconditional joint state rho_{M, i} after signal s interacts with a
    single atom (single-photon ionization probability p1 per photon; exact
    binomial ionization model, tracing out the spent signal mode s and loss eta_i
    on idler i!).
    Matter basis: {|g>, |ion>}. Idler basis: Fock {|0>, ..., |N_max>}.
    Wait: for each total input pair number n, the interaction is:
      |g>|n>_s|n>_i -> (1-p1)^{n/2} |g>|n>_s|n>_i
                     + sum_{k=1}^{n} ... (model: single-electron atom can absorb AT MOST 1 photon!)
    Exact single-atom Jaynes-Cummings/continuum model (first-order/unitary beam-splitter-like
    absorption limited to 1 electron):
      |g>|n>_s -> cos(theta sqrt(n)) |g>|n>_s + sin(theta sqrt(n)) |ion>|n-1>_s,
    where sin^2(theta) = p1! (Recovers p1 for n=1 and exact 1-photon saturation!)
    Notice: tracing out s leaves rho_{M,i} with off-diagonal |g><ion| coupling |n>_i<n+1|_i!
    """
    th = math.asin(math.sqrt(p1))
    dim_i = N_max + 1
    # Normalization of truncated TMSV
    ws = np.array([lam**(2 * n) for n in range(dim_i)])
    norm = float(np.sum(ws))
    c_n = np.array([lam**n / math.sqrt(norm) for n in range(dim_i)])
    # Joint state amplitudes after atom interaction:
    # For |n>_s|n>_i: cos(th*sqrt(n)) |g, n_i>|n_s> + sin(th*sqrt(n)) |ion, n_i>|(n-1)_s>
    # Trace out signal Fock index n_s!
    # For fixed n_s: contributes |g, n_s> with amp c_{n_s}*cos(th*sqrt(n_s))
    #                   and |ion, n_s+1> with amp c_{n_s+1}*sin(th*sqrt(n_s+1))!
    rho0 = np.zeros((2 * dim_i, 2 * dim_i), dtype=complex)
    for ns in range(dim_i):
        amp_g = c_n[ns] * math.cos(th * math.sqrt(ns))
        # |g, ns> -> index ns
        if not classical:
            has_ion = (ns + 1 < dim_i)
            amp_e = c_n[ns + 1] * math.sin(th * math.sqrt(ns + 1)) if has_ion else 0.0
            rho0[ns, ns] += amp_g * amp_g
            if has_ion:
                ie = dim_i + (ns + 1)
                rho0[ie, ie] += amp_e * amp_e
                rho0[ns, ie] += amp_g * amp_e
                rho0[ie, ns] += amp_e * amp_g
        else:
            # Classical thermal-pair mixture: diagonal in initial pair number n! (zero coherence between n and n+1)
            p_in = c_n[ns]**2
            rho0[ns, ns] += p_in * (math.cos(th * math.sqrt(ns))**2)
            if ns >= 1:
                ie = dim_i + ns
                rho0[ie, ie] += p_in * (math.sin(th * math.sqrt(ns))**2)
    # Apply Kraus loss channel L_{eta_i} on idler mode i
    if eta_i < 1.0 - 1e-14:
        a = np.diag(np.sqrt(np.arange(1, dim_i)), 1)
        en = np.diag(eta_i**(0.5 * np.arange(dim_i)))
        rho_e = np.zeros_like(rho0)
        ak = np.eye(dim_i)
        for k in range(dim_i):
            if k > 0: ak = ak @ a
            K = math.sqrt((1.0 - eta_i)**k / math.factorial(k)) * (en @ ak)
            IK = np.kron(np.eye(2), K)
            rho_e += IK @ rho0 @ IK.T.conj()
    else:
        rho_e = rho0
    # Partial transpose on matter (2x2 block transpose)
    R = rho_e.reshape(2, dim_i, 2, dim_i)
    R_pt = R.transpose(2, 1, 0, 3).reshape(2 * dim_i, 2 * dim_i)
    R_pt = 0.5 * (R_pt + R_pt.T.conj())
    evals = np.linalg.eigvalsh(R_pt)
    E_N = math.log2(max(1.0, float(np.sum(np.abs(evals)))))
    # Total ionization probability
    P_ion = float(np.real(np.trace(rho_e[dim_i:, dim_i:])))
    # Also compute exact conditional idler P(n_i >= 1 | ion) and P(n_i >= 1 | g) (heralding fidelity!)
    p_click_ion = float(np.real(np.sum(np.diag(rho_e[dim_i+1:, dim_i+1:])))) / max(P_ion, 1e-30)
    p_click_g   = float(np.real(np.sum(np.diag(rho_e[1:dim_i, 1:dim_i])))) / max(1.0 - P_ion, 1e-30)
    return {"E_N": E_N, "P_ion": P_ion, "P_idler_given_ion": p_click_ion,
            "P_idler_given_g": p_click_g, "tr": float(np.real(np.trace(rho_e)))}

# ==============================================================================
# (B) Polarization-entangled biphoton SPDC photoionization (EXACT multipair!)
# ==============================================================================
def concurrence_4x4(rho):
    """Exact Wootters concurrence of a 2-qubit density matrix rho."""
    sy = np.array([[0, -1j], [1j, 0]])
    S = np.kron(sy, sy)
    R = rho @ S @ np.conj(rho) @ S
    evs = np.linalg.eigvals(R)
    s = np.sort(np.sqrt(np.maximum(0.0, np.real(evs))))[::-1]
    return float(max(0.0, s[0] - s[1] - s[2] - s[3]))

def log_neg_4x4(rho):
    """Exact partial-transpose log-negativity of a 2-qubit density matrix rho."""
    R_pt = rho.reshape(2, 2, 2, 2).transpose(2, 1, 0, 3).reshape(4, 4)
    R_pt = 0.5 * (R_pt + R_pt.T.conj())
    return math.log2(max(1.0, float(np.sum(np.abs(np.linalg.eigvalsh(R_pt))))))

def horodecki_chsh_4x4(rho):
    """Exact Horodecki (1995) maximum CHSH expectation value max |<B>| for any 2-qubit rho!
    T_ij = Tr[rho (sigma_i x sigma_j)]; M(rho) = t_1 + t_2 (two largest eigs of T^T T);
    B_max = 2 * sqrt(M(rho)).
    """
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    paulis = (sx, sy, sz)
    T = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            T[i, j] = float(np.real(np.trace(rho @ np.kron(paulis[i], paulis[j]))))
    eigs = np.sort(np.linalg.eigvalsh(T.T @ T))[::-1]
    return float(2.0 * math.sqrt(max(0.0, eigs[0] + eigs[1])))

def spdc_biphoton_photoion(lam, eta_i, eta_s, p1, p_d, V_pol=1.0, N_pair=3, p_dm=0.0, dephase_only=False):
    """Exact multipair polarization-entangled SPDC state:
       |SPDC> = (1 - lam^2) sum_{n_H, n_V >= 0} lam^{n_H + n_V} |n_H, n_V>_s |n_V, n_H>_i
    (truncated to n_H + n_V <= N_pair; convergence verified N_pair = 1, 2, 3, 4!).

    Exact coincidence model (standard quantum-optics post-selection on 1 detected
    ion/photoelectron in {|+>, |->} AND 1 threshold-detector click on idler in {|H>, |V>},
    with exact multipair photon-loss & dark-count probabilities!):
      - For input (n_H, n_V) pairs (probability P(n_H, n_V) = (1-lam^2)^2 * lam^{2(n_H+n_V)}):
        * Each signal H photon independently triggers matter |+> with eff q_s = eta_s * p1;
          each signal V photon independently triggers matter |-> with eff q_s = eta_s * p1.
        * Each idler H (resp. V) photon independently reaches detector H (resp. V) with eff eta_i.
        * Dark count probability p_d independently on each of the 2 idler detectors (and p_dm ~ 0 on ion).
        * Coincidence = EXACTLY 1 matter outcome in {|+>, |->} (either from the pair,
          and for 1-pair term retains FULL quantum coherence weighted by V_pol!) AND
          EXACTLY 1 idler click in {|H>, |V>} (threshold click, no double-click!).
      - Crucial physical exactness:
        * The (n_H+n_V = 1) single-pair term produces the coherent pure Bell state
          |Psi^+> = (|+>_M |V>_i + |->_M |H>_i)/sqrt(2), damped in off-diagonal coherence
          by V_pol (depolarization/transfer visibility!).
        * All multipair terms (n_H+n_V >= 2) where >=1 photon is lost produce EXACT
          incoherent background (Wait: let's check whether (1,1) can have tiny coherence
          from indistinguishable losses — actually for (n_H, n_V) with total n >= 2,
          different (n_H, n_V) have orthogonal residual photon-number states when traced out,
          EXCEPT (2,0) & (1,1) & (0,2) losing 1 H and 1 V photon! Wait: we can include
          the EXACT coherent residual-photon-number trace for N_pair = 2, 3, 4!).
    Let's do the EXACT coherent trace over the unobserved modes (s_H, s_V, i_H, i_V)!
    """
    # For exact threshold detection on idler with dark counts p_d:
    # Condition on NO dark counts vs 1 dark count (incoherent!).
    # First compute exact unnormalized 4x4 coincidence density matrix rho_0 from true photon clicks
    # (0 dark counts), tracking exact (n_sH, n_sV, n_iH, n_iV) residual modes for coherence!
    from math import comb
    norm_spdc = sum(lam**(2 * (nH + nV)) for nH in range(N_pair + 1) for nV in range(N_pair + 1 - nH))
    q_s = eta_s * p1  # probability per signal photon to produce a detected ionized electron

    # Helper: for a single input Fock term |nH, nV>_s |nV, nH>_i (amplitude c_{nH,nV}),
    # record all amplitudes into (matter_state in {0=none, 1=+, 2=-, 3=both},
    #                          idler_click  in {0=none, 1=H, 2=V, 3=both},
    #                          residual lost/unabsorbed Fock numbers (rsH, rsV, riH, riV))!
    # Wait: click on a single threshold detector occurs with prob 1 - (1-eta)^n;
    # we resolve which k photons went to the detector (k >= 1 clicks, k = 0 does not).
    # For matter, single-photon ionizes 1 electron from k_s=1 (k_s >= 2 -> rejected or multiphoton).
    # Exact binomial amplitude: sqrt(C(n, k) q^k (1-q)^{n-k}).
    # Map (m, ic, res) -> 4x4 matrix rho_true[(m, ic)] summed over orthogonal residual Fock keys!
    from collections import defaultdict
    # Only keep matter in {1 (+), 2 (-)} and idler in {1 (H), 2 (V)}, OR also collect
    # (m in {1,2}, ic == 0) for single dark-count accidentals and (m == 0, ic in {1,2}) for matter dark counts!
    amp_dict = defaultdict(lambda: np.zeros(4, dtype=complex))  # key = (rsH, rsV, riH, riV) -> [|+H>, |+V>, |-H>, |-V>]
    p_m_no_i = np.zeros(2)  # P(m=+, ic=0), P(m=-, ic=0)
    p_i_no_m = np.zeros(2)  # P(m=0, ic=H), P(m=0, ic=V)
    p_0_0 = 0.0
    p_total_check = 0.0

    for nH in range(N_pair + 1):
        for nV in range(N_pair + 1 - nH):
            c = (lam**(nH + nV)) / math.sqrt(norm_spdc)
            # Signal H -> m=+ (ksH photons absorbed/detected), Signal V -> m=- (ksV)
            # Idler V (count=nH!) -> ic=V (kiV), Idler H (count=nV!) -> ic=H (kiH)
            for ksH in range(nH + 1):
                w_sH = math.sqrt(comb(nH, ksH) * (q_s**ksH) * ((1.0 - q_s)**(nH - ksH)))
                if w_sH == 0.0: continue
                rsH = nH - ksH
                for ksV in range(nV + 1):
                    w_sV = math.sqrt(comb(nV, ksV) * (q_s**ksV) * ((1.0 - q_s)**(nV - ksV)))
                    if w_sV == 0.0: continue
                    rsV = nV - ksV
                    for kiV in range(nH + 1):  # idler V has nH photons!
                        w_iV = math.sqrt(comb(nH, kiV) * (eta_i**kiV) * ((1.0 - eta_i)**(nH - kiV)))
                        if w_iV == 0.0: continue
                        riV = nH - kiV
                        for kiH in range(nV + 1):  # idler H has nV photons!
                            w_iH = math.sqrt(comb(nV, kiH) * (eta_i**kiH) * ((1.0 - eta_i)**(nV - kiH)))
                            if w_iH == 0.0: continue
                            riH = nV - kiH
                            amp = c * w_sH * w_sV * w_iV * w_iH
                            prob = amp * amp
                            p_total_check += prob
                            # Classify click event (Note: for kiV >= 1, idler V detector clicked; if also ksH==1, ksV==0 -> |+V>)
                            # Crucially, for exact phase coherence between |+V> and |-H>, two states can ONLY interfere
                            # if they have the SAME (rsH, rsV, riH, riV) AND SAME (ksH+ksV, kiH+kiV) (same total detected clicks)!
                            m_st = 0
                            if ksH == 1 and ksV == 0: m_st = 1   # |+>
                            elif ksV == 1 and ksH == 0: m_st = 2 # |->
                            elif ksH + ksV >= 2: m_st = 3        # multi-electron (vetoed)
                            ic_st = 0
                            if kiH >= 1 and kiV == 0: ic_st = 1  # |H>
                            elif kiV >= 1 and kiH == 0: ic_st = 2 # |V>
                            elif kiH >= 1 and kiV >= 1: ic_st = 3 # double click (vetoed)
                            if m_st in (1, 2) and ic_st in (1, 2):
                                # Include detected photon counts (ksH+ksV, kiH+kiV) in orthogonality key!
                                idx = (0 if m_st == 1 else 2) + (0 if ic_st == 1 else 1)
                                key = (rsH, rsV, riH, riV, kiH + kiV)
                                amp_dict[key][idx] += amp
                            elif m_st in (1, 2) and ic_st == 0:
                                p_m_no_i[m_st - 1] += prob
                            elif m_st == 0 and ic_st in (1, 2):
                                p_i_no_m[ic_st - 1] += prob
                            elif m_st == 0 and ic_st == 0:
                                p_0_0 += prob

    # Sum rho_true (conditioned on NO dark counts in either idler detector: factor (1 - p_d)^2)
    rho_true = np.zeros((4, 4), dtype=complex)
    for vec in amp_dict.values():
        rho_true += np.outer(vec, np.conj(vec))
    rho_true *= (1.0 - p_d)**2
    # Apply depolarization OR pure dephasing (for classical classically-correlated mixture control!)
    if dephase_only:
        # Keeps exact diagonal correlations (0.5 |+V><+V| + 0.5 |-H><-H|), zeroes off-diagonals!
        rho_true = np.diag(np.diag(rho_true)).astype(complex)
    else:
        I2 = np.eye(2, dtype=complex)
        rho_i_red = rho_true.reshape(2, 2, 2, 2).trace(axis1=0, axis2=2)
        rho_true = V_pol * rho_true + (1.0 - V_pol) * np.kron(0.5 * I2, rho_i_red)

    # Add 1-dark-count accidental coincidences:
    #  (i) true matter click + idler dark count, (ii) matter dark count p_dm + true idler click!
    p_dark1 = p_d * (1.0 - p_d)
    rho_acc = np.diag([
        p_m_no_i[0] * p_dark1 + 0.5 * p_dm * p_i_no_m[0] + 0.5 * p_dm * p_dark1 * p_0_0,
        p_m_no_i[0] * p_dark1 + 0.5 * p_dm * p_i_no_m[1] + 0.5 * p_dm * p_dark1 * p_0_0,
        p_m_no_i[1] * p_dark1 + 0.5 * p_dm * p_i_no_m[0] + 0.5 * p_dm * p_dark1 * p_0_0,
        p_m_no_i[1] * p_dark1 + 0.5 * p_dm * p_i_no_m[1] + 0.5 * p_dm * p_dark1 * p_0_0,
    ]).astype(complex)
    # (Neglect matter dark counts p_dm << p_d for COLTRIMS/ion detector; noted explicitly!)
    rho_unnorm = rho_true + rho_acc
    P_coinc = float(np.real(np.trace(rho_unnorm)))
    rho = rho_unnorm / P_coinc
    return {
        "P_coinc": P_coinc,
        "p_total_check": p_total_check,
        "rho_diag": [float(np.real(rho[i, i])) for i in range(4)],
        "rho_offdiag_12": float(np.abs(rho[1, 2])),
        "F_PsiPlus": float(np.real(0.5 * (rho[1,1] + rho[2,2] + rho[1,2] + rho[2,1]))),
        "concurrence": concurrence_4x4(rho),
        "E_N": log_neg_4x4(rho),
        "B_CHSH": horodecki_chsh_4x4(rho),
    }

if __name__ == "__main__":
    print("=== A. Weak TMSV Single-Photon Photoionization (exact unconditional (atom/ion, idler)) ===")
    tmsv_rows = []
    for p1 in (0.05, 0.25, 0.50):
        print(f"  -- p1 = {p1} --")
        for lam in (0.05, 0.15, 0.30, 0.50):
            for eta_i in (1.0, 0.70, 0.40, 0.10):
                q = tmsv_ion_idler_EN(lam, eta_i, p1, N_max=12, classical=False)
                cl = tmsv_ion_idler_EN(lam, eta_i, p1, N_max=12, classical=True)
                if eta_i in (1.0, 0.40, 0.10):
                    print(f"    lam={lam:.2f} eta_i={eta_i:.2f}: E_N={q['E_N']:.5f} (cl={cl['E_N']:.2e}) | P_ion={q['P_ion']:.4e} | P(i|ion)={q['P_idler_given_ion']:.3f} vs P(i|g)={q['P_idler_given_g']:.4f}")
                tmsv_rows.append({"p1": p1, "lam": lam, "eta_i": eta_i,
                                  "E_N": q["E_N"], "E_N_classical": cl["E_N"],
                                  "P_ion": q["P_ion"], "P_idler_given_ion": q["P_idler_given_ion"],
                                  "P_idler_given_g": q["P_idler_given_g"]})

    print("\n=== B. Polarization-Entangled Biphoton SPDC Photoionization (exact multipair) ===")
    # (1) Convergence in N_pair at lam = 0.20, eta_i = 0.10, eta_s = 0.50, p1 = 0.01, p_d = 1e-5, V_pol = 0.96
    print("  [1] Multipair cutoff convergence (lam=0.20, eta_i=0.10, eta_s=0.50, p1=0.01, p_d=1e-5, V_pol=0.96):")
    spdc_conv = []
    for Np in (1, 2, 3, 4):
        r = spdc_biphoton_photoion(0.20, 0.10, 0.50, 0.01, 1e-5, V_pol=0.96, N_pair=Np)
        print(f"    N_pair={Np}: P_coinc={r['P_coinc']:.6e} | F_Psi+={r['F_PsiPlus']:.6f} | C={r['concurrence']:.6f} | E_N={r['E_N']:.6f} | CHSH={r['B_CHSH']:.6f}")
        spdc_conv.append({"N_pair": Np, **r})

    # (2) Sweep (lam, eta_i) at fixed eta_s=0.5, p1=1e-3, p_d=1e-5, V_pol=0.95, N_pair=5 (converged even at lam=0.35!)
    print("\n  [2] Realistic sweep (eta_s=0.50, p1=1e-3, p_d=1e-5, V_pol=0.95, N_pair=5):")
    spdc_sweep = []
    for eta_i in (0.50, 0.20, 0.10, 0.02, 0.005):
        for lam in (0.02, 0.05, 0.10, 0.20, 0.35):
            r = spdc_biphoton_photoion(lam, eta_i, 0.50, 1e-3, 1e-5, V_pol=0.95, N_pair=5)
            if lam in (0.05, 0.10, 0.20, 0.35):
                print(f"    eta_i={eta_i:5.3f} lam={lam:.2f}: P_coinc={r['P_coinc']:.2e} | F={r['F_PsiPlus']:.4f} | C={r['concurrence']:.4f} | E_N={r['E_N']:.4f} | CHSH={r['B_CHSH']:.4f}")
            spdc_sweep.append({"eta_i": eta_i, "lam": lam, "eta_s": 0.50, "p1": 1e-3, "p_d": 1e-5, "V_pol": 0.95, "N_pair": 5, **r})

    # (2b) High-lambda multipair convergence check (lam=0.45, eta_i=0.10, p_d=1e-5, p_dm=1e-6, V_pol=0.95)
    print("  [2b] High-lambda multipair convergence (lam=0.45, eta_i=0.10, p_d=1e-5, p_dm=1e-6, V_pol=0.95):")
    spdc_conv_hi = []
    for Np in (3, 4, 5, 6):
        r = spdc_biphoton_photoion(0.45, 0.10, 0.50, 1e-3, 1e-5, V_pol=0.95, N_pair=Np, p_dm=1e-6)
        print(f"    N_pair={Np}: P_coinc={r['P_coinc']:.6e} | F={r['F_PsiPlus']:.6f} | C={r['concurrence']:.6f} | CHSH={r['B_CHSH']:.6f}")
        spdc_conv_hi.append({"N_pair": Np, **r})

    # (3) Classical separable mixture control: pure dephasing -> 0.5 |+V><+V| + 0.5 |-H><-H|
    cl_ctrl = spdc_biphoton_photoion(0.10, 0.20, 0.50, 1e-3, 1e-5, V_pol=1.0, N_pair=3, dephase_only=True)
    print(f"\n  [3] Classical correlated mixture control (dephased): C={cl_ctrl['concurrence']:.3e}, E_N={cl_ctrl['E_N']:.3e}, CHSH={cl_ctrl['B_CHSH']:.4f} (exact classical bound <= 2.0)")

    # (4) Threshold scan: dark-dark + single-dark floor (p_dm=1e-6, p_d) vs multipair ceiling (V_pol=0.95, eta_s=0.5, p1=1e-3, N_pair=5!)
    print("\n  [4] Threshold scan: dark-count floor (p_dm=1e-6, p_d) vs multipair ceiling (V_pol=0.95, eta_s=0.5, p1=1e-3, N_pair=5):")
    thresh = []
    for p_d in (1e-6, 1e-5, 1e-4):
        for eta_i in (0.50, 0.10, 0.02):
            lams = np.geomspace(1e-5, 0.55, 65)
            ok = [float(l) for l in lams if spdc_biphoton_photoion(float(l), eta_i, 0.50, 1e-3, p_d, V_pol=0.95, N_pair=5, p_dm=1e-6)["B_CHSH"] > 2.0]
            lam_lo = min(ok) if ok else None
            lam_hi = max(ok) if ok else None
            print(f"    p_d={p_d:.0e} p_dm=1e-6 eta_i={eta_i:4.2f}: CHSH>2 window lam in [{lam_lo:.4f}, {lam_hi:.4f}]" if ok else f"    p_d={p_d:.0e} eta_i={eta_i:4.2f}: none")
            thresh.append({"p_d": p_d, "p_dm": 1e-6, "eta_i": eta_i, "lam_min": lam_lo, "lam_max": lam_hi})

    # (5) Exact analytical formula verification:
    # Single-pair + accidental CHSH bound: F_eff = V_pol * (1 - f_acc), where
    #   f_acc ~ [2 p_d / eta_i + 2 lam^2] / (1 + 2 p_d / eta_i + 2 lam^2) (order-of-magnitude check for p1<<1)!
    #   CHSH = 2 sqrt(2) * V_eff where V_eff = V_pol / (1 + 2 p_d / eta_i + 2 lam^2) > 1/sqrt(2)
    #   => requires 2 p_d / eta_i + 2 lam^2 < sqrt(2) * V_pol - 1!
    print("\n  [5] Analytical check: 2 p_d / eta_i + 2 lam^2 < sqrt(2)*V_pol - 1:")
    r_chk = spdc_biphoton_photoion(0.10, 0.10, 0.50, 1e-3, 1e-5, V_pol=0.95, N_pair=3)
    V_ana = 0.95 / (1.0 + 2*1e-5/0.10 + 2*0.10**2)
    print(f"    (lam=0.10, eta_i=0.10, p_d=1e-5, V_pol=0.95): exact CHSH={r_chk['B_CHSH']:.4f} vs analytical 2*sqrt(2)*V_ana={2*math.sqrt(2)*V_ana:.4f}")

    out = {
        "tmsv_unconditional": tmsv_rows,
        "spdc_convergence": spdc_conv,
        "spdc_convergence_highlam": spdc_conv_hi,
        "spdc_sweep": spdc_sweep,
        "spdc_classical_control": cl_ctrl,
        "spdc_chsh_windows": thresh,
    }
    with open(f"{DATA_DIR}/tmsv_biphoton_protocol.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-004000/data/tmsv_biphoton_protocol.json")
