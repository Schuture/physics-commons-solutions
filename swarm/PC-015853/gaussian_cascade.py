"""Gaussian bosonic quantum-information engine for the 3-mode cascade
(in, p, d) -> (out, down, dn) at fixed (omega, m) in a rotating draining vortex.

Follows the exact complex creation/annihilation symplectic formalism of
Agullo-Brady-Delhom-Kranas (PRD 110, 025021, arXiv:2307.06215) Appendix B and
Delhom et al. (PRD 109, 105024, arXiv:2310.16031) Appendix B, retaining all
exact scattering phases (phi_R, phi_T) from the radial ODE.

Operator ordering: A = (a_0, a_1, a_2, a_0^dag, a_1^dag, a_2^dag)^T
  Input:  (in, p, d)
  Interm: (in, up, dn)
  Output: (out, down, dn)
Commutator: [A^I, A^J] = Omega^{IJ}, Omega = [[0, I], [-I, 0]].
Covariance: sigma^{IJ} = <{A^I - mu^I, A^J - mu^J}>.
"""
import math
import numpy as np


def symplectic_form(n_modes):
    z = np.zeros((n_modes, n_modes), dtype=np.complex128)
    eye = np.eye(n_modes, dtype=np.complex128)
    return np.block([[z, eye], [-eye, z]])


def check_symplectic(S, tol=1e-10):
    n2 = S.shape[0]
    n = n2 // 2
    Om = symplectic_form(n)
    err = np.max(np.abs(S @ Om @ S.T - Om))
    # Also check conjugation structure S = [[A, B], [B*, A*]]
    A, B = S[:n, :n], S[:n, n:]
    B2, A2 = S[n:, :n], S[n:, n:]
    conj_err = max(np.max(np.abs(B2 - B.conj())), np.max(np.abs(A2 - A.conj())))
    return float(max(err, conj_err))


def horizon_squeezer(wt, A=1.0):
    """6x6 horizon two-mode squeezer S^(H) acting on (in, p, d) -> (in, up, dn)."""
    arg = math.pi * A * abs(wt)
    if arg == 0.0:
        raise ValueError(
            "Exact superradiant threshold wt=0 is a measure-zero pole of z_H; "
            "use wt != 0 or analytic_threshold_limit()."
        )
    if arg > 350.0:
        sh = 0.0
        ch = 1.0
    else:
        # sinh^2(z_H) = 1 / (exp(2*pi*A*|wt|) - 1)
        sh2 = 1.0 / math.expm1(2.0 * arg)
        sh = math.sqrt(sh2)
        ch = math.sqrt(1.0 + sh2)
    Am = np.array([[1.0, 0.0, 0.0],
                   [0.0, ch, 0.0],
                   [0.0, 0.0, ch]], dtype=np.complex128)
    Bm = np.array([[0.0, 0.0, 0.0],
                   [0.0, 0.0, sh],
                   [0.0, sh, 0.0]], dtype=np.complex128)
    return np.block([[Am, Bm], [Bm.conj(), Am.conj()]])


def ergoregion_matrix(mode_data):
    """6x6 ergoregion matrix S^(erg) acting on (in, up, dn) -> (out, down, dn)
    retaining exact complex phases from the radial ODE solution.

    For NSR (wt >= 0): beam splitter between (in, up) -> (out, down).
    For SR  (wt <  0): two-mode squeezer between (in, up) -> (out, down).
    """
    R = mode_data["R"]
    t = mode_data["t"]
    T = mode_data["T"]
    Rt = mode_data["Rtilde"]
    wt = mode_data["wt"]
    if wt >= 0.0:
        C = np.array([[R, t, 0.0],
                      [T, Rt, 0.0],
                      [0.0, 0.0, 1.0]], dtype=np.complex128)
        Z = np.zeros((3, 3), dtype=np.complex128)
        return np.block([[C, Z], [Z, C.conj()]])
    else:
        Am = np.array([[R, 0.0, 0.0],
                       [0.0, np.conj(Rt), 0.0],
                       [0.0, 0.0, 1.0]], dtype=np.complex128)
        Bm = np.array([[0.0, T, 0.0],
                       [np.conj(t), 0.0, 0.0],
                       [0.0, 0.0, 0.0]], dtype=np.complex128)
        return np.block([[Am, Bm], [Bm.conj(), Am.conj()]])


def total_s_matrix(mode_data, A=1.0):
    """Exact 6x6 cascade S_tot = S_erg @ S_H."""
    SH = horizon_squeezer(mode_data["wt"], A=A)
    Se = ergoregion_matrix(mode_data)
    return Se @ SH


def initial_state(n_env=0.0, n_H_in=0.0, z_sq=0.0, phi_sq=0.0, gamma_in=0.0j):
    """3-mode Gaussian initial state (in, p, d) in ordering (a0,a1,a2,a0^d,a1^d,a2^d).
    Mode 0 (in): thermal n_env, optionally single-mode squeezed (z_sq, phi_sq),
                 optionally displaced by gamma_in.
    Modes 1,2 (p, d): thermal n_H_in (0 for vacuum).
    """
    mu = np.array([gamma_in, 0.0j, 0.0j, np.conj(gamma_in), 0.0j, 0.0j],
                  dtype=np.complex128)
    v_in = 1.0 + 2.0 * n_env
    v_H = 1.0 + 2.0 * n_H_in
    sig = np.zeros((6, 6), dtype=np.complex128)
    # Mode 0 (squeezed thermal)
    sig[0, 3] = sig[3, 0] = v_in * math.cosh(2.0 * z_sq)
    sig[0, 0] = -v_in * np.exp(1.0j * phi_sq) * math.sinh(2.0 * z_sq)
    sig[3, 3] = np.conj(sig[0, 0])
    # Modes 1, 2
    sig[1, 4] = sig[4, 1] = v_H
    sig[2, 5] = sig[5, 2] = v_H
    return mu, sig


def apply_loss(mu, sig, etas, n_loss=(0.0, 0.0, 0.0)):
    """Apply independent loss channels a_k -> sqrt(eta_k) a_k + sqrt(1-eta_k) e_k."""
    n = len(etas)
    kvec = np.array([math.sqrt(e) for e in etas] * 2, dtype=np.float64)
    K = np.diag(kvec)
    sig_bath = np.zeros((2 * n, 2 * n), dtype=np.complex128)
    for j in range(n):
        fac = (1.0 - etas[j]) * (1.0 + 2.0 * n_loss[j])
        sig_bath[j, j + n] = sig_bath[j + n, j] = fac
    return K @ mu, K @ sig @ K + sig_bath


def reduced_cov(sig, modes):
    """Extract reduced covariance matrix for a subset of modes (indices in 0..N-1)."""
    N = sig.shape[0] // 2
    idx = list(modes) + [m + N for m in modes]
    return sig[np.ix_(idx, idx)]


def symplectic_eigenvalues(sig):
    """Compute positive symplectic eigenvalues nu_1 <= ... <= nu_N of sig."""
    N = sig.shape[0] // 2
    Om = symplectic_form(N)
    # Om^{-1} = -Om
    M = sig @ (-Om)
    evals = np.linalg.eigvals(M)
    # Eigenvalues come in +- nu pairs (real for valid physical/PT cov matrices)
    nus = np.sort(np.abs(evals))
    # Take every second one (pairs)
    return nus[::2]


def partial_transpose_cov(sig, pt_modes):
    """Partial transpose covariance matrix wrt subset pt_modes (in 0..N-1)."""
    N = sig.shape[0] // 2
    perm = list(range(2 * N))
    for m in pt_modes:
        perm[m], perm[m + N] = perm[m + N], perm[m]
    return sig[np.ix_(perm, perm)]


def log_negativity(sig, A_modes, B_modes):
    """Logarithmic negativity LN(A|B) = sum max(0, -log2(nu_tilde_I))."""
    all_modes = list(A_modes) + list(B_modes)
    sig_ab = reduced_cov(sig, all_modes)
    pt_local = list(range(len(A_modes)))
    sig_pt = partial_transpose_cov(sig_ab, pt_local)
    nus = symplectic_eigenvalues(sig_pt)
    return float(sum(max(0.0, -math.log2(nu)) for nu in nus if nu > 0))


def min_pt_symplectic_eig(sig, A_modes, B_modes):
    all_modes = list(A_modes) + list(B_modes)
    sig_ab = reduced_cov(sig, all_modes)
    pt_local = list(range(len(A_modes)))
    sig_pt = partial_transpose_cov(sig_ab, pt_local)
    return float(np.min(symplectic_eigenvalues(sig_pt)))


def von_neumann_entropy_bits(sig, modes=None):
    if modes is not None:
        sig = reduced_cov(sig, modes)
    nus = symplectic_eigenvalues(sig)
    S = 0.0
    for nu in nus:
        p = 0.5 * (nu + 1.0)
        m = 0.5 * max(0.0, nu - 1.0)
        S += p * math.log2(p)
        if m > 1e-15:
            S -= m * math.log2(m)
    return float(S)


def duan_optimal_value(sig, j, k):
    """Optimal symmetric Duan variance D = min_{theta_j, theta_k}
    <(Delta(x_j(theta_j) + x_k(theta_k)))^2 + (Delta(p_j(theta_j) - p_k(theta_k)))^2> / 2,
    where [x, p] = i so vacuum gives D = 1 (separable states satisfy D >= 1;
    D < 1 certifies entanglement!).
    For two modes with <a_j^2> = <a_k^2> = <a_j^dag a_k> = 0:
      <(x_j+x_k)^2 + (p_j-p_k)^2>/2 = (1 + n_j + n_k) - 2 Re(e^{i(theta_j+theta_k)} <a_j a_k>).
    Minimized over theta_j+theta_k: D_opt = 1 + n_j + n_k - 2 |<a_j a_k>|.
    More generally, compute minimum eigenvalue of the EPR combination over phases
    in the general covariance matrix (covers squeezed inputs too!).
    """
    N = sig.shape[0] // 2
    # Work with canonical quadratures (x_j, p_j, x_k, p_k) where var_vac = 1/2
    # Let's use <{x, x}> = 1 convention: x = (a+a^d)/sqrt(2), p = (a-a^d)/(i*sqrt(2)).
    # Then var(x_j + x_k) + var(p_j - p_k) = 2 for vacuum.
    # For arbitrary local phase rotations a_j -> e^{i th_j} a_j, a_k -> e^{i th_k} a_k:
    # var(x_j+x_k)+var(p_j-p_k) = (a_j + a_k) - 4 Re(e^{i(th_j+th_k)} c_jk)
    #   Wait: check! x_j+x_k = [a_j e^{i th_j} + a_k e^{i th_k} + h.c.]/sqrt(2)
    #   p_j-p_k = [a_j e^{i th_j} - a_k e^{i th_k} - h.c.]/(i sqrt(2))
    #   (x_j+x_k)^2 + (p_j-p_k)^2 = 2{a_j^d, a_j}/2 + 2{a_k^d, a_k}/2 + 2 e^{i(th_j+th_k)} {a_j, a_k}/2 + h.c.
    #   With sigma[j,k] = <{a_j, a_k}> = 2 c_jk and sigma[j,j+N] = 1 + 2 n_j = a_j:
    #   D = (a_j + a_k)/2 - 2 |c_jk| = 1 + n_j + n_k - 2 |c_jk| ! (Check vacuum: 1; TMSV: e^{-2z}!)
    aj = float(np.real(sig[j, j + N]))
    ak = float(np.real(sig[k, k + N]))
    c_jk = 0.5 * sig[j, k]
    d_jk = 0.5 * sig[j + N, k]
    # Also check optimal sign for (x_j+x_k, p_j+p_k) which detects d_jk? No, normal correlations never beat vacuum!
    # Minimum symmetric Duan value (also note asymmetric Duan g*(x_j,x_k) detects unequal n_j != n_k!):
    D_sym = 0.5 * (aj + ak) - 2.0 * abs(c_jk)
    # Optimal weighted (asymmetric) Duan criterion (Duan et al. PRL 84, 2722 (2000)):
    # var(sqrt(r) x_j + x_k/sqrt(r)) + var(sqrt(r) p_j - p_k/sqrt(r)) < r + 1/r
    # Ratio: D_asym = min_{r>0} [r*a_j + a_k/r - 4|c_jk|] / (r + 1/r)
    # Analytic check: D_asym < 1 iff exists r > 0 with r*(a_j-1) + (a_k-1)/r < 4|c_jk|
    #   iff 2 sqrt((a_j-1)(a_k-1)) < 4|c_jk| iff n_j n_k < |c_jk|^2 (EXACTLY CS / PPT!!).
    nj = 0.5 * (aj - 1.0)
    nk = 0.5 * (ak - 1.0)
    cs_diff = abs(c_jk) ** 2 - nj * nk
    # Compute minimum ratio D_asym (attained at r = sqrt(ak/aj) when a_j=a_k, solve numerically via closed-form 1D)
    rs = np.geomspace(1e-4, 1e4, 4001)
    vals = (rs * aj + ak / rs - 4.0 * abs(c_jk)) / (rs + 1.0 / rs)
    # Also include exact optimal r from derivative or quadratic in u=r^2 if nj>0, nk>0:
    D_asym = float(np.min(vals))
    if nj > 0 and nk > 0:
        r_cs = math.sqrt(nk / nj)
        D_cs = (r_cs * aj + ak / r_cs - 4.0 * abs(c_jk)) / (r_cs + 1.0 / r_cs)
        D_asym = min(D_asym, float(D_cs))
    # Normalized Cauchy-Schwarz excess: I_cs = |c_jk|^2 / (n_j n_k) - 1 (>0 iff entangled for zero-squeezing pairs)
    cs_ratio = (abs(c_jk) ** 2 / (nj * nk)) if (nj * nk > 0) else float("inf") if abs(c_jk) > 0 else 0.0
    return {
        "D_sym": float(D_sym),
        "D_asym": float(D_asym),
        "cs_diff": float(cs_diff),
        "cs_ratio": float(cs_ratio),
        "opt_phase_deg": float(np.degrees(np.angle(c_jk))),
        "c_abs": float(abs(c_jk)),
        "d_abs": float(abs(d_jk)),
        "n_j": float(nj),
        "n_k": float(nk),
    }


def n_bose(freq, T):
    if T <= 0.0 or freq <= 0.0:
        return 0.0
    x = freq / T
    if x > 500.0:
        return 0.0
    return 1.0 / math.expm1(x)


def analytic_observables(mode_data, n_env=0.0, A=1.0):
    """Closed-form analytic outputs for thermal 'in' (n_env) and vacuum 'p, d'."""
    wt = mode_data["wt"]
    arg = math.pi * A * abs(wt)
    h = 0.0 if arg > 350.0 else 1.0 / math.expm1(2.0 * arg)
    if wt >= 0.0:
        T_sq = abs(mode_data["t"]) ** 2  # cos^2 theta = Gamma
        R_sq = abs(mode_data["R"]) ** 2  # sin^2 theta = 1 - Gamma
        n_out = R_sq * n_env + T_sq * h
        n_down = T_sq * n_env + R_sq * h
        n_dn = h
        c_on = mode_data["t"] * math.sqrt(h * (1.0 + h))
        c_dn = mode_data["Rtilde"] * math.sqrt(h * (1.0 + h))
        d_od = np.conj(mode_data["R"]) * mode_data["t"] * (n_env - h)
        cs_on = h * (T_sq - R_sq * n_env)
        cs_od = -1.0  # normal channel
        cs_dn = h * (R_sq - T_sq * n_env)
        n_c_on = (T_sq / R_sq) if R_sq > 0 else float("inf")
        n_c_od = 0.0
        n_c_dn = (R_sq / T_sq) if T_sq > 0 else float("inf")
        return {
            "regime": "NSR", "h": h, "n_out": n_out, "n_down": n_down, "n_dn": n_dn,
            "c_out_dn": c_on, "c_out_down": 0.0j, "c_down_dn": c_dn,
            "d_out_dn": 0.0j, "d_out_down": d_od, "d_down_dn": 0.0j,
            "cs_out_dn": cs_on, "cs_out_down": cs_od, "cs_down_dn": cs_dn,
            "n_c_out_dn": n_c_on, "n_c_out_down": n_c_od, "n_c_down_dn": n_c_dn,
        }
    else:
        g = abs(mode_data["t"]) ** 2  # sinh^2 z_erg = -Gamma
        ch2 = 1.0 + g                 # cosh^2 z_erg = |R|^2
        n_out = n_env + g * (1.0 + n_env + h)
        n_down = g * (1.0 + n_env) + ch2 * h
        n_dn = h
        c_od = mode_data["R"] * np.conj(mode_data["t"]) * (1.0 + n_env + h)
        c_dn = np.conj(mode_data["Rtilde"]) * math.sqrt(h * (1.0 + h))
        d_on = np.conj(mode_data["T"]) * math.sqrt(h * (1.0 + h))
        cs_od = g * (1.0 + n_env + h) - n_env * h
        cs_on = -1.0  # normal channel
        cs_dn = h * (1.0 - g * n_env)
        n_c_od = (g * (1.0 + h) / (h - g)) if h > g else float("inf")
        n_c_dn = (1.0 / g) if g > 0 else float("inf")
        return {
            "regime": "SR", "h": h, "g": g, "n_out": n_out, "n_down": n_down, "n_dn": n_dn,
            "c_out_dn": 0.0j, "c_out_down": c_od, "c_down_dn": c_dn,
            "d_out_dn": d_on, "d_out_down": 0.0j, "d_down_dn": 0.0j,
            "cs_out_dn": cs_on, "cs_out_down": cs_od, "cs_down_dn": cs_dn,
            "n_c_out_dn": 0.0, "n_c_out_down": n_c_od, "n_c_down_dn": n_c_dn,
        }


def T_crit_from_nc(w, nc):
    if math.isinf(nc):
        return float("inf")
    if nc <= 0.0:
        return 0.0
    return w / math.log1p(1.0 / nc)


def analyze_mode(mode_data, n_env=0.0, n_H_in=0.0, z_sq=0.0, phi_sq=0.0,
                 gamma_in=0.0j, etas=(1.0, 1.0, 1.0), n_loss=(0.0, 0.0, 0.0), A=1.0):
    S = total_s_matrix(mode_data, A=A)
    symp_err = check_symplectic(S)
    mu0, sig0 = initial_state(n_env=n_env, n_H_in=n_H_in, z_sq=z_sq,
                              phi_sq=phi_sq, gamma_in=gamma_in)
    mu = S @ mu0
    sig = S @ sig0 @ S.T
    if any(e < 1.0 for e in etas):
        mu, sig = apply_loss(mu, sig, etas, n_loss=n_loss)

    n_out = float(np.real(0.5 * (sig[0, 3] - 1.0) + mu[0] * mu[3]))
    n_down = float(np.real(0.5 * (sig[1, 4] - 1.0) + mu[1] * mu[4]))
    n_dn = float(np.real(0.5 * (sig[2, 5] - 1.0) + mu[2] * mu[5]))
    return {
        "w": mode_data["w"], "m": mode_data["m"], "beta": mode_data["beta"],
        "wt": mode_data["wt"], "Gamma": mode_data["Gamma"],
        "symp_err": symp_err,
        "n_out": n_out, "n_down": n_down, "n_dn": n_dn,
        "S_out": von_neumann_entropy_bits(sig, [0]),
        "LN_out_dn": log_negativity(sig, [0], [2]),
        "LN_out_down": log_negativity(sig, [0], [1]),
        "LN_down_dn": log_negativity(sig, [1], [2]),
        "LN_out_int": log_negativity(sig, [0], [1, 2]),
        "LN_down_rest": log_negativity(sig, [1], [0, 2]),
        "LN_dn_rest": log_negativity(sig, [2], [0, 1]),
        "duan_out_dn": duan_optimal_value(sig, 0, 2),
        "duan_out_down": duan_optimal_value(sig, 0, 1),
        "duan_down_dn": duan_optimal_value(sig, 1, 2),
        "cov": sig, "mu": mu, "S": S,
    }


def protocol_diagnostics(mode_data, n_env=0.0, A=1.0):
    """Regime-separated Section 5 protocol diagnostics for Model 1 (two-stage cascade):
      - Superradiant (|R|^2 > 1, wt < 0):
          n_base = n_erg^(SR) = n_env + (|R|^2 - 1)(1 + n_env)
          dn_mix = n_out - n_erg^(SR) = (|R|^2 - 1) h
          Xi_mix = <a_out a_down> / (R t^*) - 1 - n_env = h
      - Non-superradiant (|R|^2 < 1, wt > 0):
          n_base = n_bs^(NSR) = |R|^2 n_env
          dn_mix = n_out - |R|^2 n_env = (1 - |R|^2) h = Gamma h
          Xi_mix = n_env - <a_out^dag a_down> / (R^* t) = h
    """
    res = analyze_mode(mode_data, n_env=n_env, A=A)
    ana = analytic_observables(mode_data, n_env=n_env, A=A)
    sig = res["cov"]
    R = mode_data["R"]
    t = mode_data["t"]
    R_sq = float(abs(R) ** 2)
    h = float(ana["h"])
    c_od = 0.5 * sig[0, 1]   # <a_out a_down>
    d_od = 0.5 * sig[3, 1]   # <a_out^dag a_down>
    c_on = 0.5 * sig[0, 2]   # <a_out a_dn>

    if mode_data["wt"] < 0.0:
        n_base = n_env + (R_sq - 1.0) * (1.0 + n_env)
        dn_mix = res["n_out"] - n_base
        dn_mix_pred = (R_sq - 1.0) * h
        Xi_mix = c_od / (R * np.conj(t)) - 1.0 - n_env
        Se = ergoregion_matrix(mode_data)
        _, sig0 = initial_state(n_env=n_env)
        LN_base = log_negativity(Se @ sig0 @ Se.T, [0], [1])
        return {
            "regime": "SR", "R_sq": R_sq, "h": h, "n_out": res["n_out"],
            "n_base": float(n_base), "dn_mix": float(dn_mix),
            "dn_mix_pred": float(dn_mix_pred),
            "Xi_mix": complex(Xi_mix),
            "LN_base": float(LN_base),
            "dLN_mix": float(res["LN_out_down"] - LN_base),
            "c_out_down": complex(c_od), "d_out_down": complex(d_od),
        }
    else:
        n_base = R_sq * n_env
        dn_mix = res["n_out"] - n_base
        dn_mix_pred = (1.0 - R_sq) * h
        Xi_mix = n_env - d_od / (np.conj(R) * t)
        Xi_sr_applied = c_od / (R * np.conj(t)) - 1.0 - n_env
        n_erg_sr_applied = n_env + (R_sq - 1.0) * (1.0 + n_env)
        return {
            "regime": "NSR", "R_sq": R_sq, "h": h, "n_out": res["n_out"],
            "n_base": float(n_base), "dn_mix": float(dn_mix),
            "dn_mix_pred": float(dn_mix_pred),
            "Xi_mix": complex(Xi_mix),
            "Xi_sr_applied": complex(Xi_sr_applied),
            "n_erg_sr_applied": float(n_erg_sr_applied),
            "LN_base": 0.0,
            "dLN_mix": float(res["LN_out_dn"]),
            "c_out_down": complex(c_od), "d_out_down": complex(d_od),
            "c_out_dn": complex(c_on),
        }


if __name__ == "__main__":
    import model1_dbt as m1
    print("=== Cross-checking 6x6 symplectic engine vs closed-form analytic formulas ===")
    max_diff = 0.0
    for (w, m, beta, n_env) in [
        (0.4, 0, 0.0, 0.0),
        (0.4, 1, 0.5, 0.2),   # SR
        (0.8, 1, 1.0, 0.0),   # SR
        (0.8, 1, 1.0, 0.5),   # SR thermal
        (0.8, -1, 1.0, 0.5),  # NSR thermal
        (1.5, 1, 1.0, 0.3),   # NSR above threshold
        (0.999, 1, 1.0, 0.1), # SR near threshold
        (1.001, 1, 1.0, 0.1), # NSR near threshold
    ]:
        md = m1.solve_mode_robust(w, m, beta)
        res = analyze_mode(md, n_env=n_env)
        ana = analytic_observables(md, n_env=n_env)
        sig = res["cov"]
        diffs = [
            abs(res["n_out"] - ana["n_out"]),
            abs(res["n_down"] - ana["n_down"]),
            abs(res["n_dn"] - ana["n_dn"]),
            abs(0.5 * sig[0, 2] - ana["c_out_dn"]),
            abs(0.5 * sig[0, 1] - ana["c_out_down"]),
            abs(0.5 * sig[1, 2] - ana["c_down_dn"]),
            abs(0.5 * sig[3, 2] - ana["d_out_dn"]),
            abs(0.5 * sig[3, 1] - ana["d_out_down"]),
            abs(0.5 * sig[4, 2] - ana["d_down_dn"]),
        ]
        dmax = max(diffs)
        max_diff = max(max_diff, dmax)
        print(f"({w},{m:+d},b={beta},n={n_env}) {ana['regime']}: symp={res['symp_err']:.1e} "
              f"diff={dmax:.1e} LN(o|dn)={res['LN_out_dn']:.4f} LN(o|d)={res['LN_out_down']:.4f} "
              f"LN(d|dn)={res['LN_down_dn']:.4f} LN(o|int)={res['LN_out_int']:.4f}")
    print(f"MAX analytic vs matrix diff: {max_diff:.2e}")
