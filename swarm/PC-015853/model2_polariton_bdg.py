"""Model 2: Dispersive (Bogoliubov) draining polariton vortex.

Solves the exact 4th-order radial Bogoliubov-de Gennes (BdG) ODE at fixed
(omega, m) around an axisymmetric draining polariton vortex with:
  - radial flow v_r(r) transitioning smoothly from subcritical (|v_r| < c_s)
    at large r to supercritical (|v_r| > c_s) at small r (acoustic horizon),
  - azimuthal flow v_theta(r) producing an ergoregion where |v| > c_s,
  - superluminal Bogoliubov dispersion (healing length xi > 0),
  - optional mass gap mu_0 >= 0 (from pump detuning delta != g*n_0),
  - optional open-system cavity propagation loss eta_k = eta_det * exp(-gamma * tau_k).

Uses a 4th-order Gauss-Legendre Magnus step + exact Redheffer star-product
scattering-matrix algorithm (unconditionally stable against evanescent blow-up!).

Units: asymptotic sound speed c_s = 1, length scale L = 1 (horizon radius r_h
or transition scale), dimensionless healing length xi = hbar / (m* c_s L).
"""
import math
import numpy as np
from scipy.linalg import expm

import gaussian_cascade as gc


def vortex_profile(r, v_in=1.5, v_out=0.2, r_h=20.0, w_h=2.0,
                   v_th0=1.2, r_e=25.0, w_e=2.5, profile_type="tanh"):
    """Axisymmetric draining polariton vortex velocity profile (v_r, v_r', v_theta).
    profile_type='tanh': smooth constant-asymptotic draining vortex (exact asymptotic
      plane-wave/cylindrical modes at r_in and r_out; models a structured SLM pump).
    """
    if profile_type == "tanh":
        # v_r < 0 (inward draining): approaches -v_in for r << r_h, -v_out for r >> r_h
        th_h = math.tanh((r - r_h) / w_h)
        sech2_h = 1.0 - th_h * th_h
        vr = -0.5 * (v_in + v_out) + 0.5 * (v_in - v_out) * th_h
        vrp = 0.5 * (v_in - v_out) * sech2_h / w_h
        # v_theta > 0 (co-rotating for m > 0): v_th0 for r << r_e, 0 for r >> r_e
        th_e = math.tanh((r - r_e) / w_e)
        vth = 0.5 * v_th0 * (1.0 - th_e)
        return vr, vrp, vth
    elif profile_type == "dbt_smooth":
        # Smoothed draining bathtub: v_r = -A/sqrt(r^2 + a0^2), v_th = B/sqrt(r^2 + b0^2)
        # Here v_in plays role of A, v_th0 plays role of B, w_h = a0, w_e = b0.
        # Note: not constant at r_in, so best used with large flat inner/outer pads.
        A = v_in
        B = v_th0
        rr1 = math.sqrt(r * r + w_h * w_h)
        vr = -A / rr1
        vrp = A * r / (rr1 ** 3)
        rr2 = math.sqrt(r * r + w_e * w_e)
        vth = B / rr2
        return vr, vrp, vth
    else:
        raise ValueError(f"Unknown profile_type: {profile_type}")


def bdg_matrix_M(r, w, m, xi, mu0=0.0, prof=None, include_centrifugal=True,
                 flat_vrp=False):
    """4x4 first-order ODE matrix M(r) for Y' = M(r) Y, Y = (u, u', v, v')^T."""
    vr, vrp, vth = prof(r)
    if flat_vrp:
        vrp = 0.0
    wt = w - m * vth / r
    cent = (m * m - 0.25) / (r * r) if include_centrifugal else 0.0
    inv_xi = 1.0 / xi
    inv_xi2 = inv_xi * inv_xi
    c_u = 2.0 * inv_xi * ((1.0 + mu0) * inv_xi - 0.5j * vrp - wt) + cent
    c_v = 2.0 * inv_xi * ((1.0 + mu0) * inv_xi + 0.5j * vrp + wt) + cent
    M = np.array([
        [0.0,       1.0,                 0.0,     0.0],
        [c_u,      -2.0j * vr * inv_xi,  2.0 * inv_xi2, 0.0],
        [0.0,       0.0,                 0.0,     1.0],
        [2.0 * inv_xi2, 0.0,             c_v,    +2.0j * vr * inv_xi],
    ], dtype=np.complex128)
    return M


def current_matrix_J(vr, xi):
    """Hermitian Bogoliubov current matrix J_0 so that J(Y) = Y^dag J_0 Y = const."""
    return np.array([
        [vr,          -0.5j * xi,  0.0,       0.0],
        [+0.5j * xi,   0.0,        0.0,       0.0],
        [0.0,          0.0,       -vr,       -0.5j * xi],
        [0.0,          0.0,       +0.5j * xi, 0.0],
    ], dtype=np.complex128)


def classify_eigenmodes(M, vr, xi, sort_by_kind=False):
    """Compute eigensystem of M (Y' = M Y => eigenvalue lam = i*k).
    Splits the 4 modes into 2 right-moving/right-decaying (R: Re(lam)<0 or J_real>0)
    and 2 left-moving/left-decaying (L: Re(lam)>0 or J_real<0).
    Returns E (4x4 columns = [R0, R1, L0, L1]), norms [J(R0), J(R1), J(L0), J(L1)],
    and metadata list of dicts.
    """
    evals, evecs = np.linalg.eig(M)
    J0 = current_matrix_J(vr, xi)
    modes = []
    for idx in range(4):
        lam = evals[idx]
        vec = evecs[:, idx].copy()
        j_val = float(np.real(vec.conj() @ J0 @ vec))
        re_lam = float(np.real(lam))
        k_re = float(np.imag(lam))
        # Distinguish propagating (|Re(lam)| tiny) vs evanescent
        is_prop = abs(re_lam) < 1e-6 * max(1.0, abs(lam))
        if is_prop:
            direction = 1 if j_val > 0 else -1
            # Wait: for a NEGATIVE-norm mode, J = v_g * sgn(Q_B) = -v_g!!
            # So direction of propagation is sgn(v_g) = sgn(J * Q_B)!!
            q_norm = float(np.real(abs(vec[0]) ** 2 - abs(vec[2]) ** 2))
            vg_sign = 1 if (j_val * q_norm) > 0 else -1
            direction = vg_sign
            # Normalize propagating mode to |J| = 1
            if abs(j_val) > 1e-15:
                vec /= math.sqrt(abs(j_val))
            j_normed = float(np.real(vec.conj() @ J0 @ vec))
            q_normed = float(np.real(abs(vec[0]) ** 2 - abs(vec[2]) ** 2))
            modes.append({
                "lam": lam, "k": k_re, "vec": vec, "is_prop": True,
                "dir": direction, "q_sign": 1 if q_normed > 0 else -1,
                "j_val": j_normed, "vg_est": j_val / q_norm if abs(q_norm) > 1e-15 else 0.0,
            })
        else:
            # Evanescent: Re(lam) < 0 decays as r -> +inf (belongs in R slot!),
            # Re(lam) > 0 grows as r -> +inf / decays as r -> -inf (L slot!).
            direction = 1 if re_lam < 0 else -1
            modes.append({
                "lam": lam, "k": k_re, "vec": vec, "is_prop": False,
                "dir": direction, "q_sign": 0, "j_val": j_val, "vg_est": 0.0,
            })

    R_modes = [md for md in modes if md["dir"] == 1]
    L_modes = [md for md in modes if md["dir"] == -1]
    # Sanity check: must be 2 R and 2 L! If near a turning point, handle gracefully
    if len(R_modes) != 2 or len(L_modes) != 2:
        raise RuntimeError(f"Mode split failed: {len(R_modes)} R, {len(L_modes)} L; evals={evals}")
    # Deterministic ordering: propagating positive-norm first, then propagating neg-norm, then evanescent
    def key_fn(md):
        return (0 if md["is_prop"] else 1, -md["q_sign"], md["k"])
    R_modes.sort(key=key_fn)
    L_modes.sort(key=key_fn)
    ordered = R_modes + L_modes
    E = np.column_stack([md["vec"] for md in ordered])
    return E, ordered


def transfer_to_scattering(T_mat):
    """Convert a 4x4 transfer matrix Y_right = T_mat @ Y_left (ordered [R, L])
    to a 4x4 scattering matrix [R_right; L_left] = S @ [R_left; L_right].
    Check:
      R_r = T_rr R_l + T_rl L_r
      L_l = T_lr R_l + T_ll L_r  =>  wait:
      R_r = T_rr R_l + T_rl L_l
      L_r = T_lr R_l + T_ll L_l
    Solve for L_l = T_ll^{-1} (L_r - T_lr R_l):
      S_rr = T_rr - T_rl T_ll^{-1} T_lr   (R_l -> R_r)
      S_rl = T_rl T_ll^{-1}                (L_r -> R_r)
      S_lr = -T_ll^{-1} T_lr               (R_l -> L_l)
      S_ll = T_ll^{-1}                     (L_r -> L_l)
    """
    Trr, Trl = T_mat[:2, :2], T_mat[:2, 2:]
    Tlr, Tll = T_mat[2:, :2], T_mat[2:, 2:]
    invTll = np.linalg.inv(Tll)
    Srr = Trr - Trl @ invTll @ Tlr
    Srl = Trl @ invTll
    Slr = -invTll @ Tlr
    Sll = invTll
    return Srr, Srl, Slr, Sll


def redheffer_star(A, B):
    """Redheffer star product of two scattering blocks A = (Arr, Arl, Alr, All)
    (left of interface) and B = (Brr, Brl, Blr, Bll) (right of interface).
    A: [R_m; L_l] = A [R_l; L_m],  B: [R_r; L_m] = B [R_m; L_r].
    Result C: [R_r; L_l] = C [R_l; L_r].
    """
    Arr, Arl, Alr, All = A
    Brr, Brl, Blr, Bll = B
    I2 = np.eye(2, dtype=np.complex128)
    D1 = np.linalg.inv(I2 - Blr @ Arl)
    D2 = np.linalg.inv(I2 - Arl @ Blr)
    Crr = Brr @ D2 @ Arr
    Crl = Brl + Brr @ D2 @ Arl @ Bll
    Clr = Alr + All @ D1 @ Blr @ Arr
    Cll = All @ D1 @ Bll
    return (Crr, Crl, Clr, Cll)


def solve_bdg_scattering(w, m, xi=1.0, mu0=0.0, prof=None,
                         r_in=5.0, r_out=45.0, n_slices=200,
                         include_centrifugal=True, use_magnus4=True):
    """Solve the full dispersive radial BdG scattering problem on [r_in, r_out]
    using 4th-order Gauss-Legendre Magnus propagation + Redheffer star product.

    Returns exact pseudo-unitary scattering matrix S (3x3, 2x2, or 1x1 depending
    on open propagating channels) mapping incoming modes -> outgoing modes,
    plus full channel metadata and pseudo-unitarity error!
    """
    edges = np.linspace(r_in, r_out, n_slices + 1)
    # Build exact flat-asymptote homogeneous eigenbases at r_in and r_out
    vr_in, _, _ = prof(r_in)
    vr_out, _, _ = prof(r_out)
    M_in = bdg_matrix_M(r_in, w, m, xi, mu0, prof, include_centrifugal, flat_vrp=True)
    M_out = bdg_matrix_M(r_out, w, m, xi, mu0, prof, include_centrifugal, flat_vrp=True)
    E_in, meta_in = classify_eigenmodes(M_in, vr_in, xi)
    E_out, meta_out = classify_eigenmodes(M_out, vr_out, xi)

    # Check if we can safely use local eigenbases at intermediate boundaries to
    # prevent evanescent overflow even for huge domains / small xi!
    c1 = 0.5 - math.sqrt(3.0) / 6.0
    c2 = 0.5 + math.sqrt(3.0) / 6.0
    sq3 = math.sqrt(3.0)

    def step_T(ra, rb):
        h = rb - ra
        if use_magnus4:
            M1 = bdg_matrix_M(ra + c1 * h, w, m, xi, mu0, prof, include_centrifugal)
            M2 = bdg_matrix_M(ra + c2 * h, w, m, xi, mu0, prof, include_centrifugal)
            # 4th-order Magnus exponent: (h/2)*(M1+M2) - (sqrt(3)*h^2/12)*[M1, M2]
            Om = 0.5 * h * (M1 + M2) - (sq3 * h * h / 12.0) * (M1 @ M2 - M2 @ M1)
            return expm(Om)
        else:
            Mm = bdg_matrix_M(0.5 * (ra + rb), w, m, xi, mu0, prof, include_centrifugal)
            return expm(h * Mm)

    # Choose local basis E_j at each internal node j (fall back to previous E if ill-conditioned)
    E_prev = E_in
    S_acc = None
    # Wait: check transfer_to_scattering direction!
    # At slice j (from edges[j] to edges[j+1]):
    # Y(edges[j+1]) = T_raw @ Y(edges[j])
    # In local bases: c_{j+1} = E_{j+1}^{-1} T_raw E_j c_j  => T_loc = E_{j+1}^{-1} T_raw E_j
    for j in range(n_slices):
        ra, rb = edges[j], edges[j + 1]
        T_raw = step_T(ra, rb)
        if j == n_slices - 1:
            E_next = E_out
        else:
            try:
                vr_b, _, _ = prof(rb)
                M_b = bdg_matrix_M(rb, w, m, xi, mu0, prof, include_centrifugal, flat_vrp=True)
                E_cand, _ = classify_eigenmodes(M_b, vr_b, xi)
                if np.linalg.cond(E_cand) < 1e5:
                    E_next = E_cand
                else:
                    E_next = E_prev
            except RuntimeError:
                E_next = E_prev
        T_loc = np.linalg.inv(E_next) @ T_raw @ E_prev
        S_j = transfer_to_scattering(T_loc)
        S_acc = S_j if S_acc is None else redheffer_star(S_acc, S_j)
        E_prev = E_next

    Srr, Srl, Slr, Sll = S_acc
    # Full 4x4 scattering matrix: [R_out; L_in] = S_4 @ [R_in; L_out]
    S4 = np.block([[Srr, Srl], [Slr, Sll]])

    # Identify open propagating channels!
    # Input slots: [R_in[0], R_in[1], L_out[0], L_out[1]]
    # Output slots: [R_out[0], R_out[1], L_in[0], L_in[1]]
    in_meta = [meta_in[0], meta_in[1], meta_out[2], meta_out[3]]
    out_meta = [meta_out[0], meta_out[1], meta_in[2], meta_in[3]]
    in_idx = [i for i, md in enumerate(in_meta) if md["is_prop"]]
    out_idx = [i for i, md in enumerate(out_meta) if md["is_prop"]]

    # Check evanescent input/output counts match: propagating in == propagating out!
    S_prop = S4[np.ix_(out_idx, in_idx)]
    # Label channels by physical meaning:
    #   R_in: 'p' (q>0) or 'd' (q<0)
    #   L_out: 'in' (q>0)
    #   R_out: 'out' (q>0)
    #   L_in: 'down' (q>0) or 'dn' (q<0)
    def label_in(slot, md):
        if slot >= 2:
            return "in" if md["q_sign"] > 0 else "in_neg"
        return "p" if md["q_sign"] > 0 else "d"

    def label_out(slot, md):
        if slot < 2:
            return "out" if md["q_sign"] > 0 else "out_neg"
        return "down" if md["q_sign"] > 0 else "dn"

    in_labels = [label_in(i, in_meta[i]) for i in in_idx]
    out_labels = [label_out(i, out_meta[i]) for i in out_idx]
    in_norms = np.array([in_meta[i]["q_sign"] for i in in_idx], dtype=np.float64)
    out_norms = np.array([out_meta[i]["q_sign"] for i in out_idx], dtype=np.float64)

    # Pseudo-unitarity check: S_prop^dag diag(out_norms) S_prop == diag(in_norms)
    eta_in = np.diag(in_norms)
    eta_out = np.diag(out_norms)
    pu_err = float(np.max(np.abs(S_prop.conj().T @ eta_out @ S_prop - eta_in)))

    # Build canonical 2N x 2N Bogoliubov symplectic matrix S_symp on quantum operators!
    # Field expansion: phi = sum_{q>0} phi_q a_q + sum_{q<0} phi_q a_q^dag
    # Check: if classical mode i (in) -> sum_j S_{ji} mode j (out), then:
    #   phi = sum_i a_i^(in) mode_i^(in) = sum_j (sum_i S_{ji} a_i^(in)) mode_j^(out)
    #   Wait: if mode_j^(out) has q_j = -1, its operator is a_j^(out)dag!
    #   If mode_i^(in) has q_i = -1, its operator is a_i^(in)dag!
    # Let o_j = a_j if q_j=+1 else a_j^dag; same for in_i.
    # Then o_j^(out) = sum_i S_{ji} o_i^(in) (EXACT! Check [o_j, o_k^dag] = q_j delta_{jk}!).
    # Convert to standard (a_0..a_{K-1}, a_0^dag..a_{K-1}^dag) ordering!
    K = len(in_idx)
    if K != len(out_idx):
        raise RuntimeError(f"Channel mismatch: {K} in vs {len(out_idx)} out")
    S_symp = np.zeros((2 * K, 2 * K), dtype=np.complex128)
    for j in range(K):
        for i in range(K):
            val = S_prop[j, i]
            if out_norms[j] > 0 and in_norms[i] > 0:
                S_symp[j, i] = val
                S_symp[j + K, i + K] = np.conj(val)
            elif out_norms[j] > 0 and in_norms[i] < 0:
                S_symp[j, i + K] = val
                S_symp[j + K, i] = np.conj(val)
            elif out_norms[j] < 0 and in_norms[i] > 0:
                S_symp[j + K, i] = val
                S_symp[j, i + K] = np.conj(val)
            else:  # both negative
                S_symp[j + K, i + K] = val
                S_symp[j, i] = np.conj(val)

    symp_err = gc.check_symplectic(S_symp)
    return {
        "w": float(w), "m": int(m), "xi": float(xi), "mu0": float(mu0),
        "in_labels": in_labels, "out_labels": out_labels,
        "in_norms": in_norms.tolist(), "out_norms": out_norms.tolist(),
        "S_prop": S_prop, "S_symp": S_symp,
        "pu_err": pu_err, "symp_err": symp_err,
        "in_k": [in_meta[i]["k"] for i in in_idx],
        "out_k": [out_meta[i]["k"] for i in out_idx],
        "in_vg": [in_meta[i]["vg_est"] for i in in_idx],
        "out_vg": [out_meta[i]["vg_est"] for i in out_idx],
    }


def analyze_bdg_mode(bdg, n_env=0.0, n_H_in=0.0, z_sq=0.0, phi_sq=0.0,
                     etas=None, n_loss=None):
    """Propagate Gaussian initial state through S_symp (2x2 or 3x3) and extract
    all populations, cross-correlators, LNs, and Duan/CS criteria."""
    K = len(bdg["in_labels"])
    S = bdg["S_symp"]
    in_map = {lbl: i for i, lbl in enumerate(bdg["in_labels"])}
    out_map = {lbl: i for i, lbl in enumerate(bdg["out_labels"])}

    # Build initial state
    mu0 = np.zeros(2 * K, dtype=np.complex128)
    sig0 = np.zeros((2 * K, 2 * K), dtype=np.complex128)
    for i, lbl in enumerate(bdg["in_labels"]):
        if lbl == "in":
            v = 1.0 + 2.0 * n_env
            sig0[i, i + K] = sig0[i + K, i] = v * math.cosh(2.0 * z_sq)
            sig0[i, i] = -v * np.exp(1.0j * phi_sq) * math.sinh(2.0 * z_sq)
            sig0[i + K, i + K] = np.conj(sig0[i, i])
        else:
            v = 1.0 + 2.0 * n_H_in
            sig0[i, i + K] = sig0[i + K, i] = v

    mu = S @ mu0
    sig = S @ sig0 @ S.T
    if etas is not None:
        if n_loss is None:
            n_loss = [0.0] * K
        mu, sig = gc.apply_loss(mu, sig, etas, n_loss=n_loss)

    res = {
        "w": bdg["w"], "m": bdg["m"], "n_ch": K,
        "in_labels": bdg["in_labels"], "out_labels": bdg["out_labels"],
        "pu_err": bdg["pu_err"], "symp_err": bdg["symp_err"],
        "n": {}, "LN": {}, "duan": {},
    }
    for lbl, j in out_map.items():
        res["n"][lbl] = float(np.real(0.5 * (sig[j, j + K] - 1.0) + mu[j] * mu[j + K]))
    if "out" in out_map and "dn" in out_map:
        jo, jn = out_map["out"], out_map["dn"]
        res["LN"]["out_dn"] = gc.log_negativity(sig, [jo], [jn])
        res["duan"]["out_dn"] = gc.duan_optimal_value(sig, jo, jn)
        res["c_out_dn"] = float(abs(0.5 * sig[jo, jn]))
        res["d_out_dn"] = float(abs(0.5 * sig[jo + K, jn]))
    if "out" in out_map and "down" in out_map:
        jo, jd = out_map["out"], out_map["down"]
        res["LN"]["out_down"] = gc.log_negativity(sig, [jo], [jd])
        res["duan"]["out_down"] = gc.duan_optimal_value(sig, jo, jd)
        res["c_out_down"] = float(abs(0.5 * sig[jo, jd]))
        res["d_out_down"] = float(abs(0.5 * sig[jo + K, jd]))
    if "down" in out_map and "dn" in out_map:
        jd, jn = out_map["down"], out_map["dn"]
        res["LN"]["down_dn"] = gc.log_negativity(sig, [jd], [jn])
        res["c_down_dn"] = float(abs(0.5 * sig[jd, jn]))
    if "out" in out_map and K == 3:
        jo = out_map["out"]
        rest = [j for j in range(K) if j != jo]
        res["LN"]["out_int"] = gc.log_negativity(sig, [jo], rest)
    elif "out" in out_map and K == 2:
        jo = out_map["out"]
        rest = [j for j in range(K) if j != jo]
        res["LN"]["out_int"] = gc.log_negativity(sig, [jo], rest)
    if "out" in out_map and "in" in in_map:
        jo, ii = out_map["out"], in_map["in"]
        res["R_in_out_sq"] = float(abs(bdg["S_prop"][jo, ii]) ** 2)
    res["S_prop"] = bdg["S_prop"]
    return res


def test_bdg_solver():
    print("=== Model 2 BdG solver verification ===")
    # Test 1: Nonrotating 1D-like dispersive horizon (v_th0 = 0, no centrifugal)
    prof_nr = lambda r: vortex_profile(r, v_in=1.5, v_out=0.2, r_h=20.0, w_h=2.0, v_th0=0.0)
    print("\n-- Nonrotating horizon (v_in=1.5, v_out=0.2, w_h=2.0, xi=0.5) --")
    for w in [0.1, 0.25, 0.4, 0.55, 0.8]:
        b = solve_bdg_scattering(w, 0, xi=0.5, prof=prof_nr, r_in=5.0, r_out=40.0,
                                 n_slices=200, include_centrifugal=False)
        an = analyze_bdg_mode(b, n_env=0.0)
        # Estimate Hawking temp from kappa = |v_r'(r_h)| (for tanh, max slope = (v_in-v_out)/(2 w_h)!)
        print(f"  w={w:.2f} ch={an['n_ch']} {b['in_labels']}->{b['out_labels']} "
              f"pu={b['pu_err']:.1e} symp={b['symp_err']:.1e} "
              f"n_out={an['n'].get('out',0):.4f} LN(o|dn)={an['LN'].get('out_dn',0):.4f} "
              f"LN(o|d)={an['LN'].get('out_down',0):.4f} LN(o|int)={an['LN'].get('out_int',0):.4f}")

    # Test 2: Rotating draining polariton vortex (v_in=1.5, v_out=0.1, v_th0=1.2, r_h=20, r_e=26)
    prof_rot = lambda r: vortex_profile(r, v_in=1.5, v_out=0.1, r_h=20.0, w_h=2.0,
                                        v_th0=1.5, r_e=26.0, w_e=2.5)
    print("\n-- Rotating draining polariton vortex (m=+3 vs -3, v_th0=1.5, r_h=20, r_e=26, xi=1.0) --")
    for w in [0.05, 0.12, 0.20, 0.28, 0.40, 0.55]:
        for m in [3, -3]:
            b = solve_bdg_scattering(w, m, xi=1.0, prof=prof_rot, r_in=10.0, r_out=46.0,
                                     n_slices=200, include_centrifugal=True)
            an = analyze_bdg_mode(b, n_env=0.0)
            print(f"  w={w:.2f} m={m:+d} ch={an['n_ch']} {b['in_labels']}->{b['out_labels']} "
                  f"pu={b['pu_err']:.1e} |R|^2={an.get('R_in_out_sq',0):.4f} "
                  f"n_out={an['n'].get('out',0):.4f} LN(o|dn)={an['LN'].get('out_dn',0):.4f} "
                  f"LN(o|d)={an['LN'].get('out_down',0):.4f} LN(o|int)={an['LN'].get('out_int',0):.4f}")

    # Test 3: Slice convergence check
    print("\n-- Slice convergence (w=0.12, m=+3, xi=1.0) --")
    for ns in [50, 100, 200, 400]:
        b = solve_bdg_scattering(0.12, 3, xi=1.0, prof=prof_rot, r_in=10.0, r_out=46.0,
                                 n_slices=ns, include_centrifugal=True)
        an = analyze_bdg_mode(b, n_env=0.0)
        print(f"  n_slices={ns:3d}: pu={b['pu_err']:.2e} |R|^2={an['R_in_out_sq']:.10f} "
              f"n_out={an['n']['out']:.10f} LN(o|dn)={an['LN'].get('out_dn',0):.10f} "
              f"LN(o|d)={an['LN'].get('out_down',0):.10f}")


if __name__ == "__main__":
    test_bdg_solver()
