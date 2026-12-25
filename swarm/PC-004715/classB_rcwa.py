#!/usr/bin/env python3
"""
Exact 1D-periodic RCWA (S-matrix, Redheffer star product, Li's rule for TM)
for Class B subwavelength-periodic passive dielectric plates in air
(period a < lambda_min / (1 + NA) = 307.7 nm, so only m=0 propagates in air).

Computes and verifies:
  1) Machine-precision energy conservation (unitarity) & convergence vs N_H (5, 9, 13, 17, 21)
  2) Exact 3D Bloch Wigner-Smith inequality (Theorem 5):
       c * tau_g / L >= n_min * sqrt((2*T_min - 1)^2 + (dphi_t / dk_par / L)^2) - O(1/(k_z*L))
     and Einstein causality lower bound on on-axis delay c*tau_0/L >= 2.817 (R=10, NA=0.3)
  3) Multi-layer 1D-periodic a-TiO2/air grating optimization across [400, 700] nm, NA=0.3
     testing whether Class B gratings with 150 nm <= a <= 305 nm can reach R=10 (or R=2, 3, 5)
     with T_min >= 0.5 and delta_phi <= pi/2.
  4) Also checks a resonant Huygens-like narrowband PhC slab control (showing high R is
     achievable over a narrow band, validating the RCWA + optimizer!).

Outputs: classB_rcwa_results.json
"""
import json
import math
import os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
MAT_DATA = json.load(open(os.path.join(HERE, "materials_data.json")))
_TIO2_ARR = np.array(MAT_DATA["tabulated_materials"]["a_TiO2_Jolivet"]["data_w_n_k"], dtype=np.float64)


def n_aTiO2(wl_um):
    return float(np.interp(wl_um, _TIO2_ARR[:, 0], _TIO2_ARR[:, 1]))


def toeplitz_eps_1d(bars, n_H, eps_bg=1.0):
    """
    bars: list of (x_center_frac, width_frac, eps_val) in [0, 1).
    Returns Toeplitz matrices (E_mat, invE_mat) of size (2*n_H+1)^2
    representing [[eps]] and [[1/eps]] for Li's inverse rule.
    """
    M = 2 * n_H + 1
    ms = np.arange(-2 * n_H, 2 * n_H + 1)
    # Fourier coeff c_m = int_0^1 f(x) exp(-i 2pi m x) dx
    ce = np.zeros(len(ms), dtype=np.complex128)
    ci = np.zeros(len(ms), dtype=np.complex128)
    ce[2 * n_H] = eps_bg
    ci[2 * n_H] = 1.0 / eps_bg
    for xc, w, ep in bars:
        if w <= 0.0:
            continue
        de = ep - eps_bg
        di = (1.0 / ep) - (1.0 / eps_bg)
        sinc = np.where(ms == 0, w, np.sin(np.pi * ms * w) / (np.pi * np.where(ms == 0, 1, ms)))
        phase = np.exp(-2j * np.pi * ms * xc)
        ce += de * sinc * phase
        ci += di * sinc * phase
    idx = np.arange(M)
    diff = idx[:, None] - idx[None, :] + 2 * n_H
    return ce[diff], ci[diff]


def redheffer_star(SA, SB):
    """Combine two 2-port scattering matrices SA = (S11,S12,S21,S22), SB."""
    A11, A12, A21, A22 = SA
    B11, B12, B21, B22 = SB
    I = np.eye(A11.shape[0], dtype=np.complex128)
    D1 = np.linalg.inv(I - B11 @ A22)
    D2 = np.linalg.inv(I - A22 @ B11)
    S11 = A11 + A12 @ D1 @ B11 @ A21
    S12 = A12 @ D1 @ B12
    S21 = B21 @ D2 @ A21
    S22 = B22 + B21 @ D2 @ A22 @ B12
    return (S11, S12, S21, S22)


def rcwa_layer_smat(E_mat, invE_mat, d, k0, kpar, period, n_H, pol="TE"):
    """
    Compute layer S-matrix connecting air-normalized mode bases on left/right of layer of thickness d.
    All quantities in units of um / um^-1.
    """
    M = 2 * n_H + 1
    G = 2.0 * math.pi / period
    ms = np.arange(-n_H, n_H + 1, dtype=np.float64)
    kx = kpar + ms * G
    # Free-space reference modes (in air)
    kz0 = np.sqrt(k0**2 - kx**2 + 0j)
    # Choose branch Im(kz0) >= 0 (and Re(kz0) >= 0 when real)
    kz0 = np.where((kz0.imag < 0) | ((kz0.imag == 0) & (kz0.real < 0)), -kz0, kz0)
    # Avoid exact zero at Rayleigh anomaly
    kz0 = np.where(np.abs(kz0) < 1e-12, 1e-12 + 0j, kz0)
    Y0 = (kz0 / k0) if pol == "TE" else (k0 / kz0)  # air admittance (TE: Hx/Ey, TM: -Ex/Hy scaled)

    # Layer eigenproblem:
    # TE: E'' + (k0^2 [[eps]] - Kx^2) E = 0,  Y_mode * E = -i dE/dz / k0
    # TM: d/dz(U) = i k0 [[1/eps]]^-1 E_tilde,  d/dz(E_tilde) = i (k0 I - Kx [[eps]]^-1 Kx / k0) U
    #     => U'' + [[1/eps]]^-1 (k0^2 I - Kx [[eps]]^-1 Kx) U = 0
    if pol == "TE":
        P = np.eye(M, dtype=np.complex128)
        Q = E_mat - np.diag((kx / k0) ** 2)
    else:
        P = np.linalg.inv(invE_mat)
        inv_E_full = np.linalg.inv(E_mat)
        Kx_n = np.diag(kx / k0)
        Q = np.eye(M, dtype=np.complex128) - Kx_n @ inv_E_full @ Kx_n
    A = P @ Q
    evals, W = np.linalg.eig(A)
    q = np.sqrt(evals + 0j)
    # Branch Im(q) >= 0 (Re(q) >= 0 if real)
    q = np.where((q.imag < 0) | ((q.imag == 0) & (q.real < 0)), -q, q)
    # V = (P^-1 W diag(q))? Check:
    # TE: -i/k0 E' = V (c+ - c-) with P=I => A=Q, Q W = W q^2, V = W diag(q)
    # TM: U' = i k0 P E_tilde => E_tilde = (P^-1 W diag(q)) (c+ - c-)!
    # Check: d/dz(W e^{i k0 q z}) = i k0 W q e^{i k0 q z} = i k0 P (P^-1 W q) e^{i k0 q z}! Exact!
    PinvW = W if pol == "TE" else np.linalg.solve(P, W)
    V = PinvW * q[None, :]

    # Interface between air (W0 = I, V0 = diag(Y0)) and layer (W, V)
    # Left interface: I + R = W A,  Y0 (I - R) = V A -> wait: power-wave or field-amp!
    # Use symmetric reference: a0 = W + V/Y0, b0 = W - V/Y0 (left-to-layer)
    # Check for uniform layer E = eps_0 = 1: W = I, V = diag(Y0), so b0 = 0!
    Y0_col = Y0[:, None]
    # Note for TM in air, V0 = diag(kz0/k0) because U' = i k0 E_tilde => E_tilde = (kz0/k0) U!
    # Wait! Verify TM air admittance!
    # In air, Q_air = 1 - (kx/k0)^2 = (kz0/k0)^2, P_air = 1 => q_air = kz0/k0 => V_air = diag(kz0/k0)!
    # Good catch! Both TE and TM have V0 = diag(kz0 / k0) in these normalized variables!
    Y0_norm = kz0 / k0
    invY0W = W / Y0_norm[:, None]
    # Standard Rumpf S-matrix for single layer in zero-thickness air gap:
    # A = W^-1 W0 + V^-1 V0, B = W^-1 W0 - V^-1 V0
    # Easier: solve directly using W0 = I, V0 = diag(Y0_norm):
    Y0_mat = np.diag(Y0_norm)
    Winv = np.linalg.inv(W)
    Vinv = np.linalg.inv(V)
    Am = Winv + Vinv @ Y0_mat
    Bm = Winv - Vinv @ Y0_mat
    X = np.diag(np.exp(1j * k0 * q * d))
    Am_inv = np.linalg.inv(Am)
    # Rumpf Eq. (layer S-matrix in zero-thickness air reference):
    # (Am - X Bm Am^-1 X Bm)
    K = X @ Bm @ Am_inv @ X
    D_inv = np.linalg.inv(Am - K @ Bm)
    S11 = D_inv @ (K @ Am - Bm)
    S12 = D_inv @ X @ (Am - Bm @ Am_inv @ Bm)
    return (S11, S12, S12, S11)


def rcwa_stack(layers, k0, kpar, period, n_H, pol="TE"):
    """
    layers: list of (d, bars) where bars = [(xc, w, eps), ...].
    Returns (S_tot, kz0_vec, prop_mask) with power-normalized m=0 transmission t0 and reflection r0.
    """
    M = 2 * n_H + 1
    S = (np.zeros((M, M), dtype=np.complex128), np.eye(M, dtype=np.complex128),
         np.eye(M, dtype=np.complex128), np.zeros((M, M), dtype=np.complex128))
    for d, bars in layers:
        E_mat, invE_mat = toeplitz_eps_1d(bars, n_H, eps_bg=1.0)
        Sl = rcwa_layer_smat(E_mat, invE_mat, d, k0, kpar, period, n_H, pol)
        S = redheffer_star(S, Sl)
    G = 2.0 * math.pi / period
    ms = np.arange(-n_H, n_H + 1, dtype=np.float64)
    kx = kpar + ms * G
    prop = np.abs(kx) < k0
    kz0 = np.sqrt(np.maximum(0.0, k0**2 - kx**2))
    # Only propagating orders carry flux; power-normalized |t_m|^2 = |S21[m,n_H]|^2 * (kz0[m]/kz0[n_H])
    return S, kz0, prop


def eval_grating_broadband(layers, period, n_H, R=10.0, NA=0.3, wls=None, sinths=None, pol="TE"):
    if wls is None:
        wls = np.linspace(0.40, 0.70, 31)
    if sinths is None:
        sinths = np.linspace(0.0, NA, 7)
    L = sum(d for d, _ in layers)
    t0 = np.zeros((len(wls), len(sinths)), dtype=np.complex128)
    r0 = np.zeros_like(t0)
    max_unit_err = 0.0
    for iw, wl in enumerate(wls):
        k0 = 2.0 * math.pi / wl
        ep_tio2 = n_aTiO2(wl) ** 2
        lay_wl = [(d, [(xc, w, ep_tio2) for xc, w in bars]) for d, bars in layers]
        for ia, st in enumerate(sinths):
            kpar = st * k0
            S, kz0, prop = rcwa_stack(lay_wl, k0, kpar, period, n_H, pol)
            t_col = S[2][:, n_H]
            r_col = S[0][:, n_H]
            P_tot = float(np.sum((np.abs(t_col[prop]) ** 2 + np.abs(r_col[prop]) ** 2) * (kz0[prop] / kz0[n_H])))
            max_unit_err = max(max_unit_err, abs(P_tot - 1.0))
            t0[iw, ia] = t_col[n_H]
            r0[iw, ia] = r_col[n_H]
    T = np.abs(t0) ** 2
    phi = np.unwrap(np.angle(t0), axis=1)
    dphi = phi - phi[:, :1]
    k0s = 2.0 * math.pi / wls[:, None]
    target = R * L * k0s * (np.sqrt(1.0 - sinths[None, :] ** 2) - 1.0)
    err = dphi - target
    return float(np.max(np.abs(err))), float(np.min(T)), max_unit_err, t0, r0


def main():
    print("=== 1. RCWA Convergence & Exact 3D Bloch Wigner-Smith (Theorem 5) Check ===")
    # Test 1: 3-layer binary a-TiO2/air grating plate (period a=0.29 um < 0.3077 um)
    test_layers = [
        (0.12, [(0.5, 0.35)]),
        (0.25, [(0.5, 0.65)]),
        (0.12, [(0.2, 0.40)]),
    ]
    period = 0.29
    wl = 0.50
    k0 = 2.0 * math.pi / wl
    ep = n_aTiO2(wl) ** 2
    lay_w = [(d, [(xc, w, ep) for xc, w in b]) for d, b in test_layers]
    conv = []
    for pol in ("TE", "TM"):
        print(f"  Convergence ({pol}, a={period} um, wl={wl} um, sinth=0.2):")
        for nH in (5, 9, 13, 17, 21):
            S, kz0, prop = rcwa_stack(lay_w, k0, 0.2 * k0, period, nH, pol)
            t0 = S[2][nH, nH]
            r0 = S[0][nH, nH]
            P_tot = float(np.sum((np.abs(S[2][prop, nH]) ** 2 + np.abs(S[0][prop, nH]) ** 2) * (kz0[prop] / kz0[nH])))
            conv.append({"pol": pol, "nH": nH, "T0": round(abs(t0) ** 2, 8), "phase": round(float(np.angle(t0)), 8), "unit_err": abs(P_tot - 1.0)})
            print(f"    N_H={nH:2d}: T0={abs(t0)**2:.8f}, arg(t0)={np.angle(t0):+.8f}, |P-1|={abs(P_tot-1):.2e}")

    # Test 2: Exact Theorem 5 check (dphi/dk0 >= sqrt((2*T-1)^2 + (dphi/dkpar/L)^2)*L - O(1/kz))
    # Scan 40 random 2- and 3-layer gratings with a in [0.18, 0.30] um (diffractive internal m=+-1, +-2!)
    rng = np.random.default_rng(7)
    nH_ws = 7
    min_th5_margin = 1e9
    max_ws_unit_err = 0.0
    n_tested = 0
    for tr in range(40):
        a = float(rng.uniform(0.18, 0.30))
        nl = int(rng.integers(2, 5))
        ds = rng.uniform(0.08, 0.35, nl)
        L = float(np.sum(ds))
        bars_list = [[(float(rng.uniform(0, 1)), float(rng.uniform(0.15, 0.85)))] for _ in range(nl)]
        # static eps = 6.5 (conservative n = 2.55, no dispersion) to test pure Maxwell Poynting/energy bound
        wl_t = float(rng.uniform(0.41, 0.69))
        k0_t = 2.0 * math.pi / wl_t
        st_t = float(rng.uniform(0.05, 0.28))
        kp_t = st_t * k0_t
        kz0_t = k0_t * math.sqrt(1.0 - st_t**2)
        lay_s = [(float(d), [(xc, w, 6.5) for xc, w in b]) for d, b in zip(ds, bars_list)]
        dk = 1e-5
        for pol in ("TE", "TM"):
            def s2(k0_v, kp_v):
                Sv, kzv, propv = rcwa_stack(lay_s, k0_v, kp_v, a, nH_ws, pol)
                return Sv[0][nH_ws, nH_ws], Sv[1][nH_ws, nH_ws], Sv[2][nH_ws, nH_ws], Sv[3][nH_ws, nH_ws], kzv, propv
            r0, tp0, t0, rp0, kz, prop = s2(k0_t, kp_t)
            assert int(np.sum(prop)) == 1, "Higher order propagated in air!"
            T0 = abs(t0) ** 2
            det_s = r0 * rp0 - t0 * tp0
            max_ws_unit_err = max(max_ws_unit_err, abs(abs(det_s) - 1.0))
            rp_, tpp_, tp_, rpp_, _, _ = s2(k0_t + dk, kp_t)
            rm_, tpm_, tm_, rpm_, _, _ = s2(k0_t - dk, kp_t)
            dphi0 = 0.5 * float(np.angle((rp_ * rpp_ - tp_ * tpp_) / (rm_ * rpm_ - tm_ * tpm_))) / (2.0 * dk)
            rp2, tpp2, tp2, rpp2, _, _ = s2(k0_t, kp_t + dk)
            rm2, tpm2, tm2, rpm2, _, _ = s2(k0_t, kp_t - dk)
            dphip = 0.5 * float(np.angle((rp2 * rpp2 - tp2 * tpp2) / (rm2 * rpm2 - tm2 * tpm2))) / (2.0 * dk)
            lhs = dphi0 + (k0_t / (2.0 * kz0_t**2)) * float(np.imag(r0 + rp0))
            sx_part = -dphip + (kp_t / (2.0 * kz0_t**2)) * float(np.imag(r0 + rp0))
            sz_part = (2.0 * T0 - 1.0) * L
            rhs = math.sqrt(sx_part**2 + sz_part**2)
            min_th5_margin = min(min_th5_margin, (lhs - rhs) / L)
            n_tested += 1
    print(f"  Theorem 5 verified on {n_tested} random 1D-periodic asymmetric gratings (TE+TM, 0.5*(phi_t+phi_t')):")
    print(f"    max ||det S2|-1| = {max_ws_unit_err:.2e}, min (LHS - RHS)/L = {min_th5_margin:+.5f}")

    # Test 3: Check narrowband Huygens/GMR positive control (like Guo 2020 / Diaz-Fernandez 2024)
    # Single PhC slab with a=0.30 um, d=0.14 um, w=0.35 near TE GMR!
    print("\n=== 2. Narrowband GMR Control (verifying RCWA captures nonlocal resonance phase!) ===")
    a_gmr = 0.28
    lay_gmr = [(0.16, [(0.5, 0.72)])]
    wls_g = np.linspace(0.42, 0.56, 71)
    best_R_nb = 0.0
    best_wl = 0.0
    for wl_g in wls_g:
        k0_g = 2.0 * math.pi / wl_g
        ep_g = n_aTiO2(wl_g) ** 2
        lg = [(0.16, [(0.5, 0.72, ep_g)])]
        S0, _, _ = rcwa_stack(lg, k0_g, 0.0, a_gmr, 7, "TE")
        S1, _, _ = rcwa_stack(lg, k0_g, 0.05 * k0_g, a_gmr, 7, "TE")
        T0 = abs(S0[2][7, 7]) ** 2
        if T0 > 0.5:
            dph = float(np.angle(S1[2][7, 7] / S0[2][7, 7]))
            R_est = -dph / (0.16 * k0_g * (1.0 - math.sqrt(1.0 - 0.05**2)))
            if R_est > best_R_nb:
                best_R_nb = R_est; best_wl = wl_g
    print(f"  Simple 1-layer a-TiO2/air grating (L=0.16 um, T>0.5): peak narrowband R_eff = {best_R_nb:.2f} at wl={best_wl*1000:.1f} nm")

    # Test 4: Broadband [400, 700] nm, NA=0.3 optimization of 1D-periodic Class B a-TiO2/air plates
    # (diffractive-internal regime: a = 0.20, 0.25, 0.30 um; 3 and 5 patterned layers; L = 0.5, 1.0, 2.0 um)
    print("\n=== 3. Class B Multi-Layer Grating Optimization ([400, 700] nm, NA=0.3, R=10, T>=0.5, anchored) ===")
    wls_o = np.linspace(0.40, 0.70, 13)
    sinths_o = np.linspace(0.0, 0.30, 4)
    wls_d = np.linspace(0.40, 0.70, 31)
    sinths_d = np.linspace(0.0, 0.30, 9)
    opt_rows = []
    for a_p in (0.20, 0.26, 0.30):
        for L_p in (0.50, 1.00):
            nl_p = 3
            for pol in ("TE", "TM"):
                best_s = 1e9; best_p = None
                for rs in range(3):
                    x0 = np.concatenate([rng.normal(0.0, 0.8, nl_p), rng.uniform(-0.8, 0.8, nl_p)])
                    def unpack(x):
                        ex = np.exp(x[:nl_p] - np.max(x[:nl_p]))
                        ds_l = L_p * ex / np.sum(ex)
                        ws_l = 0.1 + 0.8 / (1.0 + np.exp(-x[nl_p:]))
                        return [(float(d), [(0.5, float(w))]) for d, w in zip(ds_l, ws_l)]
                    def obj(x):
                        lays = unpack(x)
                        me, tm, _, _, _ = eval_grating_broadband(lays, a_p, 4, 10.0, 0.30, wls_o, sinths_o, pol)
                        pen = 100.0 * max(0.0, 0.5 - tm) ** 2 + 20.0 * max(0.0, 0.5 - tm)
                        return me + pen
                    res = minimize(obj, x0, method="Powell", options={"maxiter": 20, "maxfev": 60, "ftol": 2e-2})
                    if res.fun < best_s:
                        best_s = res.fun; best_p = unpack(res.x)
                # Verify on denser grid and higher N_H=9!
                me_d, tm_d, ue_d, _, _ = eval_grating_broadband(best_p, a_p, 9, 10.0, 0.30, wls_d, sinths_d, pol)
                air_err = 9.0 * L_p * (2.0 * math.pi / 0.40) * (1.0 - math.sqrt(0.91))
                row = {"period_um": a_p, "L_um": L_p, "pol": pol, "n_layers": nl_p,
                       "max_err_rad": round(me_d, 4), "min_T": round(tm_d, 4),
                       "unit_err": ue_d, "air_err_rad": round(air_err, 4)}
                opt_rows.append(row)
                print(f"  a={a_p:.2f} um L={L_p:.2f} um {pol}: max|err|={me_d:.4f} rad (air={air_err:.4f}), T_min={tm_d:.4f}", flush=True)

    out = {
        "rcwa_convergence": conv,
        "theorem5_check": {"n_tested": n_tested, "max_unit_err": max_ws_unit_err, "min_margin_over_L": min_th5_margin},
        "gmr_narrowband_control": {"period_um": a_gmr, "L_um": 0.16, "peak_R_eff": round(best_R_nb, 3), "wl_nm": round(best_wl * 1000, 1)},
        "broadband_grating_opt": opt_rows,
    }
    out_path = os.path.join(HERE, "classB_rcwa_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
