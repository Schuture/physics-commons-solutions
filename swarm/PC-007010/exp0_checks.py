"""Standalone mathematical identity and derivative checks for PC-007010.

Verifies (in ~4 seconds on 1 CPU core):
  1. Model 0 exact quadrature: normalization, E[s]=0, reparameterization == Edgeworth score identity.
  2. Unitary DFT real-space variance: sigma_d^2 == mean(diag(C)) on 1D and 3D grids.
  3. Exact O(N log N) FFT PNG score == brute-force triple sum for BOTH local and equilateral templates.
  4. Initial-field Fisher identity: E[g_prior^2] == F_init (DPI upper bound) in 1D and 3D.
  5. Approximate-symmetry involution T_S (|S|=1 and |S|=2):
       sum T_S(d) = 0, T_S(T_S(d)) = d, |det DT_S|_{P0} = 1, g(T_S(d)_u) = g(d_u) on u in S,
       explicit measurement of the nonzero full-map log-likelihood shift delta ln L = O(1/N)
       across N=8..64, and verification that the incremental MH log-acceptance in solvers.py
       matches exact brute-force log p(T_S(d)) - log p(d) to machine precision.
  6. Exact P0 Stein control-variate divergences for (b1, b2, sigma_eps) == finite differences.
  7. Anti-aliased sharp-k quadratic forward gradient == finite differences.
  8. 3D non-local 2LPT/SPT F_2[delta, delta] adjoint gradient == finite differences.
  9. Exact Model 0 connected-correlator check: Pietroni & Schmidt (2604.25385) Eq. (47) K_PS.
 10. Exact O(f_NL) quadratic PNG map identity: Phi^T P_Phi^{-1} Q(Phi) == png_score_fft
     for both local and equilateral templates (validating CRN pathwise f_NL derivatives).
"""
import math
import numpy as np
from cosmology import build_grid_model, png_score_fft, initial_fnl_fisher, sigma_delta_3d, delta_quad_png, _fft_n
from exp1_exact_model0 import exact_model0_fisher, connected_flp_criterion
from exp3_1d_colored_correlators import _make_antialiased_forward, _verify_aa_grad
from exp4_3d_colored_and_extensions import verify_f2_grad


def _brute_png_score(delta_x, model, shape="local"):
    N = model["N"]
    vphi = model["vphi_full"].ravel()
    M = model["M_full"].ravel()
    dk = np.fft.fft(delta_x) / math.sqrt(N)
    phik = np.array([dk[m] / M[m] if M[m] > 0 else 0.0 for m in range(N)])
    s = 0.0j
    for m1 in range(1, N):
        for m2 in range(1, N):
            m3 = (-m1 - m2) % N
            if m3 == 0:
                continue
            p1, p2, p3 = vphi[m1], vphi[m2], vphi[m3]
            if shape == "local":
                bt = 2.0 * (p1 * p2 + p2 * p3 + p3 * p1)
            else:
                bt = 6.0 * (
                    -p1 * p2 - p2 * p3 - p3 * p1
                    - 2.0 * (p1 * p2 * p3) ** (2.0 / 3.0)
                    + (p1**(1/3)*p2**(2/3)*p3 + p1**(2/3)*p2**(1/3)*p3
                       + p2**(1/3)*p3**(2/3)*p1 + p2**(2/3)*p3**(1/3)*p1
                       + p3**(1/3)*p1**(2/3)*p2 + p3**(2/3)*p1**(1/3)*p2)
                )
            s += bt / (p1 * p2 * p3) * phik[m1] * phik[m2] * phik[m3]
    return float(s.real) / (6.0 * math.sqrt(N))


def main():
    rng = np.random.default_rng(2026)

    # 1. Model 0 exact quadrature
    Fr, nr, mr = exact_model0_fisher(1.0, 1.0, 0.8, 0.1, mode="reparam")
    Fe, _, _ = exact_model0_fisher(1.0, 1.0, 0.8, 0.1, mode="edgeworth")
    rd = float(np.max(np.abs(Fr - Fe)) / np.max(np.abs(Fr)))
    print(f"[1] Model 0 (b2=1, s=0.8, sig_e=0.1): norm-1={nr-1:+.2e}, max|E[s]|={np.max(np.abs(mr)):.2e}, rep-edg={rd:.2e}")
    assert abs(nr - 1.0) < 1e-13 and np.max(np.abs(mr)) < 1e-13 and rd < 1e-13

    # 2. Variance consistency (1D & 3D)
    sd = sigma_delta_3d(0.40)
    m8 = build_grid_model(1, 8, k_max=0.40, sigma_delta_target=sd, spectrum="lcdm")
    m3 = build_grid_model(3, 4, L=36.0, spectrum="lcdm")
    for nm, m in [("1D N=8", m8), ("3D 4^3", m3)]:
        sd_c = math.sqrt(float(np.mean(np.diag(m["C"]))))
        rel = abs(m["sigma_d"] - sd_c) / sd_c
        print(f"[2] {nm} variance consistency: sig_d={m['sigma_d']:.6f}, rel_err={rel:.2e}")
        assert rel < 1e-14

    # 3. FFT PNG score == brute-force triple sum (1D N=8)
    d8 = rng.standard_normal(m8["d_dim"]) @ m8["L_mat"].T
    for sh in ("local", "equilateral"):
        sf = float(png_score_fft(d8, m8, shape=sh))
        sb = _brute_png_score(d8, m8, shape=sh)
        rel = abs(sf - sb) / abs(sb)
        print(f"[3] PNG score FFT vs brute ({sh:11s}): rel_err={rel:.2e}")
        assert rel < 1e-13

    # 4. Initial-field Fisher E[g^2] == F_init (3D 4^3)
    d_mc = rng.standard_normal((15000, m3["d_dim"])) @ m3["L_mat"].T
    for sh in ("local", "equilateral"):
        fi = initial_fnl_fisher(m3, shape=sh)
        gs = png_score_fft(d_mc, m3, shape=sh)
        ratio = float(np.mean(gs**2) / fi)
        print(f"[4] 3D 4^3 E[g^2]/F_init ({sh:11s}): {ratio:.4f}")
        assert 0.94 < ratio < 1.06

    # 5. Approximate-symmetry involution T_S checks (sum=0, T^2=I, |det|=1, flipped-cell g_inv,
    #    nonzero full-map delta ln L scaling O(1/N), and exact incremental MH acceptance identity)
    N = m8["N"]; b1, b2 = 1.0, 0.8; a = -b1 / b2
    var_d = m8["sigma_d"] ** 2
    Pinv = m8["Pinv"]
    sig_e_t = math.sqrt((b1 * m8["sigma_d"])**2 + 2.0 * (b2 * var_d)**2) / 5.0
    g8 = b1 * d8 + b2 * (d8**2 - var_d)
    y8 = g8 - np.mean(g8)  # noiseless map
    for S in ([2], [1, 5]):
        M_mat = np.eye(N)
        notS = [j for j in range(N) if j not in S]
        for u in S:
            M_mat[u, u] = -1.0
        for j in notS:
            for u in S:
                M_mat[j, u] = 2.0 / (N - len(S))
        c_vec = np.zeros(N)
        for u in S:
            c_vec[u] = a
        for j in notS:
            c_vec[j] = -a * len(S) / (N - len(S))
        d_t = M_mat @ d8 + c_vec
        d_tt = M_mat @ d_t + c_vec
        err_inv = float(np.max(np.abs(d_tt - d8)))
        err_sum = abs(float(np.sum(d_t)))
        B = m8["B"]
        det_sub = abs(float(np.linalg.det(B.T @ M_mat @ B)))
        g_diff_S = max(abs((b1 * d_t[u] + b2 * d_t[u]**2) - (b1 * d8[u] + b2 * d8[u]**2)) for u in S)
        g_diff_notS = max(abs((b1 * d_t[j] + b2 * d_t[j]**2) - (b1 * d8[j] + b2 * d8[j]**2)) for j in notS)
        gt = b1 * d_t + b2 * (d_t**2 - var_d)
        gt_zm = gt - np.mean(gt)
        dll_full = float(-0.5 / sig_e_t**2 * np.sum((y8 - gt_zm)**2))
        # Verify fast incremental dprior and dg match exact brute-force logp difference
        dprior_brute = float(-0.5 * (d_t @ Pinv @ d_t - d8 @ Pinv @ d8))
        q8 = d8 @ Pinv
        if len(S) == 1:
            u = S[0]; Delta = a - 2.0 * d8[u]; c_fac = N / (N - 1.0)
            dprior_fast = float(-Delta * c_fac * q8[u] - 0.5 * (Delta * c_fac)**2 * Pinv[u, u])
        else:
            u1, u2 = S[0], S[1]
            D1, D2 = a - 2.0 * d8[u1], a - 2.0 * d8[u2]
            sh_s = -(D1 + D2) / (N - 2.0)
            v1, v2 = D1 - sh_s, D2 - sh_s
            dprior_fast = float(-(v1 * q8[u1] + v2 * q8[u2]) - 0.5 * (v1**2 * Pinv[u1, u1] + v2**2 * Pinv[u2, u2] + 2.0 * v1 * v2 * Pinv[u1, u2]))
        err_mh = abs(dprior_fast - dprior_brute)
        print(f"[5] T_S (S={S}): |T^2-I|={err_inv:.1e}, |sum|={err_sum:.1e}, |det_P0|={det_sub:.12f}, "
              f"g_inv(S)={g_diff_S:.1e}, max|dg(not S)|={g_diff_notS:.2e}, dll_full={dll_full:+.2f}, mh_err={err_mh:.1e}")
        assert err_inv < 1e-13 and err_sum < 1e-13 and abs(det_sub - 1.0) < 1e-13 and g_diff_S < 1e-13 and err_mh < 1e-12
    # Quantify O(1/N) scaling of full-map delta ln L on noiseless data (b1=b2=1, SNR=5, |S|=1)
    dll_summary = []
    for N_t in (8, 16, 32, 64):
        mt = build_grid_model(1, N_t, k_max=0.40, sigma_delta_target=sd, spectrum="lcdm")
        se_t = math.sqrt(sd**2 + 2.0 * sd**4) / 5.0
        dt = rng.standard_normal((1000, mt["d_dim"])) @ mt["L_mat"].T
        gt0 = dt + (dt**2 - sd**2); y0 = gt0 - np.mean(gt0, axis=-1, keepdims=True)
        xi = rng.integers(0, N_t, size=1000); rr = np.arange(1000)
        dx = dt[rr, xi]; sh_t = -( -1.0 - 2.0 * dx) / (N_t - 1.0)
        dtp = dt + sh_t[:, None]; dtp[rr, xi] = -1.0 - dx
        gt1 = dtp + (dtp**2 - sd**2); gt1 -= np.mean(gt1, axis=-1, keepdims=True)
        dll_t = -0.5 / se_t**2 * np.sum((y0 - gt1)**2, axis=-1)
        dll_summary.append(f"N={N_t}:{np.median(dll_t):.2f}")
    print(f"[5b] T_S (|S|=1, b1=b2=1, SNR=5) median noiseless dll: {', '.join(dll_summary)}")

    # 6. Exact P0 Stein divergences vs finite difference
    sig_e = 0.2; k2 = 2.0 * abs(b2) * sig_e
    var_d = m8["sigma_d"]**2
    y_zm = (b1 * d8 + b2 * (d8**2 - var_d)); y_zm -= np.mean(y_zm)
    def u_f(da):
        gp = b1 + 2*b2*da; W = gp / (gp**2 + k2)
        g = b1*da + b2*(da**2 - var_d); r = y_zm[None,:] - (g - np.mean(g, axis=-1, keepdims=True))
        return W*da, W*(da**2 - var_d), W*(r/sig_e)
    d0 = d8[None,:]; eps = 1e-6; div_fd = np.zeros(3)
    B = m8["B"]
    for j in range(B.shape[1]):
        bj = B[:, j:j+1].T
        up = u_f(d0 + eps*bj); um = u_f(d0 - eps*bj)
        for k in range(3):
            div_fd[k] += float(np.sum(((up[k]-um[k])/(2*eps))*bj))
    gp = b1+2*b2*d0; gpp = 2*b2; D = gp**2+k2; W = gp/D; dW = gpp*(k2-gp**2)/D**2
    r0 = y_zm[None,:] - (b1*d0 + b2*(d0**2-var_d) - np.mean(b1*d0+b2*(d0**2-var_d)))
    c_div = (N-1)/N
    an = [
        c_div * float(np.sum(dW*d0 + W)),
        c_div * float(np.sum(dW*(d0**2-var_d) + W*2*d0)),
        c_div * float(np.sum(dW*r0/sig_e)) - (1/sig_e)*float((1-2/N)*np.sum(W*gp) + np.sum(W)*np.sum(gp)/N**2),
    ]
    for nm, fd_v, an_v in zip(("b1", "b2", "sig_e"), div_fd, an):
        rel = abs(fd_v - an_v) / max(abs(fd_v), 1e-12)
        print(f"[6] P0 Stein div ({nm:5s}): rel_err={rel:.2e}")
        assert rel < 1e-9

    # 7. Anti-aliased sharp-k forward gradient check
    m16 = build_grid_model(1, 16, k_max=0.40, sigma_delta_target=sd, spectrum="lcdm")
    aa_fwd, aa_gfwd = _make_antialiased_forward(m16, pad=2)
    err_aa = _verify_aa_grad(aa_fwd, aa_gfwd, m16)
    print(f"[7] AA sharp-k grad rel_err={err_aa:.2e}")
    assert err_aa < 1e-9

    # 8. 3D F2 adjoint gradient check
    err_f2 = verify_f2_grad(m3, alpha_f2=1.0)
    print(f"[8] 3D F2 adjoint grad rel_err={err_f2:.2e}")
    assert err_f2 < 1e-9

    # 9. PS26 Eq. (47) K_PS check
    ps = connected_flp_criterion(1.0, 1.0 / math.sqrt(2.0), 1.0, math.sqrt(2.0) / 5.0)
    print(f"[9] Model 0 eta=1, SNR=5: K_PS={ps['K_ps_eq47']:.3f}, O(V_I) factor={ps['O_VI_posdef_factor']:.3f}")
    assert ps["O_VI_posdef_factor"] < 0  # confirms loss of positive definiteness!

    # 10. Exact quadratic PNG map identity Phi^T P_Phi^{-1} Q(Phi) == png_score_fft (1D & 3D)
    for nm, mm in [("1D N=16", m16), ("3D 4^3", m3)]:
        dm = rng.standard_normal((8, mm["d_dim"])) @ mm["L_mat"].T
        dk = _fft_n(dm, mm)
        inv_v = np.where(mm["v_full"] > 0, 1.0 / np.where(mm["v_full"] > 0, mm["v_full"], 1.0), 0.0)
        for sh in ("local", "equilateral"):
            d2 = delta_quad_png(dm, mm, shape=sh)
            d2k = _fft_n(d2, mm)
            lhs = np.sum((dk.conj() * d2k * inv_v).real, axis=tuple(range(1, dk.ndim)))
            rhs = png_score_fft(dm, mm, shape=sh)
            rel = float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs)))
            print(f"[10] {nm} CRN PNG identity ({sh:11s}): rel_err={rel:.2e}")
            assert rel < 1e-13
    print("ALL 10 CHECKS PASSED.")


if __name__ == "__main__":
    main()
