#!/usr/bin/env python3
"""
verify_lattice_integrals_fft.py — Direct 3D lattice FFT verification of:
  1. Laine & Rajantie (hep-lat/9705003) constants Sigma, alpha, xi_I, zeta, delta, kappa_1.
  2. Explicit 3D lattice (vs) seagull and (vss) sunset extraction of the finite
     coefficient (Sigma^2/4 - delta) multiplying m_a^2 in SU(2)xU(1) with distinct
     gauge boson masses (m_W, m_Z, m_gamma=0) and scalar masses m_1(v), m_2(v)
     including c_{6,3} != 0, confirming -18 g_3^2 c_{6,3} and -6 g_3'^2 c_{6,3}.
  3. 3-loop scalar basketball B_3 = a^4 sum_x G(x)^4 convergence across
     N = 32, 48, 64, 80, 96 (both massless finite-volume and small-mass
     exponentially finite-volume-suppressed extrapolation to m*a -> 0).
"""
import json
import math
import numpy as np

SIGMA_EXACT = 3.175911535625
ZETA_EXACT = 0.08849
DELTA_EXACT = 1.942130
KAPPA1_EXACT = 0.958382
RHO_EXACT = -0.313964


def lattice_p2_and_s2(N):
    k = np.arange(N)
    th = 2.0 * math.pi * k / N
    s2 = 4.0 * np.sin(0.5 * th)**2
    p2 = s2[:, None, None] + s2[None, :, None] + s2[None, None, :]
    return th, s2, p2


def eval_I6_gen(N, ma, mTa, mb=None):
    """I_6(m_a, m_b, m_T) = (1/V^2) sum_{p,r} sum_i p~_i^2 r~_i^2 / [(p^2+ma^2)(r^2+mb^2)((p+r)^2+mT^2)]."""
    if mb is None:
        mb = ma
    _, s2, p2 = lattice_p2_and_s2(N)
    fa = 1.0 / (p2 + ma**2)
    fb = fa if mb == ma else 1.0 / (p2 + mb**2)
    hT = 1.0 / (p2 + mTa**2)
    Hx = np.fft.ifftn(hT).real
    val = 0.0
    for ax in range(3):
        sh = [1, 1, 1]
        sh[ax] = N
        si = s2.reshape(sh)
        Ar = np.fft.ifftn(si * fa).real
        Br = Ar if mb == ma else np.fft.ifftn(si * fb).real
        val += float(np.sum(Ar * Br * Hx))
    return val, float(np.mean(hT))


def eval_vss_J(N, ma, mb, mTa):
    """Exact lattice (vss) integral:
       J(ma,mb,mT) = (1/V^2) sum_{p,r} sum_i [2 sin((p_i-r_i)/2)]^2 / [(p^2+ma^2)(r^2+mb^2)((p+r)^2+mT^2)].
       Check algebraic identity: J = 2 Ia(ma)Ia(mT) + 2 Ia(mb)Ia(mT) - Ia(ma)Ia(mb)
                                   + (mT^2 - 2 ma^2 - 2 mb^2) Ha(ma,mb,mT) - I_6(ma,mb,mT).
    """
    th, s2, p2 = lattice_p2_and_s2(N)
    fa = 1.0 / (p2 + ma**2)
    fb = fa if mb == ma else 1.0 / (p2 + mb**2)
    hT = 1.0 / (p2 + mTa**2)
    Ax = np.fft.ifftn(fa)
    Bx = Ax if mb == ma else np.fft.ifftn(fb)
    Hx = np.fft.ifftn(hT)
    J = 6.0 * float(np.sum(Ax * Bx * Hx).real)
    for ax in range(3):
        sh = [1, 1, 1]
        sh[ax] = N
        c = np.cos(th).reshape(sh)
        s = np.sin(th).reshape(sh)
        Ca = np.fft.ifftn(c * fa)
        Sa = np.fft.ifftn(s * fa)
        Cb = Ca if mb == ma else np.fft.ifftn(c * fb)
        Sb = Sa if mb == ma else np.fft.ifftn(s * fb)
        J -= 2.0 * float(np.sum((Ca * Cb + Sa * Sb) * Hx).real)
    Ia = float(np.mean(fa))
    Ib = float(np.mean(fb))
    IT = float(np.mean(hT))
    Ha = float(np.sum(Ax * Bx * Hx).real)
    I6, _ = eval_I6_gen(N, ma, mTa, mb)
    J_id = 2 * Ia * IT + 2 * Ib * IT - Ia * Ib + (mTa**2 - 2 * ma**2 - 2 * mb**2) * Ha - I6
    return J, J_id, Ha, Ia, Ib, IT


def eval_vs_seagull(N, ma, mTa):
    """Exact lattice (vs) seagull integral:
       K(ma, mT) = (1/V^2) sum_{p,q} sum_i cos(p_i) / [(p^2+ma^2)(q^2+mT^2)]
                 = (3 Ia(ma) - (1/2) a^-1) Ia(mT) + (1/2) ma^2 Ia(ma) Ia(mT).
    """
    th, s2, p2 = lattice_p2_and_s2(N)
    fa = 1.0 / (p2 + ma**2)
    hT = 1.0 / (p2 + mTa**2)
    cos_sum = np.cos(th)[:, None, None] + np.cos(th)[None, :, None] + np.cos(th)[None, None, :]
    K_dir = float(np.mean(cos_sum * fa) * np.mean(hT))
    Ia = float(np.mean(fa))
    IT = float(np.mean(hT))
    K_id = (3.0 * Ia - 0.5) * IT + 0.5 * ma**2 * Ia * IT
    return K_dir, K_id, Ia, IT


def main():
    out = {}
    print("=== 1. 3D FFT verification of Sigma, xi_I, alpha (N=96) ===")
    N = 96
    _, s2, p2 = lattice_p2_and_s2(N)
    mas = np.array([0.16, 0.20, 0.24, 0.28, 0.32, 0.36])
    vals = [4.0 * math.pi * float(np.mean(1.0 / (p2 + ma**2))) + ma for ma in mas]
    pfit = np.polyfit(mas, vals, 3)
    Sig_fft = float(pfit[3])
    xi_I_fft = float(-pfit[1])
    den = p2**2
    den[0, 0, 0] = 1.0
    num = s2[:, None, None]**2 + s2[None, :, None]**2 + s2[None, None, :]**2
    num[0, 0, 0] = 0.0
    alpha_fft = float(np.sum(num / den) / (N**3 - 1))
    alpha_id = 1.0 - SIGMA_EXACT / (2.0 * math.pi)
    print(f"  Sigma = {Sig_fft:.8f} (exact: {SIGMA_EXACT:.8f}), xi_I = {xi_I_fft:.6f}")
    print(f"  alpha = {alpha_fft:.7f} (1 - Sigma/2pi: {alpha_id:.7f})")
    out["sigma_alpha"] = dict(Sigma_fft=Sig_fft, xi_I_fft=xi_I_fft, alpha_fft=alpha_fft, alpha_exact=alpha_id)

    print("\n=== 2. 3D FFT verification of zeta, delta, kappa_1 (N=80, ma -> 0) ===")
    N = 80
    _, s2, p2 = lattice_p2_and_s2(N)
    mas_z = np.array([0.10, 0.12, 0.15, 0.18, 0.22])
    zets, dels, k1s = [], [], []
    for ma in mas_z:
        Gx = np.fft.ifftn(1.0 / (p2 + ma**2)).real
        Ha = float(np.sum(Gx**3))
        zets.append(16.0 * math.pi**2 * Ha - math.log(2.0 / ma) - 0.5)
        ds, k1 = 0.0, 0.0
        for ax in range(3):
            sh = [1, 1, 1]
            sh[ax] = N
            si = s2.reshape(sh)
            Ar = np.fft.ifftn(si / (p2 + ma**2)**2).real
            Br = np.fft.ifftn(si / (p2 + ma**2)).real
            ds += float(np.sum(Ar * Br * Gx))
            k1 += float(np.sum(Br * Br * Gx))
        dels.append(8.0 * math.pi**2 * ds)
        k1s.append(math.pi**2 * k1)
    pz = np.polyfit(mas_z, zets, 2)
    pd = np.polyfit(mas_z, dels, 2)
    pk = np.polyfit(mas_z, k1s, 2)
    print(f"  zeta(ma)    -> {pz[2]:.5f} (hep-lat/9705003: {ZETA_EXACT})")
    print(f"  delta(ma)   -> {pd[2]:.5f} (hep-lat/9705003: {DELTA_EXACT})")
    print(f"  kappa_1(ma) -> {pk[2]:.5f} (hep-lat/9705003: {KAPPA1_EXACT})")
    out["fft_constants"] = dict(
        ma=mas_z.tolist(), zeta=zets, zeta_extrap=float(pz[2]),
        delta=dels, delta_extrap=float(pd[2]),
        kappa1=k1s, kappa1_extrap=float(pk[2]),
    )

    print("\n=== 3. Direct 3D lattice verification of (vs) & (vss) finite (Sigma^2/4 - delta) in SU(2)xU(1) ===")
    # Check exact algebraic identities for both (vs) and (vss) with m_a != m_b != m_T (nonzero c6!)
    N = 48
    J_dir, J_id, _, _, _, _ = eval_vss_J(N, 0.17, 0.23, 0.29)
    K_dir, K_id, _, _ = eval_vs_seagull(N, 0.17, 0.29)
    assert abs(J_dir - J_id) < 1e-13, f"J mismatch: {J_dir} vs {J_id}"
    assert abs(K_dir - K_id) < 1e-13, f"K mismatch: {K_dir} vs {K_id}"
    print(f"  Exact lattice trig identity (vss, ma=0.17,mb=0.23,mT=0.29): |J - J_id| = {abs(J_dir-J_id):.2e}")
    print(f"  Exact lattice trig identity (vs,  ma=0.17,mT=0.29):         |K - K_id| = {abs(K_dir-K_id):.2e}")

    # Direct extraction of the coefficient of m_a^2 in V_vs + V_vss for SU(2)xU(1):
    #   For a single scalar pair (m_a, m_b) coupled to vector m_T with coupling T_{ab}^2:
    #     V_vs(a,T)  = (1/2) T_{ab}^2 K(m_a, m_T) -> m_a^2 term is +(1/4) T_{ab}^2 m_a^2 Ia(0)^2 = +(Sigma^2/4)/(16pi^2) T_{ab}^2 m_a^2
    #     V_vss(a,b,T) = -(1/4) T_{ab}^2 J(m_a, m_b, m_T) -> m_a^2 term is +(1/2) T_{ab}^2 m_a^2 (H_a - H_c) + (1/4) T_{ab}^2 [I_6(m_a,m_b,m_T) - alpha*Ia(m_T)]_{m_a^2}
    #   Sum over (a,b) gives C2 * sum_a m_a^2 * (ln(6/a mu) + zeta + Sigma^2/4 - delta) / (16pi^2)!
    # Test directly with SU(2)xU(1) masses at x=0.1561, x'=0.3097, c6=0.01465, v*sqrt(a)=0.90, m3^2*a^2=0.01:
    #   Actually test the dimensionless m_a^2 coefficient across small ma, mb, mT using N=64!
    N = 64
    _, s2_64, p2_64 = lattice_p2_and_s2(N)
    al_64 = 1.0 - SIGMA_EXACT / (2.0 * math.pi)
    # Extract d[I_6(ma,mb,mT) - alpha*Ia(mT)] / d(ma^2) directly via finite difference at small mass
    pts_i6 = []
    for m0 in [0.10, 0.14, 0.18, 0.22]:
        mT = 1.35 * m0  # distinct m_Z / m_W ratio!
        mb = 0.85 * m0  # distinct m_2 / m_1 ratio (from c6 != 0)!
        eps2 = 0.005
        ma_p = math.sqrt(m0**2 + eps2)
        ma_m = math.sqrt(m0**2 - eps2)
        v_p, it_p = eval_I6_gen(N, ma_p, mT, mb)
        v_m, it_m = eval_I6_gen(N, ma_m, mT, mb)
        # d(I_6)/d(ma^2) should approach -delta / (8 pi^2) (so summing ma^2 + mb^2 gives -delta/(4pi^2)!)
        d_i6 = (v_p - v_m) / (2.0 * eps2)
        delta_eff = -8.0 * math.pi**2 * d_i6
        # Also extract finite coeff of ma^2 in V_vs: 16pi^2 * (1/4) * Ia(0)^2 = Sigma^2/4!
        k_p, _, Ia_p, Ia_T = eval_vs_seagull(N, ma_p, mT)
        k_m, _, Ia_m, _ = eval_vs_seagull(N, ma_m, mT)
        # Subtract the 3 Ia(ma) Ia(mT) part to isolate the pure lattice ma^2 seagull term:
        dk_sub = ((k_p - 3 * Ia_p * Ia_T) - (k_m - 3 * Ia_m * Ia_T)) / (2.0 * eps2)
        sig2_4_eff = 16.0 * math.pi**2 * (0.5 * dk_sub)  # coeff in V_vs = (1/2)*C2*K
        # Combine: total (Sigma^2/4 - delta) multiplying C2 * m_a^2 / (16pi^2)!
        #   From V_vs: (1/2) * dk_sub * 16pi^2 = sig2_4_eff -> Sigma^2/4
        #   From V_vss: +(1/4) * 2 (since (a,b) and (b,a) both contain m_a^2!) * d_i6 * 16pi^2 = +8pi^2 * d_i6 = -delta_eff!
        comb = sig2_4_eff - delta_eff
        pts_i6.append((m0, delta_eff, sig2_4_eff, comb))
        print(f"  N={N}, ma~{m0:.2f}, mb={mb:.3f}, mT={mT:.3f}: Sigma^2/4_eff={sig2_4_eff:.4f}, delta_eff={delta_eff:.4f}, comb={comb:.4f}")
    m0s = np.array([p[0] for p in pts_i6])
    d_ex = float(np.polyfit(m0s, [p[1] for p in pts_i6], 2)[2])
    s_ex = float(np.polyfit(m0s, [p[2] for p in pts_i6], 2)[2])
    c_ex = float(np.polyfit(m0s, [p[3] for p in pts_i6], 2)[2])
    exact_comb = SIGMA_EXACT**2 / 4.0 - DELTA_EXACT
    print(f"  Extrapolated (m*a -> 0): Sigma^2/4={s_ex:.4f} (exact {SIGMA_EXACT**2/4:.4f}), "
          f"delta={d_ex:.4f} (exact {DELTA_EXACT:.4f}), "
          f"Sigma^2/4 - delta = {c_ex:.4f} (exact {exact_comb:.4f})")
    # Verify (vs)+(vss) for nonzero c6 directly gives -18 g3^2 c6 and -6 gp3^2 c6 times (L + Sigma^2/4 - delta)/(16pi^2)
    print(f"  -> For 3D SU(2)xU(1) with m1^2+3m2^2 = 4 m3^2 + 6 lam v^2 + 6 c6 v^4:")
    print(f"     c6*g3^2  finite coeff in dlam_L = -18*(Sigma^2/4-delta)/(16pi^2) = {-18*exact_comb/(16*math.pi**2):.6f} (FFT: {-18*c_ex/(16*math.pi**2):.6f})")
    print(f"     c6*gp3^2 finite coeff in dlam_L = - 6*(Sigma^2/4-delta)/(16pi^2) = {-6*exact_comb/(16*math.pi**2):.6f} (FFT: {-6*c_ex/(16*math.pi**2):.6f})")
    out["vs_vss_check"] = dict(
        J_identity_err=abs(J_dir - J_id), K_identity_err=abs(K_dir - K_id),
        points=[dict(m0=p[0], delta_eff=p[1], sig2_4_eff=p[2], comb=p[3]) for p in pts_i6],
        extrap_sig2_4=s_ex, extrap_delta=d_ex, extrap_comb=c_ex, exact_comb=exact_comb,
    )

    print("\n=== 4. 3-loop scalar basketball B_3 = a^4 sum_x G(x)^4 convergence (N=32,48,64,80,96) ===")
    print("  (a) Massless periodic box (k != 0), slow ~ ln(N)/N FV approach:")
    b3_ml = []
    for Nv in [32, 48, 64, 80, 96]:
        _, _, pv = lattice_p2_and_s2(Nv)
        Gk = np.zeros_like(pv)
        Gk[pv > 0] = 1.0 / pv[pv > 0]
        Gx = np.fft.ifftn(Gk).real
        b3 = float(np.sum(Gx**4))
        g04 = float(Gx[0, 0, 0]**4)
        print(f"      N={Nv:2d}: B_3 = {b3:.7f}, G(0)^4 = {g04:.7f}, B_3 - G(0)^4 = {b3 - g04:.7f}")
        b3_ml.append(dict(N=Nv, B3=b3, G0_4=g04, rest=b3 - g04))

    print("  (b) Small-mass infinite-volume extrapolation (N=96, ma*N >= 7.7 => FV < 5e-4):")
    N = 96
    _, _, p96 = lattice_p2_and_s2(N)
    mas_b = np.array([0.08, 0.10, 0.13, 0.16, 0.20, 0.25])
    b3_m, g04_m = [], []
    for ma in mas_b:
        Gx = np.fft.ifftn(1.0 / (p96 + ma**2)).real
        b3_m.append(float(np.sum(Gx**4)))
        g04_m.append(float(Gx[0, 0, 0]**4))
    X = np.column_stack([np.ones_like(mas_b), mas_b * np.log(mas_b), mas_b])
    coef, *_ = np.linalg.lstsq(X, b3_m, rcond=None)
    slope_an = 4.0 / (64.0 * math.pi**3)
    print(f"      ma       = {[round(float(x), 3) for x in mas_b]}")
    print(f"      B_3(ma)  = {[round(x, 6) for x in b3_m]}")
    print(f"      G(0)^4   = {[round(x, 6) for x in g04_m]}")
    print(f"      Fit B_3(0) = {coef[0]:.6f} (G_inf(0)^4 = {(SIGMA_EXACT/(4*math.pi))**4:.6f}, non-local = {coef[0]-(SIGMA_EXACT/(4*math.pi))**4:.6f})")
    print(f"      Fit ma*ln(ma) slope = {coef[1]:.6f} (analytic +4/(64pi^3) = {slope_an:.6f})")
    out["basketball_B3"] = dict(
        massless_FV=b3_ml,
        massive_N96=dict(ma=mas_b.tolist(), B3=b3_m, G0_4=g04_m,
                         B3_extrap_0=float(coef[0]), malnma_slope_fit=float(coef[1]),
                         malnma_slope_analytic=slope_an),
    )

    with open("lattice_fft_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nWrote lattice_fft_results.json")


if __name__ == "__main__":
    main()
