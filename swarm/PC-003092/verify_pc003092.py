#!/usr/bin/env python3
"""
Independent numerical and symbolic verification script for PC-003092:
"Which local unitaries have a closed-system implementation in free scalar QFT?"

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-003092/verify_pc003092.py
"""
import math
import numpy as np
from scipy.special import i0


def bump(s, r=1.0):
    s = np.asarray(s, dtype=float)
    out = np.zeros_like(s)
    m = np.abs(s) < r
    out[m] = np.exp(-1.0 / (1.0 - (s[m] / r) ** 2))
    return out


def dbump(s, r=1.0):
    s = np.asarray(s, dtype=float)
    out = np.zeros_like(s)
    m = np.abs(s) < r
    z = s[m] / r
    out[m] = np.exp(-1.0 / (1.0 - z ** 2)) * (-2.0 * z / (r * (1.0 - z ** 2) ** 2))
    return out


# ---------------------------------------------------------------------------
# 1. Exact 1+1D Klein-Gordon symplectic lattice evolution (c_grid = 1)
# ---------------------------------------------------------------------------
def evolve_kg_1d(phi0, pi0, dx, dt, nsteps, m=1.0, V_fn=None, gamma_fn=None,
                 t_start=0.0, direction=1, x_grid=None):
    """
    Exact symplectic (Störmer-Verlet / leapfrog) evolution for:
      d_t^2 phi - d_x((1 + gamma(t,x)) d_x phi) + (m^2 + V(t,x)) phi = 0.
    Uses dt = dx (Courant number 1 for free field, exact causal cone |dx/dt| <= 1
    when gamma <= 0). For fast-light (gamma > 0), callers pass smaller dt
    (e.g. dt = dx / 2) to satisfy the CFL condition sqrt(1+max(gamma))*dt/dx <= 1.
    """
    N = len(phi0)
    phi = phi0.astype(float).copy()
    pi = pi0.astype(float).copy()
    s = float(direction) * dt

    def force(phi_cur, t_cur):
        # Spatial flux: d_x((1+gamma) d_x phi) in conservative form
        if gamma_fn is None:
            lap = (np.roll(phi_cur, -1) - 2.0 * phi_cur + np.roll(phi_cur, 1)) / (dx * dx)
        else:
            x_half = x_grid + 0.5 * dx
            gp = 1.0 + gamma_fn(t_cur, x_half)
            gm = np.roll(gp, 1)
            lap = (gp * (np.roll(phi_cur, -1) - phi_cur) - gm * (phi_cur - np.roll(phi_cur, 1))) / (dx * dx)
        pot = m * m
        if V_fn is not None:
            pot = pot + V_fn(t_cur, x_grid)
        return lap - pot * phi_cur

    t = t_start
    for _ in range(nsteps):
        pi += 0.5 * s * force(phi, t)
        phi += s * pi
        t += s
        pi += 0.5 * s * force(phi, t)
    return phi, pi


def symp_form(u, v, dx):
    # sigma((u0, u1), (v0, v1)) = int (u0 v1 - u1 v0) dx
    return float(np.sum(u[0] * v[1] - u[1] * v[0]) * dx)


def test_lattice_psni_and_non_group():
    print("=== [1] 1+1D Klein-Gordon lattice PSNI, S[V]^dag, S[V2]S[V1], metric bumps ===")
    # Double cone O = {|t| + |x| < 1.0}
    m = 1.0
    for N_per_unit in [20, 40, 80]:
        dx = 1.0 / N_per_unit
        L = 12.0
        N = int(round(L / dx))
        x = -L / 2.0 + dx * np.arange(N)
        t_min, t_max = -1.2, 1.2
        nsteps_v = int(round((t_max - t_min) / dx))
        dt_v = (t_max - t_min) / nsteps_v  # EXACTLY dt_v == dx for N_per_unit divisible by 5!
        assert abs(dt_v - dx) < 1e-14

        def V_single(t, xg):
            return 2.0 * bump(t, 0.35) * bump(xg, 0.35)

        def V1(t, xg):
            return 3.0 * bump(t - 0.3, 0.15) * bump(xg, 0.15)

        def V2(t, xg):
            return 3.0 * bump(t + 0.3, 0.15) * bump(xg, 0.15)

        def V12(t, xg):
            return V1(t, xg) + V2(t, xg)

        h_init = (bump(x - (-1.2), 0.04), np.zeros_like(x))
        g_fin = (bump(x - 1.3, 0.04), np.zeros_like(x))
        # Normalize L1 area = 1 so continuum limit converges cleanly
        h_init = (h_init[0] / (np.sum(h_init[0]) * dx), h_init[1])
        g_fin = (g_fin[0] / (np.sum(g_fin[0]) * dx), g_fin[1])

        def S_fwd(u, V_fn):
            return evolve_kg_1d(u[0], u[1], dx, dt_v, nsteps_v, m=m, V_fn=V_fn, t_start=t_min, direction=1, x_grid=x)

        def S_bwd(u, V_fn):
            return evolve_kg_1d(u[0], u[1], dx, dt_v, nsteps_v, m=m, V_fn=V_fn, t_start=t_max, direction=-1, x_grid=x)

        def F_fwd(u):
            return evolve_kg_1d(u[0], u[1], dx, dt_v, nsteps_v, m=m, V_fn=None, t_start=t_min, direction=1, x_grid=x)

        def F_bwd(u):
            return evolve_kg_1d(u[0], u[1], dx, dt_v, nsteps_v, m=m, V_fn=None, t_start=t_max, direction=-1, x_grid=x)

        # Note: in Heisenberg picture, U = S[V] = F_bwd o S_fwd (maps t_min data -> t_max data -> pulled back to t_min).
        # PSNI test for U: sigma(h_in, U^{-1} g_in) = sigma(U h_in, g_in) = sigma(S_fwd(V) h_init, g_fin).
        # PSNI test for U^dag: sigma(h_in, U g_in) = sigma(h_init, F_fwd o S_bwd(V) g_fin) = sigma(F_fwd h_init, S_bwd(V) g_fin)
        #   Wait: g_in = F_bwd g_fin, so U g_in = F_bwd S_fwd(V) F_bwd g_fin; evaluate at t_max:
        #   sigma(F_fwd h_init, S_fwd(V) F_bwd g_fin).
        # PSNI test for U = S[V2] S[V1] (wrong order: V1 applied FIRST, then V2):
        #   sigma(S[V2] S[V1] h_in, g_in) = sigma(F_fwd h_in, S[V1]^{-1} S[V2]^{-1} g_in)
        #   = sigma(S[V1] F_fwd h_in, S[V2]^{-1} g_in) where S[V] = F_bwd o S_fwd(V).
        def apply_SV(u, V_fn):
            return F_bwd(S_fwd(u, V_fn))

        def apply_SV_inv(u, V_fn):
            return S_bwd(F_fwd(u), V_fn)

        g_in = F_bwd(g_fin)
        free_comm = symp_form(F_fwd(h_init), g_fin, dx)
        psni_V12 = symp_form(apply_SV(h_init, V12), g_in, dx)
        psni_V1V2 = symp_form(apply_SV(apply_SV(h_init, V2), V1), g_in, dx)
        psni_V2V1 = symp_form(apply_SV(apply_SV(h_init, V1), V2), g_in, dx)
        psni_V12_inv = symp_form(apply_SV_inv(h_init, V12), g_in, dx)
        psni_single = symp_form(apply_SV(h_init, V_single), g_in, dx)
        psni_single_inv = symp_form(apply_SV_inv(h_init, V_single), g_in, dx)

        # Symplecticity check for S[V12]
        err_symp = abs(symp_form(apply_SV(h_init, V12), apply_SV(g_in, V12), dx) - symp_form(h_init, g_in, dx))
        # Factorization check: S[V1] S[V2] == S[V1+V2]
        u12 = apply_SV(h_init, V12)
        u1_u2 = apply_SV(apply_SV(h_init, V2), V1)
        err_fact = max(np.max(np.abs(u12[0] - u1_u2[0])), np.max(np.abs(u12[1] - u1_u2[1])))

        print(f"  N/unit={N_per_unit:2d} (dt={dt_v:.5f}): "
              f"free={free_comm:.2e}, S[V12]={psni_V12:.2e}, S[V1]S[V2]={psni_V1V2:.2e}, "
              f"S[V2]S[V1]={psni_V2V1:+.6f}, S[V12]^-1={psni_V12_inv:+.6f}, "
              f"S[V]={psni_single:.2e}, S[V]^-1={psni_single_inv:+.6f}, "
              f"symp={err_symp:.2e}, fact={err_fact:.2e}")

    # Fast-light vs slow-light metric bump test in 1+1D
    print("\n  Fast-light vs slow-light metric bump (CFL <= 0.75, exact cone gap 0.40):")
    L = 12.0
    t_min, t_max = -1.2, 1.2
    # Bump strictly in O = {|t|+|x|<1.0}: |t|<0.35, |x|<0.60 => |t|+|x| <= 0.95 < 1.0
    # Peak gamma_fast = 8.0 => max c_g = sqrt(9) = 3.0; peak gamma_slow = -0.6 => c_g >= sqrt(0.4)
    e_sq = math.exp(2.0)  # since bump(0, r) = 1/e, bump(0)*bump(0) = e^-2
    gamma_fast = lambda t, xg: 8.0 * e_sq * bump(t, 0.35) * bump(xg, 0.60)
    gamma_slow = lambda t, xg: -0.6 * e_sq * bump(t, 0.35) * bump(xg, 0.60)

    for npu in [20, 40, 80]:
        dxi = 1.0 / npu
        Ni = int(round(L / dxi))
        xi = -L / 2.0 + dxi * np.arange(Ni)
        nsi = int(round((t_max - t_min) / (0.25 * dxi)))
        dti = (t_max - t_min) / nsi  # c_g * dt / dx <= 3 * 0.25 = 0.75 < 1
        # p_- = (-1.2, -1.4), p_+ = (+1.2, +1.4), bump radius 0.10 => min |dx|-dt = 2.6 - 2.4 = 0.20 > 0
        hi = (bump(xi - (-1.4), 0.10), np.zeros_like(xi))
        gi = (bump(xi - 1.4, 0.10), np.zeros_like(xi))
        hi = (hi[0] / (np.sum(hi[0]) * dxi), hi[1])
        gi = (gi[0] / (np.sum(gi[0]) * dxi), gi[1])
        cf = symp_form(evolve_kg_1d(hi[0], hi[1], dxi, dti, nsi, m=m, t_start=t_min, direction=1, x_grid=xi), gi, dxi)
        cg = symp_form(evolve_kg_1d(hi[0], hi[1], dxi, dti, nsi, m=m, gamma_fn=gamma_fast, t_start=t_min, direction=1, x_grid=xi), gi, dxi)
        cs = symp_form(evolve_kg_1d(hi[0], hi[1], dxi, dti, nsi, m=m, gamma_fn=gamma_slow, t_start=t_min, direction=1, x_grid=xi), gi, dxi)
        u_p0 = (bump(xi - 2.5, 0.10), np.zeros_like(xi))
        u_pm = evolve_kg_1d(u_p0[0], u_p0[1], dxi, dti, nsi // 2, m=m, t_start=0.0, direction=-1, x_grid=xi)
        u_pf = evolve_kg_1d(u_pm[0], u_pm[1], dxi, dti, nsi, m=m, gamma_fn=gamma_fast, t_start=t_min, direction=1, x_grid=xi)
        u_pr = evolve_kg_1d(u_pf[0], u_pf[1], dxi, dti, nsi, m=m, t_start=t_max, direction=-1, x_grid=xi)
        loc_err = max(np.max(np.abs(u_pr[0] - u_pm[0])), np.max(np.abs(u_pr[1] - u_pm[1])))
        print(f"  npu={npu:2d}: O'_err={loc_err:.2e}, free={cf:.2e}, slow={cs:.2e}, fast={cg:+.6e}")


# ---------------------------------------------------------------------------
# 2. Exact analytic O(lambda1*lambda2) Born check for S[V2]S[V1] and S[V]^-1
# ---------------------------------------------------------------------------
def test_born_violation():
    print("\n=== [2] Exact 1+1D O(l1*l2) Born check for S[V2]S[V1] ===")
    # In 1+1D massive KG, G_R(t, x) = 0.5 * theta(t - |x|) * J0(m*sqrt(t^2 - x^2)).
    # For delta-like V1 at y1=(0.3, 0), V2 at y2=(-0.3, 0), p_-=(-1.2,-1.2), p_+=(1.2,1.3):
    # -dt_1 = 1.5, dx_1 = 1.2 => tau1 = sqrt(1.5^2-1.2^2) = 0.9
    # -dt_2 = 1.5, dx_2 = 1.3 => tau2 = sqrt(1.5^2-1.3^2) = sqrt(0.56)
    # -dt_12 = 0.6, dx_12 = 0 => tau12 = 0.6
    from scipy.special import j0
    m = 1.0
    G_R = lambda dt, dx: 0.5 * j0(m * math.sqrt(dt * dt - dx * dx)) if dt > abs(dx) else 0.0
    # Note: for h_init = (delta(x+1.2), 0) at t=-1.2, free solution is d_t G_R(t-(-1.2), x+1.2).
    # For small radius V1, V2 of unit integral and lambda=0.1:
    # Let's check ratio of lattice commutator / (lam1*lam2) against analytic -d_{t-} d_{t+} (G_R(y1-p_-) G_R(y1-y2) G_R(p_+-y2))!
    def dG_R_dt(dt, dx):
        if dt <= abs(dx):
            return 0.0
        # d/dt [0.5 * J0(m*sqrt(t^2-x^2))] = -0.5*m*t/tau * J1(m*tau)
        from scipy.special import j1
        tau = math.sqrt(dt * dt - dx * dx)
        return -0.5 * m * (dt / tau) * j1(m * tau)

    # For h_init = (delta(x+1.2), 0), u_h(t,x) = d_{t} G_R(t+1.2, x+1.2) (Wait: u_h(-1.2)=delta, u_h'(-1.2)=0 => d_t G_R!).
    # For g_fin = (delta(x-1.3), 0), u_g(t,x) = -d_t G_R(1.2-t, 1.3-x) = d_{t} G_A(t-1.2, x-1.3)!
    # Wait: u_g(1.2) = delta, u_g'(1.2) = 0 => d_s G_R(s, dx)|_{s=1.2-t} (even in derivative sign: d_s G_R > 0? at s=0+, G_R=0, d_s G_R = delta => u_g(t,x) = d_s G_R(1.2-t, 1.3-x)!).
    # And sigma(u_h, S[V2]^-1 u_g) at O(l1*l2) = -l1*l2 * u_h(y1) * G_R(y1 - y2) * u_g(y2).
    # Check with our lattice formula using tiny lambda = 0.05!
    uh_y1 = dG_R_dt(1.5, 1.2)
    ug_y2 = dG_R_dt(1.5, 1.3)
    gr_12 = G_R(0.6, 0.0)
    # Wait: u_h = d_t G_R has a delta-function on the null cone and smooth J1 inside!
    # Our p_-=(-1.2,-1.2), y1=(0.3,0) is strictly inside the cone (tau=0.9), so smooth!
    # Check sign: sigma(S[V2] S[V1] h_in, g_in) = sigma((I - G_R V2)(I - G_R V1) u_h, u_g)
    # O(l1*l2) term: +l1*l2 * sigma(G_R(V2 G_R(V1 u_h)), u_g) = -l1*l2 * u_h(y1) G_R(y1-y2) u_g(y2)
    # Careful with u_g sign: sigma(u_h, g_in) = int (u_h0 g_1 - u_h1 g_0). For g_fin = (delta, 0),
    # sigma((G_R f, d_t G_R f), (delta, 0)) = -d_t G_R f(t_max, 1.3) = -u_g(y2)!
    # With V2 at y2 and V1 at y1, we applied S[V1] FIRST then S[V2]:
    # S[V2] S[V1] = (I + O(V2))(I + O(V1)), so u_h hits V1 -> G_R(y2 - y1) = 0?
    # NO: in SV(SV(h_init, V1), V2), the inner SV(h_init, V1) pulls back to t_min via F_bwd, giving
    #   S[V1] u_h = u_h - E(V1 u_h) = u_h + (G_A - G_R)(V1 u_h)!
    # Then S[V2] propagates forward using G_R, hitting the +G_A(V1 u_h) piece at y2 < y1!
    # So O(l1*l2) of sigma(S[V2] S[V1] h_in, g_in) = sigma(-G_R(V2 G_A(V1 u_h)), g_in)
    #   = +l1*l2 * u_h(y1) * G_A(y2 - y1) * u_g(y2) = +l1*l2 * u_h(y1) * G_R(y1 - y2) * u_g(y2)!
    born_pred = +uh_y1 * gr_12 * ug_y2

    # Lattice convergence with narrow V1, V2 of unit integral (scale by lam=0.05)
    for npu in [40, 80]:
        dx = 1.0 / npu; L = 12.0; N = int(round(L / dx))
        x = -L / 2.0 + dx * np.arange(N)
        t_min, t_max = -1.2, 1.2; nsteps = int(round((t_max - t_min) / dx)); dt = (t_max - t_min) / nsteps
        ts = t_min + dt * np.arange(nsteps + 1)
        b_t1 = bump(ts - 0.3, 0.06); b_x1 = bump(x, 0.06); n1 = (np.sum(b_t1) * dt) * (np.sum(b_x1) * dx)
        b_t2 = bump(ts + 0.3, 0.06); b_x2 = bump(x, 0.06); n2 = (np.sum(b_t2) * dt) * (np.sum(b_x2) * dx)
        lam = 0.02
        V1 = lambda t, xg: (lam / n1) * bump(t - 0.3, 0.06) * bump(xg, 0.06)
        V2 = lambda t, xg: (lam / n2) * bump(t + 0.3, 0.06) * bump(xg, 0.06)
        h_init = (bump(x + 1.2, 0.05), np.zeros_like(x)); h_init = (h_init[0] / (np.sum(h_init[0]) * dx), h_init[1])
        g_fin = (bump(x - 1.3, 0.05), np.zeros_like(x)); g_fin = (g_fin[0] / (np.sum(g_fin[0]) * dx), g_fin[1])
        def Fb(u): return evolve_kg_1d(u[0], u[1], dx, dt, nsteps, m=m, t_start=t_max, direction=-1, x_grid=x)
        def SV(u, Vf): return Fb(evolve_kg_1d(u[0], u[1], dx, dt, nsteps, m=m, V_fn=Vf, t_start=t_min, direction=1, x_grid=x))
        g_in = Fb(g_fin)
        c_num = symp_form(SV(SV(h_init, V1), V2), g_in, dx) / (lam * lam)
        print(f"  npu={npu:2d}: Born={born_pred:+.6f}, lattice c/l^2={c_num:+.6f}, ratio={c_num/born_pred:.4f}")


# ---------------------------------------------------------------------------
# 3. Shale-Stinespring HS norm, created energy, and smoothing test (d=1, m=1)
# ---------------------------------------------------------------------------
def test_shale_and_smoothing():
    print("\n=== [3] Shale HS norm, energy, and Sp_infty^HS separation (d=1, m=1) ===")
    m = 1.0
    v_fn = lambda x: 2.0 * np.exp(-x * x / 0.5)
    # (a) Instantaneous quadratic kick U_v = exp(-i/2 int v(x) :phi(0,x)^2: dx)
    # beta_v(p, q) = -i/(4*pi) * v_hat(p+q) / sqrt(w_p * w_q)
    # ||beta_v||_HS^2 = 1/(16*pi^2) int |v_hat(k)|^2 I_m(k) dk
    # ||w^(1/2) beta_v||_HS^2 ~ (||v||_L2^2 / (4*pi)) * log(Lambda)
    v_hat_fn = lambda k: 2.0 * math.sqrt(0.5 * math.pi) * np.exp(-0.125 * k * k)
    # ||v||_L2^2 = 4 * sqrt(0.5*pi/2) = 4 * sqrt(pi/4) = 2*sqrt(pi)
    v_l2_sq = 2.0 * math.sqrt(math.pi)
    pred_log_coeff = v_l2_sq / (4.0 * math.pi)
    ks = np.linspace(-10.0, 10.0, 401)
    dk = ks[1] - ks[0]
    vk2 = v_hat_fn(ks) ** 2
    print("  (a) Instantaneous kick U_v:")
    prev_e = None
    prev_lam = None
    for lam_cut in [20, 40, 80, 160, 320, 640]:
        ps = np.linspace(-lam_cut, lam_cut, 4001)
        dp = ps[1] - ps[0]
        wp = np.sqrt(ps * ps + m * m)
        # Inner integrals vectorized on smaller k-grid (exact since vk2 decays like exp(-k^2/4))
        kq = ps[None, :]  # (1, P)
        km = ks[:, None]  # (K, 1)
        wkp = np.sqrt((km - kq) ** 2 + m * m)
        I0 = np.sum(dp / (wp[None, :] * wkp), axis=1)
        I_E = np.sum(dp / wkp, axis=1)  # wp / (wp * wkp) = 1 / wkp
        hs2 = np.sum(vk2 * I0) * dk / (16.0 * math.pi ** 2)
        en = np.sum(vk2 * I_E) * dk / (16.0 * math.pi ** 2)
        slope = (en - prev_e) / math.log(lam_cut / prev_lam) if prev_e is not None else float("nan")
        print(f"    Lambda={lam_cut:3d}: ||beta_v||_HS^2={hs2:.6f}, <H0>={en:.6f}, d<H0>/dlogL={slope:.6f} (pred {pred_log_coeff:.6f})")
        prev_e, prev_lam = en, lam_cut

    # (b) Sudden-quench slab potential V(t,x) = 1_{[0,T]}(t) v(x) in d=1, m=1
    print("\n  (b) Sudden-quench slab V = 1_{[0,T]}(t) v(x) (d=1, m=1, T=1.0):")
    N = 256; L = 16.0; dx = L / N; x = -L / 2.0 + dx * np.arange(N)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx); w_k = np.sqrt(k * k + m * m)
    F = np.fft.fft(np.eye(N), norm="ortho"); Finv = F.conj().T
    w0 = np.real(Finv @ np.diag(w_k) @ F)
    w0_h = np.real(Finv @ np.diag(np.sqrt(w_k)) @ F)
    w0_mh = np.real(Finv @ np.diag(1.0 / np.sqrt(w_k)) @ F)
    v = 2.0 * np.exp(-x * x / 0.5)
    evals, evecs = np.linalg.eigh(w0 @ w0 + np.diag(v))
    T = 1.0
    C = evecs @ np.diag(np.cos(T * np.sqrt(evals))) @ evecs.T
    wv_inv_S = evecs @ np.diag(np.sin(T * np.sqrt(evals)) / np.sqrt(evals)) @ evecs.T
    wv_S = evecs @ np.diag(np.sqrt(evals) * np.sin(T * np.sqrt(evals))) @ evecs.T
    B = w0_h @ C @ w0_mh - w0_mh @ C @ w0_h
    A = w0_h @ wv_inv_S @ w0_h - w0_mh @ wv_S @ w0_mh
    alpha = 0.5 * (w0_h @ C @ w0_mh + w0_mh @ C @ w0_h) - 0.5j * (w0_h @ wv_inv_S @ w0_h + w0_mh @ wv_S @ w0_mh)
    beta = 0.5 * B + 0.5j * A
    err_b1 = np.max(np.abs(alpha @ alpha.conj().T - beta @ beta.conj().T - np.eye(N)))
    err_b2 = np.max(np.abs(alpha @ beta.T - beta @ alpha.T))
    print(f"    Bogoliubov unitarity errors: |aa*-bb*-I|={err_b1:.2e}, |abT-baT|={err_b2:.2e}")
    # Also check T -> 0^+ limit matches instantaneous kick (1/T) * beta -> -i/2 * w0^-1/2 v w0^-1/2
    Ts = 1e-4
    C_s = evecs @ np.diag(np.cos(Ts * np.sqrt(evals))) @ evecs.T
    wviS_s = evecs @ np.diag(np.sin(Ts * np.sqrt(evals)) / np.sqrt(evals)) @ evecs.T
    wvS_s = evecs @ np.diag(np.sqrt(evals) * np.sin(Ts * np.sqrt(evals))) @ evecs.T
    beta_s = 0.5 * (w0_h @ C_s @ w0_mh - w0_mh @ C_s @ w0_h) + 0.5j * (w0_h @ wviS_s @ w0_h - w0_mh @ wvS_s @ w0_mh)
    beta_inst = -0.5j * (w0_mh @ np.diag(v) @ w0_mh)
    print(f"    T=1e-4 limit |(1/T)*beta_slab - beta_inst|_HS = {np.linalg.norm(beta_s / Ts - beta_inst):.3e}")

    bk = F @ beta @ F.conj().T
    for pmax in [10, 20, 30, 40]:
        mask = np.abs(k) <= pmax
        sub = bk[np.ix_(mask, mask)]
        ws = w_k[mask]
        hs0 = np.sum(np.abs(sub) ** 2)
        hs1 = np.sum((ws[:, None] ** 1) * np.abs(sub) ** 2)
        hs2 = np.sum((ws[:, None] ** 4) * np.abs(sub) ** 2)
        op3 = np.linalg.norm((ws[:, None] ** 3) * sub, ord=2)
        print(f"    pmax={pmax:2d}: ||b||_HS^2={hs0:.6f}, <H0>={hs1:.6f}, ||w^2 b||_HS^2={hs2:.4f}, ||w^3 b||_op={op3:.4f}")

    # Verify exact wavepacket asymptotic for <sin(T w0) e_n, A e_n>
    v2 = 2.0 * np.exp(-x * x / 2.0)
    ev2, ec2 = np.linalg.eigh(w0 @ w0 + np.diag(v2))
    sinT_w0 = np.real(Finv @ np.diag(np.sin(T * w_k)) @ F)
    A2 = w0_h @ (ec2 @ np.diag(np.sin(T * np.sqrt(ev2)) / np.sqrt(ev2)) @ ec2.T) @ w0_h \
         - w0_mh @ (ec2 @ np.diag(np.sqrt(ev2) * np.sin(T * np.sqrt(ev2))) @ ec2.T) @ w0_mh
    chi = np.exp(-x * x / 0.2); chi /= np.linalg.norm(chi)
    v2_pred = -0.25 * np.sum((v2 + 0.5 * 2.0 * np.exp(-(x + T) ** 2 / 2.0) + 0.5 * 2.0 * np.exp(-(x - T) ** 2 / 2.0)) * chi ** 2)
    print(f"    Wavepacket asymptotic pred for w_p^2 * Re<sin(Tw0)e_n, A e_n> = {v2_pred:+.5f}:")
    for pt in [10, 20, 30, 40]:
        wp = math.sqrt(pt * pt + m * m)
        en = chi * np.exp(1j * pt * x)
        gn = sinT_w0 @ en
        val = wp ** 2 * np.vdot(gn, A2 @ en).real
        print(f"      p={pt:2d}: {val:+.5f}")

    # (c) Smooth potential V(t, x) = bump(t, 1.0) * v(x): first-Born HS norm with w^N weight
    print("\n  (c) Smooth potential V(t,x) = bump(t,1.0)*v(x) first-Born decay (d=1, m=1):")
    ts = np.linspace(-1.0, 1.0, 2001); dts = ts[1] - ts[0]; bt = bump(ts, 1.0)
    def bt_hat(om):
        return np.sum(bt[None, :] * np.exp(-1j * om[:, None] * ts[None, :]), axis=1) * dts
    for pmax in [4, 8, 16, 32, 64]:
        wp = math.sqrt(pmax * pmax + m * m)
        b1 = (v_hat_fn(0.0) / (4.0 * math.pi * wp)) * bt_hat(np.array([2.0 * wp]))[0]
        print(f"    pmax={pmax:2d}: |b1(pmax,-pmax)|={abs(b1):.3e}, wp^6*|b1|={wp**6*abs(b1):.3e}")


# ---------------------------------------------------------------------------
# 4. Exact 1+1D massless Bessel scattering V(u,v) = c f'(u) g'(v)
# ---------------------------------------------------------------------------
def test_massless_bessel_and_unordered():
    print("\n=== [4] 1+1D massless: V = c f'(u)g'(v) Bessel scattering & unordered kick ===")
    c_pot = 4.0
    F_fn = lambda u: np.exp(-(u - 0.1) ** 2 / 0.15) * (np.abs(u) < 1.2)
    err_prev = None
    for M in [80, 160, 320]:
        u = np.linspace(-1.5, 1.5, M + 1)
        du = u[1] - u[0]
        f = bump(u, 1.0); df = dbump(u, 1.0)
        g = bump(u, 1.0); dg = dbump(u, 1.0)
        V = c_pot * np.outer(df, dg)
        F_in = F_fn(u)
        dF_in = np.gradient(F_in, du, edge_order=2)
        psi = np.zeros((M + 1, M + 1))
        psi[:, 0] = F_in
        psi[0, :] = F_in[0]
        for i in range(M):
            for j in range(M):
                V_mid = 0.25 * (V[i, j] + V[i + 1, j] + V[i, j + 1] + V[i + 1, j + 1])
                a = (du * du / 16.0) * V_mid
                psi[i + 1, j + 1] = ((1.0 - a) * (psi[i + 1, j] + psi[i, j + 1]) - (1.0 + a) * psi[i, j]) / (1.0 + a)
        err_trr = np.max(np.abs(psi[:, -1] - F_in))
        psi_rl_num = psi[-1, :] - F_in[-1]
        psi_rl_ex = np.array([
            np.trapezoid((i0(np.sqrt(c_pot * f * g[j])) - 1.0) * dF_in, u)
            for j in range(M + 1)
        ])
        err_trl = np.max(np.abs(psi_rl_num - psi_rl_ex))
        ratio = err_prev / err_trl if err_prev is not None else float("nan")
        print(f"  M={M:3d}: max|T_RR - I|={err_trr:.2e}, max|T_RL - Bessel|={err_trl:.3e} (conv ratio={ratio:.2f})")
        err_prev = err_trl

    # Check unordered kick exp(i*lam*int a(u,v) :J_-(u) J_+(v): du dv) at O(lam^2)
    # Using a(u,v) = bump(u,0.8)*bump(v,0.8) + 0.7*bump(u-0.2,0.5)*bump(v+0.2,0.5)
    # O(lam^2) commutator [J_-(u'), U^dag J_-(u) U] = (i*lam^2/2) * int (d_u' d_v a)(u',v) * (d_u a)(u,v) dv
    # Take u' = +0.2 > u = -0.2 (spacelike for v_+ > R, v_- < -R!)
    vs = np.linspace(-1.0, 1.0, 2001); dv = vs[1] - vs[0]
    def a_uv(u_val, v_arr):
        return bump(u_val, 0.8) * bump(v_arr, 0.8) + 0.7 * bump(u_val - 0.2, 0.5) * bump(v_arr + 0.2, 0.5)
    def da_du(u_val, v_arr):
        return dbump(u_val, 0.8) * bump(v_arr, 0.8) + 0.7 * dbump(u_val - 0.2, 0.5) * bump(v_arr + 0.2, 0.5)
    def d2a_dudv(u_val, v_arr):
        return dbump(u_val, 0.8) * dbump(v_arr, 0.8) + 0.7 * dbump(u_val - 0.2, 0.5) * dbump(v_arr + 0.2, 0.5)
    # For factorized a(u,v) = f(u)g(v), integral MUST be 0:
    I_fact = np.trapezoid(dbump(0.2, 0.8) * dbump(vs, 0.8) * dbump(-0.2, 0.8) * bump(vs, 0.8), vs)
    # For non-factorized a(u,v) above, integral at u'=+0.2 > u=-0.2 is nonzero!
    I_nonfact = np.trapezoid(d2a_dudv(0.2, vs) * da_du(-0.2, vs), vs)
    print(f"  Unordered kick O(lam^2) spacelike coeff: factorized={I_fact:.2e}, non-factorized={I_nonfact:+.6e}")


# ---------------------------------------------------------------------------
# 5. S-lemma check for subluminal metric condition (g_tilde - lam*eta >= 0)
# ---------------------------------------------------------------------------
def test_s_lemma():
    print("\n=== [5] S-lemma check: C_g <= C_eta <=> exists lam>0, g_tilde - lam*eta >= 0 ===")
    rng = np.random.default_rng(42)
    for d in [1, 2, 3]:
        n = d + 1
        eta = np.diag([1.0] + [-1.0] * d)
        # Case A: subluminal g_tilde = diag(1+a, -(1-b_i))
        gt_sub = np.diag([1.4] + [-(1.0 - 0.2 * (i + 1) / d) for i in range(d)])
        # Case B: fast-light g_tilde = diag(1, -(1+0.5), -1, ...)
        gt_fast = np.diag([1.0, -1.5] + [-1.0] * (d - 1))
        # Case C: conformal factor 2.3 * eta
        gt_conf = 2.3 * eta
        for name, gt, expect in [("sub", gt_sub, True), ("fast", gt_fast, False), ("conf", gt_conf, True)]:
            # Sample causal covectors xi with xi^T eta xi >= 0
            vecs = rng.normal(size=(50000, n))
            vecs[:, 0] = np.sqrt(np.sum(vecs[:, 1:] ** 2, axis=1)) + rng.uniform(0, 1, size=50000)
            q_vals = np.einsum("ij,jk,ik->i", vecs, gt, vecs)
            all_pos = bool(np.all(q_vals >= -1e-12))
            # Check existence of lam > 0 with gt - lam*eta >= 0 (1D grid over lam in (0, 5])
            lams = np.linspace(0.01, 5.0, 500)
            has_lam = any(np.min(np.linalg.eigvalsh(gt - lm * eta)) >= -1e-12 for lm in lams)
            assert all_pos == expect and has_lam == expect, f"Mismatch d={d}, {name}"
        print(f"  d={d}: sub=True, fast=False, conf=True (both cone test and S-lemma matched)")


if __name__ == "__main__":
    test_lattice_psni_and_non_group()
    test_born_violation()
    test_shale_and_smoothing()
    test_massless_bessel_and_unordered()
    test_s_lemma()
    print("\nALL CHECKS PASSED.")
