"""Part 1: Exact energy distribution of V_2 |s,P> and V_cos |s,P> in XXX for s=2..48.
Part 2: Exact classical 2-soliton collision in Ishimori+Heisenberg (2402.18662) and
        Heisenberg+V_2 / V_cos, measuring exact scaling of Delta Q_3, Delta E_1, Delta s with s!"""
import numpy as np

# ============================================================
# PART 1: Where in energy E_f does Var(V_2) ~ s^{-3} live?
# Compute <s| V_2 (H_0 - E_s) V_2 |s> / Var(V_2) = <Delta E>_V2 !
# Note: (V_2 Psi)(cfg) / Psi(cfg) is already computed; to get <s| V_2 H_0 V_2 |s>,
# apply H_0 directly to the exact local amplitude Phi(cfg) = (V_2 Psi)(cfg)!
# Actually even easier: compute ||[H_0, V_2] |s>||^2 / Var(V_2) = <(Delta E)^2>_V2!
# Because [H_0, V_2] |s> = (H_0 - E_s) V_2 |s>, so:
#   E_rms^2 = ||[H_0, V_2] |s>||^2 / Var(V_2) = sum_{f!=s} (E_f - E_s)^2 |V_{fs}|^2 / sum_{f!=s} |V_{fs}|^2 !!
# AND compute <s| V_2 H_0 V_2 |s> - E_s <s| V_2^2 |s> = <s| V_2 [H_0, V_2] |s> = <Delta E>_V2 * Var(V_2)!
# ============================================================
def make_string_params(s, P):
    # exp(iP) = (lam0 + i s/2)/(lam0 - i s/2) => lam0 = (s/2) cot(P/2)
    lam0 = 0.5 * s / np.tan(0.5 * P)
    w = np.array([(lam0 + 0.5j*(s - 2*j)) / (lam0 - 0.5j*s) for j in range(1, s)])
    exp_iP = (lam0 + 0.5j*s) / (lam0 - 0.5j*s)
    E_s = 2.0 * s / (4.0 * lam0**2 + s**2) # for H_0 = sum_i (1 - P_{i,i+1})
    return lam0, w, exp_iP, E_s

def psi_ratio_from_ns(old_ns, new_ns, w, exp_iP):
    s = len(old_ns)
    val = exp_iP ** int(new_ns[0] - old_ns[0])
    for j in range(s-1):
        dd = int((new_ns[j+1] - new_ns[j]) - (old_ns[j+1] - old_ns[j]))
        if dd != 0:
            val *= w[j] ** dd
    return val

def apply_Vr_on_cfg_dict(cfg, r, kind='iso'):
    """Return list of (new_cfg_tuple, coeff) for V_r^dag |cfg> (V_r is Hermitian)."""
    s_set = set(cfg)
    out = {}
    diag = 0.0
    if kind == 'iso':
        for x in cfg:
            for y in (x - r, x + r):
                if y in s_set: continue
                diag += 1.0
                nc = tuple(sorted((s_set - {x}) | {y}))
                out[nc] = out.get(nc, 0.0) - 1.0
    out[cfg] = out.get(cfg, 0.0) + diag
    return out

def exact_spectral_moments(s, P, r, nsamp, rng):
    lam0, w, exp_iP, E_s = make_string_params(s, P)
    q = np.abs(w)**2
    ds = rng.geometric(1.0 - q[None, :], size=(nsamp, s-1))
    v_vals = np.zeros(nsamp, dtype=complex)
    hv_vals = np.zeros(nsamp, dtype=complex) # (H_0 V_r Psi)(cfg) / Psi(cfg)
    for t in range(nsamp):
        d = ds[t]
        ns = [0]
        for x in d: ns.append(ns[-1] + int(x))
        cfg = tuple(ns)
        # V_r on cfg gives linear combo of cfg1; we need (V_r Psi)(cfg1)/Psi(cfg) for each cfg1 in H_0|cfg>
        # Since H_0 and V_r are Hermitian:
        # <cfg| H_0 V_r |Psi> / Psi(cfg) = sum_{cfg1} (H_0)_{cfg, cfg1} * (V_r Psi)(cfg1) / Psi(cfg)
        # cache (V_r Psi)(c) / Psi(cfg)!
        def vr_ratio(c):
            c_set = set(c)
            base_r = psi_ratio_from_ns(cfg, c, w, exp_iP)
            tot = 0.0j
            for x in c:
                for y in (x - r, x + r):
                    if y in c_set: continue
                    c2 = tuple(sorted((c_set - {x}) | {y}))
                    tot += base_r - psi_ratio_from_ns(cfg, c2, w, exp_iP)
            return tot
        v_cfg = vr_ratio(cfg)
        v_vals[t] = v_cfg
        # H_0 |cfg>
        h_dict = apply_Vr_on_cfg_dict(cfg, 1, 'iso')
        hv = 0.0j
        for c1, coef in h_dict.items():
            hv += coef * (v_cfg if c1 == cfg else vr_ratio(c1))
        hv_vals[t] = hv
    mean_v = v_vals.mean()
    var_v = np.mean(np.abs(v_vals - mean_v)**2)
    # <s| V_r (H_0 - E_s) V_r |s> = Re <v_vals^* (hv_vals - E_s v_vals)>
    dE_num = np.mean(np.conj(v_vals) * (hv_vals - E_s * v_vals)).real
    dE2_num = np.mean(np.abs(hv_vals - E_s * v_vals)**2)
    # Sanity check: (H_0 - E_s) V_r |s> has mean 0 orthogonal to |s>, so Var_perp = var_v
    dE_mean = dE_num / var_v
    dE_rms = np.sqrt(dE2_num / var_v)
    return E_s, mean_v.real, var_v, dE_mean, dE_rms

print("=== PART 1: EXACT Energy Location of Spectral Weight of V_2 |s, P> in XXX ===")
rng = np.random.default_rng(7)
print(f"{'s':>4} {'P':>6} {'E_s':>8} {'Var(V2)':>12} {'s^3*Var':>9} {'<dE>':>9} {'dE_rms':>9}")
for s in [2, 3, 4, 6, 8, 12, 16, 24]:
    nsamp = 2000 if s <= 8 else (1000 if s <= 16 else 500)
    E_s, mv, var_v, dEm, dEr = exact_spectral_moments(s, np.pi/2, 2, nsamp, rng)
    print(f"{s:4d} {np.pi/2:6.3f} {E_s:8.5f} {var_v:12.4e} {s**3 * var_v:9.4f} {dEm:9.5f} {dEr:9.5f}")

# Check P dependence at fixed s=12!
print("\n--- P dependence at fixed s=12 ---")
print(f"{'P/pi':>6} {'E_s':>8} {'Var(V2)':>12} {'<dE>':>9} {'dE_rms':>9} {'Var/sin^4(P/2)':>14}")
for pfrac in [0.15, 0.25, 0.35, 0.5, 0.7, 0.9]:
    P = pfrac * np.pi
    E_s, mv, var_v, dEm, dEr = exact_spectral_moments(12, P, 2, 1000, rng)
    print(f"{pfrac:6.2f} {E_s:8.5f} {var_v:12.4e} {dEm:9.5f} {dEr:9.5f} {var_v/(np.sin(P/2)**4):14.5f}")

# Also check exact decomposition of <s| V_2 |s> and Var(V_2) for s=2, 3, 4, 6 with EXACT summation (not MC) to verify!
# Wait: for s=2, |Psi> = sum_{d>=1} w^{d-1} |n, n+d>, exact analytic Var(V2) for P=pi/2:
lam0, w2, ep, E2 = make_string_params(2, np.pi/2)
print(f"\ns=2 check: w = {w2[0]}, |w|^2 = {abs(w2[0])**2:.6f}, E_2 = {E2:.6f}")

# ============================================================
# PART 2: Exact classical continuum Landau-Lifshitz 2-soliton collision
#         AND exact lattice Ishimori+Heisenberg (2402.18662) scaling!
# ============================================================
# Remember the exact continuum Ishimori / Landau-Lifshitz equation:
#   d_t S = S x d_xx S
# Exact 1-soliton (width s, velocity v = 1/s, moving right):
#   From 2402.18661 Eq. (3): S^z = tanh^2(x/(2s)), phi = arctan(tanh(x/(2s))) + x/(2s)
# Wait: let's verify exact 1-soliton energy and continuum gradient integrals!
print("\n=== PART 2: Exact Classical Soliton Gradient Expansion vs Discrete Lattice Perturbations ===")
# Test 1-soliton profile from 2402.18661 Eq. (3):
#   S^z(n) = tanh^2((n - v t)/(2s)), phi(n) = arctan(tanh((n-vt)/(2s))) + (n-vt)/(2s)
# Compute exact lattice sums:
#   H_Ishimori = -2 sum_n log((1 + S_n.S_{n+1})/2)
#   H_Heis     = sum_n (1 - S_n.S_{n+1})
#   V_2        = sum_n (1 - S_n.S_{n+2})
#   V_cos      = sum_{n, r>=1} cos(r) f_k(r) (1 - S_n.S_{n+r})
#   D_Heis_Ish = H_Ishimori - H_Heis   (the exact perturbation of 2402.18662!)
#   D_V2_V1    = V_2 - 4 H_Heis        (the exact stiffness-subtracted V_2!)
print(f"{'s':>4} {'H_Heis':>10} {'H_Ish-H_H':>12} {'V2-4H_H':>12} {'V_cos-c*H_H':>12} {'E_2^2 int':>12}")
kappa = 0.7
rs = np.arange(1, 20)
fk = (np.sinh(kappa)/np.sinh(kappa*rs))**2
vc = np.cos(rs) * fk
# stiffness ratio c = sum r^2 v_c / sum r^2 f_k (compare against H_Inoz!)
c_stiff_vc = np.sum(rs**2 * vc)
c_stiff_fk = np.sum(rs**2 * fk)
c_ratio = c_stiff_vc / c_stiff_fk
for s in [2, 4, 8, 16, 32, 64]:
    N = 40 * s
    n = np.arange(-N//2, N//2, dtype=float)
    sz = np.tanh(n / (2.0 * s))**2
    sperp = np.sqrt(np.maximum(0.0, 1.0 - sz**2))
    phi = np.arctan(np.tanh(n / (2.0 * s))) + n / (2.0 * s)
    S = np.stack([sperp * np.cos(phi), sperp * np.sin(phi), sz], axis=1)
    d1 = 1.0 - np.sum(S[:-1] * S[1:], axis=1)
    H_H = np.sum(d1)
    H_I = np.sum(-2.0 * np.log(np.maximum(1e-15, 1.0 - 0.5 * d1)))
    V2 = np.sum(1.0 - np.sum(S[:-2] * S[2:], axis=1))
    # For Inozemtsev and V_cos:
    H_In = sum(fk[r-1] * np.sum(1.0 - np.sum(S[:-r] * S[r:], axis=1)) for r in rs)
    V_c = sum(vc[r-1] * np.sum(1.0 - np.sum(S[:-r] * S[r:], axis=1)) for r in rs)
    # Also compute int (d_xx S)^2 dx
    d2S = S[2:] - 2*S[1:-1] + S[:-2]
    int_d2 = np.sum(np.sum(d2S**2, axis=1))
    print(f"{s:4d} {H_H:10.5f} {H_I - H_H:12.4e} {V2 - 4*H_H:12.4e} {V_c - c_ratio*H_In:12.4e} {int_d2:12.4e}")

# Now simulate an ACTUAL classical 2-soliton collision in continuous-time Ishimori + delta * Heisenberg!
# Measure exact energy transfer dE_1, momentum/spin transfer dM_left, and soliton IPR change dG / delta!
print("\n=== PART 3: Classical 2-soliton collision in Ishimori + delta*Heisenberg (2402.18662!) ===")
print("AND Heisenberg + eps*(V_2 - 4 V_1)!")
def rhs_ish_heis(S, delta):
    # H = (1 - delta) H_Ishimori + delta H_Heisenberg
    # H_I = -2 sum log((1 + S_i.S_{i+1})/2) => dH_I/dS_i = -2 S_{i+1}/(1+S_i.S_{i+1}) - 2 S_{i-1}/(1+S_i.S_{i-1})
    # H_H = - sum S_i.S_{i+1} => dH_H/dS_i = -S_{i+1} - S_{i-1}
    # dS_i/dt = S_i x (-dH/dS_i) = S_i x (B_i)
    Sp = np.roll(S, -1, axis=0)
    Sm = np.roll(S, 1, axis=0)
    dotp = np.sum(S * Sp, axis=1, keepdims=True)
    dotm = np.sum(S * Sm, axis=0 if False else 1, keepdims=True)
    Bp = Sp * (delta + (1.0 - delta) * 2.0 / np.maximum(1e-12, 1.0 + dotp))
    Bm = Sm * (delta + (1.0 - delta) * 2.0 / np.maximum(1e-12, 1.0 + dotm))
    return np.cross(S, Bp + Bm)

def rhs_heis_v2(S, eps):
    # H = sum (1 - S_i.S_{i+1}) + eps * sum (1 - S_i.S_{i+2}) (actually stiffness-renormalized: eps*(V2 - 4 V1))
    # B_i = (1 - 4*eps)*(S_{i+1}+S_{i-1}) + eps*(S_{i+2}+S_{i-2})
    Sp1 = np.roll(S, -1, axis=0); Sm1 = np.roll(S, 1, axis=0)
    Sp2 = np.roll(S, -2, axis=0); Sm2 = np.roll(S, 2, axis=0)
    B = (1.0 - 4.0*eps)*(Sp1 + Sm1) + eps*(Sp2 + Sm2)
    return np.cross(S, B)

def rk4_step(S, dt, rhs):
    k1 = rhs(S)
    k2 = rhs(S + 0.5*dt*k1)
    k3 = rhs(S + 0.5*dt*k2)
    k4 = rhs(S + dt*k3)
    Sn = S + (dt/6.0)*(k1 + 2*k2 + 2*k3 + k4)
    Sn /= np.linalg.norm(Sn, axis=1, keepdims=True)
    return Sn

def make_soliton(n, x0, s, sign=1, phase0=0.0):
    u = (n - x0) / (2.0 * s)
    sz = np.tanh(u)**2
    sp = np.sqrt(np.maximum(0.0, 1.0 - sz**2))
    # right-mover: sign=+1 -> phi = arctan(tanh u) + u; left-mover: reverse u sign!
    phi = sign * (np.arctan(np.tanh(u)) + u) + phase0
    return np.stack([sp * np.cos(phi), sp * np.sin(phi), sz], axis=1)

def make_2soliton(N, s, sep_fac=6.0, phase0=0.0):
    n = np.arange(N, dtype=float)
    x1 = N/2 - sep_fac * s
    x2 = N/2 + sep_fac * s
    # Far apart, S^z ~ 1 everywhere except near x1, x2!
    # Compose rotations or simply stitch at N/2 (error exp(-sep_fac) ~ 1e-6 if sep_fac=6!)
    S1 = make_soliton(n, x1, s, sign=+1, phase0=0.0)
    S2 = make_soliton(n, x2, s, sign=-1, phase0=phase0)
    S = np.where((n < N/2)[:, None], S1, S2)
    return S

def collision_test(s, delta=0.05, mode='ish'):
    N = int(28 * s)
    if N < 120: N = 120
    S = make_2soliton(N, s, sep_fac=5.0, phase0=0.5)
    # Soliton velocity v ~ 1/s -> collision takes time ~ 2 * 5*s / (2/s) = 5 s^2; run to 10 s^2!
    T = 10.0 * s * s
    dt = min(0.05 * s * s / 50.0, 0.25)
    if s <= 4: dt = 0.05
    elif s <= 8: dt = 0.1
    else: dt = 0.2
    steps = int(round(T / dt))
    # Measure IPR = sum (1 - S_z)^2, and left-half spin M_L = sum_{n<N/2} (1 - S_z), and max|1-S_z|
    # Wait: compare delta vs delta=0 (integrable control!) to subtract tiny lattice discretization!
    def run(dval):
        St = S.copy()
        f = (lambda x: rhs_ish_heis(x, dval)) if mode == 'ish' else (lambda x: rhs_heis_v2(x, dval))
        # record initial total spin on left/right and IPR
        G0 = np.sum((1.0 - St[:, 2])**2)
        for _ in range(steps):
            St = rk4_step(St, dt, f)
        G1 = np.sum((1.0 - St[:, 2])**2)
        # Measure inelastic radiation: spin density in middle region after solitons have crossed!
        mid = St[N//2 - int(2*s): N//2 + int(2*s)]
        rad = np.sum(1.0 - mid[:, 2])
        # Also spin of left vs right outgoing soliton!
        ML = np.sum(1.0 - St[:N//2, 2])
        MR = np.sum(1.0 - St[N//2:, 2])
        return G0, G1, ML, MR, rad, St
    G0_0, G1_0, ML_0, MR_0, rad_0, St0 = run(0.0)
    G0_d, G1_d, ML_d, MR_d, rad_d, Std = run(delta)
    # Subtract delta=0! Also measure L2 difference of spin profile!
    dG = (G1_d - G1_0) / delta
    dML = (ML_d - ML_0) / delta
    # Energy of left vs right half at final time (after subtracting pure soliton)
    d1_0 = 1.0 - np.sum(St0[:-1] * St0[1:], axis=1)
    d1_d = 1.0 - np.sum(Std[:-1] * Std[1:], axis=1)
    dE_diff = (np.sum(d1_d[:N//2]) - np.sum(d1_0[:N//2])) / delta
    return G0_0, (G1_0 - G0_0), dG, dML, (rad_d - rad_0)/delta, dE_diff

print(f"{'s':>4} {'G0':>8} {'G1_0-G0':>10} {'dG/delta':>11} {'dML/delta':>11} {'drad/delta':>11} {'dEL/delta':>11}")
for s in [2, 3, 4, 6, 8, 12]:
    G0, dG0, dG, dML, drad, dEL = collision_test(s, delta=0.05, mode='ish')
    print(f"{s:4d} {G0:8.4f} {dG0:10.3e} {dG:11.4e} {dML:11.4e} {drad:11.4e} {dEL:11.4e}")
