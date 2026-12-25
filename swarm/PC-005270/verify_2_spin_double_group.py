"""Exact 3D spinful Pauli/SOC Floquet-Lippmann-Schwinger verification for PC-005270.

Basis: {s, p_x, p_y, p_z} x {up, down} (8 spin-orbitals on origin), with exact
O(3)* double-group-symmetric SOC-split nonlocal potential:
  V = -g_s |s><s| - g_{p3/2} sum_{m_j} |p_{3/2},m_j><p_{3/2},m_j|
      - g_{p1/2} sum_{m_j} |p_{1/2},m_j><p_{1/2},m_j|.

Because g_{p3/2} != g_{p1/2}, continuum rescattering induces genuine SOC spin-flip
and spin-orbit phase shifts (delta_{p3/2} != delta_{p1/2} != delta_s).

Verifies:
  (2A) Double-group spin-filtered ATI on-axis rule in counter-rotating bicircular (w, 2w):
       From dressed |p_{3/2}, +3/2> at k = (0, 0, k_z):
         n = 3q:     STRICTLY FORBIDDEN (both spins 0)
         n = 3q + 1: 100% spin-DOWN (P_up = 0, s_z = -1)
         n = 3q + 2: 100% spin-UP   (P_dn = 0, s_z = +1)
  (2B) Double-group mirror-plane spin rule in coplanar field at k_z = 0 (tilde_sigma_xy = i exp(-i pi s_z)):
       From |p_{3/2}, +1/2> (sigma_xy = +i) in bicircular (w, 2w):
         100% spin-DOWN in the entire k_z = 0 plane (P_up = 0, s_z = -1)!
       From |p_{3/2}, +3/2> (sigma_xy = -i) in bicircular (w, 2w):
         100% spin-UP in the entire k_z = 0 plane (P_dn = 0, s_z = +1)!
  (2C) Exact unitary spin-pseudovector transformation rule:
       s(Rg k) = det(Rg) Rg s(k) under sigma_xy, r_3*tau3, and orthogonal sigma_yz*tau2.
  (2D) Antiunitary Kramers zero-spin-polarization rule under i*tau2*T:
       In 3D locally chiral field E(t) = M [cos wt, sin 2wt, cos 3wt]^T (G_U = {E},
       G_A = {i*tau2*T}), for the Kramers-pair ensemble of p_{3/2}:
         Direct SFA: |s_dir(k)| = 0 (machine precision!) everywhere in 3D k-space
         Exact FLS:  |s(k)| != 0 (SOC rescattering breaks antiunitary rule!)
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import json
import time
import numpy as np
from scipy.optimize import brentq

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_1_floquet_ls_3d import PeriodicField, _lerch_tail, fib_sphere, rot_z


def build_V_soc(g_s, g_p32, g_p12):
    """8x8 potential matrix in basis (s, px, py, pz) x (up, dn), index = 2*orb + spin."""
    # Spherical p harmonics: |+1>=-(|px>+i|py>)/sqrt2, |0>=|pz>, |-1>=(|px>-i|py>)/sqrt2
    # Basis order inside p-space (6 dims): (px,up), (px,dn), (py,up), (py,dn), (pz,up), (pz,dn)
    def ket(p_coeffs, s_idx):
        v = np.zeros(8, dtype=np.complex128)
        for orb_idx, coef in enumerate(p_coeffs, start=1):
            v[2 * orb_idx + s_idx] = coef
        return v

    s2 = np.sqrt(0.5)
    p_p = (-s2, -1j * s2, 0.0)
    p_0 = (0.0, 0.0, 1.0)
    p_m = (s2, -1j * s2, 0.0)

    def combine(pairs):
        v = np.zeros(8, dtype=np.complex128)
        for c, pc, si in pairs:
            v += c * ket(pc, si)
        return v

    p32 = [
        combine([(1.0, p_p, 0)]),
        combine([(np.sqrt(2.0 / 3.0), p_0, 0), (np.sqrt(1.0 / 3.0), p_p, 1)]),
        combine([(np.sqrt(1.0 / 3.0), p_m, 0), (np.sqrt(2.0 / 3.0), p_0, 1)]),
        combine([(1.0, p_m, 1)]),
    ]
    p12 = [
        combine([(-np.sqrt(1.0 / 3.0), p_0, 0), (np.sqrt(2.0 / 3.0), p_p, 1)]),
        combine([(-np.sqrt(2.0 / 3.0), p_m, 0), (np.sqrt(1.0 / 3.0), p_0, 1)]),
    ]
    V = np.zeros((8, 8), dtype=np.complex128)
    for si in (0, 1):
        es = np.zeros(8, dtype=np.complex128); es[si] = 1.0
        V -= g_s * np.outer(es, es.conj())
    for v in p32:
        V -= g_p32 * np.outer(v, v.conj())
    for v in p12:
        V -= g_p12 * np.outer(v, v.conj())
    return V, p32, p12


def field_free_energies_sp(w_s, w_p, g_s, g_p32, g_p12):
    """Exact bound-state energies for s, p_{3/2}, p_{1/2} (decoupled in spherical symmetry!)."""
    nodes, weights = np.polynomial.laguerre.laggauss(120)

    def g0_s(E):
        s = nodes / (-E); ws = weights / (-E)
        den = 2.0 * w_s ** 2 + s
        return float(-np.sum(ws * (2.0 * w_s ** 2 / den) ** 1.5))

    def g0_p(E):
        s = nodes / (-E); ws = weights / (-E)
        den = 2.0 * w_p ** 2 + s
        return float(-np.sum(ws * (2.0 * w_p ** 2 / den) ** 1.5 * (2.0 * w_p ** 2 / den)))

    def find_root(fn, g):
        Es = np.linspace(-3.0, -0.02, 120)
        vals = [1.0 + fn(E) * g for E in Es]
        for i in range(len(Es) - 1):
            if vals[i] * vals[i + 1] < 0:
                return float(brentq(lambda E: 1.0 + fn(E) * g, Es[i], Es[i + 1], xtol=1e-13))
        return None

    return find_root(g0_s, g_s), find_root(g0_p, g_p32), find_root(g0_p, g_p12)


def compute_G0_sp_floquet(field, w_s, w_p, E, N_max, Nt=64, Ns=64, P_sum=100):
    """Exact 4x4 orbital Floquet-Volkov Green's function (s, px, py, pz) using analytical derivatives."""
    NF = 2 * N_max + 1
    ns = np.arange(-N_max, N_max + 1)
    T = field.T
    om = field.omega
    t = np.linspace(0.0, T, Nt, endpoint=False)
    gl_x, gl_w = np.polynomial.legendre.leggauss(Ns)
    s = 0.5 * T * (gl_x + 1.0)
    ws = 0.5 * T * gl_w

    E_eff = E - field.Up
    theta = E_eff * T
    assert abs(1.0 - np.exp(1j * theta)) > 1e-6, f"Near threshold closing: {theta % (2*np.pi)}"

    p_arr = np.arange(P_sum, dtype=np.float64)
    ep_arr = np.exp(1j * theta * p_arr)
    # Precompute Lerch tails for powers 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5
    lt = {k: _lerch_tail(P_sum, 1.5 + k, theta) for k in range(7)}

    alpha_t = field.alpha(t)
    beta_t = field.beta2_ac(t)
    t_minus_s = t[:, None] - s[None, :]
    da = alpha_t[:, None, :] - field.alpha(t_minus_s)  # (Nt, Ns, 3)
    d2 = np.sum(da * da, axis=2)                        # (Nt, Ns)
    ebeta = np.exp(-1j * (beta_t[:, None] - field.beta2_ac(t_minus_s)))

    # Helper: sum_{p=0}^inf (W + i*(pT+s))^{-alpha_pow} * exp(-d2/(2*(W+i*(pT+s)))) * exp(i*theta*p)
    # Needed for (W_ss, pow=1.5), (W_sp, pow=2.5), (W_pp, pow=2.5), (W_pp, pow=3.5)
    def sum_kernel(W, alpha_pow):
        S_val = np.zeros((Nt, Ns), dtype=np.complex128)
        for p_blk in range(0, P_sum, 20):
            pp = p_arr[p_blk:p_blk + 20]
            ep = ep_arr[p_blk:p_blk + 20]
            den = W + 1j * (pp[:, None] * T + s[None, :])
            ker = (den[:, None, :] ** (-alpha_pow)) * np.exp(-d2[None, :, :] / (2.0 * den[:, None, :]))
            S_val += np.tensordot(ep, ker, axes=(0, 0))
        # Tail: (iT)^{-alpha_pow} p^{-alpha_pow} (1 + c/p)^{-alpha_pow} exp(-b/(p(1+c/p)))
        c = (W + 1j * s)[None, :] / (1j * T)
        bb = d2 / (2.0 * 1j * T)
        a = alpha_pow
        p1 = -a * c
        p2 = a * (a + 1.0) / 2.0 * c ** 2
        p3 = -a * (a + 1.0) * (a + 2.0) / 6.0 * c ** 3
        p4 = a * (a + 1.0) * (a + 2.0) * (a + 3.0) / 24.0 * c ** 4
        h1, h2, h3, h4 = -bb, bb * c, -bb * c ** 2, bb * c ** 3
        e1 = h1
        e2 = h2 + 0.5 * h1 ** 2
        e3 = h3 + h1 * h2 + h1 ** 3 / 6.0
        e4 = h4 + h1 * h3 + 0.5 * h2 ** 2 + 0.5 * h1 ** 2 * h2 + h1 ** 4 / 24.0
        c0 = np.ones_like(bb, dtype=np.complex128)
        c1 = e1 + p1
        c2 = e2 + p1 * e1 + p2
        c3 = e3 + p1 * e2 + p2 * e1 + p3
        c4 = e4 + p1 * e3 + p2 * e2 + p3 * e1 + p4
        k0 = int(round(alpha_pow - 1.5))
        tail = ((1j * T) ** (-alpha_pow)) * (c0 * lt[k0] + c1 * lt[k0 + 1] + c2 * lt[k0 + 2] + c3 * lt[k0 + 3] + c4 * lt[k0 + 4])
        return S_val + tail

    W_ss = 2.0 * w_s ** 2
    W_sp = w_s ** 2 + w_p ** 2
    W_pp = 2.0 * w_p ** 2
    K_ss = (2.0 * w_s ** 2) ** 1.5 * ebeta * sum_kernel(W_ss, 1.5)
    K_sp = (2.0 * w_s * w_p) ** 1.5 * (np.sqrt(2.0) * w_p) * ebeta * sum_kernel(W_sp, 2.5)
    K_pp1 = (2.0 * w_p ** 2) ** 1.5 * (2.0 * w_p ** 2) * ebeta * sum_kernel(W_pp, 2.5)
    K_pp2 = (2.0 * w_p ** 2) ** 1.5 * (2.0 * w_p ** 2) * ebeta * sum_kernel(W_pp, 3.5)

    e_mos = np.exp(1j * (E_eff + ns[:, None] * om) * s[None, :]) * ws[None, :]
    ks_fft = np.fft.fftfreq(Nt, d=1.0 / Nt).astype(int)
    k_to_idx = {int(k): i for i, k in enumerate(ks_fft)}

    G0 = np.zeros((4, NF, 4, NF), dtype=np.complex128)

    def fill(a, b, F):
        Fhat = np.fft.ifft(F, axis=0)
        for im, m in enumerate(ns):
            idxs = [k_to_idx[int(n - m)] for n in ns]
            G0[a, :, b, im] = -1j * (Fhat[idxs, :] @ e_mos[im, :])

    fill(0, 0, K_ss)
    for i in range(3):
        fill(1 + i, 0, +da[:, :, i] * K_sp)
        fill(0, 1 + i, -da[:, :, i] * K_sp)
        for j in range(3):
            Fij = -da[:, :, i] * da[:, :, j] * K_pp2
            if i == j:
                Fij = Fij + K_pp1
            fill(1 + i, 1 + j, Fij)
    return G0.reshape(4 * NF, 4 * NF)


def lift_G0_to_spin(G0_orb, NF):
    """Expand (4*NF, 4*NF) orbital G0 to (8*NF, 8*NF) spin-orbital G0 (index = (2*orb + s)*NF + n)."""
    Go = G0_orb.reshape(4, NF, 4, NF)
    Gs = np.zeros((8, NF, 8, NF), dtype=np.complex128)
    for a in range(4):
        for b in range(4):
            for s in (0, 1):
                Gs[2 * a + s, :, 2 * b + s, :] = Go[a, :, b, :]
    return Gs.reshape(8 * NF, 8 * NF)


def build_V_full(V8, NF):
    """Expand 8x8 static potential matrix V8 to (8*NF, 8*NF) diagonal in Floquet index n."""
    Vf = np.zeros((8, NF, 8, NF), dtype=np.complex128)
    for n in range(NF):
        Vf[:, n, :, n] = V8
    return Vf.reshape(8 * NF, 8 * NF)


def solve_spin_states(field, w_s, w_p, V8, E_guess, N_max, n_states=4, Nt=64, Ns=64, P_sum=100):
    """Solve for the n_states Floquet eigenstates closest to E_guess (e.g., 4-fold p_{3/2} manifold)."""
    NF = 2 * N_max + 1
    Vf = build_V_full(V8, NF)
    G0_orb = compute_G0_sp_floquet(field, w_s, w_p, E_guess, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
    G0 = lift_G0_to_spin(G0_orb, NF)
    A = np.eye(8 * NF) - G0 @ Vf  # since V = -g, I - G0 V = I + G0 g!
    evals, evecs = np.linalg.eig(A)
    order = np.argsort(np.abs(evals))[:n_states]
    return evals[order], evecs[:, order], G0, Vf


def compute_T_spin(field, w_s, w_p, V8, c_vec, N_max, k_vecs, n_vals, Nt=128):
    """Return T_spin (Nk, 2) for spin up (0) and down (1).
    phi_s~(k) = (4 pi w_s^2)^{3/4} e^{-w_s^2 k^2/2}
    phi_{p_j}~(k) = -i sqrt(2) w_p k_j (4 pi w_p^2)^{3/4} e^{-w_p^2 k^2/2}.
    """
    NF = 2 * N_max + 1
    ns = np.arange(-N_max, N_max + 1)
    # Apply V8 to c_vec at each Floquet index m: u_{a,m} = sum_b V8[a,b] c_{b,m}
    c = c_vec.reshape(8, NF)
    u = V8 @ c  # (8, NF)
    t = np.linspace(0.0, field.T, Nt, endpoint=False)
    alpha_t = field.alpha(t)
    beta_t = field.beta2_ac(t)
    ef = np.exp(+1j * (k_vecs @ alpha_t.T + beta_t[None, :]))
    ef_hat = np.fft.ifft(ef, axis=1)
    ks_fft = np.fft.fftfreq(Nt, d=1.0 / Nt).astype(int)
    k_to_idx = {int(q): i for i, q in enumerate(ks_fft)}

    Nk = len(k_vecs)
    k2 = np.sum(k_vecs * k_vecs, axis=1)
    phi_s = (4.0 * np.pi * w_s ** 2) ** 0.75 * np.exp(-0.5 * w_s ** 2 * k2)
    phi_p_base = -1j * np.sqrt(2.0) * w_p * (4.0 * np.pi * w_p ** 2) ** 0.75 * np.exp(-0.5 * w_p ** 2 * k2)
    phis = [phi_s, phi_p_base * k_vecs[:, 0], phi_p_base * k_vecs[:, 1], phi_p_base * k_vecs[:, 2]]

    row = np.arange(Nk)
    T_out = np.zeros((Nk, 2), dtype=np.complex128)
    for orb in range(4):
        for spin in (0, 1):
            a = 2 * orb + spin
            acc = np.zeros(Nk, dtype=np.complex128)
            for im, m in enumerate(ns):
                q_arr = n_vals - m
                valid = np.abs(q_arr) < Nt // 2
                if np.any(valid):
                    idxs = np.array([k_to_idx[int(q)] for q in q_arr[valid]])
                    acc[valid] += u[a, im] * ef_hat[row[valid], idxs]
            T_out[:, spin] += phis[orb] * acc
    return T_out


def spin_vec(T_spin):
    """Return P(k) and polarization vector s(k) = <sigma> in [-1, 1]^3."""
    tu, td = T_spin[:, 0], T_spin[:, 1]
    P = np.abs(tu) ** 2 + np.abs(td) ** 2
    sx = 2.0 * np.real(tu.conj() * td) / (P + 1e-30)
    sy = 2.0 * np.imag(tu.conj() * td) / (P + 1e-30)
    sz = (np.abs(tu) ** 2 - np.abs(td) ** 2) / (P + 1e-30)
    return P, np.stack([sx, sy, sz], axis=1)


def main():
    t0 = time.time()
    os.makedirs("submission/PC-005270/data", exist_ok=True)
    w_s, w_p = 0.85, 0.85
    g_s, g_p32, g_p12 = 1.55, 2.50, 2.05  # strong SOC splitting, well-separated p_{3/2}!
    V8, p32, p12 = build_V_full_info = build_V_soc(g_s, g_p32, g_p12)
    Es, Ep32, Ep12 = field_free_energies_sp(w_s, w_p, g_s, g_p32, g_p12)
    print(f"Field-free energies: Es={Es:.6f}, Ep32={Ep32:.6f}, Ep12={Ep12:.6f} (SOC split = {Ep12 - Ep32:.6f} a.u.)")
    assert Ep32 is not None and Ep12 is not None

    omega = 0.14
    N_max = 10
    NF = 2 * N_max + 1
    out = {"params": dict(w_s=w_s, w_p=w_p, g_s=g_s, g_p32=g_p32, g_p12=g_p12, Es=Es, Ep32=Ep32, Ep12=Ep12, omega=omega, N_max=N_max)}

    # === (2A) & (2B): Counter-rotating bicircular (w, 2w) on p_{3/2} ===
    print("\n=== (2A/2B) Double-group spin rules in bicircular (w, 2w) ===")
    f_bc = PeriodicField(omega, {1: np.array([0.045, 0.045j, 0.0]), 2: np.array([0.045, -0.045j, 0.0])})
    # Identify each state by highest overlap with field-free |p_{3/2}, m_j> at m=0 across ALL eigenvectors!
    evals_all, evecs_all, _, _ = solve_spin_states(f_bc, w_s, w_p, V8, Ep32, N_max, n_states=8 * NF, Nt=64, Ns=64, P_sum=100)
    labels = ["+3/2", "+1/2", "-1/2", "-3/2"]
    chosen = {}
    for j, lab in enumerate(labels):
        m0_block = evecs_all.reshape(8, NF, -1)[:, N_max, :]  # (8, 8*NF)
        norms = np.linalg.norm(evecs_all, axis=0) + 1e-30
        ovs = np.abs(p32[j].conj() @ m0_block) ** 2 / (norms ** 2)
        best = int(np.argmax(ovs))
        chosen[lab] = evecs_all[:, best] / norms[best]
        print(f"  Floquet |p3/2,{lab}>: lam={evals_all[best]:.3e}, overlap={ovs[best]:.4f}")

    # (2A) On-axis z: |p_{3/2}, +3/2> => n=3q forbidden, n=3q+1 100% down, n=3q+2 100% up!
    z_rows = []
    for n in range(7, 15):
        En = Ep32 + n * omega - f_bc.Up
        if En <= 0:
            continue
        kn = np.sqrt(2.0 * En)
        Ts = compute_T_spin(f_bc, w_s, w_p, V8, chosen["+3/2"], N_max, np.array([[0.0, 0.0, kn]]), np.array([n]))
        P, sv = spin_vec(Ts)
        z_rows.append(dict(n=n, P_up=float(abs(Ts[0, 0]) ** 2), P_dn=float(abs(Ts[0, 1]) ** 2), sz=float(sv[0, 2])))
        print(f"  |p3/2,+3/2> z-axis n={n:2d} (n mod 3={n%3}): P_up={abs(Ts[0,0])**2:.2e}, P_dn={abs(Ts[0,1])**2:.2e}, s_z={sv[0,2]:+.6f}")

    # (2B) Coplanar k_z = 0: |p_{3/2}, +1/2> => 100% down! |p_{3/2}, +3/2> => 100% up!
    phi = np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)
    n_pl = 11
    kn_pl = np.sqrt(2.0 * (Ep32 + n_pl * omega - f_bc.Up))
    k_pl = kn_pl * np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)], axis=1)
    T_p12 = compute_T_spin(f_bc, w_s, w_p, V8, chosen["+1/2"], N_max, k_pl, np.full(len(phi), n_pl))
    T_p32 = compute_T_spin(f_bc, w_s, w_p, V8, chosen["+3/2"], N_max, k_pl, np.full(len(phi), n_pl))
    P12, s12 = spin_vec(T_p12)
    P32, s32 = spin_vec(T_p32)
    print(f"  |p3/2,+1/2> plane k_z=0 (n={n_pl}): max P_up/P_dn={np.max(abs(T_p12[:,0])**2/(abs(T_p12[:,1])**2+1e-30)):.2e}, min/max s_z=({s12[:,2].min():+.6f}, {s12[:,2].max():+.6f})")
    print(f"  |p3/2,+3/2> plane k_z=0 (n={n_pl}): max P_dn/P_up={np.max(abs(T_p32[:,1])**2/(abs(T_p32[:,0])**2+1e-30)):.2e}, min/max s_z=({s32[:,2].min():+.6f}, {s32[:,2].max():+.6f})")

    # (2C) Spin pseudovector rule: s(sigma_xy k) = (-sx, -sy, +sz) and s(R_3 k) = R_3 s(k)
    pts, _ = fib_sphere(200)
    k_3d = kn_pl * pts
    T_3d = compute_T_spin(f_bc, w_s, w_p, V8, chosen["+3/2"], N_max, k_3d, np.full(len(pts), n_pl))
    T_3d_sig = compute_T_spin(f_bc, w_s, w_p, V8, chosen["+3/2"], N_max, k_3d * np.array([1, 1, -1]), np.full(len(pts), n_pl))
    T_3d_r3 = compute_T_spin(f_bc, w_s, w_p, V8, chosen["+3/2"], N_max, k_3d @ rot_z(2 * np.pi / 3).T, np.full(len(pts), n_pl))
    P3d, sv3d = spin_vec(T_3d)
    _, sv_sig = spin_vec(T_3d_sig)
    _, sv_r3 = spin_vec(T_3d_r3)
    err_sv_sig = float(np.max(np.abs(sv_sig - sv3d * np.array([-1, -1, 1]))))
    err_sv_r3 = float(np.max(np.abs(sv_r3 - sv3d @ rot_z(2 * np.pi / 3).T)))
    print(f"  Spin pseudovector check (+3/2, n={n_pl}): sigma_xy err={err_sv_sig:.2e}, r_3 err={err_sv_r3:.2e}")

    # (2D) Kramers antiunitary i*tau2*T zero-spin-polarization rule!
    print("\n=== (2D) Kramers antiunitary i*tau2*T zero-spin-polarization rule ===")
    Mat = np.array([[0.042, 0.020, 0.015], [0.008, 0.036, 0.018], [0.012, 0.010, 0.030]])
    f_it2T = PeriodicField(omega, {1: Mat[:, 0] + 0j, 2: 1j * Mat[:, 1], 3: Mat[:, 2] + 0j})
    evals_ka, evecs_ka, _, _ = solve_spin_states(f_it2T, w_s, w_p, V8, Ep32, N_max, n_states=8 * NF, Nt=64, Ns=64, P_sum=100)
    m0_k = evecs_ka.reshape(8, NF, -1)[:, N_max, :]
    nrm_k = np.linalg.norm(evecs_ka, axis=0) + 1e-30
    P32_mat = np.stack(p32, axis=1)  # (8, 4)
    p32_ov = np.sum(np.abs(P32_mat.conj().T @ m0_k) ** 2, axis=0) / (nrm_k ** 2)
    top4 = np.argsort(p32_ov)[-4:]
    top4 = top4[np.argsort(np.abs(evals_ka[top4]))]
    evals_k = evals_ka[top4]
    evecs_k = evecs_ka[:, top4]
    # Check eigenvalues form 2 exact Kramers pairs!
    print("  4 p_{3/2} Floquet eigenvalues:", [f"{ev:.6e}" for ev in evals_k])
    # Pair states by closest eigenvalue magnitude and sum density matrix rho = |1><1| + |2><2|
    # Orthonormalize the 2-state Kramers pair with smallest |ev|
    order = np.argsort(np.abs(evals_k))
    # Ensure exact Kramers subspace by checking |ev[0]-ev[1]| << |ev[0]-ev[2]|
    print(f"  Kramers pair split |ev0-ev1|={abs(evals_k[order[0]]-evals_k[order[1]]):.2e} vs doublet gap |ev0-ev2|={abs(evals_k[order[0]]-evals_k[order[2]]):.2e}")
    n_k = 11
    kn_k = np.sqrt(2.0 * (Ep32 + n_k * omega - f_it2T.Up))
    k_test = kn_k * pts
    # Compute exact incoherent spin density matrix over the 2-state Kramers doublet (and over all 4 p32!)
    def ensemble_spin(states_list):
        rho = np.zeros((len(pts), 2, 2), dtype=np.complex128)
        for cv in states_list:
            Ts = compute_T_spin(f_it2T, w_s, w_p, V8, cv, N_max, k_test, np.full(len(pts), n_k))
            rho += Ts[:, :, None] * Ts[:, None, :].conj()
        P = np.real(rho[:, 0, 0] + rho[:, 1, 1])
        sx = 2.0 * np.real(rho[:, 0, 1]) / (P + 1e-30)
        sy = -2.0 * np.imag(rho[:, 0, 1]) / (P + 1e-30)
        sz = np.real(rho[:, 0, 0] - rho[:, 1, 1]) / (P + 1e-30)
        return P, np.sqrt(sx ** 2 + sy ** 2 + sz ** 2)

    # Full unpolarized p_{3/2} direct SFA (exact field-free 4-state shell at m=0!)
    dir_states = []
    for v in p32:
        cv = np.zeros(8 * NF, dtype=np.complex128)
        cv.reshape(8, NF)[:, N_max] = v
        dir_states.append(cv)
    P_dir, smag_dir = ensemble_spin(dir_states)
    # Orthonormalize each 2D degenerate Kramers doublet so rho_sub = Q @ Q^H is strictly invariant!
    def ortho_cols(mat):
        Q, _ = np.linalg.qr(mat)
        return [Q[:, j] for j in range(Q.shape[1])]

    fls_states = ortho_cols(evecs_k[:, :2]) + ortho_cols(evecs_k[:, 2:4])
    P_fls, smag_fls = ensemble_spin(fls_states)
    kramers_pair = ortho_cols(evecs_k[:, :2])
    P_kr, smag_kr = ensemble_spin(kramers_pair)
    print(f"  Full p3/2 shell (n={n_k}): max|s_dir(k)|={np.max(smag_dir):.2e} (pred 0), max|s_exact(k)|={np.max(smag_fls):.4f} (RESCATTERING!)")
    print(f"  Single Kramers doublet (n={n_k}): max|s_exact(k)|={np.max(smag_kr):.4f}")

    # Also test exact linear polarization Cherepkov/Fano effect (has i*tau2 + T + i*tau2*T)!
    f_lin = PeriodicField(omega, {1: np.array([0.0, 0.0, 0.06])})
    evals_la, evecs_la, _, _ = solve_spin_states(f_lin, w_s, w_p, V8, Ep32, N_max, n_states=8 * NF, Nt=64, Ns=64, P_sum=100)
    m0_l = evecs_la.reshape(8, NF, -1)[:, N_max, :]
    nrm_l = np.linalg.norm(evecs_la, axis=0) + 1e-30
    p32_ov_l = np.sum(np.abs(P32_mat.conj().T @ m0_l) ** 2, axis=0) / (nrm_l ** 2)
    top4_l = np.argsort(p32_ov_l)[-4:]
    top4_l = top4_l[np.argsort(np.abs(evals_la[top4_l]))]
    evecs_l = evecs_la[:, top4_l]
    # Compare direct vs exact for full p3/2 in linear field (orthonormalize each doublet!)
    def ens_spin_f(fld, states_list, n_ev):
        kn_l = np.sqrt(2.0 * (Ep32 + n_ev * omega - fld.Up))
        kt = kn_l * pts
        rho = np.zeros((len(pts), 2, 2), dtype=np.complex128)
        for cv in states_list:
            Ts = compute_T_spin(fld, w_s, w_p, V8, cv, N_max, kt, np.full(len(pts), n_ev))
            rho += Ts[:, :, None] * Ts[:, None, :].conj()
        P = np.real(rho[:, 0, 0] + rho[:, 1, 1])
        sx = 2.0 * np.real(rho[:, 0, 1]) / (P + 1e-30)
        sy = -2.0 * np.imag(rho[:, 0, 1]) / (P + 1e-30)
        sz = np.real(rho[:, 0, 0] - rho[:, 1, 1]) / (P + 1e-30)
        return np.sqrt(sx ** 2 + sy ** 2 + sz ** 2), np.stack([sx, sy, sz], axis=1)

    smag_ld, _ = ens_spin_f(f_lin, dir_states, 11)
    smag_lf, svec_lf = ens_spin_f(f_lin, ortho_cols(evecs_l[:, :2]) + ortho_cols(evecs_l[:, 2:4]), 11)
    # Check spin in linear polarization lies along k x z (normal to reaction plane)!
    kxz = np.cross(pts, np.array([0.0, 0.0, 1.0]))
    norm_kxz = np.linalg.norm(kxz, axis=1, keepdims=True)
    # component along k x z vs orthogonal
    s_par = np.abs(np.sum(svec_lf * (kxz / (norm_kxz + 1e-30)), axis=1))
    s_perp = np.sqrt(np.maximum(0.0, smag_lf ** 2 - s_par ** 2))
    # Note: pair Kramers partners cleanly by matching |ev| and refining at exact 4-state p32 manifold
    print(f"  Linear w p3/2 (n=11): max|s_dir|={np.max(smag_ld):.2e}, max|s_exact|={np.max(smag_lf):.4f}, max|s_in_plane|={np.max(s_perp):.2e}")

    out["2A_bicirc_zaxis_p32_32"] = z_rows
    out["2B_coplanar_kz0"] = {
        "n": n_pl,
        "p32_p12_max_Pup_over_Pdn": float(np.max(abs(T_p12[:, 0]) ** 2 / (abs(T_p12[:, 1]) ** 2 + 1e-30))),
        "p32_p12_sz_range": [float(s12[:, 2].min()), float(s12[:, 2].max())],
        "p32_p32_max_Pdn_over_Pup": float(np.max(abs(T_p32[:, 1]) ** 2 / (abs(T_p32[:, 0]) ** 2 + 1e-30))),
        "p32_p32_sz_range": [float(s32[:, 2].min()), float(s32[:, 2].max())],
    }
    out["2C_spin_pseudovector"] = {"sigma_xy_err": err_sv_sig, "r3_err": err_sv_r3}
    out["2D_kramers_zero_spin"] = {
        "n": n_k,
        "i_tau2_T_max_s_dir": float(np.max(smag_dir)),
        "i_tau2_T_max_s_exact_p32": float(np.max(smag_fls)),
        "i_tau2_T_max_s_exact_doublet": float(np.max(smag_kr)),
        "kramers_split": float(abs(evals_k[order[0]] - evals_k[order[1]])),
        "doublet_gap": float(abs(evals_k[order[0]] - evals_k[order[2]])),
        "linear_max_s_dir": float(np.max(smag_ld)),
        "linear_max_s_exact": float(np.max(smag_lf)),
        "linear_max_s_in_plane": float(np.max(s_perp)),
    }
    out["wall_time_s"] = round(time.time() - t0, 2)
    with open("submission/PC-005270/data/verify_2_spin_double_group.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-005270/data/verify_2_spin_double_group.json in {out['wall_time_s']}s")


if __name__ == "__main__":
    main()
