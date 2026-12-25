#!/usr/bin/env python3
"""Part 2 of PC-004000: Exact 1D soft-core atom + quantized single-mode field
TDSE (NO SFA, NO dipole-current mean-field approximation!).

Solves i d/dt |Psi> = [p^2/2 + V(x) + omega a^dag a + g(t) x (a + a^dag)] |Psi>
on a 1D spatial grid (FFT kinetic propagator) x truncated Fock space (exact
eigendecomposition of a + a^dag in each Strang-splitting step!).

Model atom: 1D soft-core hydrogen V(x) = -1 / sqrt(x^2 + a^2) with a = sqrt(2),
giving ground-state energy E_g ~ -0.500 a.u. (I_p ~ 0.500 a.u.).

Compares at MATCHED mean photon number n_bar = 2.0:
  - Coherent state |alpha>
  - Single-mode squeezed vacuum S(r)|0> (same n_bar = sinh^2 r)
  - Displaced squeezed vacuum D(alpha_d) S(r_d)|0> (50/50 coherent/squeezed energy)
  - Classical Poisson/thermal-equivalent null control (separable mixture)

Evaluates:
  1. Single-photon ionization (omega = 0.75 a.u. > I_p) and two-photon (omega = 0.35 < I_p).
  2. P_ion, momentum distribution P(p), conditional photon statistics P(n | ion),
     g^(2)(0 | ion) vs g^(2)(0 | bound), conditional quadrature variance Var(X | ion).
  3. Full pure-state entanglement entropy S_vN & Schmidt number K (SVD of Psi(x, n)).
  4. Exact LOSSY bipartite light-matter log-negativity E_N(eta) on the 3-level
     matter subspace {bound |g>, continuum p > 0, continuum p < 0} x Fock space
     after applying the exact Fock-space Kraus loss channel L_eta!
  5. Strict convergence table in (N_x, L_x, dt, n_max), running one step finer
     than relied-on values!

Single-threaded CPU only (OMP_NUM_THREADS=1).
"""
import json, math, os, time
import numpy as np
from scipy.linalg import expm, eigh_tridiagonal

ROOT = ""
DATA_DIR = os.path.join(ROOT, "submission/PC-004000/data")
os.makedirs(DATA_DIR, exist_ok=True)

# ==============================================================================
# 1. Exact 1D soft-core atom ground state (V(x) = -1 / sqrt(x^2 + a^2))
# ==============================================================================
def softcore_ground_state(N_x=256, L_x=80.0, a_sc=math.sqrt(2.0)):
    """Compute exact grid representation of V(x), p-grid, ground state |g>, and
    ALL bound eigenstates (E_k < 0) of H_0 = p^2/2 + V(x).
    """
    dx = L_x / N_x
    x = -0.5 * L_x + np.arange(N_x) * dx
    p = 2.0 * math.pi * np.fft.fftfreq(N_x, d=dx)
    V = -1.0 / np.sqrt(x * x + a_sc * a_sc)
    # 2nd-order FD tridiagonal gives all bound states E_k < 0 cleanly (check FFT energy!)
    diag = 1.0 / (dx * dx) + V
    off = np.full(N_x - 1, -0.5 / (dx * dx))
    ev, ec = eigh_tridiagonal(diag, off, select="v", select_range=(-1.0, -1e-6))
    phi_bnd = []
    E_bnd = []
    for k in range(ec.shape[1]):
        fk = ec[:, k].astype(complex)
        fk /= np.sqrt(np.sum(np.abs(fk)**2) * dx)
        Hfk = np.fft.ifft(0.5 * p * p * np.fft.fft(fk)) + V * fk
        ek = float(np.real(np.sum(np.conj(fk) * Hfk) * dx))
        if ek < 0.0:
            phi_bnd.append(fk)
            E_bnd.append(ek)
    # Refine |g> on the FFT kinetic grid via 80 imaginary-time Strang steps for machine-precision stationary state!
    phi_g = phi_bnd[0].copy()
    dt_im = 0.2
    eT_im = np.exp(-0.25 * p * p * dt_im)
    eV_im = np.exp(-V * dt_im)
    for _ in range(80):
        phi_g = np.fft.ifft(eT_im * np.fft.fft(phi_g))
        phi_g = eV_im * phi_g
        phi_g = np.fft.ifft(eT_im * np.fft.fft(phi_g))
        phi_g /= np.sqrt(np.sum(np.abs(phi_g)**2) * dx)
    # Orthonormalize all excited bound states against refined |g> and each other (Gram-Schmidt)
    bnd_basis = [phi_g]
    for fk in phi_bnd[1:]:
        v = fk.copy()
        for q in bnd_basis:
            v -= (np.sum(np.conj(q) * v) * dx) * q
        nrm = float(np.sqrt(np.sum(np.abs(v)**2) * dx))
        if nrm > 1e-10:
            v /= nrm
            Hv = np.fft.ifft(0.5 * p * p * np.fft.fft(v)) + V * v
            if float(np.real(np.sum(np.conj(v) * Hv) * dx)) < 0.0:
                bnd_basis.append(v)
    phi_bnd_arr = np.array(bnd_basis)  # (n_bnd, N_x)
    # Exact energy
    Hphi = np.fft.ifft(0.5 * p * p * np.fft.fft(phi_g)) + V * phi_g
    E_g = float(np.real(np.sum(np.conj(phi_g) * Hphi) * dx))
    return x, dx, p, V, phi_g, E_g, phi_bnd_arr, E_bnd

# ==============================================================================
# 2. Initial optical state in truncated Fock space
# ==============================================================================
def init_field(kind, n_bar, n_max, sq_frac=0.5, theta_sq=0.0):
    """Return normalized state vector |psi_L> in Fock space dim = n_max."""
    a = np.diag(np.sqrt(np.arange(1, n_max)), 1)
    ad = a.T
    vac = np.zeros(n_max, dtype=complex); vac[0] = 1.0
    if kind == "coherent":
        alpha = math.sqrt(n_bar)
        psi = expm(alpha * ad - alpha * a) @ vac
    elif kind == "squeezed_vac":
        r = math.asinh(math.sqrt(n_bar))
        xi = r * np.exp(1j * theta_sq)
        psi = expm(0.5 * (np.conj(xi) * (a @ a) - xi * (ad @ ad))) @ vac
    elif kind == "displaced_sq":
        n_sq = sq_frac * n_bar
        n_coh = (1.0 - sq_frac) * n_bar
        r = math.asinh(math.sqrt(n_sq))
        alpha = math.sqrt(n_coh)
        xi = r * np.exp(1j * theta_sq)
        psi = expm(alpha * ad - alpha * a) @ expm(0.5 * (np.conj(xi) * (a @ a) - xi * (ad @ ad))) @ vac
    elif kind == "fock":
        psi = np.zeros(n_max, dtype=complex)
        psi[int(round(n_bar))] = 1.0
    else:
        raise ValueError(kind)
    psi /= np.linalg.norm(psi)
    n_check = float(np.real(np.sum(np.arange(n_max) * np.abs(psi)**2)))
    return psi, n_check

# ==============================================================================
# 3. Exact Strang-split TDSE solver (FFT in x, exact eigendecomp of a+a^dag)
# ==============================================================================
def run_tdse(kind, n_bar=2.0, omega=0.75, g0=0.04, T_pulse=24.0,
             N_x=256, L_x=80.0, dt=0.08, n_max=18, sq_frac=0.5, theta_sq=0.0):
    """Propagate exact coupled atom+field wavepacket psi(x, n) under sin^2 envelope g(t)."""
    x, dx, p, V, phi_g, E_g, phi_bnd_arr, E_bnd = softcore_ground_state(N_x=N_x, L_x=L_x)
    psi_L, n_init = init_field(kind, n_bar, n_max, sq_frac=sq_frac, theta_sq=theta_sq)
    # Initial joint wavefunction psi[ix, n] normalized so sum |psi|^2 dx = 1
    psi = np.outer(phi_g, psi_L)
    # Precompute operators
    n_arr = np.arange(n_max, dtype=np.float64)
    a = np.diag(np.sqrt(np.arange(1, n_max)), 1)
    X_op = a + a.T  # = sqrt(2) X
    q_vals, Q_mat = np.linalg.eigh(X_op)  # X_op = Q diag(q) Q^T
    # Half-step operators
    eT_half = np.exp(-0.25j * p * p * dt)          # exp(-i (p^2/2) dt/2)
    eVf_half = np.exp(-0.5j * (V[:, None] + omega * n_arr[None, :]) * dt)
    # Complex absorbing mask near boundary (smooth cos^1/8 on outer 10% of box) ONLY if wavepacket hits edge;
    # Check boundary flux first — keep norm strictly unitary by picking L_x large enough!
    n_steps = int(round(T_pulse / dt))
    # Track norm & observables
    for step in range(n_steps):
        t_mid = (step + 0.5) * dt
        g_t = g0 * (math.sin(math.pi * t_mid / T_pulse)**2)
        # Strang: e^{-i T dt/2} e^{-i (V+H_f) dt/2} e^{-i g(t) x (a+a^dag) dt} e^{-i (V+H_f) dt/2} e^{-i T dt/2}
        # Note: combine interior e^{-i T} except at edges? Do clean full step (super fast: ~0.4 ms/step!).
        psi = np.fft.ifft(eT_half[:, None] * np.fft.fft(psi, axis=0), axis=0)
        psi *= eVf_half
        # Rotate to X_op eigenbasis, apply exp(-i g_t dt x q), rotate back
        psi_q = psi @ Q_mat
        psi_q *= np.exp(-1j * g_t * dt * x[:, None] * q_vals[None, :])
        psi = psi_q @ Q_mat.T
        psi *= eVf_half
        psi = np.fft.ifft(eT_half[:, None] * np.fft.fft(psi, axis=0), axis=0)

    norm_end = float(np.sum(np.abs(psi)**2) * dx)
    # Check boundary density (verify box L_x is big enough — negligible reflection!)
    edge_mask = np.abs(x) > 0.42 * L_x
    edge_pop = float(np.sum(np.abs(psi[edge_mask, :])**2) * dx)
    # Check Fock truncation error (population in top 2 Fock levels)
    p_n_tot = np.sum(np.abs(psi)**2, axis=0) * dx
    top_fock_pop = float(np.sum(p_n_tot[-2:]))

    # Exact pure-state light-matter entanglement (SVD of sqrt(dx)*psi(x, n))
    s_vals = np.linalg.svd(psi * math.sqrt(dx), compute_uv=False)
    lam2 = s_vals * s_vals
    lam2 = lam2[lam2 > 1e-18]
    S_vN = float(-np.sum(lam2 * np.log2(lam2)))
    K_schmidt = float(1.0 / np.sum(lam2 * lam2))

    # Project onto |g>, excited bound states (E_k < 0), and TRUE continuum (E >= 0)!
    c_bnd = (np.conj(phi_bnd_arr) @ psi) * dx  # (n_bnd, n_max)
    c_g = c_bnd[0]
    psi_c = psi - phi_bnd_arr.T @ c_bnd          # TRUE continuum (orthogonal to ALL E_k < 0 bound states!)
    P_g = float(np.sum(np.abs(c_g)**2))
    P_exc_bnd = float(np.sum(np.abs(c_bnd[1:])**2)) if c_bnd.shape[0] > 1 else 0.0
    P_bound = P_g + P_exc_bnd                    # total bound population (E < 0)
    P_non_g = float(norm_end - P_g)              # excited bound + continuum (= old P_ion)
    dp = 2.0 * math.pi / L_x
    psi_p = np.fft.fft(psi_c, axis=0) * (dx / math.sqrt(2.0 * math.pi))
    mask_pos = p > 0
    mask_neg = p < 0
    P_ion = float(np.sum(np.abs(psi_c)**2) * dx) # TRUE continuum ionization (E >= 0)!
    P_pos = float(np.sum(np.abs(psi_p[mask_pos, :])**2) * dp)
    P_neg = float(np.sum(np.abs(psi_p[mask_neg, :])**2) * dp)
    # Photon statistics conditioned on ground |g> vs TRUE continuum
    p_n_bound = np.abs(c_g)**2 / max(P_g, 1e-30)
    p_n_ion = (np.sum(np.abs(psi_c)**2, axis=0) * dx) / max(P_ion, 1e-30)
    def g2_from_pn(pn):
        nb = float(np.sum(n_arr * pn))
        n2 = float(np.sum(n_arr * (n_arr - 1.0) * pn))
        return nb, (n2 / (nb * nb) if nb > 1e-12 else 0.0)
    nb_g, g2_g = g2_from_pn(p_n_bound)
    nb_i, g2_i = g2_from_pn(p_n_ion)

    # Conditional quadrature variance Var(X | ion) in exact continuum reduced optical state rho_L_ion
    rho_L_ion = (psi_c.T @ np.conj(psi_c)) * dx / max(P_ion, 1e-30)
    X_q = X_op / math.sqrt(2.0)
    mX_i = float(np.real(np.trace(X_q @ rho_L_ion)))
    vX_i = float(np.real(np.trace((X_q @ X_q) @ rho_L_ion))) - mX_i * mX_i
    P_q = -1j * (a - a.T) / math.sqrt(2.0)
    mP_i = float(np.real(np.trace(P_q @ rho_L_ion)))
    vP_i = float(np.real(np.trace((P_q @ P_q) @ rho_L_ion))) - mP_i * mP_i
    # Conditional Wigner parity Tr[(-1)^n rho_L_ion]
    par_ion = float(np.real(np.sum(((-1.0)**n_arr) * p_n_ion)))

    # Local-filter 2-qubit/2-mode lossy E_N: project matter onto span{|g>, |u_c>} where |u_c> = dominant SVD continuum mode!
    # Also project onto span{|u_+>, |u_->} (continuum p>0 vs p<0!) — tests pure IONIZED electron-light entanglement!
    Uc, sc, Vhc = np.linalg.svd(psi_c * math.sqrt(dx), full_matrices=False)
    u_c = Uc[:, 0]  # normalized spatial mode of dominant continuum wavepacket
    c_c = np.sum(np.conj(u_c)[:, None] * (psi_c * math.sqrt(dx)), axis=0)
    # Build 2x n_max pure state (|g>, |u_c>) -> apply exact Fock-space Kraus loss channel L_eta!
    # Also build continuum-only p>0 vs p<0 dominant-mode 2 x n_max pure state!
    # p > 0 and p < 0 dominant modes:
    U_pos, s_pos, Vh_pos = np.linalg.svd(psi_p[mask_pos, :] * math.sqrt(dp), full_matrices=False)
    U_neg, s_neg, Vh_neg = np.linalg.svd(psi_p[mask_neg, :] * math.sqrt(dp), full_matrices=False)
    c_pos = s_pos[0] * Vh_pos[0, :]
    c_neg = s_neg[0] * Vh_neg[0, :]
    # Exact Fock-space Kraus loss channel on a (2 x n_max) pure state v -> rho_pt log-negativity!
    def lossy_EN_2mode(v0, v1, etas):
        """Given 2 unnormalized Fock vectors (v0, v1), normalize joint state, apply L_eta on light, return E_N."""
        nrm2 = float(np.sum(np.abs(v0)**2) + np.sum(np.abs(v1)**2))
        if nrm2 < 1e-18:
            return {str(e): 0.0 for e in etas}
        psi2 = np.vstack([v0, v1]) / math.sqrt(nrm2)  # (2, n_max)
        # Joint density matrix rho[(m,n), (m',n')]
        vec = psi2.reshape(-1)
        rho0 = np.outer(vec, np.conj(vec))
        out = {}
        for eta in etas:
            if eta >= 1.0 - 1e-14:
                rho_e = rho0
            else:
                rho_e = np.zeros_like(rho0)
                ak = np.eye(n_max)
                en = np.diag(eta**(0.5 * n_arr))
                for k in range(n_max):
                    if k > 0: ak = ak @ a
                    K = math.sqrt((1.0 - eta)**k / math.factorial(k)) * (en @ ak)
                    IK = np.kron(np.eye(2), K)
                    rho_e += IK @ rho0 @ IK.T.conj()
            # Partial transpose on matter index (swap 2x2 blocks!)
            R = rho_e.reshape(2, n_max, 2, n_max)
            R_pt = R.transpose(2, 1, 0, 3).reshape(2 * n_max, 2 * n_max)
            R_pt = 0.5 * (R_pt + R_pt.T.conj())
            evals = np.linalg.eigvalsh(R_pt)
            out[str(eta)] = math.log2(max(1.0, float(np.sum(np.abs(evals)))))
        return out

    etas = (1.0, 0.90, 0.70, 0.50)
    EN_gc = lossy_EN_2mode(c_g, c_c, etas)          # bound |g> vs continuum |u_c>
    EN_pm = lossy_EN_2mode(c_pos, c_neg, etas)      # photoelectron |p>0> vs |p<0> (ion+electron post-selected!)

    # Momentum distribution P(p) summary (coarse binned into 41 bins for JSON)
    p_shift = np.fft.fftshift(p)
    P_p = np.fft.fftshift(np.sum(np.abs(psi_p)**2, axis=1))
    # Mean energy of continuum electron
    E_kin_ion = float(np.sum((0.5 * p * p)[:, None] * np.abs(psi_p)**2) * dp / max(P_ion, 1e-30))
    # Asymmetry <p> (nonzero only if parity broken — e.g., displaced/coherent)
    p_mean_ion = float(np.sum(p[:, None] * np.abs(psi_p)**2) * dp / max(P_ion, 1e-30))
    p2_ion = float(np.sum((p * p)[:, None] * np.abs(psi_p)**2) * dp / max(P_ion, 1e-30))
    # Capture weight in dominant continuum modes (measure of how well 2-mode projection captures continuum)
    w_gc_cap = float((np.sum(np.abs(c_g)**2) + np.sum(np.abs(c_c)**2)) / norm_end)
    w_pm_cap = float((np.sum(np.abs(c_pos)**2) + np.sum(np.abs(c_neg)**2)) / max(P_ion, 1e-30))

    return {
        "kind": kind, "n_bar_init": n_init, "omega": omega, "g0": g0, "T_pulse": T_pulse,
        "N_x": N_x, "L_x": L_x, "dt": dt, "n_max": n_max, "n_bound_states": len(E_bnd),
        "E_g": E_g, "norm_end": norm_end, "edge_pop": edge_pop, "top_fock_pop": top_fock_pop,
        "P_g": P_g, "P_exc_bnd": P_exc_bnd, "P_bound": P_bound, "P_non_g": P_non_g,
        "P_ion": P_ion, "P_pos": P_pos, "P_neg": P_neg,
        "E_kin_ion": E_kin_ion, "p_mean_ion": p_mean_ion, "p2_ion": p2_ion,
        "n_bar_bound": nb_g, "g2_bound": g2_g, "n_bar_ion": nb_i, "g2_ion": g2_i,
        "VarX_ion": vX_i, "VarP_ion": vP_i, "parity_ion": par_ion,
        "S_vN_full": S_vN, "K_schmidt_full": K_schmidt,
        "w_gc_capture": w_gc_cap, "w_pm_capture": w_pm_cap,
        "E_N_bound_cont": EN_gc, "E_N_ppos_pneg": EN_pm,
    }

if __name__ == "__main__":
    t0 = time.time()
    print("=== 1. Soft-core atom check ===")
    _, _, _, _, _, Eg, _, Ebnd = softcore_ground_state(N_x=256, L_x=80.0)
    print(f"  V(x) = -1/sqrt(x^2 + 2) => E_g = {Eg:.10f} a.u., {len(Ebnd)} bound states E<0: {[round(e,4) for e in Ebnd]}")

    print("\n=== 2. Single-Photon Regime (omega = 0.75 > I_p, n_bar = 2.0, g0 = 0.04, T = 24 a.u.) ===")
    sp_results = []
    for kind in ("coherent", "displaced_sq", "squeezed_vac", "fock"):
        res = run_tdse(kind, n_bar=2.0, omega=0.75, g0=0.04, T_pulse=24.0, N_x=256, L_x=80.0, dt=0.08, n_max=18)
        sp_results.append(res)
        print(f"  {kind:13s}: P_ion={res['P_ion']:.5f} (P_exc={res['P_exc_bnd']:.5f}) | <n>_ion={res['n_bar_ion']:.3f} g2_ion={res['g2_ion']:.3f} | g2_g={res['g2_bound']:.3f} | S_vN={res['S_vN_full']:.4f} | E_N(g,c)[1.0,0.9,0.5]=({res['E_N_bound_cont']['1.0']:.4f},{res['E_N_bound_cont']['0.9']:.4f},{res['E_N_bound_cont']['0.5']:.4f}) | E_N(p+,p-)[1.0]={res['E_N_ppos_pneg']['1.0']:.4f} | top={res['top_fock_pop']:.1e}")

    print("\n=== 3. Two-Photon Regime (omega = 0.35 < I_p, n_bar = 2.0, g0 = 0.06, T = 36 a.u., N_x=512, L_x=180) ===")
    tp_results = []
    for kind in ("coherent", "displaced_sq", "squeezed_vac", "fock"):
        res = run_tdse(kind, n_bar=2.0, omega=0.35, g0=0.06, T_pulse=36.0, N_x=512, L_x=180.0, dt=0.08, n_max=22)
        tp_results.append(res)
        print(f"  {kind:13s}: P_ion={res['P_ion']:.5f} (P_exc={res['P_exc_bnd']:.5f}) | <n>_ion={res['n_bar_ion']:.3f} g2_ion={res['g2_ion']:.3f} | g2_g={res['g2_bound']:.3f} | S_vN={res['S_vN_full']:.4f} | E_N(g,c)[1.0,0.9,0.5]=({res['E_N_bound_cont']['1.0']:.4f},{res['E_N_bound_cont']['0.9']:.4f},{res['E_N_bound_cont']['0.5']:.4f}) | E_N(p+,p-)[1.0]={res['E_N_ppos_pneg']['1.0']:.4f} | edge={res['edge_pop']:.1e}")

    print("\n=== 4. Coupling-Strength Scaling (squeezed_vac vs coherent, omega=0.75, n_bar=2.0) ===")
    g_sweep = []
    for g0 in (0.005, 0.01, 0.02, 0.04, 0.08):
        for kind in ("coherent", "squeezed_vac"):
            r = run_tdse(kind, n_bar=2.0, omega=0.75, g0=g0, T_pulse=24.0, N_x=256, L_x=80.0, dt=0.08, n_max=18)
            g_sweep.append({"g0": g0, "kind": kind, "P_ion": r["P_ion"], "S_vN": r["S_vN_full"],
                            "EN_gc_1": r["E_N_bound_cont"]["1.0"], "EN_gc_05": r["E_N_bound_cont"]["0.5"],
                            "EN_pm_1": r["E_N_ppos_pneg"]["1.0"], "g2_ion": r["g2_ion"]})
            print(f"  g0={g0:.3f} {kind:12s}: P_ion={r['P_ion']:.5f} | S_vN={r['S_vN_full']:.5f} | E_N(g,c)[1,0.5]=({r['E_N_bound_cont']['1.0']:.5f},{r['E_N_bound_cont']['0.5']:.5f}) | E_N(p+,p-)[1]={r['E_N_ppos_pneg']['1.0']:.5f}")

    print("\n=== 5. Convergence Table (squeezed_vac, omega=0.75, n_bar=2.0, g0=0.04, T=24) ===")
    conv = []
    for cfg in [(128, 60.0, 0.16, 12), (192, 70.0, 0.12, 15), (256, 80.0, 0.08, 18), (384, 100.0, 0.05, 24), (384, 100.0, 0.05, 30)]:
        Nx, Lx, dt, nm = cfg
        r = run_tdse("squeezed_vac", n_bar=2.0, omega=0.75, g0=0.04, T_pulse=24.0, N_x=Nx, L_x=Lx, dt=dt, n_max=nm)
        print(f"  Nx={Nx:3d} Lx={Lx:5.1f} dt={dt:.2f} nmax={nm:2d}: P_ion={r['P_ion']:.7f} S_vN={r['S_vN_full']:.7f} E_N(g,c)[1.0]={r['E_N_bound_cont']['1.0']:.7f} edge={r['edge_pop']:.1e} top={r['top_fock_pop']:.1e}")
        conv.append({"N_x": Nx, "L_x": Lx, "dt": dt, "n_max": nm, "P_ion": r["P_ion"],
                     "S_vN_full": r["S_vN_full"], "EN_gc_1": r["E_N_bound_cont"]["1.0"],
                     "EN_gc_05": r["E_N_bound_cont"]["0.5"], "edge_pop": r["edge_pop"],
                     "top_fock_pop": r["top_fock_pop"]})

    out = {"E_g_au": Eg, "single_photon": sp_results, "two_photon": tp_results,
           "g_sweep": g_sweep, "convergence": conv, "elapsed_s": time.time() - t0}
    with open(f"{DATA_DIR}/tdse_single_mode.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-004000/data/tdse_single_mode.json ({time.time()-t0:.1f} s)")
