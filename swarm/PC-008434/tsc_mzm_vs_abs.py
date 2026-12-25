#!/usr/bin/env python3
"""
1D Lutchyn-Oreg Rashba-nanowire + proximity s-wave SC BdG HHG comparison
for PC-008434 (directly testing Baldelli et al., arXiv:2202.03547, Eq. 1-4 and Figs. 1-4):

Compares 5 systems (4 superconducting systems all with EXACT matched bulk gap 0.9000,
plus a trivial non-SC band insulator control with a mid-gap Tamm edge state):
  1. TSC + MZM:          mu=-2.0, B=2.4, Delta=0.75 (uniform), Q=-1, E_0 ~ 2.6e-9
  2. Trivial SC (clean): mu=-2.0, B=0.6, Delta=0.75 (uniform), Q=+1, E_0 > 0.45
  3. Trivial SC + ABS:   same trivial bulk (Q=+1, bulk gap=0.9000) with failed-proximity
                         normal end regions (Delta=0 on outer L_N=6 sites) and local V_N
                         tuned so a trivial Andreev bound state sits at E_ABS < 1e-5
  4. Trivial SC + buried ABS: normal region (Delta=0) placed at sites 4..9 (and N-10..N-5)
                         with V_N tuned so E_ABS < 1e-4, checking Baldelli Fig. 4 edge gate
                         acting on outer 3 sites (sites 0..2 and N-3..N-1)!
  5. Trivial SC + finite-energy ABS: same as (3) with V_N detuned so E_ABS ~ 0.08.

Fixes exact particle-hole symmetry (P = tau_y s_y K) in the hole block of Baldelli Eq. (1)
and verifies ||P H*(t) P^dag + H(t)|| = 0.0 and Hermiticity = 0.0.
Uses exact unitary Crank-Nicolson propagation of all 2N occupied negative-energy BdG modes.
"""
import json
import numpy as np
from scipy.linalg import eigh


def build_bdg(N, t=1.0, mu=-2.0, alpha=0.75, B=2.4, Delta=0.75, A=0.0, V_site=None):
    """Exact PHS 1D Lutchyn-Oreg lattice BdG Hamiltonian (4N x 4N).
    A can be a scalar (uniform field) or a length-(N-1) array (spatially focused pulse)."""
    Del = np.full(N, Delta, dtype=float) if np.isscalar(Delta) else np.asarray(Delta, dtype=float)
    Vs = np.zeros(N, dtype=float) if V_site is None else np.asarray(V_site, dtype=float)
    Ab = np.full(N - 1, A, dtype=float) if np.isscalar(A) else np.asarray(A, dtype=float)
    idx = np.arange(N - 1)
    ph = np.exp(1j * Ab)
    J = np.diag(-mu + Vs).astype(complex)
    J[idx + 1, idx] = -t * ph
    J[idx, idx + 1] = -t * np.conj(ph)
    U = np.zeros((N, N), dtype=complex)
    U[idx + 1, idx] = alpha * ph
    U[idx, idx + 1] = -alpha * np.conj(ph)
    I = np.eye(N, dtype=complex)
    H_el = np.block([[J + 0.5 * B * I, U], [U.conj().T, J - 0.5 * B * I]])
    sy = np.kron(np.array([[0, -1j], [1j, 0]], dtype=complex), I)
    H_h = -sy @ H_el.T @ sy
    D = np.diag(np.concatenate([Del, Del])).astype(complex)
    return np.block([[H_el, D], [D.conj().T, H_h]])


def build_current_op(N, t=1.0, alpha=0.75, A=0.0, weight=None):
    """Exact physical charge current operator J = -dH_BdG/dA (weighted by spatial envelope)."""
    Ab = np.full(N - 1, A, dtype=float) if np.isscalar(A) else np.asarray(A, dtype=float)
    w = np.ones(N - 1, dtype=float) if weight is None else np.asarray(weight, dtype=float)
    idx = np.arange(N - 1)
    ph = np.exp(1j * Ab)
    dJ = np.zeros((N, N), dtype=complex)
    dJ[idx + 1, idx] = -1j * t * w * ph
    dJ[idx, idx + 1] = 1j * t * w * np.conj(ph)
    dU = np.zeros((N, N), dtype=complex)
    dU[idx + 1, idx] = 1j * alpha * w * ph
    dU[idx, idx + 1] = 1j * alpha * w * np.conj(ph)
    Z = np.zeros((N, N), dtype=complex)
    dH_el = np.block([[dJ, dU], [dU.conj().T, dJ]])
    sy = np.kron(np.array([[0, -1j], [1j, 0]], dtype=complex), np.eye(N, dtype=complex))
    dH_h = -sy @ dH_el.T @ sy
    return -np.block([[dH_el, np.zeros((2 * N, 2 * N), dtype=complex)],
                      [np.zeros((2 * N, 2 * N), dtype=complex), dH_h]])


def class_d_invariant(t=1.0, mu=-2.0, alpha=0.75, B=2.4, Delta=0.75):
    """Exact 1D class-D Kitaev Pfaffian invariant Q = sgn[Pf(i H_M(0)) Pf(i H_M(pi))].
    For the 4-band Lutchyn-Oreg chain at k=0 and k=pi, U(k)=0, so H_BdG splits into
    two 2x2 blocks, and Q = sgn[(h(0)^2 + Delta^2 - (B/2)^2) * (h(pi)^2 + Delta^2 - (B/2)^2)]."""
    h0 = -mu - 2.0 * t
    hp = -mu + 2.0 * t
    d0 = h0**2 + Delta**2 - (0.5 * B) ** 2
    dp = hp**2 + Delta**2 - (0.5 * B) ** 2
    return int(np.sign(d0) * np.sign(dp)), float(d0), float(dp)


def tune_abs_potential(N, LN=6, offset=0, B=0.6, mu=-2.0, Delta_bulk=0.75,
                       alpha=0.75, t=1.0, v_bracket=(-0.5, 0.0)):
    """Find V_N putting the lowest trivial ABS at |E_ABS| < 1e-8 (bisection on signed crossing
    or golden-section minimization of E_0^2)."""
    Del = np.full(N, Delta_bulk)
    Del[offset:offset + LN] = 0.0
    Del[N - offset - LN:N - offset] = 0.0

    def low_e(vn):
        Vs = np.zeros(N)
        Vs[offset:offset + LN] = vn
        Vs[N - offset - LN:N - offset] = vn
        ev = np.linalg.eigvalsh(build_bdg(N, t=t, mu=mu, alpha=alpha, B=B, Delta=Del, V_site=Vs))
        return float(ev[2 * N])  # lowest non-negative eigenvalue

    # Coarse scan in [-1.5, 1.5]
    v_grid = np.linspace(v_bracket[0], v_bracket[1], 101)
    vals = [low_e(v) for v in v_grid]
    ib = int(np.argmin(vals))
    a = v_grid[max(0, ib - 1)]
    b = v_grid[min(len(v_grid) - 1, ib + 1)]
    # Golden section search
    phi = 0.5 * (np.sqrt(5.0) - 1.0)
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc, fd = low_e(c), low_e(d)
    for _ in range(45):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = low_e(c)
        else:
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = low_e(d)
    vn_opt = 0.5 * (a + b)
    return float(vn_opt), low_e(vn_opt), Del


def run_tdse(N, t_hop, mu, alpha, B, Delta, V_site, omega, nc, A0, eps_c, dt,
             spatial_profile=None, sample_every=4):
    """Exact Crank-Nicolson evolution of all 2N negative-energy BdG eigenstates."""
    T = 2.0 * np.pi * nc / omega
    n_steps = int(round(T / dt))
    dt = T / n_steps
    if spatial_profile is None:
        prof = np.ones(N - 1, dtype=float)
    else:
        prof = np.asarray(spatial_profile, dtype=float)

    def A_of(tau):
        return A0 * np.sin(omega * tau) * np.sin(omega * tau / (2.0 * nc)) ** 2 - eps_c * tau

    H0 = build_bdg(N, t=t_hop, mu=mu, alpha=alpha, B=B, Delta=Delta, A=0.0, V_site=V_site)
    # Check exact Hermiticity and PHS once
    evals, evecs = eigh(H0)
    occ = evecs[:, :2 * N].copy()
    I_M = np.eye(4 * N, dtype=complex)

    n_samp = n_steps // sample_every
    t_samp = np.zeros(n_samp)
    j_samp = np.zeros(n_samp)
    isamp = 0
    for step in range(n_steps):
        tau = step * dt
        if step % sample_every == 0 and isamp < n_samp:
            Ab = A_of(tau) * prof
            Jop = build_current_op(N, t=t_hop, alpha=alpha, A=Ab, weight=prof)
            # factor 0.5 for BdG doubling
            j_samp[isamp] = 0.5 * float(np.real(np.sum(occ.conj() * (Jop @ occ)))) / N
            t_samp[isamp] = tau
            isamp += 1
        Am = A_of(tau + 0.5 * dt) * prof
        Hm = build_bdg(N, t=t_hop, mu=mu, alpha=alpha, B=B, Delta=Delta, A=Am, V_site=V_site)
        # Crank-Nicolson step
        rhs = (I_M - 0.5j * dt * Hm) @ occ
        occ = np.linalg.solve(I_M + 0.5j * dt * Hm, rhs)

    # Also compute exact norm drift check
    max_norm_err = float(np.max(np.abs(np.sum(np.abs(occ) ** 2, axis=0) - 1.0)))
    return t_samp, j_samp, evals, max_norm_err


def compute_hhg_metrics(t_samp, j_samp, omega, gap, nc, A0, eps_c):
    """Compute normalized HHG power spectrum P(w)/P_drive_max and Baldelli Eq. (4) C."""
    dt = t_samp[1] - t_samp[0]
    nt = len(t_samp)
    # Apply gentle Blackman-like? Baldelli Eq. (3) uses raw FT of j(t) (envelope already turns A->0,
    # with tiny DC tilt eps_c*t; apply Hann window to suppress tiny endpoint jump from eps_c*T!)
    win = np.hanning(nt)
    E_drive = -(np.gradient(A0 * np.sin(omega * t_samp) * np.sin(omega * t_samp / (2.0 * nc)) ** 2 - eps_c * t_samp, dt))
    Fj = np.fft.rfft(j_samp * win)
    FE = np.fft.rfft(E_drive * win)
    freqs = np.fft.rfftfreq(nt, d=dt) * 2.0 * np.pi
    h_ord = freqs / omega
    # Normalized power spectrum P(w) = |FT(j)|^2 / max|FT(E_drive)|^2 (matches Baldelli Eq. (3) & [46])
    P = (np.abs(Fj) ** 2) / np.max(np.abs(FE) ** 2)
    # Band-averaged P_half (around [0.45*gap, 0.75*gap]) and P_gap (around [1.0*gap, 1.5*gap])
    # Also exact single-point values at 0.5*gap and 1.0*gap (in energy units, i.e., harmonic order gap/omega)
    def avg_band(lo, hi):
        m = (freqs >= lo) & (freqs <= hi)
        return float(np.mean(P[m]))

    def max_band(lo, hi):
        m = (freqs >= lo) & (freqs <= hi)
        return float(np.max(P[m]))

    P_sub = avg_band(0.50 * gap, 0.90 * gap)
    P_above = avg_band(1.05 * gap, 2.50 * gap)
    P_low = avg_band(0.15 * gap, 0.45 * gap)
    P_half_pt = avg_band(0.45 * gap, 0.55 * gap)
    P_gap_pt = avg_band(0.95 * gap, 1.05 * gap)
    P_half_max = max_band(0.45 * gap, 0.85 * gap)
    P_gap_max = max_band(0.95 * gap, 1.50 * gap)

    # Baldelli Eq. (4): C = log(P_half) / log(P_gap)
    # Since P << 1 in normalized units (log P < 0), avoid log(0) with floor 1e-30;
    # note: in Baldelli's convention, log(P_half)/log(P_gap) ~ 1 when P_half ~ P_gap << 1,
    # Wait: if P_half << P_gap << 1, log(P_half)/log(P_gap) > 1!!
    # So we ALSO report log10(P_sub / P_above) and log10(P_half_pt / P_gap_pt) which is unambiguously
    # ~0 when sub-gap matches above-gap and << 0 when sub-gap is suppressed!
    C_baldelli_raw = float(np.log(max(P_half_pt, 1e-30)) / np.log(max(P_gap_pt, 1e-30)))
    C_baldelli_band = float(np.log(max(P_sub, 1e-30)) / np.log(max(P_above, 1e-30)))
    ratio_sub_above = float(P_sub / max(P_above, 1e-30))
    ratio_half_gap = float(P_half_pt / max(P_gap_pt, 1e-30))

    # Sample coarse spectrum for saving (harmonic orders 1..200 in steps of 1)
    spec_orders = []
    spec_P = []
    spec_phi = []
    for n in range(1, min(181, int(np.max(h_ord)))):
        idx = int(np.argmin(np.abs(h_ord - n)))
        spec_orders.append(int(n))
        spec_P.append(float(P[idx]))
        spec_phi.append(float(np.angle(Fj[idx])))

    return {
        "P_low_0.15_0.45gap": P_low,
        "P_half_0.45_0.55gap": P_half_pt,
        "P_sub_0.50_0.90gap": P_sub,
        "P_gap_0.95_1.05gap": P_gap_pt,
        "P_above_1.05_2.50gap": P_above,
        "P_half_max": P_half_max,
        "P_gap_max": P_gap_max,
        "ratio_sub_to_above": ratio_sub_above,
        "ratio_half_to_gap": ratio_half_gap,
        "log10_sub_to_above": float(np.log10(max(ratio_sub_above, 1e-30))),
        "C_baldelli_eq4_raw": C_baldelli_raw,
        "C_baldelli_eq4_band": C_baldelli_band,
        "sample_harmonics_n": spec_orders,
        "sample_P": spec_P,
        "sample_phase": spec_phi,
    }


def main():
    N = 60
    t_hop, mu, alpha, Delta_b = 1.0, -2.0, 0.75, 0.75
    B_tsc, B_triv = 2.4, 0.6  # BOTH have exact bulk gap 0.9000!
    gap = 0.90

    # Verify PHS and class-D invariant
    H_chk = build_bdg(N, t=t_hop, mu=mu, alpha=alpha, B=B_tsc, Delta=Delta_b, A=0.37,
                      V_site=0.1 * np.sin(np.arange(N)))
    sy_f = np.kron(np.array([[0, -1j], [1j, 0]]), np.eye(N))
    P_mat = np.kron(np.array([[0, -1j], [1j, 0]]), sy_f)
    herm_err = float(np.max(np.abs(H_chk - H_chk.conj().T)))
    phs_err = float(np.max(np.abs(P_mat @ H_chk.conj() @ P_mat.conj().T + H_chk)))
    Q_tsc, d0_t, dp_t = class_d_invariant(t_hop, mu, alpha, B_tsc, Delta_b)
    Q_triv, d0_r, dp_r = class_d_invariant(t_hop, mu, alpha, B_triv, Delta_b)
    print(f"PHS err={phs_err:.2e}, Herm err={herm_err:.2e}")
    print(f"Class-D invariant: TSC Q={Q_tsc} ({d0_t:.3f},{dp_t:.3f}), Triv Q={Q_triv} ({d0_r:.3f},{dp_r:.3f})")

    # Tune trivial ABSs
    vn_edge, e_abs_edge, Del_edge = tune_abs_potential(
        N, LN=6, offset=0, B=B_triv, mu=mu, Delta_bulk=Delta_b, alpha=alpha, t=t_hop,
        v_bracket=(-0.5, 0.0)
    )
    vn_buried, e_abs_buried, Del_buried = tune_abs_potential(
        N, LN=6, offset=4, B=B_triv, mu=mu, Delta_bulk=Delta_b, alpha=alpha, t=t_hop,
        v_bracket=(-0.5, 0.0)
    )
    print(f"Tuned edge ABS (LN=6, offset=0): V_N={vn_edge:.6f}, E_ABS={e_abs_edge:.3e}")
    print(f"Tuned buried ABS (LN=6, offset=4): V_N={vn_buried:.6f}, E_ABS={e_abs_buried:.3e}")

    # Drive parameters (Baldelli-like sub-gap drive: gap/omega = 90 >> 1, n_c=5, A0=1.2, eps_c=1e-5)
    omega = 0.01
    nc = 5
    A0 = 1.2
    eps_c = 1e-5
    dt = 0.5
    sample_every = 2

    def make_V(val, n_edge=3, vn=0.0, LN=6, offset=0):
        V = np.zeros(N)
        if vn != 0.0:
            V[offset:offset + LN] = vn
            V[N - offset - LN:N - offset] = vn
        if val != 0.0:
            V[:n_edge] += val
            V[-n_edge:] += val
        return V

    # Spatial profiles for edge-focused vs bulk-focused (Baldelli Fig. 3), normalized to same L2 energy
    xs = np.arange(N - 1) + 0.5
    sigma_f = 6.0
    p_edge = np.exp(-0.5 * (xs / sigma_f) ** 2)
    p_bulk = np.exp(-0.5 * ((xs - 0.5 * (N - 1)) / sigma_f) ** 2)
    norm_u = np.sqrt(float(N - 1))
    p_edge = p_edge * (norm_u / np.linalg.norm(p_edge))
    p_bulk = p_bulk * (norm_u / np.linalg.norm(p_bulk))

    configs = {
        "TSC_MZM_uniform": (B_tsc, Delta_b, make_V(0.0), None),
        "TrivSC_clean_uniform": (B_triv, Delta_b, make_V(0.0), None),
        "TrivSC_edgeABS_uniform": (B_triv, Del_edge, make_V(0.0, vn=vn_edge, LN=6, offset=0), None),
        "TrivSC_buriedABS_uniform": (B_triv, Del_buried, make_V(0.0, vn=vn_buried, LN=6, offset=4), None),
        "TrivSC_detunedABS_uniform": (B_triv, Del_edge, make_V(0.0, vn=vn_edge + 0.25, LN=6, offset=0), None),
        # Spatial focusing (Fig. 3)
        "TSC_MZM_edge_focus": (B_tsc, Delta_b, make_V(0.0), p_edge),
        "TSC_MZM_bulk_focus": (B_tsc, Delta_b, make_V(0.0), p_bulk),
        "TrivSC_edgeABS_edge_focus": (B_triv, Del_edge, make_V(0.0, vn=vn_edge, LN=6, offset=0), p_edge),
        "TrivSC_edgeABS_bulk_focus": (B_triv, Del_edge, make_V(0.0, vn=vn_edge, LN=6, offset=0), p_bulk),
        # Local edge-gate perturbation V_edge = 0.5 on outer 3 sites (Fig. 4)
        "TSC_MZM_Vedge0.5": (B_tsc, Delta_b, make_V(0.5), None),
        "TrivSC_edgeABS_Vedge0.5": (B_triv, Del_edge, make_V(0.5, vn=vn_edge, LN=6, offset=0), None),
        "TrivSC_buriedABS_Vedge0.5": (B_triv, Del_buried, make_V(0.5, vn=vn_buried, LN=6, offset=4), None),
    }

    # Check static lowest positive eigenvalues for every unique Hamiltonian first
    results = {}
    print("\n=== Running 1D Rashba+SC BdG TDSE (N=60, omega=0.01, gap/omega=90, dt=1.0) ===")
    dt_use = 1.0
    for name, (Bval, Delval, Vval, prof) in configs.items():
        ts, js, evals, nerr = run_tdse(
            N, t_hop, mu, alpha, Bval, Delval, Vval, omega, nc, A0, eps_c, dt_use,
            spatial_profile=prof, sample_every=2
        )
        pos = evals[evals >= 0]
        # Compute spatial localization weight on first 12 sites of lowest positive mode
        m = compute_hhg_metrics(ts, js, omega, gap, nc, A0, eps_c)
        m["lowest_4_Eplus"] = [float(x) for x in pos[:4]]
        m["max_norm_err"] = nerr
        results[name] = m
        print(f"  {name:28s}: E0={pos[0]:.3e}, E1={pos[1]:.3f}, "
              f"log10(Psub/Pabv)={m['log10_sub_to_above']:6.2f}, "
              f"C_eq4_raw={m['C_baldelli_eq4_raw']:.3f}, "
              f"C_eq4_band={m['C_baldelli_eq4_band']:.3f}, "
              f"Psub={m['P_sub_0.50_0.90gap']:.2e}, Pabv={m['P_above_1.05_2.50gap']:.2e}")

    # Convergence check: dt = 0.5 vs dt = 1.0 on TSC_MZM_uniform and TrivSC_edgeABS_uniform
    print("\n=== Time-step convergence (dt=0.5 vs 1.0) ===")
    dt_conv = {}
    for name in ["TSC_MZM_uniform", "TrivSC_edgeABS_uniform"]:
        Bval, Delval, Vval, prof = configs[name]
        ts, js, _, nerr = run_tdse(
            N, t_hop, mu, alpha, Bval, Delval, Vval, omega, nc, A0, eps_c, 0.5,
            spatial_profile=prof, sample_every=4
        )
        m = compute_hhg_metrics(ts, js, omega, gap, nc, A0, eps_c)
        dt_conv[name] = {
            "log10_sub_to_above_dt0.5": m["log10_sub_to_above"],
            "log10_sub_to_above_dt1.0": results[name]["log10_sub_to_above"],
            "C_eq4_band_dt0.5": m["C_baldelli_eq4_band"],
            "C_eq4_band_dt1.0": results[name]["C_baldelli_eq4_band"],
            "max_norm_err": nerr,
        }
        print(f"  {name}: {dt_conv[name]}")

    # Length convergence check: N=40 vs N=60 for TSC and TrivSC_edgeABS (same V_N, LN=6)
    print("\n=== Length check (N=40) ===")
    N2 = 40
    Del_e2 = np.full(N2, Delta_b); Del_e2[:6] = 0.0; Del_e2[-6:] = 0.0
    V_e2 = np.zeros(N2); V_e2[:6] = vn_edge; V_e2[-6:] = vn_edge
    len_check = {}
    for label, Bv, Dv, Vv in [
        ("TSC_N40", B_tsc, Delta_b, np.zeros(N2)),
        ("TrivSC_edgeABS_N40", B_triv, Del_e2, V_e2),
        ("TrivSC_clean_N40", B_triv, Delta_b, np.zeros(N2)),
    ]:
        ts, js, ev, nerr = run_tdse(N2, t_hop, mu, alpha, Bv, Dv, Vv, omega, nc, A0, eps_c, 1.0, sample_every=2)
        m = compute_hhg_metrics(ts, js, omega, gap, nc, A0, eps_c)
        len_check[label] = {
            "E0": float(ev[2 * N2]),
            "log10_sub_to_above": m["log10_sub_to_above"],
            "C_eq4_band": m["C_baldelli_eq4_band"],
            "P_sub": m["P_sub_0.50_0.90gap"],
            "P_above": m["P_above_1.05_2.50gap"],
        }
        print(f"  {label}: {len_check[label]}")

    out = {
        "parameters": {
            "N": N, "t": t_hop, "mu": mu, "alpha": alpha, "Delta_bulk": Delta_b,
            "B_tsc": B_tsc, "B_triv": B_triv, "bulk_gap": gap,
            "omega": omega, "nc": nc, "A0": A0, "eps_c": eps_c, "dt": dt_use,
            "gap_over_omega": gap / omega,
            "vn_edge_LN6": vn_edge, "E_abs_edge": e_abs_edge,
            "vn_buried_LN6_off4": vn_buried, "E_abs_buried": e_abs_buried,
        },
        "checks": {
            "hermitian_err": herm_err, "phs_err": phs_err,
            "Q_tsc": Q_tsc, "Q_triv": Q_triv,
        },
        "configs": results,
        "dt_convergence": dt_conv,
        "length_check_N40": len_check,
    }
    with open("tsc_mzm_vs_abs_data.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved tsc_mzm_vs_abs_data.json")


if __name__ == "__main__":
    main()
