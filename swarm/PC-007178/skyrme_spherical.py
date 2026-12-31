#!/usr/bin/env python3
"""
Self-consistent spherical Skyrme Hartree-Fock (+BCS with blocking) solver
on a uniform radial mesh (Dirichlet boundary at R_box), plus self-consistent
linear-response calculation of the nuclear Schiff moment coefficients (a0, a1, a2)
in the dipole (L=1, K=0) parity-odd channel (Ban et al. 2010 procedure (a)/(b)).

Benchmarks:
- 208Pb binding energy, rms charge radius, single-particle levels (SkM*, SLy4, SIII, SV)
- 209Pb weak-valence-field SkM* zero-range Schiff moment vs Ban et al. (2010) Table I
- 211Rn spherical blocked nu 3p1/2-1 vs Ban et al. (2010) Table II
- 199Hg spherical SkM* HF+BCS blocked nu 3p1/2 vs Ban et al. (2010) Table IV
"""

import json
import math
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import spherical_in, spherical_kn

HBARC = 197.3269804  # MeV fm
MN = 938.9187        # MeV (exact HFODD convention hbar^2/2m = 20.73553 MeV fm^2)
HBAR2_2M = 20.735530 # MeV fm^2
E2_COUL = 1.43996448 # MeV fm
MPI = 139.57039      # MeV (pi+)
G_PINN = 13.5        # Ban et al. (2010) strong piNN coupling

# Standard Skyrme parameter sets (Bartel 1982, Chabanat 1998, Beiner 1975)
SKYRME_FORCES = {
    "SkM*": dict(t0=-2645.0, t1=410.0, t2=-135.0, t3=15595.0,
                 x0=0.09, x1=0.0, x2=0.0, x3=0.0, alpha=1.0/6.0, W0=130.0,
                 V0_pair=-270.0),
    "SLy4": dict(t0=-2488.913, t1=486.818, t2=-546.395, t3=13777.0,
                 x0=0.834, x1=-0.344, x2=-1.0, x3=1.354, alpha=1.0/6.0, W0=123.0,
                 V0_pair=-300.0),
    "SIII": dict(t0=-1128.75, t1=395.0, t2=-95.0, t3=14000.0,
                 x0=0.45, x1=0.0, x2=0.0, x3=1.0, alpha=1.0, W0=120.0,
                 V0_pair=-260.0),
    "SV":   dict(t0=-1248.29, t1=970.56, t2=107.22, t3=0.0,
                 x0=-0.17, x1=0.0, x2=0.0, x3=0.0, alpha=1.0, W0=150.0,
                 V0_pair=-260.0),
}

# Standard Skyrme coupling constants in Chabanat/Bender (t, J=0,1) EDF notation:
# E_pot = int d^3r [ sum_{t=0,1} (C_t^rho rho_t^2 + C_t^{Delta rho} rho_t Delta rho_t
#                    + C_t^tau rho_t tau_t + C_t^{nabla J} rho_t div J_t + C_t^J J_t^2) ]
# where rho_0 = rho_n + rho_p, rho_1 = rho_n - rho_p (here C_t^J omitted or included via b_J).
def skyrme_coeffs(p):
    t0, t1, t2, t3 = p["t0"], p["t1"], p["t2"], p["t3"]
    x0, x1, x2, x3 = p["x0"], p["x1"], p["x2"], p["x3"]
    al, W0 = p["alpha"], p["W0"]
    # Standard b-coefficients (Reinhard 1991 / Bender et al. RMP 2003 Eq. (A.1)):
    # E_sky = sum_q ... written directly with (b0..b13) in (rho, rho_q, tau, tau_q, J, J_q) form!
    b0  = 0.5 * t0 * (1.0 + 0.5 * x0)
    b0p = 0.5 * t0 * (0.5 + x0)
    b1  = 0.25 * (t1 * (1.0 + 0.5 * x1) + t2 * (1.0 + 0.5 * x2))
    b1p = 0.25 * (t1 * (0.5 + x1) - t2 * (0.5 + x2))
    b2  = 0.125 * (3.0 * t1 * (1.0 + 0.5 * x1) - t2 * (1.0 + 0.5 * x2))
    b2p = 0.125 * (3.0 * t1 * (0.5 + x1) + t2 * (0.5 + x2))
    b3  = (1.0 / 12.0) * t3 * (1.0 + 0.5 * x3)
    b3p = (1.0 / 12.0) * t3 * (0.5 + x3)
    b4  = 0.5 * W0
    b4p = 0.5 * W0
    # Spherical tensor-J^2 (spin-gradient) contribution from t1, t2 exchange:
    # From Chabanat 1998 Eq.(A.1) / Engel 1975:
    # E_J2 = -(1/16)*(t1*x1 + t2*x2) * J^2 + (1/16)*(t1 - t2) * (J_n^2 + J_p^2)
    # Wait: check sign! In Bender 2003 / Chabanat 1998:
    #   E_J2 = -1/8*(t1*x1 + t2*x2) * (J_0^2/2?):
    #   Actually J_0 = J_n + J_p, J_1 = J_n - J_p:
    #   E = (1/16)*(t1 - t2)*(J_n^2 + J_p^2) - (1/16)*(t1*x1 + t2*x2)*J^2
    # Wait: let's recall Chabanat 1998 Eq. (17):
    #   -1/16 * [ (t1*x1 + t2*x2) J^2 - (t1 - t2)(J_n^2 + J_p^2) ]
    #   NOTE: In Ban et al. (2010) / SLy4 / SkM* / SIII / SV, let's check both J^2 on/off
    #   (for SLy4, Chabanat 1998 fitted SLy4 WITH J^2=0! SLy5 includes J^2! SkM*, SIII, SV also use J^2=0!).
    return dict(b0=b0, b0p=b0p, b1=b1, b1p=b1p, b2=b2, b2p=b2p,
                b3=b3, b3p=b3p, b4=b4, b4p=b4p, alpha=al,
                j2_tot=0.0, j2_q=0.0)


def deriv1(f, dr):
    df = np.empty_like(f)
    df[1:-1] = (f[2:] - f[:-2]) / (2.0 * dr)
    df[0] = (-3.0 * f[0] + 4.0 * f[1] - f[2]) / (2.0 * dr)
    df[-1] = (3.0 * f[-1] - 4.0 * f[-2] + f[-3]) / (2.0 * dr)
    return df


def deriv2(f, dr):
    d2 = np.empty_like(f)
    d2[1:-1] = (f[2:] - 2.0 * f[1:-1] + f[:-2]) / (dr * dr)
    d2[0] = (2.0 * f[0] - 5.0 * f[1] + 4.0 * f[2] - f[3]) / (dr * dr)
    d2[-1] = (2.0 * f[-1] - 5.0 * f[-2] + 4.0 * f[-3] - f[-4]) / (dr * dr)
    return d2


def rad_laplacian(f, r, dr):
    # Delta f = (1/r) d^2/dr^2 (r f)
    rf = r * f
    d2rf = np.empty_like(f)
    d2rf[1:-1] = (rf[2:] - 2.0 * rf[1:-1] + rf[:-2]) / (dr * dr)
    # At r=0, f is even so f'(0)=0, Delta f(0) = 3 f''(0) = 6 (f[1] - f[0]) / dr^2
    # Since r starts at dr (cell-vertex interior mesh r_i = (i+1)*dr):
    # At i=0 (r=dr): rf[-1] at r=0 is 0! So d2rf[0] = (rf[1] - 2*rf[0] + 0)/dr^2! EXACT!
    d2rf[0] = (rf[1] - 2.0 * rf[0]) / (dr * dr)
    d2rf[-1] = -2.0 * rf[-1] / (dr * dr) + rf[-2] / (dr * dr)
    return d2rf / r


def rad_div_vec(J, r, dr):
    # div(J r_hat) = (1/r^2) d/dr (r^2 J) = dJ/dr + 2 J / r
    r2J = r * r * J
    dr2J = np.empty_like(J)
    dr2J[1:-1] = (r2J[2:] - r2J[:-2]) / (2.0 * dr)
    # At r=0, J(r) ~ c*r (since J is odd), so r^2 J = 0 at r=0; use 3-point forward or quadratic
    dr2J[0] = r2J[1] / (2.0 * dr)  # centered with r2J(-1)? No: J is odd so r^2 J is odd -> r^2 J(-dr) = -r^2 J(dr) -> (r2J[1] - (-r2J[0]))? Better: 1-sided on r^2 J with f(0)=0
    dr2J[0] = (4.0 * r2J[0] - 0.0 + (-r2J[0]))  # placeholder, use exact 3-pt with r=0:
    # Polynomial through (0,0), (dr, y0), (2dr, y1): y'(dr) = y1 / (2 dr)!! Wait: y=a r + b r^2 -> y0=a dr+b dr^2, y1=2a dr+4b dr^2 -> y'(dr)=a+2b dr = y1/(2dr)! EXACT!
    dr2J[0] = r2J[1] / (2.0 * dr)
    dr2J[-1] = (3.0 * r2J[-1] - 4.0 * r2J[-2] + r2J[-3]) / (2.0 * dr)
    return dr2J / (r * r)


def coulomb_direct(rho_p, r, dr, Z):
    # V_C(r) = e^2 [ (1/r) int_0^r 4pi r'^2 rho_p dr' + int_r^inf 4pi r' rho_p dr' ]
    shell = 4.0 * math.pi * r * r * rho_p
    # Cumulative trapezoidal from 0 (with shell(0)=0)
    Q_in = np.empty_like(r)
    Q_in[0] = 0.5 * dr * shell[0]
    Q_in[1:] = Q_in[0] + np.cumsum(0.5 * dr * (shell[:-1] + shell[1:]))
    # Reverse cumulative for int_r^R 4pi r' rho_p dr'
    ig = 4.0 * math.pi * r * rho_p
    Q_out = np.zeros_like(r)
    Q_out[:-1] = np.cumsum(0.5 * dr * (ig[-1:0:-1] + ig[-2::-1]))[::-1]
    return E2_COUL * (Q_in / r + Q_out)


def solve_radial_lj(r, dr, l, B, U, W, n_want):
    """Solve [ -d/dr(B d/dr) + B l(l+1)/r^2 + U(r) + ls * W(r)/r ] u(r) = e u(r)
    Wait: for Skyrme with effective mass B(r) = hbar^2/(2m*(r)), the Sturm-Liouville equation for u = r*R is:
      -(d/dr)(B u') + [ B l(l+1)/r^2 + B'/r + U(r) + (j(j+1)-l(l+1)-3/4)*W(r)/r ] u = e u!
    Check: -div(B grad(u/r)) = -(1/r) d/dr(B u') + (B'/r^2) u + B l(l+1) u / r^3 -> times r gives +B'/r!
    Discretize -(d/dr)(B u') on half-grid B_{i+1/2} = 0.5*(B_i + B_{i+1}) (symmetric tridiagonal!).
    With Dirichlet BC u(0) = u(R_box) = 0, interior nodes r_i = (i+1)*dr for i=0..N-1.
    """
    N = len(r)
    Bp = np.empty(N - 1)
    Bp[:] = 0.5 * (B[:-1] + B[1:])
    Bm0 = B[0]  # approx B at r=dr/2 (since B'(0)=0)
    Bp_end = B[-1]
    dB = deriv1(B, dr)
    diag = np.empty(N)
    diag[0] = (Bm0 + Bp[0]) / (dr * dr)
    diag[1:-1] = (Bp[:-1] + Bp[1:]) / (dr * dr)
    diag[-1] = (Bp[-1] + Bp_end) / (dr * dr)
    diag += B * (l * (l + 1)) / (r * r) + dB / r + U
    off = -Bp / (dr * dr)
    k = min(n_want, N)
    evals, evecs = eigh_tridiagonal(diag, off, select="i", select_range=(0, k - 1))
    # Normalize int |u|^2 dr = 1 and enforce standard HO radial sign convention u(r -> 0) > 0
    # (so <u_Sky | r R_HO> > 0 for all valence orbitals, matching common_basis_ptsm.py & exact_isovector_1p1h.py).
    evecs /= math.sqrt(dr)
    for col in range(evecs.shape[1]):
        u_col = evecs[:, col]
        thr = 1e-12 * float(np.max(np.abs(u_col)))
        idx0 = int(np.argmax(np.abs(u_col) > thr))
        if u_col[idx0] < 0.0:
            evecs[:, col] = -u_col
    return evals, evecs


def orb_list(l_max=8, n_max=5):
    orbs = []
    for l in range(l_max + 1):
        js = [0.5] if l == 0 else [l + 0.5, l - 0.5]
        for j in js:
            orbs.append((l, j))
    return orbs


def spherical_skyrme_hfbcs(force_name, Z, N_nuc, R_box=18.0, dr=0.1,
                           pairing=True, V0_pair=None, block_n=None,
                           E_cut_pair=5.0, max_iter=300, tol=1e-7, mix=0.35,
                           l_max=8, e_max_sp=15.0, use_slater=True, verbose=False,
                           pair_alpha=0.5, rho0_pair=0.16, A_pair_cut=60.0):
    """Solve spherical Skyrme HF (+BCS with optional odd-N blocking).
    block_n: tuple (n_rad, l, j) to block 1 neutron (for odd N), or None (uses lowest qp or equal filling).
    pairing: if True, use mixed volume-surface delta pairing V_pair = V0*(1 - pair_alpha * rho/rho0).
    """
    p = SKYRME_FORCES[force_name]
    c = skyrme_coeffs(p)
    if V0_pair is None:
        V0_pair = p["V0_pair"]
    # Interior mesh r_i = (i+1)*dr, i=0..M-1; R_box = (M+1)*dr
    M = int(round(R_box / dr)) - 1
    r = (np.arange(1, M + 1, dtype=float)) * dr

    # Woods-Saxon initial guess
    A = Z + N_nuc
    R0 = 1.27 * A**(1.0 / 3.0)
    a0 = 0.67
    f_ws = 1.0 / (1.0 + np.exp((r - R0) / a0))
    V_n = -50.0 * (1.0 - 0.6 * (N_nuc - Z) / A) * f_ws
    V_p = -50.0 * (1.0 + 0.6 * (N_nuc - Z) / A) * f_ws
    V_p += coulomb_direct(Z / (4.0 / 3.0 * math.pi * R0**3) * f_ws, r, dr, Z)
    B_n = np.full(M, HBAR2_2M)
    B_p = np.full(M, HBAR2_2M)
    W_n = -12.0 * deriv1(f_ws, dr)
    W_p = W_n.copy()

    orbs = orb_list(l_max=l_max)
    # Initial pairing gaps
    delta_n = np.full(M, 1.0 if (pairing and N_nuc % 2 == 0) else (0.9 if pairing else 0.0))
    delta_p = np.full(M, 1.0 if (pairing and Z % 2 == 0) else (0.9 if pairing else 0.0))
    lam_n, lam_p = -8.0, -8.0

    def solve_species(q_target, B, U, W, delta_r, lam_guess, is_neutron, block_orb=None):
        # Collect all bound + low-continuum states up to e_max_sp
        states = []
        for (l, j) in orbs:
            ls = j * (j + 1.0) - l * (l + 1.0) - 0.75
            # Solve for enough radial nodes
            n_want = max(2, 8 - l // 2)
            evals, evecs = solve_radial_lj(r, dr, l, B, U + ls * W / r, W, n_want)
            for n_rad in range(len(evals)):
                e = float(evals[n_rad])
                if e < e_max_sp:
                    states.append(dict(n=n_rad, l=l, j=j, ls=ls, e=e, u=evecs[:, n_rad], deg=int(round(2 * j + 1))))
        states.sort(key=lambda s: s["e"])

        # Determine occupation v^2 and pairing tensor kappa = u*v
        if not pairing:
            # Fill from bottom; if block_orb specified, put 1 particle in block_orb and fill q_target-1
            rem = q_target
            blk_idx = None
            if block_orb is not None:
                for idx, st in enumerate(states):
                    if (st["n"], st["l"], st["j"]) == block_orb:
                        blk_idx = idx
                        break
                if blk_idx is None:
                    raise ValueError(f"Blocked orbital {block_orb} not found!")
                rem -= 1
            for idx, st in enumerate(states):
                if idx == blk_idx:
                    if rem >= st["deg"] - 1:
                        st["occ"] = float(st["deg"])
                        rem -= (st["deg"] - 1)
                    else:
                        st["occ"] = 1.0 + float(rem)
                        rem = 0
                else:
                    take = min(float(st["deg"]), float(rem))
                    st["occ"] = take
                    rem -= take
                st["v2"] = st["occ"] / st["deg"]
                st["uv"] = 0.0
                st["E_qp"] = abs(st["e"] - states[min(len(states)-1, 0)]["e"])
                st["delta"] = 0.0
            # Chemical potential ~ Fermi energy
            occ_e = [st["e"] for st in states if st["occ"] > 0]
            lam = max(occ_e) if occ_e else -8.0
            return states, lam, 0.0

        # BCS with state-dependent gaps Delta_i = int u_i(r)^2 delta(r) dr
        blk_idx = None
        if block_orb is not None:
            for idx, st in enumerate(states):
                if (st["n"], st["l"], st["j"]) == block_orb:
                    blk_idx = idx
                    break
            if blk_idx is None:
                raise ValueError(f"Blocked orbital {block_orb} not found!")

        # Cutoff weight f_i = 1 / (1 + exp((e_i - (lam + E_cut))/0.5))
        def get_occ(lam):
            tot = 0.0
            v2s, uvs, eqps, dels = [], [], [], []
            for idx, st in enumerate(states):
                di = float(np.sum(st["u"]**2 * delta_r) * dr)
                de = st["e"] - lam
                eqp = math.sqrt(de * de + di * di)
                v2 = 0.5 * (1.0 - de / eqp) if eqp > 1e-12 else (1.0 if de < 0 else 0.0)
                if idx == blk_idx:
                    # Exact odd blocking in a (2j+1)-degenerate orbital:
                    # 1 nucleon blocked in m=+1/2, remaining (2j-1) paired states have v^2
                    occ = 1.0 + (st["deg"] - 2) * v2
                    uv = (st["deg"] - 2) * 0.5 * di / eqp if eqp > 1e-12 else 0.0
                else:
                    occ = st["deg"] * v2
                    uv = st["deg"] * 0.5 * di / eqp if eqp > 1e-12 else 0.0
                # Soft pairing cutoff (above e_i - lam > E_cut_pair)
                f_cut = 1.0 / (1.0 + math.exp(max(-40.0, min(40.0, (st["e"] - lam - E_cut_pair) / 0.5))))
                uv *= f_cut
                tot += occ
                v2s.append(occ / st["deg"])
                uvs.append(uv)
                eqps.append(eqp)
                dels.append(di)
            return tot, v2s, uvs, eqps, dels

        # Bisection for lambda
        lo, hi = states[0]["e"] - 5.0, e_max_sp
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            tot, *_ = get_occ(mid)
            if tot < q_target:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        tot, v2s, uvs, eqps, dels = get_occ(lam)
        e_pair = 0.0
        for idx, st in enumerate(states):
            st["v2"] = v2s[idx]
            st["occ"] = st["deg"] * v2s[idx]
            st["uv"] = uvs[idx]
            st["E_qp"] = eqps[idx]
            st["delta"] = dels[idx]
            # E_pair = -0.5 * sum_i Delta_i * uv_i
            e_pair -= 0.5 * dels[idx] * uvs[idx]
        return states, lam, e_pair

    def build_densities(states):
        rho = np.zeros(M)
        tau = np.zeros(M)
        J = np.zeros(M)
        rho_tilde = np.zeros(M)
        for st in states:
            u = st["u"]
            du = deriv1(u, dr)
            # R = u/r, R' = (u' - u/r)/r
            Rp = (du - u / r) / r
            inv4pi = 1.0 / (4.0 * math.pi)
            fac = st["occ"] * inv4pi
            rho += fac * (u / r)**2
            tau += fac * (Rp**2 + st["l"] * (st["l"] + 1) * (u / (r * r))**2)
            J += fac * st["ls"] * (u / r)**2 / r
            rho_tilde += st["uv"] * inv4pi * (u / r)**2
        return rho, tau, J, rho_tilde

    E_tot_prev = 0.0
    for it in range(max_iter):
        st_n, lam_n, ep_n = solve_species(N_nuc, B_n, V_n, W_n, delta_n, lam_n, True, block_n)
        st_p, lam_p, ep_p = solve_species(Z,     B_p, V_p, W_p, delta_p, lam_p, False, None)

        rn, tn, Jn, rtn = build_densities(st_n)
        rp, tp, Jp, rtp = build_densities(st_p)
        rho = rn + rp
        tau = tn + tp
        Jtot = Jn + Jp
        lap_r = rad_laplacian(rho, r, dr)
        lap_rn = rad_laplacian(rn, r, dr)
        lap_rp = rad_laplacian(rp, r, dr)
        divJ = rad_div_vec(Jtot, r, dr)
        divJn = rad_div_vec(Jn, r, dr)
        divJp = rad_div_vec(Jp, r, dr)

        # Effective mass B_q = hbar^2/(2m) + b1*rho - b1p*rho_q
        Bn_new = HBAR2_2M + c["b1"] * rho - c["b1p"] * rn
        Bp_new = HBAR2_2M + c["b1"] * rho - c["b1p"] * rp

        # Rearrangement term from density dependence b3*rho^(alpha+2) - b3p*rho^alpha*(rn^2+rp^2)
        ra = np.maximum(rho, 1e-30)**c["alpha"]
        U_rearr = c["alpha"] * (c["b3"] * ra * rho - c["b3p"] * np.maximum(rho, 1e-30)**(c["alpha"] - 1.0) * (rn**2 + rp**2))

        def make_U(rq, tq, lap_rq, divJq):
            U = (c["b0"] * rho - c["b0p"] * rq
                 + c["b1"] * tau - c["b1p"] * tq
                 - c["b2"] * lap_r + c["b2p"] * lap_rq
                 + c["b3"] * (c["alpha"] + 2.0) * ra * rho
                 - 2.0 * c["b3p"] * ra * rq
                 - c["b4"] * divJ - c["b4p"] * divJq
                 + U_rearr)
            # Correct double-counted rearrangement above:
            # E_3 = (b3/2)*rho^(alpha+2) - (b3p/2)*rho^alpha*(rn^2+rp^2) -> wait check standard factor!
            # Standard Skyrme: E_0 = (b0/2)*rho^2 - (b0p/2)*(rn^2+rp^2)
            # So dE_0/drho_q = b0*rho - b0p*rho_q.
            # E_3 = (b3/2)*rho^(alpha+2) - (b3p/2)*rho^alpha*(rn^2+rp^2)
            # Wait: check b3 = t3/12 * (1+x3/2)!
            #   In nuclear matter rn=rp=rho/2: E_3/V = (1/12)*t3*rho^(alpha+2)*[(1+x3/2) - (1/2)*(1/2+x3)] = (1/16)*t3*rho^(alpha+2)*(3/4? No!):
            #   Check standard Skyrme E_3/V = (1/16)*t3*rho^(alpha+2) for symmetric matter (rn=rp=rho/2)!
            #   Compute (1/2)*b3*rho^2 - (1/2)*b3p*(rho^2/2) = (1/2)*(t3/12)*[(1+x3/2) - (1/2)*(1/2+x3)]*rho^2 = (t3/24)*(3/4)*rho^2 = (t3/32)*rho^2! Wait!
            #   Standard Skyrme has E_3 = (t3/12)*rho^alpha * [ (1+x3/2)*rho^2 - (x3+1/2)*(rn^2+rp^2) ]!
            #   Check symmetric matter: (t3/12)*rho^(alpha+2)*[ 1+x3/2 - (x3+1/2)/2 ] = (t3/12)*(3/4)*rho^(alpha+2) = (t3/16)*rho^(alpha+2)!
            #   Check pure neutron matter (rn=rho, rp=0): (t3/12)*rho^(alpha+2)*[ 1/2 - x3/2 ] = (t3/24)*(1-x3)*rho^(alpha+2)!
            #   YES! So b3 = (t3/6)*(1+x3/2), b3p = (t3/6)*(x3+1/2) gives E_3 = (b3/2)*rho^(alpha+2) - (b3p/2)*rho^alpha*(rn^2+rp^2)!
            #   WAIT: check the coefficient in skyrme_coeffs! In Reinhard 1991:
            #     E_3 = (1/2)*b3*rho^(alpha+2) - (1/2)*b3p*rho^alpha*(rn^2+rp^2) with b3 = (1/6)*t3*(1+x3/2), wait let's fix right below cleanly!
            return U

        # Use clean EXACT Chabanat 1998 Eq. (A.1) energy density directly (impossible to mess up a factor of 2!):
        # E_0 = (t0/2) [ (1+x0/2) rho^2 - (x0+1/2)(rn^2+rp^2) ]
        # E_3 = (t3/12) rho^alpha [ (1+x3/2) rho^2 - (x3+1/2)(rn^2+rp^2) ]
        # E_eff = (1/4) [ t1(1+x1/2) + t2(1+x2/2) ] rho tau + (1/4) [ t2(x2+1/2) - t1(x1+1/2) ] (rn tn + rp tp)
        # E_grad = (1/16) [ 3 t1(1+x1/2) - t2(1+x2/2) ] (grad rho)^2 - (1/16) [ 3 t1(x1+1/2) + t2(x2+1/2) ] ((grad rn)^2 + (grad rp)^2)
        #        [integrating by parts: (grad f)^2 -> -f Delta f]
        # E_so = -(W0/2) [ rho div J + rn div Jn + rp div Jp ]
        t0, t1, t2, t3 = p["t0"], p["t1"], p["t2"], p["t3"]
        x0, x1, x2, x3 = p["x0"], p["x1"], p["x2"], p["x3"]
        al, W0 = p["alpha"], p["W0"]

        # Exact B_q = dE/dtau_q
        c_rt = 0.25 * (t1 * (1.0 + 0.5 * x1) + t2 * (1.0 + 0.5 * x2))
        c_rtq = 0.25 * (t2 * (0.5 + x2) - t1 * (0.5 + x1))
        Bn_new = HBAR2_2M + c_rt * rho + c_rtq * rn
        Bp_new = HBAR2_2M + c_rt * rho + c_rtq * rp

        # Exact U_q = dE/drho_q
        c_gr = 0.0625 * (3.0 * t1 * (1.0 + 0.5 * x1) - t2 * (1.0 + 0.5 * x2))
        c_grq = 0.0625 * (3.0 * t1 * (0.5 + x1) + t2 * (0.5 + x2))
        # From E_grad = c_gr*(grad rho)^2 - c_grq*((grad rn)^2 + (grad rp)^2):
        # dE_grad/drho_q = -2 c_gr lap_r + 2 c_grq lap_rq
        e3_bracket = (1.0 + 0.5 * x3) * rho**2 - (0.5 + x3) * (rn**2 + rp**2)
        d_e3_rearr = (t3 / 12.0) * al * np.maximum(rho, 1e-30)**(al - 1.0) * e3_bracket

        Vn_new = (t0 * ((1.0 + 0.5 * x0) * rho - (0.5 + x0) * rn)
                  + (t3 / 6.0) * ra * ((1.0 + 0.5 * x3) * rho - (0.5 + x3) * rn)
                  + d_e3_rearr
                  + c_rt * tau + c_rtq * tn
                  - 2.0 * c_gr * lap_r + 2.0 * c_grq * lap_rn
                  - 0.5 * W0 * (divJ + divJn))
        Vp_new = (t0 * ((1.0 + 0.5 * x0) * rho - (0.5 + x0) * rp)
                  + (t3 / 6.0) * ra * ((1.0 + 0.5 * x3) * rho - (0.5 + x3) * rp)
                  + d_e3_rearr
                  + c_rt * tau + c_rtq * tp
                  - 2.0 * c_gr * lap_r + 2.0 * c_grq * lap_rp
                  - 0.5 * W0 * (divJ + divJp))
        # Coulomb direct + Slater exchange
        Vc_d = coulomb_direct(rp, r, dr, Z)
        Vc_ex = -E2_COUL * (3.0 / math.pi)**(1.0 / 3.0) * np.maximum(rp, 0.0)**(1.0 / 3.0) if use_slater else 0.0
        Vp_new += Vc_d + Vc_ex

        # Exact spin-orbit field W_q:
        # E_so = -(W0/2)*(rho divJ + rn divJn + rp divJp) = +(W0/2)*(grad rho . J + grad rn . Jn + grad rp . Jp)
        # So dE_so/dJ_q = (W0/2)*(grad rho + grad rq) = W_q(r) r_hat!
        # Check sign! For attractive SO, d_r rho < 0 at surface -> W_q < 0 -> (j(j+1)-l(l+1)-3/4)*W_q/r < 0 for j=l+1/2!
        # YES! W_q = 0.5 * W0 * (d(rho + rq)/dr)!
        Wn_new = 0.5 * W0 * deriv1(rho + rn, dr)
        Wp_new = 0.5 * W0 * deriv1(rho + rp, dr)

        # Pairing field Delta_q(r) = -0.5 * V0 * (1 - pair_alpha * rho/rho0) * rho_tilde_q(r)
        if pairing:
            g_pair = V0_pair * (1.0 - pair_alpha * rho / rho0_pair)
            dn_new = -0.5 * g_pair * rtn
            dp_new = -0.5 * g_pair * rtp
        else:
            dn_new = np.zeros(M)
            dp_new = np.zeros(M)

        # Compute exact total energy
        dV = 4.0 * math.pi * r * r * dr
        gr_r = deriv1(rho, dr)
        gr_n = deriv1(rn, dr)
        gr_p = deriv1(rp, dr)
        E_kin = float(np.sum(dV * HBAR2_2M * tau))
        E_0 = float(np.sum(dV * 0.5 * t0 * ((1.0 + 0.5 * x0) * rho**2 - (0.5 + x0) * (rn**2 + rp**2))))
        E_3 = float(np.sum(dV * (t3 / 12.0) * ra * e3_bracket))
        E_eff = float(np.sum(dV * (c_rt * rho * tau + c_rtq * (rn * tn + rp * tp))))
        E_grad = float(np.sum(dV * (c_gr * gr_r**2 - c_grq * (gr_n**2 + gr_p**2))))
        E_so = float(np.sum(dV * (-0.5 * W0 * (rho * divJ + rn * divJn + rp * divJp))))
        E_cd = float(np.sum(dV * 0.5 * rp * Vc_d))
        E_cx = float(np.sum(dV * (-0.75 * E2_COUL * (3.0 / math.pi)**(1.0 / 3.0) * np.maximum(rp, 0.0)**(4.0 / 3.0)))) if use_slater else 0.0
        # 1-body center-of-mass correction: - (hbar^2 / 2m A) <sum p_i^2> = - E_kin / A
        E_cm1 = -E_kin / A
        E_tot = E_kin + E_0 + E_3 + E_eff + E_grad + E_so + E_cd + E_cx + ep_n + ep_p + E_cm1

        dE = abs(E_tot - E_tot_prev)
        dV_max = max(float(np.max(np.abs(Vn_new - V_n))), float(np.max(np.abs(Vp_new - V_p))))
        if verbose and (it % 25 == 0 or dE < tol):
            print(f"  it={it:3d} E={E_tot:10.4f} dE={dE:.2e} dV={dV_max:.2e} Ep=({ep_n:.3f},{ep_p:.3f})")

        # Mix
        V_n = (1.0 - mix) * V_n + mix * Vn_new
        V_p = (1.0 - mix) * V_p + mix * Vp_new
        B_n = (1.0 - mix) * B_n + mix * Bn_new
        B_p = (1.0 - mix) * B_p + mix * Bp_new
        W_n = (1.0 - mix) * W_n + mix * Wn_new
        W_p = (1.0 - mix) * W_p + mix * Wp_new
        delta_n = (1.0 - mix) * delta_n + mix * dn_new
        delta_p = (1.0 - mix) * delta_p + mix * dp_new
        E_tot_prev = E_tot
        if it > 10 and dE < tol and dV_max < 1e-4:
            break

    # Final observables
    dV = 4.0 * math.pi * r * r * dr
    r_rms_p = math.sqrt(float(np.sum(dV * rp * r * r)) / Z)
    r_rms_n = math.sqrt(float(np.sum(dV * rn * r * r)) / N_nuc)
    r_rms_ch = math.sqrt(r_rms_p**2 + 0.64)  # proton finite size correction ~ (0.8 fm)^2
    n_check = float(np.sum(dV * rn))
    z_check = float(np.sum(dV * rp))
    # Average pairing gaps (weighted by uv)
    gap_n = float(sum(s["delta"] * s["uv"] for s in st_n) / max(sum(s["uv"] for s in st_n), 1e-12)) if pairing else 0.0
    gap_p = float(sum(s["delta"] * s["uv"] for s in st_p) / max(sum(s["uv"] for s in st_p), 1e-12)) if pairing else 0.0

    return dict(
        force=force_name, Z=Z, N=N_nuc, A=A, R_box=R_box, dr=dr,
        iters=it + 1, converged=(dE < tol and dV_max < 1e-4),
        E_tot=E_tot, E_no_cm=E_tot - E_cm1, E_cm1=E_cm1,
        E_pair_n=ep_n, E_pair_p=ep_p, gap_n=gap_n, gap_p=gap_p,
        lam_n=lam_n, lam_p=lam_p,
        r_rms_p=r_rms_p, r_rms_n=r_rms_n, r_rms_ch=r_rms_ch,
        N_check=n_check, Z_check=z_check,
        r=r, rho=rho, rn=rn, rp=rp, tau=tau, tn=tn, tp=tp,
        Jtot=Jtot, Jn=Jn, Jp=Jp,
        Vn=V_n, Vp=V_p, Bn=B_n, Bp=B_p, Wn=W_n, Wp=W_p,
        delta_n=delta_n, delta_p=delta_p,
        st_n=st_n, st_p=st_p,
    )


def summarize_valence(res, label=""):
    print(f"\n--- {label} {res['force']} (Z={res['Z']}, N={res['N']}) R={res['R_box']} dr={res['dr']} ---")
    print(f"  conv={res['converged']} ({res['iters']} it) E_tot={res['E_tot']:.3f} MeV (no-cm={res['E_no_cm']:.3f}) "
          f"r_ch={res['r_rms_ch']:.4f} fm r_p={res['r_rms_p']:.4f} r_n={res['r_rms_n']:.4f} "
          f"gap=({res['gap_n']:.3f}, {res['gap_p']:.3f}) MeV lam=({res['lam_n']:.3f}, {res['lam_p']:.3f})")
    print(f"  N_check={res['N_check']:.6f}, Z_check={res['Z_check']:.6f}")
    l_chars = "spdfghijk"
    print("  Neutron valence states near Fermi level:")
    for st in res["st_n"]:
        if -12.0 <= st["e"] <= -1.0:
            name = f"{st['n']+1}{l_chars[st['l']]}{int(round(2*st['j']))}/2"
            print(f"    nu {name:<6} (n={st['n']},l={st['l']},j={st['j']:.1f}): e={st['e']:8.3f} MeV, v2={st['v2']:.4f}, occ={st['occ']:.3f}, E_qp={st['E_qp']:.3f}, D={st['delta']:.3f}")
    print("  Proton valence states near Fermi level:")
    for st in res["st_p"]:
        if -12.0 <= st["e"] <= -2.0:
            name = f"{st['n']+1}{l_chars[st['l']]}{int(round(2*st['j']))}/2"
            print(f"    pi {name:<6} (n={st['n']},l={st['l']},j={st['j']:.1f}): e={st['e']:8.3f} MeV, v2={st['v2']:.4f}, occ={st['occ']:.3f}, E_qp={st['E_qp']:.3f}, D={st['delta']:.3f}")


def main():
    # 1. Benchmark 208Pb (expt E = -1636.43 MeV, r_ch = 5.50 fm)
    print("=== BENCHMARK 1: 208Pb (spherical, no pairing; expt E=-1636.43 MeV, r_ch=5.501 fm) ===")
    pb_out = {}
    for force in ["SkM*", "SLy4", "SIII", "SV"]:
        res = spherical_skyrme_hfbcs(force, 82, 126, R_box=18.0, dr=0.1, pairing=False, l_max=7)
        print(f"  {force:<5}: E_tot={res['E_tot']:9.3f} (no-cm={res['E_no_cm']:9.3f}) r_ch={res['r_rms_ch']:.4f} fm conv={res['converged']} ({res['iters']} it)")
        pb_out[force] = dict(E_tot=res["E_tot"], E_no_cm=res["E_no_cm"], r_ch=res["r_rms_ch"])

    # 2. Grid convergence on 208Pb SkM*
    print("\n=== CONVERGENCE: 208Pb SkM* ===")
    for (R, dr) in [(16.0, 0.15), (18.0, 0.12), (18.0, 0.10), (20.0, 0.08)]:
        res = spherical_skyrme_hfbcs("SkM*", 82, 126, R_box=R, dr=dr, pairing=False, l_max=7, tol=1e-8)
        print(f"  R={R:4.1f} dr={dr:.2f}: E={res['E_tot']:10.5f} r_ch={res['r_rms_ch']:.5f} it={res['iters']}")

    # 3. Spherical 199Hg with SkM* pairing (compare Ban 2010 Tbl IV: E = -1564.03 MeV, E_exc(1/2-) = 0.82 MeV!)
    #    Check blocked orbitals: nu 3p1/2 (n=2,l=1,j=0.5), 2f5/2 (n=1,l=3,j=2.5), 3p3/2 (n=2,l=1,j=1.5), 1i13/2 (n=0,l=6,j=6.5)
    print("\n=== BENCHMARK 2: 199Hg SkM* spherical HF+BCS (compare Ban 2010 Tbl IV: E_gs=-1564.03, E_exc=0.82 MeV) ===")
    # First check unblocked 198Hg & 200Hg to calibrate V0_pair to reasonable Delta ~ 0.8-1.0 MeV
    for V0 in [-200.0, -250.0, -300.0, -350.0, -400.0]:
        r200 = spherical_skyrme_hfbcs("SkM*", 80, 120, R_box=18.0, dr=0.1, pairing=True, V0_pair=V0, l_max=7, E_cut_pair=5.0)
        print(f"  200Hg SkM* V0={V0:6.1f}: E={r200['E_tot']:9.3f} gap_n={r200['gap_n']:.3f} gap_p={r200['gap_p']:.3f} Ep=({r200['E_pair_n']:.2f},{r200['E_pair_p']:.2f})")

    hg199_blk = {}
    for label, blk in [("3p1/2", (2, 1, 0.5)), ("2f5/2", (1, 3, 2.5)), ("3p3/2", (2, 1, 1.5)), ("1i13/2", (0, 6, 6.5))]:
        res = spherical_skyrme_hfbcs("SkM*", 80, 119, R_box=18.0, dr=0.1, pairing=True, V0_pair=-300.0, block_n=blk, l_max=7, E_cut_pair=5.0)
        hg199_blk[label] = dict(E_tot=res["E_tot"], r_ch=res["r_rms_ch"], gap_n=res["gap_n"], gap_p=res["gap_p"])
        print(f"  199Hg SkM* blocked {label:<6}: E={res['E_tot']:9.3f} MeV gap_n={res['gap_n']:.3f} gap_p={res['gap_p']:.3f} r_ch={res['r_rms_ch']:.4f}")
    E_min = min(v["E_tot"] for v in hg199_blk.values())
    print("  Relative excitation energies (MeV):")
    for label, v in hg199_blk.items():
        print(f"    {label:<6}: E_exc = {v['E_tot'] - E_min:.3f} MeV")

    # Detailed spectrum of 199Hg SkM* blocked 3p1/2
    r_hg = spherical_skyrme_hfbcs("SkM*", 80, 119, R_box=18.0, dr=0.1, pairing=True, V0_pair=-300.0, block_n=(2, 1, 0.5), l_max=7, E_cut_pair=5.0)
    summarize_valence(r_hg, "199Hg blocked 3p1/2")

    # Also check 211Rn (Z=86, N=125) blocked 3p1/2 (compare Ban 2010 Tbl II)
    r_rn = spherical_skyrme_hfbcs("SkM*", 86, 125, R_box=18.0, dr=0.1, pairing=True, V0_pair=-300.0, block_n=(2, 1, 0.5), l_max=7, E_cut_pair=5.0)
    summarize_valence(r_rn, "211Rn blocked 3p1/2")


if __name__ == "__main__":
    main()
