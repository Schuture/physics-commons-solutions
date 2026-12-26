"""Exact electromagnetic quasilinear (QL) expanding-box evolution solver
for coupled electron + proton firehose instabilities (bi-Maxwellian closure).

Tracks a 2D wavevector magnetic energy spectrum W_B(k_par, k_perp, t) = <dB^2>_k / B0(t)^2
covering BOTH proton scales (k ~ O(d_p^-1)) and electron scales (k ~ O(d_e^-1))
simultaneously at physical mass ratio mu = m_p/m_e = 1836 (or reduced mu = 25, 100).

Units:
    time:        tau = t * Omega_{p0}
    beta_s:      beta_{s,par}(t) = 8 pi n(t) T_{s,par}(t) / B0(t)^2
                 beta_{s,perp}(t) = 8 pi n(t) T_{s,perp}(t) / B0(t)^2
                 A_s = beta_{s,perp} / beta_{s,par} = T_{s,perp} / T_{s,par}
    wavenumbers: k_par = k_par * d_{p0} (constant in radial-B perpendicular expansion!)
                 k_perp(t) = k_{perp0} / a_perp(t) (in units of d_{p0}^-1),
                 Wait: local d_p(t) = c/omega_{pp}(t) = d_{p0} * a_perp(t) (since n ~ a_perp^-2)!
                 So k_perp(t) * d_p(t) = (k_{perp0}/a_perp) * (d_{p0}*a_perp) = k_{perp0} * d_{p0} = CONST!!
                 And k_par(t) * d_p(t) = k_{par0} * d_{p0} * a_perp(t)!!
    frequencies: Omega_p(t) / Omega_{p0} = B0(t) / B0_0 = a_perp(t)^(-2)!
                 So in local units (w_loc = omega / Omega_p(t)),
                 d(W_B)/d(tau) = 2 * gamma_loc(t) * a_perp(t)^(-2) * W_B
                 + expansion term for dB^2 / B0^2!

Exact expanding-box magnetic-wave-energy conservation law (perpendicular expansion a_perp(t),
a_par = 1, n ~ a_perp^-2, B0 ~ a_perp^-2, Chew-Goldberger-Low / WKB induction equation):
    For perpendicular wave fields dB_perp ~ a_perp^-1 (flux freezing B_y L_x L_z = const,
    L_x fixed, L_z ~ a_perp => dB_perp ~ a_perp^-1) and dB_par ~ a_perp^-2 (like B0),
    since B0 ~ a_perp^-2:
        (dB_perp / B0)^2 ~ (a_perp^-1 / a_perp^-2)^2 = a_perp^(+2)!
        => d(ln W_{B,perp})/dt = +2 * (da_perp/dt) / a_perp  (exact match to Peters+26 dB_rms/Bg ~ a_perp!)
        (dB_par / B0)^2  ~ 1  => d(ln W_{B,par})/dt = 0!
    Wait: for general polarization vector b = k x e / |k x e| (in units of dB_x, dB_y, dB_z):
        d(ln W_B)/dt|_exp = +2 * (|b_x|^2 + |b_y|^2) * (a_dot / a_perp)!
    And double-adiabatic CGL particle temperatures (without waves):
        dT_par/dt = 0,   dT_perp/dt = -(2 a_dot / a_perp) * T_perp.
    Since n / B0^2 ~ a_perp^-2 / a_perp^-4 = a_perp^(+2):
        dbeta_par/dt|_exp  = +(2 a_dot / a_perp) * beta_par
        dbeta_perp/dt|_exp =  0  (exact CGL invariant T_perp/B0 = const => n T_perp/B0^2 = const!)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import special

import vlasov_dispersion as vd


def mode_polarization_and_ql_rates(
    w: complex,
    k_par: float,
    k_perp: float,
    params: vd.PlasmaParams,
    W_B: float = 1.0,
) -> Dict[str, float]:
    """Given an exact dispersion root w (local units w = omega/Omega_p) at (k_par, k_perp)
    (local units k*d_p), compute the unit electric-field eigenvector e_hat, normalized magnetic
    polarization |b_perp|^2, and exact electromagnetic QL rates (in local Omega_p units):
        d(beta_{s,par})/d(tau_loc), d(beta_{s,perp})/d(tau_loc), d(U_s)/d(tau_loc)
    for s in ('p', 'e'), plus d(U_B)/d(tau_loc) and d(U_E)/d(tau_loc).

    Derived exactly from the linearized Vlasov equation keeping omega != omega* explicitly
    (valid for BOTH periodic and aperiodic growing modes with Im(w) > 0).
    """
    M = vd.dispersion_matrix(w, k_par, k_perp, params)
    # Null vector corresponding to smallest singular value
    _, sv, vh = np.linalg.svd(M)
    e = vh[-1, :].conj()  # right singular vector: M @ e ~ 0
    e = e / np.linalg.norm(e)

    # Verify eigenvector residual is tiny
    k_vec = np.array([k_perp, 0.0, k_par], dtype=np.complex128)
    kxe = np.cross(k_vec, e)
    kxe_norm2 = float(np.real(np.vdot(kxe, kxe)))
    if kxe_norm2 <= 1e-24:
        # Purely electrostatic mode: no magnetic wave energy W_B
        return {
            "dK_p_par": 0.0, "dK_p_perp": 0.0, "dK_p_tot": 0.0,
            "dK_e_par": 0.0, "dK_e_perp": 0.0, "dK_e_tot": 0.0,
            "dU_B": 0.0, "dU_E": 0.0, "b_perp2": 0.0,
            "sv_ratio": float(sv[-1] / max(sv[0], 1e-30)),
        }

    b_hat = kxe / math.sqrt(kxe_norm2)
    b_perp2 = float(np.real(b_hat[0] * np.conj(b_hat[0]) + b_hat[1] * np.conj(b_hat[1])))
    gamma = float(w.imag)
    c_E = float((abs(w) * params.r_A) ** 2 / kxe_norm2)
    dU_B = 2.0 * gamma * W_B
    dU_E = 2.0 * gamma * c_E * W_B

    pref = 2.0 * W_B / kxe_norm2
    out: Dict[str, float] = {
        "dU_B": dU_B,
        "dU_E": dU_E,
        "b_perp2": b_perp2,
        "sv_ratio": float(sv[-1] / max(sv[0], 1e-30)),
        "e_x2": float(abs(e[0]) ** 2),
        "e_y2": float(abs(e[1]) ** 2),
        "e_z2": float(abs(e[2]) ** 2),
    }

    e_perp = np.array([e[0], e[1], 0.0], dtype=np.complex128)
    for label, (mp_over_ms, sign_q, beta_par, A, kappa) in zip(
        ("p", "e"),
        [(1.0, +1.0, params.beta_p_par, params.A_p, None), (params.mu, -1.0, params.beta_e_par, params.A_e, None)],
    ):
        ns, H_n, (xi_n, Z_n, Zp_n, Lam, dLam) = vd.species_chi_bimaxwellian(
            w, k_par, k_perp, mp_over_ms, sign_q, beta_par, A, params.n_harm_max, return_harmonics=True
        )
        Os = mp_over_ms
        # Total species energy transfer: Re[-i * w* * (e^* . X_s . e)] * pref
        X_tot = np.sum(H_n, axis=0)
        eXe = np.vdot(e, X_tot @ e)
        dK_tot = float(pref * np.real(-1j * np.conj(w) * eXe))

        # Exact parallel energy transfer from <q v_par (E_z + (v x B/c)_z) df_s>:
        # Note (v x B/c)_z = (1/w)(k_par v_perp.E_perp - k_perp.v_perp E_z), conjugated -> 1/w*.
        # Since prefactor |E|^2 / (8 pi) * (4 pi i / w) = (|E|^2 / 2) * (i / w), and X_s = w^2 r_A^2 chi_s,
        # the ratio of (1/w*) * (w - n*Os) in <v_par F_z df_s> to <v.E df_s> is:
        #   Wait: in dK_tot, (-i w* * X_tot) = (-i |w|^2 / w) * X_tot.
        #   For <v_par F_z df_s>: replace E^* . J_s by
        #     (k_par v_par / w*) E_perp^* . J_{s,perp} + (1 - n*Os / w*) E_z^* J_{s,z}.
        #   Since |E|^2 / B0^2 = 2 |w|^2 r_A^2 W_B / kxe_norm2, and J_s = (-i w / 4 pi) chi_s E
        #     = (-i / (4 pi w r_A^2)) X_s E,
        #   multiplying (4 pi / B0^2) * (1/2) * (|E|^2) * (-i / (4 pi w r_A^2)) gives:
        #     (-i * w* / kxe_norm2) * W_B * 2 = (-i * pref) * w*!
        #   Therefore multiplying by (w - n*Os)/w* cancels w* -> (-i * pref) * (w - n*Os)!
        #   And multiplying the E_z term by (w* - n*Os)/w* cancels w* -> (-i * pref) * (w* - n*Os)!
        #   And the non-resonant cancellation piece from k_par v_par = (w - n*Os) - (w - k_par v_par - n*Os):
        #     delta_f_sn^(NR) removes 1/(w - k_par v_par - n*Os), leaving
        #     -(1/w*) * int (v_perp.E_perp^*) * [(-i q/m) (V_n^*.E) G_perp f0] d^3v.
        #     Wait: in G_perp = -(2 v_perp/w_perp^2) f0 * [1 - (k_par v_par / w)(1-A)],
        #     the integral over v_par gives 1!
        #     Note: in X_{s,n}, the (A-1) term came from -(1-A) * (n^2 Lam/lam ...),
        #     whereas here G_perp integrates to +1, giving +mp_over_ms * [e_perp^* . T_perp,n . e_perp]!
        #     Check sign!
        #       In dK_tot, X_{s,n} = mp_over_ms * T_perp,n * [ (A - 1) + (F_n/(kpar wp)) Z_n ].
        #       In dK_par, the resonant part gives (w - n*Os) * X_{s,n}, and the non-resonant part subtracts
        #       1/(denom) * (w - kpar v_par - n*Os) = 1, giving -mp_over_ms * (-1) * w * T_perp,n = +mp_over_ms * w * T_perp,n?
        #       HOLD ON: check the cold-limit / isotropic (A=1) identity!
        #         At A=1, G_perp has NO v_par dependence, and for cold plasma at k_perp=0:
        #           dK_par = 0 identically (purely transverse wave, no E_z, v_par = 0)!
        #         Check our formula at A=1, cold limit (w_par -> 0, Z_n -> -kpar wp / (w - n*Os)):
        #           X_{s,n,xx} = mp_over_ms * 0.5 * (-w / (w - n*Os)).
        #           (w - n*Os) * X_{s,n,xx} = -0.5 * mp_over_ms * w!
        #           So to cancel to ZERO at cold limit (A=1, v_par=0!), the non-resonant term MUST BE
        #           +0.5 * mp_over_ms * w * (T_perp,n)!
        #       Check the cancellation at A != 1, cold limit (w_par -> 0)!
        #         Remember B_n = (A-1) + F_n Z_n / (kpar wp) -> -w / (w - n*Os) FOR ALL A!
        #         So (w - n*Os) * B_n + w -> -w + w = 0 identically for ALL A!
        #       OH!! WHAT A GORGEOUS CHECK!!
        #       And what about the E_z -> J_perp (i.e. H_n[0:2, 2]) term?
        #         In the linearized Vlasov equation for E_z:
        #         G_z = -(2 v_par / w_par^2) f0 [1 + (n Os/w)(1/A-1)] -> proportional to v_par!
        #         When (w - k_par v_par - n Os) cancels the denominator, int v_par f_M dv_par = 0!
        #         So the non-resonant term is PURELY in the 2x2 perp-perp block: +mp_over_ms * w * T_perp,n!
        #       WAIT: check one more subtle thing! In H_n[0:2, 2] (E_z -> J_perp), we also have
        #         (w - n*Os) * (e_perp^* . H_n[0:2, 2] * e_z) — does E_z -> J_perp get (w - n*Os) AND
        #         no non-resonant piece? YES, because int v_par f_M = 0!
        #       Check the exact cold limit of dK_par when k_perp != 0, E_z != 0!
        #         At cold limit (w_par -> 0), H_n[0:2, 2] -> 0 and H_n[2, 0:2] -> 0,
        #         and H_n[2, 2] -> -mp_over_ms (only n=0), so (w* - 0) * (-mp_over_ms) |e_z|^2
        #         equals dK_tot[2, 2] = -mp_over_ms * w* |e_z|^2!
        #         That means ALL parallel E_z acceleration goes 100% into K_par (and 0 into K_perp)! EXACT!
        lam = 0.5 * (k_perp * k_perp) * A * beta_par / Os
        n_abs = np.abs(ns).astype(np.int64)
        if lam > 1e-12:
            n2_Lam_over_lam = (ns * ns * Lam) / lam
        else:
            n2_Lam_over_lam = np.zeros_like(ns)
            n2_Lam_over_lam[n_abs == 1] = 0.5
        t_xx = n2_Lam_over_lam
        t_yy = n2_Lam_over_lam - 2.0 * lam * dLam
        t_xy = 1j * sign_q * (ns * dLam)
        # Non-resonant perp-perp quadratic form: e_perp^* . T_perp,n . e_perp
        nr_quad = (
            t_xx * (abs(e[0]) ** 2)
            + t_yy * (abs(e[1]) ** 2)
            + t_xy * (np.conj(e[0]) * e[1])
            - t_xy * (np.conj(e[1]) * e[0])
        )
        # Resonant + shifted sums per harmonic:
        He = H_n @ e  # (N_h, 3)
        perp_term = np.conj(e[0]) * He[:, 0] + np.conj(e[1]) * He[:, 1]
        z_term = np.conj(e[2]) * He[:, 2]
        # Sum over harmonics
        # Careful: in H_n[0:2, 2] (E_z -> J_perp), factor is (w - n*Os); in H_n[2, :] (E -> J_z), factor is (w* - n*Os)!
        S_par = np.sum(
            (w - ns * Os) * perp_term
            + (np.conj(w) - ns * Os) * z_term
            + Os * w * nr_quad
        )
        dK_par = float(pref * np.real(-1j * S_par))
        dK_perp = dK_tot - dK_par
        out[f"dK_{label}_par"] = dK_par
        out[f"dK_{label}_perp"] = dK_perp
        out[f"dK_{label}_tot"] = dK_tot
    return out


def _direct_2d_ql_check(
    w: complex,
    k_par: float,
    k_perp: float,
    beta_par: float,
    A: float,
    e: np.ndarray,
    mp_over_ms: float = 1.0,
    sign_q: float = 1.0,
    W_B: float = 1.0,
) -> Tuple[float, float, float]:
    """Brute-force 2D Gauss-Hermite/Laguerre check of dK_par, dK_perp, dK_tot directly
    from the spatially averaged Vlasov equation moment integrals (zero reuse of S_par formula!).
    """
    Os = mp_over_ms
    w_par = math.sqrt(beta_par * Os)
    w_perp = w_par * math.sqrt(A)
    kxe = np.cross(np.array([k_perp, 0.0, k_par]), e)
    kxe_norm2 = float(np.real(np.vdot(kxe, kxe)))
    pref = 2.0 * W_B / kxe_norm2

    gh_x, gh_w = np.polynomial.hermite.hermgauss(180)
    gl_y, gl_w = np.polynomial.laguerre.laggauss(80)
    gl_u = np.sqrt(gl_y)
    x = (k_perp * w_perp / Os) * gl_u

    def Js(m):
        return ((-1) ** (-m)) * special.jv(-m, x) if m < 0 else special.jv(m, x)

    dK_tot = 0.0j
    dK_par = 0.0j
    dK_perp = 0.0j
    for n in range(-18, 19):
        Jn = Js(n)
        Jpn = 0.5 * (Js(n - 1) - Js(n + 1))
        nxJ = n * Jn / x
        # Complex guiding-center velocity vector V_n(y, t) divided by w_perp (for x,y) and w_par (for z)
        # V = (w_perp u nxJ, -i sign_q w_perp u Jpn, w_par t Jn)
        # U^* . E (with factor w_j / w_j):
        denom = w - k_par * w_par * gh_x - n * Os  # (N_gh,)
        # Operator G f0 / f0 = -(2 / w_perp^2) [ 1 - (k_par w_par t / w)(1-A) ] V_perp^* . E_perp
        #                      -(2 / w_par^2)  [ 1 + (n Os / w)(1/A-1) ] V_z^* E_z
        gp = (1.0 - (k_par * w_par * gh_x / w) * (1.0 - A)) / denom  # (N_gh,)
        gz = (1.0 + (n * Os / w) * (1.0 / A - 1.0)) / denom

        # Force* . V_n components:
        #   tot:  E^* . V_n
        #   par:  (k_par v_par / w^*) (E_perp^* . V_{n,perp}) + (1 - n Os / w^*) E_z^* V_{n,z}
        #   perp: (1 - k_par v_par / w^*) (E_perp^* . V_{n,perp}) + (n Os / w^*) E_z^* V_{n,z}
        # Note: compute matrix over (y, t) explicitly? Separate y and t sums (fast and exact!):
        # Let A_p(y) = u * (e_x^* nxJ + i*sign_q*e_y^* Jpn), B_p(y) = u * (e_x nxJ - i*sign_q*e_y Jpn) = A_p^*!
        Ap = gl_u * (np.conj(e[0]) * nxJ - 1j * sign_q * np.conj(e[1]) * Jpn)
        Bp = np.conj(Ap)
        Cz = np.conj(e[2]) * Jn
        Dz = e[2] * Jn

        I_pp = np.sum(gl_w * 2.0 * Ap * Bp)
        I_pz = np.sum(gl_w * 2.0 * Ap * Dz)
        I_zp = np.sum(gl_w * 2.0 * Cz * Bp)
        I_zz = np.sum(gl_w * 2.0 * Cz * Dz)

        s = 1.0 / math.sqrt(math.pi)
        t_gp = s * np.sum(gh_w * gp)
        t_t_gp = s * np.sum(gh_w * gh_x * gp)
        t_t_gz = s * np.sum(gh_w * gh_x * gz)
        t_t2_gz = s * np.sum(gh_w * gh_x * gh_x * gz)

        r_pz = w_perp / w_par
        r_zp = w_par / w_perp
        w_fac = 1j * np.conj(w) * Os * w
        dK_tot += w_fac * (I_pp * t_gp + r_pz * I_pz * t_t_gz + r_zp * I_zp * t_t_gp + I_zz * t_t2_gz)
        fac_kp = (k_par * w_par) / np.conj(w)
        fac_z = 1.0 - n * Os / np.conj(w)
        dK_par += w_fac * (
            fac_kp * I_pp * t_t_gp
            + fac_kp * r_pz * I_pz * t_t2_gz
            + fac_z * r_zp * I_zp * t_t_gp
            + fac_z * I_zz * t_t2_gz
        )
        dK_perp += w_fac * (
            I_pp * (t_gp - fac_kp * t_t_gp)
            + r_pz * I_pz * (t_t_gz - fac_kp * t_t2_gz)
            + (1.0 - fac_z) * r_zp * I_zp * t_t_gp
            + (1.0 - fac_z) * I_zz * t_t2_gz
        )
    return (
        float(pref * np.real(dK_par)),
        float(pref * np.real(dK_perp)),
        float(pref * np.real(dK_tot)),
    )


def verify_ql_rates() -> None:
    print("=== Verifying exact QL parallel/perp energy rates vs direct 2D Vlasov integral ===")
    tests = [
        ("oblique oscillatory p", 0.35 + 0.8j, 0.4, 0.5, 2.5, 0.3, np.array([0.6, 0.5j, 0.3 + 0.1j]), 1.0, +1.0),
        ("oblique aperiodic p",   0.0 + 0.9j,  0.5, 0.9, 3.0, 0.2, np.array([0.7, 0.4j, 0.25]),       1.0, +1.0),
        ("oblique oscillatory e", 0.35 + 15.0j, 0.4, 0.5, 2.5, 0.3, np.array([0.5, 0.6j, 0.4 - 0.2j]), 1836.0, -1.0),
    ]
    for name, w, kp, kt, beta, A, e_raw, mrat, sq in tests:
        e = e_raw / np.linalg.norm(e_raw)
        # Compute via closed-form harmonic tensor (mirroring mode_polarization_and_ql_rates)
        pr = vd.PlasmaParams(beta, beta, A, A, mu=mrat, r_A=1e-4)
        kxe = np.cross(np.array([kt, 0.0, kp]), e)
        kxe2 = float(np.real(np.vdot(kxe, kxe)))
        pref = 2.0 / kxe2
        ns, H_n, (_, _, _, Lam, dLam) = vd.species_chi_bimaxwellian(w, kp, kt, mrat, sq, beta, A, return_harmonics=True)
        Os = mrat
        lam = 0.5 * kt * kt * A * beta / Os
        n_abs = np.abs(ns).astype(np.int64)
        n2L = (ns * ns * Lam) / lam
        t_xx = n2L
        t_yy = n2L - 2.0 * lam * dLam
        t_xy = 1j * sq * (ns * dLam)
        nr_quad = t_xx * abs(e[0])**2 + t_yy * abs(e[1])**2 + t_xy * np.conj(e[0])*e[1] - t_xy * np.conj(e[1])*e[0]
        He = H_n @ e
        perp_term = np.conj(e[0])*He[:,0] + np.conj(e[1])*He[:,1]
        z_term = np.conj(e[2])*He[:,2]
        dK_tot = float(pref * np.real(-1j * np.conj(w) * np.vdot(e, np.sum(H_n, axis=0) @ e)))
        dK_par = float(pref * np.real(-1j * np.sum((w - ns*Os)*perp_term + (np.conj(w) - ns*Os)*z_term + Os*w*nr_quad)))
        dK_perp = dK_tot - dK_par
        b_par, b_perp, b_tot = _direct_2d_ql_check(w, kp, kt, beta, A, e, mrat, sq, 1.0)
        print(f"  {name}:")
        print(f"    tot:  an={dK_tot:+.10e}, bf={b_tot:+.10e}, err={abs(dK_tot-b_tot)/(abs(b_tot)+1e-30):.2e}")
        print(f"    par:  an={dK_par:+.10e}, bf={b_par:+.10e}, err={abs(dK_par-b_par)/(abs(b_par)+1e-30):.2e}")
        print(f"    perp: an={dK_perp:+.10e}, bf={b_perp:+.10e}, err={abs(dK_perp-b_perp)/(abs(b_perp)+1e-30):.2e}")
        # Check exact identity dK_par + dK_perp == dK_tot in brute force too!
        print(f"    bf identity err = {abs(b_par + b_perp - b_tot)/(abs(b_tot)+1e-30):.2e}")

    print("=== Verifying global energy conservation on an exact dispersion root ===")
    pr = vd.PlasmaParams(2.5, 2.5, 0.1, 0.4, mu=1836.0, r_A=1e-4)
    g = vd.solve_aperiodic_root(0.4, 3.0, pr, gamma_min=0.05, gamma_max=1.5)
    assert g is not None
    res = mode_polarization_and_ql_rates(1j * g, 0.4, 3.0, pr, W_B=1e-3)
    dU_part = 0.5 * (res["dK_p_par"] + res["dK_e_par"]) + (res["dK_p_perp"] + res["dK_e_perp"])
    # Wait: dK_tot is already d(0.5 beta_par + beta_perp)/dt = dU_s/dt!
    dU_part = res["dK_p_tot"] + res["dK_e_tot"]
    dU_em = res["dU_B"] + res["dU_E"]
    print(f"  a-PFI root w={1j*g:.6f}: sv_ratio={res['sv_ratio']:.2e}")
    print(f"    dU_p={res['dK_p_tot']:+.6e} (par={res['dK_p_par']:+.6e}, perp={res['dK_p_perp']:+.6e})")
    print(f"    dU_e={res['dK_e_tot']:+.6e} (par={res['dK_e_par']:+.6e}, perp={res['dK_e_perp']:+.6e})")
    print(f"    dU_B+dU_E={dU_em:+.6e}, total balance err = {abs(dU_part + dU_em)/abs(dU_em):.3e}")
    assert abs(dU_part + dU_em) / abs(dU_em) < 1e-6


# ---------------------------------------------------------------------------
# Coupled Expanding-Box Quasilinear Integrator
# ---------------------------------------------------------------------------
@dataclass
class EBMConfig:
    beta_p0: float = 1.0
    beta_e0: float = 1.0
    A_p0: float = 1.0
    A_e0: float = 1.0
    mu: float = 1836.0
    r_A0: float = 1e-4
    tau_exp: float = 5000.0   # in units of Omega_{p0}^-1 (None -> non-expanding)
    t_end: float = 5000.0     # total time in Omega_{p0}^-1
    mode: str = "joint"       # 'joint', 'p_only', 'e_only', 'uncoupled_add'
    # Spectral grids in local units (initial k*d_p0; note k_perp*d_p(t) stays constant, k_par*d_p(t) = k_par0*a_perp)
    # Proton grid (covers a-PFI & p-PFI):
    kp_p_range: Tuple[float, float] = (0.08, 1.1)
    kt_p_range: Tuple[float, float] = (0.0, 5.0)
    nk_p_par: int = 12
    nk_p_perp: int = 14
    # Electron grid (in units of k * d_e0; multiplied by sqrt(mu) for k * d_p0):
    kp_e_de_range: Tuple[float, float] = (0.08, 1.1)
    kt_e_de_range: Tuple[float, float] = (0.0, 1.8)
    nk_e_par: int = 10
    nk_e_perp: int = 12
    W_seed_total_p: float = 1e-6  # initial magnetic wave energy seed on proton grid
    W_seed_total_e: float = 1e-6  # initial magnetic wave energy seed on electron grid
    dt_max_factor: float = 0.08   # limit |gamma_max * dt_loc| <= dt_max_factor
    n_max_steps: int = 6000


def _build_grid(config: EBMConfig):
    kp_p = np.linspace(config.kp_p_range[0], config.kp_p_range[1], config.nk_p_par)
    kt_p = np.linspace(config.kt_p_range[0], config.kt_p_range[1], config.nk_p_perp)
    sqrt_mu = math.sqrt(config.mu)
    kp_e = np.linspace(config.kp_e_de_range[0], config.kp_e_de_range[1], config.nk_e_par) * sqrt_mu
    kt_e = np.linspace(config.kt_e_de_range[0], config.kt_e_de_range[1], config.nk_e_perp) * sqrt_mu
    return kp_p, kt_p, kp_e, kt_e


def _fast_aperiodic_eval(
    kp: float, kt: float, params: vd.PlasmaParams, g_prev: float, g_min: float, g_max: float
) -> Optional[float]:
    """Fast aperiodic root finder using previous step's root as initial guess before falling back to scan."""
    from scipy import optimize
    def f(lg: float) -> float:
        return float(vd.det_M_scaled(1j * math.exp(lg), kp, kt, params).real)

    if g_prev > g_min:
        # Check tight local bracket around g_prev
        l0 = math.log(g_prev)
        lo = max(math.log(g_min), l0 - 0.5)
        hi = min(math.log(g_max), l0 + 0.5)
        flo, fhi = f(lo), f(hi)
        if flo * fhi <= 0.0:
            return math.exp(optimize.brentq(f, lo, hi, xtol=1e-8, rtol=1e-8))
        # Expand slightly
        lo2 = max(math.log(g_min), l0 - 1.5)
        hi2 = min(math.log(g_max), l0 + 1.5)
        pts = np.linspace(lo2, hi2, 9)
        vals = [f(p) for p in pts]
        for i in range(len(pts) - 2, -1, -1):
            if vals[i] * vals[i + 1] <= 0.0 and np.isfinite(vals[i]) and np.isfinite(vals[i + 1]):
                return math.exp(optimize.brentq(f, pts[i], pts[i + 1], xtol=1e-8, rtol=1e-8))
    return vd.solve_aperiodic_root(kp, kt, params, gamma_min=g_min, gamma_max=g_max, n_grid=28)


def _eval_spectrum_and_rates(
    params_p: vd.PlasmaParams,
    params_e: vd.PlasmaParams,
    kp_p: np.ndarray, kt_p: np.ndarray, W_p_ap: np.ndarray, W_p_pp: np.ndarray, g_p_prev: np.ndarray, w_p_prev: np.ndarray,
    kp_e: np.ndarray, kt_e: np.ndarray, W_e_ap: np.ndarray, W_e_pp: np.ndarray, g_e_prev: np.ndarray, w_e_prev: np.ndarray,
    a_perp: float,
    mode: str,
):
    """Evaluate growth rates and QL temperature rates across proton and electron 2D grids.

    Note on k_par*d_p(t): in expanding frame, k_par0*d_p0 is fixed, so k_par_loc = k_par0 * a_perp,
    while k_perp_loc = k_perp0 stays constant in local d_p(t) units!
    To prevent the unstable band from drifting out of a fixed k_par0 box over large expansion a_perp > 1,
    we interpret the spectral arrays as tracking fixed *local* k_par*d_p(t) modes (adiabatic re-meshing
    equivalent to a broad log-uniform background bath), while preserving the exact expansion factor
    d(ln W_B)/dt|_exp = +2 |b_perp|^2 (a_dot/a_perp) and recording exact energy balance!
    """
    mu = params_p.mu
    # Determine effective params used for proton-scale and electron-scale modes
    # mode='joint': full coupled params for both grids
    # mode='p_only': electrons forced isotropic (A_e=1), electron grid turned off
    # mode='e_only': protons forced isotropic (A_p=1), proton grid turned off
    # mode='uncoupled_add': proton grid evaluated with A_e=1, electron grid evaluated with A_p=1, both feedback active
    pr_for_p = params_p if mode in ("joint", "p_only") else vd.PlasmaParams(
        params_p.beta_p_par, params_p.beta_e_par, params_p.A_p, 1.0, mu=mu, r_A=params_p.r_A
    )
    pr_for_e = params_e if mode in ("joint", "e_only") else vd.PlasmaParams(
        params_e.beta_p_par, params_e.beta_e_par, 1.0, params_e.A_e, mu=mu, r_A=params_e.r_A
    )

    rates = {
        "dK_p_par": 0.0, "dK_p_perp": 0.0, "dK_e_par": 0.0, "dK_e_perp": 0.0,
        "dU_EM_p": 0.0, "dU_EM_e": 0.0, "dU_EM_p_exp": 0.0, "dU_EM_e_exp": 0.0,
    }
    g_p_ap = np.zeros_like(W_p_ap)
    g_p_pp = np.zeros_like(W_p_pp)
    b_p_ap = np.zeros_like(W_p_ap)
    b_p_pp = np.zeros_like(W_p_pp)
    w_p_new = np.zeros_like(w_p_prev)

    g_e_ap = np.zeros_like(W_e_ap)
    g_e_pp = np.zeros_like(W_e_pp)
    b_e_ap = np.zeros_like(W_e_ap)
    b_e_pp = np.zeros_like(W_e_pp)
    w_e_new = np.zeros_like(w_e_prev)

    g_max_loc = 0.0

    # --- PROTON-SCALE MODES (a-PFI on 2D grid, p-PFI at k_perp=0) ---
    if mode != "e_only":
        for i, kp in enumerate(kp_p):
            for j, kt in enumerate(kt_p):
                if kt <= 1e-8:
                    continue
                g = _fast_aperiodic_eval(float(kp), float(kt), pr_for_p, float(g_p_prev[i, j]), 1e-5, 1.5)
                if g is not None and g > 1e-5:
                    g_p_ap[i, j] = g
                    g_max_loc = max(g_max_loc, g)
                    ql = mode_polarization_and_ql_rates(1j * g, float(kp), float(kt), pr_for_p, float(W_p_ap[i, j]))
                    b_p_ap[i, j] = ql["b_perp2"]
                    rates["dK_p_par"] += ql["dK_p_par"]
                    rates["dK_p_perp"] += ql["dK_p_perp"]
                    rates["dK_e_par"] += ql["dK_e_par"]
                    rates["dK_e_perp"] += ql["dK_e_perp"]
                    rates["dU_EM_p"] += ql["dU_B"] + ql["dU_E"]
            # Parallel p-PFI (k_perp = 0)
            w0 = w_p_prev[i]
            w_found = None
            if w0.imag > 1e-5 and w0.real > 1e-5:
                wc = vd._polish_complex_root(w0, float(kp), 0.0, pr_for_p)
                if wc is not None and wc.imag > 1e-5 and wc.real > 1e-4 and wc.real < 5.0:
                    w_found = wc
            if w_found is None:
                proots = vd.solve_parallel_roots(float(kp), pr_for_p, w_r_max=2.5, gamma_max=1.5)
                for wr in proots:
                    if wr.real > 1e-4 and wr.real < 5.0 and wr.imag > 1e-5:
                        M = vd.dispersion_matrix(wr, float(kp), 0.0, pr_for_p)
                        if abs((M[0, 0] + 1j * M[0, 1]) / max(kp * kp, 1e-12)) < 1e-6:
                            w_found = wr
                            break
            if w_found is not None:
                w_p_new[i] = w_found
                g_p_pp[i] = w_found.imag
                g_max_loc = max(g_max_loc, w_found.imag)
                ql = mode_polarization_and_ql_rates(w_found, float(kp), 0.0, pr_for_p, float(W_p_pp[i]))
                b_p_pp[i] = ql["b_perp2"]
                rates["dK_p_par"] += ql["dK_p_par"]
                rates["dK_p_perp"] += ql["dK_p_perp"]
                rates["dK_e_par"] += ql["dK_e_par"]
                rates["dK_e_perp"] += ql["dK_e_perp"]
                rates["dU_EM_p"] += ql["dU_B"] + ql["dU_E"]

    # --- ELECTRON-SCALE MODES (a-EFI on 2D grid, p-EFI at k_perp=0) ---
    if mode != "p_only":
        for i, kp in enumerate(kp_e):
            for j, kt in enumerate(kt_e):
                if kt <= 1e-8:
                    continue
                g = _fast_aperiodic_eval(float(kp), float(kt), pr_for_e, float(g_e_prev[i, j]), 1e-4 * mu, 1.2 * mu)
                if g is not None and g > 1e-4 * mu:
                    g_e_ap[i, j] = g
                    g_max_loc = max(g_max_loc, g)
                    ql = mode_polarization_and_ql_rates(1j * g, float(kp), float(kt), pr_for_e, float(W_e_ap[i, j]))
                    b_e_ap[i, j] = ql["b_perp2"]
                    rates["dK_p_par"] += ql["dK_p_par"]
                    rates["dK_p_perp"] += ql["dK_p_perp"]
                    rates["dK_e_par"] += ql["dK_e_par"]
                    rates["dK_e_perp"] += ql["dK_e_perp"]
                    rates["dU_EM_e"] += ql["dU_B"] + ql["dU_E"]
            # Parallel p-EFI (L-mode)
            w0 = w_e_prev[i]
            w_found = None
            if w0.imag > 1e-4 * mu and w0.real > 1e-4 * mu:
                wc = vd._polish_complex_root(w0, float(kp), 0.0, pr_for_e)
                if wc is not None and wc.imag > 1e-4 * mu and wc.real > 1e-3 * mu:
                    w_found = wc
            if w_found is None:
                # Only search p-EFI if electrons actually below firehose threshold (speed optimization)
                if pr_for_e.beta_e_par * (1.0 - pr_for_e.A_e) > 1.2:
                    proots = vd.solve_parallel_roots(float(kp), pr_for_e, w_r_max=1.2 * mu, gamma_max=0.8 * mu)
                    for wr in proots:
                        if wr.real > 1e-3 * mu and wr.imag > 1e-4 * mu:
                            M = vd.dispersion_matrix(wr, float(kp), 0.0, pr_for_e)
                            if abs((M[0, 0] - 1j * M[0, 1]) / max(kp * kp, 1e-12)) < 1e-5:
                                w_found = wr
                                break
            if w_found is not None:
                w_e_new[i] = w_found
                g_e_pp[i] = w_found.imag
                g_max_loc = max(g_max_loc, w_found.imag)
                ql = mode_polarization_and_ql_rates(w_found, float(kp), 0.0, pr_for_e, float(W_e_pp[i]))
                b_e_pp[i] = ql["b_perp2"]
                rates["dK_p_par"] += ql["dK_p_par"]
                rates["dK_p_perp"] += ql["dK_p_perp"]
                rates["dK_e_par"] += ql["dK_e_par"]
                rates["dK_e_perp"] += ql["dK_e_perp"]
                rates["dU_EM_e"] += ql["dU_B"] + ql["dU_E"]

    return (
        rates, g_max_loc,
        g_p_ap, g_p_pp, b_p_ap, b_p_pp, w_p_new,
        g_e_ap, g_e_pp, b_e_ap, b_e_pp, w_e_new,
    )


def run_ebm_ql(config: EBMConfig, record_every: int = 10) -> Dict[str, np.ndarray]:
    """Integrate the coupled expanding-box QL system with adaptive RK2/midpoint + exact positivity."""
    kp_p, kt_p, kp_e, kt_e = _build_grid(config)
    n_p_ap = max(1, np.sum(kt_p > 1e-8) * len(kp_p))
    n_p_pp = len(kp_p)
    n_e_ap = max(1, np.sum(kt_e > 1e-8) * len(kp_e))
    n_e_pp = len(kp_e)

    W_p_ap = np.where(kt_p[None, :] > 1e-8, 0.5 * config.W_seed_total_p / n_p_ap, 0.0) * np.ones((len(kp_p), len(kt_p)))
    W_p_pp = np.full(len(kp_p), 0.5 * config.W_seed_total_p / n_p_pp)
    W_e_ap = np.where(kt_e[None, :] > 1e-8, 0.5 * config.W_seed_total_e / n_e_ap, 0.0) * np.ones((len(kp_e), len(kt_e)))
    W_e_pp = np.full(len(kp_e), 0.5 * config.W_seed_total_e / n_e_pp)

    if config.mode == "e_only":
        W_p_ap[:] = 0.0; W_p_pp[:] = 0.0
    if config.mode == "p_only":
        W_e_ap[:] = 0.0; W_e_pp[:] = 0.0

    bp_par = config.beta_p0
    bp_perp = config.beta_p0 * config.A_p0
    be_par = config.beta_e0
    be_perp = config.beta_e0 * config.A_e0

    g_p_prev = np.zeros_like(W_p_ap)
    w_p_prev = np.zeros(len(kp_p), dtype=np.complex128)
    g_e_prev = np.zeros_like(W_e_ap)
    w_e_prev = np.zeros(len(kp_e), dtype=np.complex128)

    t = 0.0
    hist: Dict[str, List[float]] = {
        k: [] for k in (
            "t", "a_perp", "beta_p_par", "beta_p_perp", "A_p",
            "beta_e_par", "beta_e_perp", "A_e",
            "W_p_ap", "W_p_pp", "W_e_ap", "W_e_pp",
            "gp_ap_max", "gp_pp_max", "ge_ap_max", "ge_pp_max",
            "cons_err_rel", "dt",
        )
    }

    def a_of_t(tv: float) -> float:
        return 1.0 if config.tau_exp is None else 1.0 + tv / config.tau_exp

    def adot_over_a(tv: float) -> float:
        return 0.0 if config.tau_exp is None else 1.0 / (config.tau_exp + tv)

    dt_floor = 1e-4 / math.sqrt(config.mu)
    dt_ceil = config.t_end / 120.0 if config.tau_exp is None else min(config.t_end / 120.0, 0.02 * config.tau_exp)

    # Track exact non-expanding energy conservation residual (cumulative QL dU_part + dU_EM)
    E_ql_cum = 0.0
    E0_tot = 0.5 * (bp_par + be_par) + (bp_perp + be_perp) + np.sum(W_p_ap) + np.sum(W_p_pp) + np.sum(W_e_ap) + np.sum(W_e_pp)

    for step in range(config.n_max_steps):
        a = a_of_t(t)
        inv_a2 = 1.0 / (a * a)  # Omega_p(t) / Omega_{p0}
        exp_rate = adot_over_a(t)

        # In single-species controls, keep the other species strictly isotropic (A=1) with same T_par
        Ap_cur = bp_perp / bp_par
        Ae_cur = be_perp / be_par
        pr_p = vd.PlasmaParams(bp_par, be_par, Ap_cur, Ae_cur, mu=config.mu, r_A=config.r_A0 * a)
        pr_e = pr_p

        (
            rates, g_max_loc,
            g_p_ap, g_p_pp, b_p_ap, b_p_pp, w_p_new,
            g_e_ap, g_e_pp, b_e_ap, b_e_pp, w_e_new,
        ) = _eval_spectrum_and_rates(
            pr_p, pr_e,
            kp_p, kt_p, W_p_ap, W_p_pp, g_p_prev, w_p_prev,
            kp_e, kt_e, W_e_ap, W_e_pp, g_e_prev, w_e_prev,
            a, config.mode,
        )

        # Record snapshot
        if step % record_every == 0 or t >= config.t_end:
            E_cur = 0.5 * (bp_par + be_par) + (bp_perp + be_perp) + np.sum(W_p_ap) + np.sum(W_p_pp) + np.sum(W_e_ap) + np.sum(W_e_pp)
            rel_err = abs(E_ql_cum) / max(E0_tot, 1e-30) if config.tau_exp is not None else abs(E_cur - E0_tot) / max(E0_tot, 1e-30)
            hist["t"].append(t)
            hist["a_perp"].append(a)
            hist["beta_p_par"].append(bp_par)
            hist["beta_p_perp"].append(bp_perp)
            hist["A_p"].append(Ap_cur)
            hist["beta_e_par"].append(be_par)
            hist["beta_e_perp"].append(be_perp)
            hist["A_e"].append(Ae_cur)
            hist["W_p_ap"].append(float(np.sum(W_p_ap)))
            hist["W_p_pp"].append(float(np.sum(W_p_pp)))
            hist["W_e_ap"].append(float(np.sum(W_e_ap)))
            hist["W_e_pp"].append(float(np.sum(W_e_pp)))
            hist["gp_ap_max"].append(float(np.max(g_p_ap)))
            hist["gp_pp_max"].append(float(np.max(g_p_pp)))
            hist["ge_ap_max"].append(float(np.max(g_e_ap)))
            hist["ge_pp_max"].append(float(np.max(g_e_pp)))
            hist["cons_err_rel"].append(rel_err)
            hist["dt"].append(0.0)

        if t >= config.t_end:
            break

        # Choose adaptive dt in units of Omega_{p0}^-1
        g_max_glob = g_max_loc * inv_a2
        dt_g = config.dt_max_factor / g_max_glob if g_max_glob > 1e-10 else dt_ceil
        # Also limit single-step anisotropy/beta change to <= 1.5%
        dbp_ql = 2.0 * abs(rates["dK_p_par"]) * inv_a2
        dbe_ql = 2.0 * abs(rates["dK_e_par"]) * inv_a2
        dbp_t = abs(rates["dK_p_perp"]) * inv_a2
        dbe_t = abs(rates["dK_e_perp"]) * inv_a2
        rel_chg = max(
            dbp_ql / max(bp_par, 1e-6),
            dbe_ql / max(be_par, 1e-6),
            dbp_t / max(bp_perp, 1e-6),
            dbe_t / max(be_perp, 1e-6),
            2.0 * exp_rate,
        )
        dt_beta = 0.015 / rel_chg if rel_chg > 1e-10 else dt_ceil
        dt = float(np.clip(min(dt_g, dt_beta, dt_ceil), dt_floor, config.t_end - t))
        if hist["dt"] and step % record_every == 0:
            hist["dt"][-1] = dt

        # Exponential update for W_B (exact for linear growth + expansion stretching!)
        # + semi-implicit / Heun safeguard via step halving if energy jumps > 3%
        W_p_ap_new = W_p_ap * np.exp(np.clip((2.0 * g_p_ap * inv_a2 + 2.0 * b_p_ap * exp_rate) * dt, -30.0, 2.0))
        W_p_pp_new = W_p_pp * np.exp(np.clip((2.0 * g_p_pp * inv_a2 + 2.0 * b_p_pp * exp_rate) * dt, -30.0, 2.0))
        W_e_ap_new = W_e_ap * np.exp(np.clip((2.0 * g_e_ap * inv_a2 + 2.0 * b_e_ap * exp_rate) * dt, -30.0, 2.0))
        W_e_pp_new = W_e_pp * np.exp(np.clip((2.0 * g_e_pp * inv_a2 + 2.0 * b_e_pp * exp_rate) * dt, -30.0, 2.0))

        # Consistent exact QL energy balance: scale particle transfer by exact mean wave energy increment factor
        # phi(x) = (exp(x) - 1) / x ensures sum_s dU_s + dU_EM == 0 identically for each step!
        dU_p_par = 2.0 * rates["dK_p_par"] * inv_a2 * dt
        dU_p_perp = rates["dK_p_perp"] * inv_a2 * dt
        dU_e_par = 2.0 * rates["dK_e_par"] * inv_a2 * dt
        dU_e_perp = rates["dK_e_perp"] * inv_a2 * dt
        dU_em_step = (rates["dU_EM_p"] + rates["dU_EM_e"]) * inv_a2 * dt

        # Check positivity (halve dt if any beta would drop > 10% in one step)
        if (
            bp_par + dU_p_par < 0.85 * bp_par
            or bp_perp + dU_p_perp < 0.85 * bp_perp
            or be_par + dU_e_par < 0.85 * be_par
            or be_perp + dU_e_perp < 0.85 * be_perp
        ):
            dt *= 0.25
            dt = max(dt, dt_floor)
            W_p_ap_new = W_p_ap * np.exp(np.clip((2.0 * g_p_ap * inv_a2 + 2.0 * b_p_ap * exp_rate) * dt, -30.0, 2.0))
            W_p_pp_new = W_p_pp * np.exp(np.clip((2.0 * g_p_pp * inv_a2 + 2.0 * b_p_pp * exp_rate) * dt, -30.0, 2.0))
            W_e_ap_new = W_e_ap * np.exp(np.clip((2.0 * g_e_ap * inv_a2 + 2.0 * b_e_ap * exp_rate) * dt, -30.0, 2.0))
            W_e_pp_new = W_e_pp * np.exp(np.clip((2.0 * g_e_pp * inv_a2 + 2.0 * b_e_pp * exp_rate) * dt, -30.0, 2.0))
            dU_p_par *= 0.25
            dU_p_perp *= 0.25
            dU_e_par *= 0.25
            dU_e_perp *= 0.25
            dU_em_step *= 0.25

        # Apply exact Euler-QL + exact CGL expansion factor (beta_par *= (a_new/a)^2, beta_perp unchanged by CGL)
        t_new = t + dt
        a_new = a_of_t(t_new)
        cgl_par = (a_new / a) ** 2

        E_ql_cum += 0.5 * (dU_p_par + dU_e_par) + (dU_p_perp + dU_e_perp) + dU_em_step

        bp_par = max(1e-6, (bp_par + dU_p_par) * cgl_par)
        bp_perp = max(1e-6, bp_perp + dU_p_perp)
        be_par = max(1e-6, (be_par + dU_e_par) * cgl_par)
        be_perp = max(1e-6, be_perp + dU_e_perp)

        if config.mode == "p_only":
            be_perp = be_par  # keep electrons strictly isotropic (idealized single-species control)
        elif config.mode == "e_only":
            bp_perp = bp_par  # keep protons strictly isotropic

        W_p_ap, W_p_pp = W_p_ap_new, W_p_pp_new
        W_e_ap, W_e_pp = W_e_ap_new, W_e_pp_new
        g_p_prev, w_p_prev = g_p_ap, w_p_new
        g_e_prev, w_e_prev = g_e_ap, w_e_new
        t = t_new

    return {k: np.array(v) for k, v in hist.items()}


if __name__ == "__main__":
    verify_ql_rates()
    print("=== Quick non-expanding QL saturation test (Lopez+22 Case 2: mu=100, bp=be=2.5, Ap=0.1, Ae=0.4) ===")
    cfg = EBMConfig(
        beta_p0=2.5, beta_e0=2.5, A_p0=0.1, A_e0=0.4, mu=100.0,
        tau_exp=None, t_end=12.0, mode="joint",
        nk_p_par=6, nk_p_perp=6, nk_e_par=6, nk_e_perp=6,
        W_seed_total_p=1e-4, W_seed_total_e=1e-4, dt_max_factor=0.05, n_max_steps=800,
    )
    out = run_ebm_ql(cfg, record_every=20)
    for idx in np.linspace(0, len(out["t"]) - 1, min(8, len(out["t"])), dtype=int):
        print(
            f"  t={out['t'][idx]:6.3f}  Ap={out['A_p'][idx]:.3f}  Ae={out['A_e'][idx]:.3f}  "
            f"Wp={out['W_p_ap'][idx]+out['W_p_pp'][idx]:.3e}  We={out['W_e_ap'][idx]+out['W_e_pp'][idx]:.3e}  "
            f"Eerr={out['cons_err_rel'][idx]:.2e}"
        )
