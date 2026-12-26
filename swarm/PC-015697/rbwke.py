"""Resonance-broadened kinetic theory (helical EDQNM3) for energy transfer
from 3D inertial waves (k_z != 0) to 2D slow modes (k_z = 0) in rapidly
rotating incompressible Navier-Stokes turbulence.

Provides:
  1. Exact discrete-lattice RB-WKE transfer operator on the periodic box [0,2*pi]^3
     matching dns_rot.py (exact spherical dealiasing cutoff k <= kmax).
  2. Decomposition into:
       - T_{W->2D}(k_perp) = F_{W->2D}(k_perp) - 2 nu_eddy^{2D}(k_perp) E_2D(k_perp)
       - T_{W->w}(k_perp)  = F_{W->w}(k_perp)  - 2 nu_eddy^{w}(k_perp)  E_w(k_perp)
       - homochiral (s_p = s_q) vs heterochiral (s_p = -s_q) contributions
  3. Multiple parameter-free broadening closures Gamma_{kpq} = eta_k + eta_p + eta_q.
  4. High-precision axisymmetric continuum-limit quadrature (p_perp, p_z, phi).
"""
import numpy as np


def helical_vec_batch(kx, ky, kz):
    """Vectorized unit helical vector h_+(k) for arrays kx, ky, kz."""
    k2 = kx * kx + ky * ky + kz * kz
    k = np.sqrt(k2)
    kperp = np.sqrt(kx * kx + ky * ky)
    ks = np.where(k > 0, k, 1.0)
    kps = np.where(kperp > 0, kperp, 1.0)
    reg = kperp > 1e-12 * ks
    e1x = np.where(reg, -ky / kps, np.where(kz > 0, 1.0, -1.0))
    e1y = np.where(reg, kx / kps, 0.0)
    e1z = np.zeros_like(kx, dtype=float)
    e2x = np.where(reg, -kx * kz / (ks * kps), 0.0)
    e2y = np.where(reg, -ky * kz / (ks * kps), 1.0)
    e2z = np.where(reg, kperp / ks, 0.0)
    inv_s2 = 1.0 / np.sqrt(2.0)
    return (e2x - 1j * e1x) * inv_s2, (e2y - 1j * e1y) * inv_s2, (e2z - 1j * e1z) * inv_s2


def build_eta_field(kx, ky, kz, k, kperp, params, dns_data=None, closure="edqnm_std",
                    lam_edqnm=0.36, c_wt=1.0, eta_const=0.0):
    """Compute mode damping / decorrelation rate eta(k) for chosen closure."""
    k2 = k * k
    nu = params["nu"]
    nu_h = params.get("nu_h", 0.0)
    p_h = params.get("p_h", 4)
    alpha_all = params.get("alpha_all", 0.0)
    alpha_S = params.get("alpha_S", 0.0)
    alpha_H = params.get("alpha_H", 0.0)
    k_hypo = params.get("k_hypo", 2.5)
    Omega = params["Omega"]
    eps = params["eps"]

    is_slow = (kz == 0)
    D = nu * k2 + nu_h * (k2 ** p_h) + alpha_all
    if alpha_S > 0:
        D = D + np.where(is_slow, alpha_S, 0.0)
    if alpha_H > 0:
        k2s = np.where(k2 > 0, k2, 1.0)
        D = D + np.where((k > 0) & (k <= k_hypo), alpha_H / k2s, 0.0)

    if closure == "const":
        return np.full_like(k, eta_const, dtype=float)
    if closure == "linear_damp":
        return D
    if closure == "edqnm_std":
        # Classic Orszag/Pouquet EDQNM: eta(k) = D(k) + lam * sqrt(int_0^k p^2 E(p) dp)
        Ek = np.array(dns_data["Ek_3d"], dtype=float)
        kp_arr = np.arange(len(Ek), dtype=float)
        # Cumulative sum of p^2 E(p) up to shell int(round(k))
        cum = np.cumsum(kp_arr * kp_arr * Ek)
        idx = np.clip(np.rint(k).astype(int), 0, len(Ek) - 1)
        return D + lam_edqnm * np.sqrt(cum[idx])
    if closure == "edqnm_local":
        # Anisotropic/local eddy turnover: lam * sqrt(k^2 * E_shell(k))
        Ek = np.array(dns_data["Ek_3d"], dtype=float)
        idx = np.clip(np.rint(k).astype(int), 0, len(Ek) - 1)
        return D + lam_edqnm * np.sqrt(k2 * Ek[idx])
    if closure == "edqnm_rot_lin":
        # Rotation-reduced eddy damping (Cambon & Jacquin 1989 / Baerenzung style):
        # eta_nl = eta_0^2 / sqrt(eta_0^2 + (c_r * 2 Omega kz/k)^2) * ... wait,
        # actually standard EDQNM with effective damping tau^{-1} = sqrt(eta_edqnm^2 + (2 Omega kz/k)^2)
        # gives Lorentzian denominator eta_edqnm + i dw -> NO, adding Omega to eta makes it BROADER,
        # NOT narrower! The right rotation-modified eddy rate is eta_nl = eta_0 * eta_0 / sqrt(eta_0^2 + w_k^2)
        # (reduces triple-correlation nonlinear damping when wave period < eddy time, keeping D(k) floor!).
        Ek = np.array(dns_data["Ek_3d"], dtype=float)
        kp_arr = np.arange(len(Ek), dtype=float)
        cum = np.cumsum(kp_arr * kp_arr * Ek)
        idx = np.clip(np.rint(k).astype(int), 0, len(Ek) - 1)
        eta0 = lam_edqnm * np.sqrt(cum[idx])
        wk = 2.0 * Omega * np.abs(kz) / np.where(k > 0, k, 1.0)
        return D + eta0 * eta0 / np.sqrt(eta0 * eta0 + wk * wk + 1e-30)
    if closure == "sweeping":
        # Kraichnan (1964) random sweeping: eta(k) = D(k) + u_rms * k
        # Note: <u^2> = 2 E_tot, u_rms (1D) = sqrt(2/3 E_tot), |u|_rms = sqrt(2 E_tot).
        # Standard sweeping decorrelation C(k,tau) = exp(-0.5 * u_1d^2 * k^2 * tau^2)
        # gives 1/e decay rate u_1d * k / sqrt(2) = sqrt(E_tot / 3) * k, OR integral rate
        # sqrt(2/pi) * u_1d * k = sqrt(4/(3 pi) E_tot) * k! Use exact integral Gaussian rate!
        E_tot = dns_data["E_S"] + dns_data["E_W"]
        u_1d = np.sqrt(2.0 * E_tot / 3.0)
        # integral_0^inf exp(-0.5 u_1d^2 k^2 tau^2) dtau = sqrt(pi/2) / (u_1d k) => eta = sqrt(2/pi) u_1d k
        return D + np.sqrt(2.0 / np.pi) * u_1d * k
    if closure == "sweeping_3d":
        # Full rms velocity: eta = D(k) + sqrt(2 E_tot / 3) * k (1D rms * k)
        E_tot = dns_data["E_S"] + dns_data["E_W"]
        return D + np.sqrt(2.0 * E_tot / 3.0) * k
    if closure == "sweeping_aniso":
        # Separate sweeping by slow (horizontal) and wave velocities:
        # C(k,tau) = exp(-0.5 (u_S_h^2 kperp^2 + u_W_1d^2 k^2) tau^2)
        u_Sh2 = float(np.sum(dns_data["E2D_k"]))  # 0.5*2*E2D = E2D = <u_x^2 + u_y^2>/2 = <u_1d_S^2>!
        u_W1d2 = 2.0 * float(dns_data["E_W"]) / 3.0
        # Wait: add vertical slow sweeping u_Sz^2 kz^2 too!
        u_Sz2 = 2.0 * float(np.sum(dns_data["Ew_k"]))
        sig = np.sqrt(u_Sh2 * kperp * kperp + u_Sz2 * kz * kz + u_W1d2 * k2)
        return D + np.sqrt(2.0 / np.pi) * sig
    if closure == "wt_galtier":
        # Weak inertial-wave turbulence nonlinear rate:
        # tau_WT^{-1} = c_wt * sqrt(eps_W / Omega) * k_perp^{3/2} |k_z|^{-1/2}
        # For k_z = 0, use local 2D EDQNM turnover rate.
        eps_W = max(dns_data.get("eps_inj", eps) - dns_data.get("P_WS", 0.0), 1e-12)
        Ek = np.array(dns_data["E2D_k"], dtype=float) + np.array(dns_data["Ew_k"], dtype=float)
        kp_arr = np.arange(len(Ek), dtype=float)
        cumS = np.cumsum(kp_arr * kp_arr * Ek)
        idx = np.clip(np.rint(kperp).astype(int), 0, len(Ek) - 1)
        eta_S = lam_edqnm * np.sqrt(cumS[idx])
        kz_s = np.where(np.abs(kz) > 0, np.abs(kz), 1.0)
        eta_W = c_wt * np.sqrt(eps_W / max(Omega, 1e-12)) * (kperp ** 1.5) / np.sqrt(kz_s)
        # Cap wave rate by sqrt(eps * k^2)^{1/3} (critical balance / strong turbulence cap!)
        eta_cb = (eps * np.maximum(k2, 1.0)) ** (1.0 / 3.0)
        eta_W = np.minimum(eta_W, eta_cb)
        return D + np.where(is_slow, eta_S, eta_W)
    if closure == "edqnm_plus_sweep":
        # Combined EDQNM + sweeping? (Don't double count; provide sweeping_S + edqnm_W test)
        E_tot = dns_data["E_S"] + dns_data["E_W"]
        u_1d = np.sqrt(2.0 * E_tot / 3.0)
        return D + u_1d * k
    if closure == "sweep_slow_only":
        # Sweeping by slow 2D flow ONLY: sqrt(E_2D) * k_perp + D(k)
        u_Sh = np.sqrt(max(float(np.sum(dns_data["E2D_k"])), 0.0))
        return D + np.sqrt(2.0 / np.pi) * u_Sh * kperp
    raise ValueError(f"Unknown closure: {closure}")


def build_slow_k_representatives(kmax):
    """For each integer shell kp in 1..kmax, collect all slow lattice vectors
    (kx, ky, 0) with int(round(sqrt(kx^2+ky^2))) == kp, and pick representative
    vectors (actually, averaging over distinct angles in the shell or picking
    1 representative per symmetry orbit gives exact shell average!)."""
    k1 = np.arange(-kmax, kmax + 1)
    kx, ky = np.meshgrid(k1, k1, indexing="ij")
    kp = np.sqrt(kx * kx + ky * ky)
    kpi = np.rint(kp).astype(int)
    reps = {}
    for s in range(1, kmax + 1):
        m = (kpi == s) & (kp <= kmax)
        xs, ys = kx[m], ky[m]
        if len(xs) == 0:
            continue
        # Reduce by D4 symmetry (|kx| >= |ky| >= 0) to get exact unique orbits + weights!
        orbits = {}
        for x, y in zip(xs, ys):
            a, b = abs(int(x)), abs(int(y))
            if a < b:
                a, b = b, a
            orbits[(a, b)] = orbits.get((a, b), 0) + 1
        reps[s] = list(orbits.items())  # [((kx, ky), count), ...]
    return reps


def compute_discrete_transfer(dns_data, closure="edqnm_std", lam_edqnm=0.36, c_wt=1.0,
                              eta_const=0.0, use_exact_k_orbits=True,
                              use_all_k_orbits=False, include_eta_k=True,
                              eta_override_func=None, omega_override=None):
    """Compute EXACT discrete-lattice helical EDQNM3 wave->slow transfer spectrum:
       T_{W->2D}(k_perp), T_{W->w}(k_perp), split into:
         - F_{W->2D}, -2 nu_eddy^{2D} E_2D
         - F_{W->w},  -2 nu_eddy^{w}  E_w
         - homochiral (sp = sq) vs heterochiral (sp = -sq)
    using the exact axisymmetric DNS spectrum EW_pz, E2D_k, Ew_k and dealiasing kmax.
    """
    params = dns_data["params"]
    kmax = dns_data["kmax"]
    Omega = params["Omega"] if omega_override is None else omega_override
    EW_pz = np.array(dns_data["EW_pz"], dtype=float)
    cnt_pz = np.array(dns_data["cnt_pz"], dtype=float)
    E2D_k = np.array(dns_data["E2D_k"], dtype=float)
    Ew_k = np.array(dns_data["Ew_k"], dtype=float)
    cnt_s = np.array(dns_data["cnt_p_slow"], dtype=float)

    # Per-mode energy density q_W(kp, kz) (non-helical: q+ = q- = q_W)
    qW_table = np.where(cnt_pz > 0, EW_pz / np.where(cnt_pz > 0, cnt_pz, 1.0), 0.0)
    E2D_mode = np.where(cnt_s > 0, E2D_k / np.where(cnt_s > 0, cnt_s, 1.0), 0.0)
    Ew_mode = np.where(cnt_s > 0, Ew_k / np.where(cnt_s > 0, cnt_s, 1.0), 0.0)

    # Build full 3D lattice of wave modes p with |p| <= kmax and p_z != 0
    k1 = np.arange(-kmax, kmax + 1, dtype=float)
    Px, Py, Pz = np.meshgrid(k1, k1, k1, indexing="ij")
    P2 = Px * Px + Py * Py + Pz * Pz
    Pm = np.sqrt(P2)
    Pperp = np.sqrt(Px * Px + Py * Py)
    wmask = (Pm <= kmax) & (Pz != 0)
    px = Px[wmask]
    py = Py[wmask]
    pz = Pz[wmask]
    pm = Pm[wmask]
    pperp = Pperp[wmask]
    pi_p = np.rint(pperp).astype(int)
    pi_z = np.rint(np.abs(pz)).astype(int)
    qp_all = qW_table[pi_p, pi_z]
    # Keep only modes with non-negligible energy for speedup!
    # Wait: keep all modes with q > 0 so linear eddy-viscosity term is exact too (no missing q_p=0 modes;
    # wait if q_p == 0 AND q_q == 0 it contributes 0; if either q_p > 0 or q_q > 0 it contributes!).
    # Wait: let's just keep ALL wave modes (only ~38k for kmax=21!) for exactness!
    hp_x, hp_y, hp_z = helical_vec_batch(px, py, pz)
    wp_all = -2.0 * Omega * pz / pm  # for s_p = +1; for s_p = -1 it is -wp_all

    if eta_override_func is not None:
        eta_p_all = eta_override_func(px, py, pz, pm, pperp)
    else:
        eta_p_all = build_eta_field(px, py, pz, pm, pperp, params, dns_data,
                                    closure, lam_edqnm, c_wt, eta_const)

    # Precompute map from integer (ix, iy, iz) -> flat index? Even faster: evaluate q via lookup tables!
    nb = EW_pz.shape[0]
    eta_table_cache = None  # compute eta_q directly from formula (vectorized, trivial!)

    reps = build_slow_k_representatives(kmax)
    res = {
        "kp": np.arange(1, kmax + 1),
        "F_2D": np.zeros(kmax), "nu_2D": np.zeros(kmax), "T_2D": np.zeros(kmax),
        "F_w": np.zeros(kmax),  "nu_w": np.zeros(kmax),  "T_w": np.zeros(kmax),
        "T_2D_ho": np.zeros(kmax), "T_2D_he": np.zeros(kmax),
        "T_w_ho": np.zeros(kmax),  "T_w_he": np.zeros(kmax),
        "F_2D_ho": np.zeros(kmax), "F_2D_he": np.zeros(kmax),
        "nu_2D_ho": np.zeros(kmax), "nu_2D_he": np.zeros(kmax),
        "F_w_ho": np.zeros(kmax),  "F_w_he": np.zeros(kmax),
        "nu_w_ho": np.zeros(kmax), "nu_w_he": np.zeros(kmax),
    }

    for kp_shell in range(1, kmax + 1):
        orbits = reps.get(kp_shell, [])
        if not orbits:
            continue
        if not use_all_k_orbits:
            # Pick single representative closest to 22.5 deg (or first orbit) — fast!
            # Actually picking all orbits for kmax<=21 is only ~10x slower (~1-2 s total!); let's use exact orbits!
            if not use_exact_k_orbits:
                orbits = [(orbits[0][0], sum(c for _, c in orbits))]
        tot_cnt = sum(c for _, c in orbits)
        E2D_m = E2D_mode[kp_shell]
        Ew_m = Ew_mode[kp_shell]

        acc = {key: 0.0 for key in ["F_2D_ho", "F_2D_he", "L_2D_ho", "L_2D_he",
                                    "F_w_ho", "F_w_he", "L_w_ho", "L_w_he"]}
        for (kx_i, ky_i), o_cnt in orbits:
            kxv, kyv = float(kx_i), float(ky_i)
            kn = np.hypot(kxv, kyv)
            ehx, ehy = -kyv / kn, kxv / kn
            # q = -(k + p)
            qx = -(kxv + px)
            qy = -(kyv + py)
            qz = -pz
            qperp2 = qx * qx + qy * qy
            q2 = qperp2 + qz * qz
            qm = np.sqrt(q2)
            # Keep only valid dealiased q modes (|q| <= kmax, pz != 0 already)
            valid = qm <= kmax
            if not np.any(valid):
                continue
            qxv, qyv, qzv = qx[valid], qy[valid], qz[valid]
            qmv = qm[valid]
            qpv = np.sqrt(qperp2[valid])
            pxv, pyv, pzv, pmv = px[valid], py[valid], pz[valid], pm[valid]
            qp = qp_all[valid]
            qq = qW_table[np.rint(qpv).astype(int), np.rint(np.abs(qzv)).astype(int)]
            # Skip pairs where both qp and qq are zero
            nz = (qp > 0) | (qq > 0)
            if not np.any(nz):
                continue
            qxv, qyv, qzv, qmv, qpv = qxv[nz], qyv[nz], qzv[nz], qmv[nz], qpv[nz]
            pxv, pyv, pzv, pmv = pxv[nz], pyv[nz], pzv[nz], pmv[nz]
            qp, qq = qp[nz], qq[nz]
            hpx_v, hpy_v, hpz_v = hp_x[valid][nz], hp_y[valid][nz], hp_z[valid][nz]
            hqx_v, hqy_v, hqz_v = helical_vec_batch(qxv, qyv, qzv)
            wp_v = wp_all[valid][nz]
            wq_v = -2.0 * Omega * qzv / qmv
            ep_eta = eta_p_all[valid][nz]
            if eta_override_func is not None:
                eq_eta = eta_override_func(qxv, qyv, qzv, qmv, qpv)
                ek_eta = float(eta_override_func(np.array([kxv]), np.array([kyv]), np.array([0.0]),
                                                 np.array([kn]), np.array([kn]))[0]) if include_eta_k else 0.0
            else:
                eq_eta = build_eta_field(qxv, qyv, qzv, qmv, qpv, params, dns_data,
                                         closure, lam_edqnm, c_wt, eta_const)
                ek_eta = float(build_eta_field(np.array([kxv]), np.array([kyv]), np.array([0.0]),
                                               np.array([kn]), np.array([kn]), params, dns_data,
                                               closure, lam_edqnm, c_wt, eta_const)[0]) if include_eta_k else 0.0
            Gamma = ek_eta + ep_eta + eq_eta

            # Exact projection onto eh = (-ky/k, kx/k, 0) and ez = (0, 0, 1):
            # Note: for k = (kx, ky, 0): curl(eh) = i k x eh = +i k ez; curl(ez) = i k x ez = -i k eh!
            # Check our basis identity: h_s(k) = (e2 - i s eh)/sqrt(2), e2 = ez, i k x h_s = s k h_s
            # => i k x (ez - i s eh) = s k (ez - i s eh) => i k x ez = -i k eh, i k x eh = +i k ez!
            # Check! (-ky, kx, 0) x (kx, ky, 0) = (0, 0, -k^2) => (kx, ky, 0) x eh = +k ez => i k x eh = i k ez! EXACT!
            # And for -k: (-i k x eh) = -i k ez, (-i k x ez) = +i k eh!
            # For real evec in {eh, ez}:
            #   Me = 0.5 * (sq*q - sp*p) * e . (hp^{sp*} x hq^{sq*})
            #   Mp = 0.5 * hp^{sp*} . ( hq^{sq*} x (-i k x e) - sq*q * hq^{sq*} x e )
            #   Mq = 0.5 * hq^{sq*} . ( e x (sp*p * hp^{sp*}) - (-i k x e) x hp^{sp*} )
            # Wait: check signs of Mp, Mq against M_coeff(p,q,k,sp,sq,sk)!!
            # Recall: M_coeff(p,q,k) = 0.5*(sk*k - sq*q) hp*.(hq* x hk*)
            #         = 0.5 * hp*.( hq* x (sk*k*hk*) - sq*q * (hq* x hk*) ).
            # Since i k x hk* = -sk*k*hk*, we have sk*k*hk* = -i k x hk*! EXACT!
            # And M_coeff(q,k,p) = 0.5*(sp*p - sk*k) hq*.(hk* x hp*)
            #         = 0.5 * hq*.( sp*p * (hk* x hp*) - (-i k x hk*) x hp* )! EXACT!
            # And for a linear combination Q_k = 2 E2D |eh><eh| + 2 Ew |ez><ez|, the contribution to
            # dE_e/dt per ordered pair (p, q) in sum_p is:
            #   2.0 * L * Re( Me * [ Me* qp qq + Mp* (2 E_e) qq + Mq* (2 E_e) qp ] )
            # Let's double check factor of 2 against test_triad_norm.py!
            # In test_triad_norm.py (ONE unordered pair {p,q}, M_eff = 2 M_coeff):
            #   T_a^{s1,s2} = sum_{sb,sc} M_eff * [ M_eff* qb qc + Mb_eff* qa qc + Mc_eff* qa qb ] * L + c.c.
            #   = 8 L Re( M * [ M* qb qc + Mb* qa qc + Mc* qa qb ] )  (for diagonal Q_k, or evec basis!)
            #   dE_e = 0.5 * T_e = 4 L Re( M * [...] ) per unordered pair {p,q}
            #   = 2 L Re( M * [...] ) per ordered pair (p, q) in sum_p! EXACT!
            # Wait: check cross-term between eh and ez? By z-reflection symmetry sum over ±pz kills it!
            # Also remember Q_e = 2 * E_e (since E_e = 0.5 <|u_e|^2> = 0.5 Q_e)!
            # Test factor 2 with equilibrium: E2D = Ew = 0.5 => Q_e = 1.0, qp = qq = 1.0:
            #   Me* + Mp* + Mq* = 0 identically! So pump + 2 * lin * 0.5 = 0 => lin = -pump! EXACT!

            # Since mirror symmetry (sp, sq) -> (-sp, -sq) gives identical real part,
            # sum ONLY (sp=+1, sq=+1) [homochiral] and (sp=+1, sq=-1) [heterochiral] and multiply by 2!
            for kind, sq_sgn in [("ho", +1), ("he", -1)]:
                sp = +1
                sq = sq_sgn
                # h_p^* = conj(h_+); h_q^* = conj(h_+) if sq=+1 else h_+
                apx, apy, apz = np.conj(hpx_v), np.conj(hpy_v), np.conj(hpz_v)
                if sq == +1:
                    aqx, aqy, aqz = np.conj(hqx_v), np.conj(hqy_v), np.conj(hqz_v)
                else:
                    aqx, aqy, aqz = hqx_v, hqy_v, hqz_v
                dw = wp_v + sq * wq_v
                L = Gamma / (Gamma * Gamma + dw * dw)

                # cx = hp* x hq*
                cxx = apy * aqz - apz * aqy
                cxy = apz * aqx - apx * aqz
                cxz = apx * aqy - apy * aqx
                fac_k = 0.5 * (sq * qmv - sp * pmv)

                # --- Target 1: 2D horizontal (e = eh = (ehx, ehy, 0), -i k x eh = -i k ez) ---
                Me_h = fac_k * (ehx * cxx + ehy * cxy)
                # hq* x (-i k ez) - sq*q * (hq* x eh)
                # hq* x ez = (aqy, -aqx, 0)
                # hq* x eh = (-aqz*ehy, aqz*ehx, aqx*ehy - aqy*ehx)
                vpx = (-1j * kn) * aqy - sq * qmv * (-aqz * ehy)
                vpy = (-1j * kn) * (-aqx) - sq * qmv * (aqz * ehx)
                vpz = -sq * qmv * (aqx * ehy - aqy * ehx)
                Mp_h = 0.5 * (apx * vpx + apy * vpy + apz * vpz)
                # eh x (sp*p hp*) - (-i k ez) x hp*
                # eh x hp* = (ehy*apz, -ehx*apz, ehx*apy - ehy*apx)
                # ez x hp* = (-apy, apx, 0)
                vqx = sp * pmv * (ehy * apz) + (1j * kn) * (-apy)
                vqy = sp * pmv * (-ehx * apz) + (1j * kn) * apx
                vqz = sp * pmv * (ehx * apy - ehy * apx)
                Mq_h = 0.5 * (aqx * vqx + aqy * vqy + aqz * vqz)

                # Factor 2 (for (p,q) ordered) * 2 (for (-sp,-sq) mirror pair) = 4!
                f_h = 4.0 * float(np.sum(L * (np.abs(Me_h) ** 2) * qp * qq))
                # Coefficient of E2D_m (since Q_h = 2 E2D_m):
                l_h = 4.0 * float(np.sum(L * np.real(Me_h * (np.conj(Mp_h) * qq + np.conj(Mq_h) * qp)) * 2.0))
                acc[f"F_2D_{kind}"] += o_cnt * f_h
                acc[f"L_2D_{kind}"] += o_cnt * l_h

                # --- Target 2: Vertical slow mode (e = ez = (0,0,1), -i k x ez = +i k eh) ---
                Me_w = fac_k * cxz
                # hq* x (+i k eh) - sq*q * (hq* x ez)
                # hq* x eh = (-aqz*ehy, aqz*ehx, aqx*ehy - aqy*ehx)
                # hq* x ez = (aqy, -aqx, 0)
                wpx = (1j * kn) * (-aqz * ehy) - sq * qmv * aqy
                wpy = (1j * kn) * (aqz * ehx) - sq * qmv * (-aqx)
                wpz = (1j * kn) * (aqx * ehy - aqy * ehx)
                Mp_w = 0.5 * (apx * wpx + apy * wpy + apz * wpz)
                # ez x (sp*p hp*) - (+i k eh) x hp*
                wqx = sp * pmv * (-apy) - (1j * kn) * (ehy * apz)
                wqy = sp * pmv * apx - (1j * kn) * (-ehx * apz)
                wqz = -(1j * kn) * (ehx * apy - ehy * apx)
                Mq_w = 0.5 * (aqx * wqx + aqy * wqy + aqz * wqz)

                f_w = 4.0 * float(np.sum(L * (np.abs(Me_w) ** 2) * qp * qq))
                l_w = 4.0 * float(np.sum(L * np.real(Me_w * (np.conj(Mp_w) * qq + np.conj(Mq_w) * qp)) * 2.0))
                acc[f"F_w_{kind}"] += o_cnt * f_w
                acc[f"L_w_{kind}"] += o_cnt * l_w

        # Convert per-mode averages to shell-integrated transfers (multiply by cnt_s[kp_shell])
        scale = cnt_s[kp_shell] / max(tot_cnt, 1)
        idx = kp_shell - 1
        for kind in ["ho", "he"]:
            F2 = acc[f"F_2D_{kind}"] * scale
            L2 = acc[f"L_2D_{kind}"] * scale  # T = F + L * E_mode = F - 2 nu_eddy E_shell (with nu_eddy = -L_mode/2)
            Fw = acc[f"F_w_{kind}"] * scale
            Lw = acc[f"L_w_{kind}"] * scale
            res[f"F_2D_{kind}"][idx] = F2
            res[f"nu_2D_{kind}"][idx] = -0.5 * acc[f"L_2D_{kind}"] / max(tot_cnt, 1)
            res[f"T_2D_{kind}"][idx] = F2 + L2 * E2D_m
            res[f"F_w_{kind}"][idx] = Fw
            res[f"nu_w_{kind}"][idx] = -0.5 * acc[f"L_w_{kind}"] / max(tot_cnt, 1)
            res[f"T_w_{kind}"][idx] = Fw + Lw * Ew_m

        res["F_2D"][idx] = res["F_2D_ho"][idx] + res["F_2D_he"][idx]
        res["nu_2D"][idx] = res["nu_2D_ho"][idx] + res["nu_2D_he"][idx]
        res["T_2D"][idx] = res["T_2D_ho"][idx] + res["T_2D_he"][idx]
        res["F_w"][idx] = res["F_w_ho"][idx] + res["F_w_he"][idx]
        res["nu_w"][idx] = res["nu_w_ho"][idx] + res["nu_w_he"][idx]
        res["T_w"][idx] = res["T_w_ho"][idx] + res["T_w_he"][idx]

    return res


def compute_continuum_transfer(kperp_vals, EW_func, E2D_func, Ew_func, eta_func,
                               Omega, pperp_max, pz_max, pz_min=0.0,
                               Np=48, Nz=48, Nphi=48,
                               box_L=2.0 * np.pi, mode="GL"):
    """High-precision continuum-limit axisymmetric RB-WKE integral for T_{W->2D}(k_perp)
    and T_{W->w}(k_perp) (density per unit shell dk_perp: multiplied by 2*pi*k_perp,
    and per unit box volume factor (L/(2*pi))^3 -> 1 for L=2*pi!).

    Evaluates:
      T_{W->e}(k_perp) = (2 pi k_perp) * int_0^{pperp_max} p_perp dp_perp
                         * 2 int_{pz_min}^{pz_max} dp_z
                         * 2 int_0^{pi} dphi * integrand(k_perp, p_perp, p_z, phi)
    where p = (p_perp cos phi, p_perp sin phi, p_z), q = -(k + p), k = (k_perp, 0, 0).
    Note: for L=2*pi, sum_p <-> int d^3p (dk=1), and sum_{|k|=kperp} <-> 2*pi*k_perp dk_perp!
    """
    from numpy.polynomial.legendre import leggauss

    # Quadrature nodes on [0, pperp_max], [pz_min, pz_max], [0, pi]
    xp, wp_gl = leggauss(Np)
    pp_nodes = 0.5 * pperp_max * (xp + 1.0)
    pp_w = 0.5 * pperp_max * wp_gl

    xz, wz_gl = leggauss(Nz)
    pz_nodes = pz_min + 0.5 * (pz_max - pz_min) * (xz + 1.0)
    pz_w = 0.5 * (pz_max - pz_min) * wz_gl

    # Periodic/even integral on [0, pi]: midpoint rule is spectrally accurate for smooth periodic functions,
    # and GL handles endpoint clustering if sharp! Use GL for general robustness.
    if mode == "GL":
        xf, wf_gl = leggauss(Nphi)
        phi_nodes = 0.5 * np.pi * (xf + 1.0)
        phi_w = 0.5 * np.pi * wf_gl
    else:
        phi_nodes = (np.arange(Nphi) + 0.5) * (np.pi / Nphi)
        phi_w = np.full(Nphi, np.pi / Nphi)

    PP, PZ, PHI = np.meshgrid(pp_nodes, pz_nodes, phi_nodes, indexing="ij")
    W3 = (pp_w[:, None, None] * PP) * pz_w[None, :, None] * phi_w[None, None, :] * 4.0
    # Factor 4 = 2 (for pz < 0) * 2 (for phi in (pi, 2*pi))!

    px = PP * np.cos(PHI)
    py = PP * np.sin(PHI)
    pz = PZ
    pm = np.sqrt(PP * PP + pz * pz)
    qp = EW_func(PP, pz)
    ep_eta = eta_func(PP, pz)
    hpx, hpy, hpz = helical_vec_batch(px, py, pz)
    apx, apy, apz = np.conj(hpx), np.conj(hpy), np.conj(hpz)
    wp = -2.0 * Omega * pz / pm

    nk = len(kperp_vals)
    out = {k: np.zeros(nk) for k in ["F_2D", "nu_2D", "T_2D", "F_w", "nu_w", "T_w",
                                     "F_2D_ho", "F_2D_he", "nu_2D_ho", "nu_2D_he",
                                     "T_2D_ho", "T_2D_he", "T_w_ho", "T_w_he"]}
    for ik, kp_val in enumerate(kperp_vals):
        kn = float(kp_val)
        ehx, ehy = 0.0, 1.0  # k = (kn, 0, 0) => eh = (0, 1, 0)
        qx = -(kn + px)
        qy = -py
        qz = -pz
        qpv = np.sqrt(qx * qx + qy * qy)
        qmv = np.sqrt(qpv * qpv + qz * qz)
        qq = EW_func(qpv, np.abs(qzv := qz))
        eq_eta = eta_func(qpv, np.abs(qzv))
        ek_eta = float(eta_func(np.array([kn]), np.array([0.0]))[0])
        Gamma = ek_eta + ep_eta + eq_eta

        hqx, hqy, hqz = helical_vec_batch(qx, qy, qz)
        wq = -2.0 * Omega * qz / qmv
        E2D_m = float(E2D_func(kn))
        Ew_m = float(Ew_func(kn))
        shell_fac = 2.0 * np.pi * kn

        for kind, sq in [("ho", +1), ("he", -1)]:
            if sq == +1:
                aqx, aqy, aqz = np.conj(hqx), np.conj(hqy), np.conj(hqz)
            else:
                aqx, aqy, aqz = hqx, hqy, hqz
            dw = wp + sq * wq
            L = Gamma / (Gamma * Gamma + dw * dw)

            cxx = apy * aqz - apz * aqy
            cxy = apz * aqx - apx * aqz
            cxz = apx * aqy - apy * aqx
            fac_k = 0.5 * (sq * qmv - pm)

            # eh = (0, 1, 0):
            Me_h = fac_k * cxy
            vpx = (-1j * kn) * aqy + sq * qmv * aqz
            vpy = (1j * kn) * aqx
            vpz = -sq * qmv * aqx
            Mp_h = 0.5 * (apx * vpx + apy * vpy + apz * vpz)
            vqx = pm * apz - (1j * kn) * apy
            vqy = (1j * kn) * apx
            vqz = -pm * apx
            Mq_h = 0.5 * (aqx * vqx + aqy * vqy + aqz * vqz)

            fh_mode = 4.0 * float(np.sum(W3 * L * (np.abs(Me_h) ** 2) * qp * qq))
            lh_mode = 4.0 * float(np.sum(W3 * L * np.real(Me_h * (np.conj(Mp_h) * qq + np.conj(Mq_h) * qp)) * 2.0))

            # ez = (0, 0, 1):
            Me_w = fac_k * cxz
            wpx = (-1j * kn) * aqz - sq * qmv * aqy
            wpy = sq * qmv * aqx
            wpz = (1j * kn) * aqx
            Mp_w = 0.5 * (apx * wpx + apy * wpy + apz * wpz)
            wqx = -pm * apy - (1j * kn) * apz
            wqy = pm * apx
            wqz = (1j * kn) * apx
            Mq_w = 0.5 * (aqx * wqx + aqy * wqy + aqz * wqz)

            fw_mode = 4.0 * float(np.sum(W3 * L * (np.abs(Me_w) ** 2) * qp * qq))
            lw_mode = 4.0 * float(np.sum(W3 * L * np.real(Me_w * (np.conj(Mp_w) * qq + np.conj(Mq_w) * qp)) * 2.0))

            out[f"F_2D_{kind}"][ik] = shell_fac * fh_mode
            out[f"nu_2D_{kind}"][ik] = -0.5 * lh_mode
            out[f"T_2D_{kind}"][ik] = shell_fac * (fh_mode + lh_mode * E2D_m)
            out[f"T_w_{kind}"][ik] = shell_fac * (fw_mode + lw_mode * Ew_m)
            out["F_2D"][ik] += shell_fac * fh_mode
            out["nu_2D"][ik] += -0.5 * lh_mode
            out["T_2D"][ik] += shell_fac * (fh_mode + lh_mode * E2D_m)
            out["F_w"][ik] += shell_fac * fw_mode
            out["nu_w"][ik] += -0.5 * lw_mode
            out["T_w"][ik] += shell_fac * (fw_mode + lw_mode * Ew_m)
    return out
