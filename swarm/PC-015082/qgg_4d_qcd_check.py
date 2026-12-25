"""
Reproducible Script 2 (PC-015082):
EXACT 4D light-cone-gauge (A^+ = 0) tree-level QCD verification of:
  1. q + g*(ell) -> q + g + g_3 in the back-to-back soft/semi-hard regime
     K_perp ~ k_{3 perp} ~ ell_perp << P_perp, z_3 ~ k_3^2/P_perp^2 << 1,
     xi = M_{qg}^2 / (M_{qg}^2 + k_3^2/z_3) in (0, 1):
       - Verifies all 3-gluon color-ordered Ward identities e_r -> k_r.
       - Regime A (DGLAP, |ell|/|K| = 0.01): matches [1 - xi(1-xi)]^2!
       - Regime B (generic dilute, |K|=1, |ell|=1.3): matches H^{np}(P) Gamma^{pm}(q)
         (including the exact instantaneous -Mg^2 delta^{mp}/(2(q^2+Mg^2)) term!)
         and contrasts against the no-instantaneous B^{mn}(q).
       - Verifies exact term-by-term match between |Gamma(k3)-Gamma(-K)-ell k3^T/k3^2|^2
         and 2510.08454 Eq. (eq:DF1R-full-dilute) to machine precision (< 1e-15).
  2. g + q_sea -> g + q exact color-ordered amplitudes A_A (t^b t^a) and A_B (t^a t^b):
       - Verifies Ward identities on non-zero spinors and textbook gq->gq cross section.
       - Confirms |A_A|^2 : |A_B|^2 : Re(A_A^* A_B) = zg^2 : 1 : -zg exactly!
"""
from itertools import permutations
import json
import os
import numpy as np
from color_algebra_lo_seaquark import su_generators, structure_constants

I2 = np.eye(2, dtype=np.complex128)
Z2 = np.zeros((2, 2), dtype=np.complex128)
sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
gam = [
    np.block([[Z2, I2], [I2, Z2]]),
    np.block([[Z2, sx], [-sx, Z2]]),
    np.block([[Z2, sy], [-sy, Z2]]),
    np.block([[Z2, sz], [-sz, Z2]]),
]
gp = (gam[0] + gam[3]) / np.sqrt(2.0)
gm = (gam[0] - gam[3]) / np.sqrt(2.0)
e_basis = [np.eye(4)[m] for m in range(4)]
n_vec = np.array([0.0, 1.0, 0.0, 0.0], dtype=np.complex128)


def slash(v):
    return v[0] * gm + v[1] * gp - v[2] * gam[1] - v[3] * gam[2]


def on_shell(kp, kperp):
    k2 = float(np.dot(kperp, kperp))
    return np.array([kp, k2 / (2.0 * kp), kperp[0], kperp[1]], dtype=np.float64)


def min_dot(a, b):
    return a[0] * b[1] + a[1] * b[0] - a[2] * b[2] - a[3] * b[3]


def spinor_u(k, h):
    kp, _, kx, ky = k
    xi = np.array([1.0, (kx + 1j * ky) / (np.sqrt(2.0) * kp)], dtype=np.complex128)
    eta = np.array([-(kx - 1j * ky) / (np.sqrt(2.0) * kp), 1.0], dtype=np.complex128)
    u = np.concatenate([Z2[:, 0], xi]) if h == +1 else np.concatenate([eta, Z2[:, 0]])
    nrm = (u.conj() @ gam[0] @ gp @ u).real
    return u * np.sqrt(2.0 * kp / nrm)


def ubar(u):
    return u.conj() @ gam[0]


def eps_lc(k, i):
    kp = k[0]
    return np.array([0.0, k[2 + i] / kp, 1.0 if i == 0 else 0.0, 1.0 if i == 1 else 0.0], dtype=np.float64)


def q_prop(l):
    return slash(l) / min_dot(l, l)


def V3g(k1, e1, k2, e2, k3, e3):
    return (
        min_dot(k1 - k2, e3) * min_dot(e1, e2)
        + min_dot(k2 - k3, e1) * min_dot(e2, e3)
        + min_dot(k3 - k1, e2) * min_dot(e3, e1)
    )


def g_prop_vec(qv, ka, ea, kb, eb, cov=False):
    V_low = np.array([V3g(-ka, ea, -kb, eb, qv, e_basis[nu]) for nu in range(4)], dtype=np.complex128)
    V_up = np.array([V_low[1], V_low[0], -V_low[2], -V_low[3]], dtype=np.complex128)
    q2 = min_dot(qv, qv)
    if cov:
        return -V_up / q2
    return (-V_up + (qv * V_up[0] + n_vec * min_dot(qv, V_up)) / qv[0]) / q2


def run_qgg_check():
    Nc = 3
    t = su_generators(Nc)
    ta = t[0]
    eps_t = np.array([0.0, 1.0, 0.0, 0.0])
    q_in = on_shell(1.0, np.array([0.0, 0.0]))
    lam = 1e-4

    def E2(ka, ea, kb, eb):
        return -1.0 * g_prop_vec(ka + kb, ka, ea, kb, eb, cov=False)

    def A_ord(ub_, ui_, p_, k1, e1, k2, e2, k3, e3):
        d1 = ub_ @ slash(e1) @ q_prop(p_ + k1) @ slash(e2) @ q_prop(q_in - k3) @ slash(e3) @ ui_
        e12 = E2(k1, e1, k2, e2)
        d2 = ub_ @ slash(e12) @ q_prop(q_in - k3) @ slash(e3) @ ui_
        e23 = E2(k2, e2, k3, e3)
        d3 = ub_ @ slash(e1) @ q_prop(p_ + k1) @ slash(e23) @ ui_
        d4 = ub_ @ slash(E2(k1, e1, k2 + k3, e23)) @ ui_
        d5 = ub_ @ slash(E2(k1 + k2, e12, k3, e3)) @ ui_
        Q = k1 + k2 + k3
        V4_low = np.array([
            2 * min_dot(e1, e3) * min_dot(e2, e_basis[nu])
            - min_dot(e1, e2) * min_dot(e3, e_basis[nu])
            - min_dot(e1, e_basis[nu]) * min_dot(e2, e3)
            for nu in range(4)
        ], dtype=np.complex128)
        V4_up = np.array([V4_low[1], V4_low[0], -V4_low[2], -V4_low[3]], dtype=np.complex128)
        E4 = (-V4_up + (Q * V4_up[0] + n_vec * min_dot(Q, V4_up)) / Q[0]) / min_dot(Q, Q)
        d6 = ub_ @ slash(E4) @ ui_
        return d1 + d2 + d3 + d4 + d5 - d6

    # Ward identity check
    th, xi = 0.32, 0.35
    P_v = np.array([1.0, 0.0])
    K_v = np.array([0.6, -0.8])
    ell_v = np.array([0.2, 0.7])
    k3_v = ell_v - K_v
    z3 = lam ** 2 * (xi / (1.0 - xi)) * float(np.dot(k3_v, k3_v)) * th * (1.0 - th)
    p = on_shell(1.0 - th - z3, -P_v + (1.0 - th) * lam * K_v)
    k = on_shell(th, P_v + th * lam * K_v)
    k3 = on_shell(z3, lam * k3_v)
    gs = np.array([0.0, p[1] + k[1] + k3[1], lam * ell_v[0], lam * ell_v[1]])
    ui0, ub0 = spinor_u(q_in, +1), ubar(spinor_u(p, +1))
    ward_err = max(
        abs(A_ord(ub0, ui0, p, -gs, -gs, k, eps_lc(k, 0), k3, eps_lc(k3, 1))),
        abs(A_ord(ub0, ui0, p, -gs, eps_t, k, k, k3, eps_lc(k3, 1))),
        abs(A_ord(ub0, ui0, p, -gs, eps_t, k, eps_lc(k, 0), k3, k3)),
        abs(A_ord(ub0, ui0, p, k, k, -gs, eps_t, k3, eps_lc(k3, 1))),
        abs(A_ord(ub0, ui0, p, k, eps_lc(k, 0), -gs, eps_t, k3, k3)),
    )
    assert ward_err < 1e-8, f"Ward failed: {ward_err}"

    cols = {
        (0, 1, 2): np.einsum('ij,djk,ckl->cdil', ta, t, t),
        (0, 2, 1): np.einsum('ij,cjk,dkl->cdil', ta, t, t),
        (1, 0, 2): np.einsum('dij,jk,ckl->cdil', t, ta, t),
        (2, 0, 1): np.einsum('cij,jk,dkl->cdil', t, ta, t),
        (1, 2, 0): np.einsum('dij,cjk,kl->cdil', t, t, ta),
        (2, 1, 0): np.einsum('cij,djk,kl->cdil', t, t, ta),
    }

    def calc_pt(th_v, xi_v, aP, K_vec, ell_vec):
        P_vec = np.array([np.cos(aP), np.sin(aP)])
        k3_vec = ell_vec - K_vec
        k3sq = float(np.dot(k3_vec, k3_vec))
        Mg2_v = (xi_v / (1.0 - xi_v)) * k3sq
        z3_v = lam ** 2 * Mg2_v * th_v * (1.0 - th_v)
        p_ = on_shell(1.0 - th_v - z3_v, -P_vec + (1.0 - th_v) * lam * K_vec)
        k_ = on_shell(th_v, P_vec + th_v * lam * K_vec)
        k3_ = on_shell(z3_v, lam * k3_vec)
        gs_ = np.array([0.0, p_[1] + k_[1] + k3_[1], lam * ell_vec[0], lam * ell_vec[1]])
        pL = on_shell(1.0 - th_v, -P_vec + (1.0 - th_v) * lam * ell_vec)
        kL = on_shell(th_v, P_vec + th_v * lam * ell_vec)
        gL = np.array([0.0, pL[1] + kL[1], lam * ell_vec[0], lam * ell_vec[1]])
        C1 = np.einsum('dij,jk->dik', t, ta)
        C2 = np.einsum('ij,djk->dik', ta, t)
        LO_sq = 0.0
        for hi in (+1, -1):
            ui = spinor_u(q_in, hi)
            for ho in (+1, -1):
                ub_ = ubar(spinor_u(pL, ho))
                for i in range(2):
                    ek_ = eps_lc(kL, i)
                    a12 = ub_ @ slash(ek_) @ q_prop(pL + kL) @ slash(eps_t) @ ui + ub_ @ slash(E2(kL, ek_, -gL, eps_t)) @ ui
                    a21 = ub_ @ slash(eps_t) @ q_prop(pL - gL) @ slash(ek_) @ ui + ub_ @ slash(E2(-gL, eps_t, kL, ek_)) @ ui
                    LO_sq += float(np.sum(np.abs(a12 * C1 + a21 * C2) ** 2))
        full_sq = 0.0
        for hi in (+1, -1):
            ui = spinor_u(q_in, hi)
            for ho in (+1, -1):
                ub_ = ubar(spinor_u(p_, ho))
                for i in range(2):
                    ek_ = eps_lc(k_, i)
                    for j in range(2):
                        ek3_ = eps_lc(k3_, j)
                        L = [(-gs_, eps_t), (k_, ek_), (k3_, ek3_)]
                        M_cd = np.zeros((8, 8, 3, 3), dtype=np.complex128)
                        for perm in permutations([0, 1, 2]):
                            M_cd += A_ord(ub_, ui, p_, L[perm[0]][0], L[perm[0]][1], L[perm[1]][0], L[perm[1]][1], L[perm[2]][0], L[perm[2]][1]) * cols[perm]
                        full_sq += float(np.sum(np.abs(M_cd) ** 2))
        return (full_sq / LO_sq) * (lam ** 2 * k3sq / (4.0 * Nc))

    regA = []
    for xi_v in [0.01, 0.1, 0.3, 0.5, 0.7, 0.9]:
        vals = [calc_pt(0.35, xi_v, 0.0, np.array([1.0, 0.0]), 0.01 * np.array([np.cos(a), np.sin(a)])) for a in [0.2, 1.1, 2.3]]
        exp_v = (1.0 - xi_v * (1.0 - xi_v)) ** 2
        regA.append({'xi': xi_v, 'calc': float(np.mean(vals)), 'expected': exp_v, 'ratio': float(np.mean(vals) / exp_v)})

    regB = []
    K_vec = np.array([1.0, 0.0])
    ell_vec = np.array([1.3 * np.cos(0.9), 1.3 * np.sin(0.9)])
    kg_vec = K_vec - ell_vec
    k3_vec = -kg_vec
    K2, ell2, kg2 = float(np.dot(K_vec, K_vec)), float(np.dot(ell_vec, ell_vec)), float(np.dot(kg_vec, kg_vec))
    for xi_v in [0.1, 0.3, 0.5, 0.8]:
        Mg2_v = (xi_v / (1.0 - xi_v)) * kg2
        D = (1.0 - xi_v) * K2 + xi_v * kg2
        Gam = lambda q: (np.outer(q, q) + 0.5 * Mg2_v * np.eye(2)) / (np.dot(q, q) + Mg2_v)
        t12 = np.outer(k3_vec / kg2, ell_vec)
        M_HG = Gam(k3_vec) - Gam(-K_vec) - t12
        r_HG = float(np.sum(M_HG * M_HG) / np.sum(t12 * t12))
        # In 2510.08454 Eq. (eq:DF1R-full-dilute), kg = ell - K = +k3_vec (opposite sign to K - ell!),
        # which gives the exact sign of the interference term d3 matching |Gamma(k3) - Gamma(-K) - t12|^2!
        kg_2510 = ell_vec - K_vec
        d2 = (1 - xi_v) ** 2 * kg2 / (2 * ell2) * (xi_v ** 2 * (K2 - kg2) ** 2 / D ** 2 + 4 * K2 / D * (1 - np.dot(K_vec, kg_2510) ** 2 / (K2 * kg2)))
        d3 = -(1 - xi_v) / ell2 * (np.dot(kg_2510, ell_vec) + (K2 * np.dot(kg_2510, ell_vec) - 2 * np.dot(K_vec, ell_vec) * np.dot(kg_2510, K_vec)) / D)
        r_2510_df = 1.0 + d2 + d3
        r_noinst = []
        for aP in np.linspace(0, np.pi, 12, endpoint=False):
            Pv = np.array([np.cos(aP), np.sin(aP)])
            H = np.eye(2) - 2.0 * np.outer(Pv, Pv)
            Bni = lambda q: (-np.outer(q, H @ q) + Mg2_v * np.outer(Pv, Pv)) / (np.dot(q, q) + Mg2_v)
            Mni = Bni(k3_vec) - Bni(-K_vec) - np.outer(k3_vec / kg2, H @ ell_vec)
            r_noinst.append(float(np.sum(Mni * Mni) / np.sum(t12 * t12)))
        v0 = calc_pt(0.3, xi_v, 0.0, K_vec, ell_vec)
        v7 = calc_pt(0.3, xi_v, 0.7, K_vec, ell_vec)
        regB.append({
            'xi': xi_v, '4D_aP0': v0, '4D_aP07': v7,
            'H_Gamma': r_HG, '2510_DF1R_dilute': r_2510_df,
            'diff_HG_2510': abs(r_HG - r_2510_df), 'no_inst_avg': float(np.mean(r_noinst)),
        })
    return {'ward_max_err': float(ward_err), 'regime_A_dglap': regA, 'regime_B_dilute': regB}


def run_gq_to_gq_check():
    rows = []
    for zg_v in [0.15, 0.25, 0.4, 0.5, 0.7, 0.85]:
        zq_v = 1.0 - zg_v
        k1 = np.array([1.0, 0.0, 0.0, 0.0])
        E = 1.0 / (2.0 * zg_v * zq_v)
        k3 = on_shell(zg_v, np.array([1.0, 0.0]))
        k4 = on_shell(zq_v, np.array([-1.0, 0.0]))
        sv, tv, uv = 2 * E, -2 * min_dot(k1, k3), -2 * min_dot(k1, k4)
        u2_list = []
        for idx in range(4):
            vec = np.zeros(4, dtype=np.complex128)
            vec[idx] = 1.0
            if np.linalg.norm(gp @ vec) < 1e-12:
                nrm = (vec.conj() @ gam[0] @ gm @ vec).real
                u2_list.append(vec * np.sqrt(2.0 * E / nrm))
        sgn = None
        for ui in u2_list:
            for ho in (+1, -1):
                ub_ = ubar(spinor_u(k4, ho))
                e1_ = eps_lc(k1, 0)
                w1 = ub_ @ slash(k3) @ q_prop(k4 + k3) @ slash(e1_) @ ui
                w2 = ub_ @ slash(g_prop_vec(k3 - k1, k3, k3, -k1, e1_, cov=True)) @ ui
                if abs(w1) > 1e-3:
                    sgn = -1.0 if abs(w1 - w2) < abs(w1 + w2) else +1.0
                    assert abs(w1 + sgn * w2) < 1e-9
                    break
            if sgn is not None:
                break
        AA = BB = AB = 0.0
        for ui in u2_list:
            for ho in (+1, -1):
                ub_ = ubar(spinor_u(k4, ho))
                for l1 in range(2):
                    e1 = eps_lc(k1, l1)
                    for l3 in range(2):
                        e3 = eps_lc(k3, l3)
                        ds = ub_ @ slash(e3) @ q_prop(k4 + k3) @ slash(e1) @ ui
                        du = ub_ @ slash(e1) @ q_prop(k4 - k1) @ slash(e3) @ ui
                        dt = sgn * (ub_ @ slash(g_prop_vec(k3 - k1, k3, e3, -k1, e1, cov=True)) @ ui)
                        aA = ds + dt
                        aB = du - dt
                        AA += abs(aA) ** 2
                        BB += abs(aB) ** 2
                        AB += (aA.conjugate() * aB).real
        M2 = ((16.0 / 3.0) * (AA + BB) - (4.0 / 3.0) * AB) / 96.0
        tb = (sv ** 2 + uv ** 2) / tv ** 2 - (4.0 / 9.0) * (sv ** 2 + uv ** 2) / (sv * uv)
        rows.append({
            'zg': zg_v, 'AA_over_BB': float(AA / BB), 'zg2': zg_v ** 2,
            'AB_over_mzg_BB': float(AB / (-zg_v * BB)), 'M2_over_textbook': float(M2 / tb),
        })
    return rows


def main():
    qgg = run_qgg_check()
    gq = run_gq_to_gq_check()
    print(f"=== Script 2: Exact 4D LC-Gauge QCD Checks ===")
    print(f"  3-gluon Ward max err = {qgg['ward_max_err']:.2e}")
    print("  Regime A (DGLAP): ratio calc / [1-xi(1-xi)]^2 =", [round(r['ratio'], 5) for r in qgg['regime_A_dglap']])
    print("  Regime B (dilute, H*Gamma vs 4D vs 2510 DF1R_dilute vs no_inst):")
    for r in qgg['regime_B_dilute']:
        print(f"    xi={r['xi']:.1f}: 4D(0)={r['4D_aP0']:.5f}, 4D(0.7)={r['4D_aP07']:.5f}, "
              f"HG={r['H_Gamma']:.5f}, diff_2510={r['diff_HG_2510']:.1e}, no_inst={r['no_inst_avg']:.3f}")
    print("  gq -> gq color-ordered check: M2/tb =", [round(r['M2_over_textbook'], 8) for r in gq],
          "| AA/BB - zg^2 max =", f"{max(abs(r['AA_over_BB'] - r['zg2']) for r in gq):.1e}")
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    os.makedirs(data_dir, exist_ok=True)
    with open(os.path.join(data_dir, 'qgg_4d_qcd_check.json'), 'w') as fp:
        json.dump({'qgg': qgg, 'gq_to_gq': gq}, fp, indent=2)


if __name__ == "__main__":
    main()
