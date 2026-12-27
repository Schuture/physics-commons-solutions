"""
Reproducible Script 1 (PC-015082):
Exact finite-Nc SU(Nc) color-algebra verification for:
  1. LO forward pA dijets: qA -> qg, gA -> qqbar, gA -> gg
     (including exact 10-operator algebraic rank for Nc=2,3,4,5 and the
      exact SU(3) Cayley-Hamilton null relation).
  2. Sea-quark TMD channels (Part A):
       - qA -> gamma g (q)     (exact finite-Nc)
       - gA -> q g (qbar)      (exact finite-Nc AA, BB, AB + exact 4D gq->gq
                                hard factors generalizing 2503.16162 eq:pA-qg-final!)
       - qA -> q' qbar' (q)    (2009.11930 wils1, wils2)
       - 2604.07509 App. E S^(1..5) exact correlation-limit collapse +
         general-coordinate check of S^(5) prefactor/sign mismatch in lines 2296-2298.
"""
import json
import os
import numpy as np
import sympy as sp


def su_generators(Nc):
    gens = []
    for i in range(Nc):
        for j in range(i + 1, Nc):
            m = np.zeros((Nc, Nc), dtype=np.complex128)
            m[i, j] = 0.5
            m[j, i] = 0.5
            gens.append(m)
    for i in range(Nc):
        for j in range(i + 1, Nc):
            m = np.zeros((Nc, Nc), dtype=np.complex128)
            m[i, j] = -0.5j
            m[j, i] = 0.5j
            gens.append(m)
    for k in range(1, Nc):
        m = np.zeros((Nc, Nc), dtype=np.complex128)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -float(k)
        m /= np.sqrt(2.0 * k * (k + 1.0))
        gens.append(m)
    t = np.array(gens)
    assert np.allclose(np.einsum('aij,bji->ab', t, t), 0.5 * np.eye(Nc * Nc - 1), atol=1e-14)
    return t


def structure_constants(t):
    comm = np.einsum('aij,bjk->abik', t, t) - np.einsum('bij,ajk->abik', t, t)
    f = -2.0j * np.einsum('abik,cki->abc', comm, t)
    assert np.allclose(f.imag, 0.0, atol=1e-14)
    return f.real


def random_su_matrix(rng, Nc):
    z = (rng.normal(size=(Nc, Nc)) + 1j * rng.normal(size=(Nc, Nc))) / np.sqrt(2.0)
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    q = q * (d / np.abs(d))[np.newaxis, :]
    return q / (np.linalg.det(q) ** (1.0 / Nc))


def random_hermitian_traceless(rng, t, scale=1.0):
    return np.einsum('a,aij->ij', rng.normal(scale=scale, size=t.shape[0]), t)


def adj_from_fund(V, t):
    return (2.0 * np.einsum('aij,jk,bkl,li->ab', t, V, t, V.conj().T)).real


def dip(V1, V2):
    return np.trace(V1 @ V2.conj().T) / V1.shape[0]


def quad(V1, V2, V3, V4):
    return np.trace(V1 @ V2.conj().T @ V3 @ V4.conj().T) / V1.shape[0]


def octu(V1, V2, V3, V4, V5, V6, V7, V8):
    return np.trace(
        V1 @ V2.conj().T @ V3 @ V4.conj().T @ V5 @ V6.conj().T @ V7 @ V8.conj().T
    ) / V1.shape[0]


def verify_lo(Nc, n_samples=50, seed=42):
    rng = np.random.default_rng(seed + Nc)
    t = su_generators(Nc)
    f = structure_constants(t)
    na = t.shape[0]
    CF = (Nc * Nc - 1.0) / (2.0 * Nc)
    th = 0.37

    B = np.zeros((n_samples, 10), dtype=np.complex128)
    max_qg = max_qq = max_gg_tt = max_gg_tu = 0.0
    for s in range(n_samples):
        V = random_su_matrix(rng, Nc)
        Vp = random_su_matrix(rng, Nc)
        A = random_hermitian_traceless(rng, t)
        Ap = random_hermitian_traceless(rng, t)
        M = V @ Vp.conj().T
        Md = M.conj().T
        D = np.trace(M) / Nc
        Dd = np.trace(Md) / Nc

        # qA -> qg (norm Nc CF)
        dC = 1j * (np.einsum('ij,bjk->bik', A, t) - (1.0 - th) * np.einsum('bij,jk->bik', t, A)) @ V
        dCp = 1j * (np.einsum('ij,bjk->bik', Ap, t) - (1.0 - th) * np.einsum('bij,jk->bik', t, Ap)) @ Vp
        lhs_qg = np.einsum('bij,bij->', dCp.conj(), dC) / (CF * Nc)
        phi = (1.0 - th) ** 2 - (th / Nc) ** 2
        rhs_qg = (np.trace(Ap @ A) * np.trace(M) + Nc * phi * np.trace(A @ M @ Ap)) / na
        max_qg = max(max_qg, abs(lhs_qg - rhs_qg))

        # gA -> qqbar (norm Nc CF)
        VtV = np.einsum('ij,ajk,kl->ail', V, t, V.conj().T)
        VptVp = np.einsum('ij,ajk,kl->ail', Vp, t, Vp.conj().T)
        dC_qq = 1j * (th * np.einsum('ij,ajk->aik', A, VtV) + (1.0 - th) * np.einsum('aij,jk->aik', VtV, A))
        dCp_qq = 1j * (th * np.einsum('ij,ajk->aik', Ap, VptVp) + (1.0 - th) * np.einsum('aij,jk->aik', VptVp, Ap))
        lhs_qq = np.einsum('aij,aij->', dCp_qq.conj(), dC_qq) / (CF * Nc)
        rhs_qq = (
            0.5 * (
                th ** 2 * np.trace(Md) * np.trace(Ap @ A @ M)
                + (1.0 - th) ** 2 * np.trace(M) * np.trace(A @ Ap @ Md)
                + th * (1.0 - th) * (np.trace(Ap @ M) * np.trace(A @ Md) + np.trace(A @ M) * np.trace(Ap @ Md))
            )
            - (1.0 / (2.0 * Nc)) * np.trace(Ap @ A)
        ) / (CF * Nc)
        max_qq = max(max_qq, abs(lhs_qq - rhs_qq))

        # gA -> gg (norm Nc na)
        A_vec = (2.0 * np.einsum('aij,ji->a', t, A)).real
        Ap_vec = (2.0 * np.einsum('aij,ji->a', t, Ap)).real
        K = np.einsum('g,gae->ae', A_vec, f)
        Kp = np.einsum('g,gae->ae', Ap_vec, f)
        Wadj = adj_from_fund(V, t) @ adj_from_fund(Vp, t).T
        tmp_fw = np.einsum('bqe,ef->bqf', f, Wadj)
        G_tt = np.einsum('bpe,bqe->pq', f, tmp_fw)
        tt = np.sum((K.T @ Kp) * G_tt) / (Nc * na)
        T1 = np.einsum('ap,bpe->abe', K, f)
        T2 = np.einsum('bq,qaf->abf', Kp, f)
        tu = -np.einsum('abe,abf,ef->', T1, T2, Wadj) / (Nc * na)
        common = (
            Nc * np.trace(Ap @ A) * D * Dd
            + (1.0 / Nc) * (np.trace(Ap @ M @ A @ Md) + np.trace(Ap @ Md @ A @ M))
            - (2.0 / Nc) * np.trace(Ap @ A)
        )
        f_tt = (common + 0.5 * Nc * (np.trace(A @ Ap @ M) * Dd + np.trace(Ap @ A @ Md) * D)) / na
        f_tu = (common + 0.5 * (np.trace(Ap @ M) * np.trace(A @ Md) + np.trace(Ap @ Md) * np.trace(A @ M))) / na
        max_gg_tt = max(max_gg_tt, abs(tt - f_tt))
        max_gg_tu = max(max_gg_tu, abs(tu - f_tu))
        B[s] = [
            np.trace(Ap @ A) * D * Dd,
            np.trace(Ap @ A @ M) * Dd,
            np.trace(A @ Ap @ M) * Dd,
            np.trace(Ap @ A @ Md) * D,
            np.trace(A @ Ap @ Md) * D,
            np.trace(Ap @ M) * np.trace(A @ Md) / Nc,
            np.trace(Ap @ Md) * np.trace(A @ M) / Nc,
            np.trace(Ap @ M @ A @ Md) / Nc,
            np.trace(Ap @ Md @ A @ M) / Nc,
            np.trace(Ap @ A),
        ]

    svals = np.linalg.svd(B, compute_uv=False)
    rk = int(np.sum(svals > 1e-10 * svals[0]))
    ch_err = None
    if Nc == 3:
        ch = (
            B[:, 0] - (B[:, 1] + B[:, 2] + B[:, 3] + B[:, 4] + B[:, 5] + B[:, 6]) / 3.0
            + (B[:, 7] + B[:, 8]) / 3.0 + B[:, 9] / 9.0
        )
        ch_err = float(np.max(np.abs(ch)))
    return {
        'max_err_qg': float(max_qg),
        'max_err_qq': float(max_qq),
        'max_err_gg_tt': float(max_gg_tt),
        'max_err_gg_tu': float(max_gg_tu),
        'gg_10op_rank': rk,
        'su3_ch_err': ch_err,
    }


def verify_seaquark(Nc, n_samples=30, seed=100):
    rng = np.random.default_rng(seed + Nc)
    t = su_generators(Nc)
    f = structure_constants(t)
    na = t.shape[0]
    CF = (Nc * Nc - 1.0) / (2.0 * Nc)
    errs = {k: 0.0 for k in ['gamma_g', 'qg_AA', 'qg_BB', 'qg_AB', 'S1', 'S2', 'S3', 'S4', 'S5_corr', 'S5_gen', 'qqq_wils1', 'qqq_wils2']}

    for _ in range(n_samples):
        Vx, Vxp, Vy, Vyp, Vz, Vzp = [random_su_matrix(rng, Nc) for _ in range(6)]
        Ux, Uxp, Uz, Uzp = [adj_from_fund(V, t) for V in (Vx, Vxp, Vz, Vzp)]
        Dxxp = dip(Vx, Vxp)
        Dxpx = dip(Vxp, Vx)
        QA = 1.0 - dip(Vy, Vx) - dip(Vxp, Vy) + dip(Vxp, Vx)
        QB = 1.0 - dip(Vx, Vy) - dip(Vy, Vxp) + dip(Vx, Vxp)

        # qA -> gamma g (q)
        C2 = np.einsum('ij,ajk,kl->ail', Vy @ Vx.conj().T - np.eye(Nc), t, Vx)
        C2p = np.einsum('ij,ajk,kl->ail', Vy @ Vxp.conj().T - np.eye(Nc), t, Vxp)
        tr_C2 = np.einsum('aij,aij->', C2p.conj(), C2) / Nc
        errs['gamma_g'] = max(errs['gamma_g'], abs(tr_C2 - (0.5 * Nc * Dxxp * QA - 0.5 / Nc * QB)))

        # gA -> q g (qbar)
        def cm_A(V1, V2):
            return np.einsum('bik,kl,alm,mj->abij', t, V1, t, V2.conj().T)

        def cm_B(V1, V2):
            VtV = np.einsum('ik,akl,lm->aim', V1, t, V1.conj().T)
            return np.einsum('aik,bkl,lm->abim', VtV, t, V1 @ V2.conj().T)

        def full4(f1, f2):
            return (
                np.einsum('abij,abij->', f1(Vxp, Vy).conj(), f2(Vx, Vy))
                - np.einsum('abij,abij->', f1(Vxp, Vxp).conj(), f2(Vx, Vy))
                - np.einsum('abij,abij->', f1(Vxp, Vy).conj(), f2(Vx, Vx))
                + np.einsum('abij,abij->', f1(Vxp, Vxp).conj(), f2(Vx, Vx))
            ) / (Nc * na)

        errs['qg_AA'] = max(errs['qg_AA'], abs(full4(cm_A, cm_A) - 0.25 * (Dxxp * QA - QB / Nc ** 2)))
        errs['qg_BB'] = max(errs['qg_BB'], abs(full4(cm_B, cm_B) - 0.25 * (Nc ** 2 / na * Dxxp * Dxpx * QB - Dxxp * QA / na - QB / Nc ** 2)))
        errs['qg_AB'] = max(errs['qg_AB'], abs(full4(cm_A, cm_B) - 0.25 / na * (-Dxxp * QA + QB / Nc ** 2)))

        # 2604.07509 App. E S^(1..5) at z=x, z'=x' (fast sequential contractions!)
        tVx = np.einsum('aij,jk->aik', t, Vx)
        tVxp = np.einsum('aij,jk->aik', t, Vxp)
        tVyd = np.einsum('aij,jk->aik', t, Vy.conj().T)
        tVypd = np.einsum('aij,jk->aik', t, Vyp.conj().T)
        CR1 = np.einsum('aik,bkj->abij', tVx, tVyd)
        CR1p = np.einsum('aik,bkj->abij', tVxp, tVypd)
        CR1b_p = cm_B(Vxp, Vyp).transpose(1, 0, 2, 3)
        tmp_f4 = np.einsum('bcd,ac->abd', 1j * f, Ux)
        CR4 = np.einsum('abd,dil->abil', tmp_f4, np.einsum('ij,djk,kl->dil', Vx, t, Vy.conj().T))
        tmp_f4p = np.einsum('bcd,ac->abd', 1j * f, Uxp)
        CR4p = np.einsum('abd,dil->abil', tmp_f4p, np.einsum('ij,djk,kl->dil', Vxp, t, Vyp.conj().T))
        S1 = np.einsum('abij,abij->', CR1p.conj(), CR1) / (Nc * CF ** 2)
        errs['S1'] = max(errs['S1'], abs(S1 - (Nc ** 2 / (4 * CF ** 2)) * (dip(Vyp, Vy) * Dxxp - (Dxxp * dip(Vyp, Vy) + quad(Vyp, Vxp, Vx, Vy)) / Nc ** 2 + quad(Vyp, Vxp, Vx, Vy) / Nc ** 4)))
        S2 = np.einsum('abij,abij->', CR4p.conj(), CR4) / (Nc ** 2 * CF)
        errs['S2'] = max(errs['S2'], abs(S2 - (Nc / (4 * CF)) * (Dxxp * Dxpx * quad(Vyp, Vxp, Vx, Vy) + dip(Vyp, Vy) * Dxxp - (octu(Vx, Vxp, Vx, Vy, Vyp, Vx, Vxp, Vxp) + octu(Vyp, Vxp, Vx, Vxp, Vx, Vx, Vxp, Vy)) / Nc ** 2)))
        S3 = 2.0 * np.einsum('abij,abij->', CR1p.conj(), CR4) / (Nc ** 2 * CF)
        errs['S3'] = max(errs['S3'], abs(S3 + (Nc / (2 * CF)) * (dip(Vyp, Vy) * Dxxp - octu(Vx, Vxp, Vx, Vy, Vyp, Vx, Vxp, Vxp) / Nc ** 2)))
        S4 = 2.0 * np.einsum('abij,abij->', CR1b_p.conj(), CR4) / (Nc ** 2 * CF)
        errs['S4'] = max(errs['S4'], abs(S4 - (Nc / (2 * CF)) * (Dxxp * Dxpx * quad(Vx, Vy, Vyp, Vxp) - octu(Vx, Vx, Vxp, Vy, Vyp, Vxp, Vx, Vxp) / Nc ** 2)))
        S5 = 2.0 * np.einsum('abij,abij->', CR1b_p.conj(), CR1) / (Nc ** 2 * CF)
        errs['S5_corr'] = max(errs['S5_corr'], abs(S5 + (0.5 / (Nc * CF)) * (Dxxp * dip(Vyp, Vy) - quad(Vyp, Vxp, Vx, Vy) / Nc ** 2)))

        # 2604.07509 App. E S^(5) at GENERAL (x, y, z, x', y', z') (fast sequential!)
        # Recall t^c U_{ac}(z) = Vz^dag t^a Vz!
        ta_z = np.einsum('ij,ajk,kl->ail', Vz.conj().T, t, Vz)
        ta_zp = np.einsum('ij,ajk,kl->ail', Vzp.conj().T, t, Vzp)
        Vx_ta_z = np.einsum('ij,ajk->aik', Vx, ta_z)
        Vxp_tb = np.einsum('ij,bjk->bik', Vxp, t)
        CR1_g = np.einsum('aik,bkj->abij', Vx_ta_z, tVyd)
        CR1b_gp = np.einsum('bik,akj->abij', Vxp_tb, np.einsum('akl,lm->akm', ta_zp, Vyp.conj().T))
        S5_g = 2.0 * np.einsum('abim,abim->', CR1b_gp.conj(), CR1_g) / (Nc ** 2 * CF)
        S5_ex = -(0.5 / (Nc * CF)) * (
            Dxxp * dip(Vyp, Vy) - octu(Vyp, Vzp, Vz, Vxp, Vx, Vz, Vzp, Vy)
            + quad(Vzp, Vxp, Vx, Vz) * quad(Vyp, Vzp, Vz, Vy) - quad(Vyp, Vxp, Vx, Vy) / Nc ** 2
        )
        errs['S5_gen'] = max(errs['S5_gen'], abs(S5_g - S5_ex))

        # qA -> q' qbar' (q) (2009.11930 wils1, wils2)
        w1 = np.einsum('aij,aji->', np.einsum('ij,ajk,kl->ail', Vxp, t, Vxp.conj().T), np.einsum('ij,ajk,kl->ail', Vx, t, Vx.conj().T)) / (CF * Nc)
        w1_ex = (Nc ** 2 * Dxxp * Dxpx - 1.0) / (2.0 * CF * Nc)
        M1 = np.einsum('ij,ajk,kl,blm,mi->ab', Vy, t, Vxp.conj().T, t, np.eye(Nc))
        M2 = np.einsum('np,apq,qr,brn->ab', Vx, t, Vx.conj().T, t)
        w2 = 2.0 * np.einsum('ab,ab->', M1, M2) / (CF * Nc)
        w2_ex = (Nc ** 2 * Dxxp * dip(Vy, Vx) - quad(Vy, Vx, Vx, Vxp) - quad(Vx, Vx, Vy, Vxp) + dip(Vy, Vxp)) / (2.0 * CF * Nc)
        errs['qqq_wils1'] = max(errs['qqq_wils1'], abs(w1 - w1_ex))
        errs['qqq_wils2'] = max(errs['qqq_wils2'], abs(w2 - w2_ex))

    return {k: float(v) for k, v in errs.items()}


def symbolic_finite_nc_seaquark():
    N, zg = sp.symbols('N zg', positive=True)
    Na = N ** 2 - 1
    zq = 1 - zg
    D2Q, DQ, Q = sp.symbols('D2Q DQ Q')
    C_AA = sp.Rational(1, 4) * (DQ - Q / N ** 2)
    C_BB = sp.Rational(1, 4) * ((N ** 2 / Na) * D2Q - DQ / Na - Q / N ** 2)
    C_AB = sp.Rational(1, 4) / Na * (-DQ + Q / N ** 2)
    expr = sp.expand(4 * (C_BB + zg ** 2 * C_AA - 2 * zg * C_AB))
    c_D2Q = sp.factor(expr.coeff(D2Q))
    c_DQ = sp.factor(expr.coeff(DQ))
    c_Q = sp.factor(expr.coeff(Q))
    dilute = sp.simplify(expr.subs({D2Q: 1, DQ: 1, Q: 1}) / (2 * zg * (1 + ((N ** 2 - 1) / (2 * N ** 2)) * zq ** 2 / zg)))
    assert dilute == 1
    return {
        'coeff_xq3_exact': str(c_D2Q),
        'coeff_xq2_exact': str(c_DQ),
        'coeff_xq1': str(c_Q),
        'dilute_check_ratio': str(dilute),
    }


def main():
    out = {'lo': {}, 'seaquark': {}, 'gA_qg_finite_Nc': symbolic_finite_nc_seaquark()}
    print("=== Script 1: LO & Sea-Quark Exact Finite-Nc Color Algebra ===")
    print("gA -> qg(qbar) exact finite-Nc coeffs (generalizing 2503.16162 eq:pA-qg-final):")
    for k, v in out['gA_qg_finite_Nc'].items():
        print(f"  {k}: {v}")
    for Nc in [2, 3, 4, 5]:
        lo = verify_lo(Nc)
        sq = verify_seaquark(Nc)
        out['lo'][str(Nc)] = lo
        out['seaquark'][str(Nc)] = sq
        print(f"Nc={Nc}: LO max_err={max(lo['max_err_qg'], lo['max_err_qq'], lo['max_err_gg_tt'], lo['max_err_gg_tu']):.2e}, "
              f"gg_rank={lo['gg_10op_rank']}, seaquark max_err={max(sq.values()):.2e}")
        if lo['su3_ch_err'] is not None:
            print(f"  SU(3) Cayley-Hamilton null err = {lo['su3_ch_err']:.2e}")
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    os.makedirs(data_dir, exist_ok=True)
    with open(os.path.join(data_dir, 'color_algebra_lo_seaquark.json'), 'w') as fp:
        json.dump(out, fp, indent=2)


if __name__ == "__main__":
    main()
