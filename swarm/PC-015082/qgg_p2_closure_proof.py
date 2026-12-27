"""
Reproducible Script 5 (PC-015082):
Rigorous proof and numerical verification of Theorem 2 (non-closure of the
JIMWLK+CSS+DGLAP-subtracted NLO semi-hard/soft q + A -> q + g + (g_3) cross section
under linear, target-independent relations with the two LO qg TMD operators
{F_qg^(1), F_qg^(2)} -- Closures 1 to 3), together with verification that in the
P2 = Phi(theta; Nc) channel at large Nc (where S2 = S*S) the remainder is still
fixed nonlinearly (linear + quadratic) by the single dipole S and hence by F_qg^(2)
alone (while at finite Nc the connected double dipole S2_conn = S2 - S*S enters
at O(1/Nc^2)). Explicitly incorporates integration by parts
Tr(A V V'^dag A') = Nc d_u d_{u'} D_{uu'}.

Verifies:
  Part 1: Exact finite-Nc IBP collapse in the P2 = Phi(theta; Nc) channel:
    - Non-perturbative strong-field SU(2) and SU(3) check of the exact {S, S2} Real
      master formula with M_R = T3 - (T1 + T2) (all 10 pairings + all O(1/Nc^2)
      cancellations) AND of the Virtual (V1 + V2_1 + V2_3 + V2_after) master formula
      on symmetric G=11 grids (exact -2 CF - 1/Nc == -Nc cancellation).
    - Exact symbolic & 4D light-cone-gauge QCD verification of the after-SW splitting
      crossing-virtual topology V2_after == (1,3)_c in span{1, Phi(theta; Nc)} with
      kernel Gamma^{mp}(k3; -Mg^2 - i eps).
  Part 2: Exact virtual loop integral J_{V2}(r = Mg^2/Delta^2) = (1/(8 pi)) ln|1 - r^2|
    (1D check to 1.18e-14 + raw unsimplified 2D (k3, phi) loop check to 2.93e-11 for
    non-parallel K, Delta), raw numerical Mg^2-integration verification of (C_DL, C_SL, C_fin)
    on both correlated (S2 != S*S) and continuum GBW targets, exact dilute linear operator
    L_dil (C_SL^{dil} == 0 identically, exact K_{dil, fin}), and exact twist-2/twist-4
    coefficients (DGLAP -11/6, C_SL -1/2 M22/K^4, C_fin -4/5 M4/K^4 + 19/60 M22/K^4,
    and +17/30 M22/K^4 for k3-dependent jet cone).
  Part 3: Analytic proofs of linear non-closure (Closures 1-3) & large-Nc nonlinear check:
    - Exact GBW K/Qs scan (0.3 to 20.0) confirming exponential F1, F2 vs power-law
      C_SL ~ -Qs^4/(2 K^4) and C_fin^{sub} ~ -77 Qs^4/(60 K^4).
    - Exact Gaussian MV moment & logarithmic-Mellin theorem (GBW vs 1-scale vs 2-scale MV).
    - Exact zero-assumption algebraic Cartan SU(Nc) disproof of Closure 3 for ALL Nc >= 2
      (even Nc single ensemble + general Nc >= 3 3-ensemble combination W1 + c2 W2 + c3 W3).
    - Overdetermined 25-target Gaussian MV numerical Closure 3 test.
    - Exact large-Nc (S2 = S*S) nonlinear reconstruction of C_DL, C_SL, C_fin purely from
      F2(q) = q^2 S(q) (discrete non-isotropic c0 != 0, continuum GBW, and partial-scattering
      Gaussian MV with c0 != 0), verified to <= 3.33e-16.
  Part 4: High-SNR 2D-lattice SU(Nc) MV-model verification (Nc = 2, 3, 4, 5) of
    {F1, F2, C_SL} and {F1, F2, C_fin - C_dil} well above the split-half noise floor
    (for both full finite-Nc S2 and factorized S2 -> <S><S>), unbiased U-statistic
    measurement of the finite-Nc connected double-dipole S2_conn contribution (scaling
    as O(1/Nc^2)), finite-volume (G=12,16,20) and finer-lattice (G=24, Nrap=16) checks,
    plus a 6-ensemble SU(3) MV multi-target Closure 2 test at fixed K.
"""
import json
import os
import time
import warnings
import numpy as np
import sympy as sp
from scipy import integrate, special

from color_algebra_lo_seaquark import su_generators, structure_constants, adj_from_fund
from qgg_4d_qcd_check import on_shell, spinor_u, ubar, eps_lc, slash, q_prop, g_prop_vec
from qgg_semihard_fierz_virtual import eval_lincomb
from mv_lattice_gram import mv_sample_fields, lattice_A_field


def part1_ibp_real_and_v2_after():
    """Verify exact IBP P2 Real master formula on strong SU(2), SU(3) fields + V2_after."""
    out = {'strong_field_real_P2': {}, 'V2_after_color_in_span': True, 'V2_after_4d_qcd': []}

    # 1A) Strong-field SU(2) and SU(3) check of Real P2 master formula (G=10 smooth strong field)
    G = 10
    qs = np.fft.fftfreq(G) * G
    xs = np.arange(G) * (2.0 * np.pi / G)
    X, Y = np.meshgrid(xs, xs, indexing='ij')
    ix_K, iy_K = 2, 1
    K_vec = np.array([qs[ix_K], qs[iy_K]])
    Mg2 = 1.7
    Gam = lambda q: (np.outer(q, q) + 0.5 * Mg2 * np.eye(2)) / (float(np.dot(q, q)) + Mg2)

    for Nc in [2, 3]:
        t = su_generators(Nc)
        f = structure_constants(t)
        na = Nc * Nc - 1
        CF = na / (2.0 * Nc)
        rng = np.random.default_rng(2026 + Nc)
        H = np.zeros((G, G, Nc, Nc), dtype=np.complex128)
        dH = np.zeros((2, G, G, Nc, Nc), dtype=np.complex128)
        for (mx, my) in [(1, 0), (0, 1), (1, 1)]:
            Ma = np.einsum('a,aij->ij', rng.normal(scale=0.35, size=na), t)
            Mb = np.einsum('a,aij->ij', rng.normal(scale=0.35, size=na), t)
            ph = mx * X + my * Y
            cph, sph = np.cos(ph), np.sin(ph)
            H += cph[:, :, None, None] * Ma + sph[:, :, None, None] * Mb
            dH[0] += (-mx * sph)[:, :, None, None] * Ma + (mx * cph)[:, :, None, None] * Mb
            dH[1] += (-my * sph)[:, :, None, None] * Ma + (my * cph)[:, :, None, None] * Mb

        ev, Ueig = np.linalg.eigh(H)
        exp_ev = np.exp(1j * ev)
        V = np.einsum('xyij,xyj,xykj->xyik', Ueig, exp_ev, Ueig.conj())
        At = np.zeros((2, G, G, Nc, Nc), dtype=np.complex128)
        for p in (0, 1):
            Mmat = np.einsum('xyji,xyjk,xykl->xyil', Ueig.conj(), dH[p], Ueig)
            de = ev[:, :, :, None] - ev[:, :, None, :]
            Fmat = np.where(
                np.abs(de) > 1e-12,
                (exp_ev[:, :, :, None] - exp_ev[:, :, None, :]) / np.where(np.abs(de) > 1e-12, de, 1.0),
                1j * exp_ev[:, :, :, None],
            )
            dV = np.einsum('xyij,xyjk,xylk->xyil', Ueig, Fmat * Mmat, Ueig.conj())
            At[p] = -1j * np.einsum('xyij,xykj->xyik', dV, V.conj())

        U_grid = np.zeros((G, G, na, na), dtype=np.float64)
        for ix in range(G):
            for iy in range(G):
                U_grid[ix, iy] = adj_from_fund(V[ix, iy], t)

        ft2 = lambda arr, a0, a1: np.fft.fft2(arr, axes=(a0, a1)) / (G * G)
        V_hat = ft2(V, 0, 1)
        S_disc = np.einsum('xyij,xyij->xy', V_hat, V_hat.conj()).real / Nc
        D_qz = np.einsum('pqij,xyij->pqxy', V_hat, V.conj()) / Nc
        phases = np.exp(1j * (qs[:, None, None, None] * X[None, None, :, :] + qs[None, :, None, None] * Y[None, None, :, :]))
        E_qz = phases * D_qz
        S2_disc = np.einsum('abxy,cdxy->abcd', E_qz, E_qz.conj()) / (G * G)

        def eval_th(th):
            om = 1.0 - th
            D_grid = np.einsum('pxyij,djk,xykl->pxydil', At, t, V) - om * np.einsum('dij,pxyjk,xykl->pxydil', t, At, V)
            C2_grid = np.einsum('cij,pxydjk->pxycdik', t, D_grid) + np.einsum('dce,pxyeij->pxycdij', 1j * f, D_grid)
            t_ed = np.einsum('eij,djk->edik', t, t) - om * np.einsum('dij,ejk->edik', t, t)
            C3c_grid = np.einsum('cdij,xyjk->xycdik', t_ed, V)
            UV_grid = np.einsum('edij,xyeb,xyjk->xybdik', t_ed, U_grid, V)
            D_k, C2_k = ft2(D_grid, 1, 2), ft2(C2_grid, 1, 2)
            U_k, C3c_k, UV_k = ft2(U_grid, 0, 1), ft2(C3c_grid, 0, 1), ft2(UV_grid, 0, 1)
            LO_v = float(np.sum(np.abs(D_k[:, ix_K, iy_K]) ** 2)) / (Nc * CF)
            real_tot = 0.0
            for kx in range(G):
                for ky in range(G):
                    k3 = np.array([qs[kx], qs[ky]])
                    k3sq = float(np.dot(k3, k3))
                    ex, ey = (ix_K + kx) % G, (iy_K + ky) % G
                    T1 = np.zeros((2, 2, na, na, Nc, Nc), dtype=np.complex128)
                    T3a = np.zeros((2, 2, na, na, Nc, Nc), dtype=np.complex128)
                    for lx in range(G):
                        for ly in range(G):
                            l3 = np.array([qs[lx], qs[ly]])
                            l3sq = float(np.dot(l3, l3))
                            ux, uy = (ix_K + lx) % G, (iy_K + ly) % G
                            zx, zy = (kx - lx) % G, (ky - ly) % G
                            C3a_term = np.einsum('bdij,cb->cdij', UV_k[ux, uy], U_k[zx, zy])
                            T3a += np.einsum('mp,cdij->mpcdij', Gam(l3), C3a_term)
                            if l3sq > 1e-12:
                                D_t_U = np.einsum('pdij,ajk,ca->pcdik', D_k[:, ux, uy], t, U_k[zx, zy])
                                T1 += np.einsum('m,pcdij->mpcdij', l3 / l3sq, D_t_U)
                    T2 = -np.einsum('m,pcdij->mpcdij', k3 / k3sq, C2_k[:, ex, ey]) if k3sq > 1e-12 else 0.0
                    T3c = -np.einsum('mp,cdij->mpcdij', Gam(k3), C3c_k[ex, ey])
                    M_R = (T3a + T3c) - (T1 + T2)
                    real_tot += float(np.sum(np.abs(M_R) ** 2))
            return LO_v, real_tot / (Nc * CF)

        th1, th2, th3 = 0.2, 0.7, 0.45
        phi1, phi2, phi3 = (1 - th1) ** 2 - (th1 / Nc) ** 2, (1 - th2) ** 2 - (th2 / Nc) ** 2, (1 - th3) ** 2 - (th3 / Nc) ** 2
        LO1, R1 = eval_th(th1)
        LO2, R2 = eval_th(th2)
        LO3, R3 = eval_th(th3)
        LO_ex = (LO1 - LO2) / (phi1 - phi2)
        R_ex = (R1 - R2) / (phi1 - phi2)
        B3 = np.array([[1.0, phi1], [1.0, phi2], [1.0, phi3]])
        yLO3, yR3 = np.array([LO1, LO2, LO3]), np.array([R1, R2, R3])
        cLO3, *_ = np.linalg.lstsq(B3, yLO3, rcond=None)
        cR3, *_ = np.linalg.lstsq(B3, yR3, rcond=None)
        lo_span_res = float(np.linalg.norm(yLO3 - B3 @ cLO3) / np.linalg.norm(yLO3))
        r_span_res = float(np.linalg.norm(yR3 - B3 @ cR3) / np.linalg.norm(yR3))
        LO_fm = (Nc ** 2 / na) * float(np.dot(K_vec, K_vec)) * float(S_disc[ix_K, iy_K])

        V_kern = np.zeros((G, G, 2, 2), dtype=np.float64)
        for qx in range(G):
            for qy in range(G):
                qv = np.array([qs[qx], qs[qy]])
                kv = np.array([qs[(qx - ix_K) % G], qs[(qy - iy_K) % G]])
                k2 = float(np.dot(kv, kv))
                V_kern[qx, qy] = Gam(kv) - (np.outer(kv / k2, qv) if k2 > 1e-12 else 0.0)
        R_fm = (Nc ** 2 / na) * (
            Nc * float(np.sum(np.sum(V_kern ** 2, axis=(2, 3)) * S_disc))
            - Nc * float(np.einsum('abmp,cdmp,abcd->', V_kern, V_kern, S2_disc).real)
        )
        out['strong_field_real_P2'][str(Nc)] = {
            'LO_direct': LO_ex, 'LO_formula': LO_fm, 'LO_rel_err': abs(LO_ex - LO_fm) / abs(LO_ex),
            'Real_direct': R_ex, 'Real_formula': R_fm, 'Real_rel_err': abs(R_ex - R_fm) / abs(R_ex),
            'LO_span_1_Phi_rel_resid': lo_span_res, 'Real_span_1_Phi_rel_resid': r_span_res,
        }

    # 1B) Exact symbolic check of V2_after = [t^c t^d - (1-th) t^d t^c] V Vz^dag t^c Vz == (1,3)_c
    N, th = sp.Symbol('N', positive=True), sp.Symbol('th', real=True)
    om = 1 - th
    CF = (N ** 2 - 1) / (2 * N)
    norm = N * CF ** 2
    td, tc = ('t', 'd'), ('t', 'c')
    P1, P2 = sp.Integer(1), (N * th - N - th) * (N * th - N + th) / N ** 2
    Dp_dag = [(1, ('Vpd', td, 'Ap')), (-om, ('Vpd', 'Ap', td))]
    V2_after = [(1, (tc, td, 'V', 'Vzd', tc, 'Vz')), (-om, (td, tc, 'V', 'Vzd', tc, 'Vz'))]
    res_v2a = eval_lincomb([(c1 * c2 / norm, (w1 + w2,)) for c1, w1 in Dp_dag for c2, w2 in V2_after], N)
    for trs, c in res_v2a.items():
        ce = sp.expand(c)
        pt = sp.Poly(ce, th)
        c2 = sp.factor(-pt.coeff_monomial(th) / 2)
        c1 = sp.factor(pt.coeff_monomial(1) - c2)
        assert sp.simplify(ce - (c1 * P1 + c2 * P2)) == 0
    out['V2_after_color_in_span'] = True

    # 1C) Exact 4D LC-gauge QCD check of V2_after numerator (k3^m k3^p - 0.5 Mg^2 delta^{mp}) and color ratio -(1-th)
    lam, th_v = 1e-4, 0.35
    K_v, k3_v = np.array([1.0, 0.3]), np.array([-0.7, 0.9])
    P_v = np.array([np.cos(0.4), np.sin(0.4)])
    q0 = on_shell(1.0, np.zeros(2))
    eps_t = np.array([0.0, 1.0, 0.0, 0.0])
    H_spin = np.zeros((2, 2), dtype=np.complex128)
    for pi in range(2):
        Ke = np.eye(2)[pi]
        p1 = on_shell(1 - th_v, -P_v + (1 - th_v) * lam * Ke)
        k1 = on_shell(th_v, P_v + th_v * lam * Ke)
        g1 = p1 + k1 - q0
        uiL, ubL = spinor_u(q0, +1), ubar(spinor_u(p1, +1))
        for n in range(2):
            ek = eps_lc(k1, n)
            H_spin[n, pi] = (
                ubL @ slash(eps_t) @ q_prop(p1 - g1) @ slash(ek) @ uiL
                - ubL @ slash(g_prop_vec(k1 - g1, -g1, eps_t, k1, ek, cov=False)) @ uiL
            ) / lam
    inv_HT = np.linalg.inv(H_spin.T)
    for Mg2_v in [0.001, 0.3, 0.8, 2.5]:
        z3 = lam ** 2 * Mg2_v * th_v * (1 - th_v)
        p = on_shell(1 - th_v, -P_v + (1 - th_v) * lam * K_v)
        k = on_shell(th_v, P_v + th_v * lam * K_v)
        k3 = on_shell(z3, lam * k3_v)
        q_on = on_shell(1 - z3, lam * (K_v - k3_v))
        k3_off = p + k - q_on
        ui, ub = spinor_u(q_on, +1), ubar(spinor_u(p, +1))
        A_ctd = np.zeros((2, 2), dtype=np.complex128)
        A_tdc = np.zeros((2, 2), dtype=np.complex128)
        for m in range(2):
            e3 = eps_lc(k3, m)
            for n in range(2):
                ek = eps_lc(k, n)
                A_ctd[m, n] = ub @ slash(e3) @ q_prop(p - k3_off) @ slash(ek) @ ui - ub @ slash(g_prop_vec(k - k3_off, -k3_off, e3, k, ek, cov=False)) @ ui
                A_tdc[m, n] = ub @ slash(ek) @ q_prop(p + k) @ slash(e3) @ ui - ub @ slash(g_prop_vec(k - k3_off, k, ek, -k3_off, e3, cov=False)) @ ui
        T_mat = (A_ctd @ inv_HT) * (z3 / lam ** 2)
        ref_mat = np.outer(k3_v, k3_v) - 0.5 * Mg2_v * np.eye(2)
        c_rat = float((A_tdc[0, 0] / A_ctd[0, 0]).real)
        mat_err = float(np.linalg.norm(T_mat - ref_mat) / np.linalg.norm(ref_mat))
        out['V2_after_4d_qcd'].append({'Mg2': Mg2_v, 'A_tdc_over_A_ctd': c_rat, 'expected_ratio': -(1 - th_v), 'tensor_rel_err': mat_err})

    # 1D) Strong-field SU(2) and SU(3) check of VIRTUAL (V1 + V2_1 + V2_3 + V2_after) P2 IBP collapse
    # (symmetric odd G=11 grid so odd k3 <-> -k3 terms cancel identically, verifying exact -2 CF - 1/Nc == -Nc!)
    Gv = 11
    qsv = np.fft.fftfreq(Gv) * Gv
    xsv = np.arange(Gv) * (2.0 * np.pi / Gv)
    Xv, Yv = np.meshgrid(xsv, xsv, indexing='ij')
    K_vv = np.array([qsv[ix_K], qsv[iy_K]])
    K2_vv = float(np.dot(K_vv, K_vv))
    Gam_p = lambda q: (np.outer(q, q) + 0.5 * Mg2 * np.eye(2)) / (float(np.dot(q, q)) + Mg2)
    Gam_m = lambda q: (np.outer(q, q) - 0.5 * Mg2 * np.eye(2)) / (float(np.dot(q, q)) - Mg2)
    out['strong_field_virtual_P2'] = {}
    for Nc in [2, 3]:
        t = su_generators(Nc)
        f = structure_constants(t)
        na = Nc * Nc - 1
        CF = na / (2.0 * Nc)
        rng_v = np.random.default_rng(2026 + Nc)
        Hv = np.zeros((Gv, Gv, Nc, Nc), dtype=np.complex128)
        dHv = np.zeros((2, Gv, Gv, Nc, Nc), dtype=np.complex128)
        for (mx, my) in [(1, 0), (0, 1), (1, 1)]:
            Ma = np.einsum('a,aij->ij', rng_v.normal(scale=0.35, size=na), t)
            Mb = np.einsum('a,aij->ij', rng_v.normal(scale=0.35, size=na), t)
            ph = mx * Xv + my * Yv
            cph, sph = np.cos(ph), np.sin(ph)
            Hv += cph[:, :, None, None] * Ma + sph[:, :, None, None] * Mb
            dHv[0] += (-mx * sph)[:, :, None, None] * Ma + (mx * cph)[:, :, None, None] * Mb
            dHv[1] += (-my * sph)[:, :, None, None] * Ma + (my * cph)[:, :, None, None] * Mb
        ev, Ueig = np.linalg.eigh(Hv)
        exp_ev = np.exp(1j * ev)
        Vv = np.einsum('xyij,xyj,xykj->xyik', Ueig, exp_ev, Ueig.conj())
        Atv = np.zeros((2, Gv, Gv, Nc, Nc), dtype=np.complex128)
        for p in (0, 1):
            Mmat = np.einsum('xyji,xyjk,xykl->xyil', Ueig.conj(), dHv[p], Ueig)
            de = ev[:, :, :, None] - ev[:, :, None, :]
            Fmat = np.where(np.abs(de) > 1e-12, (exp_ev[:, :, :, None] - exp_ev[:, :, None, :]) / np.where(np.abs(de) > 1e-12, de, 1.0), 1j * exp_ev[:, :, :, None])
            dVv = np.einsum('xyij,xyjk,xylk->xyil', Ueig, Fmat * Mmat, Ueig.conj())
            Atv[p] = -1j * np.einsum('xyij,xykj->xyik', dVv, Vv.conj())
        U_gv = np.zeros((Gv, Gv, na, na), dtype=np.float64)
        for ix in range(Gv):
            for iy in range(Gv):
                U_gv[ix, iy] = adj_from_fund(Vv[ix, iy], t)
        ft2v = lambda arr, a0, a1: np.fft.fft2(arr, axes=(a0, a1)) / (Gv * Gv)
        V_hv = ft2v(Vv, 0, 1)
        S_dv = np.einsum('xyij,xyij->xy', V_hv, V_hv.conj()).real / Nc
        D_qzv = np.einsum('pqij,xyij->pqxy', V_hv, Vv.conj()) / Nc
        phv = np.exp(1j * (qsv[:, None, None, None] * Xv[None, None, :, :] + qsv[None, :, None, None] * Yv[None, None, :, :]))
        E_qzv = phv * D_qzv
        S2_dv = np.einsum('abxy,cdxy->abcd', E_qzv, E_qzv.conj()) / (Gv * Gv)

        def eval_virt_th(th):
            om = 1.0 - th
            D_g = np.einsum('pxyij,djk,xykl->pxydil', Atv, t, Vv) - om * np.einsum('dij,pxyjk,xykl->pxydil', t, Atv, Vv)
            t_ed = np.einsum('eij,djk->edik', t, t) - om * np.einsum('dij,ejk->edik', t, t)
            UV_g = np.einsum('edij,xyeb,xyjk->xybdik', t_ed, U_gv, Vv)
            C2D_g = np.einsum('cij,pxydjk->pxycdik', t, D_g) + np.einsum('dce,pxyeij->pxycdij', 1j * f, D_g)
            V21_u = np.einsum('pxycdij,ajk->pxycadik', C2D_g, t)
            V23_u = np.einsum('cij,xybdjk->xycbdik', t, UV_g) + np.einsum('dce,xybeij->xycbdij', 1j * f, UV_g)
            V2a_u = np.einsum('cdij,xyjk,akl->xycadil', t_ed, Vv, t)
            D_k, U_k = ft2v(D_g, 1, 2), ft2v(U_gv, 0, 1)
            V21_k, V23_k, V2a_k = ft2v(V21_u, 1, 2), ft2v(V23_u, 0, 1), ft2v(V2a_u, 0, 1)
            LO_K = D_k[:, ix_K, iy_K]
            LO_val = float(np.sum(np.abs(LO_K) ** 2)) / (Nc * CF)
            c21_q = np.zeros((Gv, Gv), dtype=np.float64)
            c23_qp = np.zeros((Gv, Gv, 2), dtype=np.float64)
            c2a_qp = np.zeros((Gv, Gv, 2), dtype=np.float64)
            for qx in range(Gv):
                for qy in range(Gv):
                    zx, zy = (ix_K - qx) % Gv, (iy_K - qy) % Gv
                    c21_q[qx, qy] = float(np.sum(LO_K.conj() * np.einsum('pcadij,ca->pdij', V21_k[:, qx, qy], U_k[zx, zy])).real)
                    c23_qp[qx, qy] = np.einsum('pdij,dij->p', LO_K.conj(), np.einsum('cbdij,cb->dij', V23_k[qx, qy], U_k[zx, zy])).real
                    c2a_qp[qx, qy] = np.einsum('pdij,dij->p', LO_K.conj(), np.einsum('cadij,ca->dij', V2a_k[qx, qy], U_k[zx, zy])).real
            sum_inv = 0.0
            v2_sum = 0.0
            for kx in range(Gv):
                for ky in range(Gv):
                    k3 = np.array([qsv[kx], qsv[ky]]); k3sq = float(np.dot(k3, k3))
                    if k3sq < 1e-12:
                        continue
                    sum_inv += 1.0 / k3sq
                    gmk3 = Gam_m(k3)
                    for qx in range(Gv):
                        for qy in range(Gv):
                            l3x, l3y = (kx + qx - ix_K) % Gv, (ky + qy - iy_K) % Gv
                            l3 = np.array([qsv[l3x], qsv[l3y]]); l3sq = float(np.dot(l3, l3))
                            if l3sq < 1e-12:
                                continue
                            v2_sum += (float(np.dot(k3, l3)) / (k3sq * l3sq)) * c21_q[qx, qy]
                            v2_sum += float((-(k3 / k3sq) @ Gam_p(l3)) @ c23_qp[qx, qy])
                            v2_sum += float((+(l3 / l3sq) @ gmk3) @ c2a_qp[qx, qy])
            return -2.0 * CF * LO_val * sum_inv + 2.0 * v2_sum / (Nc * CF)

        th1, th2, th3 = 0.2, 0.7, 0.45
        phi1, phi2, phi3 = (1 - th1) ** 2 - (th1 / Nc) ** 2, (1 - th2) ** 2 - (th2 / Nc) ** 2, (1 - th3) ** 2 - (th3 / Nc) ** 2
        V1_v, V2_v, V3_v = eval_virt_th(th1), eval_virt_th(th2), eval_virt_th(th3)
        V_dir = (V1_v - V2_v) / (phi1 - phi2)
        Bv3 = np.array([[1.0, phi1], [1.0, phi2], [1.0, phi3]])
        yV3 = np.array([V1_v, V2_v, V3_v])
        cV3, *_ = np.linalg.lstsq(Bv3, yV3, rcond=None)
        v_span_res = float(np.linalg.norm(yV3 - Bv3 @ cV3) / np.linalg.norm(yV3))
        P1_V_ext = float(cV3[0])

        # Independent Table 4.2 P_1 = 1 Virtual check (including all finite-Nc 3-pt traces)
        M2v = Gv * Gv
        Av_c = (2.0 * np.einsum('aij,pxyji->pxya', t, Atv)).real
        P1_LO_v = 0.0
        for p in (0, 1):
            for a in range(na):
                Xhv = ft2v(Av_c[p, :, :, a, None, None] * Vv, 0, 1)
                P1_LO_v += 0.5 * float(np.sum(np.abs(Xhv[ix_K, iy_K]) ** 2)) / na
        Vfv, Afv = Vv.reshape(M2v, Nc, Nc), Atv.reshape(2, M2v, Nc, Nc)
        eKv = np.exp(-1j * (K_vv[0] * Xv + K_vv[1] * Yv)).ravel()
        eKpv = eKv.conj() / M2v
        Ap_Vdag_Kv = np.einsum('x,pxij,xlk->pijkl', eKpv, Afv, Vfv.conj())
        F21_uz = np.zeros((M2v, M2v), dtype=np.complex128)
        F23_uzp = np.zeros((M2v, M2v, 2), dtype=np.complex128)
        F2a_uzp = np.zeros((M2v, M2v, 2), dtype=np.complex128)
        for iz in range(M2v):
            Vz = Vfv[iz]; Vzd = Vz.conj().T
            B1 = np.einsum('pijkl,lk->pij', Ap_Vdag_Kv, Vz)
            B3 = np.einsum('pijml,jm->pil', Ap_Vdag_Kv, Vz)
            VVzd = np.einsum('xij,jk->xik', Vfv, Vzd)
            tr_VVzd = np.einsum('xii->x', VVzd)
            AuVz = np.einsum('pxab,bc->pxac', Afv, Vz)
            t1 = np.einsum('pxij,pji->x', Afv, B1) * tr_VVzd
            t2 = np.einsum('pxij,xkl,pjilk->x', Afv, Vfv, Ap_Vdag_Kv)
            t3 = np.einsum('pxab,pbe,xef,fa->x', Afv, B3, Vfv, Vzd)
            t4 = np.einsum('pxac,xdf,pfacd->x', AuVz, VVzd, Ap_Vdag_Kv)
            F21_uz[:, iz] = (CF / (na * na)) * (Nc * t1 - t2 + Nc * (t3 - t4))
            F2a_uzp[:, iz, :] = (CF * Nc / (na * na)) * np.einsum('pil,xli->xp', B3, VVzd)
            VzVd = np.einsum('jk,xik->xji', Vz, Vfv.conj())
            VVzdV = np.einsum('xbi,xic->xbc', VVzd, Vfv)
            s1 = np.einsum('pijml,xji,xlm->xp', Ap_Vdag_Kv, VzVd, Vfv) * tr_VVzd[:, None]
            s2 = np.einsum('pijml,xji,xlm->xp', Ap_Vdag_Kv, VVzd, Vfv) * tr_VVzd.conj()[:, None]
            s3 = np.einsum('pabcd,xbc,xda->xp', Ap_Vdag_Kv, VVzdV, VzVd)
            F23_uzp[:, iz, :] = (CF * Nc / (na * na)) * (s1 - s2 + s3)
        eqzv = np.exp(1j * (qsv[np.arange(M2v) // Gv, None] * Xv.ravel()[None, :] + qsv[np.arange(M2v) % Gv, None] * Yv.ravel()[None, :]))
        wqzv = eqzv * eKv[None, :] / M2v
        c21_P1 = np.sum((np.fft.fft2(F21_uz.reshape(Gv, Gv, M2v), axes=(0, 1)).reshape(M2v, M2v) / M2v) * wqzv, axis=1).real.reshape(Gv, Gv)
        c23_P1 = np.einsum('qzp,qz->qp', np.fft.fft2(F23_uzp.reshape(Gv, Gv, M2v, 2), axes=(0, 1)).reshape(M2v, M2v, 2) / M2v, wqzv).real.reshape(Gv, Gv, 2)
        c2a_P1 = np.einsum('qzp,qz->qp', np.fft.fft2(F2a_uzp.reshape(Gv, Gv, M2v, 2), axes=(0, 1)).reshape(M2v, M2v, 2) / M2v, wqzv).real.reshape(Gv, Gv, 2)

        V_fm = 0.0
        sum_inv_v, v2_P1_v = 0.0, 0.0
        for kx in range(Gv):
            for ky in range(Gv):
                k3 = np.array([qsv[kx], qsv[ky]]); k3sq = float(np.dot(k3, k3))
                if k3sq < 1e-12:
                    continue
                sum_inv_v += 1.0 / k3sq
                V_fm += (-K2_vv / k3sq) * float(S_dv[ix_K, iy_K])
                gmk3 = Gam_m(k3)
                for qx in range(Gv):
                    for qy in range(Gv):
                        l3x, l3y = (kx + qx - ix_K) % Gv, (ky + qy - iy_K) % Gv
                        l3 = np.array([qsv[l3x], qsv[l3y]]); l3sq = float(np.dot(l3, l3))
                        if l3sq < 1e-12:
                            continue
                        q1 = np.array([qsv[qx], qsv[qy]])
                        kern = (
                            (float(np.dot(k3, l3)) / (k3sq * l3sq)) * float(np.dot(q1, K_vv))
                            - float((k3 / k3sq) @ Gam_p(l3) @ K_vv)
                            + float((l3 / l3sq) @ gmk3 @ K_vv)
                        )
                        V_fm += kern * float(S2_dv[qx, qy, ix_K, iy_K].real)
                        v2_P1_v += (float(np.dot(k3, l3)) / (k3sq * l3sq)) * c21_P1[qx, qy]
                        v2_P1_v += float((-(k3 / k3sq) @ Gam_p(l3)) @ c23_P1[qx, qy])
                        v2_P1_v += float((+(l3 / l3sq) @ gmk3) @ c2a_P1[qx, qy])
        V_fm *= (Nc ** 3 / na)
        P1_V_fm = -2.0 * CF * P1_LO_v * sum_inv_v + 2.0 * v2_P1_v
        out['strong_field_virtual_P2'][str(Nc)] = {
            'G': Gv, 'Virt_direct': float(V_dir), 'Virt_formula': float(V_fm),
            'Virt_rel_err': float(abs(V_dir - V_fm) / abs(V_fm)),
            'Virt_span_1_Phi_rel_resid': v_span_res,
            'P1_Virt_extracted': P1_V_ext, 'P1_Virt_Table42': float(P1_V_fm),
            'P1_Virt_Table42_rel_err': float(abs(P1_V_ext - P1_V_fm) / abs(P1_V_fm)),
        }

    return out


def part2_exact_virtual_and_twist():
    """Verify J_V2(r) = (1/(8 pi)) ln|1 - r^2|, dilute limit C_SL^{dil} == 0, and exact twist-2/4 coeffs."""
    # 2A) Exact J_V2(r) numerical cross-check at r = 0.05, 0.5, 0.9, 1.5, 3.0, 10.0
    def f_IBx(k, r):
        A = 1.0 + r + k * k
        S = np.sqrt(A * A - 4.0 * k * k)
        return (4.0 * k * k + (1.0 + k * k) * (S - A)) / (4.0 * k * k * S)

    jv2_errs = {}
    for rv in [0.05, 0.5, 0.9, 1.5, 3.0, 10.0]:
        v1, _ = integrate.quad(lambda u: 0.5 - f_IBx(np.sqrt(u), rv), 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)
        if rv < 1.0:
            v2, _ = integrate.quad(lambda u: 1.0 / u - 0.5 / (u - rv) - f_IBx(np.sqrt(u), rv), 1.0, np.inf, epsabs=1e-13, epsrel=1e-12)
        else:
            v2a, _ = integrate.quad(lambda u: 1.0 / u - f_IBx(np.sqrt(u), rv), 1.0, 2.0 * rv - 1.0, epsabs=1e-13, epsrel=1e-12)
            v2b, _ = integrate.quad(lambda u: 1.0 / u - 0.5 / (u - rv) - f_IBx(np.sqrt(u), rv), 2.0 * rv - 1.0, np.inf, epsabs=1e-13, epsrel=1e-12)
            v2 = v2a + v2b
        num = (v1 + v2) / (4.0 * np.pi)
        ex = np.log(abs(1.0 - rv * rv)) / (8.0 * np.pi)
        jv2_errs[str(rv)] = {'numeric': num, 'analytic': ex, 'abs_err': abs(num - ex)}

    # 2B) Symbolic twist-2 & twist-4 coefficients + dilute C_SL^{dil} == 0 + k3-cutoff shift
    qx, qy, K, M2, xi = sp.symbols('qx qy K M2 xi', positive=True)
    kx, ky = qx - K, qy
    k2 = kx ** 2 + ky ** 2
    kv, Kv = [kx, ky], [K, sp.Integer(0)]
    V = [
        [-kv[m] * Kv[p] / k2 + (M2 / (k2 + M2)) * ((sp.Rational(1, 2) if m == p else 0) - kv[m] * kv[p] / k2) for p in range(2)]
        for m in range(2)
    ]
    lap = lambda e: sp.diff(e, qx, 2) + sp.diff(e, qy, 2)
    sub_xi = {M2: xi / (1 - xi) * K ** 2}
    V0 = [[sp.simplify(V[m][p].subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    dVx = [[sp.simplify(sp.diff(V[m][p], qx).subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    dVy = [[sp.simplify(sp.diff(V[m][p], qy).subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    lapV = [[sp.simplify(lap(V[m][p]).subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    V_sq = sum(V[m][p] ** 2 for m in range(2) for p in range(2))
    lap2_Vsq = sp.simplify(lap(lap(V_sq)).subs({qx: 0, qy: 0}).subs(sub_xi))
    V0_lap2V = sp.simplify(sum(V0[m][p] * lap(lap(V[m][p])).subs({qx: 0, qy: 0}).subs(sub_xi) for m in range(2) for p in range(2)))

    c_M2 = sp.factor(sp.Rational(1, 2) * sum(dVx[m][p] ** 2 + dVy[m][p] ** 2 for m in range(2) for p in range(2)))
    c_M4 = sp.factor(sp.Rational(1, 64) * lap2_Vsq - sp.Rational(1, 32) * V0_lap2V)
    c_M22 = sp.factor(-sp.Rational(1, 16) * sum(lapV[m][p] ** 2 for m in range(2) for p in range(2)))
    # Second correlated finite-Nc twist-4 invariant M22^(2) = int q1^2 q2^2 cos(2 phi12) S2 = <2 Tr(B^2) - (Tr B)^2>
    dxxV = [[sp.simplify(sp.diff(V[m][p], qx, 2).subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    dyyV = [[sp.simplify(sp.diff(V[m][p], qy, 2).subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    dxyV = [[sp.simplify(sp.diff(V[m][p], qx, 1, qy, 1).subs({qx: 0, qy: 0}).subs(sub_xi)) for p in range(2)] for m in range(2)]
    c_M22_c2 = sp.factor(-sp.Rational(1, 32) * sum((dxxV[m][p] - dyyV[m][p]) ** 2 + 4 * dxyV[m][p] ** 2 for m in range(2) for p in range(2)))

    twist = {}
    for name, c in [('M2_over_K2', c_M2), ('M4_over_K4', c_M4), ('M22_over_K4', c_M22), ('M22_c2_over_K4', c_M22_c2)]:
        c_sub = sp.factor(c - c.subs(xi, 0))
        f_xi = sp.factor(c_sub / (xi * (1 - xi)))
        res1 = sp.simplify(sp.limit((1 - xi) * f_xi, xi, 1))
        fin = sp.integrate(sp.simplify(f_xi - res1 / (1 - xi)), (xi, 0, 1))
        twist[name] = {
            'raw_xi': str(c.subs(K, 1)), 'sub_integrand': str(f_xi.subs(K, 1)),
            'C_SL_coeff': str(res1.subs(K, 1)), 'C_fin_coeff': str(fin.subs(K, 1)),
        }
    assert twist['M2_over_K2']['C_SL_coeff'] == '0' and twist['M2_over_K2']['C_fin_coeff'] == '-11/6'
    assert twist['M4_over_K4']['C_SL_coeff'] == '0' and twist['M4_over_K4']['C_fin_coeff'] == '-4/5'
    assert twist['M22_over_K4']['C_SL_coeff'] == '-1/2' and twist['M22_over_K4']['C_fin_coeff'] == '19/60'
    assert twist['M22_c2_over_K4']['C_SL_coeff'] == '1/2' and twist['M22_c2_over_K4']['C_fin_coeff'] == '67/60'

    # Dilute C_SL^{dil} == 0 check
    dV0_sq = sum((-kv[m] * Kv[p] / k2 - (K if m == 0 else 0) * Kv[p] / K ** 2) ** 2 for m in range(2) for p in range(2))
    dVinf_sq = sum((-kv[m] * (qx if p == 0 else qy) / k2) ** 2 for m in range(2) for p in range(2))
    assert sp.simplify(dVinf_sq - dV0_sq) == 0

    # k3-dependent jet cone shift on M22/K^4 and M22^(2)/K^4
    ln_k2 = sp.log(k2 / K ** 2)
    V0_00, T_00, T_11 = -kx * K / k2, sp.Rational(1, 2) - kx ** 2 / k2, sp.Rational(1, 2) - ky ** 2 / k2
    lap0 = lambda e: sp.simplify(lap(e).subs({qx: 0, qy: 0}))
    k3_shift = sp.simplify(-sp.Rational(1, 16) * (
        lap0(V0_00 * sp.Rational(1, 2) * ln_k2) * lap0(T_00)
        + lap0(T_00 * sp.Rational(1, 2) * ln_k2) * lap0(V0_00)
        + lap0(T_00 * sp.Rational(1, 2) * ln_k2) * lap0(T_00)
        + lap0(T_11 * sp.Rational(1, 2) * ln_k2) * lap0(T_11)
    ))
    assert sp.simplify(k3_shift * K ** 4 - sp.Rational(1, 4)) == 0
    V0_all = [[-kv[m] * Kv[p] / k2 for p in range(2)] for m in range(2)]
    T_all = [[(sp.Rational(1, 2) if m == p else 0) - kv[m] * kv[p] / k2 for p in range(2)] for m in range(2)]
    q2op = lambda expr: (sp.simplify((sp.diff(expr, qx, 2) - sp.diff(expr, qy, 2)).subs({qx: 0, qy: 0})), sp.simplify((2 * sp.diff(expr, qx, 1, qy, 1)).subs({qx: 0, qy: 0})))
    def _q2dot(A, B):
        tot = sp.Integer(0)
        for m in range(2):
            for p in range(2):
                a1, a2 = q2op(A[m][p]); b1, b2 = q2op(B[m][p])
                tot += a1 * b1 + a2 * b2
        return tot
    V0L_all = [[V0_all[m][p] * sp.Rational(1, 2) * ln_k2 for p in range(2)] for m in range(2)]
    TL_all = [[T_all[m][p] * sp.Rational(1, 2) * ln_k2 for p in range(2)] for m in range(2)]
    k3_shift_c2 = sp.simplify(-sp.Rational(1, 32) * (_q2dot(V0L_all, T_all) + _q2dot(TL_all, V0_all) + _q2dot(TL_all, T_all)))
    assert sp.simplify(k3_shift_c2 * K ** 4 + sp.Rational(3, 8)) == 0

    # Numerical check of correlated 2-invariant twist-4 formula at K=50 across 5 angles phi12 (SU(Nc) parity-even)
    K_t4 = 50.0; Kv_t4 = np.array([K_t4, 0.0]); K2_t4 = K_t4 ** 2
    ths_t4 = np.linspace(0.0, 2.0 * np.pi, 256, endpoint=False)
    corr_t4_rows = []
    for phi12 in [0.0, np.pi / 6.0, np.pi / 4.0, np.pi / 3.0, np.pi / 2.0]:
        csl_a, dnl_a = 0.0, 0.0
        for sh in (0.0, np.pi):
            q1_t = np.stack([np.cos(ths_t4), np.sin(ths_t4)], axis=1)
            q2_t = np.stack([np.cos(ths_t4 + phi12 + sh), np.sin(ths_t4 + phi12 + sh)], axis=1)
            k1_t, k2_t = q1_t - Kv_t4[None, :], q2_t - Kv_t4[None, :]
            k1s, k2s = np.sum(k1_t ** 2, axis=1), np.sum(k2_t ** 2, axis=1)
            l1, l2 = np.log(K2_t4 / k1s), np.log(K2_t4 / k2s)
            wSL = np.sum(k1_t * Kv_t4[None, :], axis=1) / k1s + 0.5
            wFn = (np.sum(k1_t * Kv_t4[None, :], axis=1) / k1s) * l1 + 0.5 * (l1 - 1.0)
            V0_1, T_1 = np.zeros((256, 2, 2)), np.zeros((256, 2, 2))
            V0_2, T_2 = np.zeros((256, 2, 2)), np.zeros((256, 2, 2))
            for m in range(2):
                for p in range(2):
                    V0_1[:, m, p] = -k1_t[:, m] * Kv_t4[p] / k1s
                    T_1[:, m, p] = (0.5 if m == p else 0.0) - k1_t[:, m] * k1_t[:, p] / k1s
                    V0_2[:, m, p] = -k2_t[:, m] * Kv_t4[p] / k2s
                    T_2[:, m, p] = (0.5 if m == p else 0.0) - k2_t[:, m] * k2_t[:, p] / k2s
            v12, v21, tt12 = np.einsum('imp,imp->i', V0_1, T_2), np.einsum('imp,imp->i', V0_2, T_1), np.einsum('imp,imp->i', T_1, T_2)
            ds = k1s - k2s; sm = np.abs(ds) <= 1e-10 * (k1s + k2s)
            lTT = np.where(sm, np.log(K2_t4 / k1s) - 1.0, np.log(K2_t4) - (k1s * np.log(k1s) - k2s * np.log(k2s)) / np.where(sm, 1.0, ds))
            V0_0, T_0 = np.array([[1.0, 0.0], [0.0, 0.0]]), np.array([[-0.5, 0.0], [0.0, 0.5]])
            v01, tt01 = np.einsum('mp,imp->i', V0_0, T_1), np.einsum('mp,imp->i', T_0, T_1)
            sm0 = np.abs(K2_t4 - k1s) <= 1e-10 * (K2_t4 + k1s)
            lTT0 = np.where(sm0, -1.0, np.log(K2_t4) - (K2_t4 * np.log(K2_t4) - k1s * np.log(k1s)) / np.where(sm0, 1.0, K2_t4 - k1s))
            wdil = (wFn + 0.5) + 2.0 * (-(v01 * l1 + tt01 * lTT0) - 0.5)
            csl_a += 0.5 * float(np.mean(wSL - (v12 + v21 + tt12)))
            dnl_a += 0.5 * float(np.mean(wFn - (v12 * l2 + v21 * l1 + tt12 * lTT) - wdil))
        c2p = float(np.cos(2.0 * phi12))
        corr_t4_rows.append({
            'phi12_over_pi': float(phi12 / np.pi), 'cos2phi': c2p,
            'K4_C_SL': float(K2_t4 ** 2 * csl_a), 'K4_C_SL_exact': -0.5 * (1.0 - c2p),
            'K4_D_nl': float(K2_t4 ** 2 * dnl_a), 'K4_D_nl_exact': (19.0 + 67.0 * c2p) / 60.0,
        })
    # 2C) First-principles raw 2D (k3, phi) virtual loop check (arbitrary non-parallel K, Delta)
    K_2d, D_2d = np.array([1.3, -0.7]), np.array([0.8, 1.1])
    D_len = float(np.linalg.norm(D_2d))
    KdotD, K2_2d = float(np.dot(K_2d, D_2d)), float(np.dot(K_2d, K_2d))
    q1K_2d = float(np.dot(K_2d + D_2d, K_2d))
    phi_sing = float(np.arctan2(-D_2d[1], -D_2d[0])) % (2.0 * np.pi)
    raw_2d_virt = {}
    for rv in [0.25, 0.70, 1.50, 3.00]:
        Mg2_r = rv * D_len * D_len
        def _phi_avg(k3):
            k3sq = k3 * k3
            def _fp(phi):
                k3x, k3y = k3 * np.cos(phi), k3 * np.sin(phi)
                l3x, l3y = k3x + D_2d[0], k3y + D_2d[1]
                l3sq = l3x * l3x + l3y * l3y
                k3l3 = k3x * l3x + k3y * l3y
                k3K, l3K = k3x * K_2d[0] + k3y * K_2d[1], l3x * K_2d[0] + l3y * K_2d[1]
                return (
                    (k3l3 / (k3sq * l3sq)) * (q1K_2d - K2_2d)
                    - (k3l3 * l3K + 0.5 * Mg2_r * k3K) / (k3sq * (l3sq + Mg2_r))
                    + (k3l3 * k3K - 0.5 * Mg2_r * l3K) / (l3sq * (k3sq - Mg2_r))
                )
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', integrate.IntegrationWarning)
                return integrate.quad(_fp, 0.0, 2.0 * np.pi, points=[phi_sing], epsabs=1e-10, epsrel=1e-9, limit=150)[0] / (2.0 * np.pi)
        kp = np.sqrt(rv) * D_len
        ep = min(0.2 * kp, 0.2 * abs(kp - D_len), 0.2 * D_len)
        rf = lambda k: (k / (2.0 * np.pi)) * _phi_avg(k)
        segs = (
            [(1e-8, kp - ep), (kp + ep, D_len), (D_len, 20.0 * max(D_len, kp)), (20.0 * max(D_len, kp), np.inf)]
            if kp < D_len else
            [(1e-8, D_len), (D_len, kp - ep), (kp + ep, 20.0 * max(D_len, kp)), (20.0 * max(D_len, kp), np.inf)]
        )
        tot2d = sum(integrate.quad(rf, a, b, epsabs=1e-10, epsrel=1e-9, limit=120)[0] for a, b in segs)
        tot2d += integrate.quad(lambda t: rf(kp + t) + rf(kp - t), 1e-9, ep, epsabs=1e-10, epsrel=1e-9, limit=120)[0]
        ex2d = (KdotD / (8.0 * np.pi)) * np.log(abs(1.0 - rv * rv))
        raw_2d_virt[str(rv)] = {'raw_2d': float(tot2d), 'analytic': float(ex2d), 'abs_err': float(abs(tot2d - ex2d))}

    # 2D) Raw numerical Mg^2-integration check vs C_DL ln^2 + C_SL ln + C_fin (correlated S2 != S*S target + continuum GBW)
    qs_r = np.array([[0.0, 0.0], [0.7, 0.4], [-0.5, 0.9], [1.1, -0.6], [-0.8, -0.7]])
    K_r = np.array([1.4, 0.3]); K2_r = float(np.dot(K_r, K_r))
    w_c1 = np.array([0.15, 0.25, 0.20, 0.10, 0.30])
    w_c2 = np.array([0.30, 0.10, 0.15, 0.35, 0.10])
    S_r = 0.4 * w_c1 + 0.6 * w_c2
    S2_r = 0.4 * np.outer(w_c1, w_c1) + 0.6 * np.outer(w_c2, w_c2)
    S2_qK = 0.4 * w_c1 * 0.22 + 0.6 * w_c2 * 0.31
    def _Vm(q, m2):
        k = q - K_r; k2 = float(np.dot(k, k))
        v0 = -np.outer(k, K_r) / k2
        return v0 if m2 == 0.0 else v0 + (m2 / (k2 + m2)) * (0.5 * np.eye(2) - np.outer(k, k) / k2)
    def _dIRV_disc(m2):
        Vm = [_Vm(q, m2) for q in qs_r]; V0 = [_Vm(q, 0.0) for q in qs_r]
        val = 0.0
        for i in range(len(qs_r)):
            val += S_r[i] * (float(np.sum(Vm[i] ** 2)) - float(np.sum(V0[i] ** 2)))
            k1 = qs_r[i] - K_r; k1sq = float(np.dot(k1, k1))
            val += (float(np.dot(K_r, k1)) / (8.0 * np.pi)) * np.log(abs(1.0 - (m2 ** 2) / (k1sq ** 2))) * S2_qK[i]
            for j in range(len(qs_r)):
                val -= S2_r[i, j] * (float(np.sum(Vm[i] * Vm[j])) - float(np.sum(V0[i] * V0[j])))
        return val
    C_DL_d = sum((float(np.dot(K_r, qs_r[i] - K_r)) / (8.0 * np.pi)) * S2_qK[i] for i in range(len(qs_r)))
    C_SL_d = C_fin_d = 0.0
    Tl_d = [0.5 * np.eye(2) - np.outer(q - K_r, q - K_r) / float(np.dot(q - K_r, q - K_r)) for q in qs_r]
    V0_d = [_Vm(q, 0.0) for q in qs_r]
    for i in range(len(qs_r)):
        k1 = qs_r[i] - K_r; k1sq = float(np.dot(k1, k1)); lnk1 = np.log(K2_r / k1sq)
        C_SL_d += S_r[i] * (float(np.dot(k1, K_r)) / k1sq + 0.5) + (float(np.dot(K_r, k1)) / (4.0 * np.pi)) * lnk1 * S2_qK[i]
        C_fin_d += S_r[i] * ((float(np.dot(k1, K_r)) / k1sq) * lnk1 + 0.5 * (lnk1 - 1.0)) + (float(np.dot(K_r, k1)) / (8.0 * np.pi)) * (lnk1 ** 2 - np.pi ** 2 / 6.0) * S2_qK[i]
        for j in range(len(qs_r)):
            k2 = qs_r[j] - K_r; k2sq = float(np.dot(k2, k2)); lnk2 = np.log(K2_r / k2sq)
            v0t, tv0, tt = float(np.sum(V0_d[i] * Tl_d[j])), float(np.sum(Tl_d[i] * V0_d[j])), float(np.sum(Tl_d[i] * Tl_d[j]))
            C_SL_d -= S2_r[i, j] * (v0t + tv0 + tt)
            L = np.log(K2_r) - (k1sq * np.log(k1sq) - k2sq * np.log(k2sq)) / (k1sq - k2sq) if abs(k1sq - k2sq) > 1e-12 else np.log(K2_r / k1sq) - 1.0
            C_fin_d -= S2_r[i, j] * (v0t * lnk2 + tv0 * lnk1 + tt * L)
    spts = sorted([float(np.dot(q - K_r, q - K_r)) for q in qs_r])
    mspl = 0.5 * spts[0]
    vlo_d, _ = integrate.quad(lambda m: _dIRV_disc(m) / m, 0.0, mspl, epsabs=1e-12, epsrel=1e-11, limit=200)
    raw_mg2_disc = {}
    for Lr in [1e3, 1e4, 1e5, 1e6]:
        Lam2 = Lr * K2_r
        vhi_d, _ = integrate.quad(lambda t: _dIRV_disc(np.exp(t)), np.log(mspl), np.log(Lam2), points=[np.log(p) for p in spts if p < Lam2], epsabs=1e-12, epsrel=1e-11, limit=400)
        lnL = np.log(Lr)
        an_v = C_DL_d * lnL ** 2 + C_SL_d * lnL + C_fin_d
        raw_mg2_disc[f'{Lr:.0e}'] = {'raw': float(vlo_d + vhi_d), 'analytic': float(an_v), 'diff': float((vlo_d + vhi_d) - an_v)}

    # Continuum GBW raw Mg^2-integration at K = 1.0, 2.0, 5.0 for Lam^2/K^2 = 1e4, 1e5
    raw_mg2_gbw = {}
    for Kg in [1.0, 2.0, 5.0]:
        K2g = Kg * Kg; S_Kg = 4.0 * np.pi * np.exp(-K2g); kmax_g = Kg + 10.0
        mu_g = lambda n, k: (2.0 * k) * np.exp(-((Kg - k) ** 2)) * (-1.0 if n % 2 == 1 else 1.0) * special.ive(n, 2.0 * Kg * k)
        Aig = lambda n, fn: integrate.quad(lambda k: mu_g(n, k) * fn(k), 0.0, kmax_g, points=[Kg], epsabs=1e-11, epsrel=1e-10, limit=250)[0]
        A1_invk_g = Aig(1, lambda k: 1.0 / k)
        A2_1_g = Aig(2, lambda k: 1.0)
        A2_lnk_g = Aig(2, lambda k: np.log(K2g / k ** 2))
        C_DL_g = -K2g * S_Kg / (8.0 * np.pi)
        C_SL_g = (Kg * A1_invk_g + 0.5) - (Kg * A1_invk_g * A2_1_g + 0.5 * A2_1_g ** 2) + S_Kg * (Kg / (4.0 * np.pi)) * Aig(1, lambda k: k * np.log(K2g / k ** 2))
        klo_g, khi_g = max(1e-12, Kg - 8.5), Kg + 8.5
        xgg, wgg = np.polynomial.legendre.leggauss(96)
        ksg = 0.5 * (khi_g - klo_g) * xgg + 0.5 * (khi_g + klo_g); wsg = 0.5 * (khi_g - klo_g) * wgg
        m2g = mu_g(2, ksg) * wsg
        k1sg, k2sg = np.broadcast_to(ksg[:, None] ** 2, (96, 96)), np.broadcast_to(ksg[None, :] ** 2, (96, 96))
        dsg = k1sg - k2sg
        with np.errstate(divide='ignore', invalid='ignore'):
            kTTg = np.where(np.abs(dsg) > 1e-10 * (k1sg + k2sg), np.log(K2g) - (k1sg * np.log(k1sg) - k2sg * np.log(k2sg)) / dsg, np.log(K2g / k1sg) - 1.0)
        C_fin_g = (
            Kg * Aig(1, lambda k: np.log(K2g / k ** 2) / k) + 0.5 * (Aig(0, lambda k: np.log(K2g / k ** 2)) - 1.0)
            - Kg * A1_invk_g * A2_lnk_g - 0.5 * float(m2g @ kTTg @ m2g)
            + S_Kg * (Kg / (8.0 * np.pi)) * Aig(1, lambda k: k * (np.log(K2g / k ** 2) ** 2 - np.pi ** 2 / 6.0))
        )
        def _dIRV_gbw(m2):
            R_S = Kg * Aig(1, lambda k: m2 / (k * (k ** 2 + m2))) + 0.5 * Aig(0, lambda k: (m2 / (k ** 2 + m2)) ** 2)
            A2f = Aig(2, lambda k: m2 / (k ** 2 + m2))
            R_S2 = -(Kg * A1_invk_g * A2f + 0.5 * A2f ** 2)
            ks_m = np.sqrt(m2)
            V_g = S_Kg * (Kg / (8.0 * np.pi)) * integrate.quad(lambda k: mu_g(1, k) * k * np.log(abs(1.0 - (m2 ** 2) / (k ** 4))), 0.0, kmax_g, points=[p for p in [Kg, ks_m] if 0.0 < p < kmax_g], epsabs=1e-10, epsrel=1e-9, limit=200)[0]
            return R_S + R_S2 + V_g
        m0_g = 0.05
        vlo_g, _ = integrate.quad(lambda m: _dIRV_gbw(m) / m, 0.0, m0_g, epsabs=1e-9, epsrel=1e-8, limit=80)
        raw_mg2_gbw[str(Kg)] = {}
        for Lr in [1e4, 1e5]:
            vhi_g, _ = integrate.quad(lambda t: _dIRV_gbw(np.exp(t)), np.log(m0_g), np.log(Lr * K2g), epsabs=1e-8, epsrel=1e-7, limit=120)
            lnL = np.log(Lr)
            an_g = C_DL_g * lnL ** 2 + C_SL_g * lnL + C_fin_g
            raw_mg2_gbw[str(Kg)][f'{Lr:.0e}'] = {'raw': float(vlo_g + vhi_g), 'analytic': float(an_g), 'diff': float((vlo_g + vhi_g) - an_g)}

    # 2E) Exact M_g^2 = 0 BK/JIMWLK check: 4 * I_{R+V}^(P2)(K; 0)/(Nc^3/Na) == K^2 * [dS(K)/dY]_{BK}/(alpha_s Nc)
    def _bk_coord_gbw(r):
        a = 0.25 * r * r
        if a < 1e-12:
            return 0.0
        i1, _ = integrate.quad(lambda u: np.expm1(0.5 * (a - u)) / ((a - u) * (u + a)), 0.0, a, epsabs=1e-13, epsrel=1e-12)
        i2, _ = integrate.quad(lambda u: np.expm1(0.5 * (a - u)) / ((u - a) * (u + a)), a, np.inf, epsabs=1e-13, epsrel=1e-12)
        return (r * r / (2.0 * np.pi)) * np.exp(-a) * (i1 + i2)

    bk_zero_check = {}
    for Kbk in [0.5, 1.0, 2.0, 3.0]:
        bk_k, _ = integrate.quad(lambda r: 2.0 * np.pi * r * special.j0(Kbk * r) * _bk_coord_gbw(r), 0.0, 18.0, epsabs=1e-11, epsrel=1e-10, limit=300)
        lhs_bk = Kbk * Kbk * bk_k
        S_Kbk = 4.0 * np.pi * np.exp(-Kbk * Kbk)
        S_avg_bk = lambda k: 4.0 * np.pi * np.exp(-((Kbk - k) ** 2)) * special.ive(0, 2.0 * Kbk * k)
        r1_lo, _ = integrate.quad(lambda k: (S_avg_bk(k) - S_Kbk) / (2.0 * np.pi * k), 0.0, Kbk, epsabs=1e-12, epsrel=1e-11)
        r1_hi, _ = integrate.quad(lambda k: S_avg_bk(k) / (2.0 * np.pi * k), Kbk, Kbk + 12.0, epsabs=1e-12, epsrel=1e-11)
        v_ln, _ = integrate.quad(lambda k: (k / (2.0 * np.pi)) * S_avg_bk(k) * np.log(k / Kbk), 0.0, Kbk + 12.0, points=[Kbk], epsabs=1e-12, epsrel=1e-11)
        rhs_4irv = 4.0 * (Kbk * Kbk * (r1_lo + r1_hi - (S_Kbk / (2.0 * np.pi)) * v_ln) - (1.0 - np.exp(-Kbk * Kbk)) ** 2)
        bk_zero_check[str(Kbk)] = {
            'BK_coord_FT': float(lhs_bk), 'four_I_RV_0': float(rhs_4irv),
            'rel_err': float(abs(rhs_4irv - lhs_bk) / abs(lhs_bk)),
        }

    return {
        'JV2_check': jv2_errs,
        'JV2_max_err': max(v['abs_err'] for v in jv2_errs.values()),
        'raw_2D_virtual_loop_check': raw_2d_virt,
        'raw_2D_virtual_max_err': max(v['abs_err'] for v in raw_2d_virt.values()),
        'raw_Mg2_integration_correlated_S2': raw_mg2_disc,
        'raw_Mg2_integration_GBW': raw_mg2_gbw,
        'bk_jimwlk_Mg2_zero_check': bk_zero_check,
        'bk_jimwlk_max_rel_err': max(v['rel_err'] for v in bk_zero_check.values()),
        'dilute_C_SL_identically_zero': True,
        'twist_coeffs': twist,
        'k3_cone_M22_shift': '1/4',
        'k3_cone_M22_total_C_fin': '17/30',
        'k3_cone_M22_c2_shift': '-3/8',
        'k3_cone_M22_c2_total_C_fin': '89/120',
        'mv_wishart_M22_c2_over_M22': '2/Nc^2',
        'correlated_twist4_check': corr_t4_rows,
    }


def part3_analytic_closure_proofs():
    """GBW full K-curve, Gaussian MV Mellin theorem, Cartan SU(Nc) zero-assumption proof, 20-target Closure 3 test."""
    # 3A) Exact GBW full K/Qs scan
    Qs = 1.0
    def make_mu(K):
        def mu(n, k):
            z = 2.0 * K * k / (Qs * Qs)
            sign = -1.0 if (n % 2 == 1) else 1.0
            return (2.0 * k / (Qs * Qs)) * np.exp(-((K - k) ** 2) / (Qs * Qs)) * sign * special.ive(n, z)
        return mu

    gbw_rows = []
    for K in [0.3, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]:
        mu = make_mu(K)
        kmax = K + 10.0 * Qs
        A_int = lambda n, fn: integrate.quad(lambda k: mu(n, k) * fn(k), 0.0, kmax, points=[K], epsabs=1e-12, epsrel=1e-11, limit=250)[0]
        S_K = (4.0 * np.pi / Qs ** 2) * np.exp(-(K / Qs) ** 2)
        F2_K = K ** 2 * S_K
        F1_K = 2.0 * np.pi * (special.exp1(K ** 2 / (3.0 * Qs ** 2)) - special.exp1(K ** 2 / Qs ** 2))
        C_DL = -F2_K / (8.0 * np.pi)
        A1_invk = A_int(1, lambda k: 1.0 / k)
        A2_1 = A_int(2, lambda k: 1.0)
        A2_lnk = A_int(2, lambda k: np.log(K ** 2 / k ** 2))
        C_SL = (K * A1_invk + 0.5) - (K * A1_invk * A2_1 + 0.5 * A2_1 ** 2) + S_K * (K / (4.0 * np.pi)) * A_int(1, lambda k: k * np.log(K ** 2 / k ** 2))
        R_S_fin = K * A_int(1, lambda k: np.log(K ** 2 / k ** 2) / k) + 0.5 * (A_int(0, lambda k: np.log(K ** 2 / k ** 2)) - 1.0)
        R_S2_cross = -K * A1_invk * A2_lnk
        k_lo, k_hi = max(1e-12, K - 8.5 * Qs), K + 8.5 * Qs
        xg, wg = np.polynomial.legendre.leggauss(96)
        ks = 0.5 * (k_hi - k_lo) * xg + 0.5 * (k_hi + k_lo)
        ws = 0.5 * (k_hi - k_lo) * wg
        m2 = mu(2, ks) * ws
        k1sq, k2sq = np.broadcast_to(ks[:, None] ** 2, (96, 96)), np.broadcast_to(ks[None, :] ** 2, (96, 96))
        diff_sq = k1sq - k2sq
        with np.errstate(divide='ignore', invalid='ignore'):
            kern_TT = np.where(
                np.abs(diff_sq) > 1e-10 * (k1sq + k2sq),
                np.log(K ** 2) - (k1sq * np.log(k1sq) - k2sq * np.log(k2sq)) / diff_sq,
                np.log(K ** 2 / k1sq) - 1.0,
            )
        R_S2_TT = -0.5 * float(m2 @ kern_TT @ m2)
        V_fin = S_K * (K / (8.0 * np.pi)) * A_int(1, lambda k: k * (np.log(K ** 2 / k ** 2) ** 2 - np.pi ** 2 / 6.0))
        C_fin = R_S_fin + R_S2_cross + R_S2_TT + V_fin
        C_fin_sub = C_fin + (11.0 / 6.0) * Qs ** 2 / K ** 2
        gbw_rows.append({
            'K_over_Qs': K, 'F1': F1_K, 'F2': F2_K, 'C_DL': C_DL, 'C_SL': C_SL,
            'C_fin': C_fin, 'C_fin_sub_DGLAP': C_fin_sub,
            'K4_C_SL': K ** 4 * C_SL, 'K4_C_fin_sub': K ** 4 * C_fin_sub,
        })

    # 3B) Exact Gaussian MV Mellin-derivative theorem
    s, r = sp.symbols('s r', positive=True)
    R_gbw = float(sp.diff(sp.Rational(1, 2) * sp.gamma(s) * ((3 ** s - 1) / s - 2 * s), s).subs(s, 2).evalf())
    R_mv1 = float(sp.diff(sp.gamma(s) * (2 ** (s - 1) - s), s).subs(s, 2).evalf())
    R_mv2_expr = (-r + sp.log((r + 1) ** (r ** 2 + 1) / r ** (r ** 2))) / r
    mellin_theorem = {
        'GBW_Ilog_over_M2sq': R_gbw,
        'MV_1scale_Olam2_Ilog_over_M2sq': R_mv1,
        'MV_2scale_R12_values': {str(rv): float(R_mv2_expr.subs(r, rv).evalf()) for rv in [1.0, 2.0, 5.0, 10.0, 50.0]},
    }

    # 3C) Exact zero-assumption algebraic Cartan SU(Nc) disproof of Closure 3 for ALL Nc >= 2
    N = sp.Symbol('N', positive=True)
    c2_sym = -(2 * N - 3) / (4 * (N - 2))
    c3_sym = -(N - 6) / (N - 2)
    rho_coeff = sp.simplify(2 * ((3 - 2 * N) * sp.log(2) + (N - 2) * sp.log(sp.Rational(27, 8))) / (N - 2))
    rhoh_coeff = sp.simplify(4 * (-2 * (N - 6) * sp.log(2) + 3 * (N - 2) * sp.log(3)) / (N - 2))
    cartan_proof = {
        'even_Nc_single_ensemble': 'F1 - F2 == 0 identically; C_SL = 2*pi*ln(2)*K^2*rho(K) > 0; (C_fin - C_dil) = +(43/30)*M_p4/K^4 + O(K^-6) > 0 (units 4 alpha_s Nc^3/Na)',
        'general_Nc_ge3_c2': str(c2_sym), 'general_Nc_ge3_c3': str(c3_sym),
        'general_Nc_ge3_Cfin_p6_coeff': str(sp.factor((529 * N - 816) / (560 * N ** 2 * (N - 2)))),
        'Nc_table': {},
    }
    cfin_p6_sym = sp.factor((529 * N - 816) / (560 * N ** 2 * (N - 2)))
    for nv in [3, 4, 5, 100]:
        cartan_proof['Nc_table'][str(nv)] = {
            'c2': float(c2_sym.subs(N, nv)), 'c3': float(c3_sym.subs(N, nv)),
            'rho_coeff': float(rho_coeff.subs(N, nv).evalf()),
            'rho_half_coeff': float(rhoh_coeff.subs(N, nv).evalf()),
            'Cfin_minus_Cdil_p6_exact': float(cfin_p6_sym.subs(N, nv).evalf()),
        }
    # Verify pointwise Real C_SL == 0 for arbitrary (K, p, phi, lams), AND verify exact C_fin - C_dil O(1/K^4), O(1/K^6) on a p0=1 ring at K=20!
    phi_q = np.linspace(0, 2 * np.pi, 256, endpoint=False)
    cq, sq = np.cos(phi_q), np.sin(phi_q)
    max_real_csl = 0.0
    for lams in ([1.0, -1.0], [0.5, 0.5, -1.0], [1.0, -1.0, 0.0]):
        n = len(lams)
        for p_v in [0.4, 1.7, 3.1]:
            K_v = 1.0
            RS = np.zeros_like(phi_q)
            V0 = np.zeros((n, 2, 2, len(phi_q)))
            Tm = np.zeros((n, 2, 2, len(phi_q)))
            for idx, la in enumerate(lams):
                kx_, ky_ = la * p_v * cq - K_v, la * p_v * sq
                k2_ = kx_ ** 2 + ky_ ** 2
                RS += (1.0 / n) * (kx_ * K_v / k2_ + 0.5)
                V0[idx, 0, 0], V0[idx, 1, 0] = -kx_ * K_v / k2_, -ky_ * K_v / k2_
                Tm[idx, 0, 0], Tm[idx, 0, 1] = 0.5 - kx_ ** 2 / k2_, -kx_ * ky_ / k2_
                Tm[idx, 1, 0], Tm[idx, 1, 1] = -kx_ * ky_ / k2_, 0.5 - ky_ ** 2 / k2_
            mV0, mT = np.mean(V0, axis=0), np.mean(Tm, axis=0)
            RS2 = -(2.0 * np.sum(mV0 * mT, axis=(0, 1)) + np.sum(mT * mT, axis=(0, 1)))
            max_real_csl = max(max_real_csl, float(np.max(np.abs(RS + RS2))))
    cartan_proof['pointwise_real_CSL_max_err'] = max_real_csl

    def ring_cfin_minus_cdil(lams_nz, n_val, K_v, p0):
        all_l = list(lams_nz) + [0.0] * (n_val - len(lams_nz))
        RS = np.zeros_like(phi_q)
        Rd = np.zeros_like(phi_q)
        V0 = np.zeros((n_val, 2, 2, len(phi_q)))
        Tm = np.zeros((n_val, 2, 2, len(phi_q)))
        k2a = np.zeros((n_val, len(phi_q)))
        lnka = np.zeros((n_val, len(phi_q)))
        for idx, la in enumerate(all_l):
            qx_, qy_ = la * p0 * cq, la * p0 * sq
            kx_, ky_ = qx_ - K_v, qy_
            q2_, k2_ = qx_ ** 2 + qy_ ** 2, kx_ ** 2 + ky_ ** 2
            k2a[idx] = k2_
            lnk_ = np.log((K_v ** 2) / k2_)
            lnka[idx] = lnk_
            RS += (1.0 / n_val) * ((kx_ * K_v / k2_) * lnk_ + 0.5 * (lnk_ - 1.0))
            V0[idx, 0, 0], V0[idx, 1, 0] = -kx_ * K_v / k2_, -ky_ * K_v / k2_
            Tm[idx, 0, 0], Tm[idx, 0, 1] = 0.5 - kx_ ** 2 / k2_, -kx_ * ky_ / k2_
            Tm[idx, 1, 0], Tm[idx, 1, 1] = -kx_ * ky_ / k2_, 0.5 - ky_ ** 2 / k2_
            if la != 0.0:
                Rd += (1.0 / n_val) * (-1.0 + (K_v ** 2 * k2_ + k2_ ** 2 - (K_v ** 2 + 3.0 * k2_) * q2_ + q2_ ** 2) / (2.0 * k2_ * (K_v ** 2 - k2_)) * lnk_)
        R_S2 = -2.0 * np.sum(np.mean(V0, axis=0) * np.mean(Tm * lnka[:, None, None, :], axis=0), axis=(0, 1))
        for a_ in range(n_val):
            for b_ in range(n_val):
                tt = np.sum(Tm[a_] * Tm[b_], axis=(0, 1))
                d2 = k2a[a_] - k2a[b_]
                L = np.where(
                    np.abs(d2) > 1e-10 * (k2a[a_] + k2a[b_]),
                    np.log(K_v ** 2) - (k2a[a_] * np.log(k2a[a_]) - k2a[b_] * np.log(k2a[b_])) / np.where(np.abs(d2) > 1e-10 * (k2a[a_] + k2a[b_]), d2, 1.0),
                    np.log((K_v ** 2) / k2a[a_]) - 1.0,
                )
                R_S2 -= (1.0 / (n_val * n_val)) * tt * L
        return float(np.mean(RS + R_S2 - Rd))

    K_ring = 20.0
    cartan_proof['Cfin_minus_Cdil_ring_K20'] = {
        'Nc2_H0_K4_val': K_ring ** 4 * ring_cfin_minus_cdil([1.0, -1.0], 2, K_ring, 1.0),
        'Nc2_H0_exact': 43.0 / 30.0,
    }
    for nv in [3, 4, 5]:
        c2v, c3v = -(2 * nv - 3) / (4 * (nv - 2)), -(nv - 6) / (nv - 2)
        v_comb = (
            ring_cfin_minus_cdil([0.5, 0.5, -1.0], nv, K_ring, 1.0)
            + c2v * ring_cfin_minus_cdil([1.0, -1.0], nv, K_ring, 1.0)
            + c3v * ring_cfin_minus_cdil([1.0, -1.0], nv, K_ring, 0.5)
        )
        cartan_proof['Cfin_minus_Cdil_ring_K20'][f'Nc{nv}_comb_K6_val'] = K_ring ** 6 * v_comb
        cartan_proof['Cfin_minus_Cdil_ring_K20'][f'Nc{nv}_comb_exact'] = float(cfin_p6_sym.subs(N, nv).evalf())

    # 3D) Overdetermined 20-target Gaussian MV Closure 3 numerical test (on 1-scale + 2-scale smooth Gaussian MV targets at O(lambda^2) + GBW!)
    # Notice: for ANY target W with known (F1(ell), F2(ell)) on an L=6-node momentum grid (or using 20 distinct targets
    # with 8 K-values -> 20 equations > 16 unknowns for an arbitrary linear map (K1, K2) on a discrete momentum basis!):
    # Specifically, test Closure 3 on 24 distinct smooth Gaussian/GBW targets parameterized by
    #   Target_a: exact O(lambda^2) 2-scale MV with (L1=1, L2=sqrt(r), w1, w2) where F1-F2 is known analytically in closed form!
    # For each target, exact asymptotic O(1/K^4) target value is C_SL * K^4 = -0.5 * M_2^2 (and C_fin_nl * K^4 = +(19/60) * M_2^2),
    # while F1(ell) - F2(ell) is evaluated on N_ell = 12 quadrature nodes ell in [0.1, 6.0]!
    # 24 targets > 12 unknowns => overdetermined linear system A @ k1 = b!
    ell_grid = np.geomspace(0.15, 5.5, 12)
    x_grid = ell_grid ** 2
    targets_params = [
        # (a1, a2, w1, w2) with a_i = L_i^2 / 4, gamma = w1(1-e^{-a1 r^2}) + w2(1-e^{-a2 r^2})
        (0.25, 0.25, 1.0, 0.0), (0.5, 0.5, 1.0, 0.0), (1.0, 1.0, 1.0, 0.0), (2.0, 2.0, 1.0, 0.0),
        (0.25, 0.5, 1.0, 1.0), (0.25, 1.0, 1.0, 1.0), (0.25, 2.0, 1.0, 1.0), (0.25, 4.0, 1.0, 1.0),
        (0.25, 0.75, 1.0, 0.5), (0.25, 1.5, 1.0, 0.5), (0.25, 3.0, 1.0, 0.5), (0.25, 6.0, 1.0, 0.5),
        (0.5, 1.5, 0.7, 1.3), (0.5, 3.0, 0.7, 1.3), (0.5, 5.0, 0.7, 1.3), (0.3, 2.5, 1.2, 0.4),
        (0.4, 1.2, 0.5, 1.5), (0.4, 3.6, 0.5, 1.5), (0.6, 2.4, 1.0, 0.8), (0.8, 4.0, 0.6, 1.1),
        (0.15, 1.0, 1.0, 1.0), (0.15, 3.0, 1.0, 1.0), (0.2, 0.8, 1.5, 0.5), (0.35, 1.8, 0.9, 1.1),
    ]
    A_dF = np.zeros((len(targets_params) + 1, len(ell_grid)))
    b_M22 = np.zeros(len(targets_params) + 1)
    for it, (a1, a2, w1, w2) in enumerate(targets_params):
        ais, wis = [a1, a2], [w1, w2]
        M2 = 4.0 * (w1 * a1 + w2 * a2)
        b_M22[it] = M2 ** 2
        dF_x = np.zeros_like(x_grid)
        for i in range(2):
            for j in range(2):
                ai, aj = ais[i], ais[j]
                Aij = ai + aj
                term1 = -2.0 * np.pi * ((x_grid / (4.0 * ai)) * np.exp(-x_grid / (4.0 * ai)) + (x_grid / (4.0 * aj)) * np.exp(-x_grid / (4.0 * aj)))
                term2 = (4.0 * np.pi / Aij ** 2) * (2.0 * ai * aj + 0.5 * (ai - aj) ** 2 * (x_grid / (4.0 * Aij))) * np.exp(-x_grid / (4.0 * Aij))
                dF_x += wis[i] * wis[j] * (term1 + term2)
        A_dF[it] = dF_x
    # Add pure GBW (Qs = 1.0, M2^2 = 1.0)!
    A_dF[-1] = 2.0 * np.pi * (special.exp1(x_grid / 3.0) - special.exp1(x_grid)) - 4.0 * np.pi * x_grid * np.exp(-x_grid)
    b_M22[-1] = 1.0
    # Normalize each row by b_M22 so all targets have O(1) weight:
    A_n = A_dF / b_M22[:, None]
    b_n = np.ones_like(b_M22)
    coef, *_ = np.linalg.lstsq(A_n, b_n, rcond=None)
    c3_resid = float(np.linalg.norm(b_n - A_n @ coef) / np.linalg.norm(b_n))
    # Also test specifically with ONLY 1-parameter logarithmic kernel x ln(x) vs M2^2:
    # Even with ALL 12 free basis functions on 25 targets, what is the relative residual?
    # Note: because A_dF has smooth Gaussians, test on exact quadrature grid with 25 targets vs 6, 8, 12 nodes!
    c3_grid_resids = {}
    for n_nodes in [4, 6, 8, 12]:
        eg = np.geomspace(0.2, 5.0, n_nodes)
        xg = eg ** 2
        Ag = np.zeros((len(targets_params) + 1, n_nodes))
        for it, (a1, a2, w1, w2) in enumerate(targets_params):
            ais, wis = [a1, a2], [w1, w2]
            dF_x = np.zeros_like(xg)
            for i in range(2):
                for j in range(2):
                    ai, aj = ais[i], ais[j]
                    Aij = ai + aj
                    t1 = -2.0 * np.pi * ((xg / (4 * ai)) * np.exp(-xg / (4 * ai)) + (xg / (4 * aj)) * np.exp(-xg / (4 * aj)))
                    t2 = (4.0 * np.pi / Aij ** 2) * (2 * ai * aj + 0.5 * (ai - aj) ** 2 * (xg / (4 * Aij))) * np.exp(-xg / (4 * Aij))
                    dF_x += wis[i] * wis[j] * (t1 + t2)
            Ag[it] = dF_x / b_M22[it]
        Ag[-1] = (2.0 * np.pi * (special.exp1(xg / 3.0) - special.exp1(xg)) - 4.0 * np.pi * xg * np.exp(-xg))
        cg, *_ = np.linalg.lstsq(Ag, b_n, rcond=None)
        c3_grid_resids[str(n_nodes)] = float(np.linalg.norm(b_n - Ag @ cg) / np.linalg.norm(b_n))

    # 3E) Exact large-Nc (S2 = S*S) nonlinear (linear + quadratic) reconstruction purely from F2(q) = q^2 S(q)
    # Demonstrates that in the Phi channel at large Nc, the entire remainder (C_DL, C_SL, C_fin) is fixed
    # nonlinearly by the single dipole S and hence by F_qg^(2) alone (even when S(q) has a delta(q) atom c0 != 0).
    rng_nl = np.random.default_rng(777)
    qs_d = rng_nl.normal(size=(6, 2))
    ws_d = np.array([0.12, 0.15, 0.08, 0.19, 0.07, 0.11])
    c0_d = float(1.0 - np.sum(ws_d))
    K_d = np.array([1.3, -0.7])
    K2_d = float(np.dot(K_d, K_d))
    qs_all_d = np.vstack([np.zeros((1, 2)), qs_d])
    ws_all_d = np.concatenate([[c0_d], ws_d])
    F2_d = np.sum(qs_d ** 2, axis=1) * ws_d

    def _V0_d(q):
        k = q - K_d
        return -np.outer(k, K_d) / float(np.dot(k, k))

    def _T_d(q):
        k = q - K_d
        return 0.5 * np.eye(2) - np.outer(k, k) / float(np.dot(k, k))

    def _Iab_d(a, b):
        if abs(a - b) > 1e-12 * (a + b):
            return np.log(K2_d) - (a * np.log(a) - b * np.log(b)) / (a - b)
        return np.log(K2_d / a) - 1.0

    # Real discrete non-isotropic test (c0 = 0.28 != 0)
    s_sl_d, s_fin_d = 0.0, 0.0
    for i in range(len(ws_all_d)):
        k = qs_all_d[i] - K_d; k2 = float(np.dot(k, k)); lnk = np.log(K2_d / k2)
        s_sl_d += ws_all_d[i] * (float(np.dot(k, K_d)) / k2 + 0.5)
        s_fin_d += ws_all_d[i] * ((float(np.dot(k, K_d)) / k2) * lnk + 0.5 * (lnk - 1.0))
        v0_i, t_i = _V0_d(qs_all_d[i]), _T_d(qs_all_d[i])
        for j in range(len(ws_all_d)):
            k2j = float(np.dot(qs_all_d[j] - K_d, qs_all_d[j] - K_d)); lnkj = np.log(K2_d / k2j)
            v0_j, t_j = _V0_d(qs_all_d[j]), _T_d(qs_all_d[j])
            s_sl_d -= ws_all_d[i] * ws_all_d[j] * (np.sum(v0_i * t_j) + np.sum(t_i * v0_j) + np.sum(t_i * t_j))
            s_fin_d -= ws_all_d[i] * ws_all_d[j] * (
                np.sum(v0_i * t_j) * lnkj + np.sum(t_i * v0_j) * lnk + np.sum(t_i * t_j) * _Iab_d(k2, k2j)
            )
    sV0_d = sum((_V0_d(qs_d[i]) - _V0_d(np.zeros(2))) * (F2_d[i] / float(np.dot(qs_d[i], qs_d[i]))) for i in range(len(ws_d)))
    sVinf_d = sum((_V0_d(qs_d[i]) + _T_d(qs_d[i]) - _V0_d(np.zeros(2)) - _T_d(np.zeros(2))) * (F2_d[i] / float(np.dot(qs_d[i], qs_d[i]))) for i in range(len(ws_d)))
    f_sl_d = float(np.sum(sV0_d ** 2) - np.sum(sVinf_d ** 2))
    B0_d = _T_d(np.zeros(2))
    f_fin_d = 0.0
    for i in range(len(ws_d)):
        q1 = qs_d[i]; q1sq = float(np.dot(q1, q1)); k1sq = float(np.dot(q1 - K_d, q1 - K_d)); lnk1 = np.log(K2_d / k1sq)
        Kdil = (-k1sq + (K2_d * k1sq + k1sq ** 2 - (K2_d + 3.0 * k1sq) * q1sq + q1sq ** 2) / (2.0 * (K2_d - k1sq)) * lnk1) / (k1sq * q1sq)
        f_fin_d += Kdil * F2_d[i]
        A1, B1 = _V0_d(q1) - _V0_d(np.zeros(2)), _T_d(q1)
        for j in range(len(ws_d)):
            q2 = qs_d[j]; q2sq = float(np.dot(q2, q2)); k2sq = float(np.dot(q2 - K_d, q2 - K_d)); lnk2 = np.log(K2_d / k2sq)
            A2, B2 = _V0_d(q2) - _V0_d(np.zeros(2)), _T_d(q2)
            val = (
                np.sum(A1 * B2) * lnk2 + np.sum(B1 * A2) * lnk1
                + np.sum(B1 * B2) * _Iab_d(k1sq, k2sq)
                - np.sum(B1 * B0_d) * _Iab_d(k1sq, K2_d)
                - np.sum(B0_d * B2) * _Iab_d(K2_d, k2sq)
                + np.sum(B0_d * B0_d) * (-1.0)
            )
            f_fin_d -= (F2_d[i] / q1sq) * (F2_d[j] / q2sq) * val

    # Virtual discrete non-isotropic test (putting K at qs_d[0] so S(K) != 0)
    Kv_d = qs_d[0]; Kv2_d = float(np.dot(Kv_d, Kv_d)); Sv_K = ws_d[0]; F2v_K = Kv2_d * Sv_K
    c_dl_vS = sum(ws_all_d[i] * float(np.dot(Kv_d, qs_all_d[i] - Kv_d)) / (8.0 * np.pi) for i in range(len(ws_all_d))) * Sv_K
    c_sl_vS = sum(
        ws_all_d[i] * float(np.dot(Kv_d, qs_all_d[i] - Kv_d)) / (4.0 * np.pi) * np.log(Kv2_d / float(np.dot(qs_all_d[i] - Kv_d, qs_all_d[i] - Kv_d)))
        for i in range(len(ws_all_d)) if float(np.dot(qs_all_d[i] - Kv_d, qs_all_d[i] - Kv_d)) > 1e-12
    ) * Sv_K
    c_fin_vS = sum(
        ws_all_d[i] * float(np.dot(Kv_d, qs_all_d[i] - Kv_d)) / (8.0 * np.pi) * (np.log(Kv2_d / float(np.dot(qs_all_d[i] - Kv_d, qs_all_d[i] - Kv_d))) ** 2 - np.pi ** 2 / 6.0)
        for i in range(len(ws_all_d)) if float(np.dot(qs_all_d[i] - Kv_d, qs_all_d[i] - Kv_d)) > 1e-12
    ) * Sv_K
    c_dl_vF2 = -F2v_K / (8.0 * np.pi) + (F2v_K / Kv2_d) * sum((float(np.dot(Kv_d, qs_d[i])) / (8.0 * np.pi)) * (F2_d[i] / float(np.dot(qs_d[i], qs_d[i]))) for i in range(len(ws_d)))
    c_sl_vF2 = (F2v_K / Kv2_d) * sum(
        (float(np.dot(Kv_d, qs_d[i] - Kv_d)) / (4.0 * np.pi)) * np.log(Kv2_d / float(np.dot(qs_d[i] - Kv_d, qs_d[i] - Kv_d))) * (F2_d[i] / float(np.dot(qs_d[i], qs_d[i])))
        for i in range(len(ws_d)) if float(np.dot(qs_d[i] - Kv_d, qs_d[i] - Kv_d)) > 1e-12
    )
    c_fin_vF2 = (np.pi / 48.0) * F2v_K + (F2v_K / Kv2_d) * sum(
        (((float(np.dot(Kv_d, qs_d[i] - Kv_d)) / (8.0 * np.pi)) * (np.log(Kv2_d / float(np.dot(qs_d[i] - Kv_d, qs_d[i] - Kv_d))) ** 2 - np.pi ** 2 / 6.0)
          if float(np.dot(qs_d[i] - Kv_d, qs_d[i] - Kv_d)) > 1e-12 else 0.0) - np.pi * Kv2_d / 48.0) * (F2_d[i] / float(np.dot(qs_d[i], qs_d[i])))
        for i in range(len(ws_d))
    )

    # Continuum check (Real + Virtual): GBW (c0 = 0) and partial-scattering Gaussian MV (lam = 1.2, c0 = exp(-1.2))
    def check_cont_F2(weights_an, c0_val, K_list):
        max_dl = max_sl = max_fin = 0.0
        amax = max(a for _, a in weights_an)
        for Kv in K_list:
            K2v = Kv * Kv
            def mu_r(n, k):
                sign = -1.0 if (n % 2 == 1) else 1.0
                return sum(w * (2.0 * k / a) * np.exp(-((Kv - k) ** 2) / a) * sign * special.ive(n, 2.0 * Kv * k / a) for w, a in weights_an)
            kmax = Kv + 10.0 * np.sqrt(amax)
            Ai = lambda n, fn: integrate.quad(lambda k: mu_r(n, k) * fn(k), 0.0, kmax, points=[Kv], epsabs=1e-12, epsrel=1e-11, limit=250)[0]
            S_Kv = sum(w * (4.0 * np.pi / a) * np.exp(-K2v / a) for w, a in weights_an)
            F2_Kv = K2v * S_Kv
            A0_1r = Ai(0, lambda k: 1.0)
            A1_invkr = Ai(1, lambda k: 1.0 / k)
            A2_1r = Ai(2, lambda k: 1.0)
            A2_lnk = Ai(2, lambda k: np.log(K2v / k ** 2))
            A1_klnk = Ai(1, lambda k: k * np.log(K2v / k ** 2))
            A1_kln2 = Ai(1, lambda k: k * (np.log(K2v / k ** 2) ** 2 - np.pi ** 2 / 6.0))
            A1_invk = -c0_val / Kv + A1_invkr
            A2_1 = c0_val + A2_1r
            k_lo, k_hi = max(1e-12, Kv - 8.5 * np.sqrt(amax)), Kv + 8.5 * np.sqrt(amax)
            xg, wg = np.polynomial.legendre.leggauss(96)
            ks = 0.5 * (k_hi - k_lo) * xg + 0.5 * (k_hi + k_lo)
            ws_q = 0.5 * (k_hi - k_lo) * wg
            m2 = mu_r(2, ks) * ws_q
            k1s, k2s = np.broadcast_to(ks[:, None] ** 2, (96, 96)), np.broadcast_to(ks[None, :] ** 2, (96, 96))
            dsq = k1s - k2s
            with np.errstate(divide='ignore', invalid='ignore'):
                kTT = np.where(np.abs(dsq) > 1e-10 * (k1s + k2s), np.log(K2v) - (k1s * np.log(k1s) - k2s * np.log(k2s)) / dsq, np.log(K2v / k1s) - 1.0)
                IkK = np.where(np.abs(ks ** 2 - K2v) > 1e-10 * (ks ** 2 + K2v), -(ks ** 2) * np.log((ks ** 2) / K2v) / (ks ** 2 - K2v), -1.0)
            m2_IkK, m2_TT = float(m2 @ IkK), float(m2 @ kTT @ m2)
            # From full S (including c0)
            c_dl_S = -K2v * S_Kv / (8.0 * np.pi)
            c_sl_S = (Kv * A1_invk + 0.5) - (Kv * A1_invk * A2_1 + 0.5 * A2_1 ** 2) + S_Kv * (Kv / (4.0 * np.pi)) * A1_klnk
            c_fin_S = (
                Kv * Ai(1, lambda k: np.log(K2v / k ** 2) / k) + 0.5 * (Ai(0, lambda k: np.log(K2v / k ** 2)) - 1.0)
                - Kv * A1_invk * A2_lnk - 0.5 * (-(c0_val ** 2) + 2.0 * c0_val * m2_IkK + m2_TT)
                + S_Kv * (c0_val * (np.pi * K2v / 48.0) + (Kv / (8.0 * np.pi)) * A1_kln2)
            )
            # Purely from F2(q) = q^2 S_reg(q) (no c0)
            c_dl_F = -F2_Kv / (8.0 * np.pi)
            v0_00 = -Kv * A1_invkr - A0_1r
            vi_00 = -Kv * A1_invkr - 0.5 * (A0_1r + A2_1r)
            vi_11 = -0.5 * (A0_1r - A2_1r)
            c_sl_F = (v0_00 ** 2 - (vi_00 ** 2 + vi_11 ** 2)) + (F2_Kv / K2v) * (Kv / (4.0 * np.pi)) * A1_klnk
            c_fin_F = (
                Kv * Ai(1, lambda k: np.log(K2v / k ** 2) / k) + 0.5 * Ai(0, lambda k: np.log(K2v / k ** 2))
                - A0_1r + A2_lnk - m2_IkK + (np.pi / 48.0) * F2_Kv
                - (Kv * A1_invkr + A0_1r) * A2_lnk + 0.5 * A0_1r ** 2 + A0_1r * m2_IkK - 0.5 * m2_TT
                + (F2_Kv / K2v) * ((Kv / (8.0 * np.pi)) * A1_kln2 - (np.pi * K2v / 48.0) * A0_1r)
            )
            max_dl = max(max_dl, abs(c_dl_S - c_dl_F))
            max_sl = max(max_sl, abs(c_sl_S - c_sl_F))
            max_fin = max(max_fin, abs(c_fin_S - c_fin_F))
        return {'c0': float(c0_val), 'max_err_C_DL': float(max_dl), 'max_err_C_SL': float(max_sl), 'max_err_C_fin': float(max_fin)}

    lam_ps = 1.2
    w_ps = [(float(np.exp(-lam_ps) * (lam_ps ** n) / special.factorial(n)), float(n)) for n in range(1, 25)]
    large_nc_F2_recon = {
        'discrete_nonisotropic_c0_0p28': {
            'real_C_SL_err': float(abs(s_sl_d - f_sl_d)),
            'real_C_fin_err': float(abs(s_fin_d - f_fin_d)),
            'virt_C_DL_err': float(abs(c_dl_vS - c_dl_vF2)),
            'virt_C_SL_err': float(abs(c_sl_vS - c_sl_vF2)),
            'virt_C_fin_err': float(abs(c_fin_vS - c_fin_vF2)),
        },
        'continuum_GBW_c0_0': check_cont_F2([(1.0, 1.0)], 0.0, [0.3, 1.0, 2.0, 5.0]),
        'continuum_partial_MV_lam1p2': check_cont_F2(w_ps, float(np.exp(-lam_ps)), [0.5, 1.0, 2.0, 5.0]),
    }

    # 3F) Exact finite-Nc nonlinear non-determination by {S, F1, F2} (every finite Nc >= 2):
    #     Explicit pairs of genuine positive-probability SU(Nc) ensembles (W_A, W_B) with IDENTICAL
    #     S(q), F1(q), F2(q) everywhere (including q=0) yet strictly different C_SL and C_fin!
    # (i) All even Nc >= 2 (incl. Nc = 2): Gaussian Abelian W_A vs Cartan plane-wave W_B
    x1s, y1s, x2s, y2s, a2s, a4s = sp.symbols('x1 y1 x2 y2 a2 a4', real=True)
    fs_g = lambda rsq: a2s / 4 * rsq - a4s / 64 * rsq ** 2
    rp2s, rm2s = (x1s + x2s) ** 2 + (y1s + y2s) ** 2, (x1s - x2s) ** 2 + (y1s - y2s) ** 2
    S2_Bs = sp.Rational(1, 2) * (sp.exp(-fs_g(rp2s)) + sp.exp(-fs_g(rm2s)))
    S2_As = sp.Rational(1, 2) * sp.exp(-fs_g(rp2s)) + sp.Rational(1, 2) * sp.exp(-(2 * fs_g(x1s ** 2 + y1s ** 2) + 2 * fs_g(x2s ** 2 + y2s ** 2) - fs_g(rp2s)))
    op_lap2 = lambda e: sp.diff(e, x1s, 2, x2s, 2) + sp.diff(e, x1s, 2, y2s, 2) + sp.diff(e, y1s, 2, x2s, 2) + sp.diff(e, y1s, 2, y2s, 2)
    op_dot2 = lambda e: sp.diff(e, x1s, 2, x2s, 2) + 2 * sp.diff(e, x1s, 1, y1s, 1, x2s, 1, y2s, 1) + sp.diff(e, y1s, 2, y2s, 2)
    s0s = {x1s: 0, y1s: 0, x2s: 0, y2s: 0}
    m22_gA, m22_gB = sp.simplify(op_lap2(S2_As).subs(s0s)), sp.simplify(op_lap2(S2_Bs).subs(s0s))
    m22c2_gA = sp.simplify(2 * op_dot2(S2_As).subs(s0s) - m22_gA)
    m22c2_gB = sp.simplify(2 * op_dot2(S2_Bs).subs(s0s) - m22_gB)
    assert sp.simplify(m22_gB - m22_gA - a4s) == 0 and sp.simplify(m22c2_gA - m22_gA) == 0 and sp.simplify(m22c2_gB - m22_gB) == 0

    # SU(2) G=16 torus verification of Gaussian Abelian W_A vs Cartan plane-wave W_B
    G2n = 16; M2n = G2n * G2n
    q1d2 = 2.0 * np.pi * np.fft.fftfreq(G2n); Qx2, Qy2 = np.meshgrid(q1d2, q1d2, indexing='ij')
    Q2_2 = Qx2 ** 2 + Qy2 ** 2
    nyq2 = (np.abs(Qx2) < np.pi - 1e-9) & (np.abs(Qy2) < np.pi - 1e-9)
    C_hat2 = np.where(nyq2, 0.5 * (2.0 * np.pi * 4.0) * np.exp(-2.0 * Q2_2), 0.0)
    C_hat2 *= 0.5 / (np.sum(C_hat2) / M2n)
    C_r2 = np.fft.ifft2(C_hat2).real; C0_2 = C_r2[0, 0]
    S_r2 = np.exp(-(C0_2 - C_r2))
    S_q2 = (np.fft.fft2(S_r2).real / M2n).ravel()
    assert float(np.min(S_q2)) >= -1e-15
    ix2 = np.arange(G2n)
    r1x2, r1y2, r2x2, r2y2 = np.meshgrid(ix2, ix2, ix2, ix2, indexing='ij')
    Cr1, Cr2 = C_r2[r1x2, r1y2], C_r2[r2x2, r2y2]
    Crp, Crm = C_r2[(r1x2 + r2x2) % G2n, (r1y2 + r2y2) % G2n], C_r2[(r1x2 - r2x2) % G2n, (r1y2 - r2y2) % G2n]
    S2_q2A = (np.fft.fftn(0.5 * np.exp(-(C0_2 - Crp)) + 0.5 * np.exp(-(3.0 * C0_2 - 2.0 * Cr1 - 2.0 * Cr2 + Crp))).real / (M2n * M2n)).reshape(M2n, M2n)
    S2_q2B = (np.fft.fftn(0.5 * np.exp(-(C0_2 - Crp)) + 0.5 * np.exp(-(C0_2 - Crm))).real / (M2n * M2n)).reshape(M2n, M2n)

    def _eval_torus_csl_cfin(G_t, S_t, S2_t, pref_t, ks_list):
        M_t = G_t * G_t; q1t = 2.0 * np.pi * np.fft.fftfreq(G_t)
        Qxt, Qyt = np.meshgrid(q1t, q1t, indexing='ij')
        qft = np.stack([Qxt.ravel(), Qyt.ravel()], axis=1)
        qxi, qyi = np.arange(M_t) // G_t, np.arange(M_t) % G_t
        rows_t = {}
        for (kx_i, ky_i) in ks_list:
            idxK = kx_i * G_t + ky_i; Kv_t = qft[idxK]; K2_t = float(np.dot(Kv_t, Kv_t))
            kv_t = np.stack([q1t[(qxi - kx_i) % G_t], q1t[(qyi - ky_i) % G_t]], axis=1)
            k2_t = np.sum(kv_t ** 2, axis=1); nz_t = k2_t > 1e-12; kdK = kv_t @ Kv_t
            lnk_t = np.zeros(M_t); lnk_t[nz_t] = np.log(K2_t / k2_t[nz_t])
            wRSL = np.zeros(M_t); wRSL[nz_t] = kdK[nz_t] / k2_t[nz_t] + 0.5
            wRFn = np.zeros(M_t); wRFn[nz_t] = (kdK[nz_t] / k2_t[nz_t]) * lnk_t[nz_t] + 0.5 * (lnk_t[nz_t] - 1.0)
            V0t, Tt = np.zeros((M_t, 2, 2)), np.zeros((M_t, 2, 2))
            for m in range(2):
                for p in range(2):
                    V0t[nz_t, m, p] = -kv_t[nz_t, m] * Kv_t[p] / k2_t[nz_t]
                    Tt[nz_t, m, p] = (0.5 if m == p else 0.0) - kv_t[nz_t, m] * kv_t[nz_t, p] / k2_t[nz_t]
            V0Tt = np.einsum('imp,jmp->ij', V0t, Tt); TTt = np.einsum('imp,jmp->ij', Tt, Tt)
            W2SL = -(V0Tt + V0Tt.T + TTt)
            k1st, k2st = np.broadcast_to(k2_t[:, None], (M_t, M_t)), np.broadcast_to(k2_t[None, :], (M_t, M_t))
            dst = k1st - k2st; bnz = nz_t[:, None] & nz_t[None, :]; lTTt = np.zeros((M_t, M_t))
            with np.errstate(divide='ignore', invalid='ignore'):
                smt = bnz & (np.abs(dst) <= 1e-10 * (k1st + k2st)); dmt = bnz & (~smt)
                lTTt[dmt] = np.log(K2_t) - (k1st[dmt] * np.log(k1st[dmt]) - k2st[dmt] * np.log(k2st[dmt])) / dst[dmt]
                lTTt[smt] = np.log(K2_t / k1st[smt]) - 1.0
            W2Fn = -(V0Tt * lnk_t[None, :] + V0Tt.T * lnk_t[:, None] + TTt * lTTt)
            wVSL = np.zeros(M_t); wVSL[nz_t] = (kdK[nz_t] / (4.0 * np.pi)) * lnk_t[nz_t]
            wVFn = np.zeros(M_t); wVFn[nz_t] = (kdK[nz_t] / (8.0 * np.pi)) * (lnk_t[nz_t] ** 2 - np.pi ** 2 / 6.0)
            rows_t[f'({kx_i},{ky_i})'] = {
                'C_SL': float(pref_t * (wRSL @ S_t + np.sum(W2SL * S2_t) + M_t * (wVSL @ S2_t[:, idxK]))),
                'C_fin': float(pref_t * (wRFn @ S_t + np.sum(W2Fn * S2_t) + M_t * (wVFn @ S2_t[:, idxK]))),
            }
        return rows_t

    su2_A_res = _eval_torus_csl_cfin(G2n, S_q2, S2_q2A, 8.0 / 3.0, [(1, 0), (2, 0), (3, 0)])
    su2_B_res = _eval_torus_csl_cfin(G2n, S_q2, S2_q2B, 8.0 / 3.0, [(1, 0), (2, 0), (3, 0)])

    # (ii) All finite Nc >= 3 (incl. physical QCD Nc = 3): exact Nc-independent 5-vs-4 Cartan mixture (Z = 82)
    Nsym = sp.Symbol('N', positive=True)
    sc4 = [sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4), sp.Integer(1)]
    WA_sym = [([], 15), ([sp.Rational(3, 4), -sp.Rational(3, 4)], 12), ([1, -1], 1),
              ([sp.Rational(1, 4), sp.Rational(1, 4), -sp.Rational(1, 2)], 48), ([sp.Rational(1, 2), sp.Rational(1, 2), -1], 6)]
    WB_sym = [([sp.Rational(1, 4), -sp.Rational(1, 4)], 36), ([sp.Rational(1, 2), -sp.Rational(1, 2)], 22),
              ([sp.Rational(1, 4), sp.Rational(1, 2), -sp.Rational(3, 4)], 16), ([sp.Rational(1, 4), sp.Rational(3, 4), -1], 8)]
    assert sum(w for _, w in WA_sym) == sum(w for _, w in WB_sym) == 82
    csl_sym_diff = {}
    for s in sc4:
        dS = sp.simplify(sum(sp.Rational(w, 82) * sum(1 / (Nsym * la ** 2) for la in nz if abs(la) == s) for nz, w in WA_sym)
                         - sum(sp.Rational(w, 82) * sum(1 / (Nsym * la ** 2) for la in nz if abs(la) == s) for nz, w in WB_sym))
        dF1 = sp.simplify(sum(sp.Rational(w, 82) * sum(lb ** 2 for lb in nz) * sum(1 / (Nsym * la ** 4) for la in nz if abs(la) == s) for nz, w in WA_sym)
                          - sum(sp.Rational(w, 82) * sum(lb ** 2 for lb in nz) * sum(1 / (Nsym * la ** 4) for la in nz if abs(la) == s) for nz, w in WB_sym))
        assert dS == 0 and dF1 == 0
        dcsl = sp.Integer(0)
        for sgn, Wlst in ((1, WA_sym), (-1, WB_sym)):
            for nz, w in Wlst:
                for j, lb in enumerate(nz):
                    if abs(lb) != s:
                        continue
                    for k, la in enumerate(nz):
                        if k != j and la != lb:
                            x = 1 - la / lb
                            dcsl += sgn * sp.Rational(w, 82) * (1 / lb ** 2) * x * sp.log(x ** 2)
        csl_sym_diff[str(s)] = float(dcsl.evalf())
    dS0 = sp.simplify(sum(sp.Rational(w, 82) * (Nsym - len(nz)) / Nsym for nz, w in WA_sym)
                      - sum(sp.Rational(w, 82) * (Nsym - len(nz)) / Nsym for nz, w in WB_sym))
    dF10 = sp.simplify(sum(sp.Rational(w, 82) * sum(lb ** 2 for lb in nz) * (Nsym - len(nz)) / Nsym for nz, w in WA_sym)
                       - sum(sp.Rational(w, 82) * sum(lb ** 2 for lb in nz) * (Nsym - len(nz)) / Nsym for nz, w in WB_sym))
    assert dS0 == 0 and dF10 == 0

    # Direct G=24 SU(Nc) Wilson-line matrix verification for Nc = 3, 4, 5
    G3n = 24; M3n = G3n * G3n
    q1d3 = 2.0 * np.pi * np.fft.fftfreq(G3n); Qx3, Qy3 = np.meshgrid(q1d3, q1d3, indexing='ij')
    qf3 = np.stack([Qx3.ravel(), Qy3.ravel()], axis=1)
    xs3 = np.arange(G3n); X3, Y3 = np.meshgrid(xs3, xs3, indexing='ij')
    xf3 = np.stack([X3.ravel(), Y3.ravel()], axis=1)
    ph_qz3 = np.exp(1j * (qf3 @ xf3.T))
    p_vecs3 = [(4, 0), (-4, 0), (0, 4), (0, -4)]
    WA_int = [([], 15), ([3, -3], 12), ([4, -4], 1), ([1, 1, -2], 48), ([2, 2, -4], 6)]
    WB_int = [([1, -1], 36), ([2, -2], 22), ([1, 2, -3], 16), ([1, 3, -4], 8)]
    nc345_check = {}
    for Nc_v in [3, 4, 5]:
        na_v = Nc_v * Nc_v - 1
        def _build_cartan_mix(W_int):
            St, F1t, F2t, S2t = np.zeros(M3n), np.zeros(M3n), np.zeros(M3n), np.zeros((M3n, M3n))
            for nz_i, w_i in W_int:
                eigs = np.array(nz_i + [0] * (Nc_v - len(nz_i)), dtype=np.float64) / 4.0
                s2e = float(np.sum(eigs ** 2))
                for (pmx, pmy) in p_vecs3:
                    px, py = 2.0 * np.pi * pmx / G3n, 2.0 * np.pi * pmy / G3n; p2 = px * px + py * py
                    Vd = np.exp(1j * eigs[:, None] * (px * xf3[:, 0][None, :] + py * xf3[:, 1][None, :]))
                    Vhd = np.fft.fft2(Vd.reshape(Nc_v, G3n, G3n), axes=(1, 2)).reshape(Nc_v, M3n) / M3n
                    wt = (w_i / 82.0) / len(p_vecs3)
                    St += wt * (np.sum(np.abs(Vhd) ** 2, axis=0) / Nc_v)
                    F2t += wt * ((Nc_v / na_v) * p2 * np.sum((eigs[:, None] ** 2) * (np.abs(Vhd) ** 2), axis=0) * M3n)
                    F1t += wt * ((1.0 / na_v) * p2 * s2e * np.sum(np.abs(Vhd) ** 2, axis=0) * M3n)
                    Eqz = ph_qz3 * ((Vhd.T @ Vd.conj()) / Nc_v)
                    S2t += wt * ((Eqz @ Eqz.conj().T) / M3n).real
            return St, F1t, F2t, S2t
        SA_v, F1A_v, F2A_v, S2A_v = _build_cartan_mix(WA_int)
        SB_v, F1B_v, F2B_v, S2B_v = _build_cartan_mix(WB_int)
        rA_v = _eval_torus_csl_cfin(G3n, SA_v, S2A_v, Nc_v ** 3 / na_v, [(1, 0), (2, 0), (6, 0)])
        rB_v = _eval_torus_csl_cfin(G3n, SB_v, S2B_v, Nc_v ** 3 / na_v, [(1, 0), (2, 0), (6, 0)])
        nc345_check[str(Nc_v)] = {
            'max_diff_S': float(np.max(np.abs(SA_v - SB_v))),
            'max_diff_F1': float(np.max(np.abs(F1A_v - F1B_v))),
            'max_diff_F2': float(np.max(np.abs(F2A_v - F2B_v))),
            'K_1_0': {'C_SL_A': rA_v['(1,0)']['C_SL'], 'C_SL_B': rB_v['(1,0)']['C_SL'], 'C_fin_A': rA_v['(1,0)']['C_fin'], 'C_fin_B': rB_v['(1,0)']['C_fin']},
            'K_2_0': {'C_SL_A': rA_v['(2,0)']['C_SL'], 'C_SL_B': rB_v['(2,0)']['C_SL'], 'C_fin_A': rA_v['(2,0)']['C_fin'], 'C_fin_B': rB_v['(2,0)']['C_fin']},
            'K_6_0': {'C_fin_diff': float(rA_v['(6,0)']['C_fin'] - rB_v['(6,0)']['C_fin'])},
        }

    finite_nc_nonlin_indep = {
        'even_Nc_Gaussian_vs_PlaneWave': {
            'symbolic_M22_diff': str(sp.simplify(m22_gB - m22_gA)),
            'symbolic_twist4_Cfin_diff_coeff': '43*a4/30',
            'SU2_G16_marginal_err': float(max(np.max(np.abs(np.sum(S2_q2A, axis=1) - S_q2)), np.max(np.abs(np.sum(S2_q2B, axis=1) - S_q2)))),
            'SU2_G16_W_A': su2_A_res, 'SU2_G16_W_B': su2_B_res,
        },
        'all_Nc_ge_3_Cartan_5vs4_Z82': {
            'exact_symbolic_Delta_S_F1_F2_zero_all_Nc': True,
            'Delta_C_SL_coeff_by_scale': csl_sym_diff,
            'torus_G24_SU_Nc': nc345_check,
        },
    }

    return {
        'gbw_K_scan': gbw_rows,
        'mellin_theorem': mellin_theorem,
        'cartan_zero_assumption_proof': cartan_proof,
        'multitarget_25_gaussian_c3_resids': c3_grid_resids,
        'large_Nc_nonlinear_F2_reconstruction': large_nc_F2_recon,
        'finite_Nc_nonlinear_independence': finite_nc_nonlin_indep,
    }


def part4_lattice_mv_high_snr():
    """
    High-SNR 2D-lattice SU(Nc) MV-model verification (Nc = 2, 3, 4, 5) of the EXACT
    finite-Nc K-dependent Real + V1 + V2 sum (C_SL, C_fin, C_fin - C_dil) + 6-target SU(3) Closure 2 test!
    """
    G, Nrap = 16, 12
    q1d = 2.0 * np.pi * np.fft.fftfreq(G)
    Qx, Qy = np.meshgrid(q1d, q1d, indexing='ij')
    Q2 = Qx ** 2 + Qy ** 2
    M = G * G
    xs = np.arange(G)
    X, Y = np.meshgrid(xs, xs, indexing='ij')
    qf = np.stack([Qx.ravel(), Qy.ravel()], axis=1)
    xf = np.stack([X.ravel(), Y.ravel()], axis=1)
    phase_qz = np.exp(1j * (qf @ xf.T))

    # 12 radial shells spanning |K| in [0.39, 2.36] (cleanly covering K < Qs through K >> Qs!)
    rep_ks = [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (3, 1), (3, 2), (4, 0), (4, 2), (5, 0), (6, 0)]
    d4_perms = []
    for fx in (False, True):
        for fy in (False, True):
            for sw in (False, True):
                p = np.zeros(M, dtype=np.int64)
                for ix in range(G):
                    for iy in range(G):
                        jx, jy = ((-ix) % G if fx else ix), ((-iy) % G if fy else iy)
                        if sw:
                            jx, jy = jy, jx
                        p[ix * G + iy] = jx * G + jy
                d4_perms.append(p)

    # Precompute exact momentum-space kernels on the 16x16 torus
    kernels = []
    qx_i, qy_i, q2 = np.arange(M) // G, np.arange(M) % G, Q2.ravel()
    for (kx_i, ky_i) in rep_ks:
        idx_K = kx_i * G + ky_i
        K_vec = qf[idx_K]
        K2 = float(np.dot(K_vec, K_vec))
        k_vec = np.stack([q1d[(qx_i - kx_i) % G], q1d[(qy_i - ky_i) % G]], axis=1)
        k2 = np.sum(k_vec ** 2, axis=1)
        nz = k2 > 1e-12
        kdotK = k_vec @ K_vec
        lnk = np.zeros(M)
        lnk[nz] = np.log(K2 / k2[nz])
        w_RS_SL = np.zeros(M); w_RS_SL[nz] = kdotK[nz] / k2[nz] + 0.5
        w_RS_fin = np.zeros(M); w_RS_fin[nz] = (kdotK[nz] / k2[nz]) * lnk[nz] + 0.5 * (lnk[nz] - 1.0)
        V0 = np.zeros((M, 2, 2)); Tmat = np.zeros((M, 2, 2))
        for m in range(2):
            for p in range(2):
                V0[nz, m, p] = -k_vec[nz, m] * K_vec[p] / k2[nz]
                Tmat[nz, m, p] = (0.5 if m == p else 0.0) - k_vec[nz, m] * k_vec[nz, p] / k2[nz]
        V0T = np.einsum('imp,jmp->ij', V0, Tmat)
        TT = np.einsum('imp,jmp->ij', Tmat, Tmat)
        W_S2_SL = -(V0T + V0T.T + TT)
        k1sq, k2sq = np.broadcast_to(k2[:, None], (M, M)), np.broadcast_to(k2[None, :], (M, M))
        diff_sq = k1sq - k2sq
        log_TT = np.zeros((M, M))
        both_nz = nz[:, None] & nz[None, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            same = both_nz & (np.abs(diff_sq) <= 1e-10 * (k1sq + k2sq))
            diff_m = both_nz & (~same)
            log_TT[diff_m] = np.log(K2) - (k1sq[diff_m] * np.log(k1sq[diff_m]) - k2sq[diff_m] * np.log(k2sq[diff_m])) / diff_sq[diff_m]
            log_TT[same] = np.log(K2 / k1sq[same]) - 1.0
        W_S2_fin = -(V0T * lnk[None, :] + V0T.T * lnk[:, None] + TT * log_TT)
        w_V_SL = np.zeros(M); w_V_SL[nz] = (kdotK[nz] / (4.0 * np.pi)) * lnk[nz]
        w_V_fin = np.zeros(M); w_V_fin[nz] = (kdotK[nz] / (8.0 * np.pi)) * (lnk[nz] ** 2 - np.pi ** 2 / 6.0)
        # Exact torus dilute kernel (equals continuum K_dil_fin(K,q)*q^2 to 3.55e-15 inside BZ, and makes C_fin - C_dil == 0 identically at O(eps) on the discrete torus)
        w_dil = (w_RS_fin - w_RS_fin[0]) + (W_S2_fin[0, :] + W_S2_fin[:, 0] - 2.0 * W_S2_fin[0, 0])
        w_dil[0] = 0.0
        kernels.append((idx_K, K2, float(np.sqrt(K2)), w_RS_SL, w_RS_fin, W_S2_SL, W_S2_fin, w_V_SL, w_V_fin, w_dil))

    def eval_ensemble(Nc, g2mu, m_ir, Ncfg, seed):
        na = Nc * Nc - 1
        t_gens = su_generators(Nc)
        rng = np.random.default_rng(seed)
        eye = np.eye(Nc, dtype=np.complex128)
        nK = len(rep_ks)
        F1s_c, F2s_c = np.zeros((Ncfg, nK)), np.zeros((Ncfg, nK))
        F1l_c, F2l_c = np.zeros((Ncfg, nK)), np.zeros((Ncfg, nK))
        CSL_c, Cfin_c, Cdil_c = np.zeros((Ncfg, nK)), np.zeros((Ncfg, nK)), np.zeros((Ncfg, nK))
        S_c = np.zeros((Ncfg, M))
        pref = Nc ** 3 / na
        for ic in range(Ncfg):
            V = mv_sample_fields(rng, Nc, G, Nrap, g2mu=g2mu, m_ir=m_ir, t_gens=t_gens)
            Vh_raw = np.fft.fft2(V, axes=(0, 1))
            V_hat = Vh_raw / M
            s_raw = (np.einsum('xyij,xyij->xy', V_hat, V_hat.conj()).real / Nc).ravel()
            # Consistent spectral derivative A_spec = -i (d_spec V) V^dag (projected traceless Hermitian)
            As = np.zeros((2, G, G, Nc, Nc), dtype=np.complex128)
            for ax, Qm in ((0, Qx), (1, Qy)):
                dV = np.fft.ifft2(1j * Qm[:, :, None, None] * Vh_raw, axes=(0, 1))
                raw = -1j * np.einsum('xyij,xykj->xyik', dV, V.conj())
                H = 0.5 * (raw + np.swapaxes(raw.conj(), -1, -2))
                As[ax] = H - (np.einsum('xyii->xy', H) / Nc)[:, :, None, None] * eye
            Al = lattice_A_field(V, Nc)

            def calc_F1F2(Af):
                Av = (2.0 * np.einsum('aij,pxyji->pxya', t_gens, Af)).real
                f1a = np.zeros((G, G), dtype=np.float64)
                f2a = np.zeros((G, G), dtype=np.float64)
                for p in (0, 1):
                    AV = np.einsum('xyij,xyjk->xyik', Af[p], V)
                    f2a += np.sum(np.abs(np.fft.fft2(AV, axes=(0, 1)) / M) ** 2, axis=(-2, -1))
                    for a in range(na):
                        X_hat = np.fft.fft2(Av[p, :, :, a, None, None] * V, axes=(0, 1)) / M
                        f1a += np.sum(np.abs(X_hat) ** 2, axis=(-2, -1))
                return (0.5 / na) * f1a.ravel() * M, (Nc / na) * f2a.ravel() * M

            f1s_raw, f2s_raw = calc_F1F2(As)
            f1l_raw, f2l_raw = calc_F1F2(Al)
            Vf, Vhf = V.reshape(M, Nc * Nc), V_hat.reshape(M, Nc * Nc)
            E_qz = phase_qz * ((Vhf @ Vf.conj().T) / Nc)
            s2_raw = ((E_qz @ E_qz.conj().T) / M).real
            s_sym = np.mean([s_raw[p] for p in d4_perms], axis=0)
            f1s_sym = np.mean([f1s_raw[p] for p in d4_perms], axis=0)
            f2s_sym = np.mean([f2s_raw[p] for p in d4_perms], axis=0)
            f1l_sym = np.mean([f1l_raw[p] for p in d4_perms], axis=0)
            f2l_sym = np.mean([f2l_raw[p] for p in d4_perms], axis=0)
            s2_sym = np.mean([s2_raw[np.ix_(p, p)] for p in d4_perms], axis=0)
            S_c[ic] = s_sym
            for ik, (idx_K, K2, _, w_RS_SL, w_RS_fin, W_S2_SL, W_S2_fin, w_V_SL, w_V_fin, w_dil) in enumerate(kernels):
                F1s_c[ic, ik], F2s_c[ic, ik] = f1s_sym[idx_K], f2s_sym[idx_K]
                F1l_c[ic, ik], F2l_c[ic, ik] = f1l_sym[idx_K], f2l_sym[idx_K]
                CSL_c[ic, ik] = pref * float(w_RS_SL @ s_sym + np.sum(W_S2_SL * s2_sym) + M * (w_V_SL @ s2_sym[:, idx_K]))
                Cfin_c[ic, ik] = pref * float(w_RS_fin @ s_sym + np.sum(W_S2_fin * s2_sym) + M * (w_V_fin @ s2_sym[:, idx_K]))
                Cdil_c[ic, ik] = pref * (float(w_dil @ s_sym) + (np.pi / 48.0) * M * K2 * s_sym[idx_K])
        return F1s_c, F2s_c, F1l_c, F2l_c, CSL_c, Cfin_c, Cdil_c, S_c

    def gram_stats(F1_c, F2_c, Op3_c, seed=123):
        Ncfg = F1_c.shape[0]
        # Also record 2-op {F1, F2} baseline SVD!
        M2_cfg = np.stack([F1_c, F2_c], axis=-1)
        M2m = np.mean(M2_cfg, axis=0)
        s_lo2 = np.linalg.svd(M2m / np.linalg.norm(M2m, axis=0)[None, :], compute_uv=False)
        s_lo2 = (s_lo2 / s_lo2[0]).tolist()

        M_cfg = np.stack([F1_c, F2_c, Op3_c], axis=-1)
        Mm = np.mean(M_cfg, axis=0)
        cn = np.linalg.norm(Mm, axis=0)
        s = np.linalg.svd(Mm / cn[None, :], compute_uv=False)
        sn = s / s[0]
        h = Ncfg // 2
        dM = (np.mean(M_cfg[:h], axis=0) - np.mean(M_cfg[h:2 * h], axis=0)) / (2.0 * cn[None, :])
        noise = float(np.linalg.svd(dM, compute_uv=False)[0])
        def pr(arr):
            m = np.mean(arr, axis=0)
            co, *_ = np.linalg.lstsq(m[:, :2], m[:, 2], rcond=None)
            return float(np.linalg.norm(m[:, 2] - m[:, :2] @ co) / np.linalg.norm(m[:, 2]))
        r0 = pr(M_cfg)
        brng = np.random.default_rng(seed)
        re = float(np.std([pr(M_cfg[brng.integers(0, Ncfg, size=Ncfg)]) for _ in range(100)], ddof=1))
        return {
            'lo2_s_over_s0': s_lo2,
            's_over_s0': sn.tolist(), 'noise': noise,
            's1_over_noise': float(sn[1] / noise), 's2_over_noise': float(sn[2] / noise),
            'resid': r0, 'resid_err': re, 'sigma': float(r0 / re),
        }

    def connected_s2_stats(Nc, S_c, CSL_c, Cfin_c, Cdil_c, nblk=20):
        """Exact unbiased U-statistic for <S><S> with block-jackknife uncertainty on ||C_conn||_2 / ||C_full||_2."""
        Ncfg_l, nK_l = CSL_c.shape
        pref = Nc ** 3 / (Nc * Nc - 1)
        def eval_idx(idx):
            S_sub = S_c[idx]
            n = len(idx)
            s_bar = np.mean(S_sub, axis=0)
            s2_u = (n / (n - 1.0)) * (np.outer(s_bar, s_bar) - (S_sub.T @ S_sub) / (n * n))
            csl_f = np.zeros(nK_l); cfin_f = np.zeros(nK_l)
            for ik, (idx_K, K2, _, w_RS_SL, w_RS_fin, W_S2_SL, W_S2_fin, w_V_SL, w_V_fin, w_dil) in enumerate(kernels):
                csl_f[ik] = pref * float(w_RS_SL @ s_bar + np.sum(W_S2_SL * s2_u) + M * (w_V_SL @ s2_u[:, idx_K]))
                cfin_f[ik] = pref * float(w_RS_fin @ s_bar + np.sum(W_S2_fin * s2_u) + M * (w_V_fin @ s2_u[:, idx_K]))
            csl_m = np.mean(CSL_c[idx], axis=0)
            cfin_m = np.mean(Cfin_c[idx], axis=0)
            cdil_m = np.mean(Cdil_c[idx], axis=0)
            dnl_m = cfin_m - cdil_m
            dnl_f = cfin_f - cdil_m
            return np.array([
                np.linalg.norm(csl_m - csl_f) / np.linalg.norm(csl_m),
                np.linalg.norm(cfin_m - cfin_f) / np.linalg.norm(cfin_m),
                np.linalg.norm(dnl_m - dnl_f) / np.linalg.norm(dnl_m),
            ])
        all_idx = np.arange(Ncfg_l)
        vals = eval_idx(all_idx)
        bsz = Ncfg_l // nblk
        j_vals = np.array([eval_idx(np.concatenate([all_idx[:b * bsz], all_idx[(b + 1) * bsz:]])) for b in range(nblk)])
        errs = np.sqrt((nblk - 1.0) / nblk * np.sum((j_vals - np.mean(j_vals, axis=0)) ** 2, axis=0))
        out_c = {}
        for i, name in enumerate(('C_SL', 'C_fin', 'Dnl')):
            out_c[name] = {
                'rel_conn': float(vals[i]), 'err': float(errs[i]),
                'sigma': float(vals[i] / errs[i]), 'Nc2_times_rel': float(Nc * Nc * vals[i]),
            }
        return out_c

    def factorized_s2_linear_stats(Nc, F1_c, F2_c, S_c, Cdil_c, nblk=20):
        """Linear Closure 1 projection of factorized (large-Nc-form S2_u = <S><S>) C_SL and Dnl onto span{F1, F2}."""
        Ncfg_l, nK_l = F1_c.shape
        pref = Nc ** 3 / (Nc * Nc - 1)
        def eval_idx(idx):
            S_sub = S_c[idx]; n = len(idx); sb = np.mean(S_sub, axis=0)
            s2_u = (n / (n - 1.0)) * (np.outer(sb, sb) - (S_sub.T @ S_sub) / (n * n))
            csl_f = np.zeros(nK_l); cfin_f = np.zeros(nK_l)
            for ik, (idx_K, K2, _, w_RS_SL, w_RS_fin, W_S2_SL, W_S2_fin, w_V_SL, w_V_fin, w_dil) in enumerate(kernels):
                csl_f[ik] = pref * float(w_RS_SL @ sb + np.sum(W_S2_SL * s2_u) + M * (w_V_SL @ s2_u[:, idx_K]))
                cfin_f[ik] = pref * float(w_RS_fin @ sb + np.sum(W_S2_fin * s2_u) + M * (w_V_fin @ s2_u[:, idx_K]))
            dnl_f = cfin_f - np.mean(Cdil_c[idx], axis=0)
            X2 = np.column_stack([np.mean(F1_c[idx], axis=0), np.mean(F2_c[idx], axis=0)])
            def _pr(y):
                co, *_ = np.linalg.lstsq(X2, y, rcond=None)
                return float(np.linalg.norm(y - X2 @ co) / np.linalg.norm(y))
            return np.array([_pr(csl_f), _pr(dnl_f)])
        aidx = np.arange(Ncfg_l)
        vals = eval_idx(aidx)
        bsz = Ncfg_l // nblk
        jv = np.array([eval_idx(np.concatenate([aidx[:b * bsz], aidx[(b + 1) * bsz:]])) for b in range(nblk)])
        errs = np.sqrt((nblk - 1.0) / nblk * np.sum((jv - np.mean(jv, axis=0)) ** 2, axis=0))
        return {
            'C_SL_fact': {'resid': float(vals[0]), 'err': float(errs[0]), 'sigma': float(vals[0] / errs[0])},
            'Dnl_fact': {'resid': float(vals[1]), 'err': float(errs[1]), 'sigma': float(vals[1] / errs[1])},
        }

    # 4A) Single-target Closure 1 test across Nc = 2, 3, 4, 5 at deep saturation g2mu = 1.4*sqrt((4/3)/CF) (matching mv_lattice_gram.py!)
    nc_out = {}
    for Nc in [2, 3, 4, 5]:
        CF = (Nc ** 2 - 1.0) / (2.0 * Nc)
        g2mu = 1.40 * np.sqrt((4.0 / 3.0) / CF)
        F1s_c, F2s_c, F1l_c, F2l_c, CSL_c, Cfin_c, Cdil_c, S_c = eval_ensemble(Nc, g2mu, 0.25, 200, 8200 + Nc)
        Dnl_c = Cfin_c - Cdil_c
        nc_out[str(Nc)] = {
            'g2mu': float(g2mu), 'Ngrid': G, 'Nrap': Nrap, 'Ncfg': 200,
            'K_mags': [k[2] for k in kernels],
            'C_SL_vs_F1F2_spec': gram_stats(F1s_c, F2s_c, CSL_c, seed=10 + Nc),
            'C_SL_vs_F1F2_lat': gram_stats(F1l_c, F2l_c, CSL_c, seed=20 + Nc),
            'Dnl_vs_F1F2_spec': gram_stats(F1s_c, F2s_c, Dnl_c, seed=30 + Nc),
            'Dnl_vs_F1F2_lat': gram_stats(F1l_c, F2l_c, Dnl_c, seed=40 + Nc),
            'C_fin_vs_F1F2_spec': gram_stats(F1s_c, F2s_c, Cfin_c, seed=50 + Nc),
            'S2_conn_vs_full': connected_s2_stats(Nc, S_c, CSL_c, Cfin_c, Cdil_c),
            'factorized_S2_vs_F1F2_spec': factorized_s2_linear_stats(Nc, F1s_c, F2s_c, S_c, Cdil_c),
            'C_SL_mean': np.mean(CSL_c, axis=0).tolist(),
            'Dnl_mean': np.mean(Dnl_c, axis=0).tolist(),
        }

    # 4B) Multi-target Closure 2 test at FIXED K across 6 distinct SU(3) MV ensembles (varying g2mu & m_ir)!
    ens_specs = [(0.50, 0.25), (0.85, 0.25), (1.20, 0.25), (1.60, 0.25), (1.10, 0.15), (1.10, 0.45)]
    nE, Ncfg_e = len(ens_specs), 140
    F1_e, F2_e, CSL_e, Dnl_e = [np.zeros((Ncfg_e, nE, len(rep_ks))) for _ in range(4)]
    for ie, (gm, mir) in enumerate(ens_specs):
        f1s, f2s, _, _, csl, cfin, cdil, _ = eval_ensemble(3, gm, mir, Ncfg_e, 9100 + 17 * ie)
        F1_e[:, ie, :], F2_e[:, ie, :], CSL_e[:, ie, :], Dnl_e[:, ie, :] = f1s, f2s, csl, cfin - cdil
    c2_fixedK = {}
    for ik in [0, 2, 5, 8, 10]:
        km = round(kernels[ik][2], 3)
        c2_fixedK[str(km)] = {
            'C_SL_across_6_SU3_targets': gram_stats(F1_e[:, :, ik], F2_e[:, :, ik], CSL_e[:, :, ik], seed=70 + ik),
            'Dnl_across_6_SU3_targets': gram_stats(F1_e[:, :, ik], F2_e[:, :, ik], Dnl_e[:, :, ik], seed=80 + ik),
        }

    # 4C) Finite-volume stability check of SU(3) S2_conn at the exact common momentum |K| = pi/2 across G = 12, 16, 20
    vol_check = {}
    t3 = su_generators(3)
    pref3 = 27.0 / 8.0
    for Gv in [12, 16, 20]:
        Mv = Gv * Gv
        q1v = 2.0 * np.pi * np.fft.fftfreq(Gv)
        Qxv, Qyv = np.meshgrid(q1v, q1v, indexing='ij')
        xsv = np.arange(Gv)
        Xv, Yv = np.meshgrid(xsv, xsv, indexing='ij')
        qfv = np.stack([Qxv.ravel(), Qyv.ravel()], axis=1)
        xfv = np.stack([Xv.ravel(), Yv.ravel()], axis=1)
        phv = np.exp(1j * (qfv @ xfv.T))
        kx_v = Gv // 4
        idx_Kv = kx_v * Gv
        K_vv = qfv[idx_Kv]
        K2_vv = float(np.dot(K_vv, K_vv))
        qxi, qyi = np.arange(Mv) // Gv, np.arange(Mv) % Gv
        k_vv = np.stack([q1v[(qxi - kx_v) % Gv], q1v[qyi]], axis=1)
        k2v = np.sum(k_vv ** 2, axis=1)
        nzv = k2v > 1e-12
        kdKv = k_vv @ K_vv
        lnkv = np.zeros(Mv); lnkv[nzv] = np.log(K2_vv / k2v[nzv])
        wR_sl = np.zeros(Mv); wR_sl[nzv] = kdKv[nzv] / k2v[nzv] + 0.5
        wR_fn = np.zeros(Mv); wR_fn[nzv] = (kdKv[nzv] / k2v[nzv]) * lnkv[nzv] + 0.5 * (lnkv[nzv] - 1.0)
        V0v = np.zeros((Mv, 2, 2)); Tmv = np.zeros((Mv, 2, 2))
        for m in range(2):
            for p in range(2):
                V0v[nzv, m, p] = -k_vv[nzv, m] * K_vv[p] / k2v[nzv]
                Tmv[nzv, m, p] = (0.5 if m == p else 0.0) - k_vv[nzv, m] * k_vv[nzv, p] / k2v[nzv]
        V0Tv = np.einsum('imp,jmp->ij', V0v, Tmv)
        TTv = np.einsum('imp,jmp->ij', Tmv, Tmv)
        WS2_sl = -(V0Tv + V0Tv.T + TTv)
        k1v, k2vv = np.broadcast_to(k2v[:, None], (Mv, Mv)), np.broadcast_to(k2v[None, :], (Mv, Mv))
        d2v = k1v - k2vv
        lTTv = np.zeros((Mv, Mv))
        bnz = nzv[:, None] & nzv[None, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            smv = bnz & (np.abs(d2v) <= 1e-10 * (k1v + k2vv))
            dfv = bnz & (~smv)
            lTTv[dfv] = np.log(K2_vv) - (k1v[dfv] * np.log(k1v[dfv]) - k2vv[dfv] * np.log(k2vv[dfv])) / d2v[dfv]
            lTTv[smv] = np.log(K2_vv / k1v[smv]) - 1.0
        WS2_fn = -(V0Tv * lnkv[None, :] + V0Tv.T * lnkv[:, None] + TTv * lTTv)
        wV_sl = np.zeros(Mv); wV_sl[nzv] = (kdKv[nzv] / (4.0 * np.pi)) * lnkv[nzv]
        wV_fn = np.zeros(Mv); wV_fn[nzv] = (kdKv[nzv] / (8.0 * np.pi)) * (lnkv[nzv] ** 2 - np.pi ** 2 / 6.0)
        d4v = []
        for fx in (False, True):
            for fy in (False, True):
                for sw in (False, True):
                    pv = np.zeros(Mv, dtype=np.int64)
                    for ix in range(Gv):
                        for iy in range(Gv):
                            jx, jy = ((-ix) % Gv if fx else ix), ((-iy) % Gv if fy else iy)
                            if sw:
                                jx, jy = jy, jx
                            pv[ix * Gv + iy] = jx * Gv + jy
                    d4v.append(pv)
        Ncfg_v = 120
        rngv = np.random.default_rng(7500 + Gv)
        Sv_c = np.zeros((Ncfg_v, Mv))
        csl_v = np.zeros(Ncfg_v); cfin_v = np.zeros(Ncfg_v)
        for ic in range(Ncfg_v):
            Vv = mv_sample_fields(rngv, 3, Gv, Nrap, g2mu=1.4, m_ir=0.25, t_gens=t3)
            Vhv = np.fft.fft2(Vv, axes=(0, 1)) / Mv
            sr = (np.einsum('xyij,xyij->xy', Vhv, Vhv.conj()).real / 3.0).ravel()
            Ev = phv * ((Vhv.reshape(Mv, 9) @ Vv.reshape(Mv, 9).conj().T) / 3.0)
            s2r = ((Ev @ Ev.conj().T) / Mv).real
            ss = np.mean([sr[p] for p in d4v], axis=0)
            s2s = np.mean([s2r[np.ix_(p, p)] for p in d4v], axis=0)
            Sv_c[ic] = ss
            csl_v[ic] = pref3 * float(wR_sl @ ss + np.sum(WS2_sl * s2s) + Mv * (wV_sl @ s2s[:, idx_Kv]))
            cfin_v[ic] = pref3 * float(wR_fn @ ss + np.sum(WS2_fn * s2s) + Mv * (wV_fn @ s2s[:, idx_Kv]))
        def _eval_v(idx):
            Sub = Sv_c[idx]; n = len(idx); sb = np.mean(Sub, axis=0)
            s2u = (n / (n - 1.0)) * (np.outer(sb, sb) - (Sub.T @ Sub) / (n * n))
            csl_f = pref3 * float(wR_sl @ sb + np.sum(WS2_sl * s2u) + Mv * (wV_sl @ s2u[:, idx_Kv]))
            cfin_f = pref3 * float(wR_fn @ sb + np.sum(WS2_fn * s2u) + Mv * (wV_fn @ s2u[:, idx_Kv]))
            cm_sl, cm_fn = float(np.mean(csl_v[idx])), float(np.mean(cfin_v[idx]))
            return np.array([cm_sl, cm_sl - csl_f, cm_fn, cm_fn - cfin_f])
        aidx = np.arange(Ncfg_v)
        vv = _eval_v(aidx)
        nblk_v = 20; bsz_v = Ncfg_v // nblk_v
        jv = np.array([_eval_v(np.concatenate([aidx[:b * bsz_v], aidx[(b + 1) * bsz_v:]])) for b in range(nblk_v)])
        ev = np.sqrt((nblk_v - 1.0) / nblk_v * np.sum((jv - np.mean(jv, axis=0)) ** 2, axis=0))
        vol_check[str(Gv)] = {
            'K_mag': float(np.sqrt(K2_vv)), 'Ncfg': Ncfg_v,
            'C_SL_full': float(vv[0]), 'C_SL_conn': float(vv[1]), 'C_SL_conn_err': float(ev[1]),
            'C_fin_full': float(vv[2]), 'C_fin_conn': float(vv[3]), 'C_fin_conn_err': float(ev[3]),
        }

    # 4D) Finer-lattice SU(3) convergence check (G=24, Nrap=16, Ncfg=100, 12 shells spanning |K| in [0.37, 2.36])
    G24, Nrap24, Ncfg24 = 24, 16, 100
    M24 = G24 * G24
    q1_24 = 2.0 * np.pi * np.fft.fftfreq(G24)
    Qx24, Qy24 = np.meshgrid(q1_24, q1_24, indexing='ij')
    xs24 = np.arange(G24)
    X24, Y24 = np.meshgrid(xs24, xs24, indexing='ij')
    qf24 = np.stack([Qx24.ravel(), Qy24.ravel()], axis=1)
    xf24 = np.stack([X24.ravel(), Y24.ravel()], axis=1)
    ph24 = np.exp(1j * (qf24 @ xf24.T))
    rks24 = [(1, 1), (2, 0), (3, 0), (3, 2), (4, 1), (4, 2), (5, 0), (5, 2), (6, 0), (6, 3), (7, 2), (9, 0)]
    d4_24 = []
    for fx in (False, True):
        for fy in (False, True):
            for sw in (False, True):
                p24 = np.zeros(M24, dtype=np.int64)
                for ix in range(G24):
                    for iy in range(G24):
                        jx, jy = ((-ix) % G24 if fx else ix), ((-iy) % G24 if fy else iy)
                        if sw:
                            jx, jy = jy, jx
                        p24[ix * G24 + iy] = jx * G24 + jy
                d4_24.append(p24)
    ker24 = []
    qx24, qy24 = np.arange(M24) // G24, np.arange(M24) % G24
    for (kxi, kyi) in rks24:
        iK = kxi * G24 + kyi; Kv24 = qf24[iK]; K2_24 = float(np.dot(Kv24, Kv24))
        kv24 = np.stack([q1_24[(qx24 - kxi) % G24], q1_24[(qy24 - kyi) % G24]], axis=1)
        k2_24 = np.sum(kv24 ** 2, axis=1); nz24 = k2_24 > 1e-12; kd24 = kv24 @ Kv24
        ln24 = np.zeros(M24); ln24[nz24] = np.log(K2_24 / k2_24[nz24])
        wRsl = np.zeros(M24); wRsl[nz24] = kd24[nz24] / k2_24[nz24] + 0.5
        wRfn = np.zeros(M24); wRfn[nz24] = (kd24[nz24] / k2_24[nz24]) * ln24[nz24] + 0.5 * (ln24[nz24] - 1.0)
        V024 = np.zeros((M24, 2, 2)); Tm24 = np.zeros((M24, 2, 2))
        for m in range(2):
            for p in range(2):
                V024[nz24, m, p] = -kv24[nz24, m] * Kv24[p] / k2_24[nz24]
                Tm24[nz24, m, p] = (0.5 if m == p else 0.0) - kv24[nz24, m] * kv24[nz24, p] / k2_24[nz24]
        V0T24 = np.einsum('imp,jmp->ij', V024, Tm24); TT24 = np.einsum('imp,jmp->ij', Tm24, Tm24)
        WSsl = -(V0T24 + V0T24.T + TT24)
        k1_24, k2_24m = np.broadcast_to(k2_24[:, None], (M24, M24)), np.broadcast_to(k2_24[None, :], (M24, M24))
        d24 = k1_24 - k2_24m; lTT24 = np.zeros((M24, M24)); b24 = nz24[:, None] & nz24[None, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            s24 = b24 & (np.abs(d24) <= 1e-10 * (k1_24 + k2_24m)); df24 = b24 & (~s24)
            lTT24[df24] = np.log(K2_24) - (k1_24[df24] * np.log(k1_24[df24]) - k2_24m[df24] * np.log(k2_24m[df24])) / d24[df24]
            lTT24[s24] = np.log(K2_24 / k1_24[s24]) - 1.0
        WSfn = -(V0T24 * ln24[None, :] + V0T24.T * ln24[:, None] + TT24 * lTT24)
        wVsl = np.zeros(M24); wVsl[nz24] = (kd24[nz24] / (4.0 * np.pi)) * ln24[nz24]
        wVfn = np.zeros(M24); wVfn[nz24] = (kd24[nz24] / (8.0 * np.pi)) * (ln24[nz24] ** 2 - np.pi ** 2 / 6.0)
        wd24 = (wRfn - wRfn[0]) + (WSfn[0, :] + WSfn[:, 0] - 2.0 * WSfn[0, 0]); wd24[0] = 0.0
        ker24.append((iK, K2_24, wRsl, wRfn, WSsl, WSfn, wVsl, wVfn, wd24))
    rng24 = np.random.default_rng(8824); eye3 = np.eye(3, dtype=np.complex128)
    F1_24, F2_24, CSL_24, Cfin_24, Cdil_24 = [np.zeros((Ncfg24, len(rks24))) for _ in range(5)]
    S_24 = np.zeros((Ncfg24, M24))
    for ic in range(Ncfg24):
        V = mv_sample_fields(rng24, 3, G24, Nrap24, g2mu=1.4, m_ir=0.25, t_gens=t3)
        Vhr = np.fft.fft2(V, axes=(0, 1)); Vh = Vhr / M24
        sr = (np.einsum('xyij,xyij->xy', Vh, Vh.conj()).real / 3.0).ravel()
        As24 = np.zeros((2, G24, G24, 3, 3), dtype=np.complex128)
        for ax, Qm in ((0, Qx24), (1, Qy24)):
            dV = np.fft.ifft2(1j * Qm[:, :, None, None] * Vhr, axes=(0, 1))
            raw = -1j * np.einsum('xyij,xykj->xyik', dV, V.conj())
            Hm = 0.5 * (raw + np.swapaxes(raw.conj(), -1, -2))
            As24[ax] = Hm - (np.einsum('xyii->xy', Hm) / 3.0)[:, :, None, None] * eye3
        Av24 = (2.0 * np.einsum('aij,pxyji->pxya', t3, As24)).real
        f1a, f2a = np.zeros((G24, G24)), np.zeros((G24, G24))
        for p in (0, 1):
            AV = np.einsum('xyij,xyjk->xyik', As24[p], V)
            f2a += np.sum(np.abs(np.fft.fft2(AV, axes=(0, 1)) / M24) ** 2, axis=(-2, -1))
            for a in range(8):
                f1a += np.sum(np.abs(np.fft.fft2(Av24[p, :, :, a, None, None] * V, axes=(0, 1)) / M24) ** 2, axis=(-2, -1))
        f1r, f2r = (0.5 / 8.0) * f1a.ravel() * M24, (3.0 / 8.0) * f2a.ravel() * M24
        E24 = ph24 * ((Vh.reshape(M24, 9) @ V.reshape(M24, 9).conj().T) / 3.0)
        s2r = ((E24 @ E24.conj().T) / M24).real
        ss = np.mean([sr[p] for p in d4_24], axis=0)
        f1s = np.mean([f1r[p] for p in d4_24], axis=0); f2s = np.mean([f2r[p] for p in d4_24], axis=0)
        s2s = np.mean([s2r[np.ix_(p, p)] for p in d4_24], axis=0)
        S_24[ic] = ss
        for ik, (iK, K2_24, wRsl, wRfn, WSsl, WSfn, wVsl, wVfn, wd24) in enumerate(ker24):
            F1_24[ic, ik], F2_24[ic, ik] = f1s[iK], f2s[iK]
            CSL_24[ic, ik] = pref3 * float(wRsl @ ss + np.sum(WSsl * s2s) + M24 * (wVsl @ s2s[:, iK]))
            Cfin_24[ic, ik] = pref3 * float(wRfn @ ss + np.sum(WSfn * s2s) + M24 * (wVfn @ s2s[:, iK]))
            Cdil_24[ic, ik] = pref3 * (float(wd24 @ ss) + (np.pi / 48.0) * M24 * K2_24 * ss[iK])
    def _conn24(idx):
        Sub = S_24[idx]; n = len(idx); sb = np.mean(Sub, axis=0)
        s2u = (n / (n - 1.0)) * (np.outer(sb, sb) - (Sub.T @ Sub) / (n * n))
        cf_sl = np.zeros(len(rks24)); cf_fn = np.zeros(len(rks24))
        for ik, (iK, K2_24, wRsl, wRfn, WSsl, WSfn, wVsl, wVfn, wd24) in enumerate(ker24):
            cf_sl[ik] = pref3 * float(wRsl @ sb + np.sum(WSsl * s2u) + M24 * (wVsl @ s2u[:, iK]))
            cf_fn[ik] = pref3 * float(wRfn @ sb + np.sum(WSfn * s2u) + M24 * (wVfn @ s2u[:, iK]))
        ms, mf, md = np.mean(CSL_24[idx], axis=0), np.mean(Cfin_24[idx], axis=0), np.mean(Cdil_24[idx], axis=0)
        return np.array([
            np.linalg.norm(ms - cf_sl) / np.linalg.norm(ms),
            np.linalg.norm(mf - cf_fn) / np.linalg.norm(mf),
            np.linalg.norm((mf - md) - (cf_fn - md)) / np.linalg.norm(mf - md),
        ])
    ai24 = np.arange(Ncfg24); v24 = _conn24(ai24); b24 = Ncfg24 // 20
    j24 = np.array([_conn24(np.concatenate([ai24[:b * b24], ai24[(b + 1) * b24:]])) for b in range(20)])
    e24 = np.sqrt(19.0 / 20.0 * np.sum((j24 - np.mean(j24, axis=0)) ** 2, axis=0))
    g24_out = {
        'Ngrid': G24, 'Nrap': Nrap24, 'Ncfg': Ncfg24,
        'C_SL_vs_F1F2_spec': gram_stats(F1_24, F2_24, CSL_24, seed=241),
        'Dnl_vs_F1F2_spec': gram_stats(F1_24, F2_24, Cfin_24 - Cdil_24, seed=242),
        'S2_conn_vs_full': {
            nm: {'rel_conn': float(v24[i]), 'err': float(e24[i]), 'sigma': float(v24[i] / e24[i])}
            for i, nm in enumerate(('C_SL', 'C_fin', 'Dnl'))
        },
    }

    return {
        'single_target_Nc': nc_out,
        'multi_target_Closure2_SU3_fixedK': c2_fixedK,
        'S2_conn_volume_check_SU3_K_pi_over_2': vol_check,
        'G24_Nrap16_SU3_convergence': g24_out,
    }


def main():
    t0 = time.time()
    print("=== Script 5: Exact P2 Real + V1 + V2 Sum & Rigorous Non-Closure Proof ===")
    p1 = part1_ibp_real_and_v2_after()
    print("Part 1 (IBP strong-field Real & Virtual P2 + V2_after 4D QCD):")
    for nc, d in p1['strong_field_real_P2'].items():
        dv = p1['strong_field_virtual_P2'][nc]
        print(f"  SU({nc}): LO rel_err={d['LO_rel_err']:.2e}, Real_P2 rel_err={d['Real_rel_err']:.2e} (span{{1,Phi}}={d['Real_span_1_Phi_rel_resid']:.2e}), "
              f"Virt_P2(G={dv['G']}) rel_err={dv['Virt_rel_err']:.2e} (span{{1,Phi}}={dv['Virt_span_1_Phi_rel_resid']:.2e}, P1_Table42_err={dv['P1_Virt_Table42_rel_err']:.2e})")
    print(f"  V2_after 4D QCD max tensor err = {max(r['tensor_rel_err'] for r in p1['V2_after_4d_qcd']):.2e}, "
          f"color ratio = {p1['V2_after_4d_qcd'][-1]['A_tdc_over_A_ctd']:.6f} (exact {p1['V2_after_4d_qcd'][-1]['expected_ratio']:.6f})")

    p2 = part2_exact_virtual_and_twist()
    print(f"Part 2 (Virtual J_V2, raw 2D loop, raw Mg^2 int & twist coeffs): J_V2 max err = {p2['JV2_max_err']:.2e}, "
          f"raw 2D virtual max err = {p2['raw_2D_virtual_max_err']:.2e}, "
          f"raw Mg^2 corr-S2(1e6) diff = {p2['raw_Mg2_integration_correlated_S2']['1e+06']['diff']:+.2e}, "
          f"GBW(K=1,1e5) diff = {p2['raw_Mg2_integration_GBW']['1.0']['1e+05']['diff']:+.2e}, "
          f"BK(Mg^2=0) max rel err = {p2['bk_jimwlk_max_rel_err']:.2e}, "
          f"M2/K^2 fin={p2['twist_coeffs']['M2_over_K2']['C_fin_coeff']}, "
          f"M4/K^4 fin={p2['twist_coeffs']['M4_over_K4']['C_fin_coeff']}, "
          f"M22/K^4 SL={p2['twist_coeffs']['M22_over_K4']['C_SL_coeff']}, fin={p2['twist_coeffs']['M22_over_K4']['C_fin_coeff']} "
          f"(k3-cone: {p2['k3_cone_M22_total_C_fin']}), M22^(2)/K^4 SL={p2['twist_coeffs']['M22_c2_over_K4']['C_SL_coeff']}, fin={p2['twist_coeffs']['M22_c2_over_K4']['C_fin_coeff']} (k3-cone: {p2['k3_cone_M22_c2_total_C_fin']})")

    p3 = part3_analytic_closure_proofs()
    print("Part 3 (Analytic GBW, Mellin, Cartan SU(Nc), 25-target Closure 3):")
    r20 = p3['gbw_K_scan'][-1]
    print(f"  GBW K/Qs=20: F2={r20['F2']:.2e}, F1={r20['F1']:.2e}, K^4*C_SL={r20['K4_C_SL']:+.7f} (-0.5), "
          f"K^4*C_fin_sub={r20['K4_C_fin_sub']:+.7f} (-77/60={-77/60:+.7f})")
    print(f"  Mellin I_log/M2^2: GBW={p3['mellin_theorem']['GBW_Ilog_over_M2sq']:.6f}, "
          f"1-scale MV={p3['mellin_theorem']['MV_1scale_Olam2_Ilog_over_M2sq']:.6f}, "
          f"2-scale(r=50)={p3['mellin_theorem']['MV_2scale_R12_values']['50.0']:.6f}")
    print(f"  Cartan pointwise Real C_SL max err = {p3['cartan_zero_assumption_proof']['pointwise_real_CSL_max_err']:.2e}")
    rk20 = p3['cartan_zero_assumption_proof']['Cfin_minus_Cdil_ring_K20']
    print(f"  Cartan C_fin - C_dil (K=20 ring): Nc=2 K^4={rk20['Nc2_H0_K4_val']:.5f} (43/30={rk20['Nc2_H0_exact']:.5f}), "
          f"Nc=3 K^6={rk20['Nc3_comb_K6_val']:.5f} (257/1680={rk20['Nc3_comb_exact']:.5f})")
    print(f"  25-target Gaussian MV Closure 3 resids (n_nodes=4,6,8,12): {p3['multitarget_25_gaussian_c3_resids']}")
    lnf = p3['large_Nc_nonlinear_F2_reconstruction']
    print(f"  Large-Nc pure-F2 nonlinear reconstruction max errs: "
          f"discrete(c0=0.28)={max(lnf['discrete_nonisotropic_c0_0p28'].values()):.2e}, "
          f"GBW(c0=0)={max(lnf['continuum_GBW_c0_0'][k] for k in ('max_err_C_DL','max_err_C_SL','max_err_C_fin')):.2e}, "
          f"partial-MV(c0=0.30)={max(lnf['continuum_partial_MV_lam1p2'][k] for k in ('max_err_C_DL','max_err_C_SL','max_err_C_fin')):.2e}")
    fni = p3['finite_Nc_nonlinear_independence']
    su3_ni = fni['all_Nc_ge_3_Cartan_5vs4_Z82']['torus_G24_SU_Nc']['3']
    print(f"  Finite-Nc nonlinear independence (identical S,F1,F2 -> distinct C_SL,C_fin): "
          f"SU(2) Gauss-vs-PW dM22={fni['even_Nc_Gaussian_vs_PlaneWave']['symbolic_M22_diff']} (G=16 marg err {fni['even_Nc_Gaussian_vs_PlaneWave']['SU2_G16_marginal_err']:.2e}); "
          f"SU(3) 5v4 Z=82 max|dS,dF1,dF2|={max(su3_ni['max_diff_S'], su3_ni['max_diff_F1'], su3_ni['max_diff_F2']):.2e} "
          f"(C_SL(1,0): {su3_ni['K_1_0']['C_SL_A']:.4f} vs {su3_ni['K_1_0']['C_SL_B']:.4f}; C_fin(2,0): {su3_ni['K_2_0']['C_fin_A']:.4f} vs {su3_ni['K_2_0']['C_fin_B']:.4f})")

    p4 = part4_lattice_mv_high_snr()
    print("Part 4 (High-SNR 2D-lattice SU(Nc) MV model, consistent spectral {F1, F2}):")
    for nc, d in p4['single_target_Nc'].items():
        cs, dn = d['C_SL_vs_F1F2_spec'], d['Dnl_vs_F1F2_spec']
        csl, dnl = d['C_SL_vs_F1F2_lat'], d['Dnl_vs_F1F2_lat']
        sc = d['S2_conn_vs_full']
        fs = d['factorized_S2_vs_F1F2_spec']
        print(f"  SU({nc}): LO2 s1={cs['lo2_s_over_s0'][1]:.4f} | "
              f"C_SL resid={cs['resid']:.4f}+-{cs['resid_err']:.4f} ({cs['sigma']:.1f} sig; fact={fs['C_SL_fact']['resid']:.4f} [{fs['C_SL_fact']['sigma']:.1f} sig]; lat={csl['sigma']:.1f} sig) | "
              f"Dnl resid={dn['resid']:.4f}+-{dn['resid_err']:.4f} ({dn['sigma']:.1f} sig; fact={fs['Dnl_fact']['resid']:.4f} [{fs['Dnl_fact']['sigma']:.1f} sig]; lat={dnl['sigma']:.1f} sig) | "
              f"S2_conn/full: C_SL={sc['C_SL']['rel_conn']:.4f} ({sc['C_SL']['sigma']:.1f}sig), C_fin={sc['C_fin']['rel_conn']:.4f} ({sc['C_fin']['sigma']:.1f}sig), Dnl={sc['Dnl']['rel_conn']:.4f} ({sc['Dnl']['sigma']:.1f}sig)")
    print("  Multi-target Closure 2 (6 SU(3) MV ensembles at fixed |K|):")
    for km, d in p4['multi_target_Closure2_SU3_fixedK'].items():
        cs, dn = d['C_SL_across_6_SU3_targets'], d['Dnl_across_6_SU3_targets']
        print(f"    |K|={km}: C_SL resid={cs['resid']:.4f}+-{cs['resid_err']:.4f} ({cs['sigma']:.1f} sig, s1/n={cs['s1_over_noise']:.1f}x) | "
              f"Dnl resid={dn['resid']:.4f}+-{dn['resid_err']:.4f} ({dn['sigma']:.1f} sig, s1/n={dn['s1_over_noise']:.1f}x)")
    print("  Finite-volume stability of SU(3) S2_conn at |K| = pi/2 (G=12, 16, 20):")
    for gv, d in p4['S2_conn_volume_check_SU3_K_pi_over_2'].items():
        print(f"    G={gv}: C_SL_full={d['C_SL_full']:+.4f}, C_SL_conn={d['C_SL_conn']:+.5f}+-{d['C_SL_conn_err']:.5f} | "
              f"C_fin_full={d['C_fin_full']:+.4f}, C_fin_conn={d['C_fin_conn']:+.5f}+-{d['C_fin_conn_err']:.5f}")
    g24 = p4['G24_Nrap16_SU3_convergence']
    print(f"  Finer-lattice SU(3) G=24, Nrap=16, Ncfg=100: C_SL resid={g24['C_SL_vs_F1F2_spec']['resid']:.4f} ({g24['C_SL_vs_F1F2_spec']['sigma']:.1f}sig), "
          f"Dnl resid={g24['Dnl_vs_F1F2_spec']['resid']:.4f} ({g24['Dnl_vs_F1F2_spec']['sigma']:.1f}sig), "
          f"S2_conn/full: C_SL={g24['S2_conn_vs_full']['C_SL']['rel_conn']:.5f} ({g24['S2_conn_vs_full']['C_SL']['sigma']:.1f}sig), "
          f"C_fin={g24['S2_conn_vs_full']['C_fin']['rel_conn']:.5f} ({g24['S2_conn_vs_full']['C_fin']['sigma']:.1f}sig)")

    out = {'part1_ibp': p1, 'part2_virtual_twist': p2, 'part3_analytic_proofs': p3, 'part4_lattice_mv': p4}
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    os.makedirs(data_dir, exist_ok=True)
    out_path = os.path.join(data_dir, 'qgg_p2_closure_proof.json')
    with open(out_path, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
