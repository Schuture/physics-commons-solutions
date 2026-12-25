"""
Reproducible Script 4 (PC-015082):
2D-lattice SU(Nc) McLerran-Venugopalan (MV) model Wilson-line simulation
and Gram-matrix linear-independence / rank analysis (deep saturation regime,
high statistics, L2-normalized non-factorization ratios, convergence tables
in N_grid, N_cfg, N_rap, and Hatta-Iancu-Itakura-McLerran gradient odderon check).
"""
import json
import os
import time
import numpy as np
from scipy.special import k0
from color_algebra_lo_seaquark import su_generators, adj_from_fund


def herm_expm_batch(H):
    evals, evecs = np.linalg.eigh(H)
    return np.einsum('...ij,...j,...kj->...ik', evecs, np.exp(1j * evals), evecs.conj())


def mv_sample_fields(rng, Nc, Ngrid, Nrap, g2mu=1.4, m_ir=0.25, t_gens=None, odd_coeff=0.0, asym_amp=0.0):
    if t_gens is None:
        t_gens = su_generators(Nc)
    na = t_gens.shape[0]
    k = 2.0 * np.pi * np.fft.fftfreq(Ngrid)
    kx, ky = np.meshgrid(k, k, indexing='ij')
    inv_denom = 1.0 / (4.0 * np.sin(0.5 * kx) ** 2 + 4.0 * np.sin(0.5 * ky) ** 2 + m_ir ** 2)
    sigma = g2mu / np.sqrt(Nrap)
    if asym_amp != 0.0:
        x = np.arange(Ngrid)
        env = 1.0 + asym_amp * np.sin(2.0 * np.pi * x / Ngrid)
        env = env[:, None]
    else:
        env = None
    V = np.broadcast_to(np.eye(Nc, dtype=np.complex128), (Ngrid, Ngrid, Nc, Nc)).copy()
    eye = np.eye(Nc, dtype=np.complex128)
    for _ in range(Nrap):
        rho = rng.normal(scale=sigma, size=(na, Ngrid, Ngrid))
        if env is not None:
            rho *= env[None, :, :]
        lam = np.fft.ifft2(np.fft.fft2(rho, axes=(-2, -1)) * inv_denom[None, :, :], axes=(-2, -1)).real
        H = np.einsum('axy,aij->xyij', lam, t_gens)
        if odd_coeff != 0.0:
            H2 = np.einsum('xyij,xyjk->xyik', H, H)
            trH2 = np.einsum('xyii->xy', H2) / Nc
            H = H + odd_coeff * (H2 - trH2[:, :, None, None] * eye)
        dV = herm_expm_batch(H)
        V = np.einsum('xyij,xyjk->xyik', dV, V)
    return V


def lattice_A_field(V, Nc):
    A = np.zeros((2, V.shape[0], V.shape[1], Nc, Nc), dtype=np.complex128)
    eye = np.eye(Nc, dtype=np.complex128)
    for ax in (0, 1):
        dV = 0.5 * (np.roll(V, -1, axis=ax) - np.roll(V, 1, axis=ax))
        raw = -1j * np.einsum('xyij,xykj->xyik', dV, V.conj())
        H = 0.5 * (raw + np.swapaxes(raw.conj(), -1, -2))
        tr = np.einsum('xyii->xy', H) / Nc
        A[ax] = H - tr[:, :, None, None] * eye
    return A


def dipole_and_casimir(Vs, Nc, max_r=4):
    CF = (Nc * Nc - 1.0) / (2.0 * Nc)
    na = Nc * Nc - 1.0
    exp_cas = Nc / CF
    SF_cfg = np.zeros((len(Vs), max_r))
    SA_cfg = np.zeros((len(Vs), max_r))
    for ic, V in enumerate(Vs):
        for r in range(1, max_r + 1):
            sf_vals, sa_vals = [], []
            for ax in (0, 1):
                d = np.einsum('xyij,xyij->xy', V, np.roll(V, -r, axis=ax).conj()) / Nc
                sf_vals.append(np.mean(d.real))
                sa_vals.append(np.mean((Nc * Nc * (np.abs(d) ** 2) - 1.0) / na))
            SF_cfg[ic, r - 1] = 0.5 * sum(sf_vals)
            SA_cfg[ic, r - 1] = 0.5 * sum(sa_vals)
    SF = np.mean(SF_cfg, axis=0)
    SA = np.mean(SA_cfg, axis=0)
    SF_err = np.std(SF_cfg, axis=0, ddof=1) / np.sqrt(len(Vs))
    ratio = SA / np.maximum(SF, 1e-12) ** exp_cas
    return SF, SF_err, SA, ratio


def normalized_svd_with_boot(M_cfg, n_boot=80, seed=0):
    rng = np.random.default_rng(seed)
    Ncfg = M_cfg.shape[0]
    M = np.mean(M_cfg, axis=0)
    col_nrm = np.linalg.norm(M, axis=0)
    col_nrm = np.where(col_nrm > 1e-15, col_nrm, 1.0)
    s0 = np.linalg.svd(M / col_nrm[None, :], compute_uv=False)
    s0n = s0 / s0[0] if s0[0] > 0 else s0

    # Split-half noise floor (1-sigma of normalized Gram matrix entries)
    h = Ncfg // 2
    dM = (np.mean(M_cfg[:h], axis=0) - np.mean(M_cfg[h:2 * h], axis=0)) / (2.0 * col_nrm[None, :])
    noise_s0 = float(np.linalg.svd(dM, compute_uv=False)[0])
    # Also compute per-singular-value bootstrap std
    boots = np.zeros((n_boot, len(s0)))
    for b in range(n_boot):
        idx = rng.integers(0, Ncfg, size=Ncfg)
        Mb = np.mean(M_cfg[idx], axis=0)
        cn = np.linalg.norm(Mb, axis=0)
        cn = np.where(cn > 1e-15, cn, 1.0)
        sb = np.linalg.svd(Mb / cn[None, :], compute_uv=False)
        boots[b] = sb / sb[0] if sb[0] > 0 else sb
    bstd = np.std(boots, axis=0, ddof=1)
    return s0n, bstd, noise_s0


def eval_all_ops_vectorized(Vs, As, Nc, tri_list, pair_list, stride=4):
    """
    Vectorized translation average over all (x, y) on subgrid with spacing `stride`
    (on G=16, stride=2 gives 64 anchors/cfg; on G=24, stride=4 gives 36 anchors/cfg!).
    Massive speedup + tiny statistical noise!
    """
    Ncfg = len(Vs)
    G = Vs[0].shape[0]
    n_tri, n_pair = len(tri_list), len(pair_list)
    lo_qg = np.zeros((Ncfg, n_pair, 2), dtype=np.complex128)
    lo_qq = np.zeros((Ncfg, n_pair, 3), dtype=np.complex128)
    lo_gg = np.zeros((Ncfg, n_pair, 10), dtype=np.complex128)
    sea_ops = np.zeros((Ncfg, n_tri, 3), dtype=np.complex128)
    sea_D = np.zeros((Ncfg, n_tri), dtype=np.complex128)
    sea_D2 = np.zeros((Ncfg, n_tri), dtype=np.complex128)
    sea_QA = np.zeros((Ncfg, n_tri), dtype=np.complex128)
    sea_QB = np.zeros((Ncfg, n_tri), dtype=np.complex128)
    nlo_ops = np.zeros((Ncfg, n_tri, 14), dtype=np.complex128)

    # Flatten subgrid indices
    xs = np.arange(0, G, stride)
    gx, gy = np.meshgrid(xs, xs, indexing='ij')
    gx, gy = gx.ravel(), gy.ravel()

    for ic in range(Ncfg):
        V = Vs[ic]
        A = As[ic]
        Vu = V[gx, gy]                    # (S, N, N)
        Vd = np.swapaxes(Vu.conj(), -1, -2)
        Au0 = A[0, gx, gy]
        Au1 = A[1, gx, gy]

        for ip, (rx, ry) in enumerate(pair_list):
            px, py = (gx + rx) % G, (gy + ry) % G
            Vp = V[px, py]
            Vpd = np.swapaxes(Vp.conj(), -1, -2)
            M = Vu @ Vpd
            Md = np.swapaxes(M.conj(), -1, -2)
            D = np.einsum('sii->s', M) / Nc
            Dd = D.conj()
            acc_qg = np.zeros(2, dtype=np.complex128)
            acc_qq = np.zeros(3, dtype=np.complex128)
            acc_gg = np.zeros(10, dtype=np.complex128)
            for Au, Ap in ((Au0, A[0, px, py]), (Au1, A[1, px, py])):
                ApAu = Ap @ Au
                AuAp = Au @ Ap
                tAA = np.einsum('sii->s', ApAu)
                ApAuM = np.einsum('sij,sji->s', ApAu, M)
                AuApM = np.einsum('sij,sji->s', AuAp, M)
                ApAuMd = np.einsum('sij,sji->s', ApAu, Md)
                AuApMd = np.einsum('sij,sji->s', AuAp, Md)
                tApM = np.einsum('sij,sji->s', Ap, M)
                tAuMd = np.einsum('sij,sji->s', Au, Md)
                tApMd = np.einsum('sij,sji->s', Ap, Md)
                tAuM = np.einsum('sij,sji->s', Au, M)
                tApMAuMd = np.einsum('sij,sjk,skl,sli->s', Ap, M, Au, Md)
                tApMdAuM = np.einsum('sij,sjk,skl,sli->s', Ap, Md, Au, M)
                tAuMAp = np.einsum('sij,sjk,ski->s', Au, M, Ap)
                acc_qg[0] += np.mean(tAA * D)
                acc_qg[1] += np.mean(tAuMAp) / Nc
                acc_qq[0] += np.mean(ApAuM * Dd)
                acc_qq[1] += np.mean(tApM * tAuMd) / Nc
                acc_qq[2] += np.mean(tAA)
                acc_gg += np.array([
                    np.mean(tAA * D * Dd), np.mean(ApAuM * Dd), np.mean(AuApM * Dd),
                    np.mean(ApAuMd * D), np.mean(AuApMd * D),
                    np.mean(tApM * tAuMd) / Nc, np.mean(tApMd * tAuM) / Nc,
                    np.mean(tApMAuMd) / Nc, np.mean(tApMdAuM) / Nc, np.mean(tAA),
                ])
            lo_qg[ic, ip] = 0.5 * acc_qg
            lo_qq[ic, ip] = 0.5 * acc_qq
            lo_gg[ic, ip] = 0.5 * acc_gg

        for it, (ux, uy, zx, zy) in enumerate(tri_list):
            px, py = (gx + ux) % G, (gy + uy) % G
            zx_, zy_ = (gx + zx) % G, (gy + zy) % G
            Vp = V[px, py]
            Vpd = np.swapaxes(Vp.conj(), -1, -2)
            Vz = V[zx_, zy_]
            Vzd = np.swapaxes(Vz.conj(), -1, -2)
            M = Vu @ Vpd
            VVz = Vu @ Vzd
            VzVp = Vz @ Vpd
            VzVd = Vz @ Vd
            Duup = np.einsum('sii->s', M) / Nc
            Dupu = Duup.conj()
            Duz = np.einsum('sii->s', VVz) / Nc
            Dzu = Duz.conj()
            Dzup = np.einsum('sii->s', VzVp) / Nc
            Dupz = Dzup.conj()
            D2 = Duup * Dupu
            QA = 1.0 - Dzu - Dupz + Dupu
            QB = 1.0 - Duz - Dzup + Duup
            sea_D[ic, it] = np.mean(Duup)
            sea_D2[ic, it] = np.mean(D2)
            sea_QA[ic, it] = np.mean(QA)
            sea_QB[ic, it] = np.mean(QB)
            sea_ops[ic, it] = [np.mean(QB), np.mean(Duup * QA), np.mean(D2 * QB)]

            row = np.zeros(14, dtype=np.complex128)
            row[4] = np.mean(2.0 * Duup - Duz * Dzup - Dupz * Dzu)
            row[5] = np.mean(Duup * (np.abs(Duup) ** 2 - np.abs(Duz) ** 2 - np.abs(Dupz) ** 2 + 1.0))

            Qmat = VzVp @ VVz
            for Au, Ap in ((Au0, A[0, px, py]), (Au1, A[1, px, py])):
                tAA = np.einsum('sij,sji->s', Au, Ap)
                AuAp = Au @ Ap
                row[0] += 0.5 * np.mean(tAA * Duup)
                row[1] += 0.5 * np.mean(np.einsum('sij,sjk,ski->s', Au, M, Ap)) / Nc
                row[2] += 0.5 * np.mean(tAA * Duz * Dzup)
                row[3] += 0.5 * np.mean(np.einsum('sij,sji->s', Au, VVz) * np.einsum('sij,sji->s', Ap, VzVp)) / Nc
                row[8] += 0.5 * np.mean(np.einsum('sij,sji->s', AuAp, M))
                row[10] += 0.5 * np.mean(np.einsum('sij,sji->s', AuAp, Qmat))
                row[11] += 0.5 * np.mean(np.einsum('sij,sjk,ski->s', Au, Qmat, Ap))

            rvec = np.array([-ux, -uy], dtype=np.float64)
            rhat = rvec / np.linalg.norm(rvec)
            Ap_r = rhat[0] * A[0, px, py] + rhat[1] * A[1, px, py]
            row[6] = np.mean(np.einsum('sij,sji->s', Ap_r, VzVp) * Duz)
            row[7] = np.mean(np.einsum('sij,sji->s', Ap_r, VzVd) * Duup * Duz - np.einsum('sij,sji->s', Ap_r, VVz) * Duup * Dzu)
            row[9] = np.mean(np.einsum('sij,sji->s', Ap_r, M))
            row[12] = np.mean(np.einsum('sij,sji->s', Ap_r, Qmat))
            row[13] = np.mean(np.einsum('sij,sjk,skl,slm,smi->s', Ap_r, VVz, M, VzVd, np.broadcast_to(np.eye(Nc), Vu.shape)))
            nlo_ops[ic, it] = row

    return {
        'lo_qg': lo_qg, 'lo_qq': lo_qq, 'lo_gg': lo_gg,
        'sea_ops': sea_ops, 'sea_D': sea_D, 'sea_D2': sea_D2, 'sea_QA': sea_QA, 'sea_QB': sea_QB,
        'nlo_ops': nlo_ops,
    }


def integrated_3pt_test(Vs, As, Nc, xi_val=0.35, stride=4):
    G = Vs[0].shape[0]
    Ncfg = len(Vs)
    r_vals = [1, 2, 3, 4, 5]
    Mg = np.sqrt(xi_val / (1.0 - xi_val)) * 0.6
    z_offsets = [(dx, dy) for dx in range(-4, 5) for dy in range(-4, 5) if 0 < dx * dx + dy * dy <= 16]
    xs = np.arange(0, G, stride)
    gx, gy = np.meshgrid(xs, xs, indexing='ij')
    gx, gy = gx.ravel(), gy.ravel()
    M_cfg = np.zeros((Ncfg, len(r_vals), 4), dtype=np.float64)
    for ic in range(Ncfg):
        V, A = Vs[ic], As[ic]
        Vu = V[gx, gy]
        for ir, r in enumerate(r_vals):
            px = (gx + r) % G
            Vp = V[px, gy]
            M = Vu @ np.swapaxes(Vp.conj(), -1, -2)
            Duup = (np.einsum('sii->s', M) / Nc).real
            f1 = f2 = 0.0
            for pol in (0, 1):
                Au, Ap = A[pol, gx, gy], A[pol, px, gy]
                f1 += 0.5 * np.mean((np.einsum('sij,sji->s', Au, Ap) * Duup).real)
                f2 += 0.5 * np.mean(np.einsum('sij,sjk,ski->s', Au, M, Ap).real) / Nc
            oi = 0.0
            for zx, zy in z_offsets:
                if zx == r and zy == 0:
                    continue
                R1 = np.sqrt(zx * zx + zy * zy)
                R2 = np.sqrt((zx - r) ** 2 + zy * zy)
                wt = ((1.0 - xi_val) * (k0(Mg * R1) - k0(Mg * R2))) ** 2
                if wt < 1e-10:
                    continue
                Vz = V[(gx + zx) % G, (gy + zy) % G]
                Duz = np.einsum('sij,sij->s', Vu, Vz.conj()) / Nc
                Dupz = np.einsum('sij,sij->s', Vp, Vz.conj()) / Nc
                oi += wt * np.mean(Duup * (np.abs(Duup) ** 2 - np.abs(Duz) ** 2 - np.abs(Dupz) ** 2 + 1.0))
            M_cfg[ic, ir] = [np.mean(Duup), f1, f2, oi]
    return M_cfg, r_vals


def main():
    t0 = time.time()
    out = {}
    pair_list = [(1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (1, 1), (2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (4, 2)]
    tri_list = [
        (1, 0, 0, 1), (2, 0, 1, 1), (2, 0, 0, 2), (3, 0, 1, 1), (3, 0, 2, 1),
        (3, 0, 1, 2), (4, 0, 2, 1), (4, 0, 1, 2), (4, 0, 2, 2), (2, 1, 0, 2),
        (2, 1, 3, 0), (3, 1, 1, 2), (3, 1, 2, -1), (3, 2, 1, 0), (4, 1, 2, -1),
        (4, 2, 1, 3), (2, 2, 1, -1), (3, 2, 0, 2), (4, 1, 1, 3), (3, 1, 4, 2),
    ]

    # 0) Convergence table in (N_grid, N_cfg, N_rap) for Nc = 3 (deep saturation: g2mu = 1.4, m_ir = 0.25!)
    print("=== 0. MV LATTICE CONVERGENCE TABLE (Nc = 3, deep saturation g2mu=1.4, m_ir=0.25) ===")
    conv_rows = []
    t3 = su_generators(3)
    for (Ngrid, Ncfg, Nrap) in [(16, 40, 4), (16, 80, 16), (24, 60, 16), (32, 60, 16), (24, 120, 32)]:
        rng = np.random.default_rng(1000 + Ngrid * 10 + Ncfg + Nrap)
        Vs = [mv_sample_fields(rng, 3, Ngrid, Nrap, g2mu=1.4, m_ir=0.25, t_gens=t3) for _ in range(Ncfg)]
        max_u = max(np.max(np.abs(np.einsum('xyij,xykj->xyik', V, V.conj()) - np.eye(3))) for V in Vs[:5])
        max_d = max(np.max(np.abs(np.linalg.det(V) - 1.0)) for V in Vs[:5])
        SF, SF_err, SA, cas = dipole_and_casimir(Vs, 3, max_r=4)
        if (Ngrid, Ncfg, Nrap) == (16, 40, 4):
            V0 = Vs[0]
            U00, U20 = adj_from_fund(V0[0, 0], t3), adj_from_fund(V0[2, 0], t3)
            d0 = np.trace(V0[0, 0] @ V0[2, 0].conj().T) / 3.0
            assert abs(np.trace(U00 @ U20.T) / 8.0 - (9.0 * abs(d0) ** 2 - 1.0) / 8.0) < 1e-13
        row = {
            'Ngrid': Ngrid, 'Ncfg': Ncfg, 'Nrap': Nrap,
            'SF_r2': float(SF[1]), 'SF_r2_err': float(SF_err[1]),
            'SF_r4': float(SF[3]), 'SF_r4_err': float(SF_err[3]),
            'cas_r2': float(cas[1]), 'cas_r4': float(cas[3]),
            'max_unit': float(max_u), 'max_det': float(max_d),
        }
        conv_rows.append(row)
        print(f"  G={Ngrid:2d}, cfg={Ncfg:3d}, rap={Nrap:2d}: "
              f"SF(2)={SF[1]:.4f}+-{SF_err[1]:.4f}, SF(4)={SF[3]:.4f}+-{SF_err[3]:.4f}, "
              f"Cas(2)={cas[1]:.4f}, Cas(4)={cas[3]:.4f}, ||VVd-I||={max_u:.1e}, |det-1|={max_d:.1e}")
    out['convergence_Nc3'] = conv_rows

    # 1) Main Nc = 2, 3, 4, 5 suite (G=16, Nrap=16, Ncfg=160, stride=2 => 64*160 = 10,240 samples/point!)
    nc_summary = {}
    for Nc in [2, 3, 4, 5]:
        Ngrid, Nrap, Ncfg, stride = 16, 16, 160, 2
        CF = (Nc * Nc - 1.0) / (2.0 * Nc)
        g2mu = 1.4 * np.sqrt((4.0 / 3.0) / CF)
        rng = np.random.default_rng(3026 + 100 * Nc)
        t_gens = su_generators(Nc)
        Vs = [mv_sample_fields(rng, Nc, Ngrid, Nrap, g2mu=g2mu, m_ir=0.25, t_gens=t_gens) for _ in range(Ncfg)]
        As = [lattice_A_field(V, Nc) for V in Vs]
        SF, SF_err, _, cas = dipole_and_casimir(Vs, Nc, max_r=4)
        res = eval_all_ops_vectorized(Vs, As, Nc, tri_list, pair_list, stride=stride)

        print(f"\n=== Nc={Nc} (G={Ngrid}, rap={Nrap}, cfg={Ncfg}, stride={stride}, SF(2)={SF[1]:.4f}, SF(4)={SF[3]:.4f}, Cas(2)={cas[1]:.4f}) ===")
        s_qg, _, n_qg = normalized_svd_with_boot(res['lo_qg'], seed=1)
        s_qq, _, n_qq = normalized_svd_with_boot(res['lo_qq'], seed=2)
        s_gg, _, n_gg = normalized_svd_with_boot(res['lo_gg'], seed=3)
        print(f"  LO qA->qg (2):    s/s0={np.round(s_qg, 4)} (noise={n_qg:.4f})")
        print(f"  LO gA->qqbar (3): s/s0={np.round(s_qq, 4)} (noise={n_qq:.4f})")
        print(f"  LO gA->gg (10):   s/s0={np.round(s_gg, 4)} (noise={n_gg:.4f})")
        ch_err = None
        if Nc == 3:
            M = np.mean(res['lo_gg'], axis=0)
            ch = M[:, 0] - (M[:, 1] + M[:, 2] + M[:, 3] + M[:, 4] + M[:, 5] + M[:, 6]) / 3.0 + (M[:, 7] + M[:, 8]) / 3.0 + M[:, 9] / 9.0
            ch_err = float(np.max(np.abs(ch)))
            print(f"  SU(3) Cayley-Hamilton null resid = {ch_err:.2e}")

        # Sea-quark TMD sector + L2-norm connected non-factorization ratio
        s_sea, e_sea, n_sea = normalized_svd_with_boot(res['sea_ops'], seed=4)
        def l2_nf(arr_joint, arr_a, arr_b):
            mj = np.mean(arr_joint, axis=0)
            mp = np.mean(arr_a, axis=0) * np.mean(arr_b, axis=0)
            return float(np.linalg.norm(mj - mp) / np.linalg.norm(mj))
        nf1 = l2_nf(res['sea_ops'][:, :, 1], res['sea_D'], res['sea_QA'])
        nf2 = l2_nf(res['sea_ops'][:, :, 2], res['sea_D2'], res['sea_QB'])
        brng = np.random.default_rng(77 + Nc)
        b1, b2 = [], []
        for _ in range(80):
            idx = brng.integers(0, Ncfg, size=Ncfg)
            b1.append(l2_nf(res['sea_ops'][idx, :, 1], res['sea_D'][idx], res['sea_QA'][idx]))
            b2.append(l2_nf(res['sea_ops'][idx, :, 2], res['sea_D2'][idx], res['sea_QB'][idx]))
        e_nf1, e_nf2 = float(np.std(b1, ddof=1)), float(np.std(b2, ddof=1))
        print(f"  Sea-quark {{QB, D QA, |D|^2 QB}} s/s0={np.round(s_sea, 4)} (noise={n_sea:.4f})")
        print(f"  Non-fact L2 <D QA>:     {nf1:.4f}+-{e_nf1:.4f}  (N^2*val={Nc**2*nf1:.3f})")
        print(f"  Non-fact L2 <|D|^2 QB>: {nf2:.4f}+-{e_nf2:.4f}  (N^2*val={Nc**2*nf2:.3f})")

        # NLO qA->qg 2-pt vs 3-pt
        nlo = res['nlo_ops']
        s_l0, _, n_l0 = normalized_svd_with_boot(nlo[:, :, [0, 1]], seed=10)
        s_l2, _, n_l2 = normalized_svd_with_boot(nlo[:, :, [0, 1, 8, 9]], seed=11)
        s_l3, _, n_l3 = normalized_svd_with_boot(nlo[:, :, [0, 1, 2, 3, 4, 5, 6, 7]], seed=12)
        s_all, _, n_all = normalized_svd_with_boot(nlo, seed=13)
        Mn = np.mean(nlo, axis=0)
        Mlo = Mn[:, [0, 1]]
        proj_res = {}
        for nm, idx in [('G3_1', 2), ('G3_2', 3), ('O33_1', 4), ('O33_2', 5), ('ZqA_1', 6), ('ZqA_2', 7), ('Fin_AApM', 8), ('Fin_ApM', 9), ('Q3A', 10), ('Q3B', 11), ('ZqA_1fin', 12), ('ZqA_3', 13)]:
            v = Mn[:, idx]
            coef, *_ = np.linalg.lstsq(Mlo, v, rcond=None)
            proj_res[nm] = float(np.linalg.norm(v - Mlo @ coef) / np.maximum(np.linalg.norm(v), 1e-15))
        print(f"  NLO LO {{F1,F2}} (2):       s/s0={np.round(s_l0, 4)} (noise={n_l0:.4f})")
        print(f"  NLO +2pt fin (4):          s/s0={np.round(s_l2, 4)} (noise={n_l2:.4f})")
        print(f"  NLO +large-Nc 3pt (8):     s/s0={np.round(s_l3, 4)} (noise={n_l3:.4f})")
        print(f"  NLO ALL 14 (incl 1/N^2):   s/s0={np.round(s_all, 4)} (noise={n_all:.4f})")
        print("  Resid vs span(F1,F2):", {k: f"{v:.3f}" for k, v in proj_res.items()})

        Mint, r_vals = integrated_3pt_test(Vs, As, Nc, xi_val=0.35, stride=stride)
        s_int, _, n_int = normalized_svd_with_boot(Mint, seed=20)
        Mm = np.mean(Mint, axis=0)
        co, *_ = np.linalg.lstsq(Mm[:, :3], Mm[:, 3], rcond=None)
        res_o33 = float(np.linalg.norm(Mm[:, 3] - Mm[:, :3] @ co) / np.linalg.norm(Mm[:, 3]))
        print(f"  z'-int {{D,F1,F2,int O33_2}} (xi=0.35): s/s0={np.round(s_int, 4)} (noise={n_int:.4f}), resid={res_o33:.4f}")

        nc_summary[str(Nc)] = {
            'g2mu': float(g2mu), 'Ngrid': Ngrid, 'Nrap': Nrap, 'Ncfg': Ncfg, 'stride': stride,
            'SF_r2': float(SF[1]), 'SF_r4': float(SF[3]), 'cas_r2': float(cas[1]),
            's_qg': s_qg.tolist(), 'n_qg': n_qg, 's_qq': s_qq.tolist(), 'n_qq': n_qq,
            's_gg': s_gg.tolist(), 'n_gg': n_gg, 'su3_ch_err': ch_err,
            's_sea': s_sea.tolist(), 'n_sea': n_sea,
            'nf_DQ_l2': nf1, 'nf_DQ_err': e_nf1, 'nf_D2Q_l2': nf2, 'nf_D2Q_err': e_nf2,
            's_nlo_lo2': s_l0.tolist(), 'n_nlo_lo2': n_l0,
            's_nlo_2pt4': s_l2.tolist(), 'n_nlo_2pt4': n_l2,
            's_nlo_largeNc8': s_l3.tolist(), 'n_nlo_largeNc8': n_l3,
            's_nlo_all14': s_all.tolist(), 'n_nlo_all14': n_all,
            'proj_resid_onto_F1F2': proj_res,
            's_int_o33': s_int.tolist(), 'n_int_o33': n_int, 'resid_int_o33': res_o33,
        }
    out['nc_summary'] = nc_summary

    # 2) Hatta-Iancu-Itakura-McLerran gradient odderon check (Nc = 3)
    print("\n=== 2. GRADIENT ODDERON CHECK (Nc = 3): |D_{xx'}|^2 vs Re(D_{xx'}^2) ===")
    for label, odd_c, asym in [('Standard MV (C-even)', 0.0, 0.0), ('C-odd cubic + grad (odderon)', 0.8, 0.5)]:
        rng = np.random.default_rng(555)
        Vs_o = [mv_sample_fields(rng, 3, 16, 8, g2mu=1.0, m_ir=0.25, t_gens=t3, odd_coeff=odd_c, asym_amp=asym) for _ in range(120)]
        # Evaluate at fixed x=2 (nonzero gradient!) and x'=4 (r=2):
        dvals = np.array([
            np.mean(np.einsum('yij,yij->y', V[2, :], V[4, :].conj()) / 3.0)
            for V in Vs_o
        ])
        im_m = float(np.mean(dvals.imag))
        im_e = float(np.std(dvals.imag, ddof=1) / np.sqrt(len(dvals)))
        # Compute pointwise <|D|^2 - Re(D^2)> = 2 <(Im D)^2>
        pw_diff = []
        for V in Vs_o:
            d = np.einsum('yij,yij->y', V[2, :], V[4, :].conj()) / 3.0
            pw_diff.append(np.mean(np.abs(d) ** 2 - (d ** 2).real))
        pw_diff = np.array(pw_diff)
        print(f"  {label:30s}: <Im D>={im_m:+.5f}+-{im_e:.5f}, <|D|^2-Re(D^2)>={np.mean(pw_diff):+.5f}+-{np.std(pw_diff,ddof=1)/np.sqrt(len(pw_diff)):.5f}")
        out[f'odderon_{"even" if odd_c == 0 else "odd"}'] = {
            'im_D': im_m, 'im_D_err': im_e,
            'pw_diff_abs_sq': float(np.mean(pw_diff)),
            'pw_diff_err': float(np.std(pw_diff, ddof=1) / np.sqrt(len(pw_diff))),
        }

    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    os.makedirs(data_dir, exist_ok=True)
    with open(os.path.join(data_dir, 'mv_lattice_gram.json'), 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {os.path.join(data_dir, 'mv_lattice_gram.json')} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
