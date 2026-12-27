"""Single-tracer and multi-tracer Fisher matrix, exact triangle-bin geometry & multipole
covariance, greedy marginalization, theoretical-error covariance, and nonlinear GLS bias
validation for redshift-space P_ell + B_ell equilateral PNG inference.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numba import njit
from cosmo import Cosmology, PLANCK18
from eft_models import (
    EFTBinModel,
    coevolution_biases,
    _eval_B_tree_multipoles_single,
    _eval_B_tree_MT_multipoles_single,
    _eval_B_tree_MT_multipoles_batch,
    K_NL_REF,
)


@njit(cache=True)
def _exact_V123_keff_njit(k1_lo, k1_hi, k2_lo, k2_hi, k3_lo, k3_hi, u, w):
    q1 = 0.5 * (k1_hi - k1_lo) * u + 0.5 * (k1_hi + k1_lo)
    wq1 = 0.5 * (k1_hi - k1_lo) * w
    q2 = 0.5 * (k2_hi - k2_lo) * u + 0.5 * (k2_hi + k2_lo)
    wq2 = 0.5 * (k2_hi - k2_lo) * w
    V = 0.0
    m1 = 0.0
    m2 = 0.0
    m3 = 0.0
    for i in range(len(u)):
        qi1 = q1[i]
        wi1 = wq1[i] * qi1
        for j in range(len(u)):
            qi2 = q2[j]
            a = abs(qi1 - qi2)
            if k3_lo > a:
                a = k3_lo
            b = qi1 + qi2
            if k3_hi < b:
                b = k3_hi
            if b <= a:
                continue
            w12 = wi1 * wq2[j] * qi2
            dV = 0.5 * (b * b - a * a)
            d3 = (b * b * b - a * a * a) / 3.0
            V += w12 * dV
            m1 += w12 * qi1 * dV
            m2 += w12 * qi2 * dV
            m3 += w12 * d3
    if V <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    return 8.0 * np.pi * np.pi * V, m1 / V, m2 / V, m3 / V


@njit(cache=True)
def _make_triangles_njit(edges, centers, include_boundary, include_open, use_keff, u, w):
    nb = len(centers)
    max_n = nb * (nb + 1) * (nb + 2) // 6
    tris = np.empty((max_n, 3))
    V123 = np.empty(max_n)
    s123 = np.empty(max_n, dtype=np.int64)
    idxs = np.empty((max_n, 3), dtype=np.int64)
    cnt = 0
    for i in range(nb):
        for j in range(i + 1):
            for l in range(j + 1):
                c1, c2, c3 = centers[i], centers[j], centers[l]
                if not include_boundary and c1 > c2 + c3 + 1e-12:
                    continue
                if include_boundary and edges[i] > edges[j + 1] + edges[l + 1] - 1e-12:
                    continue
                if (not include_open) and c1 > c2 + c3 + 1e-9:
                    continue
                v, ke1, ke2, ke3 = _exact_V123_keff_njit(
                    edges[i], edges[i + 1], edges[j], edges[j + 1], edges[l], edges[l + 1], u, w
                )
                if v <= 0.0:
                    continue
                if i == j and j == l:
                    s = 6
                elif i == j or j == l or i == l:
                    s = 2
                else:
                    s = 1
                if use_keff:
                    tris[cnt, 0] = ke1
                    tris[cnt, 1] = ke2
                    tris[cnt, 2] = ke3
                else:
                    tris[cnt, 0] = c1
                    tris[cnt, 1] = c2
                    tris[cnt, 2] = c3
                V123[cnt] = v
                s123[cnt] = s
                idxs[cnt, 0] = i
                idxs[cnt, 1] = j
                idxs[cnt, 2] = l
                cnt += 1
    return tris[:cnt], V123[:cnt], s123[:cnt], idxs[:cnt]


@njit(cache=True)
def _build_cov_B_blocks_njit(
    tris, idxs, V123, Pnw_tri, Pw_tri, muB, wmuB, phiB, wphiB,
    Sig2, dSig2, f, b1, nbar, P_shot, V, B_ells_arr
):
    n_tri = len(tris)
    nBl = len(B_ells_arr)
    nmu = len(muB)
    nph = len(phiB)
    cov = np.zeros((n_tri, nBl, nBl))
    inv_n = (1.0 + P_shot) / nbar
    pref0 = (2.0 * np.pi) ** 6 / V
    all_p = np.array([[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]], dtype=np.int64)
    for it in range(n_tri):
        k1, k2, k3 = tris[it, 0], tris[it, 1], tris[it, 2]
        c12 = (k3 * k3 - k1 * k1 - k2 * k2) / (2.0 * k1 * k2)
        if c12 > 1.0:
            c12 = 1.0
        elif c12 < -1.0:
            c12 = -1.0
        s12 = np.sqrt(max(0.0, 1.0 - c12 * c12))
        i0, i1, i2 = idxs[it, 0], idxs[it, 1], idxs[it, 2]
        p_act = np.empty((6, 3), dtype=np.int64)
        np_act = 0
        for ip in range(6):
            q0, q1, q2 = all_p[ip, 0], all_p[ip, 1], all_p[ip, 2]
            v0 = i0 if q0 == 0 else (i1 if q0 == 1 else i2)
            v1 = i0 if q1 == 0 else (i1 if q1 == 1 else i2)
            v2 = i0 if q2 == 0 else (i1 if q2 == 1 else i2)
            if v0 == i0 and v1 == i1 and v2 == i2:
                p_act[np_act, 0] = q0
                p_act[np_act, 1] = q1
                p_act[np_act, 2] = q2
                np_act += 1
        pref = pref0 / V123[it]
        pnw1, pnw2, pnw3 = Pnw_tri[it, 0], Pnw_tri[it, 1], Pnw_tri[it, 2]
        pw1, pw2, pw3 = Pw_tri[it, 0], Pw_tri[it, 1], Pw_tri[it, 2]
        for im in range(nmu):
            mu1 = muB[im]
            sm1 = np.sqrt(max(0.0, 1.0 - mu1 * mu1))
            wm = 0.5 * wmuB[im]
            for iph in range(nph):
                ph = phiB[iph]
                w = wm * wphiB[iph] / (2.0 * np.pi)
                mu2 = c12 * mu1 - s12 * np.cos(ph) * sm1
                mu3 = -(k1 * mu1 + k2 * mu2) / k3
                m1_2, m2_2, m3_2 = mu1 * mu1, mu2 * mu2, mu3 * mu3
                st1 = Sig2 * (1.0 + f * m1_2 * (2.0 + f)) + dSig2 * f * f * m1_2 * (m1_2 - 1.0)
                st2 = Sig2 * (1.0 + f * m2_2 * (2.0 + f)) + dSig2 * f * f * m2_2 * (m2_2 - 1.0)
                st3 = Sig2 * (1.0 + f * m3_2 * (2.0 + f)) + dSig2 * f * f * m3_2 * (m3_2 - 1.0)
                x1, x2, x3 = k1 * k1 * st1, k2 * k2 * st2, k3 * k3 * st3
                P1 = (b1 + f * m1_2) ** 2 * (pnw1 + np.exp(-x1) * (1.0 + x1) * pw1) + inv_n
                P2 = (b1 + f * m2_2) ** 2 * (pnw2 + np.exp(-x2) * (1.0 + x2) * pw2) + inv_n
                P3 = (b1 + f * m3_2) ** 2 * (pnw3 + np.exp(-x3) * (1.0 + x3) * pw3) + inv_n
                PPP = w * P1 * P2 * P3
                for bi in range(nBl):
                    li = B_ells_arr[bi]
                    Li = 1.0 if li == 0 else (0.5 * (3.0 * m1_2 - 1.0) if li == 2 else 0.125 * (35.0 * m1_2 * m1_2 - 30.0 * m1_2 + 3.0))
                    for bj in range(nBl):
                        lj = B_ells_arr[bj]
                        Lj_sum = 0.0
                        for ipa in range(np_act):
                            idx_p = p_act[ipa, 0]
                            mp = mu1 if idx_p == 0 else (mu2 if idx_p == 1 else mu3)
                            mp2 = mp * mp
                            Lp = 1.0 if lj == 0 else (0.5 * (3.0 * mp2 - 1.0) if lj == 2 else 0.125 * (35.0 * mp2 * mp2 - 30.0 * mp2 + 3.0))
                            Lj_sum += Lp
                        cov[it, bi, bj] += pref * (2 * li + 1) * (2 * lj + 1) * Li * Lj_sum * PPP
    return cov


@njit(cache=True)
def _build_cov_B_MT_blocks_njit(
    tris, idxs, V123, Pnw_tri, Pw_tri, muB, wmuB, phiB, wphiB,
    Sig2, dSig2, f, b1_t, nbar_t, V, b_ch_arr, B_ells_arr
):
    n_tri = len(tris)
    nCh = len(b_ch_arr)
    nBl = len(B_ells_arr)
    nBc = nCh * nBl
    nmu = len(muB)
    nph = len(phiB)
    cov_all = np.zeros((n_tri, nBc, nBc))
    pref0 = (2.0 * np.pi) ** 6 / V
    all_p = np.array([[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]], dtype=np.int64)
    inv_nb0 = 1.0 / nbar_t[0]
    inv_nb1 = 1.0 / nbar_t[1]
    for it in range(n_tri):
        k1, k2, k3 = tris[it, 0], tris[it, 1], tris[it, 2]
        c12 = (k3 * k3 - k1 * k1 - k2 * k2) / (2.0 * k1 * k2)
        if c12 > 1.0:
            c12 = 1.0
        elif c12 < -1.0:
            c12 = -1.0
        s12 = np.sqrt(max(0.0, 1.0 - c12 * c12))
        i0, i1, i2 = idxs[it, 0], idxs[it, 1], idxs[it, 2]
        p_act = np.empty((6, 3), dtype=np.int64)
        np_act = 0
        for ip in range(6):
            q0, q1, q2 = all_p[ip, 0], all_p[ip, 1], all_p[ip, 2]
            v0 = i0 if q0 == 0 else (i1 if q0 == 1 else i2)
            v1 = i0 if q1 == 0 else (i1 if q1 == 1 else i2)
            v2 = i0 if q2 == 0 else (i1 if q2 == 1 else i2)
            if v0 == i0 and v1 == i1 and v2 == i2:
                p_act[np_act, 0] = q0
                p_act[np_act, 1] = q1
                p_act[np_act, 2] = q2
                np_act += 1
        pref = pref0 / V123[it]
        pnw1, pnw2, pnw3 = Pnw_tri[it, 0], Pnw_tri[it, 1], Pnw_tri[it, 2]
        pw1, pw2, pw3 = Pw_tri[it, 0], Pw_tri[it, 1], Pw_tri[it, 2]
        Pt = np.empty((3, 2, 2))
        for im in range(nmu):
            mu1 = muB[im]
            sm1 = np.sqrt(max(0.0, 1.0 - mu1 * mu1))
            wm = 0.5 * wmuB[im]
            for iph in range(nph):
                ph = phiB[iph]
                w = wm * wphiB[iph] / (2.0 * np.pi)
                mu2 = c12 * mu1 - s12 * np.cos(ph) * sm1
                mu3 = -(k1 * mu1 + k2 * mu2) / k3
                m1_2, m2_2, m3_2 = mu1 * mu1, mu2 * mu2, mu3 * mu3
                st1 = Sig2 * (1.0 + f * m1_2 * (2.0 + f)) + dSig2 * f * f * m1_2 * (m1_2 - 1.0)
                st2 = Sig2 * (1.0 + f * m2_2 * (2.0 + f)) + dSig2 * f * f * m2_2 * (m2_2 - 1.0)
                st3 = Sig2 * (1.0 + f * m3_2 * (2.0 + f)) + dSig2 * f * f * m3_2 * (m3_2 - 1.0)
                x1, x2, x3 = k1 * k1 * st1, k2 * k2 * st2, k3 * k3 * st3
                Pir1 = pnw1 + np.exp(-x1) * (1.0 + x1) * pw1
                Pir2 = pnw2 + np.exp(-x2) * (1.0 + x2) * pw2
                Pir3 = pnw3 + np.exp(-x3) * (1.0 + x3) * pw3
                z10, z11 = b1_t[0] + f * m1_2, b1_t[1] + f * m1_2
                z20, z21 = b1_t[0] + f * m2_2, b1_t[1] + f * m2_2
                z30, z31 = b1_t[0] + f * m3_2, b1_t[1] + f * m3_2
                Pt[0, 0, 0] = z10 * z10 * Pir1 + inv_nb0
                Pt[0, 0, 1] = z10 * z11 * Pir1
                Pt[0, 1, 0] = Pt[0, 0, 1]
                Pt[0, 1, 1] = z11 * z11 * Pir1 + inv_nb1
                Pt[1, 0, 0] = z20 * z20 * Pir2 + inv_nb0
                Pt[1, 0, 1] = z20 * z21 * Pir2
                Pt[1, 1, 0] = Pt[1, 0, 1]
                Pt[1, 1, 1] = z21 * z21 * Pir2 + inv_nb1
                Pt[2, 0, 0] = z30 * z30 * Pir3 + inv_nb0
                Pt[2, 0, 1] = z30 * z31 * Pir3
                Pt[2, 1, 0] = Pt[2, 0, 1]
                Pt[2, 1, 1] = z31 * z31 * Pir3 + inv_nb1

                for i1c in range(nCh):
                    t10, t11, t12 = b_ch_arr[i1c, 0], b_ch_arr[i1c, 1], b_ch_arr[i1c, 2]
                    for l1i in range(nBl):
                        r = i1c * nBl + l1i
                        l1 = B_ells_arr[l1i]
                        L1 = 1.0 if l1 == 0 else (0.5 * (3.0 * m1_2 - 1.0) if l1 == 2 else 0.125 * (35.0 * m1_2 * m1_2 - 30.0 * m1_2 + 3.0))
                        for i2c in range(nCh):
                            t20, t21, t22 = b_ch_arr[i2c, 0], b_ch_arr[i2c, 1], b_ch_arr[i2c, 2]
                            for l2i in range(nBl):
                                co = i2c * nBl + l2i
                                if co < r:
                                    continue
                                l2 = B_ells_arr[l2i]
                                acc = 0.0
                                for ipa in range(np_act):
                                    p0, p1, p2 = p_act[ipa, 0], p_act[ipa, 1], p_act[ipa, 2]
                                    mp = mu1 if p0 == 0 else (mu2 if p0 == 1 else mu3)
                                    mp2 = mp * mp
                                    Lp = 1.0 if l2 == 0 else (0.5 * (3.0 * mp2 - 1.0) if l2 == 2 else 0.125 * (35.0 * mp2 * mp2 - 30.0 * mp2 + 3.0))
                                    c20 = t20 if p0 == 0 else (t21 if p0 == 1 else t22)
                                    c21 = t20 if p1 == 0 else (t21 if p1 == 1 else t22)
                                    c22 = t20 if p2 == 0 else (t21 if p2 == 1 else t22)
                                    acc += Lp * Pt[0, t10, c20] * Pt[1, t11, c21] * Pt[2, t12, c22]
                                cov_all[it, r, co] += pref * (2 * l1 + 1) * (2 * l2 + 1) * w * L1 * acc
        for r in range(nBc):
            for co in range(r + 1, nBc):
                cov_all[it, co, r] = cov_all[it, r, co]
    return cov_all


def make_k_bins(k_min, k_max, dk):
    """Return bin centers and edges spanning [k_min, k_max] exactly (last bin clipped to k_max if non-integer)."""
    n = int(np.ceil((k_max - k_min) / dk - 1e-9))
    n = max(n, 0)
    edges = k_min + dk * np.arange(n + 1, dtype=float)
    if n > 0:
        edges[-1] = float(k_max)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return centers, edges


def exact_V123(k1_lo, k1_hi, k2_lo, k2_hi, k3_lo, k3_hi, n_q=10):
    """Exact triangle-bin phase-space volume:
    V_123 = int_{B1} d^3q1 int_{B2} d^3q2 int_{B3} d^3q3 delta_D(q1+q2+q3)
          = 4 pi^2 int_{B1} q1 dq1 int_{B2} q2 dq2 max(0, b^2 - a^2)
    where a = max(|q1-q2|, k3_lo), b = min(q1+q2, k3_hi).
    Exact for interior, isosceles, equilateral, and folded/boundary bins!
    """
    u, w = leggauss(n_q)
    q1 = 0.5 * (k1_hi - k1_lo) * u + 0.5 * (k1_hi + k1_lo)
    wq1 = 0.5 * (k1_hi - k1_lo) * w
    q2 = 0.5 * (k2_hi - k2_lo) * u + 0.5 * (k2_hi + k2_lo)
    wq2 = 0.5 * (k2_hi - k2_lo) * w
    Q1 = q1[:, None]
    Q2 = q2[None, :]
    a = np.maximum(np.abs(Q1 - Q2), k3_lo)
    b = np.minimum(Q1 + Q2, k3_hi)
    inner = np.maximum(0.0, b * b - a * a)
    val = np.sum((wq1 * q1)[:, None] * (wq2 * q2)[None, :] * inner)
    return float(4.0 * np.pi**2 * val)


def make_triangles(k_min, k_max, dk, include_boundary=True, n_q=10, include_open=False, use_keff=False):
    """Generate ordered triangle bins (k1 >= k2 >= k3) with exact V123 and symmetry factor s123.
    Default (include_open=False, use_keff=False): center-closed bins (c1 <= c2+c3) evaluated at bin centers.
    If include_open=True and use_keff=True: includes all bins with V123 > 0 (conserving 100% of phase-space
    volume) and evaluates each bin at its exact volume-weighted triangle centroid (k1_eff, k2_eff, k3_eff).
    """
    centers, edges = make_k_bins(k_min, k_max, dk)
    if len(centers) == 0:
        return (
            np.zeros((0, 3), dtype=float),
            np.zeros(0, dtype=float),
            np.zeros(0, dtype=int),
            np.zeros((0, 3), dtype=int),
            centers,
            edges,
        )
    u, w = leggauss(n_q)
    tris, V123s, s123s, idxs = _make_triangles_njit(edges, centers, bool(include_boundary), bool(include_open), bool(use_keff), u, w)
    return tris, V123s, s123s, idxs, centers, edges


def default_bin_params(bin_cfg, cosmo, b_psi_mode="zero"):
    """Build fiducial parameter dict for one redshift bin."""
    b1 = bin_cfg["b1"]
    co = coevolution_biases(b1)
    b_psi = 0.0
    if b_psi_mode == "field_level":
        b_psi = float(cosmo.b_psi_field_level(b1))
    elif b_psi_mode == "pbs_R3":
        b_psi = float(cosmo.b_psi_pbs(b1, 3.0, z=bin_cfg["z"]))
    # Note: fiducial counterterms scaled sensibly (set to 0 or mild FoG-like c1/c2)
    return dict(
        b1=float(b1),
        b2=co["b2"],
        bG2=co["bG2"],
        bGam3=co["bGam3"],
        b_psi=b_psi,
        b_grad=0.0,
        e1=0.0,
        c1=0.0,
        c2=0.0,
        c4=0.0,
        c_tilde=0.0,
        P_shot=0.0,
        B_shot=1.0,
        A_shot=1.0,
        a0=0.0,
        a2=0.0,
        a1_st=0.0,
        a6_st=0.0,
        nbar=float(bin_cfg["nbar"]),
        fNL_eq=0.0,
        fNL_or=0.0,
    )


def default_priors(b1, z, preset="conservative", cosmo=None):
    """Gaussian prior std deviations (np.inf means flat/uninformative) for EFT nuisance params.
    Presets:
      - 'flat': all uninformative (tests degeneracy limits)
      - 'conservative': wide EFT priors modeled after arXiv:2512.04266 / arXiv:2211.14899
      - 'sbp': simulation-based-like tightened priors on quadratic/cubic bias + counterterms
      - 'sbp_bpsi': SBP + field-level b_psi(b1) prior (sigma=50 from arXiv:2511.14677 scatter)
      - 'tight_quad': tight quadratic bias (sigma(b2, bG2)=0.1) + conservative counterterms
      - 'fixed_bias': all bias & counterterms fixed (idealized cosmic-variance limit)
    """
    sig = dict(
        b1=np.inf, b2=np.inf, bG2=np.inf, bGam3=np.inf, b_psi=np.inf,
        b_grad=np.inf, e1=np.inf, c1=np.inf, c2=np.inf, c4=np.inf, c_tilde=np.inf,
        P_shot=np.inf, B_shot=np.inf, A_shot=np.inf,
        a0=np.inf, a2=np.inf, a1_st=np.inf, a6_st=np.inf,
    )
    if preset == "flat":
        return sig
    if preset == "conservative":
        # Consistent with arXiv:2512.04266 (b_psi~N(0,5^2) noted separately; here use N(0,5^2) OR compare!)
        # Actually set broad physically motivated EFT priors (in (Mpc/h)^2 for ctr)
        sig.update(
            b1=np.inf, b2=2.0, bG2=2.0, bGam3=2.0, b_psi=5.0,
            b_grad=30.0, e1=30.0, c1=30.0, c2=30.0, c4=30.0, c_tilde=500.0,
            P_shot=1.0, B_shot=1.0, A_shot=1.0,
            a0=2.0, a2=2.0, a1_st=2.0, a6_st=2.0,
        )
    elif preset == "conservative_bpsi_wide":
        # Same as conservative, but relaxing b_psi to match arXiv:2511.14677 magnitude!
        sig.update(
            b1=np.inf, b2=2.0, bG2=2.0, bGam3=2.0, b_psi=1000.0,
            b_grad=30.0, e1=30.0, c1=30.0, c2=30.0, c4=30.0, c_tilde=500.0,
            P_shot=1.0, B_shot=1.0, A_shot=1.0,
            a0=2.0, a2=2.0, a1_st=2.0, a6_st=2.0,
        )
    elif preset == "sbp":
        sig.update(
            b1=np.inf, b2=0.35, bG2=0.25, bGam3=0.40, b_psi=50.0,
            b_grad=5.0, e1=5.0, c1=10.0, c2=10.0, c4=15.0, c_tilde=200.0,
            P_shot=0.3, B_shot=0.3, A_shot=0.3,
            a0=1.0, a2=1.0, a1_st=1.0, a6_st=1.0,
        )
    elif preset == "tight_quad":
        sig.update(
            b1=np.inf, b2=0.10, bG2=0.10, bGam3=0.15, b_psi=20.0,
            b_grad=30.0, e1=30.0, c1=30.0, c2=30.0, c4=30.0, c_tilde=500.0,
            P_shot=1.0, B_shot=1.0, A_shot=1.0,
            a0=2.0, a2=2.0, a1_st=2.0, a6_st=2.0,
        )
    elif preset == "tight_all_bias":
        sig.update(
            b1=0.05, b2=0.05, bG2=0.05, bGam3=0.05, b_psi=10.0,
            b_grad=2.0, e1=2.0, c1=5.0, c2=5.0, c4=5.0, c_tilde=100.0,
            P_shot=0.1, B_shot=0.1, A_shot=0.1,
            a0=0.5, a2=0.5, a1_st=0.5, a6_st=0.5,
        )
    elif preset == "fixed_bias":
        for k in sig:
            sig[k] = 1e-12
    else:
        raise ValueError(f"Unknown prior preset: {preset}")
    return sig


def legendre(ell, mu):
    if ell == 0:
        return np.ones_like(mu)
    if ell == 2:
        return 0.5 * (3.0 * mu**2 - 1.0)
    if ell == 4:
        return 0.125 * (35.0 * mu**4 - 30.0 * mu**2 + 3.0)
    raise ValueError(ell)


def stabilizer_perms(idx3):
    """Return permutations (as tuples of 3 ints) preserving the bin index triple (i,j,l)."""
    i, j, l = int(idx3[0]), int(idx3[1]), int(idx3[2])
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    arr = (i, j, l)
    return [p for p in perms if (arr[p[0]], arr[p[1]], arr[p[2]]) == arr]


def build_bin_fisher(
    cosmo, bin_cfg,
    k_max_P=0.20, k_max_B=0.11, dk_P=0.005, dk_B=0.01,
    P_ells=(0, 2, 4), B_ells=(0,),
    include_fNL_or=False,
    vary_cosmo=False,
    b_psi_mode="zero",
    prior_preset="conservative",
    custom_priors=None,
    ir_mode=0,
    n_mu_P=12, n_mu_B=10, n_phi_B=6,
    n_lp=48, n_ct=14, n_phi_loop=8,
    include_B_cov_NG=False,
    theory_err_B_rel=None,
    precomputed=None,
    override_params=None,
    include_open=False,
    use_keff=False,
):
    """Build exact data vector, covariance matrix, Jacobian, and Fisher matrix for one redshift bin.
    Returns dict with keys: param_names, F_data, F_prior, F_tot, data_P, data_B, cov_P, cov_B, J_P, J_B, tris, ...
    """
    z = bin_cfg["z"]
    V = bin_cfg["V"]
    k_min_P = bin_cfg["k_min"]
    k_min_B = max(0.01, bin_cfg["k_min"])

    model = EFTBinModel(cosmo, z, n_lp=n_lp, n_ct=n_ct, n_phi=n_phi_loop)
    params = default_bin_params(bin_cfg, cosmo, b_psi_mode=b_psi_mode)
    if override_params:
        params.update(override_params)

    # Power spectrum setup
    kP, edgesP = make_k_bins(k_min_P, k_max_P, dk_P)
    nkP = len(kP)
    muP, wmuP = leggauss(n_mu_P)
    # Use half-interval [0, 1] for even P(k, mu)
    muP_01 = 0.5 * (muP + 1.0)
    wmuP_01 = 0.5 * wmuP

    # Bispectrum setup
    if len(B_ells) > 0 and k_max_B >= k_min_B + dk_B:
        tris, V123, s123, idxs, kB_c, kB_e = make_triangles(
            k_min_B, k_max_B, dk_B, include_open=include_open, use_keff=use_keff
        )
    else:
        tris = np.zeros((0, 3))
        V123 = np.zeros(0)
        s123 = np.zeros(0, dtype=int)
        idxs = np.zeros((0, 3), dtype=int)
    n_tri = len(tris)

    muB, wmuB = leggauss(n_mu_B)
    phiB = np.linspace(0.0, 2.0 * np.pi, n_phi_B, endpoint=False)
    wphiB = np.full(n_phi_B, 2.0 * np.pi / n_phi_B)
    if n_tri > 0:
        Pnw_tri = cosmo.P_nw(tris, z)
        Pw_tri = cosmo.P_w(tris, z)
        M_tri = cosmo.M(tris, z)
        tri_cache = (Pnw_tri, Pw_tri, M_tri)
    else:
        Pnw_tri = Pw_tri = M_tri = np.zeros((0, 3))
        tri_cache = None

    if precomputed is not None:
        P22_b, P13_b, I12_b = precomputed
    else:
        P22_b, P13_b, I12_b = model.precompute_P_loops(kP, muP_01, shape="equil")

    def eval_P_ells_vec(pars, P22=P22_b, P13=P13_b, I12=I12_b, mod=model, k_arr=kP):
        Pg = mod.eval_P_grid(k_arr, muP_01, P22, P13, I12, pars, ir_mode=ir_mode)
        vec = []
        for ell in P_ells:
            L = legendre(ell, muP_01)
            P_l = (2 * ell + 1) * (Pg @ (wmuP_01 * L))
            vec.append(P_l)
        return np.concatenate(vec), Pg

    def eval_B_ells_vec(pars, mod=model, tc=tri_cache):
        if n_tri == 0:
            return np.zeros(0)
        B0, B2, B4 = mod.eval_B_multipoles(tris, muB, wmuB, phiB, wphiB, pars, ir_mode=ir_mode, tri_cache=tc)
        mp = {0: B0, 2: B2, 4: B4}
        return np.concatenate([mp[ell] for ell in B_ells])

    dP0, Pg0 = eval_P_ells_vec(params)
    dB0 = eval_B_ells_vec(params)

    # Exact Gaussian covariance for P_ell (block diagonal in k bin)
    nPl = len(P_ells)
    N_k = V * (4.0 * np.pi / 3.0) * (edgesP[1:]**3 - edgesP[:-1]**3) / (2.0 * np.pi)**3
    cov_P_blocks = np.zeros((nkP, nPl, nPl))
    for i, li in enumerate(P_ells):
        Li = legendre(li, muP_01)
        for j, lj in enumerate(P_ells):
            Lj = legendre(lj, muP_01)
            integ = (Pg0**2) @ (wmuP_01 * Li * Lj)
            cov_P_blocks[:, i, j] = 2.0 * (2 * li + 1) * (2 * lj + 1) * integ / N_k
    # Invert each k-bin block for exact precision matrix
    invcov_P_blocks = np.linalg.inv(cov_P_blocks)

    # Exact Gaussian covariance for B_ell (block diagonal in triangle bin, with exact stabilizer sum!)
    nBl = len(B_ells)
    if n_tri > 0:
        B_ells_arr = np.array(B_ells, dtype=np.int64)
        cov_B_blocks = _build_cov_B_blocks_njit(
            tris, idxs.astype(np.int64), V123, Pnw_tri, Pw_tri, muB, wmuB, phiB, wphiB,
            model.Sig2, model.dSig2, model.f, params["b1"], params["nbar"], params["P_shot"], V, B_ells_arr
        )

        # Optional rough non-Gaussian diagonal inflation check (Chan & Blot 2017 scaling: 1 + c * (k/k_NL)^2)
        if include_B_cov_NG:
            kNL = cosmo.k_NL(z)
            for it in range(n_tri):
                k1, k2, k3 = tris[it]
                # Empirical diagonal NG covariance inflation from B*B/P*P*P ~ N_T_eff:
                # Recall Var_NG / Var_G ~ 1 + sum (B_tree(k1,k2,k3)^2 / (V * ...)) ~ 1 + 0.5*(k_t/k_NL)^3
                # Actually exact Chan & Blot (2017) leading PP*T / B^2 term scales roughly as (P_NL(k_i)/P_tot(k_i))^3 * (k/kNL)^2!
                f_ng = 1.0 + 1.5 * ((k1 + k2 + k3) / (3.0 * kNL))**2.5
                # Only apply to cosmic-variance dominated modes (weight by (S/(S+N))^2)
                sn1 = (params["nbar"] * params["b1"]**2 * cosmo.P_lin(k1, z))
                w_cv = (sn1 / (1.0 + sn1))**2
                cov_B_blocks[it] *= (1.0 + w_cv * (f_ng - 1.0))

        # Optional theoretical-error diagonal term (Baldauf et al. 2016)
        if theory_err_B_rel is not None:
            for it in range(n_tri):
                e_th = theory_err_B_rel[it]
                cov_B_blocks[it, 0, 0] += e_th**2

        invcov_B_blocks = np.linalg.inv(cov_B_blocks)
    else:
        cov_B_blocks = np.zeros((0, nBl, nBl))
        invcov_B_blocks = np.zeros((0, nBl, nBl))

    # Parameter list
    param_names = ["fNL_eq"]
    if include_fNL_or:
        param_names.append("fNL_or")
    nuis_names = [
        "b1", "b2", "bG2", "bGam3", "b_psi",
        "b_grad", "e1", "c1", "c2", "c4", "c_tilde",
        "P_shot", "B_shot", "A_shot", "a0", "a2", "a1_st", "a6_st",
    ]
    param_names.extend(nuis_names)
    cosmo_names = ["h", "omega_c", "omega_b", "ln10As", "n_s"] if vary_cosmo else []
    param_names.extend(cosmo_names)

    n_par = len(param_names)
    J_P = np.zeros((n_par, len(dP0)))
    J_B = np.zeros((n_par, len(dB0)))

    # Finite-difference step sizes (exact linearity for fNL, shot, ctr; central diff for b1, b2, bG2)
    steps = dict(
        fNL_eq=10.0, fNL_or=10.0,
        b1=1e-3, b2=1e-3, bG2=1e-3, bGam3=1e-3, b_psi=1.0,
        b_grad=0.5, e1=0.5, c1=0.5, c2=0.5, c4=0.5, c_tilde=5.0,
        P_shot=0.05, B_shot=0.05, A_shot=0.05, a0=0.1, a2=0.1, a1_st=0.1, a6_st=0.1,
        h=0.003, omega_c=0.001, omega_b=0.0002, ln10As=0.01, n_s=0.005,
    )

    # Nuisance + PNG derivatives (skip strictly absent params in P or B for speed!)
    p_absent = {"fNL_or", "B_shot", "A_shot", "a1_st", "a6_st"}
    b_absent = {"bGam3", "c_tilde", "a0", "a2"}
    for ip, pname in enumerate(param_names):
        if pname in cosmo_names:
            continue
        dp = steps[pname]
        p_plus = dict(params); p_plus[pname] += dp
        p_minus = dict(params); p_minus[pname] -= dp
        if pname not in p_absent:
            dPp, _ = eval_P_ells_vec(p_plus)
            dPm, _ = eval_P_ells_vec(p_minus)
            J_P[ip] = (dPp - dPm) / (2.0 * dp)
        if n_tri > 0 and pname not in b_absent:
            dBp = eval_B_ells_vec(p_plus)
            dBm = eval_B_ells_vec(p_minus)
            J_B[ip] = (dBp - dBm) / (2.0 * dp)

    # Cosmological derivatives (with exact AP distortion!)
    if vary_cosmo:
        H_fid = cosmo.H(z)
        DA_fid = cosmo.D_A_comoving(z)
        base_c = dict(h=cosmo.h, omega_b=cosmo.omega_b, omega_c=cosmo.omega_c,
                      ln10As=cosmo.ln10As, n_s=cosmo.n_s)
        for pname in cosmo_names:
            ip = param_names.index(pname)
            dp = steps[pname]
            vecs_P, vecs_B = [], []
            for sgn in (+1.0, -1.0):
                cc = dict(base_c); cc[pname] += sgn * dp
                cm = Cosmology(**cc)
                a_par = H_fid / cm.H(z)
                a_perp = cm.D_A_comoving(z) / DA_fid
                # AP mapping on P(k, mu):
                # k_true = k_obs * sqrt((mu/a_par)^2 + (1-mu^2)/a_perp^2)
                # mu_true = (mu/a_par) / sqrt(...)
                F_ap = a_par / a_perp
                fac = np.sqrt(1.0 + muP_01**2 * (1.0 / F_ap**2 - 1.0))
                k_true = (kP[:, None] / a_perp) * fac[None, :]
                mu_true = (muP_01 / F_ap) / fac
                # Fast accurate 1-loop recompute on same kP (skip unused I12_c since fNL_eq=0 at fiducial!)
                mod_c = EFTBinModel(cm, z, n_lp=28, n_ct=10, n_phi=6)
                from eft_models import _compute_P22_P13_basis
                P22_c, P13_c = _compute_P22_P13_basis(
                    kP, mu_true, mod_c.lp_nodes, mod_c.w_lp, mod_c.ct_nodes, mod_c.w_ct,
                    mod_c.phi_nodes, mod_c.w_phi, mod_c.lk_tab, mod_c.lP_tab, mod_c.f
                )
                Pir_c = cm.P_IR(k_true, mu_true[None, :], z=z, angle_avg=False, loop_comp=True)
                Z1_c = params["b1"] + mod_c.f * mu_true[None, :]**2
                v = np.array([params["b1"], params["b2"], params["bG2"], 1.0])
                pw = np.array([v[0]**2, v[0]*v[1], v[0]*v[2], v[0]*v[3], v[1]**2, v[1]*v[2], v[1]*v[3], v[2]**2, v[2]*v[3], v[3]**2])
                v13 = np.array([params["b1"], params["b2"], params["bG2"], params["bGam3"], 1.0])
                p22_c = np.tensordot(P22_c, pw, axes=([2], [0]))
                p13_c = Z1_c * np.tensordot(P13_c, v13, axes=([2], [0]))
                Pg_c = (Z1_c**2 * Pir_c + p22_c + p13_c + (1.0 / params["nbar"])) / (a_par * a_perp**2)
                vp = []
                for ell in P_ells:
                    vp.append((2 * ell + 1) * (Pg_c @ (wmuP_01 * legendre(ell, muP_01))))
                vecs_P.append(np.concatenate(vp))

                # Isotropic AP scaling on B_ell (alpha_v = (a_par a_perp^2)^(1/3)); full anisotropic AP on P_ell above.
                if n_tri > 0:
                    a_iso = (a_par * a_perp**2) ** (1.0 / 3.0)
                    tris_s = tris / a_iso
                    B0c, B2c, B4c = mod_c.eval_B_multipoles(tris_s, muB, wmuB, phiB, wphiB, params, ir_mode=ir_mode)
                    mp_c = {0: B0c, 2: B2c, 4: B4c}
                    vecs_B.append(np.concatenate([mp_c[ell] for ell in B_ells]) / (a_par * a_perp**2)**2)
            J_P[ip] = (vecs_P[0] - vecs_P[1]) / (2.0 * dp)
            if n_tri > 0:
                J_B[ip] = (vecs_B[0] - vecs_B[1]) / (2.0 * dp)

    # Assemble Fisher matrices F_P and F_B
    def quad_form_blocks(J, invcov_blocks, n_blk, n_ell):
        # J has shape (n_par, n_ell * n_blk) ordered as [ell0_all_k, ell1_all_k, ...]
        F = np.zeros((n_par, n_par))
        if n_blk == 0:
            return F
        J_r = J.reshape(n_par, n_ell, n_blk).transpose(2, 0, 1)  # (n_blk, n_par, n_ell)
        # C^-1 J_r: (n_blk, n_par, n_ell)
        CJ = np.einsum("bij,bpj->bpi", invcov_blocks, J_r)
        F = np.einsum("bpi,bqi->pq", J_r, CJ)
        return 0.5 * (F + F.T)

    F_P = quad_form_blocks(J_P, invcov_P_blocks, nkP, nPl)
    F_B = quad_form_blocks(J_B, invcov_B_blocks, n_tri, nBl)
    F_data = F_P + F_B

    # Priors
    pr_map = default_priors(params["b1"], z, preset=prior_preset, cosmo=cosmo)
    if custom_priors:
        pr_map.update(custom_priors)
    F_prior = np.zeros((n_par, n_par))
    for ip, pname in enumerate(param_names):
        if pname in pr_map and np.isfinite(pr_map[pname]):
            F_prior[ip, ip] = 1.0 / (pr_map[pname] ** 2)

    return dict(
        z=z, V=V, label=bin_cfg["label"],
        param_names=param_names,
        nuis_names=nuis_names,
        cosmo_names=cosmo_names,
        params=params,
        kP=kP, tris=tris, V123=V123, s123=s123,
        dP0=dP0, dB0=dB0, Pg0=Pg0,
        cov_P_blocks=cov_P_blocks, invcov_P_blocks=invcov_P_blocks,
        cov_B_blocks=cov_B_blocks, invcov_B_blocks=invcov_B_blocks,
        J_P=J_P, J_B=J_B,
        F_P=F_P, F_B=F_B, F_data=F_data, F_prior=F_prior,
        F_tot=F_data + F_prior,
        P_ells=P_ells, B_ells=B_ells,
        precomputed=(P22_b, P13_b, I12_b),
        model=model,
    )


def marginalize_sigma(F, idx=0, active_mask=None, reg=1e-18):
    """Return marginalized 1-sigma uncertainty on parameter `idx` using only active parameters."""
    if active_mask is None:
        sub = F
        new_idx = idx
    else:
        idxs = np.where(active_mask)[0]
        sub = F[np.ix_(idxs, idxs)]
        new_idx = int(np.where(idxs == idx)[0][0])
    # Diagonal preconditioning for rock-solid numerical inversion (avoids ill-conditioning across fNL~100 vs b_psi~1000 vs h~1e-3!)
    d = np.sqrt(np.maximum(np.diag(sub), 0.0))
    keep = d > 0.0
    if not keep[new_idx]:
        return np.inf
    sub_k = sub[np.ix_(keep, keep)]
    dk = d[keep]
    corr = sub_k / np.outer(dk, dk)
    # Regularize exact zero modes (e.g. unconstrained parameters in P-only) via eigendecomposition pseudoinverse
    evals, evecs = np.linalg.eigh(corr)
    thr = reg * np.max(evals)
    inv_e = np.where(evals > thr, 1.0 / np.where(evals > thr, evals, 1.0), 0.0)
    # Wait: if fNL lies in nullspace, return inf!
    idx_k = int(np.sum(keep[:new_idx]))
    # Check nullspace projection of e_{idx_k}
    null_w = np.sum(evecs[idx_k, evals <= reg * np.max(evals)]**2)
    if null_w > 1e-4:
        return np.inf
    corr_inv = (evecs * inv_e) @ evecs.T
    var = corr_inv[idx_k, idx_k] / (dk[idx_k] ** 2)
    return float(np.sqrt(max(var, 0.0)))


def combine_bins_fisher(bin_results, share_bias=False, ext_cosmo_prior=None, fNL_only_prior=False):
    """Combine Fisher matrices across multiple redshift bins.
    Shared parameters: fNL_eq (and fNL_or, cosmo_names if present).
    If share_bias=True, bias parameters (b2, bG2, bGam3, b_psi, ...) are also shared (for comparison
    with arXiv:2603.22415!). Otherwise each bin gets independent nuisance parameters.
    """
    ref = bin_results[0]
    shared_names = ["fNL_eq"]
    if "fNL_or" in ref["param_names"]:
        shared_names.append("fNL_or")
    shared_names.extend(ref["cosmo_names"])
    if share_bias:
        shared_names.extend(ref["nuis_names"])

    global_names = list(shared_names)
    bin_maps = []
    for br in bin_results:
        mp = {}
        for ip, pn in enumerate(br["param_names"]):
            if pn in shared_names:
                mp[ip] = global_names.index(pn)
            else:
                gname = f"{br['label']}:{pn}"
                if gname not in global_names:
                    global_names.append(gname)
                mp[ip] = global_names.index(gname)
        bin_maps.append(mp)

    N = len(global_names)
    F_data = np.zeros((N, N))
    F_prior = np.zeros((N, N))
    for br, mp in zip(bin_maps, bin_maps):
        pass
    for br, mp in zip(bin_results, bin_maps):
        idx_g = np.array([mp[i] for i in range(len(br["param_names"]))])
        F_data[np.ix_(idx_g, idx_g)] += br["F_data"]
        if not share_bias:
            F_prior[np.ix_(idx_g, idx_g)] += br["F_prior"]
    if share_bias:
        # Apply single prior from first bin (avoids multiplying prior N_bin times!)
        mp0 = bin_maps[0]
        idx0 = np.array([mp0[i] for i in range(len(ref["param_names"]))])
        F_prior[np.ix_(idx0, idx0)] += ref["F_prior"]

    if ext_cosmo_prior:
        for k, sig in ext_cosmo_prior.items():
            if k in global_names:
                ig = global_names.index(k)
                F_prior[ig, ig] += 1.0 / sig**2

    return dict(
        param_names=global_names,
        F_data=F_data, F_prior=F_prior, F_tot=F_data + F_prior,
        bin_maps=bin_maps,
    )


def compute_fisher_bias(br, delta_P=None, delta_B=None, use_P=True, use_B=True, active_mask=None):
    """Knox et al. (1998) / Amara & Refregier (2008) Fisher modelling-bias vector:
      delta_theta = F_tot^{-1} * (J_P C_P^{-1} delta_P + J_B C_B^{-1} delta_B)
    Returns delta_theta array and delta_fNL_eq / sigma_fNL_eq.
    """
    n_par = len(br["param_names"])
    rhs = np.zeros(n_par)
    F = np.copy(br["F_prior"])
    if use_P:
        F += br["F_P"]
        if delta_P is not None:
            nPl = len(br["P_ells"])
            nkP = len(br["kP"])
            Jr = br["J_P"].reshape(n_par, nPl, nkP).transpose(2, 0, 1)
            dr = delta_P.reshape(nPl, nkP).T
            rhs += np.einsum("bpi,bij,bj->p", Jr, br["invcov_P_blocks"], dr)
    if use_B and len(br["tris"]) > 0:
        F += br["F_B"]
        if delta_B is not None:
            nBl = len(br["B_ells"])
            nT = len(br["tris"])
            Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)
            dr = delta_B.reshape(nBl, nT).T
            rhs += np.einsum("bpi,bij,bj->p", Jr, br["invcov_B_blocks"], dr)

    if active_mask is None:
        active_mask = np.diag(F) > 0.0
    idxs = np.where(active_mask)[0]
    subF = F[np.ix_(idxs, idxs)]
    subR = rhs[idxs]
    d = np.sqrt(np.maximum(np.diag(subF), 1e-300))
    corr = subF / np.outer(d, d)
    evals, evecs = np.linalg.eigh(corr)
    thr = 1e-16 * np.max(evals)
    inv_e = np.where(evals > thr, 1.0 / np.where(evals > thr, evals, 1.0), 0.0)
    corr_inv = (evecs * inv_e) @ evecs.T
    dtheta_sub = (corr_inv @ (subR / d)) / d
    var_sub = np.diag(corr_inv) / d**2
    dtheta = np.zeros(n_par)
    sig = np.full(n_par, np.inf)
    dtheta[idxs] = dtheta_sub
    sig[idxs] = np.sqrt(np.maximum(var_sub, 0.0))
    return dtheta, sig


def greedy_marginalization(F_tot, param_names, target_idx=0):
    """Exact analogue of arXiv:2603.22415 Fig. 5-7 & Table 4:
    starting from only target_idx free, greedily add the parameter that maximizes sigma(fNL_eq).
    """
    n = len(param_names)
    selected = [target_idx]
    remaining = [i for i in range(n) if i != target_idx]
    order = ["(none)"]
    sigmas = [marginalize_sigma(F_tot, target_idx, np.isin(np.arange(n), selected))]
    while remaining:
        best_i, best_s = None, -1.0
        for cand in remaining:
            mask = np.isin(np.arange(n), selected + [cand])
            s = marginalize_sigma(F_tot, target_idx, mask)
            if not np.isfinite(s):
                continue
            if s > best_s:
                best_s = s
                best_i = cand
        if best_i is None:
            break
        selected.append(best_i)
        remaining.remove(best_i)
        order.append(param_names[best_i])
        sigmas.append(best_s)
    return order, sigmas


def build_multitracer_bin_fisher(
    cosmo, bin_cfg, tracers,
    k_max_P=0.20, k_max_B=0.11, dk_P=0.005, dk_B=0.01,
    P_ells=(0, 2), B_ells=(0,),
    prior_preset="conservative",
    ir_mode=0,
    n_mu_P=16, n_mu_B=10, n_phi_B=6,
    n_lp=48, n_ct=12, n_phi_loop=8,
    include_open=False, use_keff=False,
    precomputed=None,
):
    """Exact 2-tracer Fisher matrix for P_{AA, AB, BB} and all ordered B_{a,b,c} (8 unique channels
    for 2 tracers when triangle legs are ordered k1 >= k2 >= k3: AAA, AAB, ABA, BAA, ABB, BAB, BBA, BBB)
    with full exact Wick Gaussian cross-covariance across tracer channels!
    `tracers`: list of 2 dicts, each with {name, b1, nbar, b_psi_mode}.
    """
    assert len(tracers) == 2
    z = bin_cfg["z"]
    V = bin_cfg["V"]
    k_min_P = bin_cfg["k_min"]
    k_min_B = max(0.01, bin_cfg["k_min"])
    model = EFTBinModel(cosmo, z, n_lp=n_lp, n_ct=n_ct, n_phi=n_phi_loop)

    kP, edgesP = make_k_bins(k_min_P, k_max_P, dk_P)
    nkP = len(kP)
    muP, wmuP = leggauss(n_mu_P)
    muP_01 = 0.5 * (muP + 1.0)
    wmuP_01 = 0.5 * wmuP

    if precomputed is not None:
        P22_b, P13_b, I12_b = precomputed
    else:
        P22_b, P13_b, I12_b = model.precompute_P_loops(kP, muP_01, shape="equil")

    # Tracer parameter arrays
    b1_t = np.array([t["b1"] for t in tracers], dtype=float)
    co0, co1 = coevolution_biases(b1_t[0]), coevolution_biases(b1_t[1])
    b2_t = np.array([co0["b2"], co1["b2"]], dtype=float)
    bG2_t = np.array([co0["bG2"], co1["bG2"]], dtype=float)
    bGam3_t = np.array([co0["bGam3"], co1["bGam3"]], dtype=float)
    bpsi_t = np.array([
        cosmo.b_psi_field_level(b1_t[i]) if tracers[i].get("b_psi_mode") == "field_level" else 0.0
        for i in range(2)
    ], dtype=float)
    bgrad_t = np.zeros(2)
    nbar_t = np.array([t["nbar"] for t in tracers], dtype=float)
    Pshot_t = np.zeros(2)
    shared = dict(e1=0.0, c1=0.0, c2=0.0, c4=0.0, fNL_eq=0.0, fNL_or=0.0)

    # Parameter vector: [fNL_eq, (b1, b2, bG2, bGam3, b_psi, b_grad, P_shot)_A, (...)_B, e1, c1, c2, c4]
    pnames = ["fNL_eq"]
    for t in tracers:
        for nm in ["b1", "b2", "bG2", "bGam3", "b_psi", "b_grad", "P_shot"]:
            pnames.append(f"{t['name']}:{nm}")
    pnames.extend(["e1", "c1", "c2", "c4"])
    n_par = len(pnames)

    def unpack(xdict):
        return xdict

    def eval_P_ab(ia, ib, d):
        # Cross power spectrum P_{ia, ib}(k, mu) at 1-loop order (symmetrized in ia, ib)
        kk = kP[:, None]
        mm = muP_01[None, :]
        za = d["b1"][ia] + model.f * mm**2
        zb = d["b1"][ib] + model.f * mm**2
        Pir = cosmo.P_IR(kk, mm, z=z, angle_avg=False, loop_comp=True)
        va = np.array([d["b1"][ia], d["b2"][ia], d["bG2"][ia], 1.0])
        vb = np.array([d["b1"][ib], d["b2"][ib], d["bG2"][ib], 1.0])
        # Symmetric P22_{ab}:
        pw = np.array([
            va[0]*vb[0], 0.5*(va[0]*vb[1]+va[1]*vb[0]), 0.5*(va[0]*vb[2]+va[2]*vb[0]), 0.5*(va[0]*vb[3]+va[3]*vb[0]),
            va[1]*vb[1], 0.5*(va[1]*vb[2]+va[2]*vb[1]), 0.5*(va[1]*vb[3]+va[3]*vb[1]),
            va[2]*vb[2], 0.5*(va[2]*vb[3]+va[3]*vb[2]),
            va[3]*vb[3],
        ])
        P22 = np.tensordot(P22_b, pw, axes=([2], [0]))
        v13a = np.array([d["b1"][ia], d["b2"][ia], d["bG2"][ia], d["bGam3"][ia], 1.0])
        v13b = np.array([d["b1"][ib], d["b2"][ib], d["bG2"][ib], d["bGam3"][ib], 1.0])
        P13 = 0.5 * (za * np.tensordot(P13_b, v13b, axes=([2], [0])) + zb * np.tensordot(P13_b, v13a, axes=([2], [0])))
        P12 = 0.5 * d["fNL_eq"] * (za * np.tensordot(I12_b, vb, axes=([2], [0])) + zb * np.tensordot(I12_b, va, axes=([2], [0])))
        Mk = cosmo.M(kk, z)
        bpa = d["b_psi"][ia] * d["fNL_eq"] * (kk / K_NL_REF)**2 / Mk
        bpb = d["b_psi"][ib] * d["fNL_eq"] * (kk / K_NL_REF)**2 / Mk
        P_bp = (za * bpb + zb * bpa) * Pir
        z1ac = -(d["b_grad"][ia] + d["e1"] * d["b1"][ia] + d["c1"] * model.f * mm**2 + d["c2"] * model.f**2 * mm**4 + d["c4"] * model.f**3 * mm**6) * kk**2
        z1bc = -(d["b_grad"][ib] + d["e1"] * d["b1"][ib] + d["c1"] * model.f * mm**2 + d["c2"] * model.f**2 * mm**4 + d["c4"] * model.f**3 * mm**6) * kk**2
        P_ctr = (za * z1bc + zb * z1ac) * Pir
        P_sn = (1.0 + d["P_shot"][ia]) / nbar_t[ia] if ia == ib else 0.0
        return za * zb * Pir + P22 + P13 + P12 + P_bp + P_ctr + P_sn

    p_ch = [(0, 0), (0, 1), (1, 1)]
    b_ch = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]

    def make_state():
        return dict(
            fNL_eq=0.0, b1=b1_t.copy(), b2=b2_t.copy(), bG2=bG2_t.copy(), bGam3=bGam3_t.copy(),
            b_psi=bpsi_t.copy(), b_grad=bgrad_t.copy(), P_shot=Pshot_t.copy(),
            e1=0.0, c1=0.0, c2=0.0, c4=0.0,
        )

    def eval_P_vec(st):
        out = []
        grids = {}
        for ia, ib in p_ch:
            g = eval_P_ab(ia, ib, st)
            grids[(ia, ib)] = g
            grids[(ib, ia)] = g
            for ell in P_ells:
                L = legendre(ell, muP_01)
                out.append((2 * ell + 1) * (g @ (wmuP_01 * L)))
        return np.array(out), grids  # (3*nPl, nkP)

    st0 = make_state()
    dP0, Pgrids0 = eval_P_vec(st0)
    nPl = len(P_ells)
    N_k = V * (4.0 * np.pi / 3.0) * (edgesP[1:]**3 - edgesP[:-1]**3) / (2.0 * np.pi)**3

    # Exact multi-tracer P covariance per k-bin:
    # Cov[P_{ab, l}, P_{cd, l'}] = ((2l+1)(2l'+1)/N_k) * int_0^1 dmu L_l L_l' (P_{ac} P_{bd} + P_{ad} P_{bc})
    nPc = len(p_ch) * nPl
    F_P = np.zeros((n_par, n_par))
    cov_P_all = np.zeros((nkP, nPc, nPc))
    for i1, (a, b) in enumerate(p_ch):
        for l1i, l1 in enumerate(P_ells):
            r = i1 * nPl + l1i
            L1 = legendre(l1, muP_01)
            for i2, (c, d) in enumerate(p_ch):
                for l2i, l2 in enumerate(P_ells):
                    co = i2 * nPl + l2i
                    L2 = legendre(l2, muP_01)
                    wick = Pgrids0[(a, c)] * Pgrids0[(b, d)] + Pgrids0[(a, d)] * Pgrids0[(b, c)]
                    cov_P_all[:, r, co] = (2 * l1 + 1) * (2 * l2 + 1) * (wick @ (wmuP_01 * L1 * L2)) / N_k
    invcov_P_all = np.linalg.inv(cov_P_all)

    # Bispectrum setup
    if len(B_ells) > 0 and k_max_B >= k_min_B + dk_B:
        tris, V123, s123, idxs, _, _ = make_triangles(
            k_min_B, k_max_B, dk_B, include_open=include_open, use_keff=use_keff
        )
    else:
        tris = np.zeros((0, 3)); V123 = np.zeros(0); idxs = np.zeros((0, 3), dtype=int)
    n_tri = len(tris)
    muB, wmuB = leggauss(n_mu_B)
    phiB = np.linspace(0.0, 2.0 * np.pi, n_phi_B, endpoint=False)
    wphiB = np.full(n_phi_B, 2.0 * np.pi / n_phi_B)
    nBl = len(B_ells)
    b_ch_arr = np.array(b_ch, dtype=np.int64)
    B_ells_arr = np.array(B_ells, dtype=np.int64)
    if n_tri > 0:
        Pnw_tri = cosmo.P_nw(tris, z)
        Pw_tri = cosmo.P_w(tris, z)
        M_tri = cosmo.M(tris, z)
    else:
        Pnw_tri = Pw_tri = M_tri = np.zeros((0, 3))

    def eval_B_vec(st):
        if n_tri == 0:
            return np.zeros((len(b_ch) * nBl, 0))
        return _eval_B_tree_MT_multipoles_batch(
            tris, Pnw_tri, Pw_tri, M_tri,
            muB, wmuB, phiB, wphiB, cosmo.A_phi,
            model.Sig2, model.dSig2, model.f,
            st["b1"], st["b2"], st["bG2"], st["b_psi"], st["b_grad"], nbar_t, st["P_shot"],
            st["e1"], st["c1"], st["c2"], st["c4"], st["fNL_eq"], 0.0,
            b_ch_arr, B_ells_arr, ir_mode
        )

    # Compute Jacobians
    J_P = np.zeros((n_par, nPc, nkP))
    J_B = np.zeros((n_par, len(b_ch) * nBl, n_tri))

    def perturb(st, ip, delta):
        s2 = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in st.items()}
        nm = pnames[ip]
        if ":" in nm:
            tname, pnm = nm.split(":")
            ti = 0 if tname == tracers[0]["name"] else 1
            s2[pnm][ti] += delta
        else:
            s2[nm] += delta
        return s2

    for ip, nm in enumerate(pnames):
        pnm = nm.split(":")[1] if ":" in nm else nm
        dp = 10.0 if pnm == "fNL_eq" else (1.0 if pnm == "b_psi" else (0.5 if pnm in ("b_grad", "e1", "c1", "c2", "c4") else (0.05 if pnm == "P_shot" else 1e-3)))
        stp = perturb(st0, ip, +dp)
        stm = perturb(st0, ip, -dp)
        J_P[ip] = (eval_P_vec(stp)[0] - eval_P_vec(stm)[0]) / (2.0 * dp)
        if n_tri > 0:
            J_B[ip] = (eval_B_vec(stp) - eval_B_vec(stm)) / (2.0 * dp)

    # Assemble F_P
    F_P = np.einsum("pbk,kbc,qck->pq", J_P, invcov_P_all, J_P)
    F_P = 0.5 * (F_P + F_P.T)

    # Exact multi-tracer B covariance per triangle (with stabilizer permutations and exact 2x2 P_tot(k,mu) matrix!)
    # Note: for degenerate bins (e.g. equilateral), B_{AAB} == B_{ABA} == B_{BAA}, so covariance is singular
    # across identical channels! Use eigendecomposition pseudoinverse per triangle!
    F_B = np.zeros((n_par, n_par))
    if n_tri > 0:
        cov_all = _build_cov_B_MT_blocks_njit(
            tris, idxs.astype(np.int64), V123, Pnw_tri, Pw_tri, muB, wmuB, phiB, wphiB,
            model.Sig2, model.dSig2, model.f, b1_t, nbar_t, V, b_ch_arr, B_ells_arr
        )
        for it in range(n_tri):
            cov_t = cov_all[it]
            d = np.sqrt(np.maximum(np.diag(cov_t), 1e-300))
            cm = cov_t / np.outer(d, d)
            ev, evec = np.linalg.eigh(cm)
            thr = 1e-10 * np.max(ev)
            inv_ev = np.where(ev > thr, 1.0 / np.where(ev > thr, ev, 1.0), 0.0)
            invcov_t = ((evec * inv_ev) @ evec.T) / np.outer(d, d)
            Jt = J_B[:, :, it]
            F_B += Jt @ invcov_t @ Jt.T
        F_B = 0.5 * (F_B + F_B.T)

    # Priors
    F_prior = np.zeros((n_par, n_par))
    for ip, nm in enumerate(pnames):
        pnm = nm.split(":")[1] if ":" in nm else nm
        pr = default_priors(b1_t[0], z, preset=prior_preset, cosmo=cosmo)
        if pnm in pr and np.isfinite(pr[pnm]):
            F_prior[ip, ip] = 1.0 / pr[pnm]**2

    return dict(
        param_names=pnames,
        F_P=F_P, F_B=F_B, F_data=F_P + F_B, F_prior=F_prior, F_tot=F_P + F_B + F_prior,
        n_tri=n_tri,
        precomputed=(P22_b, P13_b, I12_b),
    )
