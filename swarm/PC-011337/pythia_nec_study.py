"""Pythia 8.319 shower and Lund fragmentation of sampled hard pairs.
 
The default colour flow connects each member of the pair to the remnant.
The alternate disconnected pair is a counterfactual diagnostic only.
The event generator uses the original 30 GeV dipole tables. The extended
momentum grid in the LL scan is separate. See solution.md for limitations.
"""
import json
import math
import os
import sys
import time
import numpy as np
import pythia8mc
from scipy import interpolate

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nec_cgc_parton import HERE, nec_full_dipole
from study_config import CENTRAL, FACILITIES

_data = np.load(HERE / "rcbk_dipoles.npz")
G_GRID = _data["g_grid"]
X_LIST = _data["x_list"]
_ord = np.argsort(np.log(X_LIST))
_lnx_asc = np.log(X_LIST)[_ord]
_Fp_asc = _data["Fp_tab"][_ord]
_Fau10_asc = _data["Fau10_tab"][_ord]
_Fau05_asc = _data["Fau05_tab"][_ord]


def eval_Fg_batch(tab_asc, x_g, g_t):
    """Vectorized bilinear interpolation of rcBK F_g(x_g, g_t)."""
    lnx = np.clip(np.log(np.maximum(x_g, 1e-6)), _lnx_asc[0], _lnx_asc[-1])
    ix = np.clip(np.searchsorted(_lnx_asc, lnx, side="right") - 1, 0, len(_lnx_asc) - 2)
    fx = (lnx - _lnx_asc[ix]) / (_lnx_asc[ix + 1] - _lnx_asc[ix])
    gv = np.clip(g_t, G_GRID[0], G_GRID[-1])
    ig = np.clip(np.searchsorted(G_GRID, gv, side="right") - 1, 0, len(G_GRID) - 2)
    fg = (gv - G_GRID[ig]) / (G_GRID[ig + 1] - G_GRID[ig])
    v00 = tab_asc[ix, ig]
    v01 = tab_asc[ix, ig + 1]
    v10 = tab_asc[ix + 1, ig]
    v11 = tab_asc[ix + 1, ig + 1]
    val = (1.0 - fx) * ((1.0 - fg) * v00 + fg * v01) + fx * ((1.0 - fg) * v10 + fg * v11)
    return np.where(g_t >= G_GRID[-1], 0.0, np.maximum(val, 0.0))


def make_gbw_tab(Qs2):
    """Constant-Q_s GBW F_g table on (X_LIST, G_GRID) for the fixed-scale GBW test."""
    Fg = np.exp(-(G_GRID**2) / Qs2) / (math.pi * Qs2)
    return np.tile(Fg[None, :], (len(_lnx_asc), 1))


def sample_hard_qqbar(rng, tab_asc, Q2, xB, s_cm, n_events, mf=0.0, x_g_max=0.01):
    """Tabulated-CDF importance-sampled gamma* g* -> q qbar in Breit frame."""
    y = Q2 / (xB * s_cm)
    f_t = 1.0 - y + 0.5 * y * y
    f_l = 1.0 - y

    xg_ref = min(max(xB * 1.2, 1e-6), 0.01)
    fg_ref = eval_Fg_batch(tab_asc, np.full_like(G_GRID, xg_ref), G_GRID)
    pdf_l = np.maximum(G_GRID * fg_ref, 0.0)
    cdf_l = np.concatenate([[0.0], np.cumsum(0.5 * (pdf_l[:-1] + pdf_l[1:]) * np.diff(G_GRID))])
    cdf_l /= max(cdf_l[-1], 1e-30)

    out_z, out_k1x, out_k1y, out_k2x, out_k2y, out_xg, out_w = [], [], [], [], [], [], []
    u_min = 0.002
    ln_ur = math.log(0.5 / u_min)
    uc_max = 0.999
    n_got = 0
    while n_got < n_events:
        nb = max(25000, (n_events - n_got) * 2)
        u_half = u_min * np.exp(rng.uniform(0.0, ln_ur, nb))
        z = np.where(rng.random(nb) < 0.5, u_half, 1.0 - u_half)
        u = 1.0 - z
        jac_z = 2.0 * u_half * ln_ur

        Delta2 = z * u * Q2 + mf * mf
        uc = rng.uniform(0.0, uc_max, nb)
        k1_sq = Delta2 * uc / (1.0 - uc)
        k1 = np.sqrt(k1_sq)
        phi1 = rng.uniform(0.0, 2.0 * math.pi, nb)
        jac_k1 = math.pi * Delta2 / ((1.0 - uc) ** 2) * uc_max

        lt = np.interp(rng.random(nb), cdf_l, G_GRID)
        phi_l = rng.uniform(0.0, 2.0 * math.pi, nb)
        jac_l = 1.0 / np.maximum(np.interp(lt, G_GRID, fg_ref), 1e-30)

        k1x = k1 * np.cos(phi1)
        k1y = k1 * np.sin(phi1)
        k2x = lt * np.cos(phi_l) - k1x
        k2y = lt * np.sin(phi_l) - k1y
        k2_sq = k2x * k2x + k2y * k2y

        xg = xB * (1.0 + (mf * mf + k1_sq) / (z * Q2) + (mf * mf + k2_sq) / (u * Q2))
        ok = (xg < x_g_max) & (lt > 1e-3)
        if not np.any(ok):
            continue
        z, u, k1x, k1y, k2x, k2y, k1_sq, k2_sq, lt, xg, Delta2, jac_z, jac_k1, jac_l = (
            a[ok] for a in (z, u, k1x, k1y, k2x, k2y, k1_sq, k2_sq, lt, xg, Delta2, jac_z, jac_k1, jac_l)
        )
        den1 = k1_sq + Delta2
        den2 = k2_sq + Delta2
        vx = k1x / den1 + k2x / den2
        vy = k1y / den1 + k2y / den2
        diff_sq = vx * vx + vy * vy
        sc_sq = (1.0 / den1 - 1.0 / den2) ** 2
        H = f_t * ((z * z + u * u) * diff_sq + mf * mf * sc_sq) + f_l * (4.0 * z * z * u * u * Q2 * sc_sq)
        Fg = eval_Fg_batch(tab_asc, xg, lt)
        w = H * Fg * jac_z * jac_k1 * jac_l
        valid = w > 0.0
        if not np.any(valid):
            continue
        out_z.append(z[valid]); out_k1x.append(k1x[valid]); out_k1y.append(k1y[valid])
        out_k2x.append(k2x[valid]); out_k2y.append(k2y[valid]); out_xg.append(xg[valid]); out_w.append(w[valid])
        n_got += int(np.sum(valid))

    z = np.concatenate(out_z)[:n_events]
    k1x = np.concatenate(out_k1x)[:n_events]
    k1y = np.concatenate(out_k1y)[:n_events]
    k2x = np.concatenate(out_k2x)[:n_events]
    k2y = np.concatenate(out_k2y)[:n_events]
    xg = np.concatenate(out_xg)[:n_events]
    w = np.concatenate(out_w)[:n_events]
    w /= np.sum(w)
    return z, k1x, k1y, k2x, k2y, xg, w


def systematic_resample(rng, w, n_out):
    cdf = np.cumsum(w)
    cdf[-1] = 1.0
    u0 = rng.uniform(0.0, 1.0 / n_out)
    u = u0 + np.arange(n_out) / n_out
    return np.searchsorted(cdf, u)


WEAK_CHARM_PDGS = [411, 421, 431, 4122, 4132, 4232, 4332, 4412, 4422, 4432, 4444]


def make_pythia(seed=42, tune="monash", fsr_mode="default", cr_mode=0, decay="all_on"):
    py = pythia8mc.Pythia("", False)
    py.readString("ProcessLevel:all = off")
    py.readString("Print:quiet = on")
    py.readString("Next:numberShowEvent = 0")
    py.readString("HadronLevel:all = on")
    if decay == "off":
        py.readString("HadronLevel:Decay = off")
    elif decay == "charm_weak_off":
        for pid in WEAK_CHARM_PDGS:
            if py.particleData.isParticle(pid):
                py.readString(f"{pid}:mayDecay = off")
    py.readString("PartonLevel:ISR = off")
    py.readString("PartonLevel:MPI = off")
    py.readString("PartonLevel:Remnants = off")
    py.readString("Random:setSeed = on")
    py.readString(f"Random:seed = {seed}")
    py.readString("Check:event = off")

    if fsr_mode == "off":
        py.readString("PartonLevel:FSR = off")
    elif fsr_mode == "pTmin15":
        py.readString("PartonLevel:FSR = on")
        py.readString("TimeShower:pTmin = 1.5")
    else:
        py.readString("PartonLevel:FSR = on")
        py.readString("TimeShower:pTmin = 0.5")

    if cr_mode == 1:
        py.readString("ColourReconnection:reconnect = on")
        py.readString("ColourReconnection:mode = 1")
    else:
        py.readString("ColourReconnection:reconnect = off")

    if tune == "hard":
        py.readString("StringZ:aLund = 0.30")
        py.readString("StringZ:bLund = 1.50")
        py.readString("StringPT:sigma = 0.25")
    elif tune == "soft":
        py.readString("StringZ:aLund = 1.00")
        py.readString("StringZ:bLund = 0.60")
        py.readString("StringPT:sigma = 0.50")

    if not py.init():
        raise RuntimeError("Pythia initialization failed")
    return py


def is_charm_hadron(apid):
    if apid < 100:
        return False
    if apid < 1000:
        return ((apid // 10) % 10 == 4) or ((apid // 100) % 10 == 4)
    return ((apid // 10) % 10 == 4) or ((apid // 100) % 10 == 4) or ((apid // 1000) % 10 == 4)


_POOL_CACHE = {}

OBS_NAMES = [
    "hard_qq", "hard_EQ2", "hard_ptw",
    "had_all", "had_chg", "had_meson", "had_baryon", "had_charm", "had_charm_EQ2",
    "had_EQ", "had_EQ2", "had_EQ2_mes", "had_EQ2_pt05", "had_EQ_pt10",
    "had_EQ2_from_lt", "had_EQ2_from_ge",
    "had_pt05", "had_pt10", "had_pt15", "had_ptw",
]


def _tab_Fg_func(tab_asc, xB):
    """Interpolator F_g(x_F = x_B, g_t) matching nec_cgc_parton.py."""
    lnx = min(max(math.log(max(xB, 1e-6)), _lnx_asc[0]), _lnx_asc[-1])
    ix = int(np.clip(np.searchsorted(_lnx_asc, lnx, side="right") - 1, 0, len(_lnx_asc) - 2))
    fx = (lnx - _lnx_asc[ix]) / (_lnx_asc[ix + 1] - _lnx_asc[ix])
    row = (1.0 - fx) * tab_asc[ix] + fx * tab_asc[ix + 1]
    cs = interpolate.PchipInterpolator(G_GRID, row, extrapolate=False)
    return lambda g: np.nan_to_num(cs(g), nan=0.0)


def _det_hard_EQ2_bands(tab_asc, Q2, xB, s_cm, mf, band_edges, n_th=10):
    """Deterministic band-averaged theta^2 Sigma(2k^0 < Q) from nec_full_dipole (x_F = x_B)."""
    Fg = _tab_Fg_func(tab_asc, xB)
    nb = len(band_edges) - 1
    ug, dug = np.polynomial.legendre.leggauss(n_th)
    out = np.zeros(nb)
    for b in range(nb):
        lo, hi = float(band_edges[b]), float(band_edges[b + 1])
        th_c = math.sqrt(lo * hi)
        th_g = 0.5 * (hi - lo) * ug + 0.5 * (hi + lo)
        w_g = 0.5 * (hi - lo) * dug
        vals = nec_full_dipole(Q2, xB, s_cm, th_g, Fg, mf=mf, n_z=56, n_l=40, n_phi=18)
        out[b] = (th_c**2) * (2.0 / (hi**2 - lo**2)) * float(np.sum(w_g * vals / th_g))
    return out.tolist()


def _pool_hard_bands(z_p, k1x_p, k1y_p, k2x_p, k2y_p, w_p, Q2, xB, mf, band_edges):
    """Weighted hard qqbar reference and band-0 ESS from the full importance-sampled pool."""
    Q = math.sqrt(Q2)
    EP = Q / (2.0 * xB)
    qm = Q / math.sqrt(2.0)
    rt2 = math.sqrt(2.0)
    nb = len(band_edges) - 1
    dth2 = band_edges[1:] ** 2 - band_edges[:-1] ** 2
    th_ctr = np.sqrt(band_edges[:-1] * band_edges[1:])
    h_qq = np.zeros(nb); h_eq2 = np.zeros(nb); h_ptw = np.zeros(nb)
    e0_w = np.zeros(len(w_p))
    for (kx, ky, frac) in ((k1x_p, k1y_p, z_p), (k2x_p, k2y_p, 1.0 - z_p)):
        km = frac * qm
        kp = (mf * mf + kx * kx + ky * ky) / (2.0 * km)
        pz = (kp - km) / rt2
        en = (kp + km) / rt2
        pt = np.hypot(kx, ky)
        th = np.arctan2(pt, pz)
        ew = w_p * (en / EP)
        pw = w_p * (pt / Q)
        for b in range(nb):
            m = (th >= band_edges[b]) & (th < band_edges[b + 1])
            if np.any(m):
                h_qq[b] += float(np.sum(ew[m]))
                h_ptw[b] += float(np.sum(pw[m]))
                me = m & (2.0 * en < Q)
                if np.any(me):
                    h_eq2[b] += float(np.sum(ew[me]))
                    if b == 0:
                        e0_w[me] += ew[me]
    es = float(np.sum(e0_w) ** 2 / max(np.sum(e0_w**2), 1e-60)) if np.any(e0_w > 0) else 0.0
    return {
        "hard_qq": (th_ctr**2 * h_qq / dth2).tolist(),
        "hard_EQ2": (th_ctr**2 * h_eq2 / dth2).tolist(),
        "hard_ptw": (th_ctr**2 * h_ptw / dth2).tolist(),
        "ess_e0": es,
    }


def run_event_sample(
    rng, py, tab_asc, Q2, xB, s_cm, n_events,
    mf=0.0, flavor_mode="light", x_g_max=0.01,
    rem_beta=(0.5, 1.0), color_mode="octet", sigma_rem=0.0,
    isr_gluon=False, band_edges=None, fsr_on=True, cache_tag=None,
    replay_original=False,
):
    if band_edges is None:
        band_edges = np.array([0.10, 0.25, 0.50, 1.00])
    nb = len(band_edges) - 1
    dth2 = band_edges[1:] ** 2 - band_edges[:-1] ** 2
    th_ctr = np.sqrt(band_edges[:-1] * band_edges[1:])
    th_min, th_max = float(band_edges[0]), float(band_edges[-1])

    key = (cache_tag, Q2, xB, s_cm, n_events, mf, x_g_max) if cache_tag is not None else None
    if key is not None and key in _POOL_CACHE:
        z_a, k1x_a, k1y_a, k2x_a, k2y_a, xg_a, ess, pool_hard, det_eq2 = _POOL_CACHE[key]
    else:
        n_pool = max(n_events * 10, 300000)
        z_p, k1x_p, k1y_p, k2x_p, k2y_p, xg_p, w_p = sample_hard_qqbar(
            rng, tab_asc, Q2, xB, s_cm, n_pool, mf=mf, x_g_max=x_g_max
        )
        ess = float(1.0 / np.sum(w_p**2))
        pool_hard = _pool_hard_bands(z_p, k1x_p, k1y_p, k2x_p, k2y_p, w_p, Q2, xB, mf, band_edges)
        det_eq2 = _det_hard_EQ2_bands(tab_asc, Q2, xB, s_cm, mf, band_edges)
        idx = systematic_resample(rng, w_p, n_events)
        rng.shuffle(idx)
        z_a, k1x_a, k1y_a, k2x_a, k2y_a, xg_a = (
            z_p[idx], k1x_p[idx], k1y_p[idx], k2x_p[idx], k2y_p[idx], xg_p[idx]
        )
        if key is not None:
            _POOL_CACHE[key] = (z_a, k1x_a, k1y_a, k2x_a, k2y_a, xg_a, ess, pool_hard, det_eq2)

    n_blk = 10
    hists = {k: np.zeros(nb) for k in OBS_NAMES}
    bhists = {k: np.zeros((n_blk, nb)) for k in OBS_NAMES}
    cnts = {k: np.zeros(nb, dtype=np.int64) for k in OBS_NAMES}
    frac_xg_clip = float(np.mean(xg_a > 0.01))
    # Fine 8-bin profile for inclusive had_all and hard_qq
    f_edges = np.geomspace(th_min, th_max, 9)
    f_dth2 = f_edges[1:] ** 2 - f_edges[:-1] ** 2
    f_ctr = np.sqrt(f_edges[:-1] * f_edges[1:])
    fh_hard = np.zeros(8); fh_hard_eq2 = np.zeros(8); fh_had = np.zeros(8); fh_eq2 = np.zeros(8)

    Q = math.sqrt(Q2)
    EP = Q / (2.0 * xB)
    qm = Q / math.sqrt(2.0)
    PP = math.sqrt(2.0) * EP
    rt2 = math.sqrt(2.0)
    m_d = float(py.particleData.m0(1))
    m_u = float(py.particleData.m0(2))
    m_ud0 = float(py.particleData.m0(2101))
    m_uu1 = float(py.particleData.m0(2203))
    m_q_hard = mf if mf > 0.0 else 0.0

    n_done = 0
    n_failed = 0
    sum_mult = 0
    max_ep_err = 0.0
    kt_sum = 0.0

    # Pre-draw random numbers for speed
    r_fl_all = rng.random(n_events)
    r_rem_all = rng.random(n_events)
    zR_all = np.clip(rng.beta(rem_beta[0], rem_beta[1], n_events), 0.02, 0.98)
    if sigma_rem > 0.0:
        dkx_all = rng.normal(0.0, sigma_rem, n_events)
        dky_all = rng.normal(0.0, sigma_rem, n_events)
    else:
        dkx_all = np.zeros(n_events); dky_all = np.zeros(n_events)
    if isr_gluon:
        xgi_all = rng.uniform(0.03, 0.15, n_events)
        gpt_all = rng.rayleigh(0.8, n_events)
        gph_all = rng.uniform(0.0, 2.0 * math.pi, n_events)

    ev = py.event
    b_edges_list = band_edges.tolist()
    f_edges_list = f_edges.tolist()

    def find_bin(th, ed):
        for j in range(len(ed) - 1):
            if th < ed[j + 1]:
                return j
        return len(ed) - 2

    for i in range(n_events):
        zv = float(z_a[i]); uv = 1.0 - zv
        k1x = float(k1x_a[i]); k1y = float(k1y_a[i])
        k2x = float(k2x_a[i]); k2y = float(k2y_a[i])
        k1m = zv * qm; k2m = uv * qm
        k1p = (m_q_hard * m_q_hard + k1x * k1x + k1y * k1y) / (2.0 * k1m)
        k2p = (m_q_hard * m_q_hard + k2x * k2x + k2y * k2y) / (2.0 * k2m)
        pRp = PP - (k1p + k2p)
        if pRp <= 5.0:
            continue

        blk = min((i * n_blk) // n_events, n_blk - 1)
        if flavor_mode == "charm":
            qf = 4
        else:
            rf = float(r_fl_all[i])
            qf = 2 if rf < 4.0 / 6.0 else (1 if rf < 5.0 / 6.0 else 3)

        if float(r_rem_all[i]) < 1.0 / 3.0:
            q_rem_id, d_rem_id, mq_r, md_r = 1, 2203, m_d, m_uu1
        else:
            q_rem_id, d_rem_id, mq_r, md_r = 2, 2101, m_u, m_ud0

        zR = float(zR_all[i])
        tTx = -(k1x + k2x); tTy = -(k1y + k2y)
        has_isr = False
        if isr_gluon and (1.0 - float(xgi_all[i])) * pRp > 4.0:
            has_isr = True
            gi_pt = float(gpt_all[i]); gi_ph = float(gph_all[i])
            gi_px = gi_pt * math.cos(gi_ph); gi_py = gi_pt * math.sin(gi_ph)
            gi_p = float(xgi_all[i]) * pRp
            gi_m = (gi_pt * gi_pt) / (2.0 * gi_p)
            pRp_eff = pRp - gi_p
            tTx -= gi_px; tTy -= gi_py
        else:
            pRp_eff = pRp

        dkx = float(dkx_all[i]); dky = float(dky_all[i])
        pq_px = (1.0 - zR) * tTx + dkx; pq_py = (1.0 - zR) * tTy + dky
        pd_px = zR * tTx - dkx; pd_py = zR * tTy - dky
        pq_p = (1.0 - zR) * pRp_eff; pd_p = zR * pRp_eff
        pq_m = (mq_r * mq_r + pq_px * pq_px + pq_py * pq_py) / (2.0 * pq_p)
        pd_m = (md_r * md_r + pd_px * pd_px + pd_py * pd_py) / (2.0 * pd_p)

        ev.reset()
        if color_mode == "singlet":
            c1, a1, c2, a2, cd, ad, cq, aq = 101, 0, 0, 101, 0, 102, 102, 0
        else:
            c1, a1, c2, a2, cd, ad, cq, aq = 101, 0, 0, 102, 0, 101, 102, 0

        if has_isr:
            ev.append(qf, 23, 0, 0, 0, 0, 101, 0, k1x, k1y, (k1p - k1m) / rt2, (k1p + k1m) / rt2, m_q_hard)
            ev.append(-qf, 23, 0, 0, 0, 0, 0, 102, k2x, k2y, (k2p - k2m) / rt2, (k2p + k2m) / rt2, m_q_hard)
            ev.append(21, 43, 0, 0, 0, 0, 103, 101, gi_px, gi_py, (gi_p - gi_m) / rt2, (gi_p + gi_m) / rt2, 0.0)
            ev.append(d_rem_id, 63, 0, 0, 0, 0, 0, 103, pd_px, pd_py, (pd_p - pd_m) / rt2, (pd_p + pd_m) / rt2, md_r)
            ev.append(q_rem_id, 63, 0, 0, 0, 0, 102, 0, pq_px, pq_py, (pq_p - pq_m) / rt2, (pq_p + pq_m) / rt2, mq_r)
            n_in = 5
            ev[3].scale(1e-6); ev[4].scale(1e-6); ev[5].scale(1e-6)
        else:
            ev.append(qf, 23, 0, 0, 0, 0, c1, a1, k1x, k1y, (k1p - k1m) / rt2, (k1p + k1m) / rt2, m_q_hard)
            ev.append(-qf, 23, 0, 0, 0, 0, c2, a2, k2x, k2y, (k2p - k2m) / rt2, (k2p + k2m) / rt2, m_q_hard)
            ev.append(d_rem_id, 63, 0, 0, 0, 0, cd, ad, pd_px, pd_py, (pd_p - pd_m) / rt2, (pd_p + pd_m) / rt2, md_r)
            ev.append(q_rem_id, 63, 0, 0, 0, 0, cq, aq, pq_px, pq_py, (pq_p - pq_m) / rt2, (pq_p + pq_m) / rt2, mq_r)
            n_in = 4
            ev[3].scale(1e-6); ev[4].scale(1e-6)

        p_rel = math.hypot(uv * k1x - zv * k2x, uv * k1y - zv * k2y)
        q_fsr = max(math.hypot(p_rel, m_q_hard), 1e-6)
        ev[1].scale(q_fsr); ev[2].scale(q_fsr)
        se = sum(ev[j].e() for j in range(1, n_in + 1))
        ev[0].p(
            sum(ev[j].px() for j in range(1, n_in + 1)),
            sum(ev[j].py() for j in range(1, n_in + 1)),
            sum(ev[j].pz() for j in range(1, n_in + 1)),
            se,
        )

        if fsr_on:
            py.forceTimeShower(1, n_in, q_fsr, 0)
        if not py.forceHadronLevel():
            n_failed += 1
            if not replay_original:
                continue

        # Fill both hard and final-state profiles only after successful
        # hadronization in the new samples. The historical replay below
        # preserves the original handling for exact comparisons.
        kt_sum += math.hypot(k1x + k2x, k1y + k2y)
        hard_e_pair = []
        for (px, py_, kp, km) in ((k1x, k1y, k1p, k1m), (k2x, k2y, k2p, k2m)):
            pz = (kp - km) / rt2; en = (kp + km) / rt2
            hard_e_pair.append(en)
            pt_h = math.hypot(px, py_)
            th = math.atan2(pt_h, pz)
            if th_min <= th < th_max:
                wE = en / EP
                wP = pt_h / Q
                b = find_bin(th, b_edges_list)
                hists["hard_qq"][b] += wE; bhists["hard_qq"][blk, b] += wE; cnts["hard_qq"][b] += 1
                hists["hard_ptw"][b] += wP; bhists["hard_ptw"][blk, b] += wP; cnts["hard_ptw"][b] += 1
                fb = find_bin(th, f_edges_list)
                fh_hard[fb] += wE
                if 2.0 * en < Q:
                    hists["hard_EQ2"][b] += wE; bhists["hard_EQ2"][blk, b] += wE; cnts["hard_EQ2"][b] += 1
                    fh_hard_eq2[fb] += wE
        both_lt_Q = (2.0 * hard_e_pair[0] < Q) and (2.0 * hard_e_pair[1] < Q)

        n_fin = 0
        e_fin = 0.0; px_fin = 0.0; py_fin = 0.0; pz_fin = 0.0
        for p in ev:
            if not p.isFinal():
                continue
            n_fin += 1
            en = p.e()
            if i < 200:
                e_fin += en; px_fin += p.px(); py_fin += p.py(); pz_fin += p.pz()
            pz = p.pz(); pt = p.pT()
            th = math.atan2(pt, pz)
            if th < th_min or th >= th_max:
                continue
            b = find_bin(th, b_edges_list)
            fb = find_bin(th, f_edges_list)
            wE = en / EP
            wP = pt / Q
            apid = abs(p.id())
            hists["had_all"][b] += wE; bhists["had_all"][blk, b] += wE; cnts["had_all"][b] += 1
            fh_had[fb] += wE
            hists["had_ptw"][b] += wP; bhists["had_ptw"][blk, b] += wP; cnts["had_ptw"][b] += 1
            if p.isCharged():
                hists["had_chg"][b] += wE; bhists["had_chg"][blk, b] += wE; cnts["had_chg"][b] += 1
            if 100 <= apid < 1000:
                hists["had_meson"][b] += wE; bhists["had_meson"][blk, b] += wE; cnts["had_meson"][b] += 1
            elif apid >= 1000:
                hists["had_baryon"][b] += wE; bhists["had_baryon"][blk, b] += wE; cnts["had_baryon"][b] += 1
            if is_charm_hadron(apid):
                hists["had_charm"][b] += wE; bhists["had_charm"][blk, b] += wE; cnts["had_charm"][b] += 1
                if 2.0 * en < Q:
                    hists["had_charm_EQ2"][b] += wE; bhists["had_charm_EQ2"][blk, b] += wE; cnts["had_charm_EQ2"][b] += 1
            if en < Q:
                hists["had_EQ"][b] += wE; bhists["had_EQ"][blk, b] += wE; cnts["had_EQ"][b] += 1
                if pt > 1.0:
                    hists["had_EQ_pt10"][b] += wE; bhists["had_EQ_pt10"][blk, b] += wE; cnts["had_EQ_pt10"][b] += 1
            if 2.0 * en < Q:
                hists["had_EQ2"][b] += wE; bhists["had_EQ2"][blk, b] += wE; cnts["had_EQ2"][b] += 1
                fh_eq2[fb] += wE
                if both_lt_Q:
                    hists["had_EQ2_from_lt"][b] += wE; bhists["had_EQ2_from_lt"][blk, b] += wE; cnts["had_EQ2_from_lt"][b] += 1
                else:
                    hists["had_EQ2_from_ge"][b] += wE; bhists["had_EQ2_from_ge"][blk, b] += wE; cnts["had_EQ2_from_ge"][b] += 1
                if 100 <= apid < 1000:
                    hists["had_EQ2_mes"][b] += wE; bhists["had_EQ2_mes"][blk, b] += wE; cnts["had_EQ2_mes"][b] += 1
                if pt > 0.5:
                    hists["had_EQ2_pt05"][b] += wE; bhists["had_EQ2_pt05"][blk, b] += wE; cnts["had_EQ2_pt05"][b] += 1
            if pt > 0.5:
                hists["had_pt05"][b] += wE; bhists["had_pt05"][blk, b] += wE; cnts["had_pt05"][b] += 1
            if pt > 1.0:
                hists["had_pt10"][b] += wE; bhists["had_pt10"][blk, b] += wE; cnts["had_pt10"][b] += 1
            if pt > 1.5:
                hists["had_pt15"][b] += wE; bhists["had_pt15"][blk, b] += wE; cnts["had_pt15"][b] += 1
        if n_fin < 2:
            if not replay_original:
                raise RuntimeError("Fewer than two particles after successful hadronization")
            continue
        if i < 200:
            de = max(
                abs(e_fin - se),
                abs(px_fin - ev[0].px()),
                abs(py_fin - ev[0].py()),
                abs(pz_fin - ev[0].pz()),
            ) / max(se, 1.0)
            if de > max_ep_err:
                max_ep_err = de
        n_done += 1
        sum_mult += n_fin

    norm = max(n_done, 1)
    eq2_tot0 = float(hists["had_EQ2"][0])
    return {
        "n_done": n_done, "n_failed": n_failed, "ess_pool": ess,
        "ess_e0": pool_hard["ess_e0"],
        "frac_xg_clipped": frac_xg_clip,
        "eq2_frac_from_ge": float(hists["had_EQ2_from_ge"][0] / max(eq2_tot0, 1e-30)) if eq2_tot0 > 0 else 0.0,
        "mean_mult": sum_mult / norm,
        "mean_hard_kt": kt_sum / norm,
        "max_ep_rel_err": max_ep_err,
        "thetas": th_ctr.tolist(),
        "band_edges": band_edges.tolist(),
        "th2_sigma": {k: (th_ctr**2 * v / (norm * dth2)).tolist() for k, v in hists.items()},
        "block_th2_sigma": {k: (th_ctr[None, :]**2 * v / ((norm / n_blk) * dth2[None, :])).tolist() for k, v in bhists.items()},
        "pool_hard_th2_sigma": {k: pool_hard[k] for k in ("hard_qq", "hard_EQ2", "hard_ptw")},
        "det_hard_EQ2_bands": det_eq2,
        "counts": {k: v.tolist() for k, v in cnts.items()},
        "raw_band0_per_evt": {k: float(v[0] / norm) for k, v in hists.items()},
        "fine_thetas": f_ctr.tolist(),
        "fine_hard_qq": (f_ctr**2 * fh_hard / (norm * f_dth2)).tolist(),
        "fine_hard_EQ2": (f_ctr**2 * fh_hard_eq2 / (norm * f_dth2)).tolist(),
        "fine_had_all": (f_ctr**2 * fh_had / (norm * f_dth2)).tolist(),
        "fine_had_EQ2": (f_ctr**2 * fh_eq2 / (norm * f_dth2)).tolist(),
    }


def summarize_pair(res_p, res_au, obs_key="had_all", hard_ref="hard_qq"):
    """Sum-normalized shape ratio across the 3 angle bands with 10-block jackknife MC errors."""
    yp = np.array(res_p["th2_sigma"][obs_key])
    ya = np.array(res_au["th2_sigma"][obs_key])
    cp = np.array(res_p["counts"][obs_key])
    ca = np.array(res_au["counts"][obs_key])
    hp_pool = np.array(res_p["pool_hard_th2_sigma"][hard_ref])
    ha_pool = np.array(res_au["pool_hard_th2_sigma"][hard_ref])
    if hard_ref == "hard_EQ2":
        hp = np.array(res_p["det_hard_EQ2_bands"])
        ha = np.array(res_au["det_hard_EQ2_bands"])
    else:
        hp = hp_pool
        ha = ha_pool

    bg_p = float(res_p["raw_band0_per_evt"][obs_key] / max(res_p["raw_band0_per_evt"][hard_ref], 1e-30))
    bg_au = float(res_au["raw_band0_per_evt"][obs_key] / max(res_au["raw_band0_per_evt"][hard_ref], 1e-30))

    ap = float(np.sum(yp)); aa = float(np.sum(ya))
    ahp = float(np.sum(hp)); aha = float(np.sum(ha))
    ahp_pl = float(np.sum(hp_pool)); aha_pl = float(np.sum(ha_pool))
    Rh_lo = float((ha[0] / max(aha, 1e-30)) / max(hp[0] / max(ahp, 1e-30), 1e-30)) if (ahp > 1e-30 and aha > 1e-30 and hp[0] > 1e-30) else None
    Rh_pool_lo = float((ha_pool[0] / max(aha_pl, 1e-30)) / max(hp_pool[0] / max(ahp_pl, 1e-30), 1e-30)) if (ahp_pl > 1e-30 and aha_pl > 1e-30 and hp_pool[0] > 1e-30) else None

    if ap <= 1e-30 or aa <= 1e-30 or cp[0] < 15 or ca[0] < 15:
        return {
            "R_lo": None, "R_lo_err": None, "R_mid": None, "R_hi": None,
            "Rh_lo": Rh_lo, "Rh_pool_lo": Rh_pool_lo,
            "dilution_factor": None, "D_surv_err": None, "D_TV": None,
            "cnt_p_lo": int(cp[0]), "cnt_au_lo": int(ca[0]),
            "raw_p_lo": res_p["raw_band0_per_evt"][obs_key],
            "raw_au_lo": res_au["raw_band0_per_evt"][obs_key],
            "bg_over_sig": bg_p, "bg_over_sig_au": bg_au,
            "ess_e0_p": res_p["ess_e0"], "ess_e0_au": res_au["ess_e0"],
            "frac_xg_clipped_p": res_p["frac_xg_clipped"],
            "frac_xg_clipped_au": res_au["frac_xg_clipped"],
            "eq2_frac_from_ge_p": res_p["eq2_frac_from_ge"],
            "eq2_frac_from_ge_au": res_au["eq2_frac_from_ge"],
        }
    ynp = yp / ap; yna = ya / aa
    R_lo = float(yna[0] / max(ynp[0], 1e-30))
    R_mid = float(yna[1] / max(ynp[1], 1e-30)) if (cp[1] >= 10 and ca[1] >= 10) else None
    R_hi = float(yna[-1] / max(ynp[-1], 1e-30)) if (cp[-1] >= 10 and ca[-1] >= 10) else None
    dil = float((1.0 - R_lo) / (1.0 - Rh_lo)) if (Rh_lo is not None and abs(1.0 - Rh_lo) > 0.02) else None
    dtv = float(0.5 * np.sum(np.abs(yna - ynp)))

    # 10-block leave-one-out jackknife MC 1-sigma uncertainty on R_lo and D_surv
    bp = np.array(res_p["block_th2_sigma"][obs_key])
    ba = np.array(res_au["block_th2_sigma"][obs_key])
    n_blk = bp.shape[0]
    sp = np.sum(bp, axis=0); sa = np.sum(ba, axis=0)
    jk = []
    for j in range(n_blk):
        pj = sp - bp[j]; aj = sa - ba[j]
        apj = float(np.sum(pj)); aaj = float(np.sum(aj))
        if apj > 1e-30 and aaj > 1e-30 and pj[0] > 1e-30:
            jk.append((aj[0] / aaj) / (pj[0] / apj))
    if len(jk) >= 3:
        jka = np.array(jk)
        r_err = float(math.sqrt((len(jka) - 1.0) / len(jka) * np.sum((jka - np.mean(jka)) ** 2)))
    else:
        r_err = None
    d_err = float(r_err / abs(1.0 - Rh_lo)) if (r_err is not None and Rh_lo is not None and abs(1.0 - Rh_lo) > 0.02) else None

    return {
        "R_lo": R_lo, "R_lo_err": r_err, "R_mid": R_mid, "R_hi": R_hi,
        "Rh_lo": Rh_lo, "Rh_pool_lo": Rh_pool_lo,
        "dilution_factor": dil, "D_surv_err": d_err, "D_TV": dtv,
        "cnt_p_lo": int(cp[0]), "cnt_au_lo": int(ca[0]),
        "raw_p_lo": res_p["raw_band0_per_evt"][obs_key],
        "raw_au_lo": res_au["raw_band0_per_evt"][obs_key],
        "bg_over_sig": bg_p, "bg_over_sig_au": bg_au,
        "ess_e0_p": res_p["ess_e0"], "ess_e0_au": res_au["ess_e0"],
        "frac_xg_clipped_p": res_p["frac_xg_clipped"],
        "frac_xg_clipped_au": res_au["frac_xg_clipped"],
        "eq2_frac_from_ge_p": res_p["eq2_frac_from_ge"],
        "eq2_frac_from_ge_au": res_au["eq2_frac_from_ge"],
    }


def run_native_pythia_dis_check(n_events=50000):
    out = {}
    edges = np.array([0.10, 0.25, 0.50, 1.00])
    dth2 = edges[1:] ** 2 - edges[:-1] ** 2
    th_ctr = np.sqrt(edges[:-1] * edges[1:])
    for (tag, kT_hard, dip_rec) in [
        ("native_default", 1.0, "on"),
        ("native_kT0", 0.0, "on"),
        ("native_kT18", 1.8, "on"),
        ("native_dipOff", 1.0, "off"),
    ]:
        py = pythia8mc.Pythia("", False)
        py.readString("Print:quiet = on")
        py.readString("Beams:frameType = 2")
        py.readString("Beams:idA = 11")
        py.readString("Beams:idB = 2212")
        py.readString("Beams:eA = 18.")
        py.readString("Beams:eB = 275.")
        py.readString("WeakBosonExchange:ff2ff(t:gmZ) = on")
        py.readString("PhaseSpace:Q2Min = 8.0")
        py.readString("PDF:lepton = off")
        py.readString(f"SpaceShower:dipoleRecoil = {dip_rec}")
        py.readString(f"BeamRemnants:primordialKThard = {kT_hard}")
        py.readString("Random:setSeed = on")
        py.readString("Random:seed = 123")
        py.init()
        h_all = np.zeros(3); h_eq2 = np.zeros(3); n_sel = 0
        for _ in range(n_events):
            if not py.next():
                continue
            e_in = py.event[1]; p_in = py.event[2]
            e_out = next((p for p in py.event if p.id() == 11 and p.isFinal()), None)
            if e_out is None:
                continue
            q = [e_in.e() - e_out.e(), e_in.px() - e_out.px(), e_in.py() - e_out.py(), e_in.pz() - e_out.pz()]
            Q2 = -(q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2)
            pq = p_in.e() * q[0] - p_in.px() * q[1] - p_in.py() * q[2] - p_in.pz() * q[3]
            if Q2 <= 0 or pq <= 0:
                continue
            xB = Q2 / (2.0 * pq)
            if not (0.0008 <= xB <= 0.006 and 8.0 <= Q2 <= 25.0):
                continue
            Q = math.sqrt(Q2)
            Pb = [2.0 * xB * p_in.e() + q[0], 2.0 * xB * p_in.px() + q[1], 2.0 * xB * p_in.py() + q[2], 2.0 * xB * p_in.pz() + q[3]]
            bx, by, bz = -Pb[1] / Pb[0], -Pb[2] / Pb[0], -Pb[3] / Pb[0]
            b2 = bx * bx + by * by + bz * bz
            if b2 >= 1.0:
                continue
            gam = 1.0 / math.sqrt(1.0 - b2)
            def boost(e, px, py_, pz):
                bp = bx * px + by * py_ + bz * pz
                c = ((gam - 1.0) * bp / b2 + gam * e) if b2 > 1e-18 else e
                return gam * (e + bp), px + c * bx, py_ + c * by, pz + c * bz
            Ep_b, Ppx, Ppy, Ppz = boost(p_in.e(), p_in.px(), p_in.py(), p_in.pz())
            Pnorm = math.sqrt(Ppx * Ppx + Ppy * Ppy + Ppz * Ppz)
            uh = (Ppx / Pnorm, Ppy / Pnorm, Ppz / Pnorm)
            n_sel += 1
            for p in py.event:
                if not p.isFinal() or p.id() == 11:
                    continue
                eh, hx, hy, hz = boost(p.e(), p.px(), p.py(), p.pz())
                pdot = hx * uh[0] + hy * uh[1] + hz * uh[2]
                pt = math.sqrt(max(hx * hx + hy * hy + hz * hz - pdot * pdot, 0.0))
                th = math.atan2(pt, pdot)
                if 0.10 <= th < 1.00:
                    b = 0 if th < 0.25 else (1 if th < 0.50 else 2)
                    h_all[b] += eh / Ep_b
                    if 2.0 * eh < Q:
                        h_eq2[b] += eh / Ep_b
        if n_sel > 0:
            v_all = th_ctr**2 * h_all / (n_sel * dth2)
            v_eq2 = th_ctr**2 * h_eq2 / (n_sel * dth2)
            out[tag] = {
                "n_sel": n_sel,
                "had_all_bands": v_all.tolist(),
                "had_EQ2_bands": v_eq2.tolist(),
                "ratio_lo_hi_all": float(v_all[0] / max(v_all[-1], 1e-30)),
                "ratio_lo_hi_EQ2": float(v_eq2[0] / max(v_eq2[-1], 1e-30)),
            }
            print(f"  {tag:15s}: n_sel={n_sel:4d}, raw_all[0]={h_all[0]/n_sel:.2e}, lo/hi(all)={out[tag]['ratio_lo_hi_all']:.3f}, lo/hi(EQ2)={out[tag]['ratio_lo_hi_EQ2']:.3f}")
    return out


def original_sample(*args, **kwargs):
    """Historical data replay only. No new estimates use this event selection."""
    return run_event_sample(*args, **kwargs, replay_original=True)


def block_replay(sample):
    """Sufficient statistics for the original conditional, within-run jackknife."""
    return {k: sample["block_th2_sigma"][k] for k in ("had_all", "had_EQ2")}


def main(central_replay=False):
    replay = {}
    t0 = time.time()
    rng = np.random.default_rng(20261225)
    out = {}

    py_def = make_pythia(seed=101, tune="monash", fsr_mode="default", cr_mode=0)
    py_hard = make_pythia(seed=202, tune="hard", fsr_mode="default", cr_mode=0)
    py_soft = make_pythia(seed=303, tune="soft", fsr_mode="default", cr_mode=0)
    py_fsr15 = make_pythia(seed=404, tune="monash", fsr_mode="pTmin15", cr_mode=0)
    py_fsroff = make_pythia(seed=505, tune="monash", fsr_mode="off", cr_mode=0)
    py_cr1 = make_pythia(seed=606, tune="monash", fsr_mode="default", cr_mode=1)
    # Physical charm tagging: disable ONLY weak decays of ground-state charm hadrons (D* & light resonances decay!)
    py_charm = make_pythia(seed=707, tune="monash", fsr_mode="default", cr_mode=0, decay="charm_weak_off")
    # Sensitivity cross-check: disable all hadron decays
    py_charm_alloff = make_pythia(seed=808, tune="monash", fsr_mode="default", cr_mode=0, decay="off")

    # ------------------------------------------------------------------
    # 1. Benchmark vs eHIJING (2609.04964 Fig. 3): 18x110 GeV, xB=3e-3, Q2=18, theta in [0.2, 1.0]
    # ------------------------------------------------------------------
    print("=== 1. Benchmark vs eHIJING (2609.04964 Fig. 3): 18x110 GeV, xB=3e-3, Q2=18, xg<0.01 ===")
    eh_edges = np.array([0.20, 0.35, 0.60, 1.00])
    eh_p = original_sample(rng, py_def, _Fp_asc, 18.0, 3e-3, 89.0**2, 10000, x_g_max=0.01, band_edges=eh_edges)
    eh_au = original_sample(rng, py_def, _Fau10_asc, 18.0, 3e-3, 89.0**2, 10000, x_g_max=0.01, band_edges=eh_edges)
    print(f"  ESS(p)={eh_p['ess_pool']:.0f}, ESS(Au)={eh_au['ess_pool']:.0f}, <kT>(p/Au)={eh_p['mean_hard_kt']:.3f}/{eh_au['mean_hard_kt']:.3f}, max_ep_err={max(eh_p['max_ep_rel_err'], eh_au['max_ep_rel_err']):.2e}")
    eh_sum = {}
    for obs in ["hard_qq", "hard_EQ2", "had_all", "had_chg", "had_meson", "had_baryon", "had_EQ", "had_EQ2", "had_pt05", "had_pt10", "had_ptw"]:
        hr = "hard_EQ2" if "EQ" in obs else ("hard_ptw" if obs == "had_ptw" else "hard_qq")
        s = summarize_pair(eh_p, eh_au, obs, hard_ref=hr)
        eh_sum[obs] = s
        print(f"  {obs:11s}: R([.2,.35])={s['R_lo']}, R([.6,1])={s['R_hi']}, D_surv={s['dilution_factor']}, bg/sig={s['bg_over_sig']:.1f}, D_TV={s['D_TV']}")
    out["ehijing_benchmark_89GeV"] = {"summary": eh_sum, "fine_thetas": eh_p["fine_thetas"], "fine_hard_p": eh_p["fine_hard_qq"], "fine_hard_au": eh_au["fine_hard_qq"], "fine_had_p": eh_p["fine_had_all"], "fine_had_au": eh_au["fine_had_all"]}

    # ------------------------------------------------------------------
    # 2. Systematic hadronization & remnant sweep at EIC 140 GeV (xB=1e-3, Q2=10, xg<0.01)
    # ------------------------------------------------------------------
    print("\n=== 2. Remnant & Hadronization Systematics: EIC 140 GeV (xB=1e-3, Q2=10, 3 bands [.1,.25,.5,1]) ===")
    variants = [
        ("baseline_beta05_1",  py_def,    _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, True),
        ("rem_hard_beta3_1",   py_def,    _Fau10_asc, (3.0, 1.0), "octet",   0.0, 0.0, False, True),
        ("rem_soft_beta1_3",   py_def,    _Fau10_asc, (1.0, 3.0), "octet",   0.0, 0.0, False, True),
        ("color_singlet",      py_def,    _Fau10_asc, (0.5, 1.0), "singlet", 0.0, 0.0, False, True),
        ("rem_kT_0p5_sym",     py_def,    _Fau10_asc, (0.5, 1.0), "octet",   0.5, 0.5, False, True),
        ("rem_kT_1p0_sym",     py_def,    _Fau10_asc, (0.5, 1.0), "octet",   1.0, 1.0, False, True),
        ("rem_kT_Au_asym03",   py_def,    _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.3, False, True),
        ("target_gluon_isr",   py_def,    _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, True,  True),
        ("lund_hard",          py_hard,   _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, True),
        ("lund_soft",          py_soft,   _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, True),
        ("fsr_pTmin15",        py_fsr15,  _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, True),
        ("fsr_off",            py_fsroff, _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, False),
        ("cr_mode1",           py_cr1,    _Fau10_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, True),
        ("cA_0p5_weak_sat",    py_def,    _Fau05_asc, (0.5, 1.0), "octet",   0.0, 0.0, False, True),
    ]
    eic_sys = {}
    for (name, pyobj, fautab, rb, cm, sp, sa, gis, fon) in variants:
        atag = "Au05" if fautab is _Fau05_asc else "Au10"
        rp = original_sample(rng, pyobj, _Fp_asc, 10.0, 1e-3, 140.0**2, 10000, x_g_max=0.01, rem_beta=rb, color_mode=cm, sigma_rem=sp, isr_gluon=gis, fsr_on=fon, cache_tag="p")
        ra = original_sample(rng, pyobj, fautab, 10.0, 1e-3, 140.0**2, 10000, x_g_max=0.01, rem_beta=rb, color_mode=cm, sigma_rem=sa, isr_gluon=gis, fsr_on=fon, cache_tag=atag)
        entry = {"mean_mult_p": rp["mean_mult"], "mean_mult_au": ra["mean_mult"], "max_ep_err": max(rp["max_ep_rel_err"], ra["max_ep_rel_err"])}
        for obs in ["hard_qq", "hard_EQ2", "had_all", "had_chg", "had_meson", "had_baryon", "had_EQ", "had_EQ2", "had_EQ2_mes", "had_EQ2_from_lt", "had_EQ2_from_ge", "had_pt05", "had_pt10", "had_ptw"]:
            hr = "hard_EQ2" if "EQ" in obs else ("hard_ptw" if obs == "had_ptw" else "hard_qq")
            entry[obs] = summarize_pair(rp, ra, obs, hard_ref=hr)
        eic_sys[name] = entry
        if name in ("baseline_beta05_1", "cA_0p5_weak_sat"):
            replay[name] = {"p": block_replay(rp), "au": block_replay(ra)}

        print(f"  {name:18s}: hard={entry['hard_qq']['R_lo']:.3f}(EQ2={entry['hard_EQ2']['R_lo']:.3f}), "
              f"all={entry['had_all']['R_lo']:.3f}(D={entry['had_all']['dilution_factor']:.2f}), "
              f"EQ2={entry['had_EQ2']['R_lo']:.3f}(D={entry['had_EQ2']['dilution_factor']:.2f}, bg={entry['had_EQ2']['bg_over_sig']:.0f}x), "
              f"mes={entry['had_meson']['R_lo']:.3f}, pt05={entry['had_pt05']['R_lo']:.3f}, mult={rp['mean_mult']:.1f}")
    out["eic_140_systematics"] = eic_sys

    # ------------------------------------------------------------------
    # 3. Facility comparison: EIC (140) vs HERA (318) vs LHeC (1300) vs FCC-eh (3464)
    # ------------------------------------------------------------------
    print("\n=== 3. Facility comparison (band [.10,.25] vs [.50,1.00]; octet vs singlet vs cA=0.5) ===")
    fac_out = {}
    for (tag, sqs, xB, Q2, xgmax) in FACILITIES:
        rp = original_sample(rng, py_def, _Fp_asc, Q2, xB, sqs**2, 10000, x_g_max=xgmax, color_mode="octet", cache_tag=f"f_{tag}_p")
        ra = original_sample(rng, py_def, _Fau10_asc, Q2, xB, sqs**2, 10000, x_g_max=xgmax, color_mode="octet", cache_tag=f"f_{tag}_au")
        rp_s = original_sample(rng, py_def, _Fp_asc, Q2, xB, sqs**2, 10000, x_g_max=xgmax, color_mode="singlet", cache_tag=f"f_{tag}_p")
        ra_s = original_sample(rng, py_def, _Fau10_asc, Q2, xB, sqs**2, 10000, x_g_max=xgmax, color_mode="singlet", cache_tag=f"f_{tag}_au")
        ra_c05 = original_sample(rng, py_def, _Fau05_asc, Q2, xB, sqs**2, 10000, x_g_max=xgmax, color_mode="octet", cache_tag=f"f_{tag}_c05")
        res_f = {}
        for obs in ["hard_qq", "hard_EQ2", "had_all", "had_meson", "had_EQ", "had_EQ2", "had_EQ2_from_lt", "had_EQ2_from_ge", "had_EQ2_pt05", "had_EQ_pt10", "had_pt05", "had_pt10", "had_ptw"]:
            hr = "hard_EQ2" if "EQ" in obs else ("hard_ptw" if obs == "had_ptw" else "hard_qq")
            res_f[obs] = summarize_pair(rp, ra, obs, hard_ref=hr)
            res_f[obs + "_singlet"] = summarize_pair(rp_s, ra_s, obs, hard_ref=hr)
            res_f[obs + "_cA05"] = summarize_pair(rp, ra_c05, obs, hard_ref=hr)
        fac_out[tag] = {"sqrt_s": sqs, "xB": xB, "Q2": Q2, "mult_p": rp["mean_mult"], "obs": res_f}
        print(f"  {tag:22s}: hEQ2={res_f['hard_EQ2']['R_lo']:.3f}, all={res_f['had_all']['R_lo']:.3f}(s={res_f['had_all_singlet']['R_lo']:.3f}), "
              f"EQ2={res_f['had_EQ2']['R_lo']:.3f}(s={res_f['had_EQ2_singlet']['R_lo']:.3f}, bg={res_f['had_EQ2']['bg_over_sig']:.0f}x), "
              f"EQ2pt05={res_f['had_EQ2_pt05']['R_lo']}")
        if tag == CENTRAL:
            replay["facility"] = {k: block_replay(v) for k, v in
                                  (("p", rp), ("au10", ra), ("au05", ra_c05))}
            (HERE / "historical_blocks.json").write_text(
                json.dumps(replay, indent=2, allow_nan=False) + "\n")
            if central_replay:
                print("Saved both 10k comparisons in historical_blocks.json")
                return
    out["facility_scan"] = fac_out

    # ------------------------------------------------------------------
    # 4. fixed-scale GBW test (GBW dipole at fixed Q=10 GeV, sqrt(s)=1300 GeV, xB=1e-4)
    # ------------------------------------------------------------------
    print("\n=== 4. fixed-scale GBW test (Q=10 GeV, xB=1e-4, sqrt(s)=1300 GeV, Qs_p=0.8 GeV vs Qs_A=1.6..5.0 GeV) ===")
    tab_gbw_p = make_gbw_tab(0.8**2)
    rp_q = original_sample(rng, py_def, tab_gbw_p, 100.0, 1e-4, 1300.0**2, 10000, x_g_max=0.01, color_mode="octet", cache_tag="gbw_p")
    rp_qs = original_sample(rng, py_def, tab_gbw_p, 100.0, 1e-4, 1300.0**2, 10000, x_g_max=0.01, color_mode="singlet", cache_tag="gbw_p")
    gbw_rows = []
    for QsA in [1.6, 2.5, 3.5, 5.0]:
        tab_a = make_gbw_tab(QsA**2)
        ra_q = original_sample(rng, py_def, tab_a, 100.0, 1e-4, 1300.0**2, 10000, x_g_max=0.01, color_mode="octet", cache_tag=f"gbw_{QsA}")
        ra_qs = original_sample(rng, py_def, tab_a, 100.0, 1e-4, 1300.0**2, 10000, x_g_max=0.01, color_mode="singlet", cache_tag=f"gbw_{QsA}")
        row = {"QsA": QsA, "QsA_over_Q": QsA / 10.0}
        for obs in ["hard_qq", "hard_EQ2", "had_all", "had_EQ2", "had_EQ2_from_lt", "had_EQ2_from_ge", "had_EQ2_pt05", "had_EQ_pt10", "had_pt10"]:
            hr = "hard_EQ2" if "EQ" in obs else "hard_qq"
            row[obs] = summarize_pair(rp_q, ra_q, obs, hard_ref=hr)
            row[obs + "_singlet"] = summarize_pair(rp_qs, ra_qs, obs, hard_ref=hr)
        gbw_rows.append(row)
        print(f"  QsA={QsA:.1f} GeV: hEQ2_det={row['hard_EQ2']['Rh_lo']:.3f}(pl={row['hard_EQ2']['Rh_pool_lo']:.3f}, ess={row['hard_EQ2']['ess_e0_au']:.0f}), "
              f"had_all={row['had_all']['R_lo']:.3f}(D={row['had_all']['dilution_factor']}), "
              f"had_EQ2={row['had_EQ2']['R_lo']:.3f}+-{row['had_EQ2']['R_lo_err']:.3f}(D={row['had_EQ2']['dilution_factor']:.3f}, s={row['had_EQ2_singlet']['R_lo']:.3f}, bg_p={row['had_EQ2']['bg_over_sig']:.0f}x, bg_au={row['had_EQ2']['bg_over_sig_au']:.0f}x), "
              f"EQ2pt05={row['had_EQ2_pt05']['R_lo']:.3f}(D={row['had_EQ2_pt05']['dilution_factor']:.3f})")
    out["gbw_fixed_scales"] = gbw_rows

    # ------------------------------------------------------------------
    # 5. Dedicated charm-tagged (gamma* g* -> c cbar, D-meson tagged) NEC test
    # ------------------------------------------------------------------
    print("\n=== 5. Charm-tagged (weak charm decays off; all-decay-off cross-check at LHeC 30k) ===")
    charm_out = {}
    for (tag, sqs, xB, Q2, xgmax, nev, pyobj) in [
        ("EIC_140_c_Q10",                140.0,  1e-3,  10.0, 0.030, 10000, py_charm),
        ("HERA_318_c_Q25",               318.0,  1e-3,  25.0, 0.030, 10000, py_charm),
        ("LHeC_1300_c_Q100",            1300.0,  1e-4, 100.0, 0.015, 30000, py_charm),
        ("LHeC_1300_c_Q100_allDecayOff",1300.0,  1e-4, 100.0, 0.015, 30000, py_charm_alloff),
    ]:
        ctag = f"c_{tag.replace('_allDecayOff', '')}_{nev}"
        rp = original_sample(rng, pyobj, _Fp_asc, Q2, xB, sqs**2, nev, mf=1.4, flavor_mode="charm", x_g_max=xgmax, cache_tag=f"{ctag}_p")
        ra = original_sample(rng, pyobj, _Fau10_asc, Q2, xB, sqs**2, nev, mf=1.4, flavor_mode="charm", x_g_max=xgmax, cache_tag=f"{ctag}_au")
        rp_s = original_sample(rng, pyobj, _Fp_asc, Q2, xB, sqs**2, nev, mf=1.4, flavor_mode="charm", x_g_max=xgmax, color_mode="singlet", cache_tag=f"{ctag}_p")
        ra_s = original_sample(rng, pyobj, _Fau10_asc, Q2, xB, sqs**2, nev, mf=1.4, flavor_mode="charm", x_g_max=xgmax, color_mode="singlet", cache_tag=f"{ctag}_au")
        entry = {"n_events": nev}
        for obs in ["hard_qq", "hard_EQ2", "had_all", "had_charm", "had_charm_EQ2", "had_EQ2"]:
            hr = "hard_EQ2" if "EQ" in obs else "hard_qq"
            entry[obs] = summarize_pair(rp, ra, obs, hard_ref=hr)
            entry[obs + "_singlet"] = summarize_pair(rp_s, ra_s, obs, hard_ref=hr)
        charm_out[tag] = entry
        ce = entry["had_charm_EQ2"]
        print(f"  {tag:28s}: hcc={entry['hard_qq']['Rh_lo']:.3f}(hEQ2_det={entry['hard_EQ2']['Rh_lo']}), "
              f"D={entry['had_charm']['R_lo']:.3f}(s={entry['had_charm_singlet']['R_lo']:.3f}, bg={entry['had_charm']['bg_over_sig']:.2f}, cnt={entry['had_charm']['cnt_p_lo']}), "
              f"D_EQ2={ce['R_lo']}+-{ce['R_lo_err']}(D={ce['dilution_factor']}, cnt={ce['cnt_p_lo']}/{ce['cnt_au_lo']})")
    out["charm_tagged"] = charm_out

    # ------------------------------------------------------------------
    # 6. MC statistics convergence check at EIC_140 (xB=1e-3, Q2=10)
    # ------------------------------------------------------------------
    print("\n=== 6. MC statistics convergence check (EIC 140 GeV, xB=1e-3, Q2=10, band [.10,.25]) ===")
    mc_conv = []
    for n_ev in [5000, 10000, 20000, 40000]:
        rp = original_sample(rng, py_def, _Fp_asc, 10.0, 1e-3, 140.0**2, n_ev, x_g_max=0.01)
        ra = original_sample(rng, py_def, _Fau10_asc, 10.0, 1e-3, 140.0**2, n_ev, x_g_max=0.01)
        s_h = summarize_pair(rp, ra, "hard_qq")
        s_he = summarize_pair(rp, ra, "hard_EQ2", hard_ref="hard_EQ2")
        s_a = summarize_pair(rp, ra, "had_all")
        s_e = summarize_pair(rp, ra, "had_EQ2", hard_ref="hard_EQ2")
        mc_conv.append({
            "n_events": n_ev, "R_hard": s_h["R_lo"], "R_hard_EQ2": s_he["R_lo"],
            "R_had_all": s_a["R_lo"], "R_had_EQ2": s_e["R_lo"], "D_EQ2": s_e["dilution_factor"],
        })
        print(f"  N={n_ev:5d}: R_hard={s_h['R_lo']:.3f}, R_hard_EQ2={s_he['R_lo']:.3f}, R_all={s_a['R_lo']:.3f}, R_EQ2={s_e['R_lo']:.3f}")
    out["mc_convergence"] = mc_conv

    # ------------------------------------------------------------------
    # 7. Native Pythia 8.319 e+p DIS validation cross-check
    # ------------------------------------------------------------------
    print("\n=== 7. Native Pythia 8.319 e+p DIS cross-check (18x275 GeV) ===")
    out["native_pythia_dis"] = run_native_pythia_dis_check(n_events=60000)

    out["scope"] = 'Historical controls only. R_lo_err uses ten blocks within one sample. Disconnected singlet outputs are counterfactual. The revised octet estimates use separate independent batches and require successful hadronization.'
    with open(HERE / "pythia_nec_results.json", "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nDone in {time.time()-t0:.1f}s -> pythia_nec_results.json")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--central-replay", action="store_true",
                        help="Stop once the two historical 10k block comparisons are reproduced.")
    main(parser.parse_args().central_replay)
