"""Finite-imbalance projections of the analytic model, at fixed |P| and z=1/2.

Use the same dN0, dN2 as the slice scan. Integrate unnormalised yields and
second moments over q dq dtheta, then form an RMS for each target. The
analytic hadron and fiducial projections are proxies with cuts on the
effective partons. No jet finding, hadron selection or event generator here.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import j0, jv, ndtr, roots_legendre

from cgc_core import (CiBKDipole, build_sudakov_interp, compute_qt_spectrum,
                      precompute_ogata, solve_kc_rcbk, woods_saxon_au_profiles,
                      ww_interpolator_from_N)

HERE = Path(__file__).resolve().parent
WINDOW = 0.3 * math.pi
CHANNELS = ("dijet_R04", "dijet_R08", "dihadron", "fiducial_deta3")
QMIN = 0.02   # GeV, same lower cut as the event generator


@dataclass(frozen=True)
class Settings:
    # Both effective parton magnitudes must lie in [(1-h)P, (1+h)P].
    h: float = 0.25
    qmax_over_P: float = 0.85
    nq: int = 64     # per panel
    nt: int = 40     # azimuth nodes
    nr: int = 6      # per radial interpolation interval
    nb: int = 220    # Sudakov interpolation knots
    nw: int = 500    # dipole interpolation knots


@dataclass(frozen=True)
class Point:
    sqrt_s: float = 90.0
    Q2: float = 4.0
    y: float = 0.85
    P: float = 4.0

    @property
    def xg(self):
        return (self.Q2 + 4*self.P**2)/(self.y*self.sqrt_s**2)

    @property
    def xB(self):
        return self.Q2/(self.y*self.sqrt_s**2)


DEFAULT = Settings()
MID = Point()


def unit_rule(n):
    x, w = roots_legendre(n)
    return (x + 1)/2, w/2


def truncated_moments(a, sigma):
    """Integrals of 1 and x^2 over |x|<=WINDOW for x ~ N(a,sigma^2)."""
    if sigma == 0:
        accepted = (a <= WINDOW).astype(float)
        return accepted, a*a*accepted
    lo, hi = (-WINDOW-a)/sigma, (WINDOW-a)/sigma
    gl, gh = (np.exp(-0.5*t*t)/math.sqrt(2*math.pi) for t in (lo, hi))
    prob = ndtr(hi) - ndtr(lo)
    moment = ((a*a + sigma*sigma)*prob + 2*a*sigma*(gl-gh)
              + sigma*sigma*(lo*gl-hi*gh))
    return prob, moment


@lru_cache(maxsize=32)
def phase_space(P, cfg, sigma):
    """Return q, q dq, and angular integrals for the two Fourier components.

    Write k1 = P + q/2 and k2 = -P + q/2 as vectors. In the first quadrant
    p1>=p2. The cuts impose a maximum on cos(theta) from p1<=high and
    p2>=low. The other quadrants give equal moments. Split at q=2*h*P
    and square the integration variable above it to resolve acos near 1.
    """
    qmax = cfg.qmax_over_P*P
    low, high = (1-cfg.h)*P, (1+cfg.h)*P
    if not (0 < cfg.h < 1 and QMIN < qmax < 2*P):
        raise ValueError("Invalid symmetric cuts or q maximum")
    u, w = unit_rule(cfg.nq)
    split = min(qmax, max(QMIN, 2*cfg.h*P))
    q = QMIN + (split-QMIN)*u
    dq = (split-QMIN)*w
    if qmax > split:
        q = np.r_[q, split + (qmax-split)*u**2]
        dq = np.r_[dq, 2*u*(qmax-split)*w]
    common = P*P + q*q/4
    cmax = np.minimum(high**2-common, common-low**2)/(P*q)
    tmin = np.arccos(np.clip(cmax, 0.0, 1.0))
    u, w = unit_rule(cfg.nt)
    span = math.pi/2 - tmin
    theta = tmin[:, None] + span[:, None]*u
    da = 4*span[:, None]*w
    a = np.arctan2(P*q[:, None]*np.sin(theta), P*P-q[:, None]**2/4)
    m0, m2 = truncated_moments(a, sigma)
    harmonic = 2*np.cos(2*theta)
    def moments(y):
        return np.sum(da*y, axis=1), np.sum(da*harmonic*y, axis=1)
    return q, q*dq, moments(m0), moments(m2), np.clip(cmax, 0., 1.)


@lru_cache(maxsize=12)
def direct_hankel(P, cfg):
    """Independent Hankel rule, including the low-q region.

    Integrate from 0 to the ciBK interpolation cutoff (80 GeV^-1) in
    panels at the Sudakov knots. Use linear r in each panel. The short
    first panel includes r=0 in its support, never at a quadrature node.
    """
    q = phase_space(P, cfg, 0.0)[0]
    edges = np.geomspace(1e-4, 120.0, cfg.nb)
    edges = np.r_[0., edges[edges < 80.], 80.]
    u, w = unit_rule(cfg.nr)
    dr = np.diff(edges)[:, None]
    r = (edges[:-1, None] + dr*u).ravel()
    weights = r*(dr*w).ravel()/(2*math.pi)
    qr = q[:, None]*r
    matrices = {0: j0(qr)*weights, 2: jv(2, qr)*weights}
    def transform(f, nu):
        return matrices[nu] @ f(r)
    return transform


def spectra(pair, point, channel, cfg=DEFAULT, ogata=None, **changes):
    """Evaluate the model at the quadrature nodes, or interpolate old tables.

    The Ogata check uses the same 150 q nodes as the original benchmarks.
    """
    P = point.P
    mode = channel.split('_')[0]
    jet = mode == 'dijet'
    R = 0.8 if channel == 'dijet_R08' else 0.4
    kw = dict(g2_np=0.84, b_max=1.5, n_b=cfg.nb, R_jet=R)
    if jet:
        kw.update(g_Lambda=0.10)
    elif mode == 'dihadron':
        kw.update(zeta_pair=(0.60, 0.50), pT_frag_sq=0.18)
    elif mode == 'fiducial':
        kw.update(g_Lambda=0.10, delta_eta=3., clamp_kernel=True)
    elif mode != 'none':
        raise ValueError(mode)
    kw.update(changes)
    sud = build_sudakov_interp(P, math.sqrt(point.Q2)/(2*P), mode=mode, **kw)
    q = phase_space(P, cfg, 0.0)[0]
    if ogata is None:
        qtab = q
        args = (None,)*4
        radial = direct_hankel(P, cfg)
    else:
        n, step, nq = ogata
        qtab = np.geomspace(QMIN, max(8., 2.1*P), nq)
        args = (*precompute_ogata(0, n, step), *precompute_ogata(2, n, step))
        radial = None

    def target(ww):
        s = compute_qt_spectrum(
            ww, sud, qtab, *args, point.sqrt_s, point.Q2, point.xB, P,
            R_jet=R, mode=mode, include_nlo_coeff=jet or mode == 'dihadron',
            include_h0=mode in ('dijet','dihadron'), c_scale=kw.get('c_scale', 1.0),
            radial_transform=radial, clip_dN0=False)
        f0 = s['dN0']
        f2 = s['dN2'] if jet else np.zeros_like(f0)
        if ogata is not None:
            f0, f2 = np.interp(q, qtab, f0), np.interp(q, qtab, f2)
        return f0, f2
    return tuple(target(ww) for ww in pair)


def integrate(spec, P, cfg, sigma, harmonic=True):
    q, weight, m0, m2, cmax = phase_space(P, cfg, sigma)
    def target(f0, f2):
        if not harmonic:
            f2 = np.zeros_like(f0)
        # At each q the accepted cos(2 theta) runs from -1 to 2*cmax^2-1.
        # Inspect both endpoints. A negative region outside the momentum
        # cuts is flagged separately. Never clip the accepted angular yield.
        active = cmax > 0.
        worst = np.minimum(f0-2*f2, f0+2*f2*(2*cmax**2-1))
        min_cut = float(np.min(worst[active])/np.max(f0))
        min_full = float(np.min(f0 - 2*np.abs(f2))/np.max(f0))
        if min_cut < 0:
            return None, None, min_cut, min_full
        area = weight*(f0*m0[0]+f2*m0[1])
        second = weight*(f0*m2[0]+f2*m2[1])
        if not np.sum(area) > 0:
            raise ArithmeticError("empty cut")
        return (math.sqrt(np.sum(second)/np.sum(area)),
                float(np.sum(area*(q/P)**2)/np.sum(area)), min_cut, min_full)
    (ep, qp, cp, fp), (au, qa, ca, fa) = (target(*s) for s in spec)
    valid = ep is not None and au is not None
    return dict(status="ok" if valid else "negative_in_acceptance",
                ep_rms=ep, eA_rms=au, d_rms=au-ep if valid else None,
                rel_pct=100*(au/ep-1) if valid else None,
                ep_q2_over_P2=qp, eA_q2_over_P2=qa,
                min_cut_over_peak=min(cp, ca), min_full_over_peak=min(fp, fa))


def dipoles(dip, point=MID, cfg=DEFAULT, c=2.67, profiles=None):
    return (dip.build_ww_interpolator(point.xg, n_r=cfg.nw),
            dip.build_ww_interpolator(point.xg, n_r=cfg.nw, c_nuc=c,
                                      b_profiles=profiles))


def evaluate(pair, point, channel, cfg=DEFAULT, sigma=None, harmonic=True, **kw):
    if sigma is None:
        sigma = 0.04 if channel.startswith('dijet') else 0.
    sp = spectra(pair, point, channel, cfg, **kw)
    return integrate(sp, point.P, cfg, sigma, harmonic=harmonic)


def selections(dip):
    # Additional widths condition on the same |P|, but change accepted imbalance.
    cuts = [('standard', DEFAULT), ('wide', replace(DEFAULT, h=.5)),
            ('narrow', replace(DEFAULT, h=.125)),
            ('lower_qmax', replace(DEFAULT, qmax_over_P=.60))]
    pair = dipoles(dip)
    out = {}
    for name, cfg in cuts:
        out[name] = dict(pT_range_GeV=[MID.P*(1-cfg.h), MID.P*(1+cfg.h)],
                         q_range_GeV=[QMIN, MID.P*cfg.qmax_over_P],
                         channels={ch: evaluate(pair, MID, ch, cfg) for ch in CHANNELS})
    return out


def same_q_slice(dip):
    """Fixed p1=p2=P as in the historical scan, now with the input q cut.

    At equal magnitudes the away-side spectrum is F0(q)-2 F2(q) per dphi.
    The Jacobian of q=2P sin(a/2) is used only for this auxiliary slice.
    """
    q, qdq, *_ = phase_space(MID.P, DEFAULT, 0.)
    angle = 2*np.arcsin(q/(2*MID.P))
    da = qdq/(q*MID.P*np.cos(angle/2))
    pair = dipoles(dip)
    out = {}
    for ch in CHANNELS:
        m0, m2 = truncated_moments(angle, 0.04 if ch.startswith('dijet') else 0.)
        def rms(f0, f2):
            weight = (f0-2*f2)*da
            if np.min(weight) < 0:
                raise ArithmeticError("Negative equal-slice spectrum at the benchmark")
            return math.sqrt(np.dot(weight, m2)/np.dot(weight, m0))
        p, a = (rms(*sp) for sp in spectra(pair, MID, ch))
        out[ch] = dict(ep_rms=p, eA_rms=a, d_rms=a-p, rel_pct=100*(a/p-1))
    return out


def energy_check(dip):
    """89 GeV is the nominal e+Au endpoint. 90 GeV is the original proxy."""
    rows = []
    for energy in (89., 90.):
        for Q2, P in ((4., 4.), (2., 3.)):
            point = Point(energy, Q2, .85, P)
            pair = dipoles(dip, point)
            rows.append(dict(**asdict(point), xg=point.xg, xB=point.xB,
                             channels={ch: evaluate(pair, point, ch) for ch in CHANNELS}))
    return rows


def positivity_check(dip):
    """Repeat the three problematic fiducial rows with refined tables."""
    cfg = replace(DEFAULT, nq=128, nt=80, nr=10, nb=440, nw=1000)
    rows = []
    for point in (Point(90., 25., .85, 6.), Point(140., 10., .85, 8.),
                  Point(140., 25., .85, 8.)):
        pair = dipoles(dip, point, cfg)
        rows.append(dict(**asdict(point), xg=point.xg,
                         result=evaluate(pair, point, 'fiducial_deta3', cfg)))
    return dict(settings=asdict(cfg), refined_fiducial=rows)


def convergence(dip):
    rules = [
        ('coarse', replace(DEFAULT, nq=32, nt=20, nr=4), None),
        ('standard', DEFAULT, None),
        ('fine', replace(DEFAULT, nq=128, nt=80, nr=10), None),
        ('fine_tables', replace(DEFAULT, nq=128, nt=80, nr=10, nb=440, nw=1000), None),
        ('original_ogata', DEFAULT, (600, .015, 150)),
        ('finer_ogata', DEFAULT, (900, .010, 300)),
    ]
    results = {}
    for label, cfg, og in rules:
        pair = dipoles(dip, MID, cfg)
        results[label] = dict(settings=asdict(cfg), ogata_N_h_nq=og,
                              channels={ch: evaluate(pair, MID, ch, cfg, ogata=og)
                                        for ch in CHANNELS})
    # Independently rebuilt equal targets must give zero shift even with cuts.
    identical = dipoles(dip, MID, c=1.)
    null = {ch: evaluate(identical, MID, ch)['d_rms'] for ch in CHANNELS}
    if max(map(abs, null.values())) > 1e-12:
        raise ArithmeticError('Equal-target null test failed')
    return dict(rules=results, equal_targets_d_rms=null)


def variations(dip):
    """Separate cut sensitivity, common nuisance choices and target models."""
    pair = dipoles(dip)
    common = {
        'scale_half': dict(c_scale=.5), 'scale_twice': dict(c_scale=2.),
        'g2_042': dict(g2_np=.42), 'g2_126': dict(g2_np=1.26),
        'bmax_1': dict(b_max=1.), 'bmax_2': dict(b_max=2.),
    }
    jet = {
        'gLambda_0': dict(g_Lambda=0.), 'gLambda_025': dict(g_Lambda=.25),
        'g1_0212': dict(g1_np_2609=.212),
        'cone_025': dict(r_cone_had=.25), 'no_detector': dict(sigma=0.),
        'sigma_008': dict(sigma=.08), 'no_cos2': dict(harmonic=False)
    }
    hadron = {
        'frag_010': dict(pT_frag_sq=.10), 'frag_030': dict(pT_frag_sq=.30),
        'zeta_soft': dict(zeta_pair=(.45,.40)), 'zeta_hard': dict(zeta_pair=(.75,.65))
    }
    fid = {'unclamped': dict(clamp_kernel=False)}
    ws_mb = woods_saxon_au_profiles(n_b=36)
    ws_central = woods_saxon_au_profiles(n_b=20, b_max_cut=3.,
                                         tp_eff=ws_mb[2]['tp_eff_fm2'])
    grid = np.geomspace(1e-3, 80., 110)
    Y = math.log(.025/MID.xg)
    bk = tuple(ww_interpolator_from_N(grid, solve_kc_rcbk(
        grid, Y, qinit, lam=.24, dY=.05, n_th=16)) for qinit in (.10, .267))
    targets = {'c_250': dipoles(dip, c=2.5), 'c_582': dipoles(dip, c=5.82),
               'WS_MB': dipoles(dip, profiles=ws_mb[:2]),
               'WS_central': dipoles(dip, profiles=ws_central[:2]),
               'kc_rcBK': bk}
    out = {}
    for ch in CHANNELS:
        specific = jet if ch.startswith('dijet') else hadron if ch == 'dihadron' else fid
        variants = {**common, **specific}
        out[ch] = dict(
            common={k: evaluate(pair, MID, ch, **kwargs) for k, kwargs in variants.items()},
            targets={k: evaluate(target, MID, ch) for k, target in targets.items()})
    return out


def grid_scan(dip):
    """Reproject the same 181 kinematic points, with independent |P|-based cuts."""
    for energy in (45., 63., 90., 140., 318., 1300., 3500.):
        for Q2 in (1., 2., 4., 10., 25.):
            for P in (2.5, 3., 4., 5., 6., 8., 12.):
                point = Point(energy, Q2, .85, P)
                if point.xg > .025 or point.xB >= .05:
                    continue
                pair = dipoles(dip, point)
                for ch in CHANNELS:
                    result = evaluate(pair, point, ch)
                    yield dict(sqrt_s=energy, Q2=Q2, y=point.y, P_T=P,
                               xB=point.xB, xg=point.xg, channel=ch,
                               selection='integrated_imbalance',
                               pT_min=(1-DEFAULT.h)*P, pT_max=(1+DEFAULT.h)*P,
                               q_min=QMIN, q_max=DEFAULT.qmax_over_P*P, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark-only', action='store_true',
                        help='Produce the benchmark JSON without the extended grid CSV.')
    args = parser.parse_args()
    dip = CiBKDipole()
    cuts = selections(dip)
    for label, data in cuts.items():
        print(label, ', '.join(f"{ch} {row['d_rms']:+.7f} rad"
                               for ch, row in data['channels'].items()))
    out = dict(
        definition="Conditional on fixed vector |P| at z1=z2=1/2. Cut both effective partons and integrate q dq dtheta before forming each RMS.",
        point={**asdict(MID), "xg": MID.xg, "xB": MID.xB, "c_nuc": 2.67},
        half_window_rad=WINDOW, settings=asdict(DEFAULT),
        units="Momenta and energies in GeV, Q2 in GeV^2, RMS and d_rms in rad.",
        positivity="Minimum angular yield over the cut (full) angular domain at quadrature q nodes, relative to the maximum dN0 for each target. The smaller of the two target ratios is given. No width difference is reported if negative inside the cuts.",
        selections=cuts, equal_slice_with_q_cut=same_q_slice(dip),
        energy_check=energy_check(dip), convergence=convergence(dip),
        variations=variations(dip), positivity_check=positivity_check(dip))
    (HERE/'imbalance_results.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print('Saved imbalance_results.json')
    if args.benchmark_only:
        return
    rows = list(grid_scan(dip))
    with (HERE/'imbalance_scan.csv').open('w', newline='') as fout:
        writer = csv.DictWriter(fout, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'Saved {len(rows)} rows in imbalance_scan.csv')


if __name__ == '__main__':
    main()
