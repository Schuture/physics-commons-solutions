#!/usr/bin/env python3
"""Check the 30 mm CMS jet-jet crossing after prompt slepton conversion.

Only the electron channel is needed for an upper estimate of the charged
proper length. Do not interpret this as a prediction of the inclusive
hadronic width, or as a detector-efficiency calculation.
Run from any directory. The supplied CMS curves and grids suffice.
"""

from functools import lru_cache
import json
import math

import numpy as np
from scipy.optimize import brentq

import rpv_doublet_engine as rpv

TAN_BETA = 10.0
D_TERM = rpv.MW**2 * (TAN_BETA**2 - 1) / (TAN_BETA**2 + 1)
CT_N_MM = 30.0
OUTPUT = rpv.OUT_DIR / "conversion_30mm.json"


def electron_width(M, m, n=24):
    """Gamma(C -> N e nu) in GeV for a pure scalar doublet, m_e = 0.

    Keep finite recoil and the tree W propagator below threshold. Write
    q^2 = (M-m)^2 (1-z^2), so the endpoint power becomes a smooth z^4.
    This check is used only for splittings of several GeV.
    """
    d = M - m
    if d <= 0:
        return 0.0
    if d >= rpv.MW:
        raise ValueError("Off-shell W required")
    nodes, weights = rpv.gauss_nodes(n)
    z = (1.0 + nodes) / 2.0
    q2 = d**2 * (1.0 - z**2)
    f = z**4 * (((M + m) ** 2 - q2) / M**2) ** 1.5 / (1.0 - q2 / rpv.MW**2) ** 2
    return float(rpv.GF**2 * d**5 / (24 * math.pi**3) * np.dot(weights / 2, f))


def decay_check(m, M, lam, pdf):
    """Weak partial width alone bounds B_conv from below in this model."""
    if not 0 < m <= M:
        raise ValueError("This comparison assumes a positive neutral mass and M >= m")
    ge = electron_width(M, m)
    gr = rpv.width_2body(M, lam, pdf=pdf)
    total = ge + gr
    # At zero coupling and exact degeneracy there is no decay, so neither
    # branching fraction is defined. This limit is outside the split scan.
    # The parton CM has at most 13 TeV and boosts along z leave pT
    # invariant. For a massive pair pT <= sqrt(s)/2 is a loose ceiling.
    ct_max = rpv.HBAR_C_GEV_MM / total if total else math.inf
    mean_r_max = rpv.SQRT_S / (2 * M) * ct_max
    return {
        "m_N_GeV": m,
        "m_C_GeV": M,
        "delta_GeV": M - m,
        "lambda_abs": lam,
        "gamma_C_dijet_GeV": gr,
        "gamma_C_e_nu_GeV": ge,
        "gamma_C_e_nu_small_gap_GeV": rpv.GF**2 * (M - m) ** 5 / (15 * math.pi**3),
        "B_conv_min": ge / total if total else None,
        "B_dijet_max": gr / total if total else None,
        "ct_C_max_mm": ct_max,
        "mean_transverse_C_max_mm": mean_r_max,
        "p_N_star_max_GeV": (M**2 - m**2) / (2 * M),
    }


def calibrate(pdf, limits):
    """Use the same median over digitized CMS theory vertices as the main scan."""
    theory = limits["cms_hscp_2410_09164_fig6r"]["cms_theory_stau_LR_pb"]
    ratios = [
        sigma / (rpv.dy_pair_xsec_pb(m, "smuL", pdf) + rpv.dy_pair_xsec_pb(m, "stauR", pdf))
        for m, sigma in theory
    ]
    return float(np.median(ratios))


def radial_check(p, pdf, ns=96, ny=64, nt=48):
    """Bracket a geometric probability, never used as an efficiency weight.

    x = pT / m_C and u = p*max / m_N. In the frame of zero parent pz
    the boost is transverse. The daughter's transverse p/m vector differs
    from the parent's by at most d = sqrt(1+x^2)*u + x*(sqrt(1+u^2)-1).
    The longitudinal boost back to the lab does not affect either pT.

    Couple both proper flights to independent unit exponentials X,Y.
    The final transverse radius is bounded below by (x-d)_+ cTau_N Y
    (project along the parent's velocity), and above by
    x cTau_C_max X + (x+d) cTau_N Y (triangle inequality).
    At a fixed pT, combine lower and upper survival tails at 1 and
    500 mm to bracket the probability of decay within this window.
    """
    m, M = p["m_N_GeV"], p["m_C_GeV"]
    u = p["p_N_star_max_GeV"] / m
    ct = CT_N_MM

    def exp_tail(r, scale):
        return np.exp(-r / np.maximum(scale, 1.0e-30))

    def converted(x):
        d = np.sqrt(1 + x * x) * u + x * (math.sqrt(1 + u * u) - 1)
        a = x * p["ct_C_max_mm"]
        lo = np.maximum(x - d, 0.0) * ct
        hi = (x + d) * ct
        assert np.all(hi > a)

        def upper_tail(r):
            # Survival of the sum of two exponential lengths with means a,hi.
            return (hi * exp_tail(r, hi) - a * exp_tail(r, a)) / (hi - a)

        return (
            np.maximum(0.0, exp_tail(1, lo) - upper_tail(500)),
            np.minimum(1.0, upper_tail(1) - exp_tail(500, lo)),
        )

    out = {}
    for name, channel, x1, x2 in [("NN", "snu", m, m), ("CN", "smuL_snu", M, m), ("CC", "smuL", M, M)]:
        shat, _, w = rpv.dy_weights(
            x1, channel, pdf, n_s=ns, n_y=ny, m_partner=(x2 if name == "CN" else None)
        )
        c, wc = rpv.scalar_angles(nt)
        weights = (w.sum(axis=1) / w.sum())[:, None] * wc
        p2 = (shat - (x1 + x2) ** 2) * (1.0 - (x1 - x2) ** 2 / shat) / 4
        pt = np.sqrt(p2[:, None] * (1.0 - c * c))
        neutral = exp_tail(1, pt * ct / m) - exp_tail(500, pt * ct / m)
        charged = converted(pt / M)
        one = charged if name[0] == "C" else [neutral, neutral]
        two = charged if name[1] == "C" else [neutral, neutral]
        out[name] = {
            "P_any": [float(np.sum(weights * (1.0 - (1.0 - p1) * (1.0 - p2)))) for p1, p2 in zip(one, two)],
            "P_both": [float(np.sum(weights * p1 * p2)) for p1, p2 in zip(one, two)],
        }
    return {"n_s": ns, "n_y": ny, "n_theta": nt, "radius_mm": [1.0, 500.0], "bounds": out}


def run():
    limits = json.loads(rpv.LIMITS_JSON.read_text())
    fig7 = limits["cms_displaced_2012_01581_fig7"]
    lo = rpv.LHAPDFGrid("NNPDF31_lo_as_0118")
    nlo = rpv.LHAPDFGrid("NNPDF31_nlo_as_0118")
    K = calibrate(nlo, limits)

    def limit(m):
        return rpv.cms_displaced_limit_fb(m, CT_N_MM, fig7)

    @lru_cache(maxsize=None)
    def xs(m, channel, partner=None, ns=96, ny=64):
        return 1000 * rpv.dy_pair_xsec_pb(m, channel, nlo, k_factor=K, m_partner=partner, n_s=ns, n_y=ny)

    @lru_cache(maxsize=None)
    def point(m, ns=96, ny=64):
        # m always denotes the sneutrino pole mass. The chosen D-term
        # is a splitting input, not a computation of loop-corrected poles.
        M = math.sqrt(m**2 + D_TERM)
        lam = rpv.lam_from_ctau0_mm(m, CT_N_MM, pdf=lo)
        rec = decay_check(m, M, lam, lo)
        B = rec["B_conv_min"]
        nn = xs(m, "snu", None, ns, ny)
        nc = xs(M, "smuL_snu", m, ns, ny)
        cc = xs(M, "smuL", None, ns, ny)
        deg = nn + xs(m, "smuL_snu", None, ns, ny) + xs(m, "smuL", None, ns, ny)
        rec.update(
            {
                "gamma_N_GeV": rpv.width_2body(m, lam, pdf=lo),
                "NN_fb": nn,
                "CN_split_fb": nc,
                "CC_split_fb": cc,
                "degenerate_sum_fb": deg,
                "split_sum_B1_fb": nn + nc + cc,
                "converted_part_Bmin_fb": B * nc + B**2 * cc,
                "split_sum_Bmin_fb": nn + B * nc + B**2 * cc,
                "cms_obs_fb": limit(m),
                "epsilon_rel_required_Bmin": max(0.0, (limit(m) - nn) / (B * nc + B**2 * cc)),
                # Vary the overall DY normalization instead, holding eta = 1.
                "K_DY_required_Bmin_eta1": K * limit(m) / (nn + B * nc + B**2 * cc),
            }
        )
        return rec

    def crossing(label, rate, low, high):
        # A signed bracket is recorded as well as the interpolated root.
        def excess(m):
            return rate(m) - limit(m)

        root = brentq(excess, low, high, xtol=1e-6)
        a, b = math.floor(root), math.ceil(root)
        assert excess(a) >= 0 and excess(b) <= 0
        return {
            "scenario": label,
            "m_N_GeV": root,
            "lambda_abs": rpv.lam_from_ctau0_mm(root, CT_N_MM, pdf=lo),
            "cms_obs_fb": limit(root),
            "effective_fb": rate(root),
            "bracket_m_N_GeV": [a, b],
            "excess_fb": [excess(a), excess(b)],
        }

    roots = {
        "degenerate": crossing(
            "imposed equal masses, direct RPV, equal efficiency",
            lambda m: point(m)["degenerate_sum_fb"],
            1000,
            1100,
        ),
        "neutral_only": crossing(
            "direct sneutrino pairs only, CMS efficiency", lambda m: xs(m, "snu"), 750, 800
        ),
        "split_B1": crossing(
            "prompt conversion with B=1, equal efficiency",
            lambda m: point(m)["split_sum_B1_fb"],
            1000,
            1100,
        ),
    }
    for eta, low, high in [(1.0, 1000, 1100), (0.9, 1000, 1100), (0.5, 900, 1000)]:

        def rate(m):
            p = point(m)
            return p["NN_fb"] + eta * p["converted_part_Bmin_fb"]

        roots[f"split_eta{eta:g}"] = crossing(
            f"prompt conversion with B_min, relative event efficiency {eta:g}", rate, low, high
        )
    # No lambda makes the lifetime longer than the lambda=0 case at fixed split.
    # At 538 GeV also retain the nominal 30 ns charged-track coupling.
    hscp = []
    for M in (538.0, 640.5, 787.6, 863.9):
        m = math.sqrt(M**2 - D_TERM)
        lam = rpv.lam_from_ctau0_mm(M, 30 * rpv.C_M_PER_NS * 1000, pdf=lo) if M == 538 else 0.0
        hscp.append(decay_check(m, M, lam, lo))

    # Estimate a scale, not a universal lifetime threshold. This uses
    # only the leading electron term, without any hadronic contribution.
    gamma_30ns = rpv.HBAR_C_GEV_MM / (30 * rpv.C_M_PER_NS * 1000)
    d_e = (gamma_30ns * 15 * math.pi**3 / rpv.GF**2) ** 0.2

    return {
        "scope": "Illustrative split spectrum at fixed sneutrino proper length. Rate comparison only, no detector simulation.",
        "inputs": {
            "tan_beta_for_mass_difference": TAN_BETA,
            "m_C_squared_minus_m_N_squared_GeV2": D_TERM,
            "ct_N_mm": CT_N_MM,
            "K_DY": K,
            "scale_DY": "mean of produced masses",
        },
        "convention": "N=sneutrino, C=charged smuon. CC is opposite-sign pair, CN sums both charges. Efficiencies relative to the CMS jet-jet model, NN=1. B_min uses only N e nu in the conversion width. Mixed/direct charged RPV events omitted in split sums.",
        "crossings": roots,
        "geometry_convention": "NN, CN and CC conditioned on all charged states converting. Bounds concern decay radii only, not selection efficiencies. The effective rates do not include these factors a second time.",
        "radial_check_1042": [
            radial_check(point(1042.0), nlo, *order)
            for order in [(64, 40, 24), (96, 64, 48), (160, 96, 96)]
        ],
        "points": [point(m) for m in (750.0, 1000.0, 1040.0, 1041.0, 1042.0, 1043.0)],
        "charged_lifetime_comparison": hscp,
        "charged_30ns_scale": {
            "gamma_30ns_GeV": gamma_30ns,
            "delta_matching_30ns_electron_only_leading_GeV": d_e,
            "interpretation": "Scale from the small-gap massless-electron width alone, ignoring the pion and other channels. Not a physical cutoff.",
        },
        "refinement_1042": [
            dict(
                n_s=ns,
                n_y=ny,
                n_e=n,
                split_sum_Bmin_fb=point(1042.0, ns, ny)["split_sum_Bmin_fb"],
                gamma_C_e_nu_GeV=electron_width(math.sqrt(1042.0**2 + D_TERM), 1042.0, n),
            )
            for ns, ny, n in [(64, 40, 12), (96, 64, 24), (160, 96, 48)]
        ],
    }


if __name__ == "__main__":
    out = run()
    OUTPUT.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    for key, row in out["crossings"].items():
        print(f"{key:16s} m_N = {row['m_N_GeV']:8.3f} GeV, sigma_eff = {row['effective_fb']:.7f} fb")
    print("Wrote", OUTPUT.name)
