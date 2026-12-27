"""Exclusive Pythia 8.319 + FastJet 3.5.2 (anti-k_T) hadron- and jet-level study for PC-013799.

Samples back-to-back q qbar pairs from the CCNU PINN ciBK dipole (and kc-rcBK cross-check)
coupled to the initial-state WW gluon Sudakov factor ONLY (NO final-state jet-cone or TMD-FF
Sudakov terms). Final-state radiation and Lund string hadronization are generated
by Pythia 8.319. The WW reweighting is an input model, not a Pythia ISR shower.

Measures on the SAME event sample:
  1. Reconstructed anti-k_T hadron dijets (R = 0.4, 0.8; plus R = 0.2..1.0 sweep).
  2. Leading visible pairs and leading visible hadrons. The 2609 tag denotes pT cuts only.
  3. Visible final-state fiducial recoil inspired by (arXiv:2609.02280): vector sum l = sum p_hT inside
     |eta_h - eta_J1| <= Delta_eta / 2 around a tagged anti-k_T R=0.4 jet (Delta_eta = 1, 2, 3, 4),
     measuring BOTH RMS(l_T) and sigma_RMS(Delta_phi(p_J1, l - p_J1)).

Pairs e+p and e+Au by generated event index. Propagates the common draws in the errors.
Follows CGC-py (arXiv:2609.03434 Sec. 3.2) independent companion string setup as central model,
and tests sensitivity to a color-connected q-qbar dipole string.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import fastjet
import numpy as np
import pythia8mc
from scipy.optimize import curve_fit

from cgc_core import (
    C0,
    CA,
    CF,
    NC,
    CiBKDipole,
    alpha_s_eval,
    beta0_2308,
    ogata_hankel,
    precompute_ogata,
    solve_kc_rcbk,
    woods_saxon_au_profiles,
    ww_interpolator_from_N,
)
from scipy.integrate import quad
from scipy.interpolate import interp1d


def build_isr_ww_sudakov(P_T: float, chi: float, z1: float = 0.5, b_max: float = 1.5, g2_np: float = 0.84, alpha_mode: str = "1loop_nf3", alpha_max_over_pi: float = 0.24):
    """Initial-state WW gluon Sudakov ONLY (NO final-state R or TMD-FF logs!).

    Used when Pythia 8.319 generates all final-state radiation and hadronization.
    Double log: -alpha_s Nc / (4 pi) ln^2(P_T^2 b^2 / c0^2)
    Single log: -alpha_s / pi [Nc ln(1+chi^2) - CF ln(z1 z2) - beta_0] ln(P_T^2 b^2 / c0^2)
    The -CF ln(z1 z2) single-log term is retained as the wide-angle soft piece when
    q and qbar do not share a color dipole in the default `indep_comp` string topology.
    The initial-state NP term uses g2_np=0.84 (matching 2512.21466 / 2609.02280 since
    it is multiplied by 0.5 * (CA/CF)), with zero final-state g_Lambda or pT_frag.
    """
    z2 = 1.0 - z1
    nf = 3 if alpha_mode == "1loop_nf3" else 5
    b0 = beta0_2308(nf)
    A_coeff = NC
    B_coeff = NC * math.log(1.0 + chi * chi) - CF * math.log(z1 * z2) - b0
    ln_P2 = math.log(P_T * P_T)
    r_tab = np.geomspace(1e-4, 100.0, 180)
    S_vals = np.ones_like(r_tab)
    for i, rv in enumerate(r_tab):
        b_star = rv / math.sqrt(1.0 + (rv / b_max) ** 2)
        mu0 = C0 / b_star
        if mu0 >= P_T:
            continue

        def ig(ln_mu2):
            mu = math.exp(0.5 * ln_mu2)
            a_s = float(alpha_s_eval(mu, mode=alpha_mode, alpha_max_over_pi=alpha_max_over_pi))
            return (a_s / math.pi) * (0.5 * A_coeff * (ln_P2 - ln_mu2) + B_coeff)

        val, _ = quad(ig, math.log(mu0 * mu0), ln_P2, limit=80, epsabs=1e-5, epsrel=1e-4)
        np_g2 = 0.0
        if g2_np > 0.0 and P_T * P_T > 2.4:
            np_g2 = (CA / CF) * 0.5 * g2_np * math.log(P_T / math.sqrt(2.4)) * math.log(rv / b_star)
        S_vals[i] = math.exp(-max(val, 0.0) - max(np_g2, 0.0))
    fn = interp1d(np.log(r_tab), S_vals, bounds_error=False, fill_value=(float(S_vals[0]), 0.0))
    return lambda rs: fn(np.log(np.maximum(np.asarray(rs, dtype=np.float64), 1e-12)))


def build_q_cdf(ww_fn, sud_fn, knots0, w0, q_max: float, n_q: int = 200):
    """Build inverse-CDF sampler for p(q_T) ~ q_T * dN^(0)(q_T) on [0.02, q_max]."""
    q_grid = np.linspace(0.02, q_max, n_q)
    G_q = ogata_hankel(lambda r: ww_fn(r)[0] * sud_fn(r), q_grid, knots0, w0)
    pdf = np.maximum(G_q, 0.0) * q_grid
    cdf = np.zeros_like(pdf)
    cdf[1:] = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * np.diff(q_grid))
    total = float(cdf[-1])
    if total <= 0.0:
        raise RuntimeError("Zero q_T PDF norm")
    cdf /= total
    return q_grid, cdf


def make_pythia(seed: int, hadron_level: bool = True, string_pt_sigma: float = 0.335):
    py = pythia8mc.Pythia("", False)
    for s in [
        "Print:quiet = on",
        "ProcessLevel:all = off",
        "PartonLevel:MPI = off",
        "PartonLevel:ISR = off",
        "PartonLevel:FSR = on",
        "TimeShower:QEDshowerByQ = off",
        f"HadronLevel:all = {'on' if hadron_level else 'off'}",
        f"StringPT:sigma = {string_pt_sigma:.4f}",
        "Next:numberShowEvent = 0",
        "Random:setSeed = on",
        f"Random:seed = {seed}",
    ]:
        if not py.readString(s):
            raise ValueError(f"Pythia rejected {s}")
    if not py.init():
        raise RuntimeError("Pythia initialization failed. Check the Pythia data files.")
    return py


def _wrap_dphi(phi1: float, phi2: float) -> float:
    d = abs(phi1 - phi2) % (2.0 * math.pi)
    if d > math.pi:
        d = 2.0 * math.pi - d
    # Map symmetrically around pi in [0, pi] (RMS uses mirror [pi - (pi-d), pi + (pi-d)])
    return d


def _sym_rms_and_gauss(vals_0_pi: np.ndarray, lo: float = 0.7 * math.pi, hi: float = math.pi) -> dict:
    """Compute away-side RMS width (and jackknife-free analytic stat error),
    Gaussian+const fit width, and count inside [0.7 pi, 1.3 pi].
    Input vals_0_pi are folded into [0, pi].
    """
    arr = vals_0_pi[(vals_0_pi >= lo) & (vals_0_pi <= hi)]
    n = int(len(arr))
    if n < 50:
        return {"n": n, "sigma_rms": float("nan"), "stat_err": float("nan"), "sigma_g": float("nan"), "peak_frac": float("nan")}
    dev = math.pi - arr
    # Since folded symmetrically around pi, mean = pi and Var = <dev^2>
    var = float(np.mean(dev * dev))
    sig = math.sqrt(var)
    # Delta-method error with individual entries treated as independent.
    se = float(np.std(dev * dev, ddof=1) / (2.0 * max(sig, 1e-12) * math.sqrt(n)))
    # Histogram Gaussian+const fit on [0.7pi, 1.3pi] using mirrored counts
    nb = 24
    edges = np.linspace(0.7 * math.pi, math.pi, nb // 2 + 1)
    h, _ = np.histogram(arr, bins=edges)
    centers_r = 0.5 * (edges[:-1] + edges[1:])
    # Mirrored histogram for the ancillary Gaussian fit.
    xs = 2.0 * math.pi - centers_r[::-1]
    xs = np.concatenate([xs, centers_r])
    ys = np.concatenate([h[::-1], h]).astype(np.float64)
    ys /= max(np.sum(ys) * (edges[1] - edges[0]), 1e-30)
    peak_frac = float(np.mean(ys[-2:]))
    try:
        popt, _ = curve_fit(
            lambda x, A, s, C: A * np.exp(-0.5 * ((x - math.pi) / s) ** 2) + C,
            xs, ys, p0=[max(ys[-1] - ys[0], 0.2), max(sig * 0.85, 0.08), max(ys[0], 0.0)],
            bounds=([0.0, 0.02, 0.0], [100.0, 3.0, 100.0]), maxfev=3000,
        )
        sig_g = float(popt[1])
    except Exception:
        sig_g = float("nan")
    return {"n": n, "sigma_rms": sig, "stat_err": se, "sigma_g": sig_g, "peak_frac": peak_frac}


def event_summary(angles, indices, n_events):
    """RMS with event-level influence values, including zero entries for failures.

    One generated event can give several trigger-associated pairs, or none.
    For sigma = sqrt(sum_i S_i / sum_i M_i), S_i sums squared deviations
    and M_i counts entries inside the same angular window, both in event i.
    """
    values = np.asarray(angles, dtype=float)
    out = _sym_rms_and_gauss(values)
    sig, count = out["sigma_rms"], out["n"]
    out["stat_err_individual"] = out["stat_err"]
    if not math.isfinite(sig) or sig <= 0:
        return out
    keep = (values >= 0.7*math.pi) & (values <= math.pi)
    terms = (math.pi-values[keep])**2 - sig**2
    centered = np.bincount(np.asarray(indices, dtype=int)[keep],
                           weights=terms, minlength=n_events)
    influence = centered / (2*sig*(count/n_events))
    out["stat_err"] = float(np.std(influence, ddof=1)/math.sqrt(n_events))
    out["_influence"] = influence  # consumed in compare_ep_eA before serialization
    return out


class EventAngles:
    def __init__(self):
        self.values = []
        self.indices = []

    def add(self, i, angle):
        self.indices.append(i)
        self.values.append(angle)

    def __len__(self):
        return len(self.values)

    def summary(self, n_events):
        return event_summary(self.values, self.indices, n_events)


def run_sample(
    q_grid: np.ndarray,
    cdf: np.ndarray,
    sqrt_s: float,
    Q2: float,
    y: float,
    P_T: float,
    n_events: int,
    seed: int,
    z1: float = 0.5,
    do_fsr: bool = True,
    hadron_level: bool = True,
    string_mode: str = "indep_comp",
    string_pt_sigma: float = 0.335,
    radii: tuple[float, ...] = (0.4, 0.8),
    deta_list: tuple[float, ...] = (1.0, 2.0, 3.0, 4.0),
    smear_det: bool = False,
    hh_cuts: tuple[float, float, float] = (2.0, 1.0, 2.0),  # trig_min, assoc_min, assoc_max (2609.03434!)
    hh_eta_min: float = 0.5,
    fid_pt_min: float = 0.0,
) -> dict:
    """Run n_events through Pythia 8.319 + FastJet 3.5.2 anti-k_T and collect all observables."""
    rng = np.random.default_rng(seed)
    u_q = rng.random(n_events)
    q_samp = np.interp(u_q, cdf, q_grid)
    phi_q = rng.uniform(0.0, 2.0 * math.pi, n_events)
    phi_P = rng.uniform(0.0, 2.0 * math.pi, n_events)
    # Flavor weights u, d, s ~ 4:1:1
    flv_draw = rng.random(n_events)
    flvs = np.where(flv_draw < 4.0 / 6.0, 2, np.where(flv_draw < 5.0 / 6.0, 1, 3))

    W2 = y * sqrt_s * sqrt_s - Q2
    W = math.sqrt(W2)
    Eg = (W2 - Q2) / (2.0 * W)
    qp = Eg + math.sqrt(Eg * Eg + Q2)
    z2 = 1.0 - z1
    k1p = z1 * qp
    k2p = z2 * qp
    m_comp = 0.3
    e_comp = math.hypot(1e-3, m_comp)

    need_py = do_fsr or hadron_level
    py = make_pythia(seed + 100000, hadron_level=hadron_level, string_pt_sigma=string_pt_sigma) if need_py else None
    jdefs = {R: fastjet.JetDefinition(fastjet.antikt_algorithm, R) for R in radii}

    dphi_part = np.zeros(n_events)
    dphi_jets = {R: EventAngles() for R in radii}
    dphi_jets_sym = EventAngles()  # symmetric tighter cut pT1, pT2 > 0.7 P_T for R=0.4
    dphi_hh = EventAngles()
    dphi_hh_ch = EventAngles()
    dphi_hh_scaled = EventAngles()  # legacy all-visible leading pair
    hadron_pair = EventAngles()  # require isHadron() as well as isVisible()
    n_trig_hh = 0
    dphi_fid = {de: EventAngles() for de in deta_list}
    lT_fid = {de: [] for de in deta_list}
    lT_fid_det = []  # de=3.0 with pT_h > 0.15 GeV
    dphi_fid_det = EventAngles()
    n_ok = 0
    n_pre_cnt = 0
    n_fsr_rad = 0
    n_part_pre_sum = 0
    n_final_sum = 0
    max_mom_err = 0.0
    pT_j1_sum = 0.0
    pT_j2_sum = 0.0
    n_j_cnt = 0

    for i in range(n_events):
        Px = P_T * math.cos(phi_P[i])
        Py = P_T * math.sin(phi_P[i])
        qx = q_samp[i] * math.cos(phi_q[i])
        qy = q_samp[i] * math.sin(phi_q[i])
        k1x = Px + z1 * qx
        k1y = Py + z1 * qy
        k2x = -Px + z2 * qx
        k2y = -Py + z2 * qy
        dphi_part[i] = _wrap_dphi(math.atan2(k1y, k1x), math.atan2(k2y, k2x))

        if not need_py:
            n_ok += 1
            continue

        k1m = (k1x * k1x + k1y * k1y) / k1p
        k2m = (k2x * k2x + k2y * k2y) / k2p
        p1z = 0.5 * (k1p - k1m)
        e1 = 0.5 * (k1p + k1m)
        p2z = 0.5 * (k2p - k2m)
        e2 = 0.5 * (k2p + k2m)
        qid = int(flvs[i])

        py.event.reset()
        if string_mode == "indep_comp":
            py.event.append(qid, 23, 101, 0, k1x, k1y, p1z, e1, 0.0)
            py.event.append(-qid, 23, 0, 101, 0.0, 0.0, -1e-3, e_comp, m_comp)
            py.event.append(-qid, 23, 0, 102, k2x, k2y, p2z, e2, 0.0)
            py.event.append(qid, 23, 102, 0, 0.0, 0.0, -1e-3, e_comp, m_comp)
            for idx in (1, 2, 3, 4):
                py.event[idx].scale(P_T)
            if do_fsr:
                py.forceTimeShower(1, 4, P_T)
            n0_part = 4
            init_px, init_py = k1x + k2x, k1y + k2y
        else:
            py.event.append(qid, 23, 101, 0, k1x, k1y, p1z, e1, 0.0)
            py.event.append(-qid, 23, 0, 101, k2x, k2y, p2z, e2, 0.0)
            py.event[1].scale(P_T)
            py.event[2].scale(P_T)
            if do_fsr:
                py.forceTimeShower(1, 2, P_T)
            n0_part = 2
            init_px, init_py = k1x + k2x, k1y + k2y

        n_part_pre = sum(1 for p in py.event if p.isFinal())
        n_pre_cnt += 1
        n_part_pre_sum += n_part_pre
        if do_fsr and n_part_pre > n0_part:
            n_fsr_rad += 1

        if hadron_level:
            if not py.next():
                continue
        n_ok += 1

        # Gather final-state visible particles
        pjs = []
        h_pts = []
        h_etas = []
        h_pxs = []
        h_pys = []
        h_chg = []
        hadron_candidates = []
        spx = spy = 0.0
        for p in py.event:
            if not p.isFinal():
                continue
            px, py_, pz, e = p.px(), p.py(), p.pz(), p.e()
            spx += px
            spy += py_
            if not p.isVisible():
                continue
            pt = math.hypot(px, py_)
            pjs.append(fastjet.PseudoJet(px, py_, pz, e))
            if pt > 1e-4:
                # Exact pseudorapidity eta = 0.5 ln((|p|+pz)/(|p|-pz))
                p_mag = math.hypot(pt, pz)
                eta = 0.5 * math.log(max(p_mag + pz, 1e-12) / max(p_mag - pz, 1e-12)) if abs(pz) < p_mag else (10.0 if pz > 0 else -10.0)
                h_pts.append(pt)
                h_etas.append(eta)
                h_pxs.append(px)
                h_pys.append(py_)
                h_chg.append(p.isCharged())
                if (hadron_level and eta > hh_eta_min and pt > 0.25*P_T
                        and p.isHadron()):
                    hadron_candidates.append((pt, math.atan2(py_, px)))
        n_final_sum += len(pjs)
        if i < 200:
            max_mom_err = max(max_mom_err, math.hypot(spx - init_px, spy - init_py))

        if not pjs:
            continue

        # Anti-k_T dijets for every R
        j1_ref = None
        for R in radii:
            cs = fastjet.ClusterSequence(pjs, jdefs[R])
            jets = fastjet.sorted_by_pt(cs.inclusive_jets(0.4 * P_T))
            # Keep jets in forward/current region (eta > 0.2 avoids companion at eta ~ 0)
            cjets = [j for j in jets if j.eta() > 0.2]
            if smear_det and cjets:
                smeared = []
                for j in cjets:
                    pt_j = j.pt()
                    rel_e = math.hypot(0.50 / math.sqrt(max(j.e(), 0.2)), 0.03)
                    pt_s = pt_j * max(0.2, 1.0 + rng.normal(0.0, rel_e))
                    phi_s = j.phi_std() + rng.normal(0.0, 0.03)
                    smeared.append((pt_s, phi_s, j.eta()))
                smeared.sort(key=lambda x: x[0], reverse=True)
                if R == 0.4 and smeared[0][0] > 0.65 * P_T:
                    j1_ref = (smeared[0][0], smeared[0][1], smeared[0][2])
                if len(smeared) >= 2 and smeared[0][0] > 0.65 * P_T and smeared[1][0] > 0.45 * P_T:
                    dphi_jets[R].add(i, _wrap_dphi(smeared[0][1], smeared[1][1]))
                    if R == 0.4 and smeared[1][0] > 0.70 * P_T:
                        dphi_jets_sym.add(i, _wrap_dphi(smeared[0][1], smeared[1][1]))
            else:
                if R == 0.4 and cjets and cjets[0].pt() > 0.65 * P_T:
                    j1_ref = (cjets[0].pt(), cjets[0].phi_std(), cjets[0].eta())
                if len(cjets) >= 2 and cjets[0].pt() > 0.65 * P_T and cjets[1].pt() > 0.45 * P_T:
                    dphi_jets[R].add(i, _wrap_dphi(cjets[0].phi_std(), cjets[1].phi_std()))
                    if R == 0.4:
                        pT_j1_sum += cjets[0].pt()
                        pT_j2_sum += cjets[1].pt()
                        n_j_cnt += 1
                        if cjets[1].pt() > 0.70 * P_T:
                            dphi_jets_sym.add(i, _wrap_dphi(cjets[0].phi_std(), cjets[1].phi_std()))

        # Fiducial hadronic recoil around leading R=0.4 jet (2609.02280)
        if hadron_level and j1_ref is not None and h_pts:
            pt_j1, phi_j1, eta_j1 = j1_ref
            j1x, j1y = pt_j1 * math.cos(phi_j1), pt_j1 * math.sin(phi_j1)
            for de in deta_list:
                half = 0.5 * de
                lx = ly = 0.0
                for pt_h, eta_h, px_h, py_h in zip(h_pts, h_etas, h_pxs, h_pys):
                    if pt_h >= fid_pt_min and abs(eta_h - eta_j1) <= half:
                        lx += px_h
                        ly += py_h
                lT = math.hypot(lx, ly)
                lT_fid[de].append(lT)
                # Untagger recoil-reconstructed partner momentum: p_rest = l - p_J1
                rx, ry = lx - j1x, ly - j1y
                if math.hypot(rx, ry) > 0.3 * P_T:
                    dphi_fid[de].add(i, _wrap_dphi(phi_j1, math.atan2(ry, rx)))
            # Detector-threshold check at de=3.0 (pT_h > 0.15 GeV, eta_h > 0.2)
            lx = ly = 0.0
            for pt_h, eta_h, px_h, py_h in zip(h_pts, h_etas, h_pxs, h_pys):
                if pt_h >= 0.15 and eta_h > 0.2 and abs(eta_h - eta_j1) <= 1.5:
                    lx += px_h
                    ly += py_h
            lT_fid_det.append(math.hypot(lx, ly))
            rx, ry = lx - j1x, ly - j1y
            if math.hypot(rx, ry) > 0.3 * P_T:
                dphi_fid_det.add(i, _wrap_dphi(phi_j1, math.atan2(ry, rx)))

        # Leading pair of visible final-state hadrons, with the scaled cuts.
        if len(hadron_candidates) >= 2:
            hadron_candidates.sort(key=lambda t: t[0], reverse=True)
            if hadron_candidates[0][0] > 0.45*P_T:
                hadron_pair.add(i, _wrap_dphi(hadron_candidates[0][1], hadron_candidates[1][1]))

        # Original selection on all visible particles, including photons.
        # At P_T=4 the preselection assoc_min=1 coincides with 0.25*P_T.
        if hadron_level and h_pts:
            trig_min, assoc_min, assoc_max = hh_cuts
            cands = [(pt_h, math.atan2(py_h, px_h), ch) for pt_h, eta_h, px_h, py_h, ch in zip(h_pts, h_etas, h_pxs, h_pys, h_chg) if eta_h > hh_eta_min and pt_h >= assoc_min]
            if cands:
                cands.sort(key=lambda x: x[0], reverse=True)
                pt_tr, phi_tr, _ = cands[0]
                if pt_tr > trig_min:
                    n_trig_hh += 1
                    for pt_a, phi_a, _ in cands[1:]:
                        if assoc_min <= pt_a <= assoc_max:
                            dphi_hh.add(i, _wrap_dphi(phi_tr, phi_a))
                # Scaled pT cut (0.45 PT, 0.25 PT) leading pair
                if pt_tr > 0.45 * P_T and len(cands) >= 2 and cands[1][0] > 0.25 * P_T:
                    dphi_hh_scaled.add(i, _wrap_dphi(phi_tr, cands[1][1]))
                # Charged-only check
                ccands = [c for c in cands if c[2]]
                if len(ccands) >= 2 and ccands[0][0] > trig_min:
                    for pt_a, phi_a, _ in ccands[1:]:
                        if assoc_min <= pt_a <= assoc_max:
                            dphi_hh_ch.add(i, _wrap_dphi(ccands[0][1], phi_a))

    out = {
        "n_events": n_events,
        "n_ok": n_ok,
        "mean_n_final": n_final_sum / max(n_ok, 1),
        "max_pT_cons_err": max_mom_err,
        "parton_dphi": event_summary(dphi_part, np.arange(n_events), n_events),
        "q_T_rms": float(math.sqrt(np.mean(q_samp * q_samp))),
        "q_T_median": float(np.median(q_samp)),
    }
    if need_py:
        out["fsr_rad_frac"] = n_fsr_rad / max(n_pre_cnt, 1)
        out["mean_n_part_pre_had"] = n_part_pre_sum / max(n_pre_cnt, 1)
        out["mean_pT_j1_R04"] = pT_j1_sum / max(n_j_cnt, 1)
        out["mean_pT_j2_R04"] = pT_j2_sum / max(n_j_cnt, 1)
        out["dijets"] = {str(R): dphi_jets[R].summary(n_events) for R in radii}
        out["dijet_R04_sym"] = dphi_jets_sym.summary(n_events)
    if hadron_level:
        out["dihadron_2609cut"] = dphi_hh.summary(n_events)
        out["dihadron_2609cut"]["pairs_per_trig"] = len(dphi_hh) / max(n_trig_hh, 1)
        out["dihadron_2609cut_charged"] = dphi_hh_ch.summary(n_events)
        out["dihadron_scaled"] = dphi_hh_scaled.summary(n_events)
        out["leading_hadrons"] = hadron_pair.summary(n_events)
        out["fiducial"] = {}
        for de in deta_list:
            lt_arr = np.array(lT_fid[de])
            d_m = dphi_fid[de].summary(n_events)
            d_m["lT_rms"] = float(math.sqrt(np.mean(lt_arr * lt_arr))) if len(lt_arr) > 0 else float("nan")
            d_m["lT_median"] = float(np.median(lt_arr)) if len(lt_arr) > 0 else float("nan")
            out["fiducial"][str(de)] = d_m
        lt_det = np.array(lT_fid_det)
        md = dphi_fid_det.summary(n_events)
        md["lT_rms"] = float(math.sqrt(np.mean(lt_det * lt_det))) if len(lt_det) > 0 else float("nan")
        out["fiducial_det_3p0"] = md
    return out


def compare_ep_eA(name: str, q_ep, c_ep, q_eA, c_eA, **kwargs) -> dict:
    seed = kwargs.pop("seed", 202601)
    r_p = run_sample(q_ep, c_ep, seed=seed, **kwargs)
    r_A = run_sample(q_eA, c_eA, seed=seed, **kwargs)
    diff = {"name": name, "seed": seed, "parameters": kwargs,
            "ep": r_p, "eA": r_A, "delta": {}}

    def add_d(key, mp, mA):
        ip = mp.pop("_influence", None)
        iA = mA.pop("_influence", None)
        if math.isfinite(mp["sigma_rms"]) and math.isfinite(mA["sigma_rms"]):
            diff["delta"][key] = {
                "d_rms": mA["sigma_rms"] - mp["sigma_rms"],
                "stat_err": float(np.std(iA-ip, ddof=1)/math.sqrt(len(ip))),
                "stat_err_quadrature": math.hypot(mp["stat_err_individual"], mA["stat_err_individual"]),
                "rel_pct": 100.0 * (mA["sigma_rms"] / mp["sigma_rms"] - 1.0),
                "d_g": (mA["sigma_g"] - mp["sigma_g"]) if (math.isfinite(mp["sigma_g"]) and math.isfinite(mA["sigma_g"])) else float("nan"),
            }
            if "lT_rms" in mp and math.isfinite(mp["lT_rms"]) and math.isfinite(mA["lT_rms"]):
                diff["delta"][key]["d_lT_rms"] = mA["lT_rms"] - mp["lT_rms"]
                diff["delta"][key]["lT_rel_pct"] = 100.0 * (mA["lT_rms"] / mp["lT_rms"] - 1.0)

    add_d("parton", r_p["parton_dphi"], r_A["parton_dphi"])
    if "dijets" in r_p:
        for R in r_p["dijets"]:
            add_d(f"dijet_R{R}", r_p["dijets"][R], r_A["dijets"][R])
        add_d("dijet_R04_sym", r_p["dijet_R04_sym"], r_A["dijet_R04_sym"])
    if "dihadron_2609cut" in r_p:
        add_d("dihadron_2609", r_p["dihadron_2609cut"], r_A["dihadron_2609cut"])
        add_d("dihadron_2609_ch", r_p["dihadron_2609cut_charged"], r_A["dihadron_2609cut_charged"])
        add_d("dihadron_scaled", r_p["dihadron_scaled"], r_A["dihadron_scaled"])
        add_d("leading_hadrons", r_p["leading_hadrons"], r_A["leading_hadrons"])
        for de in r_p["fiducial"]:
            add_d(f"fid_de{de}", r_p["fiducial"][de], r_A["fiducial"][de])
        add_d("fid_det_3.0", r_p["fiducial_det_3p0"], r_A["fiducial_det_3p0"])
    return diff


def _fmt(item: dict, key: str) -> str:
    if key not in item["delta"]:
        return "n/a"
    d = item["delta"][key]
    ep = item["ep"]
    if key == "parton":
        s_p = ep["parton_dphi"]["sigma_rms"]
        s_A = item["eA"]["parton_dphi"]["sigma_rms"]
    elif key.startswith("dijet_R") and key != "dijet_R04_sym":
        rk = key[len("dijet_R"):]
        s_p = ep["dijets"][rk]["sigma_rms"]
        s_A = item["eA"]["dijets"][rk]["sigma_rms"]
    elif key == "dijet_R04_sym":
        s_p = ep["dijet_R04_sym"]["sigma_rms"]
        s_A = item["eA"]["dijet_R04_sym"]["sigma_rms"]
    elif key == "dihadron_2609":
        s_p = ep["dihadron_2609cut"]["sigma_rms"]
        s_A = item["eA"]["dihadron_2609cut"]["sigma_rms"]
    elif key in ("dihadron_scaled", "leading_hadrons"):
        s_p = ep[key]["sigma_rms"]
        s_A = item["eA"][key]["sigma_rms"]
    elif key.startswith("fid_de"):
        dk = key[len("fid_de"):]
        s_p = ep["fiducial"][dk]["sigma_rms"]
        s_A = item["eA"]["fiducial"][dk]["sigma_rms"]
    else:
        s_p = ep["fiducial_det_3p0"]["sigma_rms"]
        s_A = item["eA"]["fiducial_det_3p0"]["sigma_rms"]
    extra = f" lT:{d['lT_rel_pct']:+.1f}%" if "lT_rel_pct" in d else ""
    return f"{s_p:.3f}->{s_A:.3f} ({d['d_rms']:+.3f}+-{d['stat_err']:.3f}, {d['rel_pct']:+.1f}%{extra})"


def main():
    t0 = time.time()
    dip = CiBKDipole()
    knots0, w0 = precompute_ogata(0, N=600, h=0.015)
    c_cen, w_cen, info_cen = woods_saxon_au_profiles(b_min_cut=0.0, b_max_cut=3.0, n_b=20)
    r_bk = np.geomspace(1e-3, 80.0, 110)

    out = {
        "selection": "Sample q from 0.02 GeV to 0.85 P with random orientation before shower and final cuts. P is the fixed vector half-difference magnitude.",
        "statistical_errors": "delta.stat_err uses paired event influence values with rejected events and multiple entries. stat_err_quadrature is the legacy independent-entry estimate.",
        "pair_note": "leading_hadrons requires final visible isHadron(). dihadron_scaled is the original all-visible proxy. 2609 denotes pT thresholds only.",
        "scenarios": [], "convergence": []
    }
    # Persist each scenario during a long run. Publish the final JSON atomically.
    target = Path(__file__).resolve().with_name("pythia_fastjet_results.json")
    pending = target.with_suffix(".partial.json")
    def save_progress():
        pending.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    sud_none = lambda r: np.ones_like(np.asarray(r, dtype=np.float64))

    def prep_pair(sqrt_s, Q2, y, P_T, c_nuc=2.67, use_isr=True, b_profiles=None, use_rcbk=False):
        xg = (Q2 + 4.0 * P_T * P_T) / (y * sqrt_s * sqrt_s)
        chi = math.sqrt(Q2 / (4.0 * P_T * P_T))
        if use_rcbk:
            Y_bk = max(0.0, math.log(0.025 / min(xg, 0.025)))
            Np = solve_kc_rcbk(r_bk, Y_bk, 0.10, lam=0.24, dY=0.05, n_th=16)
            NA = solve_kc_rcbk(r_bk, Y_bk, 0.10 * c_nuc, lam=0.24, dY=0.05, n_th=16)
            wp = ww_interpolator_from_N(r_bk, Np)
            wA = ww_interpolator_from_N(r_bk, NA)
        else:
            wp = dip.build_ww_interpolator(xg, c_nuc=1.0)
            wA = dip.build_ww_interpolator(xg, c_nuc=c_nuc, b_profiles=b_profiles)
        sud = build_isr_ww_sudakov(P_T, chi) if use_isr else sud_none
        q_max = 0.85 * P_T
        qp, cp = build_q_cdf(wp, sud, knots0, w0, q_max=q_max)
        qA, cA = build_q_cdf(wA, sud, knots0, w0, q_max=q_max)
        return xg, qp, cp, qA, cA

    # 1. Scale comparison to CGC-py arXiv:2609.03434 Fig. 8 (Ee=20, Ep=250 GeV, sqrt_s=141.4)
    print("=== 1. Calibration vs CGC-py (2609.03434 Fig. 8): Ee=20, Ep=250 ===")
    xg, qp, cp, qA, cA = prep_pair(141.42, 5.5, 0.70, 3.6, c_nuc=2.57, use_isr=True)
    cal = compare_ep_eA("cal_2609_Ep250", qp, cp, qA, cA, sqrt_s=141.42, Q2=5.5, y=0.70, P_T=3.6, n_events=25000, seed=101, radii=(0.4,), deta_list=(3.0,), hh_cuts=(2.0, 1.0, 2.0), hh_eta_min=0.5)
    out["scenarios"].append(cal)
    save_progress()
    print(f"  dihadron(2609 cut): {_fmt(cal, 'dihadron_2609')}  [2609 ref: 0.430->0.463 (+0.033, +7.7%)]")
    print(f"  max pT cons err: {cal['ep']['max_pT_cons_err']:.2e}")

    # 2. Main matched EIC_90_midPT (sqrt_s=90, Q2=4, y=0.85, P_T=4.0) full dilution ladder + systematics
    print("\n=== 2. EIC_90_midPT (sqrt_s=90, Q2=4, y=0.85, P_T=4.0) Dilution Ladder & Systematics ===")
    xg, qp_lo, cp_lo, qA_lo, cA_lo = prep_pair(90.0, 4.0, 0.85, 4.0, c_nuc=2.67, use_isr=False)
    xg, qp_i, cp_i, qA_i, cA_i = prep_pair(90.0, 4.0, 0.85, 4.0, c_nuc=2.67, use_isr=True)

    ladder = [
        ("EIC90_S0_LO_parton", qp_lo, cp_lo, qA_lo, cA_lo, dict(do_fsr=False, hadron_level=False, n_events=30000, radii=(0.4,))),
        ("EIC90_S1_ISR_parton", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=False, hadron_level=False, n_events=30000, radii=(0.4,))),
        ("EIC90_S2_ISR_FSR_noLund", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=True, hadron_level=False, n_events=30000, radii=(0.2, 0.4, 0.6, 0.8, 1.0))),
        ("EIC90_S3_FULL_indep", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=True, hadron_level=True, n_events=40000, radii=(0.2, 0.4, 0.6, 0.8, 1.0))),
        ("EIC90_noISR_FSR_Lund", qp_lo, cp_lo, qA_lo, cA_lo, dict(do_fsr=True, hadron_level=True, n_events=30000, radii=(0.4, 0.8))),
        ("EIC90_qqbar_dipole", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=True, hadron_level=True, string_mode="qqbar_dipole", n_events=30000, radii=(0.4, 0.8))),
        ("EIC90_sigPT_025", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=True, hadron_level=True, string_pt_sigma=0.25, n_events=25000, radii=(0.4,))),
        ("EIC90_sigPT_042", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=True, hadron_level=True, string_pt_sigma=0.42, n_events=25000, radii=(0.4,))),
        ("EIC90_det_smear", qp_i, cp_i, qA_i, cA_i, dict(do_fsr=True, hadron_level=True, smear_det=True, n_events=30000, radii=(0.4, 0.8))),
    ]
    for idx, (nm, a, b, c, d, kw) in enumerate(ladder):
        res = compare_ep_eA(nm, a, b, c, d, sqrt_s=90.0, Q2=4.0, y=0.85, P_T=4.0, seed=200 + idx * 10, **kw)
        out["scenarios"].append(res)
        save_progress()
        line = f"  {nm:24s}: part={_fmt(res,'parton')}"
        if "dijet_R0.4" in res["delta"]:
            line += f" | J0.4={_fmt(res,'dijet_R0.4')}"
        if "dihadron_scaled" in res["delta"]:
            line += f" | HH={_fmt(res,'dihadron_scaled')}"
        if "leading_hadrons" in res["delta"]:
            line += f" | hadrons={_fmt(res,'leading_hadrons')}"
        if "fid_de3.0" in res["delta"]:
            line += f" | Fid3={_fmt(res,'fid_de3.0')}"
        print(line)

    # Nuclear scaling & dipole variations on EIC_90_midPT
    for tag, cn, bp, urc in [("EIC90_cA582", 5.82, None, False), ("EIC90_WS_central", 1.0, (c_cen, w_cen), False), ("EIC90_kc_rcBK", 2.67, None, True)]:
        _, qpt, cpt, qAt, cAt = prep_pair(90.0, 4.0, 0.85, 4.0, c_nuc=cn, use_isr=True, b_profiles=bp, use_rcbk=urc)
        res = compare_ep_eA(tag, qpt, cpt, qAt, cAt, sqrt_s=90.0, Q2=4.0, y=0.85, P_T=4.0, n_events=30000, seed=300, radii=(0.4, 0.8))
        out["scenarios"].append(res)
        save_progress()
        print(f"  {tag:24s}: J0.4={_fmt(res,'dijet_R0.4')} | HH={_fmt(res,'dihadron_scaled')} | Fid3={_fmt(res,'fid_de3.0')}")

    # 3. Other matched energies: EIC_90_lowPT (PT=3, Q2=2), EIC_140_upg, LHeC_1300
    print("\n=== 3. Energy & PT Scan (Pythia8 + FastJet, FULL indep_comp) ===")
    pts = [
        ("EIC90_lowPT3", 90.0, 2.0, 0.85, 3.0, 2.67, True, 30000),
        ("EIC140_PT4", 140.0, 4.0, 0.85, 4.0, 2.67, True, 30000),
        ("LHeC1300_PT4", 1300.0, 4.0, 0.85, 4.0, 2.67, True, 30000),
        ("LHeC1300_noISR", 1300.0, 4.0, 0.85, 4.0, 2.67, False, 25000),
    ]
    for idx, (nm, sqs, Q2, y, PT, cn, uisr, nev) in enumerate(pts):
        xg, qpt, cpt, qAt, cAt = prep_pair(sqs, Q2, y, PT, c_nuc=cn, use_isr=uisr)
        res = compare_ep_eA(nm, qpt, cpt, qAt, cAt, sqrt_s=sqs, Q2=Q2, y=y, P_T=PT, n_events=nev, seed=400 + idx * 10, radii=(0.4, 0.8))
        out["scenarios"].append(res)
        save_progress()
        print(f"  {nm:16s} (xg={xg:.2e}): J0.4={_fmt(res,'dijet_R0.4')} | J0.8={_fmt(res,'dijet_R0.8')} | HH={_fmt(res,'dihadron_scaled')} | Fid3={_fmt(res,'fid_de3.0')}")

    # 4. MC statistics convergence check on EIC_90_midPT (5k, 15k, 30k, 60k)
    print("\n=== 4. MC Convergence Check (EIC_90_midPT, FULL) ===")
    for nev in [5000, 15000, 30000, 60000]:
        res = compare_ep_eA(f"conv_N{nev}", qp_i, cp_i, qA_i, cA_i, sqrt_s=90.0, Q2=4.0, y=0.85, P_T=4.0, n_events=nev, seed=700, radii=(0.4,), deta_list=(3.0,))
        out["convergence"].append({"n_events": nev, "dijet_R04": res["delta"]["dijet_R0.4"], "fid_de3": res["delta"]["fid_de3.0"], "ep_J04": res["ep"]["dijets"]["0.4"]["sigma_rms"], "eA_J04": res["eA"]["dijets"]["0.4"]["sigma_rms"]})
        save_progress()
        print(f"  N={nev:5d}: J0.4={_fmt(res,'dijet_R0.4')} | Fid3={_fmt(res,'fid_de3.0')}")

    out["elapsed_s"] = round(time.time() - t0, 2)
    save_progress()
    pending.replace(target)
    print(f"\nSaved pythia_fastjet_results.json ({out['elapsed_s']}s)")


if __name__ == "__main__":
    main()
