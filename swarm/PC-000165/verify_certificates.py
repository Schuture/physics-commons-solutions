#!/usr/bin/env python3
"""
Independent Mathematical & Topological Certificate Verifier for PC-000165.

Verifies without modifying results_summary.json:
  1. All 7 mathematical unit tests in unitary_kmatrix.py (block solver, continuity at bare poles,
     unitarity, physical-sheet causality, rank-1 residues, Weinberg sum rule, NRSPS reconstruction).
  2. Exact Numba reverse-mode adjoint gradients vs. centered finite differences across 21 model
     specifications covering all 4 channel bases, k_order in {-1,0,1}, CM/-i*rho, bkg modes, and smearing.
  3. Exact Cauchy argument-principle winding-number and real-axis zero certificates for all pole
     non-existence claims across Tables 4B and 4C:
       - 4ch_H0_const: zero poles on (---+) and (----) in [6.95, 7.50] x [-0.80, -0.0005] GeV
       - 3ch_chic2_H0_const: zero poles on (---) in [7.00, 7.45] x [-0.50, -0.001] GeV
       - 2ch_H0_const: zero resonance poles on (-+) and (--) in [5.95, 7.50] x [-0.55, -0.001] GeV
       - 3ch_psi3770_H0_const: zero poles on (--+) in [6.70, 7.00] and (---) in [6.70, 7.45] GeV
       - 3ch_psi3770_H1_contact: zero X(6900) poles on (--+) and (---) in [6.70, 7.00] and exactly 1 pole (7103.4 MeV) on (---) in [7.00, 7.45] GeV
       - 2ch_H1_nocontact, 2ch_H2_nocontact, 2ch_H1_contact: zero poles on (--) in [7.00, 7.45] x [-0.50, -0.001] GeV
       - 2ch_nofd_H3 and 3ch_psi3770_nofd_H3: zero X(6600) poles on (-+) / (-++) in [6.30, 6.75] x [-0.55, -0.001] GeV
       - 3ch_psi3770_nofd_H4: zero poles on physical sheet (+++) in [4.5, 6.194] GeV & [5.50, 6.25] x [+-0.001, +-0.50] GeV,
         and zero near-threshold poles on adjacent sheet (-++) in [5.95, 6.25] x [-0.50, 0.0] GeV
         (deep subthreshold (-++) poles sit only at 5918.8 MeV and 5686.6 - 438.5i MeV, 275-507 MeV below 2 m_{J/psi}).

Usage (from submission/ directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 verify_certificates.py
"""

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import json
import sys
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from unitary_kmatrix import (
    ModelSpec,
    CMSDataset,
    FastObjective,
    det_block_A,
    find_poles_on_sheet,
    run_self_tests,
    MASS_JPSI,
)
from fit_engine import multistart_fit, build_nested_warm_starts, sample_initial_theta


def winding_rect(params, spec, sheet, re_lo, re_hi, im_lo, im_hi, n_per_side=600):
    """Exact Cauchy argument-principle zero count inside [re_lo, re_hi] x [im_lo, im_hi] in sqrt(s)-plane."""
    t = np.linspace(0.0, 1.0, n_per_side, endpoint=False)
    z1 = (re_lo + (re_hi - re_lo) * t) + 1j * im_lo
    z2 = re_hi + 1j * (im_lo + (im_hi - im_lo) * t)
    z3 = (re_hi - (re_hi - re_lo) * t) + 1j * im_hi
    z4 = re_lo + 1j * (im_hi - (im_hi - im_lo) * t)
    cz = np.concatenate([z1, z2, z3, z4, [z1[0]]])
    vals = det_block_A(cz**2, params, spec, sheet=sheet)
    return float(np.sum(np.angle(vals[1:] / vals[:-1])) / (2.0 * np.pi))


def real_axis_zeros(params, spec, sheet, m_lo, m_hi, n_pts=10000):
    """Exact bisection search for real-axis zeros of det A^(sheet)(m^2) on [m_lo, m_hi] GeV."""
    mg = np.linspace(m_lo, m_hi, n_pts)
    vals = np.real(det_block_A(mg**2 + 0j, params, spec, sheet=sheet))
    sc = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) <= 0)[0]
    roots = []
    for idx in sc:
        a, b = mg[idx], mg[idx + 1]
        fa = np.real(det_block_A(a**2 + 0j, params, spec, sheet=sheet))
        for _ in range(50):
            mid = 0.5 * (a + b)
            fm = np.real(det_block_A(mid**2 + 0j, params, spec, sheet=sheet))
            if fa * fm <= 0:
                b = mid
            else:
                a, fa = mid, fm
        roots.append(round(float(0.5 * (a + b) * 1000.0), 2))
    return roots


def verify_adjoint_gradients(ds):
    """Check Numba adjoint gradients against centered finite differences across 21 model specs."""
    rng = np.random.default_rng(12345)
    test_specs = [
        ModelSpec("2ch", 0, 0, 0),
        ModelSpec("2ch", 0, 1, 1),
        ModelSpec("2ch", 2, 1, 1),
        ModelSpec("2ch", 3, -1, 0),
        ModelSpec("2ch", 3, 0, 0),
        ModelSpec("2ch", 3, -1, 0, loop_type="irho"),
        ModelSpec("2ch", 3, -1, 0, bkg_mode="no_feeddown"),
        ModelSpec("2ch", 3, -1, 0, bkg_mode="float_bkg"),
        ModelSpec("2ch", 3, -1, 0, smear=False),
        ModelSpec("3ch_psi3770", 0, 0, 0),
        ModelSpec("3ch_psi3770", 0, 1, 1),
        ModelSpec("3ch_psi3770", 1, 0, 0),
        ModelSpec("3ch_psi3770", 3, -1, 0, bkg_mode="float_bkg"),
        ModelSpec("3ch_psi3770", 4, 0, 0),
        ModelSpec("3ch_chic2", 0, 0, 0),
        ModelSpec("3ch_chic2", 2, 0, 0),
        ModelSpec("4ch", 0, 0, 0),
        ModelSpec("4ch", 0, 1, 1),
        ModelSpec("4ch", 1, 0, 0),
        ModelSpec("4ch", 2, 0, 0),
        ModelSpec("4ch", 3, -1, 0),
    ]
    worst_rel = 0.0
    worst_val = 0.0
    for sp in test_specs:
        th = sample_initial_theta(sp, rng)
        fobj = FastObjective(ds, sp)
        val, g_adj = fobj.val_and_grad(th)
        vdiff = max(abs(val - fobj(th)), abs(val - ds.deviance_and_metrics(th, sp)["total_deviance"]))
        best_rel = 1.0
        for h in (1e-5, 1e-6):
            g_fd = np.zeros_like(th)
            for j in range(len(th)):
                tp = th.copy(); tp[j] += h
                tm = th.copy(); tm[j] -= h
                g_fd[j] = (fobj(tp) - fobj(tm)) / (2.0 * h)
            rel = float(np.max(np.abs(g_adj - g_fd) / np.maximum(1.0, np.abs(g_fd))))
            best_rel = min(best_rel, rel)
        worst_rel = max(worst_rel, best_rel)
        worst_val = max(worst_val, vdiff)
        assert vdiff < 1e-7 and best_rel < 1e-4
    return {"n_specs_tested": len(test_specs), "worst_val_diff": float(f"{worst_val:.3e}"), "worst_grad_rel_err": float(f"{worst_rel:.3e}"), "passed": True}


def main():
    t0 = time.perf_counter()
    data_dir = os.path.join(SCRIPT_DIR, "data")
    with open(os.path.join(SCRIPT_DIR, "results_summary.json")) as f:
        orig_models = json.load(f)["models"]

    # 1. Mathematical unit tests
    run_self_tests()

    ds = CMSDataset(data_dir=data_dir, grid_step=0.005)

    # 2. Adjoint gradient audit
    print("\n=== Verifying Numba Adjoint Gradients Across 21 Specs ===")
    grad_cert = verify_adjoint_gradients(ds)
    print(f"  Passed {grad_cert['n_specs_tested']}/21 specs (worst rel err = {grad_cert['worst_grad_rel_err']:.2e})")

    certs = {"unitary_kmatrix_self_tests": "PASSED", "adjoint_gradient_audit": grad_cert, "topological_nonexistence_certificates": {}}

    # 3A. 4ch_H0_const (exact reproduction: seed=44000, n=160)
    print("\n=== Certificate 1: 4ch_H0_const (no adjacent 7.1-7.2 GeV pole) ===")
    sp_4h0 = ModelSpec("4ch", 0, 0, 0)
    r_4h0 = multistart_fit(ds, sp_4h0, n_restarts=160, seed=44000, verbose=False)
    assert abs(r_4h0["metrics"]["total_deviance"] - orig_models["4ch_H0_const"]["metrics"]["total_deviance"]) < 1e-3
    p_4h0 = sp_4h0.unpack(r_4h0["theta"])
    c4 = {"deviance": round(r_4h0["metrics"]["total_deviance"], 4), "sheets": {}}
    for sh_name, sh in [("---+", (1, 1, 1, 0)), ("----", (1, 1, 1, 1))]:
        w_narrow = round(winding_rect(p_4h0, sp_4h0, sh, 7.00, 7.45, -0.50, -0.001, n_per_side=600), 6)
        w_wide = round(winding_rect(p_4h0, sp_4h0, sh, 6.95, 7.50, -0.80, -0.0005, n_per_side=800), 6)
        assert abs(w_narrow) < 1e-4 and abs(w_wide) < 1e-4
        c4["sheets"][sh_name] = {
            "winding_[7.00,7.45]x[-0.50,-0.001]": w_narrow,
            "winding_[6.95,7.50]x[-0.80,-0.0005]": w_wide,
        }
        print(f"  ({sh_name}): winding_narrow={w_narrow:+.6f}, winding_wide={w_wide:+.6f}")
    certs["topological_nonexistence_certificates"]["4ch_H0_const"] = c4

    # 3B. 3ch_chic2_H0_const (exact reproduction: seed=33000, n=160)
    print("\n=== Certificate 2: 3ch_chic2_H0_const (no adjacent 7.1-7.2 GeV pole) ===")
    sp_3c = ModelSpec("3ch_chic2", 0, 0, 0)
    r_3c = multistart_fit(ds, sp_3c, n_restarts=160, seed=33000, verbose=False)
    assert abs(r_3c["metrics"]["total_deviance"] - orig_models["3ch_chic2_H0_const"]["metrics"]["total_deviance"]) < 1e-3
    w_3c = round(winding_rect(sp_3c.unpack(r_3c["theta"]), sp_3c, (1, 1, 1), 7.00, 7.45, -0.50, -0.001, n_per_side=600), 6)
    assert abs(w_3c) < 1e-4
    print(f"  (---): winding_[7.00,7.45]x[-0.50,-0.001] = {w_3c:+.6f}")
    certs["topological_nonexistence_certificates"]["3ch_chic2_H0_const"] = {
        "deviance": round(r_3c["metrics"]["total_deviance"], 4),
        "sheet_---_winding_[7.00,7.45]x[-0.50,-0.001]": w_3c,
    }

    # 3C. 2ch_H0_const, 2ch_H1_nocontact, 2ch_H2_nocontact, 2ch_H1_contact
    print("\n=== Certificate 3: 2ch_H0_const, 2ch_H1_nocontact, 2ch_H2_nocontact, 2ch_H1_contact ===")
    rng_main = np.random.default_rng(20260203)
    sp_2h0 = ModelSpec("2ch", 0, 0, 0)
    r_2h0 = multistart_fit(ds, sp_2h0, 60, 1001, verbose=False)
    assert abs(r_2h0["metrics"]["total_deviance"] - orig_models["2ch_H0_const"]["metrics"]["total_deviance"]) < 1e-3
    p_2h0 = sp_2h0.unpack(r_2h0["theta"])
    w_2h0_mp = round(winding_rect(p_2h0, sp_2h0, (1, 0), 5.95, 7.50, -0.55, -0.001, n_per_side=600), 6)
    w_2h0_mm = round(winding_rect(p_2h0, sp_2h0, (1, 1), 5.95, 7.50, -0.55, -0.001, n_per_side=600), 6)
    assert abs(w_2h0_mp) < 1e-4 and abs(w_2h0_mm) < 1e-4
    print(f"  2ch_H0_const      : winding(-+)={w_2h0_mp:+.6f}, winding(--)={w_2h0_mm:+.6f} on [5.95,7.50]x[-0.55,-0.001]")
    certs["topological_nonexistence_certificates"]["2ch_H0_const"] = {
        "deviance": round(r_2h0["metrics"]["total_deviance"], 4),
        "sheet_-+_winding_[5.95,7.50]x[-0.55,-0.001]": w_2h0_mp,
        "sheet_--_winding_[5.95,7.50]x[-0.55,-0.001]": w_2h0_mm,
    }
    _ = build_nested_warm_starts(r_2h0["theta"], sp_2h0, ModelSpec("2ch", 0, 1, 1), rng_main)
    r_2h1nc = multistart_fit(ds, ModelSpec("2ch", 1, -1, 0), 60, 1003, verbose=False)
    ws_2h2nc = build_nested_warm_starts(r_2h1nc["theta"], ModelSpec("2ch", 1, -1, 0), ModelSpec("2ch", 2, -1, 0), rng_main)
    r_2h2nc = multistart_fit(ds, ModelSpec("2ch", 2, -1, 0), 60, 1004, warm_starts=ws_2h2nc, verbose=False)
    ws_2h1c = build_nested_warm_starts(r_2h0["theta"], sp_2h0, ModelSpec("2ch", 1, 0, 0), np.random.default_rng(11011))
    r_2h1c = multistart_fit(ds, ModelSpec("2ch", 1, 0, 0), 60, 1011, warm_starts=ws_2h1c, verbose=False)

    for nm, r, sp in [
        ("2ch_H1_nocontact", r_2h1nc, ModelSpec("2ch", 1, -1, 0)),
        ("2ch_H2_nocontact", r_2h2nc, ModelSpec("2ch", 2, -1, 0)),
        ("2ch_H1_contact",   r_2h1c,  ModelSpec("2ch", 1,  0, 0)),
    ]:
        assert abs(r["metrics"]["total_deviance"] - orig_models[nm]["metrics"]["total_deviance"]) < 1e-3
        w = round(winding_rect(sp.unpack(r["theta"]), sp, (1, 1), 7.00, 7.45, -0.50, -0.001, n_per_side=600), 6)
        assert abs(w) < 1e-4
        print(f"  {nm:18s}: winding(--)_[7.00,7.45]x[-0.50,-0.001] = {w:+.6f}")
        certs["topological_nonexistence_certificates"][nm] = {
            "deviance": round(r["metrics"]["total_deviance"], 4),
            "sheet_--_winding_[7.00,7.45]x[-0.50,-0.001]": w,
        }

    # 3C2. 3ch_psi3770_H0_const and 3ch_psi3770_H1_contact
    print("\n=== Certificate 3B: 3ch_psi3770_H0_const & 3ch_psi3770_H1_contact ===")
    sp_3h0 = ModelSpec("3ch_psi3770", 0, 0, 0)
    r_3h0 = multistart_fit(ds, sp_3h0, 60, 2001, verbose=False)
    assert abs(r_3h0["metrics"]["total_deviance"] - orig_models["3ch_psi3770_H0_const"]["metrics"]["total_deviance"]) < 1e-3
    p_3h0 = sp_3h0.unpack(r_3h0["theta"])
    w_3h0_mmp = round(winding_rect(p_3h0, sp_3h0, (1, 1, 0), 6.70, 7.00, -0.50, -0.001, n_per_side=600), 6)
    w_3h0_mmm = round(winding_rect(p_3h0, sp_3h0, (1, 1, 1), 6.70, 7.45, -0.50, -0.001, n_per_side=600), 6)
    assert abs(w_3h0_mmp) < 1e-4 and abs(w_3h0_mmm) < 1e-4
    print(f"  3ch_psi3770_H0_const  : winding(--+)_[6.70,7.00]={w_3h0_mmp:+.6f}, winding(---)_[6.70,7.45]={w_3h0_mmm:+.6f}")
    certs["topological_nonexistence_certificates"]["3ch_psi3770_H0_const"] = {
        "deviance": round(r_3h0["metrics"]["total_deviance"], 4),
        "sheet_--+_winding_[6.70,7.00]x[-0.50,-0.001]": w_3h0_mmp,
        "sheet_---_winding_[6.70,7.45]x[-0.50,-0.001]": w_3h0_mmm,
    }

    sp_3h1 = ModelSpec("3ch_psi3770", 1, 0, 0)
    r_3h1 = multistart_fit(ds, sp_3h1, 60, 2003, warm_starts=build_nested_warm_starts(r_3h0["theta"], sp_3h0, sp_3h1, np.random.default_rng(1)), verbose=False)
    assert abs(r_3h1["metrics"]["total_deviance"] - orig_models["3ch_psi3770_H1_contact"]["metrics"]["total_deviance"]) < 1e-3
    p_3h1 = sp_3h1.unpack(r_3h1["theta"])
    w_3h1_mmp = round(winding_rect(p_3h1, sp_3h1, (1, 1, 0), 6.70, 7.00, -0.50, -0.001, n_per_side=600), 6)
    w_3h1_mmm_69 = round(winding_rect(p_3h1, sp_3h1, (1, 1, 1), 6.70, 7.00, -0.50, -0.001, n_per_side=600), 6)
    w_3h1_mmm_71 = round(winding_rect(p_3h1, sp_3h1, (1, 1, 1), 7.00, 7.45, -0.50, -0.001, n_per_side=600), 6)
    assert abs(w_3h1_mmp) < 1e-4 and abs(w_3h1_mmm_69) < 1e-4 and abs(w_3h1_mmm_71 - 1.0) < 1e-4
    print(f"  3ch_psi3770_H1_contact: winding(--+)_[6.70,7.00]={w_3h1_mmp:+.6f}, winding(---)_[6.70,7.00]={w_3h1_mmm_69:+.6f}, winding(---)_[7.00,7.45]={w_3h1_mmm_71:+.6f}")
    certs["topological_nonexistence_certificates"]["3ch_psi3770_H1_contact"] = {
        "deviance": round(r_3h1["metrics"]["total_deviance"], 4),
        "sheet_--+_winding_[6.70,7.00]x[-0.50,-0.001]": w_3h1_mmp,
        "sheet_---_winding_[6.70,7.00]x[-0.50,-0.001]": w_3h1_mmm_69,
        "sheet_---_winding_[7.00,7.45]x[-0.50,-0.001]": w_3h1_mmm_71,
    }

    # 3D. Exact submitted 2ch_nofd_H3, 3ch_psi3770_nofd_H3, and 3ch_psi3770_nofd_H4
    print("\n=== Certificate 4: Exact 2ch_nofd_H3, 3ch_psi3770_nofd_H3 (no X(6600)) & 3ch_psi3770_nofd_H4 ===")
    specs = {
        "2ch_H2_nocontact": ModelSpec("2ch", 2, -1, 0), "2ch_H3_nocontact": ModelSpec("2ch", 3, -1, 0),
        "2ch_H3_contact": ModelSpec("2ch", 3, 0, 0), "2ch_H4_nocontact": ModelSpec("2ch", 4, -1, 0),
        "3ch_psi3770_H0_const": ModelSpec("3ch_psi3770", 0, 0, 0), "3ch_psi3770_H0_lin": ModelSpec("3ch_psi3770", 0, 1, 1),
        "3ch_psi3770_H1_contact": ModelSpec("3ch_psi3770", 1, 0, 0), "3ch_psi3770_H2_contact": ModelSpec("3ch_psi3770", 2, 0, 0),
        "3ch_psi3770_H3_nocontact": ModelSpec("3ch_psi3770", 3, -1, 0), "3ch_psi3770_H3_contact": ModelSpec("3ch_psi3770", 3, 0, 0),
        "3ch_psi3770_H4_nocontact": ModelSpec("3ch_psi3770", 4, -1, 0), "3ch_psi3770_H4_contact": ModelSpec("3ch_psi3770", 4, 0, 0),
        "3ch_chic2_H3_nocontact": ModelSpec("3ch_chic2", 3, -1, 0), "3ch_chic2_H4_nocontact": ModelSpec("3ch_chic2", 4, -1, 0),
        "4ch_H3_nocontact": ModelSpec("4ch", 3, -1, 0), "2ch_irho_H3_nocontact": ModelSpec("2ch", 3, -1, 0, loop_type="irho"),
        "3ch_psi3770_irho_H3_nocontact": ModelSpec("3ch_psi3770", 3, -1, 0, loop_type="irho"),
        "2ch_nofd_H3": ModelSpec("2ch", 3, -1, 0, bkg_mode="no_feeddown"), "2ch_nofd_H4": ModelSpec("2ch", 4, -1, 0, bkg_mode="no_feeddown"),
        "2ch_float_H3": ModelSpec("2ch", 3, -1, 0, bkg_mode="float_bkg"), "2ch_float_H4": ModelSpec("2ch", 4, -1, 0, bkg_mode="float_bkg"),
        "3ch_psi3770_nofd_H3": ModelSpec("3ch_psi3770", 3, -1, 0, bkg_mode="no_feeddown"),
        "3ch_psi3770_nofd_H4": ModelSpec("3ch_psi3770", 4, -1, 0, bkg_mode="no_feeddown"),
    }
    ws_2h3 = build_nested_warm_starts(r_2h2nc["theta"], specs["2ch_H2_nocontact"], specs["2ch_H3_nocontact"], rng_main)
    r_2h3 = multistart_fit(ds, specs["2ch_H3_nocontact"], 60, 1005, warm_starts=ws_2h3, verbose=False)
    for a, b in [
        ("2ch_H3_nocontact", "2ch_H3_contact"),
        ("2ch_H3_nocontact", "2ch_H4_nocontact"), ("3ch_psi3770_H0_const", "3ch_psi3770_H0_lin"),
        ("3ch_psi3770_H0_const", "3ch_psi3770_H1_contact"), ("3ch_psi3770_H1_contact", "3ch_psi3770_H2_contact"),
        ("2ch_H3_nocontact", "3ch_psi3770_H3_nocontact"), ("3ch_psi3770_H2_contact", "3ch_psi3770_H3_contact"),
        ("3ch_psi3770_H3_nocontact", "3ch_psi3770_H3_contact"), ("3ch_psi3770_H3_nocontact", "3ch_psi3770_H4_nocontact"),
        ("3ch_psi3770_H3_contact", "3ch_psi3770_H4_contact"), ("3ch_psi3770_H4_nocontact", "3ch_psi3770_H4_contact"),
        ("2ch_H3_nocontact", "3ch_chic2_H3_nocontact"), ("3ch_chic2_H3_nocontact", "3ch_chic2_H4_nocontact"),
        ("3ch_chic2_H3_nocontact", "4ch_H3_nocontact"), ("2ch_H3_nocontact", "2ch_irho_H3_nocontact"),
        ("3ch_psi3770_H3_nocontact", "3ch_psi3770_irho_H3_nocontact"),
    ]:
        build_nested_warm_starts(np.zeros(specs[a].n_params), specs[a], specs[b], rng_main)

    # Exact 2ch_nofd_H3
    ws_2nf3 = build_nested_warm_starts(r_2h3["theta"], specs["2ch_H3_nocontact"], specs["2ch_nofd_H3"], rng_main)
    r_2nf3 = multistart_fit(ds, specs["2ch_nofd_H3"], 30, 6001, warm_starts=ws_2nf3, verbose=False)
    assert abs(r_2nf3["metrics"]["total_deviance"] - orig_models["2ch_nofd_H3"]["metrics"]["total_deviance"]) < 1e-3
    w_2nf3_66 = round(winding_rect(specs["2ch_nofd_H3"].unpack(r_2nf3["theta"]), specs["2ch_nofd_H3"], (1, 0), 6.30, 6.75, -0.55, -0.001, n_per_side=600), 6)
    assert abs(w_2nf3_66) < 1e-4
    print(f"  2ch_nofd_H3           : winding(-+)_[6.30,6.75]x[-0.55,-0.001] = {w_2nf3_66:+.6f}")
    certs["topological_nonexistence_certificates"]["2ch_nofd_H3"] = {
        "deviance": round(r_2nf3["metrics"]["total_deviance"], 4),
        "sheet_-+_winding_[6.30,6.75]x[-0.55,-0.001]": w_2nf3_66,
    }
    for a, b in [("2ch_nofd_H3", "2ch_nofd_H4"), ("2ch_H3_nocontact", "2ch_float_H3"), ("2ch_float_H3", "2ch_float_H4")]:
        build_nested_warm_starts(np.zeros(specs[a].n_params), specs[a], specs[b], rng_main)

    r_3h3 = multistart_fit(ds, specs["3ch_psi3770_H3_nocontact"], 30, 2005, verbose=False)
    r_nf3 = multistart_fit(
        ds, specs["3ch_psi3770_nofd_H3"], 30, 6005,
        warm_starts=build_nested_warm_starts(r_3h3["theta"], specs["3ch_psi3770_H3_nocontact"], specs["3ch_psi3770_nofd_H3"], rng_main),
        verbose=False,
    )
    assert abs(r_nf3["metrics"]["total_deviance"] - orig_models["3ch_psi3770_nofd_H3"]["metrics"]["total_deviance"]) < 1e-3
    w_nf3_66 = round(winding_rect(specs["3ch_psi3770_nofd_H3"].unpack(r_nf3["theta"]), specs["3ch_psi3770_nofd_H3"], (1, 0, 0), 6.30, 6.75, -0.55, -0.001, n_per_side=600), 6)
    assert abs(w_nf3_66) < 1e-4
    print(f"  3ch_psi3770_nofd_H3   : winding(-++)_[6.30,6.75]x[-0.55,-0.001] = {w_nf3_66:+.6f}")
    certs["topological_nonexistence_certificates"]["3ch_psi3770_nofd_H3"] = {
        "deviance": round(r_nf3["metrics"]["total_deviance"], 4),
        "sheet_-++_winding_[6.30,6.75]x[-0.55,-0.001]": w_nf3_66,
    }
    r_nf4 = multistart_fit(
        ds, specs["3ch_psi3770_nofd_H4"], 30, 6006,
        warm_starts=build_nested_warm_starts(r_nf3["theta"], specs["3ch_psi3770_nofd_H3"], specs["3ch_psi3770_nofd_H4"], rng_main),
        verbose=False,
    )
    assert abs(r_nf4["metrics"]["total_deviance"] - orig_models["3ch_psi3770_nofd_H4"]["metrics"]["total_deviance"]) < 1e-4
    sp_nf4 = specs["3ch_psi3770_nofd_H4"]
    p_nf4 = sp_nf4.unpack(r_nf4["theta"])
    th1 = 2.0 * MASS_JPSI - 1e-5
    rz_phys = real_axis_zeros(p_nf4, sp_nf4, (0, 0, 0), 4.5, th1, n_pts=10000)
    w_phys_lhp = round(winding_rect(p_nf4, sp_nf4, (0, 0, 0), 5.50, 6.25, -0.50, -0.001, n_per_side=600), 6)
    w_phys_uhp = round(winding_rect(p_nf4, sp_nf4, (0, 0, 0), 5.50, 6.25,  0.001, 0.50, n_per_side=600), 6)
    rz_adj = real_axis_zeros(p_nf4, sp_nf4, (1, 0, 0), 4.5, th1, n_pts=10000)
    w_adj_near = round(winding_rect(p_nf4, sp_nf4, (1, 0, 0), 5.95, 6.25, -0.50, -0.001, n_per_side=600), 6)
    rz_nonadj = real_axis_zeros(p_nf4, sp_nf4, (0, 0, 1), 4.5, th1, n_pts=10000)
    deep_adj = [
        {"mass_MeV": round(po["mass_MeV"], 2), "width_MeV": round(po["width_MeV"], 2), "Z_tilde": round(po["Z_tilde"], 4)}
        for po in find_poles_on_sheet(p_nf4, sp_nf4, (1, 0, 0), re_range=(5.4, 6.25), im_range=(-0.60, 0.01), n_re=35, n_im=16)
    ]
    assert len(rz_phys) == 0 and abs(w_phys_lhp) < 1e-4 and abs(w_phys_uhp) < 1e-4
    assert all(m < 5950.0 for m in rz_adj) and abs(w_adj_near) < 1e-4
    print(f"  (+++): real_zeros_[4.5,6.194]={rz_phys}, LHP={w_phys_lhp:+.6f}, UHP={w_phys_uhp:+.6f}")
    print(f"  (-++): real_zeros_[4.5,6.194]={rz_adj}, winding_[5.95,6.25]x[-0.50,-0.001]={w_adj_near:+.6f}, deep_poles={deep_adj}")
    print(f"  (++-): real_zeros_[4.5,6.194]={rz_nonadj}")
    certs["topological_nonexistence_certificates"]["3ch_psi3770_nofd_H4"] = {
        "deviance": round(r_nf4["metrics"]["total_deviance"], 4),
        "bare_masses_GeV": [round(float(x), 4) for x in p_nf4["m_poles"]],
        "sheet_+++_real_zeros_[4.5,6.194]_MeV": rz_phys,
        "sheet_+++_winding_[5.50,6.25]x[-0.50,-0.001]": w_phys_lhp,
        "sheet_+++_winding_[5.50,6.25]x[0.001,0.50]": w_phys_uhp,
        "sheet_-++_real_zeros_[4.5,6.194]_MeV": rz_adj,
        "sheet_-++_winding_[5.95,6.25]x[-0.50,-0.001]": w_adj_near,
        "sheet_-++_deep_subthreshold_poles_below_5950MeV": deep_adj,
        "sheet_++-_real_zeros_[4.5,6.194]_MeV": rz_nonadj,
    }

    certs["elapsed_s"] = round(time.perf_counter() - t0, 1)
    out_path = os.path.join(SCRIPT_DIR, "nonexistence_certificates.json")
    with open(out_path, "w") as f:
        json.dump(certs, f, indent=2)
    print(f"\n=== ALL CERTIFICATES PASSED in {certs['elapsed_s']}s! Saved {out_path} ===")


if __name__ == "__main__":
    main()
