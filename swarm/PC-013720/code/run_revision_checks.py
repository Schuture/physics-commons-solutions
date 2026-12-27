"""Revision computation & external-validation runner for PC-013720.

Generates submission/data/revision_checks.json and updates Q_scatt and matched
Zhong et al. (2026) benchmarks in submission/data/production_modes_v2.json:
  1. Matched Zhong et al. (2026, arXiv:2611.22417) hadron-quark i-mode external
     validation (gamma=1.9 K=90.0, gamma=2.0 K=200.0; Delta eps = 80..240 MeV/fm^3)
     comparing Re f, |Im f|, Q_scatt (exact 4*pi), Ihat, sqrt(A_n), GR Cowling Q_Cow,
     and 2*Eq.(18) phase shifts against digitized Figs. 1(e,f), 2(e,f), and 5.
  2. Rest-mass polytrope Gamma=2, K=100 (M=1.4 Msun) f-mode benchmark.
  3. Pereira et al. (2025, arXiv:2504.16911) model-by-model comparison using
     published Fig. 2 (Q_f, Q_g), Fig. 3 (-Delta phi_f, -Delta phi_g), Fig. 4 (tau_g),
     and Fig. 5 (f_g), plus detuned eigenfunction diagnostics at n_q/n_h=1.10.
  4. Counsell et al. (2025, arXiv:2504.06181) EOS 500.dat exact piecewise GR Cowling
     modes & phase shifts (M=1.2..2.0 Msun + convergence check) next to full GR + EOB.
"""
import os, sys, json, time
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
sys.path.insert(0, os.path.dirname(__file__))

from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import brentq

from eos import (
    EnergyPolytropeCSS, RestMassPolytrope, PereiraHybridEOS, TabulatedPTEOS,
    MSUN_KM, MSUN_S, KM_TO_S, MEV_FM3_TO_KM2,
)
from tov_pert import solve_tov, integrate_interior, compute_overlap_integrals
from cowling import solve_gr_cowling_mode, verify_cowling_smooth_tanh
from run_production_modes import (
    SLY4_PATH, C500_PATH, fast_find_star, extract_pole_cauchy, miao_freq_guess_hz,
    lam_at_mu0, fit_mu0,
)
from run_production_eob import run_imode_pair
from eob_inspiral import analytic_estimates

BASE = os.path.join(os.path.dirname(__file__), "..")
MODES_PATH = os.path.join(BASE, "data", "production_modes_v2.json")
EOB_PATH = os.path.join(BASE, "data", "production_eob.json")
REV_PATH = os.path.join(BASE, "data", "revision_checks.json")

# Digitized Zhong et al. (2026) arXiv:2611.22417 Figs. 1(e,f), 2(e,f), and 5
ZHONG_PUB = {
    (1.9, 80):  {"Re_f": 834.37,  "Im_f": 1.488e-6, "Q_scatt": 2.0864e-3, "Q_Cow": 2.0011e-3, "sqrt_An": 1.8471e-3, "dphi2_fig5": 8.3073e-3, "R_inv": 14.873},
    (1.9, 120): {"Re_f": 1026.78, "Im_f": 4.069e-5, "Q_scatt": 7.3525e-3, "Q_Cow": 7.2705e-3, "sqrt_An": 6.3176e-3, "dphi2_fig5": None,      "R_inv": 14.573},
    (1.9, 160): {"Re_f": 1194.88, "Im_f": 4.072e-4, "Q_scatt": 1.7835e-2, "Q_Cow": 1.7679e-2, "sqrt_An": 1.4921e-2, "dphi2_fig5": 2.6353e-1, "R_inv": 14.034},
    (1.9, 200): {"Re_f": 1340.95, "Im_f": 1.559e-3, "Q_scatt": 2.9009e-2, "Q_Cow": 2.8551e-2, "sqrt_An": 2.3705e-2, "dphi2_fig5": None,      "R_inv": 13.406},
    (1.9, 240): {"Re_f": 1468.50, "Im_f": 3.305e-3, "Q_scatt": 3.6922e-2, "Q_Cow": 3.5973e-2, "sqrt_An": 2.9549e-2, "dphi2_fig5": 6.2075e-1, "R_inv": 12.786},
    (2.0, 80):  {"Re_f": 827.54,  "Im_f": 4.759e-7, "Q_scatt": 1.2415e-3, "Q_Cow": 1.1697e-3, "sqrt_An": 1.1002e-3, "dphi2_fig5": 2.7909e-3, "R_inv": 14.368},
    (2.0, 120): {"Re_f": 1015.92, "Im_f": 1.520e-5, "Q_scatt": 4.7097e-3, "Q_Cow": 4.6554e-3, "sqrt_An": 4.0529e-3, "dphi2_fig5": None,      "R_inv": 14.203},
    (2.0, 160): {"Re_f": 1185.38, "Im_f": 2.484e-4, "Q_scatt": 1.4402e-2, "Q_Cow": 1.4385e-2, "sqrt_An": 1.2065e-2, "dphi2_fig5": 1.6863e-1, "R_inv": 13.791},
    (2.0, 200): {"Re_f": 1336.13, "Im_f": 1.324e-3, "Q_scatt": 2.7296e-2, "Q_Cow": 2.7087e-2, "sqrt_An": 2.2316e-2, "dphi2_fig5": None,      "R_inv": 13.221},
    (2.0, 240): {"Re_f": 1467.70, "Im_f": 3.304e-3, "Q_scatt": 3.7398e-2, "Q_Cow": 3.6732e-2, "sqrt_An": 2.9925e-2, "dphi2_fig5": 6.2254e-1, "R_inv": 12.635},
}

# Digitized Pereira et al. (2025) arXiv:2504.16911 Figs. 2, 3, 4, 5
PEREIRA_PUB = {
    (1.4, 1.075): {"Q_f": None,   "Q_g": None,    "dphi_f": None,  "dphi_g": 4.8701e0,  "tau_g": None,     "f_g": None},
    (1.4, 1.100): {"Q_f": 0.6155, "Q_g": -0.0826, "dphi_f": 87.68, "dphi_g": 1.3175e1,  "tau_g": 7.208e7,  "f_g": 586.7},
    (1.4, 1.150): {"Q_f": 0.6150, "Q_g": -0.0245, "dphi_f": 90.95, "dphi_g": 7.8087e-1, "tau_g": 1.192e7,  "f_g": None},
    (1.4, 1.200): {"Q_f": 0.6143, "Q_g": +0.0005, "dphi_f": 94.57, "dphi_g": 2.0509e-4, "tau_g": 1.217e6,  "f_g": None},
    (1.4, 1.300): {"Q_f": 0.6124, "Q_g": -0.0171, "dphi_f": 86.68, "dphi_g": 1.9107e-1, "tau_g": 6.081e4,  "f_g": 996.8},
    (1.4, 1.400): {"Q_f": 0.6092, "Q_g": +0.0018, "dphi_f": 81.30, "dphi_g": 1.6165e-3, "tau_g": 5.226e3,  "f_g": None},
    (1.4, 1.500): {"Q_f": 0.6046, "Q_g": -0.0052, "dphi_f": 76.33, "dphi_g": 1.0044e-2, "tau_g": 7.441e2,  "f_g": 1287.0},
    (1.4, 1.600): {"Q_f": 0.5988, "Q_g": -0.0184, "dphi_f": 63.24, "dphi_g": 1.0278e-1, "tau_g": 1.649e2,  "f_g": None},
    (1.4, 1.700): {"Q_f": 0.5926, "Q_g": -0.0349, "dphi_f": 56.34, "dphi_g": 3.0186e-1, "tau_g": 5.489e1,  "f_g": 1525.1},
    (1.4, 1.800): {"Q_f": 0.5868, "Q_g": -0.0479, "dphi_f": 47.60, "dphi_g": 4.7130e-1, "tau_g": 2.643e1,  "f_g": None},
    (1.4, 1.900): {"Q_f": 0.5820, "Q_g": -0.0590, "dphi_f": 39.38, "dphi_g": 6.0429e-1, "tau_g": 1.648e1,  "f_g": 1720.2},
    (1.8, 1.100): {"Q_f": 0.7229, "Q_g": +0.0025, "dphi_f": 34.26, "dphi_g": 3.6951e-3, "tau_g": 1.071e7,  "f_g": 587.9},
    (1.8, 1.300): {"Q_f": 0.7135, "Q_g": +0.0228, "dphi_f": 27.01, "dphi_g": 1.0086e-1, "tau_g": 2.710e4,  "f_g": 990.9},
    (1.8, 1.500): {"Q_f": 0.7072, "Q_g": +0.0323, "dphi_f": 20.67, "dphi_g": 1.1385e-1, "tau_g": 2.360e3,  "f_g": 1257.6},
    (1.8, 1.700): {"Q_f": 0.7058, "Q_g": +0.0471, "dphi_f": 14.28, "dphi_g": 1.5839e-1, "tau_g": 8.889e2,  "f_g": 1460.2},
    (1.8, 1.900): {"Q_f": 0.7094, "Q_g": +0.0522, "dphi_f": 11.16, "dphi_g": 1.3804e-1, "tau_g": 7.319e2,  "f_g": 1624.3},
    (2.0, 1.100): {"Q_f": 0.7770, "Q_g": +0.0104, "dphi_f": 23.71, "dphi_g": 4.1099e-2, "tau_g": 2.490e7,  "f_g": 575.4},
    (2.0, 1.300): {"Q_f": 0.7688, "Q_g": +0.0408, "dphi_f": 17.77, "dphi_g": 2.0451e-1, "tau_g": 9.854e4,  "f_g": 963.8},
    (2.0, 1.500): {"Q_f": 0.7667, "Q_g": +0.0550, "dphi_f": 12.60, "dphi_g": 2.0664e-1, "tau_g": 1.236e4,  "f_g": 1215.5},
    (2.0, 1.700): {"Q_f": 0.7712, "Q_g": +0.0677, "dphi_f": 9.68,  "dphi_g": 2.0343e-1, "tau_g": 9.404e3,  "f_g": 1403.2},
    (2.0, 1.900): {"Q_f": 0.7825, "Q_g": +0.0846, "dphi_f": 6.74,  "dphi_g": 2.1835e-1, "tau_g": 1.835e5,  "f_g": 1552.8},
}


def _worker_zhong(args):
    gam, K_km, de, fg = args
    t0 = time.time()
    eos = EnergyPolytropeCSS(gamma=gam, K_km=K_km, eps_t_MeV=400.0, delta_eps_MeV=de, cs2_q=0.6)
    st, _ = fast_find_star(eos, 1.4)
    im = extract_pole_cauchy(
        st, fg, mode_type="i", bracket_fracs=(0.03, 0.08),
        rtol=1e-9, n_max=16, dps=45, do_qnm=True, do_nz=True, do_ov=True, do_zerilli=False,
    )
    cow_list = solve_gr_cowling_mode(st, fg * 0.85, fg * 1.15, n_scan=10, dr_surf=1e-3, rtol=1e-8)
    cow = cow_list[0] if cow_list else None
    q = im["qnm"]
    nz = im["near_zone"]
    pub = ZHONG_PUB[(gam, int(de))]
    tail = float(np.exp(np.pi * im["omega"] * st.M))
    dphi2_eq18 = float(2.0 * 0.04325 * (q["Q_scatt"] / 1e-3) ** 2 * (100.0 / im["f_hz"]) ** 2 * (st.R / 12.0) ** 2)
    return {
        "gamma": gam,
        "K_km": K_km,
        "delta_eps_MeV": float(de),
        "R_km": float(st.R),
        "Rq_over_R": float(st.R_pt / st.R),
        "Lambda_static": float(st.Lambda_static),
        "i_mode": im,
        "cowling": cow,
        "tail_exp_piMw": tail,
        "Q_scatt_over_Ihat": float(q["Q_scatt"] / im["Ihat"]),
        "dphi2_zhong_eq18": dphi2_eq18,
        "published_zhong": pub,
        "rel_err_Re_f": float(abs(im["f_hz"] / pub["Re_f"] - 1.0)),
        "rel_err_Im_f": float(abs(q["gamma_hz"] / pub["Im_f"] - 1.0)),
        "rel_err_Q_scatt": float(abs(q["Q_scatt"] / pub["Q_scatt"] - 1.0)),
        "rel_err_sqrt_An": float(abs(nz["sqrt_An"] / pub["sqrt_An"] - 1.0)) if (nz and "sqrt_An" in nz) else None,
        "rel_err_Ihat_vs_pub_sqrt_An": float(abs(im["Ihat"] / pub["sqrt_An"] - 1.0)),
        "elapsed_s": float(time.time() - t0),
    }


def _rescale_qscatt_inplace(obj):
    """Correct Q_scatt in existing saved JSON records from 2*pi to exact 4*pi (factor 1/sqrt(2))."""
    inv_rt2 = 1.0 / np.sqrt(2.0)
    if isinstance(obj, dict):
        if "Q_scatt" in obj and isinstance(obj["Q_scatt"], (int, float)):
            obj["Q_scatt"] = float(obj["Q_scatt"] * inv_rt2)
        for v in obj.values():
            _rescale_qscatt_inplace(v)
    elif isinstance(obj, list):
        for item in obj:
            _rescale_qscatt_inplace(item)


def main():
    t_all = time.time()
    n_workers = int(os.environ.get("PC_WORKERS", "2"))
    md = json.load(open(MODES_PATH))
    ed = json.load(open(EOB_PATH))

    # =========================================================================
    # 1. Matched Zhong et al. (2026) 10-model external coupling validation
    # =========================================================================
    print(f"=== 1. Zhong et al. (2026) Matched-Model Validation (K=90, 200; {n_workers} workers) ===", flush=True)
    jobs_z = [
        (1.9, 90.0, 80.0, 834.4),
        (1.9, 90.0, 120.0, 1026.8),
        (1.9, 90.0, 160.0, 1194.9),
        (1.9, 90.0, 200.0, 1341.0),
        (1.9, 90.0, 240.0, 1468.5),
        (2.0, 200.0, 80.0, 827.5),
        (2.0, 200.0, 120.0, 1015.9),
        (2.0, 200.0, 160.0, 1185.4),
        (2.0, 200.0, 200.0, 1336.1),
        (2.0, 200.0, 240.0, 1467.7),
    ]
    zhong_matched = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_worker_zhong, j): j for j in jobs_z}
        for fu in as_completed(futs):
            rec = fu.result()
            zhong_matched.append(rec)
            im = rec["i_mode"]; q = im["qnm"]; nz = im["near_zone"]; pub = rec["published_zhong"]
            print(
                f"  g={rec['gamma']} de={rec['delta_eps_MeV']:3.0f} ({rec['elapsed_s']:.1f}s) | R={rec['R_km']:.3f} (pub {pub['R_inv']:.3f}) "
                f"| Re f={im['f_hz']:7.2f} ({pub['Re_f']:7.2f}) | |Im f|={q['gamma_hz']:.3e} ({pub['Im_f']:.3e}) "
                f"| Q_sc={q['Q_scatt']:.4e} ({pub['Q_scatt']:.4e}, err={rec['rel_err_Q_scatt']*100:.2f}%) "
                f"| Ihat={im['Ihat']:.4e} sqrtAn={nz['sqrt_An']:.4e} (pub {pub['sqrt_An']:.4e}) | Q/Ihat={rec['Q_scatt_over_Ihat']:.4f} vs exp={rec['tail_exp_piMw']:.4f}",
                flush=True,
            )
    zhong_matched.sort(key=lambda r: (r["gamma"], r["delta_eps_MeV"]))

    # =========================================================================
    # 2. Rest-mass polytrope Gamma=2, K=100 (M=1.4 Msun) f-mode benchmark
    # =========================================================================
    print("\n=== 2. Polytrope Gamma=2, K=100 (M=1.4 Msun) f-mode Benchmark ===", flush=True)
    eos_poly = RestMassPolytrope(gamma=2.0, K_msun=100.0)
    st_poly, _ = fast_find_star(eos_poly, 1.4, rtol=1e-11, atol=1e-13)
    fm_poly = extract_pole_cauchy(st_poly, 1580.0, mode_type="f", bracket_fracs=(0.10, 0.25), do_qnm=True, do_nz=True, do_ov=True)
    poly_bench = {
        "M_msun": 1.4, "R_km": float(st_poly.R), "C": float(st_poly.M / st_poly.R),
        "k2_static": float(st_poly.k2_static), "Lambda_static": float(st_poly.Lambda_static),
        "f_mode": fm_poly,
        "Lambda_f_over_static": float(fm_poly["Lambda"] / st_poly.Lambda_static),
        "Q_scatt_over_Ihat": float(fm_poly["qnm"]["Q_scatt"] / fm_poly["Ihat"]),
        "tail_exp_piMw": float(np.exp(np.pi * fm_poly["omega"] * st_poly.M)),
    }
    print(
        f"  Poly(G=2,K=100,1.4): R={st_poly.R:.4f}, Lam_stat={st_poly.Lambda_static:.3f} | "
        f"f_f={fm_poly['f_hz']:.2f} Hz, T_QNM={fm_poly['qnm']['T_qnm_s']:.4f} s, Lam_f={fm_poly['Lambda']:.2f} "
        f"(Lam_f/stat={poly_bench['Lambda_f_over_static']:.4f}), Ihat={fm_poly['Ihat']:.4f}, "
        f"sqrtAn={fm_poly['near_zone']['sqrt_An']:.4f}, Q_sc={fm_poly['qnm']['Q_scatt']:.4f}",
        flush=True,
    )

    # =========================================================================
    # 3. Update production_modes_v2.json cleanly (4*pi Q_scatt + matched Zhong)
    # =========================================================================
    if "zhong_unmatched_R13_14" not in md:
        old_z = json.loads(json.dumps(md["zhong"]))
        _rescale_qscatt_inplace(old_z)
        md["zhong_unmatched_R13_14"] = old_z
        # Rescale Q_scatt once in pereira, counsell_500, mzl_surrogates (guarded by flag!)
        if not md.get("q_scatt_4pi_fixed", False):
            for k in ("pereira", "counsell_500", "mzl_surrogates"):
                _rescale_qscatt_inplace(md[k])
            md["q_scatt_4pi_fixed"] = True
    md["zhong"] = zhong_matched
    with open(MODES_PATH, "w") as f:
        json.dump(md, f, indent=2)
    print(f"\nUpdated {MODES_PATH} with 4*pi Q_scatt and 10 matched Zhong models.", flush=True)

    # =========================================================================
    # 4. Pereira et al. (2025) Model-by-Model Published Comparison & Detuning
    # =========================================================================
    print("\n=== 4. Pereira et al. (2025) Published Comparison & Detuning Profiles ===", flush=True)
    # Map EOB fd=1 results for 1.4+1.4, 1.8+1.4, 2.0+1.4
    eob_14 = {round(x["nq"], 3): x for x in ed["pereira_eob_fd1_f200"]}
    eob_asym = {(round(x["m1"], 1), round(x["nq"], 3)): x for x in ed["asymmetric_fd1_check"]}
    pereira_cmp = []
    for r in md["pereira"]:
        M = round(r["M_msun"], 1); nq = round(r["nq_over_nh"], 3)
        pub = PEREIRA_PUB[(M, nq)]
        e1 = None; e2 = None
        if M == 1.4 and nq in eob_14:
            e1 = eob_14[nq]["fd1_1star"]["dphi_eob_end"]
            if eob_14[nq].get("fd1_2star"):
                e2 = eob_14[nq]["fd1_2star"]["dphi_eob_end"]
        elif (M, nq) in eob_asym:
            e1 = eob_asym[(M, nq)]["ev"]["dphi_eob_end"]
        pub_dg = pub["dphi_g"]
        red_1star = float(pub_dg / abs(e1)) if (pub_dg is not None and e1 is not None) else None
        red_15pn = float(pub_dg / abs(r["dphi_15pn_M14"])) if pub_dg is not None else None
        rec_c = {
            "M_msun": M, "nq_over_nh": nq, "R_km": r["R_km"], "Rq_over_R": r["Rq_over_R"],
            "f_i_hz": r["i_mode"]["f_hz"], "f_i_pub_hz": pub["f_g"],
            "T_qnm_s": r["i_mode"]["qnm"]["T_qnm_s"], "tau_g_pub_s": pub["tau_g"],
            "Lambda_i": r["Lambda_i_use"], "Ihat_i": r["i_mode"]["Ihat"],
            "Q_f_ours": r["f_mode"]["overlaps"]["Q_Pereira"], "Q_f_pub": pub["Q_f"],
            "Q_g_ours_onpole": r["i_mode"]["overlaps"]["Q_Pereira"], "Q_g_pub": pub["Q_g"],
            "dphi_g_pub_fig3": pub_dg,
            "dphi_15pn_1star": r["dphi_15pn_M14"],
            "dphi_eob_fd1_1star": e1, "dphi_eob_fd1_2star": e2,
            "pub_over_eob_1star": red_1star, "pub_over_15pn": red_15pn,
            "crossed_schw_isco": r["crossed_M14_schw"],
        }
        pereira_cmp.append(rec_c)
        if e1 is not None:
            print(
                f"  ({M:.1f},{nq:.2f}): Q_g pub={str(pub['Q_g']):>7s} vs ours={rec_c['Q_g_ours_onpole']:+.4f} "
                f"| Fig3={pub_dg:.4e} vs EOB1={abs(e1):.4e} (ratio={red_1star:.2f}x) "
                f"| tau pub={pub['tau_g']:.2e} vs ours={rec_c['T_qnm_s']:.2e}",
                flush=True,
            )

    # Detuning profiles at n_q/n_h = 1.10 for M = 1.4, 1.8, 2.0 Msun
    eos11 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.10, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    det_profiles = {}
    for M_msun, dfs in [
        (1.4, [0.0, -0.05, -0.10, -0.13, -0.14]),
        (1.8, [0.0, -0.02, -0.05, -0.08, -0.10]),
        (2.0, [0.0, -0.02, -0.05, -0.06, -0.08]),
    ]:
        st, _ = fast_find_star(eos11, M_msun)
        f0 = [r["i_mode"]["f_hz"] for r in md["pereira"] if abs(r["M_msun"] - M_msun) < 1e-6 and abs(r["nq_over_nh"] - 1.1) < 1e-6][0]
        rows = []
        for df in dfs:
            w = 2.0 * np.pi * (f0 + df) * KM_TO_S
            _, _, _, pf = integrate_interior(st, w, rtol=1e-10, atol=1e-12, return_profiles=True)
            r = pf["r"]; W = np.real(pf["W"]); V = np.real(pf["V"]); H0 = np.real(pf["H0"])
            eps = pf["eps"]; p = pf["p"]; lam = pf["lam"]; sides = pf["side"]
            splits = [0] + [i for i in range(1, len(r)) if sides[i] != sides[i - 1]] + [len(r)]
            e_lh = np.exp(0.5 * lam)
            norm_P = sum(np.trapezoid((e_lh * (eps + p) * r**4 * (W**2 + 6 * V**2))[a:b], r[a:b]) for a, b in zip(splits[:-1], splits[1:]))
            sc = np.sqrt(st.M * st.R**2 / norm_P)
            if W[0] < 0:
                sc = -sc
            Wn, Vn, H0n = W * sc, V * sc, H0 * sc
            integ = e_lh * (eps + p) * r**4 * (2.0 * Wn / e_lh - 6.0 * Vn)
            i105 = int(np.argmin(np.abs(r - 10.5)))
            i120 = int(np.argmin(np.abs(r - 12.0)))
            ov = compute_overlap_integrals(st, pf)
            rows.append({
                "df_hz": df, "f_hz": float(f0 + df), "Q_P": float(ov["Q_Pereira"]),
                "W_0": float(Wn[0]), "W_pt": float(Wn[splits[1] - 1]), "W_12km": float(Wn[i120]),
                "H0_0": float(H0n[0]), "H0_12km": float(H0n[i120]), "H0_R": float(H0n[-1]),
                "I_pt_minus": float(integ[splits[1] - 1]), "I_10p5km": float(integ[i105]),
            })
        det_profiles[f"M{M_msun:.1f}_nq1.10"] = rows

    # =========================================================================
    # 5. Counsell EOS 500.dat Exact Piecewise GR Cowling vs Full GR + EOB
    # =========================================================================
    print("\n=== 5. Counsell EOS 500.dat Exact Piecewise GR Cowling vs Full GR + EOB ===", flush=True)
    eos_c = TabulatedPTEOS(C500_PATH)
    pcs = np.geomspace(eos_c.p_t * 1.05, eos_c.p_max * 0.92, 10)
    Ms_c = [solve_tov(eos_c, float(pc), rtol=1e-8, atol=1e-10).M / MSUN_KM for pc in pcs]
    imax_c = int(np.argmax(Ms_c))

    def find_c500(M_t):
        for i in range(imax_c):
            if (Ms_c[i] - M_t) * (Ms_c[i + 1] - M_t) <= 0:
                lnpc = brentq(
                    lambda x: solve_tov(eos_c, float(np.exp(x)), rtol=1e-9, atol=1e-11).M / MSUN_KM - M_t,
                    np.log(pcs[i]), np.log(pcs[i + 1]), xtol=1e-8,
                )
                return solve_tov(eos_c, float(np.exp(lnpc)), rtol=1e-11, atol=1e-13)
        return None

    c500_eob_map = {}
    for x in ed["counsell_mzl_fd1"]:
        if x.get("kind") == "C500":
            c500_eob_map[round(float(x["M"]), 1)] = x
    c500_gr_map = {round(r["M_msun"], 1): r for r in md["counsell_500"]}

    c500_rows = []
    st14_c = None
    for M_msun in [1.2, 1.4, 1.6, 1.8, 2.0]:
        st = find_c500(M_msun)
        if abs(M_msun - 1.4) < 1e-6:
            st14_c = st
        ri = solve_gr_cowling_mode(st, 600.0, 1100.0, n_scan=10, dr_surf=1e-3, rtol=1e-8)[0]
        rf = solve_gr_cowling_mode(st, 2200.0, 3200.0, n_scan=10, dr_surf=1e-3, rtol=1e-8)[0]
        gr = c500_gr_map.get(round(M_msun, 1))
        eob_r = c500_eob_map.get(round(M_msun, 1))
        eob1 = eob_r["fd1_1star"]["dphi_eob_end"] if eob_r else None
        eob2 = eob_r["fd1_2star"]["dphi_eob_end"] if (eob_r and eob_r.get("fd1_2star")) else None
        row = {
            "M_msun": M_msun, "R_km": float(st.R), "Rq_over_R": float(st.R_pt / st.R),
            "cowling_i": ri, "cowling_f": rf,
            "gr_f_i_hz": gr["i_mode"]["f_hz"] if gr else None,
            "gr_Lambda_i": gr["Lambda_i_use"] if gr else None,
            "gr_Ihat_i": gr["i_mode"]["Ihat"] if gr else None,
            "gr_dphi_15pn_1star": gr["dphi_15pn_eq_1star"] if gr else None,
            "gr_dphi_eob_fd1_1star": eob1,
            "gr_dphi_eob_fd1_2star": eob2,
            "cowling_over_eob_1star": float(abs(ri["dphi_GW_eq"]) / abs(eob1)) if eob1 else None,
        }
        c500_rows.append(row)
        print(
            f"  C500 M={M_msun:.1f}: Cowling f={ri['f_hz']:.2f} Hz, Q={ri['Q_Cow']:+.5f}, |dPhi_orb|={abs(ri['dPhi_orb_eq']):.3e}, |dphi_GW|={abs(ri['dphi_GW_eq']):.3e} "
            f"| Full GR EOB 1-star={row['gr_dphi_eob_fd1_1star'] if row['gr_dphi_eob_fd1_1star'] else '---'}",
            flush=True,
        )

    # Cowling convergence table at M=1.4 Msun on 500.dat
    c500_cow_conv = []
    for dr_s, tol in [(1e-2, 1e-8), (1e-3, 1e-8), (1e-4, 1e-9)]:
        r_cv = solve_gr_cowling_mode(st14_c, 820.0, 900.0, n_scan=6, dr_surf=dr_s, rtol=tol)[0]
        c500_cow_conv.append({"dr_surf_km": dr_s, "rtol": tol, **r_cv})

    rev_out = {
        "zhong_matched": zhong_matched,
        "polytrope_fmode_benchmark": poly_bench,
        "pereira_published_comparison": pereira_cmp,
        "pereira_detuning_profiles_1p1": det_profiles,
        "counsell_500_cowling": c500_rows,
        "counsell_500_cowling_convergence": c500_cow_conv,
        "counsell_500_interfaces_notebook_1p4": {
            "source": "github.com/rcounsell/GRCowling/Notebooks/Interfaces (unsplit BDF, epsc=9.2565466e-4 km^-2)",
            "M_msun": 1.40000, "R_km": 10.7235, "f_hz": 769.52,
            "Q_tilde": 0.006905, "dPhi_orb_eq": -0.02781, "dphi_GW_eq": -0.05562,
        },
    }
    with open(REV_PATH, "w") as f:
        json.dump(rev_out, f, indent=2)
    print(f"\nALL REVISION CHECKS DONE in {(time.time() - t_all)/60:.2f} min -> {REV_PATH}", flush=True)


def _worker_eob_pereira(args):
    m1, m2, nq, f1_f, L1_f, f2_f, L2_f, f1_i, L1_i, both_stars = args
    f_isco = 1.0 / (6.0**1.5 * np.pi * (m1 + m2) * MSUN_S)
    ev1 = run_imode_pair(m1, m2, f1_f, L1_f, f2_f, L2_f, f1_i, L1_i, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=False)
    ev2 = None
    if both_stars:
        ev2 = run_imode_pair(m1, m2, f1_f, L1_f, f1_f, L1_f, f1_i, L1_i, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=True)
    return {"m1": m1, "m2": m2, "nq": nq, "f_i": f1_i, "Lam_i": L1_i, "fd1_1star": ev1, "fd1_2star": ev2}


def run_completion_eob_and_c500(n_workers: int = 2):
    """Fill remaining 8 Pereira EOB (fd=1, 200 Hz, rtol=1e-10) models and
    Counsell 500.dat M=1.2 full GR + 1.2/2.0 EOB so Tables 4.1 and 4.3 are 100% complete.
    """
    t0 = time.time()
    md = json.load(open(MODES_PATH))
    ed = json.load(open(EOB_PATH))
    rv = json.load(open(REV_PATH))

    # 1. Remaining 8 Pereira models -> append to production_eob.json cleanly
    p_map = {(round(r["M_msun"], 1), round(r["nq_over_nh"], 3)): r for r in md["pereira"]}
    r14_ref = p_map[(1.4, 1.1)]
    f14_comp = r14_ref["f_mode"]["f_hz"]
    L14_comp = r14_ref["Lambda_f_use"]
    done_14 = {round(x["nq"], 3) for x in ed["pereira_eob_fd1_f200"]}
    done_as = {(round(x["m1"], 1), round(x["nq"], 3)) for x in ed["asymmetric_fd1_check"]}
    jobs = []
    for (M, nq), r in sorted(p_map.items()):
        if M == 1.4 and nq not in done_14:
            jobs.append((1.4, 1.4, nq, r["f_mode"]["f_hz"], r["Lambda_f_use"], f14_comp, L14_comp,
                         r["i_mode"]["f_hz"], r["Lambda_i_use"], nq == 1.8))
        elif M in (1.8, 2.0) and (M, nq) not in done_as:
            jobs.append((M, 1.4, nq, r["f_mode"]["f_hz"], r["Lambda_f_use"], f14_comp, L14_comp,
                         r["i_mode"]["f_hz"], r["Lambda_i_use"], False))

    if jobs:
        print(f"=== Completing {len(jobs)} remaining Pereira EOB (fd=1, rtol=1e-10) runs ===", flush=True)
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for res in ex.map(_worker_eob_pereira, jobs):
                print(f"  P({res['m1']:.1f}+1.4, nq={res['nq']:.3f}): EOB1={res['fd1_1star']['dphi_eob_end']:+.4e}"
                      + (f", EOB2={res['fd1_2star']['dphi_eob_end']:+.4e}" if res["fd1_2star"] else ""), flush=True)
                if res["m1"] == 1.4:
                    ed["pereira_eob_fd1_f200"].append({
                        "nq": res["nq"], "f_i": res["f_i"], "Lam_i": res["Lam_i"],
                        "fd1_1star": res["fd1_1star"], "fd1_2star": res["fd1_2star"],
                    })
                else:
                    ed["asymmetric_fd1_check"].append({"m1": res["m1"], "nq": res["nq"], "ev": res["fd1_1star"]})
        ed["pereira_eob_fd1_f200"].sort(key=lambda x: x["nq"])
        ed["asymmetric_fd1_check"].sort(key=lambda x: (x["m1"], x["nq"]))

    # 2. Counsell 500.dat M=1.2 full GR mode (if missing) + M=1.2 and M=2.0 EOB (fd=1)
    c5_map = {round(r["M_msun"], 1): r for r in md["counsell_500"]}
    if 1.2 not in c5_map:
        print("=== Computing Counsell 500.dat M=1.2 Msun full GR mode ===", flush=True)
        eos_c = TabulatedPTEOS(C500_PATH)
        s_ct = solve_tov(eos_c, eos_c.p_t)
        st12, M_max = fast_find_star(eos_c, 1.2)
        im12 = extract_pole_cauchy(st12, 900.0, mode_type="i", bracket_fracs=(0.06, 0.15), do_qnm=True, do_nz=True, do_ov=True)
        fm12 = extract_pole_cauchy(st12, 2100.0, mode_type="f", bracket_fracs=(0.10, 0.25), do_qnm=True, do_nz=False, do_ov=True)
        mf12 = fit_mu0(st12, im12, fm12)
        mu12 = mf12["mu0_R"]
        Li12 = lam_at_mu0(st12, im12, mu12); Lf12 = lam_at_mu0(st12, fm12, mu12)
        ae12 = analytic_estimates(1.2, 1.2, im12["f_hz"], Li12, st12.R)
        rec12 = {
            "M_msun": 1.2, "M_max_msun": M_max, "M_t_msun": float(s_ct.M / MSUN_KM),
            "p_t_MeV": float(eos_c.p_t / MEV_FM3_TO_KM2),
            "eps_minus_MeV": float(eos_c.eps_minus / MEV_FM3_TO_KM2),
            "eps_plus_MeV": float(eos_c.eps_plus / MEV_FM3_TO_KM2),
            "R_km": float(st12.R), "Rq_over_R": float(st12.R_pt / st12.R),
            "Lambda_static": float(st12.Lambda_static), "Lambda_i_use": Li12, "Lambda_f_use": Lf12,
            "i_mode": im12, "f_mode": fm12, "mu0_fit": mf12, "dphi_15pn_eq_1star": float(ae12["dphi_15pn"]),
        }
        md["counsell_500"].append(rec12)
        md["counsell_500"].sort(key=lambda r: r["M_msun"])
        c5_map[1.2] = rec12
        print(f"  C500 M=1.2 GR: R={st12.R:.3f}, f_i={im12['f_hz']:.2f}, Lam_i={Li12:.4e}, Ihat={im12['Ihat']:.3e}, Q_sc={im12['qnm']['Q_scatt']:.3e}, 1.5PN={ae12['dphi_15pn']:+.3e}", flush=True)
        with open(MODES_PATH, "w") as f:
            json.dump(md, f, indent=2)

    done_c5 = {round(float(x["M"]), 1) for x in ed["counsell_mzl_fd1"] if x.get("kind") == "C500"}
    for m in [1.2, 2.0]:
        if m not in done_c5:
            r = c5_map[m]
            f_isco = 1.0 / (6.0**1.5 * np.pi * (2.0 * m) * MSUN_S)
            ev1 = run_imode_pair(m, m, r["f_mode"]["f_hz"], r["Lambda_f_use"], r["f_mode"]["f_hz"], r["Lambda_f_use"],
                                 r["i_mode"]["f_hz"], r["Lambda_i_use"], 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=False)
            ev2 = run_imode_pair(m, m, r["f_mode"]["f_hz"], r["Lambda_f_use"], r["f_mode"]["f_hz"], r["Lambda_f_use"],
                                 r["i_mode"]["f_hz"], r["Lambda_i_use"], 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=True)
            ed["counsell_mzl_fd1"].append({
                "kind": "C500", "M": m, "f_i": r["i_mode"]["f_hz"], "Lam_i": r["Lambda_i_use"],
                "fd1_1star": ev1, "fd1_2star": ev2,
            })
            print(f"  C500 {m:.1f}+{m:.1f} EOB: 1-star={ev1['dphi_eob_end']:+.4e}, 2-star={ev2['dphi_eob_end']:+.4e}", flush=True)

    with open(EOB_PATH, "w") as f:
        json.dump(ed, f, indent=2)

    # 3. Sync revision_checks.json pereira_published_comparison and counsell_500_cowling
    eob_14 = {round(x["nq"], 3): x for x in ed["pereira_eob_fd1_f200"]}
    eob_asym = {(round(x["m1"], 1), round(x["nq"], 3)): x for x in ed["asymmetric_fd1_check"]}
    for rc in rv["pereira_published_comparison"]:
        M = round(rc["M_msun"], 1); nq = round(rc["nq_over_nh"], 3)
        e1 = None; e2 = None
        if M == 1.4 and nq in eob_14:
            e1 = eob_14[nq]["fd1_1star"]["dphi_eob_end"]
            if eob_14[nq].get("fd1_2star"):
                e2 = eob_14[nq]["fd1_2star"]["dphi_eob_end"]
        elif (M, nq) in eob_asym:
            e1 = eob_asym[(M, nq)]["ev"]["dphi_eob_end"]
        rc["dphi_eob_fd1_1star"] = e1
        rc["dphi_eob_fd1_2star"] = e2
        rc["pub_over_eob_1star"] = float(rc["dphi_g_pub_fig3"] / abs(e1)) if (rc["dphi_g_pub_fig3"] is not None and e1 is not None) else None

    c5_eob = {round(float(x["M"]), 1): x for x in ed["counsell_mzl_fd1"] if x.get("kind") == "C500"}
    for row in rv["counsell_500_cowling"]:
        m = round(row["M_msun"], 1)
        gr = c5_map.get(m); eb = c5_eob.get(m)
        if gr:
            row["gr_f_i_hz"] = gr["i_mode"]["f_hz"]
            row["gr_Lambda_i"] = gr["Lambda_i_use"]
            row["gr_Ihat_i"] = gr["i_mode"]["Ihat"]
            row["gr_Q_scatt"] = gr["i_mode"]["qnm"]["Q_scatt"]
            row["gr_dphi_15pn_1star"] = gr["dphi_15pn_eq_1star"]
        if eb:
            e1 = eb["fd1_1star"]["dphi_eob_end"]
            e2 = eb["fd1_2star"]["dphi_eob_end"] if eb.get("fd1_2star") else None
            row["gr_dphi_eob_fd1_1star"] = e1
            row["gr_dphi_eob_fd1_2star"] = e2
            row["cowling_over_eob_1star"] = float(abs(row["cowling_i"]["dphi_GW_eq"]) / abs(e1))

    with open(REV_PATH, "w") as f:
        json.dump(rv, f, indent=2)
    print(f"Completion finished in {time.time()-t0:.1f}s -> updated {MODES_PATH}, {EOB_PATH}, {REV_PATH}", flush=True)


def _worker_zhong_eob(args):
    gam, K_km, de, im, pub = args
    t0 = time.time()
    eos = EnergyPolytropeCSS(gamma=gam, K_km=K_km, eps_t_MeV=400.0, delta_eps_MeV=de, cs2_q=0.6)
    st, _ = fast_find_star(eos, 1.4)
    fg_f = 1520.0 + 350.0 * (de - 80.0) / 160.0
    fm = extract_pole_cauchy(st, fg_f, mode_type="f", bracket_fracs=(0.12, 0.25), do_qnm=False, do_nz=False, do_ov=False)
    mf = fit_mu0(st, im, fm)
    mu_use = mf["mu0_R"]
    Li = lam_at_mu0(st, im, mu_use)
    Lf = lam_at_mu0(st, fm, mu_use)
    f_isco = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    ev1 = run_imode_pair(1.4, 1.4, fm["f_hz"], Lf, fm["f_hz"], Lf, im["f_hz"], Li, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=False)
    ev2 = run_imode_pair(1.4, 1.4, fm["f_hz"], Lf, fm["f_hz"], Lf, im["f_hz"], Li, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=True)
    ae = analytic_estimates(1.4, 1.4, im["f_hz"], Li, st.R)
    return {
        "gamma": gam, "K_km": K_km, "delta_eps_MeV": float(de),
        "R_km": float(st.R), "Lambda_static": float(st.Lambda_static),
        "f_i_hz": float(im["f_hz"]), "f_f_hz": float(fm["f_hz"]),
        "mu0_R": float(mu_use), "Lambda_i_use": float(Li), "Lambda_f_use": float(Lf),
        "sum_Lam_over_stat": float((Li + Lf) / st.Lambda_static),
        "dphi_15pn_1star": float(ae["dphi_15pn"]),
        "dphi2_fig5_pub": pub["dphi2_fig5"],
        "fd1_1star": ev1, "fd1_2star": ev2,
        "elapsed_s": float(time.time() - t0),
    }


def _worker_mzl_stiff_or_p2(args):
    kind = args[0]
    f_isco = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    if kind == "MZL_stiff":
        _, et, de, f_f, L_f, f_i, L_i, dphi_15pn, dphi_mzl = args
        ev1 = run_imode_pair(1.4, 1.4, f_f, L_f, f_f, L_f, f_i, L_i, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=False)
        ev2 = run_imode_pair(1.4, 1.4, f_f, L_f, f_f, L_f, f_i, L_i, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=True)
        return {"kind": "MZL_stiff", "et": et, "de": de, "f_i": f_i, "Lam_i": L_i,
                "dphi_15pn_1star": dphi_15pn, "dphi_MZL_eq3": dphi_mzl, "fd1_1star": ev1, "fd1_2star": ev2}
    else:
        _, nq, f_f, L_f, f_i, L_i = args
        ev2 = run_imode_pair(1.4, 1.4, f_f, L_f, f_f, L_f, f_i, L_i, 200.0, f_isco, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=True)
        return {"kind": "P14_2star", "nq": nq, "fd1_2star": ev2}


def run_extra_eob_checks(n_workers: int = 2):
    """Run full relativistic EOB (fd=1, rtol=1e-10) on:
      (a) All 6 Zhong et al. (2026) Fig. 5 matched models (1-star & 2-star),
      (b) Stiff MZL R=14 km surrogates (300,100) and (400,160) (1-star & 2-star),
      (c) Pereira 1.4+1.4 two-star evolutions at n_q/n_h=1.30, 1.40.
    """
    t0 = time.time()
    md = json.load(open(MODES_PATH))
    ed = json.load(open(EOB_PATH))
    rv = json.load(open(REV_PATH))

    z_jobs = []
    for r in rv["zhong_matched"]:
        if int(round(r["delta_eps_MeV"])) in (80, 160, 240):
            z_jobs.append((r["gamma"], r["K_km"], r["delta_eps_MeV"], r["i_mode"], r["published_zhong"]))

    print(f"=== Extra Check A: Zhong et al. (2026) 6 Fig.5 Models Full EOB ({n_workers} workers) ===", flush=True)
    zhong_eob = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_worker_zhong_eob, z_jobs):
            zhong_eob.append(res)
            print(
                f"  Zhong g={res['gamma']} de={res['delta_eps_MeV']:3.0f} ({res['elapsed_s']:.1f}s) | sum/st={res['sum_Lam_over_stat']:.4f} "
                f"| Fig5(2-st)={res['dphi2_fig5_pub']:.4e} | EOB1={res['fd1_1star']['dphi_eob_end']:+.4e} "
                f"| EOB2={res['fd1_2star']['dphi_eob_end']:+.4e} | Fig5/|EOB2|={res['dphi2_fig5_pub']/abs(res['fd1_2star']['dphi_eob_end']):.2f}x",
                flush=True,
            )
    zhong_eob.sort(key=lambda r: (r["gamma"], r["delta_eps_MeV"]))
    rv["zhong_eob_fd1"] = zhong_eob

    print(f"\n=== Extra Check B: Stiff MZL Surrogates & Pereira 1.4+1.4 (1.30,1.40) 2-star EOB ===", flush=True)
    b_jobs = []
    for r in md["mzl_surrogates"]:
        if r["label"] == "stiff_poly_g2_R14" and (int(r["eps_t_MeV"]), int(r["delta_eps_MeV"])) in [(300, 100), (400, 160)]:
            b_jobs.append(("MZL_stiff", r["eps_t_MeV"], r["delta_eps_MeV"], r["f_mode"]["f_hz"], r["f_mode"]["Lambda"],
                           r["i_mode"]["f_hz"], r["i_mode"]["Lambda"], r["dphi_15pn_eq_1star"], r["dphi_MZL_eq3_on_QMZL"]))
    p_map = {(round(r["M_msun"], 1), round(r["nq_over_nh"], 3)): r for r in md["pereira"]}
    for nq in (1.3, 1.4):
        r = p_map[(1.4, nq)]
        b_jobs.append(("P14_2star", nq, r["f_mode"]["f_hz"], r["Lambda_f_use"], r["i_mode"]["f_hz"], r["Lambda_i_use"]))

    mzl_stiff = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_worker_mzl_stiff_or_p2, b_jobs):
            if res["kind"] == "MZL_stiff":
                mzl_stiff.append(res)
                print(
                    f"  MZL stiff ({res['et']:.0f},{res['de']:.0f}): f_i={res['f_i']:.1f} Hz | 1.5PN={res['dphi_15pn_1star']:+.3e} "
                    f"| EOB1={res['fd1_1star']['dphi_eob_end']:+.4e} | EOB2={res['fd1_2star']['dphi_eob_end']:+.4e} | MZL_Eq3={res['dphi_MZL_eq3']:+.3e}",
                    flush=True,
                )
            else:
                nq = res["nq"]
                print(f"  P(1.4+1.4, nq={nq:.2f}) 2-star EOB: {res['fd1_2star']['dphi_eob_end']:+.4e}", flush=True)
                for x in ed["pereira_eob_fd1_f200"]:
                    if abs(x["nq"] - nq) < 1e-6:
                        x["fd1_2star"] = res["fd1_2star"]
                for rc in rv["pereira_published_comparison"]:
                    if abs(rc["M_msun"] - 1.4) < 1e-6 and abs(rc["nq_over_nh"] - nq) < 1e-6:
                        rc["dphi_eob_fd1_2star"] = res["fd1_2star"]["dphi_eob_end"]
    rv["mzl_stiff_eob_fd1"] = mzl_stiff

    # Smooth-tanh independent unsplit Cowling verification on 500.dat (1.4 Msun)
    eos_c = TabulatedPTEOS(C500_PATH)
    st14_c, _ = fast_find_star(eos_c, 1.4)
    rv["counsell_500_cowling_smooth_tanh"] = verify_cowling_smooth_tanh(eos_c, st14_c.p_c)
    for row in rv["counsell_500_cowling_smooth_tanh"]:
        print(f"  Smooth-tanh dp/pt={row['dp_over_pt']:.0e}: f={row['f_hz']:.4f} Hz, Q={row['Q_Cow']:+.6f}, |dPhi_orb|={abs(row['dPhi_orb_eq']):.5e}", flush=True)

    with open(EOB_PATH, "w") as f:
        json.dump(ed, f, indent=2)
    with open(REV_PATH, "w") as f:
        json.dump(rv, f, indent=2)
    print(f"Extra EOB checks done in {time.time()-t0:.1f}s -> updated {EOB_PATH} and {REV_PATH}", flush=True)


if __name__ == "__main__":
    nw = int(os.environ.get("PC_WORKERS", "2"))
    if "--only-completion" in sys.argv:
        run_completion_eob_and_c500(n_workers=nw)
    elif "--extra-checks" in sys.argv:
        run_extra_eob_checks(n_workers=nw)
    elif "--only-tanh" in sys.argv:
        rv = json.load(open(REV_PATH))
        eos_c = TabulatedPTEOS(C500_PATH)
        st14_c, _ = fast_find_star(eos_c, 1.4)
        rv["counsell_500_cowling_smooth_tanh"] = verify_cowling_smooth_tanh(eos_c, st14_c.p_c)
        with open(REV_PATH, "w") as f:
            json.dump(rv, f, indent=2)
        for row in rv["counsell_500_cowling_smooth_tanh"]:
            print(f"  Smooth-tanh dp/pt={row['dp_over_pt']:.0e}: f={row['f_hz']:.4f} Hz, Q={row['Q_Cow']:+.6f}, |dPhi_orb|={abs(row['dPhi_orb_eq']):.5e}", flush=True)
    else:
        main()
        run_completion_eob_and_c500(n_workers=nw)
        run_extra_eob_checks(n_workers=nw)
