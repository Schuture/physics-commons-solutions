"""Final ED6 tightening + Sakakibara ED6 + ED8(2,2,2,2) M=12 bath-convergence suite.

Saves to submission/PC-012045/ed_final_results.json (also records Sigma(iwn) arrays
for plotting and independent verification).
"""
import gc, json, resource, sys, time
import numpy as np
sys.path.insert(0, "submission/PC-012045")
from models import model_luo2023, model_sakakibara2024
from solvers import solve_ed_cdmft


def pad_bath(bp, target_counts):
    out = []
    for p_arr, nb in zip(bp, target_counts):
        cur = len(p_arr) // 2
        if cur == nb:
            out.append(p_arr.copy())
        else:
            eb, vb = p_arr[:cur], p_arr[cur:]
            add = nb - cur
            eb_new = np.concatenate([eb, np.array([0.0] if add == 1 else np.linspace(-0.8, 0.8, add))])
            vb_new = np.concatenate([vb, np.full(add, 0.25)])
            out.append(np.concatenate([eb_new, vb_new]))
    return out


def pack(label, r, dt):
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    cr = {k: v for k, v in r.items() if not k.startswith("_")}
    cr["label"] = label
    cr["runtime_s"] = round(dt, 2)
    cr["peak_rss_mb"] = round(rss_mb, 1)
    # Save first 30 Matsubara frequencies of Sigma for plotting & verification
    cr["wn_30"] = r["_iwn"][:30].imag.tolist()
    cr["re_sig_30"] = np.real(r["_Sigma"][:, :30]).tolist()
    cr["im_sig_30"] = np.imag(r["_Sigma"][:, :30]).tolist()
    print(
        f"[{label:30s}] ({dt:5.1f}s, {rss_mb:4.0f}MB) ok={str(r['converged']):5s} err={r['err']:.1e} "
        f"nx={r['n_x']:.3f} nz={r['n_z']:.3f} nimp={np.round(r['n_imp_orb'],2).tolist()} "
        f"Z={np.round(r['Z'],2).tolist()} dSz0={r['d_sig_z_pm_0']:+.3f} "
        f"eM0={r['eM_zp_0']:+.4f} reG={r['re_GM_iw0']:+.2f} gam={str(r['gamma_present']):5s} "
        f"gs={r['gs_sector']} na={r['n_active']} fit={np.round(r['fit_errs'],4).tolist()}"
    )
    sys.stdout.flush()
    return cr


if __name__ == "__main__":
    pL = model_luo2023()
    pS = model_sakakibara2024()
    out = []

    print("=== 1. Tightened ED6(1212) runs (max_iter=35) ===")
    ed6_cache = {}
    for label, p, U, J, dc, n_it in [
        ("ED6(1212) Luo U3.7 J0.6 none",   pL, 3.7,  0.6,  "none",  30),
        ("ED6(1212) Luo U3.7 J0.6 hf_sc",  pL, 3.7,  0.6,  "hf_sc", 40),
        ("ED6(1212) Luo U4.18 J0.63 none", pL, 4.18, 0.63, "none",  30),
        ("ED6(1212) Luo U4.18 J0.63 hf_sc",pL, 4.18, 0.63, "hf_sc", 40),
        ("ED6(1212) Sak U3.7 J0.6 none",   pS, 3.7,  0.6,  "none",  30),
        ("ED6(1212) Sak U3.7 J0.6 hf_sc",  pS, 3.7,  0.6,  "hf_sc", 30),
        ("ED6(1212) Luo U3.7 J0.74 none",  pL, 3.7,  0.74, "none",  35),  # J/U=0.20 exact HF-free triple point!
        ("ED6(1212) Luo U4.18 J0.836 none",pL, 4.18, 0.836,"none",  35),  # J/U=0.20 exact HF-free triple point!
    ]:
        t0 = time.time()
        r = solve_ed_cdmft(p, U, J, mode="dimer", bath_counts=(1, 2, 1, 2), beta=145.0, nk=32, dc_mode=dc, max_iter=n_it, tol=1e-3, mix=0.45)
        out.append(pack(label, r, time.time() - t0))
        ed6_cache[label] = (r["_bath_params"], r["_Sigma"], r["mu"])
        gc.collect()

    print("\n=== 2. ED8(2222) M=12 bath-convergence checkpoints (warm-started from ED6) ===")
    for src_label, label, U, J, dc in [
        ("ED6(1212) Luo U3.7 J0.6 none",    "ED8(2222) Luo U3.7 J0.6 none",    3.7,  0.6,  "none"),
        ("ED6(1212) Luo U3.7 J0.6 hf_sc",   "ED8(2222) Luo U3.7 J0.6 hf_sc",   3.7,  0.6,  "hf_sc"),
        ("ED6(1212) Luo U4.18 J0.63 none",  "ED8(2222) Luo U4.18 J0.63 none",  4.18, 0.63, "none"),
        ("ED6(1212) Luo U4.18 J0.63 hf_sc", "ED8(2222) Luo U4.18 J0.63 hf_sc", 4.18, 0.63, "hf_sc"),
    ]:
        bp6, sig6, mu6 = ed6_cache[src_label]
        bp8 = pad_bath(bp6, (2, 2, 2, 2))
        t0 = time.time()
        r8 = solve_ed_cdmft(
            pL, U, J, mode="dimer", bath_counts=(2, 2, 2, 2), beta=145.0, nk=32, dc_mode=dc,
            use_boltzmann=False, k_states=2, max_iter=8, mix=0.5, tol=2e-3,
            bath_init=bp8, sigma_init=sig6, mu_init=mu6,
        )
        out.append(pack(label, r8, time.time() - t0))
        gc.collect()

    # Also save ED-single(3,3) Sigma(iwn) at U=3.7, J=0.6, none for direct plotting!
    t0 = time.time()
    rs = solve_ed_cdmft(pL, 3.7, 0.6, mode="single", bath_counts=(3, 3), beta=145.0, nk=32, dc_mode="none", max_iter=35, tol=5e-4)
    out.append(pack("ED-single(3,3) Luo U3.7 none", rs, time.time() - t0))

    with open("submission/PC-012045/ed_final_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-012045/ed_final_results.json")
