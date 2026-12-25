"""Targeted Nb=8 (2,2,2,2) M=12 bath-convergence checkpoint for dimer ED-CDMFT.

Warm-starts from the converged ED6(1,2,1,2) / ED6(2,1,2,1) bath and checks RAM & timing
on 1 CPU core. Run only for key benchmark points (U=3.7, J=0.6, dc=none & dc=hf_sc).
"""
import json, resource, sys, time
import numpy as np
sys.path.insert(0, "submission/PC-012045")
from models import model_luo2023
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
            # Split the weakest/nearest level slightly with small V
            eb_new = np.concatenate([eb, np.linspace(-0.8, 0.8, add)])
            vb_new = np.concatenate([vb, np.full(add, 0.25)])
            out.append(np.concatenate([eb_new, vb_new]))
    return out


def run_ckpt(label, p, U, J, dc_mode, beta=145.0):
    t0 = time.time()
    # Warm start from ED4(1,1,1,1) -> ED8(2,2,2,2)
    r4 = solve_ed_cdmft(p, U, J, mode="dimer", bath_counts=(1, 1, 1, 1), beta=beta, nk=32, dc_mode=dc_mode, max_iter=20)
    bp8 = pad_bath(r4["_bath_params"], (2, 2, 2, 2))
    # Use ground-state + T=0 / k_states=2 for M=12 speed, keeping exact parity + spin!
    r8 = solve_ed_cdmft(
        p, U, J, mode="dimer", bath_counts=(2, 2, 2, 2), beta=beta, nk=32, dc_mode=dc_mode,
        use_boltzmann=False, k_states=2, max_iter=10, mix=0.5, tol=2e-3,
        bath_init=bp8, sigma_init=r4["_Sigma"], mu_init=r4["mu"],
    )
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    dt = time.time() - t0
    cr = {k: v for k, v in r8.items() if not k.startswith("_")}
    cr["label"] = label
    cr["runtime_s"] = round(dt, 2)
    cr["peak_rss_mb"] = round(rss_mb, 1)
    print(
        f"[{label}] ({dt:.1f}s, peak {rss_mb:.0f} MB) ok={r8['converged']} err={r8['err']:.1e} "
        f"nx={r8['n_x']:.3f} nz={r8['n_z']:.3f} nimp={np.round(r8['n_imp_orb'],3).tolist()} "
        f"Z={np.round(r8['Z'],3).tolist()} dSz0={r8['d_sig_z_pm_0']:+.3f} "
        f"eM0={r8['eM_zp_0']:+.4f} eMiw0={r8['eM_zp_iw0']:+.4f} reG={r8['re_GM_iw0']:+.2f} "
        f"gam={r8['gamma_present']} gs={r8['gs_sector']} fit={np.round(r8['fit_errs'],4).tolist()}"
    )
    sys.stdout.flush()
    return cr


if __name__ == "__main__":
    pL = model_luo2023()
    res = []
    res.append(run_ckpt("ED8(2222) U3.7 J0.6 none", pL, 3.7, 0.6, "none"))
    res.append(run_ckpt("ED8(2222) U3.7 J0.6 hf_sc", pL, 3.7, 0.6, "hf_sc"))
    res.append(run_ckpt("ED8(2222) U4.18 J0.63 hf_sc", pL, 4.18, 0.63, "hf_sc"))
    with open("submission/PC-012045/ed8_checkpoint.json", "w") as f:
        json.dump(res, f, indent=2)
    print("Saved submission/PC-012045/ed8_checkpoint.json")
