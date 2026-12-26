"""Reproduce UK MSOA 2021 in-person L_ret(w>=3) truncation convergence check."""
import json, os, sys, time
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _ROOT)
import numpy as np
import delineate as D

t0 = time.time()
msoa = np.load(os.path.join(_ROOT, "data", "uk_msoa_2021.npz"), allow_pickle=True)
ltla_p = dict(np.load(os.path.join(_ROOT, "results", "uk_ltla_inp_parts.npz")))
m2l = msoa["ltla_idx"]
N_m = len(msoa["codes"])
sm, tm, wm = msoa["src_inp"], msoa["dst_inp"], msoa["w_inp"].astype(np.float64)
mk = wm >= 3
lab = D._louvain_map_eq_return(N_m, sm[mk], tm[mk], wm[mk], seed=0, max_passes=15)
ev = D.evaluate_partition(lab, sm, tm, wm, N_m)
ami, nmi = D.ami_partitions(lab, ltla_p["L_ret"][m2l])
res = {
    "E_kept": int(mk.sum()), "M_frac": float(wm[mk].sum() / wm.sum()),
    "B_msoa": ev["B"], "B_ltla": int(ltla_p["L_ret"].max()) + 1,
    "SC_glob": ev["SC_glob"], "SC_off": ev["SC_off"], "SC_med": ev["SC_med"],
    "CS": ev["CS"], "AMI_vs_LTLA": ami, "NMI_vs_LTLA": nmi,
    "time_s": round(time.time() - t0, 1),
}
print(json.dumps(res, indent=2), flush=True)
