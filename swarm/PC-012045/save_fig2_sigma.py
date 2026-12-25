"""Fast script (~6-7 min) to record Re Sigma_l(iwn) for Fig. 2 and check incremental JSON saving."""
import json, sys, time
import numpy as np
sys.path.insert(0, "submission/PC-012045")
from models import model_luo2023
from solvers import solve_ed_cdmft

pL = model_luo2023()
out = []
for label, mode, bc, dc, nit in [
    ("ED-single(3,3) Luo U3.7 none", "single", (3, 3), "none", 30),
    ("ED6(1212) Luo U3.7 J0.6 none", "dimer", (1, 2, 1, 2), "none", 28),
    ("ED6(1212) Luo U3.7 J0.6 hf_sc", "dimer", (1, 2, 1, 2), "hf_sc", 25),
]:
    t0 = time.time()
    r = solve_ed_cdmft(pL, 3.7, 0.6, mode=mode, bath_counts=bc, beta=145.0, nk=32, dc_mode=dc, max_iter=nit, tol=1e-3, mix=0.45)
    dt = time.time() - t0
    cr = {k: v for k, v in r.items() if not k.startswith("_")}
    cr["label"] = label
    cr["runtime_s"] = round(dt, 2)
    cr["wn_30"] = r["_iwn"][:30].imag.tolist()
    cr["re_sig_30"] = np.real(r["_Sigma"][:, :30]).tolist()
    cr["im_sig_30"] = np.imag(r["_Sigma"][:, :30]).tolist()
    out.append(cr)
    json.dump(out, open("submission/PC-012045/ed_sigma_curves.json", "w"), indent=2)
    print(f"[{label}] ({dt:.1f}s) ok={r['converged']} err={r['err']:.1e} eM0={r['eM_zp_0']:+.4f} gam={r['gamma_present']}")
    sys.stdout.flush()
