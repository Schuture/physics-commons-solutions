"""Illustrative path of Fig. 3. Record residuals and retry missed roots."""
import json
from pathlib import Path
from models import model_luo2023
from solvers import solve_risb

# Hydrostatic compression trajectory (14.1 -> 90 GPa):
# arXiv:2608.02261 text reports cRPA U_{d_z2} peaking at ~4.18 eV (30-60 GPa), ~3.85 eV (90 GPa),
# and nearly constant J_H ~ 0.63 eV. Intermediate values (3.95 at 14.1 GPa, 4.15 at 60 GPa,
# 4.00 at 75 GPa) and uniform hop_scale (0.96 -> 1.15) are illustrative interpolations spanning
# those endpoints (not tabulated verbatim in the HTML text).
p_traj = [
    (14.1, 3.95, 0.63, 0.96),
    (30.0, 4.18, 0.63, 1.00),
    (45.0, 4.18, 0.63, 1.04),
    (60.0, 4.15, 0.63, 1.08),
    (75.0, 4.00, 0.63, 1.12),
    (90.0, 3.85, 0.63, 1.15),
]


def trajectory():
    rows = []
    for dc in ["none", "hf_sc"]:
        prev = None
        for P, U, J, hs in p_traj:
            p = model_luo2023(t_perp_z=-0.635*hs, hop_scale=hs)
            starts = [("default", {})]
            if prev:
                starts.append(("previous", dict(R_init=prev["R"], Lam_init=prev["Lam"])))
            for v in ([.85,.72,.85,.65], [.78,.65,.78,.55], [.95,.90,.95,.90]):
                starts.append((str(v), dict(R_init=v)))
            attempts = []
            for label, start in starts:
                r = solve_risb(p,U,J,mode="dimer",nk=40,beta=145.,dc_mode=dc,
                               tol=1.e-9,max_iter=18,**start)
                attempts.append(dict(start=label, err=r["err"]))
                if r["converged"] and r["err"]<1.e-8:
                    break
            else:
                raise RuntimeError((P,dc,attempts))
            prev = r
            rs = solve_risb(p,U,J,mode="single",nk=40,beta=145.,dc_mode=dc)
            assert rs["converged"] and rs["err"] < 1.e-8
            rows.append(dict(dc=dc, P=P, U=U, J=J, hop_scale=hs, tpz=-0.635*hs,
                             dimer_eM=r["eM_phys"], dimer_nz=r["n_z"], dimer_dSz=r["d_sig_z_pm"],
                             dimer_gam=r["gamma_present"], dimer_err=r["err"], attempts=attempts,
                             single_eM=rs["eM_phys"], single_nz=rs["n_z"],
                             single_gam=rs["gamma_present"], single_err=rs["err"]))
            print(dc, hs, r["eM_phys"], rs["eM_phys"], attempts, flush=True)
    return rows


if __name__=="__main__":
    path = Path(__file__).with_name("risb_results.json")
    data = json.loads(path.read_text())
    data["pressure_trajectory"] = trajectory()
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
