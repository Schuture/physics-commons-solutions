"""Retry unresolved grid points and test sensitivity to the RISB starting point."""
import json, time
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
from models import model_luo2023, model_sakakibara2024
from solvers import solve_risb


def solve_robust(p, U, J, dc, nk=40, beta=145.0, R_init=None, Lam_init=None):
    """Try continuation first, then cold-start and multiple R0 seeds until converged."""
    attempts = []
    if R_init is not None:
        attempts.append((R_init, Lam_init))
    attempts.extend([
        (None, None),
        ([0.85, 0.72, 0.85, 0.65], None),
        ([0.75, 0.60, 0.75, 0.50], None),
        ([0.95, 0.90, 0.95, 0.90], None),
    ])
    best = None
    for ri, li in attempts:
        r = solve_risb(p, float(U), float(J), mode="dimer", nk=nk, beta=beta, dc_mode=dc, R_init=ri, Lam_init=li, tol=1e-9, max_iter=250)
        if best is None or r["err"] < best["err"]:
            best = r
        if r["converged"] and r["err"] < 1e-6:
            return r
    return best


if __name__ == "__main__":
    t0 = time.time()
    d = json.load(open(HERE / "risb_results.json"))
    pL = model_luo2023()
    pS = model_sakakibara2024()

    # 1. Repair all unconverged phase_diagram points
    fixed = []
    for key, rows in d["phase_diagram"].items():
        mname, dc = key.split("__")
        p = pL if mname == "Luo2023" else pS
        for idx, row in enumerate(rows):
            if not row["converged"]:
                r = solve_robust(p, row["U"], row["J"], dc, nk=40)
                print(f"FIXED {key} J/U={row['JU']} U={row['U']}: ok={r['converged']} err={r['err']:.1e} eM: {row['eM_phys']:+.4f} -> {r['eM_phys']:+.4f}, nz: {row['n_z']:.4f} -> {r['n_z']:.4f}")
                assert r["converged"], f"Still unconverged: {key} {row['JU']} {row['U']}"
                rows[idx] = dict(
                    U=row["U"], JU=row["JU"], J=row["J"], converged=r["converged"], err=r["err"],
                    n_x=r["n_x"], n_z=r["n_z"], Z=r["Z"], d_sig_z_pm=r["d_sig_z_pm"],
                    d_sig_xz=r["d_sig_xz"], eM_qp=r["eM_qp"], eM_phys=r["eM_phys"],
                    gamma_present=r["gamma_present"],
                )
                fixed.append((key, row["JU"], row["U"], r["eM_phys"]))

    # Double-check zero unconverged points remain anywhere in risb_results.json!
    n_bad = sum(1 for rows in d["phase_diagram"].values() for x in rows if not x["converged"])
    print(f"Remaining unconverged in phase_diagram: {n_bad} (fixed {len(fixed)})")
    assert n_bad == 0

    # Drop old extrapolations. Different initial conditions can give two
    # roots even when all the saddle-equation residuals are small.
    for key in ('uc_bisection', 'uc_bisection_nk96'):
        d.pop(key, None)
    # Also hysteresis check around Luo J/U=0.200 (U=3.82..3.90, nk=40)
    print("\n=== Narrow hysteresis check: Luo J/U=0.200, U=3.82..3.90 (nk=40) ===")
    hyst_20 = []
    for U in [3.82, 3.84, 3.85, 3.86, 3.87, 3.88, 3.90]:
        rf = solve_robust(pL, U, 0.2*U, "none", nk=40, R_init=[0.90, 0.85, 0.90, 0.85])
        rb = solve_robust(pL, U, 0.2*U, "none", nk=40, R_init=[0.78, 0.65, 0.78, 0.55])
        assert rf["converged"] and rb["converged"]
        hyst_20.append(dict(U=U, fwd_err=rf["err"], bwd_err=rb["err"], fwd_eM=rf["eM_phys"], bwd_eM=rb["eM_phys"], fwd_nz=rf["n_z"], bwd_nz=rb["n_z"],
                            diff=abs(rf["eM_phys"] - rb["eM_phys"])))
        print(f"  U={U:.2f}: fwd={rf['eM_phys']:+.5f} (nz={rf['n_z']:.4f}) | bwd={rb['eM_phys']:+.5f} (nz={rb['n_z']:.4f}) | diff={abs(rf['eM_phys']-rb['eM_phys']):.2e}")
    d["hysteresis_ju020"] = hyst_20

    json.dump(d, open(HERE / "risb_results.json", "w"), indent=2)
    print(f"\nUpdated risb_results.json in {time.time() - t0:.1f}s")
