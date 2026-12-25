"""Re-solve all unconverged phase_diagram points + exact Uc(J/U) bisection for PC-012045."""
import json, sys, time
import numpy as np
sys.path.insert(0, "submission/PC-012045")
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


def bisect_uc(p, ju, dc, u_lo, u_hi, nk=40, tol_u=0.002):
    r_lo = solve_robust(p, u_lo, u_lo * ju, dc, nk=nk)
    r_hi = solve_robust(p, u_hi, u_hi * ju, dc, nk=nk)
    assert r_lo["converged"] and r_hi["converged"], f"Bracket unconv: {dc} {ju} {u_lo} {u_hi}"
    if r_lo["eM_phys"] <= 0:
        return dict(Uc=None, status="<" + str(u_lo), eM_lo=r_lo["eM_phys"], eM_hi=r_hi["eM_phys"], jump=0.0)
    if r_hi["eM_phys"] > 0:
        return dict(Uc=None, status=">" + str(u_hi), eM_lo=r_lo["eM_phys"], eM_hi=r_hi["eM_phys"], jump=0.0)
    while (u_hi - u_lo) > tol_u:
        u_mid = 0.5 * (u_lo + u_hi)
        r_mid = solve_robust(p, u_mid, u_mid * ju, dc, nk=nk)
        assert r_mid["converged"], f"Mid unconv: {dc} {ju} {u_mid} err={r_mid['err']}"
        if r_mid["eM_phys"] > 0:
            u_lo, r_lo = u_mid, r_mid
        else:
            u_hi, r_hi = u_mid, r_mid
    return dict(
        Uc=round(0.5 * (u_lo + u_hi), 4),
        u_lo=round(u_lo, 4), u_hi=round(u_hi, 4),
        eM_lo=round(r_lo["eM_phys"], 5), eM_hi=round(r_hi["eM_phys"], 5),
        jump=round(r_lo["eM_phys"] - r_hi["eM_phys"], 5),
        nz_lo=round(r_lo["n_z"], 4), nz_hi=round(r_hi["n_z"], 4),
        status="ok",
    )


if __name__ == "__main__":
    t0 = time.time()
    d = json.load(open("submission/PC-012045/risb_results.json"))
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

    # 2. Exact bisection for Uc(J/U) on EVERY (model, dc, J/U) curve!
    print("\n=== Exact Uc(J/U) bisection (nk=40, tol_u=0.002 eV) ===")
    uc_bis = {}
    for key, rows in d["phase_diagram"].items():
        mname, dc = key.split("__")
        p = pL if mname == "Luo2023" else pS
        jus = sorted(set(x["JU"] for x in rows))
        uc_list = []
        print(f"  [{key}]")
        for ju in jus:
            sub = [x for x in rows if x["JU"] == ju]
            bracket = None
            for a, b in zip(sub[:-1], sub[1:]):
                if a["eM_phys"] > 0 and b["eM_phys"] <= 0:
                    bracket = (a["U"], b["U"])
                    break
            if bracket is None:
                res = dict(JU=ju, Uc=None, status=("<1.5" if sub[0]["eM_phys"] <= 0 else ">5.5"))
                print(f"    J/U={ju:.3f}: {res['status']}")
            else:
                res = bisect_uc(p, ju, dc, bracket[0], bracket[1], nk=40, tol_u=0.002)
                res["JU"] = ju
                if res["Uc"] is None:
                    print(f"    J/U={ju:.3f}: BRACKET STATUS={res['status']} eM_lo={res['eM_lo']:+.4f} eM_hi={res['eM_hi']:+.4f}")
                else:
                    print(f"    J/U={ju:.3f}: Uc={res['Uc']:.4f} [{res['u_lo']:.4f},{res['u_hi']:.4f}] eM=[{res['eM_lo']:+.4f},{res['eM_hi']:+.4f}] jump={res['jump']:.4f} nz=[{res['nz_lo']:.4f},{res['nz_hi']:.4f}]")
            uc_list.append(res)
        uc_bis[key] = uc_list
    d["uc_bisection"] = uc_bis

    # 3. nk=96 high-resolution check at J/U=0.200 (all 3 DCs) and J/U=0.162 (Luo none & Sakakibara none/hf_sc)
    print("\n=== High-res nk=96 bisection checks ===")
    hr = {}
    for name, p, ju, dc, lo, hi in [
        ("Luo_JU0.20_none", pL, 0.20, "none", 3.70, 4.00),
        ("Luo_JU0.20_hf_sc", pL, 0.20, "hf_sc", 3.70, 4.00),
        ("Luo_JU0.162_none", pL, 0.162, "none", 3.50, 3.65),
        ("Sak_JU0.162_none", pS, 0.162, "none", 2.35, 2.55),
        ("Sak_JU0.162_hf_sc", pS, 0.162, "hf_sc", 2.95, 3.20),
    ]:
        res = bisect_uc(p, ju, dc, lo, hi, nk=96, tol_u=0.002)
        hr[name] = res
        print(f"  {name:20s}: Uc={res['Uc']} status={res['status']} eM=[{res['eM_lo']:+.4f},{res['eM_hi']:+.4f}] jump={res['jump']:.4f}")
    # Also hysteresis check around Luo J/U=0.200 (U=3.82..3.90, nk=40)
    print("\n=== Narrow hysteresis check: Luo J/U=0.200, U=3.82..3.90 (nk=40) ===")
    hyst_20 = []
    for U in [3.82, 3.84, 3.85, 3.86, 3.87, 3.88, 3.90]:
        rf = solve_robust(pL, U, 0.2*U, "none", nk=40, R_init=[0.90, 0.85, 0.90, 0.85])
        rb = solve_robust(pL, U, 0.2*U, "none", nk=40, R_init=[0.78, 0.65, 0.78, 0.55])
        hyst_20.append(dict(U=U, fwd_eM=rf["eM_phys"], bwd_eM=rb["eM_phys"], fwd_nz=rf["n_z"], bwd_nz=rb["n_z"],
                            diff=abs(rf["eM_phys"] - rb["eM_phys"])))
        print(f"  U={U:.2f}: fwd={rf['eM_phys']:+.5f} (nz={rf['n_z']:.4f}) | bwd={rb['eM_phys']:+.5f} (nz={rb['n_z']:.4f}) | diff={abs(rf['eM_phys']-rb['eM_phys']):.2e}")
    d["uc_bisection_nk96"] = hr
    d["hysteresis_ju020"] = hyst_20

    json.dump(d, open("submission/PC-012045/risb_results.json", "w"), indent=2)
    print(f"\nUpdated risb_results.json in {time.time() - t0:.1f}s")
