#!/usr/bin/env python3
"""Check the saved supporting data and Tables 1–3 with the standard library.

This is an arithmetic and internal consistency check. It does not repeat
the numerical optimizations or test the accuracy of the phase models.
"""
import math
from verify_defects import ROOT, DATA, read, close, require, check_numbers


def table(number):
    text = (ROOT / "solution.md").read_text().split(f"**Table {number}.", 1)[1]
    rows = next(block for block in text.split("\n\n") if block.startswith("| "))
    return [[s.strip() for s in line.split("|")[1:-1]]
            for line in rows.splitlines()[2:]]


def wall():
    data = read(DATA / "microemulsion_exact.json")
    c = data["constants"]
    i0, i2 = c["I0_exact"], c["I2_exact"]
    # Integral bounds on the omitted tails of the two positive zeta sums.
    for power, coeff, result in [(3,7/math.pi**2,i0),(5,93/(8*math.pi**4),i2)]:
        N = 1000
        s = math.fsum(1/j**power for j in range(1,N+1))
        lo, hi = [(s+k**(1-power)/(power-1))*coeff for k in (N+1,N)]
        require(lo-1e-15 <= result <= hi+1e-15, f"zeta({power})")
    close(c["I0_momentum_quad"], i0, "momentum integral")
    close(c["I0_realspace_quad"], i0, "radial first moment")
    close(c["I2_realspace_quad"], i2, "disk curvature")
    fields = [(c["I0_realspace_quad"], i0), (c["I2_realspace_quad"], i2)]
    for r in data["isolated_bubble_curvature"]:
        if r["R_d"] in (5,20,50):
            fields.append(((i0-r["sigma_eff"])*r["R_d"]**2,i2))
    for r in data["stripe_convergence"]:
        close(r["ref_N5e5"],r["poisson_exact"],"stripe sum",2e-12)
        fields.append((r["ref_N5e5"],r["poisson_exact"]))
    rows = table(1)
    require(len(fields)==len(rows), "Table 1 row count")
    for row,values in zip(rows,fields):
        check_numbers(row[1:], values, "Table 1")
    print("Table 1 moments, disk gains and stripe sums agree.")

    fields = []
    for r in data["stripe_bubble_boundary"]:
        if r.get("sigma_sb") is None:
            require(r["low_difference"]*r["high_difference"]>0, "unbracketed")
            continue
        require(r["low_difference"]>0>r["high_difference"], "trial bracket")
        close(r["difference"],0.,"trial energies",1e-9)
        close(r["R_tri"],r["a_tri"]*math.sqrt(r["x"]*math.sqrt(.75)/math.pi),
              "disk radius")
        fields.append([r[k] for k in ("x","sigma_sb_M120","sigma_sb",
                                      "Lp_stripe","a_tri","R_tri")])
    rows = table(2)
    require(len(fields)==len(rows), "Table 2 row count")
    for row,values in zip(rows,fields):
        check_numbers(row,values,"Table 2")
    print("Table 2 brackets and length scales agree.")
    return i0


def boundary(i0):
    ref = read(DATA / "refine_boundary_and_defects.json")
    phase = read(DATA / "phase_boundary_defects.json")
    grid = {r["label"]:r for r in phase["lindemann_boundary_analysis"]}
    for r in phase["moduli_crosscheck"]:
        close(r["Cs_dyn"], r["Cs_strain"], "shear",4e-8)
        close(r["Cb_dyn"], 2*r["Cb_strain"], "bulk",4e-8)
    rows = table(3)
    inputs = [r for r in ref["boundary_maxwell_mh"] if r["d"] is not None]
    require(len(inputs) == len(rows), "Table 3 row count")
    for r,row in zip(inputs,rows):
        d,rs = r["d"], r["r_s"]
        point = grid[r["tag"].replace("reent_", "reentrant_")]
        close(d,point["d"],"gate distance")
        close(rs,round(point["r_s"],2),"rounded Lindemann point")
        n = 1/(math.pi*rs**2)
        a = math.sqrt(2/(math.sqrt(3)*n))
        delta = r["mu_fl"]-r["mu_wc"]
        kc,kf = [r[k]+2*math.pi*d for k in ("ic_wc","ic_fl")]
        require(min(kc,kf)>0 and max(kc,kf)<2*math.pi*d,"curvature signs")
        dn = 2*abs(delta)/(kc+kf)
        sigma = i0*(d*dn)**2
        close(r["dn_M_over_n"],dn/n,"relative contrast",rtol=1e-12,atol=0.)
        close(r["sigma_c_sharp"],sigma,"benchmark tension",rtol=1e-12,atol=0.)
        ell = (r["Cs"]+r["Cb_MH_bare"])/(4*math.pi*n**2)
        alpha = r["Cs"]/(4*math.pi*n**2*(ell+d))
        require(row[0]==("H" if r["tag"].startswith("upper") else "R"),"edge")
        check_numbers(row[1:], [d,rs,d/a,r["e_wc"]-r["e_fl"],delta,dn/n,
                              sigma,ell/d,alpha], "Table 3")
    print("Table 3 boundary inputs, contrasts, tensions and elastic columns agree.")


if __name__ == "__main__":
    boundary(wall())
