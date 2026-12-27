#!/usr/bin/env python3
"""Check that the tracked roots appear in the pion partial wave itself.

Use samples of the unreduced IAM amplitude in two directions through
each computed s pole. For T=R/(s-sp)+regular terms, averaging
(s-sp)*T at opposite points cancels the first-order error in the radius.
The two directions also cancel the second-order error upon averaging.
"""
import json
from pathlib import Path

import numpy as np
import analyze_chiral_poles as acp
import su3_chpt_iam as iam

HERE = Path(__file__).resolve().parent
L = iam.LEC_SETS["GNP02_fit"]["L"]
MU = .770
DELTA = 2e-6  # GeV^2


def amplitude(s,masses,f,eps,n):
    if masses==(0.,0.,0.):
        waves = [acp.chiral_t2_t4_irrep(s,f,L,MU,rep) for rep in ("1","8_s","27")]
        t2,t4 = (iam.O_SU3 @ np.diag(values) @ iam.O_SU3.T for values in zip(*waves))
    else:
        t2,t4 = iam.T2_T4_matrix_I0J0(s,*masses,f,L,MU,n)
    return iam.iam_matrix_sheet(t2,t4,s,[(m,m) for m in masses],eps)


def residue(E,masses,f,label,n):
    eps = acp.SHEETS[label]
    sp = E**2
    def opposite(h):
        plus = amplitude(sp+h,masses,f,eps,n)
        minus = amplitude(sp-h,masses,f,eps,n)
        return h*(plus-minus)/2
    a,b = opposite(DELTA),opposite(1j*DELTA)
    R = (a+b)/2
    discrepancy = abs(a[0,0]-b[0,0])/abs(R[0,0])
    v = iam.O_SU3[:,0]
    return dict(pi_pi_residue_abs_MeV2=abs(R[0,0])*1e6,
                singlet_residue_abs_MeV2=abs(v@R@v)*1e6,
                relative_direction_difference=discrepancy)


def main():
    paths = json.loads((HERE/"trajectories_data.json").read_text())["running"]
    review = json.loads((HERE/"review_checks.json").read_text())
    out = dict(step_GeV2=DELTA, convention="Modulus of s residue in MeV^2",
               running_F0_80={}, equal_fixed_fpi_80={})
    for label in ("II","V"):
        for path in ("PathA_2606","PathB_ray"):
            key = path+"_sigma_"+label
            rows = []
            for point in paths[key]:
                masses = tuple(point[k+"_MeV"]/1000 for k in ("Mpi","MK","Meta"))
                E = complex(point["m_MeV"],-point["hG_MeV"])/1000
                row = residue(E,masses,point["fpi_MeV"]/1000,label,16)
                rows.append(dict(step=point["step"],**row))
            out["running_F0_80"][key] = rows
            residues = [r["pi_pi_residue_abs_MeV2"] for r in rows]
            error = max(r["relative_direction_difference"] for r in rows)
            print(f"{key} |R_pipi| min {min(residues):.5f}, endpoint {residues[-1]:.5f} MeV^2,"
                  f" max relative directional difference {error:.4g}")
            assert min(residues)>0 and error<1e-4
    for data in review["equal_mass"]:
        m = data["M0_MeV"]
        if m not in (20,5):
            continue
        x,y = data["broad_V_m_hG_MeV"]
        row = residue(complex(x,-y)/1000,(m/1000,)*3,.080,"V",48)
        assert row["relative_direction_difference"]<1e-5
        assert abs(row["pi_pi_residue_abs_MeV2"]/row["singlet_residue_abs_MeV2"]-3/8)<1e-8
        out["equal_fixed_fpi_80"][m] = row
        print(f"M0={m} MeV   broad V",row)
    (HERE/"pole_residues.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
