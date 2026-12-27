#!/usr/bin/env python3
"""Compare the generated tables, interval checks, manuscript and reply.

Run after reproduce.sh's calculation steps. All numerical files are local.
The two certificate scripts themselves re-evaluate their enclosures.
"""
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def energy(pair,n):
    m,g = pair
    return f"{m:.{n}f}-{g:.{n}f}i"


def close(a,b,tol=1e-7):
    assert math.dist(a,b)<tol, (a,b,tol)


def components(row):
    return row["m_MeV"],row["hG_MeV"]


def compare_implementations():
    """Check independent transcriptions away from the tabulated roots.

    This is a double precision consistency test. It does not enter either
    interval checker. The error measure is |computed-reference|/max(1,|reference|).
    """
    import numpy as np
    import massless_certificate as mc
    import adler_certificate as ad
    import analyze_chiral_poles as acp
    import su3_chpt_iam as iam

    L = iam.LEC_SETS["GNP02_fit"]["L"]

    def mid(v):
        return (v.lo+v.hi)/(2*mc.Q)

    rng = np.random.default_rng(75)
    errors = []
    for _ in range(20):
        x,y = map(int,rng.integers([1001,1001],[1200000,700000]))
        E = complex(x,-y)/1e6
        values = mc.determinants(mc.interval(x),mc.interval(y),mc.LABELS)
        for bits,z in zip(mc.LABELS,values):
            ref = acp.chiral_denom_matrix_sheet(E,.08,L,.77,tuple(map(int,bits)))
            got = complex(mid(z.r),mid(z.i))
            errors.append(abs(got-ref)/max(1,abs(ref)))
    print(f"{len(errors)} off-root massless determinants, max scaled error {max(errors):.3g}")
    assert max(errors)<2e-13
    errors = []
    for m in (5,20,50):
        M = m/1000
        unit = M*M/(16*math.pi*.08**2)
        for p in (20,22,24,30,36,50,100,150,213,360):
            x = p/100
            projected = ad.projected(m,mc.rat(p,100))
            ref = iam.equal_mass_irreps(x*M*M,M,.08,L,.77,64)[1]*2*math.pi/unit**2
            got = np.array([mid(v) for v in projected])
            errors.extend(abs(got-ref)/np.maximum(abs(ref),1))
    print(f"{len(errors)} positive-mass partial waves, max scaled error {max(errors):.3g}")
    assert max(errors)<2e-10


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O for these consistency checks")
    compare_implementations()
    article = (HERE/"solution.md").read_text().replace("−","-")
    response = (HERE/"RESPONSE.md").read_text()
    assert response.rstrip().endswith("/recheck") and len(response.split())<=600
    for text in (article,response,(HERE/"CERTIFICATE.md").read_text()):
        for link in re.findall(r"\]\(([^)]+)\)",text):
            if not link.startswith("https://"):
                assert (HERE/link.split('#')[0]).is_file(), link
    result = read("result")
    assert result["verdict"]=="partial"
    review = read("review_checks")
    cert = read("massless_certificate")
    adler = read("adler_certificate")
    rigor = read("rigor_summary")
    summary = read("chiral_poles_summary")
    inputs = summary["lec_sets_F0_80"]
    ref = inputs["GNP02_fit"]
    labels = ["000","100","110","010","111","011","001","101"]
    assert set(cert["outer"]["winding"])==set(labels)
    assert len(cert["isolated"])==8
    for bits in labels:
        key = str(tuple(map(int,bits)))
        poles = summary["all_sheets_GNP02_F0_80"][key]
        w = rigor["winding_all_8_sheets"][key]
        assert w["winding"]==cert["outer"]["winding"][bits]==len(poles)
        assert w["max_dphi"]<.032
        boxes = [b for b in cert["isolated"] if bits in b["winding"]]
        assert len(boxes)==len(poles)
        for pole,box in zip(poles,boxes):
            pair = pole["m_MeV"],pole["halfG_MeV"]
            assert energy(pair,2) in article and pole["residual"]<1e-9
            for value,bounds in zip(pair,[box["x_keV"],box["minus_Im_keV"]]):
                assert bounds[0]<1000*value<bounds[1]
            assert abs(sum(pole["fracs"])-1)<1e-10
    assert cert["near_origin_V"]["winding"]["111"]==rigor["near_origin_V"]["winding"]==0
    assert cert["squared_bound_279400_keV_times_Q"][1]<cert["Q"]
    assert len(inputs)==10
    for row in inputs.values():
        table = " | ".join("$"+energy(row[k],1)+"$" for k in ("1_V","8s_V","II_light"))
        assert f"{row['A1_4piF0']:.3f} | "+table in article,table
    for v in (0,1):
        xs = [row["1_V"][v] for row in inputs.values()]
        assert f"{min(xs):.1f}–{max(xs):.1f}" in article
    for name,row in summary["mc_F0_80"].items():
        assert row["found"]==1000 and row["max_residual"]<1e-10,name
    assert all(r["found"]==r["N"] for r in rigor["conv_mc"])
    for k in ("1_V","8s_V","II_light"):
        assert energy(ref[k],3) in result["claim"]
    for rep,k in [("1","1_V"),("8_s","8s_V")]:
        prior = review["Oller_Oset"][rep]
        close(prior["iam_V_m_hG_MeV"],ref[k])
        close(list(map(float,rigor["mpmath_50digit"][rep][:2])),ref[k])
        assert energy(ref[k],2) in response
        assert energy(prior["oller_review_approx_m_hG_MeV"],0) in response
        diff = prior["iam_minus_quoted_Re_Im_MeV"]
        assert f"{diff[0]:.0f}{diff[1]:+.0f}i" in response
    print("Massless contours, ten inputs, high precision poles and prior comparison agree.")

    assert adler["log_coefficient_at_x2"]=="-485/81"
    pure = {r["M0_MeV"]:r for r in read("su3f_pure_singlet")}
    close(components(pure[0]),ref["1_V"])
    assert pure[.2]["diff_MeV"]<.00034
    for row in review["equal_mass"]:
        m = row["M0_MeV"]
        close(row["broad_V_m_hG_MeV"],components(pure[m]))
        assert energy(row["broad_V_m_hG_MeV"],3) in article
        assert len(row["subthreshold"])==8
        for pole in row["subthreshold"].values():
            assert 0<row["E2_MeV"]<pole["E_MeV"]<row["threshold_MeV"]
            assert pole["numerator_11"]>0 and pole["scaled_slope_x"]>0
            if m in (20,5):
                bracket = adler["brackets"][str(m)][pole["eps"]]
                lo,hi = bracket["bracket"]
                assert lo<pole["E_MeV"]*adler["energy_units_per_MeV"]<hi
                assert bracket["left_det_scaled"][0]>0>bracket["right_det_scaled"][1]
        if m in (20,5):
            small = next(q for q in result["finite_mass_check"]["rows"] if q[0]==m)
            close(small[1:3],row["min_max_E_MeV"],1e-9)
            close(small[3:],row["broad_V_m_hG_MeV"],.00071)
            for val in row["min_max_E_MeV"]:
                assert f"{val:.6f}" in response
            change = review["quadrature_changes_from_n48"][str(m)]
            assert change["64"]["max_abs_subthreshold_change_MeV"]<1e-10
            assert change["64"]["abs_broad_change_MeV"]<4e-8
            assert change["96"]["change_in_shift_MeV"]<1e-11
    print("All 16 certified brackets agree with the independent numerical roots.")

    tracks = read("trajectories_data")
    checks = read("trajectory_checks")
    for name,info in checks["forward"].items():
        mode,key = name.split("/")
        series = (tracks["self_consistent_"+key.removeprefix("PathA_2606_")]
                  if mode=="matched" else tracks[mode][key])
        assert info["samples"]==len(series)
        assert info["max_step_MeV"]<=checks["max_step_guard_MeV"]
        assert info["max_abs_det"]<1e-9
        for point in series:
            p,k,h = [point[q+"_MeV"] for q in ("Mpi","MK","Meta")]
            assert abs(3*h*h-4*k*k+p*p)<1e-8 and point["hG_MeV"]>=.1
        if info["stop"]:
            assert len(series)<info["planned"] and key.startswith(("PathC","PathD"))
            continue
        assert len(series)==info["planned"] and k==p==0
        if mode=="running":
            target = "II_light" if key.endswith("_II") else ("8s_V" if "f0_V" in key else "1_V")
            close(components(series[-1]),ref[target])
        if key.startswith("PathA") and "sigma" in key:
            assert all(energy(components(series[i]),1) in article for i in (0,-1))
    assert len(checks["backward_refined"])==6
    for name,row in checks["backward_refined"].items():
        assert row["stop"] is None and row["samples"]==2*row["common_nodes"]-1,name
        assert row["max_common_node_difference_MeV"]<1e-5,name
        assert max(row["angular_16_vs_32_at_forward_nodes_MeV"].values())<.00034
        steps = f"{checks['forward'][name]['max_step_MeV']:.2f} | {row['max_step_MeV']:.2f}"
        assert steps in article, steps
    residues = read("pole_residues")
    for path,rows in residues["running_F0_80"].items():
        assert len(rows)==len(tracks["running"][path])
        assert max(q["relative_direction_difference"] for q in rows)<8e-9
        assert min(q["pi_pi_residue_abs_MeV2"] for q in rows)>1e4
    for mass,row in residues["equal_fixed_fpi_80"].items():
        ratio = row["pi_pi_residue_abs_MeV2"]/row["singlet_residue_abs_MeV2"]
        assert abs(ratio-3/8)<1e-8,mass
    print("Continuation data, moving thresholds, pion residues and reverse checks agree.")
    for key in ("1","8_s"):
        schemes = summary["schemes_F0_80"][key]
        for a in ("-0.5","-1.0","-1.5","-2.0","-3.0"):
            assert energy(schemes["nd"][a],1) in article
    for r in read("nnlo_su2_results").values():
        x,y = r["Mpi2MeV_F86_change_Re_Im_MeV"]
        assert f"{x:+.1f}{y:+.1f}i" in article
    for r in read("dchpt_results")["dchpt_traj_F0_80"]:
        assert r["residual"]<1e-9
    print("Auxiliary scheme, SU(2) and dilaton checks passed.")


if __name__=="__main__":
    main()
