#!/usr/bin/env python3
"""Check angular sampling of the additional transmitted maps, restricted to H1 and H3.

With no arguments use the compact half-degree maps. --extract reads the underlying
transmission-plane records for a fresh calculation and saves the extra angles.
"""
import argparse
import json
from pathlib import Path
from review_spectra import DATA, band, completed, integrate_angles, percent, read_map, render_csv, verify_csv
import numpy as np
from analyze_spectra import compute_farfield, read_plane


def sample(name, raw, output):
    src = raw/(name+"_obsT.bin")
    m = json.loads((DATA/(name+"_summary.json")).read_text())["meta"]
    er, ep, dt, dr = read_plane(src)
    assert er.shape == (m["Nrec"],m["Nr"]) and abs(dt*1.e18-m["dt_as"]) < 5.1e-7
    assert abs(dr*1.e9-m["dr_nm"]) < 5.1e-7
    ff = compute_farfield(er,ep,dt,dr,lam0_um=m["lam0_um"], n_theta=91,
                          theta_max_deg=45, q_max=3.9, r_pad_cut=round(m["aperture_um"]*1.e-6/dr),
                          nfft=m["nfft"])
    np.savez_compressed(output, q=ff["q"].astype("f4"),theta_deg=ff["theta_deg"].astype("f4"),
                        ST_avg=ff["S_avg"].astype("f4"))


def compare(name, path):
    coarse = read_map(name)
    with np.load(path) as f:
        fine = {k:f[k].astype(float) for k in ("q","theta_deg","ST_avg")}
    n = len(fine["q"])
    np.testing.assert_array_equal(fine["q"],coarse["q"][:n])
    np.testing.assert_array_equal(fine["theta_deg"],np.arange(91)/2)
    assert 3.85 < fine["q"][-1] <= 3.91
    assert fine["ST_avg"].shape==(n,91) and (fine["ST_avg"]>=0).all()
    np.testing.assert_allclose(fine["ST_avg"][:,::2],coarse["ST_avg"][:n],rtol=2.e-6,atol=2.e-45)
    for h in (1,3):
        a,b = (band(d,"T",h) for d in (coarse,fine))
        np.testing.assert_array_equal(a["omega"],b["omega"])
        # Compare normalized profiles on the fine grid. Only the original
        # integer-degree curve is interpolated. The other uses new Hankel samples.
        th = b["theta"]
        interp = np.interp(th,a["theta"],a["profile"])
        diff = interp/integrate_angles(interp,th) - b["profile"]/b["U_J"]
        tv = .5*integrate_angles(abs(diff),th)
        row = dict(case=name,order=h,yield_change_pct=percent(b["U_J"],a["U_J"]),
                   rms_change_deg=b["theta_rms_deg"]-a["theta_rms_deg"],
                   interpolation_TV_pct=100*tv)
        print(name,h,*(f"{x:.6g}" for x in list(row.values())[2:]))
        yield row


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract",action="store_true",help="generate missing half-degree samples from raw planes")
    parser.add_argument("--force",action="store_true",help="regenerate existing samples when extracting")
    parser.add_argument("--raw",type=Path,default=Path(".tmp/pc1566"))
    parser.add_argument("--output",type=Path,default=DATA,help="directory of half-degree maps and CSV")
    args=parser.parse_args(argv)
    rows=[]
    if args.extract:
        args.output.mkdir(exist_ok=True,parents=True)
    for name in completed():
        path=args.output/(name+"_halfdeg.npz")
        if args.extract and (args.force or not path.is_file()):
            sample(name,args.raw,path)
        rows.extend(compare(name,path))
    csvfile=args.output/"angle_check.csv"
    if args.extract:
        csvfile.write_text(render_csv(rows))
    verify_csv(csvfile,rows)


if __name__=="__main__":
    main()
