#!/usr/bin/env python3
"""Re-fit compact redshift skies with the published template and audit residuals.

Run with --pack TAG INPUT.bin to store lossless angles and redshifts in the
scratch directory. Run with --check to recompute all posted diagnostics in
data/sky_audit.json. Use --json to print a replacement summary of the skies.
Use --work to re-fit the new skies produced in PC_WORK/data/skies.
No C build, simulation snapshots or thermal history are needed to check them.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import sph_harm_y
import extract_spectrum as es
from b1_response import L as RADIATION_LENGTH, history, power
from runtime import ARCHIVE, DAT

# Each replay comparison has the original grid's background conventions.
REPLAYS = {
    "2d128_sync": ("conv2d_results.json", "128", 0),
    "2d128_log": ("conv2d_results.json", "128", 1),
    "2d128_rad": ("conv2d_results.json", "128", 2),
    "2d128_gamma": ("conv2d_results.json", "128", 3),
    "3d32_sync": ("full3d_results.json", "32", 0),
    "3d32_log": ("full3d_results.json", "32", 1),
    "3d32_rad": ("full3d_results.json", "32", 2),
    "3d32_gamma": ("full3d_results.json", "32", 3),
    "2d64_log": ("conv2d_results.json", "64", 1),
}


def read(name):
    return json.loads((ARCHIVE/name).read_text())


def pack(label, path, where=DAT):
    s = es.load_sky(path)
    if not np.isfinite(s["z"]).all() or s["stats"]["max_shoot"] >= 1.e-6:
        raise ValueError("Do not archive failed emitter solves")
    folder = Path(where)/"skies"
    folder.mkdir(parents=True, exist_ok=True)
    names = ["z","mus","wmu","phis","L","R","tau_r"]
    if label.startswith("B1_"):
        names += ["tau_e","tr_x"]
    np.savez_compressed(folder / (label+".npz"),
                        **{n: s[n] for n in names}, **s["stats"])


def load(path):
    with np.load(path, allow_pickle=False) as raw:
        s = {name: raw[name] for name in ("z","mus","wmu","phis")}
        for name in ("tau_e","tr_x"):
            if name in raw:
                s[name] = raw[name]
        for name in ("L","R","tau_r"):
            s[name] = float(raw[name])
        s["stats"] = {key: float(raw[key]) for key in
                      ("max_shoot","max_null","min_detJ","max_ortho")}
    for name, n in zip(("nox","noy","noz","nmu","nphi"), s["z"].shape):
        s[name] = n
    assert np.isfinite(s["z"]).all()
    assert all(np.isfinite(x) for x in s["stats"].values())
    assert 0. <= s["stats"]["max_shoot"] < 1.e-6
    assert (s["nmu"], s["nphi"]) == (len(s["mus"]), len(s["phis"]))
    assert abs(s["wmu"].sum()-2.) < 1.e-12
    return s


def same_point(s, chart):
    """Independent harmonic calculation of Benchmark A's Legendre statistic.

    In the xy plane at the initial surface, det(g_xy)=1+h_plus. The
    cross polarization has one z index. Include the initial S2 warp's
    Jacobian when averaging over the uniformly sampled coordinate tags.
    """
    nx, ny = s["nox"], s["noy"]
    x, y = np.meshgrid(2*np.pi*np.arange(nx)/nx,
                       2*np.pi*np.arange(ny)/ny, indexing="ij")
    delta = .14 if chart == "S2" else 0.
    jac = (1+delta*np.cos(x))*(1+delta*np.cos(y))
    phase = 2*(x+delta*np.sin(x)) + (y+delta*np.sin(y))
    area = jac*np.sqrt(1+.004*np.cos(phase))
    area /= area.sum()
    th, phi = np.meshgrid(np.arccos(s["mus"]), s["phis"], indexing="ij")
    wt = s["wmu"][:,None] * (2*np.pi/s["nphi"])
    z = s["z"][:,:,0]
    values = {}
    for l in range(7):
        Y = sph_harm_y(l, np.arange(-l,l+1)[:,None,None], th, phi)
        alm = np.einsum("ijab,mab->ijm", z, wt*np.conj(Y))
        values[str(l)] = float(np.sum(area[:,:,None]*abs(alm)**2)/(4*np.pi*(2*l+1)))
    return values


def audit(path):
    key = path.stem
    s = load(path)
    ref = None
    if key.startswith("A_"):
        assert s["tau_r"] == 4.5 and s["R"] == 2.5
        a, H, length = 1., 1., s["R"]
    elif key.startswith(("B1_", "B2_", "scalar_")):
        a, H, length = 4., 1./16., RADIATION_LENGTH
        assert s["L"] == 2*np.pi and s["tau_r"] == 7.5 and s["R"] == 3.
    elif key.startswith("quad64_"):
        bg = read("conv2d_results.json")["64"]["runs"][1]["york_and_std"]
        qref = read("ko_quad_checks.json")["quad_conv"]
        a, H = bg["a_V"], bg["H_V"]
        length = s["R"]/a * (1+.5*qref["12"]["z_mono"])
        # This series has an extra q=12 run with smaller integration steps.
        if key != "quad64_q12fine":
            ref = qref[str(s["nmu"])]
    elif key.startswith(("3d32_sync_q","2d128_sync_q")):
        # Freeze the baseline background length and the ray integrator
        # steps, so the change tests angular sampling alone.
        base = key.split("_q")[0]
        dataset, n, g = REPLAYS[base]
        bg = read(dataset)[n]["runs"][g]["york_and_std"]
        a, H = bg["a_V"], bg["H_V"]
        refpath = path.with_name(base+".npz")
        if not refpath.exists():
            refpath = ARCHIVE / "skies" / refpath.name
        baseline = load(refpath)
        length = s["R"]/a * (1+.5*float(np.mean(baseline["z"])))
        assert s["R"] == baseline["R"] and s["tau_r"] == baseline["tau_r"]
        assert s["nmu"] == s["nphi"] == int(key.rsplit("q",1)[-1])
    else:
        dataset, n, g = REPLAYS[key]
        ref = read(dataset)[n]["runs"][g]
        bg = ref["york_and_std"]
        a, H = bg["a_V"], bg["H_V"]
        length = s["R"]/a * (1+.5*float(np.mean(s["z"])))
    spec = es.analyze_arrays(s, a_eff=a, H_eff=H, L_com=length, all_m=False)
    out = {"shape": list(s["z"].shape), "a": a, "H": H, "L_com": length,
           "stats": s["stats"], "z_mono": spec["z_mono"]}
    for source, label in (("shell_m2","P"), ("shell_gw_obs","T"),
                          ("shell_fit_res","mean_relative_residual"),
                          ("shell_fit_count","active_count"),
                          ("shell_fit_l2","pooled_relative_residual"),
                          ("shell_condition_max","max_condition_2")):
        out[label] = {str(m): v for m,v in spec[source].items()}
        if ref is not None and source in ref:
            for m, v in out[label].items():
                np.testing.assert_allclose(v, ref[source][m], rtol=2.e-5, atol=1.e-14,
                                           err_msg=f"{key} {source} shell {m}")
    if ref is not None:
        np.testing.assert_allclose(spec["z_mono"], ref["z_mono"], rtol=1.e-7)
    if key.startswith("A_"):
        chart = key[2:]
        flat = read("opt_dist_S2.json")
        out["same_point_Cl"] = same_point(s, chart)
        for m,c in out["same_point_Cl"].items():
            np.testing.assert_allclose(c, flat["cl0_"+chart][m], rtol=2.e-6, atol=2.e-16)
        for m,t in out["T"].items():
            np.testing.assert_allclose(12*t, flat["fft_gw_"+chart][m], rtol=2.e-6, atol=2.e-16)
        np.testing.assert_allclose(out["mean_relative_residual"]["2"],
                                   flat["fit_res_k2"][chart], rtol=2.e-5)
    if key.startswith("B1_"):
        eps = float(key.split("_")[1])
        y = history(eps)(4.)
        out["reference"] = {"1": power(y[5]), "2": power(y[7])}
        out["signed_bias_percent"] = {m: 100*(out["T"][m]/x-1) for m,x in out["reference"].items()}
        if key.split("_")[2] == "N":
            # B1 only. In chart N these observers are comoving, eta_i = 1
            # and a(eta_e) = sqrt(1+2 tau_e). Divide by the actual background
            # redshift of each endpoint, retaining the same old wave template.
            a_e = np.sqrt(1+2*s["tau_e"])
            probe = {**s, "z": (1+s["z"])*a_e/a - 1}
            sp = es.analyze_arrays(probe, a_eff=a, H_eff=H, L_com=length, all_m=False)
            out["endpoint_probe"] = {
                "eta_r_max_absolute_error": float(np.max(np.abs(s["tr_x"][...,0]+1-4))),
                "eta_e_range": [float(a_e.min()), float(a_e.max())],
                "P": {str(m): x for m,x in sp["shell_m2"].items()},
                "T": {str(m): x for m,x in sp["shell_gw_obs"].items()},
                "bias_1_percent": 100*(sp["shell_gw_obs"][1]/out["reference"]["1"]-1)}
    return out


def summary(folder=ARCHIVE):
    return {p.stem: audit(p) for p in sorted((folder/"skies").glob("*.npz"))}


def compare(a,b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    else:
        np.testing.assert_allclose(a, b, rtol=2.e-7, atol=2.e-19)


def show_changes(skies):
    """Reproduce the signed changes reported in Sections 5.2, 5.4 and 5.5."""
    pairs = [("2d128_sync", "2d128_sync_q16"),
             ("2d128_sync_q16", "2d128_sync_q20"),
             ("2d128_sync", "2d128_sync_q20"),
             ("quad64_q12", "quad64_q12fine"),
             ("quad64_q12fine", "quad64_q20"),
             ("3d32_sync", "3d32_sync_q12"),
             ("3d32_sync_q12", "3d32_sync_q16"),
             ("3d32_sync_q16", "3d32_sync_q20")]
    records = dict(skies)
    if "quad64_q12fine" in skies and "quad64_q20" not in skies:
        old = read("ko_quad_checks.json")["quad_conv"]["20"]
        records["quad64_q20"] = {"P":old["shell_m2"],"T":old["shell_gw_obs"]}
    for first, second in pairs:
        if first not in records or second not in records:
            continue
        a,b = records[first],records[second]
        print(f"{first} to {second}, signed percent change")
        for field in ("P","T"):
            print(" ",field,{j:round(100*(b[field][j]/v-1),7) for j,v in a[field].items()})
    if all(key in skies for key in ("B1_0.01_N","B2_0.01_N","scalar_0.01_N")):
        h, both, scalar = [skies[key]["P"]["1"] for key in
                           ("B1_0.01_N","B2_0.01_N","scalar_0.01_N")]
        print(f"P1 ratio B2/B1 {both/h:.7g}, B2 to scalar-only {100*(scalar/both-1):+.6g}%")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", action="store_true", help="read the scratch skies, not the archive")
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--pack", nargs=2, metavar=("TAG","INPUT"))
    options.add_argument("--check", action="store_true")
    options.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.work and (args.pack or args.check):
        parser.error("--work is for displaying a fresh replay, optionally with --json")
    if args.pack:
        pack(*args.pack)
        return
    all_skies = summary(DAT if args.work else ARCHIVE)
    if not all_skies:
        parser.error("No compact skies in the selected directory")
    if args.check:
        compare(all_skies, read("sky_audit.json"))
        for eps in (0.01, 0.05):
            sky = all_skies[f"B1_{eps}_N"]
            assert 61.9 < sky["signed_bias_percent"]["1"] < 62.1
            assert 11.4 < sky["endpoint_probe"]["bias_1_percent"] < 11.6
            # Compare the actual ray result to the independent, driven forward
            # calculation with and without the expansion-induced endpoint term.
            born = read("b1_response.json")[f"B1_{eps}"]["bins"]["1"]
            for v, source in ((sky["T"]["1"], "original_on_affine_sky"),
                              (sky["endpoint_probe"]["T"]["1"], "original_on_sky_without_shift")):
                np.testing.assert_allclose(v, born[source]["template_power"], rtol=5.e-4, atol=0.)
        print(f"{len(all_skies)} saved skies re-fitted, both B1 failures reproduced.")
    elif args.json:
        print(json.dumps(all_skies, indent=2, allow_nan=False))
    else:
        print("Case, j, P, T, unweighted mean misfit, pooled misfit, active count")
        for label, s in all_skies.items():
            for m,x in s["T"].items():
                values = [s[k].get(m) for k in ("mean_relative_residual","pooled_relative_residual")]
                errors = " ".join(f"{v:.6f}" if v is not None else "   n/a  " for v in values)
                print(f"{label:32s} {m} {s['P'][m]:.7e} {x:.7e} {errors} {s['active_count'].get(m,0)}")
        show_changes(all_skies)


if __name__ == "__main__":
    main()
