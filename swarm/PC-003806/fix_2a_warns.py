#!/usr/bin/env python3
"""Check and re-solve any unconverged rows (|f_sum-1|>0.01 or res>1e-7) in grid1/2/3 with tol=1e-10."""
import subprocess, csv, os, time

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
ENV = dict(os.environ)
ENV.setdefault("OMP_NUM_THREADS", "2")
FP = os.path.join(BASE, "fp2d_solver")

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try: d[k] = float(v)
            except ValueError: d[k] = v
    return d

def run(cmd):
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True, check=True)
    return parse_kv(p.stdout.strip())

VARIANT_ARGS = {
    "full": ["--include_2p2s","1","--include_H2_line","1","--include_HI_coll","1"],
    "no_HI_coll": ["--include_2p2s","1","--include_H2_line","1","--include_HI_coll","0"],
    "no_2p2s_no_H2": ["--include_2p2s","0","--include_H2_line","0","--include_HI_coll","0"],
    "fH2p_1e-2": ["--fH2_pole","1e-2"],
    "Tpole_2000_fH2_1e-3": ["--T_pole","2000","--fH2_pole","1e-3"],
    "Tpole_300": ["--T_pole","300"],
    "vout_50": ["--v_out_kms","50"],
    "vout_100": ["--v_out_kms","100"],
    "vinfall_0.5": ["--v_infall","0.5"],
    "recoil_off": ["--recoil","0"],
    "xi_thin_1.0": ["--xi_thin","1.0"],
    "xi_thin_4.0": ["--xi_thin","4.0"],
    "smooth_wall": ["--cavity_mode","smooth","--th_bl_n","0"],
    "rsrc_0.4": ["--r_src_au","0.4"],
    "rsrc_1.6": ["--r_src_au","1.6"],
}

t0 = time.time()
for fn in ["grid1_Mstar_NHI.csv", "grid2_thetac_leakage.csv", "grid3_ablation.csv"]:
    path = os.path.join(DATA, fn)
    with open(path) as f:
        rows = list(csv.DictReader(f))
        fields = list(rows[0].keys())
    fixed = 0; still_warn = 0
    for i, r in enumerate(rows):
        if abs(float(r["f_sum"]) - 1.0) > 0.01 or float(r["res"]) > 1e-7:
            cmd = [FP, "--mode", "disk", "--Nr", "36", "--Nt", "18", "--Nx", "64",
                   "--exact_rsrc", "1", "--scale_xi", "1", "--xi_thin", "2.0",
                   "--bl_n", "24", "--bl_dr0_au", "1e-7", "--th_bl_n", "12", "--th_bl_d0_deg", "1e-5",
                   "--M_star", str(int(float(r["M*"]))), "--theta_c", str(float(r["thc"])),
                   "--N_HI_pole", str(float(r["Np_target"])),
                   "--n_mid_1au", "1e12", "--fH2_pole", "1e-5", "--fH2_disk", "1e-3",
                   "--max_iter", "12000", "--tol", "1e-10"]
            if "variant" in r:
                cmd += VARIANT_ARGS[r["variant"]]
            nr = run(cmd)
            nr["Np_target"] = float(r["Np_target"])
            if "variant" in r: nr["variant"] = r["variant"]
            ok = (abs(nr["f_sum"] - 1.0) <= 0.01 and nr["res"] <= 1e-7)
            print(f"  {fn} [{i}] M*={r['M*']} thc={r['thc']} Npt={float(r['Np_target']):.0e} {r.get('variant','')} -> f_sum={nr['f_sum']:.5f} res={nr['res']:.1e} Edd_out={nr['Edd_out']:.3g} ({'OK' if ok else 'STILL_WARN'}, {nr['dt_s']:.1f}s)")
            for k in fields:
                if k in nr: rows[i][k] = nr[k]
            if ok: fixed += 1
            else: still_warn += 1
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(rows)
    print(f"=== {fn}: fixed={fixed}, still_warn={still_warn} ===")
print(f"Done checking WARN rows in {time.time()-t0:.1f}s")
