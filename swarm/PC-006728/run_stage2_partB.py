#!/usr/bin/env python3
"""Stage 2B (parallel core): Brazil External Causes, US County COVID-19 Deaths,
and Continuous Benchmarks (Brazil GDP 2010, USA MSA Roads & GDP 2013)."""
import json
import os
import sys
import time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M
from run_stage2 import analyze_count_series, analyze_cont_series

RES_DIR = os.path.join(ROOT, "results")
os.makedirs(RES_DIR, exist_ok=True)


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    out = {}

    # 1. Brazil External Causes
    print("=== 2B.1 Brazil External Causes ===", flush=True)
    br10 = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    ep = pd.read_csv(os.path.join(ROOT, "data", "brazil_ext_panel.csv"))
    lat_br, lon_br = br10["lat"].values, br10["lon"].values
    A_br = M.build_delaunay_adj(lat_br, lon_br)
    Z_br, _, _ = M.build_lowrank_matern32_basis(lat_br, lon_br, M=150, seed=0)
    ext_res = {}
    ext_res["2010"] = analyze_count_series(
        "br_ext_2010", br10["ext"].values.astype(float), br10["pop"].values.astype(float),
        lat_br, lon_br, br10["uf"].values, A_br, Z_sp=Z_br, do_car=False, do_zinb=True,
    )
    for yr in ("2000", "2012"):
        mk = ep[f"pop_{yr}"].values > 0
        ext_res[yr] = analyze_count_series(
            f"br_ext_{yr}", ep[f"ext_{yr}"].values[mk].astype(float), ep[f"pop_{yr}"].values[mk].astype(float),
            ep["lat"].values[mk], ep["lon"].values[mk], ep["uf"].values[mk],
            M.build_delaunay_adj(ep["lat"].values[mk], ep["lon"].values[mk]) if not mk.all() else A_br,
            Z_sp=(Z_br[mk] if not mk.all() else Z_br), do_car=False, do_zinb=False,
        )
    out["brazil_ext"] = ext_res
    with open(os.path.join(RES_DIR, "stage2b_ext_us_cont.json"), "w") as f:
        json.dump(out, f, indent=2)

    # 2. US County COVID-19 Deaths (contiguous 48 + DC, 3112 counties)
    print("\n=== 2B.2 US County COVID-19 Deaths ===", flush=True)
    us = pd.read_csv(os.path.join(ROOT, "data", "us_covid_counties.csv"))
    us = us[us["contig"] == 1].reset_index(drop=True)
    A_us = M.build_delaunay_adj(us["lat"].values, us["lon"].values)
    Z_us, _, _ = M.build_lowrank_matern32_basis(us["lat"].values, us["lon"].values, M=120, seed=0)
    us_res = {}
    for col in ("deaths_2020_05_01", "deaths_2020_07_01", "deaths_2020_10_01", "deaths_2020_12_31", "deaths_2021_12_31", "deaths_2022_12_31"):
        do_z = col in ("deaths_2020_05_01", "deaths_2020_12_31")
        us_res[col] = analyze_count_series(
            f"us_{col[7:]}", us[col].values.astype(float), us["pop"].values.astype(float),
            us["lat"].values, us["lon"].values, us["state_fips"].values, A_us,
            Z_sp=Z_us, do_car=False, do_zinb=do_z,
        )
    out["us_covid"] = us_res
    with open(os.path.join(RES_DIR, "stage2b_ext_us_cont.json"), "w") as f:
        json.dump(out, f, indent=2)

    # 3. Continuous benchmarks
    print("\n=== 2B.3 Continuous Benchmarks ===", flush=True)
    cont_res = {}
    cont_res["brazil_gdp_2010"] = analyze_cont_series(
        "br_gdp_2010", br10["gdp"].values.astype(float), br10["pop"].values.astype(float),
        lat_br, lon_br, M_knots=150,
    )
    roads = pd.read_csv(os.path.join(ROOT, "data", "usa_roads_2013.csv"))
    cont_res["usa_roads_2013"] = analyze_cont_series(
        "usa_roads_2013", roads["miles"].values.astype(float), roads["pop"].values.astype(float),
        roads["lat"].values, roads["lon"].values, M_knots=60,
    )
    ugdp = pd.read_csv(os.path.join(ROOT, "data", "usa_gdp_2013.csv"))
    cont_res["usa_gdp_2013"] = analyze_cont_series(
        "usa_gdp_2013", ugdp["gdp_musd"].values.astype(float), ugdp["pop"].values.astype(float),
        ugdp["lat"].values, ugdp["lon"].values, M_knots=60,
    )
    out["continuous"] = cont_res

    out["runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(RES_DIR, "stage2b_ext_us_cont.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
