#!/usr/bin/env python3
"""Prepare compact, reproducible datasets for PC-006728 from downloaded raw files.

Raw sources (cached in .tmp/urban-scale/ during build; URLs + SHA256 recorded):
1. Brazil DATASUS/IBGE municipality panel (1996-2012):
   https://github.com/edugalt/scaling/tree/master/data/brazil/raw_data
2. Brazil IBGE 6/7-digit municipality coordinates:
   https://raw.githubusercontent.com/kelvins/Municipios-Brasileiros/main/csv/municipios.csv
3. US county COVID-19 cumulative deaths (JHU CSSE):
   https://raw.githubusercontent.com/CSSEGISandData/COVID-19/master/csse_covid_19_data/csse_covid_19_time_series/time_series_covid19_deaths_US.csv
4. US MSA roads (2013) & GDP (2013) with coordinates:
   https://github.com/edugalt/scaling/tree/master/data/usa
"""
import hashlib
import json
import os
import re
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(ROOT, "..", ".."))
RAW_BR = os.path.join(REPO_ROOT, ".tmp", "urban-scale", "raw")
RAW_OT = os.path.join(REPO_ROOT, ".tmp", "urban-scale", "other")
OUT = os.path.join(ROOT, "data")
os.makedirs(OUT, exist_ok=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_tabnet(path):
    rows = []
    ign = {}
    tot = None
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        header = [h.strip('"') for h in f.readline().strip().split(";")]
        for line in f:
            line = line.strip()
            if not line or line == "&":
                continue
            parts = line.split(";")
            first = parts[0].strip('"')
            vals = [
                0.0 if v.strip().strip('"') in ("-", "...", "")
                else float(v.strip().strip('"').replace(",", "."))
                for v in parts[1:]
            ]
            if first == "Total":
                tot = dict(zip(header[1:], vals))
                continue
            m = re.match(r"^(\d{6})\s+(.*)$", first)
            if not m:
                continue
            code, name = m.group(1), m.group(2)
            if code.endswith("0000"):
                ign[code] = dict(zip(header[1:], vals))
                continue
            rows.append([code, name] + vals)
    df = pd.DataFrame(rows, columns=["code6", "name"] + header[1:])
    return df, tot, ign


def main():
    meta = {"raw_sha256": {}, "counts": {}}
    raw_files = [
        ("population-1996-2012.dat", os.path.join(RAW_BR, "population-1996-2012.dat")),
        ("aids-1996-2012.dat", os.path.join(RAW_BR, "aids-1996-2012.dat")),
        ("externalCauses-1996-2012.dat", os.path.join(RAW_BR, "externalCauses-1996-2012.dat")),
        ("gdp-2000-2012.dat", os.path.join(RAW_BR, "gdp-2000-2012.dat")),
        ("municipios_ibge.csv", os.path.join(RAW_BR, "municipios_ibge.csv")),
        ("jhu_us_deaths.csv", os.path.join(RAW_OT, "jhu_us_deaths.csv")),
        ("miles-location.csv", os.path.join(RAW_OT, "miles-location.csv")),
        ("USmetro_gdp_pop_2013", os.path.join(RAW_OT, "USmetro_gdp_pop_2013")),
        ("USA-locations.csv", os.path.join(RAW_OT, "USA-locations.csv")),
    ]
    for k, p in raw_files:
        meta["raw_sha256"][k] = sha256(p)

    # 1. Brazil 2010 + panel
    pop, pop_tot, _ = load_tabnet(os.path.join(RAW_BR, "population-1996-2012.dat"))
    aids, aids_tot, aids_ign = load_tabnet(os.path.join(RAW_BR, "aids-1996-2012.dat"))
    ext, ext_tot, ext_ign = load_tabnet(os.path.join(RAW_BR, "externalCauses-1996-2012.dat"))
    gdp, gdp_tot, gdp_ign = load_tabnet(os.path.join(RAW_BR, "gdp-2000-2012.dat"))
    ibge = pd.read_csv(os.path.join(RAW_BR, "municipios_ibge.csv"))
    ibge["code6"] = (ibge["codigo_ibge"] // 10).astype(str).str.zfill(6)
    ibge = ibge[["code6", "latitude", "longitude", "capital"]].rename(
        columns={"latitude": "lat", "longitude": "lon"}
    )

    # Universe = all 5,565 municipalities with 2010 Census population > 0
    base = pop[pop["2010"] > 0][["code6", "2010"]].rename(columns={"2010": "pop"}).copy()
    base["uf"] = base["code6"].str[:2].astype(int)
    base["region"] = base["code6"].str[0].astype(int)
    base = base.merge(ibge, on="code6", how="inner")
    assert len(base) == 5565, f"Expected 5565, got {len(base)}"

    aids_codes = set(aids["code6"])
    base["in_aids_dat"] = base["code6"].isin(aids_codes).astype(int)
    base = base.merge(aids[["code6", "2010"]].rename(columns={"2010": "aids"}), on="code6", how="left")
    base["aids"] = base["aids"].fillna(0.0).astype(int)
    base = base.merge(ext[["code6", "2010"]].rename(columns={"2010": "ext"}), on="code6", how="left")
    base["ext"] = base["ext"].fillna(0.0).astype(int)
    base = base.merge(gdp[["code6", "2010"]].rename(columns={"2010": "gdp"}), on="code6", how="left")
    base["pop"] = base["pop"].astype(int)
    assert base["gdp"].notna().all() and (base["gdp"] > 0).all()

    # Exact reconciliation against TabNet totals
    aids_ign_2010 = int(round(sum(v["2010"] for v in aids_ign.values())))
    ext_ign_2010 = int(round(sum(v["2010"] for v in ext_ign.values())))
    assert base["aids"].sum() + aids_ign_2010 == int(round(aids_tot["2010"]))
    assert base["ext"].sum() + ext_ign_2010 == int(round(ext_tot["2010"]))
    assert abs(base["gdp"].sum() - gdp_tot["2010"]) < 1.0
    assert base["pop"].sum() == int(round(pop_tot["2010"]))

    base = base.sort_values("code6").reset_index(drop=True)
    base.to_csv(os.path.join(OUT, "brazil_2010.csv"), index=False)

    # Panel for AIDS (1996, 2000, 2005, 2008-2012 + cumulative sums) and EXT (2000, 2005, 2010, 2012)
    yrs_aids = [str(y) for y in [1996, 2000, 2005, 2008, 2009, 2010, 2011, 2012]]
    all_yrs = [str(y) for y in range(1996, 2013)]
    pan = base[["code6", "uf", "region", "lat", "lon", "in_aids_dat"]].copy()
    pop_p = pop[pop["code6"].isin(base["code6"])][["code6"] + all_yrs].copy()
    aids_p = base[["code6"]].merge(aids[["code6"] + all_yrs], on="code6", how="left").fillna(0.0)
    aids_p = aids_p.set_index("code6").loc[base["code6"]].reset_index()
    pop_p = pop_p.set_index("code6").loc[base["code6"]].reset_index()
    for y in yrs_aids:
        pan[f"pop_{y}"] = pop_p[y].astype(int).values
        pan[f"aids_{y}"] = aids_p[y].astype(int).values
    pan["aids_sum_2006_2010"] = aids_p[[str(y) for y in range(2006, 2011)]].sum(axis=1).astype(int).values
    pan["pop_sum_2006_2010"] = pop_p[[str(y) for y in range(2006, 2011)]].sum(axis=1).astype(int).values
    pan["aids_sum_1996_2012"] = aids_p[all_yrs].sum(axis=1).astype(int).values
    pan["pop_sum_1996_2012"] = pop_p[all_yrs].sum(axis=1).astype(int).values
    pan.to_csv(os.path.join(OUT, "brazil_aids_panel.csv"), index=False)

    yrs_ext = ["2000", "2005", "2010", "2012"]
    ext_p = base[["code6"]].merge(ext[["code6"] + yrs_ext], on="code6", how="left").fillna(0.0)
    ext_p = ext_p.set_index("code6").loc[base["code6"]].reset_index()
    ep = base[["code6", "uf", "region", "lat", "lon"]].copy()
    for y in yrs_ext:
        ep[f"pop_{y}"] = pop_p[y].astype(int).values
        ep[f"ext_{y}"] = ext_p[y].astype(int).values
    ep.to_csv(os.path.join(OUT, "brazil_ext_panel.csv"), index=False)

    meta["counts"]["brazil_2010"] = {
        "n": len(base),
        "pop_total": int(base["pop"].sum()),
        "aids_total_mun": int(base["aids"].sum()),
        "aids_ignored_mun": aids_ign_2010,
        "aids_zeros": int((base["aids"] == 0).sum()),
        "aids_in_dat": int(base["in_aids_dat"].sum()),
        "ext_total_mun": int(base["ext"].sum()),
        "ext_ignored_mun": ext_ign_2010,
        "ext_zeros": int((base["ext"] == 0).sum()),
        "gdp_total_kBRL": float(base["gdp"].sum()),
    }

    # 2. US county COVID-19 deaths (JHU CSSE), contiguous 48 states + DC
    j = pd.read_csv(os.path.join(RAW_OT, "jhu_us_deaths.csv"))
    j = j[j["FIPS"].notna() & (j["Population"] > 0) & (j["FIPS"] < 57000)].copy()
    j["fips"] = j["FIPS"].astype(int).astype(str).str.zfill(5)
    j["state_fips"] = j["fips"].str[:2].astype(int)
    # Exclude Alaska (02) and Hawaii (15) from default contiguous graph? Keep flag `contig`!
    j = j[(j["Lat"] != 0) & (j["Long_"] != 0)].copy()
    # Check duplicate FIPS
    assert j["fips"].nunique() == len(j), "Duplicate US FIPS!"
    snap = {
        "deaths_2020_05_01": "5/1/20",
        "deaths_2020_07_01": "7/1/20",
        "deaths_2020_10_01": "10/1/20",
        "deaths_2020_12_31": "12/31/20",
        "deaths_2021_12_31": "12/31/21",
        "deaths_2022_12_31": "12/31/22",
    }
    us = pd.DataFrame({
        "fips": j["fips"].values,
        "state": j["Province_State"].values,
        "state_fips": j["state_fips"].values,
        "contig": (~j["state_fips"].isin([2, 15])).astype(int).values,
        "lat": j["Lat"].values,
        "lon": j["Long_"].values,
        "pop": j["Population"].astype(int).values,
    })
    for col, jcol in snap.items():
        vals = j[jcol].astype(int).values
        assert (vals >= 0).all(), f"Negative deaths in {jcol}"
        us[col] = vals
    us = us.sort_values("fips").reset_index(drop=True)
    us.to_csv(os.path.join(OUT, "us_covid_counties.csv"), index=False)
    us_c = us[us["contig"] == 1]
    meta["counts"]["us_covid_counties"] = {
        "n_all_50_dc": int(len(us)),
        "n_contig_48_dc": int(len(us_c)),
        "zeros_contig": {c: int((us_c[c] == 0).sum()) for c in snap},
        "sum_contig": {c: int(us_c[c].sum()) for c in snap},
    }

    # 3. USA MSA roads 2013 (from edugalt/scaling)
    roads_rows = []
    with open(os.path.join(RAW_OT, "miles-location.csv"), "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            m = re.match(r"^(.*?)\s*,\s*([0-9.]+)\s*,\s*([0-9.]+)\s*,\s*\[([\-0-9.]+),\s*([\-0-9.]+)\]$", line)
            if m:
                roads_rows.append((m.group(1).strip(), float(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5))))
    roads = pd.DataFrame(roads_rows, columns=["city", "pop", "miles", "lat", "lon"])
    roads = roads[(roads["pop"] > 0) & (roads["miles"] > 0)].reset_index(drop=True)
    roads.to_csv(os.path.join(OUT, "usa_roads_2013.csv"), index=False)

    # 4. USA MSA GDP 2013 (from edugalt/scaling)
    gdp_us = pd.read_csv(os.path.join(RAW_OT, "USmetro_gdp_pop_2013"), sep="\t")
    gdp_us["key"] = gdp_us["city"].str.replace("_", " ", regex=False).str.strip()
    loc_us = pd.read_csv(os.path.join(RAW_OT, "USA-locations.csv"), header=None,
                         names=["city", "pop13", "pop10", "pct", "bin", "lat", "lon"])
    loc_us["key"] = loc_us["city"].str.strip()
    mg = gdp_us.merge(loc_us[["key", "lat", "lon"]], on="key", how="inner")
    mg = mg[["city", "population", "gdp_in_million_USD", "lat", "lon"]].rename(
        columns={"population": "pop", "gdp_in_million_USD": "gdp_musd"}
    )
    mg.to_csv(os.path.join(OUT, "usa_gdp_2013.csv"), index=False)
    meta["counts"]["usa_roads_2013"] = {"n": int(len(roads))}
    meta["counts"]["usa_gdp_2013"] = {"n": int(len(mg)), "gdp_us_rows": int(len(gdp_us))}

    with open(os.path.join(OUT, "data_manifest.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("Prepared data successfully:")
    print(json.dumps(meta["counts"], indent=2))
    for fn in sorted(os.listdir(OUT)):
        sz = os.path.getsize(os.path.join(OUT, fn))
        print(f"  {fn}: {sz/1024:.1f} KB")


if __name__ == "__main__":
    main()
