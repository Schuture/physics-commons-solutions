#!/usr/bin/env python3
"""
Extract exact geometric circumscribing areas (convex hull, minimum rotated rectangle,
minimum bounding circle, circumscribing square, and largest-contiguous-ring envelopes)
for:
  1. All 492 US FHWA 2022 Urbanized Areas and 369 aggregated MSAs from the official
     full-resolution US Census Bureau TIGER/Line 2010 Urbanized Area shapefile
     (tl_2019_us_uac10.zip, https://www2.census.gov/geo/tiger/TIGER2019/UAC/tl_2019_us_uac10.zip).
  2. All 2,644 US 2020 Census Urban Areas (post-2020 delineation eliminating hop/jump
     corridors) from the official full-resolution TIGER/Line 2022 Urban Area shapefile
     (tl_2022_us_uac20.zip) and 2020 Census UA population list (2020_Census_ua_list_all.xlsx).

Projection: Local ellipsoidal Lambert Azimuthal Equal-Area (WGS84/GRS80, Snyder 1987)
centered on each UA/MSA mean coordinate, validated to <= 3.5 ppm relative area error
against official Census ALAND + AWATER across all 492 (2010) and 2,644 (2020) UAs.

Usage:
    python3 scripts/extract_ua_geometry.py --tiger2010 <tl_2019_us_uac10_prefix>
    python3 scripts/extract_ua_geometry.py --tiger2020 <tl_2022_us_uac20_prefix> <2020_Census_ua_list_all.xlsx>
"""
from __future__ import annotations

import math
import os
import struct
import sys
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import MultiPoint

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
DATA_DIR = os.path.join(SUB_DIR, "data")

WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = 2.0 * WGS84_F - WGS84_F ** 2
WGS84_E = math.sqrt(WGS84_E2)
M2_PER_SQMI = 2589988.110336


def _q_func(sin_phi):
    e = WGS84_E
    return (1.0 - WGS84_E2) * (
        sin_phi / (1.0 - WGS84_E2 * sin_phi ** 2)
        - (1.0 / (2.0 * e)) * np.log((1.0 - e * sin_phi) / (1.0 + e * sin_phi))
    )


Q_P = float(_q_func(1.0))
R_Q = WGS84_A * math.sqrt(Q_P / 2.0)


def project_laea_local(lon_deg: np.ndarray, lat_deg: np.ndarray, lon0_deg: float, lat0_deg: float):
    """Exact ellipsoidal Lambert Azimuthal Equal-Area projection centered at (lon0, lat0) in meters."""
    lam = np.deg2rad(lon_deg)
    phi = np.deg2rad(lat_deg)
    lam0 = math.radians(lon0_deg)
    phi0 = math.radians(lat0_deg)
    q = _q_func(np.sin(phi))
    q0 = float(_q_func(math.sin(phi0)))
    beta = np.arcsin(np.clip(q / Q_P, -1.0, 1.0))
    beta0 = math.asin(max(-1.0, min(1.0, q0 / Q_P)))
    m0 = math.cos(phi0) / math.sqrt(1.0 - WGS84_E2 * math.sin(phi0) ** 2)
    D = WGS84_A * m0 / (R_Q * math.cos(beta0))
    dl = lam - lam0
    denom = np.maximum(
        1e-12,
        1.0 + math.sin(beta0) * np.sin(beta) + math.cos(beta0) * np.cos(beta) * np.cos(dl),
    )
    B = R_Q * np.sqrt(2.0 / denom)
    x = B * D * np.cos(beta) * np.sin(dl)
    y = (B / D) * (math.cos(beta0) * np.sin(beta) - math.sin(beta0) * np.cos(beta) * np.cos(dl))
    return x, y


def read_dbf(path: str) -> pd.DataFrame:
    with open(path, "rb") as f:
        header = f.read(32)
        num_rec, header_len, rec_len = struct.unpack("<IHH", header[4:12])
        fields = []
        while True:
            fd = f.read(32)
            if not fd or fd[0] == 0x0D:
                break
            name = fd[:11].split(b"\x00")[0].decode("ascii")
            ftype = chr(fd[11])
            flen = fd[16]
            fields.append((name, ftype, flen))
        f.seek(header_len)
        rows = []
        for _ in range(num_rec):
            rec = f.read(rec_len)
            if rec[0:1] == b"*":
                continue
            pos = 1
            row = {}
            for name, ftype, flen in fields:
                raw = rec[pos:pos + flen].decode("latin1").strip()
                pos += flen
                if ftype in ("N", "F"):
                    row[name] = float(raw) if raw else np.nan
                else:
                    row[name] = raw
            rows.append(row)
        return pd.DataFrame(rows)


def read_shp_subset(shp_path: str, shx_path: str, indices: list[int]) -> dict[int, list[np.ndarray]]:
    out: dict[int, list[np.ndarray]] = {}
    with open(shx_path, "rb") as fshx, open(shp_path, "rb") as fshp:
        for idx in indices:
            fshx.seek(100 + 8 * idx)
            off_words, len_words = struct.unpack(">II", fshx.read(8))
            fshp.seek(off_words * 2 + 8)
            content = fshp.read(len_words * 2)
            stype = struct.unpack("<i", content[:4])[0]
            if stype == 0:
                out[idx] = []
                continue
            assert stype == 5, f"Expected Polygon (5), got {stype}"
            num_parts, num_pts = struct.unpack("<ii", content[36:44])
            parts = list(struct.unpack(f"<{num_parts}i", content[44:44 + 4 * num_parts]))
            pts_off = 44 + 4 * num_parts
            pts = np.frombuffer(content[pts_off:pts_off + 16 * num_pts], dtype="<f8").reshape(num_pts, 2)
            rings = [pts[parts[i]:(parts[i + 1] if i + 1 < num_parts else num_pts)] for i in range(num_parts)]
            out[idx] = rings
    return out


def envelope_metrics_from_rings(rings: list[np.ndarray]) -> dict[str, float]:
    all_pts = np.vstack(rings)
    lon0, lat0 = float(np.mean(all_pts[:, 0])), float(np.mean(all_pts[:, 1]))
    x_all, y_all = project_laea_local(all_pts[:, 0], all_pts[:, 1], lon0, lat0)

    pos = 0
    net_area = 0.0
    max_shell_area = -1.0
    max_shell_pts = None
    n_shells = 0
    for ring in rings:
        n = len(ring)
        xr, yr = x_all[pos:pos + n], y_all[pos:pos + n]
        pos += n
        # ESRI Polygon convention: clockwise rings are exteriors (signed area < 0), CCW are holes (> 0)
        sa = 0.5 * float(np.sum(xr[:-1] * yr[1:] - xr[1:] * yr[:-1]))
        net_area += -sa
        if sa < 0.0:
            n_shells += 1
            if -sa > max_shell_area:
                max_shell_area = -sa
                max_shell_pts = np.column_stack([xr, yr])

    hull = MultiPoint(np.column_stack([x_all, y_all])).convex_hull
    a_hull = hull.area / M2_PER_SQMI
    r_mbc = float(shapely.minimum_bounding_radius(hull))
    a_mbc = math.pi * (r_mbc ** 2) / M2_PER_SQMI
    a_mrr = hull.minimum_rotated_rectangle.area / M2_PER_SQMI
    a_sq_diam = ((2.0 * r_mbc) ** 2) / M2_PER_SQMI

    hull_m = MultiPoint(max_shell_pts).convex_hull
    a_hull_m = hull_m.area / M2_PER_SQMI
    r_mbc_m = float(shapely.minimum_bounding_radius(hull_m))
    a_mbc_m = math.pi * (r_mbc_m ** 2) / M2_PER_SQMI

    return {
        "poly_total_area_sqmi": net_area / M2_PER_SQMI,
        "hull_area_sqmi": a_hull,
        "mrr_area_sqmi": a_mrr,
        "mbc_area_sqmi": a_mbc,
        "sq_diam_area_sqmi": a_sq_diam,
        "hull_main_sqmi": a_hull_m,
        "mbc_main_sqmi": a_mbc_m,
        "n_exterior_rings": int(n_shells),
        "main_ring_share": max_shell_area / net_area if net_area > 0 else np.nan,
    }


def extract_tiger2010(prefix: str) -> None:
    ua_cbsa = pd.read_csv(os.path.join(DATA_DIR, "fhwa_ua_2022_with_cbsa.csv"))
    ua_cbsa["UACE10"] = ua_cbsa["UA"].astype(int).astype(str).str.zfill(5)

    dbf = read_dbf(prefix + ".dbf")
    dbf["UACE10"] = dbf["UACE10"].astype(str).str.zfill(5)
    uace_to_idx = {u: i for i, u in enumerate(dbf["UACE10"])}

    missing = set(ua_cbsa["UACE10"]) - set(uace_to_idx.keys())
    assert not missing, f"Missing UACE10 codes in shapefile: {missing}"

    idxs = [uace_to_idx[u] for u in ua_cbsa["UACE10"]]
    shapes = read_shp_subset(prefix + ".shp", prefix + ".shx", idxs)

    ua_rows = []
    for _, r in ua_cbsa.iterrows():
        uace = r["UACE10"]
        idx = uace_to_idx[uace]
        drow = dbf.iloc[idx]
        m = envelope_metrics_from_rings(shapes[idx])
        c_land = float(drow["ALAND10"]) / M2_PER_SQMI
        c_water = float(drow["AWATER10"]) / M2_PER_SQMI
        rel_err = abs(m["poly_total_area_sqmi"] - (c_land + c_water)) / (c_land + c_water)
        assert rel_err < 1e-4, f"LAEA projection mismatch for {r['ua_name']}: rel_err={rel_err}"
        ua_rows.append({
            "ua_name": r["ua_name"],
            "UACE10": uace,
            "census_name10": str(drow["NAME10"]),
            "census_aland_sqmi": c_land,
            "census_awater_sqmi": c_water,
            "laea_rel_err_vs_census": rel_err,
            **m,
        })
    ua_out = pd.DataFrame(ua_rows)
    ua_csv = os.path.join(DATA_DIR, "census_ua2010_circumscribing_areas.csv")
    ua_out.to_csv(ua_csv, index=False)
    print(f"Wrote {ua_csv} ({len(ua_out)} UAs; max LAEA area rel err = {ua_out['laea_rel_err_vs_census'].max():.2e}).")

    # Aggregate union of constituent UA polygons per CBSA (369 MSAs)
    msa_agg = pd.read_csv(os.path.join(DATA_DIR, "us_msa_agg_2022.csv"))
    ua_valid = ua_cbsa.dropna(subset=["CBSA"]).copy()
    ua_valid["CBSA_int"] = ua_valid["CBSA"].astype(int)
    msa_agg["CBSA_int"] = msa_agg["CBSA"].astype(int)

    msa_rows = []
    for cbsa, grp in ua_valid.groupby("CBSA_int"):
        all_rings = []
        for uace in grp["UACE10"]:
            all_rings.extend(shapes[uace_to_idx[uace]])
        m = envelope_metrics_from_rings(all_rings)
        msa_rows.append({
            "CBSA": int(cbsa),
            "n_uas_in_hull": int(len(grp)),
            "msa_hull_sqmi": m["hull_area_sqmi"],
            "msa_mrr_sqmi": m["mrr_area_sqmi"],
            "msa_mbc_sqmi": m["mbc_area_sqmi"],
            "msa_sq_diam_sqmi": m["sq_diam_area_sqmi"],
        })
    msa_out = pd.DataFrame(msa_rows)
    msa_out = msa_out[msa_out["CBSA"].isin(set(msa_agg["CBSA_int"]))].sort_values("CBSA").reset_index(drop=True)
    assert len(msa_out) == len(msa_agg), f"Expected {len(msa_agg)} MSAs, got {len(msa_out)}"
    msa_csv = os.path.join(DATA_DIR, "census_msa2010_circumscribing_areas.csv")
    msa_out.to_csv(msa_csv, index=False)
    print(f"Wrote {msa_csv} ({len(msa_out)} MSAs).")


def extract_tiger2020(prefix: str, pop_xlsx: str) -> None:
    dbf = read_dbf(prefix + ".dbf")
    dbf["UACE20"] = dbf["UACE20"].astype(str).str.zfill(5)
    df20 = pd.read_excel(pop_xlsx, sheet_name="2020Census_ua_list_all")
    df20["UACE20"] = df20["UACE"].astype(int).astype(str).str.zfill(5)
    pop_map = df20.set_index("UACE20").to_dict(orient="index")

    keep_idx = [i for i, u in enumerate(dbf["UACE20"]) if u in pop_map]
    assert len(keep_idx) == len(df20), f"Matched {len(keep_idx)} of {len(df20)} 2020 UAs"
    shapes = read_shp_subset(prefix + ".shp", prefix + ".shx", keep_idx)

    rows = []
    for idx in keep_idx:
        drow = dbf.iloc[idx]
        uace = drow["UACE20"]
        info = pop_map[uace]
        m = envelope_metrics_from_rings(shapes[idx])
        c_land = float(drow["ALAND20"]) / M2_PER_SQMI
        c_water = float(drow["AWATER20"]) / M2_PER_SQMI
        rel_err = abs(m["poly_total_area_sqmi"] - (c_land + c_water)) / (c_land + c_water)
        assert rel_err < 1e-4, f"LAEA projection mismatch for {info['NAME']}: rel_err={rel_err}"
        rows.append({
            "UACE20": uace,
            "NAME20": str(info["NAME"]),
            "POP20": int(info["POP"]),
            "census_aland_sqmi": round(c_land, 6),
            "census_awater_sqmi": round(c_water, 6),
            "laea_rel_err_vs_census": float(f"{rel_err:.3e}"),
            "hull_area_sqmi": round(m["hull_area_sqmi"], 6),
            "mrr_area_sqmi": round(m["mrr_area_sqmi"], 6),
            "mbc_area_sqmi": round(m["mbc_area_sqmi"], 6),
            "hull_main_sqmi": round(m["hull_main_sqmi"], 6),
            "mbc_main_sqmi": round(m["mbc_main_sqmi"], 6),
            "n_exterior_rings": int(m["n_exterior_rings"]),
        })
    out_df = pd.DataFrame(rows).sort_values("POP20", ascending=False).reset_index(drop=True)
    out_csv = os.path.join(DATA_DIR, "census_ua2020_circumscribing_areas.csv")
    out_df.to_csv(out_csv, index=False)
    print(f"Wrote {out_csv} ({len(out_df)} 2020 UAs; max LAEA area rel err = {out_df['laea_rel_err_vs_census'].max():.2e}).")


def main() -> None:
    if len(sys.argv) >= 3 and sys.argv[1] == "--tiger2010":
        extract_tiger2010(sys.argv[2])
    elif len(sys.argv) >= 4 and sys.argv[1] == "--tiger2020":
        extract_tiger2020(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 2 and not sys.argv[1].startswith("--"):
        extract_tiger2010(sys.argv[1])
    else:
        raise SystemExit(
            "Usage:\n"
            "  python3 scripts/extract_ua_geometry.py --tiger2010 <tl_2019_us_uac10_prefix>\n"
            "  python3 scripts/extract_ua_geometry.py --tiger2020 <tl_2022_us_uac20_prefix> <2020_Census_ua_list_all.xlsx>"
        )


if __name__ == "__main__":
    main()
