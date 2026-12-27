#!/usr/bin/env python3
"""Build verified global swell catalog CSV from Hoggard et al. (2020) Table 2
and King & Adam (2014) Table 3 (both extracted from opened full-text PDFs).

For each swell, we derive:
- Water- or air-loaded excess volume V_H20 (km^3) implied by Hoggard's tau=45 Myr:
    V_H20 = QB_H20 * 45 Myr / (rho_a - rho_i)
- Implied HS3-Nuvel1a plate speed U_impl (mm/yr) from King & Adam (2014) Eq. (4):
    QB_KA_geom = (2/pi) * W * E * (rho_m - rho_i) * U
  (cross-checked directly against KA2014 Table 4 where published!).
- Tectonic class (explicitly documented from Hoggard 2020, Sleep 1990, KA2014):
    * on_ridge: Iceland, Azores, Bouvet, Easter, Galapagos, Tristan (Wait: Tristan near-ridge!)
    * near_ridge: Ascension, Balleny, Bowie, Cobb, Juan Fernandez, Marion, San Felix, Soccorro, St Paul, Tristan
    * ocean_young / ocean_int / ocean_old: intraplate oceanic
    * cont_magmatic: Afar, Cameroon, Eifel, Hoggar, Marie Byrd, Raton, Tibesti, Yellowstone
    * cont_amagmatic: Angola, Atlas, Fouta Djallon, Namibia, South Africa
"""
import argparse
import csv
import math
import os

MYR = 1e6 * 365.25 * 86400.0
YR = 365.25 * 86400.0
RHO_A = 3200.0
RHO_M = 3300.0
RHO_W = 1000.0

# Exact rows from Hoggard et al. (2020) Table 2 (EarthArXiv preprint of EPSL 542, 116317):
# (name, QB_sleep1990, QB_ka_vol, QB_hoggard2020, is_continental, swell_class, hL_est_km, hL_lo_km, hL_hi_km, note)
# Note: hL_est_km is a class-representative lithospheric lid thickness with broad uncertainty range [lo, hi]
# based on tectonic setting (on-ridge ~0-15 km, young/near-ridge ~25-60 km, old ocean ~80-115 km,
# mobile continental ~100-150 km, thick cratonic/African domes ~130-220 km), NOT claimed as pinpoint site values.
HOGGARD_TABLE2 = [
    ("Afar",           1.2,  2.14, 3.29, True,  "cont_rift_mag",   65,  45,  90, "On-rift continental plume (East African/Red Sea)"),
    ("Ascension",      None, 0.11, 0.36, False, "near_ridge",      30,  15,  50, "Near Mid-Atlantic Ridge, composite w/ St Helena"),
    ("Azores",         1.1,  0.38, 0.85, False, "on_ridge",        15,   5,  30, "Mid-Atlantic Ridge triple junction, composite w/ Great Meteor"),
    ("Baja",           0.3,  0.01, None, True,  "cont_margin",     70,  45, 100, "NS in Hoggard 2020; continental margin"),
    ("Balleny",        None, 0.04, 2.22, False, "near_ridge",      45,  25,  70, "Young-intermediate Antarctic ocean"),
    ("Bermuda",        1.1,  0.11, 0.34, False, "ocean_old",      105,  90, 120, "Old Atlantic (>120 Myr); underplating debated (2025GL118279)"),
    ("Bouvet",         0.4,  0.06, 0.37, False, "on_ridge",        15,   5,  30, "South Atlantic triple junction, composite w/ Meteor"),
    ("Bowie",          0.3,  0.05, 0.51, False, "near_ridge",      35,  20,  55, "NE Pacific near Juan de Fuca ridge, composite w/ Cobb"),
    ("Cameroon",       None, 0.00, 1.09, True,  "cont_mag",       110,  80, 145, "African continental-oceanic volcanic line"),
    ("Canary",         1.0,  0.29, 0.93, False, "ocean_old",      110,  95, 125, "Old slow Atlantic (>140 Myr)"),
    ("Cape Verde",     1.6,  0.32, 2.36, False, "ocean_old",      105,  90, 120, "Old slow Atlantic (~125 Myr), strong asthenospheric support"),
    ("Caroline",       1.6,  0.85, 0.99, False, "ocean_young",     55,  35,  75, "Fast Pacific, intermediate-young seafloor"),
    ("Cobb",           0.3,  0.12, 0.51, False, "on_ridge",        18,   5,  35, "Near/on Juan de Fuca ridge (Sleep 1990 on-axis)"),
    ("Comores",        None, 0.07, 1.04, False, "ocean_old",      105,  85, 120, "Old slow Somali Basin"),
    ("Crozet",         0.5,  0.25, 1.16, False, "ocean_int",       75,  55,  95, "Slow SW Indian plate, composite w/ Marion"),
    ("Discovery",      0.5,  0.04, 0.43, False, "near_ridge",      55,  35,  75, "South Atlantic, composite w/ Tristan"),
    ("Easter",         3.3,  0.70, 0.06, False, "on_ridge",        12,   5,  25, "East Pacific Rise (~150 mm/yr full spreading)"),
    ("East Australia", 0.9,  0.55, None, True,  "cont_mag",       105,  80, 135, "NS in Hoggard 2020; eastern Australian margin"),
    ("Eifel",          None, 0.01, 0.05, True,  "cont_mag",        95,  70, 125, "European Cenozoic mobile belt"),
    ("Fernando",       0.5,  0.51, 0.65, False, "ocean_old",       95,  80, 115, "Equatorial Atlantic (>80 Myr)"),
    ("Galapagos",      1.0,  0.33, 1.88, False, "on_ridge",        15,   5,  30, "Near/on Galapagos Spreading Center"),
    ("Great Meteor",   0.5,  0.18, 0.85, False, "ocean_old",       95,  75, 115, "Old slow Atlantic, composite w/ Azores"),
    ("Hawaii",         8.7,  4.90, 2.78, False, "ocean_old",       95,  85, 110, "Calibration swell; old fast Pacific (~85-100 Myr)"),
    ("Hoggar",         0.9,  0.25, 0.23, True,  "cont_mag",       135, 100, 170, "Sahara swell, slow African plate"),
    ("Iceland",        1.4,  1.52, 4.07, False, "on_ridge",        12,   5,  25, "Calibration swell; Mid-Atlantic Ridge, slow spreading"),
    ("Juan Fernandez", 1.6,  0.20, 1.15, False, "ocean_int",       60,  40,  80, "Nazca plate, composite w/ San Felix"),
    ("Kerguelen",      0.5,  0.73, 1.12, False, "ocean_old",       85,  65, 110, "Slow Antarctic plate, large oceanic plateau"),
    ("Lord Howe",      0.9,  0.00, None, False, "ocean_old",       95,  75, 115, "NS in Hoggard 2020; Tasman Sea"),
    ("Louisville",     0.9,  0.60, 0.19, False, "ocean_old",       90,  75, 105, "Old fast Pacific (~75 Myr)"),
    ("Macdonald",      3.3,  1.18, 0.63, False, "ocean_young",     55,  35,  75, "South Pacific Superswell region (young/BLL)"),
    ("Marie Byrd",     None, None, 1.19, True,  "cont_mag",       100,  70, 135, "West Antarctic rift"),
    ("Marion",         None, 0.01, 1.16, False, "near_ridge",      35,  15,  55, "Near SW Indian Ridge, composite w/ Crozet"),
    ("Marquesas",      3.3,  0.55, 0.88, False, "ocean_young",     65,  45,  85, "South Pacific Superswell"),
    ("Meteor",         0.5,  0.03, 0.37, False, "near_ridge",      55,  35,  80, "South Atlantic, composite w/ Bouvet"),
    ("Pitcairn",       3.3,  0.45, 0.29, False, "ocean_young",     45,  25,  65, "South Pacific Superswell (young seafloor)"),
    ("Raton",          None, 0.26, 1.21, True,  "cont_mag",       105,  75, 140, "Western US / Great Plains margin"),
    ("Reunion",        1.9,  0.07, 2.02, False, "ocean_old",       85,  70, 105, "Slow Indian/African plate (~65 Myr)"),
    ("Samoa",          1.6,  1.20, 2.23, False, "ocean_old",      100,  85, 115, "Old fast Pacific (>100 Myr)"),
    ("San Felix",      1.6,  0.27, 1.15, False, "ocean_young",     55,  35,  75, "Nazca plate, composite w/ Juan Fernandez"),
    ("Soccorro",       None, 0.05, 0.37, False, "near_ridge",      25,  10,  45, "Near East Pacific Rise"),
    ("St Helena",      0.5,  0.03, 0.36, False, "ocean_int",       65,  45,  85, "Slow Atlantic, composite w/ Ascension"),
    ("St Paul",        None, 0.02, None, False, "near_ridge",      20,   8,  40, "NS in Hoggard 2020; SE Indian Ridge"),
    ("Tahiti",         3.3,  1.86, 1.49, False, "ocean_int",       75,  60,  90, "Society, South Pacific Superswell"),
    ("Tasmantid",      0.9,  0.06, None, False, "ocean_old",       95,  75, 115, "NS in Hoggard 2020; Tasman Sea"),
    ("Tibesti",        None, 0.35, 0.19, True,  "cont_mag",       130, 100, 165, "Sahara swell, slow African plate"),
    ("Trindade",       0.5,  0.11, 1.52, False, "ocean_old",       95,  80, 115, "Old slow South Atlantic"),
    ("Tristan",        1.7,  0.27, 0.43, False, "near_ridge",      45,  25,  65, "Near Mid-Atlantic Ridge, composite w/ Discovery"),
    ("Yellowstone",    1.5,  0.00, 1.21, True,  "cont_mag",        95,  65, 130, "North American Basin & Range / Snake River Plain"),
    # 5 amagmatic African swells (Hoggard 2020 Table 2)
    ("Angola",         None, None, 1.58, True,  "cont_amagmatic", 145, 110, 190, "Amagmatic African swell (continental)"),
    ("Atlas",          None, None, 0.75, True,  "cont_amagmatic", 130,  95, 170, "Amagmatic African swell (continental)"),
    ("Fouta Djallon",  None, None, 1.00, True,  "cont_amagmatic", 160, 120, 210, "Amagmatic African swell (West African margin/craton)"),
    ("Namibia",        None, None, 1.00, True,  "cont_amagmatic", 145, 110, 190, "Amagmatic African swell (continental)"),
    ("South Africa",   None, None, 1.83, True,  "cont_amagmatic", 175, 130, 230, "Amagmatic African swell (Kaapvaal/southern Africa)"),
]

# Exact rows from King & Adam (2014) Table 3 (PEPI 235, 66-83, p. 21):
# name -> (W_geom_km, E_geom_m, B_geom, B_mfil_area, B_mfil_vol)
KA2014_TABLE3 = {
    "Afar":           (1000.0,  869.11, 1.11, 2.18, 2.14),
    "Ascension":      ( 100.0,  487.72, 0.11, 0.09, 0.11),
    "East Australia": ( 160.0,   84.23, 0.08, 0.39, 0.55),
    "Azores":         (1000.0,  823.40, 0.85, 0.48, 0.38),
    "Baja":           (  80.0,  320.89, 0.13, 0.13, 0.01),
    "Balleny":        ( 300.0,  825.57, 0.19, 0.11, 0.04),
    "Bermuda":        ( 900.0,  414.86, 0.66, 0.49, 0.11),
    "Bouvet":         ( 200.0,  435.64, 0.06, 0.01, 0.06),
    "Bowie":          ( 135.0,  410.41, 0.07, 0.02, 0.05),
    "Cameroon":       ( 475.0, 1067.50, 0.37, 0.00, 0.00),
    "Canary":         ( 370.0, 1507.62, 0.57, 0.13, 0.29),
    "Cape Verde":     ( 875.0, 1223.55, 1.05, 0.06, 0.32),
    "Caroline":       ( 200.0,  779.56, 0.86, 0.32, 0.85),
    "Comores":        ( 270.0, 1091.34, 0.18, 0.11, 0.07),
    "Crozet":         ( 750.0, 1755.76, 0.40, 0.33, 0.25),
    "Discovery":      ( 675.0,  661.96, 0.16, 0.17, 0.04),
    "Easter":         ( 625.0,  590.87, 0.56, 0.43, 0.70),
    "Eifel":          ( 310.0,  300.00, 0.12, 0.04, 0.01),
    "Fernando":       ( 725.0,  584.53, 0.96, 1.00, 0.51),
    "Galapagos":      ( 855.0,  636.18, 0.54, 0.71, 0.33),
    "Great Meteor":   ( 395.0, 1072.56, 0.44, 0.33, 0.18),
    "Hawaii":         (1200.0,  795.51, 4.66, 7.10, 4.90),
    "Hoggar":         ( 650.0,  434.62, 0.39, 0.62, 0.25),
    "Iceland":        ( 700.0, 1575.65, 1.40, 1.61, 1.52),
    "Juan Fernandez": ( 250.0,  473.53, 0.19, 0.04, 0.20),
    "Kerguelen":      ( 950.0, 2050.69, 0.28, 0.24, 0.73),
    "Lord Howe":      ( 175.0, 1119.86, 0.71, 0.00, 0.00),
    "Louisville":     ( 375.0,  357.19, 0.63, 0.38, 0.60),
    "Macdonald":      ( 575.0, 1099.69, 3.45, 3.33, 1.18),
    "Marion":         ( 175.0,  302.27, 0.02, 0.07, 0.01),
    "Marquesas":      ( 515.0,  693.39, 1.96, 1.75, 0.55),
    "Meteor":         (   0.0,    0.00, 0.00, 0.02, 0.03),
    "Pitcairn":       ( 770.0,  471.66, 2.01, 0.55, 0.45),
    "Raton":          ( 325.0,  741.05, 0.51, 0.15, 0.26),
    "Reunion":        ( 395.0,  261.92, 0.06, 0.08, 0.07),
    "Samoa":          ( 375.0, 1242.78, 2.56, 0.38, 1.20),
    "San Felix":      ( 250.0,  428.48, 0.16, 0.18, 0.27),
    "Soccorro":       ( 200.0,  286.40, 0.22, 0.04, 0.05),
    "St Helena":      ( 650.0,  313.72, 0.13, 0.23, 0.03),
    "St Paul":        ( 495.0,  741.30, 0.07, 0.09, 0.02),
    "Tahiti":         ( 315.0, 1030.01, 1.79, 2.72, 1.86),
    "Tasmantid":      ( 200.0,  245.07, 0.19, 0.03, 0.06),
    "Tibesti":        ( 495.0,  707.08, 0.47, 0.51, 0.35),
    "Trindade":       ( 325.0,  284.43, 0.20, 0.01, 0.11),
    "Tristan":        ( 805.0,  571.14, 0.21, 0.35, 0.27),
    "Yellowstone":    ( 525.0,  519.37, 0.49, 0.00, 0.00),
}

# KA2014 Table 4 explicit HS3-Nuvel1a plate velocity check (mm/yr)
KA2014_TABLE4_HS3 = {
    "Afar": 17.67, "Bouvet": 15.49, "Cape Verde": 21.06, "Crozet": 6.46,
    "Hawaii": 104.3, "Kerguelen": 1.65, "Reunion": 13.10, "St Helena": 13.45, "San Felix": 31.91,
}


def main():
    out_rows = []
    tot_sleep = 0.0
    tot_kavol = 0.0
    tot_hog = 0.0
    for row in HOGGARD_TABLE2:
        name, qb_sl, qb_kv, qb_hog, is_cont, sclass, hL, hL_lo, hL_hi, note = row
        if qb_sl is not None:
            tot_sleep += qb_sl
        if qb_kv is not None:
            tot_kavol += qb_kv
        if qb_hog is not None and sclass != "cont_amagmatic":
            tot_hog += qb_hog

        rho_i = 0.0 if is_cont else RHO_W
        V_hog_1e6km3 = (qb_hog * 1e3 * 45.0 * MYR / (RHO_A - rho_i)) / 1e15 if qb_hog is not None else None

        ka_key = "Marquesas" if name == "Marqueses" else name
        ka = KA2014_TABLE3.get(ka_key)
        if ka is not None:
            W_km, E_m, B_geom, B_ma, B_mv = ka
            # Cross-check Hoggard col b vs KA2014 col B_mfil_vol
            if qb_kv is not None and abs(qb_kv - B_mv) > 0.011:
                raise ValueError(f"Mismatch for {name}: Hoggard={qb_kv} vs KA2014={B_mv}")
            # Implied HS3 plate velocity from KA2014 Eq. (4) (note: KA2014 uses rho_m=3300 on land, 3300-1000=2300 at sea)
            drho_ka = RHO_M if is_cont else (RHO_M - RHO_W)
            A_ka = (2.0 / math.pi) * (W_km * 1e3) * E_m
            U_impl_mmyr = (B_geom * 1e3 / (drho_ka * A_ka)) * YR * 1e3 if (A_ka > 0 and B_geom > 0) else None
            # Effective along-track time tau_track_obs = V_hog / (A_ka * U_impl * (RHO_A - rho_i) / drho_ka) = (V_hog * (RHO_A-rho_i)) / B_geom
            # Equals 45 Myr * (QB_hog / B_geom)!
            tau_implied_ka_myr = 45.0 * (qb_hog / B_geom) if (qb_hog is not None and B_geom > 0) else None
        else:
            W_km = E_m = B_geom = B_ma = B_mv = U_impl_mmyr = tau_implied_ka_myr = None

        U_t4 = KA2014_TABLE4_HS3.get(name)
        out_rows.append({
            "name": name,
            "is_continental": int(is_cont),
            "swell_class": sclass,
            "hL_est_km": hL,
            "hL_lo_km": hL_lo,
            "hL_hi_km": hL_hi,
            "QB_sleep1990_mgs": "" if qb_sl is None else qb_sl,
            "QB_ka2014_geom_mgs": "" if B_geom is None else B_geom,
            "QB_ka2014_mfil_vol_mgs": "" if qb_kv is None else qb_kv,
            "QB_hoggard2020_mgs": "" if qb_hog is None else qb_hog,
            "V_hoggard_1e6km3": "" if V_hog_1e6km3 is None else round(V_hog_1e6km3, 4),
            "W_ka_km": "" if W_km is None else W_km,
            "E_ka_m": "" if E_m is None else E_m,
            "U_impl_hs3_mmyr": "" if U_impl_mmyr is None else round(U_impl_mmyr, 2),
            "U_ka_table4_hs3_mmyr": "" if U_t4 is None else U_t4,
            "tau_vs_ka_geom_myr": "" if tau_implied_ka_myr is None else round(tau_implied_ka_myr, 2),
            "note": note,
        })

    # Verify Table 2 sums match Hoggard 2020 exactly!
    print(f"Table 2 totals check: Sleep={tot_sleep:.1f} (ref 54.9), KA_vol={tot_kavol:.2f} (ref 22.09), Hoggard={tot_hog:.2f} (ref 46.18)")
    print("HS3 velocity cross-check (KA2014 Eq. 4 implied vs Table 4 published):")
    for r in out_rows:
        if r["U_ka_table4_hs3_mmyr"] != "" and r["U_impl_hs3_mmyr"] != "":
            ui, ut = r["U_impl_hs3_mmyr"], r["U_ka_table4_hs3_mmyr"]
            print(f"  {r['name']:<12s}: implied={ui:6.2f} vs Table4={ut:6.2f} mm/yr (ratio={ui/ut:.3f})")

    ap = argparse.ArgumentParser()
    default_out = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
    ap.add_argument("--outdir", default=default_out)
    args = ap.parse_args()
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "swells_catalog.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {len(out_rows)} swells to {path}")


if __name__ == "__main__":
    main()
