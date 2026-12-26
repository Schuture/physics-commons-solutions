"""Build deduplicated GWOSC BBH summary catalogs for PC-014743:
  - O1_O4a:    GWTC-2.1-confident + GWTC-3-confident + GWTC-4.0 (with GW200210_092254 flagged)
  - GWTC5:     O1_O4a + GWTC-5.0 (primary catalog through O4b)
  - GWTC6_ext: GWTC5 + GWTC-6.0 (sensitivity extension)

Includes correlated (chirp_mass_source, mass_1_source, mass_2_source, chi_eff, redshift)
medians + asymmetric 90% credible intervals, and explicitly preserves events missing
chi_eff (marginalized in likelihood rather than dropped).
"""
from __future__ import annotations
import json
import os
import numpy as np

TMP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".tmp", "pc014743"))
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def parse_event(cn: str, cat_name: str, v: dict) -> dict | None:
    m1 = v.get("mass_1_source")
    m2 = v.get("mass_2_source")
    z = v.get("redshift")
    if m1 is None or m2 is None or z is None:
        return None
    mc = v.get("chirp_mass_source")
    chi = v.get("chi_eff")
    far = v.get("far")
    pa = v.get("p_astro")
    # Convert 90% CI asymmetric half-widths (lower is negative, upper is positive in GWOSC JSON)
    return {
        "name": cn,
        "catalog": cat_name,
        "gps": v.get("GPS"),
        "far": float(far) if far is not None else None,
        "p_astro": float(pa) if pa is not None else None,
        "snr": float(v["network_matched_filter_snr"]) if v.get("network_matched_filter_snr") is not None else None,
        "m1": float(m1), "m1_lo": float(v.get("mass_1_source_lower") or 0.0), "m1_hi": float(v.get("mass_1_source_upper") or 0.0),
        "m2": float(m2), "m2_lo": float(v.get("mass_2_source_lower") or 0.0), "m2_hi": float(v.get("mass_2_source_upper") or 0.0),
        "mc": float(mc) if mc is not None else None,
        "mc_lo": float(v.get("chirp_mass_source_lower") or 0.0), "mc_hi": float(v.get("chirp_mass_source_upper") or 0.0),
        "chi": float(chi) if chi is not None else None,
        "chi_lo": float(v.get("chi_eff_lower") or 0.0), "chi_hi": float(v.get("chi_eff_upper") or 0.0),
        "z": float(z), "z_lo": float(v.get("redshift_lower") or 0.0), "z_hi": float(v.get("redshift_upper") or 0.0),
        "m_final": float(v["final_mass_source"]) if v.get("final_mass_source") is not None else None,
    }


def main():
    cat_order = ["GWTC-2.1-confident", "GWTC-3-confident", "GWTC-4.0", "GWTC-5.0", "GWTC-6.0"]
    raw_by_name = {}
    stats = {}
    for cname in cat_order:
        evs = json.load(open(os.path.join(TMP, f"{cname}.json")))["events"]
        n_new, n_upd = 0, 0
        for k, v in evs.items():
            cn = v.get("commonName") or k.split("-v")[0]
            if cn in raw_by_name:
                n_upd += 1
            else:
                n_new += 1
            parsed = parse_event(cn, cname, v)
            if parsed is not None:
                raw_by_name[cn] = parsed
        stats[cname] = {"raw_total": len(evs), "new": n_new, "overlap_updated": n_upd}

    # Verify O1/O2 events with far=None are confident GWTC-1 BBHs (m2 >= 3)
    o1o2_nofar = [e for e in raw_by_name.values() if e["far"] is None and e["m2"] >= 3.0]
    print(f"O1/O2 confident BBHs with far=None: {len(o1o2_nofar)} -> {[e['name'] for e in o1o2_nofar]}")

    def select_bbh(allowed_cats, require_far1=True, m2_min=3.0, include_gw200210=False):
        out = []
        for e in raw_by_name.values():
            if e["catalog"] not in allowed_cats:
                continue
            if include_gw200210 and e["name"] == "GW200210_092254":
                out.append(e)
                continue
            if e["m2"] < m2_min:
                continue
            if require_far1:
                # Keep O1/O2 GWTC-1 confident BBHs (far=None in GWTC-2.1 JSON)
                if e["far"] is not None and e["far"] >= 1.0:
                    continue
            out.append(e)
        out.sort(key=lambda x: x["gps"] or 0.0)
        return out

    # Also build an O1_O4a_all_lowm variant including GW200210_092254 and other low-mass (m2 >= 2.0, far<2) for 2605.15749 comparison
    o1o4a_cats = {"GWTC-2.1-confident", "GWTC-3-confident", "GWTC-4.0"}
    gwtc5_cats = o1o4a_cats | {"GWTC-5.0"}
    gwtc6_cats = gwtc5_cats | {"GWTC-6.0"}

    s_o1o4a = select_bbh(o1o4a_cats, True, 3.0, False)
    s_o1o4a_w200210 = select_bbh(o1o4a_cats, True, 3.0, True)
    s_o1o4a_m2 = select_bbh(o1o4a_cats, True, 2.0, True)
    s_gwtc5 = select_bbh(gwtc5_cats, True, 3.0, False)
    s_gwtc5_w200210 = select_bbh(gwtc5_cats, True, 3.0, True)
    s_gwtc6 = select_bbh(gwtc6_cats, True, 3.0, False)

    # Check GWTC-5.0 basic demographic summary (compare to 2605.27226 & 2607.01121)
    m1s = np.array([e["m1"] for e in s_gwtc5])
    qs = np.array([e["m2"] / e["m1"] for e in s_gwtc5])
    zs = np.array([e["z"] for e in s_gwtc5])
    chis = np.array([e["chi"] for e in s_gwtc5 if e["chi"] is not None])
    print(f"O1_O4a (FAR<1, m2>=3):     {len(s_o1o4a)} BBHs (w/ GW200210: {len(s_o1o4a_w200210)}, m2>=2+200210: {len(s_o1o4a_m2)})")
    print(f"GWTC5  (FAR<1, m2>=3):     {len(s_gwtc5)} BBHs (missing chi: {sum(e['chi'] is None for e in s_gwtc5)})")
    print(f"GWTC6  (FAR<1, m2>=3):     {len(s_gwtc6)} BBHs (missing chi: {sum(e['chi'] is None for e in s_gwtc6)})")
    print(f"GWTC5 medians: m1={np.median(m1s):.1f} [{m1s.min():.1f},{m1s.max():.1f}], q={np.median(qs):.2f}, z={np.median(zs):.2f} [max {zs.max():.2f}], chi_eff={np.median(chis):.3f} [{chis.min():.2f},{chis.max():.2f}]")
    # Also check high-mass events (m1 > 60 Msun) & low-mass events (m2 < 5 Msun)
    print(f"GWTC5 m1>60: {int(np.sum(m1s>60))}, m2<5: {int(np.sum(np.array([e['m2'] for e in s_gwtc5])<5))}, chi>0.4: {int(np.sum(chis>0.4))}, chi<-0.2: {int(np.sum(chis<-0.2))}")

    out = {
        "catalog_stats": stats,
        "O1_O4a": s_o1o4a,
        "O1_O4a_w200210": s_o1o4a_w200210,
        "O1_O4a_m2_w200210": s_o1o4a_m2,
        "GWTC5": s_gwtc5,
        "GWTC5_w200210": s_gwtc5_w200210,
        "GWTC6_ext": s_gwtc6,
    }
    with open(os.path.join(OUT_DIR, "catalog_dedup.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved work/PC-014743/catalog_dedup.json")


if __name__ == "__main__":
    main()
