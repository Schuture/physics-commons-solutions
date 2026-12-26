#!/usr/bin/env python3
"""Optional reconstruction of nr_samples.npz from pinned SXS v3 records.

The small archive contains derived (2,0) news and curvature series only.
Run with --fetch for the public raw files. The main analyses are offline.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_tails import align_remnant_frame, compute_news
from download_data import DATA_DIR, verify_files
from rpdmb_reader import load_rpdmb

HERE = Path(__file__).resolve().parent
SXS = DATA_DIR / "sxs"
HEAD_ON = {"3994", "3991", "3997", "3998", "3873"}


def extract(sid, lev, extra, arrays):
    """Retain common native epochs. Differentiate before trimming."""
    key = f"{sid}_Lev{lev}"
    cat = json.loads((SXS / f"{key}_metadata.json").read_text())
    sidecar = json.loads((SXS / f"{key}_Strain_N2.json").read_text())["modifications"]
    radii = sidecar.get("extrapolate", {}).get("CoordRadii", [])
    m1, m2 = cat["reference_mass1"], cat["reference_mass2"]
    mf = cat["remnant_mass"]
    t_ch = cat["common_horizon_time"]
    times = None
    groups = {"N2": None}
    if extra:
        groups.update(N3="/Strain_N3.dir", N4="/Strain_N4.dir")
        if lev == 3:
            groups.update(P4_N2="/Psi4_N2.dir", P4_N3="/Psi4_N3.dir", P4_N4="/Psi4_N4.dir")
        if sid == "3994" and lev == 3:
            groups.update(outer="/Strain_Outer.dir")
    peaks = {}
    for label, group in groups.items():
        file = "ExtraWaveforms" if group else "Strain_N2"
        w = load_rpdmb(SXS / f"{key}_{file}.h5", group=group, from_ell=2, through_ell=2)
        t = w["t"]
        expected_type = "psi4" if label.startswith("P4") else "h"
        if w["data_type"] != expected_type or w["spin_weight"] != -2:
            raise ValueError(f"Unexpected waveform metadata for {key} {label}")
        if w["modes"] != [(2, m) for m in range(-2, 3)] or np.any(np.diff(t) <= 0):
            raise ValueError(f"Unexpected modes or times for {key} {label}")
        if group:
            coords = w["json_data"].get("modifications", {}).get("extrapolate", {}).get("CoordRadii", [])
            if coords != radii:
                raise ValueError(f"{key} {label} uses different extraction radii")
        modes, frame = align_remnant_frame(w, cat, is_headon=sid in HEAD_ON)
        if label.startswith("P4"):
            values = modes[:, 2]
        else:
            news = compute_news(t, modes)
            norm = np.linalg.norm(news, axis=1)
            idx = np.flatnonzero((t > max(t[0] + 30, t_ch - 60)) & (t < t_ch + 80))
            ipk = idx[np.argmax(norm[idx])]
            peaks[label] = {"t_pk": float(t[ipk]), "N_pk": float(norm[ipk])}
            values = news[:, 2]
        if times is None:
            times = t
            u = (t - peaks["N2"]["t_pk"]) / mf
            keep = u >= -10
            arrays[f"{key}_u"] = u[keep]
            arrays[f"{key}_norm"] = norm[keep]
        if not np.array_equal(t, times):
            raise ValueError(f"Different time samples for {key} {label}")
        arrays[f"{key}_{label}"] = values[keep]
    return {
        "sid": sid, "lev": lev, "q": max(m1, m2) / min(m1, m2),
        "eta": m1 * m2 / (m1 + m2)**2, "Mf": mf, "frame": frame["frame_type"],
        "v_f": cat["remnant_velocity"], "v_f_mag": frame["v_f_mag"],
        "catalog_boost": sidecar.get("transform", {}).get("boost_velocity"),
        "catalog_add_memory": sidecar.get("add_memory"),
        "ref_eccentricity": cat.get("reference_eccentricity"),
        "initial_separation": cat["initial_separation"], "u_end": float(u[-1]),
        "peaks": peaks, "coordinate_radii": [int(r) for r in radii],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="download missing pinned files")
    parser.add_argument("--check", action="store_true", help="compare to delivered data instead of writing")
    args = parser.parse_args()
    sources = json.loads((HERE / "nr_sources.json").read_text())
    arrays, metadata = {}, {}
    for sid, info in sources.items():
        verify_files(sid, info, args.fetch)
        for lev in sorted({int(k.split(":")[0][3:]) for k in info["files"]}):
            key = f"{sid}_Lev{lev}"
            print("Extracting", key, flush=True)
            has_extra = f"Lev{lev}:ExtraWaveforms.h5" in info["files"]
            metadata[key] = extract(sid, lev, has_extra, arrays)
    for key, array in arrays.items():
        if not np.isfinite(array).all():
            raise ValueError(f"Non-finite values in {key}")
    output = HERE / "nr_samples.npz"
    meta = HERE / "nr_metadata.json"
    if args.check:
        with np.load(output, allow_pickle=False) as saved:
            assert arrays.keys() == set(saved.files)
            for key in arrays:
                np.testing.assert_allclose(arrays[key], saved[key], atol=5e-14, rtol=1e-9, err_msg=key)
        baseline = json.loads(meta.read_text())
        assert metadata.keys() == baseline.keys()
        for key, data in metadata.items():
            assert data.keys() == baseline[key].keys()
            for field, value in data.items():
                if field not in ("peaks", "q", "eta", "Mf", "u_end", "v_f_mag"):
                    assert value == baseline[key][field], (key, field)
            for field in ("q", "eta", "Mf", "u_end", "v_f_mag"):
                np.testing.assert_allclose(data[field], baseline[key][field], rtol=1e-12)
            assert data["peaks"].keys() == baseline[key]["peaks"].keys()
            for label in data["peaks"]:
                for field in ("N_pk", "t_pk"):
                    np.testing.assert_allclose(data["peaks"][label][field],
                                               baseline[key]["peaks"][label][field], rtol=1e-10)
        print("Verified raw-file checksums, peaks, radius lists and derived series.")
    else:
        np.savez_compressed(output, **arrays)
        meta.write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")
        print("Wrote", output.name, meta.name)


if __name__ == "__main__":
    main()
