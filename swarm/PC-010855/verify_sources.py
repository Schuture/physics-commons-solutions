#!/usr/bin/env python3
"""Optional checks against public structure files. No model evaluations.

Usage: python3 verify_sources.py DATA_DIR [--download] [--case-only | --all]
DATA_DIR should contain cod/ and refdata/. Downloads are opt-in and only
missing files are fetched. The default checks cover the input geometry of
the original 140 reference/control pairs, all 680 proxy energy gaps and the
gallic acid monohydrate comparison. --case-only checks just the latter.
--all additionally evaluates the remaining input pairs and all 680 pairs
of DFT structures. For this option a local refdata checkout is recommended.
"""
import argparse
import csv
import json
import math
import os
from collections import Counter
from functools import lru_cache
from pathlib import Path
from urllib.request import Request, urlopen

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"

from decision_rules import PROXY, REF140, dft_label, geometric_match

HERE = Path(__file__).resolve().parent
COMMIT = "f9a37926e37271ed764af6e65082b5970968edd1"
REF_URL = "https://raw.githubusercontent.com/aoterodelaroza/refdata/" + COMMIT + "/"
COD_URLS = ("https://www.crystallography.net/cod/", "https://crystallography.net/cod/")
GALLIC = "E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt"
XI_DAY3 = "E_bt_xi_xi-day-3_vs_xi-expt"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def get_file(root, relative, download):
    # Only access files within the given data directory.
    path = root / relative
    require(path.resolve().is_relative_to(root.resolve()), f"Unexpected path {path}")
    if path.is_file():
        return path
    if not download:
        raise FileNotFoundError(f"Missing {path}. Supply the data or use --download.")
    if relative.startswith("cod/") and path.stem.isdecimal() and path.suffix == ".cif":
        urls = [u + path.name for u in COD_URLS]
    elif relative.startswith("refdata/"):
        urls = [REF_URL + relative.removeprefix("refdata/")]
    else:
        raise ValueError(f"Unexpected source {relative}")
    path.parent.mkdir(parents=True, exist_ok=True)
    for url in urls * 2:
        try:
            req = Request(url, headers={"User-Agent": "PC-010855-source-check/1.0"})
            with urlopen(req, timeout=30) as response:
                data = response.read()
            if not data or b"<html" in data[:512].lower():
                raise ValueError(f"Unexpected response from {url}")
            path.write_bytes(data)
            return path
        except (OSError, ValueError) as err:
            reason = str(err)
    raise RuntimeError(f"Unable to read {relative} ({reason})")


def din(path):
    """Read reference differences in kcal/mol and convert to kJ/mol."""
    lines = [x.strip() for x in path.read_text(encoding="utf-8").splitlines()
             if x.strip() and not x.lstrip().startswith("#")]
    require(len(lines) % 6 == 0, f"Unexpected block size in {path}")
    for i in range(0, len(lines), 6):
        ca, a, cb, b, end, value = lines[i:i+6]
        require(end == "0", f"Malformed DIN block in {path}")
        yield a, b, float(value.split()[0]) * 4.184, float(ca), float(cb)


def check_gaps(pairs, get):
    groups = {}
    n = 0
    for p in pairs:
        if p["tier"] not in PROXY:
            continue
        mol = p["compound"].removeprefix("bt_")
        if mol not in groups:
            file = get(f"refdata/10_din/polymorph_{mol}.din")
            blocks = list(din(file))
            require(len({b for _, b, *_ in blocks}) == 1, f"Mixed references in {file}")
            if mol == "xxi":
                # The two 84-atom cells in the case study contain four
                # hydrate formula units each. Check the table's weighting.
                weights = [(ca, cb) for a, b, _, ca, cb in blocks
                           if (a, b) == ("xxi-vaneijck-1", "xxi-expt")]
                require(weights == [(0.25, -0.25)], "Unexpected hydrate normalization")
            ref = {a: e for a, b, e, *_ in blocks}
            ref.setdefault(blocks[0][1], 0.0)
            groups[mol] = ref
        a, b = [Path(p[k]).stem for k in ("path_a", "path_b")]
        # Deliberately require both names to be present. No fallback energy.
        gap = abs(groups[mol][a] - groups[mol][b])
        require(abs(gap - p["dE_dft_kj"]) < 1e-9, f"Energy mismatch {p['id']}")
        n += 1
    print(f"DFT proxy gaps matched {n}. Energy tables checked {len(groups)}.")


def check_cod_entries(get, structure):
    from gemmi import cif
    with (HERE / "cod_sources.csv").open(encoding="utf-8") as f:
        index = {row["cod_id"]: row for row in csv.DictReader(f)}
    for cid, row in index.items():
        name = f"cod/{cid}.cif"
        block = cif.read_file(str(get(name)))[0]
        doi = block.find_value("_journal_paper_doi")
        s = structure(name)
        require(block.name == cid, f"COD accession mismatch {cid}")
        require(s["temperature"] == float(row["temperature_K"]), f"Temperature mismatch {cid}")
        require(s["spacegroup"] == row["space_group"], f"Space-group mismatch {cid}")
        require(("https://doi.org/" + doi if doi else "") == row["source_doi_url"],
                f"Publication mismatch {cid}")
    print(f"Matched {len(index)} COD file identifiers, temperatures, space groups and DOI fields.")


def comparison(a, b):
    """Compute the five input descriptors used for R0 and the hard subsets."""
    from geom_metrics import compack_overlay, vc_pwdf
    overlay = compack_overlay(a, b, n_cluster=20)
    powder = vc_pwdf(a, b, allow_supercell=True)
    # If molecule counts differ the ordinary search has no cell transformations.
    # Otherwise the supercell-enabled search is identical to the ordinary one.
    ordinary = powder["vc_pwdf"] if a["Z"] == b["Z"] else 1.0 - powder["pxs_raw"]
    return {"n_match": overlay["n_match"], "rmsd_20": overlay["rmsd_20"],
            "pxs_raw": powder["pxs_raw"], "vc_pwdf": ordinary,
            "vc_pwdf_super": powder["vc_pwdf"]}


def check_components(p, a, b):
    """Check composition and the scaling of the archived per-atom energies."""
    ca, cb = Counter(a["species"]), Counter(b["species"])
    na, nb = sum(ca.values()), sum(cb.values())
    require(all(ca[k] * nb == cb[k] * na for k in ca.keys() | cb.keys()),
            f"Composition differs in {p['id']}")
    require((a["Z"], b["Z"]) == (p["Z_a"], p["Z_b"]), f"Molecule counts differ in {p['id']}")
    energy = p["energy"]
    per_atom = abs(energy["e_a_atom_kj"] - energy["e_b_atom_kj"])
    gap = per_atom * (na / a["Z"] + nb / b["Z"]) / 2
    require(abs(per_atom - energy["dE_atom_kj"]) < 1e-9
            and abs(gap - energy["dE_lat_kj"]) < 1e-9, f"Gap scaling differs in {p['id']}")


def check_dft_pair(p, names, structure):
    """Reconstruct DFT descriptors independently of the MACE endpoints."""
    files = [x.replace("/expt/", "/b86bpbe-xdm/").replace(".cif", ".scf.in") for x in names]
    # Comparison order reproducing the archived DFT descriptors. Tier F
    # and the multicomponent E rechecks use the stored input order.
    if p["tier"] == "csp_vs_expt" and p["compound"] not in ("bt_xix", "bt_xxi"):
        files.reverse()
    a, b = map(structure, files)
    d = comparison(a, b)
    label = dft_label(p["tier"], d["n_match"], d["rmsd_20"],
                      d["vc_pwdf_super"], p["dE_dft_kj"])
    require(label == p["label"], f"Default DFT label mismatch {p['id']}")
    source = p["dft_check"]
    if p["id"] == XI_DAY3:
        # Keep the default decision above. Test separately why the archived
        # partial overlay differs from the current formula-set rejection.
        from geom_metrics import compack_overlay
        require(d["n_match"] == 0 and {m["formula"] for m in a["mols"]}
                != {m["formula"] for m in b["mols"]}, "Expected different component formulas")
        diag = compack_overlay(a, b, check_formula_sets=False)
        print(f"{p['id']} DFT overlay: default 0 matches (component formulas differ), "
              f"without formula check {diag['n_match']} matches, RMSD {diag['rmsd_20']:.6f}.")
        d = {**d, "n_match": diag["n_match"], "rmsd_20": diag["rmsd_20"]}
    for key, orig in (("n_match", "nm"), ("rmsd_20", "rmsd"), ("vc_pwdf_super", "vc")):
        require(abs(d[key] - source[orig]) < 1e-7,
                f"{p['id']} DFT {key} differs: {d[key]} vs {source[orig]}")
    label = dft_label(p["tier"], d["n_match"], d["rmsd_20"],
                      d["vc_pwdf_super"], p["dE_dft_kj"])
    require(label == p["label"], f"Reconstructed DFT label mismatch {p['id']}")


def check_inputs(pairs, get, structure, all_pairs):
    pv = {(a, b): e for a, b, e, *_ in din(get("refdata/10_din/pv18.din"))}
    checked = split = merge = proxies = 0
    for p in pairs:
        if not all_pairs and p["tier"] not in REF140:
            continue
        names = [p[k].removeprefix("work/PC-010855/") for k in ("path_a", "path_b")]
        if p["tier"].startswith("pv18"):
            refs = tuple(Path(x).parent.name for x in names)
            require(abs(pv[refs] - p["dE_dft_kj"]) < 1e-9, f"PV18 mismatch {refs}")
        a, b = map(structure, names)
        check_components(p, a, b)
        g = comparison(a, b)
        for key in ("n_match", "rmsd_20", "pxs_raw", "vc_pwdf", "vc_pwdf_super"):
            require(math.isclose(g[key], p["geom"][key], rel_tol=0, abs_tol=1e-7),
                    f"{p['id']} {key} differs: {g[key]} vs {p['geom'][key]}")
        pred = geometric_match(g)
        require(pred == geometric_match(p["geom"]), f"R0 mismatch {p['id']}")
        split += int(p["label"] == 1 and not pred)
        merge += int(p["label"] == 0 and pred)
        checked += 1
        if all_pairs and p["tier"] in PROXY:
            check_dft_pair(p, names, structure)
            proxies += 1
        if checked % 100 == 0:
            print(f"Checked {checked} input pairs and {proxies} DFT comparisons", flush=True)
    print(f"Recomputed input descriptors and checked gap scaling on {checked} pairs. "
          f"R0 splits {split}, merges {merge}.")
    if all_pairs:
        print(f"Recomputed DFT comparisons and labels on {proxies} proxy pairs.")


def check_gallic(p, structure, compute):
    from gemmi import cif
    print("Gallic acid monohydrate (input order in the posted data, then reversed)")
    for stage in ("input", "DFT"):
        names = [p[key].removeprefix("work/PC-010855/") for key in ("path_a", "path_b")]
        if stage == "DFT":
            names = [x.replace("/expt/", "/b86bpbe-xdm/").replace(".cif", ".scf.in")
                     for x in names]
        a, b = map(structure, names)
        if stage == "input":
            check_components(p, a, b)
        for s in (a, b):
            require(Counter(s["species"]) == {"C": 28, "H": 32, "O": 24}
                    and s["Z"] == 8, "Unexpected gallic acid monohydrate cell")
            if stage == "input":
                block = cif.read_file(s["path"])[0]
                require(int(block.find_value("_cell_formula_units_Z")) == 4,
                        "Unexpected number of hydrate formula units")
        target = (p["geom"]["n_match"], p["geom"]["rmsd_20"], p["geom"]["vc_pwdf_super"])
        if stage == "DFT":
            d = p["dft_check"]
            target = (d["nm"], d["rmsd"], d["vc"])
        for order, (left, right) in enumerate(((a, b), (b, a))):
            g = compute(left, right)
            args = (g["n_match"], g["rmsd_20"], g["vc_pwdf_super"])
            if order == 0:
                require(all(abs(x - y) < 1e-7 for x, y in zip(args, target)),
                        f"{stage} differs from recorded values")
            print(f"{stage:5} {Path(left['path']).name:24} first    "
                  f"n={args[0]}, r={args[1]:.6f}, v_s={args[2]:.6f}")
            if stage == "input":
                require(args[0] == 20 and args[1] < 0.5 and args[2] >= 0.05, "Unexpected R0 inputs")
            else:
                require(dft_label(p["tier"], *args, 0.0) == 1, "DFT geometry failed")
                require(dft_label(p["tier"], *args, p["dE_dft_kj"]) == 0, "Unexpected DFT label")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data_dir", type=Path)
    ap.add_argument("--download", action="store_true")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--case-only", action="store_true")
    group.add_argument("--all", action="store_true")
    args = ap.parse_args()
    from geom_metrics import parse_structure, compute_all_geom

    def get(name):
        return get_file(args.data_dir, name, args.download)

    @lru_cache(maxsize=1024)
    def structure(name):
        return parse_structure(str(get(name)))

    pairs = json.loads((HERE / "benchmark_postgeom_fixed.json").read_text(encoding="utf-8"))["pairs"]
    case = next(p for p in pairs if p["id"] == GALLIC)
    check_gaps([case] if args.case_only else pairs, get)
    check_gallic(case, structure, compute_all_geom)
    if not args.case_only:
        check_cod_entries(get, structure)
        check_inputs(pairs, get, structure, args.all)


if __name__ == "__main__":
    main()
