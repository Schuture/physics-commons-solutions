"""Generate the worbe2 (36x36x8, physical-only) cGENIE namelist template from definition.xml."""
from __future__ import annotations

import argparse
import xml.etree.ElementTree as ET
from pathlib import Path


VAR_DEFAULTS = {
    "RUNTIME_ROOT": ".",
    "RUNTIME_OUTDIR": ".",
    "OUTROOT": ".",
    "CODEDIR": ".",
    "EXPID": "worbe2",
    "DATE": "2026",
}

OVERRIDES = {
    "data_genie": {
        "koverall_total": "480",
        "dt_write": "480",
        "kocn_loop": "5",
        "ksic_loop": "5",
        "klnd_loop": "5",
        "genie_timestep": "65745.0",
        "fname_topo": '"worbe2"',
        "fname_restart_main": '"./main/rst"',
        "fname_fluxrestart": '"./main/rst.flux"',
        "lrestart_genie": ".FALSE.",
    },
    "data_GOLD": {
        "indir_name": '"./inp_gold/"',
        "outdir_name": '"./goldstein/"',
        "rstdir_name": '"./restart_in/goldstein/"',
        "world": '"worbe2"',
        "temp0": "0.0",
        "temp1": "0.0",
        "rel": "0.9000000",
        "scf": "1.931692",
        "diff(1)": "4488.812",
        "diff(2)": "2.7242320E-05",
        "adrag": "2.939598",
        "dosc": ".false.",
        "nyear": "96",
        "ans": '"n"',
        "lin": '"rst.1"',
        "lout": '"rst"',
        "netout": '"n"',
        "ascout": '"y"',
        "debug_loop": ".true.",
        "tdatafile": '"worbe2_temp.dat"',
        "sdatafile": '"worbe2_sal.dat"',
    },
    "data_EMBM": {
        "indir_name": '"./inp_embm/"',
        "outdir_name": '"./embm/"',
        "rstdir_name": '"./restart_in/embm/"',
        "world": '"worbe2"',
        "scf": "1.931692",
        "diffamp(1)": "4667550.0",
        "diffamp(2)": "1097107.0",
        "diffwid": "1.083292",
        "difflin": "6.3252553E-02",
        "betaz(1)": "0.1121861",
        "betam(1)": "0.0000000E+00",
        "betaz(2)": "0.2269510",
        "betam(2)": "0.2269510",
        "extra1a": "-2.1228021E-02",
        "extra1b": "0.1202921",
        "extra1c": "0.1273681",
        "dosc": ".false.",
        "nyear": "96",
        "ndta": "5",
        "ans": '"n"',
        "lin": '"rst.1"',
        "lout": '"rst"',
        "netout": '"n"',
        "ascout": '"y"',
        "atchem_radfor": '"n"',
        "useforc": ".false.",
        "debug_loop": ".true.",
    },
    "data_goldSIC": {
        "indir_name": '"./inp_sic/"',
        "outdir_name": '"./goldsteinseaice/"',
        "rstdir_name": '"./restart_in/goldsteinseaice/"',
        "world": '"worbe2"',
        "diffsic": "6200.000",
        "dosc": ".false.",
        "nyear": "96",
        "ans": '"n"',
        "lin": '"rst.1"',
        "lout": '"rst"',
        "netout": '"n"',
        "ascout": '"y"',
        "debug_loop": ".true.",
    },
    "data_GEM": {},
}

GENIE_FLAGS = [
    ("flag_ebatmos", ".TRUE."),
    ("flag_plasimatmos", ".FALSE."),
    ("flag_goldsteinocean", ".TRUE."),
    ("flag_goldsteinseaice", ".TRUE."),
    ("flag_ents", ".FALSE."),
    ("flag_biogem", ".FALSE."),
    ("flag_atchem", ".FALSE."),
    ("flag_sedgem", ".FALSE."),
    ("flag_rokgem", ".FALSE."),
    ("flag_ecogem", ".FALSE."),
    ("flag_goldlite", ".FALSE."),
    ("flag_ocnlite", ".FALSE."),
    ("flag_gemlite", ".FALSE."),
]


def render_val(val_el: ET.Element) -> str:
    dtype = val_el.attrib.get("datatype", "")
    parts = []
    if val_el.text:
        parts.append(val_el.text.strip())
    for ch in val_el:
        if ch.tag == "varref":
            vname = (ch.text or "").strip()
            parts.append(VAR_DEFAULTS.get(vname, "."))
        elif ch.tag == "sep":
            parts.append("/")
        if ch.tail:
            parts.append(ch.tail.strip())
    s = "".join(parts).strip()
    return f'"{s}"' if dtype == "string" else s


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cgenie-root", type=Path, default=Path(".tmp/cgenie/cgenie.muffin"))
    ap.add_argument("--out-dir", type=Path, default=Path(".tmp/cgenie/template_worbe2"))
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    root = ET.parse(args.cgenie_root / "genie-main/src/xml-config/xml/definition.xml").getroot()
    params_root = root.find("parameters")
    assert params_root is not None
    for child in params_root:
        cname = child.attrib.get("name", child.tag)
        if cname not in ("control", "goldstein", "embm", "goldsteinseaice"):
            continue
        for fel in child.findall("file"):
            fname = fel.attrib["name"]
            if fname not in OVERRIDES:
                continue
            ov = OVERRIDES[fname]
            lines = []
            for nml in fel.findall("namelist"):
                nml_name = nml.attrib["name"].upper()
                lines.append(f"&{nml_name}")
                entries = []
                if fname == "data_genie":
                    for fk, fv in GENIE_FLAGS:
                        entries.append(f" {fk}={fv}")
                for el in nml:
                    if el.tag == "param":
                        pname = el.attrib["name"]
                        entries.append(f" {pname}={ov.get(pname, render_val(el.find('value')))}")
                    elif el.tag == "paramArray":
                        aname = el.attrib["name"]
                        for pel in el.findall("param"):
                            idx = pel.attrib.get("index", "")
                            pname = f"{aname}({idx})" if idx else pel.attrib.get("name", aname)
                            entries.append(f" {pname}={ov.get(pname, render_val(pel.find('value')))}")
                lines.append(",\n".join(entries))
                lines.append("&END\n")
            (args.out_dir / fname).write_text("\n".join(lines))
    print(f"Wrote worbe2 templates to {args.out_dir}")


if __name__ == "__main__":
    main()
