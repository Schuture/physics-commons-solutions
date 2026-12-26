#!/usr/bin/env python3
"""Optional provenance check. Pass the unedited GHLP ancillary pentabox_basis2.txt.

This comparison is independent of the cut calculations. No network access.
See README.md for the source URLs.
"""
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
import json
import re
import sympy as sp

HERE = Path(__file__).resolve().parent
DIGEST = {
    "Atilde_W.txt": "62de2f5dc632c66bc8d3713289b1e17312e6d7e3b5ff3f1100db413922a8c82a",
    "two_loop_masters.m": "4eff05d81f0c7ddfc9f09bdc46b31dc1cf7bec74d07c9ec51fddf3eb6f4cdb79",
    "pentabox_basis2.txt": "a5a9529d8b1e5d9af72685261dd5b1238e656e7e3757f732ae193a7e91396841",
}
VARIABLES = sp.symbols("SQ v1 v2 v3 v4 v5 eps")
S,a,b,c,d,e,eps = VARIABLES
DELTA = (-a*b+a*e+b*c-c*d-d*e)**2+4*(a+b-d)*c*d*e
MODULUS = sp.Poly(S**2-DELTA, *VARIABLES, domain=sp.QQ)
LOCAL = {str(v):v for v in VARIABLES}


def checked_bytes(path, name):
    data = path.read_bytes()
    if sha256(data).hexdigest() != DIGEST[name]:
        raise ValueError(f"Expected the byte-exact arXiv v1 ancillary {name}")
    print(name, "matches its reference SHA-256")
    return data


def zero_mod_gram(expr):
    num, den = sp.together(expr).as_numer_denom()
    def remainder(value):
        return sp.Poly(value, *VARIABLES, domain=sp.QQ).rem(MODULUS)
    return not remainder(den).is_zero and remainder(num).is_zero


def parse_basis(data):
    text = re.sub(r"\(\*.*?\*\)", "", data.decode("ascii"), flags=re.S)
    text = re.sub(r"\s+", "", text)
    def label(match):
        return "G_" + match[1].replace("-", "m").replace(",", "_")
    text = re.sub(r"G\[2,\{([-0-9,]+)\}\]", label, text)
    radicands = set(re.findall(r"Sqrt\[([^\]]+)\]", text))
    assert len(radicands) == 1
    assert sp.expand(sp.sympify(radicands.pop(), locals=LOCAL)-DELTA) == 0
    text = re.sub(r"Sqrt\[[^\]]+\]", "SQ", text)
    rows = text[1:-1].split(",")
    assert len(rows)==61 and text[0]+text[-1]=="{}"
    return rows


def has_cut(label, mask):
    indices = [int(t.replace("m","-")) for t in label.split("_")[1:]]
    assert len(indices) == 11
    return all(indices[k]>0 for k,bit in enumerate(mask) if bit=="1")


def verify(rows, mask, entries):
    count = 0
    for name, expected in entries.items():
        master = int(name.split("_")[1])
        raw = rows[master-1]
        labels = set(re.findall(r"G_[0-9m_]+", raw))
        top = {s for s in labels if has_cut(s,mask)}
        assert top==set(expected), (name, top.symmetric_difference(expected))
        keep = {s:sp.Symbol(s) if s in top else sp.S.Zero for s in labels}
        poly = sp.Poly(sp.sympify(raw,locals={**LOCAL,**keep}),
                       *(keep[s] for s in sorted(top)),domain="EX")
        assert poly.total_degree()==1 and poly.TC()==0
        for label, value in expected.items():
            coeff = poly.coeff_monomial(keep[label])
            assert zero_mod_gram(coeff-sp.sympify(value,locals=LOCAL)), (name,label)
            count += 1
        print(name, len(top), "top coefficients agree")
    return count


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    argp = ArgumentParser(description=__doc__)
    argp.add_argument("basis", type=Path, help="arXiv:1807.09812v1 ancillary pentabox_basis2.txt")
    name = argp.parse_args().basis
    for filename in ("Atilde_W.txt","two_loop_masters.m"):
        checked_bytes(HERE/filename, filename)
    rows = parse_basis(checked_bytes(name,"pentabox_basis2.txt"))
    pb = json.loads((HERE/"ghlp_pentabox_top.json").read_text())["top_coeffs"]
    other = json.loads((HERE/"ghlp_subsectors_top.json").read_text())
    count = verify(rows, "11111111", pb)
    for sector, entries in other.items():
        mask = sector.split("_")[-1]
        assert re.fullmatch("[01]{8}",mask)
        count += verify(rows, mask, entries)
    assert count == 16
    print("All", count, "top-sector coefficients match the original basis modulo SQ**2-Delta.")


if __name__ == "__main__":
    main()
