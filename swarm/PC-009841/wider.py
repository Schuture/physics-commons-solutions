"""Optional sensitivity check. Run from the project root with .tmp present.
Rewrites only the Taylor arithmetic in a disposable copy. See rounding.md.
"""
from pathlib import Path
import re

coefficients = {
    "1.0000000000001": "1.0000000000008",
    "1.e-250": "1.e-225",
    "1.e-15": "8.e-15",
    "1e-15": "8e-15",
    "2e-15": "16e-15",
    "3.e-15": "24.e-15",
    "4.e-15": "32.e-15",
    "4e-15": "32e-15",
    "5e-15": "40e-15",
    "1.e-10*x": "8.e-10*x",
    "ep=1.e-12;": "ep=8.e-12;",
    "ep=1e-12*": "ep=8e-12*",
    "ep=2.e-10*": "ep=16.e-10*",
    ".1666666668": ".166666668",
    ".0416666668": ".041666668",
    ".0083333335": ".008333335",
}
src = Path(__file__).with_name("spin_bound.cpp").read_text()
arith, rest = src.split("struct Row{")
pattern = "|".join(map(re.escape, coefficients))
if set(re.findall(pattern, arith)) != set(coefficients):
    raise ValueError("Expected coefficient list does not match")
arith = re.sub(pattern, lambda m: coefficients[m.group()], arith)
Path(".tmp/wider.cpp").write_text(arith+"struct Row{"+rest)

