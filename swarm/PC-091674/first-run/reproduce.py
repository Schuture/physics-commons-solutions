#!/usr/bin/env python3
"""Check the finite guarantees from the paper with only the Python standard library."""
import csv
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(*args):
    print("\npython3 -B", *args, flush=True)
    subprocess.run([sys.executable, "-B", *args], check=True, cwd=ROOT)


def check_figures():
    def rows(name):
        with (ROOT/name).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))
    base = rows('quarter.csv')
    port = rows('ports_quarter.csv')
    for m, value, ratio in [(4, 94524357, 177), (6, 207695752805, 349971)]:
        n = int(port[m-1]['Q_upper'])
        camera = int(base[m-1]['D_lower'])
        assert n == value and camera // n == ratio
        print("Order",m,"receiver suffices at",n,"camera needs",camera,
              "certified ratio at least",ratio)
    for n, ratio in [(95110783, 176), (101004814, 166)]:
        assert int(base[3]['D_lower'])//n == ratio
    # Check the rational safety margins in (G1), with elementary bounds on pi.
    d = F(9,16)
    # Integrate both priors directly, including their score squares.
    from math import comb
    def prior(b, length):
        # Unnormalized density t^2 (1-t)^(b-1), b >= 3
        def integral(j,l):
            return sum(F((-1)**r*comb(l,r),j+r+1) for r in range(l+1))
        mass=integral(2,b-1)
        first=integral(3,b-1)/mass
        # The squared score cancels the two endpoint zeros.
        fisher=(4*integral(0,b-1)-4*(b-1)*integral(1,b-2)
                +(b-1)**2*integral(2,b-3))/mass
        return first, fisher/(length**2)
    xtop=F(1,8)
    zmin,zmax=F(67,120),F(23,24)
    assert F(63,64) - zmax**2 - xtop**2*(1/d+1/(1-d)) == F(5,2016)>0
    assert zmin**2>xtop**2/d
    ti,ix=prior(3,2*xtop)
    si,iz=prior(8,zmax-zmin)
    assert ti==F(1,2) and ix==640 and iz==F(2625,4)
    mean_z=zmax-(zmax-zmin)*si
    assert mean_z==F(1121,1320) and F(3,4)**2==d
    lower = 3200/F(22,7)*(F(3,8)+mean_z)**2 - (d*ix+iz)/4
    upper = 32/F(157,50)*((F(289,256)+F(1,4000))/1151+F(1,8*1151**2))
    assert lower == F(243788437,191664) > 1271
    assert upper == F(41593083,4159875140) < F(1,100)
    assert F(1271,1151)>F(110,100)
    print("Group-size lower exposure bound and upper risk bound passed.",lower,upper)


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    for name in ("verify_constants.py", "verify.py", "verify_ports.py", "bench.py", "five.py"):
        run(name)
    run("worksheet.py","--check")
    run("worksheet.py","--five","49829170","49824849","172351","172615","1015")
    check_figures()
    print("Finite certificate checks passed. Analytic proofs are in the paper.")


if __name__ == "__main__":
    main()
