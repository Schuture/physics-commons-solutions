#!/usr/bin/env python3
"""Verify the fixed five-output design and six-decimal readout."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from ports import build
from verify_ports import check
from receiver import ceil_scaled

SCALE=10**6


def rounded_design(error=F(0)):
    tau = F(1,10)
    margin = F(2,SCALE)
    out=build(4,F(1,4),tau=tau-margin,alignment=error,fixed_rotation=True)
    check(out)
    matrix=[]
    for i,row in enumerate(out['P_weights'],1):
        coeff=[]
        for w,g in zip(row,out['gains_squared']):
            q=(2*i+1)*w*w*g*SCALE**2
            a=isqrt(int(q))
            a+=int(F(2*a+1,2)**2 < q)
            assert max(0,F(2*a-1,2))**2 <= q <= F(2*a+1,2)**2
            coeff.append(a if w>=0 else -a)
        matrix.append(coeff)
    # At most two terms in each row are active, including any constant.
    # The squared root MSE bound uses a scalar weighted Cauchy inequality.
    lam=(tau-margin)/tau
    bias=out['bias_squared']/lam+margin**2/(1-lam)
    var=out['variance_numerator']/lam
    n=out['sufficient_n']
    assert bias+var/n<=tau**2<bias+var/(n-1)
    return dict(matrix=matrix,bias_squared=bias,variance_numerator=var,sufficient_n=n)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions.")
    a=rounded_design()
    chapter=(Path(__file__).resolve().parent/"PORTS.md").read_text().split("## 6. Five detectors")[1]
    block=chapter.split(r"\begin{pmatrix}")[1].split(r"\end{pmatrix}")[0]
    printed=[[int(x) for x in row.split("&")] for row in block.strip().split(r"\\")]
    assert printed==a['matrix']
    assert r"\begin{pmatrix}n\\D_A\\S_B\\D_B\\D_{\rm dir}\end{pmatrix}" in chapter
    assert r"\frac{1}{10^6 n}" in chapter
    print("Printed matrix and count order agree with the certified readout.")
    print("Readout integers divided by",SCALE)
    for row in a['matrix']:
        print(*row)
    for err in (F(0),F(1,100000)):
        out=rounded_design(err)
        assert out['matrix']==a['matrix']
        assert f"{out['sufficient_n']:,}" in chapter
        print("Mode error",err,"sufficient photons",out['sufficient_n'])
        print("B at most",ceil_scaled(out["bias_squared"],10),
              "V at most",ceil_scaled(out["variance_numerator"],4),
              "in total risk <= B + V/n")


if __name__=='__main__':
    main()

