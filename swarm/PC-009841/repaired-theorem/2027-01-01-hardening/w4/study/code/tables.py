"""Reduce saved W4 outputs to the numerical quantities used in report.md.
Pass a directory of replay outputs, or use the tables beside this program.
"""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from math import sqrt
import csv, sys
assert __debug__
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
def lines(filename):
    return (D/filename).read_text().splitlines()
entries=[r.split() for r in lines("finite_spin.txt") if r.startswith("Haar n")]
print("Twirl triples and entries",len(entries),sum(int(r[10]) for r in entries))
def clicks(filename):
    data=defaultdict(dict)
    for row in csv.DictReader(lines(filename)):
        m,k,v,t=(int(row[name]) for name in ("m","k","nu","circuits"))
        data[m,k,v,t][row['metric']]=[float(row[w]) for w in ('mean','MCse','min','max')]
    print(filename, "max diagnostic",max(q['diagnostic'][3] for q in data.values()))
    print("m k nu samples mask_TV0 mask_TV2 joint_TV0 se0 joint_TV2 se2 sqrt(m)*joint_TV0")
    for (m,k,v,t),q in sorted(data.items(),key=lambda x:(x[0][2],x[0][0])):
        vals=[q['det_mask_TV'][0],q['deg2_mask_TV'][0],*q['det_joint_TV'][:2],*q['deg2_joint_TV'][:2]]
        assert min(q[b+'_Z'][2] for b in ('det','deg2'))>0
        print(m,k,v,t,*("%.5f"%z for z in vals),"%.5f"%(sqrt(m)*vals[2]))
    return data
c=clicks("click.csv")
dense=clicks("dense.csv")
assert len(c)==14 and len(dense)==7
print("n=m h=m/2 strict k=m and critical k=m/2. See headers in sector_main.txt.")
for f in ('sector_main.txt','sector_large.txt'):
    for line in lines(f):
        vals=line.split()
        if len(vals)<2 or not vals[1].isdigit(): continue
        if vals[0]=='INT' or (vals[0]=='CRIT' and int(vals[1])==2*int(vals[4])):
            print(line)
print("m omitted e0 e2 sqrt(m)*e0 m*e2")
for line in lines("joint_bound.txt")[1:]:
    s,r,z=line.split('|')
    m=int(s.split()[0])
    omitted,raw,clip,raw2,e2=[F(int(w),2**160) for w in r.split()]
    e0=raw+clip
    assert raw2<=e2
    assert abs(sqrt(m)*float(e0)-float(z.split()[0]))<1.e-6
    assert abs(m*float(e2)-float(z.split()[2]))<1.e-6
    print(m,*("%.10g"%x for x in (float(omitted),float(e0),float(e2),sqrt(m)*float(e0),m*float(e2))))
    if m==256: assert e0<F(833,10000)
    if m==512:
        assert e0<F(57,1000) and e2<F(141,10000) and omitted<F(6,10**8)
