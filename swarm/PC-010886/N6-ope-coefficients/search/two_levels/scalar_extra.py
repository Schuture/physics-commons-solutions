"""Verify the odd scalar interval from the unitary bound, allowing any multiplicity."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from paired import table,short_legs,reduced_check
from focus import zcontrols
from joint import odd_screen
from positive import Reject,make_legs
from radial import require
from paving import read,rectangle
from fractions import Fraction as F

def odd_scalar(box,params,cols,start=F(1,2)):
    L,ke,ko,He,Ho,J=params
    x,X,y,Y=box
    require(Ho>3 and ko>=Ho-1 and F(1,2)<=start<=3,'order')
    require(y-X>F(1,2),'null scalar decoupling')
    fac,_=table(L,ko,0)
    require(all(2*start+c>=0 for c in fac),'denominator')
    od=make_legs(L,cols)[1]
    for d,e in ((4,3),(8,8),(L,ko)):
        h=short_legs(L,((x+y)/2,(X+Y)/2),od,d)
        z=zcontrols(L,ko,0,(y-X)**2,(Y-x)**2,e)
        try:return reduced_check(L,ko,0,start,F(3),h,z,odd_screen(box,d,e))
        except Reject as r:err=r
    raise err
if __name__=='__main__':
    for name in sys.argv[1:]:
        rows=read(name+'.json')
        for i,row in enumerate(rows.values() if isinstance(rows,dict) else rows):
            if not row[4][2]:continue
            for a in ('.5','1','1.5','2','2.5','2.75','2.875','3'):
                try:n=odd_scalar(rectangle(row[:4]),*row[4:],F(a))
                except Reject:continue
                else:print(name,i,'PASS',a,n,flush=True);break
            else:print(name,i,'failed',flush=True)
