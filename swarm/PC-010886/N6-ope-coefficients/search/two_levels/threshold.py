"""Explore weakening a diagonal threshold, subject to independent confirmation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from audit_relaxed import cases
from relaxed import make_legs,common_bern,F,even_check,Reject,rectangle

def all_rows():
    groups={False:[],True:[]}
    for i,(name,row,m,limits,_) in enumerate(cases()):
        ward=name[-1]
        j=int(ward)*2
        L,ke=row[4][:2]
        box=rectangle(row[:4])
        e,_=make_legs(L,row[5])
        f=common_bern(L,box)
        def works(a):
            try:
                even_check(L,ke,[e[2]],[f[2]],True,j,a,F(11,2) if ward else F(3),[0]*4,'search')
            except Reject:return False
            return True
        lo,hi=(3000,5000) if ward else (500,1370)
        if not works(F(hi,1000)):raise ArithmeticError(i)
        if works(F(lo,1000)):hi=lo
        else:
            while hi-lo>1:
                mid=(lo+hi)//2
                if works(F(mid,1000)):hi=mid
                else:lo=mid
        print(i,*name,'L',L,'passes from',hi,'/1000',flush=True)
        groups[ward].append(hi)
    for w,v in groups.items():
        print('trial',w,len(v),'maximum',max(v),sorted(v),flush=True)
if __name__=='__main__':all_rows()
