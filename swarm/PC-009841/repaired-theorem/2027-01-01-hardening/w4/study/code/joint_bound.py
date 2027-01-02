"""Outward integer bounds on whole-law errors, k=m, nu=1 (even m).
Imports only our exact integer spin tables. All ceilings through final integer output
are exact. The last three scaling columns only are floating-point diagnostics.
"""
from math import comb,isqrt,sqrt
from fractions import Fraction as F
from collections import defaultdict
from multiprocessing import Pool
from sector_limits import inputs, flat, mask
import sys,time
assert __debug__
S=1<<80

def sqrt_up(x):
    assert x>=0
    return isqrt((x.numerator*S*S)//x.denominator)+1 if x else 0
def up(x):
    return -((-x.numerator*S)//x.denominator)
def sectors(m):
    # Floor joint (n,h) probabilities. Retain largest first until residual
    # <=1/(64 m^2) including number cutoff and floor losses, or exhaust list.
    B=m//2
    cells=[]
    for i in range(1,1+min(m*m//2,2*m)):
        n=2*i
        a=S*comb(B+i-1,i)
        d=(1<<(B+i))*comb(n+m-1,n)
        v=m
        for h in range(1,min(m,n)+1):
            y=a*v//d
            if y: cells.append((y,n,h))
            v,r=divmod(v*(m-h)*(n-h),h*(h+1))
            assert r==0
    left=S-(S>>B)  # vacuum handled exactly, floor deducted
    todo=defaultdict(list)
    for w,n,h in sorted(cells,reverse=True):
        if left*64*m*m<=S: break
        todo[n].append((w,h))
        left-=w
    assert left>=0
    return [(m,n,c) for n,c in sorted(todo.items(),reverse=True)],left

def per_count(data):
    m,n,cells=data
    Y=[j*(j+1) for j in range(n+1)]
    pm,d=flat(n,m)
    pi=inputs(n,m)
    # On every even spin use r_j/S <= pI/p_m < (r_j+1)/S.
    r=[0]*(n+1)
    for l,p in enumerate(pi):
        r[2*l]=S*p.numerator*d//(p.denominator*pm[2*l])
    ans=[0,0,0,0]
    for w,h in cells:
        if h==1:
            # The two scores equal L and the only spin contributing is n.
            L2=F(r[n]+1,S)
            det=proj=0
            clip=clip2=min(S,up(L2/(4*m)))
        else:
            ph,H=flat(n,h)
            p,M=mask(n,h)
            L2=F(sum(x*y for x,y in zip(r,p)),S*M)+F(1,S)
            # ph moments and weighted ph moments for q2(Y)=Y^2-A Y+B.
            f=[0]*5
            t=[0]*3
            for j,x in enumerate(ph):
                y=Y[j]
                for i in range(5):
                    f[i]+=x
                    if i<3: t[i]+=r[j]*x
                    x*=y
            f=[F(x,H) for x in f]
            t=[F(x,H*S) for x in t]
            assert f[0]==1
            A=(f[3]-f[1]*f[2])/(f[2]-f[1]**2)
            B=A*f[1]-f[2]
            T2=t[0]
            # E L_2^2 = (1+lambda B) t0 - lambda A t1 + lambda t2
            # here t_i denotes the exact weighted moment, our t[i] its lower bound
            lam=F(4*n*n*(h-1),h*(h+1))/(f[4]-A*f[3]+B*f[2])
            coef=[1+lam*B,-lam*A,lam]
            approx2=sum(y*(t[i]+(f[i]/S if y<0 else 0)) for i,y in enumerate(coef))
            assert L2>=T2 and L2>=approx2
            det=min(2*S,sqrt_up(L2-T2))
            clip=min(S,up((T2+F(1,S))/(4*m)))
            proj=sqrt_up(L2-approx2)
            clip2=min(S,up(L2/(4*m)))
        # No zero substitution for determinant. Degree 2 can choose sector zero
        # at cost one in the uncapped/with-cap bounds independently.
        for j,b in enumerate((det,clip,min(S,proj),min(S,proj+clip2))):
            ans[j]+=w*b
    return ans

def main():
    print("m cells | omitted det_raw det_clip deg2_raw deg2_total (each integer / 2^160) | sqrt(m)*e_det m*e2_raw m*e2_withcap")
    with Pool(4) as pool:
        for m in map(int,sys.argv[1:] or [4,8,16,32,64,128]):
            start=time.monotonic()
            assert m%2==0 and m>=4
            todo,left=sectors(m)
            count=sum(len(c) for _,_,c in todo)
            print('start',m,count,"cells",len(todo),"counts",file=sys.stderr,flush=True)
            total=[2*left*S,left*S,left*S,left*S]
            for x in pool.imap_unordered(per_count,todo):
                for i,y in enumerate(x): total[i]+=y
            q=S*S
            print(m,count,'|',left*S,*total,'|','%.8g %.8g %.8g'%(sqrt(m)*(total[0]+total[1])/q,
                       m*total[2]/q,m*total[3]/q),flush=True)
            print("seconds",m,round(time.monotonic()-start,3),file=sys.stderr,flush=True)
if __name__=='__main__': main()
