"""Enclose, for every pole, half-record propagation constants for arbitrary
L-infinity errors about a compact command. Run drivecheck.py first. Expensive.
The saved bounds are checked again on replay, with no RNG or design step."""
from drivecheck import (Check,arb,acb,acb_mat,step,ac,check,ctx,np,json,time,
                        argparse,OUT)
from math import prod
ctx.prec=176
def block(q,z,h,lo,hi,left):
    if hi-lo==1:
        T=step(z,q[lo],q[hi],h,[],left,64)[0]
        return T,None,None
    m=(lo+hi)//2
    a=block(q,z,h,lo,m,left);b=block(q,z,h,m,hi,left)
    if not left:a,b=b,a
    return b[0]*a[0],a,b

def square(u):
    return abs(u[0,0])**2+abs(u[1,0])**2

def half(q,z,h,lo,hi,left):
    tree=block(q,z,h,lo,hi,left)
    initial=acb_mat([[int(left)],[int(not left)]])
    fac=(2*z.imag*h).exp().upper()
    s=arb(0)
    peak=arb(0)
    cost=arb(0)
    def visit(v,node):
        nonlocal s,peak,cost
        if node[1] is None:
            w=square(v)
            check(w>0)
            s=(s+h*fac*w).upper()
            bound=(s*fac/w).upper()
            cost=(cost+bound).upper()
            peak=max(peak,bound)
        else:
            visit(v,node[1])
            visit(node[1][0]*v,node[2])
    visit(initial,tree)
    last=square(tree[0]*initial)
    check(last>0)
    K=((hi-lo)*h+peak+2*z.imag*h*cost).upper()
    return last.sqrt(),K,s/last

def constants(v,q,i):
    c=v.cuts[i]
    z=v.z[i]
    a,k,u=half(q,z,v.h,0,c,True)
    b,l,w=half(q,z,v.h,c,v.m,False)
    beta=prod(abs((z-t)/(z-t.conjugate())) for j,t in enumerate(v.z) if j!=i)/(2*z.imag)
    y=a*b*(-z.imag*v.h*v.m).exp()/beta
    return k,l,u,w,y
def upper(x):
    u=float(x.upper())*(1+2**-25)
    check(0<x and x<arb(u) and arb(u).is_finite())
    return u

def path(v):
    return OUT/v.file.name.replace('drive_','parameter_').replace('npz','json')

def run(n,i,arm,write,resume=False):
    v=Check(n,arm,i)
    with open(v.cfile) as f:
        base=json.load(f)['base']
    # Use higher precision to represent every exact command in the first step.
    ctx.prec=320
    q=v.profile(base)
    ctx.prec=176
    doc=path(v)
    value=[]
    if not write or (resume and doc.exists()):
        with open(doc) as f:value=json.load(f)
    if not write:check(len(value)==n)
    start=time.time()
    for j in range(len(value) if write else 0,n):
        current=constants(v,q,j)
        if write:
            value.append(list(map(upper,current)))
            tmp=doc.with_suffix('.json.tmp')
            with open(tmp,'w') as f:json.dump(value,f,indent=1)
            tmp.replace(doc)
        else:
            check(len(value[j])==5)
            for a,b in zip(current,value[j]):check(0<a and a<arb(float(b)) and arb(float(b)).is_finite())
        if not j or (j+1)%4==0:
            print(doc.name,j+1,np.max(np.array(value)[:j+1],axis=0),round(time.time()-start,2),flush=True)
    print('PASS',doc.name,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=32)
    p.add_argument('--i',type=int,default=0)
    p.add_argument('--arms',nargs='+',default=['A','B'])
    p.add_argument('--record',action='store_true')
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    for arm in a.arms:
        check(arm in ('A','B'))
        run(a.n,a.i,arm,a.record,a.resume)

