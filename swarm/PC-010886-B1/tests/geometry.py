"""Deterministic adversarial checks of C4 and C5 geometry.
Requires numpy. No sampled object is used in the proof.
"""
from itertools import product
from random import Random
import numpy as np
rng=Random(139441)

def roll(S,steps):
    for _ in range(steps):
        for axis in range(3):
            S=S|np.roll(S,1,axis)|np.roll(S,-1,axis)
    return S

def expanded(C,r,M):
    N=M*r
    V=np.zeros((N,N,N),dtype=bool)
    for c in C: V[tuple(x%N for x in c)]=True
    H=roll(V,r//2)[::r,::r,::r]
    A=roll(H,2)
    shell=np.zeros_like(V)
    W=np.zeros_like(V)
    W[::r,::r,::r]=A
    cells=roll(W,r//2)
    for j in range(3):
        # Mark every site on an interface between neighboring r-cells.
        faces=np.zeros_like(V)
        faces[::r,::r,::r]=A^np.roll(A,-1,j)
        for a in range(3):
            if a==j: continue
            for _ in range(r//2):
                faces=faces|np.roll(faces,1,a)|np.roll(faces,-1,a)
        shell |= np.roll(faces,r//2,j)
    assert not np.any(shell & roll(V,2*r-1))
    assert not np.any(cells & ~roll(V,3*r))
    assert not np.any(shell & ~cells)
    for j in range(3):
        for sign in (1,-1):
            assert not np.any((cells & ~shell) & ~np.roll(cells,sign,j))
    centers=np.zeros_like(V)
    centers[::r,::r,::r]=True
    assert not np.any(roll(centers,r//2-1)&shell)
    return shell.sum()

cases=sites=0
for M,r in [(10,4),(12,6)]:
    for v in product(range(r//2+1),repeat=3):
        sites+=expanded([v],r,M)
        cases+=1
    for n in (1,9,39,75,200):
        C=[[rng.randrange(-r,r) for _ in range(3)]]
        for i in range(n*r):
            c=C[-1].copy()
            c[rng.randrange(3)]+=rng.choice([-1,1])
            C.append(c)
        sites+=expanded(C,r,M)
        cases+=1
    # Winding and shared-corner paths.
    for k in (1,2,3):
        C=[]
        for n in range(M*r):
            for j in range(k):
                C.append([r//2+n+int(i<j) if i<k else r//2 for i in range(3)])
        sites+=expanded(C,r,M)
        cases+=1
print('symmetric singleton positions and winding/walk clusters',cases,'total exposed face sites',sites,'PASS')

def dist(p,q): return max(abs(x-y) for x,y in zip(p,q))
def path(p,q):
    parts=[tuple(p)]
    for i,v in enumerate(q):
        u=list(parts[-1])
        u[i]=v
        parts.append(tuple(u))
    return parts

def interval_dist(p,q,z):
    return max(max(0,min(a,b)-c,c-max(a,b)) for a,b,c in zip(p,q,z))
def barrier(r,L,D,w,t,z):
    o=(0,0,0)
    old=[tuple(u+w*j for u in z) for j in (-1,1)]
    new=[(j*t,)*3 for j in (-1,1)]
    marks=old+new
    assert all(dist(v,o)>=4*r for v in marks)
    assert all(dist(marks[i],marks[j])>=4*r for i in range(4) for j in range(i))
    assert all(dist(v,o)<=3*D*r//4 for v in marks)
    for p,q,stationary in [(old[0],new[0],old[1]),(old[1],new[1],new[0])]:
        route=path(p,q)
        cubes=[o,stationary]
        for h in cubes:
            if any(interval_dist(u,v,h)<r for u,v in zip(route,route[1:])):
                assert all(dist(h,v)>=4*r for v in cubes if v!=h)
                assert dist(h,o)+r<=7*D*r//8
        assert all(dist(v,o)<7*D*r//8 for v in route)

cases=0
for e in (1,2,5,12,30):
    for f in (2*e+5,2*e+6,4*e+21):
        L=2**(f+7)
        D=2**(f+10)*L
        r=2**20
        w=16*r*2**(f-e-2)
        t=r*2**(f-e-2)
        assert D>4*L*2**f+2 and 2*w<L*r and 4*r<=t<=L*r//4
        for z in product((0,L*r+1,-L*r-1,D*r//2,-D*r//2),repeat=3):
            if max(map(abs,z))<=L*r: continue
            barrier(r,L,D,w,t,z)
            cases+=1
        for k in range(50):
            z=tuple(rng.randrange(-D*r//2,D*r//2+1) for _ in range(3))
            if max(map(abs,z))>L*r:
                barrier(r,L,D,w,t,z)
                cases+=1
print('probe placement and obstacle clearances',cases,'PASS')
# Full discrete check of shell choice with minimal permitted endpoint distance.
for r in (1,2,16,64):
    for a in range(13*r+1):
        for b in (101*r-a,120*r):
            assert a+b>100*r
            assert any(min(abs(a-h*r),abs(b-h*r))>=r for h in (8,12))
print('two shells keep both marks away PASS')

