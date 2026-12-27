"""Check two-sided per-power enclosures at exact test values of the legs."""
from test_intervals import *
from smalllegs import steps, controls, compressed
from radial import state_jets,mul

def main():
    rng=Random(72601)
    count=0
    box=tuple(map(F,('.51813','.51817','1.4123','1.41293')))
    a,b,c,d=box
    for L in (5,11,17):
        alpha=[[rng.randrange(-10**21,10**21) if k==2 or (m+n)%2 else 0
                for m,n in indices(L)] for k in range(4)]
        ev,od=make_legs(L,alpha)
        for ell,k in ((None,None),(0,L+1),(2,L+3)):
            jets=state_jets(L)[2] if ell is None else block_jets(L,ell,k,False)[2]
            tab=compressed(L,ell,k)
            for family in (ev,ev[:1],od):
                even=family is not od
                h=((a+c)/2,(b+d)/2)
                slots=([(a,b),h,(c,d)] if even else [h,h])[:len(family)]
                for deg in (3,5):
                    P=controls(L,tab,steps(L,box,family,even,deg))
                    den=lcm(*(local_controls(L,x,y,deg)[2] for x,y in slots))
                    for i,(G,(x,y)) in enumerate(zip(family,slots)):
                        R,S=[mul(G,T) for T in jets]
                        for t in (F(0),F(1),F(3,7)):
                            v=x+t*(y-x)
                            coeff=[v**j for j in range(L+1)]
                            for p,r,s in zip(P,zip(*R),zip(*S)):
                                aa=dot(r,coeff)*den; bb=dot(s,coeff)*den
                                w=2*(deg+1)
                                B=p[w*i:w*(i+1)]
                                lo=dot(B[::2],bary(deg,t))
                                hi=dot(B[1::2],bary(deg,t))
                                require(lo<=lows(aa,bb)<=highs(aa,bb)<=hi,'compressed leg')
                                count+=1
    print('PASS exact checks of external leg bounds',count)

if __name__=='__main__':main()
