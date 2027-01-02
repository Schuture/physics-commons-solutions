"""Numerical scale of the explicit F7 choices, without an onset estimate."""
from math import log10,sqrt,ceil,log
from theory import Point

def row(a,nu):
    p=Point(a,nu)
    st=p.field()
    # Use ||D|| <= c+1/a and the three sector values with spare room.
    K0=ceil(max(2+1/st['a'],1+max(abs(st['L']))))
    K=2*(1+K0)
    h=st['chi']
    chi=(1+h)/2
    chi1=(1+chi)/2
    gap=1/sqrt(chi1)-1
    B=1+.25*gap
    b=1+.125*gap
    b0=1+.75*gap
    r=b0*sqrt(chi1)
    S0=(1+r+2*b0*K**2)/(1-r)**2
    C0=4*S0
    C1=C0*(1+4*b0*C0*K**2)
    C2=C1*(1+4*b0*C1*K**2)
    C=2*C2
    cstar=1/(1536*B**2*K**4*C2**2)
    L=2*K*(C+b*C*C*K*K)
    c1=min(cstar,1/(1728*L**2))/(8*(2+4*log(9)))
    assert c1>0 and cstar>0
    return dict(chiLimit=h,slope=st['slope'],K0=K0,B=B,b=b,b0=b0,
                logC0=log10(C0),logC=log10(C),logcstar=log10(cstar),logc1=log10(c1))
if __name__=='__main__':
    print('Numerical construction for F7 on the F9 complement. All log scales are base ten.')
    for a,nu in [(.1,1.),(.1,4.),(.2,2.),(.5,1.)]:
        out=row(a,nu)
        print(a,nu,*[f'{k}={v:.8g}' for k,v in out.items()])
