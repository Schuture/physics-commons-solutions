"""Independent, all-pole, interval verification at selected sample points.
Inputs to this check are exact binary64 values, including x,t and the
logarithmic dressing positions. Depends on python-flint 0.9.0.
"""
from ensemble import draw, get_seed, M, TF, field, np, OUT
from flint import acb,arb,ctx
import sys,time,json

def ac(z):return acb(float(z.real),float(z.imag))

def direct(z,zet,y,t,x,bits,projections=None):
    # Direct one-at-a-time dressing in the input order, all poles retained.
    # No logarithmic shifts, channel decisions, windowing or linear solves here.
    ctx.prec=bits
    t,x=arb(float(t)),arb(float(x))
    z=list(map(ac,z))
    n=len(z)
    u=[acb(1) for _ in z]
    w=[ac(c)*(2*l.imag*arb(float(h))+2j*l*(x+2*l*t)).exp() for l,c,h in zip(z,zet,y)]
    q=acb(0)
    for j in range(n):
        a,b=u[j],w[j]
        d=(a.real**2+a.imag**2+b.real**2+b.imag**2)
        if not d.is_finite() or not d>0: return None
        r=(2*z[j].imag)/d
        if projections is not None:
            projections.append((a*a.conjugate()/d,a*b.conjugate()/d,b*b.conjugate()/d))
        q+=2*r*a*b.conjugate()
        a1,b1=a.conjugate(),b.conjugate()
        c=z[j].conjugate()
        p=acb(0,-r)
        for k in range(j+1,n):
            t1=p*(a1*u[k]+b1*w[k])/(z[k]-c)
            u[k]+=a*t1
            w[k]+=b*t1
    return q

def ball(n,i,sign,stage,kind,verbose=False):
    z,zet,y=draw(n,get_seed(n,i))
    t=TF*n/M if stage==1 else 0.
    coord=y[sign][int(stage==2)]
    a=n*24
    x=np.arange(-a,a+1)/(24*M)
    if kind=="stress": x=np.array([1224.3270189431705])
    sample=field(z,zet,coord,t,x)
    j={'center':a,'peak':int(np.argmax(abs(sample))),'left':a//2,'right':a*3//2,'stress':0}[kind]
    started=time.time()
    for bits in [5*n+256,9*n+256,16*n+256]:
        b=direct(z,zet,coord,t,x[j],bits)
        if b is not None and b.is_finite() and b.rad()<arb('1e-25'):
            err=(ac(sample[j])-b).abs_upper()
            if verbose:print('seconds',time.time()-started,'n',n,'bits',bits,'error upper',float(err),flush=True)
            assert err<arb('1e-8')
            upper=float(np.nextafter(float(err),np.inf))
            assert arb(upper)>err
            return dict(n=n,i=i,sign=sign,stage=stage,kind=kind,index=j,x=x[j],prec_bits=bits,
                        real=float(sample[j].real),imag=float(sample[j].imag),
                        abs_error_bound_hex=upper.hex())
        if verbose:print('retry',bits,time.time()-started,flush=True)
    raise ArithmeticError((n,i,sign,stage,kind))

if __name__=='__main__':
    if len(sys.argv)>1:
        for n in map(int,sys.argv[1:]):
            print(ball(n,0,1,1,'peak',True),flush=True)
    else:
        checks=[]
        for n in (128,512):
            for sign in (1,-1):
                for stage in range(3):
                    for kind in ('center','peak','left','right'):
                        checks.append(ball(n,0,sign,stage,kind,True))
        # Known sensitive case discovered in testing independent of the ensemble.
        fn=get_seed
        get_seed=lambda n,i:114
        row=ball(1024,0,1,1,'stress',True)
        row.update(seed_override=114)
        checks.append(row)
        get_seed=fn
        checks.append(ball(2048,0,1,1,'center',True))
        with open(OUT/'ballcheck.json','w') as f:json.dump(checks,f,indent=1)
