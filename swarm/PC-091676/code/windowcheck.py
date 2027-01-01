"""Standalone ball-arithmetic comparison using the exact identity at both
ends of rectangular windows. Never used as the production DOS estimator.
"""
from ballcheck import ac,acb,arb,ctx,direct
from ensemble import M,TF,get_seed,draw,field,probe_grid,ZC,OUT,np
from field import loga
import time,json

def boundary(z,zet,y,t,x,probes,bits):
    h=[]
    q=direct(z,zet,y,t,x,bits,h)
    assert q is not None and q.is_finite()
    nodes=list(map(ac,z))
    out=[]
    # D=prod of elementary Darboux matrices in the input order
    for probe in probes:
        l=ac(probe)
        A,B,C,D=acb(1),acb(0),acb(0),acb(1)
        for w,(a,b,d) in zip(nodes,h):
            p=acb(0,-2*w.imag)/(l-w.conjugate())
            A,B,C,D=(A+p*(a*A+b*C),B+p*(a*B+b*D),
                     C+p*(b.conjugate()*A+d*C),D+p*(b.conjugate()*B+d*D))
        out.append((A,B,C,D))
    return out

def reference(n,sign,stage,indices,bits=1152):
    z,zet,y=draw(n,get_seed(n,0))
    t=(TF*n/M if stage else 0.)
    y=y[sign][0]
    probes=probe_grid(ZC,16)
    fine=96*n
    dx=1/(96*M)
    x=np.arange(indices[0]*fine//4,indices[-1]*fine//4+1)*dx
    q=field(z,zet,y,t,x)
    ctx.prec=bits
    nodes=list(map(ac,z))
    den=[]
    for z0 in map(ac,probes.ravel()):
        prod=acb(1)
        for w in nodes:prod*=(z0-w)/(z0-w.conjugate())
        den.append(prod)
    records=[]
    for i in indices:
        idx=(i-indices[0])*fine//4
        pos=x[idx]
        db=boundary(z,zet,y,t,pos,probes.ravel(),bits)
        if i!=indices[0]:
            refs=[]
            for j,z0 in enumerate(map(ac,probes.ravel())):
                phase=(2j*z0*(arb(float(pos))-arb(float(lastpos)))).exp()
                ref=abs((db[j][0]*da[j][3]-phase*db[j][1]*da[j][2])/den[j]).log()
                assert ref.is_finite() and ref.rad()<arb('1e-20')
                refs.append(ref)
            errors=[]
            for stride in [4,2,1]:
                got=loga(q[last:idx+1:stride],dx*stride,probes).real.ravel()
                upper=max((arb(float(d))-r).abs_upper() for d,r in zip(got,refs))
                up=float(np.nextafter(float(upper),np.inf))
                assert arb(up)>upper
                errors.append(up)
            row=dict(n=n,sign=sign,stage=stage,interval=[lastpos,pos],probes=len(refs),
                     max_abs_log_error_upper=errors,bits=bits)
            print(row,flush=True)
            records.append(row)
        da,lastpos,last=db,pos,idx
    return records

if __name__=='__main__':
    data=[]
    for sign in [1,-1]:
        for stage in [0,1]:
            data+=reference(128,sign,stage,[-4,-2,0,2,4])
    with open(OUT/'windowcheck.json','w') as f: json.dump(data,f,indent=1)
