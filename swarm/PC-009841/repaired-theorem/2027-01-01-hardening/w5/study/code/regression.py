"""F3 at the observable endpoint. Three linear queries and a centered cubic."""
import numpy as np
from optics import haar,Data,Abort
from truth import point,norm2,filt

def sample(params,seed):
    a,nu,m,f,g=params
    rng=np.random.default_rng(seed)
    pt=point(a,nu)
    k=round(a*m)
    i,j=round(f*m),round(g*m)
    assert i%2==0 and abs(f*m-i)+abs(g*m-j)<1e-10
    U=haar(rng,m,k)
    ex=Data(rng,U,pt,i,j,18)
    try:
        ex.sample()
    except Abort as e: return dict(abort=str(e))
    cols=np.array([[1.,-1.,0.],[.7,-.4,.01],[-.55,.3,.1],[.2,-.45,.5]])
    cols-=(cols@pt.weights)[:,None]
    cross=(cols*pt.weights)@cols.T
    base=(cols*(pt.weights*pt.C))@cols.T
    projection=cols@(pt.weights*pt.C)
    Zhet=np.zeros(m,complex)
    Zhet[-j:]=ex.Z[-j:]
    A1=filt(U,Zhet,cols[0])
    V1=(g-g*g)*cross[0,0]+g*g*base[0,0]
    a1=g*projection[0]
    gains=np.array([1.6,1.2])
    fractions=np.array([f/2,f])
    c=1-g-fractions+fractions*gains*pt.p
    # Class order: in both thresholds, in the second only, neither, heterodyne.
    mass=np.array([f/2,f/2,1-f-g,g])
    MM=np.array([[gains[0],gains[1]],[1.,gains[1]],[1.,1.],[0.,0.]])-c
    MD=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,0.]])-c
    E2=MM.T@(mass[:,None]*MM)
    E0=pt.p*E2+pt.d*MD.T@(mass[:,None]*MD)
    ell=np.r_[g,g+a1*fractions*gains*pt.d]
    coef=ell*projection[:3]
    P=np.empty((3,3))
    P[0,0]=g
    P[1:,0]=P[0,1:]=g*(1-c*a1)
    P[1:,1:]=g*(1-a1*(c[:,None]+c[None,:]))+(V1-a1**2)*E0+a1**2*E2
    goal=(P-np.outer(ell,ell))*cross[:3,:3]+np.outer(ell,ell)*base[:3,:3]
    assert abs(goal[0,0]-V1)<1e-12
    B=[Zhet]
    A=[A1]
    for l,r in enumerate((i//2,i)):
        M=np.ones(m)
        M[-j:]=0.
        M[:r]=gains[l]*ex.click[:r]
        B.append(Zhet+(M-c[l])*A1)
        A.append(filt(U,B[-1],cols[l+1]))
    V2=goal[1,1]
    B.append((abs(A[1])**2-2*V2)*A[1]/np.sqrt(2*V2**3))
    A.append(filt(U,B[-1],cols[3]))
    A=np.column_stack(A)
    B=np.column_stack(B)
    BA=B.conj().T@A/m
    AA=A.conj().T@A/m
    dif=BA-np.outer(np.r_[ell,0.],np.r_[coef,0.])
    # Only test observable Z on the actually measured continuous sites.
    ahet=Zhet.conj()@A/j
    D=abs(A[:,1]-A[:,2])**2
    out=dict(bilinear=np.max(abs(dif[:3,:3])),cubic=np.max(abs(dif[3])),
             corr23=AA[1,2].real,target23=goal[1,2],obs23=abs(AA[1,2]-goal[1,2]),
             corr_err=np.max(abs(AA[:3,:3]-goal)),v4=AA[3,3].real,target4=cross[3,3],
             v4_err=abs(AA[3,3]-cross[3,3]),cubic_het=abs(ahet[3]),
             mark=np.mean(abs(A[:i,1])**2*(~ex.click[:i]))/V2,
             target_mark=pt.d*(1-coef[1]**2/V2),
             diff_first=D[:i//2].mean(),diff_last=D[i:m-j].mean(),
             diff_target=goal[1,1]+goal[2,2]-2*goal[1,2])
    for key in ('bilinear','cubic','obs23','corr_err','v4_err'):
        out[key+'_scale']=np.sqrt(m)*out[key]
    return out

def design():
    for a,nu,f,g in ((.1,1.,.2,.3),(.05,4.,.1,.35)):
        for m,n in ((80,1400),(160,1200),(240,1000),(400,800)):
            yield n,(a,nu,m,f,g)
