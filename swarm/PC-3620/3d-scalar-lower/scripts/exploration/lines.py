"""Pair of rising and single falling segments on the triangle, LP search."""
from triopt import np,pi,weight,solve,P
from scipy.optimize import linprog,minimize
from scipy.special import expit
def make(m):
    h=1/m
    l=np.array([[i,j,m-i-j-2,m-i-j-1] for i in range(m-1) for j in range(i,m-1-i)])
    a=np.eye(m)[l]
    M=(a[:,0,:]+a[:,1,:]+.5*(a[:,2,:]+a[:,3,:]))/3
    return l,M
def ramp(x,c,d):
    y=x*d+c
    v=y*pi/2
    u=np.tan(v)
    D=-np.log(np.sin(v))
    g=2/pi*D*u
    f=4/pi*np.sqrt(D)*u
    return y,g,f
def calc(x,m,t,T,good=False):
    l,M=make(m)
    y,g,f=ramp(x,*t)
    z=1-3*t[0]-t[1]
    def avg(u):
        return u.reshape(m,-1).mean(1)
    v=avg(weight(x,T)/np.tan(.5*pi*y))
    p=v/v.sum()
    loss_av=np.zeros(len(l))
    for r in np.linspace(.005,.995,100):
        a=np.array([l[:,0]+r,l[:,1]+r,l[:,2]+2-2*r]).T/m
        yl,gl,fl=ramp(a,*t)
        loss_av+=np.sqrt(2*gl.sum(1)-z)/100
    b=linprog(-loss_av, A_eq=M.T,b_eq=p,method='highs',options={'threads':1})
    if not b.success:
        # Nearest coupling by quadratic minimization.
        A=M-.33333333333333333
        v0=np.ones(len(M))/len(M)
        def fun(v):
            r=v@M-p
            return (r**2/p).sum()-1.e-4*(v@loss_av),2*M@(r/p)-1.e-4*loss_av
        b=minimize(fun,v0,jac=True,method='SLSQP',bounds=[(0.,None)]*len(v0),constraints=[{'type':'eq','fun':lambda v: v.sum()-1,'jac':lambda v: np.ones_like(v)}],options={'ftol':1.e-12})
        q=b.x@M
        b=linprog(-loss_av,A_eq=M.T,b_eq=q,method='highs',options={'threads':1})
        assert b.success
    p=b.x@M*m
    sq=np.mean(p**2*avg(f*f/weight(x,T)))
    C0=2*(loss_av@b.x)*2/pi
    ub=sq/C0**2
    if good:
        print('marginal',p)
        print('lines',[tuple(l[i,:2])+(round(b.x[i],8),) for i in range(len(l)) if b.x[i]>1.e-9])
    print('size',m,'bound',ub,'L2',sq,'C0',C0,'loss',1-(b.x@loss_av)/np.sqrt(z),'max p',max(p))
    return b.x
if __name__=='__main__':
    T=4
    t=solve(T)
    for m in [6,8,10,12,16,20,24,32,40]:
        x=(np.arange(m*40)+.5)/(m*40)
        calc(x,m,t,T,m==20)
