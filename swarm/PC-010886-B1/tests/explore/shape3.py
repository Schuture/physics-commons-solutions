from shape import de,exp,np
def bracket(x,full=False):
    a,b,z=x
    a,b=exp(a),exp(b)
    n=[1,a*a,b*b]
    N=sum(n)
    d=[(a-b)**2,(1-b)**2,(1-a)**2]
    delta=z*max(0,N-sum(d))
    D=sum(d)+delta
    c=[(max(0,D-d[i])/(2*n[i]))**(1/3) for i in (0,1,2)]
    v=[max(0,3*N-3*D-2*n[i]-6*d[i]) for i in range(3)]
    B=3*N+D-sum(c[i]*v[i] for i in range(3))+min(c[i]*min(6*delta,v[i]) for i in range(3))
    if full:print(n,d,c,B)
    return B/N
if __name__=='__main__':
    for j in range(2):
        r=de(bracket,[(-15,0),(-15,0),(0,1)],tol=1e-8,seed=j,popsize=15)
        print(r.fun,r.x)
        bracket(r.x,True)
