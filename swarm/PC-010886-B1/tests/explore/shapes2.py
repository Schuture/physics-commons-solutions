from shape import de,exp,np

def bracket(x,full=False):
    a,b,x,y,z=x
    a,b=exp(a),exp(b)
    n=[1,a*a,b*b]
    d=[(a-b)**2+x*4*a*b,(1-b)**2+y*4*b,(1-a)**2+z*4*a]
    c=[((d[i-2]+d[i-1])/(2*n[i]))**(1/3) for i in (0,1,2)]
    N=sum(n)
    D=sum(d)
    B=3*N+D+sum(c[i]*(min(0,2*n[i]+6*d[i]+3*D-3*N)) for i in range(3))
    if full:print(n,d,c,B)
    return B/N
if __name__=='__main__':
    for j in range(4):
        r=de(bracket,[(-15,0),(-15,0),(0,1),(0,1),(0,1)],tol=1e-7,seed=j,popsize=10)
        print(r.fun,r.x)
        bracket(r.x,True)

