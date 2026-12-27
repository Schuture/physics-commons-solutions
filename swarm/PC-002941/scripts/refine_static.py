"""Compare two independent static calculations and a small-frequency limit.
The time-harmonic transverse Galerkin calculation is evaluated at k=.06 and .03.
The static projection uses a cell-centered staircase and drops Nyquist modes.
"""
from stack import np, electrostatic,build_row,step,combined
import time
r=.226
def dynamic(d,k,chi,H,ns):
    rows,P=build_row(d,H,k,r,chi,'E',ns)
    def ef(seq):
        L=combined(rows,seq)
        R=combined(rows,seq[::-1])
        A=step(L,rows[0],R,P)
        return -A[1,0]/np.sqrt(np.linalg.det(A))/k
    return ef([0,0]),ef([0,1])
def main():
    chi=7.
    for d,hs,Hs in [(2,[128,256,512],[16,32,64,112]),(3,[48,64,80,96],[4,6,8,10,12])]:
        print('d',d,'radius',r,'contrast',chi)
        for h in hs:
            C,res=electrostatic(d,r,chi,h,[0,0])
            D,res2=electrostatic(d,r,chi,h,[0,1])
            print('grid',h,'aligned',1+C.mean(),'alternate',1+D.mean(),'gap',(D-C).mean(),'residual',max(res,res2),flush=True)
        for H in Hs:
            for k in [.06,.03]:
                aligned,alt=dynamic(d,k,chi,H,96)
                print('dynamic',H,'k',k,'aligned',aligned,'alternate',alt,'gap',alt-aligned,flush=True)
        print('relative difference of last values',(alt-aligned)/(D-C).mean()-1)
if __name__=='__main__':main()
