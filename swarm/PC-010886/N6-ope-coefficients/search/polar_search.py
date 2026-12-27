"""Search for lower and upper bounds in polar coordinates of the mixed scalar."""
from aggregate12 import *
def explore(plan):
    old=plan.combination
    b=old.domain
    k=len(b)//2
    origin=np.array([1.05185373,1.53244304])
    v=origin/np.linalg.norm(origin)
    d=np.zeros((2,k));d[1,2:4]=v;d[0,2:4]=[-v[1],v[0]]
    choices={str(2*i+j):d[i]*(2*j-1) for i,j in product(range(2),repeat=2)}
    names=old.names
    allowed={e.identify(label) for label,(row,mode,c,gap) in plan.jobs[plan.start:] if gap==plan.threshold}
    grid={key:q for key,q in gather(b).items() if key in allowed}
    for items in (names,allowed):
        rows={key:q for key,q in grid.items() if key in items}
        print('rows',len(rows))
        w=lp(rows,b,choices,False)
        for j in range(2):
            bottom=-w[str(j*2)][0]
            top=w[str(j*2+1)][0]
            print('min max',j,bottom,top,'width',top-bottom)
            limits=plan.bounds
            allcorners=[d[j,2]*float(t)+d[j,3]*float(u) for t,u in product(limits[:2],limits[2:])]
            print('box',min(allcorners),max(allcorners),'width',max(allcorners)-min(allcorners))
            print('witnesses',sorted({s for i in (2*j,2*j+1) for s in w[str(i)][2]}))
def main():
    with redirect_stdout(io.StringIO()):
        a=original([])
        b=no_gap([])
    for p in (a,b):explore(p)
if __name__=='__main__':main()
