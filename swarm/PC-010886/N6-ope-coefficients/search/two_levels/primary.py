"""Try using just the even scalar primary on a preliminary rectangle."""
from noiso import *
def isol(L,even,H,Jo,d,ko):
    s=inspect.getsource(high)
    s=s.replace('if H>0: lo=max(H,j+.5)','if not even: lo=limit(j,ko,gap)\n        elif H>0: lo=max(H,j+.5)')
    s=s.replace('even and j==2: lo=5','even and j==2: lo=2.+ymin')
    g=vars(hunt).copy()
    g.update(gap=d,ko=ko,limit=limit,ymin=ymin)
    exec(s,g)
    return g['high'](L,even,H,Jo,dep=4,depth_inf=2)
def main():
    global ymin
    light.highs=isol
    for i,b in enumerate([(.5165,.518225,1.37,1.415),frames[0]]):
        ymin=b[2]
        bd=[(1.05,1.064,.05,8.),(.93,1.199,.01,8.)][i]
        for j,L in enumerate((7,9,11)):
            for k in range(4):
                light.Short=WithoutOdd if k==0 else Short
                ko=[0,0,2,10][k]
                gap=.5 if k<3 else 3
                m=('slo','sup','elo','eup') if k==0 else ('elo','eup')
                run(f'y{i}{j}{k}',L,0,0,ko,b,bd,gap,m,12,False,2)
if __name__=='__main__':main()
