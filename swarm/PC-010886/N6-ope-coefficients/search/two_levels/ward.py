"""Use the stress tensor separately in the even sector, keep every odd state."""
from noiso import *
def gap_tab(L,K,ell,D0,D1,dep,scale=8):
    return even_tab(L,K,ell,F(11,2) if ell==2 else D0,D1,dep,scale)
light.even_tab=gap_tab
frame=(.5165,.518225,1.37,1.415)
def family(i,L=11,he=14,ke=16,J=16):
    for k in (0,1,2,3):
        light.Short=WithoutOdd if k==0 else Short
        ko=[0,0,2,ke][k]
        for j,(c,d) in enumerate([(1.,3.),(1.3,2.),(1.4,1.7),(1.5,1.58)]):
            run(f'w{i}{k}{j}',L,he,ke,ko,frame,(1.05,1.064,c,d),.5,('elo','eup'),J,False,2)
if __name__=='__main__':
    for command in sys.argv[1:]:family(*ast.literal_eval(command))
