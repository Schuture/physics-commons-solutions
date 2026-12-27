"""Higher order opposite-sector state sweeps, with spin-two gap."""
from ward import *
if __name__=='__main__':
    for arg in sys.argv[1:]:
        L=int(arg)
        for j,(c,d) in enumerate([(1.45,1.8),(1.475,1.7),(1.42,1.86),(1.48,1.65)]):
            run(f'st{L}_{j}',L,L+3,L+5,L+5,frame,(1.05,1.064,c,d),.5,('elo','eup'),L+5,False,2)
