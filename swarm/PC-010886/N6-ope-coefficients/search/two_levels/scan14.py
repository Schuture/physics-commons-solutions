"""Supplementary bounds on the single-correlator rectangle."""
from noiso import *
def main():
    frame=(.5165,.518225,1.37,1.415)
    for i,L in enumerate((11,13,15)):
        for j,k in enumerate((0,2,6,15)):
            for n,(c,d) in enumerate([(1.1,3.),(1.3,2.5),(1.4,2.),(1.46,1.8)]):
                run(f'r{i}{j}{n}',L,0,max(2,k),k,frame,(1.05,1.064,c,d),.5,('elo','eup'),14,False,2)
if __name__=='__main__':main()
