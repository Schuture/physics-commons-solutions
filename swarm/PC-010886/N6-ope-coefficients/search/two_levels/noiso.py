"""Do not use any odd primary or the equality of permuted scalar coefficients."""
import light
from light import *
class WithoutOdd(Short):
    def known(self,x,y):
        s=self.s
        s.fill(x,y)
        I=s.even(state(0,0,self.L))[0].sum(axis=0)
        E=(4*R)**y*s.even(block(y,0,self.L,self.K[0]))[0]
        T=s.even(block(3,2,self.L,self.tensor) if self.tensor else state(3,2,self.L))[0]
        return I[:self.n],E[:,:self.n],T[:,:self.n]
def search():
    light.Short=WithoutOdd
    for i,L in enumerate([9,11,13]):
        for j,(c,d) in enumerate([(.01,5.),(.4,4.),(.6,3.5)]):
            run(f'm{i}{j}',L,0,2,0,0,(.963,1.197,c,d),.5,('elo','eup'),12,False,2)
    frame=(.5165,.518225,1.37,1.415)
    for i,L in enumerate([9,11,13]):
        for j,(c,d) in enumerate([(.1,5.),(.5,4.),(1.,3.)]):
            run(f'n{i}{j}',L,0,2,0,frame,(1.05,1.064,c,d),.5,('elo','eup'),12,False,2)
if __name__=='__main__':search()
