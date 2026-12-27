"""Permit additional odd scalars down to unitarity. Test full controls."""
from light import *
def run8():
    jobs=[]
    for L in (7,9,11):
        for k in (0,1,2):
            for c,d in ((.01,5.),(.15,3.5),(.25,3.)):
                jobs.append((L,0,2,k,0,(.963,1.197,c,d),.5,('elo','eup'),12,False,2))
    for i,q in enumerate(jobs):run('h%02d'%i,*q)
if __name__=='__main__':run8()
