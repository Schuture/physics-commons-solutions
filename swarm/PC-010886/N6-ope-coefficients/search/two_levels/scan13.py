"""Improve the standalone proof with just the even scalar and stress primary."""
from noiso import *
def main():
    light.Short=WithoutOdd
    for i,J in enumerate([6,12,16]):
        for j,(c,d) in enumerate([(.05,3.9),(.1,3.85),(.15,3.81),(.2,3.77),(.25,3.7),(.3,3.65)]):
            run(f'q{i}{j}',11,0,2,0,0,(.963,1.197,c,d),.5,('elo','eup'),J,False,3)
if __name__=='__main__':main()
