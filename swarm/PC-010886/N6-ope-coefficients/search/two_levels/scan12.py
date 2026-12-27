from light import *
def main():
    for i,L in enumerate([11,13,15]):
        for j,(c,d) in enumerate([(.55,3.9),(.6,3.8),(.7,3.7),(.8,3.6),(.9,3.5),(1.,3.3)]):
            run(f'p{i}{j}',L,0,2,0,0,(.963,1.197,c,d),.5,('elo','eup'),12,False,3)
if __name__=='__main__':main()
