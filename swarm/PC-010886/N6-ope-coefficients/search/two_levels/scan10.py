from light import *
def main():
    for i,k in enumerate((0,1,2)):
        for j,(a,b) in enumerate([(.3,4.),(.35,4.4),(.375,4.8),(.4,4.95),(.45,5),(.5,5.5)]):
            run(f'j{i}{j}',11,0,2,k,0,(.963,1.197,a,b),.5,('elo','eup'),12,False,3)
if __name__=='__main__':main()
