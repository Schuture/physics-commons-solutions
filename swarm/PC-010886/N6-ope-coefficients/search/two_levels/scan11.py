from light import *
def main():
    frame=(.5165,.518225,1.37,1.415)
    for i,k in enumerate((0,2,6,12)):
        for j,(a,b) in enumerate([(.5,4.),(1.,3.),(1.3,2.),(1.4,1.8),(1.45,1.7)]):
            run(f'k{i}{j}',9,0,2 if k<=2 else k,k,frame,(1.05,1.064,a,b),.5,('elo','eup'),12,False,2)
if __name__=='__main__':main()
