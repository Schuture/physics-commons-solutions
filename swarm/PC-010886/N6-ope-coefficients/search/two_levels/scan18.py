"""Try relaxing the εε spin-two gap and scalar gap together, with or without the Ward direction."""
from ss_only import *
def sweep(L,n,pairs):
    real=s.setup
    real(L)
    s.setup=lambda *args:None
    for a,c,T in pairs:
        setup(L,a,T,c)
        tasks=[]
        for i,(e,f) in enumerate([(1.,2.),(1.45,1.7),(1.48,1.6),(1.49,1.58),(1.5,1.56)]):
            tasks.append((f'flex{L}_{T}_{int(a*1000)}_{int(10*c)}_{i}',s.frame,(1.05,1.064,e,f),('elo','eup')))
        batch(n,tasks)
if __name__=='__main__':
    L,n=map(int,sys.argv[1:3])
    sweep(L,n,__import__('ast').literal_eval(sys.argv[3]))
