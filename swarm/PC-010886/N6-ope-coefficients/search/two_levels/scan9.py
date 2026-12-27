"""Try no odd assumptions on the small central box, also without stress."""
from light import *
def run9():
    for i,(L,he,ke) in enumerate(((7,10,12),(9,10,12),(9,12,14),(11,12,14),(11,14,16))):
        for k in [0,2]:
            for j,(c,d) in enumerate(((.1,4.),(.5,2.5))):
                run(f'i{i}{k}{j}',L,he,ke,k,1,(1.02,1.1,c,d),.5,('elo','eup'),14,False,1)
if __name__=='__main__':run9()
