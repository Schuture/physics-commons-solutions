"""Optional exact margin used only in warped.md."""
from junction_certificate import det, F
if __name__ == '__main__':
    step=F(1,10**10)
    det(F(23,100)+step,F(3,10),0,[F(3,10)])
    det(F(22,100)+step,0,F(15,100),[F(15,100),0])
