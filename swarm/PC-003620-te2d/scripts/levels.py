"""Numerical figure for angles.md. Sorted level labels are one-based."""
import numpy as np

def angular_levels(n=81):
    h=np.pi/n
    r=np.sqrt(1+.259*h*h)
    m=np.arange(2*n)
    k=(n-1)//2
    t=.3*(-1)**m*np.sign(np.cos(h*m))
    tm=t.copy()
    tm[[k-1,k+1,-k-1,-k+1]]-=.3
    def te(v):return (np.roll(v,1)+np.roll(v,-1))/2
    roll=np.roll(np.eye(2*n),1,axis=1)
    for j in range(161):
        b=j/400
        x=b*h/r
        diagonal=.259+x*x
        hopping=(roll+roll.T)*b
        res=[b]
        for v in (te(t),te(tm),tm):
            ev=np.linalg.eigvalsh(hopping+np.diag(diagonal+v))
            if j%40==0:
                # Also form the angular matrix in the vertex coordinates.
                circ=np.fft.ifft(v)[m[:,None]-m].real
                D=.259+x*x+2*b*np.cos(m*h)
                alt=np.linalg.eigvalsh(circ+np.diag(D))
                assert np.max(abs(alt-ev))<1.e-13
            res.extend(ev[n-4:n])
        yield res

def main():
    v=np.array(list(angular_levels()))
    assert np.min(v[:,8])>.22 and np.min(v[:,12])>.23
    assert np.max(v[:,[7,11]])<-.04
    assert np.all(v[0,2:4]>0) and np.all(v[100,2:4]<0)
    flip=lambda j:np.flatnonzero(v[:,j]<0)[0]
    assert flip(2)==flip(3)
    print('# N = 81. Unit phases. Offset points along the first coordinate axis.')
    print('# b, then sorted levels N-3 through N for original TE, corrected TE and corrected TM')
    print('# Original TE levels N-2 and N-1 first negative on this grid at',v[flip(2),0])
    for row in v:
        print(' '.join('%.8f'%e for e in row))

if __name__=='__main__':main()
