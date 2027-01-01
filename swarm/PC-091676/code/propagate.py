"""Independent, periodic NLS solver. Input is the complex waveform only."""
import ctypes as ct
from pathlib import Path
import numpy as np
lib=ct.CDLL(str(Path(__file__).with_name('libpropagate.so').resolve()))
lib.evolve.argtypes=[ct.c_int,np.ctypeslib.ndpointer(np.complex128,flags='C_CONTIGUOUS'),ct.c_double,ct.c_double,ct.c_int,ct.c_int]
lib.evolve.restype=ct.c_int
def evolve(q,dx,time,steps,order=2):
    q=np.array(q,dtype='D',copy=True,order='C')
    assert q.ndim==1 and dx>0 and steps>0 and order in (2,4)
    code=lib.evolve(len(q),q,dx,time,steps,order)
    if code or not np.isfinite(q).all():raise ValueError('evolution error')
    return q
