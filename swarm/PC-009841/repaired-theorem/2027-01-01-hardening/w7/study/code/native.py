"""FFI for the batched power series kernels. Run make first."""
import ctypes as ct
from pathlib import Path
import numpy as np

ptr = ct.c_void_p
integer = ct.c_int
real = ct.c_double
base = Path(__file__).resolve().parent
dll = ct.CDLL(str(base / "libseries.so"))
dll.containment.argtypes = [integer]*3+[real, integer, ptr, ptr]
dll.containment.restype = None
dll.scores.argtypes = [integer]*4+[ptr]*4
dll.scores.restype = None
assert ct.sizeof(ct.c_longdouble) == np.dtype(np.longdouble).itemsize


def address(x):
    assert x.flags.c_contiguous
    return x.ctypes.data


def containment(s, k, nu, N):
    s = np.ascontiguousarray(s, float)
    out = np.empty((len(s), N+2), np.longdouble)
    dll.containment(*s.shape, k, nu, N, address(s), address(out))
    return out


def moment_series(D, N, degree):
    if degree not in (0, 2, 3):
        raise ValueError("use 0, 2 or 3")
    D = np.asarray(D, complex)
    if degree:
        U, s, Vh = np.linalg.svd(D, full_matrices=False)
        normal = np.ascontiguousarray(abs(U)**2)
        anomalous = np.ascontiguousarray((U * s[:, None, :]) * Vh.transpose(0, 2, 1))
    else:
        s = np.linalg.svdvals(D)
        normal = anomalous = np.empty(0)
    out = np.zeros((len(s), 3, N+1))
    squared = np.ascontiguousarray(s*s)
    dll.scores(*s.shape, N, degree, address(squared),
               address(normal), address(anomalous), address(out))
    return out

