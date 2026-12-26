"""Python ctypes wrapper for libspchol_z.so + exact 2D/3D nested dissection ordering."""
import ctypes, os
import numpy as np
import scipy.sparse as sp

_LIB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "libspchol_z.so")
_lib = ctypes.CDLL(_LIB_PATH)

_c_int_p = ctypes.POINTER(ctypes.c_int)
_c_dbl_p = ctypes.POINTER(ctypes.c_double)

_lib.spchol_create.argtypes = [ctypes.c_int, ctypes.c_int, _c_int_p, _c_int_p, _c_int_p]
_lib.spchol_create.restype = ctypes.c_void_p
_lib.spchol_free.argtypes = [ctypes.c_void_p]
_lib.spchol_free.restype = None
_lib.spchol_nnzL.argtypes = [ctypes.c_void_p]
_lib.spchol_nnzL.restype = ctypes.c_int
_lib.spchol_max_col.argtypes = [ctypes.c_void_p]
_lib.spchol_max_col.restype = ctypes.c_int
_lib.spchol_factor.argtypes = [
    ctypes.c_void_p, _c_dbl_p, _c_dbl_p,
    ctypes.c_double, ctypes.c_double, _c_dbl_p, _c_dbl_p
]
_lib.spchol_factor.restype = ctypes.c_int
_lib.spchol_solve.argtypes = [ctypes.c_void_p, _c_dbl_p, _c_dbl_p, _c_dbl_p, _c_dbl_p]
_lib.spchol_solve.restype = None
_lib.spchol_selinv.argtypes = [ctypes.c_void_p]
_lib.spchol_selinv.restype = None
_lib.spchol_extract_orig_inv.argtypes = [ctypes.c_void_p, _c_dbl_p, _c_dbl_p]
_lib.spchol_extract_orig_inv.restype = None
_lib.spchol_batch_quad_inv.argtypes = [
    ctypes.c_void_p, ctypes.c_int,
    _c_int_p, _c_int_p, _c_dbl_p, _c_dbl_p,
    _c_int_p, _c_int_p, _c_dbl_p, _c_dbl_p,
    _c_dbl_p, _c_dbl_p, _c_dbl_p,
]
_lib.spchol_batch_quad_inv.restype = None
_lib.spchol_certify_residual.argtypes = [ctypes.c_void_p, _c_dbl_p, _c_dbl_p, ctypes.c_double]
_lib.spchol_certify_residual.restype = ctypes.c_double


def nested_dissection_2d(nx, ny, sep_width=2):
    """
    Exact recursive geometric nested dissection for a 2D nx x ny grid
    with distance-2 (13-point) stencil (separator width = 2 layers!).
    Returns perm of length nx*ny such that perm[new_i] = old_i (ix*ny + iy).
    Separators are ordered LAST (bottom-up postorder).
    """
    out = []

    def rec(x0, x1, y0, y1):
        wx, wy = x1 - x0, y1 - y0
        if wx <= 0 or wy <= 0:
            return
        if max(wx, wy) <= sep_width + 2:
            for ix in range(x0, x1):
                for iy in range(y0, y1):
                    out.append(ix * ny + iy)
            return
        if wx >= wy:
            xm = x0 + (wx - sep_width) // 2
            rec(x0, xm, y0, y1)
            rec(xm + sep_width, x1, y0, y1)
            for ix in range(xm, xm + sep_width):
                for iy in range(y0, y1):
                    out.append(ix * ny + iy)
        else:
            ym = y0 + (wy - sep_width) // 2
            rec(x0, x1, y0, ym)
            rec(x0, x1, ym + sep_width, y1)
            for ix in range(x0, x1):
                for iy in range(ym, ym + sep_width):
                    out.append(ix * ny + iy)

    rec(0, nx, 0, ny)
    perm = np.array(out, dtype=np.int32)
    assert len(perm) == nx * ny and len(np.unique(perm)) == nx * ny
    return perm


def nested_dissection_3d(nx, ny, nz, sep_width=2):
    """Geometric nested dissection for a 3D nx x ny x nz grid with distance-2 stencil."""
    out = []

    def rec(x0, x1, y0, y1, z0, z1):
        wx, wy, wz = x1 - x0, y1 - y0, z1 - z0
        if wx <= 0 or wy <= 0 or wz <= 0:
            return
        m = max(wx, wy, wz)
        if m <= sep_width + 2:
            for ix in range(x0, x1):
                for iy in range(y0, y1):
                    for iz in range(z0, z1):
                        out.append((ix * ny + iy) * nz + iz)
            return
        if wx == m:
            xm = x0 + (wx - sep_width) // 2
            rec(x0, xm, y0, y1, z0, z1)
            rec(xm + sep_width, x1, y0, y1, z0, z1)
            for ix in range(xm, xm + sep_width):
                for iy in range(y0, y1):
                    for iz in range(z0, z1):
                        out.append((ix * ny + iy) * nz + iz)
        elif wy == m:
            ym = y0 + (wy - sep_width) // 2
            rec(x0, x1, y0, ym, z0, z1)
            rec(x0, x1, ym + sep_width, y1, z0, z1)
            for ix in range(x0, x1):
                for iy in range(ym, ym + sep_width):
                    for iz in range(z0, z1):
                        out.append((ix * ny + iy) * nz + iz)
        else:
            zm = z0 + (wz - sep_width) // 2
            rec(x0, x1, y0, y1, z0, zm)
            rec(x0, x1, y0, y1, zm + sep_width, z1)
            for ix in range(x0, x1):
                for iy in range(y0, y1):
                    for iz in range(zm, zm + sep_width):
                        out.append((ix * ny + iy) * nz + iz)

    rec(0, nx, 0, ny, 0, nz)
    perm = np.array(out, dtype=np.int32)
    assert len(perm) == nx * ny * nz and len(np.unique(perm)) == nx * ny * nz
    return perm


class SparseHermitianLDL:
    def __init__(self, M_csc_pattern, perm=None):
        """
        M_csc_pattern: scipy sparse matrix whose union of nonzeros defines the
        Hermitian sparsity pattern (we extract lower triangle + diagonal).
        """
        M_tril = sp.tril(M_csc_pattern, format="csc")
        M_tril.sum_duplicates()
        M_tril.sort_indices()
        self.n = M_tril.shape[0]
        self.indptr = np.ascontiguousarray(M_tril.indptr, dtype=np.int32)
        self.indices = np.ascontiguousarray(M_tril.indices, dtype=np.int32)
        self.nnz_orig = len(self.indices)
        if perm is None:
            perm = np.arange(self.n, dtype=np.int32)
        self.perm = np.ascontiguousarray(perm, dtype=np.int32)
        self._ctx = _lib.spchol_create(
            self.n, self.nnz_orig,
            self.indptr.ctypes.data_as(_c_int_p),
            self.indices.ctypes.data_as(_c_int_p),
            self.perm.ctypes.data_as(_c_int_p),
        )
        if not self._ctx:
            raise MemoryError("spchol_create failed")
        self.nnzL = _lib.spchol_nnzL(self._ctx)
        self.max_col = _lib.spchol_max_col(self._ctx)
        self._val_re = np.zeros(self.nnz_orig, dtype=np.float64)
        self._val_im = np.zeros(self.nnz_orig, dtype=np.float64)

    def __del__(self):
        if getattr(self, "_ctx", None):
            _lib.spchol_free(self._ctx)
            self._ctx = None

    def factor_values(self, val_re, val_im, shift=0.0, piv_tol=0.0):
        logdet = ctypes.c_double(0.0)
        min_d = ctypes.c_double(0.0)
        bad = _lib.spchol_factor(
            self._ctx,
            val_re.ctypes.data_as(_c_dbl_p),
            val_im.ctypes.data_as(_c_dbl_p),
            float(shift), float(piv_tol),
            ctypes.byref(logdet), ctypes.byref(min_d),
        )
        return (bad == -1), logdet.value, min_d.value, bad

    def factor(self, M_csc, shift=0.0, piv_tol=0.0):
        # Caller guarantees M_csc has same lower-tri pattern (use pre-mapped arrays in fast loop!)
        M_tril = sp.tril(M_csc, format="csc")
        M_tril.sort_indices()
        assert np.array_equal(M_tril.indptr, self.indptr) and np.array_equal(M_tril.indices, self.indices)
        vr = np.ascontiguousarray(M_tril.data.real, dtype=np.float64)
        vi = np.ascontiguousarray(M_tril.data.imag, dtype=np.float64)
        self._val_re, self._val_im = vr, vi
        return self.factor_values(vr, vi, shift=shift, piv_tol=piv_tol)

    def solve(self, b):
        b = np.ascontiguousarray(b, dtype=np.complex128)
        br = np.ascontiguousarray(b.real, dtype=np.float64)
        bi = np.ascontiguousarray(b.imag, dtype=np.float64)
        xr = np.empty(self.n, dtype=np.float64)
        xi = np.empty(self.n, dtype=np.float64)
        _lib.spchol_solve(
            self._ctx,
            br.ctypes.data_as(_c_dbl_p), bi.ctypes.data_as(_c_dbl_p),
            xr.ctypes.data_as(_c_dbl_p), xi.ctypes.data_as(_c_dbl_p),
        )
        return xr + 1j * xi

    def selinv(self):
        _lib.spchol_selinv(self._ctx)

    def extract_orig_inv(self):
        ir = np.empty(self.nnz_orig, dtype=np.float64)
        ii = np.empty(self.nnz_orig, dtype=np.float64)
        _lib.spchol_extract_orig_inv(
            self._ctx,
            ir.ctypes.data_as(_c_dbl_p), ii.ctypes.data_as(_c_dbl_p),
        )
        return ir + 1j * ii

    def batch_quad_inv(self, p0, idx0, r0_re, r0_im, p1, idx1, r1_re, r1_im, sc_re, sc_im):
        K = len(sc_re)
        out = np.empty(K, dtype=np.float64)
        _lib.spchol_batch_quad_inv(
            self._ctx, K,
            p0.ctypes.data_as(_c_int_p), idx0.ctypes.data_as(_c_int_p),
            r0_re.ctypes.data_as(_c_dbl_p), r0_im.ctypes.data_as(_c_dbl_p),
            p1.ctypes.data_as(_c_int_p), idx1.ctypes.data_as(_c_int_p),
            r1_re.ctypes.data_as(_c_dbl_p), r1_im.ctypes.data_as(_c_dbl_p),
            sc_re.ctypes.data_as(_c_dbl_p), sc_im.ctypes.data_as(_c_dbl_p),
            out.ctypes.data_as(_c_dbl_p),
        )
        return out

    def certify_residual(self, val_re, val_im, shift):
        return _lib.spchol_certify_residual(
            self._ctx,
            val_re.ctypes.data_as(_c_dbl_p),
            val_im.ctypes.data_as(_c_dbl_p),
            float(shift),
        )


# Same lower-triangular storage as SparseHermitianLDL. Complex arrays hold
# interleaved binary64 real/imaginary parts (C99 double complex).
_nd = np.ctypeslib.ndpointer
_i = _nd(np.int32, 1, flags='C')
_d = _nd(np.float64, 1, flags='C')
_z = _nd(np.complex128, 1, flags='C')
_lib.reduced_product.argtypes = [
    ctypes.c_int,_i,_i,_z,_z,_i,_i,_i,_z,_d,_d,_z,ctypes.c_int]
_lib.reduced_product.restype = ctypes.c_int
_lib.reduced_direction.argtypes = [
    ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_int,
    _d,_d,_d,ctypes.c_double,_d,_d]
_lib.reduced_direction.restype = None


class ReducedMatrix:
    """Fixed pattern of Herm(A^H diag(d) B), A and B complex symmetric."""
    def __init__(self,A,B,order):
        A.sort_indices()
        B.sort_indices()
        if not (np.array_equal(A.indices,B.indices)
                and np.array_equal(A.indptr,B.indptr)
                and (A-A.T).nnz==0 and (B-B.T).nnz==0):
            raise ValueError("inconsistent or asymmetric reduced operators")
        self.n = n = A.shape[0]
        pat = A.copy()
        pat.data[:] = 1
        L = SparseHermitianLDL(pat.T@pat,order)
        self.ldl = L
        self.args = (n,A.indptr,A.indices,A.data,B.data,L.indptr,L.indices,
                     np.empty(n,dtype=np.int32))
        self.hr = np.empty(L.nnz_orig)
        self.hm = np.empty(L.nnz_orig)
        self.tr = np.empty(n,complex)

    def factor(self,d):
        if len(d)!=self.n or _lib.reduced_product(*self.args,d,self.hr,self.hm,self.tr,0):
            raise ValueError("invalid assembly pattern")
        return self.ldl.factor_values(self.hr,self.hm)

    def traces(self,d):
        self.ldl.selinv()
        z = self.ldl.extract_orig_inv()
        if len(d)!=self.n or _lib.reduced_product(*self.args,d,z.real.copy(),z.imag.copy(),self.tr,1):
            raise ValueError("invalid trace pattern")
        return self.tr


class History:
    """Curvature pairs and direction for L-BFGS."""
    def __init__(self,n,keep):
        self.n,self.keep = n,keep
        self.S,self.Y = np.empty((2,keep,n))
        self.r,self.a = np.empty((2,keep))
        self.clear()

    def clear(self):
        self.used = self.next = 0
        self.scale = 1.

    def update(self,s,y):
        sy = np.dot(s,y)
        if sy > 1.e-14*np.dot(s,s):
            self.S[self.next] = s
            self.Y[self.next] = y
            self.r[self.next] = 1./sy
            self.scale = sy/np.dot(y,y)
            self.next = (self.next+1)%self.keep
            self.used = min(self.used+1,self.keep)

    def direction(self,grad):
        q = -np.ascontiguousarray(grad,dtype=float)
        if q.shape!=(self.n,):
            raise ValueError("wrong gradient length")
        _lib.reduced_direction(self.n,self.keep,self.used,self.next,
                               self.S.ravel(),self.Y.ravel(),self.r,self.scale,self.a,q)
        return q
