// GMP acceleration for the exact moment sums, polynomial substitutions,
// interval arithmetic, matrix products and univariate subdivision.
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <gmp.h>
#include <cstring>
#include <memory>
#include <vector>
#include <stdexcept>

namespace {
using size = Py_ssize_t;
struct Int {
    mpz_t z;
    Int() { mpz_init(z); }
    ~Int() { mpz_clear(z); }
    Int(const Int &) = delete;
    Int &operator=(const Int &) = delete;
    void read(PyObject *x) {
        if (!PyLong_CheckExact(x)) throw std::invalid_argument("expected Python ints");
        if (PyObject_IsTrue(x) == 0) {
            mpz_set_ui(z, 0);
            return;
        }
        PyObject *h = PyNumber_ToBase(x, 16);
        if (!h) throw std::bad_alloc();
        const char *p = PyUnicode_AsUTF8(h);
        int failed = !p || mpz_set_str(z, p, 0);
        Py_DECREF(h);
        if (failed) throw std::invalid_argument("integer conversion failed");
    }
    PyObject *write(std::vector<char> &buf) const {
        if (mpz_sgn(z) == 0) return PyLong_FromLong(0);
        buf.resize(mpz_sizeinbase(z, 16) + 2); // including sign and NUL
        mpz_get_str(buf.data(), 16, z);
        return PyLong_FromString(buf.data(), nullptr, 16);
    }
};

struct Mat {
    size h, w;
    std::unique_ptr<Int[]> a;
    Mat(size m, size n) : h(m), w(n), a(new Int[m * n]) {}
    explicit Mat(PyObject *ob) {
        Py_buffer b;
        if (PyObject_GetBuffer(ob, &b, PyBUF_FORMAT | PyBUF_C_CONTIGUOUS) < 0)
            throw std::invalid_argument("expected contiguous object array");
        try {
            if (b.ndim != 2 || !b.format || std::strcmp(b.format, "O") ||
                b.itemsize != sizeof(PyObject *) || b.shape[0] < 1 || b.shape[1] < 1)
                throw std::invalid_argument("expected 2D object array");
            h = b.shape[0];
            w = b.shape[1];
            a.reset(new Int[h * w]);
            auto src = static_cast<PyObject **>(b.buf);
            for (size k = 0; k < h * w; k++)
                a[k].read(src[k]);
        } catch (...) {
            PyBuffer_Release(&b);
            throw;
        }
        PyBuffer_Release(&b);
    }
    PyObject *list() const {
        PyObject *L = PyList_New(h * w);
        if (!L) return nullptr;
        try {
            std::vector<char> buf;
            for (size k = 0; k < h * w; k++) {
                PyObject *v = a[k].write(buf);
                if (!v) {
                    Py_DECREF(L);
                    return nullptr;
                }
                PyList_SET_ITEM(L, k, v);
            }
        } catch (...) {
            Py_DECREF(L);
            throw;
        }
        return L;
    }
};
const char *name = "_intops.Mat";
void dispose(PyObject *cap) { delete static_cast<Mat *>(PyCapsule_GetPointer(cap, name)); }

#define CHECK_EXCEPT                                                                                 \
    catch (const std::exception &e) {                                                                \
        PyErr_SetString(PyExc_ArithmeticError, e.what());                                            \
        return nullptr;                                                                              \
    }
void center(Int *, size, size, PyObject *, PyObject *, size);
PyObject *prepare(PyObject *, PyObject *args) {
    PyObject *a, *b, *d;
    size m;
    if (!PyArg_ParseTuple(args, "OnOO", &a, &m, &b, &d)) return nullptr;
    try {
        std::unique_ptr<Mat> A(new Mat(a));
        if (m) {
            if (m < 0 || A->h % m) throw std::invalid_argument("dimension axis");
            center(A->a.get(), m, A->w, b, d, (A->h / m) * A->w);
        }
        PyObject *cap = PyCapsule_New(A.get(), name, dispose);
        if (cap) A.release();
        return cap;
    }
    CHECK_EXCEPT
}

// Make a dyadic interval table from an exact quadratic-integer table.
// For each power z of D-a separately, U' * scale +/- radius encloses
// 2^shifts[k] * root0 * (A0 + sqrt(2) A1) for each entry in the row group.
// root0=2q, root1=2*floor(q sqrt(2))+1.  All divisions round to zero.
PyObject *compress(PyObject *, PyObject *args) {
    PyObject *cap, *root0, *root1, *powers = nullptr;
    size d, bits;
    if (!PyArg_ParseTuple(args, "OnOOn|O", &cap, &d, &root0, &root1, &bits, &powers)) return nullptr;
    auto A = static_cast<Mat *>(PyCapsule_GetPointer(cap, name));
    if (!A) return nullptr;
    try {
        if (d < 1 || d > A->h / 2 || A->h % (2 * d) || bits < 1)
            throw std::invalid_argument("invalid shape or bit count");
        const size n = A->h / (2 * d), w = A->w, offset = n * d * w;
        std::unique_ptr<Mat> M(new Mat(n * d, w));
        // One unrounded column group at a time. This keeps the large
        // temporary limbs out of the table retained after rounding.
        Mat meta(2, d), scratch(n, w);
        Int r0, r1, big;
        std::vector<size> shifts(w, 0);
        if (powers) {
            if (!PyList_Check(powers) || PyList_GET_SIZE(powers) != w)
                throw std::invalid_argument("column exponents");
            for (size j = 0; j < w; ++j) {
                shifts[j] = PyLong_AsSsize_t(PyList_GET_ITEM(powers, j));
                if (shifts[j] < 0 || shifts[j] > 512) throw std::invalid_argument("column exponent");
            }
        }
        r0.read(root0);
        r1.read(root1);
        size used = 1;
        for (size z = 0; z < d; ++z) {
            auto &scale = meta.a[z].z;
            auto &rad = meta.a[d + z].z;
            size shift = 0;
            for (size i = 0; i < n; ++i)
                for (size k = 0; k < w; ++k) {
                    size t = (i * d + z) * w + k;
                    const auto &a = A->a[t].z;
                    const auto &b = A->a[offset + t].z;
                    auto &m = scratch.a[i * w + k].z;
                    mpz_mul(m, r0.z, a);
                    mpz_addmul(m, r1.z, b);
                    mpz_mul_2exp(m, m, shifts[k]);
                    mpz_mul_2exp(big.z, b, shifts[k]);
                    if (mpz_cmpabs(big.z, rad) > 0) mpz_abs(rad, big.z);
                    size need = static_cast<size>(mpz_sizeinbase(m, 2)) - bits;
                    if (need > shift) shift = need;
                }
            mpz_set_ui(scale, 1);
            mpz_mul_2exp(scale, scale, shift);
            mpz_add(rad, rad, scale);
            mpz_sub_ui(rad, rad, 1);
            for (size i = 0; i < n; ++i)
                for (size k = 0; k < w; ++k) {
                    auto &m = M->a[(i * d + z) * w + k].z;
                    mpz_tdiv_q_2exp(m, scratch.a[i * w + k].z, shift);
                    if (mpz_sgn(m) && i >= used) used = i + 1;
                }
        }
        M->h = used * d; // only zero midpoint rows are dropped
        PyObject *scales = meta.list();
        if (!scales) return nullptr;
        PyObject *mat = PyCapsule_New(M.get(), name, dispose);
        if (!mat) {
            Py_DECREF(scales);
            return nullptr;
        }
        M.release();
        return Py_BuildValue("NnN", mat, used, scales);
    }
    CHECK_EXCEPT
}

PyObject *bound_odd(Mat &, PyObject *);
PyObject *product(PyObject *, PyObject *args) {
    PyObject *cap, *ob, *params = nullptr;
    if (!PyArg_ParseTuple(args, "OO|O", &cap, &ob, &params)) return nullptr;
    auto A = static_cast<Mat *>(PyCapsule_GetPointer(cap, name));
    if (!A) return nullptr;
    try {
        Mat B(ob);
        if (A->w != B.h) throw std::invalid_argument("nonconformable inputs");
        Mat C(A->h, B.w);
        for (size i = 0; i < A->h; i++) {
            Int *c = &C.a[i * B.w];
            for (size k = 0; k < B.h; k++) {
                const auto &x = A->a[i * A->w + k].z;
                if (mpz_sgn(x) == 0) continue;
                Int *b = &B.a[k * B.w];
                for (size j = 0; j < B.w; j++)
                    if (mpz_sgn(b[j].z)) mpz_addmul(c[j].z, x, b[j].z);
            }
        }
        if (params) return bound_odd(C, params);
        return C.list();
    }
    CHECK_EXCEPT
}

// For every line of n coefficients substitute (a+t)/den and multiply
// through by den^(n-1), exactly as in weights.affine with radius 1.
void center(Int *v, size n, size stride, PyObject *ao, PyObject *den, size count) {
    Int a, d;
    a.read(ao);
    d.read(den);
    std::unique_ptr<Int[]> pw(new Int[n]);
    mpz_set_ui(pw[n - 1].z, 1);
    for (size j = n - 1; j > 0; j--)
        mpz_mul(pw[j - 1].z, pw[j].z, d.z);
    for (size i = 0; i < count; i++) {
        Int *p = v + (i / stride) * stride * n + (i % stride);
        for (size j = 0; j < n - 1; j++)
            mpz_mul(p[j * stride].z, p[j * stride].z, pw[j].z);
        for (size k = n - 1; k > 0; k--)
            for (size j = k; j < n; j++)
                mpz_addmul(p[(j - 1) * stride].z, p[j * stride].z, a.z);
    }
}

// Specialized version of domains.odd_bounds. C has axes
// [2, x powers, D powers, p powers].  Return 3 vectors in D:
// the constant lower bound and the two linear coefficients, with
// the factor 2*d still to apply on the x coefficient.
PyObject *bound_odd(Mat &C, PyObject *params) {
    size n;
    PyObject *p, *v, *x, *v2, *mid0, *mid1, *wp, *wx, *wd2;
    int quadratic = 0;
    if (!PyArg_ParseTuple(params, "nOOOOOOOOO|p", &n, &p, &v, &x, &v2, &mid0, &mid1, &wp, &wx, &wd2,
                          &quadratic))
        return nullptr;
    bool rounded = mid0 == Py_None;
    size parts = rounded ? 1 : 2;
    if (n < 1 || n > C.h / parts || C.h % (parts * n) || C.w < 2)
        throw std::invalid_argument("coefficient shape");
    size m = C.h / (parts * n), k = C.w;
    center(C.a.get(), k, 1, p, v, C.h);
    center(C.a.get(), n, m * k, x, v2, parts * m * k);
    Int r0, r1, H, W, Q;
    if (!rounded) {
        r0.read(mid0);
        r1.read(mid1);
    }
    H.read(wp);
    W.read(wx);
    Q.read(wd2);
    Mat out(quadratic ? 6 : 3, m);
    Int loss, row, mid, tmp;
    for (size z = 0; z < m; z++) {
        mpz_set_ui(loss.z, 0);
        for (size i = n - 1; i >= 0; i--) {
            mpz_set_ui(row.z, 0);
            for (size j = k - 1; j >= 0; j--) {
                size ind = (i * m + z) * k + j;
                const auto &a = C.a[ind].z;
                // Horner sum of error radii. Keep total degree one or two.
                mpz_mul(row.z, row.z, H.z);
                if (rounded) {
                    mpz_set(mid.z, a);
                } else {
                    const auto &b = C.a[ind + n * m * k].z;
                    mpz_mul(mid.z, a, r0.z);
                    mpz_addmul(mid.z, b, r1.z);
                    mpz_abs(tmp.z, b);
                    mpz_add(row.z, row.z, tmp.z);
                }
                if (i + j <= 1)
                    mpz_set(out.a[(j + 2 * i) * m + z].z, mid.z);
                else if (quadratic && i + j == 2)
                    mpz_set(out.a[(3 + i) * m + z].z, mid.z);
                else {
                    mpz_abs(tmp.z, mid.z);
                    mpz_add(row.z, row.z, tmp.z);
                }
            }
            mpz_mul(loss.z, loss.z, W.z);
            mpz_add(loss.z, loss.z, row.z);
        }
        mpz_abs(tmp.z, out.a[2 * m + z].z);
        if (!quadratic) mpz_addmul(loss.z, tmp.z, Q.z);
        mpz_sub(out.a[z].z, out.a[z].z, loss.z);
    }
    return out.list();
}

// The same level and moment sums as radial.moments, shifting the cleared
// polynomials to z=D-origin before taking moments. No divisions occur here.
PyObject *build(PyObject *, PyObject *args) {
    PyObject *rows, *origin, *one;
    size N, deg;
    int mixed;
    if (!PyArg_ParseTuple(args, "OnnpOO", &rows, &N, &deg, &mixed, &origin, &one)) return nullptr;
    try {
        if (!PyList_Check(rows)) throw std::invalid_argument("moment list");
        size H = PyList_GET_SIZE(rows);
        long a = PyLong_AsLong(origin);
        if (a < 0 || a > 100 || PyLong_AsLong(one) != 1 || H < 1 || H > 80 || N < 1 || N > 55 ||
            deg < 1 || deg > 256)
            throw std::invalid_argument("moment parameter");
        std::vector<size> start;
        size mon = 0;
        for (size i = 0; i <= N; i++) {
            start.push_back(mon);
            mon += 1 + i / 2;
        }
        size x = mixed ? H : 1, d = deg + N, w = (mixed ? 2 : 1) * mon, part = x * d * w;
        std::unique_ptr<Mat> out(new Mat(2 * x * d, w));
        for (size n = 0; n < H; ++n) {
            PyObject *ao, *bo, *terms;
            if (!PyArg_ParseTuple(PyList_GET_ITEM(rows, n), "OOO", &ao, &bo, &terms)) return nullptr;
            if (!PyList_Check(terms)) throw std::invalid_argument("moment terms");
            size num = PyList_GET_SIZE(terms);
            if (!num) continue;
            Int A, B, B2;
            A.read(ao);
            B.read(bo);
            mpz_mul_ui(B2.z, B.z, 2);
            size nx = mixed ? n + 1 : 1;
            std::vector<std::unique_ptr<Mat>> paths;
            std::vector<unsigned long> J;
            size parity = 0;
            for (size i = 0; i < num; ++i) {
                size j;
                PyObject *coeff;
                if (!PyArg_ParseTuple(PyList_GET_ITEM(terms, i), "nO", &j, &coeff)) return nullptr;
                if (j < 0 || j > 200 || (i && j % 2 != parity) || (!mixed && j % 2))
                    throw std::invalid_argument("moment spin");
                parity = j % 2;
                J.push_back(j * (j + 1));
                paths.emplace_back(new Mat(coeff));
                Mat &M = *paths.back();
                if (M.h != nx || M.w != deg) throw std::invalid_argument("degree of numerator");
                if (a) center(M.a.get(), deg, 1, origin, one, nx);
            }

            // Work one power of x at a time. P(k,u) is the z^k coefficient
            // after multiplying the angular moment by (z+a+n)^u.
            // P(k,u) = P(k-1,u-1) + (a+n)P(k,u-1).
            for (size h = 0; h < nx; ++h)
                for (size b = 0; b <= N / 2; ++b) {
                    Mat base(1, d), power(1, N - 2 * b + 1);
                    for (size i = 0; i < num; ++i)
                        for (size k = 0; k < deg; ++k) {
                            auto &v = paths[i]->a[h * deg + k].z;
                            if (!mpz_sgn(v)) continue;
                            mpz_add(base.a[k].z, base.a[k].z, v);
                            mpz_mul_ui(v, v, J[i]);
                        }
                    Int prev;
                    Int *p = power.a.get();
                    for (size k = 0; k < d - 2 * b; ++k) {
                        mpz_swap(prev.z, p[0].z);
                        mpz_swap(p[0].z, base.a[k].z);
                        for (size u = 0; u + 2 * b <= N; ++u) {
                            if (u) {
                                mpz_addmul_ui(prev.z, p[u - 1].z, a + n);
                                mpz_swap(p[u].z, prev.z);
                            }
                            if (!mpz_sgn(p[u].z)) continue;
                            size col = mon * parity + start[u + 2 * b] + b;
                            size off = (h * d + k) * w + col;
                            mpz_addmul(out->a[off].z, (u % 2 ? B2.z : A.z), p[u].z);
                            mpz_addmul(out->a[part + off].z, (u % 2 ? A.z : B.z), p[u].z);
                        }
                    }
                }
        }
        PyObject *cap = PyCapsule_New(out.get(), name, dispose);
        if (cap) out.release();
        return cap;
    }
    CHECK_EXCEPT
}

// Univariate Bernstein subdivision for one external corner. Exactly the
// transformations of domains.halves, applied to all entries together.
bool line(const Int *A, size dim, size width, size depth) {
    Int ab, sq;
    bool okay = true;
    for (size j = 0; j < width; ++j) {
        bool pass = mpz_sgn(A[j].z) >= 0;
        if (dim == 4 && pass) {
            pass = mpz_sgn(A[width + j].z) >= 0;
            mpz_mul(ab.z, A[j].z, A[width + j].z);
            mpz_mul_2exp(ab.z, ab.z, 2);
            for (size t = 2; t < 4 && pass; ++t) {
                const auto &p = A[t * width + j].z;
                mpz_mul(sq.z, p, p);
                pass = mpz_cmp(ab.z, sq.z) >= 0;
            }
        }
        if (!pass) {
            if (j == 0 || j + 1 == width || depth == 0) return false;
            okay = false;
        }
    }
    if (okay) return true;
    Mat L(dim, width), R(dim, width);
    for (size i = 0; i < dim; ++i) {
        Int *l = &L.a[i * width], *r = &R.a[i * width];
        for (size j = 0; j < width; ++j) {
            mpz_set(l[j].z, A[i * width + j].z);
            mpz_set(r[j].z, A[i * width + j].z);
        }
        for (size k = width - 1; k > 0; --k)
            for (size j = k; j < width; ++j) {
                mpz_add(l[width - j].z, l[width - j].z, l[width - 1 - j].z);
                mpz_add(r[j - 1].z, r[j - 1].z, r[j].z);
            }
        for (size j = 0; j < width; ++j) {
            mpz_mul_2exp(l[j].z, l[j].z, width - 1 - j);
            mpz_mul_2exp(r[j].z, r[j].z, j);
        }
    }
    return line(L.a.get(), dim, width, depth - 1) && line(R.a.get(), dim, width, depth - 1);
}
PyObject *check_line(PyObject *, PyObject *args) {
    PyObject *data;
    size dim, depth;
    if (!PyArg_ParseTuple(args, "Onn", &data, &dim, &depth)) return nullptr;
    try {
        Mat A(data);
        if ((dim != 1 && dim != 4) || A.h % dim || depth < 0 || depth > 40)
            throw std::invalid_argument("invalid line input");
        for (size i = 0; i < A.h; i += dim)
            if (!line(&A.a[i * A.w], dim, A.w, depth)) Py_RETURN_FALSE;
        Py_RETURN_TRUE;
    }
    CHECK_EXCEPT
}

// Used only for generating search data and for diagnostics.
PyObject *entries(PyObject *, PyObject *cap) {
    auto A = static_cast<Mat *>(PyCapsule_GetPointer(cap, name));
    if (!A) return nullptr;
    try {
        return A->list();
    }
    CHECK_EXCEPT
}
// Wire format used *only* for passing computed tables between this process
// and its children. Every element has a two-byte sign-and-length prefix
// followed by the magnitude in little-endian bytes (no bytes for zero).
// Check that each magnitude fits. The checker reads no such tables from disk.
PyObject *pack(PyObject *, PyObject *cap) {
    auto A = static_cast<Mat *>(PyCapsule_GetPointer(cap, name));
    if (!A) return nullptr;
    try {
        const size n = A->h * A->w;
        size total = 0;
        for (size k = 0; k < n; ++k) {
            const auto &x = A->a[k].z;
            size bytes = mpz_sgn(x) ? (mpz_sizeinbase(x, 2) + 7) / 8 : 0;
            if (bytes > 32767 || total > PY_SSIZE_T_MAX - bytes - 2)
                throw std::invalid_argument("table too large");
            total += bytes + 2;
        }
        PyObject *s = PyBytes_FromStringAndSize(nullptr, total);
        if (!s) return nullptr;
        auto p = reinterpret_cast<unsigned char *>(PyBytes_AS_STRING(s));
        for (size k = 0; k < n; ++k) {
            const auto &x = A->a[k].z;
            size_t bytes = 0;
            mpz_export(p + 2, &bytes, -1, 1, 0, 0, x);
            p[0] = bytes & 255;
            p[1] = (bytes >> 8) | ((mpz_sgn(x) < 0) ? 128 : 0);
            p += bytes + 2;
        }
        return Py_BuildValue("nnN", A->h, A->w, s);
    }
    CHECK_EXCEPT
}
PyObject *unpack(PyObject *, PyObject *args) {
    size h, w, n;
    const char *s;
    if (!PyArg_ParseTuple(args, "nny#", &h, &w, &s, &n)) return nullptr;
    try {
        if (h < 1 || w < 1 || h > n / 2 / w) throw std::invalid_argument("invalid dimensions");
        auto p = reinterpret_cast<const unsigned char *>(s);
        auto end = p + n;
        std::unique_ptr<Mat> A(new Mat(h, w));
        for (size k = 0; k < h * w; ++k) {
            if (end - p < 2) throw std::invalid_argument("short table");
            size bytes = p[0] + 256 * (p[1] & 127);
            if (end - p < bytes + 2) throw std::invalid_argument("short integer");
            auto &x = A->a[k].z;
            mpz_import(x, bytes, -1, 1, 0, 0, p + 2);
            if (p[1] & 128) mpz_neg(x, x);
            p += bytes + 2;
        }
        if (p != end) throw std::invalid_argument("long table");
        PyObject *cap = PyCapsule_New(A.get(), name, dispose);
        if (cap) A.release();
        return cap;
    }
    CHECK_EXCEPT
}
PyMethodDef methods[] = {{"pack", pack, METH_O, nullptr},
                         {"unpack", unpack, METH_VARARGS, nullptr},
                         {"entries", entries, METH_O, nullptr},
                         {"prepare", prepare, METH_VARARGS, nullptr},
                         {"compress", compress, METH_VARARGS, nullptr},
                         {"build", build, METH_VARARGS, nullptr},
                         {"product", product, METH_VARARGS, nullptr},
                         {"check_line", check_line, METH_VARARGS, nullptr},
                         {nullptr, nullptr, 0, nullptr}};
PyModuleDef mod = {PyModuleDef_HEAD_INIT, "_intops", nullptr, -1, methods,
                   nullptr, nullptr, nullptr, nullptr};
} // namespace
PyMODINIT_FUNC PyInit__intops() { return PyModule_Create(&mod); }
