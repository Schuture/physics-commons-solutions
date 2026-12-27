#pragma once
// Complex disk centered at a real number. MPFR directed upper bounds on
// radii. Roundoff in midpoint calculations is covered by a fixed inflation.
#include <mpfr.h>
#include <cassert>
#include <cstdlib>
#include <stdexcept>
#include <string>

struct R {
    mpfr_t v;
    R(long x = 0) {
        mpfr_init2(v, 160);
        mpfr_set_si(v, x, MPFR_RNDN);
    }
    R(const R& a) {
        mpfr_init2(v, 160);
        mpfr_set(v, a.v, MPFR_RNDN);
    }
    R& operator=(const R& a) {
        mpfr_set(v, a.v, MPFR_RNDN);
        return *this;
    }
    ~R() { mpfr_clear(v); }
    static R p2(int e) {
        R r;
        mpfr_set_ui_2exp(r.v, 1, e, MPFR_RNDN);
        return r;
    }
    static R exact(std::string s) {
        R r;
        assert(mpfr_set_str(r.v, s.c_str(), 10, MPFR_RNDN) == 0);
        return r;
    }
};
inline bool operator<(const R& a, const R& b) {
    return mpfr_less_p(a.v, b.v);
}
inline bool operator<=(const R& a, const R& b) {
    return mpfr_lessequal_p(a.v, b.v);
}
inline R operator-(const R& a) {
    R r;
    mpfr_neg(r.v, a.v, MPFR_RNDU);
    return r;
}
#define UNARY(fn, lib, mode)                                                                           \
    inline R fn(const R& a) {                                                                          \
        R r;                                                                                           \
        lib(r.v, a.v, mode);                                                                           \
        return r;                                                                                      \
    }
#define BINARY(fn, lib, mode)                                                                          \
    inline R fn(const R& a, const R& b) {                                                              \
        R r;                                                                                           \
        lib(r.v, a.v, b.v, mode);                                                                      \
        return r;                                                                                      \
    }
UNARY(abs, mpfr_abs, MPFR_RNDU)
UNARY(sin, mpfr_sin, MPFR_RNDU)
UNARY(cos, mpfr_cos, MPFR_RNDU)
UNARY(sinh, mpfr_sinh, MPFR_RNDU)
UNARY(exp, mpfr_exp, MPFR_RNDU)
UNARY(asin, mpfr_asin, MPFR_RNDU)
UNARY(sqrt, mpfr_sqrt, MPFR_RNDU)
UNARY(sqrtlo, mpfr_sqrt, MPFR_RNDD)
BINARY(operator+, mpfr_add, MPFR_RNDU)
BINARY(operator-, mpfr_sub, MPFR_RNDU)
BINARY(operator*, mpfr_mul, MPFR_RNDU)
BINARY(operator/, mpfr_div, MPFR_RNDU)
BINARY(addlo, mpfr_add, MPFR_RNDD)
BINARY(sublo, mpfr_sub, MPFR_RNDD)
BINARY(mullo, mpfr_mul, MPFR_RNDD)
#undef UNARY
#undef BINARY

inline void branch(bool ok) {
    if (!ok)
        throw std::domain_error("unresolved analytic branch");
}
const R inflate = R::p2(-110);
struct Disk {
    R m, r;
    Disk(long a = 0) : m(a), r(0) {}
    explicit Disk(const R& x, const R& h = R(0)) : m(x), r(h) {
        assert(mpfr_number_p(x.v) && mpfr_number_p(h.v) && R(0) <= r);
    }
    static Disk rounded(const R& x, const R& h) {
        assert(abs(x) < R::p2(30));
        return Disk(x, h + inflate);
    }
    R bound() const { return abs(m) + r; }
    Disk inverse() const {
        branch(r < m);
        R lo = mullo(m, sublo(m, r));
        return rounded(R(1) / m, r / lo);
    }
};
inline Disk pi_disk() {
    R v;
    mpfr_const_pi(v.v, MPFR_RNDU);
    return Disk::rounded(v, 0);
}
inline Disk operator+(const Disk& x, const Disk& y) {
    return Disk::rounded(x.m + y.m, x.r + y.r);
}
inline Disk operator-(const Disk& x) {
    return Disk(-x.m, x.r);
}
inline Disk operator-(const Disk& x, const Disk& y) {
    return x + (-y);
}
inline Disk operator*(const Disk& x, const Disk& y) {
    return Disk::rounded(x.m * y.m, abs(x.m) * y.r + x.r * y.bound());
}
inline Disk operator/(const Disk& x, const Disk& y) {
    return x * y.inverse();
}
inline Disk cos(const Disk& x) {
    return Disk::rounded(cos(x.m), sinh(x.r));
}
inline Disk sin(const Disk& x) {
    return Disk::rounded(sin(x.m), sinh(x.r));
}
inline Disk sinc(const Disk& x) {
    R a = abs(x.m);
    return Disk::rounded(mpfr_zero_p(a.v) ? R(1) : sin(a) / a, sinh(x.r) / R(2));
}
inline Disk sqrt(const Disk& x) {
    branch(x.r < x.m);
    return Disk::rounded(sqrt(x.m), x.r / addlo(sqrtlo(x.m), sqrtlo(sublo(x.m, x.r))));
}
inline Disk asin(const Disk& x) {
    R m = x.bound();
    branch(m < R(1));
    return Disk::rounded(asin(x.m), x.r / sqrtlo(sublo(R(1), m * m)));
}
