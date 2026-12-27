"""Scalar potential for the radial moments used in the wall calculation."""
import math

from scipy import special


# The alternating image series is expanded in x=(r/(2d))^2 at small r.
# Sum_k (-1)^(k-1)/k^(2j+1) is the Dirichlet eta function.
_IMAGE_COEFF = [math.log(2.)] + [
    (-1)**j * math.comb(2*j, j) / 4**j *
    (1.-2.**(-2*j)) * float(special.zeta(2*j+1, 1.))
    for j in range(1, 10)
]


def v_sc_real(r, d=1.):
    """Dual-gated V(r) for positive r. Use a short-distance image expansion.

    The binomial series improves quadrature near r=0, where a fixed
    number of Bessel terms is not uniform in r. Elsewhere the odd K0
    sum is truncated at argument 48, keeping at least its leading term.
    """
    if r <= 0 or d <= 0:
        raise ValueError('require r,d > 0')
    if r <= .2*d:
        x = (r/(2*d))**2
        poly = 0.
        for c in reversed(_IMAGE_COEFF):
            poly = c + x*poly
        return 1/r - poly/d
    z = math.pi*r/(2*d)
    return (2/d) * math.fsum(float(special.k0(m*z))
                             for m in range(1, max(2, int(48./z)+1), 2))
