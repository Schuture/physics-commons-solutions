"""Smooth finite-temperature scalar potentials in d=3 for PC-003818."""

import numpy as np


class SingleFieldCubicQuartic:
    """V(phi) = 0.5*m^2*phi^2 - (a/3)*phi^3 + (lam/4)*phi^4.

    Thin-wall limit is approached as delta = 1 - 9*lam*m^2/(2*a^2) -> 0+,
    where the two minima phi_f=0 and phi_t=(a + sqrt(a^2 - 4*lam*m^2))/(2*lam)
    become nearly degenerate.
    """

    def __init__(self, m=1.0, a=2.4, lam=0.5):
        self.nf = 1
        self.m = float(m)
        self.a = float(a)
        self.lam = float(lam)
        self.phi_f = np.array([0.0])

    def V(self, phi):
        x = phi[..., 0]
        return 0.5 * self.m**2 * x**2 - (self.a / 3.0) * x**3 + 0.25 * self.lam * x**4

    def grad(self, phi):
        x = phi[..., 0]
        return (self.m**2 * x - self.a * x**2 + self.lam * x**3)[..., None]

    def hess(self, phi):
        x = phi[..., 0]
        return (self.m**2 - 2.0 * self.a * x + 3.0 * self.lam * x**2)[..., None, None]


class ThinWallQuartic:
    """Exact parameterization from Ivanov-Matteini-Nemevsek-Ubaldi (arXiv:2202.04498):
       V(phi) = (lam/4)*(phi^2 - v^2)^2 + eps*(phi - v)/(2v) * (something)?
       Use the symmetric double well with linear tilt, shifted so FV is near phi=0:
       V(s) = (1/8)*(s^2 - 1)^2 - (alpha/2)*(s + 1)  (Wait: at alpha=0, minima at s=-1, +1, m^2 = 1!)
       Let's match Eq. (6.9) of 2202.04498 exactly by shifting FV to 0:
       For V(u) = 0.5*m^2*u^2 - (a/3)*u^3 + (lam/4)*u^4, rewrite around barrier midpoint:
       alpha_split = (2/9)*(a^2/lam) - m^2; let's compute Delta directly in script from exact 2202.04498 def!
    """

    def __init__(self, eps_tilt=0.05):
        self.nf = 1
        self.eps = float(eps_tilt)
        # V(s) = 0.125*(s^2 - 1)^2 - eps*(s + 1), with FV shifted to exact minimum s_f
        roots = np.roots([0.5, 0.0, -0.5, -self.eps])
        real_r = np.sort(roots[np.abs(roots.imag) < 1e-12].real)
        self.s_f = float(real_r[0])  # near -1
        self.s_t = float(real_r[-1])  # near +1
        self.V_f = float(0.125 * (self.s_f**2 - 1.0)**2 - self.eps * (self.s_f + 1.0))
        self.phi_f = np.array([0.0])

    def V(self, phi):
        s = phi[..., 0] + self.s_f
        return 0.125 * (s**2 - 1.0)**2 - self.eps * (s + 1.0) - self.V_f

    def grad(self, phi):
        s = phi[..., 0] + self.s_f
        return (0.5 * s * (s**2 - 1.0) - self.eps)[..., None]

    def hess(self, phi):
        s = phi[..., 0] + self.s_f
        return (0.5 * (3.0 * s**2 - 1.0))[..., None, None]


class DecoupledTwoField:
    """Two-field potential where fluctuations factorize in unrotated basis,
    optionally rotated by a constant SO(2) angle theta to create a dense
    non-diagonal Hessian W(r) whose determinant is strictly invariant!

    In unrotated coords (u, v):
      V(u, v) = 0.5*m1^2*u^2 - (a/3)*u^3 + (lam/4)*u^4 + 0.5*(m2^2 + g_portal*u^2)*v^2 + (lam2/4)*v^4
    Along the bounce (u_b(r), 0), W(r) = diag(V1''(u_b), m2^2 + g_portal*u_b^2).
    """

    def __init__(self, m1=1.0, a=2.4, lam=0.5, m2=1.4, g_portal=0.6, lam2=0.5, theta=0.0):
        self.nf = 2
        self.m1, self.a, self.lam = float(m1), float(a), float(lam)
        self.m2, self.g_portal, self.lam2 = float(m2), float(g_portal), float(lam2)
        self.theta = float(theta)
        c, s = np.cos(self.theta), np.sin(self.theta)
        self.R = np.array([[c, -s], [s, c]])  # phi = R @ [u, v]
        self.phi_f = np.zeros(2)

    def _to_uv(self, phi):
        return phi @ self.R  # [u, v] = phi @ R since R^T @ phi

    def V(self, phi):
        uv = self._to_uv(phi)
        u, v = uv[..., 0], uv[..., 1]
        return (0.5 * self.m1**2 * u**2 - (self.a / 3.0) * u**3 + 0.25 * self.lam * u**4
                + 0.5 * (self.m2**2 + self.g_portal * u**2) * v**2 + 0.25 * self.lam2 * v**4)

    def grad(self, phi):
        uv = self._to_uv(phi)
        u, v = uv[..., 0], uv[..., 1]
        gu = self.m1**2 * u - self.a * u**2 + self.lam * u**3 + self.g_portal * u * v**2
        gv = (self.m2**2 + self.g_portal * u**2) * v + self.lam2 * v**3
        guv = np.stack([gu, gv], axis=-1)
        return guv @ self.R.T

    def hess(self, phi):
        uv = self._to_uv(phi)
        u, v = uv[..., 0], uv[..., 1]
        Huv = np.zeros(phi.shape[:-1] + (2, 2))
        Huv[..., 0, 0] = self.m1**2 - 2.0 * self.a * u + 3.0 * self.lam * u**2 + self.g_portal * v**2
        Huv[..., 1, 1] = self.m2**2 + self.g_portal * u**2 + 3.0 * self.lam2 * v**2
        Huv[..., 0, 1] = Huv[..., 1, 0] = 2.0 * self.g_portal * u * v
        return np.einsum("ia,...ab,jb->...ij", self.R, Huv, self.R)


class PolyTwoField:
    """General renormalizable 2-field finite-T potential:
       V = 0.5*m1^2*x^2 + 0.5*m2^2*y^2 - (a1/3)*x^3 - (a2/3)*y^3 - c1*x^2*y - c2*x*y^2
           + (l1/4)*x^4 + (l2/4)*y^4 + (l12/2)*x^2*y^2
    """

    def __init__(self, m1, m2, a1, a2, c1, c2, l1, l2, l12, name="Poly2"):
        self.nf = 2
        self.name = name
        self.p = tuple(float(v) for v in (m1, m2, a1, a2, c1, c2, l1, l2, l12))
        self.phi_f = np.zeros(2)

    def V(self, phi):
        m1, m2, a1, a2, c1, c2, l1, l2, l12 = self.p
        x, y = phi[..., 0], phi[..., 1]
        return (0.5 * m1**2 * x**2 + 0.5 * m2**2 * y**2
                - (a1 / 3.0) * x**3 - (a2 / 3.0) * y**3 - c1 * x**2 * y - c2 * x * y**2
                + 0.25 * l1 * x**4 + 0.25 * l2 * y**4 + 0.5 * l12 * x**2 * y**2)

    def grad(self, phi):
        m1, m2, a1, a2, c1, c2, l1, l2, l12 = self.p
        x, y = phi[..., 0], phi[..., 1]
        gx = m1**2 * x - a1 * x**2 - 2.0 * c1 * x * y - c2 * y**2 + l1 * x**3 + l12 * x * y**2
        gy = m2**2 * y - a2 * y**2 - c1 * x**2 - 2.0 * c2 * x * y + l2 * y**3 + l12 * x**2 * y
        return np.stack([gx, gy], axis=-1)

    def hess(self, phi):
        m1, m2, a1, a2, c1, c2, l1, l2, l12 = self.p
        x, y = phi[..., 0], phi[..., 1]
        H = np.zeros(phi.shape[:-1] + (2, 2))
        H[..., 0, 0] = m1**2 - 2.0 * a1 * x - 2.0 * c1 * y + 3.0 * l1 * x**2 + l12 * y**2
        H[..., 1, 1] = m2**2 - 2.0 * a2 * y - 2.0 * c2 * x + 3.0 * l2 * y**2 + l12 * x**2
        H[..., 0, 1] = H[..., 1, 0] = -2.0 * c1 * x - 2.0 * c2 * y + 2.0 * l12 * x * y
        return H


class PolyThreeField:
    """Smooth 3-field finite-T potential with non-commuting 3x3 Hessian W(r).
       V = 0.5*(m1^2 x^2 + m2^2 y^2 + m3^2 z^2)
           - (a1/3) x^3 - c12 x^2 y - c23 y^2 z - c13 x z^2 - c123 x y z
           + 0.25*(l1 x^4 + l2 y^4 + l3 z^4) + 0.5*(l12 x^2 y^2 + l23 y^2 z^2 + l13 x^2 z^2)
    """

    def __init__(self, m=(1.0, 1.35, 1.7), a1=1.9, c12=0.9, c23=0.5, c13=0.35, c123=0.6,
                 lam=(0.5, 0.5, 0.5), lmix=(0.2, 0.2, 0.2)):
        self.nf = 3
        self.m = tuple(float(v) for v in m)
        self.a1 = float(a1)
        self.c12, self.c23, self.c13, self.c123 = map(float, (c12, c23, c13, c123))
        self.lam = tuple(float(v) for v in lam)
        self.lmix = tuple(float(v) for v in lmix)
        self.phi_f = np.zeros(3)

    def V(self, phi):
        m1, m2, m3 = self.m
        l1, l2, l3 = self.lam
        l12, l23, l13 = self.lmix
        x, y, z = phi[..., 0], phi[..., 1], phi[..., 2]
        return (0.5 * (m1**2 * x**2 + m2**2 * y**2 + m3**2 * z**2)
                - (self.a1 / 3.0) * x**3
                - self.c12 * x**2 * y - self.c23 * y**2 * z - self.c13 * x * z**2 - self.c123 * x * y * z
                + 0.25 * (l1 * x**4 + l2 * y**4 + l3 * z**4)
                + 0.5 * (l12 * x**2 * y**2 + l23 * y**2 * z**2 + l13 * x**2 * z**2))

    def grad(self, phi):
        m1, m2, m3 = self.m
        l1, l2, l3 = self.lam
        l12, l23, l13 = self.lmix
        x, y, z = phi[..., 0], phi[..., 1], phi[..., 2]
        gx = (m1**2 * x - self.a1 * x**2 - 2*self.c12*x*y - self.c13*z**2 - self.c123*y*z
              + l1*x**3 + l12*x*y**2 + l13*x*z**2)
        gy = (m2**2 * y - self.c12*x**2 - 2*self.c23*y*z - self.c123*x*z
              + l2*y**3 + l12*x**2*y + l23*y*z**2)
        gz = (m3**2 * z - self.c23*y**2 - 2*self.c13*x*z - self.c123*x*y
              + l3*z**3 + l23*y**2*z + l13*x**2*z)
        return np.stack([gx, gy, gz], axis=-1)

    def hess(self, phi):
        m1, m2, m3 = self.m
        l1, l2, l3 = self.lam
        l12, l23, l13 = self.lmix
        x, y, z = phi[..., 0], phi[..., 1], phi[..., 2]
        H = np.zeros(phi.shape[:-1] + (3, 3))
        H[..., 0, 0] = m1**2 - 2*self.a1*x - 2*self.c12*y + 3*l1*x**2 + l12*y**2 + l13*z**2
        H[..., 1, 1] = m2**2 - 2*self.c23*z + 3*l2*y**2 + l12*x**2 + l23*z**2
        H[..., 2, 2] = m3**2 - 2*self.c13*x + 3*l3*z**2 + l23*y**2 + l13*x**2
        H[..., 0, 1] = H[..., 1, 0] = -2*self.c12*x - self.c123*z + 2*l12*x*y
        H[..., 0, 2] = H[..., 2, 0] = -2*self.c13*z - self.c123*y + 2*l13*x*z
        H[..., 1, 2] = H[..., 2, 1] = -2*self.c23*y - self.c123*x + 2*l23*y*z
        return H


class Z2ThreeFieldTrap:
    """3-field Z2-symmetric (z -> -z) potential illustrating binormal / invariant-subspace trapping
    and index-2 saddle entrapment.

    In the z = 0 plane, V reduces to a 2-field curved potential admitting an O(3) bounce phi_2d(r).
    Choosing m3^2 - g_z*(x^2 + y^2) sufficiently negative along the bubble interior makes the
    z=0 bounce an index-2 saddle while a true lower-action index-1 bounce breaks Z2 (z != 0).
    """

    def __init__(self, m1=1.0, m2=1.4, a1=2.0, c12=0.8, l1=0.5, l2=0.5, l12=0.2,
                 m3=1.2, g_z=3.0, l3=0.5):
        self.nf = 3
        self.m1, self.m2, self.a1, self.c12 = float(m1), float(m2), float(a1), float(c12)
        self.l1, self.l2, self.l12 = float(l1), float(l2), float(l12)
        self.m3, self.g_z, self.l3 = float(m3), float(g_z), float(l3)
        self.phi_f = np.zeros(3)

    def V(self, phi):
        x, y, z = phi[..., 0], phi[..., 1], phi[..., 2]
        return (0.5 * self.m1**2 * x**2 + 0.5 * self.m2**2 * y**2 - (self.a1 / 3.0) * x**3
                - self.c12 * x**2 * y + 0.25 * self.l1 * x**4 + 0.25 * self.l2 * y**4
                + 0.5 * self.l12 * x**2 * y**2
                + 0.5 * (self.m3**2 - self.g_z * x**2) * z**2 + 0.25 * self.l3 * z**4)

    def grad(self, phi):
        x, y, z = phi[..., 0], phi[..., 1], phi[..., 2]
        gx = (self.m1**2 * x - self.a1 * x**2 - 2*self.c12*x*y + self.l1*x**3
              + self.l12*x*y**2 - self.g_z * x * z**2)
        gy = self.m2**2 * y - self.c12*x**2 + self.l2*y**3 + self.l12*x**2*y
        gz = (self.m3**2 - self.g_z * x**2) * z + self.l3 * z**3
        return np.stack([gx, gy, gz], axis=-1)

    def hess(self, phi):
        x, y, z = phi[..., 0], phi[..., 1], phi[..., 2]
        H = np.zeros(phi.shape[:-1] + (3, 3))
        H[..., 0, 0] = self.m1**2 - 2*self.a1*x - 2*self.c12*y + 3*self.l1*x**2 + self.l12*y**2 - self.g_z*z**2
        H[..., 1, 1] = self.m2**2 + 3*self.l2*y**2 + self.l12*x**2
        H[..., 2, 2] = self.m3**2 - self.g_z*x**2 + 3*self.l3*z**2
        H[..., 0, 1] = H[..., 1, 0] = -2*self.c12*x + 2*self.l12*x*y
        H[..., 0, 2] = H[..., 2, 0] = -2*self.g_z*x*z
        return H


def get_primary_models():
    """Return dictionary of standard benchmark models used in Parts A and B."""
    return {
        "M1_curved": PolyTwoField(
            m1=1.0, m2=1.5, a1=1.8, a2=0.8, c1=1.2, c2=0.2,
            l1=0.5, l2=0.5, l12=0.2, name="M1_curved"
        ),
        "M2_strong_bend": PolyTwoField(
            m1=1.0, m2=1.2, a1=2.2, a2=0.0, c1=-0.5, c2=1.8,
            l1=0.5, l2=0.5, l12=1.5, name="M2_strong_bend"
        ),
        "M3_stiff": PolyTwoField(
            m1=1.0, m2=6.0, a1=2.4, a2=0.0, c1=2.5, c2=0.0,
            l1=0.5, l2=0.5, l12=0.2, name="M3_stiff"
        ),
        "M4_three_field": PolyThreeField(),
        "M5_decoupled": DecoupledTwoField(theta=0.0),
        "M5_rotated": DecoupledTwoField(theta=0.73),
        "M6_single": SingleFieldCubicQuartic(m=1.0, a=2.4, lam=0.5),
    }
