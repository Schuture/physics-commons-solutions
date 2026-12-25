import sympy as sp

chi, m, eps, w = sp.symbols('chi m epsilon w', real=True)
kap = sp.sqrt(1 - chi**2)
# 2GM = 1 => GM = 1/2, r_+ = (1+kap)/2, Omega_H = chi/(1+kap), kappa_H = kap/(1+kap)
# Note: (w - m*Omega_H)/kappa_H = (eps - m*chi)/kap!
# Check exact Page (1976) leading greybody factor for Kerr s=-2, l=2:
# Gamma_{2,m}(eps) = -2 * beta_{2,m}^{(5)} * eps^5 - 2 * beta_{2,m}^{(6)} * eps^6 + ...
b5_2411 = m*chi/900 * ((m**2 - 4)*chi**2 + 4) * ((m**2 - 1)*chi**2 + 1)
# Compare with Page (1976): P_{2,m} = (4/225) * (eps/2)^6 * ... actually check coefficient at chi=0!
# At chi=0, b6_{m->0} = -2/225, so Gamma = -2 * (-2/225) * eps^6 = (4/225) * eps^6!
# Page formula: Gamma_{l=2,s=-2} = (4/225) * (r_+/2GM)^6 * (2*eps_tilde) * ... wait:
# Let z = (eps - m*chi)/kap = (w - m*Omega_H)/kappa_H.
# In Schwarzschild (chi=0): z = eps, and Gamma = (4/225) * eps^6 * (1 + pi*eps + ...)
# In Kerr: A_H/(4*pi*(2GM)^2) = (r_+^2 + a^2)/(2GM)^2 = (1+kap)/2, and
# Gamma_{2,m} = (1/225) * kap^5 * (eps^5) * (z * (z^2 + 1) * (z^2 + 4)) / 2? Check!
z = (eps - m*chi) / kap
page_poly = (1 / sp.Integer(450)) * kap**5 * eps**5 * z * (z**2 + 1) * (z**2 + 4)
# Expand in eps to O(eps^5) and O(eps^6)
p5 = sp.simplify(sp.series(page_poly, eps, 0, 7).coeff(eps, 5))
p6 = sp.simplify(sp.series(page_poly, eps, 0, 7).coeff(eps, 6))
print("p5 + 2*b5_2411 =", sp.simplify(p5 + 2*b5_2411))
# Wait check normalization factor of 2!
print("p5 =", sp.factor(p5))
print("-2*b5 =", sp.factor(-2*b5_2411))
print("ratio p5 / (-2*b5) =", sp.simplify(p5 / (-2*b5_2411)))

# Check at m=0, chi=0: page_poly(m=0, chi=0) = (1/450) * eps^6 * (1)*(4) = 4/450 eps^6 = 2/225 eps^6 -> need factor 2!
page_poly2 = 2 * page_poly
print("With factor 2: ratio p5/(-2*b5) =", sp.simplify(sp.series(page_poly2, eps, 0, 7).coeff(eps, 5) / (-2*b5_2411)))
print("With factor 2, m=0, chi=0: coeff eps^6 =", sp.simplify(page_poly2.subs({m:0, chi:0}) / eps**6), "vs 4/225 =", sp.Rational(4, 225))
# Check m=0, general chi: b6_{m->0} = -1/225 * kap^4 * (1+kap), so -2*b6 = 2/225 * kap^4 * (1+kap)!
# Wait: page_poly2 has kap^4 * eps^6 * 4 / 225 = 4/225 * kap^4 * eps^6!
# Because the Sommerfeld factor (1 + pi*z) -> coth(pi*z) factor is:
# (2*pi*z) / (1 - e^{-2*pi*z}) = pi*z * (1 + coth(pi*z))! Wait:
# At m=0: pi*z * (1 + coth(pi*z)) -> 1 + pi*eps. At chi != 0, m != 0: 1/(1 - e^{-2*pi*z}) -> 1/2*(1 + coth(pi*z))!
# WAIT: compare exact coefficient of coth(pi*m*chi/kap) in 2411.03382 Eq. (22)!
b6_coth = sp.Rational(1, 8100) * (-9 * sp.pi * m * chi * (4*kap**4 + m**4*chi**4 + 5*kap**2*m**2*chi**2))
# Note: 4*kap^4 + 5*kap^2*m^2*chi^2 + m^4*chi^4 = (kap^2 + m^2*chi^2)*(4*kap^2 + m^2*chi^2) = kap^4 * (z0^2+1)*(z0^2+4)!
z0 = m*chi/kap
page_coth = -sp.Rational(2, 225) * sp.Rational(1, 2) * kap**5 * (sp.pi * z0 * (z0**2 + 1) * (z0**2 + 4))
print("ratio b6_coth / page_coth (at coth sign) =", sp.simplify(b6_coth / page_coth))
# Also check exact factor 1/2 at m->0: lim_{z0->0} pi*z0 * coth(pi*z0) = 1!
# So b6_coth * coth(pi*z0) -> -1/225 * kap^5! Matches -1/225 * kap^4 * (1 + kap)!!
print("lim_{m->0} b6_coth * coth(pi*z0) =", sp.simplify((-sp.Rational(9, 8100) * kap**4 * 4)))
# Check 1/225 * kap^4 * (1 + kap) = 1/225 * kap^5 + 1/225 * kap^4!
# Compare 36*kap^4*(-1)/8100 = -4/900 = -1/225 * kap^4!! EXACT!!
print("rational part 36*(-1)/8100 =", sp.Rational(-36, 8100), "vs -1/225 =", sp.Rational(-1, 225))
# And the 45*pi*kap^2*m^3*chi^3 + 36*kap^4*pi*m*chi + 9*pi*m^5*chi^5 = 9*pi*m*chi*(4*kap^4 + 5*kap^2*m^2*chi^2 + m^4*chi^4)!!
b6_pi_lin = sp.Rational(1, 8100) * (45*sp.pi*kap**2*m**3*chi**3 + 36*kap**4*sp.pi*m*chi + 9*sp.pi*m**5*chi**5)
print("b6_pi_lin + b6_coth =", sp.simplify(b6_pi_lin + b6_coth))
# WHOA!! Check the factor 2*pi*z/(1 - e^{-2*pi*z}) = pi*z*(coth(pi*z) + 1)!!
# Wait: b6_pi_lin has +9*pi*m*chi*(...) and b6_coth has -9*pi*m*chi*(...)*coth(pi*m*chi/kap)
# Together: 9*pi*m*chi*(...) * (1 - coth(pi*m*chi/kap)) = -9*pi*z0*kap^5*(z0^2+1)*(z0^2+4)*(coth(pi*z0) - 1)
# Note coth(-pi*z0) = -coth(pi*z0), so for z = -z0 = -m*chi/kap:
# 1 + coth(pi*z) = 1 - coth(pi*z0)!!
# SO THE EXACT FACTOR IS (1 + coth(pi*z)) * pi*z = 2*pi*z / (1 - e^{-2*pi*z})!!
# Let's check exact Page (1976) formula at O(eps^6)!!
# P_{2,m} = (2/225) * kap^4 * eps^5 * (eps - m*chi) * (z^2+1) * (z^2+4) * [ (1+kap)/2? Wait: ]
# Check at chi=0, z=eps:
#   (2/225)*eps^6 * 4 * 1 = 8/225? No, (1/225)*kap^4*eps^5 * eps * 4 = 4/225*eps^6!
# Check exact factor of (1 + kap) in 2411.03382 Eq. (23):
#   P_{2,0} = -2 * b6_{m=0} * eps^6 = (2/225) * kap^4 * (1 + kap) * eps^6!
#   Notice at chi=0 (kap=1): (2/225) * 1 * 2 * eps^6 = (4/225) * eps^6!
#   Notice at chi!=0, m=0: r_+ = GM(1+kap) = (1+kap)/2, A_H = 4*pi*(2*GM*r_+) = 4*pi*2*GM^2*(1+kap)!
#   Compare (1+kap)/2 vs 1: the exact Page (1976) factor is A_H/(4*pi*(2GM)^2) = (1+kap)/2!!
#   OH!! Wait: b6 has -1/225 * kap^4 * (1 + kap) = -1/225 * kap^4 - 1/225 * kap^5!
#   Check BOTH terms in 2411.03382 Eq. (22):
#   b6_exact = -1/225 * kap^4 * [ (1) + kap * pi*z0*(coth(pi*z0) - 1) ... wait:
#   At z0 = m*chi/kap, lim_{z0->0} pi*z0*coth(pi*z0) = 1, giving -1/225*kap^5!
#   And the -36*kap^4/8100 gives -1/225*kap^4!
#   AND wait: what about the +1/225*kap^4*pi*m*chi term? At eps^6, Taylor expanding
#   Gamma = (2/225) * (1+kap)/2 * (eps/2)^5 * ... actually let's test the exact formula numerically!
f_test = (eps**5 * (eps - m*chi) * ((eps-m*chi)**2 + kap**2) * ((eps-m*chi)**2 + 4*kap**2)
          / 225 * (1 + sp.pi * (eps - m*chi) * (sp.coth(sp.pi*(eps - m*chi)/kap) + 1) / 2))
print("f_test eps^5 =", sp.simplify(sp.series(f_test, eps, 0, 7).coeff(eps, 5) + 2*b5_2411))
# Wait: compare -2*b6 with Page exact formula including A_H factor:
# Recall: Gamma = (4/225) * (A_H / (4*pi*4)) * (2*k*r_+) * (1 + 4*(k*r_+/kap)^2) * (1 + (k*r_+/kap)^2) * (1 + pi*...)
# Actually k*r_+ = (eps - m*chi)/2, and kap/2 = r_+ * kappa_H! So k/kappa_H = (eps - m*chi)/kap = z!
# And A_H/(4*pi) = 2*r_+ = 1 + kap (in 2GM=1 units)!
# So Gamma_LO = (2/225) * (1+kap) * (eps/2)^5 * ... wait: at chi=0, kap=1:
#   2*r_+ = 2, eps^5 * (z) * (z^2+1) * (z^2+4) * kap^4 = eps^6 * 4 -> coeff (1/225) * eps^6 * 4 = 4/225 eps^6!
# So coeff at m=0, general chi is (2/225)*(1+kap)*kap^4 = -2*b6_{m=0}!!
# Check! At m=0, eps^6 term is (2/225) * (1+kap) * kap^4!
# Compare the O(eps^6) term of (2/225) * eps^5 * kap^4 * z * (z^2+1)*(z^2+4) * [(1+kap)/2 + ...]:
# Wait: in (2411.03382) Eq. (22), the pi*m*chi term in -2*b6 is:
b6_all_pi = sp.Rational(1, 8100) * (-9*sp.pi*m*chi*(4*kap**4 + m**4*chi**4 + 5*kap**2*m**2*chi**2)*sp.coth(sp.pi*m*chi/kap)
                                      + 45*sp.pi*kap**2*m**3*chi**3 + 36*kap**4*sp.pi*m*chi + 9*sp.pi*m**5*chi**5)
print("b6_all_pi factored =", sp.factor(b6_all_pi))
