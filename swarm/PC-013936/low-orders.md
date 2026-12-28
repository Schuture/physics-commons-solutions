# Low cumulants at every Euler time

**Status.** Proved checks and predictions of (7). The distinction in §2 below concerns a specified interpolation of static cumulants. The stationary-current prescription (22) is a different comparison and agrees with the initial slopes through order five.

## 1. Variance and third cumulant

Let \(u=w/h,\ S=\operatorname{sgn}k,\ l=2T|u|,\ r=(X-l)_+\), and let \(p_0={\bf1}_{l<X}\). For this file define
\[
 A=\chi h^2,\quad B=RA,\quad C=R(p_0 A),\quad D=R(S p_0 A),\qquad
 K_2=\chi h^3,\quad K_3=\chi(1-2n)h^4+3 A B .
\]
The last two are rapidity densities of the static GGE cumulants in the measure \(dk/(2\pi)\). In fact \(K_3=\tfrac12\partial_{\log d}K_2\) since \(\tfrac12\partial_{\log d}h=B\). From (3), differentiating the density and transposing dressing gives \(\langle K_2\rangle=d/2\), hence \(\langle K_3\rangle=d/4\).

Write \({\cal F}_j=\partial_\lambda^j{\cal F}|_0\). We find \({\cal F}_1=Xd\) and
\[
 \begin{aligned}
 {\cal F}_2&=\big\langle(X+r)K_2\big\rangle,\\
 {\cal F}_3&=\big\langle(X+3r)K_3\big\rangle+
   3\big\langle A\big[(X+r) C-2r B-(X-r) S D\big]\big\rangle .
 \end{aligned}                                                        \tag{Q1}
\]
This gives the two static endpoint values and the usual pair interpolation for the variance, including the dressed velocity in its argument. At \(T=0\), \(C=B,\ r=X\), giving \({\cal F}_3=Xd\). As \(T/X\to\infty\), \(r,C,D\to0\) almost everywhere, giving \({\cal F}_3/X\to d/4\) by domination after division by \(X\).

**Proof.** For positive \(X,T\), at field zero the selected \(q\) in (D2) solves \(2T u(q)=X\). Its movement has no effect through the cubic terms. Indeed \(q(\lambda)=q(0)+O(\lambda)\), \(\Delta=O(\lambda^2)\) and \(d_q(-q)=O(\lambda)\) between the two roots. Thus the integral of \(J'(q)\) between them is \(O(\lambda^4)\). At the fixed zero-field cutoff write \(a_j,b_j\) for the derivatives of \(a,b\) at zero. By (13) and dressing,
\[
 a_1=h,\quad b_1=nh,\qquad
 b_2-na_2=(1+p_0-S p_0)A,\qquad a_2=B+C-D .
\]
For the third derivative write \(F=\chi(1-2n)h^3\). At positive \(k\), the positive component of \(b_3-na_3\) is
\(F+3\chi h(B+C-D)\).
In the gap region the reflected component has that same value since \(a_+-a_-\) has zero first derivative at zero field. In the overlap region it is
\(7F+3\chi h[3(B+C)+D]\),
by differentiating \(\Phi(a_++a_-)-\Phi(a_+)\). Transpose the dressing to obtain
\({\cal F}_j=\langle (Xh+2T w)(b_j-na_j)\rangle\)
for \(j=2,3\), then add the two signs. This gives (Q1).

The free benchmark is stronger than a low-order test. With zero scattering, any even reference filling of finite first moment and an odd increasing velocity, direct interval counting gives
\[
 {\cal F}=\big\langle
 (X-2T|v|)_+\,\Phi(2\lambda)
   +2\min(X,2T|v|)\Phi(\lambda)\big\rangle_+ .
\]
The two partners' initial intervals have intersection length \((X-2T|v|)_+\) and symmetric difference of length \(2\min(X,2T|v|)\). This is also (13)–(16) with \(a=\lambda\), in agreement with the free pair construction of [Horváth & Bertini, (74)–(79)](https://arxiv.org/pdf/2609.09139).

## 2. An experimentally simpler discriminator for a thermodynamic interpolation

The ansatz in [Horváth & Rylands, (26)–(31)](https://arxiv.org/pdf/2312.02929) interpolates mode-resolved static cumulants at fixed velocities. To specify the test unambiguously, take the susceptibility density of their (31), resolve the third cumulant by its thermodynamic derivative \(K_3\) defined above, and use the factor \(2^{j-1}\) for the initial value at each rapidity. With this prescription the first summands of (Q1) are the interpolation. The extra term at order three is generally required. This test specifies its own normalization and mode resolution because the integrated static cumulants alone do not prescribe a unique rapidity decomposition.

In particular, writing \(g'''_{\rm int}=-3\langle |u| K_3\rangle\) for the slope of this third cumulant,
\[
 \boxed{\begin{aligned}
 g'''(0)&=\tfrac32\partial_{\log d}g''(0)\quad(c\ \text{fixed}),\\
 g'''(0)-g'''_{\rm int}
 &=\frac32\iint A(k)R(k,q)A(q)\,[S(k)-S(q)]\,[u(k)-u(q)]
                 \frac{dk\,dq}{(2\pi)^2}>0 .
 \end{aligned}}                                                       \tag{Q2}
\]
The first line follows by expanding \(g(d,\lambda)=g(d e^\lambda,-\lambda)\) to cubic order. Differentiate \(g''(0)=-\langle |u|K_2\rangle\), using
\[
 \tfrac12\partial_{\log d}u
 =h^{-1}\{R(Au)-u\,R A\}.
\]
The derivative of \(|u|\) is unambiguous off zero since the unbiased sign is fixed. Symmetrization using \(R(k,q)=R(q,k)\) gives the second line of (Q2). Pairs of opposite signs contribute strictly positively for any finite repulsion. One obtains the same answer by taking \(T/X\to0\) in (Q1), using (D3). This lower-order effect diagnoses holding the thermodynamic velocities fixed under a bias. It does not replace the sixth-order comparison with the full BFT flow.
