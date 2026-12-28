# Homogeneous gas and the initial rate

**Status.** Proved identities for the stated TBA and rate functional, plus an elementary microscopic check of the initial count. The use of a local rate followed by deterministic transport for the time-dependent quantum problem is a physical assumption. See [the scope of the result](NOTES.md). Throughout these files \(\langle u\rangle=\int u(k)\,dk/(2\pi)\), with a subscript \(+\) for integration over \(k>0\).

## Conventions

In units \(\hbar=2m_{\rm atom}=1\), \(H=-\sum_i\partial_i^2+2c\sum_{i<j}\delta(x_i-x_j)\), \(c,d>0\). Write \(v(k)=2k\). Define
\[
 K(k,q)=\frac{2c}{c^2+(k-q)^2},\qquad Ku(k)=\langle K(k,\cdot)u\rangle,\qquad
 p(y)=\log(1+e^y),\quad N(y)=p'(y).
\]
The unbiased log odds \(\ell\), filling \(n\), susceptibility \(\chi\) and drive obey
\[
 \ell=-\mu+Kp(\ell),\qquad
 \mu=\log\frac{k^2(k^2+c^2/4)}{d^2c^2},\qquad n=N(\ell),\qquad\chi=n(1-n).
 \tag{1}
\]
Use limits at \(k=0\), in particular \(n(0)=1\). This is the condensate equation of [De Nardis et al., (18)–(29)](https://arxiv.org/pdf/1308.4310) and [Horváth, Doyon & Ruggiero, (20)](https://doi.org/10.1103/gds2-l18d), with log odds the negative of pseudoenergy. The dispersion agrees with (1) of the former and the text after (22) of the latter. Reading the latter's (18) with \(m=1\) literally would change the kinetic normalization. Use \(2k\) on **both** sides of every comparison.

Write
\[
 h=(1-Kn)^{-1}1,\qquad w=(1-Kn)^{-1}v,\qquad
 R=(1-Kn)^{-1}K
\]
with \(n\) acting by multiplication. The density and flux per \(dk/(2\pi)\) are \(nh\) and \(nw\). The effective velocity is \(w/h\). The same definitions with an argument or a subscript apply to other fillings. On the half-line use \(K^\pm(k,q)=K(k,q)\pm K(k,-q)\) with measure \(dq/(2\pi)\). In particular \(K^->0\) for \(k,q>0\).

## Verification of the solution, including the pressure

Here is a short factorization proof, so numerical normalization of the saddle and the coefficient of its hole density are unnecessary. Set \(z=4d/c,\ \nu=2ik/c\), and
\[
 U(\nu)=\sum_{j=0}^\infty\frac{z^j}{j!(\nu)_j}={}_0F_1(;\nu;z).
\]
Here \((\nu)_j\) is the rising factorial. Define \(a= e^\ell\). Then
\[
 a=e^{-\mu}|U(2+\nu)|^2,\qquad 1+a=|U(\nu)|^2 .
 \tag{2}
\]
To see compatibility let \(A=U(\nu), B=U(-\nu)\). Primes in this paragraph denote \(z\) derivatives. We have
\(zA''=A-\nu A'\), \(zB''=B+\nu B'\), \(A''=U(2+\nu)/[\nu(\nu+1)]\). Thus
\(AB-z^2 A''B''=\nu(A'B-AB')+\nu^2 A'B'\) has zero derivative and value one at zero. For imaginary \(\nu\ne 0\) this proves the second identity given the first.

There are no zeros of \(U\) in \(\Re\nu\ge0\), with the simple pole at zero understood. Indeed
\[
 r(\nu)=\nu\,U(\nu)/U(1+\nu)=\nu+z/r(1+\nu)
\]
by the series. For fixed \(\nu\) start at \(\nu+j\) with \(j\) large, where the expansion \(U(b)=1+z/b+O(|b|^{-2})\) ensures \(\Re r>0\) and nonvanishing. Descend using the recurrence and positivity of \(z\). At zero the residue is positive by the series. The expansion at infinity is uniform on the closed right half-plane since \(|b+i'|\ge |b|\) for nonnegative integers \(i'\). Choose \(\log U\) real on the positive axis. Use the Poisson integral of \(\Re\log U\) in the right half-plane, evaluated at \(2+\nu\). Equivalently integrate \(\log U(b)[(b-b_0)^{-1}-(b+\bar b_0)^{-1}]\) on a half-disk about zero, \(b_0=2+\nu\), indenting the origin. The indentation is \(O(\epsilon|\log\epsilon|)\), and the large arc vanishes. This gives \(K\log|U(\nu)|^2=\log|U(2+\nu)|^2\). Thus (2) solves (1). The solution is unique among solutions with bounded \(\ell+\mu\) by the strict contraction estimate below, applied to the secant derivative of \(p\).

The same contour for \(\log U(b)\) alone gives
\(\int_{\mathbb R}\Re\log U(iy)\,dy=\pi z\) from its \(z/b\) term. Hence
\[
 \langle p(\ell)\rangle=2d,\qquad
 \frac{\partial\ell}{\partial\log d}=2h,\qquad
 \langle nh\rangle=d.                                                   \tag{3}
\]
The differentiation is justified by (2) and the integrable tails. Replacing \(d\) by \(d e^\lambda\) shifts \(\mu\) to \(\mu-2\lambda\). We denote the two solutions by subscripts \(L,R\) respectively, with \(L\) the original gas. In particular
\[
 \delta=\ell_R-\ell_L=2\lambda+K[p(\ell_R)-p(\ell_L)],\qquad
 \tfrac12\langle p(\ell_R)-p(\ell_L)\rangle=d(e^\lambda-1).              \tag{4}
\]

## Estimates and signs

At infinity \(n=(dc)^2 k^{-4}(1+O(k^{-2}))\), by the series and cancellation of the imaginary first-order terms. At zero
\[
 \chi(k)=\alpha k^2+O(k^4),\qquad
 \alpha=\frac{1}{4d^2 U(2)^2}>0,\qquad h(0)=1+z\,\partial_z\log U(2).
 \tag{5}
\]
In particular the susceptibility and the filling have very different limits there. The formula for \(h(0)\) follows by differentiating (2). The filling is real analytic even at zero. For complex continuation of the modulus square in (2) use \(U(2+\nu)U(2-\nu)\).

For any filling envelope \(0\le m\le 1\) decaying at infinity, \(\|Km\|_\infty<1\) where this denotes the norm of the convolution of the function. Indeed \(K1=1\), it averages strictly, and \(Km\) is continuous and vanishes at infinity. This bounds the operator norm of \(K\) followed on its right by multiplication by \(m\). The bound holds uniformly for the logistic shifts \(N(\ell+u)\) with \(\|u\|_\infty\) bounded by a fixed constant, by using the upper envelope. Small bounded shifts change the filling by \(O(\chi\|u\|_\infty)\). All derivatives with respect to such shifts of order at least one carry a factor \(\chi\). Differences and derivatives of \(p\) near \(\ell\) are taken via
\[
 \Phi_k(u)=p(\ell(k)+u)-p(\ell(k))=\log(1-n(k)+n(k)e^u),
\]
which is analytic for small complex \(u\) and bounded by \(C n(k)|u|\).

These estimates give bounded \(h\) and \(w-v\), using bounded \(K(nv)\) to start the iteration for \(w-v\). Changes from an \(O(\eta)\) log-odds perturbation are \(O(\eta)\) in both functions, also after any fixed positive number of \(k\) derivatives by the smooth convolution. \(R\) has a bounded smooth symmetric kernel, seen from its Neumann series \(K+KnK+\cdots\), and \(R(k,q)\ge K(k,q)>0\). For the unbounded input \(v\), dressing and transposition below are justified by \(\langle n(1+|v|)\rangle<\infty\) and boundedness of the dressed correction. For even \(n\), \(w\) is odd with \(w(k)\ge 2k\) on \(k>0\) by iteration with \(K^-\). Consequently \(M=w'(0)\ge 2\). In fact \(M>2\) by differentiating \(K^-\) at \(k=0\). These bounds hold for every fixed \(c/d>0\). Uniformity in either singular coupling limit is unnecessary.

## Local rate functional

In a cell let \(m(k)\) be a fluctuating even filling, \(h_m=1+K(mh_m)\) and \(\rho=mh_m\) in our measure. Evenness of \(\rho\) and of \(m\) are equivalent. With \(S(m)=-m\log m-(1-m)\log(1-m)\), the local cost assumed in [Horváth & Bertini, (45)–(50), (60)](https://arxiv.org/pdf/2609.09139) becomes
\[
 I[m]=\tfrac12\langle \mu\rho-h_m S(m)+p(\ell)\rangle
     =\tfrac12\langle h_m\,{\cal D}(m\Vert n)\rangle,                    \tag{6}
\]
where \({\cal D}(f\Vert n)= f\log(f/n)+(1-f)\log((1-f)/(1-n))\).
Indeed \({\cal D}=-S(m)-m\ell+p(\ell)\) at \(f=m\), and
\(\langle\rho K p(\ell)\rangle=\langle(h_m-1)p(\ell)\rangle\).
The positive-rapidity integral counts a pair once. For the microscopic condensate at \(T=0\) the exact finite-box number generating function on an interval is
\((1+(X/L)(e^\lambda-1))^{N_{\rm atoms}}\) by the product position distribution. Its thermodynamic log is \(Xd(e^\lambda-1)\), exactly (4) times \(X\). This check does not establish the entire field measure.
