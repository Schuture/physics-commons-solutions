# Certificate for the sixth-cumulant difference

**Status.** Computer-assisted enclosures. These are independent of the asymptotic derivation in [stationary.md](../stationary.md). They evaluate its coefficient, including quadrature and tail error. Run from this directory with Python 3, NumPy, SciPy and python-flint 0.9.0. For example

    python3 certify.py 3 170 31

uses \(c/d=3\), cutoff 170 and order 31. To reconstruct the full table run

    for g in 1/4 1/2 1 2 3 4 5 10
    do python3 certify.py "$g" 170 31
    done

The argument parser takes exact rational couplings. A quick lower-precision check is `python3 certify.py 1/2 26 26`. The script stops on failed bounds. It is intended for the indicated parameter sets. The dense floating-point solution provides only candidate nodal values. All verification, including the residual of that solution, uses Arb balls. The signs and nonvanishing for the whole continuum of couplings follow analytically, independently of these checks.

## Dimensionless equations

Put \(x=k/c,\ \tau=d/c,\ P(x)=1/[\pi(1+x^2)]\). In this file \(n,h\) are functions of \(x\). Use \(T^\pm\) on \(x>0\) with kernels
\([P(x-y)\pm P(x+y)]n(y)\) against **ordinary** \(dy\). Define
\[
 W=2x+T^-W,\qquad r=P+T^+r .
\]
Here \(W=w(cx)/c\), \(r\) is the dressed kernel to zero in this measure. By symmetry and differentiation,
\[
 M=2+\int_0^\infty \frac{4xP(x)}{1+x^2}nW\,dx,\qquad
 G=\Gamma/c=2\int_0^\infty r\,n(1-n)h W\,dx .
\]
With \(H_0=h(0)\) and \(\alpha_x=c^2\alpha\), the reported value is
\[
 -\frac{300}{2\pi\tau^2}\frac{\alpha_x H_0^2 G^4}{M^3}.
\]
At nodes \(n,h\) use (2) and its log derivative. The derivative uses \(U'(a)=U(a+1)/a\) in the argument \(z=4\tau\).

## Analytic bounds

Write \(A(b)=\tau^2\exp(4\tau/b)\). From the series for \(U(2+2ix)\), \(|U|\le\exp(2\tau/|x|)\) on the real line, since each rising-factorial factor has modulus at least \(2|x|\). Hence \(n(x)\le A(b)/x^4\) for \(x\ge b\). Write \(H=1+2\tau\),
\(B=(2H/\pi)(16+A(4)/16)\). On the real axis
\[
 1\le h\le H,\quad 0< r\le h/\pi,\quad |W-2x|\le B.
\]
The first uses \(\int_{\mathbb R}nh\,dx=2\pi\tau\) from (3), and \(P\le1/\pi\). The second follows by positive iteration. For the third, \(\int_{\mathbb R}|x|n(x)\,dx\le16+A(4)/16\) by splitting at 4. Dress the bounded correction using the positive inverse on the full line, whose norm is at most \(H\). On disks of radius at most \(3/4\) centered in \([0,L]\) use \(|P(u+iv)|\le P(u)/(1-v^2)\) for real \(u,v\), and put \(C=16/7\). Analytic continuation of the integral equations gives bounds \(CH,\ CH/\pi,\ 2(L+1)+CB\) on \(h,r,W\), respectively. For \(W-2x\) use the absolute convolution bound on the bare term and the bound on the real correction, or dominate by the full-line dressing of \(2|x|\) minus \(2|x|\). Also \(|P'|\le16/\pi\) by partial fractions.

For \(n\), the script checks \(|n|<4\) on the near disks by recursive complex box arithmetic on \([0,9]+i[0,r_0]\), using reflection and conjugation. Each box uses (2) with the pole removed. In the \({}_0F_1\) series after term 36 the successive modulus ratio is bounded by \(4\tau/37^2\) because the real part of the parameter is at least one. The code adds the full geometric remainder to both components. Finite interval division verifies a nonzero denominator. For the far disks \(\Re x\ge 7\) the same rising factorial bound gives \(|a|\le A(7)/7^4<1/2\) in (2), using both factors \(U\) and \(|x\pm i/2|\ge7\). Thus \(|n|\le1\) there.

## Quadrature and stability

On a panel of width \(2r_0\), suppose the integrand has modulus at most \(U_0\) on disks of radius \(r_0\) about all real points of the panel. Cauchy's inequality bounds the derivative of order \(2m\) by \((2m)!U_0/r_0^{2m}\). The \(m\)-node Gauss error on the panel is bounded by
\[
  2r_0 U_0\,\frac{2^{2m}}{(2m+1)\binom{2m}{m}^2}.
\]
Indeed integrate the error of the degree \(2m-1\) Hermite interpolant matching values and first derivatives at the nodes. The pointwise bound is the derivative bound divided by \((2m)!\) times the squared monic node polynomial. Its integral is \((2r_0)^{2m+1}/[(2m+1)\binom{2m}{m}^2]\) by the leading coefficient and norm of the shifted Legendre polynomial. The quadrature is exact on the interpolant. Summing gives the factor called eq in the script. Near panels through 8 have radius \(1/8\) or \(1/16\), the rest \(3/4\).

Let \(T_h^\pm\) denote the discrete matrices, \(L\) the truncation point, and \(\Omega(x)=1-[\arctan(L-x)+\arctan(L+x)]/\pi\), the missing even kernel mass without filling. The matrix absolute values are bounded by \(T_h^+\). At all nodes the script verifies \(T_h^+h<h-0.99\), hence the positive inverse exists by weighted contraction and \((1-T_h^+)^{-1}1\le h/0.99\). If the sum of discrete defect and quadrature bound is \(e\), and the integral-equation input \(nW\) or \(nr\) is bounded by \(t\) beyond \(L\), the nodal error is bounded by
\[
 t\Omega+(e+t\omega_1)h/0.99,\qquad
 \omega_1=4/(\pi L)+16 A(L/2)/L^4.
\]
To check \(T_h^+\Omega\le\omega_1\) the following detail matters. For \(x\le L/2\), \(\Omega(x)\le 8/(3\pi L)\) by integrating \(1/(\pi u^2)\) on the two tails. A direct row bound for the positive discrete kernel without the filling is \(1+\text{eq}\,2C/\pi\) by the Gauss bound above and its integral at most one. This is less than \(3/2\) for the orders and cutoffs here. For \(x\ge L/2\) use \(n(x)\le16 A(L/2)/L^4\) and \(\Omega\le1\). The script checks the combined row bound explicitly. Applying the discrete inverse to \(e+t\Omega\) gives the enclosure.

Finally, for \(y\ge L\) split the full convolution for \(h(y)-1\) at input modulus \(y/2\). This gives \(h(y)\le 1+(D-1)/y^2\), \(D=1+8\tau+16H A(L/2)/L^2\), and \(r(y)\le D/(\pi y^2)\) by using \(r\le h/\pi\) under the integral. Consequently the positive tails in the last two scalar integrals are bounded by
\[
 \frac{4A(L)}{\pi}\left[\frac{2}{5L^5}+\frac{B}{6L^6}\right],\qquad
 \frac{2DA(L)}{\pi}\left(1+\frac{D-1}{L^2}\right)
 \left[\frac{1}{2L^4}+\frac{B}{5L^5}\right].
\]
Together with the Gauss bounds on the exact scalar integrands and the nodal enclosures these give the printed intervals.
