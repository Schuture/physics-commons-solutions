# A scalar realization with a cutoff polynomial in the logarithm

**Proved by hand.** In the small-contrast result one can require that every nonconstant Fourier harmonic in the scalar dielectric have wavelength at least \(1/(30 B^{900})\) in midpoint wavelengths, where \(B\) grows like \(4\log(1/\delta)\). The idea is to prescribe many moments of the fast frequencies. Center each pair at the midpoint of the input and output momenta. Its response then involves only **even** powers of this midpoint. The dependence on derivatives of the two scalar amplitudes is included by evaluating the moment functions at a shifted frequency. A positive family of auxiliary amplitudes, small even when summed in absolute value, allows us to cancel all unwanted terms through an order growing with \(B\). Rotational invariance removes the remaining constant-coefficient dispersion on the sphere. The third-order term producing the skew derivatives still uses just the nine lines in [TRIAD.md](TRIAD.md).

## 1. Claim and conventions [proved]

Use \(0<\delta\le\exp(-10^{12})\), \(h=400+\log(1/\delta)\) and set
\[
 \begin{split}
 M&=\lceil 10^{30}\delta^{-4}\log h\rceil,\qquad N=2M,\qquad
 q=2/(N+1),\qquad B=\log N,\\
 s&=B^{-500},\qquad L=10^{13}N\text{ rounded up to a multiple of }2\pi s .
 \end{split}
\]
There is a real scalar trigonometric polynomial \(1\le\varepsilon\le1+\delta\) of cubic period \(L\) giving
\[
 \boxed{\begin{split}
  \text{relative width of a complete Maxwell gap}
      &\ \ge 10^{-36}\delta^4/\log h,\\
 L\sqrt{\lambda_{\rm mid}}/(2\pi)&\ \le 10^{44}\delta^{-4}\log h,\\
       \widehat\varepsilon(g)&=0\qquad(|g|> 12 B^{900}).
 \end{split}}                                                       \tag{M1}
\]
The wavelength statement concerns the Fourier representation. I do not assert a minimum distance between level surfaces. The large exponent 900 makes it easy to check the estimates by hand.

Sources and background are the same as in [NOTES.md](NOTES.md). Unprefixed numbers, F and T refer to those notes, [FLATTEN.md](FLATTEN.md) and [TRIAD.md](TRIAD.md), respectively. All claims through §8 are **proved**. We use (F3)–(F4) and exactly the axial truncation and low-frequency system (T3) in §1.1 of the latter supplement. Indeed the period is still in (2), and \(s\) was not used in that derivation. Write
\[
  d=10^{-3}\delta,\qquad a=B^{201}\sqrt q,\qquad
  H=B^7,\qquad Y=B^{1400}q^{1/4} .
\]
Here \(H,Y,s\) **replace** the respective parameters in the T proof. We use only the first line of (T2), in particular
\[
 B\ge10^{12},\quad q^{1/4}\le d\le B^3 q^{1/4},\qquad
                 B^{10^5}q^{.001}\le10^{-100}.                       \tag{M2}
\]
In (T3), \(T=C^2-I\) where \(C\) is curl, \(G\) is the high inverse from §7.1 of the notes, and subscript 0 compresses to \(|p|\le2\), \(p=-\mathrm i\nabla\). The desired Schur complement, up to congruence, is
\[
 S_*=(T+V+D_0^{\rm mult}+\textstyle\sum_m K_m\partial_m-VGV)_0+E_1,
     \qquad \|E_1\|\le10^{15}a^3 .                                   \tag{M3}
\]
We have \(\|V\|_\infty<.002 d^2,\ \|D_0^{\rm mult}\|_\infty\le100a^2,\ |(K_m)_{im}|\le2a^2\) and these coefficients have Fourier support of radius \(\le2B^4\). All estimates below are independent of the quasi-momentum. Matrix norms on fields are operator norms unless otherwise indicated.

## 2. The harmonics [proved]

For a nonzero real vector \(v\) use the coordinates
\[
        z_v=R_0^2/|v|^2,\qquad n_v=v/|v|,\qquad
        P_v=n_v n_v^{\mathsf T},\qquad R_0=B^{100}.
\]
Use the nine lines with representatives \(u\) in §2 of the T proof, the three coordinate vectors and the six signed face diagonals there, and its matrix right inverse \(\mathcal J\). In particular
\(\sum_u P_u=3I,\ \sum_u (\mathcal J X)_u P_u=X\)
for real symmetric \(X\), and \(\mathcal J\) selects individual entries up to sign.

Let \(R\) be \(B^{400}\) rounded up to a multiple of 20 and put \(R_1=R+1,\ e=(10,0,0),\ A=1/16,\ \rho=B^{-120}\). Use
\[
 F=f_0+\sum_{\nu}\left(e^{\mathrm i\nu\cdot x/s} d\,\chi_\nu h_\nu(x)
              +e^{-\mathrm i\nu\cdot x/s}d\,\overline{\chi_\nu}h_\nu(x)\right),
 \qquad f_0=-2d^2(3/16+A^2) .                                      \tag{M4}
\]
Here \(\nu\) ranges over **representatives**, all integer. Use the following three groups of real amplitudes \(h_\nu\).

* At \(\nu=R_1 u\) take \(h_\nu=A,\ \chi_\nu=1\) on axes and \(h_\nu=y_{ij\sigma},\ \chi_\nu=\mathrm i\) on face diagonals \(u={\bf e}_i+\sigma{\bf e}_j,\ i<j,\ \sigma=\pm1\). Use exactly (T15) with \(s\) there replaced by \(s/R_1\). Then \(\|y_{ij\sigma}\|_\infty\le 10^4 a^2 R_1/(d^3 s)<Y\) by (M2). Its support is within radius \(2B^4\).
* At the main adjustable frequencies \(\nu=R u+e\) take \(\chi_\nu=1\). The squares of the amplitudes are to be \(1/16+X_u\), where \(X\) is small.
* At the auxiliary frequencies \(v_b\) below take \(\chi_\nu=1\). The squares are to be \(\rho w_b(1+Z_b)\) with \(w_b>0,\ \sum_b w_b=1\), and small \(Z\). Both groups of adjustable squares will be implemented in a polynomial algebra in §4.

### 2.1 The auxiliary nodes

On \([0,1]\times S^2\) use the product probability \(\mu\) obtained from uniform \(r\in[0,\pi]\), \(z=(1-\cos r)/2\), and the uniform sphere direction \(n\). The moment functions will be even in \(n\), so we may integrate on the hemisphere
\[
 n=(\cos t,\sin t\cos u',\sin t\sin u'),\qquad
       0\le t\le\pi/2,\quad 0\le u'\le2\pi
\]
with probability \(\sin t\,dt\,du'/(2\pi)\). Partition each of \(r,t,u'\) into \(D=\lceil B^{32}\rceil\) equal intervals, and for each resulting box \(b\) use its midpoint values \((z,n)\) and its probability \(w_b\). Round \(R_0 n/\sqrt z\) in each coordinate to the nearest point of \(e+20\mathbb Z^3\), obtaining \(v_b\). Ties can go in either direction.

There are at most \(B^{97}\) boxes. All these frequencies are distinct even up to sign and satisfy
\[
            R_0\le |v_b|\le B^{133}.
\]
Indeed the unrounded radii are \(R_0/\sin(r/2)\) and at most \(2D R_0\). Their excess over \(R_0\) and the separations for different \(r\)'s are at least \(R_0/(100 D^2)\), by \(1-\cos v=2\sin^2(v/2)\) and the derivative of \(1/\sin(r/2)\). For fixed \(r\), distinct directions are separated by at least \(1/(10D^2)\), using the spacing of \(t\), and for equal \(t\) using \(\sin t\ge1/(2D)\). The first coordinate before rounding is at least \(R_0/(2D)\). Rounding costs at most 18 in Euclidean length. This proves the assertions. For the main group, \(\|P_{R u+e}-P_u\|\le100/R\) by normalization. The groups with residue \(e\) are disjoint by size and the group \(R_1u\) has different residues.

Apart from the first group there are **no** triples of nonzero frequencies in (M4) adding to zero, meaning that any such triple uses the first group alone. Modulo 20, both signs of a frequency in the other two groups give \(e\). Three such residues sum to \(e\), two to 0, and one cannot be canceled by two vectors with coordinates of modulus at most 1. Thus the only possible nonzero triples are exactly those treated at radius 1 in §5 of the T proof, rescaled by \(R_1\).

## 3. A uniformly controlled moment system [proved]

Put \(J=\lceil B\rceil\). Let \(\mathcal P\) be the real space of restrictions to \([0,1]\times S^2\) of polynomials even in \(n\), divisible by \(z\), of degree at most \(J\) in \(z\) and total degree at most \(2J+2\) in \(n\). Its dimension \(m\) is at most \(B^5\) by counting monomials. Write \(b(v)=b(z_v,n_v)\) when the argument of \(b\in\mathcal P\) is a vector. We also use the estimates on polynomials of these degrees without the divisibility requirement.

For a polynomial of sup norm at most 1, its derivative in \(r\) and along any unit speed great circle in \(n\) has modulus \(\le B^3\), by expanding that one variable into Fourier modes of order at most \(2J+2\), each coefficient bounded by 1. In particular the derivatives in \(t,u'\) also satisfy this estimate. The displacement in \(n_v\) under rounding is \(\le100/R_0\) in angular distance and that in \(z_v\) is \(\le100/R_0\). The displacement in \(r\) is at most \(100/\sqrt{R_0}\), since the change in \((1-\cos r)/2\) for two angles at distance \(v\le\pi\) is at least \(v^2/\pi^2\). Therefore
\[
 \left|\int b\,d\mu-\sum_c w_c b(v_c)\right|\le B^{-28} .             \tag{M5}
\]
Here and throughout an index \(c\) or \(b\) on nodes ranges over boxes. The bound uses \(B^3\) times the sum of the mesh widths and the rounding displacements. For \(b^2\) the right side can be doubled. Also for \(b\in\mathcal P\) of sup norm 1,
\[
 \sum_c w_c b(v_c)^2\ge B^{-18},\qquad
          |b(\nu)|\le B^{-296}\quad(|\nu|\ge R/2).                   \tag{M6}
\]
In fact at a maximum of the modulus use a neighborhood of radius \(B^{-4}\) in each of the three parameters, clipped to their ranges. There \(|b|\ge1-3/B\) and the measure is at least \(B^{-16}/100\), using the integral of \(\sin t\) starting at zero for the worst case. Apply (M5) for the square. The second bound follows from \(b(0,n)=0,\ r\le \pi R_0/|\nu|\) and the derivative bound.

Choose \(m\) interpolation points maximizing the absolute determinant of an evaluation matrix of any fixed basis on the compact parameter set. The maximum is positive since evaluations span the dual (a function vanishing everywhere is zero). In the associated cardinal basis \(b_1,\ldots,b_m\), each polynomial equals 1 at its point and zero at the others, with sup norm 1 by replacing a row in the maximal determinant. Set \(U_{ci}=b_i(v_c)\), \(W_c=\operatorname{diag}(w_c)\) and
\[
        \mathcal R=U(U^{\mathsf T} W_c U)^{-1},\qquad
        U^{\mathsf T} W_c\mathcal R=I_m,\qquad
                   \|\mathcal R\|_{\infty\to\infty}\le B^{32}.       \tag{M7}
\]
In fact the polynomial with coefficient vector \(x\) has sup norm at least \(\|x\|_2/\sqrt m\) by evaluation. Thus the smallest Gram eigenvalue is at least \(B^{-18}/m\) by (M6). Each row of \(U\) has Euclidean norm \(\le\sqrt m\), giving the stated bound by Cauchy–Schwarz. As a maximum absolute row sum it also holds on vectors whose entries are functions with any common norm.


## 4. Controlling variable coefficients [proved]

We use a finite algebra to ensure frequency support without a large loss from a sharp filter. Let \(J_0=\lceil20 B\rceil\). A scalar in the algebra is a polynomial
\[
           u=\sum_{\ell=0}^{J_0} u_\ell(x)\tau^\ell,\qquad
           \|u\|_{\mathcal A}=\sum_{\ell=0}^{J_0} 2^\ell\|u_\ell\|_\infty
\]
where the \(u_\ell\) are \(L\)-periodic trigonometric polynomials of Fourier radius at most \(10 B^4\ell\). Compute modulo \(\tau^{J_0+1}\). The norm is submultiplicative and the space is complete by finite dimensionality. The variable \(\tau\) is only for keeping track of support. Final evaluation means summing the coefficients, setting \(\tau=1\). Each sum has support of radius \(\le H\). One spatial derivative in a coordinate on this algebra costs at most \(100 H\) by the one-coordinate argument in §4.3 of the F proof, applied to each coefficient. Use the sum of weighted sup operator norms for matrices and the maximum of the algebra norms for vectors of parameters.

For products one may omit truncation when estimating coefficients, by the same product bound. Thus when evaluating a product of up to four elements, the error from discarding degrees above \(J_0\) is at most \(2^{-J_0}\) times the product of the norms. The same observation applies to bounded bilinear operations on the spatial coefficients, using the bilinear norm bound on their indicated supports. In particular \(2^{-J_0}<q^{10}\) by (M2) and \(q\ge e^{-B}\). We will compute algebra identities first and take this error into account at evaluation.

Embed each fixed spatial coefficient \(y_{ij\sigma},V,D_0^{\rm mult}\) as a term of degree one, and constants such as \(d,A\) as terms of degree zero. Use unknowns with
\[
                 \|X\|_{\mathcal A}\le .005,\qquad
                 \|Z\|_{\mathcal A}\le1/4 .                          \tag{M8}
\]
Use the positive square roots formally in (M4),
\[
      h_{R u+e}=\tfrac14(1+16X_u)^{1/2},\qquad
      h_{v_c}=\sqrt{\rho w_c}\,(1+Z_c)^{1/2}.
\]
The binomial series converge absolutely by (M8) and give the required squares in the algebra. Their norms are at most \(1/2\) and \(2\sqrt{\rho w_c}\) respectively. Their Lipschitz constants on this set for the maximum of the two norms are at most 10 and \(2\sqrt{\rho w_c}\), by summing the differentiated geometric majorants. Also \(\sum_c \sqrt{\rho w_c}\le B^{-60}B^{97/2}<1\). Thus the sum over all **representatives** of the norms of \(h_\nu\) is at most 10 and the sum of Lipschitz constants at most 100. This uses also \(2Y\) for the varying first-group amplitudes. In ordinary sup norm, including both signs and \(f_0\), we have \(\|F\|_\infty\le 30d\). We will also use this bound on the sum of norms of the individual letters in (M4).

### 4.1 Shifted moments

For any moment function \(b\) as in §3, including \(b=P_{ij}\) meaning the entry \(n_i n_j\), use the following bilinear expression on the spatial coefficients, extended by convolution of the \(\tau\) degrees:
\[
 \mathcal B_{b,\nu}(f,l)(x)=
   \sum_{g,h'}\widehat f(g)\widehat l(h')e^{\mathrm i(g+h')\cdot x}
                 b\big(\nu+\tfrac{s}{2}(g-h')\big).                  \tag{M9}
\]
For real \(f=l\) the result is real, by conjugating and replacing \(g,h'\) with \(-h',-g\). The support bound for products still holds. Uniformly for \(\|b\|_\infty\le1\) on \([0,1]\times S^2\),
\[
 \|\mathcal B_{b,\nu}(f,l)-b(\nu) f l\|_{\mathcal A}
      \le B^{40}s\,\|f\|_{\mathcal A}\|l\|_{\mathcal A}.              \tag{M10}
\]
This includes polynomials with no divisibility condition. For a matrix of such entries use an additional factor 3.

Here is a proof avoiding any count of the slow Fourier frequencies, which can be exponentially numerous. For each real \(\nu\) above, extend \(b(v)\) to the complex polydisk \(|v_j-\nu_j|\le B^{-15}\) by using \(z=R_0^2/(v^{\mathsf T}v)\) and \(n=v/\sqrt{v^{\mathsf T}v}\) with the branch positive at \(\nu\). These coordinates are within \(100 B^{-15}\) of the real ones by \(|\nu|\ge R_0\). For the direction, the real and imaginary parts are perpendicular and the difference of their squared lengths is 1. Thus it lies on a complex great circle, in the form \(n_1\cosh t+\mathrm i n_2\sinh t\) for real orthonormal \(n_1,n_2\) and \(|t|\le100 B^{-15}\). For the radial variable \(z=(1-\cos r)/2\), a complex \(r\) exists with \(|\operatorname{Im}r|\le100 B^{-7}\). Indeed solve the quadratic for \(e^{\mathrm i r}\). If \(r=x+\mathrm i y\), then \(|1+\cos r|+|1-\cos r|=2\cosh y\), and \(1-2z\) is within \(200 B^{-15}\) of \([-1,1]\).

Expand \(b\) in the two real angles along that great circle and the radial parameter. This is a double Fourier polynomial of degrees \(\le2J+2,J\), with coefficients bounded by 1. It continues to the indicated complex arguments with bound \(B^5\), by summing the moduli. This works for every choice of the real circle. Hence the Taylor coefficients in \(v-\nu\) of total degree \(j\) have modulus at most \(B^5 B^{15j}\) by Cauchy's formula. For each monomial evaluate at \(s(g-h')/2\), expanding the powers into derivatives on the two inputs to (M9). The binomial sums and derivative bounds cost at most \((100sH)^j\) times the product of the norms. This estimate holds first for each pair of spatial coefficients, then for the weighted sum. Summing \((j+1)^2 B^5(100 B^{15}sH)^j\) for \(j\ge1\) proves (M10).

Define the linear functional of \(b\), with values in the algebra,
\[
               \mathcal L(b)=\sum_\nu\mathcal B_{b,\nu}(h_\nu,h_\nu).
                                                                         \tag{M11}
\]
It is evaluated entrywise on matrices. Let \(\mathcal L_{\rm ev}\) denote (M11) computed directly with the actual trigonometric polynomial envelopes after evaluation of each \(h_\nu\). It differs from evaluation of \(\mathcal L\) by at most \(200 q^{10}\) for such scalar \(b\), using (M10) and the product tail bound. For higher Taylor orders we will instead estimate an analytic remainder directly, as specified in §7.

## 5. Keeping the other returns [proved]

We will apply (T6), with remainder bounded by \(2(30d)^5\). We use the path description there, taking as letters the signed frequencies in (M4) and 0. For a nonzero letter \(f_\nu\) denotes its full envelope including \(d\) and the phase, conjugated for the opposite letter. All cumulative carrier labels are integer vectors. If nonzero, a shift is of size at least \(1/s\), compared to \(2+4H\) from the low input and up to four envelopes. Hence only closed paths survive and each nonzero intermediate shift uses exactly (T7). A first return means the cumulative label first reaches zero at the end.

Keep the terms of length three and four which are first returns at Taylor order zero as the algebra matrix \(M_{34}\), given exactly by (T9) with these letters. It is real symmetric by conjugation and reversal. A length-three term with all letters nonzero uses only the first group. Its order-zero sum vanishes because an odd number of the factors are imaginary and the simultaneous negatives cancel. To see oddness, apply parity of the sum of coordinates to the three labels divided by \(R_1\). The number of axial labels is even. For the remaining terms in \(M_{34}\), counting \(f_0\) as degree two in \(d\), the degree is at least four. Thus on (M8)
\[
          \|M_{34}\|_{\mathcal A}\le10^9 d^4,\qquad
           \operatorname{Lip}(M_{34})\le 10^{11} d^4 .               \tag{M12}
\]
Use \(|f_0|\le d^2\), the sum of norms \(30d\) and of Lipschitz constants \(\le200d\), replacing one of up to four factors at a time. The discarded product tails after evaluation cost at most \(10^9 d^4 q^{10}\).

Take also the first Taylor order of the triples with one imaginary face and two axes. By (T13)–(T15), with \(s/R_1\), the derivative part is \(\sum_m K_m\partial_m\) and the multiplication matrix \(M_{31}\) is the real symmetric one defined just after (T15). Equivalently apply that sum of first-order terms to constant coordinate vectors. Embed this matrix at degree one. Its norm in the algebra is at most
\[
                 2\cdot10^{10}d^3(s/R_1)H Y .                        \tag{M13}
\]
Only the single varying amplitude can be differentiated. This proves the bound as in the T proof using (T7) and the derivative estimate of §4. All other terms of these lengths can now be dropped, except for the multiple returns below. For first returns of lengths three and four the total error besides the product tails is bounded by
\[
     10^{16}\left(d^4sH+d^3(sH/R_1)^2Y+d^3(sH/R_1)Y^3\right).
                                                                         \tag{M14}
\]
In fact use (T8) through order zero for length four and triples containing a zero letter. Its proof works with the present \(H,s\) by \(100sH<.01\). For the triples with no zero use (T8) with \(s/R_1\), since all intermediate shifts are multiples of \(R_1\). For the terms with one face, expand through order one. For those with three faces, use order zero. The sum of the products of envelope norms in a term with one face is bounded over all these triples by \(18^3 d^3 Y\) and for three faces by \(18^3d^3Y^3\). Here these are actual evaluated profiles with \(\|y_{ij\sigma}\|_\infty\le Y\). All other counts in (M14) can use the sum of norms \(30d\) and the additional factor of \(d\) for a zero letter as in (M12).

The part with more than one return gives \(-(B_2 G B_2)_0\), to within \(10^{16}(d^5+d^4sH)\), with
\[
               B_2=f_0 I+2d^2\sum_\nu h_\nu(x)^2 P_\nu               \tag{M15}
\]
formed with actual evaluated amplitudes and representative labels. This is the argument after (T9). Up to degree four in \(d\) only two returns, each a singleton zero or an opposite pair, can occur. Keep \(G\) exactly at the intermediate return, use (T8) through order zero on the shifted factors, and sum by \(30d\) as above. The norm of every exact intermediate inverse is at most one. This derivation does not approximate the cutoff at the intermediate unshifted frequencies.


## 6. The midpoint and the desired moments [proved]

For a first return of length two take the low input and output momenta \(p_-,p_+\) and write \(p=(p_-+p_+)/2\) in the symbolic calculation. Take frequency increments \(g,h'\) from the envelopes, with \(g+h'=p_+-p_-\). For the path starting at carrier \(\nu\) use \(g\) first, and for the one starting at \(-\nu\) use \(h'\) first. The two products of scalar coefficients are the same, since the fixed phases cancel. The two intermediate inverse symbols including the Schur sign therefore give twice the average
\[
 E_v(s,p)=-\tfrac12\{G_v(s,p)+G_{-v}(s,p)\},\qquad
                   v=\nu+\tfrac{s}{2}(g-h'),                         \tag{M16}
\]
using \(G_v\) from (T7). This follows from \(p_-+g=p+(g-h')/2\) and \(p_-+h'=p-(g-h')/2\). It is important to use this symmetrization for variable amplitudes.

With \(n=n_v\), write the even expansion
\[
 E_v(s,p)=P_v+\sum_{j\ge1}\left(\frac{s}{R_0}\right)^{2j}
                                 z_v^j\Phi_j(n,p).                   \tag{M17}
\]
Here \(v\) is held fixed in the Taylor calculation. With \(u=s/|v|\) the unaveraged expression is
\[
 \frac{nn^{\mathsf T}+u(np^{\mathsf T}+pn^{\mathsf T})
                    +u^2(pp^{\mathsf T}-I)}
       {1+2u(n\cdot p)+u^2(p\cdot p-1)} .
\]
Averaging over opposite \(n\)'s removes the odd powers. Multiplying by the denominator recursively shows that each \(\Phi_j\) is a real symmetric matrix polynomial, of degree at most \(2j\) in \(p\), even and of degree at most \(2j+2\) in \(n\). The entries of every coefficient in the \(p\)-polynomial are bounded by \(10^{5j}\) for real unit \(n\), by Cauchy's formula on \(|u|=.01,\ |p_i|\le1\). Indeed the denominator has modulus \(>.9\) there and each numerator entry is bounded by 2. The entries, multiplied by \(z^j\), belong to \(\mathcal P\) for \(1\le j\le J\).

We want the exact algebra constraints
\[
             \mathcal L(b_i)=\rho\int b_i\,d\mu,\qquad 1\le i\le m .  \tag{M18}
\]
They force the terms \(1\le j\le J\) to be constant in space to the accuracy of the product tails. Define the constant-coefficient symbol
\[
 \mathcal D(p)=\sum_{j=1}^J(s/R_0)^{2j}\int z^j\Phi_j(n,p)\,d\mu .
\]
On \(|p|\le2\) it has a decomposition
\[
       \mathcal D(p)=\gamma I+T(p)\ell(p),\qquad
               |\gamma|,\ \|\ell\|_\infty\le B^{-1100},               \tag{M19}
\]
where \(\ell\) is self-adjoint and commutes with \(T\). Indeed the average is covariant under all orthogonal transformations. At \(p=t{\bf e}_1\) it has diagonal form \((D_L(t^2),D_T(t^2),D_T(t^2))\) by sign reflections and permutation of the last two coordinates. The entries are polynomials in \(t^2\). On \([0,4]\) their values and derivatives have modulus bounded by
\(\sum_{j=1}^J (s/R_0)^{2j} 10^{5j}(j+1)^2 4^j<B^{-1101}\)
from the coefficient estimates. Take \(\gamma=D_T(1)\). On transverse vectors use \(\ell=(D_T(|p|^2)-\gamma)/(|p|^2-1)\) with its continuous value at 1, and on longitudinal vectors \(\ell=\gamma-D_L(|p|^2)\). At zero these definitions agree since the matrix there is scalar. This proves (M19).

The remaining constraint is the real symmetric matrix identity in the algebra
\[
      f_0 I+2d^2\mathcal L(P)+M_{31}+M_{34}+2d^2\rho\gamma I
                            = V+D_0^{\rm mult}.                      \tag{M20}
\]
Here \(P\) means \(nn^{\mathsf T}\). It is at this step that the fixed carrier phases and the real symmetry from (M9) and §5 are used.

### 6.1 Solving the constraints

Let \(D_X\) denote the left side of (M20) minus the right, divided by \(2d^2\), and \(D_Z\) the vector of left sides minus right sides of (M18), divided by \(\rho\). Put
\[
    E_X=D_X-\sum_u X_u P_u,\qquad E_Z=D_Z-U^{\mathsf T} W_c Z .
\]
On (M8) the following bounds hold, where the Lipschitz estimates use the maximum of the parameter norms:
\[
 \begin{array}{c|cc}
   &\text{norm}&\text{Lipschitz constant}\\ \hline
 E_X+(2d^2)^{-1}V & B^{-100} & B^{-100}\\
 E_Z & B^{-26} & B^{-120}.
 \end{array}                                                        \tag{M21}
\]
We give the details, including the difference in size between the value and derivative in the second line.

* By (M10) and the envelope sums of §4, replacing every \(\mathcal L(b)\) with \(\sum_\nu b(\nu)h_\nu^2\) for \(\|b\|_\infty\le1\) costs at most \(B^{42}s\) both in norm and in Lipschitz constant, also for the matrix \(P\). Use the bilinear estimate separately on the two differences. For \(E_Z\) this bound is then divided by \(\rho\).
* In \(E_X\), the constant axial and main terms with ideal directions cancel \(f_0/(2d^2)\) by (M4) and \(\sum_u P_u=3I\). The discrepancy of the main directions costs at most \(10^4/R\) also in Lipschitz constant. The auxiliary terms are bounded in both estimates by \(2\rho\), and the six face squares cost at most \(24Y^2\). The additional \(\rho\gamma I\) satisfies (M19). The terms \(M_{31},M_{34},D_0^{\rm mult}\), after division, cost at most
\[
       10^{12}\big(d(s/R_1)H Y+d^2+a^2/d^2\big)<B^{-150}
\]
by (M2),(M12),(M13). Only \(M_{34}\) varies with the unknowns. This proves the first line.
* In \(E_Z\), the auxiliary squares leave the constant vector \(\sum_c w_c b_i(v_c)-\int b_i\,d\mu\), bounded by \(B^{-28}\) by (M5). Each moment on the two groups at radii \(\ge R/2\) has modulus at most \(B^{-296}\) by (M6). Thus after division by \(\rho\) their combined contribution in both estimates is at most \(10^4 B^{-296}/\rho\). Adding \(B^{42}s/\rho\) proves the second line.

A direct use of (M7) on the **value** bound \(B^{-26}\) alone would lose control of \(Z\). We record the sharper row estimate needed at this point. For \(b=\sum_i x_i b_i\), (M6) gives \(x^{\mathsf T}U^{\mathsf T} W_c U x\ge B^{-18}\|b\|_\infty^2\). Let \(\Delta_i=\sum_c w_c b_i(v_c)-\int b_i\,d\mu\). For \(x=(U^{\mathsf T} W_c U)^{-1}\Delta\), the same quadratic form equals \(\sum_i x_i\Delta_i\), which has modulus at most \(B^{-28}\|b\|_\infty\) by (M5) applied to \(b\). Thus \(\|\mathcal R\Delta\|_\infty\le\|b\|_\infty\le B^{-10}\). For the remaining part of \(E_Z\) use (M7) on the explicit estimates above. We obtain
\[
       \|\mathcal R E_Z\|_{\mathcal A}\le B^{-9},\qquad
              \operatorname{Lip}(\mathcal R E_Z)\le B^{-88}.          \tag{M22}
\]
The constant vector here has degree zero in the algebra.

Iterate
\[
             (X,Z)\longmapsto(-\mathcal J E_X,-\mathcal R E_Z)
\]
starting with zero. The map takes (M8) into itself because \(\|V\|_{\mathcal A}<.004d^2\) and because of (M21)–(M22). It contracts with factor less than \(1/2\). The iterates converge by the geometric bound on successive differences. At their limit the two right-inverse identities give \(D_X=0,\ D_Z=0\). All iterates and the limit have real coefficients as spatial functions at each algebra degree. The resulting \(h_\nu\) are therefore well defined and have the asserted frequency support after evaluation. This completes the construction in (M4).


## 7. Accuracy on the low space [proved]

Here is the operator estimate from (M16)–(M20). A matrix symbol \(m(x)p^\alpha\) in the midpoint convention has Fourier matrix elements
\[
       \widehat m(p_+-p_-)\left(\frac{p_++p_-}{2}\right)^\alpha .
\]
On \(|p_\pm|\le2\) its norm is at most \(2^{|\alpha|}\|m\|_\infty\), by expanding the powers and using multipliers on the left and right of multiplication by \(m\). This applies in every fiber.

In the pair sum, divide out \(2d^2\). Each coefficient of \(p^\alpha\) in (M17) gives (M9) with \(f=l=h_\nu\) using the corresponding polynomial \(b\) of \(z,n\), times the displayed radial prefactor. By (M18), for \(1\le j\le J\) the sum over \(\nu\) gives the corresponding term of \(\rho\mathcal D(p)\) up to product tails. The tail errors for these terms in low operator norm are at most
\[
     600 q^{10}\sum_{j=1}^J(2j+1)^3\, 2^{2j}10^{5j}(s/R_0)^{2j}
                     \le q^9 .
\]
Use the evaluation bound following (M11) on the normalized coefficients. The power-zero term gives the evaluation of \(\mathcal L(P)\) with error at most \(600q^{10}\).

To estimate the remainder after \(J\) without using an exponential number of slow frequencies, take \(|p_i|\le 4\) complex and allow \(v\) in the polydisk about \(\nu\) from §4.1, with bilinear square in place of a norm square. Use \(n=v/\sqrt{v^{\mathsf T}v}\). In the fraction after (M17), each numerator entry has modulus at most 5 and the denominator has modulus at least \(1/2\) on \(|u|=.01\), using \(|n|\le2\) in Euclidean norm. At \(u=s/\sqrt{v^{\mathsf T}v}\) the even Taylor tail after \(2J\) thus has entries bounded by
\[
                    20(200s/R_0)^{2J+2}<q^{12}.
\]
Use Cauchy in \(v-\nu\) and \(p\) jointly. A Taylor coefficient of multi-indices \(\beta,\alpha\) is bounded by \(q^{12}B^{15|\beta|}4^{-|\alpha|}\). When \(v-\nu=s(g-h')/2\), use the derivative argument for (M10) for \(\beta\) and the midpoint bound for \(\alpha\). The resulting norm for one envelope pair is at most
\[
 3q^{12}\|h_\nu\|_\infty^2
 \left(\sum_{b\ge0}(b+1)^2(100 B^{15}s H)^b\right)
 \left(\sum_{j\ge0}(j+1)^2 2^{-j}\right).
\]
The bound sums to less than \(q^{10}\) over the representatives. This also justifies each summation by absolute operator norm convergence. In particular higher angular polynomials need no uniform continuation estimate like the one for the finite space \(\mathcal P\).

Combining the pair estimate and (M20) with (M12)–(M15) gives
\[
 \left\|S(T+F)-S_* - 2d^2\rho (T\ell)_0\right\|<q/10^4 .              \tag{M23}
\]
For clarity we detail all remaining errors.

1. To replace \(-(B_2GB_2)_0\) with \(-(VGV)_0\), the estimate
\[
                       \|B_2-V\|_\infty \le d^2 B^{-200}
\]
suffices. It follows by (M20), (M10), the product tail estimates, (M19), (M12)–(M13) and (M3). In detail the error divided by \(d^2\) is bounded by
\[
  2 B^{42}s+10^5 q^{10}+2\rho B^{-1100}
        +10^{12}\big(d(s/R_1)H Y+d^2+a^2/d^2\big).
\]
Here (M2) directly bounds the last term by \(B^{-300}\), strengthening the estimate in (M21). This replacement thus costs at most \(2d^4 B^{-200}\le 2 q B^{-188}\), using \(\|G\|\le1\).
2. The total from (M14), the errors after (M15), and (T6) with \(30d\) is at most
\[
  10^{18}\left( d^5+d^4 sH+d^3(sH/R_1)^2 Y+d^3(sH/R_1)Y^3\right)<q B^{-100}.
\]
Indeed the middle two terms divided by \(q\) are at most \(B^{12+7-500}\) and \(B^{9+1400+14-1800}\). The other two have at least a factor \(q^{1/4}\) after division, with powers of \(B\) below 5000, so (M2) suffices.
3. All algebra evaluation and Taylor tails above together cost \(<q^8\), and the error in (M3) is at most \(10^{15}a^3<qB^{-100}\) by (M2). Equations (M19)–(M20) then leave just the constant-coefficient term in (M23).

## 8. Gap and cutoff [proved]

Set \(Q=I_U+d^2\rho\ell_0\) on the low space. Since \(\ell\) commutes with \(T\), (M19) and \(\|S_*-T_0\|\le100a\) from §7.2 of the notes give
\[
    \left\|Q S_* Q-S_* - 2d^2\rho (T\ell)_0\right\|
          \le 200a d^2\rho B^{-1100}+4 d^4\rho^2 B^{-2200}<q/10^4.
\]
The estimate on \(S_*-T_0\) follows also from the expansion before (38), with the bound in (T3) on the scalar profile. As there, by (33) and the bounds on \(B_1\), \(\|(B_1Q)^{-1}\|\le2\). Thus \(Q S_* Q\) has inverse norm at most \(100/q\), and (M23) gives inverse norm \(\le200/q\) for \(S(T+F)\).

As at the end of §8.3 of the notes this excludes the whole closed interval \(|\lambda-1|\le q/10^5\) in the magnetic fibers for the scalar electric multiplier \(1-F\), since \(\|F\|_\infty\le30d\). Use
\[
                       \varepsilon=(1+\delta/2)(1-F).
\]
It is real and in \([1,1+\delta]\), and periodic by the choice of \(L\). After scaling the excluded interval by \(1/(1+\delta/2)\), the argument of §9.1 of the notes gives a genuine gap for the full solenoidal operator with positive spectral endpoints, relative width at least \(2q/10^5\) and \(1/2\le\lambda_{\rm mid}\le3\). This gives the first two parts of (M1) as at the end of the T proof. The largest \(|\nu|\) in (M4) is at most \(3 B^{400}\), so all frequencies have modulus at most \(3 B^{400}/s+H\le12 B^{900}\). Each nonzero Fourier frequency \(g\) has wavelength \(\sqrt{\lambda_{\rm mid}}/|g|\) in the stipulated units. This proves the final assertion. \(\square\)

## 9. Checks and scope

**Numerical.** `scripts/test_moments.py` with output in `output/test_moments.txt` checks the paired symbol, Taylor coefficients, angular averages, residue restrictions, complex extensions, sampling grid, moment inversion, two coupled corrections, weighted polynomial multiplication and scale inequalities. The calculation with 4096 auxiliary nodes used 56 moments. Both correction residuals fell below \(10^{-12}\) in three iterations. The test uses pivoted QR to get approximate interpolation points, whereas the proof uses a maximum on the continuous parameter set. On a coarser 1000-node test the values between the sample directions were large, despite small errors at those directions. This is a reason to control the full polynomial norm as in (M5)–(M6). The test includes that unsuccessful mesh. The skew derivative and decomposition into short returns are also tested by the two T scripts.

**Failed approach and open questions.** Applying the two-radius calculation (T5) directly at this slower frequency scale leaves its bound \(O(d^2s^4 H^4)\) too large to infer accuracy \(o(q)\). Ignoring derivatives of the envelopes in the higher moments would create additional terms from order four onwards. The midpoint shift in (M9) keeps them. I do not know how small the Fourier cutoff can be, or whether a fixed cutoff independent of contrast would suffice for a fourth-power gap. The improvement here concerns the spatial frequencies for the same width and period as (F1).

