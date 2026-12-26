# A square bound for every linear deformation of a bounded-variation profile

**Theorem 33 (proved).** In the normalized variables of [NOTES.md](NOTES.md), in either 3D problem, let \(B\) be **any invertible real \(3\times3\) matrix**, and let
\[
       V(x)=P\big((2\pi B)^{-1}x\big)
\]
be an admissible normalized profile. Here \(P\) is periodic on the unit torus, with total variation at most \(D_0\) as in D.6 of [DETUNING.md](DETUNING.md). For all \(0<\delta\le1/2,\ Y=\log(2/\delta)\),
\[
        w\le 10^{400000}Y^{650}\delta^2(1+2\sqrt{D_0})^4 .           \tag{G33}
\]
The constant is independent of the condition number, volume, lattice angles, and orientation of the cell. \(P\) and \(B\) may vary with \(\delta\). The columns of \(B\) are the periods in mid-gap wavelengths. Thus every linear deformation of a piecewise constant material with bounded total interface area on the reference cell obeys a square bound up to logs, including deformations that leave some physical features at the wavelength scale and stretch others arbitrarily far. The same conclusion holds assuming just
\[
       \int_{[0,1]^3}|P(y+v)-P(y)|^2\,dy\le2D_0|v|
                              \qquad(v\in\mathbb R^3).             \tag{G34}
\]
In particular the result extends Theorem 24's bounded-variation application to unbounded aspect ratios. The constants here sacrifice size and logarithms for uniformity.

**Idea.** If the longest singular length is at least \(1/\delta\), then all significant transfers are close to a plane in squared mean. Theorem 32 handles this case. Otherwise use the period argument of Theorem 27 with the product bound of Theorem 24. The volume of a lattice cell must be large enough to contain an embedded ball at the shortest period scale. This couples the period estimate back to the Fourier power bound and prevents excess loss from the short singular length. In particular we do not equate a short singular direction with a short lattice vector. All steps through §3 are **proved**. The proof uses [PERIOD.md](PERIOD.md) but requires neither the propagation estimates nor the exponent of Theorem 26.

## 1. A period bound depending on the two powers

First we prove a separate assertion for any admissible medium in either problem. Let
\[
 \begin{split}
 S&=\sum_{0<|q|<1/4}\frac{|v_q|^2}{\max(|q|,\delta^2)},\qquad
 Z^2=\sum_{||q|-2|<1/4}|v_q|^2,\\
 E&=\delta^2\big(1+Z\sqrt{\min(S,1/\delta)}\big),\\
 h'&=10^{-36},\qquad A=10^5/h'=10^{41},\qquad C=A^{3000}Y^{180}.
 \end{split}
\]
If there is a gap, every nonzero period of its lattice of length \(L\) in mid-gap wavelengths satisfies
\[
                             L^{-2}\le C E .                        \tag{G35}
\]
Here \(E\) need not be comparable to the gap width. It is defined by the Fourier data at its centre.

The proof follows K.1–K.6 of PERIOD.md with a different estimate on the first line of (K5). We specify all changes and parameter ranges. K.1 gives \(L>1/4\), so (G35) holds for \(\delta\ge A^{-1200}\) since \(E\ge\delta^2\). Otherwise set
\[
               t=A^{20}E,\qquad
       \delta^2<t\le 2 A^{20}\delta^{3/2}<\delta/16,\qquad Y>100 .
\]
Use the signed count \(N(k)\) of (K2), free count \(N_f(k)\), shell and matrices \(H,D_0,D_1,D_f\), weights \(R_0,R_1\), and average \(\mathcal J\) of K.2 with this \(h',A,t\). In particular \(b=(h')^2/1000,\ l=A^{-12},\ r=10\delta\). The Schur and frame error \(4\delta^2/b+|y|^2+6\delta r\) is less than \(t/2\). The cases of small momentum or the longitudinal branch are handled in K.1–K.2 independently of the size of the gap.

We have
\[
          \mathcal J n\big(R_0(H-D_0)R_0\big)
                                    \le A^{90}Y^{90} E .            \tag{G36}
\]
For \(S\le1/\delta\) use D.1–D.5 of DETUNING.md at \(h'\) with no clusters. The actual two powers restricted to the smaller neighborhoods are bounded above by \(S,Z^2\). The estimates there before the crossing comparison use only the displayed ranges of \(t,\delta,Y\), and give the result with uniform \(s\) and \(y\) averages as follows. The slow contribution is bounded by \(A^{60}Y^{80}\delta^2\) from C.7 of [CURVED.md](CURVED.md), and the fast terms away from the annulus or with one spectral energy above \(\delta\) cost at most \(2A^{12}Y^6\delta^2\) by (C3) and D.4. In (D33) choose \(K=\max(1,\sqrt S/Z)\) if \(Z>0\). Then \(S/K+KZ^2\le2(1+Z\sqrt S)\). The low-low contribution is absent for \(Z=0\). Sum by (M8) or (P2). For \(S>1/\delta\) use just C.7 and (C3), without clusters, since
\[
                   \delta^3 Z^2/t\le A^{-20} E .
\]
Indeed here \(E\ge\delta^{3/2}Z\). Both arguments are estimates of the perturbation before using the lower bound in (C2), and are independent of any spectral exclusion at width \(t\). The smooth \(s\)-density costs a factor at most \(10^4\) and the offsets do not enter. This proves (G36).

For the other two lines of (K5), keep their proofs without change. The refinement uses (P7) of [PRISMS.md](PRISMS.md) with \(K=1,\ h_0=10^{35}h'=1/10\), including the density comparison in K.2. The range \(\delta<A^{-1200}\) implies the bounds \(\delta<4 A^{-1000},\ \sqrt\delta<2 A^{-500}\) of P.1. With \(Y>100\) and the above range of \(t\) all the monotone-count and prism estimates still apply. Thus (K4) replaces the exact difference of counts, against the indicated Fourier factor of modulus one, by (K6) at integrated cost at most
\[
   4A^{20} t+16 A^{90}Y^{90}E+16 A^{200}Y^{100}\delta^2
                                   \le A^{210}Y^{100}E .
\]
K.4–K.5 use only the geometry, frame estimates and smallness of \(\delta\), with no reference to the original cutoff \(t\). They bound the absolute value of the signed integral of (K6) by \(A^{130}Y^{71}\delta^2\), summing the \(2Y\) rings and both other contributions. In particular the right side of (K3) can now be replaced by \(A^{220}Y^{100}E\). By K.6 one of the tested Fourier coefficients has absolute value at least \(.005/(2\pi L)^2\). This proves (G35).

## 2. Two estimates for the deformed profile

By D.6 of DETUNING.md the total variation assumption implies (G34), using the amplitude bound. Write \(M\) and \(m\) for the largest and smallest singular values of \(B\), and let \(a_j\) denote the Fourier coefficients of \(P\), indexed by \(j\in\mathbb Z^3\) in the convention with \(2\pi\). Then \(v_q=a_j\) for \(q=B^{-\mathsf T}j\). For every \(J>0\),
\[
                     \sum_{|j|\ge J}|a_j|^2\le 2D_0/J.              \tag{G37}
\]
Indeed take \(v\) uniformly on the sphere of radius \(1/J\) in (G34). The factor on \(|a_j|^2\) by Parseval and spherical height is \(2(1-\sin x/x)\) with \(x=2\pi |j|/J\), hence at least 1 on \(|j|\ge J\). Also \(|q|\ge |j|/M\) and \(|j|\ge m|q|\). It follows by Parseval and (G37) that
\[
                        S\le M,\qquad Z^2\le2D_0/m .                \tag{G38}
\]

Let \(e\) be a left singular vector of \(B\) for \(M\). Then \(|q\cdot e|\le |j|/M\), since \(|B^{-1}e|=1/M\). Therefore for the \(h\) of Theorem 32 the squared sum in (E32) is at most
\[
                              2D_0/(h M).                           \tag{G39}
\]
The distinction between \(m\) and \(M\) in these two bounds is essential.

## 3. Closing the estimate

If \(M\ge1/\delta\), use (G39) and [Theorem 32](ESCAPE.md). This gives
\[
     w\le (10^9 Y)^{200}Y^{100}\delta^2
                                    (1+\sqrt{2\cdot10^4Y D_0}),
\]
which implies (G33).

If \(M\le1/\delta\), take \(L\) to be the shortest nonzero length in \(B\mathbb Z^3\). An open ball of radius \(L/2\) is injective modulo the lattice. Integrate its indicator over all translates of a fundamental parallelepiped, or use disjointness of its translates, to get
\[
                      \pi L^3/6\le|\det B|\le m M^2.
\]
Hence, with \(x=1/(\delta L)\),
\[
       Z\sqrt S\le \sqrt{2D_0 M/m}
          \le 2\sqrt{D_0}(M/L)^{3/2}\le 2\sqrt{D_0}\,x^{3/2}.
\]
By (G35),
\[
                      x^2\le C(1+2\sqrt{D_0}\,x^{3/2}).
\]
For \(x\ge1\) divide by \(x^{3/2}\), obtaining \(x\le C^2(1+2\sqrt{D_0})^2\). This last bound also holds for \(x<1\). Substituting in (D24) with \(h=1/4\) gives
\[
     w\le (4\cdot10^5)^{200}Y^{100}\delta^2
                         C^3(1+2\sqrt{D_0})^4 .
\]
Since \(C=10^{123000}Y^{180}\), this proves (G33) in the second case too.

## 4. Errors on the same cell

**Proved.** Suppose the actual admissible \(V\) has periods \(2\pi B\) (meaning the columns) and is within \(K\sqrt\delta\) in root mean square on this cell of a profile as in Theorem 33. The conclusion (G33) remains valid with \((1+3\sqrt{D_0}+2K)^4\) replacing the last factor. Indeed apply the argument to the Fourier data of \(V\). On every selected set its squared power is at most twice that of the comparison profile plus \(2K^2\delta\) by Parseval. In the case \(M\ge1/\delta\), replace (G39) by \(4D_0/(hM)+2K^2\delta\), which suffices in (E32). Otherwise \(S\le M\) still holds by the lattice and amplitude of \(V\). Thus
\[
      Z\sqrt S\le \sqrt{M(4D_0/m+2K^2\delta)}
                   \le 3\sqrt{D_0}\,x^{3/2}+2K .
\]
Use this in (G35) and divide as before for \(x\ge1\). Then \(x\le C^2(1+3\sqrt{D_0}+2K)^2\) in all cases and the asserted bound follows as in §3. The common cell condition allows using the length \(L\) for the actual spectrum.

## 5. Tests and limits

**Numerical.** [skew_cells.py](scripts/skew_cells.py) uses Fourier coefficients of two different box indicators on the unit torus. It tests the translation estimate, spectral tails, direction choice, the volume and power inequalities on eight rotated and skew cells with ratios \(M/m\) up to 6700. The ball test uses the shortest of a truncated list, which can only make the numerical test harder. It makes no assertion of exact minimality. In 200,000 random scalar tests the cost used in the two branches of (G36), after removing its prefactors and the common factor \(A^{20}\) in \(t\), divided by \(E\), was below 2. The last bound on \(x\) had maximum ratio below .611, including a second test with the squared-mean errors of §4. See [output](output/skew_cells.txt) and the individual tests of Theorems 24, 27 and 32.

**Limit.** The modulus (G34) is required on the reference cell. A superposition of separately deformed interface families need not satisfy this condition in a common coordinate system with uniform \(D_0\). This leaves open the square upper bound for arbitrarily interlaced families of different scales.
