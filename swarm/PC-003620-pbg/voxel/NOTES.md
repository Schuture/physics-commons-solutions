# Certified three-dimensional gaps above the two acoustic Maxwell bands

**Result [proved with certificates].** These are scalar, lossless, nonmagnetic **binary** crystals. The index contrast is exactly \(n\). The conventional cube has side \(2\pi\) and the vacuum speed is one. Both transverse polarizations and **every** Bloch vector are included. The following open intervals of squared angular frequency are free of spectrum.

| Case | \(n\) | \(a=\omega_-^2\) | \(b=\omega_+^2\) | Relative frequency width, lower bound |
|---|---:|---:|---:|---:|
| `b188` | \(47/25\) | \(8928163/2^{24}\) | \(8947289/2^{24}\) | \(0.1069\%\) |
| `b189` | \(189/100\) | \(8957523/2^{24}\) | \(8960543/2^{24}\) | \(0.0168\%\) |
| `b2` | \(2\) | \(8177215/2^{24}\) | \(8576513/2^{24}\) | \(2.3836\%\) |

The exact widths of the displayed intervals are \(2(\sqrt b-\sqrt a)/(\sqrt b+\sqrt a)\). The spectral gaps could be wider. The band number is **2 per primitive cell**. At zero Bloch vector there is the usual static-mode exception discussed in §2.

**Exact geometry [definition].** Tile a conventional cube periodically by \(R^3=256^3\) cubes of side \(2\pi/R\) centered at the points \(2\pi j/R\) for \(j\in(\mathbb Z/R)^3\). Write
\[
 (p_1,p_2,p_3,p_4)=(X+Y+Z,-X+Y+Z,X-Y+Z,X+Y-Z)
\]
at each center \((X,Y,Z)\). Set the permittivity throughout its cube equal to \(n^2\) if
\[
 -\cos p_1+\cos p_2+\cos p_3+\cos p_4+s\sum_{i=1}^4\cos(2p_i)>t,
 \tag{1}
\]
and to 1 otherwise. The lowest-contrast row uses \(s=1/10,\ t=18/25\). The other two rows use \(s=0,\ t=4/5\). Use half-open cubes for a pointwise definition. Null sets do not affect the proof. The voxels are the **actual** dielectric. In particular no error estimate for approximating a curved surface by these cubes is needed.

The shared sources `arith.hpp`, `form.hpp`, and `zone.cpp` are in the parent directory. The rest of this proof is independent of its interface integration and trial fields.

**Checking [certified].** Run `./verify.sh` in this directory, with expected stdout in `expected.txt`. Run `./verify.sh b189` to check a single case. This needs a little-endian Linux host, Bash, GNU C++17 with OpenMP and Boost.Multiprecision headers, and Python 3.10+ with NumPy. The script creates an isolated directory in `../../.tmp`. It is offline. No external eigensolver is used to verify a certificate.

**Status key.** Each section's status applies throughout unless a paragraph specifies a different status. `Proved` denotes analytic argument. `Certified` denotes exact computation together with its justification. `Numerical` and `heuristic` information is excluded from the proof.

## 1. Fourier space and symmetry [proved, with the finite mask checks of §6]

Use normalized cell measure and the complex inner product. Write
\[
 \mathcal G=\{g\in\mathbb Z^3:g_1\equiv g_2\equiv g_3\bmod 2\}.
\]
Translations by \(\pi(e_i+e_j)\) for distinct coordinate directions generate the fcc lattice of periods. They shift the voxel centers onto themselves and leave (1) invariant. Their reciprocal lattice in angular units is \(\mathcal G\). Inversion, coordinate permutations, and reflection of the first coordinate followed by translation by \((0,\pi/2,\pi/2)\) preserve the mask. For the reflection, the first two cosines exchange and change sign, and the last two exchange. The second-harmonic sum is invariant. The script checks all these facts on the integer array. Section 6 also certifies that the \(111\) Fourier coefficient is nonzero. By symmetry all signed \(111\) coefficients are nonzero. Those labels generate \(\mathcal G\) (their differences give \(2e_i\)), so this is the full period lattice.

In the Bloch fiber \(k\), Fourier labels are \(q=g+k\). Put \(C_g v=q\times v\) and \(C=\bigoplus_g C_g\), so curl is \(iC\), \(C^*=-C\). The magnetic operator has quadratic form
\[
 m(h)=\langle Ch,\varepsilon^{-1}Ch\rangle,\qquad
 q\cdot h_g=0,\quad \sum_g (1+|q|^2)|h_g|^2<\infty.
\]
Here and below a multiplication operator is written in Fourier coordinates when necessary. On transverse fields \(\|Ch\|^2=\sum |q|^2|h_g|^2\), also valid at \(q=0\). This form is closed and its domain is compactly embedded in the transverse Hilbert space, by the Fourier tail bound and \(1\le\varepsilon\le n^2\). We use the ordinary min-max principle for this compact-resolvent problem.

The space group yields unitary equivalence for all signed permutations of \(k\), since rotations/reflections act on vector components and the two curl signs for a reflection cancel. A lattice shift of \(k\) by \(\mathcal G\) merely relabels the modes. Choose a shortest representative, sort and change signs. Comparison with the translates by \((-2,0,0)\) and \((-1,-1,-1)\) puts it in
\[
 \mathcal K=\{(x,y,z):1\ge x\ge y\ge z\ge0,\ x+y+z\le3/2\}.
 \tag{2}
\]
Sufficiency of this cover uses only the inclusion just proved.

Keep the following \(L=7\) low labels, in this order,
\[
 \mathcal L=\{(0,0,0),(-2,0,0),(0,-2,0),
 (-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1)\}.
\]
All other labels satisfy
\[
 |q|^2\ge\rho=8/3 \quad(k\in\mathcal K).              \tag{3}
\]
Indeed, an odd label with a coordinate of magnitude at least 3 has a shifted coordinate of magnitude at least 2. For remaining odd labels outside \(\mathcal L\), \(g_1=1\), \(g\cdot k\ge-z\), hence \(|q|^2\ge3-2z+3z^2\ge8/3\). For even labels with at least two nonzero coordinates use \((4-x-y)^2/2\ge25/8\). A single nonzero coordinate of magnitude at least 4 or positive sign is immediate. The remaining case \((0,0,-2)\) gives \(4-4z+3z^2\ge11/4\) since \(z\le1/2\).

## 2. Finite inertia and passage to Maxwell [proved]

Let \(X_N\) contain all vector Fourier modes in \(\mathcal G\) with \(|g|_\infty\le N\), let \(P_N\) denote its projection, and let \(K_N\) be the number of labels, before counting vector components. In this section consider any \(N\ge H\) where \(H\) is the certificate cutoff. Use the finite matrix \(A_N=P_N\varepsilon|_{X_N}\), with \(I\le A_N\le yI\), \(y=n^2\). We invert **after** compression.

For positive \(\lambda\) consider the Hermitian block matrix on two unconstrained copies of \(X_N\)
\[
 Q=\begin{pmatrix}-A_N&C^*\\ C&-\lambda I\end{pmatrix}.
\]
Eliminating the electric variable by congruence leaves \(C A_N^{-1}C^*-\lambda I\) and \(3K_N\) negative directions. The unshifted matrix equals \(C^*A_N^{-1}C\), and its kernel consists exactly of the longitudinal vectors, with all three components allowed at \(q=0\). The kernel has dimension \(K_N+2\mathbf1_{k=0}\) in (2). On its orthogonal complement the eigenvalues are exactly the positive transverse magnetic eigenvalues of the finite problem.

Alternatively eliminate first the low magnetic variable. This adds \(3L\) negatives and \(C_{\mathcal L}^*C_{\mathcal L}/\lambda\) to the low electric block. Partition all other variables into the low electric \(u\in\mathbb C^{21}\) and the high electric and high magnetic variables. Write \(Q_h\) for the high-high block and \(S_N(\lambda,k)\) for the Schur complement on \(u\).

Scale the high magnetic variable by \(1/\sqrt\lambda\) on both sides of \(Q_h\). Compare in Hermitian order with the two constant media 1 and \(y\). For constant \(e\), each high wave gives two longitudinal eigenvalues \(-e,-1\), and two copies of the transverse block
\[
 \begin{pmatrix}-e&|q|/\sqrt\lambda\\|q|/\sqrt\lambda&-1\end{pmatrix}.
\]
For each row, a positive integer \(c\) is checked to satisfy
\[
 b(y+1/c)(1+1/c)<\rho.                                   \tag{4}
\]
For \(0<\lambda\le b\), comparison with \(e=y\) gives at least \(2(K_N-L)\) eigenvalues \(\ge1/c\), and comparison with \(e=1\) at least \(4(K_N-L)\) eigenvalues \(\le-1\). This accounts for every eigenvalue, proves invertibility, and determines the inertia of \(Q_h\).

Consequently, writing \(n_-\) for the dimension of the negative spectral subspace, the count of **positive** finite magnetic eigenvalues \(<\lambda\) is
\[
 n_-(S_N(\lambda,k))-L-2\mathbf1_{k=0}.                    \tag{5}
\]
The number equal to \(\lambda\) is \(\dim\ker S_N\). Sections 3–7 give, uniformly in \(N\ge H\) and \(k\) in (2),
\[
 n_-(S_N(a,k))\ge L+2=9,\qquad
 n_+(S_N(b,k))\ge 2L-2=12.                                \tag{6}
\]
Equation (5), including the count of equalities at \(b\), now puts exactly two positive eigenvalues below \(a\) and none in \([a,b]\) when \(k\ne0\). At \(k=0\) there are no positive eigenvalues through \(b\).

**Limit.** Fix \(k\). Work on the transverse space with the constants omitted when \(k=0\). The finite form on this subspace intersected with \(X_N\) is
\[
 m_N(h)=\langle Ch,A_N^{-1}Ch\rangle
 =\sup_{v\in X_N}\{2\operatorname{Re}\langle v,Ch\rangle
                        -\langle v,\varepsilon v\rangle\}.
\]
Completing the square proves this equality. The unrestricted \(L^2\) supremum gives \(m(h)\). In particular \(m_N\le m\) and \(m_N\ge\|Ch\|^2/y\). Projection of a finite span of exact eigenvectors converges in form norm and preserves transversality, proving the limsup half of convergence of each ordered eigenvalue. For the liminf take the first \(j\) orthonormal finite eigenvectors on a subsequence realizing the liminf of eigenvalue \(j\). They are uniformly form-bounded and after extraction converge strongly in \(L^2\) and weakly in the form domain. For any fixed unit linear combination, test the supremum with a fixed trigonometric vector \(v\). Eventually \(v\in X_N\), so the expression at the limit is at most that liminf. Take the supremum over such \(v\), dense in \(L^2\), and use min-max on the limiting orthonormal \(j\)-tuple. This proves the reverse inequality. Thus the open interval \((a,b)\) survives the limit.

At \(\Gamma\), the physical divergence condition permits all three static constants. Away from \(\Gamma\) exactly two transverse constant Fourier components are available at \(g=0\), giving an upper bound \(|k|^2\) for both acoustic eigenvalues by min-max. They tend to zero. One can include a two-dimensional zero space at \(\Gamma\) for band numbering, or retain the extra static field. Neither choice changes the gap. For the whole-space statement one can group the ordinary Fourier transform by \(k+\mathcal G\). Curl and divergence act fiberwise and periodic multiplication acts within the fibers (first for trigonometric polynomials, then by bounded strong approximation). The distance of an interior point of the gap to all fiber spectra is bounded below by its distance to the endpoints. The direct integral therefore has the same exclusion.

## 3. Common notation for the two enclosures [proved]

Write \(C_\ell\) and \(C_h\) for the restrictions to low and high labels. Identify a low vector \(u\) with its extension by zero. For given \(u\), high electric \(E\), high magnetic \(J\), put \(F=u+E\). After the low magnetic elimination the quadratic form is
\[
 \mathcal T_\lambda(u,E,J)=
 \lambda^{-1}\|C_\ell u\|^2-\langle F,\varepsilon F\rangle
 +2\operatorname{Re}\langle J,C_h E\rangle-\lambda\|J\|^2.    \tag{7}
\]
Its stationary value in the high variables is \(u^*S_Nu\). The stationary point is unique. We will exhibit two **lower** quadratic bounds, one for \(-a S_N(a,k)\), one for \(b S_N(b,k)\).

All witnesses have support in \(X_H\), with high coefficients zero at the seven low labels. Let \(A=P_H\varepsilon|_{X_H}\), \(d_H=\dim(X_H)/3\), and \(W\) be the real symmetric convolution matrix on \(X_H\) using the dyadic moments of §6. There is no mixing between vector components in this multiplication. With \(P=2^{31}\), the maximum absolute row sum gives
\[
 \|A-W\|\le\delta=d_H/P.
 \tag{8}
\]
The symbol \(W\) here denotes a matrix, unrelated to a corner of the Brillouin zone.

## 4. Magnetic trial for the upper bound on band 2 [proved]

For arbitrary high \(J\in X_H\) let \(J_T\) be its component transverse wave by wave. After maximizing (7) over \(E\), the Hessian in the high magnetic variable, up to the conventional factor 2, is \(C_h (A_N)_{hh}^{-1} C_h^*-\lambda I\). This is positive definite on the high transverse space by (3) and (4), decoupled from the longitudinal space where it is \(-\lambda I\). There is no longitudinal linear term. Its stationary value is obtained by minimizing on the transverse space. Thus (7) at \(J_T\), maximized over \(E\), is an upper bound for \(u^*S_Nu\).

Take any additional low vector \(d\) and set \(D=d+C_h^*J\). In (7),
\(2\operatorname{Re}\langle J_T,C_hE\rangle=2\operatorname{Re}(\langle D,F\rangle-\langle d,u\rangle)\).
Maximizing over unrestricted \(F\) gives the bound with \(\langle D,\varepsilon^{-1}D\rangle\) by completing the square. The binary identity \(\varepsilon^{-1}=(1+y-\varepsilon)/y\) and (8) imply
\[
 \langle D,\varepsilon^{-1}D\rangle\le
 \frac{(1+y+\delta)\|D\|^2-\langle D,W D\rangle}{y}.
\]
Also \(\|J_T\|^2\ge\|J\|^2-\rho^{-1}\sum_{g\notin\mathcal L}|q\cdot J_g|^2\). We obtain
\[
\begin{split}
 -a u^*S_N(a,k)u\ \ge\ u^*B_a(k)u
 ={}&-\|C_\ell u\|^2+2a\operatorname{Re}\langle d,u\rangle\\
 &-\frac a y\big[(1+y+\delta)\|D\|^2-\langle D,W D\rangle\big]\\
 &+a^2\left(\|J\|^2-\frac38\sum_g |q\cdot J_g|^2\right).
\end{split}                                                     \tag{9}
\]
The witnesses \(d,J\) are linear maps of \(u\) and affine in \(k\). The divergence term permits completely arbitrary such trial coefficients, including integer rounding errors.

## 5. Electric trial and residuals for the lower bound on band 3 [proved]

Use different high fields \(E,J\) in (7) and set \(\lambda=b\). For the exact high residual
\[
 r=\big(C_h^*J-P_{h,N}\varepsilon F,\ C_h E-b J\big)
\]
where \(P_{h,N}\) projects to the high part of \(X_N\), the exact identity is
\[
 u^* S_N u=\mathcal T_b-r^* Q_h^{-1} r.                        \tag{10}
\]
This follows by subtracting the stationary solution in the high variables.

**Two residual weights.** We need an upper bound for the second term being subtracted. Along the affine path in the high-high compression from \((A_N)_{hh}\) to \(yI\), invertibility holds by (4). Differentiating the inverse, \( (Q_h^{-1})'=-Q_h^{-1}Q_h'Q_h^{-1}\ge0\), since \(Q_h'\le0\). At the constant endpoint the inverse is diagonal in the wave labels. In the scaled variables of §2 it is bounded above by \(cI\). Thus the part within \(X_H\) costs at most \(c\) times the squared norm of the electric residual plus \(c/b\) times that of the magnetic residual. Outside \(X_H\) there is only an electric residual. On it the electric diagonal block of the endpoint inverse has transverse eigenvalue \(b/(|q|^2-yb)\) and longitudinal eigenvalue \(-1/y\). Here \(|q|\ge H\), since some \(|g_i|\ge H+1\). We check \(b(y+256)<H^2\), so a cost \(\tau=1/256\) suffices outside. Monotonicity *before* splitting into waves is important since the variable-coefficient inverse need not respect that split.

**Exact treatment of a jump.** The outside electric residual norm squared is bounded by
\[
 \|(I-P_H)\varepsilon F\|^2
 =(1+y)\langle F,A F\rangle-y\|F\|^2-\|A F\|^2
\]
using \(\varepsilon^2=(1+y)\varepsilon-y\) and Parseval. To replace \(A\) by \(W\), write this expression as
\(((y-1)/2)^2\|F\|^2-\|(A-(1+y)I/2)F\|^2\).
Since \(I\le A\le yI\), increasing the expression by at most
\(\delta(y-1+\delta)\|F\|^2\) after substituting \(W\) gives an upper bound. This sums the entire infinite tail. No assumption on the decay of Fourier coefficients across a jump is made.

**Assembled lower bound.** Let \(P_{h,H}\) project onto the high labels inside \(X_H\), and put
\[
 R_e=C_h^*J-P_{h,H} W F,\qquad R_j=C_h E-bJ.
\]
The true electric residual inside \(X_H\) has norm at most \(\|R_e\|+\delta\|F\|\). The square is at most
\((33/32)\|R_e\|^2+33\delta^2\|F\|^2\) by Young's inequality. Finally, replacing the mass term in (7) costs at most \(\delta\|F\|^2\).
With
\(\eta=\delta+33c\delta^2+\tau\delta(y-1+\delta)\),
(10) gives
\[
\begin{split}
 b u^* S_N(b,k)u\ \ge\ u^*B_b(k)u
 ={}&\|C_\ell u\|^2+b\left[2\operatorname{Re}\langle J,C_hE\rangle-b\|J\|^2-\langle F,W F\rangle\right]\\
 &-b\,\tau\left[(1+y)\langle F,W F\rangle-y\|F\|^2-\|WF\|^2\right]\\
 &-b\,\eta\|F\|^2-\tfrac{33}{32}bc\|R_e\|^2-c\|R_j\|^2 .
\end{split}                                                       \tag{11}
\]
Again \(E,J\) are maps linear in \(u\) and affine in \(k\). Both (9) and (11) give **degree at most four**, real symmetric polynomial matrices valid for complex \(u\) by complexification. These bounds apply also when the outer truncation is exactly \(H\).

## 6. Moments, convolution and polynomial assembly [certified]

### 6.1 Voxel integration

Let \(m_j\in\{0,1\}\) be the mask from (1) and define the normalized discrete Fourier coefficient
\(\widehat m_g=R^{-3}\sum_j m_j e^{-2\pi i g\cdot j/R}\).
The mask is even, hence these coefficients are real. Direct integration over the cubes gives the exact moment
\[
 \varepsilon_g=\mathbf1_{g=0}+
 (y-1)\widehat m_g\prod_{i=1}^3\operatorname{sinc}(\pi g_i/R),
 \qquad \operatorname{sinc}(z)=\sin(z)/z
\]
with value 1 at zero. The coefficients outside \(\mathcal G\) vanish. Computing a normalized conventional-cell integral is equivalent to using a primitive cell for these moments, by periodicity.

Here is the interval audit for `moments.py` and `dft.cpp`. Let \(U=2^{46}\).

* The cosine table starts with exact quadrant values. Each halving of the angle uses the nonnegative square root of \((1+x)/2\) on the first quadrant, with integer square root on intervals of mesh \(2^{-128}\), then reflections. The integer endpoints include the exact values. The reported integer scaled by \(U\) is checked within one unit for each cosine. With the integer common denominator \(v\) of \(s,t\), the threshold comparison in units of \(1/(vU)\) has error at most \(4(v+|vs|)\). All comparisons are separated by more than this. The script checks both phases occur and verifies symmetry by array equalities.
* The normalized, radix-two, decimation-in-time discrete Fourier transform is computed by bit reversal on each axis and butterflies \((z\pm w z')/2\). Each complex root \(w\) uses the integer cosine table for its two coordinates. The error in \(w\) is at most \(\sqrt2/U\). At each stage exact values have modulus at most 1. If the current maximum complex error is \(e<1\), each new error is at most \(e+(\sqrt2/U)(1+e)/2+\sqrt2/U\), including truncation of both coordinates. This is bounded by \(e+4/U\). There are at most 24 stages, giving \(96/U\). The calculation uses signed 128-bit products of values of magnitude at most \(2U\) and signed 64-bit storage.
* For \(1\le j\le2H<R/2\), the sinc numerator is read from a cosine table of twice the resolution. Machin's identity \(\pi=16\arctan(1/5)-4\arctan(1/239)\), obtained by tangent addition, and the alternating series through 28 terms give a rational approximation with checked remainder \(<U^{-2}\). As \(R\le256\) and both denominators for \(\pi\) exceed 3, the error after nearest rounding of a sinc is at most \(256/(3U)+U^{-2}+1/(2U)<90/U\). All stored sinc values have magnitude at most 1 in real units.
* For efficiency use one representative per sorted absolute triple, with a possible sign or zero. The code checks that replacing the computed DFT value by that signed value costs at most \(256/U\) for **every** label through \(2H\) in the max norm. The sinc product is unchanged by permutation and reflection. Telescoping the three factors and rounding to a multiple of \(1/P\) gives entrywise error at most
\[
 3(96+256+3\cdot90)/U+1/(2P)<1/P.
\]
  The dyadic approximation is even. The absolute numerator for \(111\) exceeds one, as used in §1. These are all differences required by two fields of cutoff \(H\).

NumPy operations here are on integer arrays. The explicit check on the threshold coefficients bounds every signed-integer intermediate by less than \(65536U\). The symmetry comparisons use integers of size at most \(2U\) per DFT entry. All scalar rational rounding of moments uses Python `fractions.Fraction`.

### 6.2 Exact products

`conv.hpp` multiplies the integer moments by integer trial columns. For inputs of cutoff \(h\) use moments through \(2h\). Choose the least power of two \(n_f>4h\). The homomorphism
\[
 g\mapsto(g_1,(g_2-g_1)/2,(g_3-g_1)/2)
 \pmod{(n_f,n_f/2,n_f/2)}
\]
has kernel \(n_f\mathbb Z^3\). For a requested output of cutoff \(h\), two input labels of cutoffs \(2h,h\) adding to that output modulo the kernel also add to it exactly, since the discrepancy in each coordinate is at most \(4h\). Thus circular convolution on this product of cyclic groups is exact where used. The smaller cube of cutoff `D` in the JSON is used when both vectors have that support.

The two prime moduli are 2013265921 and 1811939329. Trial division and the root tests are repeated on replay. For each, the computed \(n_f\)-th root has half power \(-1\) and hence exact order \(n_f\). The transforms are the usual radix-two Fourier identities in the prime field, forward decimation in frequency and inverse decimation in time, with inverse normalization by the number of points. For a shorter axis the appropriate powers of the same root are used. Bit reversal cancels between the transforms. Their convolution identity follows by summing the root powers as geometric series.

For residue multiplication by \(b\) modulo \(p\), the precomputed multiplier is \(\lfloor 2^{32} b/p\rfloor\). For \(0\le a<p\), the high word of its product with \(a\) is either \(\lfloor ab/p\rfloor\) or one less. The corrected product therefore lies in \([0,2p)\), fitting an unsigned 32-bit word, so intentional low-word arithmetic followed by one conditional subtraction is exact. In Chinese remaindering the code takes the first residue \(a\), adds \(p\) times \((b+2q-a)p^{-1}\bmod q\) for second residue \(b\) and second prime \(q\), then centers the result. Here \(2q>p\) and the product before reduction is below \(3q^2<2^{64}\).

The moment vector and each input column have checked Euclidean norms at most \(4P\) and \(4T\) respectively, \(T=2^{25}\). Every requested integer coefficient is thus at most \(16PT\) in magnitude by Cauchy–Schwarz, strictly below half the product of primes. No probabilistic check is involved.

### 6.3 Mapping the witness files to the forms

All certificate integers are little-endian. In each case `case.json` gives \(H\), a smaller cutoff `D` for coefficients of degree one, the endpoints in units of \(2^{-24}\), \(c\), and two centers `kA` and `kB` in units of \(1/8\). The `numerical` object is unused for verification. Each field is a polynomial in the shift from the corresponding center. Read the four coefficients in the order constant, x, y, z. Within each, read the 21 input columns in label order from §1 with vector components innermost. Each high-field array is component-major, then lexicographic in \((g_1,g_2,g_3)\) over the like-parity cube, including checked zeros at all low labels.

* `mag.z` is zlib-compressed signed int32. Per column there are 21 entries of \(d\) in units \(1/T\), then \(J\) in units \(8/T\), used in (9).
* `trial.z` uses the same compression and signed int32. Per column there are the high \(E,J\), in that order, both in units \(1/T\), used in (11). The low electric identity is inserted only into the constant term of \(F\).

`proof.cpp` builds polynomial matrices by exact Gram products. `Basis::wave` gives coefficients of \(8q\). `Basis::curl` takes the cross product with these coefficients, adding exponents. Its multiplier \(-1\) for the first trial forms \(C_h^*J\) in units \(1/T\), and the companion sum of component products forms \(q\cdot J\). The second trial uses multipliers \(\pm P/8\) to put the two residuals in units \(1/(PT)\). `Medium::weighted` computes \((WD)^*D\) using symmetry, with the larger cutoff on the left of each triangular product. The smaller cube is an initial segment in max-norm order. `Basis::first` implements (9), `Basis::second` implements (11). In the latter the coefficients of \(\|F\|^2,\langle F,W F\rangle,\|W F\|^2\) after collecting terms are \(b(\tau y-\eta),-b[1+\tau(1+y)],b\tau\), respectively.

Dot products have signed 128-bit accumulators. Squared column norms are checked at most \(2^{124}\) before Gram products. Even one further squared int64 fits in the remaining range while checking, and the sum of absolute products fits by Cauchy–Schwarz. Additions to field components are range-checked before storage. Matrix coefficients use `boost::multiprecision::cpp_int` and factors specified using `cpp_rational`. `Form::factor` checks divisibility by each denominator. The matrix file generated locally stores, per polynomial, a scale followed by signed numerators with common denominator \(2^{136}\) times that scale. Both polynomial matrices are checked symmetric coefficient by coefficient.

## 7. Cover of an entire zone [proved and certified]

Use the six points
\[
 O=(0,0,0),\ X=(1,0,0),\ W_0=(1,1/2,0),\
 U_0=(1,1/4,1/4),\ A_0=(1/2,1/2,1/2),\ K=(3/4,3/4,0).
\]
The two faces of (2) opposite the origin are the triangle \(XW_0U_0\) and the quadrilateral \(W_0U_0A_0K\), by setting \(x=1\) or \(x+y+z=3/2\) in (2). Split the latter along \(W_0 A_0\) and cone the three triangles to \(O\). Every ray in (2) ends on one of those faces. The three resulting closed tetrahedra are the roots of the certificate trees.

On any tetrahedron with barycentric coordinates \(\xi_i\), a matrix polynomial \(B\) of degree at most four is exactly
\[
 B(k)=\sum_{|\alpha|=4}
 \binom4\alpha \xi^\alpha B_\alpha .
\]
The weights are nonnegative and sum to one. If one real \(21\times r\) matrix \(Z\) has \(Z^* B_\alpha Z>0\) on all 35 coefficients, the form is positive on an \(r\)-dimensional complex subspace throughout that closed cell. Full column rank follows from positivity itself. The subspace can change from leaf to leaf. We check \(r=9\) for \(B_a\), \(r=12\) for \(B_b\), obtaining (6) by (9) and (11).

### Exact cover implementation [certified]

`zone.cpp` reads `tree.bin` in preorder, three trees per endpoint in the order of the `cells` array. A byte \(4i+j\) with \(0\le i<j<4\) requests splitting the edge \(ij\) at its midpoint. The children replace vertex \(i\), then \(j\), and cover the parent. A zero byte requests a leaf and is followed by \(21r\) signed int32 entries of \(Z\) in row-major order, in units of \(2^{-24}\). An incomplete tree fails the replay.

* `initial` expands each monomial as four linear factors in barycentric coordinates, padding with \(\sum_i \xi_i\). For each of \(4^4\) choices of vertices in the factors it collects the product of the four scaled values. Divide by \(8^4\) and by the count of choices giving that multi-index (the multinomial) to obtain Bernstein coefficients. The exponents in `form.hpp` enumerate triples in increasing total degree, then decreasing x and decreasing y exponent. The fourth barycentric count, for vertex 0, fills out the degree to four.
* `child` uses that \(B_\alpha\) is the value of the symmetric four-linear polar form of the homogenized polynomial on the multiset of vertices with counts \(\alpha\). This follows directly by expansion at four copies of the same barycentric vector. Replacing one vertex by an average, with multiplicity \(j\), therefore takes the convex combination with weights \(\binom ji/2^j\) over the \(j+1\) possible counts at the two old vertices. This works unchanged for lower enclosures.
* All matrices at the roots and descendants are rounded **down in Hermitian order** in units of \(2^{-38}\). When entries are divided and truncated toward zero, each entry error is \(<1\) in integer units. For a symmetric \(l\times l\) matrix the operator norm of that error is at most \(l\), by row sums. Subtracting \(lI\) gives a lower matrix. This is done at conversion and subdivision with \(l=21\), also after restricting with \(Z\) with \(l=r\).
* `check` proves positive definiteness of the reduced matrices by successive positive pivots. The remaining block is replaced by its Schur complement, truncating each outer-product quotient and subtracting \(rI\). Positivity of the resulting lower bound implies positivity before rounding. This argument inducts backwards to the initial restriction. Thus even an ill-conditioned or poorly chosen candidate \(Z\) cannot lead to a false acceptance.
* The initial conversion uses arbitrary precision. The four-factor weights fit int32, since even \(256\cdot16^4<2^{31}\). Each stored net entry has checked magnitude below \(2^{46}\), and subdivision sums use weights of total at most 16. The projection is evaluated in signed 128-bit integers with absolute pre-division bound \(21^2\,2^{46+48}<2^{103}\). After division by \(2^{48}\) and the small shift it fits int64. Successive elimination checks a \(2^{59}\) entry bound, so products, division by a positive integer, and subtraction fit int128.

The whole calculation between the supplied witnesses and the verdict is deterministic. The width display is checked by comparing \(b(2\cdot10^6-j)^2\) with \(a(2\cdot10^6+j)^2\) for integer \(0\le j<2\cdot10^6\). The strict inequalities implicit in the summary can also be checked by that comparison.

## 8. Finding the witnesses [numerical and heuristic only]

The lower branch is controlled near, but off, the W corner. The upper branch is especially sensitive near the L corner \(A_0\). These observations motivated the centers, trial supports and shape search. They are not assumptions in the proof.

`field.cpp` uses a constant-coefficient inverse on the high space to iterate the electric stationarity equation and then solves approximate first derivative equations. `mag.cpp` solves the magnetic variational problem for a displacement field by projected conjugate gradients, again including first derivatives. Both use FFTW in floating point. In search mode only, `zone.cpp` uses LAPACK to propose eigenspaces of the average Bernstein matrix and tries longest-edge bisection. `generate.sh` can repeat the search in scratch space with FFTW, BLAS and LAPACK installed. Floating-point generation need not return the identical integer witnesses on different machines. Only the exact checks are needed, and `verify.sh` works from the supplied witnesses without any floating-point solver.

## 9. Literature through 2026-12-25 [context, no dependency]

* **Rigorous existence at high frequency.** The Maxwell formalization project, [*Infinitely many complete Maxwell gaps in a continuous scalar dielectric*, Theorem 1](https://github.com/user8485720/maxwell-bethe-sommerfeld/blob/e5237ad5058d50f86a5d47388b1f510a4a686f25/paper/maxwell-gaps.tex), with the Lean statement `Maxwell.continuousDielectricCounterexample`, gives a very strong general existence result, with continuous scalar media arbitrarily close to vacuum and gaps at unbounded frequencies. This is the closest general 3D theorem I found. I did not recheck that formalization.
* **Computer-assisted comparison.** Hoang, Plum and Wieners, *A computer-assisted proof for photonic band gaps*, ZAMP 60 (2009), [KIT preprint, Theorems 1, 2 and 7, Table 1 and §6.2](https://publikationen.bibliothek.kit.edu/1000007941/246229), give a verified interval \((18.2,18.25)\) in a polarized two-dimensional problem.
* **Numerical comparisons.** Men et al., [Optics Express 22 (2014), Fig. 8 and §3.3](https://arxiv.org/pdf/1405.4350), report 1.9 as the smallest index contrast they found for Diamond2. The closest numerical design benchmark is Park, [arXiv:2612.41370v1, Fig. 2(c), supplemental §II final paragraph and Table S2](https://arxiv.org/pdf/2612.41370v1) (24 December 2026). The two-band design is diamond-like with a reported 3.1% gap at 2, and Table S2 gives about 1.80 as a **closing index** for fcc with twelve bands below. The lower contrasts in the same work at very high band numbers address a different regime. The four dominant reciprocal harmonics inspired (1).

The supplied survey helped identify these comparisons. Priority is a literature assessment. Nothing in this proof requires a claim that no earlier example exists.

## 10. Limitations [assessment]

The largest audit burden is the exact polynomial assembly, particularly the two different magnetic scalings, Fourier indexing, and the tail correction in (11). The mathematical estimates are intentionally conservative. The certificates prove the stated intervals without locating the exact band extrema. They give no optimality result for the contrast or geometry, nor do these particular voxel enclosures transfer automatically to a curved-interface design. Magnetism, losses, dispersion and finite samples are outside the model.
