# 39. Strictness of the fourth-order bulk test

**Proved.** We show that vanishing of the measure in (38.6) around the free energy for a positive-measure set of incident momenta forces a uniformly discrete frequency support for $V$. The proof needs all input polarizations to vanish before making that inference, and uses only transverse inputs in Maxwell. No correlation closure is used.

## 39.1 What the zero test says

Suppose there is a set of positive Lebesgue measure of $0<|p|<K/2$ on which (38.6) is zero on some open interval about $|p|^2$. By countably many choices of smaller rational windows and margins we may take the same window $U$ for that set, with a fixed positive distance from $|p|^2$ to its ends, its closure inside the range in Section 38 for all these momenta, and
$$
              0<c\le |p|\le p_0<K/2 .
$$
The tests in (38.6) are measurable in $p$ by the multiplier formula and the Riemann sums of Section 38.3. Work in a small punctured output ball $\mathcal O=\{q:0<|q|<\delta\}$, decreasing $\delta$ when necessary. Then $|q+p|^2\in U$ there at the selected momenta. The variable $h$ below denotes an input translation frequency, $|h|\ge K$.

Use the linear map from scalar kernels to stationary vectors
$$
   \mathcal T(F)
     =\int_{q\in\mathcal O}\Pi(dq)\, V
                    \int_{|h|\ge K} F(q,h)\Pi(dh)V ,
                                                               \tag{39.1}
$$
with inner $V$ the vector and outer $V$ multiplication. One can use it entrywise for matrices. This notation requires some care as the two projections are separated by a multiplication. For $F=a(q)b(h)$ it means
$\mathbf1_{\mathcal O}(D)a(D)V b(D)V$. Extend it by sums with $\sum\|a\|_\infty\|b\|_\infty<\infty$. For the smooth kernels used here the definition is intrinsic. Indeed partition the $q$ ball into small pieces, using piecewise sampled values of $F$ with the output projections. For a product continuous in $q$ the limit is clear and the bound on every such sum is at most $\|a\|_\infty\|b\|_\infty\|V\|_\infty\|V\|_2$. This passes to the series just described for continuous $q$ factors. In particular, after a smooth cutoff equal to one on the ball and Fourier expansion in $q$ on a surrounding cube,
$$
       \|\mathcal T(F)\|_2\le C_\delta
          \max_{|\alpha|\le d+2}\sup_{q,h}|\partial_q^\alpha F(q,h)| .
                                                               \tag{39.2}
$$
Here derivatives may be taken on $|q|\le 2\delta$. Use integration by parts in a maximal frequency coordinate to sum the absolute suprema of the coefficients in $h$. One may multiply an output by any bounded measurable function of $D$, costing just its supremum on $\mathcal O$; for continuous factors this is the same as including the corresponding factor in $F$.

At $q\ne0$ the final $Q$ in (38.6) just removes no components, and $I$ in $Q I$ can be replaced by $V$ here because the term with constant multiplier has no low frequencies. The scalar spectral projection in (38.6) at translation frequency $q$ evaluates $E=|p+q|^2$. The Maxwell spectral projection there for positive energy uses this same value and projects onto $(p+q)^\perp$. Thus by (38.6), for the selected momenta, in the scalar case
$$
      \mathcal T\left(\frac{1}{|p+h|^2-|p+q|^2}\right)=0.     \tag{39.3}
$$
For Maxwell put $r=p+q$ and write $J$ for a real elementary skew matrix with one off-diagonal pair $1,-1$. Use input $Jp$ and take scalar product of the result with $Jr$ in the output fibers. Multiply by $|r|^2$. The symbol of the high inverse at $E=|r|^2$ is
$$
     \frac{1-(p+h)(p+h)^T/|r|^2}{|p+h|^2-|r|^2}
$$
where $1$ is the identity. Thus
$$
    \mathcal T\left(\frac{(Jr)^T(|r|^2 1-(p+h)(p+h)^T)Jp}
                                {|p+h|^2-|r|^2}\right)=0 .    \tag{39.4}
$$
To justify the evaluation at the varying energy use the Riemann construction of Section 38.3, or Taylor series in $E$ on smaller energy windows. The high inverse and its expansions are uniformly bounded in $h$ there. The resulting sums have continuous factors in $q$ and summable supremum products as above, which proves these identities. Positivity of the matrix measure is used to go from zero trace to vanishing for every input. In particular the longitudinal high response has not been discarded.

Equations (39.3) or (39.4) hold for **all** $p$ near zero. Indeed the kernels have bounded analytic extensions locally in $p$ over a real ball strictly larger than $|p|\le p_0$, including in the norm in (39.2), since $|p+h|>|p+q|$ with a uniform margin there. The same applies to the resulting vectors. A scalar real analytic function zero on a positive-measure subset vanishes on the connected ball: use a box on which the zeros have positive measure, successively applying the one-variable identity by Fubini and induction, then analytic continuation. Test against vectors to get the assertion for (39.1).

We can therefore treat $r$ as free near zero by substituting $p=r-q$. For precision, all the $p$ Taylor coefficients at zero have zero image under $\mathcal T$. They may be multiplied by powers of $q$ without changing that. Substitute $r-q$ in that series and sum using (39.2), with both $|r|,\delta$ small relative to its common radius of convergence. The denominator becomes $|k|^2+2 r\cdot k$ with $k=h-q$ in this section. Put
$$
                   s=k/|k|^2,\qquad |s|\le (K-2\delta)^{-1}
$$
also on the enlarged $q$ ball. In the scalar case (39.3) is now
$$
                 \mathcal T\big(|s|^2/(1+2r\cdot s)\big)=0 .
$$
Taylor coefficients in $r$ give $\mathcal T(|s|^2 s^\alpha)=0$ for every multi-index $\alpha$. The vector proof of the corresponding result occupies the next subsection.

## 39.2 Recovering moments with transverse input and output

Sum (39.4) over $a<b$ for the elementary rotations on the $ab$ planes. The numerator becomes
$$
 (d-1)|r|^2(r\cdot p)-(r\cdot p)|r+k|^2
                     +(r\cdot(r+k))(p\cdot(r+k))
$$
by expanding the skew products. Take $r=t n$ with $|n|=1$, and use
$z=n\cdot k$, $w=n\cdot q$, $u=|k|^2$, $Q'=k\cdot q$.
Apart from the polynomial $-r\cdot p$ the quotient equals
$$
 \frac{ (d-1)t^4+(2z-(d-1)w)t^3+(z^2-zw-Q')t^2-zQ't}
                  {u+2tz}.
$$
For $m\ge2$ take the coefficient of $t^{m+2}$ divided by $(-2)^{m-2}$. Write $\omega=s/|s|$, $x=n\cdot\omega$. The conclusion is that $\mathcal T$ annihilates
$$
 \begin{split}
 |s|^m\big((d-1)x^{m-2}-4x^m+4x^{m+2}\big)
  &+ |s|^{m+1}(n\cdot q)
                        \big(2(d-1)x^{m-1}-4x^{m+1}\big)\\
  &+ |s|^{m+1}(\omega\cdot q)
                        \big(-4x^m+8x^{m+2}\big).
 \end{split}                                                   \tag{39.5}
$$
Smallness of $q$ alone is insufficient to drop the last two terms. We show that they allow an exact iteration.

Use real spherical harmonics $Y_L$, restrictions of homogeneous harmonic polynomials of degree $L$, with the normalized sphere probability measure $\sigma$. Then
$$
 \int x^a Y_L(n)\,d\sigma(n)= C_{a,L}Y_L(\omega),\quad
 C_{a,L}=\frac{a!}
 {2^{(a-L)/2}((a-L)/2)!\,d(d+2)\cdots(d+a+L-2)}
                                                               \tag{39.6}
$$
if $a\ge L$ of the same parity, and zero otherwise (empty product one). To verify use a standard normal vector $X$ and the homogeneous extension $H_L$. Completing the square gives
$\mathbb E e^{tX\cdot\omega}H_L(X)=e^{t^2/2} H_L(t\omega)$
because the average of a harmonic polynomial under a radial Gaussian about any point is its center value. The latter follows by the sphere mean-value identity, or expanding the Gaussian moments to get powers of the Laplacian. Compare coefficients and use the radial moment of degree $a+L$, obtained by integration by parts. The same argument implies orthogonality of distinct degrees since powers of linear forms span the homogeneous polynomials by expansion in their coefficients.

Multiplying $Y_L$ by one coordinate decomposes into degrees $L-1,L+1$, each of norm at most the original $L^2(d\sigma)$ norm. Indeed subtract $|x'|^2\partial_i H_L/(2L+d-2)$ from $x'_i H_L(x')$ to get a harmonic polynomial in $x'$, when $L\ge1$, by applying the Laplacian. For constants just use degree one. This also proves by induction that restrictions of homogeneous polynomials of degree $m$ are spanned by degrees $\le m$ of like parity.

For $0\le L\le m+2$, $L\equiv m\bmod 2$, put
$$
       \alpha_{m,L}=(d-1)C_{m-2,L}-4C_{m,L}+4C_{m+2,L}.
$$
Uniformly in these $L$ for sufficiently large $m$,
$$
   \alpha_{m,L}\ge \tfrac12 C_{m+2,L}>0,\qquad
   C_{m,L},\ C_{m+2,L},\ C_{m-1,L\pm1},\ C_{m+1,L\pm1}
                              \le C_d\,\alpha_{m,L}.           \tag{39.7}
$$
Omit negative degrees. In fact for $a=m+2$ the ratio $C_{a-2,L}/C_{a,L}$ equals $(a-L)(a+L+d-2)/(a(a-1))=1-(L/a)^2+O(1/a)$. The ratio for $a-4$ versus $a$ is $(1-(L/a)^2)^2+O(1/a)$ by using it twice, with the zero cases $L=a,a-2$ immediate. Thus the ratio for $\alpha$ tends uniformly to $(d-1)(1-t^2)^2+4t^2$ evaluated at $t=L/a$, at least one. The neighboring ratios $C_{a-1,L+1}/C_{a,L}$ and $C_{a-1,L-1}/C_{a,L}$ are $(a-L)/a$ and $(a+L+d-2)/a$ by (39.6). Using the two-step decrease as well proves the rest.

Let $M_m$ be the supremum of $\|\mathcal T(|s|^m Y_L(\omega))\|_2$ over the indicated degrees and unit harmonics. Integrate (39.5) against any such harmonic in $n$. The first row of powers without $q$ gives $\alpha_{m,L}$ times the desired vector. In the term with $n\cdot q$, decompose $n_iY_L(n)$ before using (39.6). In the term with $\omega\cdot q$, use (39.6) first, then decompose $\omega_iY_L(\omega)$. All resulting degrees are admitted at $m+1$. Since multiplying the output by $q_i$ costs at most $\delta$, (39.7) proves
$$
                         M_m\le C_d'\delta M_{m+1}             \tag{39.8}
$$
for all sufficiently large $m$, with constant independent of $\delta$.

For clarity $M_m\le C_{\delta,K} B_K^m$ with $B_K$ independent of small $\delta$. One can see this directly from (39.2). Unit harmonics of degree $L$ have derivatives through any fixed order bounded on the sphere by $C_d^{L+1}$ times a polynomial in $L$ (with a fixed-order constant). For example their homogeneous extensions have $L^2$ norm on the ball of radius two bounded by $C_d 2^L$ by radial integration. Convolution with a fixed smooth radial probability bump of radius $1/4$ leaves them unchanged, giving derivative bounds near the unit sphere by Cauchy–Schwarz. In differentiating $|s|^m=|k|^{-m}$ and $\omega=k/|k|$ use $|k|\ge K/2$. This gives the exponential bound, absorbing the fixed polynomial by enlarging $B_K$. Choose $\delta$ so small that $C_d'\delta B_K<1$. Iterating (39.8) now gives $M_m=0$ for all large $m$. Thus, taking a sufficiently large integer $m_0$, the vector argument proves
$$
                  \mathcal T(|s|^{2m_0} s^\alpha)=0
                    \quad\text{for every multi-index }\alpha . \tag{39.9}
$$
Use the decomposition of homogeneous polynomials just proved. This is the same conclusion needed as in the scalar argument.

## 39.3 The pair spectrum and the contradiction

In both cases
$$
      \mathbf1_{\mathcal O}(D)\big[V f(D)V\big]=0
                           \qquad(f\in C_c^\infty(\mathbb R^d)).
                                                               \tag{39.10}
$$
Indeed $h=q+s/|s|^2$. On the relevant bounded set of $(q,s)$ the function $|s|^{-2m_0}f(q+s/|s|^2)$ extends smoothly by zero at $s=0$, by compact support. It can be approximated with derivatives through order $d+2$ by polynomials on a slightly enlarged compact box. To verify, smoothly cut off on a still larger box and periodize, truncate the rapidly converging Fourier series with derivatives, then use Taylor polynomials of the finitely many exponentials. Composition with $s=(h-q)/|h-q|^2$ preserves this approximation in the norm of (39.2), using $|h-q|\ge K/2$. Apply (39.9) and multiplication by powers of $q$ to obtain (39.10). The scalar case uses $m_0=1$.

Replace $f(h)$ by $e^{i x\cdot h}f(h)$ in (39.10) and pass to smooth cutoffs $f\to1$ bounded in supremum, by $L^2$ convergence and bounded $V$. Thus $V\,T_x V$ has no frequencies in $\mathcal O$ for every $x$. Translate this product by any $y$ and take integrals with Schwartz kernels. It follows that the product of **any** two smoothly frequency-filtered $V$'s, also with one conjugated, has no such frequencies. For example the integrals converge absolutely in the Hilbert norm by boundedness and translation continuity. We use here that $V$ is real.

Suppose two distinct support points were at distance less than $\delta$. In a common open ball of diameter less than $\delta$, take two smooth cutoffs with disjoint compact supports about the points, giving nonzero vectors $Z_1,Z_2$ on filtering $V$. They are bounded because the convolution kernels are integrable. By the product support rule of Section 38.2 all $\overline{Z_i} Z_j$ have frequencies in $|q|<\delta$. The preceding conclusion leaves only zero. Hence these products are **constants** by ergodicity. Their diagonal entries are strictly positive since they have positive means, while their off-diagonal entries vanish since the disjoint supports give orthogonality. This contradicts $|\overline{Z_1}Z_2|^2=|Z_1|^2|Z_2|^2$. Thus the spectral support is uniformly discrete, proving the strictness claim.

Conversely if that support has minimum spacing $\delta>0$, all products of two translated copies of $V$ have zero spectrum in $0<|q|<\delta$. Indeed first use finitely many spectral atoms in one factor. Each projected vector is bounded by isolating its frequency with a smooth cutoff, and multiplying by the other factor gives only sums of the corresponding frequencies. This can be seen by another finite spectral approximation of that factor. Reality gives a symmetric spectrum. Pass to the limit in the first factor by the boundedness of the second. The same proof applies directly to $V f(D)V$ with any bounded multiplier in the second factor. Therefore the projected source in (38.6) has no such nonzero low frequencies. The constant transverse component is removed by $Q$, and the longitudinal constant, if any, has zero free energy. For $|p|+\sqrt E<\min(K,\delta)$ the fourth-order test vanishes. This finishes the proof of Section 38.1.

**Numerical.** [check_bulk_order.py](../scripts/check_bulk_order.py) tests contraction (39.4), coefficient (39.5), spherical integrations and the uniform ratio estimates, and recovers weights on an eight-frequency model by finitely many probes. See [output](../data/check_bulk_order.txt). The angular calculation uses real variables only. Its conclusion needs the full analytic family of incident momenta, independently of the conditioning of a particular finite reconstruction.
