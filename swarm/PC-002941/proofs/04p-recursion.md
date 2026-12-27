# 4P. Positive coefficients and a recursion through all orders

**Proved.** Under exactly the hypotheses of O1 the following algorithm identifies the two alternatives. It uses linear operations on stationary functions between successive Taylor calculations. Its order-$2r$ test is nonnegative with a direct scattering interpretation, even about a reference medium at **nonzero** contrast. This section addresses tested coefficients, in addition to the pointwise results for specified processes in Sections 4 and 4I.

## P1. The test

Work locally on the interval of O1. Use the unit-step shift $T$ on the probability space of configurations, with a step at $j$ obtained by evaluating the step at zero on $T^j\omega$. This shift need not be ergodic. Use (4O.8)–(4O.10) at the reference $v_0$. For $v=v_0+h$ first transform by those same $Q$ at the old reference. Denote the transformed transfers by $M_j(h)$, retaining the notation $\alpha_j$ for the reference diagonal. The energy argument will be shown when needed. They are bounded and analytic in a complex neighborhood of each compact subinterval for sufficiently small complex $h$, and are transfers of the form in G1 for real arguments. All bounds including for the inverses are uniform in realizations on the full-measure set of O4.

Suppose the upper right entry of the current transfer is $O(h^r)$ for a positive integer $r$, as holds for $r=1$ initially. Take
$$
          a_j=\alpha_j^2,\qquad
          b_j=\alpha_j^{-1}[h^r](M_j(h))_{12}.
$$
Write $b$ for the observation $b_0$ in this section, separately from the fixed layer width. For real energy $E$ let
$$
          (U_E f)(\omega)= a_0(E,\omega)^{-1} f(T\omega).
$$
This is unitary on the complex $L^2$ space of the law, with inner product linear in the second entry. Define the **positive measure** on energy
$$
   \mathcal L_r(dE)=
      \lim_{N\to\infty}\frac1{2N}
       \left\|\sum_{l=0}^{N-1} U_E^l b(E)\right\|_2^2\,dE .
                                                               \tag{4P.1}
$$
The limit means smooth compact tests. In particular one must retain the relative phases in the sum. We prove the following claims.

1. This limit exists. At the current order
$$
       G_\varphi(v_0+h)
            = h^{2r}\int\varphi\,d\mathcal L_r
                                +O_\varphi(|h|^{2r+1}).         \tag{4P.2}
$$
2. Wherever the measure vanishes on an open interval, a stationary bounded change, analytic in energy on smaller neighborhoods, removes this entire order in the reflected entry. It is explicitly given in P3. Thus one can repeat the calculation at the next order.
3. If the measures vanish at every order on the interval, (4O.3) follows with all its conclusions. A first nonzero measure is precisely the measure of (4O.2).

It suffices to work on successively smaller neighborhoods of any given compact subinterval, with slack for each finite computation. There is no need for a uniform bound as $r$ tends to infinity. On overlaps the coefficient (4P.2) is unique by (4O.1) and Taylor's formula.

## P2. Convergence of the phase sums

Use the same formula for $U_z$ at complex energy and take $a_j,b_j$ analytical there. By (4O.10), for bounded analytic observations $f,g$ on the local neighborhood,
$$
 \begin{split}
  |U_z^{-l} f|&\le C e^{-c l y}\quad (y=\operatorname{Im}z>0),\\
  |U_z^l f|&\le C e^{-c l |y|}\quad (y<0),\qquad l\ge0 ,
 \end{split}                                                   \tag{4P.3}
$$
with the bounds interpreted sample by sample, up to one null set. For example $U_z^{-l}f$ is $f(T^{-l}\omega)$ times the product of $a_i$ over $-l\le i<0$.

For a smooth compactly supported test $\varphi$ the integrals of $g^\sharp U_z^{\pm l} f$ at real $z=E$, with the test included, are $O_s((1+l)^{-s})$ for every $s$, uniformly in the sample. Indeed use the appropriate half-strip in (4P.3) and extend the test as
$$
        \chi(y)\sum_{m=0}^s (iy)^m\varphi^{(m)}(x)/m!
$$
where $\chi=1$ near zero and vanishes before the edge. Applying $\partial_x+i\partial_y$ leaves $O(|y|^s)$ near zero. Integration by parts against the analytic product therefore bounds the bottom integral by $C_s\int |y|^s e^{-cl |y|}\,d|y|$ over the available heights, with a possible additional exponentially small term from the cutoff. This proves the claim. The same proof allows the analytic observation $g$ to be a bounded random variable independent of energy.

By unitarity the norm square divided by $N$ in (4P.1) is the triangularly weighted sum over $|l|<N$ of $\langle b,U_E^l b\rangle$ with weights $1-|l|/N$. The estimates just given allow taking the limit after testing. This proves (4P.1), with twice the measure equal to the distribution
$$
          \sum_{l\in\mathbb Z}\langle b(E),U_E^l b(E)\rangle.   \tag{4P.4}
$$
Positivity gives local finiteness as in O3. The same proof gives the sesquilinear version with arbitrary bounded analytic $f,g$ in place of the two $b$'s.

## P3. Lifting a zero test to a bounded coordinate change

Suppose (4P.1) vanishes on the open interval under consideration. For any nonnegative test there and any bounded $g$ independent of energy, the mixed measure with $g,b$ likewise gives zero on that test. This follows by Cauchy–Schwarz in the finite sums (4P.1), integrated against the test, and convergence for $g,g$. Thus, sample by sample almost surely, as a distribution on the interval,
$$
                        \sum_{l\in\mathbb Z} U_E^l b(E)=0 .
                                                               \tag{4P.5}
$$
Indeed after testing, the sum is a bounded random variable by P2, and its inner product with every bounded $g$ is zero. Use a countable dense set of tests on compact subintervals, with the finite test derivative bounds of P2 to pass to all tests, and include all integer translates of the probability-one event.

Consider the bounded-on-substrips analytic functions
$$
 \begin{split}
      X_{\rm up}(z)&=\sum_{l\ge1} U_z^{-l} b(z),\qquad y>0,\\
      X_{\rm down}(z)&=-\sum_{l\ge0} U_z^l b(z),\qquad y<0 .
 \end{split}                                                   \tag{4P.6}
$$
They are $O(1/|y|)$ by (4P.3). Their distributional boundary difference is (4P.5). To verify termwise passage one can apply the test extension in P2 at heights shifted by a small amount into the respective half-planes, with the same summable bound. Hence the two functions glue by O3 to give a bounded analytic $X$ on each smaller neighborhood, with uniform bounds. They solve
$$
                           (U_z-1)X=b
$$
by shifting the sums, so this identity persists across the interval. In particular $X_j=X(T^j\omega)$ satisfies $X_{j+1}-a_j X_j=a_j b_j$.

Now conjugate the step by the new coordinate change
$$
         P_j=\exp h^r\begin{pmatrix}0&X_j\\X_j^\sharp&0\end{pmatrix},
       \qquad M_j^{\rm new}=P_{j+1}^{-1}M_j(h)P_j              \tag{4P.7}
$$
where the exponential acts on the entire matrix times $h^r$. For real parameters this preserves the transfer form. The order-$r$ upper entry changes from $\alpha_j b_j$ to $\alpha_j(b_j+X_j)-\alpha_j^{-1}X_{j+1}=0$. All assumptions in P1 now hold with $r+1$ on smaller neighborhoods, including the original reference diagonal. Both the construction and the test are made on the *original law*. In particular no sampling from a changed measure is involved.

## P4. Actual infinite-volume coefficient

It remains to prove (4P.2) without assuming that a real-energy expansion can be iterated to infinite length. In the current coordinates consider the solution of O2 from the original fixed input $(0,1)$. Write $R_j$ for the ratio of its upper to lower component, and use $h$ real. It is uniformly bounded on a smaller closed upper strip for small $|h|$. In fact the original ratio belongs to the closed disk by the flux sign. On the real interval all changes and inverses are bounded transfers preserving this disk, with the denominator of each resulting total coordinate change bounded away from zero on it by the transfer identity. This persists by uniform analyticity for the small complex energies. The modulus of the lower component is thus comparable to the original one at each cut. The change made to the log stretch per unit length by the two end factors is $O(1/N)$.

Using $d_j=(M_j(h))_{22}$, one has uniformly
$$
 \begin{split}
 R_{j+1}&=a_j R_j+h^r a_j b_j
                   +O(|h|\,|R_j|+|h|^{r+1}),\\
 \log|d_j+(M_j(h))_{21} R_j|
     &=\log|d_j|+\operatorname{Re}(h^r b_j^\sharp R_j)
                              +O(|h|^{r+1}|R_j|).
 \end{split}                                                   \tag{4P.8}
$$
Indeed $(M_j)_{12}/d_j=h^r a_j b_j+O(|h|^{r+1})$ and $(M_j)_{21}/d_j=h^r b_j^\sharp+O(|h|^{r+1})$ by analytic extension of the real symmetry. The log remainder uses $2r\ge r+1$ and bounded $R_j$. The reference factors in (4P.8) are at the complex energy under consideration.

Let $0<y<y_0$ and first take $y>C_*|h|$ with $C_*$ sufficiently large. Write $[\,\cdot\,]_N$ for the average over $0\le j<N$. Iterating just the reference part of the first recursion and using (4O.10) gives
$$
 \begin{split}
 [|R_j|]_N
     &\le C/(Ny)+(C/y)(|h|^r+|h|\,[|R_j|]_N),\\
 \limsup_{N\to\infty}[\,|R_j-h^r(X_{\rm up})_j|\,]_N
     &\le C |h|^{r+1}/y^2 .                                   \tag{4P.9}
 \end{split}
$$
For the first bound each source contributes a forward geometric sum of size $O(1/y)$; absorb the last term. For the second bound $h^r X_{\rm up}$ solves exactly the first two terms of the recursion. The initial mismatch has zero limiting average at fixed $y$, and the same geometric estimate on the remainder gives the stated bound. In this part $X_{\rm up}$ is always given by (4P.6), **without** assuming vanishing of (4P.1). Both bounds are deterministic and uniform, with an initial term at most $C(1+|h|^r/y)/(Ny)$ in the second estimate before taking the limit.

Consequently, on this part of the strip,
$$
 \left|\operatorname{Re}F(z,v_0+h)
   -\mathbb E\log|d_0|
   -h^{2r}\operatorname{Re}\mathbb E[b^\sharp X_{\rm up}]\right|
                       \le C |h|^{2r+1}/y^2 .                  \tag{4P.10}
$$
Use (4P.8)–(4P.9), stationarity, the endpoint comparison and the subsequence of O2. On $0<y\le C_*|h|$ the left side is at most $C(1+|h|^{2r}/y)$ by the uniform bound on $F$, nonvanishing of $d_0$ and (4P.3). All three terms on the left are harmonic. Test as in O3, taking $s\ge r+1$. The total integrated error against $|\Delta\Phi_s|$ is $O_\varphi(|h|^{2r+1})$ by these two estimates. On the real boundary
$$
       \log|d_0|=\tfrac12\log(1+|(M_0(h))_{12}|^2)
                  =\tfrac12 h^{2r}|b|^2+O(|h|^{2r+1}).
$$
The boundary value of $\operatorname{Re}\mathbb E[b^\sharp X_{\rm up}]$ is the tested real part of $\sum_{l\ge1}\langle b,U_E^{-l} b\rangle$ by P2. Add the diagonal half-term and use unitarity to obtain exactly (4P.1). This proves (4P.2).

These arguments give a positive, all-orders test of the interval at fixed law. If every test vanishes we use O3, not convergence of the successive coordinate changes. By contrast, a nonzero test concerns a window and need not give a nonzero coefficient at each frequency. For instance in a periodically shifted sample it may measure the opening of a very narrow gap.

**Numerical.** [check_dichotomy.py](../scripts/check_dichotomy.py) tests (4P.1)–(4P.10) on a seven-step family with unequal phase delays. It compares the integrated finite sums with an isolated spectral mass, tests Cauchy–Schwarz with a column of the form $(U-1)f$, and checks the two analytic inverses, the averaged ratio error, and the predicted integrated gap area at reflection orders 1, 2 and 3. The numerical band shifts at order 3 greatly exceed the gap widths. See [output](../data/check_dichotomy.txt). This auxiliary family checks the estimates for the varying angles. The physical periodic samples of Section 4F test the fourth-order area for point and layer transfers.
