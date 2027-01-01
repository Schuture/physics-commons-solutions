# A succession of two-path nulls changes the tolerance law

**Proved.** The order in which stray power enters the optical network matters. Here is a design in which a polynomial power tolerance at each two-path stage can suffice even though a broad leak directly into the final output must be exponentially smaller. The nulling operation itself has precedents in interferometry. The claims here concern the statistical effect of the **location and correlations of the errors**, achievability for an arbitrary image and a converse even if all transmitted paths could be measured jointly.

## 1. Device and result

Use the pupil, sky, jitter, loss and target of [THEORY.md](THEORY.md). Choose
$$
 k=\lceil m/2\rceil,\quad l=\lfloor m/2\rfloor,\quad
 R=\left\lfloor\frac{D m}{\log(m/\Delta)}\right\rfloor,\quad
 K=k+R,\quad h=\frac{1}{4\sqrt d\,K},\quad q=h\Delta .
$$
$D$ is a sufficiently large fixed constant specified by the bias bound below. For all large $m$, $k\le K\le m$, uniformly, and $q\asymp a=\Delta/m$.

On each axis prepare a path label of $K$ bits. These are paths of **one** photon. No copies are made. Given a displacement $x$, we want $K$ factors per axis with path amplitudes $2^{-1/2}(e^{-ih x_j},e^{ih x_j})$. This is possible with the given flat pupil and known loss.

1. For an index $n=(n_1,\ldots,n_d)\in\{0,\ldots,K\}^d$ take the box of side $h$ centered at $h(2n-K\mathbf 1)$. These boxes are disjoint and inside the pupil. Shift each box to a common local coordinate, keeping its index as a path label. An incident plane wave has uniform power $h^d/|B|$ in each. Apply a field transmission $\sqrt{p_n/p_{\max}}$, where $p_n=\prod_j 2^{-K}\binom K{n_j}$ and $p_{\max}=\max_n p_n$. Block the rest. The transmitted fraction
   $$
   A=\frac{h^d}{|B|p_{\max}}\ge h^d/|B|
   $$
   is independent of the point. All other photons are charged as losses. Under transmission the common intra-box field factors out and is bucketed or traced out. It is **not** a second observation.
2. For each axis, split label $n_j$ into the normalized uniform sum of strings with $n_j$ plus signs. Distinct labels have disjoint paths, so this is an isometry. The phase from the box center is exactly the product of the indicated path phases. A balanced sum/difference and a known phase on the difference yield the real two-port state
   $$
   v_j(x)=(\cos(hx_j),\sin(hx_j)).
   $$
3. **Local error.** Independently on each factor erase phase contrast with strength specified by $0\le c\le1/4$. The precise state of that factor is
   $$
   \omega_j(x)=(1-c)|v_j(x)\rangle\langle v_j(x)|
                 +c\,|v_j^\perp(x)\rangle\langle v_j^\perp(x)|,
        \quad v^\perp=(-v_2,v_1).
   $$
   A random phase difference of symmetric law before the sum/difference, of mean phasor $1-2c$, gives exactly this state. Equivalently use a random sign rotation $\pm\theta$ of the real two ports with $\sin^2\theta=c$. Thus the leakage power at a null is $c$. The realization for a particular factor is common across its spectator paths. This assumption distinguishes phase noise of a whole two-path combiner from arbitrary errors in the preparation.
4. Conditional on $x$, the state available after these errors is $\Omega(x)=\bigotimes_{j=1}^d\omega_j(x)^{\otimes K}$. Average over the *same* displacement $x$ in all factors, distributed as in (1) of THEORY. Optionally with probability $f\le1/4$ replace the transmitted path state by the maximally mixed state in dimension $2^{dK}$. This represents a broad bypass of all the nulls. Other common-path imperfections can have other effects.

**Theorem 4.** Among all measurements of these outputs including arbitrary joint measurements,
$$
 \boxed{\displaystyle \eta n_{\rm cascade}
       \doteq a^{-2m}\left[F+c^l+f\right].}                       \tag{N1}
$$
Here $F$ is the same as in (2) of THEORY. The polynomial loss $1/A$ is included within $\doteq$. With the classical ports and clocks of [DETECTION.md](DETECTION.md) add $d_{\rm eff}$ to the bracket for the corresponding one-photon optimum. In those models, $A$ is an additional loss: one can first substitute $\eta A$ for $\eta$ in (D1). **In H one must use $(1-\eta A)d_0/(\eta A)$ for the actual effective dark term**, since a blocked photon makes a dark-only gate possible. In P the difference from $d_0/\eta$ is at most polynomial. The ideal optical assertion concerns the specified traced, noisy path output. It does not constrain a device allowed to tap the pupil before these operations, nor does it cost a model of loss in individual optical components beyond the stated losses.

For pure input without bypass, the crossover occurs at $c\sim(\Delta/m)^2$ up to constants inside the power. At $c=(\Delta/m)^{2\alpha}$ with fixed $\alpha\ge0$ (or a fixed factor times this expression in range), the quantum coefficient of $m\log(m/\Delta)$ is $2-\min(\alpha,1)$. For the same leading exponent as ideal it suffices to suppress *per-stage* power on an inverse-square scale. By (S1), direct broad contamination of power $f$ instead crosses at $(\Delta/m)^{2l}$. In general the optical noise terms in (N1) are compared by taking the largest. Small fixed leakage at every step eventually gives the camera exponent even for this design.

## 2. Attainment with sequential two-path optics

At each setting one may require specified outcomes on a prefix of the factors and ignore the rest. In one dimension the full $2^K$ expansion can be avoided. With $b$ bits remaining in the symmetric string representation extract a bit via
$$
 |n\rangle_b\longmapsto
  \sqrt{n/b}\,|+\rangle|n-1\rangle_{b-1}
  +\sqrt{1-n/b}\,|-\rangle|n\rangle_{b-1},
$$
omitting zero terms. This isometry follows by counting strings. It is a splitter per label and a permutation. The extracted pair is interfered identically for every spectator label, with the specified random phase. Retain only a specified outcome when testing a product event. A rejected branch can go to the complement. Thus a sequence of $O(K^2)$ two-port elements suffices per setting in 1D when there is no separate requirement to carry a physical maximally mixed bypass state. In 2D take tensor labels and retain at most two extracted bits for one joint test below, still polynomial in $K$. A maximally mixed bypass gives the same probabilities as replacing a test result by its known uniform-path probability. The upper bound needs only this contamination law for the tested events. The full release in §1 is used to give more power in the converse.

### Basic events

Write $z_j=\sin^2(hx_j)$, $y_j=\sin(hx_j)\cos(hx_j)$ and $r=1-2c\ge1/2$. At one factor the dark probability is $P_j=c+r z_j$ and the off-diagonal entry is $r y_j$.

* Products of dark events give powers of $P_j$. Expand each $z_j^b=r^{-b}(P_j-c)^b$ to access the centered power.
* For a single remaining $y_j$ take the difference of probabilities of the plus and minus equal superpositions of bright and dark, divided by $2r$.
* For two remaining $y$'s on different axes use the difference for $(|10\rangle\pm|01\rangle)/\sqrt2$, divided by $2r^2$. Both signs together have probability at most $P_1+P_2$. This interference is important when the support shrinks arbitrarily fast.

Use disjoint factors within each product and multiply event probabilities conditional on $x$. A product with a specified final sign is **one** event. All its requirements are on the same photon. Coefficients of equal events can first be collected. The available powers and final signs give polynomially many different tests.

### Uniform approximation of the desired moments

For a single coordinate of degree $s=2p+\delta$, $\delta=0,1$, put
$$
 G_s(z)=\left(\frac{\arcsin\sqrt z}{\sqrt z}\right)^s(1-z)^{-\delta/2}.
$$
Use the continuous value at zero. At $x_j=\Delta u_j$,
$$
 u_j^s=q^{-s} z_j^p y_j^\delta G_s(z_j).
$$
The power series of $G_s$ has nonnegative coefficients by integrating the binomial series and multiplying, with sum weighted by $(1/2)^i$ bounded by $2^{s+1}$. Retaining terms through $R$ gives pointwise error at most $2^{s+1}(2q^2)^{R+1}$, because $|z^p y^\delta|\le q^s$ and $z\le q^2$. Use the product of these approximations in the $d$ coordinates. The largest required number of factors on an axis is $p+\delta+R\le K$. If the target coefficient conversion and vector norm together cost at most $e^{C_0 m}$ by THEORY §2, choose $D>C_0+10$. For large $m$, $2q^2\le a$, and $(R+1)\log(1/a)>D m$. The total bias in all coordinates is then $o(1)$. This avoids a fixed-order approximation error multiplied by a growing conversion matrix.

### Accounting for Gaussian jitter

For the truncated trigonometric polynomial $T(x)$ just built for a monomial, use
$$
 T^\sharp(x)=\mathbb E_{Z'}\,T(x+i Z'),\qquad Z'\sim N(0,\sigma^2 I_d)
$$
with a fresh mathematical integration variable. No complex displacements are used in the lab. On a Fourier component the factor is $\exp(+\sigma^2|\xi|^2/2)$, so $\mathbb E_Z T^\sharp(\Delta u+Z)=T(\Delta u)$ exactly. To see that the corrected polynomial uses the same factors at controlled cost, use the identities (one coordinate, $v=hZ'_j$)
$$
 \begin{split}
 z(x+i Z'_j)&=z\cosh(2v)-\sinh^2(v)+i y\sinh(2v),\\
 y(x+i Z'_j)&=y\cosh(2v)+\tfrac i2(1-2z)\sinh(2v),\qquad
 y^2=z(1-z).
 \end{split}                                                     \tag{N2}
$$
Drop all odd terms in $v$ before reducing powers of $y$. From $z^b y^\delta$ this leaves only $z^u y^\delta$, $0\le u\le b$. Every drop by $b-u$ costs at least $2(b-u)$ powers of $|v|$. One direct verification assigns weights $2,1,1$ to $z,y,v$. Each substitution in (N2) has minimum weight at least that of its input, as does the relation for $y^2$. The ordinary degree in $z,y$ cannot increase, and parity in $y$ is preserved after averaging. Since $|\sinh(2v)|\le2|v|e^{2|v|}$, the coefficient after averaging is bounded by
$$
 e^{Cm}(\sigma/\sqrt m)^{2(b-u)} .
$$
Indeed expand before the Gaussian integral. The number and coefficient sums of terms are at most $e^{Cm}$, with at most $C m$ powers of $|v|$ and exponential factor at most $e^{C m |v|}$. Use Cauchy–Schwarz, $h\asymp1/m$, the Gaussian moment bound through $O(m)$, and $\mathbb E e^{C m |v|}\le C'$ for fixed constants. This proves the drop bound uniformly including $\sigma=0$. In two dimensions multiply the bounds by independence.

### Event variance and one budget

Take any signal or sky component with
$$
 B'=\max(w,\sqrt c)\quad\text{or}\quad
 B'=\max(w,\sqrt c,b_i),
$$
respectively. For a product requiring $v_0$ dark clicks and possibly one signed test, set $e=1$ for a two-axis final interference and $e=0$ otherwise. The root probability of each signed event is bounded by
$$
 e^{Cm}(B')^{\min(v_0+e,l)}.                                     \tag{N3}
$$
Indeed, $P_j\le c+h^2|x|^2$, and for two-axis interference also use $P_1+P_2$. Drop excess requirements in the bound, cap probabilities by one and take moments through $2l\le m$. This argument includes the trivial upper bound when $b_i=1$.

For a monomial of total degree $j$ write the retained trigonometric power per axis as $z^{b_j'} y^\delta$ (with separate exponents on each axis), with sum of the $z$ exponents at least the sum of the original $p$'s. After (N2) and expanding the centered powers, every discarded $z$ contributes at least $(B')^2$ as an upper-bound factor, up to $e^{Cm}$ coefficients, by the drop bound or a factor $c$. The exponent from (N3) plus these contributions is at least $\lfloor j/2\rfloor$, since the sum of the original $p$'s plus $e$ is exactly that number. Thus the absolute linear combination of **root** event probabilities, weighted by the moduli of the actual reconstruction coefficients, is at most
$$
 e^{Cm}a^{-j}(B')^{\lfloor j/2\rfloor}\le e^{Cm} a^{-m}(B')^l .
$$
Here $q^{-j}\le e^{Cm}a^{-j}$, and the Taylor coefficients of all retained terms cost at most $e^{Cm}$ by the half-radius bound. The sum of absolute weights without probabilities is at most $e^{Cm}a^{-m}$. For $f$ use this last bound directly. Subtract known background and bypass means, divide by their remaining signal fractions and by transmission, and apply the target conversion. Allocating equal numbers to the polynomially many events proves (N1) from above. For dark counts use the binary-event argument of DETECTION. This also proves (K3) of [CALIBRATION.md](CALIBRATION.md) for the event family, up to replacing the first approximation error there by the exponentially small, already summable truncation bias above. The interpolation argument (K5) holds for **any** effect pulled back through the optics. Consequently the same point-reference calibration suffices when the event responses, including offsets, are unknown but stationary, within the stated model. The factor $A$ may be included in the gains as above.

## 3. Why even joint measurements cannot do better here

The $F$ term follows by data processing from Theorem 1. The extra $f$ term follows from (8)–(9) there because the transmitted negative state dominates $f\,2^{-dK}I$ and the contrast has trace norm at most $e^{Cm}a^m$: pull back to the pupil before the filter and divide by $A$ for conditional transmission. Factor half the contrast through the square root of this lower bound. The dark and loss terms follow as in DETECTION using the same trace estimate. We prove the local term $c^l$ without a parity loss. It suffices to retain the signal with no bypass and no sky, since both can be added by random replacement. Assume $c\ge w^2$, as otherwise the term is dominated.

Use the 1D testing pair of THEORY §3 along the first coordinate. For the disk take this pair on the diameter $u_2=0$. These measures are allowed as limits of densities. The target separation there is at least one, since the normalized disk polynomial $U_m(u_1)$ of [REGISTRATION.md](REGISTRATION.md) has leading coefficient $2^m$ and $\int U_m T_m\,d\nu=1$ for the arcsine law. The second-axis state factors out by independence of the two Gaussian coordinates. To justify the limit, shrink the measures slightly into the disk and smooth in a smaller ball. For fixed $m,\Delta,n$ the targets and the finite-dimensional output states converge by continuity, hence so do trace distances of tensor powers. The strict testing margin persists for densities.

For the first axis restrict the jitter to $|Z|\le\sigma$ (all mass when $\sigma=0$). It has probability bounded below. There $|\sin(hx)|\le C w\le C\sqrt c$. The qubit $\omega(x)$ dominates $c_1\operatorname{diag}(1,c)$ with a fixed $c_1>0$. Indeed after scaling by $\operatorname{diag}(1,c^{-1/2})$ on both sides its trace is bounded and its determinant is $1-c\ge3/4$. Tensor the bound and average. The negative output therefore dominates $e^{-Cm}\Gamma$ where $\Gamma$ is diagonal on strings $I$ with entries $c^{|I|}$, $|I|$ the number of dark bits.

Let $D'$ be the output contrast on this axis. It has trace norm at most $e^{Cm}a^m$ as above. Split it as $H+H^*$ toward the smaller Hamming weight, equally at ties. For even $m$, the smaller weight is at most $K=l+R$. For odd $m$ the input contrast is odd under reflection and the jitter law symmetric. The qubit off-diagonal entries are odd in $x$ and the diagonals even. Consequently $(D')_{IJ}=0$ for $|I|+|J|$ even. The smaller weight is then at most $K-1=l+R$. In both cases,
$$
 \|\Gamma^{-1/2}H\|_{\rm HS}
   \le c^{-(l+R)/2}\|D'\|_{\rm HS}
   \le e^{Cm}a^m c^{-l/2},
$$
using $c\ge a^2$ and $R\log(1/a)\le D m$. As in (8)–(9) of THEORY this proves the missing lower bound. Loss of the blocked intra-box information is part of the specified experiment, and every blocked photon counts in the budget.

## 4. A failure of the independent-stage model

Replace the independent errors by a single unreported event of probability $f$: randomize all path labels uniformly by a product of independently chosen Pauli matrices on that event, and leave them undisturbed otherwise. The average on the event is exactly maximally mixed, by averaging first the signs then the bit flips. Each stage in isolation has dark power $f/2$ at zero, the same as the local model with $c=f/2$. The full experiment has the $f$ floor of (N1) with $c=0$, rather than $(f/2)^l$. This constructs two physical error laws with identical single-stage null depths and generally different leading exponents. For example at $f=2(\Delta/m)^2$ and ideal input the coefficients are 2 and 1 respectively. A **joint** dark-port calibration is therefore needed.
