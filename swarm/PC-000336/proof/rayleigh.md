# A lower bound on confinement at the Rayleigh scale up to logarithms

**Theorem X (proved).** Use the lossless, three-dimensional, full Maxwell operator [(1)](localization.md) in physical coordinates with unit permeability. Consider **one fixed unmodulated packing**. Thin a homogeneous Poisson process of intensity 8 by discarding each center with any other proposal within $1/4$. Use balls of radius $1/8$ and let $b$ be their union indicator. Put
$$
 e=1+\delta b,\qquad 0<\delta\le M-1,\quad 1<M<\infty,\qquad
 N_0=2+\delta^{-1}+f+f^{-1},\qquad
 \rho=\delta^2 f^3(1+\log N_0)^2.                                     \tag{X1}
$$
Length is in units in which the dependence range is at most one. Frequency is in cycles in inverse length, time in the corresponding vacuum transit times. Take $f>0$. Constants may depend on $M$. The law of the packing is isotropic, stationary, of finite range and independent of $f,\delta$. It has no periodic template, even in high-order correlations. The spectrum contains the whole positive axis almost surely, simultaneously in $\delta$, by the empty-cube argument of [Z](low-fields.md).

There are deterministic $C<\infty$, $\rho_0>0$ such that almost surely the following holds simultaneously as soon as $N_0$ is sufficiently large (random threshold) and $\rho\le\rho_0$. For all $|x|\le N_0^6$, all $r\ge f^{-1}$, all $\rho\le h\le 1/2$ and every unit field $\Psi$ in the spectral subspace at $[f(1-h),f(1+h)]$,
$$
 \|1_{B_r(x)}\Psi\|_W
       \ \le\ C\min\big\{(rfh)^{1/4},\ [rfh(1+|\log h|)]^{1/2}\big\}.   \tag{X2}
$$
Here $B_r(x)$ is a Euclidean ball. In particular at least a constant times
$$
                 \frac{1}{\delta^2 f^4(1+\log N_0)^2}                  \tag{X3}
$$
is needed for the radius about such a center to contain half the energy of **any** eigenfield at $f$. This includes the low-frequency limit at any fixed finite contrast, and weak disorder at any fixed positive frequency. There is a time-domain consequence. For each fixed open interval $I\Subset(0,\infty)$ there are constants $C_I,b_I>0$ such that, with the same quantifiers (allowing a smaller $\rho_0$ and larger threshold), for $v$ in the spectral subspace at $fI$,
$$
 \frac1t\int_{-t}^t \|1_{B_r(0)} e^{2\pi i s T}v\|_W^2\,ds
 \ \le\ C_I\sqrt{r/t}\,\|v\|_W^2,
 \qquad C_I/f\le t\le b_I/(f\rho),\qquad r\ge C_I/f .                \tag{X4}
$$
Thus on these time scales there is escape from any sufficiently small constant fraction of the distance $t$, in time average. The result is uniform in preparation within the band. Section 6 gives the lower bound on (7), including actual excitation by compact sources. In particular for the exponent 60 it gives
$$
                 M_{60}(fI)\ \gtrsim_I\ \min(1,f^3)(f\rho)^{-60} .             \tag{X5}
$$
We shrink $\rho_0$ as needed. These are lower bounds on the concentration radius and on transport over a specified time range. They are compatible with pure point spectrum and even exponential localization with sufficiently large cores. The power of $f$ in (X3) motivates the name in the title. No scattering length or diffusion constant is assumed or identified.

More generally the proof works for $0\le b\le1$ obtained by a measurable local rule from a homogeneous independently marked Poisson process with standard Borel marks, using only the input within $1/2$ of each point. Require translation covariance and signed-permutation symmetry in law, including when the rule is applied on large cubic tori to the periodic extension of the input there. Equivariance of the rule under the symmetries suffices. Occupation by empty cubes is specific to the example. The main independence input beyond finite range is resampling of local **independent underlying data**.

## 1. A regular high-frequency inverse on a torus

All bounds below hold with constants independent of $f,\delta$ and of the side $L$ of a cubic torus, for $L f$ sufficiently large. We take $L$ integer and large. Use periodic material from this torus's Poisson data. First work at one frequency and contrast. Write $B=\delta b$ as a multiplication operator, $k\in L^{-1}\mathbb Z^3$ for Fourier variables in cycles, and $P(k)$ for projection on $k$, zero at zero. Use
$$
  Z(k)=\frac{|k|^2}{f^2}(1-P(k))-I_3,\qquad
  Q(k)=q(|k|/(Af)),\qquad a=1-Q ,
$$
where $q$ is fixed smooth in $[0,1]$ in value, zero up to one and one from two on. Take $A$ sufficiently large depending only on $M$ and the cutoff. Here $Q$ denotes a Fourier cutoff separate from the geometry matrix of (1). Define the real symmetric multiplier
$$
 G(k)=Q(k)\left(\frac{1-P(k)}{|k|^2/f^2-1}-P(k)\right)
$$
extended by zero near the origin and across the removable singularity. Thus $G Z=Q I_3$. Importantly $G$ includes the high **longitudinal** component. It has norm at most one, upper bound $(A^2-1)^{-1}I_3$, and global Lipschitz constant $\le C_q/(A f)$ on continuous $k$-space for $A\ge2$. This follows by differentiation outside $|k|=Af$. Define on the full, infinite dimensional torus field space
$$
 U=(I-G B)^{-1},\qquad K=B U
    = B^{1/2}(I-B^{1/2}G B^{1/2})^{-1}B^{1/2}.                       \tag{X6}
$$
We have $0\le K\le 2\delta I$, $U=I+GK$ and $\|U\|\le1+2\delta$, by $M/(A^2-1)<1/2$ and multiplication. These operators are measurable in matrix elements. This follows by measurable multiplication, polynomial approximation to inverse on the fixed compact positive spectral interval and separability. No lower bound on $B$ is used.

For two choices of $G$ and a common $B$, the difference in $K$ is $K_1(G_1-G_2)K_2$. For fixed $G$ and another material $B'$ differing only on $D$,
$$
   K-K'=U'^*(B-B')U,\qquad U'-U=U'G(B'-B)U ,
       \qquad \|1_D U'v\|\lesssim\|1_D Uv\|.                           \tag{X7}
$$
These identities follow by multiplication. All unmarked spatial norms are ordinary $L^2$. We reserve $\lesssim$ for bounds with deterministic constants.

Translation invariance implies that $\mathbb E K$ is a multiplier, say $J(k)$. Conjugate by multiplication by a plane wave at any grid shift to translate $G$ in momentum while leaving $B$ unchanged. Thus
$$
    0\le J(k)\le2\delta I,\qquad J(0)=j_0 I,\qquad
    \|J(k')-J(k)\|\le 4 C_q\delta^2 |k'-k|/(A f) .                    \tag{X8}
$$
Signed permutations give the scalar at zero. $j_0$ may depend on $L,f,\delta$. No limiting homogenization assertion is needed for this symbol.

## 2. Counting the deterministic low modes

Let $\mathcal H$ denote the finite dimensional subspace with $|k|\le2A f$. Use scalar weights on this space
$$
 D(k)= Z(k)-a(k)J(k),\quad d(k)=\min_{\|u\|=1}|D(k)u|,\qquad
        w_\tau(k)=(\tau+d(k))^{-1} \quad ((Lf)^{-1}\le\tau\le1/2).
$$
Extend the weight by zero off $\mathcal H$ when needed. We need the following two estimates. Fix any of six sectors by choosing the signed largest component $k_j$ (split ties arbitrarily and allocate the origin once), and fix the other components. On each such line, for $(Lf)^{-1}\le s\le1/2$,
$$
 \#\{k_j:d(k)\le s\}\lesssim L f s,\qquad
      \sum_{k_j}w_\tau(k)\lesssim Lf(1+|\log\tau|).                 \tag{X9}
$$
All sums and counts are within the indicated sector and $\mathcal H$. There are $O((Lf)^2)$ lines per sector.

To prove this, by ordered eigenvalue comparison $D$ always has its first eigenvalue $\le-1$, and the other two can be within $1/2$ of zero only for
$1/2\le |k|/f\le H$, $H=3\sqrt M$. Take $A>2H$. Compare two points within this annulus ordered by increasing $|k_j|$, their separation denoted by $l$. Conjugate by a rotation taking the first radial direction to the second. Its distance to identity is at most $4l/f$. The variation of the two $J$'s after this rotation is at most $C_q'(1+H)M^2 l/(A f)$ by subtracting $j_0 I$ in the rotation error in (X8). Also $\|J(k)-j_0 I\|\le4 C_q M^2 H/A$. Increase $A$ so that these bounds are at most $l/(32 f)$ and $1/32$ respectively.

With the first $J$ thus aligned and held fixed, increasing the radial coefficient $|k|^2/f^2$ by $b\ge0$ increases **each** of the two upper ordered eigenvalues by at least $3b/4$. Indeed on their initial two-space the longitudinal squared component of every unit vector is at most $1/4$. For a unit eigenvector this follows by the radial equation since its gap from $-1-j_0$ is at least $1/4-1/32$ and the perturbation is at most $1/32$. On their span allow a factor two on the square. Use this span for the second eigenvalue's min–max and the upper eigenvector for the third. Here $b\ge l/(\sqrt3 f)$ by the signed largest-component condition. Restoring the $J$ variation, each upper level therefore increases at least $l/(4 f)$, with no splitting assumption. This proves the count with an additive two absorbed by $Lfs\ge1$. Summing the count in dyadic layers, using the full line length when $d>1/2$, proves the weight bound. In particular
$$
                        L^{-3}\operatorname{Tr}w_\tau
                           \lesssim f^3(1+|\log\tau|).                 \tag{X10}
$$


## 3. Local size of the fields in (X7)

For the probability estimates fix a large power of two $N$ with $N\le N_0\le 2N$, take $L=N^{10}$ and put $\ell=1+\log N$. Slight enlargements of the frequency and contrast ranges by $O(N^{-8})$ are harmless below. Let the independent inputs on the torus consist of the contents of the unit cells, centers $z_j$. Altering one cell can change $B$ only on $D_j=B_3(z_j)$, a family of bounded overlap. We prove that except on an event of probability at most $\exp(-c\ell^3)$ there are numbers $m_j\ge1$ such that
$$
 \begin{split}
  \|1_{D_j}U v_k\|^2 &\le C m_j L^{-3}
       &&\text{for every unit Fourier basis vector of }\mathcal H,\\
  \sum_j m_j\|1_{D_j} U v\|^2 &\le C\|v\|^2
       &&\text{for every }v\in\mathcal H.                            \tag{X11}
 \end{split}
$$
The second estimate prevents particularly bad local regularity at a small number of sites from costing an extra logarithm in the result.

### 3a. Deterministic estimates

The following kernel facts will also allow us to go back to physical space in Section 5. Split $G$ smoothly into dyadic frequency annuli of scales $u=2^j Af$, $j\ge0$, allowing a factor two at either end. The Euclidean kernels $g_u$ satisfy for every fixed $n$
$$
        |g_u(y)|\le C_n u^3(1+u|y|)^{-n}.                             \tag{X12}
$$
One can take successive differences of smooth radial low-pass cutoffs which equal one up to their scale and vanish after twice that scale. On each rescaled annulus the symbol and any fixed number of derivatives are bounded by differentiation. Fourier inversion and integration by parts prove (X12). A derivative of the kernel costs $C u$, and for the transverse term of $G$ include an extra $(f/u)^2$ in these estimates. Periodizing each kernel gives exactly the torus multiplier by integration over the translates of the torus. Summations of non-integrable absolute kernels at zero are avoided throughout. Partial sums converge strongly on $L^2$ by their bounded symbols.

For torus distance $d_T(\cdot,z)$, let
$\Lambda=(1+d_T(\cdot,z)/R)^{-s}$ with $s$ fixed positive. Then
$$
       \|\Lambda G\Lambda^{-1}-G\|\lesssim_s (fR)^{-1}
                       \quad(fR\ge1).                                \tag{X13}
$$
Indeed the change in a kernel is bounded by the absolute kernel times $s(|y|/R)(1+|y|/R)^s$ on the Euclidean lifts. This follows by the ratio bound in both directions. Sum the resulting $L^1$ bounds $C_s/(uR)$. Hence for $fR\ge C_s'$ we have $\|\Lambda U\Lambda^{-1}\|\lesssim_s1$ by inversion around the bounded inverse (X6). In particular for $v_k=L^{-3/2}e^{2\pi i k\cdot x}e_i$ and any $z$,
$$
   \|\Lambda U v_k\|^2\lesssim_s R^3 L^{-3}\qquad (s>3/2).            \tag{X14}
$$

For $f\ge1$ we can take $m_j=1$ by (X14) with constant $R$ and bounded overlap in the second line of (X11). If $\ell^{-5}< f <1$, then $\delta=O(N^{-1})$ for all sufficiently large $N$. In this case use the norm $\sup_j\|1_{\text{unit cell }j} v\|$. The norm of $G$ in this space is $O(1+\log^+(1/f))$. For annuli at $u<1$ use the $L^1$ bound on each kernel and bounded overlap for translating the unit cells. For all the higher annuli together use the uniform Fourier norm on the data within distance 3 of a given cube and sum (X12) on more distant cells with $n\ge6$. The Neumann series for $U$ therefore converges with bounded norm and $m_j=1$ works here as well.

Suppose now $f\le\ell^{-5}$. For $v\in\mathcal H$, set $E=U v$ and
$$
 H_f(y)=f^3(1+f|y|)^{-7/2},\qquad
 Y_z^2=\int_{\mathbb R^3}H_f(y-z)(|v(y)|^2+|E(y)|^2)\,dy ,
$$
where the fields are lifted periodically. In particular for $v=v_k$, $Y_z^2\lesssim L^{-3}$ by (X14) with $R=C/f$, $s=7/4$. Indeed the lifted kernel summed over periods is bounded by a constant times $f^3(1+f d_T)^{-7/2}$ since $Lf\ge 1$.

Put
$$
       H=v+(G+P)B E .
$$
In this paragraph $H$ is an auxiliary field, not the magnetic component. We have
$$
 E=H-P B E,\quad \operatorname{div}(e E)=\operatorname{div}H,\qquad
 \sup_{|x-z|\le R}|H(x)-H(z)|\lesssim \sqrt{fR}\,Y_z
                         \quad (0<R\le1/f).                           \tag{X15}
$$
The first two identities are exact. For the third, reproduce $v$ with a smooth low-pass cutoff equal to one up to $2Af$. The first derivative of this kernel and that of the low longitudinal multiplier $(1-Q)P$ are bounded by $C f^4(1+f|y|)^{-4}$. For the latter sum dyadic $u^4(1+u|y|)^{-6}$ over $u\lesssim A f$, including the annuli going down to zero. The zero-mode value is irrelevant to the derivative. This bounds the variation of these two terms by $C fR Y_z$ by Cauchy–Schwarz. The remaining transverse part at scale $u$ in (X12) contributes at most
$$
 C (f/u)^2 (u/f)^{3/2} \min(1,uR)\,Y_z.
$$
Indeed after removing $(f/u)^2$ the absolute kernels have bounded integral, and at any point of the ball their translates are bounded by $C (u/f)^3 H_f(\cdot-z)$ in the integral against $|E|^2$. The same bound for a derivative has the extra $u$. Sum the geometric series below and above $u=1/R$ to get (X15). These estimates also justify the continuous representative in this formula.

### 3b. The local regularity input

The only stochastic elliptic estimate needed for Theorem X is the following version of a mean-value bound. For an infinite realization there is a random radius $r_*\ge1$ at the origin with
$$
 \Pr(r_*>t)\le C e^{-ct^3},\qquad
 \left(\fint_{B_r}|\nabla w|^2\right)^{1/2}
       \le C_*\left(\fint_{B_R}|\nabla w|^2\right)^{1/2}
               \quad(R\ge r\ge r_*),                                \tag{X16}
$$
for **all** solutions of $\operatorname{div}(e\nabla w)=0$ in $B_R$. See [Lu, Otto and Wang, Proposition 2.4 (47), (49), Lemma D.1(2), (162)](https://arxiv.org/pdf/2109.01616v2), with their norm (44). The direction of comparison is as in (162). Use $a=e I_3/M$, so their symmetry and ellipticity (1) hold with constant $1/M$. Stationarity holds by construction, and the restrictions at distance $>1$ use independent Poisson data. The law and measurability conditions are detailed also in [Z, §1](low-fields.md). Constants can be uniform with this ellipticity and range. Complex solutions follow by real and imaginary parts.

Use (X16) only on dyadic scales $8\le r\le R\le 1/f$. Around each center the torus coefficient law out to radius $1/f$ is exactly that of the infinite law there, since the extra $1/2$ collar fits within an injective lift. Statements of the deterministic inequality for **all** harmonic functions on one such ball are measurable in its restriction. For instance test solutions with boundary data from a countable dense family of smooth $H^1$ extensions. Orthogonal energy minimization on the affine spaces with fixed boundary data gives uniqueness, continuous dependence in gradient norm on the extension, and measurability by approximation in finite dimensional subspaces of $H^1_0$. Such smooth extensions are dense by dilating on the ball before mollification.

Let $R_0$ be the smallest dyadic radius $\ge\ell$. With failure probability $\le L^3 C e^{-c R_0^3}$, (X16) holds for every center and all the specified dyadic scales with $r\ge R_0$. Define $b_j$ as the smallest dyadic radius from 8 through $R_0$ for which the inequality holds at $z_j$ whenever $b_j\le r\le R\le R_0$ on these dyadic scales. This uses only the local ball of radius $R_0$, and $\Pr(b_j>t)\le C e^{-c' t^3}$ for $t\ge8$ by comparison to (X16) and dyadic rounding. On the preceding common event, the mean-value inequality then holds with constant $C_*^2$ (take $C_*\ge1$) at every dyadic scale down to $b_j$, by passing through $R_0$ if necessary.

On this event
$$
                         \|1_{D_j}E\|\lesssim b_j^{3/2}Y_{z_j}.         \tag{X17}
$$
Here are details since this use of the longitudinal field is important. Work at $z=z_j$. By (X15), $E=\nabla w+H-H(z)$ locally, using the gradient given by the Fourier projection plus a constant. Then
$$
         \operatorname{div}(e\nabla w)
             =\operatorname{div}((1-e)(H-H(z))) .
$$
For every dyadic $b_j\le R\le R_1$, the largest dyadic $R_1\le1/f$, let $w_R$ be the $e$-harmonic function with the same boundary values. Testing the difference bounds the root mean square of $\nabla(w-w_R)$ by $C\sqrt{fR}\,Y_z$. At $R_1$ the root mean square of $\nabla w_{R_1}$ is at most $C Y_z$ by definition of $Y_z$ and (X15). Apply the mean-value inequality down to $b_j$ to this last function and to every difference $w_{R/2}-w_R$, harmonic in the smaller ball. Each difference costs at most $C\sqrt{fR}\,Y_z$ there before descent, by the two approximation errors and the fixed volume ratio. Sum this convergent series, add the error at $b_j$ and restore $H-H(z)$. The resulting bound on the mean square implies (X17).

### 3c. Averaging the local radii without losing another logarithm

Partition the torus into aligned tiles of side $R_1$, made of unit cells. Except on another event of probability at most $\exp(-c\ell^3)$, on every tile
$$
                         \sum_{j\text{ in tile}} b_j^6\le C R_1^3.     \tag{X18}
$$
Color by the residues of the cell indices modulo $8R_0$ in each coordinate. The dyadic sizes divide $L$, and $8R_0$ divides $R_1$ for large $N$. In a color class the inputs to $b_j$ are disjoint, including the extra collar. The $b_j^6$ have bounded mean and are bounded by $T=R_0^6$. The inequality $\exp(y/T)\le 1+(\exp(1)-1)y/T$ for $0\le y\le T$ and independence bound the probability of exceeding a sufficiently large constant average on a class of size $n$ by $\exp(-c n/T)$. Here $n=(R_1/(8R_0))^3\gtrsim\ell^{12}$. The union over tiles and colors costs at most $L^3$, proving (X18).

Take $m_j=b_j^3$. The first part of (X11) follows from (X17) and (X14). For the second, sum $C b_j^6 Y_{z_j}^2$. For every $y$, $\sum_j b_j^6 H_f(y-z_j)\lesssim1$ with all centers periodically repeated, by (X18) and summability of $(1+|\cdot|)^{-7/2}$ on the rescaled tiles. Integration and $\|U\|\lesssim1$ prove (X11).


## 4. Matrix concentration with the shell weight

Use the **matrix polynomial Efron–Stein inequality** of [Paulin, Mackey and Tropp, Ann. Probab. 44 (2016), (4.1)–(4.2), Theorem 4.2, p. 3438](https://tropp.caltech.edu/papers/PMT16-Efron-Stein-Inequalities.pdf). The inputs here are finitely many mutually independent Poisson restrictions on the torus. They can be encoded by independent sequences of uniforms per cell for the counts, locations and marks, on Polish spaces. The output before centering is the bounded measurable Hermitian matrix $w_\tau^{1/2} K w_\tau^{1/2}$ restricted to $\mathcal H$. In particular all moments exist. Write
$$
  X=w_\tau^{1/2}(K-J)w_\tau^{1/2},\qquad
  V=\tfrac12\sum_j\mathbb E_{\rm copy}(X-X^{(j)})^2 ,
$$
where $(j)$ replaces just the $j$-th input by an independent copy and the expectation conditions on the original inputs. In their notation, for any integer $p\ge1$,
$$
 (\mathbb E\operatorname{Tr}|X|^{2p})^{1/(2p)}
    \le\sqrt{2(2p-1)}(\mathbb E\operatorname{Tr} V^p)^{1/(2p)} .       \tag{X19}
$$

On the event of (X11), for **every** replacement, with primes for the resulting quantities, we have by (X7), (X10)–(X11)
$$
  \|1_{D_j}U'w_\tau^{1/2}\|^2
   \le\|1_{D_j}U'w_\tau^{1/2}\|_{\rm HS}^2
   \lesssim m_j L^{-3}\operatorname{Tr}w_\tau
   \lesssim m_j f^3(1+|\log\tau|).
$$
Consequently for every unit vector $v$ in $\mathcal H$,
$$
 \begin{split}
 \sum_j\|(X-X^{(j)})v\|^2
  &\lesssim\delta^2 f^3(1+|\log\tau|)
              \sum_j m_j\|1_{D_j}U w_\tau^{1/2}v\|^2\\
  &\lesssim\delta^2 f^3(1+|\log\tau|)/\tau .                         \tag{X20}
 \end{split}
$$
Thus (X20) also bounds $\|V\|$ up to constants. The same proof with $\|1_{D_j}U'w_\tau^{1/2}\|^2\lesssim1/\tau$ and bounded overlap gives a deterministic $C\delta^2/\tau^2$ always.

Take $\tau=K_0\delta^2 f^3\ell^2$ with a sufficiently large fixed $K_0$ and restrict to $\tau\le1/2$. In this range $\tau\gtrsim N^{-5}$ and $Lf\gtrsim N^9$, so (X9)–(X10) apply. Let $p=\lceil100\ell\rceil$. Since the failure probability in Section 3 is at most $\exp(-c\ell^3)$, the exceptional contribution to $(\mathbb E\|V\|^p)^{1/p}$ is at most $C N^{10}\exp(-c\ell^3/p)$, smaller than $1/(K_0\ell)$ for all sufficiently large $N$. The ordinary term is at most $C/(K_0\ell)$ by $1+|\log\tau|\lesssim\ell$. Also $\dim\mathcal H\lesssim N^{33}$. Equation (X19) now gives
$$
             (\mathbb E\|X\|^{2p})^{1/(2p)}\lesssim K_0^{-1/2}.
$$
Choose $K_0$ so this is at most $1/16$. Except with probability at most $4^{-2p}$ we have
$$
          \|w_t^{1/2}(K-J)w_t^{1/2}\|\le1/4
                    \quad\text{simultaneously for all }t\ge\tau .      \tag{X21}
$$
Indeed the weights only decrease and one can sandwich by contractions.

Use **the same** torus packing for each pair of grid values of $f,\delta$, with mesh $N^{-8}$ in both variables covering $N\le N_0\le2N$. One may round the parameters down, extending the ranges by one grid step, omitting the zero values and retaining just grid points with $\tau\le1/2$. The bounds hold at these enlarged ranges with uniform constants, as $f,\delta\gtrsim N^{-1}$ before rounding. There are at most $O_M(N^{18})$ points. By a union bound and summation over dyadic $N$, almost surely (X21) holds at all these points for every sufficiently large $N$. To define the coupling to the original infinite law at all scales, take the original Poisson inputs inside the cube of side $L$ centered at zero, and periodize them to make the torus packing. No independence between different tori is used.

## 5. Transfer back to the full fields

For an actual pair of parameters as in the theorem take $N\le N_0\le 2N$. Choose $\rho_0$ small enough that the rounded pair has $\tau\le1/2$. Throughout this section until stated otherwise, $f,\delta$ in the Fourier formulas denote the **rounded** parameters. The changes are at most $N^{-8}$ each and $\tau\asymp K_0\rho$ for the original $\rho$. Put $t=\max(h,\tau)$, so $t\lesssim h$ for $h\ge\rho$ with fixed $K_0$.

Cut the original state off smoothly to the central cube of half-side $L/3$, equal to it on the cube of half-side $L/4$, with derivative bounded by $C/L$. Regard this field as periodic, denoting it by $(H,E)$ in this section. Its ordinary norm is bounded. The unrounded coefficients agree on the support. With $C=(2\pi)^{-1}\operatorname{curl}$ in equations involving fields, write
$$
 q_H=i C E-f H,\qquad q_E=-i C H-f(I+B)E .
$$
The spectral theorem, first-order commutator and rounding give
$\|q_H\|+\|q_E\|\lesssim ft+L^{-1}+N^{-8}(1+f)\lesssim ft$, since $ft\gtrsim N^{-6}$. These are just residual estimates and also work for approximate eigenstates. No estimate on the divergence of a cutoff is made.

In distributions,
$$
        Z E= B E+q,\qquad q=q_E/f-i C q_H/f^2 .
$$
Both $\|a q\|$ and $\|G q\|$ are $\lesssim t$ because $a C/f$ and $G C/f$ are bounded Fourier multipliers, the latter using $P C=0$. For $u=a E$ we get exactly
$$
              E=U(u+G q),\qquad
       D u=a(K-J)u+a(KG q+q).                                         \tag{X22}
$$
Indeed $E-u=G(B E+q)$ by $G Z=Q I_3$. The placement of the cutoff on the left of $K$ in (X22) is relevant. By $w_t^{-1}\le w_t d^2+2t$ at every momentum and $\|Du(k)\|\ge d(k)\|u(k)\|$ in Fourier coordinates, (X21) yields
$$
 \|w_t^{-1/2}u\|\le\|w_t^{1/2}D u\|+\sqrt{2t}\|u\|
      \le\tfrac14\|w_t^{-1/2}u\|+C\sqrt t .
$$
Here $w_t^{-1}$ is only taken on $\mathcal H$ and $a$ commutes with the weight. In particular
$$
                       \sum_k(t+d(k))|\widehat u(k)|^2\lesssim t       \tag{X23}
$$
for Fourier coefficients in the orthonormal basis.

**Spatial restriction.** In each of the six sectors, fix transverse frequencies as in (X9). For the inverse Fourier sum in the dominant variable use Cauchy–Schwarz with the weight $w_t$ and the normalization $L^{-1/2}$. Integrating over thickness $2r$ in that variable and using orthogonality in the other two variables and (X23) gives the local norm bound $C\sqrt{rf t(1+|\log t|)}$. This works in a ball by enclosing it in the corresponding slab for each sector.

An alternative uses the modes with $d\le s$, $t\le s\le1/2$. Their local norm is bounded by $C\sqrt{rf s}$ by the count in (X9) and the ordinary norm of $u$. The remaining norm is at most $C\sqrt{t/s}$ by (X23). For $rf\ge1$ and $rf t\le1/4$ take $s=\sqrt{t/(rf)}$ to get $C(rf t)^{1/4}$. For larger $rf t$ this last bound is immediate. The same arguments work with $rf$ bounded below by a fixed positive constant by enlargement. These bounds apply to $u$ on every ball of the torus.

To return to $E$ use the weight $\Lambda$ in (X13), centered at the desired point with $s=4$, $R=C' r$ for a sufficiently large constant $C'$. Applying the preceding bounds for $u$ on increasing dyadic balls and summing with weights $O(2^{-4j})$ gives the same two bounds for $\|\Lambda u\|$. The bound is trivial when the balls reach the torus size. Use (X22) and (X13), with $\|G q\|\lesssim t$, to get both bounds for $\|\Lambda E\|$ and hence on the ball. Restore the unrounded parameters. On the ball about $|x|\le N_0^6$ these are bounds on the true electric field, also after doubling the radius, since only $rf t\lesssim1$ needs consideration and $1/(ft)\lesssim N^6\ll L$. Finally apply the local energy balance from [Z, end of §3](low-fields.md) in the other direction. Pair $CE$ with the squared cutoff times $H$, obtaining
$$
 \|H\|_{B_r}^2\lesssim \|E\|_{B_{2r}}^2+
               h^2+(fr)^{-2}\|E\|_{B_{2r}}^2 .
$$
This uses absorption of half the **cutoff-weighted magnetic square** by Young's inequality before restricting to $B_r$. Substituting $h\le t\lesssim h$ proves (X2).


## 6. Time averages and positive-frequency transmission

For $v=1_{fI}(T)v$ and $P_r=1_{B_r(0)}$, take a real nonnegative, nonzero smooth function $\varphi$ supported in $[-1/8,1/8]$. Its Fourier transform in cycles is bounded away from zero on $[-1,1]$ by the real part. Plancherel applied to $y\mapsto P_r\varphi(t(T-y))v$, using the spectral theorem, gives
$$
 \frac1t\int_{-t}^t\|P_r e^{2\pi i sT}v\|_W^2\,ds
          \lesssim t\int_\mathbb R\|P_r\varphi(t(T-y))v\|_W^2\,dy.
$$
The nonzero integrands have $y\asymp_I f$ by $ft\ge C_I$. The length parameters $N_0(y)$ and $\rho(y)$ at these frequencies are comparable to $N_0(f)$ and $\rho(f)$ respectively. Take $C_I$ large and $b_I$ small so that $\rho(y)\le 1/(ty)\le1/2$, and ensure the parameter restrictions of (X2) at all these centers. The event of (X2) is simultaneous. Thus (X2) with $h=1/(ty)$ bounds the right side by
$$
      C_I\sqrt{r/t}\ t\int_\mathbb R\|\varphi(t(T-y))v\|_W^2\,dy
        = C_I\sqrt{r/t}\,\|\varphi\|_{L^2(\mathbb R)}^2\|v\|_W^2 .
$$
This proves (X4).

**Excitation.** Here is a direct uniform argument for (X5), which needs only boundedness of the medium, the deterministic trial fields and the fact that $I$ is fixed in relative units, together with the finite-range hypothesis for low frequencies. We give the details to specify the two different asymptotic regimes.

* For sufficiently small $\delta$ and any $f$, use a real magnetic field $h_0$ as in [Z, §4](low-fields.md), with constant $c=1$ and homogeneous spectral measure as concentrated in $I\cup(-I)$ as desired. Scale to $\Psi_f$ as there. For the actual $U_e(s)=\exp(2\pi i sT)$ and vacuum $U_1$, integrating the derivative of $U_e(s-\sigma)U_1(\sigma)\Psi_f$ gives
$$
       \|(U_e(s)-U_1(s))\Psi_f\|_W
           \le 2\pi |s|\delta\|D_{\rm vac}\Psi_f\|\lesssim |s|\delta f ,
$$
where $D_{\rm vac}$ is the first-order matrix in (1). This uses the common curl domain and preservation of $\|D_{\rm vac}\cdot\|$ by the vacuum group. Fourier inversion for the fixed smooth even filter supported inside $I\cup(-I)$ as in Z gives an expectation in the state differing from vacuum by $O_I(\delta)$. Thus $\|1_{fI}(T)\Psi_f\|_W\ge1/2$ by sign symmetry.
* If $\delta$ is bounded below and $N_0$ tends to infinity while $\rho$ is bounded above, then $f$ tends to zero. Now (Z2) at time zero with $\eta=1/20$ gives the same bound with probability at least $19/20$. All constants there can be taken uniformly for $1\le e\le M$. Indeed the elliptic estimates use only the range, dimension and uniform ellipticity. The construction with the modulated bump in §4 of Z has uniform support and derivative bounds for $1\le c\le M$, since the carrier runs in a compact annulus and the normalization is bounded below for sufficiently large envelope size. The Fourier concentration of the two translates is uniform for the same reason.

In either case take $v=1_{fI}(T)\Psi_f$ supported **spectrally** in $fI$, with $\Psi_f$ spatially supported in a ball of radius $A_I/f$. For all sufficiently large $N_0$ the common event of (X4) and excitation has probability at least $4/5$ by the almost sure threshold. Put $t=b_I/(f\rho)$ and $r=\alpha_I t$, choosing $\alpha_I>0$ small and then $\rho_0$ small. We may require $C_I\sqrt{\alpha_I}\le1/2$, $r\ge C_I/f$ and $r\ge 10(A_I/f+1)$ whenever $f$ is bounded, by decreasing $\rho_0$ in that bounded range. By (X4), outside this radius the time-averaged squared norm is at least a fixed positive constant. For the moment estimate use unit source cells meeting the ball $A_I/f$ and unit receiver cells meeting the exterior. If $t$ is larger than a fixed sufficiently large constant and $r\ge10(A_I/f+1)$, their separation is $\gtrsim_I t$. There are $O_I((1+1/f)^3)$ source cells, so the proof of (Z3) gives
$$
                  M_{60}(fI)\ \gtrsim_I\ \min(1,f^3)(f\rho)^{-60}.      \tag{X24}
$$
When $t$ is bounded and $f$ is large the weight one in (7) suffices for this inequality. Constants above can be chosen by considering $f\le1$ and $f>1$ separately, increasing the fixed lower cutoff on $t$ for the distance argument in the latter case. All times, including negative times, are admissible multipliers. This proves (X5) throughout. The possible small scale of $1/f$ relative to a unit cell is the reason to saturate the source-cell factor at one.

**Numerical checks.** See [rayleigh.py](../code/rayleigh.py) and [output](../data/rayleigh.log). The small model enumerates 512 assignments of independent coordinate-layer bits on a $3^3$ grid. It tests a vector symbol with both high transverse and high longitudinal terms, (X6)–(X8), (X19) at five exponents, the variance estimate by local resampling, and (X22) with arbitrary complex residuals. Other tests include increasing ordered levels in signed sectors with an anisotropic mean, counts and weighted slices, scales, weights and time integration. These are algebraic and inequality tests. They neither model the Poisson packing at large volume nor enter the proof of (X16).
