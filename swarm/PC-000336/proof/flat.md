# An almost full bulk spectrum of localized modes in a weakly perturbed crystal

**Theorem S′ (proved).** The following explicit scalar dielectric uses independent, uniformly distributed amplitudes. It has a periodic host with a complete gap. The dielectric **replaces** most of each large block of host by a constant dielectric cube. Inside the target interval the averaged density of states has a uniform lower bound approaching the vacuum density, even on arbitrarily narrow subintervals. Its relative integrated absolute difference from vacuum tends to zero. This is a variant of [Example 1](examples.md). It gives a direct route to an occupied bulk signal without a rare-event estimate.

Take $\delta>0$, $D_0$ the largest power of two at most $\min(\delta,2^{-500})$, $M$ a fixed positive integer, and
$$
   \beta_0=20+1/(2M),\qquad \beta=20+1/M.
$$
Use (LA6) of [L′](shorter.md) with allowance $z=D_0$, exponent $\beta_0$ as proved in [L″](caps.md), and take the single periodic array $\sigma_{000}$ of [(N1)](nonperiodic.md) for $\sigma$. Thus
$$
 U=2^n,\quad n=200\lceil(\beta_0/200)\log_2(1/\rho)\rceil\ge10000,
 \quad d_0=2^{-24}U^{-103/200},\quad F=16U^{97/200}.
$$
Here $\rho$ starts at $D_0/1024$ and is halved on failure of the finite test. In particular $F/160\le f_c\le 3F/4$, $1\le\sigma\le1+D_0/4$, and the gap has clearance $5d_0$ from $f_c$ on every integer-side torus at every phase and in infinite volume. Put
$$
 \begin{gathered}
 K=2^{\lfloor n/(40M+1)\rfloor},\quad d=d_0/K,\quad
 J=[f_c-d,f_c+d],\qquad A=1+2^{100}n^{10}/d,\\
 g=(A-1)/(16K),\quad w=A-g,\quad c=1+D_0/2,\quad
                   d/F\le r\le D_0/4 .                           \tag{SC1}
 \end{gathered}
$$
These choices give an odd integer $A$, $AF\le U^2$, $K\le U^{1/41}$. At each $Ai$, $i\in\mathbb Z^3$, replace $\sigma$ on the concentric cube of side $w$ by $c+r t_i$ with independent $t_i$ uniform on $[0,1]$. Elsewhere keep $\sigma$. There is no change in permeability. Thus $1\le\varepsilon\le1+\delta$, rms fluctuation about the mean on each core is $r/\sqrt{12}$ and the offset above $\sigma$ there is of order $D_0$. Take $r=D_0/4$ for example.

In units and notation of [(1)](localization.md) set
$$
 s=3/4,\qquad \gamma=4\pi d_0,\qquad \alpha=s\gamma/(64K).
$$
Almost surely the full open interval $J^\circ$ belongs to the spectrum, the subspace is pure point, eigenfields have Euclidean amplitude tail length at most $6\sqrt3/\alpha$, and (7) holds with weight $\exp(\alpha |x-y|_\infty/24)$. On tori of side $P=AN$ with each fixed twist we have [(D8)](spectral-average.md) and [(EA1)](energy.md) at every frequency resolution in $J^\circ$, with $p=1$ and the present $\alpha$. None of the constants in these bounds need be useful at side $A$.

Let $h$ denote either the infinite-volume mean density per unit volume or the expected density per unit volume at fixed twist in such a torus. On $J^\circ$ these densities exist and are essentially bounded, with upper bound uniform in $P$ and twist for the given design. For almost every $f$ there,
$$
 \frac{h(f)}{8\pi f^2}\ \ge\
       (w/A)^3\left(\sqrt c-\frac{100}{rfw}\right).
                                                                    \tag{SC2}
$$
For every interval $I\subset J^\circ$ of length at least $d/n$, writing $V(I)=8\pi\int_I f^2 df$, we have
$$
 \frac1{V(I)}\int_I |h(f)-8\pi f^2|df
                          = O(D_0+1/n+1/K).                         \tag{SC3}
$$
In the same range the **actual** count divided by $P^3 V(I)$ differs from one by at most $O(D_0+1/n+1/K)$ at every twist for every sample.

As $\delta\downarrow0$, $U=\Theta(\delta^{-\beta_0})$ and $K=\Theta(\delta^{-1/(2M)})$. Thus the conventional period of the host in vacuum wavelengths has order $\delta^{-97\beta_0/200}$, the random block side order $\delta^{-\beta}\log^{10}(1/\delta)$, the sufficient exponential lengths are $O(\delta^{-\beta})$ wavelengths. The relative width has order $\delta^\beta$. The widths in $f$ and $f^2$ have orders $\delta^{103\beta_0/200+1/(2M)}$ and $\delta^{3\beta_0/100+1/(2M)}$ respectively. These orders follow directly from (SC1), $F/d_0=2^{28} U$, and success of the first trial at sufficiently small contrast. The sufficient random fluctuation can be as small as order $\delta^\beta$. The deterministic replacement then still changes the dielectric by order $\delta$.

## 1. The random inverse

We specify the changes in [Theorem S](fractional.md) and [the counting argument (D1)–(D9)](spectral-average.md). The activation set may be any subset in intermediate estimates. On deleted sites use $\sigma$. Write $U_i$ for ordinary electric restriction to the core and
$$
              V_i(t)=c-\sigma+rt,\qquad D_0/4\le V_i(t)\le D_0
$$
there, as multiplication. For a $W$-normalized eigenfield at $f$ in the $d_0$-enlargement of $J$, applying the clean pencil inverse gives
$$
   1/\sqrt2\le\|\Psi\|\le
          \frac{F D_0}{3d_0}\left(\sum_{i\ {\rm present}}\|U_i\Psi\|^2\right)^{1/2}.
$$
Here $W\le2$ and the clean spectral distance is at least $3d_0$. At almost every vector of marks the ordered level derivatives obey
$$
   v_*=\frac{F}{300}r\left(\frac{d_0}{F D_0}\right)^2
          \le -\sum_i\partial_i f_j
          = f_j r\sum_i\|U_i\Psi_j\|^2 \le f_j r/2 .                \tag{SC4}
$$
This uses the tested derivative formula (10), scalarity on clusters almost everywhere as in (D13), and equipartition in (2). The upper bound uses $\varepsilon\ge1$. With no active marks the window is empty. The rank bound (9) and (D6) give expected count $\le C P^6 |I|$ on the enlarged interval since there are at most $P^3$ marks. This proves (F5) for each fixed $f\in J$ and all subconfigurations.

Use (F6)–(F7) with the diagonal $\eta_i$ replaced by $V_i(t_i)^{-1}$. Denote the blocks built with the present $U_i$ by the original letters $K_{ij}$ (unrelated to the number $K$ in (SC1)). For a one-site Schur complement $L=L_i$ or a two-site one after removal of all remaining variables, the required scalar moment bound follows as follows. For one site take $t=z$, for two sites take the marks $z,z+b$ in either order, $0\le b\le1$, and form the diagonal $V(z)$. In the upper half plane
$$
 Z(z)=(V(z)^{-1}-L)^{-1},\qquad
  -\operatorname{Im}(V(z)^{-1}-L)\ge
          (r\operatorname{Im}z)/\|V(z)\|^2 .
$$
The inequality and the adjoint bound imply a bounded inverse analytic there with positive imaginary part and $\|Z(i)\|\le4/r$. At real marks it is regular almost everywhere by (F5), elimination and Fubini (for almost every $b$ for two sites).

For a unit vector $u$ and $s'=3/4$ or $7/8$, apply the disk mean value property to the real part of
$$
         (-i\langle u,Z(z)u\rangle)^{s'},\qquad
                   z=i(1+\zeta)/(1-\zeta)
$$
using the right half-plane branch. It dominates $\cos(\pi s'/2)|\langle u,Z(z)u\rangle|^{s'}$. Take radial limits by Fatou on the regular portion of $[0,1]$, with harmonic measure $dt/(\pi(1+t^2))$. This bounds the integral of that modulus power over the permitted subinterval by $2\pi(4/r)^{s'}/\cos(\pi s'/2)$. Polarization on four sums of two unit vectors, using the power inequality, gives at most $1000/r$ for an off-diagonal scalar element as well. Integrating over $b$ and adding the two orderings gives $2000/r$ for two independent marks. These estimates replace (F8) and (D2).

Use (F9) unchanged with $V=1$, $q=g/4$, $d_0$ in place of $d$, and the present $\gamma$. In (F11) the first shell now costs an exponential factor
$$
       \exp\{-s\gamma (g-q)+\alpha A\}\le e^{-dA/8}
$$
since $3(A-1)-A\ge1.9 A$. The geometric variable in (F2) becomes $e^{-(s\gamma-\alpha)A}<1/1000$. The other factors together are $\le U^{20}$ by $AF\le U^2$, $1/r\le F/d\le U^2$, $H_*\le17F$. Thus (F11) has right side below $1/2$. The singular-value expansion, iteration and box proof (F12)–(F15) and Section 5 of S now apply verbatim, giving the asserted spectral type, exponential rate and dynamical estimate. We have used the host gap in the resolvent, without any gap assumption on the array of constant cores at zero random amplitude.

For the improved count use (D3)–(D5) with the new (D2), $V=1$, $d_0$ and $s=3/4$. The random bound on $n_i=\dim1_{[1,\infty)}(L_i)$ has bounded $7/6$ moment by the $7/8$ estimate as in (EA2). It still bounds the number of crossings, for the following reason. The operator $V_i(t)^{-1}-L_i$ decreases strictly in form, with derivative at most $-r I$, and $V_i(t)^{-1}\ge I$. The dimension of every nonpositive subspace is at most $n_i$ by projection onto the indicated spectral subspace of $L_i$. At any zero the negative dimension plus kernel dimension becomes at least that many strictly negative directions at **every** larger parameter. Thus the sum of kernel dimensions, including the endpoint by counting nonpositive directions there, is at most $n_i$. By elimination, kernels give exactly the full Maxwell multiplicities. This also excludes plateaus at regular $f$ for the deleted configuration. This argument suffices for (D6) integrated in $f$ and the remaining variables. With (SC4) in place of the previous response, (D1), (D8) and the untagged (EA2) follow by the same integration, cut and Hölder proofs. The lower count needed to pass to (EA1) is proved next.


## 2. A lower density by local trials at each frequency

This part is independent of the smallness of (F11). Fix a site and all other marks. For almost every $f\in J$, setting this site at $t_i=0$ gives an invertible pencil. Exclude also the endpoint $t_i=1$. These exceptions are finite sets for each finite torus. Use the actual other cores and write
$$
     \mathcal K=f U_i(D-fW_{t_i=0})^{-1}U_i^* .
$$
Every eigenvalue $\mu>1/r$ gives a level crossing at $t_i=1/(r\mu)$ with identical kernel dimension by the same elimination as (F6). The positive spectral subspace above that threshold has finite dimension. Indeed the spectral multiplier $f/(x-f)$ after sandwiching with the two weight inverses is nonpositive on the static space, and on nonzero spectrum is compact by (2). A finite-rank approximation to the latter with error below $1/r$ suffices. Each crossing contributes its multiplicity to the number of ordered positive levels straddling $f$, by monotonicity and the excluded endpoints.

In that core consider a periodic solenoidal trigonometric polynomial $E$ with harmonics $p\in w^{-1}\mathbb Z^3$ satisfying
$$
                       c< |p|^2/f^2<c+r .
$$
There are two polarizations per harmonic. Impose that $E$ and its normal derivative vanish at the faces. This costs at most $18(1+4fw)^2$ linear constraints by tangential Fourier expansion, since values on parallel opposite faces are related by periodicity, and $|p|<2f$. Thus $E$ and its first derivatives vanish on the faces. Extend by zero and put $H=i C E/f$. Both fields have square integrable curls without interface terms. The residual of the full pencil at $t_i=0$ is purely electric, namely $fU_i^* J_0$, with
$$
   J_0=(C^2/f^2-c)E\quad\hbox{in the core},\qquad
   \mathcal K J_0=E,\qquad
   \langle J_0,\mathcal K J_0\rangle>r^{-1}\|J_0\|^2
$$
for $E\ne0$. The last inequality and injectivity of $E\mapsto J_0$ are diagonal in the harmonics, with multipliers in $(0,r)$. Projecting this trial space of sources onto $1_{(1/r,\infty)}(\mathcal K)$ is injective.

Set $x=fw$, $x_1=x\sqrt c$, $x_2=x\sqrt{c+r}$. Rounding vectors to the nearest lattice point costs at most $\sqrt3/2<1$. Hence the number of crossings counted with multiplicity is at least
$$
 \frac{8\pi}3\big((x_2-1)^3-(x_1+1)^3\big)-18(1+4x)^2
      \ \ge\ 4\pi x^3 r\sqrt c-1000x^2.                            \tag{SC5}
$$
Here $x\ge10$, $x_2<1.1x$, and $r x\ge d w/300\gg1000$. The estimate uses the full volume of the shell with both polarizations. Integration of (D6) now bounds the expected sum of the mark responses from below by $N^3$ times the integral of (SC5) over any Borel subset. By the **upper** bound in (SC4), after division by volume this sum is at most the integral of $h(f) f r/2$. This gives (SC2), using $1000/(4\pi)<100$. This argument only requires almost every frequency under each conditioning, which suffices by Fubini. Section 7 of S gives the same averaged measure bounds in infinite volume by convergence against continuous filters, then measure comparison. Positive mean local spectral trace on all rational subintervals implies nonzero projection almost surely there by ergodicity of independent site translations, as in S. Taking their countable intersection proves occupation.

## 3. Counting all the modes in the window

Take any sample and twist and $I\subset J^\circ$ of length $a\ge d/(2n)$ with midpoint $f_*$. For the lower bound one can take transverse positive plane waves on each constant core torus with frequencies in $I$, two per harmonic. Impose vanishing of the six field components on each of three faces as above. The same $18(1+4Fw)^2$ bound suffices per core. Extend by zero. The norm of $(T-f_*)$ on this trial space is strictly less than $a/2$ if we used only the interior frequencies. Indeed no surface curl was added, the residual norm is computed by the same core Fourier calculation, and there are finitely many labels. Projection to $I$ is injective. Rounding in the shell bounds the count below per core by $w^3 V(I)$ times the $3/2$ power of its dielectric, less $O((Fw)^2)$ including the constraints. The relative loss is $O(1/(aw))=O(n^{-9})$.

For the upper bound use [the interface rank calculation (CB4)–(CB5)](core-count.md) with no bad blocks. The face, Fourier and cutoff counts apply to the present $F,n,A,d$ since $Ad\ge2^{100}n^{10}$, $f\ge F/300$ and $F$ is integral. The last recursion in (CB5) still gives $B_0\le a/(Fn^2)$ since $a/F\ge2^{-29}/(U K n)\ge U^{-2}$ and $(.006/n^2)^n\le U^{-2}/(2n^2)$. The codimension is at most $P^3 V(I)/n^2$. For clarity, on this subspace multiply by the ramp from zero at the interfaces to one at distance $1/F$, using separate pieces in the cores and outside. Take their zero extensions to the separate periodic constant core tori and the original twisted torus with dielectric $\sigma$, respectively. This linear map has norm on unit vectors at least $1-B_0$ and the joint residual at $f_*$ has norm at most $a/2+F B_0$. The product rule is applicable because each multiplier vanishes at the cut and the new weights agree with the old on the relevant support. Projection to the enlarged window of radius $(1+5/n^2)a/2$ is injective on the resulting space by the relative residual bound.

The host torus contributes zero modes in this enlarged frequency window by the original clearance. The core counts are bounded from above by the shell volumes with radii enlarged by $1/w$ in frequency at each end as in (CB7). Consequently
$$
 \frac{n_P(I)}{P^3 V(I)}
     = (w/A)^3\,N^{-3}\sum_i(c+rt_i)^{3/2} + O(n^{-2}).             \tag{SC6}
$$
The estimate permits endpoint levels by the same inequalities. Infinite-volume expectation follows by continuous approximation as above, using intervals of length at least $d/n$ and the density bounds. Finally (SC2) bounds the integral of the negative part of $h-8\pi f^2$ by $O(K^{-1}+n^{-10})V(I)$ since $rfw\ge dw/300$. Use (SC6) for the signed integral and add twice the negative part to prove (SC3). This argument gives convergence in relative integrated absolute error. The essential upper bound from (D5) may still be very large on small sets.

**Numerical checks.** [flat.py](../code/flat.py) and [its log](../data/flat.log) include matrix tests for one and two marks, crossing inertia, counts on cubic shells, an explicit compactly supported trial with zero jets on the faces, and the rank and contraction budgets. The surface subtraction is deliberately crude and can swamp the volume for small radii. The trials and matrix tests are separate from the continuum proof.

