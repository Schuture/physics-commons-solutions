# 8. A bulk test for undamped coherent components

**Proved.** Sections 8–10 treat a different example with no sample periods and independent inputs in every cube. In Sections 8–9 the observable is a sharp spectral line of a coherent plane wave. Section 10 treats extinction as the imaginary part of the inverse averaged Green function. Neither observable is identified with an exponential rate of slab transmission. Sections 5–7 gave that stronger type of estimate for stacks.

## 8.1 Statement and medium

Let $d=2,3$. Let $\mathcal V$ consist of the $d$ coordinate vectors and the vectors $e_i+e_j$, $i<j$. Write $n_v=|\mathcal V|$ and enumerate the vectors by $l(v)=0,\ldots,n_v-1$. Put $z_j=j+(1/2,\ldots,1/2)$. In each unit cube use, for every $v\in\mathcal V$, a pair at
$$
 z_j+\sqrt a\,[l(v)-(n_v-1)/2]e_1+(c_{v,j}\pm A_{v,j})v .
 \tag{8.1}
$$
The half-separation parameters are independent uniform on $[a,2a]$. Compute $c$ **separately along each line** $j+\mathbb Z v$ of that family using the one-dimensional (1.2), in the integer parameter of the line. Decorate all points by identical balls of radius $r=a^{1+1/(2d)}$, volume $f=|B_r|$. Take $a>0$ sufficiently small, e.g. require $a<10^{-4}$ for the separation and cell statements. Let $I$ be the indicator, $\bar I=2 n_v f$, $w=1+\lambda I$ with fixed $\lambda>-1$, $\lambda\ne0$. Randomize the origin uniformly in a unit cube.

The gap is $0<|q|<K=1/\sqrt2$ or larger. For a test supported there $|q\cdot v|<1$. By the one-dimensional identity (1.6), on each line we could replace the pairs by *two coincident points at each unperturbed center* without changing the linear statistic. The smooth test in physical space here is Schwartz, with line restriction having the indicated projected frequency support. Sum over lines by absolute convergence and use the remaining lattice comb. Decoration preserves this identity. The balls are disjoint. Between-cell clusters are separated by order one, between families in a cell by order $\sqrt a$, and within a pair by at least $2a$. The process is translation ergodic as in Section 1. Pairs and their family directions can be read off from their short distances. Within the $e_1$ family a period would have to act by a common index shift and repeat the labels, as in Section 1. Thus almost surely there is no nonzero period. The law has lattice order in addition to its random part. It is anisotropic.

Use the scalar equation (5.3) (including the elastic realization) or the Maxwell equation (5.2). In dimension two the Maxwell vector space is in-plane and (5.3) treats the other polarization. Use the stationary plane-wave representation below.

**Bulk theorem.** Fix the contrast. For all sufficiently small fixed $a$ and for Lebesgue-almost every momentum $p\in\mathbb R^d$, the stationary operator $H_p$ has **no eigenvalue** at any $k^2$ with $0<k\le k_0$. Here one can take any fixed $k_0<K/2$ and the allowed $a$ can depend on $k_0,\lambda$. For the vector equation the proof works for any $k_0<\pi/2$. In particular the plane-wave averaged Green function has no spectral atoms there. For a plane wave filtered to that band its coherent time signal has vanishing long-time mean square. This excludes any undamped pole branch occupying positive momentum volume. Exceptional momenta, e.g. a specified ray, are not excluded by this quantifier.

## 8.2 Stationary fields and packets

Let $\xi$ denote all independent labels and $S_j$ their shift, $(S_j\xi)_{v,l}=\xi_{v,l+j}$. Let $\Omega$ be the product of label space with a uniform observation position $x$ in the unit cube $Q=[0,1)^d$. For $u\in L^2(\Omega)$ its physical lift at momentum $p$ is
$$
              F_p(\xi,j+x)=e^{ip\cdot(j+x)}u(S_j\xi,x).
 \tag{8.2}
$$
Equivalently, in the stationary suspension with translation $T_y(\xi,x)=(S_j\xi,x+y-j)$, $j=\lfloor x+y\rfloor$, the lift relative to the random observation point is $e^{ip\cdot y}u(T_y\omega)$. We use the anchored lift (8.2) for spatial integrals. Unweighted norm on $\Omega$ is the expected squared norm in a unit cell, with square root. Put $D=-i\nabla$ for the translation generators. On the lift, $D+p$ acts by physical $-i\nabla$. We use
$$
 H_p=w^{-1} A(D+p)\quad\text{on }L^2(\Omega,w),\qquad
 A(q)=|q|^2\quad\text{or}\quad |q|^2 1-q q^T .
 \tag{8.3}
$$
The second symbol is for curl curl.

For clarity, the simultaneous free Fourier representation can be obtained as follows. Take a real orthonormal basis of a single label space starting with the constant and use its finite products on the product space. The nonconstant basis vectors have free translation orbits indexed by $\mathbb Z^d$ (each has nonempty finite support). On each orbit the lattice shift is a regular shift, diagonalized by Fourier series with variable $t\in[-\pi,\pi]^d$ and phase $e^{it\cdot j}$. On the constant sector take $t=0$. The remaining unit-cube coordinate uses the orthonormal modes $e^{i(t+2\pi l)\cdot x}$. These diagonalize the full translation group with frequency $t+2\pi l$. This constructs the multipliers, including the curl form and distributional derivatives. For example convolution of (8.2) with a Schwartz kernel acts by its symbol at $D+p$, by translation and integration. Smooth cutoff approximation then gives the derivative identities in local distributions for a.e. sample. Convergence in cell norm implies local mean-square convergence on bounded sets, so the lifted eigen-equation holds distributionally. Lifts have at most polynomial growth as local $L^2$ distributions a.s., by summing squared cell norms with a summable weight. Thus for a spectrally bounded lift its ordinary distributional Fourier support is in the prescribed set (test with a countable family of smooth exterior cutoffs).

The free operator is nonnegative self-adjoint by the symbol representation. With positive bounded weight and bounded inverse, (8.3) on the same domain is nonnegative self-adjoint in the weighted space. Symmetry and surjectivity of $A(D+p)+w$ at the shifted point suffice, and the inverse exists by factoring out $A(D+p)+\|w\|_\infty$ and a norm-convergent geometric series. The same proof gives strong measurability of the resolvents in $p$. The constant-vector compression of $(A(D+p)-z w)^{-1}$ is the averaged plane-wave resolvent. For an input $e$ its diagonal is the Stieltjes transform of the spectral measure of $w^{-1}e$ in the weighted space. This also follows by solving the forced equation for a plane wave using (8.2), or by superposing a bounded range of momenta as follows.

If the bulk theorem fails, on some measurable set $P$ of positive finite measure in a cube of side $2\pi$ choose a measurable family of normalized eigenvectors $u_p$, with $E_p=k_p^2$ in a positive compact energy interval. To justify the choice, use a countable dense family of test vectors and their spectral measures, measurable by continuous approximation from the resolvent. An atom is detected by a jump of one distribution function. A rational strictly inside the jump selects its location by the measurable quantile, and the normalized projection of the test vector is measurable by taking shrinking spectral intervals there. Countably many choices and compact energy intervals cover the possibilities. Free symbols or the eigen-equation also give measurable lifted gradients for the scalar case, and curls for Maxwell. Norms of the scalar lifts in $L^2$ of labels with $H^2$ on any fixed union of cells are bounded uniformly in $p$. Indeed $\|\Delta F_p\|$ in cell mean square is bounded by $\|E_p w F_p\|$, controlling all second derivatives by the Fourier representation. For Maxwell the corresponding $L^2$ field and curl bounds follow from the equation and the form identity.

For any measurable $S\subset P$ set $d\bar p=(2\pi)^{-d}dp$ and
$$
 \psi(t,\xi,y)=\int_S e^{-itE_p} F_p(\xi,y)\,d\bar p.
 \tag{8.4}
$$
The letter $t$ now denotes an auxiliary evolution time for the operator, not the physical light frequency. By shift invariance on each cell and Parseval for the sum over $j$,
$$
 \mathbb E_\xi \int_{\mathbb R^d} w|\psi|^2\,dy
    =\int_S\|u_p\|_w^2\,d\bar p .
 \tag{8.5}
$$
Indeed first replace $S_j\xi$ by $\xi$ in the expectation for each $j$. The remaining dependence inside the sum is the Fourier series phase $e^{ip\cdot j}$. This works also for general measurable field coefficients in (8.4), including energy factors, curls, or unweighted norms. The packets solve the physical $i\partial_t\psi=H_\xi\psi$ with $H_\xi=w^{-1}A(-i\nabla)$ on all of space. The equation follows in distributions by the lifted equation and (8.5), with both sides in mean square. In particular their weighted norms are conserved for each realization up to a null set, by self-adjointness. Alternatively differentiate the squared norm using the form identity. Time derivatives exist in mean square to any order by bounded $E_p$, giving locally continuous versions in time with these derivatives by integration. This reasoning also justifies the averaged product differentiation used next.

## 8.3 The local variation identity

Fix **one** input label and increase it by $\delta>0$, ignoring the strip where this would leave $[a,2a]$. Denote the new labels by $\xi'$. Integrate over $\xi$ against any bounded measurable test $h(\xi)$ times the indicator of the permitted set. Both input and output marginals are dominated by a fixed multiple of the original product probability. Only a rapidly decreasing sequence of ball displacements is involved by Section 1. The label itself can be changed freely here, even though keeping all distant *positions* fixed would violate stealth.

For scalar waves use the two sets of physical coordinates without further change. For Maxwell pull back the second sample to the first by a smooth diffeomorphism $\varphi(y)$ carrying each old ball to its new position by a rigid translation. One can add to $y$ the sum of the displacements multiplied by smooth cutoffs equal to one up to radius $1.1r$ and zero beyond $1.5r$ around the old centers. These collars are disjoint. For sufficiently small $\delta$ at fixed $a$ this has derivative uniformly close to identity, is globally invertible by contraction, and it and its derivative differ from identity by $\delta$ times a rapidly decreasing bound in distance from the changed cell. Write $J_\varphi=D\varphi$. Pull back the electric field as $J_\varphi^T F'\circ\varphi$. With $a,b$ here denoting the stiffness and mass forms, respectively, use conjugate linear first entry. For Maxwell the new coefficient of $b'$ is
$$
 w\det J_\varphi\,J_\varphi^{-1}J_\varphi^{-T}
$$
and the coefficient between the two curls in $a'$ is $J_\varphi^T J_\varphi/\det J_\varphi$ in three dimensions and $1/\det J_\varphi$ on scalar curls in two. This follows by differentiating the pullback (second derivatives of $\varphi$ cancel under the curl) and changing variables, then by local smooth approximation in the field and curl norm. Originally the coefficients were $w$ and identity. For the scalar problem $a'=a$ and $b'$ has the shifted weight. We use the same prime on packets and modes in these coordinates.

**Claim.** For a.e. $p\in P$ the expectation with this test of
$$
        (a'-a)(F'_p,F_p)+E_p (b-b')(F'_p,F_p)
 \tag{8.6}
$$
vanishes. Only the *differences* are integrated over space. For the vector problem the coefficient differences decay rapidly at infinity. In the scalar case the changes in each cell are supported on symmetric differences of balls with volumes decaying rapidly. For a cell $Q_j$, $\mathbb E\sup_{Q_j}|F_p|^2\le C$ by the scalar $H^2$ bound on an enlarged cube, uniformly in $j$. The local $H^2$ to supremum estimate used here and below follows by applying a smooth cutoff and Cauchy–Schwarz in Fourier space, since $(1+|q|^2)^{-2}$ is integrable in $d\le3$. These estimates make all matrix elements absolutely integrable in joint space and sample expectation, also for two different momenta.

Let $D(q,p)$ be the resulting tested expectation with $F'_q$ in the first slot and $E_q$ in place of $E_p$. It is a continuous function of the two sets of data on their bounded ranges, using $p,E_p,u_p$, the lifted curl in cell norm for Maxwell and the scalar lift in local mean-square $H^2$. More precisely the tail is uniformly small by the preceding bounds. On any finite number of cells the lifted functions vary continuously in cell data and momentum with the indicated norms, using (8.2), and taking the second sample or pulling back is bounded in these norms for the respective forms. All these data lie in separable metric spaces. If $D(p,p)$ does not vanish a.e., we can therefore choose $S\subset P$ of positive measure and a fixed phase so that after multiplying the test by that phase,
$$
             \operatorname{Re}D(q,p)\ge c>0
          \qquad (q,p\in S)
 \tag{8.7}
$$
up to irrelevant null sets. This uses a countable cover by small neighborhoods of diagonal data where the inequality persists for both entries.

Denote the tested expectation by $\mathbb E_h$. Put $B(t)=\mathbb E_h b(\psi'(t),\psi(t))$ for (8.4) with this set $S$. It is uniformly bounded by (8.5) and the marginal bounds. Differentiating and using the two wave packet equations gives
$$
 \frac{B'(t)}{i}
   =\mathbb E_h\big[(a'-a)(\psi',\psi)+(b-b')(H'\psi',\psi)\big]
   =\iint_{S\times S} e^{it(E_q-E_p)}D(q,p)\,d\bar q\,d\bar p .
 \tag{8.8}
$$
Indeed $b(H'\psi',\psi)=a'(\psi',\psi)+(b-b')(H'\psi',\psi)$. After this cancellation the absolutely integrable differences justify the double integral. All fields lie in the common form domain for the corresponding pair of coordinates.

Integrate (8.8) from $-T$ to $T$ with triangular weight $1-|t|/T$. The left side is bounded by $2\sup |B|$ by integration by parts. The frequency kernel on the right is $T\operatorname{sinc}^2((E_q-E_p)T/2)\ge0$. By (8.7) the real part is at least
$$
 c\int_{-T}^T (1-|t|/T)
          \left|\int_S e^{-itE_p}\,d\bar p\right|^2dt .
 \tag{8.9}
$$
It is bounded away from zero for large $T$ by continuity at zero time. Also the energy pushforward of $d\bar p$ on $S$ has no atom, since any atom of mass $m$ would give a lower bound $c T m^2$ in the double integral.

We show that the same triangular integral must tend to zero. We use
$$
 \lim_{T\to\infty}\frac1{2T}\int_{-T}^T
       \mathbb E_{|h|}\|\psi'(t)-\psi(t)\|_{L^2(\mathbb R^d)}^2\,dt=0.
 \tag{8.10}
$$
For any fixed finite collection of cells the packet itself has vanishing Cesàro mean square there, by expanding the square, using that $E_p=E_q$ has product measure zero, and dominated convergence on the finite set of cells. This also works after changing the label or pulling back. To justify (8.10) on the whole space, approximate the coefficients $u_p$ in $L^2(S\times\Omega)$ by finite sums of tensor products of functions of $p$, bounded functions of finitely many labels, and smooth functions compactly supported in the open unit cell. The resulting error in global packet norm in mean square is uniformly small in time by (8.5), also for the shifted sample and after pullback by bounded Jacobians. Before pullback, the two approximating packets agree outside a finite set of cells. For the vector pullback the extra difference there is small in global mean square on the complement of a sufficiently large box. Indeed the approximating packet has bounded spatial $H^1$ norm in mean square uniformly in time by (8.5) applied to its derivatives. Integrate along the straight homotopy from identity to $\varphi$ using the small supremum of displacement and derivative difference there and the uniformly bounded inverse Jacobians. This proves (8.10) by first fixing the approximation, enlarging the box, taking the time limit and then removing the approximation.

It follows by Cauchy–Schwarz that $B(t)$ differs from the constant $\mathbb E_h b(\psi(t),\psi(t))$ by a quantity tending to zero in Cesàro absolute mean. The integration by parts in (8.8) now gives zero in the limit, contradicting (8.9). This proves (8.6). No smoothness of an assumed dispersion relation has been used.

## 8.4 Passing to a shape derivative

Use countably many positive $\delta$ tending to zero and a countable determining family of bounded cylinder tests on the labels. The preceding conclusions apply on a common full-measure subset of $P$ for every input label. Denote the velocity of each center under differentiation of this one label by $d_B$. These velocities have summably decreasing tails. Let $X$ be the derivative of $\varphi$ at zero, a sum of the translations $d_B$ times the collar cutoffs.

For the scalar problem the conclusion for a.e. such $p$ and a.e. label sequence is
$$
                   \sum_B \int_B d_B\cdot\nabla |F_p|^2=0 .
 \tag{8.11}
$$
Indeed divide (8.6) by $\delta$ and use $E_p\lambda\ne0$. Translations of the chosen input by $\delta$ are strongly continuous in $L^2$ of the labels with values in the local $H^2$ space, by extending in that coordinate by zero and approximating by continuous functions. Thus in the symmetric differences divided by $\delta$ we may replace the shifted scalar field by the old one using the cell supremum bound and Cauchy–Schwarz. For the remaining integrals translate each ball back to its original position and use the $L^1$ translation derivative of $|F_p|^2$, which is locally in $W^{1,1}$. Equivalently integrate its continuous trace against normal velocity. The expectation limits follow by the same uniform norm bounds, dominated convergence for fixed data, and the summable velocity majorant. The excluded label strip shrinks to zero. Vanishing against all cylinder tests implies a.s. vanishing since the quantity is integrable.

For Maxwell put $F=F_p$, $k=\sqrt{E_p}$ and $H=\operatorname{curl} F/(ik)$, using in-plane fields in three-component notation with last derivative zero in dimension two. Use the stress tensor
$$
 \mathcal D(Z)_{ij}=|Z|^2\delta_{ij}-2\operatorname{Re}(\overline{Z_i}Z_j)
$$
restricted to the physical coordinate indices. Then the conclusion is
$$
    \int_{\mathbb R^d} (\mathcal D(F)+\mathcal D(H)):\nabla X=0 .
 \tag{8.12}
$$
Here $\nabla X$ is supported in the host. In fact differentiating the mass and curl coefficients in (8.6) and dividing by $-k^2$ gives exactly (8.12), with the two-dimensional magnetic stress just $|H|^2$ times identity. No field derivative in the random label is required. The shifted fields and curls converge in local joint $L^2$ by translation continuity in the one label, and their pullbacks do so by approximating on each bounded region by smooth functions in the spatial variable and using the uniform Jacobian bounds. The coefficient differences divided by $\delta$ are uniformly dominated by the summable collar bounds. Pass to expectations then use the cylinder tests as in the scalar case.

**Numerical.** [The small bulk checks](../data/check_bulk.txt) include the metric derivatives and the triangular-kernel argument in an example with a continuous energy distribution and a flat-band control. The contradiction in this section is analytic.
