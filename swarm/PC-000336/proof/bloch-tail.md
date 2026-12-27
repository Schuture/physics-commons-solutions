# Disorder on the scale of a whole cell. A mode count at the edge

**Proved.** This supplies another initial estimate for [Theorem L](localization.md). In particular, the uniform law may now be taken **one draw per conventional cell** on smooth crystals. The result also applies when the opposite edges just meet. It does not require a regular quadratic extremum, a specified number of polarizations at the edge or a lower bound on the profile at every point. The size of the interval obtained by this method depends on the actual bands. The explicit contrast powers in [Theorem E](edges.md) use a separate argument.

The starting point in the literature is Figotin–Klein, [II, Remark 10 after Theorem 9](https://www.academia.edu/129900288/Localization_of_Classical_Waves_II_Electromagnetic_Waves), on dispensing with their tail assumptions. Compare the Schrödinger result of Seelmann–Täufer, [Theorems 1.1 and 2.2](https://arxiv.org/pdf/1910.08508), using quantitative unique continuation. Here we instead use a trace moment argument for a compressed sum of independent matrices. [Small-case numerical checks](../code/bloch_tail.py) and [output](../data/bloch_tail.log) include the moving subspaces, the matrix moment estimate, principal-symbol cancellation and the second-order packet.

## 1. Hypotheses and result

Let $\sigma_-,\sigma_+$ be unit-periodic scalar dielectrics, $1\le\sigma_-\le\sigma_+\le16$. Set $u=\sigma_+-\sigma_-=\sum_i u_i$ for nonnegative translated site profiles supported in their cells, at most $M$ per cell. Use
$$
 \varepsilon=\sigma_-+\sum_i t_i u_i,\quad
 t_i\text{ i.i.d. on }[0,1],\quad
 \beta=\min(\mathbb Et_i,\mathbb E(1-t_i))>0.                        \tag{BCT1}
$$
For localization assume full support and a bounded density $\le \rho$. We use the positive bands and phase conventions of [Section 1 of the packing proof](packing.md). Include the two zeros at zero phase for band numbering. For a fixed rank $j$ assume
$$
   0<a:=\max_k f_j(k;\sigma_-)\ \le\
      b:=\min_k f_{j+1}(k;\sigma_+).
$$
Assume for the half material $\sigma_*=(\sigma_-+\sigma_+)/2$
$$
   \max_k f_j(k;\sigma_*)\le a-\gamma,\qquad
   \min_k f_{j+1}(k;\sigma_*)\ge b+\gamma,\qquad
   0<\gamma\le\min(1,a/4),\quad F\ge b+1 .                          \tag{BCT2}
$$
For the edge $e=a$ use extreme medium $\sigma_e=\sigma_-$ and for $e=b$ use $\sigma_e=\sigma_+$. At equality use both, distinguished by side. Assume at **each** such edge that there exists at least one real phase where $e$ is absent from the spectrum of the corresponding fiber. This last condition is automatic for $C^2$ scalar extremes by Section 2 below.

**Theorem B.** Under these hypotheses there is a computable sufficient test for $d>0$, succeeding for all sufficiently small $d$. Almost surely
$$
 [a-2d,a]\ \cup\ [b,b+2d]\ \subset\ \operatorname{spec}T,\qquad
 (a,b)\cap\operatorname{spec}T=\varnothing .
$$
There is pure point spectral subspace in $(a-2d,b+2d)$, with exponential eigenfield rate at least $d/16$ in maximum norm, and (7) and (20) apply. When $a=b$ this is an **interior interval**. For some $\nu>0$ and $C,c_1>0$ the mean local spectral measure per unit volume satisfies
$$
 \mathcal N([a-\eta,b+\eta])\le C\exp(-c_1\eta^{-\nu})
 \qquad(0<\eta\text{ sufficiently small}).                          \tag{BCT3}
$$
The upper-tail assertion itself needs only independence and the mean bounds in (BCT1). For the uniform law we also have
$$
 \mathcal N((e-\eta,e+\eta))
       \ \ge\ \exp(-C\eta^{-3/2}\log(1/\eta))                       \tag{BCT4}
$$
at each of the two edges. In (BCT3) any common exponent of an upper bound on the two *periodic* counts per cell within $s$ of the edges by $C s^\nu$ works. In particular if these exponents are $3/2$, the double-log tail exponent at either edge in the uniform case is $3/2$. This last observation is conditional. No quadratic edge is asserted for our examples.

Here $\mathcal N(I)=\mathbb E\operatorname{tr}P_0 1_I(T)P_0$ in the energy norm. Computability of the test uses effective inputs, as for the voxel or polynomial examples here. It suffices to have effective strict band enclosures and the indicated bounds on the constants.

## 2. Few near-edge modes without a curvature hypothesis

Let
$$
 n_e(s)=\int_{[0,1]^3}\#\{l: |f_l(k;\sigma_e)-e|\le s\}\,dk .
$$
We prove $n_e(s)\le C s^{\nu_e}$ for some $\nu_e>0$. First we show that at a fixed positive frequency the real phases of the dispersion surface lie on the zero set of a nonzero real-analytic function in a neighborhood of the entire cube. We need a bound also at nearby frequencies.

Use the magnetic quadratic form in (2), augmenting it on **all triples** by $\|\operatorname{div}_k H/(2\pi)\|^2$. The phase shift is $\nabla_k=\nabla+2\pi i k$ on the unit torus. Its domain is $H^1$ by the curl-divergence identity. At real phases the two Fourier subspaces are invariant. On the longitudinal subspace the extra frequencies are $|n+k|$, $n\in\mathbb Z^3$, while positive transverse frequencies are unchanged. At zero momentum the extra zeros are irrelevant. There is a phase in an open neighborhood of the witness where **both** spectra avoid $e$, by continuity of the finitely many relevant ranks and avoidance of finitely many spheres.

Subtract $y^2$ times the mass. The augmented form, viewed as an operator from $H^1$ to $H^{-1}$, is polynomial in $k,y$ (extend the real-phase expansion). Split off the finitely many modes with $|n|\le R_0$ for a sufficiently large integer $R_0$. On the complementary block the form for real $k$ near the cube and $y$ near $e$ is uniformly coercive on $H^1$, by comparison with
$\sum_{|n|>R_0}(|n+k|^2/16-y^2)|H_n|^2$.
The high block is invertible by Hilbert space duality and the positive lower bound after normalizing by the $H^1$ metric. Its inverse is real analytic by the local operator-norm geometric series. Thus the finite Schur complement has real-analytic determinant $p(k,y)$, real on real arguments, vanishing exactly at a kernel. In particular $p(k,e)$ is nonzero at the augmented witness. A level within $s$ of $e$ implies $|p(k,e)|\le C s$ by the bounded $y$ derivative on a compact neighborhood.

At each point some finite derivative of $p(\cdot,e)$ in some real direction, possibly order zero, is nonzero. Otherwise all Taylor coefficients vanish, forcing vanishing on the connected neighborhood by continuation of the convergent power series. Cover the cube by finitely many small oriented boxes on each of which such a derivative of order $r$ is bounded away from zero. The sublevel set on a line in the indicated direction has length $O(s^{1/r})$ for $r>0$. Indeed from a set of length $l>0$ choose $r+1$ points at mutual separation at least $l/(4r)$ by removing intervals about previously selected points. The order-$r$ divided difference is bounded above by $(r+1)Cs(4r/l)^r$ from its interpolation formula and below by the derivative bound divided by $r!$ by repeated Rolle. Order zero excludes the sublevel set for small $s$. Integrate on parallel lines and use the uniform bound on the number of relevant bands from the vacuum comparison. This gives the stated power. If $D_{e,P}$ counts levels in the corresponding interval on a periodic torus of side $P$, then
$$
   n_{e,P}:=D_{e,P}/P^3\le n_e(s+\sqrt3/P).                         \tag{BCT5}
$$
In fact attach to each phase of the folded grid its cube of volume $P^{-3}$ and use the phase Lipschitz estimate for each ordered rank. The estimate also holds after restriction to levels on just one side.

### Automatic witness for smooth extremes

For $C^2$ scalar material and unit permeability the witness follows also from Suslina, [Theorem 5.2 and (5.10)–(5.12)](https://numdam.org/item/10.5802/jedp.582.pdf), since a flat positive band would give point spectrum. Here is a direct verification of the needed fact, using the same reduction to a bounded matrix potential.

Use radian frequency $\omega=2\pi e$ and set $n=\sqrt{\sigma_e}$, $v=\nabla\log n$. In exterior degrees $0,1,2,3$ identify the two-form with its usual vector via the oriented Hodge star. Write
$$
 \mathcal D=\sum_j (\mathrm{d}x_j\wedge-\iota_j)\partial_j,\qquad
 h(v)=v^\flat\wedge+\iota_v ,
$$
where $\iota$ is contraction. Denote projections to even and odd degree by $P_+,P_-$ and $\tau=P_+-P_-$. The first-order Maxwell system with the sign of (1) and its two divergences says
$$
   (\mathcal D+V)(0,nE,H,0)^T=0,\quad
   V=-h(v)P_-+i\omega n\tau .
$$
For example the four rows before adding $V$ are $-\operatorname{div}(nE),\operatorname{curl}H,\operatorname{curl}(nE),\operatorname{div}H$. This applies to the physical quasiperiodic fields. Multiply on the left by $\mathcal D-h(v)P_++i\omega n\tau$. Wedge and contraction give $\mathcal D^2=-\Delta I$. Each derivative matrix anticommutes with $h(v)$ and $\tau$ and exchanges parity. Hence the first-order terms cancel and the result is $-\Delta I+V_0(x)$ with bounded periodic matrix $V_0$. These identities hold distributionally. Alternatively the first-order equation gives $H^1$ regularity of the vector by the Fourier norm identity, and the resulting second-order equation gives $H^2$.

Take complex phase $(z,0,0)$ and shift the Laplacian accordingly. At $z=1/2+iT$ the free Fourier diagonal has imaginary parts of modulus at least $4\pi^2 T$ for $T>0$. For $T$ sufficiently large the bounded perturbation is inverted by a geometric series. On a bounded connected complex disk containing this point and $z\in[0,1]$, split off sufficiently many low Fourier modes. On the high modes the real parts of the free diagonal grow uniformly quadratically, giving an analytic inverse for the high block again by a geometric series. The finite Schur determinant is holomorphic, nonzero at $1/2+iT$, so cannot vanish on the whole real segment. Any real phase there where the enlarged second-order operator is invertible is the required witness. This proof uses smoothness only for this automatic verification.


## 3. Uniform shift except on a small subspace

On the periodic torus of side $P$ choose $0<s<\gamma/6$. For each $e$ let $X$ be the magnetic spectral subspace in $[e-s,e+s]$ for $\sigma_e$. Define positive matrices on $X$ by the forms
$$
 A_i(H)=\frac1{256}\int u_i |CH|^2,\quad
 c=\frac{\beta\gamma^2}{8192}.
$$
Their sum obeys
$$
 \gamma^2/4096\le \sum_i A_i\le F^2,\quad
 \max_i\|A_i\|\le F^2 n_{e,P},\quad
 \Big\|\sum_i A_i^2\Big\|\le F^4 n_{e,P}.                             \tag{BCT6}
$$
For a unit $H\in X$ use $E=-i\sigma_e^{-1}CH/e$ in (1) at frequency $e$. In the middle pencil $D-e W_*$ the first row has norm $\le 3s$ by the spectral theorem applied to $(C\sigma_e^{-1}C-e^2)H/e$. The second is bounded by $2\|\sqrt u CH\|$ because $\sqrt u\le4$. The total residual has norm at least $\gamma$ by (BCT2), since $W_*\ge I$. Thus $\|\sqrt u CH\|\ge\gamma/4$. The upper bound uses $\|CH\|\le4F$. For sites of a fixed type the traces are identical by periodic translation. Their sum is at most $F^2 D_{e,P}$, giving the norm bound on each. Finally $A_i^2\le \|A_i\| A_i$ gives the last assertion. Empty subspaces incur no errors.

Set $\tau_i=t_i$ on the lower side and $\tau_i=1-t_i$ on the upper side. Define $Z_e=\sum_i(\tau_i-\mathbb E\tau_i) A_i$. Except for a subspace of dimension
$$
           K_e=\operatorname{tr} 1_{\{|Z_e|\ge c\}},
$$
we have $\sum_i\tau_i A_i\ge c I$ on $X$, by using the complementary spectral projection of $Z_e$. We claim
$$
 \#\{\text{positive frequencies in }[a-\epsilon_s,b+\epsilon_s]\}
 \ \le K_a+K_b,\qquad
             \epsilon_s=\frac{c s}{512 F^2}.                          \tag{BCT7}
$$
Write $Q_v=\int v^{-1}|CH|^2$. Then
$$
 Q_{\sigma_-}-Q_\varepsilon\ge\sum_i t_i A_i,\qquad
 Q_\varepsilon-Q_{\sigma_+}\ge\sum_i (1-t_i)A_i
$$
where the right sides use the same integrals on any vector. This follows by subtracting the reciprocal coefficients and bounding the products of denominators by 256.

Let $N$ be the number of positive levels through rank $j$ after folding on this torus, ignoring the two zero entries. This is common to both comparisons, since for $\sigma_-$ the higher bands start at least at $b+\gamma$ and for $\sigma_+$ the lower ones end at most at $a-\gamma$. On the $N$-dimensional span of the lower levels of $\sigma_-$ discard the $K_a$ exceptional directions in $X$. Write a vector as $H=x+y$ with $x\in X$ and $y$ in the farther levels. For $B=Q_{\sigma_-}-Q_\varepsilon\ge0$ we have
$$
 B(x+y)\ge t B(x)-\frac t{1-t} B(y),\qquad 0<t<1                     \tag{BCT8}
$$
by completing the square. Take $t=as/(4F^2)$. The deficit $a^2\|y\|^2-Q_{\sigma_-}(y)$ is at least $as\|y\|^2$, and $B(y)\le F^2\|y\|^2$. Hence
$$
 a^2\|H\|^2-Q_\varepsilon(H)\ge t c\|H\|^2
$$
using $c\le F^2$. The corresponding trial frequencies are strictly below $a-\epsilon_s$ since $tc>2a\epsilon_s$.

For the high levels use the orthogonal complement of the first $N$ levels of $\sigma_+$, also excluding the $K_b$ exceptional directions and working off the static kernel as in (2). Now $B=Q_\varepsilon-Q_{\sigma_+}$, $t=bs/(128 F^2)$. Here $B(y)\le15 Q_{\sigma_+}(y)$ and $Q_{\sigma_+}(y)\ge(b+s)^2\|y\|^2$. Combining (BCT8) with the high form, the coefficient of $Q_{\sigma_+}(y)$ left is at least $1-bs/(4F^2)$. Since $b+s\le F$, the result on the whole trial space is
$$
 Q_\varepsilon(H)-b^2\|H\|^2\ge t c\|H\|^2 .
$$
This puts frequencies strictly above $b+\epsilon_s$. Min–max proves (BCT7), including at $a=b$.

## 4. A trace moment bound

For independent variables $\tau_i\in[0,1]$ and fixed Hermitian matrices $A_i$ in dimension $D_1$, write $Z=\sum_i(\tau_i-\mathbb E\tau_i)A_i$. For integers $r\ge1$,
$$
 \mathbb E\operatorname{tr}Z^{2r}
     \le D_1\big(\pi r\|\textstyle\sum_i A_i^2\|\big)^r .              \tag{BCT9}
$$
Here is a short derivation of this form of the matrix Khintchine bound. The trace of an even power is convex on Hermitian matrices, being the supremum over orthonormal bases of the sum of the corresponding powers of diagonal entries. This follows by scalar Jensen in an eigenbasis with equality in that basis. Introduce independent copies $\tau_i'$ and use conditional Jensen to replace $\tau_i-\mathbb E\tau_i$ by $\tau_i-\tau_i'$. The latter are independent and symmetric. Give them independent random signs, then independent random magnitudes $|g_i|\sqrt{\pi/2}$ of mean one for standard real Gaussians $g_i$, increasing the expected trace again by Jensen. Conditional on the original differences we now need the Gaussian estimate for $G=\sum_i g_i B_i$ with $B_i=\sqrt{\pi/2}(\tau_i-\tau_i') A_i$.

Integration by parts against the Gaussian densities gives
$$
 \mathbb E\operatorname{tr}G^{2r}
 = \sum_i\sum_{l=0}^{2r-2}
    \mathbb E\operatorname{tr}(B_i G^l B_i G^{2r-2-l})
 \le (2r-1)\|\textstyle\sum_i B_i^2\|\ \mathbb E\operatorname{tr}G^{2r-2}.
$$
In an eigenbasis of $G$ each term is bounded by $\operatorname{tr} B_i^2 G^{2r-2}$, using the weighted arithmetic-geometric mean bound on products of powers of absolute eigenvalues with symmetric coefficients $|(B_i)_{jl}|^2$. At $r=1$ it is an equality before summing and applying the norm bound. Iterate and use $\sum_i B_i^2\le(\pi/2)\sum_i A_i^2$ to get (BCT9). Consequently
$$
       \mathbb E K_e \le
       P^3 n_{e,P}\left(\frac{\pi r F^4 n_{e,P}}{c^2}\right)^r.         \tag{BCT10}
$$
These estimates allow overlapping profiles inside a cell. No bound on the rank of multiplication by a site is needed.


## 5. A finite test and upper tail

Take $d=\epsilon_s/8$, $J=[a-2d,b+2d]$, $\sigma=\sigma_*$ in (3) and shifts $1/2$ in (4). All size and clearance requirements follow from $s<\gamma/6$ and (BCT2). Set
$$
     L_0\text{ by (5)},\quad P=2L_0+1,\qquad
     r=\lceil100\log_2(2L_0 F)\rceil .
$$
A sufficient test is
$$
      n_{a,P},n_{b,P}\ \le\ c^2/(16r F^4).                            \tag{BCT11}
$$
Indeed $J_{3d}\subset[a-\epsilon_s,b+\epsilon_s]$. By (BCT7), (BCT10) and (9) the failure probability in (6) is bounded by $2\cdot10^6 F^3 L_0^3 4^{-r}< L_0^{-100}$. As $s\downarrow0$, $P$ grows as a constant times $s^{-2}$ and $r=O(\log(1/s))$. Thus (BCT5) and Section 2 imply success. For an effective version one can take rational **lower** bounds on $\gamma,\beta$ and rational upper bounds on $F,\rho$, and decrease dyadic $s$. With these data the ceilings in (5) and in $r$ can be taken by exact comparisons. Enclose $a,b$ to error below $s/8$ using the phase net and the two forms (26). On the finite grid for (BCT11) count pessimistically by enclosures of radius below $s/8$ for every relevant rank, up to the elementary vacuum bound at $F$. The resulting upper counts still obey (BCT5) with $s$ replaced by $2s$. Each precision test terminates by convergence of the two forms and strict rational bracketing. For an analytic host with elementary coefficients the integrals for these forms can use uniform rational enclosures of the material and reciprocal on smaller boxes. This version does not need any quantitative estimate on the order of a determinant zero.

Theorem L and [the twist argument](twist.md) now apply. Spectral occupation and exclusion follow as in [Theorem E](edges.md). Between $\sigma_-$ and $\sigma_*$ the top of band $j$ moves continuously through $[a-\gamma,a]$, and between $\sigma_*$ and $\sigma_+$ the bottom of band $j+1$ moves through $[b,b+\gamma]$. Full support gives the necessary finite-patch events.

For the upper estimate (BCT3) keep $s$ small and fixed, then let $P\to\infty$. Suppose $n_e(2s)\le C_0 s^\nu$ on both sides. For all sufficiently large $P$, (BCT5) gives the same bound for $n_{e,P}$. In (BCT10) take $r=\lfloor c^2/(16 F^4 C_0 s^\nu)\rfloor$. By (BCT7) the expected count divided by $P^3$ in $[a-\epsilon_s,b+\epsilon_s]$ is at most $2 C_0 s^\nu 4^{-r}$. On the torus this normalized expectation equals the expected trace in a single cell by stationarity under integer translations. The infinite-volume local trace for the **open** interval is bounded above by the liminf, by strong convergence for continuous filters, finite orthonormal tests and Fatou as in (18)–(19). This uses only the coupling by restriction from the infinite sample and translation invariance of the torus law. Taking $\eta=\epsilon_s/2$ proves (BCT3).

## 6. Lower tail by a corrected Bloch packet

Fix one of the two periodic extremes. Let $k_0$ be an attaining phase, $\mathcal P$ the projection onto its full eigenspace of frequency $e$ for the **first-order** $T(k_0)$ in (1), and $U$ a unit vector in it, in the periodic gauge. For each derivative $V_j=\partial_{k_j}T(k_0)$,
$$
                         \mathcal P V_j\mathcal P=0.                   \tag{BCT12}
$$
Indeed $T(k_0+s' e_j)=T(k_0)+s' V_j$ with bounded self-adjoint $V_j$ in the fixed energy metric. The spectral cluster of $e$ stays on one side of $e$ for both signs of $s'$ by the band bounds and (BCT2). For example at $e=a$ all ranks above $j$ are at least $b+\gamma$ even for $\sigma_-$. Its projection varies by $O(|s'|)$ in graph norm by the resolvent contour expansion around the isolated cluster. Project any unit eigenvector onto the new cluster. The expectation of $T(k_0+s'e_j)-e$ in this vector is $s'$ times the old expectation of $V_j$ plus $O(|s'|^2)$, since the zeroth-order operator kills the original vector. A one-sided sign for both signs of $s'$ forces zero. Polarization proves (BCT12).

There exist fixed periodic domain vectors $U_j$ with $(T(k_0)-e)U_j=-V_j U$, by inversion on the orthogonal complement, including the static part. Let $A(x)=\phi(x/L)$ for a smooth compactly supported scalar equal to one on a smaller cube, supported inside the unit cube centered at zero before scaling. Use the trial
$$
 W_L(x)=e^{2\pi i k_0\cdot x}\left(A(x) U(x)
             +\sum_{j=1}^3\frac{\partial_j A(x)}{2\pi i}\,U_j(x)\right).
$$
All terms are in the curl domain, without enforcing any extra divergence constraint. The product rule cancels the terms with exactly one derivative of $A$. The remaining terms all have two derivatives. By periodic local square integrability the norm of $W_L$ is at least $c_0 L^{3/2}$ and its extreme-medium residual is at most $C L^{3/2-2}$ for large $L$. On a patch where all marks differ from the corresponding endpoint by at most $c_2\eta$, the relative pencil residual in the actual medium is consequently $O(L^{-2}+c_2\eta)$. Take integer $L=\lceil C_2\eta^{-1/2}\rceil$ with sufficiently large fixed $C_2$ and $c_2$ sufficiently small. The actual spectral projection to $(e-\eta,e+\eta)$ then captures at least $3/4$ of the squared norm, by the spectral theorem and uniform ellipticity. A cube of at most $(L+2)^3$ cells supports the trial, so the trace there is at least $3/4$ on the event. Under the uniform law its probability is at least $(c_2\eta)^{M(L+2)^3}$. Take expectations and divide by the number of cells, using translation stationarity, to obtain (BCT4).

## 7. Explicit applications

**Proved.** For either smooth host in [the certified examples](examples.md), use $\sigma_-=\sigma_0$, $\sigma_+=(1+d_0/F_0)\sigma_0$ with the respective $d_0$ of Section 2 there and $F_0=2$. Take one draw per cell, with $u_i=(d_0/F_0)\sigma_0$ on that cell. The two edges are $a_0,b_0/\sqrt{1+d_0/F_0}$, where $a_0,b_0$ are the actual positive frequency endpoints of the chosen host gap. The periodic half material scales both by $(1+d_0/(2F_0))^{-1/2}$ from the unperturbed values, giving (BCT2) with some positive rational clearance by strict comparison. Here in Theorem B one may use $F=4$. Both extremes are smooth. Thus (BCT11) terminates and proves localization for the full-cell uniform law. The [gap certificate](../cert/certificate.md) is the computer-assisted input.

For arbitrarily weak contrast one may start with the power theorem or PC-3620, smooth the host periodically by positive approximate identities (e.g. products of Fejér kernels), and retain an interior gap by Section 1 of the packing proof. Uniformly positive trigonometric polynomials suffice. The same argument applies with $F_0$ large enough and smaller positive $d_0$. Moreover for a weak smooth host with gap $(a_0,b_0)$ take $g_*=(b_0/a_0)^2-1$ and $\sigma_+=(1+g_*)\sigma_-$. This gives $a=b$ and strict (BCT2). If $\sigma_-\in[1,1+D_0/4]$, then $1+g_*\le 1+D_0/4$. Indeed use the vacuum comparison at any frequency just below $b_0$ in the gap to find a host frequency at least that frequency divided by $\sqrt{1+D_0/4}$ and at most $a_0$. Thus $\sigma_+\le(1+D_0/4)^2<1+D_0$. The conclusion includes localization on an occupied interval across the meeting frequency for uniform one-cell marks. The parameter $g_*$ is specified by two computable reals, and the spectral conclusion persists on a small open neighborhood of this parameter. To see persistence above $g_*$, keep the single-site profiles and midpoint in (4) adjusted to the new parameter, but keep $J,d,F,\rho,M,L_0$ fixed. The margin from $J_{3d}$ to the tested levels on the good event in (BCT7) is at least $3d$. The bounded weight change is arbitrarily small uniformly in all marks, so the pencil norm argument of (8) preserves (6) and (3). The common-mark bands still traverse $J$ by continuity and overlap, giving occupation. Below $g_*$ one must exclude the reopened gap from the occupation assertion.

