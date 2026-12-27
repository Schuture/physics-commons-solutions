# Two-sided density of modes with fully independent displacement of every sphere

**Theorem R″ (proved).** This result has **no periodic or layer input, even in its proof**. Use the unscaled Poisson parent process specified in [P, Section 2](packing-poisson.md), of minimum separation one and covering radius two. Keep all parents. Place the two balls of (J1) at each with $h=1$, independent uniform orientations, independent uniform displacement vectors for **every ball**, radius $1/20$, permittivity $1+D$ in air and permeability one. This is the completely unmodulated isotropic law used for comparison in [C′](jitter.md). There are no anchors in the law. It is stationary and mixing, has no periodic subset of centers and admits no bounded-displacement matching to a periodic set, by the first-stage patches and continuous coordinates of [J, Section 2](pairs.md). The parent packing uses all the stages of P and has a fast local approximation by finite-range processes. We do not assume it has finite range of dependence.

Write $\omega$ for frequency in cycles per **unit parent separation**, and $\nu_*$ for the expected positive Maxwell count measure per that unit volume, defined by the local trace in O. For every fixed $0<D\le 2^{-4096}$, for all sufficiently large even integers $U$, put $h=U^{-324}$. Then
$$
     h^2e^{-U^{1010}} |I|\ \le\ \nu_*(I)\
               \le h^2 U^{9000}|I|,\qquad
       I\subset(h/2,4h)\ \text{Borel}.                              \tag{RB1}
$$
The bounds hold also when $D$ decreases with $U$ subject to $U\ge D^{-22}$ and the same cap. The scalar in (DB4) is very small, which is one reason for the cap. In particular $\nu_*$ has a density bounded above and away from zero on each compact subinterval of some $(0,\omega_0)$. Consecutive even integers give overlapping intervals there. The **same law** is used as $U$ changes. Moreover for the scalar static effective permittivity $c$ of this law in (24),
$$
    \nu_*((0,\omega))=
        \frac{8\pi}3 c^{3/2}\omega^3
               \big(1+O(\omega^{1/27})\big)
                       \qquad(\omega\downarrow0).                  \tag{RB2}
$$
This sharper coarse count does not follow by integrating the loose density bounds. Both statements concern the **mean** spectral measure. In particular, a bounded density of that measure is compatible with either localized or nonlocalized states. No localization in the unmodulated medium is inferred.

The proof uses [the gap-free estimate R′](local-inverse.md) and the auxiliary distributions and count comparison in [D″](implant.md), but replaces the screening argument in (DB10). The replacement bounds a **rank loss** localized to an interface. It allows arbitrary exterior volume without requiring any localization outside or inside the modification. [Tests of the rank comparison and powers](../code/boundary_rank.py) and [output](../data/boundary_rank.log) are separate from the proof.

## 1. Rescale, and create the small-box count difference

For the proof, scale the pitch from one to $h$ in conventional units and use
$$
         J=[1/2,4],\quad F=8,\quad d=U^{-1},\quad
         M_c=1,\quad l=U^{-32},\quad Q=I .
$$
Thus $\omega=hf$, where $f$ is frequency in conventional units. Use no change of coordinates of the parent process except this scaling. We take $U\ge\max(2^{10000},D^{-22})$. All size estimates below hold for sufficiently large $U$. These choices obey the conditional version of R′, including $hF\le D^6$, $d\le D$ and the length integrality in O ($1/(32h)$ is integral for even $U$). Its proof on this larger $J$ uses the response on $J_{2d}$, where $2d\le f\le F$. The volume comparison (9) used for the coarse bound there remains valid since the ranks are still bounded by the count through $F$. This gives (RA1) in these units.

On a large untwisted torus of odd integer side $P$, formed by ordinary restriction of the random medium, take a concentric torus of odd side $B=U^3+1$, $P\ge4B$. Both are restrictions about a conventional cell center, and we can use any such subcube lying inside the large cube. Use the modification on the central cube of side $B-20U$ from [D″, Sections 1–2](implant.md), with **no visibility decisions to change** and no flattening. The extra anchors and (DB2) only specify two distributions absolutely continuous with respect to the iid coordinates within this finite region. The material outside is the ordinary law. Use the same common minus vectors at both endpoints and interpolate in the selected plus vectors. The domination (DB5) holds at each interpolation time. The endpoint laws satisfy the conditional density hypothesis of R′, including for a cut of a selected triple since the conditional bound is $3/\epsilon$ with $\epsilon=2^{-16}$ and persists under marginalization.

For their two homogeneous auxiliary interior laws use the stopped stage $n=\min\{k:2^{6k}\ge U\}$ in (DB3). We have uniformly
$$
                   c_1-c_0\ge b D^3\ge U^{-1/6}.
$$
Indeed (DB4) gives $b=b_0/2>2^{-2000}$ by direct substitution. The discarded tail $2D^4/(1-D)$ is smaller than $b_0 D^3/2$. Finally $D^{22/6}\le b D^3$ under the cap. The effective response at third order is from the full longitudinal projection and is evaluated in (DB2)–(DB4) on three actual displacements.

Equations (DB7)–(DB9) apply to this rescaling. To specify all scale requirements, the stopped dependence radius in microscopic units is at most $U^2$ since $2^{6n}<64U$ and $S=2^{128}$ in (DB4) is fixed. Use [the static estimate (Q5)](power-static.md) on tiles of side $U^{36}-2$, with $U^{256}$ tiles per axis inside a mesoscopic cube, measured before removing the one-unit margins. This gives $U^{256}U^{36}h=l$. No lookup or phase error is present. The stationary norm bound (Q4) uses $512D\ll1$ here. With (P2) and the parity bound of [O, Section 2](collars.md) the failures of (Q6) on the specified interior cubes in Section 3 of D″ have total probability $o(1)$, since there are at most $(B/l)^3\le8U^{105}$ cubes. As there the uncovered boundary fraction is $O(U^{-2})$. The Fourier truncation $K=8U^{1/8}$, $\tau=U^{-1/8}$, has $Kl+U^{-12}=o(\tau^2)$, $BF\to\infty$, and $F/300<f\le F$ throughout $J$. Thus the relative error in (DB9) is $O(U^{-1/4})=o(U^{-1/6})$. It follows with probability $1-o(1)$ that simultaneously for $f\in J$,
$$
                N_1^B(f)-N_0^B(f)\ge c_* B^3 U^{-1/6},             \tag{RB3}
$$
where $c_*>0$ is fixed. The counts are of positive modes strictly below $f$. In particular neither this statement nor its probabilistic input uses a gap.

## 2. Comparing compressions in arbitrary exterior volume

Let $\mathcal V$ be the central cube of side $B-20U$ enlarged by one at each face. At fixed $f\in J$ use the two untransported endpoint inverses $G_j^i$ and compressions $R_j=1_{\mathcal V}G_j^0 1_{\mathcal V}$, $j=B,P$, $i=0,1$ as in (DB10)–(DB12). Almost surely all four inverses exist. Except on an event of probability $o(1)$ uniformly in $f,P$ (no simultaneity over frequency), their restrictions from the $B$ cube to that cube have norm at most $U^{50000}$. Indeed union bound (RA2) on at most $4 B^6$ pairs, at threshold $U^{40000}$, then sum block norms. This works for the restriction of the **large** inverse as well. It is the use of two peaks in (RA5) that avoids an exponential weight loss over the distance between cells.

On this event we have a decomposition into self-adjoint operators
$$
 R_P-R_B=E+K_1,\qquad \|E\|\le U^{-300000},
       \qquad \operatorname{rank} K_1\le C B^2 U.                   \tag{RB4}
$$
Here is the proof. For an arbitrary source on $\mathcal V$ of norm at most one, the difference $u$ of the two initial fields satisfies $(D_{\rm op}-fW_0)u=0$ **throughout the interior** of the $B$ cube, by cancellation of the identical sources. Its norm there is at most $2U^{50000}$. Use the shell $\mathcal S$ where a cutoff changes, from one on radius $B/2-4U$ to zero at radius $B/2-4U+1$ with unit slope. Let $\mathcal S_i$ consist of all closed conventional unit cubes meeting its maximum-distance $i$ neighborhood for $0\le i\le U$. All lie inside the $B$ cube.

On each cube of $\mathcal S_{U-1}$ impose the Fourier conditions of (CB4)–(CB5) in [the count proof of C](core-count.md), on $u$, using concentric triple cubes of side three, cutoff of slope one and fixed momentum cutoff $10^6$ in cycles. These are linear conditions on the source with total codimension at most $C B^2 U$ since $F=8$ is fixed and there are at most that order of cubes. The estimate preceding (CB5) works on unit cubes with $F=8$ as an upper bound on both frequency and slope, and with zero residual here. In detail $\operatorname{div}(W_0 u)=0$ on each triple cube, so after cutoff the divergence contains just the cutoff derivative. The curl has the same extra term and $D_{\rm op} u=fW_0 u$. Pair the two fields on the high Fourier modes exactly as there. The local bound is $100F/10^6$ times the triple-cube norm, in the weighted metric. By overlap 27 we obtain
$$
        \|1_{\mathcal S_i}u\|_{W_0}
                \le \tfrac12\|1_{\mathcal S_{i+1}}u\|_{W_0}
                    \qquad(0\le i<U).
$$
For the containment, translating a point witnessing the first cube's membership by at most one in each coordinate witnesses the neighboring cube's membership. Thus the norm on $\mathcal S$ is at most $4U^{50000}2^{-U}$. Multiply by the cutoff and invert on the $B$ torus. The commutator has norm at most one and the cutoff is one on $\mathcal V$, giving
$\|1_{\mathcal V}u\|\le4 U^{100000}2^{-U}\le U^{-300000}$.
This holds on the common kernel of the conditions. Compose the difference with the orthogonal projections onto this kernel and its complement on the source side, then take the self-adjoint parts of the two terms. This at most doubles the rank and proves (RB4). It is important to use the **source difference equation** here. An inverse compression by itself can have a noncompact static part.

## 3. Relative count with the rank error

Use the identical pullbacks supported in $\mathcal V$ from Section 5 of D″ for the parameter path, and the signed count of (DB12). At fixed $f$ write
$$
             H(R,t)=\begin{pmatrix}-R&I\\I&-f\Delta_t\end{pmatrix}.
$$
The proof on the parameter rectangle in D″ goes through for interpolation of $R$ first from $R_B$ to $R_B+E$ and then linearly to $R_P$. For clarity, the kernel stays finite and isolated whenever present. The compact or finite-rank part of $R_B$ does not matter for this assertion, and its remaining part has norm $\le4/f$ as in (DB12), to which a norm $U^{-300000}$ can be added since $f\le4$ and $\|\Delta_t\|\le.01$. The further perturbation has finite rank. The edge $t=0$ remains invertible and (DB13) still identifies both physical edges with their differences of positive counts.

On the edge $t=1$, $H(R_B,1)$ is invertible with inverse norm at most $U^{200000}$. Indeed use the formula after (DB13) for $(I-f\Delta_1 R_B)^{-1}$, the two $B$ inverse bounds and the transport factor four. Solve for the first variable by eliminating the second in the two equations and then recover the second with $R_B$, costing at most two factors $1+\|R_B\|$ in addition. The portion adding $E$ is therefore invertible. On the remaining part the signed count has absolute value at most $\operatorname{rank} K_1$. To verify this last assertion, relative to the invertible operator at the start of this part we add $v$ times an operator of rank $r$, $0\le v\le1$. Factor the perturbation through $\mathbb C^r$ and eliminate with the starting inverse. The finite determinant has degree at most $r$ and equals one at zero. Each zero has order at least its kernel dimension by column expansion as in (DA6). Only such zeros can contribute, and the local signed change at each is at most its kernel dimension by the isolated spectral cluster. Both endpoints are invertible. Summing gives the assertion.

Consequently
$$
  |N_1^P(f)-N_0^P(f)-(N_1^B(f)-N_0^B(f))|
          \le C B^2 U=o(B^3U^{-1/6}).                               \tag{RB5}
$$
This suffices with (RB3). In particular the absolute count difference on the large torus is at least one with probability at least $1/2$ at each target frequency for sufficiently large $U$. The use of isolated spectral clusters rather than negative full-space ranks avoids subtracting infinities.

Section 6 of D″ now applies directly. The velocity over the interpolation has absolute sum bounded by $100F$ times the trace of the local projection on $\mathcal V$, and (DB5) is uniform in the interpolation parameter. Thus (DB15) and the disjoint-cube sum prove the lower bound $e^{-U^{1010}}$ per unit volume per frequency in the scaled problem. In the passage to infinite volume use continuous filters as in Section 5 of the count proof of C with the identity coordinate map. This needs only the local trace estimate (18), not localized states. Conditional (RA1) gives the other side. Under rescaling the per-volume measure in conventional units is $h^{-3}\nu_*(h\,\cdot)$, which gives both factors $h^2$ in (RB1). Strict inequalities for smaller open intervals suffice for Borel domination by regularity.

## 4. Leading count in the same law

Take now the original independent displacements throughout, with no auxiliary anchor rules. Use the same stopped-stage effective scalar, denoted here by $c_n$ for the original law. On a torus of **arbitrary** large odd side $P\ge4B$, (Q6) with $\sigma_0=c_n$ fails on an expected fraction at most $e^{-U^{2/5}}$ of mesoscopic cubes by the proof in Section 1. Every conventional unit cell is cut from the actual material and admits that test, including cells at the outer seam. We use an expectation of fractions, with no union bound over $P$. Thus except with probability $U^{50} e^{-U^{2/5}}$ the failed fraction is at most $U^{-50}$. Apply (DB7)–(DB9) with $B$ replaced by $P$, using just this fraction bound on the exceptional cubes. This time take
$$
              \tau=U^{-6},\qquad K=F U^6 .
$$
The normalized rank cost divided by $F^3$ in (DB7) is $O(U^{18}U^{-50}U^{12})=O(U^{-20})$. In (DB8) use $Kl+U^{-12}=O(\tau^2)$, sufficient for the stated inequalities with fixed larger constants. The discarded magnetic norm squared is $O(\tau^2)$ and $Fl=o(\tau^2)$. The lattice ball count leaves a boundary term $O((PF)^{-1})$ that disappears in the torus limit. Uniformly on $J$ the normalized count below $f$ is
$$
           \tfrac{8\pi}3 c_n^{3/2}f^3+O(U^{-12}+(PF)^{-1})
$$
in expectation, since (9) bounds the normalized count even on failure. The rank estimate for the exceptional cubes only uses their total volume, not their location.

Also $|c-c_n|\le C U^{-12}$. To see this, compare the primal and dual expectations on a cube of side $U^{36}-2$ in microscopic units. The stopped and full samples there agree except with probability at most $E_n(2U^{36})$ of (P2), which is smaller than $U^{-12}$. Both energy matrices lie between zero and two. By (Q5), applied in the stopped law, and the stationary lower bounds (24) for the two tests in the full law, this bounds $c$ above by $c_n+O(U^{-12})$ and $c^{-1}$ above by $c_n^{-1}+O(U^{-12})$. This proves the comparison since both lie in $[1,2]$.

The passage to the positive count down to zero can be made first on compact intervals away from zero with continuous filters, using (RA1) at $f$ in the interior. A possible tail near zero is uniformly negligible. By (2), vacuum comparison bounds the per-volume positive count below $\epsilon$ on these tori by $C(\epsilon+P^{-1})^3$ from the Fourier ball. For the infinite-space bound on $(0,\epsilon)$ first exhaust by continuous filters supported strictly inside that interval and use the torus limit. Thus there is no contribution of the static kernel. This gives the displayed formula with $c$ for the infinite positive measure and, on rescaling, (RB2) since $U^{-12}\asymp \omega^{1/27}$ for $\omega\in(h/2,4h)$. Finally $(1+2/U)^{324}<2$ for $U$ sufficiently large, giving the overlapping coverage claimed in (RB1). This proves the theorem.

**Also proved.** In conventional units of C′, possibly with L′, the **independent** comparison on $F/400\le f\le7F/8$ satisfies
$$
          \left|\nu_{\rm ind}((0,f))-\tfrac{8\pi}3 c_n^{3/2}f^3\right|
                         \le C F^3 U^{-12}.                         \tag{RB6}
$$
Only Section 4 is needed. Take the pitch $h=1/(M_c U^{324})$, $l=1/(M_c U^{32})$ of that design and $F=16 U^{97/200}$. The tiles in microscopic units and the local failure bounds are unchanged. In the last count argument $Kl\le U^{-25}$ and $Fl\le U^{-31}$. All lattice and rank terms already allow a factor $F^3$. Use the ordinary $c_n$ of independent jitters at that stopping stage, which is $c(0)$ of (DC5). Continuous-filter passage can equivalently bracket any cutoff strictly between $F/400$ and $7F/8$ by nearby cutoffs and take one-sided limits. For the indicated endpoints one uses the same proof on $[F/500,F]$ with the fixed lower-ratio constant changed. This also avoids any appeal to absence of atoms.

**Numerical.** In the finite rank check, a random perturbation of rank ten changed one relative increment from 12 to 17. The change of an increment need not vanish when an interface has only a rank bound. Only the inequality (RB5) is used. The small matrix experiment checks the sufficient small-norm condition $\|E\|\|H^{-1}\|<1/2$ on the other term. An exploratory tolerance of $.001$ on this product was too tight for those toy inputs.
