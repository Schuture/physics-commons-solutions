# Localization with vanishing wall fraction and full leading mode density

**Theorem C″ (proved).** Fix integers $M\ge1$, $m\ge3$, $q\ge0$, put $\beta=20+1/M$, $j=m+q$, and take sufficiently small $\delta>0$. The following modification of [C′](jitter.md) has **both** a localized window and an asymptotically full density of modes on that window. Compare to the isotropic packing with independent displacements on exactly the same parent pairs. The two laws admit a coupling in which the whole material around a prescribed observation point is **identical**, with probability tending to one, on a radius much larger even than the upper bound on asymptotic tail length. This statement allows large eigenfield prefactors and a large core. Nevertheless, a fixed input to the two media has different long-distance transport. These are uniform physical pulses with no use of the sample realization in preparing the input.

Here are precise conclusions, with conventional length unit as in C′ and parameters in Section 1.

* The contrast, stationarity, mixing, absence of periodic subsets of centers, small bounded individual displacements, joint independence through $2m-1$ individuals given the parent data, and the exact match of dielectric and point statistics through that order are as in C′. All pairs are kept. The permittivity is $1+D$ on the identical radius-$h/20$ balls, one elsewhere, with $\delta/12\le D\le\delta/6$. There is no fixed periodic set of sites. The long-range design in high joint probabilities persists.
* For $J=[f'-d,f'+d]$, $2d/f'=\Theta(\delta^{\beta j})$. On $J^\circ$ almost surely the Maxwell spectral subspace is pure point, the whole interval is occupied, and the eigenfield and expected dynamical exponential length bounds in wavelengths are $O(\delta^{-\beta j})$. Equations (CA2), (CA4), (DA1) and (DB1) hold with the new parameters. In particular the expected local spectral measure $\nu$ has a density bounded above and away from zero almost everywhere on $J^\circ$, for each fixed design.
* Let $V(I)=8\pi\int_I f^2 df$. On **every open interval** $I\subset J^\circ$ of width at least $d/n_1$, including the entire window,
$$
 \begin{split}
      \nu(I)/V(I)&=1+O(D+1/K),\\
      \nu_{\rm ind}(I)/V(I)&=1+O(D+U^{-10}),\qquad
                           K=\Theta(\delta^{-j/(32M)}).              \tag{TA1}
 \end{split}
$$
Here $U,K,n_1$ tend to infinity. The first estimate also holds for the count per volume on the finite tori of C, simultaneously in all such intervals and twists with the success bound in (CA3). The motion estimate of (CA4) is for the designed law. In particular both mean counts divided by the vacuum count tend to one. This is an interval estimate with a resolution limit, separate from the two-sided bounds (DB1) on all Borel sets.
* There is a stationary coupling in which the two materials, including all centers and individual displacements contributing there, agree on the **whole cube** of radius $r_*=A/(100K)$ about zero, with probability at least $1-1/(5K)$. Here $d r_*\to\infty$. The unmodulated side of this comparison may even use a finite-range parent process with an extra error $e^{-U^{2/5}}$. This extra claim is about equality on the cube.
* In the infinite media the pulse estimates (CB8)–(CB9) hold with $w=A/n_1$, with failure probability in (CB9) at most $1/K$. Initial directed transport (CB10) holds through time $n_c A/(500K)$. For finite physical samples with radii $4b$, the assertions of [P′](drive.md) hold, including (PA1)–(PA2) simultaneously over $2000A\le b\le U^{5/4}/2$, with the same improved failure bound for (PA1). For the one-period drive, take the shorter time for the initial propagation comparison just specified. The radius $U^{5/4}$ greatly exceeds $A$. By the common-cube result even the drives and all other experiments supported there cannot generally distinguish the samples before the field sees an exterior difference.

Thus it is possible to let the designed rule operate on an asymptotically negligible volume fraction. The cost in this version is a larger block side for the same window exponent, and the guaranteed tail exponent describes decay **after** the block scale. A [finite-range variant](finite-range.md) gives a separate result on any prescribed finite size range. [Scale checks and small tests](../code/thin.py) with [output](../data/thin.log) accompany both proofs.

## 1. Parameters

Use the arrays, $F,f',U,M_c,h$ and bias lookup of [L″](caps.md) and C′ with $M_0=2M$ and $\beta_0=20+1/(2M)$. The core scalar is still $c=c(0)$. Let $\bar d$ be the **packing** half-width there. Set
$$
 \begin{gathered}
 n=\log_2 U,\quad K=2^{\lfloor n/(32 M\beta_0)\rfloor},
 \quad n_1=nK,\quad \bar d=2^{-26}U^{-103/200},\quad d=\bar d/K^{16},\\
 A=1+2^{100} n_1^{10}/d,\quad b_0=(A-1)/(2^{11}K),
 \quad v=b_0/8,\quad L=A-2b_0 .                                    \tag{TA2}
 \end{gathered}
$$
Use $b_0$ for the $b$ of (CA1), reserving $b$ for sample size. Use exactly the construction in C, Section 1 and C′, Section 3, with these dimensions and zero bias throughout each new core. The physical field equation, law (DC2) outside the cores and the rule of placing the cores are unchanged. Keep the original raw-input truncation stage of Q in the auxiliary tests, distinguished from the new $n_1$.

All integrality conventions of C hold since $U$ is the power of two of (LA6) and $d^{-1}$ is a power of two divisible by $2^{14}K$. For fixed parameters take $n\ge 2\cdot10^6$ sufficiently large, so $K\ge8$. We have
$$
 \begin{gathered}
  K\le U^{1/656},\qquad n_1^3\le U^{.01},\qquad
   A\le U^{.56},\qquad U^{-1}\le d\le\bar d,\qquad
   K d v=2^{86} n_1^{10}\le U^{1/5},\\
  d/F=2^{-30}/(U K^{16}),\qquad
  U=\Theta(\delta^{-\beta_0 j}),\quad
  U K^{16}=\Theta(\delta^{-\beta j}).                               \tag{TA3}
 \end{gathered}
$$
For the side inequality use $\log_2 A\le127+10\log_2 n+(.515+26/656)n$. The last power follows from $\beta_0(1+16/(32M\beta_0))=\beta$. In particular the conventional side is of order $\delta^{-97\beta_0 j/200}$ wavelengths and the width in $f$ is of order $\delta^{(\beta-97\beta_0/200)j}$. The width in squared frequency has exponent $(\beta-97\beta_0/100)j$. The block side in wavelengths is of order $\delta^{-(\beta+10/(32M))j}\log^{10}(1/\delta)$.

## 2. Statistics

In expectation the wall and the whole design still have zero mean bias, since whole unit arrays are removed from a block in a number independent of the symbols. The one-group calculation (DC2) therefore gives the same coincidence of laws up to order $2m-1$ as in C′. Use the transport coupling after (DC6), taking the uniform law identically when the bias is zero. For mixing use C, Section 2 with the new finite block side and shift range. Nothing there requires a uniform lower bound in $\delta$ on the wall fraction. The first distinction at $2m$ and (M1),(M8) still hold. Indeed the signed-measure errors in (DC8)–(DC9) multiply bounds proportional to $V=C_0$ and $D_*$ there, respectively, which need only be positive for each design. Positivity of both follows from a nonconstant bias on the block grid by (N1) and the trilinear loss formula of (M9). The comparison is made with those **same** factors in the main term, so they may tend to zero. The support and derivative estimates use $M_c h=U^{-324}$ and $12U^{-400}$ as before.

Here is a check that even the fixed-error obstruction (N2) at $\rho/10^5$ for $e_{\rm cmp}$ in C persists. Averages of the raw response alone need not work since the wall fraction
$$
                     \theta=1-(L/A)^3
$$
now tends to zero. Take the two runs in C, Section 2, with arbitrary offsets. Clip the response and a hypothetical approximant to the interval containing the wall responses, $[\lambda-\eta,\lambda(1+20\rho)+\eta]$, using $\lambda$ of (DC6) and $\eta=U^{-12}$. Subtract the clipped core value, then apply $H(x)=\operatorname{sign}(x)(|x|-\rho/10^5)_+$. Both transformed functions are **zero on the cores**, if the original approximation was within $\rho/10^5$. Their discrepancy there therefore costs nothing in an average. The transformed wall values have absolute value at most $21\rho$ and the two run averages still differ by at least $\theta(\rho/9-2\rho/10^5)$ by (N1) and the lookup errors. Throughout the change of variables in N, Section 6, the normalized Jacobian differs from one by at most $7\cdot10^{-6}$ as in C. Thus the two averages could differ by at most
$$
              2\theta(\rho/10^5+7\cdot10^{-6}\,21\rho)
$$
in the limit along growing runs, since transformed periodic averages have the same limit. This contradicts the preceding bound. The vanishing wall fraction does not make the comparison material uniformly approximable by such a strained periodic medium.

Fix the image of the origin under the phase map before the auxiliary flattening. It is uniform modulo block side, independently of offsets and labels, as in C. The probability that it lies in a core with distance at least $A/(40K)$ from each face is
$$
        \left(1-\frac1{1024K}-\frac1{20K}\right)^3\ge 1-\frac1{5K}.
$$
By the derivative bound on the phase map the entire physical cube of radius $r_*$ enlarged by one maps into this core. All parent markings affecting the smaller cube use only anchors in this enlargement, hence the two materials and marked centers there coincide under the coupling. This uses no gap information. Also $dr_*\ge2^{100} n^{10}K^9/100$. For the finite-range independent version stop the parent law after the stage of Q. On the needed region the probability of any change is at most $e^{-U^{2/5}}$ by (P2), since $A\le U^{.56}$ and $h^{-1}\le U^{331}$. A radius $U^2 h$ suffices to determine the stopped material near each point, by the raw-input bound after (P2). Thus it is independent across sets farther than $2U^2 h$ apart.

## 3. Localization through the thinner relative walls

The starting clearance now available for the wall rule is **larger** than the one used for the final localization window. In (CA7) use the wall-only gap $2\bar d$ on the original larger interval. This is the same (O4) test for the arbitrary axis words as in C, with the unchanged local conditions and $T\le U^2$. In the strip comparison use exponent
$\widehat d=K d\le\bar d$
and require $\|G\|\le e^{\widehat d v/64}$. Leave $w_T$ with the exponent $d/16$ of the smaller window. Here $T$ is the conventional radius of the testing cube, and $G$ the actual inverse in C. The estimates there give the remote norm
$$
              (2/\widehat d)e^{-2\widehat d v}\|G\|^2\le e^{-\widehat d v}
$$
and the contribution from sources in the side-$3A$ central region is at most
$e^{\widehat d v/64}e^{-d(T-3A/2)/16}\le e^{-\widehat d v}$,
since $\widehat d v=d(A-1)/2^{14}$. The $7v$ margins and unit cutoff conditions are unchanged. The failure bound for the two tests is
$$
           e^{-U^{2/5}}+2U^{4000}T^{12}e^{-\widehat d v/64}
                                     \le e^{-\widehat d v/128}.
$$
These use (TA3) and the true $+$ law. Consequently the conclusion (CA7) holds with $d$ by $\widehat d v/512\ge d A R/2^{32}$ for $R\le63$. Replacing $\bar d$ by $d$ **also** in the strip comparison without using this extra clearance would not have justified that rate.

Nothing beyond this step of C, Sections 3–6 uses the ratio $v/A$. The full induction (CA8)–(CA11) now uses $d$, including in the weight and resampling. The inverse probability and conditional estimates (O3),(I2)–(I9) require $d\ge U^{-1}$, $d\le D$, $2d\le f\le F$ on the enlarged window, (J2) and the pitch bounds, all consequences of (TA3) and L″. The rate budget in (CA9) uses $dA\ge2^{100} n^{10}$. The enlargement factor in the physical separation proof of C is still $A$, and $A\le U^{.56}$. These checks give (CA2), the pure point and tail assertions and (CA4). In the clipped level motion sum take $|I|\ge d/n_1$, since $\log(n_1/d)\le 2\log U$ still fits in the motion estimate. The proof of (DA1) uses (CA10) at this $d$, without any other change. In D″, the auxiliary-law inequality uses the adjustment in L″, Section 6 with L′, Section 5. The exponential error in (DB10) still holds since $dU\ge U^{.45}$ for large $U$ even after division by $K^{16}$, and $A\le U^{.56}$ suffices for the margins. Thus (DB1) also holds. In particular this new interval is occupied. The argument for occupation of the larger band $(0,F]$ in C′ by first-stage patches is unaffected.

## 4. Resolving the count and pulse

In [the count comparison](core-count.md), use $n_1$ in place of $n$ everywhere in Sections 1–4, including the shell trims, codimension budgets and number of local Fourier cutoffs. Take $a\ge d/(2 n_1)$. The good-block estimate (CA6) and (CB1) use the same local biases and $A^3\le U^2$. The checks special to the new scale are as follows.

* $La\ge 2^{98} n_1^9$ and $a/f_*=O((UK^{16})^{-1})<n_1^{-3}$. Thus the shell trims and radius $A/n_1$ in (CB2) suffice, and the bad-volume codimension fraction costs less than $1/n_1^2$. In (CB4) use $Ad\ge2^{100} n_1^{10}$.
* For (CB5) now $a/F\ge 2^{-31-n}K^{-16}/n_1\ge U^{-2}$. The iteration coefficient $\alpha_{\rm CB}=600/(10^5 n_1^2)$ gives $\alpha_{\rm CB}^{n_1}\ll U^{-2}/n_1^2$. The inhomogeneous term still costs at most half the desired $a/(F n_1^2)$. In (CB6)–(CB7) use $10^7 U^{-5}+10 F U^{-4}<a/n_1^2$ by (TA3). The wall exclusion persists with surplus.
* Replace $\varphi$ in (CB3),(CB7) by $(1-1/(1024K))^3$. Then the actual $(L/A)^3$ differs from this by less than $1/n_1^2$. The exceptional-event cost for the mean passes to the infinite-volume trace as in Section 5 there using $d\ge U^{-1}$ and $n_1^3\le U^{.01}$.

The resulting error is at most $50(D+1/n_1)$ about that new $\varphi$. This proves the first line of (TA1). For the independent comparison use (RB6) in [R″](independent.md) twice, at the two ends. The window lies in $[F/400,7F/8]$ by the center range (LA6) and (DC6). The relative cost of these two errors is $O(U^{-12}F n_1/d)=O(U^{-10})$ by (TA3). The leading coefficient is $c(0)^{3/2}=1+O(D)$, as claimed.

Finally take $w=A/n_1$, $R=U^{5/4}$ in the pulse argument there and in P′. Then $w\ge U^{103/200}$ and $dw\ge2^{100}n_1^9$. The integrated residual in (CB8) decreases under these two lower bounds exactly as there. The common cube of Section 2 covers the initial support, its translates through $A/(500K)$ and the small enlargements used in (CB10), since $w=A/(nK)$. The homogeneous successful test of (CB8) thus suffices on that cube. Use the common-cube probability in place of the forward clearance calculation in Section 6 there. The extra failure probabilities $U^{-400}$ for the homogeneous event and $U^{-100}$ in (PA6) have sum below $1/(5K)$. The rest of the cutoff, preparation, leakage and exterior estimates there use $A\le U$, $d\ge U^{-1}$ and $d A\ge 2^{100}n^{10}$, so apply without change. This proves all the claims.
