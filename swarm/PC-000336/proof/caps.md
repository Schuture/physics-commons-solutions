# A normal-incidence gap throughout the tuned vertical stack

**Theorem L″ (proved).** The conclusions and table of [Theorem L′](shorter.md) hold also with
$$
                 \beta=20+1/M_0,\qquad M_0=1,2,\ldots .
$$
The optional short conventional period of the first random crystal is now of order $\delta^{-17/2-7/(32M_0)}$ wavelengths. This includes the choice $M_0=1$ giving exponent 21 for relative width. The onsets are not uniform in $M_0$.

The cost in horizontal length in L′ was controlled by the *smallest* possibly resonant vertical parameter $p$. There we avoided vertical resonances near zero by shifting all the indices at once. Here a repeated part of **every** reflector also reflects at normal incidence. Between these parts we choose a phase spacer. For the intended oblique incidence it gives a large trace. For normal incidence the spacer ensures expansion of a common cone. A separate calculation near the Brewster condition allows the oblique trace excess to go to zero in a controlled manner.

Throughout take $\alpha=1/(32M_0)$ and use [the layer lemma at arbitrary fixed order](all-orders.md). Use the same $H,b,L_*,J_0$ as L′ and the new parameters
$$
     R_s=17/2+7\alpha,\quad g=\rho^{20+16\alpha},
          \quad\tau=\rho^{20+18\alpha},\quad a=c_0\rho.             \tag{LB1}
$$
Here $c_0>0$ will be a sufficiently small fixed constant. The variable $p$ and two channels are exactly as in [Part II, (B4)–(B6)](power-channels.md). We construct the word $B$ and the words $D_\pm$ of [N, Section 2](nonperiodic.md) anew. No material shift is needed. We first give the design and estimates in the two uncorrected channels
$$
        (u,r)=(1,p-t),\qquad (u,r)=(t,p/t-1).
$$
In each oscillatory layer $t>p$, let $k_t=\sqrt{t-p}$, $z_t=u/k_t$. On a length $\ell$ the transfer in the given two coordinates is
$$
       \begin{pmatrix}\cos(k_t\ell)&z_t\sin(k_t\ell)\\
                    -\sin(k_t\ell)/z_t&\cos(k_t\ell)\end{pmatrix}.
$$
The length $\pi/(2k_t)$ is called a quarter wave for $p$. All transfers, including corrected ones, are real of determinant one.

## 1. A normal reflector and the oblique basis

Put $x=2+\rho$, $x'=2+\rho/2$. A pair at normal incidence consists of the quarter waves for zero in $x,x'$, in that order. Denote its matrix at a general parameter by $G$. Use $k=\lceil K/\rho\rceil$ pairs as a normal reflector, for a fixed large $K$. Constants in the proof may depend on $K$ except where specified. At zero in the first channel
$$
                  G=-\operatorname{diag}(\sqrt{x/x'},\sqrt{x'/x}).
$$
Thus $G^k$ expands the first direction by a factor at least $\exp(K/10)$ for small $\rho$. We always describe normal incidence in the original, first-channel ordering. At zero the second system is exactly the first after undoing its swap with a sign in (B5); this is a fixed orthogonal conjugation. We also divide the second coordinate in the first ordering by $\sqrt2$, so the transfer at $t=2,p=0$ is an ordinary rotation.

For a chosen target $0\le q\le2$ use a different normalization in its specified channel. Put
$$
       A=x-q,\qquad s=\max(\rho,|1-q|),\qquad
       R(\phi)=\begin{pmatrix}\cos\phi&\sin\phi\\-\sin\phi&\cos\phi\end{pmatrix}.
$$
Divide the first coordinate by $z_x(q)$. A length in material $x$ acts at $q$ by $R(\ell\sqrt A)$. We use this basis **frozen at $q$**. For any partial power $0\le i\le 2k$,
$$
      \|G(q)^i\|\le C_K,\qquad
      \|G(q)^i\|\le1+C_1\rho\quad\text{if }3/4\le q\le5/4 ,         \tag{LB2}
$$
where $C_1$ is independent even of $K$.

Here are details including the grazing regime $q$ close to two. The ratio $z_{x'}/z_x$ is bounded above and below by constants. When $q\le 2-c$ for fixed $c>0$, it is $1+O_c(\rho)$, giving the first bound by multiplication. On $[3/4,5/4]$ the single pair differs by $O(\rho)$ from a rotation of angle $\pi\sqrt{(2-q)/2}$ separated from $0$ and $\pi$. Write $w$ for its half trace and $w=\cos\psi$, $0<\psi<\pi$. Then
$$
   G^i=\cos(i\psi)I+\sin(i\psi)(G-w I)/\sin\psi.
$$
This follows by Cayley–Hamilton. The matrix multiplying the sine differs from $R(\pi/2)$ by $O(\rho)$, proving the second bound. For $2-c<q\le2$ with small fixed $c$, the two angles in the normal pair at $q$ are comparable to $\sqrt A$. The half trace is $\cos\phi_1\cos\phi_2-(z+1/z)\sin\phi_1\sin\phi_2/2$, $z=z_{x'}/z_x$. Hence $1-w\asymp A$, $\sin\psi\asymp\sqrt A$, and $\|G-w I\|\le C\sqrt A$. The same powers formula applies. One extra individual plateau has bounded transfer throughout.

## 2. Tuning an oblique segment and a spacer

We construct a unit to repeat. From start to finish it contains

* $n$ pairs of quarter waves for $q$ with materials $x,y$, $y=2+\rho/3$ or $2+2\rho/3$,
* a length $\ell$ of $x$,
* the $k$ normal pairs of Section 1.

The choice is for **one channel at $q$**. We include separate units for the two channels. Write $P$ for the oblique pair transfer. In the target basis $P(q)=-\operatorname{diag}(z_y/z_x,z_x/z_y)$. Maximize $\lambda=|\log(z_y/z_x)|$ over the two options. Then
$$
              c\,\rho s/A\le\lambda\le C\rho/A .                    \tag{LB3}
$$
Indeed the ratios are bounded above and below. Use
$|z_x/z_y-z_y/z_x|=|u_x r_y-u_y r_x|/(k_x k_y)$
and $k_x k_y\asymp A$. The numerator is $x-y$ in magnitude for the first channel, and $(x-y)|q(1/x+1/y)-1|$ in the second. If $|q-1|\ge 4\rho$, use $|1/x+1/y-1|\le\rho$. If $|q-1|<4\rho$, the two expressions inside the absolute value in the second case differ by at least $c\rho$ by subtraction. This proves (LB3).

First let $3/4\le q\le5/4$. Choose $C_2>4(C_1+1)$ fixed, and set
$$
                  n=\left\lceil\min(6,C_2 s)/\lambda\right\rceil.
$$
Then $n\le C/\rho$ and the powers of $P(q)$ up to this index are bounded. For $B_1=P(q)^n G(q)^k$ one has
$$
           \Lambda=\|B_1\|\ge e^{n\lambda}/(1+C_1\rho)
                                     \ge 1+c s                       \tag{LB4}
$$
by (LB2), using determinant one for the inverse norm. For $q$ outside this range take $m=\lceil6/\lambda\rceil$. Use $n=m$ or $2m$ to ensure $\Lambda\ge e^3$. This is possible since
$$
          (P^{2m}G^k)(P^mG^k)^{-1}=P^m,\qquad \|P^m\|\ge e^6.
$$
Now $n\le C A/\rho$ by (LB3), since $s\ge1/4$ and $A\ge\rho$. Powers up to this index are bounded again. In particular in both cases the total oblique length is $O(1/\rho)$.

In the target basis the trace for the full unit is that of $R(\phi)B_1$ with $\phi=\ell\sqrt A$, by cyclic permutation. If the entries of $B_1$ are $a_1,b_1,c_1,d_1$ in row order, this trace equals
$$
       (a_1+d_1)\cos\phi+(c_1-b_1)\sin\phi .
$$
Its amplitude is $\Lambda+1/\Lambda$ by determinant one and the two singular values. Take a maximizer in absolute value, $\phi_*$ modulo $\pi$ in $[0,\pi)$. At the maximum $R(\phi_*)B_1$ is symmetric since the off-diagonal difference vanishes.

At the same time we require a normal-incidence property. In the fixed normal coordinates of Section 1 let $M$ be the transfer at zero through just the oblique pairs and the spacer, **before** the normal reflector. We arrange
$$
                 \|M\|\le C_3,\qquad |M_{11}|\ge c_3>0,             \tag{LB5}
$$
independently of $K$. Indeed each plateau at zero in these coordinates is within $C\rho$ of a rotation regardless of its phase, so the norms of all partial products are bounded by a fixed constant by $n\le C/\rho$. The column applied to $e_1$ before the spacer has length bounded below by the reciprocal, by determinant one. The spacer rotates it up to $O(\rho)$ relative error through the angle $\phi\sqrt{x/A}$.

* In the first case take $\phi=\phi_*+\pi$ or $\phi_*+2\pi$. The two normal angles differ by $\pi\sqrt{x/A}$, separated from multiples of $\pi$ since the square root lies in a fixed compact subinterval of $(1,2)$. The better of the two projections on the first axis satisfies (LB5). Both choices retain the exact absolute trace maximum.
* In the second case use $\phi_*+\pi+[-\pi/4,\pi/4]$. The normal angles sweep an interval of length at least $\pi/2$, so a choice satisfying (LB5) exists. The target absolute trace is at least $e^3/\sqrt2$.

These spacers have lengths between a positive constant and $C/\sqrt A$. This proves all the requirements at the target. The order of choices is consistent. The bounds on the number of oblique pairs used for (LB5) allow all spacer choices and both possible counts in the second case. The only power bound used to set the count in the first case was the $K$-independent one in (LB2).
## 3. Uniformity at nearby momenta

In the ideal corrected generator (A3), use steps as in Section 1 of L′. Round the length of each plateau to the nearest multiple of
$\Delta=2\pi\rho^4/1024$,
as in (LA8). Identical copies use identical subdivisions and parameters. In particular the target transfer remains a product of a normal part, a spacer and an oblique part. The corrected coefficients in (B5) differ from the displayed leading ones by $O(H^2\rho^4)$ on $[-1,4]$, independent of the particular allowed step subdivision. We claim that for sufficiently small $\nu>0$, fixed after $K$, throughout
$$
            |p-q|\le \nu\rho s\sqrt A
$$
the full corrected unit transfer $T$ in the selected channel satisfies
$$
                         |\operatorname{tr}T|\ge 2+c s^2 .          \tag{LB6}
$$

In the target basis, the transfer of every uncorrected partial interval in the unit at $q$ has norm $\le C_K$. For the normal pairs this follows from (LB2) and the bound on individual plateaux. For the oblique pairs it follows from the bounded powers and the same ratio bounds, including within the spacer. Arbitrary subintervals follow by taking products and inverses. In this basis the generator is
$\big(\begin{smallmatrix}0&u/z_x(q)\\r z_x(q)&0\end{smallmatrix}\big)$.
Its unperturbed norm is $\le C\sqrt A$ on these materials. Its change is at most $C(|p-q|+\rho^4)/\sqrt A$. Compare on the original length intervals by multiplying each new generator by the ratio of new to old plateau length. All lengths are bounded below before rounding, so the additional change is at most $C\rho^4$ for small $\rho$. On total length $\le C_K/\rho$ this gives integrated perturbation norm
$$
                      \le C_K(\nu s+\rho^{5/2}).
$$
The resulting transfer changes by at most $C'_K(\nu s+\rho^{5/2})$ on the entire word or any of its subintervals. For instance, expand in the change with unperturbed propagators between insertions. The $j$-th term is bounded by $C_K^{j+1}$ times the $j$-th power of the integrated error divided by $j!$. These estimates apply in the cyclic order used for the trace as well, by the uniform bounds on the three parts. The comparison can also be used with a per-plateau rounding error $O(\rho^3)$ on bounded normal layers at $p$ near zero.

Outside $[3/4,5/4]$ the uncorrected trace reserve is a constant, so this proves (LB6) there. Inside, use the matrix in cyclic order. It was symmetric at its absolute trace maximum and had largest singular value $\Lambda$. For any real determinant-one matrix,
$$
              (a_1+d_1)^2-4
               =(a_1-d_1)^2+(b_1+c_1)^2-(b_1-c_1)^2 .
$$
At the maximum the last square vanishes and the square root of the sum of the other two squares is $\Lambda-1/\Lambda\ge c s$ by (LB4). For $\nu$ small enough and then $\rho$ small, the matrix change is small compared to $s$ since $s\ge\rho$. The identity gives a lower bound $c' s^2$ on the left, proving (LB6). Using just a first-order bound on the change of trace would have cost a power close to the Brewster condition.

## 4. Normal incidence and the common cone

Fix in the normal basis the double cone
$$
          \mathcal C=\{(a_1,a_2): |a_2|\le\epsilon |a_1|\}
$$
on **real** vectors with $0<\epsilon\le\min(1/10,c_3/(4C_3))$. In the uncorrected system at $p=0$, (LB5) gives $|(M v)_1|\ge 3 c_3|v_1|/4$ on this cone and $\|M v\|\le2 C_3 |v_1|$. Take $K$ so large that multiplication by $G^k$ gives strict expansion of the first coordinate by at least four, and final slope at most $\epsilon/4$. Fix that $K$ from now on.

We shall also use groups of normal-incidence pairs with two other indices $t_1>t_2$ separated by at least $.2\rho$, $|t_i-2|\le 2\rho$. For each group take between $k$ and $2k$ copies of a pair. No oblique part or spacer is used in these additional groups. The same diagonal formula with $t_1,t_2$ gives the same strict cone inequalities, increasing $K$ if needed before choosing $\nu$. 

The inequalities with expansion at least two and slope at most $\epsilon$ still hold on **every unit and group** in the corrected equations for $|p|\le 2 c_0\rho$, with $c_0$ sufficiently small fixed. Use the normal basis for each channel as in Section 1. All partial products at zero are bounded by $C_K$ by the plateau argument of (LB5), also for the normal pairs. The integrated generator error in that basis costs $C_K(c_0+\rho^2)$ by total length $O_K(1/\rho)$, allowing even $O(\rho^3)$ errors in the lengths for the normal-only groups. Apply the same expansion as in Section 3 and then the strict inequalities above. The choice of $c_0$ need only be made once.

On any nonempty cyclic concatenation of such units or groups there can therefore be no twisted vertical root for $|p|\le 2a$. Indeed the product maps the slope interval $[-\epsilon,\epsilon]$ continuously to itself with first component nonvanishing. A fixed slope exists by the intermediate value theorem and yields an eigenvalue of modulus at least two. The other eigenvalue has modulus at most $1/2$ since the determinant is one. Neither can be the required phase. This reasoning covers complex twists without needing any assertion about a cone of complex vectors.

## 5. The whole list and its lengths

Choose a grid covering $[0,2]$ by the neighborhoods in (LB6). For specificity, use the same dyadic partition by distance to one as in L′, with the central range of size $2\rho$ on either side. On $[0,7/4]$ use mesh at most $c\nu\rho s_0$ with $s_0$ the lower dyadic scale or $\rho$ in the central range. On $[7/4,2]$ group instead by $A=2+\rho-q$ between consecutive doubles starting at $\rho$, and use mesh at most $c\nu\rho\sqrt{A_0}$ for lower endpoint $A_0$ of that range. Intersect all ranges with their prescribed intervals. Use the smallest number of equal subintervals sufficient, include endpoints and allow singletons. A sufficiently small absolute $c$ ensures coverage. For each grid value and each channel take the unit tuned to it and repeat the unit
$$
                         2\lceil L_*/s\rceil
$$
times. By (LB6) a real eigenvalue has modulus at least $1+c s$, so the **absolute trace over half** this repeated word exceeds $\rho^{-60}$ for sufficiently small $\rho$.

For $2\le p\le3$ include also $2k\lceil L_*\rceil$ successive normal pairs at $t_1=2-\rho/4,t_2=2-3\rho/4$. They form normal-only groups as above. On their plateaux the corrected $u,r$ are positive with $ur\ge c\rho$ and lengths bounded below. In the variables of (B5) the transfers have nonnegative entries and both diagonals at least $1+c'\rho$ by the hyperbolic cosine series. Thus the absolute trace over half the word again exceeds $\rho^{-60}$. This covers the range including the point of vanishing vertical wavenumber of the constant material.

Concatenate these lists to form $B$ of length $Z_b$. For each dyadic $s_0$ there are $O(1/\rho)$ grid points in its part, costing at most $C L_*/(\rho^2 s_0)$ in length. In the last quarter interval the sum of grid counts is $O(\sum_{A_0}(1+\sqrt{A_0}/\rho))=O(1/\rho)$, costing $O(L_*/\rho^2)$ in length. The extra normal-only component costs $O(L_*/\rho)$. Conversely the central range has at least $c/\rho$ grid points and each repeated unit contains the normal part of length at least $c/\rho$ and is repeated at least $c L_*/\rho$ times. Therefore
$$
               Z_b\asymp \rho^{-3} L_* ,\quad Z=2Z_b=N_z\Delta,
                         \qquad N_z=O(\rho^{-7} L_*).
$$

For $D_+$ take normal pairs with values $2+1.85\rho,2+1.55\rho$ in order, for $D_-$ take $2-1.55\rho,2-1.85\rho$ in order. For each take the nearest integer to $Z_b$ divided by its ideal normal pair length as number of pairs. Scale their lengths in common to make the total exactly $Z_b$, a relative change $O(1/Z_b)=O(\rho^3)$. Round the individual lengths down or up to multiples of $\Delta$ preserving the total (round all down then distribute the remaining integer grid units to distinct plateaux). There are enough pairs to divide into groups between $k$ and $2k$ long, by taking groups of $k$ and adding the remainder to one. This is within the normal-only error allowed in Section 4. All steps within plateaux are fitted as in L′, with fixed common choices on exact repeats.

Use $BD_-,D_+B$ as in N. Every point of the upper type has $t$ larger by at least $.55\rho$ than in the lower type. In (C7) with the same amplitudes as in N the total error of comparison between the two types is less than $.1\rho+O(\rho^2)$. This gives at least $.4\rho$ separation before normalization, sufficient for (N1). On all four comparison words (N3) the cone argument excludes $[-2a,2a]$. The root count and proximity argument in N, Section 2, now gives $\mathcal T\subset (a,3)$ of size $O(Z)$ and (B12) with the present $g$ and cutoff $H^{-1/(2J_0)}$. Indeed for twisted roots with $p\in[0,3]$ we have the repeated word in each $B$ for the cut. Slightly negative parameters needed in (B8) near zero are already excluded on whole words by the cone. As in L′ the cut errors are $O(\rho^{60})$.

## 6. Exponent checks and return to the materials

Use $L$ chosen as in L′ with $R_s$ from (LB1). Its order is $\rho^{-R_s}$ since $R_s>7$. The horizontal list fits, because
$$
      L_* b^{-2} a^{-1/2}=O(L_* \rho^{-17/2-6\alpha})=o(L).
$$
Also $abL\to\infty$, $g=o(ab)$ and $Z g L^2=O(L_*\rho^{2\alpha})$. Thus the horizontal argument, layer implementation and scalar replacement of L′, Sections 3–4, apply. We check the remaining bounds explicitly. $H^{J_0}=\rho^{24}$ and $\rho^{24}+\tau=o(g)$. The bad-strip estimates require $48-\alpha>2(20+18\alpha)$ and the sampling requires $24>20+18\alpha$, both true. Enlargement to the side in (LA6) uses $97\beta/200>R_s$, and
$$
                120+97\beta/200 < 1298\beta/200
$$
since $1201\cdot20/200=120.1$. Hence the original grid bound works. The clearance in (LA6) uses $20+18\alpha<\beta$. The optional shorter side for the crystal uses Section 5 there with (LB1).

Use all the random parameters in L′, Section 5 with the new $\beta$. Its substitutions now use $U^{-1}\le\rho^{20}\le D^{20}$ in the packing. This still implies all the displayed smallness bounds there, including $d\le D/1024$, the control on $R,hF,\kappa$ and $\eta=o(\rho)$. In (DB3) use $U^{-1/6}$ exactly as there since $20/6>3$. Nothing else in the argument uses the previous exponent 22. This proves the result. We are not asserting the endpoint 20.

**Numerical.** [caps.py](../code/caps.py) and [output](../data/caps.log) test the norm alternative, rotation identity, cone and trace at the target and at neighboring parameters, including rounding and small changes of both entries of the differential equation. These tests use sample constants $K=48$, $C_2=100$ and angular mesh factor $10^{-7}$. The asymptotic proof chooses constants in order and does not rely on these numerical values. Full Maxwell simulations on the resulting weak-contrast length scales are outside this computation.
