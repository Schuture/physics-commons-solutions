# 57. Uniform comparison of angular integrals on the line

**Proved.** We give the proof of (56.9) for the two line laws of Section 4D. There are two difficulties. The physical transfers depend on labels on **both** sides of a cut, with a stretched-exponential or rapid tail. Also, one needs constants uniform as $s$ approaches 1. We will use the full angular integral $J_s$, including its extra factor at $s=1$. Everything in this section concerns fixed sufficiently small $\epsilon>0$. Constants written $C$ without a subscript are bounded independently of $\epsilon$ and $s\in[0,1]$, allowing dependence on the fixed bounds for the law and the energy regime. Constants indexed by a prescribed polynomial decay order may also depend on that order.

## 57.1 Boundary profiles and cutting

Take $B$ and $L=\lceil\epsilon^{-2/3}\rceil$ of D1 and D3 in Section 4D. Use the transformed coordinates there **before** the constant mean conjugation. Every partial product of $j$ cells has log norm at most $C\epsilon j$. For a word of length $n$ indexed from 0, set
$$
  f(t)=(1+t)^{-100},\qquad
  r_n(i)=\frac{D}{L}\{f(i/L)+f((n-1-i)/L)\}.
                                                               \tag{57.1}
$$
Here $D$ will be a sufficiently large fixed constant. Allow independent uniform labels $A_i$ with each endpoint of its interval differing by at most $r_n(i)$ from the corresponding endpoint of $[a,2a]$. Treat auxiliary labels as usual, with their independent laws. Fix arbitrary exterior labels in the enlarged support of D1, including auxiliary inputs. Call these choices admissible. The interior intervals still have length $\ge a/2$ for small enough $\epsilon$. We write $Z_n^+(s)$ and $Z_n^-(s)$ for the supremum and infimum over admissible choices of the expectation of $J_s$ of the word. Both are positive. The original $Z_n(s)$ is between them by conditioning. Often we suppress $s$.

Consider cutting such a word into two or three segments, each of length at least $L$. Split the segments into blocks of lengths $L$ to $2L$. We will use the following comparison in **either direction**.

* For the upper bound replace each segment by one using only its own labels, with arbitrary fixed exteriors for the other segments. Retain the fixed exterior of the whole word at either original end. Use independent labels with intervals enlarged in each segment by at most
$$
       b(i)=\frac{C_1}{L}
                 \sum_{\text{cuts }c} (1+d(i,c)/L)^{-101},
                                                               \tag{57.2}
$$
  where $d(i,c)$ is the distance in sites to the nearest site adjacent to the cut. The old expectation of $J_s$ is bounded by $C$ times the new expectation of $J_s$ of the **concatenated** independent products.
* For the lower bound use shrinkage by (57.2) instead of enlargement. The old expectation is at least $C^{-1}$ times the new one.
* The new intervals in each segment are admissible for that segment. If necessary in the upper comparison one specified label $A_i$ can be kept unchanged, including its interval and a restriction to a Borel event in that label.

To verify the comparison, use (D5)–(D7) with $t_0$ fixed, $\beta=0$ and weight $\exp(-s\sum g_i)$. Integrate over $t_0$ at the end. We detail the constants, since (D10) alone has no stated uniformity in $\epsilon$. Here the physical end angles do not occur. At a block with block distance $l$ from the blocks touching a cut, the change in each lifted angle equation, log stretch and first derivative row in sum norm at unchanged angles and labels is bounded by $C_h\epsilon(1+l)^{-h}$ for every fixed $h$, summing over the cuts. This is the direct locality bound in the second comparison of D3. The inverse of the scaled derivative matrix is bounded by a rapidly decreasing kernel as there. Hence the displacements of the common block shifts are bounded by (57.2) with $C_1$ fixed large enough to leave strict slack. This proves existence of the continuation with enlarged intervals, or in reverse starting in the shrunk intervals. To keep a specified $A_i$ fixed, choose a different pivot in that block and take differences with the pivot only for the other moving labels. Include $A_i$ itself among the unchanged coordinates. Omitting that label in the simultaneous derivative costs at most $C\epsilon$ per block with rapid decrease in block distance from the omission. This follows by summing the first derivative majorant for that label in D1. Thus the same (D5) holds, with smaller margin if necessary, and the continuation proof is unchanged.

Here are uniform bounds for (D7). In a block, sums of absolute first and second derivatives in the label variables are $\le C\epsilon L$. If one differentiating index is in a specified block at distance $l$, the bound is $C_h\epsilon L(1+l)^{-h}$, summing also over that index in its block. Use the weighted derivative tails in D2 and the product rule, with bounded partial products and $(\epsilon L)^2=O(\epsilon L)$. This applies to derivatives in the pivot shifts as well. Since (57.2) summed over **blocks** is $O(1/L)$, changing to the new preimage adds at most $C\epsilon$ to the entrywise sums of derivative and stretch changes over all blocks. This is also the total size of the direct changes. The exponents on the right in (D7) are consequently bounded. The interval density ratios cost at most a constant, since (57.2) summed over **sites** is bounded. The estimates hold for each fixed auxiliary realization, including when auxiliary inputs from other segments are replaced by fixed inputs. Integration now gives the claimed comparisons, with independence after replacement.

To see admissibility, a new end replaces a distance $j+m$ to an old end by $j$ with $m\ge L$. By monotonicity and integration,
$$
         f(j/L)-f((j+m)/L)\ \ge\ c(1+j/L)^{-101}.
$$
For example integrate the derivative over the first half unit. This pays for (57.2) by choosing $D$ large enough, including farther cuts on the same side. Constants up through the displacement estimate used to choose $C_1$ only use the fixed enlarged support of D1. Thus there is no circular choice of $D$.

We will also compare a **single segment** with the same labels but different arbitrary fixed exteriors on either or both sides. The identical proof gives the upper comparison with (57.2) now measured from the corresponding ends, by the same locality summations. In particular if the original integration is restricted to labels at least that distance inside the new individual intervals, no enlargement of the new intervals is required. Interval normalization still costs at most a constant whenever the deviations have bounded sum. This version allows both exteriors to change, including the auxiliary inputs.

## 57.2 Length inequalities and a local restriction

For $n,m\ge L$ the lower comparison and (56.8) give
$$
 Z^-_{n+m}\ge
        \frac{c Z^-_n Z^-_m}{1+\epsilon\min(n,m)} .
                                                               \tag{57.3}
$$
We also need an upper bound if one specified $A_i$ in the middle of a word is restricted to a set $U$ of small Lebesgue measure. Take a decomposition into lengths $n,L,m$, with $n,m\ge L$ and that label in the block of length $L$. For every admissible choice,
$$
   \mathbb E[\mathbf1_{\{A_i\in U\}}J_s(T_{n+L+m})]
                      \ \le\ C\,\epsilon^{-1}|U|\, Z_n^+ Z_m^+ .
                                                               \tag{57.4}
$$
Indeed use the upper comparison with the specified label fixed. For the independent middle block the measure on output angle, given any input angle, weighted by the negative $s$th power of stretch, has density bounded by $C|U|/\epsilon$ against normalized angle. To see this, first hold the one label fixed. Use (D6) on the other $L-1$ labels. The projection of a box of $k$ intervals onto the $k-1$ differences from a pivot has volume at most the sum of the $k$ products of lengths omitting one length. In fact translate on the common diagonal until a lower face is hit. Each such face projects with Jacobian one, by using differences from the coordinate fixed on that face. Thus the projection volume divided by the box volume is at most $2k/a$. Divide by the angle Jacobian $\ge c\epsilon L$, use the bounded weight and integrate the fixed label over $U$. This proves the density bound. The incoming mass averaged over the first product is at most $Z_n^+$, and the last product then costs at most $Z_m^+$ times the density bound. This proves (57.4). With no restriction the one-block bound is $C/\epsilon$.

## 57.3 Comparing the two boundary choices

We prove that for $A=\lfloor\epsilon^{-1/8}\rfloor$ and some fixed $C_2$,
$$
                 Z_n^+\le C_2 A^2 Z_n^-
                             \qquad(n\ge1).                   \tag{57.5}
$$
Here $A$ is an integer, distinct from the labels $A_i$. The estimate allows a polynomial loss in $1/\epsilon$ but none in $n$. The proof is by induction. Up to length $6AL$ all angular integrals are between $1/2$ and 1 for small enough $\epsilon$, by $\epsilon A L=o(1)$. Suppose now $n>6AL$. Compare any old and new admissible choices, including arbitrary exteriors. Select lengths $h,h'$ at the left and right among the multiples of $L$ from $L$ to $AL$. Consider the middle $[h,n-h')$. Deleting the two end pieces changes the angular integral by factors between $1/2$ and 2 by (56.6) and the end multiplication bound.

Say the pair of lengths is good for the old labels if for every middle site
$$
   a+r(i)\le A_i\le 2a-r(i),\qquad
   r(i)=\frac{D_1}{L}
       f\!\left(\frac{\min(i-h,n-1-h'-i)}{L}\right) .         \tag{57.6}
$$
Choose $D_1$ fixed and large compared with $D$ and $C_1$. Then at every site in this middle (57.6) fits inside the new intervals with room for the two changes of exterior from Section 57.1. Indeed the original end distances are larger than the new middle end distances, and (57.1) controls the new full-word intervals. Conditional on **any** old and new end pieces, apply the single-segment comparison to the middle with the old good restriction. The auxiliary variables in the middle are the same before and after comparison. Thus the contribution of the event that **some** pair is good to the old expectation is at most $C_3 A^2$ times the new expectation. We used the sum over at most $A^2$ choices and the end deletion estimates in both directions. In particular it is bounded by $C_3 A^2 Z_n^-$ by taking the infimum.

We estimate the remainder. We use three kinds of exceptional events.

* At the left, look just at sites $0\le i<2AL$. Ask for some $h$ as above such that for $h\le i<2AL$ the condition holds with $(i-h)/L$ as argument. The probability of failure under **any** admissible law is at most $C A^{-48}$. Indeed for one candidate the probability at site $i$ of violation is at most $C L^{-1} f((i-h)/L)$ by (57.1), since the nearer old end is the left. Let $b=\lfloor\sqrt A\rfloor$, use candidates spaced $bL$ apart and starting at $L$, and consider first just the next $bL$ sites for each. Each candidate succeeds on those sites with probability at least a fixed positive number, since the sum of the single-site bounds is bounded and their maximum is less than $1/2$ for small $\epsilon$. The trials use disjoint sites. Thus failure on all these portions has probability $\le e^{-c\sqrt A}$. The probability that any candidate fails beyond its first $bL$ sites is at most $C(1+A/b)(1+b)^{-99}$ by summation. This proves the bound.
* Apply the reflected test to the last $2AL$ sites. As above its failure probability is $\le C A^{-48}$. For either failure event delete just those $2AL$ sites at cost at most 2, then condition on them. The remaining choice is admissible on the shorter word. Hence the two contributions together are at most $C A^{-48} Z^+_{n-2AL}$. By induction and (57.3) this is at most $C A^{-48} C_2 A^2 Z_n^-$, since $\epsilon A L=o(1)$.
* On the remaining sites $2AL\le i<n-2AL$ ask for the stronger margin $(2^{100}D_1/L)f(\min(i,n-1-i)/L)$. Success implies (57.6) for all choices of the ends. In the old intervals, failure at one site is a restriction to a set $U_i$ with $\sum_i |U_i|\le C A^{-99}$ by (57.1). For each such site isolate a block of length $L$ containing the site, leaving lengths $n_1,n_2\ge L$ on the two sides. By (57.4), induction and two uses of (57.3), the corresponding contribution is at most
$$
        C\epsilon^{-1}|U_i|(C_2 A^2)^2
              (1+\epsilon\min(n_1,n_2))\,Z_n^- .
$$
  Here $Z_L^-\ge1/2$ and the first split can remove the shorter side. Summing costs at most $C\epsilon^{-1} A^{-98}(C_2 A^2)^2 Z_n^-$, using the one extra distance moment and $\epsilon L\le1$.

If none of the failures occur, the two end choices together are good. Take $C_2>2 C_3+2$, then $\epsilon$ sufficiently small. The sum of the two error estimates is less than $(C_2/2) A^2 Z_n^-$, since $A$ grows as $\epsilon^{-1/8}$. Taking the supremum proves the induction. Thus (57.5) is uniform in $s$, including $s=1$.

## 57.4 Filling the projective circle

We now use one longer **intervening segment**, of length $B_*$ a multiple of $L$ with $D_2\le\epsilon B_*<D_2+\epsilon L$ for a large fixed $D_2$. Its independent angular kernel with weight $\|T v(t)\|^{-s}$ can be chosen bounded above and below by positive constants depending on $\epsilon$ but uniform in input and output angles, $s$ and the admissible intervals. Choose fixed exterior labels equal to constants on both sides of this segment. The upper bound follows from the one-block argument of Section 57.2, for example by shifting just the last $L$ labels. For clarity, derivatives in these labels also affect the incoming angle at the last block. By D1 the total contribution of earlier blocks to this derivative is at most $C e^{C\epsilon B_*}\epsilon$ by summing the first moment across the end cut and using partial product bounds. The last-block derivative has size at least $c\epsilon L$, so for small $\epsilon$ this still gives a positive derivative at least $c'\epsilon L$. The total variation in the shift is $O(\epsilon L)$ for the fixed $D_2$. The weight is bounded by $e^{C\epsilon B_*}$.

Here is the lower bound. First take a spatially constant auxiliary input in its support and constant $A_i=x$ in the interior. For the corresponding doubly infinite constant sequence, $B=R(p)+O(\epsilon)$ is elliptic. Its angle of advance satisfies
$$
          \theta(x)=p+\epsilon g(x)+O(\epsilon |W|+\epsilon^2/p),
                                                               \tag{57.7}
$$
uniformly in $x$ on a fixed inner subinterval of $[a,2a]$. Indeed in (2.6)–(2.7) the upper diagonal entry after removing $R(p)$ has imaginary part $\epsilon g+O(\epsilon |W|)$ and real part $1+O(\epsilon^2)$ by determinant one. Compare half the trace with $\cos(p+\epsilon g)$ and use $\sin p\gtrsim p\gg\epsilon$. The matrix is conjugate to $R(\theta(x))$ by $1+O(\epsilon/p)$ as in Section 4.3. The same argument uses the cell of Section 15.1 in that version. The derivative of $g(x)$ is $<-0.49$ by D1. Take two fixed values $x_1<x_2$ strictly inside the interval. The output angles for the two constant sequences thus differ in a continuous lift by at least
$$
           0.49\,\epsilon B_*(x_2-x_1)-o(1).
$$
For the lifted action of powers one can use the conjugation to a rotation with the conjugating angle map within $O(\epsilon/p)$ of identity and choose the single-step lift close to $t-p$. Holding the exterior constant at a common reference instead changes the lift by $O(\epsilon e^{C\epsilon B_*})$ by summing the local step changes at the two ends. Choose $D_2$ so the difference exceeds $3\pi$ for small $\epsilon$.

At fixed parameters these two trial values and the interval between them are inside all the admissible intervals with a common margin. This angular difference persists with lower bound $2\pi$ on a small box of all the differences $A_i-A_0$ about zero and a neighborhood of the constant auxiliary inputs, by continuity and compactness of the input circle. These sets have positive volume and positive auxiliary probability, respectively. With the differences fixed, shifting the common coordinate has bounded angular derivative. It is positive by summing (D5) over the moving labels of the segment at each block and propagating by the positive angular derivatives of real unimodular matrices. Thus the output traverses the entire projective circle. Ordinary substitution gives a density bounded below by a positive constant, including the weight since stretch and inverse stretch are bounded on this fixed length. The box can be taken the same for all admissible profiles. This proves the assertion about the intervening segment.

Finally, cut a word of length $n+B_*+m$ with $n,m\ge L$ about such a segment. In both comparisons the intervening segment may use constant exterior on the other two segments. If the very distant original exterior also needs changing to constants for this segment, the same comparison estimates apply, since the exterior change is even farther than the cuts, and only for this segment. Equivalently use the exterior error estimate in (57.7) for the lower bound and uniform locality for the upper bound. After cutting, integrate the middle angular kernel between the two independent angular integrals to get
$$
      c_\epsilon Z^-_n Z^-_m\le Z_{n+B_*+m}
                         \le C_\epsilon Z^+_n Z^+_m .
$$
Use (57.5) and compare $Z_{n+B_*+m}$ to $Z_{n+m}$ by appending $B_*$ steps to the **same** infinite input. This costs a factor at most $e^{C\epsilon B_*}$ in either direction. When $n$ or $m$ is smaller than $L$, the end multiplication bounds suffice directly. This proves (56.9).

**Numerical.** The interval budget and the short-portion versus long-tail split in (57.6) are tested with smaller powers in [check_pressure.txt](../data/check_pressure.txt). [check_angles.txt](../data/check_angles.txt) tests the underlying angular maps. The possibly very small lower density for the fixed intervening segment affects an auxiliary comparison constant only.
