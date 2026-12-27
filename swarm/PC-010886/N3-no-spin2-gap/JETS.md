# How much stress exchange can be hidden above a cutoff?

**Proved.** One can reproduce the whole stress block through any finite order at the center by changing only high Wick coefficients. The permissible *squared* stress coefficient is exponentially small in the cutoff, with a sharp exponential rate if the derivative order grows sublinearly in the cutoff. For order $m$ the changes need only $O(m)$ consecutive energy levels starting at the cutoff, independent of how high the cutoff is. This gives explicit Ward-compatible counterexamples to finite-jet exclusion, in addition to the qualitative obstruction in §8 of [NOTES.md](NOTES.md). The argument uses spins of order $m$. It also gives a ball of allowed scalar data about Wick. No statement about a full solution at fixed nonzero stress strength follows.

## 1. Bounds and assumptions

Take $1/2<s<3/2$ and a nonnegative normalized OPE expansion of the identical-scalar four-point function, with unitarity, convergent in the open Euclidean radial domain. Use the normalization of (1) of the notes. Start with the Wick data of §8. Insert a primary at $D=3,\ \ell=2$ with squared coupling $p=\kappa_T^2$. Other changes must be confined to primary dimensions $\ge A$, where
\[
 m\ge 1,\qquad B\ge44m,\qquad A=2s+2B,\qquad m,B\in\mathbb Z .
\]
Test crossing in $z,w=\bar z$ (regarded as independent variables) at $z=w=1/2$ through total order $m$. Write $p_{\max}$ for the supremum of possible $p$. Thus this is a *restricted* version of the finite stress problem. Unlike the assumption in LIMIT, the changes can be at any spin. Put
\[
\begin{aligned}
 L&=\frac{(s-1/2)^2\,2^{-82m}}{(4B+1)^5},\\
 C&=14\cdot4^m\,16^{40m}\sqrt{164m+1},\\
 H&=100(m+1)^2(200B/m)^m r_*^{-A},\qquad r_*=3-2\sqrt2.
\end{aligned}
\]

**Proved.** Then, with an absolute constant in the upper bound,
\[
             \frac L{2CH}\ \le\ p_{\max}\ \le\
                     O((B+1)^6 r_*^A).                          \tag{J1}
\]
In fact every $0<p\le L/(2CH)$ works, changing only **weights**, by at most half of each original weight, at
\[
          (D,\ell)=(A+2k,\ell),\qquad
            0\le k\le 40m,\qquad 0\le\ell\le 2m+2k,\quad\ell\text{ even}.
\]
There are no new twists except that of stress. The lower construction even preserves the jets of $G$ itself. Thus the exponential rate
\[
     \lim_{B\to\infty}\frac{\log p_{\max}}{A}=\log r_*,
                      \qquad m=o(B),                              \tag{J2}
\]
holds for fixed $s$, since $(m/B)\log(B/m)\to0$. It holds also for the supremum with the indicated much more restricted changes. At $B=44m$, (J1) puts the logarithm between two negative constants times $m$ for large $m$. I do not claim to match these two constants.

**Proved, upper bound.** In $x=2z-1=2w-1$ the first crossing test is that the derivative of $(1+x)^{-2s}G(z,z)$ at zero vanishes. A state of energy $E$ contributes its value at the center times $\sqrt2 E-2s$ as in LIMIT §B. For $E\ge3$ this multiplier is greater than one. Subtract the Wick test. The stress contribution, at least $p(4r_*)^3$, is bounded by the total first-derivative contribution of the old families at $D\ge A$, as the new high families have nonnegative contribution. This use of positivity works also with measures. The old sum is bounded by including all Wick states with $E\ge A$. On the diagonal the nonidentity radial series is
\[
           (4r)^{2s}((1-r)^{-4s}+(1+r)^{-4s}).
\]
At $E=2s+2j$ the coefficient of $r^E$ is bounded above by $128\binom{2j+5}5$, since $4s<6$. Summing the resulting sixth-degree bound times $r_*^E$ for $j\ge B$ proves the upper bound.

## 2. A right inverse for center derivatives

**Proved.** Use local coordinates
\[
                X=r^2/r_*^2-1,\qquad Y=\eta^2-1.
\]
Both vanish at the center and are analytic in $z,w$ there. Thus matching coefficients through total degree $m$ in $X,Y$ suffices, even though $Y$ starts at degree two. For a regular function $f(X,Y)$ let $\mathcal J_m f$ be its Taylor polynomial of total degree at most $m$, with the coefficient $\ell^1$ norm. Let $g_{D,\ell}$ be the block of (1) and write $b_{D,\ell}=4^{-D}g_{D,\ell}$. I will prove that for every real polynomial $q$ of total degree at most $m$ there exist real $u_{k,\ell}$ supported on the finite list in §1 such that
\[
 \mathcal J_m\left(r^{-A}\sum_{k,\ell}u_{k,\ell} b_{A+2k,\ell}\right)=q,
 \qquad \max|u_{k,\ell}|\le C\|q\|_1.                             \tag{J3}
\]
These $u$ are changes in the weights multiplying $b$, i.e. changes in $4^D\kappa^2$.

**Block estimate.** Use $L^2[-1,1]$ with measure $d\eta/2$ for angular polynomials. Let
\[
            b_{D,\ell}=r^D\sum_{i\ge0}r^{2i} f_{2i},\qquad
            f_0=P_\ell.
\]
Here $D\ge 2\ell+3$ for the list in §1, since $2B\ge88m$ and $4m+2k\le84m$. At level $n\ge2$, $j(j+1)-\ell(\ell+1)\ge-2n\ell$ for reachable $j$ by the spin range in §3 of the notes. This gives $c_{n,j}\ge n(D+n)$. In the uncleared recurrence of §8, the contribution to the numerator from a preceding level $t\le n-2$ is bounded in norm by
\[
    4\left(\tfrac32(D+t)+\sqrt{(\ell+t)(\ell+t+1)}\right)\|f_t\|_2
           \le10(D+n)\|f_t\|_2.
\]
The angular factors and the derivative estimate are as in the proof of (6) there. Orthogonality on division by $c_{n,j}$ now gives
\[
       \|f_{2i}\|_2\le\frac5i\sum_{a<i}\|f_{2a}\|_2
                \ \le\ \binom{i+4}{4}\|f_0\|_2.                 \tag{J4}
\]
The last step follows by induction and summing binomial coefficients.

Linearly extend $P_\ell\mapsto f_{2i}$ on the permitted even spins at each $k$. The operator norm is at most $(i+1)\binom{i+4}{4}$. Indeed in an orthonormal Legendre basis each output spin receives contributions from at most $2i+1$ input spins since $|j-\ell|\le 2i$. Cauchy–Schwarz on each row followed by (J4) on each column gives the bound with $\sqrt{2i+1}\le i+1$. All output spins are allowed at the corresponding higher level in the sense $j\le 2m+2(k+i)$.

**Triangular inversion.** First express $q$ as a sum of monomials in $r^2$ with angular coefficients, using $X=r^2/r_*^2-1,\ Y=\eta^2-1$. With $R=1/4$ use the sequence norm
\[
        \|\{v_k\}\|=\sum_k R^{2k}\|v_k\|_2
\]
for those angular coefficients. The initial norm is at most $4^m\|q\|_1$, since $1+(R/r_*)^2<4$ and $|\eta^2-1|\le1$ on the real interval. The angular degrees at this point are at most $2m$.

Let $K=40m$. Replacing the leading terms $r^{2k}P_\ell$ by $r^{-A} b_{A+2k,\ell}$ for $0\le k\le K$ adds a strictly level-raising map $T$ to the identity. The norm of $T$, **including all output levels**, is bounded by
\[
    \sum_{i\ge1}(i+1)\binom{i+4}{4} R^{2i}
        =\frac{1+4R^2}{(1-R^2)^6}-1=\frac{1916179}{2278125}.
\]
Solve for the input so that through level $K$ this map $1+T$ outputs the desired sequence. This is triangular with identity diagonal, and the geometric series bounds the input norm by $7\cdot 4^m\|q\|_1$. The output beyond $K$ has norm at most that same bound. No inversion involving blocks *starting* above $K$ has been used.

**Converting the remaining tail to derivative bounds.** On $|X|,|Y|\le1/100$ the value of $P_j(\sqrt{1+Y})$ has modulus at most $1.11^j$, by the positive Fourier expansion in §2 of the notes with the two factors $\sqrt{1+Y}\pm\sqrt{Y}$. Consequently an angular polynomial of degree $d$ has modulus at most $(d+1)1.11^d$ times its $L^2$ norm by Cauchy–Schwarz and $\sum_{j=0}^d(2j+1)=(d+1)^2$. Also
\[
              (r_*/R)^2\cdot1.01\cdot1.11^2<3/5 .
\]
At output level $k$ the angular degree is at most $2m+2k$. The factor $(2m+2k+1)(3/5)^k$ decreases beyond $K$. Thus the entire output tail on this bidisk is bounded by
\[
       7\cdot4^m\|q\|_1\,1.11^{2m}(2m+2K+3)(3/5)^{K+1}.
\]
Cauchy's inequalities bound the jet norm by this quantity times $(m+1)^2\,100^m$. Since $4\cdot 1.11^2<5$, the result is less than $\|q\|_1/2$. Indeed with $K=40m$ it suffices to check $8(m+1)^2 500^m(82m+3)(3/5)^{40m+1}<1/2$. At one it is below $1/500$, and the ratio for consecutive $m$ is less than $8\cdot500(3/5)^{40}<1/100$.

The map from $q$ to the actual output jet thus differs from the identity by an operator of norm below $1/2$. Apply its inverse, of norm at most two, before doing the construction. The input norm bound becomes $14\cdot4^m\|q\|_1$. To bound each Legendre coefficient use $R^{-2k}\le16^{40m}$ and $\|P_\ell\|_2^{-1}=\sqrt{2\ell+1}\le\sqrt{164m+1}$. This proves (J3) with the full blocks.

## 3. Quantitative positivity

**Proved.** Here is a polynomial improvement of the Gram comparison in [INTERPOLATION.md](INTERPOLATION.md) §3. At one-particle degree $a$ the coefficient of each allowed $P_{a-2b}$ in the kernel in §8 of the notes is at least
\[
    \frac{(s)_{a-b}}{(3/2)_{a-b}}\frac{(s-1/2)_b}{b!}
         \ \ge\ \frac{s-1/2}{2(a+1)^2}.
\]
For the first factor compare with $s=1/2$, and for the second use the initial factor $s-1/2$ and then $(i+s-1/2)\ge i$ for $i\ge1$. The case $b=0$ uses $s-1/2\le1$. Thus the one-particle Gram form dominates this multiple of the reference tensor form. At total degree $a$ the two-particle comparison factor is at least $(s-1/2)^2/(4(a+1)^4)$.

In the quotient from INTERPOLATION §3 the squared norm bound loses $4^a$ but the two antipodal insertions contribute $2\cdot 4^a$ and an additional $2^{4s}$ from the separation. For the reference spin fraction, the coefficient of $P_\ell$ in $\eta^a$ is at least $2^{-\ell}/(a-\ell+1)$ for the spins in (J3). Take the degree-zero term of $\eta^{a-\ell}$, found by integration, and use the upward branch with coefficient at least $1/2$ at every multiplication by $\eta$. The other terms are nonnegative. With $a=2B+2k\le4B$ and $\ell\le82m$, this proves
\[
                     4^D\kappa_{\rm Wick}^2 \ge L.                 \tag{J5}
\]
The quotient projection is onto primaries at fixed degree, with one copy for every such spin by §8.

**Proved.** For the stress block
\[
                       \|\mathcal J_m(r^{-A}g_{3,2})\|_1\le H .
\]
Indeed, at $D=3,\ell=2$ the factor 50 in the proof of (6) gives the bound $\|f_{2i}\|_2\le\binom{i+25}{25}$, by summing the rough recurrence. On the same bidisk as in §2 above, $(4|r|)^3\le1$ and $|r|^2 1.11^2<1/25$. Hence $|g_{3,2}|$ is bounded by
\[
            1.11^2\sum_{i\ge0}(2i+3)\binom{i+25}{25}25^{-i}<100,
\]
by the binomial series. Now restrict $|X|\le m/(100B)$. The additional factor $|r|^{-A}$ is at most $r_*^{-A} 2^m$, using $-\log(1-u)\le 2u$ for $0\le u\le1/2$. Cauchy's inequalities on these radii prove the stated estimate.

Take $q=-p\mathcal J_m(r^{-A}g_{3,2})$. By (J3) the modifications cost at most $p C H\le L/2$ per normalized coefficient. By (J5) they keep every original weight positive. Multiplying back by $r^A$ preserves the vanishing jets of the net change. This proves (J1), since the unmodified Wick answer solves crossing.

## 4. Consequences

**Proved.** More generally any low-spectrum change $\Delta G$ with $\|\mathcal J_m(r^{-A}\Delta G)\|_1\le L/(2C)$ can be corrected in this way, including a simultaneous shift of the isolated scalar and insertion of stress. For fixed $s\in(1/2,3/2)$, fixed $m$ and $B$, this permits an open neighborhood of $(e,\lambda_{\sigma\sigma\epsilon}^2)=(2s,2)$ and an interval $0<p<p_*$ of stress weights. Indeed the scalar block depends continuously on $e$ there, as can be seen by the same $L^2$ argument, with the finitely many low-level divisors bounded away from zero on a small interval. One may take $B=44m$ and the neighborhood radius and $p_*$ at least $\exp(-c_s m)$ for some finite $c_s>0$. To see this, work in a small complex disk about $e=2s$ with real part greater than $1/2$. The scalar even recurrence is regular there. For sufficiently large levels $n$ all divisors have modulus at least $n^2/2$, with raising norm $O(n)$ on each previous level by §8. Thus the angular norms grow at most polynomially by summing the recurrence, uniformly on a closed smaller disk. The same bidisk estimate as for stress applies to $g_{e,0}$ and, by Cauchy in $e$, its first derivative on a still smaller disk, with a constant depending on $s$. This changes the jet bound $H$ by at most a constant factor. The radius then follows from (J1) and $A=2s+88m$. This gives a finite-order obstruction on a region, allowing the region to shrink with $m$.

**Proved.** For $1\le s<3/2$ this lower construction works also for the mixed Wick examples of §8 with the stress Ward ratios. Change the common two-particle primary weight by the same relative amount across identical pairs of Wick powers. The equal-leg blocks are identical and the coupling ratios are those of §8. A pair of different powers has zero coupling to the changed two-particle primaries. In the two-particle component any such pair leaves both fields at one point and hence only translates of $O_2$, orthogonal to every changed primary, including those of spin zero. Thus the jet cancellation holds simultaneously in these channels after multiplying by the fixed kinematic factors. The upper estimate follows already from the identical $\sigma$ equation.

**Numerical diagnostics.** Run `python3 search/jets.py`. This checks the small constants, Gram estimates, and an example of the triangular and jet inversions with shortened expansions, see `output/jets.txt`. The diagnostic uses a smaller $K$ for speed. Only the full estimates above are used in (J1).

