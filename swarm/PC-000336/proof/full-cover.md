# Exponential time bound at both actual edges

**Theorem H (proved).** In the full-cube case of [E](edges.md), on each of the two closed windows of (E3), (7) holds even with weight
$$
                           \exp(d|x-y|_\infty/8192).                \tag{H1}
$$
Here $d$ is exactly (E1), so for the power construction the decay length in this test is bounded by $O(\delta^{-200})$ vacuum wavelengths. The same improvement holds for the full-cell **uniform** applications in [B, Section 7](bloch-tail.md), for all sufficiently small $d$ in its test, including when the edges just meet. As in (7) the bound is uniform over time and over all spectral multipliers of norm at most one.

The proof uses the idea of resampling from continuum fractional moment methods, compare Aizenman et al. [§3 and Theorems 1–2](https://arxiv.org/pdf/math-ph/0309018). We give the argument because in Maxwell only the electric part of the weight varies and the static kernel has infinite dimension. The local electric estimate and the conditional inverse argument below are important. [Small tests](../code/full_cover.py), [output](../data/full_cover.log).

## 1. A finite criterion

Use (1)–(4) of [L](localization.md), with $Q=I$, identical unit cells of independent uniform $[0,1]$ coordinates and $V=\sum_i v_i\ge v_*>0$ almost everywhere. Put
$$
 K=\max(2^{31},F/d,M^{1/8},v_*^{-1}),\quad
 R_0=\lceil1024(\log K)/d\rceil,\qquad R_{j+1}=2R_j+8.
$$
The sufficient test for (H1) on $J^\circ$ is
$$
             \Pr\{\operatorname{spec}(T_{R_0})\cap J_{3d}
                        \ne\varnothing\}\le K^{-900}.              \tag{H2}
$$
All tori in the proof are untwisted unless stated otherwise. For E, take $K=F/d$ as in its proof since $v_*\ge d_0/F$, $M\le K^8$. We have $R_0\le K^2$, and the union in Section 5 of E costs at most $54 R_0^3 q^3 K^{-1024}\le K^{-900}$. For the applications in B with $u_i=g'\sigma_-$ on each cell, $g'>0$, the same $K=F/d$ works for all sufficiently small $d$. Use (BCT11) with $P=2R_0+1$ and moment order $\lceil 1000\log_2(2 K)\rceil$ instead. It succeeds for all sufficiently small $s$ there because $d$ is proportional to $s$ and $P^{-1}=O(s)$. Equations (BCT7),(BCT10) give the bound $2\cdot10^6 F^3 R_0^3 4^{-\lceil1000\log_2(2K)\rceil}\le K^{-900}$. This test can also be included in the finite search in B. In each application the spectral and individual eigenmode claims of L have already been obtained.

## 2. Conditional averaging in a union of cells

Fix $f\in J$ and work on a radius-$R$ torus. Use **unweighted** norms for the pencil inverse $G=(D-fW)^{-1}$. This inverse exists almost surely by (11). Choose any nonempty union $\mathcal S$ of whole cells, and let $U(H,E)=1_{\mathcal S}\sqrt V E$. Conditionally on all coordinates outside $\mathcal S$ we have
$$
 \Pr_{\mathcal S}\{\|U G U^*\|>t\}
     \le\min(1,K^{14}R^6/t),\qquad
 \mathbb E_{\mathcal S}\|U G U^*\|^{1/2}\le 2K^7 R^3                 \tag{H3}
$$
for almost every conditioning. In particular there is no factor involving the number of optical channels supported by one random region beyond the elementary level count.

Disintegrate the $n\le27MR^3$ coordinates in $\mathcal S$ along lines of simultaneous increase. Choose the index of their minimum, then keep the differences from it fixed in $[0,1]^{n-1}$. The remaining integration is Lebesgue measure on the interval of possible minimum values, by the unit triangular Jacobian. The integration over transverse line parameters costs at most $n$ including the minimum index. We use **length** on the allowed interval, without dividing by that length. By Fubini almost every such line has a regular point. Use it as origin, write its inverse as $G_0$ and let $s$ be displacement along the line.

Enlarge the interval by $1/32$ at both ends. The weights stay between $1/2$ and 32 since $V\le16$. With $A=f U G_0 U^*$ bounded self-adjoint, direct elimination gives
$$
 U G_s U^*=f^{-1} A(I-s A)^{-1}.
$$
The perturbed pencil is invertible exactly when $I-s A$ is, by the bounded factorization on the right of the original pencil and the identity for $I-LM$ and $I-ML$ (the inverse of the former is $I+L(I-ML)^{-1}M$). In the enlarged interval a failure at a nonzero $s$ is a positive frequency eigenvalue by the torus spectral decomposition, so $1/s$ is actually an eigenvalue of $A$. Indeed the full null vector has nonzero image under $U$ by invertibility at zero. Thus the exceptional $s$ form a countable set by separability. Each ordered positive frequency is nonincreasing there by (2), so can equal $f$ at **at most one** point, since two would give an uncountable interval. By (9) there are at most $10^6 F^3 R^3$ such parameters.

By spectral calculus at regular parameters the norm is at most $1/f$ times the larger of 32 and the reciprocal distance from these exceptional points. Any reciprocal spectral values not in the enlarged interval are at distance at least $1/32$. Thus for $t>32/f$ the length of the tail is bounded by $2\cdot10^6 F^3 R^3/(ft)$. Multiply by $n$, use $f>4d$, and integrate the resulting tail to obtain (H3). This argument does not require an inverse of the pencil in which the entire fresh region is deleted, or a rank bound for an individual multiplication operator.

## 3. A shell with resampled amplitudes

On a torus of radius $r=R_j$ let $\mathcal S_r$ denote the cells of index distance $r-3$ through $r$ from the center, and let $X_r=\|P_0 G 1_{\mathcal S_r}\|$. Let $R=2r+8$, and consider any $y\in\mathcal S_R$ on a radius-$R$ torus. The radius-$r$ boxes centered at $x=0$ and at $y$ are disjoint at positive separation, even when one crosses a seam of the torus. In each form an auxiliary radius-$r$ torus with the given coefficients but **resample** all amplitudes in its own four-layer shell, using fresh independent copies. Write $\widehat G_i,\widehat X_i$ for the inverses and statistics in these smaller boxes, $i=x,y$. These have the ordinary radius-$r$ laws, independent between boxes and independent of all the *original* shell amplitudes.

Take a Lipschitz cutoff $\chi_i$ on the small box, one up to maximum radius $r-2$, zero from radius $r-1$, linear between. Put
$$
      L_i=[D,\chi_i]+f\chi_i(W-\widehat W_i).
$$
This is multiplication supported in the corresponding four-layer shell. Its first term is supported at distance at least one from the shell faces, and its second acts only on $E$. If $\Psi=Gv$ with sources away from that box, the cutoff identity is
$$
           P_i G v=P_i\widehat G_i L_i G v,
$$
where $P_i$ denotes the central unit cell of that box. It follows by applying the auxiliary pencil to $\chi_i\Psi$ with zero boundary trace. Taking the identity at one end, then the adjoint at the other (using disjoint support), gives
$$
          \|P_x G P_y\|\le\widehat X_x\widehat X_y\|L_x G L_y^*\| .  \tag{H4}
$$

Let $U_i$ now be the map of Section 2 just on the original shell at $i$, and $U$ on their union. When the equation is homogeneous on the shell, one has
$$
                  \|L_i\Psi\|\le 32 K^{3/2}\|U_i\Psi\|.             \tag{H5}
$$
To verify take $\zeta$ supported in that shell and equal to one on the commutator support with Lipschitz constant at most two, vanishing near the outer faces. Test $C^2 E=f^2\varepsilon E$ against $\zeta^2 E$. With $A=\|\zeta C E\|$ and $B=\|E\|_{\rm shell}$ the curl product rule yields
$A^2\le16 f^2 B^2+(2/\pi)AB$.
Thus the local magnetic norm on the commutator support is at most $(4+1/f)B$ by (1). The multiplication term costs at most $16F B$ and the commutator costs at most $(5+1/f)B$. Use $B\le \sqrt K\|U_i\Psi\|$ and $F,1/f\le K$. This verifies (H5) also for fields continued through internal material discontinuities.

Apply (H5) on the left in (H4) and then on the right by the adjoint, each with the sources in the opposite shell. It follows that
$$
               \|P_x G P_y\|
       \le 1024 K^3 \widehat X_x\widehat X_y\|U G U^*\|.              \tag{H6}
$$
The conditional estimate (H3) can now be used on the **original** shells given all other data including the copies. An unconditional estimate on the full resolvent would not supply this independence. Also (H5) uses positive coverage in an essential way. It is not invoked for the moving-sphere examples.

## 4. Recursion and time bound

Let $b_j=\sup_{f\in J}\mathbb E X_{R_j}^{1/2}$. On the good event in (H2) the exponential conjugation of (13) gives $X_{R_0}\le d^{-1}e^{-d(R_0-4)}$, using $W\ge I$ and the wider shell. The shell is at least $R_0-4$ from the central cell. On the complement use
$\Pr\{\|G\|>t\}\le \min(1,K^{28}/t)$
from (11), $R_0\le K^2$ and $F/d\le K$. Integrating the minimum of $K^{-900}$ and $K^{28}/t$ bounds the contribution to the half moment by $2K^{14-450}$. Thus $b_0\le K^{-250}$.

Use the half power of (H6), conditional averaging as above, independence of the copies and the two interiors, and the sum over at most $(3R_j)^3$ endpoint cells. This gives for $j\ge1$
$$
 b_j\le(3R_j)^3\,32 K^{3/2}\,2 K^7 R_j^3 b_{j-1}^2
        \le K^{25}2^{6j} b_{j-1}^2 .
$$
Here $R_j\le 2^{j+1}R_0\le 2^{j+1} K^2$. The total logarithmic loss divided by $2^j$ in the iteration is at most $25\log K+12\log2<27\log K$. In particular
$$
 b_j\le K^{-200\cdot 2^j}\le e^{-d R_j/16}                          \tag{H7}
$$
because $dR_0\le1025\log K$.

For the passage to time evolution repeat the mesh argument in [O, Section 5](collars.md) with $\tau=\exp(-dR_j/256)$, box separation at least $3R_j$, and regularity threshold $\tau$ in (13). The weighted resolvent norm between the center and the outermost layer is at most $16X_{R_j}$. The probability of a simultaneous spectral approach within $\tau$ is at most $C R_j^9\tau$ for all sufficiently large $j$ by (9),(11) and independence. A nonresonant irregularity is detected with weighted norm $\ge\tau/2$ on a mesh of pitch $\le\tau^3/4$. Its probability is bounded by $C\tau^{-3-1/2}e^{-dR_j/16}$ by (H7) and Markov. Here $C$ is finite for fixed parameters. Use (19) with the regular factor $\tau$ at distances from $3R_j$ up to $3R_{j+1}\le9R_j$, and the same infinite-volume limit. The bound on the expected squared supremum is thus a polynomial in $R_j$ times $e^{-dR_j/256}$. Summation proves (H1), since $9\cdot256<8192$.
