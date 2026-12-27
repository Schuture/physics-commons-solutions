# Energy spread of a level drawn by spectral count

**Proved.** Here is a version of the field statistic used in [the simulations](../NUMERICS.md) that has a continuum theorem. Use a torus of side $P$ tiled by conventional unit cells, near any prescribed twist in [Theorem S](fractional.md) under (F2), or in [J′](three.md). Use untwisted aligned tori for [C″](thin.md). The assertion is for each fixed twist allowed here. In the packing we measure reference energy, with the actual two weights of (1). With normalized eigenvectors put
$$
     w_{j,x}=\|P_x\Psi_j\|_W^2,\qquad
     R_j^2=\sum_{x,y} w_{j,x}w_{j,y}|x-y|_{\rm tor}^2,\qquad
     b_j=\sum_x w_{j,x}^2,
$$
using minimum-image Euclidean distance between the cell labels. Thus $R_j$ measures the distance between two independent draws from the **energy of one mode**, not distance to a particular defect. For a statistic $Q_j$ write
$$
       [Q]_I=\frac{\mathbb E\sum_{f_j\in I} Q_j}{\mathbb E n_P(I)} .
$$
This weights by spectral count both between and within realizations.

In S take any part of the window with lower bound $\mathbb E n_P(I)\ge c p P^3|I|$ and $p>0$. This includes Example 1 by (F4), which uses the same one-site test on twisted tori (the trial is supported in the interior of the cell), and Example 3 in the range of [(S2)](../cert/single.md), for sufficiently large $P$. In the packings take all of $J^\circ$ at sufficiently small contrast. Then for all Borel $I$ in that range of positive length, for sufficiently large $P$,
$$
    \begin{split}
       &\left[\sum_{x,y} w_{j,x}w_{j,y}
                       e^{\xi |x-y|_{\rm tor}}\right]_I\le C,\\
       &[R_j^2]_I\le C',\qquad [b_j]_I\ge c'>0 .                 \tag{EA1}
    \end{split}
$$
One can take $\xi=\alpha/256$ in S, $d/2^{55}$ in the packings. Constants can depend on the design but are independent of size, twist and frequency resolution. Multiple levels can use any measurable orthonormal eigenbasis. In particular the average mass of separations greater than $P/4$ is $\le C e^{-\xi P/4}$. We do not claim a useful numerical prefactor at small sizes.

## 1. A uniform two-point estimate for the amplitude model

Write $a,b$ for $A$-cell labels here. Let $P_a$ project on the entire $A$-cell. With $\rho(a,b)$ the maximum cyclic label distance, the following strengthening of [the crossing argument](spectral-average.md) holds under (F2):
$$
     \mathbb E \sum_{f_j\in I}\|P_a\Psi_j\|_W\|P_b\Psi_j\|_W
              \le C p |I|\exp(-\alpha A\rho(a,b)/64).             \tag{EA2}
$$
First we need a higher moment in (D5). Conditional on any activation set, its right side is bounded in probability $L^{7/6}$, uniformly in $P,i,\theta,f$. In (D2) use exponent $7/8$ instead of $s=3/4$. Its proof only uses (F8), valid for this exponent with $4/(1-7/8)$. In (D4) **keep** the power $s$ in the sum. Minkowski gives
$$
 \left\|\sum_l |a_l|^s\right\|_{7/6}
       \le \sum_l(\mathbb E |a_l|^{7/8})^{6/7}
       \le (2C_{7/8})^{6/7} W_0^2 .
$$
Indeed the deterministic singular values on the outside contribute just their $s$ powers. Use (F9) and pass from finite sums by monotone convergence. This proves the desired bound for $n_i$ in (D5) without a power of the volume.

Now for each site $i$ let $a_i$ be the farther of the two observations from $i$, at maximum label distance $r_i$. If $r_i\ge8$, take a smaller torus of radius $R=\lfloor r_i/2\rfloor$ centered at $a_i$, in $A$-cells. This is an ordinary local restriction with its own periodic boundary, not containing $i$. Use
$$
      h_i(f)=\min(1,\|P_{a_i}(T_{\rm small}-f)^{-1} S_R\|_W)
$$
with the outer layer of $A$-cells $S_R$, taking one at a pole or for $r_i<8$. Use the cutoff of (15), of slope at most two within that layer so the curl commutator costs at most one. For **any** normalized global eigenfield at $f$ the product on the left of (EA2) is bounded by $h_i(f)$. Twists can be put outside this local restriction. At each fixed $f$, (F15) on the small test and summation over the shell, including weight conversion, give
$$
     \mathbb E h_i(f)^7\le \mathbb E h_i(f)^s
                   \le C(1+r_i)^9 e^{-\alpha A r_i/2}.
$$
These tests and their bounds do not involve site $i$. They use the full unconditioned law on the other sites.

As in (D6) the sum of partial decreases over all active sites for one rank at almost every parameter in the window has a lower bound $v_*>0$ independent of side. Indeed the cluster bound used there holds on each normalized vector by the gap and the partial responses are scalar almost everywhere by (D13). Multiply by the product of the observed norms, then for each coordinate use the bound $h_i$ for that product. Inserting (D6), summing the ranks and using (D5) gives the upper bound
$$
    \frac p{v_*}\sum_i\int_I
           \mathbb E_{-i}\{n_i(f)h_i(f)\}\,df
     \le C p |I| \sum_i (1+r_i)^{9/7}e^{-\alpha A r_i/14}.
$$
The last step uses Hölder with $7/6,7$ **after** integrating the activation flags of the other sites. It does not require any independence of the two factors. Take half of the exponential and use $r_i\ge\rho(a,b)/2$. Sum the rest by the cubic shell bound about $a$. This gives (EA2). This same estimate holds in density form for the sum defined by the tag at a fixed $f$ using (D12), with both local norms evaluated on the energy-normalized lifted vector. Indeed at a crossing bound the weight by $A_{\max}$ from (D10), multiply by $h_i$ and use (D5). This last statement bounds that particular tagged sum even at a multiple root and does not identify arbitrary basis-dependent densities at exceptional frequencies.

## 2. Geometry of the energy measurement

By (EA2), or (DA9) and (JA1), and $w_{j,x}w_{j,y}\le\sqrt{w_{j,x}w_{j,y}}$, we have the required bound on each pair of cells. In S pass to unit cells by restriction and use $|x-y|_{\rm tor}\le\sqrt3 A(\rho(a,b)+1)$. In the packing use the block-subdivision estimate of D′. Sum with the exponential weight over $y$, using the remaining exponential for summability, and then over the $P^3$ values of $x$. Divide by the lower count from (F4), (S2), (DB1) or (JA1). This proves the first bound of (EA1). It implies the second moment bound by exponential domination. Fix $r$ with $C e^{-\xi r}\le1/2$. For any probability vector $w$ on cells, Cauchy–Schwarz gives
$$
    \sum_{|x-y|_{\rm tor}\le r} w_x w_y
                \le (2r+1)^3\sum_x w_x^2,
$$
since for each possible offset its autocorrelation is bounded by the sum of squares. This proves the last inequality of (EA1).

**Proved control.** By contrast, take any common-amplitude Bloch sector on the pitch $A$ array, with $L=P/A$. Its cell weights repeat every $A$ with total mass $1/L^3$ per period. Thus
$$
                   b_j\le L^{-3},\qquad
                  R_j^2\ge (P^2-A^2)/4 .                           \tag{EA3}
$$
Indeed conditional on the two offsets inside a period the difference in each coordinate is a uniform shift by one of $L$ multiples of $A$. After reduction to the minimum image these real numbers form an arithmetic progression of step $A$, up to the tie convention at the endpoints. Their variance is $A^2(L^2-1)/12$, a lower bound for their second moment about zero. Sum over three coordinates. This control applies on the numerical lattice as well, using the sector basis for crossings between different sectors. It need not hold for arbitrary superpositions of degenerate sectors. [Small checks](../code/three.py) and [output](../data/three.log) include the periodic bound and exact finite autocorrelation comparison.
