# 58. Expansion with a transmission weight

**Proved.** We derive (56.2) by a short expansion under a changing probability measure on the past, and finish the proof of Section 56. The expansion avoids having to control cancellations in an approximation to the entire long product.

## 58.1 Adapted matrices

Consider (4.9) without matrix error, in the coordinates of Section 7.1. We require only that $b_j,h_j$ are stationary centered, bounded, uniformly rapidly local in independent labels, and that they depend only on the labels up to and including $j$. Use the nonresonance assumption of (4.9). We can start at zero with any deterministic past and draw independent fresh labels from zero onwards. From any fixed starting projective angle the log stretch is $S_n=\sum_{j=0}^{n-1}G_j$ with $|w_j|=1$ in (4.11). In this subsection write
$$
      Z_j=\mathbb E e^{-s S_j},\qquad
        [Y]_j=\mathbb E(Y e^{-s S_j})/Z_j,\qquad 0\le s\le 1 .
$$
We claim
$$
    \frac{\log Z_n}{n}
      = -\epsilon^2(s-s^2/2)\,\frac{\mathcal S_b(2\theta)}2
                  + o(\epsilon^2)+o_{n\to\infty}(1) .          \tag{58.1}
$$
The last error goes to zero as $n\to\infty$ at fixed $\epsilon$, with bounds uniform in the past and initial angle. Thus the two limiting bounds also apply after integrating over any initial angle distribution independent of fresh labels. No existence of an angular distribution invariant under the new weight is required.

Put $r=e^{2i\theta}$, $l_0=\lceil\epsilon^{-1/8}\rceil$ and
$$
  X_j=\operatorname{Re}(\bar b_j w_j),\qquad
  Y_j=|b_j|^2/2+
           \operatorname{Re}(ih_j\bar b_jw_j-\bar b_j^2 w_j^2/2).
$$
Then $G_j=\epsilon X_j+\epsilon^2 Y_j+O(\epsilon^3)$. We use $\operatorname{Av}$ for averaging over $0\le j<n$, suppressing terms tending to zero as $n\to\infty$ at fixed $\epsilon$. All computations can equivalently be done along subsequences on which the finite list of averages converges.

For $j\ge2l_0$, under $[\,\cdot\,]_{j-l_0}$, the new labels from $j-l_0$ onwards are fresh, independent of $w_{j-l_0}$. Thus the two factorizations used in Section 4.2 apply under that bracket, with error $O(\epsilon^5)$, by the same truncation to the most recent $\lfloor l_0/10\rfloor$ inputs. In particular for a coefficient at $j$ and one at $j-l$ with $l\le l_0/2$ we can take their stationary joint expectation separately from the remote angle. For $l>l_0/2$ a centered coefficient at $j$ separates with zero mean. Moreover changing the bracket from $j-l_0$ to $j$ multiplies the density by $1+O(\epsilon l_0)$ since each log stretch is $O(\epsilon)$. The angle itself can be replaced in a fixed power by the free rotation from $j-l_0$ at this cost. Consequently
$$
      [c_j w_j^m]_j=O(\epsilon l_0)
$$
for each fixed integral $m$ and each centered coefficient $c_j=b_j,\bar b_j,h_j$. Expand
$$
  [w_{j+1}^m]_{j+1}
      =\frac{[w_{j+1}^m e^{-sG_j}]_j}{[e^{-sG_j}]_j}
      = r^m[w_j^m]_j+O(\epsilon^2 l_0),\qquad m=1,2 .
$$
Indeed every linear correction is a sum of the centered terms just estimated, by (4.11). Averaging and dividing by $1-r^m$ gives
$$
      \operatorname{Av}[w_j^m]_j=O(\epsilon l_0),\qquad
      \operatorname{Av}[Y_j]_j=\tfrac12\mathbb E |b_0|^2+o(1),\qquad
      \operatorname{Av}[X_j^2]_j=\tfrac12\mathbb E |b_0|^2+o(1).
                                                               \tag{58.2}
$$
The last two use the same truncations, with the unweighted stationary second moment on the right and $|w_j|=1$. The initial $2l_0$ terms and the endpoints in differences of averages contribute $o_{n\to\infty}(1)$ even after the division at fixed $\epsilon$.

The tilt has an effect at the next precision in $[X_j]_j$. Define $w^0_i=r^{i-j+l_0}w_{j-l_0}$ for $j-l_0\le i\le j$ and $X_i^0=\operatorname{Re}(\bar b_i w_i^0)$. By expanding the density ratio and the direction separately,
$$
 \begin{split}
 [X_j]_j &=[X_j]_{j-l_0}
        -s\epsilon\sum_{l=1}^{l_0}
            [X_j^0 X_{j-l}^0]_{j-l_0}
               +O(\epsilon^2 l_0^2+\epsilon^5),\\
 \operatorname{Av}[X_j]_{j-l_0}
       &= \epsilon\sum_{l\ge1}\operatorname{Re}
                 \{r^l\mathbb E(\bar b_0 b_{-l})\}
                   +o(\epsilon),\\
 \operatorname{Av}\sum_{l=1}^{l_0}[X_j^0 X_{j-l}^0]_{j-l_0}
       &= \tfrac12\sum_{l\ge1}\operatorname{Re}
                 \{r^l\mathbb E(\bar b_0 b_{-l})\}
                   +o(1).
 \end{split}                                                     \tag{58.3}
$$
For the first equality the change of normalization multiplies a quantity of size $O(\epsilon l_0)$ by a factor differing from one by $O(\epsilon l_0)$. The linear density term can use the free rotations because the pointwise differences are $O(\epsilon l_0)$. For the second equality use the $l_0$-step iteration in Section 4.2 and the remote factorizations. The terms with a positive power of the remote angle cost $O(\epsilon^2 l_0^2+\epsilon^5)$ by (58.2) after averaging. For the third equality expand the two real parts. The terms with equal signs in the angle exponents cost $O(\epsilon l_0^2+\epsilon^5 l_0)=o(1)$ in total, and opposite signs give the displayed correlation by $w_j^0\overline{w_{j-l}^0}=r^l$. The series tails in both estimates vanish by rapid locality. Remote angle averages just shift the summation limits, at a bounded-index cost for each fixed $\epsilon$.

Finally
$$
 \log(Z_{j+1}/Z_j)=
 -s\epsilon[X_j]_j+\epsilon^2
   \left\{-s[Y_j]_j+\frac{s^2}2([X_j^2]_j-[X_j]_j^2)\right\}
       +O(\epsilon^3).
$$
Use (58.2)–(58.3) and $\operatorname{Av}[X_j]_j^2=O(\epsilon^2 l_0^2)$, meaning the average of the squares. The coefficient of the positive-lag real sum is $-s(1-s/2)$ and that of $\mathbb E|b_0|^2$ is half as much. This proves (58.1). All errors allow $s$ varying in the stated closed interval.

## 58.2 The line

Apply the **first** comparison in D3 to the integral defining $Z_n(s)$ of Section 56, with the same $s$ on each block. For an upper bound take the approximating product of D2 with iid label intervals enlarged at both ends by $\epsilon^6$ and exterior labels conditioned at their actual values. For a lower bound use that product on intervals **shrunk** by $\epsilon^6$, continuing the angle equations back to the true product on the original intervals. Both comparisons cost at most $\exp(Cn\epsilon^6)$, uniformly in $s$. This is exactly (D3), (D5)–(D7) for words partitioned into the short blocks there. These uses have fixed initial angle and no end subtraction. No assertion that individual long trajectories of the two media are close is needed.

The two approximating products have bounded endpoint changes to the adapted products of D2. Such changes preserve the angular integral up to bounded factors by (56.6) and its end multiplication estimate. The adapted product has the hypotheses of Section 58.1, with
$$
            \tfrac12\mathcal S_b(2\theta)
                  =\gamma/\epsilon^2+o(1).
                                                               \tag{58.4}
$$
In detail, D2 compares the coefficient before and after freezing to the past by (D3), and before and after bounded changes of coordinates by (4.10) applied with the damped rays. Those arguments work on the shrunk intervals too, whose lengths remain bounded below. The coefficient of (4.1) in either changed law differs by $o(1)$ from the original one. Couple labels by the affine interval maps, keeping auxiliary inputs and the intensity adjustment fixed. Use uniform first derivative bounds on (2.3) or Section 15.1 and uniform covariance tails, then (4.1) in the original law. This proves (58.4), with $\gamma/\epsilon^2$ bounded above and below by positive constants.

Thus (58.1) and both comparisons prove (56.2) for $q=s\le1$ by (56.10), (56.6). For $q\ge1$ use (56.3). This also gives an improvement of (D2) if desired. In the middle group in D4 use the full integral $J_1$. After deleting a bounded number of blocks at the ends the remaining intervals of (D10) are admissible for (57.1), since that enlargement decays faster than every fixed power of block distance on $J_1$ (here $J_1$ as an **energy interval** is as in D4). Conditional on removed inputs the cost of omission in the integral is bounded. Then (57.5), (56.10) bound that group by $C\exp(-R(1)(m-j))$ at the given energy. All constants can be taken uniform on the slightly enlarged compact energy interval in D4. Indeed $L$ and $B_*$ are bounded there and the angular coverage in (57.7) has a strict margin, so compactness gives uniform sizes of the auxiliary neighborhoods and difference boxes. The rest of D4 applies unchanged. Hence one can replace $c\inf_{J_0}\epsilon^2$ in (D2) by any positive number less than $\inf_{J_0} R(1)$. Here $R(1)$ varies continuously on the compact interval by (56.10) and continuity of the true finite products, so the enlargement can be made sufficiently small.

## 58.3 The stacks

For these laws (56.1) exists at each $q\ge0$ by a simpler argument. Use the stationary normalized transfers (5.6). For any block the norms with arbitrary occupied continuations or vacuum tails compare by fixed factors by Section 5.4. Hence the norm across $n+m$ rows is bounded by a constant times the product of the two norms computed with separate vacuum exteriors. The latter depend on disjoint bits. The logarithms of expectations of inverse $q$th powers of the vacuum norms are thus superadditive up to an additive constant. Dividing by length gives a limit by the block argument of Section 3.1 with signs reversed. The constant-factor comparisons and (3.2) give the same log limit for the transmission moments.

Use the exact adapted gauge of Section 7.1. The angle estimates there give (58.4) for this problem, by (4.10) and Section 6. Hence (58.1) and (56.6) give (56.2) through $q=1$ for the actual rates. In using (56.6) at $s=1$ the additional factor $1+x_n$ is at most linear in $n$, which has zero exponential rate. For $q>1$ use monotonicity and concavity of $R$ from $|t_n|\le1$ and Hölder. For any $0<h<1$,
$$
             R(1)\le R(q)\le
              R(1)+\frac{q-1}{h}\{R(1)-R(1-h)\}.
$$
Divide by $\gamma$, let $\epsilon\downarrow0$, then send $h\downarrow0$. This proves (56.2) also for the stacks. Here there is no assertion that the saturation identity (56.3) holds exactly at fixed parameters for the discrete-input stacks.

**Numerical.** [check_pressure.txt](../data/check_pressure.txt) includes a separate angular transfer calculation on a two-bit memory model with nonzero lag correlation, to check the real part and the factor $1-s/2$ in (58.3). The data in [the numerical notes](../NUMERICS.md) illustrate the size of the difference between log loss and mean power and the increasing statistical sensitivity of the latter to rare events. They do not resolve the limit of its log rate to high accuracy.
