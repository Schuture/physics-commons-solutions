# 4A. A shorter real-energy proof of (4.1)

**Proved.** This gives a second route for the main example, using just Sections 1–2, 3.1, 4.2 and the first part of 4.3 through (4.12). In particular the boundary-value argument of Sections 3.2–4.1 can be skipped for the leading term. The key is a conditional law estimate. Moving a distant input can have a large effect on a very long product. We hold output angles fixed by changing a small number of coordinates per block and compare probabilities, with a bound independent of the number of blocks.

## A1. The conditional law

Use an arbitrary deterministic initial direction at cell zero, with real matrices $M'_j$ from (2.6). Write $l=\lceil\epsilon^{-2/5}\rceil$, so $\epsilon l^2\to0$ and $p l\to\infty$ by $p\ge c\epsilon^{1/3}$. For $n\ge l$, draw labels on $[0,n)$ and fix **all** other labels arbitrarily. For any two such exteriors agreeing through $n+\lfloor l/4\rfloor-1$ on the right and everywhere on the left, the output direction at $n$ satisfies
$$
 \left\|\operatorname{law}_1(t_n)-\operatorname{law}_2(t_n)\right\|_{\rm TV}
       \le C_s\epsilon^s\qquad(s>0).
                                                               \tag{A1}
$$
Here TV can be defined by testing against arbitrary measurable functions bounded by one. A constant invertible change of basis preserves the assertion since the initial direction was arbitrary.

We detail the locality used below. For the step $(M'_j-R(p))/\epsilon$ we have bounded derivatives through order two in the sum norm over **all** label indices, with majorants having finite moments of every order in the distances to both inputs. For example with $m=1,2$ each derivative entry with indices $i_1,\ldots,i_m$ is $\le C_s(1+\max_h|i_h-j|)^{-s}$ for every $s$. Indeed differentiate the equation (1.2) twice. The first derivative is majorized as in Section 1.2 and the second by the same inverse convolution applied to sums of products of the first derivative bounds and identity kernels with two derivatives of the series. Distances are at most sums of distances along the corresponding convolution paths. All the moment estimates thus persist, by the factorial bounds. This calculation also applies to the multipliers of (2.5). In cell coordinates the transfer is analytic in the two displacements on a fixed neighborhood, with Taylor remainder after degree two in $W$ bounded with two displacement derivatives by $C|W|^3/p$ using (2.2), or the explicit interval matrices before rescaling. The cancellation in (2.6) is an identity on this domain. This proves the estimates. Along a change of exterior the first derivative difference in sum norm is therefore rapidly small in the distance to that exterior, by integration of the second derivative.

Partition the word into blocks $I_i$ of lengths between $l$ and $2l$. Write $x_i$ for the first label in block $i$, and $z$ for the other labels minus their respective first labels. Lebesgue measure is preserved and at fixed $z$ the permitted $x$ form a box. Denote the angle map of the block product by $f_i(t)$ modulo $\pi$, measured against $(\cos t,\sin t)$, using the lift close to $t-p|I_i|$. Every partial product in the block differs from its free rotation by $O(\epsilon l)$, by multiplication of (2.6). Put
$$
 F_i=f_i(\tau_{i-1})-\tau_i,\qquad D_{ih}=\partial_{x_h}F_i ,
$$
with $\tau_0$ fixed and **all output angles** $\tau_i$ held fixed when taking this derivative.

Uniformly in these angles,
$$
 c\epsilon l\le D_{ii}\le C\epsilon l,\qquad
 |D_{ih}|\le U_{ih}\quad(h\ne i),\qquad
 \max\{\|U\|_1,\|U\|_\infty\}\le C\epsilon,                    \tag{A2}
$$
with one deterministic nonnegative off-diagonal matrix $U$. Indeed use the product rule and bounded partial products and inverses. The off-diagonal entries are bounded by
$C\epsilon\sum_{j\in I_i,\,m\in I_h}(1+|j-m|)^{-4}$.
Sum across the ends of either interval for the two norms. This argument also bounds the total contribution from labels outside a block by $C\epsilon$, including the exterior.

For the diagonal, vary **all** labels together, then subtract this exterior contribution. With real solution $y_j=C\xi_j$ starting from a unit vector at the block entrance, the derivative of the exit angle is the following expression divided by the squared exit norm:
$$
 \begin{aligned}
 \sum_{j\in I_i} y_j^T (M'_j)^T J\dot M'_j y_j
 &=2\epsilon\sum_{j\in I_i}\xi_j^*
    \begin{pmatrix}
       -\dot g_j&i\dot B_j\\-i\overline{\dot B_j}&-\dot g_j
    \end{pmatrix}\xi_j
  +O(\epsilon(|W|+\epsilon)l).
 \end{aligned}
$$
This is telescoping of $y^TJ\dot y$ using determinant one, then (2.6) and $C^*JC=\operatorname{diag}(2i,-2i)$. The sum of $\overline{\xi_{j,+}}\xi_{j,-}$ has modulus at most $C(1+\epsilon l)/p$. Its next value is $e^{-2ip}$ times the old value up to $O(\epsilon)$ and there are two bounded endpoint terms. Thus the constant part of the off-diagonal from (2.9) contributes $o(l)$ inside the sum, and the lower bound there is
$(0.50-0.18)\sum_{j\in I_i}\|\xi_j\|^2-o(l)$.
This proves (A2).

The map $x\mapsto(\tau_i)_i$ defined by $F=0$ modulo $\pi$ has absolute Jacobian $|\det D|$ since the derivative of $F$ in the output variables is triangular with diagonal $-1$. It is injective. Two solutions with the same outputs have lift differences in $\pi\mathbb Z$ of size $O(\epsilon l)$, hence zero. Integrate (A2) along their segment and take a largest component of their difference. The induced density in angles and $z$ is consequently $a^{-n}/|\det D|$ on the image.

Interpolate the two systems $F$ and $F'$ by the straight line of lifts. The same (A2) holds and the inverse Jacobian at fixed angles is bounded entrywise in absolute value by
$$
    V=(c\epsilon l)^{-1}\sum_{h\ge0}\left(U/(c\epsilon l)\right)^h.
$$
For the replacement of the exterior, the sum over blocks of uniform bounds $b_i$ for $|F'_i-F_i|$ is $O_s(\epsilon^s)$ for every $s$, and likewise for the sum of the absolute Jacobian entry differences **at the same inputs**. Indeed sum the rapidly decaying tails beginning at distance $\lfloor l/4\rfloor$, using the product rule for a block, which costs at most a polynomial in $l$. There is no factor of $n$ here.

Continue the solution at fixed outputs and $z$. Absolute speeds are bounded by $r=Vb$ with $\sum_i r_i=O_s(\epsilon^s)$ for every $s$ by the column bound in (A2). Unless some label of block $i$ is within $2r_i$ of an endpoint, the implicit function theorem and compactness continue it to the other system. The discarded probability is at most $8l\sum_i r_i/a$, by the union bound. At corresponding solutions the change in $D$ still has absolute entry sum $O_s(\epsilon^s)$ for every $s$. For clarity, a single changed label at $m$ affects a block derivative row in sum norm per unit change by at most
$$
     C(1+l)^2\sum_{j\in I_i}(1+|j-m|)^{-3}.
$$
Use the second derivative bound for a differentiated factor, the first derivative sums on the other factors, and bounded partial products, also for the angular denominator. Sum first over $i$, then use the total label displacement $\le 2l\sum_i r_i$. Thus the absolute determinant ratio in either direction is $\le 1+O_s(\epsilon^s)$ by bounding $\det(1+(D'-D)D^{-1})$ by the product of row lengths and using the row bound for $V$. Both comparisons, with the discarded probabilities, give (A1) by integration against nonnegative tests bounded by one. This proof controls even the joint law of all block outputs.

## A2. Completion

Use (4.9) in the constant coordinates of (4.12), with no perturbation. In the proof of (4.10) take $L=l$, discarding the first $2l$ times in the long average. We verify the two factorizations used there. Truncate each coefficient at distance $\lfloor l/10\rfloor$, at cost $O_s(\epsilon^s)$ for all $s$. At time $j$ apply (A1) to $n=j-l$ to replace the inputs at indices $\ge n+\lfloor l/4\rfloor$ for the **remote direction only** by fixed ones. When multiplying by a coefficient at $j$ and possibly one at $j-h$ with $h\le l/2$, both truncated variables are exterior to the integrated word. They now separate jointly by independence. For $l/2<h\le l$ the truncated earlier coefficient might see labels inside that word. Keep the original blocks and change variables in the whole word as before. The proof of (A1) applies with a bounded Lipschitz weight in the labels inside the word, of bounded Lipschitz constant for their supremum norm, by the small preimage displacements. The truncated earlier coefficient has this property by the derivative bounds, with exterior labels in that coefficient unchanged. After replacement, the centered coefficient at $j$ is independent of everything else up to its truncation error, since the earlier coefficient uses no labels within $l/10$ of $j$. This proves the second factorization as well. Restoring remote marginal expectations costs the same by (A1).

The estimates (4.11) through (4.10) now apply verbatim since $\epsilon l^2=o(1)$. Average over the initial angle to compute (3.1), using the bounded integrated projection loss at the end of Section 4.2. Equation (4.12) and uniform covariance tails yield (4.1) and (4.2).

**Numerical.** [check_real.py](../scripts/check_real.py) and its [output](../data/check_real.txt) test the column and row margins, continuation displacement and determinant comparison in small padded periodic words. The finite difference determinant test reaches a roundoff floor.
