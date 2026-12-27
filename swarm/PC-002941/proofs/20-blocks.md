# 20. Bounds on the high Maxwell kernel and its dependence on the input

**Proved.** We work with (19.6)–(19.8). The purpose of this section is a uniform bound on higher cumulants of integrated matrix elements of $\mathcal L$. A crude estimate using a dependence radius of order $1/\kappa$ would lose too many powers. Instead we obtain deterministic summable matrix majorants with a loss that can be chosen small.

## 20.1 The physical inverse on balls

Index the balls by cluster $j\in\mathbb Z^d$ and within-cluster index $b$. Use the reference ball at the origin, translating the field on each actual ball back to it. The direct sum in one cluster is the fixed Hilbert space $\mathscr B$ of vector fields on the finite list of reference balls with ordinary $L^2$ norm. In these identifications let
$$
                  M= I K I,\qquad B=(\mathbf1+\lambda M)^{-1}
 \tag{20.1}
$$
on the occupied subspace of physical space. These letters are local to this proof. Norms of matrix entries $B_{ij}$ refer to $\mathscr B\to\mathscr B$.

We need uniform bounds for $B$ on $\ell^p(\mathbb Z^d;\mathscr B)$ for any **fixed finite list** of $1<p<\infty$, taking $a$ small enough for that list. The convolution $K$ has bounded Euclidean $L^p$ norms for these $p$, uniformly in $\kappa,\rho$. Its symbol is bounded with derivatives of order $l$ bounded by $C_l |q|^{-l}$ away from zero. Its kernel off the origin satisfies
$$
     |\partial_x^l K(x)|\le C_{l,N}|x|^{-d-l}(1+\kappa |x|)^{-N} .
 \tag{20.2}
$$
Indeed sum the dyadic frequency bounds of Section 9.2 for order zero, with all radii $\gtrsim\kappa$. This estimate and the $L^2$ multiplier bound give the stated $L^p$ bounds by the full proof in Section 11.3 (use the adjoint for duality). The same proof transfers them to the stationary multipliers, also for the scaled $u$ derivatives of $K(D+\kappa u)$ of any fixed order on $|u|\le 2L$, by modulation and the bounds for the differentiated symbols. At the small-frequency inner edge these derivatives are bounded because the scaling cancels the cutoff derivative costs.

The self blocks on the individual balls in (20.1) have uniformly bounded inverse after adding identity and contrast, by the same $L^2$ compression as in Section 19.2. This gives the $\ell^p$ assertion for the direct sum of self blocks. All other blocks of $M$ together have norm at most
$$
                       C_p(f a^{-d}+f) .
 \tag{20.3}
$$
For cluster indices at bounded distance, use (20.2) at the minimal inter-ball distance $\gtrsim a$ and the two $L^2$-to-volume factors $\sqrt f$ (one on the output restriction). For $\|i-j\|_\infty>10$, replace the kernel between balls by its value at $i-j$. The error in block norm is at most $C f(1+\|i-j\|_\infty)^{-d-1}$ by (20.2) and the bounded displacements. The remaining operator consists of ball integrals and constant outputs, giving a factor $C f$, with a lattice convolution by the values $K(i-j)$ for these distant indices. That lattice convolution is bounded on ordinary $\ell^p$ uniformly. In fact identify scalar or vector sequences with functions constant on unit cubes, apply the continuous $K$ operator, and average the output on cubes. This is bounded by the $L^p$ estimate. Deleting a fixed neighborhood of the diagonal preserves boundedness since every matrix entry there is bounded by the operator norm. For the rest the difference from point values is summable uniformly by the gradient estimate in (20.2). This proves (20.3). Invert on the list of spaces by a geometric series about the self blocks since $f a^{-d}\to0$. The inverses agree on finitely supported vectors by convergence of the same series, including on $\ell^2$.

## 20.2 A common summable majorant

For $\varepsilon=1/100$, there are deterministic scalar kernels $b_\kappa(j)\ge0$ such that
$$
        \|B_{ij}\|\le b_\kappa(i-j),\qquad
        \sum_j b_\kappa(j)\le C\kappa^{-\varepsilon}.
 \tag{20.4}
$$
At fixed $\kappa$ all moments can be taken finite, uniformly in the realization. Here is the proof, which is needed because an entrywise summation of a long series in $M$ need not converge.

For one coordinate write $\partial A$ for the matrix with entries $(i_s-j_s)A_{ij}$. For fixed $\kappa>0$ all iterates of this operation on $M$ are bounded on $\ell^2$ by (20.2) and absolute off-diagonal sums. They are the derivatives up to powers of $i=\sqrt{-1}$ of modulation by $e^{it j_s}$, i.e. conjugating the operator by this multiplication. The inverse family is thus smooth on $\ell^2$ and its derivatives have the corresponding entry formula. Repeated inverse differentiation expresses $\partial^n B$ for $n>0$ as a finite sum of constant multiples of
$$
             B\,(\partial^{l_1} M) B\cdots(\partial^{l_m} M) B ,
                \qquad l_i\ge1,\qquad \sum_i l_i=n .
 \tag{20.5}
$$
Factors of contrast are included in the constants. For arbitrary fixed order at fixed $\kappa$ this already gives rapid entry decay using a maximal coordinate.

For $n=d,d+2$, let $0<\tau<1$ be such that $d(1-\tau)=\varepsilon/2$. Start on the right of (20.5) with reciprocal exponent $(1+\tau)/2$ and at each $\partial^l M$ decrease it by $\tau l/n$, ending at $(1-\tau)/2$. These give a finite list of intermediate $\ell^p$ spaces as in Section 20.1. For each step the scalar kernel majorant of $\partial^l M$ is bounded by
$$
           C_N(1+\|j\|_\infty)^{-d+l}(1+\kappa\|j\|_\infty)^{-N}
$$
by (20.2), with constants depending on the fixed $a$. Its $\ell^s$ norm for $1/s=1-\tau l/n$ is $\le C\kappa^{-l+d\tau l/n}$ by summing shells, using $l-d\tau l/n>0$. This is also the step norm by the convolution inequality. For clarity, for nonnegative $k,f$ and $1+1/q=1/p+1/s$ with $q>p,s$, split each summand $k f$ as $(k^s f^p)^{1/q} k^{1-s/q} f^{1-p/q}$. Use Hölder with the three reciprocal exponents $1/q,1/s-1/q,1/p-1/q$, then sum the $q$th power over output sites. This gives $\|k*f\|_q\le\|k\|_s\|f\|_p$. Apply to the inner block norms.

Consequently the norm of (20.5) between its endpoint spaces is $\le C\kappa^{-(n-d\tau)}$. These compositions give the same matrix entries as the $\ell^2$ formula, by applying to finitely supported inputs and approximating in the common spaces at each step. Test on input at a single cluster and restrict to one output cluster. Taking a maximal coordinate and combining the two orders with the direct norm bound gives
$$
          \|B_{ij}\|\le
    C\kappa^{-\varepsilon/2}
       (1+\|i-j\|_\infty)^{-d}(1+\kappa\|i-j\|_\infty)^{-2}.
 \tag{20.6}
$$
Its sum is $\le C\kappa^{-\varepsilon/2}(1+|\log\kappa|)$, proving (20.4). For finite moments of every order at fixed $\kappa$ one can take the actual supremum of entry norms over configurations with given index difference, using the higher-order $\ell^2$ estimates as well.

### Meaning on stationary fields

The physical action using the ball matrix $B$ is valid for our stationary lifts. For any fixed $\kappa$, (20.2) and (20.4) give absolutely summable block actions on fields of at most polynomial growth in local $L^2$. Such growth holds a.s. for stationary lifts by Section 8.2, also on the displaced clusters by bounded enlargement. On those sequences the two inverse identities extend by absolutely convergent double sums. The stationary action of $I K I$ agrees with its ball matrix by the local singular convolution splitting after (9.11), using smooth high-frequency regularization on nearby cubes and summable tails off them. Thus the stationary solution after compression to the balls agrees with the physical matrix action there. Applying this to (19.7) identifies the two meanings of $\mathcal L$. All these operations include the plane phase on the physical lifts.

After expectation over labels the physical operator has integer-periodic block matrix in ordinary unit cubes, with summable entry norms. Indeed each cube meets only a bounded number of neighboring clusters, with restriction maps of norm at most one. On an integer plane phase $e^{i\alpha\cdot j}$ of the cube index the mean operator therefore acts by the corresponding Fourier series of blocks on the within-cube variable. Applying this to the translation representation of Section 8.2, the two low cutoffs select at most one harmonic $e^{iq\cdot x}$ per such phase, because their support has diameter $4L\kappa<2\pi$. The diagonal matrix coefficient at this harmonic is the expected one-cell plane matrix element of $\mathcal L$, which by (19.8) is $\rho C^\kappa_{q/\kappa}$. This proves (19.9). Equivalently one may integrate output over the balls of the cluster of index zero, by translating the pieces of the cube integral by their cluster indices. The response with the phase removed is stationary, so these two expectations are equal.

## 20.3 Random matrix elements and mixed input differences

Write $\mathcal B_j$ for the union of the balls indexed by cluster $j$. For $|q|,|q'|\le 2L\kappa$ put
$$
 B_j(q',q)=\int_{\mathcal B_j}
         e^{-iq'\cdot(x-j)}
         \left[\mathcal L e^{iq\cdot(\cdot-j)}\mathbf1\right](x)\,dx,
 \qquad b_j=B_j-\mathbb E_\xi B_j .
 \tag{20.7}
$$
The input consists of the plane times the constant columns. These are the analogues of (16.7). For centering at the operator level, split $\mathcal L$ into the operators with output restricted to $\mathcal B_j$, then subtract **the expectation of each such operator**. Their sum subtracts the entire periodic mean. Thus the use of moving clusters introduces no random partition of the already averaged kernel. In particular the matrix elements of the centered insertions are exactly $b_j$ even with the auxiliary random shifts.

Let $\Delta_l$ mean taking the difference between two choices of label $l$ with other labels held fixed, allowing a supremum over choices. For a list of distinct labels $l_1,\ldots,l_s$, the mixed difference is the alternating sum over the $2^s$ choices using one pair of values per label. Include the finitely many input types in the index set. We claim for $s\ge1$
$$
 \sum_{l_1,\ldots,l_s}^{\rm distinct}
     \sup \|\Delta_{l_1}\cdots\Delta_{l_s} b_j(q',q)\|
          \le (C s)^{C s}\kappa^{-\varepsilon(2s+1)} .
 \tag{20.8}
$$
Suprema may be taken over all configurations and changes, momenta in the indicated support and $\rho$ in the complex parameter disk. The corresponding bound with no differences is $C\kappa^{-\varepsilon}$. At fixed $\kappa$ the sums for fixed $s$ are finite with any fixed polynomial weights in distances of labels from $j$, and with any fixed derivatives in $q,q'$.

First consider $M_{ij}$. A single input change displaces the centers in cluster $i$ by at most $C e^{-c\sqrt{\operatorname{dist}(l,i)}}$, by (C4) or Section 14. The self block is unchanged. Other blocks between separated balls are Lipschitz in the centers with constants bounded by a summable majorant $g_\kappa(i-j)$ of mass at most $C\kappa^{-\varepsilon}$ and rapid tails for fixed $\kappa$. For large separations use (20.2) for the gradient. At bounded distance use the uniform lower bound on separation for fixed $a$, using first the derivative bound for small moves and the size bound divided by a fixed minimum move for larger changes. There is no need for separation along arbitrary interpolation paths. Hence the mixed difference is bounded by
$$
 C\,2^s g_\kappa(i-j)
      \exp\!\left[-c\sqrt{\max_{1\le a\le s}
                  \min(\operatorname{dist}(l_a,i),\operatorname{dist}(l_a,j))}\right].
 \tag{20.9}
$$
Indeed take first the change with greatest distance from the two clusters and bound the remaining alternating sum. The sum of the exponential over the lists is at most $(Cs)^{Cs}$ by counting sites in the union of two radius-$R$ cubes and summing against $e^{-c\sqrt R}$. The output and input plane vectors restricted to the translated balls satisfy the corresponding one-site estimates, since their local expressions are Lipschitz in the displacement. A phase depending only on the index separation has modulus one.

For the inverse use the finite-difference product rule. If the two values for each input are denoted 0 and 1 for this rule only, $\Delta_J(P Q)$ is the sum over $A\subset J$ of $\Delta_A P$ evaluated at 1 on $J\setminus A$, times $\Delta_{J\setminus A}Q$ evaluated at 0 on $A$. This follows by repeating the two-term difference rule. Apply it to $(\mathbf1+\lambda M)B=\mathbf1$ and solve for the top difference of $B$. Recursion expresses a difference of order $s$ as a sum over ordered partitions of those labels, each term a product of $k$ nonempty differences of $M$ alternating with $k+1$ copies of $B$, $1\le k\le s$, at configurations of the two choices. Signs and powers of $\lambda$ cost at most $C^s$ per term.

Apply the product rule also to the plane factors in (20.7). The number of terms is bounded by $(C s)^{C s}$ (assign each label to an ordered block or an endpoint). In the sums over label indices take absolute values and drop the distinctness restriction **between** the factors. Thus (20.9) is summed on the list of its own factor, and the products of the resulting powers of block sizes are bounded by $(C s)^{C s}$. Sum the intermediate cluster indices by the scalar convolution majorants (20.4) and (20.9). There are at most $2s+1$ such matrix factors, and the external plane norms on each cluster are uniformly bounded. This proves (20.8). Polynomial weights and momentum derivatives at fixed $\kappa$ use only polynomial moments of these same estimates, since distances along a finite product are bounded by sums of step lengths.

In particular the matrix elements are continuous on the compact product of input spaces. For a direct verification the center map is continuous on every fixed finite set of sites. In the inverse difference $B'-B=-B'\lambda(M'-M)B$, summable bounds at fixed $\kappa$ permit taking limits termwise when the configurations converge. Use the analogous argument on the plane factors. The estimates therefore also hold when all but finitely many labels are frozen, with convergence to the original variables as the frozen region recedes.

**Numerical.** [The vector checks](../data/check_linewidth.txt) test the inverse commutator formulas and the convolution exponents. [The finite-difference checks](../data/check_cumulants.txt) test the inverse recursion through order five.
