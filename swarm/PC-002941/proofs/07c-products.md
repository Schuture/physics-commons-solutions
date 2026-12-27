# 7C. The smaller expansion rate is positive

**Proved.** Use Section 7B's effective speeds and covariance sums. For the $d-1$ nonnegative amplitude exponents $\gamma_i$ of the occupied symplectic product, in decreasing order, we prove
$$
 \sum_i\gamma_i=\tfrac12 k^2\sum_i S_i+o(k^2),\qquad
      \gamma_{d-1}\ge c k^2,\qquad
 \mathbb E\,s_{d-1}(P_N)^{-q}\le C e^{-c k^2 N}
                                                               \tag{7C.1}
$$
for some $0<q<1$, where $P_N$ is the product over $N$ occupied sites in bounded coordinates. The estimates are uniform in the parameter sets of Section 7B. They imply all the claims there. It is important that the proof work when the two leading noises are identical, without assuming a nonresonance between the two polarization speeds.

## C1. Adaptation and the leading martingale

Use Section 7.1 to make the transfer (7B.4) in the constant scaled coordinates of (7B.7) a function of the past through its current bit. The products, inverses and exponentially convergent ratios in that subsection work in any fixed size. They are symplectic here. All changes and the steps are identity plus $O(k)$ with uniform exponential locality and analytic dependence at $k=0$. For this last fact take a smaller complex disk on which the norm growth bounds in the ratio proof are still dominated by the exponential tail. Thus up through each fixed order the Taylor coefficients and normalized remainders have the same type of locality.

Put $\mathcal F_j=\sigma(\omega_i:i\le j)$ and use the versions of conditional expectation obtained by averaging fresh future bits for each past. The first-order coefficient of the new steps is
$$
     M+H_j,\qquad H_j=Y_j+B_{j+1}-B_j .
$$
Here $M$ is the mean rotation generator of speeds $m_i$, $Y_j$ is the centered generator of (7B.7), and the $B$'s are the sum of the first-order changes of variables in (7B.4) and Section 7.1 in the constant coordinates. The matrices $M,Y_j,H_j$ are real Hamiltonian, meaning $G^T J+J G=0$, by (7B.6) and differentiation of the symplectic identities for the transformed transfer. We only need the $B$'s to be bounded and exponentially local, since it is their time differences that occur. The $H_j$ are centered, exponentially local and measurable through the current input. The $Y_j$ may depend on inputs on both sides.

Use the additional change at time $j$ by $\exp(k V_j)$ with
$$
 V_j=\sum_{l\ge0}\mathbb E(H_{j+l}\mid\mathcal F_{j-1}),\qquad
 D_j=H_j+V_{j+1}-V_j .
$$
The sum converges uniformly, is Hamiltonian and is exponentially local in the strict past, by centering and the change bound when replacing inputs at distances at least $l$. Indeed for pasts agreeing for the last $r$ indices the change in a summand is $O(e^{-c(l+r)})$. Then $D_j$ is a martingale difference and is diagonal in channels, of the form
$$
                   (D_j z)_i=i d_i z_i+i b_i\bar z_i           \tag{7C.2}
$$
with real bounded $d_i,b_i$ depending on the inputs through $j$. These symbols are the martingale coefficients here, distinct from $b_{i,j}$ in (7B.6). To verify this assertion put $\Delta_j=\mathbb E(\cdot\mid\mathcal F_j)-\mathbb E(\cdot\mid\mathcal F_{j-1})$. Then
$$
           D_j=\sum_{l\ge0}\Delta_j H_{j+l}
              =\sum_{l\in\mathbb Z}\Delta_j Y_{j+l}.
$$
Negative indices in the sum for $H$ vanish by adaptation. The differences of $B$ telescope since all terms involving $\Delta_j$ have exponential decay in $|l|$, by resampling bit $j$. This proves (7C.2). In stationarity let $\Sigma_{il}=\mathbb E b_i b_l$. Then $\Sigma_{ii}=S_i$. Indeed sums of $D_j$ differ from sums of $Y_j$ by bounded endpoints. Variances per length have the same limit by Cauchy–Schwarz, and for $D_j$ distinct summands are orthogonal. The same argument works for covariances. Thus $\Sigma$ is a bounded positive semidefinite real matrix with strictly positive, uniformly bounded below diagonal.

The exact adapted transfer now has the form
$$
                   \mathcal R\exp\{k D_j+k^2 G_j(k)\},
 \qquad (\mathcal R z)_i=e^{ik m_i} z_i .                       \tag{7C.3}
$$
Use the matrix log series at identity after removing the rotation. The log of a symplectic matrix near identity is Hamiltonian, by the identity for its inverse with $J$ and transpose and the power series. Thus $G_j$ is Hamiltonian, adapted through $j$, bounded and exponentially local uniformly. All basis changes and inverses used so far are uniformly bounded, so it suffices to prove (7C.1) for (7C.3).

## C2. Averages on one block

Fix any past before time zero. In this section take $N=\lceil T/k^2\rceil$ with $T\ge1$ fixed. Write $\langle\cdot\rangle_N$ for the average of expectations at times $0,\ldots,N-1$ with independent future bits and arbitrary deterministic initial data. All $o(1)$ below are uniform in the past, angles allowed in Section 7B and initial data, for fixed $T$ as $k\downarrow0$.

Track a normalized real vector, represented by $z\in\mathbb C^{d-1}$ with $\sum|z_i|^2=1$. Track also an arbitrary Lagrangian plane, a real subspace of dimension $d-1$ on which the bilinear form with matrix $J$ vanishes. Any real orthonormal frame of this plane is a unitary matrix $Q$ in the complex representation $z=x-i y$. In fact the real part of its complex Gram matrix is the Euclidean Gram matrix and the imaginary part is the signed skew form. Its real volume stretch under a symplectic step is therefore the absolute complex determinant of the transformed frame, since the image is again Lagrangian. Put
$$
                   W=\bar Q Q^* .
$$
This is independent of the orthonormal frame by real orthogonal invariance. It is unitary, and if a symplectic matrix acts on $z$ as $Lz+B\bar z$, then the new $W$ is $(\bar L W+\bar B)(L+B W)^{-1}$, by using the image frame before real orthonormalization. The updated normalized $z$ and updated $W$ are functions of their respective old values and the step. They are uniformly smooth near a rotation, by the nonzero stretch and invertibility in this formula. Both variables are functions of the past before the step.

We use two elementary averaging rules.
* In a bounded product of a fixed number of current coefficients from $D_j,G_j$ times a fixed Lipschitz function of the incoming $z,W$, the coefficient product can be replaced under $\langle\cdot\rangle_N$ by its stationary expectation at cost $o(1)$. Indeed take $l=\lceil k^{-1/2}\rceil$, discard the first $l$ terms and use the incoming variables $l$ times earlier to error $O(kl)$ since every step changes both by $O(k)$. Truncate the adapted coefficients to the last $l$ fresh bits with exponentially small error. These bits are independent of the earlier incoming variables and have their stationary law. Undo the replacement of incoming variables.
* Products of the incoming $z_i$ and conjugates and entries of $W,\bar W$ acquire under $\mathcal R$ the phase prescribed by $z_i\mapsto e^{ik m_i}z_i$, $W_{ij}\mapsto e^{-ik(m_i+m_j)} W_{ij}$. If the absolute frequency of such a fixed monomial is bounded below by a positive constant, its average is $o(1)$. Indeed the conditional expectation of the monomial after the step is its rotated value plus $O(k^2)$, since the first-order perturbation from $D_j$ has conditional mean zero. Sum the identity, divide by $N$ and then by the modulus of one minus the phase, which is $\gtrsim k$ for bounded frequencies bounded away from zero. The result is $O(k+1/(Nk))$.

Only sums of positive speeds bounded away from zero, or their negatives, will be dropped. In particular monomials involving $z_1^2\bar z_2^2$ will be retained.

## C3. Expected stretches

Let $L_N$ denote the accumulated log volume stretch of the chosen Lagrangian plane and $X_N$ the accumulated log stretch of a chosen real unit vector. Write $r_i=|z_i|^2$ at the incoming vector to a step. The two formulas needed are
$$
 \begin{split}
  \frac{\mathbb E L_N}{N k^2}
       &=\frac12\sum_i S_i+o(1),\\
  \frac{\mathbb E X_N}{N k^2}
       &=\left\langle\sum_i S_i r_i
             -\tfrac12\sum_{i,l}\Sigma_{il}
                         \operatorname{Re}(\bar z_i^2 z_l^2)\right\rangle_N
                         +o(1).
 \end{split}                                                     \tag{7C.4}
$$
To verify, a real Hamiltonian generator is of the form $L z+B\bar z$ with $L$ skew-Hermitian and $B$ complex symmetric, by the real block identity with $J$. Thus the direct terms from $G_j$ at order $k^2$ in the vector log are $\operatorname{Re}(z^* B\bar z)$, and for volume $\operatorname{Re}\operatorname{tr}(B W)$. Their averages are $o(1)$ after removing the $k^2$ by C2. Rotation on the outside of (7C.3) costs no stretch. The linear terms in $D_j$ have zero conditional mean.

For the remaining quadratic terms put $d=\operatorname{diag}(d_i)$, $b=\operatorname{diag}(b_i)$ just in this calculation. Then $D_j^2 z=(b^2-d^2)z$. For the Lagrangian volume the coefficient in the log determinant is
$$
      \tfrac12\operatorname{Re}\operatorname{tr}
                \{b^2-d^2-(i d+i b W)^2\}.
$$
This follows by factoring $Q$ on the right and expanding $\operatorname{tr}\log$. Terms containing $W$ average to $o(1)$ by the two rules and the rest is $\operatorname{tr}(b^2)/2$. For the vector put $\ell_i=\operatorname{Re}(i b_i\bar z_i^2)$. The log norm has first term $k\sum_i\ell_i$ and quadratic coefficient from $D_j$ alone
$$
       \sum_i \{b_i^2 r_i+d_i b_i\operatorname{Re}(\bar z_i^2)\}
                         -(\textstyle\sum_i\ell_i)^2.
$$
This follows by expanding half the log of the squared norm. In the squared sum the terms with all factors conjugated or all unconjugated are dropped by C2. The remaining coefficient is exactly the second sum of (7C.4), with the indicated minus sign and factor one half. All remainders per step are $O(k^3)$ uniformly. This proves (7C.4).

## C4. A strict gap even for correlated polarizations

For $d=2$ there is just one channel, and the first equality of (7C.4) gives uniformly positive expected log stretch on each real line. Suppose $d=3$. The difference between the right sides of (7C.4) is $\langle D(z)\rangle_N+o(1)$ with
$$
 \begin{split}
    D(z)&=\tfrac12(S_1 r_2^2+S_2 r_1^2)
                     +\Sigma_{12}\operatorname{Re}(\bar z_1^2 z_2^2)\\
        &\ge\tfrac12(\sqrt{S_1}r_2-\sqrt{S_2}r_1)^2 .
 \end{split}                                                     \tag{7C.5}
$$
Here $|\Sigma_{12}|\le\sqrt{S_1 S_2}$. The lower bound can vanish. We prove there are $T,c_0>0$ such that for small $k$
$$
                           \langle D(z)\rangle_N\ge c_0 .       \tag{7C.6}
$$
This step is needed also for an input with circular polarization in the real phase space.

Set $r=r_1$ and $r_*=\sqrt{S_1}/(\sqrt{S_1}+\sqrt{S_2})$. The first-order change in $r$ is $2k(r_2\ell_1-r_1\ell_2)$, by expanding the normalized vector. Its conditional mean is zero. The full change $\Delta r$ has conditional mean $O(k^2)$. By the same averaging of squared terms as in C3,
$$
 \begin{split}
  k^{-2}\langle(\Delta r)^2\rangle_N
        &=\langle V(z)\rangle_N+o(1),\\
  V(z)&=2\left[(S_1+S_2)r_1^2r_2^2
           -2 r_1 r_2\Sigma_{12}\operatorname{Re}(\bar z_1^2 z_2^2)\right].
 \end{split}
$$
In particular $V\ge0$. At any zero of $D$, $r=r_*\in(0,1)$ and
$V=2(\sqrt{S_1}+\sqrt{S_2})^2 r_1^2r_2^2>0$.
By compactness of the permitted covariance matrices with diagonals bounded above and strictly away from zero, and of the unit sphere, there is a fixed $c_2>0$ with $D+V\ge c_2$ everywhere. Also $\langle |r-r_*|\rangle_N\le C\langle D\rangle_N^{1/2}$ by (7C.5). Now telescope $(r-r_*)^2$, bounding its total change by one and using the conditional mean bound on the cross term with $\Delta r$. It gives
$$
       \langle V\rangle_N\le 1/T+C\langle D\rangle_N^{1/2}+o(1).
$$
Fix $T$ with $1/T<c_2/4$ and take $k$ small enough. These inequalities imply (7C.6). The argument keeps all possible second-order couplings in $G_j$, even when the mean speeds coincide.

## C5. Iteration

For $d=3$ let $Y_N=L_N-X_N$ and for $d=2$ take $Y_N=L_N$. We have $\mathbb E Y_N\ge c_3 T$ in all the conditional experiments. Also $\mathbb E e^{2|Y_N|}\le C_T$. Indeed each log stretch is a sum of terms of size $O(k)$ with conditional mean zero plus a remainder bounded by $C k^2$ per step. Exponential moments at fixed parameters on either side are bounded by multiplying the conditional estimates $1+C k^2$ as in Section 7.3. This argument covers every shorter block as well. Thus there is a fixed small $0<q<1$ with $\mathbb E e^{-q Y_N}\le 1-q c_3 T/2<1$ by Taylor expansion. Iterate over blocks, keeping the current plane and vector as initial data at each conditional step. This gives the bound $C\exp(-c k^2 n)$ at any length $n$ for the negative moment of the volume stretch divided by the vector stretch in three dimensions, or just of the line stretch in two.

In dimension three the volume stretch is at most $s_1 s_2$ and $s_1$ is at most a fixed multiple of the largest of the four basis-vector stretches. Thus $s_2^{-q}$ is bounded by a constant times the sum of the four inverse ratio powers just estimated, using the same plane for all four. In two dimensions the norm bounds every line stretch. This proves the last assertion of (7C.1). By the endpoint comparison and (7B.8), $\|t_N\|^2\le\min(1,4/s_{d-1}(P_{\rm lead})^2)$, proving (7B.1).

For completeness, (3.1) applies to the operator norm and the top exterior power of order $d-1$ of this symplectic product. Their normalized log limits exist almost surely and in expected log. Since singular values occur in reciprocal pairs the rates give the claimed nonnegative exponents by subtraction if needed. Jensen applied to the negative moment gives the positive lower bound in (7C.1). To identify the sum, the top volume stretch is attained on a Lagrangian plane by the singular basis in Section 7B.4. A fixed finite net of the compact set of unit exterior vectors for such planes, at Euclidean mesh $1/2$, suffices to estimate that norm within factor two by the maximum over the net. For each starting plane in the net split a long product into length-$N$ blocks. Their conditional expected log stretches divided by $Nk^2$ are uniformly $\frac12\sum S_i+o(1)$ by (7C.4). Deviations from the conditional means have orthogonal increments between blocks and bounded second moments at fixed $k$. For $m$ blocks the expected maximum absolute accumulated deviation on the finite net is therefore $O_k(\sqrt m)$ by Cauchy–Schwarz. Divide by $mN$, let $m\to\infty$, then $k\to0$. This proves the sum formula. Finally (7B.8) and the bounded continuations give the claimed almost sure power-channel rates for each fixed crossing parameter.

**Numerical.** [check_channels.py](../scripts/check_channels.py) tests the conditional algebra by averaging the common rotation phase and taking small symmetric steps, including cases with identical noises and $D(z)=0$. [Its output](../data/check_channels.txt) illustrates the nonzero weight fluctuation in precisely that case.
