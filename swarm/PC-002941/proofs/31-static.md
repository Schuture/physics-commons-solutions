# 31. The limiting static parameters and a choice of the law

**Proved.** The purpose of the very separated length scales is to be able to use qualitative homogenization at each finite stage. Here we prove the particular homogenization statements needed and give an inductive choice of the scales. No quantitative rate of convergence for general stationary media is required.

## 31.1 Static formulas

In the stationary space of (8.2) use the full label probability space, even when just a subset of the inputs is used in a particular field. Use $D$ at zero momentum. Write $Q_0=1-P_0$ with the usual identification of $P_0$ with the orthogonal projection to constants. The only kernel of $D$ consists of constants, by the explicit frequency representation. For a stationary geometry in Section 28 put
$$
 U=X V_0 X\quad\text{at }p=0,\qquad
 L_0=Q_0\Pi(D) \quad\text{for vectors}.
$$
Here $L_0$ is a projection and $\Pi(0)$ can be set to zero. For the Maxwell case and constant vector $e$ define
$$
       F_e=e-(1+L_0 U L_0)^{-1}L_0 U e .
$$
The inverse exists since $\|U\|\le C f<1/2$ by Section 29. The real scalar static correction $C$ is specified by
$$
 \begin{array}{ll}
 C=P_0 U P_0 &\text{scalar},\\
 C e=P_0 U F_e &\text{Maxwell}.
 \end{array}                                                     \tag{31.1}
$$
In the second line the matrix is scalar by signed-permutation symmetry. We use only such laws for these formulas. In the first line equivalently $C=\lambda^2\langle I-\phi, |D|^{-2}(I-\phi)\rangle$ by the gap. With all $b$'s replaced by $b+s$ write the quantity as $C(s)$, so $C=C(0)$, $D_*=C'(0)$. All these definitions keep the deformation fixed. We use $C_{<l}(s)$ for the same construction retaining only the levels of (28.8) strictly below $l$, with the fresh iid inputs $\xi_j$ always retained.

These static formulas and their derivatives satisfy
$$
 \begin{split}
  |C(s)|+|C'(s)|+|C''(s)|&\le C_1,\qquad
       \varsigma C'(s)\ge c_*>0,\\
  |C_{<l}(0)-C|&\le C_1 l^{-2},\qquad
       |C_{<l}'(0)-D_*|\le C_1/l .                              \tag{31.2}
 \end{split}
$$
The first line holds also for every truncation, $|s|\le1/8$. The value of $c_*$ may be reduced. For the first line in the vector case note that
$$
    (1+C(s))|e|^2=\langle F_e,(1+U) F_e\rangle .
$$
This follows since $F_e-e$ belongs to the range of $L_0$ and $(1+U)F_e$ is orthogonal to that range. Differentiating therefore gives $\langle F_e,U' F_e\rangle$. Apply (29.5) to $X F_e$, of norm at least $|e|$ by its constant component. This also gives $1+C$ bounded below by a positive constant. The scalar derivative uses (29.5) just on a constant. All differentiation here is in bounded operators after compression by $X$, with uniform bounds by Section 29.2.

For the second line couple the full law and the truncation using the same inputs. Join them by linearly turning on the tail $\Delta b$ of (28.8), whose supremum is $O(l^{-1})$. The uniform two-derivative estimates in the supremum norm of $b$ give the derivative comparison and a quadratic remainder $O(l^{-2})$ in the value comparison. The first variation in $\Delta b$ vanishes. Indeed at the truncation all test fields $F_e$ are independent of the omitted levels, because the subspace using only the retained inputs and the auxiliary geometry is preserved by translations, the multipliers, and the inverse in (31.1). The derivative of $U$ in this direction is linear in the individual $\Delta b_j$ with coefficients using only retained inputs and the auxiliary geometry. Conditional expectation of each $\Delta b_j$ given those inputs is zero. The interchange follows by the summable influence majorants of Section 29.2: differentiating (14.4) gives summable rows in the site variables, and the other differentiated factors and inverses have summable block bounds. Thus for the differentiated form one may first truncate all site and block sums and then remove the truncations in the stationary matrix element by these bounds and Cauchy–Schwarz. This proves (31.2). In particular the difference of static centers from truncation is $o(H_l)$ despite the coarser supremum bound on the tail.

## 31.2 Qualitative approximation at a fixed stage

Hold $l$ fixed, the radii $R_1,\dots,R_{l-1}$ fixed, the laws truncated before level $l$ with common shift $|s|\le1/8$. Allow the compact class of $h$ from the end of Section 29, including when the intensity is not exactly uniform. In this subsection $G$ denotes the compression for this law. For
$$
 \begin{gathered}
   z=E+i\delta E^\mu H_l,\qquad 1/l\le\delta\le l,\qquad
            |p|\le M_l\sqrt E,\qquad M_l=H_l^{-2},\\
   A_l(p,z,s)=
    \begin{cases}
     |p|^2-(1+\lambda\phi)z-C_{<l}(s)z^2,&\text{scalar},\\
     A(p)-(1+C_{<l}(s))z\,\mathbf1,&\text{Maxwell},
    \end{cases}
 \end{gathered}
$$
we have
$$
            G_p(z)^{-1}= A_l(p,z,s)+o_l(E^\mu)                 \tag{31.3}
$$
uniformly as $E\to0$. Only $l$ above a fixed large $l_0$ need be considered so $lH_l<1/4$. The notation $o_l$ allows the rate to depend on everything fixed at this stage, with the uniformity just stated. To avoid a conflict with $A(p)$, the subscripted $A_l$ denotes the **whole approximate denominator**.

Use (29.4) with $Y=1$ near zero in Fourier variables. Take the Schur complement of $S$ to constants, with $p$ added to $D$ throughout. The compression to $Q_0$ is also invertible with inverse norm $\le C/\eta$ by (29.5) and its adjoint estimate. The off-diagonal blocks of $S$ are just those of $-z^\mu U_{p,z}$ with $U_{p,z}=X V_z X$ at momentum $p$. This operator converges in norm to $U$ as $p,z\to0$ by the block or multiplier estimates in Section 29. The convergence is uniform. All limit operators $U$ are norm continuous in the compact parameters $h,s$, again by using the smooth low ends and the relative-ball kernels of Section 29.2 on the same input space. Consequently vectors obtained by applying them to constants form compact sets in stationary space.

For scalars $E^2(Q_0 S Q_0)^{-1}$ on $Q_0$ is uniformly bounded at this stage and converges strongly to zero. Indeed the range of $Q_0 A_b(D) Q_0$ is dense in that subspace, and $Q_0 S Q_0$ converges to this operator in norm. On the range the claim follows by inserting and subtracting $Q_0 S Q_0$ before applying the scaled inverse. Approximation proves the uniform strong assertion, including on compact sets of input vectors. Thus the second Schur term beyond the constant compression is $o_l(E^2)$. This gives (31.3).

For vectors let $B_z= z[Q_0(A_b(D+p)-z)Q_0]^{-1}$ on $Q_0$. It is uniformly bounded at fixed stage and converges strongly to $-L_0$, by dominated convergence in the frequency representation since $Q_0$ removes the only atom at zero. The convergence is uniform in the indicated momentum and energy parameters by the pointwise bound away from zero and smallness of the low spectral tail of each fixed input. Write $U^Q_{p,z}=Q_0 U_{p,z} Q_0$. Then
$$
   z (Q_0 S Q_0)^{-1}=(1-B_z U^Q_{p,z})^{-1} B_z
             \ \longrightarrow\ -(1+L_0 U L_0)^{-1} L_0
                         \quad\text{strongly}.                 \tag{31.4}
$$
The inverse on the left side of the arrow, acting on $B_z$, is bounded because it equals $1+z(Q_0 S Q_0)^{-1}U^Q_{p,z}$. The limit is verified by multiplying the proposed solution by the denominator and using strong convergence on compact parameter families. Inserting (31.4) in the Schur complement gives exactly (31.1) and (31.3). These arguments can use any stationary realization of the given laws on the common product of inputs. They impose no regularity of a spectral density near zero for the nonconstant sector.

## 31.3 Specifying the missing scales

The following recursive choice makes the process precise. Fix $\rho,K,b_0,a$ in the order following (29.10). Choose $l_0$ large enough that the preceding bounds on $lH_l$ hold thereafter and $l_0\ge10$. Set $R_l=2^l$ for $l<l_0$ and $T_{l_0-1}=1/4$. Once the earlier radii are known, take $T_l$ to be the largest dyadic number $2^{-j}$, $j$ a positive integer, such that
$$
 \begin{gathered}
       T_l\le T_{l-1}/2,\qquad
       M_l\sqrt{T_l}< b_0/8,\qquad T_l\le 2^{-l},\\
 \|G_p(z)^{-1}-A_l(p,z,s)\|\le H_l^{30} E^\mu
   \quad\text{for all }0<E\le T_l
   \text{ and all parameters in Section 31.2}.
 \end{gathered}                                                 \tag{31.5}
$$
Take the bound in the second line for both equations if using the same contrast. It is permissible to restrict the first line also to any smaller fixed energy neighborhood of the deterministic estimates. Then set
$$
            R_l=\left\lceil 10^6 T_l^{-1000}\right\rceil .       \tag{31.6}
$$
This defines actual integers. Existence of the dyadic choice follows from (31.3); the exponent 30 simply gives spare precision. The order of definition is important: the second line of (31.5) uses **only** earlier radii and a fixed compact class of deformations. After choosing all the radii take the actual deformation from Section 28.3. The law never changes with the probed frequency. The construction is an existence prescription using static and damped resolvents, with no claim of practical physical sample sizes for this hierarchy. In particular the conditions on $R_l$ concern the law itself, independently of any measurement length.

**Numerical.** [The hierarchy checks](../data/check_hierarchy.txt) include the sign and local field inputs to (31.2). The estimates at each fixed stage used in choosing the radii are limiting arguments.
