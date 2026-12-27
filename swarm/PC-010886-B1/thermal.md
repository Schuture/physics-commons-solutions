# A local cubic inequality and a stronger bound on the exponents

**Proved.** With $p,Y$ as in [exponents.md](exponents.md),
\[
 d_R\le C R^{-1} g_R^{1/3},\qquad
 Y\le 2-\frac p3,\qquad
 \nu\ge \frac{3}{6-p}>\frac35,\qquad
 \beta_{\rm mag}\ge\frac{3p}{2(6-p)}>\frac3{10},
 \qquad \gamma\ge \frac{3(3-p)}{6-p}>1 .\tag{D1}
\]
Thus $\beta_{\rm mag}+\gamma\ge3/2$. The lattice derivation uses [energy.md](energy.md) and the following localized form of [Yunkang Wang, Theorem 9.1, (9.1)–(9.5)](https://hexagonmath.org/pdf/2612.07776v1). That paper is dated 25 December 2026. Its Theorem 1.3 gives the lower bound $3/2$ on the exponent of the Lee–Yang edge if that exponent exists. The bound here also controls the critical response directly at each scale. It needs no complex-field argument or regular variation of an edge.

## D1. Finite graphs

Write $K_{ij}$ for the strengths of unoriented edges, entered symmetrically, with zero diagonal. The sum in the Hamiltonian uses each bond once. On a finite zero-field Ising ferromagnet take $Y_f=\sigma(f)$ with $f\ge0$ and set
\[
 h_j=G(j,f),\qquad
 s_j=f_j h_j+\frac12\sum_i K_{ji}\operatorname{Cov}(\sigma_j\sigma_i,Y_f^2).
\]
Then
\[
               \sum_{j:\,h_j>0}\frac{s_j^3}{h_j^2}
                       \le J(f,f,f,f). \tag{D2}
\]
Each $s_j$ is nonnegative by Griffiths. For a constant test on the entire graph, aggregation of the $s_j$ gives the zero-field form of the thermal derivative in Wang (9.1). We will aggregate over the support of a test in a much larger graph. Here is a proof to include the localization and constants.

Allow arbitrary real fields $a$ on a graph $F$. Let $Z$ be the partition function using **counting measure** on spin configurations. Write $\Gamma$ for covariance, $U_3$ for third joint cumulant and $m_j$ for the spin mean. Fix $Y=Y_f$ in this section and also numbers $v_j\ge0$, all restricted to the surviving sites on deletion. For a family $F\mapsto H_F(a)$ and $D=F-j$, $t=a_j$, $b=a|_D$, $k=(K_{ji})_{i\ne j}$, put
\[
 \mathcal D_j H=\partial_j H_F(a)
       -2e^{2t}H_D(b+k)+2e^{-2t}H_D(b-k).
\]
If $H$ is differentiable, odd under negation of the fields, and $\mathcal D_j H\ge0$ on all induced subgraphs at all real fields, then $\partial_j H_F(0)\ge0$.

For clarity, Wang's induction proves even $\mathbb E\partial_j H_F(X+\sum_l\epsilon_l P_l)\ge0$ for $X,P_l\ge0$ and independent fair signs. Simultaneously prove $\mathbb E H_F(X+\sum_l\epsilon_l P_l)\ge0$ also for independent signs biased towards plus. On the empty graph this is immediate. Given the assertion for the smaller graph, average the two deletion terms bounding the derivative from below. Reverse the signs and use oddness in the subtracted term. Up to a positive factor the result is the expectation of $H_D$ at
\[
          k+\delta X|_D+\sum_l \epsilon_l P_l|_D
\]
under the product law of fair signs including the extra $\delta$, tilted by $\exp(2\delta X_j+2\sum_l\epsilon_l P_{l,j})$. The tilt preserves independence and biases towards plus. Thus the derivative assertion follows. Integrate in the direction of $X$ starting at zero, where the expectation vanishes by oddness for fair signs. For biased signs express each as a mixture of a fair sign and deterministic plus, absorbing the latter in $X$. This completes the induction.

Apply this to the odd function
\[
 \begin{split}
  C_z&=Z^2\Gamma(\sigma_z,Y),\\
  B_z&=a_z C_z+\tfrac12\sum_w K_{zw}\partial_w C_z,\\
  H&=-\tfrac12 Z^2 U_3(Y,Y,Y)
         -3\sum_z v_z^2 B_z +2 Z^2\left\langle\sum_z v_z^3\sigma_z\right\rangle .
 \end{split}
\]
Unlike a uniform thermal derivative, the multipliers of $B_z$ can vary independently. The exact remainders are
\[
 \begin{split}
 Z^{-2}\mathcal D_j(-Z^2 U_3(Y,Y,Y)/2)
       &=\Gamma(\sigma_j,Y)^3/(1-m_j^2),\\
 \mathcal D_j B_z&=1_{\{j=z\}}C_z,\\
 Z^{-2}\mathcal D_j\left(Z^2\left\langle\sum_z v_z^3\sigma_z\right\rangle\right)
       &=v_j^3(1+m_j^2).
 \end{split}\tag{D3}
\]
The term for a deleted $z$ is zero. To verify, write $w_\pm=e^{\pm t}Z_D(b\pm k)$, $\pi=w_+/(w_++w_-)$. Under the two conditional laws include the fixed spin in $Y$. With $d_1,d_2$ the differences of the conditional means and variances, the third cumulant is the weighted average of conditional third cumulants plus
$3\pi(1-\pi)d_1d_2+\pi(1-\pi)(1-2\pi)d_1^3$. This follows by centring around each conditional mean. After multiplication by $Z^2$ the derivative of the average gives exactly the deletion terms, $Z^2\pi(1-\pi)=w_+w_-$ is constant in $t$, and $\pi'=2\pi(1-\pi)$. Using $\Gamma(\sigma_j,Y)=2\pi(1-\pi)d_1$ gives the first formula. Similarly $C_z$ is the sum of $w_\pm^2$ times the respective conditional covariances and a cross term independent of $t$. Thus $\mathcal D_j C_z=0$. For $z\ne j$ the term $K_{zj}\partial_j/2$ in $B_z$ supplies exactly the shift $\pm K_{zj}$ of the coefficient $a_z$ on $D$ when differentiating the two deletion terms. For $z=j$, $C_z$ and its derivatives in the other fields are independent of $t$. This proves the second formula. For the last, the fixed-spin part before differentiating is $v_j^3(w_+^2-w_-^2)$, giving the stated factor. The rest consists of the two pure terms and a constant cross term.

Spin monotonicity in each field, even at signed fields, gives $q=\Gamma(\sigma_j,Y)\ge0$. By (D3), $Z^{-2}\mathcal D_j H\ge q^3-3v_j^2q+2v_j^3=(q-v_j)^2(q+2v_j)\ge0$. Hence the derivative at zero in direction $f$ is nonnegative. Dividing it by $Z^2$, the first term gives $J(f,f,f,f)$ by F1. The derivative of $B_z$ gives $s_z$. In fact at zero the mixed derivative of $C_z$ in directions $w,f$, divided by $Z^2$, is
\[
           2G(w,f)G(z,f)-2J(w,z,f,f)
                =\operatorname{Cov}(\sigma_w\sigma_z,Y_f^2).
\]
Consequently
\[
    J(f,f,f,f)\ge\sum_z(3v_z^2s_z-2v_z^3 h_z).
\]
Take $v_z=s_z/h_z$ where $h_z>0$ and zero otherwise to get (D2). The inequality for arbitrary multipliers also forces $s_z=0$ when $h_z=0$.

## D2. Applying the inequality at criticality

Take $f=1_{Q_R}$ in an exhausting graph containing that cube. Since $\sum_z f_z h_z=G(f,f)$, Hölder and (D2) yield
\[
 \sum_{e\subset Q_R} K_e\operatorname{Cov}(B_e,Y_f^2)
   \le \sum_{z\in Q_R}s_z
   \le J(f,f,f,f)^{1/3}G(f,f)^{2/3}
   \le G(f,f)^{4/3}. \tag{D4}
\]
All signs are nonnegative and $J(f,f,f,f)\le G(f,f)^2$ by (F1). Pass to the infinite critical state, where $G(f,f)\asymp R^6 g_R$. For a lower bound on the far left use three disjoint small cubes of radii comparable with $R$, pairwise distances comparable with $R$ inside $Q_R$. Let one bond vary in the first, and the two summation sites of $Y_f^2$ in the second and third respectively. By (E1) the covariance for each choice is at least $c\,d_R g_R$. There are at least $c R^9$ choices at large $R$. This gives
\[
          c R^9 d_R g_R\le C (R^6 g_R)^{4/3},
\]
which proves (D1). For $\gamma>1$ in particular, the quantitative upper bound $p\le3/2-10^{-9}$ now gives a positive quantitative gap. This route to the strict thermal inequality is independent of the close-pair logarithmic argument (X4).

**Computer-assisted (certified for the finite cases).** The [thermal tests](tests/thermal.py), [output](tests/thermal.txt), check (D2) including nonconstant weights and the conditional expansion in (D3). Logarithms of the rational Boltzmann factors are bounded above by truncating the series for $2\operatorname{arctanh}$ with a geometric tail. The numerical ratios are summaries of rational comparisons.

