# Independent numerical checks for PC-002360

The claim tested here is finite. For the stated dimension-six mass terms and neutral scalar contributions, each of the 30 grid cells has an allowed choice of the varied coefficients that exceeds $T_0=10^{-10}$. This statement fixes the other parameters as in Section 6 of [solution.md](solution.md). It makes no assertion about another parameter point or an uncomputed threshold.

[Run the audit](audit.py) with `python3 audit.py` from this folder. The script reads [the real fit](fit_input.json) and uses [results_data.json](results_data.json) only for comparison. It does not import the production code. Its output is [audit_data.json](audit_data.json). The vacuum, loop and grid checks use 60 decimal digits without interval-arithmetic error bounds. Section 2.2 separately uses exact fractions conditional on the displayed input intervals.

## 1. Spectrum and running

Form $Y=(m_u+m_d)/(2v_\phi)$. The product of its three singular values is $|\det Y|$. Thus, for two triplets per singular value, the change to the inverse coupling is
$$
 \Delta a_6=\frac{2}{3\pi}\log|\det Y|=-3.57813677 .
$$
The check uses this determinant and independently computes the three eigenvalues of $Y^TY$. For the physical running, the eigenvalues of each full ${\cal M}_s{\cal M}_s^\dagger$ give the masses. Omit the six SM masses already included in $b_3=7$, then add four ${\cal E}$ masses. With 14 added Dirac fields the independent sum is
$$
 \frac1{0.1180} + \frac{7\log(M_G/M_Z)-(19/3)\log(M_c/M_G)}{2\pi}
 -\frac1{3\pi}\sum_{i=1}^{14}\log(M_G/m_i)=21.22604 .
$$
The change from $1.86167$ to $20.83367$ before resolving the physical ${\cal D}$ masses is exactly the difference between two lists containing eight and four copies per quartet.

## 2. Potential, loop traces and Wilson coefficients

The audit solves for real and imaginary singlet coordinates, with $\mathrm{Im}\,\rho=0$. The imaginary $\rho$ equation at $r>0$ is proportional to $\mathrm{Im}(\eta_1-0.7\eta_2)=0$. Using this rescaled equation avoids the small dimension-five prefactor. It checks all six unscaled derivatives at the root, computes the Hessian with a centered five-point derivative of the quartic gradient, and diagonalizes the six-dimensional matrix without first projecting the gauge direction. The gradient is polynomial of degree at most four, so the stencil is exact in real arithmetic. The script checks one zero eigenvalue, positivity of the other five and agreement with the physical squared masses in the main data.

For each scalar mode and colored matrix $M$, put $Z_f=M^\dagger f(MM^\dagger)$. Instead of using the reduced block expressions in Section 6, the audit contracts
$$
 \mathrm{Im\,Tr}\big[M^{-1}(H Z_W G+G Z_W H)\big],
 \qquad
 \mathrm{Im\,Tr}\big[M^{-1}G Z_{B_0}G\big]
$$
directly, with the vertices and kernels defined there. A partial-fraction formula evaluates $W$. The audit also differentiates a product of the four perturbed $4\times4$ determinants, including the four ${\cal E}$ copies, by opposite small displacements of every real input. The single unit $c^{11}_{12}$ determinant phase is $3.4814881\times10^{-10}$ rad.

### 2.1 A check without expanding the neutral scalar mixing

The following test specifies one way of holding the matched Hessian fixed. It concerns the same two radial modes and five physical singlet modes as the phase calculation. It assumes the diagonal blocks can be adjusted independently in the broken-phase EFT. No such adjustment is derived from a microscopic scalar potential.

Write $S=\mathrm{diag}(s_a)$, $g_a=U_a^T\Gamma u$, $l=2v_\phi g$, $d=2M_Gg$, $h=(125\ {\rm GeV})^2$ and $H=M_G^2$. Simply inserting the mixing vectors $l,d$ between the unaltered diagonal blocks $h,S,H$ would give the singlet Schur complement
$$
 S-(4v_\phi^2/h+4M_G^2/H)gg^T .
$$
Multiplying on both sides by $S^{-1/2}$ shows that positivity would require
$$
 (4v_\phi^2/h+4M_G^2/H)g^T S^{-1}g<1 .
$$
For $\gamma=(1,0.8,0.5,0)$ the left side is $21.10$. This illustrates why one cannot hold bare diagonal curvatures fixed and at the same time interpret the portal scan as a set of stable scalar vacua.

For the check use the adjusted squared-mass matrix
$$
 {\cal H}=\begin{pmatrix}
 h+l^TS^{-1}l & l^T & 0\\
 l & S+dd^T/H & d\\
 0 & d^T & H
 \end{pmatrix}.
$$
Eliminating the large radial direction gives the desired singlet block $S$. Eliminating this block then gives $h$. Hence ${\cal H}$ is positive definite. For the same portal example the light diagonal shift is $1.6234\times10^5\ {\rm GeV}^2$ and the nonzero eigenvalue of $dd^T/H$ is $2.8512\times10^{20}\ {\rm GeV}^2$. These are curvature adjustments in addition to the portal mass matching in Section 5.1.

Let $O^T{\cal H}O=\mathrm{diag}(s'_j)$. Rotate the Yukawa vertices by the same $O$. In sector $s$ this gives $Y'_{sj}=O_{r(s)j}H_s+\sum_aO_{aj}G_{sa}$, with $r(s)$ the light radial row for $u,d$ and the large radial row for $3,4$. The other five rows are labeled by $a$. `mixed_scalar_check` evaluates
$$
 -\frac{1}{16\pi^2}\sum_{s,j}
  \mathrm{Im\,Tr}\big[M_s^{-1}Y'_{sj}M_s^\dagger
       B_0(s'_j,M_sM_s^\dagger)Y'_{sj}\big]
$$
and the corresponding four single-state ${\cal E}$ terms. Here $M_s$ is the full colored block. For the working fit and the four portal choices $(0,0,0,0)$, $(1,0.8,0.5,0)$, $(1,-1,-1,1)$ and $(0,1,0,0)$, the absolute differences from the pure plus first-order mixed result are below $10^{-20}$ rad. These are spot checks of the mixing expansion after this specific matching. They do not control other loop corrections.

### 2.2 Uniform bound for the nonlinear mass determinants

[determinant_bound.py](determinant_bound.py) can be run independently with `python3 determinant_bound.py`, using just the Python standard library. It reads the decimal input matrices as exact fractions and checks the following rational inequalities before displaying rounded results. The bounds are conditional on these loose working intervals in GeV,
$$
\begin{gathered}
 4.14\times10^9<|e_1|<4.15\times10^9,\qquad
 3.77\times10^9<|e_2|<3.78\times10^9,\\
 \mathrm{Im}(e_1^* e_2)>1.55\times10^{19}\ {\rm GeV}^2,\qquad
 1.96\times10^8<r<1.97\times10^8,\\
 8.77\times10^{16}<\Lambda<8.78\times10^{16},\qquad 123<v_\phi<124 .
\end{gathered}
$$
The separate numerical audit checks these hypotheses at the stationary point. It does not enclose the stationary point by interval arithmetic.

Divide the first three rows of block $s$ by $V_s$ and the last by $M_D$. This leaves $X_s={\cal M}_s^{-1}\delta{\cal M}_s$ unchanged. The inverse of the scaled unperturbed block has upper-left block $R_s=V_s m_s^{-1}$ and last row $(-\sigma_s B R_s/M_D,1)$. Bound its absolute entries using $v_\phi<124$, $Y^{-1}=2v_\phi(m_u+m_d)^{-1}$ and $|B_j|\le\sum_a |e_a f_{aj}|$. With $C=5.6$ put
$$
 y=C\frac{(\sum |e_a|)^2}{\Lambda^2},\qquad
 a=C\frac{r\sum |e_a|}{\Lambda^2}.
$$
Each of the first three rows of the scaled perturbation is bounded by $(y,y,y,a)$ in absolute value. The last is bounded by $(0,0,0,y/y_D)$. Use the interval endpoints that increase each bound. Multiplying the two nonnegative bounding matrices gives $|X_s|\le A_s$ entrywise. The largest row sum $q_s$ of each $A_s$ is below $3.36\times10^{-8}$.

Expand $\log\det(I+X_s)=\mathrm{Tr}\log(I+X_s)$ on the branch through zero. The quadratic term is bounded in magnitude by $\mathrm{Tr}(A_s^2)/2$. For each power $j\ge3$ use $|\mathrm{Tr}(X_s^j)|\le4q_s^j$. Including the four ${\cal E}$ masses with $y_E=1$, the absolute error of the linear phase is at most
$$
 \sum_s\left[\frac{\mathrm{Tr}(A_s^2)}2+
        \frac{4q_s^3}{3(1-q_s)}\right]+\frac{2y^2}{1-y}
 <1.84\times10^{-17}.
$$
For the single unit coefficient in Section 6.1, the linear answer is
$$
 \frac{\mathrm{Im}(e_1^*e_2)}{\Lambda^2}\,v_\phi
  \big[m_u^{-1}+m_d^{-1}+4(m_u+m_d)^{-1}\big]_{11}.
$$
The bracket is positive for the supplied fit. Using the lower bounds on the numerator and $v_\phi$, the upper bound on $\Lambda$, and subtracting the remainder gives a determinant phase above $3.45\times10^{-10}$. This is a bound on the displayed mass perturbations. It does not estimate operators outside that list.

For the separate comparison at the five old scale pairs use $e'=v_\eta e/\|e\|$ and $c^{11}_{12}=-c^{11}_{21}=C$. The change to the $11$ entry of $Y$ is pure imaginary. Each block contributes $\arctan x_s$ with
$$
 x_s=2C\,\frac{v_\eta^2}{\|e\|^2}
 \frac{\mathrm{Im}(e_1^*e_2)}{\Lambda^2}(R_s)_{11}.
$$
Bound the signed sum of the linear terms below by rescaling the positive single-entry result with $v_\eta\ge10^9$. To bound the error, $|x-\arctan x|\le |x|^3/3$ follows by integrating $t^2/(1+t^2)$, and $2|\mathrm{Im}(e_1^*e_2)|\le\|e\|^2$. Using $v_\eta\le10^{10}$ in the error term gives a net phase above $1.22\times10^{-10}$. The code checks the fractions before rounding and also bounds the sum of absolute angles below $10^{-6}$ to exclude a branch wrap.

## 3. Sampling checks

### 3.1 Analytic quantiles for the extra Yukawa term

For (a) on the two lower sectors put $a_{ij}=2C\,\mathrm{Im}(z_{12})(Y^{-1})_{ji}$. The signed first-order contribution is
$$
 \sum_{ij}a_{ij}(U_{ij}-V_{ij})=X+R,
$$
where $U,V$ are independent uniform draws on $[-1,1]$, $X$ is the $11$ term, and $R$ contains the other eight. With $A=|a_{11}|$, the density of $X$ is $(2A-|x|)/(4A^2)$ on $[-2A,2A]$. The remaining terms have
$$
 |R|\le r_0=2\sum_{(i,j)\ne(1,1)}|a_{ij}|,\qquad
 \mathrm{Var}(R)=\frac23\sum_{(i,j)\ne(1,1)}a_{ij}^2.
$$
If $r_0<\min(t,2A-t)$, both endpoints for $|X+R|<t$ stay on their respective linear density segments. Integrating the two triangular tails conditional on $R$ and averaging gives
$$
 P(|X+R|<t)=1-\frac{(2A-t)^2+\mathrm{Var}(R)}{4A^2},\qquad
 t_p=2A-\sqrt{4A^2(1-p)-\mathrm{Var}(R)}.
$$
Here $r_0/A=0.2050$ and $\mathrm{Var}(R)/A^2=0.003963$. `split_yukawa_quantiles` checks the segment condition at the median and the 95th percentile. The population values for the absolute contribution are $(1.31396,3.48465)\times10^{-11}$ at $M_{\rm grav},C=1$ and $(8.88060\times10^{-10},2.35516\times10^{-9})$ at $\Lambda,C=5.6$. These values follow from the specified distribution without drawing a sample.

### 3.2 A bound from one pair in the total phase

Condition on all inputs except $c^{11}_{12},c^{11}_{21}$. Their contribution to the **combined linear mass phase** is $w(c^{11}_{12}-c^{11}_{21})$, where $w$ is the single-unit linear coefficient in Section 2.2. All other linear terms and the chosen loop terms give a shift independent of this pair. Let $\epsilon$ be the uniform log-determinant error in Section 2.2. Passing the nonlinear test implies that the shifted linear phase lies within $T_0+\epsilon$ of zero.

For independent uniforms on $[-C,C]$ the density of the pair's contribution is triangular, symmetric about zero and decreasing with distance from zero. The centered interval therefore contains the most probability of any interval of the same length, as can be seen by sliding either off-center interval toward the peak. For $x=(T_0+\epsilon)/(2Cw)<1$, integration gives
$$
 P(\text{pass}\mid\text{remaining inputs})\le 1-(1-x)^2=2x-x^2 .
$$
The phase range here is tiny compared to $2\pi$. Substituting the rational lower bound on $w$ and the upper bound on $\epsilon$ gives less than 0.0511 for $C=5.6$ and less than 0.269 for $C=1$. The same bounds hold after averaging the conditioned inputs. This argument uses the stated independent pair and the calculated mass and loop terms. It does not bound different coefficient laws or extra corrections correlated with that pair.

### 3.3 Fourier inversion for the combined test

Let the affine test be $b+\sum_i w_i X_i$, with independent $X_i$ uniform on $[-1,1]$. The $w_i$ include the half-widths 5.6 and 1. The characteristic function of each $w_i X_i$ is $\mathrm{sinc}(w_i t)=\sin(w_i t)/(w_i t)$. Inverting on the symmetric interval gives
$$
 P=\frac{2}{\pi}\int_0^\infty
   \frac{\sin(T_0 t)}{t}\cos(bt)\prod_i\mathrm{sinc}(w_i t)\,dt .
$$
In the numerical integral divide $w_i,b,T_0$ by the largest $|w_i|$. With these rescaled weights in descending absolute order, the absolute tail above $Z$ is at most
$$
 \frac{2}{\pi k}\prod_{i=1}^k\frac1{Z|w_i|}
$$
for any $k$ nonzero weights. This follows by bounding $k$ factors with $1/(|w_i|t)$ and the others by one. The quadrature at $Z=128,256$ gives 0.0466601 in both cases. The tail bound concerns the omitted interval only. The finite-interval quadrature error estimate is numerical. The 4,617 hits in 100,000 draws are within one binomial standard error of the integral.

## 4. Explicit grid witnesses

Fix the other **varied** inputs to zero. At a point with endpoint phases $\theta_+$ and $\theta_-$, the triangle inequality gives
$\max(|\theta_+|,|\theta_-|)\geq|\theta_+-\theta_-|/2$. A common additive term cancels in the difference. All the tested phases are far from a $2\pi$ wrap.

| $v_0$ | Number of cells | Only entry varied | Smallest half-separation in radians |
|---|---:|---|---:|
| $10^8,3\times10^8$ | 10 | $\gamma_{22}=\pm1$ | $7.4280\times10^{-10}$ |
| $10^9,3\times10^9,10^{10},3\times10^{10}$ | 20 | $c^{11}_{12}=\pm5.6$ | $2.1663\times10^{-10}$ |

For the first group, the first-order mixed trace is linear in the varied portal at fixed matched potential. Repeating both endpoints with the unexpanded scalar mixing of Section 2.1 gives the same minimum half-separation at the displayed precision. For the second group, the matrices stay triangular, so the exact determinant depends on neither $B$ nor the positive $M_D$ in its phase. Evaluating the three-dimensional diagonal blocks once per $v_0$ therefore covers all five $M_D$ values. The smallest half-separation in each group exceeds the bound. These witnesses check the conclusion independently of the simultaneous sign choices that maximize the linear sum in Section 6.4 of the solution.
