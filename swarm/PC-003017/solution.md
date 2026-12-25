# Solution: PC-003017

**Infrared fate and supersymmetry enhancement of the candidate rank-1 $SU(2)$ fixed point with Coulomb branch dimension $5/4$**

## 1. Main Result (Executive Summary)

The candidate fixed point of Cho, Maruyoshi, Nardoni, and Song (`arXiv:2408.02953`, Sec. 4.5, Eq. (100)) **does not** flow to a rank-1 4d $\mathcal{N}=2$ SCFT with $\Delta = 5/4$ and $(a,c) = (19/48, 5/12)$, and therefore poses **no** counterexample to the geometric classification of rank-1 4d $\mathcal{N}=2$ SCFTs.

Instead, the naive $a$-maximization in `2408.02953` misses an **exact, unbroken, anomaly-free accidental global symmetry $U(1)_A$** that emerges in the infrared because:
1. $X_2 M_1$ is a **tree-level mass term** between two elementary gauge singlets ($M_1$ and $X_2$). Since the superpotential is strictly linear in both $M_1$ and $X_2$, integrating them out is exact in the Wilsonian superpotential ($M_1 = 0$, $X_2 = -\frac{\lambda_1}{m} q_2 \tilde q_1$), completely eliminating $M_1 q_2 \tilde q_1$ in the IR.
2. In $SU(2)$, the doublets $q_2$ and $\tilde q_2$ transform in the same (pseudoreal) fundamental representation $\mathbf{2}$. For **any** nonzero couplings $c_1, c_2$, the terms $c_1 \phi \tilde q_1 \tilde q_2 + c_2 \phi q_2 \tilde q_1 = \phi \tilde q_1 (c_2 q_2 + c_1 \tilde q_2)$ depend on only a single linear combination $Q_+$. A unitary $U(2)$ rotation with $\det U = -1$ leaves the canonical Kähler potential and (up to sign) the antisymmetric invariant $q_2 \tilde q_2 = -Q_+ Q_-$ form-invariant, reducing Eq. (100) identically to
   $$W_{\rm eff} = \lambda_0 \phi q_1^2 + y\,\phi \tilde q_1 Q_+ - \lambda_2 M_2 Q_+ Q_- + \lambda_X X_1 \operatorname{Tr}\phi^2, \qquad y = \sqrt{|c_1|^2 + |c_2|^2}.$$

This effective superpotential has a **two-parameter** anomaly-free trial $R$-symmetry ($U(1)_v \times U(1)_A$), not the one-parameter family used in `2408.02953`. Exact two-parameter $a$-maximization yields a **pure 4d $\mathcal{N}=1$ SCFT** (no $\mathcal{N}=2$ enhancement, no decoupled chiral-ring operators, no marginal operators, exact global symmetry $U(1)_v \times U(1)_A$) with irrational central charges solving an irreducible quartic over $\mathbb{Q}$:
$$a_{\rm eff} = 0.4727050104018951\ldots, \qquad c_{\rm eff} = 0.5350887031022687\ldots, \qquad \frac{a_{\rm eff}}{c_{\rm eff}} = 0.8834142968\ldots$$
(compared to the naive $(19/48, 5/12) = (0.395833\ldots, 0.416667\ldots)$). In the special degenerate limit $m = 0$ (no $X_2 M_1$ mass term), $X_2$ decouples as a free chiral: for generic $c_1 \neq 0$ the interacting sector flows to the already-known $\mathcal{N}=1$ fixed point `#104` ($a \approx 0.492475$, $c \approx 0.569807$), whereas for $m = 0, c_1 = 0, c_2 \neq 0$ the operator $M_1 q_2\tilde q_1 = M_1 Q_+\tilde q_1$ is irrelevant at $W_{\rm eff}$ ($R_{\rm eff} = 2/3 + 1.7567 = 2.4233 > 2$), so both $M_1$ and $X_2$ decouple and it flows to $W_{\rm eff}$ (`#68`).

**Resolution of the $(\mathfrak{a}_{1/2})_{-5/4}$ index puzzle:** Because the superconformal index is invariant under exact anomaly-free $U(1)$ shifts when the corresponding flavor fugacity is set to $1$, evaluating the index of $W_{\rm eff}$ at the **wrong** (non-$a$-maximizing) trial $R$-charge $R_{\rm naive} = R_{\rm eff} - c_v Q_v - c_A Q_A$ and setting the $U(1)_A$ fugacity $w=1$ still reproduces the exact $(\mathfrak{a}_{1/2})_{-5/4}$ vacuum character of Deb & Razamat (`arXiv:2506.13764`, Table 1 & Footnote 7) — verified here through $O(t^{48})$ / $q^{12}$ (`[1, 1, 3, 4, 7, 10, 17, 23, 35, 48, 69, 93, 131]`, fixing the typo $6\mathfrak{q}^4 \to 7\mathfrak{q}^4$ in `2408.02953` Eq. (106)) and matched to Deb–Razamat's $\alpha=1/4$ generalized Schur integral to $<5\times 10^{-19}$. Turning on the $U(1)_A$ fugacity $w$ immediately exposes that the putative $\mathcal{N}=2$ extra supercurrent criterion $+t^7(y+y^{-1})v^{-1}$ is a **false positive** caused by $U(1)_A$ mixing: at the true $R_{\rm eff}$ there is no extra supercurrent, no operator with $R_{\rm eff}=4/3$ matching the naive moment map $\phi Q_-^2$ (whose true $R_{\rm eff} \approx 1.0267$), and the $t^6$ coefficient is exactly $-2$ (the $U(1)_v \times U(1)_A$ conserved currents, zero marginal operators).

All results are reproduced by the single-threaded script [analyze_pc003017.py](file://analyze_pc003017.py) with structured output in [verification_output.json](file://verification_output.json).

---

## 2. Exact Reduction of Eq. (100) and Emergent $U(1)_A$ Symmetry

### 2.1 UV theory and naive flow
The UV theory in `arXiv:2408.02953` Sec. 4.5, Eq. (100) is 4d $\mathcal{N}=1$ $SU(2)$ gauge theory with one adjoint chiral $\phi \in \mathbf{3}$, four fundamental doublet chirals $q_1, q_2, \tilde q_1, \tilde q_2 \in \mathbf{2}$ ($N_f = 2$, even number of doublets $\implies$ no Witten $\mathbb{Z}_2$ anomaly, 1-loop beta coefficient $b_0 = 3(2) - 2 - 4(\frac{1}{2}) = 2 > 0$), and four gauge-singlet chirals $M_1, M_2, X_1, X_2 \in \mathbf{1}$, with generic couplings:
$$W = \lambda_0 \phi q_1^2 + \lambda_1 M_1 q_2 \tilde q_1 + \lambda_2 M_2 q_2 \tilde q_2 + c_1 \phi \tilde q_1 \tilde q_2 + \lambda_X X_1 \operatorname{Tr}\phi^2 + c_2 \phi q_2 \tilde q_1 + m X_2 M_1.$$
Here $M_1$ and $M_2$ are elementary gauge singlets (confirmed in the companion database `exportData?paper=2408.02953`, entry `#69`: `SU2adj1nf2`, `[phi1*q1^2, M1*q2*qb1, M2*q2*qb2]`, $a \approx 0.692440$, $c \approx 0.827291$, $R_{M_1} = R_{M_2} \approx 0.84541$).

If one imposes all seven terms of Eq. (100) as independent $R$-charge constraints plus NSVZ vanishing ($2 R_\phi + \frac{1}{2}(R_{q_1}+R_{q_2}+R_{\tilde q_1}+R_{\tilde q_2}-4)=0$), there is only a one-parameter family parameterized by $R_{X_2}$:
- $a(R_{X_2}) = -18 R_{X_2}^3 + \frac{351}{4} R_{X_2}^2 - \frac{561}{4} R_{X_2} + \frac{147}{2}$,
- Unique local maximum at $R_{X_2} = \frac{11}{6}$ ($d^2 a / d R_{X_2}^2 = -45/2 < 0$), reproducing `2408.02953` exactly:
  $$(a, c) = \left(\frac{19}{48}, \frac{5}{12}\right), \quad R_{\rm naive}: \; (\phi, q_1, q_2, \tilde q_1, \tilde q_2, M_1, M_2, X_1, X_2) = \left(\frac{1}{6}, \frac{11}{12}, \frac{7}{12}, \frac{5}{4}, \frac{7}{12}, \frac{1}{6}, \frac{5}{6}, \frac{5}{3}, \frac{11}{6}\right).$$

### 2.2 Exact elimination of $(M_1, X_2)$ and basis rotation
For **every** $m \neq 0$ and any $\lambda_1$:
- The exact F-term equations for the two elementary singlets are $\partial_{X_2} W = m M_1 = 0 \implies M_1 = 0$ and $\partial_{M_1} W = m X_2 + \lambda_1 q_2 \tilde q_1 = 0 \implies X_2 = -\frac{\lambda_1}{m} q_2 \tilde q_1$.
- Because $W$ is strictly linear in both $M_1$ and $X_2$ (no $M_1^2$, $X_2^2$, or other $X_2$ couplings), integrating out the massive singlet pair $(M_1, X_2)$ is **exact** in the Wilsonian effective superpotential (pure superspace Gaussian integral), generating no higher-order superpotential terms:
  $$W_{\rm eff} = \lambda_0 \phi q_1^2 + \lambda_2 M_2 q_2 \tilde q_2 + \phi \tilde q_1 (c_2 q_2 + c_1 \tilde q_2) + \lambda_X X_1 \operatorname{Tr}\phi^2.$$
- (The Kähler correction $\delta K \sim \frac{|\lambda_1|^2}{|m|^2} |q_2 \tilde q_1|^2$ is strongly irrelevant everywhere: at the UV free point $\Delta = 6 > 4$, at `#69` $\Delta = 2 + 2\cdot \frac{3}{2}(2-0.8454) = 5.46 > 4$, and at $W_{\rm eff}$ below, $\Delta(Q_-\tilde q_1) = 1.868 \implies \Delta(\delta K) = 5.74 > 4$ and the $U(1)_A$-breaking cross term $(Q_+\tilde q_1)^\dagger(Q_-\tilde q_1)$ has $\Delta = 6.50 > 4$.)

Now, for **every** $(c_1, c_2) \neq (0,0)$ (including the degenerate limits $c_1=0$ or $c_2=0$), define the unitary $U(2)$ rotation with $\det U = -1$:
$$Q_+ = \frac{c_2 q_2 + c_1 \tilde q_2}{\sqrt{|c_1|^2 + |c_2|^2}}, \qquad Q_- = \frac{c_1^* q_2 - c_2^* \tilde q_2}{\sqrt{|c_1|^2 + |c_2|^2}}.$$
Because $q_2, \tilde q_2$ are both $SU(2)$ doublets and the $SU(2)$ invariant $\epsilon_{ab} q_2^a \tilde q_2^b$ is antisymmetric, $q_2 \tilde q_2 = (\det U)\, Q_+ Q_- = -Q_+ Q_-$ identically, while the canonical Kähler potential $|q_2|^2 + |\tilde q_2|^2 = |Q_+|^2 + |Q_-|^2$ is preserved. Hence:
$$W_{\rm eff} = \lambda_0 \phi q_1^2 + y\,\phi \tilde q_1 Q_+ - \lambda_2 M_2 Q_+ Q_- + \lambda_X X_1 \operatorname{Tr}\phi^2, \qquad y = \sqrt{|c_1|^2 + |c_2|^2}.$$

(Note that in the original variables the operator $M_1 q_2 \tilde q_1$ couples to both $Q_+ \tilde q_1$ and $Q_- \tilde q_1$, artificially enforcing $R_{Q_+} = R_{Q_-}$ in naive $a$-maximization. Once $(M_1, X_2)$ decouples at $E \ll m$, this constraint disappears completely.)

### 2.3 Exact unbroken anomaly-free global symmetries
$W_{\rm eff}$ preserves **two** independent, non-R, gauge-anomaly-free $U(1)$ symmetries (plus $SU(2)^2$-anomaly checks):

| Field | $SU(2)$ | $R_{\rm naive}$ | $Q_v$ | $Q_A$ | $R_{\rm eff}$ | $\Delta_{\rm eff} = \frac{3}{2} R_{\rm eff}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\phi$ | $\mathbf{3}$ | $1/6$ | $+1/4$ | $0$ | $0.2433262113$ | $0.3649893170$ |
| $q_1$ | $\mathbf{2}$ | $11/12$ | $-1/8$ | $0$ | $0.8783368943$ | $1.3175053415$ |
| $\tilde q_1$ | $\mathbf{2}$ | $5/4$ | $+3/8$ | $+1$ | $0.8535026565$ | $1.2802539847$ |
| $Q_+$ | $\mathbf{2}$ | $7/12$ | $-5/8$ | $-1$ | $0.9031711322$ | $1.3547566983$ |
| $Q_-$ | $\mathbf{2}$ | $7/12$ | $-5/8$ | $0$ | $0.3916844716$ | $0.5875267074$ |
| $M_2$ | $\mathbf{1}$ | $5/6$ | $+5/4$ | $+1$ | $0.7051443962$ | $1.0577165943$ |
| $X_1$ | $\mathbf{1}$ | $5/3$ | $-1/2$ | $0$ | $1.5133475773$ | $2.2700213660$ |

Checks:
- Gauge anomaly $\operatorname{Tr}(Q_v\, SU(2)^2) = 2(\frac{1}{4}) + \frac{1}{2}(-\frac{1}{8}+\frac{3}{8}-\frac{5}{8}-\frac{5}{8}) = 0$.
- Gauge anomaly $\operatorname{Tr}(Q_A\, SU(2)^2) = 2(0) + \frac{1}{2}(0+1-1+0) = 0$.
- All four terms in $W_{\rm eff}$ have $Q_v = 0$, $Q_A = 0$, and $R = 2$.
- Because $U(1)_A$ is strictly anomaly-free, $SU(2)$ instantons cannot break $U(1)_A$.
- No other chiral operator in $W_{\rm eff}$ with $R_{\rm naive}=2, Q_v=0, Q_A\neq 0$ can be added to break $U(1)_A$: explicit enumeration finds only $M_2 Q_\pm^2$ (vanish identically by $\epsilon_{ab}$ antisymmetry), $\phi^3 q_1 Q_+$ and $\phi^5 Q_+ Q_-,\phi^5 Q_+^2$ (vanish in the chiral ring by $F_{X_1}=\operatorname{Tr}\phi^2=0$), and $\phi Q_- \tilde q_1$ (absorbed back into a unitary redefinition of $Q_+$).

---

## 3. Exact Two-Parameter $a$-Maximization and Unitarity Proof

Solving the five linear constraints of $W_{\rm eff}$ in terms of $(R_{M_2}, R_{X_1})$:
$$R_\phi = 1 - \frac{R_{X_1}}{2}, \quad R_{q_1} = \frac{1}{2} + \frac{R_{X_1}}{4}, \quad R_{Q_-} = \frac{5 R_{X_1}}{4} - \frac{3}{2}, \quad R_{Q_+} = -R_{M_2} - \frac{5 R_{X_1}}{4} + \frac{7}{2}, \quad R_{\tilde q_1} = R_{M_2} + \frac{7 R_{X_1}}{4} - \frac{5}{2}.$$
The trial central charge is:
$$a_{\rm eff}(R_{M_2}, R_{X_1}) = \frac{9}{32} R_{M_2}^3 + \frac{27}{32} R_{M_2}^2 R_{X_1} - \frac{81}{32} R_{M_2}^2 + \frac{81}{32} R_{M_2} R_{X_1}^2 - \frac{81}{8} R_{M_2} R_{X_1} + \frac{87}{8} R_{M_2} + \frac{819}{256} R_{X_1}^3 - \frac{1215}{64} R_{X_1}^2 + \frac{2355}{64} R_{X_1} - \frac{93}{4}.$$

At the naive point $(R_{M_2}, R_{X_1}) = (5/6, 5/3)$, the gradient is **strictly nonzero**:
$$\left.\frac{\partial a_{\rm eff}}{\partial R_{M_2}}\right|_{\rm naive} = -\frac{33}{128} \neq 0, \qquad \left.\frac{\partial a_{\rm eff}}{\partial R_{X_1}}\right|_{\rm naive} = -\frac{165}{256} \neq 0.$$
(Notice $\partial_{R_{X_1}} a - \frac{5}{2} \partial_{R_{M_2}} a = 0$, confirming the naive solution maximized $a$ only along the restricted line $R_{M_2} = 5 - \frac{5}{2} R_{X_1}$ where $R_{Q_+} = R_{Q_-}$!)

Eliminating $R_{M_2}$ and $R_{X_1}$ from $\nabla a_{\rm eff} = 0$ yields the irreducible quartic minimal polynomials over $\mathbb{Q}$:
$$265113\,R_{X_1}^4 - 1675728\,R_{X_1}^3 + 3932280\,R_{X_1}^2 - 4065984\,R_{X_1} + 1564816 = 0,$$
$$265113\,R_{M_2}^4 - 1661148\,R_{M_2}^3 + 3552660\,R_{M_2}^2 - 2977344\,R_{M_2} + 849856 = 0.$$
Checking all four real critical points confirms a **unique** local (and physical) maximum, with strictly negative-definite Hessian eigenvalues $\lambda_H \approx (-5.71853, -0.95004)$:
- $R_{X_1} = 1.5133475773142477095820464\ldots$, $R_{M_2} = 0.7051443961941547833508542\ldots$,
- $a_{\rm eff} = 0.4727050104018951015866064\ldots$, $c_{\rm eff} = 0.5350887031022687411561054\ldots$, $a_{\rm eff}/c_{\rm eff} = 0.8834142968\ldots \in [\frac{1}{2}, \frac{3}{2}]$ (Hofman–Maldacena satisfied),
- Exact mixing relation: $R_{\rm eff} = R_{\rm naive} + c_v Q_v + c_A Q_A$ with $c_v = 0.3066381787\ldots$, $c_A = -0.5114866605\ldots$,
- Exact stationarity checks: $9\operatorname{Tr}(R_{\rm eff}^2 Q_v) - \operatorname{Tr}(Q_v) = 0.0$, $9\operatorname{Tr}(R_{\rm eff}^2 Q_A) - \operatorname{Tr}(Q_A) = 6.7\times 10^{-16}$, and $\operatorname{Tr}(R_{\rm eff}) = 16(a_{\rm eff} - c_{\rm eff})$ identically.

**All-degree unitarity proof for the chiral ring of $W_{\rm eff}$:**
- Every elementary field has $R_{\rm eff} > 0$.
- The five fields $\{q_1, \tilde q_1, Q_+, M_2, X_1\}$ all satisfy $R_{\rm eff} \ge R_{M_2} \approx 0.705144 > 2/3$. Hence any gauge-invariant chiral operator containing at least one of these fields automatically satisfies $R_{\rm eff} > 2/3$.
- The only remaining fields are $\phi$ ($R_{\rm eff} \approx 0.2433$) and $Q_-$ ($R_{\rm eff} \approx 0.3917$). In $SU(2)$, the F-term $F_{X_1} = \operatorname{Tr}\phi^2 = 0$ implies $\phi^a{}_b \phi^b{}_c = \frac{1}{2}\operatorname{Tr}(\phi^2)\delta^a_c = 0$ (so $\operatorname{Tr}\phi^n = 0$ for all $n \ge 2$ and at most one $\phi$ can appear in any chiral-ring monomial). Moreover $\epsilon_{ab} Q_-^a Q_-^b = 0$ and $\epsilon_{ab}(\phi Q_-)^a(\phi Q_-)^b = 0$ identically for bosonic doublets. Thus the **only** nonzero chiral-ring operators built solely from $(\phi, Q_-)$ are $(\phi Q_-^2)^n$ ($n \ge 1$), which satisfy $R_{\rm eff} = n \times 1.026695 > 2/3$ for all $n \ge 1$.
- For spin-$1/2$ gauge-invariants, the lowest is $\operatorname{Tr}(\phi \lambda_\alpha)$ with $R_{\rm eff} = 1.2433$, $\Delta = \frac{3}{2} R_{\rm eff} + \frac{1}{2} = 2.365 > \frac{3}{2}$.
- Therefore **no** operator decouples in $W_{\rm eff}$: no unitarity bound is violated to arbitrary degree.

---

## 4. Exact Superconformal Index Checks & Why the Naive Criterion Gave a False Positive

### 4.1 High-order index at $(R_{\rm naive}, w=1)$ vs. $(\mathfrak{a}_{1/2})_{-5/4}$
Because $(M_1, X_2)$ contributes $\Gamma(t^{1/6} v^{1/4})\Gamma(t^{11/6} v^{-1/4}) = 1$ identically, the index of Eq. (100) equals the index of $W_{\rm eff}$ at $w=1$. Using exact sparse plethystic expansion and Haar projection (cross-checked at generic $(t=0.05, y=e^{0.2i}, v=1.1, w=1.3)$ against an independent 40-digit `mpmath` elliptic-Gamma contour integral to $|\mathcal{I}_{\rm quad} - \mathcal{I}_{\rm ser}| = 2.13\times 10^{-20}$), we extended the index at $(R_{\rm naive}, w=1)$ to $O(t^{48})$:
- Zero negative exponents in $\mathcal{N}=2$ variables $(\mathfrak{p},\mathfrak{q},\mathfrak{t},u) = (t^3 y, t^3/y, t^4 v^{-1}, t^2 v)$ through $O(t^{48})$.
- **Schur limit** (complete through $\mathfrak{q}^{12}$):
  $$\mathcal{I}_S(\mathfrak{q}) = 1 + \mathfrak{q} + 3\mathfrak{q}^2 + 4\mathfrak{q}^3 + 7\mathfrak{q}^4 + 10\mathfrak{q}^5 + 17\mathfrak{q}^6 + 23\mathfrak{q}^7 + 35\mathfrak{q}^8 + 48\mathfrak{q}^9 + 69\mathfrak{q}^{10} + 93\mathfrak{q}^{11} + 131\mathfrak{q}^{12} + \cdots,$$
  matching the exact Deligne–Cvitanović 2nd-order MLDE vacuum character of $(\mathfrak{a}_{1/2})_{-5/4}$ ($h^\vee = 3/2, c_{2d} = -5$) across **all 13 coefficients**, and matching direct 40-digit Cauchy extraction of Deb–Razamat's `2506.13764` Eq. (7) $\alpha=1/4$ generalized Schur integral of $SU(2)$ $N_f=4$ for $\mathfrak{q}^0\ldots\mathfrak{q}^6$ to max error $4.29\times 10^{-19}$.
- **Hall–Littlewood limit** (complete through $\mathfrak{t}^{12}$): $1 + \mathfrak{t} + \mathfrak{t}^2 + \cdots + \mathfrak{t}^{12} = 1/(1-\mathfrak{t})$.
- **Coulomb limit** (complete through $u^{24}$): $\sum_{k=0}^{19} u^{5k/4} = 1/(1-u^{5/4})$.
- **Macdonald limit** (complete through $\mathfrak{q}^b\mathfrak{t}^c$ with $b+c \le 8$): zero negative coefficients; $\mathfrak{t}^1$ series is $\mathfrak{t} + 2\mathfrak{q}\mathfrak{t} + 2\mathfrak{q}^2\mathfrak{t} + \cdots + 2\mathfrak{q}^{10}\mathfrak{t}$.
- **Minor errata noted in `2408.02953`:**
  1. Eq. (106): printed $6\mathfrak{q}^4$; the exact coefficient is **$7\mathfrak{q}^4$**.
  2. Eq. (103), $t^{17/2}$: printed $-(v^{5/4} - \chi_{1/2}(y)v^{11/4})$; exact is $-(v^{5/4} + \chi_{1/2}(y)v^{11/4})$.
  3. Eq. (103), $t^{21/2}$: printed $(-3v^{-3/4} + v^{9/4} - \chi_{1/2}(y)v^{-3/4})$; exact is $(-2 - \chi_1(y))v^{-3/4} + v^{9/4}$.

### 4.2 Turning on the $U(1)_A$ fugacity $w$ and evaluating at the true $R_{\rm eff}$
With $w$ kept explicit (computed to $t_{\rm naive}^{16}$, which covers **all** terms with $3 R_{\rm eff} \le 10.74$ since $\min(R_{\rm eff}/R_{\rm naive}) = 0.6715$ across all single letters, and cross-checked identically term-for-term up to $3 R_{\rm approx} \le 7.000$ against an independent direct calculation at a rational $R$-charge close to $R_{\rm eff}$: $R_{X_1}=3/2, R_{M_2}=7/10$):

1. **Hidden cancellations at $w=1$:**
   - At $t_{\rm naive}^5$: $v^{-1/2}(1 - w^{-1}) + v^{5/2} w^2$ (the fermion $q_1\bar\psi_{\tilde q_1}$ at $-w^{-1}$ accidentally cancelled $X_1$ at $w^0$!).
   - At $t_{\rm naive}^{11/2}$: $v^{-1/4}(w - w^{-1}) + \chi_{1/2}(y) v^{5/4} w$.
   - Schur limit with $w$: $\mathcal{I}_S(\mathfrak{q}, w) = 1 + \mathfrak{q} + (2 + w^{-1})\mathfrak{q}^2 + (3 + w^{-1})\mathfrak{q}^3 + (5 + 2w^{-1})\mathfrak{q}^4 + \cdots$.
   - Coulomb limit with $w$: $\mathcal{I}_C(u, w) = 1/(1 - u^{5/4} w)$ (carried by $M_2^n$, $q_A = +n$, while its putative $\mathcal{N}=2$ partner $\operatorname{Tr}(\phi\lambda_\alpha)$ has $q_A = 0$!).
2. **$U(1)_A$ cannot be an $\mathcal{N}=2$ flavor symmetry of $(\mathfrak{a}_{1/2})_{-5/4}$:** With $r_{\mathcal{N}=2} = R_{\rm naive} + \frac{4}{3} Q_v$ and $I_3 = \frac{1}{2} R_{\rm naive} - \frac{1}{3} Q_v$, the pure $(r_{\mathcal{N}=2}, I_3)$ anomalies satisfy $\operatorname{Tr} r_{\mathcal{N}=2} = \operatorname{Tr} r_{\mathcal{N}=2}^3 = -1 = 48(a-c)$ and $\operatorname{Tr} r_{\mathcal{N}=2} I_3^2 = \frac{3}{4} = 4a-2c$, **but** $U(1)_A$ violates every $\mathcal{N}=2$ flavor anomaly condition:
   $$\operatorname{Tr}(Q_A) = +1 \neq 0, \quad \operatorname{Tr}(r_{\mathcal{N}=2}^2 Q_A) = +\frac{1}{4} \neq 0, \quad \operatorname{Tr}(I_3^2 Q_A) = +\frac{1}{4} \neq 0, \quad \operatorname{Tr}(r_{\mathcal{N}=2} I_3 Q_A) = -\frac{3}{4} \neq 0,$$
   $$\operatorname{Tr}(I_3 Q_A^2) = -\frac{1}{2} \neq 0 \;\text{(breaks } SU(2)_R\text{ Weyl } I_3\to -I_3\text{)}, \quad \operatorname{Tr}(r_{\mathcal{N}=2} Q_A^2) = +\frac{1}{2} > 0$$
   (normalization-independently wrong sign for a unitary $\mathcal{N}=2$ flavor central charge $k_{4d} = -2\operatorname{Tr}(r_{\mathcal{N}=2} Q_A^2) > 0$).
3. **The $+t^7(y+y^{-1})v^{-1}$ enhancement criterion is a false positive:** At $R_{\rm naive}$ and $w=1$, $\mathcal{I}_{\rm red}$ contains $+t_{\rm naive}^7 \chi_{1/2}(y) v^{-1}$ because $\mathcal{I}_{\rm full}$ contains $+t_{\rm naive}^7 \chi_{1/2}(y) v^{-1} (1 + w^{-1})$ (the $w^0$ part cancels $-t_{\rm naive}^3\chi_{1/2}(y)\cdot t_{\rm naive}^4 v^{-1}$, leaving $w^{-1}$). At the **true** superconformal $R$-charge $R_{\rm eff} = R_{\rm naive} + c_v Q_v + c_A Q_A$, the $w^{-1}$ term sits at $R_{\rm eff} = \frac{7}{3} - c_v - c_A = 2.5382$, the $w^0$ term sits at $R_{\rm eff} = \frac{7}{3} - c_v = 2.0267$ ($\partial(\phi Q_-^2)$), and the $v^{1/2}w^{-1}$ term sits at $R_{\rm eff} = \frac{7}{3} + \frac{1}{2}c_v - c_A = 2.9981$ — **none** sits at $R_{\rm eff} = 7/3$. In the true index at $R_{\rm eff}$:
   - Low-lying terms: $M_2$ ($3R_{\rm eff}=2.115$), $\phi Q_-^2$ ($3.080$), $-\chi_{1/2}(y)\operatorname{Tr}(\phi\lambda)$ ($3.730$), $Q_-\tilde q_1$ ($3.736$), $q_1 Q_-$ ($3.810$), $M_2^2$ ($4.231$), $X_1$ ($4.540$), $\partial M_2$ ($5.115$), $q_1\tilde q_1$ ($5.196$), $-\chi_{1/2}(y) M_2\operatorname{Tr}(\phi\lambda)$ ($5.845$), $\phi\tilde q_1^2$ ($5.851$).
   - At $3R_{\rm eff} = 6.000$ ($R_{\rm eff} = 2$): **exactly $-2$** (conserved currents of $U(1)_v \times U(1)_A$, zero marginal operators, no extra symmetry enhancement!).
   - Zero operator at $3R_{\rm eff} = 4$ (the naive moment map $\phi Q_-^2$ sits at $3R_{\rm eff} = 3.080$), and zero extra supercurrent near $3R_{\rm eff} = 7$ (`extra_supercurrent_near_t7 = []`).

(Note: the exact algebraic coincidence that $\mathcal{I}_{W_{\rm eff}}(R_{\rm naive}, y, v, w=1)$ matches the $(\mathfrak{a}_{1/2})_{-5/4}$ VOA character through $q^{12}$ reflects a formal specialization of the $SU(2)$ elliptic-Gamma integral to the $\alpha=1/4$ generalized Schur structure of `2506.13764`, which does **not** persist as a physical $\mathcal{N}=2$ SCFT once $a$-maximization includes the unbroken $U(1)_A$ symmetry.)

---

## 5. RG Flow Hierarchy, $a$-Theorem, and Moduli Space Checks

Every connecting flow satisfies the 4d $a$-theorem ($a_{\rm UV} > a_{\rm IR}$):

| Theory / Fixed point | Superpotential $W$ | $a$ | $c$ | Notes |
| :--- | :--- | :---: | :---: | :--- |
| UV free ($+4$ singlets) | $0$ | $0.87500000$ | $1.00000000$ | 3 free $\mathcal{N}=1$ vectors ($3\cdot\frac{3}{16}, 3\cdot\frac{1}{8}$) + 15 chirals ($15\cdot\frac{1}{48}, 15\cdot\frac{1}{24}$) |
| UV IR seed (`W=0`) | $0$ | $0.71027175$ | $0.84619206$ | Interacting $SU(2)$ adj + 4 fund ($R_\phi \approx 0.4349$) |
| `#69` (`+X_1, X_2`) | $\phi q_1^2 + M_1 q_2\tilde q_1 + M_2 q_2\tilde q_2$ | $0.73410696$ | $0.91062450$ | $\#69$ ($0.69244029$) $+ 2\cdot\frac{1}{48}$ |
| $W_0'$ ($M_1$ flipped in `#69`) | $\phi q_1^2 + M_2 q_2\tilde q_2$ | $0.68172184$ | $0.81078291$ | $< a(\#69) + \frac{1}{48} = 0.71327362$ |
| $W_{\rm eff}$ (no $X_1$) | $\phi q_1^2 + \phi\tilde q_1 Q_+ + M_2 Q_+ Q_-$ | $0.48442582$ | $0.58127905$ | $\operatorname{Tr}\phi^2$ decouples ($R=0.5121$); $a_{\rm int}+\frac{1}{48} = 0.492187$ |
| `#104` ($+X_2$) | $\phi q_1^2 + M_1 q_2\tilde q_1 + M_2 q_2\tilde q_2 + \phi\tilde q_1\tilde q_2 + X_1\operatorname{Tr}\phi^2$ | $0.51330853$ | $0.61147360$ | $\#104$ ($0.49247520$) $+ \frac{1}{48}$; adding $X_2 M_1 \to W_{\rm eff}$ |
| $W_{\rm no\,X_2}$ ($m=0$) | Eq. (100) without $X_2 M_1$ | $0.31643660$ | $0.39070735$ | $M_1$ decouples ($R=0.1883$); $M_1 Q_-\tilde q_1$ flows to `#104` |
| **$W_{\rm eff}$ (TRUE IR of Eq. (100))** | $\phi q_1^2 + \phi\tilde q_1 Q_+ + M_2 Q_+ Q_- + X_1\operatorname{Tr}\phi^2$ | **$0.47270501$** | **$0.53508870$** | **Pure $\mathcal{N}=1$ SCFT, $U(1)_v\times U(1)_A$, unitary** |
| $\langle M_2 \rangle \neq 0$ branch | $\phi q_1^2 + X_1\operatorname{Tr}\phi^2$ (free $\tilde q_1$ in $W$) | $0.34512071$ | $0.34876707$ | Mass for $(Q_+,Q_-)$; $a < a(W_{\rm eff})$ |

- **Path 1 (direct from `#69` $+ X_1, X_2$):** $0.734107 \to 0.472705$ ($\Delta a = -0.2614$).
- **Path 2 (`#69` $+ X_2 \xrightarrow{X_2 M_1} W_0' \xrightarrow{\phi\tilde q_1 Q_+} W_{\rm eff,noX_1}^{\rm int} + X_1 \xrightarrow{X_1\phi^2} W_{\rm eff}$):** $0.713274 \to 0.681722 \to 0.492187 \to 0.472705$.
- **Path 3 (`#104` $+ X_2 \xrightarrow{X_2 M_1} W_{\rm eff}$):** $0.513309 \to 0.472705$ ($\Delta a = -0.0406$). Note that `#104` is literally $W_{\rm eff} + M_1 Q_- \tilde q_1$ after renaming $(q_2, \tilde q_2) \to (Q_-, Q_+)$, because $M_1 Q_+ \tilde q_1$ is irrelevant at `#104` ($R = 2.4746 > 2$)!
- **Exact identification in `2408.02953`'s own landscape & $N_f=1$ dual (`#68` $\leftrightarrow$ `#3`):**
  Up to relabeling $(Q_+, Q_-, \tilde q_1, M_2) \to (q_2, \tilde q_1, \tilde q_2, M_1)$, $W_{\rm eff}$ is **already entry `#68`** of `landscape_2408.02953.csv` (`SU2adj1nf2`, `[phi1*q1^2, M1*q2*qb1, phi1*q2*qb2, phi1^2*X1]`, $a = 0.4727050104018951$, $c = 0.5350887031022687$, `RankF=2`, `Dim3=-2`, `SUSYenhanced=''`). Remarkably, `#68` ($W_{\rm eff}$) is exact-anomaly- and exact-index-dual to **entry `#3`** of `landscape_2408.02953.csv` (`SU2adj1nf1`, $W_{\#3} = X_1 \operatorname{Tr}\phi^2 + M_1 \phi q^2$ with one doublet $\tilde q$ uncoupled in $W$, identical $a, c$, `RankF=2`, `Dim3=-2`, `SUSYenhanced=''`), under the charge map $(\phi, q, \tilde q, M_1, X_1)$ having $R_{\rm naive} = (\frac16, \frac12, \frac56, \frac56, \frac53)$, $Q_v = (\frac14, -\frac34, -\frac14, \frac54, -\frac12)$, $Q_A = (0, -\frac12, \frac12, 1, 0)$ (all 13 linear+cubic `'t Hooft` anomalies match identically in SymPy; 40-digit `mpmath` refined elliptic-Gamma contour integrals at $(t=0.05, y=e^{0.2i}, v=1.1, w=1.3)$ match to $|\mathcal{I}_{\#68} - \mathcal{I}_{\#3}| = 7.27\times 10^{-28}$, and `verifier-1` independently verified $8.26\times 10^{-31}$ at $R_{\rm eff}$ and exact series match through $t^{12}$). Moreover, deforming `#3` by $\phi \tilde q^2$ ($R_{\rm eff}=1.2452$) gives Maruyoshi–Song $H_0=(A_1,A_2)$ (`#9`), matching the dual deformation $Q_-\tilde q_1$ ($R_{\rm eff}=1.2452$) of $W_{\rm eff}$!
- **Quantum moduli space check at $\langle X_1 \rangle \neq 0$:** $\phi$ gets mass $m_\phi = 2\lambda_X \langle X_1 \rangle$, leaving $SU(2)$ $N_f=2$ SQCD with quantum-modified moduli space $\operatorname{Pf}(V) = \Lambda_L^4 \propto X_1^2 \Lambda^2$, where $Q_A(\operatorname{Pf}(V)) = Q_A(q_1\tilde q_1 Q_+ Q_-) = 0$: even nonperturbative quantum effects preserve $U(1)_A$ (and at finite $\langle X_1\rangle\neq 0$ there is no SUSY vacuum, only runaway, matching the dual `#3` above).
- **Scope / caveat:** As in any strongly coupled 4d $\mathcal{N}=1$ flow without a known weak-coupling dual, ruling out a *further* accidental IR symmetry beyond $U(1)_v \times U(1)_A$ is not mathematically guaranteed from $a$-maximization alone; however, $W_{\rm eff}$ passes every standard consistency test (all-degree chiral-ring unitarity, $a$-theorem across all paths and the $\langle M_2\rangle\neq 0$ branch, exact $U(1)_v\times U(1)_A$ index check with $-2t^6$ and zero marginal/extra-supercurrent terms, Witten anomaly freedom, and Hofman–Maldacena bounds).

## 6. Independent Checks Performed

1. **Exact index cross-check:** Sparse series engine vs. 40-digit `mpmath` elliptic-Gamma 1D contour integral at generic $(t=0.05, y=e^{0.2i}, v=1.1, w=1.3)$: $|\mathcal{I}_{\rm quad} - \mathcal{I}_{\rm ser}| = 2.13\times 10^{-20}$ (consistent with $t^{16} = 1.5\times 10^{-21}$ truncation).
2. **Direct $R_{\rm eff}$-vicinity index cross-check:** `res_w64` shifted to $R_{\rm approx}$ ($R_{X_1}=3/2, R_{M_2}=7/10$) matches an independent direct computation `compute_sci_Rapprox` **term-for-term** at every single one of the 280 fractional orders $3 R_{\rm approx} \le 7.000$ (including $3 R_{\rm approx}=6.000 \to \chi_{1/2}(y) - 1 = -2 + 1 + \chi_{1/2}(y)$ from the two $U(1)$ currents plus $(\phi Q_-^2)^2$ and $\partial(\phi Q_-^2)$).
3. **3-way Schur index check:** (i) sparse $\mathcal{N}=1$ index through $\mathfrak{q}^{12}$ ($O(t^{48})$), (ii) exact Deligne–Cvitanović 2nd-order MLDE recursion at $h^\vee = 3/2$ through $\mathfrak{q}^{12}$, (iii) 40-digit `mpmath` Cauchy extraction of Deb–Razamat `2506.13764` Eq. (7) at $\alpha=1/4$ for $\mathfrak{q}^0\ldots\mathfrak{q}^6$ (max error $4.29\times 10^{-19}$).
4. **Symbolic identity checks:** $\operatorname{Tr}(R) = 16(a-c)$ symbolically, exact $a$-maximization stationarity $9\operatorname{Tr}(R_{\rm eff}^2 Q_i)-\operatorname{Tr}(Q_i) = 0$ to $<10^{-15}$, irreducibility of the quartic minimal polynomials over $\mathbb{Q}$, negative definiteness of the Hessian at the unique physical maximum among all four real critical points, and exact reproduction of `#69` from the published KAIST CSV.
