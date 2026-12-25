# Finite-Size Scaling of the Ordered-Phase Nonlinear Susceptibility in Spin Glasses Above Six Dimensions (PC-006101)

## Summary and Verdict

**Verdict: `partial`.**

Assuming replica symmetry breaking (RSB) in the low-temperature phase of the nearest-neighbour Edwards–Anderson (EA) Ising spin glass in integer dimension $d > 6$ at fixed $T < T_c$:

1. **Between the two candidate scalings ($L^4$ vs $L$), tree-level replica field theory (RFT) with an infrared (IR) cutoff $p \sim 1/L$ yields $|\chi_3| \sim L$ (with $\chi_3 < 0$), NOT $L^4$**, when $G(\mathbf{r}) = \overline{C_{ij}^2 - 4 m_i m_j C_{ij} + 3 m_i^2 m_j^2}$ is evaluated in the symmetry-selected Gibbs-state ensemble where a small uniform field selects positive mutual overlaps $q_{\gamma\gamma'} \ge 0$ (the ensemble of De Dominicis, Giardina, Marinari, Martin, and Zuliani, *Phys. Rev. B* **72**, 014443 (2005), `cond-mat/0408088`, hereafter DGMMZ; all DGMMZ equation and section numbers below refer to the arXiv source `rev5.tex`). This $p \sim 1/L$ scaling applies in the window $L^{-d/2} \ll h \ll L^{-3/2}$ — or $L^{-d/4} \ll h \ll L^{-3/2}$ in a finite periodic box to also beat the heuristic ABMM zero-mode cutoff $x_0 \sim L^{-d/6}$ (non-empty for all $d > 6$ since $d/2 > d/4 > 3/2$; within $L^{-d/4} \ll h \ll L^{-3/2}$ the $\mathbf{p} = 0$ mode scales as $h^{-2/3}$, lying between $L$ and $L^{d/6}$, whereas for $h \gg L^{-3/2}$ the field cutoff $x_0 \sim h^{2/3} \gg \hat p$ gives $|\chi_3| \sim h^{-2/3} \ll L$, not $L$) — or for a window of side $L$ inside an infinite system ($h \to 0^+$ taken after $L_{\mathrm{sys}} \to \infty$). In that ensemble, the mean-field plateau cancels identically ($\chi^{\alpha=2}_{mf} = 0$), the fluctuation part obeys
   $$\chi^{\alpha=2}_{fl}(\mathbf{p}) = \frac{\hat p}{p^2}\,\frac{\tanh(x_1/\hat p) + (1 - x_1)/\hat p}{1 + \frac{1-x_1}{\hat p}\tanh(x_1/\hat p)} \xrightarrow{p \ll w x_1/\sqrt{u}} \frac{\sqrt{u}}{w}\,\frac{1}{p}\bigl(1 + O(e^{-2 x_1/\hat p})\bigr), \qquad \hat p = \frac{\sqrt{u}}{w} p,$$
   giving $G(\mathbf{r}) \sim r^{-(d-1)}$ in real space and $\sum_{|\mathbf{r}| \lesssim L} G(\mathbf{r}) \sim L$ (and identically for a cubic window of side $L$ inside an infinite system). This $1/p$ law is **not** an artifact of truncating the Landau action at $\phi^3 + \phi^4$: it survives both a sixth-order local term $(v/15)\sum_{a<b} q_{ab}^6$ (exact amplitude $\sqrt{u}/w$ unchanged) and the full $O(Q^4)$ Sherrington–Kirkpatrick (SK) action containing all three quartic invariants ($\sum Q^4$, $\sum Q_{ab}^2 Q_{ac}^2$, $\operatorname{Tr} Q^4$). In $6 < d < 8$, the one-loop box renormalization of DKT (`cond-mat/9705215`) shifts $u \to \tilde u \sim t^{(d-8)/2}/z$, which changes only the finite-$t$ prefactor $\sqrt{\tilde u}/w$ for $p \ll \sqrt{2t}$, not the $1/p$ power.

2. **Why the $L^4$ and $L$ estimates differ (three compounded mismatches):**
   - **(a) Metastate average inside vs outside the square.** Read's exponent $\alpha_s = d - 4$ ($\zeta = 4$, `arXiv:1407.4136`) applies to the *metastate-averaged state* (MAS) correlator $C_{\mathrm{MAS}}(\mathbf{r}) = \overline{[\langle S_i S_j \rangle_\Gamma]_{\kappa_{\mathcal{J}}}^2}$, which puts replicas $a, b$ in **different** metastate groups ($q_{ab} = 0$) and isolates the single propagator $G_{1,1}^{0,0}(\mathbf{p}) = \frac{\pi u}{4 w^2 \hat p^4} \sim 1/p^4 \implies r^{-(d-4)} \implies L^4$. By contrast, the equilibrium nonlinear susceptibility $\chi_3$ is the metastate/disorder average *of* the Gibbs-state correlator (metastate average **outside** the square), placing all four replicas in the **same** metastate group and summing over all overlaps $q \in [0, q_1]$ with the Parisi measure.
   - **(b) Disconnected $C_4$ vs longitudinal breather $G$.** Even within a single metastate group, equating $\chi_3$ to the space integral of $C_4(\mathbf{r}) = \overline{\langle S_i S_j \rangle^2}$ ($\alpha = 0$) holds only for $T > T_c$, as noted by Moore (`arXiv:2103.02973`, Sec. II, citing Chalupa 1977); see also Jensen–Read–Young (`arXiv:2106.13191`, Sec. II.H, "Other recent work"), who note that Moore derived $\alpha_d = 2\theta$ (in scaling/droplet theory) from a connected correlator for $\chi_3$ without explaining why the constant $q^{(2)}$ in $C_4$ was dropped. Below $T_c$, equilibrium $C_4$ does **not** scale as $L^4$: it has a constant plateau $q^{(2)} L^d$, and its connected fluctuation part scales as $\chi^{\alpha \neq 2}_{fl}(\mathbf{p}) \sim (A + \log p)/p^3$ (DGMMZ `rev5.tex` Eq. (34)), giving $L^3 \log L$ (the replicon-sector integral alone gives $\int_0^{x_1} dx\, {}_R G_{1,1}^{x,x}(\mathbf{p}) \to u/(w^2 \hat p^3)$, without a log). The longitudinal combination $1 - 4 + 3$ cancels the $O(1)$ plateau, the $(\log p)/p^3$ term, and the $1/p^2$ pole, leaving only $1/p \implies L$. (The coincidence $G = C_{\mathrm{MAS}}$ holds only if $\chi_3$ is defined inside the zero-field MAS $\rho_{\mathcal{J}}$ itself, where $\langle S_i \rangle_{\rho_{\mathcal{J}}} = 0$, giving $L^4$ for $\rho_{\mathcal{J}}$ rather than for a physical Gibbs state $\Gamma$.)
   - **(c) Breakdown of the coarsening scaling ansatz in equilibrium RSB.** Carrying $m(t+t_w,t_w;h) = \xi^{y_h - d}\mathcal{F}(h\xi^{y_h})$ (`arXiv:1704.07777`) into equilibrium gives $\chi_3 \sim \xi^{d-\alpha}$. In equilibrium RSB for $d > 6$, $m(h) = \beta h(1 - \bar q(h)) + O(h^3) = \chi_{\mathrm{eq}} h - c h^{7/3} + \cdots$ (with $\bar q(h) - \bar q(0) = A h^{4/3}$) has a regular $O(1)$ linear susceptibility $\chi_{\mathrm{eq}} = \beta(1 - \bar q(0))$ and a singular third derivative $\chi_3(h) = m'''(h) = -\beta(3\bar q'' + h\bar q''') = -\frac{7}{3}\beta\,\frac{d^2\bar q}{dh^2} = -\frac{14}{9}\beta^3\,\frac{d\bar q}{d((\beta h)^2)} \propto -h^{-2/3}$. (In §2.2 below, the replica field is $h_{\mathrm{rep}} = \beta h$ in SK normalization; at finite $h > 0$, 3- and 4-site cumulants enter at the same $h^{-2/3}$ order, shifting the prefactor from $-6\beta^3$ for the two-site $G_B$ term alone to $-\frac{14}{9}\beta^3$ with the same sign and $h^{-2/3}$ scaling.) From the exact continuum $(p, x_0)$ crossover formula derived below, matching the momentum cutoff $\hat p \sim 1/L$ to the field cutoff $x_0(h) \sim h^{2/3}$ gives $h \sim L^{-3/2}$ and $|\chi_3| \sim h^{-2/3} \sim L$, matching the $1/p$ result rather than $L^4$.

3. **Why the verdict is `partial` (crucial ensemble/BC distinctions and open non-perturbative caveats):**
   The exact power of $L$ in a **finite hypercubic box of side $L$** depends on the symmetry-selection protocol, the order of limits $(L \to \infty, h \to 0^+)$, and whether a $\mathbf{p} = 0$ zero mode is present—and all-loop/non-perturbative IR control in finite $d > 6$ remains open:
   - **Periodic-box $\mathbf{p} = 0$ zero mode (heuristic $L^{d/6} > L$):** In a finite periodic box ($N = L^d$), $\chi_3 = -6\beta^3 N^{-1} \sum_{i,j} G(\mathbf{r}_{ij}) + \text{const} = -6\beta^3 \tilde G(\mathbf{p} = 0) + \text{const}$ probes $\mathbf{p} = 0$ directly. Under the heuristic SK finite-size scaling of Aspelmeier–Billoire–Marinari–Moore (`arXiv:0711.3445`, *J. Phys. A* **41**, 324008 (2008)), the $\mathbf{p} = 0$ replicon self-energy scales as $\Sigma_R \sim N^{-1/3} = L^{-d/3} \ll (2\pi/L)^2$ (for all $d > 6$) and truncates the Parisi hierarchy at $K(N) \sim t N^{1/6}$ ($x_0 \sim L^{-d/6}$). Inserting these cutoffs into our exact crossover formula gives $|\chi_3(\mathbf{p} = 0)| \sim N^{1/6} = L^{d/6}$, which exceeds $L$ for all $d > 6$ (e.g., $L^{7/6}$ in $d=7$, $L^{4/3}$ in $d=8$, $L^2$ in $d=12$, and $L^4$ at $d=24$). This is a heuristic estimate, not a rigorous theorem, and neglects possible finite-$d$ modifications of $\Sigma_R(\mathbf{p}=0)$ by $\mathbf{p}\neq 0$ modes.
   - **Post-hoc $M_\gamma > 0$ pair-flipping protocol (DGMMZ `rev5.tex` Sec. IV.B; distinct from literal fixed-$L$ $h \to 0^+$):** Under a *literal* uniform field $h \ll L^{-d/2}$ at fixed $L$, $\beta h |M_\gamma| \sim \beta h L^{d/2} \ll 1$, so Boltzmann weighting does **not** select $M_\gamma > 0$ and gives $m_i = O(\beta h L^{d/2}) \to 0$ (symmetric Gibbs state, $\chi_3 \sim -6\beta^3 q^{(2)} L^d$). Moreover, writing $M_\gamma = \sqrt{N q_{\mathrm{EA}}}\,z_\gamma$, the single parameter $u_h = \beta h \sqrt{N q_{\mathrm{EA}}} \sim \beta h L^{d/2}$ controls both pair-flip selection ($\tanh(u_h z_\gamma)$) and overlap tilting ($e^{u_h^2 q_{\gamma\gamma'}/q_{\mathrm{EA}}}$), so no uniform-field regime yields pure $\operatorname{sgn}(M_\gamma)$ flipping with unmodified $h = 0$ weights. By contrast, post-hoc flipping of each $h = 0$ pair $\{\gamma, \bar\gamma\}$ to have $M_\gamma = \sum_i m_i^{(\gamma)} > 0$ breaks $\mathbb{Z}_2$ symmetry ($m_i \neq 0$) without enforcing $q_{\gamma\gamma'} \ge 0$. By Sheppard's formula, $\overline{\operatorname{sgn}(M_2)\operatorname{sgn}(M_3)} = \frac{2}{\pi}\arcsin(q_{23}/q_{\mathrm{EA}}) < 1$, which strictly lowers $\overline{\tilde q_{12}\tilde q_{13}}$ below $\frac{1}{2}(\overline{q^2} + \overline{q}^2)$ in continuous RSB, preventing the $\chi^{\alpha=2}_{mf}$ cancellation (leaving $|\chi_3| \sim L^d$ generically; the 4-replica term is noted as an explicit check not separately evaluated here).
   - **Same-block (single-valley) $1-4+3$ combination ($x = y = s = t = x_1$):** In both exact 1RSB (SymPy) and full-RSB DKT integral equations at fixed $x_1 \in (0,1)$,
     $$G_{1,1}^{x_1,x_1}(\mathbf{p}) - 4 G_{1,x_1}^{x_1,x_1}(\mathbf{p}) + 3 G_{x_1,x_1}^{x_1,x_1}(\mathbf{p}) \xrightarrow{p\to 0} -\frac{x_1}{2 - x_1}\,\frac{1}{p^2},$$
     which would give $\chi_3 \sim +L^2$ (opposite sign!), whereas the block-summed longitudinal mode $\mathbf{1}_{B_0}^T G \mathbf{1}_{B_0} = [p^2 + 2 w q_1(1 - x_1)]^{-1}$ and the unreweighted $p_1 \to 0$ limit $[p^2 + 2 w q_1]^{-1}$ are strictly massive ($O(1)$). (DKT's $3 : \frac{3}{2} : 1$ ratio holds only to leading order in $x_1 \ll 1$.)
   - **Unproved non-perturbative assumptions:** Neither RSB at finite $d > 6$ nor all-loop IR irrelevance of the $1/k^4$ propagator singularities (explicitly flagged as open by Read, `arXiv:1407.4136`, particularly in $6 < d \le 8$) is proved here.

---

## 1. Exact Relation Between $\chi_3$ and $G(\mathbf{r})$

For a fixed bond realization $\{J_{ij}\}$ and uniform field $h$, the third derivative of $m = N^{-1}\sum_i \langle S_i \rangle$ is the fourth cumulant of the total magnetization:
$$\chi_3 = \frac{\beta^3}{N}\sum_{i,j,k,l} \overline{\langle S_i S_j S_k S_l \rangle_c}.$$
For the pairwise-coinciding index patterns ($i=j, k=l$; $i=k, j=l$; $i=l, j=k$ with $i \neq j$), using $S_i^2 = 1$ gives $3\sum_{i\neq j} \kappa(S_i, S_i, S_j, S_j)$. Writing $m_i = \langle S_i \rangle$ and $C_{ij} = \langle S_i S_j \rangle$, exact expansion gives
$$\kappa(S_i, S_i, S_j, S_j) = -2\bigl(C_{ij}^2 - 4 m_i m_j C_{ij} + 3 m_i^2 m_j^2\bigr) = -2 G_B(i,j),$$
and for $i = j$, $\kappa(S_i, S_i, S_i, S_i) = -2(1 - 4 m_i^2 + 3 m_i^4)$. Combining these recovers Chalupa's (1977) relation as quoted in Moore (`arXiv:2103.02973`, Sec. II):
$$\chi_3 = -\frac{6\beta^3}{N}\sum_{i,j} \overline{G_B(i,j)} + \frac{4\beta^3}{N}\sum_i \overline{\bigl(1 - 4 m_i^2 + 3 m_i^4\bigr)}.$$
*(Note: we did not open Chalupa (1977) directly; the coefficients $-6$ and $+4$ and the local gauge cancellation of odd-spin 3-site terms $\kappa(S_i,S_i,S_i,S_j)$ are verified symbolically on a 2-spin Ising system in [verify_pc006101.py](file://verify_pc006101.py), yielding residuals $\le 1.35 \times 10^{-16}$.)* In particular, because $G_B(\mathbf{p}) > 0$ at small $p$ in the DGMMZ ensemble, the diverging contribution has **negative** sign, $\chi_3 < 0$.

*(Subtlety on 3- and 4-site terms: in the symmetric-bond ensemble with gauge-covariant selection, odd-spin terms vanish after disorder averaging. Selection by a strictly uniform field $h \to 0^+$ is not locally gauge invariant, so $\overline{m_i m_j} \sim O(1/N)$ can appear; PC-006101 explicitly focuses on the two-site sum $\sum_{\mathbf{r}} G(\mathbf{r})$.)*

---

## 2. Independent Non-RFT Derivation of $\chi^{\alpha=2}_{fl}(\mathbf{p}; x_0, x_1)$

### 2.1 Truncated Replica Lagrangian and Exact Permutation Identity

Following DGMMZ (`cond-mat/0408088`, `rev5.tex` Eqs. (8)–(17)), the truncated replicated effective Lagrangian (with weight $e^{\mathcal{L}}$) for the symmetric zero-diagonal order-parameter field $\Phi^{ab}(\mathbf{p}) = \delta_{\mathbf{p},0}\,q_{ab} + \phi^{ab}(\mathbf{p})$ is
$$\mathcal{L} = -\frac{1}{4}\sum_{a,b}\sum_{\mathbf{p}} (p^2 - 2\tau)\Phi^{ab}(\mathbf{p})\Phi^{ab}(-\mathbf{p}) + \frac{w}{6\sqrt{N}}\sum_{a,b,c}\sum_{\{\mathbf{p}_i\}} \Phi^{ab}\Phi^{bc}\Phi^{ca} + \frac{u}{12 N}\sum_{a,b}\sum_{\{\mathbf{p}_i\}} \Phi^{ab}\Phi^{ab}\Phi^{ab}\Phi^{ab}.$$
In independent variables $\{q_{ab} : a < b\}$, the mean-field functional $\Phi_{\mathrm{mf}} = -\mathcal{L}_{\mathrm{mf}}/N$ satisfies
$$\frac{\partial \Phi_{\mathrm{mf}}}{\partial q_{ab}} = -2\tau q_{ab} - w(q^2)_{ab} - \frac{2u}{3} q_{ab}^3 = 0,$$
and the Gaussian fluctuation matrix $M^{ab;cd}(\mathbf{p}) = \partial^2(-\mathcal{L})/\partial\phi^{ab}(\mathbf{p})\partial\phi^{cd}(-\mathbf{p})$ has entries
$$M^{ab;ab}(\mathbf{p}) = p^2 - 2\tau - 2u q_{ab}^2, \qquad M^{ab;ac}(\mathbf{p}) = -w q_{bc}\ (b\neq c), \qquad M^{ab;cd}(\mathbf{p}) = 0\ (\text{all distinct}).$$
Let $G(\mathbf{p}) = M(\mathbf{p})^{-1}$. The generalized correlation function $\chi^{\alpha} = \alpha G_1 + (1-\alpha)G_2$ is
$$\chi^{\alpha}(\mathbf{p}) = \chi^{\alpha}_{mf}\delta_{\mathbf{p},0} + \frac{1}{n(n-1)}\sum_{a\neq b}\left[G^{ab;ab} - \frac{2\alpha}{n-2}\sum_{c\neq a,b} G^{ab;ac} + \frac{2\alpha-1}{(n-2)(n-3)}\sum_{\substack{c,d\neq a,b\\c\neq d}} G^{ab;cd}\right] + \text{loops}.$$
For any ultrametric $R$-step Parisi matrix with block sizes $p_0 = n > p_1 > \dots > p_R > p_{R+1} = 1$, define the replica-averaged entries $T_1, T_2, T_3$ corresponding to two, one, and zero shared indices. For the all-ones vector $\mathbf{1}$ indexed by unordered pairs $\{a < b\}$, we have the **exact finite-$n$ identity**:
$$\frac{\mathbf{1}^T G(\mathbf{p}) \mathbf{1}}{n(n-1)/2} = T_1 + 2(n-2) T_2 + \frac{(n-2)(n-3)}{2} T_3 \xrightarrow{n\to 0} T_1 - 4 T_2 + 3 T_3 = \chi^{\alpha=2}_{fl}(\mathbf{p}).$$
This completely bypasses Replica Fourier Transform (RFT) multiplicity manipulations! Defining the indicator vectors $v^{(s)}_{ab} = \delta_{a\cap b, s}$ ($s = 0, \dots, R$), the action $(M v^{(s)})_{ab} = A_{rs}$ (for $a\cap b = r$) defines an exact $(R+1)\times(R+1)$ matrix:
$$A_{rs} = \delta_{rs}\!\left[p^2 - 2\tau - 2u q_r^2 - 2w(p_r - 2p_{r+1})q_r - 2w\sum_{v=r+1}^R (p_v - p_{v+1})q_v\right] - 2w\,\mathbb{1}_{s<r}(p_s - p_{s+1})q_s - 2w\,\mathbb{1}_{s>r}(p_s - p_{s+1})q_r.$$
With weights $\Delta_r = p_r - p_{r+1}$ (so $\sum_{r=0}^R \Delta_r = n - 1 \to -1$),
$$\chi^{\alpha=2}_{fl}(\mathbf{p}) = \lim_{n\to 0} \frac{\sum_{r=0}^R \Delta_r \bigl(A(\mathbf{p})^{-1}\mathbf{1}\bigr)_r}{\sum_{r=0}^R \Delta_r}.$$
- **Exact RS ($R=0$) SymPy check:** $T_1 - 4 T_2 + 3 T_3 = \frac{1}{M_1 - 4 M_2} = \frac{\mathbf{1}^T G \mathbf{1}}{n(n-1)/2}\big|_{n=0}$ identically (with $\chi^{\alpha=1}_{RS} = \frac{1}{M_1 - 2 M_2}$ and $\chi^{\alpha=0}_{RS} = \frac{M_1 - 6 M_2}{(M_1 - 4 M_2)(M_1 - 2 M_2)}$).
- **Exact brute-force matrix inversion checks:** For $(n,p_1) = (6,2)$, $(12,3)$, and 2RSB $(8,4,2)$ with arbitrary $(p^2,\tau,w,u,q_r)$, $|\mathbf{1}^T G \mathbf{1}/[n(n-1)/2] - \chi_A| \le 1.11 \times 10^{-16}$.

*(Side check on DGMMZ `cond-mat/0408088`, `rev5.tex`: in Eq. (25) [`\label{sum}`], the third term on the right-hand side reads $+(1-x_1)^2 G^{x_1,x_1}_{\hat 0}$ and omits a factor of $1/2$ present on the left-hand side, and Eq. (30) [`\label{nearinfrared}`] contains a range typo $2 x_1 w q_1 \ll p^2 \ll 2 x_1 w q_1$ instead of $2 x_1 w q_1 \ll p^2 \ll 2 w q_1$. Their final closed-form result, Eq. (28), is completely exact.)*

### 2.2 Exact Continuum Solution for Arbitrary $(p, x_0, x_1)$

At $n \to 0$, let $\phi(x) = (A(\mathbf{p})^{-1}\mathbf{1})(x)$ and $\Phi(x) = \int_x^1 \phi(t)\,dt$, so that $\chi^{\alpha=2}_{fl}(\mathbf{p}) = \Phi(0)$ (since $\Delta_r = -dx$ and $\sum \Delta_r = -1$). Consider the general Parisi profile in a small uniform field (entering $\Phi_{\mathrm{mf}}$ as $-h^2 \sum_{a<b} q_{ab}$, where $h$ denotes the replica field $h_{\mathrm{rep}} = \beta h_{\mathrm{phys}}$ in SK normalization):
$$q(x) = \begin{cases} q_0 = \frac{w}{2u} x_0, & 0 \le x \le x_0, \\ \frac{w}{2u} x, & x_0 \le x \le x_1, \\ q_1 = \frac{w}{2u} x_1, & x_1 \le x \le 1, \end{cases} \qquad \tau - w q_1 + u q_1^2 = 0, \qquad h^2 = \frac{4u}{3} q_0^3.$$
The continuum limit of $A(\mathbf{p})\phi = 1$ reads
$$\bigl(p^2 - 2\tau - 2u q(x)^2\bigr)\phi(x) + 2w\left[\int_0^x q(t)\phi(t)\,dt + x q(x)\phi(x) + \int_x^1 q(t)\,dt\,\phi(x) + q(x)\int_x^1 \phi(t)\,dt\right] = 1.$$
Using the mean-field saddle-point equation (which cancels the $O(1)$ diagonal terms on $[x_0, x_1]$ via $-2\tau - 2u q(x)^2 + 2w[x q(x) + \int_x^1 q(t)\,dt] = 0$, leaving only the massless Goldstone term $p^2 \phi(x)$!), we differentiate once with respect to $x$ on $(x_0, x_1)$:
$$p^2 \phi'(x) + 2w q'(x)\Phi(x) = 0 \implies p^2 \phi'(x) + \frac{w^2}{u}\Phi(x) = 0.$$
Differentiating once more ($\Phi'(x) = -\phi(x)$) yields
$$\phi''(x) = \frac{1}{\hat p^2}\phi(x), \qquad \hat p \equiv \frac{\sqrt{u}}{w}\,p.$$
The solution on $[x_0, x_1]$ is $\phi(x) = C\bigl[\cosh\frac{x_1-x}{\hat p} + a\sinh\frac{x_1-x}{\hat p}\bigr]$ with $a = (1 - x_1)/\hat p$, fixed by the plateau condition $\phi(x) = \phi(x_1) = C$ on $[x_1, 1]$ and $\phi'(x_1^-) = -\frac{1-x_1}{\hat p^2} C$ (so $\Phi(x_1) = (1-x_1)C$). On $[0, x_0]$, $\phi(x) = \phi(x_0) = \phi_0$ is constant, and evaluating the integral equation at $x = 0$ gives
$$p^2 \phi_0 + \frac{w^2}{u} x_0 \Phi(0) = 1.$$
*(Equivalently, $\Phi(0) = x_0\phi_0 + \int_{x_0}^{x_1}\phi(x)\,dx + (1-x_1)C$.)* Solving for $\Phi(0)$ yields the exact closed form valid for all $p \ge 0$ and $0 \le x_0 \le x_1 \le 1$:
$$\chi^{\alpha=2}_{fl}(p; x_0, x_1) = \frac{u}{w^2}\,\frac{x_0(1 + a\tanh\Delta) + \hat p(\tanh\Delta + a)}{\hat p^2(1 + a\tanh\Delta) + x_0\bigl[x_0(1 + a\tanh\Delta) + \hat p(\tanh\Delta + a)\bigr]}, \qquad \Delta = \frac{x_1 - x_0}{\hat p},\quad a = \frac{1-x_1}{\hat p}.$$

**Exact limiting cases:**
1. **Zero field ($x_0 = 0$):** Recovers DGMMZ `rev5.tex` Eq. (28) identically:
   $$\chi^{\alpha=2}_{fl}(p; 0, x_1) = \frac{\hat p}{p^2}\,\frac{\tanh(x_1/\hat p) + (1-x_1)/\hat p}{1 + \frac{1-x_1}{\hat p}\tanh(x_1/\hat p)} \xrightarrow{\hat p \ll x_1} \frac{\sqrt{u}}{w}\,\frac{1}{p}\bigl(1 + O(e^{-2 x_1/\hat p})\bigr).$$
   In the near-IR intermediate regime $x_1 \ll \hat p \ll 1$ (i.e., $2 x_1 w q_1 \ll p^2 \ll 2 w q_1$), $\chi^{\alpha=2}_{fl}(p; 0, x_1) \simeq [p^2 + 2 w q_1(1 - x_1)]^{-1}$, appearing massive.
2. **Small field and small momentum ($x_0, \hat p \ll x_1$, so $\tanh\Delta \to 1$):**
   $$\chi^{\alpha=2}_{fl}(p; x_0) \simeq \frac{u}{w^2}\,\frac{\hat p + x_0}{\hat p^2 + \hat p x_0 + x_0^2}.$$
   For $p = 0$, this gives $\chi^{\alpha=2}_{fl}(0; x_0) = \frac{u}{w^2 x_0} = \frac{1}{2 w q_0(h)} = \frac{d\bar q}{d(h^2)} \propto h^{-2/3}$. Thus the momentum cutoff $\hat p \sim 1/L$ plays the exact same IR-regulating role as the field cutoff $x_0(h) \sim h^{2/3}$, crossing over at $h \sim L^{-3/2}$: for $h \ll L^{-3/2}$ ($x_0 \ll \hat p$), the $p \sim 1/L$ mode dominates and gives $|\chi_3| \sim L$, whereas for $h \gg L^{-3/2}$ ($x_0 \gg \hat p$), the field dominates and gives $\chi^{\alpha=2}_{fl}(0; x_0) \sim h^{-2/3} \ll L$.
3. **RS limit ($x_0 = x_1$, $\Delta = 0$):** $\chi^{\alpha=2}_{fl}(p; x_1, x_1) = [p^2 + \frac{w^2}{u} x_1]^{-1} = [p^2 + 2 w q_1]^{-1}$ (massive longitudinal mode).

### 2.3 Numerical Verification and Convergence Tables

All numerical checks are generated on a single CPU core by [verify_pc006101.py](file://verify_pc006101.py) and saved in [verification_data.json](file://verification_data.json). Parameters for the truncated model: $w = 1, u = 1, x_1 = 0.4, q_1 = 0.2, \tau = 0.16$.

**Table 1: Exact $n=0$ matrix $A(p)$ vs DGMMZ `rev5.tex` Eq. (28) ($x_0 = 0$, $R = 600$).**

| $p$ | $\chi^{\alpha=2}_{\text{matrix}}$ | $\chi^{\alpha=2}_{\text{DGMMZ}}$ | $\sqrt{u}/(wp)$ | Rel. err. vs DGMMZ | $p\,\chi^{\alpha=2}_{\text{matrix}}$ |
|---:|---:|---:|---:|---:|---:|
| 0.50 | 2.074789 | 2.074790 | 2.0 | $9.10\times 10^{-8}$ | 1.037395 |
| 0.20 | 5.092421 | 5.092425 | 5.0 | $7.02\times 10^{-7}$ | 1.018484 |
| 0.10 | 10.004766 | 10.004793 | 10.0 | $2.78\times 10^{-6}$ | 1.000477 |
| 0.05 | 19.999782 | 20.000004 | 20.0 | $1.11\times 10^{-5}$ | 0.999989 |
| 0.02 | 49.996528 | 50.000000 | 50.0 | $6.94\times 10^{-5}$ | 0.999931 |
| 0.01 | 99.972234 | 100.000000 | 100.0 | $2.78\times 10^{-4}$ | 0.999722 |

**Table 2: Discretization ($R$) convergence at $p = 0.01$, $x_0 = 0$ (clean $O(R^{-2})$ convergence).**

| $R$ | 100 | 200 | 400 | 800 | 1200 |
|---:|---:|---:|---:|---:|---:|
| Rel. err. vs DGMMZ | $9.852\times 10^{-3}$ | $2.491\times 10^{-3}$ | $6.244\times 10^{-4}$ | $1.562\times 10^{-4}$ | $6.944\times 10^{-5}$ |

**Table 3: Exact universal crossover $\chi^{\alpha=2}_{fl}(p; x_0, x_1)$ ($R = 300$ for $x_0 < x_1$, exact $2\times 2$ for $x_0 = x_1 = 0.4$; max rel. error across all 15 points is $4.80 \times 10^{-5}$).**

- At $x_0 = 0.02$, $s = \hat p / x_0 \in \{0, 0.5, 1, 2, 4\}$: $\chi_{\text{matrix}} = \{50.0000, 42.8551, 33.3319, 21.4281, 11.9055\}$ vs $\frac{u}{w^2 x_0}\frac{s+1}{s^2+s+1} = \{50.0000, 42.8571, 33.3333, 21.4286, 11.9048\}$.
- Exact $p=0$ field-derivative check $\chi^{\alpha=2}_{fl}(0; x_0) / (d\bar q/dh^2)$: $1.00000008$ ($x_0 = 0.02$), $1.00000002$ ($x_0 = 0.04$), $1.00000001$ ($x_0 = 0.08$), with $h^2/(u q_0^3) = 1.333333 = 4/3$.

### 2.4 Robustness Beyond the Truncated $\phi^3 + \phi^4$ Action

1. **Adding $(v/15)\sum_{a<b} q_{ab}^6$** ($v = 4.0$, $w = u = 1$, $x_1 = 0.4$, $q_1 = 0.16443$, $\tau = 0.13447$, $R = 400$): $q(x)$ obeys $w x = 2 u q + 4 v q^3$ (strongly nonlinear), yet the $1/p$ law and its small-$x$ slope amplitude $\sqrt{u}/w = 1$ survive: $p\,\chi = 1.11325$ ($p=0.3$), $1.01435$ ($p=0.1$), $1.00124$ ($p=0.03$), $0.99932$ ($p=0.01$).
2. **Exact SK $O(Q^4)$ Landau functional** containing all three quartic invariants, $\Phi_4(Q) = \beta^8\bigl[\frac{1}{6}\sum_{a\neq b} Q_{ab}^4 + \frac{1}{4}\sum_{a,b,c\text{ dist}} Q_{ab}^2 Q_{ac}^2 - \frac{1}{8}\operatorname{Tr}(Q^4)\bigr]$ (coefficients verified symbolically in SymPy; exact ultrametric matrix $A_{\text{SK}}$ verified against brute-force $n=8$ 2RSB to $1.42\times 10^{-14}$). At $\beta = 1.05$, a polynomial Parisi solution $q(x) = x(c_0 + c_1 x + c_2 x^2)$ with $x_1 = 0.14019, c_0 = 0.38023, c_1 = -0.00098, c_2 = -0.27401$ solves the saddle-point equations to residual $7.33 \times 10^{-11}$ and gives a clean $1/p$ asymptote: $p\,\chi = 1.4862$ ($p=0.5$), $1.3428$ ($p=0.1$), $1.1622$ ($p=0.05$), $1.1163$ ($p=0.025$), $1.0941$ ($p=0.01$), $1.0826$ ($p=0.005$). Discretization convergence at $p=0.005$: $p\,\chi = 1.0687$ ($R=50$), $1.0826$ ($R=100$), $1.0862$ ($R=200$).
3. **Between $d = 6$ and $d = 8$:** As established in DKT (`cond-mat/9705215`, Sec. 11) and Temesvári–De Dominicis–Kondor (`cond-mat/9812034`), the one-loop box graph shifts $u \to \tilde u = u + \frac{12 w^4}{z}\int \frac{d^d k}{(2\pi)^d}\frac{1}{k^4(k^2+2t)^2} \sim t^{(d-8)/2}/z$. At *fixed* $T < T_c$ ($t > 0$) and $p \ll \sqrt{2t}$, $\tilde u$ is a finite constant, shifting only the amplitude $\sqrt{\tilde u}/w$ of $1/p$ (and the crossover length $\xi' \sim \sqrt{\tilde u}/(w x_1) = w/(2\sqrt{\tilde u}\,t) \sim \sqrt{z}\,t^{-(d-4)/4}$, giving $t^{-1/2}$ as $d \to 6^+$ and $t^{-1}$ as $d \to 8^-$), not the $1/p$ exponent.

---

## 3. Comparison of All Ensembles, Observables, and Window Scalings in $d > 6$

| Observable / Ensemble | Replica structure | Small-$p$ behavior ($d>6$) | Real space ($r \gg \xi'$) | Sum over box / window $L$ |
|---|---|---|---|---|
| **DGMMZ $G(\mathbf{r}) = \chi^{\alpha=2}(\mathbf{r})$** ($q \ge 0$ Gibbs state, $L^{-d/2} \ll h \ll L^{-3/2}$ [beats ABMM for $h \gg L^{-d/4}$], cutoff $p \sim 1/L$) | All 4 replicas in same metastate group, Parisi-summed | $+\dfrac{\sqrt{u}}{w}\,p^{-1}$ | $r^{-(d-1)}$ | $|\chi_3| \sim L$ ($\chi_3 < 0$) |
| **Periodic-box $\mathbf{p}=0$ zero mode** ($q\ge 0$, heuristic ABMM 2008: $\Sigma_R \sim N^{-1/3}$, $K \sim t N^{1/6}$) | $\mathbf{p}=0$ SK mode with $N = L^d$ | Cut off at $\hat p, x_0 \sim N^{-1/6}$ | N/A ($\mathbf{p}=0$) | $|\chi_3| \sim L^{d/6}$ *(heuristic)* |
| **Post-hoc $M_\gamma > 0$ pair-flipping** (DGMMZ `rev5.tex` Sec. IV.B; $h=0$ weights) | Unsuppressed $q_{\gamma\gamma'} < 0$; Sheppard deficit | $\chi^{\alpha=2}_{mf} \neq 0$ at $p=0$ | $\to \text{const}$ | $|\chi_3| \sim L^d$ |
| **Literal fixed-$L$, $h \to 0^+$** ($h \ll L^{-d/2}$) | Symmetric Gibbs state ($m_i = O(\beta h L^{d/2}) \to 0$) | $G \to C_4 \to q^{(2)}$ at $p=0$ | $\to q^{(2)}$ | $\chi_3 \sim -6\beta^3 q^{(2)} L^d$ |
| **Same-block $1-4+3$** ($x=y=s=t=x_1$, fixed $x_1$) | 4 replicas in same $x_1$ block (with $W_\gamma^{2,3,4}$ weights) | $-\dfrac{x_1}{2-x_1}\,p^{-2}$ | $-r^{-(d-2)}$ | $\chi_3 \sim +L^2$ *(massive $O(1)$ for $\mathbf{1}_{B_0}^T G \mathbf{1}_{B_0}$ or $p_1\to 0$)* |
| **Unbalanced $\chi^{\alpha\neq 2}$** (e.g. $C_4$ at $\alpha=0$, $\chi_{SG}$ at $\alpha=1$) | Same metastate group, Parisi-summed | $\chi_{mf}\delta_{p,0} + \dfrac{A+\log p}{p^3}$ | plateau $+\,\dfrac{\log r}{r^{d-3}}$ | $q^{(2)} L^d$ (conn.: $L^3\log L$) |
| **Read's MAS $C_{\mathrm{MAS}}(\mathbf{r})$** (and $\chi_3$ of zero-field $\rho_{\mathcal{J}}$ itself) | $a,b$ in *different* metastate groups ($q_{ab}=0$) | $G_{1,1}^{0,0} = \dfrac{\pi u}{4 w^2 \hat p^4}$ | $r^{-(d-4)}$ ($\alpha_s = d-4$) | $L^4$ |

Verification highlights from [verification_data.json](file://verification_data.json):
- **MAS $G_{1,1}^{0,0}(p)$:** Exact 2D numerical integration of the replicon kernel (`beyond7.tex` Eq. (110) at $x=0$, where $F_k^{0,0}=0$) yields $G_{1,1}^{0,0}(p) / [\frac{\pi u}{4 w^2 \hat p^4}] = 0.986104$ ($p=0.1$), $0.999835$ ($p=0.03$), $0.999998$ ($p=0.01$).
- **Replicon-sector integral for $\alpha \neq 2$:** $I_R(p) = \int_0^{x_1} dx\, {}_R G_{1,1}^{x,x}(p)$ satisfies $\hat p^3 (w^2/u) I_R(p) = 0.76802$ ($0.08$), $0.87631$ ($0.04$), $0.92849$ ($0.02$), $0.95389$ ($0.01$), $0.96645$ ($0.005$) $\to 1$ (no $\log p$ in the replicon sector alone; the $(\log p)/p^3$ term in DGMMZ `rev5.tex` Eq. (34) follows analytically from integrating DKT `cond-mat/9705215` Eq. (120), $G_{1,1}^{x,x}(\mathbf{p}) \sim u/(w^2 x \hat p^3)$ valid for $\hat p \ll x, x_1 - x$, over $x \in [\hat p, x_1]$ — plus the remaining LA sector — and was not separately integrated numerically alongside $I_R(p)$).
- **Same-block ($x = x_1$) combination:** Exact 1RSB SymPy solution gives $G_\perp = g_0 - 2 g_1 + g_2 = 1/p^2$, $G_{\text{block},L} = [p^2 + 2 w q_1(1 - x_1)]^{-1}$ (massive), and $G_\parallel = g_0 - 4 g_1 + 3 g_2 = \frac{-p^2 + w q_1 x_1}{p^2(p^2 + 2 w q_1 - w q_1 x_1)} \to -\frac{x_1}{(2-x_1) p^2}$ ($-0.25/p^2$ at $x_1 = 0.4$). Direct numerical solution of the full-RSB DKT equation (`beyond7.tex` Eq. (89) at $k = x = y = x_1 = 0.4$, $G_\parallel = p^{-2} - \frac{1}{2} F_{x_1}^{x_1,x_1}$) gives $p^2 G_\parallel = 0.07386$ ($p=0.3$), $-0.17341$ ($p=0.1$), $-0.23662$ ($p=0.03$), $-0.24778$ ($p=0.01$); $N$-convergence at $p=0.01$: $-0.24796$ ($N=100$), $-0.24783$ ($N=200$), $-0.24776$ ($N=400$), $-0.24773$ ($N=800$), approaching $-0.25$. (Note that $-x_1/[(2-x_1)p^2]$ is exact in the truncated $\phi^3 + \phi^4$ model and in marginally stable 1RSB with $q_0 = 0$; DKT `cond-mat/9705215`, Sec. 8, itself cautioned that next-to-leading terms in $G_\parallel$ are not reliably controlled by the truncated model, concluding only that $G_\parallel$ is less singular than $1/p^2$.)
- **Sheppard $M_\gamma > 0$ deficit:** Using the exact $n\to 0$ 3-replica ultrametric law ($R=80$, $x_1=0.4$, $q_r = x_r$, total probability $1.00000000$), $\overline{q_{12} q_{13}} = 0.109866 = \frac{1}{2}(\overline{q^2} + \overline{q}^2)$, whereas weighting by $\frac{2}{\pi}\arcsin(q_{23}/q_1)$ gives $0.096662$ (deficit $0.013205 > 0$).
- **Heuristic ABMM zero mode:** Evaluating $\chi^{\alpha=2}_{fl}(p_{\mathrm{eff}}; x_{0,\mathrm{eff}}, x_1)$ at $p_{\mathrm{eff}} = N^{-1/6}$ and $x_{0,\mathrm{eff}} = 0.4 N^{-1/6}$ gives $\chi/N^{1/6} = [0.9438, 0.9187, 0.9022, 0.8979]$ for $N = 10^3, 10^4, 10^5, 10^6$.
- **Real-space Hankel transform and $d=7$ cubic-window QMC:** For $p^{-1}$ in $d=7$ (UV regulator $e^{-0.2p}$), $G(r) r^6\big|_{r=40} = 0.0102652$ vs exact $\Gamma(3)/[2\pi^{7/2}\Gamma(1/2)] = 0.0102660$. Evaluating $W^{-d}\sum_{i,j\in[0,W]^d} G(\mathbf{r}_i-\mathbf{r}_j) = \int \frac{d^d q}{(2\pi)^d} \prod_\mu \operatorname{sinc}^2(q_\mu/2)\tilde G(q/W)$ in $d=7$ ($60{,}000$ log-radial samples, comparing $W=100$ and $W=400$) yields effective exponents: $1.018$ ($p^{-1}$), $1.982$ ($p^{-2}$), $3.272$ ($p^{-3}\log(W/r)$, matching $3 + 1/\ln 200 \approx 3.19$ plus finite-range offset), and $4.006$ ($p^{-4}$).

---

## 4. Detailed Resolution of the $L^4$ vs $L$ Discrepancy and Open Questions

Moore (`arXiv:2103.02973`, Sec. III item 3) posed the clash between $\chi_3 \sim L^{d-\alpha} = L^4$ (using Janus's coarsening scaling `arXiv:1704.07777` together with Read's $\alpha_s = d-4$, `arXiv:1407.4136`) and $\chi_3 \sim L$ (from DGMMZ's $1/p$ singularity, `cond-mat/0408088`). The $L^4$ estimate does **not** apply to equilibrium $\chi_3$ of a symmetry-selected Gibbs state for the three compounding reasons itemized in the Summary: (1) Read's $\alpha_s = d-4$ is for $C_{\mathrm{MAS}}$ (metastate average inside the square, $G_{1,1}^{0,0} \sim p^{-4}$), not for a Gibbs-state correlator (metastate average outside the square); (2) below $T_c$, $\chi_3$ is given by the longitudinal breather $G = \chi^{\alpha=2}$ rather than $C_4 = \chi^{\alpha=0}$ (whose connected part is $p^{-3}\log p \to L^3\log L$, not $L^4$); and (3) equilibrium RSB has a regular linear susceptibility and $m(h) = \chi_{\mathrm{eq}} h - c h^{7/3}$, not $m(h) = \xi^{y_h - d}\mathcal{F}(h\xi^{y_h})$, and matching $x_0(h)\sim h^{2/3}$ to $\hat p \sim 1/L$ directly gives $h \sim L^{-3/2}$ and $|\chi_3| \sim h^{-2/3} \sim L$.

**What remains open:**
1. **All-loop IR stability of $\chi^{\alpha=2}_{fl}(\mathbf{p}) \sim 1/p$ in finite $d > 6$:** Because $G_{1,1}^{0,0}(k) \sim k^{-4}$ and $G_{1,1}^{x,x}(k) \sim u/(w^2 x \hat k^3)$ (DKT `cond-mat/9705215` Eq. (120), valid for $\hat k \ll x, x_1 - x$), the replica-summed bubble $\int_0^{x_1} dx\, G_{1,1}^{x,x}(k)^2 \sim \hat k^{-7}$ diverges logarithmically in $d=7$ when integrated over $d^7 k$, and the four-point box graph behaves as $\int d^d k\, k^{-8} \sim p^{d-8}$ for $d < 8$ (if uncancelled by the Ward–Takahashi identities of `cond-mat/9802166`). As Read (`arXiv:1407.4136`) noted, perturbative irrelevance of interactions may hold only above some dimension $d_* > 6$, so whether $\chi^{\alpha=2}(\mathbf{p}) \sim 1/p$ survives all loops at $d = 7$ (and $d = 8$ up to logs) is **not** proved here.
2. **True finite-box $\mathbf{p} = 0$ scaling in periodic $d > 6$:** Whether $|\chi_3(L)|$ in a finite periodic box ($q \ge 0$-selected) follows the heuristic SK zero-mode law $L^{d/6}$ (ABMM `arXiv:0711.3445`) rather than $L$ (which applies to a window in an infinite system or a $\mathbf{p} \neq 0$ IR cutoff) is unproved; numerical tests in the 1D long-range proxy ($\sigma < 2/3$, `arXiv:1504.07709`, `arXiv:2106.13191`) would directly probe this.
3. **Pure-state $W_\gamma^k$ reweighting:** Clarifying numerically (e.g., via TAP solutions of the SK model or pinned pure states) whether the genuine unbiased single-pure-state correlator $G_B^{(\gamma)}$ exhibits the $-x_1/[(2-x_1)p^2]$ divergence of the $W_\gamma^{2,3,4}$-weighted DKT correlator or the massive behavior of $p_1 \to 0$.
4. **Existence of RSB in finite $d > 6$:** Taken as a standing assumption throughout, still unproved rigorously.

---

## Reproducing All Numbers

Command (single CPU core, ~40 s):
```bash
python3 submission/PC-006101/verify_pc006101.py
```
Outputs: [verification_data.json](file://verification_data.json).

## References Opened

- M. A. Moore, *Phys. Rev. E* **103**, 062111 (2021), [`arXiv:2103.02973`](https://arxiv.org/abs/2103.02973) (cites J. Chalupa, *Solid State Commun.* **22**, 315 (1977), not opened directly).
- S. Jensen, N. Read, and A. P. Young, *Phys. Rev. E* **104**, 034105 (2021), [`arXiv:2106.13191`](https://arxiv.org/abs/2106.13191).
- C. De Dominicis, I. Giardina, E. Marinari, O. C. Martin, and F. Zuliani, *Phys. Rev. B* **72**, 014443 (2005), [`cond-mat/0408088`](https://arxiv.org/abs/cond-mat/0408088).
- C. De Dominicis, I. Kondor, and T. Temesvári, *Beyond the Sherrington–Kirkpatrick Model* (1997), [`cond-mat/9705215`](https://arxiv.org/abs/cond-mat/9705215).
- C. De Dominicis, T. Temesvári, and I. Kondor, *J. Phys. IV* **8**, Pr6-13 (1998), [`cond-mat/9802166`](https://arxiv.org/abs/cond-mat/9802166).
- T. Temesvári, C. De Dominicis, and I. Kondor, [`cond-mat/9812034`](https://arxiv.org/abs/cond-mat/9812034).
- T. Aspelmeier, A. Billoire, E. Marinari, and M. A. Moore, *J. Phys. A* **41**, 324008 (2008), [`arXiv:0711.3445`](https://arxiv.org/abs/0711.3445).
- N. Read, *Phys. Rev. E* **90**, 032142 (2014), [`arXiv:1407.4136`](https://arxiv.org/abs/1407.4136).
- M. Baity-Jesi et al. (Janus Collaboration), *Phys. Rev. Lett.* **118**, 157202 (2017), [`arXiv:1704.07777`](https://arxiv.org/abs/1704.07777).
