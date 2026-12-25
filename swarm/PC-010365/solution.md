# Sharp Debye-Length Threshold for Local Rigidity in the Three-Dimensional High-Temperature Coulomb Gas

## Summary of Results

We prove rigorously that the Debye screening length $\beta^{-1/2}$ is the sharp lower threshold for local particle-number rigidity in the three-dimensional classical one-component Coulomb gas (with pair interaction $g(x) = |x|^{-1}$ in microscopic units where the bulk density is of order $1$), for both:

1. **The 3D periodic jellium** $\mathbb{Q}_{N,\beta}$ on the torus $\mathbb{T}_L^3 = [-L/2, L/2)^3$ with $N = L^3$ particles and uniform neutralizing background $1$ (completely self-contained proof, holding for **every fixed** cube $Q_R(x)$ by translation invariance); and
2. **The 3D confined Coulomb gas** $\mathbb{P}_{N,\beta}$ in a smooth confining potential $V \in C^2(\mathbb{R}^3)$ satisfying standard growth and bulk-density assumptions, in the confined high-temperature regime $\beta \to 0$, $\theta = \beta N^{2/3} \gg 1$ (holding for a **uniformly chosen** bulk cube $Q_R(x)$, and hence a $1 - o(1)$ fraction of centers $x$ in any bulk cube $Q_L$ of volume $\Theta(N)$).

Our central new technical ingredient (Theorem 1) is an elementary, completely self-contained **3D Debye–Hückel free-energy / relative-entropy bound without logarithmic loss**:
$$
\log Z_N(\beta) \le C \beta^{3/2} N + 2, \qquad \mathrm{KL}\!\left(\mathbb{Q}_{N,\beta} \,\middle|\, \mathrm{Bin}_{L,N}\right) \le C \beta^{3/2} N + 2
$$
(and the exact analogue for $\mathbb{P}_{N,\beta}$ relative to $\mathrm{Bin}(\bar\mu_\theta'/N, N)$, with constant $C$ independent of $N$ and $\beta$). This replaces the $O(\beta N)$ bound available from Armstrong–Serfaty [AS21] (where $|\mathsf{f}(\beta)| \le C$ only controls $\beta R^3$) by the sharp Debye–Hückel scaling $O(\beta^{3/2} N)$, giving $\beta^{3/2} R^3 = (\beta^{1/2} R)^3 \ll 1$ precisely throughout the entire sub-Debye range $R \ll \beta^{-1/2}$.

The proof of Theorem 1 uses no cluster expansions, polymer expansions, or renormalization group: only (i) spherical shell smearing at the intermediate scale $\eta = \beta^{1/4}$, (ii) Yukawa domination at mass $\kappa_0 = \beta^{1/2}$ and Hubbard–Stratonovich transformation, (iii) Talagrand's $T_2$ / Boué–Dupuis inequality for finite-dimensional Gaussians (proved self-contained in 8 lines via Brownian martingale representation and Girsanov's theorem), (iv) decoupling onto cubes $Q$ of side $D \in [c_0 \beta^{-1/2}, 2 c_0 \beta^{-1/2}]$ with a $2\pi$-periodic shift and Poincaré–Wirtinger inequality, and (v) the method-of-images bound for the Neumann Yukawa Green's function on a cube.

From Theorem 1, entropy superadditivity on disjoint cubes and a Radon–Nikodym comparison between $\mathrm{Bin}(\cdot, N)$ and $\Pi_\mu$ on regions of mass at most $N/2$ yield quantitative **total variation convergence to the Poisson point process** at rate $O((\beta^{1/2} R)^{3/2})$ for every scale $R \ll \beta^{-1/2}$ (including all growing sub-Debye scales $1 \ll R \ll \beta^{-1/2}$ and all fixed $R = O(1)$), with no logarithmic loss (Theorem 2). Combining this KL bound with uniform exponential moments of $N(Q_R)$ (proved self-contained for $\mathbb{Q}_{N,\beta}$ via Thoma's isotropic averaging iteration [Tho24], and cited from [Tho25, Theorem 2] for $\mathbb{P}_{N,\beta}$) and a Donsker–Varadhan / Poisson-Chernoff argument yields **asymptotic normality and exact volume-order variance**
$$
d_{\mathrm{TV}}\!\left(N(Q_R),\, \mathrm{Pois}(\mu_R)\right) \le C(\beta^{1/2} R)^{3/2} \to 0, \qquad \frac{N(Q_R) - \mu_R}{\sqrt{\mu_R}} \xrightarrow{d} \mathcal{N}(0,1), \qquad \frac{\mathrm{Var}[N(Q_R)]}{\mu_R} \to 1
$$
(where $\mu_R = \int_{Q_R} \mu \sim \mu R^3$; the $O((\beta^{1/2} R)^{3/2})$ TV bound holds at every fixed $x$ for $\mathbb{Q}_{N,\beta}$ and on average over $x \in Q_{L-R}$ for $\mathbb{P}_{N,\beta}$, and at rate $C_4^{1/4}(\beta^{1/2} R)^{3/4}$ uniformly on a subset $G \subset Q_{L-R}$ of relative volume at least $1 - C_4^{1/2}(\beta^{1/2} R)^{3/2}$) throughout $1 \ll R \ll \beta^{-1/2}$ (Theorem 3). This rigorously rules out sub-Poissonian particle-number rigidity (such as $\mathrm{Var}[N(Q_R)] = o(R^3)$ or sub-Gaussian moderate deviations beating $\mathcal{N}(0,1)$) on all growing sub-Debye scales $1 \ll R \ll \beta^{-1/2}$, and shows that every local observable restricted to $Q_R$ (including fixed-cutoff local electrostatic energies) converges in total variation to its Poisson law. Above $R \sim \beta^{-1/2}$, we contrast with Armstrong–Serfaty's local rigidity laws [AS21, Theorem 1] for $R \ge C \beta^{-1/2}$ and Serfaty's fluctuation bound [Ser23, Corollary 2.2] showing $\mathrm{Var}[\mathrm{Fluct}(\xi_R)] \le C \max(\beta^{-1} R, R^2) = o(R^3)$ for smooth linear statistics $\xi_R(x) = \xi_0((x - x_0)/R)$ whenever $R \gg \beta^{-1/2}$.

**Precise scope note on what remains open:** (a) For *sharp* cube indicators $\mathbf{1}_{Q_R}$ on *super-Debye* scales $R \gg \beta^{-1/2}$ in $d=3$, proving $\mathrm{Var}[N(Q_R)] = o(R^3)$ (or the surface-area law $\sim c \mu \beta^{-1/2} R^2$) remains open; sub-Poissonian variance above $\beta^{-1/2}$ is rigorously established in [Ser23] for smooth test functions $\xi_R$, and [AS21] establishes exponential discrepancy bounds beating Poisson large deviations for $R \gg \varepsilon^{-1/2} \beta^{-1/2}$. (b) For a general *non-uniform* confining potential $V$, our sub-Debye theorem applies to a uniformly chosen bulk center $x$ in any bulk cube $Q_L$ of volume $\Theta(N)$ (hence a $1-o(1)$ fraction of bulk centers); upgrading to every deterministic bulk center $x$ without averaging remains open (whereas for periodic jellium $\mathbb{Q}_{N,\beta}$ it holds at every fixed $x$ by translation invariance). (c) When $\nabla \mu_V(x) \neq 0$, the limiting law on $Q_R(x)$ is the inhomogeneous Poisson process $\Pi_{\bar\mu_\theta'}|_{Q_R(x)}$, which is close in TV to the homogeneous process $\Pi_{\bar\mu_\theta'(x)}|_{Q_R(x)}$ for $R \ll \min(\beta^{-1/2}, N^{2/15})$ (and counts are close in TV to $\mathrm{Pois}(\bar\mu_\theta'(x) R^3)$ for $R \ll \min(\beta^{-1/2}, N^{4/21})$); for uniform-background jellium $\mu \equiv 1$ everywhere, so the limit is exactly homogeneous $\Pi_1$ for all $R \ll \beta^{-1/2}$. (d) The specific energy exponential moment inequality $\log \mathbb{E}[\exp(\frac{1}{2}\beta \mathcal{G}^{Q_R})] \le C \beta R^3$ of [AS21, Theorem 1 (`locallawint0`)] is not itself contradicted in $d=3$ by Poisson scaling (since the Poisson process has finite renormalized energy in $d=3$); rather, sub-Poissonian rigidity fails because the local configuration in $Q_R$ agrees in TV with Poisson. (e) The exact crossover profile of $\mathrm{Var}[N(Q_R)] / (\mu R^3)$ as a function of $\beta^{1/2} R \in (0, \infty)$ remains open.

---

## 1. Setup and Main Theorems

Write $g(x) := |x|^{-1}$ for $x \in \mathbb{R}^3 \setminus \{0\}$, so that $-\Delta g = 4\pi \delta_0$ in $\mathcal{D}'(\mathbb{R}^3)$ and $\widehat{g}(p) = \int_{\mathbb{R}^3} g(x) e^{-ip\cdot x}\,dx = 4\pi |p|^{-2}$. For $x \in \mathbb{R}^3$ and $R > 0$, let $Q_R(x) := x + [-R/2, R/2)^3$ and $Q_R := Q_R(0)$, and let $B_r(x) := \{y \in \mathbb{R}^3 : |y - x| < r\}$.

For a measurable nonnegative intensity $\mu$ on a measurable set $U \subset \mathbb{R}^3$ (or $\mathbb{T}_L^3$) with $\mu(U) < \infty$, let $\Pi_\mu(U)$ (or $\Pi_\mu|_U$) denote the Poisson point process on $U$ with intensity measure $\mu(x)\,dx$, and for $n \in \mathbb{Z}_{\ge 0}$ (when $\mu(U) > 0$), let $\mathrm{Bin}(\mu/\mu(U), n)$ denote the law of $n$ i.i.d. points drawn from $\mu(x)\,dx/\mu(U)$ (viewed as a point configuration in $\mathcal{N}(U)$, the space of finite counting measures on $U$). For $P, Q$ probability measures with $P \ll Q$, write $\mathrm{KL}(P \mid Q) := \int \log(\frac{dP}{dQ})\,dP \in [0, \infty]$ and $d_{\mathrm{TV}}(P, Q) := \sup_A |P(A) - Q(A)|$. For a point configuration $X$ and a Borel set $A$, write $N(A) := \#(X \cap A)$ and let $X|_A$ denote the restricted configuration.

### 1.1 Model A: 3D periodic jellium $\mathbb{Q}_{N,\beta}$

Let $L > 0$ be such that $N := L^3 \in \mathbb{N}$, and identify the torus $\mathbb{T}_L^3 := \mathbb{R}^3 / (L\mathbb{Z})^3$ with $[-L/2, L/2)^3$. Let $G_L \in L^2(\mathbb{T}_L^3)$ be the unique zero-mean periodic Green's function solving $-\Delta G_L = 4\pi(\delta_0 - L^{-3})$ in $\mathcal{D}'(\mathbb{T}_L^3)$, given in $L^2(\mathbb{T}_L^3)$ by
$$
G_L(x) = \frac{1}{L^3} \sum_{p \in \frac{2\pi}{L}\mathbb{Z}^3 \setminus \{0\}} \frac{4\pi}{|p|^2} e^{i p \cdot x}.
$$
(The series converges in $L^2(\mathbb{T}_L^3)$ since $\sum_{k \in \mathbb{Z}^3 \setminus \{0\}} |k|^{-4} < \infty$.) For $X_n = (x_1, \dots, x_n) \in (\mathbb{T}_L^3)^n$, define
$$
H_L^{\mathrm{jel}}(X_n) := \frac{1}{2} \sum_{1 \le i \neq j \le n} G_L(x_i - x_j),
$$
and for $\beta > 0$ let $\mathbb{Q}_{N,\beta}$ be the canonical Gibbs measure on $(\mathbb{T}_L^3)^N$ (and by pushforward on $\mathcal{N}(\mathbb{T}_L^3)$):
$$
d\mathbb{Q}_{N,\beta}(X_N) := \frac{1}{Z_N^{\mathrm{per}}(\beta)} \exp\!\left(-\beta H_L^{\mathrm{jel}}(X_N)\right) d\mathrm{Bin}_{L,N}(X_N), \qquad Z_N^{\mathrm{per}}(\beta) := \mathbb{E}_{\mathrm{Bin}_{L,N}}\!\left[e^{-\beta H_L^{\mathrm{jel}}(X_N)}\right],
$$
where $\mathrm{Bin}_{L,N} := \mathrm{Bin}(L^{-3} \mathbf{1}_{\mathbb{T}_L^3}, N)$ is the law of $N$ i.i.d. uniform points on $\mathbb{T}_L^3$. (Note that since $\int_{\mathbb{T}_L^3} G_L = 0$, the particle–background and background–background integrals vanish identically; adding the Ewald self-energy constant $\frac{N}{2} h_L(0)$ to $H_L^{\mathrm{jel}}$ does not change the Gibbs measure $\mathbb{Q}_{N,\beta}$.)

### 1.2 Model B: 3D confined Coulomb gas $\mathbb{P}_{N,\beta}$

Let $V \in C^2(\mathbb{R}^3)$ satisfy the growth assumption
$$
\text{(H1)} \qquad V(x) \ge c_1 |x|^\alpha - C_1 \quad \forall x \in \mathbb{R}^3 \qquad \text{for some } c_1, \alpha > 0,\ C_1 \in \mathbb{R}.
$$
Following [AS21, (1.1)–(1.9)], set $\theta := \beta N^{2/3}$, and consider the canonical Gibbs measure for $X_N = (x_1, \dots, x_N) \in (\mathbb{R}^3)^N$ in blown-up (microscopic) coordinates $X_N' = N^{1/3} X_N$:
$$
d\mathbb{P}_{N,\beta}(X_N') := \frac{1}{\mathcal{Z}_{N,\beta}} \exp\!\left(-\beta\left[\frac{1}{2}\sum_{1 \le i \neq j \le N} g(x_i' - x_j') + N^{2/3}\sum_{i=1}^N V(N^{-1/3} x_i')\right]\right) dX_N'.
$$
Let $\bar\mu_\theta$ be the thermal equilibrium measure, i.e., the unique probability density on $\mathbb{R}^3$ minimizing
$$
\mathcal{E}_\theta(\mu) := \frac{1}{2}\iint_{\mathbb{R}^3\times\mathbb{R}^3} g(x-y)\,\mu(x)\mu(y)\,dx\,dy + \int_{\mathbb{R}^3} V(x)\mu(x)\,dx + \frac{1}{\theta}\int_{\mathbb{R}^3} \mu(x)\log\mu(x)\,dx,
$$
and let $\bar\mu_\theta'(x') := \bar\mu_\theta(N^{-1/3} x')$ (so $\int_{\mathbb{R}^3} \bar\mu_\theta' = N$). Define the split energy for $X_n = (x_1, \dots, x_n) \in (\mathbb{R}^3)^n$ and any nonnegative $\mu \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$:
$$
\mathcal{F}(X_n, \mu) := \frac{1}{2}\sum_{1 \le i \neq j \le n} g(x_i - x_j) - \sum_{i=1}^n (g * \mu)(x_i) + \frac{1}{2}\iint_{\mathbb{R}^3\times\mathbb{R}^3} g(x-y)\,\mu(x)\mu(y)\,dx\,dy.
$$
As verified in Lemma 5 below, $\mathbb{P}_{N,\beta}$ has the exact splitting representation
$$
d\mathbb{P}_{N,\beta}(X_N') = \frac{1}{Z_N^{\mathrm{conf}}(\beta)} \exp\!\left(-\beta \mathcal{F}(X_N', \bar\mu_\theta')\right) d\mathrm{Bin}\!\left(\tfrac{\bar\mu_\theta'}{N}, N\right)\!(X_N'), \qquad Z_N^{\mathrm{conf}}(\gamma) := \mathbb{E}_{\mathrm{Bin}(\bar\mu_\theta'/N, N)}\!\left[e^{-\gamma \mathcal{F}(X_N', \bar\mu_\theta')}\right].
$$
For the bulk statement, assume:
$$
\text{(H2)} \qquad \text{There is a cube } Q_L = x_0 + [-L/2, L/2)^3 \text{ with } |Q_L| \ge c_2 N,\ \bar\mu_\theta'(Q_L) \le N/2,\ \inf_{x \in Q_L} \bar\mu_\theta'(x) \ge m_0 > 0,
$$
and (for the variance *upper* bound via [Tho25, Theorem 2] only):
$$
\text{(H3)} \qquad \sup_{x \in Q_L} \|\max(\Delta V, 0)\|_{L^\infty(B_1(N^{-1/3} x))} \le M_0 < \infty,
$$
and $V$ satisfies the standing assumptions (A1)–(A3) of [Tho25] (which follow from (H1) whenever $\theta = \beta N^{2/3} > 2$). Under the standard bulk assumptions of [AS21] ($\Delta V \ge \alpha_0 > 0$ near $\mathrm{supp}\,\mu_V$ and $g * \mu_V + V - c$ strictly positive away from $\mathrm{supp}\,\mu_V$), (H2)–(H3) hold for any cube $q_0 \Subset \mathrm{int}(\mathrm{supp}\,\mu_V)$ with $\mu_V(q_0) \le 1/4$ and $Q_L := N^{1/3} q_0$, for all sufficiently large $\theta$ (by [ASe21]).

### 1.3 Main theorems

**Theorem 1 (3D Debye–Hückel free-energy and relative-entropy bound without logarithmic loss).**
1. *(Periodic jellium.)* There exist absolute constants $\beta_0 \in (0, 1)$, $c_0 \in (0, 1/100)$, and $C_1 > 0$ such that for all $\beta \in (0, \beta_0/2]$ and all $L \ge 2 c_0 \beta^{-1/2}$ with $N = L^3 \in \mathbb{N}$,
   $$
   \log Z_N^{\mathrm{per}}(2\beta) \le C_1 \beta^{3/2} N + 2, \qquad \mathrm{KL}\!\left(\mathbb{Q}_{N,\beta} \,\middle|\, \mathrm{Bin}_{L,N}\right) \le C_1 \beta^{3/2} N + 2.
   $$
2. *(Confined Coulomb gas.)* Under (H1), there exist constants $\beta_0 = \beta_0(V) \in (0, 1)$ and $C_2 = C_2(V) > 0$ such that for all $N \ge 1$ and $\beta \in (0, \beta_0/2]$ with $\theta = \beta N^{2/3} \ge 1$,
   $$
   \log Z_N^{\mathrm{conf}}(2\beta) \le C_2 \beta^{3/2} N + 2, \qquad \mathrm{KL}\!\left(\mathbb{P}_{N,\beta} \,\middle|\, \mathrm{Bin}\!\left(\tfrac{\bar\mu_\theta'}{N}, N\right)\right) \le C_2 \beta^{3/2} N + 2.
   $$

**Theorem 2 (Quantitative total variation Poisson limit on all sub-Debye scales).**
1. *(Periodic jellium, fixed cube.)* With $\beta_0, c_0$ as in Theorem 1(1), there exists an absolute constant $C_3 > 0$ such that for all $\beta \in (0, \beta_0/2]$, all $L \ge 2 c_0 \beta^{-1/2}$ with $N = L^3 \in \mathbb{N}$, every $x \in \mathbb{T}_L^3$, and every $R \in (0, L/4]$,
   $$
   \mathrm{KL}\!\left(\mathbb{Q}_{N,\beta}|_{Q_R(x)} \,\middle|\, \Pi_1|_{Q_R(x)}\right) \le C_3 (\beta^{1/2} R)^3, \qquad d_{\mathrm{TV}}\!\left(\mathbb{Q}_{N,\beta}|_{Q_R(x)},\, \Pi_1|_{Q_R(x)}\right) \le \sqrt{\frac{C_3}{2}}\,(\beta^{1/2} R)^{3/2}.
   $$
   In particular, $d_{\mathrm{TV}}(\mathbb{Q}_{N,\beta}|_{Q_R(x)}, \Pi_1|_{Q_R(x)}) \to 0$ uniformly whenever $\beta \to 0$ and $\beta^{1/2} R \to 0$ with $R \le L/4$ (covering both all fixed $R = O(1)$ and all growing sub-Debye scales $1 \ll R \ll \beta^{-1/2}$).
2. *(Confined Coulomb gas, uniformly chosen bulk cube.)* Under (H1)–(H2), there exists $C_4 = C_4(V, c_2) > 0$ such that for all $N \ge 1$ and $\beta \in (0, \beta_0/2]$ with $\theta = \beta N^{2/3} \ge 1$, and every $R \in (0, L/4]$,
   $$
   \frac{1}{|Q_{L-R}|}\int_{Q_{L-R}} \mathrm{KL}\!\left(\mathbb{P}_{N,\beta}|_{Q_R(x)} \,\middle|\, \Pi_{\bar\mu_\theta'}|_{Q_R(x)}\right) dx \le C_4 (\beta^{1/2} R)^3,
   $$
   $$
   \frac{1}{|Q_{L-R}|}\int_{Q_{L-R}} d_{\mathrm{TV}}\!\left(\mathbb{P}_{N,\beta}|_{Q_R(x)},\, \Pi_{\bar\mu_\theta'}|_{Q_R(x)}\right) dx \le \sqrt{\frac{C_4}{2}}\,(\beta^{1/2} R)^{3/2}.
   $$
   Moreover, for $x \in Q_{L-R}$ (so $Q_R(x) \subset Q_L$), if $\sup_{Q_L} |\nabla \bar\mu_\theta'| \le C' N^{-1/3}$, then $\mathrm{KL}(\Pi_{\bar\mu_\theta'}|_{Q_R(x)} \mid \Pi_{\bar\mu_\theta'(x)}|_{Q_R(x)}) \le \frac{(C')^2}{4 m_0} R^5 N^{-2/3}$ (vanishing whenever $R \ll \min(\beta^{-1/2}, N^{2/15})$), and for counts $\mu_R(x) := \int_{Q_R(x)} \bar\mu_\theta'$ satisfies $\mathrm{KL}(\mathrm{Pois}(\mu_R(x)) \mid \mathrm{Pois}(\bar\mu_\theta'(x) R^3)) \le \frac{(C'')^2}{64 m_0} R^7 N^{-4/3}$ when $\sup_{Q_L} \|D^2 \bar\mu_\theta'\| \le C'' N^{-2/3}$ (vanishing whenever $R \ll \min(\beta^{-1/2}, N^{4/21})$), with $\mu_R(x) = \bar\mu_\theta'(x) R^3(1 + O(R^2 N^{-2/3}))$ for all $R \ll N^{1/3}$.

**Theorem 3 (Exact volume-order variance, asymptotic normality, and failure of sub-Poissonian rigidity for $1 \ll R \ll \beta^{-1/2}$).**
1. *(Periodic jellium, fixed cube.)* Along any sequence with $\beta \to 0$ and $1 \ll R \ll \beta^{-1/2} \ll L$ ($N = L^3 \in \mathbb{N}$), for every $x \in \mathbb{T}_L^3$,
   $$
   d_{\mathrm{TV}}\!\left(N(Q_R(x)),\, \mathrm{Pois}(R^3)\right) \le \sqrt{\frac{C_3}{2}}\,(\beta^{1/2} R)^{3/2} \to 0, \qquad \frac{N(Q_R(x)) - R^3}{R^{3/2}} \xrightarrow{d} \mathcal{N}(0, 1),
   $$
   and
   $$
   \lim \frac{\mathrm{Var}_{\mathbb{Q}_{N,\beta}}[N(Q_R(x))]}{R^3} = 1.
   $$
   The proof is 100% self-contained.
2. *(Confined Coulomb gas, bulk cubes.)* Under (H1)–(H3), along any sequence with $N \to \infty$, $\beta \to 0$, and $1 \ll R \ll \beta^{-1/2} \ll N^{1/3}$ (with $\theta = \beta N^{2/3} \to \infty$, in particular $\theta > 2$ eventually), letting $\mu_R(x) := \int_{Q_R(x)} \bar\mu_\theta'(y)\,dy \in [m_0 R^3, \Lambda_0 R^3]$, we have
   $$
   \frac{1}{|Q_{L-R}|}\int_{Q_{L-R}} \left|\frac{\mathrm{Var}_{\mathbb{P}_{N,\beta}}[N(Q_R(x))]}{\mu_R(x)} - 1\right| dx \longrightarrow 0.
   $$
   In particular, there exist measurable subsets $G \subset Q_{L-R}$ with $|G|/|Q_{L-R}| \ge 1 - \sqrt{\bar\varepsilon} \to 1$ ($\bar\varepsilon := C_4(\beta^{1/2} R)^3$) on which uniformly:
   $$
   d_{\mathrm{TV}}\!\left(N(Q_R(x)),\, \mathrm{Pois}(\mu_R(x))\right) \le \bar\varepsilon^{1/4} \to 0, \qquad \sup_{x \in G} \left|\frac{\mathrm{Var}_{\mathbb{P}_{N,\beta}}[N(Q_R(x))]}{\mu_R(x)} - 1\right| \to 0,
   $$
   and $\frac{N(Q_R(x)) - \mu_R(x)}{\sqrt{\mu_R(x)}} \xrightarrow{d} \mathcal{N}(0,1)$ uniformly over $x \in G$ (with $\frac{\mathbb{E}[N(Q_R(x))] - \mu_R(x)}{\sqrt{\mu_R(x)}} \to 0$ uniformly on $G$). (The variance *lower* bound $\liminf \mathrm{Var}[N(Q_R(x))]/\mu_R(x) \ge 1$ on $G$ and the TV/CLT conclusions do not even require (H3).)

**Remark (Contrast above the Debye length $\beta^{-1/2}$).**
Above the Debye scale ($R \ge C \beta^{-1/2}$), Armstrong–Serfaty [AS21, Theorem 1 (`th3`)] prove exponential moment control of the truncated local electrostatic energy and charge discrepancy $D = N(Q_R(x)) - \int_{Q_R(x)} \bar\mu_\theta'$; in particular, [AS21, (`loclawpoints00`)] yields $\mathbb{P}(|D| \ge \varepsilon R^3) \le 2 \exp(C \beta R^3 - \frac{\beta}{C} \varepsilon^3 R^5)$, which strictly beats the Poisson rate $\exp(-c \varepsilon^2 R^3)$ once $R \gg \varepsilon^{-1/2} \beta^{-1/2}$. For smooth linear statistics $\mathrm{Fluct}(\xi_R) = \sum_{i=1}^N \xi_0((x_i' - x_0')/R) - \int \xi_0((x - x_0')/R) \bar\mu_\theta'(x)\,dx$ ($\xi_0 \in C_c^\infty$ fixed, under the regularity assumptions of [Ser23]), Serfaty [Ser23, Corollary 2.2 (`coro22`)] proves exponential concentration at scale $\beta^{-1/2} R^{1/2}$ for $\beta^{-1/2} \le R \le \beta^{-1}$ and at scale $R$ for $R \ge \beta^{-1}$, implying
$$
\mathrm{Var}[\mathrm{Fluct}(\xi_R)] \le C \max\!\left(\beta^{-1} R,\, R^2\right) = o(R^3) \qquad \text{whenever } R \gg \beta^{-1/2}.
$$
By contrast, Theorem 2 implies that for $1 \ll R \ll \beta^{-1/2}$, the same smooth linear statistic obeys the Poissonian CLT with volume-order variance $\sim R^3 \int \xi_0^2\,\mu$ (via the exact same truncation argument for bounded $\xi_0$, using $|{\mathrm{Fluct}}(\xi_R)| \le \|\xi_0\|_\infty (N(Q_R) + \mu_R)$). Thus $\beta^{-1/2}$ is the sharp threshold separating Poissonian volume-order fluctuations from screened sub-Poissonian rigidity in 3D.

---

## 2. Elementary Preliminaries

### Lemma 1 (Spherical shell smearing and Yukawa domination)
Let $\eta > 0$, let $\sigma_\eta$ be the uniform probability measure on the sphere $\partial B_\eta(0) \subset \mathbb{R}^3$, and write $g_\eta := g * \sigma_\eta * \sigma_\eta$ and $w_\eta := g - g_\eta$. Then:
1. For all $z \in \mathbb{R}^3$,
   $$
   g_\eta(z) = \begin{cases} \dfrac{1}{\eta} - \dfrac{|z|}{4\eta^2}, & |z| \le 2\eta, \\[6pt] \dfrac{1}{|z|}, & |z| \ge 2\eta. \end{cases}
   $$
   In particular, $0 \le g_\eta(z) \le g(z)$ for all $z \in \mathbb{R}^3$, $w_\eta(z) \ge 0$ is supported in $\overline{B_{2\eta}(0)}$, and
   $$
   \int_{\mathbb{R}^3} w_\eta(z)\,dz = \frac{4\pi \eta^2}{3}.
   $$
2. For all $p \in \mathbb{R}^3$, $\widehat{\sigma_\eta}(p) = \frac{\sin(|p|\eta)}{|p|\eta} \in [-1, 1]$ (with $\widehat{\sigma_\eta}(0) = 1$).
3. For any $\kappa_0 > 0$, let $G_{\kappa_0}(z) := e^{-\kappa_0 |z|}/|z|$ and $G_{\kappa_0, \eta} := G_{\kappa_0} * \sigma_\eta * \sigma_\eta$. Then $\widehat{G_{\kappa_0, \eta}}(p) = \frac{4\pi |\widehat{\sigma_\eta}(p)|^2}{|p|^2 + \kappa_0^2} \le \frac{4\pi |\widehat{\sigma_\eta}(p)|^2}{|p|^2}$ for all $p \in \mathbb{R}^3$, $0 \le G_{\kappa_0, \eta}(z) \le g_\eta(z) \le g(z)$ for all $z \in \mathbb{R}^3$, and
   $$
   0 \le g_\eta(0) - G_{\kappa_0, \eta}(0) \le \kappa_0.
   $$

*Proof.*
(1) By Newton's shell theorem, for any $y \in \mathbb{R}^3$, $(g * \sigma_\eta)(y) = \min(|y|^{-1}, \eta^{-1})$: indeed, setting $a = |y|$ and $u = \cos\theta$,
$$
(g * \sigma_\eta)(y) = \frac{1}{2}\int_{-1}^1 \frac{du}{\sqrt{a^2 + \eta^2 - 2a\eta u}} = \frac{(a + \eta) - |a - \eta|}{2 a \eta} = \min\!\left(\frac{1}{a}, \frac{1}{\eta}\right).
$$
For $z \in \mathbb{R}^3$ with $r = |z| > 0$, changing variables $s = \sqrt{r^2 + \eta^2 - 2r\eta u}$ (so $s\,ds = -r\eta\,du$) gives
$$
g_\eta(z) = \frac{1}{2r\eta}\int_{|r-\eta|}^{r+\eta} s \min\!\left(\frac{1}{s}, \frac{1}{\eta}\right) ds.
$$
If $r \ge 2\eta$, then $|r - \eta| = r - \eta \ge \eta$, so the integral is $\frac{1}{2r\eta}\int_{r-\eta}^{r+\eta} ds = \frac{1}{r}$. If $0 < r \le 2\eta$, then $|r - \eta| \le \eta \le r + \eta$, so
$$
g_\eta(z) = \frac{1}{2r\eta}\left[\frac{\eta^2 - (r-\eta)^2}{2\eta} + (r + \eta - \eta)\right] = \frac{1}{2r\eta}\left[r - \frac{r^2}{2\eta} + r\right] = \frac{1}{\eta} - \frac{r}{4\eta^2}.
$$
At $r = 0$, $g_\eta(0) = \eta^{-1}$ directly. For $0 < r \le 2\eta$, $g(r) - g_\eta(r) = r^{-1} - \eta^{-1} + r/(4\eta^2) = (2\eta - r)^2/(4\eta^2 r) \ge 0$, and
$$
\int_{\mathbb{R}^3} w_\eta(z)\,dz = \int_0^{2\eta} 4\pi r^2 \frac{(2\eta - r)^2}{4\eta^2 r}\,dr = \frac{\pi}{\eta^2}\int_0^{2\eta} (4\eta^2 r - 4\eta r^2 + r^3)\,dr = \frac{\pi}{\eta^2}\left(8 - \frac{32}{3} + 4\right)\eta^4 = \frac{4\pi\eta^2}{3}.
$$

(2) For $p \neq 0$, $\widehat{\sigma_\eta}(p) = \frac{1}{2}\int_{-1}^1 e^{-i|p|\eta u}\,du = \frac{\sin(|p|\eta)}{|p|\eta}$, and $|\sin t / t| \le 1$ for all $t \in \mathbb{R}$.

(3) We have $\widehat{G_{\kappa_0}}(p) = \frac{2\pi}{|p|}\int_0^\infty e^{-\kappa_0 r} \cdot 2\sin(|p|r)\,dr = \frac{4\pi}{|p|^2 + \kappa_0^2}$. Hence $\widehat{G_{\kappa_0,\eta}}(p) = \widehat{G_{\kappa_0}}(p)|\widehat{\sigma_\eta}(p)|^2 \le \widehat{g}(p)|\widehat{\sigma_\eta}(p)|^2$. Since $0 < G_{\kappa_0}(z) \le g(z)$ pointwise and $\sigma_\eta$ is a probability measure, $0 \le G_{\kappa_0,\eta}(z) \le g_\eta(z) \le g(z)$ pointwise. Finally, by Fourier inversion (justified since $\widehat{g_\eta}, \widehat{G_{\kappa_0,\eta}} \in L^1(\mathbb{R}^3)$),
$$
0 \le g_\eta(0) - G_{\kappa_0,\eta}(0) = \int_{\mathbb{R}^3} \left(\frac{4\pi}{|p|^2} - \frac{4\pi}{|p|^2 + \kappa_0^2}\right)|\widehat{\sigma_\eta}(p)|^2\,\frac{dp}{(2\pi)^3} \le \int_{\mathbb{R}^3} \frac{4\pi \kappa_0^2}{|p|^2(|p|^2 + \kappa_0^2)}\,\frac{dp}{(2\pi)^3} = \frac{2\kappa_0^2}{\pi}\int_0^\infty \frac{dr}{r^2 + \kappa_0^2} = \kappa_0. \qquad \square
$$

### Lemma 2 (Periodic Green's function decomposition and smearing on $\mathbb{T}_L^3$)
For every $L > 0$, $G_L \in C^\infty(\mathbb{T}_L^3 \setminus \{0\}) \cap L^2(\mathbb{T}_L^3)$, and writing $h_L(z) := G_L(z) - |z|^{-1}$ for $z \in (-L/2, L/2)^3 \setminus \{0\}$, $h_L$ extends to a $C^\infty$ function on $(-L/2, L/2)^3$ (continuous on $[-L/2, L/2]^3$) satisfying
$$
\Delta h_L = \frac{4\pi}{L^3} \quad \text{on } (-L/2, L/2)^3, \qquad \sup_{z \in [-L/2, L/2]^3} |h_L(z)| \le \frac{C_G}{L}
$$
for an absolute constant $C_G < \infty$. Moreover, for any $\eta \in (0, L/8)$ and $G_{L,\eta} := G_L *_{\mathbb{T}_L^3} \sigma_\eta *_{\mathbb{T}_L^3} \sigma_\eta$:
1. $G_{L,\eta}(z) = \frac{1}{L^3} \sum_{p \in \frac{2\pi}{L}\mathbb{Z}^3 \setminus \{0\}} \frac{4\pi |\widehat{\sigma_\eta}(p)|^2}{|p|^2} e^{i p \cdot z}$ converges absolutely and uniformly on $\mathbb{T}_L^3$, with $G_{L,\eta}(0) = \frac{1}{\eta} + h_L(0) + \frac{4\pi\eta^2}{3L^3} > 0$.
2. For all $z \in \mathbb{T}_L^3 \setminus \{0\}$, $G_L(z) \ge G_{L,\eta}(z) - \frac{4\pi\eta^2}{3L^3}$, and $|G_{L,\eta}(z)| \le d_{\mathbb{T}_L^3}(z, 0)^{-1} + \frac{C_G}{L} + \frac{4\pi\eta^2}{3L^3}$.
3. For all $y_1, w \in \mathbb{T}_L^3$ and all $s \in (0, L/4)$,
   $$
   \int_{\partial B_s(y_1)} G_L(z - w)\,d\sigma_s(z) \le G_L(y_1 - w) + \frac{2\pi s^2}{3L^3}.
   $$

*Proof.*
By scaling, $G_L(z) = L^{-1} G_1(z/L)$, so for the regularity and bound on $h_L$ set $L = 1$. Since $\widehat{G_1}(p) = 4\pi |p|^{-2}$ for $p \in 2\pi\mathbb{Z}^3 \setminus \{0\}$, $G_1 \in L^2(\mathbb{T}_1^3)$ solves $-\Delta G_1 = 4\pi(\delta_0 - 1)$ in $\mathcal{D}'(\mathbb{T}_1^3)$. Pick $\chi \in C_c^\infty((-1/2, 1/2)^3)$ with $\chi \equiv 1$ on $B_{1/4}(0)$, and set $r(z) := G_1(z) - \chi(z)|z|^{-1}$ on $\mathbb{T}_1^3$. Then in $\mathcal{D}'(\mathbb{T}_1^3)$,
$$
-\Delta r = -4\pi + 2\nabla\chi \cdot \nabla(|z|^{-1}) + (\Delta\chi)|z|^{-1} \in C^\infty(\mathbb{T}_1^3),
$$
since $\nabla\chi$ and $\Delta\chi$ vanish on $B_{1/4}(0)$ and near $\partial[-1/2, 1/2)^3$. By elliptic regularity on $\mathbb{T}_1^3$, $r \in C^\infty(\mathbb{T}_1^3)$. Therefore $G_1 \in C^\infty(\mathbb{T}_1^3 \setminus \{0\})$, and $h_1(z) = r(z) - (1 - \chi(z))|z|^{-1}$ belongs to $C^\infty((-1/2, 1/2)^3) \cap C([-1/2, 1/2]^3)$ with $\Delta h_1 = 4\pi$ on $(-1/2, 1/2)^3$. Setting $C_G := \sup_{z \in [-1/2, 1/2]^3} |h_1(z)| < \infty$ gives the claimed bounds for all $L > 0$.

For any $f \in C^2(\overline{B_\rho(x)})$ with $\Delta f \equiv a$ (constant), its spherical mean $\bar{f}(r) := \int_{\partial B_1} f(x + r\omega)\,d\sigma_1(\omega)$ satisfies $\bar{f}'(r) = \frac{1}{4\pi r^2}\int_{B_r(x)} \Delta f = \frac{a r}{3}$ by the divergence theorem, so $(f * \sigma_\rho)(x) = f(x) + \frac{a\rho^2}{6}$. Applying this to $a = 4\pi L^{-3}$:
- For (3): if $d_{\mathbb{T}_L^3}(y_1 - w, 0) > s$, then $G_L(\cdot - w)$ is $C^\infty$ on $\overline{B_s(y_1)}$ with $\Delta = 4\pi L^{-3}$, so equality holds in (3). If $d_{\mathbb{T}_L^3}(y_1 - w, 0) \le s < L/4$, then $B_{2s}(y_1) \subset y_1 + (-L/2, L/2)^3$, so $G_L(z - w) = |z - w|^{-1} + h_L(z - w)$ on $\overline{B_s(y_1)}$. Then $\int_{\partial B_s(y_1)} h_L(z - w)\,d\sigma_s(z) = h_L(y_1 - w) + \frac{2\pi s^2}{3L^3}$, and by the shell theorem calculation in Lemma 1(1), $\int_{\partial B_s(y_1)} |z - w|^{-1}\,d\sigma_s(z) = \min(|y_1 - w|^{-1}, s^{-1}) = s^{-1} \le |y_1 - w|^{-1}$ (with LHS finite and RHS $+\infty$ if $y_1 = w$). Adding yields (3).
- For (1) and (2): since $\sum_{p \neq 0} |p|^{-2} |\widehat{\sigma_\eta}(p)|^2 \le \eta^{-2} \sum_{p \neq 0} |p|^{-4} < \infty$, the Fourier series of $G_{L,\eta}$ converges absolutely and uniformly on $\mathbb{T}_L^3$, and $G_{L,\eta}(0) > 0$. Because $\eta < L/8$, if $d_{\mathbb{T}_L^3}(z, 0) > 2\eta$ then applying the constant-Laplacian identity twice gives $G_{L,\eta}(z) = G_L(z) + \frac{4\pi\eta^2}{3L^3}$ (equality). If $d_{\mathbb{T}_L^3}(z, 0) \le 2\eta$, then $B_{4\eta}(0) \subset (-L/2, L/2)^3$ and $G_L = g + h_L$ on $B_{4\eta}(0)$, so $G_{L,\eta}(z) = g_\eta(z) + h_L(z) + \frac{4\pi\eta^2}{3L^3}$. Evaluating at $z = 0$ gives $G_{L,\eta}(0) = \eta^{-1} + h_L(0) + \frac{4\pi\eta^2}{3L^3}$. Using $0 \le g_\eta(z) \le g(z)$ (Lemma 1(1)) yields both inequalities in (2). $\square$

### Lemma 3 (Finite-dimensional Gaussian $T_2$ / Boué–Dupuis bound)
Let $d \ge 1$, let $Z \sim \mathcal{N}(0, I_d)$, and let $F : \mathbb{R}^d \to [0, M]$ be bounded and measurable. Then
$$
\log \mathbb{E}\!\left[e^{-F(Z)}\right] \le -\mathbb{E}\!\left[\inf_{w \in \mathbb{R}^d} \left\{F(Z + w) + \frac{1}{2}|w|^2\right\}\right].
$$
*(Note: for continuous $F \ge 0$, $z \mapsto \inf_{w \in \mathbb{R}^d}\{F(z + w) + \frac{1}{2}|w|^2\}$ is upper semicontinuous, hence Borel measurable.)*

*Proof.*
Let $B = (B_t)_{t \in [0,1]}$ be a standard $d$-dimensional Brownian motion on a probability space $(\Omega, \mathcal{F}, P)$ with augmented natural filtration $(\mathcal{F}_t)_{t \in [0,1]}$ of $B$. Set $Z_{\mathrm{p}} := \mathbb{E}_P[e^{-F(B_1)}] \in [e^{-M}, 1]$ and define the probability measure $dQ := Z_{\mathrm{p}}^{-1} e^{-F(B_1)}\,dP$. The martingale $M_t := \mathbb{E}_P[Z_{\mathrm{p}}^{-1} e^{-F(B_1)} \mid \mathcal{F}_t]$ has a continuous modification satisfying $e^{-M} \le M_t \le e^M$ and $M_0 = 1$. By the Brownian martingale representation theorem, $M_t = 1 + \int_0^t H_s \cdot dB_s$ for an $(\mathcal{F}_t)$-progressively measurable process $H$ with $\mathbb{E}_P[\int_0^1 |H_s|^2\,ds] < \infty$. Setting $u_t := H_t / M_t$, we have $\mathbb{E}_P[\int_0^1 |u_t|^2\,dt] \le e^{2M}\mathbb{E}_P[\int_0^1 |H_t|^2\,dt] < \infty$, and since $dQ/dP = M_1 \le e^M$, also $\mathbb{E}_Q[\int_0^1 |u_t|^2\,dt] < \infty$.

By Itô's formula, $\log M_1 = \int_0^1 u_t \cdot dB_t - \frac{1}{2}\int_0^1 |u_t|^2\,dt$. Because $M_t$ is a bounded strictly positive martingale with $M_0 = 1$, Girsanov's theorem implies that $\tilde{B}_t := B_t - \int_0^t u_s\,ds$ is a standard $d$-dimensional Brownian motion under $Q$. Substituting $dB_t = d\tilde{B}_t + u_t\,dt$ gives
$$
\log M_1 = \int_0^1 u_t \cdot d\tilde{B}_t + \frac{1}{2}\int_0^1 |u_t|^2\,dt.
$$
Since $\mathbb{E}_Q[\int_0^1 |u_t|^2\,dt] < \infty$, the stochastic integral $\int_0^1 u_t \cdot d\tilde{B}_t$ has $Q$-expectation $0$. Using $\log M_1 = -F(B_1) - \log Z_{\mathrm{p}}$ and Cauchy–Schwarz in $t$,
$$
-\log Z_{\mathrm{p}} = \mathbb{E}_Q[F(B_1) + \log M_1] = \mathbb{E}_Q\!\left[F\!\left(\tilde{B}_1 + \int_0^1 u_t\,dt\right) + \frac{1}{2}\int_0^1 |u_t|^2\,dt\right] \ge \mathbb{E}_Q\!\left[\inf_{w \in \mathbb{R}^d}\left\{F(\tilde{B}_1 + w) + \frac{1}{2}|w|^2\right\}\right].
$$
Since $\tilde{B}_1 \sim \mathcal{N}(0, I_d)$ under $Q$, negating both sides yields the lemma. $\square$

### Lemma 4 (Neumann Yukawa kernel on a cube)
Let $Q = y_0 + [0, D)^3 \subset \mathbb{R}^3$ ($D > 0$), and let $K_{Q} := (-\Delta_N + D^{-2})^{-1}$ on $L^2(Q)$, where $-\Delta_N$ is the Neumann Laplacian on $Q$ (with form domain $H^1(Q)$). Then $K_Q$ has a symmetric integral kernel $K_Q(x, y) \ge 0$ satisfying
$$
0 \le K_Q(x, y) \le \frac{C_K}{|x - y|} \qquad \text{for all distinct } x, y \in Q,
$$
where $C_K < \infty$ is an absolute constant independent of $D$.

*Proof.*
By translation and scaling ($x = y_0 + D\tilde{x}$, $K_Q(x, y) = D^{-1} K_{[0,1)^3}(\tilde{x}, \tilde{y})$), it suffices to treat $Q_0 = [0, 1)^3$ with $D = 1$. Let $p_t^{\mathbb{R}}(r) := (4\pi t)^{-1/2} e^{-r^2/(4t)}$. The 1D Neumann heat kernel on $[0, 1]$ is given by the method of images:
$$
p_{[0,1]}^N(t; a, b) = \sum_{n \in \mathbb{Z}} \big(p_t^{\mathbb{R}}(a - b - 2n) + p_t^{\mathbb{R}}(a + b - 2n)\big),
$$
which is nonnegative, smooth for $t > 0$, satisfies $(\partial_t - \partial_a^2)p_{[0,1]}^N = 0$, $\partial_a p_{[0,1]}^N|_{a=0,1} = 0$ (as $a \mapsto -a$ and $a \mapsto 2 - a$ permute the summands), and $p_{[0,1]}^N(t; \cdot, \cdot) \to \delta(a-b)$ as $t \downarrow 0$. Hence $p_{Q_0}^N(t; x, y) = \prod_{j=1}^3 p_{[0,1]}^N(t; x_j, y_j)$ is the Neumann heat kernel on $Q_0$. Integrating against $e^{-t}\,dt$ (by Tonelli's theorem) and using $\int_0^\infty e^{-t} (4\pi t)^{-3/2} e^{-r^2/(4t)}\,dt = \frac{e^{-r}}{4\pi r}$ ($r > 0$) yields
$$
K_{Q_0}(x, y) = \sum_{n \in \mathbb{Z}^3} \sum_{\epsilon \in \{\pm 1\}^3} \frac{e^{-|x - r_{n,\epsilon}(y)|}}{4\pi |x - r_{n,\epsilon}(y)|}, \qquad \big(r_{n,\epsilon}(y)\big)_j := 2 n_j + \epsilon_j y_j.
$$
For any $a, b \in [0, 1]$, $n \in \mathbb{Z}$, and $\epsilon \in \{\pm 1\}$:
- If $\epsilon = +1$: $|a - b - 2n| = |a - b|$ for $n = 0$, and $|a - b - 2n| \ge 2|n| - |a - b| \ge 2|n| - 1 \ge |a - b|$ for $|n| \ge 1$.
- If $\epsilon = -1$: for $n = 0$, $a + b \ge |a - b|$; for $n = 1$, $2 - a - b = (1-a) + (1-b) \ge |a - b|$; for $n \le -1$ or $n \ge 2$, $|a + b - 2n| \ge 2 \ge |a - b|$.
- Whenever $|n| \ge 2$: $|a - (2n + \epsilon b)| \ge 2|n| - 2 \ge |n|$.

Thus $|x - r_{n,\epsilon}(y)| \ge |x - y|$ for all $(n, \epsilon)$, and $|x - r_{n,\epsilon}(y)| \ge \|n\|_\infty$ whenever $\|n\|_\infty \ge 2$. Since $|x - y| \le \sqrt{3}$ on $Q_0$,
$$
0 \le K_{Q_0}(x, y) \le \frac{8 \cdot 27}{4\pi |x - y|} + \sum_{\|n\|_\infty \ge 2} \frac{8 e^{-\|n\|_\infty}}{4\pi \|n\|_\infty} \le \frac{C_K}{|x - y|},
$$
with $C_K := \frac{54}{\pi} + \frac{2\sqrt{3}}{\pi}\sum_{\|n\|_\infty \ge 2} \frac{e^{-\|n\|_\infty}}{\|n\|_\infty} < \infty$. Since $K_{Q_0} \in L^2(Q_0 \times Q_0)$ is symmetric and satisfies $\int_{Q_0} K_{Q_0}(x, y)(-\Delta + 1)\varphi(y)\,dy = \varphi(x)$ for all $\varphi \in C^2(\overline{Q_0})$ with $\partial_\nu \varphi = 0$ on $\partial Q_0$ (by Green's identity and the heat-kernel semigroup identity), it is the integral kernel of $(-\Delta_N + 1)^{-1}$. $\square$

### Lemma 5 (Splitting, uniform density bound, and canonical-to-Poisson bounds)
1. *(Thermal equilibrium measure under (H1).)* Suppose $V \in C^2(\mathbb{R}^3)$ satisfies (H1). Then for all $\theta \ge 1$, the unique minimizer $\bar\mu_\theta$ of $\mathcal{E}_\theta$ belongs to $C^2(\mathbb{R}^3)$, satisfies the Euler–Lagrange equation $(g * \bar\mu_\theta)(x) + V(x) + \frac{1}{\theta}\log\bar\mu_\theta(x) = c_\theta$ for all $x \in \mathbb{R}^3$, and obeys
   $$
   c_\theta \le K_V, \qquad \bar\mu_\theta(x) \le \min\!\left(\Lambda_0,\, e^{\theta(K_V - V(x))}\right) \quad \forall x \in \mathbb{R}^3,
   $$
   for finite constants $K_V, \Lambda_0 = \Lambda_0(V) > 0$ independent of $\theta \ge 1$. Consequently,
   $$
   C_V := \sup_{\theta \ge 1} \int_{\mathbb{R}^3} \sup_{y \in B_1(z)} \bar\mu_\theta(y)\,dz < \infty.
   $$
   Moreover, $\mathbb{P}_{N,\beta}$ satisfies the exact splitting formula in Section 1.2, and $\mathcal{F}(X_N', \bar\mu_\theta') \ge -(\frac{1}{2} + \frac{4\pi\Lambda_0}{3}) N$ for all $X_N' \in (\mathbb{R}^3)^N$, with $\mathcal{F}(\cdot, \bar\mu_\theta') \in L^2(\mathrm{Bin}(\bar\mu_\theta'/N, N))$.
2. *(Poisson lower bound.)* For every integer $N \ge 1$, $\mathbb{P}(N \le \mathrm{Pois}(N) \le 2N) \ge e^{-2}$.
3. *(Binomial-to-Poisson Radon–Nikodym bound.)* For any measurable set $B$ with $\mu(B) \le N/2$ ($N \ge 1$), the restriction of $\mathrm{Bin}(\mu/N, N)$ to $B$ is absolutely continuous with respect to $\Pi_\mu|_B$, with Radon–Nikodym derivative bounded pointwise by $3$.

*Proof.*
(1) Fix a smooth compactly supported probability density $\rho_0 \in C_c^\infty(B_1(0))$; for all $\theta \ge 1$, $\mathcal{E}_\theta(\bar\mu_\theta) \le \mathcal{E}_\theta(\rho_0) \le C_0$. Set $\tilde{V}(x) := V(x) - V_{\min} \ge 0$, where $V_{\min} := \inf_{\mathbb{R}^3} V \ge -C_1$. By (H1), $Z_V := \int_{\mathbb{R}^3} e^{-\tilde{V}(x)/2}\,dx < \infty$. Nonnegativity of $\mathrm{KL}(\bar\mu_\theta \mid Z_V^{-1} e^{-\tilde{V}/2})$ gives $\int \bar\mu_\theta \log\bar\mu_\theta \ge -\frac{1}{2}\int \tilde{V}\bar\mu_\theta - \log Z_V$. For $\theta \ge 1$,
$$
\frac{1}{2}\langle \bar\mu_\theta, g\bar\mu_\theta\rangle + \frac{1}{2}\int \tilde{V}\bar\mu_\theta \le \frac{1}{2}\langle \bar\mu_\theta, g\bar\mu_\theta\rangle + \left(1 - \frac{1}{2\theta}\right)\int \tilde{V}\bar\mu_\theta \le \mathcal{E}_\theta(\bar\mu_\theta) - V_{\min} + \frac{(\log Z_V)_+}{\theta} \le C_0',
$$
since $\langle \bar\mu_\theta, g\bar\mu_\theta\rangle \ge 0$. Integrating the Euler–Lagrange equation (which holds because $\bar\mu_\theta > 0$ a.e. minimizes $\mathcal{E}_\theta$) against $\bar\mu_\theta$ yields $c_\theta = \mathcal{E}_\theta(\bar\mu_\theta) + \frac{1}{2}\langle \bar\mu_\theta, g\bar\mu_\theta\rangle \le C_0 + C_0' =: K_V$.

Since $g * \bar\mu_\theta \ge 0$, we immediately obtain $\bar\mu_\theta(x) = e^{\theta(c_\theta - V(x) - (g*\bar\mu_\theta)(x))} \le e^{\theta(K_V - V(x))} \in L^1(\mathbb{R}^3) \cap L^\infty(\mathbb{R}^3)$. By Newtonian potential theory, $g * \bar\mu_\theta \in C^{1,\gamma}_{\mathrm{loc}}(\mathbb{R}^3)$ for every $\gamma \in (0, 1)$, so since $V \in C^2(\mathbb{R}^3)$, $\bar\mu_\theta \in C^{1,\gamma}_{\mathrm{loc}}(\mathbb{R}^3)$, and by Schauder estimates $g * \bar\mu_\theta \in C^{3,\gamma}_{\mathrm{loc}}(\mathbb{R}^3)$, hence $\bar\mu_\theta \in C^2(\mathbb{R}^3)$ and $\Delta(g * \bar\mu_\theta) = -4\pi \bar\mu_\theta$ classically. Since $V(x) \to +\infty$, $\bar\mu_\theta(x) \to 0$ as $|x| \to \infty$, so $\bar\mu_\theta$ attains its global maximum at some $x_* \in \mathbb{R}^3$. Let $K := \{x \in \mathbb{R}^3 : V(x) \le K_V\}$ (compact by (H1)). If $x_* \notin K$, then $\bar\mu_\theta(x_*) < 1$; if $x_* \in K$, then $\Delta(\log\bar\mu_\theta)(x_*) \le 0$, so taking $\Delta$ of the Euler–Lagrange equation at $x_*$ gives $0 \le -4\pi\bar\mu_\theta(x_*) + \Delta V(x_*)$, i.e., $\bar\mu_\theta(x_*) \le \frac{1}{4\pi}\sup_K (\Delta V)_+$. Thus $\bar\mu_\theta \le \Lambda_0 := \max(1, \frac{1}{4\pi}\sup_K (\Delta V)_+)$.

For $C_V$: pick $R_1 \ge 2$ such that $V(y) \ge K_V$ whenever $|y| \ge R_1 - 1$ (possible by (H1)). For $|z| \le R_1$, $\sup_{y \in B_1(z)} \bar\mu_\theta(y) \le \Lambda_0$. For $|z| > R_1$ and $\theta \ge 1$, $\sup_{y \in B_1(z)} e^{\theta(K_V - V(y))} \le e^{K_V - \inf_{B_1(z)} V} \le e^{K_V + C_1 - c_1(|z|/2)^\alpha}$, which is integrable on $\mathbb{R}^3$. Hence $C_V < \infty$.

For the splitting representation: rescaling $\bar\mu_\theta'(x') = \bar\mu_\theta(N^{-1/3} x')$ gives $(g * \bar\mu_\theta')(x') = N^{2/3}(g * \bar\mu_\theta)(N^{-1/3} x')$, so multiplying the Euler–Lagrange equation by $\theta = \beta N^{2/3}$ yields $e^{-\beta N^{2/3} V(N^{-1/3} x')} = e^{-\theta c_\theta} \bar\mu_\theta'(x') e^{\beta (g * \bar\mu_\theta')(x')}$. Substituting into $d\mathbb{P}_{N,\beta}$ and factoring out $e^{-\frac{\beta}{2}\langle \bar\mu_\theta', g\bar\mu_\theta'\rangle}$ gives the stated formula. The lower bound on $\mathcal{F}$ follows from Lemma 1(1) with $\eta = 1$ (see Step 1 of Theorem 1 below), and $\mathcal{F} \in L^2(\mathrm{Bin}(\bar\mu_\theta'/N, N))$ since $\bar\mu_\theta' \in L^1 \cap L^\infty$ implies $g * \bar\mu_\theta' \in L^\infty$ and $\iint g(x-y)^2 \bar\mu_\theta'(x)\bar\mu_\theta'(y)\,dx\,dy < \infty$ (splitting $|x-y| \le 1$ and $|x-y| > 1$).

(2) For any $N \ge 1$ and integer $0 \le k \le \lfloor \sqrt{N} \rfloor$, we have $N + k \le 2N$ and
$$
\frac{N^{N+k}}{(N+k)!} = \frac{N^N}{N!}\prod_{j=1}^k \frac{N}{N+j} = \frac{N^N}{N!}\exp\!\left(-\sum_{j=1}^k \log\!\left(1 + \frac{j}{N}\right)\right) \ge \frac{N^N}{N!} e^{-k(k+1)/(2N)} \ge \frac{N^N}{N!} e^{-1},
$$
since $k(k+1) \le \sqrt{N}(\sqrt{N} + 1) \le 2N$. By Stirling's upper bound $N! \le e \sqrt{N}(N/e)^N$ (valid for all $N \ge 1$), $\frac{e^{-N} N^N}{N!} \ge (e\sqrt{N})^{-1}$. Summing over the $\lfloor \sqrt{N} \rfloor + 1 > \sqrt{N}$ terms gives $\mathbb{P}(N \le \mathrm{Pois}(N) \le 2N) \ge (\lfloor\sqrt{N}\rfloor + 1) e^{-2} N^{-1/2} \ge e^{-2}$.

(3) Write $\lambda := N - \mu(B) \ge N/2$. Conditioned on $N(B) = n \in \{0, \dots, N\}$, both $\mathrm{Bin}(\mu/N, N)|_B$ and $\Pi_\mu|_B$ have the same conditional law $\mathrm{Bin}(\mu|_B/\mu(B), n)$. Hence the Radon–Nikodym derivative at a configuration $X_B$ with $|X_B| = n$ vanishes for $n > N$, and for $0 \le n \le N$ equals
$$
\frac{\binom{N}{n} (\mu(B)/N)^n (1 - \mu(B)/N)^{N-n}}{e^{-\mu(B)} \mu(B)^n / n!} = \frac{\mathbb{P}(\mathrm{Pois}(\lambda) = N - n)}{\mathbb{P}(\mathrm{Pois}(N) = N)} \le \frac{\mathbb{P}(\mathrm{Pois}(\lambda) = \lfloor \lambda \rfloor)}{\mathbb{P}(\mathrm{Pois}(N) = N)}.
$$
(The mode of $\mathrm{Pois}(\lambda)$ is $\lfloor \lambda \rfloor$.) By Stirling's upper bound, $\mathbb{P}(\mathrm{Pois}(N) = N) \ge (e\sqrt{N})^{-1}$. If $\lambda \ge 1$, then $k := \lfloor \lambda \rfloor \ge \lambda/2 \ge 1$, and by Stirling's lower bound $k! \ge \sqrt{2\pi k}(k/e)^k$ together with $\log(\lambda/k) \le \lambda/k - 1$,
$$
\mathbb{P}(\mathrm{Pois}(\lambda) = k) = \frac{e^{-\lambda}\lambda^k}{k!} \le \frac{e^{k-\lambda}(\lambda/k)^k}{\sqrt{2\pi k}} \le \frac{1}{\sqrt{2\pi k}} \le \frac{1}{\sqrt{\pi\lambda}} \le \sqrt{\frac{2}{\pi N}},
$$
so the ratio is at most $e\sqrt{2/\pi} < 3$. If $\lambda < 1$, then since $\lambda \ge N/2$ we have $N = 1$ and $\lambda \in [1/2, 1)$, so $k = 0$ and the ratio is $e^{-\lambda}/e^{-1} = e^{1-\lambda} \le e^{1/2} < 3$. $\square$

---

## 3. Core Technical Ingredient: Single-Cube Cosine–Dirichlet Bound and Proof of Theorem 1

### Lemma 6 (Single-cube cosine–Dirichlet lower bound)
Fix $\Lambda_0 > 0$ and $A \ge 1$, set $\delta_1 := \frac{1}{4}$, $\varepsilon_1 := \frac{1}{1600}$, and $c_0 := \frac{1}{100\sqrt{\max(\Lambda_0, 1)}}$. Let $\beta \in (0, 1]$, let $Q = y_0 + [0, D)^3 \subset \mathbb{R}^3$ be a cube of side $D \in [c_0 \beta^{-1/2}, 2 c_0 \beta^{-1/2}]$, and let $\mu : Q \to [0, \Lambda_0]$ be measurable. Let $\psi$ be a real continuous centered Gaussian random field on $\overline{Q}$ with covariance $\mathbb{E}[\psi(x)\psi(y)] = \beta \Gamma(x - y)$, where $\Gamma$ is continuous, symmetric, and satisfies $|\Gamma(z)| \le |z|^{-1} + A\beta^{1/2}$ for all $z \in Q - Q$ ($z \neq 0$) and $\sigma^2 := \Gamma(0) \beta \le 2 \beta^{3/4}$. Define
$$
M_Q(\psi) := \inf_{h \in H^1(Q)} \left\{\int_Q \mu(x)\big(1 - \cos(\psi(x) + h(x))\big)\,dx + \frac{1}{8\pi\beta}\int_Q |\nabla h(x)|^2\,dx\right\}.
$$
Then there exists a constant $C_5 = C_5(\Lambda_0, A) > 0$ (independent of $\beta$, $D$, $Q$, $\mu$, and $\Gamma$) such that
$$
\mathbb{E}[M_Q(\psi)] \ge \frac{1}{2}\sigma^2 \mu(Q) - C_5\big(\Lambda_Q + \beta^{3/2} \mu(Q)\big),
$$
where $\mu(Q) := \int_Q \mu(x)\,dx$ and $\Lambda_Q := \sup_{x \in Q} \mu(x)$ (with $\Lambda_Q = \operatorname{ess\,sup}_Q \mu$).

*Proof.*
If $\mu(Q) = 0$, then $M_Q(\psi) \ge 0$ and the inequality is trivial; assume $\mu(Q) > 0$ (so $\Lambda_Q > 0$). Also, since $H^1(Q)$ is separable and the functional is continuous on $H^1(Q)$, $M_Q(\psi)$ is measurable in $\psi$. Note that $c_0$ satisfies
$$
\frac{\pi}{12800 c_0^2 \Lambda_0} \ge 1, \qquad \frac{3\pi}{128 c_0^2} \ge 3\Lambda_0 \ge 3\Lambda_Q, \qquad \frac{\pi^2}{2} > 1.
$$
(Check: $\frac{\pi}{12800 c_0^2 \Lambda_0} = \frac{10000\pi}{12800}\frac{\max(\Lambda_0,1)}{\Lambda_0} > 2.45$, and $\frac{3\pi}{128 c_0^2} = \frac{30000\pi}{128}\max(\Lambda_0,1) > 700\Lambda_0$.)

Define the good event $\mathcal{G}_Q := \{\int_Q \mu(x)\psi(x)^2\,dx \le \varepsilon_1 \mu(Q)\}$. Fix any realization of $\psi$ and any $h \in H^1(Q)$, and write
$$
\mathcal{I}(h) := \int_Q \mu(x)\big(1 - \cos(\psi(x) + h(x))\big)\,dx + \frac{1}{8\pi\beta}\int_Q |\nabla h(x)|^2\,dx.
$$
By shifting $h$ by an integer multiple of $2\pi$ (leaving $\mathcal{I}(h)$ unchanged), assume $h_Q := |Q|^{-1}\int_Q h(x)\,dx \in [-\pi, \pi]$, and set $\tilde{h} := h - h_Q$ (mean zero on $Q$). By the Poincaré–Wirtinger inequality on the cube $Q$ of side $D \le 2 c_0 \beta^{-1/2}$ (whose first nonzero Neumann eigenvalue is $\pi^2 / D^2$),
$$
\int_Q |\nabla h|^2 = \int_Q |\nabla \tilde{h}|^2 \ge \frac{\pi^2}{D^2}\int_Q \tilde{h}^2 \ge \frac{\pi^2 \beta}{4 c_0^2}\int_Q \tilde{h}^2.
$$

**Case 1: $\delta_1 \le |h_Q| \le \pi$, on the event $\mathcal{G}_Q$.**
- *Subcase 1a:* $\int_Q \tilde{h}^2 \ge \frac{\delta_1^2}{100}\frac{\mu(Q)}{\Lambda_Q}$. Then
  $$
  \mathcal{I}(h) \ge \frac{1}{8\pi\beta}\int_Q |\nabla h|^2 \ge \frac{\pi}{32 c_0^2}\cdot\frac{\delta_1^2}{100\Lambda_Q}\mu(Q) = \frac{\pi}{51200 c_0^2 \Lambda_Q}\mu(Q) \ge \frac{\pi}{12800 c_0^2 \Lambda_0}\cdot\frac{1}{4}\mu(Q) \ge \frac{1}{4}\mu(Q) \ge \frac{1}{2}\varepsilon_1 \mu(Q) \ge \frac{1}{2}\int_Q \mu\psi^2.
  $$
  *(Check: $32 \cdot 1600 = 51200 = 4 \cdot 12800$, and $\frac{1}{4} \ge \frac{1}{3200} = \frac{1}{2}\varepsilon_1$.)*
- *Subcase 1b:* $\int_Q \tilde{h}^2 < \frac{\delta_1^2}{100}\frac{\mu(Q)}{\Lambda_Q}$. By Markov's inequality,
  $$
  \int_{Q \cap \{|\tilde{h}| > \delta_1/4\}} \mu(x)\,dx \le \Lambda_Q \left|\{x \in Q : |\tilde{h}(x)| > \delta_1/4\}\right| \le \Lambda_Q \frac{16}{\delta_1^2}\int_Q \tilde{h}^2 < \frac{16}{100}\mu(Q),
  $$
  and on $\mathcal{G}_Q$,
  $$
  \int_{Q \cap \{|\psi| > \delta_1/4\}} \mu(x)\,dx \le \frac{16}{\delta_1^2}\int_Q \mu\psi^2 \le \frac{16\varepsilon_1}{\delta_1^2}\mu(Q) \le \frac{16}{100}\mu(Q).
  $$
  Hence the set $E := \{x \in Q : |\psi(x)| \le \delta_1/4 \text{ and } |\tilde{h}(x)| \le \delta_1/4\}$ satisfies $\int_E \mu(x)\,dx \ge \frac{68}{100}\mu(Q)$. On $E$, since $\delta_1 \le |h_Q| \le \pi$ and $\delta_1 = 1/4 < \pi$,
  $$
  \frac{\delta_1}{2} \le |\psi(x) + h(x)| \le \pi + \frac{\delta_1}{2} \le 2\pi - \frac{\delta_1}{2},
  $$
  so $\mathrm{dist}(\psi(x) + h(x), 2\pi\mathbb{Z}) \ge \delta_1/2$. Using $1 - \cos y = 2\sin^2(y/2) \ge \frac{2}{\pi^2}\mathrm{dist}(y, 2\pi\mathbb{Z})^2$ (since $\sin u \ge \frac{2}{\pi} u$ on $[0, \pi/2]$),
  $$
  \mathcal{I}(h) \ge \int_E \mu(x)\cdot\frac{2}{\pi^2}\left(\frac{\delta_1}{2}\right)^2 dx \ge \frac{0.68}{2\pi^2}\delta_1^2 \mu(Q) > \frac{\delta_1^2}{30}\mu(Q) \ge \frac{1}{2}\varepsilon_1\mu(Q) \ge \frac{1}{2}\int_Q \mu\psi^2.
  $$

**Case 2: $|h_Q| < \delta_1 = 1/4$ (for any realization of $\psi$).**
Split $Q$ into $A := \{|\tilde{h}| \le 1\}$ and $A^c := \{|\tilde{h}| > 1\}$.
- On $A$, Taylor's theorem gives $1 - \cos y \ge \frac{1}{2}y^2 - \frac{1}{24}y^4$ for all $y \in \mathbb{R}$. By convexity of $t \mapsto t^4$, $(\psi + h_Q + \tilde{h})^4 \le 8(\psi + h_Q)^4 + 8\tilde{h}^4 \le 64\psi^4 + 64 h_Q^4 + 8\tilde{h}^4$. Since $|\tilde{h}| \le 1$ on $A$,
  $$
  1 - \cos(\psi + h) \ge \frac{1}{2}(\psi + h)^2 - \frac{8}{3}\psi^4 - \frac{8}{3} h_Q^4 - \frac{1}{3}\tilde{h}^2.
  $$
- On $A^c$, $1 - \cos(\psi + h) \ge 0 = \frac{1}{2}(\psi + h)^2 - \frac{1}{2}(\psi + h)^2$. Using $(\psi + h_Q + \tilde{h})^2 \le 4\psi^2 + 4 h_Q^2 + 2\tilde{h}^2$, $|\tilde{h}| > 1$, and $|h_Q| < 1/4$,
  $$
  \frac{1}{2}(\psi + h)^2 \le 2\psi^2 + 2h_Q^2 + \tilde{h}^2 \le 2\psi^2\mathbf{1}_{|\psi|>1/16} + \left(\frac{2}{256} + \frac{2}{16} + 1\right)\tilde{h}^2 \le 2\psi^2\mathbf{1}_{|\psi|>1/16} + 2\tilde{h}^2.
  $$
Combining $A$ and $A^c$ (noting $\frac{1}{3} \le 2$) and using $h_Q^4 \le \delta_1^2 h_Q^2 = \frac{1}{16} h_Q^2$ and $h_Q^2 = (h - \tilde{h})^2 \le \frac{3}{2} h^2 + 3\tilde{h}^2$,
$$
\frac{8}{3}\mu h_Q^4 \le \frac{1}{6}\mu h_Q^2 \le \frac{1}{4}\mu h^2 + \frac{1}{2}\mu \tilde{h}^2.
$$
Expanding $\frac{1}{2}\mu(\psi + h)^2 - \frac{1}{4}\mu h^2 = \frac{1}{2}\mu\psi^2 + \mu\psi h + \frac{1}{4}\mu h^2$ and writing $h = h_Q + \tilde{h}$ yields
$$
\mathcal{I}(h) \ge \frac{1}{2}\int_Q \mu\psi^2 + \underbrace{h_Q\int_Q \mu\psi + \frac{1}{2} h_Q \int_Q \mu\tilde{h} + \frac{1}{4}\mu(Q) h_Q^2}_{(T_1)} + \underbrace{\int_Q \mu\psi\tilde{h} + \frac{1}{32\pi\beta}\int_Q |\nabla\tilde{h}|^2}_{(T_2)} + \frac{3}{32\pi\beta}\int_Q |\nabla\tilde{h}|^2 - \frac{5}{2}\Lambda_Q\int_Q \tilde{h}^2 - \mathcal{R}_Q(\psi),
$$
where $\mathcal{R}_Q(\psi) := \frac{8}{3}\int_Q \mu\psi^4 + 2\int_Q \mu\psi^2\mathbf{1}_{|\psi|>1/16}$.
- For $(T_1)$, completing the square in $h_Q$ and using $(a+b)^2 \le 2a^2 + 2b^2$ and Cauchy–Schwarz $(\int_Q \mu\tilde{h})^2 \le \mu(Q)\int_Q \mu\tilde{h}^2$,
  $$
  (T_1) \ge -\frac{1}{\mu(Q)}\left(\int_Q \mu\psi + \frac{1}{2}\int_Q \mu\tilde{h}\right)^2 \ge -\frac{2}{\mu(Q)}\left(\int_Q \mu\psi\right)^2 - \frac{1}{2}\Lambda_Q\int_Q \tilde{h}^2.
  $$
- Observe that the remaining $\tilde{h}^2$ terms combine to
  $$
  \frac{3}{32\pi\beta}\int_Q |\nabla\tilde{h}|^2 - 3\Lambda_Q\int_Q \tilde{h}^2 \ge \left(\frac{3\pi}{128 c_0^2} - 3\Lambda_Q\right)\int_Q \tilde{h}^2 \ge 0.
  $$
- For $(T_2)$, write $b := \mu\psi \in L^2(Q)$ and $\tilde{b} := b - |Q|^{-1}\int_Q b$ (orthogonal to constants in $L^2(Q)$). Since $\tilde{h}$ has mean zero, $\langle b, \tilde{h}\rangle = \langle \tilde{b}, \tilde{h}\rangle$, and by Poincaré–Wirtinger,
  $$
  \|\nabla\tilde{h}\|_{L^2(Q)}^2 \ge \frac{1}{2}\|\nabla\tilde{h}\|_{L^2(Q)}^2 + \frac{\pi^2}{2 D^2}\|\tilde{h}\|_{L^2(Q)}^2 \ge \frac{1}{2}\langle \tilde{h}, (-\Delta_N + D^{-2})\tilde{h}\rangle.
  $$
  Setting $A_Q := \frac{1}{32\pi\beta}(-\Delta_N + D^{-2}) > 0$ (self-adjoint on $L^2(Q)$ with form domain $H^1(Q)$), completing the square gives
  $$
  (T_2) \ge \langle \tilde{b}, \tilde{h}\rangle + \frac{1}{2}\langle \tilde{h}, A_Q\tilde{h}\rangle \ge -\frac{1}{2}\langle \tilde{b}, A_Q^{-1}\tilde{b}\rangle = -16\pi\beta \langle \tilde{b}, K_Q \tilde{b}\rangle \ge -16\pi\beta \langle b, K_Q b\rangle,
  $$
  where the last inequality uses that constants are eigenvectors of $K_Q = (-\Delta_N + D^{-2})^{-1}$ with eigenvalue $D^2$, so $\langle b, K_Q b\rangle = \langle \tilde{b}, K_Q \tilde{b}\rangle + D^2 |Q| (|Q|^{-1}\int_Q b)^2 \ge \langle \tilde{b}, K_Q \tilde{b}\rangle$.

**Combining Cases 1 and 2 (and $\mathcal{G}_Q^c$, where $M_Q(\psi) \ge 0$).**
In every case, for every $h \in H^1(Q)$,
$$
\mathcal{I}(h) \ge \frac{1}{2}\int_Q \mu\psi^2 - \frac{2}{\mu(Q)}\left(\int_Q \mu\psi\right)^2 - 16\pi\beta \langle \mu\psi, K_Q(\mu\psi)\rangle - \mathcal{R}_Q(\psi) - \frac{1}{2}\mathbf{1}_{\mathcal{G}_Q^c}\int_Q \mu\psi^2.
$$
Taking the infimum over $h \in H^1(Q)$ and then expectation over $\psi$ (noting $\mathbb{E}[\psi(x)^2] = \sigma^2$, $\mathbb{E}[\psi(x)^4] = 3\sigma^4$, and $K_Q(x, y) \in L^2(Q \times Q)$ with $K_Q \ge 0$ so Tonelli/Fubini applies):
1. *Leading term:* $\frac{1}{2}\mathbb{E}[\int_Q \mu\psi^2] = \frac{1}{2}\sigma^2 \mu(Q)$.
2. *Constant-mode term:* Since $|\Gamma(x-y)| \le |x-y|^{-1} + A\beta^{1/2}$ and $D \le 2 c_0 \beta^{-1/2} \le 2\beta^{-1/2}$, for all $x \in Q$ we have $\int_Q |\Gamma(x-y)|\,dy \le \int_{B_{\sqrt{3}D}(x)} |x-y|^{-1}\,dy + A\beta^{1/2} D^3 = 6\pi D^2 + A\beta^{1/2} D^3 \le (6\pi + 2A) D^2$. Thus
   $$
   \frac{2}{\mu(Q)}\mathbb{E}\!\left[\left(\int_Q \mu\psi\right)^2\right] = \frac{2\beta}{\mu(Q)}\iint_{Q\times Q} \mu(x)\mu(y)\Gamma(x-y)\,dx\,dy \le 2\beta \Lambda_Q (6\pi + 2A) D^2 \le 8(6\pi + 2A) c_0^2 \Lambda_Q.
   $$
3. *Neumann Yukawa term:* By Lemma 4, $0 \le K_Q(x, y) \le C_K |x-y|^{-1}$. For $x, y \in Q$, $|\Gamma(x-y)| \le |x-y|^{-1} + A\beta^{1/2} \le (1 + 2\sqrt{3} c_0 A)|x-y|^{-1}$ (since $|x-y| \le \sqrt{3}D \le 2\sqrt{3} c_0 \beta^{-1/2}$). Hence
   $$
   16\pi\beta\,\mathbb{E}[\langle \mu\psi, K_Q(\mu\psi)\rangle] \le 16\pi(1 + 2\sqrt{3}c_0 A) C_K \beta^2 \Lambda_Q^2 \iint_{Q\times Q} \frac{dx\,dy}{|x-y|^2} \le 16\pi(1 + 2\sqrt{3}c_0 A) C_K \beta^2 \Lambda_Q^2 \cdot 4\pi\sqrt{3} D^4 \le C'(A) c_0^4 \Lambda_0 \Lambda_Q,
   $$
   using $\int_{B_{\sqrt{3}D}(x)} |x-y|^{-2}\,dy = 4\pi\sqrt{3} D$, $\beta^2 D^4 \le 16 c_0^4$, and $\Lambda_Q^2 \le \Lambda_0 \Lambda_Q$.
4. *Quartic term:* $\frac{8}{3}\mathbb{E}[\int_Q \mu\psi^4] = 8\sigma^4 \mu(Q) \le 32 \beta^{3/2} \mu(Q)$ (as $\sigma^2 \le 2\beta^{3/4}$).
5. *Gaussian tail term:* For $Z \sim \mathcal{N}(0, \sigma^2)$ with $\sigma^2 \le 2\beta^{3/4}$, Cauchy–Schwarz and $\mathbb{P}(|Z| > 1/16) \le 2 e^{-1/(512\sigma^2)}$ give
   $$
   2\,\mathbb{E}\!\left[\int_Q \mu\psi^2 \mathbf{1}_{|\psi|>1/16}\right] = 2\mu(Q)\,\mathbb{E}[Z^2\mathbf{1}_{|Z|>1/16}] \le 2\sqrt{6}\,\mu(Q)\sigma^2 e^{-1/(1024\sigma^2)} \le C'' \beta^{3/2}\mu(Q),
   $$
   since $\sup_{s > 0} s^{-1} e^{-1/(2048 s)} < \infty$ (applied to $s = \sigma^2 \le 2\beta^{3/4}$: $\sigma^2 e^{-1/(1024\sigma^2)} \le C \sigma^4 \le 4C\beta^{3/2}$).
6. *Bad event $\mathcal{G}_Q^c$:* If $\sigma^2 = 0$ then $\mathbb{P}(\mathcal{G}_Q^c) = 0$. Otherwise, set $t := (4\sigma^2)^{-1}$ so $2t\sigma^2 = 1/2$. By Markov's inequality and Jensen's inequality on the probability measure $\mu(x)\,dx/\mu(Q)$,
   $$
   \mathbb{P}(\mathcal{G}_Q^c) \le e^{-t\varepsilon_1}\,\mathbb{E}\!\left[\exp\!\left(\frac{t}{\mu(Q)}\int_Q \mu\psi^2\right)\right] \le e^{-t\varepsilon_1}\frac{1}{\mu(Q)}\int_Q \mu(x)\,\mathbb{E}[e^{t\psi(x)^2}]\,dx = \frac{e^{-t\varepsilon_1}}{\sqrt{1 - 2t\sigma^2}} = \sqrt{2}\,e^{-\varepsilon_1/(4\sigma^2)}.
   $$
   By Cauchy–Schwarz and Jensen again,
   $$
   \frac{1}{2}\mathbb{E}\!\left[\mathbf{1}_{\mathcal{G}_Q^c}\int_Q \mu\psi^2\right] \le \frac{1}{2}\mu(Q)\sqrt{\mathbb{P}(\mathcal{G}_Q^c)}\sqrt{\frac{1}{\mu(Q)}\int_Q \mu(x)\,\mathbb{E}[\psi(x)^4]\,dx} \le \frac{\sqrt{3}\cdot 2^{1/4}}{2}\mu(Q)\sigma^2 e^{-\varepsilon_1/(8\sigma^2)} \le C''' \beta^{3/2}\mu(Q).
   $$

Collecting items (1)–(6) yields the lemma. $\square$

---

### Proof of Theorem 1

We first state the two-line concavity reduction used in both models. Let $Z(\gamma) := \mathbb{E}_{\mathbb{B}}[e^{-\gamma H}]$ for a reference probability measure $\mathbb{B}$ and a measurable functional $H$ bounded below ($H \ge -C_H$) with $H \in L^2(\mathbb{B})$ and $\mathbb{E}_{\mathbb{B}}[H] \le 0$. Then $f(\gamma) := -\frac{1}{N}\log Z(\gamma)$ is continuous on $[0, \infty)$ with $f(0) = 0$, $C^\infty$ on $(0, \infty)$ with $f'(\gamma) = \frac{1}{N}\mathbb{E}_{P_\gamma}[H]$ ($dP_\gamma = Z(\gamma)^{-1} e^{-\gamma H}\,d\mathbb{B}$) and $f''(\gamma) = -\frac{1}{N}\mathrm{Var}_{P_\gamma}(H) \le 0$ (concave), and by Jensen's inequality $f(\gamma) \le \frac{\gamma}{N}\mathbb{E}_{\mathbb{B}}[H] \le 0$ for all $\gamma \ge 0$. By concavity, $f(2\beta) \le f(\beta) + \beta f'(\beta)$, so
$$
\frac{1}{N}\mathrm{KL}(P_\beta \mid \mathbb{B}) = \frac{1}{N}\mathbb{E}_{P_\beta}[-\beta H - \log Z(\beta)] = f(\beta) - \beta f'(\beta) \le 2 f(\beta) - f(2\beta) \le -f(2\beta) = \frac{1}{N}\log Z(2\beta).
\tag{1}
$$
Thus in both models it suffices to prove $\log Z(\gamma) \le C \gamma^{3/2} N + 2$ for all $\gamma \in (0, \beta_0]$ (and then substitute $\gamma = 2\beta$ for $\beta \in (0, \beta_0/2]$).

#### Part 1: Periodic jellium $\mathbb{Q}_{N,\beta}$

Here $\mathbb{B} = \mathrm{Bin}_{L,N}$, $H = H_L^{\mathrm{jel}} \in L^2(\mathrm{Bin}_{L,N})$ (as $G_L \in L^2(\mathbb{T}_L^3)$), and $\mathbb{E}_{\mathrm{Bin}_{L,N}}[H_L^{\mathrm{jel}}] = \binom{N}{2} L^{-3}\int_{\mathbb{T}_L^3} G_L = 0$. Write $\gamma \in (0, \beta_0]$ for the inverse temperature (where $\beta_0 \in (0, 1)$ is chosen small enough below) and take $c_0 = \frac{1}{100}$ (corresponding to $\Lambda_0 = 1$ in Lemma 6). Assume $L \ge 2 c_0 \beta^{-1/2}$ and set $\gamma = 2\beta \in (0, \beta_0]$, so that $L \ge 2\sqrt{2}\,c_0 \gamma^{-1/2} > 2 c_0 \gamma^{-1/2}$. Set $\eta := \gamma^{1/4}$, and require $\beta_0$ small enough that $\eta < c_0 \beta_0^{-1/2}/8 \le L/8$ (i.e., $\beta_0^{3/4} < c_0/8$).

1. *Particle-number monotonicity.* For any integer $k \ge 0$, let $X_N, Y_k$ be independent with i.i.d. $\mathrm{Unif}(\mathbb{T}_L^3)$ coordinates. Then
   $$
   H_L^{\mathrm{jel}}(X_N, Y_k) = H_L^{\mathrm{jel}}(X_N) + \sum_{a=1}^k \sum_{i=1}^N G_L(x_i - y_a) + \sum_{1 \le a < b \le k} G_L(y_a - y_b).
   $$
   Since $G_L \in L^1(\mathbb{T}_L^3)$ has mean zero, $\mathbb{E}_{Y_k}[H_L^{\mathrm{jel}}(X_N, Y_k) - H_L^{\mathrm{jel}}(X_N)] = 0$, so Jensen's inequality gives $\mathbb{E}_{Y_k}[e^{-\gamma H_L^{\mathrm{jel}}(X_N, Y_k)}] \ge e^{-\gamma H_L^{\mathrm{jel}}(X_N)}$. Averaging over $X_N$ shows $Z_{N+k}^{\mathrm{per}}(\gamma) \ge Z_N^{\mathrm{per}}(\gamma)$ for all $k \ge 0$, where $Z_m^{\mathrm{per}}(\gamma) := \mathbb{E}_{\mathrm{Bin}_{L,m}}[e^{-\gamma H_L^{\mathrm{jel}}(X_m)}]$. By Lemma 5(2),
   $$
   e^{-2} Z_N^{\mathrm{per}}(\gamma) \le \sum_{m=N}^{2N} \mathbb{P}(\mathrm{Pois}(N) = m)\,Z_m^{\mathrm{per}}(\gamma) = \mathbb{E}_{\Pi_1(\mathbb{T}_L^3)}\!\left[\mathbf{1}_{N \le |X| \le 2N}\,e^{-\gamma H_L^{\mathrm{jel}}(X)}\right].
   \tag{2}
   $$

2. *Smearing and Fourier truncation.* For any $m \in [N, 2N]$ and $X_m \in (\mathbb{T}_L^3)^m$, Lemma 2(2) gives (using $m(m-1)/L^3 \le 4m$, as $m \le 2N = 2L^3$):
   $$
   H_L^{\mathrm{jel}}(X_m) \ge \frac{1}{2}\sum_{1 \le i \neq j \le m} G_{L,\eta}(x_i - x_j) - \frac{2\pi\eta^2}{3 L^3} m(m-1) \ge \frac{1}{2}\sum_{i,j=1}^m G_{L,\eta}(x_i - x_j) - \left(\frac{1}{2} G_{L,\eta}(0) + \frac{8\pi\eta^2}{3}\right) m.
   $$
   (Setting $\eta = 1$ with $m = N$ also gives the pointwise lower bound $H_L^{\mathrm{jel}}(X_N) \ge -(\frac{1}{2} + \frac{C_G}{2L} + \frac{4\pi}{3})N$ when $L > 8$, and for $L \le 8$ setting $\eta = L/16$ gives a finite lower bound as well, justifying (1)!)
   For any $K > 0$, let $\mathcal{P}_K := \{p \in \frac{2\pi}{L}\mathbb{Z}^3 : 0 < |p| \le K\}$ and define the truncated kernel $G_{L,\eta}^{(K)}(z) := \frac{1}{L^3}\sum_{p \in \mathcal{P}_K} c_p^2 e^{i p \cdot z}$, where $c_p := \sqrt{4\pi}\,|\widehat{\sigma_\eta}(p)|/|p| \ge 0$. Since each dropped Fourier term is nonnegative,
   $$
   \frac{1}{2}\sum_{i,j=1}^m G_{L,\eta}(x_i - x_j) = \frac{1}{2L^3}\sum_{p \in \frac{2\pi}{L}\mathbb{Z}^3 \setminus \{0\}} c_p^2 \left|\sum_{j=1}^m e^{i p \cdot x_j}\right|^2 \ge \frac{1}{2}\sum_{i,j=1}^m G_{L,\eta}^{(K)}(x_i - x_j).
   $$
   Setting $u := \frac{\gamma}{2} G_{L,\eta}(0) + \frac{8\pi}{3}\gamma\eta^2 > 0$, substituting into (2), and dropping $\mathbf{1}_{N \le |X| \le 2N} \le 1$,
   $$
   e^{-2} Z_N^{\mathrm{per}}(\gamma) \le \mathbb{E}_{\Pi_1(\mathbb{T}_L^3)}\!\left[\exp\!\left(u |X| - \frac{\gamma}{2}\sum_{i,j=1}^{|X|} G_{L,\eta}^{(K)}(x_i - x_j)\right)\right].
   $$

3. *Hubbard–Stratonovich and Gaussian $T_2$.* Partition $\mathcal{P}_K$ into pairs $\{p, -p\}$ (it is finite and symmetric with $0 \notin \mathcal{P}_K$), let $d := |\mathcal{P}_K|$, and parametrize $Z \in \mathbb{R}^d$ by Hermitian-symmetric coordinates $(\xi_p)_{p \in \mathcal{P}_K}$ via $\xi_p = \frac{1}{\sqrt{2}}(a_p + i b_p)$ and $\xi_{-p} = \frac{1}{\sqrt{2}}(a_p - i b_p)$ for one representative $p$ of each pair, so $|Z|^2 = \sum_{p \in \mathcal{P}_K} |\xi_p|^2$ and $\mathbb{E}[\xi_p \overline{\xi_q}] = \delta_{p,q}$ when $Z \sim \mathcal{N}(0, I_d)$. Define the real trigonometric polynomial
   $$
   \psi_Z(x) := \sqrt{\frac{\gamma}{L^3}}\sum_{p \in \mathcal{P}_K} c_p \xi_p e^{i p \cdot x}.
   $$
   Then for any $x_1, \dots, x_m \in \mathbb{T}_L^3$, $\sum_{j=1}^m \psi_Z(x_j)$ is centered real Gaussian with variance $\gamma \sum_{i,j=1}^m G_{L,\eta}^{(K)}(x_i - x_j)$, so $\mathbb{E}_Z[e^{i\sum_j \psi_Z(x_j)}] = e^{-\frac{\gamma}{2}\sum_{i,j} G_{L,\eta}^{(K)}(x_i - x_j)}$. Since $|e^{u|X| + i\sum_j \psi_Z(x_j)}| = e^{u|X|} \in L^1(\Pi_1(\mathbb{T}_L^3))$, Fubini's theorem and the Poisson exponential formula yield
   $$
   \mathbb{E}_{\Pi_1(\mathbb{T}_L^3)}\!\left[e^{u|X| - \frac{\gamma}{2}\sum_{i,j} G_{L,\eta}^{(K)}(x_i - x_j)}\right] = \mathbb{E}_Z\!\left[\exp\!\left(\int_{\mathbb{T}_L^3}\big(e^{u + i\psi_Z(x)} - 1\big)\,dx\right)\right] \le e^{(e^u - 1) N}\,\mathbb{E}_Z\!\left[e^{-F(Z)}\right],
   $$
   where $F(Z) := \int_{\mathbb{T}_L^3}(1 - \cos\psi_Z(x))\,dx \in [0, 2N]$ (using $\mathrm{Re}(e^{u+i\theta}-1) = (e^u - 1) - e^u(1-\cos\theta) \le (e^u-1) - (1-\cos\theta)$ since $e^u \ge 1$).

   For any $w \in \mathbb{R}^d$, define $h_w(x) := \psi_w(x) \in C^\infty(\mathbb{T}_L^3; \mathbb{R})$. By Parseval's identity and $|\widehat{\sigma_\eta}(p)| \le 1$,
   $$
   \int_{\mathbb{T}_L^3} |\nabla h_w(x)|^2\,dx = \gamma \sum_{p \in \mathcal{P}_K} |p|^2 c_p^2 |w_p|^2 = 4\pi\gamma \sum_{p \in \mathcal{P}_K} |\widehat{\sigma_\eta}(p)|^2 |w_p|^2 \le 4\pi\gamma |w|^2,
   $$
   so $\frac{1}{2}|w|^2 \ge \frac{1}{8\pi\gamma}\int_{\mathbb{T}_L^3} |\nabla h_w|^2$. Set $N_Q := \lfloor L / (c_0 \gamma^{-1/2})\rfloor \ge 2$ and $D := L / N_Q \in [c_0 \gamma^{-1/2}, \frac{3}{2} c_0 \gamma^{-1/2}] \subset [c_0 \gamma^{-1/2}, 2 c_0 \gamma^{-1/2}]$ (noting $D \le L/2$, so for all $x, y \in Q$ we have $|x_j - y_j| \le D \le L/2$ and hence $d_{\mathbb{T}_L^3}(x - y, 0) = |x - y|$), and partition $\mathbb{T}_L^3$ into $N_Q^3$ congruent disjoint cubes $Q \in \mathcal{Q}$ of side $D$. Applying Lemma 3 to $F(Z)$ and noting $\psi_{Z+w} = \psi_Z + h_w$,
   $$
   \log \mathbb{E}_Z[e^{-F(Z)}] \le -\sum_{Q \in \mathcal{Q}} \mathbb{E}_Z[M_Q(\psi_Z)],
   $$
   where $M_Q$ is as in Lemma 6 with $\beta$ replaced by $\gamma$ and $\mu \equiv 1$ ($\Lambda_0 = \Lambda_Q = 1$, $\mu(Q) = |Q|$).

4. *Applying Lemma 6 and letting $K \to \infty$.* Set $A_1 := 1 + \frac{C_G}{2c_0} + \frac{\pi}{6 c_0^3}$. Since $L \ge 2 c_0 \gamma^{-1/2}$ and $\eta = \gamma^{1/4} \le 1$, we have $\frac{C_G}{L} \le \frac{C_G}{2c_0}\gamma^{1/2}$ and $\frac{4\pi\eta^2}{3L^3} \le \frac{4\pi\gamma^{1/2}}{3(2c_0)^3\gamma^{-3/2}} = \frac{\pi}{6 c_0^3}\gamma^2 \le \frac{\pi}{6 c_0^3}\gamma^{1/2}$. By Lemma 2(1), $G_{L,\eta}(0) = \gamma^{-1/4} + h_L(0) + \frac{4\pi\gamma^{1/2}}{3L^3} \le \gamma^{-1/4} + (A_1 - 1)\gamma^{1/2}$, so choosing $\beta_0$ small enough ensures $\gamma G_{L,\eta}(0) \le 2\gamma^{3/4}$ and $u \le 1$. For every $K > 0$, $\sigma_K^2 := \gamma G_{L,\eta}^{(K)}(0) \le \gamma G_{L,\eta}(0) \le 2\gamma^{3/4}$, and $\mathbb{E}[\psi_Z(x)\psi_Z(y)] = \gamma G_{L,\eta}^{(K)}(x - y)$. Since $G_{L,\eta}^{(K)} \to G_{L,\eta}$ uniformly on $\mathbb{T}_L^3$ as $K \to \infty$, and by Lemma 2(2) $|G_{L,\eta}(z)| \le |z|^{-1} + (A_1 - 1)\gamma^{1/2}$ for all $z \in Q - Q$ ($z \neq 0$, using $d_{\mathbb{T}_L^3}(z, 0) = |z|$), we pick $K$ large enough that $|G_{L,\eta}^{(K)}(z) - G_{L,\eta}(z)| \le \gamma^{1/2}$ everywhere, ensuring $|G_{L,\eta}^{(K)}(z)| \le |z|^{-1} + A_1 \gamma^{1/2}$ on $Q - Q$. Lemma 6 applied to each $Q \in \mathcal{Q}$ (with $\Lambda_0 = 1$, $A = A_1$, and $\Lambda_Q = 1 = c_0^{-3} \gamma^{3/2} (c_0\gamma^{-1/2})^3 \le c_0^{-3} \gamma^{3/2} |Q|$) yields
   $$
   \sum_{Q \in \mathcal{Q}} \mathbb{E}_Z[M_Q(\psi_Z)] \ge \frac{1}{2}\gamma G_{L,\eta}^{(K)}(0)\,N - C_5(1, A_1)(c_0^{-3} + 1)\gamma^{3/2} N.
   $$
   Letting $K \to \infty$ (so $G_{L,\eta}^{(K)}(0) \to G_{L,\eta}(0)$) and using $e^u - 1 \le u + u^2$ for $u \in [0, 1]$, we obtain
   $$
   \log Z_N^{\mathrm{per}}(\gamma) \le 2 + \left(u + u^2 - \frac{\gamma}{2} G_{L,\eta}(0)\right) N + C_5(1, A_1)(c_0^{-3} + 1)\gamma^{3/2} N \le C_1' \gamma^{3/2} N + 2,
   $$
   since $u - \frac{\gamma}{2} G_{L,\eta}(0) = \frac{8\pi}{3}\gamma^{3/2}$ and $u^2 = (\frac{\gamma}{2} G_{L,\eta}(0) + \frac{8\pi}{3}\gamma^{3/2})^2 \le (\gamma^{3/4} + \frac{8\pi}{3}\gamma^{3/2})^2 \le C \gamma^{3/2}$. Setting $\gamma = 2\beta$ and applying (1) completes Part 1 (with $C_1 = 2^{3/2} C_1'$).

#### Part 2: Confined Coulomb gas $\mathbb{P}_{N,\beta}$

Fix $N \ge 1$ and $\beta \in (0, \beta_0/2]$ with $\theta = \beta N^{2/3} \ge 1$, and write $\mu := \bar\mu_\theta'$ (so $0 \le \mu \le \Lambda_0$ and $\int_{\mathbb{R}^3} \mu = N$ by Lemma 5(1)). Hold $\mu$ fixed and consider $\gamma \in (0, \beta_0]$ (we will set $\gamma = 2\beta$). Set $\eta := \gamma^{1/4}$, $\kappa_0 := \gamma^{1/2}$, and $c_0 := \frac{1}{100\sqrt{\max(\Lambda_0, 1)}}$, $D := c_0 \gamma^{-1/2}$.

1. *Compact truncation and particle-number monotonicity.* For any integer $k_S \ge 1$, set $S := k_S D$, $Q_S := [-S, S)^3$, $\mu_S := \mu \mathbf{1}_{Q_S}$, and $N_S := \int_{Q_S} \mu_S$. Take $k_S$ large enough that $N_S \ge \frac{2}{3} N$. By Lemma 1(1) with $\eta = 1$, for every $m \ge 1$ and $X_m \in (\mathbb{R}^3)^m$,
   $$
   \mathcal{F}(X_m, \rho) \ge \frac{1}{2}\langle \mathcal{C}_{X_m,\eta'}, g\mathcal{C}_{X_m,\eta'}\rangle - \left(\frac{1}{2\eta'} + \frac{4\pi\|\rho\|_\infty (\eta')^2}{3}\right) m \ge -\left(\frac{1}{2\eta'} + \frac{4\pi\|\rho\|_\infty (\eta')^2}{3}\right) m
   \tag{3}
   $$
   for every $\eta' > 0$ and every nonnegative $\rho \in L^1 \cap L^\infty$ (here $\mathcal{C}_{X_m,\eta'} := (\sum_{i=1}^m \delta_{x_i} - \rho) * \sigma_{\eta'}$: particle–particle gives $\frac{1}{2}\sum_{i\neq j} g(x_i-x_j) \ge \frac{1}{2}\sum_{i,j} g_{\eta'}(x_i-x_j) - \frac{m}{2\eta'}$; background–background gives $\frac{1}{2}\langle \rho, g\rho\rangle \ge \frac{1}{2}\langle \rho, g_{\eta'}\rho\rangle$; and particle–background satisfies $0 \le (g*\rho)(x_i) - (g_{\eta'}*\rho)(x_i) = \int w_{\eta'}(x_i-y)\rho(y)\,dy \le \frac{4\pi\|\rho\|_\infty (\eta')^2}{3}$!).
   In particular, with $\eta' = 1$ and $\rho = \frac{N}{N_S}\mu_S$ ($\|\rho\|_\infty \le \frac{3}{2}\Lambda_0$), $e^{-\gamma\mathcal{F}(X_N, \frac{N}{N_S}\mu_S)}$ is uniformly bounded in $S$ and $X_N$. As $S \to \infty$, $\frac{\mu_S}{N_S} \to \frac{\mu}{N}$ in $L^1(\mathbb{R}^3)$, $g * \mu_S \to g * \mu$ uniformly on $\mathbb{R}^3$ (splitting $|x-y| \le 1$ and $|x-y| > 1$), and $\langle \mu_S, g\mu_S\rangle \uparrow \langle \mu, g\mu\rangle$ by monotone convergence. Hence by the dominated convergence theorem,
   $$
   Z_N^{\mathrm{conf}}(\gamma) = \lim_{S \to \infty} Z_{N,S}(\gamma), \qquad Z_{m,S}(\gamma) := \mathbb{E}_{\mathrm{Bin}(\mu_S/N_S, m)}\!\left[e^{-\gamma \mathcal{F}(X_m, \frac{m}{N_S}\mu_S)}\right].
   $$
   For any $k \ge 1$, let $X_N \sim \mathrm{Bin}(\mu_S/N_S, N)$ and $Y_k \sim (\mu_S/N_S)^{\otimes k}$ be independent. Expanding $\mathcal{F}(X_N \cup Y_k, \frac{N+k}{N_S}\mu_S) - \mathcal{F}(X_N, \frac{N}{N_S}\mu_S)$ (using $\mathbb{E}_{y_a}[\delta_{y_a} - \frac{1}{N_S}\mu_S] = 0$ and noting $g * \mu_S \in L^\infty$), every cross term has zero $Y_k$-expectation and the diagonal term equals $-\frac{k}{2N_S^2}\langle \mu_S, g\mu_S\rangle \le 0$. By Jensen's inequality,
   $$
   \mathbb{E}_{Y_k}\!\left[e^{-\gamma \mathcal{F}(X_N \cup Y_k, \frac{N+k}{N_S}\mu_S)}\right] \ge e^{-\gamma \mathcal{F}(X_N, \frac{N}{N_S}\mu_S) + \frac{\gamma k}{2N_S^2}\langle \mu_S, g\mu_S\rangle} \ge e^{-\gamma \mathcal{F}(X_N, \frac{N}{N_S}\mu_S)},
   $$
   so $Z_{N+k, S}(\gamma) \ge Z_{N, S}(\gamma)$ for all $k \ge 0$. Since $N_S \uparrow N$, Lemma 5(2) gives $\mathbb{P}(N \le \mathrm{Pois}(N_S) \le 2N) \ge \frac{1}{2} e^{-2}$ for all sufficiently large $S$ (yielding an additive constant $2 + \log 2$, where $\log 2 \le (\log 2)\beta^{3/2} N$ since $\theta = \beta N^{2/3} \ge 1$). Thus for large $S$,
   $$
   \frac{1}{2} e^{-2} Z_{N,S}(\gamma) \le \sum_{m=N}^{2N} \mathbb{P}(\mathrm{Pois}(N_S) = m)\,Z_{m,S}(\gamma) = \mathbb{E}_{\Pi_{\mu_S}(Q_S)}\!\left[\mathbf{1}_{N \le |X| \le 2N}\,e^{-\gamma \mathcal{F}(X, \frac{|X|}{N_S}\mu_S)}\right].
   $$

2. *Smearing, Yukawa domination, Fourier cutoff, and periodization.* For $m \in [N, 2N]$, $\frac{m}{N_S} \le 3$, so $\|\frac{m}{N_S}\mu_S\|_\infty \le 3\Lambda_0$. Applying (3) with $\eta' = \eta = \gamma^{1/4}$, setting $u := \frac{\gamma}{2\eta} + 4\pi\Lambda_0 \gamma\eta^2$, and dropping $\mathbf{1}_{N \le |X| \le 2N} \le 1$,
   $$
   \frac{1}{2} e^{-2} Z_{N,S}(\gamma) \le \mathbb{E}_{\Pi_{\mu_S}(Q_S)}\!\left[\exp\!\left(u|X| - \frac{\gamma}{2}\langle \mathcal{C}_{X,\eta}, g\mathcal{C}_{X,\eta}\rangle\right)\right],
   $$
   where $\mathcal{C}_X := \sum_{j=1}^{|X|} \delta_{x_j} - \frac{|X|}{N_S}\mu_S$ and $\mathcal{C}_{X,\eta} := \mathcal{C}_X * \sigma_\eta$. By Plancherel in $\dot{H}^{-1}(\mathbb{R}^3)$ (justified because $\mathcal{C}_X$ is compactly supported and $\int_{\mathbb{R}^3} |p|^{-2}|\widehat{\sigma_\eta}(p)|^2\,dp < \infty$) and Lemma 1(3), for any $K > 0$,
   $$
   \langle \mathcal{C}_{X,\eta}, g\mathcal{C}_{X,\eta}\rangle = \int_{\mathbb{R}^3} \frac{4\pi|\widehat{\sigma_\eta}(p)|^2}{|p|^2}|\widehat{\mathcal{C}_X}(p)|^2\,\frac{dp}{(2\pi)^3} \ge \int_{|p| \le K} \frac{4\pi|\widehat{\sigma_\eta}(p)|^2}{|p|^2 + \kappa_0^2}|\widehat{\mathcal{C}_X}(p)|^2\,\frac{dp}{(2\pi)^3} =: \langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K)}\mathcal{C}_X\rangle.
   $$
   For any $M > 4S$, let $\mathcal{P}_{K,M} := \{p \in \frac{2\pi}{M}\mathbb{Z}^3 : |p| \le K\}$ and define the Riemann-sum kernel
   $$
   G_{\kappa_0,\eta}^{(K,M)}(z) := \frac{1}{M^3}\sum_{p \in \mathcal{P}_{K,M}} c_p^2 e^{i p \cdot z}, \qquad c_p := \sqrt{\frac{4\pi}{|p|^2 + \kappa_0^2}}\,|\widehat{\sigma_\eta}(p)| \ge 0.
   $$
   Because $\kappa_0 > 0$, the integrand is continuous and bounded on $\{|p| \le K\}$, so for every fixed $X$ (and $m = |X|$), $\langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K,M)}\mathcal{C}_X\rangle \to \langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K)}\mathcal{C}_X\rangle$ as $M \to \infty$. Since $0 \le e^{-\frac{\gamma}{2}\langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K,M)}\mathcal{C}_X\rangle} \le 1$ and $e^{u|X|} \in L^1(\Pi_{\mu_S}(Q_S))$, dominated convergence yields
   $$
   \mathbb{E}_{\Pi_{\mu_S}(Q_S)}\!\left[e^{u|X| - \frac{\gamma}{2}\langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K)}\mathcal{C}_X\rangle}\right] = \lim_{M \to \infty} \mathbb{E}_{\Pi_{\mu_S}(Q_S)}\!\left[e^{u|X| - \frac{\gamma}{2}\langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K,M)}\mathcal{C}_X\rangle}\right].
   $$

3. *Hubbard–Stratonovich, global-shift cancellation, and Gaussian $T_2$.* For fixed $K, M$, let $d := |\mathcal{P}_{K,M}|$ and define $\psi_Z(x) := \sqrt{\frac{\gamma}{M^3}}\sum_{p \in \mathcal{P}_{K,M}} c_p \xi_p e^{i p \cdot x}$ for $Z \sim \mathcal{N}(0, I_d)$ (with $\xi_0 \in \mathbb{R}$ standard normal and conjugate pairs $\xi_{\pm p} = \frac{1}{\sqrt{2}}(a_p \pm i b_p)$ for $p \neq 0$, so $|Z|^2 = \sum_{p \in \mathcal{P}_{K,M}} |\xi_p|^2$). For any $X \in Q_S^m$, $\langle \psi_Z, \mathcal{C}_X\rangle = \sum_{j=1}^m (\psi_Z(x_j) - a_S(\psi_Z))$, where $a_S(f) := N_S^{-1}\int_{Q_S} f(y)\mu_S(y)\,dy \in \mathbb{R}$ is a scalar independent of $X$ and $m$. It is centered Gaussian with variance $\gamma \langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K,M)}\mathcal{C}_X\rangle$. By Fubini and the Poisson exponential formula,
   $$
   \mathbb{E}_{\Pi_{\mu_S}(Q_S)}\!\left[e^{u|X| - \frac{\gamma}{2}\langle \mathcal{C}_X, G_{\kappa_0,\eta}^{(K,M)}\mathcal{C}_X\rangle}\right] = \mathbb{E}_Z\!\left[\exp\!\left(\int_{Q_S} \mu_S(x)\big(e^{u + i(\psi_Z(x) - a_S(\psi_Z))} - 1\big)\,dx\right)\right] \le e^{(e^u - 1) N_S}\,\mathbb{E}_Z[e^{-F(Z)}],
   $$
   where $F(Z) := \int_{Q_S} \mu_S(x)\big(1 - \cos(\psi_Z(x) - a_S(\psi_Z))\big)\,dx \in [0, 2 N_S]$.

   Let $\mathcal{Q}_S$ be the exact partition of $Q_S = [-k_S D, k_S D)^3$ into $(2 k_S)^3$ disjoint cubes of side $D = c_0 \gamma^{-1/2}$. For any $w \in \mathbb{R}^d$, set $h_w := \psi_w \in C^\infty(\mathbb{T}_M^3; \mathbb{R})$. By Parseval on $\mathbb{T}_M^3$, since $\frac{|p|^2}{|p|^2 + \kappa_0^2} \le 1$ and $|\widehat{\sigma_\eta}(p)| \le 1$,
   $$
   \int_{\mathbb{T}_M^3} |\nabla h_w|^2 = \gamma \sum_{p \in \mathcal{P}_{K,M}} \frac{4\pi |p|^2 |\widehat{\sigma_\eta}(p)|^2}{|p|^2 + \kappa_0^2}|w_p|^2 \le 4\pi\gamma |w|^2,
   $$
   so $\frac{1}{2}|w|^2 \ge \sum_{Q \in \mathcal{Q}_S} \frac{1}{8\pi\gamma}\int_Q |\nabla h_w|^2$. Crucially, setting $h_Q^{\mathrm{new}}(x) := h_w(x) - a_S(\psi_Z + h_w) \in H^1(Q)$ shifts $h_w$ by a **constant** (leaving $\nabla h_Q^{\mathrm{new}} = \nabla h_w$ unchanged!), so
   $$
   F(Z + w) + \frac{1}{2}|w|^2 \ge \sum_{Q \in \mathcal{Q}_S}\left\{\int_Q \mu_S(x)\big(1 - \cos(\psi_Z(x) + h_Q^{\mathrm{new}}(x))\big)\,dx + \frac{1}{8\pi\gamma}\int_Q |\nabla h_Q^{\mathrm{new}}|^2\right\} \ge \sum_{Q \in \mathcal{Q}_S} M_Q(\psi_Z).
   $$
   Applying Lemma 3 yields $\log \mathbb{E}_Z[e^{-F(Z)}] \le -\sum_{Q \in \mathcal{Q}_S} \mathbb{E}_Z[M_Q(\psi_Z)]$.

4. *Single-cube bound and limits $M \to \infty$, $K \to \infty$, $S \to \infty$.* For fixed $S, K$, as $M \to \infty$, $G_{\kappa_0,\eta}^{(K,M)}(z) \to G_{\kappa_0,\eta}^{(K)}(z)$ uniformly on $Q_S - Q_S$. Since $G_{\kappa_0,\eta}^{(K)}(z) \to G_{\kappa_0,\eta}(z)$ uniformly on $\mathbb{R}^3$ as $K \to \infty$ (as $\widehat{G_{\kappa_0,\eta}} \in L^1(\mathbb{R}^3)$) and $0 \le G_{\kappa_0,\eta}(z) \le |z|^{-1}$ (Lemma 1(3)), for sufficiently large $K$ and then sufficiently large $M$ we have $|G_{\kappa_0,\eta}^{(K,M)}(z)| \le |z|^{-1} + \gamma^{1/2}$ on $Q_S - Q_S$ and $\gamma G_{\kappa_0,\eta}^{(K,M)}(0) \le 2\gamma^{3/4}$ (for $\beta_0 \le 1$, since $\gamma G_{\kappa_0,\eta}(0) \le \gamma/\eta = \gamma^{3/4}$). Applying Lemma 6 (with $A = 1$) to each $Q \in \mathcal{Q}_S$ (with $\beta$ replaced by $\gamma$ and $\mu$ replaced by $\mu_S$),
   $$
   \sum_{Q \in \mathcal{Q}_S} \mathbb{E}_Z[M_Q(\psi_Z)] \ge \frac{1}{2}\gamma G_{\kappa_0,\eta}^{(K,M)}(0)\,N_S - C_5(\Lambda_0, 1)\sum_{Q \in \mathcal{Q}_S}\big(\Lambda_Q + \gamma^{3/2}\mu_S(Q)\big).
   $$
   Now bound $\sum_{Q \in \mathcal{Q}_S} \Lambda_Q$ using Lemma 5(1): each rescaled cube $N^{-1/3} Q$ has volume $D^3/N = c_0^3 \gamma^{-3/2} N^{-1}$ and diameter $\sqrt{3} D N^{-1/3} = \sqrt{3} c_0 (\gamma N^{2/3})^{-1/2} \le 1$ (since $\gamma N^{2/3} \ge \theta = \beta N^{2/3} \ge 1$ and $c_0 \le 1/100$). Hence for every $z \in N^{-1/3} Q$, $\Lambda_Q = \sup_{y \in N^{-1/3} Q} \bar\mu_\theta(y) \le \sup_{y \in B_1(z)} \bar\mu_\theta(y)$. Averaging over $z \in N^{-1/3} Q$ and summing over disjoint $Q \in \mathcal{Q}_S$ gives (noting that $z \mapsto \sup_{y \in B_1(z)} \bar\mu_\theta(y)$ is lower semicontinuous, hence Borel measurable)
   $$
   \sum_{Q \in \mathcal{Q}_S} \Lambda_Q \le c_0^{-3} \gamma^{3/2} N \int_{\mathbb{R}^3} \sup_{y \in B_1(z)} \bar\mu_\theta(y)\,dz \le c_0^{-3} C_V \gamma^{3/2} N.
   $$
   Also $\sum_{Q \in \mathcal{Q}_S} \mu_S(Q) = N_S \le N$. Taking $M \to \infty$, then $K \to \infty$ (so $G_{\kappa_0,\eta}^{(K,M)}(0) \to G_{\kappa_0,\eta}(0)$), choosing $\beta_0$ small enough that $u \le 1$, and using $e^u - 1 \le u + u^2$ and $g_\eta(0) - G_{\kappa_0,\eta}(0) \le \kappa_0 = \gamma^{1/2}$ (Lemma 1(3)):
   $$
   \left(e^u - 1 - \frac{\gamma}{2} G_{\kappa_0,\eta}(0)\right) N_S \le \left(\frac{\gamma}{2}(g_\eta(0) - G_{\kappa_0,\eta}(0)) + 4\pi\Lambda_0\gamma^{3/2} + u^2\right) N_S \le C(\Lambda_0) \gamma^{3/2} N.
   $$
   Letting $S \to \infty$ yields $\log Z_N^{\mathrm{conf}}(\gamma) \le 2 + \log 2 + C'(\Lambda_0, C_V)\gamma^{3/2} N$. Since $\gamma = 2\beta$ and $\beta^{3/2} N = \theta^{3/2} \ge 1$, the constant $\log 2$ is absorbed into $(\log 2)\beta^{3/2} N$, giving Theorem 1(2) via (1). $\square$

---

## 4. Proof of Theorem 2 (Quantitative Total Variation Poisson Limit)

We use two standard, 1-line properties of relative entropy:
- **Data processing:** If $P \ll Q$ and $B$ is a measurable set, then $\mathrm{KL}(P|_B \mid Q|_B) \le \mathrm{KL}(P \mid Q)$ (by conditional Jensen applied to $t \mapsto t\log t$).
- **Superadditivity on product reference measures:** If $B = \bigsqcup_{j=1}^k C_j$ is a finite disjoint union of Borel sets and $\Pi_\mu|_B = \bigotimes_{j=1}^k \Pi_\mu|_{C_j}$, then for any $P$ with $\mathrm{KL}(P|_B \mid \Pi_\mu|_B) < \infty$, writing $f := dP|_B/d\Pi_\mu|_B$ and $f_j := dP|_{C_j}/d\Pi_\mu|_{C_j}$,
  $$
  \mathrm{KL}(P|_B \mid \Pi_\mu|_B) - \sum_{j=1}^k \mathrm{KL}(P|_{C_j} \mid \Pi_\mu|_{C_j}) = \mathbb{E}_{P|_B}\!\left[\log\frac{f}{\prod_{j=1}^k f_j}\right] = \mathrm{KL}\!\left(P|_B \,\middle|\, \bigotimes_{j=1}^k P|_{C_j}\right) \ge 0.
  $$

### Proof of Theorem 2(1) (Periodic jellium)
Assume $\beta \in (0, \beta_0/2]$, $L \ge 2 c_0 \beta^{-1/2}$ ($N = L^3 \in \mathbb{N}$), and $R \in (0, L/4]$. Put $q := \lfloor L/R \rfloor \ge 4$. Since $L/R \ge 4$, we have $q \ge \frac{4}{5}(L/R)$, so $q^3 \ge \frac{64}{125}(L/R)^3 > \frac{1}{2}(L/R)^3$. Set $M_0 := \lfloor q^3 / 2 \rfloor \ge \frac{1}{4}(L/R)^3 - 1 \ge \frac{1}{8} N / R^3$ (as $(L/R)^3 \ge 64$). Pick $M_0$ distinct cubes $C_1, \dots, C_{M_0}$ from the grid of $q^3$ pairwise disjoint translates of $Q_R$ inside $\mathbb{T}_L^3$, and set $B := \bigsqcup_{j=1}^{M_0} C_j$. Then $|B| = M_0 R^3 \le \frac{1}{2} q^3 R^3 \le \frac{1}{2} L^3 = \frac{1}{2} N$.

By Lemma 5(3), data processing, and Theorem 1(1),
$$
\mathrm{KL}\!\left(\mathbb{Q}_{N,\beta}|_B \,\middle|\, \Pi_1|_B\right) \le \mathrm{KL}\!\left(\mathbb{Q}_{N,\beta}|_B \,\middle|\, \mathrm{Bin}_{L,N}|_B\right) + \log 3 \le \mathrm{KL}\!\left(\mathbb{Q}_{N,\beta} \,\middle|\, \mathrm{Bin}_{L,N}\right) + \log 3 \le C_1 \beta^{3/2} N + 2 + \log 3.
$$
By translation invariance of $\mathbb{Q}_{N,\beta}$ and $\Pi_1$ on $\mathbb{T}_L^3$ and superadditivity of KL, for every $x \in \mathbb{T}_L^3$,
$$
M_0\,\mathrm{KL}\!\left(\mathbb{Q}_{N,\beta}|_{Q_R(x)} \,\middle|\, \Pi_1|_{Q_R(x)}\right) = \sum_{j=1}^{M_0} \mathrm{KL}\!\left(\mathbb{Q}_{N,\beta}|_{C_j} \,\middle|\, \Pi_1|_{C_j}\right) \le C_1 \beta^{3/2} N + 2 + \log 3.
$$
Dividing by $M_0 \ge \frac{1}{8} N / R^3$ and noting $N^{-1} = L^{-3} \le (2 c_0)^{-3} \beta^{3/2}$ yields
$$
\mathrm{KL}\!\left(\mathbb{Q}_{N,\beta}|_{Q_R(x)} \,\middle|\, \Pi_1|_{Q_R(x)}\right) \le 8\left(C_1 + (2 + \log 3)(2c_0)^{-3}\right)(\beta^{1/2} R)^3 =: C_3 (\beta^{1/2} R)^3.
$$
Pinsker's inequality $d_{\mathrm{TV}}(P, Q) \le \sqrt{\frac{1}{2}\mathrm{KL}(P \mid Q)}$ gives the TV bound.

### Proof of Theorem 2(2) (Confined Coulomb gas)
Let $Q_L = x_0 + [-L/2, L/2)^3$ satisfy (H2) and let $R \in (0, L/4]$. For each shift $a \in [0, R)^3$, let $\mathcal{J}_a := \{j \in \mathbb{Z}^3 : x_{a,j} \in Q_{L-R}\}$, where $x_{a,j} := x_0 - \frac{L-R}{2}(1,1,1) + a + R j$ and $Q_{L-R} := x_0 + [-\frac{L-R}{2}, \frac{L-R}{2})^3$. Then:
1. For every $j \in \mathcal{J}_a$, $Q_R(x_{a,j}) \subset Q_L$;
2. For fixed $a$, the half-open cubes $\{Q_R(x_{a,j})\}_{j \in \mathcal{J}_a}$ are pairwise disjoint, so their union $B_a := \bigsqcup_{j \in \mathcal{J}_a} Q_R(x_{a,j}) \subset Q_L$ satisfies $\bar\mu_\theta'(B_a) \le \bar\mu_\theta'(Q_L) \le N/2$;
3. As $a$ ranges over $[0, R)^3$ and $j$ ranges over $\mathcal{J}_a$, $x_{a,j}$ bijects onto $Q_{L-R}$ with unit Jacobian.

By superadditivity, Lemma 5(3), data processing, and Theorem 1(2), for every $a \in [0, R)^3$,
$$
\sum_{j \in \mathcal{J}_a} \mathrm{KL}\!\left(\mathbb{P}_{N,\beta}|_{Q_R(x_{a,j})} \,\middle|\, \Pi_{\bar\mu_\theta'}|_{Q_R(x_{a,j})}\right) \le \mathrm{KL}\!\left(\mathbb{P}_{N,\beta}|_{B_a} \,\middle|\, \Pi_{\bar\mu_\theta'}|_{B_a}\right) \le C_2 \beta^{3/2} N + 2 + \log 3.
$$
Integrating over $a \in [0, R)^3$ (by Tonelli's theorem) and changing variables $x = x_{a,j}$ gives
$$
\int_{Q_{L-R}} \mathrm{KL}\!\left(\mathbb{P}_{N,\beta}|_{Q_R(x)} \,\middle|\, \Pi_{\bar\mu_\theta'}|_{Q_R(x)}\right) dx \le R^3\big(C_2 \beta^{3/2} N + 2 + \log 3\big).
$$
Since $R \le L/4$, $|Q_{L-R}| = (L - R)^3 \ge \frac{27}{64} |Q_L| \ge \frac{27}{64} c_2 N$. Using $N^{-1} \le \beta^{3/2}$ (since $\theta^{3/2} = \beta^{3/2} N \ge 1$), dividing by $|Q_{L-R}|$ yields the KL bound with $C_4 := \frac{64}{27 c_2}(C_2 + 2 + \log 3)$. By Pinsker's inequality and Jensen's inequality (for $t \mapsto \sqrt{t}$),
$$
\frac{1}{|Q_{L-R}|}\int_{Q_{L-R}} d_{\mathrm{TV}}\!\left(\mathbb{P}_{N,\beta}|_{Q_R(x)},\, \Pi_{\bar\mu_\theta'}|_{Q_R(x)}\right) dx \le \frac{1}{|Q_{L-R}|}\int_{Q_{L-R}} \sqrt{\frac{1}{2}\mathrm{KL}\!\left(\mathbb{P}_{N,\beta}|_{Q_R(x)} \,\middle|\, \Pi_{\bar\mu_\theta'}|_{Q_R(x)}\right)}\,dx \le \sqrt{\frac{C_4}{2}}\,(\beta^{1/2} R)^{3/2}.
$$
Finally, for the comparison with homogeneous Poisson: for any $a \ge 0$ and $b > 0$, $a\log(a/b) - a + b \le (a - b)^2/b$ (using $\log(1 + u) \le u$). Hence
$$
\mathrm{KL}\!\left(\Pi_{\bar\mu_\theta'}|_{Q_R(x)} \,\middle|\, \Pi_{\bar\mu_\theta'(x)}|_{Q_R(x)}\right) = \int_{Q_R(x)} \left(\bar\mu_\theta'(y)\log\frac{\bar\mu_\theta'(y)}{\bar\mu_\theta'(x)} - \bar\mu_\theta'(y) + \bar\mu_\theta'(x)\right) dy \le \frac{(C')^2}{m_0} \int_{Q_R(x)} |y - x|^2 N^{-2/3}\,dy = \frac{(C')^2}{4 m_0} R^5 N^{-2/3}
$$
(since $\int_{Q_R} |z|^2\,dz = \frac{1}{4} R^5$). For counts, by symmetry of $Q_R(x)$ the linear term $\nabla\bar\mu_\theta'(x)\cdot(y - x)$ integrates to $0$, so $|\mu_R(x) - \bar\mu_\theta'(x) R^3| \le \frac{1}{2} C'' N^{-2/3} \int_{Q_R} |z|^2\,dz = \frac{C''}{8} R^5 N^{-2/3}$, giving $\mathrm{KL}(\mathrm{Pois}(\mu_R(x)) \mid \mathrm{Pois}(\bar\mu_\theta'(x) R^3)) \le \frac{(\mu_R(x) - \bar\mu_\theta'(x) R^3)^2}{\bar\mu_\theta'(x) R^3} \le \frac{(C'')^2}{64 m_0} R^7 N^{-4/3}$. $\square$

---

## 5. Exponential Moments, Variance Asymptotics, and Proof of Theorem 3

### Lemma 7 (Moments from KL divergence and an exponential moment)
Let $P$ be a probability measure on $[0, \infty)$, let $Q = \mathrm{Pois}(\lambda)$ with $\lambda \ge 1$, and suppose $\mathbb{E}_P[e^X] \le e^{C_0 \lambda}$ for some $C_0 \ge 1$. Set $Z := (X - \lambda)/\sqrt{\lambda}$, $A_0 := 2 C_0 \ge 2$, and $c_3 := \frac{1}{4(1 + A_0)}$. Let $\varepsilon \ge \mathrm{KL}(P \mid Q)$. Then:
1. For every $\varepsilon \ge 0$,
   $$
   \mathbb{E}_P[Z^2] \le \frac{1}{c_3}\big(\varepsilon + \log 5\big) + \frac{8}{\lambda} e^{-\lambda/2}.
   $$
2. If $\varepsilon \in (0, 1)$, then
   $$
   \left|\mathbb{E}_P[Z]\right| \le \varepsilon^{1/8} + \sqrt{2}\,\varepsilon^{3/8} + \frac{\varepsilon^{1/8}}{c_3}\big(\varepsilon + 4 e^{-c_3 \varepsilon^{-1/4}}\big) + \frac{8\varepsilon^{1/8}}{\lambda} e^{-\lambda/2},
   $$
   $$
   \left|\mathbb{E}_P[Z^2] - 1\right| \le 2\varepsilon^{1/8} + \varepsilon^{1/4} + \frac{1}{c_3}\big(\varepsilon + 4 e^{-c_3 \varepsilon^{-1/4}}\big) + \frac{8}{\lambda} e^{-\lambda/2}.
   $$

*Proof.*
First establish the Poisson Chernoff bound on $Y \sim \mathrm{Pois}(\lambda)$. For $u \in [0, A_0]$, choosing $\alpha = \log(1 + u)$ gives $\mathbb{P}(Y \ge (1 + u)\lambda) \le \exp(-\lambda((1+u)\log(1+u) - u))$. Since $\frac{d^2}{du^2}[(1+u)\log(1+u) - u] = (1+u)^{-1} \ge (1+A_0)^{-1}$ on $[0, A_0]$, we have $(1+u)\log(1+u) - u \ge \frac{u^2}{2(1+A_0)}$. For $u \in [0, 1)$, choosing $\alpha = -\log(1-u)$ gives $\mathbb{P}(Y \le (1-u)\lambda) \le \exp(-\lambda((1-u)\log(1-u) + u)) \le e^{-\lambda u^2/2}$ (since $(1-u)^{-1} \ge 1$), and for $u \ge 1$ the event $Y \le (1-u)\lambda$ is either $\{Y = 0\}$ (probability $e^{-\lambda} \le e^{-\lambda/2}$) or empty. Putting $c_2 := \frac{1}{2(1+A_0)} = 2 c_3$, we obtain for all $t \in [0, A_0\sqrt{\lambda}]$:
$$
\mathbb{P}(|Y - \lambda| \ge t\sqrt{\lambda}) \le 2 e^{-c_2 t^2}.
$$
Hence for any $M \ge 0$, setting $f_M(x) := c_3 z^2 \mathbf{1}_{M < |z| \le A_0\sqrt{\lambda}}$ ($z = (x - \lambda)/\sqrt{\lambda}$),
$$
\mathbb{E}_Q[e^{f_M}] = 1 + \int_0^\infty e^s\,\mathbb{P}_Q(f_M > s)\,ds \le 1 + \int_0^{c_3 M^2} e^s \cdot 2 e^{-2 c_3 M^2}\,ds + \int_{c_3 M^2}^\infty e^s \cdot 2 e^{-2 s}\,ds \le 1 + 4 e^{-c_3 M^2}.
$$
Since $f_M$ is bounded ($0 \le f_M \le c_3 A_0^2 \lambda$), the Donsker–Varadhan variational inequality $\mathbb{E}_P[f_M] \le \mathrm{KL}(P \mid Q) + \log \mathbb{E}_Q[e^{f_M}]$ (immediate from nonnegativity of $\mathrm{KL}(P \mid Q_{f_M})$ where $dQ_{f_M} = \mathbb{E}_Q[e^{f_M}]^{-1} e^{f_M}\,dQ$) yields
$$
\mathbb{E}_P\!\left[Z^2 \mathbf{1}_{M < |Z| \le A_0\sqrt{\lambda}}\right] \le \frac{1}{c_3}\!\left(\varepsilon + \log(1 + 4 e^{-c_3 M^2})\right) \le \frac{1}{c_3}\!\left(\varepsilon + 4 e^{-c_3 M^2}\right).
\tag{4}
$$
For the extreme tail $\{|Z| > A_0\sqrt{\lambda}\}$: since $X \ge 0$ and $A_0 \ge 2$, $X \ge (1 - A_0)\lambda$ holds automatically, so $\{|Z| > A_0\sqrt{\lambda}\} = \{X > (A_0 + 1)\lambda\}$. Using $x^2 \le 8 e^{x/2}$ for all $x \ge 0$ and $A_0/2 = C_0$,
$$
\mathbb{E}_P\!\left[Z^2 \mathbf{1}_{|Z| > A_0\sqrt{\lambda}}\right] \le \frac{1}{\lambda}\mathbb{E}_P\!\left[X^2 \mathbf{1}_{X > (A_0+1)\lambda}\right] \le \frac{8}{\lambda} e^{-\frac{A_0+1}{2}\lambda}\,\mathbb{E}_P[e^X] \le \frac{8}{\lambda} e^{-\frac{A_0+1}{2}\lambda + C_0\lambda} = \frac{8}{\lambda} e^{-\lambda/2}.
\tag{5}
$$
Setting $M = 0$ in (4) (retaining $\log(1 + 4) = \log 5$) and adding (5) gives part (1).

For part (2), set $M := \varepsilon^{-1/8}$ and note $d_{\mathrm{TV}}(P, Q) \le \sqrt{\varepsilon/2} \le \sqrt{\varepsilon}$ by Pinsker's inequality. Note also that $\mathbb{E}_Q[Z] = 0$, $\mathbb{E}_Q[Z^2] = 1$, and $\mathbb{E}_Q[Z^4] = 3 + \lambda^{-1} \le 4$ (as $\lambda \ge 1$). By Cauchy–Schwarz and Markov,
$$
\mathbb{E}_Q[Z^2 \mathbf{1}_{|Z| > M}] \le \sqrt{\mathbb{E}_Q[Z^4]}\sqrt{\mathbb{P}_Q(|Z| > M)} \le \frac{2}{M} = 2\varepsilon^{1/8}, \qquad |\mathbb{E}_Q[Z\mathbf{1}_{|Z|\le M}]| = |\mathbb{E}_Q[Z\mathbf{1}_{|Z|>M}]| \le \frac{\mathbb{E}_Q[Z^2]}{M} = \varepsilon^{1/8}.
$$
Since $0 \le Z^2 \mathbf{1}_{|Z|\le M} \le M^2 = \varepsilon^{-1/4}$ and $-M \le Z \mathbf{1}_{|Z|\le M} \le M = \varepsilon^{-1/8}$, the TV bound yields
$$
\left|\mathbb{E}_P[Z^2 \mathbf{1}_{|Z|\le M}] - \mathbb{E}_Q[Z^2 \mathbf{1}_{|Z|\le M}]\right| \le M^2 d_{\mathrm{TV}}(P, Q) \le \varepsilon^{1/4}, \qquad \left|\mathbb{E}_P[Z\mathbf{1}_{|Z|\le M}] - \mathbb{E}_Q[Z\mathbf{1}_{|Z|\le M}]\right| \le 2 M d_{\mathrm{TV}}(P, Q) \le \sqrt{2}\,\varepsilon^{3/8}.
$$
Combining with (4) and (5) (and $\mathbb{E}_P[|Z|\mathbf{1}_{|Z|>M}] \le M^{-1}\mathbb{E}_P[Z^2\mathbf{1}_{|Z|>M}]$) yields both inequalities in (2). $\square$

### Lemma 8 (Self-contained exponential moment bound for periodic jellium $\mathbb{Q}_{N,\beta}$)
There exist absolute constants $C_0 \ge 1$ and $\lambda_0 \ge 16$ such that for all $\beta \in (0, 1]$, all $L \ge 4\lambda_0 \beta^{-1/2}$ with $N = L^3 \in \mathbb{N}$, all $z \in \mathbb{T}_L^3$, and all $r \in [1, \frac{1}{12}\beta^{-1/2}]$,
$$
\mathbb{E}_{\mathbb{Q}_{N,\beta}}\!\left[e^{N(B_r(z))}\right] \le e^{C_0 r^3}.
$$
In particular, since $Q_R(x) \subset B_R(x)$, we have $\mathbb{E}_{\mathbb{Q}_{N,\beta}}[e^{N(Q_R(x))}] \le e^{C_0 R^3}$ for all $R \in [1, \frac{1}{12}\beta^{-1/2}]$.

*Proof.*
This adapts Thoma's isotropic averaging iteration [Tho24, Theorem 1] and [Tho25, Theorem 2] directly to the periodic torus $\mathbb{T}_L^3$ using Lemma 2(3).

**Step 1 (Single-scale overcrowding step).** Fix $\lambda := 16$, $z \in \mathbb{T}_L^3$, and $0 < r < \tilde{R} := \lambda r < L/4$. Set $s := \tilde{R} - 2r = (\lambda - 2)r \ge \frac{\lambda}{2} r$, and let $\nu$ be the uniform probability measure on the ball $B_s(0) \subset \mathbb{R}^3$. Note that $\nu$ is a convex combination of spherical measures $\sigma_\rho$ with $\rho \in [0, s]$ and $s < L/4$. Hence by Lemma 2(3), for every $x_1, w \in \mathbb{T}_L^3$,
$$
(G_L * \nu)(x_1 - w) \le G_L(x_1 - w) + \frac{2\pi s^2}{3 L^3}.
$$
Moreover, for any $x_i, x_j \in B_r(z)$ (so $|x_i - x_j| \le 2r$ and $2s + 2r < 2\tilde{R} < L/2$, hence $G_L = g + h_L$ on $B_{2s}(x_i - x_j)$): applying the constant-Laplacian identity to $h_L$ gives $(h_L * \nu * \nu)(x_i - x_j) = h_L(x_i - x_j) + \frac{4\pi}{3L^3}\int |y|^2\,d\nu(y) \le h_L(x_i - x_j) + \frac{4\pi s^2}{3L^3}$. Meanwhile, since $\nu = \int_0^s \frac{3\rho^2}{s^3}\sigma_\rho\,d\rho$ and $(g * \sigma_\rho)(y) = \min(|y|^{-1}, \rho^{-1}) \le \rho^{-1}$ for all $y \in \mathbb{R}^3$ (by Newton's shell theorem), we have $(g * \nu)(y) \le \int_0^s \frac{3\rho}{s^3}\,d\rho = \frac{3}{2s}$ everywhere, hence $(g * \nu * \nu)(x_i - x_j) \le \frac{3}{2s} \le \frac{3}{\lambda r} = \frac{3}{16r}$. Since $g(x_i - x_j) \ge \frac{1}{2r}$, we get $g(x_i - x_j) - (g * \nu * \nu)(x_i - x_j) \ge \frac{5}{16r} > \frac{1}{4r}$, and therefore
$$
(G_L * \nu * \nu)(x_i - x_j) - G_L(x_i - x_j) \le -\frac{1}{4r} + \frac{4\pi s^2}{3 L^3}.
$$

For index sets $\mathcal{N} \subset \mathcal{M} \subset \{1, \dots, N\}$ with $|\mathcal{N}| = n$, $|\mathcal{M}| = m$, define the averaging operator $(\mathcal{A}_{\mathcal{N}} F)(X_N) := \int_{B_s(0)^n} F(X_N + \mathbf{1}_{\mathcal{N}} y)\prod_{i\in\mathcal{N}} \nu(dy_i)$, and let $E_{\mathcal{N},\mathcal{M}} := \{\{i : x_i \in B_r(z)\} = \mathcal{N},\ \{i : x_i \in B_{\tilde{R}}(z)\} = \mathcal{M}\}$. On $E_{\mathcal{N},\mathcal{M}}$, summing the two bounds above over all pairs (using $n(N - n) + n(n-1) = n(N-1) < n L^3$ and $s \le \tilde{R}$) gives
$$
(\mathcal{A}_{\mathcal{N}} H_L^{\mathrm{jel}})(X_N) - H_L^{\mathrm{jel}}(X_N) \le -\frac{1}{4r}\binom{n}{2} + \frac{2\pi}{3}\tilde{R}^2 n.
$$
By Jensen's inequality, $e^{-\beta H_L^{\mathrm{jel}}(X_N)} \le e^{-\frac{\beta}{4r}\binom{n}{2} + \frac{2\pi}{3}\beta\tilde{R}^2 n} (\mathcal{A}_{\mathcal{N}} e^{-\beta H_L^{\mathrm{jel}}})(X_N)$ on $E_{\mathcal{N},\mathcal{M}}$. Multiplying by $\mathbf{1}_{E_{\mathcal{N},\mathcal{M}}}$, integrating over $(\mathbb{T}_L^3)^N$, and using symmetry of $\mathcal{A}_{\mathcal{N}}$ (as $\nu$ is even),
$$
\mathbb{Q}_{N,\beta}(E_{\mathcal{N},\mathcal{M}}) \le e^{-\frac{\beta}{4r}\binom{n}{2} + \frac{2\pi}{3}\beta\tilde{R}^2 n}\,\mathbb{E}_{\mathbb{Q}_{N,\beta}}\!\left[(\mathcal{A}_{\mathcal{N}} \mathbf{1}_{E_{\mathcal{N},\mathcal{M}}})(Y_N)\right].
$$
For $i \in \mathcal{N}$, if $y_i \notin B_{\tilde{R}}(z)$ and $|w_i| \le s = \tilde{R} - 2r$, then $|y_i + w_i - z| \ge 2r > r$, so $\int \mathbf{1}_{B_r(z)}(y_i + w_i)\nu(dw_i) = 0$; if $y_i \in B_{\tilde{R}}(z)$, this integral is at most $|B_r|/|B_s| = (r/s)^3 \le (2/\lambda)^3$. For $i \notin \mathcal{N}$, $y_i$ is unchanged, so $y_i \in B_{\tilde{R}}(z)$ iff $i \in \mathcal{M} \setminus \mathcal{N}$. Therefore $(\mathcal{A}_{\mathcal{N}}\mathbf{1}_{E_{\mathcal{N},\mathcal{M}}})(Y_N) \le (2/\lambda)^{3n} \mathbf{1}_{\{\{i : y_i \in B_{\tilde{R}}(z)\} = \mathcal{M}\}}(Y_N)$ pointwise!

Summing over all $\binom{N}{m}\binom{m}{n}$ choices of $(\mathcal{N}, \mathcal{M})$ yields
$$
\mathbb{P}(N(B_r(z)) = n,\ N(B_{\tilde{R}}(z)) = m) \le e^{-\frac{\beta}{4r}\binom{n}{2} + \frac{2\pi}{3}\beta\tilde{R}^2 n}\binom{m}{n}\left(\frac{2}{\lambda}\right)^{3n}\mathbb{P}(N(B_{\tilde{R}}(z)) = m).
$$
Let $Q \ge 2$ be any integer. For $Q \le n \le m \le \lambda^3 Q$, using $\binom{m}{n} \le (em/n)^n \le (e\lambda^3)^n$, we have $\binom{m}{n}(2/\lambda)^{3n} \le (8e)^n$. Also $\binom{n}{2} \ge \frac{1}{4} n^2$ for $n \ge 2$, so setting $C_{\mathrm{e}} := \frac{2\pi}{3} + \log(8e)$,
$$
\mathbb{P}(N(B_r(z)) \ge Q,\ N(B_{\tilde{R}}(z)) < \lambda^3 Q) \le \sum_{n=Q}^{\lambda^3 Q} e^{-\frac{\beta}{16r} n^2 + C_{\mathrm{e}}(1 + \beta\lambda^2 r^2) n}.
$$
Whenever $Q$ satisfies $\frac{\beta Q}{32 r} \ge C_{\mathrm{e}}(1 + \beta\lambda^2 r^2)$ and $\frac{\beta Q}{32 r} \ge \log 2$, every term satisfies $-\frac{\beta}{16r} n^2 + C_{\mathrm{e}}(1+\beta\lambda^2 r^2) n \le -\frac{\beta}{32r} n^2 \le -\frac{\beta}{32r} Q^2 - (\log 2)(n - Q)$, so summing yields
$$
\mathbb{P}(N(B_r(z)) \ge Q) \le \mathbb{P}(N(B_{\tilde{R}}(z)) \ge \lambda^3 Q) + 2 e^{-\frac{\beta}{32r} Q^2}.
\tag{6}
$$

**Step 2 (Iteration from $R_0 := \beta^{-1/2}$).** Set $\lambda_0 := \lambda = 16$, $R_0 := \beta^{-1/2}$, and $C_{\mathrm{ov}} := \max((5\lambda)^3, 64 C_{\mathrm{e}} \lambda^2, 32\log 2)$ (noting $1 + \lambda^2 \le 2\lambda^2$). Let $Q \ge C_{\mathrm{ov}} R_0^3$ be an integer, and define $r_k := \lambda^k R_0$, $Q_k := \lambda^{3k} Q$ for $k = 0, 1, \dots, k_{\max}$, where $k_{\max}$ is the first integer with $r_{k_{\max}} \ge L/(4\lambda)$ (note $k_{\max} \ge 1$ since $L \ge 4\lambda R_0$). For $k = k_{\max}$, $Q_{k_{\max}} = (Q/R_0^3) r_{k_{\max}}^3 \ge (5\lambda)^3 (L/(4\lambda))^3 = (5/4)^3 L^3 > N$, so $\mathbb{P}(N(B_{r_{k_{\max}}}(z)) \ge Q_{k_{\max}}) = 0$. For every $0 \le k < k_{\max}$, we have $\lambda r_k < L/4$ and (using $\beta R_0^2 = 1$):
$$
\frac{\beta Q_k}{32 r_k} = \frac{\lambda^{2k} Q}{32 R_0^3} \ge \frac{C_{\mathrm{ov}}}{32}\lambda^{2k} \ge \max\!\big(C_{\mathrm{e}}(1 + \lambda^{2k+2}),\, \log 2\big) = \max\!\big(C_{\mathrm{e}}(1 + \beta\lambda^2 r_k^2),\, \log 2\big).
$$
Iterating (6) for $k = 0, \dots, k_{\max} - 1$ gives
$$
\mathbb{P}(N(B_{R_0}(z)) \ge Q) \le 2\sum_{k=0}^{k_{\max}-1} \exp\!\left(-\frac{\lambda^{5k} Q^2}{32 R_0^3}\right) \le 4 \exp\!\left(-\frac{Q^2}{32 R_0^3}\right)
\tag{7}
$$
(since $\lambda^{5k} \ge 2^k$ and $Q^2/(32 R_0^3) \ge \log 2$, so $\frac{\lambda^{5k} - 1}{32 R_0^3} Q^2 \ge k \log 2$).

**Step 3 (Descent to $r \in [1, \frac{1}{12} R_0]$).** Let $\rho_k(y_1, \dots, y_k)$ be the $k$-point correlation function of $\mathbb{Q}_{N,\beta}$, normalized so $\int_{B^k} \rho_k = k!\,\mathbb{E}[\binom{N(B)}{k}]$, and write $\rho_k(y_1, \dots, y_k) = \rho_{k-1}(y_2, \dots, y_k)\tilde\rho_1(y_1)$, where $\tilde\rho_1(y_1)$ is proportional to $\int_{(\mathbb{T}_L^3)^{N-k}} e^{-\beta H_L^{\mathrm{jel}}(y_1, y_2, \dots, y_k, x_{k+1}, \dots, x_N)}\,dx_{k+1}\cdots dx_N$. For any $y_1 \in \mathbb{T}_L^3$ and $s \in (0, R_0/2]$ (note $R_0/2 < L/4$), Lemma 2(3) summed over the $N - 1 < L^3$ other particles yields
$$
\sum_{j=2}^N G_L(y_1 - x_j) \ge \int_{\partial B_s(y_1)} \sum_{j=2}^N G_L(w - x_j)\,d\sigma_s(w) - \frac{2\pi}{3} s^2.
$$
Multiplying by $-\beta$, exponentiating, applying Jensen to $\sigma_s$, and integrating over $x_{k+1}, \dots, x_N$ (Tonelli) gives $\tilde\rho_1(y_1) \le e^{\frac{2\pi}{3}\beta s^2} \int_{\partial B_s(y_1)} \tilde\rho_1(w)\,d\sigma_s(w)$. Multiplying by $4\pi s^2\,ds$ and integrating over $s \in (0, R_0/2]$ yields
$$
\tilde\rho_1(y_1) \le \frac{e^{\pi/6}}{|B_{R_0/2}|}\int_{B_{R_0/2}(y_1)} \tilde\rho_1(w)\,dw
$$
(using $\frac{2\pi}{3}\beta(R_0/2)^2 = \frac{\pi}{6}$). Iterating over the $k$ variables $y_1, \dots, y_k \in B_r(z)$ (where $r \le \frac{1}{12} R_0 < \frac{1}{2} R_0$, so $B_{R_0/2}(y_j) \subset B_{R_0}(z)$) yields
$$
\rho_k(y_1, \dots, y_k) \le \left(\frac{8 e^{\pi/6}}{|B_{R_0}|}\right)^k \int_{B_{R_0}(z)^k} \rho_k(w_1, \dots, w_k)\,dw_1\cdots dw_k.
$$
Integrating over $B_r(z)^k$ and dividing by $k!$ gives $\mathbb{E}[\binom{N(B_r(z))}{k}] \le (8 e^{\pi/6}(r/R_0)^3)^k \mathbb{E}[\binom{N(B_{R_0}(z))}{k}]$. Using $e^n = \sum_{k=0}^\infty (e - 1)^k \binom{n}{k}$,
$$
\mathbb{E}[e^{N(B_r(z))}] \le \mathbb{E}[e^{m_r N(B_{R_0}(z))}], \qquad m_r := \log\!\left(1 + 8(e-1)e^{\pi/6}\left(\frac{r}{R_0}\right)^3\right) \le C_3' \left(\frac{r}{R_0}\right)^3,
$$
where $C_3' := 8(e-1)e^{\pi/6} < 24$. Since $r \le R_0/12$, we have $m_r \le 24 / 12^3 < 1$, so $e^{m_r} - 1 \le 2 m_r$. Let $C_{\mathrm{ov}}' := \max(C_{\mathrm{ov}}, 64 C_3')$. By summation by parts and (7) (noting for $Q \ge C_{\mathrm{ov}}' R_0^3$ that $m_r Q - Q^2/(32 R_0^3) \le -Q/(64 R_0^3)$, and $1 - e^{-1/(64 R_0^3)} \ge 1/(128 R_0^3)$ since $R_0 \ge 1$):
\begin{align*}
\mathbb{E}[e^{m_r N(B_{R_0}(z))}] &= 1 + (e^{m_r} - 1)\sum_{Q=1}^\infty e^{m_r(Q-1)}\mathbb{P}(N(B_{R_0}(z)) \ge Q) \\
&\le e^{m_r C_{\mathrm{ov}}' R_0^3} + 8 m_r \sum_{Q=\lceil C_{\mathrm{ov}}' R_0^3\rceil}^\infty e^{-Q/(64 R_0^3)} \\
&\le e^{C_3' C_{\mathrm{ov}}' r^3} + 8 m_r \cdot 128 R_0^3 \le e^{C_3' C_{\mathrm{ov}}' r^3} + 1024 C_3' r^3 \le e^{(C_3' C_{\mathrm{ov}}' + 1024 C_3') r^3},
\end{align*}
using $e^A + B \le e^{A+B}$ for all $A, B \ge 0$ (and $1 - e^{-t} \ge t/2$ for $t = 1/(64 R_0^3) \in (0, 1/64]$). Taking $C_0 := \max(1, C_3' C_{\mathrm{ov}}' + 1024 C_3')$ concludes the proof. $\square$

### Proof of Theorem 3
1. *(Periodic jellium.)* Along $\beta \to 0$ with $1 \ll R \ll \beta^{-1/2} \ll L$, eventually $\beta \in (0, \beta_0/2]$, $L \ge 4\lambda_0 \beta^{-1/2}$, and $R \in [1, \min(\frac{1}{12}\beta^{-1/2}, L/4)]$. By Theorem 2(1) and data processing under the map $X \mapsto N(Q_R(x))$, letting $P := \mathrm{Law}(N(Q_R(x)))$ and $Q := \mathrm{Pois}(R^3)$, we have $\mathrm{KL}(P \mid Q) \le \varepsilon := C_3(\beta^{1/2} R)^3 \to 0$ and $d_{\mathrm{TV}}(P, Q) \le \sqrt{\varepsilon/2} \to 0$. Since $R^3 \to \infty$, $(Y - R^3)/R^{3/2} \xrightarrow{d} \mathcal{N}(0, 1)$ for $Y \sim \mathrm{Pois}(R^3)$ (by the CLT for sums of i.i.d. $\mathrm{Pois}(1)$ variables, or directly from the characteristic function), hence $(N(Q_R(x)) - R^3)/R^{3/2} \xrightarrow{d} \mathcal{N}(0, 1)$ as well (since TV convergence implies convergence in distribution). By Lemma 8, $\mathbb{E}_P[e^{N(Q_R(x))}] \le e^{C_0 R^3}$, and $\mathbb{E}_P[N(Q_R(x))] = R^3$ by translation invariance. Applying Lemma 7(2) with $\lambda = R^3 \to \infty$ and $\varepsilon \to 0$ gives $\mathrm{Var}[N(Q_R(x))]/R^3 = \mathbb{E}_P[Z^2] \to 1$.

2. *(Confined Coulomb gas.)* Along $N \to \infty$, $\beta \to 0$ with $1 \ll R \ll \beta^{-1/2} \ll N^{1/3}$ (so $\theta = \beta N^{2/3} \to \infty$), eventually $\beta \in (0, \beta_0/2]$, $\theta > 2$, and $R \in [1, L/4]$ (note $R \ll N^{1/3} \le c_2^{-1/3} L$). For every $x \in Q_{L-R}$, we have $Q_R(x) \subset Q_L \cap B_R(x)$, so $\lambda(x) := \mu_R(x) = \int_{Q_R(x)} \bar\mu_\theta' \in [m_0 R^3, \Lambda_0 R^3]$, and by (H3) and Thoma's MGF bound [Tho25, Theorem 2 (`t.mgf`)] (with $\gamma = 1$, radius $r = R$, and noting that the proof of [Tho25, Theorem 2] invokes Proposition `p.kpt.comp` with $r < \beta^{-1/2}/3$ and $4s \le r \le N^{1/3}/200$, both satisfied under $4R \le \beta^{-1/2} \le N^{1/3}/200$, which holds eventually since $R \ll \beta^{-1/2} \ll N^{1/3}$), there exists $C_0' = C_0'(M_0) \ge 1$ such that
   $$
   \mathbb{E}_{\mathbb{P}_{N,\beta}}\!\left[e^{N(Q_R(x))}\right] \le \mathbb{E}_{\mathbb{P}_{N,\beta}}\!\left[e^{N(B_R(x))}\right] \le e^{C_0' R^3} \le e^{C_0 \lambda(x)} \qquad \forall x \in Q_{L-R},
   $$
   where $C_0 := \max(1, C_0' / m_0)$. (Note: in [Tho25], $\theta_* = \inf_N \beta_N N^{2/3} > 2$ holds along the tail of the sequence, and Theorem 2 gives a constant uniform in $N, R, \beta \in (0, 1]$ and bounded $\mathcal{M}_x \le M_0$.)

   Set $\varepsilon(x) := \mathrm{KL}(\mathrm{Law}(N(Q_R(x))) \mid \mathrm{Pois}(\mu_R(x))) \le \mathrm{KL}(\mathbb{P}_{N,\beta}|_{Q_R(x)} \mid \Pi_{\bar\mu_\theta'}|_{Q_R(x)})$, and let $\bar\varepsilon := C_4(\beta^{1/2} R)^3 \to 0$. By Theorem 2(2), $|Q_{L-R}|^{-1}\int_{Q_{L-R}} \varepsilon(x)\,dx \le \bar\varepsilon$. Define $G := \{x \in Q_{L-R} : \varepsilon(x) \le \sqrt{\bar\varepsilon}\}$. By Markov's inequality, $|G^c|/|Q_{L-R}| \le \sqrt{\bar\varepsilon} \to 0$.
   - On $G$, we have $d_{\mathrm{TV}}(N(Q_R(x)), \mathrm{Pois}(\mu_R(x))) \le \sqrt{\varepsilon(x)/2} \le \bar\varepsilon^{1/4} \to 0$, and since $\lambda(x) \ge m_0 R^3 \to \infty$, Lemma 7(2) (with $\varepsilon = \sqrt{\bar\varepsilon}$ once $\sqrt{\bar\varepsilon} < 1$) gives both $\sup_{x \in G} |\mathbb{E}[Z_x]| \to 0$ and $\sup_{x \in G} |\mathbb{E}[Z_x^2] - 1| \to 0$, where $Z_x := (N(Q_R(x)) - \mu_R(x))/\sqrt{\mu_R(x)}$. Hence $\sup_{x \in G} |\mathrm{Var}[N(Q_R(x))]/\mu_R(x) - 1| = \sup_{x \in G} |\mathbb{E}[Z_x^2] - (\mathbb{E}[Z_x])^2 - 1| \to 0$. Moreover, for $Y_\lambda \sim \mathrm{Pois}(\lambda)$, the Berry–Esseen theorem (writing $Y_\lambda$ as a sum of $\lfloor\lambda\rfloor$ i.i.d. $\mathrm{Pois}(1)$ variables plus an independent $\mathrm{Pois}(\lambda - \lfloor\lambda\rfloor)$ variable, or directly via the characteristic function) yields $\sup_{t \in \mathbb{R}} |\mathbb{P}((Y_\lambda - \lambda)/\sqrt{\lambda} \le t) - \Phi(t)| \le C_{\mathrm{BE}} \lambda^{-1/2}$; combining with $d_{\mathrm{TV}} \le \bar\varepsilon^{1/4}$ gives $\sup_{x \in G}\sup_{t \in \mathbb{R}} |\mathbb{P}(Z_x \le t) - \Phi(t)| \le \bar\varepsilon^{1/4} + C_{\mathrm{BE}}(m_0 R^3)^{-1/2} \to 0$. (Without (H3), for any fixed $M > 0$ and $a_x = \mathbb{E}[Z_x]$, $\mathrm{Var}[N(Q_R(x))]/\mu_R(x) \ge \mathbb{E}_{\mathrm{Pois}(\mu_R(x))}[\min((Z - a_x)^2, M^2)] - M^2 \bar\varepsilon^{1/4}$, whose $\liminf$ is at least $\mathbb{E}[\min(\mathcal{N}(0,1)^2, M^2)]$ uniformly in $a_x \in \mathbb{R}$ by unimodality of the standard normal density; letting $M \to \infty$ gives $\liminf \inf_{x \in G} \mathrm{Var}[N(Q_R(x))]/\mu_R(x) \ge 1$ without (H3).)
   - On $G^c$, Lemma 7(1) gives $0 \le \mathrm{Var}[N(Q_R(x))]/\mu_R(x) \le \mathbb{E}[Z_x^2] \le c_3^{-1}(\varepsilon(x) + \log 5) + 8(m_0 R^3)^{-1} e^{-m_0 R^3/2}$. Thus
     $$
     \frac{1}{|Q_{L-R}|}\int_{G^c} \left|\frac{\mathrm{Var}[N(Q_R(x))]}{\mu_R(x)} - 1\right| dx \le \frac{|G^c|}{|Q_{L-R}|}\left(1 + \frac{\log 5}{c_3} + \frac{8}{m_0 R^3} e^{-m_0 R^3/2}\right) + \frac{\bar\varepsilon}{c_3} \longrightarrow 0.
     $$
   Adding the integrals over $G$ and $G^c$ proves Theorem 3(2). $\square$

---

## 6. Verification of Constants and Numerical Sanity Checks

All explicit constants and elementary inequalities in Lemmas 1, 2, 3, 5, 6, 7, and 8 are independently verified by `verify_constants.py` (run with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-010365/verify_constants.py`):
- Shell convolution formula $(g * \sigma_\eta * \sigma_\eta)(r) = \eta^{-1} - r/(4\eta^2)$ for $r \le 2\eta$ and $\int w_\eta = 4\pi\eta^2/3$ (verified to $< 10^{-12}$);
- Yukawa difference $g_\eta(0) - G_{\kappa_0,\eta}(0) \le \kappa_0$;
- Gaussian $T_2$ / Boué–Dupuis inequality tested numerically on $F(z) = 1 - \cos(\sqrt{a}\,z)$ for $a \in \{0.05, 0.2, 0.5, 1, 3, 10\}$;
- Trigonometric and algebraic inequalities of Lemma 6;
- Poisson bounds $\mathbb{P}(N \le \mathrm{Pois}(N) \le 2N) \ge e^{-2}$, Binomial-to-Poisson Radon–Nikodym ratio $\le e\sqrt{2/\pi} < 3$, Poisson 4th central moment $3 + \lambda^{-1}$, and truncated MGF bound $\le 1 + 4 e^{-c_3 M^2}$;
- Overcrowding iteration constants of Lemma 8;
- Simple-cubic Madelung constant check for $G_1(z) = |z|^{-1} + h_1(z)$.

---

## 7. References (Only Sources Actually Opened)

- **[AS21]** S. Armstrong and S. Serfaty, *Local laws and rigidity for Coulomb gases at any temperature*, Ann. Probab. 49(1) (2021), 46–121, [arXiv:1906.09848](https://arxiv.org/abs/1906.09848). (Opened LaTeX source; Theorem 1 (`th3`), eqs. (`locallawint0`), (`loclawpoints0`), (`loclawpoints00`), Theorem 2 (`th1`), minimal scale $\rho_\beta = C\max(1, \beta^{-1/2})$ in $d=3$.)
- **[ASe21]** S. Armstrong and S. Serfaty, *Thermal approximation of the equilibrium measure and obstacle problem*, [arXiv:1912.13018](https://arxiv.org/abs/1912.13018). (Opened abstract; cited for convergence of $\bar\mu_\theta$ to $\mu_V$ in the bulk under standard assumptions.)
- **[Ser23]** S. Serfaty, *Gaussian fluctuations and free energy expansion for Coulomb gases at any temperature*, Ann. Inst. H. Poincaré Probab. Stat. (2023), [arXiv:2003.11704](https://arxiv.org/abs/2003.11704). (Opened LaTeX source; Theorem 1 (`firsttheo`), Corollary 2.2 (`coro22`), and eq. (`ass1`).)
- **[Tho24]** E. Thoma, *Overcrowding and separation estimates for the Coulomb gas*, Comm. Pure Appl. Math. 77(7) (2024), 3227–3276, [arXiv:2210.05902](https://arxiv.org/abs/2210.05902). (Opened LaTeX source; Section 2, Theorem 1 / `t.1C.LL`, Proposition `p.1C.LL.iterate`.)
- **[Tho25]** E. Thoma, *A maximum principle for the Coulomb gas: microscopic density bounds, confinement estimates, and high temperature limits*, [arXiv:2501.02733](https://arxiv.org/abs/2501.02733) (2025). (Opened LaTeX source; Theorem 1 (`t.subharmonic`), Theorem 2 (`t.mgf`), Proposition `p.kpt.comp`, assumptions (A1)–(A3).)
- **[PPT25]** D. Padilla-Garza, L. Peilen, and E. Thoma, *Poisson statistics for Coulomb gases at intermediate temperature regimes*, [arXiv:2507.08198](https://arxiv.org/abs/2507.08198) (2025). (Opened LaTeX source; $d=2$ only.)
- **[BL26]** J. Boursier and T. Leblé, *Existence of a fluid phase for the two-dimensional one-component plasma*, [arXiv:2611.17174](https://arxiv.org/abs/2611.17174) (2026). (Opened LaTeX source; $d=2$, $\beta \le 2$.)
- **[CH25]** A. Cohen and F. Hernández, *A simple bound on fluctuations in the 3D Coulomb gas*, [arXiv:2510.27129](https://arxiv.org/abs/2510.27129) (2025). (Opened abstract; low-temperature smooth linear statistics.)
- **[Shm26]** Y. Shmalo, *Poisson counts and rigidity on either side of the Debye length in the high-temperature one-dimensional jellium*, Zenodo doi:10.5281/zenodo.24988321 (2026). (Note: Zenodo record returned HTTP 403 anti-bot page; only the publicly indexed abstract was viewed via web search — not cited for any proof step.)
