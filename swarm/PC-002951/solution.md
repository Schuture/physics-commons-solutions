# Small-$\chi$ Expansion and Order of Validity of the Fourier-Space Pseudo-Hard-Sphere Ansatz for Canonical Stealthy Hyperuniform Ground States

## Summary of Results

We analyze the static structure factor $S_\chi(\mathbf{k})$ of classical particles in periodic boxes $F_L \subset \mathbb{R}^d$ interacting via a bounded, integrable isotropic pair potential $v$ with $\widehat{v}(k) > 0$ for $0 < |k| < K$ and $\widehat{v}(k) = 0$ for $|k| > K$, sampled in the canonical ensemble with the zero-temperature limit $T \to 0^+$ taken at fixed $(N, L)$ before the thermodynamic limit at density $\rho = N / |F_L|$, parameterized by
$$\chi = \frac{v_d K^d}{2d (2\pi)^d \rho}, \qquad v_d = \frac{\pi^{d/2}}{\Gamma(1 + d/2)}.$$
The pseudo-hard-sphere ansatz of Torquato, Zhang, and Stillinger (arXiv:1503.06436) compares $S_\chi(\mathbf{k})$ with the radial pair distribution $g_2^{\mathrm{HS}}(|\mathbf{k}|; b_d \chi)$ of equilibrium $d$-dimensional hard spheres of diameter $K$ at packing fraction $\eta = b_d \chi$ (i.e., number density $\rho_{\mathrm{HS}} = 2^d \eta / (v_d K^d)$).

Using an exact Hubbard–Stratonovich (Fourier) representation of the canonical Gibbs measure, we establish the following results (distinguishing rigorously proven fixed-$M$ theorems from the sequential-limit continuum formulas and the remaining uniform-in-$N$ thermodynamic-limit gap):

1. **Exact $T \to 0^+$ limit and potential-shape independence (Theorem 1, rigorous for fixed $M$ and $N > N_0(M,d)$).** For any fixed periodic box $F_L$ (with $M = |\mathcal{C}_L|$ independent constrained half-space wavevectors in $0 < |\mathbf{k}| < K$) and any $\widehat{v}(\mathbf{k}) > 0$ on $\mathcal{C}_L$, the zero-temperature limit satisfies
   $$S_{N,L,0}(\mathbf{q}) = 1 + (N-1)\frac{\int_{\mathbb{R}^{2M}} I_0(\lambda)^{N-2} I_{\mathbf{q}}(\lambda) I_{-\mathbf{q}}(\lambda)\,d\lambda}{\int_{\mathbb{R}^{2M}} I_0(\lambda)^N\,d\lambda}$$
   independently of the shape of $\widehat{v}(\mathbf{k}) > 0$, whenever $p_{N,L}(0) > 0$ and $I_0^{N-2} \in L^1(\mathbb{R}^{2M})$. We give an elementary proof (van der Corput's lemma plus an inductive sublevel-set bound for bounded-degree trigonometric polynomials) that $I_0^{N-2} \in L^1(\mathbb{R}^{2M})$ holds for all $N > N_0(M,d)$ (explicitly $N > 4M^2 + 2M + 2$ in $d=1$), and that $p_{N,L}(0) = (\pi N)^{-M}(1 + O_{M,L}(N^{-1})) > 0$ for large $N$.

2. **Exact asymptotic expansion at fixed $M$ as $N \to \infty$, all $d \ge 1$ (Theorem 2, rigorous).** Via the Laplace method on $\mathbb{R}^{2M}$, for every $\mathbf{q} \in \Lambda_L^* \setminus \{0\}$:
   - If $\mathbf{q} \in \mathcal{K}_L = \mathcal{C}_L \cup (-\mathcal{C}_L)$, then $S_{N,L,0}(\mathbf{q}) = 0$ identically (verified symbolically to $O(N^{-1})$ as a cross-check).
   - If $\mathbf{q} \notin \mathcal{K}_L$, with $w_L = \mathbf{1}_{\mathcal{K}_L}$:
     $$S_{N,L,0}(\mathbf{q}) = 1 + \frac{1}{2N} w_L^{*2}(\mathbf{q}) + \frac{1}{N^2}\!\left[-\frac{1}{6} w_L^{*3}(\mathbf{q}) + \frac{1}{4}\big(w_L^{*2}(\mathbf{q})\big)^2 + \frac{1}{2} T_L(\mathbf{q}) - \frac{1}{2} D_L(\mathbf{q})\right] + O_{M,L}(N^{-3}),$$
     where all finite-$N$ single-sum $w_L^{*2}(\mathbf{q})/N^2$ contributions cancel identically ($2 - \tfrac{3}{2} - \tfrac{1}{2} = 0$).
   - **All-orders minimal-length shell theorem:** If $n \ge 2$ is the smallest integer such that $\mathbf{q}$ is a sum of $n$ elements of $\mathcal{K}_L$, then
     $$S_{N,L,0}(\mathbf{q}) = 1 + \frac{(-1)^n}{n!\,N^{n-1}} w_L^{*n}(\mathbf{q}) + O_{M,L}(N^{-n}).$$

3. **Answer to the pseudo-hard-sphere conjecture in the sequential continuum limit ($L \to \infty$, $\chi = M_L/(dN) \to 0^+$):**
   - **Order $O(\chi^0)$ and $O(\chi^1)$ — exact match with unique constant $b_d = d / 2^d$.** Letting $\varepsilon \equiv 2d\chi / (v_d K^d)$ and $w(\mathbf{k}) = \mathbf{1}_{|\mathbf{k}| < K}$,
     $$S_\chi(\mathbf{q}) = \Theta(|\mathbf{q}| - K)\Big[1 + d\,\alpha_d(|\mathbf{q}|; K)\,\chi + \Delta S_2(\mathbf{q})\,\chi^2 + O(\chi^3)\Big],$$
     where $\alpha_d(q; K) = \mathrm{Vol}(B_K(0) \cap B_K(\mathbf{q})) / (v_d K^d) = I_{1 - q^2/(4K^2)}(\tfrac{d+1}{2}, \tfrac{1}{2})\,\Theta(2K - q)$ is the scaled overlap volume of two $d$-balls of radius $K$ separated by $q$. Comparing with $g_2^{\mathrm{HS}}(q; \eta) = \Theta(q-K)[1 + 2^d \eta\,\alpha_d(q; K) + O(\eta^2)]$ yields the **unique** matching constant
     $$b_d = \frac{d}{2^d} \qquad (\text{so } \rho_{\mathrm{HS}} = \frac{d\chi}{v_d K^d} = \frac{\varepsilon}{2}).$$
     This **refutes** the empirical ansatz $b_{\mathrm{TZS}}(d) = [2^d \alpha_d(1; 1)]^{-1}$ of Torquato–Zhang–Stillinger (arXiv:1503.06436) and Middlemas–Torquato (arXiv:2009.00123)—which is off by a factor of $2.000$ in $d=1$, $1.279$ in $d=2$, $1.067$ in $d=3$, and diverges as $\sim \sqrt{\pi/(6d)}(4/3)^{d/2}$ as $d \to \infty$—and **confirms** the conjecture $\widehat{\varphi} = 2^d \eta / d = \chi$ of Morse–Steinhardt–Torquato (arXiv:2404.16819).
   - **Order $O(\chi^2)$ — exact failure in every fixed dimension $d \ge 1$.** With $C_2 = w*w$, $C_3 = w*w*w$, $T = w*[w\cdot(w*w)]$, and the diamond integral $D(\mathbf{q}) = \int w(\mathbf{k}_1)w(\mathbf{q}-\mathbf{k}_1)w(\mathbf{k}_2)w(\mathbf{q}-\mathbf{k}_2)w(\mathbf{k}_1-\mathbf{k}_2)\,d\mathbf{k}_1 d\mathbf{k}_2$,
     $$\Delta S_2(\mathbf{q})\,\chi^2 = \varepsilon^2\!\left[-\frac{1}{6} C_3(\mathbf{q}) + \frac{1}{4} C_2(\mathbf{q})^2 + \frac{1}{2} T(\mathbf{q}) - \frac{1}{2} D(\mathbf{q})\right] \qquad (|\mathbf{q}| > K),$$
     whereas equilibrium hard spheres at $\eta = b_d\chi$ ($\rho_{\mathrm{HS}} = \varepsilon/2$) give
     $$\Delta g_2^{\mathrm{HS},(2)}(\mathbf{q}; b_d\chi)\,\chi^2 = \varepsilon^2\!\left[-\frac{1}{4} C_3(\mathbf{q}) + \frac{1}{8} C_2(\mathbf{q})^2 + \frac{1}{2} T(\mathbf{q}) - \frac{1}{8} D(\mathbf{q})\right] \qquad (|\mathbf{q}| > K).$$
     Their difference is $\varepsilon^2\big[\tfrac{1}{12} C_3 + \tfrac{1}{8} C_2^2 - \tfrac{3}{8} D\big]$ (the triangle-with-edge term $T$ cancels). In particular, on the second shell $2K < |\mathbf{q}| < 3K$, only $C_3 > 0$ survives, giving
     $$\frac{\Delta S_2(\mathbf{q})}{\Delta g_2^{\mathrm{HS},(2)}(|\mathbf{q}|; b_d\chi)} = \frac{2}{3} \qquad (2K < |\mathbf{q}| < 3K,\; \forall d \ge 1).$$
     Because $\alpha_d(|\mathbf{q}|; K) = 0$ for $|\mathbf{q}| > 2K$, allowing an arbitrary analytic reparameterization $\eta_d(\chi) = b_d\chi + c_d\chi^2 + \cdots$ **cannot** restore agreement at $O(\chi^2)$; likewise, the Percus–Yevick (exact in $d=1$) and hypernetted-chain closures (and any closure exact for the 3-bond chain) fail identically with ratio $2/3$ on $2K < |\mathbf{q}| < 3K$.
   - **All shells $n \ge 2$:** On $(n-1)K < |\mathbf{q}| < nK$, the leading nonzero term is $O(\chi^{n-1})$ and satisfies
     $$\frac{\Delta S_{n-1}(\mathbf{q})}{\Delta g_2^{\mathrm{HS},(n-1)}(|\mathbf{q}|; b_d\chi)} = \frac{2^{n-1}}{n!} \qquad \forall n \ge 2,\; \forall d \ge 1.$$
   - **Exact $d=1$ closed form ($x = |k|/K$):**
     $$\Delta S_1(x) = \begin{cases} 1 - x/2, & 1 < x < 2, \\ 0, & x \ge 2, \end{cases} \qquad \Delta S_2(x) = \begin{cases} \frac{1}{4} - \frac{x^2}{12}, & 1 < x < 2, \\ -\frac{(3-x)^2}{12}, & 2 < x < 3, \\ 0, & x \ge 3, \end{cases}$$
     versus the exact 1D Tonks gas at $\eta = \chi/2$: $\Delta g_2^{\mathrm{HS},(2)}(x; \chi/2) = \frac{x^2 - 6x + 7}{8}$ on $(1,2)$ and $-\frac{(3-x)^2}{8}$ on $(2,3)$. Consequent exact 1D expansions include $g_2(0) = 1 - 2\chi + \frac{1}{2}\chi^2 + \frac{1}{18}\chi^3 + O(\chi^4)$ (vs. Tonks $1 - 2\chi + \frac{1}{2}\chi^2$) and $\widehat{\tau} = \chi^2 + \frac{1}{12}\chi^4 + \frac{7}{144}\chi^5 + O(\chi^6)$ (vs. Tonks $\chi^2 + \frac{1}{12}\chi^4 + \frac{5}{96}\chi^5$).

4. **Remaining gap (honest scope).** What is **not** yet proven as a theorem is the uniform-in-$N$ remainder bound when taking $N, V \to \infty$ at fixed small $\chi > 0$ *before* sending $\chi \to 0^+$ (Theorem 2 proves the asymptotic expansion at fixed $M$, $N \to \infty$, then $L \to \infty$, which matches the fixed-$\chi$ diagrammatic series term-by-term and agrees quantitatively with all our fixed-$\chi$ numerical checks in $d = 1, 2, 3$). Closing that interchange of limits requires a high-dimensional ($2M = 2d\chi N$) oscillatory-integral / coarea-stratification bound or a real-space cluster expansion for the band-limited field $\phi(\mathbf{r})$.

---

## 1. Setup and Literature Context

Let $F_L = A_L [0, 1)^d$ be a periodic fundamental cell of volume $V = |F_L|$ with reciprocal lattice $\Lambda_L^* = 2\pi (A_L^T)^{-1} \mathbb{Z}^d$, containing $N$ classical particles $\mathbf{r}^N = (\mathbf{r}_1, \dots, \mathbf{r}_N) \in F_L^N$ at density $\rho = N/V$. For a bounded, integrable isotropic pair potential $v$ with $\widehat{v}(k) = \int_{\mathbb{R}^d} v(\mathbf{r}) e^{-i\mathbf{k}\cdot\mathbf{r}}\,d\mathbf{r}$ satisfying $\widehat{v}(k) > 0$ for $0 < |k| < K$ and $\widehat{v}(k) = 0$ for $|k| > K$, Poisson summation gives the periodized pair energy
$$\Phi_{N,L}(\mathbf{r}^N) = \frac{1}{V} \sum_{\mathbf{k} \in \mathcal{C}_L} \widehat{v}(\mathbf{k})\,|\tilde{n}(\mathbf{k})|^2 + \Phi_{0,N,L}, \qquad \tilde{n}(\mathbf{k}) = \sum_{j=1}^N e^{-i\mathbf{k}\cdot\mathbf{r}_j},$$
where $\mathcal{C}_L$ selects one representative from each pair $\{\mathbf{k}, -\mathbf{k}\} \subset \Lambda_L^* \setminus \{0\}$ with $\widehat{v}(\mathbf{k}) > 0$ (any modes on the boundary $|\mathbf{k}| = K$ form a vanishing fraction $O(L^{-1})$ as $L \to \infty$), $M = |\mathcal{C}_L|$, $\mathcal{K}_L = \mathcal{C}_L \cup (-\mathcal{C}_L)$ has size $2M$, and $\Phi_{0,N,L}$ is independent of $\mathbf{r}^N$. In the thermodynamic limit, $M / (dN) \to v_d K^d / [2d(2\pi)^d \rho] = \chi$. The static structure factor for $\mathbf{q} \in \Lambda_L^* \setminus \{0\}$ is $S(\mathbf{q}) = |\tilde{n}(\mathbf{q})|^2 / N$.

**Relation to prior work.** We checked the problem's source papers and searched the literature up to December 2026:
- Torquato, Zhang, and Stillinger, *Phys. Rev. X* **5**, 021020 (2015), arXiv:1503.06436: introduced the pseudo-hard-sphere ansatz $S(k; \chi) = g_2^{\mathrm{HS}}(k; b_{\mathrm{TZS}}(d)\chi)$, wrote (with a sign/Heaviside typo noted later in arXiv:2404.16819) the $O(\chi)$ term with $2^d b_{\mathrm{TZS}}(d) \alpha_d(k; K)\chi$, and empirically chose $b_{\mathrm{TZS}}(1) = 1$ and $b_{\mathrm{TZS}}(d) = [2^d \alpha_d(1; 1)]^{-1}$ for $d \ge 2$.
- Zhang, Stillinger, and Torquato, *Phys. Rev. E* **92**, 022119 (2015), arXiv:1508.04749: performed low-$T$ MD sampling in $d=1,2,3$ and explicitly stated (Sec. II) that no proof existed that changing $\widehat{v}(\mathbf{k})$ leaves the relative sampling weights unchanged. Inspecting their Figs. 9(a)–(c) ($\chi = 0.05, 0.10, 0.143$) shows visually that their simulated $d=1$ curve sits near $1 + \chi/2$ at $k = K^+$, half as high as the plotted `1503` theory curve $1 + \chi$.
- Torquato, *Phys. Rep.* (2018), DOI: 10.1016/j.physrep.2018.03.001, arXiv:1801.06924: surveyed the ansatz without derivation.
- Middlemas and Torquato, *J. Stat. Mech.* (2020), DOI: 10.1088/1742-5468/abb8cb, arXiv:2009.00123: used $\eta = \chi / [2^d \alpha_d(1;1)]$ for nearest-neighbor approximations without justifying the ansatz.
- Morse, Steinhardt, and Torquato, *Phys. Rev. Research* (2024), arXiv:2404.16819: fixed the Heaviside/sign typo of arXiv:1503.06436, introduced scaled packing fraction $\widehat{\varphi} = 2^d \eta / d$ with conjectured $b_{\widehat\varphi}(d) = 1$ (i.e., $b_d = d/2^d$) based on the $d \to \infty$ step-function limit, and explicitly left open whether the mapping holds in any fixed $d$ at any order. (Note also that its Sec. IV parenthetically remarks that arXiv:1503.06436's formula had "the correct limit in $d=1$," whereas arXiv:1503.06436 gives $S(K^+)=1+\chi$ while arXiv:2404.16819's own Eq. for $S(k)$ gives $S(K^+)=1+\chi/2$ in $d=1$.)
- Martelli (2026), arXiv:2609.22365: proved local existence and uniqueness of the nearest stealthy configuration from random initial conditions via the implicit function theorem, which does not treat the canonical $T \to 0^+$ ensemble structure factor $S_\chi(k)$.

---

## 2. Theorem 1: Exact $T \to 0^+$ Limit and Potential-Shape Independence

**Theorem 1.** Fix $d \ge 1$, a periodic box $F_L = A_L [0, 1)^d$, and $\mathcal{C}_L$ with $|\mathcal{C}_L| = M \ge 1$. For any positive weights $\{\widehat{v}(\mathbf{k}) > 0 : \mathbf{k} \in \mathcal{C}_L\}$, define for $\lambda = (\lambda_{\mathbf{k},1}, \lambda_{\mathbf{k},2})_{\mathbf{k}\in\mathcal{C}_L} \in \mathbb{R}^{2M}$ the real trigonometric polynomial
$$\phi_\lambda(\mathbf{r}) = \sum_{\mathbf{k}\in\mathcal{C}_L}\big(\lambda_{\mathbf{k},1}\cos(\mathbf{k}\cdot\mathbf{r}) - \lambda_{\mathbf{k},2}\sin(\mathbf{k}\cdot\mathbf{r})\big) = \sum_{\mathbf{k}\in\mathcal{K}_L} \zeta_{\mathbf{k}} e^{i\mathbf{k}\cdot\mathbf{r}},$$
where $\zeta_{\mathbf{k}} = \frac{1}{2}(\lambda_{\mathbf{k},1} + i\lambda_{\mathbf{k},2})$ and $\zeta_{-\mathbf{k}} = \zeta_{\mathbf{k}}^*$, and set
$$I_{\mathbf{q}}(\lambda) \equiv \frac{1}{V}\int_{F_L} e^{i\phi_\lambda(\mathbf{r}) - i\mathbf{q}\cdot\mathbf{r}}\,d\mathbf{r} \qquad (\mathbf{q} \in \Lambda_L^*).$$
Then there exists a finite constant $N_0(M, L, d)$ such that for all $N > N_0(M, L, d)$:
1. $I_0(\lambda)^{N-2} \in L^1(\mathbb{R}^{2M})$, and for all sufficiently large $N$, $p_{N,L}(0) \equiv (2\pi)^{-2M}\int_{\mathbb{R}^{2M}} I_0(\lambda)^N\,d\lambda > 0$.
2. For every $\mathbf{q} \in \Lambda_L^* \setminus \{0\}$, the canonical expectation $S_{N,L,\beta}(\mathbf{q}) = \mathbb{E}_{N,L,\beta}[|\tilde{n}(\mathbf{q})|^2/N]$ satisfies
   $$S_{N,L,0}(\mathbf{q}) \equiv \lim_{\beta\to\infty} S_{N,L,\beta}(\mathbf{q}) = 1 + (N-1)\frac{\int_{\mathbb{R}^{2M}} I_0(\lambda)^{N-2} I_{\mathbf{q}}(\lambda) I_{-\mathbf{q}}(\lambda)\,d\lambda}{\int_{\mathbb{R}^{2M}} I_0(\lambda)^N\,d\lambda}, \tag{1}$$
   strictly independent of the values of $\{\widehat{v}(\mathbf{k}) > 0 : \mathbf{k} \in \mathcal{C}_L\}$.

*Remark on the measure.* In terms of the constraint map $G(\mathbf{r}^N) = (\mathrm{Re}\,\tilde{n}(\mathbf{k}), \mathrm{Im}\,\tilde{n}(\mathbf{k}))_{\mathbf{k}\in\mathcal{C}_L} \in \mathbb{R}^{2M}$, Eq. (1) corresponds on the regular locus of $\mathcal{M} = G^{-1}(0)$ to the delta-function measure $Z^{-1}\delta^{2M}(G(\mathbf{r}^N))\,d\mathbf{r}^N = Z^{-1}\det(DG\,DG^T)^{-1/2}\,d\mathcal{H}^{dN-2M}$, **not** the uniform Hausdorff measure $d\mathcal{H}^{dN-2M}$. The Fourier inversion avoids requiring global nonsingularity of $DG$ on $\mathcal{M}$: it only needs $I_0^{N-2} \in L^1(\mathbb{R}^{2M})$ and $p_{N,L}(0) > 0$. (For example, in $d=1, M=1, N=4$, $I_0(\lambda) = J_0(|\lambda|) = J_0(2|\zeta|) \sim |\lambda|^{-1/2}$ so $I_0^4 \notin L^1(\mathbb{R}^2)$, matching the non-integrable $\det(DG\,DG^T)^{-1/2} = (2|\sin\theta|)^{-1}$ rhombus singularity; for $N \ge 7$, $I_0^{N-2} \in L^1(\mathbb{R}^2)$.)

**Proof.**
*Step 1 (Hubbard–Stratonovich identity).* For each $\mathbf{k} \in \mathcal{C}_L$, writing $G_{\mathbf{k},1} = \mathrm{Re}\,\tilde{n}(\mathbf{k})$ and $G_{\mathbf{k},2} = \mathrm{Im}\,\tilde{n}(\mathbf{k})$, the Gaussian identity
$$\exp\!\left(-\frac{\beta}{V}\widehat{v}(\mathbf{k})\big(G_{\mathbf{k},1}^2 + G_{\mathbf{k},2}^2\big)\right) = \frac{V}{4\pi\beta\widehat{v}(\mathbf{k})} \int_{\mathbb{R}^2} \exp\!\left(-\frac{V}{4\beta\widehat{v}(\mathbf{k})}(\lambda_{\mathbf{k},1}^2 + \lambda_{\mathbf{k},2}^2) + i(\lambda_{\mathbf{k},1} G_{\mathbf{k},1} + \lambda_{\mathbf{k},2} G_{\mathbf{k},2})\right) d\lambda_{\mathbf{k},1} d\lambda_{\mathbf{k},2}$$
gives, after canceling the constant $\prod_{\mathbf{k}\in\mathcal{C}_L} \frac{V}{4\pi\beta\widehat{v}(\mathbf{k})}$ between numerator and denominator and integrating out the $N$ independent positions $\mathbf{r}_j \in F_L$ (using Fubini's theorem, justified for every finite $\beta > 0$ by the Gaussian decay in $\lambda$),
$$S_{N,L,\beta}(\mathbf{q}) = 1 + (N-1)\frac{\int_{\mathbb{R}^{2M}} g_{\beta,\widehat{v}}(\lambda)\,I_0(\lambda)^{N-2} I_{\mathbf{q}}(\lambda) I_{-\mathbf{q}}(\lambda)\,d\lambda}{\int_{\mathbb{R}^{2M}} g_{\beta,\widehat{v}}(\lambda)\,I_0(\lambda)^N\,d\lambda}, \qquad g_{\beta,\widehat{v}}(\lambda) \equiv \exp\!\left(-\frac{V}{4\beta}\sum_{\mathbf{k}\in\mathcal{C}_L}\frac{|\lambda_{\mathbf{k}}|^2}{\widehat{v}(\mathbf{k})}\right). \tag{2}$$
Here we used $|\tilde{n}(\mathbf{q})|^2 = N + \sum_{j \neq l} e^{-i\mathbf{q}\cdot(\mathbf{r}_j - \mathbf{r}_l)}$ and $\sum_{\mathbf{k}\in\mathcal{C}_L}(\lambda_{\mathbf{k},1} G_{\mathbf{k},1} + \lambda_{\mathbf{k},2} G_{\mathbf{k},2}) = \sum_{j=1}^N \phi_\lambda(\mathbf{r}_j)$. Note that $0 < g_{\beta,\widehat{v}}(\lambda) \le 1$, $g_{\beta,\widehat{v}}(\lambda) \to 1$ pointwise as $\beta \to \infty$, and $|I_{\mathbf{q}}(\lambda)| \le 1$ for all $\mathbf{q}, \lambda$. Thus if $I_0^{N-2} \in L^1(\mathbb{R}^{2M})$ and $\int_{\mathbb{R}^{2M}} I_0(\lambda)^N\,d\lambda = (2\pi)^{2M} p_{N,L}(0) > 0$, Lebesgue's dominated convergence theorem yields Eq. (1) immediately (independent of $\widehat{v}$). Note also that $\lambda \mapsto -\lambda$ conjugates both integrands, so both integrals are real.

*Step 2 (Uniform oscillatory-integral decay of $I_0$).* Change variables $\mathbf{r} = A_L \mathbf{u}/(2\pi)$ with $\mathbf{u} \in [0, 2\pi)^d$, so $\mathbf{k}\cdot\mathbf{r} = \mathbf{m}\cdot\mathbf{u}$ for $\mathbf{m} \in \mathbb{Z}^d$, and let $K_{\max} = \max_{\mathbf{k}\in\mathcal{K}_L} \|\mathbf{m}\|_\infty$. Write $\lambda = R\omega$ with $R \ge 0$ and $\omega \in S^{2M-1}$, so $\sum_{\mathbf{k}\in\mathcal{K}_L} |\zeta_{\mathbf{k}}|^2 = \frac{1}{2}$ (by $\sum_{\mathcal{C}_L}(\lambda_1^2+\lambda_2^2) = 1$).

- *Case $d = 1$:* For any $\omega \in S^{2M-1}$, $\phi_\omega'(u)$ is a nonzero real trigonometric polynomial of degree $\le K_{\max}$ (in a contiguous set $\{1,\dots,M\}$, $K_{\max}=M$). Writing $\phi_\omega'(u) = e^{-iK_{\max} u} P(e^{iu})$ with $\deg P \le 2K_{\max}$, every zero of $\phi_\omega'$ on $\mathbb{T}$ has multiplicity at most $2K_{\max}$. Hence $\max_{1 \le j \le 2K_{\max}+1} |\phi_\omega^{(j)}(u)| > 0$ for all $(\omega, u) \in S^{2M-1} \times \mathbb{T}$, and by compactness is bounded below by some $c > 0$. By uniform continuity of $\phi_\omega^{(j)}$, partition $\mathbb{T}$ into $S$ equal intervals $I_\ell$ on each of which some $|\phi_\omega^{(j_\ell)}(u)| \ge c/2$. For $j_\ell \ge 2$, van der Corput's lemma gives $|\int_{I_\ell} e^{iR\phi_\omega}\,du| \le C_{j_\ell}(Rc/2)^{-1/j_\ell}$; for $j_\ell = 1$, split $I_\ell$ at the at most $2K_{\max}$ zeros of $\phi_\omega''$ so $\phi_\omega'$ is monotone on each piece, and van der Corput's lemma gives $|\int e^{iR\phi_\omega}\,du| \le 3(Rc/2)^{-1}$. Summing yields
  $$|I_0(R\omega)| \le C_{M,L}(1 + R)^{-1/(2K_{\max}+1)} \qquad \forall R \ge 0,\; \omega \in S^{2M-1}.$$
  In the contiguous case $K_{\max} = M$, $\int_{\mathbb{R}^{2M}} |I_0(\lambda)|^{N-2}\,d\lambda < \infty$ whenever $(N-2)/(2M+1) > 2M$, i.e., $N > 4M^2 + 2M + 2$.

- *Case $d \ge 2$:* First recall an elementary 1D sublevel-set bound: if $q(t) = e^{-iDt} P(e^{it})$ is a trigonometric polynomial of degree $\le D$ with $\|q\|_{L^2(\mathbb{T})} = 1$ (normalized Lebesgue measure), factor $P(z) = a_0 \prod_{r=1}^k (z - z_r)$ ($k \le 2D$, $z_r = \rho_r e^{i\theta_r}$). Since $1 \le \|P\|_\infty \le |a_0| \prod_{\rho_r>2}(\frac{3}{2}\rho_r)\cdot 3^{k - |\{>2\}|} \le 3^{2D}|a_0|\prod_{\rho_r>2}\rho_r$, using $|e^{it}-z_r| \ge \rho_r/2$ for $\rho_r>2$, $\ge 1/2$ for $\rho_r < 1/2$, and $\ge \sqrt{2}|\sin\frac{t-\theta_r}{2}|$ for $\rho_r \in [1/2,2]$ gives $|q(t)| \ge 6^{-2D}\prod_{r\in S} |\sin\frac{t-\theta_r}{2}|$ with $|S| \le 2D$. Hence for all $\varepsilon > 0$, $\mathbb{P}(|q(t)| \le \varepsilon) \le C_D\,\varepsilon^{1/(2D)}$. (Using $|\sin(u/2)| \ge |u|/\pi$ on $[-\pi,\pi]$ for $\varepsilon \le 6^{-2D}$, and the trivial bound $1 \le 6\,\varepsilon^{1/(2D)}$ for $\varepsilon > 6^{-2D}$.)

  By induction on $m \ge 1$, any trigonometric polynomial $f(u_1, \dots, u_m)$ of degree $\le D$ in each coordinate with $\|f\|_{L^2(\mathbb{T}^m)} = 1$ satisfies $\mathbb{P}(|f(\mathbf{u})| \le \varepsilon) \le C_{D,m}\,\varepsilon^{1/(2mD)}$: for $m \ge 2$, set $g(u_1) = \|f(u_1,\cdot)\|_{L^2(\mathbb{T}^{m-1})}^2$, a degree-$\le 2D$ trigonometric polynomial with $\|g\|_{L^2(\mathbb{T})} \ge \mathbb{E}[g] = 1$; splitting on $g(u_1) \le \tau$ versus $g(u_1) > \tau$ gives $\mathbb{P}(|f|\le \varepsilon) \le C_{2D}\tau^{1/(4D)} + C_{D,m-1}(\varepsilon/\sqrt{\tau})^{1/(2(m-1)D)}$, and choosing $\tau = \varepsilon^{2/m}$ yields exponent $1/(2mD)$.

  Now for any $\omega \in S^{2M-1}$, pick coordinate $a \in \{1,\dots,d\}$ maximizing $E_a(\omega) = \sum_{\mathbf{m}: m_a \neq 0} |\zeta_{\mathbf{m}}|^2$; since every $\mathbf{m} \neq 0$, $E_a(\omega) \ge 1/(2d)$. Writing $\phi_\omega(u_a, \mathbf{u}_\perp) = c_0(\mathbf{u}_\perp) + \tilde{\phi}_\omega(u_a, \mathbf{u}_\perp)$ with $A(\mathbf{u}_\perp) \equiv \|\tilde{\phi}_\omega(\cdot, \mathbf{u}_\perp)\|_{L^2(\mathbb{T})}$, our 1D van der Corput bound applied to $\tilde{\phi}_\omega / A$ (degree $\le K_{\max}$ in $u_a$, uniform over the compact unit sphere of zero-mean degree-$\le K_{\max}$ 1D trigonometric polynomials) gives
  $$\left|\frac{1}{2\pi}\int_0^{2\pi} e^{iR\phi_\omega(u_a, \mathbf{u}_\perp)}\,du_a\right| \le C_{K_{\max}}\big(1 + R A(\mathbf{u}_\perp)\big)^{-1/(2K_{\max}+1)}.$$
  Moreover, $P_\omega(\mathbf{u}_\perp) \equiv A(\mathbf{u}_\perp)^2$ is a trigonometric polynomial on $\mathbb{T}^{d-1}$ of degree $\le 2K_{\max}$ in each coordinate with $\|P_\omega\|_{L^2(\mathbb{T}^{d-1})} \ge \mathbb{E}[P_\omega] = E_a(\omega) \ge 1/(2d)$. Splitting $\mathbf{u}_\perp$ on $P_\omega \le R^{-1}$ versus $P_\omega > R^{-1}$ gives
  $$|I_0(R\omega)| \le C_{M,L,d}(1 + R)^{-\delta_{M,L,d}}, \qquad \delta_{M,L,d} = \min\!\left(\frac{1}{2(2K_{\max}+1)},\; \frac{1}{4(d-1)K_{\max}}\right) > 0.$$
  Hence $I_0^{N-2} \in L^1(\mathbb{R}^{2M})$ for all $N > 2M/\delta_{M,L,d} + 2$. (Notice positivity $p_{N,L}(0) > 0$ for large $N$ follows from Theorem 2 below.) $\square$

---

## 3. Theorem 2: Exact Asymptotic Expansion at Fixed $M$ as $N \to \infty$

Rescale $\zeta_{\mathbf{k}} = \psi_{\mathbf{k}} / \sqrt{N}$ ($\psi_{-\mathbf{k}} = \psi_{\mathbf{k}}^*$, so $\phi(\mathbf{r}) = \psi(\mathbf{r})/\sqrt{N}$), and let $\mathbb{E}_0$ denote expectation under the normalized complex Gaussian measure $d\mu_0(\psi) \propto \exp(-\frac{1}{2}\sum_{\mathbf{k}\in\mathcal{K}_L} |\psi_{\mathbf{k}}|^2)\,d\psi = \exp(-\sum_{\mathbf{k}\in\mathcal{C}_L} |\psi_{\mathbf{k}}|^2)\,d\psi$. Under $\mu_0$, the variables $\psi_{\mathbf{k}}$ ($\mathbf{k} \in \mathcal{C}_L$) are i.i.d. $\mathcal{CN}(0, 1)$, so Wick's theorem holds with propagator
$$\mathbb{E}_0[\psi_{\mathbf{k}}\,\psi_{\mathbf{k}'}] = \delta_{\mathbf{k}, -\mathbf{k}'} \qquad \forall \mathbf{k}, \mathbf{k}' \in \mathcal{K}_L.$$
Define the spatial Fourier averages $\widehat{f}(\mathbf{q}) \equiv \frac{1}{V}\int_{F_L} f(\mathbf{r}) e^{-i\mathbf{q}\cdot\mathbf{r}}\,d\mathbf{r}$, so that $\widehat{\psi^m}(\mathbf{q}) = \sum_{\mathbf{k}_1,\dots,\mathbf{k}_m \in \mathcal{K}_L:\,\sum \mathbf{k}_j = \mathbf{q}} \psi_{\mathbf{k}_1}\cdots\psi_{\mathbf{k}_m}$. Write $w_L(\mathbf{k}) = \mathbf{1}_{\mathbf{k}\in\mathcal{K}_L}$, discrete convolutions $w_L^{*n}(\mathbf{q}) = \sum_{\mathbf{k}_1+\cdots+\mathbf{k}_n = \mathbf{q}} \prod_{j=1}^n w_L(\mathbf{k}_j)$, and
$$T_L(\mathbf{q}) \equiv \sum_{\mathbf{k}\in\mathcal{K}_L} w_L(\mathbf{q}-\mathbf{k})\,w_L^{*2}(\mathbf{q}-\mathbf{k}), \qquad D_L(\mathbf{q}) \equiv \sum_{\mathbf{k}_1,\mathbf{k}_2\in\mathcal{K}_L} w_L(\mathbf{q}-\mathbf{k}_1)\,w_L(\mathbf{q}-\mathbf{k}_2)\,w_L(\mathbf{k}_1-\mathbf{k}_2).$$

**Theorem 2.** Under the hypotheses of Theorem 1, for fixed $(d, L, \mathcal{C}_L)$ and $N \to \infty$:
1. *(Normalization)* $p_{N,L}(0) = (\pi N)^{-M}\big(1 + O_{M,L}(N^{-1})\big) > 0$.
2. *(Constrained modes)* For every $\mathbf{q} \in \mathcal{K}_L$, $S_{N,L,0}(\mathbf{q}) = 0$ identically (for all $N > N_0$ where Eq. (1) holds).
3. *(Unconstrained modes through $O(N^{-2})$)* For every $\mathbf{q} \in \Lambda_L^* \setminus (\mathcal{K}_L \cup \{0\})$,
   $$S_{N,L,0}(\mathbf{q}) = 1 + \frac{1}{2N}\,w_L^{*2}(\mathbf{q}) + \frac{1}{N^2}\!\left[-\frac{1}{6}\,w_L^{*3}(\mathbf{q}) + \frac{1}{4}\big(w_L^{*2}(\mathbf{q})\big)^2 + \frac{1}{2}\,T_L(\mathbf{q}) - \frac{1}{2}\,D_L(\mathbf{q})\right] + O_{M,L}(N^{-3}). \tag{3}$$
4. *(All-orders minimal-length shell theorem)* For any reachable $\mathbf{q} \in \Lambda_L^* \setminus (\mathcal{K}_L \cup \{0\})$, let $n \ge 2$ be the smallest integer such that $\mathbf{q}$ can be written as a sum of $n$ elements of $\mathcal{K}_L$ (in particular, if $|\mathbf{q}| > (n-1)K$ then the minimal length is $\ge n$). Then
   $$S_{N,L,0}(\mathbf{q}) = 1 + \frac{(-1)^n}{n!\,N^{n-1}}\,w_L^{*n}(\mathbf{q}) + O_{M,L}(N^{-n}). \tag{4}$$

**Proof.**
*Tail bound.* For every $\lambda \neq 0$, $\phi_\lambda$ is a nonconstant real continuous function on $F_L$, so strict convexity of the unit circle implies $|I_0(\lambda)| < 1$. Combined with $|I_0(\lambda)| \to 0$ as $|\lambda| \to \infty$ (Theorem 1), for any $\delta_1 > 0$ we have $\rho_{\delta_1} \equiv \sup_{|\zeta| \ge \delta_1} |I_0(\zeta)| < 1$. Hence for $N > N_0$,
$$\int_{|\zeta| \ge \delta_1} |I_0(\zeta)|^N\,d\zeta \le \rho_{\delta_1}^{N - N_0} \int_{\mathbb{R}^{2M}} |I_0(\zeta)|^{N_0}\,d\zeta = O_{M,L}(\rho_{\delta_1}^N),$$
which is exponentially smaller than any power of $N^{-1}$ times $N^{-M}$.

*Local expansion.* Choose $\delta_1(M) > 0$ small enough that on $B_{\delta_1} = \{|\zeta| \le \delta_1\}$ we have $\|\phi_\zeta\|_\infty \le \sqrt{2M}\,\delta_1 \le \frac{1}{2}$, $|I_0(\zeta) - 1| \le \frac{1}{2}$, and $\mathrm{Re}\,\log I_0(\zeta) \le -\frac{1}{4}\sum_{\mathbf{k}\in\mathcal{K}_L} |\zeta_{\mathbf{k}}|^2$ (possible since $\log I_0(\zeta) = -\frac{1}{2}\sum_{\mathbf{k}\in\mathcal{K}_L} |\zeta_{\mathbf{k}}|^2 + O_M(|\zeta|^3)$). Rescaling $\zeta = \psi/\sqrt{N}$ on $B_{\delta_1}$, the integrand carries weight $\exp(-\frac{1}{2}\widehat{\psi^2}(0) + \mathcal{V}(\psi))$ with $|e^{N\log I_0(\psi/\sqrt{N})}| \le e^{-\frac{1}{4}\|\psi\|^2}$, where
$$\mathcal{V}(\psi) = \mathcal{V}_3 + \mathcal{V}_4 + O_M(N^{-3/2}\|\psi\|^5), \qquad \mathcal{V}_3 = -\frac{i}{6N^{1/2}}\widehat{\psi^3}(0), \qquad \mathcal{V}_4 = \frac{1}{24N}\Big(\widehat{\psi^4}(0) - 3\big[\widehat{\psi^2}(0)\big]^2\Big).$$
Recall $\frac{1}{V}\int e^{i\psi/\sqrt{N}} = 1 - \frac{1}{2N}\widehat{\psi^2}(0) - \frac{i}{6N^{3/2}}\widehat{\psi^3}(0) + \frac{1}{24N^2}\widehat{\psi^4}(0) + \cdots$, and $\log(1+u) = u - \frac{1}{2}u^2 + \cdots$ gives $-\frac{1}{2}(-\frac{1}{2N}\widehat{\psi^2}(0))^2 = -\frac{3}{24N^2}[\widehat{\psi^2}(0)]^2$, matching $\mathcal{V}_4$ exactly.

For the normalization, the Jacobian of $\lambda \mapsto \psi$ yields $p_{N,L}(0) = (\pi N)^{-M}\mathbb{E}_0[\mathbf{1}_{|\psi|\le \delta_1\sqrt{N}}\,e^{\mathcal{V}(\psi)}] + O_{M,L}(\rho_{\delta_1}^N) = (\pi N)^{-M}(1 + Z_1/N + O_{M,L}(N^{-2})) > 0$ (since $\mathbb{E}_0[\mathcal{V}_3] = 0$ by $\psi \mapsto -\psi$, and the Gaussian tail outside $|\psi| \le \delta_1\sqrt{N}$ is $O(e^{-\delta_1^2 N/4})$). For the structure factor, Taylor's theorem with Lagrange remainder (bounded by $C_{M,k} N^{-k}(1+\|\psi\|)^{C_k} e^{-\frac{1}{4}\|\psi\|^2}$ on $|\psi| \le \delta_1\sqrt{N}$) justifies term-by-term Wick evaluation of
$$S_{N,L,0}(\mathbf{q}) = 1 + (N-1)\frac{\mathbb{E}_0\big[F_{\mathbf{q}}(\psi) F_{-\mathbf{q}}(\psi)\,e^{\mathcal{V}(\psi)}\big]}{\mathbb{E}_0\big[e^{\mathcal{V}(\psi)}\big]}, \qquad F_{\mathbf{q}}(\psi) \equiv \frac{I_{\mathbf{q}}(\psi/\sqrt{N})}{I_0(\psi/\sqrt{N})}. \tag{5}$$
(All disconnected vacuum bubbles cancel upon dividing by $\mathbb{E}_0[e^{\mathcal{V}}] = 1 + Z_1/N + \cdots$.)

*Expanding $F_{\mathbf{q}}$.* For $\mathbf{q} \notin \mathcal{K}_L \cup \{0\}$, $\widehat{\psi}(\mathbf{q}) = 0$, so multiplying $I_{\mathbf{q}} = -\frac{1}{2N}\widehat{\psi^2}(\mathbf{q}) - \frac{i}{6N^{3/2}}\widehat{\psi^3}(\mathbf{q}) + \frac{1}{24N^2}\widehat{\psi^4}(\mathbf{q}) + \cdots$ by $I_0^{-1} = 1 + \frac{1}{2N}\widehat{\psi^2}(0) + \cdots$ yields $F_{\mathbf{q}} = f_2(\mathbf{q}) + f_3(\mathbf{q}) + f_4(\mathbf{q}) + O(N^{-5/2})$, where
$$f_2(\mathbf{q}) = -\frac{1}{2N}\widehat{\psi^2}(\mathbf{q}), \qquad f_3(\mathbf{q}) = -\frac{i}{6N^{3/2}}\widehat{\psi^3}(\mathbf{q}), \qquad f_4(\mathbf{q}) = \frac{1}{24N^2}\Big(\widehat{\psi^4}(\mathbf{q}) - 6\,\widehat{\psi^2}(\mathbf{q})\widehat{\psi^2}(0)\Big).$$

*Order $O(N^{-1})$.* Only $N\mathbb{E}_0[f_2(\mathbf{q}) f_2(-\mathbf{q})] = \frac{1}{4N}\mathbb{E}_0[\widehat{\psi^2}(\mathbf{q})\widehat{\psi^2}(-\mathbf{q})]$ contributes. Since $\mathbf{q} \neq 0$, no self-contraction is allowed; both of the 2 pairings between the two legs of $f_2(\mathbf{q})$ and the two legs of $f_2(-\mathbf{q})$ yield $w_L^{*2}(\mathbf{q})$, giving $\frac{1}{2N} w_L^{*2}(\mathbf{q})$. (As a sanity check, for $\mathbf{q} \in \mathcal{K}_L$, $f_1(\mathbf{q}) = i\psi_{\mathbf{q}}/\sqrt{N}$ gives $N\mathbb{E}_0[f_1(\mathbf{q})f_1(-\mathbf{q})] = -1$, so $S_{N,L,0}(\mathbf{q}) = 1 - 1 = 0$.)

*Order $O(N^{-2})$.* By parity ($\psi \mapsto -\psi$), all $O(N^{-3/2})$ terms vanish. The connected $O(N^{-2})$ terms in $(N-1)\mathbb{E}_0[F_{\mathbf{q}} F_{-\mathbf{q}} e^{\mathcal{V}}]_c$ are:
- **Prefactor $(N-1) - N$:** $-\frac{1}{2N^2} w_L^{*2}(\mathbf{q})$.
- **$N\mathbb{E}_0[f_3(\mathbf{q}) f_3(-\mathbf{q})]_c$:** Prefactor $-\frac{1}{36N^2}$. No self-contraction survives (it would leave $\widehat{\psi}(\mathbf{q}) = 0$). All $3! = 6$ bijective pairings give $w_L^{*3}(\mathbf{q})$, yielding $-\frac{1}{6N^2} w_L^{*3}(\mathbf{q})$.
- **$2N\mathbb{E}_0[f_4(\mathbf{q}) f_2(-\mathbf{q})]_c$:** Prefactor $-\frac{1}{24N^2}$. In $\widehat{\psi^4}(\mathbf{q})\widehat{\psi^2}(-\mathbf{q})$, choosing and pairing 2 legs with $f_2(-\mathbf{q})$ and self-contracting the other 2 gives $12\,(2M)\,w_L^{*2}(\mathbf{q})$. In $-6\widehat{\psi^2}(\mathbf{q})\widehat{\psi^2}(0)\widehat{\psi^2}(-\mathbf{q})$, self-contracting $\widehat{\psi^2}(0)$ gives $-12\,(2M)\,w_L^{*2}(\mathbf{q})$ (exact cancellation), while bridging $\widehat{\psi^2}(\mathbf{q})$ and $\widehat{\psi^2}(-\mathbf{q})$ through $\widehat{\psi^2}(0)$ gives $-6 \cdot 8\,w_L^{*2}(\mathbf{q}) = -48\,w_L^{*2}(\mathbf{q})$. Total: $+\frac{2}{N^2} w_L^{*2}(\mathbf{q})$.
- **$2N\mathbb{E}_0[f_3(\mathbf{q}) f_2(-\mathbf{q})\mathcal{V}_3]_c$:** Prefactor $2\cdot(-\frac{i}{6})(-\frac{1}{2})(-\frac{i}{6})N^{-2} = +\frac{1}{36N^2}$. With $A = \widehat{\psi^3}(\mathbf{q})$, $B = \widehat{\psi^2}(-\mathbf{q})$, $C = \widehat{\psi^3}(0)$: no self-contractions are possible (at $A$ leaves $\widehat{\psi}(\mathbf{q})=0$, at $B$ leaves $\delta_{\mathbf{q},0}=0$, at $C$ leaves a zero-momentum leg and $w_L(0)=0$). The unique edge-count solution is $(e_{AB}, e_{BC}, e_{AC}) = (1, 1, 2)$, with $3 \cdot 2 \cdot 3 \cdot 2 = 36$ pairings and momentum sum $T_L(\mathbf{q})$. Total: $+\frac{1}{N^2} T_L(\mathbf{q})$.
- **$N\mathbb{E}_0[f_2(\mathbf{q}) f_2(-\mathbf{q})\mathcal{V}_4]_c$:** Prefactor $+\frac{1}{96N^2}$. With $A = \widehat{\psi^2}(\mathbf{q})$, $B = \widehat{\psi^2}(-\mathbf{q})$:
  - From $\widehat{\psi^4}(0)$: (a) no self-contraction gives $e_{AC}=e_{BC}=2$, with $\binom{4}{2}2!2! = 24$ pairings and sum $[w_L^{*2}(\mathbf{q})]^2$, contributing $+\frac{1}{4N^2}[w_L^{*2}(\mathbf{q})]^2$; (b) one self-contraction gives $e_{AB}=e_{AC}=e_{BC}=1$, with $6\cdot 2\cdot 2\cdot 2 = 48$ pairings and sum $(2M)\,w_L^{*2}(\mathbf{q})$.
  - From $-3\,C_1 C_2 = -3[\widehat{\psi^2}(0)]^2$: (a) one factor self-contracts and the other bridges $A, B$: $-3\cdot 2\cdot 8\,(2M)\,w_L^{*2}(\mathbf{q}) = -48\,(2M)\,w_L^{*2}(\mathbf{q})$ (cancels (b) exactly!); (b) both $C_1, C_2$ connect one leg to $A$ and one to $B$: $-3\cdot 2\cdot 2\cdot 2\cdot 2 = -48\,w_L^{*2}(\mathbf{q})$; (c) one edge connects $C_1$ to $C_2$, the other leg of $C_1$ joins $A$ (or $B$), $C_2$ joins $B$ (or $A$), and $A$ joins $B$: $-3\cdot 2\cdot 2\cdot 2\cdot 2\cdot 2 = -96\,w_L^{*2}(\mathbf{q})$. Total single-sum contribution: $\frac{-48-96}{96N^2} w_L^{*2}(\mathbf{q}) = -\frac{3}{2N^2} w_L^{*2}(\mathbf{q})$.
- **$\frac{N}{2}\mathbb{E}_0[f_2(\mathbf{q}) f_2(-\mathbf{q})\mathcal{V}_3^2]_c$:** Prefactor $\frac{1}{2}\cdot\frac{1}{4}\cdot(-\frac{1}{36})N^{-2} = -\frac{1}{288N^2}$. With $A = \widehat{\psi^2}(\mathbf{q})$, $B = \widehat{\psi^2}(-\mathbf{q})$, $C, D = \widehat{\psi^3}(0)$, no self-contractions are permitted, so degree equations enforce $e_{CD} = e_{AB} + 1$.
  - $e_{AB}=2, e_{CD}=3$ is disconnected.
  - $e_{AB}=1, e_{CD}=2$ gives $(e_{AC}=e_{BD}=1)$ or $(e_{AD}=e_{BC}=1)$ (2 choices), each with $2\cdot 3\cdot 2\cdot 3\cdot 2 = 72$ pairings (144 total) and momentum sum $T_L(\mathbf{q})$, contributing $-\frac{1}{2N^2} T_L(\mathbf{q})$.
  - $e_{AB}=0, e_{CD}=1$: either $(e_{AC}=e_{BD}=2)$ (or swapped), forcing momentum $\mathbf{q}$ on edge $CD$ and hence $w_L(\mathbf{q}) = 0$; or the diamond graph $e_{AC}=e_{AD}=e_{BC}=e_{BD}=e_{CD}=1$, with $(2\cdot 3\cdot 3)(2\cdot 2\cdot 2)(1) = 144$ pairings and momentum sum $D_L(\mathbf{q})$, contributing $-\frac{1}{2N^2} D_L(\mathbf{q})$.

Summing all terms, the single-sum coefficient is $(-\frac{1}{2} + 2 - \frac{3}{2}) = 0$, the $T_L$ coefficient is $(1 - \frac{1}{2}) = +\frac{1}{2}$, and we obtain Eq. (3) identically for every $d$, every $\mathcal{K}_L$, and every $\mathbf{q} \notin \mathcal{K}_L \cup \{0\}$. (Note: this is verified to machine precision $0.0\times 10^0$ against brute-force Wick contractions on 1D $M=1,2,3$ and 2D $M=4$ in `wick_check.py`.)

*Proof of part 4 (all-orders shell theorem).* Let $n \ge 2$ be minimal with $\mathbf{q} \in \mathcal{K}_L^{\oplus n}$. Then $\widehat{\psi^m}(\pm\mathbf{q}) = 0$ identically for all $1 \le m \le n - 1$, so $F_{\pm\mathbf{q}}(\psi) = \frac{i^n}{n! N^{n/2}} \widehat{\psi^n}(\pm\mathbf{q}) + O_{M,n}(N^{-(n+1)/2}(1+\|\psi\|)^C)$ (multiplying by $I_0^{-1} = 1 + O(N^{-1})$ cannot create lower-order terms). Hence
$$(N-1)\frac{\mathbb{E}_0[F_{\mathbf{q}} F_{-\mathbf{q}}\,e^{\mathcal{V}}]}{\mathbb{E}_0[e^{\mathcal{V}}]} = \frac{(-1)^n}{(n!)^2 N^{n-1}}\mathbb{E}_0\!\big[\widehat{\psi^n}(\mathbf{q})\widehat{\psi^n}(-\mathbf{q})\big] + O_{M,L}(N^{-n}),$$
since the $O(N^{-n+1/2})$ cross-term is odd in $\psi$ and vanishes. No self-contraction can occur inside $\widehat{\psi^n}(\mathbf{q})$, because removing two opposite momenta $\mathbf{k}, -\mathbf{k}$ would leave $n-2$ momenta in $\mathcal{K}_L$ summing to $\mathbf{q}$, contradicting minimality of $n$. Therefore all nonzero Wick contractions pair the $n$ legs of $\widehat{\psi^n}(\mathbf{q})$ bijectively with the $n$ legs of $\widehat{\psi^n}(-\mathbf{q})$ in $n!$ identical ways, yielding Eq. (4). $\square$

---

## 4. Continuum Limit and Comparison to Equilibrium Hard Spheres

Now take the sequential continuum limit: let $V = |F_L| \to \infty$ (so $M_L \sim V v_d K^d / [2(2\pi)^d]$) and write $1/N = \frac{2d\chi}{v_d K^d} \cdot \frac{(2\pi)^d}{V} \big(1 + o(1)\big)$, where $\chi = v_d K^d / [2d(2\pi)^d \rho] \to 0^+$ is taken after $N \to \infty$. Each discrete sum $\frac{1}{N}\sum_{\mathbf{k}\in\mathcal{K}_L}$ becomes the Riemann integral $\varepsilon \int_{\mathbb{R}^d} w(\mathbf{k})\,d\mathbf{k}$, where
$$w(\mathbf{k}) = \mathbf{1}_{|\mathbf{k}| < K}, \qquad \varepsilon \equiv \frac{2d\chi}{v_d K^d}.$$
Let $C_n(\mathbf{q}) = w^{*n}(\mathbf{q})$, $T(\mathbf{q}) = \int w(\mathbf{k}) w(\mathbf{q}-\mathbf{k}) C_2(\mathbf{q}-\mathbf{k})\,d\mathbf{k}$, and $D(\mathbf{q}) = \int w(\mathbf{k}_1) w(\mathbf{q}-\mathbf{k}_1) w(\mathbf{k}_2) w(\mathbf{q}-\mathbf{k}_2) w(\mathbf{k}_1-\mathbf{k}_2)\,d\mathbf{k}_1 d\mathbf{k}_2$. Note $C_2(\mathbf{q}) = \mathrm{Vol}(B_K(0)\cap B_K(\mathbf{q})) = v_d K^d\,\alpha_d(|\mathbf{q}|; K)$.

### 4.1. Exact match at $O(\chi)$ and unique determination of $b_d$

For $|\mathbf{q}| > K$, Theorem 2 gives the exact $O(\chi)$ term
$$S_\chi(\mathbf{q}) = 1 + \frac{\varepsilon}{2} C_2(\mathbf{q}) + \Delta S_2(\mathbf{q})\,\chi^2 + O(\chi^3) = 1 + d\,\alpha_d(|\mathbf{q}|; K)\,\chi + \Delta S_2(\mathbf{q})\,\chi^2 + O(\chi^3). \tag{6}$$
For equilibrium hard spheres of diameter $K$ at packing fraction $\eta = \rho_{\mathrm{HS}} v_d (K/2)^d$ (so $\rho_{\mathrm{HS}} = 2^d \eta / (v_d K^d)$), the Mayer bond is $f(\mathbf{r}) = -\Theta(K - |\mathbf{r}|) = -w(\mathbf{r})$, and the standard Mayer expansion for $r > K$ gives
$$g_2^{\mathrm{HS}}(r; \eta) = 1 + \rho_{\mathrm{HS}} C_2(r) + \rho_{\mathrm{HS}}^2\!\left[-C_3(r) + \frac{1}{2} C_2(r)^2 + 2 T(r) - \frac{1}{2} D(r)\right] + O(\eta^3). \tag{7}$$
(The three $O(\rho_{\mathrm{HS}}^2)$ graph types on roots $\{1,2\}$ and field vertices $\{3,4\}$ with no $(1,2)$ edge are: the 3-bond path $1$-$3$-$4$-$2$ [coeff $1$, sign $(-1)^3$]; parallel paths $1$-$3$-$2, 1$-$4$-$2$ [coeff $1/2$, sign $+1$]; the triangle-with-edge [coeff $2$, sign $+1$]; and the diamond $K_4 \setminus \{12\}$ [coeff $1/2$, sign $(-1)^5$].)

Matching Eq. (6) with Eq. (7) at $O(\chi)$ forces $\rho_{\mathrm{HS}} = \varepsilon/2$, i.e., $2^d \eta = d\chi$, so there is a **unique** constant
$$b_d = \frac{d}{2^d} \qquad \Longleftrightarrow \qquad \eta = \frac{d}{2^d}\chi, \qquad \widehat{\varphi} \equiv \frac{2^d \eta}{d} = \chi. \tag{8}$$

| $d$ | $\alpha_d(1;1)$ | $d\,\alpha_d(1;1)$ | $b_d = d/2^d$ | $b_{\mathrm{TZS}}(d) = [2^d\alpha_d(1;1)]^{-1}$ | $b_{\mathrm{TZS}}(d)/b_d$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.50000000 | 0.50000000 | 0.50000000 | 1.00000000 | 2.00000 |
| 2 | 0.39100222 | 0.78200444 | 0.50000000 | 0.63938256 | 1.27877 |
| 3 | 0.31250000 | 0.93750000 | 0.37500000 | 0.40000000 | 1.06667 |
| 4 | 0.25317000 | 1.01267998 | 0.25000000 | 0.24686970 | 0.98748 |
| 6 | 0.17047066 | 1.02282396 | 0.09375000 | 0.09165800 | 0.97769 |
| 8 | 0.11730680 | 0.93845442 | 0.03125000 | 0.03329943 | 1.06558 |
| 12 | 0.05769884 | 0.69238610 | 0.00292969 | 0.00423129 | 1.44428 |
| 20 | 0.01511792 | 0.30235833 | 0.00001907 | 0.00006308 | 3.30733 |

This table (reproduced by `analytic_tables.py`) also explains why arXiv:1503.06436 saw close numerical agreement in $d=3$ ($b_{\mathrm{TZS}}/b_3 = 1.067$) while missing the exact factor-of-2 discrepancy visible in the $d=1$ curves of arXiv:1508.04749 Figs. 9(a)–(c) (where $d=1, 2, 3$ are plotted together in each panel).

### 4.2. Exact failure at $O(\chi^2)$ and all-orders shell ratios in every $d \ge 1$

Substituting $\rho_{\mathrm{HS}} = \varepsilon/2$ into Eq. (7) and subtracting from Theorem 2(3) gives:
$$\Delta S_2(\mathbf{q})\,\chi^2 = \varepsilon^2\!\left[-\frac{1}{6} C_3(\mathbf{q}) + \frac{1}{4} C_2(\mathbf{q})^2 + \frac{1}{2} T(\mathbf{q}) - \frac{1}{2} D(\mathbf{q})\right],$$
$$\Delta g_2^{\mathrm{HS},(2)}(\mathbf{q}; b_d\chi)\,\chi^2 = \varepsilon^2\!\left[-\frac{1}{4} C_3(\mathbf{q}) + \frac{1}{8} C_2(\mathbf{q})^2 + \frac{1}{2} T(\mathbf{q}) - \frac{1}{8} D(\mathbf{q})\right],$$
$$\Big[\Delta S_2(\mathbf{q}) - \Delta g_2^{\mathrm{HS},(2)}(\mathbf{q}; b_d\chi)\Big]\chi^2 = \varepsilon^2\!\left[\frac{1}{12} C_3(\mathbf{q}) + \frac{1}{8} C_2(\mathbf{q})^2 - \frac{3}{8} D(\mathbf{q})\right]. \tag{9}$$
The triangle-with-edge term $T(\mathbf{q})$ cancels identically, while chain, parallel, and diamond diagrams fail with ratios $2/3$, $2$, and $4$ respectively.

**Failure cannot be repaired by reparameterizing $\eta(\chi)$ or changing closures.**
1. On the second shell $2K < |\mathbf{q}| < 3K$, both $C_2(\mathbf{q}) = 0$ and $D(\mathbf{q}) = 0$, while $C_3(\mathbf{q}) > 0$ strictly. Thus
   $$\frac{\Delta S_2(\mathbf{q})}{\Delta g_2^{\mathrm{HS},(2)}(|\mathbf{q}|; b_d\chi)} = \frac{2}{3} \qquad (2K < |\mathbf{q}| < 3K,\; \forall d \ge 1).$$
   Replacing $\eta = b_d\chi$ by any smooth function $\eta_d(\chi) = b_d\chi + c_d\chi^2 + \cdots$ shifts $\Delta g_2^{\mathrm{HS},(2)}$ only by $2^d c_d\,\alpha_d(|\mathbf{q}|; K)$, which vanishes identically on $2K < |\mathbf{q}| < 3K$.
2. Both the Percus–Yevick (exact in $d=1$) and hypernetted-chain closures reproduce the exact 3-bond chain $-C_3$ at $O(\rho_{\mathrm{HS}}^2)$ (HNC omits only the diamond/bridge diagram $-D/2$, while PY omits both $+C_2^2/2$ and $-D/2$, which cancel in $d=1$; all of these vanish identically on $2K < |\mathbf{q}| < 3K$), so they fail identically with ratio $2/3$ on $2K < |\mathbf{q}| < 3K$.
3. **Implied Ornstein–Zernike direct correlation function:** Writing $\tilde{H} = \tilde{C} + \rho_{\mathrm{HS}} \tilde{H} * \tilde{C}$ (the corrected OZ normalization in Sec. 3.1 of arXiv:2009.00123) and expanding $\tilde{C} = \tilde{C}_0 + \rho_{\mathrm{HS}}\tilde{C}_1 + \rho_{\mathrm{HS}}^2\tilde{C}_2 + \cdots$ with $\tilde{C}_0 = -w$, $\tilde{C}_1 = -w C_2$, on $2K < |\mathbf{k}| < 3K$ we have $\tilde{C}_0 * \tilde{H}_1 = -C_3$ and $\tilde{C}_1 * \tilde{H}_0 = 0$. Therefore the exact stealthy structure factor forces a strictly positive $O(\chi^2)$ tail
   $$\tilde{C}(\mathbf{k}) = +\frac{1}{3}\rho_{\mathrm{HS}}^2 C_3(\mathbf{k}) + O(\chi^3) = +\frac{\varepsilon^2}{12} C_3(\mathbf{k}) + O(\chi^3) \qquad (2K < |\mathbf{k}| < 3K),$$
   whereas for equilibrium hard spheres $c^{\mathrm{HS}}(r) = O(\rho_{\mathrm{HS}}^3)$ on $2K < r < 3K$.
4. **All shells $n \ge 2$:** For equilibrium hard spheres, any Mayer graph contributing on $(n-1)K < r < nK$ must contain a path of at least $n$ bonds; at the leading order $O(\rho_{\mathrm{HS}}^{n-1})$ ($n-1$ field vertices), the unique graph is the simple chain $1$-$3$-$\cdots$-$(n+1)$-$2$, contributing $(-1)^n \rho_{\mathrm{HS}}^{n-1} C_n(\mathbf{q}) = (-1)^n 2^{-(n-1)} \varepsilon^{n-1} C_n(\mathbf{q})$. Comparing with Theorem 2(4) gives
   $$\frac{\Delta S_{n-1}(\mathbf{q})}{\Delta g_2^{\mathrm{HS},(n-1)}(|\mathbf{q}|; b_d\chi)} = \frac{2^{n-1}}{n!} \qquad \big((n-1)K < |\mathbf{q}| < nK,\; \forall n \ge 2,\; \forall d \ge 1\big), \tag{10}$$
   evaluating to $1, \tfrac{2}{3}, \tfrac{1}{3}, \tfrac{2}{15}, \dots$ for $n = 2, 3, 4, 5, \dots$ — decaying super-exponentially relative to hard spheres.

### 4.3. Exact closed-form expressions in $d = 1$ and numerical values in $d = 2, 3, 4$

In $d = 1$ with $K = 1$ and $x = |k|/K$ ($\varepsilon = \chi$), we have $C_2(x) = (2-x)_+$, $C_3(x) = (3-x)^2/2$ for $1 \le x \le 3$, $T(x) = (2-x)(4-x)/2$ for $1 \le x \le 2$ (and $0$ for $x \ge 2$), and $D(x) = (2-x)^2 = C_2(x)^2$ for $1 \le x \le 2$ (since $k_1, k_2 \in [x-1, 1]$ implies $|k_1 - k_2| \le 2 - x \le 1$ automatically; $D(x) = 0$ for $x \ge 2$). Substituting into Eq. (9) yields:
$$\Delta S_1(x) = \begin{cases} 1 - \dfrac{x}{2}, & 1 < x < 2, \\[4pt] 0, & x \ge 2, \end{cases} \qquad \Delta S_2(x) = \begin{cases} \dfrac{1}{4} - \dfrac{x^2}{12}, & 1 < x < 2, \\[6pt] -\dfrac{(3-x)^2}{12}, & 2 < x < 3, \\[4pt] 0, & x \ge 3. \end{cases} \tag{11}$$
For comparison, the exact 1D Tonks gas at $\eta = \chi/2$ has
$$\Delta g_2^{\mathrm{HS},(2)}(x; \chi/2) = \begin{cases} \dfrac{x^2 - 6x + 7}{8}, & 1 < x < 2, \\[6pt] -\dfrac{(3-x)^2}{8}, & 2 < x < 3, \\[4pt] 0, & x \ge 3. \end{cases}$$
On $(1, 2)$, $\Delta S_2(x)$ and $\Delta g_2^{\mathrm{HS},(2)}(x; \chi/2)$ even have opposite concavity ($-1/6$ vs. $+1/4$), and at $x = 1^+, 3/2, 2$ take values $(\tfrac{1}{6}, \tfrac{1}{16}, -\tfrac{1}{12})$ vs. $(\tfrac{1}{4}, \tfrac{1}{32}, -\tfrac{1}{8})$.

Exact 1D consequences (`analytic_tables.py`, for $K = 1$):
- **Pair correlation at the origin** (from $g_2(0) = 1 - 2\chi + 2\chi\int_1^\infty [S_\chi(x)-1]\,dx$):
  $$g_2(0) = 1 - 2\chi + \frac{1}{2}\chi^2 + \frac{1}{18}\chi^3 + O(\chi^4)$$
  (whereas the Tonks gas satisfies $\int_1^\infty [g_2^{\mathrm{Tonks}}(x;\chi/2)-1]\,dx = \chi/4$ identically to all orders, giving zero $\chi^3$ term).
- **Rescaled order metric** $\widehat{\tau} = \chi^2 + \chi^2 \int_1^\infty [S_\chi(x)-1]^2\,dx$ (in the normalization of arXiv:2404.16819):
  $$\widehat{\tau} = \chi^2 + \frac{1}{12}\chi^4 + \frac{7}{144}\chi^5 + O(\chi^6)$$
  (vs. Tonks $\chi^2 + \frac{1}{12}\chi^4 + \frac{5}{96}\chi^5 + O(\chi^6)$).
- **Real-space total correlation function** $h(r) = 2\chi\int_0^\infty [S_\chi(x)-1]\cos(xr)\,dx$:
  $$h(r) = -2\chi\frac{\sin r}{r} + \chi^2\frac{-r\sin r + \cos r - \cos(2r)}{r^2} + \chi^3\frac{-r^2\sin r + r(\cos r - 3\cos(2r)) - \sin r + \sin(3r)}{3r^3} + O(\chi^4).$$
- **Continuum $d = 2, 3, 4$ values** (500k-sample Monte Carlo ball integration, $K = 1$, from `data/analytic_tables.txt`, with MC standard errors computed at the same sample size and seed `2026`):
  - $d = 2$: at $x=1.50$, $\Delta S_1 = +0.2886$, $\Delta S_2^{\mathrm{SHU}} = +0.0624 \pm 0.0024$ vs. $\Delta S_2^{\mathrm{HS}} = -0.0756 \pm 0.0023$ (opposite sign, difference $+0.1380 \pm 0.0012$); at $x=2.25$, $-0.0615 \pm 0.0006$ vs. $-0.0923 \pm 0.0008$ (ratio $2/3$).
  - $d = 3$: at $x=1.50$, $\Delta S_1 = +0.2578$, $\Delta S_2^{\mathrm{SHU}} = -0.0225 \pm 0.0038$ vs. $\Delta S_2^{\mathrm{HS}} = -0.2503 \pm 0.0040$ (difference $+0.2278 \pm 0.0018$); at $x=2.25$, $-0.0466 \pm 0.0007$ vs. $-0.0699 \pm 0.0011$ (ratio $2/3$).
  - $d = 4$: at $x=1.25$, $\Delta S_1 = +0.5337$, $\Delta S_2^{\mathrm{SHU}} = +0.2293 \pm 0.0079$ vs. $\Delta S_2^{\mathrm{HS}} = -0.1308 \pm 0.0076$ (opposite sign, difference $+0.3601 \pm 0.0041$); at $x=2.25$, $-0.0289 \pm 0.0008$ vs. $-0.0433 \pm 0.0012$ (ratio $2/3$).

---

## 5. Numerical Verification and Convergence Tables

All numerical checks are reproduced by `bash submission/PC-002951/run_all.sh` on a single CPU thread (`OMP_NUM_THREADS=1`).

### 5.1. Exact symbolic Wick contractions and $M=1$ Bessel expansion (`wick_check.py`)

Brute-force Wick evaluation of Eq. (5) confirms Theorem 2(2)–(3) to machine precision ($\le 4.4\times 10^{-16}$) on every mode of 1D $M=1,2,3$ and 2D square-box $M=4$ ($|\mathbf{k}|^2 \le 2$), including $S(\mathbf{q}) = 0 + 0/N$ for all $\mathbf{q} \in \mathcal{K}_L$ and exact cancellation of the single-sum $w_L^{*2}/N^2$ term. Symbolic expansion of the exact 1D $M=1$ integral ($I_0(r) = J_0(r)$, $I_q I_{-q} = (-1)^q J_q(r)^2$) confirms:
$$S(1) = 0,\quad S(2) = 1 + \frac{1}{2N} + \frac{1}{4N^2} + O(N^{-3}),\quad S(3) = 1 - \frac{1}{6N^2} + O(N^{-3}),$$
$$S(4) = 1 + \frac{1}{24N^3} + O(N^{-4}),\quad S(5) = 1 - \frac{1}{120N^4} + O(N^{-5}).$$

### 5.2. Exact non-perturbative $d = 1, M = 1$ Bessel quadrature (`analytic_tables.py`)

Conditioning on two particles at angle difference $t$ gives the exact finite-$N$ formula $S(q) = 1 + (N-1)\frac{\int_0^\pi \cos(qt)\,p_{N-2}(2\cos(t/2))\,dt}{\int_0^\pi p_{N-2}(2\cos(t/2))\,dt}$, with $p_n(R) = (2\pi)^{-1}\int_0^\infty r J_0(r)^n J_0(rR)\,dr$ (computed on $r\in[0,40]$, 20001 points; residual $S(1) \sim 10^{-6}$–$10^{-5}$ reflects trapezoid truncation):

| $N$ | $S(2) - 1$ (exact) | $\frac{1}{2N} + \frac{1}{4N^2}$ | $S(3) - 1$ (exact) | $-\frac{1}{6N^2}$ |
|---:|---:|---:|---:|---:|
| 6* | $+0.521641$ | $+0.090278$ | $-0.367076$ | $-0.004630$ |
| 8 | $+0.155642$ | $+0.066406$ | $-0.090261$ | $-0.002604$ |
| 10 | $+0.070778$ | $+0.052500$ | $-0.020982$ | $-0.001667$ |
| 12 | $+0.047128$ | $+0.043403$ | $-0.005235$ | $-0.001157$ |
| 16 | $+0.032380$ | $+0.032227$ | $-0.000831$ | $-0.000651$ |
| 20 | $+0.025635$ | $+0.025625$ | $-0.000432$ | $-0.000417$ |
| 40 | $+0.012657$ | $+0.012656$ | $-0.000105$ | $-0.000104$ |
| 100 | $+0.005025$ | $+0.005025$ | $-0.000017$ | $-0.000017$ |

\*At $N = 6$, $I_0^4 = J_0^4 \notin L^1(\mathbb{R}^2)$ (logarithmic divergence at $t = \pi, R = 0$), so the $N = 6$ row is a finite-cutoff ($r \le 40$) value sensitive to truncation (doubling $r \le 40 \to 80$ shifts $S(2)-1$ by $\sim 2.6\%$, as noted in independent verification). All $N \ge 8$ rows converge cleanly. The large excess at $N=8,10,12$ decays geometrically as $\sim (0.45)^N$ (originating from the secondary extremum $J_0(3.8317) = -0.4028$), illustrating why non-perturbative control of large-$\lambda$ regions is nontrivial at moderate $N/M$.

### 5.3. Control-variate Hubbard–Stratonovich verification in $d = 1, 2, 3$ (`hs_verify_1d.py`, `hs_verify_nd.py`)

Evaluating Eq. (1) directly via importance sampling from $\mu_0$ with FFT quadrature and the exact Gaussian control variate $f_2(\mathbf{q})f_2(-\mathbf{q})$ yields $c_{2,\mathrm{meas}}(\mathbf{q}) \equiv N^2[S(\mathbf{q}) - 1 - w_L^{*2}(\mathbf{q})/(2N)]$:

**1D, fixed $M = 10$ as $\chi \to 0$** (`data/hs_verify_1d.txt`, $10^5$ samples each, `ESS/ns` $= 0.949 \to 0.996$, verifying both $c_2^{\mathrm{SHU}}$ and the $n=4$ shell $w_L^{*4}/(24N)$ at $q = 31, 33, 35$):

| $q$ | $N=200$ ($\chi=0.0503$) | $N=400$ ($\chi=0.0251$) | $N=800$ ($\chi=0.0125$) | $c_2^{\mathrm{SHU}}$ | $c_2^{\mathrm{HS}}$ | $w_L^{*4}/(24N)$ ($N=200/400/800$) |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | $+19.665 \pm 2.437$ | $+18.827 \pm 1.785$ | $+18.851 \pm 1.865$ | $+17.500$ | $+23.750$ | $0$ |
| 15 | $+9.180 \pm 0.916$ | $+10.251 \pm 0.898$ | $+9.106 \pm 1.141$ | $+8.833$ | $+5.750$ | $0$ |
| 19 | $-2.336 \pm 0.400$ | $-1.125 \pm 0.305$ | $-3.034 \pm 0.501$ | $-2.500$ | $-8.250$ | $0$ |
| 21 | $-9.187 \pm 0.068$ | $-9.252 \pm 0.053$ | $-9.260 \pm 0.051$ | $-9.167$ | $-13.750$ | $0$ |
| 23 | $-6.063 \pm 0.047$ | $-6.052 \pm 0.027$ | $-6.031 \pm 0.035$ | $-6.000$ | $-9.000$ | $0$ |
| 25 | $-3.553 \pm 0.027$ | $-3.557 \pm 0.020$ | $-3.531 \pm 0.024$ | $-3.500$ | $-5.250$ | $0$ |
| 29 | $-0.462 \pm 0.003$ | $-0.484 \pm 0.006$ | $-0.500 \pm 0.005$ | $-0.500$ | $-0.750$ | $0$ |
| 31 | $+0.0458 \pm 0.0006$ | $+0.0234 \pm 0.0003$ | $+0.0116 \pm 0.0001$ | $0$ | $0$ | $+0.0458/+0.0229/+0.0115$ |
| 33 | $+0.0251 \pm 0.0003$ | $+0.0127 \pm 0.0001$ | $+0.0063 \pm 0.0001$ | $0$ | $0$ | $+0.0250/+0.0125/+0.0063$ |
| 35 | $+0.0117 \pm 0.0002$ | $+0.0060 \pm 0.0001$ | $+0.0029 \pm 0.0000$ | $0$ | $0$ | $+0.0117/+0.0058/+0.0029$ |

**1D, fixed $\chi \approx 0.05$, growing $N = 40, 100, 200, 400$** (rejecting `HS_2` by $57\sigma$ strictly inside $(2K,3K)$ and $113\sigma$ at the discrete $n=3$ boundary $q=2M+1$): at $N=400, M=20$ ($6\times 10^4$ samples, `ESS/ns` $= 0.854$), $q=21$ gives $+66.85 \pm 14.34$ (SHU $+68.33$, HS $+97.50$), $q=31$ gives $+23.83 \pm 6.03$ (SHU $+25.00$, HS $+10.00$), $q=41$ (discrete minimal-length $n=3$ boundary, $x = 2.000$) gives $-35.74 \pm 0.15$ (SHU $-35.00$, HS $-52.50$, $z_{\mathrm{HS}} = +112.8$), $q=46$ (strictly in $(2K,3K)$, $x = 2.244$) gives $-20.59 \pm 0.17$ (SHU $-20.00$, HS $-30.00$, $z_{\mathrm{HS}} = +57.0$), and $q=61$ ($n=4$ shell) gives $+0.166 \pm 0.003$.

**2D and 3D** (`data/hs_verify_nd.txt`, checking grid convergence $L=12 \to 16$ and $\chi \to 0$):
- $d=2, M=4, N=40, L=12$ ($\chi=0.0513$): $\mathbf{q}=(2,0)$ gives $+2.215 \pm 0.175$ (SHU $+2.250$, HS $+1.625$, $z_{\mathrm{HS}}=+3.37$); $(2,2)$ gives $+0.270 \pm 0.047$ (SHU $+0.250$, HS $-0.375$, $z_{\mathrm{HS}}=+13.85$); $(3,0)$ gives $-1.209 \pm 0.013$ (SHU $-1.167$, HS $-1.750$, $z_{\mathrm{HS}}=+41.97$); $(4,0)$ ($n=4$) gives $+0.0201 \pm 0.0005$ vs. $w_L^{*4}/(24N) = +0.0198$.
- $d=2, M=18, N=200, L=24$ ($\chi=0.0452$): $(5,3)$ gives $-10.62 \pm 2.50$ (SHU $-9.00$, HS $-21.00$, $z_{\mathrm{HS}}=+4.14$); $(7,0)$ gives $-11.08 \pm 0.17$ (SHU $-11.00$, HS $-16.50$, $z_{\mathrm{HS}}=+32.41$); $(10,0)$ ($n=4$) gives $+0.0691 \pm 0.0014$ vs. $+0.0688$.
- $d=3, M=13$ ($|\mathbf{k}|^2 \le 3$): at $N=90$, $L=12$ vs. $L=16$ agrees within errors ($(3,1,0)$: $-7.70\pm 0.13$ vs. $-7.94\pm 0.19$; $(3,2,0)$: $-3.78\pm 0.06$ vs. $-3.72\pm 0.09$). Increasing $N=90 \to 180 \to 360$ ($\chi = 0.0487 \to 0.0242 \to 0.0121$) drives the $O(\chi^3)$ residual linearly to zero:
  - $(3,0,0)$: $-8.895\pm 0.121 \to -8.557\pm 0.099 \to -8.298\pm 0.089$ (SHU $-8.167$, HS $-12.250$, $z_{\mathrm{HS}} = +44.61$ at $N=360$).
  - $(3,2,0)$: $-3.778\pm 0.061 \to -3.643\pm 0.054 \to -3.527\pm 0.044$ (SHU $-3.500$, HS $-5.250$, $z_{\mathrm{HS}} = +38.93$ at $N=360$).
  - $(4,0,0)$ ($n=4$): $+0.1825\pm 0.0045 \to +0.0874\pm 0.0018 \to +0.0426\pm 0.0008$ vs. $w_L^{*4}/(24N) = +0.1671 \to +0.0836 \to +0.0418$.

### 5.4. Independent particle-space canonical Langevin checks (`sim1d_langevin.c`, `sim_nd_langevin.c`)

To cross-check the Hubbard–Stratonovich identity and potential-shape independence directly in particle space, we ran BAOAB Langevin dynamics on $\Phi(\mathbf{r}^N) = \frac{1}{2}\sum_{m=1}^M v_m |\tilde{n}(\mathbf{k}_m)|^2$ at temperature $T = \frac{1}{2} N \varepsilon_t$ (so equipartition gives $\langle S(\mathbf{k}_m)\rangle = \varepsilon_t / v_m$ for constrained modes), using three potential shapes (`pot=0`: $v_m = 1$; `pot=1`: $v_m = K_{\max}^2 / |\mathbf{k}_m|^2$ equal-frequency preconditioning; `pot=2`: linear/radial tent).

**Exact non-perturbative check ($d=1, M=1, N=10, \varepsilon_t = 10^{-4}$):** `q=1` gives $S(1)=0.000100\pm 0.000001$ (matching exact finite-$T$ equipartition $\varepsilon_t = 10^{-4}$), while unconstrained modes agree with exact Bessel quadrature: `q=2`: $1.0576\pm 0.0271$ vs. $1.0708$ ($z=-0.49$); `q=3`: $0.9840\pm 0.0163$ vs. $0.9790$ ($z=+0.30$); `q=4`: $0.9973\pm 0.0132$ vs. $1.0086$ ($z=-0.86$); `q=5`: $0.9948\pm 0.0109$ vs. $0.9957$ ($z=-0.07$).

**1D convergence and potential-shape independence ($\chi \approx 0.10$, `data/langevin_summary.txt`):** Fitting $S(q) = 1 + A\,w_L^{*2}(q)/(2N)$ on the first shell ($w_L^{*2}(q) > 0$) tests $b_1 = 1/2$ ($A = 1$) against arXiv:1503.06436's $b_{\mathrm{TZS}}(1) = 1$ ($A = 2$):

| Run | $A = b_1 / 0.5$ | $\chi^2/\mathrm{dof}$ (SHU$_1$) | $\chi^2/\mathrm{dof}$ (SHU$_2$) | $\chi^2/\mathrm{dof}$ (`1503`) | $S(M+1)$ | $\max\text{rel. err }S_{\mathrm{in}}$ |
|:---|---:|---:|---:|---:|---:|---:|
| $N=40, M=4, \varepsilon_t=4\times 10^{-3}$, `pot=1` | $0.825 \pm 0.119$ | 0.56 | 0.66 | 12.59 | $1.0411 \pm 0.0089$ | 0.0070 |
| $N=40, M=4, \varepsilon_t=10^{-3}$, `pot=1` | $0.954 \pm 0.132$ | 0.42 | 0.40 | 8.27 | $1.0480 \pm 0.0098$ | 0.0051 |
| $N=40, M=4, \varepsilon_t=10^{-3}$, `dt/2`, `pot=1` | $0.953 \pm 0.131$ | 1.27 | 1.16 | 9.18 | $1.0570 \pm 0.0100$ | 0.0029 |
| $N=40, M=4, \varepsilon_t=10^{-3}$, `pot=0` (step) | $0.968 \pm 0.136$ | 0.70 | 0.73 | 7.91 | $1.0544 \pm 0.0101$ | 0.0058 |
| $N=40, M=4, \varepsilon_t=10^{-3}$, `pot=2` (tent) | $1.002 \pm 0.122$ | 0.96 | 0.89 | 9.39 | $1.0395 \pm 0.0091$ | 0.0098 |
| $N=40, M=4, \varepsilon_t=2.5\times 10^{-4}$, `pot=1` | $0.877 \pm 0.174$ | 1.09 | 1.10 | 6.25 | $1.0356 \pm 0.0131$ | 0.0037 |
| $N=20, M=2, \varepsilon_t=5\times 10^{-4}$, `pot=1` | $0.837 \pm 0.221$ | 0.43 | 0.54 | 7.24 | $1.0376 \pm 0.0130$ | 0.0042 |
| $N=80, M=8, \varepsilon_t=10^{-3}$, `pot=1` | $1.035 \pm 0.185$ | 2.11 | 2.07 | 3.81 | $1.0288 \pm 0.0168$ | 0.0193 |

All three potential shapes, all three temperatures ($\varepsilon_t = 4\times 10^{-3} \to 2.5\times 10^{-4}$), both time steps, and all three sizes ($N = 20, 40, 80$) agree with $A = 1$ ($b_1 = 1/2$) and strongly reject arXiv:1503.06436 ($A = 2$, $\chi^2/\mathrm{dof} = 3.8$–$12.6$). (At $N=80, M=8$, `chi2/dof` $= 2.1$ reflects shorter effective mixing at $\varepsilon_t = 10^{-3}$, consistent with the higher `max_rel_Sin` $= 0.0193$.)

**2D and 3D particle-space checks ($\chi \approx 0.10$, `pot=1`):**
- $d=2, N=20, M=4$ ($k^2 \le 2$, 26 unconstrained modes): $b_2/b_{\mathrm{true}} = 0.844 \pm 0.160$ (`1503`: $1.279$), $\chi^2/\mathrm{dof} = 0.76$ (SHU$_1$) vs. $1.01$ (`1503`).
- $d=2, N=90, M=18$ ($k^2 \le 10$, 62 unconstrained modes): $b_2/b_{\mathrm{true}} = 0.494 \pm 0.212$ (`1503`: $1.279$; $2.4\sigma$ from $1.000$ and $3.7\sigma$ from $1.279$), $\chi^2/\mathrm{dof} = 1.45$ (SHU$_1$) vs. $1.58$ (`1503`).
- $d=3, N=45, M=13$ ($k^2 \le 3$, 157 unconstrained modes): $b_3/b_{\mathrm{true}} = 1.090 \pm 0.183$ (`1503`: $1.067$), $\chi^2/\mathrm{dof} = 1.27$ (SHU$_1$) vs. $1.27$ (`1503`).

---

## 6. Weakest Step and Open Questions

1. **Order of limits / uniform-in-$N$ remainder (weakest step).** Our proof of Theorem 2 is completely rigorous for fixed $M$ (fixed box $F_L$) as $N \to \infty$, followed by $L \to \infty$ and $\chi \to 0^+$. The problem specifies taking $T \to 0^+$ at fixed $(N,L)$, then $N, L \to \infty$ at fixed $\rho$ (hence fixed $\chi > 0$), and *then* expanding in small $\chi > 0$. Controlling the remainder uniformly in $N$ at fixed small $\chi > 0$ fails under the naive $L^1$ bound of Theorem 1 (since $N_0(M,d) \gg M/(d\chi)$ for large $M$, and for special directions like $\phi_*(x) = (1-\cos x)^M - c_0$, $|I_0(R\omega_*)| \sim R^{-1/(2M)}$). Closing this gap rigorously requires either a real-space Mayer/cluster expansion of the band-limited field $\phi(\mathbf{r})$ or a coarea/stratification integrability bound on the singular locus $\Sigma \subset \mathcal{M}$. (Note in $d=1$ that at the $(M+1)$-site periodic crystal, $\det(DG\,DG^T)^{-1/2}$ scales heuristically as $r^{-(M-1)}$ against a normal radial measure $r^{N-2M-2}\,dr$, suggesting integrability breaks down at $N = 3M$, i.e., $\chi = 1/3$ — the Fan–Percus–Stillinger order–disorder transition.)
2. **Boundary shell $|\mathbf{k}| = K$.** If a periodic box places lattice vectors on $|\mathbf{k}| = K$ with $\widehat{v}(K) > 0$, they enter $\mathcal{C}_L$ and contribute $O(L^{-1})$ to the Riemann sums as $L \to \infty$, leaving all continuum expressions unchanged.
3. **Particle-space resolution of $O(\chi^2)$:** While the exact Hubbard–Stratonovich sampler resolves the $O(\chi^2)$ failure by $>40\sigma$–$113\sigma$ in $d=1,2,3$ and is directly cross-checked against particle-space Langevin MD at $O(1)$, $O(\chi)$, and non-perturbative $M=1, N=10$, a pure particle-space Langevin run resolving the $O(\chi^2)$ term to $>5\sigma$ at small $\chi$ was not attempted because $S(\mathbf{q})$ has single-sample variance $O(1)$ (requiring $\gtrsim 10^8$ independent configurations).
4. **High-$\chi$ / $d \to \infty$ behavior:** Determining the radius of convergence in $\chi$ of the series in fixed $d$ (e.g., whether $\chi = 1/3$ in $d=1$ and $\chi = 1/2$ in $d \ge 2$ limit convergence) and checking whether the $d \to \infty$ limit renders all $\Delta S_k$ ($k \ge 1$) exponentially small uniformly in $\chi$ remain open.

## 7. Reproduction Commands

```bash
cd submission/PC-002951
bash run_all.sh
```

Files in `submission/PC-002951/`: `sim1d_langevin.c`, `sim_nd_langevin.c`, `wick_check.py`, `analytic_tables.py`, `hs_verify_1d.py`, `hs_verify_nd.py`, `summarize_langevin.py`, `run_all.sh`, and `data/` containing all outputs. Total runtime is ~2 minutes on 1 CPU core with `OMP_NUM_THREADS=1`.
