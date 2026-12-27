# PC-006212: Exact Characterization of When Multiple Passes Strictly Lower Inelastic Damage in Continuous Grayscale Quantum Electron Microscopy

## Summary of Main Results

We characterize when multiple passes strictly lower the expected inelastic dose in the local single-electron model of PC-006212 at any fixed working point $(T, \phi) \in (0, 1) \times [0, 2\pi)$ and any positive-definite target covariance matrix
$$\Sigma = \begin{pmatrix} \sigma_{TT} & \sigma_{T\phi} \\ \sigma_{T\phi} & \sigma_{\phi\phi} \end{pmatrix} \succ 0, \qquad \rho \equiv \frac{\sigma_{T\phi}}{\sqrt{\sigma_{TT}\sigma_{\phi\phi}}} \in (-1, 1),$$
for locally unbiased estimators $(\hat{T}, \hat{\phi})$ obeying $\mathrm{Cov}(\hat{T}, \hat{\phi}) \preceq \Sigma$, using independent single-electron inputs, single-electron readout (with all inelastic loss events merged into one recorded `loss` outcome), and arbitrary classical feedback between inputs.

Define the ultimate diagonal quantum-limit normalized precision matrix and its rescaling:
$$G^{\mathrm{QL}}(T) \equiv \begin{pmatrix} \dfrac{1}{T(1-T)^2} & 0 \\[8pt] 0 & \dfrac{4T}{(1-T)^2} \end{pmatrix}, \qquad D_{\mathrm{QL}}(T) \equiv \big(G^{\mathrm{QL}}\big)^{-1/2} = \mathrm{diag}\!\left(\sqrt{T}(1-T),\; \frac{1-T}{2\sqrt{T}}\right),$$
the normalized Fisher-information-per-inelastic-event matrix $\tilde{G} \equiv D_{\mathrm{QL}} (F/d) D_{\mathrm{QL}}$, and the normalized target precision matrix $\tilde{K} \equiv D_{\mathrm{QL}} \Sigma^{-1} D_{\mathrm{QL}}$. Parameterize $\tilde{K}$ in Bloch coordinates as
$$\tilde{K} = \frac{\mathrm{Tr}(\tilde{K})}{2}\begin{pmatrix} 1 + \kappa_u & \kappa_v \\ \kappa_v & 1 - \kappa_u \end{pmatrix}, \qquad \kappa_u = \frac{\tilde{k}_{11}-\tilde{k}_{22}}{\mathrm{Tr}(\tilde{K})},\quad \kappa_v = \frac{2\tilde{k}_{12}}{\mathrm{Tr}(\tilde{K})}, \quad \kappa_u^2 + \kappa_v^2 < 1.$$

Our exact results are:

1. **Holomorphic Trace Bound (Theorem 1):** For *every* single-electron protocol with any finite number of passes $m \ge 1$ (and countable-$m$ protocols under standard regularity of $\nabla d$), arbitrary lossless ancilla/delay modes, arbitrary $(T,\phi)$-independent intervening unitaries (including controlled reference phases and, via Stinespring dilation, intermediate measurements with classical feed-forward), and any exit POVM on the surviving electron together with merged `loss` or pass-number-resolved loss (more generally, for the stated fixed-phase loss operator $K_1^{(k)} = \sqrt{1-T}|e_k\rangle\langle s|\otimes I_{\mathrm{int}}$, any POVM with no coherent off-diagonal terms between the surviving electron and the inelastic-loss subspace, $[E_x, \Pi_{\mathrm{env}}] = 0$), the dose-normalized Fisher matrix satisfies
   $$\mathrm{Tr}(\tilde{G}) = T(1-T)^2 G_{TT} + \frac{(1-T)^2}{4T} G_{\phi\phi} \le 1.$$
   Consequently, within this measurement class, the expected number of inelastic events satisfies the lower bound
   $$D(\Sigma) \ge D_{\mathrm{LB}}(\Sigma) \equiv \mathrm{Tr}(\tilde{K}) = \frac{(1-T)^2\big(\sigma_{TT} + 4T^2 \sigma_{\phi\phi}\big)}{4T\,\sigma_{TT}\sigma_{\phi\phi}(1-\rho^2)}.$$
   (For regular models with strictly positive outcome probabilities, the bound is unconditional; isolated null outcomes obey the same trace identity along every directional limit $\theta_0 + \varepsilon u \to \theta_0$. By contrast, a hypothetical coherent joint readout interfering the surviving electron with the inelastic environment state violates this bound—reaching $\mathrm{Tr}(\tilde{G}) \to 1 + T(1-T) > 1$ in a single weakly coupled pass—because the proof's $\phi$-dependent gauge phase on the loss modes does not cancel for such readouts; these measurements are excluded by the problem statement, where the microscopic inelastic state is inaccessible.)

2. **Exact Single-Pass + Classical Feedback / Conditional Reillumination Region (Theorem 2):** Conditional reillumination and classical feedback between independent single-electron inputs at a fixed local working point yield no advantage beyond static mixtures (convex hull of $\{G_j\}$). The exact optimal single-pass dose $D_{\mathrm{1pass}}(\Sigma)$ over all sample weights $p \in (0,1]$, reference phases, ancillas, and POVMs is given in closed form by $D_{\mathrm{1pass}}(\Sigma) = \mu_+(T, \kappa_u, \kappa_v)\, D_{\mathrm{LB}}(\Sigma)$, where $\mu_+ = 1$ if $(\kappa_u - T)^2 + \kappa_v^2 \le (1-T)^2$, and otherwise
   $$\mu_+ = \frac{(2 - T - T\kappa_u) + \sqrt{(2 - T - T\kappa_u)^2 - 4(1-T)(1 - \kappa_u^2 - \kappa_v^2)}}{4(1-T)} > 1.$$
   In particular, single-pass interferometry (with at most 2 protocols in mixture) **achieves the bound** $D_{\mathrm{1pass}}(\Sigma) = D_{\mathrm{LB}}(\Sigma)$ **if and only if**
   $$\frac{\sigma_{TT}}{\sigma_{\phi\phi}} \le 4T\big(1 - T - \rho^2\big) \qquad \Longleftrightarrow \qquad \tilde{k}_{12}^2 \le \tilde{k}_{22}\big((1-T)\tilde{k}_{11} - T\tilde{k}_{22}\big).$$
   No multipass protocol with merged or pass-resolved loss can strictly lower the dose in this region.

3. **Exact Region Where Controlled Coherent Multipassing Strictly Wins (Theorem 3):** For coherent multipassing with controlled reference phases and inter-pass two-mode unitaries (Class M-ctrl: `U_k` arbitrary on $\{|s\rangle, |r\rangle\}$), multiple passes strictly lower the expected inelastic dose below *all* single-pass schemes (including conditional reillumination) **if and only if**
   $$\frac{\sigma_{TT}}{\sigma_{\phi\phi}} > 4T\big(1 - T - \rho^2\big).$$
   - In particular, whenever $\rho^2 \ge 1 - T$, controlled multipassing strictly wins for **every** variance ratio $\sigma_{TT}/\sigma_{\phi\phi} > 0$ (and every $T \in (0,1)$).
   - Remarkably, **$m = 2$ passes alone** already suffice on 100% of this region (for every $T \in (0,1)$), using a weak coherent precursor profile $w = (1, s)$ with sufficiently large $s$ and weak coupling $\epsilon \to 0$.
   - As $m \to \infty$, Koppell's geometric profile $w_j = T^{(m-j)/2}$ ($j = 1,\dots,m$) with at most **two** exit phase settings (the eigenvectors of $\tilde{K}$) saturates the lower bound $D_{\mathrm{LB}}(\Sigma)$ everywhere with $O(T^m)$ error.
   - Furthermore, adding a nontrivial inter-pass phase ($\beta_1 \notin \{0, \pi\}$, complex $w$) makes the inelastic loss probability itself sensitive to $\phi$ ($\partial_\phi d_m \ne 0$), strictly improving the finite-$m$ support function over real $w$ at intermediate dual angles (without changing the iff boundary).

4. **Exact Region Where Fixed Uniform (Uncontrolled) Multipassing Strictly Wins (Theorem 4):** For fixed uniform $m$-pass interferometry with no inter-pass mixing ($U_1 = \dots = U_{m-1} = I$), arbitrary $p \in (0,1]$, controlled reference phase, and arbitrary exit POVM (Class M-fixed):
   - For **$0 < T \le 1/3$**: **no** $m \ge 2$ and **no** $\Sigma \succ 0$ strictly beats optimal single-pass interferometry.
   - For **$1/3 < T < 1$**: fixed uniform multipassing (over all $m \ge 2$) strictly beats optimal single-pass **if and only if**
     $$\frac{\sigma_{TT}}{\sigma_{\phi\phi}} > 4T\big(1 - T - \rho^2\big) \quad \text{AND} \quad z_{11}^* < \alpha_2(T) \equiv \frac{(3T-1)(1+T)}{T(1+3T)},$$
     where $z_{11}^* = \frac{2\mu_+(1-T) - (1-\kappa_u)}{2[\mu_+(2-T) - 1]} \in [0, 1)$ is the $(1,1)$ component of the unique optimal single-pass dual matrix.
   - We prove analytically that $\alpha_m(T) < \alpha_2(T)$ strictly for every $m \ge 3$ and $T \in (1/3, 1)$, so $m = 2$ determines the exact boundary of Class M-fixed (while larger $m \simeq 1.593624/(-\ln T)$ yields larger gains inside the region, approaching $0.647610/(1-T)$ as $T \to 1$).
   - For correlated $\Sigma$ ($\rho \ne 0$), there exists a nonempty crescent with $T > 1/3$, $\mu_+ > 1$, and $z_{11}^* \ge \alpha_2(T)$ in which fixed uniform multipassing (for *all* $m \ge 2$) and even $m=2$ geometric profiling fail to beat single-pass, whereas $m=2$ weak-precursor controlled multipassing strictly beats single-pass.

5. **Limiting Cases & Exact Consistency:**
   - Pure transmissivity ($\sigma_{\phi\phi} \to \infty$, $\rho = 0$): $D_{\mathrm{1pass}} = D_{\mathrm{LB}} = T(1-T)^2/\sigma_{TT}$; multipass never strictly wins, reproducing Wildfeuer (2026, arXiv:2607.25699, Eq. 25).
   - Pure phase ($\sigma_{TT} \to \infty$, $\rho = 0$): $D_{\mathrm{1pass}} = (1-T)/(4T\sigma_{\phi\phi})$, $D_{\mathrm{LB}} = (1-T)^2/(4T\sigma_{\phi\phi})$, gain $\frac{1}{1-T}$ for all $T \in (0,1)$, reproducing Koppell et al. (2022, arXiv:2201.09183, Eq. 6); fixed uniform multipass gives $m^2 T^{m-1}(1-T)/(1-T^m) \to 0.647610/(1-T)$ at $x_{\mathrm{opt}} = 1.593624$, reproducing Yu et al. (2026, arXiv:2606.14254) and Wildfeuer (2026, arXiv:2608.25534).

![Exact phase diagram of PC-006212](phase_diagram.png)

---

## 1. Problem Formulation and Classical-Feedback Reduction

### 1.1 Physical Model
Each independent electron enters a lossless interferometer containing a single sample mode $|s\rangle$ (possibly tensored with internal lossless degrees of freedom $\mathcal{H}_{\mathrm{int}}$, projector $\Pi_s = |s\rangle\langle s| \otimes I_{\mathrm{int}}$) and arbitrary lossless reference/ancilla modes $\mathcal{H}_{\mathrm{ref}}$ orthogonal to $\Pi_s$. On each encounter with the specimen pixel, the memoryless transmission channel acts via Kraus operators
$$K_0 = \sqrt{T}\,e^{i\phi}\,\Pi_s + (I - \Pi_s), \qquad K_1^{(k)} = \sqrt{1-T}\,|e_k\rangle\langle s|\otimes I_{\mathrm{int}},$$
where $\{|e_k\rangle\}$ are fresh mutually orthogonal environment modes representing inaccessible inelastic excitations. An inelastic event immediately terminates that electron in a single merged recorded outcome `loss` with probability
$$d_j = p_j(\mathrm{loss}; T, \phi) = (1 - T)\sum_{k=1}^{m_j} \|\Pi_s \Psi_{j,k-1}\|^2 = (1-T)\,\bar{n}_j,$$
where $\Psi_{j,k-1}$ is the unnormalized surviving state immediately before pass $k$ and $\bar{n}_j$ is the expected number of visits to the specimen. Since each electron suffers at most one inelastic event ($N_{\mathrm{loss}}^{(n)} \in \{0,1\}$), the expected total number of inelastic events equals $D = \mathbb{E}\!\left[\sum_{n=1}^\tau d_{J_n}\right]$.

Let $\theta = (T, \phi)^T$ at a fixed working point $\theta_0 = (T_0, \phi_0)^T$ (written $(T, \phi)$ below). For any elementary single-electron protocol $j$ with outcome space $\Omega_j = \Omega_j^{\mathrm{surv}} \sqcup \{\mathrm{loss}\}$ and $d_j > 0$, define its $2 \times 2$ Fisher information matrix $F_j$ and dose-normalized Fisher matrix $G_j \equiv F_j / d_j$. Protocols with $d_j = 0$ never visit $\Pi_s$ and have $F_j = 0$.

### 1.2 Lemma 1 (Reduction of Classical Feedback and Conditional Reillumination to a Convex-Hull SDP)
Let a sequential strategy choose elementary protocol $J_n \in \mathcal{P}$ for electron $n$ as any (possibly randomized) function of the past history $\mathcal{F}_{n-1} = \sigma(X_1,\dots,X_{n-1}, J_1,\dots,J_{n-1})$, stopping at a stopping time $\tau$ with finite expected damage $D = \mathbb{E}\!\left[\sum_{n=1}^\tau d_{J_n}\right] < \infty$ (and standard regularity permitting differentiation under the expectation for local unbiasedness, e.g., bounded $\tau$ or Wolfowitz-type dominated convergence around $\theta_0$). Then:
1. Because $p(J_n \mid \mathcal{F}_{n-1})$ is independent of $\theta$, the cumulative score $S_n = \sum_{k=1}^{n \wedge \tau} \nabla_\theta \ln p_{J_k}(X_k;\theta)$ is a zero-mean martingale with $\mathbb{E}[s_k s_k^T \mid \mathcal{F}_{k-1}, J_k] = F_{J_k}$.
2. By Theorem 1 below, $\mathrm{Tr}(D_{\mathrm{QL}} F_j D_{\mathrm{QL}}) \le d_j$, so $\mathbb{E}\!\left[\sum_{n=1}^\tau \mathrm{Tr}(D_{\mathrm{QL}} F_{J_n} D_{\mathrm{QL}})\right] \le D < \infty$. Thus $S_n$ is $L^2$-bounded and uniformly integrable, yielding
   $$F_{\mathrm{tot}} = \mathbb{E}[S_\tau S_\tau^T] = \mathbb{E}\!\left[\sum_{n=1}^\tau F_{J_n}\right] = \mathbb{E}\!\left[\sum_{n=1}^\tau d_{J_n} G_{J_n}\right] = \int_{\mathcal{P}} G_j\, d\mu(j), \qquad D = \int_{\mathcal{P}} d\mu(j),$$
   where $\mu(A) = \mathbb{E}\!\left[\sum_{n=1}^\tau d_{J_n}\mathbf{1}_{J_n \in A}\right]$ is a nonnegative Borel measure on $\mathcal{P}$.
3. By the multivariate Cramér–Rao bound for any locally unbiased estimator $\hat{\theta}$ at $\theta_0$ with $\mathrm{Cov}_{\theta_0}(\hat{\theta}) \preceq \Sigma$, we have $F_{\mathrm{tot}} \succeq \Sigma^{-1}$, hence
   $$D(\Sigma; \mathcal{P}) \ge D_{\mathrm{SDP}}(\Sigma; \mathcal{P}) \equiv \inf\left\{ w \ge 0 \;\middle|\; \frac{\Sigma^{-1}}{w} \in \overline{\mathrm{conv}}(\mathcal{G}_{\mathcal{P}})^{\downarrow} \right\},$$
   where $\mathcal{C}^{\downarrow} = \{M \succeq 0 : \exists G \in \mathcal{C},\; G \succeq M\}$ denotes the Loewner downward closure.
4. **Exact attainability for any finite $\Sigma \succ 0$:** By Carathéodory's theorem in the 3-dimensional space of $2\times 2$ real symmetric matrices (and the fact that every extreme point of our classes lies on a boundary achieved by at most 2 protocols in the optimal mixture), a target $F_{\mathrm{tot}} \succeq \Sigma^{-1}$ with $D = D_{\mathrm{SDP}}(\Sigma; \mathcal{P}) + \delta$ is attained by running $N_k$ independent electrons of protocol $k$ ($k \le 2$ or $3$). In the weak-coupling regime ($d_k \propto \epsilon^2 \to 0$, $N_k \to \infty$ with $N_k d_k \to w_k$), the integer-rounding error in $N_k$ vanishes, and the one-step score estimator $\hat{\theta}(X) = \theta_0 + F_{\mathrm{tot}}^{-1} \sum_n \nabla_\theta \ln p_{J_n}(X_n;\theta_0)$ is **exactly** locally unbiased at $\theta_0$ with $\mathrm{Cov}_{\theta_0}(\hat{\theta}) = F_{\mathrm{tot}}^{-1} \preceq \Sigma$ for any prescribed finite $\Sigma \succ 0$. (As standard for local estimation, the score estimator uses the known working point $\theta_0$, while achieving the same covariance uniformly over a small neighborhood requires $\|\Sigma\| \ll 1$ and standard two-stage adaptive MLE.)

**Consequence for conditional reillumination:** At a fixed local working point $\theta_0$, conditional reillumination with independent single-electron inputs (deciding whether to send another electron and which single-pass parameters to use based on prior clicks/losses) is a special case of Lemma 1 and **cannot** strictly lower the minimum dose below the optimal static mixture of single-pass protocols. This contrasts with Agarwal, Berggren, and Goyal (2019, arXiv:1901.09702), where conditional reillumination yields large gains for *binary* opaque/transparent pixel discrimination ($T \in \{0,1\}$) under a Poisson beam and a null port.

*(Practical flux caveat: achieving the $\epsilon \to 0$ limit with fixed finite expected damage $D$ requires total incident electron count $N = D / d_j = \Theta(\epsilon^{-2}) \to \infty$, just as in the weak-coupling limit of Yu et al. 2026 and Wildfeuer 2026b.)*

---

## 2. Proof of Theorem 1 (Holomorphic Trace Bound)

**Theorem 1.** Let a single electron undergo any finite-$m$ sequential protocol with arbitrary lossless ancilla/delay modes, arbitrary $(T,\phi)$-independent unitaries $W_0, \dots, W_m$ (which by Stinespring dilation also encompass all intermediate measurements and classical feed-forward within the electron), and any final POVM $\{E_x\}$ on the surviving electron together with merged `loss` or pass-number-resolved loss (including intermediate-measurement records paired with loss; more generally, for the stated fixed-phase loss operator $K_1^{(k)} = \sqrt{1-T}|e_k\rangle\langle s|\otimes I_{\mathrm{int}}$, any POVM commuting with the loss-subspace projector $\Pi_{\mathrm{env}}$, i.e., $[E_x, \Pi_{\mathrm{env}}] = 0$). Fix a working point $(T_0, \phi_0) \in (0, 1) \times [0, 2\pi)$ and assume $d > 0$. Then at $(T_0, \phi_0)$ (for regular protocols with $p_x(\theta_0) > 0$, and in the directional-limit sense for isolated null outcomes),
$$\mathrm{Tr}(\tilde{G}) = T_0(1-T_0)^2 G_{TT} + \frac{(1-T_0)^2}{4T_0} G_{\phi\phi} \le 1.$$

**Proof.** Write the total Hilbert space as the orthogonal direct sum $\mathcal{H}_{\mathrm{tot}} = \mathcal{H}_{\mathrm{surv}} \oplus \mathcal{H}_{\mathrm{loss}}$, where $\mathcal{H}_{\mathrm{surv}} = \mathcal{H}_{\mathrm{sys}}$ (projector $P_{\mathrm{surv}}$) is the zero-loss surviving-electron subspace (including any lossless reference, delay, and ancilla/classical-record modes) and $\mathcal{H}_{\mathrm{loss}} = \bigoplus_{k=1}^m (\mathcal{H}_{\mathrm{int}} \otimes |e_k\rangle)$ (projector $\Pi_{\mathrm{env}} = \sum_{k=1}^m \Pi_{e_k}$, with $\Pi_{e_k} = |e_k\rangle\langle e_k| \otimes I_{\mathrm{int}}$) is the one-loss inelastic environment subspace. Let $|\Psi_{\mathrm{phys}}(\tau,\phi)\rangle \in \mathcal{H}_{\mathrm{tot}}$ denote the exact physical purified state generated by $W_0, \dots, W_m$ interleaved with the physical Kraus operators $K_0 = \sqrt{T}e^{i\phi}\Pi_s + (I-\Pi_s)$ and $K_1^{(k)} = \sqrt{1-T}|e_k\rangle\langle s|\otimes I_{\mathrm{int}}$.

Change to conformal coordinates $\tau \equiv \frac{1}{2}\ln T$ and $\phi$ (so $t = \sqrt{T} e^{i\phi} = e^{\tau + i\phi}$ and $\partial_\tau = 2T\partial_T$). Dilate each specimen encounter $k \in \{1,\dots,m\}$ to a unitary $B_k(\tau, \phi)$ coupling each sample basis state $|s\rangle|\alpha\rangle$ to a fresh environment state $|e_k\rangle|\alpha\rangle$:
$$B_k(\tau, \phi) = \begin{pmatrix} e^{\tau + i\phi} & \sqrt{1-e^{2\tau}}\, e^{-i\gamma\phi} \\ \sqrt{1-e^{2\tau}}\, e^{i\gamma\phi} & -e^{\tau - i\phi} \end{pmatrix} \otimes I_{\mathrm{int}} \quad \text{on } \mathrm{span}\{|s\rangle, |e_k\rangle\}\otimes\mathcal{H}_{\mathrm{int}},$$
and $I$ on the orthogonal complement, where the gauge parameter $\gamma \equiv -\frac{T_0}{1-T_0}$ is held **constant** (independent of $(\tau, \phi)$). Direct check confirms $B_k^\dagger B_k = I$ for all $\tau < 0, \phi \in \mathbb{R}$.

Let $|\Psi_k\rangle = W_k B_k |\Psi_{k-1}\rangle$ with $|\Psi_0\rangle = W_0 |\mathrm{in}\rangle \in \mathcal{H}_{\mathrm{surv}}$, where $W_k$ acts on $\mathcal{H}_{\mathrm{surv}}$ and as the identity on all environment modes $\{|e_1\rangle,\dots,|e_m\rangle\}$. Because $|e_k\rangle$ is fresh, $\langle e_k | \Psi_{k-1}\rangle = 0$ for all $(\tau,\phi)$, hence also $\langle e_k | \partial_\tau \Psi_{k-1}\rangle = \langle e_k | \partial_\phi \Psi_{k-1}\rangle = 0$.

1. **Exact first-order Cauchy–Riemann identity:** Evaluating derivatives of $B_k|s\rangle|\alpha\rangle$ at $(\tau_0, \phi_0)$ (where $e^{2\tau_0} = T_0$ and $\gamma = -T_0/(1-T_0)$):
   $$\partial_\tau(B_k|s\rangle|\alpha\rangle)\big|_0 = \left(\sqrt{T_0}\,e^{i\phi_0}|s\rangle - \frac{T_0}{\sqrt{1-T_0}}\,e^{i\gamma\phi_0}|e_k\rangle\right)|\alpha\rangle,$$
   $$\partial_\phi(B_k|s\rangle|\alpha\rangle)\big|_0 = \left(i\sqrt{T_0}\,e^{i\phi_0}|s\rangle + i\gamma\sqrt{1-T_0}\,e^{i\gamma\phi_0}|e_k\rangle\right)|\alpha\rangle = i\,\partial_\tau(B_k|s\rangle|\alpha\rangle)\big|_0.$$
   On the complement of $\Pi_s$ (among states with no $|e_k\rangle$ component), $\partial_\tau B_k = \partial_\phi B_k = 0$. By induction on $k$ (base case $\partial_\tau\Psi_0 = \partial_\phi\Psi_0 = 0$),
   $$\partial_\phi |\Psi_k\rangle\big|_0 = W_k(\partial_\phi B_k)\Psi_{k-1}\big|_0 + W_k B_k(\partial_\phi\Psi_{k-1})\big|_0 = i\Big(W_k(\partial_\tau B_k)\Psi_{k-1}\big|_0 + W_k B_k(\partial_\tau\Psi_{k-1})\big|_0\Big) = i\,\partial_\tau|\Psi_k\rangle\big|_0.$$
   Hence the final gauge-dilated state $|\Psi_{\mathrm{pur}}\rangle = |\Psi_m\rangle$ satisfies $\partial_\phi |\Psi_{\mathrm{pur}}\rangle|_0 = i\,\partial_\tau|\Psi_{\mathrm{pur}}\rangle|_0$.

2. **Exact norm identity:** At $(\tau_0, \phi_0)$, note $\langle B_k s | \partial_\tau B_k s \rangle|_0 = T_0 - \frac{T_0}{1-T_0}(1-T_0) = 0$ and $\|\partial_\tau B_k s\|_0^2 = T_0 + \frac{T_0^2}{1-T_0} = \frac{T_0}{1-T_0}$. By unitarity of $W_k, B_k$ and freshness of $|e_k\rangle$,
   $$\|\partial_\tau\Psi_k\|_0^2 = \|(\partial_\tau B_k)\Psi_{k-1}\|_0^2 + \|\partial_\tau\Psi_{k-1}\|_0^2 + 2\,\mathrm{Re}\langle \partial_\tau\Psi_{k-1} | B_k^\dagger (\partial_\tau B_k) | \Psi_{k-1}\rangle_0.$$
   The cross term vanishes because $\langle s|B_k^\dagger(\partial_\tau B_k)|s\rangle|_0 = \langle B_k s|\partial_\tau B_k s\rangle|_0 = 0$, so $B_k^\dagger(\partial_\tau B_k)|\Psi_{k-1}\rangle|_0$ lies solely in $\mathcal{H}_{\mathrm{int}} \otimes |e_k\rangle$, which is orthogonal to $|\partial_\tau\Psi_{k-1}\rangle$ since $|e_k\rangle$ is fresh. By induction,
   $$4\|\partial_\tau\Psi_{\mathrm{pur}}\|_0^2 = \frac{4T_0}{1-T_0}\sum_{k=1}^m \|\Pi_s\Psi_{k-1}\|_0^2 = \frac{4T_0}{(1-T_0)^2}\,d.$$
   (Also $\langle\Psi_{\mathrm{pur}}|\partial_\tau\Psi_{\mathrm{pur}}\rangle|_0 = 0$.)

3. **Gauge equivalence and trace bound for non-interfering survival/loss POVMs:** At each pass $k$, $B_k$ agrees with $K_0$ on $\mathcal{H}_{\mathrm{surv}} \to \mathcal{H}_{\mathrm{surv}}$, equals $e^{i\gamma\phi} K_1^{(k)}$ on $\mathcal{H}_{\mathrm{surv}} \to \mathcal{H}_{\mathrm{int}} \otimes |e_k\rangle$, and acts as the identity on all prior loss modes $|e_1\rangle, \dots, |e_{k-1}\rangle$, while $W_k$ acts as the identity on $\mathcal{H}_{\mathrm{loss}}$. Hence the surviving branch never picks up $e^{i\gamma\phi}$ and every loss branch $|e_k\rangle$ carries the exact same scalar factor $e^{i\gamma\phi}$, giving the exact relation for all $(\tau, \phi)$:
   $$|\Psi_{\mathrm{pur}}(\tau,\phi)\rangle = U_{\mathrm{gauge}}(\phi)\,|\Psi_{\mathrm{phys}}(\tau,\phi)\rangle, \qquad U_{\mathrm{gauge}}(\phi) \equiv P_{\mathrm{surv}} + e^{i\gamma\phi}\,\Pi_{\mathrm{env}}.$$
   Now let $\{E_x\}$ be any POVM on $\mathcal{H}_{\mathrm{tot}}$ with $\sum_x E_x = I$ that has no coherent off-diagonal terms between $\mathcal{H}_{\mathrm{surv}}$ and $\mathcal{H}_{\mathrm{loss}}$, i.e., $[E_x, \Pi_{\mathrm{env}}] = 0$ for all $x$. This covers:
   - **merged loss:** $E_{\mathrm{loss}} = \Pi_{\mathrm{env}}$ and surviving-electron POVM elements $E_x \le P_{\mathrm{surv}}$ (as well as intermediate-measurement records paired with loss, $E_{(y,\mathrm{loss})} \le \Pi_{\mathrm{env}}$);
   - **pass-number-resolved loss:** $E_{\mathrm{loss},k} = \Pi_{e_k}$ for $k=1,\dots,m$ (or per-pass internal-mode POVMs $E_{k,y}^{\mathrm{int}} \otimes |e_k\rangle\langle e_k|$), which moreover remain exact even if each $K_1^{(k)}$ carries an arbitrary unknown pass- and $(T,\phi)$-dependent phase $e^{i\chi_k(T,\phi)}$, since every $|e_k\rangle$ phase cancels out of $\langle \Psi_{\mathrm{phys}} | \Pi_{e_k} E_x \Pi_{e_k} | \Psi_{\mathrm{phys}} \rangle$;
   - and, for the fixed-phase operator $K_1^{(k)} = \sqrt{1-T}|e_k\rangle\langle s|\otimes I_{\mathrm{int}}$, any block-diagonal POVM acting separately on $\mathcal{H}_{\mathrm{surv}}$ and $\mathcal{H}_{\mathrm{loss}}$.

   For every such POVM, $U_{\mathrm{gauge}}(\phi)^\dagger E_x U_{\mathrm{gauge}}(\phi) = E_x$ identically for all $(\tau, \phi)$, so the physical outcome probabilities coincide identically with those of $|\Psi_{\mathrm{pur}}\rangle$:
   $$p_x(\tau,\phi) = \langle \Psi_{\mathrm{phys}}(\tau,\phi) | E_x | \Psi_{\mathrm{phys}}(\tau,\phi) \rangle = \langle \Psi_{\mathrm{pur}}(\tau,\phi) | E_x | \Psi_{\mathrm{pur}}(\tau,\phi) \rangle \qquad \forall\,(\tau, \phi).$$
   Spectral-decompose each $E_x = \sum_r |w_{xr}\rangle\langle w_{xr}|$ and set $z_{xr} = \langle w_{xr} | \Psi_{\mathrm{pur}}\rangle$, $p_{xr} = |z_{xr}|^2$, $p_x = \sum_r p_{xr}$. By Step 1, $\partial_\phi z_{xr}|_0 = i\,\partial_\tau z_{xr}|_0$, so
   $$\partial_\tau p_{xr}|_0 = 2\,\mathrm{Re}(z_{xr}^* \partial_\tau z_{xr}), \qquad \partial_\phi p_{xr}|_0 = 2\,\mathrm{Re}(i z_{xr}^* \partial_\tau z_{xr}) = -2\,\mathrm{Im}(z_{xr}^* \partial_\tau z_{xr}).$$
   For every $r$ with $p_{xr} > 0$,
   $$\frac{(\partial_\tau p_{xr})^2 + (\partial_\phi p_{xr})^2}{p_{xr}} = \frac{4|z_{xr}^* \partial_\tau z_{xr}|^2}{|z_{xr}|^2} = 4|\partial_\tau z_{xr}|^2.$$
   (For $p_{xr} = 0$, $z_{xr} = 0$, so $\partial_\tau p_{xr}|_0 = \partial_\phi p_{xr}|_0 = 0$, and along any curve $\theta_0 + \varepsilon u$ the directional limit of $F_{xr}^{(\tau,\phi)}$ is $4|\partial_\tau z_{xr}|^2 \hat{u}\hat{u}^T$, whose trace is again $4|\partial_\tau z_{xr}|^2$.)
   By Cauchy–Schwarz applied separately to $\partial_\tau p_x = \sum_{r:p_{xr}>0} \partial_\tau p_{xr}$ and $\partial_\phi p_x = \sum_{r:p_{xr}>0} \partial_\phi p_{xr}$,
   $$\frac{(\partial_\tau p_x)^2 + (\partial_\phi p_x)^2}{p_x} \le \sum_{r:p_{xr}>0} \frac{(\partial_\tau p_{xr})^2 + (\partial_\phi p_{xr})^2}{p_{xr}} \le \sum_r 4|\partial_\tau z_{xr}|^2 = 4\langle\partial_\tau\Psi_{\mathrm{pur}}|E_x|\partial_\tau\Psi_{\mathrm{pur}}\rangle_0.$$
   Summing over all $x$ with $\sum_x E_x = I$ gives
   $$F_{\tau\tau} + F_{\phi\phi} \le 4\|\partial_\tau\Psi_{\mathrm{pur}}\|_0^2 = \frac{4T_0}{(1-T_0)^2}\,d.$$
   Since $F_{\tau\tau} = 4T_0^2 F_{TT}$, multiplying by $\frac{(1-T_0)^2}{4T_0 d}$ yields $\mathrm{Tr}(\tilde{G}) = T_0(1-T_0)^2 G_{TT} + \frac{(1-T_0)^2}{4T_0} G_{\phi\phi} \le 1$. $\square$

**Dose lower bound.** For any feasible measure $\mu$ over protocols in this measurement class with $\int \tilde{G}_j\,d\mu(j) \succeq \tilde{K}$, taking traces gives
$$D = \int d\mu(j) \ge \int \mathrm{Tr}(\tilde{G}_j)\,d\mu(j) \ge \mathrm{Tr}(\tilde{K}) = \frac{(1-T)^2(\sigma_{TT} + 4T^2\sigma_{\phi\phi})}{4T\,\sigma_{TT}\sigma_{\phi\phi}(1-\rho^2)} \equiv D_{\mathrm{LB}}(\Sigma).$$

**Remark on failure for coherent electron–environment joint measurements:** The restriction $[E_x, \Pi_{\mathrm{env}}] = 0$ is necessary: when a POVM coherently mixes $\mathcal{H}_{\mathrm{surv}}$ and $\mathcal{H}_{\mathrm{loss}}$, the $\phi$-dependent relative phase $e^{i\gamma\phi}$ in $U_{\mathrm{gauge}}(\phi)$ does not cancel from $\langle\Psi_{\mathrm{pur}}|E_x|\Psi_{\mathrm{pur}}\rangle$, so $|\Psi_{\mathrm{phys}}\rangle$ and $|\Psi_{\mathrm{pur}}\rangle$ have different $\phi$-derivatives. Explicitly, for a single weakly coupled pass ($m=1$, $p \to 0^+$) with physical loss operator $K_1 = \sqrt{1-T}|e\rangle\langle s|$,
$$|\Psi_{\mathrm{phys}}\rangle = \sqrt{1-p}\,|r\rangle + \sqrt{p}\big(\sqrt{T}\,e^{i\phi}|s\rangle + \sqrt{1-T}\,|e\rangle\big).$$
At working point $(T_0, \phi_0)$, set $|v_1\rangle = \sqrt{1-T_0}\,e^{i\phi_0}|s\rangle - \sqrt{T_0}\,|e\rangle$ and $|v_1^\perp\rangle = \sqrt{T_0}\,e^{i\phi_0}|s\rangle + \sqrt{1-T_0}\,|e\rangle$, and consider the 3-outcome orthonormal projective readout on $\mathrm{span}\{|r\rangle, |s\rangle, |e\rangle\}$
$$|w_1\rangle = \frac{|r\rangle + |v_1\rangle}{\sqrt{2}}, \qquad |w_{2,3}\rangle = \frac{|r\rangle - |v_1\rangle}{2} \pm \frac{i}{\sqrt{2}}\,|v_1^\perp\rangle$$
(or the 4-outcome rank-1 POVM $\frac{1}{2}|r\rangle \pm \frac{1}{\sqrt{2}}|v_1\rangle$, $\frac{1}{2}|r\rangle \pm \frac{i}{\sqrt{2}}|v_1^\perp\rangle$). For $|\Psi_{\mathrm{phys}}\rangle$, $\partial_\phi|\Psi_{\mathrm{phys}}\rangle|_0 \propto i|s\rangle = i\sqrt{1-T_0}|v_1\rangle + i\sqrt{T_0}|v_1^\perp\rangle$ retains a nonzero component along $|v_1^\perp\rangle$, so this coherent joint readout extracts both $T$ (via $|v_1\rangle$) and $\phi$ (via $i|v_1^\perp\rangle$) simultaneously, yielding (verified symbolically in `sympy`)
$$\tilde{G}_{\mathrm{phys}} \xrightarrow{\;p \to 0^+\;} \begin{pmatrix} 1 & 0 \\ 0 & T_0(1-T_0) \end{pmatrix}, \qquad \mathrm{Tr}(\tilde{G}_{\mathrm{phys}}) \xrightarrow{\;p \to 0^+\;} 1 + T_0(1-T_0) > 1$$
for every $T_0 \in (0, 1)$ (optimizing the coherent 3-outcome qutrit basis reaches $1 - \frac{T_0}{2} + \frac{1}{2}\sqrt{T_0(4-3T_0)} > 1 + T_0(1-T_0)$). On the gauge-transformed state $|\Psi_{\mathrm{pur}}\rangle$, by contrast, the exact same readout yields $\tilde{G}_{\mathrm{pur}} \to \mathrm{diag}(1, 0)$ with $\mathrm{Tr}(\tilde{G}_{\mathrm{pur}}) \to 1$, because $e^{i\gamma\phi}$ enforces $\partial_\phi|\Psi_{\mathrm{pur}}\rangle|_0 = i\,\partial_\tau|\Psi_{\mathrm{pur}}\rangle|_0 \propto i|v_1\rangle \perp |v_1^\perp\rangle$. Because PC-006212 specifies an inaccessible inelastic environment (merged loss), such coherent survival–loss readouts are excluded, and the lower bound $D_{\mathrm{LB}}(\Sigma)$ and all multipass boundaries in Theorems 2–4 are unaffected.

**Remark on countable-$m$ protocols:** For a protocol with random exit pass $K \in \{1,2,\dots\}$ and finite expected specimen visits $\bar{n} = \sum_{k=1}^\infty \|\Pi_s\Psi_{k-1}\|^2 < \infty$, the bound holds on every finite-$M$ truncation with $d_M \le d$, and passes to $M \to \infty$ by Fatou's lemma whenever $\nabla d_M \to \nabla d$ (e.g., any exponentially decaying cavity/resonator).

**Remark on adversarial verification:** Tested in `analyze_qem.py` across: (i) 200 random merged-loss protocols ($m \in \{1,2,3,5,8\}$, $d \in \{2,3,4\}$ modes, Haar-random unitaries, random orthonormal and overcomplete POVMs; max $\mathrm{Tr}(\tilde{G}) = 1.000000000000309$, analytic vs finite-difference relative error $\le 8.54 \times 10^{-9}$) and 20 random 2-mode conditional-exit Kraus instruments (max `0.99971`); and (ii) 100 random multi-pass, multi-internal-mode physical-state protocols ($m \in \{1,2,3,4\}$, $d_{\mathrm{int}}, d_{\mathrm{ref}} \in \{1,2\}$, exact analytic derivatives cross-checked against finite differences to $7.37 \times 10^{-10}$), 40 adaptive 2-pass intermediate-measurement protocols recording `(y, loss)`, and an isolated dark-port ($p_x(\theta_0) = 0$) directional-limit check across 12 directions for rank-1 and rank-2 dark POVMs (Table 7 below): merged loss, pass-number-resolved loss (including with arbitrary pass-dependent $(T,\phi)$-phases on $K_1^{(k)}$), per-pass internal-mode-resolved loss, block-diagonal $[E_x, \Pi_{\mathrm{env}}] = 0$ POVMs for fixed-phase $K_1^{(k)}$, adaptive `(y, loss)` protocols, and isolated dark-port directional limits all satisfy $\mathrm{Tr}(\tilde{G}) \le 1$ (`1.000000000000001`, `1.000000000525656`, and `1.000000222`), whereas coherent joint survival–loss POVMs violate the bound both on random Haar bases (max `1.02973`, 3/100 trials $> 1$) and on the explicit $m=1$ witness ($\mathrm{Tr}(\tilde{G}) \to 1 + T(1-T)$).

---

## 3. Exact Single-Pass Achievable Region and Dose (Theorem 2)

For any pure single-pass ($m=1$) input $|\psi\rangle = \sqrt{p}\,|s\rangle|a_s\rangle + \sqrt{1-p}\,|r_\perp\rangle$ with $p \in (0, 1]$ (any additional lossless ancillas decouple into $|r_\perp\rangle$ and $|a_s\rangle$):
- The `loss` outcome has probability $d_1 = p(1-T)$, contributing $F_{\mathrm{loss}} = \mathrm{diag}\!\left(\frac{p}{1-T}, 0\right)$.
- Survival has probability $S = 1 - p(1-T)$, contributing $F_S = \mathrm{diag}\!\left(\frac{p^2}{S}, 0\right)$, so $(F_{\mathrm{loss}} + F_S)/d_1 = \mathrm{diag}\!\left(\frac{1}{(1-T)^2 S}, 0\right)$.
- The normalized surviving state $|\psi_{\mathrm{surv}}\rangle = \frac{\sqrt{pT}\,e^{i\phi}|s\rangle|a_s\rangle + \sqrt{1-p}\,|r_\perp\rangle}{\sqrt{S}}$ lives in a 2-dimensional qubit subspace with Bloch polar angle $\sin^2(\vartheta/2) = pT/S$, azimuthal angle $\phi$, and pure-state QFI matrix
  $$\mathcal{Q}_{\mathrm{surv}} = \mathrm{diag}\!\left(\frac{p(1-p)}{T S^2},\; \frac{4pT(1-p)}{S^2}\right).$$
  By the Gill–Massar bound for pure qubits ($d_{\mathrm{surv}} = 2$), the exact set of conditional Fisher matrices $F_{\mathrm{cond}}$ achievable over all POVMs and randomizations on $|\psi_{\mathrm{surv}}\rangle$ is $\{M \succeq 0 : \mathrm{Tr}(\mathcal{Q}_{\mathrm{surv}}^{-1} M) \le 1\}$, achieved as convex combinations of projective measurements along tangent Bloch axes $\hat{n}(\gamma) = \cos\gamma\,\hat{e}_\vartheta + \sin\gamma\,\hat{e}_\phi$. (A measurement tilted by angle $\eta \in (0,\pi)$ out of the tangent plane yields the exact same rank-1 matrix.)
- Rescaling $G^{(1)}(p, X) = D_{\mathrm{QL}} (F^{(1)}/d_1) D_{\mathrm{QL}}$ with $X = \mathcal{Q}_{\mathrm{surv}}^{-1/2} M \mathcal{Q}_{\mathrm{surv}}^{-1/2} \succeq 0$, $\mathrm{Tr}(X) \le 1$, and defining $\lambda(p) \equiv \frac{pT}{1 - p(1-T)} \in (0, 1]$ (which maps $(0,1]$ bijectively to $(0,1]$), we obtain the exact identity (verified symbolically in `sympy`):
  $$\tilde{G}^{(1)}(p, X) = \lambda(p)\begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} + \big(1 - \lambda(p)\big)\left[\begin{pmatrix} T & 0 \\ 0 & 0 \end{pmatrix} + (1 - T) X\right].$$
- Since $\mathrm{diag}(1,0) = \mathrm{diag}(T,0) + (1-T)\mathrm{diag}(1,0)$, every finite-$p$ matrix lies inside the $p \to 0^+$ set! Mixed inputs never enlarge the convex hull (by convexity of $F$ in the state and linearity of $d$). Thus the closure of the convex hull of all normalized single-pass Fisher matrices is exactly the **disk** in Bloch coordinates $(u, v) = (\tilde{G}_{11}-\tilde{G}_{22},\; 2\tilde{G}_{12})$ (with $\mathrm{Tr}(\tilde{G}) = 1$ on the upper boundary):
  $$\mathcal{C}_{\mathrm{1pass}} = \left\{\begin{pmatrix} T & 0 \\ 0 & 0 \end{pmatrix} + (1-T)X \;\middle|\; X \succeq 0,\;\mathrm{Tr}(X) \le 1\right\}, \qquad (u - T)^2 + v^2 \le (1 - T)^2.$$

### Exact Dual Solution for $D_{\mathrm{1pass}}(\Sigma)$
By SDP duality,
$$\frac{D_{\mathrm{1pass}}(\Sigma)}{D_{\mathrm{LB}}(\Sigma)} = \max_{Z \succeq 0,\,\mathrm{Tr}(Z)=1} \frac{\mathrm{Tr}(Z\tilde{K})/\mathrm{Tr}(\tilde{K})}{h_{\mathrm{1pass}}(Z)}, \qquad h_{\mathrm{1pass}}(Z) = T z_{11} + (1-T)\lambda_{\max}(Z).$$
Writing $Z = \frac{1}{2}\begin{pmatrix} 1 + r\cos\psi & r\sin\psi \\ r\sin\psi & 1 - r\cos\psi \end{pmatrix}$ ($r \in [0,1]$), we get
$$\frac{D_{\mathrm{1pass}}(\Sigma)}{D_{\mathrm{LB}}(\Sigma)} = \max_{r\in[0,1],\,\psi} \frac{1 + r(\kappa_u\cos\psi + \kappa_v\sin\psi)}{1 + r(T\cos\psi + 1 - T)}.$$
For each fixed $\psi$, this linear-fractional function of $r$ is maximized at $r = 0$ (value $1$) or $r = 1$ (value $\frac{1 + \kappa_u\cos\psi + \kappa_v\sin\psi}{2 - T + T\cos\psi}$).
- The maximum equals $1$ iff $\kappa_u\cos\psi + \kappa_v\sin\psi \le (1-T) + T\cos\psi$ for all $\psi$, i.e., iff $(\kappa_u - T)^2 + \kappa_v^2 \le (1-T)^2$. Expanding in $\tilde{K}$ gives $\tilde{k}_{12}^2 \le \tilde{k}_{22}\big((1-T)\tilde{k}_{11} - T\tilde{k}_{22}\big)$, which in terms of $\Sigma$ (verified symbolically in `sympy`) is identically
  $$\frac{\sigma_{TT}}{\sigma_{\phi\phi}} \le 4T\big(1 - T - \rho^2\big).$$
- Outside this region, $\mu_+ = \max_\psi \frac{1+\kappa_u\cos\psi+\kappa_v\sin\psi}{2-T+T\cos\psi} > 1$ is the larger root of $4(1-T)\mu^2 - 2(2-T-T\kappa_u)\mu + (1-\kappa_u^2-\kappa_v^2) = 0$:
  $$\mu_+ = \frac{(2 - T - T\kappa_u) + \sqrt{(2 - T - T\kappa_u)^2 - 4(1-T)(1 - \kappa_u^2 - \kappa_v^2)}}{4(1-T)}.$$
  The maximizing angle $\psi^*$ is **unique** (since $\mu_+(2-T) - 1 > 0$) and satisfies
  $$(\cos\psi^*, \sin\psi^*) = \left(\frac{\kappa_u - \mu_+ T}{\mu_+(2-T) - 1},\; \frac{\kappa_v}{\mu_+(2-T) - 1}\right), \qquad z_{11}^* = \frac{1 + \cos\psi^*}{2} = \frac{2\mu_+(1-T) - (1-\kappa_u)}{2[\mu_+(2-T)-1]}.$$
  Moreover, $z_{11}^* < 1$ strictly for every $\Sigma \succ 0$ with $\mu_+ > 1$ (if $z_{11}^* = 1$, then $\psi^* = 0$, forcing $\kappa_v = 0$ and $\kappa_u - \mu_+ T = \mu_+(2-T) - 1$, i.e., $2\mu_+ = 1 + \kappa_u < 2$, contradiction).

Numerical check against Clarabel SDP over 20 random correlated instances yields maximum relative error `2.28e-11`.

**Balanced single-pass ($p = 1/2$):** Replacing $\lambda(1/2) = \frac{T}{1+T}$ yields a smaller disk centered at $c_{\mathrm{bal}} = \frac{2T}{1+T}$ with radius $R_{\mathrm{bal}} = \frac{1-T}{1+T}$. Thus balanced single-pass loses up to a factor $1 + T$ (nearly $2\times$ as $T \to 1$) compared with optimal weak-coupling single-pass (see Table 2 below).

---

## 4. Exact Coherent Multipassing Analysis: Controlled (Theorem 3) and Fixed Uniform (Theorem 4)

### 4.1 General Weak-Coupling Two-Mode $m$-Pass Formula
Consider any 2-mode $m$-pass coherent interferometer with weak-coupling sample amplitudes $\epsilon w_j$ ($\epsilon \to 0$, $w \in \mathbb{C}^m$, $w_1 = 1$) immediately before pass $j = 1,\dots,m$ at working point $(T, \phi_0)$ (absorbing $\phi_0$ into the inter-pass phase plates, $\delta_j = w_j - \sqrt{T} w_{j-1}$ with $w_0 = 0$). To leading order in $\epsilon$:
- Pre-pass sample amplitudes satisfy $w_j(T,\phi) = \sum_{k=1}^j \delta_k (\sqrt{T} e^{i\phi})^{j-k}$, so at $\phi = 0$, $\partial_T w = \frac{1}{2T} L w$ and $\partial_\phi w = i L w$, where $L_{jr} = T^{(j-r)/2}$ for $r < j$ and $0$ otherwise.
- Expected loss is $d_m = \epsilon^2 (1-T) \|w\|^2$, with negative loss-outcome score vector $g_0(w) = -\nabla_\theta \ln d_m(w) = (g_{0,T}, g_{0,\phi})^T$ (entering only via the outer product $g_0 g_0^T$):
  $$g_{0,T}(w) = \frac{w^\dagger M_0 w}{(1-T)\|w\|^2}, \quad M_0 = I - \frac{1-T}{2T}(L + L^T), \qquad g_{0,\phi}(w) = \frac{2\,\mathrm{Im}(w^\dagger L w)}{\|w\|^2}.$$
- Post-pass-$m$ sample amplitude is $c_m(T,\phi) = \epsilon \sqrt{T}\, e^{i\phi}\, w_m(T,\phi)$ (value $\epsilon\sqrt{T}\, w_m$ at $\phi = 0$), whose derivatives at $\phi = 0$ satisfy $\partial_T c_m = \frac{\epsilon}{2\sqrt{T}}(w_m + (Lw)_m) = \frac{\epsilon}{2\sqrt{T}} v^T w$ and $\partial_\phi c_m = i\epsilon\sqrt{T}(w_m + (Lw)_m) = i\epsilon\sqrt{T}\, v^T w$ with $v = (T^{(m-1)/2}, T^{(m-2)/2}, \dots, \sqrt{T}, 1)^T$ (always in quadrature!).
- In normalized coordinates $\tilde{G} = D_{\mathrm{QL}} G D_{\mathrm{QL}}$, with buildup factor $B_m(w) \equiv |v^T w|^2 / \|w\|^2 \le \frac{1-T^m}{1-T}$:
  $$\tilde{G}^{(m)}(w, \gamma) = \tilde{g}_0(w)\tilde{g}_0(w)^T + (1-T)B_m(w)\begin{pmatrix}\cos^2\gamma & \cos\gamma\sin\gamma \\ \cos\gamma\sin\gamma & \sin^2\gamma\end{pmatrix},$$
  where $\tilde{g}_0 = D_{\mathrm{QL}} g_0(w)$. For real $w$, $\tilde{g}_{0,\phi} = 0$, so this is a disk centered at $(c, 0) = (\tilde{g}_{0,T}^2, 0)$ of radius $R = (1-T)B_m(w)$, with support function
  $$h(c, R; Z) = c\,z_{11} + R\,\lambda_{\max}(Z).$$

### 4.2 Theorem 3 (Controlled Coherent Multipassing, Class M-ctrl)
1. **Optimal $m \to \infty$ limit (Koppell geometric chain):** Setting $w = v$ ($w_j = T^{(m-j)/2}$) gives
   $$R_m^{\mathrm{ctrl}}(T) = 1 - T^m, \qquad c_m^{\mathrm{ctrl}}(T) = \frac{m^2 T^{2m-1}(1-T)^2}{(1-T^m)^2}.$$
   As $m \to \infty$, $c_m^{\mathrm{ctrl}} \to 0$ and $R_m^{\mathrm{ctrl}} \to 1$ exponentially in $m$, so $\tilde{G}^{(m)}(v, \gamma) \to u(\gamma)u(\gamma)^T$ for every $\gamma \in [0, \pi)$. Hence mixing at most **two** exit phase settings (the eigenvectors of $\tilde{K}$) attains $D_{\mathrm{LB}}(\Sigma)$ to arbitrary precision everywhere.
2. **$m = 2$ weak-precursor profile suffices on the entire exterior region:** Setting $m = 2$ and real $w = (1, s)$ ($s > 0$) gives (verified symbolically in `sympy`):
   $$R_2(s) = \frac{(1-T)(\sqrt{T}+s)^2}{1+s^2}, \qquad c_2(s) = T\left(1 - \frac{1-T}{\sqrt{T}}\frac{s}{1+s^2}\right)^2,$$
   and the exact identity
   $$1 - c_2(s) - R_2(s) = \frac{(1-T)^2}{(1+s^2)^2}.$$
   Writing $s = 1/\eta$ ($\eta \to 0^+$), we have $T - c_2(s) = 2\sqrt{T}(1-T)\eta + O(\eta^2)$ and
   $$\alpha(s) \equiv \frac{R_2(s) - (1-T)}{T - c_2(s)} = 1 - \frac{1-T}{2\sqrt{T}}\eta^3 + O(\eta^4) \xrightarrow{\;s \to \infty\;} 1^-.$$
   Whenever $\frac{\sigma_{TT}}{\sigma_{\phi\phi}} > 4T(1-T-\rho^2)$, Theorem 2 ensures $\mu_+ > 1$ and $z_{11}^* < 1$ strictly at the **unique** maximizing dual matrix $Z^*$. Choosing $s$ large enough that $\alpha(s) > z_{11}^*$ gives $h_{m=2,s}(Z^*) - h_{\mathrm{1pass}}(Z^*) = (T - c_2(s))(\alpha(s) - z_{11}^*) > 0$. By compactness of $\{Z \succeq 0 : \mathrm{Tr}(Z)=1\}$ and continuity, $\max_Z \frac{\mathrm{Tr}(Z\tilde{K})}{\max\{h_{\mathrm{1pass}}(Z), h_{m=2,s}(Z)\}} < \mu_+$, so mixing 2-pass with single-pass (and by continuity, even at sufficiently small finite $\epsilon > 0$) strictly lowers the dose below $D_{\mathrm{1pass}}(\Sigma)$. $\square$
3. **Inter-pass phase control ($\beta_1 \notin \{0, \pi\}$, complex $w$):** When $w = (1, s e^{i\beta_1})$ with $\sin\beta_1 \ne 0$, the loss-outcome sensitivity $\tilde{g}_{0,\phi}(w) = -\frac{1-T}{1+s^2} s\sin\beta_1 \ne 0$ tilts the rank-1 loss term toward oblique dual directions $Z$. Exact unitary validation confirms this strictly increases the finite-$m=2$ support function at $\theta_Z = \pi/6$ (e.g., at $T = 0.5$: `0.87500` single-pass, `0.92572` real $m=2$, `0.96651` complex $m=2$ both analytic and exact unitary at $\epsilon = 10^{-3}$). It cannot beat $D_{\mathrm{LB}}$ (by Theorem 1), so the iff boundary is unchanged.

### 4.3 Theorem 4 (Fixed Uniform / Uncontrolled Multipassing, Class M-fixed)
For fixed uniform $m$-pass interferometry under the problem's merged-loss model ($U_1 = \dots = U_{m-1} = I$, sample weight $p \in (0, 1]$, controlled exit phase):
- Exact finite-$p$ decomposition (replacing $T \mapsto T^m$ in Section 3):
  $$\tilde{G}^{(m)}_{\mathrm{fixed}}(p, X) = \lambda_m(p)\,\mathrm{diag}\!\left(\frac{m^2 T^{m-1}(1-T)^2}{(1-T^m)^2}, 0\right) + \big(1-\lambda_m(p)\big)\,\tilde{G}^{(m)}_{\mathrm{fixed}}(0^+, X),$$
  with $\lambda_m(p) = \frac{pT^m}{1-p(1-T^m)}$. Letting $S_m = \sum_{k=0}^{m-1} T^k = \frac{1-T^m}{1-T}$, by AM-GM $S_m > m T^{(m-1)/2}$ for all $m \ge 2, T \in (0,1)$, so the $\lambda_m(p)$ endpoint is strictly dominated by single-pass $\mathrm{diag}(1,0)$. Thus the optimal set is generated by the $p \to 0^+$ disks $(c_m, R_m)$:
  $$R_m(T) = \frac{m^2 T^{m-1}(1-T)}{S_m}, \qquad c_m(T) = \frac{m^2 T^{2m-1}}{S_m^2}, \qquad 1 - c_m(T) - R_m(T) = 1 - \frac{m^2 T^{m-1}}{S_m^2} > 0.$$
- **Threshold $T = 1/3$:** For $T \in (0, 1/3]$:
  - At $m = 2$, $R_2 / (1-T) = \frac{4T}{1+T} \le 1$ (equality iff $T = 1/3$).
  - For all $m \ge 3$, $m^2 \le 3^{m-1}$ by induction ($9 \le 9$ at $m=3$, and $(1+1/m)^2 \le 16/9 < 3$), so $m^2 T^{m-1} \le m^2 3^{-(m-1)} \le 1 < S_m$, giving $R_m < 1-T$ strictly.
  - Also $c_m < T$ strictly (since $m T^{m-1} < S_m$). Therefore $h_m(Z) = c_m z_{11} + R_m \lambda_{\max}(Z) \le T z_{11} + (1-T)\lambda_{\max}(Z) = h_{\mathrm{1pass}}(Z)$ for all $Z \succeq 0$ and all $m \ge 2$. No fixed uniform multipass protocol beats single-pass for $T \le 1/3$.
- **Dominance of $m = 2$ on the boundary for $T \in (1/3, 1)$:** Define $\alpha_m(T) \equiv \frac{R_m - (1-T)}{T - c_m}$. Since $h_m(Z^*) > h_{\mathrm{1pass}}(Z^*) \iff z_{11}^* < \alpha_m(T)$, fixed uniform multipassing strictly beats single-pass iff $\mu_+ > 1$ and $z_{11}^* < \sup_{m\ge 2} \alpha_m(T)$. Using $1 - c_m - R_m = (S_m^2 - m^2 T^{m-1})/S_m^2$ and $T - c_m = T(S_m^2 - m^2 T^{2m-2})/S_m^2$, setting $A_m(T) = S_m^2/(m^2 T^{m-1}) > 1$:
  $$1 - \alpha_m(T) = \frac{1}{T}\frac{A_m(T) - 1}{A_m(T) - T^{m-1}}.$$
  At $m = 2$, $\alpha_2(T) = \frac{(3T-1)(1+T)}{T(1+3T)}$ and $1 - \alpha_2(T) = \frac{1-T}{T(1+3T)}$. Cross-multiplying, $\alpha_m(T) < \alpha_2(T) \iff 4T(A_m(T) - 1) > (1-T)(1-T^{m-1})$:
  - **$m = 3$:** $4T(S_3^2 - 9T^2) - 9T^2(1-T)(1-T^2) = T(1-T)^2(4 + 7T - 5T^2) > 0$ for all $T \in (0, 1)$.
  - **$m = 4$:** $4T(S_4^2 - 16T^3) - 16T^3(1-T)(1-T^3) = T(1-T)^2(4 + 16T + 24T^2 - 12T^4) > 0$ for all $T \in (0, 1)$ (since $24T^2 - 12T^4 = 12T^2(2-T^2) > 0$).
  - **$m \ge 5$:** Set $T = e^{-2u}$ with $u \in (0, \frac{\ln 3}{2})$. Symmetrizing terms in $S_m/(mT^{(m-1)/2}) = \frac{1}{m}\sum_{j=0}^{m-1} \cosh((m-1-2j)u) \ge 1 + \frac{u^2}{2m}\sum_{j=0}^{m-1}(m-1-2j)^2 = 1 + \frac{m^2-1}{6}u^2$ gives $A_m - 1 \ge \frac{m^2-1}{3}u^2$. Meanwhile, since $(e^{2u}-1)/(2u)$ is strictly increasing on $u > 0$, $\frac{(1-T)(1-T^{m-1})}{4T} = \frac{e^{2u}-1}{2}\cdot\frac{1-e^{-2(m-1)u}}{2} \le \frac{2}{\ln 3}(m-1)u^2 < 2(m-1)u^2 \le \frac{m+1}{3}(m-1)u^2 \le A_m - 1$ for all $m \ge 5$ (as $2/\ln 3 = 1.8205 < 2 \le (m+1)/3$).
  Hence $\sup_{m \ge 2} \alpha_m(T) = \alpha_2(T)$ strictly for all $T \in (1/3, 1)$. $\square$

*(Cross-check: numerical maximization across 202 values of $T \in [0.334, 0.999]$ and $m = 3,\dots,\min(10^4, \lceil 10/(1-T)\rceil)$ gives $\max(\alpha_m - \alpha_2) = -8.36\times 10^{-5}$ at $T = 0.999, m = 3$, matching the asymptotic gap $1 - \alpha_m(T) \simeq \frac{m+1}{12}(1-T)$.)*

---

## 5. Numerical Verification, Convergence Tables, and Protocol Comparisons

All numbers below are copied directly from `results_data.json`, produced by `analyze_qem.py`.

### Table 1: Exact Finite-$\epsilon$, Finite-$m$ Unitary Convergence of Koppell's Geometric Chain ($G_{\phi\phi}/G^{\mathrm{QL}}_{\phi\phi}$)

| $T$ | $m$ | $1 - T^m$ | $\epsilon = 0.1$ | $\epsilon = 0.03$ | $\epsilon = 0.01$ | $\epsilon = 0.001$ | $\mathrm{Tr}(\tilde{G})$ ($\epsilon=10^{-3}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 1 | 0.700000 | 0.697885 | 0.699811 | 0.699979 | 0.700000 | 1.000000 |
| 0.3 | 2 | 0.910000 | 0.909170 | 0.909926 | 0.909992 | 0.910000 | 0.973905 |
| 0.3 | 5 | 0.997570 | 0.997540 | 0.997568 | 0.997570 | 0.997570 | 0.997812 |
| 0.3 | 10 | 0.999994 | 0.999989 | 0.999994 | 0.999994 | 0.999994 | 0.999994 |
| 0.3 | 20 | 1.000000 | 0.999995 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 0.5 | 1 | 0.500000 | 0.497487 | 0.499775 | 0.499975 | 0.500000 | 1.000000 |
| 0.5 | 2 | 0.750000 | 0.748108 | 0.749831 | 0.749981 | 0.750000 | 0.972222 |
| 0.5 | 5 | 0.968750 | 0.968438 | 0.968723 | 0.968747 | 0.968750 | 0.981757 |
| 0.5 | 10 | 0.999023 | 0.999006 | 0.999023 | 0.999023 | 0.999023 | 0.999071 |
| 0.5 | 20 | 0.999999 | 0.999992 | 0.999999 | 0.999999 | 0.999999 | 0.999999 |
| 0.5 | 40 | 1.000000 | 0.999993 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 0.9 | 2 | 0.190000 | 0.188458 | 0.189861 | 0.189985 | 0.190000 | 0.997756 |
| 0.9 | 10 | 0.651322 | 0.649033 | 0.651117 | 0.651299 | 0.651321 | 0.969754 |
| 0.9 | 20 | 0.878423 | 0.877340 | 0.878327 | 0.878413 | 0.878423 | 0.963559 |
| 0.9 | 40 | 0.985219 | 0.985064 | 0.985206 | 0.985218 | 0.985219 | 0.989221 |

(Exact unitary propagation with working-point phase $\phi_0 = 0.37$; $\mathrm{Tr}(\tilde{G}) \le 1$ throughout up to $O(10^{-9})$ floating-point precision.)

### Table 2: Exact Finite-$\epsilon$ Verification Just Outside the Boundary $\sigma_{TT}/\sigma_{\phi\phi} = 4T(1-T-\rho^2)$

| $T$ | $\rho$ | $r_{\mathrm{crit}}$ | $r = \sigma_{TT}/\sigma_{\phi\phi}$ | $D_{\mathrm{1p}}/D_{\mathrm{LB}}$ | $D_{\mathrm{1p}}/D_{m=2}^{\mathrm{exact}}$ ($\epsilon=10^{-3}$) | $D_{\mathrm{1p}}/D_{\mathrm{fixed}}$ | $D_{\mathrm{1p,bal}}/D_{\mathrm{1p}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.0 | 0.3600 | 0.3780 | 1.00478 | 1.00478 | 1.00000 | 1.1000 |
| 0.1 | 0.5 | 0.2600 | 0.2730 | 1.00444 | 1.00443 | 1.00000 | 1.0962 |
| 0.5 | 0.0 | 1.0000 | 1.0500 | 1.02439 | 1.02439 | 1.01818 | 1.5000 |
| 0.5 | 0.5 | 0.5000 | 0.5250 | 1.00850 | 1.00850 | 1.00438 | 1.2859 |
| 0.9 | 0.0 | 0.3600 | 0.3780 | 1.04478 | 1.04478 | 1.04463 | 1.9000 |
| 0.9 | 0.5 | 0.0000 | 0.5000 | 1.68889 | 1.42365 | 1.66431 | 1.6706 |

### Table 3: Correlated "Controlled-Only" Crescent ($T > 1/3$, $\mu_+ > 1$, $z_{11}^* > \alpha_2(T)$)

| $T$ | $\rho$ | $r$ | $\alpha_2(T)$ | $z_{11}^*$ | $D_{\mathrm{1p}}/D_{\mathrm{fixed}}$ | $D_{\mathrm{1p}}/D_{m=2,\mathrm{geom}}$ | $D_{\mathrm{1p}}/D_{m=2,s=10}$ | $D_{\mathrm{1p}}/D_{\mathrm{LB}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.85 | 0.02 | 0.6000 | 0.9442 | 1.000000 | 1.000000 | 1.00340 | 1.00903 |
| 0.7 | 0.85 | 0.01 | 0.8618 | 0.9603 | 1.000000 | 1.000000 | 1.00171 | 1.00721 |

Notice that in this crescent, *neither* fixed uniform multipassing (for any $m \ge 2$) *nor* Koppell's geometric $m=2$ profile ($s = 1/\sqrt{T}$) beats single-pass, whereas the $m=2$ weak-precursor profile ($s = 10$) strictly beats single-pass!

### Table 4: Complex Inter-Pass Phase Control ($m = 2$, Dual Direction $\theta_Z = \pi/6$)

| $T$ | Single-pass | Real $m=2$ | Complex $m=2$ (analytic) | Complex $m=2$ (unitary $\epsilon=10^{-3}$) | $|\text{err}|$ |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.95000 | 0.98292 | 0.99661 | 0.99661 | $4.93\times 10^{-8}$ |
| 0.5 | 0.87500 | 0.92572 | 0.96651 | 0.96651 | $1.08\times 10^{-7}$ |
| 0.8 | 0.80000 | 0.83550 | 0.87165 | 0.87165 | $9.74\times 10^{-8}$ |

### Table 5: Representative Dose Reduction Factors at $\rho = 0$ Across Protocol Classes

| $T$ | $r = \sigma_{TT}/\sigma_{\phi\phi}$ | $4T(1-T)$ | $D_{\mathrm{1p}}/D_{\mathrm{LB}}$ | $D_{\mathrm{1p}}/D_{\mathrm{fixed}}$ | $D_{\mathrm{1p}}/D_{m=2,\mathrm{geom}}$ |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.3 | 0.36 | 1.0000 | 1.0000 | 1.0000 |
| 0.1 | 1.0 | 0.36 | 1.0684 | 1.0000 | 1.0638 |
| 0.1 | 100.0 | 0.36 | 1.1107 | 1.0000 | 1.1000 |
| 0.3 | 100.0 | 0.84 | 1.4234 | 1.0000 | 1.3000 |
| 0.5 | 1.0 | 1.00 | 1.0000 | 1.0000 | 1.0000 |
| 0.5 | 100.0 | 1.00 | 1.9802 | 1.3333 | 1.5000 |
| 0.9 | 0.3 | 0.36 | 1.0000 | 1.0000 | 1.0000 |
| 0.9 | 1.0 | 0.36 | 2.3585 | 2.3458 | 1.9000 |
| 0.9 | 100.0 | 0.36 | 9.6862 | 6.4818 | 1.9000 |
| 0.95 | 100.0 | 0.19 | 19.3032 | 12.9550 | 1.9500 |
| 0.99 | 0.3 | 0.0396 | 7.1083 | 7.1052 | 1.9900 |
| 0.99 | 100.0 | 0.0396 | 96.2275 | 64.7613 | 1.9900 |

### Table 6: Pure-Phase Limiting Cases ($T \to 1$ Cross-Check)

| $T$ | $\xi_{\mathrm{1p}}/\xi_{\mathrm{QL}}$ | Fixed $m_{\mathrm{opt}}$ | $1.593624/(-\ln T)$ | Fixed $\xi/\xi_{\mathrm{QL}}$ | Fixed gain over 1-pass | Ctrl $m=2$ / QL | Ctrl $m=10$ / QL |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 0.5000 | 2 | 2.3 | 0.66667 | 1.333 | 0.7500 | 0.9990 |
| 0.90 | 0.1000 | 15 | 15.1 | 0.64818 | 6.482 | 0.1900 | 0.6513 |
| 0.95 | 0.0500 | 31 | 31.1 | 0.64775 | 12.955 | 0.0975 | 0.4013 |
| 0.99 | 0.0100 | 159 | 158.6 | 0.64761 | 64.761 | 0.0199 | 0.0956 |

Matches $x_{\mathrm{opt}} = 1.593624$ and $h(x_{\mathrm{opt}}) = 0.647610$ from Wildfeuer (2026b) and Yu et al. (2026).

### Table 7: Theorem 1 Measurement-Scope Verification and Coherent Joint-Readout Counterexample

**(a) Single weakly coupled pass ($m=1$) coherent joint readout on $\{|r\rangle, |s\rangle, |e\rangle\}$ for $K_1 = \sqrt{1-T}|e\rangle\langle s|$:**

| $T$ | $p = 0.1$ | $p = 0.01$ | $p = 10^{-4}$ | $p = 10^{-6}$ | Limit $1 + T(1-T)$ | Optimal coherent limit ($p = 10^{-6}$) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | 1.272727 | 1.216316 | 1.166331 | 1.160639 | 1.160000 | 1.312311 (1.312310) |
| 0.5 | 1.272727 | 1.286881 | 1.254874 | 1.250499 | 1.250000 | 1.309017 (1.309016) |
| 0.8 | 1.087273 | 1.163089 | 1.161472 | 1.160159 | 1.160000 | 1.165685 (1.165684) |

**(b) Multi-pass physical-state adversarial checks (100 random trials, $m \in \{1,2,3,4\}$, $d_{\mathrm{int}}, d_{\mathrm{ref}} \in \{1,2\}$; plus 40 adaptive `(y, loss)` trials):**

| Measurement class | Max observed $\mathrm{Tr}(\tilde{G})$ | Satisfies $\mathrm{Tr}(\tilde{G}) \le 1$? |
|:---|---:|:---:|
| Class A: merged loss ($E_{\mathrm{loss}} = \Pi_{\mathrm{env}}$) | `1.000000000000001` | Yes |
| Class B: pass-number-resolved loss ($E_{\mathrm{loss},k} = \Pi_{e_k}$) | `1.000000000000001` | Yes |
| Class B (pass + internal-mode resolved) | `1.000000000000001` | Yes |
| Class B with pass-dependent phases $e^{i\chi_k(T,\phi)}$ on $K_1^{(k)}$ | `1.0000000000000009` | Yes |
| Class C: block-diagonal $[E_x, \Pi_{\mathrm{env}}] = 0$, fixed-phase $K_1^{(k)}$ | `1.000000000000001` | Yes |
| Class C with pass-dependent phases $e^{i\chi_k(T,\phi)}$ on $K_1^{(k)}$ | `7.115922` | No |
| Class D: coherent joint survival–loss readout ($[E_x, \Pi_{\mathrm{env}}] \ne 0$) | `1.029734` (3/100 random $> 1$; witness $\to 1+T(1-T)$) | No |
| Adaptive 2-pass intermediate measurement recording `(y, loss)` | `1.000000000525656` | Yes |
| Isolated dark port ($p_x(\theta_0)=0$, $m=3$, 12 directional limits, rank-1 & rank-2) | `1.000000222` | Yes |

---

## 6. Assumptions, Scope, and Limitations

- **Memoryless pixel and measurement scope:** Each encounter sees fresh vacuum, with no specimen memory or re-emission. Theorem 1 holds for merged loss, pass-number-resolved loss (even under arbitrary pass- and $(T,\phi)$-dependent phases on $K_1^{(k)}$), and—for the fixed-phase operator $K_1^{(k)} = \sqrt{1-T}|e_k\rangle\langle s|\otimes I_{\mathrm{int}}$—any POVM without coherent survival–loss mixing ($[E_x, \Pi_{\mathrm{env}}] = 0$). It does *not* hold for hypothetical coherent joint measurements interfering the surviving electron with the inelastic environment state (Section 2). Theorems 2–4 characterize the problem's merged-loss model.
- **Parasitic optical loss:** As stated in PC-006212, the sample arm loses electrons only through inelastic specimen events (no beam-splitter or resonator loss $\epsilon_{\mathrm{par}}$). Finite $\epsilon_{\mathrm{par}} > 0$ caps the maximum multipass gain (cf. Wildfeuer 2026b).
- **Local estimation & weak-coupling flux:** The exact formulas govern the minimum expected inelastic dose at a fixed local working point $(T, \phi)$. Approaching the $p \to 0^+$ / $\epsilon \to 0$ optimum with finite damage $D$ requires large incident electron count $N = \Theta(\epsilon^{-2})$; practical trade-offs with source brightness, phase-wrapping ambiguity ($2\pi/m$), and finite $N$ are outside this bound.
- **Single-electron inputs:** Multi-electron entangled probes (e.g., inter-mode fermionic N00N or squeezed states) are excluded by the problem statement; all bounds and boundaries here apply strictly to the independent single-electron setting of PC-006212.
- **Global / Bayesian grayscale imaging:** Global priors over pixels (as in Facchi et al. 2002 and Agarwal et al. 2019 for binary $T \in \{0,1\}$) are separate from the fixed-working-point locally unbiased covariance problem solved here.

---

## 7. Prior Work Opened and Checked

1. **Wildfeuer (2026),** *Counterfactual Quantum Sensing: What Interaction-Free Measurement Can and Cannot Buy*, Phys. Rev. A 114, 052437, arXiv:2607.25699 (opened full LaTeX source): proves $F_Q(T)/n_{\mathrm{abs}} \le [T(1-T)^2]^{-1}$ for non-dispersive single-photon fixed multipass (Eq. 25) and contrasts with phase estimation in Yu et al. (2026); its Sec. VI explicitly poses multi-photon sequential/adaptive strategies and uneven-prior tomography (Facchi et al. 2002) as open questions.
2. **Wildfeuer (2026b),** *A loss-limited optimum for fixed uniform multi-pass quantum sensing per absorbed photon*, arXiv:2608.25534 (Nov 2026 revision; opened full LaTeX source): establishes the universal $h(x) = x^2/(e^x-1)$ ceiling ($0.647610$ at $x_{\mathrm{opt}} = 1.593624$) for fixed uniform multipass phase estimation and the pure-phase $T = 1/3$ crossover for $m=2$ vs $m=1$.
3. **Hance (2026),** *Negative quasiprobabilities redistribute (and complex ones reduce) the information in unabsorbed photons*, arXiv:2610.00740v2 (opened full LaTeX source): studies single-pass KD quasiprobabilities, single-parameter dispersive $g(c) = \sqrt{t(c)}e^{i\phi(c)}$ (Theorem 2), and many-pass unregistered absorption (Prop. 1). Explicitly leaves the joint $(T, \phi)$ estimation matrix open in its Discussion.
4. **Yu et al. (2026),** *Dose-efficient Quantum Phase Estimation in Lossy Optical Interferometry*, Optica (doi:10.1364/OPTICA.595738), arXiv:2606.14254 (opened full LaTeX source): single-parameter phase estimation per sample-entering photon for MP and control-enhanced sequential (CS) strategies.
5. **Koppell et al. (2022),** *Transmission Electron Microscopy at the Quantum Limit*, Appl. Phys. Lett. 120, 190502, arXiv:2201.09183 (opened full LaTeX source): single-parameter weak phase estimation per inelastic event ($\xi_{\mathrm{QL}} = 4\eta/(1-\eta)^2$, Eq. 6; tailored IFM $\tau_k = \epsilon \eta^{m-k}$, Eq. 7, approaching QL).
6. **Koppell and Kasevich (2022/2024),** *Optimal Dose-Limited Phase Estimation without Entanglement*, arXiv:2203.10137 (opened full LaTeX source): single-parameter phase dose efficiency per incident sample particle for single-pass, N00N ($1/e$), MP ($0.65$), squeezed states, and chain interferometers (CI) saturating the quantum limit.
7. **Massar, Mitchison, and Pironio (2001),** *Minimal Absorption Measurements*, Phys. Rev. A 64, 062303, arXiv:quant-ph/0102116 (opened full LaTeX source): binary discrimination bound (Eq. 1) on close complex transparencies $\alpha_{1,2} = \alpha \pm \epsilon$, $(\bar{N}_1^{\mathrm{abs}} + \bar{N}_2^{\mathrm{abs}})/2 \ge \beta^4(1-2\sqrt{P_E(1-P_E)})/(2|\epsilon|^2) + O(1)$ with $\beta = \sqrt{1-|\alpha|^2}$, bounding single-direction sensitivity (corresponding to a single-parameter amplitude-space ceiling $\le 4/(1-T)^2$ rather than the joint $2\times 2$ Fisher trace bound and exact $(T, \Sigma)$ phase diagram derived here).
8. **Agarwal, Berggren, and Goyal (2019),** *Reduced damage in electron microscopy by using interaction-free measurement and conditional re-illumination*, Phys. Rev. A 99, 063809, arXiv:1901.09702 (opened full LaTeX source): binary opaque/transparent pixel discrimination with conditional re-illumination; explicitly defers semitransparent grayscale and phase objects.
9. **Ohno Bezerra, Albarelli, and Demkowicz-Dobrzański (2025),** *Simultaneous optical phase and loss estimation revisited: measurement and probe incompatibility*, J. Phys. A (doi:10.1088/1751-8121/ade516), arXiv:2504.02893 (opened abstract and verified full LaTeX source has no absorbed-dose / multipass / sequential / reillumination results).
10. **Crowley, Datta, Barbieri, and Walmsley (2014),** *A tradeoff in simultaneous quantum-limited phase and loss estimation in interferometry*, Phys. Rev. A 89, 023845, arXiv:1206.0043 (opened abstract and outline): single-pass fixed-$N$ photon incompatibility per photon sent.
11. **Kruit et al. (2016),** *Designs for a Quantum Electron Microscope*, Ultramicroscopy 164, 31, arXiv:1510.05946 (fetched PDF, read abstract metadata only).
12. **Chen and Van Dyck (2026),** *Electron imaging theory for a quantum resonator*, Methods in Microscopy, doi:10.1515/mim-2025-0023 (publisher returned CloudFront HTTP 202; no open-access preprint found; not quoted beyond bibliographic listing).

---

## 8. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 analyze_qem.py
```

Outputs `results_data.json` (all symbolic checks, dominance checks, Theorem 1 measurement-scope and coherent-counterexample checks, 200+20+100+40 adversarial tests, convergence tables, and protocol comparisons) and `phase_diagram.png` in ~32 seconds on 1 CPU core.
