# Time Ordering of Decoherent-History Recoherence and Branch Saturation Relative to Thermalization in Chaotic Local Spin Chains (PC-015375)

## 1. Executive Summary and Verdict

**Verdict: `partial`.**

Fixing a definite unstudied branch criterion from the problem statement—**decoherent histories with fixed time step $\Delta t$, fixed overlap tolerance $\epsilon \in (0,1)$, and growing history length $L(t) = \lfloor t/\Delta t \rfloor$**—we determine when branching ends (first overlap exceedance $G_{\max} > \epsilon$, for both all non-null histories and Born-typical subsets $\mathcal{T}_\eta(L)$, as well as valid-branch-count saturation) relative to independently measured local/coarse thermalization times $t_{\mathrm{th}}(N)$ in two non-integrable 1D spin-$1/2$ chains:

1. **PBC next-nearest-neighbor XXZ chain** ($\Delta_1 = 0.8, \Delta_2 = 0.5$, conserved $S_z$, balanced sectors $D_0 = D_1 = D/2$ strictly for $A_0 = S_z^L - S_z^R > 0$) across $N = 6, 8, 10, 12, 14$ (exact diagonalization, ED) and $N = 16, 18$ (sparse Chebyshev, $D = 11{,}440$ and $48{,}620$), plus controls at $(\Delta_1, \Delta_2) = (1.5, 0.5)$ (chaotic) and $(1.5, 0.0)$ (integrable), a biased projector $S_z^L - S_z^R > 1$, a $3$-way coarse-graining, bulk microcanonical energy shells, and inhomogeneous frequency histories up to $L = 120$.
2. **OBC tilted-field Ising chain** ($J = 1.0, h_x = -1.05, h_z = 0.5, h_{z,0} = 0.15$, energy conserved only) across $N = 6\text{--}10$ (ED) and $N = 12, 14$ (sparse Chebyshev, $D = 4{,}096$ and $16{,}384$) for three projector classes: conserved energy imbalance ($H_L - H_R > 0$), non-conserved extensive magnetization imbalance ($M_z^L - M_z^R > 0$), and non-coarse single-site spin ($Z_0 > 0$).

**Main conclusions (exact finite-size scope + exact random-unitary theorem):**

- **No single universal ordering exists across $(\Delta t, \epsilon, |\psi_0\rangle, \{\Pi_x\})$.** Even within a single non-integrable local spin chain and a fixed balanced coarse-graining, all three orderings occur cleanly depending on the ratio $\Delta t / t_{\mathrm{th}}(N)$ and the initial state's effective Hilbert-space dimension $D_{\mathrm{eff}}$:
  - **Before thermalization ($t_{\mathrm{end}}^{\mathrm{all}} < t_{1/e} \le t_{0.1}$):** Occurs systematically for **small fixed $\Delta t \lesssim t_{\mathrm{th}}(N)$** (e.g., in NNN-XXZ(0.8, 0.5) at $\epsilon = 0.30$: at $\Delta t = 1.0$, $t_{\mathrm{end}}^{\mathrm{all}} = 2.0$ for all $N = 6\text{--}14$ and all three initial states, reaching $t_{\mathrm{end}}^{\mathrm{all}} / t_{0.1} = 0.10$ for `DW` at $N=14$ and $t_{\mathrm{end}}^{\mathrm{typ},0.90} = 8.0 < t_{1/e} = 11.25$; at $\Delta t = 2.0$, `DW` gives $t_{\mathrm{end}}^{\mathrm{all}}/t_{0.1} = 0.96, 0.40, 0.21, 0.024$ at $N=10,12,14,16$—and even the zero-energy bulk product state `MidE` crosses at $t_{\mathrm{end}}^{\mathrm{all}} = 4.0 < t_{0.1} = 6.0, 8.0$ at $N=14,16$!). The same occurs for conserved energy imbalance `halfE` in tilted-field Ising at $\Delta t = 1.0$ ($t_{\mathrm{end}}^{\mathrm{all}}/t_{0.1} = 0.48, 0.38, 0.29$ for `DW` at $N=8,10,12$; $0.83, 0.63, 0.79, 0.50$ for `Neel` at $N=6,8,10,12$; $0.38, 0.58, 0.53$ for `Haar+` at $N=8,10,12$). At $N=16$ for NNN-XXZ `DW` against the exact $p_{\mathrm{diag}} = 0.5$, even $\Delta t = 20.0$ gives $t_{\mathrm{end}}^{\mathrm{all}} = 120.0 < t_{0.1} = 167.0$ (while $> t_{1/e} = 17.0$).
  - **Concurrently with / shortly after thermalization ($t_{\mathrm{end}}^{\mathrm{all}} \sim t_{\mathrm{th}}$):** Occurs at crossover $\Delta t \sim t_{\mathrm{th}}$ (e.g., NNN-XXZ `DW` at $\Delta t = 5.0$, $N=14$: $t_{\mathrm{end}}^{\mathrm{all}} = 20.0$ vs $t_{0.1} = 19.50$, ratio $1.03$; `DW` at $\Delta t = 2.0$, $N=8,10$: ratios $1.07, 0.96$). For the **non-coarse single-site projector `site0`** from `DW` ($|\uparrow\cdots\uparrow\,\downarrow\cdots\downarrow\rangle$, i.e., $Z_0=\dots=Z_{h-1}=+1$, $Z_h=\dots=Z_{N-1}=-1$, inside $\Pi_0$) at $\Delta t = 1.0$, $t_{\mathrm{end}}^{\mathrm{all}} = 2.0$ is comparable to / shortly after $t_{0.1}$ ($t_{0.1} = 0.8, 0.8, 0.75, 0.75$ for $N=8,10,12,14$, ratios $2.50\text{--}2.67$; $G_{\max}(L=2) = 0.572, 0.685, 0.700, 0.701$ plateauing near $0.70$, while $G_{\max}(L_{\max}) = 0.740, 0.811, 0.845, 0.854$ at decreasing $L_{\max} = 10,9,8,7$).
  - **After thermalization ($t_{\mathrm{end}}^{\mathrm{all}} \gg t_{\mathrm{th}}$):** Occurs for **equilibrated step $\Delta t \gg t_{\mathrm{th}}(N)$** from bulk-energy states (`MidE`, `Haar+`) on extensive balanced coarse-grainings (e.g., NNN-XXZ `MidE`, $\Delta t = 20.0, \epsilon = 0.30$: $t_{\mathrm{end}}^{\mathrm{all}}/t_{0.1} = 17.8$ at $N=10$, $40.0$ at $N=12$, $>30$ at $N=14$ [$>180/6.0$], and $>20$ at $N=16$ [$>160/8.0$]), and even more strongly for **Born-typical subsets** on biased coarse-grainings ($S_z^L - S_z^R > 1$, $p_0 \in [0.103, 0.143]$) and for **inhomogeneous frequency histories** $|\psi(n;L)\rangle$.
- **Exact Weingarten-Haar theorem (analytic benchmark, verified symbolically and numerically):** For independent Haar-random step unitaries $U_k$ on $\mathbb{C}^D$ with orthogonal projectors of rank $r_x = p_x D$, the annealed Petz purity of any suffix $\mathbf{s} = (x_2, \dots, x_L)$ obeys an exact $\tanh$-addition closed form:
  $$P_{\mathrm{ann}}(x_2,\dots,x_L) = \frac{(D+1)\prod_{j=2}^L \frac{r_{x_j}(r_{x_j}+1)}{D(D+1)} - (D-1)\prod_{j=2}^L \frac{r_{x_j}(r_{x_j}-1)}{D(D-1)}}{(D+1)\prod_{j=2}^L \frac{r_{x_j}(r_{x_j}+1)}{D(D+1)} + (D-1)\prod_{j=2}^L \frac{r_{x_j}(r_{x_j}-1)}{D(D-1)}} \simeq \tanh\!\left(\frac{1}{D} + \frac{1}{D}\sum_{j=2}^L \frac{1-p_{x_j}}{p_{x_j}}\right),$$
  and at $L=2$ two orthogonal states $|\phi_0\rangle \in \mathcal{H}_0, |\phi_1\rangle \in \mathcal{H}_1$ satisfy the exact identity $\mathbb{E}[|\langle \phi_0|U_2^\dagger \Pi_{x_2} U_2|\phi_1\rangle|^2] / \mathbb{E}[\|\Pi_{x_2}U_2\phi_0\|^2\|\Pi_{x_2}U_2\phi_1\|^2] = \frac{D-r_2}{Dr_2-1} \simeq \frac{1-p_2}{p_2 D}$. For balanced binary projectors ($p_0 = p_1 = 1/2$), a Rayleigh union bound over the $2^{L-1}$ Hamming-1 pairs $(\mathbf{s},0), (\mathbf{s},1)$ predicts
  $$G_{\max}^{\mathrm{Haar}}(L) \approx \sqrt{\frac{L(L-1)\ln 2}{D}} \implies L_{\mathrm{end}}^{\mathrm{Haar}}(\epsilon, D) \approx \frac{1}{2} + \sqrt{\frac{1}{4} + \frac{\epsilon^2 D}{\ln 2}} \simeq \frac{1}{2} + \epsilon \sqrt{\frac{D}{\ln 2}} \propto \epsilon\, e^{sN/2},$$
  (a minor $0.5$ offset relative to $1 + \epsilon\sqrt{D/\ln 2}$), matching single-fixed-Haar-unitary simulations quantitatively across $D = 56\text{--}792$ (e.g., at $D=500, L=10$: $0.358$ vs $0.353$; at $D=792, L=10$: $0.250$ vs $0.281$). This is **exponentially shorter** than the random-vector packing bound $\exp(O(D\epsilon^2))$ cited in `arXiv:2601.19703`, yet still exponentially longer than $t_{\mathrm{th}}(N) = \mathrm{poly}(N)$.
- **Two physical mechanisms shorten recoherence below the Haar benchmark in local chaotic spin chains:**
  1. **Energy-shell compression ($D_{\mathrm{eff}} \ll D$):** Low-entropy edge-energy product states such as `DW` in NNN-XXZ(0.8, 0.5) occupy a tiny effective dimension ($D_{\mathrm{eff}} = 48.9 \approx 0.014 D$ at $N=14$ vs $D_{\mathrm{eff}} = 1211 \approx 0.35 D$ for `MidE` and $1693 \approx 0.49 D$ for `Haar+`), boosting both $G_{\mathrm{mean}}$ and $G_{\max}$ by $2\text{--}3\times$ and causing recoherence on timescales concurrent with or before $t_{0.1}$.
  2. **Spectral-outlier contraction of $T_x = \Pi_x U_{\Delta t} \Pi_x$:** Unlike a truncated Haar unitary (eigenvalues near the disk radius $\sqrt{p_0} \approx 0.707$), the local spin-chain propagators $T_0, T_1$ possess persistent outlier eigenvalues $|\lambda_0| \in [0.897, 0.997]$ for $N=8,10,12,14$ even at $\Delta t = 20.0$ ($0.867$ at $N=6$; and reduced but still elevated outliers $|\lambda_0| \in [0.82, 0.88]$ with $P(T_0^{30}) \approx 0.23\text{--}0.25$ independent of $D_0 \in [63, 858]$ even inside bulk microcanonical shells `BULK_50`!). The single Hamming-1 pairs $(0^L, 0^{L-1}1)$ and $(1^L, 1^{L-1}0)$ therefore provide a rigorous $O(N)$-computable upper bound $t_{\mathrm{end}}^{\mathrm{all}} \le \Delta t \cdot \min(L_{0^L}, L_{1^L})$ that drops **strictly below** the Haar prediction for `DW` and `Haar+` at $N=14, 16, 18$ ($7,15;\; 17,16;\; 24,47$ vs Haar $21.6, 39.0, 80.0$ [$22.1, 39.5, 80.5$ with $+1$ offset]) and for `MidE` at $N=16$ ($20$ vs $39.0$), whereas `MidE` gives $28$ at $N=14$ (above Haar $21.6$) and $>60$ at $N=18$ (not shown below $80.0$). Moreover, because $|\lambda_0|^2 > 1/2$, we confirm numerically in **all 24/24 tested cases** ($N = 10\text{--}16$, `DW`/`MidE`/`Haar+`, $\Delta t = 5, 20$, $L = 8\text{--}10$) that $0^L$ actually **lies inside the top-weight set $\mathcal{T}_{0.90}(L)$** (exceeding $w_{\mathrm{thresh},90}$ by $1.75\times$ to $488\times$, with $2^L q(0^L) \sim 10^{11}\text{--}10^{23}$ by $L=60\text{--}80$); by $R=T_{N/2}$ symmetry $T_1$ has identical outliers (with $2^L q(1^L) = 10^{3.37}, 10^{8.52}$ at the $N=18$ `DW` and `Haar+` crossings $L_{1^L}=24, 47$, though direct membership of $1^L$ in $\mathcal{T}_{0.90}(L)$ is not checked at $L=24, 47$).

**Why `partial` rather than `result`:** Finite-size data through $N=18$ ($D=48{,}620$) exhibit substantial single-realization fluctuations in $\min(L_{0^L}, L_{1^L})$ and cannot rigorously distinguish asymptotic $O(N)$ vs $O(\sqrt{D})$ scaling for the spectral-outlier mode in the thermodynamic limit $N \to \infty$ (nor do they test $t_{\mathrm{end}}^{\mathrm{all}}$ beyond $L=8\text{--}11$ for $N \ge 12$, higher dimensions $d \ge 2$, or the complexity-based branch definitions of Taylor–McCulloch and Weingarten).

---

## 2. Literature Context (Only Opened Sources)

- **C. J. Riedel**, *"Wavefunction branches demand a definition!"*, Quantum Views **9**, 85 (2025), [arXiv:2506.15663](https://arxiv.org/abs/2506.15663): poses the question of whether branch formation stops or recoheres before, concurrently with, or after thermalization, noting it is sharp only once a branch definition is fixed.
- **P. Strasberg and J. Schindler**, *"Shearing Off the Tree: Emerging Branch Structure and Born's Rule in an Equilibrated Multiverse"*, [arXiv:2310.06755v3](https://arxiv.org/abs/2310.06755) (v3, Feb 2026): studies inhomogeneous histories $|\psi(m)\rangle$ in an equilibrated random-matrix model with fixed $t_{j+1}-t_j \in [19.5\tau, 20.5\tau]$ ($L=25, 250$), showing Born-atypical branches recohere strongly. Does not measure recoherence onset time against thermalization in a local chaotic spin chain.
- **P. Strasberg, J. Schindler, J. Wang, and A. Winter**, *"Approximate Decoherence, Recoherence and Records in Isolated Quantum Systems"*, [arXiv:2601.19703v2](https://arxiv.org/abs/2601.19703) (v2, Nov 2026): gives the asymptotic packing bound $e^{(D-1)\epsilon^2} \lesssim N_{\mathbb{C}}(D,\epsilon) \lesssim e^{O(D\epsilon^2 \ln \epsilon^{-1})}$ and numerical random-matrix analysis of Hamming distance, localization, Petz purity, and inhomogeneous histories ($L=25,100,200$). Footnote 2 notes without figures that the spin chain of `2406.15577` shows similar Born-correlated recoherence; does not compare $t_{\mathrm{end}}$ against $t_{\mathrm{th}}(N)$ or analyze scaling with $N$.
- **J. Wang and P. Strasberg**, *"Decoherence of Histories: Chaotic Versus Integrable Systems"*, Phys. Rev. Lett. **134**, 220401 (2025), [arXiv:2406.15577](https://arxiv.org/abs/2406.15577): evaluates short histories ($L \in \{2,3,4,5\}$) in the PBC NNN-XXZ chain and tilted-field Ising chain, extracting $D^{-\alpha}$ scaling; explicitly notes in its Outlook that long histories $L \gg 1$ remain open.
- **P. Strasberg, T. E. Reinhard, and J. Schindler**, *"First Principles Numerical Demonstration of Emergent Decoherent Histories"*, Phys. Rev. X **14**, 041027 (2024), [arXiv:2304.10258](https://arxiv.org/abs/2304.10258): random-matrix short-history ($L \le 5$) scaling.
- **P. Strasberg**, *"Redundant Records of the Past: Unifying Quantum Darwinism and Decoherent Histories"*, [arXiv:2610.09845v2](https://arxiv.org/abs/2610.09845) (Oct 2026) and **C. J. Riedel, W. H. Zurek, and M. Zwolak**, *"The rise and fall of redundancy in decoherence and quantum Darwinism"*, [arXiv:1205.3197v2](https://arxiv.org/abs/1205.3197) (v2, Mar 2013): establish that equal-time redundancy decays on relaxation timescales whereas past redundancy can persist (motivating PC-015375's focus on non-record-based or growing-$L(t)$ history criteria).
- **J. K. Taylor and I. P. McCulloch**, *"Wavefunction branching: when you can't tell pure states from mixed states"*, Quantum **9**, 1670 (2025), [arXiv:2308.04494](https://arxiv.org/abs/2308.04494) (explicitly leaves timescale comparison with thermalization open in its Conclusion) and **D. Weingarten**, *"Macroscopic Reality from Quantum Complexity"*, Found. Phys. **52**, 45 (2022), [arXiv:2105.04545](https://arxiv.org/abs/2105.04545).

---

## 3. Exact Definitions

Let $H$ act on Hilbert space $\mathcal{H}$ of dimension $D$ ($\hbar = 1$), with complete orthogonal projectors $\{\Pi_x\}_{x=0}^{M-1}$ ($\Pi_x \Pi_y = \delta_{xy}\Pi_x$, $\sum_x \Pi_x = I$, ranks $D_x = \operatorname{Tr}\Pi_x$), normalized initial state $|\psi_0\rangle$, fixed time step $\Delta t > 0$, tolerance $\epsilon \in (0,1)$, and null cutoff $q_{\mathrm{null}} = 10^{-30}$.

### 3.1 Fine-grained histories, Born-typical sets, and branch counts
At time $t$ with growing history length $L = \lfloor t / \Delta t \rfloor$, for $\mathbf{x} = (x_L, \dots, x_1) \in \{0,\dots,M-1\}^L$:
$$|\psi'(\mathbf{x})\rangle = \Pi_{x_L} U_{\Delta t} \cdots \Pi_{x_1} U_{\Delta t} |\psi_0\rangle, \qquad q(\mathbf{x}) = \|\psi'(\mathbf{x})\|^2, \qquad |\psi(\mathbf{x})\rangle = \frac{|\psi'(\mathbf{x})\rangle}{\sqrt{q(\mathbf{x})}}\;\;(q(\mathbf{x}) > q_{\mathrm{null}}),$$
where $U_{\Delta t} = e^{-iH\Delta t}$. The normalized decoherence functional (NDF) is $G_{\mathbf{x},\mathbf{x}'} = \langle \psi(\mathbf{x})|\psi(\mathbf{x}')\rangle$, block-diagonal in $x_L$.

- **All non-null histories:** $G_{\max}^{\mathrm{all}}(L) = \max_{\mathbf{x}\neq \mathbf{x}'} |G_{\mathbf{x},\mathbf{x}'}|$, with $L_{\mathrm{end}}^{\mathrm{all}} = \min\{L \ge 1 : G_{\max}^{\mathrm{all}}(L) > \epsilon\}$ and $t_{\mathrm{end}}^{\mathrm{all}} = \Delta t\, L_{\mathrm{end}}^{\mathrm{all}}$.
- **Born-typical subset $\mathcal{T}_\eta(L)$:** Sort all histories by descending $q(\mathbf{x})$ and retain the smallest prefix whose cumulative weight satisfies $\sum_{\mathbf{x}\in \mathcal{T}_\eta(L)} q(\mathbf{x}) \ge \eta$ ($\eta \in \{0.99, 0.90, 0.50\}$). Define $G_{\max}^{\mathrm{typ},\eta}(L) = \max_{\mathbf{x}\neq\mathbf{x}'\in\mathcal{T}_\eta(L)} |G_{\mathbf{x},\mathbf{x}'}|$ and $t_{\mathrm{end}}^{\mathrm{typ},\eta} = \Delta t \cdot \min\{L : G_{\max}^{\mathrm{typ},\eta}(L) > \epsilon\}$.
- **Valid branch counts:**
  - Strict count: $S_\epsilon(L) = |\{\mathbf{x} : q(\mathbf{x}) > q_{\mathrm{null}},\; \max_{\mathbf{y}\neq\mathbf{x}} |G_{\mathbf{x},\mathbf{y}}| \le \epsilon\}|$.
  - Conflict-graph greedy independent set: $B_\epsilon^{\mathrm{greedy}}(L)$, obtained by iteratively picking the surviving non-null vertex of minimum degree in the conflict graph $|G_{\mathbf{x},\mathbf{y}}| > \epsilon$ and removing it and its neighbors (lower bound on the maximum mutually $\epsilon$-decoherent subset).
- **Exact extreme-pair upper bounds (computable to $L \gg 1$):** For the two Hamming-1 pairs $(0^L, 0^{L-1}1)$ and $(1^L, 1^{L-1}0)$, let $L_{0^L}(\epsilon) = \min\{L \ge 2 : |G_{0^L, 0^{L-1}1}| > \epsilon\}$ and $L_{1^L}(\epsilon) = \min\{L \ge 2 : |G_{1^L, 1^{L-1}0}| > \epsilon\}$. Whenever both histories exceed $q_{\mathrm{null}}$,
  $$t_{\mathrm{end}}^{\mathrm{all}}(\epsilon, \Delta t, N) \le \Delta t \cdot \min\bigl(L_{0^L}(\epsilon),\, L_{1^L}(\epsilon)\bigr).$$
  We propagate normalized vectors and track $\log_{10} q(0^L)$ to prevent float64 underflow at large $L$.
- **Inhomogeneous (frequency) histories:** $|\psi'(n; L)\rangle = \sum_{\mathbf{x}:\,\#_1(\mathbf{x})=n} |\psi'(\mathbf{x})\rangle$ ($n = 0, \dots, L$), propagated exactly in $O(L^2)$ matrix-vector multiplies via $|\psi'_0(n; L+1)\rangle = \Pi_0 U_{\Delta t}(|\psi'_0(n;L)\rangle + |\psi'_1(n;L)\rangle)$ and $|\psi'_1(n; L+1)\rangle = \Pi_1 U_{\Delta t}(|\psi'_0(n-1;L)\rangle + |\psi'_1(n-1;L)\rangle)$.

### 3.2 Independent local/coarse thermalization times
For the same $(H, \Pi_0, |\psi_0\rangle)$ evolving unitarily with **no** intermediate projections, let $p_0(t) = \langle \psi(t)|\Pi_0|\psi(t)\rangle$ and $p_{\mathrm{diag}} = \sum_\alpha |\langle E_\alpha|\psi_0\rangle|^2 \langle E_\alpha|\Pi_0|E_\alpha\rangle$ (with $p_{\mathrm{eq}} = D_0/D$).
- $t_{1/e}$: first time $|p_0(t) - p_{\mathrm{diag}}| \le e^{-1}|p_0(0) - p_{\mathrm{diag}}|$.
- $t_{0.1}$: first time $|p_0(t) - p_{\mathrm{diag}}| \le 0.1|p_0(0) - p_{\mathrm{diag}}|$ (we also report the last excursion $t_{0.1}^{\mathrm{last}}$ and late-time fluctuation $\max_{t \ge t_{\max}/2} |p_0(t) - p_{\mathrm{diag}}|$).
- Complementary checks: single-site relaxation $t_{z_0,1/e}$ (for $\langle Z_0(t)\rangle$), half-chain entanglement saturation time $t_{S,0.9}$ (first time $S_{\mathrm{vN}}(t) \ge S_0 + 0.9(S_{\mathrm{plat}} - S_0)$), and effective dimension $D_{\mathrm{eff}} = (\sum_\alpha |\langle E_\alpha|\psi_0\rangle|^4)^{-1}$.

**Exact symmetry theorem for NNN-XXZ:** For $(N = 4k+2, S_z = 0)$ and $(N = 4k, S_z = 1)$, $S_z^L - S_z^R = 2n_\uparrow^L - (N/2 + S_z) \equiv N/2 - S_z \pmod 2$ is always an odd integer ($2k+1$ and $2k-1$, respectively), so $\{S_z^L - S_z^R = 0\}$ is strictly empty. The half-chain swap $R = T_{N/2}$ commutes with $H$ and maps $\Pi_0 \leftrightarrow \Pi_1$ strictly, giving $D_0 = D_1 = D/2$. Moreover, $R$ acts as $(-1)^k$ on both momentum eigenstates $|\pm k\rangle$, so even within degenerate $\pm k$ doublets every eigenstate of $H$ can be chosen an eigenstate of $R$ with $\langle E_\alpha|\Pi_0|E_\alpha\rangle = \langle E_\alpha|R\Pi_0 R|E_\alpha\rangle = \langle E_\alpha|\Pi_1|E_\alpha\rangle = 1/2$, giving $p_{\mathrm{diag}} = p_{\mathrm{eq}} = 1/2$ for every initial state (barring accidental degeneracies between opposite-$R$-parity sectors). Confirmed numerically to $5$ digits in all ED runs ($N = 6\text{--}14$).

*(Important accuracy check caught and fixed:)* In `xxz_scaling.json`, the Chebyshev thermalization routine used the second-half window average over $[t_{\max}/2, t_{\max}]$ as a proxy for $p_{\mathrm{diag}}$. For `MidE` and `Haar+` at $N=16,18$ this agrees with $0.5$ to within $0.0021$ ($p_{\mathrm{diag}} = 0.4995, 0.4986, 0.5003, 0.5021$), but for the slow domain-wall state `DW` the chain had not yet equilibrated by $t = 80$ ($N=16$) or $t=100$ ($N=18$), biasing the window proxy to $0.6177$ and $0.6119$. We therefore ran `check_dw_longtime.py` (`data/dw_longtime_16_18.json`) directly against the exact $p_{\mathrm{diag}} = 0.5$ up to $t=200$, obtaining:
- $N=16$ `DW`: $p(50)=0.6637$, $p(100)=0.6035$, $p(150)=0.6147$, $p(200)=0.4575$, $t_{1/e} = 17.0$, $t_{0.1} = 167.0$ (replacing biased `13.0, 23.0`).
- $N=18$ `DW`: $p(50)=0.6751$, $p(100)=0.6003$, $p(150)=0.5909$, $p(200)=0.7269$, $t_{1/e} = 37.0$, $t_{0.1} > 200$ (replacing biased `24.5, 62.5`).

All tables and Figure 2(c) below use these exact $p_{\mathrm{diag}} = 0.5$ values.

---

## 4. Exact Weingarten-Haar Analytic Benchmark

**Proposition (Annealed Petz purity of Haar-random histories).** Let $U_1, \dots, U_k$ be independent Haar-random unitaries on $\mathbb{C}^D$, and let $\Pi_{x_j}$ be orthogonal projectors of rank $r_j = p_j D$ ($1 < r_j < D$). Define $M_k = \Pi_{x_k} U_k \cdots \Pi_{x_1} U_1$ ($M_0 = I$), $X_k = M_k M_k^\dagger$, $t_1(k) = \operatorname{Tr} X_k$, and $t_2(k) = \operatorname{Tr}(X_k^2)$. Then the annealed Petz purity $P_{\mathrm{ann}}(k) := \mathbb{E}[t_2(k)] / \mathbb{E}[t_1(k)^2]$ satisfies:
1. **Exact recursion:** $P_{\mathrm{ann}}(k+1) = \dfrac{P_{\mathrm{ann}}(k) + a_{k+1}}{1 + a_{k+1} P_{\mathrm{ann}}(k)}$ with $P_{\mathrm{ann}}(0) = \dfrac{1}{D}$ and $a_j = \dfrac{D - r_j}{D r_j - 1}$.
2. **Exact $\tanh$-addition closed form:**
   $$\frac{1 + P_{\mathrm{ann}}(k)}{1 - P_{\mathrm{ann}}(k)} = \frac{D+1}{D-1}\prod_{j=1}^k \frac{(r_j+1)(D-1)}{(r_j-1)(D+1)}, \qquad P_{\mathrm{ann}}(k) = \frac{(D+1)\prod_{j=1}^k \frac{r_j(r_j+1)}{D(D+1)} - (D-1)\prod_{j=1}^k \frac{r_j(r_j-1)}{D(D-1)}}{(D+1)\prod_{j=1}^k \frac{r_j(r_j+1)}{D(D+1)} + (D-1)\prod_{j=1}^k \frac{r_j(r_j-1)}{D(D-1)}}.$$
3. **Large-$D$ limit (fixed $p_j = r_j/D$):** $P_{\mathrm{ann}}(k) = \tanh\!\bigl(\frac{1}{D} + \frac{1}{D}\sum_{j=1}^k \frac{1-p_j}{p_j} + O(D^{-3})\bigr) = \frac{1}{D}\bigl(1 + \sum_{j=1}^k \frac{1-p_j}{p_j}\bigr) + O(D^{-3})$ (since the $D^{-2}$ term vanishes identically in both $\operatorname{artanh}(1/D)$ and $\operatorname{artanh}(a_j)$).
4. **Exact $L=2$ Hamming-1 overlap:** For any two orthogonal unit vectors $|\phi_0\rangle \perp |\phi_1\rangle$,
   $$\frac{\mathbb{E}\bigl[|\langle \phi_0|U_2^\dagger \Pi_{x_2} U_2|\phi_1\rangle|^2\bigr]}{\mathbb{E}\bigl[\langle \phi_0|U_2^\dagger \Pi_{x_2} U_2|\phi_0\rangle\,\langle \phi_1|U_2^\dagger \Pi_{x_2} U_2|\phi_1\rangle\bigr]} = \frac{D - r_2}{D r_2 - 1} = \frac{1 - p_2}{p_2 D} + O(D^{-3}).$$

*Proof.* Write $Q_j = U_j^\dagger \Pi_{x_j} U_j$. By unitary invariance (Schur–Weyl duality on $(\mathbb{C}^D)^{\otimes 2}$), $\mathbb{E}[Q_j \otimes Q_j] = c_I (I\otimes I) + c_S \mathbb{S}$, where $\mathbb{S}$ is the swap operator. Taking traces with $I\otimes I$ and $\mathbb{S}$ (using $\operatorname{Tr} Q_j = \operatorname{Tr}(Q_j^2) = r_j$) gives $c_I D^2 + c_S D = r_j^2$ and $c_I D + c_S D^2 = r_j$, solved by
$$c_I = \frac{r_j(Dr_j - 1)}{D(D^2-1)}, \qquad c_S = \frac{r_j(D - r_j)}{D(D^2-1)}.$$
Using $\operatorname{Tr}(X_{j-1} Q_j)^2 = \operatorname{Tr}[(X_{j-1}\otimes X_{j-1})(Q_j\otimes Q_j)]$ and $\operatorname{Tr}[(X_{j-1} Q_j)^2] = \operatorname{Tr}[(X_{j-1}\otimes X_{j-1})\mathbb{S}(Q_j\otimes Q_j)]$ (where $X_{j-1} = M_{j-1} M_{j-1}^\dagger$ is independent of $U_j$; note cyclicity gives $\operatorname{Tr}((M_j^\dagger M_j)^2) = \operatorname{Tr}((X_{j-1}Q_j)^2)$), the pair $(\mathbb{E}[t_1^2], \mathbb{E}[t_2])^T$ evolves by the symmetric transfer matrix $T_j = \begin{pmatrix} c_I & c_S \\ c_S & c_I \end{pmatrix}$ with eigenvectors $(1,\pm 1)^T$ and eigenvalues $\lambda_\pm(r_j) = c_I \pm c_S = \frac{r_j(r_j \pm 1)}{D(D \pm 1)}$. Decomposing the initial condition $(t_1(0)^2, t_2(0))^T = (D^2, D)^T = \frac{D(D+1)}{2}(1,1)^T + \frac{D(D-1)}{2}(1,-1)^T$ yields (1)–(3) immediately. For (4), contract $\mathbb{E}[Q_2\otimes Q_2]$ with $|\phi_0\rangle\langle\phi_1|\otimes|\phi_1\rangle\langle\phi_0|$ (yielding $c_S$) and with $|\phi_0\rangle\langle\phi_0|\otimes|\phi_1\rangle\langle\phi_1|$ (yielding $c_I$); their ratio is $c_S/c_I = a_2$. $\square$

All identities are verified symbolically in `verify_weingarten_sym.py` and numerically in `data/haar_and_weingarten.json`:
- **Independent Haar MC ($100$ trials):** Exact matches MC to $\le 3\%$ across all $k \le 10$ (e.g., $D=80, p=0.5, k=8$: exact `0.11206`, MC `0.11168`, asymp `0.11250`; $D=80, p=0.3, k=6$: exact `0.18547`, MC `0.18319`; $D=160, p=0.5, k=10$: exact `0.06865`, MC `0.06850`).
- **Fixed Haar unitary $U$ ($25$ trials):** Starts shifted by $(1-p_0)/r_0$ because $T_0 = \Pi_0 U \Pi_0$ already restricts rank to $r_0$ on the right, then tracks the same slope before slight superlinear growth at large $k$ due to eigenvalue fluctuations above the Życzkowski–Sommers radius $\sqrt{p_0}$.
- **$L=2$ overlap check ($2{,}000$ samples):** $D=40, r_2=20$: MC $0.0263 \pm 0.0006$ vs theory $0.0250$; $D=80, r_2=24$: MC $0.0289 \pm 0.0006$ vs $0.0292$; $D=80, r_2=60$: MC $0.00430 \pm 0.00010$ vs $0.00417$.

**Heuristic Rayleigh union-bound scaling:** For a balanced binary projector ($p_0 = p_1 = 1/2$) and suffix length $k = L-1$, propagating two orthogonal states $|\phi_0\rangle \in \mathcal{H}_0, |\phi_1\rangle \in \mathcal{H}_1$ by $M_{\mathbf{s}}$ gives $\mathbb{E}[|G_{(\mathbf{s},0),(\mathbf{s},1)}|^2] \sim L/D$ (linear in $L$, not $1/D$!). Treating the $K = 2^{L-1}$ Hamming-1 pairs $(\mathbf{s},0), (\mathbf{s},1)$ as approximately independent complex Gaussians with Rayleigh tail $\Pr[|G| > x] \approx e^{-x^2/(L/D)}$ gives:
$$G_{\max}^{\mathrm{Haar}}(L) \approx \sqrt{\frac{L(L-1)\ln 2}{D}} \implies L_{\mathrm{end}}^{\mathrm{Haar}}(\epsilon, D) \approx \frac{1}{2} + \sqrt{\frac{1}{4} + \frac{\epsilon^2 D}{\ln 2}} \simeq \frac{1}{2} + \epsilon \sqrt{\frac{D}{\ln 2}}$$
(the exact positive root of $L(L-1) = \epsilon^2 D/\ln 2$, differing from $1 + \epsilon\sqrt{D/\ln 2}$ by a minor $0.5$ offset).
For biased coarse-grainings ($p_0 \neq p_1$), the worst-case suffix $p_{\min}^{L-1}$ amplifies purity by $(1-p_{\min})/p_{\min}$ (explaining why `all` histories recohere much earlier than Born-typical histories, since $\sum_x p_x (1-p_x)/p_x = M - 1 = 1$ independent of $p_0$!). Figure 1 confirms quantitative agreement with a single fixed Haar unitary across $D = 56, 120, 252, 500, 792$ (`L=10`: $0.781$ vs $1.055$ [capped by 1], $0.704$ vs $0.721$, $0.457$ vs $0.498$, $0.358$ vs $0.353$, $0.250$ vs $0.281$).

![Weingarten purity and fixed-Haar G_max benchmark](figures/fig1_weingarten_haar.png)

---

## 5. Models, Chaos Verification, and Numerical Accuracy Checks

1. **Level-spacing ratio $\langle r \rangle$** (middle $50\%$ of eigenvalues, GOE $\approx 0.5307$, Poisson $\approx 0.3863$; `data/chaos_checks.json`):
   - NNN-XXZ PBC ($N=14, 2S_z=2, k=1$, dim $=212$, no spin-flip or reflection symmetry): $(\Delta_1, \Delta_2) = (0.8, 0.5) \implies \langle r \rangle = 0.5518$; $(1.5, 0.5) \implies 0.5352$; integrable $(1.5, 0.0) \implies 0.3547$.
   - Tilted-field Ising OBC ($J=1.0, h_x=-1.05, h_z=0.5, h_{z,0}=0.15$ breaking reflection symmetry): $N=8 \implies 0.5156$; $N=10 \implies 0.5404$ (vs $h_{z,0}=0.05$: $0.4911, 0.5041$).
2. **Chebyshev vs. ED validation** (`N=12`, NNN-XXZ(0.8,0.5), $\Delta t=20.0$, `DW`, Chebyshev order $K=135$, tolerance $10^{-13}$): max state error $= 3.59 \times 10^{-15}$, max $|G_{\max}^{\mathrm{all}}|$ error over $L=1\text{--}6$ $= 1.07 \times 10^{-14}$.
3. **Factorized $H_L - H_R$ basis transform** (Ising `halfE`, $N=8$): verified against explicit Kronecker matrix `VB` to $< 10^{-13}$ for both 1D vectors and 2D batches.
4. **Null-cutoff convergence** (NNN-XXZ `N=12, dt=5.0, DW`, $L=1\text{--}9$): $q_{\mathrm{null}} \in \{10^{-30}, 10^{-20}, 10^{-12}\}$ yields identical $G_{\max}^{\mathrm{all}}$ to all printed digits: `[0.00000, 0.13577, 0.32201, 0.37649, 0.44454, 0.54005, 0.56363, 0.58747, 0.60019]`.
5. **Initial-state seed fluctuations** (NNN-XXZ `Haar+`, 5 seeds `42..46`):
   - $N=8, \Delta t=5.0$: $L_{\mathrm{end}}^{\mathrm{all}}(0.3) \in [3,3,4,4,3]$, $G_{\max}(L_{\max}) = 0.8656 \pm 0.0086$.
   - $N=10, \Delta t=5.0$: $L_{\mathrm{end}}^{\mathrm{all}}(0.3) \in [6,3,6,6,5]$, $G_{\max}(L_{\max}) = 0.5870 \pm 0.0440$.
   - $N=12, \Delta t=5.0$: $L_{\mathrm{end}}^{\mathrm{all}}(0.3) \in [9,9,8,9,9]$, $G_{\max}(L_{\max}) = 0.3594 \pm 0.0210$.
   - $N=12, \Delta t=20.0$: $L_{\mathrm{end}}^{\mathrm{all}}(0.3) \in [\text{>10},\text{>10},\text{>10},8,\text{>10}]$, $G_{\max}(L_{\max}) = 0.2751 \pm 0.0211$.

---

## 6. Main Results: Time-Ordering Phase Diagram in NNN-XXZ(0.8, 0.5)

Initial states: `DW` (maximum-imbalance product state, near top energy edge), `MidE` (computational basis state in $\Pi_0$ with $|E_{\mathrm{diag}}| \le 0.6$ and imbalance $\ge 2$), and `Haar+` (Haar-random state in $\Pi_0$, seed 42). Table below reports $\epsilon = 0.30$ (see §7 for $\epsilon \in \{0.1,0.2,0.3,0.5,0.7\}$). Values for `DW` $N=16, 18$ use the exact $p_{\mathrm{diag}} = 0.5$ run `dw_longtime_16_18.json`.

| $N$ | $D$ | State | $D_{\mathrm{eff}}$ ($D_{\mathrm{eff}}/D$) | $t_{1/e}$ | $t_{0.1}$ | $t_{S,0.9}$ | $\Delta t=1$: $t_{\mathrm{all}}$ ($t_{90}$) | $\Delta t=2$: $t_{\mathrm{all}}$ ($t_{90}$) | $\Delta t=5$: $t_{\mathrm{all}}$ ($t_{90}$) | $\Delta t=20$: $t_{\mathrm{all}}$ ($t_{90}$) | $\min(L_{0^L},L_{1^L})$ ($\Delta t=20$) | $L_{\mathrm{inhom}}^{\mathrm{all}}$ ($90\%$) ($\Delta t=5$) |
|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 20 | DW | 5.9 (0.30) | 2.00 | 2.25 | 2.0 | 2 (3) | 4 (4) | 15 (15) | 40 (40) | 2 | 3 (3) |
| 6 | 20 | Haar+ | 12.2 (0.61) | 1.25 | 1.75 | 5.0 | 2 (2) | 6 (6) | 15 (15) | 60 (60) | 3 | 5 (5) |
| 8 | 56 | DW | 13.6 (0.24) | 3.25 | 3.75 | 4.0 | 2 (4) | 4 (8) | 20 (20) | 40 (40) | 2 | 4 (9) |
| 8 | 56 | MidE | 25.6 (0.46) | 2.25 | 2.75 | 4.5 | 2 (3) | 4 (6) | 15 (15) | 40 (40) | 2 | 6 (13) |
| 8 | 56 | Haar+ | 31.7 (0.57) | 1.75 | 3.00 | 2.5 | 2 (2) | 6 (6) | 15 (15) | 80 (80) | 8 | 6 (18) |
| 10 | 252 | DW | 22.1 (0.09) | 5.00 | 6.25 | 5.5 | 2 (5) | 6 (10) | 15 (15) | 40 (40) | 2 | 6 (7) |
| 10 | 252 | MidE | 86.9 (0.34) | 3.75 | 4.50 | 5.0 | 2 (4) | 8 (12) | 25 (25) | 80 (80) | 13 | 19 (30) |
| 10 | 252 | Haar+ | 115.5 (0.46) | 2.00 | 3.25 | 5.0 | 2 (2) | 8 (8) | 30 (30) | 100 (100) | 10 | 9 (49) |
| 12 | 792 | DW | 36.9 (0.05) | 6.75 | 10.00 | 7.0 | 2 (6) | 4 (10) | 15 (15) | 80 (80) | 9 | 11 (18) |
| 12 | 792 | MidE | 321.8 (0.41) | 4.00 | 5.00 | 6.5 | 2 (4) | 6 (10) | 40 (40) | 200 (200) | 18 | 16 (>120) |
| 12 | 792 | Haar+ | 397.4 (0.50) | 2.50 | 4.75 | 6.5 | 2 (2) | 12 (14) | 45 (45) | >200 (>200) | 17 | 16 (>120) |
| 14 | 3432 | DW | 48.9 (0.014) | 11.25 | 19.50 | 9.0 | 2 (8) | 4 (12) | 20 (25) | 80 (80) | 7 | 11 (24) |
| 14 | 3432 | MidE | 1211 (0.35) | 3.75 | 6.00 | 7.5 | 2 (4) | 4 (8) | >45 (>45) | >180 (>180) | 28 | 19 (>120) |
| 14 | 3432 | Haar+ | 1693 (0.49) | 3.00 | 5.50 | 7.5 | 2 (3) | 16 (>18) | >45 (>45) | >180 (>180) | 15 | 21 (>120) |
| 16 | 11440 | DW | — | 17.0* | 167.0* | 11.0 | — | 4 (14) | >40 (>40) | 120 (120) | 17 | 16 (26) |
| 16 | 11440 | MidE | — | 6.0 | 8.0 | 9.0 | — | 4 (14) | >40 (>40) | >160 (>160) | 20 | 25 (>80) |
| 16 | 11440 | Haar+ | — | 3.5 | 7.0 | 8.0 | — | >16 (>16) | >40 (>40) | >160 (>160) | 16 | 32 (>80) |
| 18 | 48620 | DW | — | 37.0* | >200* | 12.0 | — | — | — | — | 24 | — |
| 18 | 48620 | MidE | — | 5.5 | 7.5 | 9.0 | — | — | — | — | >60** | — |
| 18 | 48620 | Haar+ | — | 4.0 | 8.0 | 9.0 | — | — | — | — | 47 | — |

*\*Measured against exact $p_{\mathrm{diag}} = 0.5$ in `check_dw_longtime.py`. \*\*At $\Delta t = 5.0$, `MidE` $N=18$ crosses at $L_{1^L} = 30$ ($t = 150$), whereas `Haar+` at $\Delta t = 20.0$ crosses at $L_{1^L} = 47$ (vs Haar prediction $80.0$ [$80.5$ with $+1$ offset]).*
*(Single-site thermalization $t_{z_0,1/e} = 1.0\text{--}3.5$ across all sizes; late-time fluctuations $\max |p_0 - 0.5|$ for `MidE`/`Haar+` decay cleanly: $0.19 \to 0.086 \to 0.039 \to 0.018 \to 0.008 \to 0.004$ for $N = 8 \to 18$.)*

### 6.1 Key Quantitative Findings

1. **Short-$\Delta t$ pre-thermal recoherence (`before`):** For $\Delta t = 1.0, 2.0$ and product states localized in $\Pi_0$, the initial leakage into $\Pi_1$ is small and quasi-local near the left/right boundary, so distinct histories entering $\Pi_1$ overlap strongly (`ham=1`). Hence $t_{\mathrm{end}}^{\mathrm{all}} = 2.0\text{--}4.0$ stays $O(1)$ while $t_{0.1}(N)$ grows diffusively ($2.25 \to 167$ for `DW`, $2.25 \to 8.0$ for `MidE`), yielding $t_{\mathrm{end}}^{\mathrm{all}} < t_{1/e} \le t_{0.1}$ cleanly by $N=12\text{--}16$ (even for `MidE` at $\Delta t=2.0$: $4.0/6.0 = 0.67$ at $N=14$, $4.0/8.0 = 0.50$ at $N=16$).
2. **Equilibrated-$\Delta t$ bulk scaling (short $L$):** At $\Delta t = 20.0$ and $L \le 10$ before outlier takeover, interpolated fine-history $L_{\mathrm{end}}^{\mathrm{all}}(\epsilon=0.20)$ tracks the Weingarten-Haar prediction $\tfrac{1}{2} + \sqrt{\tfrac{1}{4} + 0.04 D/\ln 2}$ (asymptotic slope $0.2/\sqrt{\ln 2} = 0.240$): `MidE` gives $L/\sqrt{D} = [0.288, 0.195, 0.161, 0.217]$ for $N=6,8,10,12$ ($R^2(\sqrt{D}) = 0.951$ vs $R^2(N) = 0.803$); `Haar+` gives $[0.392, 0.341, 0.200, 0.249]$ ($R^2(\sqrt{D}) = 0.940$ vs $R^2(N) = 0.824$).
3. **Spectral-outlier mechanism (`T_0 = \Pi_0 U_{\Delta t} \Pi_0`):** In the full Hilbert space, $T_0$ develops isolated outlier eigenvalues near $1$, localized near the slow ferromagnetic domain-wall top edge of the spectrum:
   - $N=10, \Delta t=20$: top $3$ $|\lambda| = [0.9709, 0.9030, 0.8981]$, $\langle E\rangle = 2.04$ ($E_{\max}=2.51$), $\langle\mathrm{imbal}\rangle = 2.94$, $1/\mathrm{IPR} = 12.9$, $P(T_0^{30}) = 0.901$.
   - $N=12, \Delta t=20$: top $3$ $|\lambda| = [0.9496, 0.9118, 0.8524]$, $\langle E\rangle = 2.74$ ($E_{\max}=3.05$), $\langle\mathrm{imbal}\rangle = 3.25$, $1/\mathrm{IPR} = 21.0$, $P(T_0^{30}) = 0.842$.
   - $N=14, \Delta t=20$: top $3$ $|\lambda| = [0.9965, 0.9860, 0.9667]$, $\langle E\rangle = 3.44$ ($E_{\max}=3.56$), $\langle\mathrm{imbal}\rangle = 4.17$, $1/\mathrm{IPR} = 29.7$, $P(T_0^{30}) = 0.405$ (and at $\Delta t=5.0$: $|\lambda_0| = 0.9989$).
   - **Bulk microcanonical control (`BULK_50`, middle $50\%$ of eigenstates, spectrum edges stripped):** At $\Delta t=20.0$, top $|\lambda|$ remains elevated above the Haar disk radius $\sqrt{0.5} \approx 0.707$ across a $14\times$ increase in $D_{0,\mathrm{shell}}$: $N=10$ ($D_{0s}=63$): $0.8771, P(T_0^{30})=0.253$; $N=12$ ($D_{0s}=198$): $0.8170, P(T_0^{30})=0.241$; $N=14$ ($D_{0s}=858$): $0.8433, P(T_0^{30})=0.233$ (vs Haar $(1+15)/858 = 0.0186$, $12.5\times$ higher!). At $\Delta t=5.0$, $P(T_0^{30}) = 0.529, 0.518, 0.597$. Thus slow hydrodynamic modes sustain anomalous contraction even without spectrum edges.
   - **Upper bound comparison vs. Haar prediction ($\Delta t = 20.0, \epsilon = 0.30$):**
     - $N=14$ ($D=3{,}432$, Haar $L_{\mathrm{end}} = 21.6$ [$22.1$ with $+1$ offset]): $\min(L_{0^L}, L_{1^L}) = 7$ (`DW`), $28$ (`MidE`), $15$ (`Haar+`).
     - $N=16$ ($D=11{,}440$, Haar $L_{\mathrm{end}} = 39.0$ [$39.5$ with $+1$ offset]): $\min(L_{0^L}, L_{1^L}) = 17$ (`DW`), $20$ (`MidE`), $16$ (`Haar+`).
     - $N=18$ ($D=48{,}620$, Haar $L_{\mathrm{end}} = 80.0$ [$80.5$ with $+1$ offset]): $\min(L_{0^L}, L_{1^L}) = 24$ (`DW`), $>60$ (`MidE`), $47$ (`Haar+`).
   - **Inclusion in Born-typical set $\mathcal{T}_{0.90}(L)$:** Because $|\lambda_0|^2 > 1/2$, $q(0^L)$ dominates the uniform typical weight $2^{-L}$ exponentially ($2^L q(0^L) \sim 10^{11}\text{--}10^{23}$ at $L=60\text{--}80$; e.g., $10^{11.15}$ for `N=12 MidE L=60`, $10^{12.69}$ for `N=12 Haar+ L=60`, and $10^{22.90}$ for `N=16 DW L=80`). Direct verification against the actual descending-weight quantile $w_{\mathrm{thresh},90}$ of $\mathcal{T}_{0.90}(L)$ confirms **`zeroL_in_typ90 = True` in all 24/24 tested cases** ($N = 10,12,14,16$; `DW`/`MidE`/`Haar+`; $\Delta t = 5, 20$; $L = 8\text{--}10$), with excess ratio $w_{0^L}/w_{\mathrm{thresh},90} \in [1.75, 488]$ (min `1.747` at `N=16 MidE dt=20 L=8`, max `488.3` at `N=12 DW dt=5 L=10`), e.g., at $N=14, \Delta t=20, L=9$: `DW` $w_{0^L} = 1.43\times 10^{-1}$ vs $9.53\times 10^{-4}$; `MidE` $4.71\times 10^{-3}$ vs $1.74\times 10^{-3}$; `Haar+` $6.70\times 10^{-3}$ vs $1.74\times 10^{-3}$. By $R = T_{N/2}$ symmetry $T_1$ has identical outliers; every winning bound at $N=14,16,18$ ($\Delta t=20$) is $L_{1^L}$, with $2^L q(1^L) = 10^{3.37}, 10^{8.52}$ at the $N=18$ `DW` and `Haar+` crossings $L_{1^L}=24,47$ (direct membership of $1^L$ in $\mathcal{T}_{0.90}(L)$ is not checked at $L=24,47$).
   - **Honest scaling-fit assessment (no asymptotic overclaim):** OLS fits of $L_{0^L}(0.3)$ at $\Delta t = 20.0$ yield: for `MidE` ($N=6\text{--}16$, $L=[2,2,15,21,32,60]$), linear-in-$N$ gives slope $5.51 \pm 0.97$ ($R^2 = 0.889$), exponential-in-$N$ gives rate $0.367 \pm 0.057$ ($R^2 = 0.911$, consistent with $s/2 = \ln 2/2 = 0.347$), and linear-in-$\sqrt{D}$ gives $R^2 = 0.976$; for `Haar+` ($N=6\text{--}14$, $L=[3,11,14,24,23]$), linear-in-$N$ gives $2.65 \pm 0.46$ ($R^2 = 0.918$) vs $R^2(\sqrt{D}) = 0.657$. Single-realization fluctuations and asymmetry between $L_{0^L}$ and $L_{1^L}$ (due to $|\psi_0\rangle \in \Pi_0$ and subspace symmetries) prevent claiming a settled asymptotic $O(N)$ vs $O(\sqrt{D})$ law from $N \le 18$.
4. **Branch-count saturation ($S_{0.3}(L)$ and $B_{0.3}^{\mathrm{greedy}}(L)$ at $\Delta t = 5.0$):**
   - `N=8 DW`: $S_{0.3} = [2,4,8,10,4,2,1,0,0,0,0]$ (peaks at $L=4, t=20$, collapses to $0$ by $L=8$; $B_{0.3}^{\mathrm{greedy}}$ keeps growing slowly to $76$ at $L=10$).
   - `N=10 DW`: $S_{0.3} = [2,4,3,4,5,3,2,2,0,0]$ (peaks at $L=5, t=25$); `N=10 MidE`: peaks at $L=8$ ($110/256$, drops to $86/1024$ by $L=10$).
   - `N=12 DW`: $S_{0.3}$ still rises to $360/1024$ at $L=10$, while the surviving fraction has already sheared from $100\%$ ($L=2$) to $35.2\%$ ($L=10$). `N=14 DW`: $311/512$ ($60.7\%$) at $L=9$. `N=16 DW`: $256/256$ ($100\%$) through $L=8$.
5. **Maximizing history pairs:** Across nearly all NNN-XXZ(0.8, 0.5) cases at $L_{\max} = 8\text{--}10$ (`20/24` cases across `N=10..16`, `dt=5,20`; the four exceptions are `N=10 DW dt=20 [ham=2]`, `N=10 MidE dt=5 [ham=3]`, `N=12 Haar+ dt=20 [ham=2]`, and `N=16 Haar+ dt=20 [ham=4]`), the pair achieving $G_{\max}^{\mathrm{all}}$ has **Hamming distance 1** (differing at a single early step $k \in \{1,2,3,4\}$), matching the propagation-contraction mechanism of §4.

![NNN-XXZ scaling, dominant-mode recoherence, and time-ordering diagram](figures/fig2_xxz_scaling.png)

---

## 7. Robustness and Sensitivity Controls

1. **Tolerance $\epsilon$ and typicality fraction $\eta$** (NNN-XXZ `N=12`, $\Delta t = 5.0$):
   - `DW`: $L_{\mathrm{end}}^{\mathrm{all}} = \{0.1:2,\; 0.2:3,\; 0.3:3,\; 0.5:6,\; 0.7:{>}10\}$; $\eta = 0.90$ matches identically; $\eta = 0.50$ shifts to $\{0.1:4,\; 0.2:5,\; 0.3:6,\; 0.5:8,\; 0.7:{>}10\}$.
   - `MidE`: $L_{\mathrm{end}}^{\mathrm{all}} = \{0.1:4,\; 0.2:5,\; 0.3:8,\; 0.5:{>}10\}$; $\eta = 0.90$ identical; $\eta = 0.50$ shifts by $0\text{--}1$.
2. **Biased projector $\Pi_0 = \{S_z^L - S_z^R > 1\}$** ($p_0 = 0.103, 0.121, 0.143$ for $N=10,12,14$; global Haar state): Strongly separates `all` histories from Born-typical subsets, confirming the $(1-p_0)/p_0$ bias-amplification mechanism of §4! At $N=14, \Delta t = 20.0, \epsilon=0.30$: `all` crosses at $L=7$ (reaching $0.615$ at $L=9$, maximizing history `000010000` with $8/9$ steps in the minority subspace $\Pi_0$!), whereas $\eta=0.99$ stays at $0.209$, $\eta=0.90$ at $0.140$, and $\eta=0.50$ at $0.017$ ($36\times$ lower).
3. **Inhomogeneous frequency histories** ($L=1\text{--}120$, NNN-XXZ `DW`, $\Delta t=5.0$): $L_{\mathrm{inhom}}^{\mathrm{all}}(0.3) = 3, 4, 6, 11, 11, 16$ and $L_{\mathrm{inhom}}^{90\%}(0.3) = 3, 9, 7, 18, 24, 26$ for $N = 6,8,10,12,14,16$—confirming Strasberg–Schindler's Born-typical survival in a local chaotic spin chain and occurring systematically **after** fine-history recoherence. For `MidE` and `Haar+` at $N=12,14,16$, $L_{\mathrm{inhom}}^{90\%}(0.3) > 120$ (resp. $>80$ at $N=16$), while $L_{\mathrm{inhom}}^{\mathrm{all}}(0.3) = 16\text{--}32$ (due to the $n=0$ / $n=1$ outlier histories).
4. **3-way coarse-graining** ($S_z^L - S_z^R < -1$, $[-1,1]$, $>1$; ranks $[96,600,96]$ at $N=12$): Recoherence happens **even earlier** because the outer subspaces are smaller ($(1-p)/p = 7.25$): at $\Delta t=20.0$, `DW` hits $G_{\max}(L=2) = 0.380$ and $0.895$ by $L=6$; `Haar` hits $0.458$ at $L=4$ and $0.844$ at $L=6$.
5. **Wang–Strasberg parameters `(1.5, 0.5)` and integrable contrast `(1.5, 0.0)`:** At $(\Delta_1,\Delta_2)=(1.5,0.5)$ the `DW` state freezes ($t_{0.1} > 100$ for $N \ge 10$, $|\lambda_0(T_0, \Delta t=20)| = 0.9983, 0.9995, 1.0000$ for $N=10,12,14$), so recoherence occurs strictly **before** thermalization ($L_{\mathrm{all}}(\Delta t=5)=3,6,5$); `Haar+` thermalizes quickly ($t_{0.1} = 3.0, 4.5, 5.5, 16.0$ for $N=8,10,12,14$) and recoheres **after** ($L_{\mathrm{all}}(\Delta t=20) = 3,5,9,{>}8$, i.e. $t > 160 > 16.0$ at $N=14$). At the integrable point `(1.5, 0.0)` (`N=8,10,12`), `Haar+` recoheres slightly earlier ($L_{\mathrm{all}}(\Delta t=20) = 3,3,6$ vs $3,5,9$), consistent with weaker decoherence of integrable systems in `arXiv:2406.15577`.
6. **Tilted-field Ising OBC ($J=1.0, h_x=-1.05, h_z=0.5, h_{z,0}=0.15$; no $S_z$ conservation; `DW` $= |\uparrow\cdots\uparrow\,\downarrow\cdots\downarrow\rangle$ with $Z_0=\dots=Z_{h-1}=+1$, $Z_h=\dots=Z_{N-1}=-1$, inside `mask0` for `site0`):**
   - **Conserved energy imbalance `halfE` ($B_0 = H_L - H_R > 0$, omitting the central coupling bond $J Z_{h-1} Z_h$):** Diffusive thermalization ($t_{0.1}$: `DW` $2.6 \to 6.2 \to 8.0 \to 10.25$, `Haar+` $4.0 \to 8.0 \to 8.6 \to 11.25$ for $N=6,8,10,12$). At $\Delta t=1.0$: `DW` crosses $\epsilon=0.30$ at $L=3$ ($t=3.0$) for all $N=6,8,10,12$ (`before` for $N \ge 8$: $t/t_{0.1} = 0.48, 0.38, 0.29$); `Neel` crosses at $t=2,2,3,3$ (`before` for all $N$); `Haar+` crosses at $t=4,3,5,6$ (`before` for $N=8,10,12$). At $\Delta t=20.0$, all cross `after` $t_{0.1}$. Strong spectral outlier: $|\lambda_0(T_0, \Delta t=10)| = 0.9944, 0.9944, 0.9960$ for $N=6,8,10$.
   - **Non-conserved extensive imbalance `halfZ` ($M_z^L - M_z^R > 0$):** Fast `t_{1/e}` ($0.6\text{--}1.0$ independent of $N$; note `DW` has slower $t_{0.1} = 1.0 \to 13.25$ through $N=14$ due to finite-energy/boundary bias). For `Haar+`, $G_{\max}(L=8\text{--}9, \Delta t=2.0)$ drops from $0.90$ ($N=6$) to $0.07$ ($N=14$), while $T_0(\Delta t=10)$ still develops a rising outlier $|\lambda_0| = 0.713 \to 0.816 \to 0.836 \to 0.870 \to 0.912$ for $N=6\text{--}10$ (note odd $N=7,9$ have exact $p_0 = 0.500$, $\sqrt{p_0} = 0.707$, vs $p_0 = 0.344\text{--}0.395$, $\sqrt{p_0} \approx 0.61$ for even $N=6,8,10,12,14$).
   - **Strictly local single-site `site0` ($Z_0 > 0$):** $t_{1/e}, t_{0.1} = 0.5\text{--}1.0$ independent of $N$ (except `DW` $N=7$: $t_{0.1}=2.2$). For `DW` at $\Delta t=1.0$, $G_{\max}(L=2) = 0.572, 0.685, 0.700, 0.701$ for $N=8,10,12,14$ (plateauing near $0.70$, while $G_{\max}(L_{\max}) = 0.740, 0.811, 0.845, 0.854$ at decreasing $L_{\max}=10,9,8,7$), and $t_{\mathrm{end}}^{\mathrm{all}} = 2.0$ is comparable to / shortly after $t_{0.1} = 0.8, 0.8, 0.75, 0.75$ ($2.50\text{--}2.67\times t_{0.1}$; $N=6,7$ cross at $L=4$), whereas `Haar+` decays as $D^{-1/2}$ ($0.82 \to 0.57 \to 0.22 \to 0.11 \to 0.07$ at $\Delta t=5.0$).

![Biased projector, inhomogeneous histories, and branch count saturation](figures/fig3_typical_inhom_saturation.png)

![Tilted-field Ising projector comparison](figures/fig4_ising_projectors.png)

---

## 8. Weakest Steps and What Remains Open

1. **Asymptotic thermodynamic-limit scaling ($N \to \infty$):** Our largest sizes ($N=18$ for extreme pairs, $N=16$ for $L \le 8$ fine histories, $N=14$ for ED + `T_0` spectra) cannot rigorously prove whether the spectral-outlier recoherence length $\min(L_{0^L}, L_{1^L})$ scales as $O(N)$ or $O(\sqrt{D})$ (or intermediate) as $N \to \infty$, nor prove a lower bound on $L_{\mathrm{end}}^{\mathrm{all}}$ for chaotic Hamiltonians.
2. **Single-realization / single-state sensitivity & fixed $\Delta t$ discretization:** All reported times $t_{\mathrm{end}} = \Delta t \cdot L_{\mathrm{end}}$ are quantized in multiples of $\Delta t$ (e.g., at $\Delta t = 20.0$, $L_{\mathrm{end}} = 2$ gives $t = 40.0$ even if crossing occurred well before), and only 1D chains with binary (plus one 3-way) projectors were tested.
3. **Unresolved `T_0` eigenvector convergence at large $N$:** In `BULK_50`, we verified elevated $|\lambda_0| \in [0.82, 0.88]$ and nearly constant $P(T_0^{30}) \approx 0.23\text{--}0.25$ for $N=10,12,14$, but did not prove whether this persists for $N \to \infty$ at fixed $\Delta t \gg t_{\mathrm{th}}$.
4. **Other branch definitions and settings left open:** Complexity-based criteria (Taylor–McCulloch `arXiv:2308.04494` with fixed $\epsilon$ and gap $C_I - C_D$; Weingarten minimization `arXiv:2105.04545` with fixed $b$), higher spatial dimensions $d \ge 2$, continuum/field-theory systems, and rigorous bounds relating $G_{\max}^{\mathrm{typ}}$ directly to $t_{\mathrm{th}}(N)$ when $\Delta t \gg t_{\mathrm{th}}(N)$.

---

## 9. Files and Exact Reproduction Commands

Files in `submission/PC-015375/`:
- `simulate.py` — complete ED + sparse Chebyshev simulation suite (5 CLI suites: `chaos`, `haar`, `xxz`, `xxz_controls`, `ising`).
- `check_dw_longtime.py` — exact $p_{\mathrm{diag}} = 0.5$ long-time check for NNN-XXZ `DW` at $N=16,18$.
- `verify_weingarten_sym.py` — SymPy symbolic proof verification of §4.
- `analyze.py` — prints all summary tables, scaling fits, convergence checks, and builds all 4 figures.
- `data/` — `chaos_checks.json`, `haar_and_weingarten.json`, `xxz_scaling.json`, `xxz_controls.json`, `ising_scaling.json`, `dw_longtime_16_18.json`.
- `figures/` — `fig1_weingarten_haar.png`, `fig2_xxz_scaling.png`, `fig3_typical_inhom_saturation.png`, `fig4_ising_projectors.png`.

Exact reproduction (single CPU core, `< 600 MB` RAM; total runtime ~20 min, with `analyze.py` + `verify_weingarten_sym.py` + `check_dw_longtime.py` taking ~25 s on the committed JSONs):
```bash
export TMPDIR=$PWD/.tmp/p-015375
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/PC-015375/verify_weingarten_sym.py
python3 submission/PC-015375/simulate.py --suite all
python3 submission/PC-015375/check_dw_longtime.py
python3 submission/PC-015375/analyze.py
```
To verify all tables/figures directly from the saved JSON data (~5 s):
```bash
TMPDIR=$PWD/.tmp/p-015375 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-015375/verify_weingarten_sym.py && \
TMPDIR=$PWD/.tmp/p-015375 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-015375/analyze.py
```
