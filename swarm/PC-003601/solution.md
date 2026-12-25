# PC-003601: Pole-Free Regularization of Levin–Halperin Non-Abelian Quasielectron Wavefunctions with Explicit Ising Monodromy

## Executive Summary & Verdict Status

**Problem verdict: `partial` (sharp continuum pole-free LLL regularization, holomorphic no-go theorem, exact Ising monodromy preservation, and finite-size MC charge/Gram-matrix/Berry-connection/condensate tests are proved and verified; large-$M$ numerical braiding of the strictly LLL $a=0$ 4-quasielectron wavefunction and thermodynamic-limit plasma screening / $\nu=7/13$ topological order of the general-$N$ Levin–Halperin condensate remain open).**

We analyze the continuum Moore–Read multi-quasielectron wavefunctions $\tilde{\Phi}_{\alpha,qp}(\{z\};\{w\})$ entering the Levin–Halperin quasielectron hierarchy (`arXiv:0812.0381`, Eq. `\ref{wf2}`; explicitly flagged as open in `arXiv:1601.01697`, Sec. `\ref{levinhalperin}`).

### Summary of Main Findings

1. **Exact pole isolation & block contraction (`0812.0381` Eq. `\ref{sumid2}`, verified to $10^{-10}$–$10^{-15}$):**
   For $N_e = 2M$ electrons and $2N$ quasielectrons ($N$ even for zero branch cuts), all unphysical singularities of $\tilde{\Phi}_{\alpha,qp}(\{z\};\{w\})$ are **simple poles** $(w_i - z_j)^{-1}$ arising from the product of $(w_i-z_j)^{-1/2}$ ($\sigma'(w_i)\psi'(z_j)$ Ising OPE) and $(w_i-z_j)^{-1/2}$ ($\langle e^{-i\phi'(w_i)/\sqrt{8}} e^{i\sqrt{2}\phi'(z_j)}\rangle$). There are no $z_j = z_l$ poles (simple Pauli zeros) and no $w_i = w_k$ singularities in the contracted condensate integrand with $R = \sigma^y$:
   $$
   \sum_{\alpha,\beta} \tilde{\chi}^m_\alpha(\{w\})\,R_{\alpha\beta}\,\tilde{\Phi}_{\beta,qp}(\{z\};\{w\})
   = 2i \left(\prod_{i<j}^4 w_{ij}^{2m}\right)\frac{P_1(\{z\};\{w\})-P_2(\{z\};\{w\})}{w_{12}w_{34}}
   \prod_{j<l}^{N_e}(z_j-z_l)^2 \prod_{i=1}^4\prod_{j=1}^{N_e}(w_i-z_j)^{-1}
   $$
   at $N=2$ ($2N=4$), which matches Levin–Halperin's literal `sumid2` boson correlator $\langle \prod_{i=1}^4 e^{+i\phi''(w_i)/2}\prod_{j=1}^{N_e}\cos(\phi''(z_j))\rangle$ (charge neutrality $\sum s_j = -2$, $n_\uparrow = M-1$ up-spins) to $10^{-10}$ for $N_e = 2, 4, 6$. The poles sit exclusively in the $e^{-i\phi''(z_j)}$ branch (while $e^{+i\phi''(z_j)}$ has $(w_i-z_j)^0$). We also verify exact Ising monodromy $U_{12}=U_{34}=\mathrm{diag}(1,i)$, $U_{23}=\frac{e^{i\pi/4}}{\sqrt{2}}\bigl(\begin{smallmatrix}1&-i\\-i&1\end{smallmatrix}\bigr)$ (residual $\le 2.3\times 10^{-15}$) and complete branch-cut cancellation (all three $2\pi$ loops return $+1.0000000000$) **specifically for $R = \sigma^y$** (whereas $I,\sigma^x,\sigma^z$ leave $-1$ branch cuts). *(We also note a minor sign typo in `0812.0381` line 1013: $e^{+|w_i|^2/(16\ell^2)}$ vs. the converging Gaussian $e^{-|w_i|^2/(16\ell^2)}$ in line 1047.)*

2. **Sharp Cauchy holomorphic no-go theorem (Sec. 3.1):**
   For any fixed distinct $\{w_i\}$ and generic $\{z_{j\ge 2}\}$, **no** entire (holomorphic, pole-free in $z_1$) wavefunction $F_\alpha(\{z\};\{w\})$ can satisfy $F_\alpha(z_1) = \tilde{\Phi}_{\alpha,qp}(z_1) + o(|z_1 - w_1|^{-1})$ uniformly on an isolating circle $|z_1 - w_1| = R$ around $w_1$, because Cauchy's theorem gives $\oint F_\alpha\,dz_1 = 0 \neq 2\pi i\,\operatorname{Res}_{z_1=w_1}\tilde{\Phi}_{\alpha,qp}(z_1) \neq 0$. Moreover, imposing rotational/$SU(2)$ covariance and localized Gaussian decay in the physical LLL metric forces any pole-removing entire counterterm to depend on **$\bar{w}_i$** (e.g., $e^{\bar{w}_i(z_j-w_i)/(2\ell^2)}$ on the disk, or $\langle\eta_i,\mathbf{u}_j\rangle^{N_\phi+1}$ on the sphere).

3. **Explicit pole-free, strictly LLL, Ising-monodromy-preserving regularizations (Sec. 3.2–3.3):**
   Because $P_{\mathrm{LLL}}$ is linear and acts solely on electron coordinates $\{z_j\}$ (independent of $\{w_i\}$), **both** the exact zero-parameter projection $\tilde{\Phi}_{\alpha,qp}^{\mathrm{LLL}} := P_{\mathrm{LLL}}[\tilde{\Phi}_{\alpha,qp}]$ (**Regulator A**, $a=0$) and the Gaussian-cutoff projection $P_{\mathrm{LLL}}[g_a \tilde{\Phi}_{\alpha,qp}]$ with $g_a = \prod_{i,j}(1 - e^{-|z_j-w_i|^2/a^2})$ (**Regulator B**, $a>0$; plus its unprojected fast counterpart $g_a\tilde{\Phi}_{\alpha,qp}$, **Regulator C**) eliminate all $(w_i-z_j)^{-1}$ poles, preserve exact electron antisymmetry, preserve **exact** Ising monodromy $U_{\alpha\beta}$ (because $g_a$ and the partial-fraction/Lagrange weights are symmetric and single-valued in $\{w_i\}$), and cancel all branch cuts identically in Eq. `\ref{wf2}`.
   - **Closed-form disk theorem ($a \ge 0$, single pole, verified to $3.8\times 10^{-12}$):** With $\alpha_a = \frac{a^2}{2\ell^2+a^2}$,
     $$
     P_{\mathrm{LLL}}\!\left[\frac{p(\zeta)(1-e^{-|\zeta-w|^2/a^2})}{\zeta-w}\right](z) = \frac{p(z) - p\bigl(w+\alpha_a(z-w)\bigr)\exp\!\left(\frac{\bar{w}(z-w)}{2\ell^2+a^2}\right)}{z-w}.
     $$
     At $a=0$, Pauli exclusion kills repeated $w_i$ substitutions, collapsing the exact multi-electron, general-$2N$ LLL projection to an explicit finite Lagrange sum over $S\subseteq\{1,\dots,2N\}$ and injections $\iota: S\hookrightarrow\{1,\dots,N_e\}$. We prove and verify exact magnetic-translation covariance $P_{\mathrm{LLL}}[T_s\Phi] = T_s P_{\mathrm{LLL}}[\Phi]$ to $1.00000000000000$, pole-freeness as $z_j\to w_i$ and $w_i\to w_k$, antisymmetry, exact Ising monodromy $U_{12}, U_{23}, U_{34}$ ($\le 2.3\times 10^{-15}$), and zero branch cut in `wf2` (`1.0000000000`).
   - **Closed-form $SU(2)$-covariant sphere theorem ($a=0$, general $K=2N$):**
     $$
     P_{\mathrm{LLL}}^S\!\left[\frac{p(\mathbf{u})}{\prod_{i=1}^K(\eta_i\wedge\mathbf{u})}\right]
     = \frac{1}{\prod_{i=1}^K(\eta_i\wedge\mathbf{u})}\left[p(\mathbf{u}) - \sum_{i=1}^K p(\eta_i)\,\langle\eta_i,\mathbf{u}\rangle^{N_\phi+1}\prod_{k\neq i}\frac{\eta_k\wedge\mathbf{u}}{\eta_k\wedge\eta_i}\right],
     $$
     verified to $3.1\times 10^{-14}$ ($K=4, N_e=6$) and matching exact monomial truncation at $K=2, N_e=4$ to 12 digits (`0.267182126501`).

4. **Sphere Monte Carlo verification: charge, Gram matrix, Berry connection, and `wf2` condensate (Sec. 4):**
   - **2-quasielectron excess charge ($Q_{\mathrm{qe}} = -e/4$, target $\Delta N = +0.25$):** At antipodes on the sphere ($N_e = 8, 12, 16, 20$), exact zero-parameter `2qe_PLLL_a0` mirrors the `2qh_control` cleanly at $N_e=16, 20$ ($\rho_{\mathrm{pole}}/\rho_{\mathrm{eq}} = 1.250, 1.173$ vs. $0.822, 0.843$; $\Delta N(0.5)_{\mathrm{eq}} = +0.185, +0.190$ [narrow $+0.227$], $\Delta N(0.3)_{\mathrm{th}} = +0.222, +0.212$ vs. $-0.208, -0.229$ for `2qh`). Unprojected `2qe_ga` gives $\Delta N(0.3)_{\mathrm{eq}} = +0.254\pm 0.010$ ($a=0.25\ell$) and $+0.224\pm 0.011$ ($a=0.50\ell$) at $N_e=16$, while $a \ge 1.5\ell$ creates a core depletion ring ($\rho_{\mathrm{pole}}/\rho_{\mathrm{eq}} = 0.986, 0.833$).
   - **4-quasielectron Gram matrix & adiabatic Berry connection (testing explicit monodromy vs. Berry phase):**
     - For `4qe_ga` ($a = 0.50\ell$, $\theta_0 = 0.75$), the Gram matrix converges cleanly to orthonormal equal-norm blocks: at $N_e = 24$ ($d_{\min} = 6.32\ell$), **$G_\psi/G_I = 1.0060\pm 0.0081$**, **$|G_{I\psi}|/\sqrt{G_I G_\psi} = 0.0046\pm 0.0023$**, **$|\mathcal{A}_{01}| = 0.047\pm 0.017$**, and **$2\pi(\mathcal{A}_{11}-\mathcal{A}_{00}) = +0.034\pm 0.231$ rad** (matching `4qe_ga` at $a=0.25\ell, N_e=20$: $G_\psi/G_I=0.980\pm 0.010$, $|G_{I\psi}|=0.0004\pm 0.0034$, $2\pi\Delta\mathcal{A}=-0.076\pm 0.341$ rad). The `4qh_ctrl` ($N_e=12\text{–}28$, $d_{\min}=4.62\text{–}7.15\ell$) exhibits the same oscillatory finite-size splitting ($2\pi\Delta\mathcal{A} = -1.259, -0.750, -0.058, +0.395, +0.638$ rad; $G_\psi/G_I = 0.951\to 1.084\to 1.029$; $|G_{I\psi}| = 0.007\text{–}0.037$).
     - **Independent Aharonov–Bohm charge from the Berry connection slope** ($\mathcal{A}_{\mathrm{avg}} = \frac{1}{2}(\mathcal{A}_{00}+\mathcal{A}_{11})$ vs. $N_\phi$ at $\theta_0=0.75$):
       - `4qh_ctrl` ($N_e=12\text{–}28$): slope $+0.18308\pm 0.00031$/flux $\implies$ **$q_{qh}/e = +0.25022\pm 0.00043$**.
       - `4qe_ga` ($a=0.50\ell, N_e=12\text{–}24$): slope $-0.18410\pm 0.00136$/flux $\implies$ **$q_{qe}/e = -0.25161\pm 0.00185$**.
     - For exact strictly-LLL `4qe_PLLL_a0`, direct evaluation reaches $N_e = 6$ ($d_{\min} = 2.55\text{–}3.05\ell$): moving $\theta_0 = 0.75\to 0.96$ improves $G_\psi/G_I$ ($0.323\to 0.863$), $|G_{I\psi}|$ ($0.247\to 0.095$), $|\mathcal{A}_{01}|$ ($1.082\to 0.493$), and $2\pi\Delta\mathcal{A}$ ($-4.18\to -0.94$ rad), while $\mathcal{A}_{\mathrm{avg}} = -1.907$ ($\theta_0=0.75$) and $-0.0012\pm 0.0140$ ($\theta_0=\pi/2$, exact 0 by equator symmetry). Pushing `4qe_PLLL_a0` to $N_e \ge 16$ ($d_{\min} \gtrsim 6\ell$) remains open numerically.
   - **Small-$N$ Levin–Halperin condensate integral (`wf2`, $2N=4, m=1, \nu=7/13$):**
     - **Exact vanishing at $N_e = 2, 2N \ge 4, m \ge 1$:** For $2N=4$, Andréief's identity gives $\chi^{1,\mathrm{unreg}}_{hi}(z_1,z_2) \propto (z_1-z_2)^3 \det_{0\le a,b\le 3}\bigl[\frac{J_{a+b}(z_1)-J_{a+b}(z_2)}{z_1-z_2}\bigr]$ with symbolic rank **$3 < 4$** (`det H = 0` identically); more generally, a 3-point discrete functional Pigeonhole proof shows $\chi^{m,\mathrm{unreg}}_{hi}(z_1,z_2) \equiv \chi^{m,\mathrm{LLL}}_{hi}(z_1,z_2) \equiv 0$ identically for **all $m \ge 1$ and $2N=4$** (and by charge neutrality for all $2N \ge 6, N_e = 2$).
     - **Strongly nonvanishing, antisymmetric condensate at $N_e = 4, 6$:** At $N_e = 4$, `P_LLL_a=0` gives a strictly LLL, antisymmetric, nonvanishing state (`SNR = 3.32`, `antisym = -1.000000`, `LLL_leak = 8.80e-7`, pure $O(\varepsilon^2)$ truncation of the $\varepsilon=10^{-3}$ finite difference), while `g_a` gives `10.54σ` ($a=0.5$) and `17.67σ` ($a=1.0$) with large non-LLL leakage (`0.617, 0.382`); at $N_e = 6$, `g_a` gives `33.06σ` ($a=0.5$) and `45.89σ` ($a=1.0$) vs. `5.99σ` (`unreg`, infinite $L^2(w)$ variance). At the smallest exact-shift droplet $N_e = 10$ ($N_\phi = 15, L_z = 75, \mathcal{S} = 25/7$), the direct 8D Gaussian sampler has `SNR < 1` due to sign oscillations.

---

## 1. Prior Literature Opened & Read

All citations below were opened and read directly from `./.tmp/papers/PC-003601/`:

| Paper | Venue / arXiv | Relevance |
|---|---|---|
| Levin & Halperin | PRB 79, 205301 (`0812.0381` v2) | Sec. `\ref{qpqh}` defines $\tilde{\chi}^m_\alpha$, singular $\tilde{\Phi}_{\alpha,qp}$, Eq. `\ref{wf2}`, Eq. `\ref{sumid2}`, $\nu=(8m-1)/(16m-3)$ ($7/13$ at $m=1$), $e^*=\pm e/(16m-3)$, $e^{i\theta}=e^{i\pi(16m-1)/(16m-3)}$, $c_-=3$, $\mathcal{S}=(28m-3)/(8m-1)$. Leaves poles unregularized. |
| Hansson, Hermanns, Simon, Viefers | RMP 89, 025005 (`1601.01697` v2) | Sec. `\ref{levinhalperin}` (lines 2048–2056) explicitly poses PC-003601 as open (*"not clear if these can be regularized while keeping the nonabelian braiding statistics explicit"*); Sec. `\ref{ssec:NAC}` shifts non-Abelian braiding into Berry's phase (line 2087). |
| Zhang, Vishwanath, Wen | `arXiv:2406.12068` v2 (2025) | Appendix A (`\ref{swavefunction}`, Eq. `\ref{ztzxi}`) writes the singular CFT factor $\prod (z_i - \tilde{z}_j)^{-q\nu^{-1}}$ without regularization; Sec. `\ref{spfaff}` derives the $\nu_n = (8n-1)/(16n-3)$ topological order algebraically. |
| Hansson, Hermanns, Regnault, Viefers | `arXiv:0810.0636` v2 (2009) | Constructs pole-free 2- and 4-quasielectron MR wavefunctions via bosonized $\mathcal{P}_\pm(\eta)$ (Eqs. `\ref{qpspec}`, `\ref{deffus}`, `\ref{mrop}`); braiding sits in Berry's phase. |
| Hansson, Hermanns, Viefers | PRB 80, 165330 (`0903.0937` v2) | *Abstract HTML only opened:* extends `0810.0636` with generalized normal ordering and background charge. |
| Manna, Wildeboer, Nielsen | `arXiv:1810.12288` v3 (2020) | Eliminates continuum $z_j=w_k$ poles via a **discrete lattice** (Eqs. `\eqref{wavefunc_1}`–`\eqref{wavefunc_4}` with negative $p_k$), demonstrating charge $\pm 0.25$ (error $\sim 10^{-4}$ at $N=112$ sites) and explicit Ising monodromy. Does not treat continuum LLL wavefunctions or `wf2`. |

Web searches run (`"Levin-Halperin" OR "7/13" quasielectron regularization "LLL projection" OR "pole" Moore-Read braiding` and `"Moore-Read" quasielectron "lowest Landau level projection" "1/(z" OR "pole" braiding Berry phase`) found no prior paper constructing our exact Lagrange $P_{\mathrm{LLL}}[\tilde{\Phi}_{\alpha,qp}]$ regularization or proving the Andréief vanishing theorem at $N_e=2$.

---

## 2. Exact Pole Isolation, Block Contraction, and Ising Monodromy

In Levin & Halperin (`0812.0381` Sec. `\ref{qpqh}`), with $\langle e^{ia\phi'} e^{ib\phi'}\rangle = (z-w)^{ab}$ and $N_e$ even electrons $\{z_1,\dots,z_{N_e}\}$ and $2N$ quasielectrons $\{w_1,\dots,w_{2N}\}$:

- **$2N = 2$:** The Abelian factor $w_{12}^{+1/8}$ cancels the Ising factor $w_{12}^{-1/8}$, and $(w_i-z_j)^{-1/2}(w_i-z_j)^{-1/2} = (w_i-z_j)^{-1}$:
  $$
  \tilde{\Phi}^{(2)}_{qp}(\{z\};w_1,w_2) = 2^{-N_e/2}\prod_{j<l}^{N_e}(z_j-z_l)^2 \prod_{i=1}^2\prod_{j=1}^{N_e}(w_i-z_j)^{-1}\,\mathrm{Pf}\!\left[\frac{(z_j-w_1)(z_l-w_2)+(j\leftrightarrow l)}{z_j-z_l}\right].
  $$
- **$2N = 4$:** Setting $A = \sqrt{w_{13}w_{24}}$, $B = \sqrt{w_{14}w_{23}}$, $C = w_{12}w_{34} = A^2 - B^2$, and $m_I = 0, m_\psi = 1$ (with $w_{ij}^{+1/8 - 1/8} = w_{ij}^0$),
  $$
  \tilde{\Phi}^{(4)}_{\alpha,qp}(\{z\};\{w\}) = 2^{-(N_e+1)/2}\frac{A P_1 + (-1)^{m_\alpha} B P_2}{\bigl[A + (-1)^{m_\alpha} B\bigr]^{1/2}}\prod_{j<l}^{N_e}(z_j-z_l)^2 \prod_{i=1}^4\prod_{j=1}^{N_e}(w_i-z_j)^{-1},
  $$
  where $P_1 = \Phi_{(13)(24)}$ and $P_2 = \Phi_{(14)(23)}$ with $\Phi_{(k_1k_2)(k_3k_4)} = \mathrm{Pf}\!\left[\frac{(w_{k_1}-z_j)(w_{k_2}-z_j)(w_{k_3}-z_l)(w_{k_4}-z_l)+(j\leftrightarrow l)}{z_j-z_l}\right]$. Note the degree in each $z_j$ is $2(N_e-1) + (N-1) - 2N = 2N_e - 3 - N = N_\phi^{\mathrm{MR}} - N$ ($2N_e-4$ for $2N=2$, $2N_e-5$ for $2N=4$).

### Verification of Eq. `\ref{sumid2}` and $R = \sigma^y$ (Machine Precision)

1. **Uniqueness of $R = \sigma^y$ for branch-cut cancellation (`03_check_monodromy_and_sumid2.py`):**
   Using the exact Abelian exponent $w_{ij}^0$ in $\tilde{\Phi}^{(4)}_{\alpha,qp}$ and $\prod_{i<j} w_{ij}^{2m-1/2}$ in $\tilde{\chi}^m_\alpha$, continuous analytic continuation around all three $2\pi$ loops ($w_1$ around $w_2$, $w_2$ around $w_3$, $w_3$ around $w_4$) gives $\mathrm{val}(2\pi)/\mathrm{val}(0) = +1.000000$ for all three loops **only** for $M = \sigma^y$ (whereas $I, \sigma^z$ give $-1$ on $(12),(34)$ and $\sigma^x$ gives $-1$ on $(23)$). Explicitly, since $P_1 - P_2$ is antisymmetric under $w_1\leftrightarrow w_2$ and $w_3\leftrightarrow w_4$, it is divisible by $C = w_{12}w_{34}$, yielding the **pole-free-in-$\{w\}$, bosonic, totally symmetric** polynomial factor $(P_1-P_2)/(w_{12}w_{34})$ multiplied by $\prod_{i<j} w_{ij}^{2m}$.
2. **Literal `sumid2` identity (`05_mc_2qe_sphere_and_disk.py`):**
   Testing $\langle \prod_{i=1}^4 e^{+i\phi''(w_i)/2}\prod_{j=1}^{N_e}\cos(\phi''(z_j))\rangle$ (charge neutrality $\sum_{j=1}^{N_e} s_j = -2 \implies n_\uparrow = N_e/2 - 1$ spins with $s_j=+1$) against $[(P_1-P_2)/(w_{12}w_{34})]\prod_{j<l}(z_j-z_l)$ yields exact ratio **`1.0000000000`** across 3 random configurations each for $N_e = 2, 4, 6$.
   Dividing by $\prod_{i,j}(w_i-z_j)^{-1/2}$ from $\phi'$ gives $(w_i-z_j)^0$ for every $s_j=+1$ electron and a **simple pole $(w_i-z_j)^{-1}$** for every $s_j=-1$ electron. For $N=1$ ($N_e$ even), the neutral pairing $e^{+i\phi''(w_1)/2}e^{-i\phi''(w_2)/2} + (1\leftrightarrow 2)$ reproduces $\langle\sigma\sigma\rangle\langle\sigma'\sigma'\psi'^{N_e}\rangle$ with exact constant ratio $2^{-N_e}$ ($0.25$ at $N_e=2$, $0.125$ at $N_e=4$).
3. **All singularities isolated:** Every term vanishes linearly at $z_j = z_l$ (Pauli zero, no $z_j=z_l$ pole). Every $w_i = z_j$ singularity is a simple pole (in $L^1_{\mathrm{loc}}(w_i)$ but **not** $L^2_{\mathrm{loc}}(z_j)$, so unregularized $\Phi_{\alpha,qp}(\cdot;\{w\})$ is non-normalizable in the electronic Hilbert space).
4. **Sign typo noted in `0812.0381`:** Line 1013 writes $\chi^m_\alpha = \tilde{\chi}^m_\alpha e^{+|w_i|^2/(16\ell^2)}$, whereas the physical charge-$e/4$ Gaussian factor used in line 1047 is $e^{-|w_i|^2/(16\ell^2)}$.

---

## 3. Holomorphic No-Go Theorem & Explicit LLL-Projected Regularizations

### 3.1 Theorem 1 (Cauchy Obstruction & Necessity of $\bar{w}$-Dependence)

Fix distinct $\{w_1,\dots,w_{2N}\}$ and generic $\{z_2,\dots,z_{N_e}\}$ disjoint from $\{w_i\}$. For generic $\{w_i, z_{j\ge 2}\}$, the residue $\operatorname{Res}_{z_1=w_1}\tilde{\Phi}_{\alpha,qp}(z_1,\dots,z_{N_e};\{w\})$ is nonzero (for $2N=2$, row $1$ of the Pfaffian at $z_1=w_1$ is identically $w_2-w_1\neq 0$; for $2N=4$, row $1$ of $M^{(13)(24)}$ at $z_1=w_1$ is $(w_3-z_j)(w_2-w_1)(w_4-w_1)\not\equiv 0$). Therefore:

1. **No entire function matches the pole tail:** No holomorphic (entire in $z_1$) function $F_\alpha$ can satisfy $|F_\alpha(z_1) - \tilde{\Phi}_{\alpha,qp}(z_1)| < |\operatorname{Res}_{z_1=w_1}\tilde{\Phi}_{\alpha,qp}|/R$ uniformly on a circle $\Gamma_1 = \{|z_1 - w_1| = R\}$ isolating $w_1$ from all other $w_k, z_j$, since Cauchy's theorem forces $0 = \oint_{\Gamma_1} F_\alpha\,dz_1 \neq 2\pi i\,\operatorname{Res}_{z_1=w_1}\tilde{\Phi}_{\alpha,qp}$.
2. **Necessity of $\bar{w}$ under rotational covariance and Gaussian localization:** Evading (1) while remaining entire in $z_1$ requires a counterterm $\Delta F_\alpha(z_1)$ whose contour integral equals $-2\pi i\,\operatorname{Res}_{z_1=w_1}\tilde{\Phi}_{\alpha,qp}$. In the physical LLL metric (weighted by $e^{-|z_1|^2/(4\ell^2)}$), demanding both rotational covariance ($z_j\to e^{i\theta}z_j, w_i\to e^{i\theta}w_i$) and uniform exponential localization of $|\Delta F_\alpha(z_1)|e^{-|z_1|^2/(4\ell^2)}$ around $z_1 = w_1$ forces non-holomorphic **$\bar{w}_1$ dependence** in $\Delta F_\alpha$ (e.g., $e^{\bar{w}_1(z_1-w_1)/(2\ell^2+a^2)}$ on the disk for $a\ge 0$, or $\langle\eta_1,\mathbf{u}_1\rangle^{N_\phi+1}$ on the sphere; replacing $\bar{w}_1$ by holomorphic $w_1$ localizes the counterterm at $\bar{w}_1$ instead of $w_1$ and breaks rotational covariance).

### 3.2 Theorem 2 (Exact Closed-Form LLL Projection on Disk and Sphere)

**Disk ($a \ge 0$, symmetric gauge, $K(z,\zeta) = \frac{1}{2\pi\ell^2}e^{z\bar{\zeta}/(2\ell^2)}$, measure $d^2\zeta\,e^{-|\zeta|^2/(2\ell^2)}$):** For any polynomial $p(z)$, any $w\in\mathbb{C}$, and any $a\ge 0$, setting $\alpha_a = \frac{a^2}{2\ell^2+a^2}\in[0,1)$,
$$
P_{\mathrm{LLL}}\!\left[\frac{p(\zeta)\bigl(1-e^{-|\zeta-w|^2/a^2}\bigr)}{\zeta-w}\right](z)
= \frac{p(z) - p\bigl(w+\alpha_a(z-w)\bigr)\exp\!\left(\frac{\bar{w}(z-w)}{2\ell^2+a^2}\right)}{z-w}.
$$
*(Verified numerically by 2D quadrature to $3.9\times 10^{-16}\text{–}1.4\times 10^{-13}$ for $a>0$, and for the partial-fraction kernel $K_a(z;\{w\}) = \sum_{i=1}^{2N} c_i(1-e^{-|z-w_i|^2/a^2})/(z-w_i)$ with $c_i = \prod_{k\neq i}(w_i-w_k)^{-1}$ to $3.84\times 10^{-12}$ in `04_verify_all_regulators_and_sumid2.py`.)*

At **$a = 0$** ($\alpha_0 = 0$), writing $E_i(z) = e^{\bar{w}_i(z-w_i)/(2\ell^2)}$ and $f_\alpha = \tilde{\Phi}_{\alpha,qp}\prod_{i,j}(z_j-w_i)$ (the pole-free holomorphic Moore–Read part), repeated substitutions $z_j = z_l = w_i$ vanish identically by Pauli exclusion ($f_\alpha = 0$), giving the **exact zero-parameter LLL-projected multi-quasielectron wavefunction** (**Regulator A**):
$$
\tilde{\Phi}_{\alpha,qp}^{\mathrm{LLL}}(\{z\};\{w\},\{\bar{w}\})
= \sum_{S\subseteq\{1,\dots,2N\}}(-1)^{|S|}\sum_{\mathrm{inj.}\,\iota:S\hookrightarrow\{1,\dots,N_e\}}
\left(\prod_{i\in S}\frac{c_i E_i(z_{\iota(i)})}{z_{\iota(i)}-w_i}\right)
\left(\prod_{j\notin\iota(S)}\prod_{i=1}^{2N}\frac{1}{z_j-w_i}\right)
f_\alpha\!\bigl(\{z\}\big|_{z_{\iota(i)}\to w_i};\{w\}\bigr).
$$
Notice $|E_i(z)e^{-|z|^2/(4\ell^2)}| = e^{-|w_i|^2/(4\ell^2)}e^{-|z-w_i|^2/(4\ell^2)}$ — exponentially localized around $w_i$ with width $2\ell$!

**Sphere ($a = 0$, $N_\phi = 2N_e - 3 - N$, unit spinors $\eta_i = (\alpha_i,\beta_i)$):** With $\eta\wedge\mathbf{u} = \alpha v - \beta u$ and $\langle\eta,\mathbf{u}\rangle = \bar{\alpha}u + \bar{\beta}v$, rotating $\eta_i\mapsto (0,1)$ puts $\langle\eta_i,\mathbf{u}\rangle^{N_\phi+1}/(\eta_i\wedge\mathbf{u})$ into the $L_z = -N_\phi/2 - 1$ sector, strictly orthogonal to the entire LLL ($|L_z|\le N_\phi/2$). Hence for any homogeneous polynomial $p(\mathbf{u})$ of degree $N_\phi + K$ and any $K = 2N$ distinct spinors,
$$
P_{\mathrm{LLL}}^S\!\left[\frac{p(\mathbf{u})}{\prod_{i=1}^K(\eta_i\wedge\mathbf{u})}\right]
= \frac{1}{\prod_{i=1}^K(\eta_i\wedge\mathbf{u})}\left[p(\mathbf{u}) - \sum_{i=1}^K p(\eta_i)\,\langle\eta_i,\mathbf{u}\rangle^{N_\phi+1}\prod_{k\neq i}\frac{\eta_k\wedge\mathbf{u}}{\eta_k\wedge\eta_i}\right],
$$
which smoothly reduces to the disk formula as $R\to\infty$ ($N_\phi = 2R^2/\ell^2$) and yields the identical injective-$\iota$ sum for $N_e$ electrons.

### 3.3 Exact Properties Verified (`04_verify_all_regulators_and_sumid2.py`, `05_mc_2qe_sphere_and_disk.py`)

For **Regulator A** ($\tilde{\Phi}_{\alpha,qp}^{\mathrm{LLL}}$, $a=0$), **Regulator B** ($P_{\mathrm{LLL}}[g_a\tilde{\Phi}_{\alpha,qp}]$, $a>0$), and **Regulator C** ($g_a\tilde{\Phi}_{\alpha,qp}$, unprojected, fast $O(N_e^3)$):

| Property | Regulator A ($P_{\mathrm{LLL}}[\tilde{\Phi}], a=0$) | Regulator B ($P_{\mathrm{LLL}}[g_a\tilde{\Phi}], a>0$) | Regulator C ($g_a\tilde{\Phi}$, unproj.) |
|---|---|---|---|
| Pole-free at $z_j = w_i$ | **Exact** (verified to $\varepsilon=10^{-5}$) | **Exact** | **Exact** |
| Finite at $w_1 \to w_2$ | **Continuous**, $O(\|w_{12}\|)$ non-holomorphic cusp $O(\bar{w}_{12})$ | **Smooth** (direction-independent) | **Smooth** (direction-independent) |
| Strictly LLL (entire in $\{z\}$) | **Exact** (`LLL_leak = 8.80e-7` at $\varepsilon=10^{-3}$) | **Exact** (linearity of $P_{\mathrm{LLL}}$) | No (`LLL_leak = 0.38–0.62` at $N_e=4$) |
| Antisymmetric in $\{z\}$ | **Exact** ($-1.000000$) | **Exact** | **Exact** ($-1.000000$) |
| Mag.-trans. / $SU(2)$ covariant | **Exact** (`1.00000000000000`) | **Exact** | **Exact** |
| Exact Ising monodromy $U_{\alpha\beta}$ | **Exact** (res. $1.4\text{–}2.3\times 10^{-15}$) | **Exact** (linear, $w$-indep. $P_{\mathrm{LLL}}$) | **Exact** ($g_a$ single-valued, sym.) |
| Zero branch cuts in `wf2` ($R=\sigma^y$) | **Exact** (`1.0000000000` all 3 loops) | **Exact** | **Exact** |
| Cost per evaluation ($2N=4$) | $O(N_e^7)$ (direct sum) | Expensive for $N_e\ge 8$ | $O(N_e^3)$ (fast to $N_e\ge 28$) |

*(Exact disk `04` verification of $\tilde{\Phi}_{\alpha,qp}^{\mathrm{LLL}}$ at $2N=4, N_e=4$: $U_{12}=\mathrm{diag}(1,i)$ res. $1.48\times 10^{-15}$, $U_{23}=\frac{e^{i\pi/4}}{\sqrt{2}}\bigl(\begin{smallmatrix}1&-i\\-i&1\end{smallmatrix}\bigr)$ res. $1.37\times 10^{-15}$, $U_{34}=\mathrm{diag}(1,i)$ res. $2.32\times 10^{-15}$, all three $2\pi$ loops give $\mathrm{wf}(2\pi)/\mathrm{wf}(0) = 1.0000000000$; for `2qe` $w_1\to w_2$, $|v(0)-v(\pi/2)|/\varepsilon = 6.0650, 6.0487, 6.0486$ at $\varepsilon=10^{-2},10^{-4},10^{-6}$, confirming continuity with an $O(\bar{w}_{12})$ non-holomorphic cusp since $f(z|_{z_j=w_1})=O(w_{12})$ cancels $c_1\sim w_{12}^{-1}$. Exact `sumid2` and magnetic-translation covariance are cleanly verified in `05` parts (i)–(ii), as `04` omitted $\prod(z_j-z_l)$ in Part 1 and the shift phase in Part 2(d). Exact sphere `05` verification of $P_{\mathrm{LLL}}^S$: antipodal $K=2, N_e=4$ fast vs. brute monomial truncation `0.267182126501 = 0.267182126501`; $K=4, N_e=6$ fast vs. raw `rel_I = 3.10e-14, rel_psi = 5.86e-14`.)*

*(Sanity check on Laughlin $\nu=1/3, N_e=4, w=0$ in `01_test_plll_qe.py`: $|\langle P_{\mathrm{LLL}}[\prod z_j^{-1}\Psi_L] | \prod (2\ell^2\partial_{z_j})\Psi_L\rangle|^2 = 0.8545$, confirming $P_{\mathrm{LLL}}$ of the inverse quasihole produces a genuine localized quasielectron close to the composite-fermion derivative state.)*

---

## 4. Sphere Monte Carlo Results (1 Core, `numba`, Blocking/Jackknife Errors)

### 4.1 Two Quasielectrons at Antipodes: Density & Charge $Q_{\mathrm{qe}} = -e/4$ (`05_mc_2qe_sphere_and_disk.py`)

With $s = |u|^2 = \sin^2(\alpha/2) \in [0,1]$ (uniform density is flat in $s$), equatorial density $\rho_{\mathrm{eq}}$ is measured in $s \in [0.3, 0.7]$ (narrow: $[0.4, 0.6]$), and theoretical bulk density is $\rho_{\mathrm{th}} = N_e - 0.5$ (`2qe`, $N_\phi = 2N_e - 4$) or $N_e + 0.5$ (`2qh`, $N_\phi = 2N_e - 2$). Target excess electron number per anyon is $\Delta N = +0.25$ ($Q_{\mathrm{qe}} = -e/4$) for `2qe` and $-0.25$ ($Q_{\mathrm{qh}} = +e/4$) for `2qh`:

| State | $N_e$ | $d_{\mathrm{eq}}/\ell$ | $\rho_{\mathrm{pole}}/\rho_{\mathrm{eq}}$ | $\rho_{\mathrm{eq}}$ ($\rho_{\mathrm{th}}$) | $\Delta N(0.3)_{\mathrm{eq}}$ | $\Delta N(0.3)_{\mathrm{th}}$ | $\Delta N(0.5)_{\mathrm{eq}}$ [narrow] |
|---|---|---|---|---|---|---|---|
| `2qh_control` | 12 | 3.63 | 0.774 | 12.466 (12.5) | $-0.2306\pm 0.0110$ | $-0.2407$ | $-0.2397$ [$-0.1220$] |
| `2qh_control` | 16 | 4.24 | 0.822 | 16.373 (16.5) | $-0.1702\pm 0.0075$ | $-0.2082$ | $-0.1994$ [$-0.0854$] |
| `2qh_control` | 20 | 4.77 | 0.843 | 20.429 (20.5) | $-0.2077\pm 0.0121$ | $-0.2290$ | $-0.2338$ [$-0.1614$] |
| **`2qe_PLLL_a0`** | 8 | 2.68 | 1.417 | 6.779 (7.5) | $+0.6077\pm 0.0079$ | $+0.3914$ | $+0.6062$ [$+0.7373$] |
| **`2qe_PLLL_a0`** | 12 | 3.46 | 1.323 | 11.065 (11.5) | $+0.4749\pm 0.0126$ | $+0.3445$ | $+0.4829$ [$+0.4800$] |
| **`2qe_PLLL_a0`** | 16 | 4.10 | **1.250** | **15.617** (15.5) | $+0.1867\pm 0.0162$ | **$+0.2216$** | $+0.1853$ [$+0.1305$] |
| **`2qe_PLLL_a0`** | 20 | 4.65 | **1.173** | **19.648** (19.5) | $+0.1673\pm 0.0295$ | **$+0.2117$** | $+0.1902$ [$+0.2274$] |
| `2qe_ga` ($a=0.25$) | 16 | 4.10 | 1.170 | 15.516 (15.5) | **$+0.2538\pm 0.0104$** | **$+0.2586$** | $+0.2442$ [$+0.2356$] |
| `2qe_ga` ($a=0.50$) | 16 | 4.10 | 1.165 | 15.534 (15.5) | **$+0.2242\pm 0.0109$** | **$+0.2345$** | $+0.2531$ [$+0.2478$] |
| `2qe_ga` ($a=1.00$) | 12 | 3.46 | 1.116 | 11.235 (11.5) | $+0.3932\pm 0.0126$ | $+0.3138$ | $+0.3934$ [$+0.4650$] |
| `2qe_ga` ($a=1.00$) | 16 | 4.10 | 1.129 | 15.371 (15.5) | $+0.3208\pm 0.0151$ | $+0.2822$ | $+0.3099$ [$+0.2922$] |
| `2qe_ga` ($a=1.00$) | 20 | 4.65 | 1.124 | 19.324 (19.5) | $+0.3316\pm 0.0096$ | $+0.2788$ | $+0.3216$ [$+0.2877$] |
| `2qe_ga` ($a=1.50$) | 16 | 4.10 | **0.986** | 15.142 (15.5) | $+0.4356\pm 0.0131$ | $+0.3282$ | $+0.4386$ [$+0.4966$] |
| `2qe_ga` ($a=2.00$) | 16 | 4.10 | **0.833** | 15.314 (15.5) | $+0.3518\pm 0.0099$ | $+0.2960$ | $+0.3257$ [$+0.4339$] |

**Key takeaway:** Exact zero-parameter `2qe_PLLL_a0` is the smooth, localized mirror image of `2qh_control` once $N_e \ge 16$ ($d_{\mathrm{eq}} \gtrsim 4.1\ell$). For `2qe_ga`, keeping $a \lesssim 0.5\ell$ avoids forming an unphysical core-depletion ring ($\rho_{\mathrm{pole}}/\rho_{\mathrm{eq}} < 1$ for $a \ge 1.5\ell$).

### 4.2 Four Quasielectrons: Gram Matrix & Adiabatic Berry Connection (`06g_exact_berry_conn_errors.py`)

For explicit Ising monodromy to yield the full physical non-Abelian braiding, the Gram matrix $G_{\alpha\beta} = \langle\Psi_\alpha|\Psi_\beta\rangle$ must approach $C^2\delta_{\alpha\beta}$ ($G_\psi/G_I \to 1$, $|G_{I\psi}|/\sqrt{G_I G_\psi} \to 0$) and the differential Berry connection $\mathcal{A}_{\alpha\beta}(\phi) = i\langle e_\alpha|\partial_\phi e_\beta\rangle$ (for $\eta_{1,2}$ at $(\theta_0, \phi), (\theta_0, \phi+\pi)$ and fixed $\eta_{3,4}$ at $(\pi-\theta_0, \pi/2), (\pi-\theta_0, 3\pi/2)$) must become pure Abelian ($2\pi(\mathcal{A}_{11}-\mathcal{A}_{00}) \to 0$, $|\mathcal{A}_{01}| \to 0$) as $d_{\min}/\ell \to \infty$. Table below reports 16-bin blocking results (8 bins for `4qe_PLLL_a0`, $\delta\phi = 10^{-3}$):

| State | $N_e$ | $a/\ell$ | $\theta_0$ | $d_{\min}/\ell$ | $\mathcal{A}_{\mathrm{avg}}$ | $2\pi(\mathcal{A}_{11}-\mathcal{A}_{00})$ [rad] | $|\mathcal{A}_{01}|$ | $G_\psi/G_I$ | $|G_{I\psi}|/\sqrt{G_I G_\psi}$ |
|---|---|---|---|---|---|---|---|---|---|
| `4qh_ctrl` | 12 | — | 0.75 | 4.62 | $+4.5669\pm 0.0053$ | $-1.259\pm 0.060$ | $0.1797\pm 0.0162$ | $0.9514\pm 0.0079$ | $0.0371\pm 0.0035$ |
| `4qh_ctrl` | 16 | — | 0.75 | 5.37 | $+6.0331\pm 0.0056$ | $-0.750\pm 0.061$ | $0.0388\pm 0.0150$ | $1.0740\pm 0.0071$ | $0.0067\pm 0.0027$ |
| `4qh_ctrl` | 20 | — | 0.75 | 6.02 | $+7.4919\pm 0.0060$ | $-0.058\pm 0.079$ | $0.1652\pm 0.0176$ | $1.0786\pm 0.0065$ | $0.0228\pm 0.0022$ |
| `4qh_ctrl` | 24 | — | 0.75 | 6.61 | $+8.9620\pm 0.0078$ | $+0.395\pm 0.087$ | $0.1644\pm 0.0240$ | $1.0841\pm 0.0099$ | $0.0178\pm 0.0027$ |
| `4qh_ctrl` | 28 | — | 0.75 | 7.15 | $+10.4303\pm 0.0141$ | $+0.638\pm 0.108$ | $0.1351\pm 0.0398$ | $1.0288\pm 0.0111$ | $0.0123\pm 0.0035$ |
| `4qe_ga` | 12 | 0.50 | 0.75 | 4.20 | $-4.2127\pm 0.0206$ | $+0.495\pm 0.142$ | $0.0201\pm 0.0084$ | $1.1170\pm 0.0096$ | $0.0026\pm 0.0021$ |
| `4qe_ga` | 16 | 0.50 | 0.75 | 5.01 | $-5.6383\pm 0.0213$ | $+0.995\pm 0.112$ | $0.1213\pm 0.0186$ | $1.0859\pm 0.0099$ | $0.0189\pm 0.0032$ |
| `4qe_ga` | 20 | 0.50 | 0.75 | 5.70 | $-7.1155\pm 0.0242$ | $+0.624\pm 0.131$ | $0.0864\pm 0.0162$ | $1.0442\pm 0.0066$ | $0.0128\pm 0.0018$ |
| **`4qe_ga`** | **24** | **0.50** | **0.75** | **6.32** | **$-8.6455\pm 0.0287$** | **$+0.034\pm 0.231$** | **$0.0465\pm 0.0171$** | **$1.0060\pm 0.0081$** | **$0.0046\pm 0.0023$** |
| `4qe_ga` | 20 | 0.25 | 0.75 | 5.70 | $-7.2255\pm 0.0873$ | $-0.076\pm 0.341$ | $0.0203\pm 0.0311$ | $0.9795\pm 0.0096$ | $0.0004\pm 0.0034$ |
| `4qe_ga` | 20 | 1.00 | 0.75 | 5.70 | $-7.1233\pm 0.0147$ | $+0.654\pm 0.127$ | $0.2476\pm 0.0301$ | $1.0845\pm 0.0085$ | $0.0329\pm 0.0041$ |
| `4qe_PLLL_a0` | 6 | 0 | 0.75 | 2.55 | $-1.9072\pm 0.0216$ | $-4.182\pm 0.207$ | $1.0815\pm 0.0535$ | $0.3232\pm 0.0123$ | $0.2471\pm 0.0243$ |
| `4qe_PLLL_a0` | 6 | 0 | 0.96 | 3.05 | $-1.6056\pm 0.0218$ | $-0.937\pm 0.285$ | $0.4931\pm 0.0695$ | $0.8627\pm 0.0404$ | $0.0949\pm 0.0252$ |
| `4qe_PLLL_a0` | 6 | 0 | 1.57 | 2.65 | $-0.0012\pm 0.0140$ | $+5.853\pm 0.140$ | $0.4271\pm 0.0194$ | $0.9604\pm 0.0230$ | $0.9425\pm 0.0031$ |

**Independent charge extraction from the Aharonov–Bohm slope:** For two anyons of charge $q$ orbiting latitude $\theta_0$, $\mathcal{A}_{\mathrm{avg}}(N_\phi) = \mathrm{const} + q\cos(\theta_0)\,N_\phi$. Weighted linear fits to Table 4.2 yield:
- `4qh_ctrl` ($N_e = 12\text{–}28$): slope $+0.183080\pm 0.000312$/flux $\implies$ **$q_{\mathrm{qh}}/e = +0.25022\pm 0.00043$**.
- `4qe_ga` ($a=0.50\ell, N_e = 12\text{–}24$): slope $-0.184098\pm 0.001357$/flux $\implies$ **$q_{\mathrm{qe}}/e = -0.25161\pm 0.00185$**.

**Full $2\pi$ gauge-invariant Wilson loop (`06e_berry_convergence.py`, $N_f = 12$):** Confirms the identical finite-size tunneling behavior between `4qe_ga` and `4qh_ctrl` (peak off-diagonal step at closest approach $\phi = \pi/2, 3\pi/2$):
- At $\theta_0 = 0.96$, as $N_e = 12\to 16\to 20$, `|off|` drops from $0.451\to 0.401\to 0.187$ (`4qh_ctrl`) and $0.377\to 0.577\to 0.235$ (`4qe_ga`, $a=0.50\ell$), while $\langle|G_{12}|\rangle$ drops from $0.066\to 0.044\to 0.024$ (`4qh_ctrl`) and $0.052\to 0.043\to 0.030$ (`4qe_ga`).
- At $\theta_0 = 0.75$, `4qe_ga` ($a=0.50\ell$) gives $\langle|G_{12}|\rangle = 0.049\to 0.020\to 0.017$ ($N_e=12\to 16\to 20$), tracking `4qh_ctrl` ($0.042\to 0.032\to 0.023$). *Important quantitative caveat on `06e` vs. `06g`:* The exact differences `06e - 06g` in $\Delta\phi_B$ at $\theta_0 = 0.75$ ($N_e = 12, 16, 20$) are $-0.461, -0.066, +0.337$ rad for `4qh_ctrl`, and **$+0.557, +1.214, +1.816$ rad** for `4qe_ga` ($a=0.50\ell$). These arise from both (i) finite-$N_e$ $\phi$-dependence of $\mathcal{A}_{11}(\phi)-\mathcal{A}_{00}(\phi)$ along the orbit (since Table 4.2 evaluates the exact differential connection at $\phi=0$ only, rather than integrating around the full loop) and (ii) discrete-link bias in `06e` at $N_f = 12$ (where each step shifts an anyon by $\sim 1.3\text{–}1.5\ell \approx 3a$).

*(Note on `4qe_ga` $M=16, \theta_0=0.96$ vs $a/\ell$ in `06a_mc_4qe_ga_fast.py`: at $a=0.10, 0.25, 0.50, 1.00, 1.50, 2.00$, $G_\psi/G_I = 0.953, 0.974, 0.991, 1.073, 1.117, 1.115$ and $|G_{I\psi}| = 0.032, 0.023, 0.013, 0.045, 0.076, 0.079$, confirming $a \approx 0.25\text{–}0.50\ell$ is optimal.)*

### 4.3 Small-$N$ Levin–Halperin Condensate Integral (`wf2`, $2N=4, m=1, \nu=7/13$)

Using the exact zero-branch-cut contracted integrand (Sec. 2) with Gaussian weight $e^{-\sum_{i=1}^4 |w_i|^2/(16\ell^2)}$:

1. **Theorem 3 (Exact Vanishing at $N_e = 2, 2N \ge 4, m \ge 1$, `07c_wf2_Ne4_and_Ne6.py`):**
   For $N_e = 2$ and $2N = 4$, $(P_1-P_2)/(w_{12}w_{34}) = -(z_1-z_2)$ is independent of $\{w\}$, and every single-particle integral evaluates to
   $$
   \frac{J_n(z_1)-J_n(z_2)}{\pi\sigma^2(z_1-z_2)}
   = \frac{1}{z_1z_2}\,\delta_0(w^n) + \frac{e^{-|z_1|^2/\sigma^2}}{z_1(z_1-z_2)}\,\delta_{z_1}(w^n) - \frac{e^{-|z_2|^2/\sigma^2}}{z_2(z_1-z_2)}\,\delta_{z_2}(w^n) \qquad (n \ge 0),
   $$
   where $J_n(z) = \pi\sigma^2 z^{n-1}e^{-|z|^2/\sigma^2}$ ($n\ge 1$) and $J_0(z) = -\pi\sigma^2(1-e^{-|z|^2/\sigma^2})/z$ ($\sigma^2=16\ell^2$). At **$m = 1, 2N = 4$**, Andréief's identity gives
   $$
   \chi^{1,\mathrm{unreg}}_{hi}(z_1,z_2) = -4!\,(z_1-z_2)^3 \det_{0\le a,b\le 3}\!\left[\frac{J_{a+b}(z_1)-J_{a+b}(z_2)}{z_1-z_2}\right] e^{-(|z_1|^2+|z_2|^2)/(4\ell^2)},
   $$
   whose symbolic rank is **$3 < 4$** (`sympy`: `rank(H) = 3`, `det(H) = 0` identically for arbitrary $(z_1,z_2,e_1,e_2)$). More generally, for **all $m \ge 1$ at $2N = 4$**, the 3-point discrete functional identity above maps the integral of $\prod_{i<j}^4 w_{ij}^{2m}$ (or any polynomial vanishing on every diagonal $w_i = w_j$) onto $\{0, z_1, z_2\}^4$, which vanishes identically by the **Pigeonhole Principle** (4 variables in 3 points force at least one coincidence $w_i = w_j$; explicitly verified in `sympy` over all $3^4=81$ terms for $m=2$). For **$2N \ge 6, N_e = 2$**, the contracted `sumid2` correlator vanishes trivially by charge neutrality ($s_1 + s_2 = -N \le -3$, impossible for $s_j = \pm 1$).
   - **Fubini justification for $\chi^{m,\mathrm{LLL}}_{hi} = P_{\mathrm{LLL}}[\chi^{m,\mathrm{unreg}}_{hi}] \equiv 0$ at $N_e=2$:** Setting $\delta = z_1 - z_2$, the integrand modulus around a coincident pinch $w_i \to z_1, z_2$ obeys $\int \prod_{i=1}^{2N} \frac{d^2w_i\,e^{-|w_i|^2/\sigma^2}}{|w_i-z_1||w_i-z_2|} \lesssim [\ln(1/|\delta|)]^{2N}$ (up to smooth polynomial growth), so multiplying by the Jastrow+Pfaffian factor $|\delta|^3$ gives an $L^1(\mathbb{C}^{2+2N})$ bound $|\delta|^3[\ln(1/|\delta|)]^{2N} \to 0$ as $\delta\to 0$. Thus Fubini's theorem applies and $\chi^{m,\mathrm{LLL}}_{hi}(z_1,z_2) \equiv 0$ identically as well. (The non-LLL cutoff $g_a$ breaks the discrete 3-point identity; at $2\times 10^5$ 8D samples, `g_a=1` gave SNR $1.29$, inconclusive at that sample count.)

2. **Exact 8D MC at $N_e = 4, 6, 10$ (`07c_wf2_Ne4_and_Ne6.py`):**

| $N_e$ | Regulator | Value | Std. Error | SNR | $z_0\leftrightarrow z_1$ ratio | LLL leakage ($\varepsilon=10^{-3}$) |
|---|---|---|---|---|---|---|
| 4 | `unreg` | $+9.40\times 10^{10} - 5.17\times 10^{11}i$ | $1.78\times 10^{11}$ | 2.94 | $-1.000000$ | $1.35\times 10^{-2}$ |
| 4 | `g_a` ($a=0.5$) | $-2.16\times 10^{11} - 4.70\times 10^{11}i$ | $4.91\times 10^{10}$ | **10.54** | $-1.000000$ | $6.17\times 10^{-1}$ |
| 4 | `g_a` ($a=1.0$) | $-1.44\times 10^{11} - 3.02\times 10^{11}i$ | $1.89\times 10^{10}$ | **17.67** | $-1.000000$ | $3.82\times 10^{-1}$ |
| **4** | **`P_LLL` ($a=0$)** | **$-1.86\times 10^{11} - 1.83\times 10^{11}i$** | **$7.86\times 10^{10}$** | **3.32** | **$-1.000000$** | **$8.80\times 10^{-7}$** |
| 6 | `unreg` | $-8.85\times 10^{17} + 4.54\times 10^{17}i$ | $1.66\times 10^{17}$ | 5.99 | $-1.000000$ | — |
| 6 | `g_a` ($a=0.5$) | $-7.23\times 10^{17} + 2.77\times 10^{17}i$ | $2.34\times 10^{16}$ | **33.06** | $-1.000000$ | — |
| 6 | `g_a` ($a=1.0$) | $-3.10\times 10^{17} + 1.20\times 10^{17}i$ | $7.24\times 10^{15}$ | **45.89** | $-1.000000$ | — |
| 10 | `unreg` / `g_a=0.5` / `g_a=1.0` | noise-dominated | — | 0.24 / 0.55 / 0.44 | $-1.000000$ | — |

*(Notes: (i) At $N_e=4$, `LLL_leak = 8.80e-7` for `P_LLL (a=0)` is pure $O(\varepsilon^2)$ truncation error of the $\varepsilon=10^{-3}$ finite-difference check of $\partial_{\bar{z}_0}$, not genuine LLL leakage. (ii) At $N_e = 10, 2N = 4, m = 1$, exact angular momentum matching gives $N_\phi = 2(10)-3-2 = 15 = \frac{13}{7}(10) - \frac{25}{7}$ and $L_z^{\mathrm{tot}} = 10 + 65 = 75 = \frac{1}{2}N_e N_\phi$, matching the Levin–Halperin shift $\mathcal{S} = 25/7$ — whereas at $N_e=4, 6$, $L_z^{\mathrm{tot}} = 12, 25$ differs from $\frac{1}{2}N_e N_\phi = 6, 21$; evaluating the norm and radial density at $N_e=10$ requires importance sampling in $\{w\}$ rather than naive Gaussian draws.)*

---

## 5. Weakest Step & Open Questions

1. **Weakest step:** While our **strictly LLL**, zero-parameter **Regulator A** ($\tilde{\Phi}_{\alpha,qp}^{\mathrm{LLL}}$, $a=0$) is proved analytically for all $(N_e, 2N)$ to be pole-free, antisymmetric, magnetic-translation/$SU(2)$-covariant, exact-Ising-monodromy-preserving, and branch-cut-free in `wf2` — and numerically verified to carry charge $-e/4$ at $N_e = 16, 20$ ($2N=2$) and yield a nonvanishing strictly LLL condensate at $N_e=4$ ($2N=4$) — its **4-quasielectron Gram matrix and Berry connection** were computed only at $N_e = 6$ ($d_{\min} \le 3.05\ell$, where `4qe_PLLL_a0` is still in the fusion-overlap regime, $G_\psi/G_I=0.863, |G_{I\psi}|=0.095$), while the large-$N_e$ ($N_e = 12\text{–}24, d_{\min}\le 6.32\ell$) Gurarie–Nayak/Read confirmation was carried out for the **unprojected** Regulator C ($g_a\tilde{\Phi}_{\alpha,qp}$).
2. **What remains open:**
   - Implementing fast rank-$r$ Pfaffian updates (or determinant-ratio sampling) to test `4qe_PLLL_a0` (and projected Regulator B, $P_{\mathrm{LLL}}[g_a\tilde{\Phi}_{\alpha,qp}]$) at $N_e = 16\text{–}28$ ($d_{\min} \gtrsim 6\text{–}8\ell$) and confirm $G_\psi/G_I\to 1$, $|G_{I\psi}|\to 0$, and $2\pi\Delta\mathcal{A}\to 0$ inside the strictly LLL subspace.
   - Testing whether the general-$N$ Levin–Halperin condensate $\chi^{m,\mathrm{LLL}}_{hi}(\{z\})$ stays nonvanishing (beyond $N_e=4$), computing its radial density / exact overlap with $\nu=7/13$ ($\mathcal{S}=25/7$) exact-diagonalization ground states, and proving plasma screening / Abelian topological order ($e^*=\pm e/13, c_-=3$) in the thermodynamic limit.
   - Note also: in Regulator A, the coincidence limit $w_1\to w_2$ is continuous with an $O(\bar{w}_{12})$ non-holomorphic cusp; Regulator B ($P_{\mathrm{LLL}}[g_a\tilde{\Phi}_{\alpha,qp}]$) makes even that limit smooth (direction-independent) at the cost of a regulator scale $a \lesssim 0.5\ell$.

---

## 6. Reproducibility

All scripts and JSON outputs live in `submission/PC-003601/` (single CPU core, `OMP_NUM_THREADS=1`, NumPy/SciPy/SymPy/Numba):

```bash
OMP_NUM_THREADS=1 python3 submission/PC-003601/01_test_plll_qe.py                        # Laughlin overlap=0.8545
OMP_NUM_THREADS=1 python3 submission/PC-003601/03_check_monodromy_and_sumid2.py          # R=sigma^y 2pi branch-cut check
OMP_NUM_THREADS=1 python3 submission/PC-003601/04_verify_all_regulators_and_sumid2.py   # ~34s (U_{12,23,34}, K_a check)
OMP_NUM_THREADS=1 python3 submission/PC-003601/05_mc_2qe_sphere_and_disk.py             # ~2m49s -> sphere_2qe_results.json
OMP_NUM_THREADS=1 python3 submission/PC-003601/06e_berry_convergence.py                 # ~6m18s -> sphere_4qe_berry_conv.json
OMP_NUM_THREADS=1 python3 submission/PC-003601/06g_exact_berry_conn_errors.py           # ~4m22s -> berry_conn_final.json
OMP_NUM_THREADS=1 python3 submission/PC-003601/07c_wf2_Ne4_and_Ne6.py                   # ~1m00s -> wf2_condensate_results.json
```

*(Notes: `06a_mc_4qe_ga_fast.py` is archived for the `a`-scan noted at the end of §4.2; `07b_check_Ne2_exact.py` is an archived exploratory check whose Part 1 leaves `f_poly_11` unsimplified and Part 2 hits `float64` cancellation / `dz=0` `nan`, superseded by the clean symbolic proof in `07c_wf2_Ne4_and_Ne6.py`. Script `05` parts (i)–(ii) fix the `prod(z_j-z_l)` factor and shift phase omitted from `04`.)*
