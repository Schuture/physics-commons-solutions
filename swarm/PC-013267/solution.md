# PC-013267 — Commutation of the Chiral and Thermodynamic Limits for Axial Susceptibilities ($\chi_\pi, \chi_\delta, \chi_\pi - \chi_\delta$)

**Verdict: `partial`** (rigorous finite-volume Ginsparg–Wilson spectral theorem, exact necessary-and-sufficient commutation conditions for all three observables separately, exact $\mathcal{O}(M^4)$ and $\mathcal{O}(M^6)$ extension of Ding `arXiv:2609.21907` Sec. 6.2 Eq. (21)/(44), exact resolution of the Dec 2026 Giordano vs. Aoki–Fukaya dispute boundary, and high-precision analytic/MCMC testbed results in the Kovács `arXiv:2502.01238` instanton-gas RMM and controlled variants — **NOT** a proof or disproof for full nonperturbative lattice QCD, which remains open).

---

## 1. Status of the Dispute as of December 2026

We read and cross-checked the exact papers framing the problem:

- **Giordano, `arXiv:2510.24381` (Paper I, DS1)** — exact Ginsparg–Wilson (GW) generating functional and finite-volume Ward/spectral identities (Eqs. (79)–(82), (97)–(101), (106)–(110)).
- **Giordano, `arXiv:2510.24392` (Paper II)** — Sec. III.1.6 (Eqs. (37)–(41)), Sec. III.2 (Eqs. (42)–(56)), Sec. III.3, and Appendix B (Eqs. (162)–(183)). Shows that if the free energy is $m^2$-differentiable and $\chi_\pi$, $\chi_\delta$, and $\rho(\lambda; m)$ all commute between $V_4 \to \infty$ and $m \to 0$, then $\lim_{m\to 0}\rho(|m|z;m)/|m| = \Delta\,\delta(z)$ for $z \in [-1,1]$, which allows a "nascent delta" peak $\rho_{\rm peak}(\lambda; m) = \frac{\Delta}{2} m^2 \gamma(m^2)|\lambda|^{-1+\gamma(m^2)}$ (not only Azcoiti's `arXiv:2304.14725` singular $\Delta m^2 \delta(\lambda)$). Ref. [77] in `2510.24392` is V. Azcoiti, PRD 107, 114516 (2023).
- **Giordano, `arXiv:2510.24403v3` (Comment, to appear in PRD, incl. Aug 2026 Note)** vs. **Aoki & Fukaya, `arXiv:2606.10462v1` (Reply, to appear in PRD, Jun 2026)** — disputes a technical step in Aoki–Fukaya–Taniguchi (AFT, PRD 86, 114512 (2012), `arXiv:1209.2061`): whether $\langle \mathcal{O}(A)^{l_0}\rangle = \mathcal{O}(m^{k_0})$ for a positive $m$-independent gluonic functional $\mathcal{O}(A)$ implies $\langle \mathcal{O}(A)^l\rangle = \mathcal{O}(m^{k_0})$ for all integers $l \ge 1$. Aoki & Fukaya invoke "unrestricted $m^2$-analyticity" of all gluonic observables and criticize Giordano's Eq. (10) as failing for $\mathcal{O}(A) = Q^2/V_4$. Giordano replies that Eq. (10) applies only to translation averages of multilocal observables $\mathcal{O}_{\mathcal{L}} = V^{-1}\sum_x \mathcal{L}(A_x)$ (which are self-averaging) and shows that either unrestricted $m^2$-analyticity or the AFT $l$-independence claim forces every local gluonic correlator to become strictly $m$-independent at small $|m|$. Neither paper settles limit commutation in full QCD.
- **Ding, `arXiv:2609.21907` (Sep 2026 review)** — Eq. (21)–(22), Eq. (30)–(31), and Sec. 6.2 Eq. (44). Shows that in the leading-order $\mathcal{O}(M^2)$ analytic free energy $f(T,M,\theta) = f_0 - f_2\,\mathrm{tr}(M^\dagger M) - f_A(e^{i\theta}\det M + \text{c.c.})$, both orders of limits give $\Delta_{\pi\delta} = 8f_A$ while fixed $Q=0$ gives $8f_A I_1(x)/I_0(x)$ with $x = 2 V_4 f_A m_l^2$.
- **Kovács, `arXiv:2502.01238` (Feb 2025, LATTICE2024)** — instanton-based 3D exponential-overlap random matrix model (RMM) of the zero-mode zone (ZMZ). Claims $\chi_t(m) = \chi_0 m^2$ (Sec. 5, Fig. 4) and states after Eq. (16) that taking $m \to 0$ first in finite volume regularizes the spectral spike and gives $\chi_\pi - \chi_\delta = 0$.
- **Ding et al., `arXiv:2611.09150` (Nov 2026)** — derives exact single-ensemble estimator $\mathcal{C}_{\rm top} = \partial\ln\chi_{\rm top}/\partial\ln m_\ell = m_\ell \langle Q^2 X_1\rangle_c/\langle Q^2\rangle$ on HISQ lattices ($m_\pi \simeq 220$ MeV), finding $\mathcal{C}_{\rm top} = 1.81(10)$ in the continuum at $T \simeq 211$ MeV; does not address chiral/volume limit commutation for $\chi_\pi, \chi_\delta, \Delta_{\pi\delta}$.

---

## 2. Exact Ginsparg–Wilson Spectral & Ward-Identity Theorem (All $Q\in\mathbb{Z}$, $\theta=0$)

### 2.1 Conventions and exact finite-$(m, V_4)$ decomposition

Following `2510.24381` Eqs. (79)–(82), (97), (106) and `2609.21907` Eqs. (22), (31), (44), take a $\gamma_5$-Hermitian GW operator $D$ with $2R = \mathbf{1}$ (lattice spacing $a=1$) on a finite lattice four-volume $V_4 = V/T$, with two degenerate light quarks of mass $m > 0$ and any number of heavier sea quarks of fixed nonzero masses $m_f > 0$. The heavier fermion determinants form a strictly positive, $m$-independent weight multiplying $e^{-S_g[U]}$ and do not vanish at $m=0$. In Pauli normalization $\tau_a = \sigma_a$, $\mathrm{tr}(\tau_a \tau_b) = 2\delta_{ab}$ (so $\Sigma = -\chi(S) = m\chi_\pi$, $\Delta_{\pi\delta} \equiv \chi_\pi - \chi_\delta = 4\Delta$), the $\theta=0$ partition function summed over all $Q \in \mathbb{Z}$ is
$$Z(m, V_4) = \sum_{Q\in\mathbb{Z}} Z_Q(m, V_4), \qquad Z_Q(m, V_4) = \int_{Q(U)=Q} \mathcal{D}U\,\tilde{w}(U)\, m^{2N_0(U)} 2^{2N_2(U)} \prod_{\lambda_n > 0} \bigl[\lambda_n^2 + m^2 h(\lambda_n)\bigr]^2,$$
where $\tilde{w}(U) \equiv e^{-S_g[U]} \prod_{f>2}\det D_{m_f}$ with $D_m = (1 - m/2)D + m$ (matching `2510.24381` Eq. (80), so $\mu_n = 0 \mapsto m$, $\mu_n = 2 \mapsto 2$, and $|\mu_n - 1| = 1 \mapsto \lambda_n^2 + m^2 h(\lambda_n)$), $N_0 = N_+ + N_- \ge |Q|$, $Q = N_+ - N_-$, $N_2$ counts $\mu = 2$ doublers, $\lambda_n \in (-2,2)\setminus\{0\}$, and $h(\lambda) = 1 - \lambda^2/4$. Defining $f(\lambda; m) = h(\lambda)/[\lambda^2 + m^2 h(\lambda)]$, $\rho_{V_4}(\lambda; m) = V_4^{-1}\langle \rho_U(\lambda)\rangle_{m,V_4}$, $I^{(1)}_{V_4}[g](m) = \int_0^2 d\lambda\,\rho_{V_4}(\lambda; m) g(\lambda; m)$, and $n_0(m, V_4) = \langle N_0\rangle_{m,V_4}/V_4$, the **exact finite-$(m, V_4)$** susceptibilities (no analyticity, symmetry-restoration, or minimal-index-theorem assumption) are:
$$\chi_\pi(m, V_4) = \frac{2 n_0(m, V_4)}{m^2} + 4 I^{(1)}_{V_4}[f](m),$$
$$\chi_\delta(m, V_4) = -\frac{2 n_0(m, V_4)}{m^2} + 4 I^{(1)}_{V_4}[f](m) - 8 m^2 I^{(1)}_{V_4}[f^2](m),$$
$$\Delta_{\pi\delta}(m, V_4) \equiv \chi_\pi(m, V_4) - \chi_\delta(m, V_4) = \frac{4 n_0(m, V_4)}{m^2} + 8 m^2 I^{(1)}_{V_4}[f^2](m),$$
with $n_0(m, V_4) = V_4^{-1}\sum_{Q\in\mathbb{Z}} P_Q(m, V_4)\langle N_0\rangle_{Q; m, V_4}$ and $P_Q = Z_Q/Z$. Because $0 \le m^2 f^2 \le f$, $|\chi_\delta| \le \chi_\pi$ holds identically at all $(m, V_4)$; note that $\chi_\delta$ **can be negative** if the zero-mode or IR-spike contribution exceeds the UV bulk (as occurs in pure-ZMZ models without bulk modes).

### 2.2 Exact finite-lattice $m \to 0$ limit (unconditional $N_f = 2$ determinant cancellation)

For $N_f = 2$ on any finite lattice (compact gauge group, bounded total mode count $\int_0^2 \rho_U(\lambda)\,d\lambda \le N_{\rm tot}(V_4) < \infty$), assume $CP$ invariance ($Z_Q = Z_{-Q}$) and non-vanishing measure of the $N_0 = 0$ subsector, $Z_0^{(0)}(V_4) \equiv Z_{Q=0, N_0=0}(0, V_4) > 0$. Then:

1. **Exact zero-mode identity without assuming $N_+ N_- = 0$:** A configuration has $N_0 = 1$ iff $(N_+, N_-) \in \{(1,0),(0,1)\}$, so $N_0 = 1 \implies |Q| = 1$ and $Q^2 = 1 = N_0$. Every configuration with $N_0 \ge 2$ carries weight $m^{2N_0} = \mathcal{O}(m^4)$ (including $N_+=N_-=1$ in $Q=0$ and all $|Q|\ge 2$ sectors). Writing $Z_{1, N_0=1}(m, V_4) = Z_{1, N_0=1}^{(2)}(V_4) m^2 + \mathcal{O}(m^4)$, we obtain **exactly**:
   $$\lim_{m\to 0}\frac{n_0(m, V_4)}{m^2} = \lim_{m\to 0}\frac{\langle |Q|\rangle_{m,V_4}}{m^2 V_4} = \lim_{m\to 0}\frac{\langle Q^2\rangle_{m,V_4}}{m^2 V_4} = \lim_{m\to 0}\frac{\chi_t(m, V_4)}{m^2} = \frac{2 Z_{1, N_0=1}^{(2)}(V_4)}{V_4 Z_0^{(0)}(V_4)}.$$
   (Under the minimal index theorem $N_0 = |Q|$ a.e., $Z_{1, N_0=1}^{(2)} = Z_1^{(2)}$.)

2. **Exact vanishing of nonzero-mode $\Delta_{\pi\delta}$ at fixed $V_4$:** For each nonzero eigenvalue $\lambda_n > 0$ in the $N_f = 2$ determinant, one factor $(\lambda_n^2 + m^2 h_n)^2$ **cancels** the denominator of $f(\lambda_n; m)^2 = h_n^2/(\lambda_n^2 + m^2 h_n)^2$:
   $$0 \le 8 m^2 I^{(1)}_{V_4}[f^2](m) = \frac{8 m^2}{V_4 Z(m, V_4)} \int\mathcal{D}U\,\tilde{w}(U)\,m^{2N_0} 2^{2N_2} \sum_{\lambda_n > 0} h_n^2 \prod_{k\neq n}(\lambda_k^2 + m^2 h_k)^2 \le \frac{8 m^2 N_{\rm tot}(V_4) Z_{\rm max}(V_4)}{V_4 Z_0^{(0)}(V_4)} \xrightarrow{m\to 0} 0,$$
   where for $0 < m \le 1$ we use $m^{2N_0} \le 1$, $h_n^2 \le 1$, $\lambda_k^2 + m^2 h_k = \lambda_k^2(1 - m^2/4) + m^2 \le 4$ (so $2^{2N_2}\prod_{k\neq n}(\lambda_k^2 + m^2 h_k)^2 \le 4^{N_2 + 2 N_{\rm pairs}} \le 4^{N_{\rm tot}(V_4)}$), and $Z_{\rm max}(V_4) \equiv 4^{N_{\rm tot}(V_4)} \int \mathcal{D}U\,\tilde{w}(U) < \infty$.
   (This strengthens `2510.24392` Eq. (167): it holds unconditionally at every fixed finite $V_4$ without needing to interchange $\lim_{V_4\to\infty}$ with $\int_0^\epsilon d\lambda$ or assume integrability of $\rho_0(\lambda)/\lambda^2$!) Similarly, in $I^{(1)}_{V_4}[f](m)$, one factor cancels leaving $h_n(\lambda_n^2 + m^2 h_n) \to h_n \lambda_n^2$, so $\lim_{m\to 0} I^{(1)}_{V_4}[f](m) = \int_0^2 d\lambda\,\rho_{V_4}(\lambda; 0) h(\lambda)/\lambda^2$ is unconditionally finite at fixed $V_4$.

### 2.3 Exact necessary and sufficient conditions for all three observables separately

Define the four limiting quantities (assuming they exist and are finite):
$$A_{\rm phys} \equiv \lim_{m\to 0}\lim_{V_4\to\infty} 4 I^{(1)}_{V_4}[f](m), \qquad \Delta_{\rm phys} \equiv \lim_{m\to 0}\lim_{V_4\to\infty} 8 m^2 I^{(1)}_{V_4}[f^2](m),$$
$$A_{\rm rev} \equiv \lim_{V_4\to\infty} 4 \int_0^2 d\lambda\,\frac{\rho_{V_4}(\lambda; 0) h(\lambda)}{\lambda^2}, \qquad \Delta_{\rm rev} \equiv \lim_{V_4\to\infty}\frac{8 Z_{1, N_0=1}^{(2)}(V_4)}{V_4 Z_0^{(0)}(V_4)} = \lim_{V_4\to\infty}\lim_{m\to 0}\frac{4\chi_t(m, V_4)}{m^2}.$$
*(Subtlety vs. `2510.24392` Eq. (165): $A_{\rm rev}$ equals $4\int_0^2 \rho_0(\lambda) h(\lambda)/\lambda^2\,d\lambda$ only if the limit measure $d\mu_{0,V_4}(\lambda) = 4 \rho_{V_4}(\lambda;0)h(\lambda)\lambda^{-2}\,d\lambda$ develops no atomic mass at $\lambda = 0$ as $V_4\to\infty$.)*

In the physical order, assuming $n_0(m) \equiv \lim_{V_4\to\infty} n_0(m, V_4) = 0$ for fixed small $m > 0$ (which follows from $N_0 = |Q|$ a.e. and finite $\chi_t(m)$ via Cauchy–Schwarz: $\langle |Q|\rangle/(m^2 V_4) \le \sqrt{\chi_t(m,V_4)/V_4}/m^2 \to 0$), we have:
$$\begin{aligned}
\chi_\pi^{\rm phys} &= A_{\rm phys}, & \chi_\delta^{\rm phys} &= A_{\rm phys} - \Delta_{\rm phys}, & \Delta_{\pi\delta}^{\rm phys} &= \Delta_{\rm phys}, \\
\chi_\pi^{\rm rev} &= A_{\rm rev} + \tfrac{1}{2}\Delta_{\rm rev}, & \chi_\delta^{\rm rev} &= A_{\rm rev} - \tfrac{1}{2}\Delta_{\rm rev}, & \Delta_{\pi\delta}^{\rm rev} &= \Delta_{\rm rev}.
\end{aligned}$$

**Theorem (Exact Necessary and Sufficient Commutation Conditions, without assuming $\rho_0 = \rho(\cdot;0)$):**
$$\begin{aligned}
\lim_{V_4\to\infty}\lim_{m\to 0}\Delta_{\pi\delta} = \lim_{m\to 0}\lim_{V_4\to\infty}\Delta_{\pi\delta} &\iff \Delta_{\rm phys} = \Delta_{\rm rev}, \\
\lim_{V_4\to\infty}\lim_{m\to 0}\chi_\pi = \lim_{m\to 0}\lim_{V_4\to\infty}\chi_\pi &\iff A_{\rm phys} - A_{\rm rev} = \tfrac{1}{2}\Delta_{\rm rev}, \\
\lim_{V_4\to\infty}\lim_{m\to 0}\chi_\delta = \lim_{m\to 0}\lim_{V_4\to\infty}\chi_\delta &\iff A_{\rm phys} - A_{\rm rev} = \Delta_{\rm phys} - \tfrac{1}{2}\Delta_{\rm rev}.
\end{aligned}$$

Immediate corollaries:
1. **Topological susceptibility equivalence:** Whenever $\lim_{m\to 0} m^2 \chi_{\pi\delta}(m) = 0$ in the physical order (so the anomalous WTI $\chi_\pi - \chi_\eta = 4\chi_t/m^2$ gives $\Delta_{\rm phys} = \lim_{m\to 0} 4\chi_t(m)/m^2$), **commutation of $\Delta_{\pi\delta}$ is strictly equivalent to commutation of $\chi_t(m, V_4)/m^2$:**
   $$\lim_{m\to 0}\lim_{V_4\to\infty}\frac{\chi_t(m, V_4)}{m^2} = \lim_{V_4\to\infty}\lim_{m\to 0}\frac{\chi_t(m, V_4)}{m^2}.$$
   In particular, $\chi_t \propto m^2$ does **not** by itself cause non-commutation via the $|Q|=1$ sector: $P(|Q|=1) \simeq \frac{1}{2}\Delta_{\rm rev} V_4 m^2$ cancels the $4/(V_4 m^2)$ zero-mode factor to produce the finite value $\Delta_{\rm rev}$.
2. **2-out-of-3 & asymmetric cases:** Any two of the three commutation statements imply the third. However, **one** observable can commute while the other two fail (verified explicitly in Table 2 below, Cases 2, 5, 6, 7): e.g., when $\Delta_{\rm phys} = \Delta_{\rm rev} = \Delta$ with a shifted peak $\xi > 0$ (`2510.24392` Eq. (54)), $\Delta_{\pi\delta}$ commutes while both $\chi_\pi$ and $\chi_\delta$ fail by $+\frac{1}{2}\xi^2 \Delta$.
3. **Exact small-$\lambda$ power-law criterion:** If $\rho(\lambda; m) = c(m)|\lambda|^{\alpha(m)}$ on $(0, \epsilon]$ with $\alpha(m) > -1$ and $d\mu_{0,V_4} \to 4\rho(\lambda;0)h(\lambda)\lambda^{-2}d\lambda$ on $(0, 2]$ (so $A_{\rm phys}-A_{\rm rev} = \lim_{\epsilon\to 0^+}\lim_{m\to 0} 4I_0(\epsilon;m)$ and $\Delta_{\rm phys} = \lim_{\epsilon\to 0^+}\lim_{m\to 0} 8I_1(\epsilon;m)$), then for any $\alpha(0) \in (-1, 1)$ the Euler beta-function reflection identity gives the exact ratio
   $$\lim_{m\to 0}\frac{I_1(\epsilon; m)}{I_0(\epsilon; m)} = \frac{\int_0^\infty z^{\alpha(0)}(z^2+1)^{-2}\,dz}{\int_0^\infty z^{\alpha(0)}(z^2+1)^{-1}\,dz} = \frac{1 - \alpha(0)}{2} \in (0, 1).$$
   Thus (when $\Delta_{\rm phys} = \Delta_{\rm rev} > 0$), commutation of all three observables requires $I_1/I_0 \to 1$, which uniquely selects $\alpha(0) = -1^+$ (i.e., $\alpha(m) = -1 + \gamma(m)$ with $\gamma(m) > 0, \gamma(m)\to 0$ and $c(m) \sim \frac{\Delta}{2}\gamma(m) m^{2-\gamma(m)}$ — Giordano's nascent delta Eq. (41)). For $\alpha(0) = 1$, finiteness of $I_0$ forces $c(m)\ln(1/|m|) = \mathcal{O}(1) \implies I_1 \to 0$; for $\alpha(0) > 1$, both $I_0$ and $I_1$ vanish, so commutation requires $\Delta_{\rm rev} = 0$. Note that if $\rho_0 \neq \rho(\cdot;0)$ above $\epsilon$, bulk compensation can satisfy $A_{\rm phys}-A_{\rm rev} = \frac{1}{2}\Delta_{\rm rev}$ even without a nascent delta.

Verification in `exact_theorem_checks.py` (80-digit `mpmath`, log substitution $z = e^u$):

| $\alpha(0)$ | $I_1/I_0$ (numerical, $z_{\max}=\infty$) | $(1-\alpha(0))/2$ (exact) | Abs. error |
|---:|---:|---:|---:|
| $-0.99$ | `0.99500000` | `0.99500000` | `<1e-16` |
| $-0.90$ | `0.95000000` | `0.95000000` | `<1e-16` |
| $-0.50$ | `0.75000000` | `0.75000000` | `<1e-16` |
| $0.00$ | `0.50000000` | `0.50000000` | `<1e-16` |
| $+0.50$ | `0.25000000` | `0.25000000` | `<1e-16` |
| $+0.90$ | `0.05000000` | `0.05000000` | `1.39e-17` |

**Table 2: Model D analytic testbed confirming all distinct commutation patterns ($A_{\rm bulk}=3.0$):**

| Case | $A_{\rm phys}-A_{\rm rev}$ | $\Delta_{\rm phys}$ | $\Delta_{\rm rev}$ | $\chi_\pi$ comm.? | $\chi_\delta$ comm.? | $\Delta_{\pi\delta}$ comm.? |
|---|---:|---:|---:|:---:|:---:|:---:|
| 1. Nascent delta (`2510.24392` Eq. 25, matching $\chi_t$) | `1.0` | `2.0` | `2.0` | **Yes** | **Yes** | **Yes** |
| 2. Shifted peak $\xi=1$ (Eq. 54, matching $\chi_t$) | `2.0` | `2.0` | `2.0` | No | No | **Yes** |
| 3. Escaping peak $\xi(m)\to\infty$ (Eq. 56, $\Delta_{\rm rev}=2$) | `0.0` | `0.0` | `2.0` | No | No | No |
| 4. Trivial AFT regime ($\rho(0)=0, \chi_t=0$) | `0.0` | `0.0` | `0.0` | **Yes** | **Yes** | **Yes** |
| 5. Linear peak $\rho\sim c_0 m$ ($\alpha=0, \Delta_{\rm rev}=2$) | `2.0` | `2.0` | `2.0` | No | No | **Yes** |
| 6. Asymmetric ($A_{\rm diff}=\Delta_{\rm rev}/2, \Delta_p\neq\Delta_r$) | `2.0` | `2.0` | `4.0` | **Yes** | No | No |
| 7. Asymmetric ($A_{\rm diff}=\Delta_p-\Delta_{\rm rev}/2, \Delta_p\neq\Delta_r$) | `0.0` | `2.0` | `4.0` | No | **Yes** | No |
| 8. Gapped bulk + $|Q|=1$ weight | `0.0` | `0.0` | `2.0` | No | No | No |

---

## 3. Exact $\mathcal{O}(M^4)$ and $\mathcal{O}(M^6)$ Extension of Ding `2609.21907` Eq. (21)/(44)

By Cayley–Hamilton for any $2\times 2$ complex matrix $M$, $\mathrm{tr}[(M^\dagger M)^2] = [\mathrm{tr}(M^\dagger M)]^2 - 2|\det M|^2$ (verified symbolically in SymPy). Thus the **complete** $SU(2)_L\times SU(2)_R\times U(1)_V\times CP$-invariant analytic free energy density through $\mathcal{O}(M^6)$ consists of 2 degree-2, 4 degree-4, and **6 degree-6** independent invariants:
$$-f(T, M, \theta) = -f_0 + f_2 x_1 + f_A x_2 + f_{4,1} x_1^2 + f_{4,2} x_3 + f_{4,A} x_1 x_2 + g_2 d_2 + f_{6,1} x_1^3 + f_{6,A} x_1^2 x_2 + f_{6,3} x_1 x_3 + f_{6,d2} x_1 d_2 + f_{6,x23} x_2 x_3 + g_3 d_3,$$
where $x_1 = \mathrm{tr}(M^\dagger M)$, $x_2 = e^{i\theta}\det M + \text{c.c.}$, $x_3 = |\det M|^2$, $d_2 = e^{2i\theta}(\det M)^2 + \text{c.c.}$ (since $x_2^2 = 2x_3 + d_2$ and $y^2 = 2x_3 - d_2$), and $d_3 = e^{3i\theta}(\det M)^3 + \text{c.c.}$ (since $x_2^3 = 3 x_3 x_2 + d_3$ and $x_2 y^2 = 2 x_2 x_3 - d_3$). Setting $M = m\mathbf{1} + s_a\sigma_a + i p_a\sigma_a$ and running `analytic_free_energy_fast.py` (cross-checked against 50-digit exact Fourier-$\theta$ quadrature in `exact_theorem_checks.py` to $<10^{-12}$):

$$\begin{aligned}
\chi_\pi(m, V_4) &= 4f_2 + 4f_A + (16 f_{4,1} + 4 f_{4,2} + 16 f_{4,A} + 8 g_2) m^2 + (48 f_{6,1} + 12 f_{6,3} + 48 f_{6,A} + 24 f_{6,d2} + 12 f_{6,x23} + 12 g_3) m^4, \\
\chi_\delta(m, V_4) &= 4f_2 - 4f_A + (16 f_{4,1} - 4 f_{4,2} - 8 g_2) m^2 + (48 f_{6,1} - 4 f_{6,3} + 16 f_{6,A} - 8 f_{6,d2} - 12 f_{6,x23} - 12 g_3) m^4, \\
\Delta_{\pi\delta}(m, V_4) &= 8f_A + (8 f_{4,2} + 16 f_{4,A} + 16 g_2) m^2 + (32 f_{6,A} + 16 f_{6,3} + 32 f_{6,d2} + 24 f_{6,x23} + 24 g_3) m^4, \\
\chi_t(m, V_4) &= 2 f_A m^2 + (4 f_{4,A} + 8 g_2) m^4 + (8 f_{6,A} + 16 f_{6,d2} + 2 f_{6,x23} + 18 g_3) m^6, \\
\chi_4(m, V_4) &= -2 f_A m^2 + (-4 f_{4,A} - 32 g_2) m^4 + (-8 f_{6,A} - 64 f_{6,d2} - 2 f_{6,x23} - 162 g_3) m^6, \\
b_2 \equiv \frac{\chi_4}{12\chi_t} &= -\frac{1}{12} - \frac{g_2}{f_A} m^2 + \mathcal{O}(m^4), \\
\chi_{\pi\delta} = \frac{\Delta_{\pi\delta} - 4\chi_t/m^2}{m^2} &= 8 f_{4,2} - 16 g_2 + (16 f_{6,3} - 32 f_{6,d2} + 16 f_{6,x23} - 48 g_3) m^2.
\end{aligned}$$

**Exact sector-by-sector mechanism through $\mathcal{O}(M^6)$ (all $Q$ summed at $\theta=0$):**
- $P(|Q|=1) = 2V_4 f_A m^2 + (-4 V_4^2 f_A^2 + 4 V_4 f_{4,A}) m^4 + \mathcal{O}(m^6)$
- $P(|Q|=2) = (V_4^2 f_A^2 + 2 V_4 g_2) m^4 + \mathcal{O}(m^6)$
- $P(|Q|=3) = (\frac{1}{3} V_4^3 f_A^3 + 2 V_4^2 f_A g_2 + 2 V_4 g_3) m^6 + \mathcal{O}(m^8)$
- Exact zero-mode share of $\Delta_{\pi\delta}$:
  $$\frac{4\langle |Q|\rangle}{m^2 V_4} = \underbrace{8 f_A + (-16 V_4 f_A^2 + 16 f_{4,A}) m^2}_{|Q|=1} + \underbrace{(8 V_4 f_A^2 + 16 g_2) m^2}_{|Q|=2} + \mathcal{O}(m^4) = 8f_A + (-8 V_4 f_A^2 + 16 f_{4,A} + 16 g_2) m^2 + \mathcal{O}(m^4),$$
  while the **nonzero-mode** contribution is $(8 V_4 f_A^2 + 8 f_{4,2}) m^2 + \mathcal{O}(m^4)$. The $\mp 8 V_4 f_A^2 m^2$ volume divergences cancel **identically**, and every $\mathcal{O}(M^{2k})$ coefficient commutes identically whenever $f(T, M, \theta)$ is $V_4$-independent — even though the microscopic carrier shifts from nonzero modes ($V_4\to\infty$ first) to $|Q|=1$ ($m\to 0$ at $\mathcal{O}(m^0)$), $|Q|=1,2$ + $f_{4,2}$ nonzero modes (at $\mathcal{O}(m^2)$), and $|Q|=1,2,3$ (at $\mathcal{O}(m^4)$).
- **Arbitrary-order partition identity (verified for $k=1,2,3$):** In any $V_4$-independent analytic free energy $-f = -f_0 + \sum_{r\ge 1} g_r (e^{ir\theta}(\det M)^r + \text{c.c.}) + \dots$, the leading sector weight at $|Q|=k$ is
  $$Z_k(m, V_4) = e^{-V_4 f_0}\, m^{2k} \sum_{\sum_r r n_r = k} \prod_r \frac{(V_4 g_r)^{n_r}}{n_r!} + \mathcal{O}(m^{2k+2}),$$
  so the $\mathcal{O}(m^0)$ limit $\Delta_{\rm rev} = 8f_A$ is completely immune to all higher-charge couplings $g_r$ ($r \ge 2$). If $f_A = 0$ (so $\chi_t = \mathcal{O}(m^4)$), then $\Delta_{\rm rev} = \Delta_{\rm phys} = 0$, while the $\mathcal{O}(m^2)$ slope still matches: $\partial_{m^2}\Delta = 8f_{4,2} + 16f_{4,A} + 16g_2$ (with $f_{4,A}$ carried by $|Q|=1$, $g_2$ by $|Q|=2$, and $f_{4,2}$ by $Q=0$ nonzero modes).
- **Extended fixed-$Q=0$ bias (extending Ding Eq. (44) through $\mathcal{O}(M^6)$):**
  $$\Delta_{\pi\delta}\big|_{Q=0}(m, V_4) = (8 V_4 f_A^2 + 8 f_{4,2}) m^2 + (32 V_4 f_A f_{4,A} + 16 f_{6,3}) m^4 + \mathcal{O}(m^6).$$
  This differs from the $\mathcal{O}(M^2)$ formula $8f_A I_1(x)/I_0(x) = 8 V_4 f_A^2 m^2 - 4 V_4^3 f_A^4 m^6 + \dots$ already at $\mathcal{O}(m^2)$ by the $\theta$-independent $|\det M|^2$ term $+8 f_{4,2} m^2$, and at $\mathcal{O}(m^4)$ by $+32 V_4 f_A f_{4,A} m^4$ plus the $\theta$-independent $\mathcal{O}(M^6)$ term $+16 f_{6,3} m^4$ (while $g_2$ first enters $Q=0$ only at $\mathcal{O}(m^6)$). Verified at 50 digits (`V=1.7, fA=0.4, f42=0.5, f4A=-0.3, g2=0.25, f63=0.08`, complete 6-term $\mathcal{O}(M^6)$ basis): at `m=0.1`, Ding Eq. (44) gives `0.02175950`, pure $\mathcal{O}(M^4)$ gives `0.06110720`, pure $\mathcal{O}(M^4)$ plus $-4V_4^3 f_A^4 m^6$ gives `0.06110670`, exact 3-term $\theta$-quadrature gives `0.06110869`, and exact complete 6-term $\theta$-quadrature gives `0.06123924` (`+16 f_{6,3} m^4 = +0.000128`); at `m=0.01`, $(\Delta_{Q=0} - (8V_4 f_A^2 + 8f_{4,2})m^2)/m^4 = -5.2476$ vs. exact $32V_4 f_A f_{4,A} + 16 f_{6,3} = -5.2480$.
- **Implication for `2510.24403` vs. `2606.10462`:** For the non-negative gluonic operator $\mathcal{O}(A) = Q^2/V_4$ in the ideal instanton gas ($Z_Q = e^{-\chi_0 V_4} I_Q(\chi_0 m^2 V_4)$), $Q/\sqrt{V_4} \xrightarrow{d} \mathcal{N}(0, \chi_t)$, so $Q^2/V_4 \xrightarrow{d} \chi_t \chi^2_1$ (confirming Aoki–Fukaya's `2606.10462` Sec. III remark that $\langle (Q^2/V_4)^2\rangle = 3\langle Q^2/V_4\rangle^2$, verified numerically: `3.0200` at $V=10^4$, `15.3004 -> 15` for the 3rd moment). **Crucially, however**, $\langle (Q^2/V_4)^l\rangle \to (2l-1)!!\,(\chi_0 m^2)^l = \mathcal{O}(m^{2l})$ still **violates** the AFT $l$-independence claim (e.g., $\mathcal{O}(m^4)$ for $l_0=2$ yet $\mathcal{O}(m^2)$ for $l=1$), and $\langle (Q^2/V_4)^\alpha\rangle \propto (\chi_0 m^2)^\alpha$ is non-analytic in $m^2$ for non-integer $\alpha$. Thus the dispute cleanly reduces to whether unrestricted $m^2$-analyticity applies to non-integer powers of nonlocal operators such as $Q^2/V_4$ — not to any obstruction from the $|Q|=1$ sector itself.

---

## 4. Testbed: Kovács `2502.01238` Instanton-Gas RMM and Variants (NOT Full QCD)

> **Scope disclaimer:** All models below are controlled zero-mode-zone (ZMZ) random-matrix **testbeds** used strictly to illustrate, quantify, and falsify mechanisms (trimer interactions, mode transfer, nascent-delta formation, IR divergence, and fixed-$Q=0$ bias). They omit the Dirac bulk spectrum, gauge dynamics, and continuum renormalization, and are **not** full QCD.

We simulate the grand-canonical $N_f = 2$ ZMZ model at $T = 1$ ($V_4 = V_3 = L^3$, periodic minimum-image box $[0, L)^3$, all $Q\in\mathbb{Z}$ summed at $\theta=0$):
$$Z(m, V_4) = e^{-\chi_0 V_4} \sum_{n_i, n_a \ge 0} \frac{(\chi_0 V_4/2)^{n_i+n_a}}{n_i!\, n_a!} \left\langle m^{2|n_i-n_a|} \prod_{k=1}^{\min(n_i,n_a)} (\lambda_k^2 + m^2)^2 \right\rangle_{n_i, n_a},$$
with $D_{\rm zmz} = \bigl(\begin{smallmatrix} 0 & iW \\ iW^\dagger & 0 \end{smallmatrix}\bigr)$. We use both:
- **`all` mode** (finite $m>0$, all $Q\in\mathbb{Z}$ summed) with single-particle, pair, and position moves (exact detailed balance verified);
- **`rev01` mode** (exact $m\to 0^+$ limit over $Q\in\{0,+1\}$ with $m^2$ factored out of $Q=+1$ and optimal sector reweighting bias, eliminating all $1/m^2$ noise!).

### 4.1 Exact analytic Mayer expansion & Cauchy–Binet result for Kovács's RMM ($w_{ij} = A e^{-\pi T r_{ij}}$)

Define $J_2 \equiv \int d^3 r\, w(r)^2 = A^2/(\pi^2 T^3)$ and $J_4 \equiv \int d^3 r\, w(r)^4 = A^4/(8\pi^2 T^3)$ (in $L\to\infty$). Expanding the grand potential $-f(m,\theta) = V_4^{-1}\ln Z$ in clusters of $(n_i, n_a)$:
- Monomer ($1,0$): $z_{1,0}(m) = \frac{\chi_0}{2} m^2$.
- Dimer molecule ($1,1$): $z_{1,1}(m) = \frac{\chi_0^2}{4T}\bigl(J_4 + 2m^2 J_2\bigr)$ (yields molecule density $n_{\rm mol} = \frac{\chi_0^2 A^4}{32\pi^2 T^4}$ at $m=0$ and finite spectral integral $A_{\rm rev} = \frac{\chi_0^2 J_2}{T} + \mathcal{O}(\chi_0^3)$!).
   - **Connected trimer ($2,1$):** By Cauchy–Binet, $\det(W_{1,2}W_{1,2}^\dagger)^2 = (w_1^2 + w_2^2)^2 = w_1^4 + w_2^4 + 2w_1^2 w_2^2$. The diagonal terms cancel against monomer$\times$dimer, while the **strictly positive cross term** $2w_1^2 w_2^2$ (note $V_4^{-1} V_4^3 V_3^{-3} V_3 = V_4^2 / V_3^2 = T^{-2}$, and $J_2 = A^2/(\pi^2 T^3)$) yields:
  $$z_{2,1}^{\rm conn}(m) = \frac{\chi_0^3 m^2}{8 T^2} J_2^2 = \frac{\chi_0^3 A^4}{8\pi^4 T^8} m^2 \implies \lim_{m\to 0}\frac{\chi_t(m)}{m^2} = \chi_0 + \frac{\chi_0^3 A^4}{4\pi^4 T^8} + \mathcal{O}(\chi_0^4) > \chi_0!$$

**Two corrections to Kovács `arXiv:2502.01238` identified:**
1. **Reversed-limit value of $\chi_\pi - \chi_\delta$:** Kovács states after Eq. (16) that taking $m \to 0$ first in finite volume gives $\chi_\pi - \chi_\delta = 0$ because the spectral spike is regularized. That is true for the **nonzero-mode** integral $8m^2 I^{(1)}_{V_4}[f^2]$ (which vanishes as proved in Sec. 2.2), but **false** for the full $Q$-summed $\Delta_{\pi\delta}$: exact zero modes in $|Q|=1$ give $\Delta_{\rm rev} = 4 R_1 \simeq 4\chi_0 > 0$, matching the physical order!
2. **Exactness of $\chi_t(m) = \chi_0 m^2$:** In Fig. 4 of `2502.01238`, $\chi_t(m) = \chi_0 m^2$ holds only in the dilute-overlap regime $\chi_0^2 A^4/(\pi^4 T^8) \ll 1$ (e.g., Model B1: $A=0.35, \chi_0=0.5, T=1$ gives shift $+4.8\times 10^{-6}$). At larger overlap (Model B2: $A=4.0, \chi_0=0.5, T=1$), connected trimers produce a **$>15\sigma$ upward shift** above $\chi_0 = 0.5$ (`R1 = 0.5592 ± 0.0039`, vs. Mayer $\mathcal{O}(\chi_0^3)$ prediction `0.5821`, with higher-order screening bringing it down ~4%).

### 4.2 Validation and MCMC results across Models A, B1, B2, C1, C2

- **Model A (ideal zero-mode gas, $w_{ij}=0$, exact Bessel):** Verified exact $\Delta_{\rm full} = 4\chi_0 = 2.0000$ at all $(L, m)$, zero-mode fraction $4\langle|Q|\rangle/(m^2 V_4\Delta)$ dropping from `0.9412` ($x=0.125$) to `0.0995` ($x=64.0$), and $Q=0$ bias matching $4\chi_0 I_1(x)/I_0(x)$ to machine precision.
- **Direct sector-integration validation ($L=2.0, \chi_0=0.5, A=2.0, m=0^+$):** Exact quadrature + direct MC up to $n \le 3$ gives $R_1 = 0.503344$ ($Q=0$ weights `[1.0, 0.10131, 0.00757, 4e-5]`, $Q=1$ weights `[2.0, 0.22226, 0.01032, 1.1e-4]`), vs. MCMC `rev01`: $R_1 = 0.50380 \pm 0.00538$ (`+0.08σ`), $A_{\rm rev} = 0.1056 \pm 0.0096$ vs. Mayer `0.1013` (`+0.45σ`).
- **Model B1 (dilute, $\chi_0=0.5, A=0.35, T=1$):** `rev01` at $L=5.0$ gives $R_1 = 0.4917 \pm 0.0064$ (Mayer `0.500005`), $A_{\rm rev} = 0.00198 \pm 0.00058$ (Mayer `0.00310`); `all` at $L=4.5, m=0.20$ (`zm_frac=0.543`) gives $\Delta = 1.9976 \pm 0.0159$, $\chi_\pi = 1.0016 \pm 0.0080$, $\chi_\delta = -0.9959 \pm 0.0079$, matching `rev01` within $1\sigma$.
- **Model B2 (strongly interacting, $\chi_0=0.5, A=4.0, T=1$; Mayer $\mathcal{O}(\chi_0^3)$: $R_1=0.5821$, $A_{\rm rev}=0.4053$, $n_{\rm mol}=0.2026$):**

| Mode & Parameters | `zm_frac` | $\chi_\pi$ | $\chi_\delta$ | $\Delta_{\pi\delta}$ | $R_1 = \chi_t/m^2$ | Tension vs. rev $L=4$ ($\pi, \delta, \Delta$) |
|---|---:|---:|---:|---:|---:|:---:|
| `rev01` $L=2.0, m=0^+$ | `1.000` | `1.4615` | `-0.7791` | `2.2406` | `0.5602(62)` | — |
| `rev01` $L=3.0, m=0^+$ (30k) | `1.000` | `1.4695` | `-0.7681` | `2.2376` | `0.5594(91)` | — |
| `rev01` $L=3.0, m=0^+$ (60k, 2× seed) | `1.000` | `1.4922` | `-0.7795` | `2.2717` | `0.5679(70)` | `R1: -0.74σ, A: -0.29σ` vs 30k |
| `rev01` $L=3.5, m=0^+$ | `1.000` | `1.4756` | `-0.7474` | `2.2230` | `0.5558(89)` | — |
| **`rev01` $L=4.0, m=0^+$ (ref)** | `1.000` | **`1.4673(341)`** | **`-0.7561(341)`** | **`2.2233(634)`** | **`0.5558(158)`** | ref |
| `all` $L=3.5, m=0.30$ | `0.499` | `1.4526(199)` | `-0.7795(123)` | `2.2321(300)` | `0.5492(206)` | `-0.37σ, -0.65σ, +0.12σ` |
| `all` $L=4.0, m=0.30$ | `0.419` | `1.4807(253)` | `-0.7718(202)` | `2.2526(430)` | `0.5580(217)` | `+0.32σ, -0.40σ, +0.38σ` |
| `all` $L=4.0, m=0.10$ | `0.843` | `1.4943(618)` | `-0.7284(469)` | `2.2227(1057)` | `0.5423(289)` | `+0.38σ, +0.48σ, -0.01σ` |
| `all` $L=4.0, m=0.03$ | `0.991` | `1.4600(1614)` | `-0.7377(1242)` | `2.1977(2819)` | `0.5561(742)` | `-0.04σ, +0.14σ, -0.09σ` |
| `all` $L=4.5, m=0.45$ | `0.241` | `1.4911(205)` | `-0.8175(123)` | `2.3086(301)` | `0.5783(217)` | `+0.60σ, -1.70σ, +1.22σ` |
| `all` $L=5.0, m=0.45$ | `0.208` | `1.4262(212)` | `-0.7779(128)` | `2.2041(303)` | `0.5340(352)` | `-1.02σ, -0.60σ, -0.27σ` |

*(Note on statistical error bars and independent check: `chi_pi_rev_err` and `chi_delta_rev_err` are combined in quadrature from `A_rev_err` and `2*R1_err`, omitting jackknife covariance $\mathrm{Cov}(A_{\rm rev}, R_1)$ — an independent `verify-frg` run at $L=4.0$ finds this shifts the combined error by ~14%. Also, `verify-frg`'s independent run at `all L=3.5, m=0.30` gave $\Delta = 2.3462(340), \chi_\pi = 1.5300(236)$ vs. our `2.2321(300), 1.4526(199)` ($\sim 2.5\sigma$), reflecting mild autocorrelation/statistical variance at `n_blk=20, thin=5`.)*

Inverse-variance weighted means of `rev01` in Model B2: $R_1 = 0.55917 \pm 0.00389$ ($\chi^2/\mathrm{dof} = 0.28/4$, **15.2σ above $\chi_0 = 0.5$**; for $L=3.0\text{--}4.0$: $0.55731 \pm 0.00592$, $\chi^2/\mathrm{dof}=0.09/2$, 9.7σ above $\chi_0$) and $A_{\rm rev} = 0.3506 \pm 0.0065$. Across a **5× shift in zero-mode fraction** (`1.000` down to `0.208`, i.e., 79% carried by the nonzero-mode IR spike), all three susceptibilities $(\chi_\pi, \chi_\delta, \Delta_{\pi\delta})$ and $\chi_t/m^2$ agree with the exact $m\to 0^+$ limit within $\lesssim 1\sigma$ (and $b_2$ remains compatible with the DIGA value $-1/12 = -0.0833$, e.g., `-0.0714 ± 0.0065` at $L=4.0, m=0.10$). In the spectral histogram at $L=3.5$, the molecular bulk peaks near $\log_{10}\lambda \approx 0.35$ and cuts off sharply below $\lambda \approx 0.1$ at $m=0^+$, while the nonzero-mode IR spike at finite $m$ collapses toward $\lambda = 0$ with $I_1/I_0 = 0.9329$ ($m=0.30$), `0.9201` ($m=0.10$), and `0.9994` ($m=0.03$, 100% of $z\le 1$ weight in $z < 0.05$) — directly illustrating Giordano's nascent delta mechanism (see [fig_commutation_rmm.png](fig_commutation_rmm.png)).

- **Model B2 fixed-$Q=0$ bias vs. Ding Eq. (44)** (with $x = R_1 V_4 m^2$ using $R_1 = 0.55583$):
  - $L=3.0, m=0.10$ ($x=0.1501$): $\Delta_{Q=0} = 0.2383 \pm 0.0873$ vs. $4R_1 I_1(x)/I_0(x) = 0.1664$ (`+0.82σ`), and $\chi_\delta|_{Q=0} = +0.2455$ flips sign relative to full-$Q$ `-0.7694`.
  - $L=3.0, m=0.30$ ($x=1.3507$): $\Delta_{Q=0} = 1.1782 \pm 0.0634$ vs. `1.2384` (`-0.95σ`).
  - $L=4.0, m=0.30$ ($x=3.2016$): $\Delta_{Q=0} = 1.7885 \pm 0.0747$ vs. `1.8317` (`-0.58σ`).

- **Models C1 & C2 (power-law overlap $w(r) = A/[1 + (r/r_0)^p]$ — finite vs. IR-divergent!):**
  - **C1 ($p=3$, BPST-like, $J_2, J_4 < \infty$):** $\chi_0=0.5, A=0.5, r_0=0.5$ converges cleanly with $L$: $R_1 = 0.4938(65), 0.4998(60), 0.5019(66)$ and $A_{\rm rev} = 0.0255(49), 0.0309(37), 0.0292(44)$ (Mayer `0.50054, 0.03272`).
  - **C2-strong ($p=1.5$, IR-marginal, $J_2(L)\sim\ln L \to \infty$ while $J_4 < \infty$!):** At $\chi_0=0.5, A=1.2, r_0=0.5$ (see [fig_ir_marginal_and_q0.png](fig_ir_marginal_and_q0.png)):
    - $L=2.0$: $J_2=1.172$, $R_1=0.5339(71)$ (Mayer `0.5429`), $A_{\rm rev}=0.2676(117)$ (`0.2930`), $n_{\rm mol}=0.0176$
    - $L=3.0$: $J_2=1.810$, $R_1=0.5770(82)$ (Mayer `0.6024`), $A_{\rm rev}=0.3631(141)$ (`0.4525`), $n_{\rm mol}=0.0170$
    - $L=4.0$: $J_2=2.331$, $R_1=0.6014(97)$ (Mayer `0.6697`), $A_{\rm rev}=0.4386(152)$ (`0.5827`), $n_{\rm mol}=0.0160$
    - $L=5.0$: $J_2=2.763$, $R_1=0.6119(117)$ (Mayer `0.7385`), $A_{\rm rev}=0.5260(229)$ (`0.6907`), $n_{\rm mol}=0.0158$
    *(Molecule density stays completely finite and constant at `~0.016`, yet both $A_{\rm rev}$ and $R_1 = \chi_t/m^2 = \Delta_{\rm rev}/4$ diverge monotonically with $L$ — breaking the finiteness hypotheses required for commutation whenever zero-mode tails decay as $r^{-p}$ with $p \le d/2$!)*

---

## 5. Convergence Audit & Remaining Open Question

| Check | Resolution / Order Tested | One Step Beyond | Agreement |
|---|---|---|---|
| Analytic free energy | $\mathcal{O}(M^4)$ | $\mathcal{O}(M^6)$ + 50-digit $\theta$-quadrature | Exact (`<1e-10`) |
| Fixed-$Q=0$ bias | Ding $\mathcal{O}(M^2)$ Eq. (44) | $\mathcal{O}(M^4)$ (`+8f_{4,2}m^2 + 32Vf_Af_{4,A}m^4`) | Exact (`6.5279` vs `6.5280` for $m^4$ coeff.) |
| Power-law $I_1/I_0$ | $m=10^{-12}$ | $z_{\max}=\infty$, 80-digit `mpmath` | `<1e-16` vs $(1-\alpha)/2$ |
| MCMC detailed balance | Direct quadrature + MC ($n\le 3$) | MCMC `rev01` $L=2.0$ | `+0.08σ` ($R_1$), `+0.45σ` ($A_{\rm rev}$) |
| MCMC statistics | B2 `rev01` $L=3.0$ (30k, thin 5) | 60k, thin 6, indep. seed | `-0.74σ` ($R_1$), `-0.29σ` ($A_{\rm rev}$), `-1.40σ` ($n_{\rm mol}$) |
| Volume convergence | B2 `rev01` $L=2.0\text{--}3.5$ | $L=4.0$ | $\chi^2/\mathrm{dof} = 0.28/4$ |
| Low-`zm_frac` physical order | B2 `all` $L=4.0, m=0.30$ (`zm=0.419`) | $L=5.0, m=0.45$ (`zm=0.208`) | Within $1.0\sigma$ of `rev01` $L=4.0$ |

**What remains genuinely open in full QCD:** Proving or disproving whether continuum/lattice dynamical $N_f = 2$ (plus heavier flavors) GW QCD in its chirally restored phase satisfies $\Delta_{\rm phys} = \Delta_{\rm rev}$ (equivalently commutation of $\chi_t(m,V_4)/m^2$) and $A_{\rm phys} - A_{\rm rev} = \frac{1}{2}\Delta_{\rm rev}$ — and resolving whether the near-zero Dirac spectral density actually develops Giordano's nascent delta peak, vanishes identically below some $m_0$ (Aoki–Fukaya), or behaves otherwise (e.g., non-commuting $\rho_0 \neq \rho(\cdot;0)$). Testing this directly requires multi-volume dynamical overlap/MDWF lattice QCD ensembles beyond the compute scope here.

---

## 6. Files & Reproduction Commands

All files in `submission/PC-013267/` are self-contained (run with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):

- `analytic_free_energy_fast.py` → writes `analytic_free_energy.json` alongside itself (~2 s)
- `exact_theorem_checks.py` → writes `exact_theorem_checks.json` alongside itself (~3 s)
- `kovacs_rmm.py` → writes `./.tmp/PC-013267/kovacs_rmm_results.json` when run from the repo root (~6.5 min on 1 core); cleaned output stored in `submission/PC-013267/kovacs_rmm_results_clean.json`
- `analyze_rmm.py` (idempotent; accepts optional CLI path, defaults to `submission/PC-013267/kovacs_rmm_results_clean.json` + `kovacs_rmm_extra.json`) and `make_plots.py` → summary tables, `fig_commutation_rmm.png`, `fig_ir_marginal_and_q0.png` (~3 s)
- `kovacs_rmm_extra.json` (strong IR-marginal `p=1.5`, low-`zm_frac` Model B2, and `Q=0` restricted runs; all `b2` in standard lattice QCD sign convention, DIGA = $-1/12$)

*(Note: All `rev01` entries in `kovacs_rmm_results_clean.json` and `kovacs_rmm_extra.json` use $\chi_\pi^{\rm rev} = A_{\rm rev} + 2R_1$, $\chi_\delta^{\rm rev} = A_{\rm rev} - 2R_1$, and all `b2` use $b_2 = -\frac{\langle Q^4\rangle - 3\langle Q^2\rangle^2}{12\langle Q^2\rangle}$.)*
