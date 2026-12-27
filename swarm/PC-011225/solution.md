# Reality and Infrared Stability of the Three-Dimensional Turbulence Fixed Point (PC-011225)

**Verdict:** `partial` — Rigorous resolution of the physical $d=3$ problem across $\varepsilon \in (0, 2]$ remains open. We establish a collection of exact analytical, symbolic, and high-precision numerical results covering (i) the 5-loop $d \to \infty$ MS-scheme reconstruction and explicit 4-loop scheme equivalence, (ii) exact fold, multi-valuedness, and monodromy theorems for the conjectured closed form $\omega_{[1/2]}(\varepsilon)$ of Adzhemyan et al. (`arXiv:2610.01507`), (iii) a constructive proof of 5-loop non-decidability together with synthetic ground-truth control benchmarks across resummation classes, and (iv) exact finite-$d$ two-loop calculations, the exact analytical $1/d$ expansion of $\lambda(d)$ through $\mathcal{O}(d^{-3})$, and a quantitative stability-boundary audit (symbolic verification, fixed-$d$ node-to-focus transition, and Hopf/saddle-node crossings) building on the two-loop $(\varepsilon, \Delta)$ trace and determinant formulas (Eqs. 86–87) of Adzhemyan et al. (`arXiv:nlin/0407067`).

All calculations are fully reproduced by running (from this directory):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_rg.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 derive_lambda_invd.py
```
Generated structured data: [analysis_data.json](analysis_data.json).

---

## 1. Status of Literature & Scope

We directly inspected the arXiv TeX sources of the core papers:
- **Adzhemyan, Davletbaeva, Evdokimov, Kompaniets (2026)**, `arXiv:2610.01507` (`main.tex`, `SM.tex`, `references.bib`): computes $\omega(\varepsilon)$ in $d \to \infty$ to five loops,
  $$\omega(\varepsilon) = 2\varepsilon + \frac{2}{3}\varepsilon^2 + \frac{10}{9}\varepsilon^3 + \frac{56}{27}\varepsilon^4 + \frac{340}{81}\varepsilon^5 + \mathcal{O}(\varepsilon^6), \tag{1}$$
  rewrites it as $\omega(\varepsilon) = 2\varepsilon + \frac{2}{3}\varepsilon^2 f(\varepsilon/3)$ with $f(x) = 1 + 5x + 28x^2 + 170x^3 + \mathcal{O}(x^4)$, matches $(1,5,28,170)$ to OEIS A143647, and conjectures the $[1/2]$ Padé continuation
  $$\omega_{[1/2]}(\varepsilon) = 2\varepsilon + \frac{6\varepsilon^2 - 10\varepsilon^3}{9 - 30\varepsilon + 22\varepsilon^2} = \frac{17}{11}\,\varepsilon\,\frac{(\varepsilon - z_-)(\varepsilon - z_+)}{(\varepsilon - p_-)(\varepsilon - p_+)}, \tag{2}$$
  with $z_{\pm} = \frac{3}{34}(9 \pm \sqrt{13})$ and $p_{\pm} = \frac{3}{22}(5 \pm \sqrt{3})$. In the Supplemental Material, it integrates $d\tilde{h}^*/d\varepsilon = 2\tilde{h}^*/\omega_{[1/2]}(\varepsilon)$ to obtain the MS-scheme fixed point $\tilde{h}^*(\varepsilon)$ and compares Padé poles of $f(x)$ ($[0/1], [1/1], [0/2], [2/1], [1/2], [0/3]$).
- **Adzhemyan, Evdokimov, Kompaniets (2024)**, `arXiv:2405.14533` (*Nucl. Phys. B* **1008**, 116716): four-loop $d \to \infty$ anomalous dimension $\gamma_\nu(\mathcal{H}, \varepsilon)$ in a massless BPHZ-like scheme ($\mathcal{H} = 2^{\varepsilon-2} h$) and (Appendix) in a sharp-IR-cutoff scheme $F(m/k)=\theta(k-m)$.
- **Adzhemyan, Antonov, Gol'din, Kim, Kompaniets (2008)**, `arXiv:0809.1289` (*J. Phys. A* **41**, 495002): three-loop $d \to \infty$ MS results for $Z_\nu(u, \varepsilon)$, $\gamma_\nu(u) = \frac{1}{4}u + \frac{1}{32}u^2 + \frac{7}{512}u^3 + \mathcal{O}(u^4)$, $u_*(\varepsilon)$, and $\omega(\varepsilon)$.
- **Adzhemyan, Antonov, Kompaniets, Vasil'ev (2003)**, `arXiv:nlin/0207007` (*Int. J. Mod. Phys. B* **17**, 2137): complete two-loop calculation for general $d$, including exact analytical integrands $\psi_0, \dots, \psi_4(z, x; d)$ in the Appendix.
- **Adzhemyan, Honkonen, Kompaniets, Vasil'ev (2003, 2005)**, `arXiv:nlin/0302063` (*Phys. Rev. E* **68**, 055302) and `arXiv:nlin/0407067` (*Phys. Rev. E* **71**, 036305): two-loop double $(\varepsilon, \Delta)$ expansion near $d = 2$ ($2\Delta = d - 2$, $\zeta = \Delta/\varepsilon$), adding a local forcing coupling $u_2$ to renormalize the $d=2$ UV divergence in $\langle v' v' \rangle_{\mathrm{1PI}}$. In `arXiv:nlin/0407067`, the two-loop stability-matrix eigenvalues, trace, and determinant at the Kolmogorov fixed point are already given explicitly (Eqs. (85)–(87)), and the authors conclude directly thereafter that the two-loop fixed point stays IR-stable on the physical segment $\zeta = 1/4$, $0 < \varepsilon \le 2$, which ends at $d = 3, \varepsilon = 2$.
- **Canet (2022)**, `arXiv:2205.01427` (*J. Fluid Mech.* **950**, P1): survey of functional renormalization group (FRG) for turbulence, emphasizing the qualitative distinction between perturbative power-law UV forcing and nonperturbative large-scale forcing.

No paper solving PC-011225 in $d = 3$ (nor extending `arXiv:2610.01507` beyond 5 loops in $d \to \infty$ or $d = 3$ beyond 2 loops) was found as of December 2026.

**Crucial distinction:** `arXiv:2610.01507` works strictly in the **$d \to \infty$ limit**, NOT at $d = 3$. For $d = 3$, the single-coupling MS perturbation series is still known only to **two loops**.

---

## 2. Exact Multi-Loop Reconstructions & Scheme-Equivalence Checks ($d \to \infty$)

### 2.1 Five-loop MS-scheme reconstruction from `arXiv:2610.01507`

In the MS scheme, $\tilde{\gamma}_\nu(u)$ has no explicit $\varepsilon$ dependence and satisfies $\tilde{\gamma}_\nu(u^*(\varepsilon)) = \frac{2}{3}\varepsilon$, $\tilde{\beta}(u,\varepsilon) = -u[2\varepsilon - 3\tilde{\gamma}_\nu(u)]$, and $d\ln u^*/d\varepsilon = 2/\omega(\varepsilon)$. Integrating Eq. (1) with the known leading term $u^*(\varepsilon) = \frac{8}{3}\varepsilon + \mathcal{O}(\varepsilon^2)$ (`arXiv:0809.1289`), inverting to $\tilde{\gamma}_\nu(u)$, and integrating $\partial_u \ln Z_\nu = -\tilde{\gamma}_\nu(u)/[u(2\varepsilon - 3\tilde{\gamma}_\nu(u))]$ yields the exact five-loop MS expressions (defining $U \equiv u/4 = \tilde{h}/4$):
$$u^*(\varepsilon) = \frac{8}{3}\varepsilon - \frac{8}{9}\varepsilon^2 - \frac{4}{9}\varepsilon^3 - \frac{4}{9}\varepsilon^4 - \frac{49}{81}\varepsilon^5 + \mathcal{O}(\varepsilon^6), \tag{3}$$
$$U^*(\varepsilon) = \frac{2}{3}\varepsilon - \frac{2}{9}\varepsilon^2 - \frac{1}{9}\varepsilon^3 - \frac{1}{9}\varepsilon^4 - \frac{49}{324}\varepsilon^5 + \mathcal{O}(\varepsilon^6), \tag{4}$$
$$\tilde{\gamma}_\nu(u) = \frac{1}{4}u + \frac{1}{32}u^2 + \frac{7}{512}u^3 + \frac{17}{2048}u^4 + \frac{781}{131072}u^5 + \mathcal{O}(u^6), \tag{5}$$
$$\tilde{\gamma}_\nu(U) = U + \frac{1}{2}U^2 + \frac{7}{8}U^3 + \frac{17}{8}U^4 + \frac{781}{128}U^5 + \mathcal{O}(U^6), \tag{6}$$
and the full five-loop MS renormalization constant $Z_\nu(u,\varepsilon)$:
$$\begin{aligned}
Z_\nu(u,\varepsilon) &= 1 - \frac{u}{8\varepsilon} - \frac{u^2(\varepsilon+2)}{128\varepsilon^2} - \frac{u^3(7\varepsilon^2+9\varepsilon+10)}{3072\varepsilon^3} \\
&\quad - \frac{u^4(102\varepsilon^3+113\varepsilon^2+102\varepsilon+80)}{98304\varepsilon^4} \\
&\quad - \frac{u^5(2343\varepsilon^4+2372\varepsilon^3+1951\varepsilon^2+1442\varepsilon+880)}{3932160\varepsilon^5} + \mathcal{O}(u^6).
\end{aligned} \tag{7}$$
The $u^1, u^2, u^3$ terms match Eq. (`Znu3`) and Eq. (`gamma3`) of `arXiv:0809.1289` identically. The $u^4$ and $u^5$ terms of $\tilde{\gamma}_\nu(u)$ and $Z_\nu(u,\varepsilon)$ are exact consequences of Eq. (1) and scheme invariance (assuming the five-loop $\omega$ series of `arXiv:2610.01507` is exact). Notably, through five loops all denominators of $\tilde{\gamma}_\nu(U)$ are pure powers of $2$ ($1, 2, 8, 8, 128$), and all coefficients are strictly positive. (We also checked that $\omega_{[1/2]}$ introduces a prime factor $5$ in the denominator at 6 loops, $a_6 = 6201/320$, which arises generically from $\int \varepsilon^4 d\varepsilon = \varepsilon^5/5$ in $\ln U^*(\varepsilon)$ unless $5$ divides the $\varepsilon^4$ numerator of $2/\omega$.)

### 2.2 Exact four-loop BPHZ $\to$ MS finite renormalization and Kirienko check (`arXiv:2405.14533`)

Solving $\gamma_\nu^{\text{BPHZ}}(\mathcal{H}^*,\varepsilon) = \frac{2}{3}\varepsilon$ and $\gamma_\nu^{\theta}(\mathcal{U}^*,\varepsilon) = \frac{2}{3}\varepsilon$ from `arXiv:2405.14533` reproduces $\omega(\varepsilon) = 2\varepsilon + \frac{2}{3}\varepsilon^2 + \frac{10}{9}\varepsilon^3 + \frac{56}{27}\varepsilon^4 + \mathcal{O}(\varepsilon^5)$ identically in both schemes (all $\pi^2$, $\zeta(3)$, $\ln 2$, $\ln 3$, and dilogarithm terms cancel). Note a convention detail in the Appendix of `arXiv:2405.14533`: the printed expression $a_4 = \frac{9}{8}[1 + 5\ln 3 - \frac{8}{3}\ln 2 + 2(\ln 2)^2 + \mathrm{dilog}\frac{3}{4}]$ uses the Maple convention $\mathrm{dilog}(3/4) = \mathrm{Li}_2(1 - 3/4) = \mathrm{Li}_2(1/4)$, giving $a_4 = 6.607381082362$ (matching Kirienko's numerical $6.607378$ to $3 \times 10^{-6}$); using $\mathrm{Li}_2(3/4)$ instead yields $7.407050$ and fails to match the reported number (though $\mathrm{Li}_2$ cancels between the $\mathcal{O}(\varepsilon U^3)$ and $U^4$ terms in $\omega$ either way).

Fixing the trivial linear normalization $U_{\text{MS}} = \mathcal{H} + \mathcal{O}(\mathcal{H}^2)$, the unique finite coupling transformation $U_{\text{MS}}(\mathcal{H}, \varepsilon) = \mathcal{H}[1 + \mathcal{H}(p_{10} + p_{11}\varepsilon + p_{12}\varepsilon^2) + \mathcal{H}^2(p_{20} + p_{21}\varepsilon) + \mathcal{H}^3 p_{30}]$ satisfying $\tilde{\beta}_{\text{MS}}(U_{\text{MS}}) = (\partial_\mathcal{H} U_{\text{MS}})\beta_{\text{BPHZ}}(\mathcal{H},\varepsilon)$ identically through weight $\mathcal{H}^h \varepsilon^e$ with $h+e \le 5$ is:
$$\begin{aligned}
p_{10} &= 0, & p_{11} &= \frac{\pi^2}{4}, & p_{12} &= 0, \\
p_{20} &= -\frac{9}{8} - \frac{\pi^2}{8}, & p_{21} &= \frac{3\pi^2}{16} + \frac{3\zeta(3)}{2}, & p_{30} &= -\frac{43}{16} - \frac{7\pi^2}{32} - \frac{5\zeta(3)}{4}.
\end{aligned} \tag{8}$$
All beta-function transformation residuals with $h + e \le 5$ vanish identically, and $U_{\text{MS}}(\mathcal{H}^*(\varepsilon),\varepsilon) = U^*(\varepsilon)$ holds identically through $\mathcal{O}(\varepsilon^4)$.

---

## 3. Exact MS-Scheme and Monodromy Anatomy of $\omega_{[1/2]}(\varepsilon)$ (`arXiv:2610.01507`)

Equation (`S26`) (`eq:epsilon_intervals2`) in the Supplemental Material of `arXiv:2610.01507` integrates $d\ln\tilde{h}^*/d\varepsilon = 2/\omega_{[1/2]}(\varepsilon)$ to give (in terms of $U^* = \tilde{h}^*/4$):
$$U^*(\varepsilon) = \frac{2}{3}\varepsilon\left(1 - \frac{\varepsilon}{z_-}\right)^{\alpha_-}\left(1 - \frac{\varepsilon}{z_+}\right)^{\alpha_+}, \qquad \alpha_\pm = \frac{5}{34} \pm \frac{11}{34\sqrt{13}}. \tag{9}$$
We verified numerically that $\frac{d}{d\varepsilon}\ln U^*(\varepsilon) - \frac{2}{\omega_{[1/2]}(\varepsilon)} = 0$ to $4.07 \times 10^{-29}$ (confirming Eq. (`S26`) has no sign or algebra error).

**Proposition 1 (MS-scheme singularities forced by $\omega_{[1/2]}$).** If $\omega(\varepsilon) = \omega_{[1/2]}(\varepsilon)$ holds exactly in $d \to \infty$, then the MS anomalous dimension $\tilde{\gamma}_\nu(U)$ defined implicitly by $\tilde{\gamma}_\nu(U^*(\varepsilon)) = \frac{2}{3}\varepsilon$ satisfies:
1. **Square-root fold at $p_-$:** Since $\omega_{[1/2]}(\varepsilon)$ has a simple pole at $p_- = \frac{3}{22}(5-\sqrt{3}) \approx 0.445629435332$ with negative residue $R_p = \operatorname{Res}_{\varepsilon=p_-}\omega_{[1/2]}(\varepsilon) \approx -0.029498528652$, $U^*(\varepsilon)$ attains a strict local maximum on $(0, p_-]$ at
   $$U_p = U^*(p_-) \approx 0.224754537909, \qquad \gamma_p = \frac{2}{3}p_- \approx 0.297086290221,$$
   and obeys $U^*(\varepsilon) = U_p[1 + R_p^{-1}(\varepsilon - p_-)^2 + \mathcal{O}((\varepsilon-p_-)^3)]$. Inverting yields a **square-root branch point (fold)** in $\tilde{\gamma}_\nu(U)$:
   $$\tilde{\gamma}_\nu(U) = \gamma_p \mp C_p\sqrt{U_p - U} + \mathcal{O}(U_p - U), \qquad C_p = \frac{2}{3}\sqrt{\frac{-R_p}{U_p}} \approx 0.241520880678.$$
   (Verified numerically at $\delta\varepsilon = 10^{-14}$ to relative error $1.00 \times 10^{-13}$.)
2. **Three-sheeted multi-valuedness at $U = 0$ with irrational Puiseux exponents:** Because $\alpha_- \approx 0.057327909434 > 0$ and $\alpha_+ \approx 0.236789737625 > 0$, $U^*(\varepsilon)$ turns back from $U_p$ on $(p_-, z_-)$ and returns to $U = 0$ at $z_- \approx 0.475980769812$ with $\tilde{\gamma}_\nu(U) - \frac{2}{3}z_- \propto -U^{1/\alpha_-}$ ($1/\alpha_- \approx 17.443511$). On Branch II ($\varepsilon > z_+ \approx 1.11225452431$), $U^*(\varepsilon)$ emerges again from $U = 0$ with $\tilde{\gamma}_\nu(U) - \frac{2}{3}z_+ \propto +U^{1/\alpha_+}$ ($1/\alpha_+ \approx 4.223156$), reaching $U^*(2) \approx 1.351223$ ($\approx 6.01\,U_p$) and $\omega_{[1/2]}(2) = \frac{92}{37} \approx 2.486486$. Meanwhile $U^*(p_+) \approx 0.396624 \pm 0.072215i$ (depending on upper/lower continuation) is strictly complex.

**Proposition 2 (Exact monodromy obstruction to Branch II).** There exists **no** continuous path in $\mathbb{C} \setminus \{0, z_-, z_+\}$ along which the analytic continuation of the positive perturbative fixed point $U^*(\varepsilon) > 0$ ($\varepsilon \in (0, z_-)$) lands on the positive real Branch II $U^*(\varepsilon) > 0$ ($\varepsilon > z_+$) used in `arXiv:2610.01507`.

*Proof.* Analytic continuation from $(0, z_-)$ to $(z_+, \infty)$ in $\mathbb{C}\setminus\{0, z_-, z_+\}$ multiplies $(1 - \varepsilon/z_-)$ by $e^{i\pi(2m+1)}$ and $(1 - \varepsilon/z_+)$ by $e^{i\pi(2n+1)}$ for some integers $m, n \in \mathbb{Z}$, while $\varepsilon$ acquires $e^{2\pi i \ell}$ ($\ell \in \mathbb{Z}$), which acts trivially. Hence the continued value equals $\left|U^*_{\mathrm{II}}(\varepsilon)\right| e^{i\Phi}$ with
$$\frac{\Phi}{\pi} = (2m+1)\alpha_- + (2n+1)\alpha_+ = \frac{5(m+n+1)}{17} + \frac{11(n-m)}{17\sqrt{13}}.$$
For $U^*(\varepsilon)$ to be **real and positive**, we need $\Phi/\pi = 2k$ for some $k \in \mathbb{Z}$. Since $\sqrt{13} \notin \mathbb{Q}$, the irrational part forces $n = m$, reducing the condition to $5(2m+1) = 34k$, which is impossible because the left-hand side is odd and the right-hand side is even. (By contrast, the **negative** real branch $\Phi/\pi = 2k+1$ is reachable, e.g., at $m = n = 8$ giving $\Phi = 5\pi$.) Along the simplest upper/lower half-plane bypasses ($m=n=-1$ or $0$), $U^*(2)$ has complex phase $\mp 5\pi/17 \approx \mp 52.94^\circ$. $\square$

*(Thus, in `arXiv:2610.01507`'s own conjecture, Branch II is an algebraically distinct real sheet obtained by taking $|\cdot|$ on both factors, not an analytic continuation of the small-$\varepsilon$ branch through $\mathbb{C}\setminus\{0, z_-, z_+\}$.)*

---

## 4. Five-Loop Resummation Audit, Constructive Non-Decidability & Control Benchmarks ($d \to \infty$)

### 4.1 Opposite outcomes between $\omega$-space and $\tilde{\gamma}_\nu$-space Padé approximants

- **Direct Padé of $g(\varepsilon) = \omega(\varepsilon)/(2\varepsilon)$** (Table 1a) exhibits a real positive pole in $(0.44, 1.18)$ at every order $N \ge 3$ (and at $3.00$ for $[0/1]$), extending the $f(x)$ table of `arXiv:2610.01507`.
- **Direct Padé of $\tilde{\gamma}_\nu(U)/U$** (Table 1b) exhibits the **exact opposite** qualitative behavior: **all 14 approximants** ($1 \le L+M \le 4$, including the four multi-loop truncations $[1/0]$–$[4/0]$, together with the trivial 1-loop truncation $[0/0]$) define a strictly real, positive, monotonically increasing $\tilde{\gamma}_\nu(U)$ on $(0, U_{\mathrm{pole}})$ (with $\tilde{\gamma}_\nu \to +\infty$ as $U \to U_{\mathrm{pole}}^-$), yielding a **unique, real, positive, IR-stable fixed point $U^*(\varepsilon)$ with $\omega(\varepsilon) > 0$ for all $\varepsilon \in (0, \infty)$**, including $\varepsilon = 2$.
- **However**, look at the convergence of Table 1b: along the near-diagonal sequence $[1/1] \to [1/2] \to [2/2]$ ($N = 3, 4, 5$), $\omega(2)$ **diverges rapidly** ($21.77 \to 58.22 \to 155.43$) and the nearest complex branch point of $U^*(\varepsilon)$ (zero of $\tilde{\gamma}_\nu'(U)$ in $\mathbb{C}$) **pinches toward the real axis** near $\varepsilon \approx 0.48$ ($0.367 - 0.774i \to 0.473 - 0.440i \to 0.480 + 0.268i$).

**Table 1a.** Poles of Padé $[L/M]$ approximants to $g(\varepsilon) = \omega(\varepsilon)/(2\varepsilon)$.

| Order | $[L/M]$ | Poles in $\varepsilon$ |
|---|---|---|
| 2 | $[0/1]$ | $3.00000$ |
| 3 | $[1/1]$ | $0.60000$ |
| 3 | $[0/2]$ | $-1.92116,\; 1.17116$ |
| 4 | $[2/1]$ | $0.53571$ |
| 4 | $[1/2]$ | $0.53414,\; 22.46586$ |
| 4 | $[0/3]$ | $0.83583,\; -0.7337 \pm 1.0779i$ |
| 5 | $[3/1]$ | $0.49412$ |
| 5 | $[2/2]$ | $0.44563,\; 0.91801$ (matches `2610.01507`) |
| 5 | $[1/3]$ | $-5.68586,\; 0.49044,\; 3.60719$ |
| 5 | $[0/4]$ | $-1.07958,\; 0.70059,\; -0.0872 \pm 1.0159i$ |

**Table 1b.** Padé approximants $U\,[L/M](U)$ to MS $\tilde{\gamma}_\nu(U)$: **every entry** is real, positive, and IR-stable on all of $(0, \infty)$ (including $\varepsilon=2$).

| Order | $[L/M]$ | $U_{\mathrm{pole}}$ | $U^*(2)$ | $\omega(2)$ | Nearest complex BP of $U^*(\varepsilon)$ |
|---|---|---|---|---|---|
| 2 | $[1/0]$ | none | $0.91485$ | $5.2554$ | $-0.75000$ |
| 2 | $[0/1]$ | $2.00000$ | $0.80000$ | $6.6667$ | $\infty$ |
| 3 | $[2/0]$ | none | $0.72888$ | $6.8298$ | $-0.2676 - 0.5312i$ |
| 3 | $[1/1]$ | $0.57143$ | $0.49006$ | $21.7661$ | $0.3673 - 0.7744i$ |
| 3 | $[0/2]$ | $0.92665$ | $0.61245$ | $10.7497$ | $-0.2727 - 0.8624i$ |
| 4 | $[3/0]$ | none | $0.61970$ | $8.6459$ | $-0.52869$ |
| 4 | $[2/1]$ | $0.41176$ | $0.38765$ | $51.4393$ | $0.4645 - 0.4679i$ |
| 4 | $[1/2]$ | $0.39828$ | $0.37774$ | $58.2247$ | $0.4731 - 0.4400i$ |
| 4 | $[0/3]$ | $0.66078$ | $0.51589$ | $15.9612$ | $0.1055 - 0.6635i$ |
| 5 | $[4/0]$ | none | $0.54769$ | $10.6417$ | $-0.3951 + 0.2856i$ |
| 5 | $[3/1]$ | $0.34827$ | $0.33764$ | $98.7712$ | $0.4757 - 0.3325i$ |
| 5 | $[2/2]$ | $0.31989$ | $0.31368$ | $155.4286$ | $0.4803 + 0.2680i$ |
| 5 | $[1/3]$ | $0.33651$ | $0.32790$ | $117.6218$ | $0.4790 + 0.3061i$ |
| 5 | $[0/4]$ | $0.54161$ | $0.45725$ | $22.0742$ | $0.2389 - 0.5310i$ |

*(Note: Plain truncated MS $\tilde{\gamma}_\nu(U)$ at $L = 1, 2, 3, 4, 5$ also stays smooth and IR-stable for all $\varepsilon > 0$, giving $U^*(2) = 1.333, 0.915, 0.729, 0.620, 0.548$ and $\omega(2) = 4.000, 5.255, 6.830, 8.646, 10.642$.)*

### 4.2 Dlog-Padé, near-doublet artifact, Shafer Hermite-Padé, Borel-Leroy, and ${}_2F_1$

1. **Dlog-Padé** (parametrizing $(1 - z/z_c)^{-\eta}$):
   - For $g(\varepsilon) = \omega(\varepsilon)/(2\varepsilon)$: $[1/1], [0/2], [2/1], [1/2], [0/3]$ cluster tightly at $\varepsilon_c \approx 0.386\text{--}0.398$, $\eta \approx 0.149\text{--}0.164$ (with $[2/1], [1/2], [0/3]$ all in $0.3911\text{--}0.3917$, $\eta = 0.1550\text{--}0.1561$). **Crucial warning:** applying Dlog-Padé to the exact known series of $\omega_{[1/2]}(\varepsilon)/(2\varepsilon)$ produces this **exact same false convergence** at $N = 5, 6, 7, 8$ ($\varepsilon_c = 0.3917, 0.3920, 0.3917, 0.3874$; $\eta = 0.156, 0.157, 0.156, 0.152$) before abruptly snapping to the true poles/zeros $(0.44563, +1)$, $(0.47598, -1)$, $(0.91801, +1)$, $(1.11225, -1)$ at $N = 9$ ($[3/4]$). Hence $\varepsilon_c \approx 0.391$ is consistent with a near-doublet pole-zero pair (like $p_-, z_-$) and **cannot** be taken as evidence of a branch cut at $\varepsilon = 0.391$.
   - For $\tilde{\gamma}_\nu'(U)$ (which removes any constant $\gamma_c$, separating $\gamma_\nu \sim (1-U/U_c)^{-\alpha}$ with $\eta = 1+\alpha > 1$, log divergence $\eta = 1$, and finite fold $\gamma_c - C(1-U/U_c)^\theta$ with $\eta = 1-\theta \in (0,1)$): $[1/1], [0/2], [2/1], [0/3]$ give $U_c = 0.2224\text{--}0.2284$ and $\eta = 0.205\text{--}0.222$ (while $[1/2]$ splits into $U_c = 0.2061, 0.3017$).
   - For $U^*(\varepsilon)/(\frac{2}{3}\varepsilon)$: $[1/2]$ recovers the exact $z_- = 0.47598$ ($\alpha_- = 0.0573$) and $z_+ = 1.11225$ ($\alpha_+ = 0.2368$) of `arXiv:2610.01507` because $d\ln U^*/d\varepsilon = 2/\omega - 1/\varepsilon$ is rational for $\omega_{[1/2]}$.
2. **Quadratic Hermite-Padé (Shafer) approximants** $P(U) + Q(U)F(U) + R(U)F(U)^2 = \mathcal{O}(U^5)$ for $F(U) = \tilde{\gamma}_\nu(U)/U$ (all 5 degree splits):

   | $(d_P, d_Q, d_R)$ | $U_c$ | $\varepsilon_c$ | Predicted $a_6$ | Predicted $f_4$ | Predicted $f_5$ |
   |---|---|---|---|---|---|
   | $(1,1,1)$ | $0.22509$ | $0.44296$ | $19.2989$ | $1071.33$ | $6887.80$ |
   | $(0,2,1)$ | $0.22576$ | $0.44534$ | $19.2794$ | $1068.20$ | $6841.53$ |
   | $(2,0,1)$ | $0.22530$ | $0.44370$ | $19.2927$ | $1070.33$ | $6873.00$ |
   | $(1,0,2)$ | $0.22522$ | $0.44341$ | $19.2951$ | $1070.72$ | $6878.86$ |
   | $(0,1,2)$ | $0.22554$ | $0.44454$ | $19.2853$ | $1069.15$ | $6856.00$ |

   For comparison at 6 and 7 loops ($\omega = 2\varepsilon + \frac{2}{3}\varepsilon^2 \sum f_n (\varepsilon/3)^n$):
   - `arXiv:2610.01507` ($[1/2]$ / A143647): $a_6 = 19.378125$, **$f_4 = 1084$**, **$f_5 = 7100$**.
   - Padé $[0/3]$ of $f(x)$: **$f_4 = 1009$**, **$f_5 = 5975$**.
   - Padé $[2/1]$ of $f(x)$: **$f_4 = 7225/7 \approx 1032.14$**, **$f_5 = 614125/98 \approx 6266.58$**.
   *(A future 6-loop calculation of $f_4$ therefore cleanly separates A143647 ($1084$), Shafer ($\approx 1070$), $[2/1]$ ($1032$), and $[0/3]$ ($1009$)!)*
3. **Padé-Borel-Leroy** ($b \in \{0, 0.5, 1, 2, 3\}$): every $[3/1]$ and $[1/3]$ approximant for $g(\varepsilon)$, $\tilde{\gamma}_\nu(U)/U$, and $U^*(\varepsilon)/(\frac{2}{3}\varepsilon)$ has a positive real Borel pole (e.g. for $b=0$: $t_p \approx 1.60\text{--}1.98$ for $g$, $1.28\text{--}1.39$ for $\tilde{\gamma}_\nu/U$, $2.94\text{--}2.97$ for $U^*$). Note carefully that **even a convergent geometric series** $(1 - z/r)^{-1}$ yields a positive real pole at $t_p = 3r$ in its $[2/1]$ Borel-Padé transform (since $B[1/(1-z/r)] = e^{t/r}$), so these positive poles do **not** by themselves prove non-Borel-summability or instanton/renormalon growth; indeed, the ratios $f_n/f_{n-1} = (5.00, 5.60, 6.07)$ and $a_{n+1}/a_n = (0.50, 1.75, 2.43, 2.87)$ have strictly *decreasing* increments, characteristic of a finite radius of convergence rather than factorial $n!$ growth.
4. **Hypergeometric ${}_2F_1$ matches to $f(x) = 1 + 5x + 28x^2 + 170x^3$ (Taylor-verified):**
   - ${}_2F_1(\frac{11}{3}, 1; \frac{22}{3}; 10x)$: finite cusp at $\varepsilon_c = 3/10 = 0.30000$ ($c-a-1 = 8/3 > 0$), complex beyond $0.3$.
   - ${}_2F_1(a, b; 1; \frac{1039}{140}x)$ with $a, b = \frac{1397 \mp 3i\sqrt{106399}}{2078} \approx 0.67228 \mp 0.47092i$: singularity at $\varepsilon_c = 420/1039 \approx 0.40423$ (also singular well below $\varepsilon = 2$, NOT smooth on $(0,2]$). Scanning $c = 1, 2, 3, 4, 10$ likewise gives $\varepsilon_c = 0.40423, 0.38321, 0.36427, 0.34711, 0.27062$ — every tested ${}_2F_1(a,b;c;zx)$ match has its singularity in $(0, 0.41)$.

### 4.3 Constructive 5-loop non-decidability & synthetic control benchmarks

**Proposition 3 (5-loop non-decidability across all four qualitative regimes).** The one-parameter family
$$\tilde{\gamma}_\nu(U) = A\!\left[1 - \left(1 - \frac{U}{U_c}\right)^{\theta}\right] + B U + D U^2 + E U^3, \qquad U_c = \frac{4 - \theta}{5(781/272)},$$
(with $\theta = 0$ denoting the logarithmic limit $-A\ln(1 - U/U_c) + BU + DU^2 + EU^3$) matches **all five exact MS loop coefficients** $(1, \frac{1}{2}, \frac{7}{8}, \frac{17}{8}, \frac{781}{128})$ to $< 10^{-49}$ for every $\theta < 4$ and realizes:

| $\theta$ | $U_c$ | $\inf_{(0,U_c)} \tilde{\gamma}_\nu'$ *(grid min at $U_c/400$)* | Qualitative regime on $\varepsilon \in (0, 2]$ | Key value |
|---|---|---|---|---|
| $-1.00$ | $0.34827$ | $1.000$ *(+1.001)* | **Case I:** smooth, real, $\omega > 0$ on $(0,\infty)$ | $\omega(2) = 98.77$ |
| $-0.50$ | $0.31344$ | $1.000$ *(+1.001)* | **Case I:** smooth, real, $\omega > 0$ on $(0,\infty)$ | $\omega(2) = 363.30$ |
| $-0.25$ | $0.29603$ | $1.000$ *(+1.001)* | **Case I:** smooth, real, $\omega > 0$ on $(0,\infty)$ | $\omega(2) = 2466.70$ |
| $-0.10$ | $0.28558$ | $1.000$ *(+1.001)* | **Case I:** smooth, real, $\omega > 0$ on $(0,\infty)$ | $\omega(2) = 66319.32$ |
| $0.00$ | $0.27862$ | $1.000$ *(+1.001)* | **Case II (log):** smooth, real, $\omega > 0$ on $(0,\infty)$ | $\omega(2) = 2.73\times 10^8$ |
| $+0.20$ | $0.26469$ | $1.000$ *(+1.001)* | **Case III (fold):** $\omega \to +\infty$ at $\varepsilon_c < 2$ | $\varepsilon_c = 0.7868$ |
| $+0.50$ | $0.24379$ | $1.000$ *(+1.001)* | **Case III (fold):** $\omega \to +\infty$ at $\varepsilon_c < 2$ | $\varepsilon_c = 0.5194$ |
| $+0.75$ | $0.22638$ | $1.000$ *(+1.001)* | **Case III (fold):** $\omega \to +\infty$ at $\varepsilon_c < 2$ | $\varepsilon_c = 0.4379$ |
| $+0.90$ | $0.21593$ | $1.000$ *(+1.001)* | **Case III (fold):** $\omega \to +\infty$ at $\varepsilon_c < 2$ | $\varepsilon_c = 0.4029$ |
| $+1.50$ | $0.17414$ | $1.000$ *(+1.000)* | **Case III (sing.):** finite $\tilde{\gamma}_\nu'(U_c)$ cusp | $\varepsilon_c = 0.2987$ |

*(Note: $\tilde{\gamma}_\nu'(0) = 1.000$ is the exact infimum on $[0, U_c)$ for all ten entries; the grid check samples $U = j U_c / 400$ for $j = 1, \dots, 399$, giving $+1.001$ at $j = 1$.)*

Additionally, the **Case IV** polynomial $\tilde{\gamma}_\nu(U) = U + \frac{1}{2}U^2 + \frac{7}{8}U^3 + \frac{17}{8}U^4 + \frac{781}{128}U^5 - 250 U^6$ matches all five exact loops and exhibits a **saddle-node annihilation** ($\tilde{\gamma}_\nu'(U_m) = 0$, $\omega \to 0^+$) at $U_m = 0.25797$, $\varepsilon_{\mathrm{SN}} = 0.37345$, beyond which $U^*(\varepsilon)$ becomes complex.

**Critical false-positive control benchmark (Table 2).** Before interpreting the agreement of Dlog-Padé $[2/1]$ ($\eta \approx 0.205$) and all five Shafer approximants ($\varepsilon_c \approx 0.443\text{--}0.445$) as proof of a finite fold obstruction (Case III), we ran the *exact same* $N=5$ diagnostics on synthetic ground-truth models:

| Model ($N = 5$ exact Taylor terms) | True regime | Dlog-Padé $[2/1]$ of $\gamma_\nu'$ | Shafer $[1,1,1]$ | Shafer $[0,2,1]$ |
|---|---|---|---|---|
| **Actual $d\to\infty$ 5-loop MS** | **unknown** | $(0.2224,\; \eta = 0.205)$ | BP: $0.2251$ ($\varepsilon_c=0.4430$) | BP: $0.2258$ ($\varepsilon_c=0.4453$) |
| $U(1-4U)^{-1/2}$ | Smooth all $\varepsilon > 0$ ($\eta = 1.5$) | $(0.2391,\; \eta = 1.203)$ | BP/P: $0.2500$ | BP/P: $0.2500$ |
| **$U(1-4.5U)^{-0.1}$** | **Smooth all $\varepsilon > 0$ ($\eta = 1.1$)** | **$(0.1857,\; \eta = 0.217)$** | P: $0.1010$ | **BP: $0.1986$ ($\varepsilon_c=0.3998$)** |
| **$U(1-5U)^{-0.05}$** | **Smooth all $\varepsilon > 0$ ($\eta = 1.05$)** | **$(0.1636,\; \eta = 0.105)$** | P: $0.0519$ | **BP: $0.1772$ ($\varepsilon_c=0.3062$)** |
| $-\frac{1}{4}\ln(1-4U)$ | Smooth all $\varepsilon > 0$ ($\eta = 1.0$) | $(0.2500,\; \eta = 1.000)$ | P: $0.2308$ | P: $0.2333$ |
| $\frac{1}{2}(1 - \sqrt{1-4U})$ | Fold $\varepsilon_c = 0.75$ ($\eta = 0.5$) | $(0.2500,\; \eta = 0.500)$ | singular | singular |
| $0.28[1 - (1-4.5U)^{0.8}]$ | Fold $\varepsilon_c = 0.42$ ($\eta = 0.2$) | $(0.2222,\; \eta = 0.200)$ | BP: $0.2291$ ($\varepsilon_c=0.4530$) | BP: $0.2281$ ($\varepsilon_c=0.4491$) |

**Brutally honest takeaway:** The actual 5-loop $d \to \infty$ data strongly *resemble* a weak finite fold/branch-point singularity near $U_c \approx 0.225$, $\varepsilon_c \approx 0.44\text{--}0.48$, **but** at $N = 5$ loops a sufficiently weak divergent power law $U(1 - cU)^{-\alpha}$ ($\alpha \lesssim 0.1$, completely smooth on all $\varepsilon \in (0, \infty)$!) **also fools** Dlog-Padé $[2/1]$ and Shafer $[0,2,1]$ (though notably Shafer $[1,1,1]$ flagged a pole for both weak-power-law controls, whereas it returned a branch point for the actual 5-loop data). In addition, $\omega(2)$ explodes in every smooth model compatible with the 5-loop series ($\omega(2) \sim 10^2\text{--}10^8$ in Table 1b and Proposition 3), reflecting severe tension with smooth weak-coupling continuation — without constituting a proof of non-existence.

---

## 5. Finite-$d$ and $d = 3$ Stability Results

### 5.1 Exact two-loop $b_i(d)$, $\lambda(d)$, $d \to 2^+$ residue, and analytical $1/d$ expansion (`arXiv:nlin/0207007`)

Using the exact $d$-dimensional two-loop integrands $\psi_0, \dots, \psi_4(z, x; d)$ in the Appendix of `arXiv:nlin/0207007` (where $\omega(\varepsilon, d) = 2\varepsilon[1 - \lambda(d)\varepsilon] + \mathcal{O}(\varepsilon^3)$ and $\lambda(d) = \frac{2}{3}b(d)\left[\frac{8(d+2)}{d-1}\right]^2$), we note and fix a minor printed typo in $\psi_0$: the coefficient group `(x^{12} + x^6)` must be `(x^{12} + x^8)` to preserve exact $x \leftrightarrow 1/x$ symmetry ($N_0(z, 1/x) = x^{-20} N_0(z, x)$ holds identically after this fix). We also verify the exact double-pole identity $a_1(d) + a_2(d) + a_3(d) = \frac{(d-1)^2}{64(d+2)^2}$ symbolically for all $d$ (in [derive_lambda_invd.py](derive_lambda_invd.py)) and numerically to machine precision ($\le 1.4 \times 10^{-16}$) for every $d$ tested, and obtain the exact analytical $x \to \infty$ limits:
$$\lim_{x\to\infty} x^2[\psi_i(z,x)+\psi_i(-z,x)] = \begin{cases} 4(d-2)(d+1)(d+6z^2-3), & i=1,\\ 8(d^2-d+1)(d+6z^2-3), & i=2,\\ 4d(d-1)(d+6z^2-3), & i=3.\end{cases}$$

**Table 3.** High-precision two-loop coefficients $10^3 b(d)$ and $\lambda(d)$ using cancellation-free boundary-layer coordinates ($x = 1+r$, $z = 1-v$ with $t^4$ endpoint mapping at $v=0$, $n_{\mathrm{GL}}=48$, $s_{\max}=90$) for $d < 4.5$ and Gauss–Legendre quadrature ($n_y = n_z = 240$) for $d \ge 4.5$.

| $d$ | $10^3 b_0$ | $10^3 b_1$ | $10^3 b_2$ | $10^3 b_3$ | $10^3 b_4$ | $10^3 b$ | $\lambda(d)$ | $-1/\lambda(d)$ |
|---|---|---|---|---|---|---|---|---|
| $2.30$ | $-0.2735$ | $+0.1401$ | $+0.4696$ | $-0.1540$ | $-5.9605$ | $-5.7782961$ | $-2.69735875$ | $0.3707$ |
| $2.50$ | $-0.6121$ | $+0.1280$ | $+0.7178$ | $-0.1063$ | $-4.8203$ | $-4.6928995$ | $-1.80207340$ | $0.5549$ |
| **$3.00$** | **$-1.3349$** | **$+0.1575$** | **$+1.2193$** | **$+0.0057$** | **$-4.1707$** | **$-4.1231413$** | **$-1.09950435$** | **$0.9095$** |
| $4.00$ | $-2.3518$ | $+0.2670$ | $+1.9196$ | $+0.1741$ | $-4.1398$ | $-4.1308229$ | $-0.70499377$ | $1.4185$ |
| $5.00$ | $-3.0083$ | $+0.3484$ | $+2.3866$ | $+0.2770$ | $-4.2917$ | $-4.2879758$ | $-0.56029550$ | $1.7848$ |
| $10.0$ | $-4.3922$ | $+0.4269$ | $+3.3677$ | $+0.3932$ | $-4.8661$ | $-5.0704662$ | $-0.38460425$ | $2.6001$ |
| $20.0$ | $-5.1128$ | $+0.3242$ | $+3.7692$ | $+0.3116$ | $-5.2996$ | $-6.0073574$ | $-0.34364525$ | $2.9100$ |
| $50.0$ | $-5.5567$ | $+0.1659$ | $+3.9013$ | $+0.1633$ | $-5.6181$ | $-6.9444144$ | $-0.33368668$ | $2.9968$ |
| $100.0$ | $-5.7072$ | $+0.0900$ | $+3.9142$ | $+0.0893$ | $-5.7356$ | $-7.3494609$ | $-0.33286961$ | $3.0042$ |
| $1000.0$ | $-5.8441$ | $+0.0097$ | $+3.9081$ | $+0.0097$ | $-5.8467$ | $-7.7633516$ | $-0.33322873$ | $3.0009$ |
| $\infty$ | $-3/512$ | $0$ | $+1/256$ | $0$ | $-3/512$ | $-1/128$ | $-1/3$ | $3.0000$ |

- **Boundary-layer quadrature convergence:**
  - $d = 3.00$ at $(n_{\mathrm{GL}}, s_{\max}) = (24, 50),\; (36, 70),\; (48, 90),\; (64, 100)$: $\lambda(3) = -1.0995043468$ identically at all four resolutions (10+ converged digits, refining `arXiv:nlin/0207007`'s reported $-1.101$ and $10^3 b = -4.13$ by $0.14\%$).
  - $d = 2.50$: $\lambda(2.5) = -1.8020734047,\; -1.8020734048,\; -1.8020734048,\; -1.8020734048$ (10+ converged digits; note `arXiv:nlin/0207007` Table 2 prints $-2.296$, a $\sim 27\%$ discrepancy).
  - $d = 2.30$: $\lambda(2.3) = -2.6973577714,\; -2.6973587484,\; -2.6973587508,\; -2.6973587508$ (10+ converged digits; $10^3 b_4 = -5.9604697397,\; -5.9604718326,\; -5.9604718378,\; -5.9604718378$, confirming the steep $d \to 2^+$ boundary layer in $\psi_4$).
- **Exact $d \to 2^+$ residue (derived analytically from $\psi_4$):** setting $x = 1 + u$, $z = 1 - wu^2$ gives $\operatorname{Res}_{d=2} b_4(d) = -\frac{1}{1024}$ and $\operatorname{Res}_{d=2} \lambda(d) = -\frac{2}{3}$ (matching Table 2 of `arXiv:nlin/0207007`, $\lambda = -\frac{1}{3\delta} + \mathcal{O}(1)$ with $2\delta = d-2$).
- **Exact analytical $1/d$ expansion** (reproduced in [derive_lambda_invd.py](derive_lambda_invd.py) by expanding in $z^{2m}$ and integrating Gaussian moments $\langle z^{2m}\rangle_{d+2}$ term by term):
  $$\begin{aligned}
  b_0(d) &= -\frac{3}{512} + \frac{47}{3072 d} - \frac{139}{15360 d^2} + \frac{1733}{43008 d^3} + \mathcal{O}(d^{-4}), \\
  b_1(d) &= \frac{5}{512 d} - \frac{245}{3072 d^2} + \frac{5027}{15360 d^3} + \mathcal{O}(d^{-4}), \\
  b_2(d) &= \frac{1}{256} + \frac{1}{512 d} - \frac{63}{512 d^2} + \frac{2149}{3072 d^3} + \mathcal{O}(d^{-4}), \\
  b_3(d) &= \frac{5}{512 d} - \frac{269}{3072 d^2} + \frac{6107}{15360 d^3} + \mathcal{O}(d^{-4}), \\
  b_4(d) &= -\frac{3}{512} + \frac{13}{1024 d} - \frac{101}{3072 d^2} + \frac{657}{10240 d^3} + \mathcal{O}(d^{-4}), \\
  b(d) &= -\frac{1}{128} + \frac{19}{384 d} - \frac{319}{960 d^2} + \frac{5137}{3360 d^3} + \mathcal{O}(d^{-4}),
  \end{aligned} \tag{10}$$
  $$\lambda(d) = -\frac{1}{3} + \frac{1}{9 d} - \frac{293}{45 d^2} + \frac{1207}{315 d^3} + \mathcal{O}(d^{-4}). \tag{11}$$
  *(Two key physical facts follow immediately: (1) $b_0(\infty) = b_4(\infty) = -3/512 \neq 0$, confirming directly that both the vertex-subdiagram sum $\Gamma_0$ ($b_0$) and the crossed diagram $\Gamma_4$ ($b_4$) survive at $d \to \infty$ so DIA is not exact there; (2) $\lambda(d)$ is **non-monotonic** in $d$, rising from $-1/3$ to $\approx -0.33287$ near $d \approx 100$ before dropping to $-1.09950$ at $d = 3$, and the $\mathcal{O}(d^{-2})$ term $-293/(45\cdot 9) \approx -0.723$ already exceeds $2\times|\lambda(\infty)|$ at $d = 3$. At $d = 3$, the truncated $\mathcal{O}(d^{-3})$ series gives $-0.8778$ (error $+0.222$), and both raw $[1/2]$ Padé ($+0.3021$, spurious pole at $d = 4.284$) and $d=2$-pole-subtracted $[1/2]$ Padé ($-0.7312$) fail badly. Even the $d \to \infty$ expansion cannot be quantitatively extrapolated to $d = 3$ without treating the $d = 2$ physics directly.)*

At $d = 3$, the exact two-loop expansion is $\omega(\varepsilon, 3) = 2\varepsilon + 2.19900869\,\varepsilon^2 + \mathcal{O}(\varepsilon^3)$, whose two-loop coefficient is $3.2985\times$ larger than in $d \to \infty$. Consequently, the naive two-loop $[0/1]$ Padé pole $-1/\lambda(d)$ drops from $3.000$ ($d = \infty$) to $0.9095$ ($d = 3$). (Purely heuristically, rescaling the $d\to\infty$ candidate scale $\varepsilon_c \approx 0.45\text{--}0.50$ by $\lambda(\infty)/\lambda(3)$ would give $\approx 0.14\text{--}0.15$ at $d = 3$, though this cannot be trusted without higher loops and proper $d = 2$ renormalization.)

### 5.2 Two-loop $(\varepsilon, \Delta)$ stability audit: node-to-focus transition and Hopf crossing (`arXiv:nlin/0407067`)

**Prior result in `arXiv:nlin/0407067`.** When the $d = 2$ UV divergence in $\langle v' v' \rangle_{\mathrm{1PI}}$ is renormalized by introducing the local forcing coupling $u_2$, Adzhemyan et al. (`arXiv:nlin/0407067`) **already derive and give explicitly** the two-loop stability-matrix eigenvalues $\omega_\pm$ (Eq. (85)) and the trace and determinant formulas (Eqs. (86) and (87)) at the Kolmogorov fixed point (with $2\Delta = d - 2 = 2\zeta\varepsilon$ and $R = -0.168$). Rewritten in terms of $(\varepsilon, \Delta)$ via $\Delta = \zeta\varepsilon$, Eqs. (86) and (87) of `arXiv:nlin/0407067` read:
$$\operatorname{Tr}\omega = \frac{2}{3}(3\Delta + 4\varepsilon) - \frac{4}{9}\!\left[3\Delta\varepsilon + (3 + 2R)\varepsilon^2\right], \qquad \det\omega = (3\Delta + 2\varepsilon)\!\left[\frac{4}{3}\varepsilon - \frac{4}{9}(2R+1)\varepsilon^2\right]. \tag{12}$$
Immediately after Eqs. (86) and (87), `arXiv:nlin/0407067` already characterizes the one-loop stability sectors in $\zeta$ (IR-stable for $\zeta > -2/3$, real positive node for $-2/3 < \zeta < \frac{2(1-\sqrt{3})}{3} \approx -0.488$ and for $\zeta > \frac{2(1+\sqrt{3})}{3} \approx 1.821$, and IR-attractive focus in between, including on the ray $\zeta = 1/4$) and **already concludes** that, after accounting for the two-loop corrections in Eqs. (85)–(87), the physical segment of the ray $\zeta = 1/4$, $0 < \varepsilon \le 2$—which ends at $d = 3, \varepsilon = 2$—remains inside the region of IR stability.

**What we add to `arXiv:nlin/0407067`.** Building on Eqs. (86)–(87), we add three checks and quantitative refinements:

1. **Independent symbolic verification from $Z_\nu, Z_{D_2}$ and intermediate typo audit:** Re-deriving $\gamma_\nu, \gamma_{D_2}$, and $\omega_{ij}$ symbolically directly from the $\overline{\mathrm{MS}}$ renormalization constants $Z_\nu$ and $Z_{D_2}$ in Eqs. (63)–(64) of `arXiv:nlin/0407067` confirms exact $1/\varepsilon$ pole cancellation and reproduces Eqs. (86)–(87) (our Eq. (12)) with zero residual identically. This check also flags three minor printed typos in intermediate equations of `arXiv:nlin/0407067` (which do not affect Eqs. (86)–(87) themselves): Eq. (82) omits $-2u_2^2$ (`exact - printed = -2u_2^2`), Eq. (83) prints $-6u_1^2$ where the exact derivative of Eq. (64) gives $-6u_2^2$ (`exact - printed = +6(u_1 - u_2)(u_1 + u_2)`), and the NP-scheme Eqs. (88)–(89) print $-4(2R+1)$ where $-2(2R+1)$ matches Eqs. (86)–(87) identically (independent of $c$).
2. **Fixed-$d$ vs fixed-$\zeta$ eigenvalue structure (node-to-focus transition on $(0, 2]$):** Evaluating Eqs. (86)–(87) along **fixed $d = 3$ ($\Delta = 1/2$, $R = -0.168$)** gives
   $$\operatorname{Tr}\omega = 1 + 2\varepsilon - \frac{148}{125}\varepsilon^2, \qquad \det\omega = 2\varepsilon + \frac{278}{125}\varepsilon^2 - \frac{664}{1125}\varepsilon^3,$$
   with discriminant
   $$\mathcal{D}(\varepsilon) \equiv (\operatorname{Tr}\omega)^2 - 4\det\omega = 1 - 4\varepsilon - \frac{908}{125}\varepsilon^2 - \frac{2672}{1125}\varepsilon^3 + \frac{21904}{15625}\varepsilon^4.$$
   On the entire interval $\varepsilon \in (0, 2]$, both $\operatorname{Tr}\omega > 0$ and $\det\omega > 0$, so the fixed point is **IR-attractive throughout $(0, 2]$**, **but it is not a focus throughout $(0, 2]$**:
   - For $0 < \varepsilon < \varepsilon_{\mathrm{nf}} \approx 0.184709$, $\mathcal{D}(\varepsilon) > 0$, giving **two distinct real positive eigenvalues** (an **IR-attractive node**). As $\varepsilon \to 0^+$ at fixed $\Delta > 0$, the eigenvalues separate into the local-forcing exponent $\omega_+(\varepsilon) = 2\Delta + \mathcal{O}(\varepsilon)$ ($= 1 + \mathcal{O}(\varepsilon)$ at $d = 3$) and the nonlocal Kolmogorov exponent $\omega_-(\varepsilon) = 2\varepsilon[1 + (\frac{1}{3\Delta} + \frac{1-2R}{3})\varepsilon] + \mathcal{O}(\varepsilon^3)$ (reproducing the exact $d \to 2^+$ residue $\operatorname{Res}_{d=2}\lambda(d) = -2/3$ from Section 5.1). At one loop, fixed $\Delta = 1/2$ crosses `arXiv:nlin/0407067`'s borderline $\zeta = \frac{2(1+\sqrt{3})}{3}$ at $\varepsilon_{\mathrm{nf}}^{(1\text{-loop})} = \frac{3(\sqrt{3}-1)}{8} \approx 0.274519$; the two-loop corrections in Eqs. (86)–(87) shift this node-to-focus transition downward to $\varepsilon_{\mathrm{nf}} \approx 0.184709$, where the two real eigenvalues coalesce at the degenerate node $\omega_+ = \omega_- \approx 0.664511$.
   - Only for $\varepsilon_{\mathrm{nf}} < \varepsilon < \varepsilon_{\mathrm{Hopf}} \approx 2.0928$ (in particular on $(0.184709, 2]$) do we have $\mathcal{D}(\varepsilon) < 0$ with $\operatorname{Tr}\omega > 0$, giving a **complex-conjugate pair** with positive real part (an **IR-attractive focus**), reaching $\omega_\pm \approx +0.1320 \pm 2.8560i$ at $\varepsilon = 2$. (For comparison, evaluating the $\mathcal{O}(\varepsilon^2)$-truncated eigenvalue expansion Eq. (85) of `arXiv:nlin/0407067` at $d=3, \varepsilon=2$ gives the identical $\operatorname{Re}\omega_\pm = \frac{1}{2}\operatorname{Tr}\omega = +0.1320$, with $\operatorname{Im}\omega_\pm = \pm 5.1084$ differing at $\mathcal{O}(\varepsilon^3)$; at fixed $\Delta = 1/2$, Eq. (85) has a square-root divergence at the one-loop boundary $\varepsilon_{\mathrm{nf}}^{(1\text{-loop})} \approx 0.2745$, whereas the quadratic roots of Eqs. (86)–(87) remain finite and continuous through $\varepsilon_{\mathrm{nf}} \approx 0.184709$.)
   - By contrast, along `arXiv:nlin/0407067`'s **fixed ray $\zeta = \Delta/\varepsilon = 1/4$** ($d(\varepsilon) = 2 + \varepsilon/2$, ending at $d = 3, \varepsilon = 2$), $\mathcal{D}(\varepsilon; \zeta=1/4) = \frac{\varepsilon^2}{562500}(1295044\varepsilon^2 - 3579500\varepsilon - 2609375) < 0$ for all $0 < \varepsilon < 3.3631$, so along that ray the fixed point *is* an IR-attractive focus across the entire segment $0 < \varepsilon \le 2$.
3. **Quantitative stability boundaries ($\varepsilon_{\mathrm{nf}}$, $\varepsilon_{\mathrm{Hopf}}$, $\varepsilon_{\mathrm{SN}}$), $d$- and $R$-sensitivity, and truncation-fragility diagnostic:** Crucially, **unlike the single-coupling $\omega(\varepsilon)$**, both $\operatorname{Tr}\omega$ and $\det\omega$ in Eq. (12) receive **negative** two-loop corrections, placing a Hopf crossing ($\operatorname{Tr}\omega = 0$) just above $\varepsilon = 2$:

| $d$ | $\Delta$ | $\varepsilon_{\mathrm{nf}}$ ($\mathcal{D}=0$, node$\to$focus) | $\varepsilon_{\mathrm{Hopf}}$ ($\operatorname{Tr}\omega = 0$) | $\varepsilon_{\mathrm{SN}}$ ($\det\omega = 0$) | $\omega_\pm$ at $\varepsilon = 2$ |
|---|---|---|---|---|---|
| $2.001$ | $0.0005$ | $0.000274$ | $2.2521$ | $4.5181$ | $+0.2985 \pm 2.4203i$ |
| $2.500$ | $0.25$ | $0.108610$ | $2.1657$ | $4.5181$ | $+0.2153 \pm 2.6482i$ |
| **$3.000$** | **$0.50$** | **$0.184709$** | **$2.0928$** | **$4.5181$** | **$+0.1320 \pm 2.8560i$** |
| $3.500$ | $0.75$ | $0.244080$ | $2.0313$ | $4.5181$ | $+0.0487 \pm 3.0474i$ |
| $4.000$ | $1.00$ | $0.292958$ | $1.9795$ | $4.5181$ | $-0.0347 \pm 3.2253i$ |

*(At fixed $d = 3, R = -0.168$: $\varepsilon_{\mathrm{Hopf}} = \frac{125 + 5\sqrt{1365}}{148} \approx 2.0928$ with $\omega_\pm \approx \pm 2.9182i$—only $+4.6\%$ above $\varepsilon = 2$—followed by an unstable-focus-to-unstable-node transition at $\varepsilon_{\mathrm{fn}} \approx 3.4299$ and $\det\omega = 0$ at $\varepsilon_{\mathrm{SN}} = \frac{375}{83} \approx 4.5181$. Along the fixed ray $\zeta = 1/4$: $\varepsilon_{\mathrm{Hopf}} = \frac{2375}{1138} \approx 2.0870$, $+4.3\%$ above $\varepsilon = 2$, and $\varepsilon_{\mathrm{fn}} \approx 3.3631$. At $\varepsilon = 2, R = -0.168$, $\operatorname{Tr}\omega$ turns negative for $d > \frac{474}{125} = 3.792$. Sensitivity to $R$ at fixed $d = 3$: $(\varepsilon_{\mathrm{nf}},\, \varepsilon_{\mathrm{Hopf}}) = (0.1782,\, 2.6712)$, $(0.1820,\, 2.2852)$, $(0.1847,\, 2.0928)$, $(0.1862,\, 2.0074)$, $(0.1884,\, 1.8956)$, $(0.1933,\, 1.7104)$, $(0.2016,\, 1.5000)$ for $R = -0.5, -0.3, -0.168, -0.1, 0, +0.2, +0.5$, crossing $\varepsilon_{\mathrm{Hopf}} = 2$ at $R = -\frac{3}{32} = -0.09375$.)*

Thus, while Eqs. (86)–(87) of `arXiv:nlin/0407067` remain IR-attractive across all of $(0, 2]$ at fixed $d = 3$ and $R = -0.168$ (as a real node on $(0, 0.184709)$ and a complex focus on $(0.184709, 2]$), the stability margin at $\varepsilon = 2$ ($\operatorname{Re}\omega_\pm = +0.1320 > 0$) is small, with the Hopf crossing at $\varepsilon_{\mathrm{Hopf}} = 2.0928$ lying only $+4.6\%$ above $\varepsilon = 2$. Moreover, this is a two-loop double expansion formally justified for $\varepsilon, \Delta \ll 1$: at $\varepsilon = 2, \Delta = 1/2$, the two-loop term $-\frac{4}{9}[3\Delta\varepsilon + (3+2R)\varepsilon^2] = -6.0693$ nearly cancels the one-loop term $\frac{2}{3}(3\Delta + 4\varepsilon) = +6.3333$ in $\operatorname{Tr}\omega$ (net $+0.2640$; regrouped by powers of $\varepsilon$ at fixed $\Delta = 1/2$, the $\varepsilon^0+\varepsilon^1$ terms sum to $+5.000$ and the $\varepsilon^2$ term is $-4.736$), so the two-loop formulas cannot be claimed as a proof of either stability or instability at $\varepsilon = 2$.

---

## 6. Weakest Step & What Remains Open

1. **Weakest step:** Every continuation result at $d \to \infty$ relies on only **five** perturbative coefficients of $\omega(\varepsilon)$ (taken from `arXiv:2610.01507` without independently recomputing the 557,346 five-loop hyperlogarithm integrals) and on finite-order resummation assumptions; our own synthetic control benchmark (Table 2) explicitly proves that a smooth weak power-law $\tilde{\gamma}_\nu(U) = U(1 - 4.5U)^{-0.1}$ mimics a finite fold obstruction at $N = 5$ in Dlog-Padé $[2/1]$ and Shafer $[0,2,1]$. At $d = 3$, only **two-loop** coefficients exist.
2. **What remains open:**
   - Whether the actual $d \to \infty$ theory has a finite obstruction near $\varepsilon \approx 0.45$ (and whether it is a fold, cusp, or saddle-node) versus a smooth fixed point with rapidly growing $\omega(2)$ — resolving A143647 ($f_4 = 1084$) vs Shafer ($\approx 1070$) vs Padé $[0/3]$ ($1009$) vs smooth alternatives requires the **six-loop** $d \to \infty$ coefficient (or a nonperturbative large-$d$ formulation directly at $\varepsilon = 2$).
   - Whether the $d = 3$ fixed point stays real and IR-stable on $(0, 2]$ — this requires at least 3- to 5-loop calculations directly at $d = 3$ (and/or in the two-coupling $(\varepsilon, \Delta)$ scheme of `arXiv:nlin/0407067`), or rigorous nonperturbative / FRG bounds controlling truncation errors across $\varepsilon \in (0, 2]$.
