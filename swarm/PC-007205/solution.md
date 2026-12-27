# PC-007205: Does a Relativistic Hadron Have a Packet-Independent Three-Dimensional Pressure Profile?

## 1. Executive Summary and Direct Answer

**Verdict: No.** For a light relativistic hadron whose reduced Compton wavelength $\bar\lambda_C = 1/m$ is not much smaller than its mechanical/slope radius $R_D = \sqrt{6 D'(0)/D(0)}$ (including both the pion, $m_\pi R_D \approx 0.40\text{--}0.61$, and the proton, $m_p R_D \approx 3.1\text{--}3.2$), there is **no intermediate wave-packet regime narrower than the hadron ($\sigma < R_D$)** in which the $D(t)$-generated equal-time three-dimensional stress tensor $T_D^{ij}(\mathbf{r}, t=0)$ — decomposed into isotropic pressure $p(\mathbf{r})$ and shear $s(\mathbf{r})$ — approaches a packet-independent profile in both shape and magnitude.

Instead, we establish quantitatively across 9 hadron models, 17 packet widths spanning $\sigma/\bar\lambda_C \in [0.005, 50]$ (plus heavy nonrelativistic controls at $m/\Lambda = 10, 30$), 7 wave-packet shapes, and Lorentz boosts $\gamma \in [1, 10]$ (for both Lorentz-boosted and momentum-displaced Gaussians):

1. **No Breit plateau for light hadrons (only emerges for $m R_D \gg 1$):**
   - For a heavy nonrelativistic tripole control ($m/\Lambda = 30$, $m R_D = 127.3$), a genuine Breit-frame plateau opens in the parametric window $\bar\lambda_C \ll \sigma \ll R_D$: at $\sigma = 5\bar\lambda_C = 0.039\,R_D$, the relative $L^2$ distance to $p_{\rm BF}^{\rm NR}$ on $r \in [0.2, 1.89]\,R_D$ drops to **2.2%** (shape-normalized **0.7%**) and shear to **3.1%** (shape **2.0%**). At $m/\Lambda = 10$ ($m R_D = 42.4$), the minimum $L^2$ error is already **9.4%** (shape **1.4%**).
   - For a **proton-like** hadron ($m_p = 0.9383\text{ GeV}$, $\bar\lambda_C = 0.210\text{ fm}$, $R_D = 0.659\text{ fm}$ tripole / $0.677\text{ fm}$ dipole), the window closes completely. Across all $\sigma < R_D$, the minimum unnormalized $L^2$ distance to $p_{\rm BF}^{\rm NR}$ is **62.5%** (spin-0 tripole; shape min **8.9%**), **56.2%** (spin-averaged spin-1/2 tripole; shape min **5.9%**), and **55.9%** (spin-0 dipole; shape min **8.3%**). Even against the relativistic Breit profile $p_{\rm BF}^{\rm rel}$, spin-0 tripole stays $\ge \mathbf{55.1\%}$ (shape min **6.8%**). Shear $s(r)$ stays $\ge \mathbf{36.1\%}$ (spin-0) / **27.6%** (spin-1/2) in unnormalized $L^2$ and $\ge \mathbf{12.9\%}$ / **17.4%** in shape.
   - For a **pion-like** hadron ($m_\pi = 0.1396\text{ GeV}$, $\bar\lambda_C = 1.414\text{ fm} > R_D = 0.804\text{ fm}$ dipole), $\sigma < R_D$ lies entirely inside the ultra-relativistic regime $\sigma < 0.57\bar\lambda_C$. Across all $\sigma < R_D$, the best $L^2$ match to $p_{\rm BF}^{\rm NR}$ is **92.7%** (dipole), **92.1%** (double-pole), **93.8%** (tripole), and **100.0%** (monopole); even against $p_{\rm BF}^{\rm rel}$ it stays $\ge \mathbf{75.6\%\text{--}77.1\%}$ ($60.2\%$ monopole), with shape errors $\ge \mathbf{11.0\%\text{--}14.2\%}$ vs $p_{\rm BF}^{\rm NR}$ and $\ge \mathbf{17.7\%\text{--}18.6\%}$ vs $p_{\rm BF}^{\rm rel}$.
   - Even comparing to the *smeared* Breit convolution $(|\tilde\psi_\sigma|^2 * p_{\rm BF}^{\rm NR})(r)$, recoil errors remain **15.9%–99.0%** for proton tripole across $\sigma \le 2\bar\lambda_C = 0.64\,R_D$ (and **64.8%–99.0%** for pion dipole across $\sigma \le 0.88\,R_D$); they fall below 5% only once $\sigma \gtrsim 5\bar\lambda_C = 1.6\,R_D$ (proton) or $8.8\,R_D$ (pion), where the packet has already washed out the hadron profile.

2. **What happens in the ultra-narrow limit ($\sigma \ll \bar\lambda_C, \Lambda^{-1}$)?**
   For $n \ge 2$ multipoles and packets with finite $\langle 1/P \rangle_\phi$, the *shape* at fixed $r \gg \sigma$ ($r \in [0.2, 2.0]\,R_D$) converges to the $R \to 0$ zero-average-momentum-frame (ZAMF) regular profile of Panteleeva, Epelbaum, Gegelia, and Meißner (`arXiv:2211.09596`), which is the isotropic 3D angular back-projection of the 2D light-front stress tensor $\delta(\hat{\mathbf{n}}\cdot\mathbf{r})\,T_{D,\rm LF}^{ij}(\mathbf{r}_\perp^{(\hat{\mathbf{n}})})$ (achieving **0.1%–0.8%** shape error for proton tripole at $\sigma \le 0.02\bar\lambda_C$ and **0.2%–0.7%** for pion dipole at $\sigma \le 0.01\bar\lambda_C$). **However, four independent obstructions prevent this from defining a packet-independent 3D pressure profile:**
   - **(a) Vanishing, shape-dependent magnitude:** The exact wave-packet $D$-term moment sum rule derived below,
     $$\int d^3 r \, r^2 p_\phi(\mathbf{r}, 0) = D(0)\left\langle \frac{2 - v_P^2}{2 E_P} \right\rangle_\phi,$$
     shrinks linearly as $\frac{1}{2} D(0)\langle 1/P\rangle_\phi \propto \sigma/\bar\lambda_C$, with finite-$\langle R^2\rangle$ packet shape factors $\langle 1/P\rangle_\phi / \langle 1/P\rangle_{\rm gauss} \in [0.816, 1.085]$ (`supergauss_p` to `exp_p`), yielding a **23.0%–23.1%** symmetric larger-norm pairwise $L^2$ spread ($d_{\max} = \|f-g\|_{L^2}/\max(\|f\|_{L^2},\|g\|_{L^2})$, approaching **24.8%** as $\sigma \to 0$; **17.8%–18.1%** relative to a Gaussian, or **29.8%–29.9%** over both pairwise orderings $d_{\min}$) even deep in the $R\to 0$ regime.
   - **(b) Hidden sign-reversing, $\sigma^{-2}$-divergent distributional core:** The full $R\to 0$ limit contains a singular distributional core $c_\infty \delta^{(3)}(\mathbf{r})$ in $p$ (with $c_\infty = \frac{1}{24}\langle 1/P\rangle_\phi \int_{-\infty}^0 dt\,D(t) < 0$ for $D(t)<0$) and $+9|c_\infty|/(4\pi r^3)$ in $s$, formally present in the distributional derivatives of `2211.09596` (Eq. labeled `defPands`) but not explicitly isolated or evaluated there. At finite $\sigma \ll \bar\lambda_C, \Lambda^{-1}$, this regularizes into a **negative** pressure spike at $r = 0$ diverging as $-\sigma^{-2}$ (opposite in sign to $p_{\rm BF}(0) > 0$!), accompanied by an inner zero-crossing at $r_0^{\rm in} \sim 2\text{--}5\,\sigma$. Crucially, the limits $\sigma \to 0$ and $m \to 0$ **do not commute** in the core: for $q, P \sim 1/\sigma$, the collinear kinematic threshold $-t_{\min}(k,u) = \frac{m^2 u^2}{k^2 - u^2/4} = O(m^2)$ survives as $\sigma \to 0$, yielding an exact $m/\Lambda$-, spin-, and shape-dependent coefficient (verified to $6.4\times 10^{-6}$ for spin-0 proton tripole and $4.6\times 10^{-4}$ for spin-1/2!).
   - **(c) Breakdown for IR-singular packets and monopole form factors:** A position-space Lorentzian packet ($\tilde\psi \propto (1+R^2/a^2)^{-1}$, $\langle 1/P\rangle = \infty$) breaks linear $\sigma$ scaling ($\mathcal{R}_D = 0.131$ vs $0.016$ Gaussian at $\sigma=0.02\bar\lambda_C$, an **8.2×** excess) and retains **18.4%–28.7%** shape error vs $p_{R\to 0}^{\rm reg}$. A Yukawa packet ($\tilde\psi \propto e^{-R/a}/R$) is UV-divergent as $r^{-1}$ at $r \to 0$ at *every* finite $\sigma$ (since $K_p(q) \to C/q^2$, $K_s(q) \to 3C/q^2$ without any $\ln q$ factor). A pion monopole form factor ($n=1$, pQCD-like $1/t$ scaling) has no finite $R\to 0$ limit; its core $p_\phi(0)$ starts positive ($+2.55\times 10^{-3}/\sigma^2$ at $\sigma=0.005\bar\lambda_C$), **flips sign** near $\sigma \approx 0.0008\bar\lambda_C$ ($\Lambda\sigma \approx 0.005$), and diverges as $-\Lambda^2\ln(1/(\Lambda\sigma))/\sigma^2$ ($-3.22\times 10^{-3}/\sigma^2$ at $\sigma = 0.0001\bar\lambda_C$; sign and logarithmic trend verified numerically).
   - **(d) Non-stationarity ($\partial_i T_D^{ij} \ne 0$):** At $t = 0$, $\partial_i T_D^{ij}(\mathbf{r}, 0) = -\left.\partial_t T_D^{0j}(\mathbf{r}, t)\right|_{t=0} \ne 0$ for every finite packet (verified to $4.1\times 10^{-7}$ in $r$-space and $1.5\times 10^{-15}$ in $q$-space), with $|\partial_t T_D^{0j}|/|p'|$ reaching **30×** (proton) and **67×** (pion) at $\sigma = 0.3/\Lambda$.

3. **Spread / uncertainty budget for any quoted 3D profile:**
   - **Width spread (Gaussian, $\sigma < R_D$):** Over all sub-hadronic widths $\sigma \in (0, 0.5\,R_D]$ with no lower cutoff, the max/min ratios of hadronic peak pressure $p_{\max}(r \ge 0.2\,R_D)$, hadronic peak shear $s_{\max}(r \ge 0.2\,R_D)$, and the $r^2$-moment ratio $\mathcal{R}_D$ are **unbounded** ($\propto \sigma_{\min}^{-1} \to \infty$ as $\sigma \to 0^+$, since all three shrink linearly with $\sigma/\bar\lambda_C$; e.g., stopping at $\sigma_{\min} = 0.001\bar\lambda_C$ already gives $110.7\times$ proton spin-0, $141.3\times$ proton spin-1/2, and $21.5\times$ pion dipole peak-pressure ratios), while $p(0)$ flips sign across $\sigma \approx 0.2\bar\lambda_C$ (proton) / $0.045\bar\lambda_C$ (pion) and diverges as $-\sigma^{-2}$; only the outer pressure node $r_0/R_D$ stays bounded on $(0, 0.5\,R_D]$ ($[0.684, 1.212]$ proton spin-0, $[0.659, 1.183]$ spin-1/2, $[0.590, 1.185]$ pion dipole). On the explicitly bounded hadron-scale resolution interval $\sigma \in [0.1\,R_D, 0.5\,R_D]$ (half the inner comparison cutoff $r_{\min} = 0.2\,R_D$ up to half the slope radius, non-empty for both proton and pion and keeping $p(0)>0$ for all five proton and pion dipole/double-pole models), $\mathcal{R}_D$ spans $[0.257, 0.797]$ (**3.1×**) for proton tripole ($p_{\max}$ varies **4.6×** spin-0 / **5.3×** spin-1/2; $s_{\max}$ varies **16.0×** / **18.8×**; outer node $[0.701, 1.212]$ / $[0.662, 1.183]\,R_D$) and $[0.0458, 0.234]$ (**5.1×**) for pion dipole ($p_{\max}$ varies **3.5×**, $s_{\max}$ **24.1×**, outer node $[0.656, 1.185]\,R_D$). Even restricted further to the proton Compton-limited window $\sigma \in [\bar\lambda_C, 0.5\,R_D] = [0.319, 0.500]\,R_D$ (which is empty for the pion since $\bar\lambda_C = 1.76\,R_D > R_D$), proton $p_{\max}$ still varies **2.5×** (spin-0) / **2.6×** (spin-1/2) and $s_{\max}$ **2.9×** / **3.0×**.
   - **Shape spread (6 finite-$\langle R^2\rangle$ shapes at matched $\sigma_R$, symmetric pairwise $L^2$):** Using the order-independent larger-norm pairwise $L^2$ spread $d_{\max}(f, g) = \|f - g\|_{L^2}/\max(\|f\|_{L^2}, \|g\|_{L^2})$ across unordered pairs of the 6 finite-$\langle R^2\rangle$ shapes, the maximum spread at sampled widths below $R_D$ is **14.4%–92.3%** for proton pressure (**1.7%–90.9%** shape-only; shear **21.1%–97.2%**, shape **1.4%–91.0%**) and **23.0%–58.1%** for pion dipole pressure (**3.3%–57.2%** shape-only; shear **22.6%–92.9%**, shape **2.4%–92.5%**; reaching **96.0%** pressure / **99.9%** shear at the broad pion control $\sigma = 1.0\bar\lambda_C = 1.76\,R_D$). Relative to a Gaussian reference packet, the maximum $L^2$ deviation for $\sigma < R_D$ reaches **286.7%** (proton pressure, $\sigma = 3\bar\lambda_C$) and **53.2%** (pion pressure, $\sigma = 0.3\bar\lambda_C$), while the symmetric worst-case ordered spread $d_{\min} = \|f-g\|_{L^2}/\min(\|f\|_{L^2},\|g\|_{L^2})$ reaches **358.8%** (`yukawa_r` relative to `compact_r` at proton $\sigma = 3\bar\lambda_C$; shear **1314%**) and **90.2%** (`exp_p` relative to `supergauss_p` at pion $\sigma = 0.05\bar\lambda_C$; shear **316.3%** at $\sigma = 0.3\bar\lambda_C$). Even excluding the singular-cusp `yukawa_r` packet (5 smooth finite-$\Delta x\Delta p$ shapes), $d_{\max}$ for $\sigma < R_D$ still reaches **69.0%** (proton pressure) / **80.0%** (shear) and **57.0%** (pion pressure) / **63.9%** (shear).
   - **Boost / mean-momentum spread ($\gamma = 1 \to 10$):** Under a unitary Lorentz boost along $\hat{\mathbf{z}}$, $T_D^{xx}(x,0,0)$ stays strictly invariant at $z=t=0$, while $T_D^{zz}(0,0,0) = \gamma^2[p_0 + v^2 T_D^{00}(0;0)]$ flips sign near $\gamma = \sqrt{3}$ and explodes to **$-59.0\,p_0$** (broad proton, $\sigma_0 = 2\bar\lambda_C$), **$-62.1\,p_0$** (broad pion, $\sigma_0 = 1.5\bar\lambda_C$), and **$-1058.6\,p_0$** (narrow proton, $\sigma_0 = 0.25\bar\lambda_C$). In the pointlike / rest-frame-boosted limit, its 3D quadrupole moment ratio $\int z^2 p / \int x^2 p$ reverses sign and approaches $\frac{3}{2\gamma^2} - \frac{1}{2} \to -0.5$. The $z$-integrated 2D transverse stress matches the exact smeared light-front stress $\frac{1}{\gamma}(\mathcal{P}_\perp * T_{D,\rm LF}^{ab})$ for broad displaced packets (**1.6%** $L^2$ at $\gamma=5$), while for Lorentz-boosted finite-$\sigma_0$ packets a residual $\langle \gamma m/E_P\rangle$ factor ($0.972$ broad, $0.601$ narrow proton at $\gamma=10$) and non-factorizable transverse boost broadening (**9.4%** broad, **16.5%–59.0%** narrow $L^2$ even after rescaling) persist as $\gamma \to \infty$.

---

## 2. Literature Triage and Novelty Verification

We downloaded and read the full LaTeX source of all six cited references, plus ran an INSPIRE-HEP citation scan (`refersto:recid` for 2025–2026) covering 19 papers citing `2211.09596`, 21 citing `2210.03807`, 7 citing `2405.06892`, and 13 citing `2507.14388`.

| Reference | Source read | What it establishes | Gap left open for PC-007205 |
|---|---|---|---|
| Panteleeva, Epelbaum, Gegelia, Meißner, *EPJC* **83**, 617 (2023), [`arXiv:2211.09596`](https://arxiv.org/abs/2211.09596) | Full `.tex` | Derives the two extreme limits ($R \to 0$ ZAMF/IMF and static $m \to \infty$ Breit) for spin-0 and spin-1/2 EMT; plots normalized $p, s$ only for tripole $\Theta_1=(1-q^2/\Lambda^2)^{-3}$ | No intermediate $R$, no packet-shape variation, no boosted finite-$R$ numerics; does not explicitly isolate or evaluate the $c_\infty\delta^{(3)}(\mathbf{r})$ contact term (and $+9|c_\infty|/(4\pi r^3)$ shear core) formally contained in the distributional derivatives of $\delta(r_\parallel)\tilde\Theta_1(r_\perp)$, nor finite-$m$ non-commutativity at $r \lesssim \sigma$ |
| Freese & Miller, *PRD* **108**, 034008 (2023), [`arXiv:2210.03807`](https://arxiv.org/abs/2210.03807) | Full `.tex` | Exact light-front convolution formalism; instant-form derivative expansion to $O(\nabla^2)$ for $j^0$ and $T^{00}$; numerical comparison at $\sigma = \lambda_C$ and $\lambda_C/(2\pi)$ for zero-momentum Gaussian | Does not derive or numerically evaluate $T_D^{ij}(\mathbf{r}, 0)$ across finite widths, non-Gaussian shapes, or boosts |
| Li, Wang, Vary (2024), [`arXiv:2405.06892`](https://arxiv.org/abs/2405.06892) | Full `.tex` | Covariant fluid-like hadronic EMT and multipole expansion recovering Breit ($|\mathbf{P}_0|=0$) and LF/IMF ($|\mathbf{P}_0|\to\infty$) as monopole densities for $l_\Psi \gg l_{\rm had}$ | No finite-width, packet-shape, or finite-boost numerical evaluation of $T_D^{ij}$ |
| Lorcé & Schweitzer, *Acta Phys. Pol. B* **56**, 3-A17 (2025), [`arXiv:2501.04622`](https://arxiv.org/abs/2501.04622) | Full `.tex` | Reviews conceptual criticisms of $D(t)$ pressure interpretation; adopts Breit-frame 3D densities (large-$N_c$/heavy/phase-space justification) | No wave-packet width, shape, or boost scan |
| Miller, *PRC* **112**, 045204 (2025), [`arXiv:2507.14388`](https://arxiv.org/abs/2507.14388) | Full `.tex` | Argues for 2D IMF/LF densities; shows $R\to 0$ charge density vanishes for $t>r$ as $t\to\infty$ | No intermediate-width, shape, or boosted evaluation of $T_D^{ij}(\mathbf{r}, 0)$ |
| Freese (2026), [`arXiv:2609.33151`](https://arxiv.org/abs/2609.33151) | Full `.tex` | Sign of $D(0)$ in static Abelian force fields; uses nonrelativistic convolution for $T^{ij}$ in Sec. V.A | No relativistic finite-width wave-packet stress evaluation |
| Panteleeva et al. (2024/2026), [`arXiv:2412.05050`](https://arxiv.org/abs/2412.05050) | Abstract only | Axial-vector charge density in sharply localized packets | Axial current, $R \to 0$ and static limits only |
| Won & Lorcé, *PRD* **111**, 094021 (2025), [`arXiv:2503.07382`](https://arxiv.org/abs/2503.07382) & *PRD* **114**, 014012 (2026), [`arXiv:2604.07616`](https://arxiv.org/abs/2604.07616) | Web/arXiv abstract only | Relativistic EMT distributions in polarized nucleons via quantum phase-space (Wigner) formalism | Uses Wigner distributions, not finite-width wave-packet expectation values |
| Ji & Yang, *Nucl. Phys. B* **1024**, 117342 (2026), [`arXiv:2508.16727`](https://arxiv.org/abs/2508.16727); Mejia & Schweitzer (2025/2026), [`arXiv:2511.21916`](https://arxiv.org/abs/2511.21916); Tezgin (2026), [`arXiv:2609.20714`](https://arxiv.org/abs/2609.20714) | Abstract only | Conceptual critique of MCD pressure interpretation; proton/neutron QED $D(t)$ divergence; spin-1 Breit–IMF Abel map | None performs a finite-width/shape/boosted wave-packet evaluation of $T_D^{ij}(\mathbf{r}, 0)$ |

*(Note: `export.arxiv.org` and `api.openalex.org` returned HTTP 429 during the session; literature checking used direct `arxiv.org/e-print` and `/abs` fetches plus `inspirehep.net/api/literature` `refersto:recid` queries and web search.)*

---

## 3. Exact Formalism, Conservation Laws, and Analytic Identities

### 3.1 Conventions and Exact Momentum-Space Integral

We use natural units $\hbar = c = 1$ ($\hbar c = 0.1973269804\text{ GeV}\cdot\text{fm}$), metric $g^{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$, single-particle normalization $\langle p', s' | p, s \rangle = 2E_p (2\pi)^3 \delta_{s's} \delta^{(3)}(\mathbf{p}'-\mathbf{p})$, and normalizable wave-packet state
$$|\Phi, s\rangle = \int \frac{d^3 p}{\sqrt{2 E_p (2\pi)^3}}\,\phi(\mathbf{p})\,|p, s\rangle, \qquad \int d^3 p\,|\phi(\mathbf{p})|^2 = 1.$$
Setting $P = (p+p')/2$, $q = p'-p$, $E_\pm = \sqrt{m^2 + (\mathbf{P} \pm \mathbf{q}/2)^2}$, $q^0 = E_+ - E_-$, and $t = q^2 = (q^0)^2 - \mathbf{q}^2 \le 0$, the $D(t)$-generated part of the equal-time ($t_{\rm coord}=0$) local stress tensor is
$$T_D^{ij}(\mathbf{r}, 0) = \int \frac{d^3 q}{(2\pi)^3}\,e^{-i\mathbf{q}\cdot\mathbf{r}}\,\mathcal{K}^{ij}(\mathbf{q}), \qquad \mathcal{K}^{ij}(\mathbf{q}) = \int \frac{d^3 P}{\sqrt{4 E_+ E_-}}\,\phi^*\!\left(\mathbf{P}+\frac{\mathbf{q}}{2}\right)\phi\!\left(\mathbf{P}-\frac{\mathbf{q}}{2}\right)\,\mathcal{S}(\mathbf{P},\mathbf{q})\,\frac{q^i q^j + \delta^{ij} t}{2}\,D(t),$$
where $\Theta_1(t) = -D(t)/2$ maps our spin-0 matrix element $\frac{1}{2}(q^\mu q^\nu - g^{\mu\nu}q^2)D(t)$ exactly onto `2211.09596` Eq. (5). Throughout, $D(0) = -1$ (all stresses are strictly linear in $D(0)$). For the spin factor $\mathcal{S}$:
- **Spin-0:** $\mathcal{S}(\mathbf{P}, \mathbf{q}) = 1$.
- **Spin-1/2 (spin-averaged, ZAMF, canonical Dirac spinors normalized to $\bar u u = 2m$):**
  $$\mathcal{S}_{1/2}(\mathbf{P}, \mathbf{q}) = \frac{\frac{1}{2}\sum_s \bar u(p', s) u(p, s)}{2m} = \frac{m + \frac{1}{2}(E_+ + E_-) - t/(4m)}{\sqrt{(E_+ + m)(E_- + m)}}.$$
  In the Breit frame ($\mathbf{P}=0$), $E_+ = E_- = E$ and $t = -4(E^2 - m^2)$, so $\mathcal{S}_{1/2}(0, q) = E/m$ cancels $1/\sqrt{4E_+ E_-} = 1/(2E)$ exactly — making the spin-1/2 relativistic and static Breit profiles identical ($p_{\rm BF}^{\rm rel} \equiv p_{\rm BF}^{\rm NR}$). In contrast, for spin-0 the factor $1/\sqrt{1 + \mathbf{q}^2/(4m^2)}$ distinguishes $p_{\rm BF}^{\rm rel}$ from $p_{\rm BF}^{\rm NR}$.

For a real, spherically symmetric packet $\phi(\mathbf{p}) = \phi(|\mathbf{p}|)$ at zero mean momentum ($\mathbf{P}_0 = 0$), writing $\mu = \hat{\mathbf{P}}\cdot\hat{\mathbf{q}}$ and decomposing $\mathcal{K}^{ij}(\mathbf{q}) = \delta^{ij} K_p(q) + (\hat q^i \hat q^j - \frac{1}{3}\delta^{ij}) K_s(q)$ yields the exact 2D reduction:
$$K_p(q) = 4\pi \int_0^\infty P^2 dP \int_0^1 d\mu\,\frac{\phi(p_+)\phi(p_-)}{\sqrt{4 E_+ E_-}}\,\mathcal{S}(P,q,\mu)\left[\frac{q^2}{6} - \frac{-t}{2}\right] D(t),$$
$$K_s(q) = 4\pi \int_0^\infty P^2 dP \int_0^1 d\mu\,\frac{\phi(p_+)\phi(p_-)}{\sqrt{4 E_+ E_-}}\,\mathcal{S}(P,q,\mu)\left[\frac{q^2}{2}\right] D(t),$$
with $p_\pm = \sqrt{P^2 + q^2/4 \pm P q \mu}$, and exact 1D spherical-Bessel transforms:
$$p(r) = \frac{1}{2\pi^2} \int_0^\infty q^2 dq\,K_p(q)\,j_0(qr), \qquad s(r) = -\frac{1}{2\pi^2} \int_0^\infty q^2 dq\,K_s(q)\,j_2(qr),$$
corresponding to $T_D^{ij}(\mathbf{r}, 0) = \delta^{ij} p(r) + (\hat r^i \hat r^j - \frac{1}{3}\delta^{ij}) s(r)$. To eliminate catastrophic cancellation in $-t = q^2 - (E_+ - E_-)^2$ when $P \gg q$ and $\mu \to 1$, we use the exact identity (with $m_\perp^2 = m^2 + P^2(1-\mu^2)$ and $x = P^2\mu^2 - q^2/4$):
$$-t = \frac{2 m_\perp^2 q^2}{m_\perp^2 + E_+ E_- + x}, \qquad E_+ E_- + x = \frac{m_\perp^2(m_\perp^2 + 2 P^2 \mu^2 + q^2/2)}{E_+ E_- - x}\quad (x < 0).$$
Both branches are sums of strictly positive terms throughout $(P, q, \mu) \in [0,\infty)^2 \times [0,1]$.

### 3.2 Exact Conservation Identity and Global von Laue Condition

Because $q_\mu(q^\mu q^\nu - g^{\mu\nu} q^2) \equiv 0$ identically off-shell in $\mathbf{q}$, the $D$-term sector alone satisfies the exact local continuity equation $\partial_\mu T_D^{\mu j}(\mathbf{r}, t) = 0$ for **every** wave packet:
$$\partial_i T_D^{ij}(\mathbf{r}, 0) = \hat r^j\left[p'(r) + \frac{2}{3} s'(r) + \frac{2}{r} s(r)\right] = -\left.\partial_t T_D^{0j}(\mathbf{r}, t)\right|_{t=0} = -\frac{\hat r^j}{2\pi^2} \int_0^\infty q^3 dq\,K_{\rm cons}(q)\,j_1(qr),$$
where $K_{\rm cons}(q) = K_p(q) + \frac{2}{3} K_s(q)$ replaces the tensor weight with $\frac{1}{2}(q^0)^2 D(t)$ (negative for $D(t) < 0$). Thus static equilibrium $\partial_i T_D^{ij} = 0$ is **violated** at $t=0$ for every finite relativistic wave packet. Note that the *global* von Laue condition (without an $r^2$ factor!),
$$\int_{\mathbb{R}^3} d^3 r\,T_D^{ij}(\mathbf{r}, 0) = \mathcal{K}^{ij}(\mathbf{0}) = 0 \quad \Longrightarrow \quad \int_{\mathbb{R}^3} d^3 r\,p_\phi(\mathbf{r}, 0) = 0,$$
**holds identically** for every packet (width, shape, spin, and boost) provided $D(0)$ is finite, because $\mathbf{q} = 0 \implies E_+ = E_- \implies q^\mu = 0$.

| Conservation test ($\sigma = \alpha/\Lambda$, Gaussian) | $\max |K_p + \frac{2}{3}K_s - K_{\rm cons}| / |K_{\rm cons}|$ | $\max_{r} |\mathrm{LHS} - \mathrm{RHS}|/|\mathrm{RHS}|$ | $|\partial_t T_D^{0j}| / |p'(r)|$ range ($r\Lambda \in [0.2, 4.0]$) |
|---|---:|---:|---:|
| `proton_tripole_s0`, $\sigma\Lambda=0.3$ | $4.16\times 10^{-16}$ | $5.21\times 10^{-8}$ | $[0.360, 30.39]$ |
| `proton_tripole_s0`, $\sigma\Lambda=1.0$ | $1.51\times 10^{-15}$ | $1.64\times 10^{-8}$ | $[0.245, 0.396]$ |
| `proton_tripole_s12`, $\sigma\Lambda=0.3$ | $5.21\times 10^{-16}$ | $4.32\times 10^{-8}$ | $[0.577, 21.69]$ |
| `pion_dipole_s0`, $\sigma\Lambda=0.3$ | $5.78\times 10^{-16}$ | $4.09\times 10^{-7}$ | $[0.042, 66.61]$ |
| `pion_monopole_s0`, $\sigma\Lambda=0.3$ | $6.91\times 10^{-16}$ | $3.32\times 10^{-8}$ | $[0.738, 9.596]$ |

### 3.3 Exact Wave-Packet $r^2$- and $r^4$-Moment Theorems

Unlike the global von Laue integral $\int d^3 r\,p = 0$, the $r^2$-weighted pressure moment is nonzero and equals the $D$-term in the Breit frame, $\int d^3 r\,r^2 p_{\rm BF}^{\rm NR}(r) = D(0)/m$. Expanding $K_p(q)$ to $O(q^2)$ at fixed $\mathbf{P}$ using $q^0 = \mathbf{v}_P \cdot \mathbf{q} + O(q^3)$ ($\mathbf{v}_P = \mathbf{P}/E_P$) and $\mathcal{S}_{1/2}(\mathbf{P}, 0) = 1$ gives, for **both** spin-0 and spin-averaged spin-1/2 in any spherically symmetric packet $\phi(\mathbf{P})$:
$$\boxed{\int_{\mathbb{R}^3} d^3 r\,r^2 p_\phi(\mathbf{r}, 0) = D(0)\left\langle \frac{1 - \frac{1}{2} v_P^2}{E_P} \right\rangle_\phi = \frac{D(0)}{2m}\left\langle \frac{1}{\gamma_P} + \frac{1}{\gamma_P^3} \right\rangle_\phi,}$$
so the dimensionless ratio $\mathcal{R}_D[\phi] \equiv \frac{\int d^3 r\,r^2 p_\phi}{\int d^3 r\,r^2 p_{\rm BF}} = \frac{1}{2}\langle \gamma_P^{-1} + \gamma_P^{-3}\rangle_\phi \le 1$ strictly, equals $1$ only as $\langle P^2\rangle/m^2 \to 0$, and scales as $\frac{m}{2}\langle 1/P\rangle_\phi \propto \sigma/\bar\lambda_C$ as $\sigma \to 0$. Across all 17 widths and 7 shapes tested, numerical values of $-6 K_p(q_t)/q_t^2$ ($q_t = 10^{-4}\Lambda$) match this exact theorem to $10^{-8}\text{--}10^{-5}$ (and $10^{-4}\text{--}10^{-3}$ for `lorentz_r`, which has a slow $1/P$ IR tail).

Expanding to $O(q^4)$ for spin-0 (verified symbolically in SymPy and numerically via 3-point forward difference of $K_p(q)/q^2$ in `analytic_checks.py`) gives, for a Gaussian packet:
$$\int d^3 r\,r^4 p_\phi(\mathbf{r}, 0) = D'(0)\left\langle \frac{2(30 - 25 v^2 + 9 v^4)}{3 E} \right\rangle_\phi + D(0)\left\langle \frac{30 - 65 v^2 + 36 v^4}{12 E^3} \right\rangle_\phi + 10\sigma^2 \int d^3 r\,r^2 p_\phi(\mathbf{r}, 0).$$
Normalized by $M_2/D(0)$, the $D'(0)$ coefficient shifts continuously from **$20$** at $v = 0$ (Breit frame) to **$56/3 = 18.667$** at $v \to 1$ ($R\to 0$ ZAMF), a $-6.7\%$ intrinsic shape shift even before packet smearing ($+10\sigma^2$). Direct checks for `proton_tripole_s0` match to:

| $\sigma/\bar\lambda_C$ | $M_4^{\rm num}$ | $M_4^{\rm ana}$ | Relative error |
|---:|---:|---:|---:|
| $5.0$ | $-334.9478738$ | $-334.9478742$ | $1.26\times 10^{-9}$ |
| $1.0$ | $-32.1917132$ | $-32.1917132$ | $9.41\times 10^{-11}$ |
| $0.2$ | $-5.9547173$ | $-5.9547173$ | $5.86\times 10^{-11}$ |
| $0.05$ | $-1.4772780$ | $-1.4772780$ | $2.96\times 10^{-10}$ |

### 3.4 Exact $R \to 0$ Distributional Core and Non-Commutativity with $m \to 0$

In the $R\to 0$ ZAMF limit (`2211.09596`), $K_p^{(R\to 0)}(q) = \frac{1}{4}\langle 1/P\rangle_\phi q^2 \int_0^1 d\mu\,(\mu^2 - \frac{2}{3}) D(-q^2(1-\mu^2))$ and $K_s^{(R\to 0)}(q) = \frac{1}{4}\langle 1/P\rangle_\phi q^2 \int_0^1 d\mu\,D(-q^2(1-\mu^2))$. For any form factor with finite $I_D \equiv \int_{-\infty}^0 dt\,D(t)$ ($n \ge 2$ multipoles and double-poles), as $q \to \infty$ these do **not** vanish; they approach finite constants:
$$K_p^{(R\to 0)}(q) \to c_\infty \equiv \frac{\langle 1/P\rangle_\phi}{24} I_D < 0, \qquad K_s^{(R\to 0)}(q) \to 3 c_\infty.$$
Hence the full distributional $R\to 0$ stress decomposes into a singular core plus the regular $r > 0$ back-projection of the 2D light-front Fourier transform $\tilde D_{\rm 2D}(b) = \int \frac{d^2 q_\perp}{(2\pi)^2} D(-q_\perp^2) e^{-i\mathbf{q}_\perp\cdot\mathbf{b}}$:
$$p_{R\to 0}(r) = c_\infty\,\delta^{(3)}(\mathbf{r}) + \frac{\langle 1/P\rangle_\phi}{24 r}\left[2\tilde D_{\rm 2D}''(r) + \frac{3}{r}\tilde D_{\rm 2D}'(r)\right],$$
$$s_{R\to 0}(r) = -\frac{\langle 1/P\rangle_\phi}{8}\left[\frac{\tilde D_{\rm 2D}''(r)}{r} - \frac{3\tilde D_{\rm 2D}'(r)}{r^2} + \frac{3\tilde D_{\rm 2D}(r)}{r^3}\right] \sim +\frac{9|c_\infty|}{4\pi r^3}\quad (r\to 0^+).$$
Note that $p_{R\to 0}^{\rm reg}(r) \sim +1/r$ as $r\to 0^+$ (for $n\ge 3$) while $\int_{r>0} d^3 r\,p_{R\to 0}^{\rm reg} = -c_\infty$ cancels the negative $c_\infty \delta^{(3)}(\mathbf{r})$ to preserve the von Laue condition $\int d^3 r\,p_{R\to 0} = 0$.

At any finite $\sigma \ll \bar\lambda_C, \Lambda^{-1}$ and $r = 0$, the momentum region $P = k/\sigma$, $q = u/\sigma$ ($k > u/2$, $\mu \to 1$) regularizes $c_\infty \delta^{(3)}(\mathbf{r})$ into a negative spike $p_\phi(0) \propto -\sigma^{-2}$. **Crucially, $m$ does not drop out of the coefficient:** at $\mu = 1$,
$$-t_{\min}(k, u) = \frac{m^2 q^2}{P^2 - q^2/4} = \frac{m^2 u^2}{k^2 - u^2/4} = O(m^2),$$
independent of $\sigma$! Integrating over the collinear peak gives the exact Gaussian sharp-core limit (with $c = 8\sqrt{2/\pi}$ and $I_{\rm tail}(t_{\min}) = \int_{-\infty}^{-t_{\min}} dt\,D(t)$):
$$\lim_{\sigma\to 0} \sigma^2 p_\phi(0) = \frac{1}{48\pi^2} \int_0^\infty u^2 e^{-u^2/2}\,du \int_{u/2}^\infty c\,e^{-2k^2}\,\mathcal{F}_{\rm spin}(k, u)\,I_{\rm tail}\!\left(\frac{m^2 u^2}{k^2 - u^2/4}\right) dk,$$
where $\mathcal{F}_0 = \sqrt{k^2 - u^2/4}$ and $\mathcal{F}_{1/2} = k$ (since the Dirac factor $\mathcal{S}_{1/2} \to k/\sqrt{k^2 - u^2/4} > 1$ in the collinear region!). For $m=0$, these evaluate in closed form to $\frac{I_D}{64\pi^2}[B(\frac{3}{4},\frac{1}{2}) - B(\frac{5}{4},\frac{1}{2})]$ (spin-0) and $\frac{\sqrt{2}\,I_D}{96\pi^2}$ (spin-1/2).

| Model (Gaussian packet) | Exact finite-$m$ $\lim\sigma^2 p(0)$ [GeV$^2$] | $m=0$ closed form [GeV$^2$] | Finite-$m$ suppression | Direct num. ($\sigma=5\times 10^{-4}\text{ GeV}^{-1}$) | Rel. diff. |
|---|---:|---:|---:|---:|---:|
| `proton_tripole_s0` | $-2.285127\times 10^{-4}$ | $-8.276276\times 10^{-4}$ | $0.2761$ | $-2.285112\times 10^{-4}$ | $6.40\times 10^{-6}$ |
| `proton_tripole_s12` | $-2.593100\times 10^{-4}$ | $-1.203709\times 10^{-3}$ | $0.2154$ | $-2.594286\times 10^{-4}$ | $4.57\times 10^{-4}$ |
| `proton_dipole_s0` | $-3.964325\times 10^{-4}$ | $-1.046888\times 10^{-3}$ | $0.3787$ | $-3.964132\times 10^{-4}$ | $4.88\times 10^{-5}$ |
| `pion_dipole_s0` | $-6.659490\times 10^{-4}$ | $-7.414730\times 10^{-4}$ | $0.8981$ | $-6.659391\times 10^{-4}$ | $1.49\times 10^{-5}$ |
| `pion_dp_s0` | $-6.832984\times 10^{-4}$ | $-7.575180\times 10^{-4}$ | $0.9020$ | $-6.832864\times 10^{-4}$ | $1.76\times 10^{-5}$ |

Notice that spin-1/2 and spin-0 agree identically at fixed $r \gg \sigma$ as $\sigma \to 0$, yet differ by **13.5%** in the diverging core at $r=0$! The larger finite-$\sigma$ residual for spin-1/2 (`4.57e-4`) relative to spin-0 (`6.40e-6`) at $\sigma = 5\times 10^{-4}\text{ GeV}^{-1}$ reflects their expected asymptotic rates: $O(\sigma)$ from the subleading $m - t/(4m)$ Dirac numerator term for spin-1/2 vs $O(\sigma^2)$ for spin-0. For `pion_monopole_s0` ($n=1$, where $I_D$ diverges logarithmically), $\sigma^2 p(0)$ transitions from positive ($+4.97\times 10^{-3}$ at $\sigma/\bar\lambda_C = 0.05$, $+1.90\times 10^{-4}$ at $0.001$) to negative ($-8.37\times 10^{-4}$ at $0.0005$, $-2.20\times 10^{-3}$ at $0.0002$, $-3.22\times 10^{-3}$ at $0.0001$) as the collinear $-\Lambda^2 \ln(1/(\Lambda\sigma))/\sigma^2$ term overtakes the positive hard-scattering core (sign and logarithmic trend verified numerically; exact prefactor not derived analytically).

### 3.5 Relation to Light-Front Transverse Stress via Abel Transform

For any $n \ge 2$ form factor, the exact 2D light-front stress $\frac{P^+}{m}\int dx^- T_D^{ab}(\mathbf{b}_\perp) = \delta^{ab} p_{\rm LF}(b) + (\hat b^a\hat b^b - \frac{1}{2}\delta^{ab}) s_{\rm LF}(b)$ satisfies $p_{\rm LF}(b) = \frac{1}{8m}(\tilde D_{\rm 2D}'' + \tilde D_{\rm 2D}'/b)$, $s_{\rm LF}(b) = -\frac{1}{4m}(\tilde D_{\rm 2D}'' - \tilde D_{\rm 2D}'/b)$, and equals the forward Abel projection of the 3D static Breit stress:
$$p_{\rm LF}(b) = 2\int_b^\infty \frac{r\,dr}{\sqrt{r^2-b^2}}\left[p_{\rm BF}^{\rm NR}(r) + \left(\frac{b^2}{2r^2}-\frac{1}{3}\right)s_{\rm BF}^{\rm NR}(r)\right], \qquad s_{\rm LF}(b) = 2\int_b^\infty \frac{r\,dr}{\sqrt{r^2-b^2}}\,\frac{b^2}{r^2} s_{\rm BF}^{\rm NR}(r).$$
We verified both identities to $6.5\times 10^{-11}$ (pressure) and $7.4\times 10^{-14}$ (shear) for `proton_tripole_s0`, `proton_dipole_s0`, and `pion_dipole_s0` (`analytic_checks.json`). By contrast, $T_{D,R\to 0}^{ij}$ is the *isotropic 3D angular average* of $\delta(\hat{\mathbf{n}}\cdot\mathbf{r})\,T_{D,\rm LF}^{ij}$, not the inverse Abel transform — which is why its regular part has a $+1/r$ core and $+1/r^3$ shear (and a $73.1\%$ shape error vs $s_{\rm BF}^{\rm NR}$ for tripole).

---

## 4. Benchmark Hadron Models and Wave-Packet Families

### 4.1 Hadron Form-Factor Models ($D(t) = D(0)(1 - t/\Lambda^2)^{-n}$, double-pole $D(0)(1-t/m_\sigma^2)^{-1}(1-t/m_{f_2}^2)^{-1}$, $D(0) = -1$)

| Model | $m$ [GeV] | Pole(s) [GeV] | $n$ | Spin | $\bar\lambda_C$ [fm] | $R_D$ [fm] | $R_{\rm mech}$ [fm] | $m R_D$ | $m R_{\rm mech}$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `proton_tripole_s0` | $0.9383$ | $\Lambda = 1.27$ | $3$ | $0$ | $0.210$ | $0.659$ | $0.538$ | $3.13$ | $2.56$ |
| `proton_tripole_s12` | $0.9383$ | $\Lambda = 1.27$ | $3$ | $1/2$ | $0.210$ | $0.659$ | $0.538$ | $3.13$ | $2.56$ |
| `proton_dipole_s0` | $0.9383$ | $\Lambda = 1.01$ | $2$ | $0$ | $0.210$ | $0.677$ | $0.479$ | $3.22$ | $2.28$ |
| `pion_dipole_s0` | $0.1396$ | $\Lambda = 0.85$ | $2$ | $0$ | $1.414$ | $0.804$ | $0.569$ | $0.57$ | $0.40$ |
| `pion_dp_s0` | $0.1396$ | $m_\sigma=0.63,\,m_{f_2}=1.27$ | $2$ | $0$ | $1.414$ | $0.856$ | $0.563$ | $0.61$ | $0.40$ |
| `pion_monopole_s0` | $0.1396$ | $\Lambda = 0.85$ | $1$ | $0$ | $1.414$ | $0.569$ | — | $0.40$ | — |
| `pion_tripole_s0` | $0.1396$ | $\Lambda = 1.0410$ | $3$ | $0$ | $1.414$ | $0.804$ | $0.657$ | $0.57$ | $0.46$ |
| `heavy_m10_tripole` | $12.70$ | $\Lambda = 1.27$ | $3$ | $0$ | $0.016$ | $0.659$ | $0.538$ | $42.43$ | $34.64$ |
| `heavy_m30_tripole` | $38.10$ | $\Lambda = 1.27$ | $3$ | $0$ | $0.005$ | $0.659$ | $0.538$ | $127.28$ | $103.92$ |

*(Note: `2210.03807` Sec. IV.C uses the unreduced Compton wavelength $\lambda_C = 2\pi/m_p \approx 1.32\text{ fm}$; here $\bar\lambda_C = 1/m_p = 0.210\text{ fm}$ so $\lambda_C = 2\pi\bar\lambda_C$. The `pion_dp_s0` pole masses match `2210.03807` Sec. III.E.2.)*

### 4.2 Wave-Packet Families (matched to per-axis RMS width $\sigma = \sqrt{\langle R^2\rangle/3}$)

| Label | Momentum profile $\phi(|\mathbf{p}|) \propto$ | Position profile $\tilde\psi(|\mathbf{R}|) \propto$ | Scale $a/\sigma$ | $\langle 1/P\rangle_\phi / \sigma$ | $\langle 1/P\rangle_\phi / \langle 1/P\rangle_{\rm gauss}$ | $\Delta x \Delta p_x$ |
|---|---|---|---:|---:|---:|---:|
| `gauss` | $e^{-\sigma^2 p^2}$ | $e^{-R^2/(4\sigma^2)}$ | $1$ | $1.5958$ | $1.0000$ | $0.5000$ |
| `exp_r` | $(1 + a^2 p^2)^{-2}$ | $e^{-R/a}$ | $1$ | $1.6977$ | $1.0638$ | $0.5774$ |
| `exp_p` | $e^{-a p}$ | $(1 + R^2/a^2)^{-2}$ | $\sqrt{3}$ | $1.7321$ | $1.0854$ | $0.5774$ |
| `supergauss_p` | $e^{-(a p)^4}$ | oscillatory rapid decay | $0.7574$ | $1.3027$ | $0.8164$ | $0.5513$ |
| `compact_r` | $j_3(ap)/(ap)^3$ (exact) | $(1 - R^2/a^2)^2\,\theta(a - R)$ | $\sqrt{13}$ | $1.4729$ | $0.9230$ | $0.5311$ |
| `yukawa_r` | $(1 + a^2 p^2)^{-1}$ | $e^{-R/a}/R$ | $\sqrt{6}$ | $1.5594$ | $0.9772$ | $\infty$ ($\langle P^2\rangle=\infty$) |
| `lorentz_r` | $e^{-a p}/p$ | $(1 + R^2/a^2)^{-1}$ | $\sqrt{3}$ (matched to `exp_p`) | $\infty$ | $\infty$ | $\Delta x = \infty$ |

---

## 5. Quantitative Results

All error metrics are evaluated on the hadronic window $r \in [0.2\,R_D, \min(2.0\,R_D, 8/\Lambda)]$ using spherical measure $r^2 dr$:
- Unnormalized relative $L^2$ against an explicit reference $g$: $\|f - g\|_{L^2}/\|g\|_{L^2}$; unnormalized relative $L^\infty$: $\|f - g\|_\infty/\|g\|_\infty$.
- Symmetric pairwise $L^2$ spread between two packet shapes $f, g$ (Sec. 5.2): primary larger-norm metric $d_{\max}(f, g) \equiv \|f - g\|_{L^2}/\max(\|f\|_{L^2}, \|g\|_{L^2})$, supplemented by the symmetric RMS-norm metric $d_{\rm rms}(f, g) \equiv \|f - g\|_{L^2}/\sqrt{(\|f\|_{L^2}^2 + \|g\|_{L^2}^2)/2}$, the symmetric worst-case ordered metric $d_{\min}(f, g) \equiv \max(\|f-g\|_{L^2}/\|f\|_{L^2}, \|f-g\|_{L^2}/\|g\|_{L^2}) = \|f - g\|_{L^2}/\min(\|f\|_{L^2}, \|g\|_{L^2})$, and the explicit Gaussian-reference deviation $\|f - f_{\rm gauss}\|_{L^2}/\|f_{\rm gauss}\|_{L^2}$.
- Shape-normalized distance: $\|\alpha^* f - g\|_{L^2}/\|g\|_{L^2} = \sqrt{1 - \cos^2\theta(f, g)}$ and $\|\alpha^* f - g\|_\infty/\|g\|_\infty$ with $\alpha^* = \langle f, g\rangle/\|f\|^2$ (strictly symmetric in $(f,g)$ and satisfying $\alpha^* > 0$ for all $n \ge 2$ models at $\sigma < R_D$ and all shape-scan pairs; only for `pion_monopole_s0` vs $p_{\rm BF}^{\rm NR}$, where $p_{\rm BF}^{\rm NR}(r) < 0$ for all $r > 0$, is $\langle f, g\rangle < 0$, so enforcing $\alpha \ge 0$ increases that shape error from $0.471$ to $1.000$).

### 5.1 Width Scan Summary (Gaussian Packet, $\mathbf{P}_0 = 0$)

#### Proton-like Spin-0 Tripole (`proton_tripole_s0`, $m R_D = 3.13$, window $[0.20, 1.89]\,R_D$)

| $\sigma/\bar\lambda_C$ | $\sigma/R_D$ | $\mathcal{R}_D$ | $p(0)$ [GeV$^4$] | $\sigma^2 p(0)$ [GeV$^2$] | $p$ vs $p_{\rm BF}^{\rm NR}$ ($L^2$/sh) | $p$ vs $p_{\rm BF}^{\rm rel}$ ($L^2$/sh) | $p$ vs sm. BF ($L^2$) | $p$ vs $p_{R\to 0}^{\rm reg}$ ($L^2$/sh) | $s$ vs $s_{\rm BF}^{\rm NR}$ ($L^2$/sh) | $s$ vs $s_{R\to 0}$ ($L^2$/sh) | Nodes [$r/R_D$] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $0.005$ | $0.0016$ | $0.0040$ | $-8.041$ | $-2.283\times 10^{-4}$ | $0.990 / 0.191$ | $0.989 / 0.300$ | $0.990$ | $0.001 / 0.001$ | $0.970 / 0.731$ | $0.001 / 0.001$ | $[0.036, 0.684]$ |
| $0.01$ | $0.0032$ | $0.0080$ | $-2.006$ | $-2.278\times 10^{-4}$ | $0.980 / 0.190$ | $0.977 / 0.299$ | $0.980$ | $0.004 / 0.002$ | $0.940 / 0.731$ | $0.003 / 0.002$ | $[0.052, 0.684]$ |
| $0.05$ | $0.0160$ | $0.0402$ | $-0.0747$ | $-2.122\times 10^{-4}$ | $0.907 / 0.152$ | $0.894 / 0.263$ | $0.907$ | $0.094 / 0.051$ | $0.765 / 0.711$ | $0.084 / 0.040$ | $[0.114, 0.685]$ |
| $0.10$ | $0.0319$ | $0.0813$ | $-0.0146$ | $-1.659\times 10^{-4}$ | $0.850 / 0.096$ | $0.827 / 0.180$ | $0.849$ | $0.307 / 0.188$ | $0.649 / 0.642$ | $0.292 / 0.159$ | $[0.150, 0.686]$ |
| $0.20$ | $0.0638$ | $0.1648$ | $-1.61\times 10^{-4}$ | $-7.32\times 10^{-6}$ | $0.799 / 0.164$ | $0.764 / 0.134$ | $0.795$ | $0.554 / 0.333$ | $0.432 / 0.398$ | $0.673 / 0.491$ | $[0.056, 0.690]$ |
| $0.35$ | $0.1117$ | $0.2860$ | $+2.19\times 10^{-3}$ | $+3.05\times 10^{-4}$ | $0.688 / 0.089$ | $0.635 / 0.082$ | $0.664$ | $0.591 / 0.274$ | $0.361 / 0.129$ | $0.879 / 0.756$ | $[0.706]$ |
| $0.50$ | $0.1595$ | $0.3948$ | $+2.13\times 10^{-3}$ | $+6.04\times 10^{-4}$ | $0.625 / 0.176$ | $0.551 / 0.068$ | $0.543$ | $0.661 / 0.353$ | $0.472 / 0.228$ | $0.943 / 0.857$ | $[0.744]$ |
| $1.00$ | $0.3190$ | $0.6494$ | $+9.69\times 10^{-4}$ | $+1.10\times 10^{-3}$ | $0.742 / 0.548$ | $0.669 / 0.441$ | $0.323$ | $0.883 / 0.658$ | $0.771 / 0.607$ | $0.991 / 0.958$ | $[0.950]$ |
| $2.00$ | $0.6381$ | $0.8580$ | $+1.83\times 10^{-4}$ | $+8.32\times 10^{-4}$ | $0.946 / 0.883$ | $0.926 / 0.838$ | $0.159$ | $0.987 / 0.902$ | $0.958 / 0.880$ | $0.999 / 0.992$ | $[1.417]$ |
| $5.00$ | $1.5952$ | $0.9716$ | $+5.62\times 10^{-6}$ | $+1.60\times 10^{-4}$ | $0.999 / 0.998$ | $0.999 / 0.995$ | $0.042$ | $1.000 / 0.994$ | $0.999 / 0.967$ | $1.000 / 0.999$ | $[]$ |

*(Corresponding $L^\infty$ errors for `proton_tripole_s0` track $L^2$: e.g., $p$ vs $p_{\rm BF}^{\rm NR}$ $L^\infty = 0.987$ at $0.005\bar\lambda_C$, $0.734$ at $0.35\bar\lambda_C$, $0.711$ at $0.5\bar\lambda_C$, $0.843$ at $1\bar\lambda_C$; shape $L^\infty = 0.263, 0.153, 0.260, 0.610$. Full 17-width tables for all 9 models are in `data/width_scan_summary.csv` and `data/results.json`.)*

#### Minimum Errors Across All $\sigma < R_D$ (All 9 Models, Gaussian)

| Model | $m R_D$ | $\min p$ vs $p_{\rm BF}^{\rm NR}$ ($L^2$ / shape) | $\min p$ vs $p_{\rm BF}^{\rm rel}$ ($L^2$ / shape) | $\min s$ vs $s_{\rm BF}^{\rm NR}$ ($L^2$ / shape) | Breit plateau? |
|---|---:|---:|---:|---:|---|
| `proton_tripole_s0` | $3.13$ | $0.625$ / $0.089$ | $0.551$ / $0.068$ | $0.361$ / $0.129$ | **No** |
| `proton_tripole_s12` | $3.13$ | $0.562$ / $0.059$ | $0.562$ / $0.059$ | $0.276$ / $0.174$ | **No** |
| `proton_dipole_s0` | $3.22$ | $0.559$ / $0.083$ | $0.518$ / $0.088$ | $0.417$ / $0.181$ | **No** |
| `pion_dipole_s0` | $0.57$ | $0.927$ / $0.110$ | $0.762$ / $0.178$ | $0.840$ / $0.185$ | **No** |
| `pion_dp_s0` | $0.61$ | $0.921$ / $0.127$ | $0.756$ / $0.186$ | $0.848$ / $0.160$ | **No** |
| `pion_monopole_s0` | $0.40$ | $1.000$ / $0.471$ | $0.602$ / $0.326$ | $0.937$ / $0.093$ | **No** |
| `pion_tripole_s0` | $0.57$ | $0.938$ / $0.142$ | $0.771$ / $0.177$ | $0.801$ / $0.220$ | **No** |
| `heavy_m10_tripole` | $42.43$ | $0.094$ / $0.014$ | $0.094$ / $0.015$ | $0.036$ / $0.021$ | Marginal ($\sigma \approx 2\text{--}4\bar\lambda_C$) |
| `heavy_m30_tripole` | $127.28$ | $0.022$ / $0.007$ | $0.022$ / $0.007$ | $0.029$ / $0.020$ | **Yes** ($\sigma \approx 2\text{--}13\bar\lambda_C$) |

Key qualitative checks:
- **Proton spin-0 vs spin-1/2 (ZAMF):** Very similar overall ($p$ vs $p_{\rm BF}$ min $L^2 = 0.625$ vs $0.562$; shear min $0.361$ vs $0.276$), with spin-1/2 slightly closer to Breit because the Dirac factor $E/m$ cancels $1/E$ in the Breit limit.
- **Pion monopole ($n=1$):** Never approaches $p_{R\to 0}$ (which diverges) and produces a **three-node** profile at $\sigma = 0.005\bar\lambda_C$ ($[0.021, 0.050, 0.320]\,R_D$) and $0.01\bar\lambda_C$ ($[0.058, 0.090, 0.330]\,R_D$).
- **Width-only uncertainty (Gaussian): unboundedness on $(0, 0.5\,R_D]$ vs bounded sub-hadronic intervals:**
  - **Unbounded magnitude spans on $(0, 0.5\,R_D]$:** Because hadronic peak pressure $p_{\max}(r \ge 0.2\,R_D)$, hadronic peak shear $s_{\max}(r \ge 0.2\,R_D)$, and $\mathcal{R}_D$ all vanish linearly in $\sigma/\bar\lambda_C$ as $\sigma \to 0^+$ (for $n \ge 2$ and finite-$\langle 1/P\rangle$ packets), any max/min ratio over an interval extending down to $\sigma \to 0^+$ is **unbounded** ($\propto 1/\sigma_{\min} \to \infty$), while the central pressure $p(0)$ flips sign and diverges as $-\sigma^{-2} \to -\infty$. Explicitly, the exact $R \to 0$ asymptotic slopes are $\mathcal{R}_D \sim \sqrt{2/\pi}\,(\sigma/\bar\lambda_C) = 0.7979\,\sigma/\bar\lambda_C$ (all models), with $(p_{\max}, s_{\max})/(\sigma/\bar\lambda_C) \to (1.412\times 10^{-2}, 1.451\times 10^{-1})\text{ GeV}^4$ (`proton_tripole_s0`/`s12`), $(1.551\times 10^{-2}, 1.666\times 10^{-1})\text{ GeV}^4$ (`proton_dipole_s0`), $(4.403\times 10^{-2}, 4.727\times 10^{-1})\text{ GeV}^4$ (`pion_dipole_s0`), $(3.741\times 10^{-2}, 4.066\times 10^{-1})\text{ GeV}^4$ (`pion_dp_s0`), and $(3.514\times 10^{-2}, 3.609\times 10^{-1})\text{ GeV}^4$ (`pion_tripole_s0`). Evaluating our solver directly at $\sigma = 0.001\bar\lambda_C$ confirms that the max/min ratio over $[0.001\bar\lambda_C, 0.5\,R_D]$ reaches **110.7×** (`proton_tripole_s0`), **141.3×** (`proton_tripole_s12`), **148.7×** (`proton_dipole_s0`), **21.5×** (`pion_dipole_s0`), **25.4×** (`pion_dp_s0`), and **16.6×** (`pion_tripole_s0`) for $p_{\max}$, and **999×**, **999×**, **1008×**, **293×**, **312×**, **293×** for $\mathcal{R}_D$ (both scaling $\propto 1/\sigma_{\min}$); for $s_{\max}$, the max/min ratio on $[0.001\bar\lambda_C, 0.5\,R_D]$ is **56.6×**, **64.2×**, **77.5×**, **54.8×**, **58.8×**, and **44.4×** (because the $+9|c_\infty|/(4\pi r^3)$ shear tail at $r = 0.2\,R_D$ gives a ~10× larger linear slope, $s_{\max}(\sigma)$ drops below $s_{\max}(0.5\,R_D)$ once $\sigma/\bar\lambda_C < 1.1\times 10^{-3}$ for `proton_tripole_s12`, $< 9.9\times 10^{-4}$ for `proton_tripole_s0`, $< 8.7\times 10^{-4}$ for `proton_dipole_s0`, and $< (3.1\text{--}3.9)\times 10^{-4}$ for the pion models, below which it likewise diverges $\propto 1/\sigma_{\min}$). Only the outer pressure node $r_0/R_D$ stays bounded over $(0, 0.5\,R_D]$: $[0.684, 1.212]$ (`proton_tripole_s0`), $[0.659, 1.183]$ (`proton_tripole_s12`), $[0.587, 1.172]$ (`proton_dipole_s0`), $[0.590, 1.185]$ (`pion_dipole_s0`), $[0.527, 1.161]$ (`pion_dp_s0`), and $[0.684, 1.222]$ (`pion_tripole_s0`).
  - **Bounded hadron-scale interval $\sigma \in [0.1\,R_D, 0.5\,R_D]$:** To quote finite, grid-independent width spreads across all six $n \ge 2$ light-hadron models, we select the two-sided interval $\sigma \in [0.1\,R_D, 0.5\,R_D]$: the upper bound $0.5\,R_D$ limits smearing to half the hadron slope radius, while the lower bound $0.1\,R_D$ is half the inner comparison radius $r_{\min} = 0.2\,R_D$, applies uniformly to both proton and pion (whereas the Compton-limited interval $[\bar\lambda_C, 0.5\,R_D]$ is empty for the pion since $\bar\lambda_C > R_D$), and keeps $p(0) > 0$ throughout for all five proton and pion dipole/double-pole models (`pion_tripole_s0` crosses $p(0)=0$ just inside near $0.12\,R_D$). Evaluated directly at the exact endpoints and a dense interior grid (`width_interval_summary` in `data/results.json`), the spans on $\sigma \in [0.1\,R_D, 0.5\,R_D]$ are:

| Model | $\sigma \in [0.1, 0.5]\,R_D$ ($\sigma/\bar\lambda_C$) | $\mathcal{R}_D$ span (ratio) | $p_{\max}(r \ge 0.2\,R_D)$ [GeV$^4$] (ratio) | $s_{\max}(r \ge 0.2\,R_D)$ [GeV$^4$] (ratio) | $p(0)$ [GeV$^4$] | Outer node $r_0/R_D$ |
|---|---:|---:|---:|---:|---:|---:|
| `proton_tripole_s0` | $[0.313, 1.567]$ | $[0.257, 0.797]$ (**3.10×**) | $[3.38\times 10^{-4}, 1.56\times 10^{-3}]$ (**4.62×**) | $[1.44\times 10^{-4}, 2.31\times 10^{-3}]$ (**16.01×**) | $[+3.65\times 10^{-4}, +2.25\times 10^{-3}]$ | $[0.701, 1.212]$ |
| `proton_tripole_s12` | $[0.313, 1.567]$ | $[0.257, 0.797]$ (**3.10×**) | $[3.78\times 10^{-4}, 2.00\times 10^{-3}]$ (**5.29×**) | $[1.61\times 10^{-4}, 3.04\times 10^{-3}]$ (**18.81×**) | $[+4.09\times 10^{-4}, +3.22\times 10^{-3}]$ | $[0.662, 1.183]$ |
| `proton_dipole_s0` | $[0.322, 1.609]$ | $[0.264, 0.804]$ (**3.05×**) | $[3.41\times 10^{-4}, 2.31\times 10^{-3}]$ (**6.77×**) | $[1.45\times 10^{-4}, 3.92\times 10^{-3}]$ (**27.03×**) | $[+3.71\times 10^{-4}, +5.11\times 10^{-3}]$ | $[0.593, 1.172]$ |
| `pion_dipole_s0` | $[0.057, 0.284]$ | $[0.0458, 0.234]$ (**5.11×**) | $[2.67\times 10^{-4}, 9.41\times 10^{-4}]$ (**3.53×**) | $[1.56\times 10^{-4}, 3.75\times 10^{-3}]$ (**24.09×**) | $[+2.89\times 10^{-4}, +1.49\times 10^{-3}]$ | $[0.656, 1.185]$ |
| `pion_dp_s0` | $[0.061, 0.303]$ | $[0.0488, 0.249]$ (**5.10×**) | $[2.24\times 10^{-4}, 9.45\times 10^{-4}]$ (**4.22×**) | $[1.28\times 10^{-4}, 3.52\times 10^{-3}]$ (**27.47×**) | $[+2.44\times 10^{-4}, +1.68\times 10^{-3}]$ | $[0.598, 1.161]$ |
| `pion_tripole_s0` | $[0.057, 0.284]$ | $[0.0458, 0.234]$ (**5.11×**) | $[2.37\times 10^{-4}, 5.79\times 10^{-4}]$ (**2.44×**) | $[1.42\times 10^{-4}, 2.48\times 10^{-3}]$ (**17.51×**) | $[-6.04\times 10^{-4}, +7.24\times 10^{-4}]$ | $[0.741, 1.222]$ |

  - **Proton Compton-limited interval $\sigma \in [\bar\lambda_C, 0.5\,R_D]$:** Even if one restricts the proton strictly above its reduced Compton wavelength ($\sigma/R_D \in [0.319, 0.500]$ for tripole, $[0.311, 0.500]$ for dipole), $p_{\max}$ still varies **2.49×** (`proton_tripole_s0`), **2.64×** (`proton_tripole_s12`), and **2.96×** (`proton_dipole_s0`); $s_{\max}$ varies **2.86×**, **3.03×**, and **3.46×**; $\mathcal{R}_D$ spans $[0.649, 0.797]$ (**1.23×** tripole) / $[0.649, 0.804]$ (**1.24×** dipole); and the outer node shifts over $[0.950, 1.212]\,R_D$ (spin-0 tripole), $[0.914, 1.183]\,R_D$ (spin-1/2 tripole), and $[0.875, 1.172]\,R_D$ (dipole). For all pion models, $[\bar\lambda_C, R_D]$ is empty ($\bar\lambda_C / R_D = 1.65\text{--}2.49 > 1$).

### 5.2 Packet-Shape Scan (7 Shapes Across Narrow, Intermediate, and Broad Widths)

Order-independent pairwise spreads across the **6 finite-$\langle R^2\rangle$ shapes** (`gauss`, `exp_r`, `exp_p`, `supergauss_p`, `compact_r`, `yukawa_r`) matched by RMS width $\sigma$ on $r \in [0.2\,R_D, \min(2.0\,R_D, 8/\Lambda)]$ ($[0.20, 1.89]\,R_D$ for proton tripole, $[0.20, 2.00]\,R_D$ for pion dipole). We take the symmetric larger-norm relative $L^2$ distance $d_{\max}(f, g) = \|f - g\|_{L^2}/\max(\|f\|_{L^2}, \|g\|_{L^2})$ as our primary unnormalized spread, and also report the symmetric worst-case ordered ratio $d_{\min}(f, g) = \|f - g\|_{L^2}/\min(\|f\|_{L^2}, \|g\|_{L^2})$, the explicit Gaussian-reference spread $\max_{\rm sh} \|f_{\rm sh} - f_{\rm gauss}\|_{L^2}/\|f_{\rm gauss}\|_{L^2}$, and the symmetric shape-only distance $\sqrt{1 - \cos^2\theta(f, g)}$ ($\cos\theta \ge 0.251 > 0$ for every pair):

| Model | $\sigma/\bar\lambda_C$ | $\sigma/R_D$ | $p$ $d_{\max}$ (pair) | $p$ $d_{\min}$ / vs Gauss | $p$ shape | $s$ $d_{\max}$ (pair) | $s$ $d_{\min}$ / vs Gauss | $s$ shape | `lorentz_r` vs Gauss ($p$ $L^2$/sh) |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|
| `proton_tripole_s0` | $0.02$ | $0.0064$ | **$0.230$** (`exp_p`, `sgp`) | $0.298$ / $0.178$ | $0.017$ | **$0.231$** (`exp_p`, `sgp`) | $0.299$ / $0.179$ | $0.014$ | $2.857 / 0.178$ |
| `proton_tripole_s0` | $0.10$ | $0.0319$ | **$0.144$** (`exp_p`, `yuk`) | $0.169$ / $0.129$ | $0.056$ | **$0.211$** (`gauss`, `yuk`) | $0.264$ / $0.211$ | $0.116$ | $0.889 / 0.196$ |
| `proton_tripole_s0` | $0.30$ | $0.0957$ | **$0.235$** (`exp_r`, `sgp`) | $0.305$ / $0.180$ | $0.076$ | **$0.365$** (`cmp`, `yuk`) | $0.371$ / $0.271$ | $0.361$ | $0.296 / 0.286$ |
| `proton_tripole_s0` | $1.00$ | $0.3190$ | **$0.321$** (`cmp`, `yuk`) | $0.362$ / $0.279$ | $0.315$ | **$0.680$** (`cmp`, `yuk`) | $1.077$ / $0.913$ | $0.672$ | $0.682 / 0.286$ |
| `proton_tripole_s0` | $3.00$ | $0.9571$ | **$0.923$** (`cmp`, `yuk`) | $3.588$ / $2.867$ | $0.909$ | **$0.972$** (`cmp`, `yuk`) | $13.144$ / $7.897$ | $0.910$ | $0.744 / 0.063$ |
| `pion_dipole_s0` | $0.01$ | $0.0176$ | **$0.230$** (`exp_p`, `sgp`) | $0.299$ / $0.181$ | $0.033$ | **$0.226$** (`exp_p`, `sgp`) | $0.292$ / $0.179$ | $0.024$ | $2.009 / 0.281$ |
| `pion_dipole_s0` | $0.05$ | $0.0879$ | **$0.579$** (`cmp`, `yuk`) | $0.902$ / $0.410$ | $0.572$ | **$0.359$** (`cmp`, `yuk`) | $0.394$ / $0.232$ | $0.358$ | $0.484 / 0.369$ |
| `pion_dipole_s0` | $0.15$ | $0.2637$ | **$0.246$** (`cmp`, `yuk`) | $0.303$ / $0.201$ | $0.176$ | **$0.797$** (`cmp`, `yuk`) | $1.449$ / $1.192$ | $0.795$ | $0.691 / 0.512$ |
| `pion_dipole_s0` | $0.30$ | $0.5274$ | **$0.581$** (`cmp`, `yuk`) | $0.624$ / $0.532$ | $0.570$ | **$0.929$** (`cmp`, `yuk`) | $3.163$ / $2.690$ | $0.925$ | $0.756 / 0.378$ |
| `pion_dipole_s0` | $1.00$ | $1.7581$ | **$0.960$** (`cmp`, `yuk`) | $7.031$ / $5.307$ | $0.933$ | **$0.999$** (`cmp`, `yuk`) | $205.375$ / $81.134$ | $0.968$ | $0.759 / 0.055$ |

*(Abbreviations: `sgp` = `supergauss_p`, `cmp` = `compact_r`, `yuk` = `yukawa_r`. Note that the last pion row, $\sigma = 1.00\bar\lambda_C = 1.758\,R_D$, lies above $R_D$ and serves as a broad-packet control; all five proton rows and the first four pion rows satisfy $\sigma < R_D$. RMS-norm spreads $d_{\rm rms}$, individual $L^2$ norms, and all maximizing pairs are stored in `data/results.json`.)*

Key findings:
- **Exact small-$\sigma$ shape universality check (excluding core $r < 0.2\,R_D$):** At $\sigma = 0.02\bar\lambda_C$ (proton) and $0.01\bar\lambda_C$ (pion), the 6 finite-$\langle R^2\rangle$ shapes collapse to **1.7% / 3.3%** shape error in $p$ and **1.4% / 2.4%** in $s$ around $T_{D,R\to 0}^{\rm reg}$, while their magnitudes still differ by **$d_{\max} = 23.0\%$** in $p$ and **$23.1\% / 22.6\%$** in $s$ ($d_{\min} = 29.8\%\text{--}29.9\%$, vs Gaussian $17.8\%\text{--}18.1\%$), approaching the exact $R \to 0$ analytic bounds between `exp_p` and `supergauss_p`: $d_{\max} \to 1 - 0.8164/1.0854 = \mathbf{24.8\%}$, $d_{\min} \to 1.0854/0.8164 - 1 = \mathbf{33.0\%}$, and $\max_{\rm sh}|\langle 1/P\rangle_{\rm sh}/\langle 1/P\rangle_{\rm gauss} - 1| = \mathbf{18.4\%}$ (`analytic_checks.json`).
- **Peak intermediate shape distortion and role of `yukawa_r`:** At `pion_dipole_s0` $\sigma = 0.05\bar\lambda_C = 0.088\,R_D$, the regularized $-\delta^{(3)}$ negative core reaches $r = 0.2\,R_D$ differently for each shape (`compact_r` has support radius $a = \sqrt{13}\sigma = 0.32\,R_D$, suppressing $p(0.2\,R_D)$ much more strongly than `exp_r`/`yukawa_r`), driving the pairwise shape spread to **57.2%** ($d_{\max} = \mathbf{57.9\%}$, $d_{\min} = \mathbf{90.2\%}$ for `exp_p` relative to `supergauss_p`, vs Gaussian **41.0%**) even though the packet RMS width is less than 9% of $R_D$. At broader widths ($\sigma = 3\bar\lambda_C = 0.957\,R_D$ proton; $\sigma = 1.0\bar\lambda_C = 1.758\,R_D$ pion), `yukawa_r` retains much larger norm in the hadronic window because its $e^{-R/a}/R$ cusp stays peaked near $r=0$ while smooth packets smear out, producing $d_{\max} = \mathbf{92.3\%}$ ($d_{\min} = \mathbf{358.8\%}$, `yukawa_r` relative to `compact_r`; vs Gaussian **286.7%**) in proton pressure and $d_{\max} = \mathbf{97.2\%}$ ($d_{\min} = \mathbf{1314\%}$) in proton shear. Crucially, the large spread is **not** an artifact of `yukawa_r`: restricting to the **5 smooth finite-$\Delta x\Delta p$ shapes** (excluding `yukawa_r`, stored in `max_pairwise_smooth_spread`) still yields $d_{\max} \in [\mathbf{11.4\%}, \mathbf{69.0\%}]$ (pressure) and $[\mathbf{10.4\%}, \mathbf{80.0\%}]$ (shear) across $\sigma < R_D$ for the proton ($d_{\min}$ up to **133.0%** / **315.3%**), and $d_{\max} \in [\mathbf{18.0\%}, \mathbf{57.0\%}]$ (pressure, peaking at $\sigma = 0.088\,R_D$) and $[\mathbf{22.6\%}, \mathbf{63.9\%}]$ (shear) across $\sigma < R_D$ for the pion ($d_{\min}$ up to **90.2%** / **105.4%**).
- **Pathological tails:** Because the finite-$m$ collinear threshold $-t_{\min}(k) = m^2/(k^2 - 1/4)$ cuts off the $k \to 1/2^+$ region at $O(m/\Lambda)$ rather than $1/(aq)$, `yukawa_r` has **no** $\ln q$ factor in its UV tail:
  $$K_p(q) \to \frac{C}{q^2}, \qquad K_s(q) \to \frac{3C}{q^2}, \qquad C = \frac{1}{6\pi a} \int_{1/2}^{\infty} \frac{dk}{(k^2 - 1/4)^{3/2}}\,I_{\rm tail}\!\left(\frac{m^2}{k^2 - 1/4}\right) < 0$$
  (for `proton_tripole_s0` at $\sigma = 0.02\bar\lambda_C$, $C = -0.5732\text{ GeV}^2$, matching $q^2 K_p = -0.5728\text{ GeV}^2$ and $K_s/K_p = 3.000000$ at $q = 12800\text{ GeV}$). Thus `yukawa_r` diverges as **$r^{-1}$** (not $r^{-2}$) at $r \to 0$ even at finite $\sigma$: $p(r) \sim C/(4\pi r)$ and $s(r) \sim +3|C|/(8\pi r)$. The reported finite values $p(0) = -813.1\text{ GeV}^4$ (`proton_tripole_s0`, $0.02\bar\lambda_C$) and $-1140.7\text{ GeV}^4$ (`pion_dipole_s0`, $0.01\bar\lambda_C$) are **linear momentum-cutoff values** $\approx C q_{\max}/(2\pi^2)$ at $q_{\max} = 600/\sigma$ (for proton tripole, $C q_{\max}/(2\pi^2) = -817.4\text{ GeV}^4$; for pion dipole, $C = -3.482\text{ GeV}^2$, with $q^2 K_p = -3.107$ at $q=12800\text{ GeV}$ and $-3.332$ at $q=10^5\text{ GeV}$ approaching $C$ more slowly because $m^2/(2\Lambda^2) = 0.0135$ is smaller). The $r > 0$ profiles remain accurate via the 1-term IBP tail correction. `lorentz_r` has $\langle 1/P\rangle = \infty$, breaking linear $\sigma$ scaling ($\mathcal{R}_D = 0.1312$ vs $0.0160$ at proton $\sigma=0.02\bar\lambda_C$) and retaining **17.8%–51.2%** shape error vs Gaussian for $\sigma \le 0.53\,R_D$ (dropping to **6.3%** at $\sigma = 0.96\,R_D$).

### 5.3 Boosted and Displaced Packets ($\mathbf{P}_0 = \gamma m v\,\hat{\mathbf{z}}$)

We test both (i) the unitarily Lorentz-boosted Gaussian $\phi_{\mathbf{v}}(\mathbf{p}) = \sqrt{\gamma(1 - v p_z/E_p)}\,\phi_0(\mathbf{p}_\perp, \gamma(p_z - v E_p))$ and (ii) the momentum-displaced spherical Gaussian $\phi(\mathbf{p}) = \phi_0(|\mathbf{p} - \mathbf{P}_0|)$, checking exact normalization (`norm_check = 1.000000` on all 22 runs).

| Model | Type | $\sigma_0/\bar\lambda_C$ | $\gamma$ | $T_D^{zz}(0)/T_D^{xx}(0)$ | $\langle z^2 p\rangle / \langle x^2 p\rangle$ | $p_{\rm 2D}$ vs sm. LF ($L^2$ / sh) | $\langle\gamma m/E_P\rangle$ | $p_{\rm 2D}$ vs resc. LF ($L^2$) | $r_\perp^2$ / LF$_{\rm resc}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `proton_tripole_s0` | `lorentz` | $2.00$ | $1.0$ | $+1.000$ | $+1.0000$ | $0.176 / 0.007$ | $0.9227$ | $0.107$ | $0.9065$ |
| `proton_tripole_s0` | `lorentz` | $2.00$ | $1.5$ | $+0.242$ | $+0.2322$ | $0.144 / 0.019$ | — | — | — |
| `proton_tripole_s0` | `lorentz` | $2.00$ | $2.0$ | $-0.819$ | $-0.0719$ | $0.133 / 0.023$ | — | — | — |
| `proton_tripole_s0` | `lorentz` | $2.00$ | $5.0$ | $-13.555$ | $-0.4282$ | $0.120 / 0.028$ | $0.9700$ | $0.094$ | $0.9953$ |
| `proton_tripole_s0` | `lorentz` | $2.00$ | $10.0$ | $-59.038$ | $-0.4819$ | $0.119 / 0.029$ | $0.9717$ | $0.094$ | $0.9988$ |
| `proton_tripole_s0` | `lorentz` | $0.25$ | $1.0$ | $+1.000$ | $+0.9922$ | $0.809 / 0.402$ | $0.3451$ | $0.500$ | $0.4637$ |
| `proton_tripole_s0` | `lorentz` | $0.25$ | $5.0$ | $-255.30$ | $-0.1744$ | $0.506 / 0.088$ | $0.5714$ | $0.152$ | $0.8801$ |
| `proton_tripole_s0` | `lorentz` | $0.25$ | $10.0$ | $-1058.6$ | $-0.3878$ | $0.474 / 0.130$ | $0.6014$ | $0.165$ | $0.9607$ |
| `pion_dipole_s0` | `lorentz` | $1.50$ | $1.0$ | $+1.009$ | $+1.0000$ | $0.310 / 0.002$ | $0.8775$ | $0.214$ | $0.8585$ |
| `pion_dipole_s0` | `lorentz` | $1.50$ | $10.0$ | $-62.067$ | $-0.4797$ | $0.260 / 0.006$ | $0.9534$ | $0.224$ | $0.9980$ |
| `pion_dipole_s0` | `lorentz` | $0.15$ | $1.0$ | $+1.000$ | $+0.9698$ | $0.920 / 0.066$ | $0.2230$ | $0.642$ | $0.4045$ |
| `pion_dipole_s0` | `lorentz` | $0.15$ | $10.0$ | $-209.31$ | $-0.3067$ | $0.808 / 0.285$ | $0.4581$ | $0.590$ | $0.9239$ |
| `proton_tripole_s0` | `displaced` | $1.00$ | $1.0$ | $+1.000$ | $+1.0000$ | $0.376 / 0.006$ | $1.000$ | $0.376$ | $0.6043$ |
| `proton_tripole_s0` | `displaced` | $1.00$ | $5.0$ | $-0.454$ | $-0.4146$ | $0.016 / 0.001$ | $1.000$ | $0.016$ | $0.9794$ |

Two exact Lorentz-covariance checks confirm the boosted solver:
1. **$T_D^{xx}(x,0,0)$ invariance:** For `proton_tripole_s0` ($\sigma_0 = 2\bar\lambda_C$), $T_D^{xx}(0,0,0) = +1.8311\times 10^{-4}\text{ GeV}^4$ is identical to 4+ digits across $\gamma = 1, 2, 10$ (and $+1.2979\times 10^{-3} \to +1.2966\times 10^{-3}$ at $\sigma_0 = 0.25\bar\lambda_C$).
2. **Exact origin boost law:** $T_D^{zz}(0;\mathbf{v})/T_D^{xx}(0;\mathbf{v}) = \gamma^2[1 + v^2 T_D^{00}(0;0)/p(0;0)]$. Independently computing rest-frame $T_D^{00}(0;0)/p(0;0) = -1.6064$ ($\sigma_0=2\bar\lambda_C$) and $-11.6904$ ($\sigma_0=0.25\bar\lambda_C$) predicts $-0.819$ / $-59.04$ (vs actual $-0.819$ / $-59.04$) and $-31.071$ / $-1057.35$ (vs actual $-31.100$ / $-1058.62$) at $\gamma = 2, 10$.
3. **Exact quadrupole sign flip:** In the pointlike / rest-frame-boosted limit at fixed $\mathbf{P}_0 = \gamma m v\,\hat{\mathbf{z}}$ (where $\gamma^2(1-v^2)=1$ cancels inside $\int x^2 T_D^{zz}$), $\int z^2 p / \int x^2 p = \frac{3}{2\gamma^2} - \frac{1}{2}$ (predicting $+1.000, +0.167, -0.125, -0.440, -0.485$ at $\gamma = 1, 1.5, 2, 5, 10$, matching broad proton $+1.0000, +0.2322, -0.0719, -0.4282, -0.4819$).

For **Lorentz-boosted** finite-$\sigma_0$ packets at $\gamma = 10$, even the $z$-integrated 2D transverse stress retains a $\langle \gamma m/E_P\rangle$ normalization factor (preserving the $r_\perp^2$ moment to $0.12\%$ broad proton, $0.20\%$ broad pion) plus a non-factorizable transverse broadening from $E_\pm$ inside $\phi_{\mathbf{v}}(\mathbf{p}_\pm)$ (pointwise ratio $p_{\rm 2D}/p_{\rm LF,smear} = 0.857$ at $b=0$ rising to $1.001$ at $b=0.94\,R_D$ for broad proton; rescaled $L^2 = 9.4\%$ broad proton, $22.4\%$ broad pion, $16.5\%$ narrow proton, $59.0\%$ narrow pion). By contrast, a displaced packet with fixed $\Delta p_z$ converges directly to $\frac{1}{\gamma}(\mathcal{P}_\perp * T_{D,\rm LF}^{ab})$ ($L^2 = 1.6\%$, shape $0.1\%$ at $\gamma=5$).

---

## 6. Numerical Convergence and Validation

Production parameters: `nP=48, nu=48, nq_base=120` for Gaussian/smooth packets (`nP=72, nu=56, nq_base=140` for `yukawa_r`/`exp_r`/`lorentz_r`, `nP=96` for `compact_r`); boosted grid `[n_kperp, n_kz, n_phi, nq_perp, nq_z] = [26, 36, 14, 30, 30]`. We use a 3-panel adaptive $\mu$-grid resolving $u = \sqrt{1-\mu^2} \sim \Lambda/q$, collinear kink-splitting at $P = q/2$ for Gaussian/super-Gaussian packets (eliminating $O(m\sigma)$ ripple that otherwise caused fake nodes at $\sigma/\bar\lambda_C \le 0.01$ in pion models), a strictly monotonic linear+log $q$-grid (preventing cubic-spline sliver ringing), cubic-spline Filon $j_0/j_2$ integration, and a 1-term integration-by-parts tail correction for algebraic-tail packets (`yukawa_r`, `exp_r`, `compact_r`, using the exact $C/q^2$ UV asymptotic proved in Sec. 5.2 for `yukawa_r`).

### 6.1 Quadrature Convergence (Relative Max Error vs `ultra` / `fine` Reference)

| Hard test case | Tier (`nP`, `nu`, `nq_base`) | $\max |p - p_{\rm ref}| / \|p_{\rm ref}\|_\infty$ | $r > 0$ only | $\max |s - s_{\rm ref}| / \|s_{\rm ref}\|_\infty$ |
|---|---|---:|---:|---:|
| `proton_gauss_narrow` ($\sigma=0.01\bar\lambda_C$) | `coarse` (24, 24, 60) | $8.07\times 10^{-5}$ | $1.87\times 10^{-6}$ | $2.11\times 10^{-5}$ |
| `proton_gauss_narrow` | `medium` (36, 36, 90) | $7.99\times 10^{-5}$ | $1.64\times 10^{-6}$ | $2.11\times 10^{-5}$ |
| `proton_gauss_narrow` | **`prod` (48, 48, 120)** | **$3.15\times 10^{-5}$** | **$1.36\times 10^{-5}$** | **$1.68\times 10^{-5}$** |
| `proton_gauss_narrow` | `fine` (72, 72, 180) | $2.69\times 10^{-6}$ | $2.49\times 10^{-7}$ | $9.32\times 10^{-8}$ |
| `pion_dipole_narrow` ($\sigma=0.01\bar\lambda_C$) | `coarse` (24, 24, 60) | $3.33\times 10^{-5}$ | $1.97\times 10^{-5}$ | $2.82\times 10^{-5}$ |
| `pion_dipole_narrow` | **`prod` (48, 48, 120)** | **$1.11\times 10^{-5}$** | **$7.07\times 10^{-6}$** | **$8.66\times 10^{-6}$** |
| `pion_dipole_narrow` | `fine` (72, 72, 180) | $1.33\times 10^{-6}$ | $6.99\times 10^{-7}$ | $1.25\times 10^{-6}$ |
| `proton_yukawa_mid` ($\sigma=0.3\bar\lambda_C$) | `coarse` (24, 24, 60) | $1.41\times 10^{-4}$ | $1.38\times 10^{-5}$ | $7.18\times 10^{-5}$ |
| `proton_yukawa_mid` | **`prod` (48, 48, 120)** | **$6.07\times 10^{-5}$** | **$1.87\times 10^{-5}$** | **$4.40\times 10^{-5}$** |
| `proton_yukawa_mid` | `fine` (72, 72, 180) | $1.29\times 10^{-5}$ | $9.78\times 10^{-6}$ | $1.68\times 10^{-5}$ |
| `pion_mono_mid` ($\sigma=0.2\bar\lambda_C$) | `coarse` (24, 24, 60) | $1.63\times 10^{-5}$ | $1.63\times 10^{-5}$ | $2.17\times 10^{-5}$ |
| `pion_mono_mid` | **`prod` (48, 48, 120)** | **$5.26\times 10^{-6}$** | **$5.25\times 10^{-6}$** | **$6.65\times 10^{-6}$** |
| `pion_mono_mid` | `fine` (72, 72, 180) | $6.86\times 10^{-7}$ | $6.84\times 10^{-7}$ | $9.38\times 10^{-7}$ |
| `proton_compact_mid` ($\sigma=0.3\bar\lambda_C$) | `coarse` (48, 24, 60) | $9.54\times 10^{-4}$ | $1.84\times 10^{-4}$ | $8.58\times 10^{-4}$ |
| `proton_compact_mid` | **`prod` (96, 48, 120)** | **$2.22\times 10^{-4}$** | **$3.85\times 10^{-5}$** | **$2.21\times 10^{-4}$** |
| `proton_compact_mid` | `fine` (144, 72, 180) | $2.69\times 10^{-4}$ | $6.55\times 10^{-5}$ | $1.89\times 10^{-4}$ |

Boost convergence (`proton_tripole_s0`, Lorentz boost, $\sigma_0 = 0.25\bar\lambda_C$, $\gamma = 10$):

| Tier `[n_kperp, n_kz, n_phi, nq_perp, nq_z]` | Norm check | `p2d` vs `fine` | `s2d` vs `fine` | `Tzz_x` vs `fine` |
|---|---:|---:|---:|---:|
| `coarse` `[18, 24, 10, 20, 20]` | $1.00000005$ | $2.76\times 10^{-3}$ | $6.65\times 10^{-3}$ | $3.62\times 10^{-3}$ |
| **`prod` `[26, 36, 14, 30, 30]`** | **$1.00000000$** | **$2.28\times 10^{-4}$** | **$6.85\times 10^{-4}$** | **$5.23\times 10^{-4}$** |
| `fine` `[36, 48, 18, 42, 42]` | $1.00000000$ | $0$ | $0$ | $0$ |

Independent validation of `breit_rel_ps` against `scipy.integrate.quad(..., weight='sin')` (with analytic $K_1$ subtraction for monopole): max relative error $4.36\times 10^{-7}$ (`proton_tripole_s0`), $4.02\times 10^{-5}$ (`pion_dipole_s0`), and $8.89\times 10^{-6}$ (`pion_monopole_s0`). Additional checks stored in `data/analytic_checks.json` confirm fine-resolution (`1.5×` nodes in $P, \mu, q$) convergence of the headline symmetric shape spreads to $\le 5.5\times 10^{-5}$ across `proton_tripole_s0` ($\sigma=3\bar\lambda_C$) and `pion_dipole_s0` ($\sigma=0.05, 0.3\bar\lambda_C$), exact permutation invariance of `pairwise_spread_summary`, `yukawa_r` cutoff independence ($q_{\max} = 600/\sigma$ vs $1200/\sigma$) to $\le 2.3\times 10^{-4}$ on the hadronic window, and width-interval endpoint accuracy to $\le 1.3\times 10^{-5}$ at $\sigma = 0.1, 0.5\,R_D$ ($\le 9.7\times 10^{-4}$ at $\sigma = 0.001\bar\lambda_C$).

---

## 7. Scope, Assumptions, and Limitations

1. **Isolation of $T_D^{ij}$:** Following the problem statement, we isolate the $D(t)$-generated stress $T_D^{ij}$. In the full physical expectation value $\langle \Phi | \hat T^{ij} | \Phi \rangle = T_A^{ij} + T_J^{ij} + T_D^{ij}$, the center-of-mass momentum-flux term $T_A^{ij}$ scales as $1/(m\sigma^2)$ (NR) or $1/\sigma$ (relativistic) and overwhelms $T_D^{ij}$ at small $\sigma$ — making the absence of a packet-independent 3D pressure even more severe in the full EMT.
2. **Neglect of electromagnetism:** Charged hadrons exhibit a QED $1/\sqrt{-t}$ divergence in $D(t)$ at small $t$ (see e.g. `2511.21916`), invalidating finite $D(0)$ sum rules; we neglect QED throughout.
3. **Spin-1/2 boost treatment:** Spin-averaged spin-1/2 is evaluated in the ZAMF ($\mathbf{P}_0 = 0$), where Wigner rotations are identically trivial; boosted calculations are performed for spin-0 only (where no spin Wigner rotation enters).
4. **Form-factor models:** We use realistic phenomenological multipole and double-pole forms (calibrated to lattice/meson-dominance scales, with $D(0) = -1$); we do not include logarithmic pQCD running at large $-t$ (e.g. $\alpha_s(t)/t$ or $\alpha_s(t)/t^2$). All $T_D^{ij}$ scale linearly in $D(0)$ (so proton $D(0) \approx -3$ to $-4$ rescales absolute $\text{GeV}^4$ values while leaving every ratio, node, and relative error unchanged).
5. **Equal-time slice $t_{\rm coord} = 0$:** All profiles are evaluated at the moment of tightest localization $t_{\rm coord} = 0$. For $t_{\rm coord} > 0$, wave-packet dispersion introduces further time dependence (cf. `2507.14388`).
6. **Window choice:** Distance metrics depend on the chosen hadronic window $r \in [0.2\,R_D, \min(2.0\,R_D, 8/\Lambda)]$; shrinking the lower cutoff below $0.2\,R_D$ increases errors substantially due to the $-\sigma^{-2}$ core and $+r^{-3}$ shear singularity, while raising it to $r_{\min} = 0.5\,R_D$ still leaves large symmetric shape spreads (`window_cutoff_sensitivity` in `data/analytic_checks.json`: $d_{\max} = 94.0\%$ proton pressure / $95.7\%$ shear at $\sigma = 3\bar\lambda_C$; $55.6\%$ pion pressure / $79.5\%$ shear at $\sigma = 0.3\bar\lambda_C$, while the intermediate core-driven pion spike at $\sigma = 0.05\bar\lambda_C$ drops from $73.0\%$ at $0.1\,R_D$ to $57.9\%$ at $0.2\,R_D$ and $18.2\%$ at $0.5\,R_D$).
7. **Single-particle states:** Only single-hadron on-shell eigenstates are included; pair-creation/vacuum-polarization effects for localization below $\bar\lambda_C$ are not modeled (matching the framework of `2211.09596` and `2210.03807`).

---

## 8. Reproduction Instructions

All code and compact numerical outputs live in this submission folder:
- `compute_stress.py` — full solver (conservation, 9-model width scan, two-sided width-interval & $\sigma \to 0^+$ summaries, 7-shape symmetric-spread scan, 22-run boost scan, convergence tables); writes `data/results.json` (1.5 MB) and `data/width_scan_summary.csv`. Runtime: ~5.6 min on 1 CPU core.
- `analytic_checks.py` — exact finite-$m$ sharp-core limits, monopole core sign reversal, Abel transform verification, $r^4$-moment check, boosted quadrupole check, shape constants (including exact $R \to 0$ symmetric spread bounds), `breit_rel_ps` quadrature check, width-interval endpoint convergence, fine-resolution headline shape-spread convergence, `yukawa_r` cutoff independence, and window-cutoff sensitivity; writes `data/analytic_checks.json`. Runtime: ~1 min on 1 CPU core.

Exact reproduction command (from the submission folder):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 compute_stress.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analytic_checks.py
```
