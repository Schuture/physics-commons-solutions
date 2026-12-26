# PC-014272: Logarithmic Overlap at Polymer Maximum Drag Reduction (MDR)

**Verdict:** `partial`  
**Scope:** Exact Mean-Momentum-Balance (MMB) asymptotic dichotomy theorem for smooth pipe and plane channel flow (zero data assumptions), exact pipe/channel friction-factor laws across all competing 2025 MDR model classes, exact algebraic/dimensional audits of Serafini et al. (2025) [`arXiv:2503.13168v1`] and Bos et al. (2025) [`arXiv:2508.15349v1`], clean secondary vector extraction and cross-calibration audit of Owolabi et al. (2017) and Virk et al. (1970) from `arXiv:2508.15349v1`, quantitative model discrimination (AICc/BIC, curvature tests, split-range tertiles, Huber robustness, profile-likelihood CIs, bootstrap CIs including PDF digitization noise), and exact minimum-$Re_\tau$ / $(R_b f^{1/2})$ discriminability bounds.  
**What is NOT resolved:** Whether actual viscoelastic polymer turbulence along the MDR plateau as $Re_\tau \to \infty$ obeys inner-scaled effective viscosity ($\mu_p/\mu_0 \sim \alpha^+ y^+$), a weak power law ($0 < \Gamma \lesssim 0.13$), or a non-trivial Reynolds/polymer stress cancellation — settling that requires high-$Re_\tau$ viscoelastic DNS or primary open high-$Re_\tau$ experimental MDR velocity tables beyond our compute/data access.

---

## 1. Exact Mean-Momentum-Balance (MMB) Asymptotic Dichotomy Theorem

### 1.1 Exact Setup (Smooth Pipe and Plane Channel)

Consider stationary, fully developed, incompressible, pressure-driven flow of a dilute polymer solution in either:
- a smooth circular **pipe** of radius $R$ ($y = R - r$, $Y = y/R \in [0,1]$, $\tau_w = -(R/2)\,dp/dz$), or
- a smooth parallel **plane channel** of half-height $R = h$ ($y$ = distance from nearest wall, $Y = y/h \in [0,1]$, $\tau_w = -h\,dp/dx$).

Define solvent friction velocity $u_\tau = \sqrt{\tau_w/\rho}$, wall length $l_* = \nu_0/u_\tau$ ($\nu_0 = \mu_0/\rho$), friction Reynolds number $Re_\tau = u_\tau R/\nu_0$, $y^+ = y/l_* = Re_\tau Y$, $U^+ = U/u_\tau$, Reynolds shear stress $r(y; Re_\tau) = \langle -u'v'\rangle/u_\tau^2$ (pipe: $\langle -u'_z u'_r\rangle/u_\tau^2$), and mean polymer shear stress $p_s(y; Re_\tau) = \tau_p(y)/\tau_w$. Exact streamwise integration of the mean momentum equation yields the **same** normalized balance in both geometries:
$$\frac{dU^+}{dy^+} + r(y; Re_\tau) + p_s(y; Re_\tau) = 1 - Y. \tag{1}$$
Wherever $dU^+/dy^+ > 0$, define the effective polymer viscosity ratio $\eta_p(y; Re_\tau) \equiv \mu_p(y)/\mu_0 = p_s(y; Re_\tau)/(dU^+/dy^+)$ (with $1 + \eta_p > 0$ whenever $1 - Y - r > 0$). Eq. (1) becomes
$$\bigl[1 + \eta_p(y; Re_\tau)\bigr]\frac{dU^+}{dy^+} = 1 - Y - r(y; Re_\tau), \tag{2}$$
and the logarithmic diagnostic indicator function $\Xi(y; Re_\tau) \equiv (y/u_\tau)\,dU/dy = y^+\,dU^+/dy^+$ satisfies the exact identities
$$\Xi(y; Re_\tau) = y^+\bigl[1 - Y - r(y; Re_\tau) - p_s(y; Re_\tau)\bigr] = \frac{y^+\bigl[1 - Y - r(y; Re_\tau)\bigr]}{1 + \eta_p(y; Re_\tau)} = \frac{Re_\tau Y\bigl[1 - Y - r(y; Re_\tau)\bigr]}{1 + \eta_p(y; Re_\tau)}. \tag{3}$$

We examine convergence $\sup_{y \in I(Re_\tau)} |\Xi(y; Re_\tau) - A| \to 0$ to a finite nonzero plateau $A > 0$ as $Re_\tau \to \infty$ under all three standard definitions of a growing overlap interval $I(Re_\tau) = [y_1^+(Re_\tau), y_2^+(Re_\tau)] \subset (0, Re_\tau)$ (equivalently $[Y_1, Y_2]$, $Y_i = y_i^+/Re_\tau$):
- **Def. (I) [Strict matched-asymptotics overlap]:** $y_1^+(Re_\tau) \to \infty$, $Y_2(Re_\tau) \to 0$, and $y_2^+/y_1^+ = Y_2/Y_1 \to \infty$.
- **Def. (II) [Fixed inner cutoff]:** $y_1^+ = c_1 > 0$ fixed, $y_2^+(Re_\tau) \to \infty$, $Y_2(Re_\tau) \to 0$.
- **Def. (III) [Outer band]:** $0 < Y_1 < Y_2 < 1$ fixed (for the half-open variant $Y_1 \to 0, Y_2 = c_2 \in (0,1)$ fixed, the outer-band constraint below holds at every fixed $Y \in (0, c_2]$ rather than uniformly as $Y_1 \to 0$).

### 1.2 Theorem 1 (Exact Necessary and Sufficient Conditions)

Let $A \in (0, \infty)$ be fixed. Along any sequence of smooth pipe or channel states indexed by $Re_\tau \to \infty$:

1. **Universal (closure-free) criterion.** For any interval sequence $I(Re_\tau) \subset (0, Re_\tau)$,
   $$\sup_{y \in I(Re_\tau)} |\Xi(y; Re_\tau) - A| \to 0 \iff \sup_{y \in I(Re_\tau)} \Bigl|y^+\bigl[1 - Y - r(y; Re_\tau) - p_s(y; Re_\tau)\bigr] - A\Bigr| \to 0. \tag{4}$$
   - Under **Def. (I)** ($y_1^+ \to \infty, Y_2 \to 0$), Eq. (4) is equivalent to
     $$r(y; Re_\tau) + p_s(y; Re_\tau) = 1 - Y - \frac{A + o(1)}{y^+} \quad \text{uniformly on } I(Re_\tau), \tag{5}$$
     so total non-solvent shear stress approaches $1$ with viscous stress fraction $dU^+/dy^+ = (A + o(1))/y^+ \to 0$.
   - Under **Def. (II)** ($y_1^+ = c_1$ fixed), strict uniform convergence forces $r(c_1) + p_s(c_1) \to 1 - A/c_1$, which is **impossible** with nonnegative stresses if $c_1 < A$ (for Virk $A = 11.7$, requires $c_1 \ge 11.7$) and forbids a smooth viscous sublayer transition on $[c_1, y_2^+]$ unless $r + p_s$ switches sharply at $y^+ = A$ (when $r=0$, requires $\eta_p(y^+) \to y^+/A - 1$, vanishing at $y^+ = A$). The relaxed $\varepsilon$-plateau version ($\sup_I |\Xi - A| \le \varepsilon$ on $[c_1(\varepsilon), y_2^+(Re_\tau)]$ with $c_1(\varepsilon) \to \infty$ as $\varepsilon \to 0$) reduces to Def. (I).
   - Under **Def. (III)** ($0 < Y_1 < Y_2 < 1$ fixed), Eq. (4) requires $1 - Y - r - p_s = (A + o(1))/(Re_\tau Y)$, i.e. exact $O(Re_\tau^{-1})$ fine-tuned cancellation of the macroscopic $O(1)$ linear stress drop $1 - Y$ across the entire outer band (in the variant $Y_1 \to 0, Y_2 = c_2$ fixed, this $O(Re_\tau^{-1})$ cancellation is forced on every compact subinterval $[Y_a, c_2] \subset (0, c_2]$).

2. **Effective-viscosity criterion.** Assuming $1 + \eta_p > 0$ and $1 - Y - r > 0$ on $I(Re_\tau)$,
   $$\sup_{y \in I(Re_\tau)} |\Xi(y; Re_\tau) - A| \to 0 \iff \eta_p(y; Re_\tau) = \frac{1 + o(1)}{A}\, y^+\bigl[1 - Y - r(y; Re_\tau)\bigr] - 1 \quad \text{uniformly on } I(Re_\tau). \tag{6}$$
   Under **Def. (I)**:
   - **(2a) Negligible Reynolds stress** ($\sup_I |r| \to 0$): $\Xi \to A$ uniformly on $I$ **if and only if**
     $$\sup_{y \in I(Re_\tau)} \left|\frac{\eta_p(y; Re_\tau)}{y^+} - \frac{1}{A}\right| \to 0. \tag{7}$$
     Thus $\mu_p/\mu_0$ must be asymptotically **inner-scaled linear** $\mu_p/\mu_0 \sim (1/A)\,y^+ = (Re_\tau/A)\,Y$, diverging as $\eta_p(y_2^+) \sim y_2^+/A \to \infty$ across the overlap layer (and as $\Theta(Re_\tau)$ at any fixed small $Y$). *(Prior art note: deriving Virk's MDR log law from a linear effective viscosity $\nu_{\mathrm{eff}}(y) \propto y^+$ inside the mean momentum balance was established by L'vov et al. 2004, Benzi et al. 2005 [`arXiv:nlin/0505010`], and Procaccia, L'vov & Benzi 2008 [*RMP* 80, 225, `arXiv:nlin/0702034`, Sec. III Eqs. 3.19–3.26, yielding $V^+ \approx 12\ln y^+ - 17.8$ at the $W^+ \to 0$ edge with $\alpha_m = 1/(2\delta^+), \delta^+ \approx 6$]; the new result here is the exact **necessary-and-sufficient** dichotomy across Defs. I–III, the $r \neq 0$ cancellation classification including the $a > 0$ sublinear loophole, the closed-form Class 1/2/3 pipe/channel friction laws, and the audits below.)*
   - **(2b) Non-negligible Reynolds stress** ($r \not\to 0$): Defining the eddy viscosity $\eta_t \equiv r/(dU^+/dy^+)$, Eq. (2) reads $[1 + \eta_p + \eta_t]\,dU^+/dy^+ = 1 - Y$, so $\Xi \to A$ uniformly on $I$ **if and only if** $\sup_I |(\eta_p + \eta_t)/y^+ - 1/A| \to 0$ (equivalently, $\eta_p / [y^+(1 - r)] \to 1/A$ whenever $1 - r$ stays bounded away from $0$).

3. **General power-law scaling & Reynolds-stress cancellation corollary.** Suppose on $I(Re_\tau)$ satisfying Def. (I), $\eta_p \sim c_p Re_\tau^\beta Y^\gamma$ ($c_p > 0$) and $1 - r \sim c_r Y^a$ ($c_r > 0$, $a \ge 0$, with $1 - Y - r \sim \tilde{c}_r Y^a$, $\tilde{c}_r > 0$ — note $\tilde{c}_r = c_r$ if $a < 1$, $\tilde{c}_r = c_r - 1 > 0$ if $a = 1$, and $a > 1$ is excluded since $1-Y-r > 0$ forces $c_r Y^a \ge Y$).
   - **If $\eta_p = O(1)$** on $I$: $\Xi = \Theta(y^+ Y^a) = \Theta(Re_\tau Y^{1+a})$. Convergence to $A \in (0,\infty)$ is possible only if $1 - Y - r \sim A/y^+$ (the Newtonian-inertial limit where Reynolds stress carries $1 - Y - A/y^+$ and $\mu_p/\mu_0 = o(1)$, or $\eta_p = \text{const}$ rescales $A$).
   - **If $\eta_p \gg 1$** uniformly on $I$:
     $$\Xi(y; Re_\tau) \sim \frac{\tilde{c}_r}{c_p}\, Re_\tau^{1-\beta}\, Y^{1+a-\gamma}. \tag{8}$$
     Because $Y_2/Y_1 = y_2^+/y_1^+ \to \infty$, $\Xi \to A \in (0,\infty)$ uniformly on $I$ **if and only if**:
     $$\gamma = 1 + a, \qquad \beta = 1, \qquad A = \frac{\tilde{c}_r}{c_p}, \quad \text{i.e., } \eta_p \sim c_p\, Re_\tau Y^{1+a} = c_p\, y^+ Y^a. \tag{9}$$
   - **Consequences for all key cancellation pairs:**
     - **Case $a = 0$ ($r \to r_0 \in [0,1)$, $\tilde{c}_r = 1 - r_0$):** Forces $\beta = \gamma = 1$, i.e. inner-scaled linear $\eta_p \sim \frac{1-r_0}{A} y^+$. If $r_0$ increases while $\eta_p$ drops proportionally by $(1 - r_0)$ (as seen qualitatively at $Re_\tau = 310$ between $N = 1.1\times 10^9$ and $N = 9.0\times 10^8$ in Serafini et al. 2025 Fig. 3), $\Xi$ stays unchanged.
     - **Case $a \in (0, 1]$ (non-trivial loophole with $r \to 1$ as $Y \to 0$):** $\eta_p \sim c_p y^+ Y^a$ is **sublinear** in $y^+$ at fixed $Y$ yet **still** yields an exact plateau $\Xi \to \tilde{c}_r/c_p$ on $Re_\tau^{a/(1+a)} \ll y^+ \ll Re_\tau$! Explicit verified example ($a=1, \tilde{c}_r = 1, c_p = 1/A$): $1 - r = 2Y$ ($0 \le r \le 1$ on $Y \le 1/2$), $\eta_p = y^+ Y / A = Re_\tau Y^2/A$ gives $U^+(Y) = (A/2)\ln(1 + Re_\tau Y^2/A)$ and $\Xi = Re_\tau Y^2/(1 + Re_\tau Y^2/A) \to A$ uniformly on $Y_1 \gg Re_\tau^{-1/2}, Y_2 \to 0$ (e.g. $Y_1 = Re_\tau^{-1/4}, Y_2 = Re_\tau^{-1/8}$ gives $Y_2/Y_1 = Re_\tau^{1/8} \to \infty$), with pipe friction law $f^{-1/2} \sim \frac{A}{2\sqrt{2}}\ln Re_\tau$ (half the Virk slope; in general $\frac{A}{(a+1)\sqrt{2}}\ln Re_\tau$). Note that this loophole requires $r \to 1$ near the inner edge, unlike reported MDR profiles where $r$ is suppressed ($r \lesssim 0.2$).
     - **Naive mismatch $1 - r \sim c_r Y^\delta$ vs $\eta_p \sim c_p y^{+\delta}$ ($\delta > 0$, same $\delta$):** Gives $\Xi \sim (c_r/c_p)\,Re_\tau^{1-\delta} Y$ — **NO plateau** (linear in $Y$, and scales as $Re_\tau^{1-\delta}$).
     - **Fixed-$Re_\tau$ pseudo-plateau mismatch $1 - r \sim c_r Y^a$ vs $\eta_p \sim c_p y^{+(1+a)}$ ($a > 0$):** Gives $\Xi \sim (c_r/c_p)\,Re_\tau^{-a}$ — **flat in $y$** at any fixed $Re_\tau$, but its height **collapses to $0$** as $Re_\tau \to \infty$!
   - **Elastic shear-stress peak at $y_e^+ = c_e Re_\tau^{1/2}$** (conditional on the abstract of Cheng et al. 2026, `arXiv:2604.21243`, 2D channel EIT — full text not opened; no amplitude scaling of $1 - p_s(y_e)$ is stated in the abstract): At $y = y_e$ ($Y_e = c_e Re_\tau^{-1/2}$), Eq. (3) enforces $\Xi(y_e) = c_e Re_\tau^{1/2}[1 - r(y_e) - p_s(y_e) - c_e Re_\tau^{-1/2}]$. Thus $\Xi(y_e) \to A$ **iff** $1 - r(y_e) - p_s(y_e) = (A/c_e + 1 + o(1))\,Re_\tau^{-1/2}$ (mirroring the Newtonian mesolayer peak). If $\eta_p = g(y^+/y_e^+) \sim c_p Re_\tau^\alpha (y^+/y_e^+)^\gamma$ with $r \to 0$, Eq. (9) forces $\gamma = 1$ and $\alpha = 1/2$, i.e. $\eta_p(y_e) \sim (c_e/A) Re_\tau^{1/2}$.

*Proof.* All statements follow directly by algebraic rearrangement of Eqs. (1)–(3) and uniform bounds on $I(Re_\tau)$: in (3), $\sup_I |Y_2/Y_1| \to \infty$ ensures that any non-zero exponent $1 + a - \gamma \neq 0$ makes $Y^{1+a-\gamma}$ vary by an unbounded factor across $I$, forcing $\gamma = 1 + a$, after which $Re_\tau^{1-\beta} \to A c_p/\tilde{c}_r \in (0,\infty)$ forces $\beta = 1$ and $A = \tilde{c}_r/c_p$. $\square$

---

### 1.3 Classification of Competing 2025 Models & Exact Pipe / Channel Friction-Factor Laws

Throughout, Fanning friction factor is $f = 2(u_\tau/U_b)^2$, so $f^{-1/2} = (U_b/u_\tau)/\sqrt{2}$, with
$$U_b/u_\tau = \begin{cases} 2\int_0^1 (1-Y)\,U^+(Y)\,dY & \text{(pipe, } x \equiv Re_b f^{1/2} = \sqrt{8}\,Re_\tau,\ Re_b = 2R U_b/\nu_0\text{)}, \\ \int_0^1 U^+(Y)\,dY & \text{(channel, } x_{2h} \equiv Re_{2h} f^{1/2} = \sqrt{8}\,Re_\tau,\ Re_{D_h} = 4h U_b/\nu_0 = 2 Re_{2h}\text{)}. \end{cases}$$
All closed forms and limits below are verified symbolically in SymPy (`theory_verify.py` → `theory_verification.json`).

#### Class 1: Outer-scaled linear viscosity (Serafini et al. 2025 DNS fit: $\eta_p = R_\alpha Y$, $R_\alpha = 11$, $r = 0$)
- **Velocity & indicator:** $U^+(Y) = \frac{Re_\tau}{R_\alpha}\bigl[\frac{1+R_\alpha}{R_\alpha}\ln(1+R_\alpha Y) - Y\bigr]$ (valid in both pipe and channel).
  $$\Xi(Y) = \frac{Re_\tau Y(1-Y)}{1 + R_\alpha Y}, \qquad \max_{Y\in(0,1)} \Xi(Y) = \frac{Re_\tau}{(\sqrt{1+R_\alpha}+1)^2} \quad \text{at } Y_* = \frac{1}{\sqrt{1+R_\alpha}+1}.$$
  **NO plateau** under Def. (I), (II), or (III): $\Xi_{\max} = \Theta(Re_\tau) \to \infty$.
  - For $R_\alpha = 11$: $Y_* = 0.2240$, $\Xi_{\max} = 0.05018\,Re_\tau$. At Serafini's DNS $Re_\tau = 310$, $\Xi_{\max} = \mathbf{15.56}$ (and $U^+(100) = 37.48$ vs Virk $36.88$, $f^{-1/2} = 23.06$ vs Virk $23.52$, ratio $0.981$!), explaining quantitatively why $R_\alpha = 11$ masquerades near Virk at $Re_\tau = 310$. Already at $Re_\tau = 500$, $\Xi_{\max} = 25.09$ and $f^{-1/2} = 37.19$ (ratio $1.354$ vs Virk); at $Re_\tau = 1000$, $\Xi_{\max} = 50.18$ and $f^{-1/2} = 74.39$ (ratio $2.242$); at $Re_\tau = 1500$, $f^{-1/2} = 111.58$ (ratio $3.055$).
- **Exact friction-factor laws** ($f^{-1/2} = \frac{Re_\tau}{\sqrt{2}}\,C_{\mathrm{geom}}(R_\alpha) = \frac{x}{4}\,C_{\mathrm{geom}}(R_\alpha)$, implying laminar scaling $f Re_b = \text{const}$):
  $$C_{\mathrm{pipe}}(R_\alpha) = \frac{(1+R_\alpha)^3\ln(1+R_\alpha) - R_\alpha(1+R_\alpha)(1 + \tfrac{3}{2}R_\alpha) - \tfrac{1}{3}R_\alpha^3}{R_\alpha^4},$$
  $$C_{\mathrm{chan}}(R_\alpha) = \frac{(1+R_\alpha)^2\ln(1+R_\alpha) - R_\alpha(1 + \tfrac{3}{2}R_\alpha)}{R_\alpha^3}.$$
  **Checks:** As $R_\alpha \to 0$, $C_{\mathrm{pipe}} = \frac{1}{4} - \frac{R_\alpha}{20} + \frac{R_\alpha^2}{60} - \frac{R_\alpha^3}{140} + O(R_\alpha^4)$ (laminar Poiseuille $f Re_b = 4/C_{\mathrm{pipe}}(0) = 16.0$) and $C_{\mathrm{chan}} = \frac{1}{3} - \frac{R_\alpha}{12} + \frac{R_\alpha^2}{30} - \frac{R_\alpha^3}{60} + O(R_\alpha^4)$ (laminar Poiseuille $f Re_{2h} = 12.0$, $f Re_{D_h} = 24.0$). At $R_\alpha = 11$: $C_{\mathrm{pipe}}(11) = 0.10520$ ($f Re_b = 38.02$), $C_{\mathrm{chan}}(11) = 0.12421$ ($f Re_{D_h} = 64.41$). As $R_\alpha \to \infty$: $R_\alpha C_{\mathrm{pipe}} - \ln R_\alpha \to -11/6$, $R_\alpha C_{\mathrm{chan}} - \ln R_\alpha \to -3/2$.

#### Class 2: Inner-scaled linear viscosity ($\eta_p = \alpha^+ y^+$, i.e. $R_\alpha = \alpha^+ Re_\tau \to \infty$, $r = 0$)
- **Velocity & plateau:** $\Xi(y^+) = \frac{y^+(1 - Y)}{1 + \alpha^+ y^+} \to A = 1/\alpha^+$ uniformly on Def. (I). Exact finite-$Re_\tau$ error decomposition:
  $$\Xi(y^+) - \frac{1}{\alpha^+} = -\frac{1}{\alpha^+(1+\alpha^+ y^+)} - \frac{Y}{\alpha^+} + \frac{Y}{\alpha^+(1+\alpha^+ y^+)}.$$
  Minimum $Re_\tau$ for $|\Xi - A|/A \le \varepsilon$ on a **single point** ($Re_\tau \ge 4(1-\varepsilon)/(\varepsilon^2 \alpha^+)$) and across **1 decade** $y_2^+/y_1^+ = 10$ ($Re_\tau \ge 121(1-\varepsilon)/(10\varepsilon^2\alpha^+)$) at Virk's $\alpha^+ = 1/11.7$:
  - $\varepsilon = 0.10$: exists at $Re_\tau \ge 4{,}212$; 1 decade at $Re_\tau \ge \mathbf{12{,}741}$.
  - $\varepsilon = 0.05$: exists at $Re_\tau \ge 17{,}784$; 1 decade at $Re_\tau \ge \mathbf{53{,}797}$.
  - $\varepsilon = 0.02$: exists at $Re_\tau \ge 114{,}660$; 1 decade at $Re_\tau \ge \mathbf{346{,}847}$.
  - $\varepsilon = 0.01$: exists at $Re_\tau \ge 463{,}320$; 1 decade at $Re_\tau \ge \mathbf{1{,}401{,}543}$.
  *(Shifted continuous Virk viscosity $\mu_{\mathrm{eff}}/\mu_0 = \max(1, y^+/\delta^+)$ with $\delta^+ = 11.7, r=0$ gives $\Xi = \delta^+(1-Y)$ for $y^+ \ge \delta^+$, requiring only $Re_\tau \ge 117/\varepsilon$ for a 1-decade plateau $[11.7, 117]$, i.e. $Re_\tau \ge 1{,}170$ for $\varepsilon=0.10$ and $2{,}340$ for $\varepsilon=0.05$.)*
- **Exact friction-factor laws** ($R_\alpha = \alpha^+ Re_\tau$ plugged into $C_{\mathrm{pipe}}, C_{\mathrm{chan}}$):
  - **Pipe** ($x = \sqrt{8}\,Re_\tau$): $f^{-1/2} = \frac{1}{\alpha^+\sqrt{2}}\bigl[\ln(\alpha^+ x/\sqrt{8}) - \tfrac{11}{6}\bigr] + o(1) = \Theta(\ln Re_b)$, i.e. $f = \Theta((\ln Re_b)^{-2})$.
  - **Channel** ($x_{2h} = \sqrt{8}\,Re_\tau$): $f^{-1/2} = \frac{1}{\alpha^+\sqrt{2}}\bigl[\ln(\alpha^+ x_{2h}/\sqrt{8}) - \tfrac{3}{2}\bigr] + o(1)$.
  - **Pipe-to-channel offset at matched $Re_\tau$:** $f_{\mathrm{chan}}^{-1/2} - f_{\mathrm{pipe}}^{-1/2} = \frac{A}{3\sqrt{2}} = +2.76$ (for $A = 11.7$, retaining $-AY$ from $1-Y$) vs $\frac{A}{2\sqrt{2}} = +4.14$ (pure log without $-AY$).
  - **Virk empirical relation check** ($U^+ = 11.7\ln y^+ - 17.0$): pure log gives $f^{-1/2} = \frac{11.7\ln 10}{\sqrt{2}}\log_{10} x + \frac{11.7(-\ln\sqrt{8} - 3/2) - 17.0}{\sqrt{2}} = \mathbf{19.05\log_{10} x - 33.03}$ (vs Virk's empirical $19.0\log_{10} x - 32.4$). Retaining $1-Y$ shifts the intercept to $-35.79$ (or $-35.84$ for the continuous shifted model $\mu_{\mathrm{eff}}/\mu_0 = \max(1, y^+/\delta^+)$ with $\delta^+ = 11.7$ and $B = \delta^+(1 - \ln \delta^+) = -17.08$, where the exact inner profile $U^+_{\mathrm{lo}} = y^+ - y^{+2}/(2Re_\tau)$ gives exact finite-$Re_\tau$ $f^{-1/2}$ remainders $+\frac{3\sqrt{2}}{4}\frac{\delta^{+2}}{Re_\tau} - \frac{\sqrt{2}}{4}\frac{\delta^{+3}}{Re_\tau^2} + \frac{\sqrt{2}}{24}\frac{\delta^{+4}}{Re_\tau^3}$ [leading $+145.19/Re_\tau$] for pipe and $+\frac{\sqrt{2}}{2}\frac{\delta^{+2}}{Re_\tau} - \frac{\sqrt{2}}{12}\frac{\delta^{+3}}{Re_\tau^2}$ [leading $+96.80/Re_\tau$] for channel; without the $-y^{+2}/(2Re_\tau)$ sublayer term, pure $U^+=y^+$ with no $-AY$ gives leading $+\frac{\sqrt{2}}{2}\frac{\delta^{+2}}{Re_\tau} = +96.80/Re_\tau$ for pipe).
- **Exact audit of Serafini et al. (2025) [`arXiv:2503.13168v1`, `mdr.tex`] Eqs. (6)–(13):**
  1. Above Eq. (6), they report $\mu_p/\mu_0 \simeq 11\,y/R$ (outer-scaled $\alpha = 11/R$, $R_\alpha = 11$), yet below Eq. (7) set $R=1$ ("$\alpha = 11$") while `viscosity.png` plots a dash-dot line labeled `$11\,y$` hitting $\mu_p/\mu_0 \approx 7.6$ at $y^+ = 200$ (vs $11\times 200/310 = 7.10$). In Eqs. (11)–(13), recovering a log law in wall units requires $R_\alpha = \alpha^+ Re_\tau \gg 1$ (inner scaling), NOT $R_\alpha = 11$.
  2. In Eq. (10) (`\label{eq:mdrvd}`), integrating $\mu_0(1+\alpha y)\,dU/dy = \tau_w(1-y/R)$ from $\delta$ to $y$ produces prefactor $\tau_w/(\mu_0\alpha)$, **not** $\tau_w(1+\alpha\delta)/(\mu_0\alpha)$. That extra factor $(1+\alpha\delta)$ is algebraically equivalent to replacing $\mu_{\mathrm{eff}}(y) = \mu_0(1+\alpha y)$ with $\mu_{\mathrm{eff}}(y) = \mu_0(1+\alpha y)/(1+\alpha\delta)$ — i.e. imposing $\mu_{\mathrm{eff}}(\delta) = \mu_0$ (contradicting $\mu_p(\delta)/\mu_0 = \alpha\delta > 0$; neutrally, since line 291 of `mdr.tex` invokes experimental rescaling by $\mu_\delta = \mu_0(1+\alpha\delta)$, this may reflect an unstated effective-wall-viscosity rescaling rather than a pure typo). Under that altered profile, taking $\alpha^+ \to \infty$ gives $dU^+/dy^+ = (1+\alpha^+\delta^+)(1-Y)/(1+\alpha^+ y^+) \to \delta^+/y^+$, which recovers Virk's slope $11.7$ and intercept $\delta^+(1-\ln\delta^+) = -17.08$ at $\delta^+ = 11.7$ — the exact same limit as the continuous shifted viscosity $\mu_{\mathrm{eff}}/\mu_0 = \max(1, y^+/11.7)$ (where $\alpha^+ = 1/11.7$, so $\alpha^+\delta^+ = 1$, NOT $\gg 1$).

#### Class 3: Power-law velocity profile (Bos et al. 2025, `arXiv:2508.15349v1`, $\Gamma = \lambda/(2-\lambda) > 0$)
- **Velocity, indicator, & implied viscosity:** $U^+(y^+) = \frac{y^{+\Gamma} - 1}{\kappa\Gamma} + U_0^+$ ($\kappa = 0.4$). Then $\Xi(y^+) = \kappa^{-1} y^{+\Gamma} \to \infty$ on any interval with $y_2^+ \to \infty$ — **NO plateau** under Def. (I), (II), or (III). For $r = 0$, the exact implied effective viscosity is **sublinear**: $\eta_p = \kappa(1-Y) y^{+(1-\Gamma)} - 1 \sim \kappa y^{+(1-\Gamma)}$ ($\Gamma = 0.348 \implies y^{+0.652}$). More generally, $\eta_p \sim c_p y^{+\theta}$ ($r=0$) yields $\Xi \sim c_p^{-1} y^{+(1-\theta)}$ (diverges for $\theta < 1$, vanishes for $\theta > 1$, plateau **iff** $\theta = 1$).
- **Exact friction-factor laws** ($f^{-1/2} = \Theta((Re_b f^{1/2})^\Gamma) \implies f = \Theta(Re_b^{-2\Gamma/(1+\Gamma)})$; for $\Gamma = 0.348$, $f \propto Re_b^{-0.5163}$):
  - **Pipe** (Bos Eq. 3.3, verified): $f^{-1/2} = \frac{2[(x/\sqrt{8})^\Gamma - 1]/\Gamma - (\Gamma+3)}{\sqrt{2}\kappa(\Gamma+1)(\Gamma+2)} + \frac{U_0^+}{\sqrt{2}}$.
  - **Channel** (Bos Eq. 3.6, $x_{2h} = \sqrt{8}\,Re_\tau$, verified): $f^{-1/2} = \frac{[(x_{2h}/\sqrt{8})^\Gamma - 1]/\Gamma - 1}{\sqrt{2}\kappa(\Gamma+1)} + \frac{U_0^+}{\sqrt{2}}$.
  - **MMB-consistent factor (retaining $1-Y$ in $dU^+/dy^+ = (1-Y)/(\kappa y^{+(1-\Gamma)})$):** multiplies the leading $Re_\tau^\Gamma$ term by $\frac{3}{\Gamma+3}$ (pipe: $0.8961$ at $\Gamma=0.348$) and $\frac{2}{\Gamma+2}$ (channel: $0.8518$ at $\Gamma=0.348$).
  - **Channel-to-pipe ratio at matched $Re_\tau$:** $(\Gamma+2)/2 = 1.174$ (pure power law) or $(\Gamma+3)/3 = 1.116$ (with $1-Y$). At $Re_\tau = 1000$ ($\Gamma=0.348, U_0^+=5.55$): pipe $f^{-1/2} = 34.37$, channel $40.55$ (vs Virk pure log: $32.72$ pipe, $36.85$ channel).

---

## 2. Secondary Vector-Data Extraction & Calibration Audit

**Provenance caveat:** No open primary raw `.txt`/`.csv` high-$Re_\tau$ MDR velocity or Virk (1970) friction-factor tables were found (Zenodo API returned 403 anti-bot and was not touched; Figshare/GitHub searches returned no MDR profile tables; arXiv `2503.13168` and `2508.15349` contain no tabular data). All data below are **SECONDARY vector-digitized data** extracted directly from the standalone gnuplot vector PDF figures inside the public `arXiv:2508.15349v1` source tarball (`PipePoole.pdf` = Owolabi et al. 2017 pipe MDR profile, Fig. 3a; `VirkPrandtlLog.pdf` = Virk et al. 1970 smooth-pipe MDR friction-factor compilation, Fig. 3b), NOT primary raw tables. All coordinates are quantized by gnuplot to `0.05 pt`.

### 2.1 Tick & Analytical-Curve Cross-Calibration Audit (`calibration_audit.json`)

| Figure | Axis (scale) | Tick max resid (pt) | Tick RMS (pt) | Max rel/abs tick err | Reference curve audit (excl. 2-pt legend segment) |
|---|---|---|---|---|---|
| `PipePoole.pdf` (Fig. 3a) | $y^+$ (log10, 24 ticks) | $0.0262$ | $0.0146$ | $0.073\%$ | Virk $11.7\ln y^+-17.0$ ($n=99$): RMS $0.0097\,U^+$, max $0.0215\,U^+$ ($0.038$ pt) |
| `PipePoole.pdf` (Fig. 3a) | $U^+$ (linear, 8 ticks) | $0.0214$ | $0.0134$ | $0.012\,U^+$ | Newt $2.5\ln y^++5.0$ ($n=99$): RMS $0.0081\,U^+$, max $0.0153\,U^+$ ($0.027$ pt) |
| `PipePoole.pdf` (Fig. 3a) | `Theory` curve ($n=68$) | — | — | — | Eq. (2.6) w/ $U_0^+=3.5$: bias **$+7.14\,U^+$**; w/o `$-1$` ($U_0^+=3.5$): RMS **$0.0298\,U^+$** (`0.10` pt) |
| `VirkPrandtlLog.pdf` (Fig. 3b) | $R_b f^{1/2}$ (log10, 19 ticks) | $0.0258$ | $0.0137$ | $0.062\%$ | Virk $19\log_{10}x-32.4$ ($n=64$): RMS $0.0067$, max $0.0141$ ($0.057$ pt) |
| `VirkPrandtlLog.pdf` (Fig. 3b) | $f^{-1/2}$ (log10, 4 ticks) | $0.0147$ | $0.0108$ | $0.022\%$ | Newt $4\log_{10}x-0.4$ ($n=64$): RMS $0.0036$, max $0.0071$ ($0.041$ pt); Bos Eq. (3.3) ($n=64$): RMS $0.0154$ ($0.067$ pt) |

Cross-check against page 7 of `.tmp/2508.15349.pdf`: total magenta circles = `183` = `38` (`PipePoole`, 1 legend + 37 data) + `145` (`VirkPrandtlLog`, 1 legend + 144 data).

### 2.2 Two Data/Reporting Audits Uncovered in Bos et al. (2025)

1. **Consecutive exact coordinate duplicates:** In `VirkPrandtlLog.pdf`, **51 of 144** plotted circles lie at exact identical PDF coordinates immediately following their twin in drawing order, leaving **$n = 93$ unique coordinates** ($191.3 \le R_b f^{1/2} \le 4197.0$, i.e. $67.6 \le Re_\tau \le 1483.9$). In `PipePoole.pdf`, **1 of 37** circles (`y+=504.66, U+=57.81`) is an exact duplicate, leaving **$n = 36$ unique coordinates** ($10.23 \le y^+ \le 504.66$, i.e. $R_\tau \approx 505$). We treat deduplicated sets as primary and report raw-set sensitivities (which reproduce Bos et al.'s $\Gamma = 0.3482 \pm 0.0034, U_0^+ = 5.60 \pm 0.36$ vs published $0.348 \pm 0.003, 5.6 \pm 0.4$).
2. **Omitted `$-1$` in Bos et al.'s reported $U_0^+ = 3.5$ for Fig. 3(a):** The plotted green `Theory` curve in `PipePoole.pdf` matches $y^{+0.349}/(0.4\times 0.349) + 3.5$ (mean bias $-0.022\,U^+$, RMS $0.030\,U^+$), **not** Eq. (2.6) $(y^{+0.349}-1)/(0.4\times 0.349) + 3.5$ (off by $+7.14\,U^+$, since $1/(0.4\times 0.349) = 7.163$). Under Eq. (2.6) itself, our fit on $100 \le y^+ \le 250$ gives $\Gamma = 0.3493 \pm 0.0014$ and **$U_0^+ = 10.62 \pm 0.16$** (matching Bos's $\lambda=0.35$ channel DNS $U_0^+ = 10.3$!). Thus the true Eq. (2.6) offset discrepancy between Fig. 3(a) ($10.62 \pm 0.16$) and Fig. 3(b) ($5.55 \pm 0.42$) is **$5.07$ units** ($>11\sigma$ under i.i.d. Virk SE — caveat: Virk's SE ignores run-level correlation across aggregated experiments!), not $3.5$ vs $5.6$. Numerically integrating Owolabi's full profile gives $U_b^+ = 41.09$ ($f^{-1/2} = 29.06$), which sits $+2.15$ in $U_b^+$ ($+1.52$ in $f^{-1/2}$) above Virk's 1970 curve ($f^{-1/2} = 27.54$ at $x = 1427$), while Bos Eq. (3.3) at $U_0^+ = 10.62$ gives $U_b^+ = 43.13$ ($f^{-1/2} = 30.50$, $+2.04$ above Owolabi from omitted sublayer/centerline rollover) — accounting quantitatively for the discrepancy.

---

## 3. Quantitative Model Discrimination

All AICc and BIC values use Gaussian MLE parameter count $k = p + 1$ (including $\sigma^2$).

### 3.1 Virk et al. (1970) Smooth-Pipe MDR Friction Factor (`dedup n = 93`, `191 <= x <= 4197`)

| Model | $p$ | RMSE (lin) | $\Delta$AICc (lin) | $\Delta$BIC (lin) | RMSE ($\log_{10}$) | $\Delta$AICc ($\log_{10}$) | $\Delta$BIC ($\log_{10}$) | Key fitted parameters (lin) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| F0: Virk fixed ($19\log_{10}x - 32.4$) | 0 | 1.1694 | +4.59 | **0.00** | 0.02210 | **0.00** | **0.00** | fixed |
| F1: Free log ($a\log_{10}x + b$) | 2 | 1.1167 | +0.24 | +0.49 | 0.02174 | +1.21 | +6.05 | $a=19.80\pm0.31$, $b=-34.55\pm0.90$ ($A_{\text{eq}}=12.16$) |
| F2: Bos Eq. (3.3), $\Gamma=0.348$ fixed | 1 | 1.4287 | **+43.93** | **+41.79** | 0.03071 | **+63.31** | **+65.75** | $U_0^+=5.67\pm0.21$ |
| F3: Bos Eq. (3.3), $\Gamma$ free | 2 | 1.4277 | **+45.94** | **+46.19** | 0.02867 | **+52.63** | **+57.47** | $\Gamma=0.3495\pm0.0042$, $U_0^+=5.55\pm0.42$ |
| F4a: Pure power law ($Cx^\Gamma$) | 2 | 1.4591 | +49.99 | +50.24 | 0.03002 | +61.19 | +66.03 | $C=1.93\pm0.11$, $\Gamma=0.363\pm0.008$ |
| F4b: Shifted power law ($Cx^\Gamma+D$) | 3 | 1.1022 | **0.00** | +2.60 | 0.02146 | +0.98 | +8.17 | collapses to $\Gamma=0.058$ (see profile CI) |
| F5a: Serafini outer ($R_\alpha=11$) | 0 | 21.015 | +541.9 | +537.3 | 0.2339 | +438.8 | +438.8 | fixed |
| F5b: Serafini outer ($R_\alpha$ free) | 1 | 10.020 | +406.2 | +404.1 | 0.2338 | +440.8 | +443.3 | $R_\alpha=34.7\pm2.8$ (lin) / $10.6\pm1.3$ ($\log_{10}$) |
| F6a: Serafini inner ($\alpha^+$ free) | 1 | 2.7510 | +165.8 | +163.7 | 0.06630 | +206.4 | +208.9 | $\alpha^+=0.0416\pm0.0009$ ($A_{\text{eq}}=24.0$) |
| F6b: Serafini inner + offset $D$ | 2 | 1.2278 | +17.88 | +18.13 | 0.02477 | +25.44 | +30.28 | $\alpha^+=0.0573\pm0.0013$ ($A_{\text{eq}}=17.4$), $D=4.70\pm0.25$ |
| F7: Quadratic in $\log_{10}x$ | 3 | 1.1022 | +0.01 | +2.61 | 0.02182 | +4.05 | +11.24 | lin $b_2=+1.31\pm0.85$ ($p=0.127$); $\log_{10}$ $b_2=-0.151\pm0.017$ ($t=-8.96$) |

*(Note: raw $n=144$ yields the exact same ranking with even larger gaps: linear $\Delta\text{AICc}(\text{F3}-\text{F1}) = +76.69$, $\log_{10}\ \Delta\text{AICc}(\text{F3}-\text{F1}) = +87.28$.)*

**Key corroborating tests on Virk (1970) (`dedup n = 93`):**
- **Heteroscedasticity & autocorrelation:** Spearman $|\text{resid}|$ vs $x$ for F1 is $\rho = +0.278$ ($p=0.007$) in linear space and $\rho = -0.200$ ($p=0.054$) in $\log_{10}$ space (more homoscedastic in $\log_{10}$, where Virk beats Bos even more decisively!). Durbin-Watson for F1: $2.47$ (lin), $2.38$ ($\log_{10}$).
- **Exact curvature benchmark (`extra_checks.json`):**
  - Linear $f^{-1/2}$ vs $\log_{10} x$: observed $b_2 = \mathbf{+1.31 \pm 0.85}$ vs Virk $0.00$ ($z=+1.54$) vs Bos $\Gamma=0.348$ **$+7.69$ ($z=-7.48$)**.
  - Log-log $\log_{10} f^{-1/2}$ vs $\log_{10} x$: observed $b_2 = \mathbf{-0.151 \pm 0.017}$ vs Virk **$-0.166$ ($z=+0.87$)** vs Bos $\Gamma=0.348$ **$-0.008$ ($z=-8.50$)** vs pure power law $0.000$ ($z=-8.96$).
- **Exact profile-likelihood CI for free-amplitude $C(x^\Gamma-1)/\Gamma + D$:**
  - Linear: $\hat{\Gamma} = \mathbf{0.0577}$, 95% CI **`[-0.0153, +0.1304]`** ($\Delta\chi^2(\Gamma=0) = 2.42$, $\Delta\chi^2(\Gamma=0.348) = \mathbf{47.98}$).
  - Log10: $\hat{\Gamma} = \mathbf{0.0575}$, 95% CI **`[-0.0154, +0.1298]`** ($\Delta\chi^2(\Gamma=0) = 2.41$, $\Delta\chi^2(\Gamma=0.348) = \mathbf{48.77}$).
- **Split-range tertile test (no low-$Re$ assumptions):**
  - Tertile 1 ($191$–$478$, $n=31$): $a_{\log} = 20.02\pm1.32$ | $\Gamma_{\text{pow}} = 0.602\pm0.039$ | $\Gamma_{\text{Bos}} = \mathbf{0.471\pm0.018}$, $U_0^+ = -0.44\pm0.90$.
  - Tertile 2 ($512$–$1320$, $n=32$): $a_{\log} = 20.68\pm1.45$ | $\Gamma_{\text{pow}} = 0.392\pm0.029$ | $\Gamma_{\text{Bos}} = \mathbf{0.367\pm0.016}$, $U_0^+ = 5.25\pm1.29$.
  - Tertile 3 ($1372$–$4197$, $n=30$): $a_{\log} = 20.82\pm1.92$ | $\Gamma_{\text{pow}} = 0.282\pm0.026$ | $\Gamma_{\text{Bos}} = \mathbf{0.303\pm0.017}$, $U_0^+ = 11.57\pm2.03$.
  The log slope stays constant within $<0.4\sigma$ across a $22\times$ span in $Re_\tau$, while $\Gamma_{\text{Bos}}$ plunges monotonically by $>7\sigma$ (and $U_0^+$ co-drifts from $-0.44$ to $+11.57$; fixing $U_0^+=5.55$ eliminates the $\Gamma$ drift only by degrading RMSE in T1/T2/T3 to $1.241 / 0.950 / 1.663$ vs $0.832 / 0.930 / 1.445$ for free log, while $\Gamma_{\text{pow}}$ tracks Virk's $8.25/f^{-1/2}$).
- **High-$Re$ subsets & leverage caveat (excluding near-transition points):**
  - $x \ge 500$ ($n=62$): $\Delta\text{AICc}(\text{F2}-\text{F1}) = +17.87$ (lin) / $+13.20$ ($\log_{10}$); $\Delta\text{AICc}(\text{F3}-\text{F1}) = +7.63$ (lin) / $+9.41$ ($\log_{10}$); $\log_{10}$ $b_2 = -0.124\pm0.042$ ($t=-2.95$).
  - $x \ge 1000$ ($n=38$, $358 \le Re_\tau \le 1484$, only $0.62$ decades): $\Delta\text{AICc}(\text{F2}-\text{F1}) = +10.15$ (lin) / $+8.65$ ($\log_{10}$), **whereas `F3` (free $\Gamma_{\text{Bos}} = 0.308\pm0.012$) vs `F1` ties** ($\Delta\text{AICc}(\text{F3}-\text{F1}) = +0.13$ lin / $+0.21$ $\log_{10}$, and $\log_{10}$ curvature $b_2 = -0.056\pm0.120$, $t=-0.47$, $p=0.644$). Hence the strong overall `F3 - F1` preference (`+45.70` lin / `+51.42` $\log_{10}$) and curvature $z$-score derive heavily from the `55` points in $191 \le x < 1000$ ($67.6 \le Re_\tau < 354$).
- **Note on i.i.d. modeling:** All $\Delta\text{AICc}$, $\Delta\text{BIC}$, profile-CI, and bootstrap numbers above assume i.i.d. errors on secondary vector-digitized data; see §5 for multi-study correlation caveats.
- **Bootstrap ($B=5000$, seed `20261225`, incl. PDF quantization + tick calibration noise):**
  - Linear: $a \in [19.19, 20.41]$, $\Gamma_{\text{Bos}} \in [0.340, 0.360]$, $b_2 \in [-0.32, +2.87]$; Bos beats Free Log in **`0.06%`** of resamples ($\Delta\text{AICc}$ 95% CI: $[+19.7, +71.8]$).
  - Log10: $b_2 \in [-0.184, -0.120]$; Bos beats Free Log in **`0.02%`** of resamples; Pure Power Law beats Free Log in **`0.00%`**.
  - Digitization noise has negligible impact (CI endpoints move by $\le 0.0004$ in $\Gamma$).
- **5-fold CV RMSE (linear):** F1 Free Log **`1.151`** vs F3 Bos **`1.521`** vs F4a Pure Power Law **`1.555`**.
- **Huber robust loss ($\delta = 1.681$):** F1 **`55.28`** vs F3 Bos **`86.10`** ($\Gamma=0.350$) vs F4a **`89.56`**.

![Virk 1970 model discrimination](fig1_virk1970_discrimination.png)

### 3.2 Owolabi et al. (2017) Pipe MDR Profile (`dedup n = 36`, $R_\tau \approx 505$) — Window Sensitivity

Bos et al. (2025) selected the narrow window $100 \le y^+ \le 250$ ($n=14$, $0.20 \le Y \le 0.50$, $0.40$ decades). Varying the window exposes severe instability:

| Window ($n$) | M1 Free Log RMSE / $A$ | M2 Bos $\Gamma=.348$ RMSE | M3 Bos $\Gamma$-free ($\Gamma$) | $\Delta\text{AICc}(\text{M3}-\text{M1})$ | Quad $c_2$ ($p$-value) | Boot frac Bos wins (dig) |
|---|---|---|---|---:|---|---|
| `[100,250]` (14) | 0.158 / $14.68\pm0.18$ | 0.095 | 0.092 ($0.349\pm0.001$) | **$-15.18$** | $+2.15\pm0.43$ ($0.0004$) | **96.7%** |
| `[80,250]` (16) | 0.167 / $14.52\pm0.14$ | 0.221 | 0.178 ($0.354\pm0.002$) | $+2.02$ | $+1.18\pm0.35$ ($0.005$) | — |
| `[50,250]` (19) | 0.203 / $14.80\pm0.11$ | 0.908 | 0.608 ($0.370\pm0.005$) | **$+41.68$** | $-0.32\pm0.25$ ($0.222$) | — |
| `[100,300]` (19) | 0.172 / $14.49\pm0.13$ | 0.396 | 0.294 ($0.337\pm0.003$) | **$+20.29$** | $-0.01\pm0.45$ ($0.975$) | — |
| `[80,300]` (21) | 0.172 / $14.43\pm0.10$ | 0.398 | 0.366 ($0.342\pm0.003$) | **$+31.60$** | $+0.14\pm0.29$ ($0.634$) | **0.6%** |
| `[50,350]` (26) | 0.291 / $14.51\pm0.11$ | 0.902 | 0.896 ($0.351\pm0.005$) | **$+58.53$** | $-0.68\pm0.17$ ($0.0006$) | **0.0%** |

*Why M0 Virk fixed ($11.7\ln y^+-17$) fails on `[100,250]` (RMSE $3.53$, $\Delta\text{AICc}=+98.4$):* Owolabi's $R_\tau = 505$ profile has a steeper apparent slope $A \approx 14.5\text{–}14.8$ (robust across all windows) and sits $+3.44$ above Virk's line. Its discrete centered-difference indicator $\Xi(y^+)$ peaks near $16.5$ at $y^+ \approx 70$, dips to $12.4$–$14.4$ at $y^+ = 102$–$142$, rises to $15$–$17$ at $y^+ = 153$–$204$, and then rolls down monotonically toward $0$ for $y^+ > 250$. Bos's `[100,250]` window starts at the local trough and ends at the local crest, manufacturing apparent convex curvature ($c_2=+2.15$) that vanishes on `[100,300]` ($p=0.975$) and flips concave on `[50,350]` ($p=0.0006$). Serafini linear viscosity M5a/M5b loses badly in every window ($\Delta\text{AICc}=+21$ to $+43$, $R_\alpha \approx 19$).

![Owolabi 2017 window sensitivity](fig2_owolabi2017_window_sensitivity.png)

---

## 4. Exact Minimum-$Re_\tau$ / $(R_b f^{1/2})$ Discriminability Bounds

Using Virk (1970)'s empirical scatter ($\sigma_{\text{lin}} = 1.129$, $\sigma_{\log_{10}} = 0.0220$) and density (`69.3 pts/decade` starting at $x_{\min} = 250$), the non-centrality parameter $\mathrm{ncp} = \min_{\text{wrong model}} \mathrm{RSS}/\sigma^2$ yields the exact minimum $x_{\max} = (R_b f^{1/2})_{\max}$ and $Re_{\tau,\max} = x_{\max}/\sqrt{8}$ required to distinguish competing laws (with free amplitude and offset; **under i.i.d. Virk-1970 scatter — larger under run-level clustering or inter-study offsets**):

| True free-amp $C(x^\Gamma-1)/\Gamma+D$ vs Free Log | $3\sigma$ ($\mathrm{ncp}\ge9$): $x_{\max}$ ($Re_\tau$) | $\Delta\mathrm{BIC}\ge10$: $x_{\max}$ ($Re_\tau$) | $5\sigma$ ($\mathrm{ncp}\ge25$): $x_{\max}$ ($Re_\tau$) |
|---|---:|---:|---:|
| $\Gamma = 0.348$ (Bos MDR) | $1{,}999$ ($707$) | $2{,}117$ ($749$) | $2{,}994$ ($1{,}058$) |
| $\Gamma = 0.20$ | $3{,}081$ ($1{,}089$) | $3{,}264$ ($1{,}154$) | $5{,}179$ ($1{,}831$) |
| $\Gamma = 0.13$ (upper 95% CI edge) | $4{,}750$ ($1{,}679$) | $5{,}179$ ($1{,}831$) | $8{,}962$ ($3{,}168$) |
| $\Gamma = 0.10$ | $6{,}524$ ($2{,}307$) | $7{,}114$ ($2{,}515$) | $13{,}040$ ($4{,}610$) |
| $\Gamma = 0.05$ | $18{,}436$ ($6{,}518$) | $20{,}103$ ($7{,}107$) | $46{,}416$ ($16{,}410$) |

*(Velocity-profile bound on $[100, 0.2\,Re_\tau]$ at 15 pts/decade, testing Virk vs free-amplitude $C y^{+0.348} + U_0^+$: at $\sigma_{U^+}=0.2$, $3\sigma$ needs $Re_\tau \ge 1{,}482$ and $5\sigma$ needs $1{,}935$; at $\sigma_{U^+}=0.5$, $3\sigma$ needs $2{,}528$ and $5\sigma$ needs $3{,}735$; at $\sigma_{U^+}=1.0$, $3\sigma$ needs $4{,}402$ and $5\sigma$ needs $7{,}358$. Note: Bos's $\Gamma=0.348$ vs Virk indicators cross at $y^+ = 84.3$ and differ by a factor of $2$ at $y^+ = 618$.)*

---

## 5. Limitations, Weakest Steps & What Remains Open

- **Secondary data & run-level correlation:** Virk (1970) aggregates multiple smooth-pipe experiments with different diameters, polymers, and concentrations. Treating the $n=93$ deduplicated vector points as i.i.d. ignores potential run-level correlation and inter-study offsets ($\sim \pm 1\text{–}2$ in $f^{-1/2}$), which can inflate formal $z$-scores (though it cannot create the monotonic tertile drop in $\Gamma_{\text{Bos}}$ from $0.471$ to $0.303$ or the window reversal in Owolabi 2017).
- **Integrated friction-factor degeneracy:** $f(Re_b)$ integrates over $[0, R]$, so sublayer/buffer shifts or outer-wake $Re_\tau$-dependence could in principle mimic a slight curvature change (contributing to $\hat{\Gamma} = 0.058$, 95% CI $[-0.015, +0.130]$).
- **Unresolved physics:** No result here determines the true $Re_\tau \to \infty$ scaling of $\mu_p/\mu_0$ or $r(y)$ in viscoelastic pipe/channel turbulence (Serafini et al. 2025 simulates only $Re_\tau = 310$; Bos et al. 2025 simulates only $R_\tau = 395$ with an attenuated vortex-stretching model lacking polymer stress; Cheng et al. 2026 `arXiv:2604.21243` simulates 2D EIT).

---

## 6. Reproducing All Results

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-014272/reproduce.py
```
Pass `--reextract` (requires `.tmp/pc014272/src_2508.15349/` from `https://arxiv.org/e-print/2508.15349`) to also regenerate the CSVs and `calibration_audit.json` directly from the standalone vector PDFs. Files in `submission/PC-014272/`: `pdf_utils.py`, `extract_and_audit.py`, `theory_verify.py`, `model_discrimination.py`, `extra_checks.py`, `make_figures.py`, `reproduce.py`, `owolabi2017_pipe_mdr_{dedup,raw}.csv`, `virk1970_friction_mdr_{dedup,raw}.csv`, `calibration_audit.json`, `theory_verification.json`, `model_discrimination.json`, `extra_checks.json`, `weak_gamma_bounds.json`, `fig1_virk1970_discrimination.png`, `fig2_owolabi2017_window_sensitivity.png`.

## 7. References Actually Opened

- **Opened full LaTeX source / PDF / figures:**
  - F. Serafini, F. Battista, P. Gualtieri, and C. M. Casciola (2025), *Phys. Rev. Fluids* 10, L111301 — `https://arxiv.org/abs/2503.13168` (`arXiv:2503.13168v1`, `mdr.tex`, `viscosity.png`, `mvp.png`).
  - W. J. T. Bos, X. Shao, T. Wu, and L. Fang (2025), *J. Fluid Mech.* 1019, A32 — `https://arxiv.org/abs/2508.15349` (`arXiv:2508.15349v1`, `jfm-Toms.tex`, `PipePoole.pdf`, `VirkPrandtlLog.pdf`, `meanU.pdf`).
  - I. Procaccia, V. S. L'vov, and R. Benzi (2008), *Rev. Mod. Phys.* 80(1), 225–247 — `https://arxiv.org/abs/nlin/0702034` (full PDF, Sec. III Eqs. 3.19–3.26).
- **Opened arXiv abstracts only:**
  - R. Benzi, E. De Angelis, V. S. L'vov, and I. Procaccia (2005), *Phys. Rev. Lett.* 95, 194502 — `https://arxiv.org/abs/nlin/0505010`.
  - G. H. Choueiri, J. M. Lopez, and B. Hof (2018), *Phys. Rev. Lett.* 120, 124501 — `https://arxiv.org/abs/1703.06271`.
  - M. Kumar and M. D. Graham (2026), *J. Fluid Mech.* (`10.1017/jfm.2026.11909`) — `https://arxiv.org/abs/2601.15637`.
  - H. Cheng, H. Zhang, W. Zhang, Y. Li, X. Li, and F. Li (2026) — `https://arxiv.org/abs/2604.21243`.
- **Metadata / secondary figures / citations inside opened papers only (full text NOT opened):** P. S. Virk, H. S. Mickley, and K. A. Smith (1970), *J. Appl. Mech.* 37(2), 488–493 (`10.1115/1.3408532`); P. S. Virk (1975), *AIChE J.* 21, 625 (cited in `nlin/0702034` and `mdr.tex`); K. R. Sreenivasan and C. M. White (2000), *J. Fluid Mech.* 409, 149 (cited in `nlin/0702034`); V. S. L'vov, A. Pomyalov, I. Procaccia, and V. Tiberkevich (2004), *Phys. Rev. Lett.* 92, 244503 (cited in `nlin/0702034` and `jfm-Toms.tex`); C.-M. White, Y. Dubief, and J. Klewicki (2012), *Phys. Fluids* 24(2) (cited in `jfm-Toms.tex`) and (2018), *J. Fluid Mech.* 834, 409 (cited in `mdr.tex`); B. E. Owolabi, D. J. C. Dennis, and R. J. Poole (2017), *J. Fluid Mech.* 827, R4 (`10.1017/jfm.2017.544`); F. Serafini, F. Battista, P. Gualtieri, R. Benzi, and C. M. Casciola (2026), *EPL* 156(1), 13002 (search summary only; note co-author R. Benzi).
