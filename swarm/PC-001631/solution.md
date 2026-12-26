# Effect of Boundary-Layer Non-Parallelism on the Mean-Velocity Overlap Expansion in Zero-Pressure-Gradient Turbulent Boundary Layers (PC-001631)

**Verdict:** `partial` (exact, closure-free derivation and DNS validation of the leading non-parallel advection and total shear-stress terms in the overlap region, rigorous resolution of whether a pure $Re_\tau$-independent $S_0 Y$ term arises, and explicit closure-sensitivity bounds for $\Xi = y^+\partial_{y^+} U^+$; the universal stress-gradient response constant $C_L$ linking $\tau^+$ to $\Xi$ remains unclosed from the Reynolds-averaged momentum equation alone).

---

## Summary of Main Findings

Consider a stationary, two-dimensional, incompressible, smooth flat-plate zero-pressure-gradient turbulent boundary layer (ZPG TBL) with constant free-stream velocity $U_\infty$ and pressure $P_e$. Let $\epsilon(x) \equiv u_\tau(x)/U_\infty = 1/U_\infty^+(x) \ll 1$, let $\Delta^*(x) \equiv \delta^*(x) U_\infty^+(x) = \int_0^\infty (U_\infty - U)/u_\tau\,\mathrm{d}y$ be the Rotta–Clauser outer thickness, $\eta \equiv y/\Delta^*$, $Y \equiv y/\delta_{99} = I_1 \eta$ with $I_1 \equiv \Delta^*/\delta_{99} = U_\infty^+ \delta^*/\delta_{99}$, $G \equiv \int_0^\infty F^2\,\mathrm{d}\eta / \int_0^\infty F\,\mathrm{d}\eta = (1 - 1/H)U_\infty^+$, and $c_n \equiv \Delta^{*-1}\int_0^\infty (\langle u'^2\rangle^+ - \langle v'^2\rangle^+)\,\mathrm{d}y$.

1. **Exact non-parallel advection and total shear stress in the overlap region ($y^+ \to \infty$, $Y \to 0$) — zero turbulence closure required:**
   - For *any* self-similar inner velocity profile $U(x,y) = u_\tau(x) f(y^+)$, continuity yields $V(x,y) = -u_\tau'(x)\,y\,f(y^+)$ and the convective term obeys the exact identity
     $$\frac{1}{u_\tau^2}\left(U\frac{\partial U}{\partial x} + V\frac{\partial U}{\partial y}\right) = \frac{u_\tau'}{u_\tau}\left[U^+(y^+)\right]^2 \qquad (\text{exact for all } y^+ \ge 0).$$
   - Combining this with the von Kármán momentum integral $\mathrm{d}\theta/\mathrm{d}x = \epsilon^2 + \mathrm{d}(c_n \epsilon^2 \Delta^*)/\mathrm{d}x$ and logarithmic skin-friction law $U_\infty^+ = \kappa^{-1}\ln Re_{\Delta^*} + C_0(\epsilon)$ (where $Re_{\Delta^*} \equiv \Delta^* u_\tau/\nu = Re_{\delta^*}$) yields the exact outer-scaled advection term in the logarithmic overlap:
     $$\frac{\delta_{99}}{u_\tau^2}\left(U\frac{\partial U}{\partial x} + V\frac{\partial U}{\partial y}\right) = -\beta_{\mathrm{eff}}^{\mathrm{loc}}(Y, Re_\tau) = -\frac{1}{I_1\,\mathcal{A}(\epsilon)}\left(\frac{U^+}{U_\infty^+}\right)^2,$$
     and integrated total shear stress $\tau^+(x,Y) \equiv (\nu\partial_y U - \langle u'v'\rangle)/u_\tau^2$:
     $$\tau^+(x, Y) = 1 - \beta_{\mathrm{eff}}^{\mathrm{int}}(Y, Re_\tau)\,Y - \frac{J_{\mathrm{buf}}}{I_1\,\mathcal{A}(\epsilon)\,Re_\tau\,(U_\infty^+)^2} + \frac{A_1}{I_1}\epsilon Y + \mathcal{O}(\epsilon^2 Y\ln Y, Y^2),$$
     where
     $$\mathcal{A}(\epsilon) = \kappa - (G + c_n)\epsilon(\kappa - \epsilon) + C_0'(\epsilon)\,\kappa\,\epsilon^2 + \mathcal{O}(\epsilon^3),$$
     $$\beta_{\mathrm{eff}}^{\mathrm{int}}(Y, Re_\tau) = \frac{1}{I_1\,\mathcal{A}(\epsilon)}\left[\left(\frac{U^+}{U_\infty^+}\right)^2 - \frac{2\epsilon}{\kappa}\frac{U^+}{U_\infty^+} + \frac{2\epsilon^2}{\kappa^2}\right], \qquad \frac{U^+}{U_\infty^+} = 1 + \frac{\ln Y + \kappa(B_0 - C_0^{(\delta_{99})})}{\ln Re_\tau + \kappa C_0^{(\delta_{99})}}.$$
     Here $C_0^{(\delta_{99})} \equiv U_\infty^+ - \kappa^{-1}\ln Re_\tau = C_0 + \kappa^{-1}\ln I_1$. The overlap normal-stress advection $+\frac{A_1}{I_1}\epsilon Y$ (from $\langle u'^2\rangle^+ \sim B_1 - A_1\ln\eta$) is $\mathcal{O}(\epsilon Y)$ and purely linear, roughly $25\text{--}40\times$ smaller than the mean-advection stress deficit at $Re_\theta = 6000$.
   - Wake terms $W(\eta) \sim c_m \eta^m$ ($m > 0$) added to $U^+$ shift $\partial_\eta \tau^+$ by $-c_m m \eta^m$ and $\tau^+$ by $-\frac{c_m m}{m+1}\eta^{m+1}$ at leading order — strictly $o(\eta)$ as $\eta \to 0$. (All 9 algebraic steps pass `sympy` verification in `symbolic_derivations.py`.)

2. **Answer to "Does it produce a nonzero term $S_0 Y$ of the form fitted in pressure-driven flows?"**
   - **No, not a pure, $Re_\tau$-independent constant-$S_0$ term $S_0 Y$ matching an $\mathcal{O}(Re_\tau^{-1})$ inner term** as in channel ($\beta_{\mathrm{MN}} = 1$) and pipe ($\beta_{\mathrm{MN}} = 2$) flows. Three exact obstructions distinguish ZPG TBL non-parallelism from parallel pressure-driven flows:
     1. **Inner-expansion gauge mismatch:** At fixed $y^+$, $\partial_{y^+}\tau^+ = \mathcal{O}\!\left(Re_\tau^{-1}(\ln Re_\tau)^{-2}\right)$ (smaller than channel/pipe $Re_\tau^{-1}$ by $(\ln Re_\tau)^{-2} \approx 10^{-3}$ at $Re_\tau = 1989$), and in the viscous sublayer it yields $\tau^+ = 1 + \frac{1}{3}(\nu u_\tau'/u_\tau^2)(y^+)^3$ and $U^+ = y^+ + \frac{1}{12}(\nu u_\tau'/u_\tau^2)(y^+)^4$, rather than $-\frac{\beta}{2 Re_\tau}(y^+)^2$.
     2. **Logarithmic $Y$- and $Re_\tau$-dependence:** Because $(U^+/U_\infty^+)^2 = \left[1 + \frac{\ln Y + \kappa(B_0 - C_0^{(\delta_{99})})}{\ln Re_\tau + \kappa C_0^{(\delta_{99})}}\right]^2$, the stress slope depends on both $\ln Y$ and $(\ln Re_\tau)^{-1}$ (producing $Y\ln Y/\ln Re_\tau$ and $Y(\ln Y)^2/(\ln Re_\tau)^2$ terms).
     3. **Non-uniform Kaplun vs. fixed-$Y$ limits:** In the intermediate (Kaplun) limit $y^+ = Re_{\Delta^*}^\alpha$ ($0 < \alpha < 1$ fixed, $Re_{\Delta^*} \to \infty$), $U^+/U_\infty^+ \to \alpha$, so the effective stress slope converges to $\alpha^2/\kappa$ in $\Delta^*$-units — i.e., $\alpha^2/(1+\Pi)$ in Coles edge-thickness ($\delta$) units, vanishing quadratically as $\alpha \to 0$ (at the classical overlap center $\alpha = 1/2$, $\beta_{\delta} \to \frac{1}{4(1+\Pi)} \approx 0.161$ for $\Pi = 0.55$). By contrast, at fixed small physical outer coordinate $y/\delta \ll 1$ with $Re_{\Delta^*} \to \infty$, $\beta_\delta \to (1 + \Pi)^{-1} \approx 0.645$ (positive, same sign as favorable-pressure-gradient channel/pipe flows).
     4. **Literal $\delta_{99}$ subtlety at ultra-high $Re$:** Here $Re_{\tau,\delta} \equiv \delta u_\tau/\nu$ (distinct from $Re_\delta \equiv \delta U_\infty/\nu = U_\infty^+ Re_{\tau,\delta}$ and $Re_{\Delta^*} = I_1^{(\delta)} Re_{\tau,\delta}$). For the literal 99% definition $U(\delta_{99}) = 0.99 U_\infty$, all realistic/geophysical Reynolds numbers ($Re_{\tau,\delta} \le 10^{12}$, $0.01 U_\infty^+ \lesssim 0.8 < 2\Pi/\kappa \approx 2.86$) keep $\delta_{99}/\delta \in [0.81, 0.92]$ ($I_1 \in [4.4, 5.0]$). Mathematically as $Re_{\tau,\delta} \to \infty$ (crossing $0.01 U_\infty^+ = 2\Pi/\kappa$ at $\log_{10} Re_{\tau,\delta} = 46.60$, $\log_{10} Re_{\Delta^*} = 47.21$, $\log_{10} Re_\delta = 49.06$ for $\kappa = 0.384, \Pi = 0.55$), $\delta_{99}$ enters the logarithmic layer and obeys $\delta_{99}/\Delta^* \sim \exp\!\left[\kappa(C_w - 0.01 C_0)\right] Re_{\Delta^*}^{-0.01}$, introducing a formal $Re_{\Delta^*}^{-0.01}$ factor into $\beta_{\delta_{99}}$.

3. **Quantitative mapping to $\Xi = y^+\partial_{y^+} U^+$ (closure-dependent):**
   - The RANS equation constrains $\tau^+ = \partial_{y^+} U^+ + \langle -u'v'\rangle^+$, not $\Xi$ uniquely. Under generalized Luchini/MN23 linear response ($\Delta\Xi_{\mathrm{np}} = C_L (-y\partial_y \tau^+)$ local or $C_L(1-\tau^+)$ integral), non-parallelism produces a **non-constant** term $S_0^{\mathrm{eff}}(Y, Re_\tau) Y$:
     - Using the channel/pipe calibration $S_0/\beta_{\mathrm{MN}} \in [1.15, 1.25]$ (MN23 Fig. 8(b), `2303.08071` PDF p. 12: $S_0 = 1.15$ for channel $\beta_{\mathrm{MN}}=1$, $S_0 = 2.5$ for pipe $\beta_{\mathrm{MN}}=2$, dashed guide line labeled $1.2\beta$), at $Re_{\tau,\delta} = 10^4$ ($Re_{\tau,99} = 9.08\times 10^3$, $Re_\delta = 3.10\times 10^5$), $Y = 0.10$ ($\kappa = 0.384, \Pi = 0.55$): $\beta_{99}^{\mathrm{int}} = 0.292$, $\beta_{99}^{\mathrm{loc}} = 0.369$, giving $S_0^{\mathrm{int}} = +0.34\text{ to }+0.37$ and $S_0^{\mathrm{loc}} = +0.42\text{ to }+0.46$ (in $\Delta_{1.25} = 1.25\,\delta_{99}$ units, multiply by $1.25$). Over $Y \in [0.05, 0.11]$, $\Delta\Xi \approx +0.020\text{ to }+0.022$ ($+0.8\%$ of $\kappa^{-1} = 2.604$), consistent with MN23 Sec. 4's observation that any non-parallel linear term is too small to distinguish visually in high-$Re_\tau$ ZPG experiments.
     - Under mixing-length closure ($\ell_m = \kappa y$, $\Xi = \kappa^{-1}\sqrt{\tau^+}$), the sign reverses: $S_0^{\mathrm{ML}} = -\beta_{99}^{\mathrm{int}}/(2\kappa) \approx -0.38$ ($\Delta\Xi \approx -0.023$, $-0.9\%$ of $\kappa^{-1}$).
     - Note a crucial **sign discrepancy in Baxerras, Vinuesa & Nagib (2024, `arXiv:2311.11675`)**: the text defines $\beta \equiv (-\ell/\tau_w)\partial_x P_e$, whereas Figs. 2 and 5 actually plot $+(\Delta_{1.25}/\tau_w)\partial_x P_e$ (APG at $\beta > 0$, channel at $\beta = -1$, pipe at $\beta = -2$). Their empirical Table 1 slopes $|dS_0/d\beta| = 5.07$ (APG) and $5.65$ (FPG) give a V-shaped $S_0 > 0$ on *both* sides of $\beta = 0$, proving they conflate pressure-gradient stress slope with wake/entrainment changes rather than isolating a pure odd-in-$\beta$ stress-gradient constant $C_L$. (Applying $C_L = 5.07\text{--}5.65$ as an upper-bound caveat would yield $S_0^{\mathrm{int}} = +1.48\text{ to }+1.65$, $\Delta\Xi \approx 3.4\text{--}3.8\%$ on $[0.05, 0.11]$.)
     - In DNS at $Re_\tau \le 1989$, the fitted slope of $\Xi(Y)$ on $[0.05, 0.11]$ is already $+3.85$ (KTH $Re_\tau=1272$) to $+4.16$ (Torroja $Re_\tau=1989$) — $10\text{--}14\times$ larger than $C_L \beta_\tau \approx 0.36$ — because the outer wake/inner-hump transition masks the non-parallel term at DNS $Re_\tau$.

---

## 1. Exact Derivation (Verified Symbolically in `symbolic_derivations.py`)

### 1.1 Exact RANS momentum balance

For a stationary 2D incompressible ZPG TBL ($\partial_x P_e = 0$, $U_e = U_\infty = \text{const}$):
$$\frac{\partial U}{\partial x} + \frac{\partial V}{\partial y} = 0, \qquad U\frac{\partial U}{\partial x} + V\frac{\partial U}{\partial y} = \frac{\partial \tau}{\partial y} - \frac{\partial}{\partial x}\left(P + \langle u'^2\rangle - \nu\frac{\partial U}{\partial x}\right),$$
where $\tau \equiv \nu\partial_y U - \langle u'v'\rangle$ and $\tau^+ \equiv \tau/u_\tau^2$ satisfies $\tau^+(x,0) = 1$.

### 1.2 Exact self-similar inner-layer identity (Check 1 & Check 2)

Let $U(x,y) = u_\tau(x) f(y^+)$ with $y^+ = y u_\tau(x)/\nu$. Differentiating at fixed $y$:
$$\frac{\partial U}{\partial x} = u_\tau'\left[f(y^+) + y^+ f'(y^+)\right] = u_\tau'\frac{\mathrm{d}}{\mathrm{d}y^+}\left[y^+ f(y^+)\right].$$
Integrating continuity with $V(x,0) = 0$ yields $V(x,y) = -u_\tau' y f(y^+)$ exactly, and therefore
$$U\frac{\partial U}{\partial x} + V\frac{\partial U}{\partial y} = u_\tau u_\tau'\left(f^2 + y^+ f f' - y^+ f f'\right) = u_\tau u_\tau'\left[f(y^+)\right]^2.$$
In the viscous sublayer ($f(y^+) = y^+$), integrating $\partial_{y^+}\tau^+ = (\nu u_\tau'/u_\tau^2)(y^+)^2$ gives
$$\tau^+ = 1 + \frac{1}{3}\frac{\nu u_\tau'}{u_\tau^2}(y^+)^3 + \dots, \qquad U^+ = y^+ + \frac{1}{12}\frac{\nu u_\tau'}{u_\tau^2}(y^+)^4 + \dots$$
Note $\nu u_\tau'/u_\tau^2 \approx -\frac{\kappa}{Re_{\Delta^*}(\ln Re_{\Delta^*})^2} \approx -5.42\times 10^{-7}$ at $Re_\theta = 6500$, which is $1.08\times 10^{-3}$ times the channel value $-1/Re_\tau = -5.03\times 10^{-4}$ (and starts at $(y^+)^4$ rather than $(y^+)^2$ in $U^+$).

### 1.3 Outer defect variables and momentum-integral ODEs (Check 3 & Check 3b)

Set $U(x,y) = U_\infty[1 - \epsilon(x) F(\eta; \epsilon)]$ with $\epsilon = u_\tau/U_\infty$, $\eta = y/\Delta^*$, $\Delta^* = \delta^* U_\infty^+$ (so $\int_0^\infty F\,\mathrm{d}\eta \equiv 1$ identically). Then $\theta = \Delta^*\epsilon(1 - G\epsilon)$ where $G = \int_0^\infty F^2\,\mathrm{d}\eta$. Integrating the $x$-momentum equation from $0$ to $\infty$ gives
$$\frac{\mathrm{d}\theta}{\mathrm{d}x} = \epsilon^2 + \frac{\mathrm{d}}{\mathrm{d}x}\left(c_n \epsilon^2 \Delta^*\right), \qquad c_n \equiv \frac{1}{\Delta^*}\int_0^\infty \left(\langle u'^2\rangle^+ - \langle v'^2\rangle^+\right)\mathrm{d}y.$$
Combining this with the matched logarithmic skin-friction law $\epsilon^{-1} = \kappa^{-1}\ln Re_{\Delta^*} + C_0(\epsilon)$ (where $Re_{\Delta^*} = \Delta^* u_\tau/\nu = U_\infty \delta^*/\nu = Re_{\delta^*}$), solving the linear system for $\Delta^{*\prime}$ and $\Delta^*\epsilon'/\epsilon = \Delta^* u_\tau'/u_\tau$ yields (for constant $G, c_n, C_0$):
$$\Delta^{*\prime} = \frac{\epsilon(\kappa + \epsilon)}{\mathcal{A}(\epsilon)}, \qquad \Delta^*\frac{u_\tau'}{u_\tau} = -\frac{\epsilon^2}{\mathcal{A}(\epsilon)}, \qquad \mathcal{A}(\epsilon) \equiv \kappa - (G + c_n)\epsilon(\kappa - \epsilon).$$
When $G = G(\epsilon)$, $c_n = c_n(\epsilon)$, and $C_0 = C_0(\epsilon)$ vary weakly with $\epsilon$, `sympy` Check 3b proves that both $G'(\epsilon)$ and $c_n'(\epsilon)$ drop out through $\mathcal{O}(\epsilon^2)$ (entering only at $\mathcal{O}(\epsilon^3)$), leaving
$$\mathcal{A}(\epsilon; G', c_n', C_0') = \kappa - (G + c_n)\epsilon(\kappa - \epsilon) + C_0'(\epsilon)\,\kappa\,\epsilon^2 + \mathcal{O}(\epsilon^3).$$
(Note that across the finite Torroja DNS range $Re_\theta \in [4500, 6000]$, the empirical drift of $C_0^{(\Delta^*)}(\epsilon)$ gives $C_0'(\epsilon) \approx -36$ to $-158$, numerically $\mathcal{O}(\epsilon^{-1})$, which is why $C_0'(\epsilon)\kappa\epsilon^2 = -0.019$ to $-0.089$ accounts for $\sim 7\text{--}31\%$ of $\mathcal{A}_{c_n} \approx 0.285$ at these moderate $Re_\theta$.)

### 1.4 Outer-inner exact match, integration, distinguished limits, and wake/normal-stress corrections (Checks 4–9)

In the overlap $F(\eta; \epsilon) = -\kappa^{-1}\ln\eta + C_w(\epsilon)$ ($C_w = C_0 - B_0$), Check 4 verifies that the outer defect evaluation of $\Delta^* u_\tau^{-2}(U\partial_x U + V\partial_y U)$ collapses identically (even with $G', C_0', c_n \neq 0$) to
$$\frac{\Delta^*}{u_\tau^2}\left(U\frac{\partial U}{\partial x} + V\frac{\partial U}{\partial y}\right) = -\frac{1}{\mathcal{A}(\epsilon)}\left(1 - \epsilon F(\eta)\right)^2 = -\frac{1}{\mathcal{A}(\epsilon)}\left(\frac{U^+}{U_\infty^+}\right)^2.$$
Converting to $Y = y/\delta_{99} = I_1 \eta$ divides by $I_1$. Integrating from $0$ to $\eta$ (Check 5) gives the exact antiderivative
$$\int_0^\eta \left(1 - \epsilon F_0(s)\right)^2\mathrm{d}s = \eta\left[\left(\frac{U^+}{U_\infty^+}\right)^2 - \frac{2\epsilon}{\kappa}\frac{U^+}{U_\infty^+} + \frac{2\epsilon^2}{\kappa^2}\right].$$
The inner-layer mismatch relative to extrapolating $U_{\mathrm{log}}^+(s) = \kappa^{-1}\ln s + B_0$ to $s=0$ produces an additive shift $-\frac{J_{\mathrm{buf}}}{I_1 \mathcal{A}(\epsilon) Re_\tau (U_\infty^+)^2}$ where $J_{\mathrm{buf}}(y^+) = \int_0^{y^+}[U^+(s)^2 - U_{\mathrm{log}}^+(s)^2]\,\mathrm{d}s > 0$ (the minus sign comes from $\nu u_\tau'/u_\tau^2 = -[I_1 \mathcal{A}(\epsilon) Re_\tau (U_\infty^+)^2]^{-1} < 0$). Directly from Torroja `Re_theta=4500..6000`, $J_{\mathrm{buf}}(100) \in [254, 301]$ and $J_{\mathrm{buf}}(200) \in [760, 810]$, giving stress shifts of only $-1.8\times 10^{-4}$ to $-6.3\times 10^{-4}$!

**Three distinguished limits (in $\Delta^*$ units, converted to $Y = y/\delta_{99}$ via $I_1$):**
1. **Inner limit ($y^+$ fixed, $Re_{\Delta^*} \to \infty$):** $\partial_{y^+}\tau^+ \sim -\frac{\kappa [U^+(y^+)]^2}{Re_{\Delta^*}(\ln Re_{\Delta^*})^2}$.
2. **Kaplun intermediate limit ($y^+ = Re_{\Delta^*}^\alpha$, $0 < \alpha < 1$, $Re_{\Delta^*} \to \infty$):** $U^+/U_\infty^+ \to \alpha$, so
   $$\tau^+(\eta) = 1 - \frac{\alpha^2}{\kappa}\eta\left[1 + \mathcal{O}\!\left(\frac{1}{\ln Re_{\Delta^*}}\right)\right] = 1 - \frac{\alpha^2}{1+\Pi}\frac{y}{\delta}\left[1 + \mathcal{O}\!\left(\frac{1}{\ln Re_{\Delta^*}}\right)\right].$$
3. **Outer-overlap limit (fixed small $\eta \ll 1$, $Re_{\Delta^*} \to \infty$):**
   $$\tau^+(\eta) = 1 - \frac{\eta}{\kappa}\left[1 + \frac{2\ln\eta + \kappa(G - 2C_w) - 2}{\ln Re_{\Delta^*} + \kappa C_0} + \mathcal{O}\!\left(\frac{(\ln\eta)^2}{(\ln Re_{\Delta^*})^2}\right)\right] \xrightarrow{Re_{\Delta^*}\to\infty} 1 - \frac{\eta}{\kappa} = 1 - \frac{1}{1+\Pi}\frac{y}{\delta}.$$
   (For a Coles wake $F_0(z) = -\kappa^{-1}\ln z + (\Pi/\kappa)(1+\cos\pi z)$, $I_1^{(\delta)} = (1+\Pi)/\kappa$ exactly, so $\kappa I_1^{(\delta)} = 1 + \Pi$.)

**Additional exact checks:**
- **Wake feedback (Check 6):** Adding $W(\eta) = c_m \eta^m$ ($m > 0$) to $U^+$ shifts $\partial_\eta \tau^+$ by $-c_m m \eta^m$ and $\tau^+$ by $-\frac{c_m m}{m+1}\eta^{m+1}$ at leading order (for Coles $m=2$, $\mathcal{O}(\eta^3)$; even for a hypothetical linear term $m=1$, $\mathcal{O}(\eta^2)$). It cannot alter the leading $\mathcal{O}(\eta)$ stress slope.
- **Overlap normal stress (Check 7):** For $\langle u'^2\rangle^+ = B_1 - A_1\ln(y/\Delta^*)$, $(\Delta^*/u_\tau^2)\partial_x\langle u'^2\rangle = +A_1\epsilon + \mathcal{O}(\epsilon^2\ln\eta)$, adding $+\frac{A_1}{I_1}\epsilon Y$ to $\tau^+(Y)$. With $A_1 \approx 1.26, I_1 \approx 4.44, \epsilon \approx 0.0371$ at $Re_\theta = 6000$, this predicts $+0.0016$ at $Y=0.15$ and $+0.0031$ at $Y=0.30$ (DNS `int_uu`: $+0.0008$ at $Y=0.149$, $+0.0015$ at $Y=0.199$, $+0.0031$ at $Y=0.299$, reflecting the small $-0.0003$ near-wall inner-peak offset below the overlap layer).
- **Literal $\delta_{99}$ degeneracy (Check 9):** Solving $F_0(\delta_{99}/\delta) = 0.01 U_\infty^+$ yields $\delta_{99}/\Delta^* = \exp[-\kappa(C_0 - 100 C_w)/100]\,Re_{\Delta^*}^{-1/100}$ once $0.01 U_\infty^+ \gg C_w = 2\Pi/\kappa$ (crossing $0.01 U_\infty^+ = 2\Pi/\kappa = 2.865$ at $U_\infty^+ = 286.5$, $\log_{10} Re_{\tau,\delta} = 46.60$, $\log_{10} Re_{\Delta^*} = 47.21$, $\log_{10} Re_\delta = 49.06$ for $\kappa=0.384, \Pi=0.55$).
- **Outer length-scale conversion:** $\beta_{\mathrm{eff}}^{(\Delta_{1.25})} = 1.25\,\beta_{\mathrm{eff}}^{(\delta_{99})}$; $\beta_{\mathrm{eff}}^{(\Delta^*)} = I_1\,\beta_{\mathrm{eff}}^{(\delta_{99})}$; $\beta_{\mathrm{eff}}^{(\delta)} = (\delta/\delta_{99})\,\beta_{\mathrm{eff}}^{(\delta_{99})}$. The physical product $\beta_{\mathrm{eff}} Y$ is invariant.

---

## 2. Quantitative Validation Against Two Independent DNS Databases

We downloaded and analyzed 13 ZPG TBL profiles spanning $Re_\tau = 446\text{--}1989$ (Torroja low-$Re$, Simens et al. 2009: $Re_\theta = 1100, 1551, 1968$; KTH spectral DNS, Schlatter & Örlü 2010: $Re_\theta = 2540, 3030, 3630, 4060$; Torroja high-$Re$, Sillero et al. 2013: $Re_\theta = 4000, 4500, 5000, 5500, 6000, 6500$ plus the 15,361-point `tbl.xdata` streamwise record) and two Torroja channel DNS profiles ($Re_\tau = 2003$ Hoyas & Jiménez 2006; $Re_\tau = 4179$ Lozano-Durán & Jiménez 2014).

### 2.1 Streamwise momentum-integral & $C_0'(\epsilon)$ convergence (`tbl.xdata`, $\kappa = 0.384$)

| $Re_\theta$ | $Re_\tau$ | $I_1$ | $G$ | $c_n$ | $\frac{\mathrm{d}\theta/\mathrm{d}x}{C_f/2}$ | $\beta_{\mathrm{PG}}$ | $\Delta^{*\prime}$ (DNS) | $\Delta^{*\prime}$ (Thm. 1) | $\beta_\infty$ (`xdata`, $hw$=1600) | $\beta_\infty$ ($\mathcal{A}_{c_n}$) | $\beta_\infty$ ($\mathcal{A}_{c_n}+C_0'\kappa\epsilon^2$) | $\beta_\infty$ (global fit) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4500 | 1437 | 4.308 | 7.131 | 0.339 | 1.0219 | $+0.0030$ | 0.0601 | 0.0567 | 1.090 | 0.814 | 1.183 | 1.117 |
| 5000 | 1571 | 4.370 | 7.188 | 0.345 | 1.0146 | $-0.0074$ | 0.0588 | 0.0559 | 1.057 | 0.802 | 1.153 | 0.999 |
| 5500 | 1709 | 4.409 | 7.231 | 0.351 | 1.0381 | $-0.0035$ | 0.0570 | 0.0551 | 0.856 | 0.794 | 0.850 | 0.928 |
| 6000 | 1848 | 4.439 | 7.243 | 0.354 | 1.0091 | $-0.0192$ | 0.0561 | 0.0545 | 0.926 | 0.787 | 0.974 | 0.876 |

*Notes:* At $Re_\theta = 6500$, $\beta_{\mathrm{PG}} = -0.0441$ (slight outlet effect) and $\tau_{\max} = 1.0046$ at $Y = 0.014$, explaining why $\tau^+(0.10) = 0.9812$ sits $+0.0068$ above the asymptotic value $0.9744$. Window sensitivity (`hw` $\in \{200, 400, 800, 1200\}$, polynomial degree 1 vs 2) gives `dth/(Cf/2)` stable within $1.008\text{--}1.016$ at $Re_\theta = 6000$, while local `beta_inf_xdata` fluctuates over $[0.389, 1.033]$ due to tiny sampling ripples in $u_\tau(x)$; smoothing over $Re_\theta \in [4200, 6400]$ via a global quadratic in $\ln x$ eliminates this jitter and tracks $\beta_\infty$ decaying cleanly from $1.117 \to 0.876$ toward $\beta_{\mathcal{A}_{c_n}} = 0.787 \to (\kappa I_1)^{-1} = 0.587$. Including the exact SymPy $C_0'(\epsilon)\kappa\epsilon^2$ term closes the remaining gap at $Re_\theta = 5500$ ($0.856$ vs $0.850$) and $6000$ ($0.926$ vs $0.974$).

### 2.2 Full 2D RANS momentum budget at $Re_\theta = 6000$ ($Re_\tau = 1847.7$)

Quadrature convergence: $|\text{Simpson} - \text{Trapezoid}| = 1.27\times 10^{-6}$ at $Y = 0.15$.

| $Y$ | $y^+$ | $\tau^+_{\mathrm{DNS}}$ | $1+\int(\mathrm{adv}_{\mathrm{FD}}+\partial_x(P+\langle u'^2\rangle))$ | Residual | $1+\int\mathrm{wlaw}$ | $\tau^+_{\mathrm{asym},c_n}$ | $\tau^+_{\mathrm{asym}}+A_1\frac{\epsilon Y}{I_1}$ | $\mathrm{adv}_{\mathrm{FD}}$ | $\mathrm{adv}_{\mathrm{asym},c_n}$ | $\int\partial_x\langle u'^2\rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0205 | 37.9 | 1.00396 | 0.99678 | $+0.00718$ | 0.99655 | 0.99693 | 0.99715 | $-0.2321$ | $-0.2144$ | $-0.0001$ |
| 0.0508 | 93.9 | 0.99210 | 0.98866 | $+0.00344$ | 0.98639 | 0.98941 | 0.98995 | $-0.3005$ | $-0.2851$ | $-0.0000$ |
| 0.0803 | 148.3 | 0.97955 | 0.97925 | $+0.00030$ | 0.97456 | 0.98060 | 0.98145 | $-0.3483$ | $-0.3245$ | $+0.0001$ |
| 0.0995 | 183.9 | 0.97183 | 0.97239 | $-0.00056$ | 0.96609 | 0.97423 | 0.97527 | $-0.3787$ | $-0.3448$ | $+0.0002$ |
| 0.1205 | 222.6 | 0.96413 | 0.96429 | $-0.00016$ | 0.95636 | 0.96683 | 0.96810 | $-0.4145$ | $-0.3640$ | $+0.0004$ |
| 0.1488 | 274.9 | 0.95352 | 0.95218 | $+0.00134$ | 0.94239 | 0.95610 | 0.95766 | $-0.4663$ | $-0.3869$ | $+0.0008$ |
| 0.1988 | 367.3 | 0.92802 | 0.92735 | $+0.00067$ | 0.91579 | 0.93528 | 0.93738 | $-0.5533$ | $-0.4221$ | $+0.0015$ |
| 0.2989 | 552.2 | 0.85762 | 0.86300 | $-0.00537$ | 0.85628 | 0.88694 | 0.89008 | $-0.7768$ | $-0.4826$ | $+0.0031$ |

*Near-wall residual diagnosis:* All four KTH profiles satisfy $\tau_{\max} = 1.00000$ and $\tau^+(0.02) = 0.9966\text{--}0.9983 < 1$ (matching $1+\int\mathrm{adv} = 0.9968$), whereas all six Torroja high-$Re$ profiles have a small $+0.0020$ to $+0.0047$ overshoot at $Y \approx 0.015$, explaining the $+0.0072$ residual at $Y = 0.02$ in `Re_theta=6000`. Across all 13 profiles ($Re_\tau = 446\text{--}1989$, see `outputs/summary.json`), the closure-free asymptotic stress $\tau^+_{\mathrm{asym},c_n}$ matches KTH-3630 ($Re_\tau = 1145$) to $+0.0002$ at $Y=0.10$ ($0.9752$ vs $0.9750$) and $-0.0037$ at $Y=0.15$ ($0.9526$ vs $0.9563$). Beyond $Y \approx 0.12$, $\mathrm{adv}_{\mathrm{FD}}$ becomes steeper than $\mathrm{adv}_{\mathrm{asym},c_n}$ due to the wake term $-Y(\Xi - \kappa^{-1})/[I_1(1-(G+\kappa^{-1})\epsilon)]$ (Check 6).

### 2.3 ZPG TBL vs. Channel DNS closure comparison

Cubic-spline vs. tabulated $\Xi$ check: $\max|\Xi - \Xi_{\mathrm{spline}}| \le 0.0015$ across $[0.05, 0.45]$ for all four cases.

| Case | Window $[Y_1, Y_2]$ | $y^+$ range | $\kappa_{\mathrm{fit}}$ | $S_0^{\mathrm{fit}}$ | $\beta_\tau = -\partial_Y\tau^+$ | $c_\nu = -\frac{\partial_Y \nu_T^+}{\nu_T^+}$ | $c_\ell = -\frac{\partial_Y \ell_m}{\ell_m}$ | $S_0/\beta_\tau$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| ZPG Torroja $Re_\tau=1989$ | $[0.05, 0.11]$ | $100\text{--}216$ | 0.470 | $+4.159$ | 0.302 | $+1.588$ | $+1.544$ | $+13.79$ |
| ZPG Torroja $Re_\tau=1989$ | $[0.05, 0.15]$ | $100\text{--}295$ | 0.470 | $+4.141$ | 0.324 | $+1.553$ | $+1.483$ | $+12.78$ |
| ZPG KTH $Re_\tau=1272$ | $[0.05, 0.11]$ | $66\text{--}136$ | 0.489 | $+3.850$ | 0.395 | $+1.532$ | $+1.487$ | $+9.74$ |
| Channel Torroja $Re_\tau=2003$ | $[0.20, 0.45]$ | $404\text{--}898$ | 0.407 | $+1.249$ | 1.001 | $+1.177$ | $+0.850$ | $+1.25$ |
| Channel Torroja $Re_\tau=4179$ | $[0.05, 0.15]$ | $212\text{--}625$ | 0.383 | $-0.001$ | 1.046 | $+0.979$ | $+0.515$ | $0.00$ |
| Channel Torroja $Re_\tau=4179$ | $[0.20, 0.45]$ | $842\text{--}1877$ | 0.427 | $+1.075$ | 1.006 | $+1.159$ | $+0.826$ | $+1.07$ |

The channel DNS at $Re_\tau = 4179$ reproduces MN23's overlap parameters ($\kappa \approx 0.417, S_0 \approx 1.15, S_0/\beta_\tau \approx 1.1\text{--}1.25$) on $[0.20, 0.45]$ and shows the inner hump on $[0.05, 0.15]$. In ZPG TBL at $Re_\tau = 1989$, $\beta_\tau = 0.30\text{--}0.32$ is $3\times$ smaller than channel, yet the fitted slope of $\Xi$ is $+4.16$ — confirming that the wake/inner-hump transition completely dominates $\Xi(Y)$ at DNS $Re_\tau$ and that $S_0/\beta_\tau$ is **not** constant across flow geometries in this range.

---

## 3. High-$Re$ Extrapolation and Sensitivity (`outputs/high_re_asymptotics.csv`)

Using a self-consistent Coles composite profile ($\kappa = 0.384, B_0 = 4.17, \Pi = 0.55$; $C_w = 2.865, I_1^{(\delta)} = 4.037, G = 7.060$), parameterized by the friction Reynolds number $Re_{\tau,\delta} \equiv \delta u_\tau/\nu$ (with $Re_\delta \equiv \delta U_\infty/\nu = U_\infty^+ Re_{\tau,\delta}$):

| $Re_{\tau,\delta}$ | $Re_\delta$ | $Re_{\tau,99}$ | $U_\infty^+$ | $\delta_{99}/\delta$ | $I_1^{(\delta_{99})}$ | $\beta_{\delta,\infty}$ | $\beta_{99,\infty}$ | $\beta_{99}^{\mathrm{int}}(0.1)$ | $\beta_{99}^{\mathrm{loc}}(0.1)$ | $S_0^{L,\mathrm{int}}(0.1)$ | $S_0^{\mathrm{ML}}(0.1)$ | $\beta_\delta(\alpha=\frac{1}{2})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^3$ | $2.5\times 10^4$ | $9.3\times 10^2$ | 25.02 | 0.923 | 4.37 | 0.863 | 0.797 | 0.236 | 0.324 | $+0.283$ | $-0.307$ | 0.239 |
| $10^4$ | $3.1\times 10^5$ | $9.1\times 10^3$ | 31.02 | 0.908 | 4.44 | 0.815 | 0.740 | 0.292 | 0.369 | $+0.350$ | $-0.380$ | 0.221 |
| $10^6$ | $4.3\times 10^7$ | $8.8\times 10^5$ | 43.01 | 0.881 | 4.58 | 0.763 | 0.672 | 0.356 | 0.415 | $+0.428$ | $-0.464$ | 0.202 |
| $10^8$ | $5.5\times 10^9$ | $8.6\times 10^7$ | 55.01 | 0.856 | 4.72 | 0.735 | 0.629 | 0.388 | 0.435 | $+0.466$ | $-0.506$ | 0.193 |
| $10^{12}$ | $7.9\times 10^{13}$ | $8.1\times 10^{11}$ | 78.99 | 0.811 | 4.98 | 0.706 | 0.573 | 0.413 | 0.445 | $+0.495$ | $-0.537$ | 0.182 |
| $10^{60}$ | $3.7\times 10^{62}$ | $4.6\times 10^{59}$ | 366.8 | 0.457 | 8.84 | 0.658 | 0.300 | 0.279 | 0.283 | $+0.334$ | $-0.363$ | 0.166 |
| $10^{100}$ | $6.1\times 10^{102}$ | $2.5\times 10^{99}$ | 606.7 | 0.249 | 16.20 | 0.653 | 0.163 | 0.155 | 0.156 | $+0.186$ | $-0.201$ | 0.164 |

Sensitivity at $Re_{\tau,\delta} = 10^4$ over $\kappa \in [0.379, 0.390]$ and $\Pi \in [0.45, 0.65]$: $\beta_{\delta,\lim} = (1+\Pi)^{-1} \in [0.606, 0.690]$, $\beta_{99}^{\mathrm{int}}(0.10) \in [0.268, 0.320]$, $\beta_{99}^{\mathrm{loc}}(0.10) \in [0.339, 0.404]$.

---

## 4. Figure

![ZPG TBL non-parallelism summary](outputs/zpg_nonparallel_summary.png)

*(a) Total shear stress $\tau^+(Y)$ vs. DNS momentum integral, exact wall-law identity, and Theorem 1 at $Re_\theta = 6000$; (b) local advection $-\delta_{99} u_\tau^{-2}(U\partial_x U + V\partial_y U)$ vs. $(U^+/U_\infty^+)^2$ asymptotic law and fixed-$Y$ limit; (c) $\Xi(Y)$ comparison between ZPG TBL and channel DNS; (d) high-$Re$ asymptotics contrasting $\beta_{\delta,\infty}$, $\beta_{99,\infty}$, fixed $y/\delta = 0.1$, and Kaplun $\alpha = 1/2$.*

---

## 5. Reproduction Commands

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001631/symbolic_derivations.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001631/analyze_zpg_nonparallel.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001631/extra_diagnostics.py
```

Total runtime: ~4 seconds on 1 CPU core, < 200 MB RAM.

---

## 6. Sources Opened

- Monkewitz & Nagib (2023), *J. Fluid Mech.* 967, A15 (`https://arxiv.org/html/2303.08071` and PDF Figs. 7–8; `doi:10.1017/jfm.2023.448` redirected to Cloudflare).
- Baxerras, Vinuesa & Nagib (2023/2024), *J. Fluid Mech.* 987, R8 (`https://arxiv.org/html/2311.11675` and PDF Figs. 2, 5, Table 1).
- Hoyas, Vinuesa, Schmid & Nagib (2024), `https://arxiv.org/html/2311.05204`.
- Monkewitz (2024), `https://arxiv.org/html/2402.14729`.
- Nagib (2025), `https://arxiv.org/html/2505.18718`.
- DNS datasets downloaded into `data/`:
  - Sillero, Jiménez & Moser (2013), *Phys. Fluids* 25, 105102 (`https://torroja.dmt.upm.es/turbdata/blayers/high_re/`).
  - Simens et al. (2009) / Torroja low-$Re$ (`https://torroja.dmt.upm.es/turbdata/blayers/low_re/profiles/`).
  - Schlatter & Örlü (2010), *J. Fluid Mech.* 659, 116–126 (`https://www.mech.kth.se/~pschlatt/DATA/`).
  - Hoyas & Jiménez (2006), *Phys. Fluids* 18, 011702 & Lozano-Durán & Jiménez (2014), *Phys. Fluids* 26, 011702 (`https://torroja.dmt.upm.es/channels/data/statistics/`).
