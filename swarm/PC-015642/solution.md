# PC-015642: Effect of Higher-Dimensional Operators from Dimensional Reduction on SU(2) Gauge-Higgs Transition Thermodynamics

## Exact Scope & Summary of Findings

We quantitatively determine the equilibrium phase-transition observable shifts ($\delta T_c/T_c$, $\delta y_c/y_c$, $\delta\Delta\langle\Phi^\dagger\Phi\rangle_c$, $\delta L/L$, $\delta\alpha/\alpha$, $\delta\sigma_3/\sigma_3$) induced by dimension-six (and diagnostic dimension-eight) operators omitted in the truncated super-renormalizable 3D EFT of:
1. **Minimal 3D SU(2) + fundamental Higgs** (pure bosonic hard-mode $\mathcal{O}(g^6)$ operators from `arXiv:2605.15176v2/anc/SM_HDO.txt` plus soft temporal gauge modes $W_0^a$ at $\mathcal{O}(g^3/\pi)$), and
2. **The 4D SU(2) + doublet + real singlet dark-sector model** of `arXiv:2405.18349` App. C (eq. `eq:lag-4d`), with 4D one-loop RG running of all nine parameters from the zero-temperature input scale $\mu_0$ (baseline $\mu_0 = v_0 = 246$ GeV, with explicit sensitivity across $\mu_0 \in \{125, 173, 246, M_s\}$ GeV and no running) to the optimal thermal matching scale $\bar\mu = 4\pi e^{-\gamma_E} T$ (`arXiv:2405.18349` App. C.3), covering the $\mathbb{Z}_2$-symmetric slice ($\sin\theta = \mu_3 = 0$), a reproduced positive-$x$ `BM-B` scan ($\mu_3 = 140$ GeV, matching `arXiv:2405.18349` Fig. 6), and our own $\mu_3 = 0$ cubic-portal benchmark slice probing both small positive $x$ and the negative-quartic regime $x_{\rm bar} \le 0$ stabilized by $c_{6,3} > 0$.

Our analysis is strictly perturbative within the 3D EFT (LO through NLO direct + N$^2$LO/N$^4$LO Feynman-Hellmann diagnostics; exact 2-field doublet+singlet soft-EFT minimization as the model-internal benchmark for singlet truncation). It does **not** capture nonperturbative SU(2) magnetic-sector dynamics near or above the critical endpoint $x_* = 0.0983(15)$ (`arXiv:2507.16905`, `arXiv:2205.07238`)—above which the SU(2)-Higgs theory has a smooth crossover rather than a first-order transition—or uncomputed 2-loop lattice-to-$\overline{\mathrm{MS}}$ counterterms for $c_{6,3}$ (`arXiv:2510.26878`).

### Headline Quantitative Results
1. **Universal softer-EFT cubic-to-sextic law ($x \in \mathbb{R}$, $c_6 > 0$):** For $V(\varphi) = \frac{y}{2}\varphi^2 + \frac{x}{4}\varphi^4 + \frac{\hat c_6}{8}\varphi^6 - E\varphi^3$ (with $E = \frac{1}{16\pi}$ for SU(2), $E = \frac{1}{6\pi}$ for U(1), $\varphi = \sqrt{2}|\Phi|/g_3$), all equilibrium shifts at $T_c$ depend on a single dimensionless variable $\bar r \equiv 27 E^2 \hat c_6 / x^3$ for $x > 0$ (giving $\bar r_{\rm SU(2)} = \frac{27 \hat c_6}{256\pi^2 x^3}$ and $\bar r_{\rm U(1)} = \frac{3\hat c_6}{4\pi^2 x^3}$), and continue smoothly through $x=0$ to $x<0$ via $\kappa = x/[(2E)^{2/3}\hat c_6^{1/3}]$. Exact thresholds for $|\delta\alpha/\alpha_0| = 1\%, 5\%, 10\%$ are $\bar r = 0.03435, 0.18458, 0.40569$, i.e. $\hat c_6 / x^3 = 3.214, 17.273, 37.964$ in SU(2) (vs. $0.452, 2.429, 5.339$ in U(1)).
2. **Minimal SU(2)+Higgs: temporal $W_0^a$ dominates hard modes across all dim-6 operators and invalidates the truncated softer EFT for strong transitions:**
   - For **`BM-A`** ($g^2 = 0.50$, pure doublet $m_D^2 = \frac{5}{6}g^2 T^2$, $h_3 = \frac{1}{2}g_3^2$): integrating out $W_0^a$ shifts $\alpha(T_c)$ by **$-1\% / -5\% / -10\%$** at $x = 0.0439 / 0.0241 / 0.0178$ (reaching **$-14.2\%$** at $x=0.015$ and **$-58.0\%$** at $x=0.005$ in the full soft EFT), or **$x = 0.0369 / 0.0220 / 0.0167$** when the same-order soft-$W_0^a$ gauge-kinetic screening $Z_W(\varphi)/Z_W(0)$ is also included (**$-12.7\%$** at $x=0.015$). Hard-mode dim-6 operators only reach $1\% / 5\% / 10\%$ at much smaller $x$: $0.0089 / 0.0051 / 0.0039$ ($c_{6,\rm hard}$) and $0.0060 / 0.0026 / 0.0018$ ($a_{H^2 W^2}^{\rm hard}$). All minimal SU(2)+Higgs thresholds lie well below $x_* = 0.0983(15)$.
   - For **SM-like** ($g^2 = 0.42$, $n_f = 3$ Weyl doublet generations, $m_D^2 = \frac{11}{6}g^2 T^2$): full soft $W_0^a$ hits $1\%/5\%/10\%$ at $x = 0.0273 / 0.0149 / 0.0111$ (or $0.0245 / 0.0142 / 0.0107$ with $Z_W(\varphi)$).
   - For **stronger coupling ($g^2 = 0.90$, `BM-B` gauge coupling, $m_D^2 = \frac{5}{6}g^2 T^2$)**: full soft $W_0^a$ hits $1\%/5\%/10\%$ at $x = 0.0592 / 0.0324 / 0.0241$ (or $0.0468 / 0.0288 / 0.0221$ with $Z_W(\varphi)$); hard $c_6$ hits $1\%/5\%$ at $x = 0.0160 / 0.0091$.
   - This sharpens and partially overturns the qualitative remark in `arXiv:2405.18349` Sec. `sec:higher:dim` that temporal-scalar and hard-mode sextic contributions are "negligible in practice": across the `BM-A` scan $x \in [0.0054, 0.068]$ (`arXiv:2405.18349` Fig. 6), temporal $W_0^a$ shifts reach $\mathcal{O}(50\%)$ at the strong end.
   - **Hard-mode vs. soft-$W_0^a$ non-sextic dim-6 operators:** The **hard-mode** gauge-kinetic operator $a_{H^2 W^2}^{\rm hard}|\Phi|^2 W_{ij}^2$ exceeds $c_{6,\rm hard}$ for $x \gtrsim 0.02$ (e.g. $-0.083\%$ vs $-0.030\%$ at $x=0.050, g^2=0.90$), though both remain $<0.1\%$ there, and the **hard-mode** derivative operator $c_{dH2}^{\rm hard}(\partial_i |\Phi|^2)^2$ shifts $\sigma_3$ by $\le +0.14\%$ across all scanned minimal SU(2) points. However, the **same-order soft-$W_0^a$ 1-loop contributions** to those exact two operators are **~30× larger**: $a_{H^2 W^2, A_0} = -\frac{g_3^4}{384\pi m_D^3}$ (from KLRS $Z_W = 1 + \frac{g_3^2}{24\pi M_{W_0}}$, `arXiv:2405.18349` Eq. `eq:soft-DR`) has opposite sign and at `BM-A` ($x=0.015$, $\varphi_0=2.653$) gives $Z_W - 1 = -0.542\%$, shifting $\delta y_c/y_{c,0} = +1.70\%$ and $\delta R = +5.27\%$ standalone (linear $-9(Z_W-1) = +4.88\%$, vs. hard $-0.160\%$) and offsetting $c_{6,A_0}$ from $-18.84\%$ to $-16.02\%$ (and `soft` from $-14.22\%$ to $-12.72\%$; 60% cancellation at $x=0.050$). Similarly, $c_{dH2, A_0} = +\frac{g_3^4}{512\pi m_D^3}$ gives $Z_\phi - 1 = +0.407\%$ at `BM-A` ($x=0.015$), shifting $\sigma_3$ by $+0.0610\%$ (baseline; exact wall-profile factor $0.15$) / $+0.0500\%$ (on top of $c_{6,A_0}$), vs. hard $+0.0016\%$ (up to $+1.51\%$ baseline / $+0.18\%$ on $c_{6,A_0}$ at $x=0.003$, and $+3.58\%$ / $+0.27\%$ at $g^2=0.90$, $x=0.003$).
3. **Exact hard-mode SU(2)+Higgs gauge-invariant dim-6 basis (from `2605.15176v2/anc/SM_HDO.txt`):** Eliminating $|D^2 H|^2$, $(D_i W_{ij})^2$, $J_i^a D_j W_{ij}^a$, and $|D_i H|^2 |H|^2$ cancels **all** $\xi$ and $\xi^2$ terms identically (verified symbolically in `verify_matching.py`), yielding (in units $\mathcal{I}_3^{b,0} = \zeta(3)/(128\pi^4 T^2)$, pure bosonic $g_s = g_Y = y_t = Z_f = 0$):
   $$c_{6,\rm hard}^{\rm SU(2)} = \frac{\zeta(3)}{128\pi^4}\left(\frac{3}{16}g^6 + \frac{1}{6}g^4\lambda_\phi - \frac{35}{3}g^2\lambda_\phi^2 + \frac{104}{3}\lambda_\phi^3\right),$$
   $$c_{dH2}^{\rm hard} = \frac{\zeta(3)}{256\pi^4}\left(\frac{23}{16}g^4 - 10 g^2\lambda_\phi + 4\lambda_\phi^2\right), \qquad a_{H^2 W^2}^{\rm hard} = \frac{\zeta(3)}{128\pi^4}\left(\frac{101}{96}g^4 - \frac{1}{4}g^2\lambda_\phi\right).$$
4. **Literature typo caught in `arXiv:2405.18349` Eq. `eq:dim6` (factor of 3):** Exact tree-level elimination of $S$ from `eq:lag-4d` ($V \supset \frac12 m_{s,3}^2 S^2 + \frac12 \mu_{m,3} |\Phi|^2 S + \frac12 \lambda_{m,3} |\Phi|^2 S^2 + \frac13 \mu_{3,3} S^3$) gives
   $$c_{6,S}^{\rm tree} = \frac{\lambda_{m,3}\mu_{m,3}^2}{8 m_{s,3}^4} - \frac{\mu_{3,3}\mu_{m,3}^3}{24 m_{s,3}^6} = \frac{\mu_{m,3}^2}{24}\left(\mathbf{3}\,\frac{\lambda_{m,3}}{m_{s,3}^4} - \frac{\mu_{m,3}\mu_{3,3}}{m_{s,3}^6}\right),$$
   whereas `eq:dim6` omits the factor of **3** on $\lambda_{m,3}/m_{s,3}^4$. With 1-loop RG running from $\mu_0 = 246$ GeV, this typo shifts $L/T_c^4$ by **$+14.7\%$ to $+81.3\%$** across the reproduced `BM-B` scan ($\mu_3 = 140$ GeV, $\lambda_m \in [2.0, 2.55]$; $+72.1\%$ at $\lambda_m = 2.5$) and by **$+137.4\%$** at our separate $\mu_3 = 0$ negative-$x$ cubic-portal benchmark `CP-neg` ($M_s=325$ GeV, $\sin\theta=0.20, \lambda_m=2.5, \mu_3=0$). We also supply the complete exact 1-loop tadpole-cancelled singlet matching through $c_{8,S}$ (verified symbolically and against the exact 2-field potential to ratio $0.9979$ at $\varphi=0.10$) and the tree-level derivative operator $c_{dH2,S} = \frac{\mu_{m,3}^2}{8 m_{s,3}^4}(\partial_i|\Phi|^2)^2$.
5. **Singlet-induced 3D EFT validity boundaries (with 1-loop 4D RG running to $\bar\mu = 4\pi e^{-\gamma_E} T$ from $\mu_0 = 246$ GeV, vs. exact 2-field soft EFT):**
   - **$\mathbb{Z}_2$ singlet ($g^2=0.50, M_\phi=125\text{ GeV}, v_0=246\text{ GeV}, \lambda_s=1.0$):** With 1-loop RG running from $\mu_0 = 246$ GeV, the truncated super-renormalizable EFT (`TRUNC`) reaches $5\%$ latent-heat error at **$x_{\rm bar} = 0.161 / 0.154 / 0.154 / 0.164$** for $M_s = 220 / 280 / 350 / 450$ GeV (compared to $0.140 / 0.125 / 0.114 / 0.106$ without running). **Crucially, all of these `TRUNC` 5% thresholds lie well above the SU(2)-Higgs critical endpoint $x_* = 0.0983(15)$**, where the physical theory no longer has a first-order transition and the perturbative latent heat is not physically meaningful. **Throughout the physically meaningful first-order range $0 < x < x_*$**, `TRUNC` never reaches 5% accuracy for $M_s = 220\text{--}450$ GeV: right below the endpoint ($x \to x_*^-$), its latent-heat error is already **$+25.8\%$ to $+35.7\%$** ($+35.7\%, +27.5\%, +25.8\%, +31.1\%$ for $M_s = 220, 280, 350, 450$ GeV), growing to **$+153\%$ to $+211\%$** at $x = 0.05$ and **$+448\%$ to $+555\%$** at $x = 0.03$. Adding the sextic (`+C6`) cuts the error at $x \to x_*^-$ to **$-0.78\%$ to $-2.54\%$** and keeps $|{\delta L}/L_{2f}| < 5\%$ inside the physical first-order region down to **$x_{\rm bar} = 0.078 / 0.060 / 0.046 / 0.030$** for $M_s = 220 / 280 / 350 / 450$ GeV (note that at $M_s = 450$ GeV, reaching $x \le x_*$ requires $\lambda_m(\bar\mu) \ge 7.0$, straining 4D perturbativity).
   - **Starting-scale ($\mu_0$) dependence ($\mathbb{Z}_2$ singlet):** Lowering $\mu_0$ increases $\ln(\bar\mu/\mu_0)$ and drives $\lambda_m(\bar\mu)$ higher, monotonically raising the `TRUNC` 5% threshold: for $M_s = 280\text{--}450$ GeV it moves from $x = 0.106\text{--}0.125$ (no running) to **$0.140\text{--}0.152$** ($\mu_0 = M_s$), **$0.154\text{--}0.164$** ($\mu_0 = 246$ GeV), **$0.161\text{--}0.181$** ($\mu_0 = 173$ GeV), and **$0.167\text{--}0.199$** ($\mu_0 = 125$ GeV; at $M_s = 450$ GeV, $\lambda_m(\bar\mu)$ exceeds $4\pi$ before reaching $x_*$). The `+C6` 5% threshold shifts more modestly: $x = 0.036\text{--}0.078$ ($\mu_0 = M_s$), $0.030\text{--}0.078$ ($\mu_0 = 246$ GeV), $0.021\text{--}0.078$ ($\mu_0 = 173$ GeV), and $0.041\text{--}0.077$ for $M_s = 220\text{--}350$ GeV ($\mu_0 = 125$ GeV).
   - **Reproduced `BM-B` scan (`arXiv:2405.18349` Fig. 6, positive $x < x_*$):** Because `arXiv:2405.18349` Eq. `eq:BMB` ($g^2=0.90, \lambda_s=1.0, \sin\theta=0.20, M_\phi=125\text{ GeV}, M_s=325\text{ GeV}, v_0=246\text{ GeV}$) omits $\mu_3$, choosing **$\mu_3 = 140$ GeV** with 1-loop running from $\mu_0 = 246$ GeV closely reproduces Fig. 6's published range $x \in [0.017, 0.098]$ across $\lambda_m \in [2.00, 2.55]$: we obtain **$x_{\rm bar} \in [0.0192, 0.0954]$** (at $T_c^{2f}$, with $m_S/T_c = 1.29\text{--}1.37$ vs. the paper's $m_{s,3}/T \sim 4/3$). Thus `BM-B` stays strictly at **positive** $x < x_*$ throughout the published scan (turning negative only past the scan at $\lambda_m \gtrsim 2.64$). Across this published `BM-B` scan, tree-level $c_{6,S}$ provides $83\%$ of $c_{6,\rm tot}$; `TRUNC` overestimates $L/T_c^4$ by **$+24.7\%$ (at $\lambda_m=2.0, x=0.095$) to $+830\%$ (at $\lambda_m=2.55, x=0.019$; $+505\%$ at $\lambda_m=2.50$)**, whereas `+C6` cuts the error to **$-3.8\%$ to $-15.8\%$** ($-13.8\%$ at $\lambda_m=2.50$, dim-8 ratio $0.145$).
   - **Our $\mu_3 = 0$ cubic-portal benchmark slice (distinct from `BM-B`):** For $g^2=0.90, \lambda_m=2.5, \lambda_s=1.0, \mu_3=0$ ($\mu_0=246$ GeV), the `TRUNC` 5% threshold lies above $x_*$ for $M_s = 325\text{--}600$ GeV ($x = 0.121, 0.122, 0.112$ at $\sin\theta = 0.034, 0.108, 0.138$, giving $+17.0\%, +14.3\%, +8.8\%$ error at $x_*$ and $+152\%, +117\%, +71\%$ at $x=0.05$), and drops below $x_*$ only at heavy mass $M_s = 800$ GeV ($x = 0.079$ at $\sin\theta = 0.163$, $m_S/T_c \approx 5.3$; $+2.4\%$ at $x_*$ and $+19.9\%$ at $x=0.05$). Keeping $c_6$ keeps errors $< 5\%$ down to $x = 0.087, 0.079, 0.035$ for $M_s = 325, 450, 600$ GeV (and $\le 1.0\%$ at $x = 0.05$ for $M_s = 800$ GeV). At our negative-$x$ benchmark **`CP-neg`** ($M_s=325$ GeV, $\sin\theta=0.20, \lambda_m=2.5, \mu_3=0$—**not** `BM-B`), $x_{\rm bar} = -0.152$ at $T_c^{2f} = 186.1$ GeV ($-0.170$ at $T_c^{c_6} = 181.3$ GeV; $m_S/T_c = 1.33$): `TRUNC` has no physical transition, while `+C6` itself fails by **$-43.3\%$** in $L/T_c^4$ (with dim-8 ratio $0.268$; vs. $-49.9\%$ without running).
   - **Derivative operator $c_{dH2,S}$ & 3D RG running:** Tree-level $c_{dH2,S}$ shifts $\sigma_3$ by $+0.15\%$ to $+0.49\%$ (exact 2-field metric $Z_{\rm eff}(\varphi) = 1 + (dS_{\rm min}/d\varphi)^2$) across the `BM-B` ($\mu_3=140$ GeV) scan, matching the dim-6 operator prediction ($+0.12\%$ to $+0.51\%$), and reaches $+1.61\%$ (`2f`) vs. $+2.36\%$ (`dim-6`) at `CP-neg`. Two-loop 3D $\overline{\mathrm{MS}}$ running from `arXiv:2510.26878` over $\mu_3 \in [g_3^2, 2\pi T]$ shifts $x$ by $+0.0002$ ($c_6=10^{-3}$) to $+0.0037$ ($c_6=0.02$), and $c_6$ by $-0.24\%$ to $-4.75\%$.

---

## 1. Exact Matching, 4D 1-Loop RG Running & Field-Redefinition Verification (`verify_matching.py`)

### 1.1 Pure SU(2)+Higgs 1-Loop Hard Dim-6 Operators
From `arXiv:2605.15176v2/anc/SM_HDO.txt` (setting $g_s = g_Y = y_t = 0$; $V = \lambda_4 |H|^4$, $m_W^2 = \frac12 g_w^2 |H|^2$), we verify the sum-integral normalization $\mathcal{I}_3^{b,0} = \frac{\zeta(3)}{128\pi^4 T^2}$ and $\mathcal{I}_3^{f,0} = 7\mathcal{I}_3^{b,0}$ against:
- SM top-quark term $-2 T^2 y_t^6 \mathcal{I}_3^{f,0} = -\frac{7\zeta(3)}{64\pi^4} y_t^6 |H|^6$,
- Pure-scalar doublet $(6^3 + 3\cdot 2^3)/6 = 40 = 640/16$,
- Abelian-Higgs gauge term ($g_Y = 2g$): $\frac{1}{16} g_Y^6 \frac{\zeta(3)}{128\pi^4} = \frac{\zeta(3)}{32\pi^4} g^6$, matching `arXiv:2503.18904` eq. `eq:c6:soft:EFT`.

The raw SU(2)+Higgs coefficients (with $Z_f = 0$ for the pure bosonic theory; in `SM_HDO.txt`, `a[D^2 W^2]` also carries SM fermion vacuum polarization $-4/5\,g_w^2 Z_f$) contain $\xi$ and $\xi^2$ terms in `a[H^6]`, `a[D^2 H^4,1/3/4]`, `a[D^4 H^2]`, `a[D^2 W^2]`, and `a[D^2 H^2 W]`. Applying the exact EOM field redefinitions:
1. $H \to H + \epsilon_{D4}(-D^2 H + m_3^2 H + 2\lambda_3 |H|^2 H)$ with $\epsilon_{D4} = -a_{D^4 H^2}$ removes $|D^2 H|^2$, shifting $a_{1,3,4}$ by $+4\lambda_4 \epsilon_{D4}$ and $a_{H^6}$ by $+4\lambda_4^2 \epsilon_{D4}$,
2. $W_i^a \to W_i^a + \dots$ removes $(D_i W_{ij})^2$ and $J_i^a D_j W_{ij}^a$ via $c_J = g_w^2(-a_{D^2 W^2} + a_{D^2 H^2 W}/g_w)$, using the SU(2) Fierz identity $J_j^a J_j^a = |D_i H|^2|H|^2 - \frac12\operatorname{Re}(J_i^2) - \frac12 |J_i|^2$,
3. $H \to H - \frac{a_4'}{2}|H|^2 H$ removes $|D_i H|^2|H|^2$ (or alternatively eliminates $(\partial_i |H|^2)^2 = 2\operatorname{Re}(J_i^2) + 2|J_i|^2$).

SymPy verifies $\partial_\xi c_{6,\rm hard}^{\rm SU(2)} = 0$ and $\partial_\xi c_{dH2}^{\rm hard} = 0$ **identically** (both $\xi$ and $\xi^2$ cancel). Note that the alternative basis (eliminating $(\partial |H|^2)^2$ instead of $|D_i H|^2|H|^2$) has $c_{6,\rm hard}^{\rm alt} = \frac{\zeta(3)}{128\pi^4}(\frac{3}{16}g^6 - \frac{65}{24}g^4\lambda_\phi + \frac{25}{3}g^2\lambda_\phi^2 + \frac{80}{3}\lambda_\phi^3)$, which differs by $7.4\%\text{--}55.4\%$ from $c_{6,\rm hard}^{\rm SU(2)}$; however, restoring the induced $\delta x = 2\epsilon y_c$ and cubic shift $-\frac32 \epsilon E \varphi^5$ restores exact $\mathcal{O}(\epsilon^2)$ invariance of $y_c$ and latent heat:

| $x$ ($g^2=0.5$) | $\delta y_c/y_c$ (Basis 1) | $\delta y_c/y_c$ (Alt. Basis) | $\|\Delta\delta y_c\|$ | $\delta L/L$ (Basis 1) | $\delta L/L$ (Alt. Basis) | $\|\Delta\delta L\|$ |
|---|---|---|---|---|---|---|
| 0.005 | $-1.35911\%$ | $-1.36036\%$ | $1.25\times 10^{-3}\%$ | $-5.22606\%$ | $-5.23553\%$ | $9.47\times 10^{-3}\%$ |
| 0.010 | $-0.17810\%$ | $-0.17814\%$ | $4.43\times 10^{-5}\%$ | $-0.70861\%$ | $-0.70897\%$ | $3.51\times 10^{-4}\%$ |
| 0.020 | $-0.02221\%$ | $-0.02221\%$ | $1.29\times 10^{-6}\%$ | $-0.08879\%$ | $-0.08880\%$ | $1.03\times 10^{-5}\%$ |
| 0.050 | $-0.00130\%$ | $-0.00130\%$ | $9.11\times 10^{-9}\%$ | $-0.00522\%$ | $-0.00522\%$ | $7.27\times 10^{-8}\%$ |

*(Note: in `2405.18349` Sec. II, $\aleph_L$ was independently re-evaluated to 40 digits as $791.930652363945143$, matching the published `791.9306523639452(1)` to $-5.7\times 10^{-14}$.)*

### 1.2 4D One-Loop RG Running & Hard-to-Soft Matching (`2405.18349` App. C.3)
Following `arXiv:2405.18349` App. C.3, the zero-temperature parameters $(g^2, \lambda_\phi, \lambda_m, \lambda_s, \mu_m, \mu_3, m_\phi^2, m_s^2, \mu_1)$ specified at a starting scale $\mu_0$ (baseline $\mu_0 = v_0 = 246$ GeV) are evolved to the optimal thermal scale $\bar\mu = 4\pi e^{-\gamma_E} T$ (where $L_b \equiv 2\ln\frac{\bar\mu e^{\gamma_E}}{4\pi T} = 0$) using the exact 4D one-loop $\beta$-functions of the pure bosonic SU(2)+doublet+real-singlet model (from `arXiv:2103.07467` App. A and `arXiv:2102.11145` App. A, with $g'=y_t=n_f=0$, writing $\tilde\beta_P \equiv (4\pi)^2 \bar\mu\,dP/d\bar\mu$):
$$\tilde\beta_{g^2} = -\frac{43}{3}g^4, \qquad \tilde\beta_{\lambda_\phi} = \frac{9}{8}g^4 - 9g^2\lambda_\phi + 24\lambda_\phi^2 + \frac{1}{2}\lambda_m^2,$$
$$\tilde\beta_{\lambda_m} = \lambda_m\left(-\frac{9}{2}g^2 + 12\lambda_\phi + 4\lambda_m + 6\lambda_s\right), \qquad \tilde\beta_{\lambda_s} = 18\lambda_s^2 + 2\lambda_m^2,$$
$$\tilde\beta_{\mu_m} = -\frac{9}{2}g^2\mu_m + 12\lambda_\phi\mu_m + 4\lambda_m(\mu_m + \mu_3), \qquad \tilde\beta_{\mu_3} = 18\lambda_s\mu_3 + 3\lambda_m\mu_m,$$
$$\tilde\beta_{m_\phi^2} = -\frac{9}{2}g^2 m_\phi^2 + 12\lambda_\phi m_\phi^2 + \lambda_m m_s^2 + \frac{1}{2}\mu_m^2, \qquad \tilde\beta_{m_s^2} = 4\mu_3^2 + \mu_m^2 + 6\lambda_s m_s^2 + 4\lambda_m m_\phi^2,$$
$$\tilde\beta_{\mu_1} = 2(\mu_m m_\phi^2 + \mu_3 m_s^2).$$
Section 5 of `verify_matching.py` derives all nine $\beta$-functions symbolically from the $R_\xi$-gauge one-loop counterterms, confirming $\partial_\xi \tilde\beta_P = 0$ and exact cancellation of all $L_b$ logarithms in the one-loop hard-to-soft matching relations identically. At $L_b = 0$, the exact pure-SU(2) one-loop finite matching constants (`arXiv:2103.07467` Sec. IV; `arXiv:2102.11145` Sec. 4.2) are $g_3^2 = g^2(\bar\mu)T[1 + \frac{2}{3}\frac{g^2(\bar\mu)}{(4\pi)^2}]$ and $\lambda_{\phi,3} = T[\lambda_\phi(\bar\mu) + \frac{3}{8}\frac{g^4(\bar\mu)}{(4\pi)^2}]$. The coupled 9-parameter ODE is integrated via 32-step RK4 (verified to $< 3\times 10^{-10}$ max relative error against `scipy.integrate.solve_ivp(rtol=1e-13)`), and we verified that evaluating $L/T_c^4 = T_c^{-2}\,d\Delta V_3/dT$ with running $\bar\mu(T)$ vs. holding $\bar\mu = \bar\mu(T_c)$ fixed (with explicit $L_b$ terms) changes the 5% validity thresholds by $\le 10^{-4}$ in $x$.

### 1.3 Singlet Integration Out (`2405.18349` App. C)
From `arXiv:2405.18349` `eq:lag-4d` (correcting the obvious power typo $(\Phi^\dagger\Phi)^2 S^{(2)} \to (\Phi^\dagger\Phi) S^{(2)}$ in `eq:lag-4d`), writing $X = \Phi^\dagger\Phi$ and shifting $S = S_0 + \tilde s$ so the tree-level singlet tadpole vanishes ($\partial_S V_S(S_0,0) = 0$), solving $\partial_{\tilde s} V_S = 0$ perturbatively in $X$ gives:
- Tree-level quartic: $-\frac{\mu_{m,3}^2}{8 m_{s,3}^2} X^2$ (matches `eq:reduce:x:effect` and `eq:Gamma3-cubic`).
- **Tree-level sextic:** $+\frac{\mu_{m,3}^2}{24}\left(\mathbf{3}\frac{\lambda_{m,3}}{m_{s,3}^4} - \frac{\mu_{m,3}\mu_{3,3}}{m_{s,3}^6}\right) X^3$ — confirmed both algebraically and diagrammatically (3 placements of the $\frac12\lambda_m X S^2$ vertex with 2 $S$-contractions give $\frac12\cdot\frac12\cdot\frac12 = \frac18$, vs. $-\frac1{24}$ for the $\frac13\mu_3 S^3$ vertex). **`arXiv:2405.18349` eq. `eq:dim6` omits the factor of 3 on $\lambda_{m,3}/m_{s,3}^4$.**
- Tree-level dim-8: $-\frac{\mu_{m,3}^2}{64 m_{s,3}^{10}}(8\lambda_{m,3}^2 m_{s,3}^4 - 8\lambda_{m,3} m_{s,3}^2 \mu_{3,3}\mu_{m,3} - \lambda_{s,3} m_{s,3}^2 \mu_{m,3}^2 + 2\mu_{3,3}^2\mu_{m,3}^2) X^4$.
- Tree-level derivative operator: $+\frac{\mu_{m,3}^2}{8 m_{s,3}^4}(\partial_i X)^2$.
- Complete 1-loop tadpole-cancelled singlet matching (adding $\frac{\mu_{3,3} m_{s,3}}{4\pi}\tilde s$ so $\langle\tilde s\rangle_{X=0}=0$ at 1-loop too, removing the spurious $\frac{\mu_3\mu_m}{8\pi m_s}X$ shift):
  - $\delta m_{\phi,3}^{2,(S1)} = -\frac{\lambda_{m,3} m_{s,3}}{8\pi}$,
  - $\delta\lambda_{\phi,3}^{(S1)} = \frac{-\lambda_{m,3}^2 m_{s,3}^4 + m_{s,3}^2\mu_{m,3}(2\lambda_{m,3}\mu_{3,3}-3\lambda_{s,3}\mu_{m,3}) - \mu_{3,3}^2\mu_{m,3}^2}{32\pi m_{s,3}^5}$,
  - $c_{6,S}^{(1)} = \frac{\lambda_{m,3}^3 m_{s,3}^6 + 3\lambda_{m,3}m_{s,3}^4\mu_{m,3}(-5\lambda_{m,3}\mu_{3,3}+9\lambda_{s,3}\mu_{m,3}) + 3m_{s,3}^2\mu_{3,3}\mu_{m,3}^2(7\lambda_{m,3}\mu_{3,3}-3\lambda_{s,3}\mu_{m,3}) - 7\mu_{3,3}^3\mu_{m,3}^3}{192\pi m_{s,3}^9}$,
  - $c_{8,S}^{(1)}$ (full expression in `compute_hdo_shifts.py`; in $\mathbb{Z}_2$ limit: $-\frac{\lambda_{m,3}^4}{512\pi m_{s,3}^5}$).
- **Direct Taylor self-check (`CHECK B` in `validity_maps_and_checks.py`):** With 1-loop RG running ($\mu_0=246$ GeV), in the $\mathbb{Z}_2$ limit ($M_s=350, \lambda_m=2.5, T=250$ GeV), `(V_2field - V_softer_c6) / (c_{8,S}\varphi^8/16)` equals `1.0073` at $\varphi=0.05$, `0.9979` at $\varphi=0.10$, and `0.9917` at $\varphi=0.20$. In the cubic-portal limit ($M_s=550, \sin\theta=0.20, \lambda_m=2.5, \mu_3=0, T=260$ GeV), `|V_2field - V_softer_c6+c8|` is `8.84e-9` at $\varphi=0.05$ vs `2.22e-6` at $\varphi=0.20$ (ratio $250.5 \approx 4^4 = 256$, reflecting only the expected $\mathcal{O}(\varphi^4/(4\pi)^2)$ 2-loop shift from $\delta S_{\rm 1l}(X)$).

---

## 2. Universal Softer-EFT Cubic-to-Sextic Results ($x > 0, x = 0, x < 0$)

For $V(\varphi) = \frac{y}{2}\varphi^2 + \frac{x}{4}\varphi^4 + \frac{\hat c_6}{8}\varphi^6 - E\varphi^3$, the exact coexistence conditions $V(\varphi_c) = V'(\varphi_c) = 0$ reduce to the depressed cubic $\hat c_6 \varphi_c^3 + x \varphi_c - 2E = 0$ (unique positive root for all $x \in \mathbb{R}$, $\hat c_6 > 0$) and $y_c = \varphi_c(E + \frac14 \hat c_6 \varphi_c^3) > 0$. With $\bar r \equiv 27 E^2 \hat c_6/x^3$ ($x>0$):
$$\frac{\varphi_c}{\varphi_0} = 1 - \frac{4}{27}\bar r + \frac{16}{243}\bar r^2 - \cdots, \qquad R \equiv \frac{\alpha(T_c)}{\alpha_0(T_c)} = \left(\frac{\varphi_c}{\varphi_0}\right)^2 = 1 - \frac{8}{27}\bar r + \frac{112}{729}\bar r^2 - \cdots,$$
matching `arXiv:2503.18904` eq. `eq:R soft analytic estimate` identically.

| $\bar r$ | $\varphi_c/\varphi_0$ | $R = \alpha/\alpha_0$ | $\delta R$ | $y_c/y_{c,0}$ | $\sigma_3/\sigma_{3,0}$ | Linear $1-\frac{8}{27}\bar r$ |
|---|---|---|---|---|---|---|
| 0.010 | 0.998525 | 0.997052 | $-0.295\%$ | 0.999261 | 0.997161 | 0.997037 |
| 0.034 | 0.995038 | 0.990100 | $-0.990\%$ | 0.997506 | 0.990454 | 0.989926 |
| 0.100 | 0.985807 | 0.971816 | $-2.818\%$ | 0.992803 | 0.972734 | 0.970370 |
| 0.200 | 0.972729 | 0.946202 | $-5.380\%$ | 0.985993 | 0.947722 | 0.940741 |
| 0.500 | 0.938725 | 0.881205 | $-11.879\%$ | 0.967485 | 0.883309 | 0.851852 |
| 1.000 | 0.894107 | 0.799428 | $-20.057\%$ | 0.941447 | 0.800521 | 0.703704 |
| 2.000 | 0.830361 | 0.689499 | $-31.050\%$ | 0.900792 | 0.686662 | 0.407407 |
| 5.000 | 0.721634 | 0.520755 | $-47.924\%$ | 0.822073 | 0.507957 | $-0.481481$ |

**Negative-$x$ branch** ($\kappa \equiv x/[(2E)^{2/3}\hat c_6^{1/3}]$, $u \equiv \varphi_c [\hat c_6/(2E)]^{1/3}$ solving $u^3 + \kappa u - 1 = 0$):
$\kappa = +1.0 \to u=0.6823$, $\kappa = 0.0 \to u=1.0000$, $\kappa = -1.0 \to u=1.3247$, $\kappa = -2.0 \to u=1.6180$, $\kappa = -3.0 \to u=1.8794$ (smooth everywhere; no transition exists in the truncated $c_6=0$ EFT for $\kappa \le 0$).

**Abelian-Higgs cross-check (`2503.18904`, $g_0=1$, $y_D = 1/3$):** Reproduces $c_{6,B_0} = \frac{\sqrt{3}g^3}{8\pi} = 0.068916$ identically, giving $\delta R(\text{softer}+c_6) = -6.66\%$ / $\delta R(\text{full soft}) = -6.95\%$ at $x=0.25$, and $-3.80\%$ / $-4.48\%$ at $x=0.30$ (matching the $\mathcal{O}(5\%)$ reduction reported in `arXiv:2503.18904`).

---

## 3. Minimal SU(2)+Higgs: Hard Dim-6 & Soft vs. Softer $W_0^a$

Here $M_{W_0}^2 = m_D^2 + h_3|\Phi|^2$ with LO $h_3 = \frac12 g_3^2$ (so $M_{W_0}^2 = m_D^2 + \frac14 g_3^2 \phi^2$, matching `2405.18349` `eq:mass-softer`, `eq:lam-softer`, `eq:dim6`). Integrating out the 3 real adjoint components $W_0^a$ at 1-loop generates all three Basis-1 dim-6 operators at $\mathcal{O}(g^3/\pi)$ (verified symbolically in `verify_matching.py` Sec. 4):
$$c_{6,A_0} = \frac{3 h_3^3}{192\pi m_D^3} = \frac{g_3^6}{512\pi m_D^3} \;\;(\hat c_{6,A_0} = \tfrac{1}{512\pi y_D^{3/2}}), \qquad c_{8,A_0} = -\frac{3 h_3^4}{512\pi m_D^5} = -\frac{3 g_3^8}{8192\pi m_D^5},$$
$$c_{dH2,A_0} = \frac{3 h_3^2}{384\pi m_D^3} = \frac{g_3^4}{512\pi m_D^3} \;\;(\hat c_{dH2,A_0} = \tfrac{1}{512\pi y_D^{3/2}}), \qquad a_{H^2 W^2,A_0} = -\frac{g_3^2 h_3}{192\pi m_D^3} = -\frac{g_3^4}{384\pi m_D^3} \;\;(\hat a_{H^2 W^2,A_0} = -\tfrac{1}{384\pi y_D^{3/2}}),$$
where $a_{H^2 W^2,A_0}$ follows from expanding the KLRS gauge-kinetic factor $Z_W(\Phi) = 1 + \frac{g_3^2}{24\pi M_{W_0}(\Phi)}$ (verified independently via Schwinger proper-time with $T(G)=C_A=2$, direct 1-loop $W_i^a$ vacuum polarization $\Pi_T(0) = \frac12 g_3^2 C_A \frac{1}{8\pi M}\int_0^1 (1-2u)^2 du = \frac{g_3^2}{24\pi M}$, and `arXiv:2405.18349` Eq. `eq:soft-DR`: $\bar g_3^2 = g_3^2 - \frac{g_3^4}{24\pi m_D}$).

*(Basis note — SU(2) analog of `arXiv:2503.18904` eq. `eq:super soft beta` `(1 - x_LO)`:)* In Basis 1 (keeping $(\partial_i|\Phi|^2)^2$), $W_0^a$ generates no direct $|D_i\Phi|^2|\Phi|^2$ term because it couples only to the SU(2) singlet $|\Phi|^2$, so there is no $\mathcal{O}(x)$ shift in $c_{6,A_0}$. Transforming to the alternative basis (eliminating $(\partial_i|\Phi|^2)^2$ in favor of $|D_i\Phi|^2|\Phi|^2$ via $\Phi \to \Phi - c_{dH2,A_0}|\Phi|^2\Phi$) yields $c_{6,A_0}^{\rm alt} = \frac{3 h_3^2}{192\pi m_D^3}(h_3 - 2\lambda_3) = \frac{g_3^6}{512\pi m_D^3}(1 - 4 x_{\rm LO})$ (the factor of 4 reflects $M_{W_0}^2 = m_D^2 + \frac14 g_3^2\phi^2$ vs. Abelian $M_{B_0}^2 = m_D^2 + g_3^2\phi^2$); restoring the induced $\delta x$, $-\frac32 \epsilon E\varphi^5$, and $a_{DH^2H^2} = -2 c_{dH2,A_0}$ preserves physical invariance.

*(Scaling note on `Z_W` and `Z_\phi`:)* For $V = \frac{y}{2}\varphi^2 + \frac{x}{4}\varphi^4 - E\varphi^3 Z_W(\varphi)^{-3/2}$ with $Z_W(\varphi) = 1 + 2\hat a_{H^2 W^2}\varphi^2$, a negative $\hat a_{H^2 W^2,A_0}$ gives $\delta y_c/y_{c,0} \approx -3(Z_W-1)$ and $\delta R = \delta(\varphi_c^2)/\varphi_0^2 \approx -9(Z_W-1)$ at leading order (hence $+4.88\%$ linear / $+5.27\%$ exact at `BM-A, x=0.015`, where $Z_W-1=-0.542\%$ and $\delta y_c/y_{c,0}=+1.70\%$). It is loop-suppressed by $2/(\pi\varphi_0) = 0.240$ relative to $c_{6,A_0}$ at `BM-A, x=0.015` (i.e., a 2-loop $W_i^a$-$W_0^a$ sunset in the soft EFT), and grows relatively more important at larger $x$ (smaller $\varphi_0$), canceling $60\%$ of $c_{6,A_0}$ at $x=0.050$. For $\sigma_3 = \int_0^{\varphi_c} d\varphi\,\sqrt{2 Z_\phi(\varphi) V(\varphi)}$, the cubic-quartic wall profile averages $\varphi^2/\varphi_c^2$ to $\frac{\int_0^1 u^3(1-u)\,du}{\int_0^1 u(1-u)\,du} = \frac{3}{10}$, giving $\delta\sigma_3/\sigma_3 \approx 0.15(Z_\phi(\varphi_c)-1)$ (hence $+0.0610\%$ baseline / $+0.0500\%$ on $c_{6,A_0}$ at `BM-A, x=0.015`, where $Z_\phi-1=+0.407\%$).

### 3.1 Relative Shifts to Transition Strength $\alpha(T_c)$ and Surface Tension (Representative Slice: Pure SU(2)+Doublet `BM-A`, $g^2 = 0.50$, $y_D = 5/3$)

| $x$ | $\delta R_{\rm hard\,c_6}$ | $\delta R_{H^2W^2}^{\rm hard}$ | $\delta R_{c_{6,A_0}}$ | $\delta R_{c_6+c_8}$ | $\delta R_{\rm full\,soft}$ | $\delta\sigma_{dH2}^{\rm hard}$ | $\epsilon_{A_0}=\frac{h_3|\Phi_c|^2}{m_D^2}$ |
|---|---|---|---|---|---|---|---|
| 0.003 | $-18.56\%$ | $-3.79\%$ | $-88.50\%$ | n/a | $-76.63\%$ | $+0.0368\%$ | 26.39 |
| 0.005 | $-5.23\%$ | $-1.41\%$ | $-73.87\%$ | n/a | $-58.04\%$ | $+0.0151\%$ | 9.50 |
| 0.010 | $-0.71\%$ | $-0.36\%$ | $-38.91\%$ | n/a | $-28.08\%$ | $+0.0038\%$ | 2.37 |
| 0.015 | $-0.21\%$ | $-0.16\%$ | $-18.84\%$ | $-10.63\%$ | $-14.22\%$ | $+0.0016\%$ | 1.06 |
| 0.020 | $-0.09\%$ | $-0.09\%$ | $-9.59\%$ | $-7.02\%$ | $-7.75\%$ | $+0.0009\%$ | 0.59 |
| 0.030 | $-0.03\%$ | $-0.04\%$ | $-3.20\%$ | $-2.78\%$ | $-2.85\%$ | $+0.0004\%$ | 0.26 |
| 0.050 | $-0.005\%$ | $-0.014\%$ | $-0.72\%$ | $-0.69\%$ | $-0.69\%$ | $+0.0001\%$ | 0.09 |
| 0.075 | $-0.001\%$ | $-0.006\%$ | $-0.22\%$ | $-0.21\%$ | $-0.21\%$ | $+0.0000\%$ | 0.04 |

**Same-order soft-$W_0^a$ non-sextic dim-6 operators (`BM-A`, $g^2=0.50$, $y_D=5/3$):**

| $x$ | $Z_\phi - 1$ | $Z_W - 1$ | $\delta R_{H^2 W^2, A_0}$ | $\delta R_{c_6 + H^2W^2, A_0}$ | $\delta R_{{\rm soft}+Z_W}$ | $\delta\sigma_{dH2,A_0}^{\rm base}$ | $\delta\sigma_{dH2,A_0}^{\rm on\,c_6}$ |
|---|---|---|---|---|---|---|---|
| 0.003 | $+10.165\%$ | $-13.554\%$ | n/a | $-87.74\%$ | $-76.13\%$ | $+1.5068\%$ | $+0.1834\%$ |
| 0.005 | $+3.659\%$ | $-4.879\%$ | n/a | $-72.22\%$ | $-57.12\%$ | $+0.5466\%$ | $+0.1489\%$ |
| 0.010 | $+0.915\%$ | $-1.220\%$ | $+13.203\%$ | $-35.87\%$ | $-26.60\%$ | $+0.1371\%$ | $+0.0856\%$ |
| 0.015 | $+0.407\%$ | $-0.542\%$ | $+5.265\%$ | $-16.02\%$ | $-12.72\%$ | $+0.0610\%$ | $+0.0500\%$ |
| 0.020 | $+0.229\%$ | $-0.305\%$ | $+2.862\%$ | $-7.48\%$ | $-6.46\%$ | $+0.0343\%$ | $+0.0312\%$ |
| 0.030 | $+0.102\%$ | $-0.136\%$ | $+1.242\%$ | $-2.07\%$ | $-2.00\%$ | $+0.0152\%$ | $+0.0148\%$ |
| 0.050 | $+0.037\%$ | $-0.049\%$ | $+0.442\%$ | $-0.29\%$ | $-0.31\%$ | $+0.0055\%$ | $+0.0055\%$ |
| 0.075 | $+0.016\%$ | $-0.022\%$ | $+0.196\%$ | $-0.02\%$ | $-0.03\%$ | $+0.0024\%$ | $+0.0024\%$ |

*(Here $\delta R_{{\rm soft}+Z_W}$ includes hard $c_6$ plus finite-$M_{W_0}$ gauge screening $Z_W(\varphi)/Z_W(0) = \frac{1 + 1/(24\pi\sqrt{y_D + \varphi^2/4})}{1 + 1/(24\pi\sqrt{y_D})}$. Note clean convergence $\delta R_{c_6} \to \delta R_{c_6+c_8} \to \delta R_{\rm full\,soft}$ and $\delta R_{c_6+H^2W^2,A_0} \to \delta R_{{\rm soft}+Z_W}$ for $\epsilon_{A_0} \lesssim 0.6$, i.e. $x \gtrsim 0.02$. Full tables for `SM_like g^2=0.42` and `g^2=0.90` are in `results_hdo.json`.)*

### 3.2 Exact Validity Thresholds $x_{1\%,5\%,10\%}$ (Minimal SU(2)+Higgs)

| Case | Operator | $x_{1\%}$ | $x_{5\%}$ | $x_{10\%}$ |
|---|---|---|---|---|
| **SM-like** ($g^2=0.42$, $n_f=3$, $y_D=4.365$) | Hard $c_6$ | 0.0075 | 0.0043 | 0.0033 |
| | Hard $H^2W^2$ | 0.0046 | 0.0020 | 0.0014 |
| | Soft $A_0$ $H^2W^2$ | 0.0162 | 0.0075 | 0.0055 |
| | $A_0$ sextic $c_{6,A_0}$ | 0.0277 | 0.0158 | 0.0122 |
| | Full soft $W_0^a$ + hard $c_6$ | **0.0273** | **0.0149** | **0.0111** |
| | Full soft $W_0^a$ + $Z_W(\varphi)$ + hard $c_6$ | **0.0245** | **0.0142** | **0.0107** |
| **`BM-A`** ($g^2=0.50$, $n_f=0$, $y_D=1.667$) | Hard $c_6$ | 0.0089 | 0.0051 | 0.0039 |
| | Hard $H^2W^2$ | 0.0060 | 0.0026 | 0.0018 |
| | Soft $A_0$ $H^2W^2$ | 0.0334 | 0.0154 | 0.0112 |
| | $A_0$ sextic $c_{6,A_0}$ | 0.0448 | 0.0256 | 0.0197 |
| | Full soft $W_0^a$ + hard $c_6$ | **0.0439** | **0.0241** | **0.0178** |
| | Full soft $W_0^a$ + $Z_W(\varphi)$ + hard $c_6$ | **0.0369** | **0.0220** | **0.0167** |
| **Strong coupling** ($g^2=0.90$, $n_f=0$, $y_D=0.926$) | Hard $c_6$ | 0.0160 | 0.0091 | 0.0070 |
| | Hard $H^2W^2$ | 0.0144 | 0.0062 | 0.0042 |
| | Soft $A_0$ $H^2W^2$ | 0.0519 | 0.0239 | 0.0175 |
| | $A_0$ sextic $c_{6,A_0}$ | 0.0601 | 0.0343 | 0.0264 |
| | Full soft $W_0^a$ + hard $c_6$ | **0.0592** | **0.0324** | **0.0241** |
| | Full soft $W_0^a$ + $Z_W(\varphi)$ + hard $c_6$ | **0.0468** | **0.0288** | **0.0221** |

### 3.3 Higher-Order Convergence (LO vs. NLO Direct vs. Linearized N$^2$LO / N$^4$LO Feynman-Hellmann)
For `BM-A` ($g^2=0.50$, $c_6 = c_{6,A_0} + c_{6,\rm hard}$, $\bar\mu_3 = \varphi_{c,\rm LO}$):
- At $x=0.050$ ($\bar r=0.025$): $\delta R_{\rm LO}=-0.73\%$, $\delta R_{\rm NLO,dir}=-1.15\%$, linear LO $-0.74\%$, +N$^2$LO mass insertion $-0.45\%$.
- At $x=0.030$ ($\bar r=0.115$): $\delta R_{\rm LO}=-3.22\%$, $\delta R_{\rm NLO,dir}=-4.30\%$, linear LO $-3.41\%$, +N$^2$LO insertion $-2.80\%$.
- At $x=0.020$ ($\bar r=0.389$): $\delta R_{\rm LO}=-9.65\%$, $\delta R_{\rm NLO,dir}=-11.51\%$.
- At $x=0.010$ ($\bar r=3.112$): $\delta R_{\rm LO}=-39.06\%$, $\delta R_{\rm NLO,dir}=-40.76\%$ (linearized Feynman-Hellmann fails wildly at $-92.2\%$ once $\bar r \gtrsim 0.5$, proving exact nonlinear resummation in $\varphi_c$ is mandatory for strong transitions).
- Similarly, NLO corrections enlarge $|\delta R|$ slightly relative to LO (by $\sim 0.4\%\text{--}2\%$ absolute around $x=0.02\text{--}0.05$) because the 2-loop gauge term shifts the baseline transition slightly stronger ($\varphi_c$ larger).

---

## 4. Singlet-Induced SU(2)+Doublet+Singlet 3D EFT (with 4D 1-Loop RG Running)

Benchmarking truncated softer EFT (`TRUNC`, $c_6=c_8=0$), sextic-augmented softer EFT (`+C6`, $c_6 = c_{6,\rm tree}+c_{6,S1}+c_{6,A_0}+c_{6,\rm hard}$), and exact 2-field (doublet+singlet+dynamical $W_0^a$) soft-EFT minimization (`2f`, with identical hard $c_{6,\rm hard}$). All 4D parameters are evolved from starting scale $\mu_0$ (baseline $\mu_0 = v_0 = 246$ GeV) to $\bar\mu = 4\pi e^{-\gamma_E} T$ using the exact 1-loop $\beta$-functions of Sec. 1.2; thresholds and fixed-$x$ slices are obtained via exact Brent root-finding (`validity_maps_and_checks.py`).

### 4.1 $\mathbb{Z}_2$-Symmetric Singlet ($g^2=0.50, M_\phi=125\text{ GeV}, v_0=246\text{ GeV}, \sin\theta=\mu_3=0, \lambda_s=1.0$)

**Exact $|\Delta L / L_{2f}| = 1\%, 5\%, 10\%$ validity contours at baseline $\mu_0 = 246$ GeV:**

| $M_s$ (GeV) | Model | $1\%$ contour $(\lambda_m, x_{\rm bar}, m_S/T_c, \lambda_m(\bar\mu))$ | $5\%$ contour | $10\%$ contour |
|---|---|---|---|---|
| 220 | `TRUNC` | $(1.705, +0.210, 0.77, 2.00)$ | $(1.964, +0.161, 0.67, 2.33)$ | $(2.043, +0.138, 0.63, 2.43)$ |
| 220 | `+C6` | $(2.090, +0.122, 0.61, 2.50)$ | $(2.187, +0.078, 0.55, 2.62)$ | $(2.230, +0.052, 0.52, 2.68)$ |
| 280 | `TRUNC` | $(2.185, +0.207, 1.03, 2.65)$ | $(2.560, +0.154, 0.95, 3.16)$ | $(2.679, +0.131, 0.92, 3.33)$ |
| 280 | `+C6` | $(2.785, +0.106, 0.89, 3.48)$ | $(2.946, +0.060, 0.84, 3.70)$ | $(3.026, +0.031, 0.81, 3.82)$ |
| 350 | `TRUNC` | $(2.755, +0.209, 1.33, 3.47)$ | $(3.257, +0.154, 1.28, 4.24)$ | $(3.420, +0.130, 1.26, 4.50)$ |
| 350 | `+C6` | $(3.612, +0.096, 1.23, 4.81)$ | $(3.851, +0.046, 1.20, 5.20)$ | $(3.986, +0.012, 1.18, 5.44)$ |
| 450 | `TRUNC` | $(3.601, +0.223, 1.75, 4.86)$ | $(4.240, +0.164, 1.71, 6.05)$ | $(4.442, +0.138, 1.70, 6.46)$ |
| 450 | `+C6` | $(4.745, +0.091, 1.69, 7.13)$ | $(5.058, +0.030, 1.68, 7.89)$ | $<10\%$ for all $x>0$ ($-10\%$ at $x \approx -0.020$) |

**Truncation errors in the physically meaningful first-order range $x \le x_* = 0.0983(15)$ ($\mu_0 = 246$ GeV):**
Because all `TRUNC` 5% (and even 10%) thresholds above lie in the crossover regime $x > x_*$, we directly evaluate `TRUNC` and `+C6` latent-heat errors below the critical endpoint $x_* = 0.0983$:

| $x_{\rm bar}$ | $M_s=220$ (`TRUNC` / `+C6`) | $M_s=280$ (`TRUNC` / `+C6`) | $M_s=350$ (`TRUNC` / `+C6`) | $M_s=450$ (`TRUNC` / `+C6`; $\lambda_m(\bar\mu)$) |
|---|---|---|---|---|
| $0.0983$ ($x_*$) | $+35.7\%$ / $-2.54\%$ | $+27.5\%$ / $-1.35\%$ | $+25.8\%$ / $-0.92\%$ | $+31.1\%$ / $-0.78\%$ ($7.03$) |
| $0.090$ | $+47.0\%$ / $-3.40\%$ | $+36.2\%$ / $-1.85\%$ | $+33.9\%$ / $-1.25\%$ | $+40.2\%$ / $-1.03\%$ ($7.14$) |
| $0.070$ | $+95.0\%$ / $-6.36\%$ | $+73.3\%$ / $-3.68\%$ | $+68.0\%$ / $-2.50\%$ | $+78.8\%$ / $-1.92\%$ ($7.40$) |
| $0.050$ | $+211.1\%$ / $-10.52\%$ | $+165.2\%$ / $-6.52\%$ | $+152.8\%$ / $-4.49\%$ | $+173.2\%$ / $-3.25\%$ ($7.65$) |
| $0.030$ | $+554.8\%$ / $-15.61\%$ | $+473.0\%$ / $-10.27\%$ | $+447.5\%$ / $-7.18\%$ | $+504.7\%$ / $-4.98\%$ ($7.89$) |
| $0.010$ | $+1770.5\%$ / $-21.24\%$ | $+2323.3\%$ / $-14.61\%$ | $+3235.5\%$ / $-10.36\%$ | no root* / $-6.94\%$ ($8.13$) |

*(*At $M_s = 450$ GeV, $x = 0.010$ ($\lambda_m = 5.146$), RG running drives $x_{\rm bar}(T)$ downward through zero with $T$ before $y_{\rm bar}(T)$ catches $y_c^{\rm trunc}(x) \propto 1/x$, so `TRUNC` has no critical temperature at all even while $x_{\rm bar}(T_c^{2f}) = +0.010 > 0$.)*

In the negative-$x$ $\mathbb{Z}_2$ regime (e.g. $M_s=280$ GeV, $\lambda_m=3.40$: $\lambda_m(\bar\mu)=4.36$, $x_{\rm bar}=-0.196$, $m_S/T_c=0.63$, $c_6=0.594$, $100\%$ 1-loop singlet): `TRUNC` yields no transition; `+C6` gives $T_c = 192.0$ GeV vs. `2f` $194.6$ GeV, with $\delta L/L_{2f} = -56.6\%$ because $c_8\varphi_c^2/(2c_6) = 0.459$ signals dim-8 breakdown (at $\lambda_m=3.20$, $x_{\rm bar}=-0.049$, $\delta L/L_{2f} = -28.2\%$ with $r_{c_8}=0.260$).

**Starting-scale ($\mu_0$) dependence of $\mathbb{Z}_2$ 5% thresholds and errors at $x_* = 0.0983$:**

| Starting scale $\mu_0$ | $M_s=220$ (`TRUNC` / `+C6` 5%; $x_*$ err) | $M_s=280$ | $M_s=350$ | $M_s=450$ |
|---|---|---|---|---|
| No running | $0.140$ / $0.078$ ($+23.9\%$/$-2.1\%$) | $0.125$ / $0.058$ ($+13.5\%$/$-0.8\%$) | $0.114$ / $0.046$ ($+9.1\%$/$-0.4\%$) | $0.106$ / $0.038$ ($+6.7\%$/$-0.2\%$) |
| $\mu_0 = M_s$ | $0.162$ / $0.078$ ($+36.5\%$/$-2.6\%$) | $0.152$ / $0.060$ ($+26.2\%$/$-1.3\%$) | $0.145$ / $0.047$ ($+21.2\%$/$-0.8\%$) | $0.140$ / $0.036$ ($+18.8\%$/$-0.6\%$) |
| $\mu_0 = 246$ GeV (baseline) | $0.161$ / $0.078$ ($+35.7\%$/$-2.5\%$) | $0.154$ / $0.060$ ($+27.5\%$/$-1.4\%$) | $0.154$ / $0.046$ ($+25.8\%$/$-0.9\%$) | $0.164$ / $0.030$ ($+31.1\%$/$-0.8\%$) |
| $\mu_0 = 173$ GeV | $0.165$ / $0.078$ ($+38.2\%$/$-2.6\%$) | $0.161$ / $0.059$ ($+31.2\%$/$-1.5\%$) | $0.164$ / $0.044$ ($+31.5\%$/$-1.0\%$) | $0.181$ / $0.021$ ($+41.5\%$/$-0.9\%$) |
| $\mu_0 = 125$ GeV | $0.169$ / $0.077$ ($+40.7\%$/$-2.6\%$) | $0.167$ / $0.058$ ($+35.1\%$/$-1.5\%$) | $0.174$ / $0.041$ ($+37.7\%$/$-1.1\%$) | $0.199$ / n/a* ($\lambda_m(\bar\mu) > 4\pi$ before $x_*$) |

*(The upward shift of `TRUNC` 5% thresholds at smaller $\mu_0$ reflects the larger positive RG growth of $\lambda_m(\bar\mu)$—which enters $c_{6,S}^{(1)} \propto \lambda_m^3$ cubically vs. $\delta\lambda_\phi \propto \lambda_m^2$ quadratically—combined with the asymptotic-freedom decrease of $g^2(\bar\mu)$. At $M_s=450$ GeV and $\mu_0=125$ GeV, $\lambda_m(\bar\mu)$ exceeds $4\pi$ for $\lambda_m(\mu_0) \ge 5.0$ before $x_{\rm bar}$ reaches $x_*$.)*

### 4.2 Reproduced `BM-B` Scan (`arXiv:2405.18349` Fig. 6, $\mu_3 = 140$ GeV, $\mu_0 = 246$ GeV)

`arXiv:2405.18349` Eq. `eq:BMB` fixes $g^2=0.90, \lambda_s=1.0, \sin\theta=0.20, M_\phi=125\text{ GeV}, M_s=325\text{ GeV}, v_0=246\text{ GeV}$ without quoting $\mu_3$, and Fig. 6 reports $x \in [0.017, 0.098]$ for $\lambda_m \in [2.00, 2.55]$. Setting **$\mu_3 = 140$ GeV** with 1-loop RG running from $\mu_0 = 246$ GeV closely reproduces both the published $x$ range ($x_{\rm bar} \in [0.0192, 0.0954]$ at $T_c^{2f}$, all positive and below $x_* = 0.0983$) and App. C.3's $m_{s,3}/T \sim 4/3$ ($1.29\text{--}1.37$):

| $\lambda_m$ | $x_{\rm bar}^{2f}$ ($x_{\rm bar}^{c_6}$) | $m_S/T_c$ | $c_{6,\rm tot}$ (tree%) | $T_c^{\rm tr}$ / $T_c^{c_6}$ / $T_c^{2f}$ (GeV) | $\delta L_{\rm tr/2f}$ | $\delta L_{c_6/2f}$ | `eq:dim6` typo shift | $c_8\varphi_c^2/(2c_6)$ |
|---|---|---|---|---|---|---|---|---|
| 2.00 | $+0.0954$ ($+0.0953$) | 1.37 | 0.097 (82.8%) | 209.2 / 209.0 / 209.1 | $+24.7\%$ | $-3.78\%$ | $+14.7\%$ | 0.057 |
| 2.10 | $+0.0852$ ($+0.0851$) | 1.35 | 0.114 (83.0%) | 208.4 / 208.1 / 208.2 | $+38.3\%$ | $-4.65\%$ | $+20.6\%$ | 0.069 |
| 2.20 | $+0.0736$ ($+0.0735$) | 1.34 | 0.133 (83.1%) | 207.7 / 207.1 / 207.2 | $+62.5\%$ | $-5.93\%$ | $+29.0\%$ | 0.084 |
| 2.30 | $+0.0605$ ($+0.0603$) | 1.33 | 0.156 (83.1%) | 207.1 / 206.1 / 206.2 | $+109.6\%$ | $-7.79\%$ | $+40.4\%$ | 0.101 |
| 2.40 | $+0.0456$ ($+0.0452$) | 1.31 | 0.184 (83.1%) | 207.0 / 205.0 / 205.2 | $+215.7\%$ | $-10.36\%$ | $+55.0\%$ | 0.122 |
| 2.50 | $+0.0286$ ($+0.0280$) | 1.30 | 0.217 (83.0%) | 207.7 / 203.9 / 204.2 | $+504.5\%$ | $-13.76\%$ | $+72.1\%$ | 0.145 |
| 2.55 | $+0.0192$ ($+0.0184$) | 1.29 | 0.236 (82.9%) | 208.5 / 203.3 / 203.7 | $+830.2\%$ | $-15.76\%$ | $+81.3\%$ | 0.157 |
| 2.65* | $-0.0015$ ($-0.0031$) | 1.28 | 0.280 (82.7%) | n/a / 202.1 / 202.6 | n/a | $-20.35\%$ | $+100.1\%$ | 0.183 |

*(*Beyond the published Fig. 6 range; $x_{\rm bar}$ turns negative only for $\lambda_m \gtrsim 2.64$. Starting-scale dependence at fixed $\mu_3 = 140$ GeV, $\lambda_m = 2.00 \to 2.55$: $\mu_0 = 125$ GeV gives $x = +0.113 \to +0.044$ ($\delta L_{\rm tr/2f} = +14.2\% \to +270\%$, $\delta L_{c_6/2f} = -3.9\% \to -11.5\%$); $\mu_0 = 173$ GeV gives $x = +0.104 \to +0.031$ ($+18.8\% \to +475\%$, $-3.8\% \to -13.4\%$); $\mu_0 = 325$ GeV gives $x = +0.089 \to +0.012$ ($+30.0\% \to +1226\%$, $-3.9\% \to -17.7\%$); without running, $x = +0.060 \to -0.015$.)*

### 4.3 Our $\mu_3 = 0$ Cubic-Portal Benchmark Slice (Distinct from `BM-B`, $\mu_0 = 246$ GeV)

To probe negative $x_{\rm bar}$ and general cubic-portal behavior independently of `BM-B`, we scan our own $\mu_3 = 0$ cubic-portal slice ($g^2=0.90, \lambda_s=1.0, M_\phi=125\text{ GeV}, v_0=246\text{ GeV}$, plus $\mu_3 = \pm 100$ GeV comparisons) with 1-loop RG running from $\mu_0 = 246$ GeV. The negative-$x$ point `CP-neg` ($M_s=325$ GeV, $\sin\theta=0.20, \lambda_m=2.5, \mu_3=0$) is our own benchmark and is **not** `BM-B`:

| $M_s$ | $\sin\theta$ | $\lambda_m$ | $\mu_3$ | $x_{\rm bar}^{2f}$ | $m_S/T_c$ | $c_{6,\rm tot}$ (tree%) | $T_c^{\rm tr}$ / $T_c^{c_6}$ / $T_c^{2f}$ (GeV) | $\delta L_{\rm tr/2f}$ | $\delta L_{c_6/2f}$ | `eq:dim6` typo shift | $c_8\varphi_c^2/(2c_6)$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 325 (`CP-neg`) | 0.20 | 2.5 | 0 | $-0.1517$ | 1.33 | 0.449 (77.2%) | n/a / 181.3 / 186.1 | n/a | $-43.3\%$ | $+137.4\%$ | 0.268 |
| 325 | 0.20 | 2.0 | 0 | $+0.0151$ | 1.41 | 0.167 (77.0%) | 199.4 / 192.4 / 192.9 | $+1032\%$ | $-15.9\%$ | $+62.6\%$ | 0.135 |
| 325 | 0.20 | 1.5 | 0 | $+0.0946$ | 1.48 | 0.066 (76.8%) | 199.7 / 199.6 / 199.7 | $+14.6\%$ | $-5.6\%$ | $+9.7\%$ | 0.041 |
| 325 | 0.15 | 2.0 | 0 | $+0.0772$ | 1.39 | 0.098 (74.2%) | 198.6 / 198.2 / 198.3 | $+40.0\%$ | $-6.8\%$ | $+17.6\%$ | 0.078 |
| 325 | 0.10 | 2.0 | 0 | $+0.1171$ | 1.38 | 0.048 (66.7%) | 202.2 / 202.2 / 202.2 | $+6.3\%$ | $-2.4\%$ | $+3.7\%$ | 0.046 |
| 325 | 0.20 | 2.5 | $+100$ | $-0.0102$ | 1.31 | 0.265 (80.7%) | n/a / 198.7 / 199.4 | n/a | $-21.4\%$ | $+97.6\%$ | 0.181 |
| 325 | 0.20 | 2.5 | $-100$ | $-0.4244$ | 1.32 | 0.846 (77.7%) | n/a / 140.1 / 171.8 | n/a | $-73.3\%$ | $+265.5\%$ | 0.306 |
| 400 | 0.20 | 2.5 | 0 | $-0.0173$ | 1.81 | 0.176 (79.8%) | n/a / 190.1 / 191.0 | n/a | $-18.2\%$ | $+83.9\%$ | 0.144 |
| 450 | 0.20 | 2.5 | 0 | $+0.0102$ | 2.14 | 0.125 (81.6%) | 198.4 / 188.3 / 188.8 | $+1501\%$ | $-12.1\%$ | $+68.4\%$ | 0.097 |
| 550 | 0.20 | 2.5 | 0 | $+0.0281$ | 3.01 | 0.071 (85.8%) | 173.2 / 169.7 / 169.9 | $+302\%$ | $-6.9\%$ | $+53.9\%$ | 0.052 |
| 550 | 0.15 | 2.0 | 0 | $+0.1177$ | 2.82 | 0.030 (83.1%) | 188.6 / 188.6 / 188.6 | $+3.4\%$ | $-2.0\%$ | $+3.0\%$ | 0.012 |

*(Note on `CP-neg` without running: disabling 1-loop RG running yields $x_{\rm bar}^{c_6} = -0.1467$ ($x_{\rm bar}^{2f} = -0.1293$), $T_c^{c_6}/T_c^{2f} = 196.0 / 202.5$ GeV, and $\delta L_{c_6/2f} = -49.9\%$ with the corrected $L_b=0$ pure-gauge constants, compared to $-0.1468$ and $-49.6\%$ prior to that fix. Caveat on `TRUNC` at $x_{\rm bar}(T_c^{2f}) \le 0$: where $x_{\rm bar}(T)$ crosses zero with $T$, `TRUNC` can locate a spurious high-$T$ root where $x_{\rm bar}(T) \to 0^+$ that overestimates $L/T_c^4$ by $10^2\times\text{--}10^5\times$; such unphysical roots are marked `n/a` above.)*

**Exact $\sin\theta$ validity contours at $g^2=0.90, \lambda_m=2.5, \lambda_s=1.0, \mu_3=0$ ($\mu_0=246$ GeV):**

| $M_s$ (GeV) | `TRUNC` $5\%$ $(\sin\theta, x_{\rm bar})$ | `+C6` $5\%$ $(\sin\theta, x_{\rm bar})$ | At $x_* = 0.0983$ ($\sin\theta$: `TRUNC` / `+C6`) | At $x = 0.050$ ($\sin\theta$: `TRUNC` / `+C6`) |
|---|---|---|---|---|
| 325 | $(0.034, +0.121)$ [above $x_*$] | $(0.084, +0.087)$ | $0.071$: $+17.0\%$ / $-3.31\%$ | $0.114$: $+151.6\%$ / $-11.77\%$ |
| 450 | $(0.108, +0.122)$ [above $x_*$] | $(0.152, +0.079)$ | $0.135$: $+14.3\%$ / $-3.53\%$ | $0.175$: $+116.7\%$ / $-7.70\%$ |
| 600 | $(0.138, +0.112)$ [above $x_*$] | $(0.197, +0.035)$ | $0.151$: $+8.8\%$ / $-2.33\%$ | $0.187$: $+70.6\%$ / $-4.23\%$ |
| 800 | $(0.163, +0.079)$ [below $x_*$] | $<5\%$ for all $x>0$ | $0.146$: $+2.4\%$ / $-0.54\%$ | $0.187$: $+19.9\%$ / $-1.00\%$ |

*(Starting-scale sensitivity at $M_s = 450$ GeV, $\lambda_m=2.5, \mu_3=0$: `TRUNC` 5% moves from $\sin\theta = 0.050\,(x=+0.092)$ without running to $0.091\,(+0.115)$ at $\mu_0=450$, $0.108\,(+0.122)$ at $\mu_0=246$, $0.117\,(+0.124)$ at $\mu_0=173$, and $0.125\,(+0.124)$ at $\mu_0=125$ GeV; `+C6` 5% moves from $0.130\,(+0.064)$ to $0.151\,(+0.072)$, $0.152\,(+0.079)$, $0.152\,(+0.085)$, and $0.151\,(+0.091)$, respectively. Full tables in `results_contours.json`.)*

### 4.4 Tree-Level Singlet Derivative Operator $c_{dH2,S}$ (Surface Tension Check, $\mu_0 = 246$ GeV)
Comparing the exact 2-field kinetic metric $Z_{\rm eff}(\varphi) = 1 + (dS_{\rm min}/d\varphi)^2$ against the dim-6 operator $Z_{\rm dim6}(\varphi) = 1 + 2\hat c_{dH2,S}\varphi^2$ at $T_c$:
- `BM-B` ($\mu_3=140$ GeV, $M_s=325, \sin\theta=0.20$): $\lambda_m=2.0 \to +0.15\%$ (`2f`) vs. $+0.12\%$ (`dim-6`); $\lambda_m=2.5 \to +0.44\%$ vs. $+0.44\%$; $\lambda_m=2.55 \to +0.49\%$ vs. $+0.51\%$.
- $\mu_3 = 0$ cubic-portal points: $(M_s=550, \lambda_m=2.5) \to +0.28\%$ vs. $+0.25\%$; $(M_s=450, \lambda_m=2.5) \to +0.44\%$ vs. $+0.41\%$; $(M_s=325, \lambda_m=2.0) \to +0.61\%$ vs. $+0.55\%$; `CP-neg` $(M_s=325, \lambda_m=2.5, \mu_3=0) \to +1.61\%$ (`2f`) vs. $+2.36\%$ (`dim-6`, where dim-8 corrections enter).

---

## 5. Limitations & Open Caveats

1. **Matching order on `BM-A` / `BM-B`:** Our 4D$\to$3D matching uses tree-level zero-$T$ relations evolved via 1-loop 4D RG running to $\bar\mu = 4\pi e^{-\gamma_E}T$, followed by 1-loop hard thermal masses and 1-loop gauge/quartic finite constants at $L_b = 0$ (without 2-loop hard thermal masses or 2-loop soft-to-softer matching). For `BM-A` (running from $\mu_0 = M_\phi$), this yields $x_{\rm bar} = 0.0217$ (matching `2405.18349`'s quoted $x \approx 0.021$) and $T_c/M_\phi = 2.713$ trunc / $2.710$ +$c_6$ (vs. `2405.18349` Table I $2.589$, with the remaining $\sim 5\%$ shift from 2-loop thermal masses). For `BM-B` ($\mu_3 = 140$ GeV, $\mu_0 = 246$ GeV), it yields $x \in [0.019, 0.095]$ across $\lambda_m \in [2.0, 2.55]$ vs. Fig. 6's $[0.017, 0.098]$, with $T_c \approx 204$ GeV at $\lambda_m = 2.5$ vs. $\sim 188$ GeV in `2405.18349` App. C.3 (again reflecting 2-loop thermal masses).
2. **4D perturbativity at large $M_s$:** Under 1-loop 4D RG running, $\lambda_m(\bar\mu)$ runs upward rapidly; for the $\mathbb{Z}_2$ singlet at $M_s = 450$ GeV ($\mu_0 = 246$ GeV), reaching $x \le x_*$ requires $\lambda_m(\bar\mu) \ge 7.0$ (and at $\mu_0 = 125$ GeV exceeds $4\pi$ before reaching $x_*$). Two-loop 4D running and matching are therefore needed for quantitative accuracy at heavy $M_s \gtrsim 450$ GeV in the $\mathbb{Z}_2$ slice.
3. **Nonperturbative magnetic sector & lattice matching:** Near and above the SU(2) critical endpoint $x_* = 0.0983(15)$, perturbation theory breaks down regardless of HDOs (above $x_*$ there is no first-order transition at all). Simulating $c_{6,3}(\Phi^\dagger\Phi)^3$ on the lattice also requires 2-loop lattice-to-$\overline{\mathrm{MS}}$ counterterms beyond `2510.26878`'s 1-loop linear quartic shift $\delta\lambda_3^L = -12\Sigma c_{\phi^6}$.
4. **Dynamical vs. integrated-out $S$ in 2-loop terms & soft $Z_W$:** We omitted 2-loop singlet-doublet sunsets in both `V_2field` and `softer_c6` so that the truncation comparison isolates purely the tree+1-loop singlet and $W_0^a$ dim-6/dim-8 effects. Additionally, the $a_{H^2 W^2}$ (hard and soft-$W_0^a$) shifts use the LO $Z_W(\varphi)^{-3/2}$ rescaling of the 1-loop gauge cubic term rather than a full 2-loop $W_i^a$-$W_0^a$ sunset effective potential.

---

## 6. Files & Reproduction Commands

All code and JSON outputs are in this folder:
- `verify_matching.py` — self-contained SymPy $\xi$-cancellation of `2605.15176v2/anc/SM_HDO.txt`, exact singlet tree+1-loop matching (incl. `eq:dim6` typo check), soft-$W_0^a$ dim-6 operators (`c_{6,A_0}`, `c_{dH2,A_0}`, `a_{H^2 W^2, A_0}`, KLRS `1/(24\pi)`, `1-4x_LO`), exact cubic-sextic factorization, 40-digit $\aleph_L$ check, and symbolic $\xi$- and $L_b$-cancellation of all 9 4D 1-loop $\beta$-functions.
- `compute_hdo_shifts.py` — produces `results_hdo.json` (Parts 1, 2, 2b, 2c, 3a, 3b-i `BM-B`, 3b-ii $\mu_3=0$ cubic-portal slice, 3c `BM-A` & Taylor test, 4).
- `validity_maps_and_checks.py` — produces `results_contours.json` (`2503.18904` Abelian check, minimal SU(2) contours, exact Brent $\mathbb{Z}_2$ contours and $x \le x_*$ tables, $\mathbb{Z}_2$ and cubic-portal starting-scale sensitivity, cubic-portal $\sin\theta$ contours, Taylor match to $c_{8,S}$, 2-field kinetic metric check).

Run (single-threaded, ~4.5 min total):
```bash
python3 verify_matching.py
python3 compute_hdo_shifts.py
python3 validity_maps_and_checks.py
```

### Sources Cited
- `arXiv:2405.18349` (Ekstedt, Schicho, Tenkanen, *Phys. Rev. D* 110, 096006 (2024)) — `eq:S3d`, `eq:V:3d`, `eq:Veff:su2:LO:bro`, `eq:alephL`, `eq:betay`, `eq:BMA`, `eq:BMB`, `fig:alpha-beta` (Fig. 6), `tab:TcTp:BMA`, App. C (`eq:soft-DR`, `eq:lam-softer`, `eq:lag-4d`, `eq:reduce:x:effect`, `eq:dim6`, `eq:Gamma3-cubic`, `eq:Pi3-cubic`).
- `arXiv:2103.07467` (Niemi, Schicho, Tenkanen, *Phys. Rev. D* 103, 115035 (2021)) & `arXiv:2102.11145` (Schicho, Tenkanen, Österman, *JHEP* 06 (2021) 130) — 4D 1-loop $R_\xi$-gauge counterterms, $\beta$-functions, and $L_b = 0$ matching constants for the SU(2)+doublet+real-singlet model.
- `arXiv:2503.18904` (Bernardo, Klose, Schicho, Tenkanen, v2 May 2026) — `eq:c6:soft:EFT`, `eq:super soft beta`, `eq:R soft analytic estimate`, `sec:outlook`.
- `arXiv:2605.15176v2` (Bernardo, Reinle, Schicho, *Comput. Phys. Commun.*, Dec 2026) — `eq:dim6_SM` and ancillary `SM_HDO.txt`.
- `arXiv:2602.06962v2` (Bernardo, Chala, Gil, Schicho, Jul 2026) — `sec:outlook`, App. `app:thermal:masses:SU2`.
- `arXiv:2510.26878v2` (Chala, Dashko, Guedes, Mar 2026) — `eq:lagrangian3d`, `eq:betafunctions`, `sec:conclusions`.
- `arXiv:2507.16905v2` (Chala, Fiore, Gil, Jul 2026) & `arXiv:2205.07238` (Gould, Güyer, Rummukainen) — SU(2)-Higgs critical endpoint $x_* = 0.0983(15)$.
