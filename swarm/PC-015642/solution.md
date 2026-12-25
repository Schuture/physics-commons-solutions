# PC-015642: Effect of Higher-Dimensional Operators from Dimensional Reduction on SU(2) Gauge-Higgs Transition Thermodynamics

## Exact Scope & Summary of Findings

We quantitatively determine the equilibrium phase-transition observable shifts ($\delta T_c/T_c$, $\delta y_c/y_c$, $\delta\Delta\langle\Phi^\dagger\Phi\rangle_c$, $\delta L/L$, $\delta\alpha/\alpha$, $\delta\sigma_3/\sigma_3$) induced by dimension-six (and diagnostic dimension-eight) operators omitted in the truncated super-renormalizable 3D EFT of:
1. **Minimal 3D SU(2) + fundamental Higgs** (pure bosonic hard-mode $\mathcal{O}(g^6)$ operators from `arXiv:2605.15176v2/anc/SM_HDO.txt` plus soft temporal gauge modes $W_0^a$ at $\mathcal{O}(g^3/\pi)$), and
2. **The 4D SU(2) + doublet + real singlet dark-sector model** of `arXiv:2405.18349` App. C (eq. `eq:lag-4d`), covering both $\mathbb{Z}_2$-symmetric ($\sin\theta = \mu_3 = 0$) and cubic-portal ($\sin\theta \neq 0$) slices, **including both positive small $x$ and the negative-quartic regime $x_{\rm bar} \le 0$** stabilized by $c_{6,3} > 0$.

Our analysis is strictly perturbative within the 3D EFT (LO through NLO direct + N$^2$LO/N$^4$LO Feynman-Hellmann diagnostics; exact 2-field doublet+singlet soft-EFT minimization as the model-internal benchmark for singlet truncation). It does **not** capture nonperturbative SU(2) magnetic-sector dynamics near the critical endpoint $x_* = 0.0983(15)$ (`arXiv:2507.16905`, `arXiv:2205.07238`) or uncomputed 2-loop lattice-to-$\overline{\mathrm{MS}}$ counterterms for $c_{6,3}$ (`arXiv:2510.26878`).

### Headline Quantitative Results
1. **Universal softer-EFT cubic-to-sextic law ($x \in \mathbb{R}$, $c_6 > 0$):** For $V(\varphi) = \frac{y}{2}\varphi^2 + \frac{x}{4}\varphi^4 + \frac{\hat c_6}{8}\varphi^6 - E\varphi^3$ (with $E = \frac{1}{16\pi}$ for SU(2), $E = \frac{1}{6\pi}$ for U(1), $\varphi = \sqrt{2}|\Phi|/g_3$), all equilibrium shifts at $T_c$ depend on a single dimensionless variable $\bar r \equiv 27 E^2 \hat c_6 / x^3$ for $x > 0$ (giving $\bar r_{\rm SU(2)} = \frac{27 \hat c_6}{256\pi^2 x^3}$ and $\bar r_{\rm U(1)} = \frac{3\hat c_6}{4\pi^2 x^3}$), and continue smoothly through $x=0$ to $x<0$ via $\kappa = x/[(2E)^{2/3}\hat c_6^{1/3}]$. Exact thresholds for $|\delta\alpha/\alpha_0| = 1\%, 5\%, 10\%$ are $\bar r = 0.03435, 0.18458, 0.40569$, i.e. $\hat c_6 / x^3 = 3.214, 17.273, 37.964$ in SU(2) (vs. $0.452, 2.429, 5.339$ in U(1)).
2. **Minimal SU(2)+Higgs: temporal $W_0^a$ dominates hard modes across all dim-6 operators and invalidates the truncated softer EFT for strong transitions:**
   - For **`BM-A`** ($g^2 = 0.50$, pure doublet $m_D^2 = \frac{5}{6}g^2 T^2$, $h_3 = \frac{1}{2}g_3^2$): integrating out $W_0^a$ shifts $\alpha(T_c)$ by **$-1\% / -5\% / -10\%$** at $x = 0.0439 / 0.0241 / 0.0178$ (reaching **$-14.2\%$** at $x=0.015$ and **$-58.0\%$** at $x=0.005$ in the full soft EFT), or **$x = 0.0369 / 0.0220 / 0.0167$** when the same-order soft-$W_0^a$ gauge-kinetic screening $Z_W(\varphi)/Z_W(0)$ is also included (**$-12.7\%$** at $x=0.015$). Hard-mode dim-6 operators only reach $1\% / 5\% / 10\%$ at much smaller $x$: $0.0089 / 0.0051 / 0.0039$ ($c_{6,\rm hard}$) and $0.0060 / 0.0026 / 0.0018$ ($a_{H^2 W^2}^{\rm hard}$).
   - For **SM-like** ($g^2 = 0.42$, $n_f = 3$ Weyl doublet generations, $m_D^2 = \frac{11}{6}g^2 T^2$): full soft $W_0^a$ hits $1\%/5\%/10\%$ at $x = 0.0273 / 0.0149 / 0.0111$ (or $0.0245 / 0.0142 / 0.0107$ with $Z_W(\varphi)$).
   - For **stronger coupling `BM-B`** ($g^2 = 0.90$, $m_D^2 = \frac{5}{6}g^2 T^2$): full soft $W_0^a$ hits $1\%/5\%/10\%$ at $x = 0.0592 / 0.0324 / 0.0241$ (or $0.0468 / 0.0288 / 0.0221$ with $Z_W(\varphi)$); hard $c_6$ hits $1\%/5\%$ at $x = 0.0160 / 0.0091$.
   - This sharpens and partially overturns the qualitative remark in `arXiv:2405.18349` Sec. `sec:higher:dim` that temporal-scalar and hard-mode sextic contributions are "negligible in practice": across the `BM-A` scan $x \in [0.0054, 0.068]$ (`arXiv:2405.18349` Fig. `fig:alpha-beta`), temporal $W_0^a$ shifts reach $\mathcal{O}(50\%)$ at the strong end.
   - **Hard-mode vs. soft-$W_0^a$ non-sextic dim-6 operators:** The **hard-mode** gauge-kinetic operator $a_{H^2 W^2}^{\rm hard}|\Phi|^2 W_{ij}^2$ exceeds $c_{6,\rm hard}$ for $x \gtrsim 0.02$ (e.g. $-0.083\%$ vs $-0.030\%$ at $x=0.050, g^2=0.90$), though both remain $<0.1\%$ there, and the **hard-mode** derivative operator $c_{dH2}^{\rm hard}(\partial_i |\Phi|^2)^2$ shifts $\sigma_3$ by $\le +0.14\%$ across all scanned minimal SU(2) points. However, the **same-order soft-$W_0^a$ 1-loop contributions** to those exact two operators are **~30× larger**: $a_{H^2 W^2, A_0} = -\frac{g_3^4}{384\pi m_D^3}$ (from KLRS $Z_W = 1 + \frac{g_3^2}{24\pi M_{W_0}}$, `arXiv:2405.18349` Eq. `eq:soft-DR`) has opposite sign and at `BM-A` ($x=0.015$, $\varphi_0=2.653$) gives $Z_W - 1 = -0.542\%$, shifting $\delta y_c/y_{c,0} = +1.70\%$ and $\delta R = +5.27\%$ standalone (linear $-9(Z_W-1) = +4.88\%$, vs. hard $-0.160\%$) and offsetting $c_{6,A_0}$ from $-18.84\%$ to $-16.02\%$ (and `soft` from $-14.22\%$ to $-12.72\%$; 60% cancellation at $x=0.050$). Similarly, $c_{dH2, A_0} = +\frac{g_3^4}{512\pi m_D^3}$ gives $Z_\phi - 1 = +0.407\%$ at `BM-A` ($x=0.015$), shifting $\sigma_3$ by $+0.0610\%$ (baseline; exact wall-profile factor $0.15$) / $+0.0500\%$ (on top of $c_{6,A_0}$), vs. hard $+0.0016\%$ (up to $+1.51\%$ baseline / $+0.18\%$ on $c_{6,A_0}$ at $x=0.003$, and $+3.58\%$ / $+0.27\%$ at `BM-B`, $x=0.003$).
3. **Exact hard-mode SU(2)+Higgs gauge-invariant dim-6 basis (from `2605.15176v2/anc/SM_HDO.txt`):** Eliminating $|D^2 H|^2$, $(D_i W_{ij})^2$, $J_i^a D_j W_{ij}^a$, and $|D_i H|^2 |H|^2$ cancels **all** $\xi$ and $\xi^2$ terms identically (verified symbolically in `verify_matching.py`), yielding (in units $\mathcal{I}_3^{b,0} = \zeta(3)/(128\pi^4 T^2)$, pure bosonic $g_s = g_Y = y_t = Z_f = 0$):
   $$c_{6,\rm hard}^{\rm SU(2)} = \frac{\zeta(3)}{128\pi^4}\left(\frac{3}{16}g^6 + \frac{1}{6}g^4\lambda_\phi - \frac{35}{3}g^2\lambda_\phi^2 + \frac{104}{3}\lambda_\phi^3\right),$$
   $$c_{dH2}^{\rm hard} = \frac{\zeta(3)}{256\pi^4}\left(\frac{23}{16}g^4 - 10 g^2\lambda_\phi + 4\lambda_\phi^2\right), \qquad a_{H^2 W^2}^{\rm hard} = \frac{\zeta(3)}{128\pi^4}\left(\frac{101}{96}g^4 - \frac{1}{4}g^2\lambda_\phi\right).$$
4. **Literature typo caught in `arXiv:2405.18349` Eq. `eq:dim6` (factor of 3):** Exact tree-level elimination of $S$ from `eq:lag-4d` ($V \supset \frac12 m_{s,3}^2 S^2 + \frac12 \mu_{m,3} |\Phi|^2 S + \frac12 \lambda_{m,3} |\Phi|^2 S^2 + \frac13 \mu_{3,3} S^3$) gives
   $$c_{6,S}^{\rm tree} = \frac{\lambda_{m,3}\mu_{m,3}^2}{8 m_{s,3}^4} - \frac{\mu_{3,3}\mu_{m,3}^3}{24 m_{s,3}^6} = \frac{\mu_{m,3}^2}{24}\left(\mathbf{3}\,\frac{\lambda_{m,3}}{m_{s,3}^4} - \frac{\mu_{m,3}\mu_{3,3}}{m_{s,3}^6}\right),$$
   whereas `eq:dim6` omits the factor of **3** on $\lambda_{m,3}/m_{s,3}^4$. Near `BM-B`, this typo shifts $L/T_c^4$ by **$+7.6\%$ to $+229\%$** (and **$+136.6\%$** right at `BM-B`: $M_s=325$, $\sin\theta=0.20$, $\lambda_m=2.5$, $\mu_3=0$). We also supply the complete exact 1-loop tadpole-cancelled singlet matching through $c_{8,S}$ (verified symbolically and against the exact 2-field potential to ratio $1.0022$ at $\varphi=0.05$) and the tree-level derivative operator $c_{dH2,S} = \frac{\mu_{m,3}^2}{8 m_{s,3}^4}(\partial_i|\Phi|^2)^2$.
5. **Singlet-induced 3D EFT validity boundaries (vs. exact 2-field soft EFT):**
   - For the **$\mathbb{Z}_2$ singlet** ($g^2=0.5, M_\phi=125, v_0=246$ GeV), the truncated super-renormalizable EFT fails at 5% in $L/T_c^4$ once $x_{\rm bar} \lesssim 0.11\text{--}0.14$ (e.g. $x=0.115$ at $M_s=350$ GeV, $m_S/T_c=1.15$). Keeping $c_6$ cuts the error by $>10\times$ and extends the 5% validity contour down to $x_{\rm bar} \approx 0.039\text{--}0.079$. Once $x_{\rm bar} < 0$ (e.g. $M_s=280, \lambda_m=3.2$: $x_{\rm bar}=-0.099, m_S/T_c=0.58$), the truncated EFT has no transition while $c_6$ finds $T_c = 202.8$ GeV vs. exact 2-field $205.0$ GeV (though $L/T_c^4$ is off by $-52.4\%$ because $c_8 \varphi_c^2/(2 c_6) = 0.48$ signals dim-8 breakdown).
   - For the **cubic-portal singlet** ($g^2=0.9, \lambda_m=2.5, \lambda_s=1.0, \mu_3=0$), tree-level $c_{6,S}$ provides $70\text{--}85\%$ of $c_{6,\rm tot}$. Truncated EFT errors exceed $5\%$ already for $x_{\rm bar} \le 0.093\text{--}0.104$ ($\sin\theta \ge 0.052$ at $M_s=450$ GeV; $>9.8\%$ even at $\sin\theta=0.01$ for $M_s=325$ GeV). Keeping $c_6$ extends 5% accuracy to $\sin\theta = 0.132$ ($x=+0.064$) at $M_s=450$ GeV and $\sin\theta = 0.201$ ($x=+0.066$) at $M_s=800$ GeV. At `BM-B` ($M_s=325, \sin\theta=0.20, \lambda_m=2.5, \mu_3=0$), $x_{\rm bar}=-0.147$ ($m_S/T_c=1.20$): the truncated EFT has no transition, while $+c_6$ gives $T_c = 195.8$ GeV vs. exact 2-field $202.2$ GeV ($-49.6\%$ in $L/T_c^4$, with dim-8 ratio $0.321$).
   - Tree-level $c_{dH2,S}$ shifts $\sigma_3$ by $+0.33\%$ to $+1.64\%$ (exact 2-field metric $Z_{\rm eff}(\varphi) = 1 + (dS_{\rm min}/d\varphi)^2$) across $M_s = 550\to 325$ GeV, agreeing with the dim-6 operator prediction ($+0.33\%$ to $+0.88\%$) until `BM-B` where dim-8 corrections appear ($+3.24\%$ vs $+1.64\%$).
   - Two-loop 3D $\overline{\mathrm{MS}}$ running from `arXiv:2510.26878` ($\beta_c = 16\pi^2 \mu\,dc/d\mu$, $\beta_{\lambda_3} \supset -c_6(18g_3^2 - 96\lambda_3)$, $\beta_{c_6} \supset 204 c_6^2$) over $\mu_3 \in [g_3^2, 2\pi T]$ shifts $x$ by $+0.0002$ ($c_6=10^{-3}$) to $+0.0037$ ($c_6=0.02$), and $c_6$ by $-0.24\%$ to $-4.75\%$.

---

## 1. Exact Matching & Field-Redefinition Verification (`verify_matching.py`)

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

*(Note: in `2405.18349` Sec. II, $\aleph_L$ was independently re-evaluated to 40 digits as $791.930652363945143$, matching the published `791.9306523639452(1)` to $-5.7\times 10^{-14}$, and $\beta_y = \frac{3}{16(4\pi)^2}(17+48x-64x^2)$ matches `2510.26878` $\beta_{m_3^2}^{\rm LO} = -\frac{39}{16}g_3^4 - 9g_3^2\lambda_3 + 12\lambda_3^2 - 12 g_3^2 \lambda_{\phi^2 W_0^2} + 6\lambda_{\phi^2 W_0^2}^2$ upon removing $W_0^a$.)*

### 1.2 Singlet Integration Out (`2405.18349` App. C)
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
- **Direct Taylor self-check (`CHECK B` in `validity_maps_and_checks.py`):** In the $\mathbb{Z}_2$ limit ($M_s=350, \lambda_m=2.5, T=250$ GeV), `(V_2field - V_softer_c6) / (c_{8,S}\varphi^8/16)` equals `1.0022` at $\varphi=0.05$, `0.9978` at $\varphi=0.10$, `0.9914` at $\varphi=0.20$. In the cubic-portal limit ($M_s=550, \sin\theta=0.20, \lambda_m=2.5, T=260$ GeV), the residual between `V_2field` and `V_softer_c6+c8` scales as $\varphi^4$ (`1.41e-6` at $\varphi=0.05$ vs `2.21e-5` at $\varphi=0.20$, ratio $15.6 \approx 4^2$), reflecting only the expected 2-loop $\mathcal{O}(1/(4\pi)^2)$ shift $\delta S_{\rm 1l}(X)$.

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

*(Basis note — SU(2) analog of `arXiv:2503.18904` eq. `eq:super soft beta` `(1 - x_LO)`:)* In Basis 1 (keeping $(\partial_i|\Phi|^2)^2$), $W_0^a$ generates no direct $|D_i\Phi|^2|\Phi|^2$ term because it couples only to the SU(2) singlet $|\Phi|^2$, so there is no $\mathcal{O}(x)$ shift in $c_{6,A_0}$. Transforming to the alternative basis (eliminating $(\partial_i|\Phi|^2)^2$ in favor of $|D_i\Phi|^2|\Phi|^2$ via $\Phi \to \Phi - c_{dH2,A_0}|\Phi|^2\Phi$) yields $c_{6,A_0}^{\rm alt} = \frac{3 h_3^2}{192\pi m_D^3}(h_3 - 2\lambda_3) = \frac{g_3^6}{512\pi m_D^3}(1 - 4 x_{\rm LO})$ (the factor of 4 reflects $M_{W_0}^2 = m_D^2 + \frac14 g_3^2\phi^2$ vs. Abelian $M_{B_0}^2 = m_D^2 + g_3^2\phi^2$); restoring the induced $\delta x$, $-\frac32 \epsilon E\varphi^5$, and $a_{DH^2H^2} = -2 c_{dH2,A_0}$ preserves physical invariance ($\Delta\delta L = 0.0001\%$ at $x=0.075$, $0.0059\%$ at $x=0.030$, $0.193\%$ at $x=0.010$).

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

*(Here $\delta R_{{\rm soft}+Z_W}$ includes hard $c_6$ plus finite-$M_{W_0}$ gauge screening $Z_W(\varphi)/Z_W(0) = \frac{1 + 1/(24\pi\sqrt{y_D + \varphi^2/4})}{1 + 1/(24\pi\sqrt{y_D})}$. Note clean convergence $\delta R_{c_6} \to \delta R_{c_6+c_8} \to \delta R_{\rm full\,soft}$ and $\delta R_{c_6+H^2W^2,A_0} \to \delta R_{{\rm soft}+Z_W}$ for $\epsilon_{A_0} \lesssim 0.6$, i.e. $x \gtrsim 0.02$. Full tables for `SM_like g^2=0.42` and `BM-B g^2=0.90` are in `results_hdo.json`.)*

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
| **`BM-B`** ($g^2=0.90$, $n_f=0$, $y_D=0.926$) | Hard $c_6$ | 0.0160 | 0.0091 | 0.0070 |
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
- At $x=0.010$ ($\bar r=3.112$): $\delta R_{\rm LO}=-39.06\%$, $\delta R_{\rm NLO,dir}=-40.76\%$ (linearized Feynman-Hellmann fails wildly at $-92.2\%$ once $\bar r \gtrsim 0.5$, proving exact nonlinear resummation in $\varphi_c$ is mandatory for strong transitions!).
- Similarly, NLO corrections enlarge $|\delta R|$ slightly relative to LO (by $\sim 0.4\%\text{--}2\%$ absolute around $x=0.02\text{--}0.05$) because the 2-loop gauge term shifts the baseline transition slightly stronger ($\varphi_c$ larger).

---

## 4. Singlet-Induced SU(2)+Doublet+Singlet 3D EFT

Benchmarking truncated softer EFT (`TRUNC`, $c_6=c_8=0$), sextic-augmented softer EFT (`+C6`, $c_6 = c_{6,\rm tree}+c_{6,S1}+c_{6,A_0}+c_{6,\rm hard}$), and exact 2-field (doublet+singlet+dynamical $W_0^a$) soft-EFT minimization (`2f`, with identical hard $c_{6,\rm hard}$).

### 4.1 $\mathbb{Z}_2$-Symmetric Singlet ($g^2=0.50, M_\phi=125, v_0=246$ GeV, $\sin\theta=\mu_3=0$, $\lambda_s=1.0$)
Selected points and exact $|\Delta L / L_{2f}| = 1\%, 5\%, 10\%$ validity contours:

| $M_s$ (GeV) | Model | $1\%$ contour $(\lambda_m, x_{\rm bar}, m_S/T_c)$ | $5\%$ contour | $10\%$ contour |
|---|---|---|---|---|
| 220 | `TRUNC` | $(1.62, +0.183, 0.71)$ | $(1.88, +0.142, 0.62)$ | $(1.95, +0.125, 0.58)$ |
| 220 | `+C6` | $(1.99, +0.115, 0.56)$ | $(2.10, +0.079, 0.50)$ | $(2.13, +0.062, 0.47)$ |
| 280 | `TRUNC` | $(2.02, +0.171, 0.95)$ | $(2.39, +0.126, 0.88)$ | $(2.51, +0.107, 0.85)$ |
| 280 | `+C6` | $(2.58, +0.095, 0.83)$ | $(2.76, +0.060, 0.78)$ | $(2.84, +0.039, 0.75)$ |
| 350 | `TRUNC` | $(2.39, +0.161, 1.20)$ | $(2.84, +0.115, 1.15)$ | $(3.00, +0.096, 1.13)$ |
| 350 | `+C6` | $(3.12, +0.081, 1.11)$ | $(3.36, +0.047, 1.08)$ | $(3.49, +0.026, 1.06)$ |
| 450 | `TRUNC` | $(2.75, +0.153, 1.46)$ | $(3.24, +0.107, 1.41)$ | $(3.42, +0.089, 1.40)$ |
| 450 | `+C6` | $(3.57, +0.071, 1.38)$ | $(3.84, +0.039, 1.36)$ | $(3.99, +0.019, 1.35)$ |

In the negative-$x$ regime ($M_s=280, \lambda_m=3.2$: $x_{\rm bar}=-0.0986$, $m_S/T_c=0.58$, $c_6=0.280$, $99.9\%$ 1-loop singlet): `TRUNC` yields no transition; `+C6` gives $T_c = 202.80$ GeV vs. `2f` $205.04$ GeV, but $\delta L/L_{2f} = -52.35\%$ because $c_8\varphi_c^2/(2c_6) = 0.482$ (dim-8 breakdown).

### 4.2 Cubic-Portal Singlet Around `BM-B` ($g^2=0.90, \lambda_s=1.0, M_\phi=125, v_0=246$ GeV)

| $M_s$ | $\sin\theta$ | $\lambda_m$ | $\mu_3$ | $x_{\rm bar}$ | $m_S/T_c$ | $c_{6,\rm tot}$ (tree%) | $T_c^{\rm tr}$ / $T_c^{c_6}$ / $T_c^{2f}$ (GeV) | $\delta L_{c_6/2f}$ | `eq:dim6` typo shift | $c_8\varphi_c^2/(2c_6)$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 325 | 0.20 | 2.5 | 0 | $-0.1468$ | 1.20 | 0.424 (80.5%) | n/a / 195.8 / 202.2 | $-49.6\%$ | $+136.6\%$ | 0.321 |
| 325 | 0.20 | 2.0 | 0 | $+0.0030$ | 1.27 | 0.162 (79.6%) | 221.7 / 206.1 / 206.9 | $-20.3\%$ | $+71.8\%$ | 0.192 |
| 325 | 0.20 | 1.5 | 0 | $+0.0719$ | 1.34 | 0.067 (79.1%) | 211.1 / 210.6 / 210.7 | $-5.1\%$ | $+17.4\%$ | 0.072 |
| 325 | 0.15 | 2.0 | 0 | $+0.0512$ | 1.25 | 0.094 (76.8%) | 212.6 / 211.1 / 211.3 | $-9.5\%$ | $+30.8\%$ | 0.144 |
| 325 | 0.10 | 2.0 | 0 | $+0.0820$ | 1.25 | 0.045 (69.6%) | 214.8 / 214.5 / 214.6 | $-3.1\%$ | $+8.6\%$ | 0.101 |
| 325 | 0.20 | 2.5 | $+100$ | $-0.0349$ | 1.19 | 0.251 (84.6%) | 239.8 / 208.6 / 210.3 | $-32.2\%$ | $+122.0\%$ | 0.262 |
| 325 | 0.20 | 2.5 | $-100$ | $-0.4546$ | 1.23 | 0.872 (78.5%) | n/a / 167.7 / 193.4 | $-71.3\%$ | $+186.0\%$ | 0.365 |
| 450 | 0.20 | 2.5 | 0 | $+0.0144$ | 1.67 | 0.134 (81.2%) | 251.9 / 239.1 / 239.7 | $-14.3\%$ | $+62.1\%$ | 0.143 |
| 550 | 0.20 | 2.5 | 0 | $+0.0404$ | 1.93 | 0.110 (82.6%) | 268.9 / 265.3 / 265.6 | $-8.0\%$ | $+43.0\%$ | 0.085 |
| 550 | 0.15 | 2.0 | 0 | $+0.0913$ | 2.01 | 0.042 (81.4%) | 261.0 / 260.8 / 260.9 | $-2.3\%$ | $+7.6\%$ | 0.035 |

*(Validity contours at fixed $g^2=0.9, \lambda_m=2.5, \lambda_s=1.0, \mu_3=0$: $5\%$ error in $L/T_c^4$ occurs at $\sin\theta = 0.052$ ($x=+0.093$) [`TRUNC`] vs. $0.132$ ($x=+0.064$) [`+C6`] for $M_s=450$ GeV; $0.074$ ($+0.099$) vs. $0.175$ ($+0.063$) for $M_s=600$ GeV; $0.082$ ($+0.104$) vs. $0.201$ ($+0.066$) for $M_s=800$ GeV. Full tables in `results_contours.json`.)*

*(Caveat on `TRUNC` at $x_{\rm bar}(T_c) \le 0$: where $x_{\rm bar}(T)$ crosses zero with $T$, `TRUNC` locates a spurious high-$T$ transition where $x_{\rm bar}(T) \to 0^+$, overestimating $L/T_c^4$ by $10\times\text{--}1000\times$.)*

### 4.3 Tree-Level Singlet Derivative Operator $c_{dH2,S}$ (Surface Tension Check)
Comparing the exact 2-field kinetic metric $Z_{\rm eff}(\varphi) = 1 + (dS_{\rm min}/d\varphi)^2$ against the dim-6 operator $Z_{\rm dim6}(\varphi) = 1 + 2\hat c_{dH2,S}\varphi^2$ at $T_c$:
- $(M_s=550, \sin\theta=0.20, \lambda_m=2.5)$: $+0.35\%$ (`2f`) vs. $+0.33\%$ (`dim-6`).
- $(M_s=450, \sin\theta=0.20, \lambda_m=2.5)$: $+0.51\%$ (`2f`) vs. $+0.54\%$ (`dim-6`).
- $(M_s=325, \sin\theta=0.20, \lambda_m=2.0)$: $+0.77\%$ (`2f`) vs. $+0.88\%$ (`dim-6`).
- $(M_s=325, \sin\theta=0.20, \lambda_m=2.5)$ (`BM-B`): $+1.64\%$ (`2f`) vs. $+3.24\%$ (`dim-6`).

---

## 5. Limitations & Open Caveats

1. **Matching order on `BM-A` / `BM-B`:** Our 4D$\to$3D singlet matching uses tree-level zero-$T$ relations plus 1-loop hard thermal masses and 1-loop pure-gauge quartic constant at $\bar\mu = 4\pi e^{-\gamma_E}T$ (giving `BM-A` $T_c/M_\phi = 2.868$ trunc / $2.824$ +$c_6$, vs. `2405.18349` Table `tab:TcTp:BMA` $2.589$ with full 2-loop mass/1-loop coupling matching and running; note `BM-B` enters $x_{\rm bar} < 0$ at $\lambda_m=2.5$ under 1-loop matching, illustrating precisely the regime where `2405.18349` warns $c_6$ cannot be dropped).
2. **Nonperturbative magnetic sector & lattice matching:** Near the SU(2) critical endpoint $x_* = 0.0983(15)$, perturbation theory breaks down regardless of HDOs. Moreover, simulating $c_{6,3}(\Phi^\dagger\Phi)^3$ on the lattice requires the lattice-regularization counterterms beyond `2510.26878`'s 1-loop linear quartic shift $\delta\lambda_3^L = -12\Sigma c_{\phi^6}$.
3. **Dynamical vs. integrated-out $S$ in 2-loop terms:** We omitted 2-loop singlet-doublet sunsets in `V_2field` and `softer_c6` alike so that the truncation comparison isolates purely the tree+1-loop singlet & $W_0^a$ dim-6/dim-8 effects.
4. **Weakest step:** The `BM-B` comparison relies on 1-loop (rather than full 2-loop `DRalgo`) hard-to-soft matching of `m_phi3^2` and `lam_phi3`, and the 1-loop `c_{6,S}` vs. `c_{6,tree}` breakdown is evaluated at a fixed scale $\bar\mu = 4\pi e^{-\gamma_E} T$; additionally, the `a_{H^2 W^2}` (both hard and soft-$W_0^a$) shifts use the LO $Z_W(\varphi)^{-3/2}$ rescaling of the 1-loop gauge cubic term rather than a full 2-loop $W_i^a$-$W_0^a$ sunset effective potential (which also captures finite $m_W/M_{W_0}$ and longitudinal polarization effects).

---

## 6. Files & Reproduction Commands

All code and JSON outputs are in `submission/PC-015642/`:
- `verify_matching.py` — SymPy $\xi$-cancellation of `2605.15176v2/anc/SM_HDO.txt`, exact singlet tree+1-loop matching (incl. `eq:dim6` typo check), soft-$W_0^a$ dim-6 operators (`c_{6,A_0}`, `c_{dH2,A_0}`, `a_{H^2 W^2, A_0}`, KLRS `1/(24\pi)`, `1-4x_LO` basis relation), exact cubic-sextic factorization, and 40-digit $\aleph_L$ check.
- `compute_hdo_shifts.py` — produces `results_hdo.json` (Parts 1, 2, 2b, 2c, 3a, 3b, 3c, 4).
- `validity_maps_and_checks.py` — produces `results_contours.json` (`2503.18904` Abelian check, exact $1\%/5\%/10\%$ validity contours, exact $\mathbb{Z}_2$ Taylor match to $c_{8,S}$, 2-field kinetic metric check).

Run (single-threaded, ~1.5 min total):
```bash
python3 submission/PC-015642/verify_matching.py
python3 submission/PC-015642/compute_hdo_shifts.py
python3 submission/PC-015642/validity_maps_and_checks.py
```

### Sources Opened & Cited
- `arXiv:2405.18349` (Ekstedt, Schicho, Tenkanen, *Phys. Rev. D* 110, 096006 (2024)) — TeX source inspected: `eq:S3d`, `eq:V:3d`, `eq:Veff:su2:LO:bro`, `eq:alephL`, `eq:betay`, `eq:BMA`, `eq:BMB`, `tab:TcTp:BMA`, `eq:soft-DR`, `eq:lam-softer`, `eq:lag-4d`, `eq:reduce:x:effect`, `eq:dim6`, `eq:Gamma3-cubic`, `eq:Pi3-cubic`, `eq:alpha`.
- `arXiv:2503.18904` (Bernardo, Klose, Schicho, Tenkanen, v2 May 2026) — TeX source inspected: `eq:c6:soft:EFT`, `eq:super soft beta`, `eq:R soft analytic estimate`, `sec:outlook`.
- `arXiv:2605.15176v2` (Bernardo, Reinle, Schicho, *Comput. Phys. Commun.*, Dec 2026) — TeX source & ancillary `SM_HDO.txt` inspected: `eq:dim6_SM` and pure-SU(2) hard dim-6 coefficients.
- `arXiv:2602.06962v2` (Bernardo, Chala, Gil, Schicho, Jul 2026) — TeX source inspected: `sec:outlook`, App. `app:thermal:masses:SU2`.
- `arXiv:2510.26878v2` (Chala, Dashko, Guedes, Mar 2026) — TeX source inspected: `eq:lagrangian3d`, `eq:betafunctions`, `sec:conclusions`.
- `arXiv:2507.16905v2` (Chala, Fiore, Gil, Jul 2026) — TeX source & ancillary `matching` inspected: `sec:phasestructure`.
