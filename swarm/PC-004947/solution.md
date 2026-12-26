# PC-004947 — High-Temperature Expansion Error in SMEFT Electroweak Gravitational-Wave Forecasts

## 1. Executive Summary & Headline Claim

For the benchmark dimension-six SMEFT electroweak phase transition (EWPT),
$$\mathcal{L} = \mathcal{L}_{\rm SM} - \frac{1}{\Lambda^2}(H^\dagger H)^3, \qquad c_6 = \frac{1}{\Lambda^2}, \qquad \Lambda \in \{570,\; 587.22,\; 590,\; 620,\; 660,\; 700\}\,\mathrm{GeV}$$
(with $\Lambda = 587.22\,\mathrm{GeV}$ matching $c_\phi = 2.9\,\mathrm{TeV}^{-2}$ in [arXiv:2503.20016](https://arxiv.org/abs/2503.20016)), we carry the 3D EFT calculation **one consistent order beyond** the super-renormalizable NLO 2-loop gauge-invariant action $\mathcal{B}_0 + \mathcal{B}_1$ of [arXiv:2512.05565](https://arxiv.org/abs/2512.05565) / [arXiv:2601.05793](https://arxiv.org/abs/2601.05793) (**Track A**), retaining all hard 1-loop 3D dimension-six scalar sextic, scalar-derivative, spatial gauge–Higgs, and temporal-scalar operators (including finite $d = 3-2\epsilon$ rational $c_6$ terms) and evaluating the 1-loop fluctuation determinants around the bounce **without a derivative expansion** via a modified $3\times 3$ coupled Gel'fand–Yaglom (GY) solver generalizing [arXiv:2610.12284](https://arxiv.org/abs/2610.12284) to $\mathrm{SU}(2)_L\times\mathrm{U}(1)_Y$. We then compare against unexpanded 4D thermal potentials using exact $J_B, J_F$ integrals in the 2PI/modified-daisy framework of [arXiv:2607.21252](https://arxiv.org/abs/2607.21252) and Arnold–Espinosa daisy resummation (**Track B**), decomposed **apples-to-apples** at 1-loop order.

**Core quantitative findings (fixed 4D $\overline{\mathrm{MS}}$ inputs, fixed sound-wave GW prescription with $v_w = 1.0$, $g_* = 106.75$):**

1. **Pure high-$T$ truncation error grows monotonically with $m_t/(\pi T_n)$ (apples-to-apples 1-loop decomposition, `1L_highT_withC6` vs `2pi_nlo_plus_hG`):**
   *(In `1L_highT_withC6`, the $\mathcal{O}(m^6/T^2)$ hard sextic `c6_ht_add` retains the transverse-only `2/3` gauge factor from $4 W_T + 2 Z_T$ alongside the top loop, matching `run_trackB_fast.py` consistently.)*
   - $\Lambda = 700\,\mathrm{GeV}$ ($m_t/(\pi T_n)=0.41$): $\Delta T_n = -0.14\,\mathrm{GeV}$, $\Delta\alpha/\alpha = +1.6\%$, $\Delta(\beta/H)/(\beta/H) = +0.3\%$, $\Omega_{\rm sw}^{\rm Up}$ shifts by **$1.05\times$**.
   - $\Lambda = 660\,\mathrm{GeV}$ ($m_t/(\pi T_n)=0.51$): $\Delta T_n = +0.003\,\mathrm{GeV}$, $\Delta\alpha/\alpha = +0.6\%$, $\Delta(\beta/H)/(\beta/H) = -0.6\%$, $\Omega_{\rm sw}^{\rm Up}$ shifts by **$1.03\times$**.
   - $\Lambda = 620\,\mathrm{GeV}$ ($m_t/(\pi T_n)=0.67$): $\Delta T_n = +0.14\,\mathrm{GeV}$, $\Delta\alpha/\alpha = -3.3\%$, $\Delta(\beta/H)/(\beta/H) = +10.0\%$, $\Omega_{\rm sw}^{\rm Up}$ shifts by **$0.75\times$** ($1.33\times$ high-$T$ overestimate).
   - $\Lambda = 590\,\mathrm{GeV}$ ($m_t/(\pi T_n)=1.01$): $\Delta T_n = -0.15\,\mathrm{GeV}$, $\Delta\alpha/\alpha = -21.0\%$, $\Delta(\beta/H)/(\beta/H) = +46.0\%$, $\Omega_{\rm sw}^{\rm Up}$ shifts by **$0.26\times$** (**$3.9\times$ high-$T$ overestimate**).
   - $\Lambda = 587.22\,\mathrm{GeV}$ ($m_t/(\pi T_n)=1.09$, vs `daisy_ae`): $\Delta T_n = +0.32\,\mathrm{GeV}$, $\Delta\alpha/\alpha = -30.5\%$, $\Delta(\beta/H)/(\beta/H) = +12.2\%$, $\Omega_{\rm sw}^{\rm Up}$ shifts by **$0.32\times$** (**$3.2\times$ high-$T$ overestimate**).
   - Crucially, comparing naive 1-loop Track B ($T_n = 45.5\,\mathrm{GeV}$) directly against 2-loop Track A ($T_n = 62.3\,\mathrm{GeV}$) at $\Lambda = 587.22\,\mathrm{GeV}$ yields a **$40\times$–$120\times$** apparent gap in $\Omega_{\rm sw}h^2$, of which **$\sim 30\times$ comes from 2-loop matching ($g_s^2 y_t^2 T^2$, $c_6 T^4/4$, $V_2^0$, $Z_{\rm NLO}$)** rather than from expanding $J_B, J_F$.
2. **Hard 3D dim-6 operator hierarchy (Track A, ultrasoft & soft):**
   - **Hard sextic $c_{6,\rm SM}^{\rm phys}$ (top-dominated $\zeta(3)$ loop):** Largest HDO by far ($c_{6,\rm SM}^{\rm phys}/c_{6,3}^{\rm tree} = -0.500$ to $-0.085$ for $\Lambda = 570$–$660\,\mathrm{GeV}$). At $\Lambda = 587.22\,\mathrm{GeV}$ (`NLO_noHDO` $\to$ `NLO_phi6_resum`), $T_n: 56.34 \to 62.32\,\mathrm{GeV}$ ($+10.6\%$), $\alpha: 0.0432 \to 0.0602$ ($+39.4\%$), $\beta/H: 412.3 \to 503.1$ ($+22.0\%$), $\Omega_{\rm sw}^{\rm noUp}: 3.21\times 10^{-14} \to 9.15\times 10^{-14}$ ($2.85\times$), $\Omega_{\rm sw}^{\rm Up}: 4.42\times 10^{-15} \to 8.22\times 10^{-15}$ ($1.86\times$). At $\Lambda = 570\,\mathrm{GeV}$ ($m_t/(\pi T_n) = 1.58$), `NLO_noHDO` fails to nucleate ($\min \mathcal{B} = 284.3$), whereas `NLO_phi6_resum` nucleates at $T_n = 39.17\,\mathrm{GeV}$ ($\alpha = 1.74$, $\beta/H = 58.6$, $\Omega_{\rm sw}^{\rm Up} = 6.32\times 10^{-10}$). Dropping redundant operators (Green's basis $\xi=0,1$ vs physical basis) underestimates $|\Delta \mathcal{B}_{c_6}|$ by **18%–25%** across $\Lambda = 570$–$660\,\mathrm{GeV}$ (reproducing the band mechanism of [2503.20016](https://arxiv.org/abs/2503.20016) Fig. 2).
   - **Radial scalar-derivative $\alpha_K = \frac{1}{2}(a_1^{\rm phys}+a_3^{\rm phys})$:** Small for $\Lambda \ge 587.22\,\mathrm{GeV}$ ($\Delta T_n = -0.05$ to $-0.003\,\mathrm{GeV}$, $|\Delta\Omega_{\rm sw}/\Omega_{\rm sw}| \le 2.1\%$), **but amplified to $\mathcal{O}(1)$ at $\Lambda = 570\,\mathrm{GeV}$** near the supercooled turnaround minimum ($T_n: 39.17 \to 38.38\,\mathrm{GeV}$, $\alpha: 1.74 \to 2.17$ [$+24.9\%$], $\beta/H: 58.6 \to 46.0$ [$-21.5\%$], $\Omega_{\rm sw}^{\rm Up}: 6.32\times 10^{-10} \to 1.24\times 10^{-9}$ [**$1.96\times$**]).
   - **Finite $d = 3 - 2\epsilon$ temporal-scalar $c_6$ operators in the soft EFT (`aH4W02_1_c6`, `aH4B02_c6`, `aH4B0W0_c6`):** Previously dropped if $d=3$ is set before expanding $I_4[2] = (1/\epsilon + L_b)/(16\pi^2)$. They are **$8\times$–$170\times$ larger** than the SM $H^4 X_0^2$ action shift ($\Delta\mathcal{B}_{X_0}^{c_6,\rm fin} = -0.41$ to $-6.96$ vs $\Delta\mathcal{B}_{\rm hom,g} = -0.011$ to $-0.039$), reaching **$-5.0\%$ of $\mathcal{B} = 140$ at $\Lambda = 660\,\mathrm{GeV}$** and independently confirmed inside the soft modified-GY determinant ($\Delta(-\ln A)_{X_0}^{c_6,\rm fin} = -0.423$ at $\Lambda=587.22\,\mathrm{GeV}$, $-1.826$ at $\Lambda=620\,\mathrm{GeV}$).
   - **Custodial-violating $H^4 D^2$ shift in the $Z + G^0$ modified-GY determinant ($a_D = a_3^{\rm phys} - a_1^{\rm phys}$):** Non-derivative-expanded modified GY yields $\Delta(-\ln A)_{\rm der+g}^{\rm GY} = +0.239$ to $+0.909$ (ultrasoft) vs homogeneous spatial gauge–Higgs $\Delta\mathcal{B}_{\rm hom,g} = -0.011$ to $-0.039$ — **$\sim 20\times$ larger**, traced analytically to the $Z$-boson mass renormalization $m_Z^2(\phi)\to m_Z^2(\phi)[1+\frac{1}{2}(a_3^{\rm phys}-a_1^{\rm phys})\phi^2]$ ($\Delta S_Z^{\rm ana}(a_D) = +0.235, +0.360, +0.872, +0.831$ vs GY $Z$-sector $+0.212, +0.352, +0.880, +0.723$). Meanwhile, inserting the negative top sextic $c_{6,\rm SM}^{\rm phys}$ directly into $\mathcal{O}_S, \mathcal{O}_\chi$ drives $\frac{15}{4}c_{6,\rm SM}^{\rm phys}\phi_0^4 / m_F^2 = -15.1$ to $-1.69$, causing large tachyonic shifts ($+6.52$ to $+27.32$) that signal the breakdown of treating the top sextic inside the 3D 1-loop determinant.
3. **Literature audit corrections found during verification:**
   - **Misprint in [2512.05565](https://arxiv.org/abs/2512.05565) Eq. (15):** Printed $B = (-17 g^4 + 18 g^2 g'^2 + 3 g'^4)/(512\pi^2)$ instead of the RG-exact $(-51 g^4 + 18 g^2 g'^2 + 5 g'^4)/(512\pi^2)$ (and [2601.05793](https://arxiv.org/abs/2601.05793) Eq. (C.27) omits $H(0,0,m) = m^4/(2M^2)$ in $\mathcal{D}_{VVV}(m,m,M)$). This misprint shifts $\mathcal{B}$ at $T_n$ by **$-1.53\%$ ($\Lambda=587.22$), $-2.04\%$ ($590$), $-11.48\%$ ($620$), and $-67.61\%$ ($660\,\mathrm{GeV}$)**!
   - **Sign convention in [2601.05793](https://arxiv.org/abs/2601.05793) Eq. (A.21):** Prints $-12\mu_h^2 T c_6 L_b/(16\pi^2)$ where $\mu_h^2 = -m^2$ (matching `lmbdH4` in `matching_bos_good.txt` with $a_H = -c_6$).
   - **Basis note on [2601.05793](https://arxiv.org/abs/2601.05793) Eq. (A.22):** Contains the Landau-gauge Green's-basis SM $\zeta(3)$ sextic term, which misses the field-redefinition shift into `c6_SM_phys`.

**Double-edged validity window:** In 3D SMEFT at $\Lambda = 570\,\mathrm{GeV}$, $|\mathcal{B}_1/\mathcal{B}_0| = 0.194$ is small but $m_t/(\pi T_n) = 1.58$ and $c_{6,\rm SM}^{\rm phys}/c_{6,3}^{\rm tree} = -0.500$ break the high-$T$ expansion; at $\Lambda = 660\,\mathrm{GeV}$, $c_{6,\rm SM}^{\rm phys}/c_{6,3}^{\rm tree} = -0.085$ is small but $|\mathcal{B}_1/\mathcal{B}_0| = 0.618$ (and at $\Lambda = 700\,\mathrm{GeV}$, $|\mathcal{B}_1| > \mathcal{B}_0$ everywhere), breaking the 3D 2-loop expansion. Only $\Lambda \approx 587$–$620\,\mathrm{GeV}$ sits inside a marginal window for both expansions simultaneously — where the hard dim-6 top sextic shifts $\Omega_{\rm sw}^{\rm Up}$ by $1.9\times$–$2.1\times$ and the 2-loop-vs-1-loop matching gap reaches $30\times$–$120\times$.

---

## 2. Model, 4D Inputs, and Fixed GW Prescription

The 4D tree-level scalar potential is $V_{\rm tree}(\phi) = -\frac{1}{2}m^2\phi^2 + \frac{1}{4}\lambda\phi^4 + \frac{1}{8}c_6\phi^6$ with $H = (G^+, (\phi + h + i G^0)/\sqrt{2})^T$ and $c_6 = 1/\Lambda^2$. Parameters are matched to $(M_h, M_W, M_Z, M_t, G_F)$ as in [2601.05793](https://arxiv.org/abs/2601.05793) App. A (`matching.py:msbar_4d_params`), using 1-loop $\overline{\mathrm{MS}}$ SM boundary values at $\mu_0 = M_t$ (`g2_0 = 0.41980`, `gp2_0 = 0.12824`, `lam_SM_0 = 0.12604`, `m2_SM_0 = 88.39^2 GeV^2`, 1-loop QCD+EW top Yukawa shift `+0.0126`, cf. [1307.3536](https://arxiv.org/abs/1307.3536)), shifted by $c_6$ via $m^2 = m_{\rm SM}^2 - \frac{3}{4}c_6 v_0^4$, $\lambda = \lambda_{\rm SM} - \frac{3}{2}c_6 v_0^2$, and evolved with 1-loop SMEFT RGEs to $\bar\mu = T$ (with $\bar\mu = \pi T$ and pure tree-level 4D inputs `use_1loop_pole=False` checked in §7). Note the critical threshold where $m_{\rm tree}^2 = 0$ lies near $\Lambda \approx 593\,\mathrm{GeV}$ (so $m^2(\bar\mu=T) < 0$ at $\Lambda = 570\,\mathrm{GeV}$).

All GW forecasts use one fixed sound-wave prescription ([1910.13125](https://arxiv.org/abs/1910.13125), efficiency from [1004.4187](https://arxiv.org/abs/1004.4187)) with fixed $v_w = 1.0$ (matching [2503.20016](https://arxiv.org/abs/2503.20016) Sec. 5) and $g_* = 106.75$ (matching [2601.05793](https://arxiv.org/abs/2601.05793) Eq. 6.1):
$$\kappa_d(\alpha) = \frac{\alpha}{0.73 + 0.083\sqrt{\alpha} + \alpha}, \qquad H_n R_* = \frac{(8\pi)^{1/3} v_w}{\beta/H}, \qquad U_f = \sqrt{\frac{3}{4}\frac{\kappa_d\alpha}{1+\alpha}}, \qquad \Upsilon = 1 - \frac{1}{\sqrt{1 + 2 H_n R_*/U_f}},$$
$$f_{\rm sw} = 8.9\times 10^{-6}\,\mathrm{Hz}\cdot \frac{1}{v_w}\left(\frac{\beta}{H}\right)\left(\frac{T_n}{100\,\mathrm{GeV}}\right)\left(\frac{g_*}{100}\right)^{1/6}, \qquad \Omega_{\rm sw}^{\rm peak} h^2 = 2.65\times 10^{-6}\left(\frac{H}{\beta}\right)\left(\frac{\kappa_d\alpha}{1+\alpha}\right)^2\left(\frac{100}{g_*}\right)^{1/3} v_w\,\Upsilon.$$
Both $\Omega_{\rm sw}^{\rm noUp}$ ($\Upsilon = 1$) and $\Omega_{\rm sw}^{\rm Up}$ (with suppression $\Upsilon$) are reported throughout. Trace-anomaly strength uses $\alpha = [-V_{4D}(\phi_{\rm true}) + \frac{1}{4} T_n\,\partial_T V_{4D}(\phi_{\rm true})]/\rho_{\rm rad}(T_n)$ with $\rho_{\rm rad} = \frac{\pi^2}{30}g_* T_n^4$, and $\beta/H = T_n\,\partial_T S_{\rm eff}|_{T_n}$ via centered finite difference ($\Delta T = 0.05\,\mathrm{GeV}$).

---

## 3. Ancillary File Verification, Physical Basis, and Finite $d = 3 - 2\epsilon$ Terms

The offline ancillary files stored in `submission/PC-004947/anc/` are `matching_bos_good.txt` and `matching_fer_good.txt` from [2503.20016v2](https://arxiv.org/abs/2503.20016) (68 and 72 rules) and `SM_HDO.txt` from [2605.15176v2](https://arxiv.org/abs/2605.15176) (`DRalgo v1.6.0`, 140 rules). `matching.py` parses all three symbolically in SymPy with $I_4[1] = T^2/12$, $I_4^b[2] = (1/\epsilon + L_b)/(16\pi^2)$, $I_4^f[2] = (1/\epsilon + L_f)/(16\pi^2)$, $I_4^b[3] = Z_b[3,0] = \zeta(3)/(128\pi^4 T^2)$, and $I_4^f[3] = Z_f[3,0] = 7 Z_b[3,0]$:

- **20/20 symbolic checks return `EXACT_ZERO`:** pure-SM equality for `aH2W2`, `aH2B2`, `aH2BW`, `aW3`, `aH6_G@xi=1`, `aH4D21_map@xi=1` ($-2 c_{\phi^4 D^2}^{(1)} = a_1^G$), `aH4D22_map@xi=1` ($c_{\phi^4 D^2}^{(2)} - 2 c_{\phi^4 D^2}^{(1)} = a_3^G$), `rH4D23@xi=1`, `aH4W021@xi=1`, `aH4W022@xi=1`, `aH4B02@xi=1`, `aH4B0W0@xi=1`, and $\partial_\xi = 0$ identically for `a1_phys`, `a3_phys`, `alpha_K`, `c6_SM_phys`, `aH2W2`, `aH2B2`, `aH2BW`, `aW3`.
- **Sign & basis map:** In [2503.20016v2](https://arxiv.org/abs/2503.20016) Eq. (2), $\mathcal{L}_{\rm Mink} \supset +c_\phi|\phi|^6 \Rightarrow V = +c_6|\phi|^6$, so **`aH = -c6`**. Eliminating the redundant operators $r_{D^4}, r_{W^2 D^2}, r_{W D^2}, r_{B^2 D^2}, r_{B D^2}, r_3$ via $\mathrm{SU}(2)$ and $\mathrm{U}(1)$ Fierz identities yields the $\xi$-independent physical basis:
  $$a_1^{\rm phys} = a_1^G - r_3^G - \tfrac{3}{2}(g_2^2 r_{W^2D^2} - g_2 r_{WD^2}) - \tfrac{1}{2}(g_1^2 r_{B^2D^2} - g_1 r_{BD^2}),$$
  $$a_3^{\rm phys} = a_3^G - r_3^G - \tfrac{3}{2}(g_2^2 r_{W^2D^2} - g_2 r_{WD^2}) + \tfrac{1}{2}(g_1^2 r_{B^2D^2} - g_1 r_{BD^2}),$$
  $$\alpha_K = \tfrac{1}{2}(a_1^{\rm phys} + a_3^{\rm phys}), \qquad c_{6,\rm SM}^{\rm phys} = c_{6,\rm SM}^G + 4\lambda^2 r_{D^4} - 2\lambda(r_3^G + g_2^2 r_{W^2D^2} - g_2 r_{WD^2}).$$
  Around $H = (G^+, (\phi + h + i G^0)/\sqrt{2})^T$, this gives $K_S = 1 + \alpha_K\phi^2$ for $h$, $K_{G^0} = 1 + \frac{1}{2}(a_3^{\rm phys}-a_1^{\rm phys})\phi^2$ and $m_Z^2 \to m_Z^2[1 + \frac{1}{2}(a_3^{\rm phys}-a_1^{\rm phys})\phi^2]$ for $(G^0, Z)$ (plus $a_1^{\rm phys}\phi\phi' G^0 \partial_r G^0$), and $K_{G^\pm} = 1$, $a_D = 0$ (plus $\alpha_K\phi\phi' G^r \partial_r G^r$) for $(G^\pm, W^\pm)$.
- **`c_6`-dependent 1-loop rules in `matching_bos_good.txt`:** `['aH4B02', 'aH4B0W0', 'aH4W021', 'aH6', 'lmbdH4']`. Expanding $d = 3 - 2\epsilon$ against $I_4^b[2] = (1/\epsilon + L_b)/(16\pi^2)$ before setting $\epsilon \to 0$ uncovers **finite rational $c_6$ temporal-scalar couplings**:
  $$a_{H^4 W_0^2,1}^{c_6} = +\frac{3}{8\pi^2} g^2 c_6 T^2, \qquad a_{H^4 B_0^2}^{c_6} = +\frac{3}{8\pi^2} g'^2 c_6 T^2, \qquad a_{H^4 B_0 W_0}^{c_6} = +\frac{3}{8\pi^2} g g' c_6 T^2.$$
  At $\Lambda = 570\,\mathrm{GeV}, T = 85\,\mathrm{GeV}$, $a_{H^4 W_0^2,1}^{c_6} = +3.65\times 10^{-4}$ is **$13.3\times$ larger** in magnitude than the SM term $-2.75\times 10^{-5}$. (The $\mu^2$ term of `lmbdH4` gives $+12 m^2 T c_6 L_b/(16\pi^2)$, matching [2601.05793](https://arxiv.org/abs/2601.05793) Eq. (A.21) to machine precision.)

---

## 4. Two-Loop $V_2^0$ RG Check, Eq. (15) Correction, and Gauge Invariance

From first-principles $d=3$ Landau-gauge contraction of [2601.05793](https://arxiv.org/abs/2601.05793) App. C (restoring the missing $H(0,0,m) = m^4/(2M^2)$ term in printed Eq. C.27), the exact ultrasoft 2-loop gauge potential scales as $V_2^0 = \phi^2[A + B_{\rm exact}\ln(|\phi|/\bar\mu_3)]$ with
$$B_{\rm exact} = \frac{-51 g_3^4 + 18 g_3^2 g_3'^2 + 5 g_3'^4}{512\pi^2},$$
which cancels $-\frac{1}{2}\beta_{\bar m_3^2}\phi^2$ from [2601.05793](https://arxiv.org/abs/2601.05793) Eqs. (A.15)+(A.30) identically ($\bar\mu_3$ invariance verified to $4.55\times 10^{-12}$ at $\lambda_3 = 0$, and the soft extension `V2_0_soft_extra` matches the Eq. A.30 2-loop shift $-3.2521$ to $-3.2500$ [$0.06\%$] as $\phi \to 0$ with exact $81/16$ $\mathrm{SU}(2)$, $-7/16$ $\mathrm{U}(1)$, and $-3/4$ $h_3^2$ RG coefficients).

By contrast, [2512.05565](https://arxiv.org/abs/2512.05565) Eq. (15) prints $B = (-17 g_3^4 + 18 g_3^2 g_3'^2 + 3 g_3'^4)/(512\pi^2)$. From `data/eq15_misprint.csv`, the resulting shift $\Delta\mathcal{B} = \mathcal{B}_{\rm Eq.15} - \mathcal{B}_{\rm exact}$ at $T_n(\mathrm{NLO\_noHDO})$ is:

| $\Lambda$ [GeV] | $T_n$ [GeV] | $\mathcal{B}_{\rm exact}$ | $\Delta\mathcal{B}$ (Eq. 15 − exact) | Rel. shift |
|---:|---:|---:|---:|---:|
| 587.22 | 56.33 | 139.9670 | $-2.1467$ | $-1.53\%$ |
| 590.00 | 59.42 | 139.9553 | $-2.8491$ | $-2.04\%$ |
| 620.00 | 78.37 | 140.1235 | $-16.0929$ | $-11.48\%$ |
| 660.00 | 92.02 | 140.0755 | $-94.7034$ | $-67.61\%$ |

**Exact Nielsen identity & gauge-parameter invariance (`data/gauge_check.csv`):** At $\Lambda = 570\,\mathrm{GeV}, T = 85\,\mathrm{GeV}$, $\xi\partial_\xi V_{\rm NLO} = -C_{\rm LO} V_{\rm LO}'$ holds to $4.2\times 10^{-11}$ ($\xi=0.5$), $6.6\times 10^{-11}$ ($\xi=1$), and $3.8\times 10^{-11}$ ($\xi=3$). On the bounce action:

| $\Lambda$ [GeV] | $T$ [GeV] | $\xi$ | $\mathcal{B}_{\rm GI}^{\rm US}$ | $\mathcal{B}_{\rm GI}^{\rm soft}$ | $\mathcal{B}_{\rm trad}^{\rm US}$ |
|---:|---:|---:|---:|---:|---:|
| 590 | 58 | 0.0 | 128.2963 | 126.7785 | NA |
| 590 | 58 | 0.5 | 128.2888 | 126.7731 | 166.6678 |
| 590 | 58 | 1.0 | 128.2857 | 126.7709 | 156.8166 |
| 590 | 58 | 3.0 | 128.2779 | 126.7652 | NA |
| 620 | 78 | 0.0 | 131.2525 | 122.8215 | 206.9122 |
| 620 | 78 | 0.5 | 131.2506 | 122.8214 | 193.6798 |
| 620 | 78 | 1.0 | 131.2498 | 122.8214 | 179.3652 |
| 620 | 78 | 3.0 | 131.2478 | 122.8213 | 125.8063 |

Across $\xi \in [0, 3]$, $\mathcal{B}_0 + \mathcal{B}_1$ drifts by only **$0.00015\%$–$0.014\%$** (both ultrasoft and soft), versus **$13.3\%$ ($\xi\in[0,1]$) and $39.2\%$ ($\xi\in[0,3]$)** in the traditional bounce at $\Lambda=620\,\mathrm{GeV}$ (matching [2512.05565](https://arxiv.org/abs/2512.05565)'s $\mathcal{O}(10$–$27\%)$ for $\xi\in[0,1]$).

---

## 5. Track A Order Ladder & Perturbative HDO Breakdown

### 5.1 Nucleation observables ($\mathcal{B}_{\rm eff} = 140$, `data/trackA_ladder.csv`)

| Scale | $\Lambda$ [GeV] | Mode | $T_n$ [GeV] | $\alpha$ | $\beta/H$ | $\Omega_{\rm sw}^{\rm noUp} h^2$ | $\Omega_{\rm sw}^{\rm Up} h^2$ | $f_{\rm sw}$ [Hz] | $m_t/(\pi T_n)$ | $\mathcal{B}_0$ | $\mathcal{B}_1$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| US | 570.00 | `LO` / `NLO_noHDO` | no nuc | — | — | — | — | — | — | $\min 351.3$ / $284.3$ | — |
| US | 570.00 | `NLO_phi6_resum` | 39.166 | 1.7365 | 58.6 | $8.09\times 10^{-9}$ | $6.32\times 10^{-10}$ | $2.07\times 10^{-4}$ | 1.579 | 168.82 | $-28.82$ |
| US | 570.00 | `NLO_phi6_der_resum` | 38.380 | 2.1687 | 46.0 | $1.36\times 10^{-8}$ | $1.24\times 10^{-9}$ | $1.59\times 10^{-4}$ | 1.614 | 168.17 | $-28.17$ |
| US | 587.22 | `LO` | 49.159 | 0.0704 | 268.3 | $3.07\times 10^{-13}$ | $4.13\times 10^{-14}$ | $1.19\times 10^{-3}$ | 0.932 | 140.00 | 0 |
| US | 587.22 | `NLO_noHDO` | 56.341 | 0.0432 | 412.3 | $3.21\times 10^{-14}$ | $4.42\times 10^{-15}$ | $2.09\times 10^{-3}$ | 0.851 | 195.24 | $-55.24$ |
| US | 587.22 | `NLO_phi6_resum` | 62.318 | 0.0602 | 503.1 | $9.15\times 10^{-14}$ | $8.22\times 10^{-15}$ | $2.82\times 10^{-3}$ | 0.859 | 194.03 | $-54.03$ |
| US | 587.22 | `NLO_phi6_der_resum` | 62.272 | 0.0604 | 500.9 | $9.34\times 10^{-14}$ | $8.39\times 10^{-15}$ | $2.81\times 10^{-3}$ | 0.859 | 193.93 | $-53.93$ |
| US | 590.00 | `NLO_noHDO` | 59.433 | 0.0364 | 530.5 | $1.30\times 10^{-14}$ | $1.67\times 10^{-15}$ | $2.84\times 10^{-3}$ | 0.806 | 199.12 | $-59.12$ |
| US | 590.00 | `NLO_phi6_resum` | 64.385 | 0.0505 | 589.5 | $4.07\times 10^{-14}$ | $3.67\times 10^{-15}$ | $3.42\times 10^{-3}$ | 0.822 | 197.15 | $-57.15$ |
| US | 590.00 | `NLO_phi6_der_resum` | 64.348 | 0.0507 | 587.3 | $4.14\times 10^{-14}$ | $3.73\times 10^{-15}$ | $3.40\times 10^{-3}$ | 0.822 | 197.06 | $-57.06$ |
| US | 620.00 | `NLO_noHDO` | 78.365 | 0.0141 | 1978.0 | $8.88\times 10^{-17}$ | $8.14\times 10^{-18}$ | $1.39\times 10^{-2}$ | 0.574 | 240.33 | $-100.33$ |
| US | 620.00 | `NLO_phi6_resum` | 79.833 | 0.0172 | 1849.2 | $2.08\times 10^{-16}$ | $1.71\times 10^{-17}$ | $1.33\times 10^{-2}$ | 0.598 | 233.47 | $-93.47$ |
| US | 620.00 | `NLO_phi6_der_resum` | 79.824 | 0.0173 | 1847.7 | $2.09\times 10^{-16}$ | $1.71\times 10^{-17}$ | $1.33\times 10^{-2}$ | 0.598 | 233.38 | $-93.37$ |
| US | 660.00 | `NLO_noHDO` | 92.018 | 0.0073 | 4390.1 | $3.03\times 10^{-18}$ | $2.43\times 10^{-19}$ | $3.63\times 10^{-2}$ | 0.433 | 366.82 | $-226.82$ |
| US | 660.00 | `NLO_phi6_resum` | 92.502 | 0.0083 | 4408.7 | $4.88\times 10^{-18}$ | $3.51\times 10^{-19}$ | $3.67\times 10^{-2}$ | 0.451 | 337.27 | $-197.27$ |
| US | 660.00 | `NLO_phi6_der_resum` | 92.499 | 0.0083 | 4409.9 | $4.88\times 10^{-18}$ | $3.51\times 10^{-19}$ | $3.67\times 10^{-2}$ | 0.451 | 337.01 | $-197.01$ |
| US | 700.00 | `LO` | 99.458 | 0.0051 | 9332.3 | $3.39\times 10^{-19}$ | $1.91\times 10^{-20}$ | $8.35\times 10^{-2}$ | 0.356 | 140.00 | 0 |
| US | 700.00 | `NLO_*` | no cross | — | — | — | — | — | — | 2-loop blows up | ($|\mathcal{B}_1|>\mathcal{B}_0$) |
| soft | 570.00 | `NLO_phi6_resum` | 39.667 | 1.6084 | 62.1 | $6.88\times 10^{-9}$ | $5.22\times 10^{-10}$ | $2.22\times 10^{-4}$ | 1.563 | 170.24 | $-30.24$ |
| soft | 570.00 | `NLO_phi6_der_resum` | 38.951 | 1.9608 | 52.7 | $1.05\times 10^{-8}$ | $8.73\times 10^{-10}$ | $1.85\times 10^{-4}$ | 1.594 | 169.58 | $-29.58$ |
| soft | 587.22 | `NLO_phi6_der_resum` | 62.454 | 0.0597 | 499.7 | $8.96\times 10^{-14}$ | $8.15\times 10^{-15}$ | $2.81\times 10^{-3}$ | 0.858 | 200.27 | $-60.27$ |
| soft | 590.00 | `NLO_phi6_der_resum` | 64.536 | 0.0501 | 587.9 | $3.95\times 10^{-14}$ | $3.59\times 10^{-15}$ | $3.41\times 10^{-3}$ | 0.821 | 204.49 | $-64.49$ |
| soft | 620.00 | `NLO_phi6_der_resum` | 80.200 | 0.0168 | 1760.2 | $1.96\times 10^{-16}$ | $1.72\times 10^{-17}$ | $1.27\times 10^{-2}$ | 0.593 | 267.70 | $-127.70$ |

Soft and ultrasoft EFT agree to **0.16–0.57 GeV in $T_n$**, **1%–10% in $\alpha$**, and **0.1%–13% in $\beta/H$** across all nucleating benchmarks (full rows in `data/trackA_ladder.csv`). Strict perturbative `NLO_phi6_pert` fails to cross $\mathcal{B} = 140$ from above because $c_{6,\rm SM}^{\rm phys} < 0$ drives thin-wall $\Delta\mathcal{B}_{c_6} \ll -10^3$ right below $T_c$ (e.g. $-16,720$ at $\Lambda = 587.22\,\mathrm{GeV}, T = 74.56\,\mathrm{GeV}$).

### 5.2 Perturbative HDO action breakdown at $T_n(\mathrm{NLO\_noHDO})$ (`data/trackA_pert_at_Tn.csv`)

| $\Lambda$ [GeV] | $T_{\rm ref}$ | $\mathcal{B}_1/\mathcal{B}_0$ | $\Delta\mathcal{B}_{c_6}^{\rm phys}$ | $\Delta\mathcal{B}_{c_6}^{G}(\xi{=}0/1)$ | $\Delta\mathcal{B}_{\rm der}$ | $\Delta\mathcal{B}_{\rm hom,g}^{\rm US}$ | $\Delta\mathcal{B}_{X_0}^{\rm soft}$ | $\Delta\mathcal{B}_{X_0}^{c_6,\rm fin}$ | $c_{6,\rm SM}^{\rm phys}/c_{6,3}^{\rm bar}$ | $\alpha_K\phi_0^2$ | $a_{H^2W^2}\phi_0^2$ | $\frac{15}{4}c_{6,\rm SM}^{\rm phys}\phi_0^4 / m_F^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 570.00 | 39.62 | $-0.194$ | $-369.14$ | $-277.54/-277.73$ | $+1.823$ | $-0.0415$ | $-0.2614$ | $-0.5941$ | $-0.500$ | $+0.0145$ | $-5.18\times 10^{-4}$ | **$-15.14$** |
| 587.22 | 56.34 | $-0.283$ | $-70.29$ | $-52.36/-52.40$ | $+0.443$ | $-0.0110$ | $-0.3554$ | $-0.4096$ | $-0.238$ | $+0.0067$ | $-2.38\times 10^{-4}$ | **$-7.72$** |
| 590.00 | 59.43 | $-0.297$ | $-69.25$ | $-51.53/-51.57$ | $+0.407$ | $-0.0113$ | $-0.4353$ | $-0.4854$ | $-0.212$ | $+0.0060$ | $-2.12\times 10^{-4}$ | **$-6.70$** |
| 620.00 | 78.37 | $-0.417$ | $-72.58$ | $-55.76/-55.79$ | $+0.255$ | $-0.0161$ | $-1.5133$ | $-1.5044$ | $-0.118$ | $+0.0029$ | $-1.04\times 10^{-4}$ | **$-3.05$** |
| 660.00 | 92.02 | $-0.618$ | $-128.72$ | $-105.41/-105.44$ | $+0.230$ | $-0.0392$ | $-7.3605$ | $-6.9640$ | $-0.085$ | $+0.0016$ | $-5.90\times 10^{-5}$ | **$-1.69$** |

Notice that $\Delta\mathcal{B}_{c_6}^G(\xi=0)$ and $\Delta\mathcal{B}_{c_6}^G(\xi=1)$ differ by $<0.1\%$, while the **field-redefinition shift from Green's basis to physical basis is 18%–25%** (`-52.4` vs `-70.3` at $\Lambda = 587.22\,\mathrm{GeV}$).

---

## 6. Non-Derivative-Expanded Modified Gel'fand–Yaglom 1-Loop Determinants

`determinants.py` implements the exact 3D Sturm–Liouville modified GY method of [2610.12284](https://arxiv.org/abs/2610.12284) (Eqs. 3.9–3.15, B.11–B.13, C.14–C.25, D.1–D.16) generalized to EW $\mathrm{SU}(2)_L\times\mathrm{U}(1)_Y$: radial Higgs $h$ ($\ell=0$ and $\ell\ge 2$, negative eigenvalue $\lambda_-$ for $A_{\rm dyn}$, 3 translational Jacobians), $W^\pm+G^\pm$ ($\times 2$) and $Z+G^0$ ($\times 1$) as exact $3\times 3$ coupled $(a, b, \chi)$ systems with exact Frobenius eigenvectors at $r_{\min}$ and exact $\ell_A=\ell-1, \ell_B=\ell+1$ angular splitting ($+\frac{8}{3}M_{1,WX}$ telescoping sum) + transverse $c$ mode $- 2$ ghosts + Goldstone Jacobians, photon transverse modes ($\times 2$, with $a_{H^2AA}$), and soft temporal scalars $W_0^\pm, (W_0^3, B_0)$ with finite-$c_6$ `aH4X02` and `aH2X02D2`. The homogeneous gauge (and $X_0$) cubic term already resummed in $V_{\rm LO}$ is subtracted via $C_{{\rm sub},V}$ ([2610.12284](https://arxiv.org/abs/2610.12284) Eq. 3.10), and the false-vacuum scalar curvature is fixed to $m_{F,S}^2 = V_{\rm LO}''(0)$ so $M(r)-m_{F,S}^2 \to 0$ exponentially in the soft EFT as well as ultrasoft.

**Analytic large-bubble validations (`determinants.py` self-test):**
1. Scalar mass bubble ($R=8, w=1, m_F=1, \Delta m^2=3, \ell_{\max}=60$): $\frac{1}{2}\ln\det = -389.1173$ vs $-\frac{1}{12\pi}\int d^3x\,(m^3-m_F^3) = -389.4102$ (**$0.075\%$**).
2. Kinetic shift ($c_K = 0.02$): $+11.44457$ vs $+\frac{1}{8\pi}\int d^3x\,m^3\delta K = +11.60653$ (**$1.395\%$**).
3. Coupled $3\times 3$ $(a,b,\chi)+c-2\,\mathrm{gh}$ ($R=8, w=2, \phi_{\rm in}=1.5, g=1$): baseline $-331.7652$ vs bulk $-308.9131$ ($7.40\%$, halving from $12.87\%$ at $w=1$ as expected for wall $-2g\phi'$ mixing); $\alpha_F = 0.01$ shift $+12.34164$ vs $+\frac{1}{2\pi}\int\alpha_F\phi^2 m_V^3 = +12.04449$ (**$2.467\%$**); $\alpha_D = 0.01$ shift $-2.38608$ vs $-2.23597$ (**$6.714\%$**).

**Results at $T_{\rm ref}$ (`data/trackA_GY_shifts.csv` for US; `data/trackA_GY_soft_fixed.csv` for fixed-$m_{F,S}^2$ soft):**

| Scale | $\Lambda$ [GeV] | $T_{\rm ref}$ | $-\ln(A_0/T^3)$ | $\Delta(-\ln A)_{\rm der+g}^{\rm GY}$ | $\Delta S_{\rm hom}$ | $S$ | $W$ | $Z$ | $A$ | $X_0$ ($c_6^{\rm fin}$) | $+\,c_{6,\rm SM}^{\rm phys}$ in GY |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| US | 570.00 | 39.64 | $-28.094$ | $+0.8367$ | $-0.0415$ | $+0.1502$ | $-0.0469$ | $+0.7233$ | $+0.00155$ | $0$ | $+24.775$ |
| US | 587.22 | 56.33 | $-20.785$ | $+0.2388$ | $-0.0110$ | $+0.0307$ | $-0.0078$ | $+0.2120$ | $+0.00074$ | $0$ | $+6.515$ |
| US | 620.00 | 78.37 | $-31.159$ | $+0.3808$ | $-0.0162$ | $+0.0521$ | $-0.0257$ | $+0.3521$ | $+0.00034$ | $0$ | $+12.515$ |
| US | 660.00 | 92.02 | $-60.242$ | $+0.9095$ | $-0.0393$ | $+0.0938$ | $-0.0667$ | $+0.8803$ | $+0.00020$ | $0$ | $+27.321$ |
| soft | 587.22 | 56.55 | $-24.161$ | $-0.1025$ | $-0.3795$ | $+0.0345$ | $-0.0097$ | $+0.2303$ | $+0.00074$ | $-0.3615$ ($-0.4228$) | $+6.395$ |
| soft | 620.00 | 78.81 | $-42.535$ | $-1.2790$ | $-1.8545$ | $+0.0766$ | $-0.0374$ | $+0.4934$ | $+0.00033$ | $-1.8143$ ($-1.8259$) | $+14.666$* |

(*Note: soft $\Lambda=620$ `$+c_6$` row is from `trackA_GY_shifts.csv` where the constant $m_{F,S}^2$ offset cancelled in the difference; the fixed-$m_{F,S}^2$ soft row fills the remaining columns above.)

**Propagated full-rate observables ($S_{\rm rate} = \mathcal{B}_{\rm eff} - \ln(A/T^3) = 4\ln(T/H)$, `data/trackA_GY_propagated.csv`, ultrasoft):**
- $\Lambda = 570.00\,\mathrm{GeV}$: `noHDO+GY0` does not nucleate ($\min S = 256.1$); `phi6_der_resum+GY_dg` nucleates at $T_n = 51.165\,\mathrm{GeV}$, $\alpha = 0.1933$, $\beta/H = 263.8$, $\Omega_{\rm sw}^{\rm noUp} = 1.05\times 10^{-11}$, $\Omega_{\rm sw}^{\rm Up} = 6.72\times 10^{-13}$, $f_{\rm sw} = 1.21\times 10^{-3}\,\mathrm{Hz}$.
- $\Lambda = 587.22\,\mathrm{GeV}$: `noHDO+GY0` gives $T_n = 59.517$, $\alpha = 0.0347$, $\beta/H = 657.3$, $\Omega_{\rm sw}^{\rm Up} = 9.81\times 10^{-16}$; `phi6_der_resum+GY_dg` gives $T_n = 65.143$, $\alpha = 0.0467$, $\beta/H = 779.1$, $\Omega_{\rm sw}^{\rm Up} = 1.72\times 10^{-15}$ (and `+GY_c6`: $T_n = 64.599$, $\alpha = 0.0490$, $\beta/H = 713.1$, $\Omega_{\rm sw}^{\rm Up} = 2.34\times 10^{-15}$).
- $\Lambda = 620.00\,\mathrm{GeV}$: `noHDO+GY0` gives $T_n = 79.615$, $\alpha = 0.0129$, $\beta/H = 2922.5$, $\Omega_{\rm sw}^{\rm Up} = 2.97\times 10^{-18}$; `phi6_der_resum+GY_dg` gives $T_n = 81.163$, $\alpha = 0.0155$, $\beta/H = 2770.6$, $\Omega_{\rm sw}^{\rm Up} = 5.78\times 10^{-18}$.

---

## 7. Track B (No High-$T$ Expansion), Apples-to-Apples Decomposition, and Scale Sensitivity

### 7.1 High-$T$ limit verification (`data/trackB_highT_exact.csv`)
Evaluating exact `JB_EXACT`/`JF_EXACT` for $4 W_T + 2 Z_T - 12 t$ at fixed $\phi = 40\,\mathrm{GeV}$ against the $\mathcal{O}(m^4)$ high-$T$ expansion gives strict $\mathcal{O}(m^6/T^2) \propto T^{-4}$ relative convergence:

| $T$ [GeV] | $m_t/(\pi T)$ | $V_{W_T,Z_T,t}^{\rm exact}$ [GeV$^4$] | $V_{W_T,Z_T,t}^{\rm HT,O(m^4)}$ [GeV$^4$] | Rel. err | Ratio vs prev $T$ |
|---:|---:|---:|---:|---:|---:|
| 150 | 0.0567 | $4.934696\times 10^6$ | $4.934718\times 10^6$ | $4.400\times 10^{-6}$ | — |
| 300 | 0.0283 | $2.001287\times 10^7$ | $2.001287\times 10^7$ | $2.715\times 10^{-7}$ | $16.20$ ($2^4$) |
| 600 | 0.0142 | $8.048487\times 10^7$ | $8.048487\times 10^7$ | $1.698\times 10^{-8}$ | $15.99$ ($2^4$) |
| 1200 | 0.0071 | $3.226528\times 10^8$ | $3.226528\times 10^8$ | $1.481\times 10^{-9}$ | $11.47$ (quad floor) |

### 7.2 Unexpanded Track B & apples-to-apples 1-loop decomposition (`data/trackB_unexpanded.csv`, `data/trackB_vs_1L_highT.csv`)

We compare three unexpanded 4D schemes — strict [2607.21252](https://arxiv.org/abs/2607.21252) `2pi_nlo` ($W_T, Z_T, W_L, Z_L, A_L, t$), `2pi_nlo_plus_hG` (adding resummed $h, 3G$ with $c_6 T^2\phi^2$ thermal mass and subtracting the 2-loop $0.25 c_6 T^4\phi^2$ piece to stay strictly 1-loop), and `daisy_ae` (Arnold–Espinosa daisy) — against identical-coupling 1-loop high-$T$ potentials (`1L_highT_noC6`, `1L_highT_withC6`):

| $\Lambda$ [GeV] | Model | $T_n$ [GeV] | $\alpha$ | $\beta/H$ | $\Omega_{\rm sw}^{\rm noUp} h^2$ | $\Omega_{\rm sw}^{\rm Up} h^2$ | $f_{\rm sw}$ [Hz] | $m_t/(\pi T_n)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 587.22 | `1L_highT_withC6` | 45.191 | 0.2092 | 234.7 | $1.52\times 10^{-11}$ | $1.02\times 10^{-12}$ | $9.54\times 10^{-4}$ | 1.094 |
| 587.22 | `daisy_ae` | 45.508 | 0.1454 | 263.3 | $4.08\times 10^{-12}$ | $3.24\times 10^{-13}$ | $1.08\times 10^{-3}$ | 1.054 |
| 587.22 | `2pi_nlo` | 42.578 | 0.2022 | 228.6 | $1.39\times 10^{-11}$ | $9.87\times 10^{-13}$ | $8.76\times 10^{-4}$ | 1.124 |
| 590.00 | `1L_highT_withC6` | 48.469 | 0.1433 | 270.8 | $3.78\times 10^{-12}$ | $2.96\times 10^{-13}$ | $1.18\times 10^{-3}$ | 1.014 |
| 590.00 | `2pi_nlo_plus_hG` | 48.323 | 0.1132 | 395.4 | $1.14\times 10^{-12}$ | $7.67\times 10^{-14}$ | $1.72\times 10^{-3}$ | 0.990 |
| 590.00 | `daisy_ae` | 49.022 | 0.1078 | 320.5 | $1.19\times 10^{-12}$ | $1.00\times 10^{-13}$ | $1.41\times 10^{-3}$ | 0.982 |
| 590.00 | `2pi_nlo` | 46.190 | 0.1444 | 299.2 | $3.50\times 10^{-12}$ | $2.50\times 10^{-13}$ | $1.24\times 10^{-3}$ | 1.042 |
| 620.00 | `1L_highT_noC6` | 68.215 | 0.0227 | 1315.5 | $8.47\times 10^{-16}$ | $7.41\times 10^{-17}$ | $8.07\times 10^{-3}$ | 0.645 |
| 620.00 | `1L_highT_withC6` | 69.279 | 0.0283 | 1079.7 | $2.45\times 10^{-15}$ | $2.11\times 10^{-16}$ | $6.73\times 10^{-3}$ | 0.672 |
| 620.00 | `2pi_nlo_plus_hG` | 69.419 | 0.0274 | 1187.6 | $1.96\times 10^{-15}$ | $1.59\times 10^{-16}$ | $7.42\times 10^{-3}$ | 0.669 |
| 620.00 | `daisy_ae` | 70.400 | 0.0266 | 1187.7 | $1.75\times 10^{-15}$ | $1.46\times 10^{-16}$ | $7.52\times 10^{-3}$ | 0.668 |
| 660.00 | `1L_highT_noC6` | 83.773 | 0.0110 | 3596.0 | $1.84\times 10^{-17}$ | $1.23\times 10^{-18}$ | $2.71\times 10^{-2}$ | 0.490 |
| 660.00 | `1L_highT_withC6` | 84.193 | 0.0125 | 3299.9 | $3.35\times 10^{-17}$ | $2.16\times 10^{-18}$ | $2.50\times 10^{-2}$ | 0.508 |
| 660.00 | `2pi_nlo_plus_hG` | 84.196 | 0.0126 | 3278.6 | $3.44\times 10^{-17}$ | $2.22\times 10^{-18}$ | $2.48\times 10^{-2}$ | 0.509 |
| 660.00 | `daisy_ae` | 85.469 | 0.0124 | 3075.2 | $3.48\times 10^{-17}$ | $2.41\times 10^{-18}$ | $2.36\times 10^{-2}$ | 0.513 |
| 700.00 | `1L_highT_withC6` | 94.181 | 0.0074 | 7244.0 | $1.88\times 10^{-18}$ | $9.52\times 10^{-20}$ | $6.14\times 10^{-2}$ | 0.408 |
| 700.00 | `2pi_nlo_plus_hG` | 94.038 | 0.0075 | 7262.7 | $2.00\times 10^{-18}$ | $9.96\times 10^{-20}$ | $6.14\times 10^{-2}$ | 0.409 |
| 700.00 | `daisy_ae` | 95.534 | 0.0075 | 6442.0 | $2.32\times 10^{-18}$ | $1.28\times 10^{-19}$ | $5.54\times 10^{-2}$ | 0.418 |

(Note: at $\Lambda=587.22$, `2pi_nlo_plus_hG` hit `fd_failed` at $T_n = 44.76\,\mathrm{GeV}$, matching `1L_highT_withC6`'s $45.19\,\mathrm{GeV}$ and `daisy_ae`'s $45.51\,\mathrm{GeV}$. At $\Lambda = 570\,\mathrm{GeV}$, `daisy_ae` had no nucleation below 140 [$\min\mathcal{B} = 260.9$ at $T=28.6\,\mathrm{GeV}$].)

### 7.3 Scale & 4D-pole sensitivity (`data/scale_sensitivity.csv`)
Varying matching scale $\bar\mu: T \to \pi T$ shifts `NLO_phi6_resum` mildly: $T_n = 62.32 \to 60.22\,\mathrm{GeV}$ ($\Lambda=587.22$), $79.83 \to 78.91$ ($620$), $92.50 \to 91.91$ ($660$, $<2\%$ in $\alpha$). Switching from 1-loop $\overline{\mathrm{MS}}$ inputs to pure tree-level 4D couplings (`use_1loop_pole=False`, [2601.05793](https://arxiv.org/abs/2601.05793) Eqs. A.3–A.6) shifts $T_n$ dramatically: $78.36 \to 65.00\,\mathrm{GeV}$ ($\alpha: 0.0141 \to 0.0223$) at $\Lambda=620$, and $92.02 \to 82.79\,\mathrm{GeV}$ ($\alpha: 0.0073 \to 0.0099$) at $\Lambda=660$ — comparable to the 1-loop-vs-2-loop matching gap. *(Bracket note: two entries in `scale_sensitivity.csv` hit the coarse `n_scan=36` bracket guard — `587.22, mu=1.0, p6` reports `no_nucleation_below_140`, whereas `trackA_ladder.csv` resolves `T_n = 62.318 GeV`; likewise `620.0, mu=3.1416, noHDO` misses the narrow upper crossing and is reported as `no_nucleation_below_140`. The `587.22` value above is taken from `trackA_ladder.csv`.)*

---

## 8. Convergence Tables (Running One Size Beyond Production)

**Bounce ODE tolerance & $r_{\max}$ (`data/conv_bounce.csv`, $\Lambda=620, T=78.37\,\mathrm{GeV}$, ultrasoft):**

| Level | `rtol` | `atol` | `r_max` | $\mathcal{B}_0$ | $\mathcal{B}_1$ | $\Delta\mathcal{B}_{c_6}$ | $\Delta\mathcal{B}_{\rm der}$ | Virial |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse | $10^{-6}$ | $10^{-8}$ | 50 | 240.5158 | $-100.6652$ | $-72.7148$ | $+0.25570$ | $2.84\times 10^{-4}$ |
| med | $10^{-8}$ | $10^{-10}$ | 80 | 240.5415 | $-100.4260$ | $-72.7038$ | $+0.25570$ | $4.99\times 10^{-4}$ |
| **prod** | **$10^{-9}$** | **$10^{-11}$** | **100** | **240.5518** | **$-100.4283$** | **$-72.7055$** | **$+0.25568$** | $6.41\times 10^{-4}$ |
| fine (+1) | $10^{-11}$ | $10^{-13}$ | 150 | 240.8024 | $-100.4428$ | $-72.7206$ | $+0.25589$ | $1.50\times 10^{-3}$ |

(Residual $0.10\%$ shift in $\mathcal{B}_0$ from `r_max=100→150` comes from the fixed `u_end = 1e-6` tail-matching threshold; $\Delta\mathcal{B}_{c_6}$ and $\Delta\mathcal{B}_{\rm der}$ converge to $<0.08\%$.)

**Finite-difference $\Delta T$ for $\beta/H$ and $\alpha$ (`data/conv_dT.csv`, $\Lambda=620, T_n=78.37\,\mathrm{GeV}$):**

| $\Delta T$ [GeV] | $\beta/H$ | $\alpha$ |
|---:|---:|---:|
| 0.200 | 1978.11 | 0.014101 |
| 0.100 | 1976.74 | 0.014101 |
| **0.050 (prod)** | **1976.80** | **0.014101** |
| 0.025 | 1977.51 | 0.014101 |

**Modified Gel'fand–Yaglom $\ell_{\max}$, `rtol`, $r_{\max}$, $r_{\min}$ (`data/conv_gy_fixed.csv`, soft $\Lambda=620, T=78.81\,\mathrm{GeV}$):**

| Level | $\ell_{\max}$ | `rtol` | $r_{\max}/r_{\rm end}$ | $r_{\min}\cdot m_F$ | $-\ln(A_0/T^3)$ | $\Delta(-\ln A)_{\rm der+g}^{\rm GY}$ | Last partial-wave `(S, W, Z, X0)` |
|---|---:|---:|---:|---:|---:|---:|---|
| `l25` | 25 | $10^{-5}$ | 1.15 | $2\times 10^{-3}$ | $-43.1479$ | $-1.280661$ | `(4.1e-4, 5.3e-2, 6.6e-2, 1.0e-1)` |
| **`l40 (prod)`** | **40** | **$10^{-6}$** | **1.20** | **$1\times 10^{-3}$** | **$-42.5353$** | **$-1.279043$** | **`(8.1e-5, 8.7e-3, 8.7e-3, 1.5e-2)`** |
| **`l65 (+1)`** | **65** | **$10^{-7}$** | **1.40** | **$5\times 10^{-4}$** | **$-42.7164$** | **$-1.280217$** | **`(2.9e-5, -2.9e-3, -5.2e-3, 2.9e-4)`** |

From `l40 (prod)` to `l65 (+1)`, $-\ln(A_0/T^3)$ converges to **$0.42\%$** and $\Delta(-\ln A)_{\rm der+g}^{\rm GY}$ converges to **$0.092\%$** (`0.0012` absolute).

---

## 9. Scope, Open Higher Orders, and Weakest Step

- **Not computed (left open):** (1) **2-loop 3D HDO insertions** into $V_{\rm eff}$ (in particular 2-loop $c_{6,\rm SM}^{\rm phys}$, $a_{H^4 X_0^2}^{c_6}$, and $a_1, a_3$ loops); (2) **3-loop mass and 2-loop quartic matching** (including 4-fermion SMEFT operators, cf. [2507.16905](https://arxiv.org/abs/2507.16905)), needed for full field-redefinition closure; (3) **2-loop matching in Track B** (so Track B isolates the pure high-$T$ $J_B, J_F$ expansion error at 1-loop rather than replacing the full 2-loop 3D EFT); (4) **non-perturbative 3D lattice check** (critical near $\Lambda = 700\,\mathrm{GeV}$ where $|\mathcal{B}_1| > \mathcal{B}_0$ and at $\Lambda = 570\,\mathrm{GeV}$ where $m_t/(\pi T_n) \approx 1.6$); (5) **wall-velocity & hydro/turbulence modeling** ($v_w = 1.0$ sound-wave template is held fixed); (6) the exact **$\mathrm{SU}(2)\times\mathrm{U}(1)/\mathrm{U}(1)_{\rm em}$ group-volume factor $\ln(2\pi^2)$** shifts $-\ln(A/T^3)$ by a dim-6-independent constant $-2.98$ (omitted in `determinants.py`, zero effect on any dim-6 shift); (7) the `a1_phys` cross-term $+a_1^{\rm phys}(g_Z/2)\phi\phi' G^0 Z_r$ in $\mathcal{O}_{b\chi}$ of the $Z$ sector is omitted (subleading $\mathcal{O}(a_1\phi^2 \sim 1\%)$ of $-2 g_{\rm eff}\phi'$).
- **Weakest step:** In `trackA_GY_propagated.csv`, $\Delta(-\ln A)^{\rm GY}$ is evaluated at $T_{\rm ref}$ and propagated as a constant shift into $S_{\rm rate}(T)$ rather than recomputed at every `brentq` iteration (and for `phi6_der_resum+GY_dg`, on the LO bounce rather than the resummed bounce, differing at $\mathcal{O}(c_6^2)$). Furthermore, the $\Lambda = 570\,\mathrm{GeV}$ 3D EFT results sit deep in the non-perturbative top-mass regime ($m_t/(\pi T_n) = 1.58$–$1.61$), where both the truncated sextic term ($c_{6,\rm SM}^{\rm phys}/c_{6,3}^{\rm bar} = -0.50$) and the naive GY insertion of $c_{6,\rm SM}^{\rm phys}$ ($\frac{15}{4}c_{6,\rm SM}^{\rm phys}\phi_0^4/m_F^2 = -15.1$) break down; reliable GW forecasts at $\Lambda \lesssim 580\,\mathrm{GeV}$ require a **2-loop unexpanded** resummation (extending [2607.21252](https://arxiv.org/abs/2607.21252) to non-Abelian $\mathrm{SU}(2)_L\times\mathrm{U}(1)_Y$ with top quarks). Note also `data/trackB_highT_check.csv` reflects spline-knot error at $x\to 0$; `data/trackB_highT_exact.csv` supersedes it with exact quadrature (retained because `run_trackB_fast.py` writes it). *(Also note `determinants.py` previously contained an unused placeholder `_coupled_abchi_log_ratio`; removed cleanly before sealing.)*

---

## 10. Reproduction Commands

All runs respect `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` and $< 2\,\mathrm{GB}$ RAM on 1 CPU core (using offline ancillary files in `submission/PC-004947/anc/`):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-004947
PY=<path>
$PY submission/PC-004947/matching.py                # ~4 s: 20/20 symbolic checks & sample WCs
$PY submission/PC-004947/potentials_and_bounce.py   # ~5 s: Nielsen identity, mu3, J_B/J_F checks
$PY submission/PC-004947/determinants.py            # ~103 s: large-bubble Tests 1-3 (scalar, dK, 3x3)
$PY submission/PC-004947/run_extra.py               # Track A ladder, HDO breakdown, GY, scale, conv
$PY submission/PC-004947/run_trackB_fast.py         # Track B 3-scheme unexpanded 4D scan
$PY submission/PC-004947/run_trackB_decomp.py       # Exact 1/T^4 check & 1-loop high-T decomposition
```

---

## 11. References (all opened directly)

- [arXiv:2512.05565](https://arxiv.org/abs/2512.05565) — J. Liu, R. Qin, L. Bian, *Gauge-Invariant Bubble Nucleation and Gravitational Waves from First-Order Electroweak Phase Transitions* (v2, Aug 2026; PRD 114, L031703).
- [arXiv:2601.05793](https://arxiv.org/abs/2601.05793) — J. Liu, R. Qin, L. Bian, *Towards Accurate Gravitational Wave Predictions: Gauge-Invariant Nucleation in the Electroweak Phase Transition* (v2, Aug 2026).
- [arXiv:2503.20016](https://arxiv.org/abs/2503.20016) — M. Chala, G. Guedes, *The High-Temperature Limit of the SM(EFT)* (v2, Apr 2026; ancillary `matching_bos_good.txt`, `matching_fer_good.txt`).
- [arXiv:2605.15176](https://arxiv.org/abs/2605.15176) — F. Bernardo, R. G. Reinle, P. Schicho, *Matching higher-dimensional operators at finite temperature for general models* (v2, Dec 2026; ancillary `SM_HDO.txt`).
- [arXiv:2503.18904](https://arxiv.org/abs/2503.18904) — F. Bernardo, P. Klose, P. Schicho, T. V. I. Tenkanen, *Higher-dimensional operators at finite-temperature affect gravitational-wave predictions* (v2, May 2026).
- [arXiv:2507.16905](https://arxiv.org/abs/2507.16905) — M. Chala, M. C. Fiore, L. Gil, *Hot news on the phase structure of the SMEFT* (v2, Jul 2026).
- [arXiv:2607.21252](https://arxiv.org/abs/2607.21252) — P. Klose, *Thermal Resummation for Very Strong First-order Phase Transitions* (Jul 2026).
- [arXiv:2610.12284](https://arxiv.org/abs/2610.12284) — F. Bernardo, M. Kierkla, N. Leister, P. Schicho, P. Schwaller, *Bubble nucleation with thermal higher-dimensional operators* (Oct 2026).
- [arXiv:2611.20938](https://arxiv.org/abs/2611.20938) — L. Gil, J. López Miras, *A consistent (3D) EFT expansion of the bubble nucleation rate. Part I: scalar theories* (Nov 2026).
- [arXiv:2612.37732](https://arxiv.org/abs/2612.37732) — F. Bernardo, A. Ianniccari, A. J. Iovino, P. Schicho, *On the naturalness of gravitational waves from strong first-order phase transitions* (Dec 2026).
- [arXiv:2406.02667](https://arxiv.org/abs/2406.02667) — M. Chala, J. C. Criado, L. Gil, J. López Miras, *Higher-order corrections to phase-transition parameters in dimensional reduction* (v2, Oct 2024).
- [arXiv:2009.10080](https://arxiv.org/abs/2009.10080) — D. Croon, O. Gould, P. Schicho, T. V. I. Tenkanen, G. White, *Theoretical uncertainties for cosmological first-order phase transitions* (v2, Apr 2021; abstract opened).
- [arXiv:1910.13125](https://arxiv.org/abs/1910.13125) — C. Caprini et al., *Detecting gravitational waves from cosmological phase transitions with LISA: an update* (abstract opened).
- [arXiv:1004.4187](https://arxiv.org/abs/1004.4187) — J. R. Espinosa, T. Konstandin, J. M. No, G. Servant, *Energy Budget of Cosmological First-order Phase Transitions* (abstract opened).
- [hep-ph/9508379](https://arxiv.org/abs/hep-ph/9508379) — K. Kajantie, M. Laine, K. Rummukainen, M. Shaposhnikov, *Generic Rules for High Temperature Dimensional Reduction and Their Application to the Standard Model* (abstract opened).
- [arXiv:1307.3536](https://arxiv.org/abs/1307.3536) — D. Buttazzo et al., *Investigating the near-criticality of the Higgs boson* (abstract opened).
