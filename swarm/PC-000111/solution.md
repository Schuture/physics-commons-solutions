# PC-000111: Joint Early- and Late-Universe Viability and Exclusion Theorems for Canonical Plateau and Hilltop Quintessential Inflation

## 1. Executive Summary and Main Claims

We resolve the joint observational viability of the four flagship canonical minimally-coupled single-field quintessential-inflation (QI) potential families introduced by Mishra & Sahni (*Eur. Phys. J. C* 85, 48, 2025; `arXiv:2402.04316`)—together with benchmark validations on $\alpha$-attractor Exp-model-II (`arXiv:2605.00735`) and Peebles–Vilenkin (`astro-ph/9810509`)—against **2025–2026 cosmological bounds**: ACT DR6 (`arXiv:2503.14452`, `2503.14454`), Planck 2018 + BICEP/Keck BK18, BBN/CMB limits on primordial gravitational waves ($\Delta N_{\rm eff}^{\rm GW} < 0.1374$ exact one-sided truncated-Gaussian 95% CL from P-ACT-LB-D-He $N_{\rm eff} = 2.89 \pm 0.11$ in `arXiv:2503.14454` Eq. 44 relative to $N_{\rm eff}^{\rm SM} = 3.044$; conservative $\Delta N_{\rm eff}^{\rm GW} < 0.17$; Planck+BBN $<0.29$), and **DESI DR2 BAO + compressed Planck CMB** (`arXiv:2503.14738`, Table 4 and Appendix A Eqs. 35–36). Note on $n_s$: P-ACT-LB yields $n_s = 0.9743 \pm 0.0034$ (`arXiv:2503.14452` Table 5, quoted verbatim in `arXiv:2511.19898`, and rounded to $0.974 \pm 0.003$ in the `2503.14452` summary text).

All calculations solve the exact inflationary background and Mukhanov–Sasaki perturbation equations, couple the pivot e-folding number $N_*$ self-consistently to the post-inflationary reheating temperature $T_{\rm reh} \ge T_{\rm BBN} = 5.13\,\mathrm{MeV}$ (`arXiv:2612.37631`) with Standard Model $g_*(T)$ evolution and stiff-era primordial GW production (using a single consistent two-fluid stiff–radiation equality convention $\rho_\phi(a_{\rm eq}) = \rho_{\rm rad}(a_{\rm eq}) = \frac{\pi^2}{30}g_* T_{\rm reh}^4$), and evolve the exact late-time Klein–Gordon + Friedmann ODEs to $z=0$.

Our **four main findings** (all within canonical minimally-coupled single-field GR, $S = \int d^4x\sqrt{-g}[\frac{M_{\rm Pl}^2}{2}R - \frac{1}{2}(\partial\phi)^2 - V(\phi)]$, with no non-minimal couplings or Horndeski braiding):

1. **Theorem 1 (Quasi-Kination Box-Oscillation EOS of Exponential Plateau QI):** Contrary to the monomial perturbative oscillation assumption $w_{\rm reh} = (n-1)/(n+1)$ in Mishra & Sahni (`2402.04316`, Sec. 6.1), the Exponential Plateau potential $V_{\rm pl}^{\rm exp}(\phi) = V_{\rm inf}\exp[-c N^{2n}/(N^{2n}+\phi^{2n})]$ ($c = \ln(V_{\rm inf}/\rho_{\rm DE})\approx 254$) has an exponentially flat floor ($V \sim 10^{-120}M_{\rm Pl}^4$) with steep walls of log-slope $\alpha(\Phi) \equiv \Phi V'(\Phi)/V(\Phi) = 2nc X^{2n}/(1+X^{2n})^2 \gg 1$ ($X \equiv \Phi/N$) and wall curvature ratio $\beta(\Phi)/\alpha(\Phi) \equiv \Phi \alpha'(\Phi)/\alpha(\Phi) - 1 = 2n\frac{1-X^{2n}}{1+X^{2n}} - 1$. Exact asymptotic virial expansion to $\mathcal{O}(\alpha^{-2})$ yields
   $$\langle w \rangle(\Phi) = 1 - \frac{4}{\alpha(\Phi)} + \frac{8\ln 2 + c_{\rm curv}\,\beta(\Phi)/\alpha(\Phi)}{\alpha(\Phi)^2} + \mathcal{O}(\alpha^{-3}), \qquad c_{\rm curv} = -\int_0^1 \ln^2(1-t^2)\left(1 + t^{-2}\right)dt = -2.454823,$$
   matching exact virial quadrature to $3.6\times 10^{-4}$ ($n=1, \rho/V_{\rm inf}=10^{-12}$) down to $8.1\times 10^{-7}$ ($n=4, 10^{-48}$)—a $6\times\text{--}24\times$ improvement over the flat-wall $\mathcal{O}(\alpha^{-2})$ truncation—and verified to $\le 1.7\%$ by direct non-canceling cosmic-time Klein–Gordon ODEs. Even for $n=1$ (where the monomial limit gives $w=0$), $\langle w\rangle \in [0.85, 0.992]$ across 80 orders of magnitude in energy density, producing an **ultra-stiff quasi-kination phase** that simultaneously amplifies high-frequency primordial GWs (imposing a new BBN/CMB lower bound on $T_{\rm reh}$) and raises $N_*$ into the ACT DR6 window.
2. **Theorem 2 (Universal Stiff-EOS $N_*$ Ceiling):** For *any* canonical single-field model with post-inflationary stiff EOS $w \in (1/3, 1]$, the dependences on both $H_{\rm end}$ and $T_{\rm reh}$ cancel **identically** between the horizon-matching equation $N_*(H_*, H_{\rm end}, T_{\rm reh}, w)$ and $\frac{1}{4}\ln(\Delta N_{\rm eff}^{\rm GW})$ (verified numerically to $|N_*^{\max}(H_{\rm end}=10^{-5}) - N_*^{\max}(10^{-10})| \le 1.7\times 10^{-10}$ and $|N_*^{\max}(H_*/H_{\rm end}=10) - N_*^{\max}(1) - \ln 10| \le 1.8\times 10^{-8}$), giving the exact scale-independent upper bound
   $$N_* \le N_*^{\rm univ}(w, \Delta N_{\rm eff}^{\rm GW}) + \ln\!\left(\frac{H_*}{H_{\rm end}}\right),$$
   with $N_*^{\rm univ}(1, 0.1374) = 61.7483$, $N_*^{\rm univ}(1, 0.17) = 61.8016$, and $N_*^{\rm univ}(1, 0.29) = 61.9351$ (for $g_* = 106.75$, using the exact smooth two-fluid stiff-to-RD Bogoliubov transfer factor $C(w) = A(w) 2^{\alpha_w/2}$, giving $C(1) = 4\sqrt{2}/\pi = 1.80063$, independently confirmed by direct tensor-mode ODE integration to $0.7\%$).
3. **Constructive Early-Universe Viability Without Modified Gravity (Plateau Branch):** Unlike canonical quintessential $\alpha$-attractors (bounded by $n_s \le 0.96805$, confirming `arXiv:2605.00735`) and Peebles–Vilenkin ($r = 0.2490 \gg 0.038$), canonical minimally-coupled **Plateau QI** resolves the 2025–2026 ACT DR6 + BK18 + $\Delta N_{\rm eff}^{\rm GW}$ squeeze within $1\sigma$ **without Horndeski braiding or non-minimal couplings**:
   - **KKLT Plateau ($n=1$, $w_{\rm reh}=0$):** $n_s^{\max} = 0.97246$ ($0.54\sigma$ from P-ACT-LB $0.9743\pm 0.0034$), $1\sigma$ viable island $N \in [10^{-3}, 2.34]\,M_{\rm Pl}$, $T_{\rm reh} \in [2.71\times 10^{11}, 10^{15}]\,\mathrm{GeV}$, $r \le 0.038$, negligible $\Delta N_{\rm eff}^{\rm GW} \sim 10^{-11}$. ($n=2,3,4$ lie at $1.09\text{--}1.40\sigma$, $2\sigma$ viable.)
   - **Exponential Plateau ($n=1,2,3,4$, quasi-kination $\bar{w} \in [0.859, 0.975]$):** All four exponents achieve **$1\sigma$ joint viability** under P-ACT-LB-BK18 + $\Delta N_{\rm eff}^{\rm GW} < 0.1374$ precisely because of Theorem 1's quasi-kination $N_*$ boost: $n=1$ hits $n_s^{\max} = 0.97568$ ($0.00\sigma$, $N \in [10^{-3}, 0.767]\,M_{\rm Pl}$, $T_{\rm reh} \in [10.1, 10^{15}]\,\mathrm{GeV}$), $n=2$ reaches $0.97302$ ($0.38\sigma$, $N \in [10^{-3}, 3.66]\,M_{\rm Pl}$, $T_{\rm reh} \in [5.13\times 10^{-3}, 9.57\times 10^{11}]\,\mathrm{GeV}$), $n=3$ reaches $0.97173$ ($0.75\sigma$, $N \in [10^{-3}, 5.41]\,M_{\rm Pl}$, $T_{\rm reh} \in [0.121, 2.59\times 10^8]\,\mathrm{GeV}$), and $n=4$ reaches $0.97096$ ($0.98\sigma$, $N \in [1.13, 5.41]\,M_{\rm Pl}$, $T_{\rm reh} \in [4.67\times 10^5, 1.65\times 10^6]\,\mathrm{GeV}$).
4. **Sharp Exclusion of Both Inverse Hilltop Families & Late-Time DESI DR2 Dichotomy:**
   - **Exponential Hilltop QI ($n=1,2,3,4$):** Excluded across *all* $N > 0$ and $T_{\rm reh} \ge T_{\rm BBN}$ by P-ACT-LB-BK18 + $\Delta N_{\rm eff}^{\rm GW} < 0.17$ at **$22.85\sigma$ ($n=1$), $5.26\sigma$ ($n=2$), $3.73\sigma$ ($n=3$), and $3.15\sigma$ ($n=4$)** ($n_s \le 0.96359$). Even under Planck 2018 alone (where $n=3,4$ survive CMB $n_s$), exact late-time ODE integration from $z=10^6$ to $z=0$ shows that canonical thawing on the exponential tail satisfies $w_\phi(z) \ge -1$ monotonically and **never improves on $\Lambda$CDM** in DESI DR2 + compressed CMB ($\Delta\chi^2 \ge 0.000$ vs $\Lambda$CDM, compared to $\Delta\chi^2 = -8.024$ for $w_0w_a$CDM), while large $N \gtrsim 20\,M_{\rm Pl}$ with $T_{\rm reh} \gtrsim 10^9\,\mathrm{GeV}$ suffers severe thawing degradation ($\Delta\chi^2 = +11$ to $+2518$) or early-DE CMB catastrophe ($\Omega_\phi(z_{\rm CMB}) = 0.09\text{--}0.81$).
   - **KKLT Hilltop QI ($n=1,2,3,4$):** Suffers a **triple unconditional no-go** even under **Planck 2018 alone**: (i) Slow-roll exit requires $M < M_{\max}(n) = (2n-1)^{(2n-1)/(2n)}/\sqrt{2}$ ($0.707, 1.612, 2.711, 3.854\,M_{\rm Pl}$), completely eliminating slow-roll inflation for $n=1$ ($|\eta_V(0)| = 2/M^2 > 4$); (ii) Across all $M < M_{\max}(n)$, P-ACT-LB-BK18 + GW excludes $n=2,3,4$ at **$6.85\sigma$, $4.44\sigma$, and $3.63\sigma$** ($n_s \le 0.96196$); (iii) Across all natural scales $M \gg M_{\rm crit}(n)$, the required dark-energy wing scale $N_{\rm req} = M(V_{\rm inf}/\rho_{\rm DE})^{1/(2n)} \sim 10^{13}\text{--}10^{26}\,M_{\rm Pl}$ exceeds the canonical kination freeze-out excursion $\phi_f \approx 20\text{--}45\,M_{\rm Pl}$ by $11\text{--}24$ orders of magnitude, trapping the field on the inverse-power tail $V \propto \phi^{-2n}$ where $V(\phi_f)/\rho_{\rm DE} \sim 10^{92}\text{--}10^{98}$ and the matter-dominated Ratra–Peebles tracker EOS is $w_{\rm track} = -1/(n+1) \ge -1/3$ for all $n \ge 2$ (**no cosmic acceleration**). Exact continuous root-finding (`brentq`) of $\phi_f(M, T_{\rm BBN}) = N_{\rm req}(M)$ yields:
     - **$n=2$:** No valid inflationary point exists before $V_{\rm inf}^{1/4}$ drops below $T_{\rm BBN}$ (at the lowest valid $M = 5.31\times 10^{-11}\,M_{\rm Pl}$, $N_{\rm req}/\phi_f = 7.06\times 10^4 \gg 1$);
     - **$n=3$:** Exact boundary $M_{\rm crit}(3) = 1.220\times 10^{-11}\,M_{\rm Pl}$ ($\phi_f = N_{\rm req} = 36.37\,M_{\rm Pl}$, $V_{\rm inf}^{1/4} = 1.17\times 10^7\,\mathrm{GeV}$), capping $N_* \le 42.31$ and $n_s \le 0.94000$ (**excluded at $5.93\sigma$ by Planck 2018 alone and $10.09\sigma$ by P-ACT-LB**);
     - **$n=4$:** Exact boundary $M_{\rm crit}(4) = 1.457\times 10^{-9}\,M_{\rm Pl}$ ($\phi_f = N_{\rm req} = 44.89\,M_{\rm Pl}$, $V_{\rm inf}^{1/4} = 2.15\times 10^9\,\mathrm{GeV}$), capping $N_* \le 49.26$ and $n_s \le 0.95205$ (**excluded at $3.06\sigma$ by Planck 2018 alone and $6.54\sigma$ by P-ACT-LB**).
   - **Late-Time DESI DR2 Status:** All early-universe viable canonical Plateau QI models rest on the exact $w_\phi \equiv -1$ late-time floor ($\chi^2 = 15.315$ on DESI DR2 + compressed CMB, matching $\Lambda$CDM, i.e., $\Delta\chi^2 = +8.024$ worse than phantom-crossing $w_0w_a$CDM). Thus, canonical single-field QI completely resolves the early-universe ACT DR6 + BK18 + GW tension via its Plateau branch, but remains strictly bounded by $w_\phi \ge -1$ at late times.

---

## 2. Potentials, Exact Equations, and Analytical Proofs

We work in natural units $M_{\rm Pl} = (8\pi G)^{-1/2} = 1$ ($M_{\rm Pl} = 2.43536\times 10^{18}\,\mathrm{GeV}$), with pivot scale $k_* = 0.05\,\mathrm{Mpc}^{-1}$, $A_s = 2.100\times 10^{-9}$, $T_0 = 2.7255\,\mathrm{K}$, $g_{*s,0} = 3.931$, and fiducial $\rho_{\rm DE} = 3 H_0^2 \Omega_{\rm DE} = 7.533\times 10^{-121}\,M_{\rm Pl}^4$ ($H_0 = 68.39\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_{\rm DE} = 0.6997$).

### 2.1 Published Potential Families Tested
From Mishra & Sahni (`arXiv:2402.04316`, EPJC 85, 48, 2025), noting that by their Appendix B the two exponential parameterizations $V_0 e^{\pm M^{2n}/(N^{2n}+\phi^{2n})}$ and $V_0 e^{\mp (\lambda\phi)^{2n}/(N^{2n}+\phi^{2n})}$ are algebraically identical upon identifying $c \equiv \lambda^{2n} = (M/N)^{2n} = \ln(V_{\rm inf}/\rho_{\rm DE})$:
1. **KKLT Plateau QI (Eq. 3):** $V_{\rm pl}^{\rm KKLT}(\phi) = V_0 \frac{M^{2n}+\phi^{2n}}{N^{2n}+\phi^{2n}}$ ($n \in \{1,2,3,4\}$, $(M/N)^{2n} = \rho_{\rm DE}/V_0$). Inflation occurs at $\phi \gg N$, followed by coherent monomial oscillations $V \simeq V_0(\phi/N)^{2n} + \rho_{\rm DE}$ with average EOS $w_{\rm reh} = (n-1)/(n+1) \in \{0, 1/3, 1/2, 3/5\}$, settling at $\phi=0$ ($w_\phi \equiv -1$).
2. **KKLT Hilltop QI (Eq. 10, exact inverse of 1):** $V_{\rm hill}^{\rm KKLT}(\phi) = V_0 \frac{N^{2n}+\phi^{2n}}{M^{2n}+\phi^{2n}}$ ($V_{\rm inf} = V_0(N/M)^{2n}$). Inflation occurs near $\phi = 0$, followed by kination ($w_{\rm kin}=1$) toward $\phi\to\infty$.
3. **Exponential Plateau QI (Eqs. 27, 84):** $V_{\rm pl}^{\rm exp}(\phi) = V_{\rm inf}\exp\!\left[-\frac{c N^{2n}}{N^{2n}+\phi^{2n}}\right] = \rho_{\rm DE}\exp\!\left[+\frac{c \phi^{2n}}{N^{2n}+\phi^{2n}}\right]$, with $c = \ln(V_{\rm inf}/\rho_{\rm DE}) \approx 245\text{--}258$ iterated self-consistently at each $(n, N)$.
4. **Exponential Hilltop QI (Eqs. 21, 25, 83, exact inverse of 3):** $V_{\rm hill}^{\rm exp}(\phi) = \rho_{\rm DE}\exp\!\left[+\frac{c N^{2n}}{N^{2n}+\phi^{2n}}\right] = V_{\rm inf}\exp\!\left[-\frac{c \phi^{2n}}{N^{2n}+\phi^{2n}}\right]$, followed by kination ($w_{\rm kin}=1$) toward $\phi\to\infty$.
5. **Benchmarks:** $\alpha$-attractor Exp-model-II $V(\varphi) = M^2 e^{\gamma(\tanh(\varphi/\sqrt{6\alpha})-1)} + V_0$ (`arXiv:2605.00735`, $\gamma = 126.6$, $w_{\rm kin}=1$) and Peebles–Vilenkin $V(\phi) = \lambda(\phi^4+M^4)$ for $\phi<0$ (`astro-ph/9810509`, $w_{\rm kin}=1$).

### 2.2 Proof of Theorem 1 (Quasi-Kination Box-Oscillation EOS with Exact $\mathcal{O}(\alpha^{-2})$ Wall Curvature)
For any symmetric potential $V(\phi)$ with oscillation turning point $\Phi$ ($V(\Phi) = \rho_\phi \gg V(0)$), the virial cycle-averaged equation of state is
$$\langle w\rangle(\Phi) = 2\frac{\int_0^1 \sqrt{1 - V(u\Phi)/V(\Phi)}\,du}{\int_0^1 [1 - V(u\Phi)/V(\Phi)]^{-1/2}\,du} - 1.$$
Expanding $\ln[V(u\Phi)/V(\Phi)]$ around $u = 1$ in $\delta \equiv 1 - u \ge 0$ gives
$$\ln\frac{V(u\Phi)}{V(\Phi)} = -\alpha\delta + \frac{1}{2}\beta\delta^2 + \mathcal{O}(\delta^3),$$
where for Exponential Plateau QI ($X \equiv \Phi/N$, $c \approx 254 \gg 1$):
$$\alpha(\Phi) \equiv \frac{\Phi V'(\Phi)}{V(\Phi)} = 2 n c \frac{X^{2n}}{(1 + X^{2n})^2}, \qquad \frac{\beta(\Phi)}{\alpha(\Phi)} \equiv \frac{\Phi \alpha'(\Phi)}{\alpha(\Phi)} - 1 = 2n\frac{1 - X^{2n}}{1 + X^{2n}} - 1.$$
Because $\alpha \gg 1$ across the entire post-inflationary range $\rho_\phi / V_{\rm inf} \in [10^{-90}, 10^{-3}]$ (peaking at $\alpha_{\max} = nc/2 \approx 127 n$ at $X=1$), the boundary layer has width $\delta \sim \alpha^{-1}$. Setting $s = \alpha\delta \in [0, \infty)$ ($du = -ds/\alpha$) and $t = \sqrt{1 - e^{-s}} \in [0, 1]$ ($ds = \frac{2t}{1-t^2}dt$, $s = -\ln(1-t^2)$), expanding $\sqrt{1 - e^{-s + \frac{\beta}{2\alpha^2}s^2}}$ to $\mathcal{O}(\alpha^{-2})$ gives the flat-wall terms $I_{\rm num}^{(0)} = 1 - \frac{2(1-\ln 2)}{\alpha}$, $I_{\rm den}^{(0)} = 1 + \frac{2\ln 2}{\alpha}$ plus the wall-curvature integrals (including the $1/\alpha$ Jacobian from $du = -ds/\alpha$, noting $\beta/\alpha = \mathcal{O}(1)$):
$$\delta I_{\rm num} = -\frac{\beta}{2\alpha^3}\int_0^\infty \frac{s^2 e^{-s}}{2\sqrt{1-e^{-s}}}\,ds = -\frac{\beta}{2\alpha^3}\int_0^1 \ln^2(1-t^2)\,dt, \qquad \delta I_{\rm den} = +\frac{\beta}{2\alpha^3}\int_0^\infty \frac{s^2 e^{-s}}{2(1-e^{-s})^{3/2}}\,ds = +\frac{\beta}{2\alpha^3}\int_0^1 \frac{\ln^2(1-t^2)}{t^2}\,dt,$$
and forming $2 I_{\rm num}/I_{\rm den} - 1$ to $\mathcal{O}(\alpha^{-2})$, the $\ln 2$ cancels at $\mathcal{O}(\alpha^{-1})$ and we obtain the exact asymptotic theorem:
$$\langle w\rangle(\Phi) = 1 - \frac{4}{\alpha(\Phi)} + \frac{8\ln 2 + c_{\rm curv}\,(\beta/\alpha)}{\alpha(\Phi)^2} + \mathcal{O}(\alpha^{-3}), \qquad c_{\rm curv} \equiv -\int_0^1 \ln^2(1-t^2)\left(1 + \frac{1}{t^2}\right)dt = -2.45482256.$$
The exact e-fold-averaged post-inflationary EOS between $\rho_{\rm end}$ and $\rho_{\rm rad,eq}$ is $\bar{w}_{\rm reh} = \frac{\ln(\rho_{\rm end}/\rho_{\rm rad,eq})}{3 \int_{\ln\rho_{\rm rad,eq}}^{\ln\rho_{\rm end}} [3(1+\langle w\rangle(\rho))]^{-1}\,d\ln\rho} - 1$.

| $n$ | $\rho_\phi/V_{\rm inf}$ | $\Phi/N$ | $\alpha(\Phi)$ | $\beta/\alpha$ | $\langle w\rangle_{\rm exact}$ | Thm. 1 (full) | Err (full) | Err (flat-wall) | Monomial $(n-1)/(n+1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | $10^{-12}$ | 2.862 | 49.3 | $-2.565$ | **0.92330** | 0.92366 | $+3.64\times 10^{-4}$ | $-2.23\times 10^{-3}$ | 0.0000 |
| 1 | $10^{-48}$ | 1.139 | 124.9 | $-1.259$ | **0.96851** | 0.96852 | $+1.19\times 10^{-5}$ | $-1.86\times 10^{-4}$ | 0.0000 |
| 2 | $10^{-12}$ | 1.692 | 98.5 | $-4.130$ | **0.96091** | 0.96101 | $+9.99\times 10^{-5}$ | $-9.45\times 10^{-4}$ | 0.3333 |
| 2 | $10^{-48}$ | 1.067 | 249.7 | $-1.519$ | **0.98413** | 0.98413 | $+2.57\times 10^{-6}$ | $-5.72\times 10^{-5}$ | 0.3333 |
| 3 | $10^{-12}$ | 1.420 | 147.8 | $-5.695$ | **0.97377** | 0.97382 | $+5.26\times 10^{-5}$ | $-5.88\times 10^{-4}$ | 0.5000 |
| 3 | $10^{-48}$ | 1.044 | 374.6 | $-1.778$ | **0.98939** | 0.98939 | $+1.25\times 10^{-6}$ | $-2.99\times 10^{-5}$ | 0.5000 |
| 4 | $10^{-12}$ | 1.301 | 197.0 | $-7.259$ | **0.98026** | 0.98030 | $+3.48\times 10^{-5}$ | $-4.24\times 10^{-4}$ | 0.6000 |
| 4 | $10^{-48}$ | 1.033 | 499.5 | $-2.038$ | **0.99203** | 0.99203 | $+8.05\times 10^{-7}$ | $-1.92\times 10^{-5}$ | 0.6000 |

Direct non-canceling cosmic-time Klein–Gordon ODEs ($\ddot\phi + 3H\dot\phi + V'(\phi)=0$ with $H = \sqrt{(\frac{1}{2}\dot\phi^2+V)/3}$) confirm Theorem 1 in real time: for $n=1, N=0.1\,M_{\rm Pl}, c=254$, the field undergoes 3 bounces in $\Delta N \in [2.5, 3.5]$ with $w_{\rm ODE} = 0.8835$ (virial $0.8785$, Thm. 1 $0.8802$) and 4 bounces in $\Delta N \in [3.5, 4.5]$ with $w_{\rm ODE} = 0.9219$ (virial $0.9063$, Thm. 1 $0.9070$).

### 2.3 Proof of Theorem 2 (Universal Stiff-EOS $N_*$ Ceiling) and Bogoliubov GW Verification
Defining the stiff-to-radiation equality scale $a_{\rm eq}$ consistently by $\rho_\phi(a_{\rm eq}) = \rho_{\rm rad}(a_{\rm eq}) = \frac{\pi^2}{30}g_{*,\rm reh} T_{\rm reh}^4$, so that $\rho_\phi(a_{\rm eq})/\rho_{\rm end} = (a_{\rm end}/a_{\rm eq})^{3(1+\bar{w})}$, matching $k_* = a_* H_*$ to today with entropy conservation yields:
$$N_* = \ln\!\left(\frac{T_0}{k_*}\right) + \frac{1}{3}\ln\!\left(\frac{g_{*s,0}}{g_{*s,\rm reh}}\right) + \frac{1}{4}\ln\!\left(\frac{\pi^2 g_{*,\rm reh}}{30}\right) + \ln\!\left(\frac{H_*}{\rho_{\rm end}^{1/4}}\right) + \frac{1 - 3\bar{w}}{12(1+\bar{w})}\ln\!\left(\frac{\rho_{\rm rad,eq}}{\rho_{\rm end}}\right).$$
Writing $\ln(H_*/\rho_{\rm end}^{1/4}) = \ln(H_*/H_{\rm end}) + \frac{1}{2}\ln H_{\rm end} - \frac{1}{4}\ln 3$ and substituting $\rho_{\rm end} = 3 H_{\rm end}^2$ and $\rho_{\rm rad,eq} = \frac{\pi^2}{30}g_{*,\rm reh} T_{\rm reh}^4$, the exact dependence on $H_*$, $H_{\rm end}$, and $T_{\rm reh}$ is
$$N_* = \text{const}(g_*, \bar{w}) + \ln\!\left(\frac{H_*}{H_{\rm end}}\right) + \frac{3\bar{w}+1}{3(1+\bar{w})}\ln H_{\rm end} - \frac{3\bar{w}-1}{3(1+\bar{w})}\ln T_{\rm reh}.$$
Note the exact unit coefficient $+1\cdot\ln(H_*/H_{\rm end})$ (verified both algebraically and numerically to $|N_*^{\max}(10) - N_*^{\max}(1) - \ln 10| \le 1.8\times 10^{-8}$).

Simultaneously, for tensor modes reentering during a stiff era with EOS $w \in (1/3, 1]$, the exact smooth two-fluid background $\rho(a) = \rho_{\rm rad,eq}(y^{-3(1+w)} + y^{-4})$ ($y=a/a_{\rm eq}$, total $\rho(a_{\rm eq}) = 2\rho_{\rm rad,eq}$) has conformal-time evolution $dy/ds = \sqrt{1 + y^{1-3w}}$, $y''/y = \frac{1-3w}{2 y^{1+3w}}$, and exact Hankel asymptotic transfer ratio relative to the RD plateau:
$$T^2(k/k_{\rm eq}) \xrightarrow{k \gg k_{\rm eq}} C(w)\left(\frac{k}{k_{\rm eq}}\right)^{\alpha_w}, \qquad \alpha_w = \frac{2(3w-1)}{3w+1}, \qquad C(w) = \frac{\Gamma(\nu+1)^2\,2^{2\nu+1+\alpha_w/2}}{\pi\,\beta^{2\beta}},$$
with $\beta = 2/(1+3w)$ and $\nu = \beta - 1/2$. Direct numerical integration of $f_k''(s) + (\kappa^2 - y''/y)f_k(s) = 0$ ($\kappa = \sqrt{2}k/k_{\rm eq}$) at $k/k_{\rm eq} = 40$ confirms $C(w)$: $C_{\rm num}(1.0) = 1.81322$ vs $C_{\rm ana}(1.0) = 4\sqrt{2}/\pi = 1.80063$ (ratio $1.0070$); $C_{\rm num}(0.92) = 1.75649$ vs $1.73930$ ($1.0099$); $C_{\rm num}(0.60) = 1.50250$ vs $1.41262$ ($1.0636$). Integrating $d(\Delta N_{\rm eff}^{\rm GW})/d\ln k = \frac{8}{7}(11/4)^{4/3}\frac{1}{24}\frac{g_*}{2}(g_{s0}/g_s)^{4/3}\mathcal{P}_T(k) T^2(k/k_{\rm eq})$ up to $k_{\rm end} = a_{\rm end} H_{\rm end}$ (with $\mathcal{P}_T(k_{\rm end}) = 2 H_{\rm end}^2/\pi^2$ and $k_{\rm end}/k_{\rm eq} = (H_{\rm end}/H_{\rm eq})(a_{\rm end}/a_{\rm eq})$) gives
$$\ln(\Delta N_{\rm eff}^{\rm GW}) = \text{const}'(g_*, w) + 4\left[\frac{3w+1}{3(1+w)}\ln H_{\rm end} - \frac{3w-1}{3(1+w)}\ln T_{\rm reh}\right].$$
The bracket is **4 times the exact $(H_{\rm end}, T_{\rm reh})$ combination in $N_*$** for *every* $w \in (1/3, 1]$! Eliminating it yields Theorem 2:
$$N_* \le N_*^{\rm univ}(w, \Delta N_{\rm eff}^{\rm GW}) + \ln\!\left(\frac{H_*}{H_{\rm end}}\right),$$
verified to $|N_*^{\max}(H_{\rm end}=10^{-5}) - N_*^{\max}(10^{-10})| \le 1.7\times 10^{-10}$ across all $w \in [0.5, 1.0]$ ($g_* = 106.75$):
- $w = 1.00$: $N_*^{\rm univ} = 61.7483$ ($\Delta N_{\rm eff}^{\rm GW} < 0.1374$), $61.8016$ ($<0.17$), $61.9351$ ($<0.29$).
- $w = 0.96$: $N_*^{\rm univ} = 61.7420$ ($<0.1374$), $61.7953$ ($<0.17$), $61.9288$ ($<0.29$).
- $w = 0.92$: $N_*^{\rm univ} = 61.7350$ ($<0.1374$), $61.7883$ ($<0.17$), $61.9218$ ($<0.29$).
- $w = 0.60$: $N_*^{\rm univ} = 61.6320$ ($<0.1374$), $61.6852$ ($<0.17$), $61.8188$ ($<0.29$).
- $w = 0.50$: $N_*^{\rm univ} = 61.5534$ ($<0.1374$), $61.6067$ ($<0.17$), $61.7402$ ($<0.29$).

---

## 3. Joint Observational Results Across All Families

### 3.1 Benchmark Validation
- **$\alpha$-attractor Exp-model-II (`arXiv:2605.00735`):** Across $\alpha \in \{1/3, 1, 7/3, 4\}$, enforcing $\Delta N_{\rm eff}^{\rm GW} < 0.17$ caps $T_{\rm reh} \ge 1.65\times 10^6\,\mathrm{GeV}$ and $n_s \le 0.96805$ ($N_* = 62.79$, $\ln(H_*/H_{\rm end}) = 1.012$, $r = 3.02\times 10^{-3}$ at $\alpha=1$; note $61.80 + 1.01 = 62.81$, saturating Theorem 2 with the exact $+1\cdot\ln(H_*/H_{\rm end})$ term!), matching Jing, Alestas & Kuroyanagi (`2605.00735`: $T_{\rm reh} \lesssim 10^6\,\mathrm{GeV}$ excluded by BBN GWs, $n_s$ pushed below ACT DR6).
- **Peebles–Vilenkin (`astro-ph/9810509`):** At $T_{\rm reh} = 10^9\,\mathrm{GeV}$, $N_* = 63.23$, $n_s = 0.95212$, $r = 0.2490 \gg 0.038$ (excluded by BK18).
- **DESI DR2 + Compressed CMB Benchmark (`arXiv:2503.14738`):** Using verbatim Table 4 BAO ratios ($13$ points with exact $r_{M,H}$ correlations) and Appendix A $(\theta_*, \omega_b, \omega_{bc})$ prior (Eqs. 35–36), we obtain $\chi^2_{\Lambda\rm CDM} = 15.315$ ($h=0.6839, \Omega_m=0.3002$) and $\chi^2_{w_0w_a} = 7.291$ ($h=0.6380, w_0=-0.455, w_a=-1.617$), yielding $\Delta\chi^2 = -8.024$—matching DESI DR2 Table 6 ($\Delta\chi^2_{\rm MAP} = -8.0$, $w_0 = -0.43\pm 0.22$, $w_a = -1.72\pm 0.64$) to $0.024$.

### 3.2 Complete Early-Universe Viability Table (Mishra & Sahni EPJC 2025 Families)
Datasets: **P-ACT-LB-BK18** ($n_s = 0.9743 \pm 0.0034$ [`2503.14452` Table 5 / `2511.19898`, rounded to $0.974\pm 0.003$ in text], $r < 0.038$, $\Delta N_{\rm eff}^{\rm GW} < 0.17$ conservative / $< 0.1374$ exact one-sided truncated-Gaussian 95% CL from P-ACT-LB-D-He $N_{\rm eff} = 2.89\pm 0.11$ [`2503.14454` Eq. 44]), **P-ACT-BK18** ($n_s = 0.9709 \pm 0.0038$, $r < 0.038$), **Planck+BK18** ($n_s = 0.9649 \pm 0.0042$, $r < 0.036$, $\Delta N_{\rm eff}^{\rm GW} < 0.29$), with realistic Standard Model $g_*(T_{\rm reh})$ and $T_{\rm reh} \ge 5.13\,\mathrm{MeV}$.

| Family | $n$ | $\bar{w}_{\rm reh}$ | $n_s^{\max}$ ($\Delta N_{\rm eff}<0.17$) | $n_s^{\max}$ ($<0.1374$) | $N_*$ at $n_s^{\max}$ | $r$ at $n_s^{\max}$ | P-ACT-LB $\min|z|$ | P-ACT-LB $1\sigma$ / $2\sigma$ | Planck $2\sigma$ | P-ACT-LB $1\sigma$ Scale Range ($M_{\rm Pl}$) |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|---|
| **KKLT Plateau** | 1 | 0.000 | **0.97246** | 0.97246 | 54.73 | $4.76\times 10^{-4}$ | **0.54$\sigma$** | **Yes / Yes** | Yes | $N \in [10^{-3}, 2.34]$ ($T_{\rm reh} \ge 2.71\times 10^{11}\,\mathrm{GeV}$) |
| KKLT Plateau | 2 | 0.333 | 0.96952 | 0.96952 | 55.19 | $4.99\times 10^{-4}$ | 1.40$\sigma$ | No / Yes | Yes | — ($2\sigma$: $N \in [10^{-3}, 3.52]$) |
| KKLT Plateau | 3 | 0.500 | 0.97037 | 0.97037 | 59.58 | $2.78\times 10^{-4}$ | 1.16$\sigma$ | No / Yes | Yes | — ($2\sigma$: $N \in [10^{-3}, 7.98]$) |
| KKLT Plateau | 4 | 0.600 | 0.97061 | 0.97061 | 61.81 | $2.39\times 10^{-4}$ | 1.09$\sigma$ | No / Yes | Yes | — ($2\sigma$: $N \in [10^{-3}, 7.98]$) |
| **Exp Plateau** | 1 | 0.859 | **0.97568** | 0.97567 | 61.91 | $4.84\times 10^{-4}$ | **0.00$\sigma$** | **Yes / Yes** | Yes | $N \in [10^{-3}, 0.767]$ ($T_{\rm reh} \in [10.1, 10^{15}]\,\mathrm{GeV}$) |
| **Exp Plateau** | 2 | 0.945 | **0.97302** | 0.97299 | 62.23 | $1.74\times 10^{-3}$ | **0.38$\sigma$** | **Yes / Yes** | Yes | $N \in [10^{-3}, 3.66]$ ($T_{\rm reh} \in [5.13\times 10^{-3}, 9.57\times 10^{11}]\,\mathrm{GeV}$) |
| **Exp Plateau** | 3 | 0.962 | **0.97173** | 0.97170 | 62.21 | $1.16\times 10^{-3}$ | **0.75$\sigma$** | **Yes / Yes** | Yes | $N \in [10^{-3}, 5.41]$ ($T_{\rm reh} \in [0.121, 2.59\times 10^8]\,\mathrm{GeV}$) |
| **Exp Plateau** | 4 | 0.975 | **0.97096** | 0.97096 | 62.48 | $2.72\times 10^{-3}$ | **0.98$\sigma$** | **Yes / Yes** | Yes | $N \in [1.13, 5.41]$ ($T_{\rm reh} \in [4.67\times 10^5, 1.65\times 10^6]\,\mathrm{GeV}$) |
| Exp Hilltop | 1 | 1.000 | 0.89662 | 0.89662 | 74.55 | $1.60\times 10^{-2}$ | **22.85$\sigma$** | **No / No** | **No** | Excluded |
| Exp Hilltop | 2 | 1.000 | 0.95641 | 0.95627 | 65.84 | $1.66\times 10^{-2}$ | **5.26$\sigma$** | **No / No** | **No** | Excluded |
| Exp Hilltop | 3 | 1.000 | 0.96160 | 0.96160 | 64.40 | $1.09\times 10^{-2}$ | **3.73$\sigma$** | **No / No** | Yes | Excluded by ACT DR6 |
| Exp Hilltop | 4 | 1.000 | 0.96359 | 0.96359 | 64.05 | $1.01\times 10^{-2}$ | **3.15$\sigma$** | **No / No** | Yes | Excluded by ACT DR6 |
| KKLT Hilltop | 1 | — | No SR exit | — | — | — | $\infty$ | **No / No** | **No** | Exact analytical no-go ($|\eta_V(0)|>4$) |
| KKLT Hilltop | 2 | 1.000 | 0.95102 | 0.95102 | 62.38 | $4.26\times 10^{-6}$ | **6.85$\sigma$** | **No / No** | **No** | Excluded (DE wing unreachable: $N_{\rm req}/\phi_f \ge 7.06\times 10^4$) |
| KKLT Hilltop | 3 | 1.000 | 0.95920 | 0.95916 | 61.95 | $3.56\times 10^{-6}$ | **4.44$\sigma$** | **No / No** | Yes* | Excluded (*$\phi_f\ge N_{\rm req} \Rightarrow M\le 1.220\times 10^{-11}$, $n_s\le 0.94000$, $5.93\sigma$ Planck!) |
| KKLT Hilltop | 4 | 1.000 | 0.96196 | 0.96196 | 62.01 | $2.49\times 10^{-5}$ | **3.63$\sigma$** | **No / No** | Yes* | Excluded (*$\phi_f\ge N_{\rm req} \Rightarrow M\le 1.457\times 10^{-9}$, $n_s\le 0.95205$, $3.06\sigma$ Planck!) |

### 3.3 Late-Time Exact ODE Evolution and DESI DR2 + Compressed CMB Constraints
For **KKLT Hilltop QI** ($n=2,3,4$), the exact kination-plus-RD freeze-out excursion is $\phi_f = \phi_{\rm end} + \sqrt{6}\,\mathrm{arcsinh}(e^{N_{\rm kin}}) \in [17, 45]\,M_{\rm Pl}$. For natural $M = 0.5\,M_{\rm Pl}$ ($T_{\rm reh}=10^7\,\mathrm{GeV}$), $N_{\rm req} = M(V_{\rm inf}/\rho_{\rm DE})^{1/(2n)} = 1.21\times 10^{26}\,M_{\rm Pl}$ ($n=2$), $2.62\times 10^{17}\,M_{\rm Pl}$ ($n=3$), $1.02\times 10^{13}\,M_{\rm Pl}$ ($n=4$), leaving $V(\phi_f)/\rho_{\rm DE} = 10^{98.44}, 10^{95.60}, 10^{92.18}$ on the steep Ratra–Peebles tail $V\propto \phi^{-2n}$ whose matter-dominated tracker EOS is $w_{\rm track} = -1/(n+1) = -0.333, -0.250, -0.200$ (non-accelerating!). Exact continuous `brentq` root-finding of $\phi_f(M, T_{\rm BBN}) = N_{\rm req}(M)$ gives:
- **$n=2$:** Unreachable before $V_{\rm inf}^{1/4}$ falls below $T_{\rm BBN}$ (at the lowest valid $M = 5.31\times 10^{-11}\,M_{\rm Pl}$, $N_{\rm req}/\phi_f = 7.06\times 10^4 > 1$).
- **$n=3$:** $M_{\rm crit} = 1.220\times 10^{-11}\,M_{\rm Pl}$ ($\phi_f = N_{\rm req} = 36.37\,M_{\rm Pl}$, $V_{\rm inf}^{1/4} = 1.17\times 10^7\,\mathrm{GeV}$), yielding $N_*^{\max} = 42.31$, $n_s^{\max} = 0.94000$ ($5.93\sigma$ below Planck 2018, $10.09\sigma$ below P-ACT-LB).
- **$n=4$:** $M_{\rm crit} = 1.457\times 10^{-9}\,M_{\rm Pl}$ ($\phi_f = N_{\rm req} = 44.89\,M_{\rm Pl}$, $V_{\rm inf}^{1/4} = 2.15\times 10^9\,\mathrm{GeV}$), yielding $N_*^{\max} = 49.26$, $n_s^{\max} = 0.95205$ ($3.06\sigma$ below Planck 2018, $6.54\sigma$ below P-ACT-LB).

For **Exponential Hilltop QI** ($n=3,4$, the only hilltop cases surviving Planck 2018 alone), integrating the exact Klein–Gordon + Friedmann system from $z=10^6$ to $z=0$ and feeding the smooth log-log $C^2$ spline of the exact numerical $E_{\rm ODE}(z)$ into the DESI DR2 + compressed CMB likelihood gives:

| Model $(n, N/M_{\rm Pl}, T_{\rm reh}/\mathrm{GeV})$ | $\phi_f\,(M_{\rm Pl})$ | $w_0$ | CPL $(w_0, w_a)$ | $\Omega_\phi(z_{\rm CMB})$ | $\Delta\chi^2_{\rm exact}$ vs $\Lambda$CDM |
|---|---:|---:|---|---:|---:|
| $n=3, N=10, 10^7$ | 36.39 | $-1.0000$ | $(-1.000, -0.000)$ | $1.35\times 10^{-9}$ | $-0.000$ |
| $n=3, N=15, 10^9$ | 31.64 | $-0.9587$ | $(-0.959, -0.058)$ | $1.44\times 10^{-9}$ | $+0.266$ |
| $n=3, N=20, 10^9$ | 34.39 | $-0.6458$ | $(-0.619, -0.484)$ | $2.69\times 10^{-9}$ | $+37.12$ |
| $n=3, N=20, 10^{11}$ | 26.90 | $-0.3043$ | $(-0.310, +0.137)$ | $8.74\times 10^{-2}$ | $+2140$ (EDE fail) |
| $n=3, N=25, 10^{11}$ | 29.69 | $-0.9537$ | $(-0.955, -0.064)$ | $8.12\times 10^{-1}$ | $+33.74$ (catastrophic EDE) |
| $n=4, N=20, 10^9$ | 36.35 | $-0.9690$ | $(-0.970, -0.043)$ | $1.42\times 10^{-9}$ | $+0.145$ |
| $n=4, N=25, 10^9$ | 39.54 | $-0.7808$ | $(-0.772, -0.307)$ | $1.98\times 10^{-9}$ | $+11.01$ |
| $n=4, N=30, 10^7$ | 50.27 | $-0.9414$ | $(-0.942, -0.082)$ | $1.48\times 10^{-9}$ | $+0.556$ |

Thus, canonical thawing on the Exponential Hilltop tail **strictly degrades or matches $\Lambda$CDM** ($\Delta\chi^2 \ge 0.000$), while larger $(N, T_{\rm reh})$ (precisely the high-$N$ corner where $n_s$ peaks!) is ruled out by late-time runaway thawing or catastrophic early dark energy ($\Omega_\phi(z_{\rm CMB}) \gg 0.05$). Meanwhile, all early-universe viable **Plateau QI** models settle at $\phi=0$ with $w_\phi \equiv -1$, matching $\Lambda$CDM ($\chi^2 = 15.315$).

---

## 4. Convergence Tables (Including One Resolution Beyond Operating Point)

### 4.1 Exact Mukhanov–Sasaki Perturbation & Background ODE Convergence
Across all four potential families, comparing the operating Mukhanov–Sasaki configuration (`rtol=1e-11`, $\kappa_{\rm init}=k/(aH)=100$, $\Delta\ln k=0.05$) against one resolution step beyond (`rtol=1e-13`, $\kappa_{\rm init}=200$, $\Delta\ln k=0.025$) and against 2nd-order Hubble-flow Stewart–Lyth (SL2):

| Benchmark | Op (`1e-11`, $\kappa=100$) $n_s^{\rm MS}$ | Beyond (`1e-13`, $\kappa=200$) $n_s^{\rm MS}$ | $|\Delta n_s^{\rm MS}|$ | Op $r^{\rm MS}$ | Rel. $|\Delta r^{\rm MS}|/r$ | $n_s^{\rm MS} - n_s^{\rm SL2}$ |
|---|---:|---:|---:|---:|---:|---:|
| KKLT Plateau ($n=1, N=1, N_*=55$) | 0.9719384 | 0.9719384 | $1.75\times 10^{-8}$ | $3.639089\times 10^{-3}$ | $1.53\times 10^{-6}$ | $+9.45\times 10^{-6}$ |
| Exp Plateau ($n=1, N=0.3, N_*=61.5$) | 0.9739909 | 0.9739908 | $1.06\times 10^{-7}$ | $1.399332\times 10^{-2}$ | $9.14\times 10^{-7}$ | $+7.12\times 10^{-6}$ |
| Exp Hilltop ($n=3, N=20, N_*=61.5$) | 0.9599359 | 0.9599359 | $8.66\times 10^{-9}$ | $1.674523\times 10^{-3}$ | $2.41\times 10^{-6}$ | $+1.48\times 10^{-5}$ |
| KKLT Hilltop ($n=4, M=0.5, N_*=61.5$) | 0.9616835 | 0.9616836 | $4.43\times 10^{-8}$ | $6.702408\times 10^{-7}$ | $2.41\times 10^{-6}$ | $+1.41\times 10^{-5}$ |

### 4.2 Parameter-Grid & Quadrature Convergence ($n_s^{\max}$ at $r\le 0.038, \Delta N_{\rm eff}^{\rm GW}\le 0.17$)
- **Exp Hilltop ($n=4$):** Coarse ($12\times 32$) $= 0.963443 \to$ Operating ($24\times 64$) $= 0.963591 \to$ Beyond ($48\times 128$) $= 0.963615$ ($\Delta = +2.43\times 10^{-5}$).
- **Exp Plateau ($n=1$):** Coarse $= 0.975608 \to$ Operating $= 0.975685 \to$ Beyond $= 0.975691$ ($\Delta = +6.35\times 10^{-6}$).
- **KKLT Plateau ($n=1$):** Coarse $= 0.972455 \to$ Operating $= 0.972455 \to$ Beyond $= 0.972456$ ($\Delta = +7.70\times 10^{-7}$).
- **Virial Quadrature (Theorem 1):** 64-pt Gauss–Legendre $w_{\rm GL64} = 0.9233106547$ vs adaptive `scipy.quad` ($10^{-12}$) $= 0.9233106547$ ($|\Delta w| = 9.70\times 10^{-14}$).

---

## 5. Reproduction Command and Files

All numbers, tables, benchmarks, and convergence checks are reproduced deterministically by:
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 submission/PC-000111/qi_analysis.py
```
Files in `submission/PC-000111/`:
- `qi_analysis.py`: Complete self-contained solver (exact background & Mukhanov–Sasaki ODEs, Bogoliubov GW transfer verifier, virial & direct box-oscillation ODEs, late-time ODE + exact DESI DR2 + compressed CMB likelihood, and convergence suite).
- `results_summary.json`: Machine-readable output of all tables and convergence tests.
- `solution.md`: This report.

## 6. Assumptions, Weakest Step, and What Remains Open
- **Assumptions & Weakest Step:** Our stiff-era GW bound assumes an unbroken stiff phase from $H_{\rm end}$ to radiation-stiff equality with UV cutoff at $k_{\rm UV} = k_{\rm end} = a_{\rm end}H_{\rm end}$ and no dissipative backreaction modifying $\phi(t)$ prior to reheating. For Exponential Plateau QI ($N \gtrsim M_{\rm Pl}$), the field transitions from rapid box bounces to a slow single-pass kination roll across the flat bottom, and parametric resonance / non-perturbative fragmentation during steep-wall bounces could partially alter the effective $\bar{w}_{\rm reh}$ or generate secondary GWs; however, any extra GW production only *tightens* $T_{\rm reh}^{\min}$, while $w \in [0.85, 1.0]$ keeps $N_*^{\rm univ}$ stable to $\le 0.08$ e-folds. Similarly, shifting the UV cutoff $k_{\rm UV}/k_{\rm end} \in [0.5, 1.0]$ changes $N_*^{\rm univ}$ by at most $\frac{1}{4}\ln 2 = 0.17$ e-folds ($\Delta n_s < 10^{-4}$).
- **What Remains Open:** (1) Whether the DESI DR2 + SNe preference for phantom-divide crossing ($w<-1$) persists with future BAO/SNe/CMB data—if confirmed, it rules out *all* canonical single-field QI potentials (including our surviving Plateau branch) and forces non-canonical/Horndeski or multi-field dark-energy sectors; (2) Full lattice/preheating simulations of the steep-wall bounces in Exponential Plateau QI to quantify fragmentation and secondary GW production; (3) Determining whether independent observational signatures (e.g., LiteBIRD/CMB-S4 $r \sim 10^{-4}\text{--}10^{-2}$ or ultra-high-frequency GWs from the quasi-kination peak) can distinguish unified Plateau QI from independent inflation + $\Lambda$CDM.
