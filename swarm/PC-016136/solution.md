# Mesoscopic Transformation Length Scales Upon Heating Liquid-Cooled Glasses (PC-016136)

## 1. Executive Summary and Scope

**Verdict: `partial`.** Combining (i) single-threaded C++ molecular dynamics (MD) and hybrid swap-MC simulations of the benchmark 2D size-polydisperse soft-disk model (Berthier *et al.*, 2019; Herrero *et al.*, 2023) in $NPT$ ($P=2.31$) and $NVT$, (ii) exact $d$-dimensional Crofton–KJMA nucleation-and-growth scaling formulas (verified to $\le 1.5\%$ by independent 2D continuum-arrival-time Monte Carlo), and (iii) generalized-VFT extrapolation calibrated to published open-access parameters for real glass formers (Indomethacin, Toluene, Au-BMG from PMC5073287; TPD from `arXiv:2301.03506` and `arXiv:2301.08458`), we obtain the following bounded quantitative results:

1. **MD-accessible conventionally liquid-cooled glasses ($\gamma_c \in [3\times 10^{-5}, 10^{-2}]$, zero swaps, $T_f \approx 0.10\text{--}0.19$): NO mesoscopic length scale.**
   - *Isothermal heating jumps ($T_h \in [0.11, 0.20]$):* The stability ratio stays $S_B \equiv t_{99}/\tau_B^{\mathrm{eq}}(T_h) = 6.4\text{--}9.4$ ($t_{1/2}/\tau_B^{\mathrm{eq}} = 0.62\text{--}1.26$; 12 of 14 state points lie in $S_B = 6.9\text{--}8.3$), the isothermal Avrami exponent stays $n_{\mathrm{av}} = 0.92\text{--}1.39$ (cooperative softening, far below $n = d+1 = 3$), and the mean chord length $\ell_{\mathrm{tr}} = \frac{1}{2}(\ell_{\mathrm{liq}}+\ell_{\mathrm{gla}}) = 3.76\text{--}4.98\sigma$ matches equilibrium ($\ell_{\mathrm{tr}}/\ell_{\mathrm{tr}}^{\mathrm{eq}} = 0.93\text{--}1.06$).
   - *Linear heating ramps ($\gamma_c \in \{10^{-3}, 10^{-4}\}$, $\gamma_h \in [10^{-4}, 10^{-2}]$, heating-to-cooling ratio $\gamma_h/\gamma_c \in [0.1, 100]$):* Apparent Avrami exponents are $n_{\mathrm{av}} = 4.93\text{--}7.83$ because $\tau_B(T(t))^{-1}$ accelerates super-exponentially as $T(t)$ rises (a non-isothermal kinematic effect, not spatial domain growth). Chord lengths stay near equilibrium ($\ell_{\mathrm{tr}} = 3.80\text{--}4.88\sigma$, $\ell_{\mathrm{tr}}/\ell_{\mathrm{tr}}^{\mathrm{eq}} = 1.07\text{--}1.21$ against the nearest tabulated equilibrium $T$). Rapid ramps ($\gamma_h = 10^{-2}$) push $T_{1/2}$ to $0.295\text{--}0.300$ and *shrink* $\xi_4^{\mathrm{OZ,s0}}$ to $1.37\text{--}1.41\sigma$.
   - *Four-point length & fit sensitivity ($N=16384$, $T_h = 0.14$):* On the original single-seed profile (`s4_profiles.json`, $\gamma_c=10^{-3}$), the 2D Debye–Porod ($p=1.5, +\mathrm{Var}(b)$) length stays below $N=4096$ equilibrium ($T=0.14$) in both log-space ($2.11\pm 0.27\sigma$ vs $2.71\pm 0.27\sigma$, $0.78\times$) and linear least squares ($3.28\pm 0.75\sigma$ vs $4.49\pm 0.54\sigma$, $0.73\times$), and in log OZ ($3.28\pm 0.59\sigma$ vs $5.27\pm 0.77\sigma$, $0.62\times$), whereas unweighted linear OZ ($p=1$) jumps to $11.19\pm 3.14\sigma$ vs $7.53\pm 1.05\sigma$ ($R^2=0.669$) due to a single 4-mode fluctuation at $q_0=0.058$ (`nvec[0]=4`, relative SD 50%). Weighting by exact shell mode multiplicity `nvec` collapses single-seed linear OZ to $2.75\pm 0.47\sigma$ vs eq $5.45\pm 1.41\sigma$ ($0.50\times$). In a dedicated **multi-seed $N=16384$ verification** (`n16384_multiseed_s4.json`), this noise averages out: $\gamma_c=10^{-3}$ (3 seeds) matches $N=16384$ equilibrium `T=0.14` (3 seeds) across **all unweighted and `nvec`-weighted fit choices** — log DP $2.10\pm 0.10\sigma$ vs $2.05\pm 0.11\sigma$ ($1.02\times$), linear DP $2.36\pm 0.21\sigma$ vs $2.15\pm 0.16\sigma$ ($1.10\times$), log OZ $3.30\pm 0.21\sigma$ vs $3.16\pm 0.25\sigma$ ($1.04\times$), linear OZ $3.39\pm 0.33\sigma$ vs $3.00\pm 0.26\sigma$ ($1.13\times$), `nvec`-weighted log/linear DP $1.99/1.95\sigma$ ($1.01\times/0.98\times$), and cage-relative $S_4^{\mathrm{CR}}$ ($0.87\text{--}0.91\times$) — while a decade slower cooling $\gamma_c = 10^{-4}$ (2 seeds) remains microscopic across all fits ($2.37\text{--}4.39\sigma$, $1.20\text{--}1.45\times$ eq; $\ell_{\mathrm{tr}} = 4.18\pm 0.03\sigma$, $1.05\times$ eq).
   - *Matched common-$x_l$ pocket spacing ($x_l = 0.05, 0.10, 0.20$):* Recomputing cluster spacing at strictly matched liquid fractions (`pocket_spacing_matched.csv`, 43 groups) shows that the $9\text{--}14\sigma$ values at $x_l = 0.03\text{--}0.06$ are a **trivial geometric dilution effect** equally present in equilibrium ($L_p^{\mathrm{eq}}(0.05) = 9.68\text{--}11.96\sigma$; $N=16384$: $10.88\sigma$) and spatially shuffled uncorrelated controls ($L_p^{\mathrm{shuf}}(0.05) = 10.1\text{--}11.6\sigma$, mean cluster size $\langle s\rangle = 1.02\text{--}1.04$ cells). At matched $x_l = 0.05, 0.10, 0.20$, liquid-cooled isothermal runs give $L_p/L_p^{\mathrm{eq}} = 0.89\text{--}0.98$, $0.90\text{--}1.10$, and $0.99\text{--}1.08$ (ramps: $0.96\text{--}1.09$, $0.99\text{--}1.10$, $1.03\text{--}1.17$; $N=16384$ $\gamma_c=10^{-3}$ and $10^{-4}$: $0.96\text{--}1.05\times$), with $L_p$ falling by nearly $2\times$ from $x_l=0.05$ to $0.20$ just as in equilibrium.

2. **Swap-equilibrated deep-glass stability bridge ($T_f = 0.085, 0.070, 0.055, 0.035$, pure-MD heating, zero swaps during heating): sharp crossover to mesoscopic liquid domains.** At fixed stability ratios across **three distinct $(T_f, T_h)$ pairs** — $(0.070, 0.14)$, $(0.055, 0.16)$, and $(0.035, 0.18)$ — transformation sharpens into spatially separated liquid pockets at a collapsed threshold
   $$S_B = t_{99}/\tau_B^{\mathrm{eq}} \approx 10.0\text{--}11.3, \qquad S_{\mathrm{cr}} = t_{99}/\tau_{\mathrm{cr}}^{\mathrm{eq}} \approx 106\text{--}131,$$
   quantitatively adjacent to Vila-Costa *et al.*'s experimental TPD crossover $\tau_{\mathrm{glass}}/\tau_\alpha = 180 \pm 60$ (`arXiv:2301.03506`). While $N=4096$ $S_4(q)$ fits cap or carry 38–56% uncertainties at and above this threshold, all five crossover and deep-glass states are resolved cleanly at **$N=16384$ ($L \approx 129\sigma$, $q_{\min} = 0.059$)** and survive every finite fit variant:
   - *All three crossover states resolved at $N=16384$ (2–3 seeds each):* $(0.070, 0.14)$, $(0.055, 0.16)$, and $(0.035, 0.18)$ yield $\xi_4^{\mathrm{DP,log}} = 6.58\text{--}8.22\sigma$ ($3.5\text{--}4.0\times$ eq), $\xi_4^{\mathrm{DP,lin}} = 4.90\text{--}8.71\sigma$ ($2.0\text{--}4.1\times$ eq), $\xi_4^{\mathrm{OZ,lin}} = 6.99\text{--}14.67\sigma$ ($2.0\text{--}4.9\times$ eq), cage-relative $S_4^{\mathrm{CR}}$ enhancement $6.4\text{--}7.7\times$, and matched $L_p(0.20) = 8.49\text{--}9.73\sigma$ ($1.49\text{--}1.68\times$ eq, $\langle s\rangle = 6.0\text{--}8.0$ cells).
   - *Deep regime ($S_B = 14\text{--}34$, $S_{\mathrm{cr}} = 159\text{--}376$, $n_{\mathrm{av}} = 2.6\text{--}5.4$, $t_{99}/t_{1/2} = 1.39\text{--}2.15$) at $N=16384$:* For $(T_f=0.035, T_h=0.16)$, the original profile gives $S_4(q_0) = 93.9$ ($46.7\times$ eq $2.01$; cage-relative $S_4^{\mathrm{CR}} = 84.1$, ruling out 2D Mermin–Wagner drift), $\xi_4^{\mathrm{DP,log}} = 14.66\pm 2.63\sigma$ ($7.30\times$ eq $2.01\pm 0.17\sigma$, $R^2=0.977$), $\xi_4^{\mathrm{DP,lin}} = 10.75\pm 0.73\sigma$ ($4.62\times$ eq $2.33\pm 0.20\sigma$, $R^2=0.981$), $\xi_4^{\mathrm{OZ,lin}} = 20.22\pm 2.89\sigma$ ($5.93\times$ eq $3.41\pm 0.32\sigma$), and cage-relative enhancement $12.8\text{--}23.2\times$. In the 3-seed $N=16384$ verification, $S_4(q)$ peaks at $S_4(q^*=0.105) = 59.5$ ($S_4(q_0)=58.7$), yielding $\xi_4^{\mathrm{DP,log}} = 13.01\pm 2.36\sigma$ ($6.90\times$ eq $1.88\pm 0.13\sigma$), $\xi_4^{\mathrm{DP,lin}} = 6.67\pm 0.63\sigma$ ($2.74\times$), $\xi_4^{\mathrm{OZ,lin}} = 9.88\pm 1.46\sigma$ ($2.72\times$), and cage-relative $9.1\text{--}11.0\times$. Similarly, $(0.035, 0.17)$ at $N=16384$ exceeds equilibrium across all finite fits ($2.7\text{--}5.0\times$ original; $2.8\text{--}5.0\times$ 3-seed).
   - *Model-free real-space and matched-$x_l$ pocket lengths:* At $N=16384$ $(0.035, 0.16)$, real-space $g_4(r)$ gives $\xi_e = 8.27\sigma$ (3-seed: $7.96\sigma$) and $\xi_{\mathrm{int}} = 7.19\sigma$ (3-seed: $6.10\sigma$, $14.6\times$ eq $0.42\sigma$); chord length is $\ell_{\mathrm{tr}} = 9.97\sigma$ (3-seed: $10.54\pm 1.08\sigma$, $2.73\times$ eq $3.86\sigma$). Unlike equilibrium or liquid-cooled runs, matched-$x_l$ pocket spacing remains nearly constant as $x_l$ quadruples — $L_p = 16.70\pm 1.07\sigma$ at $x_l=0.05$ ($1.54\times$ eq, $\langle s\rangle = 5.9$ cells), $15.68\pm 0.93\sigma$ at $x_l=0.10$ ($2.04\times$ eq, $\langle s\rangle = 10.8$ cells), and $14.56\pm 1.15\sigma$ at $x_l=0.20$ ($2.54\times$ eq, $3.09\times$ shuffled, $\langle s\rangle = 19.2$ cells) — directly confirming growth of separated liquid pockets.
   - *Planar fronts & $NVT$ controls:* Independent planar liquid-glass front simulations yield $v_2 \in [0.0180, 0.1123]$ ($R^2 = 0.992\text{--}0.998$), microscopic step length $\ell_{\mathrm{cr}} \equiv v_2 \tau_{\mathrm{cr}} = 0.14\text{--}0.72\sigma$ (matching Hocky *et al.* 2014's $0.1\text{--}1\sigma$), crossover length $\ell_c = v_2 t_{99} = 45.3\text{--}76.5\sigma$, and ratio $\ell_{\mathrm{tr}}/\ell_c = 0.21\text{--}0.25$ for $(0.035, 0.155\text{--}0.170)$ — matching our two-velocity Crofton–KJMA formula. $NVT$ controls suppress expansion and slow $(0.035, 0.16)$ by $>6\times$ ($x_l = 0.0007$ at $t=6000$) and $(10^{-4}, 0.14)$ from $t_{1/2}=147.9$ to $953.2$ while keeping $n_{\mathrm{av}} = 0.90$ and $\ell_{\mathrm{tr}} = 4.64\sigma$.

3. **Exact Crofton–KJMA scaling and conditional laboratory prediction (not direct MD at lab rates).** For classical $d$-dimensional KJMA with $x_l(t_{\mathrm{tr}}) = 1-\epsilon$ ($\Lambda = \ln(1/\epsilon) = \ln 100$):
   $$L_p \equiv n_{\mathrm{act}}^{-1/d} = \beta_d \, v t_{\mathrm{tr}} = \beta_d \, \ell \, S, \qquad \ell_{\mathrm{tr}}(t_{1/2}) = \frac{k_d}{(d+1)\ln 2}\,v t_{1/2} = \gamma_d \, v t_{\mathrm{tr}},$$
   with $\beta_2 = 0.6509$, $\gamma_2 = 0.8036$ ($d=2$) and $\beta_3 = 0.7163$, $\gamma_3 = 0.8986$ ($d=3$). Applied to Ruiz-Ruiz *et al.* (2023) ultrastable TPD ($v = 0.3\,\mathrm{nm/s}, t_{\mathrm{tr}} = 1.62\times 10^4\,\mathrm{s}, \nu = 6\times 10^7\,\mathrm{m^{-2}s^{-1}}$), their headline $(\nu \cdot 1\,\mathrm{s})^{-1/2} \approx 129\,\mu\mathrm{m}$ (p. 9, repeated as "hundred microns" in Conclusions) uses an arbitrary $1\,\mathrm{s}$ window; as Ruiz-Ruiz *et al.* themselves note on p. 10, evaluating over $3000\,\mathrm{s}$ yields $\approx 2\,\mu\mathrm{m}$ (vs $\approx 1.2\,\mu\mathrm{m}$ front distance), consistent with $1.7\text{--}2.2\,\mu\mathrm{m}$ over a $3500\text{--}6000\,\mathrm{s}$ active window and our formal 2D KJMA spacing $L_p = 3.2\,\mu\mathrm{m}$, $\ell_{\mathrm{tr}} = 3.9\,\mu\mathrm{m}$ ($\ell_c = 4.9\,\mu\mathrm{m}$). For **conventional liquid-cooled glasses** ($T_f = T_g$) under generalized-VFT extrapolation (PMC5073287 Table 1, valid only near $T_g$, bracketing $\ell = v\tau_\alpha \in [3, 30]\,\mathrm{pm}$):
   - Near conventional $T_g$ ($\beta \sim 0.1\text{--}1\,\mathrm{K/s}$), $S \lesssim 30 \implies L_p < 1\,\mathrm{nm}$ (not mesoscopic).
   - Under fast-scanning / flash-DSC heating ($T_h = T_g + 30\text{--}40\,\mathrm{K}$), **fragile organic glasses** are *predicted* to enter the mesoscopic regime: **Indomethacin** ($m=89$, at $T_g+40\,\mathrm{K}$, $\beta \approx 1.1\times 10^3\,\mathrm{K/s}$, $S \approx 2.6\times 10^3$) gives $L_p \approx 5.5\text{--}55\,\mathrm{nm}$; **Toluene** (at $T_g+30\text{--}40\,\mathrm{K}$, $\beta \approx 1.4\text{--}7.8\times 10^5\,\mathrm{K/s}$, $S \approx 3.5\text{--}6.4\times 10^3$) gives $L_p \approx 7.5\text{--}138\,\mathrm{nm}$ ($14\text{--}138\,\mathrm{nm}$ at $T_g+40\,\mathrm{K}$). **Stronger Au-BMG** ($m=54$) reaches only $S \approx 43$ ($L_p < 1\,\mathrm{nm}$) at $T_g + 40\,\mathrm{K}$ and requires $T_g + 58.6\,\mathrm{K}$ ($\beta \approx 1.5\times 10^3\,\mathrm{K/s}$) just to cross $S = 180$.

**Exact scope / why `partial`:** Direct atomistic simulations here are 2D, use a single repulsive soft-disk potential, and reach cooling rates $\gamma_c \ge 3\times 10^{-5}$ (not lab cooling rates $\sim 10^{-11}\text{--}10^{-13}$ LJ units). Laboratory predictions for liquid-cooled glasses rely on 2D$\to$3D KJMA transfer, an empirical generalized-VFT extrapolation valid only within $\sim 40\text{--}50\,\mathrm{K}$ of $T_g$, and an unmeasured microscopic length $\ell = v\tau_\alpha$ for conventional glasses (bracketed over $3\text{--}30\,\mathrm{pm}$).

---

## 2. Literature Audit (Through 2026)

Every paper cited below was opened directly (PDF/XML/arXiv):

- **Hocky, Berthier & Reichman**, *J. Chem. Phys.* **141**, 224503 (2014) [`arXiv:1409.6730`]: Heated *randomly pinned* 2D 65:35 KA LJ glasses ($N=10^4, f=0\text{--}15\%$). Showed $S_4(k, \tau_{1/2}, t_w=0)$ grows with $f$ and front crossover $\xi = \ell S$ with $\ell \approx 0.1\text{--}1\sigma$. Did not compute $\xi_4$ for liquid-cooled glasses.
- **Rodríguez-Tinoco, Ràfols-Ribé, González-Silveira & Rodríguez-Viejo**, *Sci. Rep.* **6**, 35607 (2016) [`PMC5073287`]: Generalized-VFT fit $\tau_g(T; T_f) = \tau_{g0} \exp[(AT_f+B)T_0/(T-T_0)]$ (Table 1: IMC, Toluene, Au-BMG).
- **Vila-Costa, Gonzalez-Silveira, Rodríguez-Tinoco, Rodríguez-López & Rodríguez-Viejo**, *Nat. Phys.* **19**, 114 (2023) [`arXiv:2301.03506`]: Nanocalorimetry of TCTA-capped TPD glasses (including liquid-cooled TPD aged 96 h at $319\,\mathrm{K}$). Established crossover $\tau_{\mathrm{glass}}/\tau_\alpha = 180 \pm 60$ and noted conventional TPD ($-10\,\mathrm{K/min}$) crosses above $359\,\mathrm{K}$. Measured **no** length scale.
- **Ruiz-Ruiz, Vila-Costa, Bar *et al.***, *Nat. Phys.* **19**, 1509 (2023) [`arXiv:2301.08458`]: Real-time AFM/OM wrinkling of TCTA-capped *ultrastable vapor-deposited* TPD ($T_f=292\,\mathrm{K}$, $T=349\,\mathrm{K}$, $t_{\mathrm{tr}}=270\,\mathrm{min} \approx 2\times 10^6 \tau_\alpha$, $v=0.3\pm 0.1\,\mathrm{nm/s}$, $\nu=(6\pm 2)\times 10^7\,\mathrm{m^{-2}s^{-1}}$). Proposed ultrathin capped liquid-cooled layers for future work; did not measure them.
- **Herrero, Scalliet, Ediger & Berthier**, *PNAS* **120**, e2220824120 (2023) [`arXiv:2210.04775`]: 2D polydisperse soft-disk $NPT$ MD ($N=64000, 256000$) of *swap-MC ultrastable* glass ($T_i=0.035, P_i=2.31, T_a=0.10\text{--}0.20$). Discovered two-step devitrification ($v_1 < v_2$ via compressed droplets), Avrami $n \approx 4.5$, and chord length $\ell_{\mathrm{tr}}$ up to $\approx 60\sigma$ ($\ell_{\mathrm{tr}} < \ell_c$). Did not study liquid-cooled $\gamma_c$/$\gamma_h$ sweeps or $S_4(q,t)/\xi_4$.
- **Herrero, Ediger & Berthier**, *J. Chem. Phys.* **159**, 114504 (2023) [`arXiv:2304.12039`]: Propagating-front roughness in swap-MC ultrastable glasses.
- **Chacko, Landes, Biroli, Dauchot, Liu & Reichman**, *Phys. Rev. X* **14**, 031012 (2024) [`arXiv:2312.15069`]: Heating-vs-cooling asymmetry in 2D soft disks, attributing domains on heating to dynamical facilitation (not classical nucleation interfacial tension). Did not measure $\xi_4^{\mathrm{heat}}(\gamma_c, T_h)$ or lab liquid-cooled scales.
- **Berthier *et al.***, *J. Stat. Mech.* (2019) [`arXiv:1811.12837`]: Hybrid swap-MD algorithm for the same 2D polydisperse model.
- **2024–2026 searches:** Checked arXiv and web (`devitrification`, `liquid-cooled`, `four-point`, `chord length`, `rejuvenation`, `Nath & Karmakar 2025 arXiv:2512.17168` [aging down-quench], `arXiv:2611.08667` [crystal devitrification], `arXiv:2610.02426` [metallic glass $T$-jumps]). None resolves PC-016136.

---

## 3. Model, Engine, and Observables

**Model (`glass_heat.cpp`):** Exact 2D continuously polydisperse soft repulsive disks from Berthier *et al.* (2019) / Herrero *et al.* (2023):
$P(\sigma) = A\sigma^{-3}$ on $[\sigma_{\min}, \sigma_{\max}] = [0.729, 1.62]$, non-additive $\sigma_{ij} = \tfrac{1}{2}(\sigma_i+\sigma_j)(1 - 0.2|\sigma_i-\sigma_j|)$, and $C^2$-smooth shifted potential
$$V_{ij}(r) = \varepsilon\!\left[\left(\frac{\sigma_{ij}}{r}\right)^{12} + c_0 + c_2\!\left(\frac{r}{\sigma_{ij}}\right)^2 + c_4\!\left(\frac{r}{\sigma_{ij}}\right)^4\right], \quad r_c = 1.25\sigma_{ij},$$
with $c_0=-28/1.25^{12}$, $c_2=48/1.25^{14}$, $c_4=-21/1.25^{16}$, $m=\varepsilon=1$. Because finite-sample draws of $[\sigma_{\min},\sigma_{\max}]$ give $\langle\sigma\rangle = 1.0073\text{--}1.0113$, equilibrium density at $(T=0.035, P=2.31)$ is $\rho = 0.9798\text{--}0.9848$, yielding $\rho\langle\sigma\rangle^2 = 1.0020$ ($N=1024$), $1.0009$ ($N=4096$), and $0.9992$ ($N=16384$) — matching Herrero *et al.*'s $\rho_i = 1.000$ to $\le 0.2\%$.

**Integrator & Self-Tests (`./glass_heat test`):** Single-threaded C++17 with half-shell Verlet lists (`skin=0.40`), reversible 2D Martyna–Tobias–Klein isotropic $NPT$ ($\tau_T=1.0, \tau_P=3.0$) / $NVT$ integrator, and detailed-balance hybrid swap-MD (symmetric proposal $|\sigma_i-\sigma_j|\le 0.25$, $n_{\mathrm{swap}}=2.0$ per $0.1\tau$ block, strictly **disabled** during all `cool`, `heat`, and `front` runs):
- Verlet vs brute-force ($N=256$): $|\Delta\mathrm{PE}| = 1.42\times 10^{-14}$, $|\Delta\mathrm{Vir}| = 0$, $\max|\Delta\mathbf{F}| = 3.13\times 10^{-14}$.
- NVE ($dt=0.005$, 2000 steps): $\max|\Delta E|/N = 1.70\times 10^{-4}$.
- NPH ($dt=0.005$, 2000 steps): $\max|\Delta H'|/N = 2.72\times 10^{-5}$.
- NVT swap check ($N=1024, T=0.035, \rho=1.0$): $P = 2.2716$ (vs $2.31$ unnormalized, $1.6\%$; exact in $\langle\sigma\rangle$ units), swap acceptance $9.4\%$.
- Throughput: $\approx 88\text{--}90\,\mathrm{ns/(particle\cdot step)}$ at $N=4096\text{--}16384$ on 1 core.
- *Fixes incorporated:* (i) In `front` mode, thermostat degrees of freedom use $g = 2N_{\mathrm{unfrozen}}$ during slit melting ($T=0.5, dt=0.005$), yielding clean $R^2=0.992\text{--}0.998$ linear front growth. (ii) In `eq` and `heat` modes, frequent scalar-$x_l$ milestone polling (every $0.2\tau$) and early milestones $\{0.05, 0.10, 0.20, \dots\}$ plus a 16-permutation spatially shuffled null control (`Lp_shuf`) were added so every common-$x_l$ cluster diagnostic hits its target within $|\Delta x_l| \le 0.01$ (Sec. 4.6).

**Mermin–Wagner-free observables:**
- Local bond-breaking correlation $C_B^i(t) = n_i(t|0)/n_i(0)$ ($r_{ij}/\sigma_{ij} < 1.35$); binary liquid indicator $b_i(t) = \mathbf{1}[C_B^i(t) \le 0.5]$; $x_l(t) = \langle b_i(t)\rangle$; $t_{1/2}$ ($x_l=0.5$), $t_{99}$ ($x_l=0.99$). Equilibrium $\tau_B$ ($C_B=0.5$), cage-relative $\tau_{\mathrm{cr}}$ ($F_s^{\mathrm{CR}}(q_*=6.9)=e^{-1}$), and $\tau_s$ ($F_s(6.9)=e^{-1}$).
- Four-point structure factor $S_4(q, t_{1/2}) = \frac{1}{N}\langle |\sum_i (b_i - x_l) e^{i\mathbf{q}\cdot\mathbf{r}_i(0)}|^2\rangle$ on exact periodic wavevectors $\mathbf{q} = (2\pi/L_0)(m_x, m_y)$ (plus continuous $\delta C_B^i$ and cage-relative $|{\Delta\mathbf{u}}_i^{\mathrm{CR}}| > 0.22$ cross-check $S_4^{\mathrm{CR}}$). In `analyze.py` (`fit_s4`, `fit_oz`, `fit_dp`) and `fit_s4_sensitivity.py`, we fit both Ornstein–Zernike ($p=1$) and **2D Debye–Porod** ($p=1.5$, matching sharp-interface $q^{-3}$ Porod scattering in 2D):
  $$S_4(q) = s_\infty + \frac{\chi_4}{\bigl[1 + (q\xi_4)^2\bigr]^p}, \qquad s_\infty \in \{0, \mathrm{Var}(b)\},$$
  in unweighted **log-space**, unweighted **linear least squares**, and exact shell-multiplicity (`nvec`) variance-weighted log and linear least squares ($\sigma_{\ln S_4} = 1/\sqrt{n_{\mathrm{vec}}(q)}$, $\sigma_{S_4} = S_4/\sqrt{n_{\mathrm{vec}}(q)}$, with `nvec[0]=4` in the first shell $(0, 1.5\Delta q]$; Sec. 4.5).
- Real-space normalized connected correlation $g_4(r)$ ($e^{-1}$ decay length $\xi_e$ and integral length $\xi_{\mathrm{int}} = \int_0^{r_0} g_4(r)\,dr$).
- Coarse-grained grid ($a_c=1.47$, Herrero *et al.* 2023) mean chord lengths $\ell_{\mathrm{liq}}, \ell_{\mathrm{gla}}$, $\ell_{\mathrm{tr}} = \tfrac{1}{2}(\ell_{\mathrm{liq}}+\ell_{\mathrm{gla}})$ at $x_l\approx 0.5$, and 4-connected periodic liquid-pocket spacing $L_p = (n_{\mathrm{clus}}/L^2)^{-1/2}$ with mean cluster area $\langle s\rangle = N_{\mathrm{liq,cells}}/n_{\mathrm{clus}}$ and shuffled null $L_p^{\mathrm{shuf}}$ at common $x_l \in \{0.05, 0.10, 0.20\}$ (Sec. 4.6).

---

## 4. Simulation Results (`data/`)

### 4.1 Multi-Seed Equilibrium Reference ($N=4096, P=2.31$)

Values match `data/eq_summary.csv` (3-seed means and sample SDs `ddof=1`, except $T=0.100$ with $n=1$) and `data/s4_fit_sensitivity.csv` ($q_{\max} = 1.5$):

| $T$ | $n$ | $\tau_B$ | $\tau_{\mathrm{cr}}$ | $\tau_s$ | $S_4(q_0)$ | $\xi_4^{\mathrm{OZ,log}}$ | $\xi_4^{\mathrm{DP,log}}$ | $\xi_4^{\mathrm{DP,lin}}$ | $\xi_4^{\mathrm{CR,DP}}$ | $\ell_{\mathrm{liq}}$ | $\ell_{\mathrm{gla}}$ | $\ell_{\mathrm{tr}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.250 | 3 | $13.5\pm 0.2$ | 1.40 | 0.84 | 1.48 | 3.11 | $1.88\pm 0.20$ | $2.33\pm 0.19$ | 0.49 | $3.31\pm 0.02$ | 3.81 | 3.56 |
| 0.200 | 3 | $29.5\pm 0.7$ | 2.71 | 1.17 | 1.66 | 2.71 | $1.73\pm 0.10$ | $1.76\pm 0.14$ | 0.54 | $3.44\pm 0.08$ | 4.13 | 3.78 |
| 0.160 | 3 | $71.9\pm 1.9$ | 6.17 | 1.85 | 2.01 | 3.40 | $2.01\pm 0.17$ | $2.33\pm 0.20$ | 0.63 | $3.59\pm 0.03$ | 4.16 | 3.88 |
| 0.140 | 3 | $139.7\pm 11.9$ | 14.58 | 2.49 | 4.55 | 5.27 | $2.71\pm 0.27$ | $4.49\pm 0.54$ | 0.89 | $3.75\pm 0.23$ | 4.30 | 4.02 |
| 0.120 | 3 | $437.9\pm 26.9$ | 42.67 | 4.65 | 6.31 | 5.90 | $2.90\pm 0.29$ | $4.62\pm 0.39$ | 1.32 | $4.38\pm 0.21$ | 4.71 | 4.55 |
| 0.110 | 3 | $1246.6\pm 256.3$ | 168.37 | 9.85 | 5.99 | 7.53 | $3.59\pm 0.31$ | $3.20\pm 0.16$ | 2.06 | $4.55\pm 0.24$ | 4.82 | 4.68 |
| 0.100 | 1 | 5494.5 | 1241.99 | 51.32 | 16.81 | capped | $5.22\pm 1.03$ | $8.69\pm 0.93$ | 3.10 | 5.66 | 5.74 | 5.70 |

### 4.2 Conventionally Liquid-Cooled Glasses (Zero Swaps, $N=4096, P=2.31$)

Moynihan fictive temperatures from cooling logs (`data/cooling_Tf.csv`):

| $\gamma_c$ | $n$ | $T_f(\rho)$ | $T_f(\mathrm{PE})$ | $\rho(0.035)$ | $\mathrm{PE}/N(0.035)$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | 3 | $0.185\pm 0.016$ | $0.160\pm 0.000$ | 0.95092 | 0.19147 |
| $10^{-3}$ | 3 | $0.128\pm 0.015$ | $0.120\pm 0.006$ | 0.95869 | 0.18996 |
| $10^{-4}$ | 3 | $0.106\pm 0.010$ | $0.112\pm 0.010$ | 0.96265 | 0.18749 |
| $3\times 10^{-5}$ | 1 | 0.101 | 0.097 | 0.96449 | 0.18624 |

**Table 4.2a — Isothermal heating jumps (`data/liquid_cooled_heat.csv`):** `s0` = unsubtracted log OZ, `sub` = $\mathrm{Var}(b)$-subtracted log OZ ($q_{\max}=1.5$). Across all 14 state points, $S_B = 6.4\text{--}9.4$ ($t_{1/2}/\tau_B^{\mathrm{eq}} = 0.62\text{--}1.26$), $n_{\mathrm{av}} = 0.92\text{--}1.39$, $\ell_{\mathrm{tr}} = 3.76\text{--}4.98\sigma$, and $\ell_{\mathrm{tr}}/\ell_{\mathrm{tr}}^{\mathrm{eq}} = 0.93\text{--}1.06$:

| $\gamma_c$ | $T_h$ | $n$ | $t_{1/2}$ | $t_{99}$ | $S_B$ | $n_{\mathrm{av}}$ | $\xi_4^{\mathrm{OZ,s0}}$ | $\xi_4^{\mathrm{OZ,sub}}$ | $\ell_{\mathrm{liq}}$ | $\ell_{\mathrm{gla}}$ | $\ell_{\mathrm{tr}}$ ($\times$eq) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | 0.14 | 3 | 108.2 | 993.6 | 7.1 | 1.04 | 2.55 | 4.88 | 4.00 | 4.41 | 4.21 (1.04) |
| $10^{-2}$ | 0.12 | 3 | 269.6 | 3425.6 | 7.8 | 0.92 | 2.56 | 4.37 | 3.96 | 4.51 | 4.24 (0.93) |
| $10^{-3}$ | 0.14 | 3 | 120.2 | 980.1 | 7.0 | 1.12 | 1.99 | 4.38 | 3.90 | 4.39 | 4.15 (1.03) |
| $10^{-3}$ | 0.12 | 3 | 341.4 | 3226.7 | 7.4 | 1.04 | 2.31 | 4.20 | 4.51 | 4.01 | 4.26 (0.94) |
| $10^{-4}$ | 0.20 | 1 | 27.2 | 187.8 | 6.4 | 1.24 | 1.42 | 2.84 | 3.66 | 4.03 | 3.84 (1.01) |
| $10^{-4}$ | 0.16 | 1 | 64.3 | 548.4 | 7.6 | 1.25 | 1.80 | 3.67 | 3.52 | 4.01 | 3.76 (0.97) |
| $10^{-4}$ | 0.14 | 3 | 143.0 | 1066.7 | 7.6 | 1.25 | 3.16 | 8.48 | 4.17 | 4.37 | 4.27 (1.06) |
| $10^{-4}$ | 0.12 | 3 | 463.4 | 3282.0 | 7.5 | 1.19 | 2.79 | 4.68 | 4.30 | 4.43 | 4.36 (0.96) |
| $10^{-4}$ | 0.11 | 1 | 1004.2 | 11717.0 | 9.4 | 0.94 | 4.58 | 10.37 | 4.62 | 5.00 | 4.81 (1.03) |
| $3\times 10^{-5}$ | 0.20 | 1 | 27.4 | 231.2 | 7.8 | 1.19 | 2.09 | 6.06 | 3.53 | 4.33 | 3.93 (1.04) |
| $3\times 10^{-5}$ | 0.16 | 1 | 71.8 | 521.6 | 7.3 | 1.36 | 1.77 | 3.23 | 3.89 | 4.04 | 3.97 (1.02) |
| $3\times 10^{-5}$ | 0.14 | 1 | 175.5 | 1090.3 | 7.8 | 1.39 | 2.82 | 5.19 | 4.50 | 3.72 | 4.11 (1.02) |
| $3\times 10^{-5}$ | 0.12 | 1 | 442.1 | 3622.4 | 8.3 | 1.18 | 3.44 | 11.71 | 4.13 | 4.53 | 4.33 (0.95) |
| $3\times 10^{-5}$ | 0.11 | 1 | 1147.2 | 8621.2 | 6.9 | 1.23 | 3.43 | 7.01 | 6.18 | 3.78 | 4.98 (1.06) |

**Table 4.2b — Linear heating ramps (`data/liquid_cooled_ramps.csv`, $N=4096$, $n=1$ per pair, $\gamma_h/\gamma_c \in [0.1, 100]$):**

| $\gamma_c$ | $\gamma_h$ | $\gamma_h/\gamma_c$ | $T_{1/2}$ | $T_{\mathrm{eq}}$ | $t_{1/2}$ | $S_B$* | $n_{\mathrm{av}}^{\mathrm{app}}$ | $\xi_4^{\mathrm{OZ,s0}}$ | $\xi_4^{\mathrm{OZ,sub}}$ | $\ell_{\mathrm{tr}}$ ($\times$eq) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-3}$ | $10^{-2}$ | 10 | 0.295 | 0.25 | 26.0 | — | 4.93 | 1.41 | 2.91 | 3.80 (1.07) |
| $10^{-3}$ | $10^{-3}$ | 1 | 0.189 | 0.20 | 154.1 | 8.2 | 6.21 | 1.92 | 3.52 | 4.13 (1.09) |
| $10^{-3}$ | $10^{-4}$ | 0.1 | 0.137 | 0.14 | 1018.5 | 10.3 | 6.54 | 5.37 | 10.43 | 4.88 (1.21) |
| $10^{-4}$ | $10^{-2}$ | 100 | 0.300 | 0.25 | 26.5 | — | 5.03 | 1.37 | 3.08 | 3.84 (1.08) |
| $10^{-4}$ | $10^{-3}$ | 10 | 0.190 | 0.20 | 154.6 | 8.4 | 6.26 | 2.80 | 5.07 | 4.13 (1.09) |
| $10^{-4}$ | $10^{-4}$ | 1 | 0.138 | 0.14 | 1028.4 | 10.5 | 7.83 | 2.33 | 3.86 | 4.31 (1.07) |

\*On linear ramps starting at $T=0.035$, $t_{99}$ includes the entire low-$T$ warmup before $T_{1/2}$, and fitting the isothermal Avrami form $\ln[-\ln(1-x_l)]$ vs $\ln t$ yields large apparent exponents $n_{\mathrm{av}}^{\mathrm{app}} = 4.93\text{--}7.83$ because $\tau_B(T(t))^{-1}$ rises steeply with $T(t)$ (non-isothermal thermal acceleration, not nucleation-and-growth). Chord lengths stay $\ell_{\mathrm{tr}} = 3.80\text{--}4.88\sigma$ ($\ell_{\mathrm{tr}}/\ell_{\mathrm{tr}}^{\mathrm{eq}} = 1.07\text{--}1.21$ against the nearest tabulated $T_{\mathrm{eq}}$), and faster heating ramps drive $T_{1/2}$ higher and yield *smaller* lengths.

### 4.3 Deep-Glass Stability Bridge & Planar Front Crossover ($N=4096, P=2.31$, Zero Swaps on Heating)

Values match `data/swap_bridge_heat.csv` and `data/s4_fit_sensitivity.csv`. The legacy `Lp_05` column from `swap_bridge_heat.csv` (which sampled mismatched $x_l \in [0.02, 0.39]$) is removed from this table and replaced by the matched common-$x_l$ measurements in Sec. 4.6 (`data/pocket_spacing_matched.csv`).

| $(T_f, T_h)$ | $n$ | $t_{1/2}$ | $t_{99}$ | $t_{99}/t_{1/2}$ | $S_B$ | $S_{\mathrm{cr}}$ | $n_{\mathrm{av}}$ | $S_4(q_0)$ | $\xi_4^{\mathrm{DP,log}}$ | $\xi_4^{\mathrm{DP,lin}}$ | $\xi_e$ | $\ell_{\mathrm{tr}}$ ($\times$eq) | $v_2$ ($R^2$) | $\ell_c$ | $\ell_{\mathrm{tr}}/\ell_c$ | $\ell_{\mathrm{cr}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (0.100, 0.14) | 1 | 174.7 | 961.5 | 5.50 | 6.9 | 66.0 | 1.38 | 6.32 | $3.11\pm 0.39$ | $4.90\pm 0.45$ | — | 4.52 (1.12) | — | — | — | — |
| (0.085, 0.16) | 2 | 95.4 | 505.7 | 5.30 | 7.0 | 81.9 | 1.56 | 5.39 | $3.55\pm 0.28$ | $3.40\pm 0.30$ | 0.78 | 4.35 (1.12) | — | — | — | — |
| (0.085, 0.14) | 2 | 226.2 | 1155.7 | 5.11 | 8.3 | 79.3 | 1.40 | 9.25 | $4.33\pm 0.39$ | $5.52\pm 0.26$ | 1.12 | 4.69 (1.17) | — | — | — | — |
| (0.070, 0.20) | 2 | 35.9 | 197.4 | 5.49 | 6.7 | 72.9 | 1.41 | 3.98 | $2.64\pm 0.29$ | $3.76\pm 0.31$ | — | 4.02 (1.06) | — | — | — | — |
| (0.070, 0.16) | 2 | 135.1 | 572.6 | 4.24 | 8.0 | 92.8 | 1.81 | 9.30 | $4.42\pm 0.26$ | $4.43\pm 0.11$ | 1.27 | 4.77 (1.23) | — | — | — | — |
| **(0.070, 0.14)** | 2 | 570.9 | 1552.3 | **2.72** | **11.1** | **106.5** | **2.24** | 23.76 | $14.58\pm 5.75$ | $8.86\pm 0.65$ | **3.98** | **9.09 (2.26)** | 0.0493 (0.992) | 76.5 | 0.119 | 0.72 |
| (0.055, 0.20) | 2 | 39.8 | 214.1 | 5.37 | 7.3 | 79.1 | 1.63 | 3.51 | $2.24\pm 0.14$ | $2.94\pm 0.18$ | — | 4.06 (1.07) | — | — | — | — |
| **(0.055, 0.16)** | 2 | 329.7 | 809.8 | **2.46** | **11.3** | **131.2** | **2.54** | 38.38 | $20.01\pm 11.24$ | capped† | **4.26** | **6.81 (1.76)** | 0.0769 (0.996) | 62.3 | 0.109 | 0.47 |
| **(0.055, 0.14)** | 1 | 2111.1 | 3703.1 | **1.75** | **26.5** | **254.0** | **3.32** | 55.44 | capped† | capped† | **8.44** | **12.46 (3.10)** | — | — | — | — |
| (0.035, 0.25) | 2 | 19.5 | 112.8 | 5.80 | 8.4 | 80.8 | 1.65 | 1.50 | $2.29\pm 0.32$ | $2.08\pm 0.53$ | — | 3.96 (1.11) | — | — | — | — |
| (0.035, 0.20) | 3 | 51.5 | 230.6 | 4.48 | 7.8 | 85.2 | 1.74 | 6.69 | $3.60\pm 0.26$ | $4.04\pm 0.12$ | 1.06 | 4.60 (1.21) | — | — | — | — |
| **(0.035, 0.18)** | 2 | 167.9 | 461.3 | **2.75** | **10.0** | **112.8** | **2.28** | 27.46 | $17.95\pm 6.82$ | capped† | **2.85** | **7.14 (1.86)** | 0.1123 (0.996) | 51.8 | 0.138 | 0.46 |
| **(0.035, 0.17)** | 3 | 371.9 | 800.7 | **2.15** | **13.9** | **159.4** | **2.57** | 41.25 | capped† | capped† | **6.42** | **9.50 (2.46)** | 0.0566 (0.997) | 45.3 | 0.209 | 0.28 |
| **(0.035, 0.16)** | 3 | 1059.9 | 1715.9 | **1.62** | **23.9** | **278.0** | **2.76** | 61.88 | capped† | capped† | **9.40** | **12.54 (3.23)** | 0.0298 (0.994) | 51.0 | 0.246 | 0.18 |
| **(0.035, 0.155)** | 1 | 2064.2 | 2874.2 | **1.39** | **33.9** | **375.6** | **5.37** | 56.04 | capped† | capped† | **8.28** | **12.13 (3.10)** | 0.0180 (0.998) | 51.7 | 0.235 | 0.14 |

†At $N=4096$ ($L\approx 64\sigma$, $q_0=0.118$), $S_4(q)$ rises steeply to $q_0$, so DP fits either hit the parameter bound ($\xi_4 = 200$ or $\chi_4 = 10^6$) or carry large 38–56% formal SEs (`(0.070,0.14)`, `(0.055,0.16)`, `(0.035,0.18)`). All three crossover states and the deep $(0.035, 0.16\text{--}0.17)$ states are resolved cleanly at $N=16384$ ($q_0=0.059$) in Tables 4.4–4.5. Front runs had `half_diff` (slope drift between fit halves) of `0.045, 0.252, 0.115, 0.017, 0.065, 0.174` respectively.

**Key observation (non-monotonicity vs temperature):** In this high-$T_h$ MD window ($T_h \ge 0.14 \gg T_f$), $S_B$ and $\xi_4^{\mathrm{heat}}$ **increase as $T_h$ decreases** (approaching $T_g$), opposite to the generalized-VFT behavior very close to $T_g$ (Sec. 5) where $S(T_h; T_f)$ initially *increases* with $T_h$ above $T_f$. Thus $S(T_h; T_f)$ must peak at an intermediate $T_h^*$ between $T_f$ and the high-$T$ fluid regime.

### 4.4 Convergence and Control Tables (`data/convergence_checks.csv`)

| Check | Run | $t_{1/2}$ | $t_{99}$ | $n_{\mathrm{av}}$ | $q_0$ | $S_4(q_0)$ | $\xi_4^{\mathrm{DP,log}}$ | $\xi_4^{\mathrm{DP,lin}}$ | $\xi_e$ | $\ell_{\mathrm{liq}}$ | $\ell_{\mathrm{gla}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Size ($T_f=0.035, T_h=0.16$) | $N=1024$ | 639.4 | 1174.8 | 3.29 | 0.235 | 17.58 | capped | capped | 5.32 | 8.38 | 8.22 |
| Size ($T_f=0.035, T_h=0.16$) | $N=4096$ s1 | 1061.0 | 1694.8 | 2.50 | 0.118 | 72.79 | capped | capped | 11.26 | 13.91 | 13.51 |
| **Size ($T_f=0.035, T_h=0.16$)** | **$N=16384$ (orig)** | **667.2** | **1304.9** | **3.20** | **0.059** | **93.87** | **$14.66\pm 2.63$** | **$10.75\pm 0.73$** | **8.27** | **9.98** | **9.96** |
| Size ($T_f=0.035, T_h=0.17$) | $N=4096$ s1 | 318.0 | 740.1 | 2.28 | 0.118 | 63.63 | capped | capped | 10.00 | 9.53 | 9.11 |
| **Size ($T_f=0.035, T_h=0.17$)** | **$N=16384$ (orig)** | **269.6** | **616.3** | **2.79** | **0.059** | **32.50** (pk 45.5@0.105) | **$9.62\pm 1.45$** | **$6.10\pm 0.96$** | **3.92** | **6.94** | **6.65** |
| Size ($\gamma_c=10^{-3}, T_h=0.14$) | $N=1024$ | 130.7 | 1149.8 | 1.06 | 0.231 | 1.81 | — | — | — | 3.76 | 3.98 |
| Size ($\gamma_c=10^{-3}, T_h=0.14$) | $N=4096$ s11 | 123.4 | 1011.8 | 1.13 | 0.116 | 10.19 | — | — | 0.79 | 3.99 | 4.56 |
| **Size ($\gamma_c=10^{-3}, T_h=0.14$)** | **$N=16384$ (orig)** | **124.9** | **1000.9** | **1.19** | **0.058** | **6.23** | **$2.11\pm 0.27$** | **$3.28\pm 0.75$** | — | **3.91** | **4.44** |
| $dt$ ($T_f=0.035, T_h=0.16$) | 0.005 / 0.010 / 0.020 | 977.6 / 1061.0 / 1036.4 | 1643.6 / 1694.8 / 1646.4 | 3.58 / 2.50 / 4.25 | 0.118 | 46.8 / 72.8 / 62.2 | capped | capped | 7.62 / 11.26 / 8.54 | 11.86 / 13.91 / 12.18 | 11.48 / 13.51 / 11.01 |
| $dt$ ($\gamma_c=10^{-4}, T_h=0.14$) | 0.005 / 0.010 / 0.020 | 120.2 / 147.9 / 153.4 | 951.5 / 1101.0 / 1072.0 | 1.25 / 1.21 / 1.26 | 0.116 | 1.68 / 7.47 / 3.60 | — | — | — | 3.88 / 4.04 / 4.06 | 4.15 / 4.47 / 4.57 |
| Ensemble ($\gamma_c=10^{-4}, T_h=0.14$) | NVT | 953.2 | $>3000$ | 0.90 | 0.116 | 5.29 | — | — | 0.82 | 4.54 | 4.73 |
| Ensemble ($T_f=0.035, T_h=0.16$) | NVT | $>6000$ | $>6000$ | — | — | — | — | — | — | — | ($x_l=0.0007$) |
| $C_B$ thresh ($0.035, 0.16$) | 0.3 / 0.5 / 0.7 | 1550 / 1061 / 1299 | 3099 / 1695 / 1859 | 5.23 / 2.50 / 0.40\* | 0.118 | 29.5 / 72.8 / 39.5 | capped | capped | 2.24 / 11.26 / 6.82 | 5.90 / 13.91 / 11.75 | 5.31 / 13.51 / 11.27 |

\*At $C_B^{\mathrm{th}}=0.7$, transient thermal bond-breaking peaks at $x_l=0.096$ at $t=3.59$ (falling through $0.069$ at $t=4.63$ and $0.043$ at $t=5.36$ to $0.012$ at $t=6.52$), contaminating the $[0.05, 0.95]$ Avrami fit window.

**Coarse-graining grid ($a_c$) sensitivity (`data/grid_sensitivity.json`):** For `N=16384 (0.035, 0.16)` vs `(1e-3, 0.14)`, absolute $\ell_{\mathrm{tr}}$ depends strongly on $a_c$ ($a_c=1.10$: $5.33$ vs $2.96\sigma$, ratio $1.80\times$; $a_c=1.47$: $9.97$ vs $4.17\sigma$, $2.39\times$; $a_c=2.00$: $14.22$ vs $5.59\sigma$, $2.54\times$), because small $a_c$ fragments droplets and leaves empty cells ($x_l^{\mathrm{grid}}=0.46$). Hence the grid-free $S_4(q)$ lengths (Sec. 4.5) and $g_4(r)$ $\xi_e, \xi_{\mathrm{int}}$ are our primary length-scale metrics.

### 4.5 Four-Point $S_4(q)$ Fit-Sensitivity Analysis & Multi-Seed $N=16384$ Verification (`fit_s4_sensitivity.py`)

All headline Debye–Porod ($p=1.5, +\mathrm{Var}(b)$) and Ornstein–Zernike ($p=1.0, +\mathrm{Var}(b)$) fits are computed reproducibly by `analyze.py` (`fit_s4`, `fit_dp`, `fit_oz`) and `fit_s4_sensitivity.py` across both the original `data/s4_profiles.json` and the new multi-seed $N=16384$ dataset `data/n16384_multiseed_s4.json` (full 36-row table in `data/s4_fit_sensitivity.csv`, $q_{\max}=1.5$):

| Dataset / Run | $n$ | $S_4(q_0)$ (pk) | Log DP ($p=1.5$) | Lin DP ($p=1.5$) | `nvec`-wt Log / Lin DP | Lin OZ ($p=1.0$) | CR Log / Lin DP | Ratio to eq (logDP / linDP / wLinDP) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| *Original `s4_profiles.json`:* | | | | | | | | |
| `eq T=0.140` ($N=4096$) | 3 | 4.55 | $2.71\pm 0.27$ | $4.49\pm 0.54$ | $2.49 / 2.49$ | $7.53\pm 1.05$ | 0.89 / 1.63 | 1.00 / 1.00 / 1.00 |
| `eq T=0.160` ($N=4096$) | 3 | 2.01 | $2.01\pm 0.17$ | $2.33\pm 0.20$ | $1.80 / 1.75$ | $3.41\pm 0.32$ | 0.63 / 0.73 | 1.00 / 1.00 / 1.00 |
| `lc gc=1e-3, Th=0.14` ($N=16384$) | 1 | 6.23 | $2.11\pm 0.27$ | $3.28\pm 0.75$ | $2.13 / 1.84$ | $11.19\pm 3.14$† | 1.23 / 1.44 | 0.78 / 0.73 / **0.74** |
| `swap Tf=0.035, Th=0.17` ($N=16384$) | 1 | 32.5 (45.5) | $9.62\pm 1.45$ | $6.10\pm 0.96$ | $10.68 / 10.81$ | $8.76\pm 1.88$ | 5.52 / 5.35 | **4.96 / 2.79 / 6.21** |
| `swap Tf=0.035, Th=0.16` ($N=16384$) | 1 | 93.9 | $14.66\pm 2.63$ | $10.75\pm 0.73$ | $16.76 / 21.62$ | $20.22\pm 2.89$ | 8.11 / 11.46 | **7.30 / 4.62 / 12.35** |
| *New multi-seed $N=16384$ (`n16384_multiseed_s4.json`):* | | | | | | | | |
| `eq T=0.140` ($N=16384$) | 3 | 2.52 (2.97) | $2.05\pm 0.11$ | $2.15\pm 0.16$ | $1.97 / 1.99$ | $3.00\pm 0.26$ | 0.84 / 1.20 | 1.00 / 1.00 / 1.00 |
| `eq T=0.160` ($N=16384$) | 3 | 2.78 | $1.88\pm 0.13$ | $2.43\pm 0.23$ | $1.60 / 1.60$ | $3.63\pm 0.34$ | 0.74 / 0.85 | 1.00 / 1.00 / 1.00 |
| **`lc gc=1e-3, Th=0.14` ($N=16384$)** | **3** | **3.05 (3.86)** | **$2.10\pm 0.10$** | **$2.36\pm 0.21$** | **$1.99 / 1.95$** | **$3.39\pm 0.33$** | **0.77 / 1.05** | **1.02 / 1.10 / 0.98** |
| **`lc gc=1e-4, Th=0.14` ($N=16384$)** | **2** | **4.06 (5.56)** | **$2.58\pm 0.16$** | **$3.03\pm 0.29$** | **$2.41 / 2.37$** | **$4.34\pm 0.48$** | **1.49 / 2.39** | **1.25 / 1.41 / 1.20** |
| **`swap Tf=0.070, Th=0.14` ($N=16384$)** | **2** | **46.02** | **$8.22\pm 0.73$** | **$8.71\pm 0.69$** | **$8.85 / 9.18$** | **$14.67\pm 1.59$** | **5.68 / 7.79** | **4.00 / 4.06 / 4.63** |
| **`swap Tf=0.055, Th=0.16` ($N=16384$)** | **2** | **21.3 (21.5)** | **$6.58\pm 0.41$** | **$4.93\pm 0.29$** | **$7.34 / 7.38$** | **$7.14\pm 0.69$** | **5.25 / 5.41** | **3.49 / 2.03 / 4.61** |
| **`swap Tf=0.035, Th=0.18` ($N=16384$)** | **3** | **17.5 (21.4)** | **$6.65\pm 0.40$** | **$4.90\pm 0.43$** | **$7.33 / 7.01$** | **$6.99\pm 0.90$** | **4.15 / 4.63** | **3.68 / 2.34 / 4.23** |
| **`swap Tf=0.035, Th=0.17` ($N=16384$)** | **3** | **37.93** | **$9.18\pm 0.84$** | **$6.26\pm 0.25$** | **$10.68 / 10.49$** | **$9.47\pm 0.76$** | **5.98 / 6.21** | **4.98 / 2.76 / 6.44** |
| **`swap Tf=0.035, Th=0.16` ($N=16384$)** | **3** | **58.7 (59.5)** | **$13.01\pm 2.36$** | **$6.67\pm 0.63$** | **$17.81 / 16.42$** | **$9.88\pm 1.46$** | **8.06 / 7.73** | **6.90 / 2.74 / 10.25** |

†Single-seed 4-mode $q_0$ outlier (`S_4(q_0)=6.23`, $R^2=0.669$, ratio $1.49\times$ eq); `nvec`-weighted linear OZ collapses to $2.75\pm 0.47\sigma$ vs eq $5.45\pm 1.41\sigma$ ($0.50\times$). Log OZ values are in `data/s4_fit_sensitivity.csv` (e.g., `eq_N16384 T=0.14`: $3.16\pm 0.25$, `lc 1e-3`: $3.30\pm 0.21$, `lc 1e-4`: $4.30\pm 0.36$; capped for deep `0.035, 0.16`).

**Which comparisons with equilibrium survive fit choices, and which do not?**
1. *Liquid-cooled `gc=1e-3, Th=0.14` ($N=16384$) vs equilibrium `T=0.140`:* On the original single-seed profile (`s4_profiles.json`), staying below equilibrium survives log DP ($0.78\times$), linear DP ($0.73\times$), log OZ ($0.62\times$), unsubtracted linear OZ ($3.91$ vs $5.32\sigma$, $0.73\times$), and all four `nvec`-weighted fits (`wLogDP` $2.13\pm 0.21$ vs $2.49\pm 0.27\sigma$ [$0.85\times$], `wLinDP` $1.84\pm 0.20$ vs $2.49\pm 0.31\sigma$ [$0.74\times$], `wLogOZ` $3.40\pm 0.59$ vs $5.27\pm 1.11\sigma$ [$0.65\times$], `wLinOZ` $2.75\pm 0.47$ vs $5.45\pm 1.41\sigma$ [$0.50\times$]), **but does not survive unweighted linear OZ with $+\mathrm{Var}(b)$** ($11.19\pm 3.14\sigma$ vs $7.53\pm 1.05\sigma$, $R^2=0.669$). That outlier comes from a single noisy 4-mode lowest-$q$ shell (`nvec[0]=4`: `{(1,0),(0,1),(1,1),(-1,1)}` inside $(0, 1.5\Delta q]$, $S_4(q_0=0.058)=6.23$ vs $1.0\text{--}2.3$ at $q\in[0.10, 0.44]$); dropping $q_0$ collapses unweighted linear OZ to $2.10\pm 0.37\sigma$ (vs eq $3.15\pm 0.37\sigma$). In the **3-seed $N=16384$ verification**, this noise averages out and `gc=1e-3, Th=0.14` matches $N=16384$ equilibrium across **every unweighted and `nvec`-weighted fit** ($1.02\times$ log DP, $1.10\times$ lin DP, $1.04\times$ log OZ, $1.13\times$ lin OZ, $1.01\times$ `wLogDP`, $0.98\times$ `wLinDP`, $0.97\times$ `wLinOZ`; cage-relative $0.87\text{--}0.91\times$). A decade slower cooling (`gc=1e-4, Th=0.14`, 2 seeds at $N=16384$) also stays strictly microscopic across all fits ($2.37\text{--}4.39\sigma$, $1.20\text{--}1.45\times$ eq).
2. *Deep swap-equilibrated glass `(Tf=0.035, Th=0.16)` and `(0.035, 0.17)` ($N=16384$) vs equilibrium:* Strong enhancement over equilibrium **survives every finite fit choice** — $4.6\text{--}7.3\times$ unweighted ($9.3\text{--}12.3\times$ `nvec`-weighted DP) on the original profile and $2.7\text{--}6.9\times$ unweighted ($10.3\text{--}11.1\times$ `nvec`-weighted DP) in the 3-seed verification for $T_h=0.16$, and $2.7\text{--}5.0\times$ unweighted ($6.0\text{--}6.5\times$ `nvec`-weighted DP) for $T_h=0.17$ (cage-relative $S_4^{\mathrm{CR}}$ enhancement $7.9\text{--}23.2\times$). Moreover, weighting by exact shell multiplicity `nvec` **eliminates the log-vs-linear DP discrepancy**: across all 9 multi-seed $N=16384$ groups, `wLogDP` and `wLinDP` agree within **$0\text{--}8\%$** (confirming the $1.4\text{--}1.95\times$ unweighted gap came from unweighted linear least squares overweighting the low-multiplicity $q_0$ shell), while OZ ($p=1$) hits the cap $500\sigma$ in log and `nvec`-weighted fits at $T_h=0.16$ because sharp-interface domains decay faster ($q^{-3}$) than $q^{-2}$.
3. *Crossover states (`(0.070,0.14)`, `(0.055,0.16)`, `(0.035,0.18)`):* At $N=4096$, quantitative $\xi_4$ fits do **not** survive fit choices robustly (`linDP` caps for two of the three and `logDP` has 38–56% SEs). Resolving all three states at **$N=16384$** (2–3 seeds each) eliminates capping across all four fits and confirms a robust $2.0\text{--}4.9\times$ enhancement over equilibrium across log DP, linear DP, and linear OZ (cage-relative $6.4\text{--}7.7\times$).
4. *$q_{\max}$ sensitivity (`s4_fit_sensitivity.json`):* Over $q_{\max} \in [0.7, 2.0]$, both `logDP` and `linDP` are flat within $\le 10\%$ for all multi-seed $N=16384$ profiles.

### 4.6 Corrected Pocket-Spacing Measurements at Common Liquid Fractions ($x_l = 0.05, 0.10, 0.20$)

In the original CSVs, the column `Lp_05` actually sampled liquid fractions spanning $x_l \in [0.02, 0.39]$ (equilibrium runs lacked $0.05/0.10$ milestones and recorded $x_l \approx 0.21$, while sharp deep-glass jumps overshot to $x_l = 0.283$ at $N=16384$ and $0.392$ at $T_h=0.17$ due to a coarse `max_lin_gap = 500` step cap). We fixed the milestone triggering in `glass_heat.cpp`, added a 16-permutation spatially shuffled null control $L_p^{\mathrm{shuf}}$ (identical particle positions and $C_B^i$ values, zero spatial correlation), and recomputed $L_p$ and mean cluster area $\langle s\rangle$ (in $a_c=1.47$ grid cells) at strictly matched $x_l = 0.05$ ($0.050\text{--}0.054$), $0.10$ ($0.100\text{--}0.108$), and $0.20$ ($0.200\text{--}0.210$) across 43 groups (`run_revision_checks.py`, full table in `data/pocket_spacing_matched.csv`):

| Group | $N$ | $n$ | $x_l \approx 0.05$: $L_p$ ($L_p^{\mathrm{shuf}}$, $\times$eq, $\langle s\rangle$) | $x_l \approx 0.10$: $L_p$ ($\times$eq, $\langle s\rangle$) | $x_l \approx 0.20$: $L_p$ ($\times$eq, $\langle s\rangle$) |
|---|---:|---:|---|---|---|
| `eq T=0.250..0.110` (range) | 4096 | 3 ea | $9.68\text{--}11.96\sigma$ ($10.4\text{--}11.4$, $1.00\times$, $1.05\text{--}1.53$) | $6.86\text{--}8.37\sigma$ ($1.00\times$, $1.19\text{--}2.00$) | $5.23\text{--}6.70\sigma$ ($1.00\times$, $1.74\text{--}3.16$) |
| `lc_iso` ($\gamma_c=10^{-2}\text{--}10^{-4}$, 9 pts) | 4096 | 2–3 | $9.27\text{--}11.00\sigma$ ($10.5\text{--}11.3$, $0.89\text{--}0.98\times$, $1.16\text{--}1.64$) | $6.79\text{--}8.51\sigma$ ($0.90\text{--}1.10\times$, $1.47\text{--}2.27$) | $5.88\text{--}6.48\sigma$ ($0.99\text{--}1.08\times$, $2.35\text{--}2.88$) |
| `lc_ramp` ($\gamma_h/\gamma_c \in [0.1,100]$, 6 pts) | 4096 | 2 ea | $9.55\text{--}11.59\sigma$ ($10.6\text{--}11.4$, $0.96\text{--}1.09\times$, $1.20\text{--}1.86$) | $6.82\text{--}8.34\sigma$ ($0.99\text{--}1.10\times$, $1.43\text{--}2.13$) | $5.38\text{--}7.04\sigma$ ($1.03\text{--}1.17\times$, $2.07\text{--}3.64$) |
| `swap (0.100, 0.14)` (below $S_c$) | 4096 | 2 | $10.77\sigma$ ($11.60$, $0.98\times$, $1.24$) | $7.55\sigma$ ($1.00\times$, $1.67$) | $6.47\sigma$ ($1.07\times$, $2.72$) |
| `swap (0.055, 0.14)` (deep) | 4096 | 1 | $14.77\sigma$ ($11.13$, $1.35\times$, $4.30$) | $14.45\sigma$ ($1.91\times$, $9.05$) | $13.51\sigma$ ($2.24\times$, $16.04$) |
| `swap (0.035, 0.16)` (deep) | 4096 | 2 | $16.60\sigma$ ($10.35$, $1.57\times$, $5.81$) | $14.86\sigma$ ($2.00\times$, $9.75$) | $13.48\sigma$ ($2.28\times$, $15.93$) |
| `eq T=0.140` | 16384 | 3 | $10.88\pm 0.00\sigma$ ($11.11$, $1.00\times$, $1.21$) | $7.56\pm 0.11\sigma$ ($1.00\times$, $1.46$) | $5.94\pm 0.05\sigma$ ($1.00\times$, $2.24$) |
| `eq T=0.160` | 16384 | 3 | $10.87\pm 0.41\sigma$ ($11.23$, $1.00\times$, $1.12$) | $7.67\pm 0.13\sigma$ ($1.00\times$, $1.43$) | $5.73\pm 0.13\sigma$ ($1.00\times$, $2.02$) |
| **`lc gc=1e-3, Th=0.14`** | **16384** | **3** | **$10.47\pm 0.16\sigma$ ($10.77$, $0.96\times$, $1.33$)** | **$7.61\pm 0.09\sigma$ ($1.01\times$, $1.66$)** | **$6.17\pm 0.14\sigma$ ($1.04\times$, $2.62$)** |
| **`lc gc=1e-4, Th=0.14`** | **16384** | **2** | **$10.56\pm 0.08\sigma$ ($10.73$, $0.97\times$, $1.45$)** | **$7.48\pm 0.11\sigma$ ($0.99\times$, $1.70$)** | **$6.26\pm 0.04\sigma$ ($1.05\times$, $2.75$)** |
| `swap (0.070, 0.14)` (crossover) | 16384 | 2 | $12.28\pm 0.38\sigma$ ($10.91$, $1.13\times$, $2.73$) | $10.85\pm 0.16\sigma$ ($1.43\times$, $4.46$) | $9.73\pm 0.23\sigma$ ($1.64\times$, $7.86$) |
| `swap (0.055, 0.16)` (crossover) | 16384 | 2 | $12.36\pm 0.46\sigma$ ($10.91$, $1.14\times$, $2.83$) | $10.27\pm 0.04\sigma$ ($1.34\times$, $4.18$) | $9.63\pm 1.01\sigma$ ($1.68\times$, $8.02$) |
| `swap (0.035, 0.18)` (crossover) | 16384 | 3 | $11.70\pm 0.96\sigma$ ($10.68$, $1.12\times$, $2.45$) | $9.58\pm 0.64\sigma$ ($1.28\times$, $3.69$) | $8.49\pm 0.41\sigma$ ($1.49\times$, $5.99$) |
| **`swap (0.035, 0.17)`** | **16384** | **3** | **$13.17\pm 0.59\sigma$ ($10.44$, $1.25\times$, $3.46$)** | **$12.02\pm 0.28\sigma$ ($1.61\times$, $6.12$)** | **$10.93\pm 0.30\sigma$ ($1.89\times$, $10.47$)** |
| **`swap (0.035, 0.16)`** | **16384** | **3** | **$16.70\pm 1.07\sigma$ ($10.40$, $1.54\times$, $5.88$)** | **$15.68\pm 0.93\sigma$ ($2.04\times$, $10.81$)** | **$14.56\pm 1.15\sigma$ ($2.54\times$, $19.23$)** |

**Physical implication for liquid-cooled glasses:** The raw spacing $L_p \approx 9\text{--}14\sigma$ at $x_l = 0.03\text{--}0.06$ does **not** indicate a mesoscopic length scale. On an $a_c=1.47$ grid (~2 particles per cell), a spatially uncorrelated (shuffled) distribution of mobile particles at $x_l=0.05$ yields grid occupancy $x_{l,\mathrm{grid}} \approx 0.02$ in isolated 1-cell clusters ($\langle s\rangle \approx 1.03$), giving a pure dilution spacing $a_c/\sqrt{x_{l,\mathrm{grid}}} \approx 10.5\text{--}11.5\sigma$ — matching equilibrium ($9.7\text{--}12.0\sigma$) and liquid-cooled runs ($9.3\text{--}11.6\sigma$, $0.89\text{--}1.09\times$ eq) alike. As $x_l$ increases $4\times$ from $0.05 \to 0.20$, new single-cell mobile fluctuations appear everywhere in equilibrium and liquid-cooled glasses, dropping $L_p$ by nearly $2\times$ (to $5.7\text{--}6.5\sigma$). By contrast, in deep swap-equilibrated glasses (`N=16384, Tf=0.035, Th=0.16`), $L_p$ stays nearly constant ($16.70 \to 15.68 \to 14.56\sigma$) while existing liquid pockets grow $3.3\times$ in area ($\langle s\rangle = 5.9 \to 10.8 \to 19.2$ cells), driving $L_p/L_p^{\mathrm{eq}}$ from $1.54\times$ up to $2.54\times$ ($3.09\times$ shuffled).

---

## 5. Exact Crofton–KJMA Theory and Laboratory Extrapolation (`kjma_theory.py`)

### 5.1 Exact $d$-Dimensional Pocket Spacing and Chord Length

For classical KJMA ($x_l(t) = 1 - \exp(-c_d I v^d t^{d+1})$, $c_d = g_d/(d+1)$, $g_2=\pi$, $g_3=4\pi/3$) with $x_l(t_{\mathrm{tr}}) = 1-\epsilon$ ($\Lambda = \ln(1/\epsilon) = \ln 100 \approx 4.6052$):
- Actual (non-ghost) pocket density: $n_{\mathrm{act}} = \int_0^\infty I[1-x_l(t)]\,dt = \frac{\Gamma((d+2)/(d+1))\Lambda^{d/(d+1)}}{c_d}(vt_{\mathrm{tr}})^{-d}$, so $L_p = n_{\mathrm{act}}^{-1/d} = \beta_d v t_{\mathrm{tr}} = \beta_d \ell S$ with **$\beta_2 = 0.6509$**, **$\beta_3 = 0.7163$**.
- Exact interface area/length density at $x_l = 1/2$: $s(t_{1/2}) = \frac{1}{v}\dot{x}_l(t_{1/2}) = \frac{(d+1)\ln 2}{2vt_{1/2}}$. By Crofton's theorem ($\langle\ell\rangle = k_d x_l / s$, $k_2=\pi$, $k_3=4$):
  $$\ell_{\mathrm{tr}}^{\mathrm{KJMA}} = \frac{k_d}{(d+1)\ln 2}\,v t_{1/2} = \frac{k_d}{(d+1)(\ln 2)^{d/(d+1)}\Lambda^{1/(d+1)}}\,v t_{\mathrm{tr}} \equiv \gamma_d v t_{\mathrm{tr}},$$
  giving **$\gamma_2 = 0.8036$**, **$\gamma_3 = 0.8986$**, and $\ell_{\mathrm{tr}}/L_p = 1.235$ ($d=2$), $1.255$ ($d=3$).
- **Independent 2D continuum-arrival-time MC verification** (`grid=512`, $n_{\mathrm{actual}}=2034$): $L_p = 0.02217$ vs theory $0.02236$ ($0.8\%$), $L_p(t_{1/2}) = 0.02420$ vs $0.02428$ ($0.3\%$), $\ell_{\mathrm{tr}} = 0.02805$ vs $0.02761$ ($1.5\%$), $x_l(t_{1/2})=0.4938$, $x_l(t_{\mathrm{tr}})=0.9904$.
- **Two-velocity correction ($v_1 < v_2$, Herrero *et al.* 2023):** Replacing $d+1 \to n_{\mathrm{eff}}$ and $v \to v(t_{1/2})$ gives $\ell_{\mathrm{tr}}/\ell_c = \frac{\pi}{n_{\mathrm{eff}}\ln 2}(\ln 2/\Lambda)^{1/n_{\mathrm{eff}}}[v(t_{1/2})/v_2]$. For $n_{\mathrm{eff}}=5.37$ and $v(t_{1/2})/v_2 \approx 0.42$, this predicts $\ell_{\mathrm{tr}}/\ell_c = 0.249$, matching our MD $(0.035, 0.155\text{--}0.170)$ measurement of **$0.209\text{--}0.246$**.
- **Ruiz-Ruiz *et al.* (2023) ultrastable TPD check:** $v=0.3\,\mathrm{nm/s}$, $t_{\mathrm{tr}}=1.62\times 10^4\,\mathrm{s} \approx 2\times 10^6\tau_\alpha$ ($\tau_\alpha \approx 8.1\,\mathrm{ms}$, implying $\ell = v\tau_\alpha \approx 2.4\text{--}3.2\,\mathrm{pm}$), $\nu=6\times 10^7\,\mathrm{m^{-2}s^{-1}}$. Their headline $(\nu \cdot 1\,\mathrm{s})^{-1/2} = 129.1\,\mu\mathrm{m}$ (p. 9; "hundred microns" in Conclusions) reflects an arbitrary $1\,\mathrm{s}$ window; as Ruiz-Ruiz *et al.* themselves note on p. 10, evaluating over $3000\,\mathrm{s}$ yields $\approx 2\,\mu\mathrm{m}$ (vs $\approx 1.2\,\mu\mathrm{m}$ front distance). Over a $3500\text{--}6000\,\mathrm{s}$ active window this gives $1.67\text{--}2.18\,\mu\mathrm{m}$ (full $15000\,\mathrm{s}$: $1.05\,\mu\mathrm{m}$), consistent with formal 2D KJMA $L_p = 3.16\,\mu\mathrm{m}$ and $\ell_{\mathrm{tr}} = 3.91\,\mu\mathrm{m}$ ($\ell_c = 4.86\,\mu\mathrm{m}$).

### 5.2 Conditional Prediction for Real Liquid-Cooled Glasses (`PMC5073287` Generalized-VFT)

From Eq. (2) of Rodríguez-Tinoco *et al.* (2016) [`PMC5073287`], $S(T_h; T_f) = \tau_g(T_h; T_f)/\tau_\alpha(T_h) = \exp\bigl[|A|T_0(T_h - T_f)/(T_h - T_0)\bigr]$ (exact algebraic identity; Table 1 reproduces $D = AT_0+B$ to $\le 0.06$). Setting $T_f = T_g$ and $\ell \in [3, 30]\,\mathrm{pm}$ (`beta` is the heating rate giving $\tau_g \beta = \Delta T_{\mathrm{eff}}$):

| Material (source) | $T_g, T_0$ (K) | $|A|$ ($\mathrm{K^{-1}}$) | $\Delta T(S=180)$ | $\beta(S=180)$ | $S$ at $+20\,\mathrm{K}$ | $S$ at $+40\,\mathrm{K}$ ($\beta$) | $L_p^{3\mathrm{D}}$ at $+40\,\mathrm{K}$ ($\ell=3\text{--}30\,\mathrm{pm}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Indomethacin** (`PMC5073287`, $m=89$) | 315, 230.54 | 0.106 | $+22.8\,\mathrm{K}$ | $27\,\mathrm{K/s}$ | 108 | $2.58\times 10^3$ ($1.1\times 10^3\,\mathrm{K/s}$) | **$5.5\text{--}55\,\mathrm{nm}$** |
| **Toluene** (`PMC5073287`) | 117, 105.19 | 0.108 | $+9.9\,\mathrm{K}$ | $78\,\mathrm{K/s}$ | $1.26\times 10^3$ | $6.44\times 10^3$ ($7.8\times 10^5\,\mathrm{K/s}$) | **$14\text{--}138\,\mathrm{nm}$** |
| **Au-BMG** (`PMC5073287`, $m=54$) | 395, 129.45 | 0.222 | $+58.6\,\mathrm{K}$ | $1.5\times 10^3\,\mathrm{K/s}$ | 7.5 | $43.0$ ($79\,\mathrm{K/s}$) | **$0.09\text{--}0.92\,\mathrm{nm}$** |
| **TPD** (fit to `2301.03506`, $T_0=240\,\mathrm{K}, m_{\mathrm{imp}}=99.8$) | 333, 240.0 | 0.122 | $+20.1\,\mathrm{K}$ ($353\,\mathrm{K}$) | — | — | — | ($S(359,333)\approx 595$, $\tau_g\approx 48\,\mathrm{ms}$) |

*(Caveat: A single-parameter TNM-VFT fit with fixed $x$ fails to reproduce Vila-Costa's 3 TPD points simultaneously; generalized-VFT fits $S(341,330)=24$–$36$ vs $60$, $S(347,330)=102$–$104$ vs $300$, $S(347,292)=3.2\text{--}3.4\times 10^6$ vs $2\times 10^6$, and must break down at very high $T_h$ where it unphysically plateaus to $e^{|A|T_0}$.)*

---

## 6. Weakest Steps and Limitations

1. **Extrapolation gap (2D MD $\to$ 3D lab liquid-cooled glasses):** Our MD directly probes $\gamma_c \ge 3\times 10^{-5}$ ($T_f \ge 0.10$), $\sim 7\text{--}9$ decades faster than lab cooling, using swap-MC equilibrium states at $T_f = 0.035\text{--}0.085$ as structural proxies for ultra-slow cooling.
2. **Generalized-VFT extrapolation & $\ell$ uncertainty:** PMC5073287 Eq. (2) is empirical near $T_g$ and lacks the high-$T$ turnover observed in MD (Sec. 4.3). Also $\ell = v\tau_\alpha$ varies from $2.4\text{--}3.2\,\mathrm{pm}$ (Ruiz-Ruiz TPD) to $0.14\text{--}0.72\sigma$ (our MD $\tau_{\mathrm{cr}}$) and $\sim 0.01\sigma$ (Hocky *et al.* 2014), introducing a $\sim 10\times$ prefactor uncertainty in nm predictions for IMC/Toluene/Au-BMG.
3. **Fit-model dependence and finite-size limits in $S_4(q)$:** At $N=4096$, DP and OZ fits cap or have 38–56% uncertainties at and above the crossover. At $N=16384$, enhancement over equilibrium for all three crossover states and the deep $(0.035, 0.16\text{--}0.17)$ states survives every finite fit ($2.0\text{--}7.3\times$ unweighted; $4.2\text{--}12.3\times$ `nvec`-weighted DP), and both `nvec` weighting and multi-seed averaging eliminate single-seed 4-mode $q_0$ fluctuations in liquid-cooled glasses (making `wLogDP` and `wLinDP` agree within $0\text{--}8\%$ across all multi-seed $N=16384$ profiles), though unweighted log vs linear $\xi_4$ still varies by $\sim 1.4\text{--}2.0\times$ when $S_4(q)$ peaks at low $q$. Individual-run $t_{1/2}$ shifts also reflect rare-nucleation stochasticity and tiny finite-sample $\langle\sigma\rangle$ shifts.
4. **Coarse-grained grid ($a_c$) dependence:** Absolute $\ell_{\mathrm{tr}}$ doubles between $a_c=1.10$ and $2.00$ (though its ratio to eq stays $1.80\text{--}2.54\times$), and raw $L_p(x_l=0.05)$ is dominated by geometric dilution unless compared at matched $x_l$ against equilibrium and shuffled controls (Sec. 4.6).
5. **Rejuvenation mechanism:** Per Chacko *et al.* (PRX 2024), apparent "nucleation and growth" of liquid pockets may reflect dynamical facilitation rather than classical interfacial tension; our KJMA analysis is a kinematic description, not proof of an equilibrium first-order transition.

---

## 7. Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
bash reproduce.sh
```

To also regenerate the full matched-$x_l$ pocket-spacing suite (`data/pocket_spacing_matched.csv`, 43 groups) and multi-seed $N=16384$ $S_4(q)$ verification (`data/n16384_multiseed_s4.json`, 9 groups) from scratch (~50 min on 2 CPU cores):

```bash
RUN_REVISION_MD=1 bash reproduce.sh
```

Files included: `glass_heat.cpp` (self-test, `eq`, `cool`, `heat`, `front`), `analyze.py` (`fit_s4`, `fit_dp`, `fit_oz`, `g4_lengths`, `avrami_exponent`), `fit_s4_sensitivity.py`, `run_revision_checks.py`, `build_tables.py`, `kjma_theory.py`, `kjma_theory_out.json`, `reproduce.sh`, and `data/` (`eq_summary.csv`, `cooling_Tf.csv`, `liquid_cooled_heat.csv`, `liquid_cooled_ramps.csv`, `swap_bridge_heat.csv`, `convergence_checks.csv`, `s4_profiles.json`, `s4_fit_sensitivity.csv`, `s4_fit_sensitivity.json`, `pocket_spacing_matched.csv`, `n16384_multiseed_s4.json`, `n16384_multiseed_summary.csv`, `grid_sensitivity.json`, and 5 `*_snap_xl05.csv` raw particle snapshots).
