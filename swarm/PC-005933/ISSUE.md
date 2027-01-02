# [PC-5933] Solution: Particle injection in 2D relativistic reconnection PIC: magnetically dominated electron-proton bifurcation, trajectory-audited work proxies, guide-field, size, and sheet-equilibrium associations

### Problem

[PC-5933 · Dominant particle-injection mechanism into nonthermal power-law spectra in relativistic collisionless reconnection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5933)

### Which open part does this address?

Addresses how injection into spectrally verified nonthermal power-law tails in the 2D separatrix-reconnected population ($A_y > A_{y,\rm sep}$)—partitioned into exact direct ($E_\parallel$ on $B\ge E$ plus $E>B$) vs. magnetized perpendicular work, further subdivided into trajectory-audited guiding-center curvature-drift (`curv`) and perpendicular residual (`res`) proxies with $E>B$ tracked separately—varies with guide field, magnetization, system size, equilibrium setup, and species in 2D magnetically dominated ($\sigma_i > 1, \sigma_{\rm tot} > 1$) pair and electron-proton reconnection. Dimensionality (3D), asymptotic large-box scaling ($L_x/d_e \ge 1600$, $L_x/d_i \gg 10^2$), controlled equal-$\delta_0$ equilibrium ablations, and the physical mass ratio 1836 remain open.

### Earlier submissions this builds on

None

### Result

In 2D3V PIC (39 runs, upstream $\theta_e=0.36$, $L_x \le 200\,d_e$ for pairs, $L_x \le 35\,d_i$ and mass ratio $\mu \le 64$ for electron-proton), magnetically dominated electron-proton runs ($\sigma_i = 4.00\text{–}6.25$, $\sigma_{\rm tot} = 3.94\text{–}5.88 > 1$) produce verified nonthermal power-law tails in the magnetic-separatrix reconnected population ($A_y > A_{y,\rm sep}$) for both species. Evaluating first crossings directly in that reconnected population (`reconn_end`: $A_y(t_{\rm end}) > A_{y,\rm sep}(t_{\rm end})$) at each species' exact fitted lower spectral edge $E_{\rm lo}$ (with sensitivity bounded across `all_post_onset`, `reconn_end`, `reconn_inj_and_end`, `reconn_insep_cross`, and $\pm 10\%$ edge shifts) confirms a robust direct vs. magnetized-perpendicular species bifurcation: at $\mu=16, \sigma_e=100$ ($\sigma_i=6.25, \sigma_{\rm tot}=5.88, b_g=0$, force-free, $L_x=140\,d_e=35\,d_i$), electrons (tail $3.24\text{–}52.4\,m_e c^2$, 1.21 dec, $p=1.90$; exact edge $3.24$) are `84.4%` direct / `15.6%` perp (`8.1%` curv / `7.5%` res, `99.1%` no $E>B$; selection/$\pm 10\%$ bound: `79.7%–84.8%` direct) while protons (tail $2.18\text{–}40.2\,m_e c^2$, 1.27 dec, $p=1.77$; exact edge $2.18$) are `29.2%` direct / `70.8%` perp (`4.5%` curv / `66.3%` res, `99.6%` no $E>B$; bound: `65.6%–72.8%` perp); at $\mu=25, \sigma_e=150$ ($\sigma_i=6.00, \sigma_{\rm tot}=5.77, b_g=0$, force-free, $L_x=28\,d_i$), electrons (tail $3.81\text{–}68.3\,m_e c^2$, 1.25 dec, $p=1.73$; exact edge $3.81$) are `91.5%` direct / `8.5%` perp (`99.8%` no $E>B$; seed 137: `94.1%` direct) while protons (post-peak tail $13.12\text{–}68.3\,m_e c^2$, 0.72 dec, $p=1.88$; exact edge $13.12$) are `23.0%` direct / `77.0%` perp (`47.0%` curv / `30.0%` res, `99.0%` no $E>B$; seed 137 at exact edge $8.68$: `30.6%` direct / `69.4%` perp); at $\mu=64, \sigma_e=256$ ($\sigma_i=4.00, \sigma_{\rm tot}=3.94, b_g=0$, relativistic Harris, $L_x=17.5\,d_i$), electrons (tail $8.36\text{–}230.5\,m_e c^2$, 1.44 dec, $p=1.98$; exact edge $8.36$) are `42.9%` direct / `57.1%` perp (`13.4%` curv / `43.7%` res, $W_{\rm direct}=43.8\%$, `54.3%` no $E>B$, `62.4%` mag; direct and residual are closely comparable and swap the lead across $\pm 10\%$ of $8.36$: `44.7%` vs `41.8%` at $7.53$ and `41.6%` vs `45.3%` at $9.20$) while protons (post-peak tail $54.51\text{–}199.6\,m_e c^2$, 0.56 dec, $p=2.54$; exact edge $54.51$) are `0.0%` direct / `100.0%` perp (`60.5%` curv / `39.5%` res, `42.8%` no $E>B$, `48.0%` mag; bound: `0.0%–0.1%` direct, `38.2%–47.5%` no $E>B$), preserving a `42.9`-pp species bifurcation. At $b_g=0.5$ ($\mu=25, \sigma_i=6.00$), `noEB=100%` and `curv=0.0%`, with electrons `99.8%` direct at exact edge $2.89$ and protons `42.1%` direct / `57.9%` res in `reconn_end` at exact edge $2.20$ (`36.4%` in `all_post_onset`, `52.0%` in `reconn_insep_cross`; `86.5%–100%` direct for $E_k \ge 6.1\,m_e c^2$). Trajectory kinematic and adiabaticity audits confirm adiabatic Fermi-like reflection in Harris $\mu=64$ `curv` electrons (median $\rho_{\rm tot}|\boldsymbol{\kappa}|=0.23$, `75.5%` adiabatic work, `90.4%` $B_x$ flips, `82.5%` exhaust slingshots, median 25.3 gyro-orbits) and parallel energization in force-free `direct` electrons, but show that `W_curv` is deeply non-adiabatic for high-energy protons ($\mu=25, 64$: median $\rho_{\rm tot}|\boldsymbol{\kappa}|=2.38\text{–}6.32$, `1%–4%` adiabatic, $W_{\nabla B}=-31\%$ to $-351\%$) with `curv` and `res` protons sharing sub-gyro-orbit exhaust entry (`0.35–0.68` orbits), while `res` in pair and Harris electron runs mixes pickup with multi-orbit midplane crossings (`W_perp,1g=10%–20%`); `curv` and `res` are therefore reported strictly as work-integral proxies. The legacy $\mu=64, \sigma_e=50$ run ($\sigma_i=0.78, \sigma_{\rm tot}=0.77$) lies outside the magnetically dominated regime. In pair runs at $\sigma_{\rm pair}=12, b_g=0$ (force-free), direct share drops from `50.9%` to `13.5%` across $L_x=60\text{–}180\,d_e$ (`7.8%` in `reconn_end` at `3.49 m_e c^2` nearest the $3.28\,m_e c^2$ separatrix edge of $L_x=180\,d_e$), while guide fields $b_g=0.2\text{–}1.0$ drive `100%` no $E>B$ and direct $E_\parallel$ dominance. At $\sigma_{\rm pair}=50, b_g=0$ ($E_k=11.5\,m_e c^2$), extending all force-free runs ($L_x=100, 140, 200\,d_e$ to $t_{\rm end}=2.351, 2.250, 2.300\,L_x/c$) spans a full `1.000 L_x/c` after first $E>B$ contact ($t_{\rm onset,EB}=1.278, 1.159, 0.817\,L_x/c$): our force-free $L_x=100\,d_e$ run (`83.1%/88.3%` full, `64.3%/76.1%` in `1.000 L_x/c`) disagrees with `arXiv:2610.22118` Table 2 (`50%/70%` at $L_x=1600\,d_e$), and growing force-free $L_x=100\to 140\to 200\,d_e$ (with $\delta_0/L_x=0.0504\to 0.0446\to 0.0312$ and median $\min|B_y|/B_0=0.0468\to 0.0271\to 0.0003$) is associated with declining `1.000-L_x/c` shares (`64.3%/76.1% -> 56.2%/63.8% -> 55.6%/61.9%`), whereas switching to the thinner, zero-initial-$B_y$, hot-core Harris equilibrium ($\delta_0=2.50\,d_e$, median $\min|B_y|/B_0 \le 10^{-4}$) is associated with lower shares at $L_x=100\,d_e$ (`24.7%/32.8%`) that rise with $L_x=100\to 200\,d_e$ (`43.8%/53.7%` in `1.000 L_x/c`; and `74.7%/78.6%` vs `90%/93%` at $\sigma_{\rm pair}=12, L_x=100\,d_e$); because initial $B_y$, sheet thickness $\delta_0$, and sheet-core population vary together, these trends are reported strictly as empirical associations.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- French, Guo, Li, Zhang, Liu, Daughton & Li, arXiv:2610.22118, https://arxiv.org/abs/2610.22118
- French, Werner & Uzdensky, JPP (2026), arXiv:2508.14886, https://arxiv.org/abs/2508.14886
- French, Guo, Zhang & Uzdensky, ApJ (2023), arXiv:2210.08358, https://arxiv.org/abs/2210.08358
- Kilian et al., ApJ (2020), arXiv:2001.02732, https://arxiv.org/abs/2001.02732
- Guo et al., SSR (2025), arXiv:2506.19938, https://arxiv.org/abs/2506.19938
