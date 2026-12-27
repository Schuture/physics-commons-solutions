# Astrophysical Prior Odds for the Overlapping-Image Lensing Interpretation of GW231123

## 1. Scope and Executive Summary

We compute dilute-limit extrapolations and controlled-regime partial prior odds $\Pi_{\rm L/U}$ for the overlapping-image gravitational-lensing interpretations of **GW231123** across the **open embedded-lens families** left unresolved by the prior literature through December 2026:

1. **Stellar-mass microlenses and compact remnants** ($\kappa_*=0.15$ galaxy, $\kappa_*=0.01$ cluster; Chabrier $[0.1,1.5]\,M_\odot$ plus 20% mass in remnants up to $27\,M_\odot$, and $m_{\rm BH,max}=50,80\,M_\odot$ variations), evaluated in both the **dilute single-perturber (Chang–Refsdal) limit** — explicitly separating the controlled dilute domain $\kappa_*|\mu_{\rm macro}|\le 1$ from the extrapolated $\kappa_*|\mu_{\rm macro}|>1$ tail — and **non-dilute $N$-star embedded ray-shooting simulations**.
2. **Embedded primordial black holes (PBHs) and generic compact-object/BH dark matter** inside galaxy and cluster macro-lenses, evaluated at every mass $M\in[0.1,10^{4.5}]\,M_\odot$ against observational envelopes from `bradkav/PBHbounds` (both strict and conservative combinations, excluding future projections), reporting both full formal dilute-limit extrapolations and controlled $\kappa_*|\mu_{\rm macro}|\le 1$ contributions.
3. **Embedded intermediate-mass black holes (IMBHs)** in globular clusters ($f=2\times 10^{-7}$) and nuclear star clusters ($f=10^{-8}$) as cross-checks against Vujeva et al. (2026, `arXiv:2608.07667`).
4. **Three-or-more overlapping-image configurations** (favoured by the most flexible analyses in Liu et al. 2026, `arXiv:2611.31389`), incorporating **coherent merging of nearly-simultaneous same-parity images** (in particular the two saddle images of a Type I Chang–Refsdal lens, which arrive simultaneously on $y_2=0$ with effective magnification $4|\mu_3|$ and remain coherent within a fraction of a millisecond off-axis), exact physical-mass-dependent cross-sections for both the $r=\Delta t_{32}/\Delta t_{21}\in[1,3]$ and exact 4D rectangular $\Delta t_{21}\in[15,28]\,\mathrm{ms}, \Delta t_{32}\in[28,45]\,\mathrm{ms}$ NRSur boxes, exact Type II parity topology, and an $N=2$ embedded binary scan.
5. **PE-prior-normalized effective prior odds and posterior odds**, dividing each astrophysical window probability $\Pi_{\rm window}(W)$ by the exact parameter-estimation (PE) prior probability $P_{\rm PE}(\Lambda\in W)$ of Liu et al. (2026) (`arXiv:2611.31389`), verified for box-size invariance, together with cross-checks against isolated point-mass benchmarks (Cheung et al. 2026, `arXiv:2607.21834`) and exact `mpmath` Kummer ${}_1F_1$ wave-optics diffraction checks.

**Headline quantitative results** (fiducial GWTC-5.0 BBH population, O4low PSD, Planck 2018 cosmology, fixed NRSur7dq4 medians from Goyal et al. 2025/2026 `arXiv:2512.17631` and overlapping-image windows/priors from Liu et al. 2026 `arXiv:2611.31389`, with GW231123 O4low band-weighted coherent image merging). Because $\kappa_*|\mu_{\rm macro}|>1$ invalidates the isolated single-perturber potential above $|\mu_{\rm macro}|=1/\kappa_*$ ($6.67$ for a galaxy with $\kappa_*=0.15$; $100$ for a cluster with $\kappa_*=0.01$), **all full-$\mu$ galaxy-lens values — including window odds $\Pi_{\rm window}$, PE-normalized effective prior odds $\Pi_{\rm eff} = \Pi_{\rm window}/P_{\rm PE}$, and derived posterior odds $\mathcal{O}$ — are formal dilute-limit extrapolations rather than controlled astrophysical prior odds**, and the controlled $\kappa_*|\mu_{\rm macro}|\le 1$ contribution is quoted alongside every headline value:

- **GW231123-conditioned 2-image window** (`2_gw`: $\Delta t_{21}\in[15,28]\,\mathrm{ms}$, $\mu_{21}\in[0.12,0.49]$, any parity; Liu et al. 2026 PE prior volume $P_{\rm PE}(\texttt{2\_gw}) = 0.02006$, $1/P_{\rm PE} = 49.85$), integrated over unconstrained $\mu_{\rm macro}$:
  - **Galaxy macro-lens, Type I minimum ($\kappa_*=0.15$, controlled $|\mu_{\rm macro}|\le 6.67$) — formal dilute-limit extrapolations** (`Pi_window [ctrl]`, followed by PE-normalized `Pi_eff = Pi_window / P_PE [ctrl]`):
    - stars+remnants: $\Pi_{\rm window} =$ **`3.02e-5`** [ctrl: **`0.0`**], $\Pi_{\rm eff} =$ **`1.51e-3`** [ctrl: **`0.0`**] (same-parity `2_gw_sp`, $1/P_{\rm PE}=149.6$: $\Pi_{\rm window}=$ **`2.69e-5`**, $\Pi_{\rm eff}=$ **`4.02e-3`**, ctrl **`0.0`**);
    - PBH strict: $\Pi_{\rm window} =$ **`1.95e-5`** ($M_{\rm opt}=56\,M_\odot$) [ctrl at $M_{\rm opt}$: **`0.0`**; re-opt inside $|\mu|\le 6.67$: **`2.24e-8`** at $100\,M_\odot$], $\Pi_{\rm eff} =$ **`9.71e-4`** [re-opt ctrl: **`1.12e-6`**];
    - PBH cons: $\Pi_{\rm window} =$ **`9.67e-5`** ($147\,M_\odot$) [ctrl: **`1.13e-6`**; re-opt: **`1.22e-6`** at $178\,M_\odot$], $\Pi_{\rm eff} =$ **`4.82e-3`** [re-opt ctrl: **`6.10e-5`**];
    - BH all (incl. Leo-I): $\Pi_{\rm window} =$ **`2.67e-5`** ($68\,M_\odot$) [ctrl: **`1.83e-8`**; re-opt: **`1.80e-7`** at $562\,M_\odot$], $\Pi_{\rm eff} =$ **`1.33e-3`** [re-opt ctrl: **`8.95e-6`**];
    - BH no-LeoI: $\Pi_{\rm window} =$ **`4.28e-4`** ($121\,M_\odot$) [ctrl: **`3.66e-6`**; re-opt: **`4.11e-6`** at $147\,M_\odot$], $\Pi_{\rm eff} =$ **`2.14e-2`** [re-opt ctrl: **`2.05e-4`**];
    - unit DM ($f=1$): $\Pi_{\rm window} =$ **`2.01e-2`** ($178\,M_\odot$) [$\kappa_*|\mu|\le 1$: `1.16e-3`; total discrete $\kappa_{\rm tot}|\mu|\le 1$ ($|\mu|\le 3$): **`2.58e-4`**];
    - IMBH-GC / IMBH-NSC: $\Pi_{\rm window} =$ **`2.63e-11`** [ctrl: **`1.17e-12`**], $\Pi_{\rm eff} =$ **`1.31e-9`** [ctrl: **`5.82e-11`**] (NSC `0.05×` GC).
    Note that even though $f_{\rm PBH/BH}\ll 1$, at $|\mu_{\rm macro}|>6.67$ the background galaxy stellar field already has $\kappa_*|\mu_{\rm macro}|>1$, so the isolated single-perturber approximation is uncontrolled for PBHs/BHs above $\mu=6.67$ as well.
  - **Galaxy macro-lens, Type II saddle ($\kappa_*=0.15$, controlled $|\mu|\le 6.67$) — formal dilute-limit extrapolations**:
    - stars+remnants: $\Pi_{\rm window} =$ **`1.44e-9`** [ctrl: **`0.0`**], $\Pi_{\rm eff} =$ **`7.16e-8`** [ctrl: **`0.0`**];
    - PBH strict: **`2.49e-8`** ($316\,M_\odot$) [re-opt ctrl: **`3.50e-10`** at $464\,M_\odot$], $\Pi_{\rm eff} =$ **`1.24e-6`** [re-opt ctrl: **`1.75e-8`**];
    - PBH cons: **`9.27e-6`** ($383\,M_\odot$) [re-opt ctrl: **`1.98e-7`** at $562\,M_\odot$], $\Pi_{\rm eff} =$ **`4.62e-4`** [re-opt ctrl: **`9.89e-6`**];
    - BH all: **`3.43e-5`** ($562\,M_\odot$) [ctrl: **`1.01e-6`**], $\Pi_{\rm eff} =$ **`1.71e-3`** [ctrl: **`5.06e-5`**];
    - BH no-LeoI: **`4.12e-5`** ($464\,M_\odot$) [re-opt ctrl: **`1.01e-6`** at $562\,M_\odot$], $\Pi_{\rm eff} =$ **`2.05e-3`** [re-opt ctrl: **`5.06e-5`**];
    - IMBH-GC: **`3.52e-9`** [ctrl: **`2.04e-10`**], $\Pi_{\rm eff} =$ **`1.76e-7`** [ctrl: **`1.02e-8`**].
  - **Cluster macro-lens, Type I ($\kappa_*=0.01$, controlled dilute region $|\mu|\le 100$)** — roughly half (`48–56%`) of each `2_gw` value comes from the controlled dilute region:
    - stars+remnants: $\Pi_{\rm window} =$ **`3.59e-7`** [ctrl: **`2.00e-7`** (`56%`)], $\Pi_{\rm eff} =$ **`1.79e-5`** [ctrl: **`9.95e-6`**];
    - PBH strict: **`4.80e-6`** [ctrl: **`2.35e-6`** (`49%`)], $\Pi_{\rm eff} =$ **`2.39e-4`** [ctrl: **`1.17e-4`**];
    - PBH cons: **`2.37e-5`** [ctrl: **`1.27e-5`** (`54%`)], $\Pi_{\rm eff} =$ **`1.18e-3`** [ctrl: **`6.34e-4`**];
    - BH all: **`6.57e-6`** [ctrl: **`3.18e-6`** (`48%`)], $\Pi_{\rm eff} =$ **`3.28e-4`** [ctrl: **`1.59e-4`**];
    - BH no-LeoI: **`1.04e-4`** [ctrl: **`5.50e-5`** (`53%`)], $\Pi_{\rm eff} =$ **`5.20e-3`** [ctrl: **`2.74e-3`**].
  - **Cluster macro-lens, Type II ($\kappa_*=0.01$, controlled $|\mu|\le 100$)**:
    - stars+remnants: **`1.95e-11`** [ctrl: **`1.70e-11`** (`87%`)], $\Pi_{\rm eff,ctrl} =$ **`8.48e-10`**; PBH strict: **`6.69e-9`** [re-opt ctrl: **`4.18e-9`**]; PBH cons: **`2.54e-6`** [re-opt ctrl: **`1.75e-6`**], $\Pi_{\rm eff,ctrl} =$ **`8.74e-5`**; BH all: **`9.67e-6`** [ctrl: **`7.27e-6`**], $\Pi_{\rm eff,ctrl} =$ **`3.62e-4`**; BH no-LeoI: **`1.15e-5`** [ctrl: **`8.14e-6`**], $\Pi_{\rm eff,ctrl} =$ **`4.06e-4`**; IMBH-GC: **`1.01e-9`** [ctrl: **`8.49e-10`**].
  - **Non-dilute $N$-star galaxy fields** (`chabrier_rem`, $m_{\rm BH,max}=27\,M_\odot$, `nx` up to `800`, `max_imgs=2048`): at $z_L=0.5$, $\mu_{\rm macro}=3\text{–}100$ (`n_real=150`), caustic networks reach `dt_q95 = 0.46–15.0 ms` (`max = 17.9 ms`) with `0/150` in `2_gw` (`95%` UL `0.020`), which does not test the dilute probability `0.0014–0.0028` (`~0.22–0.42` expected events in 150 trials). At $\mu=100, z_L=1.274$ (`n_real=300`), `dt_q50/q95/max = 12.3/30.3/37.4 ms`, with `0/300` (`95%` UL `0.0099`) for earliest-pair matching and `1/300 = 0.0033` for brightest-2-cluster matching (comparable to dilute `0.0029`). The dilute galaxy rate is neither an upper nor a lower bound; a converged non-dilute multi-star wave-optics rate remains open.

- **Single-perturber 3-image configurations WITH coherent saddle merging (exact NRSur 90% box):**
  - **Correction to earlier drafts:** In a Type I Chang–Refsdal lens ($0<a<b$), the two saddle images (images 3 and 4, both Morse index `0.5`) sit at $(x_{1s},\pm x_{2s})$ on $y_2=0$ and arrive **simultaneously** ($\Delta t_{43}=0$), so their geometric-optics waveforms add **coherently in amplitude**, giving $\mu_{3+4,\rm eff} = (\sqrt{|\mu_3|}+\sqrt{|\mu_4|})^2 = 4|\mu_3|$ on $y_2=0$ (and a nearly full coherent sum off-axis for $\Delta t_{43}\lesssim 2\,\mathrm{ms}$). We therefore **withdraw the earlier single-lens three-image obstruction / zero-area claim**.
  - **Exact benchmark verification:** At $a/b = 0.00505$ ($\mu_{\rm SIS}=198.0$) and $y=(0.054, 0.01)$, `solve_cr` gives $\mu_{21}=0.4798$, single-saddle $\mu_{31}=0.003804, \mu_{41}=0.003691$; for $\Delta t_{21}=22.0\,\mathrm{ms}$ ($M_{Lz}=718\,M_\odot$), the saddle separation is only $\Delta t_{43}=0.282\,\mathrm{ms}$, yielding coherent $\mu_{31,\rm eff}=0.01494$ (O4low band-weighted; `0.01499` DC), $\Delta t_{32,\rm eff}=28.46\,\mathrm{ms}$ (raw `28.32 ms`), ratio $r_{\rm eff}=1.294$ (raw `1.287`), parities **SSD**, and 4-vs-3 waveform mismatch $7.0\times 10^{-9}$ ($\Delta\mathrm{SNR}^2=6.8\times 10^{-6}$ at $\rho=22$) — **squarely inside the exact NRSur 90% box**.
  - **Exact merged-saddle parameter space & parity topology:** On $y_2=0$ with $\mu_{31,\rm eff}=4\mu_{31}$, a single Type I embedded point lens enters the exact NRSur 90% box (`[0.12,0.49]x[0.01,0.09]`, `r in [1,3]`, SSD) across **$a/b\in[0.003350, 0.013249]$ ($\mu_{\rm SIS}\in[75.48, 298.5]$)**, spanning $\mu_{21}\in[0.391, 0.490]$ and $\mu_{31,\rm eff}\in[0.010, 0.0398]$, and reaching **`r = 1.4892`** at the exact `(0.49, 0.01)` corner ($a/b=0.003350, \mu_{\rm SIS}=298.5$). It still **cannot** reach the NRSur median `(0.27, 0.04, r=1.73)` (where coherent merging yields `r = 0.329` at $\mu_{\rm SIS}=65.7$) or $r>1.489$ in the exact box. By contrast, an embedded binary ($N=2, q_m=0.3$) reaches the interior (`r=1.92–2.56, mu21=0.34, mu31=0.044`) at moderate $\mu\sim 10\text{–}30$. Type II (`a<0<b`) 4-image parities remain `(min, saddle, saddle, saddle)` = **DSS** even after any saddle merging (never SSD), and Type III has $\le 2$ images.
  - **Exact physical-mass-dependent 3-image prior odds** (fiducial band-weighted coherent merging $\Delta t_{43}\le 2\,\mathrm{ms}$, $\epsilon_{34}^2\le 0.10$; `stars+rem` remains **`0.0`** even at $m_{\rm BH,max}=80\,M_\odot$ because $\Delta\phi_{21}\in[1.50, 2.00]$ forces $M_{Lz}\in[381,948]\,M_\odot$, i.e. $M_L\gtrsim 130\,M_\odot$; Galaxy I controlled $\mu\le 6.67$ is `0.0` for all species):
    - **Exact 4D rectangular NRSur box `3_full_rect`** ($\Delta t_{21}\in[15,28]\,\mathrm{ms}, \Delta t_{32}\in[28,45]\,\mathrm{ms}$, SSD; $P_{\rm PE}=1.826\times 10^{-4}$, $1/P_{\rm PE}=5476$):
      - Galaxy I *(formal dilute extrapolations; all $M_{\rm opt}=339\,M_\odot$)*: PBH strict $\Pi_{\rm window}=$ **`7.84e-11`** ($\Pi_{\rm eff}=$ **`4.29e-7`**), PBH cons **`2.47e-8`** (`1.35e-4`), BH all **`1.24e-9`** (`6.79e-6`), BH no-LeoI **`1.01e-7`** (`5.54e-4`).
      - Cluster I *(controlled $\mu\le 100$ re-optimized at $M_{\rm opt,ctrl}=389\,M_\odot$ in brackets)*: PBH strict **`1.86e-11`** [ctrl **`1.17e-12`**, $\Pi_{\rm eff,ctrl}=$ **`6.40e-9`**], PBH cons **`5.88e-9`** [ctrl **`4.59e-10`**, **`2.51e-6`**], BH all **`2.95e-10`** [ctrl **`2.14e-11`**, **`1.17e-7`**], BH no-LeoI **`2.41e-8`** [ctrl **`1.98e-9`**, **`1.09e-5`**].
    - **Delay-ratio box `3_full`** ($\Delta t_{21}\in[15,28]\,\mathrm{ms}, r\in[1,3]$, SSD; $P_{\rm PE}=4.619\times 10^{-4}$, $1/P_{\rm PE}=2165$):
      - Galaxy I *(formal dilute; $M_{\rm opt}=209\text{–}224\,M_\odot$)*: PBH strict **`1.08e-9`** ($\Pi_{\rm eff}=$ **`2.34e-6`**), PBH cons **`1.65e-7`** (`3.58e-4`), BH all **`1.03e-8`** (`2.23e-5`), BH no-LeoI **`5.73e-7`** (`1.24e-3`).
      - Cluster I *(controlled $\mu\le 100$ re-opt in brackets)*: PBH strict **`2.58e-10`** [ctrl **`2.42e-11`**], PBH cons **`3.99e-8`** [ctrl **`3.97e-9`**], BH all **`2.49e-9`** [ctrl **`2.47e-10`**], BH no-LeoI **`1.38e-7`** [ctrl **`1.37e-8`**].

- **Corrected PE-prior-normalized posterior odds $\mathcal{O}\approx [\Pi_{\rm window}(W)/P_{\rm PE}(W)]\times\mathcal{B}_{\rm PE}$:**
  - Dividing by Liu et al.'s PE prior volume $P_{\rm PE}(\texttt{2\_gw})=0.02006$ (`49.85×`) — fixing the missing normalization factor in the earlier draft — and applying Liu et al.'s **fixed-$k=2$ NRSur Bayes factor** $\log_{10}\mathcal{B}=2.9$ ($\mathcal{B}=794$; XPNR `2.7`, $\mathcal{B}=501$) substantially revises the 2-image posterior odds upward:
    - **Galaxy I `2_gw` formal dilute-limit posterior-odds extrapolations** ($\log_{10}\mathcal{B}=2.9$; controlled $|\mu|\le 6.67$ re-opt in brackets): **`1.20`** for stars+remnants [ctrl **`0.0`**], **`0.77–3.83`** for PBH strict–cons [ctrl **`8.9e-4–0.048`**], **`1.06–17.0`** for BH all–no-LeoI [ctrl **`7.1e-3–0.16`**], **`1.0e-6`** for IMBH-GC [ctrl **`4.6e-8`**] (same-parity `2_gw_sp`, $1/P_{\rm PE}=149.6$: ~2.7–3× higher; full waveform spread `0.7–4.65`: `4.9e-3` to `9.5e2`). Thus the uncontrolled Galaxy I dilute extrapolations are **order unity to $\sim 17$** rather than $\ll 1$, underscoring that settling the non-dilute galaxy regime is decisive.
    - **Cluster I `2_gw` controlled dilute ($\mu\le 100$) posterior odds** ($\log_{10}\mathcal{B}=2.9$; full-$\mu$ in parentheses): **`7.9e-3`** (`0.014`) for stars+remnants (still strongly disfavored), **`0.093–0.50`** (`0.19–0.94`) for PBH strict–cons, and **`0.13–2.18`** (`0.26–4.13`) for BH all–no-LeoI (inconclusive to order unity). Cluster II controlled odds at $\log_{10}\mathcal{B}=2.9$ are `6.7e-7` (stars+rem), `1.7e-4–0.069` (PBH), `0.29–0.32` (BH).
    - **Single-perturber 3-image `3_full_rect` uniform-box upper-envelope posterior odds** ($\log_{10}\mathcal{B}=3.05$, $\mathcal{B}=1122$; an upper envelope because single-perturber support sits only in the high-$\mu_{21}$, low-$\mu_{31}$, $r\le 1.49$ tail where the true 4D posterior density is below the median, and excluding the unquoted transdimensional $k$-prior factor): Galaxy I *(formal dilute; ctrl `0.0`)*: `0` (stars+rem), **`4.8e-4–0.15`** (PBH strict–cons), **`7.6e-3–0.62`** (BH all–no-LeoI); Cluster I *(controlled $\mu\le 100$)*: `0` (stars+rem), **`7.2e-6–2.8e-3`** (PBH), **`1.3e-4–0.012`** (BH).

---

## 2. Literature Triage and Inputs

All four listed problem sources plus key supporting papers through December 2026 were opened directly in full text/HTML (or abstract where noted) and confirmed not to solve the open embedded prior-odds problem:

- **Liu et al. (Nov 2026), `arXiv:2611.31389`** (*On the evidence of lensing in GW231123*): Table 1 transdimensional ($k\in\{1,\dots,6\}$ discrete power-law prior) NRSur $\log_{10}\mathcal{B}=3.05$ (3 imgs; $\mu_{21}=0.27^{+0.22}_{-0.15}$, $\mu_{31}=0.04^{+0.05}_{-0.03}$, $\Delta t_{21}=22^{+6}_{-7}\,\mathrm{ms}$, $\Delta t_{32}=38^{+7}_{-10}\,\mathrm{ms}$; parities **SSD**; SNRs 18, 10, 3.9; significance $3.96^{+0.68}_{-0.30}\sigma$); XPNR `2.84`, XPHM-ST `4.65`, XO4a `0.7` (2 imgs); fixed two-signal analyses alone give $\log_{10}\mathcal{B}=2.9$ (NRSur) and `2.7` (XPNR). Methods PE priors: $\mu_{j1}\sim\mathrm{LogUniform}[0.01,100]$, $\Delta t_{j,j-1}\sim\mathrm{Uniform}[0.001,0.1]\,\mathrm{s}$ (time-ordered $t_{j+1}>t_j$), Morse index $n_j\sim\mathrm{DiscreteUniform}\{0,0.5,1\}$, and GWTC-4.0 source priors.
- **Cheung et al. (Jul 2026), `arXiv:2607.21834`** (*The diffraction-lensing interpretation of GW231123 with astrophysical priors*): isolated PM Table 1 $\log_{10}\mathcal{O}=-1.55$ (`f_PBH`, $M_{\rm opt}=627\,M_\odot$), $+2.02$ (`f_BH`, $938\,M_\odot$), $-5.12$ (IMBH star cluster); gSIS/CIS SIDM $+0.24/-0.29$; NFW $\lesssim -6$. Table 2 NRSur medians (PM: $\mathcal{M}=117.7, q=0.48, d_L=4376, |\chi_1|=0.71, |\chi_2|=0.49$; unL: $m_1=127.4, m_2=105.5, \mathcal{M}=138.3, q=0.83, d_L=2015, |\chi_{1,2}|=0.91$). Embedded case explicitly deferred.
- **Vujeva et al. (Aug 2026), `arXiv:2608.07667`**: IMBHs in GCs inside galaxy lenses; relative rate $\le 10^{-3}$ ($10^{-4}$ fiducial, $\sim 1\%$ at $\mu>100$); GW231123 prior odds $4.64\times 10^{-10}$, $\mathcal{B}=1/166$, $\mathcal{O}=2.80\times 10^{-12}$.
- **Cheng & Cheung (Dec 2026), `arXiv:2612.07753`**: DM subhalo compound lensing $p({\rm CL}|{\rm SL})\sim 8\times 10^{-4}$ (CDM) / $3\times 10^{-3}$ (SIDM, $f_{\rm coll}=0.2$), wave optics $\le 0.2\%$, hour-scale delays; O4 $R_{\rm SL,det}=0.16$ (min) $+0.065$ (saddle) $=0.22\,\mathrm{yr}^{-1}$; GWTC-5 Madau–Dickinson $\mathcal{R}_0=18\,\mathrm{Gpc^{-3}\,yr^{-1}}, \gamma=3.04, \kappa=3.6, z_p=2.2$.
- **Goyal et al. (2025/2026), `arXiv:2512.17631`** (ApJL 1008, L12): Table S1 NRSur unL ($\mathcal{M}_c^{\rm det}=139, q=0.83, d_L=2099\,\mathrm{Mpc}, z=0.38, a_{1,2}=0.91$) and embedded PL ($\mathcal{M}_c^{\rm det}=125, q=0.48, d_L=8880\,\mathrm{Mpc}, z=1.2, \mu_{\rm macro}=5.0, \kappa=\gamma=0.4, a_1=0.81, a_2=0.41$); App. E discusses $62\times 10\,M_\odot$ stars.
- **Shan et al. (2025/2026), `arXiv:2512.19118`**: NRSur embedded lensing $\log_{10}\mathcal{B}=2.60$ (EB-I) and $2.44$ (EPM-I).
- **GWTC-5.0 population, `arXiv:2605.27226`**: Broken power-law+peak $\alpha_1=1.5^{+1.0}_{-1.4}, \alpha_2=5.4^{+1.4}_{-1.6}, m_{\rm break}=37.5^{+10.9}_{-7.8}, m_{\rm high}=300, \beta_q=1.0^{+0.8}_{-0.7}, \kappa_z=2.5\pm 0.7$; 72% $m_1\in(8,15)\,M_\odot$; 80% $\chi\le 0.5$ (TGMM: 85% low + 15% $\chi\sim 0.7$); $R(z=0.2)=30.4\,\mathrm{Gpc^{-3}\,yr^{-1}}$; IMBH $[100,200)^2$ rate $6.4^{+16.7}_{-5.3}\times 10^{-3}\,\mathrm{Gpc^{-3}\,yr^{-1}}$ (FullPop).
- **Zumalacárregui & Shan (2026), `arXiv:2606.17765`**: Chabrier $[0.1,1.5]\,M_\odot$ plus 20% mass in stellar remnants up to $27\,M_\odot$.
- **Abstracts screened (no conflict / no solution)**: Cuceu et al. (Nov 2026, `2611.37154`), Hegde & Janquart (`2609.03935`), Chan et al. (`2512.16916`), LVK GWTC-4 lensing (`2512.16347`), Seo et al. (`2611.05947`), Vujeva et al. (`2510.14953`).

**Staged self-contained data (`data/`):**
- `aligo_O4low.txt` (BNS range `164.7 Mpc`, fiducial) and `aligo_O4high.txt` (`185.3 Mpc`), LIGO-T2000012-v2.
- `pbh_bh_bounds.csv` (221 log-spaced rows, $M\in[0.1,10^{4.5}]\,M_\odot$) compiled from `bradkav/PBHbounds`: `f_BH_all`, `f_BH_noLeoI`, `f_PBH_strict` (includes Serpico+2020 `CMB.txt`), `f_PBH_cons` (uses `CMB-Agius2024.txt`, omits `Leo-I.txt`); excludes future projections such as `GW-Lensing.txt`.

---

## 3. Formulation, PE-Prior Normalization, and Coherent Image Merging

### 3.1 Cosmology, Populations, and Macro-Lenses (`cosmo_pop.py`)
- Planck 2018 `FlatLCDM` verified at $d_L(1)=6791.7\,\mathrm{Mpc}$, $d_L(2)=15926.6\,\mathrm{Mpc}$, $\Sigma_{\rm crit}(0.5,2)=2023.3\,M_\odot\,\mathrm{pc}^{-2}$.
- GWTC-5.0 `BBHPopulation`: reproduces `frac(m1 in [8,15]) = 0.704` (paper 0.72), `R(z=0.2) = 31.3 Gpc^-3 yr^-1` (paper 30.4), `imbh_frac(100,200) = 8.95e-5`.
- `O4DetectorNetwork`: exact H1/L1 ECEF antenna tensors ($\langle w^2\rangle_{\rm single}=0.1604$ vs exact `0.16`), IMRPhenomB-calibrated amplitude; `O4low` gives GW231123 face-on SNR `49.1` (median ~23 vs observed 21.95), `R_U_det = 110.72 yr^-1`, and galaxy strong-lensing rate `R_SL_gal = 0.1173 (I) + 0.0541 (II) = 0.1714 yr^-1` (`O4high`: `162.12 yr^-1`, `0.1904 + 0.0809 = 0.2712 yr^-1`; compare Cheng & Cheung 2026 Table 2: `0.22 yr^-1`).
- Galaxy macro-lenses: Choi et al. (2007) SIS VDF ($\kappa=\gamma$ fiducial; $\kappa/\gamma=0.5,1.0,1.5$ tested). Cluster macro-lenses: Sheth–Tormen halo mass function + Dutton–Macciò $c(M,z)$ using $\rho_c$ with a `1.5×` BCG boost (`R_SL_cl = 0.00979 yr^-1` per branch).

### 3.2 Mass-Sheet Invariance, Dilute Optical Depth, and Controlled Validity Domain (`chang_refsdal.py`, `prior_odds.py`)
For a point perturber of redshifted mass $M_{Lz}=M_L(1+z_L)$ embedded in a smooth macro-lens $(\kappa_s,\gamma)$ with $|\mu_{\rm macro}| = |(1-\kappa_s)^2-\gamma^2|^{-1}$, the Fermat potential is the **Chang–Refsdal** lens:
$$\phi(\mathbf{x};\mathbf{y}) = \frac{1}{2}a x_1^2 + \frac{1}{2}b x_2^2 - \ln|\mathbf{x}| - \mathbf{x}\cdot\mathbf{y}, \quad a = 1-\kappa_s-\gamma,\; b = 1-\kappa_s+\gamma,$$
with $|\mu_{\rm macro}| = |ab|^{-1}$ and physical time delay $\Delta t_{ji} = \frac{4 G M_{Lz}}{c^3}\Delta\phi_{ji}$ ($t_0 = 4 G M_\odot / c^3 = 19.702\,\mu\mathrm{s}$). Rescaling $\mathbf{x}=\mathbf{x}'/\sqrt{|b|}$, $\mathbf{y}=\sqrt{|b|}\,\mathbf{y}'$ shows that image multiplicities, relative magnifications $\mu_{j1}$, parities, and delay ratios $r=\Delta t_{32}/\Delta t_{21}$ depend **solely** on $a/b = (1-\tilde\gamma)/(1+\tilde\gamma)$ where $\tilde\gamma=\gamma/(1-\kappa_s)$.

In the dilute single-perturber limit, the expected number of perturbers of species $i$ (surface convergence $\kappa_i$, mass function $p(M)$) placing the source inside cross-section $\mathcal{A}_{\mathcal{C}}(\mu_{\rm macro}, M_{Lz}, z_S)$ is
$$\tau_{\mathcal{C}} = \frac{\kappa_i |\mu_{\rm macro}|}{\pi} \int dM\, p(M)\,\mathcal{A}_{\mathcal{C}}, \qquad P_{\rm dilute}(\mathcal{C}|{\rm SL},\mu_{\rm macro}) = 1 - e^{-\tau_{\mathcal{C}}}.$$
The single-perturber approximation is **controlled only where $\kappa_* |\mu_{\rm macro}| \le 1$**, i.e. $|\mu_{\rm macro}| \le 1/0.15 = 6.67$ for a galaxy lens ($\kappa_*=0.15$) and $|\mu_{\rm macro}| \le 1/0.01 = 100$ for a cluster lens ($\kappa_*=0.01$). Above $|\mu_{\rm macro}| = 1/\kappa_*$, overlapping stellar caustics merge into a dense non-dilute caustic network — breaking the isolated Chang–Refsdal approximation for both stars+remnants and rare PBHs/BHs embedded in the same stellar field. For unit DM ($f=1$), discrete convergence requires the tighter cutoff $\kappa_{\rm tot}|\mu_{\rm macro}|\le 1$ ($|\mu|\le 3$ for Type I SIS). Our 24-point $\mu_{\rm macro}$ grid includes the exact boundaries $\mu=6.6667$ and $\mu=100$ plus dense sampling across $[75, 320]$, integrating cross-sections in smooth $\sinh$-coordinates ($y_k = \eta\sinh u_k$, $\eta=0.05\sqrt{|a|}$, $N=600\times 600$, plus an exact disjoint refinement box around the Type II outside-cusp 2-saddle sliver).

### 3.3 Exact Source-Prior Mapping, PE-Prior Normalization, and Posterior Odds (`prior_odds.py`)
We distinguish four strictly defined quantities:
1. **Conditional lensing probability** $P(\mathcal{C}|{\rm SL},\mu_{\rm macro})$.
2. **Population event-level prior odds** $\Pi_{\rm event}(\mathcal{C}) = R_{\mathcal{C},\rm det} / R_{\rm U,det}$ (O4-detected BBHs before GW231123 conditioning).
3. **GW231123-conditioned window prior odds** $\Pi_{\rm window}(W)$:
$$\Pi_{\rm window}(W) = \int d\log_{10}\mu_{\rm macro}\, \frac{d\tau_{\rm SL}}{d\log_{10}\mu_{\rm macro}}\, P_{\rm astro}(\Lambda\in W\mid {\rm SL},\mu_{\rm macro})\, \frac{[\pi_{\rm astro}/\pi_{\rm PE}]_{\rm L}(\mu_{\rm macro})}{[\pi_{\rm astro}/\pi_{\rm PE}]_{\rm U}},$$
where $d_L(z_S) = d_L^{\rm eff}\sqrt{|\mu_{\rm macro}|}$ maps $\mu_{\rm macro}\mapsto (z_S, m_{1,2})$ and `source_ratio` peaks at **`19,243`** at $\mu_{\rm macro}=125$ ($z_S=4.705, m_1=36.81\,M_\odot$, moving $m_1$ below $m_{\rm break}=37.5\,M_\odot$; `17,122` at $\mu=150$). Notice that $\Pi_{\rm window}(W)$ is a **probability mass** inside window $W$ and shrinks proportionally to the volume of $W$.
4. **PE-prior-normalized effective prior odds $\Pi_{\rm eff}(W)$ and posterior odds $\mathcal{O}_{\rm astro}^{(k)}$:**
In parameter estimation (Liu et al. 2026), the Bayes factor $\mathcal{B}_{\rm PE}^{(k)} = Z_{{\rm L,PE}}^{(k)} / Z_{\rm U,PE}$ is computed under uninformative PE priors $\pi_{\rm PE}(\theta_{\rm det})\,\pi_{\rm PE}(\Lambda_k)$. By Bayes' theorem, reweighting from the PE prior to the astrophysical prior gives the **exact** posterior odds:
$$\mathcal{O}_{\rm astro}^{(k)} = \mathcal{B}_{\rm PE}^{(k)} \times \frac{\left\langle \dfrac{\pi_{\rm astro, L}(\theta_{\rm det}, \Lambda_k)}{\pi_{\rm PE}(\theta_{\rm det})\,\pi_{\rm PE}(\Lambda_k)} \right\rangle_{p_{\rm PE}(\theta_{\rm det}, \Lambda_k \mid d, H_{\rm L}^{(k)})}}{\left\langle \dfrac{\pi_{\rm astro, U}(\theta_{\rm det})}{\pi_{\rm PE}(\theta_{\rm det})} \right\rangle_{p_{\rm PE}(\theta_{\rm det} \mid d, H_{\rm U})}}.$$
Without full posterior samples, replacing the posterior expectation over $\Lambda_k$ by the uniform-box average over the 90% credible window $W_k$ gives the **box-normalized effective prior odds**:
$$\Pi_{\rm eff}(W_k) \equiv \frac{\Pi_{\rm window}(W_k)}{P_{\rm PE}(\Lambda_k \in W_k)}, \qquad \mathcal{O}_{\rm astro}^{(k)} \approx \Pi_{\rm eff}(W_k) \times \mathcal{B}_{\rm PE}^{(k)}.$$
Dividing by $P_{\rm PE}(\Lambda_k \in W_k)$ removes the Occam volume penalty already paid inside $\mathcal{B}_{\rm PE}^{(k)}$ (multiplying $\Pi_{\rm window}(W_k)$ directly by $\mathcal{B}_{\rm PE}^{(k)}$ without dividing by $P_{\rm PE}$ double-counts the Occam penalty and underestimates 2-image odds by `~50×`). Using Liu et al. (2026) Methods priors — $\mu_{j1}\sim\mathrm{LogUniform}[0.01,100]$, $\Delta t_{j,j-1}\sim\mathrm{Uniform}[1,100]\,\mathrm{ms}$, $n_j\sim\mathrm{DiscreteUniform}\{0,0.5,1\}$ (giving $P_{\rm PE}(n_1=n_2)=1/3$ and $P_{\rm PE}({\rm SSD})=2/9$):
- **`2_gw`** ($\mu_{21}\in[0.12,0.49]$, $\Delta t_{21}\in[15,28]\,\mathrm{ms}$, any parity): $P_{\rm PE} = \frac{\ln(0.49/0.12)}{\ln(10^4)}\times\frac{13}{99} = 0.15275\times 0.13131 =$ **`0.020059`** (`1/P_PE = 49.85`).
- **`2_gw_sp`** (same + same parity $n_1=n_2$): $P_{\rm PE} = 0.020059/3 =$ **`0.006686`** (`1/P_PE = 149.56`).
- **`3_full_rect`** ($\mu_{21}\in[0.12,0.49]$, $\mu_{31}\in[0.01,0.09]$, $\Delta t_{21}\in[15,28]\,\mathrm{ms}$, $\Delta t_{32}\in[28,45]\,\mathrm{ms}$, SSD): $P_{\rm PE} = 0.15275\times 0.23856\times\frac{13}{99}\times\frac{17}{99}\times\frac{2}{9} =$ **`1.8260e-4`** (`1/P_PE = 5476`; if ordered delays $1\le \Delta t_{21}<\Delta t_{31}\le 100\,\mathrm{ms}$ are sampled instead of independent consecutive delays $\Delta t_{21}, \Delta t_{32}\in[1,100]\,\mathrm{ms}$, $P_{\rm PE}$ doubles to `3.65e-4` and the 3-image upper-envelope odds halve).
- **`3_full`** (trapezoidal $\Delta t_{21}\in[15,28]\,\mathrm{ms}, r\in[1,3]$, SSD): $P_{\rm PE} = 0.15275\times 0.23856\times\frac{28^2-15^2}{99^2}\times\frac{2}{9} =$ **`4.6187e-4`** (`1/P_PE = 2165`).

**Two essential caveats on box-normalized reweighting:**
1. For **2-image windows (`2_gw`)**, we apply Liu et al.'s actual fixed-$k=2$ NRSur Bayes factor $\log_{10}\mathcal{B}=2.9$ ($\mathcal{B}=794$; XPNR `2.7`, $\mathcal{B}=501$), so no transdimensional $k$-prior factor enters. Section 5.1 explicitly verifies box-size invariance (`outputs/two_image_box_invariance.csv`): shrinking the 2-image box area by `11.3×` around the median `(0.27, 22 ms)` changes $\Pi_{\rm window}$ by `4–26×` while $\Pi_{\rm eff}$ varies by only `~2–2.6×`.
2. For **3-image windows (`3_full_rect`, `3_full`)**, single-perturber merged-saddle support lies **only in the extreme high-$\mu_{21}$, low-$\mu_{31}$, $r\le 1.49$ tail** of the 90% CI box and vanishes near the median `(0.27, 0.04, r=1.73)`. Treating the posterior as uniform across $W_3$ therefore makes $\Pi_{\rm eff}(W_3)\times 10^{3.05}$ a **uniform-box upper envelope** on the true 4D posterior-reweighted single-perturber odds (furthermore, Liu et al.'s transdimensional $\log_{10}\mathcal{B}=3.05$ includes an unquoted discrete power-law prior on $k\in\{1,\dots,6\}$).

### 3.4 Coherent Merging of Nearly-Simultaneous Images and Type I / II Three-Image Geometry (`chang_refsdal.py`)
In a Type I Chang–Refsdal lens ($0<a<b=1$), the 4 images inside the caustic are time-ordered `(min, min, saddle, saddle)` (`morse = 0, 0, 0.5, 0.5`). Along the symmetry axis $y_2=0$, the two saddle points lie at $(x_{1s}, \pm x_{2s})$ with $x_{2s}=\sqrt{1-x_{1s}^2}\sim O(1)$ — well separated in the lens plane ($\sim 2\theta_E$, NOT a caustic catastrophe; with $O(1)$ Hessian eigenvalues and $w_{60\rm Hz}\sim 3\text{–}7$ at $M_{Lz}\sim 400\text{–}950\,M_\odot$, each saddle's Fresnel radius is $\lesssim 0.45\,\theta_E$, so geometric optics applies independently to each saddle up to small $O(1/w)$ diffraction corrections) — and arrive **simultaneously** ($\Delta t_{43}=0$). Their geometric-optics waves therefore superpose coherently:
$$F_{\rm 4img}(f) = \sqrt{|\mu_1|}e^{2\pi i f t_1} + \sqrt{|\mu_2|}e^{2\pi i f t_2} + (-i)\left[\sqrt{|\mu_3|}e^{2\pi i f t_3} + \sqrt{|\mu_4|}e^{2\pi i f t_4}\right].$$
On $y_2=0$, $\mu_3=\mu_4$ and $t_3=t_4$, giving an exact effective single saddle of magnification $\mu_{3+4,\rm eff} = (\sqrt{|\mu_3|}+\sqrt{|\mu_4|})^2 = 4|\mu_3|$ at all frequencies! Off-axis ($y_2>0$, $\Delta t_{43}=t_4-t_3>0$), projecting the saddle pair $S_{34}(f)$ onto a single effective saddle image at the $\sqrt{|\mu|}$-weighted centroid time
$$t_{3,\rm eff} = \frac{s_3 t_3 + s_4 t_4}{s_3 + s_4}, \qquad s_k \equiv \sqrt{|\mu_k|}$$
cancels the linear phase error identically (preserving Morse index `0.5` to $O((f\Delta t_{43})^3)$) and yields the GW231123 O4low band-weighted ($\langle f\rangle = 60.67\,\mathrm{Hz}$, $f_{\rm rms}=64.94\,\mathrm{Hz}$, matching `wave_optics_check.py`) effective magnification and residual fraction:
$$\mu_{3,\rm eff} = \left[s_3\langle\cos(2\pi f(t_3-t_{3,\rm eff}))\rangle_w + s_4\langle\cos(2\pi f(t_4-t_{3,\rm eff}))\rangle_w\right]^2, \qquad \epsilon_{34}^2 = 1 - \frac{\mu_{3,\rm eff}}{\langle|S_{34}(f)|^2\rangle_w}.$$

- **Exact benchmark verification (`outputs/coherent_saddle_benchmark.csv`, $a/b=0.00505$, $\mu_{\rm SIS}=198.0$, $y_1=0.054$, $\Delta t_{21}=22.0\,\mathrm{ms}$, $M_{Lz}=718\,M_\odot$):**

| $y_2$ | $\Delta t_{43}$ [ms] | $\mu_{21}$ | $\mu_{31,\rm single}$ | $\mu_{31,\rm eff}^{\rm DC}$ | $\mu_{31,\rm eff}^{\rm band}$ | $\Delta t_{32,\rm eff}$ [ms] (`raw`) | $r_{\rm eff}$ (`raw`) | `mm(4v3)` | $\Delta\mathrm{SNR}^2(\rho=22)$ | $\epsilon_{34}^2$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000` | `0.000` | `0.4798` | `0.00375` | `0.01499` | `0.01499` | `28.46` (`28.46`) | `1.294` (`1.294`) | `1e-16` | `0.0000` | `0.0000` |
| **`0.010`** | **`0.282`** | **`0.4798`** | **`0.00380`** | **`0.01499`** | **`0.01494`** | **`28.46` (`28.32`)** | **`1.294` (`1.287`)** | **`7.0e-9`** | **`6.8e-6`** | **`1.5e-6`** |
| `0.050` | `1.412` | `0.4798` | `0.00404` | `0.01501` | `0.01380` | `28.44` (`27.76`) | `1.293` (`1.262`) | `4.2e-6` | `0.0041` | `0.0010` |
| `0.070` | `1.977` | `0.4798` | `0.00416` | `0.01502` | `0.01273` | `28.42` (`27.49`) | `1.292` (`1.249`) | `1.6e-5` | `0.0151` | `0.0039` |
| `0.100` | `2.826` | `0.4798` | `0.00435` | `0.01506` | `0.01067` | `28.39` (`27.08`) | `1.290` (`1.231`) | `6.0e-5` | `0.0580` | `0.0174` |
| `0.150` | `4.241` | `0.4799` | `0.00469` | `0.01514` | `0.00670` | `28.30` (`26.42`) | `1.286` (`1.201`) | `2.5e-4` | `0.2421` | `0.1053` |
| `0.300` | `8.507` | `0.4802` | `0.00583` | `0.01560` | `0.00006` | `27.85` (`24.54`) | `1.266` (`1.115`) | `1.6e-3` | `1.5091` | `0.9876` |

Up to $\Delta t_{43} = 2.0\,\mathrm{ms}$ (our fiducial merging threshold, matching `stellar_field.py`), the 4-vs-3 waveform mismatch is $\le 1.6\times 10^{-5}$ ($\Delta\mathrm{SNR}^2 \le 0.015$ at $\rho=22$, completely indistinguishable from a 3-image signal), while for $\Delta t_{43}\gtrsim 4\,\mathrm{ms}$ destructive interference across the GW231123 band naturally drives $\mu_{31,\rm eff}^{\rm band}$ below `0.01` and $\epsilon_{34}^2>0.10$. We apply coherent merging of all adjacent same-parity pairs (both Type I saddles `(3,4)`, Type I minima `(1,2)` near $y_1=0$, and Type II saddles) inside `compute_cr_catalog`, AND evaluate exact physical-mass-dependent delays $\Delta t_{ji} = t_0 M_{Lz}\Delta\phi_{ji}$ (without a fixed $\Delta t_{21}=22\,\mathrm{ms}$ scaling) in `compute_exact_3img_vs_MLz`.

- **Exact merged-saddle $y_2=0$ boundaries (`outputs/three_image_corner_check.csv`):** Because $\mu_{31,\rm eff}=4\mu_{31,\rm single}$ lowers the required $a/b$ by $4\times$, $\Delta\phi_{32}$ increases by $\frac{1}{2}\ln 4 = \ln 2 \approx 0.693$:
  - **Exact NRSur corner `(0.49, 0.01)`:** $a/b = 0.003350$ ($\mu_{\rm SIS} = 298.5$), $y_1=0.04249$, $\Delta\phi_{21}=1.5007$, $\Delta\phi_{32}=2.2348$, **`r = 1.4892`** ($M_{Lz}(22\,\mathrm{ms}) = 744\,M_\odot$).
  - **Exact $r=1.000$ onset inside the NRSur box:** $\mu_{31,\rm eff} = 0.03978$ at $\mu_{21}=0.49$ ($a/b = 0.013249$, $\mu_{\rm SIS}=75.48$), and $\mu_{21}=0.3914$ at $\mu_{31,\rm eff}=0.01$ ($a/b=0.003581$, $\mu_{\rm SIS}=279.3$). Thus single embedded point perturbers enter the exact NRSur 90% box across **$\mu_{\rm SIS}\in[75.48, 298.5]$**.
  - **Exact NRSur median `(0.27, 0.04)` with merging:** $a/b=0.01522$ ($\mu_{\rm SIS}=65.7$), $\Delta\phi_{21}=3.201$, $\Delta\phi_{32}=1.053$, **`r = 0.3290`** — still far below the observed median ratio `38/22 = 1.73`.
  - **Exact Type II / III parity topology (unchanged by coherent merging):** Type II ($a<0<b$) 4-image solutions are `(min, saddle, saddle, saddle)`, so merging any saddle pair leaves `(min, saddle, saddle)` = **DSS** or `(min, saddle)` = DS (never SSD); Type III ($a,b<0$) has at most 2 images outside the dead zone $|y|<2\sqrt{|a|}$.

---

## 4. Quantitative Results

### 4.1 GW231123-Conditioned Window Odds $\Pi_{\rm window}$ and PE-Normalized Effective Odds $\Pi_{\rm eff}$
From `outputs/summary.json` (O4low, GWTC-5.0, smooth $\sinh$ grid $N=600\times 600$, 24 $\mu$ nodes, coherent merging $\Delta t_{\rm merge}=2\,\mathrm{ms}$). Table 4.1A reports **raw window prior odds** $\Pi_{\rm window}(W)$ in format **`full [controlled κ*|μ| ≤ 1]`** (with $M_{\rm opt}\,[M_\odot]$ in parentheses). **All Galaxy full-range values are formal dilute-limit extrapolations**; Cluster values receive ~48–87% from the controlled $|\mu|\le 100$ region.

**Table 4.1A — Window prior odds $\Pi_{\rm window}(W)$ (`full [ctrl]`):**

| Environment / Branch | Config | Macro SL only (`full [ctrl]`) | Stars+Rem (`full [ctrl]`) | PBH strict (`full (M) [ctrl]`) | PBH cons (`full (M) [ctrl]`) | BH all incl. Leo-I (`full (M) [ctrl]`) | BH no-LeoI (`full (M) [ctrl]`) | Unit DM $f=1$ (`full [κ*μ≤1 / κμ≤1]`) | IMBH-GC (`full [ctrl]`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Galaxy I** ($\kappa_*=0.15$, ctrl $\mu\le 6.67$) | `2_broad` | `3.99e-2 [1.13e-2]` | `1.40e-2 [1.34e-3]` | `1.06e-2 (3) [2.96e-4*]` | `1.06e-2 (3) [2.96e-4*]` | `1.32e-2 (5) [8.06e-4]` | `1.55e-2 (7) [1.37e-3*]` | `3.91e-2 [1.04e-2 / 3.09e-3]` | `6.61e-8 [2.00e-9]` |
| **Galaxy I** *(formal extrap.)* | `2_gw` | `3.99e-2 [1.13e-2]` | **`3.02e-5 [0.0]`** | **`1.95e-5 (56) [0.0*]`** | **`9.67e-5 (147) [1.13e-6*]`** | **`2.67e-5 (68) [1.83e-8*]`** | **`4.28e-4 (121) [3.66e-6*]`** | `2.01e-2 [1.16e-3 / 2.58e-4]` | `2.63e-11 [1.17e-12]` |
| **Galaxy I** *(formal extrap.)* | `2_gw_sp` | `3.99e-2 [1.13e-2]` | `2.69e-5 [0.0]` | `1.91e-5 (56) [0.0]` | `9.54e-5 (147) [0.0]` | `2.63e-5 (68) [0.0]` | `4.23e-4 (121) [0.0]` | `1.89e-2 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy I** *(formal extrap.)* | `2_goyal` | `3.99e-2 [1.13e-2]` | `3.86e-5 [0.0]` | `2.20e-5 (56) [0.0*]` | `1.97e-4 (178) [1.59e-6]` | `6.55e-5 (562) [1.56e-6]` | `6.95e-4 (121) [3.78e-6*]` | `2.39e-2 [1.93e-3 / 4.70e-4]` | `7.04e-10 [1.11e-10]` |
| **Galaxy I** *(formal extrap.)* | `3_ssd` | `3.99e-2 [1.13e-2]` | `9.00e-7 [0.0]` | `1.23e-5 (56) [0.0]` | `6.28e-5 (147) [0.0]` | `1.79e-5 (68) [0.0]` | `2.84e-4 (121) [0.0]` | `1.46e-2 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy I** *(exact $M_{Lz}$, formal)* | `3_full` | `3.99e-2 [1.13e-2]` | `0.0 [0.0]` | **`1.08e-9 (209) [0.0]`** | **`1.65e-7 (224) [0.0]`** | **`1.03e-8 (224) [0.0]`** | **`5.73e-7 (224) [0.0]`** | `2.27e-4 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy I** *(exact $M_{Lz}$, formal)* | `3_full_rect` | `3.99e-2 [1.13e-2]` | `0.0 [0.0]` | **`7.84e-11 (339) [0.0]`** | **`2.47e-8 (339) [0.0]`** | **`1.24e-9 (339) [0.0]`** | **`1.01e-7 (339) [0.0]`** | `6.20e-5 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy II** ($\kappa_*=0.15$, ctrl $\mu\le 6.67$) | `2_broad` | `2.40e-2 [2.26e-3]` | `6.50e-3 [1.40e-4]` | `3.16e-3 (3) [3.64e-6*]` | `3.16e-3 (3) [3.64e-6*]` | `3.75e-3 (5) [4.14e-5*]` | `5.75e-3 (8) [1.71e-4]` | `2.40e-2 [2.26e-3 / 0.0]` | `7.42e-8 [2.81e-9]` |
| **Galaxy II** *(formal extrap.)* | `2_gw` | `2.40e-2 [2.26e-3]` | **`1.44e-9 [0.0]`** | `2.49e-8 (316) [1.17e-10*]` | `9.27e-6 (383) [1.19e-7*]` | `3.43e-5 (562) [1.01e-6]` | `4.12e-5 (464) [8.45e-7*]` | `1.71e-2 [8.44e-4 / 0.0]` | `3.52e-9 [2.04e-10]` |
| **Galaxy II** | `3_ssd`/`3_full` | `2.40e-2 [2.26e-3]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Cluster I** ($\kappa_*=0.01$, ctrl $\mu\le 100$) | `2_broad` | `4.97e-3 [4.32e-3]` | `2.92e-4 [1.57e-4]` | `2.23e-3 (3) [1.63e-3]` | `2.23e-3 (3) [1.63e-3]` | `2.62e-3 (5) [2.00e-3]` | `2.95e-3 (7) [2.31e-3]` | `4.97e-3 [4.32e-3 / 0.0]` | `1.59e-8 [9.39e-9]` |
| **Cluster I** | `2_gw` | `4.97e-3 [4.32e-3]` | **`3.59e-7 [2.00e-7]`** | **`4.80e-6 (56) [2.35e-6]`** | **`2.37e-5 (147) [1.27e-5]`** | **`6.57e-6 (68) [3.18e-6]`** | **`1.04e-4 (121) [5.50e-5]`** | `3.65e-3 [3.00e-3 / 0.0]` | `6.13e-12 [1.61e-12]` |
| **Cluster I** | `3_ssd` | `4.97e-3 [4.32e-3]` | `9.93e-9 [2.16e-10]` | `3.03e-6 (56) [1.22e-6]` | `1.57e-5 (147) [8.40e-6]` | `4.43e-6 (68) [1.93e-6*]` | `7.04e-5 (121) [3.69e-5]` | `2.87e-3 [2.22e-3 / 0.0]` | `0.0 [0.0]` |
| **Cluster I** *(exact $M_{Lz}$)* | `3_full` | `4.97e-3 [4.32e-3]` | `0.0 [0.0]` | **`2.58e-10 [2.42e-11*]`** | **`3.99e-8 [3.97e-9]`** | **`2.49e-9 [2.47e-10]`** | **`1.38e-7 [1.37e-8]`** | `5.42e-5 [5.55e-6 / 0.0]` | `0.0 [0.0]` |
| **Cluster I** *(exact $M_{Lz}$)* | `3_full_rect` | `4.97e-3 [4.32e-3]` | `0.0 [0.0]` | **`1.86e-11 [1.17e-12*]`** | **`5.88e-9 [4.59e-10*]`** | **`2.95e-10 [2.14e-11*]`** | **`2.41e-8 [1.98e-9*]`** | `1.47e-5 [1.42e-6* / 0.0]` | `0.0 [0.0]` |
| **Cluster II** ($\kappa_*=0.01$, ctrl $\mu\le 100$) | `2_gw` | `4.97e-3 [4.32e-3]` | `1.95e-11 [1.70e-11]` | `6.69e-9 (316) [3.62e-9*]` | `2.54e-6 (383) [1.60e-6*]` | `9.67e-6 (562) [7.27e-6]` | `1.15e-5 (464) [8.14e-6]` | `3.99e-3 [3.35e-3 / 0.0]` | `1.01e-9 [8.49e-10]` |

*\*Re-optimized controlled ($\kappa_*|\mu|\le 1$) maxima where optimal mass shifts inside the cutoff:*
- Galaxy I `2_gw`: PBH strict `2.24e-8` ($100\,M_\odot$), PBH cons `1.22e-6` ($178\,M_\odot$), BH all `1.80e-7` ($562\,M_\odot$), BH no-LeoI `4.11e-6` ($147\,M_\odot$).
- Galaxy II `2_gw`: PBH strict `3.50e-10` ($464\,M_\odot$), PBH cons `1.98e-7` ($562\,M_\odot$), BH no-LeoI `1.01e-6` ($562\,M_\odot$).
- Cluster I `3_full` / `3_full_rect`: `3_full` PBH strict `2.42e-11` ($224\,M_\odot$); `3_full_rect` all PBH/BH species shift from $M_{\rm opt}=339\,M_\odot$ to $M_{\rm opt,ctrl}=389\,M_\odot$ inside $\mu\le 100$ (values shown in brackets are the re-optimized controlled values; at $339\,M_\odot$, $\Delta t_{32}$ falls just below $28\,\mathrm{ms}$ for $\mu\le 100$).
- Cluster II `2_gw`: PBH strict `4.18e-9` ($383\,M_\odot$), PBH cons `1.75e-6` ($464\,M_\odot$).

**Table 4.1B — PE-prior-normalized effective prior odds $\Pi_{\rm eff} = \Pi_{\rm window}/P_{\rm PE}$ and corrected posterior odds $\mathcal{O}\approx \Pi_{\rm eff}\times\mathcal{B}_{\rm PE}$** (using Liu et al. 2026 fixed-$k=2$ NRSur $\log_{10}\mathcal{B}=2.9$ [$\mathcal{B}=794$] for 2-image configs, and NRSur $\log_{10}\mathcal{B}=3.05$ [$\mathcal{B}=1122$] as a **uniform-box upper envelope** for 3-image configs; controlled values use re-optimized mass where applicable):

| Environment / Config ($1/P_{\rm PE}$) | Regime | Stars+Rem ($\Pi_{\rm eff}\to\mathcal{O}$) | PBH strict ($\Pi_{\rm eff}\to\mathcal{O}$) | PBH cons ($\Pi_{\rm eff}\to\mathcal{O}$) | BH all ($\Pi_{\rm eff}\to\mathcal{O}$) | BH no-LeoI ($\Pi_{\rm eff}\to\mathcal{O}$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Galaxy I `2_gw`** (`49.85×`) | *Formal dilute extrap.* | `1.51e-3 →` **`1.20`** | `9.71e-4 →` **`0.77`** | `4.82e-3 →` **`3.83`** | `1.33e-3 →` **`1.06`** | `2.14e-2 →` **`17.0`** |
| **Galaxy I `2_gw`** (`49.85×`) | Controlled $\mu\le 6.67$ | `0.0 →` **`0.0`** | `1.12e-6 →` **`8.9e-4`** | `6.10e-5 →` **`0.048`** | `8.95e-6 →` **`7.1e-3`** | `2.05e-4 →` **`0.16`** |
| **Galaxy I `2_gw_sp`** (`149.6×`) | *Formal dilute extrap.* | `4.02e-3 →` **`3.19`** | `2.86e-3 →` **`2.27`** | `1.43e-2 →` **`11.3`** | `3.94e-3 →` **`3.13`** | `6.32e-2 →` **`50.2`** |
| **Galaxy II `2_gw`** (`49.85×`) | *Formal dilute extrap.* | `7.16e-8 →` **`5.7e-5`** | `1.24e-6 →` **`9.9e-4`** | `4.62e-4 →` **`0.37`** | `1.71e-3 →` **`1.36`** | `2.05e-3 →` **`1.63`** |
| **Galaxy II `2_gw`** (`49.85×`) | Controlled $\mu\le 6.67$ | `0.0 →` **`0.0`** | `1.75e-8 →` **`1.4e-5`** | `9.89e-6 →` **`7.9e-3`** | `5.06e-5 →` **`0.040`** | `5.06e-5 →` **`0.040`** |
| **Cluster I `2_gw`** (`49.85×`) | **Controlled $\mu\le 100$** | `9.95e-6 →` **`7.9e-3`** | `1.17e-4 →` **`0.093`** | `6.34e-4 →` **`0.50`** | `1.59e-4 →` **`0.13`** | `2.74e-3 →` **`2.18`** |
| **Cluster I `2_gw`** (`49.85×`) | Full $\mu$ | `1.79e-5 →` `0.014` | `2.39e-4 →` `0.19` | `1.18e-3 →` `0.94` | `3.28e-4 →` `0.26` | `5.20e-3 →` `4.13` |
| **Cluster II `2_gw`** (`49.85×`) | **Controlled $\mu\le 100$** | `8.48e-10 →` **`6.7e-7`** | `2.08e-7 →` **`1.7e-4`** | `8.74e-5 →` **`0.069`** | `3.62e-4 →` **`0.29`** | `4.06e-4 →` **`0.32`** |
| **Galaxy I `3_full_rect`** (`5476×`) | *Formal dilute (UB)* | `0.0 →` **`0.0`** | `4.29e-7 →` **`≤4.8e-4`** | `1.35e-4 →` **`≤0.15`** | `6.79e-6 →` **`≤7.6e-3`** | `5.54e-4 →` **`≤0.62`** |
| **Cluster I `3_full_rect`** (`5476×`) | **Controlled $\mu\le 100$ (UB)** | `0.0 →` **`0.0`** | `6.40e-9 →` **`≤7.2e-6`** | `2.51e-6 →` **`≤2.8e-3`** | `1.17e-7 →` **`≤1.3e-4`** | `1.09e-5 →` **`≤0.012`** |

*Note on coherent merging effects on `2_gw`, `3_ssd`, and `IMBH-GC`:* Enabling coherent merging shifts Galaxy I `2_gw` slightly (`stars+rem 2.93e-5 → 3.02e-5`, `+3%`, from the narrow minima-merging strip near $y_1=0$), increases Galaxy I `IMBH-GC` in opposite-parity `2_gw` from `2.50e-13 → 2.63e-11` (`2_gw_sp` stays `0.0`, and $\mathcal{O}\approx 1.0\times 10^{-6}$ remains tiny), and lowers `3_ssd` stars (`4.28e-6 → 9.00e-7`) because 4× saddle brightening near $y_2=0$ pushes the cusp tail above $\mu_{31}=0.09$. Meanwhile, `BH_all < PBH_cons` reflects only the inclusion of the `Leo-I.txt` dynamical bound in `f_BH_all` (`f_BH_noLeoI` consistently exceeds `f_PBH_cons`).

**Selected event-level prior odds $\Pi_{\rm event}=R_{\mathcal{C},\rm det}/R_{\rm U,det}$** (O4low, before GW231123 conditioning; `full [ctrl]`, with full-range `P(C|SL,det)` in parentheses):
- **Galaxy I** *(formal dilute extrapolations)*: `stars_rem` `2_broad = 2.55e-4 [5.80e-5]` (`0.241`), `2_gw = 3.04e-7 [0.0]` (`2.87e-4`), `3_ssd = 3.88e-9 [0.0]`; `pbh_strict` `2_gw = 1.70e-7 [9.17e-11]`, `3_full = 2.40e-12 [0.0]`; `pbh_cons` `2_gw = 1.74e-6 [4.63e-8]`, `3_full = 3.70e-10 [0.0]`; `bh_all` `2_gw = 2.80e-7 [7.94e-10]`, `3_full = 2.35e-11 [0.0]`.
- **Cluster I** *(controlled $\mu\le 100$)*: `stars_rem` `2_broad = 4.70e-6 [2.17e-6]`, `2_gw = 3.70e-9 [1.97e-9]`; `pbh_strict` `2_gw = 4.26e-8 [2.22e-8]`; `pbh_cons` `2_gw = 4.21e-7 [1.79e-7]`, `3_full = 9.84e-11 [2.05e-12]`; `bh_all` `2_gw = 7.08e-8 [3.28e-8]`.

### 4.2 Macro-Magnification Dependence and Isolated Benchmark Cross-Check
In `outputs/gw231123_vs_mu.csv` (Galaxy I), `p_cond_2gw_stars` is `0.0` at every tabulated magnification up to $\mu_{\rm macro}=15$, while `source_ratio` peaks at **`19,243`** at $\mu_{\rm macro}=125$ ($z_S=4.705, m_1=36.81\,M_\odot$). The formal dilute-limit integrand $d\Pi_{\rm win,2gw}/d\log_{10}\mu_{\rm macro}$ peaks deep in the extrapolated regime at $\mu_{\rm macro}=125$ ($\kappa_*|\mu|=18.75$): `5.32e-5` (`stars_rem`, `p_cond_2gw_stars = 0.00345`), `3.45e-5` (`pbh_strict`), and `4.89e-5` (`bh_all`).

**Cross-check vs isolated PM (Cheung et al. 2026 `arXiv:2607.21834`):** At $\log_{10}\mathcal{B}=3.17$, our unnormalized isolated benchmark yields `-3.15` (`PBH_strict`, $M=627\,M_\odot$, vs `-1.55` in `2607.21834`) and `+0.32` (`BH_all`, $938\,M_\odot$, vs `+2.02`). The ~1.6–1.7 dex offset reflects the tighter `LeoT.txt`/`CMB.txt` envelopes in `bradkav/PBHbounds` and our fixed-median approximation (`source_ratio = 14.86`, `+1.17 dex`, vs `+2.24 dex` from full posterior reweighting in `2607.21834`).

### 4.3 Three-Image Coherent-Merging Scan, Merging-Threshold & Box Sensitivity, and Embedded Binary ($N=2$) Test
From `outputs/asymptotic_3img_check.csv` ($750\times 750$ smooth $\sinh$-coordinate grid for Type I SSD in the **exact** NRSur 90% box `[0.12, 0.49] × [0.01, 0.09]`, comparing coherent saddle merging $\Delta t_{43}\le 2\,\mathrm{ms}$ vs incomplete unmerged single-saddle accounting):

| $a/b$ | $\mu_{\rm SIS}$ | `A_3ssd` (merged) | **`A_3full` (merged)** | **`max_r` (merged)** | `A_3ssd` (unmerged) | `A_3full` (unmerged) | `max_r` (unmerged) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.050` | `20.0` | `0.284` | `0.0` | `0.435` | `0.622` | `0.0` | `0.480` |
| `0.020` | `50.0` | `1.280` | `0.0` | `0.841` | `1.326` | `0.0` | `0.834` |
| `0.01325` | `75.5` | `1.396` | `0.0` | `0.999` | `1.324` | `0.0` | `0.982` |
| `0.012` | `83.3` | `1.411` | **`4.51e-4`** | **`1.025`** | `1.287` | `0.0` | `0.988` |
| `0.010` | `100.0` | `1.369` | **`1.52e-3`** | **`1.090`** | `1.230` | `0.0` | `0.980` |
| `0.007` | `142.9` | `1.259` | **`3.17e-3`** | **`1.230`** | `1.146` | `0.0` | `0.957` |
| `0.00505` | `198.0` | `1.183` | **`4.09e-3`** | **`1.331`** | `1.091` | `0.0` | `0.946` |
| `0.004` | `250.0` | `1.073` | **`4.19e-3`** | **`1.425`** | `1.060` | `0.0` | `0.932` |
| `0.00335` | `298.5` | `1.040` | `2.03e-6` | **`1.489`** | `1.040` | `0.0` | `0.927` |
| `0.0025` | `400.0` | `1.018` | `0.0` | `0.928` | `1.018` | `0.0` | `0.924` |

Note that our exact physical-mass-dependent integrator `compute_exact_3img_vs_MLz` (`outputs/summary.json`, `500×500`, 27 $\mu$ nodes) gives ~1.3× larger `3_full` odds than `compute_cr_catalog`'s fixed $\Delta t_{21}=22\,\mathrm{ms}$ scaling (`BH no-LeoI`: `5.73e-7` vs `4.36e-7`), because at $M_{\rm opt}\approx 224\,M_\odot$ the actual delay $\Delta t_{21}\approx 17\,\mathrm{ms}$ makes physical $\Delta t_{43}$ smaller and widens the coherent strip in $y_2$.

**Coherent-merging threshold sensitivity (`outputs/three_image_merging_sensitivity.csv`, exact NRSur 90% box, `compute_exact_3img_vs_MLz`):**

| Coherent-merging criterion | `max_r` | `max_A_3full_rect` | Gal I `3_full` PBH cons / BH no-LeoI | Gal I `3_full_rect` PBH cons / BH no-LeoI | Gal I `3_full_rect` $\Pi_{\rm eff}$ BH no-LeoI | Cl I ctrl `3_full_rect` BH no-LeoI (`Pi_eff`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Delta t_{43}\le 0.5\,\mathrm{ms}$ (band) | `1.486` | `9.38e-4` | `4.07e-8` / `1.41e-7` | `6.09e-9` / `2.49e-8` | `1.36e-4` | `4.14e-10` (`2.27e-6`) |
| $\Delta t_{43}\le 1.0\,\mathrm{ms}$ (band) | `1.486` | `1.87e-3` | `8.08e-8` / `2.80e-7` | `1.22e-8` / `4.99e-8` | `2.73e-4` | `8.39e-10` (`4.60e-6`) |
| **$\Delta t_{43}\le 2.0\,\mathrm{ms}$ (band, fid.)** | **`1.486`** | **`3.74e-3`** | **`1.60e-7` / `5.54e-7`** | **`2.41e-8` / `9.87e-8`** | **`5.40e-4`** | **`1.67e-9` (`9.16e-6`)** |
| $\Delta t_{43}\le 3.0\,\mathrm{ms}$ (band) | `1.486` | `4.60e-3` | `2.33e-7` / `8.08e-7` | `3.51e-8` / `1.44e-7` | `7.86e-4` | `2.51e-9` (`1.38e-5`) |
| Cutoff-free band ($\epsilon_{34}^2\le 0.10$) | `1.486` | `4.80e-3` | `2.98e-7` / `1.03e-6` | `4.28e-8` / `1.75e-7` | `9.60e-4` | `3.44e-9` (`1.88e-5`) |
| $\Delta t_{43}\le 2.0\,\mathrm{ms}$ (DC, no band) | `1.486` | `3.74e-3` | `1.62e-7` / `5.61e-7` | `2.44e-8` / `9.98e-8` | `5.46e-4` | `1.67e-9` (`9.16e-6`) |
| Unmerged (incomplete) | `0.987` | `0.0` | `0.0` / `0.0` | `0.0` / `0.0` | `0.0` | `0.0` (`0.0`) |

Notice the smooth, well-behaved scaling: the cutoff-free band-weighted limit ($\epsilon_{34}^2\le 0.10$, self-regularized by destructive interference around $\Delta t_{43}\sim 4\,\mathrm{ms}$) is only `1.8×` our fiducial $\Delta t_{43}\le 2\,\mathrm{ms}$ value, and DC vs band-weighted at `2 ms` agrees to `1.1%`!

**Box sensitivity WITH coherent saddle merging (`outputs/three_image_box_sensitivity.csv`, $\Delta t_{43}\le 2\,\mathrm{ms}$):**

| Box ($\mu_{21}\times\mu_{31}$) | Exact merged corner $\mu_{\rm SIS}$ (`r`) | `grid_max_r` | Gal I `3_full_rect` PBH cons / BH no-LeoI | Gal I `3_full_rect` $\Pi_{\rm eff}$ BH no-LeoI | Cl I ctrl `3_full_rect` BH no-LeoI (`Pi_eff`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Exact NRSur `[0.12,0.49]×[0.01,0.09]` | `298.5` (`1.489`) | `1.484` | `2.46e-8` / `1.01e-7` | `5.50e-4` | `1.94e-9` (`1.07e-5`) |
| `+0.005` edge `[0.12,0.495]×[0.01,0.09]` | `299.5` (`1.519`) | `1.509` | `2.83e-8` / `1.16e-7` | `6.29e-4` | `2.64e-9` (`1.44e-5`) |
| 2-dec round `[0.115,0.495]×[0.005,0.095]` | `598.5` (`1.761`) | `1.757` | `7.72e-8` / `3.25e-7` | `1.28e-3` | `2.85e-9` (`1.12e-5`) |
| Relaxed XPNR `[0.10,0.52]×[0.005,0.10]` | `608.4` (`1.938`) | `1.919` | `1.63e-7` / `6.84e-7` | `2.06e-3` | `1.88e-8` (`5.65e-5`) |

Even in the relaxed box, `stars+rem` remains `0.0` (requiring $M_L\gtrsim 130\,M_\odot$), while single-perturber PBH/BH `3_full_rect` $\Pi_{\rm eff}$ varies smoothly by only `~3.7×` across all four boxes!

**Embedded binary (`N=2, q_m=0.3`, `outputs/embedded_binary_check.json`, 1500 trials per setting):** Unlike single perturbers (which with coherent merging are restricted to $r\le 1.489$, $\mu_{21}\ge 0.391$ at $\mu_{\rm macro}\ge 75.5$ in the exact box), an embedded binary reaches the **median/interior** of the exact box at moderate macro-magnification: Type I $\mu=10$ gives `9/1500` SSD, `1/1500` FULL (`r=1.92, mu21=0.343, mu31=0.044`, $M_{{\rm tot},z}\sim 3200\,M_\odot$); $\mu=30$ gives `22/1500` SSD, `8/1500` FULL (`r=2.56, mu21=0.468, mu31=0.071`, $M_{{\rm tot},z}\sim 4850\,M_\odot$).

### 4.4 Non-Dilute Exact Multi-Star Embedded Fields (`stellar_field.py`)
Exact $N$-body ray-shooting with elliptical Gauss-theorem background subtraction, triangle-split root finding, and Newton polishing (`max_imgs=2048`, `nx` up to `800`, exact Chabrier `[0.1,1.5]` mean `0.3601 M_sun`, coherent 2-ms image clustering; validated: $N=0$ returns $\mu=10.0$ exact; $N=1$ matches `chang_refsdal.py` to 8 digits; `n_fail=0`). Key rows from `outputs/stellar_field_results.csv` ($z_L=0.5$ unless labeled):

| Label | $\mu_{\rm macro}$ | $n_{\rm real}$ | $\langle N_*\rangle$ | $\langle N_{\rm img}\rangle$ | `flux_ratio` | `dt_q50` [ms] | `dt_q95` [ms] | `dt_max` [ms] | `p(MM>0.01)` | `p_2broad_merged` | `p_2gw_merged` (`95%` UL) | `p_2gw_top2_cl_clean` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gal_k0.15_I` | 3 | 150 | 17.8 | 17.0 | 1.16 | 0.12 | 0.46 | 1.21 | 0.00 | 0.00 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 10 | 150 | 63.7 | 58.4 | 0.93 | 0.46 | 1.73 | 2.79 | 0.04 | 0.013 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 50 | 150 | 283.2 | 259.3 | 0.96 | 3.38 | 8.17 | 9.58 | 0.74 | 0.247 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 100 | 150 | 587.6 | 530.6 | 0.85 | 7.41 | 14.96 | 17.87 | 0.90 | 0.573 | `0/150` (`0.020`) | `0/150` |
| **`gal_k0.15_I_zL1p27`** | **100** | **300** | **645.2** | **580.4** | **0.84** | **12.27** | **30.30** | **37.38** | **0.95** | **0.603** | **`0/300` (`0.010`)** | **`1/300` (`0.0033`)** |
| `gal_k0.15_II` | 100 | 150 | 587.6 | 531.7 | 0.90 | 7.49 | 13.38 | 17.46 | 1.00 | 0.727 | `0/150` (`0.020`) | `0/150` |
| `cl_k0.01_I` | 30 | 150 | 3.3 | 4.6 | 0.92 | 0.00 | 0.34 | 0.51 | 0.00 | 0.00 | `0/150` (`0.020`) | `0/150` |
| `cl_k0.01_I` | 300 | 150 | 29.2 | 34.1 | 0.98 | 0.86 | 2.89 | 3.80 | 0.007 | 0.053 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_mBH80_I` | 50 | 120 | 538.1 | 480.5 | 0.87 | 3.66 | 13.85 | 20.23 | 0.77 | 0.358 | `0/120` (`0.025`) | `0/120` |
| `gal_mono10Msun_I` | 30 | 100 | 42.7 | 43.5 | 0.97 | 20.59 | 33.86 | 40.31 | 0.99 | 0.750 | `0/100` (`0.030`) | `1/100` (`0.010`) |
| `hybrid_M30_f1e-03_I` | 30 | 120 | 225.9 | 205.1 | 0.95 | 1.69 | 5.18 | 7.37 | 0.49 | 0.142 | `0/120` (`0.025`) | `0/120` |

At $\mu=100$, the formal dilute `p_cond_2gw_stars` is `0.0014` ($z_L=0.5$) to `0.0029` ($\langle z_L\rangle=1.274$), predicting only `~0.22–0.43` events in 150 trials (`0/150` gives `95%` UL `0.020`, so `0/150` does not test the dilute rate). At $z_L=1.274$ (`n_real=300`), `dt_q95 = 30.3 ms` straddles the GW231123 window; earliest-pair matching gives `0/300` (`95%` UL `0.0099`), while brightest-2-cluster matching ($\ge 70\%$ of cluster flux) gives `1/300 = 0.0033` (comparable to dilute `0.0029`).

**Exact 2D multi-star wave-optics diffraction ensembles (`multistar_wave_optics.py`, `outputs/multistar_wave_optics_validation.csv`, `outputs/multistar_wave_optics.csv`):** Because $0.36\,M_\odot$ stars have $w_{60\rm Hz}\sim 0.003\ll 1$ individually, we directly evaluate the exact 2D Kirchhoff integral $F_{\rm WO}^{N_*}(f) = \frac{w}{2\pi i}\int d\mathcal{A}(\tau)\,e^{i w\tau}$ over $N_*\sim 1{,}900\text{–}43{,}000$ Chabrier+remnant stars per realization using zero-padded $2N\times 2N$ FFT convolution in isotropic macro-coordinates $u_1=\sqrt{a}x_1, u_2=\sqrt{b}x_2$ plus exact piecewise-linear triangle-area $d\mathcal{A}/d\tau$ integration and GW231123 O4low matched-filter 1-image and 2-image fitting ($\mu_{21}\in[0.01,1]$, $\Delta t_{21}\in[2,60]\,\mathrm{ms}$, $\Delta n\in\{0,0.5,1\}$). Validations: $N_*=0$ gives `mm = 2.17e-6`; $N_*=1$ benchmark vs exact polar `F_cr_wo` gives `mm = 8.24e-5` (`N=1024`) / `9.35e-4` (`N=512`); a 33,799-star galaxy realization ($\mu=100, \kappa_*=0.15$) converges across `N=512→1024` to `mm_time = 2.51e-5` and across `T=90→135 ms` to `1.64e-3`; and ensemble-mean flux conservation $\langle|F|^2\rangle/|\mu_{\rm macro}| = 0.975\text{–}1.043$ holds across all 7 ensembles (1,750 realizations):

| Ensemble (`m_bh_max`) | $\kappa_*|\mu|$ | $\langle N_*\rangle$ | $n_{\rm real}$ | $\langle|F|^2\rangle/\mu$ | `mm1` med (`>1%`) | `mm2` med | $\widehat{\Delta t}_{21}$ med (`p90`) [ms] | `2_gw` sig / `mm2≤1%` / `≤0.5%` | `3_full_rect` SSD sig / `mm3≤1%` / `≤0.5%` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gal_I_mu10_zL0p5` (`27`) | `1.5` | `13,504` | `150` | `0.986` | `0.0015` (`2.0%`) | `0.0007` | `3.5` (`8.0`) | `0 / 0 / 0` | `0 / 0 / 0` |
| `gal_I_mu30_zL0p5` (`27`) | `4.5` | `23,389` | `150` | `0.975` | `0.0045` (`16%`) | `0.0016` | `7.0` (`18.1`) | `0 / 0 / 0` | `0 / 0 / 0` |
| `gal_I_mu100_zL0p5` (`27`) | `15.0` | `42,703` | `200` | `0.989` | `0.0146` (`65%`) | `0.0047` | `9.5` (`22.0`) | `3 / 0 / 0` | `0 / 0 / 0` |
| **`gal_I_mu100_zL1p27` (`27`)** | **`15.0`** | **`28,351`** | **`500`** | **`1.043`** | **`0.0240` (`77.6%`)** | **`0.0069`** | **`10.5` (`26.1`)** | **`10 / 3 / 0`** | **`4 / 1 / 0`** |
| `gal_I_mu100_zL1p27` (`80`) | `15.0` | `27,992` | `250` | `1.000` | `0.0648` (`90.4%`) | `0.0163` | `13.5` (`38.2`) | `20 / 2 / 0` | `13 / 1 / 0` |
| `gal_I_mu200_zL1p27` (`27`) | `30.0` | `40,095` | `250` | `0.984` | `0.0530` (`95.2%`) | `0.0160` | `14.0` (`29.6`) | `31 / 2 / 0` | `17 / 0 / 0` |
| `cl_I_mu100_zL1p27` (`27`) | `1.0` | `1,890` | `250` | `1.001` | `0.0013` (`1.6%`) | `0.0005` | `3.0` (`14.1`) | `0 / 0 / 0` | `0 / 0 / 0` |

Three physical conclusions emerge directly from exact 2D multi-star wave optics: (i) wave optics does **not** wash out the non-dilute galaxy caustic network — collective star clusters at $\kappa_*|\mu|=15\text{–}30$ produce strong GW231123 distortions (`77.6–95.2%` have `mm1 > 0.01`, $\Delta\mathrm{SNR}^2>9.7$ at $\rho=22$), whereas controlled cluster fields at $\kappa_*|\mu|=1.0$ remain quiet (`1.6%` above `0.01`, `0/250` in `2_gw` or `3_full_rect`); (ii) at the GW231123 peak ($\mu=100, z_L=1.274, m_{\rm BH,max}=27\,M_\odot$), `10/500 = 0.020` best-fit 2-image waveforms land in `2_gw` with $\Delta\mathrm{mm}\ge 0.01$, **`3/500 = 0.0060`** achieve loose 2-image residual `mm2 <= 0.01`, and **`0/500` (`95%` UL `0.0060`)** achieve a strictly clean 2-image residual `mm2 <= 0.005` — tightly bracketing the dilute extrapolation `0.0029` to within a factor of ~2; and (iii) extending each same-parity `2_gw` seed to a 3-image **SSD** fit reveals that collective non-dilute ordinary stellar fields ($m\le 27\,M_\odot$, which have `0.0` single-perturber 3-image probability) populate the exact 4D `3_full_rect` box in **`4/500` (`1/500 = 0.0020` with `mm3 <= 0.01`, `0/500` with `mm3 <= 0.005`)** at $\mu=100$ (`13/250` with `1/250` `<= 0.01` at $m_{\rm BH,max}=80\,M_\odot$; `17/250` with `0/250` `<= 0.01` at $\mu=200$), demonstrating that deep non-dilute multi-star wave optics opens a collective multi-image channel absent from the single-perturber limit and requires full $\mu$-integrated Bayesian likelihood mapping to settle galaxy-lens odds.

### 4.5 Wave-Optics vs Geometric-Optics Boundary (`wave_optics_check.py`)
1. **Isolated point-mass `mpmath` Kummer ${}_1F_1$ checks (`outputs/wave_optics_check.csv`):** Exact `mpmath` (`dps=30`) amplification factors weighted by `O4low` in `[20, 150]` Hz at $y=0.5$: $M_{Lz}=1, 10, 30, 100, 300, 1000\,M_\odot$ give $w_{60\rm Hz} = 0.0074, 0.074, 0.223, 0.743, 2.23, 7.43$, `mm(WO, unlensed)` $= 2.0\times 10^{-5}, 5.7\times 10^{-4}, 2.1\times 10^{-3}, 7.6\times 10^{-3}, 0.015, 0.161$, and `mm(WO, GO)` $= 2.3\times 10^{-5}, 6.3\times 10^{-4}, 2.1\times 10^{-3}, 3.3\times 10^{-3}, 1.6\times 10^{-3}, 6.1\times 10^{-4}$. Thus isolated stellar-mass lenses ($M\lesssim 30\,M_\odot$) produce negligible wave-optics mismatch (`<=0.2%`), while GW231123-scale single-perturber masses ($M_{Lz}\sim 380\text{–}950\,M_\odot$ for merged-saddle 3-image lenses) lie well in the geometric-optics regime.
2. **Exact 2D embedded Chang–Refsdal wave-optics diffraction checks (`outputs/cr_wave_optics_check.csv`):** To verify coherent saddle merging directly in first-principles embedded wave optics (without relying on the isolated point-mass proxy), `wave_optics_check.py` evaluates the exact 2D Kirchhoff integral $F_{\rm WO}^{\rm CR}(w) = \frac{w}{2\pi i}\int d^2x\,e^{i w\phi(\mathbf{x};\mathbf{y})} = \frac{w}{2\pi i}\int d\mathcal{A}(\tau)\,e^{i w\tau}$ in elliptical polar coordinates $x_1=(R/\sqrt{a})\cos\theta$, $x_2=(R/\sqrt{b})\sin\theta$ (where $\phi(R,\theta)$ is strictly convex in $R>0$). Validated against exact `mpmath` ${}_1F_1$ at $a=b=1, y=0.5$ across $w\in[1,7]$ to maximum complex relative error **`3.62e-5`**, and tested at the Type I coherent-saddle benchmark ($a/b=0.00505, y_1=0.054$) and exact corner ($a/b=0.00335, y_1=0.04249$):

| Case ($a/b, y_2, M_{Lz}$) | $w_{60\rm Hz}$ | $\Delta t_{43}$ [ms] | $\mu_{31,\rm eff}^{\rm GO}$ | $\mu_{31,\rm eff}^{\rm WO,fit}$ | `mm(WO, GO4)` | **`mm(WO, GO3_mrg)`** | `mm(WO, GO3_unm)` | `mm(WO, GO2)` | $\Delta\mathrm{SNR}^2_{\rho=22}$ (`mrg` / `unm`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `bench` ($y_2=0.00, 718\,M_\odot$) | `5.33` | `0.00` | `0.01499` | `0.01434` | `7.04e-5` | **`7.04e-5`** | `1.12e-3` | `4.55e-3` | `0.068` / `1.09` |
| `bench` ($y_2=0.01, 718\,M_\odot$) | `5.33` | `0.28` | `0.01494` | `0.01429` | `7.02e-5` | **`7.01e-5`** | `1.08e-3` | `4.53e-3` | `0.068` / `1.05` |
| `bench_hi` (`4096×0.002` check) | `5.33` | `0.28` | `0.01494` | `0.01429` | `7.02e-5` | **`7.01e-5`** | `1.08e-3` | `4.53e-3` | `0.068` / `1.05` |
| `bench_t200` ($\tau_{\rm span}=200$) | `5.33` | `0.28` | `0.01494` | `0.01429` | `7.02e-5` | **`7.01e-5`** | `1.08e-3` | `4.53e-3` | `0.068` / `1.05` |
| `bench` ($y_2=0.01, 400\,M_\odot$) | `2.97` | `0.16` | `0.01497` | `0.01172` | `3.82e-4` | **`3.82e-4`** | `1.11e-3` | `4.79e-3` | `0.370` / `1.08` |
| `bench` ($y_2=0.01, 950\,M_\odot$) | `7.06` | `0.37` | `0.01490` | `0.01448` | `5.30e-5` | **`5.29e-5`** | `1.15e-3` | `4.76e-3` | `0.051` / `1.11` |
| `bench` ($y_2=0.07, 718\,M_\odot$) | `5.33` | `1.98` | `0.01273` | `0.01212` | `6.52e-5` | **`7.48e-5`** | `8.70e-4` | `3.87e-3` | `0.072` / `0.84` |
| `corner` ($y_2=0.00, 744\,M_\odot$) | `5.53` | `0.00` | `0.01000` | `0.00959` | `5.21e-5` | **`5.21e-5`** | `7.60e-4` | `3.05e-3` | `0.050` / `0.74` |

Doubling angular/time-delay resolution (`n_theta=2048→4096`, `dtau=0.004→0.002`) or doubling the integration window (`tau_span=100→200`) reproduces every diagnostic to 4 significant digits. At the benchmark ($M_{Lz}=718\,M_\odot$), exact 2D wave optics matches the coherently merged 3-image template to `mm = 7.01e-5` ($\Delta\mathrm{SNR}^2=0.068$ at $\rho=22$) — `15×` better than the unmerged single-saddle template (`1.08e-3`) and `65×` better than the 2-image template (`4.53e-3`) — with only a `-4.4%` diffraction shift on the merged saddle peak (`0.01494 → 0.01429`; `-2.8%` at $950\,M_\odot$, `-21.7%` at the lower mass edge $400\,M_\odot$, and `mm = 7.48e-5` right at our $\Delta t_{43}=1.98\,\mathrm{ms}$ merging threshold).
3. **Foreground stellar-field saddle decoherence check (`outputs/stellar_saddle_coherence_check.csv`):** Because the two Type I saddles sit at $(x_{1s},\pm x_{2s})$ with unmagnified $|\mu_{3,4}|\approx 0.50$, testing 400 Poisson realizations of Chabrier+remnant stellar fields ($R=20\,\theta_E$) around a $340\,M_\odot$ ($M_{Lz}=718\,M_\odot$) perturber shows that the dipole-subtracted differential stellar Fermat delay $|\delta\Delta t_{43}|$ between the two saddles has median **`0.073 ms`** (`90th pct 0.305 ms`, `100% <= 2 ms`) in a cluster ($\kappa_*=0.01$, $\langle N_*\rangle\approx 3{,}319$) and **`0.575 ms`** (`90th pct 1.824 ms`, `92% <= 2 ms`) in a galaxy ($\kappa_*=0.15$, $\langle N_*\rangle\approx 49{,}791$). Thus coherent saddle merging is physically preserved in our controlled cluster regime ($\kappa_*|\mu|\le 1$), while the breakdown of the single-perturber approximation in galaxies at $\mu\sim 150\text{–}250$ is driven specifically by micro-caustic splitting of the strongly magnified minima ($\kappa_*|\mu_{1,2}|\sim 22\text{–}38\gg 1$).

---

## 5. Convergence, Box-Size Invariance, and Sensitivity Tables

### 5.1 Numerical Convergence and 2-Image Box-Size Invariance
- **Chang–Refsdal quadrature convergence** (`outputs/chang_refsdal_convergence.csv`, smooth $\sinh$-coordinates with coherent merging; production `N=600`, checked at `N=150, 300, 600, 1200` and `2x` domain):
  - Type I $\mu=30$: `A4`: `3.710 → 3.711 → 3.711 → 3.711` (`2x=3.710`); `A_2gw`: `1.548 → 1.544 → 1.546 → 1.546`; `A_3ssd`: `0.656 → 0.653 → 0.653 → 0.653`.
  - Type I $\mu=100$: `A4`: `5.059 → 5.045 → 5.044 → 5.043`; `A_2gw`: `1.796 → 1.808 → 1.810 → 1.811`; `A_3full`: `2.16e-3 → 1.64e-3 → 1.61e-3 → 1.48e-3` (`2x=1.48e-3`).
  - Type I $\mu=180$ (near merged `3_full` peak): `A_2gw`: `1.855 → 1.850 → 1.845 → 1.847`; `A_3full`: `3.68e-3 → 3.81e-3 → 3.82e-3 → 3.77e-3` (`2x=3.90e-3`); `max_r`: `1.302 → 1.281 → 1.291 → 1.307`.
  - Type I $\mu=220$ (merged `3_full` peak): `A_2gw`: `1.883 → 1.853 → 1.852 → 1.853`; `A_3full`: `4.36e-3 → 4.01e-3 → 4.29e-3 → 4.29e-3` (`2x=4.18e-3`); `max_r`: `1.378 → 1.356 → 1.367 → 1.372`.
  - Type II $\mu=30$: `A4`: `1.098 → 1.102 → 1.104 → 1.104`; `A_2gw`: `1.247 → 1.252 → 1.251 → 1.251`; `A_3ssd = A_3full = 0.0` at all $N$.
- **2-image box-size invariance test (`outputs/two_image_box_invariance.csv`):** Shrinking the 2-image window around the NRSur median `(0.27, 22 ms)` by `11.3×` in PE prior volume confirms that $\Pi_{\rm eff} = \Pi_{\rm window}/P_{\rm PE}$ stabilizes within `~2–2.6×` (whereas unnormalized $\Pi_{\rm window}$ drops by `4–26×`):

| Window ($\mu_{21}\times\Delta t_{21}$) | $P_{\rm PE}$ (`1/P_PE`) | Gal I Stars $\Pi_{\rm win}\to\Pi_{\rm eff}$ | Gal I PBH cons $\Pi_{\rm win}\to\Pi_{\rm eff}$ | Cl I ctrl Stars $\Pi_{\rm win}\to\Pi_{\rm eff}$ | Cl I ctrl PBH cons $\Pi_{\rm win}\to\Pi_{\rm eff}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Full 90% `[0.12,0.49]×[15,28]` ms | `0.02006` (`49.9`) | `3.01e-5 → 1.50e-3` | `9.65e-5 → 4.81e-3` | `1.99e-7 → 9.94e-6` | `1.27e-5 → 6.33e-4` |
| Mid 50% `[0.18,0.39]×[18.5,25]` ms | `0.00551` (`181`) | `4.57e-6 → 8.29e-4` | `4.30e-5 → 7.79e-3` | `3.05e-8 → 5.54e-6` | `5.66e-6 → 1.03e-3` |
| Tight `[0.22,0.33]×[20,24]` ms | `0.00178` (`562`) | `1.16e-6 → 6.50e-4` | `2.22e-5 → 1.25e-2` | `7.81e-9 → 4.39e-6` | `2.96e-6 → 1.66e-3` |

- **Smooth 2D & 4D mock-posterior importance-reweighting check (`outputs/smooth_posterior_reweighting.csv`):** To test how well uniform-box ratios $\Pi_{\rm eff}=\Pi_{\rm window}/P_{\rm PE}$ approximate continuous posterior reweighting $\int d\Lambda\,p(\Lambda|d)\,[\pi_{\rm astro}(\Lambda)/\pi_{\rm PE}(\Lambda)]$, we fit $C^0$ two-piece normal posteriors matching Liu et al. (2026) Table 1 (5%, 50%, 95%) quantiles to $10^{-13}$ and integrate directly over the Type I Chang–Refsdal source plane (testing $\rho = 0, \pm 0.5$ in 2D, and separating strictly in-90%-box vs full-tail genuinely effective-3-image [merged or $\mu_{41}<0.01$] vs 3-of-4 support in 4D):

| Reweighting model ($\log_{10}\mathcal{B}_{\rm ref}$) | Gal I Stars $\Pi_{\rm eff}$ ($\mathcal{O}$) | Gal I PBH cons $\Pi_{\rm eff}$ ($\mathcal{O}$) | Gal I BH all / no-LeoI $\Pi_{\rm eff}$ ($\mathcal{O}$) | Cl I ctrl Stars $\Pi_{\rm eff}$ ($\mathcal{O}$) | Cl I ctrl PBH cons $\Pi_{\rm eff}$ ($\mathcal{O}$) | Cl I ctrl BH no-LeoI $\Pi_{\rm eff}$ ($\mathcal{O}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Uniform box `2_gw` (`2.9`, Table 4.1B) | `1.51e-3` (`1.20`) | `4.82e-3` (`3.83`) | `1.33e-3` / `2.14e-2` (`1.06` / `17.0`) | `9.95e-6` (`7.9e-3`) | `6.34e-4` (`0.50`) | `2.74e-3` (`2.18`) |
| `2img_smooth` ($\rho = 0.0$, `2.9`) | `1.86e-3` (`1.48`) | `6.12e-3` (`4.87`) | `1.03e-3` / `2.44e-2` (`0.82` / `19.4`) | `1.16e-5` (`9.2e-3`) | `8.12e-4` (`0.65`) | `3.04e-3` (`2.42`) |
| `2img_smooth` ($\rho = +0.5$ / $-0.5$) | `3.54e-3` / `1.01e-3` | `5.37e-3` / `7.47e-3` | `2.30e-2` / `2.60e-2` *(no-LeoI)* | `2.10e-5` / `6.28e-6` | `7.14e-4` / `9.81e-4` | `2.89e-3` / `3.23e-3` |
| Uniform box `3_full_rect` (`3.05`, UB) | `0.0` (`0.0`) | `1.35e-4` (`≤0.15`) | `6.79e-6` / `5.54e-4` (`≤7.6e-3` / `≤0.62`) | `0.0` (`0.0`) | `2.51e-6` (`≤2.8e-3`) | `1.09e-5` (`≤0.012`) |
| `3img_smooth_in90` (`3.05`, inside 90%) | `0.0` (`0.0`) | `1.44e-5` (`0.016`) | `7.22e-7` / `5.88e-5` (`8.1e-4` / `0.066`) | `0.0` (`0.0`) | `1.40e-7` (`1.6e-4`) | `6.03e-7` (`6.8e-4`) |
| `3img_smooth_all_eff3` (`3.05`, full tails) | `5.74e-11` (`6.4e-8`) | `3.49e-4` (`0.39`) | `1.70e-3` / `1.70e-3` (`1.91` / `1.91`) | `1.06e-13` (`1.2e-10`) | `3.68e-5` (`0.041`) | `1.82e-4` (`0.205`) |
| `3img_smooth_all_3of4` (`3.05`, incl. unm) | `5.74e-11` (`6.4e-8`) | `3.72e-4` (`0.42`) | `1.82e-3` / `1.82e-3` (`2.04` / `2.04`) | `1.06e-13` (`1.2e-10`) | `4.40e-5` (`0.049`) | `2.22e-4` (`0.249`) |

Two key conclusions follow: (i) for **2-image lensing**, uncorrelated smooth 2D posterior reweighting agrees with our uniform-box $\Pi_{\rm eff}(\texttt{2\_gw})$ to **`11–28%`** across all species and environments (and within `~1.9×` even at $\rho=\pm 0.5$); (ii) for **3-image single-perturber lensing**, exact smooth weighting *inside* the 90% box (`3img_smooth_in90`) is **`9.4×` lower** in Galaxy I and **`18×` lower** in controlled Cluster I than uniform-box `3_full_rect` (confirming that uniform-box `3_full_rect` is a ~10–18× upper envelope inside the 90% box), whereas if the true 4D posterior carries smooth outer-tail density at $\mu_{21}\in[0.50, 0.70]$, genuinely effective-3-image configurations (`3img_smooth_all_eff3`, accounting for 93–94% of total `3of4` galaxy weight and 82–84% in clusters, peaking near $M\sim 500\,M_\odot$ where `f_BH_all == f_BH_noLeoI`) lift the PBH/BH odds to `3.49e-4–1.70e-3` (Galaxy I formal dilute $\mathcal{O}\approx 0.39\text{–}1.91$; controlled Cluster I `0.041–0.205`, while `stars+rem` stays `5.7e-11`, $\mathcal{O}\approx 6.4\times 10^{-8}$). This quantifies why Liu et al.'s actual joint 4D posterior samples — specifically the $\mu_{21}>0.49$ tail — are decisive for single-perturber 3-image odds.

- **Monte Carlo / quadrature convergence** (`outputs/mc_convergence.csv`, `n_mc = 10k..160k`, `n_z_sl = 20..60`): `gw_gal_I_2gw_stars` converges to `0.002%` (`3.0210e-5 → 3.0216e-5`), `R_U_det` shifts `0.8%` (`110.72 → 109.82`), and `R_SL_gal_I` shifts `3.4%` (`0.1173 → 0.1133`).
- **Stellar-field finite-box convergence** (`outputs/stellar_field_convergence.csv`, `gal_k0.15_I mu=10`): increasing padding (`r_pad_sigma = 3..6`) raises $\langle N_*\rangle$ `43.5 → 120.1` and `dt_q95` `1.24 → 2.53 ms` due to rare distant heavy BH remnants (5–27 $M_\odot$), limiting strict tail convergence in finite boxes.

### 5.2 Astrophysical & Macro-Lens Sensitivities
From `outputs/sensitivity_table.csv` (Galaxy I formal dilute-limit window extrapolations $\Pi_{\rm window}$, with controlled $\kappa_*|\mu|\le 1$ values in brackets; multiply `2_gw` by `49.85` for $\Pi_{\rm eff}$):

| Scenario | `I_SL_only` | `I_2gw_stars [ctrl]` | `I_2gw_pbh_cons [ctrl]` | `I_2gw_bh_all [ctrl]` | `I_3ssd_stars` | `I_3full_bh_all` *(catalog)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `fiducial_GWTC5` | `3.99e-2` | `3.02e-5 [0.0]` | `9.67e-5 [1.13e-6]` | `2.67e-5 [1.82e-8]` | `9.00e-7` | `8.12e-9` |
| `alpha2_low_3p8` / `high_6p8` | `1.68e-2` / `1.07e-1` | `5.34e-6 [0]` / `1.44e-4 [0]` | `1.90e-5 [7.29e-7]` / `4.46e-4 [1.66e-6]` | `4.84e-6 [1.00e-8]` / `1.28e-4 [3.07e-8]` | `1.30e-7` / `4.92e-6` | `1.18e-9` / `4.43e-8` |
| `alpha2_4p8_FullPop` | `2.80e-2` | `1.57e-5 [0.0]` | `5.16e-5 [9.56e-7]` | `1.39e-5 [1.46e-8]` | `4.35e-7` | `3.94e-9` |
| `beta_q_0p3` / `1p8` | `5.97e-2` / `2.57e-2` | `4.62e-5 [0]` / `1.92e-5 [0]` | `1.48e-4 [1.66e-6]` / `6.16e-5 [7.26e-7]` | `4.09e-5 [2.69e-8]` / `1.70e-5 [1.17e-8]` | `1.40e-6` / `5.69e-7` | `1.26e-8` / `5.15e-9` |
| `spin_TGMM_15pct_hi` | `2.72e-3` | **`2.06e-6 [0.0]`** | `6.58e-6 [7.67e-8]` | `1.82e-6 [1.24e-9]` | `6.12e-8` | `5.53e-10` |
| `spin_flat` | `1.70e-3` | `1.29e-6 [0.0]` | `4.12e-6 [4.80e-8]` | `1.14e-6 [7.76e-10]` | `3.83e-8` | `3.46e-10` |
| `redshift_PL_zmax4` | `6.63e-2` | `8.26e-5 [0.0]` | `2.14e-4 [9.50e-7]` | `5.62e-5 [1.54e-8]` | `0.0` | `1.58e-9` |
| `kstar_0p05` / `0p25` / `radial` | `3.99e-2` | `1.01e-5 [1.88e-8]` / `5.03e-5 [0]` / `2.98e-5 [0]` | `1.25e-4 [8.02e-6]` / `6.83e-5 [2.02e-7]` / `9.76e-5 [1.47e-6]` | `3.45e-5 [1.02e-6]` / `1.89e-5 [0]` / `2.69e-5 [4.85e-8]` | `3.00e-7` / `1.50e-6` / `8.94e-7` | `1.05e-8` / `5.78e-9` / `8.15e-9` |
| `m_bh_max_50` / `80` | `3.99e-2` | **`1.87e-4 [0]` / `7.79e-4 [6.69e-7]`** | `9.67e-5 [1.13e-6]` | `2.67e-5 [1.82e-8]` | `6.76e-5` / `4.73e-4` | `8.12e-9` |
| `fixed_dLeff_2099` | `1.84e-2` | `3.83e-5 [0.0]` | `1.92e-4 [1.58e-7]` | `4.85e-5 [4.17e-9]` | `2.33e-6` | `7.91e-9` |
| `lowspin_4376` | `9.00e-2` | `5.83e-5 [0.0]` | `1.69e-4 [2.94e-6]` | `4.69e-5 [5.95e-8]` | `9.58e-7` | `8.93e-9` |

**Macro-lens $\kappa/\gamma$ sweep (`outputs/mass_sheet_sensitivity.csv`):** for $\kappa/\gamma = 0.5 / 1.0 / 1.5$, Galaxy I `2_gw` stars gives `3.82e-5 / 3.13e-5 / 2.66e-5`, `pbh_cons` gives `7.27e-5 / 9.64e-5 / 9.15e-5`, and `3_full` `bh_noLeoI` gives `3.72e-7 / 4.35e-7 / 2.19e-7`.

**`mean_mu1` magnification-feedback check (`outputs/summary.json['mean_mu1_feedback_check']`):** Across Type I `2_gw`, the leading micro-image carries $\langle|\mu_1|/|\mu_{\rm macro}|\rangle = 0.934, 0.842, 0.833$ at $\mu_{\rm macro}=10, 100, 220$. Feeding $\mu_{\rm tot} = \mu_{\rm macro}\langle|\mu_1|/|\mu_{\rm macro}|\rangle$ back into `source_prior_ratio_at_mu` shifts Galaxy I `2_gw` odds by only **`-7.3%`** (`stars+rem`, ratio `0.927`), **`-5.5%`** (`pbh_cons`, `0.945`), and **`-5.1%`** (`bh_noLeoI`, `0.949`), and controlled Cluster I `2_gw` odds by **`-19.6%` to `-20.0%`** (`0.800–0.804` across all species).

---

## 6. Weakest Steps and Honest Limitations

1. **Dilute-limit breakdown in galaxies ($\kappa_*|\mu_{\rm macro}|>1$ for $|\mu|>6.67$):** Nearly all of the Galaxy Type I `2_gw` (`100%` stars+rem, `98.7–99.9%` PBH/BH) and `100%` of the `2_gw_sp`, `3_ssd`, and `3_full`/`3_full_rect` formal dilute-limit integrals originate above $|\mu_{\rm macro}|=6.67$ (peaking at $\mu\sim 125\text{–}220$ where $\kappa_*|\mu|\sim 19\text{–}33\gg 1$). Because the PE-normalized Galaxy I dilute posterior-odds extrapolations reach $\mathcal{O}\sim 0.8\text{–}17$ for 2-image windows, resolving the true non-dilute caustic-network rate (requiring multi-star wave-optics diffraction across ~530–580 micro-images and matched-filter likelihood mapping onto 2- and 3-image waveform models) is the single most critical open step. By contrast, Cluster I ($\kappa_*=0.01$, controlled $|\mu|\le 100$) provides genuine controlled partial odds for both 2-image (~48–56% inside $|\mu|\le 100$) and merged-saddle 3-image configurations.
2. **Finite-box ray-shooting vs multi-star wave-optics likelihood mapping:** In geometric-optics `stellar_field.py`, increasing padding at $\mu=10$ shifts `dt_q95` `1.24 → 2.53 ms` (`p(MM>0.01)` `0.02 → 0.28`) due to distant heavy remnants, and at $\mu=100$ `flux_ratio = 0.84–0.90` reflects ~10–16% finite-box/grid flux loss. Our new 2D FFT wave-optics solver (`multistar_wave_optics.py`) restores flux conservation (`0.975–1.043` across up to 43,000 stars) and directly brackets the galaxy `2_gw` rate at $\mu=100, z_L=1.274$ (`3/500 = 0.0060` at `mm2 <= 0.01`, `0/500` at `mm2 <= 0.005`, vs dilute `0.0029`), but full $\mu$-integrated Bayesian likelihood mapping onto both 2-image and 3+-image waveform models (including Type II saddles and hybrid PBH+star fields) remains open.
3. **Uniform-box reweighting and point-estimate medians vs full joint posterior reweighting:** Dividing $\Pi_{\rm window}$ by $P_{\rm PE}$ fixes the ~50× normalization bias and agrees with smooth uncorrelated 2D mock-posterior reweighting to `11–28%` (`outputs/smooth_posterior_reweighting.csv`, within `~1.9×` at $\rho=\pm 0.5$, while `mean_mu1` feedback into $\mu_{\rm tot}$ shifts `2_gw` by only `-5%` to `-20%`). However, for single-perturber 3-image lensing, uniform-box `3_full_rect` is a `~9–18×` upper envelope *inside* the 90% box (`3img_smooth_in90`), whereas smooth outer-tail weight at $\mu_{21}>0.49$ can raise effective-3-image PBH/BH odds significantly (`3img_smooth_all_eff3`), and Liu et al.'s transdimensional $\log_{10}\mathcal{B}=3.05$ includes an unquoted $k$-prior; full joint 4D+ posterior samples from Liu et al. are therefore required to pin down 3-image posterior odds.
4. **Astrophysical population leverage (~1–2 dex):** Largest uncertainties are `m_bh_max` (`26×` from `27→80 M_sun`), high-mass slope $\alpha_2$ (`27×` across `3.8–6.8`), high-spin mixture (`15×` lower under `spin_TGMM`), and `Leo-I` inclusion in BH bounds (`16×` gap in `2_gw`, `82×` in `3_full_rect`).
5. **Unmodeled waveform systematics & macro-counterpart non-detection:** Waveform-systematics false-alarm probabilities (companion problem PC-013723), multi-perturber ($N\ge 2$) population rates, cluster BCG calibration, and O4 duty-cycle macro-counterpart non-detection conditioning are not included.

---

## 7. Files and Exact Reproduction Command

All code, staged data, outputs, and figures are self-contained in this submission directory:
- Code: `cosmo_pop.py`, `chang_refsdal.py`, `stellar_field.py`, `prior_odds.py`, `wave_optics_check.py`, `multistar_wave_optics.py`, `run_all.py`.
- Data: `data/aligo_O4low.txt`, `data/aligo_O4high.txt`, `data/pbh_bh_bounds.csv`.
- Outputs: `outputs/summary.json`, `chang_refsdal_convergence.csv`, `coherent_saddle_benchmark.csv`, `three_image_corner_check.csv`, `three_image_merging_sensitivity.csv`, `three_image_box_sensitivity.csv`, `asymptotic_3img_check.csv`, `two_image_box_invariance.csv`, `smooth_posterior_reweighting.csv`, `conditional_vs_mu_galaxy.csv`, `conditional_vs_mu_cluster.csv`, `gw231123_vs_mu.csv`, `mc_convergence.csv`, `sensitivity_table.csv`, `mass_sheet_sensitivity.csv`, `stellar_field_results.csv`, `stellar_field_convergence.csv`, `embedded_binary_check.json`, `wave_optics_check.csv`, `cr_wave_optics_check.csv`, `stellar_saddle_coherence_check.csv`, `multistar_wave_optics_validation.csv`, `multistar_wave_optics.csv`.
- Figures: `figures/fig1_conditional_vs_mu.png`, `figures/fig2_gw231123_prior_odds_vs_mu.png`, `figures/fig3_stellar_field_and_3img.png`.

**Exact reproduction command** (runtime ~480 s + ~125 s + ~120 s, single-threaded, `<3 GB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 run_all.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 wave_optics_check.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 multistar_wave_optics.py
```
