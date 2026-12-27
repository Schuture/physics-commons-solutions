# PC-004940: All-dark-matter viability in the three PBH windows proposed by Carr et al. (2017) — Dec 2026 update

## Summary

We update the extended log-normal primordial black hole (PBH) dark-matter viability atlas around the three benchmark mass windows of Carr et al. (2017, PRD 96, 023514; [`arXiv:1705.05567`](https://arxiv.org/abs/1705.05567)) — $\sim 4\times 10^{-17}\,M_\odot$, $\sim 2\times 10^{-14}\,M_\odot$, and $25\text{–}100\,M_\odot$ — incorporating all opened constraints through December 2026, exact vector/flood-fill extractions of five key 2024–2026 papers (including the vector binary-capture ratio in Fig. E.1 of Esser et al. 2025), first-principles Milky Way halo microlensing optical-depth integrals, and a calibrated 2D non-linear early two-body plus three-body binary merger-rate calculation.

**Headline findings (for the Carr et al. 2017 mass-weighted log-normal convention $\ln M_c = \langle\ln M\rangle_\psi$, width $\sigma$):**

1. **Window 1 ($\sim 4\times 10^{-17}\,M_\odot$) — benchmark closed for all $\sigma\ge 0$:** Adding the Leo T interstellar $\mathrm{H}\alpha$ bound of Leane & Sundaresan (Dec 11, 2026, [`arXiv:2612.19331`](https://arxiv.org/abs/2612.19331)) shifts the lower edge of the monochromatic $f_{\rm PBH}=1$ window from $4.17\times 10^{-17}\,M_\odot$ ($8.29\times 10^{16}\text{ g}$, pre-2026 `EGR.dat`) to **$5.50\times 10^{-17}\,M_\odot$ ($1.09\times 10^{17}\text{ g}$)**, reducing the Carr+2017 benchmark point $M_c = 4\times 10^{-17}\,M_\odot$ to $f_{\max}=0.165$ ($\sigma=0$), $0.030$ ($\sigma=0.5$), and $1.28\times 10^{-3}$ ($\sigma=1.0$).
2. **Window 2 ($\sim 2\times 10^{-14}\,M_\odot$) — depends sharply on Triangulum II significance ($2\sigma$ vs $3\sigma$) and on the lower ($10^{18}$ vs $10^{17}\text{ g}$) and upper ($f=1$ vs Fig. E.1) domain edges:**
   - **Axis A = OFF:** Single connected asteroid island, monochromatic $[5.50\times 10^{-17},\,4.57\times 10^{-11}]\,M_\odot$ ($[1.09\times 10^{17},\,9.09\times 10^{22}]\text{ g}$), $\sigma_{\max}=2.400$ at $M_c = 5.75\times 10^{-13}\,M_\odot$ (rule `max`; `2.350` quadrature Eq. 13/20 of `1705.05567` / Eq. 29 of `2601.06024`; `2.300` linear sum), total area `9.0355 dex·σ` (`-2.8%` vs pre-2026 `9.2925 dex·σ`).
   - **Axis A = Tri II $3\sigma$** (Esser et al. 2025, [`arXiv:2503.03352`](https://arxiv.org/abs/2503.03352); Bondi destruction validated against disk delay for moving captured PBHs by Esser & Tinyakov, Dec 8, 2026, [`arXiv:2612.13834`](https://arxiv.org/abs/2612.13834)):
     - *Plotted Fig. 7 domain only ($[10^{18},\,2.41\times 10^{19}]\text{ g}$, set to zero outside):* **1 connected island** with monochromatic closed grid cells at $[5.25\times 10^{-16},\,1.20\times 10^{-14}]\,M_\odot$ (`5.01e-16` is the last open cell; transition to `2.41e19 g` = `1.21e-14 Msun`), bridged above $\sigma \ge 1.175$ (peak floor at $M_c=2.00\times 10^{-15}\,M_\odot$, allowed for $\sigma\in[1.175, 1.450]$ on grid; area `8.0235 dex·σ`, `-13.7%` vs pre-2026). $M_c=2\times 10^{-14}\,M_\odot$ remains allowed for $\sigma\in[0,1.825]$.
     - *Upper-edge continuation above $f=1$ (still zero below $10^{18}\text{ g}$):* Continuing above $2.41\times 10^{19}\text{ g}$ via Esser et al.'s published Fig. E.1 binary-capture ratio $R_{\rm bin}(m)=\nu_{\rm binary}/\nu_{\rm single}$ up to $10^{20}\text{ g}$ (`area 7.6185`) or its full published $[10^{18},\,10^{22}]\text{ g}$ range (`area 7.5555`), or holding $f=1$ to $10^{20}\text{ g}$ (`area 7.3535`), shrinks the `max`-rule bridge to 2–4 grid cells ($\sigma \ge 1.425$, $\ge 1.475$, or $\ge 1.525$; bottleneck peak $f_{\max}=1.032$, $1.021$, or $1.014$ at $2.51\times 10^{-15}\,M_\odot$) and **breaks the bridge into 2 disconnected islands under both quadrature (`quad`) and linear-sum (`sum`) rules**.
     - *Lower-edge extension to $10^{17}\text{ g}$ (motivated by `2612.13834` Eq. 1 showing Bondi destruction down to $m_0\sim 10^{17}\text{ g}$):* **The single-connected-region picture and its bridge disappear completely**, not merely the low-mass monochromatic region. For example, at $M_c=2\times 10^{-15}\,M_\odot$, **no $\sigma$ is allowed** under any combination rule or upper-edge treatment ($\max_\sigma f_{\max}=0.923$ on grid / $0.924$ exact when truncated at $f=1$; $0.859$ / $0.860$ with Fig. E.1 to $10^{20}\text{ g}$; $0.855$ / $0.856$ with Fig. E.1 to $10^{22}\text{ g}$; $0.850$ / $0.851$ holding $f=1$ to $10^{20}\text{ g}$). Only the high-mass region survives: monochromatic $[1.26\times 10^{-14},\,4.57\times 10^{-11}]\,M_\odot$, with extended reach down to $M_c \ge 2.88\times 10^{-15}\,M_\odot$ (truncated at $f=1$, main-island area `6.8980`), $5.75\times 10^{-15}\,M_\odot$ (Fig. E.1 to $10^{20}\text{ g}$, area `6.5010`), or $7.24\times 10^{-15}\,M_\odot$ (Fig. E.1 to $10^{22}\text{ g}$, area `6.4380`, or holding $f=1$ to $10^{20}\text{ g}$, area `6.2575`). *(See Section 5.2 regarding the 4-cell `max`-rule step-cutoff artifact at $5.25\text{–}5.75\times 10^{-17}\,M_\odot$ that vanishes under `quad`, `sum`, or smooth Leo T continuation.)*
   - **Axis A = Tri II $2\sigma$:** **Splits into 2 disconnected islands** when truncated to $[10^{18},\,7.54\times 10^{19}]\text{ g}$ (`area 6.5375 dex·σ`, `-29.6%` vs pre-2026), and **the apparent reopening at $M_c=2\times 10^{-14}\,M_\odot$ depends critically on how the curve is treated above the plotted $f=1$ crossing ($7.54\times 10^{19}\text{ g}$):**
     - *Island 1 (low-mass, requires zeroing below $10^{18}\text{ g}$):* mono $[5.50\times 10^{-17},\,5.01\times 10^{-16}]\,M_\odot$ ($[1.09\times 10^{17},\,9.97\times 10^{17}]\text{ g}$), $\sigma_{\max}=1.125$ at $M_c=5.62\times 10^{-16}\,M_\odot$, area `0.7260 dex·σ`. (Closes completely under the $10^{17}\text{ g}$ lower extension.)
     - *Island 2 (high-mass):* mono $[3.80\times 10^{-14},\,4.57\times 10^{-11}]\,M_\odot$ ($[7.56\times 10^{19},\,9.09\times 10^{22}]\text{ g}$), $\sigma_{\max}=2.400$ at $M_c=5.75\times 10^{-13}\,M_\odot$, area `5.8115` (Fig. 7 truncated) down to `5.3975 dex·σ` (Fig. E.1 continued to $10^{22}\text{ g}$).
     - *Status of $M_c=2\times 10^{-14}\,M_\odot$ (`max` rule):* Monochromatic $f_{\rm PBH}=1$ is always excluded ($f_{\rm mono}=0.791$). At larger $\sigma$:
       - Plotted Fig. 7 domain only ($1/f_{\max}=0$ above $7.54\times 10^{19}\text{ g}$): allowed over $\sigma\in[1.200, 1.825]$ on grid (peak $f_{\max}=1.083$; exact-$M_c$ fine scan $[1.195, 1.840]$, peak $1.085$).
       - Holding $f_{\max}=1$ up to $10^{20}\text{ g}$ ($0$ above): narrows sharply to $\sigma\in[1.725, 1.825]$ on grid (peak $f_{\max}=1.019$; exact-$M_c$ fine scan $[1.695, 1.840]$, peak $1.024$; `quad`: $[1.710, 1.740]$, peak $1.001$; `sum`: excluded, peak $0.975$); total area `6.4020 dex·σ`.
       - Continuing via Esser et al. Fig. E.1 ($f_{\max}=f_0/R_{\rm bin}(m)$, where $f_{\max}(10^{20}\text{ g})=1.15$) up to $10^{20}\text{ g}$: $\sigma\in[1.700, 1.825]$ on grid (peak $f_{\max}=1.023$; exact-$M_c$ fine scan $[1.675, 1.840]$, peak $1.029$; `quad`: $[1.675, 1.750]$, peak $1.005$; `sum`: excluded, peak $0.979$); total area `6.4170 dex·σ`.
       - Continuing via Fig. E.1 across its **full published $[10^{18},\,10^{22}]\text{ g}$ domain**: **$M_c=2\times 10^{-14}\,M_\odot$ is excluded for all tested $\sigma\in[0,10]$** (peak $f_{\max}=0.889$ on grid / $0.890$ exact at $\sigma=1.850$, dropping to $6.82\times 10^{-9}$ at $\sigma=10$; `quad`: $0.872$; `sum`: $0.852$). The all-$\sigma$ closed gap widens from $[6.03\times 10^{-16},\,1.58\times 10^{-14}]\,M_\odot$ (`trunc_f1`) to $[6.03\times 10^{-16},\,3.16\times 10^{-14}]\,M_\odot$ (`figE1_1e22g`, total area `6.1235 dex·σ`).
       - Combining the $10^{17}\text{ g}$ lower extension with any upper continuation to $\ge 10^{20}\text{ g}$ also excludes $M_c=2\times 10^{-14}\,M_\odot$ for all tested $\sigma\in[0,10]$ (peak $f_{\max}=0.980$, $0.984$, or $0.857$ on grid).
3. **Window 3 ($25\text{–}100\,M_\odot$) — closed ($f_{\rm PBH}=1$ excluded) in every tested Axis B variant ($\sigma\in[0,3.6]$):**
   - **B0 (standard: OGLE strict Cautun+20, LVK O4a 2D `S1*S2+R3` with $\mathcal{K}=4$, $\gamma/(\frac{28}{9}-\gamma)=\frac{9}{19}$ $\Rightarrow$ prefactor $36/19$, `m_ratio3_clamp=0.5`, CMB PR halo `2403.18895`):** $\max f_{\rm mono}=1.20\times 10^{-4}$; $\max f_{\text{any }\sigma}=2.44\times 10^{-4}$ at $(25.1\,M_\odot,\sigma=1.90)$, bounded by LVK O4a (`2605.15749`). Replacing PR halo with legacy Serpico+2020 BHL-halo `acc.dat` lowers $\max f_{\text{any }\sigma}$ to $1.20\times 10^{-4}$ ($\sigma=0$).
   - **B1 (declining MW rotation curve only — Jiao+23 B2 / Ou+24 Einasto):** First-principles LMC microlensing optical depth drops by only **3.7%** (`Jiao+23`: $4.18\times 10^{-7}$) or **7.2%** (`Ou+24`: $4.03\times 10^{-7}$) vs `Cautun+20` NFW approx ($4.34\times 10^{-7}$) despite $M_{200}$ dropping $5\text{–}7\times$. Thus `B1` yields the **same** ceiling ($1.20\times 10^{-4}$ mono / $2.44\times 10^{-4}$ any $\sigma$) because LVK O4a is $\sim 100\times$ tighter than OGLE.
   - **B2 (Hawkins & García-Bellido 2025 relaxed OGLE $7\times$ + maximal Poisson-cluster early 2-body disruption $S_2\to 0$ leaving early 3-body floor with prefactor $36/19$ + conservative spherical PR CMB `2403.18895`):** $\max f_{\rm mono}=1.31\times 10^{-3}$; $\max f_{\text{any }\sigma}=7.15\times 10^{-3}$ at $(25.1\,M_\odot,\sigma=1.55)$ (`LVK_O4a_2D_R3_floor`). (With $\mathcal{K}=1$ sensitivity: `1.85e-3` mono.)
   - **B2 no-dyn (also dropping Eri II, Segue 1, WB, SNe, X-ray, Ly$\alpha$):** $\max f_{\rm mono}=1.31\times 10^{-3}$; interior maximum $\max f_{\text{any }\sigma}=4.89\times 10^{-2}$ at $(25.1\,M_\odot,\sigma=2.25)$ within the extended $\sigma\in[0,3.6]$ grid (bounded above by `CMB_cons` at larger $\sigma$).
   - **B2 no-GW no-dyn (extreme bound dropping early 3-body as well):** $\max f_{\rm mono}=0.160$ (`max f_any = 0.160` at $53.1\,M_\odot,\sigma=0$, `ogle_gbh25_7x`), still $6.3\times$ below $f_{\rm PBH}=1$.
   - **B2 no-OGLE no-GW no-dyn (keeping only baseline `DynEff.dat`):** $\max f_{\rm mono}=0.307$ (`max f_any = 0.307` at $25.1\,M_\odot,\sigma=0$, `DynEff.dat`: $0.308$ at $25\,M_\odot$, $0.171$ at $50\,M_\odot$, $0.095$ at $100\,M_\odot$).
   - **Cross-talk across the $2\times 2$ matrix (`A×B`):** For $\sigma \le 3.0$ and $M_c \le 10^{-10}\,M_\odot$, LVK O4a tail leakage into the asteroid grid is $I \le 3.94\times 10^{-8}$, so Window 1–2 and Window 3 decouple cleanly across all $A\times B$ combinations (`results/atlas_summary.json`).

---

## 1. Mass-Function Convention & Combination Rules

Following Carr et al. (2017, `1705.05567` Eqs. 2–3, 6), we define the mass-density distribution $\psi(M) \propto M\,dn/dM$ normalized to $\int_0^\infty \psi(M)\,dM = f_{\rm PBH}$:
$$\psi(M; M_c, \sigma) = \frac{f_{\rm PBH}}{\sqrt{2\pi}\,\sigma M}\exp\!\left(-\frac{\ln^2(M/M_c)}{2\sigma^2}\right).$$
Important convention distinctions verified across papers:
- $\ln M_c = \langle\ln M\rangle_\psi$ is the median of $\psi(M)$ (Carr+2017 canonical parameter).
- Peak (mode) of $\psi(M)$: $M_{\rm peak} = M_c e^{-\sigma^2}$.
- Mass-weighted mean: $\langle M\rangle_\psi = M_c e^{+\sigma^2/2}$.
- Number-weighted mean: $\langle m\rangle_{\rm num} = \left[\int (\psi/M)\,dM\right]^{-1} = M_c e^{-\sigma^2/2}$ (verified below to match the $\langle m\rangle$ axis of Andrés-Carcasona et al. 2026, `2605.15749` Fig. 1).

For linear single-PBH observables, $I_j(M_c,\sigma) = \int \frac{\psi_1(M; M_c,\sigma)}{f_{\max,j}(M)}\,dM$ (with $\psi_1 = \psi/f_{\rm PBH}$). For steep constraints (Hawking evaporation, microlensing, where $|d\ln f_{\max}/d\ln M| \approx 2.4\text{–}6.5$ at $f=1$), setting $1/f_{\max,j}=0$ outside the plotted $f\le 1$ curve changes asteroid-window areas by $<1.0\%$ (`-0.64%` for `A0_no_surv` to `-0.95%` for `A2_tri2_2sig_figE1_1e22g`, leaving all Tri II benchmark peaks invariant; `results/tri2_edge_sensitivity.json`). For the much shallower Triangulum II stellar-survival curve ($d\ln f_{\max}/d\ln M \approx 0.22\text{–}0.41$ at $f=1$), the continuation above $f=1$ is physically significant and is evaluated explicitly using Esser et al. (2025) Appendix E Fig. E.1 in Section 5.2.

We compare three combination rules (Carr+2017 `1705.05567` Eq. 13 / Appendix Eq. 20; `2601.06024` Eq. 29):
1. **Conservative max** (primary; avoids double counting correlated probes & gives exact single boundary-setting constraint): $f_{\max}^{\rm max} = (\max_j I_j)^{-1}$.
2. **Quadrature** (Carr+2017 `1705.05567` Eq. 13 / `2601.06024` Eq. 29; independent Gaussian $n\sigma$ bounds): $f_{\max}^{\rm quad} = (\sum_j I_j^2)^{-1/2}$.
3. **Linear sum** (most stringent Bonferroni bound): $f_{\max}^{\rm sum} = (\sum_j I_j)^{-1}$.

For binary mergers (`LVK O4a`), we replace the linear approximation with a 2D non-linear mass-pair integral (Section 4).

---

## 2. Data Provenance, Licenses & Discrepancies Audited

### 2.1 Baseline tables (`data/pbhconstraints/`)
Reused from `https://github.com/vianvask/PBHconstraints` (**MIT License**, Copyright 2026 Ville Vaskonen; commit `1999f15033d45f3173acf41b78af61d27437cd75`, pushed `2026-12-11`; companion repository to Carr, Iovino, Perna, Vaskonen & Veermäe 2026, [`arXiv:2601.06024`](https://arxiv.org/abs/2601.06024)). Exact citations extracted from `PBHconstraints.nb`:
- `BBN.dat` (`0912.5297`), `CMB.dat` (`2002.00898`), `EGR.dat` (`0912.5297`), `Voyager.dat` (`1807.03075`), `SUB.dat` (`1910.01285`), `Kepler.dat` (`1307.5798`), `EROS.dat` (`0607207`), `MACHO.dat`, `OGLEhc.dat` (`2410.06251`; **stored in linear $(M/M_\odot, f_{\rm PBH})$ units per `PBHconstraints.nb`**, converted via $\log_{10}$ on load!), `SNe.dat` (`1712.02240`), `Eridanus.dat` (`1605.03665`), `Segue1.dat` (`1704.01668`), `WB.dat` (`1406.5169`), `xray.dat` (`1705.00791`), `acc.dat` (`2002.10771`, Serpico+2020 BHL-halo), `Lya.dat` (`1903.10509`), `DynEff.dat` (`2008.08077`), `LSS.dat` (`2008.08077`), `LIGOlens.dat` (`2303.17601`), `PlIso.dat` (`2508.08238`), `LyIso.dat` (`2508.04767`), `LIGO.dat` (`2405.05732`, O3b), `OGLE.dat` (`2403.02386`).
- Preferred-region *hint* files (`LVKhint.dat`, `OGLEhint.dat`, `SNeHint.dat`) are **excluded** from exclusion bounds.
- **Discrepancy caught in `PBHconstraints/OGLE.dat`:** Comparing `OGLE.dat` directly against the vector curves extracted from Mróz et al. (2024, `2403.02386`) Extended Data Fig. 2 shows `OGLE.dat` matches the **relaxed, Han & Gould disk model** curve (`mroz2024_b_relaxed_hg_I22.dat`, $f(1.8\times 10^{-4})=0.015$, $f(6.3)=0.016$, $f(860)=0.101$), **not** the **strict Cautun+2020** curve cited in Mróz+2024's abstract ($f(1.8\times 10^{-4})=0.0099$, $f(6.3)=0.0100$, $f(860)=0.1008$). Our `B0` uses the verified strict Cautun+2020 extraction.

### 2.2 New 2024–2026 curves extracted (`data/digitized/`)
Extracted from arXiv source vector PDFs via PyMuPDF (or top-down flood-fill for raster PNG) and verified by overlay + published benchmark values:
- **`leane2026_leot_halpha_upper.dat` & `lower`** — `arXiv:2612.19331` Fig. 3 (`pbh_envelopes.pdf`, Dec 11, 2026; MUSE/VLT Leo T $\mathrm{H}\alpha$). Extracted $f_{\rm PBH}=1$ crossing: $1.054\times 10^{17}\text{ g} = 5.30\times 10^{-17}\,M_\odot$ (upper solid, primary) / $1.064\times 10^{17}\text{ g}$ (lower solid), vs paper text `~1.1×10^{17} g` ($\sim 4\%$ agreement; grid cell $5.50\times 10^{-17}\,M_\odot$).
- **`esser2025_tri2_2sigma.dat`, `3sigma.dat`, & `esser2025_figE1_nu_ratio.dat`** — `arXiv:2503.03352` Fig. 7 (`Constraints_HST_extended.png`) and Appendix E Fig. E.1 (`Ratio_single_to_binary.pdf`, exact 1000-point vector extraction over $[10^{18},\,10^{22}]\text{ g}$). Flood-fill of Fig. 7 gives `2σ`: $f(10^{18}\text{ g})=0.541$, $f(10^{19}\text{ g})=0.598$, $M(f=1)=7.54\times 10^{19}\text{ g}$; `3σ`: $f(10^{18}\text{ g})=0.788$, $f(10^{19}\text{ g})=0.864$, $M(f=1)=2.41\times 10^{19}\text{ g}$. Cross-checking against the exact vector curve $R_{\rm bin}(m)=\nu_{\rm binary}(m)/\nu_{\rm single}$ in Fig. E.1 confirms directly that Fig. 7 is $f_{\max}(m) = f_0 / R_{\rm bin}(m)$ clipped at $f_{\rm PBH}=1$: across all digitized Fig. 7 points, $f(m)\cdot R_{\rm bin}(m)$ is constant with median $f_0 = 0.5375$ (`rms df = 0.0020`, vs Fig. 5 BPL one-sided CL `0.54`) at $2\sigma$ and $f_0 = 0.7777$ (`rms df = 0.0011`, vs Fig. 5 `0.78`) at $3\sigma$. Above the plotted $f=1$ crossing, $R_{\rm bin}(m)$ remains positive ($0.469$ at $10^{20}\text{ g}$, $0.0955$ at $10^{21}\text{ g}$, $0.0107$ at $10^{22}\text{ g}$), yielding $f_{\max, 2\sigma} = 1.15, 5.63, 50.1$ and $f_{\max, 3\sigma} = 1.66, 8.14, 72.4$. Disk-delay objection closed by `arXiv:2612.13834` (Dec 8, 2026, abstract & Secs. IV–VI; Eq. 17): motion inside the host star shifts disk onset from $m_t\simeq 2\times 10^{22}\text{ g}$ (static) to $m\gtrsim 10^{26}\text{ g}$ (moving), validating Bondi destruction down to $m_0\sim 10^{17}\text{ g}$ (Eq. 1).
- **Legacy neutron-star / white-dwarf survival & omitted evaporation-edge bounds (per `2601.06024` Sec. V and `2612.19331` Sec. III.B):** As reviewed in `2601.06024` Sec. V, globular-cluster neutron-star survival limits remain sensitive to poorly constrained DM densities in globular clusters, and white-dwarf carbon-ignition shock limits are invalidated by hydrodynamical simulations (`1906.05950` abstract: shock heating does not robustly ignite runaway fusion), so Triangulum II (`2503.03352`) represents the modern stellar-survival Axis A test. At the evaporation edge, `2612.19331` notes existing Galactic 511 keV positron-annihilation bounds and notes that a reported higher-mass CXB limit (`Ref. [56]` therein) could not be reproduced with the original inputs; `2403.03839` uses `INTEGRAL/SPI` + Voyager 1 + Subaru-HSC for extended MFs. Those transport-dependent Galactic 511 keV / CXB-model bounds are kept outside our transport-free baseline (`EGR`/`CMB`/`Voyager` + Leo T $\mathrm{H}\alpha$).
- **`o4a_resolvable_mono.dat`, `sig06/10/15_mean`, `sgwb_mono`** — `arXiv:2605.15749` Fig. 1 (`Limits_O4a.pdf`, May/Jul 2026; LVK O1–O4a). Vector gridlines exact to $10^{-4}$ pt. Monochromatic: $f_{\max}(1\,M_\odot)=2.18\times 10^{-3}$, $f_{\max}(30\,M_\odot)=1.07\times 10^{-4}$, $f_{\max}(100\,M_\odot)=1.03\times 10^{-4}$.
- **`mroz2024_cautun20_strict.dat`, `jiao23_strict`, `b_relaxed_hg_I22`** — `arXiv:2403.02386` ED Fig. 2 (`extended_data_figure_2.pdf`, Nature 632, 749, 2024). Matches abstract numbers to $\le 1\%$.
- **`agius2024_cmb_pr.dat`, `pr_halo`, `bhl`, `bhl_halo`, `conservative_sph`** — `arXiv:2403.18895` Fig. 6 (`finalbound2.pdf`, JCAP 07, 003, 2024). `conservative_sph` crosses $f=0.1$ at $565\,M_\odot$ (paper text: `~6×10^2 M_sun`). At $30\,M_\odot$: `pr_halo` $= 1.42\times 10^{-2}$, `conservative_sph` $= 1.0$.
- **Non-constraining check:** Choheili, Ray & Bramante (Nov 28, 2026, [`arXiv:2611.38983`](https://arxiv.org/abs/2611.38983)) EUVE EUV microlensing yields $f_{\rm PBH}\gtrsim 100$ over $5\times 10^{-13}\text{–}10^{-11}\,M_\odot$, so it does not affect $f_{\rm PBH}\le 1$.

---

## 3. First-Principles Milky Way Halo Optical Depth (`results/mw_halo_optical_depths.json`)

Using $\tau_{\rm LMC} = \frac{4\pi G}{c^2}\int_0^{D_S} \rho_{\rm DM}(R(s))\,\frac{s(D_S-s)}{D_S}\,ds$ ($D_S = 49.6\text{ kpc}$, $l=280.47^\circ$, $b=-32.89^\circ$, $R_\odot=8.122\text{ kpc}$, $N_s=8000$):

| Halo model | Reference | $\tau_{\rm LMC}$ | Ratio vs Cautun+20 | $\langle D_l\rangle$ [kpc] | $M_{\rm DM}(<200\,\mathrm{kpc})$ [$10^{11}M_\odot$] | $v_{\rm DM}(50\,\mathrm{kpc})$ [km/s] | $\rho_\odot$ [GeV/cm$^3$] | Published $\tau_{\rm LMC}$ (`2403.02386`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Alcock Model S (flat) | Alcock+2000 | $4.50\times 10^{-7}$ | 1.036 | 15.62 | 17.36 | 182.0 | 0.300 | — |
| Cautun+20 NFW approx ($r_s=20$) | `2403.02386` | $4.34\times 10^{-7}$ | 1.000 | 15.10 | 9.70 | 173.7 | 0.306 | $4.4\times 10^{-7}$ (12.5 kpc) |
| Jiao+23 B2 Einasto ($h=11.41, n=0.43$) | `2309.00048` T4 | $4.18\times 10^{-7}$ | **0.963** | 9.03 | 1.44 (+0.62 bar) | 111.2 | 0.480 | $4.2\times 10^{-7}$ (7.6 kpc) |
| Jiao+23 $E_{\rm dJ}$ Einasto ($h=12.30, n=0.40$) | `2309.00048` T4 | $3.98\times 10^{-7}$ | **0.916** | 9.31 | 1.37 | 108.4 | 0.424 | — |
| Ou+24 Einasto ($r_s=3.86, \alpha=0.91$) | `2303.12838` T3 | $4.03\times 10^{-7}$ | **0.928** | 10.47 | 1.81 | 124.6 | 0.453 | $4.1\times 10^{-7}$ (8.5 kpc) |

*(Note: García-Bellido & Hawkins 2024, [`arXiv:2402.00212`](https://arxiv.org/abs/2402.00212), prints $\rho_0 = 0.01992\,M_\odot/\mathrm{kpc}^3$ as a unit typo for $M_\odot/\mathrm{pc}^3$; Jiao+2023 Table 4 gives $M_0 = 4\pi h^3\rho_0 = 3.72\times 10^{11}\,M_\odot \Rightarrow \rho_0 = 0.01993\,M_\odot/\mathrm{pc}^3$, yielding $M_{\rm dyn}=2.06\times 10^{11}\,M_\odot$ vs Table 4's $2.05\times 10^{11}\,M_\odot$.)*

**Key physical conclusion:** Even though the declining Gaia DR3 rotation curve reduces $M_{200}$ by $5\text{–}7\times$ and $v_{\rm DM}(50\text{ kpc})$ from $\sim 174$ to $108\text{–}125\text{ km/s}$, the LMC optical depth drops by only **$3.7\text{–}8.4\%$**, because the lensing kernel peaks at $\langle D_l\rangle \approx 9\text{–}10\text{ kpc}$ where the density is anchored high. The factor $7\times$ (95% CL) / $10\times$ (99% CL) weakening argued by Hawkins & García-Bellido (2025, [`arXiv:2509.05400`](https://arxiv.org/abs/2509.05400) Sec. 4) arises from **attributing the 13+3 observed OGLE events to PBHs** (Poisson shift), not from the declining rotation curve alone.

---

## 4. 2D Non-Linear Binary Merger-Rate Validation (`results/merger_2d_validation.json`)

We implement the Raidal et al. (2019) / Hütsi et al. (2021) / Andrés-Carcasona et al. (2026, `2605.15749` App. A Eqs. 11–12) early two-body rate ($\propto f_{\rm PBH}^{53/37} M^{-32/37}\eta^{-34/37} S_1[\psi, f, M] S_2(f)$ with $\sigma_M = 0.005$, using the exact log-density Jacobian $[\psi_{\ln}(m_1)\psi_{\ln}(m_2)/(m_1 m_2)]dm_1 dm_2 = \psi_{\ln}(m_1)\psi_{\ln}(m_2)\,d\ln m_1 d\ln m_2$, equal to $1$ in the monochromatic limit!) plus early three-body floor ($\gamma=1$, $\mathcal{K}=4$, $\gamma/(28/9-\gamma)=9/19\Rightarrow$ prefactor $36/19\approx 1.8947$, `m_ratio3_clamp=0.5`), calibrating the effective volume-time $VT_{\rm eff}(\mathcal{M}_c)$ to the monochromatic `o4a_resolvable_mono.dat` curve and blind-testing at $\sigma = 0.6, 1.0, 1.5$:

| $\sigma$ | $M_c$ [$M_\odot$] | $\langle m\rangle_{\rm num}$ [$M_\odot$] | `2605.15749` O4a | This work 2D (`S1*S2+R3`) | 2D / pub | Linear Carr+17 | `pub / lin` | `R3` floor (`36/19`, $S_2=0$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.6 | 1.0 | 0.84 | $1.52\times 10^{-2}$ | $2.50\times 10^{-3}$ | 0.17 | $1.91\times 10^{-3}$ | **7.9×** | $3.43\times 10^{-2}$ |
| 0.6 | 10.0 | 8.35 | $3.36\times 10^{-4}$ | $2.26\times 10^{-4}$ | 0.67 | $2.24\times 10^{-4}$ | 1.5× | $3.59\times 10^{-3}$ |
| 0.6 | 30.0 | 25.06 | $1.63\times 10^{-4}$ | $1.06\times 10^{-4}$ | 0.65 | $1.14\times 10^{-4}$ | 1.4× | $1.29\times 10^{-3}$ |
| 0.6 | 100.0 | 83.53 | $1.70\times 10^{-4}$ | $1.02\times 10^{-4}$ | 0.60 | $1.18\times 10^{-4}$ | 1.4× | $6.23\times 10^{-4}$ |
| 1.0 | 1.0 | 0.61 | $4.28\times 10^{-2}$ | $3.23\times 10^{-2}$ | 0.75 | $1.43\times 10^{-3}$ | **29.9×** | $5.68\times 10^{-2}$ |
| 1.0 | 10.0 | 6.07 | $3.60\times 10^{-4}$ | $2.12\times 10^{-4}$ | 0.59 | $2.07\times 10^{-4}$ | 1.7× | $5.90\times 10^{-3}$ |
| 1.0 | 30.0 | 18.20 | $1.89\times 10^{-4}$ | $1.09\times 10^{-4}$ | 0.58 | $1.29\times 10^{-4}$ | 1.5× | $2.07\times 10^{-3}$ |
| 1.0 | 100.0 | 60.65 | $2.00\times 10^{-4}$ | $1.03\times 10^{-4}$ | 0.52 | $1.39\times 10^{-4}$ | 1.4× | $7.79\times 10^{-4}$ |
| 1.5 | 1.0 | 0.32 | $7.51\times 10^{-2}$ | $1.36\times 10^{-1}$ | 1.81 | $9.14\times 10^{-4}$ | **82.1×** | $1.50\times 10^{-1}$ |
| 1.5 | 10.0 | 3.25 | $9.15\times 10^{-4}$ | $2.94\times 10^{-4}$ | 0.32 | $2.10\times 10^{-4}$ | 4.4× | $1.57\times 10^{-2}$ |
| 1.5 | 30.0 | 9.74 | $2.76\times 10^{-4}$ | $1.29\times 10^{-4}$ | 0.47 | $1.57\times 10^{-4}$ | 1.8× | $5.37\times 10^{-3}$ |
| 1.5 | 100.0 | 32.47 | $2.54\times 10^{-4}$ | $1.10\times 10^{-4}$ | 0.43 | $1.69\times 10^{-4}$ | 1.5× | $1.76\times 10^{-3}$ |

- **Where Carr+2017's linear approximation fails:** Compared directly against the published `2605.15749` O4a bounds, linear convolution overestimates the bound strength by **`7.9×` at $(1\,M_\odot, 0.6)$, `29.9×` at $(1\,M_\odot, 1.0)$, and `82.1×` at $(1\,M_\odot, 1.5)$** (because it omits $\exp(-\bar N)$ suppression and $f^{53/37}$!), and by `1.4–1.8×` across $10\text{–}100\,M_\odot$.
- **Early 3-body `m_ratio3_clamp` sensitivity (`results/r3_clamp_sensitivity.json`):** Because Eq. (12) omits the exact $\bar{\mathcal{F}}(m_1,m_2)$ kernel, clamping $M/(2\langle m\rangle)\ge c_{\rm lo}$ shifts `R3_floor` across $c_{\rm lo}\in\{0.1, 0.25, 0.5, 1.0\}$ as $f_{R3}(1, 1.5)\in[0.055, 0.305]$ ($f_{2D}\in[0.052, 0.263]$) and $f_{R3}(30, 1.0)\in[1.31, 4.02]\times 10^{-3}$. Even at $c_{\rm lo}=1.0$, `B2` and `B2_noDyn` remain $>10\times$ below $f_{\rm PBH}=1$ (with `CMB_cons` capping wide $\sigma$!).
- **Residual calibration offset:** Our $VT_{\rm eff}(\mathcal{M}_c)$ proxy sits $\sim 0.43\text{–}0.67\times$ below `2605.15749` for $\langle m\rangle \gtrsim 6\,M_\odot$ and $0.17\text{–}1.81\times$ around $M_c=1\,M_\odot$ (omitting full IMR waveform mass-ratio/spin selection, exact `O1–O4a` redshift integration, and exact $\bar{\mathcal{F}}(m_1,m_2)$). None of the $f_{\rm PBH}=1$ closure conclusions depend on a factor of 2 (margins are $20\times\text{–}4000\times$).

---

## 5. Boundary-Setting Constraints, Triangulum II Edge Sensitivity & Combination Rules

### 5.1 Boundary-setting constraints (`results/boundary_*.csv`)
From `results/boundary_*.csv` (which report both upper $\sigma_{\max}(M_c)$ and lower $\sigma_{\min}(M_c)$ boundaries with their dominant constraints; see [atlas_asteroid_windows.png](figures/atlas_asteroid_windows.png) and [atlas_stellar_and_o4a_validation.png](figures/atlas_stellar_and_o4a_validation.png)):

- **`A0_pre2026`:** $[10^{-18}, 6.9\times 10^{-18}]$ `Voyager` (closed); $[7.2\times 10^{-18}, 3.8\times 10^{-17}]$ `EGR` (closed); $[4.0\times 10^{-17}, 1.3\times 10^{-16}]$ `EGR`, $[1.3\times 10^{-16}, 7.2\times 10^{-16}]$ `Voyager`, $[8.7\times 10^{-16}, 5.8\times 10^{-13}]$ `EGR`, $[6.0\times 10^{-13}, 4.8\times 10^{-11}]$ `SUB` (open boundary); $>5.0\times 10^{-11}$ `SUB` (closed).
- **`A0_no_surv`:** `leane2026_leot_halpha_upper` replaces `EGR`/`Voyager` across $[3.6\times 10^{-18}, 1.1\times 10^{-15}]\,M_\odot$, closing $[3.6\times 10^{-18}, 5.0\times 10^{-17}]\,M_\odot$.
- **`A1_tri2_3sig` (plotted $[10^{18}, 2.41\times 10^{19}]\text{ g}$ domain):** `esser2025_tri2_3sigma` sets the lower boundary $\sigma_{\min}(M_c)$ across the monochromatic gap $[5.25\times 10^{-16}, 1.20\times 10^{-14}]\,M_\odot$ (peaking at $\sigma_{\min}=1.175$ at $M_c=2.00\times 10^{-15}\,M_\odot$), while `leane2026_leot_halpha_upper` ($[5.2\times 10^{-17}, 1.1\times 10^{-15}]$), `EGR` ($[1.2\times 10^{-15}, 5.8\times 10^{-13}]$), and `SUB` ($[6.0\times 10^{-13}, 4.8\times 10^{-11}]$) set the upper boundary. Under `A1_tri2_3sig_ext1e17g`, `tri2_3sig_ext1e17g` closes $[6.0\times 10^{-17}, 2.8\times 10^{-15}]\,M_\odot$ for all $\sigma$, and sets $\sigma_{\min}$ over $[2.9\times 10^{-15}, 1.2\times 10^{-14}]\,M_\odot$.
- **`A2_tri2_2sig`:** `leane2026_leot_halpha_upper` sets Island 1's left boundary ($[5.2\times 10^{-17}, 5.8\times 10^{-16}]$); `esser2025_tri2_2sigma` severs $[6.0\times 10^{-16}, 1.6\times 10^{-14}]\,M_\odot$ for **all** $\sigma$ (widening to $[6.0\times 10^{-16}, 3.2\times 10^{-14}]\,M_\odot$ under `A2_tri2_2sig_figE1_1e22g`); `EGR` sets Island 2's left-upper slope ($[1.7\times 10^{-14}, 5.8\times 10^{-13}]$, or $[3.3\times 10^{-14}, 5.8\times 10^{-13}]$ for `figE1_1e22g`); `SUB` sets the right slope ($[6.0\times 10^{-13}, 4.8\times 10^{-11}]$).
- **`B0_std_PRhalo` (`[1, 1000] M_sun`, closed everywhere):** `LVK_O4a_2D_S1S2_R3` ($[1.0, 266]\,M_\odot$), `agius2024_cmb_pr_halo` ($[282, 944]\,M_\odot$).
- **`B2_relOGLE7x_R3_consCMB` (`[1, 1000] M_sun`, closed everywhere):** `LVK_O4a_2D_R3_floor` ($[1.00, 211]\,M_\odot$), `Segue1` ($[224, 944]\,M_\odot$).

### 5.2 Triangulum II upper- and lower-edge sensitivity (`results/tri2_edge_sensitivity.json`, [tri2_edge_sensitivity.png](figures/tri2_edge_sensitivity.png))

Because PBH capture by stars during star formation is an independent Poisson process (Esser et al. 2025, `2503.03352` Eqs. 3–6 and Appendix E), the mean number of captured PBHs for an extended mass function $\psi(m)$ is additive over $m$,
$$\bar{N}_{\rm tot}(M_\star) = \eta\,\nu(M_\star)\int_0^\infty \psi(m)\,R_{\rm bin}(m)\,dm = f_0\,\eta\,\nu(M_\star)\int_0^\infty \frac{\psi(m)}{f_{\max}(m)}\,dm,$$
where $R_{\rm bin}(m)=\nu_{\rm binary}(m)/\nu_{\rm single}$ is weak in its dependence on $M_\star$ (Appendix E.2) and is published directly in Fig. E.1 over $[10^{18},\,10^{22}]\text{ g}$. Consequently, PBHs heavier than the monochromatic $f_{\max}=1$ crossing ($7.54\times 10^{19}\text{ g}$ at $2\sigma$; $2.41\times 10^{19}\text{ g}$ at $3\sigma$) still contribute $1/f_{\max}(m) = R_{\rm bin}(m)/f_0 > 0$ to the Carr+2017 linear integral. Setting $1/f_{\max}=0$ above $f=1$ artificially drops this high-mass tail. Conversely, Esser & Tinyakov (`2612.13834` Eq. 1) validate Bondi destruction down to $m_0\sim 10^{17}\text{ g}$, whereas Fig. 7 of `2503.03352` terminates at $10^{18}\text{ g}$.

The table below compiles all 16 combinations of significance ($2\sigma$, $3\sigma$), lower edge ($10^{18}$ vs $10^{17}\text{ g}$), and upper edge (Fig. 7 truncated at $f=1$; holding $f=1$ up to $10^{20}\text{ g}$; Fig. E.1 continuation to $10^{20}\text{ g}$; full published Fig. E.1 continuation to $10^{22}\text{ g}$), reporting production-grid results (`max` rule, with `quad`/`sum` notes) and exact-$M_c$ high-resolution scans ($\Delta\sigma=0.005$, $n_u=4001$, $n_\sigma=9.0$):

| Scenario (`max` rule) | Lower edge | Upper edge | Area [dex$\cdot\sigma$] | Bridge? (`max` / `quad` / `sum`) | $M_c=2\times 10^{-14}\,M_\odot$ grid $\sigma$ (peak $f$) | Exact $M_c=2\times 10^{-14}$ $\sigma$ (peak $f$) | $M_c=2\times 10^{-15}\,M_\odot$ grid $\sigma$ (peak $f$) | Main island $M_{c,\min}$ (any $\sigma$) |
|---|---|---|---:|---|---|---|---|---|
| `A2_tri2_2sig` | $10^{18}\text{ g}$ | Fig. 7 ($f\le 1$) | 6.5375 | No / No / No | `[1.200, 1.825]` (`1.083`) | `[1.195, 1.840]` (`1.085`) | None (`0.729`) | $1.66\times 10^{-14}$ |
| `A2_tri2_2sig_hold1e20g` | $10^{18}\text{ g}$ | Hold $f=1$ to $10^{20}\text{ g}$ | 6.4020 | No / No / No | `[1.725, 1.825]` (`1.019`) | `[1.695, 1.840]` (`1.024`) | None (`0.725`) | $1.91\times 10^{-14}$ |
| `A2_tri2_2sig_figE1_1e20g` | $10^{18}\text{ g}$ | Fig. E.1 to $10^{20}\text{ g}$ | 6.4170 | No / No / No | `[1.700, 1.825]` (`1.023`) | `[1.675, 1.840]` (`1.029`) | None (`0.725`) | $1.91\times 10^{-14}$ |
| `A2_tri2_2sig_figE1_1e22g` | $10^{18}\text{ g}$ | Fig. E.1 to $10^{22}\text{ g}$ | 6.1235 | No / No / No | **None** (`0.889`) | **None** (`0.890`) | None (`0.720`) | $3.31\times 10^{-14}$ |
| `A2_tri2_2sig_ext1e17g` | $10^{17}\text{ g}$ | Fig. 7 ($f\le 1$) | 5.7985 | No / No / No | `[1.250, 1.825]` (`1.039`) | `[1.220, 1.840]` (`1.039`) | None (`0.598`) | $1.82\times 10^{-14}$ |
| `A2_tri2_2sig_ext1e17g_hold1e20g` | $10^{17}\text{ g}$ | Hold $f=1$ to $10^{20}\text{ g}$ | 5.6640 | No / No / No | **None** (`0.980`) | **None** (`0.982`) | None (`0.595`) | $2.19\times 10^{-14}$ |
| `A2_tri2_2sig_ext1e17g_figE1_1e20g` | $10^{17}\text{ g}$ | Fig. E.1 to $10^{20}\text{ g}$ | 5.6790 | No / No / No | **None** (`0.984`) | **None** (`0.986`) | None (`0.595`) | $2.09\times 10^{-14}$ |
| `A2_tri2_2sig_ext1e17g_figE1_1e22g` | $10^{17}\text{ g}$ | Fig. E.1 to $10^{22}\text{ g}$ | 5.3875 | No / No / No | **None** (`0.857`) | **None** (`0.858`) | None (`0.592`) | $3.63\times 10^{-14}$ |
| `A1_tri2_3sig` | $10^{18}\text{ g}$ | Fig. 7 ($f\le 1$) | 8.0235 | Yes ($\sigma\ge 1.175$) / Yes / No | `[0.000, 1.825]` (`>1`) | `[0.000, 1.840]` (`>1`) | `[1.175, 1.450]` (`1.138`) | $5.25\times 10^{-17}$ |
| `A1_tri2_3sig_hold1e20g` | $10^{18}\text{ g}$ | Hold $f=1$ to $10^{20}\text{ g}$ | 7.3535 | Narrow ($\sigma\ge 1.525$) / **No** / **No** | `[0.000, 1.825]` (`1.365`) | `[0.000, 1.840]` (`1.367`) | `[1.350, 1.450]` (`1.034`) | $5.25\times 10^{-17}$ |
| `A1_tri2_3sig_figE1_1e20g` | $10^{18}\text{ g}$ | Fig. E.1 to $10^{20}\text{ g}$ | 7.6185 | Narrow ($\sigma\ge 1.425$) / **No** / **No** | `[0.000, 1.825]` (`1.478`) | `[0.000, 1.840]` (`1.481`) | `[1.300, 1.450]` (`1.048`) | $5.25\times 10^{-17}$ |
| `A1_tri2_3sig_figE1_1e22g` | $10^{18}\text{ g}$ | Fig. E.1 to $10^{22}\text{ g}$ | 7.5555 | Narrow ($\sigma\ge 1.475$) / **No** / **No** | `[0.000, 1.825]` (`1.283`) | `[0.000, 1.840]` (`1.285`) | `[1.325, 1.450]` (`1.042`) | $5.25\times 10^{-17}$ |
| `A1_tri2_3sig_ext1e17g` | $10^{17}\text{ g}$ | Fig. 7 ($f\le 1$) | 6.8980* | **No / No / No** | `[0.000, 1.825]` (`>1`) | `[0.000, 1.840]` (`>1`) | **None** (`0.923`) | $2.88\times 10^{-15}$ |
| `A1_tri2_3sig_ext1e17g_hold1e20g` | $10^{17}\text{ g}$ | Hold $f=1$ to $10^{20}\text{ g}$ | 6.2575* | **No / No / No** | `[0.000, 1.825]` (`1.317`) | `[0.000, 1.840]` (`1.321`) | **None** (`0.850`) | $7.24\times 10^{-15}$ |
| `A1_tri2_3sig_ext1e17g_figE1_1e20g` | $10^{17}\text{ g}$ | Fig. E.1 to $10^{20}\text{ g}$ | 6.5010* | **No / No / No** | `[0.000, 1.825]` (`1.423`) | `[0.000, 1.840]` (`1.426`) | **None** (`0.859`) | $5.75\times 10^{-15}$ |
| `A1_tri2_3sig_ext1e17g_figE1_1e22g` | $10^{17}\text{ g}$ | Fig. E.1 to $10^{22}\text{ g}$ | 6.4380* | **No / No / No** | `[0.000, 1.825]` (`1.239`) | `[0.000, 1.840]` (`1.240`) | **None** (`0.855`) | $7.24\times 10^{-15}$ |

*\*For `A1_tri2_3sig_ext1e17g*`, main-island area is listed (`total = main + 0.0020 dex·σ`): 4 isolated grid cells at $M_c\in[5.25, 5.75]\times 10^{-17}\,M_\odot$, $\sigma\in[0.075, 0.175]$ (max $f=1.101$) arise solely under `max` from the adjacent hard step cutoffs of Tri II ($10^{17}\text{ g}$) and Leo T H$\alpha$ ($1.054\times 10^{17}\text{ g}$); they vanish completely (`0` cells, peak $f\le 0.843$ under `quad` and $\le 0.969$ under `max` with smooth power-law continuation of Leo T above $f=1$; `leot_step_artifact_check` in `results/tri2_edge_sensitivity.json`). Pure Fig. E.1 curves with Esser+2025 Fig. 5 $f_0=0.54$ / $0.78$ agree within $\Delta f \le 0.006$ (`peak f(2e-14)=0.895` at $2\sigma$; `peak f(2e-15)=1.045` at $3\sigma$), and Esser+2025's log-normal stellar IMF ($f_0=0.56$ at $2\sigma$) still excludes $M_c=2\times 10^{-14}\,M_\odot$ under Fig. E.1 to $10^{22}\text{ g}$ (`peak f=0.928` at $\sigma=1.845$). Replacing the flat $10^{17}\text{ g}$ lower extension by a physical cooling-time taper $\nu_{\rm eff}(m)/\nu(10^{18}\text{ g}) \propto 1 - \tau_{\rm Bondi}(m)/T$ with $T=13\text{ Gyr}$ and $\tau_{\rm Bondi}(10^{20}\text{ g}) = 5\text{ Myr}$ (`2612.13834` Eq. 1) — or even $2\times$ to $5\times$ slower accretion ($\tau_{\rm Bondi}(10^{20}\text{ g})=10\text{–}25\text{ Myr}$) — still eliminates the $3\sigma$ bridge completely (`bondi_taper_3sig_check` in `results/tri2_edge_sensitivity.json`: at $M_c=2\times 10^{-15}\,M_\odot$, $\max f_{\max}=0.930\text{–}0.980$ truncated at $f=1$ or $0.861\text{–}0.904$ with Fig. E.1 to $10^{22}\text{ g}$). Non-linear Jensen-inequality averaging of $P_S=\exp(-\bar{N}(D))$ over binary separation $D$ at $(2\times 10^{-14}\,M_\odot, \sigma=1.85, f_{\rm PBH}=1)$ (`jensen_and_ln_imf_audit`) still yields $f_{\rm eff}=0.544\text{–}0.577 > 0.54$ across $M_\star\in[0.4, 0.8]\,M_\odot$ even for 100% binaries ($f_b=1$), and rises to $0.758\text{–}0.794$ when including Triangulum II's inferred single-star fraction ($1-f_b=0.65$). All closed benchmark points above, as well as Window 3 up to `B2_noOGLE_noGW_noDyn`, are explicitly verified excluded across $\sigma\in[0,10]$ (`high_sigma_up_to_10_audit`, with $\max f_{\max}\le 1.51\times 10^{-2}$ for Window 3 over $\sigma\in[3.6,10]$, set by `agius2024_cmb_conservative_sph`), and exact-endpoint mapped quadrature matches all production asteroid areas to $\le 0.02\%$ (`exact_endpoint_quad_audit`). Exact bisection (`critical_cutoff_thresholds`) further quantifies how fragile both features are: continuing Tri II $2\sigma$ along Fig. E.1 closes $M_c=2\times 10^{-14}\,M_\odot$ completely once the upper cutoff reaches $M_{\rm hi,crit} = 1.18\times 10^{20}\text{ g}$ (just `0.073 dex` above $10^{20}\text{ g}$; `1.23e20 g` for pure Fig. E.1 $f_0=0.54$, `1.67e20 g` for LN IMF $f_0=0.56$), while extending Tri II $3\sigma$ below $10^{18}\text{ g}$ breaks the bridge once the lower cutoff reaches $M_{\rm lo,crit} = 5.63\times 10^{17}\text{ g}$ (`0.25 dex` below $10^{18}\text{ g}$, truncated at $f=1$) or $8.85\times 10^{17}\text{ g}$ (`0.053 dex` below $10^{18}\text{ g}$, with Fig. E.1 to $10^{22}\text{ g}$). Smoothly continuing the steep asteroid-edge curves (`Leo T Hα`, `EGR`, `Voyager`, `SUB`) above $f=1$ changes none of these Tri II benchmark peaks (`abs_diff < 1e-12`).*

### 5.3 Combination rules (`max_sigma_for_f1` in asteroid band)
- `A0_pre2026`, `A0_no_surv`, `A1_tri2_3sig`, `A1_tri2_3sig_ext1e17g`: `max = 2.400`, `quad = 2.350`, `sum = 2.300` (with upper continuation to $10^{20}$ / $10^{22}\text{ g}$: `sum` lowers to `2.275` / `2.250`).
- `A2_tri2_2sig` (Fig. 7 truncated and $10^{20}\text{ g}$ variants): `max = 2.400`, `quad = 2.350`, `sum = 2.275` (with full Fig. E.1 to $10^{22}\text{ g}$: `max = 2.400`, `quad = 2.325`, `sum = 2.225`).

---

## 6. Limiting-Case & Convergence Tables

### 6.1 Analytic and $\sigma\to 0$ checks (`results/limiting_case_checks.json`)
- Power-law analytic check ($f_{\max} = 0.03 M^{0.7}$, $\sigma\in\{0.5,1,2\}$): max relative error **$2.06\times 10^{-11}$**.
- Step-function analytic check ($\frac{1}{2}\mathrm{erfc}[\ln M_c/(\sqrt{2}\sigma)]$): max relative error **$8.28\times 10^{-3}$** (solely from the grid discontinuity at $M=1$).
- $\sigma=10^{-4}$ vs $\sigma=0$ across all loaded curves (strictly interior points $>0.01$ dex from edges): max $|\Delta\log_{10} I| = \mathbf{2.68\times 10^{-6}\text{ dex}}$ (`OGLEhc`).

### 6.2 Convergence tables (`results/convergence_tables.json`)
Production settings: **1D** $(n_u=801, n_\sigma=8.0)$ (and $n_u=4001, n_\sigma=9.0$ for exact-$M_c$ fine scans), **Grid** $(\Delta\log_{10}M_c=0.02, \Delta\sigma=0.025)$, **2D merger** $(n_q=61, n_\sigma=6.0)$. One step finer is included in every table:

| Test | Setting | $\sigma_{\max}$ (`A2`) | Area (`A2`) [dex$\cdot\sigma$] | Area (`A2_figE1_22` / `A1_ext17`) | $f(30, 1.0)$ | $f(10, 1.5)$ |
|---|---|---:|---:|---:|---:|---:|
| 1D quad | `(201, 5.0)` | 2.600 | 6.89550 | — | — | — |
| 1D quad | `(401, 6.0)` | 2.425 | 6.60850 | — | — | — |
| **1D quad (prod)** | **`(801, 8.0)`** | **2.400** | **6.53750** | — | — | — |
| 1D quad (finer) | `(1601, 10.0)` | 2.400 | 6.53800 | — | — | — |
| Grid | `(0.08, 0.10)` | 2.400 | 6.71200 | — | — | — |
| Grid | `(0.04, 0.05)` | 2.400 | 6.59200 | — | — | — |
| **Grid (prod)** | **`(0.02, 0.025)`** | **2.400** | **6.53750** | **6.12350 / 6.90000** | — | — |
| Grid (finer) | `(0.01, 0.0125)` | 2.400 | 6.51375 | 6.09463 / 6.87863 | — | — |
| 2D merger | `(31, 4.0)` | — | — | — | $1.094303\times 10^{-4}$ | $2.931358\times 10^{-4}$ |
| **2D merger (prod)** | **`(61, 6.0)`** | — | — | — | **$1.094405\times 10^{-4}$** | **$2.942164\times 10^{-4}$** |
| 2D merger | `(101, 7.0)` | — | — | — | $1.094381\times 10^{-4}$ | $2.942263\times 10^{-4}$ |
| 2D merger (finer) | `(141, 8.0)` | — | — | — | $1.094364\times 10^{-4}$ | $2.942042\times 10^{-4}$ |

At one step finer grid resolution (`0.01, 0.0125`), all 16 Tri II edge variants converge to `<0.5%` in area (`-0.31%` to `-0.47%`) with 48/48 identical bridge topologies across `max`/`quad`/`sum` rules (`results/convergence_tables.json`); in particular, `A2_tri2_2sig_figE1_1e22g` preserves exact exclusion at $M_c=2\times 10^{-14}\,M_\odot$ (`max_f = 0.8892` at both resolutions) and `A1_tri2_3sig_ext1e17g` preserves exact bridge loss at $M_c=2\times 10^{-15}\,M_\odot$ (`max_f = 0.9225` at both resolutions). Exact closed-form piecewise-analytic (`erfcx`) integration across 9 key Tri II / `EGR` / `Leo T` benchmarks agrees to `<10^{-3}` against `n_u=4001` uniform quadrature and `<10^{-6}` against `n_u=801` exact-endpoint quadrature on all 7 Tri II benchmarks (`exact_analytic_erfcx_crosscheck` in `results/tri2_edge_sensitivity.json`), and extending Fig. E.1 analytically past $10^{22}\text{ g}$ to $10^{23}\text{ g}$ shifts $I_{\rm Tri\,II}(2\times 10^{-14}\,M_\odot, 1.85)$ by only $1.8\times 10^{-5}$.

Mass-cutoff sensitivity test at $(M_c=10^{-13}\,M_\odot, \sigma=2.0)$: truncating `EGR` at $\log_{10}M\in[-18, -9]$ yields $I_{\rm EGR}=0.00361$ (**loses 97% of the integral**), whereas $[-20, -6]$ and $[-25, 0]$ match identically ($0.116979183799$).

---

## 7. Scope & Weakest Steps
- **Log-normal only:** We do not test critical-collapse, skew-lognormal, or multi-modal (QCD Thermal History) mass functions.
- **2D merger calibration:** Our $VT_{\rm eff}(\mathcal{M}_c)$ proxy sits $\sim 0.43\text{–}0.67\times$ below `2605.15749` for $\langle m\rangle \gtrsim 6\,M_\odot$ and $0.17\text{–}1.81\times$ around $M_c=1\,M_\odot$ (with $0.32\text{–}1.37\times$ at intermediate masses), and uses $z=0$ `S_2(f)` without full O1–O4a injection likelihoods or `2610.28723` cluster-formed binary rates (which we bound instead by the extreme `B2_noGW_noDyn` case dropping early 3-body completely).
- **Triangulum II digitization & domain edges:** `2503.03352` Fig. 7 is a raster PNG (flood-fill precision $\sim 0.002$ in $f_{\rm PBH}$, verified against the exact vector Fig. E.1 curve). Above $10^{19}\text{ g}$, Esser et al.'s Fig. E.1 ratio $R_{\rm bin}(m)$ is itself a conservative lower bound (neglecting perturbed PBHs in binaries and conservatively applying the binary ratio rather than a single+binary mixture); a full three-body binary-star calculation could tighten the bound further above $10^{19}\text{ g}$. Below $10^{18}\text{ g}$, `2503.03352` stops at $10^{18}\text{ g}$ while `2612.13834` supports Bondi destruction down to $\sim 10^{17}\text{ g}$, so both cutoffs (and all upper continuations) are reported explicitly in Section 5.2.
- **Single-point domain edge:** Setting $1/f_{\max,j}=0$ outside each digitized curve's plotted endpoint slightly softens steep curves near $f=1$ (e.g., `EGR` at $4.0\times 10^{-17}\,M_\odot$ in `A0_pre2026`, or the 4-cell step-cutoff artifact near $5.5\times 10^{-17}\,M_\odot$ in `A1_tri2_3sig_ext1e17g` under `max`), whereas for the shallow Tri II curve we explicitly evaluate the physical Fig. E.1 continuation above $f=1$.
- **Linear-combination caveat for collective observables:** Outside binary mergers, collective probes (`DynEff`, `Lya`, `PlIso`, `Segue1`, `Eridanus`) are evaluated via the standard Carr+2017 linear integral (`2601.06024` Sec. VI notes potential corrections from mass segregation and Poisson clustering).

---

## 8. Reproduction Command

Runtime: ~125 s on 1 CPU core (`OMP_NUM_THREADS=1`). Run from inside the solution folder:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 compute_atlas.py
python3 make_figures.py
```

Key outputs:
- `data/digitized/esser2025_figE1_nu_ratio.dat`
- `results/atlas_summary.json`
- `results/tri2_edge_sensitivity.json`
- `results/connected_islands.json`
- `results/mw_halo_optical_depths.json`
- `results/merger_2d_validation.json`
- `results/convergence_tables.json`
- `results/limiting_case_checks.json`
- `results/benchmark_points.json`
- `results/boundary_*.csv`
- `results/atlas_grids.npz`
- `figures/atlas_asteroid_windows.png`
- `figures/tri2_edge_sensitivity.png`
- `figures/atlas_stellar_and_o4a_validation.png`
