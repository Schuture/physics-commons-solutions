# PC-006586: QCD, HQET, UChPT, and Dispersive Description of $B \to D^{(*)}\pi\pi\ell\nu$ and $B \to D^{(*)}\eta\ell\nu$ Gap Decays

Model-level QCD/HQET/coupled-channel-UChPT/dispersive study of the remaining inclusive-minus-exclusive charm semileptonic gap channels $B \to D^{(*)}\pi\pi\ell\nu$ and $B \to D^{(*)}\eta\ell\nu$ (beyond the $D\eta$ S-wave treatment of arXiv:2605.03021). Full derivations, verification tables, and open problems are documented in `solution.md`; structured summary metadata are in `result.json`.

## Headline Numerical Results

- **$B \to D^{(*)}\eta\ell\nu$ ($S+P+D$ totals, double-counting-free coherent $J^P = 1^-$ $D^*$–$D_1^*$ refit to $D_s^{(*)}K$ across $q_0^{\rm BW} \in [0.25, 0.50]\;\text{GeV}$ with $\phi_P = 39.3^\circ \pm 3.0^\circ$):**
  - $\mathcal{B}(B^+ \to D^0\eta\ell^+\nu) = (1.61 \pm 0.66) \times 10^{-4}$ ($B^0$: $(1.50 \pm 0.62) \times 10^{-4}$; `1.79%` of Belle II's `0.90%` assumption).
  - $\mathcal{B}(B^+ \to D^{*0}\eta\ell^+\nu) = (1.74 \pm 1.33) \times 10^{-4}$ ($B^0$: $(1.61 \pm 1.24) \times 10^{-4}$; `1.93%` of Belle II's `0.90%` assumption).
  - Combined $D\eta + D^*\eta$: $(3.35 \pm 1.49) \times 10^{-4}$ (`1.86%` of Belle II's `1.80%` combined assumption, confirming across all $L=0,1,2$ that $D^{(*)}\eta$ cannot fill the gap).
- **Narrow $D_1(2420)/D_2^*(2460) \to D^{*0}\pi^+\pi^-$ benchmark, Belle 2004 upper-limit confrontation, and exact $D_1$–$D_1'$ mixing:**
  - Correcting HQET heavy-meson normalization, Falk–Luke Eq. (4.5) sequential pion kinematics ($\mathbf{F}_t = E_1 P(t)\mathbf{p}_2$), and exact orthogonal one-iteration Khuri–Treiman $\pi\pi$ FSI across all three sequential modes (with PDG 2024 self-consistent $\mathcal{B}(D_2^{*0}\to D^-\pi^+) = 0.377$) reduces the unmixed pure-sequential two-pole UChPT enhancement over HQET-normalized single-BW+KT $D_0^*(2318)/D_1'(2427)$ from `2.5×/2.0×` to **`1.49×`** ($D_1$, `1.30×` `hqss`) and **`1.30×`** ($D_2^*$, `1.13×` `hqss`), giving an **upper-end unmixed pure-sequential benchmark** $\mathcal{B}(B^+ \to D_1/D_2^*(\to D^{*0}\pi^+\pi^-)\ell^+\nu) = (0.0153 \pm 0.0057)\%$ (`0.0133%` `hqss`, `0.0113%` single-BW+KT) vs. Belle 2022's $(0.070 \pm 0.017)\%$ (`3.05σ` non-narrow excess).
  - Confronting Belle 2004's 90% CL hadronic upper limits (`arXiv:hep-ex/0410091`, Table I: $<0.06\times 10^{-4}$ for $B^-\to D_1^0\pi^-, D_1^0\to D^{*0}\pi^+\pi^-$ and $<0.22\times 10^{-4}$ for $B^-\to D_2^{*0}\pi^-, D_2^{*0}\to D^{*0}\pi^+\pi^-$) gives **`0.055 × 10^{-4}`** for $D_1$ via Belle 2004 $D^0\pi^+\pi^-$ (below `<0.06`), `0.085 × 10^{-4}` via Belle 2003 $D^{*+}\pi^-$ (`0.092` PDG 24; `0.074` `hqss`), and `0.243 × 10^{-4}` for $D_2^*$ via Belle 2003 $D^+\pi^-$ (`0.255` PDG 24; `0.208` at $q_0=0.50$; `0.210` `hqss`; `0.183` single-BW+KT). The corrected UChPT+KT $M(\pi^+\pi^-)$ spectrum matches Belle 2004 Fig. 2a (`Δ(-2 ln L) = -0.10` vs. Belle MC). An exact $4\times 4$ Dirac-trace HHChPT $D_1$–$D_1'$ mixing relation shows $\kappa_{\rm mix} = (g'/f')\tan\theta_1 \approx +0.05$ clears all Belle 2004 limits simultaneously (`0.037`/`0.058` and `0.218 × 10^{-4}`, SL `0.0131%`) while strictly preserving the $D_1\to D\pi^+\pi^-$ Dalitz shape and $f_{\pi\pi}$. Directly combining Belle 2004's limits with Belle 2003/2004/PDG and Belle 2022 bounds the semileptonic narrow feed-down model-independently below `0.0133–0.0145%` (central ref; `≥ 3.1σ` non-narrow excess).
- **Updated $\pi\pi$ isospin extrapolation factors** (vs. arXiv:2605.03021 uniform-prior $1\sigma = 0.433$):
  - $f_{\pi\pi}(B^+) = 2.278 \pm 0.172$ (`2.52×` tighter; remaining `39.3%` non-$D_1$ set to `2.25 ± 0.433`, supplying `98.1%` of variance).
  - $f_{\pi\pi}(B^0) = 2.283 \pm 0.131$ (`3.29×` tighter; remaining `29.7%` non-$D_1$ supplies `95.5%` of variance).
  - $f_{\pi\pi}^* = 2.255 \pm 0.338$ (`1.28×` tighter; remaining `78.1%` non-narrow supplies `99.9%` of variance; `2.255 ± 0.344` under Belle 2004 direct cap, `2.262 ± 0.365` single-BW).

## Reproduction

Run on a single CPU core (~170 s) from this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py
```

## Files

- `solution.md` — full technical write-up, verification tables, and open problems.
- `result.json` — machine-readable summary claim and verification record.
- `constants.py` — physical constants and experimental inputs.
- `uchpt.py` — coupled-channel $\mathcal{O}(p^2)$ UChPT $T$-matrices ($0^+$ and $1^+$).
- `hqet_formfactors.py` — BLR (2017) $B\to D^{**}\ell\nu$ and BLPR (2017) $B\to D^{(*)}\ell\nu$ form factors.
- `dipion_omnes.py` — GKPY (2011) Omnès functions, $\rho$–$\omega$ mixing, and 2-channel $\pi\pi$–$K\bar{K}$ $T$-matrix.
- `d_eta_beyond_swave.py` — Part B: $B\to D^{(*)}\eta\ell\nu$ and $D_s^{(*)}K\ell\nu$ ($S, P, D$, coherent $1^-$ profile-likelihood refit).
- `d_pipi_4body.py` — Part A: $B\to D^{(*)}\pi\pi\ell\nu$, sequential two-pole UChPT + exact orthogonal KT $\pi\pi$ FSI, exact $D_1$–$D_1'$ mixing, Belle 2004 upper-limit and Fig. 2a confrontation, and gap update.
- `run_all.py` — master reproduction script generating all JSON/CSV outputs in `data/`.
- `data/` — `summary_results.json`, `spectrum_Deta.csv`, `spectrum_Dsteta.csv`, `spectrum_D1_to_Dpipi.csv`, and `spectrum_nonD1_dipion.csv`.
