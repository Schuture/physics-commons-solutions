# [PC-013799] Matched EIC model widths for reconstructed dijets and jet-tagged recoil

### Problem

[PC-013799 · Nuclear broadening of the back-to-back peak in small-x DIS](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13799)

### Which open part does this address?

We estimate the change in away-side RMS width after recoil, showering, jet reconstruction and fragmentation at a matched electron–gold and electron–proton benchmark. The model gives a small positive dijet shift. Experimental distinguishability remains open.

### Result

At $\sqrt{s_{eN}}=90$ GeV, $Q^2=4$ GeV$^2$, $y=0.85$, $P_T=4$ GeV and $z_1=z_2=1/2$, the nominal gold model uses $S_{\rm Au}=S_p^{2.67}$. Widths are normalized separately on $|\Delta\phi-\pi|\le0.3\pi$ and subtracted in the order Au minus proton.

- **Reconstructed final states.** The WW recoil model followed by Pythia 8.319 and FastJet 3.5.2 gives **+0.00617 ± 0.00176 rad** for anti-$k_T$ $R=0.4$ dijets and **+0.00978 ± 0.00131 rad** for a tagged jet against the rest of the visible recoil in a $\Delta\eta=3$ interval. The idealized $b_{\rm imp}\le3$ fm sample gives +0.01554 ± 0.00151 rad for the latter. Two leading visible hadrons give +0.00597 ± 0.00225 rad. The original selection included all visible particles and gives +0.00755 ± 0.00186 rad. Errors are paired Monte Carlo statistics only. These are conditional simulations with a common input recoil cut, $0.02\le q_T\le3.4$ GeV.
- **Analytic check.** Integrating the model over the imbalance at fixed $|(\mathbf k_1-\mathbf k_2)/2|=4$ GeV, with the same input $q_T$ interval and **both effective parton magnitudes between 3 and 5 GeV**, gives +0.00460 rad (1.40%) for the $R=0.4$ dijet model and +0.00538 rad (1.73%) for the fixed-fragmentation dihadron model. The original +0.0078 and +0.0080 rad and the original scan tables are **equal-parton-$p_T$ slices**, $p_{1T}=p_{2T}=P_T$. Neither analytic projection implements the Pythia final-state cuts, so direct numerical comparison is inappropriate.

### Earlier work and scope

[Ke et al.](https://arxiv.org/abs/2609.04964) already showed that global recoil retains sensitivity after hadronization. [Lin and Zhou](https://arxiv.org/abs/2609.02280) proposed jet-tagged fiducial recoil. [Zheng et al., Table II](https://arxiv.org/abs/1403.2413) found that initial showers dominate the away-side dihadron width in $e+p$ at an EIC. [Cassar et al.](https://arxiv.org/abs/2503.08447) found major contributions from initial showers and fragmentation at RHIC. [Duan et al., Fig. 8](https://arxiv.org/abs/2609.03434) already compared matched dihadron RMS widths. Here the contribution is the quantitative matched reconstructed-jet and fiducial-recoil **angular width shifts** under specified cuts. The analytic models use ingredients from [Caucal et al.](https://arxiv.org/abs/2308.00022) and [Caucal and Salazar](https://arxiv.org/abs/2405.19404). See also the [STAR and FoCal comparison](https://arxiv.org/abs/2512.21466).

### Claim

Partial model result. No detector or luminosity projection, realistic centrality selection, full non-back-to-back dynamics or target-remnant simulation.

### Materials

[Solution](solution.md) · [Reproduction and file guide](README.md) · [Machine-readable result](result.json)
