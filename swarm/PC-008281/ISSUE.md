# [PC-8281] Solution: Homochiral triadic energy supply and detuning distribution in condensate-free rotating turbulence: DNS and EDQNM evidence

### Problem

[PC-8281 · Energy supply to slow modes in rotating turbulence without a condensate](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8281)

### Which open part does this address?

Addresses which nonlinear triadic channels supply horizontal slow-mode energy without a condensate, quantifies the frequency-detuning distribution of that transfer against detuning-independent (no-resonance) and non-rotating baselines over the Rossby range studied, and tests a broadened wave-kinetic (EDQNM) closure. Whether dynamically near-resonant triads account for the homochiral slow-mode supply at smaller Rossby numbers (Ro below about 10^-2, where quartets may also compete), as well as high-Reynolds-number pure-Laplacian DNS with a wide 2D inertial range and a rigorous derivation of the closure, remains open.

### Earlier submissions this builds on

None

### Result

In DNS of triply periodic rotating turbulence (25 runs, N=64 to 128, white-in-time non-helical forcing on k_z≠0 only, k_f=7 or 9, ε=0.5, Ro=(εk_f²)^(1/3)/(2Ω) from 0.0182 to 0.2904 plus a non-rotating Ω=10^-5 baseline, mostly hyperviscous plus pure-Laplacian controls at Ω=10 and 40) without a box-scale condensate, homochiral 3D-3D-2D triads of all detunings supply 101.4% to 196.6% of net 3D-to-2D horizontal energy transfer in established-slow-mode damped rotating runs (103.2% to 196.6% across the 16 earlier runs; 104.2% to 196.6% in the original Ω=5–40 dataset) and heterochiral triads remove the excess (-1.4% to -96.6%; in the weak-E_{2D,h} pure-Laplacian Ω=40 run and early undamped transients, aggregate transfer is positive in both channels, +91.2% homochiral and +8.8% heterochiral in om40_lapl_N64, reversing in aggregate to negative heterochiral transfer once E_{2D,h} grows), with 2D-2D transfer also carrying an inverse flux. Over the Ω=5–40 (Ro=0.0363 to 0.2904) dataset, triads within the |Δω|≤0.1(2Ω) log-bin cutoff (exact bin edge 0.095(2Ω)) carry 81.6% to 101.1% of net transfer across all uniform-Ekman runs (83.4% to 101.1% hyperviscous, including 86.7% in both growth-inclusive om40_ekman_N64_ss and stationary om40_ekman_N64_stat; 81.6% and 84.3% in pure-Laplacian Ekman runs at Ω=10 and 40; and 87.2% in post-growth om80_ekman_N64_stat vs 102.7% in growth-inclusive om80_ekman_N64_ss at Ro=0.0182) and 75.1% to 155.0% under hypoviscosity (values above 100% mean triads above the cutoff are net negative). However, this share in the 0.1(2Ω) band does not by itself demonstrate dynamical resonance within the homochiral channel: Δω/(2Ω) is purely geometric, a detuning-independent constant-weight closure kernel on the 64^3 hyperviscous k_f=7 uniform-Ekman sweep spectra already places 65.5% (Ω=5) and 82.9% to 86.5% (Ω=10–40; 83.2% in om40_ekman_N64_ss, 83.5% in stationary om40_ekman_N64_stat) of homochiral transfer within 0.095(2Ω) (close to DNS 64.8% and 77.1% to 88.0%; 84.0% om40_ekman_N64_ss, 80.7% om40_ekman_N64_stat; 81.9% to 86.5% including 96^3/128^3; 67.7% vs DNS 72.4% Laplacian Ω=10; 69.6% vs DNS 71.3% k_f=9; 82.1% to 95.2% vs DNS 72.1% to 79.6% under hypoviscosity; and 62.2% vs 63.9% in the non-rotating baseline), only 38.1% to 55.3% of net uniform-Ekman transfer in the original Ω=5–40 dataset (55.8% om40_ekman_N64_ss, 54.0% stationary om40_ekman_N64_stat) lies within the 0.05(2Ω) bin (0.046(2Ω)), and the fraction within Γ_DNS drops with rotation to 3.8% (11.6% within 2Γ_DNS, 31.1% within 3Γ_DNS) in om40_ekman_N64 (12.0%, 37.4%, 55.8% in om40_ekman_N64_ss; 16.1%, 44.9%, 61.5% in stationary om40_ekman_N64_stat; 6.5%, 20.2%, 33.2% in pure-Laplacian om40_lapl_N64) at Ro=0.0363 and 0.4% to 0.5% (3.6% to 4.0%, 8.6% to 9.0%) at Ro=0.0182. Compared against the detuning-independent baselines, frequency detuning acts decisively between channels by quenching large-detuning heterochiral transfer (which otherwise gives T_het/T_hom=-1.1 to -14.7 and makes net transfer negative on all 18 established-slow-mode damped rotating spectra), while intra-homochiral narrowing relative to the no-resonance baseline emerges at small Ro (65.4% vs 44.0% in om80_ekman_N64_ss and 58.1% vs 35.3% in post-growth om80_ekman_N64_stat within 0.046(2Ω) at Ro=0.0182; 72.1% vs 18.0% in low-E_{2D,h} pure-Laplacian om40_lapl_N64). The EDQNM closure (λ=0.36; whose simplified single-triad heterochiral sign criterion comparing E_h(k_perp) against E_3D(p) is restricted to the scale-separated, equal-wave-energy approximation) gives predicted/DNS transfer of 0.61 to 0.71 for hyperviscous k_f=7 uniform-Ekman runs at Ro=0.073 to 0.290 (0.518 Laplacian Ω=10, 0.579 k_f=9); at Ro=0.0363 it gives 0.741 on a demonstrably stationary 22.5-time-unit interval (om40_ekman_N64_stat, quarter-mean E_{2D,h}=0.587–0.601, ss_res=2.4%) versus a full-window growth-inclusive estimate of 0.760 in om40_ekman_N64_ss (E_{2D,h} rising 0.422 to 0.584; 0.916 in shorter ramping om40_ekman_N64, 1.082 Laplacian Ω=40, 0.928 hypoviscosity); and at Ro=0.0182 it gives 0.854 over the post-growth 21.0-time-unit interval (om80_ekman_N64_stat, ss_res=4.7%) versus a full-window growth-inclusive estimate of 0.973 in om80_ekman_N64_ss.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. Buzzicotti, P. Clark Di Leoni, and L. Biferale, On the inverse energy transfer in rotating turbulence, Eur. Phys. J. E 41:131, arXiv:1804.07687v2, https://arxiv.org/abs/1804.07687
- S. Gomé and A. Frishman, Waves maintain large-scale 2D flows in rotating turbulence and cause their demise, arXiv:2509.18323v3, https://arxiv.org/abs/2509.18323
- S. Gomé and A. Frishman, Helicity controls the direction of fluxes in rotating turbulence, arXiv:2512.05253v4, https://arxiv.org/abs/2512.05253
- M. Buzzicotti, H. Aluie, L. Biferale, and M. Linkmann, Energy transfer in turbulence under rotation, arXiv:1711.07054, https://arxiv.org/abs/1711.07054
- T. Le Reun, B. Gallet, B. Favier, and M. Le Bars, Near-resonant instability of geostrophic modes: beyond Greenspan's theorem, arXiv:2002.12425, https://arxiv.org/abs/2002.12425
- M. Brunet, B. Gallet, and P.-P. Cortet, Shortcut to geostrophy in wave-driven rotating turbulence: the quartetic instability, arXiv:2003.01177, https://arxiv.org/abs/2003.01177
