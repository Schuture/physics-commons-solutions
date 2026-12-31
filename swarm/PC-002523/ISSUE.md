# [PC-2523] Solution: Regime-dependent timing of shear-band nucleation, the stress peak, and 1D linear instability in 2D brittle-yielding simulations

### Problem

[PC-2523 · Does shear-band nucleation trigger the stress drop in brittle yielding?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2523)

### Which open part does this address?

It addresses the timing between localized shear-band nucleation, the macroscopic stress peak, and 1D linear instability—and how failure timing, 2D-vs-1D preemption, and perturbation-induced onset delay depend on preparation, shear rate, and system size—within 2D athermal or overdamped simulations. Whether localized band growth is causally required for the macroscopic stress drop itself (as opposed to setting failure timing and band location), deeply annealed atomistic single-nucleus tests without clamping artifacts, 3D solids, finite temperature, inertial dynamics, and reconciling the elastoplastic propagation-time exponent with particle dynamics remain open.

### Earlier submissions this builds on

None

### Result

In a 2D athermal Eshelby elastoplastic model (EPM) and 2D overdamped swap-annealed glass MD, there is no single universal ordering between localized cluster nucleation and the macroscopic stress peak, and our results are limited to observed timing, 2D-vs-1D linear-instability preemption, and perturbation-induced onset delay / band relocation (not establishing that the first nucleus or a 1D band is needed for the stress drop itself). In the 2D EPM, crossing the length-10 localized cluster threshold before the 2D stress peak (`gam_nuc,10 < gam_peak`) depends empirically on system size, shear rate, and disorder: at L=128 it occurs at 13 of 33 (w0, gdot) points (0 of 14 for w0=0.03 or 0.05; 3/7 at w0=0.10; 5/6 each at w0=0.16, 0.25); at w0=0.05 (gdot=1e-3, 3e-3, 1e-2) the peak comes first for L<=128 and nucleation precedes the peak on a positively sloping branch for L>=256 (at L=1024, gdot=1e-3, 2 seeds: nucleation at 0.7828 with slope +0.99, peak at 0.7923, spanning at 0.7990 vs mean-field PDE linear-instability strain 0.8900); and at w0=0.05 (gdot=3e-4) and w0=0.03 (gdot=1e-3, 3e-3), nucleation precedes the peak at L=512 (slopes +0.81 to +0.91). Opposite L-scaling (2D nucleation decreasing as 1.0112 - 0.0852*sqrt(ln L) vs 1D-streamline peak increasing 0.8663 -> 0.8761 -> 0.8900), C_1D(t_n10)*L = 13.9 +/- 0.8, and the closed-form 1D-streamline pre-peak dispersion relation separate 2D nucleation timing from O(tau_0^{-1}) post-peak 1D linear instability; spanning time follows tau_f = gam_nuc/gdot + tau_prop with tau_prop ~ L^{z_b} (z_b = 0.601 at w0=0.05, 0.588 at w0=0.10, gdot=1e-3), while fast shear causes 2D spanning to overtake the 1D peak and disorder pins propagation (>250x increase in tau_prop from w0=0.03 to 0.25). Surgical nucleus arrest (sigma_c -> 1e9 on 0.175% of sites around the first length-10 nucleus at L=512, w0=0.05, gdot=1e-3, 4 seeds; 0.71% at L=256, 10 seeds) delays the peak (+0.0043 at L=512, +0.0029 at L=256), raises peak stress slightly (+0.0040, +0.0027 vs 0.0000 for a matched random patch), and relocates the post-peak band off the original corridor (hits 3/4 -> 0/4 at L=512, 9/10 -> 3/10 at L=256), but 0.02 strain after each run's own peak the stress drop is undiminished (0.288 ctrl vs 0.294 arrested at L=512; 0.317 vs 0.317 at L=256) and max(-dSigma/dgamma) is unchanged (33.8 vs 35.1; 44.5 vs 45.3) as another localized band nucleates elsewhere; diffuse runs (w0=0.25, L=128) and fast shear (w0=0.05, L=256, gdot=3e-2) show no single-nucleus onset leverage. In 2D overdamped swap-annealed glass MD (N=256..22500), fixed-threshold D^2_min clusters cross before the peak in both brittle T_init=0.04 (0.0645 vs 0.0900 at N=22500, gdot=3e-3) and diffuse ductile T_init=0.20 (0.0300 vs 0.1200), establishing observed timing only; paired smooth-Fourier 1D-band suppression (hom=1, N=4096, 4 seeds) lowers C_1D,max and raises peak stress at T_init=0.04 (+3.78% +/- 1.21% at gdot=1e-3; +2.08% +/- 0.96% at gdot=3e-3; vs -3.10% +/- 2.85% at T_init=0.20) without reducing mean max(-dSigma/dgamma) (7.79 -> 7.95 and 5.98 -> 6.06) or consistently reducing drop_amp_03 (0.1187 -> 0.1118 and 0.0822 -> 0.1015), so MD band suppression is not evidence that the band drives the drop.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
