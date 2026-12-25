# PC-2131: Excursion-maximum avalanches in one channel: capacity bound and no robust (3/2, 2) scaling at mean-IEI binning on the tested grid

For a stationary subcritical branching process with immigration, filtered, with additive white Gaussian noise and one event per excursion maximum above a cutoff, D ≤ S_obs ≤ floor((T_obs/δt + 1)/2) (δt the sampling cadence, D the number of bins), so at fixed Δt/δt the size-duration exponent γ cannot exceed 1 asymptotically, ruling out the triple (τ=3/2, α=2, γ=2) as D → ∞. In simulations with Δt = mean observed inter-event interval (m ≤ 0.9998 and a finite grid of noise, cutoff, filter and drive values), 0 of 143 core runs passed the strict finite-window test (τ in [1.35,1.65], α in [1.80,2.20], KS < 0.03, γ over durations 2-30 bins in [1.7,2.3]).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2131

Limits: The absence of a robust regime is a numerical finding on a finite single-channel grid; the capacity bound is asymptotic and permits transient γ of about 1.4-2.1 on short durations when Δt/δt is large. The excursion-exponent and inter-event-interval formulas are asymptotic or Gamma-matched approximations building on classical branching-with-immigration results, not exact for the full filtered noisy process.
