# PC-9644: Spike-to-LFP transfer of criticality signatures in 2D spiking models: branching ratio, avalanches and a negative-lag estimator

In simulated 2D spatial branching networks, the unfiltered 1/r-overlap LFP gave a multistep-regression (MR) branching ratio within 0.0041 of the true m (L=20 mm, m from 0 to 0.995), whereas 3-SD thresholded LFP avalanches (0.1–200 Hz) gave size exponents of 1.51–1.61 across m=0.85–0.995 with crackling-relation mismatch 0.75–1.02. Assuming single-pole Markovian spike–field cross-covariance and a stable causal linear filter with H(1/m_q)≠0, negative-lag (LFP-leading) spike–LFP cross-covariance cancels the filter poles analytically; in simulation with 40 ms low-pass or causal 4–40 Hz filtering, it recovered m to within 0.023 for m from 0 to 0.99.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-9644

Limits: Model-based only, with isotropic 2D kernels and m≤0.995; no paired biological data were analyzed. The negative-lag method failed in a tested E/I LIF regime with conduction delay and inhibitory feedback and loses signal near m=1 under bandpass, and thresholded-LFP exponents change with electrode spacing, bin width and threshold. The verifier did not re-run the full simulation pipeline end to end.
