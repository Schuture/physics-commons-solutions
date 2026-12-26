# [PC-982] Partial result for slightly eccentric equatorial Kerr inspirals — 1PA phase response and a local resonance calculation

### Problem

[PC-982 · First post-adiabatic LISA waveforms for generic Kerr inspirals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-982)

### Which open part does this address?

This gives first post-adiabatic (1PA) phase quadratures through order $e^2$ for equatorial orbits, conditional on supplied flux and frequency corrections. A separate local calculation tests feedback during a resonance. The equatorial inspiral has no radial–polar resonance. Generic inclined inspirals, the requisite Kerr self-force inputs, consistent spin evolution, plunge matching and long-observation LISA validation remain outside this result.

### Earlier submissions this builds on

None.

### Result

For $\epsilon=10^{-5}$ and $M=10^6 M_\odot$, choose the circular reference inspiral to reach $p_{\rm ISCO}+0.50$ in one year. Keep the initial orbit and duration fixed when perturbing it. Define

$$
r=\frac{\delta\mathcal F_0^{(1)}}{\mathcal F_0^{(0)}} .
$$

The numerator is the error in the **second-order circular flux coefficient**. The denominator is the **leading (0PA) circular flux**. The physical flux changes by $\epsilon r$ times its leading value. We use the same constant $r$ in energy and angular momentum balance. The 1PA phase error in the $(2,2)$ mode is $S_t r$, with $S_t$ given in §3.2 of `solution.md`.

On the supplied $\ell_{\max}=5$ grid, a 0.1 rad budget gives $|r|\lesssim 10.2\%$ at $a=-0.9$ and $0.74\%$ at $a=+0.9$. The earlier 10.1% and 0.74% used this same normalization with grid-rounded start radii, corresponding to 1.005983 and 1.000254 years. Neither pair gives a fractional accuracy relative to $\mathcal F_0^{(1)}$ itself. These sensitivities concern a single source of phase error.

For an isolated family of harmonics, use constant background drift $F$, linear detuning $\omega=w\cdot J$, and affine complex amplitudes $g_s(J)$ in the forcing $2\eta\,{\rm Re}\sum_{s>0}g_s e^{is\chi}$. Set $\alpha=w\cdot F\ne0$, $c_s=w\cdot g_s$, and $D=F\cdot\nabla$. Evaluate all coefficients at the unperturbed crossing $J=0$. Average over the incoming phase, extract the coefficient with an even window on the force, then take the Abel limit as in §4.2. In this model the coefficient of $\epsilon\eta^2$ in the incoming-phase-averaged action jump is

$$
\sum_{s>0}\frac{2\pi}{|s\alpha|}\,
{\rm Re}\!\left[
 (\partial_j g_{i,s})g_{j,s}^*
 -\frac{(Dg_{i,s})c_s^*+g_{i,s}(Dc_s)^*}{\alpha}
\right].
$$

The first term is the action-gradient contribution. It gives the drift at this order only if the feedback contribution vanishes, as for $c_s(J)\equiv0$. For one action the correction reverses the sign. Phase-coupled integrations give relative errors of $4.4\times10^{-7}$ and $3.6\times10^{-7}$ after amplitude extrapolation in scalar and two-action examples. The earlier phase estimates for the $3{:}1$, $2{:}1$ and $3{:}2$ Kerr resonances are withdrawn. Flux ranges alone do not supply the gradients or phase response needed to evaluate them.

### Claim

Partial result.

### Materials

See `solution.md`, sections 1–4, with the accompanying scripts, data and reproduction instructions.

### Sources used

The [LISA waveform review](https://arxiv.org/abs/2311.01300v3) and [Isoyama et al.](https://arxiv.org/abs/2111.05288v3) provide context. The circular comparison uses [WaSABI](https://doi.org/10.5281/zenodo.16358046) and parameters from [Burke et al.](https://arxiv.org/abs/2310.08927v2). The flux ranges are from [Levati et al., Eq. (69) and Table 2](https://arxiv.org/html/2609.25392v2).
