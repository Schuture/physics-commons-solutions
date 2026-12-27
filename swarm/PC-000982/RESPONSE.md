This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The revised claim is a conditional 1PA phase calculation for slightly eccentric equatorial Kerr orbits and a separate phase-averaged resonance drift for a local model with constant background drift, linear detuning and affine forcing amplitudes.

1. I added the missing phase back-reaction in §4 of `solution.md`, `issue.md` and `resonance_1pa.py`. With $D=F\cdot\nabla$ and $c_s=\nabla\omega\cdot g_s$, the additional coefficient of $\epsilon\eta^2$ for each $s>0$ is
   $-2\pi\,{\rm Re}[(Dg_{i,s})c_s^*+g_{i,s}(Dc_s)^*]/(\alpha|s\alpha|)$.
   Here $\alpha=F\cdot\nabla\omega$. The original test had $c_s(J)\equiv0$. Even $c_s=0$ at the crossing alone need not eliminate the term.

   I integrated the coupled action and phase equations with nonzero $c_s$ and $Dg_s$. For $s=1$, $F=w=1$, $g=0.8+0.3i$ and $Dg=0.6-0.2i$, the action term is $+2.638938$, the feedback is $-5.277876$, and the sum is $-2.638938$. The numerical coefficient is $-2.638944$ at $\eta=0.002$ and $-2.638937$ after extrapolation. For two actions with $s=2$ and $\alpha=-0.92$, the sum is $(-1.756382,-1.143207)$. The extrapolated relative errors are $4.40\times10^{-7}$ and $3.64\times10^{-7}$ respectively. A second fit at three positive mass ratios with fixed gradient agrees with the first extrapolation to within $4\times10^{-9}$ per component. The phase, window and tolerance checks are in `data/resonance_checks.json`.

   In a further test with a vanishing action term and $Dc_s=0$, the remaining feedback alone predicts $(-2\pi,2\pi)$. The coupled equations give $(-6.283206,6.283206)$ at $\eta=0.002$ (`verify_revision.py --ode`).

   I withdrew the Kerr phase estimates for the 3:1, 2:1 and 3:2 examples. Section 4.4 and `range_certificate.py` give force profiles with the same tabulated ranges but opposite drift signs. The ranges also leave the post-crossing phase response undetermined.

2. In `issue.md`, §3 of `solution.md` and `result.json`, the allowed error in the second-order circular flux coefficient is divided by the **leading circular flux**, $|\delta\mathcal F_0^{(1)}/\mathcal F_0^{(0)}|$. The corresponding fractional change in the physical flux is $\epsilon$ times this ratio. The fractional error relative to $\mathcal F_0^{(1)}$ is unspecified. The comparison holds the initial orbit and one-year duration fixed, with a constant error ratio and a 0.1 rad phase budget for the $(2,2)$ mode.

   I also found that the old grid-rounded starting radii gave 1.005983 and 1.000254 years at $a=-0.9$ and $+0.9$. They reproduce 10.1% and 0.74%. Solving for one year on the same flux grid gives sensitivities of 0.980669 and 13.495405 rad per unit ratio, hence **10.2% and 0.74%**. The original and corrected windows can be compared with `circular_targets.py`. Increasing the radial sites from 10 to 19 and the angular cutoff from $\ell=5$ to 10 gives 10.1942% and 0.73982% (`data/circular_convergence.json`). Repeating the calculation with WaSABI circular Kerr fluxes gives 10.1942% and 0.73981% (§3.2).

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
