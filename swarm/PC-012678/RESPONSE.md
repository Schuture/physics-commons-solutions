This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

On the fixed $m^2/H^2=20/9$ saddle, the two EAdS legs have the same limiting regulated action and leading metric, while their rescaled scalar sources remain distinct and the finite cut still requires a prescription.

1. Thank you for catching the finite-cutoff error. I corrected summary item 2, Theorem 2 and §3.2 in `solution.md`, along with `README.md`, the issue notes in `issue.md` and `result.json`. With $H=1$, $|\phi_0|=0.8$ and $Hy_f=6$ held fixed, $-8.996-32.705i$ and $-10.412-41.204i$ are the values of $I_a+I_{\rm ct}$ **at $Hy_h=6$**. The absolute gap falls from 8.61643 there to 0.0213224 at 24 and $7.153\times10^{-6}$ at 48. The decay rate over $[21,24]$ is 0.33333337.

   Integrating to the compactified endpoint gives $-2.34050-38.09314i$ on both rays. Extrapolating the direct Taylor results at heights 18 and 24 gives each limit within $7.2\times10^{-8}$ of that calculation. The limiting scalar sources are $-1.66476-3.75753i$ and $-2.42173+3.32049i$.

   Theorem 2 shows how the constant in $a(a^2V-3)$ cancels and why the finite counterterm is identical on both rays. The first surviving difference is proportional to $e^{-Hy_h/3}$. `two_leg_check.py` and `data_two_legs.json` compare both legs with direct high-precision integration. The opposite actions of reciprocal ABJM solutions refer to different saddles (§4). I also corrected the fixed-height prefactor of the second scalar mode to $|c_r|^{4/3}$ (§3.1).

2. I corrected the discussion in summary item 3, Theorem 3 and §4. [Hertog and Hartle, §V.3 (PDF §V.C), Eq. (5.14)](https://arxiv.org/pdf/1111.6090#page=21) already give the limiting phase $e^{-i\pi\lambda_-/2}$ and its independence from interior dynamics and regularity. Their [mass interval](https://arxiv.org/pdf/1111.6090#page=18) is $2<m^2/H^2<9/4$. The $5/4$ term $\alpha_r^2c_r/8$ qualifies their remark on smaller positive masses. The $9/4$ calculation is outside their range.

   I also corrected the $5/4$ power subtraction. The real horizontal remainder is 4.01089 at $Hy_h=6$ and 4.04683245 at 20, approaching the predicted 4.04683247 (§3.3). The earlier estimate at 6 was sensitive to the height used to extract the asymptotic coefficients. `fg_symbolic_proof.py` checks the expansion. Eliminating the divergent powers by finite differences in `patch_checks.py` gives 4.04683177 independently.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
