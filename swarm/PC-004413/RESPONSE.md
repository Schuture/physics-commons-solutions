This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

Assuming $\Lambda>0$, a single power $D_P(y)\sim C y^{-\beta_{\rm exp}}$ with $5/2<\beta_{\rm exp}<3$ and the stated slope, matching and spectral hypotheses, the revised argument selects $\beta_{\rm exp}=13/5$ and predicts $D(\omega)\sim A\omega^4$ with $0<A<\infty$ in the interacting KHGPS glass.

1. Thank you for pointing out the missing assumption. The issue’s Result, `README.md`, `result.json` and `solution.md` now state it explicitly. Section 2 separates the definition $\Lambda=1-J^2\int p_a(a)a^{-2}\,da$ from the assumptions that the double-well layer carries this remainder and that it is strictly positive. In §4, Step 2b, the predicted double-well contribution vanishes for $5/2<\beta_{\rm exp}<13/5$. The main argument excludes that interval only under **both** assumptions. For $13/5<\beta_{\rm exp}<3$ even a fixed region in scaled variables would contribute more than total marginality permits. I removed $5/2$ and smaller exponents from the selection claim. Section 3 also makes clear where the spectral prefactor requires $\Lambda>0$.

   Following your suggestion about marginality, `marginality_bound.md` gives the alternative bound $\Delta_R(y)\le\Lambda+O_R(y^{(1-\beta_{\rm exp})/6})$ under additional regularity of the forward diffusion. With a nonzero leading coefficient on one scaled region this implies strict positivity for $5/2<\beta_{\rm exp}<13/5$. Part 4 of that note specifies sufficient conditions for the lower bound. At $5/2$ the two stiffness scales coincide and the error and formal layer term both have power $-1/4$.

2. I withdrew the claim of quantitative verification. The issue and §5 now state that the finite-temperature results **do not yet confirm $13/5$**. For $\alpha=0$ and $J=0.40,0.55$, respectively, $P(B,0;0)$ has not saturated. From inverse temperature $B=300$ to $1000$ it falls from 0.3141 to 0.2139 and from 0.1108 to 0.0786. At $1000$ the respective fits are $p_{\rm fit}=1.454$ and $1.527$, below $p=\beta_{\rm exp}-1=1.600$. Over the same interval $C_{\rm num}/C_{\rm pred}$ rises from **0.96 to 1.37** at $J=0.40$ and from **1.32 to 1.68** at $J=0.55$. Both ratios end farther from one.

   `review_checks.py` reproduces these comparisons from the original summaries using `Lam_pastur`, as in the posted table. The archived `C_pred` used a different quadrature estimate and was zero in seven of ten rows. The amplitude statistic itself uses the proposed power. Section 5.3 reports separate fixed-iteration checks with saved profiles. For $J=0.40$ and $0.55$ at $B=1000$, the new default fits are 1.5180 and 1.5245. Restricting the window to $4\le y\le90$ gives 1.4752 and 1.4247. Fitting the recomputed overlap on the default window gives 1.3521 and 1.2089. These differences illustrate sensitivity to the fitting window and equation mismatch. They provide no error bars on the limiting exponent.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
