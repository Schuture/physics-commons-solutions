# PC-2427: Overlap scaling of streamwise velocity moments: within-profile fits and audits in pipe, channel and boundary-layer data

For q=1 data with y+≥400 and Y≤0.30, fitting a - b(Y^γ - 1)/γ - D/y+ gives γ = 0.08 [0.03, 0.14] (pipe DNS, Re_τ=12055), 0.09 [0.05, 0.12] (channel DNS, Re_τ=10049), 0.02 [-0.06, 0.10] (Superpipe, Re_τ=98190) and 0.04 [-0.09, 0.17] (boundary layer, Re_τ=19680), with 95% intervals adjusted for correlated residuals. This favours a near-logarithmic overlap over Y^{1/4} only within this assumed three-parameter form: adding a linear term, widening the window or pooling Reynolds numbers can change the preference.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2427

Limits: The fits depend on the assumed inner correction: with an added linear term the exponent ranges from +0.50 (pipe DNS) to -0.69 (one Superpipe case), and several uncorrected or pooled out-of-sample tests prefer the 1/4 law. An unexplained offset of about 0.44 between Superpipe and pipe DNS remains. The fitted exponent does not fall strictly monotonically with Re_τ across the Superpipe cases, despite wording in the analysis that suggests it does.
