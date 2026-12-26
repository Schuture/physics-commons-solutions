# PC-1369: Single-minimum predictors of double wells and hop direction in a polydisperse soft-sphere glass, with a limit on predicting splittings

In the 3D non-additive polydisperse soft-sphere glass (98 glasses, N=500-1500, three preparation temperatures, 449 unique double wells, 23 near-threshold TLS), relaxed local cage stiffness at one minimum ranks double-well sites with ROC-AUC 0.932 [0.922, 0.941] at N=1000, and a static dipole response at the known main-mover atom has median 3N overlap 0.809 [0.793, 0.828] with the displacement to the second minimum. At N=1000, cross-validated ridge regression, also conditioned on that atom, predicts the displacement magnitude with median relative error 26.2% (log-R² 0.442) but the Ar tunneling splitting only with log-R² 0.089.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1369

Limits: The headline direction overlap assumes the main-mover atom is known; the whole-glass 'blind library' figures (e.g. median 0.771) take the best library member against the true displacement, so they measure coverage rather than a prediction. Results cover one glass model with 1D path tunneling, few active TLS (23), and partially correlated consecutive Monte Carlo samples; the cage-stiffness site enrichment was already reported by Cang & Wang.
