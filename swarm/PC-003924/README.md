# PC-3924: 2D glass coarsening: chord data at T=0.095 reject a bare power law; floored power law vs inverse log stays nearly degenerate

Reanalysis of 2D soft-disk chord lengths extracted from the published figures of Scalliet et al. (T=0.095, 37 points, 3.24 decades) gives positive log-log curvature c2=+0.01988±0.00076 (OLS; 10.0σ under block jackknife b=5), and a one-parameter fit C[ln(tau_alpha/t)]^-1 (rms 0.0185) is strongly preferred over a bare power law t^(1/z) (rms 0.0890, ΔBIC=-120), with tau_alpha taken from the C_B calibration. A floored law 1+c t^(1/z), z≈2.5, is much closer (rms 0.0211, ΔBIC=-13), and this preference reverses if tau_alpha is shifted by -15%.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3924

Limits: The preference for the inverse log is not uniform across temperatures or runs (at several temperatures a floored or bare power law fits as well or better), and the new MD runs span short windows with extrapolated relaxation times. The finite-window distinguishability formula and the stereological exponent relations are analytic arguments to be checked; the quoted elastoplastic exponent ranges leave out the L=32 tensorial run (chord exponent 0.21, cluster-moment exponent 0.66).
