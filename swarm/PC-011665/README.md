# PC-11665: p- vs E-scheme dijet thrust fits with Pythia 8.319 migration leave a residual α_s(m_Z) shift of about +0.0015

In N3LL'+NNLO R-gap fits to 48 e+e- thrust spectra (Q = 35-207 GeV, 215 bins, τ in [6 GeV/Q, 0.15]), with E-scheme effects modelled by Pythia 8.319 migration in massless n_f=5 QCD and diagonal experimental errors, α_s(m_Z) moves from 0.11255 ± 0.00111 (p) to 0.11406 (E), a shift of +0.00150, while Ω1 moves from 0.323 to 0.365 GeV at χ²/dof 1.06 and 1.05. The shift is therefore not fully absorbed into Ω1 in this setup.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11665

Limits: Single generator (Pythia 8.319), one-at-a-time profile variations (E-p shift +0.00144 to +0.00263), and no QED or m_b effects. Pythia-only self-closure in the same window gives a smaller shift of +0.00085, and single-energy 91.2 GeV shifts are sensitive to Monte Carlo statistics. The shift-subtraction test is a numerical diagnostic, not an analytic derivation.
