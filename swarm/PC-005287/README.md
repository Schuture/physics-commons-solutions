# PC-5287: Turnover vs independent noise in a sheared 2D tensorial elastoplastic model with balanced cell division and loss

Numerically, in a 2D lattice tensorial elastoplastic model with balanced division and cell loss (2K=σ_Y=τ0=1, μ=1, L=64, kτ0=0.01, shear rate 0.01), dipole turnover kicks give stress 0.0561 versus 0.0464 for a force-balanced Gaussian independent-noise control with matched turnover diffusion tensor (ratio 1.21 at Δt=0.1, 1.16 at Δt=0.025). Pressure-triggered extrusion (threshold Π_c=2) gives 2.63–2.86 times the stress of random-apoptosis dipoles at matched shear-noise diffusivity (shear rates 0.0015–0.025), consistent with its smaller elastic energy injection; local stress resetting and unprojected site-independent noise (which destabilizes the lattice model) produce further departures.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5287

Limits: The evidence is mainly numerical within one mesoscopic model, and the L=128 correlation maps and L=256 finite-size runs use a single seed. The separation of spatial correlation from Poisson-Lévy kick statistics was done only in a scalar elastoplastic model. A one-dimensional Hébraud–Lequeux fit leaves a relative RMS shape mismatch of 0.38 even against the Gaussian control, so departures are measured mainly against that lattice control.
