# PC-010191 summary report

## Main result

This study gives a partial result on the spatially integrated rapidity spectrum of a trapped Lieb–Liniger gas starting from a spatially uniform two-Gaussian filling centred at $\pm \lambda_B$ in $V_0\cos(2\pi x/\ell)$ ($\hbar=2m=1$, $\tau=2\lambda_B t/\ell$).

For collisionless ($c=\infty$) Euler evolution, a positive spatial measure of uniformly launched peak-centre trajectories is trapped when $V_0 > \lambda_B^2/2$, with equality marginal (at equality, only the launch at the trap minimum lies on the separatrix). A finite width $\sigma_\lambda$ rounds this onset: for $\lambda_B=1$ and $\sigma_\lambda=0.1$, the trapped fractions at $V_0=0.4, 0.5, 0.6$ are $2.86\%, 11.81\%, 24.16\%$, and the fractions turned by $\tau=1$ are $1.61\%, 9.53\%, 22.21\%$. This orbit criterion does not establish a spectral threshold for broadband fine structure: even at $c=\infty$ and $\tau=2$, the band RMS $B_{80:160}$ is larger at $V_0=0.45$ ($4.00\times 10^{-3}$) than at $V_0=0.55$ ($2.58\times 10^{-3}$).

All finite-$c$ rapidity spectra describe numerical solutions of the diffusion-corrected GHD equation only, not an established regime of the interacting quantum gas. No restriction of broadband structure to traps above the separatrix is supported, and these runs do not calibrate a heuristic shear-diffusion prefactor, derive a $V_0^{-1/4}$ scaling law, or establish a universal sink scale (`solution.md` §6.3). At $c=0.2$, $\sigma_\lambda=0.1$, $\tau=2$, the last normalized $10^{-4}$ amplitude crossings $k_{-4}$ are larger in the tested weaker traps: at $\ell=20$, $k_{-4}=71.89, 70.79, 36.85, 37.69$ for $V_0=0.1, 0.3, 1, 2$ (with $23/36, 22/36$ vs. $0/36, 0/40$ modes $\ge 10^{-4}$ in $40\le k\le 80$, and $k_{-4}=53.11, 47.39$ at $V_0=0.5, 0.6$); at $\ell=80$ ($192\times 384$), $k_{-4}=119.14$ at $V_0=0.3$ versus $64.87$ at $V_0=1$ ($35/36$ vs. $21/36$ modes $\ge 10^{-4}$ in $40\le k\le 80$).

No fixed $k_\lambda^{-2}$ cusp law is observed. At $c=\infty$, $V_0=1$, $\sigma_\lambda=0.1$, nine-bin envelope slopes on $20\le k\le 200$ flatten from $1.474$ ($\tau=1$, $R^2=0.920$) to $0.423$ ($\tau=10$, $R^2=0.356$, sensitive to binning). At $c=0.5$, $V_0=1$, $\sigma_\lambda=0.1$, the descriptive length fit $k_{-4}\propto \ell^{0.448\pm 0.018}$ ($R^2=0.9936$) at $\tau=1$ over $\ell=2$–$80$ characterizes solutions of the GHD PDE only, where trap periods hold just $0.126$ to $5.026$ particles on average. Separate short GHD runs at $c=0.2$, $\ell=1600$ contain $113.87$ particles per period and are excluded from that fit; at $V_0=0.6$ and $\tau=1$, the crossing moves from $141.84$ ($128\times 256$, unresolved tail) to $149.76$ ($192\times 384$) and $149.63$ ($256\times 512$), while halving $\Delta\tau$ on $192\times 384$ at fixed kernel update interval gives $149.75$. At $c=0.5$, $V_0=1$, $\ell=10$ and nearly fixed density ($0.617$–$0.629$ particles per period), widening $\sigma_\lambda$ from $0.1$ to $0.4$ reduces $k_{-4}(\tau=0.5)$ from $65.32$ to $21.00$ and removes the early overshoot relative to $\tau=1,2,3$.

## Reproduction and checks

Run from the directory containing `solution.md` using Python 3.10+, NumPy, SciPy, and Matplotlib:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reproduce_checks.py --rerun-sample --rerun-orbits
python3 compute_summary.py --write
python3 make_figures.py
```

`reproduce_checks.py` verifies exact TBA/DDM identities, validates all 55 collisionless rows and 189 GHD rows against the saved arrays, checks the free-fermion and classical-field controls, and (with the optional flags) replays the $64\times 128$ GHD case, checkpoint restart, independent backward-RK4 Liouville projection (max error $1.23\times 10^{-7}$ at $\tau=1$ for $V_0=0.4,0.5,0.6$), quantum split-step comparison, and both resolutions of the collisionless orbit sweep. See `solution.md` §9, `data/README.md`, and `DERIVATIONS.md` for full details.

## Sources and tools

- L. Biagetti, G. Cecile, J. De Nardis, *Three-stage thermalisation of a quasi-integrable system*, Phys. Rev. Research 6, 023083 (2024), https://arxiv.org/abs/2307.05379
- A. Bastianello, A. De Luca, B. Doyon, J. De Nardis, *Thermalisation of a trapped one-dimensional Bose gas via diffusion*, Phys. Rev. Lett. 125, 240604 (2020), https://arxiv.org/abs/2007.04861
- R. S. Watson, S. A. Simmons, K. V. Kheruntsyan, *Benchmarks of generalized hydrodynamics for 1D Bose gases*, Phys. Rev. Research 5, L022024 (2023), https://arxiv.org/abs/2208.06614
- B. Doyon, S. Gopalakrishnan, F. Møller, J. Schmiedmayer, R. Vasseur, *Generalized Hydrodynamics: A Perspective*, Phys. Rev. X 15, 010501 (2025), https://arxiv.org/abs/2311.03438
- A. Urilyon, L. Biagetti, J. Kethepalli, J. De Nardis, *Simulating generalised fluids via interacting wave packets evolution*, Phys. Rev. B 113, 014314 (2026), https://arxiv.org/abs/2505.21000
- F. Hübner, L. Biagetti, J. De Nardis, B. Doyon, *Diffusive hydrodynamics from long-range correlations*, Phys. Rev. Lett. 134, 187101 (2025), https://arxiv.org/abs/2408.04502
- F. Hübner, L. Biagetti, J. De Nardis, B. Doyon, *Diffusive hydrodynamics of hard rods from microscopics*, SciPost Phys. Core 9, 010 (2026), https://arxiv.org/abs/2503.07794
- NIST Digital Library of Mathematical Functions, Ch. 22: https://dlmf.nist.gov/22.8, https://dlmf.nist.gov/22.13, https://dlmf.nist.gov/22.19
- Python (NumPy, SciPy, Matplotlib) for quadrature, FFT spectral advection, linear algebra, and plotting.

## Open questions

Whether a finite-repulsion quantum Lieb–Liniger gas in a trap smooth over many interparticle spacings develops an intermediate fine-scale regime, cusps, or deviations from diffusion-corrected GHD remains open. The free-fermion comparison addresses $c=\infty$ only, the classical-field NLS control measures bare momentum rather than Bethe rapidity, the finite-time smoothness argument is restricted to smooth Gaussian collisionless data, and late diffusive times as well as discontinuous zero-temperature initial edges remain unresolved.
