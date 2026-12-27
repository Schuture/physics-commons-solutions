# PC-004000 revision report

## Main result

The answer remains partial. In the equal-weight two-branch loss test with $r=10.4$ and amplitudes $\pm0.6$ in the squeezed frame, $E_{\mathcal N}$ falls from 0.90576683 to 0.003827675762 at intensity loss $10^{-6}$, with analytic bounds resolving positive residuals of approximately $3.84806\times10^{-7}$ at 1% and $7.69612\times10^{-8}$ at 5% loss that neither joint measurement witness detects.

To maintain strict consistency with the strong-field calibration ($d_0=47.32157648$ at $E_0=0.053$ a.u. under $E=2g\sinh r$), Section 3.5 now separates two calculations:

1. **Abstract two-branch Gaussian state ($r\ge0$ free, Section 3.5.1):** The unconstrained-$r$ mixed-state thresholds are reported solely in terms of dimensionless lab-frame half-displacement $b$, removing the previous ATI coupling and mode-volume interpretation (whose implied fields were $9.5\times$ to $173\times$ weaker than $E_0$ for all CHSH rows and $\ell\ge10\%$ $E_{\mathcal N}$ rows). Working thresholds at 1% and 5% loss are $b=9.9844\times10^{-3}$ and $2.2326\times10^{-2}$ for $E_{\mathcal N}\ge0.10$, and $6.4059\times10^{-2}$ and $1.0603\times10^{-1}$ for displaced-parity CHSH $\ge2.05$.
2. **Field-consistent strong-field calibration checks (Section 3.5.2):** Scaling $b$ linearly by $E/E_0$ at the superseded 1% and 5% CHSH points reduces CHSH below 2 (to 1.9045 and 1.9802). At fixed calibrated drive $E=2g\sinh r=E_0$ (and identically for field-scaled $b=d_0(E/E_0)g$ subject to $E\le E_0$), $E_{\mathcal N}\ge0.10$ stays in the bright-squeezed regime ($\bar n\ge310$) across all losses, requiring $g\simeq2.1099\times10^{-4}$ and $4.7178\times10^{-4}$ a.u. at 1% and 5% loss ($V_{\rm eff}/\lambda^3\simeq2.33\times10^{-6}$ and $4.66\times10^{-7}$) and rising to $6.6725\times10^{-4}$–$1.5054\times10^{-3}$ a.u. at 10%–50% loss. For displaced-parity CHSH $\ge2.05$ at fixed $E=E_0$, required couplings rise to $5.7040\times10^{-3}$ a.u. at 1% loss ($\bar n=21.6$) and $1.3753\times10^{-2}$ a.u. at 5% loss ($\bar n=3.71$, already few-photon), and CHSH remains strictly below 2 for all $g>0$ at 10%, 30% and 50% loss. Under linear field scaling $b=(2d_0/E_0)g^2\sinh r$, CHSH $\ge2.05$ requires $g\simeq3.6996\times10^{-3}$ and $7.8864\times10^{-3}$ a.u. at 1% and 5% loss ($E/E_0=0.47,0.43$; $\bar n=11.2,2.13$; $\gamma\ge2.25$; dropping to $\bar n=0.152$ at 30% loss), leaving the semiclassical strong-field trajectory regime.

The 1D soft-core single-mode model ($E_{gc}=0.2375$ vs $0.0031$) and the conditional polarization-entangled retained-idler model (CHSH 2.6243 vs matched dephased control 1.8558) remain unchanged and reproduced.

## Reproduction and checks

Run sequentially with one BLAS thread using Python, NumPy and SciPy:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 dati_squeezed_loss.py
python3 plot_loss.py
python3 tdse_single_mode.py
python3 tmsv_biphoton_protocol.py
python3 verify_revision.py
```

`verify_revision.py` independently verifies all 40 fixed-separation rows, 60-digit Decimal Gaussian bounds, 863 Round-1 comparison boxes, 3,874 abstract two-branch boxes, 20 fixed-$E_0$ $E_{\mathcal N}$ boxes, 64 field-scaled $E\le E_0$ $E_{\mathcal N}$ boxes, 40 fixed-$E_0$ CHSH boxes (including sharp all-$g$ ceilings $<1.86$, $<1.26$ and $<1.05$ at 10%, 30% and 50% loss), 4,068 field-scaled CHSH boxes, 92 complex-displacement fixed-$E_0$ CHSH boxes (certifying $<1.81$ at 5% and $<1.41$ at 10% loss for all $g>0$), exact unitary complex-displacement $E_{\mathcal N}$ checks across all 7 losses, independent position-grid and lab-Fock cross-checks, the 1D and two-mode datasets, and `result.json` (9,021 boxes total), plus an automatic directed-rounding `mpmath.iv` and IEEE-754 Higham/Weyl roundoff pass certifying all 30 working points, $r=10.4$ ($10^{-6}$ loss), all 7 high-$r$ Gaussian intervals, and all 8,158 Section 3.5 exclusion boxes (6,980 CHSH + 1,178 $E_{\mathcal N}$).

## Sources and tools

* [Roadmap on Attosecond Science](https://arxiv.org/pdf/2604.15085#page=164), Sec. 35, Challenge 3.
* [Rivera-Dean et al., Microscopic analysis of above-threshold ionization driven by squeezed light](https://arxiv.org/html/2508.01621v2), Fig. 6.
* [Li et al., Quantum tomography of bright squeezed vacuum via strong-field ionization](https://arxiv.org/html/2610.16077v1).
* [Rivera-Dean et al., Erasing photons from bright squeezed vacuum light via above-threshold ionization](https://arxiv.org/html/2605.31160v1), Sec. III.4.
* Python 3.10.19, NumPy, SciPy, and the Python standard library (`decimal`, `json`, `math`).

## Open issues

The two-branch model is an abstract Gaussian idealization; even when calibrated consistently to $E_0=0.053$ a.u., realistic multimode, Coulomb, recoil and spin-orbit dynamics, species-specific transfer, a setting-independent coincidence filter and a loophole-free Bell test remain open.
