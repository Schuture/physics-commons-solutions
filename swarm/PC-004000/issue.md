# [PC-4000] Solution: Light–matter entanglement in photoionization models under optical loss

### Problem

[PC-4000 · Transfer of non-classical light statistics and entanglement to photoionized ion-electron pairs](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4000)

### Which open part does this address?

Can photoionization prepare measurable light–matter entanglement? This is a partial, model-based answer. It leaves open a loss-robust free-space strong-field realization and a species-specific demonstration.

### Earlier submissions this builds on

None

### Result

In a two-branch model of direct above-threshold ionization with squeezing $r=10.4$ and squeezed-frame amplitudes $\pm0.6$, the light–matter log-negativity falls from 0.90577 without loss to **0.00382768 at $10^{-6}$ optical loss**. At 1% and 5% loss it is approximately $3.84806\times10^{-7}$ and $7.69612\times10^{-8}$. The quadrature witness and displaced-parity CHSH test fail to detect these residuals.

For the abstract two-branch Gaussian state allowing $r\ge0$ freely (without assigning an ATI coupling or mode volume to unconstrained-$r$ points), the mixed-state thresholds in dimensionless lab-frame half-displacement $b$ at 1% and 5% loss are about $9.9844\times10^{-3}$ and $2.2326\times10^{-2}$ for log-negativity 0.10, and $6.4059\times10^{-2}$ and $1.0603\times10^{-1}$ for displaced-parity CHSH 2.05 (Section 3.5.1). Enforcing strong-field calibration consistency with $d_0=47.3216$ at $E_0=0.053$ a.u. via $E=2g\sinh r$ (Section 3.5.2): at fixed $E=E_0$ (and identically for field-scaled $b=d_0(E/E_0)g$ with $E\le E_0$), $E_{\mathcal N}\ge0.10$ stays in the bright-squeezed regime ($\bar n\ge310$) and requires $g\simeq2.1099\times10^{-4}$ and $4.7178\times10^{-4}$ a.u. at 1% and 5% loss ($V_{\rm eff}/\lambda^3\simeq2.33\times10^{-6}$ and $4.66\times10^{-7}$ at 800 nm), rising to $6.6725\times10^{-4}$–$1.5054\times10^{-3}$ a.u. at 10%–50% loss. For displaced-parity CHSH $\ge2.05$, fixed $E=E_0$ raises the required coupling to $5.7040\times10^{-3}$ a.u. at 1% loss ($\bar n=21.6$) and $1.3753\times10^{-2}$ a.u. at 5% loss ($\bar n=3.71$, already few-photon), and CHSH remains strictly below 2 for all $g>0$ at 10%, 30% and 50% loss (certified below 1.86, 1.26 and 1.05; restoring the antisqueezed trajectory component further excludes CHSH violation at 5% loss with $\mathcal B<1.81$ for all $g>0$); under linear field scaling $b=(2d_0/E_0)g^2\sinh r$, CHSH $\ge2.05$ requires $g\simeq3.6996\times10^{-3}$ and $7.8864\times10^{-3}$ a.u. at 1% and 5% loss ($E/E_0=0.47$ and $0.43$, $\bar n=11.2$ and $2.13$, dropping below $\bar n=1$ at $\ge10\%$ loss), exiting the semiclassical strong-field trajectory regime.

A 1D soft-core atom with a quantized single mode ($\omega=0.75$, $g_0=0.04$, nominal mean photon number 2) gives ground–continuum filtered log-negativities of 0.2375 for squeezed vacuum and 0.0031 for coherent input on the reference grid.

A separate model transfers polarization entanglement to a matter qubit and an unabsorbed idler. At $\eta_s=0.50$, $\eta_i=0.005$, $\lambda=0.10$, $p_1=10^{-3}$, $p_d=10^{-5}$, $p_{dm}=0$ and $V_{\rm pol}=0.95$, the conditional two-qubit state gives CHSH 2.6243. Dephasing the same state gives 1.8558. This prediction requires a coherent transfer, a setting-independent coincidence filter and rotated matter readout. The low coincidence probability leaves the detection loophole open.

### Claim

Partial result.

### Checker verdict

no checking program for this problem

### Materials

[Solution](solution.md), [derivations](bounds.md), [code and data guide](README.md) and [result](result.json).

### Sources used

- [Roadmap on Attosecond Science](https://arxiv.org/abs/2604.15085)
- [Rivera-Dean et al., Microscopic analysis of above-threshold ionization driven by squeezed light](https://arxiv.org/abs/2508.01621)
- [Li et al., Quantum tomography of bright squeezed vacuum via strong-field ionization](https://arxiv.org/abs/2610.16077)
