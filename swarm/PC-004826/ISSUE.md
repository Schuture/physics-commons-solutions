# [PC-4826] Solution: Numerical scaling fits for driven 3D reconnection at separator, null and QSL layers at moderate Lundquist number

### Problem

[PC-4826 · Diffusion-region dimensions and reconnection rates across 3D magnetic geometries](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4826)

### Which open part does this address?

Addresses how reconnection rate and centroid-subtracted single-layer dimensions $(L, w, d)$ depend on resistivity across an inter-null separator layer, a 3D null spine–fan shear layer, and a guide-field QSL, and how the inter-null separator layer depends on plasma $\beta$, driving speed $u_0$, driving duration $t$, magnetic Prandtl number $\mathrm{Pr}_m$, and null/separator asymmetry $\alpha$, as empirical power-law fits at moderate Lundquist number. Still open: torsional (twisting) driving at a null, relaxed steady-state scalings, ranges of validity up to plasmoid/tearing fragmentation ($S_{\mathrm{crit}}\sim 2\times 10^4$), joint multivariate parameter scans, and higher-resolution null and QSL scans.

### Earlier submissions this builds on

None

### Result

In 34 driven, line-tied 3D compressible resistive–viscous MHD simulations with uniform $\eta=\nu$, $\beta=0.1$, driving speed $u_0=0.05$, and snapshot time $t=2.5$, measuring $(L, w, d)$ from the centroid-subtracted horizontal covariance of the single 6-connected component above $0.5 J_{\max}$: side-wall spine-shearing separator runs form an isolated inter-null current layer ($100\%$ of connected-layer weight in $|z|<z_0=0.7$, constant $L=1.347$ at $48^3$ spanning 26 grid planes, centered at $(0,0,0)$). At $48^3$ ($\eta=0.00125\text{--}0.02$, $n=5$), the separator layer scales as $J_{\max}\propto\eta^{-0.445}$ ($-0.508$ for $\eta\ge 0.0025$), global rate $\Phi_{\max}\propto\eta^{+0.667}$, inter-null axis rate $\Phi_{\mathrm{sep}}\propto\eta^{+0.550}$ ($+0.482$ for $\eta\ge 0.0025$, with $\Phi_{\mathrm{sep}}/\Phi_{\max}=73.6\text{--}100.0\%$), $w\propto\eta^{+0.213}$, and $d\propto\eta^{+0.327}$ (midplane slice $d_{\mathrm{mid}}\propto\eta^{+0.373}$, $d_{\mathrm{FWHM}}\propto\eta^{+0.360}$); from $48^3\to 64^3$ at $\eta=0.005$, $J_{\max}$ shifts $-0.23\%$, $\Phi_{\max}$ $+1.01\%$, $\Phi_{\mathrm{sep}}$ $+0.95\%$, and $d$ $-0.21\%$. At $32^3$ ($\eta=0.0025\text{--}0.02$, $n=4$), the matched geometry fits are $J_{\max}\propto\eta^{-0.445}$, $\Phi_{\max}\propto\eta^{+0.655}$ ($\Phi_{\mathrm{sep}}\propto\eta^{+0.552}$), $w\propto\eta^{+0.236}$, $d\propto\eta^{+0.321}$ for the inter-null separator; $J_{\max}\propto\eta^{-0.536}$, $\Phi_{\max}\propto\eta^{+0.601}$, $w\propto\eta^{+0.272}$, $d\propto\eta^{+0.234}$ for null spine–fan shear (confirmed by a 3-point $48^3$ null scan over $\eta=0.0025\text{--}0.01$: $J_{\max}\propto\eta^{-0.518}$, $\Phi_{\max}\propto\eta^{+0.608}$, $w\propto\eta^{+0.221}$, $d\propto\eta^{+0.225}$); and $J_{\max}\propto\eta^{-0.210}$, $\Phi_{\max}\propto\eta^{+0.604}$, $w\propto\eta^{+0.246}$, $d\propto\eta^{+0.256}$ for the guide-field QSL ($32^3\to 48^3$ at $\eta=0.005$: $w$ $+0.19\%$, $d$ $+1.41\%$, $J_{\max}$ $+4.14\%$, $\Phi_{\max}$ $+8.84\%$). For the $32^3$ separator at $\eta=0.005$, raising $\beta$ from $0.05\to 0.5$ cuts $J_{\max}$ by $-37.0\%$, $\Phi_{\max}$ by $-30.8\%$, and $\Phi_{\mathrm{sep}}$ by $-41.4\%$ while widening $d$ by $+42.9\%$ (with gas back-pressure suppressing $J_{\max,\mathrm{sep}}$ by $-67.8\%$ and $\Phi_{\mathrm{sep}}$ by $-72.4\%$ by $\beta=2.0$); driving speed $u_0\in[0.025,0.10]$ gives $J_{\max}\propto u_0^{+1.014}$, $\Phi_{\max}\propto u_0^{+0.987}$, and $\Phi_{\mathrm{sep}}\propto u_0^{+0.994}$; and raising proper-null asymmetry $\alpha$ from $0.25\to 1.0$ increases $J_{\max}$ by $+117.3\%$ and $\Phi_{\mathrm{sep}}$ by $+109.1\%$ while thinning $d$ by $-26.6\%$.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Effenberger & Craig (2016), Solar Physics, arXiv:1601.02044, https://arxiv.org/abs/1601.02044
- Stevenson & Parnell (2015/2016), JGR: Space Physics, arXiv:1509.07729, https://arxiv.org/abs/1509.07729
- Parnell (2024), Physics of Plasmas, arXiv:2403.04076, https://arxiv.org/abs/2403.04076
- Saddal, Nickeler, Meneses Pacheco & Kraus (2026), ApJ, arXiv:2610.20015, https://arxiv.org/abs/2610.20015
