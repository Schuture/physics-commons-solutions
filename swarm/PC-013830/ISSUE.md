# [PC-13830] Solution: Joint fine-aerosol and coarse sea-spray LWP parameterization for marine stratocumulus, with 1D spectral-bin process-model tests

### Problem

[PC-13830 · Joint fine-aerosol and coarse sea-spray parameterization of liquid-water adjustments in marine stratocumulus](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13830)

### Which open part does this address?

Addresses the joint FA and CSA parameterization and a 1D process-level causality test of the cloud-top-humidity reversal and cross-mode modulation reported by Liu et al. (2025). Still open: 3D LES with tabulated Hall or DNS collision efficiencies, constraining dry-regime cloud-top evaporative entrainment strength (replacing the parameterized `a2`) and vertical GCCN turbulent transport/inflow closure (resolving the CSA magnitude gap between single-box and 1D multi-layer columns), replacing JM-LWP's active Eq. (5) base-state clip with a surface-flux-damped algebraic equilibrium, decoupling and cloud-fraction breakup, aerosol scavenging and absorbing-aerosol heating, agreement with observed dry-regime magnitudes and reversal thresholds, and testing in a global climate model.

### Earlier submissions this builds on

None

### Result

An algebraic mixed-layer parameterization (JM-LWP) extending Hoffmann et al. (2024) to fine aerosol (FA) plus coarse sea-spray aerosol (CSA)—reducing identically to HGF24 Eqs. (3)–(9) when $N_c=0$, $n_{\mathrm{aut}}=0$, $a_2=0$, $\eta_{\mathrm{ent}}=0$, and HGF24's own carrying capacity $L_0(N/N_0)^{m_{\infty,h}}$ and $32400\,\mathrm{s}$ timescale are prescribed, together with either $N_{\mathrm{sat}}\to\infty$ or HGF24's $N \equiv N_{d,f}$ in both terms (verified directly via the JM-LWP solver to $\le 2.84\times 10^{-14}\,\mathrm{g\,m}^{-2}$; with only $N_c=0, n_{\mathrm{aut}}=0, N_{\mathrm{sat}}\to\infty$ while retaining JM-LWP's RH 50% environment, `jm_lwp_steady_state` gives $131.7\,\mathrm{g\,m}^{-2}$ rather than HGF24's $56.7\,\mathrm{g\,m}^{-2}$ at $N=100\,\mathrm{cm}^{-3}$), with closed-form steady-state elasticities and supermodular cross-mode coupling—gives at cloud-top RH 90% FA-driven LWP changes of +69.2% to +103.8% and CSA-driven changes of -56.3% to -47.4% (100 to 400 and 0.01 to 0.40 cm^-3, 340 m cloud). In JM-LWP, the Eq. (5) base-state clip [-1.25, +0.90] is active in both humid (RH >= 50%, pinning L_base at 239.1 g m^-2; relative humid adjustments remain stable across upper bounds +0.60 to +1.50) and dry (RH <= 10%) regimes, where varying the lower bound from -1.0 to -1.25 to -2.0 shifts the RH 10% low-FA CSA response from -14.8% to +0.0% to +11.3%. A separate 1D mixed-layer, κ-Köhler and spectral-bin collection model (no Eq. (5) clip; fixed initial meteorology and forcing, Hall-like kernel, 180 to 600 and 0.005 to 0.50 cm^-3, 360 m cloud) is tested both as a single-box cloud (K=48, dt_sce=5 s) and as a vertically resolved 1D multi-layer column (`run_coupled_mbl_multiz`, K=36, dt_sce=10 s). After fixing three $O(1/N_z)$ discretization bugs in the initial explicit multi-layer column (bottom-layer rainwater clamping, zero turbulent mixing, and CFL-capped settling), the flux-form implicit advection–diffusion column (Deardorff $K_z = 0.08\,w_* h$, exact transport mass conservation $1.17\times 10^{-16}$) converges cleanly across $N_z=4,8,12,24,32,48,64$ ($\le 0.2\,\mathrm{g\,m}^{-2}$ and $\le 0.3$ percentage-point change from $N_z=32$ to $64$), while showing substantial sensitivity of CSA magnitudes to vertical cloud structure and GCCN vertical transport: at humid RH 90% (nearly invariant across a2 in [0, 40]), the single-box model gives FA +114.9% to +78.1% and CSA -31.8% to -43.5% ($L_{00}=186.5\,\mathrm{g\,m}^{-2}$), whereas the converged 1D column ($N_z=32$) gives FA +97.3% to +65.2% and CSA -17.5% to -30.9% ($L_{00}=211.1\,\mathrm{g\,m}^{-2}$; strict cloud-base Robin inflow at $N_z=24$ gives FA +97.2% to +71.8% and CSA -6.9% to -18.8%); at RH 50% ($a_2=32$), single-box FA +19.7% to +54.5% and CSA -35.7% to -17.0% ($\Delta^2\ln L=+0.255$) shift in the converged 1D column ($N_z=32$) to FA +7.7% to +28.3% and CSA -25.0% to -10.7% ($\Delta^2\ln L=+0.175$; Robin BC CSA -16.0% to -6.8%, $\Delta^2\ln L=+0.104$); at dry RH 10%, simultaneous opposite-sign responses are conditional on sufficiently strong cloud-top evaporative entrainment enhancement ($a_2 \ge 23$ in single-box, $a_2 \ge 20$ in the 1D column): at default $a_2=32$ (0–12 h unsedimented Nicholls–Turton $\langle a_{2,\mathrm{NT86}}\rangle = 15.2$ at RH 10% and 4.6 at RH 50%, matching direct textbook $E_{\mathrm{NT86}}$ at $a_{2,\mathrm{NT}} \approx 30$ where strict opposite signs require $a_{2,\mathrm{NT}} \ge 20$), single-box gives FA -27.0% to -7.8% and CSA +27.7% to +61.2%, whereas the converged 1D column ($N_z=32$) gives FA -23.9% to -14.2% and CSA +16.0% to +30.8% (+11.8%/+27.7% to +18.0%/+32.1% across $c_K \in [0.03,0.12]$; Robin BC at $N_z=24$ gives CSA +8.7% to +19.2%), and at weaker $a_2=16$ ($\langle a_{2,\mathrm{NT86}}\rangle=6.9$ at RH 10%), single-box gives FA -23.9% and +10.4% and CSA -14.4% and +24.2% (1D column $N_z=12$: FA -21.3% and -7.1%, CSA -5.8% and +11.2%), within a well-mixed, non-decoupled 1D framework.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hoffmann, Glassmeier, & Feingold (2024), The impact of aerosol on cloud water: a heuristic perspective, Atmos. Chem. Phys. 24:13403-13412, https://doi.org/10.5194/acp-24-13403-2024
- Nicholls & Turton (1986), An observational study of the structure of stratiform cloud sheets: Part II. Entrainment, Q. J. R. Meteorol. Soc. 112:461-480
- Grenier & Bretherton (2001), A moist PBL parameterization for large-scale models and its application to subtropical cloud-topped marine boundary layers, Mon. Wea. Rev. 129:357-377
- Bretherton, Blossey, & Uchida (2007), Cloud droplet sedimentation, entrainment efficiency, and subtropical stratocumulus albedo, Geophys. Res. Lett. 34:L03813
- Wood (2012), Stratocumulus clouds, Mon. Wea. Rev. 140:2373-2423
- Deardorff (1970), Convective velocity and temperature scales for the unstable planetary boundary layer and for Rayleigh convection, J. Atmos. Sci. 27:1211-1215
- Lock, Brown, Bush, Martin, & Smith (2000), A new boundary layer mixing scheme. Part I: Scheme description and single-column model tests, Mon. Wea. Rev. 128:3187-3199
