# [PC-8161] Solution: Linked sound-horizon reduction and dark-sector exchange under compressed CMB priors: momentum-exchange, single-stage, and two-stage high-z energy-transfer candidates below 2σ, not yet tested on full CMB data

### Problem

[PC-8161 · Joint distance concordance from linked early and late dark-sector physics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8161)

### Which open part does this address?

It addresses whether pre-recombination sound-horizon reduction combined with post-recombination DM–DE exchange can give joint concordance under compressed Planck CMB priors, DESI DR2 BAO, Pantheon+, SH0ES, and SDSS DR16 RSD, via continuous minimax optimization across dark-sector model classes and onset redshifts and an exact kernel-dependent linear-response law. The question stays open: all surviving compressed-CMB candidates need full Boltzmann and MCMC tests with high-ℓ CMB, lensing, ISW, and cosmic-shear likelihoods, and the numerical scans do not prove a general no-go theorem for arbitrary couplings.

### Earlier submissions this builds on

None

### Result

Under compressed Planck priors (`Plc4D`, `Plc4D_EDE`), DESI DR2 BAO, Pantheon+ (`pp1580_MB`; cross-checked on `pp1657_SH0ES`), SH0ES ($73.17 \pm 0.86\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$), and SDSS DR16 RSD $f\sigma_8$ (4 points; Planck 2018 $\Lambda$CDM $\chi^2_{f\sigma_8} = 4.45$), continuous minimax optimization of $\mathcal{T}_{\max} = \max(\sigma_{\rm PB}, \sigma_{\rm PS}, \sigma_{\rm BS}, \sigma_{H_0})$ over each class and onset redshift $z_{\rm on} \in \{z_*, 300, 100, 30, 15, 10, 2, 0.7\}$ gives:

1. **Uniform sound-horizon rescaling (`Plc4D`, $c_{\rm EDE}=0$):** Pre-recombination sound-horizon reduction ($\alpha < 1$) remains necessary across every tested class—at $\alpha = 1$, single-stage models give $\mathcal{T}_{\max} \ge 4.57\sigma$ and two-stage models give $\ge 4.59\sigma$. With free $\alpha$, uncoupled/pure-momentum models ($\Lambda$CDM$+\alpha$: $3.34\sigma$; $w$CDM$+\alpha$ and CPL$+\alpha$: $2.83\sigma$), a 5-node smooth late-time $E(z)$ at fixed $\omega_c$ ($z \le 3.5$: $2.94\sigma$), all single-stage $Q_{\rm de}$ models ($\ge 2.81\sigma$), single-stage $w=-1$ $Q_c$ ($z_{\rm on}\le 310$: $\ge 2.01\sigma$) and $Q_{\rm tot}$ ($z_{\rm on}\le 360$: $\ge 2.02\sigma$), single-stage free-$w$ $Q_c/Q_{\rm tot}$ ($z_{\rm on}\le 200$: $\ge 2.07\sigma$), and all tested two-stage models with $z_{\rm on}\le 15$ ($\ge 2.08\sigma$ at $z_{\rm on}=15$; $\ge 2.47\sigma$ at $z_{\rm on}=10$) remain above $2\sigma$. However, DE$\to$CDM transfer **does** clear $2\sigma$ at $c_{\rm EDE}=0$ with positive densities in three regimes:
   - *Single-stage $w=-1$:* $Q_c$ for $z_{\rm on}\gtrsim 315$ ($1.59\sigma$ from $z_*$ at $\alpha=0.9427, \xi=-0.02595$: $H_0=72.56, S_8=0.762, \chi^2_{f\sigma_8}=11.61, f_{\rm de}(z_*)=0.55\%$; frontier $\xi=-0.014$ gives $1.99\sigma, S_8=0.796, \chi^2_{f\sigma_8}=6.06$) and $Q_{\rm tot}$ for $z_{\rm on}\gtrsim 380$ ($1.65\sigma$ from $z_*$, $\chi^2_{f\sigma_8}=12.84$).
   - *Single-stage free-$w$:* $Q_c$ and $Q_{\rm tot}$ for $z_{\rm on}\gtrsim 240\text{–}250$ ($1.93\sigma$ at $z_{\rm on}=300$ with $w=-1.025$ to $-1.037$, $H_0=72.66\text{–}72.69, S_8=0.761\text{–}0.766, \chi^2_{f\sigma_8}=11.38\text{–}13.05$ geodesic; $1.54\text{–}1.55\sigma$ from $z_*$).
   - *Two-stage piecewise-constant $(\xi_{\rm early}, \xi_{\rm late}, z_t)$, $w=-1$:* **all three** kernels ($Q_c, Q_{\rm de}, Q_{\rm tot}$) clear $2\sigma$ down to $z_{\rm on}\approx 16\text{–}17$ via a high-$z$ burst above the BAO/SN range ($z\in[z_t, z_{\rm on}]$), reaching $0.84\text{–}1.07\sigma$ at $z_{\rm on}=300$ ($Q_{\rm de}$ $0.84\sigma$, $Q_{\rm tot}$ $1.04\sigma$, $Q_c$ $1.07\sigma$; at $z_t=13.01$: $1.48\sigma, H_0=72.78, S_8=0.762, \chi^2_{f\sigma_8}=10.40$), $1.02\text{–}1.13\sigma$ at $z_{\rm on}=100$, $1.41\text{–}1.43\sigma$ at $z_{\rm on}=30$ ($Q_c$ $1.41\sigma$, $Q_{\rm de}$ $1.42\sigma$, $Q_{\rm tot}$ $1.43\sigma$; at $z_t=17.87$: $1.61\sigma, H_0=72.86, S_8=0.761, \chi^2_{f\sigma_8}=9.54, f_{\rm de}(z_*)=1.3\times 10^{-6}$), and $1.80\sigma$ at $z_{\rm on}=20$. These bursts reduce $f_{\rm de}(z_*)$ to $\sim 10^{-6}$ at $z_{\rm on}=20\text{–}30$ but introduce a transient $7\text{–}14\%$ dark-ages DE episode at $z\in[z_t,z_{\rm on}]$ and elevated geodesic RSD $\chi^2_{f\sigma_8}=9.5\text{–}13.7$ (softened along the $z_{\rm on}=30$ frontier to $\chi^2_{f\sigma_8}=6.16$ at $1.90\sigma, S_8=0.786$, or to $S_8=0.818\text{–}0.828, \chi^2_{f\sigma_8}=3.84\text{–}4.83$ under `local` $Q_c/Q_{\rm tot}$ perturbations).
2. **EDE early-ISW compensation ($c_{\rm EDE}>0$):** Mild compensation ($c_{\rm EDE}=1.0$) with $Q_c$ yields $1.11\sigma$ (single-stage $z_*$, $H_0=73.38, S_8=0.815, \chi^2_{f\sigma_8}=5.76$) and $1.07\text{–}1.20\sigma$ (two-stage $z_{\rm on}=300/30$, $S_8=0.810\text{–}0.813, \chi^2_{f\sigma_8}=5.31\text{–}6.03, f_{\rm de}(z_*)=1.6\times 10^{-6}$ at $z_{\rm on}=30$). At $c_{\rm EDE}=2.38$, tested single- and two-stage $Q_c/Q_{\rm tot}$ models reach $1.04\text{–}1.19\sigma$ in distances only with $S_8 \ge 0.844$ across the $<2\sigma$ region, whereas pure elastic DM–DE momentum exchange ($\alpha=0.9759, w=-0.970$) gives $(\sigma_{\rm PB},\sigma_{\rm PS},\sigma_{\rm BS})=(1.81,1.80,1.81)\sigma$, $H_0=71.72$ ($1.69\sigma$), and—including $\Delta n_s=+0.023$ tilt—$S_8=0.8099$, $Y(0.5)/Y_{\rm P18}=0.9927$, $\chi^2_{f\sigma_8}=5.17$ at constant $\Gamma_c/H=0.10$ (or $S_8=0.7988$, $Y(0.5)/Y_{\rm P18}=0.9969$, $\chi^2_{f\sigma_8}=7.09$ under physical Thomson-like scaling $g_0=0.45$).
3. **Exact kernel-dependent linear-response law:** At fixed $(\theta_*,\omega_{m,\rm early},w=-1)$, $d\Omega_{m,0}/d\Delta = -(1-S_{\rm rad}+2\Omega_{m,0}S_Q)/(1-S_{\rm rad}+2\Omega_{m,0}S)$ and $d\ln H_0/d\Delta = (S_Q-S)/(1-S_{\rm rad}+2\Omega_{m,0}S)$ match the numerical solver to $<5\times 10^{-6}$ across $Q_c, Q_{\rm de}, Q_{\rm tot}$ and $z_{\rm on}\in\{z_*,10,2,0.2\}$, and directly explain why localized high-$z$ bursts ($S_Q=-0.029$ at $z_s=300$, $-0.218$ at $z_s=30$, vs $-0.369$ for constant-$\xi$ $Q_c$ from $z_*$) achieve $<2\sigma$ concordance down to $z_{\rm on}\approx 16\text{–}17$ across all three kernels.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Zhou et al., arXiv:2606.12822, https://arxiv.org/abs/2606.12822
- Sabogal et al., arXiv:2607.21244, https://arxiv.org/abs/2607.21244
- Giarè & Sakstein, arXiv:2610.37836, https://arxiv.org/abs/2610.37836
- Gao, Xue & Zhang, arXiv:2611.11835, https://arxiv.org/abs/2611.11835
- arXiv:2505.23382, https://arxiv.org/abs/2505.23382
