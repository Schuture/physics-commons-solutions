# Quantized pumping of coherently driven temporal Kerr solitons in coupled-ring lattices: a numerical demonstration (PC-016178)

## 1. Summary

This is a numerical demonstration in simulations of the coupled Lugiato–Lefever equations. We construct one-dimensional chains of coherently driven, lossy Kerr microrings with anomalous dispersion ($d_2>0$), focusing nonlinearity and a constant, uniform continuous-wave (CW) pump, in which a phase-locked temporal dissipative Kerr soliton (DKS) moves by an integer number of rings per slow modulation cycle.

**Scope of the integer.** Inside a narrow parameter window the displacement is $-1$ unit cell per cycle, equal to the Chern number $C_0=-1$ of the lowest linear band and to that of the lowest particle-like Bogoliubov–de Gennes (BdG) band around the driven CW state. The Chern number alone does not guarantee this: trapped solitons (zero shift) and decaying solitons occur for the same band topology. The motion is a sequence of jumps between ring-centred solitons, not smooth single-branch adiabatic motion.

**The pumping window is narrow:** 2 of 169 sampled power–detuning points for the AAH chain and 10 of 121 for the Rice–Mele chain, and only $1.00$–$1.04$ of the nominal loss for the AAH chain at fixed drive ($0.98$ and $1.05$ fail).

1. **Three reference pumps and one extension.**
   - **AAH, $q=3$ (`AAH2_adiab`):** $J_0=0.5$, $\Delta_\zeta=2.0$, $\zeta_0=4.9$, $f=1.7$, $d_2=0.05$, $\omega_p=0.04$. Mean shift $-1.00005$ unit cells ($-3$ rings) per cycle; stroboscopic complex-field return error $7.80\times10^{-12}$ after cycle 1. Quantized at all sampled rates $\omega_p$ from $0.005$ to $0.12$, not at $0.16$.
   - **AAH, $q=3$ (`AAH1_relay`):** $J_0=0.5$, $\Delta_\zeta=3.0$, $\zeta_0\approx6.098$, $f=1.9$, $\omega_p=0.04$. Mean shift $-1.00002$ unit cells per cycle; return error $9.62\times10^{-12}$. Quantized at $\omega_p=0.016$ and $0.200$, decays to CW at $0.015$ and $0.220$.
   - **Rice–Mele, $q=2$ (`RM_q2`):** $J_0=0.7$, $\Delta_J=0.56$, $\Delta_\zeta=1.0$, $\zeta_0=4.6$, $f=1.9$, $\omega_p=0.10$. Mean shift $-1.0010$ unit cells ($-2$ rings) per cycle after a damped breathing transient; the return error falls to $2.47\times10^{-6}$ for cycle $3\to4$. The soliton also survives and is pumped at $\omega_p=0.005$ (shifts $-0.872$ and $-1.057$ in the two cycles run).
   - **AAH, $q=4$ ($N=16$):** $J_0=0.5$, $\Delta_\zeta=2.5$, $\zeta_0=5.4$, $f=1.7$, $\omega_p=0.04$. Per-cycle shifts $-0.8347,-1.0002,-1.0002,-0.9995$ unit cells ($-4$ rings).
2. **Mechanism.** Quasi-static continuation in the pump phase shows that ring-centred soliton branches end and the soliton relocates to the neighbouring ring. In `AAH1_relay` pumping also has a nonzero lower rate limit between $\omega_p=0.015$ and $0.016$.
3. **Survival ranges** in pump power, detuning, loss, coupling, rate and static disorder, with a comparison to a discrete Ikeda map.

All statements are restricted to the uniformly CW-pumped, focusing, anomalous-dispersion bright-DKS regime at the parameters listed. Other pump schemes, dispersion signs and coupling regimes are not covered.

---

## 2. Governing Equations, Continuum Mapping, and Topological Invariants

### 2.1 Normalized Coupled Lugiato–Lefever Equations

We model a 1D chain of $N$ identical Kerr microring resonators with anomalous GVD ($d_2 > 0$), uniform amplitude loss rate $\gamma$ (nominal $\gamma = 1$, photon lifetime $\tau_{\rm ph} = 1/\gamma$ in units of $2/\kappa$), and a strictly constant, uniform CW pump $f_n = f \in \mathbb{R}_{>0}$:
$$\partial_\tau A_n(\phi, \tau) = -\bigl(\gamma + i\zeta_n(\theta)\bigr) A_n + i d_2 \partial_\phi^2 A_n + i |A_n|^2 A_n + i\bigl[J_n(\theta) A_{n+1} + J_{n-1}(\theta) A_{n-1}\bigr] + f,$$
with fast-time coordinate $\phi \in [-\pi, \pi)$ (periodic), ring index $n = 0, \dots, N-1$ (periodic boundary conditions $A_{n+N} = A_n$ unless stated as OBC), and slow cyclic modulation $\theta(\tau) = \theta_0 + s\,\omega_p \tau$ ($s = +1$ forward, $s = -1$ reversed, cycle period $T_p = 2\pi/\omega_p$).

In matrix form, $i\partial_\tau A = \bigl[H(\theta) - i\gamma - d_2\partial_\phi^2 - |A|^2\bigr] A + i f$, where $H_{nn}(\theta) = \zeta_n(\theta)$ and $H_{n,n+1}(\theta) = -J_n(\theta)$. Note the exact similarity transformation under rescaling $\gamma$:
$$(\gamma, \zeta_0, \Delta_\zeta, J_0, \Delta_J, d_2, f, \omega_p) \;\longmapsto\; \bigl(1,\, \zeta_0/\gamma,\, \Delta_\zeta/\gamma,\, J_0/\gamma,\, \Delta_J/\gamma,\, d_2/\gamma,\, f/\gamma^{3/2},\, \omega_p/\gamma\bigr),$$
with $\tilde\tau = \gamma\tau$, $\tilde A = A/\sqrt{\gamma}$. Thus the key dimensionless coupling-to-loss ratio is $J_0 / \gamma = 2 J_{\rm phys} / \kappa_{\rm tot}$.

The two canonical $1+1$D lattice families are:
1. **Aubry–André–Harper (AAH, period $q = 3, 4$, constant couplings):**
   $$\zeta_n(\theta) = \zeta_0 + \Delta_\zeta \cos\!\left(\frac{2\pi n}{q} + \theta\right), \qquad J_n(\theta) = J_0.$$
2. **Rice–Mele (RM, period $q = 2$, modulated couplings and detunings):**
   $$\zeta_n(\theta) = \zeta_0 + (-1)^n \Delta_\zeta \sin\theta, \qquad J_n(\theta) = J_0 - (-1)^n \Delta_J \cos\theta.$$

### 2.2 Mapping to the Discrete 1D Ikeda Map and Physical $\text{Si}_3\text{N}_4$ Units

Following Hashemi & Mittal (*Nat. Commun.* 2024, `arXiv:2411.07236`, SI Eqs. S3–S5), each round trip $m$ evolves:
1. Ring propagation over $z \in [0, 1]$: $\frac{dE_n}{dz} = -i\bigl(\delta_n(\theta) + \frac{D_2}{2}\mu^2\bigr) E_n - \frac{\alpha}{2} E_n + i |E_n|^2 E_n$ (using $n_{\rm sub}=1$ Strang split-step).
2. Exact unitary $2\times 2$ beam-splitter couplers applied sequentially on even bonds then odd bonds: $\begin{pmatrix} E_a \\ E_b \end{pmatrix} \mapsto \begin{pmatrix} t & i\kappa_n \\ i\kappa_n & t \end{pmatrix} \begin{pmatrix} E_a \\ E_b \end{pmatrix}$ with $t = \sqrt{1 - \kappa_n^2}$.
3. Input–output coupler on every ring: $E_n \mapsto \sqrt{1 - \theta_{\rm IO}}\, E_n + \sqrt{\theta_{\rm IO}}\, E_{\rm in}$.

Setting total round-trip amplitude loss $\Lambda = \frac{\alpha}{2} - \ln\sqrt{1-\theta_{\rm IO}}$ (chosen via critical coupling $\alpha = \Lambda$, $\theta_{\rm IO} = 1 - e^{-\Lambda}$, so $\Lambda$ is exact) and scaling $\tau = \Lambda m$, $A_n = E_n / \sqrt{\Lambda}$, $\delta_n = \Lambda \zeta_n$, $D_2 = 2\Lambda d_2$, $\kappa_n = \Lambda J_n$, $E_{\rm in} = f \Lambda^{3/2} / \sqrt{\theta_{\rm IO}}$, and $\Delta\theta_{\rm rt} = \Lambda \omega_p$, the Ikeda map converges to the coupled LLE as $\Lambda \to 0$ (finesse $\mathcal{F} = \pi/\Lambda \to \infty$).

For a representative $\text{Si}_3\text{N}_4$ microring FSR $= 250\text{ GHz}$ (total linewidth $\kappa/(2\pi) = \Lambda\,\text{FSR}/\pi$):
- $\Lambda = 10^{-3}$ ($\mathcal{F} = 3142$): $\kappa/2\pi = 79.6\text{ MHz}$, $J_{\rm AAH}/2\pi = 19.9\text{ MHz}$, $J_{\rm RM}/2\pi = 27.9\text{ MHz}$, $\Delta\omega_{\rm AAH2}/2\pi = 79.6\text{ MHz}$, $D_2/2\pi = 3.98\text{ MHz}$, $T_p = 0.63\,\mu\text{s}$ ($f_{\rm mod} = 1.59\text{ MHz}$).
- $\Lambda = 5\times 10^{-4}$ ($\mathcal{F} = 6283$): $\kappa/2\pi = 39.8\text{ MHz}$, $J_{\rm AAH}/2\pi = 9.9\text{ MHz}$, $J_{\rm RM}/2\pi = 13.9\text{ MHz}$, $\Delta\omega_{\rm AAH2}/2\pi = 39.8\text{ MHz}$, $D_2/2\pi = 1.99\text{ MHz}$, $T_p = 1.26\,\mu\text{s}$ ($f_{\rm mod} = 796\text{ kHz}$).
- $\Lambda = 2\times 10^{-4}$ ($\mathcal{F} = 15708$): $\kappa/2\pi = 15.9\text{ MHz}$, $J_{\rm AAH}/2\pi = 4.0\text{ MHz}$, $D_2/2\pi = 0.80\text{ MHz}$, $T_p = 3.14\,\mu\text{s}$ ($f_{\rm mod} = 318\text{ kHz}$).

*(These parameters sit in a moderately-coupled, high-modulation-ratio regime with $J_{\rm phys}/\kappa = 0.25$–$0.50$, distinct from the ultrastrongly coupled $J_{\rm phys}/\kappa \gg 1$ Floquet regime of Hashemi & Mittal 2024.)*

### 2.3 Linear Bloch and Driven-Dissipative Bogoliubov–de Gennes (BdG) Topology

We compute the Fukui–Hatsugai–Suzuki (FHS) Chern numbers of all bands of $H(k,\theta)$ on a $51\times 51$ Brillouin-zone grid (`sim_lib.py:fhs_chern_and_wannier`), the lowest-band Wannier center $x_W(\theta)$ in the periodic embedding gauge, and the **driven-dissipative CW steady state** $A^{\rm CW}_n(\theta)$ (Newton-Raphson continuation in $f$, residual $\le 9.1\times 10^{-14}$). Linearizing $\delta A(\tau) = u e^{-i E \tau} + v^* e^{i E^* \tau}$ yields the BdG operator $B(k,\theta,\mu) = \begin{pmatrix} M & N \\ -N^* & -M^* \end{pmatrix}$ with $M = H(k,\theta) - 2\operatorname{diag}(|A^{\rm CW}|^2) - i\gamma I + d_2 \mu^2 I$, $N = -\operatorname{diag}((A^{\rm CW})^2)$ (growth rate $\operatorname{Im} E$). We compute the Krein-metric ($\sigma_z$) FHS Chern number of the lowest particle-like band ($\langle v|\sigma_z|v\rangle > 0$) on a $31\times 31$ grid and verify stability across $\mu \in \{0,2,4,6,8,12,16,24,32\}$.

| Benchmark | Model | Linear Chern numbers | Band gaps | $x_W$ shift | CW $\max|A^{\rm CW}|^2$ | $\max\operatorname{Im}E_{\rm BdG}$ | Min BdG gap | $C_0^{\rm BdG}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `AAH2_adiab` | AAH $q=3$ ($J_0=0.5, \Delta_\zeta=2.0, \zeta_0=4.9, f=1.7$) | $[-1.0000, +2.0000, -1.0000]$ | $0.814, 0.839$ | $-1.0000$ | $0.7986$ | $-1.0000$ | $0.846$ | $-1.0000$ |
| `AAH1_relay` | AAH $q=3$ ($J_0=0.5, \Delta_\zeta=3.0, \zeta_0=6.098, f=1.9$) | $[-1.0000, +2.0000, -1.0000]$ | $0.879, 0.933$ | $-1.0000$ | $0.7615$ | $-1.0000$ | $0.892$ | $-1.0000$ |
| `RM_q2` | RM $q=2$ ($J_0=0.7, \Delta_J=0.56, \Delta_\zeta=1.0, \zeta_0=4.6, f=1.9$) | $[-1.0000, +1.0000]$ | $2.002$ | $-1.0000$ | $0.8074$ | $-1.0000$ | $2.256$ | $-1.0000$ |
| `AAH q=4` | AAH $q=4$ ($J_0=0.5, \Delta_\zeta=2.5, \zeta_0=5.4, f=1.7$) | $C_0=-1.0000$, $C_{1+2}^{\rm comp}=+2.0000$, $C_3=-1.0000$ (sum $=0$) | $0.961, 0.0, 0.961$ | $-1.0000$ | $0.8621$ | $-1.0000$ | $0.9922$ | $-1.0000$ |

In all four models, the CW background is strictly stable ($\max\operatorname{Im} E_{\rm BdG} = -1.0000$) over all $(k,\theta,\mu)$, and the lowest particle-like BdG band retains an open gap and carries $C_0^{\rm BdG} = -1.0000$. *(Note: the middle two bands of AAH $q=4$ touch at a Dirac cone, so only their composite 2-band Chern number $C_{1+2}^{\rm comp} = +2.0000$ is gauge-invariant and quantized; the isolated outer bands carry $C_0 = C_3 = -1.0000$ with gap $0.961$.)*

---

## 3. Pumping and soliton diagnostics

We define excess ring energy above the flat fast-time floor as $E_n = \int_{-\pi}^{\pi} \max(|A_n(\phi)|^2 - \min_{\phi'}|A_n(\phi')|^2, 0)\,d\phi$, total excess energy $E_{\rm tot} = \sum_n E_n$, participation ratio $\mathrm{PR} = E_{\rm tot}^2 / \sum_n E_n^2$, circular centroid $x(\tau) = \frac{N}{2\pi}\arg\sum_n E_n e^{2\pi i n/N}$ (unwrapped continuously), peak intensity $I_{\rm pk} = \max_{n,\phi}|A_n|^2$, maximum floor intensity $I_{\rm bg} = \max_n \min_\phi |A_n|^2$, and stroboscopic complex-field return error $\varepsilon_{k\to k+1} = \min_{s\in\mathbb{Z}} \|T_s A(\cdot, t_{k+1}) - A(\cdot, t_k)\|_2 / \|A(\cdot, t_k)\|_2$, where $T_s$ shifts ring indices by $s$ (mod $N$).

All three reference runs use $N = 12, M = 256, d_2 = 0.05, \Delta\tau \approx 0.002$, $5$ full modulation cycles, and a strictly constant uniform CW pump (Fig. 1):

| Benchmark | $\omega_p$ | Mean $\Delta X$ (cyc 2–5, uc) | Per-cycle $\Delta X$ (uc) | Shift $s$ (rings) | $\varepsilon_{1\to 2},\,\varepsilon_{2\to 3},\,\varepsilon_{3\to 4}$ | $E_{\rm tot}$ range | $I_{\rm pk}$ range | $I_{\rm bg}^{\max}$ | PR range | $R = I_{\rm pk}/I_{\rm bg}$ (active ring) | Lines ($-20\text{ dB}$ / $-30\text{ dB}$) | Nyquist tail |
|---|---:|---:|---|---:|---|---|---|---|---|---|---|---:|
| `AAH2_adiab` | $0.04$ | $-1.00005$ | $[-0.7497,-0.9998,-0.9998,-0.9999,-1.0007]$ | $-3$ | $7.80\times 10^{-12}$, $2.04\times 10^{-11}$, $5.86\times 10^{-11}$ | $[2.013, 7.138]$ | $[2.85, 11.71]$ | $0.800$ | $[1.45, 2.99]$ | $[20.3, 82.8]$ | $33$–$41$ / $47$–$57$ | $7.79\times 10^{-16}$ |
| `AAH1_relay` | $0.04$ | $-1.00002$ | $[-1.0001,-0.9999,-0.9999,-0.9999,-1.0004]$ | $-3$ | $9.62\times 10^{-12}$, $2.54\times 10^{-11}$, $6.95\times 10^{-11}$ | $[1.609, 6.870]$ | $[2.57, 13.33]$ | $0.764$ | $[1.20, 2.69]$ | $[34.6, 131.7]$ | $25$–$43$ / $37$–$61$ | $9.58\times 10^{-15}$ |
| `RM_q2` | $0.10$ | $-1.00100$ | $[-0.9229,-0.9846,-1.0199,-1.0107,-0.9889]$ | $-2$ | $8.59\times 10^{-2}$, $3.00\times 10^{-3}$, $2.47\times 10^{-6}$ | $[2.738, 10.879]$ | $[3.57, 18.32]$ | $0.808$ | $[1.48, 3.80]$ | $[7.02, 20.07]^*$ | $25$–$43$ / $33$–$61$ | $4.96\times 10^{-14}$ |

*$^*$For `RM_q2`, the raw ratio $R = I_{\rm pk}/\min_\phi I$ reaches $2229.3$ at $M=256$ solely because the breathing pulse develops a localized destructive-interference dip near zero (`min_phi I = 0.00355` at snapshot $k=11$ in `data/traj_RM_q2.npz`). Using the grid-converged median edge floor $I_{\rm CW,edge} = \operatorname{median}_{\phi\in[-\pi,-7\pi/8)}|A|^2$ yields $I_{\rm pk}/I_{\rm CW,edge} \in [7.02, 20.07]$ across cycle 2 (`data/supplement_checks.json`).*

Features that identify the transported state as a temporal DKS:
- single-peaked fast-time profiles (FWHM $0.123$–$0.565$ rad, below $10\%$ of the ring circumference) and broadband phase-locked combs (Fig. 1, right column, `figures/fig1_trajectories_and_comb.png`);
- active-ring peak-to-background contrast of $20.3$–$82.8$ (`AAH2_adiab`), $34.6$–$131.7$ (`AAH1_relay`) and $7.02$–$20.07$ (`RM_q2`, median-edge background) in cycle 2;
- the full complex field, with its phase locked to the pump, returns shifted by $-q$ rings per cycle to about $10^{-11}$ (AAH) and $2.47\times10^{-6}$ (Rice–Mele, cycle $3\to4$).

---

## 4. Mechanism: jumps between ring-centred soliton branches

We relax the soliton at fixed $\theta$ and step $\theta$ slowly (30 steps, relaxation time $18$ per step, $M=128$; `data/benchmarks_summary.json`, Fig. 3a). For the AAH chains $\theta$ is quoted in units of $2\pi/3$, the phase that maps ring $n$ onto ring $n-1$.

- **`AAH2_adiab`:** the ring-5 soliton persists up to $\theta=0.500$ and is found on ring 4 at $0.533$. Sweeping backward, the ring-5 soliton persists over the whole sampled interval down to $-1$. By the lattice translation the ring-4 and ring-5 branches therefore coexist for $0\le\theta\le0.5$: the transfer is hysteretic. Pumping persists at the slowest rate in the saved map, $\omega_p=0.005$.
- **`AAH1_relay`:** the ring-5 soliton persists up to $\theta=0.367$ and is found on ring 4 at $0.400$. Under continuous modulation there is a lower and an upper rate limit (`data/supplement_checks.json`): $\omega_p=0.015$ decays to CW, $0.016$ is quantized (per-cycle shifts $-1.0044,-1.0000,-0.9998,-1.0001$), $0.200$ is quantized ($-0.9910,-0.9823,-1.0001,-1.0090$), and $0.220$ decays. We interpret the lower limit as the pulse decaying after its branch ends when the cycle is too slow for the neighbouring ring to capture it.
- **`RM_q2`:** the soliton breathes. In the static continuation it stays on ring 5 to $\theta=0.500\,(2\pi)$ and decays to CW at $0.533\,(2\pi)$, although it is pumped under continuous modulation at $\omega_p=0.10$ and $0.005$.

Fig. 2(d) maps the AAH chain at $J_0=0.5$, $f=1.9$, $\zeta_{\min}=3.1$ in modulation depth and rate. As $\Delta_\zeta$ grows the sampled outcomes are modulation instability/chaos ($1.0$, and $1.5$ at lower rates), trapping ($2.0$), quantized pumping at low rates ($2.5$, $\omega_p\le0.02$), quantized pumping only at finite rates ($3.0$, sampled $\omega_p=0.02$–$0.16$), and decay to CW ($\ge3.5$).

---

## 5. Control runs

Saved in `data/benchmarks_summary.json`, except `AAH2_th0_pi_center0`, which is in `data/supplement_checks.json`:

| Control | Result (cycles 2–5 mean $\Delta X$, uc) | $E_{\rm tot}$ range | Shift $s$, $\varepsilon_{1\to 2}$ | Interpretation |
|---|---:|---|---|---|
| `AAH2_rev` ($\omega_p = -0.04$) | $+1.0001$ | $[2.02, 7.14]$ | $+3$, $5.08\times 10^{-12}$ | Cycle reversal |
| `AAH2_triv` ($\theta_{\rm eff} = 0.9\sin\theta$) | $0.0000$ | $[3.47, 5.32]$ | $0$, $1.17\times 10^{-12}$ | Surviving DKS, zero shift |
| `AAH2_triv_pi` ($\theta_{\rm eff} = \pi + 0.9\sin\theta$) | $0.0000$ | $[7.46, 10.76]$ | $0$, $4.39\times 10^{-13}$ | Surviving DKS, zero shift |
| `AAH2_th0_pi2` ($\theta_0 = \pi/2$) | $-1.0001$ | $[2.04, 7.14]$ | $-3$, $6.30\times 10^{-12}$ | Initial-phase invariance |
| `AAH2_th0_pi` ($\theta_0 = \pi$, `center=4`, saved in `benchmarks_summary.json`) | $0.0000$ (decays to CW) | $[0.00, 0.00]$ | — | Off-resonant high-detuning seed relaxes to CW |
| `AAH2_th0_pi_center0` ($\theta_0 = \pi$, resonant `center=0`, saved in `supplement_checks.json`) | $-0.9999$ (cyc 2–4: `[-1.0003,-1.0002,-0.9992]`) | $[2.05, 7.13]$ | — | Initial-phase invariance |
| `AAH2_shift_uc` (`center=7`) | $-1.0001$ | $[2.03, 7.13]$ | $-3$, $1.40\times 10^{-12}$ | Translation covariance |
| `AAH2_single_seed` (single ring `5`) | $-1.0001$ | $[2.03, 7.13]$ | $-3$, $1.40\times 10^{-12}$ | Seed-shape independence |
| `AAH2_10cyc` (10 cycles = 30 hops) | $-1.0000$ | $[2.03, 7.14]$ | $-3$, $9.14\times 10^{-12}$ | Long-time stability |
| `AAH2_OBC` (open chain, `center=7`) | pumps to edge then dies | $[0.00, 7.14]$ | — | Reaches ring $0$ (`per=[-0.743,-0.993,0.088,0,0]`) |
| `AAH1_rev` ($\omega_p = -0.04$) | $+1.0000$ | $[1.61, 6.87]$ | $+3$, $1.64\times 10^{-12}$ | Cycle reversal |
| `AAH1_triv` ($\theta_{\rm eff} = 0.9\sin\theta$) | $0.0000$ | $[0.00, 3.20]$ | $0$, $1.46\times 10^{-12}$ | Trivial loop decays to CW |
| `AAH1_10cyc` (10 cycles = 30 hops) | $-1.0000$ | $[1.61, 6.87]$ | $-3$, $1.12\times 10^{-11}$ | Long-time stability |
| `RM_rev` ($\omega_p = -0.10$) | $+1.0052$ | $[2.85, 10.72]$ | $+2$, $1.40\times 10^{-1}$ | Cycle reversal |
| `RM_triv_dJc` ($\Delta_{J,c}=0.8, \Delta_{\zeta,c}=0$) | $0.0000$ | $[0.00, 0.00]$ | — | Trivial loop decays to CW |
| `RM_triv_small` ($\Delta_{J,c}=0.45, \Delta_J=0.25, \Delta_\zeta=0.5$) | $0.0000$ | $[0.00, 5.48]$ | — | Trivial loop decays to CW |
| `RM_OBC` (open chain, `center=7`) | `[-1.033,-0.969,-0.969,-0.82,0.001]` | $[2.13, 10.67]$ | — | Pumps to ring $0$ and traps as edge DKS |
| `RM_10cyc` ($M=256$, 10 cycles = 20 hops) | $-1.0033$ | $[2.69, 10.89]$ | $-2$, $6.42\times 10^{-2}$ | Long-time stability |

---

## 6. Parameter windows

1. **Pump power and detuning (Fig. 2a,b; $M=128$, three cycles, $\Delta\tau=0.008$ for AAH and $0.006$ for Rice–Mele).**
   - AAH $q=3$ ($J_0=0.5$, $\Delta_\zeta=2.0$, $\omega_p=0.04$): 2 of 169 grid points pump, $(f,\zeta_0)=(1.60,4.80)$ and $(1.70,4.95)$; the reference point $(1.70,4.90)$ lies between grid points. For $f\ge1.9$ a trapped region ($\Delta X=0$) appears, separated from the pumping points by decay at $f=1.80$.
   - Rice–Mele ($J_0=0.7$, $\Delta_J=0.56$, $\Delta_\zeta=1.0$, $\omega_p=0.10$): 10 of 121 grid points pump, along a diagonal strip $f=1.8$–$2.4$, $\zeta_0=4.4$–$5.6$. Two further points show non-integer drift.
2. **Coupling and rate (Figs. 2c, 4c).**
   - At fixed $\zeta_0=4.9$: no pumping for $J_0\le0.45$; $J_0=0.50$ pumps for sampled $\omega_p=0.005$–$0.12$; $J_0=0.55$ for $0.005$–$0.04$; none for $J_0\ge0.60$.
   - Following the band edge, $\zeta_{\rm eff}=\zeta_0+E_0(J_0)$: 6 of 100 grid points pump, at $J_0=0.5$ ($\zeta_{\rm eff}=3.2$), $0.9$ ($3.0,3.2,3.4$) and $1.0$ ($3.0,3.2$).
3. **Loss at fixed `AAH2_adiab` drive (Fig. 3d and `data/supplement_checks.json`).** Pumping occurs at $\gamma=1.00,1.02,1.04$. The soliton decays at $0.95$, $0.98$ and at $\gamma\ge1.05$, is trapped at $0.85$ and $0.90$, and the state is irregular at $\gamma\le0.80$. The similarity transformation of Sec. 2.1 maps a pump at $\gamma=1$ to any other loss if all other parameters are rescaled with it.
4. **Static disorder (15 trials per point, uniform in $[-\sigma,\sigma]$; statistics are therefore coarse).** Fraction of trials with quantized shift:

| Pump, disorder | $\sigma$: fraction |
|---|---|
| `AAH2_adiab`, detuning | $0.05$: $1.00$; $0.10$: $0.33$; $0.15$: $0$; $0.20$: $0.07$; $0.30$: $0$ |
| `AAH2_adiab`, coupling | $0.02$: $1.00$; $0.04$: $1.00$; $0.06$: $0.87$; $0.08$: $0.47$; $0.12$: $0.07$; $0.16$: $0$ |
| `AAH1_relay`, detuning | $0.02$: $0.13$; $0.05$ and above: $0$ |
| `RM_q2`, detuning | $0.02$: $0.67$; $0.05$: $0.93$; $0.10$: $1.00$; $0.15$: $0.87$; $0.20$: $0.47$; $0.30$: $0$ |

The Rice–Mele fraction is not monotonic in $\sigma$. The split of the failed trials into "decay" and "chaos" in `data/disorder_and_ikeda.json` can label decaying states as chaotic; the quantized fraction is not affected.

---

## 7. Convergence and cross-checks

1. **Discretization, lattice size, and dispersion scaling (`AAH2`, `AAH1`, `RM`):**
   - Fast-time resolution (`AAH2`): $M = 64$ (`-1.00436`, $\varepsilon=1.21\times 10^{-5}$), $128$ (`-0.99965`, $6.78\times 10^{-12}$), $256$ (`-0.99965`, $6.79\times 10^{-12}$), $512$ (`-1.00023`, $1.34\times 10^{-11}$). `AAH1`: $M = 128, 256, 512$ (`-0.99999, -0.99999, -1.00014`, $\varepsilon \le 1.6\times 10^{-11}$). `RM`: $M = 128, 256, 512$ (`-1.00121, -1.00977, -1.00477`).
   - Time step (`AAH2`, $M=128$): $\Delta\tau = 0.008$ (`-0.99977`, $E=[2.017, 7.135]$), $0.004$ (`-1.00011`, $[2.015, 7.133]$), $0.002$ (`-1.00010`, $[2.015, 7.131]$), $0.001$ (`-1.00010`, $[2.017, 7.129]$).
   - Lattice size (`AAH2`, $M=128, \Delta\tau=0.005$): $N = 9, 12, 18, 24$ all give identically `mean = -1.00010`, $E = [2.026, 7.138]$ ($2.026, 7.137$ at $N=9$), `pk = [2.88, 11.69]`, $\varepsilon \in [9.13, 9.18]\times 10^{-12}$.
   - Dispersion rescaling (`AAH2`, $d_2 = 0.025, 0.050, 0.100$): identical `pk = [2.92, 11.47]`, `mean = -0.99961, -0.99965, -0.99969`, and $\varepsilon \approx 6.8\times 10^{-12}$ (note $E_{\min}/\sqrt{d_2}$ shifts modestly from $10.30$ to $8.12$ due to the $\min_\phi |A|^2$ floor subtraction on the finite $2\pi$ ring).
2. **Separate pure-Python `scipy.fft` RK4IP integrator (zero shared C code):**
   - `AAH2_adiab` ($2$ cycles, $M=128, \Delta\tau=0.004$): complex-field rel. $L_2$ difference $8.72\times 10^{-5}$, both end on ring `11`.
   - `AAH1_relay` ($2$ cycles, $M=128, \Delta\tau=0.004$): rel. $L_2$ difference $6.17\times 10^{-5}$, both end on ring `11`.
   - `RM_q2` ($2$ cycles saved in `benchmarks_summary.json`, $M=128, \Delta\tau=0.004$): rel. $L_2$ difference $1.208\times 10^{-1}$ (the breathing transient makes this comparison phase-sensitive); both integrators end on ring `2`.
3. **Unitary-beam-splitter 1D Ikeda map ($\Lambda = 5\times 10^{-3}, 2\times 10^{-3}, 1\times 10^{-3}$, $n_{\rm sub}=1$, $4$ cycles, $M=128$, Fig. 3b–c):**
   - `AAH2_adiab`:
     - $\Lambda = 5\times 10^{-3}$ ($\mathcal{F}=628$, $125{,}664$ round trips): mean $\Delta X = -1.0003$, `per = [-1.008, -1.001, -0.999, -1.001]`, $E \in [2.02, 7.14]$, $I_{\rm pk} \in [2.9, 11.7]$, rel. $L_2$ vs LLE $= 9.058\times 10^{-3}$.
     - $\Lambda = 2\times 10^{-3}$ ($\mathcal{F}=1571$, $314{,}159$ rt): mean $-1.0002$, `per = [-1.007, -1.000, -1.000, -1.001]`, $E \in [2.01, 7.14]$, rel. $L_2 = 3.684\times 10^{-3}$.
     - $\Lambda = 1\times 10^{-3}$ ($\mathcal{F}=3142$, $628{,}319$ rt): mean $-1.0001$, `per = [-0.997, -1.000, -1.000, -1.001]`, $E \in [2.02, 7.12]$, rel. $L_2 = 1.842\times 10^{-3}$ (a factor $2.00$ smaller than at $2\times 10^{-3}$).
   - `AAH1_relay`:
     - $\Lambda = 5\times 10^{-3}$ ($125{,}664$ rt): mean $-1.0003$, `per = [-0.999, -1.001, -0.999, -1.001]`, $E \in [1.68, 6.95]$, rel. $L_2 = 1.029\times 10^{-2}$.
     - $\Lambda = 2\times 10^{-3}$ ($314{,}159$ rt): mean $-1.0001$, `per = [-0.999, -1.000, -1.000, -1.001]`, $E \in [1.67, 6.89]$, rel. $L_2 = 4.116\times 10^{-3}$.
     - $\Lambda = 1\times 10^{-3}$ ($628{,}319$ rt): mean $-1.0001$, `per = [-0.995, -1.000, -1.000, -1.001]`, $E \in [1.62, 6.87]$, rel. $L_2 = 2.058\times 10^{-3}$ (again a factor $2.00$ smaller).
   - `RM_q2`:
     - $\Lambda = 5\times 10^{-3}$ ($50{,}265$ rt): mean $-1.0113$, `per = [-0.897, -0.999, -1.032, -1.003]`, $E \in [2.72, 10.83]$, rel. $L_2 = 3.788\times 10^{-2}$.
     - $\Lambda = 2\times 10^{-3}$ ($125{,}664$ rt): mean $-1.0094$, `per = [-0.905, -0.926, -0.989, -1.113]`, $E \in [2.63, 10.71]$, rel. $L_2 = 7.152\times 10^{-2}$.
     - $\Lambda = 1\times 10^{-3}$ ($251{,}327$ rt): mean $-0.9993$, `per = [-0.904, -0.987, -1.006, -1.005]`, $E \in [2.53, 10.72]$, rel. $L_2 = 2.330\times 10^{-1}$ *(for this breathing state the field difference grows as $\Lambda$ decreases, so only the mean shift, not the field, agrees between the two models).*

---

## 8. Relation to earlier work

- Hashemi and Mittal, *Floquet topological dissipative Kerr solitons and incommensurate frequency combs*, Nat. Commun. 15, 9657 (2024), [arXiv:2411.07236](https://arxiv.org/abs/2411.07236): poses the temporal analogue of quantized soliton pumping as a goal and gives the Ikeda-map equations used here.
- M. Jürgensen and M. C. Rechtsman, *Chern Number Governs Soliton Motion in Nonlinear Thouless Pumps*, PRL 128, 113901 (2022), [arXiv:2110.08696](https://arxiv.org/abs/2110.08696): conservative solitons.
- S. Ravets et al., *Thouless pumping in a driven-dissipative Kerr resonator array*, PRL 134, 093801 (2025), [arXiv:2407.02627](https://arxiv.org/abs/2407.02627): Bogoliubov excitations around a steady state, not solitons.
- Cao et al., *Dissipative Nonlinear Thouless Pumping of Temporal Solitons*, [arXiv:2409.03450](https://arxiv.org/abs/2409.03450): temporal solitons with gain and spectral filtering, without a coherent drive.
- Cao et al., *Dissipation-induced Nonlinear Topological Gear Switching*, [arXiv:2603.29160](https://arxiv.org/abs/2603.29160): weakly dissipative solitons without a coherent drive.
- Bestler and Zilberberg, *Quantized nonlinear kink movement through topological boundary state instabilities*, [arXiv:2508.12101](https://arxiv.org/abs/2508.12101): conservative kinks moved by instability crossings.
- Gothi, Sridhar, Shen and Dutt, CLEO 2026, FM2B.7, [doi:10.1364/cleo_fs.2026.fm2b.7](https://doi.org/10.1364/cleo_fs.2026.fm2b.7): Kerr-based quantized pumping in a synthetic Floquet lattice of a photonic molecule. Only the abstract page was read; it does not mention soliton transport across coupled rings.

What is added here is the simulated transport of a coherently driven, lossy temporal Kerr soliton by an integer number of rings per cycle, with sampled limits in power, detuning, loss, coupling, rate and disorder.

## 9. What stays open

Pumping at strong coupling $J_0\gg1$, a smooth single-branch adiabatic pump of a driven bright soliton, an analytic prediction of the rate and disorder limits, and an experiment.

## 10. Reproduction

Run in this folder (`lle_core.c` is compiled automatically with gcc; needs numpy, scipy, matplotlib):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 run_benchmarks_and_topology.py
python3 run_disorder_and_ikeda.py
for s in aah2_fz rm_fz aah2_Jom aah_dzom aah2_Jz; do python3 run_phase_diagrams.py "$s"; done
python3 make_figures.py
```
`data/supplement_checks.json` holds a few additional runs of the same solver (the $q=4$ chain, the rate limits, the fine loss points); no separate script for them is included.
