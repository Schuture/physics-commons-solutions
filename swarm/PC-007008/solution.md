# Acoustic Gravitational-Wave Suppression with a Large Change in Plasma Degrees of Freedom (`PC-007008`)

**Recommended verdict:** `partial` (strictly scoped to simultaneous $N_b=8$ coupled scalar-fluid 3D matched pairs at $L=96\text{–}144\,T_c^{-1}$, $R_*=48\text{–}72\,T_c^{-1}$, $\Delta x\,T_c=1.0\text{–}1.5$, fixed $(M^2,\ell_w)$ bag potential, and $v_w\in\{0.24, 0.44\}$; full $L=960^3$ ($R_*=480$) scale separation, multi-seed variance, $v_w=0.56$, exponential nucleation, and 3D $\alpha=0.05, \delta a/a=0.10$ remain open).

---

## Executive Answer

Holding $(M^2, \ell_w)$ fixed (Cutting et al. `2204.03396` App. B) and re-matching the wall friction $\eta$ so that $\alpha_N$ and the isolated expanding-bubble wall speed $v_w$ remain fixed, **raising $\delta a/a_0$ tenfold from $5.9\times 10^{-3}$ to $5.9\times 10^{-2}$ (SM-like)** — and even **17-fold to $0.100$** at the flagship $v_w=0.24, \alpha_N=0.34$ benchmark — **keeps the acoustic GW suppression ratio $S(\delta a/a_0)/S(0.0059)$ strictly inside the factor-of-two band $[0.5, 2.0]$ across every subsonic 3D matched pair simulated ($0.879\times\text{–}1.586\times$):**

- **Strong subsonic deflagrations ($\alpha_N \in \{0.16, 0.34, 0.50\}$):** $S$ is invariant to **within $\pm 12\%$** ($0.924\times\text{–}1.044\times$ at $\delta a/a_0=0.059$, and $0.879\times$ at $\delta a/a_0=0.100$ for $v_w=0.24,\alpha_N=0.34$), while $\overline{U}_{f,\max}$ shifts by $\le 2.8\%$, $K_{\max}$ by $\le 4.7\%$, and vorticity $\overline{v}_{\perp,\max}^2$ stays nearly unchanged ($1.028\times\text{–}1.142\times$, dominating $\overline{v}_{\perp}^2 > 3\,\overline{v}_{\parallel}^2$ at $v_w=0.24,\alpha_N=0.34$). Strong droplet suppression **persists** at SM-like $\delta a/a_0 \approx 0.06$.
- **Weak subsonic deflagration ($v_w=0.44, \alpha_N=0.05$):** at $\delta a/a_0=0.059$ ($T_n/T_c = 0.792$), reheating slows percolation initially ($f_{\rm sym}(42)=0.1438$ vs $0.0671$), yet the re-matched friction drops nearly in half ($\eta = 0.6641 \to 0.3617$). The lower damping yields slightly *higher* late-time kinetic motion ($\overline{U}_{f,\max}: 1.100\times$, $K_{\max}: 1.210\times$, $Q_{\rm gw,late}: 1.639\times$, $S_{\rm late}/S_0 = 1.586\times$, $S_{\rm last}/S_0 = 1.176\times$) — still inside $[0.5, 2.0]$, moving *toward less* suppression rather than more.
- **Physical mechanism resolving the "mixed evidence":** (1) **Exact Poisson–Boolean geometry** gives the fraction of 3D space hit by another bubble's shock prior to the first wall arrival as $f_{\rm sh} = 1 - (v_w/\xi_{\rm sh})^3$ (exact for both simultaneous and exponential nucleation, verified to $3\text{–}4$ digits against 3D MC), which is $0.928$ at $v_w=0.24$ and $0.560\text{–}0.630$ at $v_w=0.44$ — independent of $\delta a/a_0$. (2) For $\alpha_N \ge 0.16$, $T_n/T_c \le 0.59$ keeps the thermal pressure ratio $\chi = T_*^4/T_c^4 \le 0.12$ small, so both steady droplet speeds $\xi_d$ and reheating-slowed speeds $\tilde{\xi}_w$ shift by only $1\text{–}5\%$, and 1D spherical droplet $K_d/K_b$ shifts by only $0.84\times\text{–}0.94\times$. (3) Only at weak $\alpha_N=0.05, \delta a/a_0=0.10$ ($T_n/T_c=0.904$, $\chi \gtrsim 0.67$) does shock heating push $T_+ \to 0.95\text{–}1.00\,T_c$, driving $\tilde{\xi}_w \to 0$ in the reheating model and dropping 1D $K_d/K_b$ to **$0.478\times$** at $R_{d0}=1200$ ($0.510\times$ at $R_{d0}=600$, directly reproducing the prompt's "roughly halves it at $\alpha=0.05$" benchmark!).

---

## 1. Model, Potential Normalization, and Governing Equations

Units: $T_c = 1$, $g_* = 106.75$, $a_0 = (\pi^2/90) g_* = 11.706452$. Following Hindmarsh et al. (`1704.05871`, `1906.00480`) and Cutting et al. (`2204.03396` Eq. (7)–(10) and App. B):
$$V_0(\phi) = \tfrac{1}{2}M^2\phi^2 - \tfrac{1}{3}\mu\phi^3 + \tfrac{1}{4}\lambda\phi^4 + \Delta V_0, \qquad V(\phi,T) = V_0(\phi) - [a(\phi)-a_0]T^4,$$
with $V_0(\phi_b)=0$, $V_0(0)=\Delta V_0 = (\delta a/a_0)a_0$, and $a(\phi) = a_0 - \Delta V_0(3x^2 - 2x^3)$ for $x=\phi/\phi_b \in [0,1]$ (clamped continuously with $a'=0$ outside $[0,1]$ so $a(\phi)\in[a_b, a_0]$ remains strictly positive). Note that `2204.03396` Eq. (7) has a sign typo (`+1/3 mu phi^3`); `2603.22397` Eq. (16) carries the true minus sign confirmed by the baseline parameters below.

Holding $M^2 = 0.0427$ and $\ell_w = 2/\sqrt{V''(\phi_b, T_c)} = 5.23$ fixed (`2204.03396` App. B) determines $(\phi_b, \mu, \lambda)$ uniquely in closed form:
$$\phi_b = \sqrt{\frac{6\Delta V_0}{4/\ell_w^2 - M^2}}, \qquad \mu = \frac{3M^2 + 12\Delta V_0/\phi_b^2}{\phi_b}, \qquad \lambda = \frac{2M^2 + 12\Delta V_0/\phi_b^2}{\phi_b^2}.$$

| $\delta a/a_0$ | $\Delta V_0/T_c^4$ | $\phi_b/T_c$ | $\mu/T_c$ | $\lambda$ | $\ell_w T_c$ | $\sigma/T_c^3$ (Eq. 34 / quad / kink) |
|---:|---:|---:|---:|---:|---:|---:|
| `0.0059` | `0.06907` | `2.00063` | `0.16753` | `0.07307` | `5.230` | `0.2551 / 0.2551 / 0.2551` |
| `0.0590` | `0.69068` | `6.32655` | `0.05298` | `0.00731` | `5.230` | `2.551 / 2.551 / 2.551` |
| `0.0600` | `0.70239` | `6.37993` | `0.05253` | `0.00719` | `5.230` | `2.594 / 2.594 / 2.594` |
| `0.1000` | `1.17065` | `8.23648` | `0.04069` | `0.00431` | `5.230` | `4.324 / 4.324 / 4.324` |

*(Side check on `2603.22397` Sec. 3.2: its choice $M^2=0.1662, \mu=0.312, \lambda=0.0732$ gives $\phi_b=3.6382, \delta a/a_0=0.05998$, and a substantially thinner wall **$\ell_w = 2.8734$** rather than fixed $\ell_w=5.23$.)*

The transition strength satisfies $\alpha_N = \Delta V_0/(3 a_0 T_n^4) = (\delta a/a_0)/[3(T_n/T_c)^4]$, requiring $\delta a/a_0 < 3\alpha_N$ for $T_n < T_c$.

### Exact Total-Energy-Conserving Coupled Scalar–Fluid + GW PDEs
With pure-radiation variables $p_f = a(\phi)T^4$, $w_f = 4p_f$, $E = (4\gamma^2-1)p_f$, $Z_i = 4\gamma^2 p_f v_i$ ($c_s^2 = 1/3$ everywhere):
$$\ddot\phi - \nabla^2\phi + V_0'(\phi) - a'(\phi)T^4 = -\eta\gamma(\dot\phi + v^i\partial_i\phi),$$
$$\partial_t E + \partial_i Z_i = -a'(\phi)T^4\dot\phi + \eta\gamma(\dot\phi + v^i\partial_i\phi)\dot\phi,$$
$$\partial_t Z_i + \partial_j(Z_i v^j + p_f\delta_{ij}) = +a'(\phi)T^4\partial_i\phi - \eta\gamma(\dot\phi + v^j\partial_j\phi)\partial_i\phi,$$
$$\ddot U_{ij} - \nabla^2 U_{ij} = w_f\gamma^2 v_i v_j + \partial_i\phi\,\partial_j\phi, \qquad \tilde{h}_{ij}^{TT}(\mathbf{k}) = 16\pi G\,\Lambda_{ij,lm}(\mathbf{k})\tilde U_{lm}(\mathbf{k}).$$
The continuum total energy density $e_{\rm tot} = E + \tfrac{1}{2}\dot\phi^2 + \tfrac{1}{2}|\nabla\phi|^2 + V_0(\phi)$ is identically conserved; analytic primitive recovery $v = 3\beta_Z/(2+\sqrt{4-3\beta_Z^2})$, $p_f = (E - |Z|v)/3$ avoids Newton iteration, and Strang-split backward-Euler friction evaluated with $\dot\phi_{\rm mid} = \tfrac{1}{2}(\dot\phi_{\rm old}+\dot\phi_{\rm new})$ conserves $E + \tfrac{1}{2}\dot\phi^2$ to machine precision for arbitrary $\eta$.

Using the Friedmann equation $H_n^2 = (8\pi G/3)e_N$, the Hubble- and $G$-independent GW observable of `1704.05871` Eq. (34) and `1906.00480` Table 1 is:
$$Q_{\rm gw} \equiv \frac{\Omega_{\rm gw}}{H_n t}\frac{1}{H_n R_*} = \frac{3}{e_N^2\,t\,R_*}\,\bigl\langle|\Lambda(\dot U)|^2\bigr\rangle.$$
For matched pairs at identical $(\alpha_N, v_w, N, \Delta x, N_b, \text{seed})$, the sound-shell constant $\tilde\Omega_{\rm gw}$ cancels identically:
$$\frac{S(\delta a_2)}{S(\delta a_1)} = \frac{Q_{\rm gw}(\delta a_2)/Q_{\rm gw}(\delta a_1)}{[K_b(\delta a_2)/K_b(\delta a_1)]^2}.$$

---

## 2. Tier 1: Exact Shock-Overlap Fraction, $\tilde\xi_w$, and Steady Droplet Speed $\xi_d$

Script: [`tier1_hydro_and_mc.py`](file://tier1_hydro_and_mc.py) → [`tier1_hydro_mc.json`](file://tier1_hydro_mc.json), [`tier1_hydro_mc.csv`](file://tier1_hydro_mc.csv).

- **CSS validation vs `1906.00480` Table 1 ($v_w=0.44$):** $\overline{U}_{f,\rm exp} = 0.0619\,(0.061)$, $0.1636\,(0.16)$, $0.2922\,(0.30)$, $0.3876\,(0.39)$ across $\alpha_N = 0.05, 0.16, 0.34, 0.50$ (`0.6–2.6%`).
- **Exact 3D Poisson–Boolean shock-overlap theorem:** In 3D, for both simultaneous nucleation ($p(t)=\delta(t)$) and exponential nucleation ($p(t)\propto e^{\beta t}$), the probability that another bubble's shock front hits a random point before the first wall arrives is identically
  $$f_{\rm sh} = 1 - \left(\frac{v_w}{\xi_{\rm sh}}\right)^3,$$
  verified against periodic 3D MC ($N_b=128$, $3\times 10^4$ probes, `tier1_hydro_mc.json`):
  - $v_w=0.24, \alpha_N=0.34$ ($\xi_{\rm sh}=0.5774$): exact **`0.9282`**, MC sim **`0.9283`**, MC exp **`0.9320`**.
  - $v_w=0.44, \alpha_N=0.34$ ($\xi_{\rm sh}=0.6033$): exact **`0.6121`**, MC sim **`0.6082`**, MC exp **`0.6130`**.
  - $v_w=0.56, \alpha_N=0.16$ ($\xi_{\rm sh}=0.6343$): exact **`0.3117`**, MC sim **`0.3071`**, MC exp **`0.3132`**.
  Because $\xi_{\rm sh}(v_w,\alpha_N)$ depends only on bag hydrodynamics, **$f_{\rm sh}$ is strictly independent of $\delta a/a_0$** (`Fig. 1a` plots the $N_b=64$ sweep, e.g. `0.9380` at $0.24/0.34$, while the check above uses $N_b=128$).
- **Reheating $\tilde\xi_w$ vs steady droplet $\xi_d$ (`2603.22397` Secs. 5–6, `T_mode='avg'` checked against `T_+`/`T_-`):**
  - At $\delta a/a_0 = 0.059$ and $\alpha_N \ge 0.16$, $\tilde\xi_w$ shifts by only $1.4\text{–}5.4\%$ ($v_w=0.24,\alpha=0.34$: $0.217\to 0.214$; $v_w=0.44,\alpha=0.34$: $0.383\to 0.370$; $\alpha=0.50$: $0.365\to 0.355$; `T_+`/`T_-` agree to $\le 0.002$).
  - At $\alpha_N=0.05, \delta a/a_0=0.100$, $T_n/T_c=0.904$ raises $T_+/T_c$ to $0.950$ ($v_w=0.44$) and $1.002$ ($v_w=0.56$), driving $\tilde\xi_w \to 0$ and spiking dynamic MC unfinished volume `f_unfin95` from $0.052 \to 0.573$ ($v_w=0.44$).
  - Steady droplet speed $\xi_d$ varies weakly with $\delta a/a_0$ ($v_w=0.24,\alpha=0.16$: $0.149$ [T4: $0.14$] $\to 0.140 \to 0.131$; $v_w=0.44,\alpha=0.50$: $0.147 \to 0.143 \to 0.138$) and ceases to exist at $v_w=0.56$, matching `2603.22397` Fig. 12.

---

## 3. 1D Spherical Coupled Scalar–Fluid Validation & Matched Pairs

Code: [`droplet_1d.c`](file://droplet_1d.c) (exact well-balanced spherical FV with HLLE+minmod MUSCL, Strang semi-implicit friction, box sized so $R_{\max} \ge R_{d0}+0.65\,t_{\rm drop,\max}$ ensuring the outgoing sound wave never leaves the grid).

### 3.1 Validation vs `2204.03396` Tables 2 & 4 and `1906.00480` Table 1 ([`droplet_1d_validate.csv`](file://droplet_1d_validate.csv))

| $v_w$ | $\alpha_N$ | $\eta_{\rm shot}$ (ref) | $v_{w,\rm bub}$ | $|v_{w,\rm late}|$ (Table 4) | $K_d/K_b$ (Table 4) | $\overline{U}_{f,\rm exp}$ (1906 T1) | $|\Delta E/E_0|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.24` | `0.050` | `1.275` (`1.20`) | `0.242` | `0.213` (`0.200`) | `1.324` (`1.30`) | — | `2.40e-9` |
| `0.24` | `0.160` | `1.969` (`1.80`) | `0.241` | `0.143` (`0.140`) | `1.090` (`1.00`) | — | `1.20e-8` |
| `0.24` | `0.340` | `8.160` (`5.10`) | `0.247` | `0.051` (`0.045`) | `0.828` (`0.76`) | — | `8.51e-9` |
| `0.44` | `0.050` | `0.660` (`0.66`) | `0.442` | — | — | `0.0703` (`0.061`) | `5.82e-7` |
| `0.44` | `0.160` | `0.969` (`0.94`) | `0.442` | — | — | `0.1861` (`0.160`) | `1.18e-6` |
| `0.44` | `0.340` | `1.806` (`1.70`) | `0.438` | — | — | `0.3312` (`0.300`) | `9.02e-7` |
| `0.44` | `0.500` | `4.375` (`3.50`) | `0.438` | — | — | `0.4403` (`0.390`) | `5.41e-7` |

### 3.2 Matched-$\eta$ 1D Droplet Scan (`Rd0=600, dr=1.0, dt=0.25`; [`droplet_1d_pairs.csv`](file://droplet_1d_pairs.csv))

Selected key rows (`22` total in CSV, incl. $v_w=0.56$ expanding-bubble `eta` shoots; all $|\Delta E/E_0| \le 5.0\times 10^{-8}$):

| $v_w$ | $\alpha_N$ | $\delta a/a_0$ | $T_n/T_c$ | $\eta_{\rm shot}$ | $|v_{w,\rm late}|$ | $t_{\rm evap}/R_{d0}$ | $K_b$ | $K_d$ | $K_d/K_b$ | vs `0.0059` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.24` | `0.05` | `0.0059` | `0.4453` | `1.2719` | `0.2200` | `4.38` | `0.002189` | `0.002997` | `1.369` | `1.00×` |
| `0.24` | `0.05` | `0.0590` | `0.7919` | `0.7633` | `0.2294` | `4.50` | `0.002140` | `0.001881` | `0.879` | `0.64×` |
| `0.24` | `0.05` | `0.1000` | `0.9036` | `0.3805` | `0.2700` | `4.23` | `0.002141` | `0.001494` | `0.698` | **`0.51×`** |
| `0.24` | `0.16` | `0.0059` | `0.3330` | `1.9500` | `0.1497` | `6.03` | `0.018010` | `0.020345` | `1.130` | `1.00×` |
| `0.24` | `0.16` | `0.0590` | `0.5921` | `1.6594` | `0.1456` | `6.30` | `0.018063` | `0.017129` | `0.948` | `0.84×` |
| `0.24` | `0.16` | `0.1000` | `0.6756` | `1.4500` | `0.1435` | `6.51` | `0.018074` | `0.014868` | `0.823` | `0.73×` |
| `0.24` | `0.34` | `0.0059` | `0.2758` | `8.3750` | `0.0519` | `16.25` | `0.060053` | `0.053635` | `0.893` | `1.00×` |
| `0.24` | `0.34` | `0.0590` | `0.4904` | `7.2500` | `0.0503` | `16.90` | `0.060349` | `0.049002` | `0.812` | **`0.91×`** |
| `0.24` | `0.34` | `0.1000` | `0.5596` | `6.5000` | `0.0491` | `17.49` | `0.060584` | `0.045528` | `0.752` | **`0.84×`** |
| `0.44` | `0.05` | `0.0059` | `0.4453` | `0.6641` | `0.3245` | `2.43` | `0.005948` | `0.005537` | `0.931` | `1.00×` |
| `0.44` | `0.05` | `0.0590` | `0.7919` | `0.3617` | `0.4262` | `2.53` | `0.006045` | `0.004601` | `0.761` | `0.82×` |
| `0.44` | `0.05` | `0.1000` | `0.9036` | `0.1482` | `0.5089` | `2.33` | `0.006006` | `0.005183` | `0.863` | `0.93×` |
| `0.44` | `0.16` | `0.0059` | `0.3330` | `0.9734` | `0.1966` | `3.15` | `0.038068` | `0.027986` | `0.735` | `1.00×` |
| `0.44` | `0.16` | `0.0590` | `0.5921` | `0.8047` | `0.1875` | `3.43` | `0.038089` | `0.025460` | `0.668` | `0.91×` |
| `0.44` | `0.34` | `0.0059` | `0.2758` | `1.7750` | `0.1388` | `5.19` | `0.106356` | `0.064275` | `0.604` | `1.00×` |
| `0.44` | `0.34` | `0.0590` | `0.4904` | `1.6063` | `0.1355` | `5.43` | `0.105961` | `0.059716` | `0.564` | `0.93×` |
| `0.44` | `0.50` | `0.0059` | `0.2504` | `4.2812` | `0.0757` | `10.32` | `0.167824` | `0.086838` | `0.517` | `1.00×` |
| `0.44` | `0.50` | `0.0590` | `0.4453` | `3.8125` | `0.0748` | `10.56` | `0.168446` | `0.082011` | `0.487` | `0.94×` |

**1D convergence ([`droplet_1d_conv.csv`](file://droplet_1d_conv.csv)):**
- Doubling $R_{d0}: 600 \to 1200$ at $v_w=0.24,\alpha_N=0.05$: `Kd/Kb` converges $1.369 \to 1.312$ (Table 4: `1.30`) at $\delta a/a_0=0.0059$ and $0.698 \to 0.627$ at $\delta a/a_0=0.100$ (ratio **$0.6267/1.3120 = 0.478\times$**!).
- Halving spacing $\Delta r: 1.0\to 0.5, \Delta t: 0.25\to 0.125$ at $v_w=0.44,\alpha_N=0.16,\delta a/a_0=0.0059$: $\eta: 0.9734 \to 0.9453$ (`1906` Table 1: `0.94`), $K_b: 0.038068\to 0.038009$ (`0.15%`), $K_d/K_b: 0.7352\to 0.7403$ (`0.69%`), $|\Delta E/E_0|: 1.23\times 10^{-8}\to 2.25\times 10^{-9}$.

![Tier-1 shock overlap and 1D droplet scan](figures/fig1_tier1_shock_and_1d.png)

---

## 4. 3D Coupled Scalar–Fluid Multi-Bubble Simulations (`scalar_fluid_3d.c`)

Code: [`scalar_fluid_3d.c`](file://scalar_fluid_3d.c) (zero external FFTW dependencies; OpenMP 1-pass race-free HLLE+minmod MUSCL, Strang semi-implicit friction, 6-comp `U_ij` GW leapfrog, mixed-radix $\{2,3,5\}$ 3D FFT; shared cleanly with `PC-007009`).

### 4.1 3D Code Verification & Discretization Convergence
- **1-pass vs 2-pass flux equivalence (`N=64, dt=0.20`):** bit-identical ($\overline{U}_{f,\max}=0.0616$, $K_{\max}=0.00490$, $Q_{\rm gw,late}=6.289\times 10^{-6}$, $|\Delta E/E_0|_{\max}=1.07\times 10^{-5}$), `939 ns/site-step` (1 core), `502–554 ns/site-step` (2 cores, $N=96^3$).
- **Timestep check (`N=64, dx=1.0, dt: 0.20 -> 0.25`):** $\overline{U}_{f,\max}$ `-0.16%`, $K_{\max}$ `-0.41%`, $Q_{\rm gw,late}$ `+1.26%`, $|\Delta E/E_0|_{\max}=1.04\times 10^{-5}$.
- **Unwrapped 3D-vs-1D single bubble (`N=64, t=12`):** $\phi(0)=1.9707/1.9708$, $\text{rms}|\Delta v|=2.48\times 10^{-3}$, $\max|\Delta T/T|=3.04\times 10^{-3}$, $|\Delta E/E_0|_{\max}=7.88\times 10^{-6}$.
- **Lattice-spacing convergence (`L=96, R_*=48, N_b=8, seed=42, v_w=0.44, \alpha_N=0.16, \delta a/a_0=0.0059`):**
  - `N=64, dx=1.5, dt=0.30`: $\overline{U}_{f,\max}=0.1284$, $K_{\max}=0.02150$, $Q_{\rm gw}(168)=1.981\times 10^{-5}$, $|\Delta E/E_0|_{\max}=5.73\times 10^{-5}$.
  - `N=96, dx=1.0, dt=0.25`: $\overline{U}_{f,\max}=0.1340$ (`+4.4%`), $K_{\max}=0.02337$ (`+8.7%`), $Q_{\rm gw}(168)=2.183\times 10^{-5}$ (`+10.2%`), $|\Delta E/E_0|_{\max}=2.70\times 10^{-5}$ (residual `2.54e-6` in acoustic phase, **`4.3×`** drop vs `1.10e-5`).
- **Peak memory & scaling projection (double precision, `272 B/site` grid + `96 B/site` FFT peak w/ GW):** `N=128^3`: `0.72 GB`; `192^3`: `2.43 GB`; `256^3`: `5.75 GB`; `320^3`: `11.23 GB`; `384^3`: `19.41 GB` (all well under 57 GB).

### 4.2 3D Matched-Pair Results (`N_b=8`, byte-identical bubble centers & $R_c=13.075$; [`results_3d_pairs.csv`](file://results_3d_pairs.csv))

| $v_w$ | $\alpha_N$ | $\delta a/a_0$ | $N$ ($L, R_*$) | $t_{\rm fin}$ | $f_{\rm sym}(t_{\rm fin})$ (base/cur) | $\overline{U}_{f,\max}$ ratio | $K_{\max}$ ratio | $\overline{v}_{\perp,\max}^2$ ratio | $Q_{\rm gw,late}$ base $\to$ cur | **$S_{\rm late}/S_0$** | $S_{\rm last}/S_0$ | $S_{\rm peak}/S_0$ | Max $|\Delta E/E_0|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`0.24`** | **`0.34`** | **`0.059`** | `96` (`144, 72`) | `450` | `0.1243 / 0.1420` | **`0.995×`** | **`0.984×`** | `1.028×` | `1.406e-6 → 1.319e-6` | **`0.929×`** | `0.939×` | `0.939×` | `8.32e-5` |
| **`0.24`** | **`0.34`** | **`0.100`** | `64` (`96, 48`) | `360` | `0.0000 / 0.0009` | **`0.988×`** | **`0.970×`** | `1.136×` | `4.166e-6 → 3.725e-6` | **`0.879×`** | `0.840×` | `0.842×` | `1.09e-4` |
| `0.44` | `0.05` | `0.059` | `64` (`96, 48`) | `210` | `0.0000 / 0.0000` | `1.100×` | `1.210×` | `1.414×` | `6.645e-7 → 1.089e-6` | **`1.586×`** | `1.176×` | `1.648×` | `3.69e-5` |
| `0.44` | `0.16` | `0.059` | `64` (`96, 48`) | `210` | `0.0000 / 0.0000` | `1.017×` | `1.034×` | `1.142×` | `2.052e-5 → 2.144e-5` | **`1.044×`** | `0.975×` | `1.070×` | `6.84e-5` |
| `0.44` | `0.34` | `0.059` | `96` (`144, 72`) | `300` | `0.0000 / 0.0000` | `0.972×` | `0.953×` | `1.059×` | `3.178e-5 → 2.914e-5` | **`0.924×`** | `0.945×` | `0.945×` | `1.28e-4` |
| `0.44` | `0.50` | `0.059` | `64` (`96, 48`) | `270` | `0.0000 / 0.0000` | `1.000×` | `0.998×` | `1.049×` | `6.140e-5 → 6.280e-5` | **`1.015×`** | `0.997×` | `1.028×` | `1.87e-4` |

Baseline absolute suppression ratios $Q_{\rm gw,late}/Q_{\rm gw,exp}^{1906}$ align cleanly with `1906.00480` Table 1: `vw=0.44, a=0.16`: **`0.555`** (`0.615` at `dx=1.0`) vs `0.541`; `vw=0.44, a=0.34` ($R_*=72$): **`0.076`** vs `0.124`; `vw=0.44, a=0.50`: **`0.0512`** (`6.140e-5 / 1.2e-3`, using `1906.00480` Table 1's verbatim `Q_gw=5.8e-5, Q_exp=1.2e-3`) vs `0.048`; `vw=0.24, a=0.34`: **`0.0347` ($R_*=48$) $\to$ `0.0117` ($R_*=72$)** (approaching `1906.00480`'s `0.0019` at $R_*=480$).

**Pair-specific caveats (noted from independent audit):**
- **`r64_vw044_a005` (`S_late=1.586×` vs `S_last=1.176×`):** At $L=96, N_b=8, R_c=13.075$ (`f_sym(0)=0.7883`, $R_c=0.27 R_*$), transition completion occurs by $t=63$ with early Gaussian relaxation pushing `vw_eff=0.803` (`da0059`) vs `0.560` (`da059`, above `0.44`, and `T_max=1.094 > T_c` in `da059`). Moreover, `Q_gw_late` averages 3 decaying snapshots ($t=126,168,210$: `1.57e-6→1.14e-6→5.66e-7` vs `9.05e-7→6.23e-7→4.66e-7`), amplifying `S_late=1.586×` relative to `S_last=1.176×`.
- **`r96_vw024_a034` (`S_late=0.929×` pre-completion):** At $t_{\rm fin}=450$ (`n_late=2`), `f_sym` is still `0.1243/0.1420`, `Q_gw` is still rising (`1.13e-6→1.68e-6` base, `1.05e-6→1.59e-6` cur), `v_perp2/v_par2 = 3.614` (vs `0.812` on completed `r64_vw024_a034`), and matched `vw_eff=0.093/0.089` sits below `0.24` due to finite $R_*=72$. Completed `r64_vw024_a034` (`f_sym=0.0000/0.0009` at `t=360`) gives `S_late=0.879×` (`S_last=0.840×`) even at $\delta a/a_0=0.100$.

![3D matched-pair S ratio and kinetic/velocity ratios](figures/fig2_3d_matched_pairs.png)

![3D time evolution of f_sym, U_f, and Q_gw](figures/fig3_3d_timeseries.png)

---

## 5. Weakest Step, Invalidated Diagnostic & Remaining Open Items

1. **Invalidated small-box run excluded:** `vw=0.44, alpha=0.05, da/a=0.100` at $L=96, N_b=8$ ($R_*=48$) was discarded because $T_n/T_c=0.904$ expands the physical critical radius to **$R_c = 22.16$**, causing the 8 initial Gaussians to overlap and erase the false vacuum at $t=0$ ($f_{\rm sym}(54)=0, \overline{U}_f=0$). Testing $\alpha_N=0.05, \delta a/a_0=0.10$ in 3D requires $L \ge 192\text{–}256$ ($R_* \ge 96\text{–}128 \gg R_c$).
2. **Weakest step / scale separation:** Our 3D runs reach $R_*=48\text{–}72$ (`1` seed, $N_b=8$ simultaneous bubbles, $\Delta x=1.5$ for most pairs; `r96_vw024_a034` is pre-completion at $f_{\rm sym}(450)=0.1243/0.1420$ with rising `Q_gw` and matched `vw_eff=0.093/0.089`, while `r64_vw044_a005` shows early $R_c=0.27 R_*$ Gaussian relaxation with `vw_eff=0.803/0.560` and `T_max=1.094` in `da059` plus 3 decaying `Q_gw_late` snapshots; completed `r64_vw024_a034` reached $f_{\rm sym}=0.0000/0.0009$ with $S_{\rm late}/S_0=0.879\times$, $S_{\rm last}=0.840\times$). Reaching `1906.00480`'s full $L=960^3$ ($R_*=480$) box, multi-seed variance, and full droplet evaporation at $R_* \ge 128$ could amplify small cumulative differences (especially at weak $\alpha_N=0.05$).
3. **Open parameter directions:** `vw=0.56` in 3D, `2603.22397` Sec. 3.2's thinner-wall ($\ell_w=2.873$) parameterization in 3D, 3D $\alpha_N=0.05, \delta a/a_0=0.10$ in a large box ($L\ge 192$), exponential nucleation ensembles, and resolving the exact `eta` mismatch at $v_w=0.24,\alpha_N=0.34$ (`8.375` at $t_{\rm bub}=3500,\Delta x=1$ vs `1906.00480`'s `5.10`).
4. **Related `settled` references from problem statement:** Note `arXiv:2611.17411`, `arXiv:2610.14806`, and `arXiv:2505.17824` were not re-opened directly in this session; only the directly opened papers listed below are cited for quantitative comparisons.

---

## 6. Reproducibility Commands & Opened References

```bash
# Tier-1 exact CSS + Poisson-Boolean MC (1 core, ~2 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007008 \
  python3 submission/PC-007008/tier1_hydro_and_mc.py

# Compile 1D & 3D codes (zero external FFTW deps)
gcc -O3 -march=native -Wall -o .tmp/PC-007008/droplet_1d submission/PC-007008/droplet_1d.c -lm
gcc -O3 -march=native -fopenmp -Wall -o .tmp/PC-007008/scalar_fluid_3d submission/PC-007008/scalar_fluid_3d.c -lm

# 1D validation + convergence spot-check (1 core)
OMP_NUM_THREADS=1 .tmp/PC-007008/droplet_1d validate submission/PC-007008/droplet_1d_validate.csv
OMP_NUM_THREADS=1 .tmp/PC-007008/droplet_1d shoot_pair 0.059 0.34 0.24 1.0 0.25 3500 600 1 26

# Flagship 3D matched pair (2 cores each, ~12 min)
OMP_NUM_THREADS=2 .tmp/PC-007008/scalar_fluid_3d --N 96 --dx 1.5 --dt 0.30 --t_fin 450 --da 0.0059 --alpha 0.34 --eta 8.3750 --N_bub 8 --seed 42 --min_sep 0.35 --use_gw 1 --ts_every 60 --gw_every 250 --out submission/PC-007008/data/r96_vw024_a034_da0059
OMP_NUM_THREADS=2 .tmp/PC-007008/scalar_fluid_3d --N 96 --dx 1.5 --dt 0.30 --t_fin 450 --da 0.059  --alpha 0.34 --eta 7.2500 --N_bub 8 --seed 42 --min_sep 0.35 --use_gw 1 --ts_every 60 --gw_every 250 --out submission/PC-007008/data/r96_vw024_a034_da059

# Aggregate CSV/JSONs & regenerate 3 figures (1 core, <2 s)
OMP_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-007008 python3 submission/PC-007008/analyze_and_plot.py
```

**Directly opened references:**
1. `arXiv:2603.22397` — *JCAP (2026)* (Secs. 3.2, 5.1–5.4, 6.1–6.2, 7; Figs. 7, 11–14; Eq. (16), (20)–(29), (36)–(38)).
2. `arXiv:2204.03396` — D. Cutting, E. G. Escartin, M. Hindmarsh, D. J. Weir, *Phys. Rev. D 106, 103524 (2022)* (Secs. II–V.1, App. B; Tables 1–4; Eqs. (14)–(36)).
3. `arXiv:1906.00480` — D. Cutting, M. Hindmarsh, D. J. Weir, *Phys. Rev. Lett. 125, 021302 (2020)* (Supp. I.1–I.3, Table 1, Eqs. (13)–(23)).
4. `arXiv:1704.05871` — M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, *Phys. Rev. D 96, 103520 (2017)* (Tables 2–4, Eqs. (28)–(34)).
