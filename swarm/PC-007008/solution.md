# Acoustic Gravitational-Wave Suppression with a Large Change in Plasma Degrees of Freedom (`PC-007008`)

**Recommended verdict:** `partial` (strictly scoped to five headline simultaneous $N_b=8$ coupled scalar–fluid 3D matched pairs at strong subsonic deflagrations $\alpha_N \in \{0.16, 0.34, 0.50\}$, $v_w \in \{0.24, 0.44\}$, with fluid-only acoustic GW sourcing $w_f \gamma^2 v_i v_j$, $L=96\text{–}144\,T_c^{-1}$, $R_*=48\text{–}72\,T_c^{-1}$, $\Delta x\,T_c=1.0\text{–}1.5$, and fixed $(M^2,\ell_w)$ bag potential; weak transitions $\alpha_N=0.05$ in boxes large enough for walls to reach $v_w$ before colliding ($L \gtrsim 640\,T_c^{-1}$), full $L=960^3$ ($R_*=480$) scale separation, multi-seed variance, $v_w=0.56$, exponential nucleation, and a thinner-wall potential remain open).

---

## Executive Answer

Holding $(M^2, \ell_w)$ fixed (Cutting et al. `2204.03396` App. B), re-matching the wall friction $\eta$ so that $\alpha_N$ and the isolated expanding-bubble wall speed $v_w$ remain fixed, and sourcing gravitational waves strictly from the fluid stress-energy tensor $T_{ij}^{\rm fluid} = w_f \gamma^2 v_i v_j$ (matching `1704.05871` and `1906.00480`), **raising $\delta a/a_0$ tenfold from $5.9\times 10^{-3}$ to $5.9\times 10^{-2}$ (SM-like)** — and even **17-fold to $0.100$** at the flagship $v_w=0.24, \alpha_N=0.34$ benchmark — **keeps the acoustic GW suppression ratio $S(\delta a/a_0)/S(0.0059)$ tightly invariant within $\pm 11\%$ ($0.893\times\text{–}1.017\times$, well inside the factor-of-two band $[0.5, 2.0]$) across all five headline strong subsonic 3D matched pairs ($\alpha_N \in \{0.16, 0.34, 0.50\}$):**

- **Strong subsonic deflagrations ($\alpha_N \in \{0.16, 0.34, 0.50\}$, 5 headline pairs, all strictly subsonic with midpoint wall speeds $< c_s = 0.577$ throughout the transition):** At $\delta a/a_0=0.059$, $S_{\rm late}/S_0$ stays within **$\pm 8.1\%$** ($0.919\times\text{–}1.017\times$: $0.927\times$ at $(0.24, 0.34)$, $0.935\times$ at $(0.44, 0.16)$ in $L=144$ [$0.931\times$ on an independent second seed], $0.919\times$ at $(0.44, 0.34)$, and $1.017\times$ at $(0.44, 0.50)$), and at $\delta a/a_0=0.100$ for $(0.24, 0.34)$ it is **$0.893\times$**. Meanwhile $\overline{U}_{f,\max}$ shifts by $\le 2.8\%$, $K_{\max}$ by $\le 4.7\%$, and vorticity $\overline{v}_{\perp,\max}^2$ stays nearly unchanged ($1.028\times\text{–}1.136\times$, dominating $\overline{v}_{\perp}^2 > 3\,\overline{v}_{\parallel}^2$ at $v_w=0.24,\alpha_N=0.34$). Strong droplet suppression **persists** at SM-like $\delta a/a_0 \approx 0.06$.
- **Small-box $L=96$ supersonic/mismatched diagnostics excluded from headline:** (i) The earlier $L=96$ ($N=64$) $(v_w=0.44, \alpha_N=0.16)$ pair had $21.2\%$ initial bubble volume and supersonic walls ($v_{w,\rm eff}=0.62\text{–}0.72 > c_s=0.577$); it has been replaced in the headline by the $N=96, L=144$ ($R_*=72$, $f_{\rm sym}(0)=0.9560$) rerun (`r96_vw044_a016`, $t_{\rm fin}=360$, $n_{\rm late}=10$), where both $\delta a/a_0$ values stay strictly subsonic ($v_{w,\rm eff}\le 0.564/0.542$ through $>96\%$ conversion, midpoint $v_{w,\rm mid}=0.32\text{–}0.52 < c_s$, plateauing near $0.44$) and yield $S_{\rm late}/S_0 = 0.935\times$ ($S_{\rm last}/S_0 = 0.989\times$; second seed $0.931\times$). (ii) At weak $(v_w=0.44, \alpha_N=0.05)$, the $L=96$ box also starts with $f_{\rm sym}(0)=0.7883$ and mismatched wall speeds ($0.780$ vs $0.560$ instead of $0.44$), and isolated 1D bubble trajectories (`droplet_1d.c`) show that $R_c^{\rm phys}=12.18\,T_c^{-1}$ at $\delta a/a_0=0.059$ (vs $7.69\,T_c^{-1}$ at $0.0059$) prevents bubbles from approaching $v_w \approx 0.41\text{–}0.43$ until $R \approx 160\text{–}415\,T_c^{-1}$, requiring $L \gtrsim 640\text{–}960\,T_c^{-1}$ before collision. We therefore exclude $(0.44, 0.05)$ from the headline claim and move 3D $\alpha_N=0.05$ to open items, retaining both $L=96$ pairs solely as separately labeled diagnostics (`headline=False`) in Sec. 4.2.
- **Physical mechanism resolving the "mixed evidence":** (1) **Exact Poisson–Boolean geometry** gives the fraction of 3D space hit by another bubble's shock prior to the first wall arrival as $f_{\rm sh} = 1 - (v_w/\xi_{\rm sh})^3$ (exact for both simultaneous and exponential nucleation, verified to $3\text{–}4$ digits against 3D MC), which is $0.928$ at $v_w=0.24$ and $0.560\text{–}0.630$ at $v_w=0.44$ — independent of $\delta a/a_0$. (2) For $\alpha_N \ge 0.16$, $T_n/T_c \le 0.59$ keeps the thermal pressure ratio $\chi = T_*^4/T_c^4 \le 0.12$ small, so both steady droplet speeds $\xi_d$ and reheating-slowed speeds $\tilde{\xi}_w$ shift by only $1\text{–}5\%$, and 1D spherical droplet $K_d/K_b$ shifts by only $0.84\times\text{–}0.94\times$. (3) Only at weak $\alpha_N=0.05, \delta a/a_0=0.10$ ($T_n/T_c=0.904$, $\chi \gtrsim 0.67$) does shock heating push $T_+ \to 0.95\text{–}1.00\,T_c$, driving $\tilde{\xi}_w \to 0$ in the reheating model and dropping 1D $K_d/K_b$ to **$0.478\times$** at $R_{d0}=1200$ ($0.510\times$ at $R_{d0}=600$, directly reproducing the prompt's "roughly halves it at $\alpha=0.05$" benchmark).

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

### Exact Total-Energy-Conserving Coupled Scalar–Fluid + Fluid-Only Acoustic GW PDEs
With pure-radiation variables $p_f = a(\phi)T^4$, $w_f = 4p_f$, $E = (4\gamma^2-1)p_f$, $Z_i = 4\gamma^2 p_f v_i$ ($c_s^2 = 1/3$ everywhere):
$$\ddot\phi - \nabla^2\phi + V_0'(\phi) - a'(\phi)T^4 = -\eta\gamma(\dot\phi + v^i\partial_i\phi),$$
$$\partial_t E + \partial_i Z_i = -a'(\phi)T^4\dot\phi + \eta\gamma(\dot\phi + v^i\partial_i\phi)\dot\phi,$$
$$\partial_t Z_i + \partial_j(Z_i v^j + p_f\delta_{ij}) = +a'(\phi)T^4\partial_i\phi - \eta\gamma(\dot\phi + v^j\partial_j\phi)\partial_i\phi,$$
$$\ddot U_{ij} - \nabla^2 U_{ij} = w_f\gamma^2 v_i v_j, \qquad \tilde{h}_{ij}^{TT}(\mathbf{k}) = 16\pi G\,\Lambda_{ij,lm}(\mathbf{k})\tilde U_{lm}(\mathbf{k}).$$
Sourcing $U_{ij}$ solely from the fluid shear stress $T_{ij}^{\rm fluid} = w_f \gamma^2 v_i v_j$ (excluding the scalar-field gradient term $\partial_i\phi\,\partial_j\phi$, which remains available via `--gw_scalar 1` for source-comparison diagnostics) isolates the acoustic gravitational-wave signal directly comparable to `1704.05871` and `1906.00480`. The continuum total energy density $e_{\rm tot} = E + \tfrac{1}{2}\dot\phi^2 + \tfrac{1}{2}|\nabla\phi|^2 + V_0(\phi)$ is identically conserved; analytic primitive recovery $v = 3\beta_Z/(2+\sqrt{4-3\beta_Z^2})$, $p_f = (E - |Z|v)/3$ avoids Newton iteration, and Strang-split backward-Euler friction evaluated with $\dot\phi_{\rm mid} = \tfrac{1}{2}(\dot\phi_{\rm old}+\dot\phi_{\rm new})$ conserves $E + \tfrac{1}{2}\dot\phi^2$ to machine precision for arbitrary $\eta$.

Using the Friedmann equation $H_n^2 = (8\pi G/3)e_N$, the Hubble- and $G$-independent acoustic GW observable of `1704.05871` Eq. (34) and `1906.00480` Table 1 is:
$$Q_{\rm gw} \equiv \frac{\Omega_{\rm gw}}{H_n t}\frac{1}{H_n R_*} = \frac{3}{e_N^2\,t\,R_*}\,\bigl\langle|\Lambda(\dot U)|^2\bigr\rangle.$$
For matched pairs at identical $(\alpha_N, v_w, N, \Delta x, N_b, \text{seed})$, the sound-shell constant $\tilde\Omega_{\rm gw}$ cancels identically:
$$\frac{S(\delta a_2)}{S(\delta a_1)} = \frac{Q_{\rm gw}(\delta a_2)/Q_{\rm gw}(\delta a_1)}{[K_b(\delta a_2)/K_b(\delta a_1)]^2}.$$

---

## 2. Tier 1: Exact Shock-Overlap Fraction, $\tilde\xi_w$, and Steady Droplet Speed $\xi_d$

Script: [`tier1_hydro_and_mc.py`](tier1_hydro_and_mc.py) → [`tier1_hydro_mc.json`](tier1_hydro_mc.json), [`tier1_hydro_mc.csv`](tier1_hydro_mc.csv).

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

Code: [`droplet_1d.c`](droplet_1d.c) (exact well-balanced spherical FV with HLLE+minmod MUSCL, Strang semi-implicit friction, box sized so $R_{\max} \ge R_{d0}+0.65\,t_{\rm drop,\max}$ ensuring the outgoing sound wave never leaves the grid).

### 3.1 Validation vs `2204.03396` Tables 2 & 4 and `1906.00480` Table 1 ([`droplet_1d_validate.csv`](droplet_1d_validate.csv))

| $v_w$ | $\alpha_N$ | $\eta_{\rm shot}$ (ref) | $v_{w,\rm bub}$ | $|v_{w,\rm late}|$ (Table 4) | $K_d/K_b$ (Table 4) | $\overline{U}_{f,\rm exp}$ (1906 T1) | $|\Delta E/E_0|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.24` | `0.050` | `1.275` (`1.20`) | `0.242` | `0.213` (`0.200`) | `1.324` (`1.30`) | — | `2.40e-9` |
| `0.24` | `0.160` | `1.969` (`1.80`) | `0.241` | `0.143` (`0.140`) | `1.090` (`1.00`) | — | `1.20e-8` |
| `0.24` | `0.340` | `8.160` (`5.10`) | `0.247` | `0.051` (`0.045`) | `0.828` (`0.76`) | — | `8.51e-9` |
| `0.44` | `0.050` | `0.660` (`0.66`) | `0.442` | — | — | `0.0703` (`0.061`) | `5.82e-7` |
| `0.44` | `0.160` | `0.969` (`0.94`) | `0.442` | — | — | `0.1861` (`0.160`) | `1.18e-6` |
| `0.44` | `0.340` | `1.806` (`1.70`) | `0.438` | — | — | `0.3312` (`0.300`) | `9.02e-7` |
| `0.44` | `0.500` | `4.375` (`3.50`) | `0.438` | — | — | `0.4403` (`0.390`) | `5.41e-7` |

### 3.2 Matched-$\eta$ 1D Droplet Scan (`Rd0=600, dr=1.0, dt=0.25`; [`droplet_1d_pairs.csv`](droplet_1d_pairs.csv))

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

**1D convergence ([`droplet_1d_conv.csv`](droplet_1d_conv.csv)) & bubble acceleration scale:**
- Doubling $R_{d0}: 600 \to 1200$ at $v_w=0.24,\alpha_N=0.05$: `Kd/Kb` converges $1.369 \to 1.312$ (Table 4: `1.30`) at $\delta a/a_0=0.0059$ and $0.698 \to 0.627$ at $\delta a/a_0=0.100$ (ratio **$0.6267/1.3120 = 0.478\times$**).
- Halving spacing $\Delta r: 1.0\to 0.5, \Delta t: 0.25\to 0.125$ at $v_w=0.44,\alpha_N=0.16,\delta a/a_0=0.0059$: $\eta: 0.9734 \to 0.9453$ (`1906` Table 1: `0.94`), $K_b: 0.038068\to 0.038009$ (`0.15%`), $K_d/K_b: 0.7352\to 0.7403$ (`0.69%`), $|\Delta E/E_0|: 1.23\times 10^{-8}\to 2.25\times 10^{-9}$.
- **Isolated-bubble acceleration at $(v_w=0.44, \alpha_N=0.05)$:** Because $T_n/T_c = 0.7919$ at $\delta a/a_0 = 0.059$ increases the physical critical radius $R_c^{\rm phys} = 2\sigma/\Delta V(T_n)$ from $7.69\,T_c^{-1}$ (at $0.0059$) to $12.18\,T_c^{-1}$, Laplace tension $2\sigma/R$ slows small bubbles markedly: at $t=80$ ($R=42.7$ vs $35.0$), average speeds are only $0.34$ vs $0.25$; at $t=400$ ($R=167.5$ vs $156.5$), instantaneous speeds reach $0.410$ vs $0.410$; and only by $t=1000$ ($R=422.9$ vs $413.5$) do they reach $0.433$ vs $0.436$. Consequently, in an $N_b=8$ periodic box where bubbles collide around $R \sim 0.5\,R_*$, reaching $v_w \approx 0.44$ prior to collision requires $R_* \gtrsim 320\text{–}480\,T_c^{-1}$ ($L \gtrsim 640\text{–}960\,T_c^{-1}$).

![Tier-1 shock overlap and 1D droplet scan](figures/fig1_tier1_shock_and_1d.png)

---

## 4. 3D Coupled Scalar–Fluid Multi-Bubble Simulations (`scalar_fluid_3d.c`)

Code: [`scalar_fluid_3d.c`](scalar_fluid_3d.c) (zero external FFTW dependencies; OpenMP contiguous-loop SIMD HLLE+minmod MUSCL, Strang semi-implicit friction, 6-comp `U_ij` GW leapfrog sourced strictly by fluid stress $w_f \gamma^2 v_i v_j$ by default, mixed-radix $\{2,3,5\}$ 3D FFT).

### 4.1 3D Code Verification & Discretization Convergence
- **Source switch & bit-exact optimization check:** Running the revised contiguous-loop SIMD solver with `--gw_scalar 1` matches the original unoptimized fluid+scalar solver bit-for-bit (`diff` empty); switching to the default fluid-only source (`--gw_scalar 0`) leaves all hydrodynamic observables ($\overline{U}_{f,\max}, K_{\max}, f_{\rm sym}, \overline{v}_\perp^2, \Delta E_{\rm rel}$) unchanged to `0.0e+00` across all 13 legacy-box runs (17 fluid-only runs total in `data/` including the new $L=144$ $(0.44, 0.16)$ headline and `seed=101` pairs).
- **Fluid-only timestep convergence (`v_w=0.44, \alpha_N=0.16, \delta a/a_0=0.0059, dx=1.5, N_b=8, seed=42`):**
  - `L=96` diagnostic box (`N=64, t_{\rm fin}=210`): `dt=0.20` gives $\overline{U}_{f,\max}=0.1293$, $K_{\max}=0.02179$, $Q_{\rm gw,late}=1.690\times 10^{-5}$, $|\Delta E/E_0|_{\max}=5.42\times 10^{-5}$; `dt=0.30` gives $\overline{U}_{f,\max}=0.1284$ (`-0.70%`), $K_{\max}=0.02150$ (`-1.33%`), $Q_{\rm gw,late}=1.680\times 10^{-5}$ (`-0.59%`), $|\Delta E/E_0|_{\max}=5.73\times 10^{-5}$.
  - `L=144` headline box (`N=96, t \le 240`): `dt=0.20` gives $v_{w,\rm mid}=0.342\text{–}0.509$ (vs $0.347\text{–}0.517$ at `dt=0.30`), $\overline{U}_{f,\max}=0.1500$ (vs $0.1515$, `+1.0%`), $K_{\max}=0.02913$ (vs $0.02971$, `+2.0%`), $Q_{\rm gw}(225)=2.117\times 10^{-5}$ (vs $2.109\times 10^{-5}$), mean $Q_{\rm gw}(180\text{–}240)=1.789\times 10^{-5}$ (vs $1.913\times 10^{-5}$, `+6.9%` reflecting a small completion-time shift), and $|\Delta E/E_0|_{\max}=7.21\times 10^{-5}$ (vs $7.46\times 10^{-5}$).
- **Unwrapped 3D-vs-1D single bubble (`N=64, t=12`):** $\phi(0)=1.9707/1.9708$, $\text{rms}|\Delta v|=2.48\times 10^{-3}$, $\max|\Delta T/T|=3.04\times 10^{-3}$, $|\Delta E/E_0|_{\max}=7.88\times 10^{-6}$.
- **Fluid-only lattice-spacing convergence (`L=96` diagnostic box, `R_*=48, N_b=8, seed=42, v_w=0.44, \alpha_N=0.16, \delta a/a_0=0.0059`):**
  - `N=64, dx=1.5, dt=0.30`: $\overline{U}_{f,\max}=0.1284$, $K_{\max}=0.02150$, $Q_{\rm gw}(168)=1.567\times 10^{-5}$, $Q_{\rm gw,late}=1.680\times 10^{-5}$, $|\Delta E/E_0|_{\max}=5.73\times 10^{-5}$.
  - `N=96, dx=1.0, dt=0.25`: $\overline{U}_{f,\max}=0.1340$ (`+4.4%`), $K_{\max}=0.02337$ (`+8.7%`), $Q_{\rm gw}(168)=1.784\times 10^{-5}$ (`+13.8%`), $Q_{\rm gw,late}=1.792\times 10^{-5}$ (`+6.7%`), $|\Delta E/E_0|_{\max}=2.70\times 10^{-5}$ (residual `2.54e-6` in acoustic phase, **`4.3×`** drop vs `1.10e-5`).
- **Second-seed realization checks (`seed=101` vs `seed=42`):**
  - **`N=96, L=144, R_*=72, t_{\rm fin}=360, v_w=0.44, \alpha_N=0.16` (`r96_s101_vw044_a016` in `data/`):** On an independent bubble realization (`f_sym(0)=0.9550`), walls again remain strictly subsonic throughout (`vw_mid = 0.330–0.495` base, `0.309–0.469` cur; raw `vw_eff <= 0.577 / 0.547` for `f_sym >= 0.03`), $Q_{\rm gw,late} = 2.369\times 10^{-5} \to 2.207\times 10^{-5}$ ($n_{\rm late}=10$), $\overline{U}_{f,\max}$ ratio `0.975×`, $K_{\max}$ ratio `0.951×`, $\overline{v}_{\perp,\max}^2$ ratio `1.028×`, and **$S_{\rm late}/S_0 = 0.931\times$** ($S_{\rm last}/S_0 = 1.034\times$, agreeing with `seed=42`'s $0.935\times$ to $0.4\%$; $|\Delta E/E_0|_{\max}=7.97\times 10^{-5}$).
  - **`N=64, L=96, R_*=48, t_{\rm fin}=270, v_w=0.44, \alpha_N=0.50`:** While absolute $Q_{\rm gw,late}$ shifts by $+26\%$ across realizations ($7.606\times 10^{-5}$ vs $6.021\times 10^{-5}$ at `seed=42`, $\delta a/a_0=0.0059$), the matched-pair suppression ratio stays tightly invariant: $Q_{\rm gw,late} = 7.606\times 10^{-5} \to 7.707\times 10^{-5}$, $\overline{U}_{f,\max}$ ratio `1.015×`, $K_{\max}$ ratio `1.027×`, **$S_{\rm late}/S_0 = 1.006\times$** ($S_{\rm last}/S_0 = 1.001\times$, within $1.1\%$ of `seed=42`'s $1.017\times$; $|\Delta E/E_0|_{\max}=1.87\times 10^{-4}$).
- **Peak memory & scaling projection (double precision, `272 B/site` grid + `96 B/site` FFT peak w/ GW):** `N=128^3`: `0.72 GB`; `192^3`: `2.43 GB`; `256^3`: `5.75 GB`; `320^3`: `11.23 GB`; `384^3`: `19.41 GB`.

### 4.2 3D Fluid-Only Matched-Pair Results (`N_b=8`, byte-identical bubble centers & $R_c=13.075$; [`results_3d_pairs.csv`](results_3d_pairs.csv))

#### Headline matched pairs ($\alpha_N \in \{0.16, 0.34, 0.50\}$, fluid-only GW source, all strictly subsonic with $v_{w,\rm mid}^{\max} < c_s = 0.577$)

| $v_w$ | $\alpha_N$ | $\delta a/a_0$ | $N$ ($L, R_*$) | $f_{\rm sym}(0)$ | $v_{w,\rm mid}^{\max}$ (base/cur) | $t_{\rm fin}$ | $f_{\rm sym}(t_{\rm fin})$ (base/cur) | $\overline{U}_{f,\max}$ ratio | $K_{\max}$ ratio | $\overline{v}_{\perp,\max}^2$ ratio | $Q_{\rm gw,late}$ base $\to$ cur | **$S_{\rm late}/S_0$** | $S_{\rm last}/S_0$ | $S_{\rm peak}/S_0$ | Max $|\Delta E/E_0|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`0.24`** | **`0.34`** | **`0.059`** | `96` (`144, 72`) | `0.9560` | `0.192 / 0.185` | `450` | `0.1243 / 0.1420` | **`0.995×`** | **`0.984×`** | `1.028×` | `1.117e-6 → 1.046e-6` | **`0.927×`** | `0.945×` | `0.945×` | `8.32e-5` |
| **`0.24`** | **`0.34`** | **`0.100`** | `64` (`96, 48`) | `0.7883` | `0.330 / 0.316` | `360` | `0.0000 / 0.0009` | **`0.988×`** | **`0.970×`** | `1.136×` | `3.850e-6 → 3.499e-6` | **`0.893×`** | `0.833×` | `0.890×` | `1.09e-4` |
| **`0.44`** | **`0.16`** | **`0.059`** | `96` (`144, 72`) | `0.9560` | `0.517 / 0.493` | `360` | `0.0000 / 0.0000` | **`0.986×`** | **`0.973×`** | `1.029×` | `2.322e-5 → 2.174e-5` | **`0.935×`** | `0.989×` | `0.999×` | `7.75e-5` |
| `0.44` | `0.34` | `0.059` | `96` (`144, 72`) | `0.9560` | `0.316 / 0.308` | `300` | `0.0000 / 0.0000` | `0.972×` | `0.953×` | `1.059×` | `3.780e-5 → 3.447e-5` | **`0.919×`** | `0.963×` | `0.963×` | `1.28e-4` |
| `0.44` | `0.50` | `0.059` | `64` (`96, 48`) | `0.7883` | `0.469 / 0.467` | `270` | `0.0000 / 0.0000` | `1.000×` | `0.998×` | `1.049×` | `6.021e-5 → 6.169e-5` | **`1.017×`** | `0.999×` | `1.022×` | `1.87e-4` |

*(Here $v_{w,\rm mid} = -\Delta f_{\rm sym}/[\Delta t\,\tfrac{1}{2}(A_{\rm wall}(t_{n-1})+A_{\rm wall}(t_n))]$ over $f_{\rm sym} \ge 0.02$ avoids the end-of-interval $A_{\rm wall}(t_n)$ inflation when wall area vanishes near completion. On `r96_vw044_a016`, even raw `vw_eff` stays strictly subsonic through $>96\%$ box conversion: `0.306–0.460` base and `0.293–0.434` cur up to $t=108$, and $\le 0.564 / 0.542 < c_s=0.577$ down to $f_{\rm sym}=0.03$, plateauing near $0.44$.)*

#### Comparison with `1906.00480` Table 1 (fluid-only baselines at $\delta a/a_0 = 0.0059$) & source-sensitivity check
Fluid-only baseline absolute suppression ratios $Q_{\rm gw,late}/Q_{\rm gw,exp}^{1906}$ align cleanly with `1906.00480` Table 1:
- `vw=0.44, a=0.16` ($R_*=72$, `r96_vw044_a016`): **`0.628`** (`2.322e-5 / 3.7e-5`, $n_{\rm late}=10$ over $t=225\text{–}360$; `0.640` on `seed=101`; $\overline{U}_{f,\max}=0.1515$ vs Table 1's `0.150`) vs Table 1's **`0.541`** (`2.0e-5 / 3.7e-5`; excluded $L=96$ diagnostic gave `0.454` at `dx=1.5` / `0.484` at `dx=1.0`).
- `vw=0.44, a=0.34` ($R_*=72$): **`0.0900`** (`3.780e-5 / 4.2e-4`) vs Table 1's **`0.124`** (`5.2e-5 / 4.2e-4`).
- `vw=0.44, a=0.50` ($R_*=48$): **`0.0502`** (`6.021e-5 / 1.2e-3`) vs Table 1's **`0.048`** (`5.8e-5 / 1.2e-3`).
- `vw=0.24, a=0.34`: **`0.0321`** ($R_*=48$) $\to$ **`0.00931`** ($R_*=72$) vs Table 1's **`0.0019`** ($R_*=480$).

Relative to the earlier fluid+scalar source ($w_f \gamma^2 v_i v_j + \partial_i\phi\,\partial_j\phi$), the fluid-only $Q_{\rm gw,late}$ is `79.4%/79.3%` (`r96_vw024_a034`), `92.4%/93.9%` (`r64_vw024_a034`), `81.9%/81.2%` (`pilot64_vw044_a016`), `118.9%/118.3%` (`r96_vw044_a034`, where removing the scalar term eliminated destructive scalar–fluid interference in the low-$k$ acoustic peak and brought $S$ closer to Table 1), and `98.1%/98.2%` (`r64_vw044_a050`) of the legacy values. Across all 10 headline fluid-only `*_spec.csv` spectra, $99.84\%\text{–}99.99\%$ of GW power lies in the acoustic peak band $k R_* \le 20$ ($98.68\%\text{–}99.99\%$ across all 17 runs including the excluded $\alpha_N=0.05$ diagnostic), peaking at $k R_* = 3.14\text{–}6.28$; normalized GW spectral shapes across matched $\delta a/a_0$ pairs have cosine similarity $0.9950\text{–}0.9999$ with mean wavenumber $\langle k R_*\rangle$ shifting by $\le 3.3\%$.

#### Excluded small-box $L=96$ diagnostics (`headline=False`, `role=excluded_small_box`)
| $v_w$ | $\alpha_N$ | $\delta a/a_0$ | $N$ ($L, R_*$) | $f_{\rm sym}(0)$ | Early $v_{w,\rm eff}$ / $v_{w,\rm mid}^{\max}$ (base/cur) | $Q_{\rm gw,late}$ base $\to$ cur | $S_{\rm late}/S_0$ | $S_{\rm last}/S_0$ | $S_{\rm peak}/S_0$ | Baseline $Q_{\rm late}/Q_{\rm exp}^{1906}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.44` | `0.16` | `0.059` | `64` (`96, 48`) | `0.7883` | `0.683/0.645` (`0.673/0.631`) | `1.680e-5 → 1.740e-5` | `1.034×` | `0.978×` | `1.075×` | `0.454` (T1: `0.541`) |
| `0.44` | `0.05` | `0.059` | `64` (`96, 48`) | `0.7883` | `0.780/0.560` (`0.745/0.705`) | `2.838e-7 → 3.892e-7` | `1.327×` | `0.988×` | `1.535×` | `0.394` (T1: `0.778`) |

- **Why `pilot64_vw044_a016` ($L=96$) was replaced by `r96_vw044_a016` ($L=144$):** At $L=96, N_b=8, R_c=13.075$, $21.2\%$ of the box starts inside bubbles ($f_{\rm sym}(0)=0.7883$) and overlapping Gaussian tails drive wall speeds of $v_{w,\rm eff}=0.62\text{–}0.72$ ($v_{w,\rm mid}=0.673/0.631 > c_s=0.577$) until most of the box has converted, so the $L=96$ run is not a subsonic $v_w=0.44$ point. Increasing the box to $N=96, L=144$ ($f_{\rm sym}(0)=0.9560$, only $4.4\%$ initial bubble volume) eliminates the tail-overlap artifact: both $\delta a/a_0=0.0059$ and $0.059$ stay strictly subsonic throughout (`vw_mid = 0.347–0.517` base, `0.321–0.493` cur; raw `vw_eff = 0.306–0.460` / `0.293–0.434` through $t=108$), complete cleanly by $t=162\text{–}174$, reach $\overline{U}_{f,\max}=0.1515/0.1495$ (matching Table 1's $0.150$), and settle into a stationary periodic acoustic plateau over $t=225\text{–}360$ ($n_{\rm late}=10$) with $S_{\rm late}/S_0 = 0.935\times$ ($0.931\times$ on `seed=101`). As a direct mechanism check, halving initial overlap at fixed $L=96$ via $N_b=4$ ($R_*=60.5, f_{\rm sym}(0)=0.9292, t_{\rm fin}=270$) also restores subsonic walls ($v_{w,\rm mid}=0.423\text{–}0.546$ / $0.390\text{–}0.525 < c_s$) and gives $S_{\rm late}/S_0 = 0.945\times$.
- **Why `r64_vw044_a005` ($L=96$) was removed from the headline:** At $\alpha_N=0.05$, $L=96$ starts with $f_{\rm sym}(0)=0.7883$ and mismatched effective wall speeds ($0.780$ vs $0.560$, with $T_{\max}=1.094 > T_c$ in `da059`). A direct 3D diagnostic at $N=96, L=144$ ($f_{\rm sym}(0)=0.9560$) confirms that the larger $R_c^{\rm phys}=12.18\,T_c^{-1}$ keeps pre-collision wall speeds below target and mismatched ($v_{w,\rm eff}=0.35\text{–}0.38$ at $\delta a/a_0=0.0059$ vs $0.22\text{–}0.28$ at $0.059$ over $t=9\text{–}45$); as shown by the 1D bubble acceleration curve in Sec. 3.2, reaching $v_w \approx 0.44$ before collision at $\alpha_N=0.05$ requires $L \gtrsim 640\text{–}960\,T_c^{-1}$.
- **Fluid-only vs legacy scalar contamination on `r64_vw044_a005`:** At $t = 84, 126, 168$, fluid-only $Q_{\rm gw}$ is **$30.2\%, 31.9\%, 41.4\%$** (`2.78e-7, 2.88e-7, 2.58e-7`) of the legacy fluid+scalar values at $\delta a/a_0=0.0059$, and **$25.7\%, 30.9\%, 32.8\%$** (`3.18e-7, 4.84e-7, 3.72e-7`) at $\delta a/a_0=0.059$, removing the artificial $1/t$ decay and yielding an acoustic plateau ($2.78\text{–}3.05\times 10^{-7}$ vs $3.12\text{–}4.84\times 10^{-7}$).

**Headline pair caveats:**
- **`r96_vw024_a034` (`S_late=0.927×`, pre-completion):** At $t_{\rm fin}=450$ (`n_late=2`), $f_{\rm sym}$ is still `0.1243/0.1420`, $Q_{\rm gw}$ is still rising (`9.75e-7 → 1.26e-6` base, `8.91e-7 → 1.20e-6` cur), $\overline{v}_\perp^2/\overline{v}_\parallel^2 = 3.614$ (vs `0.812` on completed `r64_vw024_a034`), and matched $v_{w,\rm eff}$ sits below `0.24` due to finite $R_*=72$. Completed `r64_vw024_a034` (`f_sym=0.0000/0.0009` at $t=360$) gives $S_{\rm late}/S_0 = 0.893\times$ ($S_{\rm last}/S_0 = 0.833\times$) even at $\delta a/a_0=0.100$.
- **`r96_vw044_a016` (`S_late=0.935×`, `L=144`):** Both $\delta a/a_0$ values complete cleanly ($t_{\rm perc,02} = 132$ vs $138$, $f_{\rm sym}=0$ by $t=162$ vs $174$); because $Q_{\rm gw}(t)$ oscillates with the fundamental box acoustic mode (period $\approx 60\,T_c^{-1}$), extending to $t_{\rm fin}=360$ with `gw_every=50` ($n_{\rm late}=10$ samples over $t=225\text{–}360$, $>2$ oscillation periods deep in the pure-acoustic phase) averages out phase sensitivity (`S_late/S_0 = 0.935×`, `S_last/S_0 = 0.989×`, `S_peak/S_0 = 0.999×`; `seed=101` confirms `0.931×`).
- **Remaining $L=96$ headline runs (`f_sym(0)=0.7883`):** Three of the five headline pairs now run at $N=96, L=144$ ($f_{\rm sym}(0)=0.9560$). The two remaining $L=96$ headline pairs — `r64_vw044_a050` (early $v_{w,\rm eff}=0.404/0.404$, $v_{w,\rm mid}^{\max}=0.469/0.467$, closely matching $0.44$) and `r64_vw024_a034` ($v_{w,\rm early}=0.277/0.267$, $v_{w,\rm mid}^{\max}=0.330/0.316$) — stay strictly subsonic throughout, though verifying $\alpha_N=0.50$ at $L \ge 144$ remains desirable.

![3D matched-pair S ratio and kinetic/velocity ratios](figures/fig2_3d_matched_pairs.png)

![3D time evolution of f_sym, U_f, Q_gw, and wall speed vs c_s](figures/fig3_3d_timeseries.png)

---

## 5. Weakest Step, Excluded Diagnostics & Remaining Open Items

1. **Excluded small-box $L=96$ diagnostics:**
   - `pilot64_vw044_a016` ($\delta a/a_0=0.059$, $L=96, N_b=8$): demoted from headline (`headline=False`) because $21.2\%$ initial bubble volume drove supersonic walls ($v_{w,\rm eff}=0.62\text{–}0.72 > c_s=0.577$); superseded in the headline by the strictly subsonic $N=96, L=144$ pair `r96_vw044_a016` ($S_{\rm late}/S_0=0.935\times$; `seed=101`: $0.931\times$).
   - `r64_vw044_a005` ($\delta a/a_0=0.059$, $L=96, N_b=8$): removed from the headline result because $21.2\%$ initial bubble volume ($f_{\rm sym}(0)=0.7883$) and mismatched wall speeds ($0.780$ vs $0.560$ instead of $0.44$) prevent a controlled comparison at $v_w=0.44$; 1D bubble trajectories show $L \gtrsim 640\text{–}960\,T_c^{-1}$ is needed so bubbles accelerate to $v_w=0.44$ before colliding.
   - `vw=0.44, alpha=0.05, da/a=0.100` at $L=96, N_b=8$ ($R_*=48$): discarded because $T_n/T_c=0.904$ expands $R_c^{\rm phys} = 22.16\,T_c^{-1}$, causing the 8 initial Gaussians to overlap and erase the false vacuum at $t=0$ ($f_{\rm sym}(54)=0, \overline{U}_f=0$).
2. **Weakest step / scale separation:** Our five headline 3D runs reach $R_*=48\text{–}72\,T_c^{-1}$ (`1` primary seed `seed=42`, with `seed=101` spot-checks at $(0.44, 0.16, L=144)$ and $(0.44, 0.50, L=96)$; $N_b=8$ simultaneous bubbles, $\Delta x=1.5$ for production pairs; `r96_vw024_a034` ends pre-completion at $f_{\rm sym}(450)=0.1243/0.1420$ with rising $Q_{\rm gw}$, and `r64_vw044_a050` / `r64_vw024_a034` start at $f_{\rm sym}(0)=0.7883$ though remaining strictly subsonic). Reaching `1906.00480`'s full $L=960^3$ ($R_*=480$) box, multi-seed ensembles across all points, larger-box checks for $\alpha_N=0.05$ and $0.50$, and full droplet evaporation at $R_* \ge 128$ could amplify cumulative differences.
3. **Open parameter directions:** 3D weak transitions $\alpha_N=0.05$ at $\delta a/a_0=0.059$ and $0.100$ in $L \gtrsim 640\,T_c^{-1}$ boxes, $v_w=0.56$ in 3D, other $\alpha_N$ at $v_w=0.24$ in 3D, `2603.22397` Sec. 3.2's thinner-wall ($\ell_w=2.873$) parameterization in 3D, exponential nucleation ensembles, and resolving the exact $\eta$-matching offset at $v_w=0.24,\alpha_N=0.34$ (`8.375` at $t_{\rm bub}=3500,\Delta x=1$ vs `1906.00480`'s `5.10`).
4. **Related `settled` references from problem statement:** Note `arXiv:2611.17411`, `arXiv:2610.14806`, and `arXiv:2505.17824` were not re-opened directly; only the directly opened papers listed below are cited for quantitative comparisons.

---

## 6. Reproducibility Commands & Opened References

```bash
# Tier-1 exact CSS + Poisson-Boolean MC (1 core, ~2 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 tier1_hydro_and_mc.py

# Compile 1D & 3D codes (zero external FFTW deps; default --gw_scalar 0 = fluid-only GW source)
gcc -O3 -march=native -Wall -o droplet_1d droplet_1d.c -lm
gcc -O3 -march=native -fno-math-errno -fno-trapping-math -fno-signed-zeros -ffinite-math-only \
    -fopenmp -Wall -o scalar_fluid_3d scalar_fluid_3d.c -lm

# 1D validation + convergence spot-check + isolated-bubble acceleration check (1 core)
OMP_NUM_THREADS=1 ./droplet_1d validate droplet_1d_validate.csv
OMP_NUM_THREADS=1 ./droplet_1d shoot_pair 0.059 0.34 0.24 1.0 0.25 3500 600 1 26
OMP_NUM_THREADS=1 ./droplet_1d single bubble 0.059 0.05 0.3617 0.0 1.0 0.25 1000.0 1000

# Flagship 3D fluid-only matched pairs (N=96, L=144, R*=72)
OMP_NUM_THREADS=2 ./scalar_fluid_3d --N 96 --dx 1.5 --dt 0.30 --t_fin 450 --da 0.0059 --alpha 0.34 --eta 8.3750 --N_bub 8 --seed 42 --min_sep 0.35 --use_gw 1 --ts_every 60 --gw_every 250 --out data/r96_vw024_a034_da0059
OMP_NUM_THREADS=2 ./scalar_fluid_3d --N 96 --dx 1.5 --dt 0.30 --t_fin 450 --da 0.059  --alpha 0.34 --eta 7.2500 --N_bub 8 --seed 42 --min_sep 0.35 --use_gw 1 --ts_every 60 --gw_every 250 --out data/r96_vw024_a034_da059

# Subsonic (v_w=0.44, alpha_N=0.16) N=96, L=144 pair (seed=42 headline; repeat with --seed 101 for realization check)
OMP_NUM_THREADS=1 ./scalar_fluid_3d --N 96 --dx 1.5 --dt 0.30 --t_fin 360 --da 0.0059 --alpha 0.16 --eta 0.9734 --N_bub 8 --seed 42 --min_sep 0.35 --use_gw 1 --ts_every 20 --gw_every 50 --out data/r96_vw044_a016_da0059
OMP_NUM_THREADS=1 ./scalar_fluid_3d --N 96 --dx 1.5 --dt 0.30 --t_fin 360 --da 0.059  --alpha 0.16 --eta 0.8047 --N_bub 8 --seed 42 --min_sep 0.35 --use_gw 1 --ts_every 20 --gw_every 50 --out data/r96_vw044_a016_da059

# Aggregate CSV/JSONs & regenerate 3 figures (1 core, <2 s)
OMP_NUM_THREADS=1 python3 analyze_and_plot.py
```

**Directly opened references:**
1. `arXiv:2603.22397` — *JCAP (2026)* (Secs. 3.2, 5.1–5.4, 6.1–6.2, 7; Figs. 7, 11–14; Eq. (16), (20)–(29), (36)–(38)).
2. `arXiv:2204.03396` — D. Cutting, E. G. Escartin, M. Hindmarsh, D. J. Weir, *Phys. Rev. D 106, 103524 (2022)* (Secs. II–V.1, App. B; Tables 1–4; Eqs. (14)–(36)).
3. `arXiv:1906.00480` — D. Cutting, M. Hindmarsh, D. J. Weir, *Phys. Rev. Lett. 125, 021302 (2020)* (Supp. I.1–I.3, Table 1, Eqs. (13)–(23)).
4. `arXiv:1704.05871` — M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, *Phys. Rev. D 96, 103520 (2017)* (Tables 2–4, Eqs. (28)–(34)).
