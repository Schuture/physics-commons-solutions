# PC-011682: Laboratory Determination of $\Delta M$ and $\mathrm{Re}\,\omega$ and BAU Predictability in the Minimal 3+2 Seesaw

## Exact Claim & Scope

Consider the **minimal 3+2 low-scale type-I seesaw** (Standard Model + 2 Majorana singlets $N_4, N_5$ with average mass $\bar M = (M_4 + M_5)/2 \in [0.5, 70]\text{ GeV}$, splitting $\Delta M = M_5 - M_4 = \mu \bar M$ with $\mu \le 0.1$, massless lightest active neutrino $m_{\rm lightest} = 0$, and Casas–Ibarra complex angle $\omega = \mathrm{Re}\,\omega + i\,\mathrm{Im}\,\omega$ with $\mathrm{Im}\,\omega \gtrsim 1$ for collider-accessible mixings $U^2 = \sum_{\alpha, i}|\theta_{\alpha i}|^2 \gg m_\nu / \bar M$). Primary runs use **NuFIT 6.0 IC19 without SK atmospheric data** central values (`arXiv:2410.05380v1`, Table 1; with a minor NO $\sin^2\theta_{12}=0.308$ vs $0.307$ typo checked to shift `dM^EW`, IH, and `bb_cancel` by $0.00\%$ and NH benchmarks by $0.2\text{–}5.3\%$), accompanied by a dedicated sensitivity comparison against **true NuFIT 6.0 IC24 with SK atmospheric data** (Section 3.2, `data/revision_checks.json`), parameterized SHiP (HI-ECN3, $6\times 10^{20}$ PoT, $L\in[35,85]\text{ m}$) and FCC-ee Tera-Z ($5\times 10^{12}$ $Z$, $L_{\min}\in\{100\,\mu\text{m},1\,\text{mm}\}$, $L_{\max}=1.5\text{ m}$) detector models, chiral-EFT $^{136}\text{Xe}$/$^{76}\text{Ge}$ $0\nu\beta\beta$ amplitudes (`arXiv:2407.10560v2`, App. B), and the momentum-averaged 3+2 leptogenesis quantum kinetic equations (QKEs; cross-checked to $0.05\text{–}0.11\%$ against `ulysses 3.0.2` `EtaB_ARS_INTERP` and against `arXiv:2305.14427v2` Table 2), we establish:

1. **Exact algebraic & quantitative no-go for non-$0\nu\beta\beta$ laboratory probes of $\mathrm{Re}\,\omega$:** Verified to $60$-digit precision in `mpmath`, at $\mathrm{Im}\,\omega \gtrsim 1$ every non-$0\nu\beta\beta$ observable has $\mathrm{Re}\,\omega$ exposure suppressed by at least $e^{-2\mathrm{Im}\,\omega}$ (or $\mu e^{-2\mathrm{Im}\,\omega}$ in $U_\alpha^2, U^2$). In particular, (i) the CP-odd oscillation asymmetries $A_{ab}^{\rm LNV/LNC}(\tau)$ satisfy the exact discrete invariance $(\Delta M, \mathrm{Re}\,\omega) \mapsto (-\Delta M, \mathrm{Re}\,\omega + \pi/2)$ (so $\mathrm{sign}(\Delta M)$ cannot be separated from $\mathrm{Re}\,\omega \pmod{\pi}$), have per-event Fisher information strictly bounded by $\le 4 e^{-4\mathrm{Im}\,\omega}$, and obey a $U^2$-independent long-lived scaling $\mathrm{SNR}^2 \propto \bar M^4 m_\nu^2$, capping maximal $\mathrm{SNR}$ for $\mathrm{Im}\,\omega \ge 1$ at $\le 0.42$ (NH) / $0.34$ (IH) at FCC-ee Tera-Z ($\le 0.60/0.68$ for $\mathrm{Im}\,\omega \ge 0$) and at SHiP ($[35,85]\text{ m}$, `data/revision_checks.json`) at $\le 0.29$ (NH) / $0.47$ (IH) for $b$-tagged events ($\le 0.32/0.66$ even with optimistic $(a,b)$-tagging; $\le 0.34/0.71$ for $\mathrm{Im}\,\omega \ge 0$); (ii) 3+2 Breit–Wigner CP asymmetries $A_{\rm CP}^{\rm LNV}$ in $W^\pm \to \ell^\pm\ell^\pm jj$ and $B^\pm \to \mu^\pm\mu^\pm X$ with full propagator interference peak at $\Delta M / \Gamma_N \sim \max(\mu, e^{-2\mathrm{Im}\,\omega})$ rather than $\Gamma_N$, and remain below $\mathrm{SNR} \le 0.015$ (NH) / $0.010$ (IH) in $\mu\mu jj$ and $0.002/0.021$ in $eejj$ at HL-LHC ($\epsilon=1\%$), $\le 0.122/0.077$ in $\mu\mu jj$ and $0.013/0.166$ in $eejj$ at FCC-hh ($\epsilon=1\%$; $\le 0.432/0.273$ in $\mu\mu jj$ even for ideal $\epsilon=100\%$ at $\kappa=1$), and $\le 4.0\times 10^{-5}$ (NH) / $6.3\times 10^{-5}$ (IH) at Belle II ($5\times 10^{10}$ $B\bar B$). Thus **only $0\nu\beta\beta$ decay** (for $\bar M \lesssim 16\text{ GeV}$, dominantly IH) exposes $\mathrm{Re}\,\omega$ in the laboratory for $\mathrm{Im}\,\omega \gtrsim 1$.
2. **Disjoint $\Delta M$ resolution windows vs $0\nu\beta\beta$:** Requiring both local Cramér–Rao precision $\sigma_{\rm CR}(\Delta M)/\Delta M \le 0.2$ and global oscillation detectability $\mathrm{SNR}_{\rm osc} \ge 3$ (against both washed-out Majorana $R_{\ell\ell}=1$ and pure Dirac $\Delta M = 0$; validated with $N_{\rm MC}=500$ global+local Poisson-MLE pseudo-experiments), SHiP resolves $\Delta M \in [1.0\times 10^{-9}, 1.0\times 10^{-4}]\text{ eV}$ ($\mu \in [6.7\times 10^{-19}, 2.0\times 10^{-13}]$) for $\bar M \in [0.5, 3.0]\text{ GeV}$ ($U^2 \ge 5.6\times 10^{-9}$ IH, $1.0\times 10^{-8}$ NH; no $3\sigma+20\%$ reach at $\bar M \ge 4\text{ GeV}$), while FCC-ee Tera-Z ($L_{\min}=100\,\mu\text{m}$) resolves $\Delta M \in [5.6\times 10^{-7}, 0.1]\text{ eV}$ ($\mu \in [1.1\times 10^{-16}, 2.0\times 10^{-11}]$) for $\bar M \in [5, 45]\text{ GeV}$ (IH; up to $30\text{ GeV}$ NH; $L_{\min}=1\text{ mm}$ loses the $45\text{ GeV}$ slice). Both strips lie **8–14 orders of magnitude below** the $100\times$ improved $^{136}\text{Xe}$ $0\nu\beta\beta$ cancellation band ($\mu_c \sim 1.8\times 10^{-3}\text{–}4.7\times 10^{-2}$, $\Delta M_c \sim 1.5\text{–}233\text{ MeV}$ for $U_e^2 \sim 10^{-7}$), leaving a vast blind intermediate desert ($\sim 10^{-12} \lesssim \mu \lesssim 10^{-4}$).
3. **Genuine BAU predictability $\sigma(Y_B)/|Y_B| \le 0.5$ — two distinct mechanisms:** Properly reconstructing the symmetric-phase mass matrix $M_R = \hat M_N - \frac{1}{2}(\theta^\dagger\theta \hat M_N + \hat M_N \theta^T \theta^*)$ (whose EW-shift splitting is $\Delta M^{\rm EW} = 752.8\,\mu\text{eV}$ [IC19] / $757.1\,\mu\text{eV}$ [IC24 w/ SK] in IH and $41.68\text{ meV}$ [IC19] / $41.48\text{ meV}$ [IC24 w/ SK] in NH; note 1-loop heavy self-energy corrections scale as $\bar M^3 U^2/(4\pi v)^2 \approx 0.01\text{–}8.5\text{ meV}$ over $\bar M\in[1,3]\text{ GeV}, U^2\in[10^{-7},3\times 10^{-6}]$ and are $\mathrm{Re}\,\omega$-independent at leading order) reveals that the baryon asymmetry becomes predictable **without measuring $\mathrm{Re}\,\omega$** in the EW-shift-locked sub-window where the $\mathrm{Re}\,\omega$-independent linear-seesaw contribution $|Y_B^{(0)}|$ dominates over the $\Delta M_{\rm phys}$-proportional $\mathrm{Re}\,\omega$ term:
   - **SHiP EW-locked sub-window ($\bar M \in [0.5, 1.5]\text{ GeV}$, $\Delta M_{\rm phys} \le 10^{-4}\text{ eV}$, $U^2 \le 10^{-7}$ [IH $1.5\text{ GeV}$: $U^2 \le 3\times 10^{-8}$ under IC19, $\le 10^{-7}$ under IC24 w/ SK]; NH away from $\eta$-zeros up to $U^2 \le 3.2\times 10^{-7}$):** At representative benchmark points near $Y_B^{\rm obs} = 8.66\times 10^{-11}$, $\mathrm{Re}\,\omega$ contributes only $\sigma_{\mathrm{Re}\,\omega}(Y_B)/|Y_B| = 0.001\text{–}0.316$ (IH, zero sign flips; $0.001\text{–}0.003$ for $\Delta M \le 5\times 10^{-7}\text{ eV}$) and $0.000\text{–}0.143$ (NH $\eta=1.0$, zero sign flips). Total propagated precision reaches **$\sigma(Y_B)/|Y_B| = 0.024\text{–}0.034$ (best case) and $0.030\text{–}0.060$ (realistic $\sigma(\delta)=15^\circ$)** in IH, and **$0.022$ (best) / $0.240$ (realistic)** in NH away from $\eta$-zeros (at $\eta = 0.50$ under IC19, $\sigma(\eta)$ and $\sigma(\delta)$ drive total error to $0.93 / 6.30$ despite $\sigma_{\mathrm{Re}\,\omega} = 0.000$; under IC24 w/ SK, $\eta=0.50$ shifts away from the zero to $Y_B=-2.31\times 10^{-10}$). **By contrast, the upper-mass/high-$U^2$ corner of SHiP's oscillation strip ($\bar M = 1.5\text{ GeV}, U^2 \ge 10^{-7}$ [IH IC19] and $\bar M = 2.0\text{–}3.0\text{ GeV}, U^2 \ge 3\times 10^{-7}$) fails into strong washout** ($|Y_B|\sim 10^{-16}\text{–}10^{-13}$) with $\sigma_{\mathrm{Re}\,\omega} = 0.61\text{–}1.59$ and frequent sign flips (Section 3.2, `data/revision_checks.json`).
   - **IH $100\times$ $0\nu\beta\beta$ non-observation cancellation band ($T_{1/2}^{0\nu}(^{136}\text{Xe}) > 3.8\times 10^{28}\text{ y}$, $\bar M \in [0.75, 1.0]\text{ GeV}$, $U^2 = 10^{-7}$, $\mu_c \in [3.5, 5.4]\times 10^{-3}$, $\Delta M_c = 2.7\text{–}5.4\text{ MeV}$):** Non-observation pins $\lambda \approx 0$ unimodally ($|\lambda| \le 10.7^\circ\text{–}11.1^\circ$ at $\eta=1.35$), giving $Y_B = (1.3\text{–}1.4)\times 10^{-10}$ [IC19] / $(0.95\text{–}1.24)\times 10^{-10}$ [IC24 w/ SK] with **$\sigma(Y_B)/|Y_B| = 0.16\text{–}0.23$ (best) / $0.25\text{–}0.27$ (realistic)** under IC19 and **$0.16\text{–}0.26$ (best) / $0.37\text{–}0.44$ (realistic)** under IC24 w/ SK (both strictly $\le 0.5$!). At $U^2 = 3\times 10^{-7}$ ($\bar M = 1.0\text{ GeV}$), best case is $0.116$ but realistic $\sigma(\delta)=15^\circ$ degrades to $1.01$. Conversely, a $T_{1/2}^{0\nu}=10^{28}\text{ y}$ *detection* introduces a two-fold $\lambda \to -\lambda$ degeneracy splitting $Y_B$ by **$43\%\text{–}83\%$** at $\bar M = 0.75\text{–}2.0\text{ GeV}$ and **flipping its sign** ($200\%$) at $\bar M = 5.0\text{ GeV}$.
   - **FCC-ee Tera-Z oscillation strip ($\bar M \ge 14\text{ GeV}$, $U^2 \ge 10^{-8}$) and the entire desert ($10^{-12}\lesssim \mu\lesssim 10^{-4}$):** **BLIND** to the BAU (both magnitude and sign, $\sigma_{\mathrm{Re}\,\omega} \ge 0.715$, flipping sign across $\mathrm{Re}\,\omega \in [0,\pi)$). Notably, at $\bar M = 14\text{ GeV}, U^2 = 10^{-8}$ (NH), strong washout suppresses the $\mathrm{Re}\,\omega$-independent floor to $Y_B^{(0)}\approx 10^{-16}$ so the linear $\mu$-term $Y_B \simeq \pm 6.06\,\mu\,\sin(2\mathrm{Re}\,\omega)$ dominates by $10^2\text{–}10^5\times$ even for $\Delta M_{\rm phys} \ll \Delta M^{\rm EW}$. (At ultra-low $U^2 = 5.6\times 10^{-9}, \Delta M = 1.8\times 10^{-6}\text{ eV}$ in IH, $\sigma_{\mathrm{Re}\,\omega} = 0.025$ with no sign flip, though $|Y_B|\approx 2.3\times 10^{-15}$ is far below $Y_B^{\rm obs}$.) For NH, $0\nu\beta\beta$ cannot close the loop even at $100\times$ sensitivity (requires $\gtrsim 10^3\times$).

### Summary Regime Map (Minimal 3+2, $m_{\rm lightest} = 0$)

| Regime | $\bar M$ [GeV] | $\mu = \Delta M/\bar M$ | $\Delta M$ probe | $\mathrm{Re}\,\omega$ probe | Ordering | $\sigma(Y_B)/|Y_B| \le 0.5$? |
|---|---|---|---|---|---|---|
| SHiP EW-locked sub-window | $0.5\text{–}1.5$ ($U^2\le 10^{-7}$*) | $10^{-18}\text{–}2\times 10^{-13}$ | SHiP $\tau$-osc. ($20\%, 3\sigma$) | None needed ($\sigma_{\mathrm{Re}\,\omega}\le 0.32$) | IH & NH | **Yes** (IH $2.4\text{–}6.0\%$; NH $2.2\text{–}24\%$ away from $\eta$-zeros) |
| SHiP high-$M$/high-$U^2$ corner | $1.5$ ($U^2\ge 10^{-7}$*)–$3.0$ ($U^2\ge 3\times 10^{-7}$) | $10^{-15}\text{–}10^{-13}$ | SHiP $\tau$-osc. ($20\%, 3\sigma$) | Blind (washout) | IH & NH | **No** ($\sigma_{\mathrm{Re}\,\omega}=0.61\text{–}1.59$, sign flips) |
| FCC-ee osc. window ($\bar M\ge 14, U^2\ge 10^{-8}$) | $14\text{–}45$ | $10^{-16}\text{–}10^{-11}$ | FCC-ee $\tau$-osc. ($L_{\min}=100\,\mu\text{m}$) | Blind (max $\mathrm{SNR}\le 0.42$) | IH & NH | **No** ($\sigma_{\mathrm{Re}\,\omega}\ge 0.715$, sign flips; *see note for IH $5.6\times 10^{-9}$*) |
| Blind intermediate desert | $0.5\text{–}70$ | $10^{-12}\text{–}10^{-4}$ | Blind (washed out / unresolved) | Blind (except tiny $0\nu\beta\beta$ tail) | IH & NH | **No** (magnitude & sign blind) |
| $0\nu\beta\beta$ $100\times$ cancellation | $0.75\text{–}1.0$ ($U^2\sim 10^{-7}$) | $(3.5\text{–}5.4)\times 10^{-3}$ | $0\nu\beta\beta$ (+ kinematic $\Delta M_c=2.7\text{–}5.4\text{ MeV}$) | $0\nu\beta\beta$ pins $\lambda\approx 0$ ($\le 11^\circ$) | **IH only** | **Yes** (IC19: $16\text{–}23\%$ / $25\text{–}27\%$; IC24: $16\text{–}26\%$ / $37\text{–}44\%$) |
| $0\nu\beta\beta$ $100\times$ cancellation | $2.0\text{–}5.0$ ($U^2\sim 3\times 10^{-7}$) | $(0.4\text{–}1.0)\times 10^{-2}$ | $0\nu\beta\beta$ (+ kinematic) | $0\nu\beta\beta$ pins $\lambda\approx 0$ | IH only | Best $11\%$ at $2\text{ GeV}$, **No** realistic ($\sigma_\delta$) |
| $0\nu\beta\beta$ detection ($10^{28}\text{ y}$) | $0.75\text{–}5.0$ | $\sim 10^{-3}\text{–}10^{-2}$ | Kinematic ($\sigma_{\Delta M}/\Delta M=10\%$) | 2-fold $\lambda\to -\lambda$ | IH | **No** ($43\text{–}200\%$ discrete split; sign flip at $5\text{ GeV}$) |
| NH $0\nu\beta\beta$ ($100\times$) | All | All | — | Below sensitivity (needs $\sim 10^3\times$) | NH | **No** |

*(*IH $1.5\text{ GeV}$ crosses $\sigma_{\mathrm{Re}\,\omega}=0.5$ between $U^2=3\times 10^{-8}$ [`0.276`] and $10^{-7}$ [`0.611` IC19 / `0.465` IC24] at $\Delta M=10^{-4}\text{ eV}$; NH $\eta=1.0$ stays $\le 0.143$ up to $U^2=3.2\times 10^{-7}$ for $\bar M\le 1.5\text{ GeV}$. At IH $\bar M=14\text{ GeV}, U^2=5.6\times 10^{-9}, \Delta M=1.8\times 10^{-6}\text{ eV}$, $\sigma_{\mathrm{Re}\,\omega}=0.025$ with $|Y_B|\approx 2.3\times 10^{-15}$. For $\bar M \in [5, 8]\text{ GeV}$ at smaller $U^2 \sim 10^{-8}$, $\sigma_{\mathrm{Re}\,\omega}$ crosses $0.5$ around $\Delta M_{\rm phys} \sim 10^{-4}\text{ eV}$ (IH) and $7\times 10^{-4}\text{ eV}$ (NH); see Section 3.3.)*

---

## 1. Exact Algebraic Observability Audit (`audit_algebra.py`, `hnl_rates.py`, `bb_inversion.py`)

### 1.1 Casas–Ibarra Decomposition, Discrete Symmetries, and $e^{-2\mathrm{Im}\,\omega}$ Suppression

Using the `arXiv:2407.10560v2` Eq. (2.23) Casas–Ibarra convention $\theta = i U_\nu \sqrt{m_\nu^d}\,\mathcal{R}\,(M^d)^{-1/2}$ with $M_4 = \bar M(1-\mu/2)$, $M_5 = \bar M(1+\mu/2)$, $\omega = x + i y$ ($x = \mathrm{Re}\,\omega$, $y = \mathrm{Im}\,\omega$), $\xi=+1$, and $(a_1,a_2) = (2,3)$ for NH ($m_1=0$) or $(1,2)$ for IH ($m_3=0$), define the complex flavor vectors:
$$z_\alpha \equiv (U_\nu)_{\alpha a_1}\sqrt{m_{a_1}} - i\,(U_\nu)_{\alpha a_2}\sqrt{m_{a_2}}, \qquad w_\alpha \equiv (U_\nu)_{\alpha a_1}\sqrt{m_{a_1}} + i\,(U_\nu)_{\alpha a_2}\sqrt{m_{a_2}}.$$
Since $\cos(x+iy)=\tfrac{1}{2}(e^{y-ix}+e^{-y+ix})$ and $\sin(x+iy)=\tfrac{i}{2}(e^{y-ix}-e^{-y+ix})$, the exact mixing matrix elements are
$$\theta_{\alpha 4} = \frac{i}{2\sqrt{M_4}}\left(e^{y-ix} z_\alpha + e^{-y+ix} w_\alpha\right), \qquad \theta_{\alpha 5} = -\frac{1}{2\sqrt{M_5}}\left(e^{y-ix} z_\alpha - e^{-y+ix} w_\alpha\right).$$
With $z^\dagger z = w^\dagger w = m_{a_1}+m_{a_2}$ and $w^\dagger z = m_{a_1}-m_{a_2}$, the exact squared mixings follow immediately (matching `2407.10560v2` Eqs. (2.42)–(2.45)):
$$U^2 = \frac{(m_{a_1}+m_{a_2})\cosh(2y) + \frac{\mu}{2}(m_{a_1}-m_{a_2})\cos(2x)}{\bar M(1-\mu^2/4)}, \qquad U_{4,5}^2 = \frac{(m_{a_1}+m_{a_2})\cosh(2y) \pm (m_{a_1}-m_{a_2})\cos(2x)}{2\bar M(1\mp\mu/2)},$$
$$U_{\alpha 4,5}^2 = \frac{e^{2y}|z_\alpha|^2 + e^{-2y}|w_\alpha|^2 \pm 2\,\mathrm{Re}(e^{-2ix} w_\alpha^* z_\alpha)}{4 M_{4,5}}, \qquad U_\alpha^2 = \frac{e^{2y}|z_\alpha|^2 + e^{-2y}|w_\alpha|^2 + \mu\,\mathrm{Re}(e^{-2ix} w_\alpha^* z_\alpha)}{2\bar M(1-\mu^2/4)}.$$
Thus for $y \gtrsim 1, \mu \ll 1$, the $\mathrm{Re}\,\omega$-dependent fractional variation is suppressed by $2 e^{-2y}$ in $U_{\alpha 4}^2 / U_{\alpha 5}^2$, by $2\frac{|m_{a_1}-m_{a_2}|}{m_{a_1}+m_{a_2}}e^{-2y}$ in $U_4^2, U_5^2$ (extra factor $\sim 0.0075$ in IH), and by $\mu e^{-2y}$ in $U_\alpha^2$ and $U^2$.

**Exact discrete symmetries** (all checked to 60 digits in `mpmath` in `.tmp/PC-011682/audit_algebra.json`):
1. $\omega \to \omega + \pi$ sends $\theta \to -\theta$ (unphysical global sign; physical period of $\mathrm{Re}\,\omega$ is $\pi$).
2. $(\omega, \mu) \to (\omega + \pi/2, -\mu)$ maps $(\theta_{\alpha 4}, \theta_{\alpha 5}) \to (-\theta_{\alpha 5}, +\theta_{\alpha 4})$, leaving all physical observables invariant. Hence $(\mu > 0, \mathrm{Re}\,\omega \in [0,\pi))$ covers the full parameter space, and **no observable can distinguish $\mathrm{sign}(\Delta M)$ independently of $\mathrm{Re}\,\omega \pmod{\pi}$**.
3. $\xi = -1$ satisfies $\theta(\omega, \xi=-1) = \theta(-\omega, \xi=+1)\,\mathrm{diag}(1,-1)$ (redundant with $\omega \in \mathbb{C}$).

### 1.2 Time-Resolved Oscillations and CP-Odd Asymmetry $A_{ab}^{\rm LNV/LNC}(\tau)$

For equal decay widths $\Gamma_4=\Gamma_5=\bar\Gamma$, define $c_a \equiv 2\,\mathrm{Im}(e^{2ix} z_a^* w_a)/|z_a|^2$. The coherent flavor-to-flavor probabilities satisfy:
$$P_{ab}^{\rm LNV}(\tau) + \bar P_{ab}^{\rm LNV}(\tau) = 2 e^{-\bar\Gamma\tau}\left[|\theta_{a4}\theta_{b4}|^2 + |\theta_{a5}\theta_{b5}|^2 + 2\,\mathrm{Re}(\theta_{a4}\theta_{b4}\theta_{a5}^*\theta_{b5}^*)\cos(\Delta M\tau)\right],$$
$$P_{ab}^{\rm LNV}(\tau) - \bar P_{ab}^{\rm LNV}(\tau) = -4 e^{-\bar\Gamma\tau}\,\mathrm{Im}(\theta_{a4}\theta_{b4}\theta_{a5}^*\theta_{b5}^*)\sin(\Delta M\tau).$$
Expanding for $y \gtrsim 1, \mu \ll 1$ gives the **exact leading CP-odd asymmetries**:
$$A_{ab}^{\rm LNV}(\tau) \equiv \frac{P_{ab}^{\rm LNV}-\bar P_{ab}^{\rm LNV}}{P_{ab}^{\rm LNV}+\bar P_{ab}^{\rm LNV}} = +\cot\!\left(\frac{\Delta M\tau}{2}\right) e^{-2y}(c_a + c_b) + \mathcal{O}(\mu^2, e^{-4y}),$$
$$A_{ab}^{\rm LNC}(\tau) \equiv \frac{P_{ab}^{\rm LNC}-\bar P_{ab}^{\rm LNC}}{P_{ab}^{\rm LNC}+\bar P_{ab}^{\rm LNC}} = -\tan\!\left(\frac{\Delta M\tau}{2}\right) e^{-2y}(c_a - c_b) + \mathcal{O}(\mu^2, e^{-4y}),$$
with $A_{aa}^{\rm LNC}(\tau) \equiv 0$ identically by CPT.
- **No-go at $\mathcal{O}(1)$:** At leading order in $e^{-2y}$, both $P_{ab}^{\rm LNV/LNC}(\tau)$ and $A_{ab}^{\rm LNV/LNC}(\tau)$ are blind to $\mathrm{Re}\,\omega$ and even in $\Delta M$.
- **Exact structure at $\mathcal{O}(e^{-2y})$:** $A_{ab}^{\rm LNV/LNC}(\tau)$ exposes only the product $\mathrm{sign}(\Delta M)\cdot(c_a \pm c_b)$ via $\sin(\Delta M\tau)$. Although $\cot(\Delta M\tau/2)$ peaks near $\Delta M\tau \sim \max(\mu, e^{-2y})$, the rate $P+\bar P$ vanishes as $\sin^2(\Delta M\tau/2)$ there, so the per-event Fisher information over all $(a,b)$ events satisfies $\mathcal{I}_{\rm per\ evt} \propto \frac{(P-\bar P)^2}{P+\bar P} \le 4 e^{-4y}(c_a+c_b)^2$. Note also that in $f_b |w_b/z_b|^2 = |w_b|^2 / \sum_c |z_c|^2$, any $|z_e| \to 0$ enhancement in NH cancels exactly against the production/decay fraction $f_e$.
- **$U^2$-cancellation theorem (long-lived regime):** For $L_{\max} \ll \beta\gamma c\tau_N$ at FCC-ee ($Z \to \nu N$), $N_{\rm det} \propto U^2 P_{\rm decay} \propto \bar M^6 U^4$, while $A_{ab}^2 \propto e^{-4y} \propto m_\nu^2/(\bar M^2 U^4)$, yielding $\mathrm{SNR}^2 \propto \bar M^4 m_\nu^2$, **independent of $U^2$**. Verified to $0.03\%$ across $U^2 \in [3\times 10^{-10}, 3\times 10^{-8}]$ at $\bar M = 14\text{ GeV}$ (`NH`: $5.813\to 5.829\times 10^{-31}$; `IH`: $2.206\to 2.274\times 10^{-29}$ in `.tmp/PC-011682/audit_algebra.json`).

### 1.3 Exact 3+2 Breit–Wigner CP Asymmetry in $W$ and Meson Decays

Evaluating the coherent propagator overlap $\mathcal{I}_{45}/\mathcal{I}_{44} = i\bar\Gamma/(\Delta M + i\bar\Gamma)$ in terms of $\kappa \equiv \Delta M/\bar\Gamma$ (comparing `arXiv:2610.24063v1` Eq. (2) and `arXiv:2011.03686`, where the additional $W$-frame factor $r(r+2)/[r^2\kappa^2+1]$ comes from the lab-frame time integral $\Delta E = r\Delta M$, $r=M_N/M_W$) with full interference kept in the denominator gives:
$$A_{\rm CP}^{\rm LNV}(a,b) = \frac{-2\,\mathrm{Im}(t_4 t_5^*)\,\frac{\kappa}{\kappa^2+1}}{|t_4|^2 + |t_5|^2 + 2\,\mathrm{Re}(t_4 t_5^*)\,\frac{1}{\kappa^2+1}} \simeq +\frac{e^{-2y}(c_a + c_b)}{\kappa} \quad (\max(\mu, e^{-2y}) \ll \kappa),$$
where $t_i = \theta_{ai}\theta_{bi}$. Because $|t_4|^2+|t_5|^2+2\,\mathrm{Re}(t_4 t_5^*)/(\kappa^2+1) \propto \kappa^2/(\kappa^2+1)$ for $\kappa \gg \max(\mu,e^{-2y})$, the true maximum of $\mathrm{SNR}^2/\text{incoh. evt}$ occurs at $\kappa \sim \max(\mu, e^{-2y})$ (where $A_{\rm CP}$ reaches $\mathcal{O}(0.2)$ at the price of a $10^{-4}$ rate suppression), **not** at $\kappa = 1$ (where $A_{\rm CP} \approx 1.8\times 10^{-3}$ NH / $2.4\times 10^{-3}$ IH at $\bar M=20\text{ GeV}, y=3.0$). In all cases, $\mathrm{SNR}^2 \le N_{\rm incoh}\cdot \min(1, 4 e^{-4y}(c_a+c_b)^2)$. Unlike the 3-RHN scenario of `2610.24063v1` (where $N_3$ lifts the $e^{-2y}$ suppression), minimal 3+2 cannot produce an observable Breit–Wigner CP asymmetry.

### 1.4 60-Digit `mpmath` Verification Table

| Identity / Check (`.tmp/PC-011682/audit_algebra.json`, `dps=60`) | Max Error |
|---|---|
| Exact $(z_\alpha, w_\alpha)$ decomposition of $\theta_{\alpha 4}, \theta_{\alpha 5}$ | $2.77\times 10^{-61}$ |
| Seesaw sum rule $\theta M_N \theta^T = -U_\nu m_\nu^d U_\nu^T$ | $8.51\times 10^{-58}$ |
| Discrete symmetries: $\omega\to\omega+\pi$, $(\omega+\pi/2,-\mu)$, $\xi=-1$ | $4.36\times 10^{-61},\ 3.08\times 10^{-61},\ 0.0$ |
| Exact $U^2, U_4^2, U_5^2, U_{\alpha 4}^2, U_{\alpha 5}^2, U_\alpha^2$ formulas | $4.27\times 10^{-61}$ |
| Closed-form $P_{ab}^{\rm LNV}(\tau)\pm\bar P_{ab}^{\rm LNV}(\tau)$, $\Delta M$-evenness, CPT $A_{aa}^{\rm LNC}=0$ | $4.35\times 10^{-61},\ 3.26\times 10^{-61},\ 0.0$ |
| Leading $A_{\mu\mu}^{\rm LNV}(\tau=1/\Delta M)$ vs exact at $y=5.0$ (NH / IH) | $9.36\times 10^{-8}\ /\ 9.79\times 10^{-7}$ |
| Exact 3+2 Breit–Wigner formula (abs. err.) | $4.87\times 10^{-60}$ |
| `2407.10560v2` Eqs. (C.1)–(C.2) / Eq. (5.4) (`-` sign) / $\lambda\to -\lambda$ degeneracy ($M=5\text{ GeV}$) | $9.6\times 10^{-62}\ /\ 8.6\times 10^{-10}\ /\ 8.7\times 10^{-62}$ |

### 1.5 Quantitative $\mathrm{SNR}$ Ceilings for $\mathrm{Re}\,\omega$ (Non-$0\nu\beta\beta$ Probes, $\mathrm{Im}\,\omega \ge 1$)

From `hnl_rates.py` (`hnl_ceilings.json`), `extra_ceilings.json`, and `revision_checks.py` (`data/revision_checks.json`):

| Probe | Ordering | Peak $\bar M$ [GeV] | Optimal $U^2$ ($\mathrm{Im}\,\omega$) | $N_{\rm evt}$ | Max SNR on $\mathrm{Re}\,\omega$ |
|---|---|---|---|---|---|
| SHiP $A_{ab}^{\rm LNV}(\tau)$ ($6\times 10^{20}$ PoT, $[35,85]\text{ m}$, $\mathrm{Im}\,\omega\ge 1$) | NH / IH | $1.5$ | $(1.58/2.51)\times 10^{-10}$ ($1.04/1.00$) | $0.54 / 3.05$ | $0.294 / 0.470$ $b$-tag ($0.322 / 0.664$ $(a,b)$-tag) |
| SHiP $A_{ab}^{\rm LNV}(\tau)$ ($6\times 10^{20}$ PoT, $[35,85]\text{ m}$, $\mathrm{Im}\,\omega\ge 0$) | NH / IH | $1.5$ | $(0.79/0.79\text{–}1.26)\times 10^{-10}$ ($0.66/0.31\text{–}0.63$) | $0.14 / 0.31\text{–}0.77$ | $0.310 / 0.553$ $b$-tag ($0.339 / 0.705$ $(a,b)$-tag) |
| FCC-ee $A_{ab}^{\rm LNV}(\tau)$ ($5\times 10^{12}$ $Z$, fine $\eta$, $\mathrm{Im}\,\omega\ge 1$) | NH / IH | $45$ | $(5.6/10)\times 10^{-12}$ ($1.07/1.10$) | $1.26 / 2.34$ | $0.419\ /\ 0.342$ |
| FCC-ee $A_{ab}^{\rm LNV}(\tau)$ ($5\times 10^{12}$ $Z$, $\mathrm{Im}\,\omega\ge 0$) | NH / IH | $50$ | $(2.0/2.5)\times 10^{-12}$ ($0.56/0.36$) | $0.36 / 0.48$ | $0.603\ /\ 0.684$ |
| HL-LHC $W^\pm\to \mu^\pm\mu^\pm jj$ ($3\text{ ab}^{-1}, \epsilon=1\%$) | NH / IH | $40$ | $(6.3/10)\times 10^{-12}$ ($1.07/1.03$) | $2.6\times 10^{-4} / 1.1\times 10^{-4}$ | $0.015\ /\ 0.010$ ($ee$: $0.002/0.021$) |
| FCC-hh $W^\pm\to \mu^\pm\mu^\pm jj$ ($30\text{ ab}^{-1}, \epsilon=1\%$) | NH / IH | $40$ | $(6.3/10)\times 10^{-12}$ ($1.07/1.03$) | $0.017 / 0.007$ | $0.122\ /\ 0.077$ ($\epsilon=1,\kappa=1$: $0.432/0.273$; $ee$ $\epsilon=1\%$: $0.013/0.166$) |
| Belle II $B^\pm\to\mu^\pm\mu^\pm X$ ($5\times 10^{10}$ $B\bar B$) | NH / IH | $3.0\text{–}4.0$ | $(1.3/7.9)\times 10^{-10}$ ($1.42/1.93$) | $2\times 10^{-9}/5\times 10^{-9}$ | $4.0\times 10^{-5}\ /\ 6.3\times 10^{-5}$ |

*(SHiP $[5,55]\text{ m}$ agrees with $[35,85]\text{ m}$ to $<10^{-5}$ because $L_{\rm dec}\gg 85\text{ m}$; `hnl_ceilings.json['ship_Aab_tau']` is unused/empty, superseded by `revision_checks.json['ship_Aab_tau_ceilings']`.)*

### 1.6 $0\nu\beta\beta$ Inversion, NME Shift, and Two-Isotope Conditioning (`bb_inversion.py`)

Using `2407.10560v2` App. B amplitudes for $^{136}\text{Xe}$ ($G_{01}=1.4\times 10^{-14}\text{ y}^{-1}$, $T_{1/2}^{\rm curr}=3.8\times 10^{26}\text{ y}$, $100\times$: $3.8\times 10^{28}\text{ y} \Leftrightarrow |\bar m_{\beta\beta}| < 3.7\text{ meV}$, $1000\times$: $3.8\times 10^{29}\text{ y} \Leftrightarrow 1.2\text{ meV}$) and $^{76}\text{Ge}$ ($G_{01}=2.2\times 10^{-15}\text{ y}^{-1}$), NuFIT 6.0 active masses span $|m_{\beta\beta}| \in [18.30, 48.48]\text{ meV}$ (IH) and $[1.50, 3.71]\text{ meV}$ (NH):
- **IH $100\times$ allowed band** (matching `2407.10560v2` Fig. 3): $\mu U_e^2 \in [1.26, 4.84]\times 10^{-10}$ ($0.5\text{ GeV}$), $[3.48, 12.6]\times 10^{-10}$ ($1.0\text{ GeV}$), $[7.46, 26.8]\times 10^{-10}$ ($2.0\text{ GeV}$), $[2.04, 7.28]\times 10^{-9}$ ($5.0\text{ GeV}$), $[6.10, 21.8]\times 10^{-9}$ ($14\text{ GeV}$). The radiative naturalness ceiling Eq. (5.5) ($\mu U_e^2 < 1.39\times 10^{-8}$ at $14\text{ GeV}$, $< 5.96\times 10^{-9}$ at $20\text{ GeV}$) cuts off the HNL cancellation window at $\bar M \approx 16\text{ GeV}$.
- **Phase & splitting in cancellation band** (`2407.10560v2` Eqs. (5.7)–(5.9)): Evaluation at the midpoint active mass $|m_{\beta\beta}|=33.4\text{ meV}$ and $U_e^2 = 10^{-7}$ gives $|\lambda|_{\max} = 7.7^\circ$ ($0.5\text{ GeV}$), $6.6^\circ$ ($1.0\text{ GeV}$), and $6.4^\circ$ ($\ge 2\text{ GeV}$), pinning $\mathrm{Re}\,\omega$ unimodally to $\pm 3.2^\circ\text{–}3.9^\circ$ (no $\lambda\to -\lambda$ split when $|\bar m_{\beta\beta}|\to 0$), while $\mu_c(U_e^2=10^{-7}) = 3.05\times 10^{-3}$ ($1.53\text{ MeV}$ at $0.5\text{ GeV}$), $8.05\times 10^{-3}$ ($8.05\text{ MeV}$ at $1.0\text{ GeV}$), $1.71\times 10^{-2}$ ($34.2\text{ MeV}$ at $2.0\text{ GeV}$), and $4.66\times 10^{-2}$ ($233\text{ MeV}$ at $5.0\text{ GeV}$). *(Reconciling with Section 0 / `bau_final.json` at $\eta=1.35$, $U^2=10^{-7}$: there $|m_{\beta\beta}|=20.77\text{ meV}$ and $f_e=0.928$, giving $|\lambda|_{\max}=10.67^\circ$ and $\mu_c=5.39\times 10^{-3}$ at $1.0\text{ GeV}$, verified in `data/revision_checks.json['bb_reconciliation_1GeV']`.)* Varying $\mathcal{M}(0)\in[2.0,3.5]$ and $g_1^{\pi\pi}\in[0.17,0.36]$ shifts $\mu_c$ by $\pm 12\%$ ($0.5\text{ GeV}$), $\pm 5\%$ ($1.0\text{ GeV}$), $\pm 1\%$ ($1.5\text{ GeV}$), and $\pm 21\%$ ($\bar M \ge 2\text{ GeV}$).
- **NH $1000\times$:** A lower bound on $\mu U_e^2$ first appears at $1000\times$ ($3.8\times 10^{29}\text{ y}$), e.g. $[6.90\times 10^{-12}, 1.19\times 10^{-10}]$ at $1.0\text{ GeV}$ with $|\lambda|_{\max}=27.8^\circ$; at $100\times$, NH gives only an upper bound.
- **Two-isotope ($^{136}\text{Xe}$ vs $^{76}\text{Ge}$) conditioning:** The ratio $r_{\rm iso}(\bar M) = c_2/c_1$ differs by $14.2\%$ ($0.5\text{ GeV}$), $12.8\%$ ($1.0\text{ GeV}$), and $6.9\%$ ($\bar M \ge 2\text{ GeV}$). Because the $\pm 21\%$ NME shift at $\bar M \ge 2\text{ GeV}$ exceeds the $6.9\%$ isotope lever arm, combining $^{136}\text{Xe}$ and $^{76}\text{Ge}$ cannot break $(\mu, \lambda)$ without independent $\Delta M$ measurement or sub-$5\%$ NMEs.

---

## 2. Quantitative $\Delta M$ Fisher and Poisson-MLE Sensitivity Maps (`osc_fisher_mle.py`)

### 2.1 Setup, Unbinned Phase Damping, Limits, and `2308.07297v1` Benchmark

Using proper time $x = c\tau = L/(\beta\gamma)$ with $\beta\gamma = p/\bar M$, the exact Gaussian proper-time resolution variance is
$$\sigma_x^2(x; p) = \left(\frac{\sigma_L}{p/\bar M}\right)^2 + \left(x\,\frac{\sigma_p}{p}\right)^2.$$
We evaluate both binned templates and the **unbinned-equivalent Fisher information** with exact Gaussian phase damping $A(x) = D\cos(\Delta M x/\hbar c)\exp[-\frac{1}{2}(\Delta M\sigma_x/\hbar c)^2]$ (eliminating artificial histogram Nyquist washout), plus global Poisson KL detection significances $\mathrm{SNR}_{\rm Maj}$ (vs $A=0$, $R_{\ell\ell}=1$) and $\mathrm{SNR}_{\rm Dir}$ (vs $\Delta M=0$). A point $(\bar M, U^2, \Delta M)$ is classified as **$\Delta M$-resolved** iff $\sigma_{\rm CR}(\Delta M)/\Delta M \le 0.2$, $\mathrm{SNR}_{\rm Maj} \ge 3$, and $\mathrm{SNR}_{\rm Dir} \ge 3$.

- **Decay width & yield calibration:** At the `2308.07297v1` Table 1 benchmark ($\bar M=14\text{ GeV}$, $|\theta_\mu|^2=9\times 10^{-8}$, $N_Z=5\times 10^{12}$), `hnl_rates.py` gives $\Gamma_N = 26.53\,\mu\text{eV}$ ($24.91\,\mu\text{eV}$ tree-level vs $22.6\,\mu\text{eV}$ MadGraph in `2308.07297v1`, $10\text{–}17\%$ match including 2-loop QCD), $\mathrm{BR}(N\to\mu jj)=0.513$, and $N(\mu jj)=29{,}691$ (vs $29{,}700$ in `2308.07297v1`). For BM1–BM4 ($L\in[0.4\text{ mm}, 1\text{ m}]$, $\sigma_L=20\,\mu\text{m}$, $\sigma_p/p=0.1\%$), we obtain $\sigma_{\rm CR}/\Delta M$ (2D angle / $A_{\rm FB}$): BM1 ($10\,\mu\text{eV}$): $0.110/0.127$; BM2 ($82.7\,\mu\text{eV}$): $0.0145/0.0168$; BM3 ($743\,\mu\text{eV}$): $0.00229/0.00265$; BM4 ($42.3\text{ meV}$): $6.0\times 10^{-5}/6.9\times 10^{-5}$ (confirming the $\sqrt{4/3}=1.155$ optimal 2D angular gain over hemisphere $A_{\rm FB}$).
- **Mandatory limits:** $\Delta M \to 0$ gives $P_{\rm LNV}=0.000, P_{\rm LNC}=1.000$ (Dirac), unitarity $|\sum P - 1|=1.54\times 10^{-5}$ (residual from $3\sigma$ Gaussian tail outside histogram range); $\Delta M=10\text{ meV}$ gives $P_{\rm LNV}=0.4991, P_{\rm LNC}=0.5009, R_{\ell\ell}=0.9964$ (Majorana).

### 2.2 SHiP & FCC-ee Tera-Z 20% + $3\sigma$ Resolvable Windows (IH; NH in parentheses)

**SHiP baseline** ($6\times 10^{20}$ PoT, $L\in[35,85]\text{ m}$, $\sigma_L=0.2\text{ m}$ unreconstructed target vertex, $\sigma_p/p=1\%$, $D=0.4$ from `1912.05520` $a\approx 0.70$, log-normal $\langle p_N\rangle = 30\text{ GeV}$ for $M\le 1.9\text{ GeV}$ and $40\text{ GeV}$ above, $\mathrm{BR}_{\rm rec}=0.10/0.05$):

| $\bar M$ [GeV] | $U^2$ range (IH) | $\Delta M$ [eV] (IH) | $\mu = \Delta M/\bar M$ (IH) | Best $\sigma_{\rm CR}/\Delta M$ (IH / NH) |
|---|---|---|---|---|
| $0.50$ | $[1.0\times 10^{-7}, 3.2\times 10^{-6}]$ | $[1.8\times 10^{-8}, 1.0\times 10^{-4}]$ | $[3.6\times 10^{-17}, 2.0\times 10^{-13}]$ | $1.56\times 10^{-4}\ /\ 2.44\times 10^{-4}$ |
| $0.75$ | $[3.2\times 10^{-8}, 3.2\times 10^{-6}]$ | $[5.6\times 10^{-9}, 1.0\times 10^{-4}]$ | $[7.5\times 10^{-18}, 1.3\times 10^{-13}]$ | $6.13\times 10^{-5}\ /\ 9.26\times 10^{-5}$ |
| $1.00$ | $[1.8\times 10^{-8}, 3.2\times 10^{-6}]$ | $[3.2\times 10^{-9}, 1.0\times 10^{-4}]$ | $[3.2\times 10^{-18}, 1.0\times 10^{-13}]$ | $3.31\times 10^{-5}\ /\ 4.92\times 10^{-5}$ |
| $1.50$ | $[5.6\times 10^{-9}, 3.2\times 10^{-6}]$ | $[1.0\times 10^{-9}, 1.0\times 10^{-4}]$ | $[6.7\times 10^{-19}, 6.7\times 10^{-14}]$ | $1.07\times 10^{-5}\ /\ 1.57\times 10^{-5}$ |
| $2.00$ | $[3.2\times 10^{-7}, 3.2\times 10^{-6}]$ | $[1.0\times 10^{-8}, 1.8\times 10^{-5}]$ | $[5.0\times 10^{-18}, 8.9\times 10^{-15}]$ | $7.60\times 10^{-4}\ /\ 1.07\times 10^{-3}$ |
| $3.00$ | $[5.6\times 10^{-7}, 3.2\times 10^{-6}]$ | $[3.2\times 10^{-8}, 5.6\times 10^{-6}]$ | $[1.1\times 10^{-17}, 1.9\times 10^{-15}]$ | $4.01\times 10^{-3}\ /\ 4.69\times 10^{-3}$ |
| $4.0\text{–}4.8$ | None | None | None | — / — |

**SHiP sensitivity variations** at $\bar M=1.0\text{ GeV}, U^2=3\times 10^{-8}$ (IH, $N_{\rm exp}=528$ at baseline; `supplement_checks.json`):
- $N_{\rm pot}$: $2\times 10^{20}$ ($N=176$): $[5.6\times 10^{-8}, 1.8\times 10^{-6}]\text{ eV}$ vs $6\times 10^{20}$ ($N=528$): $[3.2\times 10^{-8}, 5.6\times 10^{-6}]\text{ eV}$.
- $[L_{\min}, L_{\max}]$: $[5,55]\text{ m}$: $[5.6\times 10^{-8}, 1.0\times 10^{-5}]\text{ eV}$; $[35,85]$ & $[50,100]\text{ m}$: $[3.2\times 10^{-8}, 5.6\times 10^{-6}]\text{ eV}$.
- $\sigma_L$: $0.01, 0.2, 0.5\text{ m}$: identical $[3.2\times 10^{-8}, 5.6\times 10^{-6}]\text{ eV}$ (**$\sigma_p/p$ dominates over target-length uncertainty**).
- $\sigma_p/p$: $0.5\%\to [3.2\times 10^{-8}, 1.0\times 10^{-5}]$; $1\%\to [3.2\times 10^{-8}, 5.6\times 10^{-6}]$; $2\%\to [3.2\times 10^{-8}, 3.2\times 10^{-6}]$; $5\%\to [3.2\times 10^{-8}, 1.0\times 10^{-6}]\text{ eV}$.
- $D$: $0.2\to [1.8\times 10^{-7}, 1.0\times 10^{-6}]$; $0.4\to [3.2\times 10^{-8}, 5.6\times 10^{-6}]$; $0.6\to [3.2\times 10^{-8}, 1.0\times 10^{-5}]$; $1.0\to [1.0\times 10^{-8}, 1.8\times 10^{-5}]\text{ eV}$.
- $\langle p_N\rangle$: $15\text{ GeV}$ ($N=908$): $[1.8\times 10^{-8}, 5.6\times 10^{-6}]$; $30\text{ GeV}$ ($528$): $[3.2\times 10^{-8}, 5.6\times 10^{-6}]$; $50\text{ GeV}$ ($326$): $[5.6\times 10^{-8}, 5.6\times 10^{-6}]\text{ eV}$.

**FCC-ee Tera-Z baseline** ($5\times 10^{12}$ $Z$, exact 2-body boost $\gamma = (M_Z^2+\bar M^2)/(2M_Z\bar M)$, $L_{\min}=100\,\mu\text{m}$ [vs $1\text{ mm}$], $L_{\max}=1.5\text{ m}$, $\sigma_L=20\,\mu\text{m}$, $\sigma_p/p=0.1\%$, 2D angular dilution $A_N^{\rm FB}\sqrt{4/3}$, $e+\mu$ hadronic modes):

| $\bar M$ [GeV] | $U^2$ range (IH, $100\,\mu\text{m}$) | $\Delta M$ [eV] (IH, $100\,\mu\text{m}$) | $\mu$ (IH, $100\,\mu\text{m}$) | $L_{\min}=1\text{ mm}$ (IH) | NH ($100\,\mu\text{m}$) $\Delta M$ [eV] |
|---|---|---|---|---|---|
| $5.0$ | $[1.0\times 10^{-7}, 3.2\times 10^{-6}]$ | $[5.6\times 10^{-7}, 0.10]$ | $[1.1\times 10^{-16}, 2.0\times 10^{-11}]$ | same | $[5.6\times 10^{-7}, 0.10]$ |
| $8.0$ | $[3.2\times 10^{-8}, 3.2\times 10^{-6}]$ | $[1.0\times 10^{-6}, 0.10]$ | $[1.2\times 10^{-16}, 1.2\times 10^{-11}]$ | same | $[1.0\times 10^{-6}, 0.10]$ |
| $14.0$ | $[5.6\times 10^{-9}, 3.2\times 10^{-6}]$ | $[1.8\times 10^{-6}, 0.056]$ | $[1.3\times 10^{-16}, 4.0\times 10^{-12}]$ | same | $[1.8\times 10^{-6}, 0.056]$ |
| $20.0$ | $[5.6\times 10^{-9}, 3.2\times 10^{-6}]$ | $[5.6\times 10^{-6}, 0.032]$ | $[2.8\times 10^{-16}, 1.6\times 10^{-12}]$ | same | $[1.0\times 10^{-5}, 0.032]$ |
| $30.0$ | $[5.6\times 10^{-9}, 1.8\times 10^{-6}]$ | $[5.6\times 10^{-5}, 0.018]$ | $[1.9\times 10^{-15}, 5.9\times 10^{-13}]$ | $[1.0\times 10^{-4}, 0.010]$ | $[1.0\times 10^{-4}, 0.018]$ |
| $45.0$ | $[1.8\times 10^{-8}, 3.2\times 10^{-8}]$ | $[3.2\times 10^{-3}, 3.2\times 10^{-3}]$ | $7.0\times 10^{-14}$ | **None** | **None** |
| $60\text{–}70$ | None | None | None | None | None |

**FCC-ee sensitivity variations** at $\bar M=14\text{ GeV}, U^2=10^{-7}$ (IH, $N=26{,}041$): $\sigma_L$ shifts the upper wall sharply ($5\,\mu\text{m}\to 0.10\text{ eV}$, $20\,\mu\text{m}\to 0.032\text{ eV}$, $100\,\mu\text{m}\to 0.010\text{ eV}$, $300\,\mu\text{m}\to 0.0032\text{ eV}$); $\sigma_p/p$ modestly shifts it ($0.05\text{–}0.1\%\to 0.032\text{ eV}$, $0.5\text{–}1\%\to 0.018\text{ eV}$); $N_Z=10^{12}$ ($N=5{,}208$) narrows to $[1.0\times 10^{-5}, 0.018]\text{ eV}$ vs $6\times 10^{12}$ ($N=31{,}249$): $[5.6\times 10^{-6}, 0.032]\text{ eV}$.

### 2.3 Poisson-MLE Validation ($N_{\rm MC} = 500$) and Convergence Tables

| Experiment / Regime | $\Delta M_{\rm true}$ [eV] | $N_{\rm exp}$ | $\sigma_{\rm CR}^{\rm bin}/\Delta M$ | $\sigma_{\rm CR}^{\rm unb}/\Delta M$ | $\mathrm{SNR}_{\rm Maj}$ / $\mathrm{SNR}_{\rm Dir}$ | MLE MAD/$\Delta M$ | MLE RMSE/$\Delta M$ | Alias frac. |
|---|---|---|---|---|---|---|---|---|
| SHiP unresolved | $3.0\times 10^{-8}$ | $528$ | $0.380$ | $0.171$ | $7.46 / 3.73$ | $0.388$ | $0.432$ | $0.000$ |
| SHiP resolved | $5.0\times 10^{-7}$ | $528$ | $0.0195$ | $0.0122$ | $6.52 / 11.8$ | $0.0198$ | $0.946^*$ | $0.002^*$ |
| SHiP washed out | $3.0\times 10^{-4}$ | $528$ | $2.62\times 10^{-4}$ (fake!) | **$16.45$** | **$0.00$** / $9.59$ | $1.440$ | $0.969$ | $0.878$ |
| FCC-ee unresolved | $1.0\times 10^{-6}$ | $26{,}041$ | $2.182$ | $2.090$ | $20.6 / 0.24$ | $1.483$ | $1.124$ | $0.000$ |
| FCC-ee resolved | $1.0\times 10^{-4}$ | $26{,}041$ | $0.00713$ | $0.00696$ | $14.6 / 25.1$ | **$0.00717$** | **$0.00728$** | $0.000$ |
| FCC-ee 80-bin Nyquist | $2.0\times 10^{-2}$ | $26{,}041$ | $3.59\times 10^{-5}$ | $2.17\times 10^{-4}$ | $8.11 / 22.0$ | $1.474$ | $0.994$ | $1.000$ |
| FCC-ee true washed out (600 bins) | $0.12$ | $26{,}041$ | $5.86\times 10^{-6}$ (fake!) | **$0.471$** | **$0.00$** / — | $1.089$ | $0.733$ | $1.000$ |
| FCC-ee fine-bin (1600 bins) | $0.02$ | $26{,}041$ | $3.52\times 10^{-5}$ | $2.17\times 10^{-4}$ | $8.30$ / — | $0.00862$ | $0.246$ | $0.290^\dagger$ |

*$^*$Single secondary-harmonic jump ($1/500$ trials) inflates RMSE while MAD matches CR to $1.01\times$. $^\dagger$Coarse search grid step ($2.5\times 10^{-4}\text{ eV}$) exceeds local peak width ($\sim 4\times 10^{-6}\text{ eV}$).*

**Numerical convergence (oscillation module, one refinement beyond relied-upon settings):**

| Sweep | Values & $\sigma_{\rm CR}/\Delta M$ |
|---|---|
| `n_bins` (FCC-ee $10^{-4}\text{ eV}$) | $20: 0.01028$, $40: 0.00759$, $80: 0.00713$, $160: 0.00700$, $320: 0.00700$ (unbinned: $0.00696$) |
| `n_true` (FCC-ee $10^{-4}\text{ eV}$) | $100: 0.00699$, $200: 0.00700$, $400: 0.00713$, $800: 0.00715$, $1600: 0.00715$ |
| `n_p` (SHiP $5\times 10^{-7}\text{ eV}$) | $8: 0.02032$, $16: 0.01930$, $32: 0.01952$, $64: 0.01952$, $128: 0.01952$ |
| `n_mc` (FCC-ee $10^{-4}\text{ eV}$, MAD/RMSE) | $100: .00805/.00783$, $250: .00765/.00697$, $500: .00653/.00731$, $1000: .00782/.00743$ (CR: $.00713$) |

---

## 3. 3+2 Leptogenesis QKE Validation and Joint Propagation into $\sigma(Y_B)/|Y_B|$ (`qke_leptogenesis.py`, `bau_propagation.py`, `run_bau_maps.py`)

### 3.1 Symmetric-Phase Reconstruction & Three-Way QKE Validation

Before EWSB, the symmetric-phase RHN Majorana mass matrix is reconstructed as $M_R = \hat M_N - \frac{1}{2}(\theta^\dagger\theta \hat M_N + \hat M_N \theta^T \theta^*)$ and Takagi-diagonalized ($M_R = \tilde V \tilde M_N \tilde V^T$), with $Y = (\sqrt{2}/v)\theta \hat M_N \tilde V^*$ ($v=246.22\text{ GeV}$). Verified to 60 digits in `mpmath`: when $\Delta M_{\rm phys} \to 0$, $\Delta M_{\rm sym}$ locks to the light-neutrino splitting $\Delta M^{\rm EW} = 753.2\,\mu\text{eV}$ (IH) and $41.68\text{ meV}$ (NH) (`2305.14427v2` Eqs. 108–109); right at $\Delta M_{\rm phys} = \Delta M^{\rm EW}$, $\Delta M_{\rm sym}$ swings from $\sim 10\,\mu\text{eV}$ ($\mathrm{Re}\,\omega=0$) to $2\Delta M^{\rm EW}$ ($\mathrm{Re}\,\omega=\pi/2$).

We solve the 11-component momentum-averaged ARS+resonant density-matrix equations (`2305.14427v2` Eq. 44, including the non-diagonal susceptibility matrix $\chi$, thermal Majorana mass $V_N^M$ of Eq. 72, mass- and temperature-dependent rate tables from `ulysses 3.0.2`, and non-relativistic Bessel factors $K_1, K_2$), with a `numba`-compiled RHS and `LSODA` integration using component-wise tolerances (`rtol=1e-8`, `atol_r=1e-10`, `atol_mu=1e-16`, `z_cut_factor=8.0`). *(Note: using a single naive `atol=1e-9` with `zcf=4.0` produced spurious $10^{-11}$ noise on strongly washed-out $M=14\text{ GeV}$ points where true $|Y_B|\sim 10^{-15}$; component-wise `atol_mu=1e-16` eliminated this completely.)*

- **Check A (`2305.14427v2` Table 2 degenerate-limit analytic formulas, `check_2305_table2.json`):**
  - Regime 1 (wHC, $M=1\text{ GeV}$): analytic $+1.016\times 10^{-11}$, QKE(approx) $+8.576\times 10^{-12}$, QKE(full, Tab. 1) $+9.646\times 10^{-12}$ (5% match; $T$-dependent rates with instant sphaleron freeze-out give $+9.89\times 10^{-11}$, the $\mathcal{O}(10)$ EWPT-rate enhancement noted in `2305.14427v2` Sec. 4.5.3).
  - Regime 2 (sHC, $M=100\text{ GeV}$): analytic $+6.438\times 10^{-11}$, QKE(approx) $+2.888\times 10^{-11}$, QKE(full, Tab. 1) $+4.413\times 10^{-11}$ (same sign and magnitude).
- **Check B (`ulysses 3.0.2` `EtaB_ARS_INTERP`, exact same $(M_1, M_2, Y)$, $V_N^M$ off):**
  - IH ($1.0\text{ GeV}, \mu=10^{-8}$): ours $-2.3830\times 10^{-7}$ vs `ulysses` $-2.3817\times 10^{-7}$ (**rel. diff. $5.61\times 10^{-4}$**).
  - NH ($1.0\text{ GeV}, \mu=5\times 10^{-9}$): ours $+1.2076\times 10^{-8}$ vs `ulysses` $+1.2070\times 10^{-8}$ (**rel. diff. $4.72\times 10^{-4}$**).
  - IH ($0.5\text{ GeV}, \mu=4\times 10^{-8}$): ours $-7.3811\times 10^{-8}$ vs `ulysses` $-7.3728\times 10^{-8}$ (**rel. diff. $1.12\times 10^{-3}$**).
  - `numba` vs pure-Python `qke_leptogenesis.py`: rel. diff. $9.47\times 10^{-8}$.
- **Check C (`2407.10560v2` Fig. 6 viability band, $|Y_B|\ge 5\times 10^{-11}$):** Matches IH $\mu=10^{-2}$ ($1\text{ GeV}, U^2=10^{-8}, \delta=0, \eta=\pi/2$: $8.47\times 10^{-11}$, viable), IH $\mu=10^{-3}$ ($1\text{ GeV}, U^2=3\times 10^{-8}$: $4.31\times 10^{-10}$, viable; $5\text{ GeV}, U^2=10^{-8}$, NuFIT 6.0 bf: $4.45\times 10^{-10}$, viable), IH $\mu=0.1$ ($0.5\text{ GeV}$: $7.79\times 10^{-12}$, excluded), and NH $\mu=0.1$ ($1\text{–}2\text{ GeV}$: $\le 1.18\times 10^{-12}$, excluded).
- **Check D (ODE tolerance & stitching convergence, `bau_final.json`):**

| Benchmark | (`1e-6`, `1e-14`, `zcf=4`) | (`1e-7`, `1e-15`, `zcf=6`) | Relied (`1e-8`, `1e-16`, `zcf=8`) | Refined (`1e-9`, `1e-17`, `zcf=14`) | Rel. diff (8 vs 14) |
|---|---|---|---|---|---|
| `SHiP_IH_1GeV` | $+1.92767\times 10^{-11}$ | $+1.92767\times 10^{-11}$ | $+1.92767\times 10^{-11}$ | $+1.92766\times 10^{-11}$ | $7.44\times 10^{-7}$ |
| `FCCee_IH_14GeV_EW` | $+6.68178\times 10^{-15}$ | $+6.47934\times 10^{-15}$ | $+5.81133\times 10^{-15}$ | $+5.81143\times 10^{-15}$ | $1.67\times 10^{-5}$ |
| `FCCee_NH_14GeV_EW` | $+1.77779\times 10^{-11}$ | $+1.77778\times 10^{-11}$ | $+1.77774\times 10^{-11}$ | $+1.77775\times 10^{-11}$ | $3.91\times 10^{-6}$ |

### 3.2 Joint Parameter-Error Propagation into $\sigma(Y_B)/|Y_B|$ (`bau_final.json`, `final_checks.json`)

Best-case includes $\sigma(\bar M)/\bar M=0.5\%$, $\sigma(U^2)/U^2=1\%$, $\sigma(\eta)$ from $1\%\,(e,\mu)/5\%\,(\tau)$ flavor fractions, $\sigma(\Delta M)/\Delta M$ from the Fisher maps (or $0\nu\beta\beta$), and $\mathrm{Re}\,\omega$ marginalized over $[0,\pi)$ unless constrained by $0\nu\beta\beta$; realistic adds $\sigma(\delta)=15^\circ$ and $^{136}\text{Xe}$ NME range $\mathcal{M}(0)\in[2.0,3.5], g_1^{\pi\pi}\in[0.17,0.36]$.

| Benchmark | $\bar M$ [GeV] | $U^2$ | $\mu$ | $\Delta M$ src | $Y_B$ | $\sigma_{\mathrm{Re}\,\omega}$ (flip) | $\sigma_\eta$ | $\sigma_{\delta,15^\circ}$ | Best | Realistic |
|---|---|---|---|---|---|---|---|---|---|---|
| `SHiP_IH_osc` | $0.75$ | $3\times 10^{-8}$ | $5\times 10^{-16}$ | SHiP | $+2.44\times 10^{-11}$ | $0.001$ (0) | $0.019$ | $0.018$ | **$0.024$** | **$0.030$** |
| `SHiP_IH_osc` | $1.00$ | $3\times 10^{-8}$ | $5\times 10^{-16}$ | SHiP | $+1.93\times 10^{-11}$ | $0.001$ (0) | $0.019$ | $0.025$ | **$0.025$** | **$0.035$** |
| `SHiP_IH_osc` | $1.50$ | $3\times 10^{-8}$ | $3\times 10^{-16}$ | SHiP | $+1.16\times 10^{-11}$ | $0.002$ (0) | $0.022$ | $0.039$ | **$0.029$** | **$0.049$** |
| `SHiP_IH_osc` ($Y_B^{\rm obs}$) | $1.50$ | $1\times 10^{-8}$ | $3.3\times 10^{-16}$ | SHiP | $+6.63\times 10^{-11}$ | $0.002$ (0) | — | $0.021$ | $\le 0.03$ | $\le 0.04$ |
| `SHiP_IH_osc_hiU` | $1.00$ | $1\times 10^{-7}$ | $1\times 10^{-15}$ | SHiP | $+2.39\times 10^{-12}$ | $0.003$ (0) | $0.025$ | $0.050$ | **$0.034$** | **$0.060$** |
| `SHiP_IH_top_edge` | $1.00$ | $3\times 10^{-8}$ | $1\times 10^{-13}$ | SHiP | $[+1.3,+2.5]\times 10^{-11}$ | **$0.235$ (0)** | — | — | $<0.35$ | $<0.35$ |
| `SHiP_NH_osc` ($\eta=0.5$) | $1.00$ | $3\times 10^{-8}$ | $5\times 10^{-16}$ | SHiP | $+6.57\times 10^{-12}$ | $0.000$ (0) | $0.916$ | $6.23$ | $0.928$ | $6.30$ |
| `SHiP_NH_osc` ($\eta=1.0$) | $1.00$ | $3\times 10^{-8}$ | $5\times 10^{-16}$ | SHiP | $-1.66\times 10^{-10}$ | $0.000$ (0) | $0.003$ | $0.239$ | **$0.022$** | **$0.240$** |
| `SHiP_NH_top_edge` ($\eta=1.0$) | $1.00$ | $3\times 10^{-8}$ | $1\times 10^{-13}$ | SHiP | $-1.66\times 10^{-10}$ | **$0.002$ (0)** | — | — | $<0.05$ | $<0.25$ |
| `SHiP_IH_desert` | $1.00$ | $3\times 10^{-8}$ | $1\times 10^{-10}$ | blind | $-6.22\times 10^{-9}$ | $0.730$ (1) | $0.001$ | $0.022$ | blind | blind |
| `SHiP_NH_desert` | $1.00$ | $3\times 10^{-8}$ | $1\times 10^{-10}$ | blind | $+8.27\times 10^{-10}$ | $0.714$ (1) | $0.014$ | $0.031$ | blind | blind |
| `FCCee_IH_belowEW` | $14.0$ | $1\times 10^{-8}$ | $7\times 10^{-15}$ | FCC-ee | $+7.49\times 10^{-16}$ | $0.736$ (1) | $0.009$ | $0.187$ | $0.743$ | $0.766$ |
| `FCCee_IH_atEW` | $14.0$ | $1\times 10^{-8}$ | $5.4\times 10^{-14}$ | FCC-ee | $+5.81\times 10^{-15}$ | $0.720$ (1) | $0.008$ | $0.063$ | $0.722$ | $0.724$ |
| `FCCee_NH_belowEW` | $14.0$ | $1\times 10^{-8}$ | $7\times 10^{-15}$ | FCC-ee | $+4.22\times 10^{-14}$ | $0.722$ (1) | $0.000$ | $0.000$ | $0.723$ | $0.723$ |
| `FCCee_IH_30GeV_EW` | $30.0$ | $1\times 10^{-8}$ | $2.5\times 10^{-14}$ | FCC-ee | $+3.87\times 10^{-16}$ | $0.915$ (1) | $0.565$ | $1.15$ | $1.28$ | $1.72$ |

*(Note: At $\bar M=14\text{ GeV}, U^2=10^{-8}$, NH, $\eta=0.50$, $Y_B(\mu, \mathrm{Re}\,\omega) \simeq \pm A\,\mu\,\sin(2\mathrm{Re}\,\omega)$ with $A = 6.15, 6.08, 6.05, 6.06, 6.06$ across $\mu = 10^{-15}, 10^{-14}, 5.3\times 10^{-14}, 2\times 10^{-13}, 10^{-12}$ — exact linear scaling verified in `supplement_checks.json`. On a pure $\sin(2\mathrm{Re}\,\omega)$ curve, discrete `std/mean|Y_B|` equals $1.414$ [4-pt], $1.225$ [6-pt], and $1.125$ [16-pt], converging to the exact continuous value $\pi/(2\sqrt 2)=1.111$; `revision_checks.json['re_w_grid_std_over_mean_abs']`. The `SHiP_IH_osc (Y_B^obs)` point is persisted in `revision_checks.json['yb_obs_matched']`; `final_checks.json['fccee_true_washed_out_mle']` is an unused `null` key superseded by `fccee_true_washed_out['mle']`.)*

**SHiP Window 1 boundary & high-$U^2$ washout breakdown (`data/revision_checks.json['ship_window1_audit']`, `rtol=1e-8, atol_mu=1e-16, zcf=8.0`):**

| Ordering | $\bar M$ [GeV] | $U^2$ | $\Delta M$ [eV] | $Y_B$ range over $\mathrm{Re}\,\omega$ | $\sigma_{\mathrm{Re}\,\omega}$ (flip) | `zcf=8` vs `12` |
|---|---|---|---|---|---|---|
| IH ($\eta=1.35$) | $0.5\text{–}1.0$ | $\le 10^{-7}$ | $\le 10^{-4}$ | $[+1.35\times 10^{-12}, +2.57\times 10^{-11}]$ | **$0.001\text{–}0.316$ (0)** | — |
| IH ($\eta=1.35$) | $1.5$ | $3\times 10^{-8}$ | $10^{-4}$ | $[+7.19\times 10^{-12}, +1.61\times 10^{-11}]$ | **$0.276$ (0)** | — |
| IH ($\eta=1.35$) | $1.5$ | $10^{-7}$ | $10^{-4}$ | $[+1.42\times 10^{-13}, +1.32\times 10^{-12}]$ | **$0.611$ (0)** *(IC24: `0.465`)* | — |
| IH ($\eta=1.35$) | $1.0$ | $3.2\times 10^{-7}$ | $10^{-4}$ | $[-1.87\times 10^{-14}, +2.54\times 10^{-13}]$ | **$0.845$ (1)** | — |
| IH ($\eta=1.35$) | $2.0$ | $3.2\times 10^{-7}$ | $1.8\times 10^{-5}$ | $[-4.82, -4.27]\times 10^{-14}$ | $0.043$ (0, washed out) | $0.0$ |
| IH ($\eta=1.35$) | $2.0$ | $1.0\text{–}3.2\times 10^{-6}$ | $1.8\times 10^{-5}$ | $[-1.48\times 10^{-13}, +1.67\times 10^{-14}]$ | **$1.105\text{–}1.588$ (1)** | $0.0$ |
| IH ($\eta=1.35$) | $3.0$ | $5.6\times 10^{-7}$ | $5.6\times 10^{-6}$ | $[-3.49, +6.68]\times 10^{-15}$ | **$1.170$ (1)** | $0.0$ |
| NH ($\eta=1.00$) | $0.5\text{–}1.5$ | $\le 3.2\times 10^{-7}$ | $\le 10^{-4}$ | $[-6.60\times 10^{-10}, -1.39\times 10^{-13}]$ | **$0.000\text{–}0.143$ (0)** | — |
| NH ($\eta=1.00$) | $2.0$ | $3.0\times 10^{-7}$ | $1.8\times 10^{-5}$ | $[-8.40, -0.94]\times 10^{-15}$ | **$0.653$ (0)** | $0.0$ |
| NH ($\eta=1.00$) | $2.0$ | $5.6\times 10^{-7}$ | $1.0\times 10^{-5}$ | $[-5.49, +8.25]\times 10^{-16}$ | **$1.229$ (1)** | $0.0$ |
| NH ($\eta=1.00$) | $3.0$ | $1.0\times 10^{-6}$ | $3.2\times 10^{-6}$ | $[-3.62, +2.68]\times 10^{-16}$ | **$1.354$ (1)** | $0.0$ |

**NuFIT 6.0 dataset sensitivity (`arXiv:2410.05380v1` Table 1; `data/revision_checks.json['nufit_comparison']`):**

| Benchmark | `IC19 w/o SK` (`NO s12^2=0.308`, primary) | `IC19 w/o SK` (`NO s12^2=0.307`, exact) | **`IC24 w/ SK` (true Table 1)** |
|---|---|---|---|
| $\Delta M^{\rm EW}$ (IH / NH) | $752.84\,\mu\text{eV}$ / $41.68\text{ meV}$ | $752.84\,\mu\text{eV}$ / $41.68\text{ meV}$ | $757.06\,\mu\text{eV}$ / $41.48\text{ meV}$ |
| `SHiP_IH_1GeV` ($3\times 10^{-8}, \mu=5\times 10^{-16}$) | $+1.928\times 10^{-11}$ | $+1.928\times 10^{-11}$ | $+1.993\times 10^{-11}$ ($1.03\times$) |
| `SHiP_IH_1.5GeV` ($10^{-8}, \Delta M=5\times 10^{-7}$) | $+6.625\times 10^{-11}$ | $+6.625\times 10^{-11}$ | $+6.808\times 10^{-11}$ ($1.03\times$) |
| `SHiP_NH_1GeV` ($\eta=1.0$) | $-1.659\times 10^{-10}$ | $-1.663\times 10^{-10}$ ($+0.24\%$) | $-3.808\times 10^{-10}$ ($2.30\times$) |
| `SHiP_NH_1GeV` ($\eta=0.5$, near IC19 zero) | $+6.567\times 10^{-12}$ | $+6.217\times 10^{-12}$ ($-5.3\%$) | $-2.310\times 10^{-10}$ (sign flip) |
| `NH M=2, U^2=3e-7, dM=1.8e-5` ($\eta=1.0$) | $-4.319\times 10^{-16}$ | $-4.548\times 10^{-16}$ | $-7.845\times 10^{-14}$ ($182\times$) |
| `bb_cancel` IH $0.75\text{ GeV}$ ($U^2=10^{-7}$, best / real) | $+1.44\times 10^{-10}$ (`0.234` / `0.249`) | identical | $+1.24\times 10^{-10}$ (**`0.259` / `0.370`**) |
| `bb_cancel` IH $1.0\text{ GeV}$ ($U^2=10^{-7}$, best / real) | $+1.26\times 10^{-10}$ (`0.159` / `0.265`) | identical | $+9.47\times 10^{-11}$ (**`0.159` / `0.444`**) |

*(Both Window 1's EW-locked sub-window and Window 2's IH $100\times$ $0\nu\beta\beta$ cancellation band remain $\sigma(Y_B)/|Y_B| \le 0.5$ under true `IC24 w/ SK`!)*

**IH $100\times$ $0\nu\beta\beta$ cancellation band ($T_{1/2}^{0\nu}(^{136}\text{Xe}) > 3.8\times 10^{28}\text{ y}$, $\mu=\mu_c$, $\eta=1.35$) & $10^{28}\text{ y}$ detection degeneracy:**

| $\bar M$ [GeV] | $U^2$ | $\mu_c$ ($\Delta M_c$ [MeV]) | $Y_{B,c}$ | $\sigma_\lambda$ | $\sigma_{\mu,\rm exp}$ | $\sigma_{\mu,\rm NME}$ | $\sigma_{\delta,15^\circ}$ | Best | Realistic | $10^{28}\text{ y}$ $\lambda\to -\lambda$ split (flip) |
|---|---|---|---|---|---|---|---|---|---|---|
| $0.75$ | $10^{-7}$ | $3.54\times 10^{-3}$ ($2.7$) | $+1.44\times 10^{-10}$ | $0.202$ | $0.119$ | $0.049$ | $0.071$ | **$0.234$** | **$0.249$** | $83\%$ (0, $\pm 21.5^\circ$) |
| $1.00$ | $10^{-7}$ | $5.39\times 10^{-3}$ ($5.4$) | $+1.26\times 10^{-10}$ | $0.116$ | $0.109$ | $0.026$ | $0.210$ | **$0.159$** | **$0.265$** | $48\%$ (0, $\pm 20.8^\circ$) |
| $1.00$ | $3\times 10^{-7}$ | $1.80\times 10^{-3}$ ($1.8$) | $+5.78\times 10^{-11}$ | $0.105$ | $0.048$ | $0.012$ | $1.003$ | **$0.116$** | $1.010$ | $43\%$ (0, $\pm 20.8^\circ$) |
| $2.00$ | $3\times 10^{-7}$ | $3.82\times 10^{-3}$ ($7.6$) | $+7.21\times 10^{-13}$ | $0.106$ | $0.037$ | $0.042$ | $4.584$ | **$0.113$** | $4.585$ | $44\%$ (0, $\pm 20.2^\circ$) |
| $5.00$ | $3\times 10^{-7}$ | $1.04\times 10^{-2}$ ($52.1$) | $+2.62\times 10^{-19}$ | $0.778$ | $0.074$ | $0.607$ | $105.5$ | $0.781$ | $105.5$ | **$200\%$ (1, $\pm 20.0^\circ$)** |

*(At $\bar M=1.0\text{ GeV}, U^2=10^{-7}, \eta=0.50$, $Y_{B,c}=-5.3\times 10^{-14}$ is suppressed so $\sigma_\lambda=4.80$.)*

### 3.3 2D $(\bar M, \mu)$ $\mathrm{Re}\,\omega$-Blindness Boundary at $U^2 = 10^{-8}$ (`bau_final.json`)

The transition $\sigma_{\mathrm{Re}\,\omega}(Y_B)/|Y_B| = 0.5$ separates the EW-shift-locked region (left/bottom, $\mathrm{Re}\,\omega$ unneeded) from the $\mathrm{Re}\,\omega$-blind region (right/top, sign flips):

- **IH ($U^2=10^{-8}, \eta=1.35$):** $\sigma_{\mathrm{Re}\,\omega} \le 0.5$ holds for $\mu \lesssim 2.3\times 10^{-13}$ at $1\text{ GeV}$ ($Y_B\approx +8.7\times 10^{-11}$), $\mu \lesssim 1.0\times 10^{-13}$ at $2\text{ GeV}$ ($+5.1\times 10^{-11}$), $\mu \lesssim 1.7\times 10^{-14}$ at $5\text{ GeV}$ ($-3.3\times 10^{-12}$), and collapses to $\mu < 10^{-16}$ at $14\text{ GeV}$ (at smaller $U^2=10^{-9}$, $\mu \lesssim 1.8\times 10^{-14}$, $Y_B\approx -2.2\times 10^{-11}$, outside FCC-ee oscillation reach).
- **NH ($U^2=10^{-8}, \eta=0.50$):** $\sigma_{\mathrm{Re}\,\omega} \le 0.5$ holds for $\mu \lesssim 8.6\times 10^{-12}$ at $1\text{ GeV}$ ($Y_B\approx -3.7\times 10^{-10}$), $\mu \lesssim 5.9\times 10^{-13}$ at $2\text{ GeV}$ ($+8.4\times 10^{-11}$, right on $Y_B^{\rm obs}$!), $\mu \lesssim 1.4\times 10^{-13}$ at $5\text{ GeV}$ ($+3.4\times 10^{-11}$), and $\mu \sim 10^{-16}$ at $14\text{ GeV}$ (at $U^2=3\times 10^{-10}$, $\mu \lesssim 7.1\times 10^{-14}$, outside FCC-ee oscillation reach).

Thus **the SHiP EW-locked sub-window ($\bar M \in [0.5, 1.5]\text{ GeV}, U^2 \le 10^{-7}$ [IH $1.5\text{ GeV}$: $\le 3\times 10^{-8}$ IC19], $\Delta M \le 10^{-4}\text{ eV}$) falls cleanly inside the $\mathrm{Re}\,\omega$-insensitive region**, while the high-$M$/high-$U^2$ SHiP corner ($\bar M = 2\text{–}3\text{ GeV}, U^2 \ge 3\times 10^{-7}$) and the FCC-ee oscillation strip at $\bar M \ge 14\text{ GeV}, U^2 \ge 10^{-8}$ sit above the $\mathrm{Re}\,\omega$ blindness wall (at IH $\bar M=14\text{ GeV}, U^2=5.6\times 10^{-9}, \Delta M=1.8\times 10^{-6}\text{ eV}$, $\sigma_{\mathrm{Re}\,\omega}=0.025$ with no flip, though $|Y_B|\approx 2.3\times 10^{-15}$ is strongly washed out; `revision_checks.json['fccee_14GeV_lowU2']`).

---

## 4. Caveats, Weakest Step, and Closest Prior Work

- **Scope & caveats:** Strictly minimal $3+2$ ($n_s=2$, $m_{\rm lightest}=0$); does not apply to $3+3$. QKE uses momentum averaging ($\mathcal{O}(1)$ theory uncertainty), instant sphaleron freeze-out at $T_{\rm EW}=131.7\text{ GeV}$ (can differ by up to $\mathcal{O}(10)$ from smooth freeze-out for modes equilibrating right at $T_{\rm EW}$), constant $g_*=106.75$, high-$T$ susceptibility $\chi$, and interpolated rates capped at $M\in[0.1,100]\text{ GeV}$. Leading 1-loop heavy-neutrino self-energy corrections scale as $\bar M^3 U^2/(4\pi v)^2$ ($0.010\text{ meV}$ at $1\text{ GeV}, 10^{-7}$; $0.28\text{ meV}$ at $3\text{ GeV}, 10^{-7}$; $8.46\text{ meV}$ at $3\text{ GeV}, 3\times 10^{-6}$; $2.87\text{ meV}$ at $14\text{ GeV}, 10^{-8}$) and are $\mathrm{Re}\,\omega$-independent at leading order. Detector models assume zero background, parameterized log-normal SHiP momentum spectrum and classifier dilution $D=0.4$ (varied across $0.2\text{–}1.0$, $\langle p_N\rangle = 15\text{–}50\text{ GeV}$), and central NuFIT 6.0 `IC19 w/o SK` oscillation angles (except $\sigma(\delta)=15^\circ$; Section 3.2 compares directly against `IC24 w/ SK`).
- **Weakest step:** The momentum-averaged QKE with instant sphaleron freeze-out (particularly for borderline strong-washout points near $T_{\rm EW}$), together with the parameterized (non-GEANT/non-LightGBM) SHiP acceptance/classifier model.
- **Papers opened and directly checked:** `arXiv:1609.09069v2` (PDF), `arXiv:1912.05520` (HTML), `arXiv:2011.03686` (HTML excerpts), `arXiv:2305.14427v2` (HTML), `arXiv:2308.07297v1` (HTML), `arXiv:2407.10560v2` (HTML), `arXiv:2410.05380` (HTML table verification), `arXiv:2610.24063v1` (HTML), plus `ulysses 3.0.2` source (`etabARS.py`, `ulsbase.py`).
- **What is new beyond closest prior results:** `2407.10560v2` maps $0\nu\beta\beta$ constraints on $\mu U_e^2$ and $\lambda$ without quantifying non-$0\nu\beta\beta$ $\mathrm{Re}\,\omega$ ceilings, Fisher/MLE $\Delta M$ maps, or propagating $(\Delta M, \mathrm{Re}\,\omega)$ into $\sigma(Y_B)/|Y_B|$; `2308.07297v1` simulates FCC-ee $\Delta M$ oscillations at four $14\text{ GeV}$ points without $\mathrm{Re}\,\omega$ or BAU propagation; `2305.14427v2` proves BAU predictability only in the exact symmetric-phase degenerate limit $\Delta M_{\rm sym}=0$ (noting $\mu\lesssim 5\times 10^{-16}$ is $\theta$-independent at their benchmark); `2610.24063v1` studies $3$-RHN $W$-decay CP asymmetries fixing $\Delta M_{21}\sim\Gamma_N$ rather than inverting minimal $3+2$ observables. This work closes the loop by proving the quantitative no-go on all non-$0\nu\beta\beta$ $\mathrm{Re}\,\omega$ probes, deriving the disjoint SHiP/FCC-ee Fisher+MLE $\Delta M$ maps (catching the binned-Nyquist and local-CR washed-out traps), and establishing the exact NH/IH $\sigma(Y_B)/|Y_B| \le 0.5$ predictability regions — uncovering EW-shift-locked predictability in the SHiP EW-locked sub-window ($\bar M\in[0.5,1.5]\text{ GeV}, U^2\le 10^{-7}$ [IH $1.5\text{ GeV}$: $\le 3\times 10^{-8}$ IC19, $\le 10^{-7}$ IC24; NH $\eta=1.0$: $\le 3.2\times 10^{-7}$]) without measuring $\mathrm{Re}\,\omega$, alongside the IH $100\times$ $0\nu\beta\beta$ cancellation window at $\bar M=0.75\text{–}1.0\text{ GeV}$.

## 5. Exact Reproduction Commands

All scripts live in `submission/PC-011682/` and write compact JSON/NPZ outputs to `submission/PC-011682/data/` (and `.tmp/PC-011682/`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011682/audit_algebra.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011682/hnl_rates.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011682/bb_inversion.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011682/osc_fisher_mle.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011682/run_bau_maps.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011682/revision_checks.py
```

Key generated files in `submission/PC-011682/data/`: `bb_inversion.json`, `check_2305_table2.json`, `extra_ceilings.json`, `fisher_maps.npz`, `osc_fisher_summary.json`, `bau_final.json`, `fccee_lowU2_check.json`, `final_checks.json`, `supplement_checks.json`, `revision_checks.json`. Optional `ulysses 3.0.2` cross-check (`0.047%–0.112%` match) is runnable via `.tmp/PC-011682/venv/bin/python` using the `DirectARS` subclass snippet in `bau_propagation.py` with `RUN_ULYSSES=1`.
