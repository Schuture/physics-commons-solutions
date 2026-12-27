# Kerr and two-photon interactions on chiral edge transport in a two-dimensional time-multiplexed quantum walk (PC-007214)

## 1. Exact Model and Connection to Lin, Yi, and Xue (2023)

This is a model calculation with an ideal on-site phase gate; the atom-mediated photon-photon interaction itself is not modelled. We study the two-dimensional magnetic-flux non-Hermitian split-step photonic quantum walk introduced and implemented experimentally by Lin, Yi, and Xue (*Nat. Commun.* **14**, 6283 (2023); full preprint opened at `arXiv:2212.00387v1`, Eqs. (1)–(3)), the platform explicitly cited in Suárez-Forero et al. (*PRX Quantum* **6**, 020101 (2025); `arXiv:2411.06495`, Ref. [131], p. 10) when posing this open problem.

On a 2D square lattice $\mathbf{r} = (x, y) \in \mathbb{Z}^2$ with internal polarization/coin states $s \in \{0, 1\} = \{|H\rangle, |V\rangle\}$, the single-particle Floquet step operator is:
$$
U_{\mathrm{lin}} = M_y S_y P C M_x S_x C,
$$
where:
- **Coin operator:** $C = \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix} \otimes \mathbf{1}_{\mathbf{r}}$ (Hadamard coin, $\theta = \pi/4$).
- **Conditional shift operators:** $S_j = \sum_{\mathbf{r}} \bigl(|0\rangle\langle 0| \otimes |\mathbf{r} - \mathbf{e}_j\rangle\langle\mathbf{r}| + |1\rangle\langle 1| \otimes |\mathbf{r} + \mathbf{e}_j\rangle\langle\mathbf{r}|\bigr)$ for $j \in \{x, y\}$.
- **Synthetic magnetic flux phase operator:** $P = \sum_{\mathbf{r}} \mathrm{diag}\bigl(e^{+i 2\pi \alpha(x) x}, e^{-i 2\pi \alpha(x) x}\bigr) \otimes |\mathbf{r}\rangle\langle\mathbf{r}|$, with the opposite-flux domain wall of Fig. 4d–f of `arXiv:2212.00387`: $\alpha(x) = +\alpha_0$ for $x \le 0$ and $\alpha(x) = -\alpha_0$ for $x > 0$, using $\alpha_0 = 1/3$.
- **Non-Hermitian gain/loss operator:** $M_j(\gamma_j) = \mathrm{diag}(e^{\gamma_j}, e^{-\gamma_j}) \otimes \mathbf{1}_{\mathbf{r}}$. Physically, a purely passive lossy fiber loop applies $M_j'(\gamma_j) = e^{-|\gamma_j|} M_j(\gamma_j) = \mathrm{diag}(1, e^{-2\gamma_j})$ (for $\gamma_j > 0$), which multiplies linear amplitudes by $e^{-(|\gamma_x|+|\gamma_y|)t}$ after $t$ steps.

**Boundary conditions and sublattice symmetry.** Unless otherwise noted, we use open boundary conditions (OBC) in $x$ (giving a single isolated domain wall at $x = 0$ without a second mirror domain wall) and periodic boundary conditions (PBC) in $y$ with $L_y$ chosen large enough to prevent wrap-around over the simulated horizon. Every step shifts $x$ by $\pm 1$ and $y$ by $\pm 1$, so the bipartite parity $(-1)^{x+y}$ commutes with $U_{\mathrm{lin}}$ and with all local bin-wise interactions below. A single pulse injected at $(0, 0)$ occupies only the even sublattice $x + y \equiv 0 \pmod{2}$; we therefore project all wavepacket initial states onto $x + y \equiv 0 \pmod{2}$ (a comparison with unprojected wavepackets is in `1F_sublattice_check`).

**Exact base-model identities (verified numerically in `lyx_model.py`):**
1. **Unitarity and implementation agreement:** At $\gamma_x = \gamma_y = 0$ with PBC, $\|U^\dagger U - I\|_{\max} = 6.66 \times 10^{-16}$; sparse matrix and vectorized shift-coin-phase step agree to $1.11 \times 10^{-15}$.
2. **Bulk gaps and Floquet invariant $R$:** At $\alpha_0 = 1/3$, there are four bulk quasienergy gaps (width $1.136$ rad each, convention $U|\psi\rangle = e^{-iE}|\psi\rangle$, $E \in [-\pi, \pi)$):
   - $G_1$: $(-2.773, -1.638)$, $R(+1/3) = +1$, $R(-1/3) = -1$, $\Delta R = +2$;
   - $G_2$ (`gap_minus`): $(-1.504, -0.368)$, $R(+1/3) = -1$, $R(-1/3) = +1$, $\Delta R = -2$;
   - $G_3$ (`gap_plus`): $(+0.368, +1.504)$, $R(+1/3) = +1$, $R(-1/3) = -1$, $\Delta R = +2$;
   - $G_4$: $(+1.638, +2.773)$, $R(+1/3) = -1$, $R(-1/3) = +1$, $\Delta R = -2$.
   
   Because $(-1)^y U (-1)^y = -U$ and $(-1)^x U (-1)^x = -U$, each gap hosts two sublattice-partner chiral edge crossings across the full Brillouin zone $k_y \in [-\pi, \pi)$ (one near $k_y = 0$ and its copy at $k_y + \pi$), matching $|\Delta R| = 2$ exactly.
3. **Exact chiral edge dispersion at $k_y = 0$ (`G_3` / `gap_plus`):**
   - $E_0 = +0.8480620789814804$ vs $\arcsin(3/4) = +0.8480620789814810$ (difference $-5.55 \times 10^{-16}$);
   - $v_y(0) = dE/dk_y = -0.6666666655$ vs $-2/3$ (difference $1.15 \times 10^{-9}$, finite difference $\delta k = 10^{-4}$);
   - $E''(0) = -6.7 \times 10^{-8}$ (inflection point: vanishing second-order group-velocity dispersion at $k_y = 0$);
   - Transverse confinement at $x = 0$: $w(|x| \le 1) = 0.9279$, $w(|x| \le 2) = 0.9869$.
   - Asymmetric distances to the two neighboring bulk band edges:
     $$
     \delta E_- = E_0 - 0.368 = 0.480\text{ rad}, \qquad \delta E_+ = 1.504 - E_0 = 0.656\text{ rad}, \qquad \frac{\delta E_+}{\delta E_-} = 1.37.
     $$
   - Pure `gap_plus` wavepacket ($\sigma_y = 4.0$, projected onto even sublattice): initial overlap with `gap_plus` is $1.000000$ (`bulk` $= 1.7 \times 10^{-11}$).
4. **Exact non-Hermitian identities:**
   - Because $S_y(k_y) = \mathrm{diag}(e^{+i k_y}, e^{-i k_y})$, we have $M_y(\gamma_y) S_y(k_y) = S_y(k_y - i\gamma_y)$ (numerical error $0.0$), so $E(k_y; \gamma_y) = E_0(k_y - i\gamma_y) = E_0(k_y) - i\gamma_y v_y(k_y) + O(\gamma_y^2)$.
   - Under OBC in $x$, the diagonal similarity transform $D = \mathrm{diag}(e^{+\gamma_x x})$ satisfies $D U(\gamma_x, \gamma_y) D^{-1} = U(0, \gamma_y)$ (matrix error $2.00 \times 10^{-16}$, eigenvalue error $4.00 \times 10^{-15}$). Consequently, at $\gamma_x = \gamma_y = 0.1$ under OBC in $x$, the linear spectrum has:
     - `gap_plus` ($-y$-moving) edge mode at $k_y = 0$: $\mathrm{Im}\,E = +0.0668$;
     - `gap_minus` ($+y$-moving) edge mode at $k_y = 0$: $\mathrm{Im}\,E = -0.0668$;
     - Interior OBC bulk modes: across the full Brillouin zone $k_y \in [-\pi, \pi)$ ($w_{\mathrm{dw}} < 0.2, w_{\mathrm{outer}} < 0.2$), $\mathrm{Im}\,E \le +0.0493$ (`nx_half = 18`, $k_y = -1.911$) and $+0.0509$ (`nx_half = 30`, $k_y = +1.198$; on the restricted sample $k_y \in \{0, \pm 0.5, \pm 1.0\}$, $\le +0.0382$; PBC bulk reached $+0.0716$).
     
     Thus the $-y$ chiral edge mode enjoys a strictly positive full-BZ gain margin ($\Delta \mathrm{Im}\,E \approx +0.0159$ to $+0.0175$ per step) over all interior OBC bulk modes and $+0.1336$ over the counter-propagating $+y$ edge mode.
   - At $g = 0$ with local injection at $(0,0)$ in $(|0\rangle + i|1\rangle)/\sqrt{2}$ ($T = 16$, $L_x = 37, L_y = 41$), $(\gamma_x, \gamma_y) = (0, 0)$ gives symmetric splitting ($P_{-y} = P_{+y} = 0.3754$, $y_{\mathrm{cm}} = 0.000$), while $(\gamma_x, \gamma_y) = (0.1, 0.1)$ gives strong unidirectional flow ($P_{\mathrm{edge}} = 0.7956$, $P_{-y} = 0.7277$, $P_{+y} = 0.0496$, $14.7\times$ directional contrast, $y_{\mathrm{cm}} = -6.887$), matching Fig. 4d,f of `arXiv:2212.00387`. By contrast, the zero-flux control ($\alpha_0 = 0, \gamma = 0, T = 40$) spreads ballistically with $P_{\mathrm{edge}} = 0.1314$, $\sigma_x = 8.25$, $\sigma_y = 22.42$.

---

## 2. Part I: Mean-Field Kerr Nonlinearity

We introduce a local time-bin Kerr phase gate before each linear step, matching the optoelectronic feedforward loop map of Wang et al. (*Phys. Rev. Lett.* **134**, 243805 (2025); `arXiv:2409.19693`, Eq. (1)):
$$
\psi(t+1) = U_{\mathrm{lin}} \mathcal{N}_g[\psi(t)], \qquad \mathcal{N}_g[\psi]_{x,y,s} = e^{i g |\psi_{x,y,s}|^2} \psi_{x,y,s}.
$$
We also test the site-wise cross-Kerr variant $\exp[i g (|\psi_{x,y,0}|^2 + |\psi_{x,y,1}|^2)]$. Because $\psi$ enters only through $g|\psi|^2$, we parameterize runs by the dimensionless initial peak Kerr phase $\phi_0 = g \max_{x,y,s} |\psi_0(x,y,s)|^2$ (for the even-sublattice $\sigma_y = 4.0$ `gap_plus` wavepacket, $\max|\psi_0|^2 = 0.122516$, so $\phi_0 = 1.0 \iff g = 8.162$). With $U_{\mathrm{lin}} \sim e^{-iE}$, positive $g > 0$ shifts the local quasienergy downward ($E \to E - g|\psi|^2$) toward the lower bulk edge ($\delta E_- = 0.480$), while $g < 0$ shifts it upward toward the upper bulk edge ($\delta E_+ = 0.656$).

### 2.1 Directionality, Edge Survival, and Escape Time

1. **Pure `gap_plus` wavepacket in the Hermitian limit ($\gamma_x = \gamma_y = 0$):**
   - **Directionality at moderate Kerr phase:** For $|\phi_0| \le 2$ at least 91.7% of the surviving edge light moves along $-y$ (minimum $91.7\%$ at $\phi_0 = -0.80$ across all 24 tested phases in `clean_wide_mf.json`, and $92.3\%$ at $\phi_0 = +2.00$ among the tabulated rows below); at $\phi_0 = +3$ the fraction is 68%. On the wide open-$x$ lattice ($L_x = 201, L_y = 461, T = 250$, `clean_wide_mf.json`, where open $x$-boundaries truncate rather than reflect outgoing bulk tails and probabilities are divided by the initial norm $1$; final norm $0.915$–$1.000$, verified in `extra_checks.json` against the causally closed $L_x = 501$ lattice where final norm $= 1.000000$ and $P_{\mathrm{edge}}(250), P_{\mathrm{fwd}}, P_{\mathrm{bwd}}$ agree to $\le 1.7 \times 10^{-16}$):
     | $\phi_0$ (rad) | $P_{\mathrm{edge}}(250)$ | $P_{\mathrm{fwd}}(-y)$ | $P_{\mathrm{bwd}}(+y)$ | $t_{90}$ | $\lvert\phi_0\rvert\,t_{90}$ | $t_{80}$ | $t_{50}$ | $C_{\mathrm{late,edge}}$ |
     |---:|---:|---:|---:|---:|---:|---:|---:|---:|
     | $-3.00$ | $0.1773$ | $0.1672$ | $0.0098$ | $6$ | $18.0$ | $9$ | $47$ | $+0.650$ |
     | $-1.50$ | $0.2291$ | $0.2203$ | $0.0084$ | $8$ | $12.0$ | $15$ | $68$ | $+0.625$ |
     | $-1.00$ | $0.1931$ | $0.1805$ | $0.0122$ | $12$ | $12.0$ | $20$ | $40$ | $+0.542$ |
     | $-0.50$ | $0.5121$ | $0.5113$ | $0.0008$ | $24$ | $12.0$ | $36$ | — | $+0.623$ |
     | $-0.30$ | $0.7174$ | $0.7170$ | $0.0004$ | $41$ | $12.3$ | $133$ | — | $+0.541$ |
     | $-0.20$ | $0.8715$ | $0.8713$ | $0.0002$ | $169$ | $33.8$ | — | — | $+0.592$ |
     | $-0.10$ | $0.9756$ | $0.9755$ | $0.0001$ | — | — | — | — | $+0.736$ |
     | $0.00$ | $0.9890$ | $0.9890$ | $0.0000$ | — | — | — | — | $+0.982$ |
     | $+0.10$ | $0.9313$ | $0.9312$ | $0.0001$ | — | — | — | — | $+0.785$ |
     | $+0.20$ | $0.7294$ | $0.7291$ | $0.0003$ | $44$ | $8.8$ | $83$ | — | $+0.721$ |
     | $+0.30$ | $0.5967$ | $0.5958$ | $0.0008$ | $27$ | $8.1$ | $38$ | — | $+0.693$ |
     | $+0.50$ | $0.4833$ | $0.4807$ | $0.0024$ | $17$ | $8.5$ | $24$ | $172$ | $+0.690$ |
     | $+0.80$ | $0.3893$ | $0.3856$ | $0.0035$ | $11$ | $8.8$ | $15$ | $75$ | $+0.582$ |
     | $+1.00$ | $0.3125$ | $0.3062$ | $0.0062$ | $9$ | $9.0$ | $14$ | $56$ | $+0.583$ |
     | $+2.00$ | $0.1922$ | $0.1773$ | $0.0145$ | $5$ | $10.0$ | $8$ | $28$ | $+0.665$ |
     | $+3.00$ | $0.3277$ | $0.2228$ | $0.0896$ | $3$ | $9.0$ | $7$ | $20$ | $+0.431$ |
     | $+4.00$ | $0.1867$ | $0.1766$ | $0.0089$ | $3$ | $12.0$ | $4$ | $22$ | $+0.626$ |

     In the spectral decomposition (`meanfield_results.json`, `1A_hermitian_sweep`, $T = 400$), projection onto the counter-propagating chiral edge branch `gap_minus` is **$\le 1.3 \times 10^{-6}$ ($0.0000$ at 4 decimals)** for all $|\phi_0| \le 8.0$ (only reaching $0.0070$ at $\phi_0 = +12.0$ and $0.0088$ at $\phi_0 = -12.0$). Thus, bulk leakage is the dominant loss channel—not backscattering into the opposite-chirality edge mode. The higher value at $\phi_0 = +3.0$ ($P_{\mathrm{edge}}(250) = 0.328$, $P_{\mathrm{bwd}} = 0.090$) depends on packet details and is not a robust feature.
   - **Smooth crossover, with $t_{90}$ roughly proportional to $1/|\phi_0|$ in a limited range:** Measurable bulk leakage occurs already at $|\phi_0| = 0.10$ (`bulk` $= 0.0182$ for $\phi_0 = +0.10$ vs $0.0050$ for $\phi_0 = -0.10$ at $T = 400$). For $\phi_0$ from $+0.2$ to $+1$ and from $-0.3$ to $-1.5$, the 90%-survival step is approximately
     $$
     |\phi_0|\,t_{90} = \begin{cases} 8.57 \pm 0.28 & (g > 0,\ \phi_0 \in [0.2, 1.0]), \\ 12.33 \pm 0.46 & (g < 0,\ \phi_0 \in [-1.5, -0.3]). \end{cases}
     $$
     This does not hold outside these windows ($|\phi_0|\,t_{90} = 33.8$ at $\phi_0 = -0.2$; 90% is never reached at $\pm 0.1$). The ratio $12.33 / 8.57 = 1.44$ is close to the ratio of distances to the upper and lower bulk band edges, $\delta E_+ / \delta E_- = 0.656 / 0.480 = 1.37$, which is suggestive but not derived. The values $t_{90}$ and $t_{80}$ are independent of $L_x$ across $L_x = 31, 41, 51, 201$ (`t80 = 10` at $\phi_0 = +1.5$, `t80 = 8` at $\phi_0 = +2.5$, `t90 = 17, t80 = 24` at $\phi_0 = +0.5$).
   - **At $\phi_0 = +0.5$ to $+1.5$ the escape depends mainly on peak phase $\phi_0$, not bare $g$ (width scan `1B`):** Varying wavepacket width $\sigma_y = 2, 4, 8$ ($4\times$ variation in bare $g$ at fixed $\phi_0$) changes $P_{\mathrm{edge}}(300)$ only slightly at $\phi_0 = +0.5, +1.0, +1.5$:
     - At $\phi_0 = +0.5$ ($g = 2.2, 4.1, 8.1$): $P_{\mathrm{edge}} = 0.6955, 0.6994, 0.7268$; `bulk` $= 0.4120, 0.4200, 0.3915$.
     - At $\phi_0 = +1.0$ ($g = 4.4, 8.2, 16.3$): $P_{\mathrm{edge}} = 0.5499, 0.5470, 0.5655$.
     - At $\phi_0 = +1.5$ ($g = 6.6, 12.2, 24.4$): $P_{\mathrm{edge}} = 0.4028, 0.3806, 0.3866$.
     It is width-sensitive at $\phi_0 = +3.0$ ($0.3790, 0.5061, 0.2956$) and at $\phi_0 = -1.0$ ($0.5558, 0.3071, 0.3784$).
   - **Late-time decay is slow:** On small reflecting boxes ($L_x = 41$, $T = 400$–$1000$), bulk radiation reflects off $x = \pm 20$ and returns to $x = 0$ at $t \sim 80$–$130$, producing an artificial positive late-time slope (`log_slope > 0` in `1A_long_T1000`). Replacing the outer bulk with an absorbing boundary outside $|x| \ge 50$ ($L_x = 141, L_y = 1201, T = 800$, `clean_wide_mf.json`) eliminates reflections and shows slow decay. Fits of $t^{-\alpha}$ over $t = 200$ to $800$ are listed below; they do not establish an asymptotic law, and a plateau is equally possible:
     - $\phi_0 = +0.2$: $P_{\mathrm{edge}}(800) = 0.7204$, $\alpha = 0.013$ ($R^2_{\mathrm{PL}} = 0.943$ vs $R^2_{\mathrm{exp}} = 0.858$), peak intensity $0.123 \to 0.0115$.
     - $\phi_0 = +0.3$: $P_{\mathrm{edge}}(800) = 0.5764$, $\alpha = 0.033$ ($R^2_{\mathrm{PL}} = 0.962$ vs $R^2_{\mathrm{exp}} = 0.891$).
     - $\phi_0 = +0.5$: $P_{\mathrm{edge}}(800) = 0.4557$, $\alpha = 0.056$ ($R^2_{\mathrm{PL}} = 0.979$ vs $R^2_{\mathrm{exp}} = 0.910$), $P_{\mathrm{fwd}} = 0.4538$, $P_{\mathrm{bwd}} = 0.0019$.
     - $\phi_0 = +0.8$: $P_{\mathrm{edge}}(800) = 0.3466$, $\alpha = 0.111$ ($R^2_{\mathrm{PL}} = 0.991$ vs $R^2_{\mathrm{exp}} = 0.935$), $P_{\mathrm{fwd}} = 0.3435$, $P_{\mathrm{bwd}} = 0.0030$.
     - $\phi_0 = -0.3$: $P_{\mathrm{edge}}(800) = 0.6232$, $\alpha = 0.125$ ($R^2_{\mathrm{PL}} = 0.997$ vs $R^2_{\mathrm{exp}} = 0.962$).
     - $\phi_0 = -0.5$: $P_{\mathrm{edge}}(800) = 0.4012$, $\alpha = 0.211$ ($R^2_{\mathrm{PL}} = 0.989$ vs $R^2_{\mathrm{exp}} = 0.925$).
     Shedding and longitudinal spreading lower $\max|\psi(t)|^2$ by $10$–$30\times$ over this time.
   - **Site-wise cross-Kerr (`1D`) agrees quantitatively:** At matched site-peak phase $\phi_{0,\mathrm{site}} = +0.5, +1.0, +1.5, +2.0$ ($T = 400, L_x = 41$), $P_{\mathrm{edge}} = 0.6895, 0.5064, 0.3660, 0.2926$ (`t80 = 22, 13, 11, 8`), closely matching bin-wise Kerr ($0.7121, 0.5642, 0.4000, 0.3411$; `t80 = 24, 14, 10, 8`).

2. **Kerr-induced directional contrast from local $(0, 0)$ injection:**
   On the wide open-$x$ lattice ($L_x = 201, L_y = 461, T = 200$, final norm $= 0.995$–$0.997$), the symmetric Lin–Yi–Xue initial state $(|0\rangle + i|1\rangle)/\sqrt{2}$ at $(0, 0)$ yields exact zero contrast at $\phi_0 = 0$ ($P_{+y} = P_{-y} = 0.3116$), but develops a directional edge contrast that is antisymmetric under $\phi_0 \to -\phi_0, y \to -y$ and changes sign with strength for $g \neq 0$:
   - $\phi_0 = +0.25, +0.50, +0.75, +1.00$: contrast $= +0.0359, +0.0614, +0.0685, +0.0526$ ($+y$ favored because $g > 0$ shifts `gap_plus` downward into the bulk edge at $\delta E_- = 0.480$ while shifting `gap_minus` away from its lower edge at $0.656$);
   - $\phi_0 = +1.50, +2.00$: contrast reverses to $-0.0758, -0.1031$ ($-y$ favored at stronger Kerr phase);
   - $\phi_0 < 0$: exact opposite sign to all 4 digits (e.g., $\phi_0 = -0.75 \to -0.0685$, $\phi_0 = -2.00 \to +0.1031$).

3. **Non-Hermitian directional edge flow ($\gamma_x = \gamma_y = 0.1$):**
   Loss acts very differently depending on whether nonlinearity is passive or gain-compensated:
   - **Passive loss ($M_j' = e^{-|\gamma_j|} M_j$, bare Kerr $e^{ig|\psi_{\mathrm{raw}}|^2}$):** Total intensity decays exponentially (`raw_norm2` $\sim 10^{-25}$ at $T = 200$), switching off the Kerr phase. For both local $(0, 0)$ injection and pure `gap_plus` wavepackets, dynamics reverts to the linear directional edge flow: $P_{\mathrm{edge}} = 0.9890$–$0.9895$ (local, $T = 200$, $v_{\mathrm{all}} = -0.658$) and $0.9800$–$0.9892$ (`gap_plus`, $C_{\mathrm{late}} \approx 1.00$).
   - **Gain-compensated / normalized feedforward Kerr ($e^{ig|\psi_{\mathrm{raw}}|^2/\|\psi_{\mathrm{raw}}\|^2}$, as in `arXiv:2409.19693`):** Nonlinearity stays active at all $t$. On $L_x = 45$ (`1C_local_injection`, $T = 200$), the preferred $-y$ flow survives strongly ($P_{\mathrm{edge}} = 0.8445$ at $\phi_0 = +0.5$, $0.7868$ at $+1.0$, $0.7601$ at $+2.0$, $0.5588$ at $+3.0$, $v_{\mathrm{all}} = -0.552$ to $-0.603$; with $\gamma_x = 0, \gamma_y = 0.1$ giving even higher $P_{\mathrm{edge}} = 0.858$–$0.975$). On wide $L_x = 101$ (`nh_exact_wp_T200`, exact non-Hermitian eigenmode input, $T = 200$), the surviving edge light (not the injected light) flows along $-y$ (`bwd = 0.0000` identically for all $\phi_0 \in [-2, +3]$, $C_{\mathrm{late,edge}} = +0.941$ to $+1.003$), while the bulk radiation shed by Kerr nonlinearity experiences transient convective NHSE amplification toward $x = -L_x/2$ ($x_{\mathrm{cm}} = -16.6$ to $-25.7$), lowering instantaneous $P_{\mathrm{edge}}(200)$ to $0.29$–$0.58$ until edge gain ($\mathrm{Im}\,E = +0.0668 > +0.0509$ full-BZ interior bulk) overtakes the finite-box skin pileup. Starting in the suppressed `+y` (`gap_minus`) branch leaves the surviving edge intensity in the favored $-y$ direction (`C_late_edge = -0.92` to `-1.01`).

### 2.2 Floquet-Bogoliubov Stability Analysis

![BdG MI and phase-dependent collisions](fig2_bdg_and_collisions.png)

We continue the $y$-translation-invariant nonlinear Bloch edge state $U_{\mathrm{lin}}(k_y = 0) e^{ig|u|^2} u = e^{-i\mu} u$ ($\|u\|^2 = 1$, $\gamma = 0$) from `gap_plus` via damped SCF iteration (`stability_and_collisions.py`, residual $8.7 \times 10^{-12}$ on $L_x = 37$ and $< 10^{-8}$ along the branch), and construct the exact $4 L_x \times 4 L_x$ Floquet-Bogoliubov monodromy matrix $J(q)$ for perturbations $\delta\psi(x, y) = e^{i q y} p(x) + e^{-i q y} h^*(x)$:
$$
J(q) = \begin{pmatrix} e^{+i\mu} U(q) & 0 \\ 0 & e^{-i\mu} U^*(-q) \end{pmatrix} \begin{pmatrix} \mathrm{diag}[e^{i\alpha}(1+i\alpha)] & \mathrm{diag}[e^{i\alpha}(i g u^2)] \\ \mathrm{diag}[e^{-i\alpha}(-i g u^{*2})] & \mathrm{diag}[e^{-i\alpha}(1-i\alpha)] \end{pmatrix}, \qquad \alpha_a = g|u_a|^2.
$$
**Exact self-checks:** $U(2L_x, 2L_x)$ pseudo-unitarity error $\|J^\dagger \Sigma_z J - \Sigma_z\|_{\max} = 9.99 \times 10^{-16}$ (interior modes), Goldstone phase-mode residual $\|J(0)(iu, -iu^*)^T - (iu, -iu^*)^T\| = 8.71 \times 10^{-12}$, and direct finite-difference check against full 2D nonlinear step evolution: $3.35 \times 10^{-11}$.

**Growth at every tested amplitude.** This is numerical linear stability of the infinite uniform edge wave, consistent with Lumer et al. (*Phys. Rev. A* **94**, 021801 (2016)), who found extended nonlinear topological edge modes to be always unstable. It is not a proof that no threshold exists, and a finite pulse at $|\phi_0| = 0.1$ still keeps 93–98% on the edge for 250 steps.
- Writing $\phi_{\mathrm{ref}} = g \max_a |u_0(a)|^2$ (with $\max|u_0|^2 = 0.43644$ at $L_x = 31$), the maximum growth rate $\Gamma_{\mathrm{MI}} = \max_q \ln|\lambda(q)|$ is positive at every tested amplitude down to $|\phi_{\mathrm{ref}}| = 0.05$:
  - $g > 0$: $\Gamma_{\mathrm{MI}}(+0.05) = 0.0242$, $\Gamma_{\mathrm{MI}}(+0.10) = 0.0395$, $\Gamma_{\mathrm{MI}}(+0.20) = 0.0567$, $\Gamma_{\mathrm{MI}}(+0.30) = 0.0638$, $\Gamma_{\mathrm{MI}}(+0.50) = 0.0894$ (branch loses convergence past $\phi_{\mathrm{ref}} = +0.50$ as $\mu = +0.552$ approaches the bulk edge $0.368$).
  - $g < 0$: $\Gamma_{\mathrm{MI}}$ stays small up to $-0.20$ ($\Gamma_{\mathrm{MI}}(-0.05) = 0.0044$, $-0.10 \to 0.0066$, $-0.15 \to 0.0092$, $-0.20 \to 0.0191$), then jumps sharply at $-0.25$ ($0.0436$) and grows linearly to $\Gamma_{\mathrm{MI}}(-0.50) = 0.1244$ and $\Gamma_{\mathrm{MI}}(-0.90) = 0.2303$ ($\mu = +1.372$).
- **Unstable modes (`extra_checks.json`):** Every unstable eigenvector carries exact Krein-symmetric weight `particle_weight = 0.5000` (0.4996 at $+0.50$). At $\phi_{\mathrm{ref}} = +0.05$, both components are edge-localized (`p_edge = 0.9954, h_edge = 0.9462`, $q^* = 2.444$), which suggests an edge-edge parametric instability; by $\phi_{\mathrm{ref}} = +0.50$, the particle component hybridizes strongly with the bulk (`p_edge = 0.6285`, 37% bulk). At $|\phi_{\mathrm{ref}}| = 0.20$, $\Gamma_{\mathrm{MI}}(+0.20)/\Gamma_{\mathrm{MI}}(-0.20) = 2.97$, comparable to the $3.0\times$ larger bulk leakage observed directly in wavepacket evolution (`0.1722` vs `0.0570` at $T = 400$).

### 2.3 Two-Pulse Phase-Dependent Nonlinear Collisions

We adapt the interference-controlled scattering mechanism of Michen and Budich (*Phys. Rev. A* **108**, L021501 (2023); `arXiv:2305.08912`) to the discrete-time Lin–Yi–Xue loop ($L_x = 41, L_y = 201, T = 100$, 24 phases $\Delta \in [0, 2\pi)$):
1. **Chiral edge vs magnetically confined bulk-cyclotron site (`x = -2, y = 0`):**
   - At $\phi_e = 0.00$: downstream edge transmission $T_{\downarrow} \in [1.0906, 1.0930]$ (swing $0.0024$), $P_{\mathrm{bulk}} \in [0.5195, 0.5201]$ (linear superposition).
   - At $\phi_e = +0.50$: $T_{\downarrow} \in [0.5217, 0.6217]$ (swing $0.1000$), $R_{\uparrow} \in [0.1751, 0.2351]$, and **$P_{\mathrm{bulk}} \in [0.5864, 0.9106]$ (swing $0.3242$)**, with an abrupt change near $\Delta \approx 1.2\pi$.
   - At $\phi_e = +1.00$: $T_{\downarrow} \in [0.4454, 0.5777]$ (swing $0.1323$), $R_{\uparrow} \in [0.1119, 0.3145]$ (swing $0.2026$), $P_{\mathrm{bulk}} \in [0.7839, 1.0379]$.
2. **Co-propagating overtaking edge-edge collision (`gap_plus`, $k_y = 0$ at $v = -0.667$ overtaking $k_y = +0.7$ at $v = -0.312$):**
   - At $\phi_s = 0.00$: $P_{\mathrm{edge}} \in [0.9459, 0.9479]$ (swing $0.0020$), `gap_minus = 0.0000`.
   - At $\phi_s = +1.00$: **$P_{\mathrm{edge}} \in [0.2496, 0.3813]$ (swing $0.1317$)**, `gap_minus = 0.0000`.
   - At $\phi_s = +2.00$: $P_{\mathrm{edge}} \in [0.2135, 0.3005]$ (swing $0.0870$), `gap_minus = 0.0000`.
3. **Head-on edge-edge collision (`gap_plus` vs `gap_minus`):** Much weaker phase modulation (`swing = 0.0090` at $\phi_s = \pm 0.50$, `0.0262` at $\phi_s = \pm 1.50$) because the brief crossing ($\sim 4$ steps at relative speed $1.333$) and $1.696$ rad quasienergy mismatch wash out interference. Exact mirror symmetry ($\phi_s \to -\phi_s$, $\mathrm{asym} \to -\mathrm{asym}$) holds to 4+ decimal places.

---

## 3. Part II: Exact Two-Photon Interacting Quantum Walk

We model an instantaneous, mode-preserving bin-wise photon-number-selective phase gate per time bin (the exact interaction gate proposed for time-bin waveguide networks in Zheng et al., `arXiv:2504.15441v3`, 2025):
$$
K_U = \exp\!\left(i \frac{U}{2} \sum_{x,y,s} \hat{n}_{x,y,s}(\hat{n}_{x,y,s} - 1)\right), \qquad \mathcal{U}_2(U) = (U_{\mathrm{lin}} \otimes U_{\mathrm{lin}}) K_U.
$$
Using the exact bosonic symmetric-matrix representation $|\Psi\rangle = \frac{1}{\sqrt{2}} \sum_{a,b} \Psi_{ab} a^\dagger b^\dagger |0\rangle$ ($\Psi^T = \Psi$, $M = 2 L_x L_y$), the linear step is $\Psi \mapsto U_{\mathrm{lin}} \Psi U_{\mathrm{lin}}^T$ and $K_U$ simply multiplies the diagonal entries $\Psi_{aa} \mapsto e^{iU}\Psi_{aa}$. Observables are exact: raw two-photon no-jump survival $S_2(t) = \|\Psi(t)\|_F^2$, conditional single-particle marginal $p_1(a) = \sum_b |\Psi_{ab}|^2 / S_2$, doublon fraction $P_{\mathrm{doub}} = \sum_a |\Psi_{aa}|^2 / S_2$, edge-edge/edge-bulk/bulk-bulk pair fractions ($P_{ee} + P_{eb} + P_{bb} = 1$), and normalized edge coincidence ratio $g^{(2)}(0)_{\mathrm{edge}} = \sum_y G^{(2)}_{\mathrm{edge}}(y, y) / \sum_y [p_{1,\mathrm{edge}}(y)]^2$ (identically $1.000$ for any uncorrelated two-boson product state at $U = 0$).

**Exact verification and lattice sizing:** Against an explicit orthonormal Fock-space `Sym^2` implementation ($M = 30$, $\dim = 465$, non-Hermitian $\gamma_x = 0.05, \gamma_y = 0.08$, $U = 1.37$, 8 steps): state error $= 5.41 \times 10^{-16}$, symmetry error $= 4.91 \times 10^{-18}$, norm error $= 0.0$, unitary conservation (10 steps, PBC) $= 1.14 \times 10^{-14}$. Under OBC in $x$, the shift operator $S_x$ truncates (rather than reflects) any amplitude stepping past $|x| = (L_x - 1)/2$; on small lattices ($L_x = 19$–$23$) bulk-scattered waves reach that boundary, reducing the lossless pair norm $S_2$ below $1$ and biasing observables normalized by $S_2$. To prevent amplitude from reaching the open $x$-boundary or wrapping in $y$, we run all $T = 32$ wavepacket and head-on evolutions on $L_x = 57, L_y = 65$ ($M = 7,410$, $\dim \mathrm{Sym}^2 = 27,457,755$, outer-$x$ boundary probability $\le 4.5 \times 10^{-7}$, verified against $L_x = 45, 69$ and $L_y = 75$) and all $T = 26$ local-injection evolutions on $L_x = 57, L_y = 55$ ($M = 6,270$, $\dim \mathrm{Sym}^2 = 19,659,585$), which strictly contains the exact causal light cone $|x|, |y| \le 26$ (outer-$x$ boundary probability $= 0$ identically).

![Exact two-photon separation, doublon survival, coincidences, and postselected antibunching](fig3_twophoton_results.png)

### 3.1 Hermitian Two-Photon Transport: `U ≠ 0` vs `U = 0` from Identical Initial States

For every lossless run below, we report the final two-photon pair norm $S_2(T) = \|\Psi(T)\|_F^2$ alongside the observables.

1. **Two identical photons in the same `gap_plus` chiral edge wavepacket ($\sigma_y = 1.5, y_0 = +12, L_x = 57, L_y = 65, T = 32$, $\dim = 27,457,755$, `twophoton_clean_and_spectrum.json`):**
   | $U$ | $S_2(32)$ | $P_{\mathrm{edge}}^{(1)}$ | $P_{ee}$ | $P_{eb}$ | $P_{bb}$ | $P_{\mathrm{doub}}$ | $\bar{v}_y$ | $\bar{v}_{\mathrm{doub}}$ | $\sigma_y$ | $\langle\lvert\Delta y\rvert\rangle$ | $g^{(2)}(0)_{\mathrm{edge}}$ | $\lvert\langle\Psi_0\vert\Psi_U\rangle\rvert$ |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | $0$ | $0.99998$ | $0.9742$ | $0.9491$ | $0.0503$ | $0.0007$ | $0.0564$ | $-0.5726$ | $-0.6139$ | $4.409$ | $4.383$ | $1.0000$ | $1.0000$ |
   | $+\pi/4$ | $0.99998$ | $0.7770$ | $0.6359$ | $0.2822$ | $0.0819$ | $0.0116$ | $-0.4143$ | $-0.2187$ | $8.432$ | $6.140$ | $0.3725$ | $0.5464$ |
   | $+\pi/2$ | $0.99998$ | $0.7434$ | $0.6046$ | $0.2776$ | $0.1178$ | $0.0135$ | $-0.3666$ | $-0.1445$ | $9.705$ | $6.515$ | $0.3904$ | $0.5307$ |
   | $+\pi$ | $0.99998$ | $0.7341$ | $0.6015$ | $0.2652$ | $0.1332$ | $0.0132$ | $-0.3346$ | $-0.0027$ | $10.774$ | $6.767$ | $0.3568$ | $0.5318$ |
   | $-\pi/4$ | $0.99998$ | $0.8094$ | $0.6884$ | $0.2420$ | $0.0696$ | $0.0441$ | $-0.3997$ | $-0.2558$ | $8.843$ | $5.781$ | $1.5420$ | $0.5321$ |
   | $-\pi/2$ | $0.99998$ | $0.7684$ | $0.6310$ | $0.2748$ | $0.0942$ | $0.0245$ | $-0.3330$ | $+0.0033$ | $10.741$ | $6.441$ | $0.8036$ | $0.5484$ |

   - **Norm conservation and lattice convergence:** Across all six $U$ values at $(L_x, L_y) = (57, 65)$, the final pair norm is $S_2(32) = 0.999980$ (outer-$x$ boundary probability $4.4\times 10^{-7}$); the $2.0\times 10^{-5}$ deficit from $1$ is already present identically at $U = 0$ ($|S_2(U) - S_2(0)| < 10^{-8}$) from the broad-$k_y$ tail of the narrow $\sigma_y = 1.5$ packet and shrinks to $1.3\times 10^{-5}$ at $L_x = 69$. At $U = \pi$, the observables are converged across $(L_x, L_y) = (45, 55), (45, 65), (57, 65), (69, 65)$: $S_2 = 0.99993, 0.99993, 0.99998, 0.99999$, $P_{\mathrm{edge}}^{(1)} = 0.7341, 0.7341, 0.7341, 0.7342$, $P_{ee} = 0.6016, 0.6016, 0.6015, 0.6015$, and $\bar{v}_y = -0.3339, -0.3343, -0.3346, -0.3347$ (where the $-0.0004$ shift from $L_y = 55$ to $65$ removes a small $0.1\%$ leading-tail displacement wrap in $\bar{v}_y$; `extra_checks.json` confirms $L_y = 65$ matches $L_y = 75$ to 6 significant digits).
   - **Bulk scattering and slowdown:** Positive-phase interaction ($U = +\pi/4$ to $\pi$) scatters $20$–$24\%$ of single-photon weight and $31$–$35\%$ of two-photon edge-edge weight out of the edge ($P_{eb}$ grows $5.3\times$ and $P_{bb}$ grows $200\times$ at $U = \pi$), slows the mean chiral velocity from $-0.5726$ to $-0.3346$ ($-42\%$), and more than doubles spatial dispersion ($\sigma_y: 4.41 \to 10.77$). The residual doublon fraction is nearly stationary ($\bar{v}_{\mathrm{doub}} = -0.0027$ at $U = \pi$ and $+0.0033$ at $U = -\pi/2$, vs $-0.6139$ at $U = 0$).
   - **Sign-asymmetric antibunching vs bunching:** For $U = +\pi/4, +\pi/2, +\pi$, the two photons are antibunched on the edge ($g^{(2)}(0)_{\mathrm{edge}} = 0.357$–$0.390$, $P_{\mathrm{doub}}$ suppressed $4.2$–$4.9\times$). By contrast, for $U = -\pi/4$, the photons **bunch** on the edge ($g^{(2)}(0)_{\mathrm{edge}} = 1.542$, $P_{\mathrm{doub}} = 0.0441$ — $4.1\times$ higher $g^{(2)}(0)_{\mathrm{edge}}$ than $+\pi/4$). For wider $\sigma_y = 3.0$ ($L_x = 57, L_y = 65, T = 32$, `twophoton_extras.json`, $S_2(32) = 1.000000$ for all $U$, outer-$x$ boundary probability $< 10^{-9}$), the same contrast sharpens further:
     - $U = 0$: $S_2 = 1.000000$, $P_{\mathrm{edge}}^{(1)} = 0.9900$, $P_{ee} = 0.9802$, $\bar{v}_y = -0.6441$, $P_{\mathrm{doub}} = 0.0622$, $g^{(2)}(0)_e = 1.000$;
     - $U = +\pi/4$: $S_2 = 1.000000$, $P_{\mathrm{edge}}^{(1)} = 0.8399$, $P_{ee} = 0.7419$, $\bar{v}_y = -0.4980$, $P_{\mathrm{doub}} = 0.0092$, $g^{(2)}(0)_e = 0.261$;
     - $U = \pi$: $S_2 = 1.000000$, $P_{\mathrm{edge}}^{(1)} = 0.8331$, $P_{ee} = 0.7501$, $\bar{v}_y = -0.4621$, $P_{\mathrm{doub}} = 0.0094$, $g^{(2)}(0)_e = 0.217$;
     - $U = -\pi/4$: $S_2 = 1.000000$, $P_{\mathrm{edge}}^{(1)} = 0.8700$, $P_{ee} = 0.7945$, $\bar{v}_y = -0.4906$, $P_{\mathrm{doub}} = 0.0299$, $g^{(2)}(0)_e = 0.722$.
     Site-wise cross-polarization interaction (`cross_pol_vs_bin_wp_Upi`, $L_x = 57, L_y = 65, T = 32, U = \pi$, $S_2 = 0.99998$ for both) gives comparable edge survival ($P_{\mathrm{edge}}^{(1)} = 0.7516$ vs $0.7341$, $P_{ee} = 0.6136$ vs $0.6015$) and stronger antibunching ($g^{(2)}(0)_e = 0.203$ vs $0.357$).

2. **Two photons injected at the same edge site $(0, 0)$ (Lin–Yi–Xue 2023 input, $L_x = 57, L_y = 55, T = 26$, $\dim = 19,659,585$, exact causal light cone $|x|, |y| \le 26$):**
   Every lossless run below has exact final pair norm $S_2(26) = 1.000000$ (to $10^{-14}$) and outer-$x$ boundary probability $= 0$.
   - For $(|0\rangle + i|1\rangle)/\sqrt{2}$ (`clean_loc00_T26` and `local_coin_compare_T26`): $P_{\mathrm{edge}}^{(1)}$ drops from $0.7178$ ($U = 0$, $P_{ee} = 0.5152, P_{eb} = 0.4052, P_{bb} = 0.0797, P_{\mathrm{doub}} = 0.0240$) to $0.6503$ ($U = \pm\pi/4$), $0.6097$ ($U = \pi/2$), and $0.5468$ ($U = \pi$, $P_{ee} = 0.3302, P_{eb} = 0.4334, P_{bb} = 0.2365$, a $3.0\times$ jump in $P_{bb}$; $P_{\mathrm{doub}} = 0.0350$, overlap with $U = 0$ drops to $0.1274$). In contrast to the pure `gap_plus` wavepacket, local injection yields **edge bunching** ($g^{(2)}(0)_{\mathrm{edge}} = 1.597, 1.509, 1.562$ at $U = \pi/4, \pi/2, \pi$) and exact mirror symmetry $U \to -U, y \to -y$ (at $U = +\pi/4$, $P_{-y} = 0.3050, P_{+y} = 0.3125$; at $U = -\pi/4$, $P_{-y} = 0.3125, P_{+y} = 0.3050$).
   - For pure $|0\rangle$ (`local_coin_compare_T26`, $S_2(26) = 1.000000$ for all $U$): $U = 0$ is strongly unidirectional ($P_{\mathrm{edge}}^{(1)} = 0.7178$, $P_{-y} = 0.6676, P_{+y} = 0.0330$, $20.3\times$ contrast, $g^{(2)}(0)_e = 1.000$), whereas $U = \pi$ drops $P_{\mathrm{edge}}^{(1)}$ to $0.5163$, nearly removes the directional bias ($P_{-y} = 0.2478, P_{+y} = 0.2194$, $1.13\times$ contrast), and produces strong edge bunching ($g^{(2)}(0)_e = 2.447$; reaching $3.062$ at $U = -\pi/4$ where $P_{\mathrm{edge}}^{(1)} = 0.6515$, and $1.761$ at $U = +\pi/4$ where $P_{\mathrm{edge}}^{(1)} = 0.5730$).

3. **Head-on two-photon collision $|1_+, 1_-\rangle$ ($\sigma_y = 2.0, y_0 = \pm 8, L_x = 57, L_y = 65, T = 32$, no classical relative phase $\Delta$, `twophoton_extras.json`):**
   Every run keeps final pair norm $S_2(32) = 0.999999$ (outer-$x$ boundary probability $2.0 \times 10^{-8}$):
   - $U = 0$: $S_2 = 0.999999$, $P_{\mathrm{edge}}^{(1)} = 0.9881$, $P_{ee} = 0.9764$, $P_{eb} = 0.0235$, $P_{bb} = 0.0001$.
   - $U = \pi/4$: $S_2 = 0.999999$, $P_{\mathrm{edge}}^{(1)} = 0.9480$, $P_{ee} = 0.9225$, $P_{eb} = 0.0511$, $P_{bb} = 0.0264$, overlap $= 0.9568$.
   - $U = \pm\pi/2$: $S_2 = 0.999999$, $P_{\mathrm{edge}}^{(1)} = 0.8844$, $P_{ee} = 0.8381$, $P_{eb} = 0.0926$, $P_{bb} = 0.0693$, overlap $= 0.8685$.
   - $U = \pi$: $S_2 = 0.999999$, $P_{\mathrm{edge}}^{(1)} = 0.6804$, $P_{ee} = 0.5853$, $P_{eb} = 0.1901$, $P_{bb} = 0.2246$, overlap $= 0.5591$.
   Thus, a single head-on two-photon collision at $U = \pi$ lowers single-photon edge probability by $30.8$ percentage points relative to $U = 0$ (leaving $32.0\%$ in the bulk) and lowers pair-in-edge probability $P_{ee}$ by $39.1$ percentage points (leaving $41.5\%$ with at least one photon in the bulk), without any fixed classical phase.

### 3.2 Two-Photon Continuum at $K_y = 0$ (`α_0 = 1/3`)

We derive the exact Hermitian rank-$2L_x$ Lippmann–Schwinger secular equation for two-photon bound states at fixed center-of-mass momentum $K_y$:
$$
H_{\mathrm{eff}}(E, K_y)\, v = -\frac{1}{2} \cot\!\left(\frac{U}{2}\right) v, \qquad H_{\mathrm{eff}}(E, K_y) = \frac{1}{2 L_y} \sum_{k_1} \sum_{\alpha,\beta} \cot\!\left(\frac{E - E_\alpha(k_1) - E_\beta(K_y - k_1)}{2}\right) \mathbf{m}_{\alpha\beta}(k_1)\mathbf{m}_{\alpha\beta}^\dagger(k_1),
$$
where $[\mathbf{m}_{\alpha\beta}(k_1)]_a = v^{(1)}_{a,\alpha}(k_1) v^{(1)}_{a,\beta}(K_y - k_1)$ uses unitary Schur bases to handle degeneracies. Against exact unitary `Sym^2` diagonalization ($L_x = 6, L_y = 9, K_y = 0$, `twophoton_clean_and_spectrum.py`), this reproduces both bound-resonance quasienergies and exact doublon fractions $P_{\mathrm{doub}} = [4\sin^2(U/2)\, v^\dagger(-dH_{\mathrm{eff}}/dE)v]^{-1}$ to machine precision:
- $U = \pi$: $E_b = +0.72332545$, $P_{\mathrm{doub}}^{\mathrm{ED}} = P_{\mathrm{doub}}^{\mathrm{LS}} = 0.27623950$, residual $= 1.32 \times 10^{-15}$;
- $U = \pi/2$: $E_b = +0.65095322$, $P_{\mathrm{doub}}^{\mathrm{ED}} = P_{\mathrm{doub}}^{\mathrm{LS}} = 0.37977009$, residual $= 4.44 \times 10^{-15}$;
- $U = -\pi/4$: $E_b = -1.07011919$, $P_{\mathrm{doub}}^{\mathrm{ED}} = P_{\mathrm{doub}}^{\mathrm{LS}} = 0.47766808$, residual $= 8.88 \times 10^{-15}$.

Scanning the full two-photon continuum at $K_y = 0$ ($L_x = 13, L_y = 41$, `extra_checks.json`) shows no sizeable full quasienergy gap on this lattice: the largest gap in `bulk_bulk` is $0.0548$ rad, in `edge_bulk` is $0.0270$ rad, in `edge_edge` is $0.0845$ rad, and in the total continuum is only $0.0123$ rad. This is consistent with finite-lifetime resonances instead of gapped two-photon bound states at $K_y = 0$, and with the observed scattering of pairs into the bulk. Other $K_y$ were not scanned.

### 3.3 Two-Photon Walk with Passive Loss (Postselected)

With passive loop loss ($\gamma_x = \gamma_y = 0.1$, $M_j' = e^{-|\gamma_j|} M_j$), all conditional quantities below are postselected on both photons surviving, which has probability about $10^{-8}$ at $T = 26$–$32$. Because $\gamma_x = +0.1$ amplifies bulk waves moving toward $-x$, lattices narrower than the bulk spread truncate that tail at $x = -(L_x-1)/2$, artificially lowering $S_2$ and inflating $P_{\mathrm{edge}}^{(1)}$. We therefore use $L_x = 57, L_y = 65$ for $T = 32$ wavepackets ($\dim = 27,457,755$) and $L_x = 57, L_y = 55$ for $T = 26$ local injection ($\dim = 19,659,585$, strictly containing $|x|, |y| \le 26$), and report explicit $L_x$ convergence (`twophoton_clean_and_spectrum.json`):

1. **Pure `gap_plus` chiral edge wavepacket ($\sigma_y = 1.5, T = 32, L_x = 57, L_y = 65$):**
   | $U$ | Raw $S_2(32)$ | $S_2 / S_2(0)$ | Cond. $P_{\mathrm{edge}}^{(1)}$ | Cond. $P_{\mathrm{doub}}$ | Cond. $\bar{v}_y$ | Cond. $g^{(2)}(0)_{\mathrm{edge}}$ |
   |---:|---:|---:|---:|---:|---:|---:|
   | $0$ | $1.9932 \times 10^{-8}$ | $1.0000$ | $0.9839$ | $0.06947$ | $-0.6329$ | $1.00000$ |
   | $+\pi/2$ | $1.1015 \times 10^{-8}$ | $0.5526$ | $0.9592$ | $0.00056$ | $-0.6214$ | $0.00879$ |
   | $+\pi$ | $1.0855 \times 10^{-8}$ | $0.5446$ | $0.9626$ | $0.00061$ | $-0.6223$ | $0.00462$ |
   | $-\pi/4$ | $1.1008 \times 10^{-8}$ | $0.5523$ | $0.9667$ | $0.00400$ | $-0.6207$ | $0.07383$ |

   Because colliding pairs scatter into bulk states with strictly smaller gain ($\mathrm{Im}\,E_{\mathrm{bulk}} \le +0.0509 < +0.0668$ across the full BZ), loss filters out most scattered pairs in the postselected ensemble: the conditional edge fraction stays at $96.3\%$ and chiral speed at $98.3\%$ of the linear speed ($-0.6223$ vs $-0.6329$), while doublons are suppressed **$114\times$** and $g^{(2)}(0)_{\mathrm{edge}}$ drops **$216\times$** to **$0.00462$** at $U = \pi$ (and turns the Hermitian-*bunched* $U = -\pi/4$ state into a $13.5\times$ antibunched state, $g^{(2)}(0)_{\mathrm{edge}} = 0.0738$).

   **Width convergence ($U = \pi, T = 32$):** Across $L_x = 45, 57, 69$, where the open $x$-boundary lies outside the bulk spread (outer-$x$ probability $\le 4.8 \times 10^{-5}$), all observables converge to 3–4 significant digits:
   | $(L_x, L_y)$ | $S_2(\pi)$ | $S_2(\pi)/S_2(0)$ | Cond. $P_{\mathrm{edge}}^{(1)}$ | Cond. $P_{\mathrm{doub}}$ | Cond. $\bar{v}_y$ | Cond. $g^{(2)}(0)_{\mathrm{edge}}$ | Outer-$x$ prob. |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | $(45, 55)$ | $1.0853 \times 10^{-8}$ | $0.5445$ | $0.9627$ | $0.000610$ | $-0.6199$ | $0.00462$ | $4.8 \times 10^{-5}$ |
   | $(45, 65)$ | $1.0853 \times 10^{-8}$ | $0.5445$ | $0.9627$ | $0.000610$ | $-0.6224$ | $0.00462$ | $4.8 \times 10^{-5}$ |
   | $(57, 65)$ | $1.0855 \times 10^{-8}$ | $0.5446$ | $0.9626$ | $0.000610$ | $-0.6223$ | $0.00462$ | $4.3 \times 10^{-7}$ |
   | $(69, 65)$ | $1.0856 \times 10^{-8}$ | $0.5446$ | $0.9625$ | $0.000609$ | $-0.6223$ | $0.00463$ | $2.6 \times 10^{-7}$ |

2. **Local site $(0, 0)$ injection (two-photon analogue of Lin–Yi–Xue Fig. 4f, $T = 26, L_x = 57, L_y = 55$, outer-$x$ boundary probability $= 0$):**
   - $U = 0$: $S_2 = 4.4567 \times 10^{-8}$, $P_{\mathrm{edge}}^{(1)} = 0.7960$, $P_{-y} = 0.7845$, $P_{+y} = 0.0088$ ($89\times$ directional contrast), $P_{\mathrm{doub}} = 0.1093$, $\bar{v}_y = -0.5089$, $g^{(2)}(0)_e = 1.000$.
   - $U = \pi/2$: $S_2 = 1.9119 \times 10^{-8}$ ($0.4290\times$, $2.33\times$ lower), $P_{\mathrm{edge}}^{(1)} = 0.4883$, $P_{-y} = 0.4563$, $P_{+y} = 0.0201$ ($22.7\times$), $P_{\mathrm{doub}} = 0.0179$, $\bar{v}_y = -0.3444$, $g^{(2)}(0)_e = 1.226$.
   - $U = \pi$: $S_2 = 1.6150 \times 10^{-8}$ (**$0.3624\times$, $2.76\times$ lower survival**), $P_{\mathrm{edge}}^{(1)} = 0.3389$, $P_{-y} = 0.3054$, $P_{+y} = 0.0210$ ($14.6\times$), $P_{\mathrm{doub}} = 0.0293$, $\bar{v}_y = -0.2951$, $g^{(2)}(0)_e = 1.177$.

   Across $L_x = 45, 53, 57$ ($L_y = 55$), $S_2(0) = 4.4567 \times 10^{-8}$, $S_2(\pi) = 1.6150 \times 10^{-8}$, $S_2(\pi)/S_2(0) = 0.3624$, and $P_{\mathrm{edge}}^{(1)} = 0.3389$ are converged to 5 significant digits (and identical to machine precision for $L_x \ge 53$, since $|x| \le 26$ is the exact causal light cone at $T = 26$). Because $\gamma_x = +0.1$ amplifies bulk-scattered photons toward $-x$ ($\langle x \rangle = -6.27$ at $U = \pi$), wide lattices are essential to retain the full bulk contribution to $S_2$ and $P_{\mathrm{edge}}^{(1)}$.

---

## 4. Scope, Limitations, and What Remains Open

- **Scope:** One flux value, one domain wall, mostly one pulse shape, and $T \le 32$ steps for two photons. All calculations use the 2D Lin–Yi–Xue (2023) step operator at $\alpha_0 = 1/3$ (Hadamard coin, single domain wall at $x = 0$, OBC in $x$, PBC in $y$). Mean-field results use local bin-wise Kerr (plus site-wise cross-Kerr check); two-photon results use the instantaneous, mode-preserving bin-wise phase gate $K_U = \exp[i\frac{U}{2}\sum_a \hat{n}_a(\hat{n}_a - 1)]$ (plus site-wise cross-polarization check).
- **What remains open:**
  1. Non-Markovian continuous-time atom-mediated photon-photon scattering with pulse-shape distortion and finite cavity-QED delay (as in Zheng & Waks, `arXiv:2201.11301`), coupled directly into a 2D fiber-loop network.
  2. Multi-photon ($N \ge 3$) strongly correlated dynamics and fractional quantum Hall / Laughlin-like state preparation in 2D time-multiplexed walks.
  3. Other flux values $\alpha_0$ (e.g., searching for a step map whose two-photon bulk-bulk continuum opens a true full gap supporting infinitely long-lived chiral edge doublons) and loss-induced non-Bloch topological transitions at large $\gamma_{x,y}$.
  4. Experimental demonstration in a 2D time-multiplexed loop with optoelectronic feedforward Kerr or atom-coupled time-bin phase gates.

## 5. Related Work

- Lin, Yi, Xue, *Manipulating non-reciprocity in a two-dimensional magnetic quantum walk*, Nat. Commun. 14, 6283 (2023), arXiv:2212.00387: the linear lattice and edge flow used here.
- Suárez-Forero et al., *Chiral quantum optics: recent developments, and future directions*, PRX Quantum 6, 020101 (2025), arXiv:2411.06495: source of the open question.
- Lumer, Rechtsman, Plotnik, Segev, Phys. Rev. A 94, 021801 (2016): instability of extended nonlinear topological edge modes.
- Berti, Carusotto, *Topological two-particle dynamics in a periodically driven lattice model with on-site interactions*, Phys. Rev. A 105, 023329 (2022), arXiv:2109.05220: two interacting particles in a driven topological lattice.
- Birnkammer, Knap, Knolle, Mook, Bastianello, *Scattering Theory of Chiral Edge Modes in Topological Magnon Insulators*, Phys. Rev. B 112, 094417 (2025), arXiv:2410.05378: two-body scattering of chiral edge modes.
- Michen, Budich, *Non-Linear Interference Challenging Topological Protection of Chiral Edge States*, Phys. Rev. A 108, L021501 (2023), arXiv:2305.08912: phase-dependent mean-field collisions.
- Wang et al., *Nonlinear Non-Hermitian Skin Effect and Skin Solitons in Temporal Photonic Feedforward Lattices*, Phys. Rev. Lett. 134, 243805 (2025), arXiv:2409.19693: Kerr feedforward in a one-dimensional loop.

What is added here: edge survival against Kerr phase and step number, and interacting against non-interacting two-photon evolution with and without loss, for the step map of Lin, Yi and Xue.

## 6. Reproduction

Run from this folder, in this order; outputs go to `data/`:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 lyx_model.py                    # linear checks
python3 meanfield_kerr.py               # mean-field sweeps
python3 clean_wide_mf.py                # wide lattice and T=800 absorbing runs
python3 stability_and_collisions.py     # linear stability and two-pulse collisions
python3 twophoton_clean_and_spectrum.py # two-photon runs and spectrum check
python3 run_headon_2ph.py               # head-on and coin-state runs
python3 extra_checks.py                 # dispersion, continuum, figures
```
