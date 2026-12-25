# PC-005011: Swampland Emergence of Kinetic Terms for Finite-Distance Small-Cycle Moduli

**Verdict target:** `partial` (rigorous, checkable resolution of the finite-distance Type IIB particle-threshold obstruction, the Blumenhagen–Gligovic regularization test at the $\mathbb{C}^3/\mathbb{Z}_3$ orbifold and compact $\mathbb{P}_{[1,1,1,6,9]}[18]$ Zariski-wall divisor $D_0$, the exact quantum domain of agreement/breakdown of $K_{2\bar2}^{\rm geom}=\frac{1}{3\sqrt{2\tau_2}\mathcal{V}}$, and the tree-level $c$-map separation of emergent vs. microscopic inputs; the genuine 4d $\mathcal{N}=1$ Type IIB tensionless-D3-string microscopic UV completion remains open).

---

## Reproduction Command

All computations are self-contained (`python3`, `mpmath 1.3.0`, `sympy 1.14.0`, no external datasets, single-core, ~3 min total wall time):

```bash
python3 submission/PC-005011/part0_geometry_and_partA_thresholds.py && \
python3 submission/PC-005011/partB_crosschecks.py && \
python3 submission/PC-005011/partB_local_p2_and_compact_p11169.py && \
python3 submission/PC-005011/partC_metric_comparison_and_cmap.py && \
python3 submission/PC-005011/convergence_tables.py
```

Outputs generated in `submission/PC-005011/`:
- `part0_partA_data.json` (exact geometry, Eq. 120–124 checks, BPS spectrum, 4d/5d 1-loop thresholds, discrete 4d KK convergence)
- `partB_crosschecks.json` (resolved conifold and local $\mathbb{P}^1\times\mathbb{P}^1$ diagonal cross-checks)
- `partB_data.json` (local $\mathbb{P}^2$ GV invariants $n=1\ldots 100$, exact periods, $\mathrm{SL}(3,\mathbb{Z})$ monodromies, conifold vs. $\mathbb{C}^3/\mathbb{Z}_3$ orbifold regularization tests, compact $\mathbb{P}_{[1,1,1,6,9]}[18]$ GV grid $n_1+n_2\le 12$, compact orbifold divisor $D_0$ Zariski-wall slice)
- `partC_data.json` (exact vs. geometric metric scans for $b_s=0$ and $b_s=1/2$, breakdown radii, 180-digit GV truncation convergence, quantum finite field distance, exact tree-level $c$-map period matrix $\mathcal{N}_{IJ}$)
- `convergence_tables.json` (120-dps PF ODE residuals, Taylor order, step-factor, matching-point, compact $D_0$ truncation, and independent $\mathcal{O}(z_1^1)$ $L_1$-ODE cross-check)

Conventions used throughout: $\ell_s = 2\pi\sqrt{\alpha'}$, $M_s = 1/\sqrt{\alpha'} = 2\pi/\ell_s$, $M_{\rm Pl}^2 = \frac{4\pi\mathcal{V}}{g_s^2\ell_s^2} = \frac{\mathcal{V} M_s^2}{\pi g_s^2}$, matching arXiv:2406.08543v2 Eq. (97) and Eq. (124).

---

## 0. Exact Geometry, Basis Dictionary, and Verification of `2406.08543` Eq. (120)

For the Swiss-cheese Calabi–Yau threefold $X = \mathbb{P}_{[1,1,1,6,9]}[18]$ ($h^{1,1}=2$, $h^{2,1}=272$, $\chi=-540$), we verify symbolically in `part0_geometry_and_partA_thresholds.py` the exact equivalence between three divisor bases:

| Basis | Kähler form $J$ | Intersection numbers | Volume $\mathcal{V}$ | Small-cycle relation |
|---|---|---|---|---|
| Reece (`2406.08543` §5.2.4) $(D^1,D^2)=(L,E)$ | $t_1 L + t_2 E$ | $E^3=9,\,E^2L=-3,\,EL^2=1,\,L^3=0$ | $\frac{1}{18}[t_1^3-(t_1-3t_2)^3]$ | $\tau^2=\frac{1}{2}(t_1-3t_2)^2$, $t_s=t_1-3t_2=\mathrm{Vol}(l)$ |
| Blumenhagen–Gligovic (`2506.20725` §3.1) $(H,L)$ | $t_f H + t_s L$ | $H^3=9,\,H^2L=3,\,HL^2=1,\,L^3=0$ | $\frac{3}{2}t_f^3+\frac{3}{2}t_f^2 t_s+\frac{1}{2}t_f t_s^2$ | $H=3L+E$, $t_f=t_2=\mathrm{Vol}(f)$, $t_s=t_1-3t_2$ |
| Diagonal non-integral $(H,E)$ | $t_b H + \tilde t_s E$ | $H^3=9,\,E^3=9,\,H^2E=HE^2=0$ | $\frac{3}{2}t_b^3+\frac{3}{2}\tilde t_s^3=\frac{3}{2}t_b^3-\frac{1}{18}t_s^3$ | $t_b=\frac{t_1}{3}=t_f+\frac{t_s}{3}$, $\tilde t_s=-\frac{t_s}{3}<0$, $\tau^2=\frac{9}{2}\tilde t_s^2$ |

The Kähler cone is $t_s = t_1 - 3t_2 \ge 0$, $t_f = t_2 \ge 0$. The divisor volumes are $\tau^1 = \frac{1}{2}t_2(2t_1-3t_2)$ and $\tau^2 = \frac{1}{2}t_s^2$, giving $\mathcal{V} = \frac{\sqrt{2}}{9}[(3\tau^1+\tau^2)^{3/2} - (\tau^2)^{3/2}]$.

Differentiating $k(\tau^1,\tau^2) = -2\log\mathcal{V}$ exactly and expanding in $\epsilon \equiv \sqrt{\tau^2/\tau^1}$ (at fixed $\tau^1$) and $\delta \equiv \sqrt{\tau^2}/\mathcal{V}^{1/3}$ (at fixed $\mathcal{V}$):
$$k_{11} = \frac{3}{(\tau^1)^2}\left[1 - \frac{2}{3}\epsilon^2 + \mathcal{O}(\epsilon^3)\right], \qquad k_{12} = \frac{1}{(\tau^1)^2}\left[1 - \frac{\sqrt{3}}{2}\epsilon + \mathcal{O}(\epsilon^2)\right],$$
$$k_{22} = \frac{1}{3\sqrt{2\tau^2}\mathcal{V}}\left[1 + \frac{2^{7/6}\,3^{1/3}}{3}\,\delta - \frac{2^{4/3}\,3^{2/3}}{3}\,\delta^2 + \frac{\sqrt{2}}{3}\,\delta^3 + \mathcal{O}(\delta^4)\right].$$
Since $d\theta^i k_{ij} d\theta^j = k_{11}(d\theta^1)^2 + k_{22}(d\theta^2)^2 + 2k_{12} d\theta^1 d\theta^2$, the leading cross-term coefficient is $2k_{12} = 2/(\tau^1)^2$, confirming `2406.08543` Eq. (120) identically (every factor of 2 and 3). All of Eqs. (121)–(124) also verify identically, including:
- $\frac{1}{2\pi f_2^2 S^{(2)}}\mathcal{T}_{(2)}^{\{1,-3\}} = 6$ (Eq. 123);
- $f_2 = \frac{M_s}{3^{1/2}2^{7/4}\pi^{3/2}(\tau^2)^{1/4}} \approx 0.01379\,g_s^{-1/4} M_s$ at $\tau^2/g_s = 25$ (Eq. 124).

For the chiral multiplet $T^2 = \tau^2/g_s - i\theta^2/(2\pi)$ (`2406.08543` Eqs. 99–102), the tree-level Kähler metric is
$$K_{T^2\bar T^2}^{\rm tree} = \frac{g_s^2 M_{\rm Pl}^2}{4} k_{22} = \frac{g_s^2 M_{\rm Pl}^2}{12\sqrt{2\tau^2}\mathcal{V}}\left[1 + \mathcal{O}(\delta)\right] = \frac{M_s^2}{12\pi\sqrt{2\tau^2}}\left[1 + \mathcal{O}(\delta)\right],$$
which is **independent of both $\mathcal{V}$ and $g_s$ in string units $M_s$** (a crucial diagnostic for Part A!).

**Chain rule to the 2-cycle metric and exact comparison with Type IIA:**
Let $v_b = t_b > 0$ and $v_t = -\tilde t_s = t_s/3 > 0$, so $\mathcal{V} = \frac{3}{2}(v_b^3 - v_t^3)$, $\tau_B \equiv 3\tau^1+\tau^2 = \frac{9}{2}v_b^2$, $\tau^2 = \frac{9}{2}v_t^2$. Pulling back $\frac{1}{4}k_{ij} d\tau^i d\tau^j$ to $(v_b, v_t)$ yields the exact identity (verified symbolically for all four entries):
$$G_{ab}^{\rm IIB} - G_{ab}^{\rm IIA} = +\frac{1}{4}\frac{\tau_a\tau_b}{\mathcal{V}^2}, \qquad G_{ab}^{\rm IIA} \equiv \frac{1}{4}\partial_a\partial_b(-\log\mathcal{V}).$$
For the small cycle specifically:
$$G_{tt}^{\rm IIA} = \frac{9v_t}{4\mathcal{V}}\cdot\frac{v_b^3 + \frac{1}{2}v_t^3}{v_b^3 - v_t^3}, \qquad G_{tt}^{\rm IIB} = \frac{9v_t}{4\mathcal{V}}\cdot\frac{v_b^3 + 2v_t^3}{v_b^3 - v_t^3} = 81v_t^2 \cdot \frac{1}{4}k_{ss}^{\rm diag},$$
where $k_{ss}^{\rm diag} \equiv \partial_{\tau^2}^2(-2\log\mathcal{V})|_{\tau_B} = \frac{1}{3\sqrt{2\tau^2}\mathcal{V}}\frac{v_b^3 + 2v_t^3}{v_b^3 - v_t^3}$. Thus:
- $G_{tt}^{\rm IIB}/G_{tt}^{\rm IIA} \to 1$ as $v_t/v_b \to 0$ (while on the radial no-scale mode, $G_{bb}^{\rm IIB}/G_{bb}^{\rm IIA} \to 4$);
- in $t_s = 3v_t = \sqrt{2\tau^2}$ ($\kappa_{sss}^{\rm BG} = -1/3$), $\frac{1}{4}k_{22}(d\tau^2)^2 = \frac{t_s}{12\mathcal{V}}(dt_s)^2[1 + \mathcal{O}(t_s/t_b)]$;
- in $\tilde t_s = -v_t$ ($\kappa_{EEE} = 9$), $\frac{1}{4}k_{22}(d\tau^2)^2 = \frac{9|\tilde t_s|}{4\mathcal{V}}(d\tilde t_s)^2[1 + \mathcal{O}(t_s/t_b)]$;
- the **finite field distance** at fixed $\mathcal{V}$ (`M_Pl = 1`, $\mathcal{L} = -\frac{1}{2}(\partial\phi)^2 = -\frac{1}{4}k_{22}(\partial\tau^2)^2$) is
  $$\frac{\Delta\phi_{\rm geom}}{M_{\rm Pl}} = \int_0^{\tau^2} \sqrt{\frac{k_{22}}{2}}\,d\tau' = \frac{2^{5/4}}{3\sqrt{3\mathcal{V}}}(\tau^2)^{3/4} = \frac{\sqrt{6}}{9\sqrt{\mathcal{V}}}t_s^{3/2} = \frac{\sqrt{2}}{\sqrt{\mathcal{V}}}|\tilde t_s|^{3/2} < \infty.$$

---

## A. Exact Type IIB Particle-Threshold Obstruction (No-Go / Scope Bound)

### A.1 Complete BPS / KK / string / instanton spectrum in $g_s \ll 1$, $1 \ll \tau^2 \ll \mathcal{V}^{2/3}$

| State / object | 4d type | Scale in $M_s = 2\pi/\ell_s$ units | In $M_{\rm Pl}, g_s, \mathcal{V}, \tau^2$ units | Benchmark ($g_s=0.05,\tau^2=20,\mathcal{V}=10^6,M_s=1$) |
|---|---|---|---|---|
| Bulk KK modes | 4d particle tower ($p=6$) | $M_s/\mathcal{V}^{1/6}$ | $\sqrt{\pi}g_s\mathcal{V}^{-2/3}M_{\rm Pl}$ | $0.1000$ |
| Localized KK modes on $E\cong\mathbb{P}^2$ | 4d particle tower ($p=4$) | $M_s/(\tau^2)^{1/4}$ | $\sqrt{\pi}g_s\mathcal{V}^{-1/2}(\tau^2)^{-1/4}M_{\rm Pl}$ | $0.4729$ |
| String species scale (log est.) | UV cutoff | $M_s/\sqrt{\ln(1/g_s)}$ | $\sqrt{\pi}g_s\mathcal{V}^{-1/2}\ln^{-1/2}(1/g_s)M_{\rm Pl}$ | $0.5778$ |
| F1 string (unwrapped) | 4d string | $M_s$ | $\sqrt{\pi}g_s\mathcal{V}^{-1/2}M_{\rm Pl}$ | $1.000$ |
| D3 on $l=C_{(1,-3)}$ (axion string) | 4d string | $(t_s/(2\pi g_s))^{1/2}M_s$ | $(g_s/2)^{1/2}(2\tau^2)^{1/4}\mathcal{V}^{-1/2}M_{\rm Pl}$ | $4.487$ |
| D5 on $E=\mathbb{P}^2$ | 4d string | $(\tau^2/(2\pi g_s))^{1/2}M_s$ | $(g_s/2)^{1/2}(\tau^2)^{1/2}\mathcal{V}^{-1/2}M_{\rm Pl}$ | $7.979$ |
| D1 string (unwrapped) | 4d string | $M_s/\sqrt{2\pi g_s}$ | $\sqrt{g_s/2}\,\mathcal{V}^{-1/2}M_{\rm Pl}$ | $1.784$ |
| D3 on $f=C_{(0,1)}$ | 4d string | $\sim(t_f/(2\pi g_s))^{1/2}M_s$ | $\sim g_s^{1/2}\mathcal{V}^{-1/3}M_{\rm Pl}$ | $16.5$ ($t_f\approx 85.25$) |
| KK species scale | UV cutoff | $\pi^{-1/2}g_s^{-1}\mathcal{V}^{1/6}M_s$ | $M_{\rm Pl}/\mathcal{V}^{1/3}$ | $112.8$ |
| D3 on bulk 3-cycle | 4d particle | $\sim\mathcal{V}^{1/2}M_s/g_s$ | $\sim\sqrt{\pi}M_{\rm Pl}$ | $\sim 2\times 10^4$ |
| $M_{\rm Pl}$ | 4d Planck scale | $\pi^{-1/2}g_s^{-1}\mathcal{V}^{1/2}M_s$ | $M_{\rm Pl}$ | $1.128\times 10^4$ |
| F1 on $l$ / D1 on $l$ / D3 on $E$ / D$(-1)$ | instantons (actions) | $2\pi t_s,\;2\pi t_s/g_s,\;2\pi\tau^2/g_s,\;2\pi/g_s$ | — | $39.7,\;795,\;2513,\;126$ |

**Topological particle-threshold no-go on $\mathbb{P}^2$:** Type IIB string theory contains only odd-dimensional D$p$-branes ($p=-1,1,3,5,7,9$), while the shrinking divisor $E\cong\mathbb{P}^2$ has $H_{\rm odd}(\mathbb{P}^2,\mathbb{Z}) = 0$ ($b_1=b_3=0$, $b_0=b_2=b_4=1$). Consequently, **zero** BPS D$p$-branes can wrap cycles inside $\mathbb{P}^2$ to produce 4d particles becoming light as $\tau^2\to 0$ at fixed $\mathcal{V}$. All light non-perturbative objects on the collapsing $\mathbb{P}^2$ are 4d **strings** (D3 on $l$, D5 on $E$) and **instantons** (D1/F1 on $l$, D3 on $E$). Moreover, the D3- and D5-string excitation scales fall below $M_s$ only at $\tau^2 < 2\pi^2 g_s^2$ ($0.049$ for $g_s=0.05$) and $\tau^2 < 2\pi g_s$ ($0.314$ for $g_s=0.05$), both deep inside the non-geometric regime $\tau^2 \ll 1$. Meanwhile, the localized KK scale $m_{\rm KK,loc} \sim M_s/(\tau^2)^{1/4}$ becomes **heavier** as $\tau^2$ decreases. This stands in direct contrast to both Type IIB conifolds (where $b_3(S^3)=1$ yields massless D3-brane 4d hypermultiplets, `hep-th/9504090`) and Type IIA on $\mathbb{P}^2$ (where even D$p$-branes wrapping $H_{\rm even}(\mathbb{P}^2)$ yield 4d D0/D2/D4 particles).

### A.2 Exact 4d vs. 5d one-loop kinetic-term thresholds

We evaluate the exact Euclidean one-loop wave-function renormalization $\Delta Z_\phi$ for a real scalar $\phi$ coupled via a field-dependent mass $m(\phi)$ with sharp UV cutoff $\Lambda$ (`part0_geometry_and_partA_thresholds.py`, verified against finite-difference $\partial_{q_E^2}\Pi_E|_{0}$ to $1.3\times 10^{-23}$):

- **4d Dirac fermion:** $\Delta Z_\phi^{(F)} = \frac{(m')^2}{8\pi^2}\left[\ln\frac{\Lambda^2+m^2}{m^2} - \frac{5}{3} + \frac{7m^2}{3(\Lambda^2+m^2)} - \frac{2m^4}{3(\Lambda^2+m^2)^2}\right] = \frac{(m')^2}{8\pi^2}\left[\ln\frac{\Lambda^2}{m^2} - \frac{5}{3} + \mathcal{O}(m^2/\Lambda^2)\right]$.
- **4d complex scalar:** $\Delta Z_\phi^{(S)} = \frac{(m')^2}{24\pi^2}\frac{\Lambda^4}{(\Lambda^2+m^2)^2} \xrightarrow{\Lambda\to\infty} \frac{(m')^2}{24\pi^2}$ (UV-finite).
- **4d $\mathcal{N}=1$ chiral multiplet** (1 Weyl + 1 complex scalar): $\Delta Z_\phi^{(\mathcal{N}=1)} = \frac{(m')^2}{16\pi^2}\left[\ln\frac{\Lambda^2}{m^2} - 1\right]$ (since $-\frac{5}{3}+\frac{2}{3}=-1$), matching the exact Coleman–Weinberg Kähler potential $\Delta K^{\rm 1-loop} = -\frac{1}{32\pi^2}|M|^2(\ln\frac{|M|^2}{\Lambda^2}-1)$ identically.
- **4d $\mathcal{N}=2$ hypermultiplet** (1 Dirac + 2 complex scalars): $\Delta Z_\phi^{(\mathcal{N}=2)} = \frac{(m')^2}{8\pi^2}\left[\ln\frac{\Lambda^2}{m^2} - 1\right]$, matching the exact QED $\beta$-function coefficient $\frac{1}{12\pi^2} + 2\cdot\frac{1}{48\pi^2} = \frac{1}{8\pi^2}$.
- **5d $\mathcal{N}=1$ hypermultiplet:** Exact integrand cancellation gives $\Delta(1/g_5^2) = \frac{(m')^2}{12\pi^3}\left[\frac{\Lambda_5 m^2}{\Lambda_5^2+m^2} + 2\Lambda_5 - 3|m|\arctan\frac{\Lambda_5}{|m|}\right] = (m')^2\left[\frac{\Lambda_5}{6\pi^3} - \frac{|m|}{8\pi^2} + \mathcal{O}(m^2/\Lambda_5)\right]$. Upon $S^1$ compactification ($2\pi R$), the linear term gives $-\frac{R|m|}{4\pi}$, matching the KK sum $\partial_m[R\int\frac{dk}{8\pi^2}\ln\frac{\Lambda^2}{m^2+k^2}]$ identically.

For any **4d power-law tower** with $m_n = n^\alpha \Delta m(\tau^2)$ and degeneracy $d_n = c_p n^{p-1}$ cut off at $N_{\max} = (\Lambda_{\rm UV}/\Delta m)^{1/\alpha}$, the exact Beta integral $\int_0^1 y^{p+2\alpha-1}(-\ln y)\,dy = (p+2\alpha)^{-2}$ gives (with $\partial_{T^2} = g_s \partial_{\tau^2}$):
$$\Delta K_{T^2\bar T^2}^{\rm 1-loop} = \frac{g_s^2}{8\pi^2}\frac{2\alpha c_p}{(p+2\alpha)^2}\left(\frac{\partial\ln\Delta m}{\partial\tau^2}\right)^2 \Lambda_{\rm UV}^2 \left(\frac{\Lambda_{\rm UV}}{\Delta m}\right)^{p/\alpha}.$$
The discrete 4d lattice sum ($r_4(m) = 8\sum_{d\mid m,\,4\nmid d} d$) converges to this analytic formula: ratio $0.999908$ ($N_{\max}=10$), $1.000039$ ($N_{\max}=20$), $1.000004$ ($N_{\max}=40$).

**Exact obstruction table** (ratio to $K_{T^2\bar T^2}^{\rm tree} = \frac{M_s^2}{12\pi\sqrt{2\tau^2}} = \frac{g_s^2 M_{\rm Pl}^2}{12\sqrt{2\tau^2}\mathcal{V}}$ at $g_s=0.05,\tau^2=20,\mathcal{V}=10^6$):

| 4d particle / tower | $\Lambda_{\rm UV}$ | Parametric scaling of $\Delta K/K^{\rm tree}$ | Value at benchmark | Obstruction |
|---|---|---|---|---|
| Single chiral, $m\sim t_s M_s$ | $M_s$ | $g_s^2 (\tau^2)^{-1/2}\ln(\Lambda^2/m^2)$ | $9.4\times 10^{-5}$ ($\ln\to 1$; neg. if $m>M_s$) | Wrong $g_s$ ($g_s^2$), wrong $\tau^2$ ($1/\tau^2$ vs $1/\sqrt{\tau^2}$), $m=\sqrt{40}\,M_s>M_s$ for $\tau^2>\frac{1}{2}$ |
| Single chiral, $m=M_s/(\tau^2)^{1/4}$ | $M_s$ | $g_s^2 (\tau^2)^{-2}\ln\tau^2$ | $6.6\times 10^{-8}$ | Wrong $g_s$, wrong $\tau^2$ |
| Loc. KK on $\mathbb{P}^2$ ($p=4,\alpha=1$) | $M_s$ | $g_s^2 (\tau^2)^{-1/2}$ | $1.3\times 10^{-6}$ | Loop-suppressed by $g_s^2$ and gives $1/\tau^2$ instead of $1/\sqrt{\tau^2}$ |
| Loc. KK on $\mathbb{P}^2$ ($p=4,\alpha=1$) | $\Lambda_{\rm sp}^{\rm KK}$ | $g_s^{-4}\mathcal{V}(\tau^2)^{-1/2}$ | $2.7\times 10^{6}$ | Overproduces by $g_s^{-4}\mathcal{V}$; wrong $\mathcal{V}$, $g_s$, $\tau^2$ |
| Loc. KK on $\mathbb{P}^2$ ($p=4,\alpha=1$) | $M_{\rm str,D3}$ | $g_s^{-1}\tau^2$ | $0.011$ | Wrong sign of exponent in both $g_s$ and $\tau^2$ |
| Bulk KK ($p=6,\alpha=1$, fixed $\tau^1$) | $M_s$ | $g_s^2 \mathcal{V}^{-1/3}(\tau^2)^{1/2}$ | $1.2\times 10^{-8}$ | Matches subleading $1/(\tau^1)^2$, **zero** at fixed $\mathcal{V}$, never $1/(\mathcal{V}\sqrt{\tau^2})$ |

Matching $K_{T^2\bar T^2}^{\rm tree}$ from the localized 4d KK tower ($c_p=1$) would require an artificial UV cutoff $\Lambda_{\rm UV}/M_s = \left(\frac{16\cdot 18\cdot 8\pi^2}{12\pi\sqrt{2}}\right)^{1/6} g_s^{-1/3}(\tau^2)^{1/12} \approx 9.56$ at the benchmark — parametrically above $M_s$ and carrying explicit $(\tau^2)^{1/12}$ dependence. Generating $G_{t_s\bar t_s} \propto |t_s|/\mathcal{V} \leftrightarrow K_{2\bar2} \propto 1/(\mathcal{V}\sqrt{\tau^2})$ from particle loops requires the **5d linear $|m|$ scaling** (equivalently the M-theory D2–D0 Schwinger sum), **not** ordinary 4d particle thresholds in the geometric Type IIB frame.

---

## B. Quantitative Test of Blumenhagen–Gligovic (`2506.20725`) at the $\mathbb{C}^3/\mathbb{Z}_3$ Orbifold & Compact Zariski-Wall Slice

### B.1 Exact Picard–Fuchs systems, GV invariants, and limiting cross-checks

**Cross-check 1 — Resolved conifold** ($\kappa=0$, $\alpha_0^1=1$, `partB_crosschecks.json`): $Y_{ttt} = \frac{1}{2} + \frac{q}{1-q} = -\frac{1}{2\pi i t} + 0 - \frac{2\pi i t}{12} + \cdots$, so after subtracting $\mathrm{Div} = -\frac{1}{2\pi i t}$, $Y_{ttt}^{(0)} = -\lim_{t\to 0}(\frac{q}{1-q} + \frac{1}{2\pi i t}) = \frac{1}{2}$ (error $5.24\times 10^{-5}, 5.24\times 10^{-9}, 5.24\times 10^{-13}, 5.24\times 10^{-17}$ for $\mathrm{Im}\,t = 10^{-4}, 10^{-8}, 10^{-12}, 10^{-16}$).

**Cross-check 2 — Local $\mathbb{P}^1\times\mathbb{P}^1$ diagonal slice** ($t_1=t_2=t$, $z_1=z_2=z$): $\mathcal{L} = \theta[\theta^2 - 4z(2\theta+1)^2]$, fundamental period derivative $\phi_0 = {}_2F_1(\frac{1}{2},\frac{1}{2};1;16z)$. Diagonal GV invariants verified: $d=1\ldots 10$: $[-4,-4,-12,-48,-240,-1356,-8428,-56000,-392040,-2859120]$. Conifold at $z_c = 1/16$ has $\mathrm{Im}(t_c) = 4G/\pi^2 = 0.37122687271077216\ldots$ ($G$ = Catalan's constant; exact agreement to `0.0` at 100 dps). Crucially, at $z = -y/16 \to -\infty$ ($b = 1/2$, $t_{\rm orb} = \frac{1}{2} + i0$, $\mathrm{Re}\,\varpi_1(-\infty) = 2.52\times 10^{-30}$), the indicial roots are $\rho = \frac{1}{2},\frac{1}{2}$ (**logarithmic**), so
$$C_{ttt}(z) = -\frac{1}{(1+y)\phi_0^3} \sim -\frac{\pi^3\sqrt{y}}{\ln^3(16y)} \to -\infty$$
(ratio to exact value: `0.999962`, `0.9999999968`, `1.0`, `1.0` at $y=10^4, 10^8, 10^{12}, 10^{16}$), yielding **no** $\mathcal{O}(1)$ bare constant.

**Primary model 1 — Local $\mathbb{P}^2 = \mathcal{O}(-3)\to\mathbb{P}^2$** (`partB_local_p2_and_compact_p11169.py`):
The exact GKZ Picard–Fuchs operator for charge vector $l=(-3,1,1,1)$ is
$$\mathcal{L} = \theta^3 + 3z\theta(3\theta+1)(3\theta+2) = \theta\big[\theta^2 + 3z(3\theta+1)(3\theta+2)\big], \qquad \theta = z\frac{d}{dz},$$
with singular loci $z=0$ (LCS), $z_c = -1/27$ (conifold, matching `2506.20725` Eq. B.6), and $z=\infty$ ($\mathbb{C}^3/\mathbb{Z}_3$ orbifold, indicial roots $\rho \in \{0,\frac{1}{3},\frac{2}{3}\}$). Note the factor is $3z\theta(3\theta+1)(3\theta+2) = z(3\theta)(3\theta+1)(3\theta+2)$, giving leading coefficient $1+27z$ (not $1+81z$). Thus $\phi_0(z) = \theta\varpi_1(z) = {}_2F_1(\frac{1}{3},\frac{2}{3};1;-27z)$, and the exact normalized Yukawa coupling ($\kappa_{sss} = -1/3$, $\kappa_{EEE} = 9$) is
$$C_{t_s t_s t_s}(z) = -\frac{1}{3(1+27z)\phi_0(z)^3}.$$

- **Exact genus-0 GV invariants up to $n=100$:** Computed via 240-dps Newton inversion of $q(z) = z e^{\sum a_n z^n}$; **maximum integrality error across all $n=1\ldots 100$ is `0.0`**. Low degrees: $3, -6, 27, -192, 1695, -17064, 188454, -2228160, 27748899, -360012150$; degree $n=100$ has 119 digits (stored in `partB_data.json`). Asymptotics $(-1)^{n-1}\alpha_0^n n^3 (\ln n)^2 e^{-2\pi n\,\mathrm{Im}\,t_c}$ progress smoothly: $0.4500$ ($n=10$), $0.6353$ ($n=20$), $0.8128$ ($n=40$), $0.9113$ ($n=60$), $0.9786$ ($n=80$), $1.0293$ ($n=100$), with subleading $\mathcal{O}(1/\ln n)$ shift.
- **Exact analytic continuation & closed-form periods:** Using $A = \frac{\Gamma(1/3)}{\Gamma(2/3)^2} \approx 1.4609984862$, $B = \frac{\Gamma(-1/3)}{\Gamma(1/3)^2}$, Wronskian $W(\phi_0,\phi_1) = \frac{1}{1+27z}$ yields exact $\phi_1 = -\frac{\pi}{\sqrt{3}}\phi_{0,1} + \frac{\pi}{\sqrt{3}}\phi_{0,2}$ around $z=\infty$, hence closed-form ${}_3F_2$ periods verified against independent Taylor continuation to $<10^{-83}$:
  - **At conifold $z_c = -1/27$** (from UHP, $\arg z = \pi$):
    $$t_c = \frac{1}{2} + i\,\frac{9}{2\pi^2}\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right) \approx 0.5 + 0.46275788200176817881\,i \quad (\text{err }2.7\times 10^{-46}),$$
    $$3F_s(z_c) + \frac{1}{2}t_c = \frac{1}{4} \quad (\text{err }1.3\times 10^{-46}), \qquad \alpha_c = -\frac{2\pi}{\sqrt{3}}, \quad \beta_c = i\pi.$$
  - **At $\mathbb{C}^3/\mathbb{Z}_3$ orbifold $z\to +\infty$** ($b_s=0$):
    $$t_{\rm orb} = 0 \quad (\text{err }2.7\times 10^{-82}), \qquad \varpi_2(+\infty) = -\frac{\pi^2}{3} \quad (F_s(+\infty) = -\tfrac{1}{36},\text{ exact to 50 digits}),$$
    $$\tau(z\to\pm\infty) = -\frac{i}{6\sqrt{3}}, \qquad G_{t_s\bar t_s}^{\rm rigid}(z\to\pm\infty) = -2\,\mathrm{Im}\,\tau = \frac{1}{3\sqrt{3}} \approx 0.19245008972987525.$$
- **Exact $\mathrm{SL}(3,\mathbb{Z})$ monodromy matrices** in the basis $(1, t_s, F_D = 3F_s + \frac{1}{2}t_s - \frac{1}{4})^T$:
  $$M_0 = \begin{pmatrix}1&0&0\\1&1&0\\0&-1&1\end{pmatrix}, \qquad M_c = \begin{pmatrix}1&0&0\\0&1&3\\0&0&1\end{pmatrix}, \qquad M_\infty = \begin{pmatrix}1&0&0\\1&-2&3\\0&-1&1\end{pmatrix},$$
  satisfying $M_\infty^{-1} M_c M_0 = I$ (max error `1.01e-41`), $M_\infty^3 = I$ (`2.67e-106`), $(M_c - I)^2 = 0$ (`4.29e-101`), and eigenvalues of $M_\infty = \{1, e^{2\pi i/3}, e^{4\pi i/3}\}$ to 12+ displayed digits (full 100 dps in code). The fixed point of $M_\infty$ is $(t_s, F_D) = (0, -1/3)$, and $F_D = 0$ is fixed by $M_c$.

### B.2 Main New Test 1 — `2506.20725` at the Conifold ($z_c=-1/27$) vs. $\mathbb{C}^3/\mathbb{Z}_3$ Orbifold ($z=\infty$)

1. **Conifold $z_c = -1/27$ ($u = 1+27z \to 0^+$): PASSES.**
   Since $\phi_0(z) = -\frac{\sqrt{3}}{2\pi}[\ln(u/27) + \mathcal{O}(u\ln u)]$ (using exact $2\gamma_E + \psi(\frac{1}{3}) + \psi(\frac{2}{3}) = -3\ln 3$, verified to $2.9\times 10^{-101}$),
   $$C_{t_s t_s t_s}(u) = \frac{8\pi^3}{9\sqrt{3}}\,\frac{1}{u\ln^3(u/27)} + \mathcal{O}\!\left(\frac{1}{\ln^3 u}\right).$$
   No bare $\mathcal{O}(1)$ constant arises; subtracting the divergent $u$-series leaves a vanishing remainder:

   | $u=1+27z$ | $|t_s - t_c|$ | $C_{\rm exact}$ | $C_{\rm exact} - \frac{8\pi^3}{9\sqrt{3}u\ln^3(u/27)}$ | $|{\rm rem}/C_{\rm exact}|$ | $C_{\rm exact}/{\rm Div}_t$ | $|{\rm rem}_t/C_{\rm exact}|$ |
   |---|---|---|---|---|---|---|
   | $10^{-4}$ | $5.926\times 10^{-5}$ | $-81.34663$ | $+4.339\times 10^{-3}$ | $5.334\times 10^{-5}$ | $1.0897$ | $0.0823$ |
   | $10^{-8}$ | $9.966\times 10^{-9}$ | $-1.55370\times 10^5$ | $+9.166\times 10^{-4}$ | $5.899\times 10^{-9}$ | $1.0463$ | $0.0442$ |
   | $10^{-12}$ | $1.401\times 10^{-12}$ | $-5.37934\times 10^8$ | $+3.296\times 10^{-4}$ | $6.128\times 10^{-13}$ | $1.0283$ | $0.0275$ |
   | $10^{-16}$ | $1.805\times 10^{-16}$ | $-2.46091\times 10^{12}$ | $+1.538\times 10^{-4}$ | $6.251\times 10^{-17}$ | $1.0194$ | $0.0190$ |

   Here ${\rm Div}_t = \frac{a_1}{|\Delta t|\ln^2|\Delta t|} + \frac{2a_1\ln(-\ln|\Delta t|)}{|\Delta t|\ln^3|\Delta t|} + \frac{a_3}{|\Delta t|\ln^3|\Delta t|}$ with $a_1 = -\frac{2\pi}{9}$ and $a_3 = a_1[2\ln\frac{27\sqrt{3}}{4\pi^2}-1]$ (analogous to `2603.18681` §3.2). Thus `2506.20725`'s prescription yields $Y_{t_s t_s t_s}^{(0)}|_{z_c} = -\frac{1}{3}$ (and $Y_{EEE}^{(0)}|_{z_c} = +9$).

2. **$\mathbb{C}^3/\mathbb{Z}_3$ orbifold $z \to \pm\infty$ ($t_{\rm orb} = 0$): fails as a regularization locus (exact finite bare constant).**
   Because $\phi_0(z) \sim A(27z)^{-1/3}$ with **no logarithm** (finite-order $\mathbb{Z}_3$ monodromy), $(1+27z)\phi_0(z)^3 \to A^3$, so $C_{t_s t_s t_s}(z)$ is strictly regular with a **nonzero transcendental bare constant** and **zero divergence to subtract** (both from $z\to +\infty$ along $b_s=0$ and from $z\to -\infty + i0^+$ along the continued $b_s=1/2$ ray):
   $$\lim_{z\to\pm\infty} \partial_{t_s}^3\mathcal{F}_0\Big|_{\rm weak} = -\frac{1}{3A^3} = -\frac{\Gamma(2/3)^6}{3\,\Gamma(1/3)^3} \approx -0.10688812218687174704.$$
   Consequently, Blumenhagen–Gligovic's formula (`2506.20725` Eq. 4.4 / Eq. 4.29) gives the **wrong** triple intersection numbers:
   $$Y_{t_s t_s t_s}^{(0)}\Big|_{\rm orb} = -\frac{1}{3} + \frac{\Gamma(2/3)^6}{3\,\Gamma(1/3)^3} \approx -0.2264452111 \neq -\frac{1}{3},$$
   $$Y_{EEE}^{(0)}\Big|_{\rm orb} = 9 - \frac{9\,\Gamma(2/3)^6}{\Gamma(1/3)^3} \approx 6.1140207010 \neq 9.$$
   (In contrast, in the orbifold flat coordinate $\sigma = \frac{1}{3}(-27z)^{-1/3}$, $C_{\sigma\sigma\sigma}(0) = (-A^3)(-1/(3A^3)) = \frac{1}{3} = 1/|\mathbb{Z}_3|$ exact, matching the $\mathbb{Z}_3$ twisted 3-point correlator.) Convergence along $z\to\pm\infty$:

   | $z$ | $\mathrm{Im}\,t_s(z)$ ($b_s=0$) | $C_{ttt}(+z)$ | $C_{ttt}(+z) - C_{\rm orb}$ | $\mathrm{Re}\,C_{ttt}(-z+i0^+)$ | $\mathrm{Im}\,C_{ttt}(-z+i0^+)$ |
   |---|---|---|---|---|---|
   | $10^3$ | $0.0231023$ | $-0.11113660$ | $-4.248\times 10^{-3}$ | $-0.10890497$ | $+3.679\times 10^{-3}$ |
   | $10^6$ | $0.00232375$ | $-0.10730332$ | $-4.152\times 10^{-4}$ | $-0.10709465$ | $+3.596\times 10^{-4}$ |
   | $10^9$ | $2.32510\times 10^{-4}$ | $-0.10692955$ | $-4.142\times 10^{-5}$ | $-0.10690882$ | $+3.587\times 10^{-5}$ |
   | $10^{12}$ | $2.32524\times 10^{-5}$ | $-0.10689226$ | $-4.141\times 10^{-6}$ | $-0.10689019$ | $+3.587\times 10^{-6}$ |
   | $10^{18}$ | $2.32525\times 10^{-7}$ | $-0.10688816$ | $-4.141\times 10^{-8}$ | $-0.10688814$ | $+3.586\times 10^{-8}$ |

   This quantifies and extends the caveat noted in `2506.20725` §4 for the Quintic Landau–Ginzburg point (*"the Yukawa-couplings are regular at that point so that it does not seem reasonable to regularize our infinite sums by taking the limit to this point"*): even at the exact zero-volume point $t_s=0$ of a local $\mathbb{C}^3/\mathbb{Z}_3$ blow-up, regularization requires logarithmic (conifold) monodromy ($z_c=-1/27$, $\mathrm{Im}\,t_c \approx 0.46276$), not the finite-order $\mathbb{Z}_3$ orbifold point ($z=\infty$, $\mathrm{Im}\,t_{\rm orb} = 0$), which leaves the exact transcendental bare constant $-\Gamma(2/3)^6/(3\Gamma(1/3)^3)$. This also agrees qualitatively with `2404.05176` (which notes the cubic term is absent in the Fermi-gas orbifold regime).

### B.3 Main New Test 2 — Compact $\mathbb{P}_{[1,1,1,6,9]}[18]$ GKZ System & Zariski-Wall Slice ($D_0$)

We solve the exact 2-parameter GKZ system (`2506.20725` Table 2, Eqs. B.5–B.6):
$$\mathcal{L}_1 = \theta_1(\theta_1 - 3\theta_2) - 12z_1(6\theta_1+1)(6\theta_1+5), \qquad \mathcal{L}_2 = \theta_2^3 + z_2(3\theta_2-\theta_1)(3\theta_2-\theta_1+1)(3\theta_2-\theta_1+2),$$
with $z_1 = \bar x/432$, $z_2 = \bar y/27$, $\Delta_1 = (1-432z_1)^3 - 6^{12}z_1^3 z_2 = 0$, and $\Delta_2 = 1 + 27z_2 = 0$.

- **Exact rational GV invariants ($n_1+n_2 \le 12$):** All 4 Yukawa components agree identically on integer GV invariants, and **all 48 entries of `2506.20725v2` Table 5** ($0\le n_1,n_2\le 6$, $n_1+n_2\le 12$, including $n_1=6,n_2=6$: $-45689218327425589920$ and row $n_1=0$: $3,-6,27,-192,1695,-17064$) match with **0 mismatches**. Full grid saved in `partB_data.json`.
- **Exact Zariski-wall coordinates & compact orbifold divisor $D_0$:** Because $g_1(0,n_2) + \frac{1}{3}g_2(0,n_2) = 0$ identically, holding $t_b = t_f + \frac{1}{3}t_s$ fixed (fixed large $\mathcal{V} \approx \frac{3}{2}(\mathrm{Im}\,t_b)^3$) holds
  $$\eta \equiv 6^{12} z_1^3 z_2 = \bar x^3 \bar y \approx 6^{12} e^{-6\pi\,\mathrm{Im}\,t_b} \ll 1$$
  fixed while varying $\bar x = 432z_1 = (\eta/(27z_2))^{1/3}$. As $z_2 \to \infty$ at fixed small $\eta$, the slice reaches the compact orbifold divisor $D_0 = \{\bar x = 0, \, 0 < \eta < 1\}$ (without hitting $\Delta_1 = (1-\bar x)^3 - \eta = 0$, which sits at $\eta = 1$, i.e. the triple intersection $P_3$ skipped in `2506.20725`).
- **Exact 2D Frobenius solutions onto $D_0$:** In $(\bar x, \eta)$ variables,
  $$c(K, N) = \frac{\Gamma(1+6n_1)}{\Gamma(1+2n_1)\Gamma(1+3n_1)\Gamma(1+N)^3\Gamma(1+K)}\,432^{-K} 6^{-12N}, \qquad n_1 = K + 3N,$$
  satisfies $\mathcal{L}_1 = \mathcal{L}_2 = 0$ identically (verified to $<10^{-75}$ for all $K=0\ldots 11$, $n_1\ge 0$, for $N=n$, $N=n-\frac{1}{3}$, and $N=n-\frac{2}{3}$). On $D_0$, the fundamental period is $w_0|_{D_0}(\eta) = \sum_{n=0}^\infty \frac{(18n)!}{(6n)!(9n)!(n!)^3}(\eta/6^{12})^n = 1 + \frac{85085}{7558272}\eta + \cdots$ (radius of convergence $|\eta|=1$, i.e. $P_3$).
- **Independent cross-check of bulk-instanton shift $t_s|_{D_0}$:** From $c(0, 1/3)$ and $c(0, 2/3)$, the small-cycle modulus acquires a nonzero $\mathcal{O}(\eta^{1/3})$ bulk-instanton shift on $D_0$: $2\pi i\,t_s|_{D_0} = (c_{1/3}\eta^{1/3} + c_{2/3}\eta^{2/3} + \cdots)/w_0|_{D_0}(\eta)$ with $c_{1/3} = 0.23585278348465$, $c_{2/3} = -0.08137795387579$. Independently integrating the $\mathcal{O}(z_1^1)$ first-order ODE $(1-3\theta_2)(g_2^{(1)}-180) = 60 g_2^{(0)}$ yields $c_{1/3}^{\rm ODE} = -\frac{20}{1296}\int_0^\infty z_2^{-4/3} g_2^{(0)}(z_2)\,dz_2 = 0.23585278996874$ (ratio `1.000000027`, and `1.000000129` at 25 dps in `convergence_tables.json`).
- **Exact Zariski-wall Yukawa on $D_0$:** Combining the exact B-side Yukawas (`2506.20725` Eq. 4.25) with the exact $(\bar x, \ln\eta)$ Jacobian gives the weak-coupling Yukawa $Y_{sss}^{\rm compact}(D_0, \eta) \equiv \partial_{t_s}^3\mathcal{F}_0|_{\rm weak}$ (*before* subtracting $\kappa_{sss}^{\rm BG} = -1/3$, so in the local $\mathbb{P}^2$ limit $\eta\to 0$ it approaches $C_{\rm orb} \approx -0.106888$ rather than $Y_{sss}^{(0)}|_{\rm orb} \approx -0.226445$):
  $$Y_{sss}^{\rm compact}(D_0, \eta) = \frac{1}{(1-\eta)w_0|_{D_0}(\eta)^2}\left[\frac{9(\partial_{t_s}\bar x)^3}{\eta} + 9(\partial_{t_s}\bar x)^2(\partial_{t_s}\ln\eta) + 3(\partial_{t_s}\bar x)(\partial_{t_s}\ln\eta)^2 + \frac{1}{3}(\partial_{t_s}\ln\eta)^3\right]$$
  (derivatives w.r.t. $2\pi i t_s$ at fixed $t_b$). Evaluating across $\eta$:

  | $\eta$ | $\mathrm{Im}\,t_b$ | $\mathrm{Im}\,t_s(D_0)$ | $w_0|_{D_0}(\eta)$ | $Y_{sss}^{\rm compact}(D_0,\eta)$ | $Y_{sss}(D_0,\eta) - C_{\rm orb}$ |
  |---|---|---|---|---|---|
  | $10^{-12}$ | $2.60654$ | $-3.754\times 10^{-6}$ | $1.00000000000001$ | $-0.10688812219885$ | $-1.198\times 10^{-11}$ |
  | $10^{-8}$ | $2.11792$ | $-8.081\times 10^{-5}$ | $1.00000000011257$ | $-0.10688812775266$ | $-5.566\times 10^{-9}$ |
  | $10^{-6}$ | $1.87361$ | $-3.741\times 10^{-4}$ | $1.00000001125720$ | $-0.10688824240206$ | $-1.202\times 10^{-7}$ |
  | $10^{-4}$ | $1.62929$ | $-1.714\times 10^{-3}$ | $1.00000112575227$ | $-0.10689074262144$ | $-2.620\times 10^{-6}$ |
  | $10^{-2}$ | $1.38486$ | $-7.492\times 10^{-3}$ | $1.00011289515484$ | $-0.10694778627173$ | $-5.966\times 10^{-5}$ |
  | $10^{-1}$ | $1.26161$ | $-1.475\times 10^{-2}$ | $1.00115929703210$ | $-0.10719350004932$ | $-3.054\times 10^{-4}$ |

  **Result:** Even in compact $\mathbb{P}_{[1,1,1,6,9]}[18]$ at finite large volume $\mathcal{V}$, the bare constant on the compact $\mathbb{C}^3/\mathbb{Z}_3$ orbifold divisor $D_0$ survives with zero divergence to subtract, differing from local $\mathbb{P}^2$'s $-\frac{\Gamma(2/3)^6}{3\Gamma(1/3)^3}$ only by $\mathcal{O}(\eta^{2/3}) \sim \mathcal{O}(e^{-4\pi\,\mathrm{Im}\,t_b})$ bulk instantons! Thus the `2506.20725` regularization cannot be applied along the $D_0$ divisor (for any $0 \le \eta < 1$), quantifying and extending the Quintic Landau–Ginzburg caveat of `2506.20725` §4; by contrast, it succeeds at the conifold intersection $P_+$ (`2506.20725` §4.2.1) and at the local $\mathbb{P}^2$ conifold $\Delta_2 = \{z_2 = -1/27\}$.

*(Caveat on `D_0`: we verified the shift $t_s|_{D_0}$ and $Y_{sss}|_{D_0}$ for $0 < \eta \le 0.1$ at fixed $\bar x = 0$, not at the triple intersection $P_3 = \{\bar x = 0, \eta = 1\}$ where blow-up resolution of $P_3$ is needed.)*

---

## C. Exact Domain of Agreement/Breakdown & Saxion/$C_4$-Axion Dictionary via the Tree-Level $c$-Map

### C.1 Exact quantum metric vs. geometric $1/(\mathcal{V}\sqrt{\tau^2})$ along $b_s=0$ and $b_s=1/2$

In the rigid local $\mathbb{P}^2$ limit embedded in $\mathbb{P}_{[1,1,1,6,9]}[18]$ (accurate up to $\mathcal{O}(v_t^3/\mathcal{V})$ bulk terms), $G_{t_s\bar t_s}^{\rm exact}(t_s) = -2\,\mathrm{Im}\,\tau(z)$ vs. $G_{t_s\bar t_s}^{\rm geom}(v_s) = \frac{2}{3}v_s$ ($v_s = \mathrm{Im}\,t_s$, $\tau^2_{\rm geom} = \frac{1}{2}v_s^2$), and for the $C_4$ axion (via the $c$-map below) $K_{\rm ax}^{\rm exact}/K_{\rm ax}^{\rm geom} = G^{\rm geom}/G^{\rm exact}$.

**Breakdown along $b_s = 0$** ($z\in(0,+\infty)$, reaches $\mathbb{C}^3/\mathbb{Z}_3$ orbifold at $v_s=0$ with **no** conifold; worldsheet instantons **increase** $G^{\rm exact} > G^{\rm geom}$ because $\alpha_0^1 = +3$, $q>0$):

| $v_s$ | $\tau^2_{\rm geom}$ | $z$ | $G^{\rm exact}$ | $G^{\rm geom}$ | $|G^{\rm ex}-G^{\rm gm}|/G^{\rm gm}$ (saxion) | $|K_{\rm ax}^{\rm ex}-K_{\rm ax}^{\rm gm}|/K_{\rm ax}^{\rm gm}$ ($C_4$ axion) |
|---|---|---|---|---|---|---|
| $4.0$ | $8.000$ | $1.216\times 10^{-11}$ | $2.66666667$ | $2.66666667$ | $4.355\times 10^{-12}$ | $4.355\times 10^{-12}$ |
| $2.0$ | $2.000$ | $3.487\times 10^{-6}$ | $1.33333666$ | $1.33333333$ | $2.498\times 10^{-6}$ | $2.498\times 10^{-6}$ |
| $1.0$ | $0.500$ | $1.888\times 10^{-3}$ | $0.66842546$ | $0.66666667$ | $2.638\times 10^{-3}$ | $2.631\times 10^{-3}$ |
| $0.8$ | $0.320$ | $6.822\times 10^{-3}$ | $0.53931096$ | $0.53333333$ | $1.121\times 10^{-2}$ | $1.108\times 10^{-2}$ |
| $0.6$ | $0.180$ | $2.637\times 10^{-2}$ | $0.41894896$ | $0.40000000$ | $4.737\times 10^{-2}$ | $4.523\times 10^{-2}$ |
| $0.5$ | $0.125$ | $5.531\times 10^{-2}$ | $0.36532763$ | $0.33333333$ | $9.598\times 10^{-2}$ | $8.758\times 10^{-2}$ |
| $0.3$ | $0.045$ | $0.3450$ | $0.27751815$ | $0.20000000$ | $0.3876$ | $0.2793$ |
| $0.1$ | $0.005$ | $11.52$ | $0.21578132$ | $0.06666667$ | $2.237$ | $0.6911$ |
| $0.01$ | $5\times 10^{-5}$ | $1.247\times 10^4$ | $0.19460583$ | $0.00666667$ | $28.19$ | $0.9657$ |
| $0$ (orb.) | $0$ | $+\infty$ | $\frac{1}{3\sqrt{3}}\approx 0.19245$ | $0$ | $+\infty$ | $1.000$ ($K_{\rm ax}$ finite!) |

**Breakdown along $b_s = 1/2$** ($z\in(-1/27,0)$, hits conifold at $z_c = -1/27$, $v_{s,c} = 0.462758$; worldsheet instantons **decrease** $G^{\rm exact} < G^{\rm geom}$ because $q < 0$):

| $v_s$ | $u = 1+27z$ | $G^{\rm exact}$ | $G^{\rm geom}$ | $|G^{\rm ex}-G^{\rm gm}|/G^{\rm gm}$ (saxion) | $|K_{\rm ax}^{\rm ex}-K_{\rm ax}^{\rm gm}|/K_{\rm ax}^{\rm gm}$ ($C_4$ axion) |
|---|---|---|---|---|---|
| $4.0$ | $1.000$ | $2.66666667$ | $2.66666667$ | $4.355\times 10^{-12}$ | $4.355\times 10^{-12}$ |
| $2.0$ | $0.99991$ | $1.33333000$ | $1.33333333$ | $2.498\times 10^{-6}$ | $2.498\times 10^{-6}$ |
| $1.0$ | $0.95014$ | $0.66485790$ | $0.66666667$ | $2.713\times 10^{-3}$ | $2.721\times 10^{-3}$ |
| $0.6$ | $0.46117$ | $0.37281642$ | $0.40000000$ | $6.796\times 10^{-2}$ | $7.291\times 10^{-2}$ |
| $0.5$ | $0.12425$ | $0.26302528$ | $0.33333333$ | $0.2109$ | $0.2673$ |
| $0.47$ | $0.01988$ | $0.19385144$ | $0.31333333$ | $0.3813$ | $0.6164$ |
| $0.464$ | $2.776\times 10^{-3}$ | $0.15208191$ | $0.30933333$ | $0.5084$ | $1.034$ |
| $0.46276$ | $2.828\times 10^{-6}$ | $0.08687628$ | $0.30850667$ | $0.7184$ | $2.551$ |
| $v_{s,c}$ (con.) | $0$ | $0$ ($\sim 1/\ln u^{-1}$) | $0.30850525$ | $1.000$ | $+\infty$ ($\sim \ln u^{-1}$) |

**Exact breakdown radii** (for saxion relative error $\delta = |G^{\rm exact} - G^{\rm geom}|/G^{\rm geom}$):

| Threshold $\delta$ | $b_s = 0$: $(v_s,\;\tau^2_{\rm geom})$ | $b_s = 1/2$: $(v_s,\;\tau^2_{\rm geom})$ |
|---|---|---|
| $1\%$ | $(0.8157,\;0.3327)$ | $(0.8272,\;0.3421)$ |
| $10\%$ | $(0.4941,\;0.1221)$ | $(0.5615,\;0.1576)$ |
| $50\%$ | $(0.2650,\;0.0351)$ | $(0.4642,\;0.1077)$ |
| $100\%$ | $(0.1778,\;0.0158)$ | $(0.4628,\;0.1071)$ (conifold) |

Thus, in the weak-coupling geometric window $1 \ll \tau^2 \ll \mathcal{V}^{2/3}$ ($v_s \gg \sqrt{2}$), worldsheet instantons are exponentially negligible ($<10^{-4}$ for $v_s > 1.5$); the geometric scaling $1/(\mathcal{V}\sqrt{\tau^2})$ breaks down **sharply around $v_s \sim 0.5\text{--}0.8$ ($\tau^2 \sim 0.12\text{--}0.34$)**, and exhibits an **opposite-sign $b_s$ bifurcation** (finite orbifold metric $1/(3\sqrt{3})$ at $b_s=0$ vs. vanishing saxion metric / log-divergent dual $C_4$-axion metric at $b_s=1/2$).

**Quantum-corrected finite field distance along $b_s = 0$** (from orbifold $v_s=0$ to $v_{\max}$):
$2\sqrt{\mathcal{V}}\,\Delta\phi_{\rm exact}/M_{\rm Pl}$ vs. geometric $\frac{2\sqrt{6}}{9}v_{\max}^{3/2}$:
$v_{\max}=0.5$: $0.25690$ vs. $0.19245$ (ratio $1.335$);
$v_{\max}=1.0$: $0.61295$ vs. $0.54433$ (ratio $1.126$);
$v_{\max}=2.0$: $1.60838$ vs. $1.53960$ (ratio $1.045$);
$v_{\max}=4.0$: $4.42343$ vs. $4.35465$ (ratio $1.016$).
The $\mathbb{C}^3/\mathbb{Z}_3$ orbifold remains strictly at finite distance (strictly larger than the geometric value because $G^{\rm exact} > G^{\rm geom}$).

### C.2 Exact tree-level $c$-map dictionary and separation of emergent vs. microscopic inputs

Using the exact tree-level $c$-map in the diagonal $(v_b, v_t)$ basis with $X = (1, iv_b, -iv_t)$ and $F_{\rm hom} = -\frac{3}{2}(X_1^3+X_2^3)/X_0$ (so $i(\bar X^I F_I - X^I \bar F_I) = +8\mathcal{V} > 0$, $\mathrm{Im}\,\mathcal{N}_{IJ}$ is strictly negative definite, and $\mathrm{Re}\,\mathcal{N}_{IJ}=0$, all verified symbolically in `partC_metric_comparison_and_cmap.py`):
$$\mathrm{Im}\,\mathcal{N}_{ss} = -9v_t\frac{v_b^3 + \frac{1}{2}v_t^3}{v_b^3 - v_t^3}, \qquad -(\mathrm{Im}\,\mathcal{N})^{-1\,ss} = \frac{1}{9v_t}\frac{v_b^3 + 2v_t^3}{v_b^3 - v_t^3}.$$
With $e^{2\phi_4} = \frac{g_s^2}{2\mathcal{V}}$ and $\tilde\zeta_s = \frac{\theta^2}{2\pi}$, we verify **exact all-orders identities** in SymPy:
$$G_{tt}^{\rm IIA} = \frac{-\mathrm{Im}\,\mathcal{N}_{ss}}{4\mathcal{V}}, \qquad \frac{G_{tt}^{\rm IIB}}{81v_t^2} = \frac{1}{4}k_{ss}^{\rm diag} = \frac{-(\mathrm{Im}\,\mathcal{N})^{-1\,ss}}{4\mathcal{V}} = \frac{1}{3\sqrt{2\tau^2}\mathcal{V}}\cdot\frac{v_b^3+2v_t^3}{v_b^3-v_t^3}.$$
Thus, in the tree-level $c$-map truncated to the O3/O7-even chiral multiplet $T^2 = \tau^2/g_s - i\theta^2/(2\pi)$ (with $b_a = C_2 = C_0 = 0$), the **exact $C_4$-axion kinetic term** is
$$\mathcal{L}_{C_4} = -\frac{g_s^2 M_{\rm Pl}^2}{4\mathcal{V}\,(-\mathrm{Im}\,\mathcal{N}_{ss})}\left(\frac{\partial\theta^2}{2\pi}\right)^2 \;\longrightarrow\; \begin{cases} -\frac{g_s^2 M_{\rm Pl}^2}{12\sqrt{2\tau^2}\mathcal{V}}\left(\frac{\partial\theta^2}{2\pi}\right)^2 & \text{geometric } (v_t \gg 1,\;v_t \ll v_b), \\[4pt] -\frac{g_s^2 M_{\rm Pl}^2}{2\sqrt{3}\,\mathcal{V}}\left(\frac{\partial\theta^2}{2\pi}\right)^2 = -\frac{M_s^2}{2\pi\sqrt{3}}\left(\frac{\partial\theta^2}{2\pi}\right)^2 & \mathbb{C}^3/\mathbb{Z}_3\text{ orbifold }(z\to+\infty,b_s=0), \\[4pt] -\frac{g_s^2 M_{\rm Pl}^2}{4\mathcal{V}}\,\frac{\ln(27/u)}{2\pi}\left(\frac{\partial\theta^2}{2\pi}\right)^2 \sim -\frac{g_s^2 M_{\rm Pl}^2}{4\mathcal{V}}\,\frac{\ln u^{-1}}{2\pi}\left(\frac{\partial\theta^2}{2\pi}\right)^2 \to -\infty & \text{conifold }(z_c=-1/27,b_s=1/2). \end{cases}$$
(At the orbifold point, $-\mathrm{Im}\,\tau \to \frac{1}{6\sqrt{3}}$ gives $-\mathrm{Im}\,\mathcal{N}_{ss} = 9(-\mathrm{Im}\,\tau) \to \frac{\sqrt{3}}{2}$ and $G_{ss}^{SK} = \frac{-\mathrm{Im}\,\mathcal{N}_{ss}}{4\mathcal{V}} \to \frac{\sqrt{3}}{8\mathcal{V}}$ in $v_t = t_s/3$; near the conifold $u = 1+27z \to 0^+$, $\tau = -\frac{1}{6} - \frac{2\pi i}{9\ln(27/u)} + \cdots$ gives $-\mathrm{Im}\,\mathcal{N}_{ss} \sim \frac{2\pi}{\ln(27/u)}$.)

**Complete separation of contributions to $K_{2\bar2} = \frac{1}{3\sqrt{2\tau^2}\mathcal{V}}$:**

| Contribution | Origin / sector | Produced by thresholds? | Exact role in metric |
|---|---|---|---|
| $\kappa_{EEE}=9$ ($\kappa_{sss}^{\rm BG}=-\frac{1}{3}$) | M2/D2–D0 Schwinger integral regularized at conifold $z_c=-1/27$ (`2506.20725`) | **Conditionally yes** (fails at $\mathbb{C}^3/\mathbb{Z}_3$ orbifold $z=\infty$ and on $D_0$) | Sets $\mathrm{Im}\,\tau_{\rm pert}=-\frac{1}{3}v_s \implies 1/\sqrt{\tau^2}$ power law (via 5d linear $|t_s|$ scaling, NOT 4d Type IIB thresholds) |
| $\sum_{d\ge 1}\alpha_0^d \mathrm{Li}_3(q_s^d)$ | Worldsheet / D1 / F1 instantons on $l=C_{(1,-3)}$ | **Yes** (finite 1/2-BPS D2–D0 Schwinger sum) | Drives quantum breakdown at $v_s\sim 0.5\text{--}0.8$; keeps $C_4$ PQ shift symmetry exact |
| $\delta\mathcal{V}_{\alpha'^3} = \frac{135\zeta(3)}{8\pi^3}\approx 0.6542$ | Bulk $\alpha'^3\chi\zeta(3)$ correction (`2506.20725` Eq. 4.24) | No (perturbative $\alpha'^3$ / D0 constant) | Shifts $1/\mathcal{V}$ at subleading $\mathcal{O}(1/\mathcal{V})$ |
| ED3-instantons $\sim e^{-2\pi\tau^2/g_s + i\theta^2}$ | Euclidean D3 wrapping $E=\mathbb{P}^2$ | No (outside $\mathcal{F}_0$ / tree-level $c$-map) | Breaks $\theta^2\to\theta^2+2\pi$ to generate axion potential (and non-perturbative $\mathcal{N}=1$ corrections) |
| Bulk volume $\mathcal{V}$ ($t_b$), $g_s$, orientifold truncation ($b_s=C_2=0$), $\kappa_{EEE}=9$ subtraction | Global compactification & UV data | **Independent microscopic input** | Fixes $1/\mathcal{V}$, $g_s$, which cycle is projected out, and explicitly appears in `2506.20725` Eq. (4.4) |

---

## D. Convergence Tables

### D.1 Local $\mathbb{P}^2$ Picard–Fuchs ODE residuals (`convergence_tables.json`, 120 dps)
$|\mathcal{L}[\varpi_1](0.005)| = 1.96\times 10^{-104}$, $|\mathcal{L}[\varpi_2](0.005)| = 3.91\times 10^{-104}$, $|\mathcal{L}[\varpi_1](10)| = 2.33\times 10^{-120}$, $|\mathcal{L}[\varpi_2](10)| = 4.78\times 10^{-121}$.

### D.2 Local $\mathbb{P}^2$ Taylor continuation at $z = 0.5$ vs. exact ${}_3F_2$ orbifold basis (120 dps)
- **Order convergence** (step factor $1.25$, 25 steps):

| Order | $|\Delta\varpi_1|$ | $|\Delta\varpi_2|$ | $|\Delta\phi_1|$ |
|---|---|---|---|
| $40$ | $2.40\times 10^{-26}$ | $5.87\times 10^{-23}$ | $2.16\times 10^{-23}$ |
| $60$ | $1.46\times 10^{-38}$ | $5.32\times 10^{-35}$ | $1.96\times 10^{-35}$ |
| $90$ | $8.53\times 10^{-57}$ | $4.61\times 10^{-53}$ | $1.69\times 10^{-53}$ |
| $120$ | $5.58\times 10^{-75}$ | $3.99\times 10^{-71}$ | $1.47\times 10^{-71}$ |
| $150$ *(beyond relied-upon)* | $3.88\times 10^{-93}$ | $3.46\times 10^{-89}$ | $1.27\times 10^{-89}$ |

- **Step-factor convergence** (order $120$): `1.5` (14 steps): $1.34\times 10^{-38}, 2.78\times 10^{-35}$; `1.35` (19 steps): $2.60\times 10^{-57}, 9.97\times 10^{-54}$; `1.25` (25 steps): $5.58\times 10^{-75}, 3.99\times 10^{-71}$; `1.15` (40 steps): $8.46\times 10^{-102}, 1.56\times 10^{-97}$.
- **Matching-point convergence** (order $140$, step factor $1.25$): for $z_{\rm match}\in\{0.05,0.1,0.2,0.5,1.0,2.0\}$, $|\Delta\varpi_1|\in[2.54,5.66]\times 10^{-87}$ and $|\Delta\varpi_2(\infty)/\pi^2|\in[1.00,5.58]\times 10^{-84}$.
- **Working precision `dps`:** `60, 80, 100, 120` all reproduce $\mathrm{Im}\,t_c$ and $C_{\rm orb}$ to all 45 stored digits (`partB_data.json`).

### D.3 GV-series truncation convergence vs. exact $G_{t_s\bar t_s}^{\rm rigid}$ (`partC_data.json`, 180-dps GV sum)
Relative error $|G_{N_{\max}} - G_{\rm exact}|/G_{\rm exact}$:

| $(b_s, v_s)$ | $G_{\rm exact}$ | $N=1$ | $N=5$ | $N=10$ | $N=20$ | $N=40$ | $N=80$ | $N=100$ |
|---|---|---|---|---|---|---|---|---|
| $(0.0, 2.00)$ | $1.3333367$ | $6.97\times 10^{-11}$ | $3.10\times 10^{-20}$ | $3.10\times 10^{-20}$ | $3.10\times 10^{-20}$ | $3.10\times 10^{-20}$ | $3.10\times 10^{-20}$ | $3.10\times 10^{-20}$ |
| $(0.0, 1.00)$ | $0.6684255$ | $3.91\times 10^{-5}$ | $1.21\times 10^{-11}$ | $8.97\times 10^{-19}$ | $6.37\times 10^{-19}$ | $6.37\times 10^{-19}$ | $6.37\times 10^{-19}$ | $6.37\times 10^{-19}$ |
| $(0.0, 0.60)$ | $0.4189490$ | $7.93\times 10^{-3}$ | $5.21\times 10^{-5}$ | $3.15\times 10^{-7}$ | $2.47\times 10^{-11}$ | $2.39\times 10^{-19}$ | $5.84\times 10^{-19}$ | $5.84\times 10^{-19}$ |
| $(0.0, 0.50)$ | $0.3653276$ | $2.79\times 10^{-2}$ | $2.12\times 10^{-3}$ | $2.93\times 10^{-4}$ | $1.22\times 10^{-5}$ | $4.86\times 10^{-8}$ | $1.80\times 10^{-12}$ | $1.28\times 10^{-14}$ |
| $(0.0, 0.47)$ | $0.3504126$ | $4.02\times 10^{-2}$ | $6.35\times 10^{-3}$ | $2.24\times 10^{-3}$ | $6.12\times 10^{-4}$ | $1.06\times 10^{-4}$ | $7.36\times 10^{-6}$ | $2.26\times 10^{-6}$ |
| $(0.5, 1.00)$ | $0.6648579$ | $4.08\times 10^{-5}$ | $1.28\times 10^{-11}$ | $9.93\times 10^{-19}$ | $7.15\times 10^{-19}$ | $7.15\times 10^{-19}$ | $7.15\times 10^{-19}$ | $7.15\times 10^{-19}$ |
| $(0.5, 0.50)$ | $0.2630253$ | $0.114$ | $1.50\times 10^{-2}$ | $2.49\times 10^{-3}$ | $1.19\times 10^{-4}$ | $5.19\times 10^{-7}$ | $2.03\times 10^{-11}$ | $1.45\times 10^{-13}$ |
| $(0.5, 0.47)$ | $0.1938514$ | $0.366$ | $0.137$ | $6.88\times 10^{-2}$ | $2.54\times 10^{-2}$ | $5.56\times 10^{-3}$ | $4.57\times 10^{-4}$ | $1.46\times 10^{-4}$ |

*(Floor at $\sim 10^{-18}$ reflects the $10^{-18}$ bisection tolerance on $v_s(z)$; for $v_s \le v_{s,c} = 0.46276$, the $q$-series diverges.)*

### D.4 Compact $D_0$ series truncation (`convergence_tables.json`, 60 dps)
- At $\eta = 10^{-4}$: $|Y(M_n)-Y(45)| = 6.77\times 10^{-23}$ ($M_n=5$), $3.36\times 10^{-43}$ ($10$), `0.0` ($15, 20, 30, 45$).
- At $\eta = 0.1$: $4.59\times 10^{-9}$ ($M_n=5$), $2.09\times 10^{-14}$ ($10$), $1.35\times 10^{-19}$ ($15$), $9.92\times 10^{-25}$ ($20$), $6.49\times 10^{-35}$ ($30$), `0.0` ($45$).

---

## E. Scope, Weakest Step, and What Remains Open

- **Exact scope:** This analysis applies to the single shrinking rigid $\mathbb{P}^2$ blow-up divisor in $\mathbb{P}_{[1,1,1,6,9]}[18]$ (and its local $\mathcal{O}(-3)\to\mathbb{P}^2$ limit, cross-checked against the resolved conifold and diagonal local $\mathbb{P}^1\times\mathbb{P}^1$), at weak coupling $g_s \ll 1$ and large volume $\mathcal{V} \gg 1$ ($0 \le \eta \le 0.1$ on $D_0$), using the $\mathcal{N}=2$ parent prepotential $\mathcal{F}_0$ and tree-level $c$-map.
- **Weakest step:** In the compact $D_0$ analysis (Sec. B.3), we verified the exact analytic continuation of the 2-parameter periods onto $D_0$ for $0 < \eta \le 0.1$ via the $\mathcal{O}(z_1^1)$ $L_1$-ODE integral ($c_{1/3}$ agreement to $2.7\times 10^{-8}$), rather than solving the full blown-up triple intersection $P_3$ ($\eta=1$); and in Part A, the species-scale and tower formulas are exact leading parametric/sharp-cutoff results ignoring $\mathcal{O}(1)$ geometry-dependent spectrum multiplicities and warped throats.
- **Still open:** A genuinely microscopic 4d $\mathcal{N}=1$ Type IIB derivation of $K_{2\bar2} = \frac{1}{3\sqrt{2\tau^2}\mathcal{V}}$ directly from quantizing the tensionless D3-string on $C=(1,-3)$ (or magnetized D5/fractional branes at $\mathbb{C}^3/\mathbb{Z}_3$) without invoking 4d $\mathcal{N}=2$ / 5d M-theory duality or the explicit $\kappa_{ijk}$-subtraction in `2506.20725`; extension to $\mathcal{N}=1$ $g_s$/$\alpha'$/ED3-instanton corrections to the Kähler potential; and resolution of the triple intersection $P_3$ ($\bar x = 0, \eta = 1$) in $\mathbb{P}_{[1,1,1,6,9]}[18]$.

---

## References (All Opened Directly)

1. M. Reece, *"Extra-Dimensional Axion Expectations"*, JHEP 07 (2025) 130, `arXiv:2406.08543v2` (HTML opened: §§1, 4.3, 5.2.1–5.2.5, 7).
2. R. Blumenhagen and A. Gligovic, *"Emergence of CY Triple Intersection Numbers in M-theory"*, JHEP 10 (2025) 048, `arXiv:2506.20725v2` (HTML + Table 5 `GV1b.png` opened: §§2–5, App. A–B).
3. M. Artime, R. Blumenhagen, A. Gligovic, and P. Leivadaros, *"Comments on the Emergence of 4D Topological Amplitudes in M-Theory"*, `arXiv:2603.18681v2` (HTML opened: §§1–4.1).
4. A. Strominger, *"Massless Black Holes and Conifolds in String Theory"*, Nucl. Phys. B 451 (1995) 96, `arXiv:hep-th/9504090v1` (PDF opened: Abstract, §§1, 4).
5. J. Hattab and E. Palti, *"Emergence in String Theory and Fermi Gases"*, JHEP 07 (2024) 144, `arXiv:2404.05176v2` (HTML opened: Abstract, orbifold/local/finite-distance passages).
6. J. Hattab and E. Palti, *"On the particle picture of Emergence"*, JHEP 03 (2024) 065, `arXiv:2312.15440` (abstract only).
7. K. Intriligator, D. R. Morrison, and N. Seiberg, *"Five-Dimensional Supersymmetric Gauge Theories and Degenerations of Calabi-Yau Spaces"*, Nucl. Phys. B 497 (1997) 56, `arXiv:hep-th/9702198` (abstract only).
