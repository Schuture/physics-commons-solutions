# Operational Criterion Distinguishing Genuine Two-Step from Disguised One-Step Nucleation with Unstable Disordered Precursors (PC-002223)

## 1. Executive Summary and Exact Claim

When crystal nucleation from solution meets disordered (liquid-like or amorphous) solute clusters that have no free-energy minimum of their own—as in Salvalaglio et al. (2015) for urea in water (`PMC4291617`)—visual off-diagonal excursions in the two-variable free-energy surface $F(n, n_o)$ (largest solute cluster size $n$, crystal-like molecules $n_o$) **do not** establish a distinct two-step mechanism. Transforming to orthogonal coordinates $(c, a) \equiv (n_o,\, n - n_o)$ removes the kinematic constraint $n \ge n_o$ and yields a sharp, falsifiable **4-regime operational criterion** backed by four exact mathematical results, converged 2D continuous-time Markov chain (CTMC) Transition Path Theory (TPT) calculations, an explicit-particle 3D Potts lattice-gas benchmark ($L = 12$–$24$, 15,360 committor-shooting trajectories), and quantitative mappings to published NaCl (`PMC9802385`) and urea-in-water (`PMC4291617`) parameters.

**Exact claim (scope-limited):**
1. **Thermodynamic wetting threshold (Theorem 1):** In the 3D core–shell composite-cluster model (`PMC9802385` Eq. 18) with an *unstable* bulk amorphous phase ($\Delta\mu_{AS} = k_B T \ln(S/S_A) < 0$, no bulk amorphous basin), a finite equilibrium disordered shell ($a^*(r) > 0$) still minimizes $\Delta F(c+a, c)$ whenever the spreading parameter $\mathcal{S} = \sigma_{CS} - \sigma_{AS} - \sigma_{CA}$ exceeds the explicit threshold $\mathcal{S}_{\rm crit}(r, S) = \frac{\xi}{1 - 2\xi/r}\!\left(\frac{|\Delta\mu_{AS}|}{v_0} + \frac{2\sigma_{AS}}{r}\right)$ (for $r > 2\xi$). By the exact envelope theorem, this lowers $\sigma_{\rm eff}(r, S) < \sigma_{CS}$ with $\partial\sigma_{\rm eff}/\partial\ln S < 0$, producing an observable nucleation-theorem excess $-\partial(\beta\Delta F^*)/\partial\ln S = \langle c+a\rangle_{\rm TS} - \langle a\rangle_{c=0}$, anomalous rate-law steepening, and supersaturation-dependent polymorph barrier shifts strictly below $S_A$.
2. **Exact non-identifiability / disguised 1-step theorem (Theorem 2):** For any separable free energy $\beta\Delta F(c,a) = F_1(c) + F_2(a)$ with orthogonal reversible dynamics and arbitrary diffusivity ratio $D_a/D_c$ or shell softness, the committor satisfies $q(c,a) = q_1(c)$ identically, the rate $k_{AB}$ and transition-path-time (TPT) distribution are invariant to $F_2$ and $D_a$, and all dynamic coupling metrics vanish ($\eta_q = \mathcal{G}_q = \Delta a_{\rm TPE} = D_{\rm KL} = \mathcal{L}^{\rm dyn}_{a,c} = 0$, $\mathcal{A} = 1$), even when the $(n, n_o)$ projection lies far off the diagonal (e.g., $\langle n\rangle_{\rm TS}/\langle c\rangle_{\rm TS} = 1.43$) and even when the MSM spectral gap $\lambda_2/\lambda_1$ is small ($1.56$ at $D_a = 5$).
3. **Exact kinetic irreducibility and adiabaticity bound (Theorems 3–4):** For any reversible CTMC on $(c, a)$ with orthogonal moves, the Dirichlet variational principle gives $J_{\rm 2D} \le J_{\rm 1D,eff}$, with equality iff $q(c,a) = q_1(c)$; moreover, the conditional reactive shell distribution equals the equilibrium slice ($\rho_{\rm TPE}(a|c) = \pi(a|c)$) and the dynamic excess loop area $\mathcal{L}^{\rm dyn}_{a,c}$ vanishes iff $q(c,a)$ is independent of $a$ (specifically, for orthogonal moves with $a$-independent $w_c^\pm(c)$, $\mathcal{L}^{\rm dyn}_{a,c}$ vanishes as $D_a/D_c\to\infty$; with diagonal internal moves, it approaches a small nonzero constant). Thus a *static* 2D FES cannot separate fast-shell adiabatic wetting (**Regime 1**) from non-adiabatic, dynamically distinct unstable-precursor two-step nucleation (**Regime 2**).
4. **Numerical & particle-level validation:** All four theorems hold to numerical tolerance ($10^{-16}$–$10^{-6}$) in the exact 2D CTMC solver, converged across box cutoffs $(c_{\max}, a_{\max}, c_B) = (45,55,38)$ to $(75,85,64)$ and 2× mesh refinement ($\Delta c = 1.0 \to 0.5$, 17,061 states). In the explicit-particle 3D Potts lattice-gas ($Q=6$, $J_{\rm iso}+J_{\rm cry}=1.80$, $L=12,16,20,24$), the supercritical wetting regime ($J_{\rm iso}=0.55$, zero amorphous bistability confirmed in bulk and WHAM $F(0,a)$) exhibits $3.8\times$–$6.7\times$ larger $\Delta a_{\rm TPE}$, $2.6\times$–$5.2\times$ larger $D_{\rm KL}$, $5.4\times$ larger $\mathcal{L}^{\rm dyn}_{a,c}$, a significant core-controlled committor slope $\partial q/\partial a|_c = +0.00421 \pm 0.00069$ ($t = +6.11$), and a steeper nucleation-theorem slope $\partial\ln J/\partial\mu = 24.69 \pm 1.63$ vs $19.18 \pm 1.06$ for the non-wetting control ($J_{\rm iso}=0.00$).
5. **Application to published NaCl and urea-in-water data (honest boundary):** Plugging Bulutoglu et al. (2022, `PMC9802385` Tables 1–2) parameters for aqueous NaCl at $m = 15\text{ mol/kg}$ ($\Delta\mu_{AS} = -0.63\text{ kJ/mol ion} < 0$, unstable bulk amorphous) gives $\mathcal{S} = +13.25\text{ mJ/m}^2 > \mathcal{S}_{\rm crit}(r^*) = +3.54\text{ mJ/m}^2$, placing it in Regime 2 under matched/slow-shell mobility ($\eta_q = 0.339$, $\mathcal{A} = 0.604$, $\Delta a_{\rm TPE} = +8.07$, $\mathrm{CV}_{t_{\rm TP}} = 0.449$, no second basin or spectral-gap collapse $\lambda_2/\lambda_1 = 159.9$), whereas $m = 18\text{ mol/kg}$ ($\Delta\mu_{AS} = +3.50 > 0$) jumps to $\mathrm{CV}_{t_{\rm TP}} = 0.988$ (exponential intermediate dwell). For urea in water (`PMC4291617` Table 1), our CNT check reproduces the published critical sizes ($N^*_{\rm CNT} = 707.1$ vs $653$ at 300 K; $531.5$ vs $552$ at 273 K), derives the quantitative wetting bound $\mathcal{S}_{\rm crit}/\gamma_{\rm eff} = 0.798$ at $S=2.5, S_A=3.0, \xi=0.35\text{ nm}$ ($\gamma_{\rm eff}=27.47\text{ mJ/m}^2$), and specifies concrete committor and nucleation-theorem tests. **Because all-atom GAFF/water urea reactive trajectories and committor shooting were not generated here, classifying urea in water among Regimes 0, 1, and 2 remains open (`partial` with respect to the full problem statement).**

---

## 2. Literature Context (Opened Papers Only)

- **Sosso et al., *Chem. Rev.* 116, 7078–7116 (2016), [arXiv:1611.06456](https://arxiv.org/html/1611.06456) (HTML opened):** Reviews Salvalaglio et al. (2015) urea/water FES (Fig. 17) where disordered clusters have no free-energy minimum and the transition state has a crystalline core; cites the Agarwal & Peters (2014) label "crystallization-limited two-step" and poses whether it is physically distinct from one-step nucleation.
- **Salvalaglio et al., *PNAS* 112, E6–E14 (2015), [PMC4291617](https://pmc.ncbi.nlm.nih.gov/articles/PMC4291617/) (HTML opened):** Well-tempered metadynamics of urea in water (GAFF/TIP3P): Table 1 gives $S_2$ ($T=300\text{ K}, x_0=0.086, x^*=0.056, \sigma'=14.3\text{ kJ/mol}, N^*=653$) and $S_3$ ($T=273\text{ K}, x_0=0.086, x^*=0.041, \sigma'=20.43\text{ kJ/mol}, N^*=552$); Fig. 6 reweights $S_2$ to $S=2.5$ in $(n_o, n)$ showing transient hydrated disordered clusters; Fig. 8 reports metastable form II favored at small sizes, converting to form I near $N_c \simeq 50$.
- **Finney & Salvalaglio (2022), [arXiv:2111.08038](https://arxiv.org/abs/2111.08038) (abstract opened):** MSM + committor study of NaCl showing coexisting classical and transient-disordered pathways without stable prenucleation clusters.
- **Bulutoglu et al., *PNAS Nexus* 1, pgac033 (2022), [PMC9802385](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9802385/fullTextXML) (XML opened):** 2D umbrella sampling in $(n_c, n_\rho)$ for aqueous NaCl at $m=15$ and $18\text{ mol/kg}$ fitted to the core–shell composite-cluster model (Eq. 18, reformulated from vapor–liquid–solid capillarity). Tables 1–2 report $\Delta\mu_{CS}=3.03\pm0.3$, $\sigma_{CS}=60.05\pm2.8$, $\Delta\mu_{AS}=-0.63\pm0.07\text{ kJ/mol ion}$, $\sigma_{AS}=-3.2\pm0.5$, $\sigma_{CA}=50.0\pm2.4\text{ mJ/m}^2$, $\xi=0.079\pm0.008\text{ nm}$ ($v_m=0.024\text{ nm}^3/\text{ion}$) at $m=15\text{ mol/kg}$; and $\Delta\mu_{CS}=5.9\pm0.4$, $\sigma_{CS}=98.4\pm5.7$, $\Delta\mu_{AS}=+3.5\pm0.3$, $\sigma_{AS}=103\pm7$, $\sigma_{CA}=167\pm10$, $\xi=0.42\pm0.05\text{ nm}$ at $m=18\text{ mol/kg}$. Does not formulate an unstable-precursor criterion or test urea.
- **Finney & Salvalaglio, *Faraday Discuss.* 243, 417–434 (2023), [arXiv:2212.12486](https://arxiv.org/html/2212.12486) (HTML opened):** VAMP/tICA MSMs on supersaturated *colloids* separated by *two barriers* (multimodal CV distributions). Does not analyze unstable precursors (0 occurrences of `unstable`) or urea trajectories.
- **Minh & Sarupria (Sep 2026), [arXiv:2609.09518](https://arxiv.org/html/2609.09518) (HTML opened):** Unbiased $\infty$RETIS path sampling of NaCl at $12, 13, 14\text{ mol/kg}$ ($S=3.2,3.5,3.8$) showing continuous coexistence of one-step-like and two-step-like trajectories inside one broad reaction channel with patchy amorphous layers, linked qualitatively to Kashchiev's $n_{\rm AO}^*\to\infty$ composite-cluster limit (§2.7). Explicitly notes that reactive-only conditional free energies cannot resolve turnovers/critical sizes; does not analyze unstable-precursor criteria generally or urea in water.

*(Gap: none of these opened papers supplies a general, theorem-backed operational criterion separating disguised 1-step, adiabatic unstable-precursor wetting, non-adiabatic unstable-precursor 2-step, and metastable-precursor ripening regimes, nor tests it via exact TPT/Doob-moment solvers plus an explicit-particle model.)*

---

## 3. Theoretical Framework and Exact Proofs

Let $(c, a) \equiv (n_o,\, n - n_o) \in \mathbb{Z}_{\ge 0}^2$ with crystal core size $c$ and disordered shell size $a \ge 0$, reactant $A$ at $c=0$, and product $B = \{c \ge c_B\}$.

### 3.1 Theorem 1 — Wetting Threshold and Nucleation-Theorem Signature ($\Delta\mu_{AS} < 0$)

Consider the 3D core–shell composite-cluster free energy (`PMC9802385`, Eq. 18):
$$\Delta F(c, a) = -(c+a)\Delta\mu_{AS} - c\Delta\mu_{CA} + 4\pi R^2\sigma_{AS} + 4\pi r^2\sigma_{CA} + 4\pi R^2\mathcal{S}\,e^{-(R-r)/\xi},$$
where $R = [3v_0(c+a)/(4\pi)]^{1/3}$, $r = [3v_0 c/(4\pi)]^{1/3}$, $\mathcal{S} = \sigma_{CS}-\sigma_{AS}-\sigma_{CA}$, $\Delta\mu_{AS} = k_B T\ln(S/S_A)$, and $\Delta\mu_{CS} = \Delta\mu_{AS}+\Delta\mu_{CA} = k_B T\ln S$.

*Proof.* At fixed $c > 0$ and $\Delta\mu_{AS} < 0$, $\sigma_{AS} \ge 0$, we have $\Delta F(c, a) \to +\infty$ as $a \to \infty$ (no bulk amorphous phase or interior saddle along $c=0$). Using $dR/da = v_0/(4\pi R^2)$ and $d(4\pi R^2)/dR = 8\pi R$, differentiating at $a = 0^+$ ($R = r$) yields:
$$\left.\frac{\partial\Delta F}{\partial a}\right|_{a=0^+} = -\Delta\mu_{AS} + v_0\!\left[\frac{2(\sigma_{AS}+\mathcal{S})}{r} - \frac{\mathcal{S}}{\xi}\right].$$
Setting $\partial_a\Delta F|_{0^+} < 0$ for $r > 2\xi$ gives the exact wetting threshold:
$$\mathcal{S} > \mathcal{S}_{\rm crit}(r, S) \equiv \frac{\xi}{1 - 2\xi/r}\!\left(\frac{|\Delta\mu_{AS}|}{v_0} + \frac{2\sigma_{AS}}{r}\right).$$
For $r \gg \xi$ and $\mathcal{S} > \mathcal{S}_{\rm crit}$, setting $\partial_a\Delta F = 0$ yields the optimal shell thickness $\Delta h^*(S) \simeq \xi\ln\!\left(\frac{v_0\mathcal{S}}{\xi|\Delta\mu_{AS}|}\right) > 0$, reducing the effective interfacial tension below $\sigma_{CS}$:
$$\sigma_{\rm eff}(S) \simeq \sigma_{CA} + \sigma_{AS} + \frac{\xi|\Delta\mu_{AS}|}{v_0}\!\left(1 + \ln\frac{v_0\mathcal{S}}{\xi|\Delta\mu_{AS}|}\right) < \sigma_{CS}.$$
Defining the reduced profile $\beta\Delta F_{\rm eff}(c; S) = -\ln\sum_a e^{-\beta\Delta F(c,a)} + \ln\sum_a e^{-\beta\Delta F(0,a)}$ and differentiating at its maximum $c^*(S)$ (envelope theorem; since $\partial(\beta\Delta F)/\partial\ln S = -(c+a)$):
$$-\frac{\partial(\beta\Delta F_{\rm eff}^*)}{\partial\ln S} = \langle c + a\rangle_{\rm TS} - \langle a\rangle_{c=0}.$$
Because $\partial\sigma_{\rm eff}/\partial\ln S = -(k_B T\xi/v_0)\ln[v_0\mathcal{S}/(\xi|\Delta\mu_{AS}|)] < 0$, the excess $\langle a\rangle_{\rm TS} \simeq A(r^*)\Delta h^*(S)/v_0$ grows monotonically as $S \uparrow S_A$ **even though no bulk amorphous basin exists**, bending $\ln k_{AB}$ vs $(\ln S)^{-2}$ steeply relative to bare CNT. $\square$

*Polymorph consequence:* For two crystal polymorphs $I$ (bulk-stable, $\mu_I < \mu_{II}$) and $II$ (metastable, larger spreading parameter $\mathcal{S}_{II} > \mathcal{S}_I$), differential wetting reduces $\sigma_{II,\rm eff}(S) - \sigma_{I,\rm eff}(S)$ selectively as $S \uparrow S_A$, shifting or inverting the barrier difference $\beta(\Delta F^*_{II} - \Delta F^*_I)$ relative to bare CNT without requiring a bulk amorphous basin.

### 3.2 Theorem 2 — Exact 1D-Reducibility (Non-Identifiability of Disguised 1-Step Nucleation)

Suppose a reversible Markov process on $(c, a)$ has separable free energy $\beta\Delta F(c,a) = F_1(c) + F_2(a)$, reactant $A = \{c=0,\ \forall a\}$, product $B = \{c \ge c_B,\ \forall a\}$, and orthogonal transitions $(c,a)\leftrightarrow(c\pm 1, a)$ with $a$-independent rates $w_c^\pm(c)$ and $(c,a)\leftrightarrow(c, a\pm 1)$ with $c$-independent rates $w_a^\pm(a)$.

*Proof.* Let $q_1(c)$ solve the 1D backward equation $L_c q_1 = 0$ with $q_1(0)=0, q_1(c_B)=1$. Since $L = L_c \otimes I_a + I_c \otimes L_a$ and $L_a \mathbf{1}_a = 0$, the function $q(c,a) = q_1(c)$ satisfies $Lq = 0$ on $I$ with exact boundary values on $A$ and $B$; by uniqueness of harmonic extensions for irreducible chains, $q(c,a) \equiv q_1(c)$ for *all* $F_2$ and $D_a$. Consequently: (i) $\partial_a q \equiv 0$ ($\eta_q = \mathcal{G}_q = 0$); (ii) the reactive flux $J_{\rm 2D} = \frac{1}{2}\sum_{x,y}\pi_x L_{xy}(q_y-q_x)^2 = J_{\rm 1D}(F_1, w_c)$ and $k_{AB}$ are strictly independent of $F_2$ and $D_a$; (iii) the Doob $h$-transformed generator decomposes as $L^h = L_c^h \otimes I_a + I_c \otimes L_a$, so the TPT distribution is strictly identical to 1D; (iv) $\rho_{\rm TPE}(a|c) = \pi(a|c)$, so $\Delta a_{\rm TPE}(c) = D_{\rm KL} = \mathcal{L}^{\rm dyn}_{a,c} = 0$. Yet in Salvalaglio's $(n_o, n) = (c, c+a)$ projection, $\langle n\rangle_{\rm TS}/\langle c\rangle_{\rm TS} = 1 + \langle a\rangle_{F_2}/c^*$ can be arbitrarily large. $\square$

### 3.3 Theorem 3 — Rayleigh–Ritz / Dirichlet Adiabaticity Bound

For any reversible CTMC on $(c, a)$ with orthogonal $c$-moves ($|c'-c| \le 1$) and $a$-moves ($c'=c$), $A = \{c=0\}$, $B = \{c \ge c_B\}$, the exact TPT flux obeys:
$$J_{\rm 2D} = \inf_{\substack{q|_A=0,\,q|_B=1}} \frac{1}{2}\sum_{x,y} \pi_x L_{xy}(q_y-q_x)^2 \;\le\; \inf_{q=q(c)} \mathcal{E}(q) = \left(\sum_{c=0}^{c_B-1} \frac{1}{C_c}\right)^{-1} \equiv J_{\rm 1D,eff},$$
where $C_c = \sum_a \pi(c,a)\,w_c^+(c,a)$ is the Boltzmann-averaged inter-slice conductance. Hence the **adiabaticity ratio** $\mathcal{A} \equiv J_{\rm 2D}/J_{\rm 1D,eff} \in (0, 1]$, with equality iff the exact committor $q(c,a)$ is independent of $a$ (fast-shell adiabatic limit or Theorem 2). Thus $1 - \mathcal{A}$ exactly measures non-adiabatic kinetic gating by slow precursor dynamics. *(In fact, the same variational bound $\inf_q \mathcal{E}(q) \le \inf_{q=q(c)} \mathcal{E}(q)$ holds for any reversible chain with $|c'-c|\le 1$, including internal diagonal moves $(c,a)\to(c+1,a-1)$ and $A=\{(0,0)\}$ when the slice conductance $C_c$ sums over all $c\to c+1$ edges; we verify $\mathcal{A}\le 1$ numerically across all models.)*

### 3.4 Theorem 4 — Exact TPT Conditional-Shell Equivalence & Dynamic Loop Area

For any reversible CTMC, the reactive density is $\rho_R(c,a) = \pi(c,a)\,q(c,a)(1-q(c,a))$ (Metzner–Schütte–Vanden-Eijnden TPT). Therefore:
$$\rho_{\rm TPE}(a|c) = \pi(a|c) \quad\Longleftrightarrow\quad q(c,a)\bigl(1-q(c,a)\bigr) \text{ is independent of } a.$$
Provided $q(c,a)$ does not jump across $q = 1/2$ to $1 - q_1(c)$ at fixed $c$ (e.g., under continuity in $a$ in the continuum limit, or no crossing of $q=1/2$ at fixed $c$ on a discrete graph), this holds iff $q(c,a) = q_1(c)$. In particular, define the **pre-critical dynamic excess loop area**
$$\mathcal{L}^{\rm dyn}_{a,c} \equiv \frac{1}{c^*}\,\mathbb{E}_{\rm TPE}\!\left[\int_0^{c^*}\bigl(a(t) - \langle a\rangle_{\rm eq}(c(t))\bigr)\,dc(t)\right] = \frac{1}{2 J_{\rm 2D}c^*}\sum_{\substack{(u,v)\\ \max(c_u,c_v)\le c^*}} \pi_u L_{uv}(q_v-q_u)\!\left(\frac{a_u+a_v}{2} - \frac{\bar a_{\rm eq}(c_u)+\bar a_{\rm eq}(c_v)}{2}\right)(c_v-c_u)$$
(equivalently, summing over unordered edges $\{u,v\}$ without the factor $\frac{1}{2}$, which matches the net edge flux implemented in `verify_theorems_and_master_eq.py`; note also that the factor $\frac{1}{2}$ matches the symmetric Dirichlet sum $\frac{1}{2}\sum_{(u,v)}\pi_u L_{uv}(q_v-q_u)^2$, or equivalently $\frac{1}{J_{\rm 2D}c^*}\sum_{(u,v)} f^+_{uv}(\cdots)$ using the one-way effective flux $f^+_{uv} = \pi_u L_{uv}\max(q_v-q_u, 0)$).
For **orthogonal** dynamics with $a$-independent $w_c^\pm(c)$, $\mathcal{L}^{\rm dyn}_{a,c}$ vanishes identically both in the decoupled 1-step limit (Theorem 2) and as $D_a/D_c \to \infty$ (verified: $D_a=600, D_{\rm ord}=0, D_{\rm dir}=0.2$ gives $\mathcal{L}^{\rm dyn}=-0.0016$, discretization offset). **Crucial qualification:** when *diagonal* internal moves $(c,a)\leftrightarrow(c+1,a-1)$ are present, $a_{\rm mid} = a - \frac{1}{2}$ correlates with $dc$ even when $q=q_1(c)$, so $\mathcal{L}^{\rm dyn}_{a,c}$ approaches a small nonzero constant as $D_a\to\infty$ (at fixed $D_{\rm ord}=0.5, D_{\rm dir}=0.2$: $D_a=60\to 0.3414$, $600\to 0.3181$, $6000\to 0.3158$; compare $D_a=0.2\to 2.8866$). Thus $\mathcal{L}^{\rm dyn}_{a,c}$ distinguishes slow-shell dynamic lag from the adiabatic limit cleanly once compared against its $D_a\to\infty$ baseline.

---

## 4. Operational 4-Regime Classification Table

Evaluate all observables in orthogonal coordinates $(c, a = n-c)$:
- **Thermodynamic enhancement** $\mathcal{E}_{\rm th} = k_{\rm 1D,eff}/k_{\rm bare}$ (normalized per reactant probability $\pi_{c=0}$ vs $\pi_{(0,0)}$!).
- **Adiabaticity** $\mathcal{A} = J_{\rm 2D}/J_{\rm 1D,eff}$; **sequential flux fraction** $\mathcal{R}_{\rm seq}$ (fraction of net flux crossing $c^*-1\to c^*$ via internal ordering $(c^*-1,a+1)\to(c^*,a)$ vs direct attachment).
- **Committor tilt** $\eta_q = \sum_{q\in[0.05,0.95]}\rho_R|\partial_a q|\,/\,\sum\rho_R\|\nabla q\|$ and **conditioned gain** $\mathcal{G}_q = q(c^*,a_{90})-q(c^*,a_{10})$ (or partial derivative $\partial q/\partial a|_c$).
- **Reactive excess shell** $\Delta a_{\rm TPE}$ (averaged over $c\le c^*$), slice **KL divergence** $D_{\rm KL}(\rho_{\rm TPE}(a|c)\|\pi(a|c))$, and **dynamic loop area** $\mathcal{L}^{\rm dyn}_{a,c}$.
- **Basin/timescale probes:** interior local minimum in $F(0,a)$ (depth $\ge 0.5\,k_B T$), Doob-exact TPT coefficient of variation $\mathrm{CV}_{t_{\rm TP}}$, and generator spectral gap $\lambda_2/\lambda_1$.

| Regime | Bulk $F(0,a)$ | $\mathcal{E}_{\rm th}$ | $\mathcal{A}$ | $\eta_q,\ \mathcal{G}_q$ | $\Delta a_{\rm TPE},\ \mathcal{L}^{\rm dyn}_{a,c}$ | $\mathrm{CV}_{t_{\rm TP}}$ | Observable signature |
|---|---|---|---|---|---|---|---|
| **R0: Disguised 1-step** | No basin ($\Delta\mu_{AS}<0$, $\mathcal{S}\le\mathcal{S}_{\rm crit}$) | $\approx 1$ | $\approx 1$ | $\approx 0$ | $\approx 0$ | $<0.5$ | Bare CNT linear; $(n_o,n)$ may still bend! |
| **R1: Adiabatic wetting 2-step** | No basin ($\Delta\mu_{AS}<0$, $\mathcal{S}>\mathcal{S}_{\rm crit}$) | $\gg 1$ | $\approx 1$ | $\approx 0$ | $\approx 0$ | $<0.5$ | Steepened $\partial\ln J/\partial\ln S$; polymorph shift; 1D $F_{\rm eff}(c)$ exact |
| **R2: Dynamic unstable 2-step** | No basin ($\Delta\mu_{AS}<0$) | $\gg 1$ | $<0.85$ | $>0.2$ | $>0.5$ | $<0.55$ | Non-adiabatic rate gating, tilted $q(c,a)$, S-curve overshoot in TPE |
| **R3: Metastable ripening 2-step** | Interior basin ($\Delta\mu_{AS}>0$) | $\gg 1$ | varies | varies | large | $\to 1$ when basin dwell dominates | Bimodal $P(c,a)$; exponential dwell in precursor basin |

*Key negative finding on spectral gaps:* Both R0a (separable, $\lambda_2/\lambda_1 = 1.56$ at $D_a = 5$) and R2a ($\lambda_2/\lambda_1 = 28.2$) show that **$\lambda_2/\lambda_1$ and VAMP/MSM multimodality alone neither detect R2 nor rule out R0a** when precursors are unstable.

---

## 5. Exact 2D Master-Equation Verification & Convergence

Script: [`verify_theorems_and_master_eq.py`](file://verify_theorems_and_master_eq.py). Data: [`master_eq_results.json`](file://data/master_eq_results.json), [`master_eq_fields.npz`](file://data/master_eq_fields.npz). Elementary reversible moves: shell aggregation $(c,a)\leftrightarrow(c,a+1)$ ($D_a$), internal $n$-conserving ordering $(c,a)\leftrightarrow(c+1,a-1)$ ($D_{\rm ord}$), direct crystal attachment $(c,a)\leftrightarrow(c+1,a)$ ($D_{\rm dir}$).

### 5.1 Machine-Precision Theorem Checks
- **Theorem 1** ($v_0=1, \xi=0.48, \sigma_{AS}=0.22, \sigma_{CA}=0.28, \sigma_{CS}=0.95, \mu_{CA}=1.02, S=2.0$): finite-diff $\partial_a\Delta F|_{0^+}$ relative error $= \mathbf{9.10\times 10^{-8}}$; envelope-theorem $-\partial(\beta\Delta F^*_{\rm eff})/\partial\ln S = 87.850901$ vs $\langle c+a\rangle_{\rm TS}-\langle a\rangle_{c=0} = 87.850900$ (abs err $= \mathbf{8.92\times 10^{-7}}$); at $c=1000$, $\Delta h^*=0.340$ (asymp $0.506$) and $\sigma_{\rm eff}=0.889$ (asymp $0.822$, bare $0.950$).
- **Theorem 2** (separable $F_1(c)+0.08a$, orthogonal): at $D_a=5$ and $D_a=0.02$, $\mathcal{E}_{\rm th}=1.000000000000$, $\mathcal{A}=1.000000000000$, $\eta_q = 4.17\times 10^{-16}$, $\mathcal{G}_q = 2.22\times 10^{-16}$, $\Delta a_{\rm TPE} = -1.17\times 10^{-14}$, $\mathcal{L}^{\rm dyn}_{a,c} = -1.12\times 10^{-14}$, and $k_{AB}(D_a=0.02)/k_{AB}(D_a=5) = \mathbf{1.000000000000}$, despite $\langle n\rangle_{\rm TS}/\langle c\rangle_{\rm TS} = \mathbf{1.43}$ and $\lambda_2/\lambda_1 = \mathbf{1.56}$ ($D_a=5$).
- **Theorem 3** (orthogonal versions of all 6 models): $\max \mathcal{A} = \mathbf{1.0000000000000000}$ (0 violations).

### 5.2 Exact 4-Regime Table (All 3 Moves Active Except R0a)

| Model $(D_a, D_{\rm ord}, D_{\rm dir})$ | $\Delta F^*$ | $c^*$ | $\bar a_{\rm eq}^*$ | $a_{\rm TS}$ | Basin | $\mathcal{E}_{\rm th}$ | $\mathcal{A}$ | $\mathcal{R}_{\rm seq}$ | $\eta_q$ | $\mathcal{G}_q^{\rm eq}$ | $\Delta a_{\rm TPE}$ | $D_{\rm KL}$ | $\mathcal{L}^{\rm dyn}$ | $\mathrm{CV}_{t_{\rm TP}}$ | $\lambda_2/\lambda_1$ | $p_{\rm edge}$ | Class |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `R0a_fake_2step_sep` $(1,0,1)$ | 10.2 | 28 | 9.3 | 9.3 | F | 1.00 | 1.000 | 0.000 | 0.000 | 0.000 | 0.00 | 0.00 | 0.00 | 0.492 | 20.9 | 3.9e-4 | R0 |
| `R0b_nonwetting_1step` $(2,0.2,1)$ | 5.9 | 13 | 0.7 | 0.7 | F | 1.63 | 0.988 | 0.102 | 0.095 | 0.012 | 0.04 | 0.00 | 0.08 | 0.402 | 129.8 | 1.8e-18 | R0 |
| `R1_thermo_adiab` $(60,0.5,0.2)$ | 15.0 | 32 | 6.2 | 5.8 | F | 24.1 | 0.991 | 0.700 | 0.010 | 0.006 | 0.03 | 0.00 | 0.34 | 0.470 | 34.0 | 1.1e-9 | R1 |
| `R2a_dyn_slow` $(0.2,2.0,0.01)$† | 15.0 | 32 | 6.2 | 6.5 | F | 1.36e3 | **0.092** | 0.947 | **0.671** | **0.509** | **4.17** | **0.95** | **4.77** | 0.455 | 28.2 | 1.1e-9 | R2 |
| `R2b_dyn_catalytic` $(1,1,0.05)$ | 10.4 | 26 | 4.6 | 5.1 | F | 1.29e3 | **0.103** | 0.570 | **0.668** | **0.412** | **4.44** | **0.68** | **5.10** | 0.452 | 75.5 | 1.5e-9 | R2 |
| `R3_metastable_ripening` $(2,0.04,0.001)$‡ | 7.6 | 17 | 62.6 | 62.2 | T‡ | >1e7 | 0.956 | 0.973 | 0.023 | 0.018 | 22.23 | 0.36 | 5.00 | 0.437 | 222.3 | 0.12 | R3 |
| `R3b_deep_ripening` $(2,0.02,0.001)$‡ | 19.8 | 41 | 57.0 | 54.4 | T‡ | 1.2e10 | 0.991 | 0.945 | 0.010 | 0.010 | 7.72 | 0.18 | 0.09 | 0.468 | **2.65** | 0.25 | R3 |

†`R2a` shares the **exact same 2D FES** as `R1`, with both slower shell diffusion ($D_a=0.2$ vs $60$) and higher internal-vs-direct ratio ($D_{\rm ord}=2.0, D_{\rm dir}=0.01$ vs $0.5, 0.2$), which raises $\mathcal{E}_{\rm th}$ from $24.1$ to $1358$. Pure $D_a$-only control holding $(D_{\rm ord}, D_{\rm dir})=(0.5,0.2)$ fixed ($\mathcal{E}_{\rm th}=24.07$ identical): $D_a=60$ gives $\mathcal{A}=0.9907, \eta_q=0.0103, \Delta a_{\rm TPE}=0.0317, \mathcal{L}^{\rm dyn}=0.3414$, whereas $D_a=0.2$ gives $\mathcal{A}=0.4553, \eta_q=0.5793, \Delta a_{\rm TPE}=2.9479, \mathcal{L}^{\rm dyn}=2.8866$.
‡In `R3` and `R3b`, `amorphous_min` equals the reflecting boundary $a_{\max}$ ($70$ and $60$, respectively), because with $\Delta\mu_{AS}>0$ the bare-droplet free energy $F(0,a)$ decreases monotonically past the nucleation peak ($F(0,120)=-0.89$ in `R3`, $F(0,110)=-7.31$ in `R3b`). This reflecting-wall clipping explains why `R3`/`R3b` show $\mathrm{CV}_{t_{\rm TP}}=0.437/0.468$ rather than $\to 1$ (unlike `NaCl m=18`, where $\mathrm{CV}_{t_{\rm TP}}=0.988$).

![Exact 2D master-equation comparison](figures/fig1_master_eq_regimes.png)

*Supersaturation sweep ($S\in[1.90, 3.05] < S_A = 3.39$, `fig2_observables_and_polymorph.png`):* In `R0b`, $a_{\rm TS}$ stays microscopic ($0.48\to 0.98$), and the rate slope matches bare CNT ($\partial\ln k/\partial\ln S$ ratio $= 0.975$ at $S=2.48$). In `R1` (adiabatic wetting), $a_{\rm TS}$ surges from **$2.12\to 15.32$** as $S\uparrow S_A$, lifting the slope ratio to **$1.076$** (and quadratic curvature vs $1/(\ln S)^2$ from $3.336$ bare to $3.685$ wetting). In `R2a` (slow shell), non-adiabatic gating damps the shell growth ($5.77\to 7.47$, ratio $1.032$).

*Polymorph gap shift (`fig2`, right):* With $\mu_{II}-\mu_I = 0.08\,k_B T$, $\sigma_{I,S}=0.88$, $\sigma_{II,S}=0.98$, $\sigma_{I,A}=0.40$, $\sigma_{II,A}=0.20$, $\sigma_{AS}=0.22, \xi=0.45$: for $S \ge 1.75$ (where both bare and wetted $c^* < 180$; note bare CNT is capped at $c_{\max}=180$ for $S\le 1.60$), unstable-precursor wetting slashes $\beta(\Delta F^*_{II}-\Delta F^*_I)$ from **$+13.97 \to +4.96$** at $S=2.05$ and from **$+7.85 \to +0.72$** at $S=2.50$ ($\sim 1250\times$ relative boost for Form II without any bulk amorphous stability).

![Supersaturation and polymorph observables](figures/fig2_observables_and_polymorph.png)

### 5.3 Box-Size, Boundary, and Mesh-Refinement Convergence (`R2a_dynamic_slow_shell`)

| $(c_{\max}, a_{\max}, c_B, \Delta c)$ | States | $\ln k_{AB}$ | $\mathcal{A}$ | $\mathcal{R}_{\rm seq}$ | $\eta_q$ | $\Delta a_{\rm TPE}$ | $\mathcal{L}^{\rm dyn}$ | $\mathrm{CV}_{t_{\rm TP}}$ | Flux err | $p_{\rm edge}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(45, 55, 38, 1.0)$ | 2,576 | -19.3697 | 0.1166 | 0.9599 | 0.6672 | 4.164 | 4.598 | 0.4222 | 3.2e-14 | 2.1e-7 |
| $(60, 70, 52, 1.0)$ | 4,331 | -19.9616 | 0.0920 | 0.9466 | 0.6710 | 4.166 | 4.766 | 0.4551 | 1.6e-13 | 1.1e-9 |
| $(75, 85, 64, 1.0)$ | 6,536 | -20.0745 | 0.0862 | 0.9463 | 0.6712 | 4.232 | 4.767 | 0.4500 | 1.8e-13 | 4.2e-12 |
| $(60, 70, 52, 0.5)$ | 17,061 | -19.0804 | 0.0915 | 0.9479 | 0.6709 | 3.959 | 4.255 | 0.4520 | 3.9e-14 | 5.5e-10 |

Relative to `(60,70,52,1.0)`, all dimensionless operational indicators agree to **0.01%–6.3%** across the larger box `(75,85,64,1.0)` (`A`: $6.34\%$, all others $\le 1.6\%$) and **0.01%–10.7%** on the $2\times$ finer continuum mesh `dc=0.5` (17,061 states; `L_dyn`: $10.71\%$, `da_TPE`: $4.98\%$, `A`: $0.56\%$, `R_seq`: $0.14\%$, `eta_q`: $0.01\%$, `tptCV`: $0.68\%$). *(Note: the smaller box `(45,55,38,1.0)` deviates by $26.8\%$ on `A` and $7.2\%$ on `tptCV`, confirming `(60,70,52)` is needed for convergence; the $\approx 0.88$ shift in raw $\ln k_{AB}$ at $\Delta c=0.5$ reflects discrete cell-area normalization of the single-site reactant $A=\{(0,0)\}$.)*

---

## 6. Explicit-Particle 3D Potts Lattice-Gas Validation

Code: [`solute_lattice.cpp`](file://solute_lattice.cpp), [`run_lattice_suite.py`](file://run_lattice_suite.py), [`analyze_and_plot.py`](file://analyze_and_plot.py). Data: [`lattice_results.json`](file://data/lattice_results.json), [`lattice_analysis.json`](file://data/lattice_analysis.json), `committor_*.csv`.

On a 3D simple cubic lattice ($N=L^3$, PBC), each site holds solvent ($s_i=0$) or solute with orientation $s_i\in\{1,\dots,Q\}$ ($Q=6$), with grand-canonical Hamiltonian ($k_B T=1$):
$$H = -\mu\sum_i n_i - J_{\rm iso}\sum_{\langle i,j\rangle} n_i n_j - J_{\rm cry}\sum_{\langle i,j\rangle} n_i n_j \delta_{s_i,s_j}, \qquad J_{\rm iso}+J_{\rm cry} = 1.80.$$
Because the crystal-phase coupling $J_{\rm iso}+J_{\rm cry}=1.80$ is fixed, direct slab coexistence gives $\mu_{\rm coex,CS} \approx -5.4$ for all models, while bulk disordered-phase tests ($L=16$, orientations randomized) verify:
- **$J_{\rm iso}=0.00$ (`R0`)**: dilute gas ($\rho=0.08$ at $\mu=-4.4$, $0.30$ at $\mu=-3.2$; zero bistability).
- **$J_{\rm iso}=0.55$ (`R1`/`R2`)**: effective disordered coupling $J_{\rm eff} \approx 0.55 + 1.25/6 = 0.758 < J_c^{\rm LG} = 0.8866$ — **strictly supercritical, zero bistability** ($\rho$ varies smoothly $0.16\to 0.25\to 0.56\to 0.78$ across $\mu=-4.35\to -3.90$).
- **$J_{\rm iso}=0.95$ (`R3`)**: $J_{\rm eff} \approx 1.092 > 0.8866$ — **genuine first-order bistability** at $\mu\in[-5.15, -4.95]$ ($\rho_{\rm empty}=0.06$–$0.11$ vs $\rho_{\rm dense}=0.90$–$0.94$).

Order parameters (default $m_{\rm den}=3$ occupied NN, $m_{\rm cry}=4$ aligned NN; $c_B=25$): $n$ = largest 6-connected dense cluster, $c$ = crystal-like sites inside it, $a = n - c$.

### 6.1 Production 4-Regime MFPT, TPE & Core-Controlled Committor ($L=16$, 100 paths, 48 cfgs $\times$ 80 shots each)

| Model (`J_iso`, $\mu$, `p_rot`) | Done | $\rho_{\rm sol}$ | $J_{\rm rate}$ | `tpt` | $\mathrm{CV}_{\rm tpt}$ | $a_{\max}$ | $\Delta a_{\rm TPE}$ | $D_{\rm KL}$ | $\mathcal{L}^{\rm dyn}$ | $\mathcal{R}_{\rm seq}$ | $\partial q/\partial c$ (HC1) | $\partial q/\partial a|_c$ (HC1, $t$) | $\Delta q$ ($c_0\in[7,10]$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `R0` (0.00, -4.45, 0.50) | 84/100 | 0.102 | 1.03e-7 | 59.4 | 0.53 | 26.7 | 0.91 | 0.052 | 1.82 | 0.450 | $+0.0297\pm0.0049$ | $+0.00351\pm0.00152$ ($+2.30$) | $+0.040$ |
| `R1` (0.55, -4.65, 0.80) | 89/100 | 0.126 | 1.13e-7 | 45.8 | 0.54 | 72.3 | **3.45** | **0.134** | **9.76** | 0.447 | $+0.0060\pm0.0029$ | **$+0.00421\pm0.00069$ ($+6.11$)** | **$+0.128$** |
| `R2` (0.55, -4.65, 0.10) | 97/100 | 0.126 | 1.83e-7 | 20.0 | 0.60 | 77.6 | 2.57 | 0.078 | 5.73 | 0.123 | $+0.0107\pm0.0019$ | $+0.00029\pm0.00030$ ($+0.96$) | $+0.015$ |
| `R3` (0.95, -5.08, 0.50) | 98/100 | 0.094 | 1.67e-7 | 51.5 | 0.53 | 319.5 | **40.79** | **0.483** | **67.45** | 0.100 | $-0.0224\pm0.0063$ | **$+0.00624\pm0.00046$ ($+13.68$)** | **$+0.456$** |

*Physical highlights:* (i) In `R1` (no bulk amorphous phase, WHAM $F(0,a)$ rises monotonically from $-1.35$ at $a=7$ to $+9.62$ at $a=55$; Fig. 3b), $\partial q/\partial a|_c$ is **$70\%$ as strong as $\partial q/\partial c$** ($t=+6.11$), jumping $q$ from $0.061\to 0.189$ across $a=16.6\to 39.9$ at matched $c_0\in[7,10]$. *(Note: `R0` exhibits a weaker positive $\partial q/\partial a|_c = +0.00351\pm 0.00152$, $t=+2.30$, from rare adjacent solute molecules feeding the core, and lattice $\mathcal{R}_{\rm seq}$ is a stride-averaged proxy evaluated every `fast_stride=256` single-particle moves at $L=16$, which explains why `R0=0.450` and `R1=0.447` coincide.)* (ii) In `R2` (`p_rot=0.10`), because lowering `p_rot` in the fixed-sweep MC split also increased grand-canonical insertion/deletion attempts by $4.5\times$, the unstable shell evaporates faster than it rotates into crystal, eliminating the committor boost ($\partial q/\partial a|_c = +0.00029\pm0.00030$, $t=+0.96$) and dropping $\mathcal{R}_{\rm seq}$ from $0.447\to 0.123$. (iii) In `R3` (bistable dense liquid; WHAM $F(0,a)$ peaks at $a=68$, $\beta\Delta F_A^* \approx 9.3$, then turns down to $+2.91$ at $a=117$), $a$ dominates $q$ entirely ($t=+13.68$, $\Delta q = +0.456$).

![3D Potts lattice-gas verification](figures/fig3_3d_lattice_gas.png)

### 6.2 Finite-Size Scaling ($L=12,16,20,24$), OP Sensitivity, and Supersaturation Slope

- **Finite-size invariance ($8\times$ volume range, $L=24$ beyond $L=16,20$):**
  - `R0`: $J = 1.12, 0.91, 0.87, 1.33 \times 10^{-7}$; $\Delta a_{\rm TPE} = 0.63, 0.87, 0.65, 0.75$; $D_{\rm KL} = 0.051, 0.065, 0.051, 0.075$; $\mathcal{L}^{\rm dyn} = 1.37, 1.28, 2.07, 0.69$.
  - `R1`: $J = 0.95, 1.27, 1.05, 0.69 \times 10^{-7}$; $\Delta a_{\rm TPE} = \mathbf{3.62, 5.85, 4.79, 4.76}$; $D_{\rm KL} = \mathbf{0.147, 0.157, 0.242, 0.267}$; $\mathcal{L}^{\rm dyn} = \mathbf{6.57, 7.15, 5.24, 6.54}$.
- **OP cutoff sensitivity (`R0` vs `R1`, $L=16$, 40 paths each):** Across all five $(m_{\rm den}, m_{\rm cry})$ definitions, `R1` exceeds `R0` in $\Delta a_{\rm TPE}$, $D_{\rm KL}$, and $\mathcal{L}^{\rm dyn}$:
  - `(2,4)`: $\Delta a = 1.03$ vs $6.43$, $D_{\rm KL} = 0.083$ vs $0.270$, $\mathcal{L}^{\rm dyn} = 3.39$ vs $11.11$.
  - `(3,4)`: $0.72$ vs $5.09$, $0.054$ vs $0.205$, $1.61$ vs $7.98$.
  - `(4,4)`: $0.17$ vs $2.61$, $0.021$ vs $0.137$, $0.56$ vs $4.60$.
  - `(3,3)`: $-0.01$ vs $2.26$, $0.035$ vs $0.155$, $0.68$ vs $5.06$.
  - `(3,5)`: $1.15$ vs $2.79$, $0.088$ vs $0.110$, $1.86$ vs $3.61$.
- **Nucleation-theorem supersaturation slope** (weighted linear fit on well-sampled points $n_{\rm done}\ge 10$): `R0` gives $\partial\ln J/\partial\mu = \mathbf{19.18 \pm 1.06}$ (4 pts, $\mu\in[-4.50,-4.26]$); `R1` gives $\mathbf{24.69 \pm 1.63}$ (3 pts, $\mu\in[-4.65,-4.51]$, and $37.79$ including $\mu=-4.72$, $n_{\rm done}=1/40$), while $\Delta a_{\rm TPE}$ rises $4.47\to 8.12\to 10.17$ and $\mathcal{L}^{\rm dyn}$ rises $10.02\to 15.11\to 25.71$ toward the Widom line ($\mu\approx -4.05$).

---

## 7. Quantitative Application to Published NaCl and Urea-in-Water Data

### 7.1 Aqueous NaCl (`PMC9802385` Tables 1–2, $v_m = 0.024\text{ nm}^3/\text{ion}$, 298.15 K)
- **$m = 15\text{ mol/kg}$** ($\Delta\mu_{AS} = -0.63\text{ kJ/mol ion} < 0$, *unstable bulk amorphous*; note $\sigma_{AS}=-3.2\text{ mJ/m}^2 < 0$ produces a negligible microscopic dimer-scale dip $F(0,1)=-0.059\,k_B T$ with no macroscopic basin, and $F(0,a)\to+\infty$ as $a\to\infty$; $N^*_{CS}=33$, $r^*=0.57\text{ nm}$): $\mathcal{S} = 60.05 - (-3.2) - 50.0 = \mathbf{+13.25\text{ mJ/m}^2} > \mathcal{S}_{\rm crit}(r^*) = \mathbf{+3.54\text{ mJ/m}^2}$. Exact 2D CTMC ($c_{\max}=55, a_{\max}=80, c_B=48, p_{\rm edge}=6.1\times 10^{-6}$) gives $\Delta F^* = 15.35$ (vs bare $20.05$), $\mathcal{E}_{\rm th} = 603$, $\lambda_2/\lambda_1 = 159.9$, $\mathrm{CV}_{t_{\rm TP}} = 0.449$, and classifies **R2** for matched/slow-shell mobility ($\mathcal{A} = 0.604/0.341$, $\eta_q = 0.339/0.503$, $\Delta a_{\rm TPE} = 8.07/11.29$, $\mathcal{L}^{\rm dyn} = 8.46/14.85$), transitioning toward **R1** at fast shell ($D_a/D_{\rm ord}=10$: $\mathcal{A}=0.898, \eta_q=0.084, \Delta a_{\rm TPE}=2.50$). This reconciles why `arXiv:2609.09518` observed broad pathway coexistence without a second barrier at $m=12$–$14\text{ mol/kg}$: no bulk amorphous basin or spectral-gap collapse is required.
- **$m = 18\text{ mol/kg}$** ($\Delta\mu_{AS} = +3.50\text{ kJ/mol ion} > 0$, *supersaturated amorphous*): $\mathrm{CV}_{t_{\rm TP}}$ jumps to **0.988** (exponential intermediate-basin dwell; *caveat*: $\mathcal{S}=-171.6\text{ mJ/m}^2$ from the empirical fit of `PMC9802385` reflects high fitted $\sigma_{AS},\sigma_{CA}$ and finite $a_{\max}=80$ clipping, $p_{\rm edge}=7.2\times 10^{-3}$).

### 7.2 Urea in Water (`PMC4291617` Table 1; standard textbook crystal density $1.32\text{ g/cm}^3 \Rightarrow v_0 = 7.555\times 10^{-29}\text{ m}^3$)
Our CNT formula reproduces Table 1 of Salvalaglio et al. (2015) directly from their fitted $x_0, x^*, \sigma'$ (the small difference reflects Eq. 7 finite-box depletion):
- **$S_2$ (300 K, $x_0=0.086, x^*=0.056, S=1.536, \sigma'=14.3\text{ kJ/mol}$):** $\gamma_{\rm eff} = 27.47\text{ mJ/m}^2$, $N^*_{\rm CNT} = 707.1$ (Table 1: $653$), $\beta\Delta F^* = 151.7$. Reweighted to $S=2.5$ (Fig. 6 of `PMC4291617`): $N^* = 72.6$, $\beta\Delta F^* = 33.2$, $r^* = 1.09\text{ nm}$.
- **$S_3$ (273 K, $x_0=0.086, x^*=0.041, S=2.098, \sigma'=20.43\text{ kJ/mol}$):** $\gamma_{\rm eff} = 39.25\text{ mJ/m}^2$, $N^*_{\rm CNT} = 531.5$ (Table 1: $552$), $\beta\Delta F^* = 196.9$. At $S=2.5$: $N^* = 280.8$, $\beta\Delta F^* = 128.7$, $r^* = 1.72\text{ nm}$.

**Quantitative falsifiable prediction for urea in water at 300 K, $S = 2.5$:**
Assuming representative $\xi = 0.35\text{ nm}$ and $\sigma_{AS} = 0.25\,\gamma_{\rm eff}$, Theorem 1 requires a large spreading parameter $\mathcal{S}/\gamma_{\rm eff} > \mathcal{S}_{\rm crit}/\gamma_{\rm eff} = \mathbf{0.798}$ ($S_A=3.0$), $\mathbf{1.356}$ ($S_A=4.0$), or $\mathbf{2.142}$ ($S_A=6.0$) to sustain a *thermodynamic* wetting shell ($\Delta h^* > 0$); thus for $\mathcal{S}/\gamma_{\rm eff} \le 0.55$ at $\xi = 0.35\text{ nm}$, no equilibrium wetting shell survives ($\Delta h^* = 0$). **Therefore, the reported hydrated disordered urea clusters in Fig. 6 of `PMC4291617` can represent genuine unstable-precursor two-step nucleation (R1 or R2) ONLY IF at least one of the following holds:** (a) $\xi \ll 0.35\text{ nm}$ (e.g., $\xi \sim 0.08$–$0.12\text{ nm}$ as in NaCl) or $\sigma_{AS} \le 0$ so $\mathcal{S} > \mathcal{S}_{\rm crit}$, which would yield a measurable steepening of $\partial\ln J/\partial\ln S$ and a supersaturation-dependent shift of the form II $\to$ form I crossover ($N_c \simeq 50$ in `PMC4291617` Fig. 8); or (b) kinetic catalysis / slow shell dynamics produces $\partial q/\partial a|_c > 0$, $\Delta a_{\rm TPE} > 0$, and $\mathcal{L}^{\rm dyn}_{a,c} > 0$ in orthogonal $(n_o, n - n_o)$ coordinates during committor shooting on atomistic urea/water trajectories.

---

## 8. Weakest Steps and Honest Limitations

1. **No all-atom urea/water trajectories:** Full GAFF/TIP3P rare-event sampling and committor shooting for urea (300 urea + 3173 water molecules) exceeds our 2-core CPU budget, so urea is analyzed via Theorem 1 bounds on `PMC4291617` Table 1 rather than directly classified among R0/R1/R2.
2. **MC clock coupling in `R2` (`p_rot = 0.10`):** In `solute_lattice.cpp`, decreasing `p_rot` from `0.80` to `0.10` simultaneously increased grand-canonical insertion/deletion attempts per sweep $4.5\times$ (`0.20` to `0.90`). Thus `R1` vs `R2` demonstrates fast evaporation relative to rotation rather than holding $D_a$ strictly constant (unlike the exact 2D CTMC comparison `R1` vs `R2a`, which holds the entire FES fixed and varies $D_a/D_{\rm ord}$ cleanly).
3. **WHAM edge noise and finite-cutoff artifacts:** In `R1` WHAM $F(0,a)$, a single low-count spike at $a=53$ reaches $11.39$ before returning to $9.62$ at $a=55$ (monotonically rising overall, no interior basin). In the polymorph bare-CNT baseline, $c_{\max}=180$ caps $c^*$ for $S\le 1.60$ (so only $S\ge 1.75$ is strictly interior). In `NaCl m=18`, `a_max=80` clips the growing amorphous phase ($p_{\rm edge}=7.2\times 10^{-3}$).
4. **Capillarity approximation in Theorem 1:** Real clusters (including patchy string-like NaCl layers in `arXiv:2609.09518` and hydrated urea clusters in `PMC4291617`) are non-spherical and partially wetting; the core–shell model provides sharp qualitative/scaling bounds and an exact null model, while the kinetic indicators ($\eta_q, \mathcal{G}_q, \Delta a_{\rm TPE}, D_{\rm KL}, \mathcal{L}^{\rm dyn}_{a,c}, \mathcal{A}$) are model-free.
5. **Lattice-gas simplifications:** The 3D Potts lattice-gas omits explicit solvent, hydrogen-bond directionality, and translational diffusion (using grand-canonical insertion/deletion at constant $\mu$).

---

## 9. Files and Reproduction Commands

- `submission/PC-002223/verify_theorems_and_master_eq.py` — exact theorems, 2D CTMC TPT/Doob/spectral solver, convergence checks, NaCl/urea mappings, polymorph test (~16 s).
- `submission/PC-002223/solute_lattice.cpp` — explicit-particle 3D Potts lattice-gas C++ simulator (`-O3 -fopenmp`).
- `submission/PC-002223/run_lattice_suite.py` — production MFPT/TPE, committor shooting, 2D US+WHAM, FSS ($L=12$–$24$), OP sensitivity, and supersaturation sweep (~7.4 min on 2 cores).
- `submission/PC-002223/analyze_and_plot.py` — $c_0$-controlled committor regression (HC1 SE), WHAM inspection, weighted $\partial\ln J/\partial\mu$, and figures (~2 s).
- `submission/PC-002223/data/` — `master_eq_results.json`, `master_eq_fields.npz`, `lattice_results.json`, `lattice_analysis.json`, `committor_*.csv`.
- `submission/PC-002223/figures/` — `fig1_master_eq_regimes.png`, `fig2_observables_and_polymorph.png`, `fig3_3d_lattice_gas.png`.

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TMPDIR=.tmp/nucl-2step \
  python3 submission/PC-002223/verify_theorems_and_master_eq.py
OMP_NUM_THREADS=2 TMPDIR=.tmp/nucl-2step \
  python3 submission/PC-002223/run_lattice_suite.py
python3 submission/PC-002223/analyze_and_plot.py
```
