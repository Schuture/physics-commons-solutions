# PC-006229: Non-Planar Analogue of the Infrared-Finite Six-Particle Helicity Ratio Function in $\mathcal{N}=4$ Super-Yang–Mills Theory

## 1. Executive Summary / Exact Claim

We construct and analyze a basis-invariant non-planar analogue of the six-particle helicity ratio function through two loops in massless four-dimensional $\mathcal{N}=4$ supersymmetric Yang–Mills (sYM) theory with gauge group $SU(N_c)$ (both for symbolic $N_c \ge 6$ and for finite $N_c = 2, 3, 4, 5$, including physical $N_c = 3$). Because no canonical finite color-matrix subtraction $\mathbf{F}$ analogous to planar dual-conformal normalization is established and the integrated full-color two-loop symbols (arXiv:2612.28027, Zenodo `10.5281/zenodo.25270200`) are behind an HTTP 403 anti-bot challenge, our result is honestly classified as **`partial`** and consists of:

1. **Obstructions to naive definitions (Theorems 1–3):**
   - **(a) No scalar ratio:** No single scalar function $R_6(p_i, \eta_i; N_c)$ reproduces all 60 inequivalent leading-color planar ratios $R_6(\sigma)$ ($\sigma \in S_6/D_6$). At our rational 4D phase-space point `seed=1`, all 60 values of $R_6^{(0)}(\sigma)$ and all 60 values of $R_6^{(1)}(\sigma)$ are pairwise distinct.
   - **(b) Failure of unstripped contractions:** Any direct ratio $\mathcal{R}_{\mathrm{unstr}}[v] = v(\mathcal{A}_6^{\mathrm{NMHV}})/v(\mathcal{A}_6^{\mathrm{MHV}})$ without first stripping the color-matrix IR operator $\mathbf{Z}_6^{-1}$ cancels the scalar $1/\epsilon^2$ pole at one loop, but fails to cancel the $1/\epsilon$ pole whenever $v \circ \mathbf{D}(\mu)$ does not act as a scalar on $\mathrm{span}(\mathcal{A}_6^{(0),\mathrm{MHV}}, \mathcal{A}_6^{(0),\mathrm{NMHV}})$, where $\mathbf{D}(\mu) = \sum_{1\le i<j\le 6} \mathbf{T}_i\cdot\mathbf{T}_j \log\!\left(\frac{\mu^2}{-s_{ij}-i0}\right)$ is non-scalar, complex, and non-Hermitian with respect to the $SU(N_c)$ trace metric $G$ in physical kinematics (non-Hermiticity $\|G\mathbf{D} - \mathbf{D}^\dagger G\|/\|G\mathbf{D}\| = 1.398$ at `seed=1`, $N_c=7$).
     - At **1 loop**, pure single-trace coordinate duals $v = t_\sigma^*$ accidentally escape the $1/\epsilon$ pole only because the single-trace-to-single-trace block of every $\mathbf{T}_{ij}$ is strictly diagonal and $\mathcal{A}_6^{(0)}$ has no double traces. In contrast, any shifted dual $t_\sigma^* + \alpha t_{\mathrm{DT}}^*$, the canonical $SU(N_c)$ metric dual $G(t_\sigma, \cdot)$, and the $SU(N_c)$ metric scalar ratio $\langle \mathcal{A}_6^{\mathrm{MHV}}, \mathcal{A}_6^{\mathrm{NMHV}}\rangle_G / \langle \mathcal{A}_6^{\mathrm{MHV}}, \mathcal{A}_6^{\mathrm{MHV}}\rangle_G$ all exhibit explicit non-vanishing $1/\epsilon$ poles already at 1 loop (in both Minkowski and Euclidean-like real-$\mathbf{D}$ kinematics). Pure double-trace coordinate duals $t_{\mathrm{DT}}^*$ have vanishing tree denominator $t_{\mathrm{DT}}^*(\mathcal{A}_6^{(0),\mathrm{MHV}}) = 0$.
     - At **2 loops**, **even** a pure single-trace coordinate dual $v = t_\sigma^*$ fails IR finiteness at $\mathcal{O}(1/N_c^2)$ with explicit non-vanishing $1/\epsilon^2$ (from $\mathbf{D}^2$: $S\to D\to S$) and $1/\epsilon$ (from $\mathbf{D} A_{6,\mathrm{DT}}^{(1)}$: $D\to S$) poles, independent of the unknown finite part $H_6^{(2)}$.
   - **(c) Non-scalar scheme dependence and $\mu$-dependence:** Under a finite color-matrix redefinition $\mathbf{Z}_6 \mapsto \mathbf{Z}_6 \mathbf{F}(\{s_{ij}\},\mu)$, scalar $\mathbf{F} = f\mathbf{1}$ cancels identically in $\mathcal{R}_6[v]$ for all $v$, whereas non-scalar $\mathbf{F}$ (Hermitian or non-Hermitian) preserves IR finiteness and the leading-color planar limits (when diagonal on $S$ at leading $N_c$) but shifts the subleading-color part of $\mathcal{R}_6[v]$. In particular, the minimal-subtraction (MS) hard function $H_6^{\mathrm{MS}}(\mu)$ of arXiv:2612.28027 obeys $\partial_{\ln\mu^2} H_6^{\mathrm{MS}} = \frac{1}{2}\bm{\Gamma}(\mu) H_6^{\mathrm{MS}}$ and therefore yields a **$\mu$-dependent** ratio at subleading color. Moreover, at two loops, replacing the ordered product $\mathbf{Z}_6^{\mathrm{MS}}\mathbf{U}_6$ by the naive single exponential $\exp(a\mathbf{I}_6^{(1)}(\epsilon) + a^2 f^{(2)}(\epsilon)\mathbf{I}_6^{(1)}(2\epsilon))$ leaves an uncanceled $1/\epsilon$ pole equal to $\frac{a^2}{N_c^2\epsilon}[\mathbf{D},\mathbf{Q}] \neq 0$.

2. **Explicit basis-invariant, IR-finite, subleading-color-retaining ratio construction through 2 loops (Theorem 4):**
   Let $\mathcal{V}_6$ be the abstract charge-conjugation-even $SU(N_c)$ 6-gluon color vector space ($\dim \mathcal{V}_6 = 140$ for $N_c \ge 6$, reduced by Cayley–Hamilton identities to $\dim \mathcal{V}_6(N_c) = 15, 75, 130, 139$ for $N_c = 2,3,4,5$). Define the dipole-stripped hard superamplitude vectors
   $$H_6^{(k)} := \lim_{\epsilon\to 0}\left(\mathbf{Z}_6^{-1}\mathcal{A}_6^{(k)}\right) \in \mathcal{V}_6, \qquad k \in \{\mathrm{MHV},\,\mathrm{NMHV}\},$$
   using either the MS dipole operator $\mathbf{Z}_6^{\mathrm{MS}}$ (matching arXiv:2612.28027 Eq. (2) verbatim) or the **$\mu$-independent** RG-evolved dipole operator $\widetilde{\mathbf{Z}}_6 = \mathbf{Z}_6^{\mathrm{MS}}\mathbf{E}_6(\mu,\mu_0)$ (with $\mathbf{E}_6(\mu,\mu_0) = \exp\!\left[\frac{1}{2}\int_{\mu_0^2}^{\mu^2}\frac{d\mu'^2}{\mu'^2}\bm{\Gamma}(\mu')\right]$ and $S_6$-invariant kinematic scale $\mu_0^2 = (\prod_{i<j}|s_{ij}|)^{1/15}$; optionally right-multiplied by the $\mu$-independent Catani/BDS-like finite shift $\mathbf{F}_0(\mu_0)$).

   Then the **canonical projective ratio functional**
   $$\mathcal{R}_6 : \mathbb{P}(\mathcal{V}_6^*) \dashrightarrow \Lambda^4(\eta), \qquad \mathcal{R}_6[v] := \frac{v\!\left(H_6^{\mathrm{NMHV}}\right)}{v\!\left(H_6^{\mathrm{MHV}}\right)}$$
   (defined for all $v \in \mathcal{V}_6^*$ with $v(H_6^{(0),\mathrm{MHV}}) \neq 0$ in the perturbative expansion $\mathcal{R}_6[v] = \sum_{L=0}^2 a^L \mathcal{R}_6^{(L)}[v] + \mathcal{O}(a^3)$, and canonically realized as the rank-1 endomorphism representative $\mathbf{R}_6[v] = \frac{H_6^{\mathrm{NMHV}}\otimes v}{v(H_6^{\mathrm{MHV}})} \in \mathrm{End}(\mathcal{V}_6)$ satisfying $\mathbf{R}_6[v] H_6^{\mathrm{MHV}} = H_6^{\mathrm{NMHV}}$ and $\operatorname{Tr}(\mathbf{R}_6[v]) = \mathcal{R}_6[v]$) satisfies **all five** requirements of PC-006229:
   1. **Basis invariance:** Strictly $GL(\mathcal{V}_6)$-invariant (hence invariant under arbitrary changes of color basis: trace, DDM, or Clebsch–Gordan multiplet bases).
   2. **IR finiteness through 2 loops:** All $1/\epsilon^4, 1/\epsilon^3, 1/\epsilon^2, 1/\epsilon$ soft and collinear poles cancel identically as operators on $\mathcal{V}_6$ (exact dipole universality $\bm{\Delta}^{(1)} = \bm{\Delta}^{(2)} = 0$ in $\mathcal{N}=4$ sYM). In the $\widetilde{\mathbf{Z}}_6$ scheme, $\partial_{\ln\mu^2}\widetilde{H}_6 = 0$ and hence $\partial_{\ln\mu^2}\mathcal{R}_6^{\mathrm{dip}}[v] = 0$ identically at full color through 2 loops.
   3. **Complete subleading-color retention (Reconstruction Theorem):** As a rational map on $\mathbb{P}(\mathcal{V}_6^*)$, $\mathcal{R}_6$ requires no choice of basis or dual vector $v$, and uniquely determines the ordered pair $(H_6^{\mathrm{MHV}}, H_6^{\mathrm{NMHV}})$ modulo a single common scalar rescaling $\mathbb{C}^*$, losing zero subleading-color information.
   4. **Planar limit recovery:** Evaluating at each leading single-trace coordinate dual $v = t_\sigma^*$ ($\sigma \in S_6/D_6$) reproduces the ordinary planar ratio $R_6(\sigma)$ exactly for all 60 inequivalent dihedral orderings (at $N_c \ge 6$ and $L=0,1$; with $\mathcal{O}(1/N_c^2)$ SLST corrections entering at $L=2$). Evaluating at the canonical $SU(N_c)$ trace-metric dual $v = G(t_\sigma, \cdot)$ descends cleanly to **physical finite $N_c$** (including $N_c = 3$, where $t_\sigma^*$ fails to annihilate $\ker G(3)$), retains $\mathcal{O}(1/N_c^2)$ subleading color at every loop order, and converges to $R_6(\sigma)$ as $N_c\to\infty$.
   5. **Explicit pole cancellation:** Verified both analytically and programmatically at 1 loop (exact 140-component color-dressed 6-gluon MHV and NMHV amplitudes to $\lesssim 4.2\times 10^{-50}$ relative error at 2 rational kinematic points, 2 scales $\mu^2=1,7$, and $N_c = 3, 7$) and at 2 loops at the full $140\times 140$ operator level (poles $\epsilon^{-4}\dots\epsilon^{-1}$ to $\le 7.3\times 10^{-48}$, and $\epsilon^0$ inverse check to $\le 1.2\times 10^{-47}$).

**Honest scope note:** We do **not** evaluate the integrated 2-loop full-color 6-gluon hard functions $H_6^{(2,\mathrm{MHV})}, H_6^{(2,\mathrm{NMHV})}$ (whose symbol-level data in arXiv:2612.28027 is deposited on Zenodo `10.5281/zenodo.25270200`, which returned an HTTP 403 anti-bot challenge and was not bypassed). Our 2-loop verification is exact at the operator/matrix level on $\mathcal{V}_6$ using the universal dipole operator (exact in $\mathcal{N}=4$ sYM through 2 loops), combined with exact 2-loop pole non-cancellation proofs for unstripped ratios computed from exact 1-loop data. Moreover, arXiv:2612.28027 *conjectures* (does not prove) that MS dipole subtraction cancels evanescent dim-reg contributions from 4D cuts, and $\mathcal{R}_6[v]$ is a **scheme-dependent projective functional** on $\mathbb{P}(\mathcal{V}_6^*)$ rather than a unique canonical scalar or color-valued function (no canonical finite color-matrix $\mathbf{F}$ at subleading color is identified). Beyond 2 loops, the quadrupole anomalous dimension $\bm{\Delta}^{(3)}$ enters $\mathbf{Z}_6$, while the projective functional $\mathcal{R}_6[v]$ remains valid at all loops once the exact $\mathbf{Z}_6$ is supplied. Also note that in dimensional regularization, evaluating $H_6^{(2)}$ via arXiv:2612.28027 Eq. (2) requires the $\mathcal{O}(\epsilon)$ and $\mathcal{O}(\epsilon^2)$ parts of $\mathcal{A}_6^{(1)}$ (recall arXiv:2112.06934 §IV.1's warning that 4D prescriptive coefficients miss $\mathcal{O}(\epsilon)$ pieces in dim reg).

---

## 2. Exact $SU(N_c)$ Six-Gluon Color Space $\mathcal{V}_6$ and Dipole Algebra

### 2.1 Conventions and Basis

Following arXiv:2612.28027 (footnote 1) and arXiv:1812.08941:
- Perturbative expansion: $\mathcal{A}_6 = \sum_{L\ge 0} a^L \mathcal{A}_6^{(L)}$ with $a = \frac{e^{-\gamma_E\epsilon} g^2 N_c}{(4\pi)^{2-\epsilon}}$ in $D = 4 - 2\epsilon$.
- Fundamental $SU(N_c)$ generators satisfy $\operatorname{tr}(T^a T^b) = \delta^{ab}$, $\operatorname{tr}(T^a) = 0$, $\operatorname{tr}(\mathbf{1}) = N_c$, and $[T^a, T^b] = i\sqrt{2} f^{abc} T^c$, so $\sum_{a,d} f^{abd} f^{acd} = N_c \delta^{bc}$.
- Adjoint color-charge operators $(\mathbf{T}_i^a)_{bc} = -i f^{abc}$ satisfy $\mathbf{T}_i^2 = N_c\mathbf{1}$ and $\sum_{i=1}^6 \mathbf{T}_i = 0$. On a generator inside a trace, $\mathbf{T}_i^a(T^{a_i}) = -\frac{1}{\sqrt{2}}[T^a, T^{a_i}]$, so $\mathbf{T}_{ij} := \mathbf{T}_i\cdot\mathbf{T}_j$ inserts $+\frac{1}{2}[T^a, \cdot]_i [T^a, \cdot]_j$ summed over $a$, evaluated with the $SU(N_c)$ Fierz identities
  $$\operatorname{tr}(T^a X)\operatorname{tr}(T^a Y) = \operatorname{tr}(XY) - \frac{1}{N_c}\operatorname{tr}(X)\operatorname{tr}(Y), \qquad \operatorname{tr}(T^a X T^a Y) = \operatorname{tr}(X)\operatorname{tr}(Y) - \frac{1}{N_c}\operatorname{tr}(XY).$$

Because all external states are adjoint (in $\mathcal{N}=4$ sYM), charge conjugation $T^a \mapsto -(T^a)^T$ acts as $(-1)^6 = +1$ on 6-point amplitudes and commutes with every $\mathbf{T}_{ij}$ (picking up $(-1)^2=+1$). Thus all 6-gluon amplitudes at all loop orders lie in the **reversal-even** trace space $\mathcal{V}_6$ spanned by $e_t := \frac{1}{2}(t + \mathrm{rev}(t))$ for the 140 inequivalent trace structures (matching Edison–Naculich, arXiv:1207.5511 Eq. (6.22)):
- $S$ (60): $\operatorname{tr}[i_1\cdots i_6]$,
- $D_{24}$ (45): $\operatorname{tr}[i_1 i_2]\operatorname{tr}[j_1\cdots j_4]$,
- $D_{33}$ (20): $\operatorname{tr}[i_1 i_2 i_3]\operatorname{tr}[j_1 j_2 j_3]$,
- $T_{222}$ (15): $\operatorname{tr}[i_1 i_2]\operatorname{tr}[i_3 i_4]\operatorname{tr}[i_5 i_6]$ (all self-reversing, so $e_t = t$).

In `submission/PC-006229/color_space.py`, all 15 exact $140\times 140$ matrices $\mathbf{T}_{ij}(N_c)$ are constructed with exact rational/polynomial arithmetic in symbolic $N_c$. We verify:
- **Color conservation:** $\sum_{j\neq i} \mathbf{T}_{ij} = -N_c \mathbf{I}_{140}$ for all $i=1,\dots,6$, and $\sum_{1\le i<j\le 6}\mathbf{T}_{ij} = -3 N_c \mathbf{I}_{140}$ (exact symbolic $N_c$).
- **Commutation:** $[\mathbf{T}_{ij}, \mathbf{T}_{kl}] = 0$ for all 45 disjoint pairs; $[\mathbf{T}_{ij}, \mathbf{T}_{ik}] = -[\mathbf{T}_{ij}, \mathbf{T}_{jk}] = [\mathbf{T}_{ik}, \mathbf{T}_{jk}] \neq 0$ for all 20 triples (exact symbolic $N_c$).
- **Exact block structure (matching arXiv:1207.5511 Eq. (6.22)):** All $1/N_c$ terms cancel identically, giving
  $$\mathbf{T}_{ij} = \begin{pmatrix} N_c a & b & c & 0 \\ d & N_c e & 0 & f \\ g & 0 & N_c h & 0 \\ 0 & i & 0 & N_c j \end{pmatrix}$$
  with $a,b,c,d,e,f,g,h,i,j$ pure rational matrices of degree $0$ in $N_c$. Crucially, the single-trace block $a$ ($S\to S$) is **strictly diagonal**:
  $$\mathbf{T}_{12}\, e_{(123456)} = -\frac{N_c}{2} e_{(123456)} - \frac{1}{2} e_{(12)(3456)},$$
  $$\mathbf{T}_{13}\, e_{(123456)} = \frac{1}{2} e_{(12)(3456)} + \frac{1}{2} e_{(1456)(23)} - \frac{1}{2} e_{(123)(456)},$$
  $$\mathbf{T}_{14}\, e_{(123456)} = -\frac{1}{2} e_{(1234)(56)} - \frac{1}{2} e_{(1456)(23)} + \frac{1}{2} e_{(123)(456)} + \frac{1}{2} e_{(156)(234)}.$$
  Thus $\mathbf{T}_{ij}|_{S\to S}$ equals $-\frac{N_c}{2}$ if $(i,j)$ are adjacent in the cyclic ordering $\sigma$ and $0$ otherwise — zero mixing between distinct single traces $\sigma \neq \sigma'$.

### 2.2 One-Loop, Two-Loop, and Finite-$N_c$ Subspaces

- **1-loop DDM ring basis:** $C_{\mathrm{ring}}(\sigma) = \frac{1}{2}\sum_b \operatorname{tr}(T^b [T^{a_{\sigma_1}}, [\cdots [T^{a_{\sigma_6}}, T^b]\cdots]]) = N_c e_\sigma + \text{double traces}$ ($\sigma \in S_6/D_6$) has exact rank 60, zero triple traces, $S\propto N_c^1$, $D_{24}, D_{33}\propto N_c^0$, and reproduces the exact BDDK relations (e.g. $e_{(12)(3456)}$ receives 20 terms with coefficient $+1$; $e_{(123)(456)}$ receives 30 terms with coefficient $-1$).
- **2-loop color space:** Applying all 15 rung operators $\mathbf{T}_{ij}$ to the 60 DDM rings and separating ST ($N_c^2$) from SLST ($N_c^0$) in the 200-dim coefficient space $(S_{\mathrm{ST}}, S_{\mathrm{SLST}}, D_{24}, D_{33}, T_{222})$ of arXiv:2612.28027 Eq. (1) yields exact rank **120** (singular-value gap $1.118$ vs $1.256\times 10^{-14}$), matching arXiv:1207.5511 and arXiv:2612.28027 §II.2. At fixed generic $N_c = 7$ inside $\mathcal{V}_6$ (dim 140), the image has rank **110**.
- **Exact $SU(N_c)$ trace Gram matrix $G(N_c)$ and Cayley–Hamilton reduction:** Computing $G_{ab}(N_c) = \langle e_a, e_b\rangle_{SU(N_c)}$ (summed over all $a_1,\dots,a_6$) exactly in $N_c$ (135 distinct $S_6$-orbit entries), we verify $G = G^T$, exact positive-semidefiniteness for all $N_c = 2,\dots,7$, and exact self-adjointness $G\mathbf{T}_{ij} = \mathbf{T}_{ij}^T G$ for all 15 $\mathbf{T}_{ij}$ (checked in exact $\mathbb{Q}$ at $N_c=2,3,7$, and for $\mathbf{T}_{12}, \mathbf{T}_{13}, \mathbf{T}_{14}$ at all $N_c=2,\dots,15$, which exceeds the numerator degree $\le 12$ and therefore establishes exact polynomial equality for all symbolic $N_c$). The physical ranks are:

| $N_c$ | $\operatorname{rank} G(N_c)$ (C-even) | Total $\dim\mathrm{Inv}_{SU(N_c)}(\mathrm{adj}^{\otimes 6})$ (Weyl check) | 1-loop DDM rank in $\mathcal{V}_6(N_c)$ | $\mathrm{span}(\mathbf{T}_{ij}R_1)$ rank in $\mathcal{V}_6(N_c)$ |
|---:|---:|---:|---:|---:|
| 2 | 15 | 15 | 15 | — |
| 3 | **75** | 145 | 60 | **75** |
| 4 | 130 | 245 | 60 | — |
| 5 | 139 | 264 | 60 | — |
| 6 | 140 | 265 | 60 | — |
| 7 | 140 | 265 | 60 | 110 |

All 15 $\mathbf{T}_{ij}$ preserve $\ker G(3)$ ($\dim = 65$), so the dipole operator $\mathbf{Z}_6$ descends cleanly to the physical 75-dimensional $SU(3)$ color space $\mathcal{V}_6(3) = \mathbb{C}^{140}/\ker G(3)$.

---

## 3. Exact Dipole Infrared Operator Through Two Loops

From Becher–Neubert (arXiv:0903.1126 Eqs. (10)–(12), (A2)) and Henn–Mistlberger (arXiv:1608.00850 Eqs. (6)–(11)), in conformal $\mathcal{N}=4$ sYM ($\beta = 0$), the soft anomalous dimension is dipole-exact through two loops ($\bm{\Delta}^{(1)} = \bm{\Delta}^{(2)} = 0$):
$$\bm{\Gamma}(\mu) = \frac{\gamma_{\mathrm{cusp}}}{2}\sum_{i\neq j}\mathbf{T}_{ij}\log\!\left(\frac{\mu^2}{-s_{ij}-i0}\right) + 6\gamma_g\mathbf{1} = \gamma_{\mathrm{cusp}}\mathbf{D}(\mu) + 6\gamma_g\mathbf{1},$$
with (in units of $a = \frac{e^{-\gamma_E\epsilon}g^2 N_c}{(4\pi)^{2-\epsilon}}$, noting $\alpha_{\mathrm{HM}} = 4a/N_c$ and $\frac{\alpha_s}{4\pi} = a/N_c$):
$$\gamma_{\mathrm{cusp}} = \frac{4}{N_c} a - \frac{8\zeta_2}{N_c} a^2 + \mathcal{O}(a^3), \qquad \gamma_g = 2\zeta_3 a^2 + \mathcal{O}(a^3).$$
Since $\mathbf{D}(\mu') = \mathbf{D}(\mu) - 3 N_c \ln(\mu'^2/\mu^2)\mathbf{1}$ (by $\sum_{i<j}\mathbf{T}_{ij} = -3N_c\mathbf{1}$), $[\bm{\Gamma}(\mu'), \bm{\Gamma}(\mu'')] = 0$ identically through 2 loops, so path ordering is trivial and the **minimal-subtraction (MS) IR operator** is the ordinary exponential:
$$\mathbf{Z}_6^{\mathrm{MS}}(\epsilon,\{s_{ij}\},\mu) = \exp\!\left[a\left(-\frac{6}{\epsilon^2}\mathbf{1} + \frac{2}{N_c\epsilon}\mathbf{D}(\mu)\right) + a^2\left(\left(\frac{3\zeta_2}{\epsilon^2}+\frac{3\zeta_3}{\epsilon}\right)\mathbf{1} - \frac{2\zeta_2}{N_c\epsilon}\mathbf{D}(\mu)\right) + \mathcal{O}(a^3)\right].$$
Its inverse $(\mathbf{Z}_6^{\mathrm{MS}})^{-1} = \exp(-a\mathbf{Z}_1 - a^2\mathbf{Z}_{2,\log})$ has **no** $\mathcal{O}(\epsilon^0)$ term at either $a^1$ or $a^2$, because $\mathbf{Z}_1^2 = \frac{36}{\epsilon^4}\mathbf{1} - \frac{24}{N_c\epsilon^3}\mathbf{D} + \frac{4}{N_c^2\epsilon^2}\mathbf{D}^2$ is strictly singular. Therefore, writing $\mathcal{A}_6^{(L)} = \sum_m \epsilon^m A_{6,m}^{(L)}$, the finite two-loop MS hard function is
$$H_6^{(2),\mathrm{MS}}(\mu) = \lim_{\epsilon\to 0}\bigl((\mathbf{Z}_6^{\mathrm{MS}})^{-1}\mathcal{A}_6\bigr)^{(2)} = A_{6,0}^{(2)} + 6 A_{6,2}^{(1)} + \frac{2}{N_c}\sum_{1\le i<j\le 6}\mathbf{T}_{ij}\log\!\left(\frac{-s_{ij}-i0}{\mu^2}\right)A_{6,1}^{(1)},$$
reproducing **arXiv:2612.28027 Eq. (2) verbatim** (exact sign, factor of 2, and $6A_{6,2}^{(1)}$).

### Removing the Subleading-Color $\mu$-Dependence

Since the bare amplitude is $\mu$-independent, $a(\mu)^L \mathcal{A}_6^{(L)}(\mu) = a_0^L \mu^{-2L\epsilon}\mathcal{A}_6^{(L)}(\mu)$ implies $\partial_{\ln\mu^2}\mathcal{A}_6^{(L)} = +L\epsilon\mathcal{A}_6^{(L)}$. Consequently, $H_6^{\mathrm{MS}}(\mu)$ obeys the SCET RG equation
$$\frac{\partial H_6^{\mathrm{MS}}(\mu)}{\partial\ln\mu^2} = \frac{1}{2}\bm{\Gamma}(\mu)\, H_6^{\mathrm{MS}}(\mu) = \left[a\cdot\frac{2}{N_c}\mathbf{D}(\mu) + a^2\left(-\frac{4\zeta_2}{N_c}\mathbf{D}(\mu) + 6\zeta_3\mathbf{1}\right) + \mathcal{O}(a^3)\right] H_6^{\mathrm{MS}}(\mu).$$
At leading color on a single trace $\sigma$, $\frac{1}{N_c}\mathbf{D}(\mu)\to -\frac{1}{2}\sum_{k=1}^6 \log\frac{\mu^2}{-s_{\sigma_k\sigma_{k+1}}-i0}$ is scalar and cancels in $R_6(\sigma)$. At **finite $N_c$**, $\mathbf{D}(\mu)$ is non-scalar, so $\mathcal{R}_6^{\mathrm{MS}}[v]$ acquires genuine $\mu$-dependence at subleading color.

To obtain a **strictly $\mu$-independent** finite hard vector $\widetilde{H}_6$, choose an $S_6$-invariant kinematic scale $\mu_0^2(\{s_{ij}\}) := \left(\prod_{1\le i<j\le 6}|s_{ij}|\right)^{1/15}$ and define the finite RG-evolution matrix ($T := \ln(\mu^2/\mu_0^2)$):
$$\mathbf{E}_6(\mu,\mu_0) := \exp\!\left[\frac{1}{2}\int_{\mu_0^2}^{\mu^2}\frac{d\mu'^2}{\mu'^2}\bm{\Gamma}(\mu')\right] = \exp\!\left[a\left(\frac{2T}{N_c}\mathbf{D}(\mu_0) - 3T^2\mathbf{1}\right) + a^2\left(-\frac{4\zeta_2 T}{N_c}\mathbf{D}(\mu_0) + (6\zeta_2 T^2 + 6\zeta_3 T)\mathbf{1}\right) + \mathcal{O}(a^3)\right].$$
Then $\widetilde{\mathbf{Z}}_6 := \mathbf{Z}_6^{\mathrm{MS}}\,\mathbf{E}_6(\mu,\mu_0)$ satisfies $\partial_{\ln\mu^2}\mathbf{E}_6 = \frac{1}{2}\bm{\Gamma}(\mu)\mathbf{E}_6$ exactly through 2 loops, so $\widetilde{H}_6 := \lim_{\epsilon\to 0}\widetilde{\mathbf{Z}}_6^{-1}\mathcal{A}_6 = \mathbf{E}_6(\mu,\mu_0)^{-1} H_6^{\mathrm{MS}}(\mu) = H_6^{\mathrm{MS}}(\mu_0)$ is **both** IR-finite (all $1/\epsilon^4,\dots,1/\epsilon$ poles cancel) **and** strictly $\mu$-independent at full color.

One may further right-multiply by any $\mu$-independent finite matrix $\mathbf{F}_0(\mu_0)$ (such as the Catani/BDS-like factor $\mathbf{F}_0(\mu_0) = \exp\!\left[\frac{a}{N_c}\mathbf{Q}(\mu_0) + a^2\left(-\frac{2\zeta_2}{N_c}\mathbf{Q}(\mu_0) - \frac{2\zeta_3}{N_c}\mathbf{D}(\mu_0)\right)\right]$, where $\mathbf{Q}(\mu) := \sum_{i<j}\mathbf{T}_{ij}\log^2\frac{\mu^2}{-s_{ij}-i0}$). Notice at **1 loop**, $\mathbf{Q}(\mu) = \mathbf{Q}(\mu_0) + 2T\mathbf{D}(\mu_0) - 3N_c T^2\mathbf{1}$, so $\widetilde{H}_6^{(1),\mathrm{dip}} = H_6^{(1),\mathrm{MS}}(\mu) - \frac{1}{N_c}\mathbf{Q}(\mu)\mathcal{A}_6^{(0)}$ is independent of both $\mu$ and $\mu_0$! At **2 loops**, however, $[\mathbf{D}(\mu), \mathbf{Q}(\mu)] = [\mathbf{D}(\mu_0), \mathbf{Q}(\mu_0)] \neq 0$ (and is independent of $\mu$!), which produces **two** important non-abelian effects:
1. Replacing the ordered product $\mathbf{Z}_6^{\mathrm{MS}}\mathbf{U}_6$ by the naive single exponential $\exp(a\mathbf{I}_6^{(1)}(\epsilon) + a^2 f^{(2)}(\epsilon)\mathbf{I}_6^{(1)}(2\epsilon))$ fails to cancel the $1/\epsilon$ pole at 2 loops by the exact BCH commutator $\frac{a^2}{N_c^2\epsilon}[\mathbf{D},\mathbf{Q}]$ (directly paralleling the Catani vs Becher–Neubert commutator in arXiv:0903.1126).
2. In the $\mathbf{E}_6(\mu,\mu_0)\mathbf{F}_0(\mu_0)$ scheme, the 2-loop finite part retains mild $\mu_0$-dependence proportional to $\frac{1}{N_c^2}[\mathbf{D},\mathbf{Q}]\ln(\mu_0^2/\mu_0'^2)$ (whereas the minimal RG-evolved scheme $\mathbf{E}_6(\mu,\mu_0)$ with canonical $\mu_0^2 = (\prod_{i<j}|s_{ij}|)^{1/15}$ is completely fixed and $S_6$-invariant).

---

## 4. Proofs of Obstruction Theorems (a)–(c)

### Theorem 1 (Scalar-ratio obstruction)
No single scalar function $R_6(p_i,\eta_i; N_c)$ satisfies $\lim_{N_c\to\infty} R_6 = R_6(\sigma)$ for all 60 inequivalent dihedral orderings $\sigma \in S_6/D_6$.

*Proof:* At tree level, for fixed helicities $\mathbf{h}_0=(1^+2^+3^+4^+5^-6^-)$ (MHV) and $\mathbf{h}_1=(1^+2^+3^+4^-5^-6^-)$ (NMHV), $R_6^{(0)}(\sigma) = A_6^{(0),\mathrm{NMHV}}(\sigma;\mathbf{h}_1)/A_6^{(0),\mathrm{MHV}}(\sigma;\mathbf{h}_0)$ depends nontrivially on $\sigma$. Explicitly, at the exact rational 4D massless point `seed=1` (8 timelike pairs $s_{ij}>0$, 7 spacelike pairs $s_{ij}<0$):
- $R_6^{(0)}(123456) = -105.552011341$, whereas $R_6^{(0)}(123546) = -143.466518454$ (all **60** orderings are distinct!).
- $R_6^{(1)}(123456) = 1421.81291834$, whereas $R_6^{(1)}(123546) = -1123.91122693 - 3447.9824125\,i$ (all **60** orderings are distinct!).
Similarly, any fixed scalar contraction such as $\langle H^{\mathrm{MHV}}, H^{\mathrm{NMHV}}\rangle_G / \|H^{\mathrm{MHV}}\|_G^2$ converges at large $N_c$ to the weighted average $\sum_\sigma |A_\sigma^{(0),\mathrm{MHV}}|^2 R_6(\sigma)/\sum_\sigma |A_\sigma^{(0),\mathrm{MHV}}|^2$, not to $R_6(\sigma)$. $\square$

### Theorem 2 (No-stripping obstruction)
For any covector $v \in \mathcal{V}_6^*$ with $v(\mathcal{A}_6^{(0),\mathrm{MHV}}) \neq 0$, the unstripped ratio $\mathcal{R}_{\mathrm{unstr}}[v] := v(\mathcal{A}_6^{\mathrm{NMHV}})/v(\mathcal{A}_6^{\mathrm{MHV}})$ satisfies at 1 loop:
$$\left.\mathcal{R}_{\mathrm{unstr}}^{(1)}[v]\right|_{1/\epsilon^2} = 0, \qquad \left.\mathcal{R}_{\mathrm{unstr}}^{(1)}[v]\right|_{1/\epsilon} = \frac{2}{N_c}\frac{v(\mathbf{D}\mathcal{A}_6^{(0),\mathrm{NMHV}}) - \mathcal{R}_6^{(0)}[v]\,v(\mathbf{D}\mathcal{A}_6^{(0),\mathrm{MHV}})}{v(\mathcal{A}_6^{(0),\mathrm{MHV}})}.$$
Here $\mathbf{D}(\mu)$ is non-scalar (at `seed=1`, $N_c=7$: $\operatorname{Re}\lambda \in [29.410, 53.438]$, $\operatorname{Im}\lambda \in [-68.738, 1.427]$), complex, and non-Hermitian with respect to $G(N_c)$ in physical kinematics ($\|G\mathbf{D}-\mathbf{D}^H G\|/\|G\mathbf{D}\| = 1.398061$, vs $6.54\times 10^{-17}$ for Euclidean-like real $\mathbf{D}$).

Explicitly at `seed=1`, $\mu^2=1$, $N_c=7$ (all verified against the exact formula above to $<10^{-40}$):
- **$v = t_{(123456)}^*$ (1 loop):** $|1/\epsilon^2| = 1.34\times 10^{-48}$, $|1/\epsilon| = 5.5\times 10^{-48}$ (accidental 1-loop vanishing because $\mathbf{T}_{ij}|_{S\to S}$ is strictly diagonal and $\mathcal{A}_6^{(0)}$ lies purely in $S$).
- **$v = t_{(123456)}^* + t_{(12)(3456)}^*$ (1 loop):** $|1/\epsilon^2| = 2.68\times 10^{-48}$, **$1/\epsilon = 688.79 - 1700.95\,i$** ($\mathcal{O}(1/N_c)$ pole!).
- **$v = G(t_{(123456)}, \cdot)$ (1 loop, canonical $SU(N_c)$ metric dual):** $|1/\epsilon^2| = 4.66\times 10^{-47}$, **$1/\epsilon = 98.51 - 252.22\,i$** ($\mathcal{O}(1/N_c^2)$ pole!).
- **Metric scalar ratio $\langle \mathcal{A}_6^{\mathrm{MHV}}, \mathcal{A}_6^{\mathrm{NMHV}}\rangle_G / \langle \mathcal{A}_6^{\mathrm{MHV}}, \mathcal{A}_6^{\mathrm{MHV}}\rangle_G$ (1 loop):** $|1/\epsilon| = 19.09001$ in **both** physical Minkowski kinematics and Euclidean-like real $\mathbf{D}$ (because $\mathbf{T}_{ij}$ is real symmetric w.r.t. $G$, so $\mathbf{D}^\dagger + \mathbf{D} = 2\operatorname{Re}\mathbf{D}$ drops the imaginary part!). For the bilinear form $\mathcal{A}^{\mathrm{MHV},T} G \mathcal{A}^{\mathrm{NMHV}} / \mathcal{A}^{\mathrm{MHV},T} G \mathcal{A}^{\mathrm{MHV}}$, $\mathbf{D}^T G + G\mathbf{D} = 2G\mathbf{D}$ retains the imaginary part and gives $|1/\epsilon| = 46.75408$.
- **$v = t_{(12)(3456)}^*$ (pure double trace):** $v(\mathcal{A}_6^{(0),\mathrm{MHV}}) = v(\mathcal{A}_6^{(0),\mathrm{NMHV}}) = 0$; the quotient starts at $\mathcal{O}(a^0)$ from 1-loop double traces, with non-zero $1/\epsilon$ coefficients ($|v(A_{6,-1}^{(1),\mathrm{MHV}})| = 134.50$, $|v(A_{6,-1}^{(1),\mathrm{NMHV}})| = 800.69$).
- **$v = t_{(123456)}^*$ at 2 loops (independent of unknown $H_6^{(2)}$):** The $1/\epsilon^4$ and $1/\epsilon^3$ poles cancel ($0$, $1.20\times 10^{-47}$), **but** the $1/\epsilon^2$ and $1/\epsilon$ poles are strictly non-zero:
  - $1/\epsilon^2 = -767.50 + 1582.04\,i$ ($|{\cdot}| = 1758.38$, from $\frac{2}{N_c^2}\mathbf{D}^2$: $S\to D\to S$),
  - $1/\epsilon = -7288.03 - 127.55\,i$ ($|{\cdot}| = 7289.15$, from $\frac{2}{N_c}\mathbf{D} H_6^{(1),\mathrm{MS}}$: $D\to S$),
  and scale **exactly as $1/N_c^2$**: $N_c^2 |1/\epsilon^2| = 86160.68574185051$ and $N_c^2 |1/\epsilon| = 357168.2674553937$ identically at $N_c = 7, 20, 60$. $\square$

### Theorem 3 (Scheme transformations $\mathbf{Z}_6 \mapsto \mathbf{Z}_6 \mathbf{F}$)
Under $\mathbf{Z}_6 \mapsto \mathbf{Z}_6 \mathbf{F}$ with $\mathbf{F} = \mathbf{1} + a\mathbf{F}_1 + \mathcal{O}(a^2)$ finite as $\epsilon\to 0$, $H_6 \mapsto \mathbf{F}^{-1} H_6$, so at 1 loop:
$$\Delta \mathcal{R}_6^{(1)}[v] = -\frac{v(\mathbf{F}_1 H_6^{(0),\mathrm{NMHV}}) - \mathcal{R}_6^{(0)}[v]\, v(\mathbf{F}_1 H_6^{(0),\mathrm{MHV}})}{v(H_6^{(0),\mathrm{MHV}})}.$$
1. If $\mathbf{F} = f\mathbf{1}$ is scalar, $\Delta\mathcal{R}_6[v] = 0$ identically for all $v$ (verified: $1.55\times 10^{-47}$).
2. If $\mathbf{F}_1$ is non-scalar (Hermitian or non-Hermitian), $\Delta\mathcal{R}_6^{(1)}[v] \neq 0$ generically at subleading color! On $v = t_{(123456)}^* + t_{(12)(3456)}^*$ at `seed=1`, $N_c=7$:
   - MS vs dipole-evolution ($\mathbf{F}_1 = \mathbf{Q}/N_c$): $|\mathcal{R}_6^{(1),\mathrm{MS}} - \mathcal{R}_6^{(1),\mathrm{dip}}| = 4.980550\times 10^3$.
   - $\mu$-dependence ($\mu^2=1$ vs $\mu^2=7$): $|\mathcal{R}_6^{(1),\mathrm{MS}}(7) - \mathcal{R}_6^{(1),\mathrm{MS}}(1)| = 3.570974\times 10^3$, vs $|\mathcal{R}_6^{(1),\mathrm{dip}}(7) - \mathcal{R}_6^{(1),\mathrm{dip}}(1)| = 3.42\times 10^{-47}$.
   - Hermitian shift $\mathbf{F}_1 = \mathbf{T}_{12}/N_c$: $|\Delta\mathcal{R}_6^{(1)}| = 147.6745$.
   - Non-Hermitian shift $\mathbf{F}_1 = i\mathbf{T}_{12}/N_c$: $|\Delta\mathcal{R}_6^{(1)}| = 147.6745$.
   - On pure $t_{(123456)}^*$ at 1 loop, $\Delta\mathcal{R}_6^{(1)} = 0$ (since $\mathbf{T}_{12}|_{S\to S}$ is diagonal); non-zero shifts appear at 2 loops via $D\to S$. $\square$

---

## 5. Positive Construction and Complete Verification

### Definition (Basis-Invariant Non-Planar Ratio Functional)
Given the IR-stripped hard superamplitude vectors $H_6^{(k)} = \lim_{\epsilon\to 0}(\mathbf{Z}_6^{-1}\mathcal{A}_6^{(k)}) \in \mathcal{V}_6$ (in either the MS scheme $\mathbf{Z}_6^{\mathrm{MS}}$ or the $\mu$-independent RG-evolved scheme $\widetilde{\mathbf{Z}}_6 = \mathbf{Z}_6^{\mathrm{MS}}\mathbf{E}_6(\mu,\mu_0)$), define
$$\mathcal{R}_6[v] := \frac{v\!\left(H_6^{\mathrm{NMHV}}\right)}{v\!\left(H_6^{\mathrm{MHV}}\right)} = \mathcal{R}_6^{(0)}[v] + a\,\mathcal{R}_6^{(1)}[v] + a^2\,\mathcal{R}_6^{(2)}[v] + \mathcal{O}(a^3),$$
where (for $v \in \mathcal{V}_6^*$ with $v(H_6^{(0),\mathrm{MHV}}) \neq 0$):
$$\mathcal{R}_6^{(0)}[v] = \frac{v(H_6^{(0),\mathrm{NMHV}})}{v(H_6^{(0),\mathrm{MHV}})}, \qquad \mathcal{R}_6^{(1)}[v] = \frac{v(H_6^{(1),\mathrm{NMHV}}) - \mathcal{R}_6^{(0)}[v]\,v(H_6^{(1),\mathrm{MHV}})}{v(H_6^{(0),\mathrm{MHV}})},$$
$$\mathcal{R}_6^{(2)}[v] = \frac{v(H_6^{(2),\mathrm{NMHV}}) - \mathcal{R}_6^{(0)}[v]\,v(H_6^{(2),\mathrm{MHV}}) - \mathcal{R}_6^{(1)}[v]\,v(H_6^{(1),\mathrm{MHV}})}{v(H_6^{(0),\mathrm{MHV}})}.$$
For the superamplitudes, $\delta^{(8)}(Q)$ cancels identically between numerator and denominator, leaving a degree-4 Grassmann superfunction in $\Lambda^4(\eta)$; our explicit helicity-component ratio $\mathbf{h}_1/\mathbf{h}_0 = (1^+2^+3^+4^-5^-6^-)/(1^+2^+3^+4^+5^-6^-)$ equals $\langle 56\rangle^{-4}$ times the $\eta_4^4$ coefficient of $\mathcal{R}_6[v]$. (Equivalently, $\mathbf{R}_6[v] = \frac{H_6^{\mathrm{NMHV}}\otimes v}{v(H_6^{\mathrm{MHV}})} \in \mathrm{End}(\mathcal{V}_6)$ is a canonical rank-1 operator mapping $H_6^{\mathrm{MHV}} \mapsto H_6^{\mathrm{NMHV}}$, unique modulo operators in $\mathrm{End}(\mathcal{V}_6)$ annihilating $H_6^{\mathrm{MHV}}$, with $\operatorname{Tr}(\mathbf{R}_6[v]) = \mathcal{R}_6[v]$.)

### Theorem 4 (Projective Reconstruction / Zero Information Loss)
For any pair $(a, b) \in \mathcal{V}_6 \times \mathcal{V}_6$ with $b \neq 0$ and $a \not\propto b$, the rational map $v \mapsto v(a)/v(b)$ on $\mathbb{P}(\mathcal{V}_6^*)$ uniquely determines $(a, b)$ up to a single common scalar $(a, b) \mapsto (c\,a, c\,b)$, $c \in \mathbb{C}^*$.

*Proof:* If $v(a)/v(b) = v(a')/v(b')$ as rational functions on $\mathcal{V}_6^*$, then $v(a)v(b') = v(a')v(b)$ in the UFD $\mathbb{C}[\mathcal{V}_6^*]$. Since linear forms are irreducible and $v(a) \not\propto v(b)$, either $v(b') = c\,v(b)$ (giving $b' = c\,b$, $a' = c\,a$) or $v(b') = c\,v(a)$ (giving $b' = c\,a$, $a' = c\,b$, contradicting $v(a)/v(b) \neq v(b)/v(a)$ unless $a=\pm b$). $\square$

### Verification Summary

All numerical checks use exact rational 4D massless spinors ($\sum_{i=1}^6 \lambda_i\tilde\lambda_i = 0$) and 50-digit `mpmath`:
- **1-loop amplitudes cross-checked independently:**
  - $F^{1m}$ verified directly in `oneloop_amplitudes.py` against endpoint-subtracted $D=4-2\epsilon$ Feynman-parameter integration (residual $\mathcal{O}(\epsilon)$: `0.02145 -> 0.00845 -> 0.00420` at $\epsilon = -0.05, -0.02, -0.01$, ratio `0.4975`); $F^{2me}$ verified in $Q^2\to 0$ ($\to F^{1m}$) and $P^2,Q^2\to 0$ ($\to \frac{1}{2}F^{0m}$) limits.
  - $M_6^{(1),\mathrm{MHV}}(r_\Gamma) = \sum_6 F_k^{1m} + \sum_3 F_k^{2me}$ matches $2\times$ arXiv:0807.1095 Eq. (5.16) $+ \pi^2$ (i.e., $M_6^{(1),\mathrm{MHV}}(r_\Gamma) - 2\ln W_6^{(1)} = +\pi^2$, verified at both `seed=1` and `seed=2`; note that the uniform `-i*delta` helper ratios in `oneloop_amplitudes.py` carry a branch-sheet caveat for mixed timelike/spacelike invariants, whereas `mhv_1loop_order`'s 4-$\mathrm{Li}_2$ form passed independent causal Wick-rotation checks across all 180 orderings on `seed=1, 2, 99` to $\le 1.30\times 10^{-39}$).
  - NMHV tree R-invariants match arXiv:0807.1095 Eq. (5.24) ($B_1, B_2, B_3$ to factor $1/2$), satisfy cyclic and reflection invariance, and satisfy all 96 tested Kleiss–Kuijf relations to $1.68\times 10^{-48}$.
  - 1-loop NMHV $2F_6^{(k)} - M_6^{(1),\mathrm{MHV}}(r_\Gamma) = 2V_6^{(k)} - \frac{\pi^2}{3}$ (fixing the exact additive constant $-\pi^2/3$ omitted in Eq. (5.26) of arXiv:0807.1095 via the real collinear limit $1^+\parallel 2^+$ verified in `oneloop_amplitudes.py`: $A_1^F/A_0 - M_6^{\mathrm{fin}} = -2.86\times 10^{-7} - 5.19\times 10^{-8}i$ at $\delta=10^{-8}$).
- **Full-color 1-loop IR pole cancellation (all 140 components, 8 test cases):** `seed1`/`seed2` $\times$ $\mu^2=1,7$ $\times$ $N_c=3,7$: max relative residual $4.20\times 10^{-50}$ (MHV and NMHV, $1/\epsilon^2$ and $1/\epsilon$).
- **1-loop MS RG equation & dipole $\mu$-independence (all 140 components):** RG residual $3.57\times 10^{-51}$ (MHV), $1.54\times 10^{-50}$ (NMHV); $\widetilde{H}_6^{(1),\mathrm{dip}}$ $\mu$-variation $8.77\times 10^{-51}$ (MHV), $3.54\times 10^{-50}$ (NMHV).
- **2-loop operator-level verification ($N_c=7$, `seed=1`):**
  - Random-vector $(\mathbf{Z}_6^{\mathrm{MS}})^{-1}\mathcal{A}_6$ pole residuals at $\epsilon^{-4}, \epsilon^{-3}, \epsilon^{-2}, \epsilon^{-1}$: $0.0,\; 2.47\times 10^{-48},\; 7.24\times 10^{-48},\; 3.94\times 10^{-49}$.
  - Exact match to arXiv:2612.28027 Eq. (2): $2.77\times 10^{-49}$.
  - Exact RG ODE $\partial_{\ln\mu^2}\mathbf{E}_6 = \frac{1}{2}\bm{\Gamma}\mathbf{E}_6$: $1.00\times 10^{-31}$ ($\mathcal{O}(a)$), $1.03\times 10^{-31}$ ($\mathcal{O}(a^2)$).
  - Naive single-exponential Catani leak at $1/\epsilon$ matches $\frac{1}{N_c^2}[\mathbf{D},\mathbf{Q}]$ ($\|\text{leak}\| = 35.26745$, rel err $1.36\times 10^{-49}$).
  - Ordered $\mathbf{Z}_6^{\mathrm{MS}}\mathbf{U}_6$ inverse pole residuals ($\epsilon^{-4}\dots\epsilon^0$): $0.0,\; 0.0,\; 1.50\times 10^{-48},\; 2.61\times 10^{-48},\; 1.18\times 10^{-47}$.
- **$GL(\mathcal{V}_6)$ basis invariance** (random non-orthogonal $M \in GL(140,\mathbb{C})$, $\kappa(M)=240.67$): relative errors $1.78\times 10^{-49}$ ($R_0$), $9.70\times 10^{-50}$ ($R_1^{\mathrm{MS}}$), $4.91\times 10^{-49}$ ($R_1^{\mathrm{dip}}$), operator check $3.47\times 10^{-43}$.
- **All 60 planar orderings $\sigma \in S_6/D_6$:** max relative error vs $R_6^{(0,1)}(\sigma)$ is $0.00$ ($R_0$), $0.00$ ($R_1^{\mathrm{MS}}$), $3.23\times 10^{-50}$ ($R_1^{\mathrm{dip}}$).
- **Subleading-color $N_c$-scaling table (`seed=1`, $\mu^2=1$):**

| $N_c$ | Metric dual $N_c^2|\Delta R_0|$ | Metric dual $N_c^2|\Delta R_1^{\mathrm{MS}}|$ | Metric dual $N_c^2|\Delta R_1^{\mathrm{dip}}|$ | Shifted dual $N_c|\Delta R_1^{\mathrm{dip}}|$ | Unstripped metric $N_c^2|1/\epsilon|$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 2321.9619 | 38289.7085 | 24129.4498 | 28530.6168 | 9492.6380 |
| 5 | 4558.2755 | 70113.8050 | 55878.3265 | 28530.6168 | 13592.6192 |
| 10 | 7677.9186 | 130682.4938 | 132404.6291 | 28530.6168 | 10570.2572 |
| 30 | 9630.8962 | 190965.4807 | 203418.8591 | 28530.6168 | 3498.4050 |
| 100 | 9917.8573 | 201562.9946 | 215402.5531 | 28530.6168 | 2134.2424 |
| 300 | 9943.9045 | 202547.5732 | 216510.0402 | 28530.6168 | 2007.1783 |

- **Projective Reconstruction Theorem (black-box recovery of all 140 coords, including all 15 exact triple-trace zeros):** using two basepoints $e_0 = t_{(123456)}^*$ and $e_0' = t_{(123456)}^* + t_{(123546)}^*$, black-box evaluations of $v \mapsto v(H_6^{(1),\mathrm{NMHV,dip}})/v(\mathcal{A}_6^{(0),\mathrm{MHV}})$ recover all 140 coordinates of both vectors (normalized by $b_0$) with max errors `2.62e-46` ($a/b_0$) and `1.37e-49` ($b/b_0$).
- **Physical $N_c = 3$ Cayley–Hamilton quotient $\mathcal{V}_6(3) = \mathbb{C}^{140}/\ker G(3)$ ($\dim \mathcal{V}_6(3) = 75$, $\dim \ker G(3) = 65$):**
  - The coordinate dual $t_{(123456)}^*$ fails to annihilate $\ker G(3)$ ($\|\mathrm{proj}_{\ker G(3)}(t_{(123456)}^*)\| = 0.6921$), so it is **ill-defined** on the physical $SU(3)$ space.
  - The canonical metric dual $G(t_{(123456)}, \cdot)$ annihilates $\ker G(3)$ (relative leak $6.39\times 10^{-16}$), descends cleanly to a $GL(\mathcal{V}_6(3))$-invariant functional, cancels all 1-loop poles (to $4.2\times 10^{-50}$), and is strictly $\mu$-independent in the dipole-evolution scheme ($|\mathcal{R}_6^{(1),\mathrm{dip}}(\mu^2=7)-\mathcal{R}_6^{(1),\mathrm{dip}}(1)| = 4.22\times 10^{-46}$, vs $2.0524\times 10^3$ for MS).
  - Explicit `seed=1` values at $N_c = 3$: $R_0^{\mathrm{planar}} = -105.5520113$, $\mathcal{R}_6^{(0)}[G(t_{(123456)},\cdot)] = 152.4437541$, $R_1^{\mathrm{planar}} = 1421.812918$, $\mathcal{R}_6^{(1),\mathrm{dip}}[G(t_{(123456)},\cdot)] = 1614.807091 + 2674.09466\,i$.

---

## 6. Literature Context, Searches, Weakest Step, and What Remains Open

- **Closest prior result:**
  - Bourjaily, Langer, Zhang, *Phys. Rev. D* **105**, 105015 (2022) [arXiv:2112.06934v2] — constructs all two-loop color-dressed 6-pt MHV/NMHV integrands in a 4D prescriptive basis and poses the non-planar ratio-function problem in §VI.
  - Cao, Yang, Zhang (2026-12-17) [arXiv:2612.28027v1] — computes the full-color two-loop 6-gluon MHV and NMHV hard-function symbols $H_6^{(2,k)} = \lim_{\epsilon\to 0}(Z_6^{-1}\mathcal{A}_6)^{(2,k)}$ in minimal subtraction (Eq. (2)), without addressing a ratio function, $\mu$-dependence at subleading color, or basis-invariant contractions.
  - Edison & Naculich, *JHEP* **09** (2012) 069 [arXiv:1207.5511v3] (6-pt $SU(N_c)$ trace space & Eq. (6.22)); Becher & Neubert, *JHEP* **06** (2009) 081 [arXiv:0903.1126v5] (dipole $\mathbf{Z}$ and Catani commutator); Henn & Mistlberger, *PRL* **117**, 171601 (2016) [arXiv:1608.00850] ($\mathcal{N}=4$ sYM cusp/collinear anomalous dimensions); Abreu, Dixon, Herrmann, Page, Zeng, *PRL* **122**, 121603 (2019) [arXiv:1812.08941v3] (full-color 2-loop 5-pt $\mathcal{N}=4$ sYM); Drummond, Henn, Korchemsky, Sokatchev, *Nucl. Phys. B* **828**, 317 (2010) [arXiv:0807.1095v2] (planar ratio function & 1-loop 6-pt MHV/NMHV).
  - **What is new here:** The unified obstruction analysis (scalar no-go, exact 1- and 2-loop unstripped pole analysis including $\mathbf{D}$ non-Hermiticity and $S\to S$ diagonality, and scheme/$\mu$-dependence plus the $[\mathbf{D},\mathbf{Q}]/\epsilon$ commutator for naive $\exp(\mathbf{I})$), the explicit $GL(\mathcal{V}_6)$-invariant projective ratio functional $\mathcal{R}_6[v]$ with the Reconstruction Theorem, the $\mu$-independent dipole-evolution operator $\mathbf{E}_6(\mu,\mu_0)$ through 2 loops, the physical $N_c=3$ Cayley–Hamilton descent test distinguishing $G(t_\sigma,\cdot)$ from $t_\sigma^*$, and the complete 50-digit verification against exact color-dressed 1-loop 6-gluon amplitudes and the full $140\times 140$ 2-loop dipole operator.
- **Searches performed:** arXiv API (`all:"ratio function" AND all:"non-planar"`, `all:"ratio function" AND all:color AND all:six`, `au:Bourjaily AND all:"six-point"` — 0 new ratio papers); InspireHEP API (`refersto:recid:1989975` returning all 12 citations of `2112.06934`, including `2612.28027`, `2611.35087` [planar only], `2512.23806` [orthogonal Clebsch–Gordan color bases]); InspireHEP title/full-text searches (`t non-planar and t ratio and t six` — 0 hits; `ft "non-planar" and ft "ratio function" and ft "N=4"` — inspected top hits); checked abstracts of `2512.23806` and `2611.35087`. Zenodo `10.5281/zenodo.25270200` returned HTTP 403 anti-bot gate (not bypassed).
- **Weakest step:** No direct spot-check on the integrated full-color two-loop 6-gluon hard-function symbols $H_6^{(2,k)}$ (because Zenodo `25270200` is behind a 403 anti-bot challenge); our 2-loop check is exact at the operator/matrix level and uses exact 1-loop data for the 2-loop unstripped poles, assuming dipole universality ($\bm{\Delta}^{(1)}=\bm{\Delta}^{(2)}=0$) and full dim-reg $\mathcal{O}(\epsilon,\epsilon^2)$ 1-loop amplitudes.
- **Still open:**
  1. Direct evaluation of $\mathcal{R}_6^{\mathrm{MS}}[v]$ and $\mathcal{R}_6^{\mathrm{dip}}[v]$ on the full-color two-loop 6-gluon hard-function symbols of arXiv:2612.28027 (and their eventual function-level uplift, including whether cancellations/simplifications occur in specific projections $v$, e.g., $S_6$-orbit combinations or $N_c=3$ projections, or on the Higgs branch).
  2. Identifying whether a *canonical* (scheme-independent, dual-superconformal-like, or Wilson-loop-dual) finite color-matrix factor $\mathbf{F}$ exists beyond planar leading color (our analysis shows $\mathcal{R}_6[v]$ is scheme-dependent at subleading color, unlike the planar ratio).
  3. Three-loop extension incorporating the non-dipole quadrupole anomalous dimension $\bm{\Delta}^{(3)}$, where $[\bm{\Gamma}(\mu), \bm{\Delta}^{(3)}]$ also becomes nontrivial at higher loops.
  4. Whether a **locally finite** (integrand-level) subtraction in the prescriptive basis of arXiv:2112.06934 reproduces $\mathcal{R}_6[v]$ (especially in dim reg vs Higgs-branch mass regulation).

---

## 7. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006229/oneloop_amplitudes.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006229/color_space.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-006229/solve_pc006229.py
```

Outputs: `submission/PC-006229/color_space_summary.json` and `submission/PC-006229/verification_results.json`.
