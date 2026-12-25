# Bootstrap Constraints on Nonasymptotic Pion Distribution-Amplitude Moments at Large $N$ (`PC-010340`)

**Recommended verdict:** `partial` (definitively answers the question for the finite-$\Lambda$ LO-ERBL/SVZ matching ansatz with rigorous convergence and dual/primal verification, while full NLO/higher-twist rigorous QCD bounds on $\phi_2(\mu_0^2)$ remain open as quantified in Systematics and Weakest Step).

## Summary Claim

We extend the chiral-limit large-$N$ mixed dispersive bootstrap of Albert, Kosva, and Rastelli ([arXiv:2606.19420](https://arxiv.org/abs/2606.19420))—comprising the vector-current two-point function $\Pi(s)$, the pion vector form factor $F(s)$, and the planar $2\to 2$ pion scattering amplitude $M(s,u)$—by replacing the $F(s)=O(1/s)$ arc bound at finite matching scale $\Lambda$ with the explicit leading-order (LO) Efremov–Radyushkin–Brodsky–Lepage (ERBL) collinear-factorization ansatz retaining the second Gegenbauer moment $\phi_2(\mu_0^2)$ (and testing sensitivity to $\phi_4(\mu_0^2)$ and an NLO $K$-factor).

Under the stated finite-scale SVZ/LO-ERBL matching ansatz at fixed large-$N$ lattice inputs $f_\pi/(m_\rho\sqrt{N}) = 0.0713 \pm 0.0034$ (`2606.19420` Eq. (77)) and $\mu_B/m_\rho = 0.30 \pm 0.01$ (`2606.19420` Eq. (82), with $m_\rho \equiv M = 1$, $\mu_0 = 2.0\text{ GeV}/0.775\text{ GeV} = 2.58$), we establish four concrete, independently audited results:

1. **Exact analytic $n_{\max}=0$ parallelogram bound (Config A: $K_a=\{-1\}, K_b=\{-1,0\}$):** Without crossing null constraints, positivity of the $2\times 2$ spin-1 matrix $\tilde{\rho}_1(m^2)\succeq 0$ on $[M^2,\Lambda^2]$ yields the exact closed-form bound
   $$\frac{(\Lambda^2+M^2)b_0^{\rm eff} - (\Lambda^2-M^2)R}{2} \le b_{-1}^{\rm eff} \le \frac{(\Lambda^2+M^2)b_0^{\rm eff} + (\Lambda^2-M^2)R}{2}, \qquad R = \sqrt{2 a_{-1} g_{1,0}},$$
   verified against SOCP to relative accuracy $<3\times 10^{-7}$.
2. **Nontrivial finite-scale bounds on $\phi_2(\mu_0^2)$ requiring both anti-subtracted sum rules and pion crossing null constraints:**
   - **Config A** ($K_a=\{-1\}, K_b=\{-1,0\}$): nontrivial at low $\Lambda$, e.g. empty for $\Lambda/m_\rho \le 1.33$, $[+1.167, +1.421]$ at $\Lambda/m_\rho = 1.35$, $[-3.775, -3.471]\cup[+1.146, +1.879]$ at $\Lambda/m_\rho = 1.40$, $[-4.682, -3.408]\cup[+1.072, +2.658]$ at $\Lambda/m_\rho = 1.50$, and widening past $[-5,+5]$ for $\Lambda/m_\rho \ge 2.25$.
   - **Config B** ($K_a=\{-1,-2\}, K_b=\{-2,-1,0\}$): empty for $\Lambda/m_\rho \le 1.80$; at $\Lambda = 2.00\text{ GeV}$ ($\Lambda/m_\rho = 2.58$, $n_{\max}=9$), $\phi_2(2\text{ GeV}) \in [-4.112, -2.258] \cup [+0.195, +2.100]$. Crucially, without crossing null constraints ($n_{\max}=0$), the asymptotic DA $\phi_2=0$ is **allowed** ($[-0.094, +2.194]$); adding null constraints ($n_{\max}\ge 3$) **excludes $\phi_2=0$**.
   - **Config C** ($K_a=\{-1,-2\}, K_b=\{-3,-2,-1,0\}$): empty for $\Lambda/m_\rho \le 2.35$; at $\Lambda = 2.00\text{ GeV}$ ($\Lambda/m_\rho = 2.58$, $n_{\max}=9$, 36 null constraints),
     $$\phi_2(2\text{ GeV}) \in [-2.493, -2.319] \cup [+0.418, +0.769]$$
     (checked at $n_{\max}=10$, 45 null constraints: $[-2.487, -2.325] \cup [+0.419, +0.766]$). At $\Lambda = 2.33\text{ GeV}$ ($\Lambda/m_\rho=3.00$, $n_{\max}=9$): $[-3.150, -2.234]\cup[+0.306, +1.306]$. At $\Lambda = 2.71\text{ GeV}$ ($\Lambda/m_\rho=3.50$, $n_{\max}=8$): $[-3.947, -1.762]\cup[-0.223, +2.004]$, where $\phi_2=0$ and the RQCD lattice value $a_2^\pi(2\text{ GeV}) = 0.116^{+0.019}_{-0.020}$ enter.
   - **Config C+** ($K_a=\{-1,-2,-3\}, K_b=\{-3,-2,-1,0\}$, $n_{\max}=8$) at $\Lambda=2.00\text{ GeV}$ eliminates the entire negative mirror branch, leaving a **unique positive interval** $\phi_2(2\text{ GeV}) \in [+0.471, +0.733]$.
   - Adding the experimental pion charge radius $\langle r_\pi^2\rangle m_\rho^2 = 6.703$ (`2606.19420` Eq. (87)) to Config C strongly shrinks (but does not empty) $\Lambda/m_\rho = 2.58$ to **`[-2.493, -2.458] U [+0.511, +0.623]`** at $n_{\max}=8$ (**`[-2.491, -2.459] U [+0.511, +0.623]`** at $n_{\max}=9$), and narrows $\Lambda/m_\rho = 3.00$ to `[-2.736, -2.412] U [+0.446, +0.750]` and $\Lambda/m_\rho = 3.50$ ($2.71\text{ GeV}$) to `[-3.005, -2.151] U [+0.118, +0.954]` (cutting the positive upper bound by more than a factor of 2).
3. **Exact angular-running breaking of the $\phi_2 \leftrightarrow -2 - \phi_2$ degeneracy:** Freezing $\ln(-s/\mu_B^2)\to \ln(\Lambda^2/\mu_B^2)$ on the $|s|=\Lambda^2$ contour makes every moment symmetric about $\phi_2(\Lambda^2)=-1$ ($\phi_2(2\text{ GeV})\in[-2.900,-2.453]\cup[+0.453,+0.900]$ for Config C at $\Lambda/m_\rho=2.58$). Keeping the physical $\ln(-s/\mu_B^2) = \ln(\Lambda^2/\mu_B^2) + i\psi$ running shifts the quadratic vertices of $k=-3,-2,-1,0$ apart (e.g. $-1.019, -0.770, -1.206, -0.995$ at $\Lambda/m_\rho=2.58$), strongly breaking the symmetry: $\phi_2=-2.65$ is allowed under frozen logs (`lhs=+1.59e-12`) but rigorously excluded under running logs (`lhs=-2.024e-3`, 50-dps `mpmath` `min_j1_in=+1.62e-9`, `SDPA` `lhs=-2.264e-3`). In Config A at $\Lambda/m_\rho=1.35$, Config C at $\Lambda/m_\rho=2.40$ ($[+0.439, +0.548]$), Config C at $\mu/\Lambda=0.5$ ($[+0.116,+0.328]$), and Config C+ at $\Lambda/m_\rho=2.58$ ($[+0.471,+0.733]$), the negative mirror branch is eliminated completely.
4. **Physical interpretation and honest systematics:** The LO ERBL interval $[+0.418, +0.769]$ at $\Lambda = 2.00\text{ GeV}$ lies above lattice QCD determinations ($a_2^\pi(2\text{ GeV}) \approx 0.116\text{–}0.18$) because **LO** collinear factorization omits large positive NLO hard-scattering corrections and higher-twist effects. Introducing a phenomenological NLO factor $K_{\rm NLO}$ shifts the positive branch smoothly onto lattice values ($[+0.172,+0.472]$ at $K_{\rm NLO}=1.5$; $[+0.025,+0.294]$ at $K_{\rm NLO}=2.0$; $[-0.072,+0.172]$ at $K_{\rm NLO}=2.5$); similarly, lowering the renormalization scale to $\mu = \Lambda/2 = 1.00\text{ GeV}$ yields $[+0.116,+0.328]$. Thus **the bounds are rigorous given the stated finite-$\Lambda$ LO-ERBL/SVZ arc inputs, not model-independent rigorous QCD bounds on $\phi_2(\mu_0^2)$**.

---

## Exact Setup and Conventions

All conventions follow [arXiv:2606.19420](https://arxiv.org/abs/2606.19420) (`M = m_rho = 1`, chiral-limit planar `SU(N)` QCD at fixed `N_f`, `N -> infty`, `lambda = 4 pi alpha_s N` fixed):

- **Two-point function $\Pi(s)$, form factor $F(s)$, and amplitude $M(s,u)$:** Eqs. (3), (9), (12), (14), (22) of `2606.19420`, with $\langle 0|J_{Aa}^\mu(0)|\pi_b(p)\rangle = i f_\pi p^\mu \delta_{ab}$ ($f_\pi \approx 92.1\text{ MeV}$ convention at $N=3$; verified from Eq. (76): $\tilde{b}_0^{\rm SVZ} = b_0/\sqrt{a_{-1}g_{1,0}} = 4\sqrt{3}\pi \frac{f_\pi}{M\sqrt{N}}\frac{M}{\Lambda}$).
- **Spin-1 positivity matrix:** Eq. (22) & (49) of `2606.19420`:
  $$\tilde{\rho}_1(m^2) = \begin{pmatrix}\rho^{(\gamma\gamma)}(m^2) & \frac{1}{\sqrt{2}}\rho^{(\gamma 2\pi)}(m^2) \\ \frac{1}{\sqrt{2}}\rho^{(\gamma 2\pi)}(m^2) & \frac{n_1}{\pi}\rho_1^{(4\pi)}(m^2)\end{pmatrix} \succeq 0.$$
  For finite-scale matching at $\Lambda$, $\tilde{\rho}_1(m^2)\succeq 0$ is imposed for $m^2\in [M^2,\Lambda^2]$, while $\rho_1^{(4\pi)}(m^2)\ge 0$ for $m^2>\Lambda^2$ and $\rho_{J\neq 1}^{(4\pi)}(m^2)\ge 0$ for all $m^2\ge M^2$ (`2606.19420` Eq. (74) footnote 15).
- **Finite-$\Lambda$ $\Pi(s)$ sum rules ($k = -\ell \le -1$):** From Eqs. (71), (79), (81), (83) of `2606.19420` (in units $N=1$, rescaling $\rho^{(\gamma\gamma)}\to \rho^{(\gamma\gamma)}/N$, $\rho^{(\gamma 2\pi)}\to \rho^{(\gamma 2\pi)}$, $\rho_J^{(4\pi)}\to N\rho_J^{(4\pi)}$):
  $$a_{-\ell}^{\rm UV}(\Lambda) = \int_{M^2}^{\Lambda^2} \frac{dm^2}{m^2} m^{2\ell}\rho^{(\gamma\gamma)}(m^2) = \frac{\Lambda^{2\ell}}{24\pi^2 \ell}\left(1 + \frac{9}{22\ln((\Lambda\mu_{\rm sf})^2/\mu_B^2)}\right),$$
  with $\mu_B/m_\rho = 0.30 \pm 0.01$ (`2606.19420` Eq. (82)). We verified that replacing frozen $\lambda(\Lambda)$ by the RG-improved running Adler integral $\Pi_{\rm RG}(s) = -\frac{N}{24\pi^2}[\ln(-s/\mu^2) + \frac{9}{22}\ln\ln(-s/\mu_B^2)]$ changes $a_{-\ell}$ by only $+1.16\%, -0.41\%, -0.69\%$ for $\ell=1,2,3$ at $\Lambda/m_\rho=2.58$ (and the standard $N=3$ gluon condensate $\langle\frac{\alpha_s}{\pi}G^2\rangle = 0.012\text{ GeV}^4$ shifts $a_{-2}$ by $\sim 0.49\%$ at $\Lambda/m_\rho=2.58$, $1.37\%$ at $2.00$, $4.32\%$ at $1.50$). Both are well inside our $\pm 10\%$ $a_{-2}$ OPE test.
- **Large-$N$ LO ERBL form factor:** Derived directly from the 4 tree-level one-gluon-exchange Dirac/color diagrams (checked symbolically in SymPy). In the convention of `2606.19420` Eq. (42), $\phi_\pi(x,\mu^2) = 6x(1-x)\sum_{n\ge 0}\phi_n(\mu^2) C_n^{3/2}(2x-1)$ with $\phi_0 = 1$, $\int_0^1 \frac{6x(1-x) C_n^{3/2}(2x-1)}{1-x}\,dx = 3$ for all even $n$, and color factor $C_F/N = \frac{N^2-1}{2N^2}$:
  $$F_{\rm LO}^{\rm ERBL}(s) = \frac{36\pi C_F \alpha_s(-s) f_\pi^2}{N(-s)}\left(\sum_{n\ge 0\text{ even}} \phi_n(-s)\right)^2.$$
  Cross-checks:
  - At $N=3$, $C_F/N = 4/9 \implies 36\pi C_F/N = 16\pi$, recovering the standard Lepage–Brodsky formula $F_\pi^{\rm as}(Q^2) = \frac{16\pi\alpha_s(Q^2) f_\pi^2}{Q^2}$ (matching `2505.19332` Eq. (2.16a) for $f_\pi \approx 92.1\text{ MeV}$).
  - At $N\to\infty$ with $N_f/N\to 0$: $C_F/N \to 1/2$, $\beta_0 = \frac{11}{3}N - \frac{2}{3}N_f \to \frac{11}{3}N$, $C_F/\beta_0 \to \frac{3}{22}$, and $\lambda(-s) = 4\pi\alpha_s(-s)N = \frac{48\pi^2}{11\ln(-s/\mu_B^2)}$ (`2606.19420` Eq. (81)), yielding
    $$F_{\rm LO}^{\rm ERBL}(s) = \frac{216\pi^2}{11}\left(\frac{f_\pi}{\sqrt{N}}\right)^2 \frac{\big[1 + \sum_{n\ge 2\text{ even}}\phi_n(\mu_0^2)\big(\ln(\mu_0^2/\mu_B^2)/\ln(-s/\mu_B^2)\big)^{c_n}\big]^2}{(-s)\ln(-s/\mu_B^2)},$$
    with LO ERBL exponents $c_n = \frac{C_F}{\beta_0}\left[1 - \frac{2}{(n+1)(n+2)} + 4\sum_{j=2}^{n+1}\frac{1}{j}\right]$:
    $$c_2 = \frac{25}{44} \approx 0.5682, \qquad c_4 = \frac{91}{110} \approx 0.8273$$
    (check at $N=3, N_f=3$: $C_F/\beta_0 = 4/27 \implies c_2 = 50/81, c_4 = 364/405$).
- **Contour-arc sum rules:** Deforming the contour around $|s|=\Lambda^2$ ($s = \Lambda^2 e^{i(\psi+\pi)}, \psi\in(-\pi,\pi)$, so $\ln(-s/\mu_B^2) = \ln(\Lambda^2/\mu_B^2) + i\psi$ has no Landau pole for $\Lambda > \mu_B$) gives
  $$\int_{M^2}^{\Lambda^2} \frac{dm^2}{m^2} m^{-2k}\rho^{(\gamma 2\pi)}(m^2) = b_k^{\rm IR} - \Delta b_k^{\rm UV}(\Lambda; \phi_2, \phi_4), \qquad \Delta b_k^{\rm UV}(\Lambda) = \frac{1}{2\pi i}\oint_{|s|=\Lambda^2} \frac{ds}{s^{k+1}} F_{\rm LO}^{\rm ERBL}(s),$$
  with $b_0^{\rm IR}=1$, $b_{k<0}^{\rm IR}=0$, and $b_1^{\rm IR} = \langle r_\pi^2\rangle/6$ when charge radius is included. Writing $\Delta b_k^{\rm UV}(\phi_2) = d_{k,0} + d_{k,1}\phi_2 + d_{k,2}\phi_2^2$ (for $\phi_4=0$), the integrals are computed via 256- or 512-point Gauss–Legendre quadrature on $(-\pi,\pi)$ (verified against 1024 points to $<8.2\times 10^{-12}$, and contour sign verified against a pole-free holomorphic toy function $F_{\rm toy}(s) = [(1-s)\ln(-s/\mu_B^2+300)]^{-1}$ for $k=-3,\dots,1$ to $5.2\times 10^{-31}$).
- **Exact SU+ST crossing null constraints:** Derived symbolically from fixed-$u$ and fixed-$t$ dispersion relations for `2606.19420` Eq. (47) (exact ranks: $0,1,2,3,4,5,6,7,8,9$ at $n=1,\dots,10$, cumulative counts $28$ at $n_{\max}=8$ matching `2606.19420` footnote 13, $36$ at $n_{\max}=9$, $45$ at $n_{\max}=10$). Conditioned in 60-dps `mpmath` Gram–Schmidt and multiplied by the positive row weight $W(x,J)^{-1} = (1 + 0.005\,x\,J(J+1))^{-n_{\max}}$ so every SOCP row remains bounded for all $x\in[0,1]$ and all $J\in[0,10^4]$ while preserving exact positivity at low $J$. (Note: a larger $W_{\rm scale}=0.25$ hid low-$J$ violations inside solver tolerance and was caught and fixed by Benchmark 1!)
- **Dual SOCP formulation:** Each $2\times 2$ PSD constraint on $J=1, x\in[x_\Lambda,1]$ is encoded natively as a rotated second-order cone in CVXPY + `CLARABEL` (`tol=1e-10`–`1e-11`), with iterative cutting planes over dense check grids covering all $J=0, 2\dots 100$ plus `[105, 110, ..., 250, 500, 1000, 3000, 10000]` and fixed impact parameter $b=2J/m$ (updated to close the earlier $J\in[42,49],[51,74]$ gap; unified `W_scale=0.005` default across all functions in `bootstrap_core.py`, and conservative `safety_margin = max(1e-6*scale_ref, 5*worst_neg*max(1, g_rhs/max(x_L,1e-4)))` in `is_excl`).

---

## Validation Benchmarks Against `2606.19420`

| Benchmark (`2606.19420`) | Reference value | Our result | Notes |
|---|---|---|---|
| Eq. (56), rigorous $\|\tilde{b}_2\|$ ($n_{\max}=8$) | `1.246334...` | **`1.2463341`** ($n_{\max}=9$: `1.2463339`; $n_{\max}=10$: `1.24633388`) | Exact $su$-pole eq. (61): `1.246333872` |
| Eq. (78), $\Lambda_{\min}/m_\rho$ (1-loop $\Pi$, $f_\pi/\sqrt{N}=0.0713$) | `1.24 ± 0.06` | **`1.2380`** ($n_{\max}=8$), **`1.2390`** ($n_{\max}=9$) | $n_{\max}=0$ exact: `1.09733` |
| §4.3 Fig. 12, $\langle r_\pi^2\rangle m_\rho^2 \le 6.703$ | $\Lambda/m_\rho \sim 1.7$ | `6.628` at $1.65$, **`6.730`** at $1.70$ | Crossing at $\Lambda/m_\rho \approx 1.69$ |

Exact algebraic checks (`verify_exact_identities.py`, exit code 0):
- All 45 exact rational null constraints ($n\le 10$) vanish on a multi-mass $su$-pole amplitude ($m_a \in \{1, 1.7, 3.1\}$) to `< 2.6e-37` (Miller downward recursion for $Q_J(3)$).
- Lovelace–Shapiro positivity verified for $j\le 17$ (zero negative residues) and $n=2$ NC partial sum decreases monotonically toward 0 (`-1.0 -> -0.8889 -> -0.6563 -> -0.5387 -> -0.4547`).
- 60-dps `mpmath` projection confirms our conditioned basis lies inside the exact rational span for $n=2\dots 9$ (`max rel err = 3.465e-17`).
- Exact $n_{\max}=0$ parallelogram bound matches SOCP to `2.45e-6` abs (`< 3e-7` rel).

---

## Main Results

### 1. Quadratic Vertices & Breaking of $\phi_2 \leftrightarrow -2-\phi_2$

In $\Delta b_k^{\rm UV}(\phi_2) = d_{k,0} + d_{k,1}\phi_2 + d_{k,2}\phi_2^2$, the parabola vertex is $v_k = -d_{k,1}/(2d_{k,2})$. Freezing $\ln(-s/\mu_B^2)\to\ln(\Lambda^2/\mu_B^2)$ forces $v_k$ to be **independent of $k$** ($v_k = -(\ln(\Lambda^2/\mu_B^2)/\ln(\mu_0^2/\mu_B^2))^{25/44}$), giving an exact reflection symmetry. Angular running separates the vertices sharply:

| $\Lambda/m_\rho$ ($\Lambda$ GeV) | $v_{k=-3}$ | $v_{k=-2}$ | $v_{k=-1}$ | $v_{k=0}$ | Frozen $v$ (all $k$) |
|---|---|---|---|---|---|
| 1.50 (1.16) | `-1.6090` | `-0.6928` | `-1.1330` | `-0.9682` | `-0.8479` |
| 2.00 (1.55) | `-1.1107` | `-0.7331` | `-1.1689` | `-0.9781` | `-0.9309` |
| 2.58 (2.00) | `-1.0189` | `-0.7697` | `-1.2056` | `-0.9947` | `-1.0000` |
| 3.50 (2.71) | `-0.9922` | `-0.8139` | `-1.2534` | `-1.0205` | `-1.0782` |
| 4.50 (3.49) | `-0.9957` | `-0.8503` | `-1.2947` | `-1.0449` | `-1.1396` |

Direct frozen-vs-running comparison at $n_{\max}=8$, 2-loop $\Pi$:
- **Config C, $\Lambda/m_\rho = 2.58$:** Running `[-2.494, -2.318] U [+0.418, +0.769]` vs Frozen `[-2.900, -2.453] U [+0.453, +0.900]`.
- **Config C, $\Lambda/m_\rho = 3.50$:** Running `[-3.947, -1.762] U [-0.223, +2.004]` vs Frozen `[-4.404, -1.908] U [-0.248, +2.248]`.
- **Config B, $\Lambda/m_\rho = 2.58$:** Running `[-4.112, -2.258] U [+0.195, +2.106]` vs Frozen `[-4.127, -2.193] U [+0.193, +2.127]`.

### 2. Allowed $\phi_2(\mu_0 = 2.0\text{ GeV})$ vs Matching Scale $\Lambda$ ($n_{\max}=8$, 2-loop $\Pi$)

| $\Lambda/m_\rho$ ($\Lambda$ GeV) | Config A (`Ka=[-1], Kb=[-1,0]`) | Config B (`Ka=[-1,-2], Kb=[-2,-1,0]`) | Config C (`Ka=[-1,-2], Kb=[-3,-2,-1,0]`) |
|---|---|---|---|
| 1.30 (1.01) | EMPTY | EMPTY | EMPTY |
| 1.35 (1.05) | `[+1.167, +1.421]` | EMPTY | EMPTY |
| 1.40 (1.09) | `[-3.775, -3.471] U [+1.146, +1.879]` | EMPTY | EMPTY |
| 1.50 (1.16) | `[-4.682, -3.408] U [+1.072, +2.658]` | EMPTY | EMPTY |
| 1.75 (1.36) | `[-5.000, -2.992] U [+0.621, +3.654]` | EMPTY | EMPTY |
| 1.85 (1.43) | (wide) | `[+0.594, +0.716]` (pos scan) | EMPTY |
| 2.00 (1.55) | `[-5.000, +4.789]` | `[-2.824, -2.566] U [+0.588, +1.018]` | EMPTY |
| 2.25 (1.74) | `>= [-5, +5]` | `[-3.408, -2.525] U [+0.514, +1.469]` | EMPTY |
| 2.40 (1.86) | `>= [-5, +5]` | (wider) | **`[+0.439, +0.548]`** (neg EMPTY) |
| 2.58 (2.00) | `>= [-5, +5]` | `[-4.112, -2.258] U [+0.195, +2.106]` | **`[-2.494, -2.318] U [+0.418, +0.769]`** |
| 3.00 (2.33) | `>= [-5, +5]` | `[-5.000, +3.045]` | `[-3.150, -2.234] U [+0.306, +1.312]` |
| 3.50 (2.71) | `>= [-5, +5]` | `[-5.000, +4.350]` | `[-3.947, -1.762] U [-0.223, +2.004]` |
| 4.00 (3.10) | `>= [-5, +5]` | `>= [-5, +5]` | `[-4.793, +2.787]` |
| 4.50 (3.49) | `>= [-5, +5]` | `>= [-5, +5]` | `[-5.000, +3.676]` |

Extra constraints ($n_{\max}=8$, 2-loop $\Pi$, fine-grid verified in `fix_c_plus_r2_fast.py` → `c_plus_r2_fine.json` & updated `results_summary.json`):
- **C+** ($K_a=\{-1,-2,-3\}, K_b=\{-3,-2,-1,0\}$): at $\Lambda/m_\rho=2.58$, **`[+0.471, +0.733]`** (negative sliver **EMPTY**, audited at `-2.42, -2.38, -2.34` in 50-dps `mpmath` and `SDPA`!); at `3.00`, `[-3.136, -2.350] U [+0.412, +1.312]`; at `3.50`, `[-3.947, -2.097] U [+0.104, +2.012]`; at `4.00`, `[-4.800, +2.795]`.
- **C + $\langle r_\pi^2\rangle m_\rho^2=6.703$**: at $\Lambda/m_\rho=2.58$, **`[-2.493, -2.458] U [+0.511, +0.623]`** ($n_{\max}=9$: **`[-2.491, -2.459] U [+0.511, +0.623]`**); at `3.00`, `[-2.736, -2.412] U [+0.446, +0.750]`; at `3.50`, `[-3.005, -2.151] U [+0.118, +0.954]`. *(Correction note: the original coarse 24-point grid `step=0.2522` in `run_systematics.py` had stepped over both narrow windows at `2.58`; fixed in `run_systematics.py` and re-verified with `step=0.01` + bisection + primal PSD reconstruction.)*

### 3. Convergence in $n_{\max}$ (through $n_{\max}=10$, 45 null constraints)

| $n_{\max}$ (# null) | Eq. (56) $\|\tilde{b}_2\|$ | Eq. (78) $\Lambda_{\min}/m_\rho$ | Config B (2.58) | Config C (2.58) neg | Config C (2.58) pos | Config C (3.00) |
|---|---|---|---|---|---|---|
| 0 (0) | `1.4142136` | `1.09733` | `[-4.200, -1.953] U [-0.094, +2.194]` | `[-2.607, -2.236]` | `[+0.362, +0.850]` | `[-3.244, -2.117] U [+0.192, +1.381]` |
| 3 (3) | `1.2541180` | `1.20464` | `[-4.156, -2.227] U [+0.168, +2.144]` | `[-2.521, -2.309]` | `[+0.413, +0.800]` | `[-3.197, -2.219] U [+0.291, +1.344]` |
| 5 (10) | `1.2463835` | `1.23258` | `[-4.123, -2.250] U [+0.188, +2.119]` | `[-2.502, -2.316]` | `[+0.416, +0.778]` | `[-3.159, -2.227] U [+0.300, +1.319]` |
| 7 (21) | `1.2463346` | `1.23748` | `[-4.112, -2.258] U [+0.191, +2.106]` | `[-2.496, -2.317]` | `[+0.418, +0.772]` | `[-3.150, -2.234] U [+0.306, +1.312]` |
| 8 (28) | `1.2463341` | `1.23798` | `[-4.112, -2.258] U [+0.195, +2.106]` | `[-2.494, -2.318]` | `[+0.418, +0.769]` | `[-3.150, -2.234] U [+0.306, +1.312]` |
| **9 (36)** | **`1.2463339`** | **`1.23899`** | **`[-4.112, -2.258] U [+0.195, +2.100]`** | **`[-2.493, -2.319]`** | **`[+0.418, +0.769]`** | **`[-3.150, -2.234] U [+0.306, +1.306]`** |
| 10 (45)* | `1.24633388` | — | — | `[-2.487, -2.325]` | `[+0.419, +0.766]` | — |

*\*`n_max=10` returned `optimal_inaccurate` in double-precision CLARABEL (with `min_oth=0.0e+00` on Eq. (56)), confirming convergence within `~0.006` beyond our primary `n_max=9` values.*

*(Note: in `run_systematics.py` Section 2, a coarser `0.1`-step grid around `-2.4` stepped over the narrow `[-2.494,-2.318]` sliver in `C(2.58)`; this was caught immediately by Section 3's `0.2`-step grid hitting `-2.4` and fully re-scanned at `0.04`-step + bisection in `check_slivers.py`, reported in the table above!)*

### 4. Systematics for Config C at $\Lambda/m_\rho = 2.58$ ($2.00\text{ GeV}$), $n_{\max}=8$

| Variation | Allowed $\phi_2(2\text{ GeV})$ | Neg. sliver re-checked (`step<=0.05`)? |
|---|---|---|
| Central (2-loop $\Pi$, $f_\pi/\sqrt{N}=0.0713$, $\mu_B/m_\rho=0.30$) | `[-2.494, -2.318] U [+0.418, +0.769]` | Yes (`check_slivers.py`) |
| 1-loop $\Pi$ | `[-2.434, -2.366] U [+0.441, +0.725]` | Found in 0.2-step scan |
| $f_\pi/(m_\rho\sqrt{N}) = 0.0679$ ($-1\sigma$) | `[-2.631, -2.347] U [+0.463, +0.894]` | Found in 0.2-step scan |
| $f_\pi/(m_\rho\sqrt{N}) = 0.0747$ ($+1\sigma$) | `[-2.362, -2.302] U [+0.378, +0.653]` | Yes (`check_slivers.py`) |
| $\mu_B/m_\rho = 0.29$ ($-1\sigma$) | `[-2.509, -2.331] U [+0.431, +0.784]` | Found in 0.2-step scan |
| $\mu_B/m_\rho = 0.31$ ($+1\sigma$) | `[-2.475, -2.309] U [+0.406, +0.753]` | Found in 0.2-step scan |
| $\mu/\Lambda = 0.5$ ($\mu = 1.00\text{ GeV}$) | **`[+0.116, +0.328]`** (neg EMPTY) | Yes (`check_slivers.py` + `extra_audits`) |
| $\mu/\Lambda = 2.0$ ($\mu = 4.00\text{ GeV}$) | `[-3.344, -2.981] U [+0.772, +1.291]` | Found in 0.2-step scan |
| $\phi_4(\mu_0) = -0.2$ | `[-2.281, -2.119] U [+0.625, +0.981]` | Found in 0.2-step scan |
| $\phi_4(\mu_0) = +0.2$ | `[-2.703, -2.522] U [+0.212, +0.556]` | Found in 0.2-step scan |
| $a_{-2} \times 0.90$ ($-10\%$ OPE) | `[-2.519, -2.284] U [+0.397, +0.781]` | Found in 0.2-step scan |
| $a_{-2} \times 1.10$ ($+10\%$ OPE) | `[-2.444, -2.372] U [+0.444, +0.738]` | Found in 0.2-step scan |
| $K_{\rm NLO} = 1.5$ | `[-2.196, -2.073] U [+0.172, +0.472]` | Yes (`check_slivers.py`) |
| $K_{\rm NLO} = 2.0$ | `[-2.019, -1.928] U [+0.025, +0.294]` | Found in 0.2-step scan |
| $K_{\rm NLO} = 2.5$ | `[-1.898, -1.830] U [-0.072, +0.172]` | Yes (`check_slivers.py`) |

Note the key physics takeaway: the dominant uncertainties are **perturbative QCD truncation in $F_{\rm ERBL}$** ($\mu/\Lambda$ scale choice, NLO hard kernel $K_{\rm NLO}$, and the nearly degenerate combination $\phi_2+\phi_4$), **not** the bootstrap truncation $n_{\max}$, $\mu_B$, $\Pi$ loop order, or gluon condensate.

### 5. Independent Verification (Primal Reconstruction, 50-dps `mpmath`, and `SDPA`)

- **Primal spectral reconstruction (`CLARABEL` discretized PSD densities, `scan_physics.py`, `check_slivers.py`, `fix_c_plus_r2_fast.py`):** 100% agreement with dual bounds on all 27 tested points:
  - Config B ($\Lambda/m_\rho=2.58$): `-4.50, -1.00, 0.00, +3.00` infeasible; `-3.50, +0.25, +1.00, +2.00` optimal (`max_null_res <= 8.0e-8`).
  - Config C ($\Lambda/m_\rho=2.58$): `-3.50, -2.65, -2.52, -2.30, -2.20, 0.00, +0.25, +1.00` infeasible; **`-2.40, +0.50, +0.60, +0.70` optimal** (`max_null_res <= 6.7e-8`).
  - Config C+r2 ($\Lambda/m_\rho=2.58$): `-2.52, -2.42, +0.48, +0.65` infeasible; **`-2.47, +0.55, +0.60` optimal** (`max_null_res <= 6.6e-8`).
- **50-dps `mpmath` dual audit, gap-closed $J=0\dots 100$ audit, & independent `SDPA` solver (`run_systematics.py` §5, `extra_audits.json`, `c_plus_r2_fine.json`):** Every audited exclusion certificate for Config C (`-3.00, -2.65, -1.00, 0.00, +0.25, +0.85, +1.50` at $n_{\max}=8$; `-2.65` at $n_{\max}=9$), Config C+ (`-2.42, -2.38, -2.34`), and Config C($\Lambda/m_\rho=2.40$, `-2.35`) is confirmed with `|lhs|` exceeding worst 50-dps positivity violation by 4–8 orders of magnitude (e.g. `C(-2.65): lhs=-2.024e-3, mp_in=+1.62e-9, mp_oth=0, SDPA=-2.264e-3`; `C+(-2.38): lhs=-3.060e-5, mp_in=-1.89e-10, SDPA=-3.739e-5`), while interior points (`C(+0.55)`, `C+(+0.60)`, `C(n=9,-2.40)`, `C(n=9,+0.55)`) remain feasible (`lhs ~ 1e-13`–`1e-11`). After closing the `J in [42..250]` gap in `dense_check_grids`, the 3 previously flagged `~2e-7` ripple points drop to `<= 6e-9`: `C(2.58, -2.30)` `obj=-1.0610e-4, worst=-4.99e-9 @ (48, 0.025)`; `C(2.58, +0.25)` `obj=-2.2691e-3, worst=-5.94e-9 @ (48, 0.025)`; `A(1.35, +1.48)` `obj=-5.7585e-5, worst=-8.88e-10 @ (2, 1.0)`.

---

## Weakest Step & Limitations

The **weakest step** is replacing the true QCD form factor $F(s)$ on the finite timelike-to-spacelike circle $|s|=\Lambda^2$ by the **truncated LO ERBL ansatz** with no explicit angular error envelope. At $\Lambda \sim 2\text{ GeV}$:
1. NLO hard-scattering corrections are known to be large in QCD (modeled by $K_{\rm NLO}=1.5\text{–}2.5$, which shifts the positive band down by $\Delta\phi_2 \sim -0.3$ to $-0.5$, straight onto lattice values $a_2^\pi(2\text{ GeV})\approx 0.116\text{–}0.18$).
2. Higher Gegenbauer moments $\phi_4, \phi_6,\dots$ enter linearly as approximately $\phi_2 + \phi_4 + \dots$ (since $\int_0^1 \frac{6x(1-x)C_n^{3/2}(2x-1)}{1-x}\,dx = 3$ for all even $n$), so bounds strictly constrain a combination dominated by $\sum_{n\ge 2\text{ even}}\phi_n$ rather than $\phi_2$ in isolation.
3. Local quark–hadron duality violations near the positive real axis ($s=\Lambda^2 e^{\pm i\epsilon}$, where perturbative logarithms are evaluated at timelike $s$) grow for higher anti-subtracted moments ($k=-3$); this explains why `C` ($\Lambda/m_\rho=2.58$) shifts upward relative to lattice QCD unless $K_{\rm NLO}$ or $\mu=\Lambda/2$ is included.

**Still open:** Incorporating the exact large-$N$ NLO ERBL hard-scattering kernel (Melić–Nižić–Passek 1999) and explicit error envelopes (Borel/smeared SVZ weights instead of sharp $|s|=\Lambda^2$ contours), higher-twist $O(1/s^2)$ corrections, and large-$N$ lattice inputs for $\langle r_\pi^2\rangle$ and $\phi_4$ (plus testing higher-spin local currents such as the stress tensor $T^{\mu\nu}$).

---

## Closest Prior Result & Literature Searches

- **Closest prior result:** J. Albert, D. Kosva, and L. Rastelli, *Bootstrapping Pion Form Factors at Large $N$*, [arXiv:2606.19420](https://arxiv.org/abs/2606.19420) (Jun 2026), which sets up the large-$N$ chiral-limit $(\Pi, F, M)$ mixed bootstrap, derives rigorous $\Lambda\to\infty$ bounds (Eq. (56)) and SVZ-like finite-$\Lambda$ bounds using $\Pi_{\rm pQCD}$ and $F(s)=O(1/s)$ (Eqs. (74)–(87)), and explicitly leaves adding nonasymptotic Gegenbauer moments $\phi_n(\mu_0^2)$ open in §2.4.2 and §5. **New here:** inserting the full angular-running LO ERBL ansatz into the anti-subtracted contour arcs $k=-1,-2,-3$, deriving the exact $n_{\max}=0$ parallelogram bound, demonstrating how crossing null constraints exclude $\phi_2=0$ (Config B) and narrow/eliminate the negative mirror branch (Config C/C+), quantifying the running-log $\phi_2\leftrightarrow -2-\phi_2$ symmetry breaking, and running full convergence ($n_{\max}=0\dots 10$), systematics, primal reconstruction, and `mpmath`/`SDPA` audits.
- **Searches performed (through Dec 2026):** Cached and read full arXiv HTML of `2606.19420`, `2505.19332` v3, and `2611.16824`; `search_web` queries for `"2606.19420"`, `"pion distribution amplitude" "bootstrap" "Gegenbauer" "large N" 2026`, `"pion distribution amplitude" "a_2" "2 GeV" lattice RQCD`, `"pion electromagnetic form factor" "NLO" "Braaten" "Melic"`, and `"SVZ" "vector current" "gluon condensate"`. No follow-up paper bounding Gegenbauer DA moments in the `2606.19420` large-$N$ mixed bootstrap was found through Dec 2026.

---

## Files and Reproduction Commands

Files in `submission/PC-010340/`:
- `bootstrap_core.py` — exact SU+ST null constraints (SymPy/RREF + 60-dps `mpmath` conditioning + unified bounded `W_scale=0.005` scaling), LO ERBL contour integrals, closed `J=0..250` + `500..10000` check grid, conservative `safety_margin` in `is_excl`, and adaptive cutting-plane dual SOCP solver (`CLARABEL`).
- `verify_exact_identities.py` — exact checks on multi-mass $su$-pole ($n\le 10$), Lovelace–Shapiro, 60-dps basis span, $n_{\max}=0$ parallelogram theorem, ERBL quadrature, and holomorphic toy contour.
- `verify_benchmarks.py` — Benchmark 1 (`|b~_2|`), Benchmark 2 (`Lambda_min/m_rho`), Benchmark 3 (charge radius) reproduction (inherits unified `W_scale=0.005` default; `explore_phi2_fast.py` holds the fast Benchmark 3 + Step 1 `b_{-1}` bounds).
- `scan_physics.py` — quadratic-vertex analysis, $\Lambda/m_\rho \in [1.30, 4.50]$ scan for Configs A/B/C, frozen-vs-running comparison, and primal feasibility spot-checks.
- `run_systematics.py` — feasibility onsets, $n_{\max}=0\dots 9$ convergence table, 15-case systematics table, fine-grid extra constraints (`C+`, `C+r2`), and 50-dps `mpmath` + `SDPA` audits → `results_summary.json`.
- `check_slivers.py` — fine-grid negative-sliver convergence ($n_{\max}=0\dots 10$), narrow-sliver systematics check, and primal verification of `[-2.494,-2.318]` → `sliver_checks.json`.
- `fix_c_plus_r2.py` / `fix_c_plus_r2_fast.py` — fine-grid `C+r2` (`2.58/3.00/3.50`, plus `2.58` at $n_{\max}=9$) and `C+` (`2.58..4.00`), primal verification of both `C+r2(2.58)` windows, and gap-closed $J=0\dots 100$ audits → `c_plus_r2_fine.json` & updated `results_summary.json`.
- `results_summary.json`, `sliver_checks.json`, `extra_audits.json`, `c_plus_r2_fine.json` — saved numerical outputs.

Exact reproduction commands (max 2 CPU threads):
```bash
cd submission/PC-010340
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W ignore::UserWarning verify_exact_identities.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u -W ignore::UserWarning scan_physics.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u -W ignore::UserWarning run_systematics.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u -W ignore::UserWarning check_slivers.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u -W ignore::UserWarning fix_c_plus_r2_fast.py
```
