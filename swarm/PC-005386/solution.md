# Does charged-particle backreaction restore gravitational moment positivity? (PC-005386)

## Verdict Summary (`partial`)

Within the asymptotically flat Euclidean Einstein–Maxwell setup of Di Ubaldo, Iliesiu, and Maskalaniec (arXiv:2611.33415, $D \ge 4$, identical inverse temperature $\beta$ and electric potential $\Phi = p\Phi_{\rm ext}$ on every asymptotic boundary, with $\Phi_{\rm ext} = \sqrt{\frac{D-2}{8\pi(D-3)G_D}}$ and a charged particle of mass $m$, charge $q$, and dimensionless ratio $z \equiv |q|\Phi_{\rm ext}/m \ge 1$), the answer splits sharply across **probe vs. backreaction**, **potential regime $p$**, **extremality $z$**, **truncation order $N$**, and **IR cutoff prescription**:

1. **Probe limit / factorized worldline gas: NO.**
   - A factorizing exponential weight $e^{-\beta(m-q\Phi)}$ per boundary shifts $\kappa_n \to \gamma^n \kappa_n$ ($M_k \to \gamma^k M_k$), $\gamma > 0$, which acts by Hankel congruence and leaves all Hamburger ($H_N^{(0)}$) and Stieltjes ($H_N^{(1)}$) signatures and the ratio $\kappa_1^2/\kappa_2 + \kappa_1\kappa_3/\kappa_2^2$ strictly invariant.
   - Retaining spatial dependence without backreaction: a free charged scalar has a divergent winding sum for $q\Phi > m$; a free charged Dirac fermion (antiperiodic around $S^1_\tau$) yields a *positive* $O(r_c^2)$ shift $\frac{1}{2}\beta\Omega_{D-2} n_0(q\Phi) q\Phi_{\rm ext} M_{\rm ext}(p\mu_M - 1) r_c^2$ **per exterior** on the dominant two-boundary wormhole for all $D \ge 4$ (enhancing $\kappa_2/\kappa_1^2$); a single-winding Boltzmann gas gives a negative (depletion) shift negligible within the probe regime ($r_c \ll \lambda_D$).

2. **Backreacted constrained thin shell, strictly superextremal particle ($z > 1$), Regimes I & II ($1 < p \le 2 - 1/z$): YES for $\kappa_1\kappa_3 \ge \kappa_2(\kappa_2 - \kappa_1^2)$ and for the truncated small-BH genus-0 equal-charge tower; NO for a two-boundary-only truncation or an unbounded-$Q$ compound-Poisson ansatz.**
   - **Exact No-Wormhole Screening Theorem (all $D \ge 4$, all $n \ge 2$):** Every constrained $n$-boundary wormhole of arXiv:2611.33415 (including the $v = 0$ Schwarzschild two-boundary wormhole) dressed with a concentric static charged shell ($u_+ \ge 0$, $u_- \ge 0$, held at fixed radius $R$ by a positive tangential pressure $p_s > 0$) at $R \ge r_0$ has strictly smaller grand-canonical exponent $g < g_{\rm flat}^* = \frac{(pz-1)^2}{2(z^2-1)}$ than hot flat space dressed with the equilibrium screening shell $u_* = \frac{z(pz-1)}{z^2-1}$. In **Regime I** ($1 < p \le 1 + \frac{z-1}{z^2}$), $u_* \le 1$ and $\tilde M_{\rm out} < u_*$ (note a smooth minimum $r_{\min} = (u_*^2/\tilde M_{\rm out})^{1/(D-3)} R > R$ already appears near $p = 1 + (z-1)/z^2$, with $f_{\min} = 1 - (\frac{p+1/z}{2})^2 > 0$, scaling as $(z-1)^2$ as $z \to 1^+$); in **Regime II** ($1 + \frac{z-1}{z^2} < p \le 2 - 1/z$), $1 < u_* \le \frac{2z}{z+1}$ with $f_{\min} = 1 - (\frac{p+1/z}{2})^2 \ge 0$ (equality at $p = 2 - 1/z$ forms an extremal horizon separating the shell from infinity). For $Q_{\rm in} \ll r_c^{D-3}$, the shell screens the interior ensemble to $(\beta_{\rm eff}, \Phi_{\rm eff}^{\rm phys}) = \bigl(\beta\frac{z(z-p)}{z^2-1},\,\frac{\Phi_{\rm ext}}{z}\bigr)$ with $\Phi_{\rm eff}^{\rm phys} < \Phi_{\rm ext}$, removing the $\log\kappa_2^{\rm IR} \sim (\beta/\lpl)^{(D-1)(D-2)/2}$ violation.
   - **Higher Hankel truncation theorem:** Once screening leaves $\kappa_2/\kappa_1^2 = \epsilon \in (0,1)$:
     - Retaining **only** two-boundary wormholes ($\kappa_1 = 1$, $\kappa_2 = \epsilon$, $\kappa_{n\ge 3} = 0$, i.e. $Z \sim \mathcal{N}(1,\epsilon)$) satisfies $\kappa_1\kappa_3 \ge \kappa_2(\kappa_2-\kappa_1^2)$ and $H_N^{(0)} \succ 0$ for all $N$, **yet violates Stieltjes positivity $H_N^{(1)} \succeq 0$ if and only if $\xi_{\max}^{(N+1)} > \epsilon^{-1/2}$**, where $\xi_{\max}^{(N+1)}$ is the largest root of the probabilist Hermite polynomial $\mathrm{He}_{N+1}$ (so $H_N^{(1)}$ fails at finite $N \sim 1/(4\epsilon)$ for every $\epsilon > 0$).
     - On the **truncated small-BH charge sector** $0 < |Q| \le Q_{\max}(\beta_{\rm eff})$ (where $\beta_{\rm eff} > \beta_{\min}(Q)$), the leading genus-0 equal-charge multi-boundary cumulants $\kappa_n = c_0\,\delta_{n,1} + \sum_{0<|Q|\le Q_{\max}} d_Q z_Q^n$ (with $d_Q = e^{2S_{\rm BH}(Q)} > 0$, $z_Q = e^{-\beta_{\rm eff}(\Phi_{\rm ext}|Q| - \Phi_{\rm eff}^{\rm phys} Q) - S_{\rm BH}(Q) - \delta I_c(Q)} > 0$) obey $c_0 = \kappa_1 - \sum d_Q z_Q \ge 1 > 0$ (since thermal flat space contributes $1$ and each real small-BH saddle strictly dominates $d_Q z_Q$). This truncated sector is the exact cumulant sequence of a nonnegative shifted compound-Poisson variable $Z = c_0 + \sum z_Q N_Q$, hence $H_N^{(0)} \succeq 0$ and $H_N^{(1)} \succeq 0$ for all $N \ge 0$. **By contrast, the full unbounded $Q$ sum is NOT compound-Poisson with $c_0 \ge 0$:** since $S_{\rm BH}(Q) \propto |Q|^{(D-2)/(D-3)}$ outgrows $\delta I_c(Q) \propto |Q|^{1+2/(D(D-2))}$ for all $D \ge 4$, $\sum_{Q\neq 0} d_Q z_Q = +\infty$ ($c_0 = -\infty$), even though the $n \ge 2$ sums converge.

3. **Backreacted constrained thin shell, Regime III ($p > 2 - 1/z$, $z > 1$): exact `I_core` scaling, cutoff dichotomy, and $3\times 3$ Hamburger violation.**
   - Including the hyperbolic-core Euler term $I_{\rm core} = (n - 2) S_{\rm BH}(R_0) = c_n L$ (with $L \equiv \alpha\beta R_0^{D-3}$, $\rho \equiv R_0/\beta$, $c_n \equiv (n-2)\frac{2\pi}{D-2}\rho$):
     - In the large-box limit $\rho = R_0/\beta \gg n$ at fixed $\beta$, $c_n \propto \rho \to \infty$ kills all $n \ge 3$ wormholes.
     - Under a **shell-radius cutoff** $R \le r_c$ at **fixed $\rho = R_0/\beta = O(1)$ as $\beta/\lpl \to \infty$** (so $L \propto (\beta/\lpl)^{D-2} \to \infty$, vacuum RN extending to $r \to \infty$ with UV throat cutoff $b_{\min} = \beta\sqrt{f_{\min}} \ge b_c$), $n \ge 3$ hyperbolic-core wormholes $\Sigma_{0,n} \times S^{D-2}$ plus a shell at $R = R_0 = r_c$ have raw exponent $g_{n\text{-WHc}}(f_0) = (p-1)(1 + \frac{z}{z+1}\sqrt{f_0}) - \frac{z}{z+1} f_0$ (maximized at $f_0^* = (p-1)^2/4$, giving $g_{n\text{-WHc}}^* = (p-1) + \frac{z}{4(z+1)}(p-1)^2 > g_{\rm flat}^*$ for $p > 5 - 4/z$). Combining Gauss–Bonnet positive area ($\rho > \frac{n}{n-2}\frac{(D-1)zf_0}{4\pi(z+1)}$) with $n(g_3 - g_1) > c_n$ ($\rho < \frac{n}{n-2}\frac{D-2}{2\pi}(g_3 - g_1)$) at $f_0^*$ requires
       $$p > \frac{(9D - 19)z - 8(D - 2)}{(D - 3)z} \qquad (= 17 - 16/z \text{ in } D = 4).$$
       Valid windows with exact $\Sigma_{0,3}$ and $\Sigma_{0,4}$ embeddings, Gauss–Bonnet $A > 0$, $\kappa_3 > \kappa_1^3$, and $g_3 - c_3/3 > g_2$ exist both at large $p$ with $f_0^*$ (circular cores, e.g. $D=4,5,6$, $z=2$, $p=10$, where **$\det H_1^{(1)} > 0$ passes yet $\det H_2^{(0)} < 0$ fails!**) and at reduced $f_0 < f_0^*$ (equidistant core with $M_{\rm in} > 0$, e.g. $D=4$, $z=1.1$, $p=2.0$, $f_0=0.0801$, $\rho=0.0365$, where $\det H_2^{(0)} < 0$ and $\det H_1^{(1)} < 0$).
     - Under a **box cutoff** that also contains the exterior throat radius ($R \le r_c$ and $\mathcal{Q}_{\rm out}^{1/(D-3)} \le r_c$), `flat + shell` beats the $n \ge 3$ wormholes across all tested $D = 4,\dots,7$, $z > 1$, and $p > 1$.

4. **Marginal extremal particle ($z = 1$, $|q|/m = 1/\Phi_{\rm ext}$): degenerate shell, classical $D \ge 6$ threshold, and thermal-radiation dominance.**
   - For a pressureless $z = 1$ dust shell, $f_{\rm out}(R) = 0$ ($\beta_{\rm eff} = 0$) and all $v \in [0,1]$ share $g = p - 1$ (degenerate Majumdar–Papapetrou limit).
   - If residual effects leave a positive shift $(\Phi_{\rm eff}^{\rm phys} - \Phi_{\rm ext})/\Phi_{\rm ext} = c(\lpl/\beta_{\rm eff})^\alpha$ ($\alpha \in [0,1]$, $c > 0$), the **classical saddle exponent** of the arXiv:2611.33415 two-boundary wormhole scales as $\log(\kappa_2^{\rm IR}/Z_{\rm flat}^2)_{\rm cl} \propto (\beta_{\rm eff}/\lpl)^{\gamma_2(D,\alpha)}$ with $\gamma_2(D,\alpha) = 1 - \alpha + \frac{D(D-3)(2-\alpha)}{4}$, crossing $\log(\kappa_1/Z_{\rm flat}) \sim (\beta_{\rm eff}/\lpl)^{D-2}$ at $\alpha_c(D) = \frac{2(D-2)(D-3)}{D^2 - 3D + 4}$ (at $\alpha = 1$, classical exponents are $1 < 2$ in $D=4$, $5/2 < 3$ in $D=5$, $9/2 > 4$ in $D=6$, $7 > 5$ in $D=7$). However, for $\alpha > 0$, $\varepsilon \propto (\beta_{\rm eff}/\lpl)^{-\alpha} \ll 1$ implies the **one-loop thermal-radiation term** $\log Z_m \sim (R_{0,*}/b)^{D-1} \propto (\beta_{\rm eff}/\lpl)^{\gamma_{\rm rad}}$ with $\gamma_{\rm rad} = \gamma_2(D,\alpha) + \frac{\alpha}{2}$ dominates $\Delta I_c$ at fixed $K_c$ (since $\log Z_m/\Delta I_c \propto K_c^{-D}\varepsilon^{-1/2} \to \infty$); controlling it requires $K_c \sim \varepsilon^{-1/(2D)}$, which shifts the classical exponent downward by $-(D-3)\alpha/4$. Also at $\alpha = 1$, $R_{0,*}^{3\text{-bdry}} \sim (c_T/e_D)\lpl$ is Planckian unless $c_T/e_D \gg 1$.

5. **Self-consistent $D = 4$ Einstein–Maxwell–Dirac ($T = 0$) ODE check:** Integrating the exact coupled TOV–Maxwell–Dirac equations (DOP853) outward from a flat core confirms that at $O(1)$ Fermi density the layer closes off into a horizon ($f(r) \to 0$) as $r_c$ grows, pushing $\Phi_{\rm phys}(r_c)$ back toward $m/q$. A smooth horizonless $r_c \to \infty$ limit requires the dilute scaling ($\mu - m \sim r_c^{-4/3}$, $n \sim r_c^{-2}$, $P/\rho \to 0$).

---

## 1. Conventions (Matching arXiv:2611.33415)

We follow arXiv:2611.33415 (Secs. 3.2 and 5.1):
- Euclidean Einstein–Maxwell action:
  $$I_{\rm EM} = -\frac{1}{16\pi G_D}\int_M \dd^D x\sqrt{g}\,R + \frac{1}{4}\int_M \dd^D x\sqrt{g}\,F_{\mu\nu}F^{\mu\nu} - \frac{1}{8\pi G_D}\int_{\partial M}\dd^{D-1}x\sqrt{h}\,K + I_N + I_{\rm ct}.$$
- $\Omega_{D-2} = \frac{2\pi^{(D-1)/2}}{\Gamma((D-1)/2)}$, $\alpha \equiv \frac{(D-2)\Omega_{D-2}}{8\pi G_D}$, $E = \alpha M$, $\lpl = G_D^{1/(D-2)}$.
- $\mathcal{Q} = \sqrt{\frac{8\pi G_D}{(D-2)(D-3)}}\,\frac{Q}{\Omega_{D-2}}$, $\Phi_{\rm ext} = \sqrt{\frac{D-2}{8\pi(D-3)G_D}}$, so $\alpha\mathcal{Q} = \Phi_{\rm ext} Q$ and $\frac{\alpha}{2}\mathcal{Q}^2 = \frac{Q^2}{2(D-3)\Omega_{D-2}}$.
- Without loss of generality take $q > 0$, $\Phi > 0$, $z \equiv \frac{q\Phi_{\rm ext}}{m} \ge 1$, $p \equiv \frac{\Phi}{\Phi_{\rm ext}}$.
- Moments $M_k = \overline{Z^k}$ ($M_0 = 1$) and cumulants $\kappa_n$ obey $\log\overline{e^{tZ}} = \sum_{n=1}^\infty \kappa_n t^n/n!$. Hankel matrices: $(H_N^{(0)})_{ij} = M_{i+j}$ and $(H_N^{(1)})_{ij} = M_{i+j+1}$ ($0 \le i,j \le N$). In particular, $\det H_1^{(1)} = \kappa_1\kappa_3 - \kappa_2(\kappa_2 - \kappa_1^2)$ and $\det H_2^{(0)} = \kappa_2(\kappa_4 + 2\kappa_2^2) - \kappa_3^2$.

---

## 2. Probe Limit and Factorized Worldline Gas

### 2.1 Exact Hankel congruence lemma

A boundary-factorized weight $e^{F_p}$ per asymptotic boundary shifts $\kappa_n \to \gamma^n \kappa_n$ ($M_k \to \gamma^k M_k$, $\gamma = e^{F_p} > 0$). With $D_\gamma = \mathrm{diag}(1,\gamma,\dots,\gamma^N)$:
$$H_N^{(0)} \mapsto D_\gamma H_N^{(0)} D_\gamma, \qquad H_N^{(1)} \mapsto \gamma\, D_\gamma H_N^{(1)} D_\gamma,$$
so $\det H_N^{(0)}$ scales by $\gamma^{N(N+1)} > 0$, $\det H_N^{(1)}$ scales by $\gamma^{(N+1)^2} > 0$, all matrix signatures are unchanged, and $\kappa_1^2/\kappa_2 + \kappa_1\kappa_3/\kappa_2^2$ is strictly invariant. Verified to $< 2.4\times 10^{-61}$ at 60 dps in Check 2 of `verify_pc005386.py`.

### 2.2 Spatial worldline gas on fixed backgrounds (no backreaction)

On any static exterior $\dd s^2 = \beta^2 f(r)\dd\tau^2 + f(r)^{-1}\dd r^2 + r^2\dd\Omega_{D-2}^2$ with $A_\tau = i\beta[\Phi - \Phi(r)]$, $\Phi(r) = \Phi_{\rm ext}(R_0/r)^{D-3}$, the local temperature and chemical potential are $T_{\rm loc}(r) = (\beta\sqrt{f(r)})^{-1}$ and $\mu_{\rm loc}(r) = q[\Phi - \Phi(r)]/\sqrt{f(r)}$, obeying $\beta_{\rm loc}(m - \mu_{\rm loc}) = \beta[m\sqrt{f(r)} + q\Phi(r) - q\Phi] = I_p(r)$ (Eq. (eq:wgc-worldline) of arXiv:2611.33415).

- **Free charged scalar (periodic on $S^1_\tau$):** The winding sum $\log Z_{\rm scalar} = V\int\frac{\dd^{D-1}k}{(2\pi)^{D-1}}\sum_{w=1}^\infty \frac{1}{w}(e^{-w\beta(\omega_k-q\Phi)}+e^{-w\beta(\omega_k+q\Phi)})$ diverges for all $|k| < \sqrt{q^2\Phi^2 - m^2}$ whenever $q\Phi > m$ (Bose condensation instability).
- **Free charged Dirac fermion (antiperiodic on $S^1_\tau$):** Finite at finite IR cutoff $r_c$. Since $\sqrt{\gamma}\,N = \beta r^{D-2}$,
  $$\log Z_{\rm Dirac}^{\rm ext} = \beta\Omega_{D-2}\int_{r_0}^{r_c}\dd r\,r^{D-2}\,P_{\rm Dirac}\!\bigl(T_{\rm loc}(r),\,\mu_{\rm loc}(r)\bigr).$$
  The $O(r_c^{D-1})$ volume term is identical per exterior and cancels by congruence. At large $r$, $\mu_{\rm loc}(r) - q\Phi = \frac{q\Phi_{\rm ext} M_{\rm ext}}{r^{D-3}}(p\mu_M - 1) + O(r^{-2(D-3)})$ ($\mu_M \equiv M/M_{\rm ext}$). Since $\int^{r_c} r^{D-2} r^{-(D-3)}\dd r = \frac{1}{2}r_c^2$ for all $D \ge 4$, the leading geometry-dependent shift **per exterior** (at $T \ll q\Phi - m$) is
  $$\frac{\log Z_{\rm Dirac}^{\rm ext} - \log Z_{\rm Dirac}^{\rm flat}}{\beta} = \frac{1}{2}\Omega_{D-2} n_0(q\Phi)\, q\Phi_{\rm ext} M_{\rm ext}(p\mu_M - 1)\, r_c^2 + O(r_c),$$
  with $n_0(\mu) = \frac{g_s\Omega_{D-2}}{(D-1)(2\pi)^{D-1}}(\mu^2 - m^2)^{(D-1)/2}$, $g_s = 2^{\lfloor D/2\rfloor - 1}$. For the dominant two-boundary wormhole at $p = 1+\delta$, $\mu_M = 1 - \frac{D(D-3)}{D(D-3)+4}\delta + O(\delta^2)$, so $p\mu_M - 1 = +\frac{4}{D(D-3)+4}\delta + O(\delta^2) > 0$. Thus the probe Dirac Fermi sea *enhances* $\kappa_2/\kappa_1^2$ (the two-boundary wormhole has two exteriors and parametrically larger $M_{\rm ext}$ than the single-boundary saddle).
- **Single-winding ($w=1$) Boltzmann gas ($k_{\rm loc} \ll m$):** At zero momentum, $I_p(r) - I_p(\infty) = \frac{\beta M_{\rm ext}}{r^{D-3}}(q\Phi_{\rm ext} - m\mu_M) > 0$ for $z \ge 1$ and $\mu_M < 1$ (repulsive depletion). Comparing the $O(r_c^2)$ depletion shift $\sim \beta n_1 \beta M_{\rm ext}(q\Phi_{\rm ext} - m\mu_M) r_c^2$ against $2\beta(\Phi - \Phi_{\rm ext})Q_*$ gives relative size $(r_c/\lambda_D)^2 \cdot [\beta q(\Phi - \Phi_{\rm ext})]^{-1}$ (where $\lambda_D^{-2} \sim \beta q^2 n_1$): it is $O((r_c/\lambda_D)^2)$ at $\Phi - \Phi_{\rm ext} \sim 1/(q\beta)$, further suppressed by $(\beta q\delta\Phi_{\rm ext})^{-1}$ at $\Phi - \Phi_{\rm ext} = \delta\Phi_{\rm ext}$, and note that for $q\Phi > m$ the exponential factor $n_1 \sim e^{+\beta(q\Phi - m)}$ drives $\lambda_D$ exponentially small, immediately exiting the probe regime.

**Check 1 table** (mpmath 25 dps, zero warnings; $R_0=1, \Phi_{\rm ext}=1, q=m=1, \delta=0.05$, exact $x_*$ from Eq. (eq:xstar) of arXiv:2611.33415; **per exterior**):

| $D$ | $p\mu_M - 1$ | lin. $\frac{4\delta}{D(D-3)+4}$ | analytic $r_c^2$ coeff | rel err ($r_c=50$) | rel err ($r_c=200$) | rel err ($r_c=800$) | rel err ($r_c=3200$) | Boltz. depl. coeff |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | +0.027737 | +0.025000 | $1.93157\times 10^{-4}$ | $1.90\times 10^{-2}$ | $5.74\times 10^{-3}$ | $1.50\times 10^{-3}$ | $3.80\times 10^{-4}$ | +0.021202 |
| 5 | +0.016671 | +0.014286 | $1.09470\times 10^{-5}$ | $4.34\times 10^{-3}$ | $3.17\times 10^{-4}$ | $2.26\times 10^{-5}$ | $1.59\times 10^{-6}$ | +0.031742 |
| 6 | +0.011109 | +0.009091 | $1.05724\times 10^{-6}$ | $3.16\times 10^{-3}$ | $1.99\times 10^{-4}$ | $1.25\times 10^{-5}$ | $7.81\times 10^{-7}$ | +0.037039 |
| 7 | +0.007968 | +0.006250 | $4.46923\times 10^{-8}$ | $2.63\times 10^{-3}$ | $1.64\times 10^{-4}$ | $1.03\times 10^{-5}$ | $6.42\times 10^{-7}$ | +0.040030 |

---

## 3. Exact Backreacted Constrained Thin-Shell System (All $D \ge 4$)

### 3.1 Junction conditions, tangential pressure $p_s > 0$, and grand-canonical action

Place a static spherical **constrained** shell of worldlines wrapping $S^1_\tau$ at fixed radius $R \ge r_0$ separating an interior RN geometry $(M_{\rm in}, Q_{\rm in})$ from an exterior RN geometry $(M_{\rm out}, Q_{\rm out})$, with $N_+$ particles of charge $+q$ and $N_-$ of charge $-q$ (each of mass $m$). In units of $R^{D-3}$:
$$v = \frac{\mathcal{Q}_{\rm in}}{R^{D-3}}, \quad u_\pm = \frac{\mathcal{Q}_{p,\pm}}{R^{D-3}} \ge 0, \quad q_{\rm out} = v + u_+ - u_-, \quad \tilde M_{\rm in,out} = \frac{M_{\rm in,out}}{R^{D-3}}, \quad w_0 = \sqrt{f_{\rm in}(R)}, \quad w_{\rm out} = \sqrt{f_{\rm out}(R)}.$$
Continuity of the thermal circle gives $\beta_{\rm in} w_0 = \beta w_{\rm out}$. With surface stress tensor $S^\tau{}_\tau = -\sigma$, $S^m{}_n = -p_s\,\delta^m_n$ and $\sigma = \frac{m_{\rm tot}}{\Omega_{D-2}R^{D-2}}$, $m_{\rm tot} = \alpha R^{D-3}(u_+ + u_-)/z$, the $(\tau,\tau)$ Israel junction condition is exact in all $D \ge 4$:
$$w_{\rm out} = w_0 - \frac{u_+ + u_-}{z} \ge 0, \qquad \tilde M_{\rm out} = \frac{1 + q_{\rm out}^2 - w_{\rm out}^2}{2}.$$
The $(m,n)$ Israel junction condition requires a **strictly positive tangential pressure** $p_s > 0$ to hold the shell at fixed radius $R$ against self-repulsion (whose Lagrange multiplier vanishes at fixed $R$, leaving $I_{\rm GC}^{\rm leg}$ exact):
$$8\pi G_D p_s = -\left[\left(\frac{f'_{\rm out}(R)}{2w_{\rm out}} - \frac{f'_{\rm in}(R)}{2w_0}\right) + (D-3)\frac{w_{\rm out} - w_0}{R}\right].$$
Explicitly:
- On `flat + shell` ($w_0 = 1$, $u_+ = u$, $u_- = 0$): $p_s = \frac{(D-3)u^2(1-1/z^2)}{16\pi G_D R w_{\rm out}} > 0$ (matching $-\frac{\partial_R I_{\rm GC}}{(D-2)\Omega_{D-2}\beta w_{\rm out} R^{D-3}}$).
- On Regime III `n-WHc + shell` ($v = 1$, $w_0 = \sqrt{f_0}$, $u = w_{\rm out} = \frac{z}{z+1}\sqrt{f_0}$): $p_s = \frac{D-3}{8\pi G_D R}\bigl(1 + \frac{\sqrt{f_0}}{2}\bigr) > 0$.

Both exact formulas are verified to $< 10^{-13}$ in Check 3 (`tangential_pressure`).

In the canonical action, $+\beta w_{\rm out} m_{\rm tot}$ cancels the GHY jump $\alpha\beta R^{D-3} w_{\rm out}^2 - \alpha\beta_{\rm in} R^{D-3} w_0^2$ at $r = R$ identically, and the Gauss constraint cancels $i q N_{\rm net} A_\tau(R)$. Hence the exact grand-canonical action per leg (divided by $L_R \equiv \alpha\beta R^{D-3}$) is $I_{\rm GC}^{\rm leg}/L_R = -g$, where
$$g = p\,q_{\rm out} - \tilde M_{\rm out} - \frac{w_{\rm out}}{w_0}\,\tilde\epsilon_{\rm neck},$$
with total $n$-boundary action $I_{\rm GC}^{(n)} = I_{\rm core}^{(n)} - n L_R g$ (where $I_{\rm core}^{(n)} = (n-2)S_{\rm BH}(R_0)$ for $n \ge 3$ and $0$ for $n = 1, 2$). Here:
- **Hot flat space ($n=1$):** $v = 0$, $\tilde M_{\rm in} = 0$, $w_0 = 1$, $\tilde\epsilon_{\rm neck} = 0$.
- **Two-boundary constrained wormhole ($n=2$):** $|v| < 1$ (including $v = 0$ Schwarzschild with $\tilde M_{\rm in} > 0$); $\tilde\epsilon_{\rm neck} = \frac{r_0^{D-3}f_{\rm in}(r_0)}{R^{D-3}} = 2(\tilde M_H(r_0) - \tilde M_{\rm in}) \ge \max\bigl(0,\,2(|v| - \tilde M_{\rm in})\bigr)$.
- **Multi-boundary constrained wormhole ($n \ge 3$, core $\Sigma_{g,n}\times S^{D-2}$):** $|v| \le 1$; $\tilde M_{\rm in} = |v|(1 - f_0/2)$ and $\tilde\epsilon_{\rm neck} = |v|f_0 = 2(|v| - \tilde M_{\rm in}) \ge 0$ ($f_0 = f_{\rm in}(R_0) \ge 0$).

For hot flat space ($u_- = 0, u_+ = u$), $g_{\rm flat}(u) = (p - 1/z)u - \frac{1}{2}(1 - 1/z^2)u^2$, maximized at
$$u_* = \frac{z(pz - 1)}{z^2 - 1}, \qquad g_{\rm flat}^* = g_{\rm flat}(u_*) = \frac{(pz - 1)^2}{2(z^2 - 1)}, \qquad w_{\rm out}^* = \frac{z(z - p)}{z^2 - 1}.$$
At $u = u_*$, $\tilde M_{\rm out}/q_{\rm out} = \frac{p + 1/z}{2}$ and the minimum of $f_{\rm out}(y) = 1 - 2\tilde M_{\rm out}y + q_{\rm out}^2 y^2$ occurs at $r_{\min} = (u_*^2/\tilde M_{\rm out})^{1/(D-3)} R$ with $f_{\min} = 1 - (\frac{p+1/z}{2})^2$:
- **Regime I** ($1 < p \le 1 + \frac{z-1}{z^2}$): $u_* \le 1$, $\tilde M_{\rm out} < u_*$, $f_{\min} > 0$ (note $r_{\min} > R$ already lies outside $R$ near $p = 1 + (z-1)/z^2$, where $f_{\min} \sim (z-1)^2$ as $z \to 1^+$).
- **Regime II** ($1 + \frac{z-1}{z^2} < p \le 2 - \frac{1}{z}$): $1 < u_* \le \frac{2z}{z+1}$, $\tilde M_{\rm out} \le u_*$, $f_{\min} = 1 - (\frac{p+1/z}{2})^2 \ge 0$ (at $p = 2 - 1/z$, $f_{\min} = 0$ forms an extremal horizon separating the shell from infinity).
- **Regime III** ($p > 2 - \frac{1}{z}$): $u_* > \frac{2z}{z+1}$ violates $\tilde M_{\rm out} \le q_{\rm out}$, so the flat+shell optimum hits $u_{\max} = \frac{2z}{z+1}$ with $g_{\rm flat}^* = (p-1)\frac{2z}{z+1}$.

### 3.2 Exact No-Wormhole Screening Theorem (Regimes I & II, all $D \ge 4$, all $n \ge 2$)

**Theorem.** *For every $D \ge 4$, $n \ge 2$, $z > 1$, $p \in (1/z,\, 2 - 1/z]$, $v \in [-1,1]$, $\tilde M_{\rm in}$ with $w_0 > 0$ (and $\tilde M_{\rm in} > 0$ when $v = 0$), $\tilde\epsilon_{\rm neck} \ge \max(0,\,2(|v|-\tilde M_{\rm in}))$, and $u_\pm \ge 0$ with $w_{\rm out} = w_0 - (u_+ + u_-)/z \ge 0$,*
$$g < g_{\rm flat}^* = \frac{(pz - 1)^2}{2(z^2 - 1)}.$$
*(Since $I_{\rm core}^{(n)} = (n-2)S_{\rm BH}(R_0) \ge 0$ for $n \ge 3$, adding the core only strengthens the suppression.)*

**Proof.** Let $s = 1 - |v| \in [0,1]$, so $2(|v| - \tilde M_{\rm in}) = w_0^2 - s^2$. Subtracting $g_{\rm flat}(q_{\rm out}) = pq_{\rm out} - \frac{1}{2}[1 + q_{\rm out}^2 - (1 - q_{\rm out}/z)^2] \le g_{\rm flat}^*$:
$$g - g_{\rm flat}(q_{\rm out}) \le \frac{1}{2}\!\left[w_{\rm out}^2 - \left(1 - \frac{q_{\rm out}}{z}\right)^2\right] - \frac{w_{\rm out}}{w_0}\max\!\bigl(0,\, w_0^2 - s^2\bigr).$$
Set $d \equiv w_{\rm out} - (1 - q_{\rm out}/z) = w_0 - 1 + \frac{v - 2u_-}{z} \le w_0 - (1 - |v|/z) \equiv d_+$.
- *Case 1 ($d \le 0$):* Then $0 \le w_{\rm out} \le 1 - q_{\rm out}/z$, so both terms on the RHS are $\le 0$. For $v = 0, \tilde M_{\rm in} > 0$: $w_0 < 1 = s$ so $d \le w_0 - 1 < 0$, making the inequality strict (since equality in the first term forces $w_{\rm out} = 0, q_{\rm out} = z$, and $g_{\rm flat}(z) < g_{\rm flat}(u_*)$ because $p \le 2 - 1/z < z$). For $v \neq 0$: equality requires $d = 0$ (hence $d_+ \ge 0$, so $w_0 \ge 1 - |v|/z > s$) and thus $w_{\rm out} = 0$, $q_{\rm out} = z$, again giving $g_{\rm flat}(z) < g_{\rm flat}(u_*)$.
- *Case 2 ($d > 0$):* Then $v \neq 0$ (since $v=0$ has $d \le w_0 - 1 < 0$) and $d_+ \ge d > 0$, so $w_0 - s = (1 - 1/z)|v| + d_+ > d > 0$, and
  $$\mathrm{RHS} = w_{\rm out} d - \frac{1}{2}d^2 - w_{\rm out}(w_0 - s)\!\left(1 + \frac{s}{w_0}\right) \le -\frac{1}{2}d^2 - w_{\rm out}\!\left(1 - \frac{1}{z}\right)|v| < 0.$$
In all cases $g < g_{\rm flat}^*$. $\square$

Verified numerically on 100,000 random $v \neq 0$ points ($\max(g - g_{\rm flat}^*) = -2.848\times 10^{-4} < 0$) and 20,000 $v = 0$ Schwarzschild 2-WH points ($\max = -2.696\times 10^{-4} < 0$). Dynamic programming in Check 3 confirms that 1-boundary multi-shell configurations obey $\min(\tilde M - q_{\rm out}) = -\frac{z-1}{2(z+1)}$ to $< 3.4\times 10^{-7}$ across $z \in [1.01, 5.0]$.

**Consequence in Regimes I & II:** At fixed $Q_{\rm in} \ll r_c^{D-3}$, expanding around $(v,\tilde M_{\rm in}) = (0,0)$ yields
$$I_{\rm GC}^{\rm leg} - I_{\rm GC}^{\rm ball} = \alpha\beta_{\rm eff}\!\left(\tilde M_{\rm in} + \tilde\epsilon_{\rm neck} - \frac{1}{z} v\right) R^{D-3} + O\!\left(\frac{\mathcal{Q}_{\rm in}^2}{r_c^{D-3}}\right), \qquad \beta_{\rm eff} = \beta\frac{z(z-p)}{z^2-1} > 0, \quad \Phi_{\rm eff}^{\rm phys} = \frac{\Phi_{\rm ext}}{z} < \Phi_{\rm ext}.$$
Every $Q_{\rm in} \neq 0$ constrained wormhole is suppressed by at least $e^{-n\beta_{\rm eff}(\Phi_{\rm ext}|Q_{\rm in}| - \Phi_{\rm eff}^{\rm phys} Q_{\rm in})}$, eliminating the $\log\kappa_2^{\rm IR} \sim (\beta/\lpl)^{(D-1)(D-2)/2}$ violation and restoring $\kappa_1\kappa_3 \ge \kappa_2(\kappa_2 - \kappa_1^2)$.

### 3.3 Regime III ($p > 2 - 1/z$, $z > 1$): `I_core` scaling, cutoff dichotomy, and $\det H_2^{(0)} < 0$

In Regime III, `flat + shell` saturates $\tilde M_{\rm out} = q_{\rm out}$ at $u_{\max} = \frac{2z}{z+1}$, giving $g_{\rm flat}^* = (p-1)\frac{2z}{z+1}$. For an $n$-boundary ($n \ge 3$) constrained wormhole with hyperbolic core $\Sigma_{0,n} \times S^{D-2}$, shell at $R = R_0 = r_c$ ($v = 1$, $\tilde M_{\rm in} = 1 - f_0/2$, $w_0 = \sqrt{f_0}$, $\tilde\epsilon_{\rm neck} = f_0$), imposing $\tilde M_{\rm out} = q_{\rm out}$ yields (for all $D \ge 4$):
$$u = \frac{z}{z+1}\sqrt{f_0}, \qquad \frac{\beta_{\rm in}}{\beta} = \frac{w_{\rm out}}{w_0} = \frac{z}{z+1}, \qquad g_{n\text{-WHc}}(f_0) = (p-1)\!\left(1 + \frac{z}{z+1}\sqrt{f_0}\right) - \frac{z}{z+1} f_0.$$
Maximizing $g_{n\text{-WHc}}(f_0)$ alone gives $\sqrt{f_0^*} = \frac{p-1}{2}$ ($f_0^* = (p-1)^2/4$) and $g_{n\text{-WHc}}^* = (p-1) + \frac{z}{4(z+1)}(p-1)^2$, which exceeds $g_{\rm flat}^*$ iff $p > 5 - 4/z$.

**Crucial inclusion of the hyperbolic-core Euler term $I_{\rm core}$:** By arXiv:2611.33415 Eq. (eq:os-multi-action), in units of $L \equiv \alpha\beta R_0^{D-3}$ and $\rho \equiv R_0/\beta$:
$$I_{\rm core}^{(n)} = (n - 2)\,S_{\rm BH}(R_0) = c_n L, \qquad c_n \equiv (n - 2)\,\frac{2\pi}{D - 2}\,\rho, \qquad \log\kappa_n \simeq \bigl(n g_n(f_0) - c_n\bigr) L.$$
1. **Large-box limit ($\rho = R_0/\beta \gg n$ at fixed $\beta$):** $c_n \propto \rho \to \infty$ kills all $n \ge 3$ wormholes (verified at $\rho = 30$ and $\rho = 100$ for all rows in Check 4).
2. **Fixed $\rho = R_0/\beta = O(1)$ as $\beta/\lpl \to \infty$ (shell-radius cutoff $R \le r_c$, vacuum RN for $r > R$ with $1 - (\tilde M_{\rm out}/q_{\rm out})^2 = \epsilon_{\rm uv}$):**
   - Gauss–Bonnet positive area ($a^2 A_{\rm core} = 2\pi(n-2) - n\frac{D-1}{2}\frac{\beta_{\rm in} f_0}{R_0} > 0$) requires $\rho > \frac{n}{n-2}\frac{(D-1)z f_0}{4\pi(z+1)}$.
   - Beating $n=1$ ($\kappa_n > \kappa_1^n$) requires $\rho < \frac{n}{n-2}\frac{D-2}{2\pi}[g_n(f_0) - g_1]$.
   - At $f_0 = f_0^* = (p-1)^2/4$, combining both inequalities requires (with $\frac{n}{n-2}$ canceling):
     $$p > \frac{(9D - 19)z - 8(D - 2)}{(D - 3)z} \qquad (= 17 - 16/z \text{ in } D = 4).$$
   - Defining $g_{n,\rm eff} \equiv g_n(f_0) - c_n/n$, the $3\times 3$ Hamburger determinant $\det H_2^{(0)} = \kappa_2(\kappa_4 + 2\kappa_2^2) - \kappa_3^2$ is asymptotically $-e^{(6g_3 - 2c_3)L} < 0$ whenever **both** $g_3(f_0) > g_2$ (canceling $c_4 = 2c_3$ in $\kappa_2\kappa_4/\kappa_3^2$) **and** $g_{3,\rm eff} > g_2$ (so $\kappa_3^2 > 2\kappa_2^3$).

Check 4 verifies four fully valid fixed-$\rho$ cases where Gauss–Bonnet holds for $n=3,4$, the exact $\Sigma_{0,3}$ (right-angled hexagon / triangle) and $\Sigma_{0,4}$ (symmetric right-angled 8-gon / 4-gon) hyperbolic embeddings succeed, $\kappa_3 > \kappa_1^3$, and $\det H_2^{(0)} < 0$ (checked at 120 dps via direct cofactor expansion; note $b_i/\beta = O(1)$ while $b_c/\beta \propto (\lpl/\beta)^{(D-2)/D} \to 0$ as $\beta/\lpl \to \infty$):

| Case | $D$ | $z$ | $p$ | $p_{\rm thr}^*$ | $f_0$ | $\rho$ | core | $g_1$ | $g_2$ | $g_3^{\rm raw}$ | $c_3$ | $g_{3,\rm eff}$ | $g_{4,\rm eff}$ | $\epsilon_{\rm uv}=10^{-6}$ err | $L$ | $\mathrm{sgn}(H_1^{(1)})$ | $\log_{10}(-\det H_2^{(0)})$ |
|:---|---:|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| `D4_z110_eq_redf0` | 4 | 1.10 | 2.0 | 2.455 | 0.0801 | 0.0365 | eq. | 1.0476 | 1.0630 | 1.1063 | 0.1147 | 1.0681 | 1.0490 | $1.98\times 10^{-6}$ | 655.8 | $-$ | $+1825.2$ |
| `D4_circ_f0star` | 4 | 2.00 | 10.0 | 9.000 | 20.25 | 9.85 | circ. | 12.0000 | 12.0000 | 22.5000 | 30.9447 | 12.1851 | 7.0277 | $3.00\times 10^{-6}$ | 36.0 | $+$ | $+1143.6$ |
| `D5_circ_f0star` | 5 | 2.00 | 10.0 | 7.000 | 20.25 | 13.97 | circ. | 12.0000 | 12.0000 | 22.5000 | 29.2587 | 12.7471 | 7.8707 | $3.00\times 10^{-6}$ | 10.0 | $+$ | $+332.2$ |
| `D6_circ_f0star` | 6 | 2.00 | 10.0 | 6.333 | 20.25 | 18.08 | circ. | 12.0000 | 12.0000 | 22.5000 | 28.4000 | 13.0333 | 8.3000 | $3.00\times 10^{-6}$ | 10.0 | $+$ | $+339.6$ |

*(For the three circular $f_0^*$ cases, $M_{\rm in} = (1 - f_0^*/2)Q_{\rm in} = -9.125 Q_{\rm in} < 0$ is allowed by arXiv:2611.33415 Sec. 3.2; the equidistant case `D4_z110_eq_redf0` has $M_{\rm in} = +0.960 Q_{\rm in} > 0$. The naive small-$\delta$ claim $\delta > 4\epsilon_z$ at $f_0^*$ fails exact $\Sigma_{0,3}$ embedding once $I_{\rm core}$ is included. In all 4 rows, $\rho = 30$ and $\rho = 100$ kill $n \ge 3$.)*

**Cutoff dichotomy (box cutoff):** If instead the entire exterior throat must lie inside $r_c$ ($R \le r_c$ and $\mathcal{Q}_{\rm out}^{1/(D-3)} \le r_c$), then maximizing $g R^{D-3}$ rescales $g$ by $1/\max(1, q_{\rm out})$. Check 4b verifies across $D = 4, 5, 6, 7$, $z \in [1.01, 5.0]$, $p \in [1.5, 10.0]$ that $\max(g_{\rm 3WHc}^{\rm box} - g_{\rm flat}^{\rm box}) = -3.38\times 10^{-5} < 0$ (even before subtracting the nonnegative $I_{\rm core}$!).

---

## 4. Marginal Extremal Particle ($z = 1$)

For a pressureless $z = 1$ dust shell, $\tilde M_{\rm out} = q_{\rm out} = 1$, $w_{\rm out} = 0$ ($\beta_{\rm eff} = 0$), and every interior charge $v \in [0, 1]$ with $u = 1 - v$ yields $g = p - 1$ (degenerate Majumdar–Papapetrou limit).

If finite-temperature or quantum effects leave a small positive excess $(\Phi_{\rm eff}^{\rm phys} - \Phi_{\rm ext})/\Phi_{\rm ext} = c(\lpl/\beta_{\rm eff})^\alpha$ ($\alpha \in [0,1]$, $c > 0$), Eqs. (eq:cutoff-x)–(eq:Ic) of arXiv:2611.33415 near $x = 1 + \varepsilon$ ($\varepsilon \ll 1$) give
$$\frac{R_{0,*}}{\lpl} \propto \left(\frac{\beta_{\rm eff}}{\lpl}\right)^{\frac{D(2-\alpha)}{4}}, \qquad \varepsilon \propto \left(\frac{\beta_{\rm eff}}{\lpl}\right)^{-\alpha} \ll 1, \qquad \log\!\left(\frac{\kappa_2^{\rm IR}}{Z_{\rm flat}^2}\right)_{\rm cl} \propto \left(\frac{\beta_{\rm eff}}{\lpl}\right)^{\gamma_2(D,\alpha)},$$
where $\gamma_2(D,\alpha) = 1 - \alpha + \frac{D(D-3)(2-\alpha)}{4}$. Comparing this **classical saddle exponent** against $\log(\kappa_1/Z_{\rm flat}) \sim (\beta_{\rm eff}/\lpl)^{D-2}$ gives the crossover $\alpha_c(D) = \frac{2(D-2)(D-3)}{D^2 - 3D + 4}$.

**Thermal-radiation caveat (one-loop factor $\log Z_m$):** Since $b = \beta_{\rm eff}\sqrt{f(r_0)} \propto \beta_{\rm eff}\varepsilon^{1/2}$ at small $\varepsilon$, Eq. (eq:thermal-logZ) of arXiv:2611.33415 gives
$$\log Z_m \sim \left(\frac{R_{0,*}}{b}\right)^{D-1} \propto \left(\frac{\beta_{\rm eff}}{\lpl}\right)^{\gamma_{\rm rad}(D,\alpha)}, \qquad \gamma_{\rm rad}(D,\alpha) = \frac{(D-1)(D-2)(2-\alpha)}{4} = \gamma_2(D,\alpha) + \frac{\alpha}{2}.$$
Hence at fixed $K_c$ and $\alpha > 0$, $\log Z_m / \Delta I_c \propto K_c^{-D} \varepsilon^{-1/2} \to +\infty$, invalidating the neglect of radiation backreaction unless $K_c$ is scaled up as $K_c \sim \varepsilon^{-1/(2D)}$ (which lowers the classical exponent by $-(D-3)\alpha/4$). Moreover, at $\alpha = 1$ (shift $c_T/(q\beta_{\rm eff})$), the three-boundary saddle radius $R_{0,*}^{3\text{-bdry}} = \frac{3(D-3)c_T}{2\pi e_D}\lpl$ is Planckian unless $c_T/e_D \gg 1$.

**Check 5 table** (exact saddle slopes over $\beta_{\rm eff}/\lpl = 10^8 \to 10^{10}$, $K_c = 10$, $c = 0.1$):

| $D$ | $D-2$ | $\alpha_c(D)$ | $\gamma_2(\alpha=0)$ | $\gamma_2(\alpha=0.5)$ | $\gamma_2(\alpha=1.0)$ | $\gamma_{\rm rad}(\alpha=1.0)$ | $\log_{10}(\frac{(R_0/b_c)^{D-1}}{\log\kappa_2})$ at $10^{10}$ ($\alpha=1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 0.5000 | 3.0000 (3) | 2.0000 (2) | 1.0000 (1) | 1.5000 (1.5) | $+2.60$ |
| 5 | 3 | 0.8571 | 6.0000 (6) | 4.2500 (4.25) | 2.5000 (2.5) | 3.0000 (3.0) | $+1.74$ |
| 6 | 4 | 1.0909 | 10.0000 (10) | 7.2500 (7.25) | 4.5000 (4.5) | 5.0000 (5.0) | $+0.84$ |
| 7 | 5 | 1.2500 | 15.0000 (15) | 11.0000 (11) | 7.0000 (7) | 7.5000 (7.5) | $-0.08$ |

*(For $D=7, K_c=10$, the conservative proxy $(R_0/b_c)^{D-1}/\log\kappa_2$ with $b_c = \Omega_{D-2} b$ — smaller than $(R_0/b)^{D-1}/\Delta I_c$ by $\Omega_{D-2}^{D-1}$ — is still $10^{-0.08}$ at $10^{10}$ and grows as $(\beta_{\rm eff}/\lpl)^{+0.5}$.)*

---

## 5. Higher Hankel Matrices: Two-Boundary Truncation vs. Genus-0 Tower

### 5.1 Two-boundary truncation fails Stieltjes positivity at finite $N$

For $\kappa_1 = 1$, $\kappa_2 = \epsilon \in (0,1)$, $\kappa_{n\ge 3} = 0$ ($Z \sim \mathcal{N}(1,\epsilon)$), the monic orthogonal polynomials are $\epsilon^{n/2}\mathrm{He}_n((z-1)/\sqrt{\epsilon})$. By Gauss–Hermite quadrature (exact on degrees $\le 2N+1$), $\mathbb{E}[Zp(Z)^2] = \sum_{a=0}^N w_a z_a p(z_a)^2$ with $w_a > 0$ and smallest node $z_0 = 1 - \sqrt{\epsilon}\,\xi_{\max}^{(N+1)}$. Testing $p_N(z) = \prod_{a=1}^N (z - z_a)$ gives:
$$H_N^{(1)} \succeq 0 \iff \xi_{\max}^{(N+1)} \le \epsilon^{-1/2}, \qquad H_N^{(1)} \succ 0 \iff \xi_{\max}^{(N+1)} < \epsilon^{-1/2}.$$
Hence Stieltjes positivity fails at finite $N \sim 1/(4\epsilon)$ for every $\epsilon > 0$, even though $H_N^{(0)} \succ 0$ for all $N$ and $\kappa_1\kappa_3 \ge \kappa_2(\kappa_2 - \kappa_1^2)$ passes. Verified identically at 80 and 120 dps in Check 6a ($\epsilon = 0.50, 0.25, 0.20, 0.15, 0.10, 0.08, 0.06 \implies$ first negative $\det H_N^{(1)}$ at $N = 2, 3, 3, 4, 5, 6, 7$).

### 5.2 Truncated small-BH genus-0 tower vs. unbounded $Q$ divergence

In arXiv:2611.33415 Eqs. (eq:os-2bdry-action)–(eq:os-multi-action), defining $\delta I_c(Q) = \frac{(D-2)\zeta_c^2}{16\pi G_D\Omega_{D-2}\beta_{\rm eff} R_0^{D-1}}$, $d_Q = e^{2S_{\rm BH}(Q)}$, and
$$z_Q = \exp\!\bigl[-\beta_{\rm eff}(\Phi_{\rm ext}|Q| - \Phi_{\rm eff}^{\rm phys} Q) - S_{\rm BH}(Q) - \delta I_c(Q)\bigr] > 0,$$
(note the sign-general combination $\Phi_{\rm ext}|Q| - \Phi_{\rm eff}^{\rm phys} Q$ for $Q \gtrless 0$), the leading genus-0 equal-charge cumulants in Regimes I & II match $\kappa_n \simeq c_0\,\delta_{n,1} + \sum_Q d_Q z_Q^n$ **subject to three caveats**:
1. **Unbounded $Q$ sum diverges ($c_0 = -\infty$):** Since $S_{\rm BH}(Q) \propto |Q|^{(D-2)/(D-3)}$ beats $\delta I_c(Q) \propto |Q|^{1+2/(D(D-2))}$ for all $D \ge 4$, the $n=1$ term $d_Q z_Q = \exp[+S_{\rm BH} - \beta_{\rm eff}(\Phi_{\rm ext}|Q| - \Phi_{\rm eff}^{\rm phys} Q) - \delta I_c]$ diverges as $|Q| \to \infty$ (Check 6c at $D=4, G_4 = 1/(8\pi), \beta_{\rm eff}=100, K_c=10, \Phi_{\rm eff}=0.5\Phi_{\rm ext}$: $\log(d_Q z_Q) = +1.79\times 10^5$ at $Q=1000$ and $+5.90\times 10^6$ at $Q=5000$, while $\log(d_Q z_Q^2) = -1.42\times 10^5, -7.10\times 10^5$). Thus the unbounded $Q$ sum is **not** compound-Poisson with $c_0 \ge 0$; indeed a negative $c_0$ yields negative support and violates Stieltjes PSD (Check 6c: $\kappa_1 = 1, d = 2, z = 0.8 \implies c_0 = -0.6$ gives $\det H_2^{(1)} = -5.067 < 0$).
2. **Valid truncated small-BH sector ($0 < |Q| \le Q_{\max}$ with $\beta_{\rm eff} > \beta_{\min}(Q)$):** Here each real small-BH saddle $r_s \in (R_0, r_\star)$ strictly minimizes $\beta_{\rm eff} E(r_+, Q) - S_{\rm BH}(r_+)$ below $\beta_{\rm eff} E_{\rm ext}(Q) - S_{\rm BH}(R_0)$, so $Z_{\rm 1\text{-}bdry}(\beta_{\rm eff}, Q) e^{\beta_{\rm eff}\Phi_{\rm eff}^{\rm phys} Q} > d_Q z_Q$ term by term, guaranteeing $c_0 = 1 + \sum_{0<|Q|\le Q_{\max}}(w_{1,Q} - d_Q z_Q) \ge 1 > 0$. This truncated sequence is the exact cumulant sequence of the nonnegative shifted compound-Poisson variable $Z = c_0 + \sum_{0<|Q|\le Q_{\max}} z_Q N_Q$ ($N_Q \sim \mathrm{Poisson}(d_Q)$), so $H_N^{(0)} \succeq 0$ and $H_N^{(1)} \succeq 0$ for all $N \ge 0$. Verified directly in Check 6b for all 108 charges $|Q| \le 54$ ($D=4, \beta_{\rm eff}=100, K_c=10, \Phi_{\rm eff}=0.5\Phi_{\rm ext}$) at 2200 dps: $c_0 \ge 1$, $\min_{N\le 7}\det H_N^{(0)} = 2.39\times 10^{-1709} > 0$, $\min_{N\le 6}\det H_N^{(1)} = 4.04\times 10^{-1283} > 0$.
3. **Subleading $O(y^2)$ and prefactor omissions:** Defining $Z \equiv \zeta_c^2/(\Omega_{D-2}^2\beta_{\rm eff}^2 R_0^{2D-4})$ and expanding in $y = x^{D-3} - 1$ gives $(D-1)[\frac{I_2(\zeta_c)}{2\beta_{\rm eff} E_{\rm ext}} - 1] = (D-3)y + y^2 + O(y^3)$, whereas $(D-1)\frac{Z}{2} = (D-3)y + \frac{D+1}{2}y^2 + O(y^3)$ (coefficient $1$ vs $\frac{D+1}{2} \ge \frac{5}{2}$), leaving a positive shift $\delta\kappa_2 > 0$ on $n=2$ relative to $d_Q z_Q^2$. One-loop factors $P_n(Q)$ and Weil–Petersson volumes $V_{0,n}$ ($n \ge 4$) are also omitted.

---

## 6. Self-Consistent $D = 4$ Einstein–Maxwell–Dirac ODE Check

With $8\pi G_4 = 1$ ($\Phi_{\rm ext} = \sqrt{2}$), $\dd s^2 = \beta^2 \tilde N^2 f\,\dd\tau^2 + f^{-1}\dd r^2 + r^2\dd\Omega_2^2$, $f = 1 - 2m/r$, $A = i\beta\Psi\,\dd\tau$, and a $T=0$ Dirac Fermi gas ($g_s = 2$) at $\mu = q\Psi/(\tilde N\sqrt{f})$:
$$m' = \tfrac{1}{2}r^2(\rho + \tfrac{1}{2}E^2), \qquad \frac{\tilde N'}{\tilde N} = \frac{r(\rho+P)}{2f}, \qquad \Psi' = \tilde N E, \qquad Q' = 4\pi r^2 \frac{qn}{\sqrt{f}}, \qquad E = \frac{Q}{4\pi r^2}.$$
Check 7 integrates outward (DOP853, `rtol=1e-11, atol=1e-13`) from $r_1 = r_c - 2$ with flat interior ($m=Q=0$, $z=2$, $q=1$) and $\mu(r_1) = m_{\rm part}(1+\epsilon)$: at $r_c = 50$, $\epsilon = 0.05, 0.20, 0.50$ give $f_{\rm end} = 0.9725, 0.7413, 0.0000$ and $\Phi_{\rm phys}/\Phi_{\rm ext} = 0.5253, 0.5977, 0.6533$; at $r_c = 200$, $f_{\rm end} = 0.8880, 0.1198, 0.0000$ and $\Phi_{\rm phys}/\Phi_{\rm ext} = 0.5248, 0.5735, 0.5581$. Thus an $O(1)$-density layer hits a horizon as $r_c$ grows; a smooth horizonless $r_c \to \infty$ limit requires the dilute dust scaling ($\mu - m \sim r_c^{-4/3}$, $n \sim r_c^{-2}$, $P/\rho \to 0$).

---

## 7. Scope, Weakest Steps, and Open Pieces

- **Scope & approximations:** Static, spherically symmetric **constrained** thin shells (supported at fixed $R$ by positive tangential pressure $p_s > 0$) plus the $D=4$ $T=0$ Dirac ODE check, equal interior charges across boundaries, UV cutoff $\zeta \ge \zeta_c(Q)$ (and $b_{\min} \ge b_c$), and vacuum Picard–Lefschetz contour excluding large real single-boundary black holes ($r_+ \sim r_c$).
- **Still open:**
  1. Perturbative stability (radial and non-spherical) of the combined constraint-brane + constrained-shell system (especially Regime III $n \ge 3$ circular cores).
  2. Unequal-charge non-spherically symmetric wormholes $\kappa_n^{\rm uneq}$, higher-genus cores ($g \ge 1$), Weil–Petersson volumes $V_{0,n}$ ($n \ge 4$), one-loop determinants $P_n(Q)$, and UV contributions $\zeta < \zeta_c$.
  3. Full interacting charged-scalar ($\lambda|\phi|^4$) or finite-$T$ Dirac fluid backreaction without an IR cutoff $r_c$, and the exact sign/size of residual $\Phi_{\rm eff}^{\rm phys} - \Phi_{\rm ext}$ at $z = 1$.
  4. Handling the large-$Q$ ($\beta_{\rm eff} < \beta_{\min}(Q)$) sector in the compound-Poisson analysis, the subleading $O(y^2)$ difference between $n=2$ and $n\ge 3$, discrete shell-charge quantization ($q = ke, k \ge 2$), and redoing Picard–Lefschetz with the backreacting shell.
- **Weakest step:** Modeling winding charged worldlines as a static spherically symmetric constrained thin shell (with tangential pressure $p_s > 0$, equal interior charges across legs, and vacuum Picard–Lefschetz exclusion of large real BHs), and in Regime III restricting to fixed $\rho = R_0/\beta$ with shell-radius cutoff $R \le r_c$ permitting a near-extremal exterior dip regulated by $\epsilon_{\rm uv} = (b_c/\beta)^2$.

---

## 8. Reproduction Command and Files

- [verify_pc005386.py](file://verify_pc005386.py) — self-contained single-threaded verification suite (`numpy`, `scipy`, `mpmath`).
- [results.json](file://results.json) — structured outputs of Checks 1–7.
- [solution.md](file://solution.md) — this derivation.

Reproduce (~35 s on 1 CPU):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=./.tmp/PC-005386 \
  python3 ./submission/PC-005386/verify_pc005386.py
```

---

## 9. Opened Sources

- Gabriele Di Ubaldo, Luca V. Iliesiu, and Dawid Maskalaniec, *An Argument for the Weak Gravity Conjecture from Constrained Wormholes*, arXiv:2611.33415 (source `draft_v2.tex` opened and read: Secs. 1, 3, 4.3, 5, 6; Appendices B, C, D, F; `Biblio.bib` entries for 2605.05305, 2605.05336, 2609.16113, 2609.32063, 2611.25026).
- Aidan Herderschee and Grant N. Remmen, *The Magnetic Weak Gravity Conjecture from the Gravitational Path Integral*, arXiv:2612.02568 (source `main.tex` opened and read: Abstract, Secs. 1–3, 6, 7).
- Abstracts fetched from arXiv to confirm scope of related 2026 work: arXiv:2605.05305, arXiv:2605.05336, arXiv:2609.32063.
