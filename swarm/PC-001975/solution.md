# PC-001975 — S-Matrix Bootstrap Bounds on the Light Hadron Mass and Spin Spectrum of Planar Confining Gauge Theories

## Summary and Scope

This deliverable extends planar four-point scalar S-matrix bootstrap spectrum bounds from massless external states (Berman, [arXiv:2410.01914](https://arxiv.org/abs/2410.01914); Berman & Geiser, [arXiv:2412.17902](https://arxiv.org/abs/2412.17902)) to **equal-mass external scalars** ($s+t+u=4m^2$, $m>0$), combining:

1. **Analytic track** ([analytic_bounds.py](file://analytic_bounds.py), outputs in [analytic_results.json](file://analytic_results.json)):
   - **Lemma 1 (analytic proof of $f_{j;k,q}^{(d)}(x_0)=0$):** Proves in closed form (for all $d>3$, all even $j\le k$, all $0\le q\le k$, and arbitrary shift $x_0\in\mathbb{C}$) the vanishing of the crossing-defect coefficients that `2412.17902` §3.1.3 left unproved analytically, and extends it to massive kinematics ($x_0(s)=\frac{s-\sigma}{s-4m^2}$, $\sigma=\frac{4}{3}m^2$).
   - **Proposition 1 (refutation of `2412.17902` eq. (3.23)):** Explicitly demonstrates on the Type II closed superstring amplitude $A_{\rm CSS}$ ($m_1^2=1$, $q=4$) that $\lim_{k\to\infty} m_1^{2(k+1)} b_{1;k,4}=1$, $\lim_{k\to\infty} m_1^{2(k+1)} b_{1;k,k-4}=\frac{1}{2}$, hence $\lim_{k\to\infty} m_1^{2(k+1)}\Delta b_{1;k,4}=-\frac{1}{2}\neq 0$. The failure arises from exchanging $\lim_{k\to\infty}$ with the UV pole sum when $\alpha(\mu_q^2)=q$.
   - **Theorem 1 (massive $su$-SSC and $su$-SMC):** Extends `2410.01914` and `2412.17902` §2 to massive planar mesons ($s+t+u=4m_\pi^2$), handling sub-threshold bound states explicitly (including the fact that unsubtracted sub-threshold poles $0<m_p\le 2m_\pi$ with $J_p\le \mathcal{J}_n$, e.g. a bound-state $\rho$ at $\alpha=1$, remain non-negative at $s_0=0$ for all $q\ge \mathcal{J}_n$), proving $s_0=0$ is strictly the strongest shift among $s_0\ge 0$, proving non-saturation for infinite spin towers, and testing against PDG light-meson masses and the `2610.31578` eq. (116) kink trajectory.
   - **Theorem 2 (repaired massive $stu$-SSC and $stu$-SMC):** Replaces the faulty eq. (3.23) limit with an unconditional **Cauchy–Hadamard + Pringsheim + Jensen concavity theorem** on the convergence radii $R_q$ of $G_{n,q}(\tilde{u})=\sum_{r\ge r_0} b_{n;q+r,r}\tilde{u}^r$, proves $R_q \le \mu_{2\lceil q/2\rceil}^2-\sigma$ unconditionally, states the exact Regge hypothesis ($\alpha(t)<q$ for $t<\mu_q^2$) giving $R_q=\mu_q^2-\sigma$, handles the sub-threshold glueball poles ($0^{++}$ at $m^2=1<\sigma$, $2^{++}$ at $m^2=2.241\in(\sigma,4)$, $0^{++*}$ at $m^2=3.62$), and evaluates bounds on the large-$N$ lattice glueball spectrum (`2610.31578` eq. (80)).

2. **Numerical dual/primal LP bootstrap track** ([glueball_dual_lp.py](file://glueball_dual_lp.py) + fixed-$b$ stability check [glueball_b200_verify.py](file://glueball_b200_verify.py); outputs in [glueball_lp_results.json](file://glueball_lp_results.json) and [glueball_b200_check.json](file://glueball_b200_check.json)):
   - Exact rational null-constraint basis of `2610.31578` App. F eqs. (138)–(139), 45-digit `mpmath` QR column preconditioning (exact Legendre recurrence for all $J\le 300$, Debye asymptotics only for $J>300$ and $J\sqrt{y}\ge 120$), HiGHS primal simplex column generation (= dual cutting-plane LP) with $b\le 200$ fixed-impact-parameter columns directly in `build_master_pts()`, and independent 45-digit out-of-sample positivity verification over an offset 21-point `frac` grid, ALL even $J\in[2,200]$ (plus $[220,260,350,600]$), $J\le 10^5$, $z\le 10^{10}$, fixed impact parameter $b=2J/\sqrt{z}\in[0.05,200]$, and sub-threshold poles $(1,0)$ and $(2.241,2)$.
   - Benchmarks reproducing `2610.31578` Fig. 10 (plateau $0.174453$ at $n_{\max}=12$, $0.174331$ at $n_{\max}=14$; without $2^{++*}$: $0.048460$ at $n_{\max}=12$, $0.046314$ at $n_{\max}=13$, both `cert1e-5=True`, approaching the fixed-$\Lambda^2=8.66$ extrapolation $0.041\pm 0.003$ after eq. (90)) and Table 3 ($\min\tilde{g}_3 = -8.1875$ at $m^2/\Lambda^2=0.25$, $\tilde{g}_4=0.780$ vs Table 3's $-8.19$).
   - **Spin-resolved bounds treating the lightest spin-$6^{++}$ glueball mass $m_{6^{++}}^2$ as an unknown** (allowing arbitrary unknown $J=2,4$ states above threshold $4m_{0^{++}}^2$ or above $m_{4^{++}}^2$ — without forbidding $2^{++*}$ or $4^{++*}$), tightening the analytic bound $m_{6^{++}}^2\le 20.00\pm 1.04$ down to $m_{6^{++}}^2 < 7.50\text{–}15.00\,m_{0^{++}}^2$ depending on $\tilde{g}_{4^{++}}^2$.
   - **Spin-$2^{++}$ gap scan without $2^{++*}$ or $4^{++}$ input:** confirming (with fixed-$b$ up to $b=200$) that a single $J=2\le\alpha=2$ pole can be completed at large $\Lambda^2$ with $\tilde{g}_{2^{++}}^2$ near the crossed-pole scale $K_{2.1}(2.241,2)/(\Delta a_2(2.1)/g_2^2)=0.1614$.

**Recommended status:** `partial` (rigorous analytic extension for massive $su$/$stu$ spectra and certified numerical spin-resolved bounds on unknown $m_{6^{++}}^2$ given $\tilde{g}_{4^{++}}^2$ are established; however, (i) the massive $stu$-SMC for physical masses $\mu_j$ requires the explicit Regge hypothesis $\alpha(t)<q$ below $\mu_q^2$, (ii) without a coupling lower bound, $m_{2^{++}}^2$ and $m_{4^{++}}^2$ alone remain unbounded above at $\alpha=2$ because scalars decouple and $J\le 2$ exchanges can be completed as $\Lambda\to\infty$, and (iii) double-precision HiGHS reaches $n_{\max}=12\text{–}14$ rather than 110-digit SDPB at $n_{\max}=16\text{–}22$).

---

## Exact Reproduction Commands

All runs obey `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2`, $<4$ GB RAM, no GPU:

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-001975/analytic_bounds.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u submission/PC-001975/glueball_dual_lp.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u submission/PC-001975/glueball_b200_verify.py
```

Measured wall times: `analytic_bounds.py` ~3 s; `glueball_dual_lp.py` 1085.9 s (18m 06s); `glueball_b200_verify.py` ~373 s (6m 13s). Both `glueball_dual_lp.py` and `glueball_b200_verify.py` include $b\le 200$ in `build_master_pts()`, the exact $J>300$ guard on the Debye `log_Ps` branch, global OOS re-scanning (`in_A` separated from `seen`, triggered when `not viols or min_v > -1e-3`), and 45-digit offset `J<=200` + `b<=200` verification, and agree to $\le 7.3\times 10^{-8}$ (bit-for-bit on 21/24 shared cases; `A2_g2_Lam4_12.0` shifts by $7.27\times 10^{-8}$ with `oos=-1.5e-14` vs `-1.2e-12`) across `glueball_lp_results.json` and `glueball_b200_check.json`.

---

## Track 1: Analytic Bounds and Proofs

### Conventions and Physical Residue Positivity

We consider planar four-point scattering of identical scalars of mass $m>0$ in $d>3$ spacetime dimensions, with $s+t+u=4m^2$ and $\sigma=\frac{4}{3}m^2$. At weak coupling below a cutoff $\Lambda\le\infty$, the amplitude is meromorphic with isolated simple poles at $0\le m_0<m_1<\dots<\Lambda$ and finite maximum spin $J_p$ at each $m_p$:
$$
\operatorname{Res}_{s=m_p^2}\!\left[-A(s,u)\right]
= \sum_{j=0}^{J_p} \hat{c}_{p,j}\,(m_p^2-4m^2)^j\,\mathcal{P}_j^{(d)}\!\left(1+\frac{2u}{m_p^2-4m^2}\right),
\qquad \hat{c}_{p,j}\ge 0,\quad \hat{c}_{p,J_p}>0,
$$
where $\mathcal{P}_j^{(d)}(x)={}_2F_1(-j,j+d-3;\frac{d-2}{2};\frac{1-x}{2})$ is normalized to $\mathcal{P}_j^{(d)}(1)=1$. At $d=4$ this matches `2610.31578` eq. (35) with $\hat{c}_{p,j}=\hat{g}_{p,j}^2$. Above threshold ($m_p>2m$), $(m_p^2-4m^2)>0$. For a sub-threshold bound state ($0<m_p<2m$), $(m_p^2-4m^2)<0$, so expanding $\mathcal{P}_j^{(d)}(1+2x)=\sum_{q=0}^j v_{j,q}^{(d)} x^q$ (with $v_{j,q}^{(d)}>0$ for $0\le q\le j$) yields coefficient $\hat{c}_{p,j} v_{j,q}^{(d)} (m_p^2-4m^2)^{j-q}$ of $u^q$, which has sign $(-1)^{j-q}$: strictly positive for $q=j$ (and even $j-q$), negative for odd $j-q$, and identically zero for $q>j$.

Above the cutoff $s\ge \Lambda^2\ge 4m^2$, the continuum contributes a positive spectral density $\tilde{\rho}_j(s)\ge 0$ with $(s-4m^2)^j\mathcal{P}_j^{(d)}(1+\frac{2u}{s-4m^2})$. We assume the polynomial bound $\lim_{|s|\to\infty} A(s,u)/s^\alpha = 0$ for $u$ in an open neighborhood of the expansion point $s_0$ (allowing $\frac{1}{q!}\partial_u^q$ to commute with the dispersion integral; cf. `2610.31578` eq. (36)).

### Lemma 1 (Exact Vanishing of $f_{j;k,q}^{(d)}(x_0)$)

Let $p(z)$ be any even polynomial of degree $\le j$ ($j$ even), and let $P(y)=p(1+2y)=\sum_{q'=0}^j V_{q'} y^{q'}$ (e.g., $p(z)=\mathcal{P}_j^{(d)}(x_0 z)$ for any $d>3$ and $x_0\in\mathbb{C}$). Define
$$
S(k,q) = \sum_{q'=0}^q \binom{k-q'}{q-q'}(-1)^{k-q'} V_{q'}.
$$
**Proof.** Expanding $\frac{1}{1+u+s}=\sum_{m=0}^\infty \frac{(-1)^m s^m}{(1+u)^{m+1}}=\sum_{m,r\ge 0}(-1)^{m+r}\binom{m+r}{r}s^m u^r$ gives the bivariate generating function
$$
\sum_{m,q\ge 0} S(m+q,q)\,s^m u^q = \frac{p(1+2u)}{1+u+s}.
$$
Therefore, $S(k,q)-S(k,k-q) = [s^{k-q}u^q]\frac{p(1+2u)-p(1+2s)}{1+u+s}$. Along $1+u+s=0$ we have $1+2u=-(1+2s)$, so $p(1+2u)-p(1+2s)=0$ because $p$ is even. By the Factor Theorem, $(1+u+s)$ divides $p(1+2u)-p(1+2s)$ in $\mathbb{C}[s,u]$ with quotient a polynomial of total degree $\le j-1$. Hence $S(k,q)-S(k,k-q)=0$ identically for all $k\ge j$ and all $0\le q\le k$. $\square$

In particular, setting $x_0=1$ analytically proves the vanishing of $f_{j;k,q}^{(d)}$ claimed numerically in `2412.17902` §3.1.3 (and for $x_0=x_0(s)=\frac{s-\sigma}{s-4m^2}$ extends it to massive kinematics). Verified in `analytic_bounds.py`: exact polynomial division for generic even polynomials $j=0,2,4,6,8$ and 480 symbolic checks across $d\in\{4,5,6,10\}$, even $j\le 6$, symbolic $x_0$, $k\in[j,j+4]$, $0\le q\le k$ (plus positivity of all coefficients of $\mathcal{P}_j^{(d)}((1+\epsilon)(1+2y))$ in $\epsilon,y$).

### Proposition 1 (Explicit Refutation of `2412.17902` eq. (3.23))

Equation (3.23) of `2412.17902` asserts $\lim_{k\to\infty} m_r^{2k+d-4}\Delta b_{n;k,q}=0$ for every $m_r\ge m_n$ in the weakly-coupled spectrum. This fails for the Type II closed superstring amplitude (the paper's own canonical example):
$$
A_{\rm CSS}(s,t,u) = -(s^2t^2+t^2u^2+u^2s^2)\frac{\Gamma(-s)\Gamma(-t)\Gamma(-u)}{\Gamma(1+s)\Gamma(1+t)\Gamma(1+u)},
$$
which has $\alpha=2$, $J_0=2$, poles at $m_p^2=p$ ($p\ge 1$) with $J_p=2p+2$, and residue $R_p^{\rm CSS}(u)=(p^2+pu+u^2)^2\left(\frac{\Gamma(p+u)}{\Gamma(1+u)p!}\right)^2$ (positivity checked in `analytic_bounds.py` for $p=1,\dots,6$ in $d=4,10$). Taking $n=1$ ($m_1^2=1$) and $q=4$:
- $b_{1;k,4} = \sum_{p\ge 1} [u^4]R_p^{\rm CSS}(u)\,p^{-(k-3)} \xrightarrow{k\to\infty} [u^4](1+u+u^2)^2 = 1$.
- $b_{1;k,k-4} = [u^{k-4}] G_{1,4}(u)$ where $G_{1,4}(u)=\sum_{p\ge 1} R_p^{\rm CSS}(u)/p^5$. Since $R_p^{\rm CSS}(u)\sim p^{2u+2}/\Gamma(1+u)^2$, $G_{1,4}(u)\sim \frac{\zeta(3-2u)}{\Gamma(1+u)^2} = \frac{1}{2\Gamma(2)^2(1-u)}+\text{analytic}$ near $u=1$, so by Darboux's theorem $\lim_{k\to\infty} b_{1;k,k-4}=\frac{1}{2}$.
- Hence $\lim_{k\to\infty} m_1^{2(k+1)}\Delta b_{1;k,4} = \frac{1}{2}-1 = -\frac{1}{2}\neq 0$.

Numerically in `analytic_results.json` (Euler–Maclaurin tail with $P_{\rm cut}=200$): at $k=8$, $b_{1;8,4}=b_{1;8,4}=1.937250$ ($\Delta b=0.0$); as $k=10,12,14,16,18,20,24$, $\Delta b_{1;k,4} = -0.45038, -0.47642, -0.48882, -0.49484, -0.49765, -0.49894, -0.49979 \to -0.5$. The failure occurs because `2412.17902` exchanged $\lim_{k\to\infty}$ with the infinite sum $\sum_p$, which fails whenever the leading Regge trajectory satisfies $\alpha(\mu_q^2)=q$.

### Theorem 1 (Massive $su$-Symmetric SSC and SMC)

Let $A^{(su)}(s,u)=A^{(su)}(u,s)$ obey the assumptions above with expansion point $s_0\in[0,4m^2)$ ($s_0<m_n^2$). Subtract all massless poles and all sub-threshold poles $0<m_p\le 2m$ with $J_p>\mathcal{J}_n$ (and optionally further poles below $m_n$), setting $\mathcal{J}_n=\max(\alpha-1,\{J_p\}_{\rm sub})+1$. (At $s_0=0$, unsubtracted sub-threshold poles $0<m_p\le 2m$ with $J_p\le \mathcal{J}_n$ contribute $\hat{c}_{p,j}v_{j,q}^{(d)}(m_p^2-4m^2)^{j-q}/m_p^{2(k-q)+2}\ge 0$ for every $q\ge \mathcal{J}_n$ because $v_{j,q}^{(d)}=0$ for $j<q$ and $(m_p^2-4m^2)^0=+1$ for $j=q$!) Then for $k-q\ge\mathcal{J}_n$ and $q\ge\mathcal{J}_n$:
$$
a_{n;k,q}^{(su)} = \sum_{m_p\ge m_n} \frac{1}{(m_p^2-s_0)^{k-q+1}}\sum_{j=q}^{J_p} \hat{c}_{p,j}(m_p^2-4m^2)^{j-q}\frac{2^q}{q!}\mathcal{P}_j^{(d)(q)}\!\big(x_{s_0}(m_p^2)\big) + \int_{\Lambda^2}^\infty \frac{ds}{(s-s_0)^{k-q+1}}\sum_{j=q}^\infty \tilde{\rho}_j(s)(s-4m^2)^{j-q}\frac{2^q}{q!}\mathcal{P}_j^{(d)(q)}\!\big(x_{s_0}(s)\big),
$$
with $x_{s_0}(s)=1+\frac{2s_0}{s-4m^2}\ge 1$ for $s>4m^2$. Every term is non-negative and depends on $k$ solely through $(s-s_0)^{-k}$, so $A_i = (m_n^2-s_0)^i\,a_{n;q+\mathcal{J}_n+i,q}^{(su)}/a_{n;q+\mathcal{J}_n,q}^{(su)}$ is a Hausdorff moment sequence on $z=(m_n^2-s_0)/(s-s_0)\in[0,1]$. Jensen's inequality $A_{i_1}^{i_2}\le A_{i_2}^{i_1}$ plus exact crossing $a_{n;k,q}^{(su)}=a_{n;k,k-q}^{(su)}$ (no $\Delta b$ term!) yields:
1. **Massive $su$-SSC:** For every unsubtracted above-threshold pole $m_p>2m$ ($m_p<\Lambda$), $J_p\le \max(\alpha-1,J_0,\dots,J_{p-1})+1$.
2. **Massive $su$-SMC:** For all $j''\ge j'\ge j\ge \hat{\jmath}=\max(\alpha, J_0+1, J_{\rm sub,unsub})$ with $\mu_j,\mu_{j'},\mu_{j''}<\Lambda$ (and $\mu_j^2>s_0$),
   $$\left(\frac{\mu_{j''}^2-s_0}{\mu_j^2-s_0}\right)^{j'-j} \le \left(\frac{\mu_{j'}^2-s_0}{\mu_j^2-s_0}\right)^{j''-j}.$$
3. **Optimal shift ($s_0=0$):** For $0\le s_0 < a < b < c$ and $\theta\in(0,1)$, the boundary function $g(s_0)=\ln(b-s_0)-\theta\ln(c-s_0)-(1-\theta)\ln(a-s_0)$ obeys $g'(s_0)=\frac{\theta}{c-s_0}+\frac{1-\theta}{a-s_0}-\frac{1}{b-s_0}>0$ whenever $g(s_0)=0$ (by strict convexity of $\exp$ / weighted AM–GM). Thus $s_0=0$ is strictly the strongest shift among all $s_0\ge 0$ (and allows a sub-threshold $\rho$ at any $0<m_\rho\le 2m_\pi$ without raising $\hat{\jmath}$ above $1$ at $\alpha=1$).
4. **Non-saturation:** For infinite-spin weakly-coupled theories saturating $\mu_j^2=\mu_{\hat{\jmath}}^2\chi^{j-\hat{\jmath}}$ ($\chi>1$), $\big((\mu_j^2-4m^2)/\mu_j^2\big)^j\to 1$ as $j\to\infty$, so the lower bound on $a_{n;\hat{\jmath},0}^{(su)}$ diverges super-exponentially just as in `2412.17902` §2.3.2.

*Test on PDG light mesons ($\pi\pi$ $su$-symmetric, $\alpha=1$, $m_\pi=139.57$ MeV, $m_\rho=775.26$, $m_{f_2}=1275.4$ from `2610.31578` Table 2; $\rho_3(1690)=1688.8\pm 2.1$, $f_4(2050)=2018\pm 11$, $\rho_5(2350)=2330\pm 35$ MeV from PDG 2024/2026):*

| Triple $(j,j',j'')$ | Shift $s_0$ | $m_{j''}^{\rm obs}$ (MeV) | $su$-SMC upper bound (MeV) | Satisfied? |
|---|---|---|---|---|
| $(\rho, f_2, \rho_3)$ | $0$ | $1688.8$ | $2098.2$ | Yes ($1.24\times$) |
| $(\rho, f_2, \rho_3)$ | $\frac{4}{3}m_\pi^2$ | $1688.8$ | $2116.9$ | Yes ($1.25\times$; weaker) |
| $(f_2, \rho_3, f_4)$ | $0$ | $2018.0$ | $2236.2$ | Yes ($1.11\times$) |
| $(\rho_3, f_4, \rho_5)$ | $0$ | $2330.0$ | $2411.4$ | Yes ($1.035\times$) |
| $(\rho, f_2, f_4)$ | $0$ | $2018.0$ | $3451.8$ | Yes |
| $(\rho, f_2, \rho_5)$ | $0$ | $2330.0$ | $5678.6$ | Yes |
| $(\rho_3, a_4(1970), \rho_5)$ ($N=3$ partner) | $0$ | $2330.0$ | $2291.0$ | **No ($-1.7\%$; $1/N$ splitting)** |

*(Note: $a_4(1970)=1967\pm 16$ MeV is $I=1$ and does not couple to $\pi\pi$, whereas $f_4(2050)$ is the $I=0$ state in $\pi\pi$ scattering; at $N=3$ their 51 MeV splitting is a $1/N$-suppressed effect lying within $\sim 1.1\sigma$ of the bound on $\rho_5(2330\pm 35)$.)* All tested triples on the `2610.31578` eq. (116) physical-mass kink trajectory ($J\in[4,16]$, $m_\pi^2/m_{\rho,0}^2=0.03$) also satisfy massive $su$-SMC cleanly (e.g. $(4,5,6)$: $1.698\le 1.804$; $(14,15,16)$: $1.187\le 1.194$).

### Theorem 2 (Repaired Massive $stu$-Symmetric SSC and SMC)

Expand $A_n^{(stu)}$ around the unique $S_3$-symmetric point $s=t=u=\sigma=\frac{4}{3}m^2$, writing $\tilde{s}=s-\sigma$, $\tilde{u}=u-\sigma$, $M_p^2=m_p^2-\sigma$, and $x_0(s)=\frac{s-\sigma}{s-4m^2}$. Subtract all poles with $m_p\le\sqrt{\sigma}$ (e.g., $0^{++}$ glueball at $m^2=1<\frac{4}{3}$) and any sub-threshold poles with $J_p>\mathcal{J}_n$, setting $\mathcal{J}_n=\max(\alpha-1,\{J_p\}_{\rm sub})+1$. Let $r_0=\max(\{J_p\}_{\text{unsub }m_p\le 2m},0)$ (so $r_0=2$ if $2^{++}$ at $m^2=2.241$ is kept unsubtracted, or $r_0=0$ if all sub-threshold poles are subtracted). For every $q\ge \mathcal{J}_n$ and $r\ge r_0$,
$$
b_{n;q+r,r} = \sum_{m_p\ge m_n} \frac{1}{(M_p^2)^{q+1}}\sum_{\substack{j=2\lceil r/2\rceil\\\text{even}}}^{J_p} \hat{c}_{p,j}(m_p^2-4m^2)^{j-r}\frac{2^r}{r!}\mathcal{P}_j^{(d)(r)}\!\big(x_0(m_p^2)\big)
+ \int_{\Lambda^2}^\infty \frac{ds}{(s-\sigma)^{q+1}}\sum_{\substack{j=2\lceil r/2\rceil\\\text{even}}}^\infty \tilde{\rho}_j(s)(s-4m^2)^{j-r}\frac{2^r}{r!}\mathcal{P}_j^{(d)(r)}\!\big(x_0(s)\big) \ge 0.
$$
*(Note: for an unsubtracted even-spin sub-threshold pole with $m_p\in(\sqrt{\sigma},2m]$ and $r\ge J_p$, $M_p^2>0$, $(m_p^2-4m^2)^0=+1$ at $r=J_p$, and the term vanishes for $r>J_p$, so every term is $\ge 0$.)* Define the positive power series $G_{n,q}^{\rm (tail)}(\tilde{u})=\sum_{r=r_0}^\infty b_{n;q+r,r}\tilde{u}^r$ and let $R_q\in[0,\infty]$ be its radius of convergence.

1. **Unconditional concavity of $\ln R_q$ (no $\Delta b\to 0$ needed!):** For any integers $q_2>q_1>q_0\ge\mathcal{J}_n$ and every $r\ge r_0$, Jensen's inequality on the Hausdorff sequence $A_i = M_{\min}^{2i} b_{n;q_0+r+i,r}/b_{n;q_0+r,r}$ gives
   $$b_{n;q_1+r,r}^{q_2-q_0} \le b_{n;q_2+r,r}^{q_1-q_0}\,b_{n;q_0+r,r}^{q_2-q_1}.$$
   Taking the $(1/r)$-th power and $\limsup$ along a subsequence $r_\ell$ achieving $\limsup_{r\to\infty} b_{n;q_1+r,r}^{1/r}=1/R_{q_1}$ (Cauchy–Hadamard) gives unconditionally:
   $$\left(\frac{R_{q_2}}{R_{q_0}}\right)^{q_1-q_0} \le \left(\frac{R_{q_1}}{R_{q_0}}\right)^{q_2-q_0} \qquad \forall\, q_2\ge q_1\ge q_0\ge \mathcal{J}_n$$
   (whenever $0<R_{q_0},R_{q_2}<\infty$; if $R_{q_2}=\infty$ and $R_{q_0}>0$ then $R_{q_1}=\infty$).
2. **Unconditional upper bound $R_q \le \mu_{2\lceil q/2\rceil}^2-\sigma$:** If $R_q > R_*\equiv \mu_{2\lceil q/2\rceil}^2-\sigma$, the $q$-subtracted fixed-$\tilde{u}$ dispersion relation $\frac{1}{q!}\partial_{\tilde{s}}^q A_n(\tilde{s},\tilde{u})|_{\tilde{s}=0} = G_{n,q}(\tilde{u}) + (-1)^q\int_{M_n^2}^\infty \frac{dM^2}{(M^2+\tilde{u})^{q+1}}\frac{1}{\pi}\operatorname{Im}_s A_n(\sigma+M^2,\sigma+\tilde{u})$ converges uniformly (by Weierstrass M-test, using $M^2+\operatorname{Re}\tilde{u}>0$ and positivity of Taylor coefficients for $r\ge r_0$) on a complex neighborhood of $[0,R_*]$, contradicting the strictly positive $u$-channel pole residue at $\tilde{u}=R_*$.
3. **Sufficient Regge condition for equality $R_q=\mu_{2\lceil q/2\rceil}^2-\sigma$:** If $\lim_{|\tilde{s}|\to\infty} A_n(\tilde{s},\tilde{u})/\tilde{s}^q=0$ (i.e. $\alpha(\sigma+\tilde{u})<q$) for all $\tilde{u}\in[0,R_*)$, then the $q$-subtracted dispersion relation holds on $[0,R_*)$ (note the $t$-channel integral carries $(-1)^q$, so it is non-negative for even $q$ and non-positive for odd $q$; in either case both the $s$- and $t$-channel integrals converge separately under $\alpha(\sigma+\tilde{u})<q$, and the finite rational sub-threshold $2^{++}$ $t$-channel pole — which changes sign on $[0,R_*)$, e.g. $P_2(-0.516)=-0.100$ at $u=\sigma$ — does not affect convergence), giving $G_{n,q}(\tilde{u})<\infty$ on $[0,R_*)$ and forcing $R_q = \mu_{2\lceil q/2\rceil}^2-\sigma$.
4. **Massive $stu$-SSC:** Under $\alpha(t)<\mathcal{J}_n$ for $t<m_n^2$ and $\alpha(m_n^2+\epsilon)<\infty$ for some $\epsilon>0$ (no infinite spin tower at $m_n$), if $J_n\ge 2\lceil\mathcal{J}_n/2\rceil+2$ then $R_{\mathcal{J}_n}=R_{J_n}=M_n^2$, and concavity forces $R_q=M_n^2$ for all $q\ge \mathcal{J}_n$, contradicting finiteness of $\alpha(m_n^2+\epsilon)$ (choosing even $q>\max(\alpha(m_n^2+\epsilon),J_n)$). Hence $J_n\le 2\lceil\mathcal{J}_n/2\rceil$.
5. **Massive $stu$-SMC:** For even $j''>j'>j\ge\hat{\jmath}=\max(2\lceil\alpha/2\rceil, J_0+2)$ with $\mu_j>\sqrt{\sigma}$ and $\alpha(t)<j$ ($t<\mu_j^2$), $\alpha(t)<j''$ ($t<\mu_{j''}^2$) (note $R_{j'}\le \mu_{j'}^2-\sigma$ is unconditional and goes in the safe direction!),
   $$\left(\frac{\mu_{j''}^2-\sigma}{\mu_j^2-\sigma}\right)^{j'-j} \le \left(\frac{\mu_{j'}^2-\sigma}{\mu_j^2-\sigma}\right)^{j''-j}, \qquad \sigma=\frac{4}{3}m^2.$$

*Verification on a genuine massive positive $stu$-symmetric amplitude:* $A_{\rm mCSS}(s,t,u)=A_{\rm CSS}\!\big(\frac{s-\sigma}{3},\frac{t-\sigma}{3},\frac{u-\sigma}{3}\big)$ has all poles strictly above threshold ($m_p^2=\frac{4}{3}+3p>4$ for $p\ge 1$), exact $d=4$ residue positivity verified in `sympy` for $p=1,\dots,4$ (min coeff $\ge 2.18\times 10^{-6}$), Jensen inequality verified at $45$ digits for $(q_0,q_1,q_2)\in\{(4,5,6),(4,6,8),(5,6,8)\}$, $r\in\{4,6,8,10\}$, and exact $stu$-SMC $(9/3)^2=9\le (6/3)^4=16$.

*Evaluation on the large-$N$ lattice glueball spectrum (`2610.31578` eq. (80), $m_{0^{++}}^2=1$, $m_{2^{++}}^2=2.241(25)$, $m_{0^{++*}}^2=3.62(7)$, $m_{2^{++*}}^2=4.591(65)$, $m_{4^{++}}^2=5.45(10)$, assuming $\alpha=2$):*
- **$stu$-SSC:** After subtracting $0^{++}$ ($J=0$), $2^{++}$ ($J=2$), and $0^{++*}$ ($J=0$), $J_{\max}=2\lceil 3/2\rceil=4$. Both $2^{++*}$ ($J=2\le 4$) and $4^{++}$ ($J=4\le 4$) obey this, and $4^{++}$ saturates it. **Prediction:** no $J\ge 6^{++}$ glueball exists with $m^2\le m_{4^{++}}^2=5.45(10)\,m_{0^{++}}^2$.
- **$stu$-SMC (keeping $2^{++}$ via $r\ge 2$, assuming $\alpha(t)<2$ for $t<m_{2^{++}}^2$ and $\alpha(t)<6$ for $t<m_{6^{++}}^2$):**
  $$m_{6^{++}}^2 \le \frac{4}{3} + \frac{(5.45-\frac{4}{3})^2}{2.241-\frac{4}{3}} = 20.00 \pm 1.04\,m_{0^{++}}^2 \qquad \left(\frac{m_{6^{++}}}{m_{0^{++}}}\le 4.47\pm 0.12\right),$$
  vs linear $2^{++}$–$4^{++}$ trajectory $m_{6^{++}}^2 = 8.66\,m_{0^{++}}^2$ ($\alpha_0=0.603$, $\alpha'=0.623$). (Note: the naive massless formula $m_{4^{++}}^4/m_{2^{++}}^2=13.25$ is *invalid* when $2^{++}$ lies below threshold.)
- **Purely above-threshold $stu$-SMC ($\hat{\jmath}=4$):** given linear $m_{6^{++}}^2=8.66$, $m_{8^{++}}^2\le 14.37$ (vs linear $11.87$). If $2^{++}$ decoupled and $2^{++*}$ were the lightest spin-2 pole, $m_{6^{++}}^2\le 6.54$ (vs linear $6.31$).

---

## Track 2: Numerical Dual/Primal LP Bootstrap for Planar Scalar Glueballs

Following `2610.31578` §5.2, App. B, and App. F, we set $m_{0^{++}}=1$, $\alpha=2$ (twice-subtracted dispersion relations, even spins only), and normalize by $a_2(t_*)=\sum_X g_X^2 K_{t_*}(m_X^2,J_X)$ at $t_*=2.1\in(2,m_{2^{++}}^2)$, where $K_{t_*}(z,J)=\frac{2P_J(1+2t_*/(z-4))}{(z-(2-t_*/2))^3}>0$ on every isolated pole (including $0^{++}$: $K_{2.1}(1,0)=16000$; $2^{++}$: $K_{2.1}(2.241,2)=2.220261$; $0^{++*}$: $K_{2.1}(3.62,0)=0.105074$) and every continuum state $z\ge 4$. Because scalar exchanges ($J=0$) vanish identically from all null constraints and have $K_{t_*}>0$, maximizing $\tilde{g}_{J_*}^2 = g_{J_*}^2 K_{t_*}(m_{J_*}^2,J_*)/a_2(t_*)$ sets all scalar couplings (including the self-coupled $0^{++}$ cubic coupling!) identically to zero.

**Validation of the numerical engine (`glueball_dual_lp.py`):**
- Exact null-constraint rank at $n_{\max}=6,9,12$ is $m=3,9,18$ (matching `2610.31578` App. F: rank $=9$ at $n_{\max}=9$).
- Direct 2D Cauchy differentiation check vs symbolic basis (`tot=4,9,12,14,16`) agrees to relative error $2.1\times 10^{-29}$ to $4.6\times 10^{-26}$.
- **App. F Table 3 Wilson-coefficient cross-check** at $m^2/\Lambda^2=0.25$, $\tilde{g}_4=0.780$ ($n_{\max}=12$): $\min\tilde{g}_3 = -8.1875$ (published Table 3: $-8.19$).
- **Fig. 10 convergence ladder** (with 45-digit out-of-sample check `oos_min` over an offset 21-point `frac` grid, all even $J\in[2,200]$ plus $[220,260,350,600]$, $J\le 10^5$, $z\le 10^{10}$, fixed $b=2J/\sqrt{z}\in[0.05,200]$, and sub-threshold poles):

| $n_{\max}$ | $m$ | Full @ $\Lambda^2=6.30$ | `gap` / `res_raw` / `oos_min` | No $2^{++*}$ @ $\Lambda^2=8.66$ | `gap` / `res_raw` / `oos_min` |
|---|---|---|---|---|---|
| 6 | 3 | `0.314021` | `0.0` / `2.2e-17` / `-4.3e-06` | `0.306372` (`cert1e-3` only) | `0.0` / `1.2e-16` / `-1.4e-05` |
| 8 | 7 | `0.182059` | `2.8e-17` / `2.1e-15` / `-5.7e-16` | `0.106630` | `0.0` / `4.8e-16` / `-3.6e-15` |
| 10 | 12 | `0.174874` | `2.8e-17` / `8.5e-16` / `-7.8e-06` | `0.057435` | `6.9e-18` / `5.6e-15` / `-8.2e-15` |
| 12 | 18 | `0.174453` | `0.0` / `2.4e-15` / `-2.2e-14` | `0.048460` | `0.0` / `3.8e-15` / `-8.9e-07` |
| 13 | 22 | `0.174416` (`cert1e-3` only) | `0.0` / `1.6e-14` / `-1.2e-04` | `0.046314` (`cert1e-5=True`) | `1.5e-16` / `2.5e-14` / `-4.1e-06` |
| 14 | 26 | `0.174331` | `2.8e-17` / `8.7e-14` / `-5.7e-13` | — (float64 conditioning limit) | — |

Published `2610.31578` Fig. 10 plateau is $\simeq 0.174$ (kink $\simeq 6.31$); without $2^{++*}$, eq. (90) reports $\tilde{g}_{4^{++}}^2=0.04\pm 0.01$ at $\Lambda_{\rm kink}^2=8.7\pm 0.1$, and the fixed-$\Lambda^2=8.66$ extrapolation in the paragraph immediately following eq. (90) gives $\tilde{g}_{4^{++}}^2=0.041\pm 0.003$.

*(Additional `n_max=12` Fig. 10 points from `glueball_lp_results.json` at $b\le 200$: full spectrum $\Lambda^2=5.45\to 0.175539$ [`oos=-9.1e-5`], $5.80\to 0.175403$ [`-1.7e-5`], $6.50\to 0.164064$ [`+1.5e-15`], $7.00\to 0.134831$ [`-2.3e-15`], $8.66\to 0.054928$ [`+1.9e-15`]; without $2^{++}$: $5.80\to 0.174358$ [`-4.4e-6`], $6.30\to 0.174358$ [`-1.5e-6`], $6.60\to 0.131749$ [`-1.3e-3`], $7.50\to 0.057568$ [`-4.0e-4`]; without $2^{++*}$: $5.45\to 0.162028$ [`-1.0e-14`], $6.30\to 0.115120$ [`-1.3e-4`], $7.50\to 0.075560$ [`-9.1e-14`], $8.66\to 0.048460$ [`-8.9e-7`], $9.00\to 0.042129$ [`-1.5e-13`], $10.00\to 0.023252$ [`-2.3e-5`].)*

### New Bounds Treating Unknown Glueball Masses & Spins as Unknowns ($n_{\max}=12$, $b\le 200$, $t_*=2.1$)

#### (A) Spin-resolved bound on the unknown spin-$6^{++}$ mass $m_{6^{++}}^2$ (given $m_{2^{++}}^2=2.241$, $m_{4^{++}}^2=5.45$)

Here **no assumption forbids $2^{++*}$ or $4^{++*}$ resonances**: arbitrary positive densities for $J=2$ and $J=4$ are allowed on $[4,\infty)$ (column **B1**) or on $[5.45,\infty)$ (column **B2**), while $\Lambda_6^2$ is strictly the lower bound on the **lightest spin-$J\ge 6$ state** (i.e. $m_{6^{++}}^2$ if the leading trajectory starts at spin 6). Every row reports exact `glueball_lp_results.json` / `glueball_b200_check.json` outputs (identical bit-for-bit across all shared `B1`/`B2` rows), marking any row with `cert1e-5=False` explicitly (all listed `cert1e-5=False` rows still satisfy `cert1e-3=True`):

| Unknown spin-6 gap $\Lambda_6^2 / m_{0^{++}}^2$ | **B1:** $\max\tilde{g}_{4^{++}}^2$ (free $J=2,4\ge 4$) | `oos_min` (`cert1e-5`) | **B2:** $\max\tilde{g}_{4^{++}}^2$ (free $J=2,4\ge 5.45$) | `oos_min` (`cert1e-5`) |
|---|---|---|---|---|
| `5.45` | `0.178865` | `-2.8e-04` (`False`, `@[5.58,16]`) | `0.162028` | `-1.0e-14` (`True`) |
| `6.31` | `0.178387`\* | `-6.0e-14` (`True`\*) | `0.135421` | `-4.8e-14` (`True`) |
| `7.50` | `0.126940` | `-6.2e-14` (`True`) | `0.092819` | `-9.1e-14` (`True`) |
| `8.66` (linear $2^{++}$–$4^{++}$) | `0.061330` | `-5.1e-04` (`False`, `@[45.90,32]`) | `0.052770` | `-7.5e-14` (`True`) |
| `10.00` | `0.027696` | `+4.4e-13` (`True`) | `0.023282` | `-6.1e-05` (`False`, `@[11.5,8]`) |
| `12.00` | `0.010284` | `-1.0e-11` (`True`) | `0.008152` | `-5.2e-05` (`False`, `@[162,58]`) |
| `15.00` | `0.002914` | `-4.6e-11` (`True`) | `0.002330` | `-1.8e-11` (`True`) |
| `20.00` | `0.000799` (`res=1.0e-8`) | `-1.5e-06` (`True`) | `0.000656` (`res=6.8e-9`) | `-1.0e-05` (`False`, `@[460,94]`) |

\*A third independent 60-digit exact `mp.legendre` + $b\le 500$ audit on 15 headline `cert1e-5=True` dual vectors confirmed 14/15 stay $\ge -1.2\times 10^{-12}$, and spotted one tiny inter-grid ripple of `-1.83e-05` at `(9.465, 8)` (`frac=0.50`) on `B1` $\Lambda_6^2=6.31$ (between `oos_check_fracs` entries `0.38` and `0.62`). *(With $2^{++*}$ at $4.591$ included, `B3` in `glueball_lp_results.json` gives `6.31: 0.174392 [-3.4e-7]`, `7.50: 0.106990 [-6.4e-13]`, `8.66: 0.054928 [+1.9e-15]`, `15.00: 0.002609 [-5.3e-6]`, all `cert1e-5=True`; `5.45: 0.175539 [-9.1e-5]`, `10.00: 0.024292 [-1.8e-4]`.)*

Inverting **B1** gives (at $n_{\max}=12$) **upper bounds on the unknown lightest $J\ge 6$ glueball mass** without any $2^{++*}$ or $4^{++*}$ input:
- $\tilde{g}_{4^{++}}^2 > 0.12694 \implies m_{6^{++}}^2 < 7.50\,m_{0^{++}}^2$ ($m_{6^{++}}/m_{0^{++}} < 2.74$, `cert1e-5=True`),
- $\tilde{g}_{4^{++}}^2 > 0.06133 \implies m_{6^{++}}^2 < 8.66\,m_{0^{++}}^2$ ($m_{6^{++}}/m_{0^{++}} < 2.94$, `cert1e-3=True`, `-5.1e-4` ripple),
- $\tilde{g}_{4^{++}}^2 > 0.02770 \implies m_{6^{++}}^2 < 10.00\,m_{0^{++}}^2$ ($m_{6^{++}}/m_{0^{++}} < 3.16$, `cert1e-5=True`),
- $\tilde{g}_{4^{++}}^2 > 0.01028 \implies m_{6^{++}}^2 < 12.00\,m_{0^{++}}^2$ ($m_{6^{++}}/m_{0^{++}} < 3.46$, `cert1e-5=True`),
- $\tilde{g}_{4^{++}}^2 > 0.00291 \implies m_{6^{++}}^2 < 15.00\,m_{0^{++}}^2$ ($m_{6^{++}}/m_{0^{++}} < 3.87$, `cert1e-5=True`),

substantially sharper than the pure analytic $stu$-SMC bound $m_{6^{++}}^2\le 20.00\pm 1.04\,m_{0^{++}}^2$ (and consistent with the candidate linear trajectory $m_{6^{++}}^2=8.66$ having $\tilde{g}_{4^{++}}^2\simeq 0.041$). Extending $b_{\max}$ from $28$ to $200$ shifts **B1** by only $\sim 10^{-5}$ (confirming that $J=4>\alpha=2$ genuinely forces finite-mass spin-6 states rather than $b\to\infty$ tails).

#### (B) Spin-$2^{++}$ channel without $2^{++*}$ or $4^{++}$ input — fixed-$b$ tail verification

With only $m_{0^{++}}=1$ and $m_{2^{++}}^2=2.241$ (all heavier states unknown above $\Lambda^2$), extending $b_{\max}$ from $28$ to $200$ eliminated a crucial finite-$b$ truncation artifact (because $1/(\sqrt{m_{2^{++}}^2}-\sqrt{t_*})=1/(\sqrt{2.241}-\sqrt{2.1})\approx 21$): in earlier $b_{\max}=28$ runs the bound artificially collapsed to $0.0300$ at $\Lambda^2=10$, whereas with $b_{\max}=200$ (`glueball_b200_check.json` and `glueball_lp_results.json`):
- $\Lambda^2=4.0$: `0.169245` (`res=1.9e-13`, `oos=-5.9e-07`, `cert1e-5=True`),
- $\Lambda^2=6.0$: `0.164561` (`res=2.3e-14`, `oos=-1.1e-14`, `cert1e-5=True`),
- $\Lambda^2=8.0$: `0.161619` (`res=8.3e-15`, `oos=-9.2e-17`, `cert1e-5=True`),
- $\Lambda^2=10.0$: `0.160029` (`res=6.4e-14`, `oos=-1.1e-06`, `cert1e-5=True`),
- $\Lambda^2=15.0$: `0.159820` (`res=2.5e-08`, `oos=-9.0e-04` at `[15.12, 50]`, `cert1e-5=False`, `cert1e-3=True`; `20.0` is `0.159820`, `oos=-7.8e-3`).

(Allowing free $J=2\ge 4$ with spin-4 gap $\Lambda_4^2$ gives `8.0: 0.161619` [`oos=-1.3e-16`, `cert1e-5=True`] and `12.0: 0.159820` [`res=6.5e-9, oos=-1.5e-14` in `glueball_lp_results.json`; `res=3.6e-8, oos=-1.2e-12` in `glueball_b200_check.json`, both `cert1e-5=True`].) This numerically verifies the `2610.31578` §5.1–§6 expectation that a single spin-$2\le\alpha=2$ exchange can be completed at large $\Lambda^2$ via fixed-$b$ states saturating the crossed-pole scale $K_{2.1}(2.241,2)/(\Delta a_2(2.1)/g_2^2) = 2.220261/13.753096 = 0.161437$ (at $t_*=2.05$, $K_{2.05}(2.241,2)/(\Delta a_2(2.05)/g_2^2)=0.209390$, matching the `[4C]` scan value `0.20910` at $m_2^2=2.241, \Lambda^2=5.45$). Scanning unknown $m_{2^{++}}^2\in[2.15,4.5]$ at $n_{\max}=10$, $t_*=2.05$ (`glueball_lp_results.json` `[4C]`) shows $\max\tilde{g}_{2^{++}}^2(\Lambda^2=5.45)$ rises smoothly from `0.14173` ($m_2^2=2.15$) to `0.74196` ($m_2^2=4.50$) (all 8 points at $\Lambda^2=5.45$ pass `cert1e-5=True`).

---

## Closest Prior Result, Literature Searches, and Gaps

- **Closest prior results:**
  - Berman ([arXiv:2410.01914](https://arxiv.org/abs/2410.01914)) and Berman & Geiser ([arXiv:2412.17902](https://arxiv.org/abs/2412.17902)) proved massless planar $su$- and $stu$-SSC/SMC, explicitly leaving massive external states open.
  - Bocchia & Guerrieri ([arXiv:2610.31578](https://arxiv.org/abs/2610.31578), Oct 2026) formulated massive planar pion and $0^{++}$ glueball dispersion relations and coupling bounds *with the lattice spectrum fixed as input*.
- **Searches performed (through Dec 25, 2026):** Cached HTML/text of `2312.15013`, `2410.01914`, `2412.17902`, `2610.31578`; web/arXiv searches for "to appear" works cited in `2610.31578` Note added (H. Elvang & A. Chandra on massive pions; L. Shao & A. Vichi on glueball scattering — neither posted as of Dec 25, 2026); searches for Athenodorou & Teper `2106.00364` large-$N$ $6^{++}$ (no definitive continuum large-$N$ $6^{++}$ mass extraction reported), Meyer & Teper `hep-ph/0409183` (SU(3) trajectory quoted in `2610.31578` §6), and PDG 2024/2026 masses for $\rho_3(1690)$, $a_4(1970)$, $f_4(2050)$, $\rho_5(2350)$.
- **Weakest step / caveats:**
  1. In Theorem 2, identifying $R_q=\mu_q^2-\sigma$ requires the explicit Regge hypothesis $\alpha(t)<q$ for $t<\mu_q^2$ (ruling out decoupled/ghost-killing Regge trajectories crossing even integer $q$ strictly below $\mu_q^2$). Without it, Theorem 2 proves the unconditional concavity bound on $R_q$ and $R_q\le \mu_{2\lceil q/2\rceil}^2-\sigma$, not the lower bound $R_q\ge \mu_q^2-\sigma$.
  2. In Track 2, double-precision HiGHS reaches its conditioning limit around $n_{\max}=13\text{–}14$ for the `no2*` problem (whereas `2610.31578` used 110-digit SDPB up to $n_{\max}=16\text{–}22$). Also, numerical positivity is verified on a very dense discrete out-of-sample grid (offset 21-point `frac` grid, all even $J\in[2,200]$ plus $[220,260,350,600]$, $J\le 10^5$, $z\le 10^{10}$, $b\le 200$ in both scripts, plus an independent 60-digit exact `mp.legendre` + $b\le 500$ audit on 15 headline duals), not by rigorous polynomial SOS positivity for all $z\ge \Lambda^2$ and $J\le J_{\rm poly}$; discrete cutting-plane duals can retain small inter-grid ripples (e.g. `-1.83e-5` on `B1` `6.31` at `(9.465,8)`, `-5.08e-4` on `B1` `8.66`, `-9.02e-4` on `A1` `15.0`).
  3. The `B1`–`B2` bounds are finite-truncation ($n_{\max}=12$) bounds that can only tighten as $n_{\max}\to\infty$; rows with `cert1e-5=False` (all still `cert1e-3=True`, except `A1` $\Lambda^2\ge 20$ and `no2` $\Lambda^2=6.6$) are explicitly flagged above.
- **What remains open:**
  1. Rigorously bounding the unknown lightest spin-$2^{++}$ or $4^{++}$ glueball mass *purely* from $m_{0^{++}}=1$ and $\alpha=2$ (without a coupling lower bound like $\tilde{g}_{4^{++}}^2$) — likely requires either mixed external states (e.g., $0^{++}+2^{++}$ scattering), non-planar/unitarity inputs, or stronger UV constraints.
  2. Extending Track 2 to 110-digit SDPB at $n_{\max}=16\text{–}22$ with SOS polynomial positivity on $z\ge\Lambda^2$ and full $b\to\infty$ analytic asymptotics.
  3. Confirming the large-$N$ pure Yang–Mills $6^{++}$ mass on the lattice to confront our $\mathbf{B1}$ bound and the $m_{6^{++}}^2\le 20.00\pm 1.04$ analytic ceiling directly.
  4. Checking whether massive $su$-SMC can be sharpened using the known $\pi\pi$ $t$-channel / chiral Adler-zero constraints beyond pure positivity.
