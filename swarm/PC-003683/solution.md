# PC-003683: S-Matrix Bootstrap Bounds with Matter Chern–Simons Crossing

**Verdict:** `partial` (analytic proofs in the no-$t,u$-cut sector for all $\lambda\in(-1,1)$, in full 2+1D parity-even sector at $\lambda=\pm 1/2$, and Type I $U(N)_N$ ($N\ge 2$) finite-$N$ parity-even no-go at $\lambda=1/2$; numerical 2+1D bootstrap evidence for $\lambda\in[0,0.75]$ and finite-$N$ suppression, with full non-factorized 2D analytic proof for $\lambda\notin\{0,\pm 1/2\}$, continuum small-$\lambda$ bound / $\lambda_c$, and unitarized $O(1/\kappa)$ finite-$N$ AB solutions remaining open).

## 1. Executive Summary

We combine the modified identity rule $\mathcal{S}_c = \mathcal{S}_{\rm id}\cos(\pi\nu_c) + i\tau_c$, the exact relativistic Aharonov–Bohm (AB) forward divergence, and the $q$-deformed / 't Hooft large-$N$ crossing relations of [arXiv:2210.07272](https://arxiv.org/abs/2210.07272) (eqs. (9)–(10), (115), (122)–(124), (204)–(206), App. A.3, B.2, C) with analyticity and 2+1D partial-wave unitarity $|S_c^{(m)}(s)|\le 1$ ($m\in\mathbb{Z}$, allowing $m\leftrightarrow -m$ parity breaking). Working in units $m = c_B = |c_F| = 1$ with a single singlet bound-state pole at $s_B = m_B^2 \in (0, 4)$ (or no poles for the pole-free test), our answer to whether the exact large-$N$ fundamental boson/fermion S-matrices of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) sit on the boundary is:

1. **Strict 't Hooft limit ($N,|k|\to\infty$, $\lambda = N/\kappa \in (-1,1)$ fixed), no $t,u$-cut sector — YES (exact, proved).**
   - **Theorem 1:** For every $\lambda\in(-1,1)$ and every $m_B\in(0,2)$, the singlet bound-state coupling satisfies $g_B^2 \le g_{B,*}^2(m_B^2,\lambda)$, uniquely saturated by the corrected exact large-$N$ fundamental boson singlet S-matrix of `arXiv:1404.6373` (§7.2, eqs. `(conject1)`, `(nrtwc)`). At $\lambda=\pm 1/2$ this simplifies to $g_{B,*}^2 = 16(4-m_B^2)(2+\sqrt{4-m_B^2})$ ($109.2548339959$ at $m_B^2=2$).
   - **Theorem 2:** For every pole-free amplitude ($T(s)=o(|s|)$) and every $s_*\in(-\infty,4)$,
     $$T_*^{(\infty)}(s_*;\lambda) \;\le\; T(s_*) \;\le\; -T_*^{(\infty)}(s_*;1-\lambda) \qquad \lambda\in(0,1),$$
     uniquely saturated from below by the critical boson ($b_4\to\infty$) $\equiv$ dual massive fermion ($T_S^F(\lambda_F=\lambda-1)$) and from above by the threshold-pole limit ($\tilde b_4 = 8\pi\lambda$) $\equiv$ $-T_S^F(\lambda_F=-\lambda)$. At $\lambda=0$, the exact lower bound is $-1/H^M(s_*)$ ($-22.036232$ at $s_*=4/3$) and the upper bound is $0$ (proved under $T(4)=0$ via $K_0(s)=1/(4-s)$, and numerically approached as $0.5858 \to 0.000701 \to 0$ with threshold grid refinement).
   - Both theorems are verified numerically by the single-channel $\rho$-disk bootstrap to 4–8 significant digits (exact to $10^{-8}$ at $\lambda=1/2$, ratio `1.00000000`).

2. **Strict 't Hooft limit, full 2+1D multi-channel ($s,t,u$ cuts allowed) — YES at $\lambda=\pm 1/2$ (proved) and numerically for $\lambda\in[0.20, 0.75]$; NO numerically for $\lambda\in[0, 0.15]$.**
   - **Theorem 3:** At $\lambda=\pm 1/2$, unitarity forces all $m\ne 0$ partial waves of any parity-even regular singlet amplitude $T_I^{\rm reg}(s,t,u)$ to vanish identically ($f_I^{(m)}\equiv 0$ on $s\ge 4$), eliminating all $t,u$-channel cuts automatically so Theorems 1 and 2 hold in full 2+1D. Numerically at $\lambda=0.50$, `max g_B^2 = 109.2549` (ratio `1.00000`, `max_non_arg2_coeff = 3.45e-4`, `os_viol_I = +4.13e-9`).
   - For $\lambda\in\{0.20, 0.25, 0.35, 0.50, 0.75\}$ with $(N_1,N_2)=(8,4), m_{\max}=10, M_s=100$, the multi-channel bootstrap collapses onto the single-channel `1404.6373` solution (`max_non_arg2_coeff` $= 1.0\times 10^{-4}\text{--}1.6\times 10^{-3}$; $g_B^2/g_{B,*}^2 = 0.971\text{--}1.000$; pole-free $T_I(4/3)$ matches $[T_*^{(\infty)}, T_*^{\rm thresh}]$ within $0.1\text{--}0.8\%$).
   - For $\lambda\in\{0.00, 0.05, 0.10, 0.12, 0.15\}$, unconstrained $u$-channel cuts generate large negative left-hand cuts (LHC) in $s$, inflating `max g_B^2` far above `1404.6373` (`646.53 -> 937.28 -> 1123.23` at $\lambda=0$, ratio `4.85 -> 7.03 -> 8.42`, vs `133.41`; pole-free $T_I(4/3)\in[-193.64, +65.31]$ vs `[-22.04, 0.00]`). This is corroborated by a clean 1D+LHC benchmark (`g_B^2 = 718.07` at $\lambda=0$). Caveat: small-$\lambda$ multi-channel optima show nonzero `os_viol_I ~ 1e-3..4e-3` and `os_min_ImA ~ -7e-2` relative to amplitude scale `~1e4` (`~1e-5` relative).

3. **Finite $(N,k)$ with $q$-deformed crossing (`2210.07272` eq. (10)):**
   - **Theorem 4 (Type I $U(N)_N$ parity-even no-go at $\lambda=1/2$, $N\ge 2$):** In Type I $U(N)_N$ ($\kappa=2N\ge 4$, $\nu_I=1/2$, $\nu_{\rm Adj}=0$), $C_e = 0$ forces any parity-even solution of the phase-free modified crossing relations (omitting the un-unitarized regular $O(1/\kappa)$ AB term) to vanish identically ($T_I^{\rm reg}=T_{\rm Adj}^{\rm reg}\equiv 0$, $g_B^2=0$).
   - Inserting the exact large-$N$ `1404.6373` amplitude directly into finite-$N$ adjoint unitarity yields $|S_{\rm Adj}(4^+)| - 1 = \sqrt{1+(j(0)/(8N))^2}-1 = O(1/N^2)$ (`7.19e-4` at $\lambda=0.50, N=100$; `8.09e-3` at $\lambda=0.00, N=100$).
   - In the finite-$N$ bootstrap (`C1`–`C3`, `S3`–`S6`), $\lambda=0$ gives `max g_B^2 = 81.04..95.44` (`ratio 0.607..0.715` for $N=10..500$, all `[optimal]`), while $\lambda\in\{0.25, 0.50, 0.75\}$ are strongly suppressed near zero (`0.018..0.603` at $N=10$, `0.142..3.301` at $N=100$; `24.81` at $\lambda=0.50, N=500$, all `optimal_inaccurate` due to tangent-circle conditioning `C_d * sqrt(2*viol_Adj)`).

---

## 2. Exact Formula Audit: `2210.07272` and `1404.6373`

### 2.1 Modified identity, crossing, framing phases, and $\nu_c$ (`arXiv:2210.07272`)

Verified directly against `.tmp/pc003683_src/2210/finalsubmit.tex` and HTML equation numbers in `.tmp/arxiv_html/2210.07272.html`:

- **Unitarity & modified identity** (eqs. (8)–(9), `cosinid`; eq. (123), `smatrixformth`):
  $$\mathcal{S}_c = \mathcal{S}_{\rm id}\cos(\pi\nu_c) + i\tau_c, \qquad c\in\{I, \mathrm{Adj}, s, a\},$$
  with $\nu_I = 2h_F - h_I = 2h_F$, $\nu_{\rm Adj} = 2h_F - h_{\rm Adj}$, $\nu_{s,a} = 2h_F - h_{s,a}$ (`fluxnu`), and renormalized level $\kappa = \mathrm{sgn}(k)(|k|+N)$, $q = e^{2\pi i/\kappa}$, $\lfloor m\rfloor_q = \frac{\sin(\pi m/\kappa)}{\sin(\pi/\kappa)}$, $\lambda = N/\kappa$.
- **Anyonic phase parameters** (App. B/F, HTML eqs. (204)–(206); labels `nuone`, `nutwo`, `nusu`):
  - Type I $U(N)_k$ (eq. (204)): $\nu_s = -1/\kappa$, $\nu_a = +1/\kappa$, $\nu_{\rm Adj} = 0$, $\nu_I = \lambda$.
  - Type II $U(N)_k$ (eq. (205)): $\nu_s = -1/\kappa$, $\nu_a = +1/\kappa$, $\nu_{\rm Adj} = +1/(|k|\kappa)$, $\nu_I = \lambda + 1/(|k|\kappa)$.
  - $SU(N)_k$ (eq. (206)): $\nu_s = -1/\kappa$, $\nu_a = +1/\kappa$, $\nu_{\rm Adj} = -1/(N\kappa)$, $\nu_I = \lambda - 1/(N\kappa)$.
  The $O(1/(N\kappa))$ and $O(1/(|k|\kappa))$ shifts vanish as $O(1/N^2)$ in the 't Hooft limit.
- **Framing phase and phase-free $q$-deformed crossing** (eq. (115), `Smattrq`; eq. (122), `Smattrqth`; eq. (10), `Smattrqintro`; App. C):
  In vertical framing, the raw crossing relation acquires $e^{\pi i(h_{I/{\rm Adj}}-2h_F)} = e^{-\pi i\nu_{I/{\rm Adj}}}$ (and in general sheet choice $e^{(2n-1)\pi i\nu_{I/{\rm Adj}}}$). This overall phase multiplies both $\mathcal{S}_{\rm id}\cos(\pi\nu_c)$ and $i\tau_c$, so it drops out of the physically equivalent phase-free crossing relations (eq. (10) = eq. (122)):
  $$\tau_I = \frac{\lfloor N+1\rfloor_q}{\lfloor 2\rfloor_q}\tau_s + \frac{\lfloor N-1\rfloor_q}{\lfloor 2\rfloor_q}\tau_a = C_d \tau_d + C_e \tau_e, \qquad \tau_{\rm Adj} = \frac{\tau_s - \tau_a}{\lfloor 2\rfloor_q} = C_A \tau_e,$$
  where $\tau_s = \tau_d + \tau_e$, $\tau_a = \tau_d - \tau_e$, and
  $$C_d = \frac{\sin(\pi\lambda)}{\sin(\pi/\kappa)}, \qquad C_e = \frac{\cos(\pi\lambda)}{\cos(\pi/\kappa)}, \qquad C_A = \frac{1}{\cos(\pi/\kappa)}.$$
  For $U(N)$ index contraction $\tau_{FF} = \tau_d\,\delta_{ik}\delta_{jl} + \tau_e\,\delta_{il}\delta_{jk}$ crossed via $[1,-3\to 4,-2]$ ($q_1=p_1, q_2=-p_3, q_3=p_4, q_4=-p_2$), we verified numerically that $(s_{FF},t_{FF},u_{FF}) = (u_{FA},s_{FA},t_{FA})$ and $\det(p_1,-p_3,p_4) = +\det(p_1,p_2,p_3)$, so $E_{FF} = +E_{FA}$.
- **Strict 't Hooft limit** (eq. (124), `crossthoft`): with $\tilde\tau_{s,a} = N\tau_{s,a}$,
  $$\tau_I = \frac{\sin(\pi\lambda)}{\pi\lambda}\frac{\tilde\tau_s + \tilde\tau_a}{2}, \qquad \tau_{\rm Adj} = \frac{\tilde\tau_s - \tilde\tau_a}{2N} = O(1/N),$$
  and $\cos(\pi\nu_I)\to \cos(\pi\lambda)$, $\cos(\pi\nu_{\rm Adj,s,a})\to 1$.
- **Relativistic Aharonov–Bohm term & partial-wave normalization** (eq. `psipnn`, L2078–2099; `1404.6373` eqs. `(smatrix)`, `(punit)`, `(form)`, `(nrtwc)`):
  In `2210.07272` L2080, L2095,
  $$h(\theta) = 2\pi\delta(\theta)\cos(\pi\nu) - \sin(\pi\nu)\operatorname{Pv}\cot\frac{\theta}{2} + f(\theta), \qquad \cot\frac{\theta}{2} = \frac{1}{i}\left(\sum_{n>0}e^{in\theta} - \sum_{n<0}e^{in\theta}\right),$$
  so the partial waves $S_c^{(m)}(s) = \frac{1}{2\pi}\int_0^{2\pi} e^{-im\theta} h_c(\theta)\,d\theta$ have identity + AB piece
  $$S_c^{(m)}(s) = \cos(\pi\nu_c) + i\,\mathrm{sgn}(m)\sin(\pi\nu_c) + i f_c^{(m)}(s) = e^{+i\,\mathrm{sgn}(m)\pi\nu_c} + i f_c^{(m)}(s),$$
  where $\mathrm{sgn}(0) = 0$. In `1404.6373` conventions ($S = 8\pi\sqrt{s}\,\delta(\theta) + iT$, $T_S(\sqrt{s},\theta) = 4i\sqrt{s}\sin(\pi\lambda_B)\cot(\theta/2) + W_1(\sqrt{s}) - 8\pi i\sqrt{s}(\cos\pi\lambda_B - 1)\delta(\theta)$), dividing by $4\sqrt{s}$ gives $2\pi\delta(\theta)\cos(\pi\lambda_B) - \sin(\pi\lambda_B)\cot(\theta/2) + \frac{i}{4\sqrt{s}}W_1(\sqrt{s})$: **identical sign** ($\nu_I = +\lambda_B$, no sign flip between `2210.07272` eq. (2095) and `1404.6373` eq. `(nrtwc)`!). For identical particles ($T_s, T_a$), the phase-space denominator is $16\pi\sqrt{s}$, with $m$ restricted to even ($s$) or odd ($a$) integers, and $\mathcal{S}^e_{id}, \mathcal{S}^o_{id}$ from `2210.07272` App. B.2 eq. `(ident)` supply $\delta(\theta)\pm e^{\pi i(2h_F-h_{s,a})\epsilon}\delta(\theta-\pi)$.

### 2.2 Exact finite-$(N,k)$ $q$-deformed crossing of relativistic AB terms

With $E(p_1,p_2,p_3) = \mathrm{sgn}(\epsilon_{\mu\nu\rho}p_1^\mu p_2^\nu p_3^\rho) = \pm 1$ (`1404.6373` eq. `(smatrix)` L666, and $2|\epsilon_{\mu\nu\rho}p_1^\mu p_2^\nu p_3^\rho| = \sqrt{stu}$ matching `CS.tex:2258-2265`), the CM-frame forms are $E\sqrt{su/t} = \sqrt{s}\cot(\theta/2)$, $E\sqrt{st/u} = \sqrt{s}\tan(\theta/2)$, and $E\sqrt{tu/s} = \frac{s-4}{2\sqrt{s}}\sin\theta$. Using the exact trigonometric identities (verified to $\le 1.34\times 10^{-51}$ at 50 digits for $(N,k) \in \{(3,5),(5,7),(10,10),(20,60),(50,50),(100,100)\}$ in `exact_verification.json`):
$$(c_{I,s}+c_{I,a})\sin\frac{\pi}{\kappa} = \sin(\pi\lambda), \quad (c_{I,a}-c_{I,s})\sin\frac{\pi}{\kappa} = -\cos(\pi\lambda)\tan\frac{\pi}{\kappa}, \quad (c_{A,s}+c_{A,a})\sin\frac{\pi}{\kappa} = 0, \quad (c_{A,a}-c_{A,s})\sin\frac{\pi}{\kappa} = -\tan\frac{\pi}{\kappa},$$
the AB structures in `FF` map identically to
$$T_I^{\rm AB} = 4i\sin(\pi\lambda)\,E_{FA}\sqrt{\frac{s_{FA}u_{FA}}{t_{FA}}} - 4i\cos(\pi\lambda)\tan\frac{\pi}{\kappa}\,E_{FA}\sqrt{\frac{t_{FA}u_{FA}}{s_{FA}}}, \qquad T_{\rm Adj}^{\rm AB} = -4i\tan\frac{\pi}{\kappa}\,E_{FA}\sqrt{\frac{t_{FA}u_{FA}}{s_{FA}}},$$
reproducing `1404.6373` eq. `(smuc)` ($\frac{4i\pi}{k_B}E\sqrt{tu/s}$) as $\kappa\to\infty$ (up to the overall sign convention of $E$ / $k_B$). Notice that the $\cot(\theta/2)$ forward singularity vanishes identically in $\mathrm{Adj}$ (matching $\nu_{\rm Adj}=0$ in Type I $U(N)_k$) and equals $\sin(\pi\lambda)$ in $I$ (matching $\nu_I = \lambda$). Note that the regular $O(1/\kappa)$ piece $\propto E\sqrt{tu/s}$ is **not** unitarized by itself at finite $(N,k)$: preliminary prototype runs including it directly in finite-$N$ unitarity constraints were infeasible with violation $\sim O(1/N^2)$ (`1.0e-4` at $N=10$ down to `1.5e-6` at $N=100$ for $\lambda=0.25$).

### 2.3 Exact large-$N$ $U(N)$ fundamental S-matrix (`arXiv:1404.6373`) & documented typos

Define the one-loop scalar bubble (`1404.6373` eq. `(acH)`):
$$H^M(s) = \frac{1}{8\pi\sqrt{s}}\ln\frac{\frac{1}{2}+\frac{1}{\sqrt{s}}}{-\frac{1}{2}+\frac{1}{\sqrt{s}}} = \frac{1}{4\pi\sqrt{s}}\operatorname{arctanh}\frac{\sqrt{s}}{2}, \qquad s\in\mathbb{C}\setminus[4,\infty),$$
with $H^M(0) = \frac{1}{8\pi}$ and $H^M(s+i0) = \frac{1}{8\pi\sqrt{s}}\!\left(\ln\frac{\sqrt{s}+2}{\sqrt{s}-2} + i\pi\right)$ for $s>4$. Writing $a(s) = 4\pi\lambda\sqrt{s}$, $\alpha(s) = a(s) H^M(s) = \lambda\operatorname{arctanh}(\sqrt{s}/2)$, and $\tilde b_4 = 2\pi\lambda^2 - b_4$ (with smooth limit $\tilde b_4 \to -b_4$ at $\lambda\to 0$), the final corrected regular singlet amplitude (`1404.6373` §7.2 eqs. `(conject1)`, `(nrtwc)`) is:
$$T_*(s;\lambda,\tilde b_4) = 4\sqrt{s}\sin(\pi\lambda)\frac{\tilde b_4\cosh\alpha(s) - a(s)\sinh\alpha(s)}{a(s)\cosh\alpha(s) - \tilde b_4\sinh\alpha(s)} = \frac{\sin(\pi\lambda)}{\pi\lambda}\frac{N(s)}{D(s)},$$
where $D(s) = \cosh\alpha(s) - \tilde b_4\frac{\sinh\alpha(s)}{a(s)}$ and $N(s) = \tilde b_4\cosh\alpha(s) - a(s)\sinh\alpha(s)$. In the $\lambda\to 0$ limit, $T_*(s;0,\tilde b_4) = \frac{\tilde b_4}{1-\tilde b_4 H^M(s)} = \frac{-b_4}{1+b_4 H^M(s)}$.

- **Exact unitarity:** On $s+i0>4$, $\alpha(s+i0) = \alpha_R(s) + i\frac{\pi\lambda}{2}$, so $\alpha(s+i0) - i\pi\lambda = \overline{\alpha(s+i0)}$ and
  $$S_*^{(0)}(s+i0) = \cos(\pi\lambda) + \frac{i}{4\sqrt{s}}T_*(s+i0) = \frac{\overline{D(s+i0)}}{D(s+i0)}, \qquad |S_*^{(0)}(s+i0)| = 1.$$
  Verified to $1.863\times 10^{-42}$ at 50 digits (`exact_verification.json`).
- **Critical boson $\equiv$ massive fermion (Bose–Fermi duality, `dualitymap`):** For $b_4\to +\infty$ ($\tilde b_4\to -\infty$),
  $$T_*^{(\infty)}(s;\lambda) = -4\sqrt{s}\sin(\pi\lambda)\coth\alpha(s) \xrightarrow{\lambda\to 0} -\frac{1}{H^M(s)}.$$
  Under $k_F=-k_B$, $N_F=|k_B|-N_B$, $\lambda_B = \lambda_F - \mathrm{sgn}(\lambda_F)$ ($|\lambda_B|+|\lambda_F|=1$), and exact analytic continuation $q = \sqrt{-t}\to -i\sqrt{s+i0}$, we verify $S_S^B(s;\lambda_B,b_4\to\infty) = -S_S^F(s;\lambda_F)$ to $2.113\times 10^{-50}$ at 50 digits.
- **Threshold-pole $\equiv$ dual fermion identity:** Setting $\tilde b_4 = 8\pi\lambda$ places the pole at $s_B = 4$ ($b_4^{\rm crit} = -2\pi\lambda(4-\lambda)$). Using $4\pi\sqrt{s}H^M(s) = \operatorname{arctanh}(\sqrt{s}/2)$ gives $\tanh(\operatorname{arctanh}(\sqrt{s}/2)) = \sqrt{s}/2$, so
  $$T_*^{\rm thresh}(s;\lambda) = T_*(s;\lambda,8\pi\lambda) = -T_*^{(\infty)}(s;1-\lambda),$$
  verified to $1.069\times 10^{-48}$ at 50 digits.
- **Analyticity & bound-state pole:** $T_*$ is real-analytic on $\mathbb{C}\setminus[4,\infty)$ with no left-hand cut (disc and $\mathrm{Im}$ on $s<0$ $\le 5.90\times 10^{-44}$, winding $3.20\times 10^{-51}$, Cauchy error $2.99\times 10^{-48}$). A singlet bound-state pole at $s_B\in(0,4)$ requires $\tilde b_4^* = a(s_B)\coth\alpha(s_B)$ (with $\tilde b_4^* = 1/H^M(s_B)$ at $\lambda=0$), corresponding to $b_4\in(-2\pi(4-\lambda^2), -2\pi\lambda(4-\lambda))$, verified to $10^{-16}$ at $s_B=0$ and $(4-s_B)^\lambda$ as $s_B\to 4^-$ (`b4` at $s_B = 4 - 10^{-30}$ matches $-2\pi\lambda(4-\lambda)$ to `1.99e-7, 6.28e-15, 1.49e-22` for $\lambda=0.25, 0.50, 0.75$, verified in `verify_exact_and_theorems.py`). At $\lambda=\pm 1/2$,
  $$T_*(s;\pm 1/2, \tilde b_4^*) = 4(2+\sqrt{4-s})\frac{\sqrt{4-s}+\sqrt{4-s_B}}{\sqrt{4-s}-\sqrt{4-s_B}}, \qquad g_{B,*}^2 = -\operatorname*{Res}_{s=s_B} T_*(s) = 16(4-s_B)(2+\sqrt{4-s_B}).$$
- **Typos documented in `arXiv:1404.6373` (verified against `.tmp/pc003683_src/1404/CS.tex`):**
  1. Eq. `(htg)` (`CS.tex:991`) writes $\sqrt{t/u}$ instead of $\sqrt{u/t}$ for the forward AB pole (eq. `(stucm)` L715 gives $u/t=\cot^2(\theta/2)$).
  2. Eq. `(ttriali)` (`CS.tex:1609`) carries a stray factor of $i$ multiplying the non-AB fraction (distributed from $4i\sqrt{s}$ relative to `(ttrial)` L1596 and `(nrtwc)` L2968). *(Note: eq. `(ttrial)` L1588 itself is an intentional intermediate definition, and eq. `(nrtwc)` L2972 is **exact** as written because $e^{i\pi\lambda_B}$ is already extracted for $s>4c_B^2$, leaving $\frac{1}{2}-\frac{c_B}{\sqrt{s}}>0$.)*
  3. Eqs. `(conjectf)` (`CS.tex:1621`) and `(FSchn)` (`CS.tex:3079`) write $\sqrt{st/u}$ instead of $\sqrt{su/t}$ (with opposite relative sign to the non-AB term: $-4\sin(\pi\lambda_F)E\sqrt{su/t}$), omit a factor of $i$ before $4\sqrt{s}$, and write $\exp\!\big(-2i(\lambda_F-\mathrm{sgn}(m_F))\tan^{-1}(\sqrt{s}/2|c_F|)\big)$ instead of $\exp\!\big(+2i(\lambda_F-\mathrm{sgn}(m_F))\tan^{-1}(-i\sqrt{s+i0}/2|c_F|)\big)$ (matching $q=\sqrt{-t}\to -i\sqrt{s+i0}$ and $-S_S^B$).

---

## 3. Exact Analytic Theorems

### Theorem 1 (Single-channel optimality and uniqueness of `1404.6373` for $g_B^2$)

**Statement.** Fix $\lambda\in(-1,1)$ and $s_B = m_B^2 \in (0,4)$. Let $T(s)$ be any real-analytic function on $\mathbb{C}\setminus[4,\infty)$ with a single simple pole at $s=s_B$ of residue $-g_B^2$ ($g_B^2\ge 0$), growth $T(s) = o(|s|)$ as $|s|\to\infty$, bounded threshold behavior $T(s)=O(1)$ as $s\to 4$, and partial-wave unitarity $|S_0(s+i0)| = |\cos(\pi\lambda) + \frac{i}{4\sqrt{s}}T(s+i0)| \le 1$ for $s>4$. Then
$$g_B^2 \;\le\; g_{B,*}^2(s_B,\lambda) := -\operatorname*{Res}_{s=s_B} T_*(s;\lambda,\tilde b_4^*),$$
with equality **if and only if** $T(s) \equiv T_*(s;\lambda,\tilde b_4^*)$.

**Proof.** Define the kernel
$$K(s;s_B,\lambda) := \frac{\pi\lambda}{\sin(\pi\lambda)}\,D(s;\tilde b_4^*,\lambda)^2, \qquad D(s;\tilde b_4^*,\lambda) = \cosh\alpha(s) - \tilde b_4^*\frac{\sinh\alpha(s)}{4\pi\lambda\sqrt{s}}$$
(at $\lambda=0$, $K(s) = (1 - H^M(s)/H^M(s_B))^2$).
1. *Analyticity:* Since $H^M(s) = \frac{1}{8\pi} + \frac{s}{96\pi} + O(s^2)$ is analytic on $\mathbb{C}\setminus[4,\infty)$ and $\cosh(\alpha)$, $\sinh(\alpha)/\sqrt{s}$ are even functions of $\sqrt{s}$, $K(s)$ is real-analytic on $\mathbb{C}\setminus[4,\infty)$ with no cut on $s\le 0$ and no singularity at $s=0$.
2. *Double zero at $s_B$:* By definition of $\tilde b_4^*$, $D(s_B) = 0$. Since $D'(s_B) = \partial_s\big(\cosh\alpha - \tilde b_4^*\frac{\sinh\alpha}{a}\big)\big|_{s_B} \neq 0$ (verified directly because $T_*$ has a simple pole at $s_B$), $K(s) = c(s-s_B)^2 + O((s-s_B)^3)$ with $c = \frac{\pi\lambda}{\sin\pi\lambda}(D'(s_B))^2 > 0$.
3. *Asymptotics:* As $s\to 4^-$, $\alpha(s) = \frac{\lambda}{2}\ln\frac{4}{4-s} + O(1)$, so $K(s) = O((4-s)^{-|\lambda|})$ for $\lambda\neq 0$ (and $O(\ln^2(4-s))$ at $\lambda=0$); since $|\lambda|<1$, the keyhole circle of radius $\epsilon$ around $s=4$ contributes $O(\epsilon^{1-|\lambda|})\to 0$ (or $O(\epsilon\ln^2\epsilon)\to 0$ at $\lambda=0$). As $|s|\to\infty$ ($\operatorname{Im} s\gtrless 0$), $\alpha(s)\to \pm i\frac{\pi\lambda}{2}$ and $\sinh(\alpha)/\sqrt{s}\to 0$, so $K(s) \to \frac{\pi\lambda}{2}\cot\frac{\pi\lambda}{2} > 0$ (limit $1$ at $\lambda=0$).
4. *Phase alignment on the cut:* On $s+i0>4$, $S_*^{(0)}(s+i0) = \overline{D(s+i0)}/D(s+i0)$, so
   $$K(s+i0) = \rho_K(s)\,S_*^{(0)}(s+i0)^*, \qquad \rho_K(s) := \frac{\pi\lambda}{\sin(\pi\lambda)}|D(s+i0)|^2 > 0.$$
5. *Cauchy identity:* Apply Cauchy's theorem to $F(s) = \frac{K(s)[T(s)-T_*(s)]}{(s-s_B)^2}$ on $\mathbb{C}\setminus[4,\infty)$. The arc at $\infty$ vanishes since $F(s) = o(|s|^{-1})$, and the residue at $s_B$ is $c(g_{B,*}^2 - g_B^2)$. Real-analyticity gives
   $$c\,(g_{B,*}^2 - g_B^2) = \frac{1}{\pi}\int_4^\infty \frac{\operatorname{Im}\!\big[K(s+i0)(T(s+i0)-T_*(s+i0))\big]}{(s-s_B)^2}\,ds.$$
   Substituting $K(s+i0) = \rho_K S_*^*$ and $T - T_* = -4i\sqrt{s}(S_0 - S_*)$ with $|S_*|=1$ gives $\operatorname{Im}[K(T-T_*)] = 4\sqrt{s}\,\rho_K\,[1 - \operatorname{Re}(S_*^* S_0)] = 2\sqrt{s}\,\rho_K\,[1 - |S_0|^2 + |S_0 - S_*|^2]$, hence
   $$c\,(g_{B,*}^2 - g_B^2) = \frac{2}{\pi}\int_4^\infty \frac{\sqrt{s}\,\rho_K(s)}{(s-s_B)^2}\Big(1 - |S_0(s)|^2 + |S_0(s) - S_*(s)|^2\Big)\,ds \;\ge\; 0.$$
6. *Uniqueness:* Equality forces $S_0(s) = S_*(s)$ a.e. on $s>4$, hence $T\equiv T_*$ on $\mathbb{C}\setminus[4,\infty)$. $\square$

*(All properties of $K(s)$ are numerically confirmed to 26–52 digits for $\lambda\in\{0,0.1,0.25,0.5,0.75,0.9,-0.4\}$ in Table 1 below.)*

### Theorem 2 (Single-channel pole-free amplitude bounds)

**Statement.** Fix $\lambda\in(0,1)$ and $s_*\in(-\infty,4)$. Let $T(s)$ be real-analytic and pole-free on $\mathbb{C}\setminus[4,\infty)$ with $T(s) = o(|s|)$ as $|s|\to\infty$, $T(s)=O(1)$ as $s\to 4$, and $|\cos(\pi\lambda) + \frac{i}{4\sqrt{s}}T(s+i0)|\le 1$ on $s>4$. Then
$$T_*^{(\infty)}(s_*;\lambda) \;\le\; T(s_*) \;\le\; -T_*^{(\infty)}(s_*;1-\lambda) = T_*^{\rm thresh}(s_*;\lambda),$$
with equality on the left iff $T\equiv T_*^{(\infty)}(\cdot;\lambda)$ (critical boson $\equiv$ massive fermion) and on the right iff $T\equiv T_*^{\rm thresh}(\cdot;\lambda)$ (threshold limit $\tilde b_4 = 8\pi\lambda$ $\equiv$ $-T_S^F(\cdot;-\lambda)$). At $\lambda=0$, $T_*^{(\infty)}(s_*;0) = -1/H^M(s_*) \le T(s_*)$ holds identically by the same proof, and $T(s_*)\le 0$ holds under $T(4)=0$ (with equality iff $T\equiv 0$).

**Proof.** Define $K_\infty(s;\lambda) := \frac{\pi\lambda}{\sin(\pi\lambda)}\!\left(\frac{\sinh\alpha(s)}{4\pi\lambda\sqrt{s}}\right)^2$ ($= H^M(s)^2$ at $\lambda=0$). Since $\alpha(s)\to\pm i\frac{\pi\lambda}{2}$ as $|s|\to\infty$, $K_\infty(s) = O(1/s)$, so for $T=o(|s|)$ the arc at $\infty$ of $\frac{K_\infty(s)[T(s)-T_*^{(\infty)}(s)]}{s-s_*}$ vanishes. (By contrast, $K(s;\tilde b_4)$ at finite $\tilde b_4$ is $O(1)$ at $\infty$, so it does *not* prove $T(s_*)\ge T_*(s_*;\tilde b_4)$ without fixing a pole.) On $s+i0>4$, $S_*^{(\infty)} = \overline{\sinh\alpha}/\sinh\alpha$, so $K_\infty(s+i0) = \rho_{K_\infty}(s)(S_*^{(\infty)})^*$ with $\rho_{K_\infty}>0$. On $s_*<4$, $K_\infty(s_*;\lambda) > 0$ (for $s_*<0$, $\sqrt{s_*}=i\sqrt{-s_*}$ gives $\frac{\sin(\lambda\arctan(\sqrt{-s_*}/2))}{\sqrt{-s_*}} > 0$ since $\lambda\in(0,1)$). Cauchy's theorem yields
$$K_\infty(s_*;\lambda)\big[T(s_*) - T_*^{(\infty)}(s_*;\lambda)\big] = \frac{2}{\pi}\int_4^\infty \frac{\sqrt{s}\,\rho_{K_\infty}(s)}{s-s_*}\Big(1 - |S_0|^2 + |S_0 - S_*^{(\infty)}|^2\Big)\,ds \;\ge\; 0,$$
proving the lower bound and uniqueness for all $\lambda\in[0,1)$. For the upper bound at $\lambda\in(0,1)$, the map $(\lambda, T)\mapsto(1-\lambda, -T)$ preserves the unitarity disk because $\cos(\pi(1-\lambda)) + \frac{i}{4\sqrt{s}}(-T) = -\!\left[\cos(\pi\lambda) + \frac{i}{4\sqrt{s}}T\right]$, immediately giving $-T(s_*)\ge T_*^{(\infty)}(s_*;1-\lambda)$. At $\lambda=0$, applying Cauchy's theorem to $\frac{T(s)}{(4-s)(s-s_*)}$ (noting $\lim_{\epsilon\to 0^+} \epsilon K_\infty(s;1-\epsilon) \propto \frac{1}{4-s}$ and $4-(s+i0)=-(s-4)-i0$, with $\operatorname{Im}T(s+i0)\ge 0$ on $s>4$ and $T(4)=0$) gives
$$\frac{T(s_*)}{4-s_*} = -\frac{1}{\pi}\int_4^\infty \frac{\operatorname{Im} T(s+i0)}{(s-4)(s-s_*)}\,ds \;\le\; 0,$$
with equality iff $\operatorname{Im}T\equiv 0$, hence $T\equiv 0$. *(Even without assuming $T(4)=0$, the Herglotz function $w(s) = -1/T(s)$ obeys $\operatorname{Im}w(s+i0)\ge \frac{1}{8\sqrt{s}} = \operatorname{Im}H^M(s+i0)$ on $s>4$; if $T(s_*)>0$, then $w(s)-H^M(s)$ is non-decreasing and cannot remain negative as $H^M(s)\to +\infty$ at $s\to 4^-$, forcing a pole of $T$ in $(s_*,4)$.)* $\square$

### Theorem 3 (Full 2+1D rigidity at $\lambda = \pm 1/2$, strict $N\to\infty$)

**Statement.** At $\lambda = \pm 1/2$ in the strict 't Hooft limit, let $T_I^{\rm reg}(s,t,u)$ be any parity-even amplitude obeying analyticity and unitarity $|e^{+i\,\mathrm{sgn}(m)\pi\lambda} + i f_I^{(m)}(s)| \le 1$ for all $m\in\mathbb{Z}$ and $s\ge 4$. Then $f_I^{(m)}(s) \equiv 0$ identically for all $m\neq 0$ and $s\ge 4$, hence $T_I^{\rm reg}(s,t,u) = T_I^{\rm reg}(s)$ has **no $t$- or $u$-channel cuts**, and Theorems 1 and 2 hold in full 2+1D.

**Proof.** For a parity-even amplitude $T_I^{\rm reg}(s,\theta) = T_I^{\rm reg}(s,-\theta)$, the Fourier modes satisfy $f_I^{(-m)}(s) = f_I^{(m)}(s)$. At $\lambda=\pm 1/2$, $e^{\pm i\pi/2} = \pm i$, so for every $m\ge 1$ the two unitarity constraints read
$$|i + i f_I^{(m)}(s)| = |1 + f_I^{(m)}(s)| \le 1 \qquad\text{and}\qquad |-i + i f_I^{(m)}(s)| = |1 - f_I^{(m)}(s)| \le 1.$$
The closed disks $|w+1|\le 1$ and $|w-1|\le 1$ intersect only at $w = 0$. Therefore $f_I^{(m)}(s) = 0$ identically for all $m\neq 0$ and all $s\ge 4$. Since $T_I^{\rm reg}(s,\theta)$ depends only on $m=0$ on the physical cut, $\partial_\theta T_I^{\rm reg}(s,\theta)\equiv 0$ for all $s\ge 4$, and by analytic continuation $T_I^{\rm reg}(s,t,u)$ is independent of $t$ and $u$ everywhere. $\square$

*(Remark: `1404.6373`'s exact singlet S-matrix has parity-even $T_I^{\rm reg}$ while retaining the parity-odd AB term, so Theorem 3 applies directly to it. A parity-odd piece in $T_I^{\rm reg}$ of the form $i E f_{\rm odd}$ can evade the tangent-disk intersection since $f_I^{(-m)}\neq f_I^{(m)}$; however, independent probe tests by `verify-003683` with pole-free odd basis terms at $\lambda=0.50$ strict large-$N$ stayed at `109.25485..109.25497`, ratio `1.0000`.)*

### Theorem 4 (Finite-$(N,k)$ parity-even no-go for Type I $U(N)_N$ at $\lambda = 1/2$, $N\ge 2$)

**Statement.** Fix any finite $N \ge 2$ in the Type I $U(N)_N$ theory ($\kappa = 2N \ge 4$, $\lambda = N/\kappa = 1/2$, $\nu_I = 1/2$, $\nu_{\rm Adj} = 0$; more generally any theory with $\nu_I = 1/2$, $\nu_{\rm Adj} = 0$, $\kappa \ge 4$). Consider a parity-even amplitude satisfying the phase-free $q$-deformed crossing relations (`2210.07272` eq. (10)) and unitarity in $I, \mathrm{Adj}, s, a$ (with the AB forward singularity removed, dropping the un-unitarized regular $O(1/\kappa)$ AB term). Then $T_I^{\rm reg} = T_{\rm Adj}^{\rm reg} = T_s^{\rm reg} = T_a^{\rm reg} \equiv 0$ identically (in particular $g_B^2 = 0$). *(Note: this theorem does **not** apply to $SU(N)_N$ or Type II $U(N)_N$, where `2210.07272` eqs. (205)–(206) give $\nu_I = \frac{1}{2}\mp\frac{1}{2N^2}$ and $\nu_{\rm Adj}=\mp\frac{1}{2N^2}$, nor to $N=1, \kappa=2$, where $\lfloor 2\rfloor_q=0$ and no adjoint channel exists.)*

**Proof.** At $\lambda = 1/2$, $\cos(\pi\lambda) = 0 \implies C_e = 0$, so eq. (10) reduces to
$$T_I^{\rm reg}(s,t,u) = C_d\,T_d^{\rm reg}(u,s,t), \qquad T_{\rm Adj}^{\rm reg}(s,t,u) = C_A\,T_d^{\rm reg}(u,t,s),$$
with $C_d = 1/\sin(\pi/\kappa) \neq 0$ and $C_A = 1/\cos(\pi/\kappa) \neq 0$ (finite for $\kappa\ge 4$). By Theorem 3, $\nu_I = 1/2$ forces the parity-even $T_I^{\rm reg}(s,t,u) = g(s)$ to depend only on its first argument $s$, so $T_d^{\rm reg}(a_1,a_2,a_3) = C_d^{-1}g(a_2)$. Substituting into the adjoint channel gives $T_{\rm Adj}^{\rm reg}(s,t,u) = (C_A/C_d)\,g(t)$. For $s > 4$ and $t \in (-(s-4), 0) \subset (-\infty,4)$, $g(t)$ is real-analytic and hence purely real (no $s$-channel imaginary part!). Since $\nu_{\rm Adj} = 0$, adjoint unitarity reads $|1 + i f_{\rm Adj}^{(m)}(s)| \le 1$, which for real $f_{\rm Adj}^{(m)}(s)$ is $\sqrt{1 + (f_{\rm Adj}^{(m)}(s))^2} \le 1$, forcing $f_{\rm Adj}^{(m)}(s) = 0$ for all $m$ and all $s>4$. Hence $g(t)\equiv 0$ on $(-\infty,0)$ and therefore identically on $\mathbb{C}\setminus[4,\infty)$. $\square$

*(Thus any nonzero finite-$N$ matter-CS amplitude at $\lambda=1/2$ must include either a parity-odd component in $\mathrm{Adj}$ or the $O(1/N^2)$ $s$-channel cut omitted by the large-$N$ `1404.6373` ansatz; note also that for finite-$N$ $SU(N)_k$ or Type II $U(N)_k$, $\nu_I = \frac{1}{2} \mp O(1/N^2)$ slightly opens the tangent disk.)*

---

## 4. High-Precision Verification of Exact Solutions & Kernels (`exact_verification.json`)

Generated by `verify_exact_and_theorems.py` (`mpmath` at 50 digits):

- Unitarity $\max ||S_I^{(0)}(s+i0)| - 1| = 1.863\times 10^{-42}$.
- Bose–Fermi duality $\max |S_S^B(\lambda_B, b_4\to\infty) + S_S^F(\lambda_F)| = 2.113\times 10^{-50}$.
- Threshold-to-fermion duality $\max |T_*^{\rm thresh}(s;\lambda) + T_*^{(\infty)}(s;1-\lambda)| = 1.069\times 10^{-48}$.
- Analyticity: max LHC disc & $|\mathrm{Im}|$ $= 5.904\times 10^{-44}$, max $|\text{winding}| = 3.204\times 10^{-51}$, max Cauchy error $= 2.995\times 10^{-48}$.
- Finite-$(N,k)$ $q$-deformed AB crossing error (Type I $U(N)_k$, $(N,k)\in\{(3,5),(5,7),(10,10),(20,60),(50,50),(100,100)\}$): $\le 1.336\times 10^{-51}$.

**Table 1: Theorem 1 kernel $K(s; s_B=2, \lambda)$ and Theorem 2 kernel $K_\infty(s;\lambda)$ ($s_*=4/3$).**

| $\lambda$ | $|K(s_B)|$ | $|K'(s_B)|$ | $c$ | Cauchy rel. err (Th. 1) | $\min(K/S_*^*)$ | max phase err | $K_\infty(4/3)$ | Cauchy rel. err (Th. 2) | $[T_*^{(\infty)}, T_*^{\rm thresh}](4/3)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0e+00 | 3.2e-54 | 0.022843 | 4.29e-34 | 0.9995 | 1.90e-42 | 0.002059 | 1.63e-33 | $[-22.036232, 0.000000]$ |
| 0.10 | 0.0e+00 | 3.3e-52 | 0.022767 | 1.01e-30 | 0.9913 | 2.06e-42 | 0.002097 | 1.05e-31 | $[-21.706854, 2.683956]$ |
| 0.25 | 0.0e+00 | 4.6e-52 | 0.022339 | 3.50e-26 | 0.9478 | 2.83e-42 | 0.002308 | 5.04e-27 | $[-20.018472, 7.142295]$ |
| 0.50 | 0.0e+00 | 5.8e-53 | 0.020333 | 6.87e-18 | 0.7854 | 5.00e-42 | 0.003353 | 1.58e-18 | $[-14.531973, 14.531973]$ |
| 0.75 | 0.0e+00 | 1.3e-52 | 0.014829 | 2.38e-09 | 0.4880 | 7.49e-42 | 0.007438 | 8.19e-10 | $[-7.142295, 20.018472]$ |
| 0.90 | 0.0e+00 | 5.1e-52 | 0.007749 | 3.55e-04 | 0.2239 | 8.99e-42 | 0.021154 | 1.51e-04 | $[-2.683956, 21.706854]$ |
| -0.40 | 0.0e+00 | 1.2e-52 | 0.021395 | 2.97e-21 | 0.8648 | 4.05e-42 | — | — | — |

*(Note: The gradual rise in numerical quadrature error at $\lambda=0.90$ is purely from the integrable $(4-s)^{-0.9}$ threshold singularity in `mp.quad`; `K_inf_num` agrees with $\frac{\pi\lambda}{2}\cot\frac{\pi\lambda}{2}$ to 12+ digits for all $\lambda$.)*

**Table 2: Exact `1404.6373` finite-$N$ unitarity residual in the adjoint channel ($s_B=2$, $|S_{\rm Adj}(4^+)|-1 = \sqrt{1+(j(0)/(8N))^2}-1$).**

| $\lambda$ | $j(0)$ | $N=10$ viol. | $N=100$ viol. | $N^2\times\text{viol.}$ ($N=100$) |
|---:|---:|---:|---:|---:|
| 0.00 | $+101.9789$ | $6.202\times 10^{-1}$ | $8.092\times 10^{-3}$ | $80.92$ |
| 0.25 | $-32.4991$ | $7.937\times 10^{-2}$ | $8.248\times 10^{-4}$ | $8.25$ |
| 0.50 | $-30.3379$ | $6.949\times 10^{-2}$ | $7.188\times 10^{-4}$ | $7.19$ |
| 0.75 | $-27.6751$ | $5.815\times 10^{-2}$ | $5.982\times 10^{-4}$ | $5.98$ |

---

## 5. Numerical 2+1D $\rho$-Disk S-Matrix Bootstrap

### 5.1 Setup

We use the conformal map $\rho(z) = \frac{\sqrt{4-s_0}-\sqrt{4-z}}{\sqrt{4-s_0}+\sqrt{4-z}}$ ($s_0 = 2$ in Suite A; $s_0 = 4/3$ in Suites B–C), solved with `cvxpy` + `CLARABEL` (`tol=1e-10` in Suite A, `1e-9` in Suite B, `1e-8` in Suite C).
- **Suite A (single-channel, no $t,u$ cuts):** $T(s) = \frac{g_B^2}{s_B-s} + c_\infty\sqrt{4-s} + \sum_{n=0}^{N_{\max}} c_n\rho(s)^n$, constrained on $M_{\rm grid}$ points $\phi_j = \pi(j+\frac{1}{2})/M_{\rm grid}$ and tested out-of-sample on a 2000-point grid.
- **Suite B (full 2+1D strict $N\to\infty$, `2210.07272` eq. (124)):** Direct amplitude $T_d^{\rm reg}(s,t,u)$ built from pole $1/(s_B-t)$ (omitted if pole-free), threshold square roots $\sqrt{4-s},\sqrt{4-t},\sqrt{4-u}$, univariate $\rho(s)^n, \rho(t)^n, \rho(u)^n$ ($n\le N_1$), and bivariate cross-terms $\rho(a)^p\rho(b)^q$ ($p+q\le N_2$, $p,q\ge 1$). Crossing $[1,-3\to 4,-2]$ sets $T_I^{\rm reg} = \frac{\sin\pi\lambda}{\pi\lambda} T_d^{\rm reg}(u,s,t)$, $N T_{\rm Adj}^{\rm reg} = T_d^{\rm reg}(u,t,s)$, and $N T_{s,a}^{\rm reg} = T_d^{\rm reg}(s,t,u) \pm T_d^{\rm reg}(s,u,t)$. The physical $s$-grid combines $M_s$ uniform-in-$\phi$ points with `geomspace(1e-6, 1e8, 30)` above threshold (preventing the high-$s$ Runge cheating seen in coarse-grid prototypes). Constraints impose $|e^{i\,\mathrm{sgn}(m)\pi\lambda} + i f_I^{(m)}(s)|\le 1$, $\operatorname{Im} f_{\rm Adj}^{(m)}(s)\ge 0$, $\operatorname{Im} f_s^{(2r)}(s)\ge 0$, $\operatorname{Im} f_a^{(2r+1)}(s)\ge 0$ for $|m|\le m_{\max}$ with $K_\theta$ angle quadrature points. Out-of-sample checks use 150 $s$-points (from $4+10^{-7}$ to $10^{10}$), $K_\theta=80$, and $|m|\le m_{\max}+8$.
- **Suite C (full 2+1D finite-$N$ $q$-deformed crossing, `2210.07272` eq. (10)):** Imposes exact `C_d, C_e, C_A`, exact $\cos(\pi\nu_c)$ and AB phases $(\nu_s,\nu_a,\nu_{\rm Adj},\nu_I)=(-1/\kappa,+1/\kappa,0,\lambda)$ in all 4 channels (dropping the un-unitarized regular $O(1/\kappa)$ AB term $\propto E\sqrt{tu/s}$, and using integer even/odd $m$ in $s,a$ which approximates the $O(1/\kappa)$ braiding phase $e^{\pi i\nu_{s,a}\epsilon}$ in `2210.07272` eq. `(ident)`), plus parity-odd basis terms `1j*E/(2+sqrt(4-a))^2 * {1, rho(a)}` and `1j*E/((2+q1)(2+q3))` (`add_odd=True`, except `C3`/`S3` which test parity-even `add_odd=False`). Crossing signs use $E_{FF} = +E_{FA}$ (`BdFA` gets `+esq`, `BeFA` gets `-esq`), verified numerically and fixed in `bootstrap_cs.py` prior to generating the final Suite C JSON data. *(Note: `esq = 0.5*(S-4)*sqrt(S)*sin(TH) = E*sqrt(stu) = 2*det(p1,p2,p3)`, a harmless constant factor of 2 in a linear basis element; Suite B and C3 use `add_odd=False` and were unaffected by the `esq` sign fix.)*

### 5.2 Suite A results (`bootstrap_results.json` & `supplemental_results.json`)

**Table 3 (A1): Single-channel convergence for `max g_B^2` at $s_B = 2.0$ (including $N_{\max}=160$ beyond $120$).**

| $\lambda$ | $N_{\max}$ | $M_{\rm grid}$ | Boot $g_B^2$ | Exact `1404.6373` | Ratio | OOS viol. | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | 10 | 80 | 130.4987264 | 133.4098985 | 0.97817874 | +8.41e-02 | `optimal` |
| 0.00 | 40 | 200 | 133.0617432 | 133.4098985 | 0.99739033 | +6.48e-02 | `optimal` |
| 0.00 | 80 | 400 | 133.2933956 | 133.4098985 | 0.99912673 | +4.68e-02 | `optimal` |
| 0.00 | 120 | 600 | 133.3505117 | 133.4098985 | 0.99955486 | +3.59e-02 | `optimal` |
| 0.00 | 160 | 800 | 133.3734984 | 133.4098985 | 0.99972716 | +2.85e-02 | `optimal` |
| 0.25 | 10 | 80 | 125.7059044 | 126.9756012 | 0.99000047 | +4.13e-02 | `optimal` |
| 0.25 | 40 | 200 | 126.8433506 | 126.9756012 | 0.99895846 | +2.53e-02 | `optimal` |
| 0.25 | 80 | 400 | 126.9361487 | 126.9756012 | 0.99968929 | +1.51e-02 | `optimal` |
| 0.25 | 120 | 600 | 126.9565717 | 126.9756012 | 0.99985013 | +1.06e-02 | `optimal_inaccurate` |
| 0.25 | 160 | 800 | 126.9643371 | 126.9756012 | 0.99991129 | +7.73e-03 | `optimal_inaccurate` |
| 0.50 | 10 | 80 | 109.2548340 | 109.2548340 | 1.00000000 | -1.67e-11 | `optimal` |
| 0.50 | 80 | 400 | 109.2548340 | 109.2548340 | 1.00000000 | +3.30e-11 | `optimal_inaccurate` |
| 0.50 | 120 | 600 | 109.2548337 | 109.2548340 | 1.00000000 | -2.32e-09 | `optimal_inaccurate` |
| 0.50 | 160 | 800 | 109.2548340 | 109.2548340 | 1.00000000 | +1.91e-12 | `optimal` |
| 0.75 | 10 | 80 | 84.2172526 | 84.4233671 | 0.99755856 | +1.31e-04 | `optimal` |
| 0.75 | 40 | 200 | 84.4088787 | 84.4233671 | 0.99982838 | +5.88e-05 | `optimal` |
| 0.75 | 80 | 400 | 84.4196760 | 84.4233671 | 0.99995628 | +2.03e-05 | `optimal_inaccurate` |
| 0.75 | 120 | 600 | 84.4217167 | 84.4233671 | 0.99998045 | +1.12e-05 | `optimal_inaccurate` |
| 0.75 | 160 | 800 | 84.4224364 | 84.4233671 | 0.99998898 | +6.39e-06 | `optimal_inaccurate` |

*(Full 6-size ladder including $N_{\max}=20, M=120$ is stored in `bootstrap_results.json`. At $\lambda=0.50$, the exact solution is a finite low-degree rational function in $\rho$, explaining machine-precision saturation already at $N_{\max}=10$.)*

**Table 4 (A2): Single-channel $(\lambda, s_B)$ scan at $N_{\max}=80, M_{\rm grid}=400$.**

| $\lambda$ | $s_B=0.5$ (ratio) | $s_B=1.0$ (ratio) | $s_B=2.0$ (ratio) | $s_B=3.0$ (ratio) | $s_B=3.5$ (ratio) |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 256.9442 (0.99941) | 214.0090 (0.99934) | 133.2934 (0.99913) | 60.7352 (0.99857) | 28.3887 (0.99765) |
| 0.25 | 246.4339 (0.99980) | 204.8592 (0.99977) | 126.9361 (0.99969) | 57.3265 (0.99947) | 26.5705 (0.99907) |
| 0.50 | 216.7664 (1.00000) | 179.1384 (1.00000) | 109.2548 (1.00000) | 48.0000 (1.00000) | 21.6569 (1.00000) |
| 0.75 | 173.7023 (0.99997) | 142.1417 (0.99997) | 84.4197 (0.99996) | 35.3982 (0.99992) | 15.2405 (0.99985) |

*(Exact values in `exact_verification.json`; statuses are `optimal` for $\lambda=0.00, 0.25$ and $(0.50,1.0)$, and `optimal_inaccurate` for the remaining $\lambda=0.50, 0.75$ entries, with OOS viol. $\le 5.5\times 10^{-2}$ at $\lambda=0$, $\le 2.1\times 10^{-2}$ at $\lambda=0.25$, $\le 4.3\times 10^{-11}$ at $\lambda=0.50$, $\le 4.5\times 10^{-5}$ at $\lambda=0.75$.)*

**Table 5 (A3 & S1–S2): Single-channel pole-free $T(s_*)$ at $s_*=4/3$ and $s_*=2.0$ ($N_{\max}=80, M_{\rm grid}=400$).**

| $\lambda$ | $T_{\min}(4/3)$ (exact) | $T_{\max}(4/3)$ (exact) | $T_{\min}(2.0)$ (exact) | $T_{\max}(2.0)$ (exact) |
|---:|---:|---:|---:|---:|
| 0.00 | -22.02948 (-22.03623) | 0.58580\* (0.00000) | -20.14427 (-20.16345) | 0.00159 (0.00000) |
| 0.10 | -21.70170 (-21.70685) | 2.68394 (2.68396) | — | — |
| 0.25 | -20.01667 (-20.01847) | 7.14223 (7.14230) | -18.44357 (-18.44633) | 6.90782 (6.90788) |
| 0.50 | -14.53197 (-14.53197) | 14.53197 (14.53197) | -13.65685 (-13.65685) | 13.65685 (13.65685) |
| 0.75 | -7.14223 (-7.14230) | 20.01667 (20.01847) | -6.90782 (-6.90788) | 18.44357 (18.44633) |
| 0.90 | -2.68394 (-2.68396) | 21.70170 (21.70685) | — | — |

\* **Grid artifact diagnosed and resolved (`S1`):** In `A3` the uniform-in-$\phi$ grid lacked points near $s=4^+$, allowing a near-threshold spike that produced `0.585799` (`os_viol = +1.28e-2`, `optimal`) instead of `0`. Adding logarithmic threshold clustering `geomspace(eps_lo, 1e-2, n_th)` in $\phi$ eliminates the spike cleanly (`S1`, all `optimal_inaccurate` because $S_0\equiv 1$ lies on the boundary):
`n_th=0`: `0.585799` (`os_viol=+1.28e-2`) $\to$ `n_th=20, eps_lo=1e-4`: `0.016246` (`+1.56e-5`) $\to$ `n_th=30, eps_lo=1e-6`: `0.001648` (`+1.52e-6`) $\to$ `n_th=50, eps_lo=1e-8`: `0.001000` (`+8.98e-7`) $\to$ `n_th=60, eps_lo=1e-10`: `0.000701` (`+6.29e-7`); at $N_{\max}=120, M_{\rm grid}=600$: `0.000773` (`+6.86e-7`). (In `S2`, threshold clustering `n_th=40, eps_lo=1e-8` was enabled from the start, giving `T_max(2.0) = 0.00159`.)

**Table 6 (A4): 1D + negative left-hand cut benchmark ($\sigma_-\le 0$ on $s\le 0$, 60 poles in $[10^{-4}, 10^4]$, $N_{\max}=30, M_{\rm grid}=200$).**

| $\lambda$ | 1D+LHC $g_B^2$ | No-LHC exact | Ratio | OOS viol. | Status |
|---:|---:|---:|---:|---:|---|
| 0.00 | 718.0671 | 133.4099 | 5.382 | +6.74e-02 | `optimal` |
| 0.25 | 698.2563 | 126.9756 | 5.499 | +2.94e-02 | `optimal` |
| 0.50 | 636.7613 | 109.2548 | 5.828 | -1.31e-09 | `optimal_inaccurate` |
| 0.75 | 542.7020 | 84.4234 | 6.428 | +8.59e-05 | `optimal` |

This confirms that negative LHC spectral weight (which in 2+1D arises from $u$-channel threshold enhancements) dramatically relaxes the singlet coupling bound whenever it is permitted.

### 5.3 Suite B results: full 2+1D strict $N\to\infty$ bootstrap (`bootstrap_results.json`)

**Table 7 (B1): Multi-channel $\lambda$ scan ($s_B=2.0$, $(N_1,N_2)=(8,4)$, $m_{\max}=10$, $M_s=100$, $K_\theta=48$).**

| $\lambda$ | Boot $g_B^2$ | Exact `1404.6373` | Ratio | OOS `viol_I` (worst $m,s$) | OOS `min ImA` | `non2` coeff | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | 937.2835 | 133.4099 | 7.02559 | +1.44e-03 ($0, 1.3\times 10^2$) | -7.0e-02 | 1.23e+04 | `optimal` |
| 0.05 | 885.1228 | 133.1472 | 6.64770 | +2.70e-03 ($4, 1.9\times 10^3$) | -7.5e-02 | 1.11e+04 | `optimal` |
| 0.10 | 466.1820 | 132.3618 | 3.52203 | +4.40e-03 ($2, 6.2\times 10^3$) | -7.5e-02 | 5.64e+03 | `optimal_inaccurate` |
| 0.12 | 455.5928 | 131.9029 | 3.45400 | +4.39e-03 ($2, 6.2\times 10^3$) | -2.7e-03 | 5.25e+03 | `optimal_inaccurate` |
| 0.15 | 276.4229 | 131.0617 | 2.10910 | +3.87e-03 ($-16, 9\times 10^2$) | -8.3e-04 | 2.23e+03 | `optimal_inaccurate` |
| 0.20 | 125.5480 | 129.2603 | 0.97128 | +4.78e-05 ($0, 17$) | -9.1e-15 | 1.64e-03 | `optimal` |
| 0.25 | 124.2174 | 126.9756 | 0.97828 | +3.62e-05 ($0, 17$) | -9.6e-15 | 1.02e-04 | `optimal` |
| 0.35 | 119.7746 | 121.0532 | 0.98944 | +1.63e-05 ($0, 17$) | -1.1e-14 | 8.64e-04 | `optimal` |
| 0.50 | 109.2549 | 109.2548 | 1.00000 | +4.13e-09 ($-4, 88$) | -6.8e-14 | 3.45e-04 | `optimal` |
| 0.75 | 84.0254 | 84.4234 | 0.99529 | +8.23e-06 ($0, 33$) | -2.4e-11 | 4.76e-04 | `optimal` |

*Sharper angle check (`S5`):* At $\lambda=0.00$, raising $(m_{\max}, K_\theta)$ from $(10,48)$ to $(14,96)$ gives `g_B^2 = 938.2112` (`viol_I = +2.16e-3`, `min ImA = -1.02e-1`, `min Ims = -9.12e-2`, `non2 = 1.23e+4`, `optimal`), confirming the large $\lambda=0$ value is not a low-$K_\theta$ artifact. *(Independently, `verify-003683` also checked `(8,4,m=10,M_s=160,K_th=64,tol=1e-10)` and found `g_B^2 = 937.33` while `viol_I` fell to `+4.27e-4` and `min ImA` dropped 244× to `-2.89e-4`, confirming genuine physics.)*

**Table 8 (B2): Multi-channel convergence over $(N_1, N_2, m_{\max}, M_s, K_\theta)$.**

| $\lambda$ | $(N_1,N_2)$ | $m_{\max}$ | $M_s$ | $K_\theta$ | Boot $g_B^2$ | Ratio | OOS `viol_I` | OOS `min ImA` | `non2` coeff | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | (6,3) | 6 | 80 | 32 | 646.5297 | 4.84619 | +2.14e-03 | -1.6e-02 | 3.87e+03 | `optimal` |
| 0.00 | (8,4) | 10 | 100 | 48 | 937.2835 | 7.02559 | +1.44e-03 | -7.0e-02 | 1.23e+04 | `optimal` |
| 0.00 | (10,5) | 12 | 120 | 64 | 1123.2287 | 8.41938 | +8.55e-04 | -3.2e-02 | 1.85e+04 | `optimal` |
| 0.25 | (6,3) | 6 | 80 | 32 | 123.0505 | 0.96909 | +4.97e-05 | -1.2e-14 | 4.75e-04 | `optimal` |
| 0.25 | (8,4) | 10 | 100 | 48 | 124.2174 | 0.97828 | +3.62e-05 | -9.6e-15 | 1.02e-04 | `optimal` |
| 0.25 | (10,5) | 12 | 120 | 64 | 124.9156 | 0.98378 | +1.40e-05 | -9.7e-15 | 4.39e-04 | `optimal` |
| 0.50 | (6,3) | 6 | 80 | 32 | 109.2549 | 1.00000 | +1.05e-08 | -1.5e-14 | 1.91e-04 | `optimal_inaccurate` |
| 0.50 | (8,4) | 10 | 100 | 48 | 109.2549 | 1.00000 | +4.13e-09 | -6.8e-14 | 3.45e-04 | `optimal` |
| 0.50 | (10,5) | 12 | 120 | 64 | 109.2549 | 1.00000 | +3.37e-09 | -1.3e-14 | 5.21e-04 | `optimal` |
| 0.75 | (6,3) | 6 | 80 | 32 | 83.7877 | 0.99247 | +1.31e-04 | -1.6e-11 | 5.92e-05 | `optimal` |
| 0.75 | (8,4) | 10 | 100 | 48 | 84.0254 | 0.99529 | +8.23e-06 | -2.4e-11 | 4.76e-04 | `optimal` |
| 0.75 | (10,5) | 12 | 120 | 64 | 84.1544 | 0.99681 | +1.91e-05 | -2.4e-14 | 2.48e-04 | `optimal` |

**Table 9 (B3): Multi-channel pole-free $T_I(4/3)$ ($(N_1,N_2)=(8,4)$, $m_{\max}=10$, $M_s=100$, $K_\theta=48$).**

| $\lambda$ | Boot min (exact) | `viol_I` / `non2` | Boot max (exact) | `viol_I` / `non2` | Status (min/max) |
|---:|---:|---:|---:|---:|---|
| 0.00 | -193.6357 (-22.0362) | +1.55e-03 / 6.4e+03 | 65.3104 (0.0000) | +3.78e-03 / 3.7e+03 | `optimal`/`optimal` |
| 0.25 | -19.8487 (-20.0185) | +1.27e-05 / 7.7e-04 | 7.1358 (7.1423) | +8.12e-07 / 1.9e-03 | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | -14.5320 (-14.5320) | +1.24e-08 / 9.4e-04 | 14.5320 (14.5320) | +4.80e-09 / 3.7e-04 | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.75 | -7.1357 (-7.1423) | +9.86e-07 / 2.5e-04 | 19.8486 (20.0185) | +1.33e-05 / 1.1e-03 | `optimal_inaccurate`/`optimal_inaccurate` |

### 5.4 Suite C results: finite-$N$ $q$-deformed crossing (`bootstrap_results.json` & `supplemental_results.json`)

**Table 10 (C1 & C2): Finite-$N$ `max g_B^2` ($s_B=2.0$) and pole-free $T_I(4/3)$ at $(N_1,N_2)=(8,3), m_{\max}=4, M_s=60, K_\theta=32$ (`add_odd=True`).**

| $\lambda$ | $N$ | $C_d$ | Boot $g_B^2$ (ratio to $N\to\infty$) | Status (`C1`) | Pole-free $T_I(4/3)$ ($\lambda=0.50$, `C2`) | Status (`C2`) |
|---:|---:|---:|---:|---|---|---|
| 0.00 | 10 | 10.00 | 81.0433 (0.60748) | `optimal` | — | — |
| 0.00 | 20 | 20.00 | 80.9551 (0.60682) | `optimal` | — | — |
| 0.00 | 50 | 50.00 | 82.7790 (0.62049) | `optimal` | — | — |
| 0.00 | 100 | 100.00 | 87.3022 (0.65439) | `optimal` | — | — |
| 0.00 | 500 | 500.00 | 95.4429 (0.71541) | `optimal` | — | — |
| 0.50 | 10 | 6.39 | 0.6027 (0.00552) | `optimal_inaccurate` | $[-0.8177, 0.0784]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 20 | 12.75 | 1.1418 (0.01045) | `optimal_inaccurate` | $[-0.8133, 0.2186]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 50 | 31.84 | 1.4962 (0.01369) | `optimal_inaccurate` | $[-1.8034, 0.6683]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 100 | 63.66 | 2.1680 (0.01984) | `optimal_inaccurate` | $[-2.0937, 1.2507]$ | `optimal_inaccurate`/`optimal_inaccurate` |
| 0.50 | 500 | 318.31 | 24.8118 (0.22710) | `optimal_inaccurate` | $[-5.7792, 6.2186]$ | `optimal_inaccurate`/`optimal_inaccurate` |

*(Compare `C2` against the $N\to\infty$ exact interval $[-14.5320, 14.5320]$.)*

**Table 11 (S4): Finite-$N$ out-of-sample unitarity checks across $\lambda\in\{0, 0.25, 0.50, 0.75\}$ (`add_odd=True`, denser $s$-grid to $10^8$, $|m|\le 10$).**

| $\lambda$ | $N$ | $g_B^2$ (ratio) | `vI` | `vA` | `vs` | `va` | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.00 | 10 | 81.0433 (0.6075) | +1.2e-03 | +4.6e-05 | +2.6e-06 | +4.6e-05 | `optimal` |
| 0.00 | 50 | 82.7790 (0.6205) | +1.8e-03 | +1.2e-05 | +3.9e-05 | +1.3e-05 | `optimal` |
| 0.00 | 100 | 87.3022 (0.6544) | +5.7e-04 | +1.3e-05 | +1.8e-07 | +7.6e-06 | `optimal` |
| 0.25 | 10 | 0.5300 (0.0042) | +1.8e-06 | +2.3e-06 | +3.3e-06 | +4.2e-07 | `optimal_inaccurate` |
| 0.25 | 50 | 1.5929 (0.0125) | +2.3e-05 | +3.2e-06 | +2.1e-06 | +2.6e-07 | `optimal_inaccurate` |
| 0.25 | 100 | 3.3014 (0.0260) | +3.9e-04 | +3.1e-06 | +7.9e-07 | +6.9e-07 | `optimal_inaccurate` |
| 0.50 | 10 | 0.6027 (0.0055) | +1.2e-06 | +1.4e-06 | +8.6e-06 | +4.5e-07 | `optimal_inaccurate` |
| 0.50 | 50 | 1.4962 (0.0137) | +1.2e-04 | +4.9e-07 | +1.3e-06 | +1.3e-06 | `optimal_inaccurate` |
| 0.50 | 100 | 2.1680 (0.0198) | +1.0e-04 | +7.1e-07 | +1.1e-06 | +3.6e-07 | `optimal_inaccurate` |
| 0.75 | 10 | 0.0181 (0.0002) | +8.1e-07 | +1.8e-07 | +1.3e-06 | +1.1e-06 | `optimal_inaccurate` |
| 0.75 | 50 | 0.1138 (0.0013) | +1.1e-03 | +2.9e-07 | +1.4e-05 | +3.1e-07 | `optimal_inaccurate` |
| 0.75 | 100 | 0.1415 (0.0017) | +5.7e-04 | +2.8e-07 | +3.8e-06 | +5.0e-07 | `optimal_inaccurate` |

**Theorem 4 numerical check (`C3`, `S3`, `S6`):** At $\lambda=0.50, N=10$, parity-even (`add_odd=False`) gives `g_B^2 = 0.17216 -> 0.16826 -> 0.14645 -> 0.14734` for $(m_{\max}, M_s, K_\theta) = (4,60,32), (8,80,48), (12,100,64), (16,120,80)$ (`viol_A = +8.66e-8 -> +1.52e-8`, `optimal_inaccurate`). This residual floor is explained quantitatively by the tangent-circle geometry of $|1 + i f_{\rm Adj}| = \sqrt{1 + f_{\rm Adj}^2} \le 1 + \varepsilon$, which permits real leakage $|f_{\rm Adj}|\sim\sqrt{2\varepsilon}$ (at `tol = 1e-8, 1e-10, 1e-12`, `CLARABEL` hits an internal cone barrier floor giving `g_B^2 = 0.172159`, `max|FA| = 1.79e-4`, `viol_A = +1.37e-7`). With `add_odd=True` refined to $(8,80,48)$ (`S6`), `g_B^2 = 0.5829` (`ratio = 0.00534`, `vI = +2.57e-6`, `vA = +1.38e-6`, `optimal_inaccurate`).

---

## 6. Assumptions, Reproduction, Literature, Weakest Step, and Open Questions

- **Exact assumptions:**
  1. Take `arXiv:2210.07272` eqs. (9), (10), (124), (204)–(206), and the exact relativistic AB singularity as given.
  2. Equal external mass $m=1$ with no anomalous thresholds; elastic 2+1D unitarity $|S_c^{(m)}(s)|\le 1$ on $s\ge 4$; sub-exponential growth $T(s)=o(|s|)$ as $|s|\to\infty$.
  3. Spectrum: either a single singlet bound-state pole at $s_B = m_B^2 \in (0,4)$ (`max g_B^2`) or no bound-state poles (pole-free $T(s_*)$).
  4. Finite-$N$ Suite C tests Type I $U(N)_k$ parameters with the un-unitarized regular $O(1/\kappa)$ AB term $\propto E\sqrt{tu/s}$ dropped and integer even/odd $m$ in $s,a$ (approximating the $O(1/\kappa)$ braiding phase in `2210.07272` eq. `(ident)`).
  5. Note `bootstrap_cs.py` omits `1e-12`-level `optimal_inaccurate` retries; exact solver statuses are printed for every row above.

- **Exact reproduction commands** (2 CPU cores max, <4 GB RAM):
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003683/verify_exact_and_theorems.py
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003683/bootstrap_cs.py
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003683/supplemental_checks.py
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-003683/make_summary_table.py
  ```
  Files generated: [verify_exact_and_theorems.py](file://verify_exact_and_theorems.py), [exact_verification.json](file://exact_verification.json), [bootstrap_cs.py](file://bootstrap_cs.py), [bootstrap_results.json](file://bootstrap_results.json), [supplemental_checks.py](file://supplemental_checks.py), [supplemental_results.json](file://supplemental_results.json), [make_summary_table.py](file://make_summary_table.py). Runtime: `~18-19s` (`verify_exact_and_theorems.py`), `~286-327s` (`bootstrap_cs.py`), `~90-100s` (`supplemental_checks.py`).

- **Closest prior results & searches done:**
  - `arXiv:2210.07272` (Mehta, Minwalla, Patel, Prakash, Sharma, *ATMP* 27 (2023) 193–310): conjectured modified identity & $q$-deformed / large-$N$ crossing rules, no numerical bootstrap.
  - `arXiv:1404.6373` (Jain, Mandlik, Minwalla, Takimi, Wadia, Yokoyama, *JHEP* 04 (2015) 129): exact large-$N$ fundamental boson/fermion $U(N)$ S-matrices.
  - `arXiv:2408.13132` (Copetti, Córdova, Komatsu, *JHEP* 03 (2025) 204): 1+1D non-invertible symmetry bootstrap; explicitly leaves 2+1D matter-CS (`2210.07272`) open.
  - `arXiv:1708.06765` (Paulos, Penedones, Toledo, van Rees, Vieira): standard $\rho$-disk S-matrix bootstrap framework.
  - Web/arXiv searches through Dec 2026 (`2210.07272` bootstrap, `1404.6373` singlet bound state, `Chowdhury:2017vel`, 2024–2026 Chern–Simons S-matrix bootstrap anyon) found no paper executing a 2+1D matter-CS numerical bootstrap with modified crossing or proving optimality of `1404.6373`.

- **Weakest step:**
  1. **No full-2D analytic proof excluding non-factorized $t,u$-channel cuts for $\lambda\in(0,1)\setminus\{1/2\}$:** While Theorem 3 proves $T_I^{\rm reg}(s,t,u)=T_I^{\rm reg}(s)$ rigorously at $\lambda=\pm 1/2$ and a factorized double-dispersion heuristic $h(s)/(M^2-u)$ contradicts $\operatorname{Im}_u T_d\ge 0$ for $\lambda\in(0,1/2]$, general non-factorized amplitudes are only tested numerically (`B1`–`B3`).
  2. **Small-$\lambda$ multi-channel residuals:** At $\lambda\in[0, 0.15]$, `os_viol_I ~ 1.4e-3..4.4e-3` and `os_min_ImA ~ -7e-2..-8e-4` (relative to amplitude scale `~1e4`), with `B1` $\lambda=0.10\text{--}0.15$ returning `optimal_inaccurate` and `B2` $\lambda=0$ still growing (`646 -> 937 -> 1123`). Thus we do not claim a converged continuum value of `max g_B^2` at $\lambda\le 0.15$ or the exact continuum transition point $\lambda_c$.
  3. **Finite-$N$ numerical leak & omitted $O(1/\kappa)$ term:** Double-precision `CLARABEL` cannot resolve the tangent-circle constraint $|1+if_{\rm Adj}|\le 1$ below `viol_A ~ 1e-7..1e-6`, leaving `g_B^2 ~ 0.15..0.60` at $N=10, \lambda=0.50$ (`optimal_inaccurate`), and Suite C omits the un-unitarized regular $O(1/\kappa)$ AB piece.
  4. **Suite C parity-odd basis completeness:** Only 7 odd basis functions were included; at $\lambda=0.50, N=10$, `add_odd=True` gives `0.583` (`S6`, `vA = +1.38e-6`, `optimal_inaccurate`), so we cannot distinguish a tiny genuine parity-odd solution from numerical tangent-circle leakage.

- **What remains open:**
  - Analytic determination of whether a sharp critical coupling $\lambda_c \in (0, 0.20]$ separates the $u$-cut-relaxed regime from exact `1404.6373` rigidity in the continuum strict-$N\to\infty$ bootstrap (and full non-factorized 2D proof for $\lambda > \lambda_c$).
  - Higher-precision (e.g. `SDPB` / multi-precision) finite-$N$ bootstrap including a properly unitarized $O(1/\kappa)$ regular AB contribution, parity-odd amplitudes, and $SU(N)_k$ / Type II $U(N)_k$ shifts $\mp 1/(N\kappa)$, $+1/(|k|\kappa)$.
  - Multi-particle inelasticity ($\sigma_{\rm inel}>0$), additional bound states / resonances (including $\mathrm{Adj}$ or $s,a$ poles), and higher-rank / orthogonal / symplectic / ABJM-like matter Chern–Simons theories.
  - Rigorous non-perturbative derivation of the `2210.07272` crossing and phase conjecture itself.
