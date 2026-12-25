# PC-014474: Best-of-Polynomially-Many Score of Ideal DQI on Structured OPI

**Recommended verdict:** `partial` (rigorous resolution for the binomial surrogate, for *all* worst-case structured OPI instances at a vanishingly reduced degree $\ell' = \lfloor n/2 \rfloor - \Theta(\log m)$ or $\lfloor n/2 \rfloor - \Theta(m^{1/3}(\log m)^{2/3})$, for typical random equal-size instances at full $\ell = \lfloor n/2 \rfloor$, and for the structured quadratic-residue family at full $\ell = \lfloor n/2 \rfloor$, together with a sharp moment-indeterminacy barrier explaining why existing moment identities leave worst-case non-QR/non-random instances at strict $c = \lfloor n/2 \rfloor - \ell = O(1)$ open).

---

## 1. Main Results Summary

Consider the structured optimal polynomial intersection (OPI) family over a prime field $\mathbb{F}_p$ with $m = p - 1$ distinct evaluation points $\gamma^0, \dots, \gamma^{m-1} \in \mathbb{F}_p^*$, polynomial degree $< n$ (dual Reed–Solomon code $C^\perp = \mathrm{RS}[m, m-n]$ of minimum distance $d_\perp = n + 1$), equal acceptance-set sizes $|F_i| = r$ ($\rho = r/p$), and score fraction $f_x(z) = s(z)/m \in [0, 1]$, where $s(z) = |\{i : Q_z(\gamma^i) \in F_i\}|$ (so the $\pm 1$ max-LINSAT objective of Jordan et al. [1] and Gil-Fuster et al. [2] is $f(z) = 2s(z) - m$). Write $\alpha = \ell/m$ and let
$$T_\gamma(x) = \max\bigl\{t \in [0, 1] : \Pr_{z \sim \mathrm{DQI}}[f_x(z) \ge t] \ge \gamma\bigr\}, \qquad \mu_\infty(\rho, \alpha) = \bigl(\sqrt{\alpha(1-\rho)} + \sqrt{\rho(1-\alpha)}\bigr)^2$$
for $\rho + \alpha < 1$ (in the balanced regime $n/p = 1/2$, $\rho = 1/2$, $\alpha = 1/4$, $\mu_\infty = \frac{1}{2} + \frac{\sqrt{3}}{4} \approx 0.9330127$).

We establish four theorems and exact finite-size numerical verification:

1. **Theorem 1 (Binomial surrogate — vanishing best-of-poly margin).** Jordan et al.'s optimal degree-$\ell$ polynomial $P^*(s)$ equals the principal eigenvector of the $(\ell+1)\times(\ell+1)$ Krawtchouk Jacobi matrix $A^{(m,\ell,d_\rho)}$. Under the binomial surrogate $\nu_{\mathrm{Bin}}(s) = \mathrm{Binom}(m,\rho)(s)\,|P^*(s)|^2$:
   - **(Exact Christoffel–Darboux form):** $\nu_{\mathrm{Bin}}(s) = \frac{\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S)}{(s - s_{\max})^2}\,\psi_{\ell+1}(s)^2$ for $s \ne s_{\max}$, where $s_{\max} = m\mu(m,\ell,\rho)$ is the largest root of $K_{\ell+1}(\cdot;m,\rho)$, $\psi_{\ell+1}(s) = \sqrt{\mathrm{Binom}(m,\rho)(s)}\,\widehat{K}_{\ell+1}(s;m,\rho)$, and $\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S) = \rho(1-\rho)\,a_{\ell+1}^2\,(w_\ell^*)^2$.
   - **(Proven variance bound):** $\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S/m) = O_{\rho,\alpha}(1/m)$ by an elementary bordering/shift argument (no Airy asymptotics needed).
   - **(Proven non-asymptotic Riccati upper tail):** Whenever $\rho \le 1/2$, $\alpha' \le 1/2$, $\rho + \alpha' < 1$, and $t_+(\rho,\alpha') \ge 1/2$ ($\alpha' = (\ell+1)/m$), for all $s \in [j_0, m]$ with $j_0 = \lceil m t_+(\rho,\alpha') + \max(2, \sqrt{\rho(1-\rho)/(\alpha'(1-\alpha'))})\rceil$,
     $$\psi_{\ell+1}(s)^2 \le \exp\!\left(-c_1(\rho,\alpha')\,m\left(\frac{s - j_0}{m}\right)^{3/2}\right)$$
     with an explicit positive constant $c_1(\rho,\alpha')$ (at $\rho = 1/2, \alpha' = 1/4$: $c_1 \approx 4.7889$). Consequently, at $\gamma = m^{-K}$,
     $$T_{m^{-K}}^{\mathrm{Bin}} \le \mu(m,\ell,\rho) + O_{K,\rho,\alpha}\!\left(\left(\frac{\log m}{m}\right)^{2/3}\right).$$
   - **(Exact large-deviation rate function & Airy scaling):** At any fixed $t \in (\mu_\infty, 1]$, the saddle point of the Krawtchouk generating function gives an explicit positive rate $I_{\mathrm{tot}}(t;\rho,\alpha)$, with the exact closed form $I_{\mathrm{tot}}(1;\rho,\alpha) = D_{\mathrm{KL}}(1-\alpha\|\rho)$ ($= \frac{3}{4}\ln 3 - \ln 2 \approx 0.130812$ at $\rho=1/2,\alpha=1/4$). Formal Airy edge asymptotics predict $\mu_\infty - \mu \sim |a_1|\sqrt{\rho(1-\rho)}(d_\rho+d_\alpha)^{2/3}(\alpha(1-\alpha))^{1/6}m^{-2/3}$ ($0.973451\,m^{-2/3}$ balanced), $m\,\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S/m) \to \rho(1-\rho)(1-2\alpha)+(1-2\rho)\sqrt{\rho(1-\rho)\alpha(1-\alpha)}$ ($1/8$ balanced), and $T_\gamma^{\mathrm{Bin}} - \mu \sim L_s(\rho,\alpha)(\frac{3}{4}\ln(1/\gamma))^{2/3}m^{-2/3}$ ($0.343682\,(\ln(1/\gamma))^{2/3}m^{-2/3}$ balanced), all confirmed up to $m = 6400$.

2. **Theorem 2 (Unconditional worst-case bound at vanishingly reduced degree $\ell' = \lfloor n/2 \rfloor - c$).** Using *only* Theorem 3 of Gil-Fuster et al. [2] (exact moment matching for $k < d_\perp - 2\ell' = n + 1 - 2\ell'$) together with Theorem 1(b,c) and a degree-$2c$ squared Chebyshev test polynomial, for **every** structured OPI instance $x = (F_1, \dots, F_m)$ with $|F_i| = r$ (even adversarially chosen sets $F_i$) and every fixed $K > 0$ (assuming $\rho \le 1/2$, $\rho + \alpha < 1$, $\mu_\infty > 1/2$):
   - Taking $c = \lceil C_{K,\delta}\ln m \rceil$ gives mean drop $\mu(\ell_{\max}) - \mu(\ell') = O_{K,\delta}(\frac{\ln m}{m})$ and unconditionally
     $$\Pr_{z \sim \mathrm{DQI}(\ell')}\bigl[f_x(z) \ge \mu(\ell') + \delta\bigr] \le m^{-K} \implies T_{m^{-K}}(x) \le \mu(\ell') + \delta$$
     for all sufficiently large $m$ (for any fixed $\delta > 0$).
   - Taking $c = \lceil m^{1/3}(\ln m)^{2/3} \rceil = o(m)$ gives $\ell'/m = \frac{n}{2m} - o(1)$, $\mu(\ell') = \mu_\infty - O_K((\frac{\ln m}{m})^{2/3})$, and unconditionally
     $$T_{m^{-K}}(x) \le \mu(\ell') + C_K'\left(\frac{\ln m}{m}\right)^{2/3} = \mu_\infty + O_K\!\left(\left(\frac{\ln m}{m}\right)^{2/3}\right).$$
   Thus, at the cost of a vanishing $o(1)$ drop in decoding-degree fraction (leaving the asymptotic mean at $\mu_\infty \approx 0.93301$), best-of-polynomially-many runs **provably improves the score fraction by only a vanishing amount** across *all* structured OPI instances.

3. **Theorem 3 (Sharp moment-indeterminacy barrier at $c = \lfloor n/2 \rfloor - \ell = O(1)$).** Even imposing *all* $d_\perp = n + 1$ exact uniform moments $\sum_s s^k \pi(s) = \mathbb{E}_{\mathrm{Binom}(m,\rho)}[J^k]$ ($k = 0, \dots, n$) — strictly stronger than the $d_\perp - 2\ell$ DQI score moments in [2] — does **not** rule out a full finite margin $T_{1/m} = 1.0$ ($1 - \mu_\infty \approx +0.067$ above $\mu_\infty$):
   - Over probability measures on $[0, 1]$ matching moments $0, \dots, 2r$ ($n = 2r$), right Gauss–Radau quadrature achieves the exact maximum $\max \pi(1) = \mathrm{Ch}_r(m)^{-1} = \bigl(\sum_{k=0}^r \widehat{K}_k(m;m,\rho)^2\bigr)^{-1}$, giving $\pi(1)|P^*(m)|^2 = \Theta\bigl(\frac{1}{m}(\frac{\alpha}{1-\alpha})^c\bigr)$ at $\rho = 1/2$ for $c = r - \ell$ (exact limit $(28 + 16\sqrt{3})/m \approx 55.7128/m$ at $c = 0, \rho = 1/2, \alpha = 1/4$). Odd $n = 2r + 1$ (including the exact-mean regime $d_\perp - 2\ell = 2$) is subsumed by taking $n' = 2(r+1)$ (incrementing $c$ by $1$).
   - Over the exact discrete score grid $\{0, 1/m, \dots, 1\}$, we construct explicit strictly positive discrete Radau witnesses certified to 160 digits (raw moment residual $< 2\times 10^{-161}$) for $m = 12, 20, \dots, 120$ with $\pi(m)\,\mathrm{Ch}_r(m) \in [0.78, 0.92]$ and $\Pr[S=m] = \Theta(1/m)$ for $c = 0, 1, 2, 3$.
   - This reveals a sharp phase transition in $c = \lfloor n/2 \rfloor - \ell$ at $c = \Theta(\log m)$: for $c \le \frac{K}{\ln((1-\alpha)/\alpha)}\ln m$ (at $\rho = 1/2$, $\frac{K}{\ln 3}\ln m$ at $\alpha=1/4$), the moments allow $\Pr[f_x(z)=1] = \Omega(m^{-K-1})$ ($T_{m^{-K-1}} = 1$); for $c \ge C_{K,\delta}\ln m$, Theorem 2 rules out $\Pr[f_x(z)\ge \mu+\delta] \ge m^{-K}$.

4. **Theorem 4 (True structured & random OPI families at *full* $\ell = \lfloor n/2 \rfloor$).**
   - **(a) Random equal-size $F_i$:** Because $2\ell < d_\perp = n+1$ implies $Z_x \equiv 1$ deterministically for *every* $x$ (even for even $n = 2\ell$), $\mathbb{E}_F[\Pr_{z\sim\mathrm{DQI}(x)}[f_x(z) \ge t]] = \Pr_{\nu_{\mathrm{Bin}}}[S/m \ge t]$ exactly. By Markov's inequality, with probability $\ge 1 - \eta$ over random equal-size $(F_1,\dots,F_m)$, $T_\gamma(x) \le T_{\eta\gamma}^{\mathrm{Bin}} = \mu + O((\log(1/(\eta\gamma))/m)^{2/3})$.
   - **(b) Structured quadratic-residue family ($F_i = c_i\,\mathrm{QR} + a_i$ or $c_i(\mathrm{QR}\cup\{0\}) + a_i$):** For any odd prime $p$, $m = p-1$, $n \ge (p-1)/2$ (including balanced $n = (p-1)/2$), and arbitrary $c_i \in \mathbb{F}_p^*, a_i \in \mathbb{F}_p$, the quadratic Gauss-sum bound $|\widehat{\mathbf{1}}_{F_i}(a)| \le (\sqrt{p}+1)/2$ yields for *every* $s \in \{0, \dots, m\}$,
     $$\left|\frac{N_x(s)}{p^n} - \mathrm{Binom}(m,\rho)(s)\right| \le (m+1)\,e^{2\sqrt{p}+1}\,\mathrm{Binom}(m,\rho)(s).$$
     Combined with Theorem 1(c), for $r = (p-1)/2$ ($\rho = (p-1)/(2p) < 1/2$) and *full* $\ell = \lfloor n/2 \rfloor$, $\Pr_{z\sim\mathrm{DQI}(x)}[f_x(z) \ge \mu_{\mathrm{Bin}} + C_0 p^{-1/3}] \le \exp(-\Omega(\sqrt{p}))$, so $T_{\exp(-\Omega(\sqrt{p}))}(x) \le \mu_{\mathrm{Bin}} + O(p^{-1/3}) \to \mu_\infty \approx 0.93301$. (For $s = m$, the exact sum bound already yields $\Pr_{\mathrm{DQI}}[f_x(z)=1] < 1$ for $p \ge 307$, $< 10^{-7}$ at $p = 509$, and $< e^{-389}$ at $p = 4001$.)
   - **(c) Finite-size warning for `QR`:** Every nonvanishing polynomial $R$ of degree $\le (n-1)/2$ on $\mathbb{F}_p^*$ produces a distinct square $Q = R^2$ achieving score $1$. At $n = 5, \ell = 2$ ($d_\perp - 2\ell = 2$, exact mean $\mu = \mu_{\mathrm{Bin}}$), this gives $\ge 3(p-1)/2 + p(p-1)^2/4$ *square* score-$1$ polynomials; at $p = 53$ (Jordan et al.'s $n/p \approx 1/10$ ratio), $\Pr_{\mathrm{DQI}}[f_x(z)=1] \ge 0.06453$ vs $\Pr_{\mathrm{Bin}}[S=m] = 6.198\times 10^{-14}$ (a $1.04\times 10^{12}\times$ excess!). At $n/p = 1/2$, the raw square-count ratio crosses $2/p^{1/4} < 1$ at $p = 16$ and the discrete ratio stays $< 1$ permanently from $p \ge 23$ (with $p = 17, 19$ slightly above $1$); at $n/p = 1/10$, the *DQI probability* $\Pr_{\mathrm{sq}}[S=m]$ vanishes past $p \approx 151$ (even though the raw count ratio $N_{\mathrm{sq}}/N_{\mathrm{Bin}} \sim (2/p^{1/20})^{p/2}$ exceeds $1$ until $p > 2^{20}$).

**What remains open:** Whether there exists an adversarial family of equal-size sets $(F_1,\dots,F_m)$ (e.g., non-QR sets with large Fourier coefficients such as cyclic intervals) achieving $N_x(s)/(p^n\mathrm{Binom}(m,\rho)(s)) \ge e^{m I_{\mathrm{tot}}(s/m)}$ (at least $\approx 1.140^m$ at $s=m$ for balanced $\rho=1/2, \alpha=1/4$) strictly at $c = \lfloor n/2 \rfloor - \ell = O(1)$ (no $\Theta(\log m)$ degree reduction). Exact enumerations ($p = 5,7,11,13$, up to $13^7 = 62{,}748{,}517$ polynomials), importance sampling ($p = 17..31$), simulated annealing, and Lagrange-greedy constructions find no evidence of such an excess beyond the finite-size `QR` square-polynomial effect.

---

## 2. Relation to Opened Literature

- **Jordan et al. (2024), `arXiv:2408.08292` [1]:** Sec. 4 Theorem 4.1 gives the asymptotic semicircle law (Eqs. (9)–(10)); Sec. 5 sets up OPI with $m = p-1$, Vandermonde $B_{ij} = \gamma^{ij}$, $d_\perp = n+1$, and Berlekamp–Massey decoding up to $\ell = \lfloor(n+1)/2\rfloor$ (Eqs. (12)–(16), balanced $\mu_\infty = \frac{1}{2} + \frac{\sqrt{3}}{4} \approx 0.9330$ vs Prange $0.75$); Sec. 9 Lemma 9.2 (Eqs. (69)–(70), (97), (111)–(112)) expresses $\langle s^{(m,\ell)}\rangle = mr/p + \frac{\sqrt{r(p-r)}}{p} w^\dagger A^{(m,\ell,d)} w$ for $2\ell + 1 < d_\perp$, and Lemma 9.3 proves $\lambda_{\max}(A^{(m,\ell,d)})/m \to \mu d + 2\sqrt{\mu(1-\mu)}$. No variance, upper tail, or $T_\gamma$ bound is given.
- **Gil-Fuster et al. (2026), `arXiv:2607.28120` [2]:** Sec. II Table I summarizes OPI ($m = p-1, n \approx p/2, \ell = \lfloor n/2\rfloor$, experiments up to $p = 53$); Sec. IV.A Lemma 1, Theorem 2, and Theorem 3 (Appendix B, Eq. (B60)) prove that for $2\ell + 1 \le d_\perp$ and any integer $k < d_\perp - 2\ell$, $\mathbb{E}_{x\sim P_{\mathrm{DQI}}}[f(x)^k] = p^n \mathbb{E}_{J\sim\mathrm{Binom}(m,r/p)}[\sum_{k'=0}^{2\ell}\beta_{k'}(2J-m)^{k+k'}]$. (Remark: for $n = 2\ell$, $2\ell + 1 = d_\perp$, $k = 0$ still fixes normalization $Z_x = 1$, while $k = 1$ need not match $\mathrm{Binom}$.)
- **Dunjko (2026), `arXiv:2612.01736v1` [3]:** Sec. 3.3 (Eq. (7)) and Appendix A.6 define the operational attainable threshold $T_{A,\gamma}(x)$ at $\gamma = 1/\mathrm{poly}(n)$, note the reverse-Markov lower bound $\Pr[f_x(z)\ge t] \ge (\mu-t)/(1-t)$ for $t < \mu$, and pose PC-014474: whether best-of-polynomially-many runs improves over $\mu$ by a vanishing amount or by a finite margin.

*(Notice our Theorem 2 actually uses Gil-Fuster et al. Theorem 3 with $k$ up to $2c = \Theta(\log m)$ or $\Theta(m^{1/3}(\log m)^{2/3})$ by reducing $\ell$ by $c$, keeping the asymptotic mean unchanged at $\mu_\infty$.)*

---

## 3. Proofs

### Lemma 0 (Krawtchouk Identification of Optimal DQI Polynomial)

Let $g_i(v) = \frac{\mathbf{1}_{F_i}(v) - \rho}{\sqrt{p\rho(1-\rho)}}$ (matching [1, Eq. (97)]), so $\sqrt{p}\,g_i(v)$ equals $\sqrt{(1-\rho)/\rho}$ on $F_i$ and $-\sqrt{\rho/(1-\rho)}$ off $F_i$. For a string $z$ satisfying $s$ constraints, the generating function
$$G(s, z) = \left(1 + z\sqrt{\frac{1-\rho}{\rho}}\right)^s \left(1 - z\sqrt{\frac{\rho}{1-\rho}}\right)^{m-s}$$
has coefficient $[z^k]G(s, z) = p^{k/2} P^{(k)}(g_1,\dots,g_m)$. For $S \sim \mathrm{Binom}(m,\rho)$,
$$\mathbb{E}_S\bigl[G(S, z)G(S, w)\bigr] = \Bigl[\rho\bigl(1+z\sqrt{\tfrac{1-\rho}{\rho}}\bigr)\bigl(1+w\sqrt{\tfrac{1-\rho}{\rho}}\bigr) + (1-\rho)\bigl(1-z\sqrt{\tfrac{\rho}{1-\rho}}\bigr)\bigl(1-w\sqrt{\tfrac{\rho}{1-\rho}}\bigr)\Bigr]^m = (1+zw)^m.$$
Hence $\widehat{K}_k(s;m,\rho) := \binom{m}{k}^{-1/2}[z^k]G(s,z)$ ($k=0,\dots,m$) are orthonormal polynomials under $\mathrm{Binom}(m,\rho)$, coinciding with Jordan et al.'s basis $\binom{m}{k}^{-1/2}p^{k/2}P^{(k)}(g_1,\dots,g_m)$. In this basis, multiplication by $(s - m\rho)/\sqrt{\rho(1-\rho)}$ is the full $(m+1)\times(m+1)$ symmetric tridiagonal matrix $A^{(m,m,d_\rho)}$ with diagonal $kd_\rho$ ($d_\rho = (1-2\rho)/\sqrt{\rho(1-\rho)}$) and off-diagonal $a_k = \sqrt{k(m-k+1)}$ ($k = 1,\dots,m$).

For a degree-$\ell$ polynomial $P^*(s) = \sum_{k=0}^\ell w_k \widehat{K}_k(s;m,\rho)$ with $\|w\|_2 = 1$, DQI prepares amplitudes $p^{-n/2} P^*(s(z))$, giving score histogram $\Pr_{z\sim\mathrm{DQI}}[s(z)=s] = \frac{N_x(s)}{p^n}|P^*(s)|^2 / Z_x$. By [2, Theorem 2], whenever $2\ell < d_\perp = n+1$ (i.e., $\ell \le \lfloor n/2\rfloor$), $Z_x = \mathbb{E}_{\mathrm{Binom}(m,\rho)}[|P^*(J)|^2] = \|w\|_2^2 = 1$ *identically for every $x$*. Whenever $2\ell+1 < d_\perp$ (i.e., $\ell \le \lfloor (n-1)/2\rfloor$), $\mathbb{E}_{z\sim\mathrm{DQI}}[s(z)] = m\rho + \sqrt{\rho(1-\rho)}\,w^\dagger A^{(m,\ell,d_\rho)}w$, maximized by choosing $w = w^*$ to be the unit principal eigenvector of $A^{(m,\ell,d_\rho)}$ with eigenvalue $\lambda_{\max}(m,\ell)$. $\square$

*(Cross-check: setting $z$ in $G(m,z)$ gives $\widehat{K}_k(m;m,\rho) = \sqrt{\binom{m}{k}((1-\rho)/\rho)^k}$. Also $P^*$ matches direct Gram–Schmidt maximization in the monomial basis to $\le 5.1\times 10^{-15}$ in `verify_surrogate.py`.)*

---

### Proof of Theorem 1 (Binomial Surrogate)

**(a) Exact Christoffel–Darboux representation.** Let $\tilde{w} = (w_0^*, \dots, w_\ell^*, 0, \dots, 0)^T \in \mathbb{R}^{m+1}$ and $s_{\max} = m\rho + \sqrt{\rho(1-\rho)}\lambda_{\max}(m,\ell)$. Because $A^{(m,m,d_\rho)}$ is tridiagonal and $A^{(m,\ell,d_\rho)}w^* = \lambda_{\max} w^*$,
$$\bigl(A^{(m,m,d_\rho)} - \lambda_{\max} I\bigr)\tilde{w} = a_{\ell+1} w_\ell^* e_{\ell+1}.$$
Taking the inner product with $(\widehat{K}_0(s),\dots,\widehat{K}_m(s))^T$ gives
$$(s - s_{\max})\,P^*(s) = \sqrt{\rho(1-\rho)}\,a_{\ell+1}\,w_\ell^*\,\widehat{K}_{\ell+1}(s;m,\rho) \qquad \forall s \in \{0,\dots,m\}.$$
By Perron–Frobenius on the irreducible symmetric tridiagonal matrix $A^{(m,\ell,d_\rho)}$ (positive off-diagonals), $w_k^* > 0$ for all $k$, so $w_\ell^* > 0$ and the $\ell+1$ distinct eigenvalues of $A^{(m,\ell,d_\rho)}$ are precisely the $\ell+1$ zeros of $\widehat{K}_{\ell+1}(\cdot;m,\rho)$; in particular, $s_{\max}$ is its largest zero. Squaring and multiplying by $\mathrm{Binom}(m,\rho)(s)$ yields
$$\nu_{\mathrm{Bin}}(s) = \frac{V}{(s - s_{\max})^2}\,\psi_{\ell+1}(s)^2 \qquad (s \ne s_{\max}), \qquad V := \rho(1-\rho)\,a_{\ell+1}^2\,(w_\ell^*)^2,$$
where $\psi_k(s) = \sqrt{\mathrm{Binom}(m,\rho)(s)}\,\widehat{K}_k(s;m,\rho)$ obeys $\sum_{s=0}^m \psi_k(s)^2 = 1$. Multiplying by $(s - s_{\max})^2$ and summing over $s=0,\dots,m$ yields $\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S) = V \sum_s \psi_{\ell+1}(s)^2 = V$. (If $s_{\max}$ happens to be an integer, taking the limit gives $\nu_{\mathrm{Bin}}(s_{\max}) = V\,\psi'_{\ell+1}(s_{\max})^2$, matching the polynomial identity.) $\square$

**(b) Elementary variance bound $\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S/m) = O_{\rho,\alpha}(1/m)$.** Fix $\rho \in (0,1)$ and $\alpha \in (0,1/2)$ with $\rho + \alpha < 1$, and write $\lambda_0 = \lambda_{\max}(m,\ell)$, $\lambda_1 = \lambda_{\max}(m,\ell+1)$ (assuming $\ell + 1 < m/2$). Let $u = (u_0,\dots,u_{\ell+1})^T$ be the unit Perron–Frobenius top eigenvector of $A(\ell+1)$ ($u_k > 0$), and $v = (u_1,\dots,u_{\ell+1})^T$. Then
$$u^T A(\ell+1) u - v^T A(\ell) v = d_\rho(1 - u_0^2) + 2a_1 u_0 u_1 + 2\sum_{k=1}^{\ell}(a_{k+1} - a_k) u_k u_{k+1}.$$
For $m > d_\rho^2/4$, testing $\frac{1}{\sqrt{2}}(e_0+e_1)$ gives $\lambda_0 \ge a_1 + d_\rho/2 = \sqrt{m} + d_\rho/2 > 0$, so $v^T A(\ell) v \le \lambda_0(1 - u_0^2) \le \lambda_0$. Hence
$$\lambda_1 - \lambda_0 \le |d_\rho| + 2a_1 u_0 u_1 + 2\sum_{k=1}^{\ell}(a_{k+1} - a_k) u_k u_{k+1}.$$
Set $k_a = \lfloor \ell/4 \rfloor$, $k_0 = \lfloor \ell/2 \rfloor$. Since $\sum_{k=k_a}^{k_0} u_k u_{k+1} \le \frac{1}{2}\sum_{k=k_a}^{k_0}(u_k^2 + u_{k+1}^2) \le 1$, there exists $k_1 \in [k_a, k_0]$ with $u_{k_1} u_{k_1+1} \le 1/(k_0 - k_a + 1) \le 4/\ell$. Projecting $A(\ell+1)u = \lambda_1 u$ onto $\{0,\dots,k_1\}$ gives
$$\lambda_1 \|P_{\le k_1}u\|^2 = (P_{\le k_1}u)^T A(k_1)(P_{\le k_1}u) + a_{k_1+1} u_{k_1} u_{k_1+1} \le \lambda_{\max}(k_1)\|P_{\le k_1}u\|^2 + \frac{4 a_{k_1+1}}{\ell}.$$
By [1, Lemma 9.3 and Eq. (129)], $\xi(t) = t d_\rho + 2\sqrt{t(1-t)}$ is strictly increasing on $(0, \alpha]$ (since $\rho + \alpha < 1$ implies $\xi'(\alpha) = d_\rho + (1-2\alpha)/\sqrt{\alpha(1-\alpha)} > 0$), so $\lambda_1/m \to \xi(\alpha)$ while $\lambda_{\max}(k_1)/m \le \xi(\alpha/2) + 2m^{-1/2}$. Thus for all sufficiently large $m$, $\lambda_1 - \lambda_{\max}(k_1) \ge cm$ with $c = \frac{1}{2}(\xi(\alpha) - \xi(\alpha/2)) > 0$, yielding (since $a_{k_1+1} \le (m+1)/2$)
$$\|P_{\le k_1} u\|^2 \le \frac{4 a_{k_1+1}}{\ell c m} \le \frac{3}{\alpha c m}.$$
For $1 \le k \le \ell < m/2$, $0 < a_{k+1} - a_k = \frac{m-2k}{\sqrt{(k+1)(m-k)} + \sqrt{k(m-k+1)}} \le \frac{m-2k}{2\sqrt{k(m-k)}} \le \frac{\sqrt{m}}{2}$ (and $a_1 = \sqrt{m}$). Splitting the sum at $k_1$:
- For $k < k_1$: $2a_1 u_0 u_1 + 2\sum_{k=1}^{k_1-1}(a_{k+1}-a_k)u_k u_{k+1} \le 2\sqrt{m}\sum_{k=0}^{k_1-1}\frac{u_k^2+u_{k+1}^2}{2} \le 2\sqrt{m}\|P_{\le k_1}u\|^2 \le \frac{6}{\alpha c\sqrt{m}}$.
- For $k_1 \le k \le \ell$: since $t \mapsto (1-2t)/(2\sqrt{t(1-t)})$ is strictly decreasing on $(0,1/2)$ and $k_1 \ge \lfloor \ell/4 \rfloor$, $a_{k+1}-a_k \le \frac{m-2k_1}{2\sqrt{k_1(m-k_1)}} \to \frac{1-\alpha/2}{\sqrt{\alpha(1-\alpha/4)}} < \frac{1}{\sqrt{\alpha/2}}$ (valid for all $\alpha \in (0, 1/2)$, so $\le 1/\sqrt{\alpha/2}$ for large $m$), so this part is at most $2/\sqrt{\alpha/2}$.

Therefore $\lambda_1 - \lambda_0 \le C_2(\rho,\alpha)$ for a finite constant $C_2$. Finally, the $2\times 2$ compression of $A(\ell+1)$ onto the orthonormal pair $\{\tilde{w}, e_{\ell+1}\}$ is $M = \bigl(\begin{smallmatrix}\lambda_0 & a_{\ell+1}w_\ell^* \\ a_{\ell+1}w_\ell^* & (\ell+1)d_\rho\end{smallmatrix}\bigr)$, so $\lambda_1 I - M \succeq 0$. Since $\lambda_1/m \to \xi(\alpha) > \alpha d_\rho$, we have $\lambda_1 > (\ell+1)d_\rho$ for large $m$, and taking the Schur complement gives
$$a_{\ell+1}^2 (w_\ell^*)^2 \le (\lambda_1 - \lambda_0)\bigl(\lambda_1 - (\ell+1)d_\rho\bigr) \le C_2(\rho,\alpha)\bigl(2\sqrt{(\ell+2)(m-\ell-1)} + 2\sqrt{m}\bigr) = O_{\rho,\alpha}(m),$$
using [1, Eq. (129)] for $\lambda_1 - (\ell+1)d_\rho$. Dividing by $m^2$ yields $\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S/m) \le C_V(\rho,\alpha)/m$. $\square$

*(Uniformity note: for any compact subset $K_0 \subset \{(\rho,\alpha) : \rho \in (0,1), \alpha \in (0,1/2), \rho+\alpha < 1\}$, $C_2$ and $C_V$ are uniform on $K_0$. In `verify_surrogate.py`, at $\rho=1/2, \alpha=1/4$, $\lambda_1 - \lambda_0$ approaches $2/\sqrt{3} \approx 1.1547$, giving asymptotic bordering bound $\frac{1}{4m}$, just $2\times$ the Airy limit $\frac{1}{8m}$.)*

**(c) Non-asymptotic Riccati upper tail bound.** Let $k = \ell + 1$, $\alpha' = k/m$, and assume $\rho \le 1/2$, $\rho + \alpha' < 1$, $\alpha' \le 1/2$, and $t_+ := t_+(\rho,\alpha') = (\sqrt{\alpha'(1-\rho)} + \sqrt{\rho(1-\alpha')})^2 \ge 1/2$. Write $t_- = (\sqrt{\alpha'(1-\rho)} - \sqrt{\rho(1-\alpha')})^2$.

From the generating function $G(s,z)$ (setting $r_0 = \sqrt{\rho/(1-\rho)}$), direct differentiation yields
$$\rho(m-s)\bigl(G(s+1,z) - G(s,z)\bigr) + (1-\rho)s\bigl(G(s-1,z) - G(s,z)\bigr) = -z\,\partial_z G(s,z).$$
Extracting $[z^k]$ and multiplying by $\sqrt{\mathrm{Binom}(m,\rho)(s)}/\sqrt{\rho(1-\rho)}$ gives the exact $s$-recurrence
$$b_s \psi_k(s-1) + b_{s+1} \psi_k(s+1) = g(s)\psi_k(s), \qquad b_s = \sqrt{s(m-s+1)}, \qquad g(s) = \frac{m\rho + (1-2\rho)s - k}{\sqrt{\rho(1-\rho)}}.$$
*(Step 1: $s_{\max} < j_0 - 1$.)* Set $j_0 := \bigl\lceil m t_+ + \max\bigl(2, \sqrt{\rho(1-\rho)/(\alpha'(1-\alpha'))}\bigr)\bigr\rceil$ (and assume $j_0 \le m$). By Gershgorin on $A^{(m,\ell,d_\rho)}$ (since $d_\rho \ge 0$ and $\ell+1 \le m/2$, $a_j$ is strictly increasing on $j \le \ell+1$),
$$s_{\max} < m\rho + \sqrt{\rho(1-\rho)}\bigl(\ell d_\rho + 2a_{\ell+1}\bigr) \le m\rho + \sqrt{\rho(1-\rho)}\bigl(k d_\rho + 2\sqrt{k(m-k)} + 1\bigr) \le m t_+ + \frac{1}{2} < j_0 - 1,$$
using $\sqrt{k(m-k+1)} - \sqrt{k(m-k)} = \frac{\sqrt{k}}{\sqrt{m-k+1}+\sqrt{m-k}} \le \frac{1}{2}$ (as $k \le m/2$) and $\sqrt{\rho(1-\rho)} \le 1/2$. Since $s_{\max}$ is the largest zero of $\psi_k$, $\psi_k(s)$ is nonzero of constant sign on $[j_0 - 1, m]$; thus $r(j) := \psi_k(j+1)/\psi_k(j) > 0$ for all $j \in [j_0 - 1, m-1]$, and $r(m) = 0$.

*(Step 2: Exact discriminant lower bound.)* Expanding $g(j)^2 - 4b_j^2$ gives
$$g(j)^2 - 4b_j^2 = \frac{1}{\rho(1-\rho)}\bigl[(j - mt_+)(j - mt_-) - 4\rho(1-\rho)j\bigr].$$
Since $t_+ - t_- = 4\sqrt{\alpha'(1-\alpha')\rho(1-\rho)}$, at $j = j_0$ we have $(j_0 - mt_+)(j_0 - mt_-) > \frac{4\rho(1-\rho)}{t_+-t_-}\cdot m(t_+-t_-) = 4\rho(1-\rho)m \ge 4\rho(1-\rho)j_0$. Writing $j = j_0 + h$ ($h \ge 0$) and noting $2(j_0 - mt_+) \ge 4 \ge 4\rho(1-\rho)$ gives
$$g(j)^2 - 4b_j^2 \ge \frac{t_+ - t_-}{\rho(1-\rho)}\,m(j - j_0) = 4\sqrt{\frac{\alpha'(1-\alpha')}{\rho(1-\rho)}}\,m(j - j_0) \ge 0 \qquad \forall j \in [j_0, m].$$
Thus $g(j) \ge 2b_j > 0$ on $[j_0, m]$, and we may define
$$\lambda_+(j) := \frac{g(j) - \sqrt{g(j)^2 - 4b_j^2}}{2b_j} \in (0, 1], \qquad q_+(j) := b_j \lambda_+(j) = \frac{2b_j^2}{g(j) + \sqrt{g(j)^2 - 4b_j^2}}.$$

*(Step 3: Backward induction.)* Because $j \ge j_0 > mt_+ \ge m/2$, $b_j$ is strictly decreasing in $j$, while $g(j)$ is non-decreasing (as $\rho \le 1/2$); therefore $q_+(j)$ is strictly decreasing on $[j_0, m]$. At $j = m$, $b_{m+1} = 0$, so $r(m-1) = b_m/g(m) \le b_m/(g(m) - q_+(m)) = \lambda_+(m)$. If $r(j) \le \lambda_+(j+1)$, then $b_{j+1}r(j) \le q_+(j+1) \le q_+(j) = b_j\lambda_+(j)$, so
$$r(j-1) = \frac{b_j}{g(j) - b_{j+1}r(j)} \le \frac{b_j}{g(j) - b_j\lambda_+(j)} = \lambda_+(j).$$
Hence $0 < r(j-1) \le \lambda_+(j)$ for all $j \in [j_0, m]$.

*(Step 4: Explicit exponent.)* Since $g(j) \le g(m) = m(1-\rho-\alpha')/\sqrt{\rho(1-\rho)}$ and $2b_j \le g(j)$,
$$\frac{g(j)}{2b_j} - 1 = \frac{g(j)^2 - 4b_j^2}{2b_j(g(j)+2b_j)} \ge \frac{g(j)^2 - 4b_j^2}{2g(m)^2} \ge \kappa(\rho,\alpha')\,\frac{j-j_0}{m}, \qquad \kappa(\rho,\alpha') := \frac{2\sqrt{\alpha'(1-\alpha')\rho(1-\rho)}}{(1-\rho-\alpha')^2}.$$
Because $\lambda_+(j)^{-1} = \frac{g(j)+\sqrt{g(j)^2-4b_j^2}}{2b_j}$, we have $\ln(\lambda_+(j)^{-1}) = \operatorname{arccosh}(g(j)/(2b_j)) \ge \operatorname{arccosh}(1 + \kappa(j-j_0)/m)$. For $x = \cosh u - 1 = 2\sinh^2(u/2)$, $\operatorname{arccosh}(1+x)/\sqrt{x} = u/(\sqrt{2}\sinh(u/2))$ is strictly decreasing on $(0,\infty)$, so on $[0, x_{\max}]$ ($x_{\max} = \kappa(1-t_+)$) it is at least $c_{\min} := \operatorname{arccosh}(1+x_{\max})/\sqrt{x_{\max}}$. Since $\psi_k(j_0)^2 \le \sum_s \psi_k(s)^2 = 1$ and $\sum_{i=1}^h \sqrt{i} \ge \int_0^h \sqrt{x}\,dx = \frac{2}{3}h^{3/2}$,
$$\psi_k(s)^2 \le \prod_{j=j_0+1}^{s}\lambda_+(j)^2 \le \exp\!\left(-c_1(\rho,\alpha')\,m\left(\frac{s - j_0}{m}\right)^{3/2}\right) \qquad \forall s \in [j_0, m],$$
where $c_1(\rho,\alpha') := \frac{4}{3}\,c_{\min}\sqrt{\kappa(\rho,\alpha')}$. (At $\rho=1/2, \alpha'=1/4$: $\kappa = 4\sqrt{3} \approx 6.9282$, $c_1 \approx 4.7889$.) Summing against $V/(s-s_{\max})^2$ with $V = O(m)$ gives $\Pr_{\nu_{\mathrm{Bin}}}[S/m \ge \mu + u] \le \frac{C}{m u^2}\exp(-c_1' m u^{3/2})$ for $u \ge 2(j_0/m - \mu) = \Theta(m^{-1})$, hence $T_{m^{-K}}^{\mathrm{Bin}} \le \mu + O_K((\log m/m)^{2/3})$. $\square$

**(d) Exact large-deviation rate function & Airy scaling.** For fixed $t \in (\mu_\infty, 1)$, Cauchy's integral on $G(tm, z)$ with $q = (1-\rho)/\rho$ and real saddle $z_* \in (0,1)$ solving $\frac{tq}{1+qz} - \frac{1-t}{1-z} - \frac{\alpha}{z} = 0$ gives
$$I_{\mathrm{tot}}(t;\rho,\alpha) = D_{\mathrm{KL}}(t\|\rho) - 2\bigl[t\ln(1+qz_*) + (1-t)\ln(1-z_*) - \alpha\ln z_*\bigr] + h(\alpha) + \alpha\ln q,$$
where $h(\alpha) = -\alpha\ln\alpha - (1-\alpha)\ln(1-\alpha)$. At $t = 1$, $\widehat{K}_\ell(m)^2 = \binom{m}{\ell}q^\ell$ gives $\nu_{\mathrm{Bin}}(m) = \frac{V}{(m-s_{\max})^2}\binom{m}{\ell+1}\rho^{m-\ell-1}(1-\rho)^{\ell+1}$, so *rigorously*
$$I_{\mathrm{tot}}(1;\rho,\alpha) = -\lim_{m\to\infty}\frac{1}{m}\ln\nu_{\mathrm{Bin}}(m) = D_{\mathrm{KL}}(1-\alpha\|\rho) = (1-\alpha)\ln\frac{1-\alpha}{\rho} + \alpha\ln\frac{\alpha}{1-\rho},$$
which equals $\frac{3}{4}\ln 3 - \ln 2 \approx 0.1308120359$ at $\rho=1/2, \alpha=1/4$. *(Heuristic Airy edge scaling, not claimed as a formal theorem, verified numerically below to $m=6400$:)* linearizing the $k$-basis recurrence at $k = \ell$ gives $\mu_\infty - \mu \sim |a_1|\sqrt{\rho(1-\rho)}(d_\rho+d_\alpha)^{2/3}(\alpha(1-\alpha))^{1/6}m^{-2/3}$ ($|a_1|\approx 2.33810741$, $0.973451$ balanced) and $m\,\mathrm{Var}(S/m) \to \rho(1-\rho)(1-2\alpha) + (1-2\rho)\sqrt{\rho(1-\rho)\alpha(1-\alpha)}$ ($1/8$ balanced); linearizing the $s$-basis recurrence at $s = m\mu_\infty$ gives Airy length scale $L_s = (\sqrt{\mu_\infty(1-\mu_\infty)}/|g_s'(\mu_\infty)|)^{1/3}m^{1/3}$ with $g_s'(t) = -d_\rho + (1-2t)/\sqrt{t(1-t)}$, predicting $T_\gamma^{\mathrm{Bin}} - \mu \sim L_s(\frac{3}{4}\ln(1/\gamma))^{2/3}m^{-2/3}$ ($0.343682(\ln(1/\gamma))^{2/3}m^{-2/3}$ balanced).

---

### Proof of Theorem 2 (Unconditional Worst-Case Bound at $\ell' = \lfloor n/2 \rfloor - c$)

Fix $\rho \in (0, 1/2]$, $\alpha_0 = \lim_{m\to\infty} n/(2m) \in (0, 1/2)$ with $\rho + \alpha_0 < 1$ and $\mu_\infty(\rho,\alpha_0) > 1/2$ (e.g. balanced $\rho=1/2, \alpha_0=1/4$), and fix $K > 0$. Let $c \ge 2$ satisfy $c = o(m)$, and set $\ell' = \lfloor n/2 \rfloor - c$. Then $2\ell' + 2c \le n = d_\perp - 1$, so **every** integer power $(s(x)/m)^j$ with $0 \le j \le 2c$ satisfies $j < d_\perp - 2\ell'$. By Theorem 3 of [2] and Lemma 0, for **every** structured OPI instance $x = (F_1,\dots,F_m)$ with $|F_i| = r$ and **every** real polynomial $Q$ of degree $\le 2c$,
$$\mathbb{E}_{z\sim\mathrm{DQI}(\ell')}\bigl[Q(f_x(z))\bigr] = \mathbb{E}_{S\sim\nu_{\mathrm{Bin}}(\ell')}\bigl[Q(S/m)\bigr].$$

Let $\mu = \mu(m,\ell',\rho)$ and choose $\delta \in (0, 1-\mu)$. Define $L(t) := \frac{2t}{\mu+\delta/2} - 1$ (mapping $[0, \mu+\delta/2]$ to $[-1, 1]$), and set
$$Q(t) := (t - \mu)^2 \left(\frac{T_{c-1}(L(t))}{T_{c-1}(L(\mu+\delta))}\right)^2,$$
where $T_{c-1}$ is the Chebyshev polynomial of the first kind. Then $\deg Q = 2c$, $Q(t) \ge 0$ on $[0, 1]$, and since $L(t) \ge L(\mu+\delta) > 1$ and both $(t-\mu)^2$ and $T_{c-1}$ are increasing on $[L(\mu+\delta), \infty)$, $Q(t) \ge \delta^2$ for all $t \in [\mu+\delta, 1]$. By Markov's inequality and exact moment matching,
$$\Pr_{z\sim\mathrm{DQI}(\ell')}[f_x(z) \ge \mu + \delta] \le \frac{1}{\delta^2}\mathbb{E}_{\nu_{\mathrm{Bin}}}[Q(S/m)] \le \mathcal{T}_1 + \mathcal{T}_2 + \mathcal{T}_3,$$
splitting the sum over $t = S/m$ into $[0, \mu+\delta/2]$, $(\mu+\delta/2, \mu+\delta)$, and $[\mu+\delta, 1]$:
1. On $[0, \mu+\delta/2]$, $|T_{c-1}(L(t))| \le 1$, so $\mathcal{T}_1 \le \frac{\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S/m)}{\delta^2\,T_{c-1}(L(\mu+\delta))^2}$. Using $T_{c-1}(x) = \cosh((c-1)\operatorname{arccosh} x) \ge \frac{1}{2}e^{(c-1)\operatorname{arccosh} x}$, $\operatorname{arccosh}(1+y) \ge \sqrt{y}$ for $y \in [0,1]$ (since $\cosh\sqrt{y} \le 1 + (\cosh 1 - 1)y < 1+y$), and $y_0 := L(\mu+\delta)-1 = \frac{\delta}{\mu+\delta/2} \in [\delta, 1]$,
   $$\mathcal{T}_1 \le \frac{4\,C_V}{m\,\delta^2}\exp\bigl(-2(c-1)\sqrt{\delta}\bigr).$$
2. On $(\mu+\delta/2, \mu+\delta)$, $1 < L(t) < L(\mu+\delta)$ and $t-\mu < \delta$, so $Q(t) < \delta^2$ and $\mathcal{T}_2 \le \Pr_{\nu_{\mathrm{Bin}}}[S/m > \mu + \delta/2]$.
3. On $[\mu+\delta, 1]$, writing $t = \mu + u$ ($u \ge \delta$), we have $L(t) - 1 = \frac{2(u-\delta/2)}{\mu+\delta/2} \le \frac{2u}{\mu}$. Since $\operatorname{arccosh}(1+y) \le \sqrt{2y}$ for all $y \ge 0$ (as $\cosh\sqrt{2y} \ge 1+y$), $\operatorname{arccosh}(L(t)) \le \frac{2}{\sqrt{\mu}}\sqrt{u}$, hence $T_{c-1}(L(t))^2 / T_{c-1}(L(\mu+\delta))^2 \le 4\exp(\frac{4c}{\sqrt{\mu}}\sqrt{u})$. Applying Theorem 1(b,c) (assuming $\delta/2 \ge 2(j_0/m - \mu) = \Theta(m^{-1})$, so $s - j_0 \ge mu/2$ for all $t \ge \mu + \delta/2$):
   $$\mathcal{T}_3 \le \sum_{s \ge (\mu+\delta)m} \frac{4 C_V m}{\delta^2 (mu)^2}\exp\!\left(\frac{4c}{\sqrt{\mu}}\sqrt{u} - c_1' m u^{3/2}\right), \qquad c_1' = 2^{-3/2}c_1.$$
   (Here $C_V, c_1'$ are uniform over $\alpha' \in [\alpha_0 - \varepsilon, \alpha_0]$ for a small fixed $\varepsilon \in (0, \alpha_0/2]$ chosen so that $t_+(\rho, \alpha_0 - \varepsilon) > 1/2$.) Whenever $c \le \frac{c_1'\sqrt{\mu}}{8}\,m\delta$, we have $\frac{4c}{\sqrt{\mu}}\sqrt{u} - c_1' m u^{3/2} \le -\frac{1}{2}c_1' m u^{3/2} \le -\frac{1}{2}c_1' m\delta^{3/2}$ for all $u \ge \delta$; using $u \ge \delta$ in the denominator ($\delta^2 (mu)^2 \ge m^2 \delta^4$) and summing over at most $m$ terms gives
   $$\mathcal{T}_3 \le \frac{4 C_V}{\delta^4}\exp\!\left(-\frac{1}{2}c_1' m \delta^{3/2}\right),$$
   and similarly $\mathcal{T}_2 \le \frac{4 C_V}{\delta^2}\exp(-c_1' m(\delta/2)^{3/2})$.

*(Regime 1: fixed $\delta > 0$.)* Set $c = \bigl\lceil \frac{K+3}{2\sqrt{\delta}}\ln m\bigr\rceil + 1$. Then $\mathcal{T}_1 \le 4C_V \delta^{-2} m^{-(K+4)} = o(m^{-K})$, while $c \le \frac{c_1'\sqrt{\mu}}{8}m\delta$ holds for all sufficiently large $m$ and $\mathcal{T}_2, \mathcal{T}_3 = e^{-\Omega(m)} = o(m^{-K})$. Telescoping the shift bound $\lambda_{\max}(\ell+1)-\lambda_{\max}(\ell) \le C_2$ gives $\mu(\ell_{\max}) - \mu(\ell') \le \sqrt{\rho(1-\rho)}\,C_2 c / m = O_{K,\delta}(\frac{\ln m}{m})$.

*(Regime 2: vanishing $\delta$.)* First note the elementary $O(m^{-2/3})$ lower bound on $\lambda_{\max}(m,\ell')$: taking the unit sine test vector $v_k = \sqrt{2/W}\sin(\pi(\ell'+1-k)/W)$ for $k \in [\ell'-W+1, \ell']$ ($0$ elsewhere, with $W = \lceil (\ell')^{1/3}\rceil$; exact norm $\sum_{j=1}^{W-1}\sin^2(\pi j/W) = W/2$) in the exact identity $v^T A(\ell')v = \sum_{k=0}^{\ell'}(kd_\rho + a_k + a_{k+1})v_k^2 - \sum_{k=0}^{\ell'} a_{k+1}(v_k-v_{k+1})^2$ gives kinetic loss $\le (W+1)a_{\ell'+1}\cdot\frac{2\pi^2}{W^3} = O(m/W^2) = O(m^{1/3})$ (the $W+1$ terms include the two boundary edges at $k = \ell'-W$ and $k = \ell'$) and potential loss $\le m\xi(\ell'/m) - m\xi((\ell'-W)/m) \le \xi'((\ell'-W)/m)W = O(W) = O(m^{1/3})$ (using $a_k, a_{k+1} > \sqrt{k(m-k)}$ and concavity of $\xi$). Hence $j_0/m - \mu(\ell') = O(m^{-2/3})$ uniformly for $\ell'/m \in [\alpha_0 - \varepsilon, \alpha_0]$.

Now set $c = \bigl\lceil m^{1/3}(\ln m)^{2/3}\bigr\rceil$ and $\delta = C_K\bigl(\frac{\ln m}{m}\bigr)^{2/3}$ with
$$C_K := \max\!\left(\left(\frac{K+4}{2}\right)^2,\;\; \frac{8}{c_1'\sqrt{\mu_0}},\;\; \left(\frac{2^{3/2}(K+4)}{c_1'}\right)^{2/3}\right)$$
(where $\mu_0 = \mu_\infty(\rho,\alpha_0)/2$; since $\mu(\ell') \to \mu_\infty = 2\mu_0$, $\sqrt{\mu(\ell')} \ge \sqrt{1.5\,\mu_0}$ for all sufficiently large $m$). Then for all sufficiently large $m$:
- $\delta/2 = \frac{1}{2}C_K(\ln m/m)^{2/3} \ge 2(j_0/m - \mu(\ell')) = O(m^{-2/3})$, so the Riccati bound applies throughout $\mathcal{T}_2, \mathcal{T}_3$;
- $2(c-1)\sqrt{\delta} \ge (2C_K^{1/2} - o(1))\ln m \ge (K + 3.5)\ln m$, while $(m\delta^2)^{-1} = C_K^{-2} m^{1/3}(\ln m)^{-4/3}$, so $\mathcal{T}_1 = O(m^{1/3 - (K+3.5)}) = o(m^{-K})$;
- $c/(m\delta) = (1+o(1))/C_K \le c_1'\sqrt{\mu_0}/8 \cdot (1+o(1)) \le c_1'\sqrt{\mu(\ell')}/8$, so the condition on $\mathcal{T}_3$ holds;
- $2^{-3/2}c_1' m\delta^{3/2} = 2^{-3/2}c_1' C_K^{3/2}\ln m \ge (K+4)\ln m$ (and $\frac{1}{2}c_1' m\delta^{3/2} > (K+4)\ln m$), while $\delta^{-4} = O(m^{8/3}(\ln m)^{-8/3})$, so $\mathcal{T}_2 + \mathcal{T}_3 = O(m^{8/3 - (K+4)}) = o(m^{-K})$;
- telescoping the shift bound gives $\mu(\ell_{\max}) - \mu(\ell') = O(c/m) = O((\ln m/m)^{2/3})$, and $\mu_\infty - \mu(\ell') = O((\ln m/m)^{2/3})$.

Thus $\Pr_{z\sim\mathrm{DQI}(\ell')}[f_x(z) \ge \mu(\ell') + \delta] \le m^{-K}$ for all sufficiently large $m$ and all structured OPI instances $x$. $\square$

---

### Proof of Theorem 3 (Sharp Moment-Indeterminacy Barrier)

Let $n = 2r$ (even) and $\ell \le r$ ($c = r - \ell$). Consider the polynomial
$$Q_r(s) := \frac{\sum_{k=0}^r \widehat{K}_k(m;m,\rho)\,\widehat{K}_k(s;m,\rho)}{\mathrm{Ch}_r(m)}, \qquad \mathrm{Ch}_r(m) := \sum_{k=0}^r \widehat{K}_k(m;m,\rho)^2.$$
By the Christoffel–Darboux identity for orthonormal polynomials, $Q_r(s)$ is a constant multiple of $\bigl(\widehat{K}_{r+1}(s) - \frac{\widehat{K}_{r+1}(m)}{\widehat{K}_r(m)}\widehat{K}_r(s)\bigr)/(s-m)$, whose $r$ zeros $x_1 < \dots < x_r$ lie strictly in $(0, m)$ and are the interior nodes of the $(r+1)$-point right Gauss–Radau quadrature rule for $\mathrm{Binom}(m,\rho)$ (exact on all polynomials of degree $\le 2r$). Let $\pi_{\mathrm{GR}}$ be this $(r+1)$-point probability measure on $\{x_1, \dots, x_r, m\} \subset [0, m]$. Then $\pi_{\mathrm{GR}}$ matches all moments $0, \dots, 2r = n$ of $\mathrm{Binom}(m,\rho)$, and evaluating $\pi_{\mathrm{GR}}$ on $Q_r(s)^2$ (degree $2r$, $Q_r(x_j) = 0$, $Q_r(m) = 1$) gives
$$\pi_{\mathrm{GR}}(m) = \mathbb{E}_{\mathrm{Binom}(m,\rho)}\bigl[Q_r(J)^2\bigr] = \frac{1}{\mathrm{Ch}_r(m)}.$$
(This is also the exact maximum over all nonnegative measures on $[0, m]$ matching moments $0, \dots, 2r$, since any such $\pi$ satisfies $\pi(m) \le \pi(Q_r^2) = \mathrm{Ch}_r(m)^{-1}$.)

Evaluating the induced DQI probability at score $1$ ($s = m$): since $\widehat{K}_k(m;m,\rho)^2 = \binom{m}{k}q^k$ ($q = (1-\rho)/\rho$), for $\rho = 1/2$ and $\ell = \alpha m$ ($\alpha < 1/2$),
$$\frac{\mathrm{Ch}_r(m)}{\widehat{K}_\ell(m)^2} = \frac{\sum_{j=0}^{\ell+c}\binom{m}{j}}{\binom{m}{\ell}} \sim \left(\frac{1-\alpha}{\alpha}\right)^c \cdot \frac{1}{1 - \alpha/(1-\alpha)} = \left(\frac{1-\alpha}{\alpha}\right)^c \frac{1-\alpha}{1-2\alpha},$$
while by Theorem 1(a), $|P^*(m)|^2 = \frac{V}{(m-s_{\max})^2}\widehat{K}_{\ell+1}(m)^2 \sim \frac{\mathrm{Var}(S/m)}{(1-\mu_\infty)^2}\frac{1-\alpha}{\alpha}\widehat{K}_\ell(m)^2$. Therefore,
$$\pi_{\mathrm{GR}}(m)\,|P^*(m)|^2 = \frac{|P^*(m)|^2}{\mathrm{Ch}_r(m)} \sim \frac{1-2\alpha}{\alpha(1-\mu_\infty)^2}\cdot \bigl(m\,\mathrm{Var}_{\nu_{\mathrm{Bin}}}(S/m)\bigr)\cdot \frac{1}{m}\left(\frac{\alpha}{1-\alpha}\right)^c.$$
At $\rho = 1/2, \alpha = 1/4, c = 0$ (plugging $m\,\mathrm{Var} \to 1/8$, $1-\mu_\infty = \frac{1}{2}-\frac{\sqrt{3}}{4}$):
$$m\,\pi_{\mathrm{GR}}(m)\,|P^*(m)|^2 \longrightarrow \frac{1/2}{(1/4)(1/2-\sqrt{3}/4)^2}\cdot\frac{1}{8} = \frac{1/4}{(1/2-\sqrt{3}/4)^2} = 28 + 16\sqrt{3} \approx 55.712813.$$
For any fixed $c = O(1)$, this gives $\pi_{\mathrm{GR}}(m)|P^*(m)|^2 = \Theta_c(1/m) \ge 1/\mathrm{poly}(m)$, hence $T_{1/m} = 1.0$. Even for growing $c \le \frac{K}{\ln((1-\alpha)/\alpha)}\ln m$ (at $\rho=1/2$; $\frac{K}{\ln 3}\ln m$ at $\alpha=1/4$), $\pi_{\mathrm{GR}}(m)|P^*(m)|^2 \ge \Omega(m^{-K-1})$, so moments $0, \dots, n$ alone cannot force $T_{m^{-K-1}} < 1$. For odd $n = 2r + 1$ (including $d_\perp - 2\ell = 2$), apply the same measure with $r' = r + 1$ (matching moments $0, \dots, 2r+2 \supset \{0,\dots,n\}$), simply shifting $c$ by $1$.

For the *discrete* score grid $\{0, 1/m, \dots, 1\}$, `verify_moment_barrier.py` solves the exact $(2r+1)\times(2r+1)$ moment system in 160-digit `mpmath` arithmetic on $r$ adjacent integer pairs $\{a_j, a_j+1\}$ plus $\{m\}$ (initialized at $a_j = \lfloor x_j \rfloor$ and repaired by shifting the pair with the most negative weight by $\pm 1$), obtaining strictly positive certified probability measures matching all moments $0, \dots, 2r$ of $\mathrm{Binom}(m, 1/2)$ to residual $< 2\times 10^{-161}$ for every $m \in \{12, 20, 28, 36, 44, 52, 60, 80, 100, 120\}$. $\square$

---

### Proof of Theorem 4 (Concrete True OPI Families at Full $\ell = \lfloor n/2 \rfloor$)

**(a) Random equal-size acceptance sets.** Let $F_1, \dots, F_m \subseteq \mathbb{F}_p$ be chosen independently and uniformly among size-$r$ subsets. By Lemma 0, for any $\ell \le \lfloor n/2 \rfloor$, $Z_x = 1$ deterministically for every realization $x$. For any single polynomial $Q$, $\mathbb{E}_F[\mathbf{1}[s_x(Q)=s]] = \mathrm{Binom}(m,\rho)(s)$, so $\mathbb{E}_F[N_x(s)/p^n] = \mathrm{Binom}(m,\rho)(s)$ for all $s \in \{0,\dots,m\}$. Hence
$$\mathbb{E}_F\bigl[\Pr_{z\sim\mathrm{DQI}(x)}[f_x(z) \ge t]\bigr] = \sum_{s \ge tm} \mathrm{Binom}(m,\rho)(s)\,|P^*(s)|^2 = \Pr_{\nu_{\mathrm{Bin}}}[S/m \ge t].$$
By Markov's inequality, for any $\eta \in (0, 1)$ and $t_0 := T_{\eta\gamma}^{\mathrm{Bin}} + 1/m$ (so $\Pr_{\nu_{\mathrm{Bin}}}[S/m \ge t_0] < \eta\gamma$), $\Pr_F\bigl[\Pr_{z\sim\mathrm{DQI}(x)}[f_x(z) \ge t_0] \ge \gamma\bigr] \le \gamma^{-1}\Pr_{\nu_{\mathrm{Bin}}}[S/m \ge t_0] < \eta$. Thus with probability $\ge 1 - \eta$, $T_\gamma(x) < t_0 = T_{\eta\gamma}^{\mathrm{Bin}} + 1/m = \mu + O((\log(1/(\eta\gamma))/m)^{2/3})$. $\square$

**(b) Structured quadratic-residue family.** Let $p$ be an odd prime, $m = p - 1$, $n \ge (p-1)/2$, and let $F_i = c_i S + a_i$ with arbitrary $c_i \in \mathbb{F}_p^*$, $a_i \in \mathbb{F}_p$, where either $S = \mathrm{QR}$ ($r = (p-1)/2$, $\rho = (p-1)/(2p)$) or $S = \mathrm{QR}\cup\{0\}$ ($r = (p+1)/2$, $\rho = (p+1)/(2p)$). For any $a \in \mathbb{F}_p^*$, with Legendre symbol $\chi$ and quadratic Gauss sum $g_p = \sum_{x\in\mathbb{F}_p^*}\chi(x)\omega_p^{-x}$ ($|g_p| = \sqrt{p}$),
$$\widehat{\mathbf{1}}_{\mathrm{QR}}(a) = \sum_{x\in\mathrm{QR}}\omega_p^{-ax} = \frac{1}{2}\sum_{x\in\mathbb{F}_p^*}(1+\chi(x))\omega_p^{-ax} = \frac{-1 + \chi(a)g_p}{2}, \qquad \widehat{\mathbf{1}}_{\mathrm{QR}\cup\{0\}}(a) = \frac{1 + \chi(a)g_p}{2}.$$
Hence $|\widehat{\mathbf{1}}_{F_i}(a)| = |\widehat{\mathbf{1}}_S(c_i a)| \le \frac{\sqrt{p}+1}{2}$ for every $i$ and every $a \in \mathbb{F}_p^*$.

Using $\mathbf{1}_{F_i}(v) = \frac{1}{p}\sum_{a\in\mathbb{F}_p}\widehat{\mathbf{1}}_{F_i}(a)\omega_p^{av}$ (with $\widehat{\mathbf{1}}_{F_i}(0) = r = p\rho$) and averaging over $Q \in \mathbb{F}_p[y]_{<n}$ (where $\frac{1}{p^n}\sum_Q \omega_p^{\sum_i b_i Q(\gamma^i)} = \mathbf{1}[b \in C^\perp]$):
$$\sum_{s=0}^m \frac{N_x(s)}{p^n} u^s = (1 - \rho + \rho u)^m + \sum_{b \in C^\perp \setminus \{0\}} (1 - \rho + \rho u)^{m-|b|}\left(\frac{u-1}{p}\right)^{|b|}\prod_{i:b_i\ne 0}\widehat{\mathbf{1}}_{F_i}(b_i).$$
For $0 < s < m$, extract $[u^s]$ by Cauchy's integral on the circle $|u| = t$ with $t = \frac{s(1-\rho)}{\rho(m-s)}$:
- $t^{-s}(1-\rho+\rho t)^m = \rho^s(1-\rho)^{m-s}\frac{m^m}{s^s(m-s)^{m-s}} \le (m+1)\,\mathrm{Binom}(m,\rho)(s)$ (since $\binom{m}{s}(s/m)^s((m-s)/m)^{m-s}$ is the largest of the $m+1$ terms summing to $1$).
- For both $r = (p-1)/2$ and $r = (p+1)/2$, $2p(1-\rho+\rho t) = (p\pm 1) + (p\mp 1)t \ge (p-1)(1+t)$ for all $t > 0$, so
  $$\frac{|u-1|}{1-\rho+\rho t}\cdot\frac{\sqrt{p}+1}{2p} \le \frac{1+t}{1-\rho+\rho t}\cdot\frac{\sqrt{p}+1}{2p} \le \frac{\sqrt{p}+1}{p-1} = \frac{1}{\sqrt{p}-1}.$$
- Because $C^\perp = \mathrm{RS}[m, m-n]$ is MDS of dimension $m-n$ and distance $n+1$, any fixed support of size $w \ge n+1$ carries a subcode of dimension $w - n$, hence fewer than $p^{w-n}$ nonzero codewords; thus there are $< \binom{m}{w}p^{w-n}$ codewords of weight $w$.

Combining these bounds (and taking $t \to \infty$ for $s=m$, $t \to 0^+$ for $s=0$) yields, for *every* $s \in \{0,\dots,m\}$:
$$\left|\frac{N_x(s)}{p^n} - \mathrm{Binom}(m,\rho)(s)\right| \le (m+1)\,\mathrm{Binom}(m,\rho)(s)\sum_{w=n+1}^m \binom{m}{w}p^{w-n}(\sqrt{p}-1)^{-w}.$$
Writing $p^{w-n}(\sqrt{p}-1)^{-w} = p^{m/2-n}\,p^{-(m-w)/2}\bigl(\frac{\sqrt{p}}{\sqrt{p}-1}\bigr)^w \le p^{m/2-n}\bigl(1+\frac{1}{\sqrt{p}-1}\bigr)^m p^{-(m-w)/2}$ and using $n \ge (p-1)/2 = m/2$, the sum is bounded by
$$\left(1 + \frac{1}{\sqrt{p}-1}\right)^m \left(1 + \frac{1}{\sqrt{p}}\right)^m \le \exp\!\left(\frac{p-1}{\sqrt{p}-1} + \frac{p-1}{\sqrt{p}}\right) \le \exp(2\sqrt{p}+1).$$
Finally, for $S = \mathrm{QR}$ ($\rho = (p-1)/(2p) < 1/2$) and any $\ell \le \lfloor n/2 \rfloor$ with fixed asymptotic fraction $\alpha = \lim \ell/m$ satisfying $\rho + \alpha < 1$ and $t_+(\rho,\alpha) > 1/2$ (so $Z_x = 1$ by Lemma 0 and $C_V, c_1'$ stay bounded), applying Theorem 1(c) gives
$$\Pr_{z\sim\mathrm{DQI}(x)}\bigl[f_x(z) \ge \mu_{\mathrm{Bin}} + u\bigr] \le \bigl(1 + (m+1)e^{2\sqrt{p}+1}\bigr)\Pr_{\nu_{\mathrm{Bin}}}[S/m \ge \mu_{\mathrm{Bin}} + u] \le \frac{C}{u^2}\exp\bigl(2\sqrt{p} + 1 - c_1' m u^{3/2}\bigr)$$
for $u \ge 2(j_0/m - \mu_{\mathrm{Bin}})$. Choosing $u = C_0 p^{-1/3}$ with $c_1' C_0^{3/2} > 3$ yields $\Pr_{z\sim\mathrm{DQI}(x)}[f_x(z) \ge \mu_{\mathrm{Bin}} + C_0 p^{-1/3}] \le \exp(-\Omega(\sqrt{p}))$, hence $T_{\exp(-\Omega(\sqrt{p}))}(x) \le \mu_{\mathrm{Bin}} + O(p^{-1/3}) \to \mu_\infty$. (Note: for even $n = 2\ell$, $\mu_{\mathrm{Bin}}$ is the binomial-surrogate mean, which this bound also upper-bounds the true mean by up to $O(p^{-1/3})$.) $\square$

**(c) Exact finite-size `QR` square-polynomial count ($n = 5$).** For $F_i = \mathrm{QR}$ and $n = 5$ ($\deg Q \le 4$), every polynomial $R(y) = ay^2 + by + c$ with no roots in $\mathbb{F}_p^*$ produces $Q(y) = R(y)^2$ with $Q(y) \in \mathrm{QR}$ for all $y \in \mathbb{F}_p^*$, and $R_1^2 = R_2^2 \iff R_1 = \pm R_2$. Counting modulo $\pm 1$: constant $R$ gives $(p-1)/2$; $R = by$ gives $(p-1)/2$; $R = ay^2$ gives $(p-1)/2$; and irreducible quadratics ($a \ne 0$, $b^2 - 4ac$ a non-residue) give $\frac{1}{2}\cdot(p-1)\cdot p\cdot\frac{p-1}{2} = p(p-1)^2/4$ (no quadratic has a root at $0$ and its second root outside $\mathbb{F}_p^*$). Thus $N_x(m) \ge \frac{3(p-1)}{2} + \frac{p(p-1)^2}{4}$. Verified exactly by brute force at $p = 11, 13, 17$ (`290, 486, 1112`). $\square$

---

## 4. Numerical Verification Tables

All tables are produced verbatim by running the scripts in `submission/PC-014474/` (reproduction command in Section 5; total runtime ~34 s on 1 CPU core).

### 4.1 Binomial Surrogate Convergence (Balanced $\rho = 0.5, \alpha = 0.25$, `verify_surrogate.py`)

Analytic targets: $\mu_\infty = 0.9330127019$, Airy shift coeff $= 0.973451$, $m\,\mathrm{Var}(S/m) \to 0.125000$, Airy tail coeff $T_c \to 0.343682$, $I(0.97) = 0.040798$, $I(1) = 0.130812$. Riccati constant at $(0.5, 0.25)$: `shift = 2.0000`, $\kappa = 6.9282$, $c_1 = 4.7889$.

| $m$ | $\ell$ | norm | $\mu$ | $(\mu_\infty - \mu)m^{2/3}$ | $m\,\mathrm{Var}(S/m)$ | $T_{m^{-2}}-\mu$ | $T_c(m^{-2})$ | $I(0.97)$ | $I(1.0)$ | $\max_{\mathrm{Ricc}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 10 | 1.000000 | 0.871158 | 0.72346 | 0.15488 | 0.10384 | 0.3205 | 0.12742 | 0.19051 | n/a ($j_0>m$) |
| 100 | 25 | 1.000000 | 0.896709 | 0.78214 | 0.14400 | 0.07329 | 0.3594 | 0.08353 | 0.16413 | $-5.557$ |
| 200 | 50 | 1.000000 | 0.909145 | 0.81628 | 0.13800 | 0.05086 | 0.3605 | 0.06727 | 0.15149 | $-6.243$ |
| 400 | 100 | 1.000000 | 0.917461 | 0.84427 | 0.13370 | 0.03504 | 0.3633 | 0.05680 | 0.14332 | $-5.803$ |
| 800 | 200 | 1.000000 | 0.922946 | 0.86753 | 0.13073 | 0.02330 | 0.3565 | 0.05027 | 0.13822 | $-5.941$ |
| 1600 | 400 | 1.000000 | 0.926529 | 0.88693 | 0.12873 | 0.01597 | 0.3632 | 0.04631 | 0.13511 | $-6.483$ |
| 3200 | 800 | 1.000000 | 0.928854 | 0.90307 | 0.12740 | 0.01083 | 0.3683 | 0.04396 | 0.13327 | $-6.839$ |
| 6400 | 1600 | 1.000000 | 0.930354 | 0.91642 | 0.12654 | 0.00715 | 0.3650 | 0.04258 | 0.13220 | $-7.027$ |

General $(\rho, \alpha)$ regimes at $m = 6400$ (analytic targets in parentheses):
- `(0.5, 0.05)`: $\mu = 0.71318\,(0.71794)$, $m\,\mathrm{Var} = 0.22576\,(0.22500)$, $T_c(10^{-20}) = 0.6735\,(0.6393)$, $I(1) = 0.49597\,(0.49463)$, Riccati `ind=True, max=-6.89`.
- `(0.5, 0.40)`: $\mu = 0.98851\,(0.98990)$, $m\,\mathrm{Var} = 0.05228\,(0.05000)$, $T_c(10^{-20}) = 0.1783\,(0.1791)$, $I(1) = 0.02122\,(0.02014)$, Riccati `ind=True, max=-7.27`.
- `(0.3, 0.25)`: $\mu = 0.79332\,(0.79686)$, $m\,\mathrm{Var} = 0.18493\,(0.18437)$, $T_c(10^{-20}) = 0.4854\,(0.4585)$, $I(1) = 0.43135\,(0.42981)$, Riccati `ind=True, max=-7.05`.
- `(0.4, 0.30)`: $\mu = 0.90615\,(0.90900)$, $m\,\mathrm{Var} = 0.14213\,(0.14090)$, $T_c(10^{-20}) = 0.3885\,(0.3678)$, $I(1) = 0.18523\,(0.18379)$, Riccati `ind=True, max=-7.20`.
- `(0.6, 0.20)`: $\mu = 0.94948\,(0.95192)$, $m\,\mathrm{Var} = 0.10658\,(0.10481)$, $T_c(10^{-20}) = 0.3283\,(0.3159)$, $I(1) = 0.09283\,(0.09152)$.

### 4.2 Unconditional Chebyshev Upper Bound (`verify_chebyshev_bound.py`)

Balanced $n = m/2$, $\rho = 0.5$, valid for *all* structured OPI instances $x$:

- **Fixed $\delta = 0.02$, $c = \lceil 12\ln m\rceil$:**
  - $m = 1600, \ell = 311, c = 89$: $\mu_{\mathrm{full}} = 0.92616$, $\mu(\ell) = 0.88813$, exact RHS $= 1.531\times 10^{-5}$.
  - $m = 3200, \ell = 703, c = 97$: $\mu_{\mathrm{full}} = 0.92867$, $\mu(\ell) = 0.90949$, exact RHS $= 7.118\times 10^{-15}$ ($m^2\cdot\mathrm{RHS} = 7.289\times 10^{-8}$, Riccati bound on $\mathcal{T}_2+\mathcal{T}_3 = 2.09\times 10^{-10}$).
  - $m = 6400, \ell = 1494, c = 106$: $\mu_{\mathrm{full}} = 0.93026$, $\mu(\ell) = 0.92022$, exact RHS $= 1.365\times 10^{-20}$ ($m^2\cdot\mathrm{RHS} = 5.590\times 10^{-13}$, Riccati bound $= 2.86\times 10^{-21}$).
- **Vanishing $\delta = 4(\ln m/m)^{2/3}$, $c = \lceil m^{1/3}(\ln m)^{2/3}\rceil$ (target $< m^{-2}$):**
  - $m = 400, \ell = 75, c = 25$: $\delta = 0.1181$, $\mathrm{RHS} = 2.219\times 10^{-12}$, $m^2\cdot\mathrm{RHS} = 3.550\times 10^{-7}$, Riccati $= 2.43\times 10^{-13}$.
  - $m = 1600, \ell = 355, c = 45$: $\delta = 0.0815$, $\mathrm{RHS} = 4.737\times 10^{-18}$, $m^2\cdot\mathrm{RHS} = 1.213\times 10^{-11}$, Riccati $= 3.02\times 10^{-32}$.
  - $m = 6400, \ell = 1521, c = 79$: $\delta = 0.0493$, $\mu(\ell) = 0.92289$, $T_{\mathrm{ub}} = \mu(\ell)+\delta = 0.97221$ ($\mu_\infty + 0.03920$), $\mathrm{RHS} = 2.918\times 10^{-24}$, $m^2\cdot\mathrm{RHS} = 1.195\times 10^{-16}$, Riccati $= 1.49\times 10^{-61}$.
- **Target $< m^{-4}$ ($c = \lceil 2m^{1/3}(\ln m)^{2/3}\rceil$, $\delta = 5(\ln m/m)^{2/3}$):**
  - $m = 6400, \ell = 1442, c = 158$: $\delta = 0.0617$, $\mu(\ell) = 0.91493$, $T_{\mathrm{ub}} = 0.97658$, $\mathrm{RHS} = 1.205\times 10^{-51}$, $m^4\cdot\mathrm{RHS} = 2.022\times 10^{-36}$, Riccati $= 1.25\times 10^{-98}$.

*(Note: in Part B at $m=400,800,1600$, $\delta$ was capped at $0.99 - \mu(\ell)$ since $4(\ln m/m)^{2/3}$ exceeded $0.99-\mu(\ell)$; at $m=3200,6400$ it drops below $0.99-\mu(\ell)$ cleanly.)*

### 4.3 Certified 160-Digit Discrete Radau Witnesses & Continuous Scaling (`verify_moment_barrier.py`)

Exact discrete probability measures on $\{0, 1/m, \dots, 1\}$ matching all moments $0, \dots, 2r = n$ of $\mathrm{Binom}(m, 1/2)$:

| $m$ | $n$ | min gap | $\min \pi$ | raw mom. residual | $\pi(m)/\pi_{\mathrm{GR}}(m)$ | $\Pr[S=m]$ ($c=0$) | $m\cdot c_0$ | $c=1$ | $m\cdot c_1$ | $c=2$ | $c=3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 6 | 3 | $+2.65\times 10^{-3}$ | $8.89\times 10^{-162}$ | 0.7910 | 0.56165 | 6.74 | 0.14843 | 1.78 | 0.02636 | 0.00000 |
| 28 | 14 | 3 | $+4.71\times 10^{-7}$ | $8.89\times 10^{-162}$ | 0.7934 | 0.41303 | 11.56 | 0.11940 | 3.34 | 0.02900 | 0.00578 |
| 60 | 30 | 3 | $+1.06\times 10^{-14}$ | $1.78\times 10^{-161}$ | 0.8198 | 0.29300 | 17.58 | 0.08965 | 5.38 | 0.02523 | 0.00650 |
| 100 | 50 | 3 | $+2.23\times 10^{-24}$ | $1.78\times 10^{-161}$ | 0.7983 | 0.21100 | 21.10 | 0.06632 | 6.63 | 0.01981 | 0.00561 |
| 120 | 60 | 2 | $+3.47\times 10^{-29}$ | $8.89\times 10^{-162}$ | 0.8712 | 0.20487 | 24.58 | 0.06489 | 7.79 | 0.01969 | 0.00572 |

Continuous Gauss–Radau $m\,\pi_{\mathrm{GR}}(m)|P^*(m)|^2$ (limit $28+16\sqrt{3} \approx 55.7128$ at $c=0$): $m = 400 \to 39.051$, $m = 1600 \to 47.634$, $m = 6400 \to 52.159$, $m = 12800 \to 53.406$, with consecutive ratios $c_1/c_0 = 0.3331$ and $c_2/c_1 = 0.3330$ converging to $\frac{\alpha}{1-\alpha} = \frac{1}{3}$. At $m = 1600, r = 400$, $\Pr_{\mathrm{GR}}[S=m]$ tracks $3^{-c} c_0$ across $c = 0..12$ ($2.98\times 10^{-2}$ at $c=0$ down to $4.22\times 10^{-8}$ at $c=12$).

### 4.4 Exact True OPI Histograms, Importance Sampling & QR Results (`verify_opi_and_qr.py`, `opi_exact.c`)

Exact enumeration over all $p^n$ polynomials (up to $13^7 = 62{,}748{,}517$):

| $(p, m, n, r)$ | instance | $\mathrm{TV}_{\mathrm{unif}}$ | $\ell\,(d_\perp-2\ell)$ | $Z_x$ | $\mu_x - \mu_{\mathrm{Bin}}$ | $\mathrm{TV}_{\mathrm{DQI}}$ | $\Pr_{\mathrm{DQI}}[S=m]$ ($\mathrm{Bin}$) |
|---|---|---:|---:|---:|---:|---:|---:|
| $(11, 10, 5, 5)$ | `interval` | 0.01574 | 2 (2) | 1.000000 | $+0.00000$ | 0.03138 | 0.0440 (0.0214) |
| $(11, 10, 5, 5)$ | `qr` | 0.03127 | 2 (2) | 1.000000 | $+0.00000$ | 0.13501 | 0.1022 (0.0214) |
| $(11, 10, 5, 5)$ | `random` | 0.00267 | 2 (2) | 1.000000 | $+0.00000$ | 0.00251 | 0.0211 (0.0214) |
| $(13, 12, 6, 6)$ | `interval` | 0.00481 | 3 (1) | 1.000000 | $+0.00037$ | 0.01068 | 0.0326 (0.0293) |
| $(13, 12, 6, 6)$ | `qr` | 0.00571 | 3 (1) | 1.000000 | $+0.00040$ | 0.01815 | 0.0433 (0.0293) |
| $(13, 12, 6, 6)$ | `random` | 0.00032 | 3 (1) | 1.000000 | $-0.00003$ | 0.00059 | 0.0289 (0.0293) |
| $(13, 12, 7, 6)$ | `interval` | 0.00056 | 3 (2) | 1.000000 | $+0.00000$ | 0.00345 | 0.0317 (0.0293) |
| $(13, 12, 7, 6)$ | `qr` | 0.00301 | 3 (2) | 1.000000 | $+0.00000$ | 0.01597 | 0.0404 (0.0293) |
| $(13, 12, 7, 6)$ | `random` | 0.00003 | 3 (2) | 1.000000 | $+0.00000$ | 0.00027 | 0.0294 (0.0293) |

*(Importance-sampled $N_x(m)/N_{\mathrm{Bin}}(m)$ at $p = 17, 19, 23, 29, 31$ with $n=(p-1)/2, r=\lfloor p/2\rfloor$ stays near $1$ across `interval`, `qr`, `qr0`, `inv_interval`, and `random`, e.g. at $p=31$: $0.965\pm 0.19$, $1.107\pm 0.20$, $1.179\pm 0.21$, $1.107\pm 0.20$, $1.358\pm 0.22$. For the `QR` Gauss-sum upper bound at $n=(p-1)/2, \ell=\lfloor n/2\rfloor$: $\ln\Pr_{\mathrm{DQI}}[f_x(z)=1]$ is bounded by $-1.33$ at $p=307$ (exact sum), $-14.60$ at $p=509$, $-60.91$ at $p=1009$, $-164.82$ at $p=2003$, and $-387.95$ at $p=4001$. For the finite-size `QR` $Q=R^2$ lower bound at $n=5, \ell=2$: exact $35{,}906$ score-$1$ polynomials at $p=53$ give $\Pr_{\mathrm{DQI}}[S=m] \ge 0.06453$ vs $\Pr_{\mathrm{Bin}}=6.198\times 10^{-14}$.)*

---

## 5. Files and Reproduction

Directory: `submission/PC-014474/`
- `solution.md` — this report.
- `verify_surrogate.py` — Theorem 1 verification (monomial vs Christoffel–Darboux, bordering/shift bounds, Riccati constants, Airy/saddle-point tables up to $m=6400$, Christoffel ratio up to $m=12800$).
- `verify_chebyshev_bound.py` — Theorem 2 exact finite-size Chebyshev upper bounds (fixed $\delta$, vanishing $\delta$, $K=2,4$ up to $m=6400$).
- `verify_moment_barrier.py` — Theorem 3 160-digit certified discrete Radau witnesses ($m=12..120$), continuous Gauss–Radau scaling ($m=40..12800$), and $c$-phase transition.
- `opi_exact.c` & `verify_opi_and_qr.py` — Theorem 4 exact full OPI histograms ($p=5,7,11,13$ up to $13^7$ polynomials), QR Gauss-sum bound ($p=5..4001$), importance sampling ($p=17..31$), and exact $n=5$ `QR` square-polynomial verification.

**Reproduction command (from repository root, 1 CPU core, ~34 s):**
```bash
cd submission/PC-014474 && gcc -O3 opi_exact.c -o opi_exact \
  && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_surrogate.py \
  && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_chebyshev_bound.py \
  && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_moment_barrier.py \
  && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_opi_and_qr.py
```

---

## 6. Weakest Step and Remaining Open Problem

1. **Weakest step in the proved theorems:** In Theorem 2 (Regime 2), we derive $j_0/m - \mu(\ell') = O(m^{-2/3})$ via the sine test vector $v_k = \sqrt{2/W}\sin(\pi(\ell'+1-k)/W)$ ($W = \lceil(\ell')^{1/3}\rceil$) and prove the existence of $m_0(\rho,\alpha_0,K)$ without tabulating a closed-form $m_0$ (explicit finite-size bounds are computed directly in `verify_chebyshev_bound.py` for $m=400..6400$). Likewise, the exact Airy-limit constants in Theorem 1(d) (`0.973451`, `1/8`, `0.343682`) are formal WKB/Airy asymptotics confirmed numerically to $m=6400$, whereas the rigorous proofs of Theorems 2 and 4(b) use only the elementary shift/bordering variance bound and non-asymptotic Riccati lemma.
2. **Remaining open gap preventing `solved`:** Our Theorems 1–4 do not rule out an adversarial equal-size instance family $(F_1,\dots,F_m)$ (outside `QR` and random instances) that attains $N_x(s) / (p^n \mathrm{Binom}(m,\rho)(s)) \ge e^{m I_{\mathrm{tot}}(s/m)}$ for some $s > m(\mu_\infty + \delta)$ strictly at $c = \lfloor n/2 \rfloor - \ell = O(1)$. Closing this requires bounding the list-recovery count $N_x(s)$ of Reed–Solomon codes over prime fields beyond the MDS distance $n+1$ without assuming Gauss-sum flatness.
